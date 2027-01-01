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

/// \file producerCharmHadronsTrackFemtoDream.cxx
/// \brief Tasks that produces the track tables used for the pairing
/// \author Ravindra Singh, GSI, ravindra.singh@cern.ch
/// \author Biao Zhang, Heidelberg University, biao.zhang@cern.ch
/// \author Yunfan Liu, Central China Normal University, yunfan.l@cern.ch

#include "PWGCF/DataModel/FemtoDerived.h"
#include "PWGCF/FemtoDream/Core/femtoDreamSelection.h"
#include "PWGCF/FemtoDream/Core/femtoDreamTrackSelection.h"
#include "PWGCF/FemtoDream/Core/femtoDreamUtils.h"
#include "PWGHF/Core/CentralityEstimation.h"
#include "PWGHF/Core/DecayChannels.h"
#include "PWGHF/Core/DecayChannelsLegacy.h"
#include "PWGHF/Core/HfHelper.h"
#include "PWGHF/Core/HfMlResponseD0ToKPi.h"
#include "PWGHF/Core/HfMlResponseDplusToPiKPi.h"
#include "PWGHF/Core/HfMlResponseDsToKKPi.h"
#include "PWGHF/Core/HfMlResponseDstarToD0Pi.h"
#include "PWGHF/Core/HfMlResponseLcToPKPi.h"
#include "PWGHF/Core/HfMlResponseXicToXiPiPi.h"
#include "PWGHF/Core/SelectorCuts.h"
#include "PWGHF/D2H/Utils/utilsSigmac.h"
#include "PWGHF/DataModel/AliasTables.h"
#include "PWGHF/DataModel/CandidateReconstructionTables.h"
#include "PWGHF/DataModel/CandidateSelectionTables.h"
#include "PWGHF/HFC/DataModel/CharmHadronsTrackFemtoTables.h"
#include "PWGHF/Utils/utilsBfieldCCDB.h"
#include "PWGHF/Utils/utilsEvSelHf.h"

#include "Common/Core/RecoDecay.h"
#include "Common/Core/ZorroSummary.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CCDB/CcdbApi.h>
#include <CommonConstants/PhysicsConstants.h>
#include <DetectorsBase/MatLayerCylSet.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Array2D.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>
#include <ReconstructionDataFormats/PID.h>

#include <TH1.h>
#include <TMCProcess.h>
#include <TPDGCode.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::analysis;
using namespace o2::framework::expressions;
using namespace o2::analysis::femtoDream;
using namespace o2::hf_evsel;
using namespace o2::hf_centrality;

// event types
enum Event : uint8_t {
  All = 0,
  RejEveSel,
  RejNoTracksAndCharm,
  TrackSelected,
  CharmSelected,
  PairSelected
};

// ml modes
enum MlMode : uint8_t {
  NoMl = 0,
  FillMlFromSelector,
  FillMlFromNewBDT
};

// decay channels
enum DecayChannel { DplusToPiKPi = 0,
                    LcToPKPi,
                    D0ToPiK,
                    DstarToD0Pi,
                    XicToXiPiPi,
                    ScToLcPi,
                    DsToKKPi
};

enum class D0CandFlag : uint8_t {
  D0 = 0,
  D0Bar = 1,
  Reflected = 2
};

enum class FinalState : uint8_t {
  KKPi = 0,
  PiKK = 1
};

struct HfProducerCharmHadronsTrackFemtoDream {

  static constexpr float SigmacDeltaMassMin = 0.135f; // Broad retention threshold below the physical DeltaM limit.
  struct : ProducesGroup {
    Produces<aod::FDCollisions> outputCollision;
    Produces<aod::FDColMasks> rowMasks;
    Produces<aod::FDHfCand3Prong> rowCandCharm3Prong;
    Produces<aod::FDHfCand3ProngXic> rowCandCharm3ProngXic;
    Produces<aod::FDHfCand3ProngXicQa> rowCandCharm3ProngXicQa;
    Produces<aod::FDHfCand2Prong> rowCandCharm2Prong;
    Produces<aod::FDHfCandDstar> rowCandCharmDstar;
    Produces<aod::FDHfCandSc> rowCandCharmSc;
    Produces<aod::FDHfCandMC> rowCandMcCharmHad;
    Produces<aod::FDHfCandMCGen> rowCandCharmHadGen;
    Produces<aod::FDParticlesIndex> outputPartsIndex;
    Produces<aod::FDTrkTimeStamp> outputPartsTime;
    Produces<aod::FDMCCollisions> outputMcCollision;
    Produces<aod::FDMCCollLabels> outputCollsMcLabels;
    Produces<aod::FDParticles> outputParts;
    Produces<aod::FDMCParticles> outputPartsMc;
    Produces<aod::FDExtParticles> outputDebugParts;
    Produces<aod::FDMCLabels> outputPartsMcLabels;
    Produces<aod::FDExtMCParticles> outputDebugPartsMc;
    Produces<aod::FDExtMCLabels> outputPartsExtMcLabels;
    // MC truth for the Λc± and Ξc± channels
    Produces<aod::FDHfCandTruths> rowTruthCand;
    Produces<aod::FDHfPartTruths> rowTruthPart;
    Produces<aod::FDHfGenTruths> rowTruthGen;
  } tables;

  struct : ConfigurableGroup {
    Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
    Configurable<std::string> ccdbPathLut{"ccdbPathLut", "GLO/Param/MatLUT", "Path for LUT parametrization"};
    Configurable<std::string> ccdbPathGrp{"ccdbPathGrp", "GLO/GRP/GRP", "Path of the grp file (Run 2)"};
    Configurable<std::string> ccdbPathGrpMag{"ccdbPathGrpMag", "GLO/Config/GRPMagField", "CCDB path of the GRPMagField object (Run 3)"};
    Configurable<std::vector<std::string>> modelPathsCCDB{"modelPathsCCDB", std::vector<std::string>{"EventFiltering/PWGHF/BDTLc"}, "Paths of models on CCDB"};
    Configurable<std::vector<std::string>> onnxFileNames{"onnxFileNames", std::vector<std::string>{"ModelHandler_onnx_LcToPKPi.onnx"}, "ONNX file names for each pT bin (if not from CCDB full path)"};
    Configurable<int64_t> timestampCCDB{"timestampCCDB", -1, "timestamp of the ONNX file for ML model used to query in CCDB"};
    Configurable<bool> loadModelsFromCCDB{"loadModelsFromCCDB", false, "Flag to enable or disable the loading of models from CCDB"};
  } ccdbCfg;

  // -------------------------
  // Kaon PID cut parameters
  // -------------------------
  struct : ConfigurableGroup {
    Configurable<float> pTrackMethod1Max{"pTrackMethod1Max", 0.85f, "Kaon PID Method1 (TPC-only): maximum p (GeV/c)"};
    Configurable<float> pTrackExcludeMin{"pTrackExcludeMin", 0.50f, "Kaon PID Method1: excluded p window minimum (GeV/c)"};
    Configurable<float> pTrackExcludeMax{"pTrackExcludeMax", 0.65f, "Kaon PID Method1: excluded p window maximum (GeV/c)"};
    Configurable<float> pTrackPiRejMin{"pTrackPiRejMin", 0.50f, "Kaon PID Method1: pion rejection active for p > this (GeV/c)"};
    Configurable<float> pTrackElRejMin{"pTrackElRejMin", 0.30f, "Kaon PID Method1: electron rejection active for p > this (GeV/c)"};
    Configurable<float> pTrackTightMin{"pTrackTightMin", 1.20f, "Kaon PID Method2 (TPC+TOF): tighten cuts for p > this (GeV/c)"};
    Configurable<float> nSigmaTpcKaMax{"nSigmaTpcKaMax", 3.f, "Kaon PID Method1: require |nSigmaTpcKa| < this"};
    Configurable<float> nSigmaTpcPiMin{"nSigmaTpcPiMin", 3.f, "Kaon PID Method1: require |nSigmaTpcPi| > this (pion)"};
    Configurable<float> nSigmaTpcElMin{"nSigmaTpcElMin", 3.f, "Kaon PID Method1: require |nSigmaTpcEl| > this (electron)"};
    Configurable<float> nSigmaCombKaMax{"nSigmaCombKaMax", 3.f, "Kaon PID Method2: require |nSigmaCombKa| < this"};
    Configurable<float> nSigmaCombKaTightMax{"nSigmaCombKaTightMax", 2.f, "Kaon PID Method2: for p > pTrackTightMin require |nSigmaCombKa| < this"};
    Configurable<float> nSigmaCombPiMax{"nSigmaCombPiMax", 6.f, "Kaon PID Method2: for p > pTrackTightMin require |nSigmaCombPi| < this"};
  } kaonPidSel;

  struct : ConfigurableGroup {
    Configurable<bool> isDebug{"isDebug", true, "Enable Debug tables"};
    Configurable<bool> isRun3{"isRun3", true, "Running on Run3 or pilot"};
    Configurable<int> selectionFlagHadron{"selectionFlagHadron", 1, "Selection flag for charm hadrons; applied to D0, Dplus, Ds, Lc and Xic selector decisions"};
    Configurable<bool> useCent{"useCent", false, "Enable centrality for Charm Hadron"};
    Configurable<float> sphericityPtMin{"sphericityPtMin", 0.5f, "Minimum pT of the tracks used for the transverse sphericity of the collision (GeV/c)"};
  } generalCfg;

  struct : ConfigurableGroup {
    Configurable<int> trkPDGCode{"trkPDGCode", 2212, "PDG code of the selected track for Monte Carlo truth"};
    Configurable<bool> trkPionsFromHf{"trkPionsFromHf", false, "MC, pions only: true to label physical-primary pions from heavy-flavour decays as kSecondaryFromHF, false to keep them as kPrimary"};
    Configurable<std::vector<float>> trkCharge{FemtoDreamTrackSelection::getSelectionName(femtoDreamTrackSelection::kSign, "trk"), std::vector<float>{-1, 1}, FemtoDreamTrackSelection::getSelectionHelper(femtoDreamTrackSelection::kSign, "Track selection: ")};
    Configurable<std::vector<float>> trkDCAxyMax{FemtoDreamTrackSelection::getSelectionName(femtoDreamTrackSelection::kDCAxyMax, "trk"), std::vector<float>{0.1f, 3.5f}, FemtoDreamTrackSelection::getSelectionHelper(femtoDreamTrackSelection::kDCAxyMax, "Track selection: ")};
    Configurable<std::vector<float>> trkDCAzMax{FemtoDreamTrackSelection::getSelectionName(femtoDreamTrackSelection::kDCAzMax, "trk"), std::vector<float>{0.2f, 3.5f}, FemtoDreamTrackSelection::getSelectionHelper(femtoDreamTrackSelection::kDCAzMax, "Track selection: ")};
    Configurable<std::vector<float>> trkEta{FemtoDreamTrackSelection::getSelectionName(femtoDreamTrackSelection::kEtaMax, "trk"), std::vector<float>{0.8f, 0.7f, 0.9f}, FemtoDreamTrackSelection::getSelectionHelper(femtoDreamTrackSelection::kEtaMax, "Track selection: ")};
    Configurable<std::vector<int>> trkPIDspecies{"trkPIDspecies", std::vector<int>{o2::track::PID::Pion, o2::track::PID::Kaon, o2::track::PID::Proton, o2::track::PID::Deuteron}, "Trk sel: Particles species for PID"};
    Configurable<std::vector<float>> trkPIDnSigmaMax{FemtoDreamTrackSelection::getSelectionName(femtoDreamTrackSelection::kPIDnSigmaMax, "trk"), std::vector<float>{3.5f, 3.f, 2.5f}, FemtoDreamTrackSelection::getSelectionHelper(femtoDreamTrackSelection::kPIDnSigmaMax, "Track selection: ")};
    Configurable<float> trkPIDnSigmaOffsetTPC{"trkPIDnSigmaOffsetTPC", 0., "Offset for TPC nSigma because of bad calibration"};
    Configurable<float> trkPIDnSigmaOffsetTOF{"trkPIDnSigmaOffsetTOF", 0., "Offset for TOF nSigma because of bad calibration"};
    Configurable<std::vector<float>> trkPtmax{FemtoDreamTrackSelection::getSelectionName(femtoDreamTrackSelection::kpTMax, "trk"), std::vector<float>{5.4f, 5.6f, 5.5f}, FemtoDreamTrackSelection::getSelectionHelper(femtoDreamTrackSelection::kpTMax, "Track selection: ")};
    Configurable<std::vector<float>> trkPtmin{FemtoDreamTrackSelection::getSelectionName(femtoDreamTrackSelection::kpTMin, "trk"), std::vector<float>{0.5f, 0.4f, 0.6f}, FemtoDreamTrackSelection::getSelectionHelper(femtoDreamTrackSelection::kpTMin, "Track selection: ")};
    Configurable<std::vector<float>> trkTPCcRowsMin{FemtoDreamTrackSelection::getSelectionName(femtoDreamTrackSelection::kTPCcRowsMin, "trk"), std::vector<float>{70.f, 60.f, 80.f}, FemtoDreamTrackSelection::getSelectionHelper(femtoDreamTrackSelection::kTPCcRowsMin, "Track selection: ")};
    Configurable<std::vector<float>> trkTPCfCls{FemtoDreamTrackSelection::getSelectionName(femtoDreamTrackSelection::kTPCfClsMin, "trk"), std::vector<float>{0.7f, 0.83f, 0.9f}, FemtoDreamTrackSelection::getSelectionHelper(femtoDreamTrackSelection::kTPCfClsMin, "Track selection: ")};
    Configurable<std::vector<float>> trkTPCnclsMin{FemtoDreamTrackSelection::getSelectionName(femtoDreamTrackSelection::kTPCnClsMin, "trk"), std::vector<float>{80.f, 70.f, 60.f}, FemtoDreamTrackSelection::getSelectionHelper(femtoDreamTrackSelection::kTPCnClsMin, "Track selection: ")};
    Configurable<std::vector<float>> trkTPCsCls{FemtoDreamTrackSelection::getSelectionName(femtoDreamTrackSelection::kTPCsClsMax, "trk"), std::vector<float>{0.1f, 160.f}, FemtoDreamTrackSelection::getSelectionHelper(femtoDreamTrackSelection::kTPCsClsMax, "Track selection: ")};
    Configurable<std::vector<float>> trkITSnclsIbMin{FemtoDreamTrackSelection::getSelectionName(femtoDreamTrackSelection::kITSnClsIbMin, "trk"), std::vector<float>{-1.f, 1.f}, FemtoDreamTrackSelection::getSelectionHelper(femtoDreamTrackSelection::kITSnClsIbMin, "Track selection: ")};
    Configurable<std::vector<float>> trkITSnclsMin{FemtoDreamTrackSelection::getSelectionName(femtoDreamTrackSelection::kITSnClsMin, "trk"), std::vector<float>{-1.f, 2.f, 4.f}, FemtoDreamTrackSelection::getSelectionHelper(femtoDreamTrackSelection::kITSnClsMin, "Track selection: ")};
  } trackCfg;

  struct : ConfigurableGroup {
    Configurable<int> applyMlMode{"applyMlMode", 1, "None: 0, BDT model from candidate selector: 1, New BDT model on Top of candidate selector: 2"};
    Configurable<std::vector<double>> binsPtMl{"binsPtMl", std::vector<double>{hf_cuts_ml::vecBinsPt}, "pT bin limits for ML application"};
    Configurable<std::vector<int>> cutDirMl{"cutDirMl", std::vector<int>{hf_cuts_ml::vecCutDir}, "Whether to reject score values greater or smaller than the threshold"};
    Configurable<LabeledArray<double>> cutsMl{"cutsMl", {&hf_cuts_ml::Cuts[0][0], hf_cuts_ml::NBinsPt, hf_cuts_ml::NCutScores, hf_cuts_ml::labelsPt, hf_cuts_ml::labelsCutScore}, "ML selections per pT bin"};
    Configurable<int> nClassesMl{"nClassesMl", static_cast<int>(hf_cuts_ml::NCutScores), "Number of classes in ML model"};
    Configurable<std::vector<std::string>> namesInputFeatures{"namesInputFeatures", std::vector<std::string>{"feature1", "feature2"}, "Names of ML model input features"};
  } mlCfg;

  struct : ConfigurableGroup {
    std::string prefix = "sigmac";
    Configurable<float> deltaMassMax{"deltaMassMax", 0.190f, "Maximum retained DeltaM, including sidebands (GeV/c2)"};
    Configurable<float> lcMassWindow{"lcMassWindow", 0.03f, "Maximum |M(Lc)-PDG|, also limited by the HF creator (GeV/c2)"};
    Configurable<float> yMax{"yMax", 0.8f, "Maximum |y| using the SigmaC(2455) mass"};
    Configurable<bool> rejectAmbiguousHypothesis{"rejectAmbiguousHypothesis", false, "Reject candidates with both accepted Lc hypotheses"};
  } sigmacCfg;

  FemtoDreamTrackSelection trackCuts;

  o2::analysis::HfMlResponseLcToPKPi<float> hfMlResponseLc;
  o2::analysis::HfMlResponseDplusToPiKPi<float> hfMlResponseDplus;
  o2::analysis::HfMlResponseDsToKKPi<float> hfMlResponseDs;
  o2::analysis::HfMlResponseD0ToKPi<float> hfMlResponseD0;
  o2::analysis::HfMlResponseDstarToD0Pi<float> hfMlResponseDstar;
  o2::analysis::HfMlResponseXicToXiPiPi<float> hfMlResponseXic;

  std::vector<float> outputMlD0;
  std::vector<float> outputMlD0bar;
  std::vector<float> outputMlDstar;
  std::vector<float> outputMlDplus;
  std::vector<float> outputMlPKPi;
  std::vector<float> outputMlPiKP;
  std::vector<float> outputMlXic;
  o2::ccdb::CcdbApi ccdbApi;
  o2::hf_evsel::HfEventSelection hfEvSel;
  Service<o2::ccdb::BasicCCDBManager> ccdb{}; /// Accessing the CCDB
  o2::base::MatLayerCylSet* lut{};

  float magField{};
  int runNumber{};
  using CandidateD0 = soa::Join<aod::HfCand2ProngWPid, aod::HfSelD0>;
  using CandidateD0Mc = soa::Join<aod::HfCand2ProngWPid, aod::HfSelD0, aod::HfCand2ProngMcRec>;
  using CandidateDstar = soa::Join<aod::HfCandDstarsWPid, aod::HfD0FromDstar, aod::HfSelDstarToD0Pi>;
  using CandidateDstarMc = soa::Join<aod::HfCandDstarsWPid, aod::HfD0FromDstar, aod::HfSelDstarToD0Pi, aod::HfCandDstarMcRec>;
  using CandidateDplus = soa::Join<aod::HfCand3ProngWPidPiKa, aod::HfSelDplusToPiKPi>;
  using CandidateDplusMc = soa::Join<aod::HfCand3ProngWPidPiKa, aod::HfSelDplusToPiKPi, aod::HfCand3ProngMcRec>;
  using CandidateDs = soa::Join<aod::HfCand3ProngWPidPiKa, aod::HfSelDsToKKPi>;
  using CandidateDsMc = soa::Join<CandidateDs, aod::HfCand3ProngMcRec>;
  using CandidateLc = soa::Join<aod::HfCand3ProngWPidPiKaPr, aod::HfSelLc>;
  using CandidateLcMc = soa::Join<aod::HfCand3ProngWPidPiKaPr, aod::HfSelLc, aod::HfCand3ProngMcRec>;
  using CandidateXic = soa::Join<aod::HfCandXic, aod::HfSelXicToXiPiPi>;
  using CandidateXicMc = soa::Join<aod::HfCandXic, aod::HfSelXicToXiPiPi, aod::HfCandXicMcRec>;
  using CandidateXicKf = soa::Join<aod::HfCandXic, aod::HfCandXicKF, aod::HfSelXicToXiPiPi>;
  using CandidateXicKfMc = soa::Join<aod::HfCandXic, aod::HfCandXicKF, aod::HfSelXicToXiPiPi, aod::HfCandXicMcRec>;

  using FemtoFullCollision = soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::CentFT0Ms>::iterator;
  using FemtoFullCollisionMc = soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::CentFT0Ms, aod::McCollisionLabels>::iterator;
  using FemtoMcgenCollisions = soa::Join<aod::McCollisions, o2::aod::MultsExtraMC>;
  using FemtoHFTracks = soa::Join<aod::FullTracks, aod::TracksDCA, aod::pidTPCFullEl, aod::pidTPCFullPi, aod::pidTPCFullKa, aod::pidTPCFullPr, aod::pidTPCFullDe, aod::pidTOFFullPi, aod::pidTOFFullKa, aod::pidTOFFullPr, aod::pidTOFFullDe, aod::TracksPidPi, aod::PidTpcTofFullPi, aod::TracksPidKa, aod::PidTpcTofFullKa, aod::TracksPidPr, aod::PidTpcTofFullPr>;
  using FemtoHFTrack = FemtoHFTracks::iterator;
  using FemtoHFMcTracks = soa::Join<aod::McTrackLabels, FemtoHFTracks>;
  using FemtoHFMcTrack = FemtoHFMcTracks::iterator;

  using Generated3ProngMc = soa::Join<aod::McParticles, aod::HfCand3ProngMcGen>;
  using Generated2ProngMc = soa::Join<aod::McParticles, aod::HfCand2ProngMcGen>;
  using GeneratedDstarMc = soa::Join<aod::McParticles, aod::HfCandDstarMcGen>;
  using GeneratedXicMc = soa::Join<aod::McParticles, aod::HfCandXicMcGen>;

  Filter filterSelectCandidateD0 = (aod::hf_sel_candidate_d0::isSelD0 >= generalCfg.selectionFlagHadron || aod::hf_sel_candidate_d0::isSelD0bar >= generalCfg.selectionFlagHadron);
  Filter filterSelectCandidateDstar = aod::hf_sel_candidate_dstar::isSelDstarToD0Pi == true;
  Filter filterSelectCandidateDplus = aod::hf_sel_candidate_dplus::isSelDplusToPiKPi >= generalCfg.selectionFlagHadron;
  Filter filterSelectCandidateDs = (aod::hf_sel_candidate_ds::isSelDsToKKPi >= generalCfg.selectionFlagHadron || aod::hf_sel_candidate_ds::isSelDsToPiKK >= generalCfg.selectionFlagHadron);
  Filter filterSelectCandidateLc = (aod::hf_sel_candidate_lc::isSelLcToPKPi >= generalCfg.selectionFlagHadron || aod::hf_sel_candidate_lc::isSelLcToPiKP >= generalCfg.selectionFlagHadron);
  Filter filterSelectCandidateXic = aod::hf_sel_candidate_xic::isSelXicToXiPiPi >= generalCfg.selectionFlagHadron;

  Preslice<GeneratedDstarMc> perMcCollision = aod::mcparticle::mcCollisionId;

  HistogramRegistry qaRegistry{"QAHistos", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry trackRegistry{"Tracks", {}, OutputObjHandlingPolicy::AnalysisObject};
  OutputObj<ZorroSummary> zorroSummary{"zorroSummary"};

  void init(InitContext&)
  {
    std::array<bool, 39> processes = {doprocessDataScToLcPi, doprocessDataScToLcPiWithML, doprocessMcScToLcPi, doprocessMcScToLcPiWithML, doprocessMcScToLcPiGen,
                                      doprocessDataDplusToPiKPi, doprocessMcDplusToPiKPi, doprocessDataDplusToPiKPiWithML, doprocessMcDplusToPiKPiWithML, doprocessMcDplusToPiKPiGen,
                                      doprocessDataDsToKKPi, doprocessMcDsToKKPi, doprocessDataDsToKKPiWithML, doprocessMcDsToKKPiWithML, doprocessMcDsToKKPiGen,
                                      doprocessDataLcToPKPi, doprocessMcLcToPKPi, doprocessDataLcToPKPiWithML, doprocessMcLcToPKPiWithML, doprocessMcLcToPKPiGen,
                                      doprocessDataD0ToPiK, doprocessMcD0ToPiK, doprocessDataD0ToPiKWithML, doprocessMcD0ToPiKWithML, doprocessMcD0ToPiKGen,
                                      doprocessDataDstarToD0Pi, doprocessMcDstarToD0Pi, doprocessDataDstarToD0PiWithML, doprocessMcDstarToD0PiWithML, doprocessMcDstarToD0PiGen,
                                      doprocessDataXicToXiPiPi, doprocessDataXicToXiPiPiKf, doprocessDataXicToXiPiPiWithML, doprocessDataXicToXiPiPiWithMLKf,
                                      doprocessMcXicToXiPiPi, doprocessMcXicToXiPiPiKf, doprocessMcXicToXiPiPiWithML, doprocessMcXicToXiPiPiWithMLKf, doprocessMcXicToXiPiPiGen};
    const int nProcesses = std::accumulate(processes.begin(), processes.end(), 0);
    const bool isSingleProcess = (nProcesses == 1);
    constexpr int GenRecProcessCount{2};
    const bool isMatchingGenRecPair = (nProcesses == GenRecProcessCount && ((doprocessMcDstarToD0PiGen && (doprocessMcDstarToD0Pi || doprocessMcDstarToD0PiWithML)) ||
                                                                            (doprocessMcDsToKKPiGen && (doprocessMcDsToKKPi || doprocessMcDsToKKPiWithML)) ||
                                                                            (doprocessMcDplusToPiKPiGen && (doprocessMcDplusToPiKPi || doprocessMcDplusToPiKPiWithML)) ||
                                                                            (doprocessMcLcToPKPiGen && (doprocessMcLcToPKPi || doprocessMcLcToPKPiWithML)) ||
                                                                            (doprocessMcXicToXiPiPiGen && (doprocessMcXicToXiPiPi || doprocessMcXicToXiPiPiKf || doprocessMcXicToXiPiPiWithML || doprocessMcXicToXiPiPiWithMLKf))));
    if (!isSingleProcess && !isMatchingGenRecPair) {
      LOGP(fatal, "Enable one process, or corresponding reconstructed and generated MC processes together.");
    }

    if ((doprocessDataScToLcPi || doprocessDataScToLcPiWithML || doprocessMcScToLcPi || doprocessMcScToLcPiWithML) &&
        (SigmacDeltaMassMin >= sigmacCfg.deltaMassMax.value || sigmacCfg.lcMassWindow.value <= 0.f || sigmacCfg.yMax.value <= 0.f)) {
      LOG(fatal) << "Invalid SigmaC mass or rapidity window.";
    }
    if (doprocessDataScToLcPi || doprocessDataScToLcPiWithML || doprocessMcScToLcPi || doprocessMcScToLcPiWithML) {
      qaRegistry.add("Sigmac/hPtVsDeltaMass", ";pT(SigmaC) (GeV/c);DeltaM (GeV/c2)", kTH2F, {{180, 0., 36.}, {300, 0.138, 0.198}});
      qaRegistry.add("Sigmac/hLcMass", ";M(Lc) (GeV/c2);Entries", kTH1F, {{300, 2.15, 2.42}});
      qaRegistry.add("Sigmac/hSoftPiPt", ";pT(soft pi) (GeV/c);Entries", kTH1F, {{200, 0., 2.}});
    }

    int const cutBits = 8 * sizeof(o2::aod::femtodreamparticle::cutContainerType);
    trackRegistry.add("AnalysisQA/CutCounter", "; Bit; Counter", kTH1F, {{cutBits + 1, -0.5, cutBits + 0.5}});

    // event QA histograms
    constexpr int EventTypes = PairSelected + 1;
    std::array<std::string, EventTypes> labels;
    labels[Event::All] = "All events";
    labels[Event::RejEveSel] = "rejected by event selection";
    labels[Event::RejNoTracksAndCharm] = "rejected by no tracks and charm";
    labels[Event::TrackSelected] = "with tracks ";
    labels[Event::CharmSelected] = "with charm hadrons ";
    labels[Event::PairSelected] = "with pairs";

    static const AxisSpec axisEvents = {EventTypes, 0.5, EventTypes + 0.5, ""};
    qaRegistry.add("hEventQA", "Events;;entries", HistType::kTH1F, {axisEvents});
    for (int iBin = 0; iBin < EventTypes; iBin++) {
      qaRegistry.get<TH1>(HIST("hEventQA"))->GetXaxis()->SetBinLabel(iBin + 1, labels[iBin].data());
    }

    trackCuts.setSelection(trackCfg.trkCharge, femtoDreamTrackSelection::kSign, femtoDreamSelection::kEqual);
    trackCuts.setSelection(trackCfg.trkPtmin, femtoDreamTrackSelection::kpTMin, femtoDreamSelection::kLowerLimit);
    trackCuts.setSelection(trackCfg.trkPtmax, femtoDreamTrackSelection::kpTMax, femtoDreamSelection::kUpperLimit);
    trackCuts.setSelection(trackCfg.trkEta, femtoDreamTrackSelection::kEtaMax, femtoDreamSelection::kAbsUpperLimit);
    trackCuts.setSelection(trackCfg.trkTPCnclsMin, femtoDreamTrackSelection::kTPCnClsMin, femtoDreamSelection::kLowerLimit);
    trackCuts.setSelection(trackCfg.trkTPCfCls, femtoDreamTrackSelection::kTPCfClsMin, femtoDreamSelection::kLowerLimit);
    trackCuts.setSelection(trackCfg.trkTPCcRowsMin, femtoDreamTrackSelection::kTPCcRowsMin, femtoDreamSelection::kLowerLimit);
    trackCuts.setSelection(trackCfg.trkTPCsCls, femtoDreamTrackSelection::kTPCsClsMax, femtoDreamSelection::kUpperLimit);
    trackCuts.setSelection(trackCfg.trkITSnclsMin, femtoDreamTrackSelection::kITSnClsMin, femtoDreamSelection::kLowerLimit);
    trackCuts.setSelection(trackCfg.trkITSnclsIbMin, femtoDreamTrackSelection::kITSnClsIbMin, femtoDreamSelection::kLowerLimit);
    trackCuts.setSelection(trackCfg.trkDCAxyMax, femtoDreamTrackSelection::kDCAxyMax, femtoDreamSelection::kAbsUpperLimit);
    trackCuts.setSelection(trackCfg.trkDCAzMax, femtoDreamTrackSelection::kDCAzMax, femtoDreamSelection::kAbsUpperLimit);
    trackCuts.setSelection(trackCfg.trkPIDnSigmaMax, femtoDreamTrackSelection::kPIDnSigmaMax, femtoDreamSelection::kAbsUpperLimit);
    trackCuts.setPIDSpecies(trackCfg.trkPIDspecies);
    trackCuts.setnSigmaPIDOffset(trackCfg.trkPIDnSigmaOffsetTPC, trackCfg.trkPIDnSigmaOffsetTOF);
    trackCuts.init<aod::femtodreamparticle::ParticleType::kTrack, aod::femtodreamparticle::TrackType::kNoChild, aod::femtodreamparticle::cutContainerType>(&qaRegistry, &trackRegistry);

    runNumber = 0;
    magField = 0.0;
    /// Initializing CCDB
    ccdb->setURL(ccdbCfg.ccdbUrl);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();

    hfEvSel.init(qaRegistry, &zorroSummary); // collision monitoring

    int64_t const now = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
    ccdb->setCreatedNotAfter(now);

    bool useLcMl = doprocessDataLcToPKPiWithML || doprocessMcLcToPKPiWithML || doprocessDataScToLcPiWithML || doprocessMcScToLcPiWithML;
    bool useDplusMl = doprocessDataDplusToPiKPiWithML || doprocessMcDplusToPiKPiWithML;
    bool useDsMl = doprocessDataDsToKKPiWithML || doprocessMcDsToKKPiWithML;
    bool useD0Ml = doprocessDataD0ToPiKWithML || doprocessMcD0ToPiKWithML;
    bool useDstarMl = doprocessDataDstarToD0PiWithML || doprocessMcDstarToD0PiWithML;
    bool useXicMl = doprocessDataXicToXiPiPiWithML || doprocessMcXicToXiPiPiWithML || doprocessDataXicToXiPiPiWithMLKf || doprocessMcXicToXiPiPiWithMLKf;

    if (mlCfg.applyMlMode == FillMlFromNewBDT) {

      auto setupFeatures = [&](auto& hfResponse, bool useMlFlag) {
        if (!useMlFlag) {
          return;
        }
        hfResponse.configure(mlCfg.binsPtMl, mlCfg.cutsMl, mlCfg.cutDirMl, mlCfg.nClassesMl);
        hfResponse.cacheInputFeaturesIndices(mlCfg.namesInputFeatures);
      };

      setupFeatures(hfMlResponseLc, useLcMl);
      setupFeatures(hfMlResponseDplus, useDplusMl);
      setupFeatures(hfMlResponseDs, useDsMl);
      setupFeatures(hfMlResponseD0, useD0Ml);
      setupFeatures(hfMlResponseDstar, useDstarMl);
      setupFeatures(hfMlResponseXic, useXicMl);

      const bool useAnyMl = useLcMl || useDplusMl || useDsMl || useD0Ml || useDstarMl || useXicMl;
      if (ccdbCfg.loadModelsFromCCDB && useAnyMl) {
        ccdbApi.init(ccdbCfg.ccdbUrl);
      }

      auto initModel = [&](auto& hfResponse, bool useMlFlag) {
        if (!useMlFlag) {
          return;
        }

        if (ccdbCfg.loadModelsFromCCDB) {
          hfResponse.setModelPathsCCDB(ccdbCfg.onnxFileNames, ccdbApi, ccdbCfg.modelPathsCCDB, ccdbCfg.timestampCCDB);
        } else {
          hfResponse.setModelPathsLocal(ccdbCfg.onnxFileNames);
        }
        hfResponse.init();
      };

      initModel(hfMlResponseLc, useLcMl);
      initModel(hfMlResponseDplus, useDplusMl);
      initModel(hfMlResponseDs, useDsMl);
      initModel(hfMlResponseD0, useD0Ml);
      initModel(hfMlResponseDstar, useDstarMl);
      initModel(hfMlResponseXic, useXicMl);
    }
  }

  // -------------------------
  // Kaon PID selection
  // -------------------------
  template <typename TrackType>
  bool isTrackKaonPidSelected(const TrackType& track)
  {
    const float pTrack = track.p();

    // =========================
    // Method 1: Tpc-only
    // =========================
    bool isTrackKaonPidMethod1 = true;

    if (pTrack >= kaonPidSel.pTrackMethod1Max) {
      isTrackKaonPidMethod1 = false;
    }
    if (std::abs(track.tpcNSigmaKa()) >= kaonPidSel.nSigmaTpcKaMax) {
      isTrackKaonPidMethod1 = false;
    }
    if (pTrack >= kaonPidSel.pTrackExcludeMin && pTrack <= kaonPidSel.pTrackExcludeMax) {
      isTrackKaonPidMethod1 = false;
    }
    if (pTrack > kaonPidSel.pTrackPiRejMin && std::abs(track.tpcNSigmaPi()) <= kaonPidSel.nSigmaTpcPiMin) {
      isTrackKaonPidMethod1 = false;
    }
    if (pTrack > kaonPidSel.pTrackElRejMin && std::abs(track.tpcNSigmaEl()) <= kaonPidSel.nSigmaTpcElMin) {
      isTrackKaonPidMethod1 = false;
    }

    // =========================
    // Method 2: Tpc+Tof combined
    // =========================
    bool isTrackKaonPidMethod2 = true;

    if (pTrack > kaonPidSel.pTrackMethod1Max && !track.hasTOF()) {
      isTrackKaonPidMethod2 = false;
    }

    const float nSigmaCombKa = std::hypot(track.tpcNSigmaKa(), track.tofNSigmaKa());
    const float nSigmaCombPi = std::hypot(track.tpcNSigmaPi(), track.tofNSigmaPi());

    if (std::abs(nSigmaCombKa) >= kaonPidSel.nSigmaCombKaMax) {
      isTrackKaonPidMethod2 = false;
    }

    if (pTrack > kaonPidSel.pTrackTightMin) {
      if (std::abs(nSigmaCombKa) >= kaonPidSel.nSigmaCombKaTightMax) {
        isTrackKaonPidMethod2 = false;
      }
      if (std::abs(nSigmaCombPi) <= kaonPidSel.nSigmaCombPiMax) {
        isTrackKaonPidMethod2 = false;
      }
    }

    // OR between the two PID methods
    return isTrackKaonPidMethod1 || isTrackKaonPidMethod2;
  }

  /// Function to retrieve the nominal magnetic field in kG (0.1T) and convert it directly to T
  void getMagneticFieldTesla(const aod::BCsWithTimestamps::iterator& bc)
  {
    initCCDB(bc, runNumber, ccdb, !generalCfg.isRun3 ? ccdbCfg.ccdbPathGrp : ccdbCfg.ccdbPathGrpMag, lut, !generalCfg.isRun3);
  }

  /// Calculate the transverse sphericity of a collision from its primary-vertex contributors with |eta| < 0.8
  /// \return sphericity between 0 (jet-like) and 1 (isotropic), 2 if there are fewer than 3 tracks
  template <typename TrackType>
  float getSphericity(TrackType const& tracks)
  {
    constexpr int NumTracksMin{3};
    constexpr float AbsEtaMax{0.8f};
    constexpr float Undefined{2.f};
    int nTracks{0};
    double sumPt{0.};
    double sumXX{0.}; // elements of the transverse momentum tensor, weighted with 1/pT
    double sumYY{0.};
    double sumXY{0.};
    for (const auto& track : tracks) {
      if (!track.isPVContributor() || track.pt() < generalCfg.sphericityPtMin || std::abs(track.eta()) > AbsEtaMax) {
        continue;
      }
      sumPt += track.pt();
      sumXX += track.px() * track.px() / track.pt();
      sumYY += track.py() * track.py() / track.pt();
      sumXY += track.px() * track.py() / track.pt();
      ++nTracks;
    }
    if (nTracks < NumTracksMin) {
      return Undefined;
    }
    // The sum of the eigenvalues lambda1 > lambda2 is sumPt, so that 2 * lambda2 / (lambda1 + lambda2) is:
    return static_cast<float>(1. - std::hypot(sumXX - sumYY, 2. * sumXY) / sumPt);
  }

  template <typename ParticleType>
  void fillDebugParticle(ParticleType const& particle)
  {
    tables.outputDebugParts(particle.sign(),
                            static_cast<uint8_t>(particle.tpcNClsFound()),
                            particle.tpcNClsFindable(),
                            static_cast<uint8_t>(particle.tpcNClsCrossedRows()),
                            particle.tpcNClsShared(),
                            particle.tpcInnerParam(),
                            particle.itsNCls(),
                            particle.itsNClsInnerBarrel(),
                            particle.dcaXY(),
                            particle.dcaZ(),
                            particle.tpcSignal(),
                            particle.tpcNSigmaEl(),
                            particle.tpcNSigmaPi(),
                            particle.tpcNSigmaKa(),
                            particle.tpcNSigmaPr(),
                            particle.tpcNSigmaDe(),
                            -999.,
                            -999.,
                            -999.,
                            particle.tofNSigmaPi(),
                            particle.tofNSigmaKa(),
                            particle.tofNSigmaPr(),
                            particle.tofNSigmaDe(),
                            -999., -999., -999., -999.,
                            -999., -999., -999., -999.,
                            -999., -999., -999., -999.,
                            -999., -999., -999., -999.,
                            -999., -999., -999., -999.,
                            -999., -999., -999.);
  }

  // Ds1(2536) and Ds2*(2573) are injected excited charm-strange mesons in the
  // resonance-enhanced MC; check whether a particle comes from their decay chain.
  template <typename T>
  static bool hasDsResonanceAncestor(T const& particles, typename T::iterator const& particle)
  {
    constexpr int MaxElementaryPdg{100};
    std::vector<int64_t> pending;
    std::vector<int64_t> visited{particle.globalIndex()};
    if (particle.has_mothers()) {
      for (const auto& id : particle.mothersIds()) {
        pending.push_back(id);
      }
    }
    while (!pending.empty()) {
      const auto id = pending.back();
      pending.pop_back();
      if (id < static_cast<int64_t>(particles.offset()) ||
          id - static_cast<int64_t>(particles.offset()) >= static_cast<int64_t>(particles.size()) ||
          std::find(visited.begin(), visited.end(), id) != visited.end()) {
        continue;
      }
      visited.push_back(id);
      const auto mother = particles.rawIteratorAt(id - particles.offset());
      const int absPdg = std::abs(mother.pdgCode());
      if (absPdg == o2::constants::physics::Pdg::kDS1 || absPdg == o2::constants::physics::Pdg::kDS2Star) {
        return true;
      }
      if (absPdg <= MaxElementaryPdg || RecoDecay::isDiquark(absPdg)) {
        continue;
      }
      if (mother.has_mothers()) {
        for (const auto& parentId : mother.mothersIds()) {
          pending.push_back(parentId);
        }
      }
    }
    return false;
  }

  // Strong-decay kaons may be physical primaries, so inspect phi ancestry first.
  template <typename T>
  static bool hasPhiAncestor(T const& particles, typename T::iterator const& particle)
  {
    constexpr int MaxElementaryPdg{100};
    std::vector<int64_t> pending;
    std::vector<int64_t> visited{particle.globalIndex()};
    if (particle.has_mothers()) {
      for (const auto& id : particle.mothersIds()) {
        pending.push_back(id);
      }
    }
    while (!pending.empty()) {
      const auto id = pending.back();
      pending.pop_back();
      if (id < static_cast<int64_t>(particles.offset()) ||
          id - static_cast<int64_t>(particles.offset()) >= static_cast<int64_t>(particles.size()) ||
          std::find(visited.begin(), visited.end(), id) != visited.end()) {
        continue;
      }
      visited.push_back(id);
      const auto mother = particles.rawIteratorAt(id - particles.offset());
      const int absPdg = std::abs(mother.pdgCode());
      if (absPdg == o2::constants::physics::Pdg::kPhi) {
        return true;
      }
      // Stop at the partonic boundary of the hadron decay chain.
      if (absPdg <= MaxElementaryPdg || RecoDecay::isDiquark(absPdg)) {
        continue;
      }
      if (mother.has_mothers()) {
        for (const auto& parentId : mother.mothersIds()) {
          pending.push_back(parentId);
        }
      }
    }
    return false;
  }

  /// Check whether a particle comes from a heavy-flavour decay chain
  /// \param bHadronAncestorId global index of the beauty-hadron ancestor for a beauty-hadron decay chain, -1 otherwise
  template <typename T>
  static bool isFromHeavyFlavour(T const& particles, typename T::iterator const& particle, int64_t& bHadronAncestorId)
  {
    bHadronAncestorId = -1;
    std::vector<int> idxBhadMothers{};
    const auto hfOrigin = RecoDecay::getParticleOrigin(particles, particle, false, &idxBhadMothers);
    if (hfOrigin == RecoDecay::OriginType::NonPrompt && !idxBhadMothers.empty()) {
      bHadronAncestorId = idxBhadMothers.front();
    }
    return hfOrigin != RecoDecay::OriginType::None;
  }

  /// Classify true kaons from the correct collision for the DCA templates.
  /// \param bHadronAncestorId for kaons from a beauty-hadron decay chain, global index of the beauty-hadron ancestor, -1 otherwise
  template <typename T>
  static int getKaonOrigin(T const& particles, typename T::iterator const& particle, int64_t& bHadronAncestorId)
  {
    using namespace o2::aod::femtodreamMCparticle;
    constexpr int GenFromTransport = -1;
    bHadronAncestorId = -1;
    if (particle.getProcess() == TMCProcess::kPHInhelastic && particle.getGenStatusCode() == GenFromTransport) {
      return kMaterial;
    }
    // HF decay products can be physical primaries. Check their ancestry first.
    if (isFromHeavyFlavour(particles, particle, bHadronAncestorId)) {
      return kSecondaryFromHF;
    }
    // Keep HF -> phi -> K in HF
    if (hasPhiAncestor(particles, particle)) {
      return kSecondaryFromPhi;
    }
    if (particle.isPhysicalPrimary()) {
      return kPrimary;
    }
    if (particle.getProcess() == TMCProcess::kPDecay && particle.getGenStatusCode() == GenFromTransport && particle.has_mothers()) {
      return kSecondaryFromLF;
    }
    return kElse;
  }

  /// Check whether a mother in the MC record exists before the hadronisation, i.e. is not part of a decay chain
  template <typename T>
  static bool isBeforeHadronisation(T const& mother)
  {
    constexpr int HepMcStatusBeam{4};
    constexpr int PdgDivisorGeneratorSpecific{100000};
    constexpr int PdgPrefixGeneratorSpecific{99}; // 99xxxxx: diffractive systems and colour-octet states in PYTHIA
    const int absPdg = std::abs(mother.pdgCode());
    return mother.getHepMCStatusCode() == HepMcStatusBeam ||
           absPdg <= RecoDecay::PdgQuarkMax ||
           (absPdg >= RecoDecay::PdgBosonMin && absPdg <= RecoDecay::PdgBosonMax && absPdg != kGamma) ||
           absPdg / PdgDivisorGeneratorSpecific == PdgPrefixGeneratorSpecific ||
           RecoDecay::isDiquark(absPdg);
  }

  /// Get the direct mother of a particle in its decay chain
  /// \return global index of the mother, -1 for particles from the hadronisation
  template <typename T>
  static int64_t getDecayMother(T const& particles, typename T::iterator const& particle)
  {
    if (!particle.has_mothers()) {
      return -1;
    }
    for (const auto& idMother : particle.mothersIds()) {
      if (!isBeforeHadronisation(particles.rawIteratorAt(idMother - particles.offset()))) {
        return idMother;
      }
    }
    return -1;
  }

  /// Check whether a particle is a hadron with charm as the heaviest quark, including the excited states
  static bool isCharmHadron(const int pdgCode)
  {
    constexpr int Base{10};
    const int absPdg = std::abs(pdgCode);
    if (absPdg >= o2::constants::physics::Pdg::kDeuteron) { // nuclei
      return false;
    }
    // The first quark in the code is the heaviest one.
    const int quarkBaryon = absPdg / RecoDecay::PdgDivisorBaryon % Base; // 0 for mesons
    const int quarkMeson = absPdg / RecoDecay::PdgDivisorMeson % Base;
    return (quarkBaryon > 0 ? quarkBaryon : quarkMeson) == kCharm;
  }

  /// Get the first parton after the initial collision in the history of a particle. Particles with the same parton are treated as products of the same parton-parton scattering.
  /// Only the first mother is followed at each step, as in the PWGCF femtoscopy framework.
  /// \param idParticle  global index of the particle
  /// \return global index of the parton, -1 if there is none
  template <typename T>
  static int64_t getPartonicAncestor(T const& particles, int64_t idParticle)
  {
    constexpr int MaxSteps{1000}; // protection against loops in the MC record
    int64_t idParton{-1};
    std::vector<int64_t> idsMothers;
    for (int iStep = 0; iStep < MaxSteps; ++iStep) {
      idsMothers.clear();
      RecoDecay::getOrderedMotherIds(particles.rawIteratorAt(idParticle - particles.offset()), idsMothers, true);
      if (idsMothers.empty()) {
        break;
      }
      idParticle = idsMothers.front();
      const int absPdg = std::abs(particles.rawIteratorAt(idParticle - particles.offset()).pdgCode());
      if (absPdg <= kTop || absPdg == kGluon) {
        idParton = idParticle;
      }
    }
    return idParton;
  }

  /// Fill the generated kinematics of a particle and its history
  /// \param table  table to be filled
  /// \param particles  table with MC particles
  /// \param idParticle  global index of the particle, -1 without a matched MC particle
  /// \param extraColumns  values of the columns that do not exist in the other tables with the MC truth
  template <typename TableType, typename T, typename... ExtraColumns>
  static void fillMcTruth(TableType& table, T const& particles, const int64_t idParticle, ExtraColumns const&... extraColumns)
  {
    constexpr float Undefined{-999.f};
    constexpr int MaxDecays{100}; // protection against loops in the MC record
    if (idParticle < 0) {
      table(0, Undefined, Undefined, Undefined, 0, 0, -1, -1, -1, extraColumns...);
      return;
    }
    // follow the decay chain up to the hadronisation
    int64_t idAncestor{idParticle};
    int64_t idCharmHadron{-1};
    int64_t idNext{idParticle};
    for (int iDecay = 0; idNext >= 0 && iDecay < MaxDecays; ++iDecay) {
      idAncestor = idNext;
      const auto ancestor = particles.rawIteratorAt(idAncestor - particles.offset());
      if (idCharmHadron < 0 && isCharmHadron(ancestor.pdgCode())) {
        idCharmHadron = idAncestor;
      }
      idNext = getDecayMother(particles, ancestor);
    }
    const auto particle = particles.rawIteratorAt(idParticle - particles.offset());
    const auto idMother = getDecayMother(particles, particle);
    table(particle.pdgCode(),
          particle.pt(),
          particle.eta(),
          particle.phi(),
          idMother >= 0 ? particles.rawIteratorAt(idMother - particles.offset()).pdgCode() : 0,
          particles.rawIteratorAt(idAncestor - particles.offset()).pdgCode(),
          static_cast<int>(idAncestor),
          static_cast<int>(idCharmHadron),
          static_cast<int>(getPartonicAncestor(particles, idParticle)),
          extraColumns...);
  }

  template <typename CollisionType, typename ParticleType>
  void fillMcParticle(CollisionType const& col, ParticleType const& particle, o2::aod::femtodreamparticle::ParticleType fdparttype, aod::McParticles const& mcParticles)
  {
    if (particle.has_mcParticle()) {
      // get corresponding MC particle and its info
      auto particleMc = particle.mcParticle();
      auto pdgCode = particleMc.pdgCode();
      int particleOrigin = 99;
      int pdgCodeMother = -1;
      constexpr int GenFromTransport = -1; // -1 if a particle produced during transport
      int64_t bHadronAncestorId = -1;
      // get list of mothers, but it could be empty (for example in case of injected light nuclei)
      auto motherparticlesMc = particleMc.template mothers_as<aod::McParticles>();
      // check pdg code
      // if this fails, the particle is a fake
      if (std::abs(pdgCode) == std::abs(trackCfg.trkPDGCode.value)) {
        // check first if particle is from pile up
        // check if the collision associated with the particle is the same as the analyzed collision by checking their Ids
        if ((col.has_mcCollision() && (particleMc.mcCollisionId() != col.mcCollisionId())) || !col.has_mcCollision()) {
          particleOrigin = aod::femtodreamMCparticle::ParticleOriginMCTruth::kWrongCollision;
        } else if (std::abs(pdgCode) == kKPlus) {
          particleOrigin = getKaonOrigin(mcParticles, particleMc, bHadronAncestorId);
          if (bHadronAncestorId >= 0) {
            // For kaons from beauty-hadron decays store the PDG code of the beauty-hadron ancestor instead of the direct mother.
            // The task uses it to split the HF DCA template into charm and beauty origin.
            pdgCodeMother = mcParticles.rawIteratorAt(bHadronAncestorId - mcParticles.offset()).pdgCode();
          } else if (!motherparticlesMc.empty()) {
            pdgCodeMother = motherparticlesMc.front().pdgCode();
          }
          // pions from heavy-flavour decays are physical primaries, so check their ancestry before the primary flag
          // (pions from weak decays of strange hadrons stay secondaries, also if the strange hadron comes from a heavy-flavour decay)
        } else if (trackCfg.trkPionsFromHf && std::abs(pdgCode) == kPiPlus && particleMc.isPhysicalPrimary() && isFromHeavyFlavour(mcParticles, particleMc, bHadronAncestorId)) {
          particleOrigin = aod::femtodreamMCparticle::ParticleOriginMCTruth::kSecondaryFromHF;
          // as for kaons: PDG code of the beauty-hadron ancestor for beauty-hadron decays, of the direct mother otherwise
          if (bHadronAncestorId >= 0) {
            pdgCodeMother = mcParticles.rawIteratorAt(bHadronAncestorId - mcParticles.offset()).pdgCode();
          } else if (!motherparticlesMc.empty()) {
            pdgCodeMother = motherparticlesMc.front().pdgCode();
          }
          // check if particle is primary
        } else if (particleMc.isPhysicalPrimary()) {
          particleOrigin = aod::femtodreamMCparticle::ParticleOriginMCTruth::kPrimary;
          // check if particle is secondary
          // particle is from a decay -> getProcess() == 4
          // particle is generated during transport -> getGenStatusCode() == -1
          // list of mothers is not empty
        } else if (particleMc.getProcess() == TMCProcess::kPDecay && particleMc.getGenStatusCode() == GenFromTransport && !motherparticlesMc.empty()) {
          // get direct mother
          const auto& motherparticleMc = motherparticlesMc.front();
          pdgCodeMother = motherparticleMc.pdgCode();
          particleOrigin = checkDaughterType(fdparttype, motherparticleMc.pdgCode(), pdgCode);
          // check if particle is material
          // particle is from inelastic hadronic interaction -> getProcess() == 23
          // particle is generated during transport -> getGenStatusCode() == -1
        } else if (particleMc.getProcess() == TMCProcess::kPHInhelastic && particleMc.getGenStatusCode() == GenFromTransport) {
          particleOrigin = aod::femtodreamMCparticle::ParticleOriginMCTruth::kMaterial;
          // cross check to see if we missed a case
        } else {
          particleOrigin = aod::femtodreamMCparticle::ParticleOriginMCTruth::kElse;
        }
        // if pdg code is wrong, particle is fake
      } else {
        particleOrigin = aod::femtodreamMCparticle::ParticleOriginMCTruth::kFake;
      }

      tables.outputPartsMc(particleOrigin, pdgCode, particleMc.pt(), particleMc.eta(), particleMc.phi());
      tables.outputPartsMcLabels(tables.outputPartsMc.lastIndex());
      if (generalCfg.isDebug) {
        tables.outputPartsExtMcLabels(tables.outputPartsMc.lastIndex());
        tables.outputDebugPartsMc(pdgCodeMother);
      }
    } else {
      tables.outputPartsMcLabels(-1);
      if (generalCfg.isDebug) {
        tables.outputPartsExtMcLabels(-1);
      }
    }
  }

  template <typename CollisionType>
  void fillMcCollision(CollisionType const& col)
  {
    if (col.has_mcCollision()) {
      // auto genMCcol = col.template mcCollision_as<FemtoMcgenCollisions>();
      // tables.outputMcCollision(genMCcol.multMCNParticlesEta08());
      tables.outputCollsMcLabels((doprocessMcDstarToD0PiGen || doprocessMcDplusToPiKPiGen || doprocessMcDsToKKPiGen || doprocessMcLcToPKPiGen || doprocessMcXicToXiPiPiGen) ? -1 : tables.outputMcCollision.lastIndex());
    } else {
      tables.outputCollsMcLabels(-1);
    }
  }

  /// \tparam FillTruth  true to fill the table with the generated kinematics and the decay chain of the tracks (MC only)
  template <bool IsMc = false, bool FillTruth = false, typename TrackType, typename CollisionType>
  bool fillTracksForCharmHadron(CollisionType const& col, TrackType const& tracks, aod::McParticles const* mcParticles = nullptr)
  {

    std::vector<int> const childIDs = {0, 0}; // these IDs are necessary to keep track of the children
    // std::vector<int> tmpIDtrack;        // this vector keeps track of the matching of the primary track table row <-> aod::track table global index
    bool fIsTrackFilled = false;

    for (const auto& track : tracks) {
      /// if the most open selection criteria are not fulfilled there is no
      /// point looking further at the track
      if (!trackCuts.isSelectedMinimal(track)) {
        continue;
      }

      trackCuts.fillQA<aod::femtodreamparticle::ParticleType::kTrack, aod::femtodreamparticle::TrackType::kNoChild, true>(track);
      // the bit-wise container of the systematic variations is obtained
      auto cutContainer = trackCuts.getCutContainer<false, aod::femtodreamparticle::cutContainerType>(track, track.pt(), track.eta(), sqrtf(powf(track.dcaXY(), 2.f) + powf(track.dcaZ(), 2.f)));
      auto bc = col.template bc_as<aod::BCsWithTimestamps>();
      int64_t timeStamp = bc.timestamp();
      // track global index
      tables.outputPartsIndex(track.globalIndex());
      tables.outputPartsTime(timeStamp);
      // now the table is filled

      if (trackCfg.trkPDGCode == kKPlus) {
        const auto pidTrackPassBit = static_cast<aod::femtodreamparticle::cutContainerType>(isTrackKaonPidSelected(track));

        tables.outputParts(tables.outputCollision.lastIndex(),
                           track.pt(),
                           track.eta(),
                           track.phi(),
                           aod::femtodreamparticle::ParticleType::kTrack,
                           cutContainer.at(femtoDreamTrackSelection::TrackContainerPosition::kCuts),
                           pidTrackPassBit,
                           track.dcaXY(), childIDs, 0, 0);
      } else {
        tables.outputParts(tables.outputCollision.lastIndex(),
                           track.pt(),
                           track.eta(),
                           track.phi(),
                           aod::femtodreamparticle::ParticleType::kTrack,
                           cutContainer.at(femtoDreamTrackSelection::TrackContainerPosition::kCuts),
                           cutContainer.at(femtoDreamTrackSelection::TrackContainerPosition::kPID),
                           track.dcaXY(), childIDs, 0, 0);
      }

      fIsTrackFilled = true;
      // tmpIDtrack.push_back(track.globalIndex());
      if (generalCfg.isDebug.value) {
        fillDebugParticle(track);
      }

      if constexpr (IsMc) {
        fillMcParticle(col, track, o2::aod::femtodreamparticle::ParticleType::kTrack, *mcParticles);
      }
      if constexpr (FillTruth) {
        fillMcTruth(tables.rowTruthPart, *mcParticles, track.has_mcParticle() ? track.mcParticleId() : -1);
      }
    }
    return fIsTrackFilled;
  }

  template <DecayChannel Channel, bool IsMc, bool UseCharmMl, typename TrackType, typename CollisionType, typename CandType>
  void fillCharmHadronTable(CollisionType const& col, TrackType const& tracks, CandType const& candidates, aod::McParticles const* mcParticles = nullptr)
  {
    const auto vtxZ = col.posZ();
    const auto sizeCand = candidates.size();
    const auto spher = getSphericity(tracks);
    float mult = 0;
    int multNtr = 0;
    if (generalCfg.isRun3) {
      if (generalCfg.useCent) {
        mult = col.centFT0M();
      } else {
        mult = 0;
      }
      multNtr = col.multNTracksPV();
    } else {
      mult = 1; // multiplicity percentile is know in Run 2
      multNtr = col.multTracklets();
    }

    const auto rejectionMask = hfEvSel.getHfCollisionRejectionMask<true, CentralityEstimator::None, aod::BCsWithTimestamps>(col, mult, ccdb, qaRegistry);

    qaRegistry.fill(HIST("hEventQA"), 1 + Event::All);

    /// monitor the satisfied event selections
    hfEvSel.fillHistograms(col, rejectionMask, mult);
    if (rejectionMask != 0) {
      /// at least one event selection not satisfied --> reject the candidate
      qaRegistry.fill(HIST("hEventQA"), 1 + Event::RejEveSel);
      return;
    }

    if (isNoSelectedTracks(col, tracks, trackCuts) && sizeCand <= 0) {
      qaRegistry.fill(HIST("hEventQA"), 1 + Event::RejNoTracksAndCharm);
      return;
    }

    tables.outputCollision(vtxZ, mult, multNtr, spher, magField);
    if constexpr (IsMc) {
      fillMcCollision(col);
    }

    bool isTrackFilled = false;
    bool isSelectedMlLcToPKPi = true;
    bool isSelectedMlLcToPiKP = true;
    bool isSelectedMlDplusToPiKPi = true;
    bool isSelectedMlD0ToPiK = true;
    bool isSelectedMlD0barToKPi = true;
    bool isSelectedMlDstarToD0Pi = true;

    constexpr bool IsThreeProng = Channel == DecayChannel::DplusToPiKPi || Channel == DecayChannel::LcToPKPi || Channel == DecayChannel::DsToKKPi;
    if constexpr (IsThreeProng) {
      tables.rowCandCharm3Prong.reserve(tables.rowCandCharm3Prong.lastIndex() + sizeCand * 2 + 1);
    } else if constexpr (Channel == DecayChannel::D0ToPiK) {
      tables.rowCandCharm2Prong.reserve(tables.rowCandCharm2Prong.lastIndex() + sizeCand * 2 + 1);
    } else if constexpr (Channel == DecayChannel::DstarToD0Pi) {
      tables.rowCandCharmDstar.reserve(tables.rowCandCharmDstar.lastIndex() + sizeCand + 1);
    }

    // For Ds, only set the mixing mask if a mass hypothesis survives the selection below.
    bool hasCharm = Channel != DecayChannel::DsToKKPi && sizeCand > 0;
    for (const auto& candidate : candidates) {
      outputMlD0 = {-1.0f, -1.0f, -1.0f};
      outputMlD0bar = {-1.0f, -1.0f, -1.0f};
      outputMlDplus = {-1.0f, -1.0f, -1.0f};
      outputMlDstar = {-1.0f, -1.0f, -1.0f};
      outputMlPKPi = {-1.0f, -1.0f, -1.0f};
      outputMlPiKP = {-1.0f, -1.0f, -1.0f};
      auto trackPos1 = candidate.template prong0_as<TrackType>(); // positive daughter (negative for the antiparticles)
      auto trackNeg = candidate.template prong1_as<TrackType>();  // negative daughter (positive for the antiparticles)

      auto bc = col.template bc_as<aod::BCsWithTimestamps>();
      int64_t timeStamp = bc.timestamp();

      auto fillTable = [&](int candFlag,
                           int functionSelection,
                           float bdtScoreBkg,
                           float bdtScorePrompt,
                           float bdtScoreFd) {
        if (functionSelection >= 1) {
          const auto candMask = 1u << static_cast<uint32_t>(candFlag);
          if constexpr (IsThreeProng) {
            hasCharm = true;
            auto trackPos2 = candidate.template prong2_as<TrackType>();
            tables.rowCandCharm3Prong(
              tables.outputCollision.lastIndex(),
              timeStamp,
              trackPos1.sign() + trackNeg.sign() + trackPos2.sign(),
              trackPos1.globalIndex(),
              trackNeg.globalIndex(),
              trackPos2.globalIndex(),
              trackPos1.pt(),
              trackNeg.pt(),
              trackPos2.pt(),
              trackPos1.eta(),
              trackNeg.eta(),
              trackPos2.eta(),
              trackPos1.phi(),
              trackNeg.phi(),
              trackPos2.phi(),
              candMask,
              bdtScoreBkg,
              bdtScorePrompt,
              bdtScoreFd);

          } else if constexpr (Channel == DecayChannel::D0ToPiK) {
            int signD0 = -999;
            if (candFlag == static_cast<int>(D0CandFlag::D0)) {
              signD0 = +1;
            } else if (candFlag == static_cast<int>(D0CandFlag::D0Bar)) {
              signD0 = -1;
            } else if (candFlag == static_cast<int>(D0CandFlag::Reflected)) {
              signD0 = 0;
            } else {
              LOG(error) << "Unexpected candFlag = " << candFlag;
            }
            tables.rowCandCharm2Prong(
              tables.outputCollision.lastIndex(),
              timeStamp,
              signD0,
              trackPos1.globalIndex(),
              trackNeg.globalIndex(),
              trackPos1.pt(),
              trackNeg.pt(),
              trackPos1.eta(),
              trackNeg.eta(),
              trackPos1.phi(),
              trackNeg.phi(),
              candMask,
              bdtScoreBkg,
              bdtScorePrompt,
              bdtScoreFd);
          } else if constexpr (Channel == DecayChannel::DstarToD0Pi) {
            auto trackPos2 = candidate.template prongPi_as<TrackType>();
            tables.rowCandCharmDstar(
              tables.outputCollision.lastIndex(),
              timeStamp,
              candidate.template prongPi_as<TrackType>().sign(),
              trackPos1.globalIndex(),
              trackNeg.globalIndex(),
              trackPos2.globalIndex(),
              trackPos1.pt(),
              trackNeg.pt(),
              trackPos2.pt(),
              trackPos1.eta(),
              trackNeg.eta(),
              trackPos2.eta(),
              trackPos1.phi(),
              trackNeg.phi(),
              trackPos2.phi(),
              candMask,
              bdtScoreBkg,
              bdtScorePrompt,
              bdtScoreFd);
          }

          if constexpr (IsMc) {
            auto flag = candidate.flagMcMatchRec();
            auto origin = candidate.originMcRec();
            if constexpr (Channel == DecayChannel::DsToKKPi) {
              // The HF matching flag is shared by both mass hypotheses. Only the true ordering is signal.
              if (std::abs(flag) != hf_decay::hf_cand_3prong::DecayChannelMain::DsToPiKK || candidate.isCandidateSwapped() != candFlag) {
                flag = 0;
                origin = 0;
              }
            } else if constexpr (Channel == DecayChannel::LcToPKPi) {
              // The same holds for the exchange of the proton and the pion.
              if (std::abs(flag) == hf_decay::hf_cand_3prong::DecayChannelMain::LcToPKPi && candidate.isCandidateSwapped() != candFlag) {
                flag = 0;
                origin = 0;
              }
            }
            const bool fromDsResonance = (trackPos1.has_mcParticle() && hasDsResonanceAncestor(*mcParticles, trackPos1.mcParticle())) ||
                                         (trackNeg.has_mcParticle() && hasDsResonanceAncestor(*mcParticles, trackNeg.mcParticle()));
            tables.rowCandMcCharmHad(flag, origin, fromDsResonance);
            if constexpr (Channel == DecayChannel::LcToPKPi) {
              int64_t idLc = -1;
              if (std::abs(flag) == hf_decay::hf_cand_3prong::DecayChannelMain::LcToPKPi) {
                idLc = RecoDecay::getMother(*mcParticles, trackPos1.template mcParticle_as<aod::McParticles>(), o2::constants::physics::Pdg::kLambdaCPlus, true);
              }
              fillMcTruth(tables.rowTruthCand, *mcParticles, idLc);
            }
          }
        }
      };

      if constexpr (Channel == DecayChannel::DplusToPiKPi) {
        if constexpr (UseCharmMl) {
          /// fill with ML information
          /// BDT index 0: bkg score; BDT index 1: prompt score; BDT index 2: non-prompt score
          if (mlCfg.applyMlMode == FillMlFromSelector) {
            if (candidate.mlProbDplusToPiKPi().size() > 0) {
              outputMlDplus.at(0) = candidate.mlProbDplusToPiKPi()[0]; /// bkg score
              outputMlDplus.at(1) = candidate.mlProbDplusToPiKPi()[1]; /// prompt score
              outputMlDplus.at(2) = candidate.mlProbDplusToPiKPi()[2]; /// non-prompt score
            }
          } else if (mlCfg.applyMlMode == FillMlFromNewBDT) {
            isSelectedMlDplusToPiKPi = false;
            if (candidate.mlProbDplusToPiKPi().size() > 0) {
              std::vector<float> inputFeaturesDplusToPiKPi = hfMlResponseDplus.getInputFeatures(candidate);
              isSelectedMlDplusToPiKPi = hfMlResponseDplus.isSelectedMl(inputFeaturesDplusToPiKPi, candidate.pt(), outputMlDplus);
            }
            if (!isSelectedMlDplusToPiKPi) {
              continue;
            }
          } else {
            LOGF(fatal, "Please check your Ml configuration!!");
          }
        }
        fillTable(2, candidate.isSelDplusToPiKPi(), outputMlDplus.at(0), outputMlDplus.at(1), outputMlDplus.at(2));

      } else if constexpr (Channel == DecayChannel::DsToKKPi) {
        auto fillDs = [&](FinalState finalState) {
          const bool isKKPi = finalState == FinalState::KKPi;
          const int selection = isKKPi ? candidate.isSelDsToKKPi() : candidate.isSelDsToPiKK();
          if (selection == 0) {
            return;
          }
          const int candFlag = static_cast<int>(finalState);
          if constexpr (UseCharmMl) {
            constexpr std::size_t NumMlScores = 3;
            const auto& scores = isKKPi ? candidate.mlProbDsToKKPi() : candidate.mlProbDsToPiKK();
            if (scores.size() < NumMlScores) {
              return;
            }
            if (mlCfg.applyMlMode == FillMlFromSelector) {
              fillTable(candFlag, selection, scores[0], scores[1], scores[2]);
            } else if (mlCfg.applyMlMode == FillMlFromNewBDT) {
              auto features = hfMlResponseDs.getInputFeatures(candidate, isKKPi);
              std::vector<float> outputMlDs;
              if (hfMlResponseDs.isSelectedMl(features, candidate.pt(), outputMlDs) && outputMlDs.size() >= NumMlScores) {
                fillTable(candFlag, selection, outputMlDs[0], outputMlDs[1], outputMlDs[2]);
              }
            } else {
              LOG(fatal) << "Invalid ML mode for DsToKKPi.";
            }
          } else {
            fillTable(candFlag, selection, -1.f, -1.f, -1.f);
          }
        };
        if (candidate.isSelDsToKKPi() >= generalCfg.selectionFlagHadron) {
          fillDs(FinalState::KKPi);
        }
        if (candidate.isSelDsToPiKK() >= generalCfg.selectionFlagHadron) {
          fillDs(FinalState::PiKK);
        }
      } else if constexpr (Channel == DecayChannel::LcToPKPi) {
        if constexpr (UseCharmMl) {
          /// fill with ML information
          /// BDT index 0: bkg score; BDT index 1: prompt score; BDT index 2: non-prompt score
          if (mlCfg.applyMlMode == FillMlFromSelector) {
            if (candidate.mlProbLcToPKPi().size() > 0) {
              outputMlPKPi.at(0) = candidate.mlProbLcToPKPi()[0]; /// bkg score
              outputMlPKPi.at(1) = candidate.mlProbLcToPKPi()[1]; /// prompt score
              outputMlPKPi.at(2) = candidate.mlProbLcToPKPi()[2]; /// non-prompt score
            }
            if (candidate.mlProbLcToPiKP().size() > 0) {
              outputMlPiKP.at(0) = candidate.mlProbLcToPiKP()[0]; /// bkg score
              outputMlPiKP.at(1) = candidate.mlProbLcToPiKP()[1]; /// prompt score
              outputMlPiKP.at(2) = candidate.mlProbLcToPiKP()[2]; /// non-prompt score
            }
          } else if (mlCfg.applyMlMode == FillMlFromNewBDT) {
            isSelectedMlLcToPKPi = false;
            isSelectedMlLcToPiKP = false;
            if (candidate.mlProbLcToPKPi().size() > 0) {
              std::vector<float> inputFeaturesLcToPKPi = hfMlResponseLc.getInputFeatures(candidate, true);
              isSelectedMlLcToPKPi = hfMlResponseLc.isSelectedMl(inputFeaturesLcToPKPi, candidate.pt(), outputMlPKPi);
            }
            if (candidate.mlProbLcToPiKP().size() > 0) {
              std::vector<float> inputFeaturesLcToPiKP = hfMlResponseLc.getInputFeatures(candidate, false);
              isSelectedMlLcToPiKP = hfMlResponseLc.isSelectedMl(inputFeaturesLcToPiKP, candidate.pt(), outputMlPKPi);
            }
            if (!isSelectedMlLcToPKPi && !isSelectedMlLcToPiKP) {
              continue;
            }
          } else {
            LOGF(fatal, "Please check your Ml configuration!!");
          }
        }
        fillTable(0, candidate.isSelLcToPKPi(), outputMlPKPi.at(0), outputMlPKPi.at(1), outputMlPKPi.at(2));
        fillTable(1, candidate.isSelLcToPiKP(), outputMlPiKP.at(0), outputMlPiKP.at(1), outputMlPiKP.at(2));
      } else if constexpr (Channel == DecayChannel::D0ToPiK) {
        if constexpr (UseCharmMl) {

          /// fill with ML information
          /// BDT index 0: bkg score; BDT index 1: prompt score; BDT index 2: non-prompt score
          if (mlCfg.applyMlMode == FillMlFromSelector) {
            if (candidate.mlProbD0().size() > 0) {
              outputMlD0.at(0) = candidate.mlProbD0()[0]; /// bkg score
              outputMlD0.at(1) = candidate.mlProbD0()[1]; /// prompt score
              outputMlD0.at(2) = candidate.mlProbD0()[2]; /// non-prompt score
            }
            if (candidate.mlProbD0bar().size() > 0) {
              outputMlD0bar.at(0) = candidate.mlProbD0bar()[0]; /// bkg score
              outputMlD0bar.at(1) = candidate.mlProbD0bar()[1]; /// prompt score
              outputMlD0bar.at(2) = candidate.mlProbD0bar()[2]; /// non-prompt score
            }

          } else if (mlCfg.applyMlMode == FillMlFromNewBDT) {
            isSelectedMlD0ToPiK = false;
            isSelectedMlD0barToKPi = false;

            if (candidate.mlProbD0().size() > 0) {
              std::vector<float> inputFeaturesD0ToPiK = hfMlResponseD0.getInputFeatures(candidate, o2::constants::physics::kD0);
              isSelectedMlD0ToPiK = hfMlResponseD0.isSelectedMl(inputFeaturesD0ToPiK, candidate.pt(), outputMlD0);
            }
            if (candidate.mlProbD0bar().size() > 0) {
              std::vector<float> inputFeaturesD0barToKPi = hfMlResponseD0.getInputFeatures(candidate, o2::constants::physics::kD0);
              isSelectedMlD0barToKPi = hfMlResponseD0.isSelectedMl(inputFeaturesD0barToKPi, candidate.pt(), outputMlD0bar);
            }
            if (!isSelectedMlD0ToPiK && !isSelectedMlD0barToKPi) {
              continue;
            }
          } else {
            LOGF(fatal, "Please check your Ml configuration!!");
          }
        }
        if (candidate.isSelD0() && candidate.isSelD0bar()) {
          fillTable(2, candidate.isSelD0(), outputMlD0.at(0), outputMlD0.at(1), outputMlD0.at(2)); // tag reflection
        } else {
          fillTable(0, candidate.isSelD0(), outputMlD0.at(0), outputMlD0.at(1), outputMlD0.at(2));
          fillTable(1, candidate.isSelD0bar(), outputMlD0bar.at(0), outputMlD0bar.at(1), outputMlD0bar.at(2));
        }

      } else if constexpr (Channel == DecayChannel::DstarToD0Pi) {
        if constexpr (UseCharmMl) {
          /// fill with ML information
          /// BDT index 0: bkg score; BDT index 1: prompt score; BDT index 2: non-prompt score
          if (mlCfg.applyMlMode == FillMlFromSelector) {
            if (candidate.mlProbDstarToD0Pi().size() > 0) {
              outputMlDstar.at(0) = candidate.mlProbDstarToD0Pi()[0]; /// bkg score
              outputMlDstar.at(1) = candidate.mlProbDstarToD0Pi()[1]; /// prompt score
              outputMlDstar.at(2) = candidate.mlProbDstarToD0Pi()[2]; /// non-prompt score
            }
          } else if (mlCfg.applyMlMode == FillMlFromNewBDT) {
            isSelectedMlDstarToD0Pi = false;
            if (candidate.mlProbDstarToD0Pi().size() > 0) {
              std::vector<float> inputFeaturesDstarToD0Pi = hfMlResponseDstar.getInputFeatures(candidate, false);
              isSelectedMlDstarToD0Pi = hfMlResponseDstar.isSelectedMl(inputFeaturesDstarToD0Pi, candidate.pt(), outputMlDstar);
            }
            if (!isSelectedMlDstarToD0Pi) {
              continue;
            }
          } else {
            LOGF(fatal, "Please check your Ml configuration!!");
          }
        }
        fillTable(2, candidate.isSelDstarToD0Pi(), outputMlDstar.at(0), outputMlDstar.at(1), outputMlDstar.at(2));
      }
    }
    constexpr bool FillTruth = IsMc && Channel == DecayChannel::LcToPKPi;
    isTrackFilled = fillTracksForCharmHadron<IsMc, FillTruth>(col, tracks, mcParticles);

    aod::femtodreamcollision::BitMaskType bitTrack = 0;
    if (isTrackFilled) {
      bitTrack |= 1u;
      qaRegistry.fill(HIST("hEventQA"), 1 + Event::TrackSelected);
    }

    aod::femtodreamcollision::BitMaskType bitCand = 0;
    if (hasCharm) {
      bitCand |= 1u;
      qaRegistry.fill(HIST("hEventQA"), 1 + Event::CharmSelected);
    }

    if (isTrackFilled && hasCharm) {
      qaRegistry.fill(HIST("hEventQA"), 1 + Event::PairSelected);
    }

    tables.rowMasks(bitTrack,
                    bitCand,
                    0);
  }

  template <bool IsMc, bool UseCharmMl, typename TrackType, typename CollisionType, typename CandType, typename DaughterTrackType>
  void fillXicHadronTable(CollisionType const& col, TrackType const& tracks, CandType const& candidates, DaughterTrackType const&, aod::McParticles const* mcParticles = nullptr)
  {
    const auto vtxZ = col.posZ();
    const auto sizeCand = candidates.size();
    const auto spher = getSphericity(tracks);
    float mult = 0;
    int multNtr = 0;
    if (generalCfg.isRun3) {
      mult = generalCfg.useCent ? col.centFT0M() : 0.f;
      multNtr = col.multNTracksPV();
    } else {
      mult = 1.f;
      multNtr = col.multTracklets();
    }

    const auto rejectionMask = hfEvSel.getHfCollisionRejectionMask<true, CentralityEstimator::None, aod::BCsWithTimestamps>(col, mult, ccdb, qaRegistry);
    qaRegistry.fill(HIST("hEventQA"), 1 + Event::All);
    hfEvSel.fillHistograms(col, rejectionMask, mult);
    if (rejectionMask != 0) {
      qaRegistry.fill(HIST("hEventQA"), 1 + Event::RejEveSel);
      return;
    }

    if (isNoSelectedTracks(col, tracks, trackCuts) && sizeCand <= 0) {
      qaRegistry.fill(HIST("hEventQA"), 1 + Event::RejNoTracksAndCharm);
      return;
    }

    tables.outputCollision(vtxZ, mult, multNtr, spher, magField);
    if constexpr (IsMc) {
      fillMcCollision(col);
    }

    tables.rowCandCharm3ProngXic.reserve(tables.rowCandCharm3ProngXic.lastIndex() + sizeCand + 1);
    tables.rowCandCharm3ProngXicQa.reserve(tables.rowCandCharm3ProngXicQa.lastIndex() + sizeCand + 1);

    bool isTrackFilled = false;
    int nSelectedXic = 0;

    for (const auto& candidate : candidates) {
      if (candidate.isSelXicToXiPiPi() < generalCfg.selectionFlagHadron) {
        continue;
      }

      outputMlXic = {-1.f, -1.f, -1.f};
      bool isSelectedMlXicToXiPiPi = true;
      if constexpr (UseCharmMl) {
        if (mlCfg.applyMlMode == FillMlFromSelector) {
          if (candidate.mlProbXicToXiPiPi().size() > 0) {
            outputMlXic.at(0) = candidate.mlProbXicToXiPiPi()[0];
            outputMlXic.at(1) = candidate.mlProbXicToXiPiPi()[1];
            outputMlXic.at(2) = candidate.mlProbXicToXiPiPi()[2];
          }
        } else if (mlCfg.applyMlMode == FillMlFromNewBDT) {
          isSelectedMlXicToXiPiPi = false;
          if (candidate.mlProbXicToXiPiPi().size() > 0) {
            std::vector<float> inputFeaturesXicToXiPiPi = hfMlResponseXic.getInputFeatures(candidate);
            isSelectedMlXicToXiPiPi = hfMlResponseXic.isSelectedMl(inputFeaturesXicToXiPiPi, candidate.pt(), outputMlXic);
          }
          if (!isSelectedMlXicToXiPiPi) {
            continue;
          }
        } else {
          LOGF(fatal, "Please check your ML configuration.");
        }
      }

      auto bc = col.template bc_as<aod::BCsWithTimestamps>();
      int64_t timeStamp = bc.timestamp();
      const auto eta0 = static_cast<float>(RecoDecay::eta(std::array{candidate.pxProng0(), candidate.pyProng0(), candidate.pzProng0()}));
      const auto eta1 = static_cast<float>(RecoDecay::eta(std::array{candidate.pxProng1(), candidate.pyProng1(), candidate.pzProng1()}));
      const auto eta2 = static_cast<float>(RecoDecay::eta(std::array{candidate.pxProng2(), candidate.pyProng2(), candidate.pzProng2()}));
      const auto phi0 = static_cast<float>(RecoDecay::phi(candidate.pxProng0(), candidate.pyProng0()));
      const auto phi1 = static_cast<float>(RecoDecay::phi(candidate.pxProng1(), candidate.pyProng1()));
      const auto phi2 = static_cast<float>(RecoDecay::phi(candidate.pxProng2(), candidate.pyProng2()));
      const auto cascBachelorTrack = candidate.template bachelor_as<DaughterTrackType>();
      const auto cascPosTrack = candidate.template posTrack_as<DaughterTrackType>();
      const auto cascNegTrack = candidate.template negTrack_as<DaughterTrackType>();

      tables.rowCandCharm3ProngXic(
        tables.outputCollision.lastIndex(),
        timeStamp,
        candidate.sign(),
        candidate.cascadeId(),
        candidate.pi0Id(),
        candidate.pi1Id(),
        candidate.bachelorId(),
        candidate.posTrackId(),
        candidate.negTrackId(),
        candidate.ptProng0(),
        candidate.ptProng1(),
        candidate.ptProng2(),
        eta0,
        eta1,
        eta2,
        phi0,
        phi1,
        phi2,
        1u,
        outputMlXic.at(0),
        outputMlXic.at(1),
        outputMlXic.at(2));

      tables.rowCandCharm3ProngXicQa(
        cascBachelorTrack.pt(),
        cascBachelorTrack.phi(),
        cascBachelorTrack.eta(),
        cascPosTrack.pt(),
        cascPosTrack.phi(),
        cascPosTrack.eta(),
        cascNegTrack.pt(),
        cascNegTrack.phi(),
        cascNegTrack.eta());

      ++nSelectedXic;
      if constexpr (IsMc) {
        tables.rowCandMcCharmHad(
          candidate.flagMcMatchRec(),
          candidate.originMcRec(),
          0); // Ds1(2536) and Ds2*(2573) do not decay into Xi_c
        // all daughters of a matched candidate come from the same Ξc±, which is found here from its first pion
        int64_t idXic = -1;
        if (candidate.flagMcMatchRec() != 0) {
          idXic = RecoDecay::getMother(*mcParticles, candidate.template pi0_as<DaughterTrackType>().template mcParticle_as<aod::McParticles>(), o2::constants::physics::Pdg::kXiCPlus, true);
        }
        fillMcTruth(tables.rowTruthCand, *mcParticles, idXic);
      }
    }

    isTrackFilled = fillTracksForCharmHadron<IsMc, IsMc>(col, tracks, mcParticles);

    aod::femtodreamcollision::BitMaskType bitTrack = 0;
    if (isTrackFilled) {
      bitTrack |= 1u;
      qaRegistry.fill(HIST("hEventQA"), 1 + Event::TrackSelected);
    }

    aod::femtodreamcollision::BitMaskType bitCand = 0;
    if (nSelectedXic > 0) {
      bitCand |= 1u;
      qaRegistry.fill(HIST("hEventQA"), 1 + Event::CharmSelected);
    }

    if (isTrackFilled && nSelectedXic > 0) {
      qaRegistry.fill(HIST("hEventQA"), 1 + Event::PairSelected);
    }

    tables.rowMasks(bitTrack, bitCand, 0);
  }

  // check if there is no selected track
  /// \param C type of the collision
  /// \param T type of the tracks
  /// \param TC type of the femto track cuts
  /// \return whether or not the tracks fulfills the all selections
  template <typename C, typename T, typename TC>
  bool isNoSelectedTracks(C const& /*col*/, T const& tracks, TC& trackSelections)
  {
    for (auto const& track : tracks) {
      if (trackSelections.isSelectedMinimal(track)) {
        return false;
      }
    }
    return true;
  }

  /// Check whether a generated particle is a charm hadron that decays in the selected channel
  template <DecayChannel Channel, typename ParticleType>
  static bool isGenSignal(ParticleType const& particle)
  {
    const int absPdg = std::abs(particle.pdgCode());
    const int absFlag = std::abs(particle.flagMcMatchGen());
    if constexpr (Channel == DecayChannel::XicToXiPiPi) {
      return absPdg == o2::constants::physics::Pdg::kXiCPlus &&
             (absFlag == static_cast<int>(1u << o2::aod::hf_cand_xic_to_xi_pi_pi::DecayType::XicToXiPiPi) ||
              absFlag == static_cast<int>(1u << o2::aod::hf_cand_xic_to_xi_pi_pi::DecayType::XicToXiResPiToXiPiPi));
    } else if constexpr (Channel == DecayChannel::LcToPKPi) {
      return absPdg == o2::constants::physics::Pdg::kLambdaCPlus && absFlag == hf_decay::hf_cand_3prong::DecayChannelMain::LcToPKPi;
    } else if constexpr (Channel == DecayChannel::DsToKKPi) {
      return absPdg == o2::constants::physics::Pdg::kDS && absFlag == hf_decay::hf_cand_3prong::DecayChannelMain::DsToPiKK;
    } else {
      static_assert(Channel == DecayChannel::DplusToPiKPi, "isGenSignal is not implemented for this channel");
      return absPdg == o2::constants::physics::Pdg::kDPlus && absFlag == hf_decay::hf_cand_3prong::DecayChannelMain::DplusToPiKPi;
    }
  }

  /// Get the largest |eta| and the smallest pT of the final daughters (p, K, π) of a generated charm hadron
  template <typename T>
  static std::pair<float, float> getDaughterAcceptance(T const& particles, typename T::iterator const& charmHadron)
  {
    float absEtaMax{-1.f};
    float ptMin{-1.f};
    std::vector<int> idsDaughters;
    RecoDecay::getDaughters<true>(charmHadron, &idsDaughters, std::array{+kPiPlus, +kKPlus, +kProton});
    for (const auto& idDaughter : idsDaughters) {
      const auto daughter = particles.rawIteratorAt(idDaughter - particles.offset());
      absEtaMax = std::max(absEtaMax, std::abs(daughter.eta()));
      ptMin = ptMin < 0.f ? daughter.pt() : std::min(ptMin, daughter.pt());
    }
    return {absEtaMax, ptMin};
  }

  template <DecayChannel Channel, typename ParticleType>
  void fillCharmHadMcGen(const ParticleType& particles, FemtoMcgenCollisions const* collisions = nullptr)
  {
    constexpr bool FillTruth = Channel == DecayChannel::LcToPKPi || Channel == DecayChannel::XicToXiPiPi;
    // Filling particle properties
    tables.rowCandCharmHadGen.reserve(particles.size() + 1);
    if constexpr (Channel == DecayChannel::DplusToPiKPi || Channel == DecayChannel::DsToKKPi || FillTruth) {
      for (const auto& col : *collisions) {
        if (col.posZ() < hfEvSel.zPvPosMin || col.posZ() > hfEvSel.zPvPosMax) {
          continue;
        }
        auto groupedMCParticles = particles.sliceBy(perMcCollision, col.globalIndex());
        for (const auto& particle : groupedMCParticles) {
          if (!particle.producedByGenerator()) {
            continue;
          }
          if (std::abs(particle.pdgCode()) == std::abs(trackCfg.trkPDGCode.value) && particle.isPhysicalPrimary()) {
            tables.outputPartsMc(aod::femtodreamMCparticle::ParticleOriginMCTruth::kPrimary, particle.pdgCode(), particle.pt(), particle.eta(), particle.phi());
            constexpr int8_t FlagMcGenTrack = 0; // Mark generated tracks in FDHfCandMCGen (charm hadrons have non-zero decay flag).
            tables.rowCandCharmHadGen(tables.outputPartsMc.lastIndex(), FlagMcGenTrack, RecoDecay::OriginType::Prompt);
            tables.outputMcCollision(col.globalIndex());
            if (generalCfg.isDebug) {
              tables.outputDebugPartsMc(-1); // No reconstructed mother information is used for Gen pairing.
            }
            if constexpr (FillTruth) {
              fillMcTruth(tables.rowTruthGen, particles, particle.globalIndex(), -1.f, -1.f);
            }
          }
          if (!isGenSignal<Channel>(particle)) {
            continue;
          }
          const auto particleOrigin = particle.originMcGen() == RecoDecay::OriginType::Prompt
                                        ? aod::femtodreamMCparticle::ParticleOriginMCTruth::kPrimary
                                        : aod::femtodreamMCparticle::ParticleOriginMCTruth::kSecondaryFromHF;
          tables.outputPartsMc(particleOrigin, particle.pdgCode(), particle.pt(), particle.eta(), particle.phi());
          tables.rowCandCharmHadGen(tables.outputPartsMc.lastIndex(), particle.flagMcMatchGen(), particle.originMcGen());
          tables.outputMcCollision(col.globalIndex());
          if (generalCfg.isDebug) {
            tables.outputDebugPartsMc(-1); // No reconstructed mother information is used for Gen pairing.
          }
          if constexpr (FillTruth) {
            const auto [absEtaMaxDau, ptMinDau] = getDaughterAcceptance(particles, particles.rawIteratorAt(particle.globalIndex() - particles.offset()));
            fillMcTruth(tables.rowTruthGen, particles, particle.globalIndex(), absEtaMaxDau, ptMinDau);
          }
        }
      }
    } else if constexpr (Channel == DecayChannel::DstarToD0Pi) {
      for (const auto& col : *collisions) {
        if (col.posZ() < hfEvSel.zPvPosMin || col.posZ() > hfEvSel.zPvPosMax) {
          continue;
        }
        auto groupedMCParticles = particles.sliceBy(perMcCollision, col.globalIndex());
        for (const auto& particle : groupedMCParticles) {
          if (!particle.producedByGenerator()) {
            continue;
          }
          if (std::abs(particle.pdgCode()) == std::abs(trackCfg.trkPDGCode.value) && particle.isPhysicalPrimary()) {
            tables.outputPartsMc(aod::femtodreamMCparticle::ParticleOriginMCTruth::kPrimary, particle.pdgCode(), particle.pt(), particle.eta(), particle.phi());
            constexpr int8_t FlagMcGenTrack = 0; // Mark generated tracks in FDHfCandMCGen (charm hadrons have non-zero decay flag).
            tables.rowCandCharmHadGen(tables.outputPartsMc.lastIndex(), FlagMcGenTrack, RecoDecay::OriginType::Prompt);
            tables.outputMcCollision(col.globalIndex());
            if (generalCfg.isDebug) {
              tables.outputDebugPartsMc(-1); // No reconstructed mother information is used for Gen pairing.
            }
          }
          if (std::abs(particle.pdgCode()) != o2::constants::physics::Pdg::kDStar || std::abs(particle.flagMcMatchGen()) != hf_decay::hf_cand_dstar::DecayChannelMain::DstarToPiKPi) {
            continue;
          }
          const auto particleOrigin = particle.originMcGen() == RecoDecay::OriginType::Prompt
                                        ? aod::femtodreamMCparticle::ParticleOriginMCTruth::kPrimary
                                        : aod::femtodreamMCparticle::ParticleOriginMCTruth::kSecondaryFromHF;
          tables.outputPartsMc(particleOrigin, particle.pdgCode(), particle.pt(), particle.eta(), particle.phi());
          tables.rowCandCharmHadGen(tables.outputPartsMc.lastIndex(), particle.flagMcMatchGen(), particle.originMcGen());
          tables.outputMcCollision(col.globalIndex());
          if (generalCfg.isDebug) {
            tables.outputDebugPartsMc(-1); // No reconstructed mother information is used for Gen pairing.
          }
        }
      }
    } else if constexpr (Channel == DecayChannel::D0ToPiK) {
      for (const auto& particle : particles) {
        if (std::abs(particle.flagMcMatchGen()) == hf_decay::hf_cand_2prong::DecayChannelMain::D0ToPiK) {
          tables.rowCandCharmHadGen(
            particle.mcCollisionId(),
            particle.flagMcMatchGen(),
            particle.originMcGen());
        }
      }
    }
  }

  /// D0ToPiK
  void processDataD0ToPiK(FemtoFullCollision const& col,
                          aod::BCsWithTimestamps const&,
                          FemtoHFTracks const& tracks,
                          soa::Filtered<CandidateD0> const& candidates)
  {
    // get magnetic field for run
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillCharmHadronTable<DecayChannel::D0ToPiK, false, false>(col, tracks, candidates);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processDataD0ToPiK, "Provide experimental data for D0ToPiK femto", false);

  void processDataD0ToPiKWithML(FemtoFullCollision const& col,
                                aod::BCsWithTimestamps const&,
                                FemtoHFTracks const& tracks,
                                soa::Filtered<soa::Join<CandidateD0,
                                                        aod::HfMlD0>> const& candidates)
  {
    // get magnetic field for run
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillCharmHadronTable<DecayChannel::D0ToPiK, false, true>(col, tracks, candidates);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processDataD0ToPiKWithML, "Provide experimental data for D0ToPiK with ml", false);

  void processMcD0ToPiK(FemtoFullCollisionMc const& col,
                        aod::BCsWithTimestamps const&,
                        FemtoHFMcTracks const& tracks,
                        aod::McParticles const& mcParticles,
                        CandidateD0Mc const& candidates)
  {
    // get magnetic field for run
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillCharmHadronTable<DecayChannel::D0ToPiK, true, false>(col, tracks, candidates, &mcParticles);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processMcD0ToPiK, "Provide Mc for D0ToPiK", false);

  void processMcD0ToPiKWithML(FemtoFullCollisionMc const& col,
                              aod::BCsWithTimestamps const&,
                              FemtoHFMcTracks const& tracks,
                              aod::McParticles const& mcParticles,
                              soa::Join<CandidateD0Mc,
                                        aod::HfMlD0> const& candidates)
  {
    // get magnetic field for run
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillCharmHadronTable<DecayChannel::D0ToPiK, true, true>(col, tracks, candidates, &mcParticles);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processMcD0ToPiKWithML, "Provide Mc for D0ToPiK with ml", false);

  void processMcD0ToPiKGen(Generated2ProngMc const& particles)
  {
    fillCharmHadMcGen<DecayChannel::D0ToPiK>(particles);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processMcD0ToPiKGen, "Provide Mc Generated D0ToPiK", false);

  /// DstarToD0Pi
  void processDataDstarToD0Pi(FemtoFullCollision const& col,
                              aod::BCsWithTimestamps const&,
                              FemtoHFTracks const& tracks,
                              soa::Filtered<CandidateDstar> const& candidates)
  {
    // get magnetic field for run
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillCharmHadronTable<DecayChannel::DstarToD0Pi, false, false>(col, tracks, candidates);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processDataDstarToD0Pi, "Provide experimental data for DstarToD0Pi femto", false);

  void processDataDstarToD0PiWithML(FemtoFullCollision const& col,
                                    aod::BCsWithTimestamps const&,
                                    FemtoHFTracks const& tracks,
                                    soa::Filtered<soa::Join<CandidateDstar,
                                                            aod::HfMlDstarToD0Pi>> const& candidates)
  {
    // get magnetic field for run
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillCharmHadronTable<DecayChannel::DstarToD0Pi, false, true>(col, tracks, candidates);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processDataDstarToD0PiWithML, "Provide experimental data for DstarToD0Pi with ml", false);

  void processMcDstarToD0Pi(FemtoFullCollisionMc const& col,
                            aod::BCsWithTimestamps const&,
                            FemtoHFMcTracks const& tracks,
                            aod::McParticles const& mcParticles,
                            CandidateDstarMc const& candidates)
  {
    // get magnetic field for run
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillCharmHadronTable<DecayChannel::DstarToD0Pi, true, false>(col, tracks, candidates, &mcParticles);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processMcDstarToD0Pi, "Provide Mc for DstarToD0Pi", false);

  void processMcDstarToD0PiWithML(FemtoFullCollisionMc const& col,
                                  aod::BCsWithTimestamps const&,
                                  FemtoHFMcTracks const& tracks,
                                  aod::McParticles const& mcParticles,
                                  soa::Join<CandidateDstarMc,
                                            aod::HfMlDstarToD0Pi> const& candidates)
  {
    // get magnetic field for run
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillCharmHadronTable<DecayChannel::DstarToD0Pi, true, true>(col, tracks, candidates, &mcParticles);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processMcDstarToD0PiWithML, "Provide Mc for DstarToD0Pi with ml", false);

  void processMcDstarToD0PiGen(FemtoMcgenCollisions const& collisions, GeneratedDstarMc const& particles)
  {
    fillCharmHadMcGen<DecayChannel::DstarToD0Pi>(particles, &collisions);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processMcDstarToD0PiGen, "Provide Mc Generated DstarToD0Pi", false);

  /// DplusToPiKPi
  void processDataDplusToPiKPi(FemtoFullCollision const& col,
                               aod::BCsWithTimestamps const&,
                               FemtoHFTracks const& tracks,
                               soa::Filtered<CandidateDplus> const& candidates)
  {
    // get magnetic field for run
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillCharmHadronTable<DecayChannel::DplusToPiKPi, false, false>(col, tracks, candidates);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processDataDplusToPiKPi, "Provide experimental data for DplusToPiKPi femto", false);

  void processDataDplusToPiKPiWithML(FemtoFullCollision const& col,
                                     aod::BCsWithTimestamps const&,
                                     FemtoHFTracks const& tracks,
                                     soa::Filtered<soa::Join<CandidateDplus,
                                                             aod::HfMlDplusToPiKPi>> const& candidates)
  {

    // get magnetic field for run
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillCharmHadronTable<DecayChannel::DplusToPiKPi, false, true>(col, tracks, candidates);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processDataDplusToPiKPiWithML, "Provide experimental data for DplusToPiKPi with ml", false);

  void processMcDplusToPiKPi(FemtoFullCollisionMc const& col,
                             aod::BCsWithTimestamps const&,
                             FemtoHFMcTracks const& tracks,
                             aod::McParticles const& mcParticles,
                             CandidateDplusMc const& candidates)
  {
    // get magnetic field for run
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillCharmHadronTable<DecayChannel::DplusToPiKPi, true, false>(col, tracks, candidates, &mcParticles);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processMcDplusToPiKPi, "Provide Mc for DplusToPiKPi", false);

  void processMcDplusToPiKPiWithML(FemtoFullCollisionMc const& col,
                                   aod::BCsWithTimestamps const&,
                                   FemtoHFMcTracks const& tracks,
                                   aod::McParticles const& mcParticles,
                                   soa::Join<CandidateDplusMc,
                                             aod::HfMlDplusToPiKPi> const& candidates)
  {
    // get magnetic field for run
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillCharmHadronTable<DecayChannel::DplusToPiKPi, true, true>(col, tracks, candidates, &mcParticles);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processMcDplusToPiKPiWithML, "Provide Mc for DplusToPiKPi with ml", false);

  void processMcDplusToPiKPiGen(FemtoMcgenCollisions const& collisions, Generated3ProngMc const& particles)
  {

    fillCharmHadMcGen<DecayChannel::DplusToPiKPi>(particles, &collisions);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processMcDplusToPiKPiGen, "Provide Mc Generated DplusToPiKPi", false);

  /// DsToKKPi
  void processDataDsToKKPi(FemtoFullCollision const& col,
                           aod::BCsWithTimestamps const&,
                           FemtoHFTracks const& tracks,
                           soa::Filtered<CandidateDs> const& candidates)
  {
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillCharmHadronTable<DecayChannel::DsToKKPi, false, false>(col, tracks, candidates);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processDataDsToKKPi, "Data for DsToKKPi femto", false);

  void processDataDsToKKPiWithML(FemtoFullCollision const& col,
                                 aod::BCsWithTimestamps const&,
                                 FemtoHFTracks const& tracks,
                                 soa::Filtered<soa::Join<CandidateDs, aod::HfMlDsToKKPi>> const& candidates)
  {
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillCharmHadronTable<DecayChannel::DsToKKPi, false, true>(col, tracks, candidates);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processDataDsToKKPiWithML, "Data for DsToKKPi femto with ML", false);

  void processMcDsToKKPi(FemtoFullCollisionMc const& col,
                         aod::BCsWithTimestamps const&,
                         FemtoHFMcTracks const& tracks,
                         aod::McParticles const& mcParticles,
                         soa::Filtered<CandidateDsMc> const& candidates)
  {
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillCharmHadronTable<DecayChannel::DsToKKPi, true, false>(col, tracks, candidates, &mcParticles);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processMcDsToKKPi, "Reconstructed MC for DsToKKPi femto", false);

  void processMcDsToKKPiWithML(FemtoFullCollisionMc const& col,
                               aod::BCsWithTimestamps const&,
                               FemtoHFMcTracks const& tracks,
                               aod::McParticles const& mcParticles,
                               soa::Filtered<soa::Join<CandidateDsMc, aod::HfMlDsToKKPi>> const& candidates)
  {
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillCharmHadronTable<DecayChannel::DsToKKPi, true, true>(col, tracks, candidates, &mcParticles);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processMcDsToKKPiWithML, "Reconstructed MC for DsToKKPi femto with ML", false);

  void processMcDsToKKPiGen(FemtoMcgenCollisions const& collisions, Generated3ProngMc const& particles)
  {
    fillCharmHadMcGen<DecayChannel::DsToKKPi>(particles, &collisions);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processMcDsToKKPiGen, "Generated MC for DsToKKPi femto", false);

  /// LcToPKPi
  void processDataLcToPKPi(FemtoFullCollision const& col,
                           aod::BCsWithTimestamps const&,
                           FemtoHFTracks const& tracks,
                           soa::Filtered<CandidateLc> const& candidates)
  {
    // get magnetic field for run
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillCharmHadronTable<DecayChannel::LcToPKPi, false, false>(col, tracks, candidates);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processDataLcToPKPi, "Provide experimental data for Lc(PKPi)-proton femto", false);

  void processDataLcToPKPiWithML(FemtoFullCollision const& col,
                                 aod::BCsWithTimestamps const&,
                                 FemtoHFTracks const& tracks,
                                 soa::Filtered<soa::Join<CandidateLc,
                                                         aod::HfMlLcToPKPi>> const& candidates)
  {

    // get magnetic field for run
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillCharmHadronTable<DecayChannel::LcToPKPi, false, true>(col, tracks, candidates);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processDataLcToPKPiWithML, "Provide experimental data for Lc(PKPi)-proton femto with ml", false);

  void processMcLcToPKPi(FemtoFullCollisionMc const& col,
                         aod::BCsWithTimestamps const&,
                         FemtoHFMcTracks const& tracks,
                         aod::McParticles const& mcParticles,
                         CandidateLcMc const& candidates)
  {
    // get magnetic field for run
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillCharmHadronTable<DecayChannel::LcToPKPi, true, false>(col, tracks, candidates, &mcParticles);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processMcLcToPKPi, "Provide Mc for lctopkpi", false);

  void processMcLcToPKPiWithML(FemtoFullCollisionMc const& col,
                               aod::BCsWithTimestamps const&,
                               FemtoHFMcTracks const& tracks,
                               aod::McParticles const& mcParticles,
                               soa::Join<CandidateLcMc,
                                         aod::HfMlLcToPKPi> const& candidates)
  {
    // get magnetic field for run
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillCharmHadronTable<DecayChannel::LcToPKPi, true, true>(col, tracks, candidates, &mcParticles);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processMcLcToPKPiWithML, "Provide Mc for lctopkpi with ml", false);

  void processMcLcToPKPiGen(FemtoMcgenCollisions const& collisions, Generated3ProngMc const& particles)
  {
    fillCharmHadMcGen<DecayChannel::LcToPKPi>(particles, &collisions);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processMcLcToPKPiGen, "Provide Mc Generated lctopkpi", false);

  template <bool IsMc, bool UseCharmMl, typename TrackType, typename CollisionType, typename ScType, typename LcType, typename DaughterTracks>
  void fillSigmacHadronTable(CollisionType const& col, TrackType const& tracks, ScType const& candidates,
                             LcType const& /*lcs*/, DaughterTracks const& /*daughterTracks*/, aod::McParticles const* mcParticles = nullptr)
  {
    const auto vtxZ = col.posZ();
    const auto sizeCand = candidates.size();
    const auto spher = getSphericity(tracks);
    float mult = 0;
    int multNtr = 0;
    if (generalCfg.isRun3) {
      if (generalCfg.useCent) {
        mult = col.centFT0M();
      } else {
        mult = 0;
      }
      multNtr = col.multNTracksPV();
    } else {
      mult = 1; // multiplicity percentile is know in Run 2
      multNtr = col.multTracklets();
    }

    const auto rejectionMask = hfEvSel.getHfCollisionRejectionMask<true, CentralityEstimator::None, aod::BCsWithTimestamps>(col, mult, ccdb, qaRegistry);

    qaRegistry.fill(HIST("hEventQA"), 1 + Event::All);

    /// monitor the satisfied event selections
    hfEvSel.fillHistograms(col, rejectionMask, mult);
    if (rejectionMask != 0) {
      /// at least one event selection not satisfied --> reject the candidate
      qaRegistry.fill(HIST("hEventQA"), 1 + Event::RejEveSel);
      return;
    }

    if (isNoSelectedTracks(col, tracks, trackCuts) && sizeCand <= 0) {
      qaRegistry.fill(HIST("hEventQA"), 1 + Event::RejNoTracksAndCharm);
      return;
    }

    tables.outputCollision(vtxZ, mult, multNtr, spher, magField);
    if constexpr (IsMc) {
      fillMcCollision(col);
    }

    int nSelectedSc = 0;
    constexpr std::size_t NumMlScores = 3;
    constexpr std::size_t NumHypotheses = 2;
    auto bc = col.template bc_as<aod::BCsWithTimestamps>();
    for (auto const& sc : candidates) {
      auto const rapidity = sc.charge() == 0 ? HfHelper::ySc0(sc) : HfHelper::yScPlusPlus(sc);
      if (!std::isfinite(rapidity) || std::abs(rapidity) > sigmacCfg.yMax.value) {
        continue;
      }
      auto lc = sc.template prongLc_as<LcType>();
      auto p0 = lc.template prong0_as<DaughterTracks>();
      auto p1 = lc.template prong1_as<DaughterTracks>();
      auto p2 = lc.template prong2_as<DaughterTracks>();
      auto softPi = sc.template prong1_as<DaughterTracks>();
      std::array<double, NumHypotheses> const lcMass{HfHelper::invMassLcToPKPi(lc), HfHelper::invMassLcToPiKP(lc)};
      std::array<double, NumHypotheses> const scMass{HfHelper::invMassScRecoLcToPKPi(sc, lc), HfHelper::invMassScRecoLcToPiKP(sc, lc)};
      auto const decayMask = static_cast<uint32_t>(o2::hf_sigmac_utils::isDecayToPKPiToPiKP(lc, sc));
      std::array<bool, NumHypotheses> accepted{};
      std::array<std::vector<float>, NumHypotheses> scores{std::vector<float>(NumMlScores, -1.f), std::vector<float>(NumMlScores, -1.f)};
      for (std::size_t h = 0; h < NumHypotheses; ++h) {
        int const selected = h == 0 ? lc.isSelLcToPKPi() : lc.isSelLcToPiKP();
        accepted[h] = (decayMask & (1u << h)) && selected >= generalCfg.selectionFlagHadron.value &&
                      std::isfinite(lcMass[h]) && std::abs(lcMass[h] - o2::constants::physics::MassLambdaCPlus) <= sigmacCfg.lcMassWindow.value;
        if (!accepted[h]) {
          continue;
        }
        if constexpr (UseCharmMl) {
          if (mlCfg.applyMlMode == FillMlFromSelector) {
            auto const& probabilities = h == 0 ? lc.mlProbLcToPKPi() : lc.mlProbLcToPiKP();
            accepted[h] = probabilities.size() >= NumMlScores;
            if (accepted[h]) {
              scores[h].assign(probabilities.begin(), probabilities.begin() + NumMlScores);
            }
          } else if (mlCfg.applyMlMode == FillMlFromNewBDT) {
            auto features = hfMlResponseLc.getInputFeatures(lc, h == 0);
            accepted[h] = hfMlResponseLc.isSelectedMl(features, lc.pt(), scores[h]);
            accepted[h] = accepted[h] && scores[h].size() >= NumMlScores;
          } else if (mlCfg.applyMlMode != NoMl) {
            LOG(fatal) << "Invalid ML mode for SigmaC LambdaC daughter.";
          }
        }
      }
      if (sigmacCfg.rejectAmbiguousHypothesis.value && accepted[0] && accepted[1]) {
        continue;
      }
      for (std::size_t h = 0; h < NumHypotheses; ++h) {
        double const deltaMass = scMass[h] - lcMass[h];
        if (!accepted[h] || !std::isfinite(deltaMass) || deltaMass < SigmacDeltaMassMin || deltaMass > sigmacCfg.deltaMassMax.value) {
          continue;
        }
        tables.rowCandCharmSc(tables.outputCollision.lastIndex(), bc.timestamp(), sc.charge(),
                              p0.globalIndex(), p1.globalIndex(), p2.globalIndex(), p0.pt(), p1.pt(), p2.pt(),
                              p0.eta(), p1.eta(), p2.eta(), p0.phi(), p1.phi(), p2.phi(),
                              1u << h, scores[h][0], scores[h][1], scores[h][2],
                              sc.pt(), sc.eta(), sc.phi(), softPi.globalIndex(), softPi.pt(), softPi.eta(), softPi.phi(),
                              p0.sign(), lcMass[h], deltaMass, sc.globalIndex(), sc.softPiDcaXY(), sc.softPiDcaZ());
        if constexpr (IsMc) {
          // HF matches the complete SigmaC chain. Invalidate the wrong p/pi
          // assignment separately so a reflection cannot masquerade as signal.
          int flag = sc.flagMcMatchRec();
          int origin = sc.originMcRec();
          int const expectedPdg0 = h == 0 ? kProton : kPiPlus;
          if (!p0.has_mcParticle() || std::abs(p0.mcParticle().pdgCode()) != expectedPdg0) {
            flag = 0;
            origin = 0;
          }
          tables.rowCandMcCharmHad(flag, origin, 0); // Ds1(2536) and Ds2*(2573) do not decay into Sigma_c
        }
        ++nSelectedSc;
        qaRegistry.fill(HIST("Sigmac/hPtVsDeltaMass"), sc.pt(), deltaMass);
        qaRegistry.fill(HIST("Sigmac/hLcMass"), lcMass[h]);
        qaRegistry.fill(HIST("Sigmac/hSoftPiPt"), softPi.pt());
      }
    }
    bool const isTrackFilled = fillTracksForCharmHadron<IsMc>(col, tracks, mcParticles);
    aod::femtodreamcollision::BitMaskType const bitTrack = isTrackFilled ? 1 : 0;
    aod::femtodreamcollision::BitMaskType const bitCand = nSelectedSc > 0 ? 1 : 0;
    if (isTrackFilled) {
      qaRegistry.fill(HIST("hEventQA"), 1 + Event::TrackSelected);
    }
    if (nSelectedSc > 0) {
      qaRegistry.fill(HIST("hEventQA"), 1 + Event::CharmSelected);
    }
    if (isTrackFilled && nSelectedSc > 0) {
      qaRegistry.fill(HIST("hEventQA"), 1 + Event::PairSelected);
    }
    tables.rowMasks(bitTrack, bitCand, 0);
  }

  void processDataScToLcPi(FemtoFullCollision const& col,
                           aod::BCsWithTimestamps const&,
                           FemtoHFTracks const& tracks,
                           aod::Tracks const& daughterTracks,
                           CandidateLc const& lcs,
                           aod::HfCandSc const& candidates)
  {
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillSigmacHadronTable<false, false>(col, tracks, candidates, lcs, daughterTracks);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processDataScToLcPi, "SigmaC(2455) -> Lc pi femto data", false);

  void processDataScToLcPiWithML(FemtoFullCollision const& col,
                                 aod::BCsWithTimestamps const&,
                                 FemtoHFTracks const& tracks,
                                 aod::Tracks const& daughterTracks,
                                 soa::Join<CandidateLc, aod::HfMlLcToPKPi> const& lcs,
                                 aod::HfCandSc const& candidates)
  {
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillSigmacHadronTable<false, true>(col, tracks, candidates, lcs, daughterTracks);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processDataScToLcPiWithML, "SigmaC(2455) -> Lc pi femto data with Lc ML", false);

  void processMcScToLcPi(FemtoFullCollisionMc const& col,
                         aod::BCsWithTimestamps const&,
                         FemtoHFMcTracks const& tracks,
                         aod::TracksWMc const& daughterTracks,
                         CandidateLcMc const& lcs,
                         soa::Join<aod::HfCandSc, aod::HfCandScMcRec> const& candidates,
                         aod::McParticles const& mcParticles)
  {
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillSigmacHadronTable<true, false>(col, tracks, candidates, lcs, daughterTracks, &mcParticles);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processMcScToLcPi, "SigmaC(2455) -> Lc pi femto MC", false);

  void processMcScToLcPiWithML(FemtoFullCollisionMc const& col,
                               aod::BCsWithTimestamps const&,
                               FemtoHFMcTracks const& tracks,
                               aod::TracksWMc const& daughterTracks,
                               soa::Join<CandidateLcMc, aod::HfMlLcToPKPi> const& lcs,
                               soa::Join<aod::HfCandSc, aod::HfCandScMcRec> const& candidates,
                               aod::McParticles const& mcParticles)
  {
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillSigmacHadronTable<true, true>(col, tracks, candidates, lcs, daughterTracks, &mcParticles);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processMcScToLcPiWithML, "SigmaC(2455) -> Lc pi femto MC with Lc ML", false);

  void processMcScToLcPiGen(soa::Join<aod::McParticles, aod::HfCandScMcGen> const& particles)
  {
    for (auto const& particle : particles) {
      int const flag = std::abs(particle.flagMcMatchGen());
      if (flag == o2::hf_decay::hf_cand_sigmac::DecayChannelMain::Sc0ToPKPiPi ||
          flag == o2::hf_decay::hf_cand_sigmac::DecayChannelMain::ScplusplusToPKPiPi) {
        tables.rowCandCharmHadGen(particle.mcCollisionId(), particle.flagMcMatchGen(), particle.originMcGen());
      }
    }
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processMcScToLcPiGen, "Generated SigmaC(2455) -> Lc pi", false);

  /// XicToXiPiPi
  void processDataXicToXiPiPi(FemtoFullCollision const& col,
                              aod::BCsWithTimestamps const&,
                              FemtoHFTracks const& tracks,
                              aod::FullTracks const& daughterTracks,
                              soa::Filtered<CandidateXic> const& candidates)
  {
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillXicHadronTable<false, false>(col, tracks, candidates, daughterTracks);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processDataXicToXiPiPi, "Data for XicToXiPiPi femto (DCAFitter; no HFCANDXICKF)", false);

  void processDataXicToXiPiPiKf(FemtoFullCollision const& col,
                                aod::BCsWithTimestamps const&,
                                FemtoHFTracks const& tracks,
                                aod::FullTracks const& daughterTracks,
                                soa::Filtered<CandidateXicKf> const& candidates)
  {
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillXicHadronTable<false, false>(col, tracks, candidates, daughterTracks);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processDataXicToXiPiPiKf, "Data for XicToXiPiPi femto (KFParticle; requires HFCANDXICKF)", false);

  void processDataXicToXiPiPiWithML(FemtoFullCollision const& col,
                                    aod::BCsWithTimestamps const&,
                                    FemtoHFTracks const& tracks,
                                    aod::FullTracks const& daughterTracks,
                                    soa::Filtered<soa::Join<CandidateXic, aod::HfMlXicToXiPiPi>> const& candidates)
  {
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillXicHadronTable<false, true>(col, tracks, candidates, daughterTracks);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processDataXicToXiPiPiWithML, "Data for XicToXiPiPi femto with ML (DCAFitter)", false);

  void processDataXicToXiPiPiWithMLKf(FemtoFullCollision const& col,
                                      aod::BCsWithTimestamps const&,
                                      FemtoHFTracks const& tracks,
                                      aod::FullTracks const& daughterTracks,
                                      soa::Filtered<soa::Join<CandidateXicKf, aod::HfMlXicToXiPiPi>> const& candidates)
  {
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillXicHadronTable<false, true>(col, tracks, candidates, daughterTracks);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processDataXicToXiPiPiWithMLKf, "Data for XicToXiPiPi femto with ML (KFParticle)", false);

  void processMcXicToXiPiPi(FemtoFullCollisionMc const& col,
                            aod::BCsWithTimestamps const&,
                            FemtoHFMcTracks const& tracks,
                            aod::TracksWMc const& daughterTracks,
                            aod::McParticles const& mcParticles,
                            soa::Filtered<CandidateXicMc> const& candidates)
  {
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillXicHadronTable<true, false>(col, tracks, candidates, daughterTracks, &mcParticles);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processMcXicToXiPiPi, "MC for XicToXiPiPi (DCAFitter)", false);

  void processMcXicToXiPiPiKf(FemtoFullCollisionMc const& col,
                              aod::BCsWithTimestamps const&,
                              FemtoHFMcTracks const& tracks,
                              aod::TracksWMc const& daughterTracks,
                              aod::McParticles const& mcParticles,
                              soa::Filtered<CandidateXicKfMc> const& candidates)
  {
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillXicHadronTable<true, false>(col, tracks, candidates, daughterTracks, &mcParticles);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processMcXicToXiPiPiKf, "MC for XicToXiPiPi (KFParticle)", false);

  void processMcXicToXiPiPiWithML(FemtoFullCollisionMc const& col,
                                  aod::BCsWithTimestamps const&,
                                  FemtoHFMcTracks const& tracks,
                                  aod::TracksWMc const& daughterTracks,
                                  aod::McParticles const& mcParticles,
                                  soa::Filtered<soa::Join<CandidateXicMc, aod::HfMlXicToXiPiPi>> const& candidates)
  {
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillXicHadronTable<true, true>(col, tracks, candidates, daughterTracks, &mcParticles);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processMcXicToXiPiPiWithML, "MC for XicToXiPiPi with ML (DCAFitter)", false);

  void processMcXicToXiPiPiWithMLKf(FemtoFullCollisionMc const& col,
                                    aod::BCsWithTimestamps const&,
                                    FemtoHFMcTracks const& tracks,
                                    aod::TracksWMc const& daughterTracks,
                                    aod::McParticles const& mcParticles,
                                    soa::Filtered<soa::Join<CandidateXicKfMc, aod::HfMlXicToXiPiPi>> const& candidates)
  {
    getMagneticFieldTesla(col.bc_as<aod::BCsWithTimestamps>());
    fillXicHadronTable<true, true>(col, tracks, candidates, daughterTracks, &mcParticles);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processMcXicToXiPiPiWithMLKf, "MC for XicToXiPiPi with ML (KFParticle)", false);

  void processMcXicToXiPiPiGen(FemtoMcgenCollisions const& collisions, GeneratedXicMc const& particles)
  {
    fillCharmHadMcGen<DecayChannel::XicToXiPiPi>(particles, &collisions);
  }
  PROCESS_SWITCH(HfProducerCharmHadronsTrackFemtoDream, processMcXicToXiPiPiGen, "MC generated XicToXiPiPi", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<HfProducerCharmHadronsTrackFemtoDream>(cfgc)};
}
