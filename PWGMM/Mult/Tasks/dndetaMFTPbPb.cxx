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
///
/// \file dndetaMFTPbPb.cxx
/// \brief  Task for calculating dNdeta in Pb-Pb collisions using MFT detector
/// \author Gyula Bencedi, gyula.bencedi@cern.ch
/// \since  Nov 2024

#include "PWGMM/Mult/Core/include/Functions.h"
#include "PWGMM/Mult/DataModel/Index.h"
#include "PWGMM/Mult/DataModel/bestCollisionTable.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/RCTSelectionFlags.h"
#include "Common/CCDB/ctpRateFetcher.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/McCollisionExtra.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <DataFormatsParameters/GRPMagField.h>
#include <DetectorsBase/Propagator.h>
#include <Field/MagneticField.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/CompactTHnSparse.h>
#include <Framework/Configurable.h>
#include <Framework/DataTypes.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>
#include <MathUtils/Utils.h>

#include <TGeoGlobalMagField.h>
#include <TH1.h>
#include <TH2.h>
#include <TMCProcess.h>
#include <TPDGCode.h>
#include <TString.h>

#include <sys/types.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <string_view>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::aod::track;
using namespace o2::aod::fwdtrack;
using namespace o2::constants::physics;
using namespace o2::constants::math;
using namespace pwgmm::mult;
using namespace o2::aod::rctsel;

auto static constexpr CminCharge = 3.f;
auto static constexpr CintZero = 0;
auto static constexpr CintOne = 1;
auto static constexpr CInvalid = -999.f;

enum class EvtSel {
  evtAll = 0,
  evtSel,
  evtIsGoodZvtx,
  evtNoSameBunchPileup,
  evtZvtxCut,
  evtNoCollInTimeRangeStd,
  evtNoCollInTimeRangeNarrow,
  evtNoCollInTimeRangeStrict,
  evtNoCollInRofStrict,
  evtNoCollInRofStandard,
  evtNoHighMultCollInPrevRof,
  evtGoodITSLayersAll,
  evtBelowMinOccup,
  evtAboveMaxOccup,
  evtRCTFlagChecker,
  evtRCTFlagCheckerExtra,
  nEvtSel
};

enum class TrkSel {
  trkSelAll = 0,
  trkSelNCls,
  trkSelChi2Ncl,
  trkSelEta,
  trkSelPhi,
  trkSelPhiCut,
  trkSelPt,
  trkSelCA,
  nTrkSel
};

enum class TrkBestSel {
  trkBestSelAll = 0,
  trkBestSelCollID,
  trkBestSelOrphan,
  trkBestSelDCAxyCut,
  trkBestSelDCAzCut,
  trkBestSelNumReassoc,
  nTrkBestSel
};

enum class AmbTrkType {
  kAll = 0,
  kNonAmb,
  kOrphan,
  kOrphanNull,
  kNonAmbSame,
  kAmb,
  kAmbGt1,
  nAmbTrkType
};

enum class McGenTrkType {
  kGenAll = 0,
  kGenRecEvt,
  nGenTrkType
};

enum class GenIdxTrkType {
  kGenIdxAll = 0,
  kGenIdxDupl,
  kGenIdxFake,
  nGenIdxTrkType
};

enum class GenIdxTrkLightType {
  kGenIdxAll = 0,
  nGenIdxTrkType
};

enum class RecTrkType {
  kRecAll = 0,
  kRecFake,
  nRecTrkType
};

enum class RecIdxTrkType {
  kRecIdxPrim = 0,
  kRecIdxSec,
  kRecIdxDupl,
  nRecIdxTrkType
};

enum class RecIdxTrkLightType {
  kRecIdxPrim = 0,
  kRecIdxSec,
  nRecIdxTrkType
};

enum class EvtLossType {
  kGenAll = 0,
  kGenSel,
  kGenEvtBCFT0TVX,
  kGenEvtBestCollHasTVX,
  kGenSplit,
  kGenRecEvt,
  kGenRecEvtBestIdx,
  nEvtLossType
};

enum class DataEvtStatus {
  kDataAll = 0,
  kDataSel,
  kDataRej,
  nDataEvtStatus
};

enum class McEvtStatus {
  kMcRecAll = 0,
  kMcRecSel,
  kMcRecHasMcColl,
  kMcRecNoSplitVtx,
  kMcGenAll,
  nMcEvtStatus
};

enum class McEvtLossStatus {
  kMcEvtAll = 0,
  kMcEvtVtxZ,
  kMcEvtTVX,
  kMcEvtInelGt0,
  kMcEvtInelGt0wMft,
  kMcEvtGt0RecColls,
  kMcEvtHasFT0,
  kMcEvtHasTVX,
  kMcEvtBestCollHasTVX,
  kMcEvtHasRecSel,
  kMcEvtHasRecSelBest,
  kMcEvtStatus
};

enum class McEffStatus {
  kMcEffAll = 0,
  kMcEffSel,
  kMcEffHasMcColl,
  kMcEffNoSplitVtx,
  nMcEfftStatus
};

enum class McTrackStatus {
  kBestTrkAll = 0,
  kBesTrktSel,
  kTrkAsBestSel,
  kTrkHasColl,
  kTrkReassignedRemoved,
  kTrkFake,
  nMcTrackStatus
};

enum class OccupancyEst {
  TrkITS = 1,
  Ft0C
};

enum class McRecTrkType {
  kPrimary = 0,
  kSecondary,
  kStrangeDecay,
  kTrkPreSel,
  kTrkSel,
  kTrkFake,
  nMcRecTrkStatus
};

struct MultE {
  static constexpr int CnoMult = 0;
  static constexpr int CmultFT0C = 1;
  static constexpr int CmultFT0M = 2;
  static constexpr int CmultTPC = 3;
  static constexpr int CmultMFT = 4;
};

static constexpr TrackSelectionFlags::flagtype TrackSelectionITS =
  static_cast<uint32_t>(TrackSelectionFlags::kITSNCls) | TrackSelectionFlags::kITSChi2NDF |
  TrackSelectionFlags::kITSHits;
static constexpr TrackSelectionFlags::flagtype TrackSelectionTPC =
  static_cast<uint32_t>(TrackSelectionFlags::kTPCNCls) |
  TrackSelectionFlags::kTPCCrossedRowsOverNCls |
  TrackSelectionFlags::kTPCChi2NDF;
static constexpr TrackSelectionFlags::flagtype TrackSelectionDCA =
  TrackSelectionFlags::kDCAz | TrackSelectionFlags::kDCAxy;
static constexpr TrackSelectionFlags::flagtype TrackSelectionDCAXYonly =
  TrackSelectionFlags::kDCAxy;

struct DndetaMFTPbPb {
  SliceCache cache;

  Preslice<aod::McParticles> perMCCol = aod::mcparticle::mcCollisionId;
  PresliceUnsorted<aod::BestCollisionsFwd3d> perColBestTrks = aod::fwdtrack::bestCollisionId;

  HistogramRegistry registryData{"registryData", {}, OutputObjHandlingPolicy::AnalysisObject, true, true};
  HistogramRegistry registryMC{"registryMC", {}, OutputObjHandlingPolicy::AnalysisObject, true, true};
  HistogramRegistry registryQC{"registryQC", {}, OutputObjHandlingPolicy::AnalysisObject, true, true};

  struct : ConfigurableGroup {
    Configurable<float> dcaZmidrap{"dcaZmidrap", 0.2f, "Custom DCA Z cut (ignored if negative)"};
    Configurable<bool> useEvtSel{"useEvtSel", true, "Use event selection"};
    Configurable<bool> useIRFromCCDB{"useIRFromCCDB", false, "Flag to retrieve Interaction rate from CCDB"};
    Configurable<bool> useIRCut{"useIRCut", false, "Flag to cut on IR rate"};
    Configurable<bool> intRateCrashOnNull{"intRateCrashOnNull", false, "Flag to avoid CTP RateFetcher crash"};
    Configurable<std::string> intRateSource{"intRateSource", "ZNC hadronic", "Estimator of the interaction rate (Pb-Pb: ZNC hadronic)"};
    Configurable<bool> useTrackSel{"useTrackSel", false, "Flag to apply track selection"};
    Configurable<bool> useParticleSel{"useParticleSel", true, "Flag to apply particle selection"};
    Configurable<bool> usePrimaries{"usePrimaries", true, "Select primary particles"};
    Configurable<bool> useSecondaries{"useSecondaries", false, "Select secondary particles"};
    Configurable<bool> rmReassigned{"rmReassigned", false, "Remove reassgined tracks"};
    Configurable<bool> rmSplitVertex{"rmSplitVertex", true, "Remove split vertices"};
    Configurable<bool> useInelgt0{"useInelgt0", false, "Use INEL > 0 condition"};
    Configurable<bool> useInelgt0wMFT{"useInelgt0wMFT", false, "Use INEL > 0 condition with MFT acceptance"};
    Configurable<std::string> grpmagPath{"grpmagPath", "GLO/Config/GRPMagField", "CCDB path of the GRPMagField object"};
    Configurable<bool> fillTrackQaHist{"fillTrackQaHist", false, "fill track QA histograms"};
    Configurable<int> multEstimator{"multEstimator", 1, "0: without multiplicity; 1: MultFT0C; 2: MultFT0M; 3: MultTPC, 4: MultMFT"};
    Configurable<bool> useMultMCatMidRapidity{"useMultMCatMidRapidity", true, "use generated Nch in ∣eta∣ < 0.8"};
    Configurable<bool> useMultMCatMFTacc{"useMultMCatMFTacc", false, "use generated Nch in MFT acceptance"};
    Configurable<bool> useImpactParameter{"useImpactParameter", false, "use impact parameter #it{b} (fm)"};
  } gConf;

  struct : ConfigurableGroup {
    ConfigurableAxis interactionRateBins{"interactionRateBins", {500, 0, 50}, "Binning for the interaction rate (kHz)"};
    ConfigurableAxis occupancyBins{"occupancyBins", {VARIABLE_WIDTH, 0.0f, 250.0f, 500.0f, 750.0f, 1000.0f, 1500.0f, 2000.0f, 3000.0f, 4500.0f, 6000.0f, 8000.0f, 10000.0f, 50000.0f}, "Occupancy"};
    ConfigurableAxis centralityBins{"centralityBins", {VARIABLE_WIDTH, 0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100}, "Centrality"};
    Configurable<std::vector<float>> genMultBins{"genMultBins", std::vector<float>{500, 300, 200, 120, 80, 50, 30, 10, 0}, "Generated multiplicity low values matching reco cent bins"};
    Configurable<std::vector<float>> recCentBinCenters{"recCentBinCenters", std::vector<float>{2.5, 7.5, 15.0, 25.0, 35.0, 45.0, 55.0, 75.0, 95.0}, "Reco cent bin centers"};
    ConfigurableAxis irBins{"irBins", {500, 0, 50}, "Interaction rate (kHz)"};
    ConfigurableAxis pvBins{"pvBins", {501, -0.5, 500.5}, ""};
    ConfigurableAxis fv0aMultBins{"fv0aMultBins", {501, -0.5, 500.5}, ""};
    ConfigurableAxis ft0aMultBins{"ft0aMultBins", {501, -0.5, 500.5}, ""};
    ConfigurableAxis ft0cMultBins{"ft0cMultBins", {501, -0.5, 500.5}, ""};
    ConfigurableAxis ptBins{"ptBins", {11, -0.5, 10.5}, "pT binning (GeV/c)"};
    ConfigurableAxis multBins{"multBins", {1001, -0.5, 1000.5}, "Multiplicity binning"};
    ConfigurableAxis zvtxBins{"zvtxBins", {60, -30., 30.}, "Z-vtx binning (cm)"};
    ConfigurableAxis deltaZBins{"deltaZBins", {200, -1., 1.}, "Delta Z-vtx binning (cm)"};
    ConfigurableAxis dcaXYBins{"dcaXYBins", {100, -0.5, 0.5}, "DCAxy binning (cm)"};
    ConfigurableAxis dcaZBins{"dcaZBins", {100, -0.5, 0.5}, "DCAz binning (cm)"};
    ConfigurableAxis phiBins{"phiBins", {629, 0., TwoPI}, "#varphi binning (rad)"};
    ConfigurableAxis etaBins{"etaBins", {20, -4., -2.}, "#eta binning"};
    ConfigurableAxis etaMidrapBins{"etaMidrapBins", {40, -2., 2.}, "#eta midrapidity binning"};
    ConfigurableAxis chiSqPerNclBins{"chiSqPerNclBins", {100, 0, 100}, "#chi^{2} binning"};
    ConfigurableAxis nClBins{"nClBins", {10, 0.5, 10.5}, "number of clusters binning"};
    ConfigurableAxis tanLambdaBins{"tanLambdaBins", {100, -25, 0}, "binning for tan(lambda)"};
    ConfigurableAxis invQPtBins{"invQPtBins", {200, -10, 10}, "binning for q/p_{T}"};
  } binOpt;

  struct : ConfigurableGroup {
    Configurable<bool> requireRCTFlagChecker{"requireRCTFlagChecker", false, "Check event quality in run condition table"};
    Configurable<bool> requireRCTFlagCheckerExtra{"requireRCTFlagCheckerExtra", true, "Check RCT flag extra"};
    Configurable<std::string> cfgEvtRCTFlagCheckerLabel{"cfgEvtRCTFlagCheckerLabel", "CBT_fw", "Evt sel: RCT flag checker label"};
    Configurable<bool> cfgEvtRCTFlagCheckerZDCCheck{"cfgEvtRCTFlagCheckerZDCCheck", false, "Evt sel: RCT flag checker ZDC check"};
    Configurable<bool> cfgEvtRCTFlagCheckerLimitAcceptAsBad{"cfgEvtRCTFlagCheckerLimitAcceptAsBad", true, "Evt sel: RCT flag checker treat Limited Acceptance As Bad"};
  } rctCuts;

  struct : ConfigurableGroup {
    Configurable<float> etaRangeMidrap{"etaRangeMidrap", 1.0f, "Eta range for midrapidity tracks"};
    Configurable<bool> usePhiCut{"usePhiCut", false, "use azimuthal angle cut"};
    Configurable<bool> usePhiCutGen{"usePhiCutGen", false, "use azimuthal angle cut for particles"};
    Configurable<bool> usePhiCutExtra{"usePhiCutExtra", false, "use additional azimuthal angle cut"};
    Configurable<float> phiCut{"phiCut", 0.1f, "Cut on azimuthal angle of MFT tracks"};
    Configurable<float> minPhi{"minPhi", 0.f, ""};
    Configurable<float> maxPhi{"maxPhi", 6.2832, ""};
    Configurable<float> minEta{"minEta", -3.6f, ""};
    Configurable<float> maxEta{"maxEta", -2.5f, ""};
    Configurable<float> minEtaGenMult{"minEtaGenMult", -0.5, "Min eta for generated mid-rapidity multiplicity"};
    Configurable<float> maxEtaGenMult{"maxEtaGenMult", 0.5, "Max eta for generated mid-rapidity multiplicity"};
    Configurable<int> minNclusterMft{"minNclusterMft", 5, "minimum number of MFT clusters"};
    Configurable<bool> useChi2Cut{"useChi2Cut", true, "use track chi2 cut"};
    Configurable<float> maxChi2NCl{"maxChi2NCl", 40.0f, "maximum chi2 per MFT clusters"};
    Configurable<bool> usePtCut{"usePtCut", false, "use track pT cut"};
    Configurable<float> minPt{"minPt", 0., "minimum pT of the MFT tracks"};
    Configurable<bool> requireCA{"requireCA", false, "Use Cellular Automaton track-finding algorithm"};
    Configurable<float> maxDCAxy{"maxDCAxy", 2.0f, "Cut on dca XY"};
    Configurable<bool> useDCAzCut{"useDCAzCut", true, "use dca Z cut"};
    Configurable<float> maxDCAz{"maxDCAz", 2.0f, "Cut on dca Z"};
    Configurable<bool> removeFakeByMcMask{"removeFakeByMcMask", 1, "Remove fakes based on MC mask"};
    Configurable<int> selMcMask{"selMcMask", 0, "McMask for correct match"};
  } trackCuts;

  struct : ConfigurableGroup {
    Configurable<float> minCentrality{"minCentrality", 0.0f, "minimum centrality selection"};
    Configurable<float> maxCentrality{"maxCentrality", 100.0f, "maximum centrality selection"};
    Configurable<float> maxZvtx{"maxZvtx", 10.0f, "maximum cut on z-vtx (cm)"};
    Configurable<float> minZvtx{"minZvtx", -10.0f, "minimum cut on z-vtx (cm)"};
    Configurable<bool> useZDiffCut{"useZDiffCut", false, "use Zvtx reco-mc diff. cut"};
    Configurable<float> maxZvtxDiff{"maxZvtxDiff", 1.0f, "max allowed Z vtx difference for reconstruced collisions (cm)"};
    Configurable<bool> useZVtxCutMC{"useZVtxCutMC", true, "use Zvtx cut in MC"};
    Configurable<bool> requireIsGoodZvtxFT0VsPV{"requireIsGoodZvtxFT0VsPV", true, "require events with PV position along z consistent (within 1 cm) between PV reconstructed using tracks and PV using FT0 A-C time difference"};
    Configurable<bool> requireRejectSameBunchPileup{"requireRejectSameBunchPileup", true, "reject collisions in case of pileup with another collision in the same foundBC"};
    Configurable<bool> requireNoCollInTimeRangeStrict{"requireNoCollInTimeRangeStrict", false, " requireNoCollInTimeRangeStrict"};
    Configurable<bool> requireNoCollInRofStrict{"requireNoCollInRofStrict", false, "requireNoCollInRofStrict"};
    Configurable<bool> requireNoCollInRofStandard{"requireNoCollInRofStandard", false, "requireNoCollInRofStandard"};
    Configurable<bool> requireNoHighMultCollInPrevRof{"requireNoHighMultCollInPrevRof", false, "requireNoHighMultCollInPrevRof"};
    Configurable<bool> requireGoodITSLayersAll{"requireGoodITSLayersAll", true, "requireGoodITSLayersAll"};
    Configurable<bool> requireNoCollInTimeRangeStd{"requireNoCollInTimeRangeStd", false, "reject collisions corrupted by the cannibalism, with other collisions within +/- 10 microseconds"};
    Configurable<bool> requireNoCollInTimeRangeNarrow{"requireNoCollInTimeRangeNarrow", false, "reject collisions corrupted by the cannibalism, with other collisions within +/- 10 microseconds"};
    Configurable<uint> occupancyEstimator{"occupancyEstimator", 1, "Occupancy estimator: 1 = trackOccupancyInTimeRange, 2 = ft0cOccupancyInTimeRange"};
    Configurable<float> minOccupancy{"minOccupancy", -1, "minimum occupancy from neighbouring collisions"};
    Configurable<float> maxOccupancy{"maxOccupancy", -1, "maximum occupancy from neighbouring collisions"};
    Configurable<float> minIR{"minIR", -1, "minimum IR (kHz) collisions"};
    Configurable<float> maxIR{"maxIR", -1, "maximum IR (kHz) collisions"};
    Configurable<bool> requireTVX{"requireTVX", false, "Use TVX trigger, i.e. FT0A and FT0C acceptance"};
    Configurable<bool> useGenMult{"useGenMult", false, "use MultMC for centrality"};
    Configurable<bool> checkCollisionId{"checkCollisionId", false, "check collision ids"};
  } eventCuts;

  Service<o2::framework::O2DatabasePDG> pdg{};
  Service<ccdb::BasicCCDBManager> ccdb{};
  Configurable<int64_t> ccdbNoLaterThan{"ccdbNoLaterThan", std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count(), "latest acceptable timestamp of creation for the object"};
  Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};

  int mRunNumber{-1};
  uint64_t mSOR{0};
  float mMinSeconds{-1.};
  std::unordered_map<int, TH2*> gHadronicRate;
  ctpRateFetcher rateFetcher;
  TH2* gCurrentHadronicRate = nullptr;
  RCTFlagsChecker rctChecker;
  RCTFlagsChecker rctCheckerExtra{kFT0Bad, kITSBad, kTPCBadTracking, kMFTBad};

  float bZ = 0;                                 // Magnetic field for MFT
  std::array<double, 3> centerMFT{0, 0, -61.4}; // Field at center of MFT
  o2::parameters::GRPMagField* grpmag = nullptr;

  /// @brief init function, definition of histograms
  void init(InitContext&)
  {
    const AxisSpec pvAxis = {binOpt.pvBins, "PV", "PV axis"};
    const AxisSpec multFV0aAxis = {binOpt.fv0aMultBins, "fv0a", "FV0AMult axis"};
    const AxisSpec multFT0aAxis = {binOpt.ft0aMultBins, "ft0a", "FT0AMult axis"};
    const AxisSpec multFT0cAxis = {binOpt.ft0cMultBins, "ft0c", "FT0CMult axis"};
    const AxisSpec centralityAxis = {binOpt.centralityBins, "Centrality", "centrality axis"};
    const AxisSpec occupancyAxis = {binOpt.occupancyBins, "Occupancy", "occupancy axis"};
    const AxisSpec irAxis = {binOpt.interactionRateBins, "Interaction Rate", "IR axis"};
    const AxisSpec ptAxis = {binOpt.ptBins, "Pt axis (GeV/c)"};
    const AxisSpec multAxis = {binOpt.multBins, "N_{trk} axis"};
    const AxisSpec zAxis = {binOpt.zvtxBins, "Z-vtx axis"};
    const AxisSpec deltaZAxis = {binOpt.deltaZBins, "Delta Z-vtx axis"};
    const AxisSpec dcaxyAxis = {binOpt.dcaXYBins, "DCA-xy axis"};
    const AxisSpec dcazAxis = {binOpt.dcaZBins, "DCA-z axis"};
    const AxisSpec phiAxis = {binOpt.phiBins, "#phi axis"};
    const AxisSpec etaAxis = {binOpt.etaBins, "#eta axis"};
    const AxisSpec etaMidrapAxis = {binOpt.etaMidrapBins, "#eta midrapidity axis"};
    const AxisSpec chiSqAxis = {binOpt.chiSqPerNclBins, "Chi2 axis"};
    const AxisSpec nclsAxis = {binOpt.nClBins, "Number of clusters axis"};
    const AxisSpec tanLambdaAxis{binOpt.tanLambdaBins, "tan(#lambda)"};
    const AxisSpec invQPtAxis{binOpt.invQPtBins, "q/p_{T} (1/GeV)"};
    const AxisSpec recTrkTypeAxis = {static_cast<int>(McRecTrkType::nMcRecTrkStatus), -0.5, +static_cast<int>(McRecTrkType::nMcRecTrkStatus) - 0.5, "", "MC Rec-Trk Type axis"};
    const AxisSpec genTrkTypeAxis = {static_cast<int>(McGenTrkType::nGenTrkType), -0.5, +static_cast<int>(McGenTrkType::nGenTrkType) - 0.5, "", "MC Gen-Trk Type axis"};
    const AxisSpec genEvtIdxTypeAxis = {static_cast<int>(GenIdxTrkType::nGenIdxTrkType), -0.5, +static_cast<int>(GenIdxTrkType::nGenIdxTrkType) - 0.5, "", "Gen-idx-Trk Type axis"};
    const AxisSpec recEvtIdxTypeAxis = {static_cast<int>(RecIdxTrkType::nRecIdxTrkType), -0.5, +static_cast<int>(RecIdxTrkType::nRecIdxTrkType) - 0.5, "", "Rec-idx-Trk Type axis"};
    const AxisSpec genEvtIdxLightTypeAxis = {static_cast<int>(GenIdxTrkLightType::nGenIdxTrkType), -0.5, +static_cast<int>(GenIdxTrkLightType::nGenIdxTrkType) - 0.5, "", "Gen-idx-Trk Light Type axis"};
    const AxisSpec recEvtIdxLightTypeAxis = {static_cast<int>(RecIdxTrkLightType::nRecIdxTrkType), -0.5, +static_cast<int>(RecIdxTrkLightType::nRecIdxTrkType) - 0.5, "", "Rec-idx-Trk Light Type axis"};
    const AxisSpec evtLossTypeAxis = {static_cast<int>(EvtLossType::nEvtLossType), -0.5, +static_cast<int>(EvtLossType::nEvtLossType) - 0.5, "", "Evt-loss Type axis"};

    rctChecker.init(rctCuts.cfgEvtRCTFlagCheckerLabel, rctCuts.cfgEvtRCTFlagCheckerZDCCheck, rctCuts.cfgEvtRCTFlagCheckerLimitAcceptAsBad);

    ccdb->setURL(ccdbUrl.value);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setCreatedNotAfter(ccdbNoLaterThan.value);
    ccdb->setFatalWhenNull(false);

    if (static_cast<int>(doprocessDataInclusive) + static_cast<int>(doprocessDatawBestTracksInclusive) > 1) {
      LOGP(fatal, "Either processDataInclusive OR processDatawBestTracksInclusive should be enabled!");
    }
    if ((static_cast<int>(doprocessDataCentFT0C) + static_cast<int>(doprocessDatawBestTracksCentFT0C) > 1) ||
        (static_cast<int>(doprocessDataCentNGlobal) + static_cast<int>(doprocessDatawBestTracksCentNGlobal) > 1) ||
        (static_cast<int>(doprocessDataCentMFT) + static_cast<int>(doprocessDatawBestTracksCentMFT) > 1)) {
      LOGP(fatal, "Either processDataCent[ESTIMATOR] OR processDatawBestTracksCent[ESTIMATOR] should be enabled!");
    }
    if (static_cast<int>(doprocessMcInclusive) + static_cast<int>(doprocessMcBestInclusive) > 1) {
      LOGP(fatal, "Either processMcInclusive OR processMcBestInclusive should be enabled!");
    }
    if ((static_cast<int>(doprocessMcCentFT0C) + static_cast<int>(doprocessMcBestCentFT0C) > 1) ||
        (static_cast<int>(doprocessMcCentNGlobal) + static_cast<int>(doprocessMcBestCentNGlobal) > 1) ||
        (static_cast<int>(doprocessMcCentMFT) + static_cast<int>(doprocessMcBestCentMFT) > 1)) {
      LOGP(fatal, "Either processMcCent[ESTIMATOR] OR processMcBestCent[ESTIMATOR] should be enabled!");
    }
    if (static_cast<int>(doprocessMcEfficiencyInclusive) + static_cast<int>(doprocessMcEfficiencyBestInclusive) > 1) {
      LOGP(fatal, "Either doprocessMcEfficiencyInclusive OR doprocessMcEfficiencyBestInclusive should be enabled!");
    }
    if ((static_cast<int>(doprocessMcEfficiencyCentFT0C) + static_cast<int>(doprocessMcEfficiencyBestCentFT0C) > 1) ||
        (static_cast<int>(doprocessMcEfficiencyCentNGlobal) + static_cast<int>(doprocessMcEfficiencyBestCentNGlobal) > 1) ||
        (static_cast<int>(doprocessMcEfficiencyCentMFT) + static_cast<int>(doprocessMcEfficiencyBestCentMFT) > 1)) {
      LOGP(fatal, "Either doprocessMcEfficiencyCent[ESTIMATOR] OR doprocessMcEfficiencyBestCent[ESTIMATOR] should be enabled!");
    }
    if (static_cast<int>(doprocessMcEfficiencyIdxInlusive) + static_cast<int>(doprocessMcEfficiencyIdxBestInlusive) > 1) {
      LOGP(fatal, "Either doprocessMcEfficiencyIdxInlusive OR doprocessMcEfficiencyIdxBestInlusive should be enabled!");
    }
    if (static_cast<int>(doprocessMcEfficiencyIdxBestInlusive) + static_cast<int>(doprocessMcEfficiencyIdxBestLightInlusive) > 1) {
      LOGP(fatal, "Either doprocessMcEfficiencyIdxBestInlusive OR doprocessMcEfficiencyIdxBestLightInlusive should be enabled!");
    }
    if ((static_cast<int>(doprocessMcEfficiencyIdxCentFT0C) + static_cast<int>(doprocessMcEfficiencyIdxBestCentFT0C) > 1) ||
        (static_cast<int>(doprocessMcEfficiencyIdxCentNGlobal) + static_cast<int>(doprocessMcEfficiencyIdxBestCentNGlobal) > 1) ||
        (static_cast<int>(doprocessMcEfficiencyIdxCentMFT) + static_cast<int>(doprocessMcEfficiencyIdxBestCentMFT) > 1)) {
      LOGP(fatal, "Either doprocessMcEfficiencyIdxCent[ESTIMATOR] OR doprocessMcEfficiencyIdxBestCent[ESTIMATOR] should be enabled!");
    }
    if ((static_cast<int>(doprocessMcEfficiencyIdxBestCentFT0C) + static_cast<int>(doprocessMcEfficiencyIdxBestLightCentFT0C) > 1) ||
        (static_cast<int>(doprocessMcEfficiencyIdxBestCentNGlobal) + static_cast<int>(doprocessMcEfficiencyIdxBestLightCentNGlobal) > 1) ||
        (static_cast<int>(doprocessMcEfficiencyIdxBestCentMFT) + static_cast<int>(doprocessMcEfficiencyIdxBestLightCentMFT) > 1)) {
      LOGP(fatal, "Either doprocessMcEfficiencyIdxBestCent[ESTIMATOR] OR doprocessMcEfficiencyIdxBestLightCent[ESTIMATOR] should be enabled!");
    }

    registryQC.add("Events/hEvtSel", "Number of events; Cut; #Evt Passed Cut", {HistType::kTH1F, {{static_cast<int>(EvtSel::nEvtSel), -0.5, +static_cast<int>(EvtSel::nEvtSel) - 0.5}}});
    std::array<std::string_view, static_cast<int>(EvtSel::nEvtSel)> labelEvtSel{
      "All coll.",
      "Sel 8",
      "kIsGoodZvtxFT0vsPV",
      "NoSameBunchPileup",
      "Z-vtx cut",
      "kNoCollInTimeRangeStd",
      "kNoCollInTimeRangeNarrow",
      "kNoCollInTimeRangeStrict",
      "kNoCollInRofStrict",
      "kNoCollInRofStandard",
      "kNoHighMultCollInPrevRof",
      "kIsGoodITSLayersAll",
      "Below min occup.",
      "Above max occup.",
      "RCT Flag Checker",
      "RCT Flag Checker Extra"};
    registryQC.get<TH1>(HIST("Events/hEvtSel"))->SetMinimum(0.1);
    for (int iBin = 0; iBin < static_cast<int>(EvtSel::nEvtSel); iBin++) {
      registryQC.get<TH1>(HIST("Events/hEvtSel"))->GetXaxis()->SetBinLabel(iBin + 1, labelEvtSel[iBin].data());
    }

    if (doprocessTagging) {
      auto hBcSel = registryQC.add<TH1>("hBcSel", "hBcSel", HistType::kTH1F, {{3, -0.5f, +2.5f}});
      hBcSel->GetXaxis()->SetBinLabel(1, "Good BCs");
      hBcSel->GetXaxis()->SetBinLabel(2, "BCs with collisions");
      hBcSel->GetXaxis()->SetBinLabel(3, "BCs with pile-up/splitting");
    }

    if (doprocessDataInclusive || doprocessDatawBestTracksInclusive ||
        doprocessDataCentFT0C || doprocessDatawBestTracksCentFT0C ||
        doprocessDataCentNGlobal || doprocessDatawBestTracksCentNGlobal ||
        doprocessDataCentMFT || doprocessDatawBestTracksCentMFT ||
        doprocessMcInclusive || doprocessMcBestInclusive ||
        doprocessMcCentFT0C || doprocessMcBestCentFT0C ||
        doprocessMcCentNGlobal || doprocessMcBestCentNGlobal ||
        doprocessMcCentMFT || doprocessMcBestCentMFT ||
        doprocessMcEfficiencyInclusive || doprocessMcEfficiencyBestInclusive ||
        doprocessMcEfficiencyCentFT0C || doprocessMcEfficiencyBestCentFT0C ||
        doprocessMcEfficiencyCentNGlobal || doprocessMcEfficiencyBestCentNGlobal ||
        doprocessMcEfficiencyCentMFT || doprocessMcEfficiencyBestCentMFT ||
        doprocessMcEfficiencyIdxInlusive || doprocessMcEfficiencyIdxCentFT0C ||
        doprocessMcEfficiencyIdxCentNGlobal || doprocessMcEfficiencyIdxCentMFT ||
        doprocessMcEfficiencyIdxBestLightInlusive || doprocessMcEfficiencyIdxBestLightCentFT0C ||
        doprocessMcEfficiencyIdxBestLightCentNGlobal || doprocessMcEfficiencyIdxBestLightCentMFT ||
        doprocessDataCorrelationwBestTracksInclusive || doprocessMcReassocDCA) {
      registryQC.add("Tracks/hTrkSel", "Number of tracks; Cut; #Tracks Passed Cut", {HistType::kTH1F, {{static_cast<int>(TrkSel::nTrkSel), -0.5, +static_cast<int>(TrkSel::nTrkSel) - 0.5}}});
      std::array<std::string_view, static_cast<int>(TrkSel::nTrkSel)> labelTrkSel{
        "All",
        "Ncls",
        "Chi2",
        "Eta",
        "Phi",
        "Phi cut",
        "Pt",
        "CA"};
      registryQC.get<TH1>(HIST("Tracks/hTrkSel"))->SetMinimum(0.1);
      for (int iBin = 0; iBin < static_cast<int>(TrkSel::nTrkSel); iBin++) {
        registryQC.get<TH1>(HIST("Tracks/hTrkSel"))->GetXaxis()->SetBinLabel(iBin + 1, labelTrkSel[iBin].data());
      }
    }

    if (doprocessDatawBestTracksInclusive || doprocessDatawBestTracksCentFT0C ||
        doprocessDatawBestTracksCentNGlobal || doprocessDatawBestTracksCentMFT ||
        doprocessMcBestInclusive || doprocessMcBestCentFT0C ||
        doprocessMcBestCentNGlobal || doprocessMcBestCentMFT ||
        doprocessMcEfficiencyBestInclusive || doprocessMcEfficiencyBestCentFT0C ||
        doprocessMcEfficiencyBestCentNGlobal || doprocessMcEfficiencyBestCentMFT ||
        doprocessMcEfficiencyIdxBestInlusive || doprocessMcEfficiencyIdxBestCentFT0C ||
        doprocessMcEfficiencyIdxBestCentNGlobal || doprocessMcEfficiencyIdxBestCentMFT ||
        doprocessMcEfficiencyIdxBestLightInlusive || doprocessMcEfficiencyIdxBestLightCentFT0C ||
        doprocessMcEfficiencyIdxBestLightCentNGlobal || doprocessMcEfficiencyIdxBestLightCentMFT ||
        doprocessDataCorrelationwBestTracksInclusive || doprocessMcReassocDCA) {
      registryQC.add("Tracks/hBestTrkSel", "Number of best tracks; Cut; #Tracks Passed Cut", {HistType::kTH1F, {{static_cast<int>(TrkBestSel::nTrkBestSel), -0.5, +static_cast<int>(TrkBestSel::nTrkBestSel) - 0.5}}});
      std::array<std::string_view, static_cast<int>(TrkBestSel::nTrkBestSel)> labelTrkTrkBestSel{
        "All",
        "Assigned (ID>=0)",
        "No orphans",
        "DCA xy cut",
        "DCA z cut",
        "#Reassoc"};
      registryQC.get<TH1>(HIST("Tracks/hBestTrkSel"))->SetMinimum(0.1);
      for (int iBin = 0; iBin < static_cast<int>(TrkBestSel::nTrkBestSel); iBin++) {
        registryQC.get<TH1>(HIST("Tracks/hBestTrkSel"))->GetXaxis()->SetBinLabel(iBin + 1, labelTrkTrkBestSel[iBin].data());
      }
    }
    if (doprocessDataInclusive || doprocessDatawBestTracksInclusive) {
      if (gConf.useIRFromCCDB) {
        registryData.add({"Events/hInteractionRate", "; IR (kHz); occupancy", {HistType::kTH2F, {irAxis, occupancyAxis}}});
      }
      registryData.add("Events/DataEvtStatus", "Number of events; Cut; occupancy", {HistType::kTH2F, {{static_cast<int>(DataEvtStatus::nDataEvtStatus), -0.5, +static_cast<int>(DataEvtStatus::nDataEvtStatus) - 0.5}, occupancyAxis}});
      std::array<std::string_view, static_cast<int>(DataEvtStatus::nDataEvtStatus)> labelDataEvtStatus{
        "Data all",
        "Data sel",
        "Data rejected"};
      for (int iBin = 0; iBin < static_cast<int>(DataEvtStatus::nDataEvtStatus); iBin++) {
        registryData.get<TH2>(HIST("Events/DataEvtStatus"))->GetXaxis()->SetBinLabel(iBin + 1, labelDataEvtStatus[iBin].data());
      }
      registryData.add({"Tracks/EtaZvtx", "; #eta; #it{z}_{vtx} (cm); DCA_{XY} (cm); DCA_{Z} (cm); occupancy", {HistType::kCompactTHnSparseF, {etaAxis, zAxis, dcaxyAxis, dcazAxis, occupancyAxis}}});
      registryData.add({"Tracks/PhiEta", "; #varphi; #eta; occupancy", {HistType::kCompactTHnSparseF, {phiAxis, etaAxis, occupancyAxis}}});
      if (gConf.fillTrackQaHist) {
        registryData.add({"Events/NtrkZvtx", "; N_{trk}; Z_{vtx} (cm); occupancy", {HistType::kCompactTHnSparseF, {multAxis, zAxis, occupancyAxis}}});
        registryData.add({"Tracks/Chi2Eta", "; #chi^{2}; #eta; occupancy", {HistType::kTH2F, {chiSqAxis, occupancyAxis}}});
        registryData.add({"Tracks/NclustersEta", "; nClusters; #eta; occupancy", {HistType::kTH2F, {nclsAxis, occupancyAxis}}});
      }
      if (doprocessDatawBestTracksInclusive) {
        if (gConf.fillTrackQaHist) {
          registryData.add({"Tracks/ReTracksEtaZvtx", "; #eta; #it{z}_{vtx} (cm); occupancy", {HistType::kCompactTHnSparseF, {etaAxis, zAxis, occupancyAxis}}});
          registryData.add({"Tracks/ReTracksPhiEta", "; #varphi; #eta; occupancy", {HistType::kCompactTHnSparseF, {phiAxis, etaAxis, occupancyAxis}}});
          registryData.add({"Tracks/TrackAmbDegree", "; N_{coll}^{comp}; occupancy", {HistType::kTH2F, {{51, -0.5, 50.5}, occupancyAxis}}});
        }
      }
      LOG(info) << "doprocessData[BestTrack]Inclusive -> Size of the Data histograms:";
      registryData.print();
    }
    if (doprocessDataCentFT0C || doprocessDatawBestTracksCentFT0C ||
        doprocessDataCentNGlobal || doprocessDatawBestTracksCentNGlobal ||
        doprocessDataCentMFT || doprocessDatawBestTracksCentMFT) {
      if (gConf.useIRFromCCDB) {
        registryData.add({"Events/Centrality/hInteractionRate", "; IR (kHz); centrality; occupancy", {HistType::kCompactTHnSparseF, {irAxis, centralityAxis, occupancyAxis}}});
      }
      registryData.add("Events/Centrality/DataEvtStatus", "Number of events; Cut; centrality; occupancy", {HistType::kCompactTHnSparseF, {{static_cast<int>(DataEvtStatus::nDataEvtStatus), -0.5, +static_cast<int>(DataEvtStatus::nDataEvtStatus) - 0.5}, centralityAxis, occupancyAxis}});
      std::array<std::string_view, static_cast<int>(DataEvtStatus::nDataEvtStatus)> labelDataEvtStatusCent{
        "Data all",
        "Data sel",
        "Data rejected"};
      for (int iBin = 0; iBin < static_cast<int>(DataEvtStatus::nDataEvtStatus); iBin++) {
        registryData.get<CompactTHnSparse>(HIST("Events/Centrality/DataEvtStatus"))->GetAxis(0)->SetBinLabel(iBin + 1, labelDataEvtStatusCent[iBin].data());
      }
      registryData.add({"Events/Centrality/hZvtxCent", "; #it{z}_{vtx} (cm); centrality; occupancy", {HistType::kCompactTHnSparseF, {zAxis, centralityAxis, occupancyAxis}}});
      registryData.add({"Tracks/Centrality/EtaZvtx", "; #eta; #it{z}_{vtx} (cm); DCA_{XY} (cm); DCA_{Z} (cm); centrality; occupancy", {HistType::kCompactTHnSparseF, {etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, occupancyAxis}}});
      registryData.add({"Tracks/Centrality/PhiEta", "; #varphi; #eta; centrality; occupancy", {HistType::kCompactTHnSparseF, {phiAxis, etaAxis, centralityAxis, occupancyAxis}}});
      if (gConf.fillTrackQaHist) {
        registryData.add({"Events/Centrality/NtrkZvtx", "; N_{trk}; Z_{vtx} (cm); centrality; occupancy", {HistType::kCompactTHnSparseF, {multAxis, zAxis, centralityAxis, occupancyAxis}}});
        registryData.add({"Tracks/Centrality/Chi2Eta", "; #chi^{2}; centrality; occupancy", {HistType::kCompactTHnSparseF, {chiSqAxis, centralityAxis, occupancyAxis}}});
        registryData.add({"Tracks/Centrality/NclustersEta", "; nClusters; #eta; centrality; occupancy", {HistType::kCompactTHnSparseF, {nclsAxis, centralityAxis, occupancyAxis}}});
      }
      if (doprocessDatawBestTracksCentFT0C ||
          doprocessDatawBestTracksCentNGlobal ||
          doprocessDatawBestTracksCentMFT) {
        if (gConf.fillTrackQaHist) {
          registryData.add({"Tracks/Centrality/ReTracksEtaZvtx", "; #eta; #it{z}_{vtx} (cm); centrality; occupancy", {HistType::kCompactTHnSparseF, {etaAxis, zAxis, centralityAxis, occupancyAxis}}});
          registryData.add({"Tracks/Centrality/ReTracksPhiEta", "; #varphi; #eta; centrality; occupancy", {HistType::kCompactTHnSparseF, {phiAxis, etaAxis, centralityAxis, occupancyAxis}}});
          registryData.add({"Tracks/Centrality/TrackAmbDegree", "; N_{coll}^{comp}; centrality; occupancy", {HistType::kCompactTHnSparseF, {{51, -0.5, 50.5}, centralityAxis, occupancyAxis}}});
        }
      }
      LOG(info) << "doprocessData[BestTrack]CentFT0C -> Size of the Data histograms:";
      registryData.print();
    }
    if (doprocessDataCorrelationwBestTracksInclusive) {
      registryData.add("Events/hMultMFTvsFT0A", "MultMFT_vs_FT0A", {HistType::kTH2F, {multAxis, multFT0aAxis}});
      registryData.add("Events/hMultMFTvsFT0C", "MultMFT_vs_FT0C", {HistType::kTH2F, {multAxis, multFT0cAxis}});
      registryData.add("Events/hNPVtracksVsFT0C", "NPVtracks_vs_FT0C", {HistType::kTH2F, {pvAxis, multFT0cAxis}});
      registryData.add("Events/hMultMFTvsFV0A", "MultMFT_vs_FV0A", {HistType::kTH2F, {multAxis, multFV0aAxis}});
      registryData.add("Events/hNPVtracksVsMultMFT", "NPVtracks_vs_MultMFT", {HistType::kTH2F, {pvAxis, multAxis}});
      LOG(info) << "doprocessDataCorrelationwBestTracksInclusive -> Size of the Data histograms:";
      registryData.print();
    }
    if (doprocessMcInclusive || doprocessMcBestInclusive) {
      registryMC.add("Events/McEvtStatus", "Number of events; Cut; occupancy", {HistType::kTH2F, {{static_cast<int>(McEvtStatus::nMcEvtStatus), -0.5, +static_cast<int>(McEvtStatus::nMcEvtStatus) - 0.5}, occupancyAxis}});
      std::array<std::string_view, static_cast<int>(McEvtStatus::nMcEvtStatus)> labelMcEvtStatus{
        "Rec all",
        "Rec sel",
        "Rec w/ mc coll",
        "Rec w/o split vtx",
        "Gen all"};
      for (int iBin = 0; iBin < static_cast<int>(McEvtStatus::nMcEvtStatus); iBin++) {
        registryMC.get<TH2>(HIST("Events/McEvtStatus"))->GetXaxis()->SetBinLabel(iBin + 1, labelMcEvtStatus[iBin].data());
      }
      if (doprocessMcBestInclusive) {
        registryMC.add({"Tracks/hMcTrackStatus", "Number of tracks; Cut; occupancy", {HistType::kTH2F, {{static_cast<int>(McTrackStatus::nMcTrackStatus), -0.5, +static_cast<int>(McTrackStatus::nMcTrackStatus) - 0.5}, occupancyAxis}}});
        std::array<std::string_view, static_cast<int>(McTrackStatus::nMcTrackStatus)> labelMcTrackStatus{
          "Best all",
          "Best sel",
          "Trk sel",
          "Has coll",
          "Reas rm",
          "Fake"};
        for (int iBin = 0; iBin < static_cast<int>(McTrackStatus::nMcTrackStatus); iBin++) {
          registryMC.get<TH2>(HIST("Tracks/hMcTrackStatus"))->GetXaxis()->SetBinLabel(iBin + 1, labelMcTrackStatus[iBin].data());
        }
        if (gConf.fillTrackQaHist) {
          registryMC.add({"Tracks/TrackAmbDegree", "; N_{coll}^{comp}; occupancy", {HistType::kTH2F, {{51, -0.5, 50.5}, occupancyAxis}}});
        }
      }
      if (gConf.fillTrackQaHist) {
        registryMC.add({"Tracks/NclustersEta", "; nClusters; #eta; occupancy", {HistType::kCompactTHnSparseF, {nclsAxis, etaAxis, occupancyAxis}}});
        registryMC.add({"Events/NtrkZvtxGen_t", "; N_{trk}; #it{z}_{vtx} (cm); occupancy", {HistType::kCompactTHnSparseF, {multAxis, zAxis, occupancyAxis}}});
        registryMC.add({"Events/NtrkZvtxGenRecEvt", "; N_{trk}; #it{z}_{vtx} (cm); occupancy", {HistType::kCompactTHnSparseF, {multAxis, zAxis, occupancyAxis}}});
        registryMC.add({"Events/NtrkZvtxRec", "; N_{trk}; #it{z}_{vtx} (cm); occupancy", {HistType::kCompactTHnSparseF, {multAxis, zAxis, occupancyAxis}}});
        registryMC.add({"Events/NotFoundEventZvtx", "; #it{z}_{vtx} (cm); occupancy", {HistType::kTH2F, {zAxis, occupancyAxis}}});
        registryMC.add({"Events/ZvtxDiff", "; Z_{rec} - Z_{gen} (cm); occupancy", {HistType::kTH2F, {deltaZAxis, occupancyAxis}}});
        registryMC.add({"Events/NgenZvtxSplit", "; N_{gen}; #it{z}_{vtx} (cm); occupancy", {HistType::kCompactTHnSparseF, {multAxis, zAxis, occupancyAxis}}});
        registryMC.add({"Events/NgenZvtxNoSplit", "; N_{gen}; #it{z}_{vtx} (cm); occupancy", {HistType::kCompactTHnSparseF, {multAxis, zAxis, occupancyAxis}}});
      }
      if (doprocessMcBestInclusive) {
        registryMC.add({"Tracks/EtaZvtx", "; #eta; #it{z}_{vtx} (cm); DCA_{XY} (cm); DCA_{Z} (cm); recTrkTypeAxis; occupancy", {HistType::kCompactTHnSparseF, {etaAxis, zAxis, dcaxyAxis, dcazAxis, recTrkTypeAxis, occupancyAxis}}});
      } else {
        registryMC.add({"Tracks/EtaZvtx", "; #eta; #it{z}_{vtx} (cm); recTrkTypeAxis; occupancy", {HistType::kCompactTHnSparseF, {etaAxis, zAxis, recTrkTypeAxis, occupancyAxis}}});
      }
      if (doprocessMcInclusive) {
        registryMC.add({"TracksMidrap/EtaZvtx", "; #eta; #it{z}_{vtx} (cm); DCA_{XY} (cm); DCA_{Z} (cm); recTrkTypeAxis; occupancy", {HistType::kCompactTHnSparseF, {etaMidrapAxis, zAxis, dcaxyAxis, dcazAxis, recTrkTypeAxis, occupancyAxis}}});
      }
      registryMC.add({"Tracks/EtaZvtxGen_t", "; #eta; #it{z}_{vtx} (cm); occupancy", {HistType::kCompactTHnSparseF, {etaAxis, zAxis, occupancyAxis}}});
      registryMC.add({"Tracks/EtaZvtxGen", "; #eta; #it{z}_{vtx} (cm); occupancy", {HistType::kCompactTHnSparseF, {etaAxis, zAxis, occupancyAxis}}});
      registryMC.add({"Tracks/EtaZvtxGenRecEvt", "; #eta; #it{z}_{vtx} (cm); occupancy", {HistType::kCompactTHnSparseF, {etaAxis, zAxis, occupancyAxis}}});
      registryMC.add({"Tracks/PhiEta", "; #varphi; #eta; occupancy", {HistType::kCompactTHnSparseF, {phiAxis, etaAxis, occupancyAxis}}});
      registryMC.add({"Tracks/PhiEtaGen_t", "; #varphi; #eta; occupancy", {HistType::kCompactTHnSparseF, {phiAxis, etaAxis, occupancyAxis}}});
      registryMC.add({"Tracks/PhiEtaGen", "; #varphi; #eta; occupancy", {HistType::kCompactTHnSparseF, {phiAxis, etaAxis, occupancyAxis}}});
      registryMC.add({"Tracks/PhiEtaGenRecEvt", "; #varphi; #eta; occupancy", {HistType::kCompactTHnSparseF, {phiAxis, etaAxis, occupancyAxis}}});
      LOG(info) << "doprocessMc[Best]Inclusive -> Size of the MC histograms:";
      registryMC.print();
    }
    if (doprocessMcCentFT0C || doprocessMcBestCentFT0C ||
        doprocessMcCentNGlobal || doprocessMcBestCentNGlobal ||
        doprocessMcCentMFT || doprocessMcBestCentMFT) {
      registryMC.add("Events/Centrality/McEvtStatus", "Number of events; Cut; centrality; occupancy", {HistType::kCompactTHnSparseF, {{static_cast<int>(McEvtStatus::nMcEvtStatus), -0.5, +static_cast<int>(McEvtStatus::nMcEvtStatus) - 0.5}, centralityAxis, occupancyAxis}});
      std::array<std::string_view, static_cast<int>(McEvtStatus::nMcEvtStatus)> labelMcEvtStatusCent{
        "Rec all",
        "Rec sel",
        "Rec w/ mc coll",
        "Rec w/o split vtx",
        "Gen all"};
      for (int iBin = 0; iBin < static_cast<int>(McEvtStatus::nMcEvtStatus); iBin++) {
        registryMC.get<CompactTHnSparse>(HIST("Events/Centrality/McEvtStatus"))->GetAxis(0)->SetBinLabel(iBin + 1, labelMcEvtStatusCent[iBin].data());
      }
      if (doprocessMcBestCentFT0C ||
          doprocessMcBestCentNGlobal ||
          doprocessMcBestCentMFT) {
        registryMC.add({"Tracks/Centrality/hMcTrackStatus", "Number of tracks; Cut; centrality; occupancy", {HistType::kCompactTHnSparseF, {{static_cast<int>(McTrackStatus::nMcTrackStatus), -0.5, +static_cast<int>(McTrackStatus::nMcTrackStatus) - 0.5}, centralityAxis, occupancyAxis}}});
        std::array<std::string_view, static_cast<int>(McTrackStatus::nMcTrackStatus)> labelMcEvtStatusCentBest{
          "Best all",
          "Best sel",
          "Trk sel",
          "Has coll",
          "Reas rm",
          "Fake"};
        for (int iBin = 0; iBin < static_cast<int>(McTrackStatus::nMcTrackStatus); iBin++) {
          registryMC.get<CompactTHnSparse>(HIST("Tracks/Centrality/hMcTrackStatus"))->GetAxis(0)->SetBinLabel(iBin + 1, labelMcEvtStatusCentBest[iBin].data());
        }
        if (gConf.fillTrackQaHist) {
          registryMC.add({"Tracks/Centrality/TrackAmbDegree", "; N_{coll}^{comp}; centrality; occupancy", {HistType::kCompactTHnSparseF, {{51, -0.5, 50.5}, centralityAxis, occupancyAxis}}});
        }
      }
      if (gConf.fillTrackQaHist) {
        registryMC.add({"Tracks/Centrality/NclustersEta", "; nClusters; #eta; centrality; occupancy", {HistType::kCompactTHnSparseF, {nclsAxis, etaAxis, centralityAxis, occupancyAxis}}});
        registryMC.add({"Events/Centrality/NtrkZvtxGen_t", "; N_{trk}; #it{z}_{vtx} (cm); centrality; occupancy", {HistType::kCompactTHnSparseF, {multAxis, zAxis, centralityAxis, occupancyAxis}}});
        registryMC.add({"Events/Centrality/NtrkZvtxGenRecEvt", "; N_{trk}; #it{z}_{vtx} (cm); centrality; occupancy", {HistType::kCompactTHnSparseF, {multAxis, zAxis, centralityAxis, occupancyAxis}}});
        registryMC.add({"Events/Centrality/NtrkZvtxRec", "; N_{trk}; #it{z}_{vtx} (cm); centrality; occupancy", {HistType::kCompactTHnSparseF, {multAxis, zAxis, centralityAxis, occupancyAxis}}});
        registryMC.add({"Events/Centrality/NotFoundEventZvtx", "; #it{z}_{vtx} (cm); centrality; occupancy", {HistType::kCompactTHnSparseF, {zAxis, centralityAxis, occupancyAxis}}});
        registryMC.add({"Events/Centrality/ZvtxDiff", "; Z_{rec} - Z_{gen} (cm); centrality; occupancy", {HistType::kCompactTHnSparseF, {deltaZAxis, centralityAxis, occupancyAxis}}});
        registryMC.add({"Events/Centrality/NgenZvtxSplit", "; N_{gen}; #it{z}_{vtx} (cm); centrality; occupancy", {HistType::kCompactTHnSparseF, {multAxis, zAxis, centralityAxis, occupancyAxis}}});
        registryMC.add({"Events/Centrality/NgenZvtxNoSplit", "; N_{gen}; #it{z}_{vtx} (cm); centrality; occupancy", {HistType::kCompactTHnSparseF, {multAxis, zAxis, centralityAxis, occupancyAxis}}});
      }
      if (doprocessMcBestCentFT0C ||
          doprocessMcBestCentNGlobal ||
          doprocessMcBestCentMFT) {
        registryMC.add({"Tracks/Centrality/EtaZvtx", "; #eta; #it{z}_{vtx} (cm); DCA_{XY} (cm); DCA_{Z} (cm); recTrkTypeAxis; centrality; occupancy", {HistType::kCompactTHnSparseF, {etaAxis, zAxis, dcaxyAxis, dcazAxis, recTrkTypeAxis, centralityAxis, occupancyAxis}}});
      } else {
        registryMC.add({"Tracks/Centrality/EtaZvtx", "; #eta; #it{z}_{vtx} (cm); recTrkTypeAxis; centrality; occupancy", {HistType::kCompactTHnSparseF, {etaAxis, zAxis, recTrkTypeAxis, centralityAxis, occupancyAxis}}});
      }
      if (doprocessMcCentFT0C ||
          doprocessMcCentNGlobal ||
          doprocessMcCentMFT) {
        registryMC.add({"TracksMidrap/Centrality/EtaZvtx", "; #eta; #it{z}_{vtx} (cm); DCA_{XY} (cm); DCA_{Z} (cm); recTrkTypeAxis; centrality; occupancy", {HistType::kCompactTHnSparseF, {etaMidrapAxis, zAxis, dcaxyAxis, dcazAxis, recTrkTypeAxis, centralityAxis, occupancyAxis}}});
      }
      registryMC.add({"Tracks/Centrality/EtaZvtxGen_t", "; #eta; #it{z}_{vtx} (cm); centrality; occupancy", {HistType::kCompactTHnSparseF, {etaAxis, zAxis, centralityAxis, occupancyAxis}}});
      registryMC.add({"Tracks/Centrality/EtaZvtxGen", "; #eta; #it{z}_{vtx} (cm); centrality; occupancy", {HistType::kCompactTHnSparseF, {etaAxis, zAxis, centralityAxis, occupancyAxis}}});
      registryMC.add({"Tracks/Centrality/EtaZvtxGenRecEvt", "; #eta; #it{z}_{vtx} (cm); centrality; occupancy", {HistType::kCompactTHnSparseF, {etaAxis, zAxis, centralityAxis, occupancyAxis}}});
      registryMC.add({"Tracks/Centrality/PhiEta", "; #varphi; #eta; centrality; occupancy", {HistType::kCompactTHnSparseF, {phiAxis, etaAxis, centralityAxis, occupancyAxis}}});
      registryMC.add({"Tracks/Centrality/PhiEtaGen_t", "; #varphi; #eta; centrality; occupancy", {HistType::kCompactTHnSparseF, {phiAxis, etaAxis, centralityAxis, occupancyAxis}}});
      registryMC.add({"Tracks/Centrality/PhiEtaGen", "; #varphi; #eta; centrality; occupancy", {HistType::kCompactTHnSparseF, {phiAxis, etaAxis, centralityAxis, occupancyAxis}}});
      registryMC.add({"Tracks/Centrality/PhiEtaGenRecEvt", "; #varphi; #eta; centrality; occupancy", {HistType::kCompactTHnSparseF, {phiAxis, etaAxis, centralityAxis, occupancyAxis}}});
      registryMC.add({"Events/Centrality/hRecZvtxCent", "; #it{z}_{vtx} (cm); centrality; occupancy", {HistType::kCompactTHnSparseF, {zAxis, centralityAxis, occupancyAxis}}});
      LOG(info) << "doprocessMc[Best]CentFT0C -> Size of the MC histograms:";
      registryMC.print();
    }
    if (doprocessMcEfficiencyInclusive || doprocessMcEfficiencyBestInclusive) {
      registryMC.add("Events/hMcEffStatus", "Number of events; Cut; occupancy", {HistType::kTH2F, {{static_cast<int>(McEffStatus::nMcEfftStatus), -0.5, +static_cast<int>(McEffStatus::nMcEfftStatus) - 0.5}, occupancyAxis}});
      std::array<std::string_view, static_cast<int>(McEffStatus::nMcEfftStatus)> labelMcEffStatus{
        "All",
        "Selected",
        "Has Mc Coll",
        "Split Vtx Removed"};
      for (int iBin = 0; iBin < static_cast<int>(McEffStatus::nMcEfftStatus); iBin++) {
        registryMC.get<TH2>(HIST("Events/hMcEffStatus"))->GetXaxis()->SetBinLabel(iBin + 1, labelMcEffStatus[iBin].data());
      }
      if (doprocessMcEfficiencyBestInclusive) {
        registryMC.add({"Tracks/hEffRec", ";#eta; #it{z}_{vtx} (cm); DCA_{XY} (cm); DCA_{Z} (cm); recTrkTypeAxis; occupancy", {HistType::kCompactTHnSparseF, {etaAxis, zAxis, dcaxyAxis, dcazAxis, recTrkTypeAxis, occupancyAxis}}});
      } else {
        registryMC.add({"Tracks/hEffRec", ";#eta; #it{z}_{vtx} (cm); recTrkTypeAxis; occupancy", {HistType::kCompactTHnSparseF, {etaAxis, zAxis, recTrkTypeAxis, occupancyAxis}}});
      }
      registryMC.add({"Events/hVtxZGen", ";#it{z}_{vtx} (cm); genEvtType; occupancy", {HistType::kCompactTHnSparseF, {zAxis, genTrkTypeAxis, occupancyAxis}}});
      registryMC.add({"Tracks/hEffGen", ";#eta; #it{z}_{vtx} (cm); genEvtType; occupancy", {HistType::kCompactTHnSparseF, {etaAxis, zAxis, genTrkTypeAxis, occupancyAxis}}});
      registryMC.add({"Events/hVtxZRec", "#it{z}_{vtx} (cm); occupancy", {HistType::kTH2F, {zAxis, occupancyAxis}}});
      registryMC.add({"Tracks/hEtaRes", "#eta resolution;;(#eta_{rec} - #eta_{gen})/#eta_{gen}; occupancy", {HistType::kCompactTHnSparseF, {etaAxis, {100, -1.0, 1.0}, occupancyAxis}}});
      LOG(info) << "doprocessMcEfficiency[Best]Inclusive -> Size of the MC histograms:";
      registryMC.print();
    }
    if (doprocessMcEfficiencyCentFT0C || doprocessMcEfficiencyBestCentFT0C ||
        doprocessMcEfficiencyCentNGlobal || doprocessMcEfficiencyBestCentNGlobal ||
        doprocessMcEfficiencyCentMFT || doprocessMcEfficiencyBestCentMFT) {
      registryMC.add("Events/Centrality/hMcEffStatus", "Number of events; Cut; centrality; occupancy", {HistType::kCompactTHnSparseF, {{static_cast<int>(McEffStatus::nMcEfftStatus), -0.5, +static_cast<int>(McEffStatus::nMcEfftStatus) - 0.5}, centralityAxis, occupancyAxis}});
      std::array<std::string_view, static_cast<int>(McEffStatus::nMcEfftStatus)> labelMcEffStatusCent{
        "All",
        "Selected",
        "Has Mc Coll",
        "Split Vtx Removed"};
      for (int iBin = 0; iBin < static_cast<int>(McEffStatus::nMcEfftStatus); iBin++) {
        registryMC.get<CompactTHnSparse>(HIST("Events/Centrality/hMcEffStatus"))->GetAxis(0)->SetBinLabel(iBin + 1, labelMcEffStatusCent[iBin].data());
      }
      if (doprocessMcEfficiencyBestCentFT0C ||
          doprocessMcEfficiencyBestCentNGlobal ||
          doprocessMcEfficiencyBestCentMFT) {
        registryMC.add({"Tracks/Centrality/hEffRec", ";#eta; #it{z}_{vtx} (cm); DCA_{XY} (cm); DCA_{Z} (cm); recTrkTypeAxis; centrality; occupancy", {HistType::kCompactTHnSparseF, {etaAxis, zAxis, dcaxyAxis, dcazAxis, recTrkTypeAxis, centralityAxis, occupancyAxis}}});
      } else {
        registryMC.add({"Tracks/Centrality/hEffRec", ";#eta; #it{z}_{vtx} (cm); recTrkTypeAxis; centrality; occupancy", {HistType::kCompactTHnSparseF, {etaAxis, zAxis, recTrkTypeAxis, centralityAxis, occupancyAxis}}});
      }
      registryMC.add({"Events/Centrality/hVtxZGen", ";#it{z}_{vtx} (cm); genEvtType; centrality; occupancy", {HistType::kCompactTHnSparseF, {zAxis, genTrkTypeAxis, centralityAxis, occupancyAxis}}});
      registryMC.add({"Tracks/Centrality/hEffGen", ";#eta; #it{z}_{vtx} (cm); genEvtType; centrality; occupancy", {HistType::kCompactTHnSparseF, {etaAxis, zAxis, genTrkTypeAxis, centralityAxis, occupancyAxis}}});
      registryMC.add({"Events/Centrality/hVtxZRec", "#it{z}_{vtx} (cm); centrality; occupancy", {HistType::kCompactTHnSparseF, {zAxis, centralityAxis, occupancyAxis}}});
      registryMC.add({"Tracks/Centrality/hEffRecClosure", ";#eta; #it{z}_{vtx} (cm); recTrkTypeAxis; centrality; occupancy", {HistType::kCompactTHnSparseF, {etaAxis, zAxis, recTrkTypeAxis, centralityAxis, occupancyAxis}}});
      LOG(info) << "doprocessMcEfficiency[Best]CentFT0C -> Size of the MC histograms:";
      registryMC.print();
    }
    if (doprocessMcEfficiencyIdxInlusive || doprocessMcEfficiencyIdxBestInlusive) {
      registryMC.add({"Tracks/hEffIdxGen", "; p_{T} (GeV/c); #eta; genEvtIdxType; occupancy", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, genEvtIdxTypeAxis, occupancyAxis}}});
      registryMC.add({"Tracks/hEffIdxRec", "; p_{T} (GeV/c); #eta; recEvtIdxType; occupancy", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, recEvtIdxTypeAxis, occupancyAxis}}});
      registryMC.add({"Tracks/NmftTrkPerPart", "; #it{N}_{mft tracks per particle}; occupancy", {HistType::kTH2F, {{10, 0.5, 10.5}, occupancyAxis}}});
      LOG(info) << "doprocessMcEfficiencyIdx[Best]Inlusive -> Size of the MC histograms:";
      registryMC.print();
    }
    if (doprocessMcEfficiencyIdxCentFT0C || doprocessMcEfficiencyIdxBestCentFT0C ||
        doprocessMcEfficiencyIdxCentNGlobal || doprocessMcEfficiencyIdxBestCentNGlobal ||
        doprocessMcEfficiencyIdxCentMFT || doprocessMcEfficiencyIdxBestCentMFT) {
      registryMC.add({"Tracks/Centrality/hEffIdxGen", "; p_{T} (GeV/c); #eta; genEvtIdxType; centrality; occupancy", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, genEvtIdxTypeAxis, centralityAxis, occupancyAxis}}});
      registryMC.add({"Tracks/Centrality/hEffIdxRec", "; p_{T} (GeV/c); #eta; recEvtIdxType; centrality; occupancy", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, recEvtIdxTypeAxis, centralityAxis, occupancyAxis}}});
      registryMC.add({"Tracks/Centrality/NmftTrkPerPart", "; #it{N}_{mft tracks per particle}; centrality; occupancy", {HistType::kCompactTHnSparseF, {{10, 0.5, 10.5}, centralityAxis, occupancyAxis}}});
      LOG(info) << "doprocessMcEfficiencyIdx[Best]CentFT0C -> Size of the MC histograms:";
      registryMC.print();
    }
    if (doprocessMcEfficiencyIdxBestLightInlusive) {
      registryMC.add({"Tracks/hEffIdxGen", "; p_{T} (GeV/c); #eta; genEvtIdxLightTypeAxis", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, genEvtIdxLightTypeAxis}}});
      registryMC.add({"Tracks/hEffIdxRec", "; p_{T} (GeV/c); #eta; DCA_{XY} (cm); DCA_{Z} (cm); recEvtIdxLightTypeAxis", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, dcaxyAxis, dcazAxis, recEvtIdxLightTypeAxis}}});
      registryMC.add({"Tracks/NmftTrkPerPart", "; #it{N}_{mft tracks per particle}", {HistType::kTH1F, {{10, 0.5, 10.5}}}});
      LOG(info) << "doprocessMcEfficiencyIdx[Best]LightInlusive -> Size of the MC histograms:";
      registryMC.print();
    }
    if (doprocessMcEfficiencyIdxBestLightCentFT0C ||
        doprocessMcEfficiencyIdxBestLightCentNGlobal ||
        doprocessMcEfficiencyIdxBestLightCentMFT) {
      registryMC.add({"Tracks/Centrality/hEffIdxGen", "; p_{T} (GeV/c); #eta; genEvtIdxLightTypeAxis; centrality", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, genEvtIdxLightTypeAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/hEffIdxRec", "; p_{T} (GeV/c); #eta; DCA_{XY} (cm); DCA_{Z} (cm); recEvtIdxLightTypeAxis; centrality", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, dcaxyAxis, dcazAxis, recEvtIdxLightTypeAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/NmftTrkPerPart", "; #it{N}_{mft tracks per particle}; centrality", {HistType::kTH1F, {{10, 0.5, 10.5}}}});
      LOG(info) << "doprocessMcEfficiencyIdx[Best]LightCentFT0C -> Size of the MC histograms:";
      registryMC.print();
    }
    if (doprocessMcSgnEvtLossCentFT0C ||
        doprocessMcSgnEvtLossCentNGlobal ||
        doprocessMcSgnEvtLossCentMFT) {
      registryMC.add("Events/hMcEvtLossStatus", "Number of events; Cut", {HistType::kTH1F, {{static_cast<int>(McEvtLossStatus::kMcEvtStatus), -0.5, +static_cast<int>(McEvtLossStatus::kMcEvtStatus) - 0.5}}});
      std::array<std::string_view, static_cast<int>(McEvtLossStatus::kMcEvtStatus)> labelMcEvtLossStatus{
        "All",
        "Z-vtx",
        "TVX",
        "InelGt0 coll",
        "InelGt0 in MFT",
        "Mc Evt Gt0 Rec Colls",
        "Mc Evt Has FT0",
        "Mc Evt Has TVX",
        "Mc Evt Best Coll Has TVX",
        "Mc Evt Has Rec Sel",
        "Mc Evt Has Rec Sel Best"};
      for (int iBin = 0; iBin < static_cast<int>(McEvtLossStatus::kMcEvtStatus); iBin++) {
        registryMC.get<TH1>(HIST("Events/hMcEvtLossStatus"))->GetXaxis()->SetBinLabel(iBin + 1, labelMcEvtLossStatus[iBin].data());
      }
      registryMC.add("Events/hEvtSigLossStatus", ";status", {HistType::kTH1F, {{4, 0.5, 4.5}}});
      auto hstat = registryMC.get<TH1>(HIST("Events/hEvtSigLossStatus"));
      hstat->GetXaxis()->SetBinLabel(1, "All MC gen events");
      hstat->GetXaxis()->SetBinLabel(2, "MC gen events w/ Nrec > 0 + evt. sel");
      hstat->GetXaxis()->SetBinLabel(3, "MC gen events w/ Nrec > 0 + evt. sel + best coll idx");
      hstat->GetXaxis()->SetBinLabel(4, "MC gen events with no rec events");
      registryMC.add({"Events/hNRecColls", "Number of times a generated collision is reconstructed; N; Counts", {HistType::kTH1F, {{10, -0.5, 9.5}}}});
      registryMC.add({"Events/hNRecCollsVsNPVContr", "Number of times a generated collision is reconstructed vs Number of PV contributors; Number of times a generated collision is reconstructed; Number of tracks used for the PV", {HistType::kTH2F, {{10, -0.5, 9.5}, multAxis}}});
      registryMC.add({"Events/hNRecCollsVsCent", "Number of times a generated collision is reconstructed vs centrality w/o Evt. Sel; Number of times a generated collision is reconstructed; centrality w/o Evt. Sel.", {HistType::kTH2F, {centralityAxis, {8, -0.5, 7.5}}}});
      registryMC.add({"Events/hNchGen", "Evt loss; Gen Nch FT0C; evtLossType", {HistType::kTH2F, {multAxis, evtLossTypeAxis}}});
      registryMC.add({"Events/hEvtSplitNRecHasBCFT0TVXVsCentVsMult", "Split MC rec events w/ BC+FT0+TVX.: Gen Nch vs Rec Cent; rec cent; Gen Nch ", {HistType::kTH2F, {centralityAxis, multAxis}}});
      registryMC.add({"Events/hEvtSplitNRecHasBestCollBCFT0TVXVsCentVsMult", "Split MC rec events w/ BestColl+BC+FT0+TVX: Gen Nch vs Rec Cent; rec cent; Gen Nch ", {HistType::kTH2F, {centralityAxis, multAxis}}});
      registryMC.add({"Events/hEvtSplitNRecEvtSelVsCentVsMult", "Split MC rec events w/ Rec Evt. Sel. (all vtx): Gen Nch vs Rec Cent; rec cent; Gen Nch ", {HistType::kTH2F, {centralityAxis, multAxis}}});
      registryMC.add({"Events/hEvtSplitNGenEvtGt0RecEvtSelVsCentVsMult", "Split MC gen events w/ Nrec > 0 + Evt. Sel.: Gen Nch vs Rec Cent; rec cent; Gen Nch ", {HistType::kTH2F, {centralityAxis, multAxis}}});
      registryMC.add({"Events/hEvtSplitNGenEvtGt0RecEvtSelBestVsCentVsMult", "Split MC gen events w/ Nrec > 0 + Evt. Sel. + Best Coll Idx: Gen Nch vs Rec Cent; rec cent; Gen Nch ", {HistType::kTH2F, {centralityAxis, multAxis}}});
      registryMC.add({"Events/hMultGenVsCent", "Gen Nch vs rec cent.; Gen Nch; Gen Nch; cent rec.", {HistType::kCompactTHnSparseF, {multAxis, multAxis, centralityAxis}}});
      registryMC.add({"Events/hMultGenVsCentMFTacc", "Gen Nch (MFT acc) vs rec cent.; Gen Nch (MFT acc); cent rec.", {HistType::kTH2F, {multAxis, centralityAxis}}});
      registryMC.add({"Events/hMultGenVsCentRecEvt", "Gen Nch w/ Nrec > 0 + Evt. Sel vs rec cent.; Gen Nch; Gen Nch; cent rec.", {HistType::kCompactTHnSparseF, {multAxis, multAxis, centralityAxis}}});
      registryMC.add({"Events/hMultGenVsCentRecEvtBest", "Gen Nch w/ Nrec > 0 + Evt. Sel + Best Coll Idx vs rec cent.; Gen Nch; Gen Nch; cent rec.", {HistType::kCompactTHnSparseF, {multAxis, multAxis, centralityAxis}}});
      registryMC.add({"Events/hMultGenVsCentRecEvtMFTacc", "Gen Nch (MFT acc) w/ Nrec > 0 + Evt. Sel vs rec cent.; Gen Nch (MFT acc); cent rec.", {HistType::kTH2F, {multAxis, centralityAxis}}});
      registryMC.add({"Events/hMultGenVsCentRecEvtBestMFTacc", "Gen Nch (MFT acc) w/ Nrec > 0 + Evt. Sel + Best Coll Idx vs rec cent.; Gen Nch (MFT acc); cent rec.", {HistType::kTH2F, {multAxis, centralityAxis}}});
      registryMC.add({"Tracks/hNchGenVsEta", "Gen Nch vs #eta; Gen Nch; #eta", {HistType::kTH2F, {multAxis, etaAxis}}});
      registryMC.add({"Tracks/hNchGenVsEtaWRecEvt", "Gen Nch w/ Nrec > 0 vs #eta; Gen Nch; #eta", {HistType::kTH2F, {multAxis, etaAxis}}});
      registryMC.add({"Tracks/hNchGenVsEtaRecEvt", "Gen Nch w/ Nrec > 0 + Evt. Sel vs #eta; Gen Nch; #eta", {HistType::kTH2F, {multAxis, etaAxis}}});
      registryMC.add({"Tracks/hNchGenVsEtaRecEvtBest", "Gen Nch w/ Nrec > 0 + Evt. Sel + Best Coll Idx vs #eta; Gen Nch; #eta", {HistType::kTH2F, {multAxis, etaAxis}}});
      registryMC.add({"Tracks/hNchGenVsEtaHasBCFT0TVX", "Gen Nch w/ BC+FT0+TVX vs #eta; Gen Nch; #eta", {HistType::kTH2F, {multAxis, etaAxis}}});
      registryMC.add({"Tracks/hNchGenVsEtaHasBestCollBCFT0TVX", "Gen Nch BestColl+BC+FT0+TVX vs #eta; Gen Nch; #eta", {HistType::kTH2F, {multAxis, etaAxis}}});
      LOG(info) << "doprocessMcSgnEvtLossCentFT0C -> Size of the MC histograms:";
      registryMC.print();
    }
    if (doprocessMcReassocDCA) {
      registryMC.add({"Events/Centrality/EvtGenRecReassoc", ";status;centrality", {HistType::kCompactTHnSparseF, {{3, 0.5, 3.5}, centralityAxis}}});
      auto heff = registryMC.get<CompactTHnSparse>(HIST("Events/Centrality/EvtGenRecReassoc"));
      heff->GetAxis(0)->SetBinLabel(1, "All reconstructed");
      heff->GetAxis(0)->SetBinLabel(2, "Selected reconstructed");
      heff->GetAxis(0)->SetBinLabel(3, "Remove split vertices");
      registryMC.add("Events/hCentBest", "; centrality", HistType::kTH1F, {centralityAxis});
      registryMC.add("Events/hGenMult", "Sel rec evt. vs generated mult; mult", HistType::kTH1F, {multAxis});
      registryMC.add("Events/hCentRecVsGenMult", "Rec cent vs gen mid-rapidity multiplicity; centrality; mult", HistType::kTH2F, {centralityAxis, multAxis});
      registryMC.add("Events/hCentRecFromGenMult", "Centrality from generated mult", HistType::kTH1F, {centralityAxis});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestRec", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestRecFake", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenPrim", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenTruthPrim", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenPrimWrongColl", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenTruthPrimWrongColl", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenPrimNonAmb", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenTruthPrimNonAmb", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenPrimNonAmbWrongColl", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenTruthPrimNonAmbWrongColl", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenPrimAmb", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenTruthPrimAmb", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenPrimAmbWrongColl", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenTruthPrimAmbWrongColl", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenSec", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenTruthSec", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenSecWrongColl", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenTruthSecWrongColl", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenSecNonAmb", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenTruthSecNonAmb", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenSecNonAmbWrongColl", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenTruthSecNonAmbWrongColl", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenSecAmb", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenTruthSecAmb", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenSecAmbWrongColl", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenTruthSecAmbWrongColl", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenSecWeak", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenSecMat", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenSecWeakNonAmb", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenSecMatNonAmb", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenSecWeakAmb", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenSecWeakAmbWrongColl", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenSecMatAmb", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      registryMC.add({"Tracks/Centrality/THnDCAxyBestGenSecMatAmbWrongColl", ";  p_{T} (GeV/c); #eta; Z_{vtx} (cm); DCA_{XY} (cm);  DCA_{Z} (cm)", {HistType::kCompactTHnSparseF, {ptAxis, etaAxis, zAxis, dcaxyAxis, dcazAxis, centralityAxis, centralityAxis}}});
      LOG(info) << "doprocessMcReassocDCA -> Size of the MC histograms:";
      registryMC.print();
    }
  }

  /// Filter (midrapidity selections)
  expressions::Filter fTrackSelectionITS = ncheckbit(aod::track::v001::detectorMap, (uint8_t)o2::aod::track::ITS) &&
                                           ncheckbit(aod::track::trackCutFlag, TrackSelectionITS);
  expressions::Filter fTrackSelectionTPC = ifnode(ncheckbit(aod::track::v001::detectorMap, (uint8_t)o2::aod::track::TPC),
                                                  ncheckbit(aod::track::trackCutFlag, TrackSelectionTPC), true);
  expressions::Filter fTrackSelectionDCA = ifnode(gConf.dcaZmidrap.node() > 0.f, nabs(aod::track::dcaZ) <= dcaZ && ncheckbit(aod::track::trackCutFlag, TrackSelectionDCAXYonly),
                                                  ncheckbit(aod::track::trackCutFlag, TrackSelectionDCA));

  /// Joined tables
  using FullBCs = soa::Join<aod::BCsWithTimestamps, aod::BcSels>;
  using CollBCs = soa::Join<aod::BCsWithTimestamps, aod::BcSels, aod::Run3MatchedToBCSparse>;
  using ExtBCs = soa::Join<aod::BCs, aod::Timestamps, aod::MatchedBCCollisionsSparseMulti>;
  /// Collisions
  using Colls = soa::Join<aod::Collisions, aod::EvSels>;
  using CollsCentFT0C = soa::Join<aod::Collisions, aod::CentFT0Cs, aod::EvSels>;
  using CollsCentNGlobal = soa::Join<aod::Collisions, aod::CentNGlobals, aod::EvSels>;
  using CollsCentMFT = soa::Join<aod::Collisions, aod::CentMFTs, aod::EvSels>;
  using CollsGenCentFT0C = soa::Join<aod::McCollisionLabels, aod::Collisions, aod::CentFT0Cs, aod::EvSels>;
  using CollsCorr = soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::PVMults, aod::CentFT0Cs, aod::CentFV0As, aod::CentFT0CVariant1s, aod::CentFT0Ms, aod::CentNGlobals, aod::CentMFTs>;
  using CollsMCExtra = soa::Join<aod::McCollisions, aod::McCollsExtra>;
  using CollsMCExtraMult = soa::Join<aod::McCollisions, aod::MultMCExtras, aod::McCollsExtra>;
  /// Tracks
  using MftTracksLabeled = soa::Join<aod::MFTTracks, aod::McMFTTrackLabels>;
  using MftBestTracksLabeled = soa::Join<aod::MFTTracks, aod::BestCollisionsFwd3d, aod::McMFTTrackLabels>;
  // midrapidity tracks
  using MidrapTracksLabeled = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::McTrackLabels, aod::TrackSelection>;
  using FiltMidrapTracksLabeled = soa::Filtered<MidrapTracksLabeled>;

  /// Particles
  using ParticlesIdx = soa::Join<aod::McParticles, aod::ParticlesToMftTracks>;

  template <typename C, bool isMC = false>
  float getMult(C const& collision)
  {
    float val = CInvalid;
    switch (gConf.multEstimator.value) {
      case MultE::CnoMult:
        return val;
      case MultE::CmultFT0C:
        if constexpr (!isMC) {
          return collision.centFT0C();
        } else {
          return collision.multMCFT0C();
        }
        break;
      case MultE::CmultFT0M:
        if constexpr (!isMC) {
          return collision.centFT0M();
        } else {
          return collision.multMCFT0C() + collision.multMCFT0A();
        }
        break;
      case MultE::CmultTPC:
        if constexpr (!isMC) {
          return collision.multTPC();
        } else {
          return collision.multMCNParticlesEta08();
        }
        break;
      case MultE::CmultMFT:
        if constexpr (!isMC) {
          return collision.centMFT();
        } else {
          return CInvalid;
          // return collision.multMCMFT(); // FIXME: uncomment when MC MFT mult is in available mcCentralityModule.cxx or in aod::MultMCExtras
        }
        break;
      default:
        LOGF(fatal, "No valid multiplicity estimator: %s", gConf.multEstimator.value);
        return val;
    }
  }

  float getMultMC(CollsMCExtraMult::iterator const& collision)
  {
    return getMult<CollsMCExtraMult::iterator, true>(collision);
  }

  template <typename T>
  float getDCAz(const T& track)
  {
    if constexpr (requires { track.bestDCAZ(); }) {
      return track.bestDCAZ();
    } else {
      return 999.;
    }
  }

  std::unordered_map<int64_t, int64_t> mapMcCollIdPerRecColl;
  template <typename C>
  void buildLookupTable(C const& collisions)
  {
    const auto& nRecoColls = collisions.size();
    mapMcCollIdPerRecColl.clear();
    mapMcCollIdPerRecColl.reserve(nRecoColls);
    int maxNcontributors = -1;
    for (auto const& collision : collisions) {
      // const int nContrib = collision.multPVTotalContributors();
      const int nContrib = collision.numContrib();
      if (maxNcontributors < nContrib) {
        maxNcontributors = nContrib;
        mapMcCollIdPerRecColl.emplace(collision.globalIndex(), collision.mcCollisionId());
      }
    }
  }

  std::unordered_set<int> mcIds;
  std::unordered_set<int> setRecCollSel;
  std::unordered_map<int, float> refCentByMcId;
  std::unordered_map<int, int> genCentByMcId;
  std::unordered_map<int, int> mapRecToMc;
  std::unordered_map<int, int> mapMcToRec;

  PresliceUnsorted<CollsGenCentFT0C> perCollMcRec = aod::mccollisionlabel::mcCollisionId;

  template <typename MC, typename P>
  void createMCIds(MC const& mcCollisions, CollsGenCentFT0C const& collisions, P const& particles)
  {
    const auto& nMcColls = mcCollisions.size();
    LOG(info) << "MC collisions: " << nMcColls;
    const auto& nRecoColls = collisions.size();
    LOG(info) << "Reconstructed collisions: " << nRecoColls;

    mcIds.clear();
    mcIds.reserve(nMcColls);
    setRecCollSel.clear();
    setRecCollSel.reserve(nRecoColls);
    refCentByMcId.clear();
    refCentByMcId.reserve(nMcColls);
    genCentByMcId.clear();
    genCentByMcId.reserve(nMcColls);
    mapMcCollIdPerRecColl.clear();
    mapMcCollIdPerRecColl.reserve(nRecoColls);
    mapRecToMc.clear();
    mapRecToMc.reserve(nRecoColls);
    mapMcToRec.clear();
    mapMcToRec.reserve(nRecoColls);

    for (const auto& mcCollision : mcCollisions) {
      const auto mcId = mcCollision.globalIndex();

      if (eventCuts.useZVtxCutMC && (std::abs(mcCollision.posZ()) >= eventCuts.maxZvtx)) {
        continue;
      }

      bool atLeastOne = false;
      int maxNcontributors = -1;
      float bestCollCent = CInvalid;

      auto groupedColls = collisions.sliceBy(perCollMcRec, mcId);
      for (auto const& collision : groupedColls) {
        const float lCent = getRecoCent(collision);
        if (!isGoodEvent<false>(collision)) {
          continue;
        }
        atLeastOne = true;

        // const int nContrib = collision.multPVTotalContributors();
        const int nContrib = collision.numContrib();
        if (maxNcontributors < nContrib) {
          maxNcontributors = nContrib;
          bestCollCent = lCent;
          mapMcCollIdPerRecColl.emplace(collision.globalIndex(), collision.mcCollisionId());
          mapRecToMc.emplace(collision.globalIndex(), collision.mcCollisionId());
          mapMcToRec.emplace(collision.mcCollisionId(), collision.globalIndex());
          setRecCollSel.insert(collision.globalIndex());
        }
      }

      if (!atLeastOne || bestCollCent == CInvalid) {
        continue;
      }

      auto partsPerMcColl = particles.sliceBy(perMCCol, mcId);
      const int genMult = countPartMidRap(partsPerMcColl);
      const float genCentClass = getCentGenMult(genMult);
      if (genCentClass == CInvalid) {
        continue;
      }
      if (genCentClass < eventCuts.minCentrality || genCentClass > eventCuts.maxCentrality) {
        continue;
      }
      registryMC.fill(HIST("Events/hCentBest"), bestCollCent);

      mcIds.insert(mcId);
      refCentByMcId.emplace(mcId, genCentClass);
      genCentByMcId[mcId] = genMult;

      registryMC.fill(HIST("Events/hGenMult"), genMult);
      registryMC.fill(HIST("Events/hCentRecFromGenMult"), genCentClass);
      registryMC.fill(HIST("Events/hCentRecVsGenMult"), bestCollCent, genMult);
    }
  }

  void initCCDB(ExtBCs::iterator const& bc)
  {
    if (mRunNumber == bc.runNumber()) {
      return;
    }

    grpmag = ccdb->getForTimeStamp<o2::parameters::GRPMagField>(gConf.grpmagPath, bc.timestamp());
    LOG(info) << "Setting magnetic field to current " << grpmag->getL3Current()
              << " A for run " << bc.runNumber()
              << " from its GRPMagField CCDB object";
    o2::base::Propagator::initFieldFromGRP(grpmag);
    mRunNumber = bc.runNumber();

    auto field = dynamic_cast<o2::field::MagneticField*>(TGeoGlobalMagField::Instance()->GetField());
    bZ = field->getBz(centerMFT.data());
    LOG(info) << "The field at the center of the MFT is bZ = " << bZ;
  }

  template <bool fillHis = true, typename B>
  bool isBestTrackSelected(const B& besttrack)
  {
    if constexpr (fillHis) {
      registryQC.fill(HIST("Tracks/hBestTrkSel"), static_cast<int>(TrkBestSel::trkBestSelAll));
    }
    if (besttrack.bestCollisionId() < CintZero) {
      return false;
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Tracks/hBestTrkSel"), static_cast<int>(TrkBestSel::trkBestSelCollID));
    }
    if (besttrack.ambDegree() == CintZero) {
      return false;
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Tracks/hBestTrkSel"), static_cast<int>(TrkBestSel::trkBestSelOrphan));
    }
    if (std::abs(besttrack.bestDCAXY()) >= trackCuts.maxDCAxy) {
      return false;
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Tracks/hBestTrkSel"), static_cast<int>(TrkBestSel::trkBestSelDCAxyCut));
    }
    if (trackCuts.useDCAzCut) {
      const float bestDcaZ = getDCAz(besttrack);
      if (std::abs(bestDcaZ) >= trackCuts.maxDCAz) {
        return false;
      }
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Tracks/hBestTrkSel"), static_cast<int>(TrkBestSel::trkBestSelDCAzCut));
    }
    return true;
  }

  template <bool fillHis = true, typename T>
  bool isTrackSelected(const T& track)
  {
    if constexpr (fillHis) {
      registryQC.fill(HIST("Tracks/hTrkSel"), static_cast<int>(TrkSel::trkSelAll));
    }
    if (track.nClusters() < trackCuts.minNclusterMft) {
      return false;
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Tracks/hTrkSel"), static_cast<int>(TrkSel::trkSelNCls));
    }
    if (trackCuts.useChi2Cut) {
      float nclMft = std::max(2.0f * track.nClusters() - 5.0f, 1.0f);
      float mftChi2NCl = track.chi2() / nclMft;
      if (mftChi2NCl > trackCuts.maxChi2NCl) {
        return false;
      }
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Tracks/hTrkSel"), static_cast<int>(TrkSel::trkSelChi2Ncl));
    }
    if (track.eta() < trackCuts.minEta || track.eta() > trackCuts.maxEta) {
      return false;
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Tracks/hTrkSel"), static_cast<int>(TrkSel::trkSelEta));
    }
    float phi = track.phi();
    o2::math_utils::bringTo02Pi(phi);
    if (phi < 0.f || TwoPI < phi) {
      return false;
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Tracks/hTrkSel"), static_cast<int>(TrkSel::trkSelPhi));
    }
    if (trackCuts.usePhiCut) {
      if (phi < trackCuts.minPhi || trackCuts.maxPhi < phi) {
        return false;
      }
      if (trackCuts.usePhiCutExtra) {
        if ((phi < trackCuts.phiCut) ||
            ((phi > PI - trackCuts.phiCut) && (phi < PI + trackCuts.phiCut)) ||
            (phi > TwoPI - trackCuts.phiCut) ||
            ((phi > ((PIHalf - 0.1) * PI) - trackCuts.phiCut) &&
             (phi < ((PIHalf - 0.1) * PI) + trackCuts.phiCut))) {
          return false;
        }
      }
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Tracks/hTrkSel"), static_cast<int>(TrkSel::trkSelPhiCut));
    }
    if (trackCuts.usePtCut && track.pt() < trackCuts.minPt) {
      return false;
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Tracks/hTrkSel"), static_cast<int>(TrkSel::trkSelPt));
    }
    if (trackCuts.requireCA && !track.isCA()) {
      return false;
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Tracks/hTrkSel"), static_cast<int>(TrkSel::trkSelCA));
    }
    return true;
  }

  template <typename C, typename T>
  int countTracks(T const& tracks, float z, float c, float occ)
  {
    auto nTrk = 0;
    for (auto const& track : tracks) {
      if (!isTrackSelected(track)) {
        continue;
      }
      float phi = track.phi();
      o2::math_utils::bringTo02Pi(phi);
      if constexpr (has_reco_cent<C>) {
        registryData.fill(HIST("Tracks/Centrality/EtaZvtx"), track.eta(), z, c, occ);
        registryData.fill(HIST("Tracks/Centrality/PhiEta"), phi, track.eta(), c, occ);
      } else {
        registryData.fill(HIST("Tracks/EtaZvtx"), track.eta(), z, occ);
        registryData.fill(HIST("Tracks/PhiEta"), phi, track.eta(), occ);
      }
      if (gConf.fillTrackQaHist) {
        if constexpr (has_reco_cent<C>) {
          registryData.fill(HIST("Tracks/Centrality/Chi2Eta"), track.chi2(), c, occ);
          registryData.fill(HIST("Tracks/Centrality/NclustersEta"), track.nClusters(), c, occ);
        } else {
          registryData.fill(HIST("Tracks/Chi2Eta"), track.chi2(), occ);
          registryData.fill(HIST("Tracks/NclustersEta"), track.nClusters(), occ);
        }
      }
      ++nTrk;
    }
    return nTrk;
  }

  template <typename C, typename T, typename B>
  int countBestTracks(T const& /*tracks*/, B const& besttracks, float z, float c, float occ)
  {
    auto nATrk = 0;
    for (auto const& atrack : besttracks) {
      if (!isBestTrackSelected(atrack)) {
        continue;
      }
      const float bestDcaZ = getDCAz(atrack);
      auto itrack = atrack.template mfttrack_as<T>();
      if (!isTrackSelected(itrack)) {
        continue;
      }
      float phi = itrack.phi();
      o2::math_utils::bringTo02Pi(phi);
      if constexpr (has_reco_cent<C>) {
        registryData.fill(HIST("Tracks/Centrality/EtaZvtx"), itrack.eta(), z, atrack.bestDCAXY(), bestDcaZ, c, occ);
        registryData.fill(HIST("Tracks/Centrality/PhiEta"), phi, itrack.eta(), c, occ);
      } else {
        registryData.fill(HIST("Tracks/EtaZvtx"), itrack.eta(), z, atrack.bestDCAXY(), bestDcaZ, occ);
        registryData.fill(HIST("Tracks/PhiEta"), phi, itrack.eta(), occ);
      }
      if (gConf.fillTrackQaHist) {
        if constexpr (has_reco_cent<C>) {
          registryData.fill(HIST("Tracks/Centrality/Chi2Eta"), itrack.chi2(), c, occ);
          registryData.fill(HIST("Tracks/Centrality/NclustersEta"), itrack.nClusters(), c, occ);
          registryData.fill(HIST("Tracks/Centrality/TrackAmbDegree"), atrack.ambDegree(), c, occ);
        } else {
          registryData.fill(HIST("Tracks/Chi2Eta"), itrack.chi2(), occ);
          registryData.fill(HIST("Tracks/NclustersEta"), itrack.nClusters(), occ);
          registryData.fill(HIST("Tracks/TrackAmbDegree"), atrack.ambDegree(), occ);
        }
        if (itrack.has_collision() && itrack.collisionId() != atrack.bestCollisionId()) {
          registryQC.fill(HIST("Tracks/hBestTrkSel"), static_cast<int>(TrkBestSel::trkBestSelNumReassoc));
          if constexpr (has_reco_cent<C>) {
            registryData.fill(HIST("Tracks/Centrality/ReTracksEtaZvtx"), itrack.eta(), itrack.template collision_as<C>().posZ(), c, occ);
            registryData.fill(HIST("Tracks/Centrality/ReTracksPhiEta"), phi, itrack.eta(), c, occ);
          } else {
            registryData.fill(HIST("Tracks/ReTracksEtaZvtx"), itrack.eta(), itrack.template collision_as<C>().posZ(), occ);
            registryData.fill(HIST("Tracks/ReTracksPhiEta"), phi, itrack.eta(), occ);
          }
        }
      }
      ++nATrk;
    }
    return nATrk;
  }

  template <typename P>
  bool isInelGt0wMft(P const& particles)
  {
    int nChrgMc = 0;
    for (auto const& particle : particles) {
      if (!isChrgParticle(particle.pdgCode())) {
        continue;
      }
      if (gConf.useParticleSel && !isParticleSelected(particle)) {
        continue;
      }
      nChrgMc++;
    }
    return nChrgMc != CintZero;
  }

  template <typename P>
  int countPartMidRap(P const& particles)
  {
    int nCh = 0;
    for (auto const& part : particles) {
      if (!isChrgParticle(part.pdgCode())) {
        continue;
      }
      if (!part.isPhysicalPrimary()) {
        continue;
      }
      if (part.eta() < trackCuts.minEtaGenMult || part.eta() > trackCuts.maxEtaGenMult) {
        continue;
      }
      nCh++;
    }
    return nCh;
  }

  float getCentGenMult(int nCharged)
  {
    const auto& genMultBinLimits = binOpt.genMultBins.value;
    const auto& recCentBinVal = binOpt.recCentBinCenters.value;
    if (genMultBinLimits.size() != recCentBinVal.size()) {
      LOGF(fatal, "genMultBinLimits size (%zu) is different from recCentBinVal size (%zu)", genMultBinLimits.size(), recCentBinVal.size());
    }
    for (size_t i = 0; i < genMultBinLimits.size(); ++i) {
      if (nCharged >= genMultBinLimits[i]) {
        return recCentBinVal[i];
      }
    }
    return CInvalid;
  }

  template <typename P>
  int countPart(P const& particles)
  {
    auto nCharged = 0;
    for (auto const& particle : particles) {
      if (!isChrgParticle(particle.pdgCode())) {
        continue;
      }
      if (gConf.useParticleSel && !isParticleSelected(particle)) {
        continue;
      }
      if (particle.eta() < trackCuts.minEta || particle.eta() > trackCuts.maxEta) {
        continue;
      }
      nCharged++;
    }
    return nCharged;
  }

  template <typename P>
  bool isParticleSelected(P const& particle)
  {
    if (gConf.usePrimaries && !particle.isPhysicalPrimary()) {
      return false;
    }
    if (!gConf.usePrimaries && (gConf.useSecondaries && particle.isPhysicalPrimary())) {
      return false;
    }
    if (particle.eta() < trackCuts.minEta || particle.eta() > trackCuts.maxEta) {
      return false;
    }
    float phi = particle.phi();
    o2::math_utils::bringTo02Pi(phi);
    if (phi < 0.f || TwoPI < phi) {
      return false;
    }
    if (trackCuts.usePhiCutGen) {
      if (phi < trackCuts.minPhi || trackCuts.maxPhi < phi) {
        return false;
      }
      if (trackCuts.usePhiCutExtra) {
        if ((phi < trackCuts.phiCut) ||
            ((phi > PI - trackCuts.phiCut) && (phi < PI + trackCuts.phiCut)) ||
            (phi > TwoPI - trackCuts.phiCut) ||
            ((phi > ((PIHalf - 0.1) * PI) - trackCuts.phiCut) &&
             (phi < ((PIHalf - 0.1) * PI) + trackCuts.phiCut))) {
          return false;
        }
      }
    }
    return true;
  }

  template <typename C>
  float getOccupancy(C const& collision, uint occEstimator)
  {
    switch (occEstimator) {
      case static_cast<int>(OccupancyEst::TrkITS):
        return collision.trackOccupancyInTimeRange();
      case static_cast<int>(OccupancyEst::Ft0C):
        return collision.ft0cOccupancyInTimeRange();
      default:
        LOG(fatal) << "No valid occupancy estimator ";
        break;
    }
    return -1.f;
  }

  void initHadronicRate(CollBCs::iterator const& bc)
  {
    if (mRunNumber == bc.runNumber()) {
      return;
    }
    mRunNumber = bc.runNumber();
    if (!gHadronicRate.contains(mRunNumber)) {
      auto runDuration = ccdb->getRunDuration(mRunNumber);
      mSOR = runDuration.first;
      mMinSeconds = std::floor(mSOR * 1.e-3);               /// round tsSOR to the highest integer lower than tsSOR
      float maxSec = std::ceil(runDuration.second * 1.e-3); /// round tsEOR to the lowest integer higher than tsEOR
      const AxisSpec axisSeconds{static_cast<int>((maxSec - mMinSeconds) / 20.f), 0, maxSec - mMinSeconds, "Seconds since SOR"};
      int hadronicRateBins = static_cast<int>(eventCuts.maxIR - eventCuts.minIR);
      gHadronicRate[mRunNumber] = registryData.add<TH2>(Form("HadronicRate/%i", mRunNumber), ";Time since SOR (s);Hadronic rate (kHz)", kTH2D, {axisSeconds, {hadronicRateBins, eventCuts.minIR, eventCuts.maxIR}}).get();
    }
    gCurrentHadronicRate = gHadronicRate[mRunNumber];
  }

  template <bool fillHis = false, typename C>
  bool isGoodEvent(C const& collision)
  {
    if constexpr (fillHis) {
      registryQC.fill(HIST("Events/hEvtSel"), static_cast<int>(EvtSel::evtAll));
    }
    if (!collision.sel8()) {
      return false;
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Events/hEvtSel"), static_cast<int>(EvtSel::evtSel));
    }
    if (eventCuts.requireIsGoodZvtxFT0VsPV && !collision.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV)) {
      return false;
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Events/hEvtSel"), static_cast<int>(EvtSel::evtIsGoodZvtx));
    }
    if (eventCuts.requireRejectSameBunchPileup && !collision.selection_bit(aod::evsel::kNoSameBunchPileup)) {
      return false;
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Events/hEvtSel"), static_cast<int>(EvtSel::evtNoSameBunchPileup));
    }
    if (collision.posZ() <= eventCuts.minZvtx || collision.posZ() >= eventCuts.maxZvtx) {
      return false;
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Events/hEvtSel"), static_cast<int>(EvtSel::evtZvtxCut));
    }
    if (eventCuts.requireNoCollInTimeRangeStd &&
        !collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard)) {
      return false;
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Events/hEvtSel"), static_cast<int>(EvtSel::evtNoCollInTimeRangeStd));
    }
    if (eventCuts.requireNoCollInTimeRangeNarrow &&
        !collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeNarrow)) {
      return false;
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Events/hEvtSel"), static_cast<int>(EvtSel::evtNoCollInTimeRangeNarrow));
    }
    if (eventCuts.requireNoCollInTimeRangeStrict && !collision.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStrict)) {
      return false;
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Events/hEvtSel"), static_cast<int>(EvtSel::evtNoCollInTimeRangeStrict));
    }
    if (eventCuts.requireNoCollInRofStrict && !collision.selection_bit(o2::aod::evsel::kNoCollInRofStrict)) {
      return false;
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Events/hEvtSel"), static_cast<int>(EvtSel::evtNoCollInRofStrict));
    }
    if (eventCuts.requireNoCollInRofStandard && !collision.selection_bit(o2::aod::evsel::kNoCollInRofStandard)) {
      return false;
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Events/hEvtSel"), static_cast<int>(EvtSel::evtNoCollInRofStandard));
    }
    if (eventCuts.requireNoHighMultCollInPrevRof && !collision.selection_bit(o2::aod::evsel::kNoHighMultCollInPrevRof)) {
      return false;
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Events/hEvtSel"), static_cast<int>(EvtSel::evtNoHighMultCollInPrevRof));
    }
    if (eventCuts.requireGoodITSLayersAll && !collision.selection_bit(o2::aod::evsel::kIsGoodITSLayersAll)) {
      return false;
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Events/hEvtSel"), static_cast<int>(EvtSel::evtGoodITSLayersAll));
    }
    if (eventCuts.minOccupancy >= 0 &&
        getOccupancy(collision, eventCuts.occupancyEstimator) <
          eventCuts.minOccupancy) {
      return false;
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Events/hEvtSel"), static_cast<int>(EvtSel::evtBelowMinOccup));
    }
    if (eventCuts.maxOccupancy >= 0 &&
        getOccupancy(collision, eventCuts.occupancyEstimator) >
          eventCuts.maxOccupancy) {
      return false;
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Events/hEvtSel"), static_cast<int>(EvtSel::evtAboveMaxOccup));
    }
    if (rctCuts.requireRCTFlagChecker && !rctChecker(collision)) {
      return false;
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Events/hEvtSel"), static_cast<int>(EvtSel::evtRCTFlagChecker));
    }
    if (rctCuts.requireRCTFlagCheckerExtra && !rctCheckerExtra(collision)) {
      return false;
    }
    if constexpr (fillHis) {
      registryQC.fill(HIST("Events/hEvtSel"), static_cast<int>(EvtSel::evtRCTFlagCheckerExtra));
    }
    return true;
  }

  /// @brief Selection of charged particles
  /// @return true: charged; false: not charged
  bool isChrgParticle(int code)
  {
    auto p = pdg->GetParticle(code);
    auto charge = 0.;
    if (p != nullptr) {
      charge = p->Charge();
    }
    return std::abs(charge) >= CminCharge;
  }

  template <bool isCent, typename P>
  void fillHistMC(P const& particles, float zvtx, float c, float occ, bool const gtZeroColl, bool const gtOneRec)
  {
    for (auto const& particle : particles) {
      if (!isChrgParticle(particle.pdgCode())) {
        continue;
      }
      if (gConf.useParticleSel && !isParticleSelected(particle)) {
        continue;
      }
      float phi = particle.phi();
      o2::math_utils::bringTo02Pi(phi);
      if (phi < 0.f || TwoPI < phi) {
        continue;
      }
      if constexpr (isCent) {
        registryMC.fill(HIST("Tracks/Centrality/EtaZvtxGen_t"), particle.eta(), zvtx, c, occ);
        registryMC.fill(HIST("Tracks/Centrality/PhiEtaGen_t"), phi, particle.eta(), c, occ);
      } else {
        registryMC.fill(HIST("Tracks/EtaZvtxGen_t"), particle.eta(), zvtx, occ);
        registryMC.fill(HIST("Tracks/PhiEtaGen_t"), phi, particle.eta(), occ);
      }
      if (gtZeroColl) {
        if constexpr (isCent) {
          registryMC.fill(HIST("Tracks/Centrality/EtaZvtxGen"), particle.eta(), zvtx, c, occ);
          registryMC.fill(HIST("Tracks/Centrality/PhiEtaGen"), phi, particle.eta(), c, occ);
        } else {
          registryMC.fill(HIST("Tracks/EtaZvtxGen"), particle.eta(), zvtx, occ);
          registryMC.fill(HIST("Tracks/PhiEtaGen"), phi, particle.eta(), occ);
        }
      }
      if (gtOneRec) {
        if constexpr (isCent) {
          registryMC.fill(HIST("Tracks/Centrality/EtaZvtxGenRecEvt"), particle.eta(), zvtx, c, occ);
          registryMC.fill(HIST("Tracks/Centrality/PhiEtaGenRecEvt"), phi, particle.eta(), c, occ);
        } else {
          registryMC.fill(HIST("Tracks/EtaZvtxGenRecEvt"), particle.eta(), zvtx, occ);
          registryMC.fill(HIST("Tracks/PhiEtaGenRecEvt"), phi, particle.eta(), occ);
        }
      }
    }
  }

  /// @brief process function for general event statistics
  void processTagging(FullBCs const& bcs, CollsCentFT0C const& collisions)
  {
    std::vector<typename std::decay_t<decltype(collisions)>::iterator> cols;
    for (auto const& bc : bcs) {
      if (static_cast<int>(bc.selection_bit(aod::evsel::kIsBBT0A) &&
                           bc.selection_bit(aod::evsel::kIsBBT0C)) != 0) {
        registryQC.fill(HIST("hBcSel"), 0);
        cols.clear();
        for (auto const& collision : collisions) {
          if (collision.has_foundBC()) {
            if (collision.foundBCId() == bc.globalIndex()) {
              cols.emplace_back(collision);
            }
          } else if (collision.bcId() == bc.globalIndex()) {
            cols.emplace_back(collision);
          }
        }
        LOGP(debug, "BC {} has {} collisions", bc.globalBC(), cols.size());
        if (!cols.empty()) {
          registryQC.fill(HIST("hBcSel"), 1);
          if (cols.size() > 1) {
            registryQC.fill(HIST("hBcSel"), 2);
          }
        }
      }
    }
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processTagging, "Collect event sample stats", true);

  std::vector<int> nTrkPerCol;
  std::vector<float> centPerCol;
  std::vector<float> occPerCol;

  /// @brief process function for counting tracks
  template <typename C>
  void processData(typename C::iterator const& collision,
                   aod::MFTTracks const& tracks,
                   CollBCs const& /*bcs*/)
  {
    nTrkPerCol.clear();
    centPerCol.clear();
    occPerCol.clear();
    float c = getRecoCent(collision);
    float occ = getOccupancy(collision, eventCuts.occupancyEstimator);
    auto bc = collision.template foundBC_as<CollBCs>();
    if constexpr (has_reco_cent<C>) {
      registryData.fill(HIST("Events/Centrality/DataEvtStatus"), static_cast<float>(DataEvtStatus::kDataAll), c, occ);
    } else {
      registryData.fill(HIST("Events/DataEvtStatus"), static_cast<float>(DataEvtStatus::kDataAll), occ);
    }
    if (gConf.useIRFromCCDB) {
      initHadronicRate(bc);
      float ir = !gConf.intRateSource.value.empty() ? rateFetcher.fetch(ccdb.service, bc.timestamp(), bc.runNumber(), gConf.intRateSource, gConf.intRateCrashOnNull) * 1.e-3 : -1;
      if constexpr (has_reco_cent<C>) {
        registryData.fill(HIST("Events/Centrality/hInteractionRate"), ir, c, occ);
      } else {
        registryData.fill(HIST("Events/hInteractionRate"), ir, occ);
      }
      float seconds = bc.timestamp() * 1.e-3 - mMinSeconds;
      if (gConf.useIRCut && (ir < eventCuts.minIR || ir > eventCuts.maxIR)) { // cut on hadronic rate
        return;
      }
      gCurrentHadronicRate->Fill(seconds, ir);
    }
    if (!gConf.useEvtSel || isGoodEvent<true>(collision)) {
      auto z = collision.posZ();
      centPerCol.emplace_back(c);
      occPerCol.emplace_back(occ);
      if constexpr (has_reco_cent<C>) {
        registryData.fill(HIST("Events/Centrality/DataEvtStatus"), static_cast<float>(DataEvtStatus::kDataSel), c, occ);
        registryData.fill(HIST("Events/Centrality/hZvtxCent"), z, c, occ);
      } else {
        registryData.fill(HIST("Events/DataEvtStatus"), static_cast<float>(DataEvtStatus::kDataSel), occ);
      }
      auto nTrk = countTracks<C>(tracks, z, c, occ);
      nTrkPerCol.emplace_back(nTrk);
      if (gConf.fillTrackQaHist) {
        for (auto i = 0U; i < nTrkPerCol.size(); ++i) {
          if constexpr (has_reco_cent<C>) {
            registryData.fill(HIST("Events/Centrality/NtrkZvtx"), nTrkPerCol[i], z, centPerCol[i], occPerCol[i]);
          } else {
            registryData.fill(HIST("Events/NtrkZvtx"), nTrkPerCol[i], z, occPerCol[i]);
          }
        }
      }
    } else {
      if constexpr (has_reco_cent<C>) {
        registryData.fill(HIST("Events/Centrality/DataEvtStatus"), static_cast<float>(DataEvtStatus::kDataRej), c, occ);
      } else {
        registryData.fill(HIST("Events/DataEvtStatus"), static_cast<float>(DataEvtStatus::kDataRej), occ);
      }
    }
  }

  /// @brief process function for counting tracks (based on BestCollisionsFwd3d table)
  template <typename C>
  void processDatawBestTracks(typename C::iterator const& collision,
                              aod::MFTTracks const& tracks,
                              soa::SmallGroups<aod::BestCollisionsFwd3d> const& besttracks,
                              CollBCs const& /*bcs*/)
  {
    nTrkPerCol.clear();
    centPerCol.clear();
    occPerCol.clear();
    float c = getRecoCent(collision);
    float occ = getOccupancy(collision, eventCuts.occupancyEstimator);
    auto bc = collision.template foundBC_as<CollBCs>();
    if constexpr (has_reco_cent<C>) {
      registryData.fill(HIST("Events/Centrality/DataEvtStatus"), static_cast<float>(DataEvtStatus::kDataAll), c, occ);
    } else {
      registryData.fill(HIST("Events/DataEvtStatus"), static_cast<float>(DataEvtStatus::kDataAll), occ);
    }
    if (gConf.useIRFromCCDB) {
      initHadronicRate(bc);
      float ir = !gConf.intRateSource.value.empty() ? rateFetcher.fetch(ccdb.service, bc.timestamp(), bc.runNumber(), gConf.intRateSource, gConf.intRateCrashOnNull) * 1.e-3 : -1;
      if constexpr (has_reco_cent<C>) {
        registryData.fill(HIST("Events/Centrality/hInteractionRate"), ir, c, occ);
      } else {
        registryData.fill(HIST("Events/hInteractionRate"), ir, occ);
      }
      float seconds = bc.timestamp() * 1.e-3 - mMinSeconds;
      if (gConf.useIRCut && (ir < eventCuts.minIR || ir > eventCuts.maxIR)) { // cut on hadronic rate
        return;
      }
      gCurrentHadronicRate->Fill(seconds, ir);
    }
    if (!gConf.useEvtSel || isGoodEvent<true>(collision)) {
      auto z = collision.posZ();
      centPerCol.emplace_back(c);
      occPerCol.emplace_back(occ);
      if constexpr (has_reco_cent<C>) {
        registryData.fill(HIST("Events/Centrality/DataEvtStatus"), static_cast<float>(DataEvtStatus::kDataSel), c, occ);
        registryData.fill(HIST("Events/Centrality/hZvtxCent"), z, c, occ);
      } else {
        registryData.fill(HIST("Events/DataEvtStatus"), static_cast<float>(DataEvtStatus::kDataSel), occ);
      }
      auto nBestTrks = countBestTracks<C>(tracks, besttracks, z, c, occ);
      nTrkPerCol.emplace_back(nBestTrks);
      if (gConf.fillTrackQaHist) {
        for (auto i = 0U; i < nTrkPerCol.size(); ++i) {
          if constexpr (has_reco_cent<C>) {
            registryData.fill(HIST("Events/Centrality/NtrkZvtx"), nTrkPerCol[i], z, centPerCol[i], occPerCol[i]);
          } else {
            registryData.fill(HIST("Events/NtrkZvtx"), nTrkPerCol[i], z, occPerCol[i]);
          }
        }
      }
    } else {
      if constexpr (has_reco_cent<C>) {
        registryData.fill(HIST("Events/Centrality/DataEvtStatus"), static_cast<float>(DataEvtStatus::kDataRej), c, occ);
      } else {
        registryData.fill(HIST("Events/DataEvtStatus"), static_cast<float>(DataEvtStatus::kDataRej), occ);
      }
    }
  }

  void processDataInclusive(Colls::iterator const& collision, aod::MFTTracks const& tracks, CollBCs const& bcs)
  {
    processData<Colls>(collision, tracks, bcs);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processDataInclusive, "Count tracks (inclusive)", false);

  void processDataCentFT0C(CollsCentFT0C::iterator const& collision, aod::MFTTracks const& tracks, CollBCs const& bcs)
  {
    processData<CollsCentFT0C>(collision, tracks, bcs);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processDataCentFT0C, "Count tracks in FT0C centrality bins", false);

  void processDataCentNGlobal(CollsCentNGlobal::iterator const& collision, aod::MFTTracks const& tracks, CollBCs const& bcs)
  {
    processData<CollsCentNGlobal>(collision, tracks, bcs);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processDataCentNGlobal, "Count tracks in NGlobal centrality bins", false);

  void processDataCentMFT(CollsCentMFT::iterator const& collision, aod::MFTTracks const& tracks, CollBCs const& bcs)
  {
    processData<CollsCentMFT>(collision, tracks, bcs);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processDataCentMFT, "Count tracks in MFT centrality bins", false);

  void processDatawBestTracksInclusive(Colls::iterator const& collision, aod::MFTTracks const& tracks, soa::SmallGroups<aod::BestCollisionsFwd3d> const& besttracks, CollBCs const& bcs)
  {
    processDatawBestTracks<Colls>(collision, tracks, besttracks, bcs);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processDatawBestTracksInclusive, "Count tracks based on BestCollisionsFwd3d table (inclusive)", false);

  void processDatawBestTracksCentFT0C(CollsCentFT0C::iterator const& collision, aod::MFTTracks const& tracks, soa::SmallGroups<aod::BestCollisionsFwd3d> const& besttracks, CollBCs const& bcs)
  {
    processDatawBestTracks<CollsCentFT0C>(collision, tracks, besttracks, bcs);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processDatawBestTracksCentFT0C, "Count tracks in FT0C centrality bins based on BestCollisionsFwd3d table", false);

  void processDatawBestTracksCentNGlobal(CollsCentNGlobal::iterator const& collision, aod::MFTTracks const& tracks, soa::SmallGroups<aod::BestCollisionsFwd3d> const& besttracks, CollBCs const& bcs)
  {
    processDatawBestTracks<CollsCentNGlobal>(collision, tracks, besttracks, bcs);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processDatawBestTracksCentNGlobal, "Count tracks in NGlobal centrality bins based on BestCollisionsFwd3d table", false);

  void processDatawBestTracksCentMFT(CollsCentMFT::iterator const& collision, aod::MFTTracks const& tracks, soa::SmallGroups<aod::BestCollisionsFwd3d> const& besttracks, CollBCs const& bcs)
  {
    processDatawBestTracks<CollsCentMFT>(collision, tracks, besttracks, bcs);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processDatawBestTracksCentMFT, "Count tracks in MFT centrality bins based on BestCollisionsFwd3d table", false);

  template <typename C>
  void processDataCorrelationwBestTracks(typename C::iterator const& collision,
                                         aod::MFTTracks const& /*tracks*/,
                                         soa::SmallGroups<aod::BestCollisionsFwd3d> const& besttracks)
  {
    if (!isGoodEvent<false>(collision)) {
      return;
    }
    auto nBestTrks = 0;
    for (auto const& atrack : besttracks) {
      if (gConf.useTrackSel && !isBestTrackSelected<false>(atrack)) {
        continue;
      }
      auto itrack = atrack.template mfttrack_as<aod::MFTTracks>();
      if (itrack.eta() < trackCuts.minEta || itrack.eta() > trackCuts.maxEta) {
        continue;
      }
      if (gConf.useTrackSel && !isTrackSelected<true>(itrack)) {
        continue;
      }
      nBestTrks++;
    }
    registryData.fill(HIST("Events/hMultMFTvsFT0A"), nBestTrks, collision.multFT0A());
    registryData.fill(HIST("Events/hMultMFTvsFT0C"), nBestTrks, collision.multFT0C());
    registryData.fill(HIST("Events/hNPVtracksVsFT0C"), collision.multNTracksPV(), collision.multFT0C());
    registryData.fill(HIST("Events/hMultMFTvsFV0A"), nBestTrks, collision.multFV0A());
    registryData.fill(HIST("Events/hNPVtracksVsMultMFT"), collision.multNTracksPV(), nBestTrks);
  }

  void processDataCorrelationwBestTracksInclusive(CollsCorr::iterator const& collision,
                                                  aod::MFTTracks const& tracks,
                                                  soa::SmallGroups<aod::BestCollisionsFwd3d> const& besttracks)
  {
    processDataCorrelationwBestTracks<CollsCorr>(collision, tracks, besttracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processDataCorrelationwBestTracksInclusive, "Process correlation QA based on BestCollisionsFwd3d table", false);

  Partition<aod::McParticles> mcSample = (aod::mcparticle::eta < trackCuts.maxEta) && (aod::mcparticle::eta > trackCuts.minEta);
  Preslice<MftTracksLabeled> perColMcFiltTrk = o2::aod::fwdtrack::collisionId;
  Preslice<MidrapTracksLabeled> perColMcFiltTrkMidrap = aod::track::collisionId;

  std::vector<int> nRecPerCol;
  std::vector<float> centRecPerCol;
  std::vector<float> occRecPerCol;

  template <typename MC, typename C>
  void processMc(typename MC::iterator const& mcCollision,
                 soa::SmallGroups<soa::Join<C, aod::McCollisionLabels>> const& collisions,
                 aod::McParticles const& particles,
                 MftTracksLabeled const& tracks,
                 FiltMidrapTracksLabeled const& midtracks)
  {
    nRecPerCol.clear();
    centRecPerCol.clear();
    occRecPerCol.clear();
    LOGP(debug, "MC col {} has {} reco cols", mcCollision.globalIndex(), collisions.size());

    float cGen = -1;
    if (eventCuts.useGenMult) {
      cGen = mcCollision.multMCFT0C();
    }
    if constexpr (has_reco_cent<C>) {
      auto cRec = CInvalid;
      for (const auto& collision : collisions) {
        if (!isGoodEvent<false>(collision)) {
          continue;
        }
        if (gConf.rmSplitVertex && collision.globalIndex() != mcCollision.bestCollisionIndex()) {
          continue;
        }
        cRec = getRecoCent(collision);
      }
      if (cGen < 0 && cRec >= 0) {
        cGen = cRec;
      }
    }
    auto occRec = CInvalid;
    for (const auto& collision : collisions) {
      if (!isGoodEvent<false>(collision)) {
        continue;
      }
      if (gConf.rmSplitVertex && collision.globalIndex() != mcCollision.bestCollisionIndex()) {
        continue;
      }
      occRec = getOccupancy(collision, eventCuts.occupancyEstimator);
    }

    bool gtZeroColl = false;
    bool gtOneRec = false;
    int gtOneColl = 0;
    for (auto const& collision : collisions) {
      if constexpr (has_reco_cent<C>) {
        registryMC.fill(HIST("Events/Centrality/McEvtStatus"), static_cast<float>(McEvtStatus::kMcRecAll), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
      } else {
        registryMC.fill(HIST("Events/McEvtStatus"), static_cast<float>(McEvtStatus::kMcRecAll), getOccupancy(collision, eventCuts.occupancyEstimator));
      }
      if (!gConf.useEvtSel || isGoodEvent<true>(collision)) {
        gtZeroColl = true;
        ++gtOneColl;
        if constexpr (has_reco_cent<C>) {
          registryMC.fill(HIST("Events/Centrality/McEvtStatus"), static_cast<float>(McEvtStatus::kMcRecSel), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
        } else {
          registryMC.fill(HIST("Events/McEvtStatus"), static_cast<float>(McEvtStatus::kMcRecSel), getOccupancy(collision, eventCuts.occupancyEstimator));
        }
        if (!collision.has_mcCollision()) {
          continue;
        }
        if constexpr (has_reco_cent<C>) {
          registryMC.fill(HIST("Events/Centrality/McEvtStatus"), static_cast<float>(McEvtStatus::kMcRecHasMcColl), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
        } else {
          registryMC.fill(HIST("Events/McEvtStatus"), static_cast<float>(McEvtStatus::kMcRecHasMcColl), getOccupancy(collision, eventCuts.occupancyEstimator));
        }
        if (gConf.rmSplitVertex && collision.globalIndex() != mcCollision.bestCollisionIndex()) {
          continue;
        }
        gtOneRec = true;
        centRecPerCol.emplace_back(getRecoCent(collision));
        occRecPerCol.emplace_back(getOccupancy(collision, eventCuts.occupancyEstimator));

        if constexpr (has_reco_cent<C>) {
          registryMC.fill(HIST("Events/Centrality/McEvtStatus"), static_cast<float>(McEvtStatus::kMcRecNoSplitVtx), cGen, occRec);
          registryMC.fill(HIST("Events/Centrality/hRecZvtxCent"), collision.posZ(), cGen, occRec);
        } else {
          registryMC.fill(HIST("Events/McEvtStatus"), static_cast<float>(McEvtStatus::kMcRecNoSplitVtx), occRec);
        }

        // midrapidity tracks for weak deacy correction study
        auto midtracksPerCol = midtracks.sliceBy(perColMcFiltTrkMidrap, collision.globalIndex());
        for (auto const& midtrack : midtracksPerCol) {
          if (std::abs(midtrack.eta()) >= trackCuts.etaRangeMidrap) {
            continue;
          }
          if constexpr (has_reco_cent<C>) {
            registryMC.fill(HIST("TracksMidrap/Centrality/EtaZvtx"), midtrack.eta(), collision.posZ(), midtrack.dcaXY(), midtrack.dcaZ(), static_cast<float>(McRecTrkType::kTrkPreSel), cGen, occRec);
          } else {
            registryMC.fill(HIST("TracksMidrap/EtaZvtx"), midtrack.eta(), collision.posZ(), midtrack.dcaXY(), midtrack.dcaZ(), static_cast<float>(McRecTrkType::kTrkPreSel), occRec);
          }
          if (midtrack.has_mcParticle() && (!trackCuts.removeFakeByMcMask || (midtrack.mcMask() == trackCuts.selMcMask))) {
            if constexpr (has_reco_cent<C>) {
              registryMC.fill(HIST("TracksMidrap/Centrality/EtaZvtx"), midtrack.eta(), collision.posZ(), midtrack.dcaXY(), midtrack.dcaZ(), static_cast<float>(McRecTrkType::kTrkSel), cGen, occRec);
            } else {
              registryMC.fill(HIST("TracksMidrap/EtaZvtx"), midtrack.eta(), collision.posZ(), midtrack.dcaXY(), midtrack.dcaZ(), static_cast<float>(McRecTrkType::kTrkSel), occRec);
            }
            const auto& particle = midtrack.template mcParticle_as<aod::McParticles>();
            if (collision.mcCollisionId() != particle.mcCollisionId()) {
              continue;
            }
            bool isPhysicalPrimary = particle.isPhysicalPrimary();
            bool isSecondary = (particle.has_mothers() && particle.getProcess() == TMCProcess::kPDecay);
            if (!isPhysicalPrimary && !isSecondary) {
              continue;
            }
            int particleOrigin = -1;
            auto particleMother = particle.template mothers_as<aod::McParticles>().front();
            if (particle.isPhysicalPrimary()) {
              particleOrigin = static_cast<int>(McRecTrkType::kPrimary);
            } else if (particleMother.isPhysicalPrimary() && particle.getProcess() == TMCProcess::kPDecay) {
              particleOrigin = static_cast<int>(McRecTrkType::kSecondary);
              if (particleMother.pdgCode() == PDG_t::kK0Short || std::abs(particleMother.pdgCode()) == PDG_t::kLambda0) {
                particleOrigin = static_cast<int>(McRecTrkType::kStrangeDecay);
              }
            }
            if constexpr (has_reco_cent<C>) {
              registryMC.fill(HIST("TracksMidrap/Centrality/EtaZvtx"), midtrack.eta(), collision.posZ(), midtrack.dcaXY(), midtrack.dcaZ(), static_cast<float>(particleOrigin), cGen, occRec);
            } else {
              registryMC.fill(HIST("TracksMidrap/EtaZvtx"), midtrack.eta(), collision.posZ(), midtrack.dcaXY(), midtrack.dcaZ(), static_cast<float>(particleOrigin), occRec);
            }
          } else {
            if constexpr (has_reco_cent<C>) {
              registryMC.fill(HIST("TracksMidrap/Centrality/EtaZvtx"), midtrack.eta(), collision.posZ(), midtrack.dcaXY(), midtrack.dcaZ(), static_cast<int>(McRecTrkType::kTrkFake), cGen, occRec);
            } else {
              registryMC.fill(HIST("TracksMidrap/EtaZvtx"), midtrack.eta(), collision.posZ(), midtrack.dcaXY(), midtrack.dcaZ(), static_cast<float>(McRecTrkType::kTrkFake), occRec);
            }
          }
        }

        auto nTrkRec = 0;
        auto perColSample = tracks.sliceBy(perColMcFiltTrk, collision.globalIndex());
        for (auto const& track : perColSample) {
          if (!isTrackSelected(track)) {
            continue;
          }
          float phi = track.phi();
          o2::math_utils::bringTo02Pi(phi);
          if constexpr (has_reco_cent<C>) {
            registryMC.fill(HIST("Tracks/Centrality/EtaZvtx"), track.eta(), collision.posZ(), static_cast<float>(McRecTrkType::kTrkPreSel), cGen, occRec);
          } else {
            registryMC.fill(HIST("Tracks/EtaZvtx"), track.eta(), collision.posZ(), static_cast<float>(McRecTrkType::kTrkPreSel), occRec);
          }
          if (track.has_mcParticle() && (!trackCuts.removeFakeByMcMask || (track.mcMask() == trackCuts.selMcMask))) {
            if constexpr (has_reco_cent<C>) {
              registryMC.fill(HIST("Tracks/Centrality/EtaZvtx"), track.eta(), collision.posZ(), static_cast<float>(McRecTrkType::kTrkSel), cGen, occRec);
            } else {
              registryMC.fill(HIST("Tracks/EtaZvtx"), track.eta(), collision.posZ(), static_cast<float>(McRecTrkType::kTrkSel), occRec);
            }
            const auto& particle = track.template mcParticle_as<aod::McParticles>();
            if (collision.mcCollisionId() != particle.mcCollisionId()) {
              continue;
            }
            bool isPhysicalPrimary = particle.isPhysicalPrimary();
            bool isSecondary = (particle.has_mothers() && particle.getProcess() == TMCProcess::kPDecay);
            if (!isPhysicalPrimary && !isSecondary) {
              continue;
            }
            int particleOrigin = -1;
            auto particleMother = particle.template mothers_as<aod::McParticles>().front();
            if (particle.isPhysicalPrimary()) {
              particleOrigin = static_cast<int>(McRecTrkType::kPrimary);
            } else if (particleMother.isPhysicalPrimary() && particle.getProcess() == TMCProcess::kPDecay) {
              particleOrigin = static_cast<int>(McRecTrkType::kSecondary);
              if (particleMother.pdgCode() == PDG_t::kK0Short || std::abs(particleMother.pdgCode()) == PDG_t::kLambda0) {
                particleOrigin = static_cast<int>(McRecTrkType::kStrangeDecay);
              }
            }
            if constexpr (has_reco_cent<C>) {
              registryMC.fill(HIST("Tracks/Centrality/EtaZvtx"), track.eta(), collision.posZ(), static_cast<float>(particleOrigin), cGen, occRec);
              registryMC.fill(HIST("Tracks/Centrality/PhiEta"), phi, track.eta(), cGen, occRec);
              if (gConf.fillTrackQaHist) {
                registryMC.fill(HIST("Tracks/Centrality/NclustersEta"), track.nClusters(), track.eta(), cGen, occRec);
              }
            } else {
              registryMC.fill(HIST("Tracks/EtaZvtx"), track.eta(), collision.posZ(), static_cast<float>(particleOrigin), occRec);
              registryMC.fill(HIST("Tracks/PhiEta"), phi, track.eta(), occRec);
              if (gConf.fillTrackQaHist) {
                registryMC.fill(HIST("Tracks/NclustersEta"), track.nClusters(), track.eta(), occRec);
              }
            }
            ++nTrkRec;
          } else {
            if constexpr (has_reco_cent<C>) {
              registryMC.fill(HIST("Tracks/Centrality/EtaZvtx"), track.eta(), collision.posZ(), static_cast<int>(McRecTrkType::kTrkFake), cGen, occRec);
            } else {
              registryMC.fill(HIST("Tracks/EtaZvtx"), track.eta(), collision.posZ(), static_cast<float>(McRecTrkType::kTrkFake), occRec);
            }
          }
        }
        nRecPerCol.emplace_back(nTrkRec);
        if (eventCuts.useZDiffCut) {
          if (std::abs(collision.posZ() - mcCollision.posZ()) > eventCuts.maxZvtxDiff) {
            continue;
          }
        }
        if (gConf.fillTrackQaHist) {
          for (auto i = 0U; i < nRecPerCol.size(); ++i) {
            if constexpr (has_reco_cent<C>) {
              registryMC.fill(HIST("Events/Centrality/NtrkZvtxRec"), nRecPerCol[i], collision.posZ(), centRecPerCol[i], occRecPerCol[i]);
            } else {
              registryMC.fill(HIST("Events/NtrkZvtxRec"), nRecPerCol[i], collision.posZ(), occRecPerCol[i]);
            }
          }
          if constexpr (has_reco_cent<C>) {
            registryMC.fill(HIST("Events/Centrality/ZvtxDiff"), collision.posZ() - mcCollision.posZ(), cGen, occRec);
          } else {
            registryMC.fill(HIST("Events/ZvtxDiff"), collision.posZ() - mcCollision.posZ(), occRec);
          }
        }
      }
    }
    if constexpr (has_reco_cent<C>) {
      registryMC.fill(HIST("Events/Centrality/McEvtStatus"), static_cast<float>(McEvtStatus::kMcGenAll), cGen, occRec);
    } else {
      registryMC.fill(HIST("Events/McEvtStatus"), static_cast<float>(McEvtStatus::kMcGenAll), occRec);
    }

    if (gConf.fillTrackQaHist) {
      auto perCollMCsample = mcSample->sliceByCached(aod::mcparticle::mcCollisionId, mcCollision.globalIndex(), cache);
      auto nchrg = countPart(perCollMCsample);
      if (gtOneColl > 1) {
        if constexpr (has_reco_cent<C>) {
          registryMC.fill(HIST("Events/Centrality/NgenZvtxSplit"), nchrg, mcCollision.posZ(), cGen, occRec);
        } else {
          registryMC.fill(HIST("Events/NgenZvtxSplit"), nchrg, mcCollision.posZ(), occRec);
        }
      } else {
        if constexpr (has_reco_cent<C>) {
          registryMC.fill(HIST("Events/Centrality/NgenZvtxNoSplit"), nchrg, mcCollision.posZ(), cGen, occRec);
        } else {
          registryMC.fill(HIST("Events/NgenZvtxNoSplit"), nchrg, mcCollision.posZ(), occRec);
        }
      }
      auto nCharged = countPart(particles);
      if constexpr (has_reco_cent<C>) {
        registryMC.fill(HIST("Events/Centrality/NtrkZvtxGen_t"), nCharged, mcCollision.posZ(), cGen, occRec);
      } else {
        registryMC.fill(HIST("Events/NtrkZvtxGen_t"), nCharged, mcCollision.posZ(), occRec);
      }
      if (gtOneRec) {
        if constexpr (has_reco_cent<C>) {
          registryMC.fill(HIST("Events/Centrality/NtrkZvtxGenRecEvt"), nCharged, mcCollision.posZ(), cGen, occRec);
        } else {
          registryMC.fill(HIST("Events/NtrkZvtxGenRecEvt"), nCharged, mcCollision.posZ(), occRec);
        }
      }
      if (collisions.size() == 0) {
        if constexpr (has_reco_cent<C>) {
          registryMC.fill(HIST("Events/Centrality/NotFoundEventZvtx"), mcCollision.posZ(), cGen, occRec);
        } else {
          registryMC.fill(HIST("Events/NotFoundEventZvtx"), mcCollision.posZ(), occRec);
        }
      }
    }
    fillHistMC<has_reco_cent<C>>(particles, mcCollision.posZ(), cGen, occRec, gtZeroColl, gtOneRec);
  }

  void processMcInclusive(CollsMCExtraMult::iterator const& mccollision,
                          soa::SmallGroups<soa::Join<Colls, aod::McCollisionLabels>> const& collisions,
                          aod::McParticles const& particles,
                          MftTracksLabeled const& tracks,
                          FiltMidrapTracksLabeled const& midtracks)
  {
    processMc<CollsMCExtraMult, Colls>(mccollision, collisions, particles, tracks, midtracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcInclusive, "Count MC particles (inclusive)", false);

  void processMcCentFT0C(CollsMCExtraMult::iterator const& mccollision,
                         soa::SmallGroups<soa::Join<CollsCentFT0C, aod::McCollisionLabels>> const& collisions,
                         aod::McParticles const& particles,
                         MftTracksLabeled const& tracks,
                         FiltMidrapTracksLabeled const& midtracks)
  {
    processMc<CollsMCExtraMult, CollsCentFT0C>(mccollision, collisions, particles, tracks, midtracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcCentFT0C, "Count MC particles in FT0C centrality bins", false);

  void processMcCentNGlobal(CollsMCExtraMult::iterator const& mccollision,
                            soa::SmallGroups<soa::Join<CollsCentNGlobal, aod::McCollisionLabels>> const& collisions,
                            aod::McParticles const& particles,
                            MftTracksLabeled const& tracks,
                            FiltMidrapTracksLabeled const& midtracks)
  {
    processMc<CollsMCExtraMult, CollsCentNGlobal>(mccollision, collisions, particles, tracks, midtracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcCentNGlobal, "Count MC particles in NGlobal centrality bins", false);

  void processMcCentMFT(CollsMCExtraMult::iterator const& mccollision,
                        soa::SmallGroups<soa::Join<CollsCentMFT, aod::McCollisionLabels>> const& collisions,
                        aod::McParticles const& particles,
                        MftTracksLabeled const& tracks,
                        FiltMidrapTracksLabeled const& midtracks)
  {
    processMc<CollsMCExtraMult, CollsCentMFT>(mccollision, collisions, particles, tracks, midtracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcCentMFT, "Count MC particles in MFT centrality bins", false);

  template <typename MC, typename C>
  void processMcBest(typename MC::iterator const& mcCollision,
                     soa::SmallGroups<soa::Join<C, aod::McCollisionLabels>> const& collisions,
                     aod::McParticles const& particles,
                     MftTracksLabeled const& /*tracks*/,
                     MftBestTracksLabeled const& besttracks)
  {
    nRecPerCol.clear();
    centRecPerCol.clear();
    occRecPerCol.clear();
    LOGP(debug, "MC col {} has {} reco cols", mcCollision.globalIndex(), collisions.size());

    float cGen = -1;
    if (eventCuts.useGenMult) {
      cGen = mcCollision.multMCFT0C();
    }
    if constexpr (has_reco_cent<C>) {
      auto cRec = CInvalid;
      for (const auto& collision : collisions) {
        if (!isGoodEvent<false>(collision)) {
          continue;
        }
        if (gConf.rmSplitVertex && collision.globalIndex() != mcCollision.bestCollisionIndex()) {
          continue;
        }
        cRec = getRecoCent(collision);
      }
      if (cGen < 0 && cRec >= 0) {
        cGen = cRec;
      }
    }
    auto occRec = CInvalid;
    for (const auto& collision : collisions) {
      if (!isGoodEvent<false>(collision)) {
        continue;
      }
      if (gConf.rmSplitVertex && collision.globalIndex() != mcCollision.bestCollisionIndex()) {
        continue;
      }
      occRec = getOccupancy(collision, eventCuts.occupancyEstimator);
    }

    buildLookupTable(collisions);

    bool gtZeroColl = false;
    bool gtOneRec = false;
    int gtOneColl = 0;
    for (auto const& collision : collisions) {
      if constexpr (has_reco_cent<C>) {
        registryMC.fill(HIST("Events/Centrality/McEvtStatus"), static_cast<float>(McEvtStatus::kMcRecAll), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
      } else {
        registryMC.fill(HIST("Events/McEvtStatus"), static_cast<float>(McEvtStatus::kMcRecAll), getOccupancy(collision, eventCuts.occupancyEstimator));
      }
      if (!gConf.useEvtSel || isGoodEvent<true>(collision)) {
        gtZeroColl = true;
        ++gtOneColl;
        if constexpr (has_reco_cent<C>) {
          registryMC.fill(HIST("Events/Centrality/McEvtStatus"), static_cast<float>(McEvtStatus::kMcRecSel), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
        } else {
          registryMC.fill(HIST("Events/McEvtStatus"), static_cast<float>(McEvtStatus::kMcRecSel), getOccupancy(collision, eventCuts.occupancyEstimator));
        }
        if (!collision.has_mcCollision()) {
          continue;
        }
        if constexpr (has_reco_cent<C>) {
          registryMC.fill(HIST("Events/Centrality/McEvtStatus"), static_cast<float>(McEvtStatus::kMcRecHasMcColl), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
        } else {
          registryMC.fill(HIST("Events/McEvtStatus"), static_cast<float>(McEvtStatus::kMcRecHasMcColl), getOccupancy(collision, eventCuts.occupancyEstimator));
        }
        if (gConf.rmSplitVertex && collision.globalIndex() != mcCollision.bestCollisionIndex()) {
          continue;
        }
        gtOneRec = true;
        centRecPerCol.emplace_back(getRecoCent(collision));
        occRecPerCol.emplace_back(getOccupancy(collision, eventCuts.occupancyEstimator));

        if constexpr (has_reco_cent<C>) {
          registryMC.fill(HIST("Events/Centrality/McEvtStatus"), static_cast<float>(McEvtStatus::kMcRecNoSplitVtx), cGen, occRec);
          registryMC.fill(HIST("Events/Centrality/hRecZvtxCent"), collision.posZ(), cGen, occRec);
        } else {
          registryMC.fill(HIST("Events/McEvtStatus"), static_cast<float>(McEvtStatus::kMcRecNoSplitVtx), occRec);
        }

        auto nATrk = 0;
        auto perCollisionASample = besttracks.sliceBy(perColBestTrks, collision.globalIndex());
        for (auto const& atrack : perCollisionASample) {
          if constexpr (has_reco_cent<C>) {
            registryMC.fill(HIST("Tracks/Centrality/hMcTrackStatus"), static_cast<int>(McTrackStatus::kBestTrkAll), cGen, occRec);
          } else {
            registryMC.fill(HIST("Tracks/hMcTrackStatus"), static_cast<int>(McTrackStatus::kBestTrkAll), occRec);
          }
          if (!isBestTrackSelected(atrack)) {
            continue;
          }
          if constexpr (has_reco_cent<C>) {
            registryMC.fill(HIST("Tracks/Centrality/hMcTrackStatus"), static_cast<int>(McTrackStatus::kBesTrktSel), cGen, occRec);
          } else {
            registryMC.fill(HIST("Tracks/hMcTrackStatus"), static_cast<int>(McTrackStatus::kBesTrktSel), occRec);
          }
          const float bestDcaZ = getDCAz(atrack);
          auto itrack = atrack.template mfttrack_as<MftBestTracksLabeled>();
          if (!isTrackSelected(itrack)) {
            continue;
          }
          float phi = itrack.phi();
          o2::math_utils::bringTo02Pi(phi);
          if constexpr (has_reco_cent<C>) {
            registryMC.fill(HIST("Tracks/Centrality/hMcTrackStatus"), static_cast<int>(McTrackStatus::kTrkAsBestSel), cGen, occRec);
          } else {
            registryMC.fill(HIST("Tracks/hMcTrackStatus"), static_cast<int>(McTrackStatus::kTrkAsBestSel), occRec);
          }
          if (!itrack.has_collision()) {
            continue;
          }
          if constexpr (has_reco_cent<C>) {
            registryMC.fill(HIST("Tracks/Centrality/hMcTrackStatus"), static_cast<int>(McTrackStatus::kTrkHasColl), cGen, occRec);
          } else {
            registryMC.fill(HIST("Tracks/hMcTrackStatus"), static_cast<int>(McTrackStatus::kTrkHasColl), occRec);
          }
          if (gConf.rmReassigned) {
            if (itrack.collisionId() != atrack.bestCollisionId()) {
              continue;
            }
          }
          if constexpr (has_reco_cent<C>) {
            registryMC.fill(HIST("Tracks/Centrality/hMcTrackStatus"), static_cast<int>(McTrackStatus::kTrkReassignedRemoved), cGen, occRec);
            registryMC.fill(HIST("Tracks/Centrality/EtaZvtx"), itrack.eta(), collision.posZ(), atrack.bestDCAXY(), bestDcaZ, static_cast<int>(McRecTrkType::kTrkPreSel), cGen, occRec);
          } else {
            registryMC.fill(HIST("Tracks/hMcTrackStatus"), static_cast<int>(McTrackStatus::kTrkReassignedRemoved), occRec);
            registryMC.fill(HIST("Tracks/EtaZvtx"), itrack.eta(), collision.posZ(), atrack.bestDCAXY(), bestDcaZ, static_cast<int>(McRecTrkType::kTrkPreSel), occRec);
          }
          if (itrack.collisionId() >= 0 && itrack.has_mcParticle() && (!trackCuts.removeFakeByMcMask || (itrack.mcMask() == trackCuts.selMcMask))) {
            if constexpr (has_reco_cent<C>) {
              registryMC.fill(HIST("Tracks/Centrality/EtaZvtx"), itrack.eta(), collision.posZ(), atrack.bestDCAXY(), bestDcaZ, static_cast<int>(McRecTrkType::kTrkSel), cGen, occRec);
            } else {
              registryMC.fill(HIST("Tracks/EtaZvtx"), itrack.eta(), collision.posZ(), atrack.bestDCAXY(), bestDcaZ, static_cast<int>(McRecTrkType::kTrkSel), occRec);
            }
            const auto& particle = itrack.template mcParticle_as<aod::McParticles>();
            if (eventCuts.useZDiffCut) {
              if (std::abs(collision.posZ() - atrack.mcParticle().mcCollision().posZ()) > eventCuts.maxZvtxDiff) {
                continue;
              }
            }
            if (eventCuts.checkCollisionId) {
              if (!mapMcCollIdPerRecColl.contains(atrack.bestCollisionId())) {
                continue;
              }
              if (mapMcCollIdPerRecColl.find(atrack.bestCollisionId())->second != particle.mcCollisionId()) {
                continue;
              }
            }
            bool isPhysicalPrimary = particle.isPhysicalPrimary();
            bool isSecondary = (particle.has_mothers() && particle.getProcess() == TMCProcess::kPDecay);
            if (!isPhysicalPrimary && !isSecondary) {
              continue;
            }
            int particleOrigin = -1;
            auto particleMother = particle.template mothers_as<aod::McParticles>().front();
            if (particle.isPhysicalPrimary()) {
              particleOrigin = static_cast<int>(McRecTrkType::kPrimary);
            } else if (particleMother.isPhysicalPrimary() && particle.getProcess() == TMCProcess::kPDecay) {
              particleOrigin = static_cast<int>(McRecTrkType::kSecondary);
              if (particleMother.pdgCode() == PDG_t::kK0Short || std::abs(particleMother.pdgCode()) == PDG_t::kLambda0) {
                particleOrigin = static_cast<int>(McRecTrkType::kStrangeDecay);
              }
            }
            if constexpr (has_reco_cent<C>) {
              registryMC.fill(HIST("Tracks/Centrality/EtaZvtx"), itrack.eta(), collision.posZ(), atrack.bestDCAXY(), bestDcaZ, static_cast<float>(particleOrigin), cGen, occRec);
              registryMC.fill(HIST("Tracks/Centrality/PhiEta"), phi, itrack.eta(), cGen, occRec);
              if (gConf.fillTrackQaHist) {
                registryMC.fill(HIST("Tracks/Centrality/NclustersEta"), itrack.nClusters(), itrack.eta(), cGen, occRec);
                registryMC.fill(HIST("Tracks/Centrality/TrackAmbDegree"), atrack.ambDegree(), cGen, occRec);
              }
            } else {
              registryMC.fill(HIST("Tracks/EtaZvtx"), itrack.eta(), collision.posZ(), atrack.bestDCAXY(), bestDcaZ, static_cast<float>(particleOrigin), occRec);
              registryMC.fill(HIST("Tracks/PhiEta"), phi, itrack.eta(), occRec);
              if (gConf.fillTrackQaHist) {
                registryMC.fill(HIST("Tracks/NclustersEta"), itrack.nClusters(), itrack.eta(), occRec);
                registryMC.fill(HIST("Tracks/TrackAmbDegree"), atrack.ambDegree(), occRec);
              }
            }
            ++nATrk;
          } else {
            if constexpr (has_reco_cent<C>) {
              registryMC.fill(HIST("Tracks/Centrality/hMcTrackStatus"), static_cast<int>(McTrackStatus::kTrkFake), cGen, occRec);
              registryMC.fill(HIST("Tracks/Centrality/EtaZvtx"), itrack.eta(), collision.posZ(), atrack.bestDCAXY(), bestDcaZ, static_cast<int>(McRecTrkType::kTrkFake), cGen, occRec);
            } else {
              registryMC.fill(HIST("Tracks/hMcTrackStatus"), static_cast<int>(McTrackStatus::kTrkFake), occRec);
              registryMC.fill(HIST("Tracks/EtaZvtx"), itrack.eta(), collision.posZ(), atrack.bestDCAXY(), bestDcaZ, static_cast<float>(McRecTrkType::kTrkFake), occRec);
            }
          }
        }
        nRecPerCol.emplace_back(nATrk);
        if (eventCuts.useZDiffCut) {
          if (std::abs(collision.posZ() - mcCollision.posZ()) > eventCuts.maxZvtxDiff) {
            continue;
          }
        }
        if (gConf.fillTrackQaHist) {
          for (auto i = 0U; i < nRecPerCol.size(); ++i) {
            if constexpr (has_reco_cent<C>) {
              registryMC.fill(HIST("Events/Centrality/NtrkZvtxRec"), nRecPerCol[i], collision.posZ(), centRecPerCol[i], occRecPerCol[i]);
            } else {
              registryMC.fill(HIST("Events/NtrkZvtxRec"), nRecPerCol[i], collision.posZ(), occRecPerCol[i]);
            }
          }
          if constexpr (has_reco_cent<C>) {
            registryMC.fill(HIST("Events/Centrality/ZvtxDiff"), collision.posZ() - mcCollision.posZ(), cGen, occRec);
          } else {
            registryMC.fill(HIST("Events/ZvtxDiff"), collision.posZ() - mcCollision.posZ(), occRec);
          }
        }
      }
    }
    if constexpr (has_reco_cent<C>) {
      registryMC.fill(HIST("Events/Centrality/McEvtStatus"), static_cast<float>(McEvtStatus::kMcGenAll), cGen, occRec);
    } else {
      registryMC.fill(HIST("Events/McEvtStatus"), static_cast<float>(McEvtStatus::kMcGenAll), occRec);
    }

    if (gConf.fillTrackQaHist) {
      auto perCollMCsample = mcSample->sliceByCached(aod::mcparticle::mcCollisionId, mcCollision.globalIndex(), cache);
      auto nchrg = countPart(perCollMCsample);
      if (gtOneColl > 1) {
        if constexpr (has_reco_cent<C>) {
          registryMC.fill(HIST("Events/Centrality/NgenZvtxSplit"), nchrg, mcCollision.posZ(), cGen, occRec);
        } else {
          registryMC.fill(HIST("Events/NgenZvtxSplit"), nchrg, mcCollision.posZ(), occRec);
        }
      } else {
        if constexpr (has_reco_cent<C>) {
          registryMC.fill(HIST("Events/Centrality/NgenZvtxNoSplit"), nchrg, mcCollision.posZ(), cGen, occRec);
        } else {
          registryMC.fill(HIST("Events/NgenZvtxNoSplit"), nchrg, mcCollision.posZ(), occRec);
        }
      }
      auto nCharged = countPart(particles);
      if constexpr (has_reco_cent<C>) {
        registryMC.fill(HIST("Events/Centrality/NtrkZvtxGen_t"), nCharged, mcCollision.posZ(), cGen, occRec);
      } else {
        registryMC.fill(HIST("Events/NtrkZvtxGen_t"), nCharged, mcCollision.posZ(), occRec);
      }
      if (gtOneRec) {
        if constexpr (has_reco_cent<C>) {
          registryMC.fill(HIST("Events/Centrality/NtrkZvtxGenRecEvt"), nCharged, mcCollision.posZ(), cGen, occRec);
        } else {
          registryMC.fill(HIST("Events/NtrkZvtxGenRecEvt"), nCharged, mcCollision.posZ(), occRec);
        }
      }
      if (collisions.size() == 0) {
        if constexpr (has_reco_cent<C>) {
          registryMC.fill(HIST("Events/Centrality/NotFoundEventZvtx"), mcCollision.posZ(), cGen, occRec);
        } else {
          registryMC.fill(HIST("Events/NotFoundEventZvtx"), mcCollision.posZ(), occRec);
        }
      }
    }
    fillHistMC<has_reco_cent<C>>(particles, mcCollision.posZ(), cGen, occRec, gtZeroColl, gtOneRec);
  }

  void processMcBestInclusive(CollsMCExtraMult::iterator const& mccollision,
                              soa::SmallGroups<soa::Join<Colls, aod::McCollisionLabels>> const& collisions,
                              aod::McParticles const& particles,
                              MftTracksLabeled const& tracks,
                              MftBestTracksLabeled const& besttracks)
  {
    processMcBest<CollsMCExtraMult, Colls>(mccollision, collisions, particles, tracks, besttracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcBestInclusive, "Count MC particles using aod::BestCollisionsFwd3d (inclusive)", false);

  void processMcBestCentFT0C(CollsMCExtraMult::iterator const& mccollision,
                             soa::SmallGroups<soa::Join<CollsCentFT0C, aod::McCollisionLabels>> const& collisions,
                             aod::McParticles const& particles,
                             MftTracksLabeled const& tracks,
                             MftBestTracksLabeled const& besttracks)
  {
    processMcBest<CollsMCExtraMult, CollsCentFT0C>(mccollision, collisions, particles, tracks, besttracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcBestCentFT0C, "Count MC particles in FT0C centrality bins using aod::BestCollisionsFwd3d", false);

  void processMcBestCentNGlobal(CollsMCExtraMult::iterator const& mccollision,
                                soa::SmallGroups<soa::Join<CollsCentNGlobal, aod::McCollisionLabels>> const& collisions,
                                aod::McParticles const& particles,
                                MftTracksLabeled const& tracks,
                                MftBestTracksLabeled const& besttracks)
  {
    processMcBest<CollsMCExtraMult, CollsCentNGlobal>(mccollision, collisions, particles, tracks, besttracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcBestCentNGlobal, "Count MC particles in NGlobal centrality bins using aod::BestCollisionsFwd3d", false);

  void processMcBestCentMFT(CollsMCExtraMult::iterator const& mccollision,
                            soa::SmallGroups<soa::Join<CollsCentMFT, aod::McCollisionLabels>> const& collisions,
                            aod::McParticles const& particles,
                            MftTracksLabeled const& tracks,
                            MftBestTracksLabeled const& besttracks)
  {
    processMcBest<CollsMCExtraMult, CollsCentMFT>(mccollision, collisions, particles, tracks, besttracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcBestCentMFT, "Count MC particles in MFT centrality bins using aod::BestCollisionsFwd3d", false);

  /// @brief process function to calculate tracking efficiency
  template <typename MC, typename C>
  void processMcEfficiency(typename MC::iterator const& mcCollision,
                           soa::SmallGroups<soa::Join<C, aod::McCollisionLabels>> const& collisions,
                           aod::McParticles const& particles,
                           MftTracksLabeled const& tracks)
  {
    LOGP(debug, "MC col {} has {} reco cols", mcCollision.globalIndex(), collisions.size());
    auto cRec = CInvalid;
    auto occRec = CInvalid;
    bool gtOneRec = false;
    for (const auto& collision : collisions) {
      if (!isGoodEvent<false>(collision)) {
        continue;
      }
      if (gConf.rmSplitVertex && collision.globalIndex() != mcCollision.bestCollisionIndex()) {
        continue;
      }
      gtOneRec = true;
      cRec = getRecoCent(collision);
      occRec = getOccupancy(collision, eventCuts.occupancyEstimator);
    }
    if constexpr (has_reco_cent<C>) {
      registryMC.fill(HIST("Events/Centrality/hVtxZGen"), mcCollision.posZ(), static_cast<float>(McGenTrkType::kGenAll), cRec, occRec);
      if (gtOneRec) {
        registryMC.fill(HIST("Events/Centrality/hVtxZGen"), mcCollision.posZ(), static_cast<float>(McGenTrkType::kGenRecEvt), cRec, occRec);
      }
    } else {
      registryMC.fill(HIST("Events/hVtxZGen"), mcCollision.posZ(), static_cast<float>(McGenTrkType::kGenAll), occRec);
      if (gtOneRec) {
        registryMC.fill(HIST("Events/hVtxZGen"), mcCollision.posZ(), static_cast<float>(McGenTrkType::kGenRecEvt), occRec);
      }
    }
    for (const auto& particle : particles) {
      if (!isChrgParticle(particle.pdgCode())) {
        continue;
      }
      if (gConf.useParticleSel && !isParticleSelected(particle)) {
        continue;
      }
      if constexpr (has_reco_cent<C>) {
        if (particle.eta() > trackCuts.minEta && particle.eta() < trackCuts.maxEta) {
          registryMC.fill(HIST("Tracks/Centrality/hEffGen"), particle.eta(), mcCollision.posZ(), static_cast<float>(McGenTrkType::kGenAll), cRec, occRec);
          if (gtOneRec) {
            registryMC.fill(HIST("Tracks/Centrality/hEffGen"), particle.eta(), mcCollision.posZ(), static_cast<float>(McGenTrkType::kGenRecEvt), cRec, occRec);
          }
        }
      } else {
        if (particle.eta() > trackCuts.minEta && particle.eta() < trackCuts.maxEta) {
          registryMC.fill(HIST("Tracks/hEffGen"), particle.eta(), mcCollision.posZ(), static_cast<float>(McGenTrkType::kGenAll), occRec);
          if (gtOneRec) {
            registryMC.fill(HIST("Tracks/hEffGen"), particle.eta(), mcCollision.posZ(), static_cast<float>(McGenTrkType::kGenRecEvt), occRec);
          }
        }
      }
    }
    for (const auto& collision : collisions) {
      if constexpr (has_reco_cent<C>) {
        registryMC.fill(HIST("Events/Centrality/hMcEffStatus"), static_cast<int>(McEffStatus::kMcEffAll), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
      } else {
        registryMC.fill(HIST("Events/hMcEffStatus"), static_cast<int>(McEffStatus::kMcEffAll), getRecoCent(collision));
      }
      if (gConf.useEvtSel && !isGoodEvent<false>(collision)) {
        continue;
      }
      if constexpr (has_reco_cent<C>) {
        registryMC.fill(HIST("Events/Centrality/hMcEffStatus"), static_cast<int>(McEffStatus::kMcEffSel), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
      } else {
        registryMC.fill(HIST("Events/hMcEffStatus"), static_cast<int>(McEffStatus::kMcEffSel), getRecoCent(collision));
      }
      if (!collision.has_mcCollision()) {
        continue;
      }
      if constexpr (has_reco_cent<C>) {
        registryMC.fill(HIST("Events/Centrality/hMcEffStatus"), static_cast<int>(McEffStatus::kMcEffHasMcColl), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
      } else {
        registryMC.fill(HIST("Events/hMcEffStatus"), static_cast<int>(McEffStatus::kMcEffHasMcColl), getRecoCent(collision));
      }
      if (gConf.rmSplitVertex && collision.globalIndex() != mcCollision.bestCollisionIndex()) {
        continue;
      }
      if constexpr (has_reco_cent<C>) {
        registryMC.fill(HIST("Events/Centrality/hMcEffStatus"), static_cast<int>(McEffStatus::kMcEffNoSplitVtx), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
      } else {
        registryMC.fill(HIST("Events/hMcEffStatus"), static_cast<int>(McEffStatus::kMcEffNoSplitVtx), getRecoCent(collision));
      }
      if constexpr (has_reco_cent<C>) {
        registryMC.fill(HIST("Events/Centrality/hVtxZRec"), collision.posZ(), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
      } else {
        registryMC.fill(HIST("Events/hVtxZRec"), collision.posZ(), getRecoCent(collision));
      }
      auto perColTrks = tracks.sliceBy(perColMcFiltTrk, collision.globalIndex());
      for (auto const& track : perColTrks) {
        if (!isTrackSelected<false>(track)) {
          continue;
        }
        if constexpr (has_reco_cent<C>) {
          registryMC.fill(HIST("Tracks/Centrality/hEffRec"), track.eta(), collision.posZ(), static_cast<float>(McRecTrkType::kTrkPreSel), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
        } else {
          registryMC.fill(HIST("Tracks/hEffRec"), track.eta(), collision.posZ(), static_cast<float>(McRecTrkType::kTrkPreSel), getOccupancy(collision, eventCuts.occupancyEstimator));
        }
        if (track.has_mcParticle() && (!trackCuts.removeFakeByMcMask || (track.mcMask() == trackCuts.selMcMask))) {
          if constexpr (has_reco_cent<C>) {
            registryMC.fill(HIST("Tracks/Centrality/hEffRec"), track.eta(), collision.posZ(), static_cast<float>(McRecTrkType::kTrkSel), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
          } else {
            registryMC.fill(HIST("Tracks/hEffRec"), track.eta(), collision.posZ(), static_cast<float>(McRecTrkType::kTrkSel), getOccupancy(collision, eventCuts.occupancyEstimator));
          }
          const auto& particle = track.template mcParticle_as<aod::McParticles>();
          if (collision.mcCollisionId() != particle.mcCollisionId()) {
            continue;
          }
          bool isPhysicalPrimary = particle.isPhysicalPrimary();
          bool isSecondary = (particle.has_mothers() && particle.getProcess() == TMCProcess::kPDecay);
          if (!isPhysicalPrimary && !isSecondary) {
            continue;
          }
          int particleOrigin = -1;
          auto particleMother = particle.template mothers_as<aod::McParticles>().front();
          if (particle.isPhysicalPrimary()) {
            particleOrigin = static_cast<int>(McRecTrkType::kPrimary);
          } else if (particleMother.isPhysicalPrimary() && particle.getProcess() == TMCProcess::kPDecay) {
            particleOrigin = static_cast<int>(McRecTrkType::kSecondary);
            if (particleMother.pdgCode() == PDG_t::kK0Short || std::abs(particleMother.pdgCode()) == PDG_t::kLambda0) {
              particleOrigin = static_cast<int>(McRecTrkType::kStrangeDecay);
            }
          }
          if constexpr (has_reco_cent<C>) {
            registryMC.fill(HIST("Tracks/Centrality/hEffRec"), particle.eta(), collision.posZ(), static_cast<float>(particleOrigin), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
            registryMC.fill(HIST("Tracks/Centrality/hEffRecClosure"), particle.eta(), collision.posZ(), static_cast<float>(particleOrigin), cRec, getOccupancy(collision, eventCuts.occupancyEstimator));
          } else {
            registryMC.fill(HIST("Tracks/hEffRec"), particle.eta(), collision.posZ(), static_cast<float>(particleOrigin), getOccupancy(collision, eventCuts.occupancyEstimator));
            registryMC.fill(HIST("Tracks/hEtaRes"), particle.eta(), (track.eta() - particle.eta()) / particle.eta(), getOccupancy(collision, eventCuts.occupancyEstimator));
          }
        } else {
          if constexpr (has_reco_cent<C>) {
            registryMC.fill(HIST("Tracks/Centrality/hEffRec"), track.eta(), collision.posZ(), static_cast<float>(McRecTrkType::kTrkFake), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
          } else {
            registryMC.fill(HIST("Tracks/hEffRec"), track.eta(), collision.posZ(), static_cast<float>(McRecTrkType::kTrkFake), getOccupancy(collision, eventCuts.occupancyEstimator));
          }
        }
      }
    }
  }

  void processMcEfficiencyInclusive(CollsMCExtraMult::iterator const& mccollision,
                                    soa::SmallGroups<soa::Join<Colls, aod::McCollisionLabels>> const& collisions,
                                    aod::McParticles const& particles,
                                    MftTracksLabeled const& tracks)
  {
    processMcEfficiency<CollsMCExtraMult, Colls>(mccollision, collisions, particles, tracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcEfficiencyInclusive, "Process efficiencies (inclusive)", false);

  void processMcEfficiencyCentFT0C(CollsMCExtraMult::iterator const& mccollision,
                                   soa::SmallGroups<soa::Join<CollsCentFT0C, aod::McCollisionLabels>> const& collisions,
                                   aod::McParticles const& particles,
                                   MftTracksLabeled const& tracks)
  {
    processMcEfficiency<CollsMCExtraMult, CollsCentFT0C>(mccollision, collisions, particles, tracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcEfficiencyCentFT0C, "Process efficiencies in FT0C centrality bins", false);

  void processMcEfficiencyCentNGlobal(CollsMCExtraMult::iterator const& mccollision,
                                      soa::SmallGroups<soa::Join<CollsCentNGlobal, aod::McCollisionLabels>> const& collisions,
                                      aod::McParticles const& particles,
                                      MftTracksLabeled const& tracks)
  {
    processMcEfficiency<CollsMCExtraMult, CollsCentNGlobal>(mccollision, collisions, particles, tracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcEfficiencyCentNGlobal, "Process efficiencies in NGlobal centrality bins", false);

  void processMcEfficiencyCentMFT(CollsMCExtraMult::iterator const& mccollision,
                                  soa::SmallGroups<soa::Join<CollsCentMFT, aod::McCollisionLabels>> const& collisions,
                                  aod::McParticles const& particles,
                                  MftTracksLabeled const& tracks)
  {
    processMcEfficiency<CollsMCExtraMult, CollsCentMFT>(mccollision, collisions, particles, tracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcEfficiencyCentMFT, "Process efficiencies in MFT centrality bins", false);

  /// @brief process function to calculate tracking efficiency based on BestCollisionsFwd3d in FT0C bins
  template <typename MC, typename C>
  void processMcEfficiencyBest(typename MC::iterator const& mcCollision,
                               soa::SmallGroups<soa::Join<C, aod::McCollisionLabels>> const& collisions,
                               aod::McParticles const& particles,
                               MftBestTracksLabeled const& besttracks)
  {
    LOGP(debug, "MC col {} has {} reco cols", mcCollision.globalIndex(), collisions.size());

    buildLookupTable(collisions);

    auto cRec = CInvalid;
    auto occRec = CInvalid;
    bool gtOneRec = false;
    for (const auto& collision : collisions) {
      if (!isGoodEvent<false>(collision)) {
        continue;
      }
      if (gConf.rmSplitVertex && collision.globalIndex() != mcCollision.bestCollisionIndex()) {
        continue;
      }
      gtOneRec = true;
      cRec = getRecoCent(collision);
      occRec = getOccupancy(collision, eventCuts.occupancyEstimator);
    }
    if constexpr (has_reco_cent<C>) {
      registryMC.fill(HIST("Events/Centrality/hVtxZGen"), mcCollision.posZ(), static_cast<float>(McGenTrkType::kGenAll), cRec, occRec);
      if (gtOneRec) {
        registryMC.fill(HIST("Events/Centrality/hVtxZGen"), mcCollision.posZ(), static_cast<float>(McGenTrkType::kGenRecEvt), cRec, occRec);
      }
    } else {
      registryMC.fill(HIST("Events/hVtxZGen"), mcCollision.posZ(), static_cast<float>(McGenTrkType::kGenAll), occRec);
      if (gtOneRec) {
        registryMC.fill(HIST("Events/hVtxZGen"), mcCollision.posZ(), static_cast<float>(McGenTrkType::kGenRecEvt), occRec);
      }
    }
    for (const auto& particle : particles) {
      if (!isChrgParticle(particle.pdgCode())) {
        continue;
      }
      if (gConf.useParticleSel && !isParticleSelected(particle)) {
        continue;
      }
      if constexpr (has_reco_cent<C>) {
        if (particle.eta() > trackCuts.minEta && particle.eta() < trackCuts.maxEta) {
          registryMC.fill(HIST("Tracks/Centrality/hEffGen"), particle.eta(), mcCollision.posZ(), static_cast<float>(McGenTrkType::kGenAll), cRec, occRec);
          if (gtOneRec) {
            registryMC.fill(HIST("Tracks/Centrality/hEffGen"), particle.eta(), mcCollision.posZ(), static_cast<float>(McGenTrkType::kGenRecEvt), cRec, occRec);
          }
        }
      } else {
        if (particle.eta() > trackCuts.minEta && particle.eta() < trackCuts.maxEta) {
          registryMC.fill(HIST("Tracks/hEffGen"), particle.eta(), mcCollision.posZ(), static_cast<float>(McGenTrkType::kGenAll), occRec);
          if (gtOneRec) {
            registryMC.fill(HIST("Tracks/hEffGen"), particle.eta(), mcCollision.posZ(), static_cast<float>(McGenTrkType::kGenRecEvt), occRec);
          }
        }
      }
    }
    for (const auto& collision : collisions) {
      if constexpr (has_reco_cent<C>) {
        registryMC.fill(HIST("Events/Centrality/hMcEffStatus"), static_cast<int>(McEffStatus::kMcEffAll), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
      } else {
        registryMC.fill(HIST("Events/hMcEffStatus"), static_cast<int>(McEffStatus::kMcEffAll), getOccupancy(collision, eventCuts.occupancyEstimator));
      }
      if (gConf.useEvtSel && !isGoodEvent<false>(collision)) {
        continue;
      }
      if constexpr (has_reco_cent<C>) {
        registryMC.fill(HIST("Events/Centrality/hMcEffStatus"), static_cast<int>(McEffStatus::kMcEffSel), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
      } else {
        registryMC.fill(HIST("Events/hMcEffStatus"), static_cast<int>(McEffStatus::kMcEffSel), getOccupancy(collision, eventCuts.occupancyEstimator));
      }
      if (!collision.has_mcCollision()) {
        continue;
      }
      if constexpr (has_reco_cent<C>) {
        registryMC.fill(HIST("Events/Centrality/hMcEffStatus"), static_cast<int>(McEffStatus::kMcEffHasMcColl), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
      } else {
        registryMC.fill(HIST("Events/hMcEffStatus"), static_cast<int>(McEffStatus::kMcEffHasMcColl), getOccupancy(collision, eventCuts.occupancyEstimator));
      }
      if (gConf.rmSplitVertex && collision.globalIndex() != mcCollision.bestCollisionIndex()) {
        continue;
      }
      if constexpr (has_reco_cent<C>) {
        registryMC.fill(HIST("Events/Centrality/hMcEffStatus"), static_cast<int>(McEffStatus::kMcEffNoSplitVtx), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
      } else {
        registryMC.fill(HIST("Events/hMcEffStatus"), static_cast<int>(McEffStatus::kMcEffNoSplitVtx), getOccupancy(collision, eventCuts.occupancyEstimator));
      }
      if constexpr (has_reco_cent<C>) {
        registryMC.fill(HIST("Events/Centrality/hVtxZRec"), collision.posZ(), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
      } else {
        registryMC.fill(HIST("Events/hVtxZRec"), collision.posZ(), getOccupancy(collision, eventCuts.occupancyEstimator));
      }
      auto perCollisionASample = besttracks.sliceBy(perColBestTrks, collision.globalIndex());
      for (auto const& atrack : perCollisionASample) {
        if (!isBestTrackSelected<false>(atrack)) {
          continue;
        }
        const float bestDcaZ = getDCAz(atrack);
        auto itrack = atrack.template mfttrack_as<MftBestTracksLabeled>();
        if (!isTrackSelected<false>(itrack)) {
          continue;
        }
        if (!itrack.has_collision()) {
          continue;
        }
        if (gConf.rmReassigned) {
          if (itrack.collisionId() != atrack.bestCollisionId()) {
            continue;
          }
        }
        if constexpr (has_reco_cent<C>) {
          registryMC.fill(HIST("Tracks/Centrality/hEffRec"), itrack.eta(), collision.posZ(), atrack.bestDCAXY(), bestDcaZ, static_cast<float>(McRecTrkType::kTrkPreSel), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
        } else {
          registryMC.fill(HIST("Tracks/hEffRec"), itrack.eta(), collision.posZ(), atrack.bestDCAXY(), bestDcaZ, static_cast<float>(McRecTrkType::kTrkPreSel), getOccupancy(collision, eventCuts.occupancyEstimator));
        }
        if (itrack.collisionId() >= 0 && itrack.has_mcParticle() && (!trackCuts.removeFakeByMcMask || (itrack.mcMask() == trackCuts.selMcMask))) {
          if constexpr (has_reco_cent<C>) {
            registryMC.fill(HIST("Tracks/Centrality/hEffRec"), itrack.eta(), collision.posZ(), atrack.bestDCAXY(), bestDcaZ, static_cast<float>(McRecTrkType::kTrkSel), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
          } else {
            registryMC.fill(HIST("Tracks/hEffRec"), itrack.eta(), collision.posZ(), atrack.bestDCAXY(), bestDcaZ, static_cast<float>(McRecTrkType::kTrkSel), getOccupancy(collision, eventCuts.occupancyEstimator));
          }
          const auto& particle = itrack.template mcParticle_as<aod::McParticles>();
          if (eventCuts.useZDiffCut) {
            if (std::abs(collision.posZ() - atrack.mcParticle().mcCollision().posZ()) > eventCuts.maxZvtxDiff) {
              continue;
            }
          }
          if (eventCuts.checkCollisionId) {
            if (!mapMcCollIdPerRecColl.contains(atrack.bestCollisionId())) {
              continue;
            }
            if (mapMcCollIdPerRecColl.find(atrack.bestCollisionId())->second != particle.mcCollisionId()) {
              continue;
            }
          }
          bool isPhysicalPrimary = particle.isPhysicalPrimary();
          bool isSecondary = (particle.has_mothers() && particle.getProcess() == TMCProcess::kPDecay);
          if (!isPhysicalPrimary && !isSecondary) {
            continue;
          }
          int particleOrigin = -1;
          auto particleMother = particle.template mothers_as<aod::McParticles>().front();
          if (particle.isPhysicalPrimary()) {
            particleOrigin = static_cast<int>(McRecTrkType::kPrimary);
          } else if (particleMother.isPhysicalPrimary() && particle.getProcess() == TMCProcess::kPDecay) {
            particleOrigin = static_cast<int>(McRecTrkType::kSecondary);
            if (particleMother.pdgCode() == PDG_t::kK0Short || std::abs(particleMother.pdgCode()) == PDG_t::kLambda0) {
              particleOrigin = static_cast<int>(McRecTrkType::kStrangeDecay);
            }
          }
          if constexpr (has_reco_cent<C>) {
            registryMC.fill(HIST("Tracks/Centrality/hEffRec"), particle.eta(), collision.posZ(), atrack.bestDCAXY(), bestDcaZ, static_cast<float>(particleOrigin), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
            registryMC.fill(HIST("Tracks/Centrality/hEffRecClosure"), particle.eta(), collision.posZ(), static_cast<float>(particleOrigin), cRec, getOccupancy(collision, eventCuts.occupancyEstimator));
          } else {
            registryMC.fill(HIST("Tracks/hEffRec"), particle.eta(), collision.posZ(), atrack.bestDCAXY(), bestDcaZ, static_cast<float>(particleOrigin), getOccupancy(collision, eventCuts.occupancyEstimator));
            registryMC.fill(HIST("Tracks/hEtaRes"), particle.eta(), (itrack.eta() - particle.eta()) / particle.eta(), getOccupancy(collision, eventCuts.occupancyEstimator));
          }
        } else {
          if constexpr (has_reco_cent<C>) {
            registryMC.fill(HIST("Tracks/Centrality/hEffRec"), itrack.eta(), collision.posZ(), atrack.bestDCAXY(), bestDcaZ, static_cast<float>(McRecTrkType::kTrkFake), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
          } else {
            registryMC.fill(HIST("Tracks/hEffRec"), itrack.eta(), collision.posZ(), atrack.bestDCAXY(), bestDcaZ, static_cast<float>(McRecTrkType::kTrkFake), getOccupancy(collision, eventCuts.occupancyEstimator));
          }
        }
      }
    }
  }

  void processMcEfficiencyBestInclusive(CollsMCExtraMult::iterator const& mccollision,
                                        soa::SmallGroups<soa::Join<Colls, aod::McCollisionLabels>> const& collisions,
                                        aod::McParticles const& particles,
                                        MftBestTracksLabeled const& besttracks)
  {
    processMcEfficiencyBest<CollsMCExtraMult, Colls>(mccollision, collisions, particles, besttracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcEfficiencyBestInclusive, "Process tracking efficiency (inclusive, based on BestCollisionsFwd3d)", false);

  void processMcEfficiencyBestCentFT0C(CollsMCExtraMult::iterator const& mccollision,
                                       soa::SmallGroups<soa::Join<CollsCentFT0C, aod::McCollisionLabels>> const& collisions,
                                       aod::McParticles const& particles,
                                       MftBestTracksLabeled const& besttracks)
  {
    processMcEfficiencyBest<CollsMCExtraMult, CollsCentFT0C>(mccollision, collisions, particles, besttracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcEfficiencyBestCentFT0C, "Process tracking efficiency (in FT0 centrality bins, based on BestCollisionsFwd3d)", false);

  void processMcEfficiencyBestCentNGlobal(CollsMCExtraMult::iterator const& mccollision,
                                          soa::SmallGroups<soa::Join<CollsCentNGlobal, aod::McCollisionLabels>> const& collisions,
                                          aod::McParticles const& particles,
                                          MftBestTracksLabeled const& besttracks)
  {
    processMcEfficiencyBest<CollsMCExtraMult, CollsCentNGlobal>(mccollision, collisions, particles, besttracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcEfficiencyBestCentNGlobal, "Process tracking efficiency (in NGlobal centrality bins, based on BestCollisionsFwd3d)", false);

  void processMcEfficiencyBestCentMFT(CollsMCExtraMult::iterator const& mccollision,
                                      soa::SmallGroups<soa::Join<CollsCentMFT, aod::McCollisionLabels>> const& collisions,
                                      aod::McParticles const& particles,
                                      MftBestTracksLabeled const& besttracks)
  {
    processMcEfficiencyBest<CollsMCExtraMult, CollsCentMFT>(mccollision, collisions, particles, besttracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcEfficiencyBestCentMFT, "Process tracking efficiency (in MFT centrality bins, based on BestCollisionsFwd3d)", false);

  /// @brief process template function to calculate tracking efficiency (indexed as particle-to-MFT-tracks)
  template <typename MC, typename C>
  void processEfficiencyIdx(typename MC::iterator const& mcCollision,
                            soa::SmallGroups<soa::Join<C, aod::McCollisionLabels>> const& collisions,
                            ParticlesIdx const& particles,
                            MftTracksLabeled const& /*tracks*/)
  {
    LOGP(debug, "MC col {} has {} reco cols", mcCollision.globalIndex(), collisions.size());
    auto cRec = CInvalid;
    auto occRec = CInvalid;
    for (const auto& collision : collisions) {
      if (!isGoodEvent<false>(collision)) {
        continue;
      }
      if (gConf.rmSplitVertex && collision.globalIndex() != mcCollision.bestCollisionIndex()) {
        continue;
      }
      cRec = getRecoCent(collision);
      occRec = getOccupancy(collision, eventCuts.occupancyEstimator);
    }
    for (const auto& collision : collisions) {
      if (gConf.useEvtSel && !isGoodEvent<true>(collision)) {
        continue;
      }
      if (gConf.rmSplitVertex && collision.globalIndex() != mcCollision.bestCollisionIndex()) {
        continue;
      }
      auto partsPerCol = particles.sliceByCached(aod::mcparticle::mcCollisionId, mcCollision.globalIndex(), cache);
      for (auto const& particle : partsPerCol) {
        if (!isChrgParticle(particle.pdgCode())) {
          continue;
        }
        if (gConf.useParticleSel && !isParticleSelected(particle)) {
          continue;
        }
        if (collision.mcCollisionId() != particle.mcCollisionId()) {
          continue;
        }
        // MC gen
        if constexpr (has_reco_cent<C>) {
          if (particle.eta() > trackCuts.minEta && particle.eta() < trackCuts.maxEta) {
            if (!eventCuts.useZVtxCutMC || std::abs(mcCollision.posZ()) < eventCuts.maxZvtx) {
              registryMC.fill(HIST("Tracks/Centrality/hEffIdxGen"), particle.pt(), particle.eta(), static_cast<float>(GenIdxTrkType::kGenIdxAll), cRec, occRec);
            }
          }
        } else {
          if (particle.eta() > trackCuts.minEta && particle.eta() < trackCuts.maxEta) {
            if (!eventCuts.useZVtxCutMC || std::abs(mcCollision.posZ()) < eventCuts.maxZvtx) {
              registryMC.fill(HIST("Tracks/hEffIdxGen"), particle.pt(), particle.eta(), static_cast<float>(GenIdxTrkType::kGenIdxAll), occRec);
            }
          }
        }
        // MC rec
        if (particle.has_mfttracks()) {
          auto iscounted = false;
          auto ncnt = 0;
          auto relatedTracks = particle.template mfttracks_as<MftTracksLabeled>();
          for (auto const& track : relatedTracks) {
            if (!isTrackSelected(track)) {
              continue;
            }
            if (trackCuts.removeFakeByMcMask && (track.mcMask() != trackCuts.selMcMask)) {
              continue;
            }
            ++ncnt;
            if constexpr (has_reco_cent<C>) {
              if (track.eta() > trackCuts.minEta && track.eta() < trackCuts.maxEta) {
                if (!iscounted) { // primaries
                  if (!eventCuts.useZVtxCutMC || std::abs(mcCollision.posZ()) < eventCuts.maxZvtx) {
                    registryMC.fill(HIST("Tracks/Centrality/hEffIdxRec"), particle.pt(), particle.eta(), static_cast<float>(RecIdxTrkType::kRecIdxPrim), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
                  }
                  iscounted = true;
                }
              }
              registryMC.fill(HIST("Tracks/Centrality/NmftTrkPerPart"), ncnt, getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
              if (ncnt > 1) { // secondaries
                if (track.eta() > trackCuts.minEta && track.eta() < trackCuts.maxEta) {
                  registryMC.fill(HIST("Tracks/Centrality/hEffIdxRec"), particle.pt(), particle.eta(), static_cast<float>(RecIdxTrkType::kRecIdxSec), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
                }
              }
            } else {
              if (track.eta() > trackCuts.minEta && track.eta() < trackCuts.maxEta) {
                if (!iscounted) { // primaries
                  if (!eventCuts.useZVtxCutMC || std::abs(mcCollision.posZ()) < eventCuts.maxZvtx) {
                    registryMC.fill(HIST("Tracks/hEffIdxRec"), particle.pt(), particle.eta(), static_cast<float>(RecIdxTrkType::kRecIdxPrim), occRec);
                  }
                  iscounted = true;
                }
              }
              registryMC.fill(HIST("Tracks/NmftTrkPerPart"), ncnt, occRec);
              if (ncnt > 1) { // secondaries
                if (track.eta() > trackCuts.minEta && track.eta() < trackCuts.maxEta) {
                  registryMC.fill(HIST("Tracks/hEffIdxRec"), particle.pt(), particle.eta(), static_cast<float>(RecIdxTrkType::kRecIdxSec), occRec);
                }
              }
            }
          }
          if (relatedTracks.size() > 1) { // duplicates
            if constexpr (has_reco_cent<C>) {
              registryMC.fill(HIST("Tracks/Centrality/hEffIdxGen"), particle.pt(), particle.eta(), static_cast<float>(GenIdxTrkType::kGenIdxDupl), cRec, occRec);
              for (auto const& track : relatedTracks) {
                registryMC.fill(HIST("Tracks/Centrality/hEffIdxRec"), track.pt(), track.eta(), static_cast<float>(RecIdxTrkType::kRecIdxDupl), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
              }
            } else {
              registryMC.fill(HIST("Tracks/hEffIdxGen"), particle.pt(), particle.eta(), static_cast<float>(GenIdxTrkType::kGenIdxDupl), occRec);
              for (auto const& track : relatedTracks) {
                registryMC.fill(HIST("Tracks/hEffIdxRec"), track.pt(), track.eta(), static_cast<float>(RecIdxTrkType::kRecIdxDupl), occRec);
              }
            }
          }
        } else {
          // MC FAKES
          if constexpr (has_reco_cent<C>) {
            if (particle.eta() > trackCuts.minEta && particle.eta() < trackCuts.maxEta) {
              if (!eventCuts.useZVtxCutMC || std::abs(mcCollision.posZ()) < eventCuts.maxZvtx) {
                registryMC.fill(HIST("Tracks/Centrality/hEffIdxGen"), particle.pt(), particle.eta(), static_cast<float>(GenIdxTrkType::kGenIdxFake), cRec, occRec);
              }
            }
          } else {
            if (particle.eta() > trackCuts.minEta && particle.eta() < trackCuts.maxEta) {
              if (!eventCuts.useZVtxCutMC || std::abs(mcCollision.posZ()) < eventCuts.maxZvtx) {
                registryMC.fill(HIST("Tracks/hEffIdxGen"), particle.pt(), particle.eta(), static_cast<float>(GenIdxTrkType::kGenIdxFake), occRec);
              }
            }
          }
        }
      }
    }
  }

  void processMcEfficiencyIdxInlusive(CollsMCExtraMult::iterator const& mccollision,
                                      soa::SmallGroups<soa::Join<Colls, aod::McCollisionLabels>> const& collisions,
                                      ParticlesIdx const& particles,
                                      MftTracksLabeled const& tracks)
  {
    processEfficiencyIdx<CollsMCExtraMult, Colls>(mccollision, collisions, particles, tracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcEfficiencyIdxInlusive, "Process tracking efficiency (inclusive, indexed)", false);

  void processMcEfficiencyIdxCentFT0C(CollsMCExtraMult::iterator const& mccollision,
                                      soa::SmallGroups<soa::Join<CollsCentFT0C, aod::McCollisionLabels>> const& collisions,
                                      ParticlesIdx const& particles,
                                      MftTracksLabeled const& tracks)
  {
    processEfficiencyIdx<CollsMCExtraMult, CollsCentFT0C>(mccollision, collisions, particles, tracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcEfficiencyIdxCentFT0C, "Process tracking efficiency (in FT0C centrality bins, indexed)", false);

  void processMcEfficiencyIdxCentNGlobal(CollsMCExtraMult::iterator const& mccollision,
                                         soa::SmallGroups<soa::Join<CollsCentNGlobal, aod::McCollisionLabels>> const& collisions,
                                         ParticlesIdx const& particles,
                                         MftTracksLabeled const& tracks)
  {
    processEfficiencyIdx<CollsMCExtraMult, CollsCentNGlobal>(mccollision, collisions, particles, tracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcEfficiencyIdxCentNGlobal, "Process tracking efficiency (in NGlobal centrality bins, indexed)", false);

  void processMcEfficiencyIdxCentMFT(CollsMCExtraMult::iterator const& mccollision,
                                     soa::SmallGroups<soa::Join<CollsCentMFT, aod::McCollisionLabels>> const& collisions,
                                     ParticlesIdx const& particles,
                                     MftTracksLabeled const& tracks)
  {
    processEfficiencyIdx<CollsMCExtraMult, CollsCentMFT>(mccollision, collisions, particles, tracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcEfficiencyIdxCentMFT, "Process tracking efficiency (in MFT centrality bins, indexed)", false);

  template <typename MC, typename C>
  void processEfficiencyIdxBest(typename MC::iterator const& mcCollision,
                                soa::SmallGroups<soa::Join<C, aod::McCollisionLabels>> const& collisions,
                                ParticlesIdx const& particles,
                                MftBestTracksLabeled const& /*atracks*/)
  {
    LOGP(debug, "MC col {} has {} reco cols", mcCollision.globalIndex(), collisions.size());
    auto cRec = CInvalid;
    auto occRec = CInvalid;
    for (const auto& collision : collisions) {
      if (!isGoodEvent<false>(collision)) {
        continue;
      }
      if (gConf.rmSplitVertex && collision.globalIndex() != mcCollision.bestCollisionIndex()) {
        continue;
      }
      cRec = getRecoCent(collision);
      occRec = getOccupancy(collision, eventCuts.occupancyEstimator);
    }

    buildLookupTable(collisions);

    for (const auto& collision : collisions) {
      if (gConf.useEvtSel && !isGoodEvent<true>(collision)) {
        continue;
      }
      if (gConf.rmSplitVertex && collision.globalIndex() != mcCollision.bestCollisionIndex()) {
        continue;
      }
      auto partsPerCol = particles.sliceByCached(aod::mcparticle::mcCollisionId, mcCollision.globalIndex(), cache);
      for (auto const& particle : partsPerCol) {
        if (!isChrgParticle(particle.pdgCode())) {
          continue;
        }
        if (gConf.useParticleSel && !isParticleSelected(particle)) {
          continue;
        }
        if (collision.mcCollisionId() != particle.mcCollisionId()) {
          continue;
        }
        // MC gen
        if constexpr (has_reco_cent<C>) {
          if (particle.eta() > trackCuts.minEta && particle.eta() < trackCuts.maxEta) {
            if (!eventCuts.useZVtxCutMC || std::abs(mcCollision.posZ()) < eventCuts.maxZvtx) {
              registryMC.fill(HIST("Tracks/Centrality/hEffIdxGen"), particle.pt(), particle.eta(), static_cast<float>(GenIdxTrkType::kGenIdxAll), cRec, occRec);
            }
          }
        } else {
          if (particle.eta() > trackCuts.minEta && particle.eta() < trackCuts.maxEta) {
            if (!eventCuts.useZVtxCutMC || std::abs(mcCollision.posZ()) < eventCuts.maxZvtx) {
              registryMC.fill(HIST("Tracks/hEffIdxGen"), particle.pt(), particle.eta(), static_cast<float>(GenIdxTrkType::kGenIdxAll), occRec);
            }
          }
        }
        // MC rec
        if (particle.has_mfttracks()) {
          auto iscounted = false;
          auto ncnt = 0;
          auto relatedTracks = particle.template mfttracks_as<MftBestTracksLabeled>();
          for (auto const& atrack : relatedTracks) {
            if (!isBestTrackSelected(atrack)) {
              continue;
            }
            if (trackCuts.removeFakeByMcMask && (atrack.mcMask() != trackCuts.selMcMask)) {
              continue;
            }
            if (eventCuts.checkCollisionId) {
              if (!mapMcCollIdPerRecColl.contains(atrack.bestCollisionId())) {
                continue;
              }
              if (mapMcCollIdPerRecColl.find(atrack.bestCollisionId())->second != particle.mcCollisionId()) {
                continue;
              }
            }
            ++ncnt;
            if constexpr (has_reco_cent<C>) {
              if (atrack.eta() > trackCuts.minEta && atrack.eta() < trackCuts.maxEta) {
                if (!iscounted) { // primaries
                  if (!eventCuts.useZVtxCutMC || std::abs(mcCollision.posZ()) < eventCuts.maxZvtx) {
                    registryMC.fill(HIST("Tracks/Centrality/hEffIdxRec"), particle.pt(), particle.eta(), static_cast<float>(RecIdxTrkType::kRecIdxPrim), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
                  }
                  iscounted = true;
                }
              }
              registryMC.fill(HIST("Tracks/Centrality/NmftTrkPerPart"), ncnt, getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
              if (ncnt > 1) { // secondaries
                if (atrack.eta() > trackCuts.minEta && atrack.eta() < trackCuts.maxEta) {
                  registryMC.fill(HIST("Tracks/Centrality/hEffIdxRec"), particle.pt(), particle.eta(), static_cast<float>(RecIdxTrkType::kRecIdxSec), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
                }
              }
            } else {
              if (atrack.eta() > trackCuts.minEta && atrack.eta() < trackCuts.maxEta) {
                if (!iscounted) { // primaries
                  if (!eventCuts.useZVtxCutMC || std::abs(mcCollision.posZ()) < eventCuts.maxZvtx) {
                    registryMC.fill(HIST("Tracks/hEffIdxRec"), particle.pt(), particle.eta(), static_cast<float>(RecIdxTrkType::kRecIdxPrim), occRec);
                  }
                  iscounted = true;
                }
              }
              registryMC.fill(HIST("Tracks/NmftTrkPerPart"), ncnt, occRec);
              if (ncnt > 1) { // secondaries
                if (atrack.eta() > trackCuts.minEta && atrack.eta() < trackCuts.maxEta) {
                  registryMC.fill(HIST("Tracks/hEffIdxRec"), particle.pt(), particle.eta(), static_cast<float>(RecIdxTrkType::kRecIdxSec), occRec);
                }
              }
            }
          }
          if (relatedTracks.size() > 1) { // duplicates
            if constexpr (has_reco_cent<C>) {
              registryMC.fill(HIST("Tracks/Centrality/hEffIdxGen"), particle.pt(), particle.eta(), static_cast<float>(GenIdxTrkType::kGenIdxDupl), cRec, occRec);
              for (auto const& track : relatedTracks) {
                registryMC.fill(HIST("Tracks/Centrality/hEffIdxRec"), track.pt(), track.eta(), static_cast<float>(RecIdxTrkType::kRecIdxDupl), getRecoCent(collision), getOccupancy(collision, eventCuts.occupancyEstimator));
              }
            } else {
              registryMC.fill(HIST("Tracks/hEffIdxGen"), particle.pt(), particle.eta(), static_cast<float>(GenIdxTrkType::kGenIdxDupl), occRec);
              for (auto const& track : relatedTracks) {
                registryMC.fill(HIST("Tracks/hEffIdxRec"), track.pt(), track.eta(), static_cast<float>(RecIdxTrkType::kRecIdxDupl), occRec);
              }
            }
          }
        } else {
          // MC FAKES
          if constexpr (has_reco_cent<C>) {
            if (particle.eta() > trackCuts.minEta && particle.eta() < trackCuts.maxEta) {
              if (!eventCuts.useZVtxCutMC || std::abs(mcCollision.posZ()) < eventCuts.maxZvtx) {
                registryMC.fill(HIST("Tracks/Centrality/hEffIdxGen"), particle.pt(), particle.eta(), static_cast<float>(GenIdxTrkType::kGenIdxFake), cRec, occRec);
              }
            }
          } else {
            if (particle.eta() > trackCuts.minEta && particle.eta() < trackCuts.maxEta) {
              if (!eventCuts.useZVtxCutMC || std::abs(mcCollision.posZ()) < eventCuts.maxZvtx) {
                registryMC.fill(HIST("Tracks/hEffIdxGen"), particle.pt(), particle.eta(), static_cast<float>(GenIdxTrkType::kGenIdxFake), occRec);
              }
            }
          }
        }
      }
    }
  }

  void processMcEfficiencyIdxBestInlusive(CollsMCExtraMult::iterator const& mccollision,
                                          soa::SmallGroups<soa::Join<Colls, aod::McCollisionLabels>> const& collisions,
                                          ParticlesIdx const& particles,
                                          MftBestTracksLabeled const& atracks)
  {
    processEfficiencyIdxBest<CollsMCExtraMult, Colls>(mccollision, collisions, particles, atracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcEfficiencyIdxBestInlusive, "Process tracking efficiency best (inclusive, indexed)", false);

  void processMcEfficiencyIdxBestCentFT0C(CollsMCExtraMult::iterator const& mccollision,
                                          soa::SmallGroups<soa::Join<CollsCentFT0C, aod::McCollisionLabels>> const& collisions,
                                          ParticlesIdx const& particles,
                                          MftBestTracksLabeled const& atracks)
  {
    processEfficiencyIdxBest<CollsMCExtraMult, CollsCentFT0C>(mccollision, collisions, particles, atracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcEfficiencyIdxBestCentFT0C, "Process tracking efficiency best (in FT0C centrality bins, indexed)", false);

  void processMcEfficiencyIdxBestCentNGlobal(CollsMCExtraMult::iterator const& mccollision,
                                             soa::SmallGroups<soa::Join<CollsCentNGlobal, aod::McCollisionLabels>> const& collisions,
                                             ParticlesIdx const& particles,
                                             MftBestTracksLabeled const& atracks)
  {
    processEfficiencyIdxBest<CollsMCExtraMult, CollsCentNGlobal>(mccollision, collisions, particles, atracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcEfficiencyIdxBestCentNGlobal, "Process tracking efficiency best (in NGlobal centrality bins, indexed)", false);

  void processMcEfficiencyIdxBestCentMFT(CollsMCExtraMult::iterator const& mccollision,
                                         soa::SmallGroups<soa::Join<CollsCentMFT, aod::McCollisionLabels>> const& collisions,
                                         ParticlesIdx const& particles,
                                         MftBestTracksLabeled const& atracks)
  {
    processEfficiencyIdxBest<CollsMCExtraMult, CollsCentMFT>(mccollision, collisions, particles, atracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcEfficiencyIdxBestCentMFT, "Process tracking efficiency best (in MFT centrality bins, indexed)", false);

  template <typename MC, typename C>
  void processEfficiencyIdxBestLight(typename MC::iterator const& mcCollision,
                                     soa::SmallGroups<soa::Join<C, aod::McCollisionLabels>> const& collisions,
                                     ParticlesIdx const& particles,
                                     MftTracksLabeled const& /*tracks*/,
                                     MftBestTracksLabeled const& /*atracks*/)
  {
    LOGP(debug, "MC col {} has {} reco cols", mcCollision.globalIndex(), collisions.size());
    auto cRec = CInvalid;
    for (const auto& collision : collisions) {
      if (!isGoodEvent<false>(collision)) {
        continue;
      }
      if (gConf.rmSplitVertex && collision.globalIndex() != mcCollision.bestCollisionIndex()) {
        continue;
      }
      cRec = getRecoCent(collision);
    }

    buildLookupTable(collisions);

    for (const auto& collision : collisions) {
      if (gConf.useEvtSel && !isGoodEvent<true>(collision)) {
        continue;
      }
      if (gConf.rmSplitVertex && collision.globalIndex() != mcCollision.bestCollisionIndex()) {
        continue;
      }
      auto partsPerCol = particles.sliceByCached(aod::mcparticle::mcCollisionId, mcCollision.globalIndex(), cache);
      for (auto const& particle : partsPerCol) {
        if (!isChrgParticle(particle.pdgCode())) {
          continue;
        }
        if (gConf.useParticleSel && !isParticleSelected(particle)) {
          continue;
        }
        if (collision.mcCollisionId() != particle.mcCollisionId()) {
          continue;
        }
        // MC gen
        if constexpr (has_reco_cent<C>) {
          if (particle.eta() > trackCuts.minEta && particle.eta() < trackCuts.maxEta) {
            if (!eventCuts.useZVtxCutMC || std::abs(mcCollision.posZ()) < eventCuts.maxZvtx) {
              registryMC.fill(HIST("Tracks/Centrality/hEffIdxGen"), particle.pt(), particle.eta(), static_cast<float>(GenIdxTrkLightType::kGenIdxAll), cRec);
            }
          }
        } else {
          if (particle.eta() > trackCuts.minEta && particle.eta() < trackCuts.maxEta) {
            if (!eventCuts.useZVtxCutMC || std::abs(mcCollision.posZ()) < eventCuts.maxZvtx) {
              registryMC.fill(HIST("Tracks/hEffIdxGen"), particle.pt(), particle.eta(), static_cast<float>(GenIdxTrkLightType::kGenIdxAll));
            }
          }
        }
        // MC rec
        if (particle.has_mfttracks()) {
          auto iscounted = false;
          auto ncnt = 0;
          auto relatedTracks = particle.template mfttracks_as<MftBestTracksLabeled>();
          for (auto const& atrack : relatedTracks) {
            if (!isBestTrackSelected(atrack)) {
              continue;
            }
            if (eventCuts.checkCollisionId) {
              if (!mapMcCollIdPerRecColl.contains(atrack.bestCollisionId())) {
                continue;
              }
              if (mapMcCollIdPerRecColl.find(atrack.bestCollisionId())->second != particle.mcCollisionId()) {
                continue;
              }
            }
            const float bestDcaZ = getDCAz(atrack);
            auto itrack = atrack.template mfttrack_as<MftBestTracksLabeled>();
            if (!isTrackSelected<true>(itrack)) {
              continue;
            }
            if (!itrack.has_collision()) {
              continue;
            }
            if (gConf.rmReassigned) {
              if (itrack.collisionId() != atrack.bestCollisionId()) {
                continue;
              }
            }
            if (itrack.collisionId() >= 0 && itrack.has_mcParticle() && (!trackCuts.removeFakeByMcMask || (itrack.mcMask() == trackCuts.selMcMask))) {
              ++ncnt;
              if constexpr (has_reco_cent<C>) {
                if (atrack.eta() > trackCuts.minEta && atrack.eta() < trackCuts.maxEta) {
                  if (!iscounted) { // primaries
                    if (!eventCuts.useZVtxCutMC || std::abs(mcCollision.posZ()) < eventCuts.maxZvtx) {
                      registryMC.fill(HIST("Tracks/Centrality/hEffIdxRec"), particle.pt(), particle.eta(), atrack.bestDCAXY(), bestDcaZ, static_cast<float>(RecIdxTrkLightType::kRecIdxPrim), cRec);
                    }
                    iscounted = true;
                  }
                }
                registryMC.fill(HIST("Tracks/Centrality/NmftTrkPerPart"), ncnt, cRec);
                if (ncnt > 1) { // secondaries
                  if (atrack.eta() > trackCuts.minEta && atrack.eta() < trackCuts.maxEta) {
                    registryMC.fill(HIST("Tracks/Centrality/hEffIdxRec"), particle.pt(), particle.eta(), atrack.bestDCAXY(), bestDcaZ, static_cast<float>(RecIdxTrkLightType::kRecIdxSec), cRec);
                  }
                }
              } else {
                if (atrack.eta() > trackCuts.minEta && atrack.eta() < trackCuts.maxEta) {
                  if (!iscounted) { // primaries
                    if (!eventCuts.useZVtxCutMC || std::abs(mcCollision.posZ()) < eventCuts.maxZvtx) {
                      registryMC.fill(HIST("Tracks/hEffIdxRec"), particle.pt(), particle.eta(), atrack.bestDCAXY(), bestDcaZ, static_cast<float>(RecIdxTrkLightType::kRecIdxPrim));
                    }
                    iscounted = true;
                  }
                }
                registryMC.fill(HIST("Tracks/NmftTrkPerPart"), ncnt);
                if (ncnt > 1) { // secondaries
                  if (atrack.eta() > trackCuts.minEta && atrack.eta() < trackCuts.maxEta) {
                    registryMC.fill(HIST("Tracks/hEffIdxRec"), particle.pt(), particle.eta(), atrack.bestDCAXY(), bestDcaZ, static_cast<float>(RecIdxTrkLightType::kRecIdxSec));
                  }
                }
              }
            }
          }
        }
      }
    }
  }

  void processMcEfficiencyIdxBestLightInlusive(CollsMCExtraMult::iterator const& mccollision,
                                               soa::SmallGroups<soa::Join<Colls, aod::McCollisionLabels>> const& collisions,
                                               ParticlesIdx const& particles,
                                               MftTracksLabeled const& tracks,
                                               MftBestTracksLabeled const& atracks)
  {
    processEfficiencyIdxBestLight<CollsMCExtraMult, Colls>(mccollision, collisions, particles, tracks, atracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcEfficiencyIdxBestLightInlusive, "Process tracking efficiency best light (inclusive, indexed)", false);

  void processMcEfficiencyIdxBestLightCentFT0C(CollsMCExtraMult::iterator const& mccollision,
                                               soa::SmallGroups<soa::Join<CollsCentFT0C, aod::McCollisionLabels>> const& collisions,
                                               ParticlesIdx const& particles,
                                               MftTracksLabeled const& tracks,
                                               MftBestTracksLabeled const& atracks)
  {
    processEfficiencyIdxBestLight<CollsMCExtraMult, CollsCentFT0C>(mccollision, collisions, particles, tracks, atracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcEfficiencyIdxBestLightCentFT0C, "Process tracking efficiency best light (in FT0C centrality bins, indexed)", false);

  void processMcEfficiencyIdxBestLightCentNGlobal(CollsMCExtraMult::iterator const& mccollision,
                                                  soa::SmallGroups<soa::Join<CollsCentNGlobal, aod::McCollisionLabels>> const& collisions,
                                                  ParticlesIdx const& particles,
                                                  MftTracksLabeled const& tracks,
                                                  MftBestTracksLabeled const& atracks)
  {
    processEfficiencyIdxBestLight<CollsMCExtraMult, CollsCentNGlobal>(mccollision, collisions, particles, tracks, atracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcEfficiencyIdxBestLightCentNGlobal, "Process tracking efficiency best light (in NGlobal centrality bins, indexed)", false);

  void processMcEfficiencyIdxBestLightCentMFT(CollsMCExtraMult::iterator const& mccollision,
                                              soa::SmallGroups<soa::Join<CollsCentMFT, aod::McCollisionLabels>> const& collisions,
                                              ParticlesIdx const& particles,
                                              MftTracksLabeled const& tracks,
                                              MftBestTracksLabeled const& atracks)
  {
    processEfficiencyIdxBestLight<CollsMCExtraMult, CollsCentMFT>(mccollision, collisions, particles, tracks, atracks);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcEfficiencyIdxBestLightCentMFT, "Process tracking efficiency best light (in MFT centrality bins, indexed)", false);

  template <typename MC, typename C>
  void processMcSgnEvtLoss(typename MC::iterator const& mcCollision,
                           soa::SmallGroups<soa::Join<C, aod::McCollisionLabels>> const& collisions,
                           CollBCs const& /*bcs*/,
                           aod::FT0s const& /*ft0s*/,
                           aod::McParticles const& particles)
  {
    LOGP(debug, "MC col {} has {} reco cols", mcCollision.globalIndex(), collisions.size());
    float multMC{};
    auto perCollMCsample = mcSample->sliceByCached(aod::mcparticle::mcCollisionId, mcCollision.globalIndex(), cache);
    auto multMCNParticlesEtaMFT = countPart(perCollMCsample);
    if (gConf.useMultMCatMidRapidity) {
      multMC = mcCollision.multMCNParticlesEta05();
    } else if (gConf.useMultMCatMFTacc) {
      multMC = multMCNParticlesEtaMFT;
    } else if (gConf.useImpactParameter) {
      multMC = mcCollision.impactParameter();
    } else {
      multMC = getMultMC(mcCollision);
    }
    registryMC.fill(HIST("Events/hNchGen"), multMC, static_cast<float>(EvtLossType::kGenAll)); // Evt loss den (all gen. evts)
    registryMC.fill(HIST("Events/hMcEvtLossStatus"), static_cast<int>(McEvtLossStatus::kMcEvtAll));
    if (eventCuts.useZVtxCutMC && (std::abs(mcCollision.posZ()) >= eventCuts.maxZvtx)) {
      return;
    }
    registryMC.fill(HIST("Events/hMcEvtLossStatus"), static_cast<int>(McEvtLossStatus::kMcEvtVtxZ));
    if (eventCuts.requireTVX && !(mcCollision.multMCFT0C() > 0 && mcCollision.multMCFT0A() > 0)) {
      return;
    }
    registryMC.fill(HIST("Events/hMcEvtLossStatus"), static_cast<int>(McEvtLossStatus::kMcEvtTVX));
    if (gConf.useInelgt0 && !mcCollision.isInelGt0()) {
      return;
    }
    registryMC.fill(HIST("Events/hMcEvtLossStatus"), static_cast<int>(McEvtLossStatus::kMcEvtInelGt0));
    if (gConf.useInelgt0wMFT && !isInelGt0wMft(particles)) {
      return;
    }
    registryMC.fill(HIST("Events/hMcEvtLossStatus"), static_cast<int>(McEvtLossStatus::kMcEvtInelGt0wMft));
    // All generated events including no reconstruced vertex
    registryMC.fill(HIST("Events/hNchGen"), multMC, static_cast<float>(EvtLossType::kGenSel)); // Evt loss den (selected gen. evts)

    for (auto const& particle : particles) {
      if (!isChrgParticle(particle.pdgCode())) {
        continue;
      }
      if (gConf.useParticleSel && !isParticleSelected(particle)) {
        continue;
      }
      registryMC.fill(HIST("Tracks/hNchGenVsEta"), multMC, particle.eta()); // Sgn loss den (all/sel gen. evts)
    }

    const auto& nRecColls = collisions.size();
    registryMC.fill(HIST("Events/hNRecColls"), nRecColls);
    if (nRecColls == 0) {
      registryMC.fill(HIST("Events/hEvtSigLossStatus"), 4.);
    }
    // Generated events with at least one associated reconstruced collision (Nrec>0)
    if (nRecColls > CintZero) {
      // Evt. Sel. (ALL)
      bool gtZeroRecEvtSel = false;
      float cRec = CInvalid;
      for (auto const& collision : collisions) {
        if (gConf.useEvtSel && !isGoodEvent<true>(collision)) {
          continue;
        }
        gtZeroRecEvtSel = true;
        cRec = getRecoCent(collision);
        registryMC.fill(HIST("Events/hNchGen"), multMC, static_cast<float>(EvtLossType::kGenSplit));
        registryMC.fill(HIST("Events/hEvtSplitNRecEvtSelVsCentVsMult"), getRecoCent(collision), multMC);
        registryMC.fill(HIST("Events/hMcEvtLossStatus"), static_cast<int>(McEvtLossStatus::kMcEvtHasRecSel));
      }
      registryMC.fill(HIST("Events/hEvtSigLossStatus"), 1.);
      registryMC.fill(HIST("Events/hMultGenVsCent"), multMC, getMultMC(mcCollision), cRec);
      registryMC.fill(HIST("Events/hMultGenVsCentMFTacc"), multMCNParticlesEtaMFT, cRec);
      if (gtZeroRecEvtSel) {                                                                          // gen evts. w/ Nrec>0 + Evt. Sel. ALL
        registryMC.fill(HIST("Events/hEvtSplitNGenEvtGt0RecEvtSelVsCentVsMult"), cRec, multMC);       // Evt split den
        registryMC.fill(HIST("Events/hNchGen"), multMC, static_cast<float>(EvtLossType::kGenRecEvt)); // Evt loss num
        registryMC.fill(HIST("Events/hEvtSigLossStatus"), 2.);
        registryMC.fill(HIST("Events/hMultGenVsCentRecEvt"), multMC, getMultMC(mcCollision), cRec);
        registryMC.fill(HIST("Events/hMultGenVsCentRecEvtMFTacc"), multMCNParticlesEtaMFT, cRec);
      }
      for (auto const& particle : particles) {
        if (!isChrgParticle(particle.pdgCode())) {
          continue;
        }
        if (gConf.useParticleSel && !isParticleSelected(particle)) {
          continue;
        }
        if (gtZeroRecEvtSel) {
          registryMC.fill(HIST("Tracks/hNchGenVsEtaRecEvt"), multMC, particle.eta()); // Sgn loss num
        }
      }
      // Get bestCollIndex; no Evt. Sel.
      auto maxNcontributors = -1;
      auto bestCollIndex = -1;
      float cRecBest = CInvalid;
      for (const auto& collision : collisions) {
        registryMC.fill(HIST("Events/hNRecCollsVsNPVContr"), nRecColls, collision.numContrib());
        registryMC.fill(HIST("Events/hNRecCollsVsCent"), getRecoCent(collision), nRecColls);
        if (maxNcontributors < collision.numContrib()) {
          maxNcontributors = collision.numContrib();
          bestCollIndex = collision.globalIndex();
          cRecBest = getRecoCent(collision);
        }
        registryMC.fill(HIST("Events/hMcEvtLossStatus"), static_cast<int>(McEvtLossStatus::kMcEvtGt0RecColls));
        if (collision.has_foundFT0()) {
          registryMC.fill(HIST("Events/hMcEvtLossStatus"), static_cast<int>(McEvtLossStatus::kMcEvtHasFT0));
        }
        if (collision.has_foundFT0() && collision.selection_bit(o2::aod::evsel::kIsTriggerTVX)) {
          registryMC.fill(HIST("Events/hMcEvtLossStatus"), static_cast<int>(McEvtLossStatus::kMcEvtHasTVX));
        }
      }
      // Evt. Sel. (TVX + FT0)
      bool isBCFT0TVX = false;
      bool isBestCollHasBCFT0TVX = false;
      for (auto const& collision : collisions) {
        bool isBestCollIdx = false;
        if (bestCollIndex == collision.globalIndex()) {
          isBestCollIdx = true;
        }
        if (collision.has_foundBC() && collision.has_foundFT0() && collision.selection_bit(o2::aod::evsel::kIsTriggerTVX)) {
          isBCFT0TVX = true;
          registryMC.fill(HIST("Events/hNchGen"), multMC, static_cast<float>(EvtLossType::kGenEvtBCFT0TVX)); // Evt loss num (FT0 + TVX)
          registryMC.fill(HIST("Events/hEvtSplitNRecHasBCFT0TVXVsCentVsMult"), cRecBest, multMC);
          if (isBestCollIdx) {
            isBestCollHasBCFT0TVX = true;
            registryMC.fill(HIST("Events/hNchGen"), multMC, static_cast<float>(EvtLossType::kGenEvtBestCollHasTVX)); // Evt loss num (FT0 + TVX + Best Coll Idx)
            registryMC.fill(HIST("Events/hEvtSplitNRecHasBestCollBCFT0TVXVsCentVsMult"), cRecBest, multMC);
            registryMC.fill(HIST("Events/hMcEvtLossStatus"), static_cast<int>(McEvtLossStatus::kMcEvtBestCollHasTVX));
          }
        }
      }
      for (auto const& particle : particles) {
        if (!isChrgParticle(particle.pdgCode())) {
          continue;
        }
        if (gConf.useParticleSel && !isParticleSelected(particle)) {
          continue;
        }
        registryMC.fill(HIST("Tracks/hNchGenVsEtaWRecEvt"), multMC, particle.eta()); // Sgn loss den (gen evts. w/ Nrec>0)
        if (isBCFT0TVX) {
          registryMC.fill(HIST("Tracks/hNchGenVsEtaHasBCFT0TVX"), multMC, particle.eta()); // Sgn loss den (gen evts. w/ Nrec>0 + FT0 + TVX)
          if (isBestCollHasBCFT0TVX) {
            registryMC.fill(HIST("Tracks/hNchGenVsEtaHasBestCollBCFT0TVX"), multMC, particle.eta()); // Sgn loss den (gen evts. w/ Nrec>0 + FT0 + TVX + Best Coll Idx)
          }
        }
      }
      // Evt. Sel. (ALL + w/o split vertices)
      bool gtZeroCollBestIdx = false;
      float cRecGt0RecBestCollIdx = CInvalid;
      for (auto const& collision : collisions) {
        if (gConf.useEvtSel && !isGoodEvent<false>(collision)) {
          continue;
        }
        if (bestCollIndex != collision.globalIndex()) {
          continue;
        }
        gtZeroCollBestIdx = true;
        cRecGt0RecBestCollIdx = getRecoCent(collision);
        registryMC.fill(HIST("Events/hMcEvtLossStatus"), static_cast<int>(McEvtLossStatus::kMcEvtHasRecSelBest));
      }
      if (gtZeroCollBestIdx) {                                                                                       // gen evts. w/ Nrec>0 + Evt. Sel. ALL + Best Coll Idx (w/o split vertices)
        registryMC.fill(HIST("Events/hEvtSplitNGenEvtGt0RecEvtSelBestVsCentVsMult"), cRecGt0RecBestCollIdx, multMC); // Evt split num
        registryMC.fill(HIST("Events/hNchGen"), multMC, static_cast<float>(EvtLossType::kGenRecEvtBestIdx));         // Evt loss num
        registryMC.fill(HIST("Events/hEvtSigLossStatus"), 3.);
        registryMC.fill(HIST("Events/hMultGenVsCentRecEvtBest"), multMC, getMultMC(mcCollision), cRecGt0RecBestCollIdx);
        registryMC.fill(HIST("Events/hMultGenVsCentRecEvtBestMFTacc"), multMCNParticlesEtaMFT, cRecGt0RecBestCollIdx);
      }
      for (auto const& particle : particles) {
        if (!isChrgParticle(particle.pdgCode())) {
          continue;
        }
        if (gConf.useParticleSel && !isParticleSelected(particle)) {
          continue;
        }
        if (gtZeroCollBestIdx) {
          registryMC.fill(HIST("Tracks/hNchGenVsEtaRecEvtBest"), multMC, particle.eta()); // Sgn loss num
        }
      }
    }
  }

  void processMcSgnEvtLossCentFT0C(CollsMCExtraMult::iterator const& mccollision,
                                   soa::SmallGroups<soa::Join<CollsCentFT0C, aod::McCollisionLabels>> const& collisions,
                                   CollBCs const& bcs,
                                   aod::FT0s const& ft0s,
                                   aod::McParticles const& particles)
  {
    processMcSgnEvtLoss<CollsMCExtraMult, CollsCentFT0C>(mccollision, collisions, bcs, ft0s, particles);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcSgnEvtLossCentFT0C, "Process Signal/event loss based on MC (in FT0C centrality bins)", false);

  void processMcSgnEvtLossCentNGlobal(CollsMCExtraMult::iterator const& mccollision,
                                      soa::SmallGroups<soa::Join<CollsCentNGlobal, aod::McCollisionLabels>> const& collisions,
                                      CollBCs const& bcs,
                                      aod::FT0s const& ft0s,
                                      aod::McParticles const& particles)
  {
    processMcSgnEvtLoss<CollsMCExtraMult, CollsCentNGlobal>(mccollision, collisions, bcs, ft0s, particles);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcSgnEvtLossCentNGlobal, "Process Signal/event loss based on MC (in NGlobal centrality bins)", false);

  void processMcSgnEvtLossCentMFT(CollsMCExtraMult::iterator const& mccollision,
                                  soa::SmallGroups<soa::Join<CollsCentMFT, aod::McCollisionLabels>> const& collisions,
                                  CollBCs const& bcs,
                                  aod::FT0s const& ft0s,
                                  aod::McParticles const& particles)
  {
    processMcSgnEvtLoss<CollsMCExtraMult, CollsCentMFT>(mccollision, collisions, bcs, ft0s, particles);
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcSgnEvtLossCentMFT, "Process Signal/event loss based on MC (in MFT centrality bins)", false);

  void processMcReassocDCA(CollsGenCentFT0C const& collisions,
                           CollsMCExtra const& mcCollisions,
                           aod::McParticles const& particles,
                           MftBestTracksLabeled const& besttracks,
                           MftTracksLabeled const& /*tracks*/)
  {
    createMCIds(mcCollisions, collisions, particles);

    int nNoMC{0};
    for (const auto& collision : collisions) {
      auto crec = getRecoCent(collision);
      registryMC.fill(HIST("Events/Centrality/EvtGenRecReassoc"), 1., crec);
      if (gConf.useEvtSel && !isGoodEvent<true>(collision)) {
        continue;
      }
      if (!collision.has_mcCollision()) {
        continue;
      }

      int64_t recCollId = collision.globalIndex();
      auto itMC = mapMcCollIdPerRecColl.find(recCollId);
      if (itMC == mapMcCollIdPerRecColl.end()) {
        nNoMC++;
        continue;
      }
      registryMC.fill(HIST("Events/Centrality/EvtGenRecReassoc"), 2., crec);
      if (gConf.rmSplitVertex && (!setRecCollSel.contains(collision.globalIndex()))) {
        continue;
      }
      auto mcColl = collision.mcCollision_as<CollsMCExtra>();
      if (eventCuts.useZVtxCutMC && (std::abs(mcColl.posZ()) >= eventCuts.maxZvtx)) {
        continue;
      }
      registryMC.fill(HIST("Events/Centrality/EvtGenRecReassoc"), 3., crec);

      auto perCollisionASample = besttracks.sliceBy(perColBestTrks, collision.globalIndex());
      for (auto const& atrack : perCollisionASample) {
        if (!isBestTrackSelected<true>(atrack)) {
          continue;
        }
        const float bestDcaZ = getDCAz(atrack);
        auto itrack = atrack.template mfttrack_as<MftTracksLabeled>();
        if (!isTrackSelected<true>(itrack)) {
          continue;
        }
        if (!itrack.has_collision()) {
          continue;
        }
        if (gConf.rmReassigned) {
          if (itrack.collisionId() != atrack.bestCollisionId()) {
            continue;
          }
        }
        registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestRec"), itrack.pt(), itrack.eta(), collision.posZ(), atrack.bestDCAXY(), atrack.bestDCAZ(), crec, crec);

        if (itrack.collisionId() >= 0 && itrack.has_mcParticle() && (!trackCuts.removeFakeByMcMask || (itrack.mcMask() == trackCuts.selMcMask))) {
          auto particle = itrack.template mcParticle_as<aod::McParticles>();
          if (!isChrgParticle(particle.pdgCode())) {
            continue;
          }
          if (gConf.useParticleSel && !isParticleSelected(particle)) {
            continue;
          }
          if (eventCuts.useZDiffCut) {
            if (std::abs(collision.posZ() - atrack.mcParticle().mcCollision().posZ()) > eventCuts.maxZvtxDiff) {
              continue;
            }
          }
          const int bestRecColl = atrack.bestCollisionId();
          auto itMapMcCollIdPerRecColl = mapMcCollIdPerRecColl.find(bestRecColl);
          if (itMapMcCollIdPerRecColl == mapMcCollIdPerRecColl.end()) {
            continue;
          }
          const float mcCollIdRec = itMapMcCollIdPerRecColl->second;
          // LOGP(info, "\t ---> \t .... \t mcCollIdRec: {} - bestMCCol: {}", mcCollIdRec, bestMCCol);
          const auto dcaXtruth(particle.vx() - mcColl.posX());
          const auto dcaYtruth(particle.vy() - mcColl.posY());
          const auto dcaZtruth(particle.vz() - mcColl.posZ());
          const auto dcaXYtruth = std::sqrt(dcaXtruth * dcaXtruth + dcaYtruth * dcaYtruth);

          const auto mcId = particle.mcCollisionId();
          if (!mcIds.contains(mcId)) {
            continue;
          }
          auto itRefCent = refCentByMcId.find(mcId);
          if (itRefCent == refCentByMcId.end()) {
            continue;
          }
          const float refCent = itRefCent->second;
          // auto itGenCent = genCentByMcId.find(mcId);
          // if (itGenCent == genCentByMcId.end()) {
          //   continue;
          // }
          // const int genCent = itGenCent->second;

          if (atrack.ambDegree() > CintZero) {                                      // all tracks
            if (collision.has_mcCollision() && collision.mcCollisionId() == mcId) { // good coll
              if (!particle.isPhysicalPrimary()) {                                  // Secondaries (weak decays and material)
                registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenSec"), particle.pt(), particle.eta(), mcColl.posZ(), atrack.bestDCAXY(), bestDcaZ, crec, refCent);
                registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenTruthSec"), particle.pt(), particle.eta(), mcColl.posZ(), dcaXYtruth, dcaZtruth, crec, refCent);
                if (particle.getProcess() == TMCProcess::kPDecay) { // Particles from decay
                  registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenSecWeak"), particle.pt(), particle.eta(), mcColl.posZ(), atrack.bestDCAXY(), bestDcaZ, crec, refCent);
                } else { // Particles from the material
                  registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenSecMat"), particle.pt(), particle.eta(), mcColl.posZ(), atrack.bestDCAXY(), bestDcaZ, crec, refCent);
                }
              } else { // Primaries
                registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenPrim"), particle.pt(), particle.eta(), mcColl.posZ(), atrack.bestDCAXY(), bestDcaZ, crec, refCent);
                registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenTruthPrim"), particle.pt(), particle.eta(), mcColl.posZ(), dcaXYtruth, dcaZtruth, crec, refCent);
              }
            } else {                               // Wrong collision
              if (!particle.isPhysicalPrimary()) { // Secondaries (weak decays and material)
                registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenSecWrongColl"), particle.pt(), particle.eta(), mcColl.posZ(), atrack.bestDCAXY(), bestDcaZ, crec, refCent);
                registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenTruthSecWrongColl"), particle.pt(), particle.eta(), mcColl.posZ(), dcaXYtruth, dcaZtruth, crec, refCent);
              } else { // Primaries
                registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenPrimWrongColl"), particle.pt(), particle.eta(), mcColl.posZ(), atrack.bestDCAXY(), bestDcaZ, crec, refCent);
                registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenTruthPrimWrongColl"), particle.pt(), particle.eta(), mcColl.posZ(), dcaXYtruth, dcaZtruth, crec, refCent);
              }
            }
            if (atrack.ambDegree() == CintOne) {                                      // non-ambiguous
              if (collision.has_mcCollision() && collision.mcCollisionId() == mcId) { // good coll
                if (!particle.isPhysicalPrimary()) {                                  // Secondaries (weak decays and material)
                  registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenSecNonAmb"), particle.pt(), particle.eta(), mcColl.posZ(), atrack.bestDCAXY(), bestDcaZ, crec, refCent);
                  registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenTruthSecNonAmb"), particle.pt(), particle.eta(), mcColl.posZ(), dcaXYtruth, dcaZtruth, crec, refCent);
                  if (particle.getProcess() == TMCProcess::kPDecay) { // Particles from decay
                    registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenSecWeakNonAmb"), particle.pt(), particle.eta(), mcColl.posZ(), atrack.bestDCAXY(), bestDcaZ, crec, refCent);
                  } else { // Particles from the material
                    registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenSecMatNonAmb"), particle.pt(), particle.eta(), mcColl.posZ(), atrack.bestDCAXY(), bestDcaZ, crec, refCent);
                  }
                } else { // Primaries
                  registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenPrimNonAmb"), particle.pt(), particle.eta(), mcColl.posZ(), atrack.bestDCAXY(), bestDcaZ, crec, refCent);
                  registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenTruthPrimNonAmb"), particle.pt(), particle.eta(), mcColl.posZ(), dcaXYtruth, dcaZtruth, crec, refCent);
                }
              } else {                               // Wrong collision
                if (!particle.isPhysicalPrimary()) { // Secondaries (weak decays and material)
                  registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenSecNonAmbWrongColl"), particle.pt(), particle.eta(), mcColl.posZ(), atrack.bestDCAXY(), bestDcaZ, crec, refCent);
                  registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenTruthSecNonAmbWrongColl"), particle.pt(), particle.eta(), mcColl.posZ(), dcaXYtruth, dcaZtruth, crec, refCent);
                } else { // Primaries
                  registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenPrimNonAmbWrongColl"), particle.pt(), particle.eta(), mcColl.posZ(), atrack.bestDCAXY(), bestDcaZ, crec, refCent);
                  registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenTruthPrimNonAmbWrongColl"), particle.pt(), particle.eta(), mcColl.posZ(), dcaXYtruth, dcaZtruth, crec, refCent);
                }
              }
            } else {                                                    // ambiguous
              if (collision.has_mcCollision() && mcCollIdRec == mcId) { // good coll
                if (!particle.isPhysicalPrimary()) {                    // Secondaries (weak decays and material)
                  registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenSecAmb"), particle.pt(), particle.eta(), mcColl.posZ(), atrack.bestDCAXY(), bestDcaZ, crec, refCent);
                  registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenTruthSecAmb"), particle.pt(), particle.eta(), mcColl.posZ(), dcaXYtruth, dcaZtruth, crec, refCent);
                  if (particle.getProcess() == TMCProcess::kPDecay) { // Particles from decay
                    registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenSecWeakAmb"), particle.pt(), particle.eta(), mcColl.posZ(), atrack.bestDCAXY(), bestDcaZ, crec, refCent);
                  } else { // Particles from the material
                    registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenSecMatAmb"), particle.pt(), particle.eta(), mcColl.posZ(), atrack.bestDCAXY(), bestDcaZ, crec, refCent);
                  }
                } else { // Primaries
                  registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenPrimAmb"), particle.pt(), particle.eta(), mcColl.posZ(), atrack.bestDCAXY(), bestDcaZ, crec, refCent);
                  registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenTruthPrimAmb"), particle.pt(), particle.eta(), mcColl.posZ(), dcaXYtruth, dcaZtruth, crec, refCent);
                }
              } else {                               // wrong collision
                if (!particle.isPhysicalPrimary()) { // Secondaries (weak decays and material)
                  registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenSecAmbWrongColl"), particle.pt(), particle.eta(), mcColl.posZ(), atrack.bestDCAXY(), bestDcaZ, crec, refCent);
                  registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenTruthSecAmbWrongColl"), particle.pt(), particle.eta(), mcColl.posZ(), dcaXYtruth, dcaZtruth, crec, refCent);
                  if (particle.getProcess() == TMCProcess::kPDecay) { // Particles from decay
                    registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenSecWeakAmbWrongColl"), particle.pt(), particle.eta(), mcColl.posZ(), atrack.bestDCAXY(), bestDcaZ, crec, refCent);
                  } else { // Particles from the material
                    registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenSecMatAmbWrongColl"), particle.pt(), particle.eta(), mcColl.posZ(), atrack.bestDCAXY(), bestDcaZ, crec, refCent);
                  }
                } else { // Primaries
                  registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenPrimAmbWrongColl"), particle.pt(), particle.eta(), mcColl.posZ(), atrack.bestDCAXY(), bestDcaZ, crec, refCent);
                  registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestGenTruthPrimAmbWrongColl"), particle.pt(), particle.eta(), mcColl.posZ(), dcaXYtruth, dcaZtruth, crec, refCent);
                }
              }
            }
          } else { // no MC particle
            LOGP(debug, "No MC particle for ambiguous itrack, skip...");
            registryMC.fill(HIST("Tracks/Centrality/THnDCAxyBestRecFake"), itrack.pt(), itrack.eta(), collision.posZ(), atrack.bestDCAXY(), bestDcaZ, crec, refCent);
          }
        }
      }
    }
    LOG(info) << "No MC: " << nNoMC;
  }

  PROCESS_SWITCH(DndetaMFTPbPb, processMcReassocDCA, "Process MC DCA checks using re-association information based on BestCollisionsFwd3d table (in FT0C centrality bins)", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<DndetaMFTPbPb>(cfgc)};
}
