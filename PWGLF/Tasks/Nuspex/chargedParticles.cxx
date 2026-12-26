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

/// \file chargedParticles.cxx
/// \brief Task for analysis of charged particle pt spectra vs multiplicity with 2d unfolding.
/// \author Mario Krüger <mario.kruger@cern.ch>

#include "PWGLF/DataModel/particleCompositionCorrectionTable.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/TriggerAliases.h"
#include "Common/CCDB/ctpRateFetcher.h"
#include "Common/Core/MetadataHelper.h"
#include "Common/Core/TrackSelection.h"
#include "Common/Core/TrackSelectionDefaults.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <DataFormatsCTP/Configuration.h>
#include <DataFormatsCTP/Scalers.h>
#include <DataFormatsParameters/GRPLHCIFData.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/RawDeviceService.h>
#include <Framework/StaticFor.h>
#include <Framework/runDataProcessing.h>

#include <TAxis.h>
#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <TProfile.h>

#include <fairmq/Device.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <initializer_list>
#include <map>
#include <span>
#include <string>
#include <string_view>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using aod::track::TrackSelectionFlags;

o2::common::core::MetadataHelper metadataInfo; // ao2d metadata (production, pass, anchor) for the qa

//--------------------------------------------------------------------------------------------------
//--------------------------------------------------------------------------------------------------
// Task declaration
//--------------------------------------------------------------------------------------------------
//--------------------------------------------------------------------------------------------------
struct ChargedParticles { // NOLINT(clang-analyzer-optin.performance.Padding): one task instance, member order kept readable
  // bit tests and masks with unsigned operands
  template <typename T>
  static constexpr bool hasBit(T mask, int bit)
  {
    return ((static_cast<uint64_t>(mask) >> static_cast<unsigned>(bit)) & 1u) != 0;
  }
  template <typename T = uint64_t>
  static constexpr T bitOf(int bit)
  {
    return static_cast<T>(uint64_t{1} << static_cast<unsigned>(bit));
  }
  // pcc repetitions: floor(weight) + 1 with probability frac(weight)
  // random number = hash of the particle -> same for all loops, reproducible, independent of processing order
  static uint64_t splitMix64(uint64_t x)
  {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30u)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27u)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31u);
  }
  template <typename P>
  double getParticleUniform(const P& particle) const
  {
    uint64_t hash = seedOffset.value;
    for (const auto& val : {particle.px(), particle.py(), particle.pz(), particle.vx(), particle.vy(), particle.vz()}) {
      hash = splitMix64(hash ^ std::bit_cast<uint32_t>(val));
    }
    hash = splitMix64(hash ^ static_cast<uint32_t>(particle.pdgCode()));
    return std::ldexp(static_cast<double>(hash >> 11u), -53); // uniform in [0, 1)
  }
  template <typename P>
  uint32_t getNRepetitons(float scalingFactor, const P& particle) const
  {
    if (!(scalingFactor > 0.f)) { // also catches nan
      return 0u;
    }
    auto nRepetitions = static_cast<uint32_t>(scalingFactor);
    const double rest = scalingFactor - nRepetitions;
    // hash only needed for fractional weights
    return nRepetitions + ((rest > 0. && getParticleUniform(particle) < rest) ? 1u : 0u);
  }

  HistogramRegistry histos;
  Service<o2::framework::O2DatabasePDG> pdg{};
  Service<o2::ccdb::BasicCCDBManager> ccdb{}; // ctp scalers for the interaction rate
  o2::ctpRateFetcher rateFetcher;

  enum DataRun : int { kRunAuto = 0,
                       kRun2 = 2,
                       kRun3 = 3 };
  Configurable<int> dataRun{"dataRun", kRunAuto, "lhc run of the data: 0 = auto (from ao2d metadata), 2 = run 2 (converted), 3 = run 3"};
  bool isRun3{true}; // from dataRun
  Configurable<std::string> collisionSystem{"collisionSystem", "pp", "collision system (sets multiplicity axes, event selection default and interaction rate source): pp, pPb, pO, OO, NeNe, XeXe, PbPb"};
  int maxMultMeas{100}; // from collisionSystem
  int maxMultTrue{100};
  std::string irSource{"T0VTX"}; // interaction rate estimator (ctp rate fetcher), from collisionSystem
  Configurable<float> etaCut{"etaCut", 0.8f, "eta cut"};
  Configurable<std::string> ptRange{"ptRange", "nominal", "pt window and binning of tracks and particles: nominal (0.15-60), lowPt (0.075-60, low field); n_ch always in 0.15-10"};
  bool countItsOnly{false}; // measured multiplicity also counts its-only tracks (run 3; spectra stay its-tpc), from systMode
  static constexpr float FiducialPtMin = 0.15f;
  static constexpr float FiducialPtMax = 10.f;
  float ptMin{FiducialPtMin}; // from ptRange
  float ptMax{FiducialPtMax};
  bool isInMultWindow(float pt) const { return pt > FiducialPtMin && pt < FiducialPtMax; } // n_ch always in 0.15-10, whatever ptRange
  Configurable<std::string> eventClasses{"eventClasses", "fiducial", "mc event classes, comma separated: fiducial (N_ch > 0, N_ch in 0.15 < pt < 10), inelgt0, triggered (tvx; run 2: v0and, 2010/2011: int1), inel; one subfolder per class"};
  enum EventClass { kFiducial,
                    kINELGT0,
                    kTriggered,
                    kINEL,
                    kNClasses };
  static constexpr std::array<std::string_view, kNClasses> ClassDir = {"fiducial/", "inelgt0/", "triggered/", "inel/"};
  static constexpr std::array<std::string_view, kNClasses> ClassName = {"fiducial", "inelgt0", "triggered", "inel"};
  uint8_t enabledDirs{0}; // output directories in use, one bit per class
  // call f(std::integral_constant<int, dir>) for every output directory in use
  template <typename F>
  void forEachDir(F const& f)
  {
    static_for<0, kNClasses - 1>([&](auto i) {
      constexpr int Dir = i.value;
      if (hasBit(enabledDirs, Dir)) {
        f(std::integral_constant<int, Dir>{});
      }
    });
  }
  // is the current mc event in the class of output directory dir
  bool isInDir(int dir) const { return hasBit(vars.classMask, dir); }
  static constexpr int NStagesMC = 9;
  static constexpr int NLayersITS = 7;
  std::string metaLabel;      // qa: ao2d metadata label
  int lastRunNumber{-1};      // qa: cached run label
  TProfile* rateRun{nullptr}; // qa: interaction rate per run (run 3, nominal)
  bool hasRateInfo{false};    // qa: ccdb objects of the rate fetcher found for the current run
  struct ParticleTracks {
    float pt{0.f};
    int nTracks{0};
    int nCollisions{0};
    int64_t lastCollision{-1};
  };
  std::unordered_map<int64_t, ParticleTracks> tracksPerParticle; // qa: selected tracks per mc particle in the current mc event
  std::string lastRunLabel;
  int phiRunBin{0};           // qa: run bin of phiRun and ptRun (0 = no run label yet)
  int lastEvSelRunNumber{-1}; // qa: run label of the per-run cut flow (all candidates, not only accepted events)
  std::string evSelRunLabel;
  std::string mcRunLabel;                       // qa: run of the current mc collision (per-run efficiencies)
  std::array<double, kNClasses> primGenRunX{};  // qa: x of the run bin of qa/tracks/primGenRun per class, set once per mc collision
  std::array<double, kNClasses> primRecoRunX{}; // qa: same for qa/tracks/primRecoRun, set once per reco collision
  Configurable<std::string> evSelBits{"evSelBits", "auto", "event selection bits on top of sel8 (names as in EventSelectionParams), comma separated; auto = default of the collision system (currently kNoSameBunchPileup for all)"};
  // own dca cuts |dca| < k * sigma(pt), sigma = p0 + p1 / pt^p2 (cm), k fixed for the analysis; run 3: measured
  // resolution; run 2 (converted data): the dca cuts of the central global track selection (dca_xy 0.0105 + 0.035 /
  // pt^1.1, dca_z 2 cm)
  struct DcaPars {
    float p0{0.f};
    float p1{0.f};
    float p2{1.f};
  };
  static constexpr DcaPars DefaultDcaXY{.p0 = 0.0015f, .p1 = 0.005f, .p2 = 1.1f};
  static constexpr DcaPars DefaultDcaZ{.p0 = 0.2f, .p1 = 0.f, .p2 = 1.f};
  static constexpr float NSigmaDcaXY = 7.f; // as in run 2; variations 4, 10
  static constexpr float NSigmaDcaZ = 10.f; // variations 6, 14
  DcaPars dcaCutXY{};                       // cut = p0 + p1 / pt^p2, i.e. k * sigma (from init)
  DcaPars dcaCutZ{};
  // run 3 dca resolution: core width of pp 13.6 tev data (2026, lhc26ac), used for all systems (within 20 % in pp at
  // low field, o-o and pb-pb mc)
  static constexpr DcaPars DcaResRun3XY{.p0 = 0.0006405f, .p1 = 0.002207f, .p2 = 0.950f};
  static constexpr DcaPars DcaResRun3Z{.p0 = 0.0005770f, .p1 = 0.002423f, .p2 = 0.9414f};
  uint64_t evSelMask{0};
  uint64_t evSelMaskDataOnly{0}; // bits required in data only (detector not simulated): run 3 pb-pb kIsBBZAC
  std::vector<int> evSelBitList; // configured bits in the given order (cut-flow)
  std::vector<int> trackCutBits; // single cuts of the track selection mask (track qa)
  bool isNominal{true};          // qa only for the nominal setting
  enum TrackOrigin : int { kOriginPrimary = 0,
                           kOriginPrimaryWrongMatch, // its and tpc part from different particles
                           kOriginPrimaryFakeIts,    // its clusters from other particles
                           kOriginSecondary,
                           kOriginOtherCollision,
                           kOriginOutsideAcceptance,
                           kOriginDuplicate,
                           kOriginNoLabel,
                           NOrigins };
  static constexpr uint16_t McMaskItsTpcMismatch = 1u << 13u; // bits of mcMask
  static constexpr uint16_t McMaskItsLayerMismatch = 0x7Fu;   // bits 0-6: cluster of another particle in its layer 0-6
  static constexpr uint16_t McMaskFakeLabel = 1u << 15u;      // fake label of the outermost detector: its for its-only tracks (tof if matched)
  static constexpr int NPullClasses = 4;
  static constexpr int NPullBins = 2 * NPullClasses; // negative and positive charge
  static constexpr std::array<const char*, NPullClasses> PullClassLabels{"no mismatch flag", "its-tpc mismatch", "its cluster of another particle", "fake label"};
  static constexpr std::array<const char*, NOrigins> OriginLabels{"primary", "primary, wrong match", "primary, fake its clusters", "secondary", "other collision", "outside acceptance", "duplicate", "no label"};
  Configurable<uint32_t> seedOffset{"seedOffset", 0, "offset for the (deterministic) random numbers of the particle composition correction"};

  // systematic variations: one entry per varied cut; systMode numbers them, per run (tables below)
  enum class Syst { Nominal,
                    ItsChi2Down,
                    ItsChi2Up,
                    TpcChi2Down,             // 3 (nominal 4)
                    TpcChi2Up,               // 5
                    CrossedRowsOverFindDown, // 0.7 (nominal 0.8)
                    CrossedRowsOverFindUp,   // 0.9
                    SharedClsFrac,           // shared / found tpc clusters < 0.4 (nominal: no cut)
                    DcaXyDown,               // 4 sigma (nominal 7)
                    DcaXyUp,                 // 10 sigma
                    DcaZDown,                // 6 sigma (nominal 10)
                    DcaZUp,                  // 14 sigma
                    NoItsHit,                // no its hit required
                    ItsLayer0,               // hit in its layer 0 (nominal: one hit in layers 0-2)
                    CrossedRowsDown,         // 60 (nominal 70)
                    CrossedRowsUp,           // 80
                    PccDown,
                    PccUp,
                    VtxZDown,            // |z| < 7 cm (reco and true vertex)
                    NoCollInRof,         // + kNoCollInRofStandard
                    NoCollInTimeRange,   // + kNoCollInTimeRangeStandard
                    WithSameBunchPileup, // without kNoSameBunchPileup
                    MultItsTpc };        // measured multiplicity from its-tpc tracks only
  using SystNumber = std::pair<uint32_t, Syst>;
  static constexpr uint32_t SystNominal = 100;
  // run 2 (converted data): numbering of the run 2 analysis (unfolding framework); 116-117 are tpc crossed rows
  // (run 2: geometric length cut); 108-110, 118-119 do not exist here
  static constexpr auto SystRun2 = std::to_array<SystNumber>({{SystNominal, Syst::Nominal},
                                                              {101, Syst::ItsChi2Down},
                                                              {102, Syst::ItsChi2Up},
                                                              {103, Syst::TpcChi2Down},
                                                              {104, Syst::TpcChi2Up},
                                                              {105, Syst::CrossedRowsOverFindDown},
                                                              {106, Syst::CrossedRowsOverFindUp},
                                                              {107, Syst::SharedClsFrac},
                                                              {111, Syst::DcaXyDown},
                                                              {112, Syst::DcaXyUp},
                                                              {113, Syst::DcaZDown},
                                                              {114, Syst::DcaZUp},
                                                              {115, Syst::NoItsHit},
                                                              {116, Syst::CrossedRowsDown},
                                                              {117, Syst::CrossedRowsUp},
                                                              {120, Syst::PccDown},
                                                              {121, Syst::PccUp}});
  // run 3: own consecutive numbering (tighter setting first)
  static constexpr auto SystRun3 = std::to_array<SystNumber>({{SystNominal, Syst::Nominal},
                                                              {201, Syst::TpcChi2Down},
                                                              {202, Syst::TpcChi2Up},
                                                              {203, Syst::CrossedRowsUp},
                                                              {204, Syst::CrossedRowsDown},
                                                              {205, Syst::SharedClsFrac},
                                                              {206, Syst::ItsLayer0},
                                                              {207, Syst::DcaXyDown},
                                                              {208, Syst::DcaXyUp},
                                                              {209, Syst::DcaZDown},
                                                              {210, Syst::DcaZUp},
                                                              {211, Syst::VtxZDown},
                                                              {212, Syst::NoCollInRof},
                                                              {213, Syst::NoCollInTimeRange},
                                                              {214, Syst::WithSameBunchPileup},
                                                              {215, Syst::MultItsTpc},
                                                              {216, Syst::PccDown},
                                                              {217, Syst::PccUp}});
  Configurable<uint32_t> systMode{"systMode", uint32_t{SystNominal}, "variation for systematic uncertainties: run 2 100-107, 111-117, 120-121; run 3 100, 201-217"};
  Syst syst{Syst::Nominal};                                               // from systMode and the run
  float vtxZCut() const { return (syst == Syst::VtxZDown) ? 7.f : 10.f; } // cm, applied |z| cut (reco and true vertex): nominal 10, variation 7
  uint16_t trackSelMask{TrackSelectionFlags::kGlobalTrackWoPtEta};        // track selection bitmask (without cut that is being varied)
  uint16_t cutVarFlag{0};
  bool isCutVar{false}; // a single cut is varied (checked with trackSel)
  TrackSelection trackSel;
  TrackSelection::TrackCuts trackSelFlag{};
  static bool isINT1Period(int runNumber)
  {
    // int1 trigger (spd or v0a or v0c) in 2010 and part of 2011: run ranges as in the event selection
    return runNumber <= 136377 || (runNumber >= 144871 && runNumber <= 159582); // o2-linter: disable=magic-number (int1 run ranges)
  }

  // helper struct to store transient properties
  struct VarContainer {
    uint32_t multMeas{0u};
    uint32_t multTrue{0u};
    bool isAcceptedEvent{false};
    uint8_t classMask{0};      // mc event classes the event belongs to (each with good true z)
    bool isGoodZPosMC{false};  // true vertex within |z| cut
    bool isTriggeredMC{false}; // tvx in the bc of the mc collision
    bool isReadOutMC{false};   // bc of the mc collision away from the time frame borders (run 3), as in sel8
    bool isINELGT0EventMC{false};
    bool isChargedPrimary{false};
    uint32_t nRepetitions{1u};
    int64_t mcCollisionIndex{-1}; // current mc collision
    float centFT0C{-1.f};         // ft0c centrality (%), only with processData
    float centFT0M{-1.f};         // ft0m centrality (%), only with processData
    float evtWeightMC{1.f};       // generator weight of the mc collision (e.g. angantyr: impact parameter sampling)
  };
  VarContainer vars;

  void init(InitContext& ic);

  template <typename P>
  bool initParticle(const P& particle);

  template <typename T>
  bool initTrack(const T& track);

  template <bool IS_MC, typename P, typename T>
  uint32_t getTrackRepetitions(const T& track, bool& isValidParticle);

  template <bool IS_MC, typename P = aod::McParticles, typename C, typename T>
  void initEvent(const C& collision, const T& tracks);

  template <typename C, typename P>
  void initEventMC(const C& collision, const P& particles);

  template <bool IS_MC, typename P = aod::McParticles, typename T>
  void processMeas(const T& tracks, bool isRepresentative = true);
  template <bool IS_MC, typename P, typename T>
  void fillItsOnlyQA(const T& tracks);
  template <typename P, typename T>
  void fillOriginQA(const T& tracks);
  template <typename T>
  bool isItsOnlyCandidate(const T& track, bool applyDcaCuts = true);
  template <typename T>
  bool isItsOnlyTrack(const T& track, bool applyDcaCuts = true);
  template <typename T>
  bool passesDcaXY(const T& track) const;
  template <typename T>
  bool passesDcaZ(const T& track) const;
  static bool isTpcCut(TrackSelection::TrackCuts cut)
  {
    return cut == TrackSelection::TrackCuts::kTPCNCls || cut == TrackSelection::TrackCuts::kTPCCrossedRows || cut == TrackSelection::TrackCuts::kTPCCrossedRowsOverNCls || cut == TrackSelection::TrackCuts::kTPCChi2NDF || cut == TrackSelection::TrackCuts::kTPCRefit || cut == TrackSelection::TrackCuts::kTPCFracSharedCls;
  }

  template <typename P>
  void processTrue(const P& particles);

  template <typename T>
  void fillTrackQA(const T& track);

  template <typename T>
  void fillTrackCutQA(const T& track);

  template <bool IS_MC, typename C>
  void fillEvSelQA(const C& collision, aod::FT0s const& ft0s, bool isRepresentative = false);
  template <typename C>
  bool isRun2Triggered(const C& collision, int runNumber);
  template <typename C>
  bool isRun2PhysicsSelected(const C& collision, int runNumber);
  template <typename C>
  bool isRun2Selected(const C& collision, int runNumber)
  {
    return isRun2Triggered(collision, runNumber) && isRun2PhysicsSelected(collision, runNumber);
  }
  bool hasCtpRateInfo(uint64_t timestamp, int runNumber);

  using CollisionTableData = soa::Join<aod::Collisions, aod::EvSels>;
  using TrackTableData = soa::Join<aod::FullTracks, aod::TracksCov, aod::TracksDCA, aod::TrackSelection>;
  void processDatanoCent(CollisionTableData::iterator const& collision, TrackTableData const& tracks, aod::FT0s const& ft0s, aod::BCsWithTimestamps const&);
  PROCESS_SWITCH(ChargedParticles, processDatanoCent, "process data without centrality (run 2, or without the centrality producer)", false);

  // data with the centrality tables (run 3, needs the centrality producer)
  using CollisionTableDataCent = soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Cs, aod::CentFT0Ms>;
  void processData(CollisionTableDataCent::iterator const& collision, TrackTableData const& tracks, aod::FT0s const& ft0s, aod::BCsWithTimestamps const&);
  PROCESS_SWITCH(ChargedParticles, processData, "process data with ft0c and ft0m centrality (run 3, needs the centrality producer)", false);

  using CollisionTableMCTrue = aod::McCollisions;
  using CollisionTableMC = soa::SmallGroups<soa::Join<aod::McCollisionLabels, aod::Collisions, aod::EvSels>>;
  using TrackTableMC = soa::Join<aod::FullTracks, aod::TracksCov, aod::TracksDCA, aod::TrackSelection, aod::McTrackLabels>;
  using ParticleTableMC = soa::Join<aod::McParticles, aod::ParticleCompositionCorrection>;
  using BCsWithSel = soa::Join<aod::BCs, aod::BcSels, aod::Timestamps>; // trigger info of the mc collision's bc; timestamp for the interaction rate
  Preslice<TrackTableMC> perCollision = aod::track::collisionId;
  template <typename P>
  void processMCImpl(CollisionTableMCTrue::iterator const& mcCollision, TrackTableMC const& tracks, CollisionTableMC const& collisions, P const& particles, aod::FT0s const& ft0s);

  void processMC(CollisionTableMCTrue::iterator const& mcCollision, TrackTableMC const& tracks, CollisionTableMC const& collisions, ParticleTableMC const& particles, BCsWithSel const&, aod::FT0s const& ft0s);
  PROCESS_SWITCH(ChargedParticles, processMC, "process mc", true);

  // mc without pcc: no pcc table subscribed, pcc producer not needed
  void processMCnoPCC(CollisionTableMCTrue::iterator const& mcCollision, TrackTableMC const& tracks, CollisionTableMC const& collisions, aod::McParticles const& particles, BCsWithSel const&, aod::FT0s const& ft0s);
  PROCESS_SWITCH(ChargedParticles, processMCnoPCC, "process mc without particle composition correction", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  metadataInfo.initMetadata(cfgc);
  return WorkflowSpec{adaptAnalysisTask<ChargedParticles>(cfgc)};
}

//--------------------------------------------------------------------------------------------------
//--------------------------------------------------------------------------------------------------
// Task implementation
//--------------------------------------------------------------------------------------------------
//--------------------------------------------------------------------------------------------------

//**************************************************************************************************
/**
 * Initialise the task and add histograms.
 */
//**************************************************************************************************
void ChargedParticles::init(InitContext& ic)
{
  if (static_cast<int>(doprocessDatanoCent.value) + static_cast<int>(doprocessData.value) + static_cast<int>(doprocessMC.value) + static_cast<int>(doprocessMCnoPCC.value) != 1) {
    LOGP(fatal, "enable exactly one of processDatanoCent, processData, processMC, processMCnoPCC");
  }

  // lhc run: from the ao2d metadata unless set explicitly; a contradiction stops the task
  int runFromMetadata = kRunAuto;
  if (metadataInfo.isInitialized()) {
    const std::string run = metadataInfo.get("Run");
    if (run == "2" || run == "3") {
      runFromMetadata = std::stoi(run);
    }
  }
  if (dataRun != kRunAuto && dataRun != kRun2 && dataRun != kRun3) {
    LOGP(fatal, "invalid dataRun {} (0 = auto, 2, 3)", dataRun.value);
  }
  if (dataRun == kRunAuto && runFromMetadata == kRunAuto) {
    LOGP(fatal, "dataRun = 0 (auto) but the ao2d metadata has no run: set dataRun to 2 or 3");
  }
  if (dataRun != kRunAuto && runFromMetadata != kRunAuto && dataRun != runFromMetadata) {
    LOGP(fatal, "dataRun {} contradicts the ao2d metadata (run {})", dataRun.value, runFromMetadata);
  }
  isRun3 = ((dataRun != kRunAuto) ? dataRun.value : runFromMetadata) == kRun3;
  LOGP(info, "data from run {} ({})", isRun3 ? 3 : 2, (dataRun != kRunAuto) ? "dataRun" : "ao2d metadata");
  const std::span<const SystNumber> systTable = isRun3 ? std::span<const SystNumber>(SystRun3) : std::span<const SystNumber>(SystRun2);
  const auto systEntry = std::find_if(systTable.begin(), systTable.end(), [&](const SystNumber& e) { return e.first == systMode.value; });
  if (systEntry == systTable.end()) {
    std::string valid;
    for (const auto& e : systTable) {
      valid += (valid.empty() ? "" : ", ") + std::to_string(e.first);
    }
    LOGP(fatal, "systMode {} does not exist for run {} data (valid: {})", systMode.value, isRun3 ? 3 : 2, valid);
  } else {
    syst = systEntry->second;
  }
  if (!isRun3 && evSelBits.value != "auto") {
    LOGP(fatal, "evSelBits '{}' is not applied to run 2 data (run 2 uses sel7 and kINT7): keep evSelBits = auto", evSelBits.value);
  }

  // collision system: multiplicity axis ranges (measured, true) and default event selection
  // pp, p-pb: as in run 2; p-o, o-o, ne-ne: cover the 2025 data; pb-pb, xe-xe: extended to cover central pb-pb collisions at 5.36 tev
  // event selection default: kNoSameBunchPileup for all systems; run 3 pb-pb data in addition both zn (below)
  std::string evSelBitsDefault = "kNoSameBunchPileup";
  if (collisionSystem.value == "pp") {
    maxMultMeas = 100;
    maxMultTrue = 100;
  } else if (collisionSystem.value == "pPb") {
    maxMultMeas = 200;
    maxMultTrue = 200;
  } else if (collisionSystem.value == "pO") {
    maxMultMeas = 300;
    maxMultTrue = 350;
  } else if (collisionSystem.value == "OO" || collisionSystem.value == "NeNe") {
    maxMultMeas = 400;
    maxMultTrue = 600;
  } else if (collisionSystem.value == "XeXe" || collisionSystem.value == "PbPb") {
    maxMultMeas = 4000;
    maxMultTrue = 5000;
  } else {
    LOGP(fatal, "unknown collisionSystem '{}' (pp, pPb, pO, OO, NeNe, XeXe, PbPb)", collisionSystem.value);
  }
  irSource = (collisionSystem.value == "PbPb") ? "ZNC hadronic" : "T0VTX";

  // event classes: one subfolder per class
  int nClasses = 0;
  uint8_t classes = 0;
  for (size_t start = 0; start < eventClasses.value.size();) {
    size_t end = eventClasses.value.find(',', start);
    if (end == std::string::npos) {
      end = eventClasses.value.size();
    }
    std::string name = eventClasses.value.substr(start, end - start);
    name.erase(0, name.find_first_not_of(' '));
    name.erase(name.find_last_not_of(' ') + 1);
    start = end + 1;
    int cls = -1;
    for (int c = 0; c < kNClasses; ++c) {
      if (name == ClassName[c]) {
        cls = c;
      }
    }
    if (cls < 0 || hasBit(classes, cls)) {
      LOGP(fatal, "unknown or duplicate event class '{}' in eventClasses (fiducial, inelgt0, triggered, inel)", name);
    }
    classes |= bitOf<uint8_t>(cls);
    ++nClasses;
  }
  if (nClasses == 0) {
    LOGP(fatal, "no event class given in eventClasses");
  }
  enabledDirs = classes;

  // event selection bits required on top of sel8
  std::string bits = (evSelBits.value == "auto") ? evSelBitsDefault : evSelBits.value;
  if (!isRun3) {
    bits.clear(); // run 2: sel7 (sel1) instead of sel8 and bits
  }
  for (size_t start = 0; start < bits.size();) {
    size_t end = bits.find(',', start);
    if (end == std::string::npos) {
      end = bits.size();
    }
    std::string name = bits.substr(start, end - start);
    name.erase(0, name.find_first_not_of(' '));
    name.erase(name.find_last_not_of(' ') + 1);
    start = end + 1;
    if (name.empty()) {
      continue;
    }
    int bit = -1;
    for (int i = 0; i < aod::evsel::kNsel; ++i) {
      if (name == aod::evsel::selectionLabels[i]) {
        bit = i;
      }
    }
    if (bit < 0) {
      LOGP(fatal, "unknown event selection bit '{}' in evSelBits", name);
    }
    evSelMask |= bitOf(bit);
    evSelBitList.push_back(bit);
  }
  // run 3 pb-pb: both zn in time, as zdctime in the run 2 physics selection (part of kINT7): removes electromagnetic
  // and other non-hadronic events; data only, the mc has no zdc (efficiency taken as 1, as in run 2)
  if (isRun3 && collisionSystem.value == "PbPb") {
    const int bit = aod::evsel::kIsBBZAC;
    if (hasBit(evSelMask, bit)) {
      LOGP(fatal, "evSelBits: {} is applied to pb-pb data by default (data only); in evSelBits it would reject every mc event", aod::evsel::selectionLabels[bit]);
    }
    evSelMaskDataOnly |= bitOf(bit);
    evSelBitList.push_back(bit);
  }
  // event selection variations: one more bit on top of the configured ones
  if (syst == Syst::NoCollInRof || syst == Syst::NoCollInTimeRange) {
    const int bit = (syst == Syst::NoCollInRof) ? aod::evsel::kNoCollInRofStandard : aod::evsel::kNoCollInTimeRangeStandard;
    if (hasBit(evSelMask, bit)) {
      LOGP(fatal, "systMode {}: {} is already in evSelBits (variation would equal nominal)", systMode.value, aod::evsel::selectionLabels[bit]);
    }
    evSelMask |= bitOf(bit);
    evSelBitList.push_back(bit);
  }
  // event selection variation: kNoSameBunchPileup dropped
  if (syst == Syst::WithSameBunchPileup) {
    const int bit = aod::evsel::kNoSameBunchPileup;
    if (!hasBit(evSelMask, bit)) {
      LOGP(fatal, "systMode {}: {} is not in evSelBits (variation would equal nominal)", systMode.value, aod::evsel::selectionLabels[bit]);
    }
    evSelMask &= ~bitOf(bit);
    std::erase(evSelBitList, bit);
  }

  std::vector<double> ptBinEdges = {0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75,
                                    0.8, 0.85, 0.9, 0.95, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9,
                                    2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.4, 3.6, 3.8, 4.0, 4.5, 5.0, 5.5,
                                    6.0, 6.5, 7.0, 8.0, 9.0, 10.0, 12.0, 14.0, 16.0, 20.0, 30.0, 40.0, 50.0, 60.0};
  // pt window = first and last edge
  if (ptRange.value == "lowPt") {
    ptBinEdges.insert(ptBinEdges.begin(), {0.075, 0.1, 0.125});
  } else if (ptRange.value != "nominal") {
    LOGP(fatal, "unknown ptRange '{}' (nominal, lowPt)", ptRange.value);
  }
  ptMin = ptBinEdges.front();
  ptMax = ptBinEdges.back();

  // relative pt resolution (qa): logarithmic bins, 6 % wide, from 1e-4 to 1
  constexpr int NRelResBins = 160;
  constexpr double RelResLog10Min = -4.;
  constexpr double RelResLog10Max = 0.;
  std::vector<double> relResEdges;
  for (int i = 0; i <= NRelResBins; ++i) {
    relResEdges.push_back(std::pow(10., RelResLog10Min + (RelResLog10Max - RelResLog10Min) * i / NRelResBins));
  }

  const AxisSpec ptMeasAxis{ptBinEdges, "#it{p}^{ meas}_{T} (GeV/#it{c})", "pt_meas"};

  const int nBinsMultMeas = maxMultMeas + 1;
  const AxisSpec multMeasAxis = {nBinsMultMeas, -0.5, nBinsMultMeas - 0.5, "#it{N}^{ meas}_{ch}", "mult_meas"};

  histos.add("multDist_evt_meas", "", kTH1D, {multMeasAxis});               // measured event distribution (contains contamination from events not in specified class or with wrong vertex position)
  histos.add("multPtSpec_trk_meas", "", kTH2D, {multMeasAxis, ptMeasAxis}); // measured tracks (contains contamination from secondary particles, particles smeared into acceptance and tracks originating from background events as defined above )
  if (isRun3) {
    histos.add("multPtSpec_trkItsOnly_meas", "", kTH2D, {multMeasAxis, ptMeasAxis}); // its-only tracks selected as in the multiplicity estimator, pt below 10 (down to 0.075 with lowPt); with multPtSpec_trk_meas: its-tpc matched fraction
  }

  if (doprocessData) {
    if (!isRun3) {
      LOGP(fatal, "processData uses the run 3 ft0 centrality: use processDatanoCent for run 2 data");
    }
    // centrality bins: 0.01 % up to 0.1 %, 0.1 % up to 1 %, then 1 % (narrow top classes can be merged offline, not split)
    constexpr int NSteps = 10;         // steps per segment below 1 %
    constexpr double FineStep = 0.01;  // %, up to 0.1 %
    constexpr double MediumStep = 0.1; // %, up to 1 %
    constexpr int MaxCentrality = 100; // %, 1 % steps above 1 %
    std::vector<double> centEdges;
    centEdges.reserve(2 * NSteps - 1 + MaxCentrality);
    for (int i = 0; i < NSteps; ++i) {
      centEdges.push_back(FineStep * i);
    }
    for (int i = 1; i < NSteps; ++i) {
      centEdges.push_back(MediumStep * i);
    }
    for (int i = 1; i <= MaxCentrality; ++i) {
      centEdges.push_back(i);
    }
    const AxisSpec centFT0CAxis{centEdges, "FT0C centrality (%)", "cent_ft0c"};
    const AxisSpec centFT0MAxis{centEdges, "FT0M centrality (%)", "cent_ft0m"};
    histos.add("centFT0CMult_evt_meas", "", kTH2D, {centFT0CAxis, multMeasAxis}); // measured events; overflow: no centrality calibration
    histos.add("centFT0MMult_evt_meas", "", kTH2D, {centFT0MAxis, multMeasAxis});
    histos.add("centFT0CFT0M_evt_meas", "", kTH2D, {centFT0CAxis, centFT0MAxis}); // measured events: the two estimators against each other
    histos.add("centFT0CPtSpec_trk_meas", "", kTH2D, {centFT0CAxis, ptMeasAxis}); // measured tracks
    histos.add("centFT0MPtSpec_trk_meas", "", kTH2D, {centFT0MAxis, ptMeasAxis});
  }

  // event selection qa: each evsel bit separately on top of sel8 (run 2: kINT7 and sel7) (data vs mc rejection vs multiplicity)
  isNominal = (syst == Syst::Nominal);
  const AxisSpec bitAxis{aod::evsel::kNsel + 2, -0.5, static_cast<double>(aod::evsel::kNsel) + 1.5, "", "evsel_bit"};
  const int nStages = static_cast<int>(evSelBitList.size()) + (isRun3 ? 3 : 4); // all, (run 2: kINT7,) sel8 (run 2: sel7), bits (cumulative), |z|
  if (isNominal) {
    histos.add("QA/events/multMeasBits", "", kTH2D, {multMeasAxis, bitAxis});
    if (isRun3) {
      // tvx share of all reconstructed collisions vs multiplicity, before sel8 (data vs mc trigger efficiency)
      auto multMeasTVX = histos.add<TH2>("QA/events/multMeasTVX", "", kTH2D, {multMeasAxis, {3, -0.5, 2.5}});
      multMeasTVX->GetYaxis()->SetBinLabel(1, "|z| < maxVtxZ");
      multMeasTVX->GetYaxis()->SetBinLabel(2, "no tf/its-rof border");
      multMeasTVX->GetYaxis()->SetBinLabel(3, "tvx");
      histos.add("QA/events/dzFT0PV", "", kTH2D, {multMeasAxis, {100, -5., 5., "#it{z}_{FT0} #minus #it{z}_{PV} (cm)"}});
    }
    histos.add("QA/events/zVtxMeas", "", kTH1D, {{61, -30.5, 30.5, "#it{V}^{ meas}_{z} (cm)"}});
    histos.add("QA/events/eventSelection", "", kTH1D, {{nStages, -0.5, nStages - 0.5}});
    histos.add("QA/events/eventSelectionRun", "", kTH2D, {{512, 0., 512.}, {nStages, -0.5, nStages - 0.5}}); // run axis labelled as runStatistics
    histos.add("QA/events/runStatistics", "", kTH1D, {{512, 0., 512.}});
    if (isRun3) {
      rateRun = histos.add<TProfile>("QA/events/rateRun", "", kTProfile, {{512, 0., 512.}}).get(); // mean interaction rate (khz) of accepted events per run; run axis labelled as runStatistics
    }
    histos.add("QA/events/metaInfo", "", kTH1D, {{4, 0., 4.}});
    // track qa (selected tracks in selected events), run 2 names and binning (7 its layers, run 3 dca cut ranges)
    histos.add("QA/tracks/signed1Pt", "", kTH1D, {{4000, -8., 8., "q/#it{p}_{T}"}});
    histos.add("QA/tracks/signed1PtPhi", "", kTH2D, {{200, -0.25, 0.25, "q/#it{p}_{T}"}, {72, 0., o2::constants::math::TwoPI, "#phi (rad)"}}); // pt > 4 gev/c, 4 bins per tpc sector
    histos.add("QA/tracks/eta", "", kTH1D, {{180, -0.9, 0.9, "#eta"}});
    histos.add("QA/tracks/phi", "", kTH1D, {{180, 0., o2::constants::math::TwoPI, "#phi (rad)"}});
    histos.add("QA/tracks/etaPhi", "", kTH2D, {{16, -0.8, 0.8, "#eta"}, {180, 0., o2::constants::math::TwoPI, "#phi (rad)"}}); // acceptance holes: tpc (phi stripes) vs its (eta-phi patches)
    histos.add("QA/tracks/phiRun", "", kTH2D, {{180, 0., o2::constants::math::TwoPI, "#phi (rad)"}, {512, 0., 512.}});         // run axis labelled as runStatistics
    histos.add("QA/tracks/ptRun", "", kTH2D, {ptMeasAxis, {512, 0., 512.}});                                                   // run axis labelled as runStatistics
    histos.add("QA/tracks/itsNCls", "", kTH1D, {{8, -0.5, 7.5, "# clusters ITS"}});
    histos.add("QA/tracks/itsNClsVsPt", "", kTH2D, {ptMeasAxis, {8, -0.5, 7.5, "# clusters ITS"}});
    histos.add("QA/tracks/itsHits", "", kTH1D, {{7, -0.5, 6.5, "layer ITS"}});
    histos.add("QA/tracks/itsChi2NCl", "", kTH1D, {{100, 0., 40., "chi2 per cluster ITS"}});
    histos.add("QA/tracks/itsChi2NClVsPt", "", kTH2D, {ptMeasAxis, {100, 0., 40., "chi2 per cluster ITS"}});
    histos.add("QA/tracks/tpcNClsFindable", "", kTH1D, {{165, -0.5, 164.5, "# findable clusters TPC"}});
    histos.add("QA/tracks/tpcNClsFound", "", kTH1D, {{165, -0.5, 164.5, "# clusters TPC"}});
    histos.add("QA/tracks/tpcNClsFoundVsPt", "", kTH2D, {ptMeasAxis, {165, -0.5, 164.5, "# clusters TPC"}});
    histos.add("QA/tracks/tpcCrossedRows", "", kTH1D, {{165, -0.5, 164.5, "# crossed rows TPC"}});
    histos.add("QA/tracks/tpcCrossedRowsVsPt", "", kTH2D, {ptMeasAxis, {165, -0.5, 164.5, "# crossed rows TPC"}});
    histos.add("QA/tracks/tpcCrossedRowsOverFindableCls", "", kTH1D, {{90, 0.7, 1.6, "crossed rows / findable clusters TPC"}});
    histos.add("QA/tracks/tpcCrossedRowsOverFindableClsVsPt", "", kTH2D, {ptMeasAxis, {90, 0.7, 1.6, "crossed rows / findable clusters TPC"}});
    histos.add("QA/tracks/tpcFractionSharedCls", "", kTH2D, {ptMeasAxis, {51, 0., 1.02, "fraction of shared clusters TPC"}});
    histos.add("QA/tracks/tpcChi2NCl", "", kTH1D, {{100, 0., 10., "chi2 / cluster TPC"}});
    histos.add("QA/tracks/tpcChi2NClVsPt", "", kTH2D, {ptMeasAxis, {100, 0., 10., "chi2 / cluster TPC"}});
    histos.add("QA/tracks/sigmaPt", "", kTH2D, {ptMeasAxis, {relResEdges, "#sigma(#it{p}^{ meas}_{T}) / #it{p}^{ meas}_{T}"}});
    // one dca axis for all dca qa: a bin centred at 0, fine in the core (resolution down to ~10 um at high pt), coarse
    // in the tails; segments of {bin width (cm), bins per side}, each width 5x the previous and every boundary on the
    // coarser grids, so RebinY(5) and RebinY(25) give the next levels (pure, centred at 0)
    const std::vector<double> dcaEdges = [](double centralWidth, std::initializer_list<std::pair<double, int>> segments) {
      std::vector<double> edges{centralWidth / 2.};
      for (const auto& [width, nBins] : segments) {
        const double inner = edges.back();
        for (int j = 1; j <= nBins; ++j) {
          edges.push_back(inner + j * width);
        }
      }
      std::vector<double> all;
      for (auto it = edges.rbegin(); it != edges.rend(); ++it) {
        all.push_back(-*it);
      }
      all.insert(all.end(), edges.begin(), edges.end());
      return all;
    }(0.00025, {{0.00025, 62}, {0.00125, 75}, {0.00625, 75}, {0.03125, 100}, {0.15625, 50}}); // 2.5 um to 1.5625 mm, 725 bins in +-11.5 cm
    const AxisSpec dcaXYAxis{dcaEdges, "dca XY (cm)"};
    const AxisSpec dcaZAxis{dcaEdges, "dca Z (cm)"};
    histos.add("QA/tracks/dcaXY", "", kTH2D, {ptMeasAxis, dcaXYAxis});
    histos.add("QA/tracks/dcaZ", "", kTH2D, {ptMeasAxis, dcaZAxis});
    // track cut qa: n-1 and cumulative per single cut of the selection mask, n-1 dca distributions (no dca cut)
    // (nominal only, so the mask does not contain a varied cut yet)
    for (int i = 0; i < static_cast<int>(TrackSelection::TrackCuts::kNCuts); ++i) {
      if (hasBit(trackSelMask, i)) {
        trackCutBits.push_back(i);
      }
    }
    const int nCutBins = 2 * static_cast<int>(trackCutBits.size()) + 3;
    histos.add("QA/tracks/trackCuts", "", kTH2D, {ptMeasAxis, {nCutBins, -0.5, nCutBins - 0.5}});
    histos.add("QA/tracks/dcaXYnm1", "", kTH2D, {ptMeasAxis, dcaXYAxis});
    histos.add("QA/tracks/dcaZnm1", "", kTH2D, {ptMeasAxis, dcaZAxis});
    if (isRun3) { // its-only tracks of the multiplicity estimator
      histos.add("QA/itsOnly/pt", "", kTH1D, {ptMeasAxis});
      histos.add("QA/itsOnly/ptRun", "", kTH2D, {ptMeasAxis, {512, 0., 512.}}); // run axis labelled as runStatistics
      histos.add("QA/itsOnly/etaPhi", "", kTH2D, {{16, -0.8, 0.8, "#eta"}, {180, 0., o2::constants::math::TwoPI, "#phi (rad)"}});
      histos.add("QA/itsOnly/dcaXYnm1", "", kTH2D, {ptMeasAxis, dcaXYAxis}); // no dca cuts
      histos.add("QA/itsOnly/dcaZnm1", "", kTH2D, {ptMeasAxis, dcaZAxis});   // no dca cuts
    }
  }

  if (doprocessMC || doprocessMCnoPCC) {

    const AxisSpec ptTrueAxis{ptBinEdges, "#it{p}_{T} (GeV/c)", "pt_true"};

    const int nBinsMultTrue = maxMultTrue + 1;
    const AxisSpec multTrueAxis = {nBinsMultTrue, -0.5, nBinsMultTrue - 0.5, "#it{N}_{ch}", "mult_true"};
    // per-run qa: unit bins up to n_ch = 100, then about 50 equal bins (keeps the 512-run histograms small in pb-pb)
    constexpr int MaxUnitBinsRun = 100;
    constexpr int NCoarseBinsRun = 50;
    std::vector<double> runMultEdges;
    for (int i = 0; i <= std::min(maxMultTrue, MaxUnitBinsRun) + 1; ++i) {
      runMultEdges.push_back(i - 0.5);
    }
    if (maxMultTrue > MaxUnitBinsRun) {
      const int step = (maxMultTrue - MaxUnitBinsRun + NCoarseBinsRun - 1) / NCoarseBinsRun;
      while (runMultEdges.back() < maxMultTrue + 0.5) {
        runMultEdges.push_back(runMultEdges.back() + step);
      }
    }
    const AxisSpec runMultTrueAxis{runMultEdges, "#it{N}_{ch}", "mult_true_run"};

    histos.add("collision_ambiguity", "", kTH1D, {{6, -0.5, 5.5, "reco collisions per true collision"}}); // log the number of collisions that were reconstructed for a MC collision
    histos.add("track_ambiguity", "", kTH1D, {{6, 0.5, 6.5, "reco tracks per true particle"}});           // log the number of tracks that were reconstructed for a MC particle

    if (isNominal) {
      histos.add("QA/events/zVtxGen", "", kTH1D, {{61, -30.5, 30.5, "#it{V}_{z} (cm)"}});
      histos.add("QA/tracks/tracksPerParticle", "", kTH2D, {ptTrueAxis, {6, 0.5, 6.5, "selected tracks per particle"}});
      histos.add("QA/tracks/collisionsPerParticle", "", kTH2D, {ptTrueAxis, {4, 0.5, 4.5, "reco collisions per particle"}});
      // curvature pull of primaries: is sigma(1/pt) of the track the spread of its true residual; per charge and mc mismatch flag
      auto pull1Pt = histos.add<TH3>("QA/tracks/pull1Pt", "", kTH3D, {ptTrueAxis, {200, -10., 10., "(1/#it{p}^{ meas}_{T} #minus 1/#it{p}_{T}) / #sigma(1/#it{p}^{ meas}_{T})"}, {NPullBins, -0.5, NPullBins - 0.5}});
      for (int i = 0; i < NPullBins; ++i) {
        pull1Pt->GetZaxis()->SetBinLabel(i + 1, (std::string(i < NPullClasses ? "negative, " : "positive, ") + PullClassLabels[i % NPullClasses]).c_str());
      }
      if (isRun3) {
        histos.add("QA/itsOnly/deltaPt", "", kTH2D, {ptMeasAxis, {200, -1., 1., "(#it{p}^{ meas}_{T} #minus #it{p}_{T}) / #it{p}^{ meas}_{T}"}}); // primaries
        // mc origin of the tracks counted as measured multiplicity, its-tpc and its-only separately
        constexpr int NCountedTypes = 2; // its-tpc, its-only
        constexpr int NTrackTypes = 3;   // in addition: its-only tracks failing only the dca cuts (pt only)
        auto multOrigin = histos.add<TH2>("QA/tracks/multMeasOrigin", "", kTH2D, {multMeasAxis, {NCountedTypes * NOrigins, -0.5, NCountedTypes * NOrigins - 0.5}});
        auto ptOrigin = histos.add<TH2>("QA/tracks/ptOrigin", "", kTH2D, {ptMeasAxis, {NTrackTypes * NOrigins, -0.5, NTrackTypes * NOrigins - 0.5}});
        const std::array<const char*, NTrackTypes> trackTypes{"its-tpc ", "its-only ", "its-only fails dca "};
        for (int i = 0; i < NTrackTypes * NOrigins; ++i) {
          const std::string label = std::string(trackTypes[i / NOrigins]) + OriginLabels[i % NOrigins];
          if (i < NCountedTypes * NOrigins) {
            multOrigin->GetYaxis()->SetBinLabel(i + 1, label.c_str());
          }
          ptOrigin->GetYaxis()->SetBinLabel(i + 1, label.c_str());
        }
      }
    }
    // class-dependent histograms: one subfolder per class
    for (int d = 0; d < kNClasses; ++d) {
      if (!hasBit(enabledDirs, d)) {
        continue;
      }
      const std::string dir(ClassDir[d]);
      histos.add((dir + "multDist_evt_gen").c_str(), "", kTH1D, {multTrueAxis});                        // generated event distribution  (from events within specified class and with proper vertex position)
      histos.add((dir + "multDist_evt_gen_trig").c_str(), "", kTH1D, {multTrueAxis});                   // generated event distribution (from events within specified class and with proper vertex position) that in addition fulfils the trigger condition [to disentangle trigger eff from reco eff ]
      histos.add((dir + "multDist_evt_gen_weighted").c_str(), "", kTH1D, {multTrueAxis}, true);         // same as multDist_evt_gen, filled with the generator weight of the event
      histos.add((dir + "multDist_evt_gen_trig_weighted").c_str(), "", kTH1D, {multTrueAxis}, true);    // same as multDist_evt_gen_trig, filled with the generator weight of the event
      histos.add((dir + "multCorrel_evt").c_str(), "", kTHnSparseD, {multMeasAxis, multTrueAxis});      // multiplicity correlation of measured events (excluding background events)
      histos.add((dir + "multCorrel_prim").c_str(), "", kTHnSparseD, {multMeasAxis, multTrueAxis});     // multiplicity correlation of measured primary charged particles (excluding particles from background events)
      histos.add((dir + "ptCorrel_prim").c_str(), "", kTH2D, {ptMeasAxis, ptTrueAxis});                 // pT correlation of measured primary charged particles  (excluding particles from background events)
      histos.add((dir + "multPtSpec_prim_gen").c_str(), "", kTH2D, {multTrueAxis, ptTrueAxis});         // generated primary charged particles as function of true properties (from events within specified class and with proper vertex position)
      histos.add((dir + "multPtSpec_prim_gen_evtloss").c_str(), "", kTH2D, {multTrueAxis, ptTrueAxis}); // generated primary charged particles of events that did not pass the event selection as function of multiplicity and pt
      histos.add((dir + "multPtSpec_prim_meas").c_str(), "", kTH2D, {multTrueAxis, ptTrueAxis});        // measured primary charged particles as function of true properties (no contamination from background events)
      histos.add((dir + "multPtSpec_trk_prim_meas").c_str(), "", kTH2D, {multMeasAxis, ptMeasAxis});    // tracks from measured primaries (no contamination from secondaries, particles smeared into acceptance or background events)
      histos.add((dir + "multPtSpec_trk_sec_meas").c_str(), "", kTH2D, {multMeasAxis, ptMeasAxis});     // tracks from measured secondaries (no contamination from particles smeared into acceptance or background events)  [for QA to disentangle secondaries from other contamination]
      histos.add((dir + "multPtSpec_trk_pileup_meas").c_str(), "", kTH2D, {multMeasAxis, ptMeasAxis});  // tracks from other mc collisions (pileup) in measured events of the class  [for QA to disentangle pileup from other contamination]
      histos.add((dir + "multPtSpec_trk_meas_evtcont").c_str(), "", kTH2D, {multMeasAxis, ptMeasAxis}); // tracks from events that are measured, but do not belong to the desired class of events
      histos.add((dir + "multPtSpec_trk_inter").c_str(), "", kTH2D, {multTrueAxis, ptMeasAxis});
      if (isNominal) {
        histos.add((dir + "QA/events/multTrueBits").c_str(), "", kTH2D, {multTrueAxis, bitAxis});
        histos.add((dir + "QA/events/eventSelectionMC").c_str(), "", kTH1D, {{NStagesMC, -0.5, NStagesMC - 0.5}});
        histos.add((dir + "QA/tracks/deltaPt").c_str(), "", kTH2D, {ptMeasAxis, {relResEdges, "#Delta(#it{p}_{T}) / #it{p}^{ meas}_{T}"}});
        histos.add((dir + "QA/tracks/deltaPtSigned").c_str(), "", kTH2D, {ptMeasAxis, {400, -0.2, 0.2, "(#it{p}^{ meas}_{T} #minus #it{p}_{T}) / #it{p}^{ meas}_{T}"}});
        // event and tracking efficiency per run, as in the unfolding (run axis labelled as runStatistics)
        histos.add((dir + "QA/events/evtGenRun").c_str(), "", kTH2D, {{512, 0., 512.}, runMultTrueAxis});
        histos.add((dir + "QA/events/evtRecoRun").c_str(), "", kTH2D, {{512, 0., 512.}, runMultTrueAxis});
        histos.add((dir + "QA/tracks/primGenRun").c_str(), "", kTH2D, {{512, 0., 512.}, ptTrueAxis});
        histos.add((dir + "QA/tracks/primRecoRun").c_str(), "", kTH2D, {{512, 0., 512.}, ptTrueAxis});
      }
    }

    histos.add("multPtSpec_prim_gen_notrig", "", kTH2D, {multTrueAxis, ptTrueAxis}); // generated primary charged particles of events with proper vertex position that did not fulfil the trigger condition (tvx; run 2: v0and, 2010/2011: int1), independent of the event class, as function of multiplicity and pt
  }

  // labels: selection (run 2: physics selection), run 2 trigger class (data only), full selection before |z|
  const char* selLabel = isRun3 ? "sel8" : "sel7 (INT1 runs: sel1)";
  const char* trigLabel = "kINT7 (INT1 runs: kINT1)";
  const char* acceptLabel = (isRun3 || doprocessMC || doprocessMCnoPCC) ? selLabel : "kINT7 & sel7 (INT1 runs: kINT1 & sel1)";
  auto setBitLabels = [acceptLabel](TAxis* axis) {
    for (int i = 0; i < aod::evsel::kNsel; ++i) {
      axis->SetBinLabel(i + 1, aod::evsel::selectionLabels[i]);
    }
    axis->SetBinLabel(aod::evsel::kNsel + 1, acceptLabel);
    axis->SetBinLabel(aod::evsel::kNsel + 2, "selected");
  };
  if (isNominal) {
    setBitLabels(histos.get<TH2>(HIST("QA/events/multMeasBits"))->GetYaxis());
    auto* axis = histos.get<TH1>(HIST("QA/events/eventSelection"))->GetXaxis();
    axis->SetBinLabel(1, "all");
    if (!isRun3) {
      axis->SetBinLabel(2, trigLabel);
    }
    axis->SetBinLabel(isRun3 ? 2 : 3, selLabel);
    for (size_t i = 0; i < evSelBitList.size(); ++i) {
      axis->SetBinLabel(i + 3, aod::evsel::selectionLabels[evSelBitList[i]]);
    }
    axis->SetBinLabel(nStages, "|z| < maxVtxZ");
    auto* axisCuts = histos.get<TH2>(HIST("QA/tracks/trackCuts"))->GetYaxis();
    const int nCuts = trackCutBits.size();
    // labels in bin order: root projections take the labels in the order they were set
    axisCuts->SetBinLabel(1, "candidates");
    for (int k = 0; k < nCuts; ++k) {
      axisCuts->SetBinLabel(k + 2, ("w/o " + TrackSelection::mCutNames[trackCutBits[k]]).c_str());
    }
    axisCuts->SetBinLabel(nCuts + 2, "w/o dca");
    axisCuts->SetBinLabel(nCuts + 3, "all cuts");
    for (int k = 0; k < nCuts; ++k) {
      axisCuts->SetBinLabel(nCuts + k + 4, ("after " + TrackSelection::mCutNames[trackCutBits[k]]).c_str());
    }
    auto* axisHits = histos.get<TH1>(HIST("QA/tracks/itsHits"))->GetXaxis();
    for (int i = 0; i < NLayersITS; ++i) {
      axisHits->SetBinLabel(i + 1, ("L" + std::to_string(i)).c_str());
    }
    metaLabel = metadataInfo.isInitialized() ? metadataInfo.makeMetadataLabel() : std::string("no ao2d metadata");
    const char* o2PhysicsRoot = std::getenv("O2PHYSICS_ROOT"); // grid: .../Packages/O2Physics/<tag>
    metaLabel += ", O2Physics " + (o2PhysicsRoot ? std::filesystem::path(o2PhysicsRoot).filename().string() : std::string("unknown"));
    const char* train = std::getenv("ALIEN_JDL_HYTRAIN"); // hyperloop train jobs
    const auto session = ic.services().get<RawDeviceService>().device()->GetConfig()->GetPropertyAsString("session", "");
    if (train) {
      metaLabel += ", train " + std::string(train);
    } else if (!session.empty() && !session.starts_with("dpl_")) {
      metaLabel += ", session " + session; // hyperloop tests: test number (dpl_<n>: random local default)
    }
    if (ptRange.value != "nominal") {
      metaLabel += ", ptRange " + ptRange.value;
    }
    if (doprocessMC || doprocessMCnoPCC) {
      metaLabel += ", " + eventClasses.value;
      forEachDir([&](auto dir) {
        constexpr int Dir = decltype(dir)::value;
        setBitLabels(histos.get<TH2>(HIST(ClassDir[Dir]) + HIST("QA/events/multTrueBits"))->GetYaxis());
        auto* axisMC = histos.get<TH1>(HIST(ClassDir[Dir]) + HIST("QA/events/eventSelectionMC"))->GetXaxis();
        int bin = 1;
        for (const auto& label : {"all", "read out", "|z_{true}| < maxVtxZ", "event class", isRun3 ? "tvx" : "v0and (INT1 runs: int1)", "reco collision", selLabel, "evSelBits", "|z| < maxVtxZ"}) {
          axisMC->SetBinLabel(bin++, label);
        }
      });
    }
    histos.get<TH1>(HIST("QA/events/metaInfo"))->Fill(metaLabel.c_str(), 1.); // once per task instance: number of jobs after merging
  }

  trackSel = getGlobalTrackSelection();
  if (syst == Syst::ItsChi2Down) {
    trackSel.SetMaxChi2PerClusterITS(25.);
    cutVarFlag = TrackSelectionFlags::kITSChi2NDF;
    trackSelFlag = TrackSelection::TrackCuts::kITSChi2NDF;
  } else if (syst == Syst::ItsChi2Up) {
    trackSel.SetMaxChi2PerClusterITS(49.);
    cutVarFlag = TrackSelectionFlags::kITSChi2NDF;
    trackSelFlag = TrackSelection::TrackCuts::kITSChi2NDF;
  } else if (syst == Syst::TpcChi2Down) {
    trackSel.SetMaxChi2PerClusterTPC(3.0);
    cutVarFlag = TrackSelectionFlags::kTPCChi2NDF;
    trackSelFlag = TrackSelection::TrackCuts::kTPCChi2NDF;
  } else if (syst == Syst::TpcChi2Up) {
    trackSel.SetMaxChi2PerClusterTPC(5.0);
    cutVarFlag = TrackSelectionFlags::kTPCChi2NDF;
    trackSelFlag = TrackSelection::TrackCuts::kTPCChi2NDF;
  } else if (syst == Syst::CrossedRowsOverFindDown) {
    trackSel.SetMinNCrossedRowsOverFindableClustersTPC(0.7);
    cutVarFlag = TrackSelectionFlags::kTPCCrossedRowsOverNCls;
    trackSelFlag = TrackSelection::TrackCuts::kTPCCrossedRowsOverNCls;
  } else if (syst == Syst::CrossedRowsOverFindUp) {
    trackSel.SetMinNCrossedRowsOverFindableClustersTPC(0.9);
    cutVarFlag = TrackSelectionFlags::kTPCCrossedRowsOverNCls;
    trackSelFlag = TrackSelection::TrackCuts::kTPCCrossedRowsOverNCls;
  } else if (syst == Syst::SharedClsFrac) {
    trackSel.SetMaxTPCFractionSharedCls(0.4f); // not in the nominal mask: nothing to remove from it
    trackSelFlag = TrackSelection::TrackCuts::kTPCFracSharedCls;
  } else if (syst == Syst::DcaXyDown || syst == Syst::DcaXyUp || syst == Syst::DcaZDown || syst == Syst::DcaZUp) {
    // own dca cuts with another number of sigmas (below)
  } else if (syst == Syst::NoItsHit || syst == Syst::ItsLayer0) {
    trackSel.ResetITSRequirements();
    if (syst == Syst::ItsLayer0) {
      trackSel.SetRequireHitsInITSLayers(1, {0});
    }
    cutVarFlag = TrackSelectionFlags::kITSHits;
    trackSelFlag = TrackSelection::TrackCuts::kITSHits;
  } else if (syst == Syst::CrossedRowsDown) {
    trackSel.SetMinNCrossedRowsTPC(60);
    cutVarFlag = TrackSelectionFlags::kTPCCrossedRows;
    trackSelFlag = TrackSelection::TrackCuts::kTPCCrossedRows;
  } else if (syst == Syst::CrossedRowsUp) {
    trackSel.SetMinNCrossedRowsTPC(80);
    cutVarFlag = TrackSelectionFlags::kTPCCrossedRows;
    trackSelFlag = TrackSelection::TrackCuts::kTPCCrossedRows;
  } else if (syst == Syst::PccDown || syst == Syst::PccUp) {
    if (!doprocessMC) {
      LOGP(fatal, "systMode {} (pcc variation) needs processMC (with pcc)", systMode.value);
    }
  }
  isCutVar = (cutVarFlag != 0) || (syst == Syst::SharedClsFrac);
  trackSelMask &= static_cast<uint16_t>(~static_cast<uint32_t>(cutVarFlag));

  // own dca cuts replace the dca bits of the central track selection
  trackSelMask &= static_cast<uint16_t>(~static_cast<uint32_t>(TrackSelectionFlags::kDCAxy | TrackSelectionFlags::kDCAz));
  float nSigmaXY = NSigmaDcaXY;
  float nSigmaZ = NSigmaDcaZ;
  if (syst == Syst::DcaXyDown) {
    nSigmaXY = 4.f;
  } else if (syst == Syst::DcaXyUp) {
    nSigmaXY = 10.f;
  } else if (syst == Syst::DcaZDown) {
    nSigmaZ = 6.f;
  } else if (syst == Syst::DcaZUp) {
    nSigmaZ = 14.f;
  }
  const DcaPars resXY = isRun3 ? DcaResRun3XY : DefaultDcaXY;
  const DcaPars resZ = isRun3 ? DcaResRun3Z : DefaultDcaZ;
  dcaCutXY = {.p0 = nSigmaXY * resXY.p0, .p1 = nSigmaXY * resXY.p1, .p2 = resXY.p2};
  dcaCutZ = {.p0 = nSigmaZ * resZ.p0, .p1 = nSigmaZ * resZ.p1, .p2 = resZ.p2};

  // measured multiplicity: run 3 also its-only tracks (run 2: its-tpc only)
  countItsOnly = isRun3 && syst != Syst::MultItsTpc;
  if (rateRun != nullptr) { // ctp scalers: run 3 only
    ccdb->setURL("http://alice-ccdb.cern.ch");
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setFatalWhenNull(false); // missing objects: run without rate logging (hasCtpRateInfo)
  }
}

//**************************************************************************************************
/**
 * Entrypoint to processes data.
 */
//**************************************************************************************************
void ChargedParticles::processDatanoCent(CollisionTableData::iterator const& collision, TrackTableData const& tracks, aod::FT0s const& ft0s, aod::BCsWithTimestamps const&)
{
  initEvent<false>(collision, tracks);
  fillEvSelQA<false>(collision, ft0s);
  processMeas<false>(tracks);
}

//**************************************************************************************************
/**
 * Entrypoint to processes data with centrality.
 */
//**************************************************************************************************
void ChargedParticles::processData(CollisionTableDataCent::iterator const& collision, TrackTableData const& tracks, aod::FT0s const& ft0s, aod::BCsWithTimestamps const&)
{
  vars.centFT0C = collision.centFT0C();
  vars.centFT0M = collision.centFT0M();
  initEvent<false>(collision, tracks);
  fillEvSelQA<false>(collision, ft0s);
  processMeas<false>(tracks);
}

//**************************************************************************************************
/**
 * Entrypoint to processes mc.
 */
//**************************************************************************************************
void ChargedParticles::processMC(CollisionTableMCTrue::iterator const& mcCollision, TrackTableMC const& tracks, CollisionTableMC const& collisions, ParticleTableMC const& particles, BCsWithSel const&, aod::FT0s const& ft0s)
{
  processMCImpl(mcCollision, tracks, collisions, particles, ft0s);
}

void ChargedParticles::processMCnoPCC(CollisionTableMCTrue::iterator const& mcCollision, TrackTableMC const& tracks, CollisionTableMC const& collisions, aod::McParticles const& particles, BCsWithSel const&, aod::FT0s const& ft0s)
{
  processMCImpl(mcCollision, tracks, collisions, particles, ft0s);
}

template <typename P>
void ChargedParticles::processMCImpl(CollisionTableMCTrue::iterator const& mcCollision, TrackTableMC const& tracks, CollisionTableMC const& collisions, P const& particles, aod::FT0s const& ft0s)
{
  histos.fill(HIST("collision_ambiguity"), collisions.size());
  tracksPerParticle.clear();

  initEventMC(mcCollision, particles);
  if (isNominal) {
    mcRunLabel = std::to_string(mcCollision.template bc_as<BCsWithSel>().runNumber()); // also for events without reco collision
  }

  // several reco collisions per mc collision (rare, mostly split-off vertices): the one with most contributors
  // represents the mc collision, the others count as event contamination (as in data)
  int64_t representativeIndex = -1;
  uint16_t maxContrib = 0;
  for (const auto& collision : collisions) {
    if (representativeIndex < 0 || collision.numContrib() > maxContrib) {
      representativeIndex = collision.globalIndex();
      maxContrib = collision.numContrib();
    }
  }
  bool isAcceptedRepresentative = false;
  bool isSel8Representative = false;
  bool hasBitsRepresentative = false;
  for (const auto& collision : collisions) {
    auto curTracks = tracks.sliceBy(perCollision, collision.globalIndex());
    initEvent<true, P>(collision, curTracks);
    const bool isRepresentative = (collision.globalIndex() == representativeIndex);
    fillEvSelQA<true>(collision, ft0s, isRepresentative);
    processMeas<true, P>(curTracks, isRepresentative);
    if (isRepresentative) {
      isAcceptedRepresentative = vars.isAcceptedEvent;
      isSel8Representative = isRun3 ? collision.sel8() : isRun2Selected(collision, collision.template bc_as<BCsWithSel>().runNumber());
      hasBitsRepresentative = (collision.selection_raw() & evSelMask) == evSelMask;
    }
  }
  vars.isAcceptedEvent = isAcceptedRepresentative; // event loss refers to the representative; processTrue must come after this
  if (isNominal) {
    for (const auto& [id, entry] : tracksPerParticle) {
      histos.fill(HIST("QA/tracks/tracksPerParticle"), entry.pt, entry.nTracks);
      histos.fill(HIST("QA/tracks/collisionsPerParticle"), entry.pt, entry.nCollisions);
    }
  }

  if (isNominal) {
    histos.fill(HIST("QA/events/zVtxGen"), mcCollision.posZ());
    // cumulative mc event flow
    forEachDir([&](auto dir) {
      constexpr int Dir = decltype(dir)::value;
      const std::array<bool, NStagesMC> stages = {true, vars.isReadOutMC, vars.isGoodZPosMC, isInDir(Dir), vars.isTriggeredMC, collisions.size() > 0,
                                                  isSel8Representative, hasBitsRepresentative, isAcceptedRepresentative};
      for (int i = 0; i < NStagesMC && stages[i]; ++i) {
        histos.fill(HIST(ClassDir[Dir]) + HIST("QA/events/eventSelectionMC"), i);
      }
    });
  }
  processTrue(particles);
}

//**************************************************************************************************
/**
 * Check if particle is good.
 */
//**************************************************************************************************
template <typename P>
bool ChargedParticles::initParticle(const P& particle)
{
  vars.isChargedPrimary = false;
  vars.nRepetitions = 1u;
  auto pdgParticle = pdg->GetParticle(particle.pdgCode());
  if (!pdgParticle || pdgParticle->Charge() == 0.) {
    return false;
  }
  vars.isChargedPrimary = particle.isPhysicalPrimary();

  // repetitions before the kinematic cuts (needed for inel>0)
  float pccWeight = 1.f;
  if constexpr (requires { particle.pccWeight(); }) {
    pccWeight = particle.pccWeight();
    if (syst == Syst::PccDown) {
      pccWeight = particle.pccWeightSysDown();
    } else if (syst == Syst::PccUp) {
      pccWeight = particle.pccWeightSysUp();
    }
  }
  vars.nRepetitions = getNRepetitons(pccWeight, particle);

  // run 2 mc with pileup: particles of the embedded pileup events are not part of this event
  // (in run 3 the flag marks the main event itself, so it is not used there)
  if (!isRun3 && particle.fromBackgroundEvent()) {
    vars.isChargedPrimary = false;
    return false;
  }

  if (std::abs(particle.eta()) >= etaCut) {
    return false;
  }
  if (particle.pt() <= ptMin || particle.pt() >= ptMax) {
    return false;
  }
  return true;
}

//**************************************************************************************************
/**
 * how often a track counts: pcc repetitions of its particle (1 for neutral/unknown particles), 1 in data and for tracks without mc particle.
 * valid particle: passes initParticle and belongs to the current mc collision.
 */
//**************************************************************************************************
template <bool IS_MC, typename P, typename T>
uint32_t ChargedParticles::getTrackRepetitions(const T& track, bool& isValidParticle)
{
  isValidParticle = false;
  if constexpr (IS_MC) {
    if (track.has_mcParticle()) {
      const auto& particle = track.template mcParticle_as<P>();
      const bool isInAcceptance = initParticle(particle);
      // particle outside the true acceptance or from another mc collision (pileup) -> contamination, but keeps its repetitions
      isValidParticle = isInAcceptance && (particle.mcCollisionId() == vars.mcCollisionIndex);
      return vars.nRepetitions;
    }
  }
  return 1u;
}

//**************************************************************************************************
/**
 * ITS-only track counted by the multiplicity estimator: isItsOnlyTrack in the multiplicity window 0.15-10.
 */
//**************************************************************************************************
template <typename T>
bool ChargedParticles::isItsOnlyCandidate(const T& track, bool applyDcaCuts)
{
  return isInMultWindow(track.pt()) && isItsOnlyTrack(track, applyDcaCuts);
}

//**************************************************************************************************
/**
 * ITS-only track (run 3): no TPC, passes every selection that does not concern the TPC (with the varied cut of a
 * systematic variant, if not a TPC cut) and (unless switched off) the dca cuts, in the eta/pt window of the spectra.
 */
//**************************************************************************************************
template <typename T>
bool ChargedParticles::isItsOnlyTrack(const T& track, bool applyDcaCuts)
{
  if (track.hasTPC() || std::abs(track.eta()) >= etaCut || track.pt() <= ptMin || track.pt() >= ptMax) {
    return false;
  }
  constexpr uint32_t TpcBits = static_cast<uint32_t>(TrackSelectionFlags::kTPCNCls) | TrackSelectionFlags::kTPCCrossedRows | TrackSelectionFlags::kTPCCrossedRowsOverNCls | TrackSelectionFlags::kTPCChi2NDF | TrackSelectionFlags::kTPCRefit;
  if (((~static_cast<uint32_t>(track.trackCutFlag())) & trackSelMask & ~TpcBits) != 0) {
    return false;
  }
  if (applyDcaCuts && (!passesDcaXY(track) || !passesDcaZ(track))) {
    return false;
  }
  return !(isCutVar && !isTpcCut(trackSelFlag) && !trackSel.IsSelected(track, trackSelFlag));
}

//**************************************************************************************************
/**
 * Own DCA cuts |DCA| < k * sigma(pT) (dcaCutXY, dcaCutZ = k * parameters; same arithmetic as the central selection).
 */
//**************************************************************************************************
template <typename T>
bool ChargedParticles::passesDcaXY(const T& track) const
{
  return std::fabs(track.dcaXY()) <= dcaCutXY.p0 + dcaCutXY.p1 / std::pow(track.pt(), dcaCutXY.p2);
}

template <typename T>
bool ChargedParticles::passesDcaZ(const T& track) const
{
  return std::fabs(track.dcaZ()) <= dcaCutZ.p0 + dcaCutZ.p1 / std::pow(track.pt(), dcaCutZ.p2);
}

//**************************************************************************************************
/**
 * Check if track is good.
 */
//**************************************************************************************************
template <typename T>
bool ChargedParticles::initTrack(const T& track)
{
  if (std::abs(track.eta()) >= etaCut) {
    return false;
  }
  if (track.pt() <= ptMin || track.pt() >= ptMax) {
    return false;
  }
  if (!TrackSelectionFlags::checkFlag(track.trackCutFlag(), trackSelMask)) {
    return false;
  }
  if (!passesDcaXY(track) || !passesDcaZ(track)) {
    return false;
  }
  // for systematic variation of standard selections, check if the varied cut is passed
  if (isCutVar && !trackSel.IsSelected(track, trackSelFlag)) {
    return false;
  }
  return true;
}

//**************************************************************************************************
/**
 * Check if event is good.
 */
//**************************************************************************************************
template <bool IS_MC, typename P, typename C, typename T>
void ChargedParticles::initEvent(const C& collision, const T& tracks)
{
  vars.multMeas = 0;
  bool isValidParticle{false};
  for (const auto& track : tracks) {
    // same definition in data and mc: every selected track counts
    // run 3: also its-only candidates
    if ((initTrack(track) && isInMultWindow(track.pt())) || (countItsOnly && isItsOnlyCandidate(track))) {
      vars.multMeas += getTrackRepetitions<IS_MC, P>(track, isValidParticle);
    }
  }

  vars.isAcceptedEvent = false;
  if (std::abs(collision.posZ()) < vtxZCut()) {
    if (isRun3) {
      const uint64_t required = IS_MC ? evSelMask : (evSelMask | evSelMaskDataOnly);
      if (collision.sel8() && (collision.selection_raw() & required) == required) {
        vars.isAcceptedEvent = true;
      }
    } else {
      int runNumber = -1;
      if constexpr (IS_MC) {
        runNumber = collision.template bc_as<BCsWithSel>().runNumber();
      } else {
        runNumber = collision.template bc_as<aod::BCsWithTimestamps>().runNumber();
      }
      vars.isAcceptedEvent = isRun2Selected(collision, runNumber);
    }
  }
}

//**************************************************************************************************
/**
 * Run 2 trigger class: kINT7, int1 periods (2010/2011) kINT1; data only (the mc has no trigger classes).
 */
//**************************************************************************************************
template <typename C>
bool ChargedParticles::isRun2Triggered(const C& collision, int runNumber)
{
  if (doprocessMC || doprocessMCnoPCC) {
    return true;
  }
  return collision.alias_bit(isINT1Period(runNumber) ? kINT1 : kINT7);
}

//**************************************************************************************************
/**
 * Run 2 physics selection: sel7, int1 periods (2010/2011) sel1.
 */
//**************************************************************************************************
template <typename C>
bool ChargedParticles::isRun2PhysicsSelected(const C& collision, int runNumber)
{
  if (isINT1Period(runNumber)) {
    // int1 selection of the event selection (sel1, not stored there)
    const uint64_t sel = collision.selection_raw();
    return std::ranges::all_of(std::array{aod::evsel::kIsINT1, aod::evsel::kNoBGV0A, aod::evsel::kNoBGV0C, aod::evsel::kNoTPCLaserWarmUp, aod::evsel::kNoTPCHVdip},
                               [sel](int bit) { return hasBit(sel, bit); });
  }
  return collision.sel7();
}

//**************************************************************************************************
/**
 * Check if MC event is good.
 */
//**************************************************************************************************
template <typename C, typename P>
void ChargedParticles::initEventMC(const C& collision, const P& particles)
{
  vars.isINELGT0EventMC = false;
  vars.mcCollisionIndex = collision.globalIndex();
  vars.evtWeightMC = collision.weight();
  vars.multTrue = 0;
  for (const auto& particle : particles) {
    const bool isInAcceptance = initParticle(particle);
    if (!vars.isChargedPrimary || vars.nRepetitions == 0) {
      continue;
    }
    if (std::abs(particle.eta()) < 1.f) {
      vars.isINELGT0EventMC = true; // inel>0: charged primary in |eta| < 1
    }
    if (isInAcceptance && isInMultWindow(particle.pt())) {
      vars.multTrue += vars.nRepetitions;
    }
  }
  vars.isGoodZPosMC = std::abs(collision.posZ()) < vtxZCut();
  // trigger of the mc collision's bunch crossing: tvx (run 3), v0and as for kINT7 (run 2), int1 (2010/2011)
  const auto& bc = collision.template bc_as<BCsWithSel>();
  if (isRun3) {
    vars.isTriggeredMC = bc.selection_bit(aod::evsel::kIsTriggerTVX);
  } else if (isINT1Period(bc.runNumber())) {
    vars.isTriggeredMC = bc.selection_bit(aod::evsel::kIsINT1);
  } else {
    vars.isTriggeredMC = bc.selection_bit(aod::evsel::kIsBBV0A) && bc.selection_bit(aod::evsel::kIsBBV0C);
  }
  // run 3: mc collisions in bcs that are not read out (e.g. the orbit before a time frame) are no events
  vars.isReadOutMC = !isRun3 || bc.selection_bit(aod::evsel::kNoTimeFrameBorder);
  vars.classMask = 0;
  if (vars.isGoodZPosMC && vars.isReadOutMC) {
    vars.classMask |= (vars.multTrue > 0) ? bitOf<uint8_t>(kFiducial) : uint8_t{0};
    vars.classMask |= vars.isINELGT0EventMC ? bitOf<uint8_t>(kINELGT0) : uint8_t{0};
    vars.classMask |= vars.isTriggeredMC ? bitOf<uint8_t>(kTriggered) : uint8_t{0};
    vars.classMask |= bitOf<uint8_t>(kINEL); // all generated events
  }
}

//**************************************************************************************************
/**
 * Track cut qa: candidates = tracks in selected events within the eta/pt window (nominal setting only).
 * n-1 per single cut, cumulative cut-flow in bit order, dca distributions without the dca cuts.
 */
//**************************************************************************************************
template <typename T>
void ChargedParticles::fillTrackCutQA(const T& track)
{
  if (std::abs(track.eta()) >= etaCut || track.pt() <= ptMin || track.pt() >= ptMax) {
    return;
  }
  const auto flags = track.trackCutFlag();
  const int nCuts = trackCutBits.size();
  const int dcaXYBit = static_cast<int>(TrackSelection::TrackCuts::kDCAxy);
  const int dcaZBit = static_cast<int>(TrackSelection::TrackCuts::kDCAz);
  const bool ownDcaXY = passesDcaXY(track);
  const bool ownDcaZ = passesDcaZ(track);
  const auto passes = [&](int bit) { // dca bits: own cuts
    return bit == dcaXYBit ? ownDcaXY : (bit == dcaZBit ? ownDcaZ : hasBit(flags, bit));
  };
  int nFailed = 0;
  int failedBit = -1;
  for (const auto& bit : trackCutBits) {
    if (!passes(bit)) {
      ++nFailed;
      failedBit = bit;
    }
  }
  const float pt = track.pt();
  histos.fill(HIST("QA/tracks/trackCuts"), pt, 0);
  for (int k = 0; k < nCuts; ++k) {
    if (nFailed == 0 || (nFailed == 1 && failedBit == trackCutBits[k])) {
      histos.fill(HIST("QA/tracks/trackCuts"), pt, k + 1); // passes all other cuts
    }
  }
  const auto dcaMask = bitOf(dcaXYBit) | bitOf(dcaZBit);
  bool passesWoDca = true;
  for (const auto& bit : trackCutBits) {
    if (!hasBit(dcaMask, bit) && !passes(bit)) {
      passesWoDca = false;
    }
  }
  if (passesWoDca) {
    histos.fill(HIST("QA/tracks/trackCuts"), pt, nCuts + 1);
    histos.fill(HIST("QA/tracks/dcaXYnm1"), pt, track.dcaXY());
    histos.fill(HIST("QA/tracks/dcaZnm1"), pt, track.dcaZ());
  }
  if (nFailed == 0) {
    histos.fill(HIST("QA/tracks/trackCuts"), pt, nCuts + 2);
  }
  for (int k = 0; k < nCuts; ++k) { // cumulative
    if (!passes(trackCutBits[k])) {
      break;
    }
    histos.fill(HIST("QA/tracks/trackCuts"), pt, nCuts + 3 + k);
  }
}

//**************************************************************************************************
/**
 * Track qa (selected tracks in selected events, nominal setting only).
 */
//**************************************************************************************************
template <typename T>
void ChargedParticles::fillTrackQA(const T& track)
{
  histos.fill(HIST("QA/tracks/signed1Pt"), track.signed1Pt());
  histos.fill(HIST("QA/tracks/signed1PtPhi"), track.signed1Pt(), track.phi());
  histos.fill(HIST("QA/tracks/eta"), track.eta());
  histos.fill(HIST("QA/tracks/phi"), track.phi());
  histos.fill(HIST("QA/tracks/etaPhi"), track.eta(), track.phi());
  if (phiRunBin > 0) {
    histos.fill(HIST("QA/tracks/phiRun"), track.phi(), phiRunBin - 0.5);
    histos.fill(HIST("QA/tracks/ptRun"), track.pt(), phiRunBin - 0.5);
  }
  histos.fill(HIST("QA/tracks/itsNCls"), track.itsNCls());
  histos.fill(HIST("QA/tracks/itsNClsVsPt"), track.pt(), track.itsNCls());
  for (int i = 0; i < NLayersITS; ++i) {
    if (hasBit(track.itsClusterMap(), i)) {
      histos.fill(HIST("QA/tracks/itsHits"), i);
    }
  }
  histos.fill(HIST("QA/tracks/itsChi2NCl"), track.itsChi2NCl());
  histos.fill(HIST("QA/tracks/itsChi2NClVsPt"), track.pt(), track.itsChi2NCl());
  histos.fill(HIST("QA/tracks/tpcNClsFindable"), track.tpcNClsFindable());
  histos.fill(HIST("QA/tracks/tpcNClsFound"), track.tpcNClsFound());
  histos.fill(HIST("QA/tracks/tpcNClsFoundVsPt"), track.pt(), track.tpcNClsFound());
  histos.fill(HIST("QA/tracks/tpcCrossedRows"), track.tpcNClsCrossedRows());
  histos.fill(HIST("QA/tracks/tpcCrossedRowsVsPt"), track.pt(), track.tpcNClsCrossedRows());
  histos.fill(HIST("QA/tracks/tpcCrossedRowsOverFindableCls"), track.tpcCrossedRowsOverFindableCls());
  histos.fill(HIST("QA/tracks/tpcCrossedRowsOverFindableClsVsPt"), track.pt(), track.tpcCrossedRowsOverFindableCls());
  histos.fill(HIST("QA/tracks/tpcFractionSharedCls"), track.pt(), track.tpcFractionSharedCls());
  histos.fill(HIST("QA/tracks/tpcChi2NCl"), track.tpcChi2NCl());
  histos.fill(HIST("QA/tracks/tpcChi2NClVsPt"), track.pt(), track.tpcChi2NCl());
  histos.fill(HIST("QA/tracks/sigmaPt"), track.pt(), track.sigma1Pt() * track.pt());
  histos.fill(HIST("QA/tracks/dcaXY"), track.pt(), track.dcaXY());
  histos.fill(HIST("QA/tracks/dcaZ"), track.pt(), track.dcaZ());
}

//**************************************************************************************************
/**
 * Whether the ccdb holds the objects the ctp rate fetcher needs for this run (it stops the task when one is missing).
 */
//**************************************************************************************************
bool ChargedParticles::hasCtpRateInfo(uint64_t timestamp, int runNumber)
{
  std::map<std::string, std::string> metadata;
  const bool hasLhcIf = ccdb->getSpecific<o2::parameters::GRPLHCIFData>("GLO/Config/GRPLHCIF", timestamp, metadata) != nullptr;
  metadata["runNumber"] = std::to_string(runNumber);
  const bool hasConfig = ccdb->getSpecific<o2::ctp::CTPConfiguration>("CTP/Config/Config", timestamp, metadata) != nullptr;
  const bool hasScalers = ccdb->getSpecific<o2::ctp::CTPRunScalers>("CTP/Calib/Scalers", timestamp, metadata) != nullptr;
  if (!(hasLhcIf && hasConfig && hasScalers)) {
    LOGP(warning, "run {}: no ctp rate information in the ccdb (lhcif {}, config {}, scalers {}), no interaction rate logged", runNumber, hasLhcIf, hasConfig, hasScalers);
    return false;
  }
  return true;
}

//**************************************************************************************************
/**
 * Event qa: cut-flow, z vertex, run statistics; for selected events (sel8, run 2: kINT7 and sel7) in the z range every evsel bit separately and z_ft0 - z_pv (run 3).
 */
//**************************************************************************************************
template <bool IS_MC, typename C>
void ChargedParticles::fillEvSelQA(const C& collision, aod::FT0s const& ft0s, bool isRepresentative)
{
  if (!isNominal) {
    return;
  }
  int evSelRunNumber = -1;
  if constexpr (IS_MC) {
    evSelRunNumber = collision.template bc_as<BCsWithSel>().runNumber();
  } else {
    evSelRunNumber = collision.template bc_as<aod::BCsWithTimestamps>().runNumber();
  }
  if (evSelRunNumber != lastEvSelRunNumber) {
    lastEvSelRunNumber = evSelRunNumber;
    evSelRunLabel = std::to_string(evSelRunNumber);
  }
  auto* evSelRun = histos.get<TH2>(HIST("QA/events/eventSelectionRun")).get(); // filled by run label, as runStatistics
  histos.fill(HIST("QA/events/eventSelection"), 0);
  evSelRun->Fill(evSelRunLabel.c_str(), 0., 1.);
  if (isRun3 && std::abs(collision.posZ()) < vtxZCut()) {
    histos.fill(HIST("QA/events/multMeasTVX"), vars.multMeas, 0);
    if (collision.selection_bit(aod::evsel::kNoTimeFrameBorder) && collision.selection_bit(aod::evsel::kNoITSROFrameBorder)) {
      histos.fill(HIST("QA/events/multMeasTVX"), vars.multMeas, 1);
      if (collision.selection_bit(aod::evsel::kIsTriggerTVX)) {
        histos.fill(HIST("QA/events/multMeasTVX"), vars.multMeas, 2);
      }
    }
  }
  // cumulative cut-flow of the applied selection
  int stage = 1;
  if (!isRun3) { // run 2: trigger class (data only), then physics selection
    if (!isRun2Triggered(collision, evSelRunNumber)) {
      return;
    }
    histos.fill(HIST("QA/events/eventSelection"), stage);
    evSelRun->Fill(evSelRunLabel.c_str(), stage, 1.);
    ++stage;
    if (!isRun2PhysicsSelected(collision, evSelRunNumber)) {
      return;
    }
  } else if (!collision.sel8()) {
    return;
  }
  histos.fill(HIST("QA/events/eventSelection"), stage);
  evSelRun->Fill(evSelRunLabel.c_str(), stage, 1.);
  bool passes = true;
  for (const auto& bit : evSelBitList) {
    const bool isDataOnlyInMC = IS_MC && hasBit(evSelMaskDataOnly, bit);
    passes = passes && (isDataOnlyInMC || hasBit(collision.selection_raw(), bit));
    ++stage;
    if (passes) {
      histos.fill(HIST("QA/events/eventSelection"), stage);
      evSelRun->Fill(evSelRunLabel.c_str(), stage, 1.);
    }
  }
  if (passes && std::abs(collision.posZ()) < vtxZCut()) {
    histos.fill(HIST("QA/events/eventSelection"), stage + 1);
    evSelRun->Fill(evSelRunLabel.c_str(), stage + 1, 1.);
  }
  histos.fill(HIST("QA/events/zVtxMeas"), collision.posZ());
  if (vars.isAcceptedEvent) {
    int runNumber = -1;
    uint64_t timestamp = 0;
    if constexpr (IS_MC) {
      const auto& bc = collision.template bc_as<BCsWithSel>();
      runNumber = bc.runNumber();
      timestamp = bc.timestamp();
    } else {
      const auto& bc = collision.template bc_as<aod::BCsWithTimestamps>();
      runNumber = bc.runNumber();
      timestamp = bc.timestamp();
    }
    if (runNumber != lastRunNumber) {
      lastRunNumber = runNumber;
      lastRunLabel = std::to_string(runNumber);
      phiRunBin = histos.get<TH2>(HIST("QA/tracks/phiRun"))->GetYaxis()->FindBin(lastRunLabel.c_str()); // adds the label once per run
      histos.get<TH2>(HIST("QA/tracks/ptRun"))->GetYaxis()->FindBin(lastRunLabel.c_str());              // same label order, hence same bin
      if (isRun3) {
        histos.get<TH2>(HIST("QA/itsOnly/ptRun"))->GetYaxis()->FindBin(lastRunLabel.c_str());
      }
      hasRateInfo = (rateRun != nullptr) && hasCtpRateInfo(timestamp, runNumber);
    }
    histos.get<TH1>(HIST("QA/events/runStatistics"))->Fill(lastRunLabel.c_str(), 1.);
    if (hasRateInfo) {
      const double rate = rateFetcher.fetch(ccdb.service, timestamp, runNumber, irSource, false); // hz; negative: not available
      if (rate >= 0.) {
        rateRun->Fill(lastRunLabel.c_str(), rate * 1.e-3); // khz
      }
    }
  }
  if (std::abs(collision.posZ()) >= vtxZCut()) {
    return;
  }
  const uint64_t selection = collision.selection_raw();
  auto fillBit = [&](int bin) {
    histos.fill(HIST("QA/events/multMeasBits"), vars.multMeas, bin);
    if constexpr (IS_MC) {
      if (isRepresentative) {
        forEachDir([&](auto dir) {
          constexpr int Dir = decltype(dir)::value;
          if (isInDir(Dir)) {
            histos.fill(HIST(ClassDir[Dir]) + HIST("QA/events/multTrueBits"), vars.multTrue, bin);
          }
        });
      }
    }
  };
  fillBit(aod::evsel::kNsel); // sel8 (run 2: kINT7 and sel7)
  for (int i = 0; i < aod::evsel::kNsel; ++i) {
    if (hasBit(selection, i)) {
      fillBit(i);
    }
  }
  if (vars.isAcceptedEvent) {
    fillBit(aod::evsel::kNsel + 1); // selected
  }
  if (!isRun3) {
    return;
  }
  float dz = -999.f; // no ft0 in the found bc -> underflow
  if (collision.foundFT0Id() >= 0) {
    dz = ft0s.rawIteratorAt(collision.foundFT0Id()).posZ() - collision.posZ();
  }
  histos.fill(HIST("QA/events/dzFT0PV"), vars.multMeas, dz);
}

//**************************************************************************************************
/**
 * Function to processes MC truth info. Assumes initEvent and initEventMC have been called previously.
 */
//**************************************************************************************************
template <typename P>
void ChargedParticles::processTrue(const P& particles)
{
  // untriggered primaries independent of the event class (trigger bias)
  const bool isUntriggeredGoodZPos = vars.isGoodZPosMC && vars.isReadOutMC && !vars.isTriggeredMC;
  if (vars.classMask == 0 && !isUntriggeredGoodZPos) {
    return;
  }

  forEachDir([&](auto dir) {
    constexpr int Dir = decltype(dir)::value;
    if (isInDir(Dir)) {
      histos.fill(HIST(ClassDir[Dir]) + HIST("multDist_evt_gen"), vars.multTrue);
      histos.fill(HIST(ClassDir[Dir]) + HIST("multDist_evt_gen_weighted"), vars.multTrue, vars.evtWeightMC);
      if (isNominal) { // per-run efficiencies
        histos.get<TH2>(HIST(ClassDir[Dir]) + HIST("QA/events/evtGenRun"))->Fill(mcRunLabel.c_str(), vars.multTrue, 1.);
        auto* axis = histos.get<TH2>(HIST(ClassDir[Dir]) + HIST("QA/tracks/primGenRun"))->GetXaxis();
        primGenRunX[Dir] = axis->GetBinCenter(axis->FindBin(mcRunLabel.c_str())); // adds the label once per run
      }
      if (vars.isTriggeredMC) {
        histos.fill(HIST(ClassDir[Dir]) + HIST("multDist_evt_gen_trig"), vars.multTrue);
        histos.fill(HIST(ClassDir[Dir]) + HIST("multDist_evt_gen_trig_weighted"), vars.multTrue, vars.evtWeightMC);
      }
    }
  });

  for (const auto& particle : particles) {
    if (initParticle(particle) && vars.isChargedPrimary) {
      for (auto i = 0u; i < vars.nRepetitions; ++i) {
        forEachDir([&](auto dir) {
          constexpr int Dir = decltype(dir)::value;
          if (isInDir(Dir)) {
            histos.fill(HIST(ClassDir[Dir]) + HIST("multPtSpec_prim_gen"), vars.multTrue, particle.pt());
            if (!vars.isAcceptedEvent) {
              histos.fill(HIST(ClassDir[Dir]) + HIST("multPtSpec_prim_gen_evtloss"), vars.multTrue, particle.pt());
            } else if (isNominal) {
              histos.fill(HIST(ClassDir[Dir]) + HIST("QA/tracks/primGenRun"), primGenRunX[Dir], particle.pt());
            }
          }
        });
        if (isUntriggeredGoodZPos) {
          histos.fill(HIST("multPtSpec_prim_gen_notrig"), vars.multTrue, particle.pt());
        }
      }
    }
  }
}

//**************************************************************************************************
/**
 * Qa of the its-only tracks that the multiplicity estimator counts (run 3, nominal setting only); dca without the dca cuts.
 */
//**************************************************************************************************
template <bool IS_MC, typename P, typename T>
void ChargedParticles::fillItsOnlyQA(const T& tracks)
{
  for (const auto& track : tracks) {
    if (!isItsOnlyCandidate(track, false)) {
      continue;
    }
    const bool passesDca = passesDcaXY(track) && passesDcaZ(track);
    bool isValidParticle{false};
    const uint32_t nRepetitions = getTrackRepetitions<IS_MC, P>(track, isValidParticle);
    for (auto i = 0u; i < nRepetitions; ++i) {
      histos.fill(HIST("QA/itsOnly/dcaXYnm1"), track.pt(), track.dcaXY());
      histos.fill(HIST("QA/itsOnly/dcaZnm1"), track.pt(), track.dcaZ());
      if (!passesDca) {
        continue;
      }
      histos.fill(HIST("QA/itsOnly/pt"), track.pt());
      if (phiRunBin > 0) {
        histos.fill(HIST("QA/itsOnly/ptRun"), track.pt(), phiRunBin - 0.5);
      }
      histos.fill(HIST("QA/itsOnly/etaPhi"), track.eta(), track.phi());
      if constexpr (IS_MC) {
        if (isValidParticle && vars.isChargedPrimary) {
          histos.fill(HIST("QA/itsOnly/deltaPt"), track.pt(), (track.pt() - track.template mcParticle_as<P>().pt()) / track.pt());
        }
      }
    }
  }
}

//**************************************************************************************************
/**
 * Mc origin of the tracks counted as measured multiplicity (its-tpc, its-only), vs measured multiplicity and vs pt, and of the its-only tracks failing
 * only the dca cuts, vs pt (run 3, nominal setting only).
 */
//**************************************************************************************************
template <typename P, typename T>
void ChargedParticles::fillOriginQA(const T& tracks)
{
  std::unordered_set<int64_t> countedParticles;
  // origin of a track; a counted track marks its particle as counted, a track that is not counted is a duplicate if its particle is counted
  auto getOrigin = [&](const auto& track, uint32_t& nRepetitions, bool isCounted) -> int {
    bool isValidParticle{false};
    nRepetitions = getTrackRepetitions<true, P>(track, isValidParticle);
    if (!track.has_mcParticle()) {
      return kOriginNoLabel;
    }
    const auto& particle = track.template mcParticle_as<P>();
    const bool isFirstTrack = isCounted ? countedParticles.insert(track.mcParticleId()).second : !countedParticles.contains(track.mcParticleId());
    if (particle.mcCollisionId() != vars.mcCollisionIndex) {
      return kOriginOtherCollision;
    }
    if (!isFirstTrack) {
      return kOriginDuplicate;
    }
    if (!isValidParticle || !isInMultWindow(particle.pt())) {
      return kOriginOutsideAcceptance;
    }
    if (!vars.isChargedPrimary) {
      return kOriginSecondary;
    }
    if ((track.mcMask() & McMaskItsTpcMismatch) != 0) {
      return kOriginPrimaryWrongMatch;
    }
    const uint16_t fakeIts = track.hasTPC() ? McMaskItsLayerMismatch : (McMaskItsLayerMismatch | McMaskFakeLabel);
    return (track.mcMask() & fakeIts) != 0 ? kOriginPrimaryFakeIts : kOriginPrimary;
  };
  // tracks counted as measured multiplicity
  for (const auto& track : tracks) {
    const bool isItsTpc = initTrack(track) && isInMultWindow(track.pt());
    if (!isItsTpc && !isItsOnlyCandidate(track)) {
      continue;
    }
    uint32_t nRepetitions{1u};
    const int bin = (isItsTpc ? 0 : static_cast<int>(NOrigins)) + getOrigin(track, nRepetitions, true);
    histos.fill(HIST("QA/tracks/multMeasOrigin"), vars.multMeas, bin, nRepetitions);
    histos.fill(HIST("QA/tracks/ptOrigin"), track.pt(), bin, nRepetitions);
  }
  // its-only tracks that fail only the dca cuts (not counted)
  for (const auto& track : tracks) {
    if (!isItsOnlyCandidate(track, false) || isItsOnlyCandidate(track)) {
      continue;
    }
    uint32_t nRepetitions{1u};
    const int bin = 2 * static_cast<int>(NOrigins) + getOrigin(track, nRepetitions, false);
    histos.fill(HIST("QA/tracks/ptOrigin"), track.pt(), bin, nRepetitions);
  }
}

//**************************************************************************************************
/**
 * Function to process reconstructed data and MC. Assumes initEvent (and initEventMC in case of MC) have been called previously.
 */
//**************************************************************************************************
template <bool IS_MC, typename P, typename T>
void ChargedParticles::processMeas(const T& tracks, bool isRepresentative)
{
  if (!vars.isAcceptedEvent) {
    return;
  }
  if (isNominal && isRun3) { // its-only = no tpc: run 3 tracking
    fillItsOnlyQA<IS_MC, P>(tracks);
    if constexpr (IS_MC) {
      fillOriginQA<P>(tracks);
    }
  }
  // mc: only the representative collision corresponds to the true event (per event class)
  [[maybe_unused]] auto isTrueEvent = [&](int dir) { return isRepresentative && isInDir(dir); };

  histos.fill(HIST("multDist_evt_meas"), vars.multMeas);
  if constexpr (!IS_MC) {
    if (doprocessData) {
      histos.fill(HIST("centFT0CMult_evt_meas"), vars.centFT0C, vars.multMeas);
      histos.fill(HIST("centFT0MMult_evt_meas"), vars.centFT0M, vars.multMeas);
      histos.fill(HIST("centFT0CFT0M_evt_meas"), vars.centFT0C, vars.centFT0M);
    }
  }

  if constexpr (IS_MC) {
    forEachDir([&](auto dir) {
      constexpr int Dir = decltype(dir)::value;
      if (isTrueEvent(Dir)) {
        histos.fill(HIST(ClassDir[Dir]) + HIST("multCorrel_evt"), vars.multMeas, vars.multTrue);
        if (isNominal) {
          histos.get<TH2>(HIST(ClassDir[Dir]) + HIST("QA/events/evtRecoRun"))->Fill(mcRunLabel.c_str(), vars.multTrue, 1.);
          auto* axis = histos.get<TH2>(HIST(ClassDir[Dir]) + HIST("QA/tracks/primRecoRun"))->GetXaxis();
          primRecoRunX[Dir] = axis->GetBinCenter(axis->FindBin(mcRunLabel.c_str())); // adds the label once per run
        }
      }
    });
  }

  std::vector<int> foundParticles;
  for (const auto& track : tracks) {
    if (isNominal) { // qa with the pcc repetitions (= 1 without pcc)
      bool isValidCandidate{false};
      const uint32_t nRepCandidate = getTrackRepetitions<IS_MC, P>(track, isValidCandidate);
      for (auto i = 0u; i < nRepCandidate; ++i) {
        fillTrackCutQA(track);
      }
    }
    if (!initTrack(track)) {
      if (isRun3 && track.pt() < FiducialPtMax && isItsOnlyTrack(track)) { // also when not counted and below 0.15 (lowPt)
        bool isValidItsOnly{false};
        const uint32_t nRepItsOnly = getTrackRepetitions<IS_MC, P>(track, isValidItsOnly);
        for (auto i = 0u; i < nRepItsOnly; ++i) {
          histos.fill(HIST("multPtSpec_trkItsOnly_meas"), vars.multMeas, track.pt());
        }
      }
      continue;
    }

    // all fills repeated as often as the particle (pcc)
    bool isValidParticle{false};
    const uint32_t nRepetitions = getTrackRepetitions<IS_MC, P>(track, isValidParticle);
    [[maybe_unused]] bool isPileup{false}; // particle from another mc collision (run 2: embedded pileup event)
    if constexpr (IS_MC) {
      if (track.has_mcParticle()) {
        const auto& particle = track.template mcParticle_as<P>();
        isPileup = particle.mcCollisionId() != vars.mcCollisionIndex || (!isRun3 && particle.fromBackgroundEvent());
      }
    }
    if (isNominal) {
      for (auto i = 0u; i < nRepetitions; ++i) {
        fillTrackQA(track);
      }
      if constexpr (IS_MC) {
        if (isValidParticle && vars.isChargedPrimary) {
          const float relDeltaPt = (track.pt() - track.template mcParticle_as<P>().pt()) / track.pt();
          if (!isPileup) {
            const uint16_t mask = isRun3 ? track.mcMask() : 0u; // mismatch flags defined for run 3 only
            int pullClass{0};
            if ((mask & McMaskItsTpcMismatch) != 0) {
              pullClass = 1;
            } else if ((mask & McMaskItsLayerMismatch) != 0) {
              pullClass = 2;
            } else if ((mask & McMaskFakeLabel) != 0) {
              pullClass = 3;
            }
            const float particlePt = track.template mcParticle_as<P>().pt();
            const float pull = (1.f / track.pt() - 1.f / particlePt) / track.sigma1Pt();
            for (auto i = 0u; i < nRepetitions; ++i) {
              histos.fill(HIST("QA/tracks/pull1Pt"), particlePt, pull, (track.sign() > 0 ? NPullClasses : 0) + pullClass);
            }
          }
          forEachDir([&](auto dir) {
            constexpr int Dir = decltype(dir)::value;
            if (isTrueEvent(Dir)) {
              for (auto i = 0u; i < nRepetitions; ++i) {
                histos.fill(HIST(ClassDir[Dir]) + HIST("QA/tracks/deltaPt"), track.pt(), std::abs(relDeltaPt));
                histos.fill(HIST(ClassDir[Dir]) + HIST("QA/tracks/deltaPtSigned"), track.pt(), relDeltaPt);
              }
            }
          });
        }
      }
    }
    if constexpr (IS_MC) {
      if (track.has_mcParticle()) {
        foundParticles.push_back(track.mcParticleId());
        if (isNominal) { // tracks and collisions per particle over all reco collisions of the mc event
          auto& entry = tracksPerParticle[track.mcParticleId()];
          if (entry.nTracks == 0) {
            entry.pt = track.template mcParticle_as<P>().pt();
          }
          ++entry.nTracks;
          if (entry.lastCollision != track.collisionId()) {
            ++entry.nCollisions;
            entry.lastCollision = track.collisionId();
          }
        }
      }
    }

    for (auto i = 0u; i < nRepetitions; ++i) {
      histos.fill(HIST("multPtSpec_trk_meas"), vars.multMeas, track.pt());
      if constexpr (!IS_MC) {
        if (doprocessData) {
          histos.fill(HIST("centFT0CPtSpec_trk_meas"), vars.centFT0C, track.pt());
          histos.fill(HIST("centFT0MPtSpec_trk_meas"), vars.centFT0M, track.pt());
        }
      }

      if constexpr (IS_MC) {
        forEachDir([&](auto dir) {
          constexpr int Dir = decltype(dir)::value;
          if (!isTrueEvent(Dir)) {
            histos.fill(HIST(ClassDir[Dir]) + HIST("multPtSpec_trk_meas_evtcont"), vars.multMeas, track.pt());
            return;
          }
          histos.fill(HIST(ClassDir[Dir]) + HIST("multPtSpec_trk_inter"), vars.multTrue, track.pt());
          if (isValidParticle) {
            if (!vars.isChargedPrimary) {
              histos.fill(HIST(ClassDir[Dir]) + HIST("multPtSpec_trk_sec_meas"), vars.multMeas, track.pt());
            } else {
              const auto& particle = track.template mcParticle_as<P>();
              histos.fill(HIST(ClassDir[Dir]) + HIST("multCorrel_prim"), vars.multMeas, vars.multTrue);
              histos.fill(HIST(ClassDir[Dir]) + HIST("ptCorrel_prim"), track.pt(), particle.pt());
              histos.fill(HIST(ClassDir[Dir]) + HIST("multPtSpec_prim_meas"), vars.multTrue, particle.pt());
              if (isNominal) {
                histos.fill(HIST(ClassDir[Dir]) + HIST("QA/tracks/primRecoRun"), primRecoRunX[Dir], particle.pt());
              }
              histos.fill(HIST(ClassDir[Dir]) + HIST("multPtSpec_trk_prim_meas"), vars.multMeas, track.pt());
            }
          } else if (isPileup) {
            histos.fill(HIST(ClassDir[Dir]) + HIST("multPtSpec_trk_pileup_meas"), vars.multMeas, track.pt());
          }
        });
      }
    }
  }

  std::unordered_map<int32_t, int> nTracksPerParticle;
  for (const auto& mcParticleID : foundParticles) {
    ++nTracksPerParticle[mcParticleID];
  }
  for (const auto& entry : nTracksPerParticle) {
    histos.fill(HIST("track_ambiguity"), entry.second);
  }
}
