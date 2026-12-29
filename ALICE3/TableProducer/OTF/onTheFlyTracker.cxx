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

/// \file onTheFlyTracker.cxx
///
/// \brief LUT-based on-the-fly analysis task-level tracking
///
/// This task allows for the calculation of aod::collisions and aod::Tracks in a synthetic manner,
/// smearing MC particles with very configurable settings. This will allow for the usage of
/// custom LUTs (obtained through separate studies) and the subsequent estimate of the performance
/// of a future detector even in very statistics-hungry analyses.
///
/// \author David Dobrigkeit Chinellato, UNICAMP
/// \author Nicolò Jacazio <nicolo.jacazio@cern.ch>, UniBo
/// \author Roberto Preghenella preghenella@bo.infn.it
///

#include "ALICE3/Core/Decayer.h"
#include "ALICE3/Core/DetLayer.h"
#include "ALICE3/Core/FastTracker.h"
#include "ALICE3/Core/FlatTrackSmearer.h"
#include "ALICE3/Core/GeometryContainer.h"
#include "ALICE3/Core/OTFParticle.h"
#include "ALICE3/Core/SecondaryTrackSmearer.h"
#include "ALICE3/Core/TrackUtilities.h"
#include "ALICE3/DataModel/OTFCollision.h"
#include "ALICE3/DataModel/OTFStrangeness.h"
#include "ALICE3/DataModel/collisionAlice3.h"
#include "ALICE3/DataModel/tracksAlice3.h"
#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <CommonDataFormat/InteractionRecord.h>
#include <CommonDataFormat/TimeStamp.h>
#include <CommonUtils/ConfigurableParam.h>
#include <DCAFitter/DCAFitterN.h>
#include <DataFormatsParameters/GRPMagField.h>
#include <DetectorsBase/MatLayerCylSet.h>
#include <DetectorsBase/Propagator.h>
#include <DetectorsVertexing/PVertexer.h>
#include <DetectorsVertexing/PVertexerHelpers.h>
#include <DetectorsVertexing/PVertexerParams.h>
#include <Field/MagneticField.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/DataTypes.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>
#include <MathUtils/Primitive2D.h>
#include <MathUtils/Utils.h>
#include <ReconstructionDataFormats/DCA.h>
#include <ReconstructionDataFormats/GlobalTrackID.h>
#include <ReconstructionDataFormats/PID.h>
#include <ReconstructionDataFormats/PrimaryVertex.h>
#include <ReconstructionDataFormats/Track.h>
#include <ReconstructionDataFormats/TrackParametrization.h>
#include <SimulationDataFormat/InteractionSampler.h>
#include <SimulationDataFormat/MCCompLabel.h>
#include <SimulationDataFormat/MCEventLabel.h>

#include <TGenPhaseSpace.h>
#include <TGeoGlobalMagField.h>
#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <TLorentzVector.h>
#include <TMCProcess.h>
#include <TMath.h>
#include <TPDGCode.h>
#include <TRandom3.h>
#include <TString.h>

#include <sys/types.h>

#include <RtypesCore.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <iterator>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using std::array;

enum TrackType {
  kNone = 0,
  kRecoPrimary,
  kGhostPrimary,
  kRecoV0Daug,
  kGhostV0Daug,
  kRecoCasc,
  kGenCasc,
  kRecoCascDaug,
  kGenCascDaug,
  kNTrackTypes,
};

struct OnTheFlyTracker {
  Produces<aod::Collisions> tableCollisions;
  Produces<aod::McCollisionLabels> tableMcCollisionLabels;
  Produces<aod::StoredTracks> tableStoredTracks;
  Produces<aod::TracksExtension> tableTracksExtension;
  Produces<aod::StoredTracksCov> tableStoredTracksCov;
  Produces<aod::TracksCovExtension> tableTracksCovExtension;
  Produces<aod::McTrackLabels> tableMcTrackLabels;
  Produces<aod::TracksDCA> tableTracksDCA;
  Produces<aod::TracksDCACov> tableTracksDCACov;
  Produces<aod::CollisionsAlice3> tableCollisionsAlice3;
  Produces<aod::TracksAlice3> tableTracksAlice3;
  Produces<aod::TracksExtraA3> tableTracksExtraA3;
  Produces<aod::UpgradeCascades> tableUpgradeCascades;
  Produces<aod::OTFLUTConfigId> tableOTFLUTConfigId;
  Produces<aod::UpgradeV0s> tableUpgradeV0s;
  Produces<aod::UpgradeCascadeMcLabels> tableUpgradeCascadeMcLabels;

  // optionally produced, empty (to be tuned later)
  Produces<aod::StoredTracksExtra_002> tableStoredTracksExtra; // base table, extend later
  Produces<aod::TrackSelection> tableTrackSelection;
  Produces<aod::TrackSelectionExtension> tableTrackSelectionExtension;

  Configurable<int> seed{"seed", 0, "TGenPhaseSpace seed"};
  Configurable<float> maxEta{"maxEta", 1.5, "maximum eta to consider viable"};
  Configurable<float> multEtaRange{"multEtaRange", 0.8, "eta range to compute the multiplicity"};
  Configurable<float> minPt{"minPt", 0.1, "minimum pt to consider viable"};
  Configurable<bool> enablePrimarySmearing{"enablePrimarySmearing", false, "Enable smearing of primary particles"};
  Configurable<bool> enableSecondarySmearing{"enableSecondarySmearing", false, "Enable smearing of weak decay daughters"};
  struct : ConfigurableGroup {
    std::string prefix = "secondaryLutSettings";
    Configurable<bool> useSecondaryLUT{"useSecondaryLUT", false, "Use secondary ROOT LUTs instead of FastTracker for weak decay daughters"};
    Configurable<bool> useNearestValidCell{"useNearestValidCell", false, "Use the nearest valid secondary LUT cell when the requested cell is invalid"};
    Configurable<int> maxFallbackDistance{"maxFallbackDistance", 2, "Maximum distance in bin units for the secondary LUT fallback"};
  } secondaryLutSettings;
  Configurable<int> minFindableSiliconLayers{"minFindableSiliconLayers", 0, "Min. number of crossed tracking layers of a findable secondary: set to 0 to count all generated"};
  Configurable<bool> enableNucleiSmearing{"enableNucleiSmearing", false, "Enable smearing of nuclei"};
  Configurable<bool> enablePrimaryVertexing{"enablePrimaryVertexing", true, "Enable primary vertexing"};
  Configurable<std::string> primaryVertexOption{"primaryVertexOption", "pvertexer.maxChi2TZDebris=10;pvertexer.acceptableScale2=9;pvertexer.minScale2=2;pvertexer.timeMarginVertexTime=1.3;;pvertexer.maxChi2TZDebris=40;pvertexer.maxChi2Mean=12;pvertexer.maxMultRatDebris=1.;pvertexer.addTimeSigma2Debris=1e-2;pvertexer.meanVertexExtraErrSelection=0.03;", "Option for the primary vertexer"};
  Configurable<bool> interpolateLutEfficiencyVsNch{"interpolateLutEfficiencyVsNch", true, "interpolate LUT efficiency as f(Nch)"};

  Configurable<bool> populateTracksDCA{"populateTracksDCA", true, "populate TracksDCA table"};
  Configurable<bool> populateTracksDCACov{"populateTracksDCACov", false, "populate TracksDCACov table"};
  Configurable<bool> populateTracksExtra{"populateTracksExtra", false, "populate TrackExtra table (legacy)"};
  Configurable<bool> populateTrackSelection{"populateTrackSelection", false, "populate TrackSelection table (legacy)"};

  Configurable<bool> processUnreconstructedTracks{"processUnreconstructedTracks", false, "process (smear) unreco-ed tracks"};
  Configurable<bool> allowSmearingFailures{"allowSmearingFailures", false, "keep tracks with MC parameters if LUT smearing fails (no valid LUT entry or NaN); only the efficiency rejects tracks"};
  Configurable<bool> doExtraQA{"doExtraQA", false, "do extra 2D QA plots"};
  Configurable<bool> extraQAwithoutDecayDaughters{"extraQAwithoutDecayDaughters", false, "remove decay daughters from qa plots (yes/no)"};

  struct : ConfigurableGroup {
    ConfigurableAxis axisMomentum{"axisMomentum", {VARIABLE_WIDTH, 0.0f, 0.1f, 0.2f, 0.3f, 0.4f, 0.5f, 0.6f, 0.7f, 0.8f, 0.9f, 1.0f, 1.1f, 1.2f, 1.3f, 1.4f, 1.5f, 1.6f, 1.7f, 1.8f, 1.9f, 2.0f, 2.2f, 2.4f, 2.6f, 2.8f, 3.0f, 3.2f, 3.4f, 3.6f, 3.8f, 4.0f, 4.4f, 4.8f, 5.2f, 5.6f, 6.0f, 6.5f, 7.0f, 7.5f, 8.0f, 9.0f, 10.0f, 11.0f, 12.0f, 13.0f, 14.0f, 15.0f, 17.0f, 19.0f, 21.0f, 23.0f, 25.0f, 30.0f, 35.0f, 40.0f, 50.0f}, "#it{p} (GeV/#it{c})"};
    ConfigurableAxis axisNVertices{"axisNVertices", {20, -0.5, 19.5}, "N_{vertices}"};
    ConfigurableAxis axisDeltaVtxCoord{"axisDeltaVtxCoord", {100, -5., 5}, "Delta Vtx coord (cm)"};
    ConfigurableAxis axisDeltaMultPVRecoGen{"axisDeltaMultPVRecoGen", {51, -25, 25}, "Delta Multiplicity_{PV} (cm)"};
    ConfigurableAxis axisVtxMult{"axisVtxMult", {101, 0, 100}, "Vertex Multiplicity"};
    ConfigurableAxis axisMultiplicity{"axisMultiplicity", {100, -0.5, 99.5}, "N_{contributors}"};
    ConfigurableAxis axisVertexZ{"axisVertexZ", {40, -20, 20}, "vertex Z (cm)"};
    ConfigurableAxis axisDCA{"axisDCA", {400, -200, 200}, "DCA (#mum)"};
    ConfigurableAxis axisX{"axisX", {250, -50, 200}, "track X (cm)"};
    ConfigurableAxis axisDecayRadius{"axisDecayRadius", {55, 0.01, 100}, "Decay radius (cm)"};
    ConfigurableAxis axisEta{"axisEta", {50, -2.5f, 2.5f}, "#eta"};
    ConfigurableAxis axisK0Mass{"axisK0Mass", {200, 0.4f, 0.6f}, ""};
    ConfigurableAxis axisLambdaMass{"axisLambdaMass", {200, 1.101f, 1.131f}, ""};
    ConfigurableAxis axisXiMass{"axisXiMass", {200, 1.22f, 1.42f}, ""};

    ConfigurableAxis axisPtRes{"axisPtRes", {200, -0.4f, 0.4f}, "#Delta p_{T} / Reco p_{T}"};
    ConfigurableAxis axisDeltaPt{"axisDeltaPt", {200, -1.0f, +1.0f}, "#Delta p_{T}"};
    ConfigurableAxis axisDeltaEta{"axisDeltaEta", {200, -0.5f, +0.5f}, "#Delta #eta"};

    ConfigurableAxis axisRadius{"axisRadius", {2500, 0.0f, +250.0f}, "R (cm)"};
    ConfigurableAxis axisZ{"axisZ", {100, -250.0f, +250.0f}, "Z (cm)"};

    ConfigurableAxis axisNphotons{"axisNphotons", {10, 0.5f, 10.5f}, "N_{#gamma}"};
    ConfigurableAxis axisBRenergyLoss{"axisBRenergyLoss", {500, 0.0f, 1.0f}, "#Delta p / p"};
  } axes;

  // for topo var QA
  struct : ConfigurableGroup {
    std::string prefix = "fastTrackerSettings"; // JSON group name
    Configurable<int> minSiliconHits{"minSiliconHits", 6, "minimum number of silicon hits to accept track"};
    Configurable<int> minSiliconHitsForKinkReco{"minSiliconHitsForKinkReco", 4, "minimum number of silicon hits to accept track"};
    Configurable<int> minSiliconHitsIfTPCUsed{"minSiliconHitsIfTPCUsed", 2, "minimum number of silicon hits to accept track in case TPC info is present"};
    Configurable<int> minTPCClusters{"minTPCClusters", 70, "minimum number of TPC hits necessary to consider minSiliconHitsIfTPCUsed"};
    Configurable<bool> applyZacceptance{"applyZacceptance", false, "apply z limits to detector layers or not"};
    Configurable<bool> applyMSCorrection{"applyMSCorrection", true, "apply ms corrections for secondaries or not"};
    Configurable<bool> applyElossCorrection{"applyElossCorrection", true, "apply eloss corrections for secondaries or not"};
  } fastTrackerSettings; // allows for gap between peak and bg in case someone wants to

  struct : ConfigurableGroup {
    std::string prefix = "fastPrimaryTrackerSettings";
    Configurable<bool> fastTrackShortLivedParticles{"fastTrackShortLivedParticles", false, "Use fasttracker for short lived tracks"};
    Configurable<bool> fastTrackPrimaries{"fastTrackPrimaries", false, "Use fasttracker for primary tracks. Enable with care"};
    Configurable<int> minSiliconHits{"minSiliconHits", 4, "minimum number of silicon hits to accept track"};
    Configurable<bool> applyZacceptance{"applyZacceptance", false, "apply z limits to detector layers or not"};
    Configurable<bool> applyMSCorrection{"applyMSCorrection", true, "apply ms corrections for secondaries or not"};
    Configurable<bool> applyElossCorrection{"applyElossCorrection", true, "apply eloss corrections for secondaries or not"};
  } fastPrimaryTrackerSettings;

  struct : ConfigurableGroup {
    std::string prefix = "cascadeDecaySettings"; // Cascade decay settings
    Configurable<bool> decayXi{"decayXi", false, "Manually decay Xi and fill tables with daughters"};
    Configurable<bool> findXi{"findXi", false, "if decayXi on, find Xi and fill Tracks table also with Xi"};
    Configurable<bool> trackXi{"trackXi", false, "if findXi on, attempt to track Xi"};
    Configurable<bool> doXiQA{"doXiQA", false, "QA plots for when treating Xi"};
    Configurable<int> minStraTrackHits{"minStraTrackHits", 1, "if trackXi, set min strangeness tracking hits"};
    Configurable<int> doKinkReco{"doKinkReco", 0, "Flag for kink reco setting: 0 - disabled, 1 - complementary, 2 - only"};
    Configurable<float> maxEtaDaughters{"maxEtaDaughters", 999.f, "max |eta| of Xi daughters (bachelor, pos, neg) to consider viable"};
  } cascadeDecaySettings;

  struct : ConfigurableGroup {
    std::string prefix = "v0DecaySettings"; // Cascade decay settings
    Configurable<bool> decayV0{"decayV0", false, "Manually decay V0 and fill tables with daughters"};
    Configurable<bool> findV0{"findV0", false, "if decayV0 on, find V0 and fill Tracks table also with Xi"};
    Configurable<bool> doV0QA{"doV0QA", false, "QA plots for when treating V0"};
  } v0DecaySettings;

  struct : ConfigurableGroup {
    std::string prefix = "cfgFitter";
    Configurable<bool> propagateToPCA{"propagateToPCA", false, "create tracks version propagated to PCA"};
    Configurable<double> maxR{"maxR", 200., "reject PCA's above this radius"};
    Configurable<double> minParamChange{"minParamChange", 1.e-3, "stop iterations if largest change of any X is smaller than this"};
    Configurable<double> minRelChi2Change{"minRelChi2Change", 0.9, "stop iterations is chi2/chi2old > this"};
    Configurable<double> maxDZIni{"maxDZIni", 1e9, "reject (if>0) PCA candidate if tracks DZ exceeds threshold"};
    Configurable<double> maxDXYIni{"maxDXYIni", 4, "reject (if>0) PCA candidate if tracks DXY exceeds threshold"};
    Configurable<double> maxVtxChi2{"maxVtxChi2", 1e9, "reject (if>0) vtx. chi2 above this value"};
    Configurable<bool> useAbsDCA{"useAbsDCA", true, "Minimise abs. distance rather than chi2"};
    Configurable<bool> useWeightedFinalPCA{"useWeightedFinalPCA", false, "Recalculate vertex position using track covariances, effective only if useAbsDCA is true"};
  } cfgFitter;

  struct : ConfigurableGroup {
    std::string prefix = "cfgBR"; // configuration for bremsstrahlung
    Configurable<bool> radiateBR{"radiateBR", false, "simulate bremsstrahlung"};
    Configurable<bool> doBRQA{"doBRQA", false, "Do QA for bremsstrahlung"};
    Configurable<float> minEnergyFraction{"minEnergyFraction", 0.001f, "Minimum energy fraction a bremsstrahlung photon can carry"};
    Configurable<float> maxEnergyFraction{"maxEnergyFraction", 0.95f, "Maximum energy fraction a bremsstrahlung photon can carry"};
    Configurable<float> radiationStrength{"radiationStrength", 1e-6f, "Strenght of the bremsstrahlung radiation"};
  } cfgBR;

  using PVertex = o2::dataformats::PrimaryVertex;

  // for secondary vertex finding
  o2::vertexing::DCAFitterN<2> fitter;

  // FastTracker machinery
  std::vector<std::unique_ptr<o2::fastsim::FastTracker>> fastTracker;

  // V0 names for filling histograms
  static constexpr int NtypesV0 = 3;
  static constexpr std::array<const char*, NtypesV0> NameV0s = {"K0", "Lambda", "AntiLambda"};

  // Class to hold the track information for the O2 vertexing
  class TrackAlice3 : public o2::track::TrackParCov
  {
    using TimeEst = o2::dataformats::TimeStampWithError<float, float>;

   public:
    TrackAlice3() = default;
    ~TrackAlice3() = default;
    TrackAlice3(const TrackAlice3& src) = default;
    TrackAlice3(const o2::track::TrackParCov& src, const int64_t label,
                const float time = 0,
                const float timeError = 1,
                bool decayDauInput = false,
                bool isPVContributorInput = false,
                bool weakDecayDauInput = false,
                int isUsedInCascadingInput = 0,
                int nSiliconHitsInput = 0,
                int nTPCHitsInput = 0,
                TrackType trackTypeInput = TrackType::kRecoPrimary) : o2::track::TrackParCov(src),
                                                                      mcLabel{label},
                                                                      timeEst{time, timeError},
                                                                      isDecayDau(decayDauInput),
                                                                      isPVContributor(isPVContributorInput),
                                                                      isWeakDecayDau(weakDecayDauInput),
                                                                      isUsedInCascading(isUsedInCascadingInput),
                                                                      nSiliconHits(nSiliconHitsInput),
                                                                      nTPCHits(nTPCHitsInput),
                                                                      trackType(trackTypeInput) {}
    [[nodiscard]] const TimeEst& getTimeMUS() const { return timeEst; }
    int64_t mcLabel = -1;         ///< MC label of the track
    TimeEst timeEst;              ///< time estimate in ns
    bool isDecayDau = false;      ///< is a decay daughter
    bool isPVContributor = false; ///< track is PV contributor
    bool isWeakDecayDau = false;  ///< is a weak decay daughter
    int isUsedInCascading = 0;    ///< 0: not at all, 1: is a cascade, 2: is a bachelor, 3: is a pion, 4: is a proton
    int nSiliconHits = 0;         ///< number of silicon hits
    int nTPCHits = 0;             ///< number of TPC hits
    TrackType trackType = TrackType::kNone;
    float trackIU = -1.f; ///< radius of the innermost hit (-1 if not available)
    float trackOU = -1.f; ///< radius of the outermost hit (-1 if not available)
  };

  // Helper struct to pass cascade information
  struct CascadeCandidate {
    int cascadeTrackId; // track index in the Tracks table
    int positiveId;     // track index in the Tracks table
    int negativeId;     // track index in the Tracks table
    int bachelorId;     // track index in the Tracks table

    float pt;
    float eta;
    float dcaV0dau;
    float dcacascdau;
    float v0radius;
    float cascradius;
    float cascradiusMC;

    // for tracking
    int findableClusters;
    int foundClusters;

    float mLambda;
    float mXi;
  };
  CascadeCandidate thisCascade{};

  // Helper struct to pass V0 information
  struct V0Candidate {
    int positiveId;   // track index in the Tracks table
    int negativeId;   // track index in the Tracks table
    int mcParticleId; // mc particle index

    float pt;

    float dcaV0dau;
    float v0radius;

    float mLambda;
    float mAntiLambda;
    float mK0;
  };
  V0Candidate thisV0{};
  // Constants
  static constexpr int NDim3D = 3;
  static constexpr int NV0Prongs = 2;
  static constexpr int NCascProngs = 3;
  static constexpr std::array<const char*, NCascProngs> CascadeProngNames = {"Bachelor", "Negative", "Positive"};

  static constexpr std::array<int, 3> V0PDGs = {PDG_t::kK0Short,
                                                PDG_t::kLambda0,
                                                PDG_t::kLambda0Bar};

  static constexpr std::array<int, 5> LongLivedHandledPDGs = {PDG_t::kElectron,
                                                              PDG_t::kMuonMinus,
                                                              PDG_t::kPiPlus,
                                                              PDG_t::kKPlus,
                                                              PDG_t::kProton};

  static constexpr std::array<int, 5> ShortLivedHandledPDGs = {PDG_t::kSigmaPlus,
                                                               PDG_t::kSigmaMinus,
                                                               PDG_t::kXiMinus,
                                                               PDG_t::kOmegaMinus};

  static constexpr std::array<int, 4> NucleiPDGs = {o2::constants::physics::kDeuteron,
                                                    o2::constants::physics::kTriton,
                                                    o2::constants::physics::kHelium3,
                                                    o2::constants::physics::kAlpha};

  // Primary vertexing QA
  std::pair<float, float> vertexReconstructionEfficiencyCounters = {0, 0}; // {nVerticesWithMoreThan2Contributors, nVerticesReconstructed}

  // necessary for particle charges
  Service<o2::framework::O2DatabasePDG> pdgDB{};

  // for handling basic QA histograms if requested
  HistogramRegistry histos{"Histos", {}, OutputObjHandlingPolicy::AnalysisObject};
  std::map<std::string, HistPtr> histPointers;
  std::string histPath;

  o2::base::Propagator::MatCorrType matCorr = o2::base::Propagator::MatCorrType::USEMatCorrNONE;

  // Track smearer array, one per geometry
  std::vector<std::unique_ptr<o2::fastsim::TrackSmearer>> mSmearer;
  std::vector<std::unique_ptr<o2::fastsim::SecondaryTrackSmearer>> mSecondarySmearer;
  // Configuration defined at init time
  o2::fastsim::GeometryContainer mGeoContainer;
  float mMagneticField = 0.0f;
  int icfg{};

  // For processing and vertexing
  std::vector<TrackAlice3> recoPrimaries;
  std::vector<TrackAlice3> ghostPrimaries;
  std::vector<TrackAlice3> tracksAlice3;
  std::vector<TrackAlice3> ghostTracksAlice3;
  std::vector<o2::InteractionRecord> bcData;
  o2::steer::InteractionSampler irSampler;
  o2::vertexing::PVertexer vertexer;
  std::vector<CascadeCandidate> cascadesAlice3;
  std::vector<V0Candidate> v0sAlice3;

  // For TGenPhaseSpace seed
  TRandom3 rand;
  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  o2::upgrade::Decayer decayer;

  // Time resolution constants
  static constexpr float TimeResolutionNs = 100.f; // ns
  static constexpr float NsToMus = 1e-3f;
  static constexpr float TimeResolutionUs = TimeResolutionNs * NsToMus; // us

  static constexpr float CmToUm = 1e+4f;
  static constexpr int MinTracksForReconstructingPV = 2;

  o2::dataformats::DCA dcaInfo;

  // histograms of the current configuration: the name without the histPath prefix
  template <typename T>
  std::shared_ptr<T> getHist(const std::string& name)
  {
    return std::get<std::shared_ptr<T>>(histPointers.at(histPath + name));
  }

  template <typename T, typename... Args>
  void fillHist(const std::string& name, Args&&... args)
  {
    fillHistFullName<T>(histPath + name, std::forward<Args>(args)...);
  }

  void insertHist(const std::string& name, const std::string& title, HistType type, const std::vector<AxisSpec>& axisSpecs)
  {
    insertHistFullName(histPath + name, title, type, axisSpecs);
  }

  template <typename T, typename... Args>
  void fillHistFullName(const std::string& fullName, Args&&... args)
  {
    const auto it = histPointers.find(fullName);
    if (it == histPointers.end()) {
      LOG(fatal) << "Histogram " << fullName << " not found!";
    }
    std::get<std::shared_ptr<T>>(it->second)->Fill(std::forward<Args>(args)...);
  }

  void insertHistFullName(const std::string& fullName, const std::string& title, HistType type, const std::vector<AxisSpec>& axisSpecs)
  {
    histPointers[fullName] = histos.add(fullName.c_str(), title.c_str(), type, axisSpecs);
  }

  bool smearSecondaryWithLUT(const o2::track::TrackParCov& productionTrack,
                             o2::track::TrackParCov& track,
                             int pdg, float dNdEta, int& nHits,
                             std::array<float, 2>& hitRadii, bool* wasSmeared = nullptr)
  {
    if (wasSmeared) {
      *wasSmeared = false;
    }
    const auto& smearer = mSecondarySmearer[icfg];
    if (!smearer->hasTable(pdg)) {
      return false;
    }
    std::array<float, 3> productionPosition{};
    productionTrack.getXYZGlo(productionPosition);
    const float productionRadius = std::hypot(productionPosition[0], productionPosition[1]);
    nHits = smearer->sampleNHits(track, pdg, dNdEta, productionRadius);

    // The LUT supplies multiplicities only. Keep the geometric radii and use
    // the crossing count for legacy tables and bins without hit statistics.
    const auto hits = fastTracker[icfg]->countSiliconLayerHits(productionTrack);
    if (hits.count < 0) {
      LOG(error) << "Failed to count secondary silicon hits for PDG " << pdg;
      return false;
    }
    if (nHits < 0) {
      nHits = hits.count;
    }
    hitRadii = nHits == 0 ? std::array{-1.f, -1.f} : std::array{hits.innerRadius, hits.outerRadius};
    return smearer->smearTrack(track, pdg, dNdEta, productionRadius, nHits, wasSmeared);
  }

  void init(o2::framework::InitContext& initContext)
  {
    LOG(info) << "Initializing OnTheFlyTracker task";
    ccdb->setURL("http://alice-ccdb.cern.ch");
    ccdb->setTimestamp(-1);
    mGeoContainer.setCcdbManager(ccdb.operator->());
    mGeoContainer.init(initContext);

    if (secondaryLutSettings.useSecondaryLUT && !enableSecondarySmearing) {
      LOG(fatal) << "useSecondaryLUT requires enableSecondarySmearing";
    }
    const int nGeometries = mGeoContainer.getNumberOfConfigurations();
    mMagneticField = mGeoContainer.getFloatValue(0, "global", "magneticfield");
    decayer.setBField(mMagneticField);
    for (int igeo = 0; igeo < nGeometries; ++igeo) {
      if (secondaryLutSettings.useSecondaryLUT && mGeoContainer.getFloatValue(igeo, "global", "magneticfield") != mMagneticField) {
        LOG(fatal) << "Secondary LUT tracking requires the same magnetic field for all geometries";
      }
      histPath = "Configuration_" + std::to_string(igeo) + "/";
      mSmearer.emplace_back(std::make_unique<o2::fastsim::TrackSmearer>());
      mSmearer[igeo]->setCcdbManager(ccdb.operator->());
      std::map<std::string, std::string> globalConfiguration = mGeoContainer.getConfiguration(igeo, "global");
      if (secondaryLutSettings.useSecondaryLUT) {
        mSecondarySmearer.emplace_back(std::make_unique<o2::fastsim::SecondaryTrackSmearer>());
        auto& smearer = *mSecondarySmearer.back();
        smearer.setCcdbManager(ccdb.operator->());
        smearer.interpolateEfficiency(interpolateLutEfficiencyVsNch.value);
        smearer.skipUnreconstructed(!processUnreconstructedTracks.value);
        smearer.allowSmearingFailures(allowSmearingFailures.value);
        smearer.setNearestValidCellFallback(secondaryLutSettings.useNearestValidCell.value, secondaryLutSettings.maxFallbackDistance.value);
        const std::map<std::string, int> species = {{"secondaryLutEl", kElectron},
                                                    {"secondaryLutMu", kMuonMinus},
                                                    {"secondaryLutPi", kPiPlus},
                                                    {"secondaryLutKa", kKPlus},
                                                    {"secondaryLutPr", kProton},
                                                    {"secondaryLutDe", o2::constants::physics::kDeuteron},
                                                    {"secondaryLutTr", o2::constants::physics::kTriton},
                                                    {"secondaryLutHe3", o2::constants::physics::kHelium3},
                                                    {"secondaryLutAl", o2::constants::physics::kAlpha}};
        int loaded = 0;
        for (const auto& entry : globalConfiguration) {
          if (!entry.first.starts_with("secondaryLut")) {
            continue;
          }
          const auto found = species.find(entry.first);
          if (found == species.end()) {
            LOG(fatal) << "Unknown secondary LUT entry " << entry.first;
            continue;
          }
          std::string filename = entry.second;
          const auto first = filename.find_first_not_of(" \t\r\n");
          if (first == std::string::npos) {
            LOG(fatal) << "Empty secondary LUT filename for " << entry.first;
            continue;
          }
          filename = filename.substr(first, filename.find_last_not_of(" \t\r\n") - first + 1);

          if (!smearer.loadTable(found->second, filename.c_str())) {
            LOG(fatal) << "Failed to load secondary LUT " << entry.first << " from " << filename;
          }

          // Check compatibility with the configured magnetic field
          const auto* lut = smearer.getLUT(found->second);
          constexpr float fieldTolerance = 1.e-3f; // kG

          if (!lut || !std::isfinite(lut->getField()) || std::abs(lut->getField() - mMagneticField) > fieldTolerance) {
            LOG(fatal) << "Incompatible magnetic field for secondary LUT "
                       << entry.first << " from " << filename
                       << ": LUT Bz = "
                       << (lut ? lut->getField() : 0.f)
                       << " kG, configured Bz = "
                       << mMagneticField << " kG";
          }
          ++loaded;
        }
        if (loaded == 0) {
          LOG(fatal) << "No secondary LUTs configured for geometry " << igeo;
        }
      }
      if (enablePrimarySmearing) {
        // load LUTs for primaries
        for (const auto& entry : globalConfiguration) {
          int pdg = 0;
          if (!entry.first.starts_with("lut")) {
            continue;
          }
          if (entry.first.find("lutEl") != std::string::npos) {
            pdg = kElectron;
          } else if (entry.first.find("lutMu") != std::string::npos) {
            pdg = kMuonMinus;
          } else if (entry.first.find("lutPi") != std::string::npos) {
            pdg = kPiPlus;
          } else if (entry.first.find("lutKa") != std::string::npos) {
            pdg = kKPlus;
          } else if (entry.first.find("lutPr") != std::string::npos) {
            pdg = kProton;
          } else if (entry.first.find("lutDe") != std::string::npos) {
            pdg = o2::constants::physics::kDeuteron;
          } else if (entry.first.find("lutTr") != std::string::npos) {
            pdg = o2::constants::physics::kTriton;
          } else if (entry.first.find("lutHe3") != std::string::npos) {
            pdg = o2::constants::physics::kHelium3;
          } else if (entry.first.find("lutAl") != std::string::npos) {
            pdg = o2::constants::physics::kAlpha;
          }

          std::string filename = entry.second;
          if (pdg == 0) {
            LOG(fatal) << "Unknown LUT entry " << entry.first << " for global configuration";
          }
          LOG(info) << "Loading LUT for pdg " << pdg << " for config " << igeo << " from provided file '" << filename << "'";
          if (filename.empty()) {
            LOG(warning) << "No LUT file passed for pdg " << pdg << ", skipping.";
          }
          // strip from leading/trailing spaces
          filename.erase(0, filename.find_first_not_of(" "));
          filename.erase(filename.find_last_not_of(" ") + 1);
          if (filename.empty()) {
            LOG(warning) << "No LUT file passed for pdg " << pdg << ", skipping.";
          }
          if (!mSmearer[igeo]->loadTable(pdg, filename.c_str())) {
            LOG(fatal) << "Having issue with loading the LUT " << pdg << " " << filename;
          }
        }

        // interpolate efficiencies if requested to do so
        mSmearer[igeo]->interpolateEfficiency(interpolateLutEfficiencyVsNch.value);

        // smear un-reco'ed tracks if asked to do so
        mSmearer[igeo]->skipUnreconstructed(!processUnreconstructedTracks.value);

        // keep tracks with MC parameters if smearing fails, if asked to do so
        mSmearer[igeo]->allowSmearingFailures(allowSmearingFailures.value);

        insertHist("hPtGenerated", "hPtGenerated;#it{p}_{T} (GeV/c);Counts", kTH1D, {{axes.axisMomentum}});
        insertHist("hPhiGenerated", "hPhiGenerated;#phi (rad);Counts", kTH1D, {{100, 0.0f, o2::constants::math::TwoPI, "#phi (rad)"}});

        insertHist("hPtGeneratedEl", "hPtGeneratedEl;Gen #it{p}_{T} (GeV/c);Counts", kTH1D, {{axes.axisMomentum}});
        insertHist("hPtGeneratedPi", "hPtGeneratedPi;Gen #it{p}_{T} (GeV/c);Counts", kTH1D, {{axes.axisMomentum}});
        insertHist("hPtGeneratedKa", "hPtGeneratedKa;Gen #it{p}_{T} (GeV/c);Counts", kTH1D, {{axes.axisMomentum}});
        insertHist("hPtGeneratedPr", "hPtGeneratedPr;Gen #it{p}_{T} (GeV/c);Counts", kTH1D, {{axes.axisMomentum}});
        insertHist("hPtReconstructed", "hPtReconstructed;Reco #it{p}_{T} (GeV/c);Counts", kTH1D, {{axes.axisMomentum}});
        insertHist("hPtReconstructedEl", "hPtReconstructedEl;Reco #it{p}_{T} (GeV/c);Counts", kTH1D, {{axes.axisMomentum}});
        insertHist("hPtReconstructedPi", "hPtReconstructedPi;Reco #it{p}_{T} (GeV/c);Counts", kTH1D, {{axes.axisMomentum}});
        insertHist("hPtReconstructedKa", "hPtReconstructedKa;Reco #it{p}_{T} (GeV/c);Counts", kTH1D, {{axes.axisMomentum}});
        insertHist("hPtReconstructedPr", "hPtReconstructedPr;Reco #it{p}_{T} (GeV/c);Counts", kTH1D, {{axes.axisMomentum}});
      }

      if (enablePrimarySmearing && doExtraQA) {
        insertHist("hPtRes", "hPtRes;Gen #it{p}_{T} (GeV/c);(#it{p}_{T}^{reco} - #it{p}_{T}^{gen}) / #it{p}_{T}^{reco}", kTH2D, {{axes.axisMomentum}, {axes.axisDeltaPt}});
        insertHist("hDCAxy", "hDCAxy;Gen #it{p}_{T} (GeV/c);DCA_{xy} (#mum)", kTH2D, {{axes.axisMomentum}, {axes.axisDCA}});
        insertHist("hDCAz", "hDCAz;Gen #it{p}_{T} (GeV/c);DCA_{z} (#mum)", kTH2D, {{axes.axisMomentum}, {axes.axisDCA}});
        insertHist("hElPtRes", "hElPtRes;Gen #it{p}_{T} (GeV/c);(#it{p}_{T}^{reco} - #it{p}_{T}^{gen}) / #it{p}_{T}^{reco}", kTH2D, {{axes.axisMomentum}, {axes.axisDeltaPt}});
        insertHist("hElDCAxy", "hElDCAxy;Gen #it{p}_{T} (GeV/c);DCA_{xy} (#mum)", kTH2D, {{axes.axisMomentum}, {axes.axisDCA}});
        insertHist("hElDCAz", "hElDCAz;Gen #it{p}_{T} (GeV/c);DCA_{z} (#mum)", kTH2D, {{axes.axisMomentum}, {axes.axisDCA}});
        insertHist("hPiPtRes", "hPiPtRes;Gen #it{p}_{T} (GeV/c);(#it{p}_{T}^{reco} - #it{p}_{T}^{gen}) / #it{p}_{T}^{reco}", kTH2D, {{axes.axisMomentum}, {axes.axisDeltaPt}});
        insertHist("hPiDCAxy", "hPiDCAxy;Gen #it{p}_{T} (GeV/c);DCA_{xy} (#mum)", kTH2D, {{axes.axisMomentum}, {axes.axisDCA}});
        insertHist("hPiDCAz", "hPiDCAz;Gen #it{p}_{T} (GeV/c);DCA_{z} (#mum)", kTH2D, {{axes.axisMomentum}, {axes.axisDCA}});
        insertHist("hKaPtRes", "hKaPtRes;Gen #it{p}_{T} (GeV/c);(#it{p}_{T}^{reco} - #it{p}_{T}^{gen}) / #it{p}_{T}^{reco}", kTH2D, {{axes.axisMomentum}, {axes.axisDeltaPt}});
        insertHist("hKaDCAxy", "hKaDCAxy;Gen #it{p}_{T} (GeV/c);DCA_{xy} (#mum)", kTH2D, {{axes.axisMomentum}, {axes.axisDCA}});
        insertHist("hKaDCAz", "hKaDCAz;Gen #it{p}_{T} (GeV/c);DCA_{z} (#mum)", kTH2D, {{axes.axisMomentum}, {axes.axisDCA}});
        insertHist("hPrPtRes", "hPrPtRes;Gen #it{p}_{T} (GeV/c);(#it{p}_{T}^{reco} - #it{p}_{T}^{gen}) / #it{p}_{T}^{reco}", kTH2D, {{axes.axisMomentum}, {axes.axisDeltaPt}});
        insertHist("hPrDCAxy", "hPrDCAxy;Gen #it{p}_{T} (GeV/c);DCA_{xy} (#mum)", kTH2D, {{axes.axisMomentum}, {axes.axisDCA}});
        insertHist("hPrDCAz", "hPrDCAz;Gen #it{p}_{T} (GeV/c);DCA_{z} (#mum)", kTH2D, {{axes.axisMomentum}, {axes.axisDCA}});
      }

      if (enableSecondarySmearing && doExtraQA) {
        insertHist("hSecPtRes", "hSecPtRes;Gen #it{p}_{T} (GeV/c);(#it{p}_{T}^{reco} - #it{p}_{T}^{gen}) / #it{p}_{T}^{reco}", kTH2D, {{axes.axisMomentum}, {axes.axisDeltaPt}});
        insertHist("hSecPiPtRes", "hSecPiPtRes;Gen #it{p}_{T} (GeV/c);(#it{p}_{T}^{reco} - #it{p}_{T}^{gen}) / #it{p}_{T}^{reco}", kTH2D, {{axes.axisMomentum}, {axes.axisDeltaPt}});
        insertHist("hSecPrPtRes", "hSecPrPtRes;Gen #it{p}_{T} (GeV/c);(#it{p}_{T}^{reco} - #it{p}_{T}^{gen}) / #it{p}_{T}^{reco}", kTH2D, {{axes.axisMomentum}, {axes.axisDeltaPt}});
        insertHist("hSecPtResVsR", "hSecPtResVsR;Production radius #it{R} (cm);(#it{p}_{T}^{reco} - #it{p}_{T}^{gen}) / #it{p}_{T}^{reco}", kTH2D, {{axes.axisDecayRadius}, {axes.axisDeltaPt}});
        insertHist("hSecPiPtResVsR", "hSecPiPtResVsR;Production radius #it{R} (cm);(#it{p}_{T}^{reco} - #it{p}_{T}^{gen}) / #it{p}_{T}^{reco}", kTH2D, {{axes.axisDecayRadius}, {axes.axisDeltaPt}});
        insertHist("hSecPrPtResVsR", "hSecPrPtResVsR;Production radius #it{R} (cm);(#it{p}_{T}^{reco} - #it{p}_{T}^{gen}) / #it{p}_{T}^{reco}", kTH2D, {{axes.axisDecayRadius}, {axes.axisDeltaPt}});
        for (const auto& species : {"", "Pi", "Pr"}) {
          for (const auto& level : {"Gen", "Reco"}) {
            const std::string histName = std::string("hSec") + species + level;
            insertHist(histName, histName + ";Gen #it{p}_{T} (GeV/#it{c});Gen #it{#eta};Production radius #it{R} (cm)", kTH3D, {{axes.axisMomentum}, {axes.axisEta}, {axes.axisDecayRadius}});
          }
        }
      }

      // Collision QA
      insertHist("hPVz", "hPVz;Primary Vertex Z (cm);Counts", kTH1D, {{axes.axisVertexZ}});
      insertHist("hLUTMultiplicity", "hLUTMultiplicity;dN/d#eta;Counts", kTH1D, {{axes.axisMultiplicity}});
      insertHist("hSimMultiplicity", "hSimMultiplicity;Gen. multiplicity;Counts", kTH1D, {{axes.axisMultiplicity}});
      insertHist("hRecoMultiplicity", "hRecoMultiplicity;Reco Multiplicity;Counts", kTH1D, {{axes.axisMultiplicity}});

      if (enablePrimaryVertexing) {
        insertHist("hDeltaXPVRecoGen", "hDeltaXPVRecoGen;Delta X (reco - gen), cm", kTH2D, {{axes.axisDeltaVtxCoord, axes.axisMultiplicity}});
        insertHist("hDeltaYPVRecoGen", "hDeltaYPVRecoGen;Delta Y (reco - gen), cm", kTH2D, {{axes.axisDeltaVtxCoord, axes.axisMultiplicity}});
        insertHist("hDeltaZPVRecoGen", "hDeltaZPVRecoGen;Delta Z (reco - gen), cm", kTH2D, {{axes.axisDeltaVtxCoord, axes.axisMultiplicity}});
        insertHist("hDeltaMultPVRecoGen", "hDeltaMultPVRecoGen;Delta Multiplicity (reco - gen)", kTH1D, {{axes.axisDeltaMultPVRecoGen}});
        insertHist("hVtxMultGen", "hVtxMultGen;Generated Vertex Multiplicity", kTH1D, {{axes.axisVtxMult}});
        insertHist("hVtxMultReco", "hVtxMultReco;Reconstructed Vertex Multiplicity", kTH1D, {{axes.axisVtxMult}});
        insertHist("hVtxTrials", "hVtxTrials;Vertex Reconstruction Trials", kTH1D, {{2, -0.5, 1.5}});
        // Set the bin labels
        getHist<TH1>("hVtxTrials")->GetXaxis()->SetBinLabel(1, "Tried");
        getHist<TH1>("hVtxTrials")->GetXaxis()->SetBinLabel(2, "Succeeded");
      }

      if (enableSecondarySmearing ||
          fastPrimaryTrackerSettings.fastTrackPrimaries ||
          fastPrimaryTrackerSettings.fastTrackShortLivedParticles) {
        fastTracker.emplace_back(std::make_unique<o2::fastsim::FastTracker>());
        fastTracker[igeo]->setMagneticField(mMagneticField);
        fastTracker[igeo]->setApplyZacceptance(fastTrackerSettings.applyZacceptance);
        fastTracker[igeo]->setApplyMSCorrection(fastTrackerSettings.applyMSCorrection);
        fastTracker[igeo]->setApplyElossCorrection(fastTrackerSettings.applyElossCorrection);
        fastTracker[igeo]->addGenericDetector(mGeoContainer.getEntry(igeo), ccdb.operator->());
        fastTracker[igeo]->print(); // print fastTracker settings

        if (cascadeDecaySettings.doXiQA) {
          insertHist("hXiBuilding", "hXiBuilding", kTH1F, {{10, -0.5f, 9.5f}});
          getHist<TH1>("hXiBuilding")->GetXaxis()->SetBinLabel(1, "Generated");
          getHist<TH1>("hXiBuilding")->GetXaxis()->SetBinLabel(2, "Secondary smearing prong 0");
          getHist<TH1>("hXiBuilding")->GetXaxis()->SetBinLabel(3, "Secondary smearing prong 1");
          getHist<TH1>("hXiBuilding")->GetXaxis()->SetBinLabel(4, "Secondary smearing prong 2");
          getHist<TH1>("hXiBuilding")->GetXaxis()->SetBinLabel(5, "Not Nan");
          getHist<TH1>("hXiBuilding")->GetXaxis()->SetBinLabel(6, "Start Reco");
          getHist<TH1>("hXiBuilding")->GetXaxis()->SetBinLabel(7, "V0 fitter ok");
          getHist<TH1>("hXiBuilding")->GetXaxis()->SetBinLabel(8, "Kink fitter ok");

          insertHist("hGenXi", "hGenXi;Decay Radius;#it{p}_{T}", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
          insertHist("hRecoXi", "hRecoXi;Decay Radius;#it{p}_{T}", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});

          insertHist("hGenPiFromXi", "hGenPiFromXi;Decay Radius;#it{p}_{T}", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
          insertHist("hGenPiFromLa", "hGenPiFromLa;Decay Radius;#it{p}_{T}", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
          insertHist("hGenPrFromLa", "hGenPrFromLa;Decay Radius;#it{p}_{T}", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
          insertHist("hRecoPiFromXi", "hRecoPiFromXi;Decay Radius;#it{p}_{T}", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
          insertHist("hRecoPiFromLa", "hRecoPiFromLa;Decay Radius;#it{p}_{T}", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
          insertHist("hRecoPrFromLa", "hRecoPrFromLa;Decay Radius;#it{p}_{T}", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});

          // basic mass histograms to see if we're in business
          insertHist("hMassLambda", "hMassLambda;Mass;Counts", kTH1F, {{axes.axisLambdaMass}});
          insertHist("hMassXi", "hMassXi;Mass;Counts", kTH1F, {{axes.axisXiMass}});
          insertHist("h2dMassXi", "h2dMassXi;Mass;Counts", kTH2F, {{axes.axisXiMass}, {axes.axisMomentum}});

          // OTF strangeness tracking QA
          insertHist("hFoundVsFindable", "hFoundVsFindable;Found;Findable", kTH2F, {{10, -0.5f, 9.5f}, {10, -0.5f, 9.5f}});

          insertHist("h2dDCAxyCascade", "h2dDCAxyCascade;#it{p}_{T};DCA_{xy}", kTH2F, {axes.axisMomentum, axes.axisDCA});
          insertHist("h2dDCAxyCascadeBachelor", "h2dDCAxyCascadeBachelor;#it{p}_{T};DCA_{xy}", kTH2F, {axes.axisMomentum, axes.axisDCA});
          insertHist("h2dDCAxyCascadeNegative", "h2dDCAxyCascadeNegative;#it{p}_{T};DCA_{xy}", kTH2F, {axes.axisMomentum, axes.axisDCA});
          insertHist("h2dDCAxyCascadePositive", "h2dDCAxyCascadePositive;#it{p}_{T};DCA_{xy}", kTH2F, {axes.axisMomentum, axes.axisDCA});
          insertHist("h2dDCAzCascade", "h2dDCAzCascade;#it{p}_{T};DCA_{z}", kTH2F, {axes.axisMomentum, axes.axisDCA});
          insertHist("h2dDCAzCascadeBachelor", "h2dDCAzCascadeBachelor;#it{p}_{T};DCA_{z}", kTH2F, {axes.axisMomentum, axes.axisDCA});
          insertHist("h2dDCAzCascadeNegative", "h2dDCAzCascadeNegative;#it{p}_{T};DCA_{z}", kTH2F, {axes.axisMomentum, axes.axisDCA});
          insertHist("h2dDCAzCascadePositive", "h2dDCAzCascadePositive;#it{p}_{T};DCA_{z}", kTH2F, {axes.axisMomentum, axes.axisDCA});

          for (const auto& prongName : CascadeProngNames) {
            const std::string histName = std::string("h2dPtResCascade") + prongName;
            insertHist(histName, histName + ";Gen #it{p}_{T} (GeV/c);(#it{p}_{T}^{reco} - #it{p}_{T}^{gen}) / #it{p}_{T}^{reco}", kTH2F, {axes.axisMomentum, axes.axisDeltaPt});
          }

          insertHist("h2dDeltaPtVsPt", "h2dDeltaPtVsPt;Gen p_{T};#Delta p_{T}", kTH2F, {axes.axisMomentum, axes.axisDeltaPt});
          insertHist("h2dDeltaEtaVsPt", "h2dDeltaEtaVsPt;Gen p_{T};#Delta #eta", kTH2F, {axes.axisMomentum, axes.axisDeltaEta});

          insertHist("nSiliconHitsCascadeProngs", "nSiliconHitsCascadeProngs", kTH1F, {{40, -0.5f, 39.5f}});
          insertHist("nTPCHitsCascadeProngs", "nTPCHitsCascadeProngs", kTH1F, {{10, -0.5f, 9.5f}});
          insertHist("hFastTrackerHits", "hFastTrackerHits", kTH2F, {axes.axisZ, axes.axisRadius});
          insertHist("hFastTrackerQA", "hFastTrackerQA", kTH1F, {{8, -0.5f, 7.5f}});
          getHist<TH1>("hFastTrackerQA")->GetXaxis()->SetBinLabel(1, "Negative eigenvalue");
          getHist<TH1>("hFastTrackerQA")->GetXaxis()->SetBinLabel(2, "Failed sanity check");
          getHist<TH1>("hFastTrackerQA")->GetXaxis()->SetBinLabel(3, "intercept original radius");
          getHist<TH1>("hFastTrackerQA")->GetXaxis()->SetBinLabel(4, "propagate to original radius");
          getHist<TH1>("hFastTrackerQA")->GetXaxis()->SetBinLabel(5, "problematic layer");
          getHist<TH1>("hFastTrackerQA")->GetXaxis()->SetBinLabel(6, "multiple scattering");
          getHist<TH1>("hFastTrackerQA")->GetXaxis()->SetBinLabel(7, "energy loss");
          getHist<TH1>("hFastTrackerQA")->GetXaxis()->SetBinLabel(8, "efficiency");
        }
      }

      if (doExtraQA) {
        insertHist("h2dPtRes", "h2dPtRes;Gen p_{T};#Delta p_{T} / Reco p_{T}", kTH2D, {{axes.axisMomentum, axes.axisPtRes}});
        insertHist("h2dPtResAbs", "h2dPtResAbs;Gen p_{T};#Delta p_{T}", kTH2D, {{axes.axisMomentum, axes.axisPtRes}});
        insertHist("h2dDCAxy", "h2dDCAxy;p_{T};DCA_{xy}", kTH2D, {{axes.axisMomentum, axes.axisDCA}});
        insertHist("h2dDCAz", "h2dDCAz;p_{T};DCA_{z}", kTH2D, {{axes.axisMomentum, axes.axisDCA}});
      }

      if (cfgBR.doBRQA) {
        insertHist("h1dNBRPhotons", "h1dNBRPhotons;N_{#gamma};Counts", kTH1D, {{axes.axisNphotons}});
        insertHist("h1dBREnergyLoss", "h1dBREnergyLoss;#Delta p / p;Counts", kTH1D, {{axes.axisBRenergyLoss}});

        insertHist("h2dBRPtRes", "h2dPtRes;Gen p_{T};#Delta p_{T} / Reco p_{T}", kTH2D, {{axes.axisMomentum, axes.axisPtRes}});
        insertHist("h2dBRPtResAbs", "h2dPtResAbs;Gen p_{T};#Delta p_{T}", kTH2D, {{axes.axisMomentum, axes.axisPtRes}});
      }

      if (doprocessDecayer) {
        insertHist("h2dPrimaryPtRes", "h2dPrimaryPtRes;Gen p_{T};#Delta p_{T} / Reco p_{T}", kTH2D, {{axes.axisMomentum, axes.axisPtRes}});
        insertHist("h2dSecondaryPtRes", "h2dSecondaryPtRes;Gen p_{T};#Delta p_{T} / Reco p_{T}", kTH2D, {{axes.axisMomentum, axes.axisPtRes}});
        insertHist("h2dPrimaryElPtRes", "h2dPrimaryElPtRes;Gen p_{T};#Delta p_{T} / Reco p_{T}", kTH2D, {{axes.axisMomentum, axes.axisPtRes}});
        insertHist("h2dSecondaryElPtRes", "h2dSecondaryElPtRes;Gen p_{T};#Delta p_{T} / Reco p_{T}", kTH2D, {{axes.axisMomentum, axes.axisPtRes}});
        insertHist("h2dPrimaryPiPtRes", "h2dPrimaryPiPtRes;Gen p_{T};#Delta p_{T} / Reco p_{T}", kTH2D, {{axes.axisMomentum, axes.axisPtRes}});
        insertHist("h2dSecondaryPiPtRes", "h2dSecondaryPiPtRes;Gen p_{T};#Delta p_{T} / Reco p_{T}", kTH2D, {{axes.axisMomentum, axes.axisPtRes}});
        insertHist("h2dPrimaryKaPtRes", "h2dPrimaryKaPtRes;Gen p_{T};#Delta p_{T} / Reco p_{T}", kTH2D, {{axes.axisMomentum, axes.axisPtRes}});
        insertHist("h2dSecondaryKaPtRes", "h2dSecondaryKaPtRes;Gen p_{T};#Delta p_{T} / Reco p_{T}", kTH2D, {{axes.axisMomentum, axes.axisPtRes}});
        insertHist("h2dPrimaryPrPtRes", "h2dPrimaryPrPtRes;Gen p_{T};#Delta p_{T} / Reco p_{T}", kTH2D, {{axes.axisMomentum, axes.axisPtRes}});
        insertHist("h2dSecondaryPrPtRes", "h2dSecondaryPrPtRes;Gen p_{T};#Delta p_{T} / Reco p_{T}", kTH2D, {{axes.axisMomentum, axes.axisPtRes}});

        if (fastPrimaryTrackerSettings.fastTrackShortLivedParticles) {
          insertHist("h2dGenShortLivedParticleRadius", "h2dGenShortLivedParticleRadius;Radius (cm);Momentum p_{T}", kTH2D, {{axes.axisDecayRadius, axes.axisMomentum}});
          insertHist("h2dRecShortLivedParticleRadius", "h2dRecShortLivedParticleRadius;Radius (cm);Momentum p_{T}", kTH2D, {{axes.axisDecayRadius, axes.axisMomentum}});
          insertHist("h2dGenRadiusIniVsDecay", "h2dGenRadiusIniVsDecay;Radius (cm);Radius (cm)", kTH2D, {{axes.axisDecayRadius, axes.axisDecayRadius}});
          insertHist("h2dRecRadiusIniVsDecay", "h2dRecRadiusIniVsDecay;Radius (cm);Radius (cm)", kTH2D, {{axes.axisDecayRadius, axes.axisDecayRadius}});
          insertHist("h2dDecayRadiusVsNhits", "h2dDecayRadiusVsNhits;Radius (cm);Nhits", kTH2D, {{axes.axisDecayRadius, {20, 0.5, 20}}});
        }
      }

    } // end config loop

    // Basic QA
    auto hNaN = histos.add<TH2>("hNaNBookkeeping", "hNaNBookkeeping", kTH2F, {{10, -0.5f, 9.5f}, {10, -0.5f, 9.5f}});

    hNaN->GetXaxis()->SetBinLabel(1, "Primary");
    hNaN->GetXaxis()->SetBinLabel(2, "Bachelor");
    hNaN->GetXaxis()->SetBinLabel(3, "Pi from La");
    hNaN->GetXaxis()->SetBinLabel(4, "Pr from La");

    hNaN->GetYaxis()->SetBinLabel(1, "Smear NaN");
    hNaN->GetYaxis()->SetBinLabel(2, "Smear OK");

    auto hCovMatOK = histos.add<TH1>("hCovMatOK", "hCovMatOK", kTH1D, {{2, -0.5f, 1.5f}});
    hCovMatOK->GetXaxis()->SetBinLabel(1, "Not OK");
    hCovMatOK->GetXaxis()->SetBinLabel(2, "OK");

    auto hFitterStatusCode = histos.add<TH1>("hFitterStatusCode", "hFitterStatusCode", kTH1D, {{15, -0.5, 14.5}});
    hFitterStatusCode->GetXaxis()->SetBinLabel(1, "None"); // no status set (should not be possible!)

    /* Good Conditions */
    hFitterStatusCode->GetXaxis()->SetBinLabel(2, "Converged"); // fit converged
    hFitterStatusCode->GetXaxis()->SetBinLabel(3, "MaxIter");   // max iterations reached before fit convergence

    /* Error Conditions */
    hFitterStatusCode->GetXaxis()->SetBinLabel(4, "NoCrossing");       // no reasaonable crossing was found
    hFitterStatusCode->GetXaxis()->SetBinLabel(5, "RejRadius");        // radius of crossing was not acceptable
    hFitterStatusCode->GetXaxis()->SetBinLabel(6, "RejTrackX");        // one candidate track x was below the mimimum required radius
    hFitterStatusCode->GetXaxis()->SetBinLabel(7, "RejTrackRoughZ");   // rejected by rough cut on tracks Z difference
    hFitterStatusCode->GetXaxis()->SetBinLabel(8, "RejChi2Max");       // rejected by maximum chi2 cut
    hFitterStatusCode->GetXaxis()->SetBinLabel(9, "FailProp");         // propagation of at least prong to PCA failed
    hFitterStatusCode->GetXaxis()->SetBinLabel(10, "FailInvCov");      // inversion of cov.-matrix failed
    hFitterStatusCode->GetXaxis()->SetBinLabel(11, "FailInvWeight");   // inversion of Ti weight matrix failed
    hFitterStatusCode->GetXaxis()->SetBinLabel(12, "FailInv2ndDeriv"); // inversion of 2nd derivatives failed
    hFitterStatusCode->GetXaxis()->SetBinLabel(13, "FailCorrTracks");  // correction of tracks to updated x failed
    hFitterStatusCode->GetXaxis()->SetBinLabel(14, "FailCloserAlt");   // alternative PCA is closer
    hFitterStatusCode->GetXaxis()->SetBinLabel(15, "NStatusesDefined");

    if (doExtraQA) {
      histos.add("h2dVerticesVsContributors", "h2dVerticesVsContributors;Multiplicity;N vertices", kTH2F, {axes.axisMultiplicity, axes.axisNVertices});
      histos.add("h1dVerticesNotReco", "h1dVerticesNotReco;Multiplicity;Vertices Not Reco", kTH1F, {axes.axisMultiplicity});
      histos.add("hRecoVsSimMultiplicity", "hRecoVsSimMultiplicity;Reco Mult.;Sim Mult.", kTH2F, {axes.axisMultiplicity, axes.axisMultiplicity});

      histos.add("hSimTrackX", "hSimTrackX", kTH1F, {axes.axisX});
      histos.add("hRecoTrackX", "hRecoTrackX", kTH1F, {axes.axisX});
      histos.add("hTrackXatDCA", "hTrackXatDCA", kTH1F, {axes.axisX});
    }

    if (v0DecaySettings.doV0QA) {
      for (int igeo = 0; igeo < nGeometries; igeo++) {
        std::string v0histPath = "V0Building_Configuration_" + std::to_string(igeo) + "/";
        insertHistFullName(v0histPath + "hV0Building", "hV0Building", kTH1F, {{10, -0.5f, 9.5f}});
        insertHistFullName(v0histPath + "hFastTrackerHits", "hV0Building", kTH2F, {{axes.axisZ, axes.axisRadius}});
        auto h = histos.add<TH1>(v0histPath + "hFastTrackerQA", "hFastTrackerQA", kTH1D, {{8, -0.5f, 7.5f}});
        h->GetXaxis()->SetBinLabel(1, "Negative eigenvalue");
        h->GetXaxis()->SetBinLabel(2, "Failed sanity check");
        h->GetXaxis()->SetBinLabel(3, "intercept original radius");
        h->GetXaxis()->SetBinLabel(4, "propagate to original radius");
        h->GetXaxis()->SetBinLabel(5, "problematic layer");
        h->GetXaxis()->SetBinLabel(6, "multiple scattering");
        h->GetXaxis()->SetBinLabel(7, "energy loss");
        h->GetXaxis()->SetBinLabel(8, "efficiency");
        h->GetXaxis()->SetBinLabel(8, "no layers hit");
        histPointers.insert({v0histPath + "hFastTrackerQA", h});
        // K0s
        insertHistFullName(v0histPath + "K0/hGen", "hGen", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
        insertHistFullName(v0histPath + "K0/hReco", "hReco", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
        insertHistFullName(v0histPath + "K0/hGenNegDaughterFromV0", "hGenNegDaughterFromV0", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
        insertHistFullName(v0histPath + "K0/hGenPosDaughterFromV0", "hGenPosDaughterFromV0", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
        insertHistFullName(v0histPath + "K0/hRecoNegDaughterFromV0", "hRecoNegDaughterFromV0", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
        insertHistFullName(v0histPath + "K0/hRecoPosDaughterFromV0", "hRecoPosDaughterFromV0", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
        insertHistFullName(v0histPath + "K0/hMass", "hMass", kTH2F, {axes.axisK0Mass, axes.axisMomentum});
        // Lambda
        insertHistFullName(v0histPath + "Lambda/hGen", "hGen", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
        insertHistFullName(v0histPath + "Lambda/hReco", "hReco", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
        insertHistFullName(v0histPath + "Lambda/hGenNegDaughterFromV0", "hGenNegDaughterFromV0", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
        insertHistFullName(v0histPath + "Lambda/hGenPosDaughterFromV0", "hGenPosDaughterFromV0", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
        insertHistFullName(v0histPath + "Lambda/hRecoNegDaughterFromV0", "hRecoNegDaughterFromV0", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
        insertHistFullName(v0histPath + "Lambda/hRecoPosDaughterFromV0", "hRecoPosDaughterFromV0", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
        insertHistFullName(v0histPath + "Lambda/hMass", "hMass", kTH2F, {axes.axisLambdaMass, axes.axisMomentum});
        // AntiLambda
        insertHistFullName(v0histPath + "AntiLambda/hGen", "hGen", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
        insertHistFullName(v0histPath + "AntiLambda/hReco", "hReco", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
        insertHistFullName(v0histPath + "AntiLambda/hGenNegDaughterFromV0", "hGenNegDaughterFromV0", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
        insertHistFullName(v0histPath + "AntiLambda/hGenPosDaughterFromV0", "hGenPosDaughterFromV0", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
        insertHistFullName(v0histPath + "AntiLambda/hRecoNegDaughterFromV0", "hRecoNegDaughterFromV0", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
        insertHistFullName(v0histPath + "AntiLambda/hRecoPosDaughterFromV0", "hRecoPosDaughterFromV0", kTH2F, {axes.axisDecayRadius, axes.axisMomentum});
        insertHistFullName(v0histPath + "AntiLambda/hMass", "hMass", kTH2F, {axes.axisLambdaMass, axes.axisMomentum});
      }
    }

    LOG(info) << "Initializing magnetic field to value: " << mMagneticField << " kG";
    o2::parameters::GRPMagField grpmag;
    grpmag.setFieldUniformity(true);
    grpmag.setL3Current(30000.f * (mMagneticField / 5.0f));
    auto field = grpmag.getNominalL3Field();
    o2::base::Propagator::initFieldFromGRP(&grpmag);

    auto fieldInstance = dynamic_cast<o2::field::MagneticField*>(TGeoGlobalMagField::Instance()->GetField());
    if (!fieldInstance) {
      LOGF(fatal, "Failed to set up magnetic field! Stopping now!");
    }

    // Cross-check
    LOGF(info, "Check field at (0, 0, 0): %.1f kG, nominal: %.1f", static_cast<float>(fieldInstance->GetBz(0, 0, 0)), static_cast<float>(field));
    LOGF(info, "Initializing empty material cylinder LUT - could be better in the future");
    auto* lut = new o2::base::MatLayerCylSet();
    lut->addLayer(200, 200.1, 2, 1.0f, 100.0f);
    LOGF(info, "MatLayerCylSet::optimizePhiSlices()");
    lut->optimizePhiSlices();
    LOGF(info, "Setting lut now...");
    o2::base::Propagator::Instance()->setMatLUT(lut);

    irSampler.setInteractionRate(100);
    irSampler.setFirstIR(o2::InteractionRecord(0, 0));
    irSampler.init();

    vertexer.setValidateWithIR(kFALSE);
    vertexer.setTrackSources(o2::dataformats::GlobalTrackID::ITS);
    vertexer.setBunchFilling(irSampler.getBunchFilling());
    vertexer.setBz(mMagneticField);
    o2::conf::ConfigurableParam::updateFromString("pvertexer.doBCValidation=false;" + primaryVertexOption.value);
    vertexer.init();

    o2::vertexing::PVertexerParams::Instance().printKeyValues();

    // initialize O2 2-prong fitter
    fitter.setPropagateToPCA(cfgFitter.propagateToPCA);
    fitter.setMaxR(cfgFitter.maxR);
    fitter.setMinParamChange(cfgFitter.minParamChange);
    fitter.setMinRelChi2Change(cfgFitter.minRelChi2Change);
    fitter.setMaxDZIni(cfgFitter.maxDZIni);
    fitter.setMaxDXYIni(cfgFitter.maxDXYIni);
    fitter.setMaxChi2(cfgFitter.maxVtxChi2);
    fitter.setUseAbsDCA(cfgFitter.useAbsDCA);
    fitter.setWeightedFinalPCA(cfgFitter.useWeightedFinalPCA);
    fitter.setBz(mMagneticField);
    fitter.setMatCorrType(o2::base::Propagator::MatCorrType::USEMatCorrNONE); // such a light detector here

    // Set seed for TGenPhaseSpace
    rand.SetSeed(seed);
    gRandom->SetSeed(seed);
  }

  /// Function to get the internal PID for a given pdgCode
  /// \param pdgCode pdg code for a common particle (particle handled by the tracker)
  int pdgCodeToPID(int pdgCode) const
  {
    switch (std::abs(pdgCode)) {
      case PDG_t::kElectron:
        return o2::track::PID::Electron;
      case PDG_t::kMuonMinus:
        return o2::track::PID::Muon;
      case PDG_t::kPiPlus:
        return o2::track::PID::Pion;
      case PDG_t::kKPlus:
        return o2::track::PID::Kaon;
      case PDG_t::kProton:
        return o2::track::PID::Proton;
      case PDG_t::kLambda0:
        return o2::track::PID::Lambda;
      case PDG_t::kSigmaPlus:
      case PDG_t::kSigmaMinus: // Close enough
      case PDG_t::kXiMinus:
        return o2::track::PID::XiMinus;
      case PDG_t::kOmegaMinus:
        return o2::track::PID::OmegaMinus;
      default:
        return o2::track::PID::Pion; // Default trackParCov assumption
    }
  }

  /// Function to decay the xi
  /// \param particle the particle to decay
  /// \param track track of particle to decay
  /// \param decayDaughters the address of resulting daughters
  /// \param xiDecayVertex the address of the xi decay vertex
  /// \param laDecayVertex the address of the la decay vertex
  template <typename McParticleType>
  void decayCascade(const McParticleType& particle, o2::track::TrackParCov track, std::vector<TLorentzVector>& decayDaughters, std::vector<double>& xiDecayVertex, std::vector<double>& laDecayVertex)
  {
    const double uXi = rand.Uniform(0, 1);
    const double ctauXi = 4.91; // cm
    const double betaGammaXi = particle.p() / o2::constants::physics::MassXiMinus;
    const double rxyzXi = (-betaGammaXi * ctauXi * std::log(1 - uXi));

    float sna{0.f}, csa{0.f};
    o2::math_utils::CircleXYf_t circleXi;
    track.getCircleParams(mMagneticField, circleXi, sna, csa);
    const double rxyXi = rxyzXi / std::sqrt(1. + track.getTgl() * track.getTgl());
    const double theta = rxyXi / circleXi.rC;
    const double newX = ((particle.vx() - circleXi.xC) * std::cos(theta) - (particle.vy() - circleXi.yC) * std::sin(theta)) + circleXi.xC;
    const double newY = ((particle.vy() - circleXi.yC) * std::cos(theta) + (particle.vx() - circleXi.xC) * std::sin(theta)) + circleXi.yC;
    const double newPx = particle.px() * std::cos(theta) - particle.py() * std::sin(theta);
    const double newPy = particle.py() * std::cos(theta) + particle.px() * std::sin(theta);
    const double newE = std::sqrt(o2::constants::physics::MassXiMinus * o2::constants::physics::MassXiMinus + newPx * newPx + newPy * newPy + particle.pz() * particle.pz());

    xiDecayVertex.push_back(newX);
    xiDecayVertex.push_back(newY);
    xiDecayVertex.push_back(particle.vz() + rxyzXi * (particle.pz() / particle.p()));

    std::vector<double> xiDaughters = {o2::constants::physics::MassLambda, o2::constants::physics::MassPionCharged};
    TLorentzVector xi(newPx, newPy, particle.pz(), newE);
    TGenPhaseSpace xiDecay;
    xiDecay.SetDecay(xi, 2, xiDaughters.data());
    xiDecay.Generate();
    decayDaughters.push_back(*xiDecay.GetDecay(1));
    TLorentzVector la = *xiDecay.GetDecay(0);

    const double uLa = rand.Uniform(0, 1);
    const double ctauLa = 7.845; // cm
    const double betaGammaLa = la.P() / o2::constants::physics::MassLambda;
    const double rxyzLa = (-betaGammaLa * ctauLa * std::log(1 - uLa));
    laDecayVertex.push_back(xiDecayVertex[0] + rxyzLa * (xiDecay.GetDecay(0)->Px() / xiDecay.GetDecay(0)->P()));
    laDecayVertex.push_back(xiDecayVertex[1] + rxyzLa * (xiDecay.GetDecay(0)->Py() / xiDecay.GetDecay(0)->P()));
    laDecayVertex.push_back(xiDecayVertex[2] + rxyzLa * (xiDecay.GetDecay(0)->Pz() / xiDecay.GetDecay(0)->P()));

    std::vector<double> laDaughters = {o2::constants::physics::MassPionCharged, o2::constants::physics::MassProton};
    TGenPhaseSpace laDecay;
    laDecay.SetDecay(la, 2, laDaughters.data());
    laDecay.Generate();
    decayDaughters.push_back(*laDecay.GetDecay(0));
    decayDaughters.push_back(*laDecay.GetDecay(1));
  }

  /// Function to decay the V0
  /// \param particle the particle to decay
  /// \param decayDaughters the address of resulting daughters
  /// \param v0DecayVertex the address of the la decay vertex
  template <typename McParticleType>
  void decayV0Particle(const McParticleType& particle, std::vector<TLorentzVector>& decayDaughters, std::vector<double>& v0DecayVertex, int pdgCode)
  {
    double u = rand.Uniform(0, 1);
    double v0Mass = -1.;
    double negDauMass = -1.;
    double posDauMass = -1.;
    double ctau = -1.;

    switch (pdgCode) {
      case kK0Short:
      case -kK0Short:
        v0Mass = o2::constants::physics::MassK0Short;
        negDauMass = o2::constants::physics::MassPionCharged;
        posDauMass = o2::constants::physics::MassPionCharged;
        ctau = 2.68;
        break;
      case kLambda0:
        v0Mass = o2::constants::physics::MassLambda;
        negDauMass = o2::constants::physics::MassPionCharged;
        posDauMass = o2::constants::physics::MassProton;
        ctau = 7.845;
        break;
      case kLambda0Bar:
        v0Mass = o2::constants::physics::MassLambda;
        negDauMass = o2::constants::physics::MassProton;
        posDauMass = o2::constants::physics::MassPionCharged;
        ctau = 7.845;
        break;
      default:
        LOG(fatal) << "Trying to decay unsupported V0 with PDG " << pdgCode;
    }

    const double v0BetaGamma = particle.p() / v0Mass;
    const double v0rxyz = (-v0BetaGamma * ctau * std::log(1 - u));
    TLorentzVector v0(particle.px(), particle.py(), particle.pz(), particle.e());

    v0DecayVertex.push_back(particle.vx() + v0rxyz * (particle.px() / particle.p()));
    v0DecayVertex.push_back(particle.vy() + v0rxyz * (particle.py() / particle.p()));
    v0DecayVertex.push_back(particle.vz() + v0rxyz * (particle.pz() / particle.p()));
    std::vector<double> v0Daughters = {negDauMass, posDauMass};

    TGenPhaseSpace v0Decay;
    v0Decay.SetDecay(v0, 2, v0Daughters.data());
    v0Decay.Generate();
    decayDaughters.push_back(*v0Decay.GetDecay(0));
    decayDaughters.push_back(*v0Decay.GetDecay(1));
  }

  /// Function to compute dN/deta for a given set of MC particles
  /// \param dNdEta the address of the variable to fill with the computed dN/deta value
  /// \param mcParticles the set of MC particles to compute dN/deta from
  template <typename McParticleType>
  void computeDNDEta(float& dNdEta, McParticleType const& mcParticles)
  {
    for (const auto& mcParticle : mcParticles) {
      if (std::abs(mcParticle.eta()) > multEtaRange) {
        continue;
      }

      if (!mcParticle.isPhysicalPrimary()) {
        continue;
      }

      const auto pdg = std::abs(mcParticle.pdgCode());
      const bool longLivedToBeHandled = std::find(LongLivedHandledPDGs.begin(), LongLivedHandledPDGs.end(), pdg) != LongLivedHandledPDGs.end();
      const bool nucleiToBeHandled = std::find(NucleiPDGs.begin(), NucleiPDGs.end(), pdg) != NucleiPDGs.end();
      const bool pdgsToBeHandled = longLivedToBeHandled || (enableNucleiSmearing && nucleiToBeHandled);
      if (!pdgsToBeHandled) {
        continue;
      }

      const auto& pdgInfo = pdgDB->GetParticle(mcParticle.pdgCode());
      if (!pdgInfo) {
        LOG(warning) << "PDG code " << mcParticle.pdgCode() << " not found in the database";
        continue;
      }
      if (pdgInfo->Charge() == 0) {
        continue;
      }
      dNdEta += 1.f;
    }
    LOG(debug) << "Computed dNch/deta before normalization: " << dNdEta;

    dNdEta /= (multEtaRange * 2.0f);
    getHist<TH1>("hLUTMultiplicity")->Fill(dNdEta);
  }

  /// Function to study the cascade decay and fill the relevant histograms and output track vector
  /// \param trackTableOffset the offset to apply to the global track indices when filling the output track vector
  /// \param mcParticle the cascade MC particle to study
  /// \param tracksCascadeProngs the address of the vector of output tracks to fill with the cascade daughters
  /// \param primaryVertex the primary vertex of the event, needed for the track propagation in the cascade decay
  /// \param dNdEta the dN/deta of the event, needed for the track time smearing
  /// \param eventCollisionTimeNS the collision time of the event in ns, needed for the track time smearing
  template <typename McParticleType>
  void studyCascade(const int trackTableOffset,
                    const McParticleType& mcParticle,
                    std::vector<TrackAlice3>& tracksCascadeProngs,
                    o2::vertexing::PVertex& primaryVertex,
                    float dNdEta,
                    float eventCollisionTimeNS)
  {
    enum CascadeRecoMode {
      Topo = 0,
      ComplKink,
      KinkOnly
    };

    o2::track::TrackParCov trackParCov = o2::upgrade::convertMCParticleToO2Track(mcParticle, pdgDB);
    std::vector<TLorentzVector> cascadeDecayProducts;
    std::vector<double> xiDecayVertex, laDecayVertex;
    std::array<o2::track::TrackParCov, NCascProngs> xiDaughterTrackParCovsPerfect;
    std::array<o2::track::TrackParCov, NCascProngs> xiDaughterTrackParCovsTracked;
    std::array<bool, NCascProngs> isReco{};
    std::array<int, NCascProngs> nHitsCascadeProngs{};        // total
    std::array<int, NCascProngs> nSiliconHitsCascadeProngs{}; // silicon type
    std::array<int, NCascProngs> nTPCHitsCascadeProngs{};     // TPC type
    std::array<std::array<float, 2>, NCascProngs> cascadeHitRadii{};

    o2::track::TrackParCov xiTrackParCov = o2::upgrade::convertMCParticleToO2Track(mcParticle, pdgDB);
    decayCascade(mcParticle, xiTrackParCov, cascadeDecayProducts, xiDecayVertex, laDecayVertex);
    if (cascadeDecayProducts.size() != NCascProngs) {
      LOG(fatal) << "Xi decay did not produce 3 daughters as expected!";
    }
    double xiDecayRadius2D = std::hypot(xiDecayVertex[0], xiDecayVertex[1]);
    double laDecayRadius2D = std::hypot(laDecayVertex[0], laDecayVertex[1]);

    if (cascadeDecaySettings.doXiQA) {
      getHist<TH2>("hGenXi")->Fill(xiDecayRadius2D, mcParticle.pt());
      getHist<TH2>("hGenPiFromXi")->Fill(xiDecayRadius2D, cascadeDecayProducts[0].Pt());
      getHist<TH2>("hGenPiFromLa")->Fill(laDecayRadius2D, cascadeDecayProducts[1].Pt());
      getHist<TH2>("hGenPrFromLa")->Fill(laDecayRadius2D, cascadeDecayProducts[2].Pt());
    }

    if (cascadeDecaySettings.doXiQA) {
      getHist<TH1>("hXiBuilding")->Fill(0.0f);
    }

    static constexpr std::array<int, NCascProngs> CascadeDaughterPdgs = {PDG_t::kPiMinus, PDG_t::kPiMinus, PDG_t::kProton};
    o2::upgrade::convertTLorentzVectorToO2Track(PDG_t::kPiMinus, cascadeDecayProducts[0], xiDecayVertex, xiDaughterTrackParCovsPerfect[0], pdgDB);
    xiDaughterTrackParCovsPerfect[0].setPID(pdgCodeToPID(PDG_t::kPiMinus));
    o2::upgrade::convertTLorentzVectorToO2Track(PDG_t::kPiMinus, cascadeDecayProducts[1], laDecayVertex, xiDaughterTrackParCovsPerfect[1], pdgDB);
    xiDaughterTrackParCovsPerfect[1].setPID(pdgCodeToPID(PDG_t::kPiMinus));
    o2::upgrade::convertTLorentzVectorToO2Track(PDG_t::kProton, cascadeDecayProducts[2], laDecayVertex, xiDaughterTrackParCovsPerfect[2], pdgDB);
    xiDaughterTrackParCovsPerfect[2].setPID(pdgCodeToPID(PDG_t::kProton));
    o2::track::TrackParCov perfectCascadeTrack = o2::upgrade::convertMCParticleToO2Track(mcParticle, pdgDB);
    perfectCascadeTrack.setPID(pdgCodeToPID(PDG_t::kXiMinus)); // FIXME: not OK for omegas

    thisCascade.bachelorId = trackTableOffset + 1;
    thisCascade.negativeId = trackTableOffset + 2; // Lambda daughters
    thisCascade.positiveId = trackTableOffset + 3; // Lambda daughters
    thisCascade.cascadeTrackId = trackTableOffset + 4;

    float trackTime = (eventCollisionTimeNS + gRandom->Gaus(0., TimeResolutionNs)) * NsToMus;
    tracksCascadeProngs.push_back(TrackAlice3{xiDaughterTrackParCovsPerfect[0], mcParticle.globalIndex(), trackTime, TimeResolutionUs, true, false, true, 1, -1, -1, TrackType::kGenCascDaug});
    trackTime = (eventCollisionTimeNS + gRandom->Gaus(0., TimeResolutionNs)) * NsToMus;
    tracksCascadeProngs.push_back(TrackAlice3{xiDaughterTrackParCovsPerfect[1], mcParticle.globalIndex(), trackTime, TimeResolutionUs, true, false, true, 2, -1, -1, TrackType::kGenCascDaug});
    trackTime = (eventCollisionTimeNS + gRandom->Gaus(0., TimeResolutionNs)) * NsToMus;
    tracksCascadeProngs.push_back(TrackAlice3{xiDaughterTrackParCovsPerfect[2], mcParticle.globalIndex(), trackTime, TimeResolutionUs, true, false, true, 3, -1, -1, TrackType::kGenCascDaug});
    trackTime = (eventCollisionTimeNS + gRandom->Gaus(0., TimeResolutionNs)) * NsToMus;
    tracksCascadeProngs.push_back(TrackAlice3{perfectCascadeTrack, mcParticle.globalIndex(), trackTime, TimeResolutionUs, true, false, true, 3, -1, -1, TrackType::kGenCascDaug});

    for (int i = 0; i < NCascProngs; i++) {
      isReco[i] = false;
      nHitsCascadeProngs[i] = 0;
      nSiliconHitsCascadeProngs[i] = 0;
      nTPCHitsCascadeProngs[i] = 0;
      if (std::fabs(xiDaughterTrackParCovsPerfect[i].getEta()) > cascadeDecaySettings.maxEtaDaughters) {
        continue;
      }
      if (enableSecondarySmearing) {
        if (secondaryLutSettings.useSecondaryLUT) {
          xiDaughterTrackParCovsTracked[i] = xiDaughterTrackParCovsPerfect[i];
          isReco[i] = smearSecondaryWithLUT(xiDaughterTrackParCovsPerfect[i], xiDaughterTrackParCovsTracked[i],
                                            CascadeDaughterPdgs[i], dNdEta, nSiliconHitsCascadeProngs[i], cascadeHitRadii[i]);
          nHitsCascadeProngs[i] = nSiliconHitsCascadeProngs[i];
        } else {
          nHitsCascadeProngs[i] = fastTracker[icfg]->fastTrack(xiDaughterTrackParCovsPerfect[i], xiDaughterTrackParCovsTracked[i], dNdEta);
          nSiliconHitsCascadeProngs[i] = fastTracker[icfg]->getNSiliconPoints();
          nTPCHitsCascadeProngs[i] = fastTracker[icfg]->getNGasPoints();
        }

        if (nHitsCascadeProngs[i] < 0 && cascadeDecaySettings.doXiQA) { // QA
          getHist<TH1>("hFastTrackerQA")->Fill(o2::math_utils::abs(nHitsCascadeProngs[i]));
        }

        if (cascadeDecaySettings.doXiQA) {
          getHist<TH1>("nSiliconHitsCascadeProngs")->Fill(nSiliconHitsCascadeProngs[i]);
          getHist<TH1>("nTPCHitsCascadeProngs")->Fill(nTPCHitsCascadeProngs[i]);
        }
        if (!secondaryLutSettings.useSecondaryLUT) {
          isReco[i] = nSiliconHitsCascadeProngs[i] >= fastTrackerSettings.minSiliconHits ||
                      (nSiliconHitsCascadeProngs[i] >= fastTrackerSettings.minSiliconHitsIfTPCUsed &&
                       nTPCHitsCascadeProngs[i] >= fastTrackerSettings.minTPCClusters);
        }
        if (!isReco[i]) {
          continue; // extra sure
        }
        if (cascadeDecaySettings.doXiQA) {
          getHist<TH1>("hXiBuilding")->Fill(static_cast<float>(i + 1));
        }
        isReco[i] = true;

        for (uint32_t ih = 0; !secondaryLutSettings.useSecondaryLUT && ih < fastTracker[icfg]->getNHits() && cascadeDecaySettings.doXiQA; ih++) {
          getHist<TH2>("hFastTrackerHits")->Fill(fastTracker[icfg]->getHitZ(ih), std::hypot(fastTracker[icfg]->getHitX(ih), fastTracker[icfg]->getHitY(ih)));
        }
      } else {
        isReco[i] = true;
        xiDaughterTrackParCovsTracked[i] = xiDaughterTrackParCovsPerfect[i];
        if (cascadeDecaySettings.doXiQA) {
          getHist<TH1>("hXiBuilding")->Fill(static_cast<float>(i + 1));
        }
      }

      if (TMath::IsNaN(xiDaughterTrackParCovsTracked[i].getZ())) {
        isReco[i] = false;
        continue;
      }
      if (cascadeDecaySettings.doXiQA) {
        getHist<TH1>("hXiBuilding")->Fill(4.0f);
      }
      histos.fill(HIST("hNaNBookkeeping"), i + 1, 1.0f);
      fillSecondaryPtResQA(CascadeDaughterPdgs[i], xiDaughterTrackParCovsPerfect[i], xiDaughterTrackParCovsTracked[i]);
      if (cascadeDecaySettings.doXiQA && enableSecondarySmearing) {
        const float ptGen = xiDaughterTrackParCovsPerfect[i].getPt();
        const float ptReco = xiDaughterTrackParCovsTracked[i].getPt();
        getHist<TH2>(std::string("h2dPtResCascade") + CascadeProngNames[i])->Fill(ptGen, (ptReco - ptGen) / ptReco);
      }

      trackTime = (eventCollisionTimeNS + gRandom->Gaus(0., TimeResolutionNs)) * NsToMus;
      // TODO: add flag for whether it's a ghost track or not, currently assuming all are reconstructed tracks if they pass the fast tracker requirements
      TrackType trackType = isReco[i] ? TrackType::kRecoCascDaug : TrackType::kGenCascDaug;
      tracksCascadeProngs[i] = TrackAlice3{xiDaughterTrackParCovsTracked[i], mcParticle.globalIndex(), trackTime, TimeResolutionUs, true, false, true, i + 2, nSiliconHitsCascadeProngs[i], nTPCHitsCascadeProngs[i], trackType};
      if (enableSecondarySmearing && secondaryLutSettings.useSecondaryLUT) {
        tracksCascadeProngs[i].trackIU = cascadeHitRadii[i][0];
        tracksCascadeProngs[i].trackOU = cascadeHitRadii[i][1];
      }
    }

    bool tryKinkReco = false;
    if (!isReco[1] || !isReco[2]) {
      tryKinkReco = true; // Lambda outside acceptance, set flag for kink reco to be used if mode 1
    }

    bool reconstructedCascade = false;
    if (isReco[0] && isReco[1] && isReco[2]) {
      reconstructedCascade = true;
    }

    bool fillCascadeTable{false};

    // +-~-+-~-+-~-+-~-+-~-+-~-+-~-+-~-+-~-+-~-+-~-+-~-+-~-+
    // combine particles into actual Xi candidate
    // cascade building starts here
    if (cascadeDecaySettings.findXi && reconstructedCascade && cascadeDecaySettings.doKinkReco != KinkOnly) {
      if (cascadeDecaySettings.doXiQA) {
        getHist<TH1>("hXiBuilding")->Fill(3.0f);
      }

      // use DCA fitters
      int nCand = 0;
      bool dcaFitterV0Status = true;
      try {
        nCand = fitter.process(xiDaughterTrackParCovsTracked[1], xiDaughterTrackParCovsTracked[2]);
      } catch (...) {
        LOG(error) << "Exception caught in DCA fitter for V0!";
        dcaFitterV0Status = false;
      }
      if (nCand == 0) {
        // LOG(info) << "No V0 candidate found in DCA fitter!";
        dcaFitterV0Status = false;
      }

      fitter.propagateTracksToVertex();
      if (!fitter.isPropagateTracksToVertexDone()) {
        dcaFitterV0Status = false;
      }

      // V0 found successfully
      if (dcaFitterV0Status) {
        if (cascadeDecaySettings.doXiQA) {
          getHist<TH1>("hXiBuilding")->Fill(4.0f);
        }

        std::array<float, 3> pos{};
        std::array<float, 3> posCascade{};
        std::array<float, 3> posP{};
        std::array<float, 3> negP{};
        std::array<float, 3> bachP{};

        o2::track::TrackParCov pTrackAtPCA = fitter.getTrack(1); // proton (positive)
        o2::track::TrackParCov nTrackAtPCA = fitter.getTrack(0); // pion (negative)
        pTrackAtPCA.getPxPyPzGlo(posP);
        nTrackAtPCA.getPxPyPzGlo(negP);

        // get decay vertex coordinates
        const auto& pcaCandidate = fitter.getPCACandidate();
        for (int i = 0; i < NDim3D; i++) {
          pos[i] = pcaCandidate[i];
        }

        // calculate basic V0 properties here
        // DCA to PV taken care of in daughter tracks already, not necessary
        thisCascade.dcaV0dau = std::sqrt(fitter.getChi2AtPCACandidate());
        thisCascade.v0radius = std::hypot(pos[0], pos[1]);
        thisCascade.mLambda = RecoDecay::m(std::array{std::array{posP[0], posP[1], posP[2]},
                                                      std::array{negP[0], negP[1], negP[2]}},
                                           std::array{o2::constants::physics::MassProton,
                                                      o2::constants::physics::MassPionCharged});

        // go for cascade: create V0 (pseudo)track from reconstructed V0
        std::array<float, o2::track::kLabCovMatSize> covV = {0.};
        static constexpr std::array<int, 6> MomInd = {9, 13, 14, 18, 19, 20}; // cov matrix elements for momentum component
        for (size_t i = 0; i < MomInd.size(); i++) {
          covV[MomInd[i]] = 1e-6;
          covV[i] = 1e-6;
        }

        o2::track::TrackParCov v0Track = o2::track::TrackParCov(
          {pos[0], pos[1], pos[2]},
          {posP[0] + negP[0], posP[1] + negP[1], posP[2] + negP[2]},
          covV, 0, true);
        v0Track.setAbsCharge(0);
        v0Track.setPID(pdgCodeToPID(PDG_t::kLambda0));

        // dca fitter step
        nCand = 0;
        bool dcaFitterCascadeStatus = true;
        try {
          nCand = fitter.process(v0Track, xiDaughterTrackParCovsTracked[0]);
        } catch (...) {
          // LOG(error) << "Exception caught in DCA fitter cascade!";
          dcaFitterCascadeStatus = false;
        }
        if (nCand == 0) {
          dcaFitterCascadeStatus = false;
        }

        fitter.propagateTracksToVertex();
        if (!fitter.isPropagateTracksToVertexDone()) {
          dcaFitterCascadeStatus = false;
        }

        const u_int8_t fitterStatusCode = fitter.getFitStatus();
        histos.fill(HIST("hFitterStatusCode"), fitterStatusCode);
        // Cascade found successfully
        if (dcaFitterCascadeStatus) {
          if (cascadeDecaySettings.doXiQA) {
            getHist<TH1>("hXiBuilding")->Fill(6.0f);
          }

          o2::track::TrackParCov bachelorTrackAtPCA = fitter.getTrack(1);
          const auto& vtxCascade = fitter.getPCACandidate();
          for (int i = 0; i < NDim3D; i++) {
            posCascade[i] = vtxCascade[i];
          }

          // basic properties of the cascade
          thisCascade.dcacascdau = std::sqrt(fitter.getChi2AtPCACandidate());
          thisCascade.cascradius = std::hypot(posCascade[0], posCascade[1]);
          bachelorTrackAtPCA.getPxPyPzGlo(bachP);

          thisCascade.mXi = RecoDecay::m(std::array{std::array{bachP[0], bachP[1], bachP[2]},
                                                    std::array{posP[0] + negP[0], posP[1] + negP[1], posP[2] + negP[2]}},
                                         std::array{o2::constants::physics::MassPionCharged,
                                                    o2::constants::physics::MassLambda});

          // initialize cascade track
          o2::track::TrackParCov cascadeTrack = fitter.createParentTrackParCov();
          cascadeTrack.setAbsCharge(-1);                      // may require more adjustments
          cascadeTrack.setPID(pdgCodeToPID(PDG_t::kXiMinus)); // FIXME: not OK for omegas

          thisCascade.cascradiusMC = xiDecayRadius2D;
          thisCascade.pt = cascadeTrack.getPt();
          thisCascade.eta = cascadeTrack.getEta();
          thisCascade.findableClusters = 0;
          thisCascade.foundClusters = 0;

          if (cascadeDecaySettings.trackXi) {
            // optionally, add the points in the layers before the decay of the Xi
            // will back-track the perfect MC cascade to relevant layers, find hit, smear and add to smeared cascade
            for (int i = fastTracker[icfg]->getLayers().size() - 1; i >= 0; --i) {
              o2::fastsim::DetLayer layer = fastTracker[icfg]->getLayer(i);
              if (layer.isInert()) {
                continue; // Not an active tracking layer
              }

              if (thisCascade.cascradiusMC < layer.getRadius()) {
                continue; // Cascade did not reach this layer
              }

              // cascade decayed after the corresponding radius
              thisCascade.findableClusters++; // add to findable

              // find perfect intercept XYZ
              float targetX = 1e+3;
              static constexpr float InterceptFailed = 999.f;
              xiTrackParCov.getXatLabR(layer.getRadius(), targetX, mMagneticField);
              if (targetX > InterceptFailed) {
                continue; // failed to find intercept
              }

              if (!xiTrackParCov.propagateTo(targetX, mMagneticField)) {
                continue; // failed to propagate
              }

              // get potential cluster position
              std::array<float, 3> posClusterCandidate{};
              xiTrackParCov.getXYZGlo(posClusterCandidate);
              float r{std::hypot(posClusterCandidate[0], posClusterCandidate[1])};
              float phi{std::atan2(-posClusterCandidate[1], -posClusterCandidate[0]) + o2::constants::math::PI};

              static constexpr float ResolutionThreshold = 1e-8;
              if (layer.getResolutionRPhi() > ResolutionThreshold && layer.getResolutionZ() > ResolutionThreshold) { // catch zero (though should not really happen...)
                phi = gRandom->Gaus(phi, std::asin(layer.getResolutionRPhi() / r));
                posClusterCandidate[0] = r * std::cos(phi);
                posClusterCandidate[1] = r * std::sin(phi);
                posClusterCandidate[2] = gRandom->Gaus(posClusterCandidate[2], layer.getResolutionZ());
              }

              if (std::isnan(phi)) {
                continue; // Catch when getXatLabR misses layer[i]
              }

              // towards adding cluster: move to track alpha
              double alpha = cascadeTrack.getAlpha();
              std::array<double, 3> xyz1 = {
                std::cos(alpha) * posClusterCandidate[0] + std::sin(alpha) * posClusterCandidate[1],
                -std::sin(alpha) * posClusterCandidate[0] + std::cos(alpha) * posClusterCandidate[1],
                posClusterCandidate[2]};

              if (!(cascadeTrack.propagateTo(xyz1[0], mMagneticField))) {
                continue;
              }

              const o2::track::TrackParametrization<float>::dim2_t hitpoint = {static_cast<float>(xyz1[1]), static_cast<float>(xyz1[2])};
              const o2::track::TrackParametrization<float>::dim3_t hitpointcov = {layer.getResolutionRPhi() * layer.getResolutionRPhi(), 0.f, layer.getResolutionZ() * layer.getResolutionZ()};
              if (layer.isInDeadPhiRegion(phi)) {
                continue; // No hit for strangeness tracking update
              }

              cascadeTrack.update(hitpoint, hitpointcov);
              thisCascade.foundClusters++; // add to findable
            }

            if (thisCascade.foundClusters < cascadeDecaySettings.minStraTrackHits) {
              return; // We didn't find enough hits for strangeness tracking
            }
          }
          tracksCascadeProngs[NCascProngs] = TrackAlice3{cascadeTrack, mcParticle.globalIndex(), trackTime, TimeResolutionUs, false, false, false, 1, thisCascade.foundClusters, TrackType::kGenCascDaug};
          fillCascadeTable = true;
        }
      }
    } // end cascade building

    if (isReco[0] && ((cascadeDecaySettings.doKinkReco == ComplKink && tryKinkReco) || cascadeDecaySettings.doKinkReco == KinkOnly)) { // mode 1 or 2
      o2::track::TrackParCov trackedCascade;
      const o2::track::TrackParCov& trackedBach = xiDaughterTrackParCovsTracked[0];
      const int nCascHits = fastTracker[icfg]->fastTrack(perfectCascadeTrack, trackedCascade, dNdEta, xiDecayRadius2D);
      reconstructedCascade = fastTrackerSettings.minSiliconHitsForKinkReco < nCascHits;
      if (reconstructedCascade) {
        std::array<float, 3> pCasc{};
        std::array<float, 3> pBach{};
        std::array<float, 3> pV0{};
        trackedCascade.getPxPyPzGlo(pCasc);
        trackedBach.getPxPyPzGlo(pBach);
        for (size_t i = 0; i < pCasc.size(); ++i) {
          pV0[i] = pCasc[i] - pBach[i];
        }

        // Reset indices
        if (!isReco[1]) {
          thisCascade.negativeId = -1;
        }
        if (!isReco[2]) {
          thisCascade.positiveId = -1;
        }

        int nCand = 0;
        bool kinkFitterOK = true;
        try {
          nCand = fitter.process(trackedCascade, trackedBach);
        } catch (...) {
          kinkFitterOK = false;
        }

        if (nCand == 0) {
          kinkFitterOK = false;
        }

        fitter.propagateTracksToVertex();
        if (!fitter.isPropagateTracksToVertexDone()) {
          kinkFitterOK = false;
        }

        const u_int8_t fitterStatusCode = fitter.getFitStatus();
        histos.fill(HIST("hFitterStatusCode"), fitterStatusCode);
        if (kinkFitterOK) {
          if (cascadeDecaySettings.doXiQA) {
            getHist<TH1>("hXiBuilding")->Fill(7.0f);
          }

          o2::track::TrackParCov newCascadeTrack = fitter.getTrack(0); // (cascade)
          std::array<float, 3> kinkVtx = fitter.getPCACandidatePos();
          thisCascade.dcaV0dau = -1.f; // unknown
          thisCascade.v0radius = -1.f; // unknown
          thisCascade.dcacascdau = std::sqrt(fitter.getChi2AtPCACandidate());
          thisCascade.cascradius = std::hypot(kinkVtx[0], kinkVtx[1]);
          thisCascade.cascradiusMC = xiDecayRadius2D;
          thisCascade.mLambda = o2::constants::physics::MassLambda;
          thisCascade.findableClusters = nCascHits;
          thisCascade.foundClusters = nCascHits;
          thisCascade.pt = newCascadeTrack.getPt();
          thisCascade.eta = newCascadeTrack.getEta();
          thisCascade.mXi = RecoDecay::m(std::array{std::array{pBach[0], pBach[1], pBach[2]}, std::array{pV0[0], pV0[1], pV0[2]}},
                                         std::array{o2::constants::physics::MassPionCharged, o2::constants::physics::MassLambda});
          newCascadeTrack.setPID(pdgCodeToPID(PDG_t::kXiMinus)); // FIXME: not OK for omegas
          trackTime = (eventCollisionTimeNS + gRandom->Gaus(0., TimeResolutionNs)) * NsToMus;
          tracksCascadeProngs[NCascProngs + 1] = TrackAlice3{newCascadeTrack, mcParticle.globalIndex(), trackTime, TimeResolutionUs, false, false, false, 1, thisCascade.foundClusters, TrackType::kRecoCascDaug};

          fillCascadeTable = true;
        } // end fitter OK
      } // end cascade found
    } // end cascade kink building

    // +-~-+-~-+-~-+-~-+-~-+-~-+-~-+-~-+-~-+-~-+-~-+-~-+-~-+
    double dcaXY{999.f}, dcaZ{999.f};
    o2::track::TrackParCov trackParametrization(static_cast<const o2::track::TrackParCov&>(tracksCascadeProngs[NCascProngs]));
    if ((reconstructedCascade || fillCascadeTable) && trackParametrization.propagateToDCA(primaryVertex, mMagneticField, &dcaInfo)) {
      dcaXY = dcaInfo.getY();
      dcaZ = dcaInfo.getZ();
    }
    if (cascadeDecaySettings.doXiQA) {
      if (reconstructedCascade) {
        getHist<TH2>("hRecoXi")->Fill(xiDecayRadius2D, mcParticle.pt());
        getHist<TH1>("hMassLambda")->Fill(thisCascade.mLambda);
        getHist<TH1>("hMassXi")->Fill(thisCascade.mXi);
        getHist<TH2>("h2dMassXi")->Fill(thisCascade.mXi, thisCascade.pt);
        getHist<TH2>("h2dDeltaPtVsPt")->Fill(thisCascade.pt, (mcParticle.pt() - thisCascade.pt) / thisCascade.pt);
        getHist<TH2>("h2dDeltaEtaVsPt")->Fill(thisCascade.pt, mcParticle.eta() - thisCascade.eta);
        getHist<TH2>("hFoundVsFindable")->Fill(thisCascade.findableClusters, thisCascade.foundClusters);
        getHist<TH2>("h2dDCAxyCascade")->Fill(trackParametrization.getPt(), dcaXY * CmToUm);
        getHist<TH2>("h2dDCAzCascade")->Fill(trackParametrization.getPt(), dcaZ * CmToUm);
      }

      static constexpr std::array<const char*, NCascProngs> RecoProngHistNames = {"hRecoPiFromXi", "hRecoPiFromLa", "hRecoPrFromLa"};
      const std::array<double, NCascProngs> prongDecayRadii = {xiDecayRadius2D, laDecayRadius2D, laDecayRadius2D};
      o2::dataformats::DCA dcaProng;
      for (int i = 0; i < NCascProngs; i++) {
        if (!isReco[i]) {
          continue;
        }
        getHist<TH2>(RecoProngHistNames[i])->Fill(prongDecayRadii[i], cascadeDecayProducts[i].Pt());
        o2::track::TrackParCov trackProng(xiDaughterTrackParCovsTracked[i]);
        if (populateTracksDCA && trackProng.propagateToDCA(primaryVertex, mMagneticField, &dcaProng)) {
          getHist<TH2>(std::string("h2dDCAxyCascade") + CascadeProngNames[i])->Fill(trackProng.getPt(), dcaProng.getY() * CmToUm);
          getHist<TH2>(std::string("h2dDCAzCascade") + CascadeProngNames[i])->Fill(trackProng.getPt(), dcaProng.getZ() * CmToUm);
        }
      }
    }

    if (!fillCascadeTable) {
      tracksCascadeProngs.clear(); // clear the tracks added for this cascade since we won't be filling the table
      return;
    }

    // populate Cascades
    tableUpgradeCascadeMcLabels(mcParticle.globalIndex());
    tableUpgradeCascades(tableCollisions.lastIndex(),
                         thisCascade.cascadeTrackId,
                         thisCascade.positiveId,
                         thisCascade.negativeId,
                         thisCascade.bachelorId,
                         thisCascade.dcaV0dau,
                         thisCascade.dcacascdau,
                         thisCascade.v0radius,
                         thisCascade.cascradius,
                         thisCascade.cascradiusMC,
                         thisCascade.mLambda,
                         thisCascade.mXi,
                         thisCascade.findableClusters,
                         thisCascade.foundClusters,
                         dcaXY, dcaZ);
  }

  /// Function to study V0s and fill the relevant histograms
  /// \param trackTableOffset offset to be added to the indices of the daughter tracks when filling the V0 table
  /// \param mcParticle the MC particle corresponding to the V0 to be studied
  /// \param tracksV0Daugs vector of tracks to which the V0 daughters will be added
  /// \param dNdEta multiplicity of the event, used for fast tracker smearing
  /// \param eventCollisionTimeNS collision time of the event in nanoseconds, used for track time smearing
  template <typename McParticleType>
  void studyV0(const int trackTableOffset,
               const McParticleType& mcParticle,
               std::vector<TrackAlice3>& tracksV0Daugs,
               float dNdEta,
               float eventCollisionTimeNS)
  {
    o2::track::TrackParCov trackParCov = o2::upgrade::convertMCParticleToO2Track(mcParticle, pdgDB);
    std::vector<TLorentzVector> v0DecayProducts;
    std::vector<double> v0DecayVertex;
    decayV0Particle(mcParticle, v0DecayProducts, v0DecayVertex, mcParticle.pdgCode());

    if (v0DecayProducts.size() != NV0Prongs) {
      LOG(fatal) << "V0 decay did not produce 2 daughters as expected!";
    }
    double v0DecayRadius2D = std::hypot(v0DecayVertex[0], v0DecayVertex[1]);

    if (v0DecaySettings.doV0QA) {
      for (size_t indexV0 = 0; indexV0 < V0PDGs.size(); indexV0++) {
        if (mcParticle.pdgCode() != V0PDGs[indexV0]) {
          continue;
        }
        for (int indexDetector = 0; indexDetector < mGeoContainer.getNumberOfConfigurations(); indexDetector++) {
          std::string path = Form("V0Building_Configuration_%i/%s/", indexDetector, NameV0s[indexV0]);
          fillHistFullName<TH2>(path + "hGen", v0DecayRadius2D, mcParticle.pt());
          fillHistFullName<TH2>(path + "hGenNegDaughterFromV0", v0DecayRadius2D, v0DecayProducts[0].Pt());
          fillHistFullName<TH2>(path + "hGenPosDaughterFromV0", v0DecayRadius2D, v0DecayProducts[1].Pt());
        }
      }
    }

    // V0 handling
    std::vector<o2::track::TrackParCov> v0DaughterTrackParCovsPerfect(2);
    std::vector<o2::track::TrackParCov> v0DaughterTrackParCovsTracked(2);
    std::vector<bool> isV0Reco(NV0Prongs);
    std::vector<int> nV0Hits(NV0Prongs);        // total
    std::vector<int> nV0SiliconHits(NV0Prongs); // silicon type
    std::vector<int> nV0TPCHits(NV0Prongs);     // TPC type
    std::array<int, NV0Prongs> v0DaughterPdgs{};
    std::array<std::array<float, 2>, NV0Prongs> v0HitRadii{};
    if (v0DecaySettings.doV0QA) {
      fillHistFullName<TH1>(Form("V0Building_Configuration_%i/hV0Building", icfg), 0.0f);
    }
    switch (mcParticle.pdgCode()) {
      case kK0Short:
        v0DaughterPdgs = {kPiMinus, kPiPlus};
        o2::upgrade::convertTLorentzVectorToO2Track(kPiMinus, v0DecayProducts[0], v0DecayVertex, v0DaughterTrackParCovsPerfect[0], pdgDB);
        o2::upgrade::convertTLorentzVectorToO2Track(kPiPlus, v0DecayProducts[1], v0DecayVertex, v0DaughterTrackParCovsPerfect[1], pdgDB);
        break;
      case kLambda0:
        v0DaughterPdgs = {kPiMinus, kProton};
        o2::upgrade::convertTLorentzVectorToO2Track(kPiMinus, v0DecayProducts[0], v0DecayVertex, v0DaughterTrackParCovsPerfect[0], pdgDB);
        o2::upgrade::convertTLorentzVectorToO2Track(kProton, v0DecayProducts[1], v0DecayVertex, v0DaughterTrackParCovsPerfect[1], pdgDB);
        break;
      case kLambda0Bar:
        v0DaughterPdgs = {kProtonBar, kPiPlus};
        o2::upgrade::convertTLorentzVectorToO2Track(kProtonBar, v0DecayProducts[0], v0DecayVertex, v0DaughterTrackParCovsPerfect[0], pdgDB);
        o2::upgrade::convertTLorentzVectorToO2Track(kPiPlus, v0DecayProducts[1], v0DecayVertex, v0DaughterTrackParCovsPerfect[1], pdgDB);
        break;
      default:
        LOG(fatal) << "Unhandled V0 PDG code " << mcParticle.pdgCode();
    }

    // Store not reconstructed daughters, will update them in case reconstruction is successful
    float trackTime = (eventCollisionTimeNS + gRandom->Gaus(0., TimeResolutionNs)) * NsToMus;
    tracksV0Daugs.push_back(TrackAlice3{v0DaughterTrackParCovsPerfect[0], mcParticle.globalIndex(), trackTime, TimeResolutionUs, true, false, true, 1, TrackType::kGhostV0Daug});
    trackTime = (eventCollisionTimeNS + gRandom->Gaus(0., TimeResolutionNs)) * NsToMus;
    tracksV0Daugs.push_back(TrackAlice3{v0DaughterTrackParCovsPerfect[1], mcParticle.globalIndex(), trackTime, TimeResolutionUs, true, false, true, 1, TrackType::kGhostV0Daug});
    trackTime = (eventCollisionTimeNS + gRandom->Gaus(0., TimeResolutionNs)) * NsToMus;
    tracksV0Daugs.push_back(TrackAlice3{v0DaughterTrackParCovsPerfect[0], mcParticle.globalIndex(), trackTime, TimeResolutionUs, true, false, true, 1, 0, 0, TrackType::kGhostV0Daug});
    trackTime = (eventCollisionTimeNS + gRandom->Gaus(0., TimeResolutionNs)) * NsToMus;
    tracksV0Daugs.push_back(TrackAlice3{v0DaughterTrackParCovsPerfect[1], mcParticle.globalIndex(), trackTime, TimeResolutionUs, true, false, true, 1, 0, 0, TrackType::kGhostV0Daug});

    bool fillV0Table{false};
    for (int i = 0; i < NV0Prongs; i++) {
      isV0Reco[i] = false;
      nV0Hits[i] = 0;
      nV0SiliconHits[i] = 0;
      nV0TPCHits[i] = 0;
      if (enableSecondarySmearing) {
        if (secondaryLutSettings.useSecondaryLUT) {
          v0DaughterTrackParCovsTracked[i] = v0DaughterTrackParCovsPerfect[i];
          isV0Reco[i] = smearSecondaryWithLUT(v0DaughterTrackParCovsPerfect[i], v0DaughterTrackParCovsTracked[i],
                                              v0DaughterPdgs[i], dNdEta, nV0SiliconHits[i], v0HitRadii[i]);
          nV0Hits[i] = nV0SiliconHits[i];
        } else {
          nV0Hits[i] = fastTracker[icfg]->fastTrack(v0DaughterTrackParCovsPerfect[i], v0DaughterTrackParCovsTracked[i], dNdEta);
          nV0SiliconHits[i] = fastTracker[icfg]->getNSiliconPoints();
          nV0TPCHits[i] = fastTracker[icfg]->getNGasPoints();
          isV0Reco[i] = nV0SiliconHits[i] >= fastTrackerSettings.minSiliconHits ||
                        (nV0SiliconHits[i] >= fastTrackerSettings.minSiliconHitsIfTPCUsed &&
                         nV0TPCHits[i] >= fastTrackerSettings.minTPCClusters);
        }
        if (!isV0Reco[i]) {
          continue; // extra sure
        }
        fillSecondaryPtResQA(v0DaughterPdgs[i], v0DaughterTrackParCovsPerfect[i], v0DaughterTrackParCovsTracked[i]);

        if (v0DecaySettings.doV0QA) { // QA
          if (nV0Hits[i] < 0) {
            fillHistFullName<TH1>(Form("V0Building_Configuration_%i/hFastTrackerQA", icfg), o2::math_utils::abs(nV0Hits[i]));
          }
          for (uint32_t ih = 0; !secondaryLutSettings.useSecondaryLUT && ih < fastTracker[icfg]->getNHits(); ih++) {
            fillHistFullName<TH2>(Form("V0Building_Configuration_%i/hFastTrackerHits", icfg), fastTracker[icfg]->getHitZ(ih), std::hypot(fastTracker[icfg]->getHitX(ih), fastTracker[icfg]->getHitY(ih)));
          }
        }
      } else {
        isV0Reco[i] = true;
        v0DaughterTrackParCovsTracked[i] = v0DaughterTrackParCovsPerfect[i];
      }

      trackTime = (eventCollisionTimeNS + gRandom->Gaus(0., TimeResolutionNs)) * NsToMus;
      // TODO: flag to separate ghost and reco tracks
      TrackType trackType = isV0Reco[i] ? TrackType::kRecoV0Daug : TrackType::kGhostV0Daug;
      if (enableSecondarySmearing && secondaryLutSettings.useSecondaryLUT) {
        tracksV0Daugs[i] = TrackAlice3{v0DaughterTrackParCovsTracked[i], mcParticle.globalIndex(), trackTime, TimeResolutionUs, true, false, true, i + 2, nV0SiliconHits[i], nV0TPCHits[i], trackType};
        tracksV0Daugs[i].trackIU = v0HitRadii[i][0];
        tracksV0Daugs[i].trackOU = v0HitRadii[i][1];
      } else {
        tracksV0Daugs[i] = TrackAlice3{v0DaughterTrackParCovsTracked[i], mcParticle.globalIndex(), trackTime, TimeResolutionUs, true, false, true, i + 2, trackType};
      }
    }
    if (v0DecaySettings.doV0QA) {
      if (isV0Reco[0] && isV0Reco[1]) {
        fillHistFullName<TH1>(Form("V0Building_Configuration_%i/hV0Building", icfg), 1.0f);
        for (size_t indexV0 = 0; indexV0 < V0PDGs.size(); indexV0++) {
          if (mcParticle.pdgCode() == V0PDGs[indexV0]) {
            fillHistFullName<TH2>(Form("V0Building_Configuration_%i/%s/hReco", icfg, NameV0s[indexV0]), v0DecayRadius2D, mcParticle.pt());
          }
        }
      }
      if (isV0Reco[0]) {
        for (size_t indexV0 = 0; indexV0 < V0PDGs.size(); indexV0++) {
          if (mcParticle.pdgCode() == V0PDGs[indexV0]) {
            fillHistFullName<TH2>(Form("V0Building_Configuration_%i/%s/hRecoNegDaughterFromV0", icfg, NameV0s[indexV0]), v0DecayRadius2D, v0DecayProducts[0].Pt());
          }
        }
      }
      if (isV0Reco[1]) {
        for (size_t indexV0 = 0; indexV0 < V0PDGs.size(); indexV0++) {
          if (mcParticle.pdgCode() == V0PDGs[indexV0]) {
            fillHistFullName<TH2>(Form("V0Building_Configuration_%i/%s/hRecoPosDaughterFromV0", icfg, NameV0s[indexV0]), v0DecayRadius2D, v0DecayProducts[1].Pt());
          }
        }
      }
    }

    // +-~-+-~-+-~-+-~-+-~-+-~-+-~-+-~-+-~-+-~-+-~-+-~-+-~-+
    // combine particles into actual V0 candidate
    // V0 building starts here
    if (v0DecaySettings.findV0 && isV0Reco[0] && isV0Reco[1]) {
      if (v0DecaySettings.doV0QA) {
        fillHistFullName<TH1>(Form("V0Building_Configuration_%i/hV0Building", icfg), 2.0f);
      }

      // assign indices of the daughter particles
      thisV0.mcParticleId = mcParticle.globalIndex();
      thisV0.negativeId = trackTableOffset + 1;
      thisV0.positiveId = trackTableOffset + 2;

      // use DCA fitters
      int nCand = 0;
      bool dcaFitterV0Status = true;
      try {
        nCand = fitter.process(v0DaughterTrackParCovsTracked[0], v0DaughterTrackParCovsTracked[1]);
      } catch (...) {
        // LOG(error) << "Exception caught in DCA fitter process call!";
        dcaFitterV0Status = false;
      }
      if (nCand == 0) {
        dcaFitterV0Status = false;
      }

      fitter.propagateTracksToVertex();
      if (!fitter.isPropagateTracksToVertexDone()) {
        dcaFitterV0Status = false;
      }

      const u_int8_t fitterStatusCode = fitter.getFitStatus();
      histos.fill(HIST("hFitterStatusCode"), fitterStatusCode);
      // V0 found successfully
      if (dcaFitterV0Status) {
        if (v0DecaySettings.doV0QA) {
          fillHistFullName<TH1>(Form("V0Building_Configuration_%i/hV0Building", icfg), 3.0f);
        }

        std::array<float, 3> pos{};
        std::array<float, 3> posP{};
        std::array<float, 3> negP{};

        o2::track::TrackParCov pTrackAtPCA = fitter.getTrack(1); //  (positive)
        o2::track::TrackParCov nTrackAtPCA = fitter.getTrack(0); //  (negative)
        pTrackAtPCA.getPxPyPzGlo(posP);
        nTrackAtPCA.getPxPyPzGlo(negP);

        // get decay vertex coordinates
        const auto& pcaCandidate = fitter.getPCACandidate();
        for (int i = 0; i < NDim3D; i++) {
          pos[i] = pcaCandidate[i];
        }

        // calculate basic V0 properties here
        // DCA to PV taken care of in daughter tracks already, not necessary
        thisV0.dcaV0dau = std::sqrt(fitter.getChi2AtPCACandidate());
        thisV0.v0radius = std::hypot(pos[0], pos[1]);
        thisV0.pt = std::hypot(std::cos(v0DaughterTrackParCovsTracked[0].getPhi()) * v0DaughterTrackParCovsTracked[0].getPt() + std::cos(v0DaughterTrackParCovsTracked[1].getPhi()) * v0DaughterTrackParCovsTracked[1].getPt(),
                               std::sin(v0DaughterTrackParCovsTracked[0].getPhi()) * v0DaughterTrackParCovsTracked[0].getPt() + std::sin(v0DaughterTrackParCovsTracked[1].getPhi()) * v0DaughterTrackParCovsTracked[1].getPt());

        thisV0.mK0 = -1, thisV0.mLambda = -1, thisV0.mAntiLambda = -1; // initialize to unphysical values
        if (std::abs(mcParticle.pdgCode()) == kK0Short) {
          thisV0.mK0 = RecoDecay::m(std::array{std::array{posP[0], posP[1], posP[2]},
                                               std::array{negP[0], negP[1], negP[2]}},
                                    std::array{o2::constants::physics::MassPionCharged,
                                               o2::constants::physics::MassPionCharged});
        }

        if (mcParticle.pdgCode() == kLambda0) {
          thisV0.mLambda = RecoDecay::m(std::array{std::array{posP[0], posP[1], posP[2]},
                                                   std::array{negP[0], negP[1], negP[2]}},
                                        std::array{o2::constants::physics::MassProton,
                                                   o2::constants::physics::MassPionCharged});
        }

        if (mcParticle.pdgCode() == kLambda0Bar) {
          thisV0.mAntiLambda = RecoDecay::m(std::array{std::array{posP[0], posP[1], posP[2]},
                                                       std::array{negP[0], negP[1], negP[2]}},
                                            std::array{o2::constants::physics::MassPionCharged,
                                                       o2::constants::physics::MassProton});
        }

        if (v0DecaySettings.doV0QA) {
          fillHistFullName<TH1>(Form("V0Building_Configuration_%i/hV0Building", icfg), 4.0f);
          if (std::abs(mcParticle.pdgCode()) == kK0Short) {
            fillHistFullName<TH2>(Form("V0Building_Configuration_%i/K0/hMass", icfg), thisV0.mK0, thisV0.pt);
          }
          if (mcParticle.pdgCode() == kLambda0) {
            fillHistFullName<TH2>(Form("V0Building_Configuration_%i/Lambda/hMass", icfg), thisV0.mLambda, thisV0.pt);
          }
          if (mcParticle.pdgCode() == kLambda0Bar) {
            fillHistFullName<TH2>(Form("V0Building_Configuration_%i/AntiLambda/hMass", icfg), thisV0.mAntiLambda, thisV0.pt);
          }
        }

        LOG(info) << "Will fill V0 table for MC particle with PDG " << mcParticle.pdgCode() << " and global index " << mcParticle.globalIndex();
        fillV0Table = true;
      }
    }

    if (!fillV0Table) {
      tracksV0Daugs.clear(); // clear the tracks added for this V0 since we won't be filling the table
      return;                // don't fill the table if we didn't find a V0 candidate
    }

    // populate V0s
    tableUpgradeV0s(tableCollisions.lastIndex(), // now we know the collision index -> populate table
                    thisV0.mcParticleId,
                    thisV0.positiveId,
                    thisV0.negativeId,
                    thisV0.dcaV0dau,
                    thisV0.v0radius,
                    thisV0.mLambda,
                    thisV0.mAntiLambda,
                    thisV0.mK0,
                    thisV0.pt);
  }

  /// Function to compute the primary vertex position using the provided tracks and MC collision information
  /// \param mcCollision the MC collision information, used to get the true vertex position for comparison
  /// \param prmTrks the vector of tracks to be used for vertex reconstruction
  /// \param primaryVertex the output variable where the computed primary vertex will be stored
  template <typename McCollisionType, typename TrackT>
  void computeVertex(McCollisionType& mcCollision, std::vector<TrackT>& prmTrks, o2::vertexing::PVertex& primaryVertex)
  {

    if (!enablePrimaryVertexing) {
      primaryVertex.setXYZ(mcCollision.posX(), mcCollision.posY(), mcCollision.posZ());
      return;
    }
    vertexReconstructionEfficiencyCounters.first += 1;
    fillHist<TH1>("hVtxMultGen", prmTrks.size());
    std::vector<o2::MCCompLabel> lblTracks;
    std::vector<o2::vertexing::PVertex> vertices;
    std::vector<o2::vertexing::GIndex> vertexTrackIDs;
    std::vector<o2::vertexing::V2TRef> v2tRefs;
    std::vector<o2::MCEventLabel> lblVtx;
    lblVtx.emplace_back(mcCollision.globalIndex(), 1);
    std::vector<o2::dataformats::GlobalTrackID> idxVec; // store IDs

    idxVec.reserve(prmTrks.size());
    for (unsigned i = 0; i < prmTrks.size(); i++) {
      lblTracks.emplace_back(prmTrks[i].mcLabel, mcCollision.globalIndex(), 1, false);
      idxVec.emplace_back(i, o2::dataformats::GlobalTrackID::ITS); // let's say ITS
    }

    getHist<TH1>("hVtxTrials")->Fill(0); // Tried vertexing

    // Calculate vertices
    const int nVertices = vertexer.process(prmTrks, // track array
                                           idxVec,
                                           gsl::span<o2::InteractionRecord>{bcData},
                                           vertices,
                                           vertexTrackIDs,
                                           v2tRefs,
                                           gsl::span<const o2::MCCompLabel>{lblTracks},
                                           lblVtx);

    if (nVertices < 1) {
      if (doExtraQA) {
        histos.fill(HIST("h1dVerticesNotReco"), prmTrks.size());
      }
      return; // primary vertex not reconstructed
    }
    vertexReconstructionEfficiencyCounters.second += 1;
    getHist<TH1>("hVtxTrials")->Fill(1); // Succeeded vertexing

    // Find largest vertex
    int largestVertex = 0;
    for (int iv = 1; iv < nVertices; iv++) {
      if (vertices[iv].getNContributors() > vertices[largestVertex].getNContributors()) {
        largestVertex = iv;
      }
    }

    primaryVertex = vertices[largestVertex];

    const auto& contributorRef = v2tRefs[largestVertex];
    const int first = contributorRef.getFirstEntry();
    const int end = first + contributorRef.getEntries();

    for (int i = first; i < end; ++i) {
      const auto trackIndex = vertexTrackIDs[i].getIndex();
      prmTrks[trackIndex].isPVContributor = true;
    }

    if (doExtraQA) {
      histos.fill(HIST("h2dVerticesVsContributors"), primaryVertex.getNContributors(), nVertices);
    }
    fillHist<TH1>("hVtxMultReco", primaryVertex.getNContributors());
    fillHist<TH1>("hDeltaMultPVRecoGen", static_cast<int>(primaryVertex.getNContributors()) - static_cast<int>(prmTrks.size()));
    fillHist<TH2>("hDeltaXPVRecoGen", primaryVertex.getX() - mcCollision.posX(), primaryVertex.getNContributors());
    fillHist<TH2>("hDeltaYPVRecoGen", primaryVertex.getY() - mcCollision.posY(), primaryVertex.getNContributors());
    fillHist<TH2>("hDeltaZPVRecoGen", primaryVertex.getZ() - mcCollision.posZ(), primaryVertex.getNContributors());
  }

  /// Function to fill track information into the relevant tables and histograms
  /// \param tracks the vector of tracks to be processed
  /// \param primaryVertex the primary vertex position, used for DCA calculation
  void fillTracksInfo(std::vector<TrackAlice3> const& tracks, o2::vertexing::PVertex const& primaryVertex)
  {
    for (const auto& trackParCov : tracks) {
      // Fixme: collision index could be changeable
      aod::track::TrackTypeEnum trackType = aod::track::Track;

      if (populateTracksDCA) {
        float dcaXY = 1e+10, dcaZ = 1e+10;
        o2::track::TrackParCov trackParametrization(static_cast<const o2::track::TrackParCov&>(trackParCov));
        if (trackParametrization.propagateToDCA(primaryVertex, mMagneticField, &dcaInfo)) {
          dcaXY = dcaInfo.getY();
          dcaZ = dcaInfo.getZ();
        }
        if (doExtraQA && (!extraQAwithoutDecayDaughters || !trackParCov.isDecayDau)) {
          getHist<TH2>("h2dDCAxy")->Fill(trackParametrization.getPt(), dcaXY * CmToUm);
          getHist<TH2>("h2dDCAz")->Fill(trackParametrization.getPt(), dcaZ * CmToUm);
          histos.fill(HIST("hTrackXatDCA"), trackParametrization.getX());
        }
        tableTracksDCA(dcaXY, dcaZ);
        if (populateTracksDCACov) {
          tableTracksDCACov(dcaInfo.getSigmaY2(), dcaInfo.getSigmaZ2());
        }
      }
      tableStoredTracks(tableCollisions.lastIndex(), trackType, trackParCov.getX(), trackParCov.getAlpha(), trackParCov.getY(), trackParCov.getZ(), trackParCov.getSnp(), trackParCov.getTgl(), trackParCov.getQ2Pt());
      tableTracksExtension(trackParCov.getPt(), trackParCov.getP(), trackParCov.getEta(), trackParCov.getPhi());

      // TODO do we keep the rho as 0? Also the sigma's are duplicated information
      tableStoredTracksCov(std::sqrt(trackParCov.getSigmaY2()), std::sqrt(trackParCov.getSigmaZ2()), std::sqrt(trackParCov.getSigmaSnp2()),
                           std::sqrt(trackParCov.getSigmaTgl2()), std::sqrt(trackParCov.getSigma1Pt2()), 0, 0, 0, 0, 0, 0, 0, 0, 0, 0);
      tableTracksCovExtension(trackParCov.getSigmaY2(), trackParCov.getSigmaZY(), trackParCov.getSigmaZ2(), trackParCov.getSigmaSnpY(),
                              trackParCov.getSigmaSnpZ(), trackParCov.getSigmaSnp2(), trackParCov.getSigmaTglY(), trackParCov.getSigmaTglZ(), trackParCov.getSigmaTglSnp(),
                              trackParCov.getSigmaTgl2(), trackParCov.getSigma1PtY(), trackParCov.getSigma1PtZ(), trackParCov.getSigma1PtSnp(), trackParCov.getSigma1PtTgl(),
                              trackParCov.getSigma1Pt2());
      tableMcTrackLabels(trackParCov.mcLabel, 0);
      tableTracksExtraA3(trackParCov.nSiliconHits, trackParCov.nTPCHits, trackParCov.trackType, trackParCov.isPVContributor, -1, -1, -1, -1);

      // populate extra tables if required to do so
      if (populateTracksExtra) {
        tableStoredTracksExtra(0.0f, static_cast<uint32_t>(0), static_cast<uint8_t>(0), static_cast<uint8_t>(0), static_cast<uint8_t>(0),
                               static_cast<int8_t>(0), static_cast<int8_t>(0), static_cast<uint8_t>(0), static_cast<uint8_t>(0),
                               0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f,
                               0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f);
      }
      if (populateTrackSelection) {
        tableTrackSelection(static_cast<uint8_t>(0), false, false, false, false, false, false);
        tableTrackSelectionExtension(false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false);
      }
      tableTracksAlice3(true, trackParCov.trackIU, trackParCov.trackOU);
    }
  }

  /// Function to fill the pT resolution and DCA QA histograms of the reconstructed primary tracks
  /// \param tracks the reconstructed primary tracks
  /// \param primaryVertex the reconstructed primary vertex, used for the DCA calculation
  /// \param mcParticles the MC particles, used to retrieve the generated pT and the PDG code
  template <typename TMcParticles>
  void fillPrimaryTracksQA(std::vector<TrackAlice3> const& tracks, o2::vertexing::PVertex const& primaryVertex, TMcParticles const& mcParticles)
  {

    o2::dataformats::DCA dca;
    for (const auto& track : tracks) {
      const auto& mcParticle = mcParticles.rawIteratorAt(track.mcLabel - mcParticles.offset());
      const float ptGen = mcParticle.pt();
      const float ptRes = (track.getPt() - ptGen) / track.getPt();

      o2::track::TrackParCov trackAtDCA(static_cast<const o2::track::TrackParCov&>(track));
      const bool dcaOk = trackAtDCA.propagateToDCA(primaryVertex, mMagneticField, &dca);

      std::string species;
      switch (std::abs(mcParticle.pdgCode())) {
        case kElectron:
          species = "hEl";
          break;
        case kPiPlus:
          species = "hPi";
          break;
        case kKPlus:
          species = "hKa";
          break;
        case kProton:
          species = "hPr";
          break;
        default:
          break;
      }

      auto fillQA = [&](const std::string& prefix) {
        getHist<TH2>(prefix + "PtRes")->Fill(ptGen, ptRes);
        if (dcaOk) {
          getHist<TH2>(prefix + "DCAxy")->Fill(ptGen, dca.getY() * CmToUm);
          getHist<TH2>(prefix + "DCAz")->Fill(ptGen, dca.getZ() * CmToUm);
        }
      };
      fillQA("h");
      if (!species.empty()) {
        fillQA(species);
      }
    }
  }

  /// Function to fill the pT resolution QA histograms of the reconstructed secondary tracks
  /// \param pdgCode PDG code of the secondary particle
  /// \param perfectTrack the generated (unsmeared) track at the production point, used for the generated pT and the production radius
  /// \param recoTrack the reconstructed track
  void fillSecondaryPtResQA(const int pdgCode, o2::track::TrackParCov const& perfectTrack, o2::track::TrackParCov const& recoTrack)
  {
    if (!enableSecondarySmearing || !doExtraQA || std::isnan(recoTrack.getZ())) {
      return;
    }
    const float ptGen = perfectTrack.getPt();
    const float ptRes = (recoTrack.getPt() - ptGen) / recoTrack.getPt();
    const float radius = std::hypot(perfectTrack.getX(), perfectTrack.getY()); // production radius (cm)
    getHist<TH2>("hSecPtRes")->Fill(ptGen, ptRes);
    getHist<TH2>("hSecPtResVsR")->Fill(radius, ptRes);
    switch (std::abs(pdgCode)) {
      case kPiPlus:
        getHist<TH2>("hSecPiPtRes")->Fill(ptGen, ptRes);
        getHist<TH2>("hSecPiPtResVsR")->Fill(radius, ptRes);
        break;
      case kProton:
        getHist<TH2>("hSecPrPtRes")->Fill(ptGen, ptRes);
        getHist<TH2>("hSecPrPtResVsR")->Fill(radius, ptRes);
        break;
      default:
        break;
    }
  }

  /// Function to fill the efficiency QA histograms of the secondary tracks (generated pT, eta, production radius)
  /// \param pdgCode PDG code of the secondary particle
  /// \param perfectTrack the generated (unsmeared) track at the production point
  /// \param level "Gen" (findable secondaries) or "Reco" (findable and reconstructed)
  void fillSecondaryEffQA(const int pdgCode, o2::track::TrackParCov const& perfectTrack, const std::string& level)
  {
    const float radius = std::hypot(perfectTrack.getX(), perfectTrack.getY()); // production radius (cm)
    const float pt = perfectTrack.getPt();
    const float eta = perfectTrack.getEta();
    getHist<TH3>("hSec" + level)->Fill(pt, eta, radius);
    switch (std::abs(pdgCode)) {
      case kPiPlus:
        getHist<TH3>("hSecPi" + level)->Fill(pt, eta, radius);
        break;
      case kProton:
        getHist<TH3>("hSecPr" + level)->Fill(pt, eta, radius);
        break;
      default:
        break;
    }
  }

  /// Function to compute the bremsstrahlung loss of charged-particles for each layer of the current configuration
  /// \param mcParticle true MC particle to identify particle and get the energy
  /// \param trackParCov track of the particle to compute bremsstrahlung for
  void computeBremsstrahlungLoss(const auto& mcParticle, o2::track::TrackParCov& trackParCov)
  {
    if (!cfgBR.radiateBR) {
      return;
    }
    const o2::fastsim::GeometryEntry geoEntry = mGeoContainer.getEntry(icfg);

    for (auto const& layerName : geoEntry.getLayerNames()) {
      if (layerName.find("global") != std::string::npos) { // Layers with global tag are skipped
        continue;
      }

      float mass = o2::constants::physics::MassElectron;

      switch (std::abs(mcParticle.pdgCode())) {
        case kElectron:
          mass = o2::constants::physics::MassElectron;
          break;
        case kMuonMinus:
          mass = o2::constants::physics::MassMuon;
          break;
        case kPiPlus:
          mass = o2::constants::physics::MassPionCharged;
          break;
        case kKPlus:
          mass = o2::constants::physics::MassKaonCharged;
          break;
        case kProton:
          mass = o2::constants::physics::MassProton;
          break;
        default:
          break;
      }

      const float lambda = cfgBR.radiationStrength * mcParticle.e() * geoEntry.getFloatValue(layerName, "x0") / (mass * mass);
      const uint64_t nPhotons = gRandom->Poisson(lambda);
      const double initialMomentum = trackParCov.getP();
      for (uint64_t photon = 0; photon < nPhotons; ++photon) {
        float radiativeLoss = 1.0f - cfgBR.minEnergyFraction * std::pow(cfgBR.maxEnergyFraction / cfgBR.minEnergyFraction, gRandom->Rndm());
        trackParCov.setQ2Pt(trackParCov.getQ2Pt() / radiativeLoss);
      }

      double afterRadiationMomentum = trackParCov.getP();

      if (cfgBR.doBRQA) {
        getHist<TH1>("h1dNBRPhotons")->Fill(static_cast<double>(nPhotons));
        getHist<TH1>("h1dBREnergyLoss")->Fill((initialMomentum - afterRadiationMomentum) / afterRadiationMomentum);

        getHist<TH2>("h2dBRPtRes")->Fill(trackParCov.getPt(), (trackParCov.getPt() - mcParticle.pt()) / trackParCov.getPt());
        getHist<TH2>("h2dBRPtResAbs")->Fill(trackParCov.getPt(), trackParCov.getPt() - mcParticle.pt());
      }
    }
  }

  void processWithLUTs(aod::McCollision const& mcCollision, aod::McParticles const& mcParticles)
  {
    std::vector<int> genCascades;
    std::vector<int> genV0s;
    bcData.clear();
    recoPrimaries.clear();
    ghostPrimaries.clear();

    // *+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*
    // Study collision and perform vertexing
    float dNdEta{0.f}; // Charged particle multiplicity to use in the efficiency evaluation
    computeDNDEta(dNdEta, mcParticles);
    auto ir = irSampler.generateCollisionTime();
    const float eventCollisionTimeNS = ir.timeInBCNS;

    uint32_t multiplicityCounter = 0;
    // Now that the multiplicity is known, we can process the particles to smear them
    for (const auto& mcParticle : mcParticles) {
      if (!mcParticle.isPhysicalPrimary()) {
        continue;
      }

      const bool isCascadeToDecay = (mcParticle.pdgCode() == kXiMinus) && cascadeDecaySettings.decayXi;
      if (!isCascadeToDecay && ((std::fabs(mcParticle.eta()) > maxEta) || (mcParticle.pt() < minPt))) {
        continue;
      }

      const bool isV0ToDecay = std::find(V0PDGs.begin(), V0PDGs.end(), mcParticle.pdgCode()) != V0PDGs.end() && v0DecaySettings.decayV0;
      const bool longLivedToBeHandled = std::find(LongLivedHandledPDGs.begin(), LongLivedHandledPDGs.end(), std::abs(mcParticle.pdgCode())) != LongLivedHandledPDGs.end();
      const bool shortLivedToBeHandled = std::find(ShortLivedHandledPDGs.begin(), ShortLivedHandledPDGs.end(), std::abs(mcParticle.pdgCode())) != ShortLivedHandledPDGs.end();
      const bool nucleiToBeHandled = std::find(NucleiPDGs.begin(), NucleiPDGs.end(), std::abs(mcParticle.pdgCode())) != NucleiPDGs.end();
      const bool pdgsToBeHandled = longLivedToBeHandled ||
                                   (enableNucleiSmearing && nucleiToBeHandled) ||
                                   (isCascadeToDecay) || (isV0ToDecay) ||
                                   (shortLivedToBeHandled && fastPrimaryTrackerSettings.fastTrackShortLivedParticles);

      if (!pdgsToBeHandled) {
        continue;
      }

      if (isCascadeToDecay) {
        genCascades.push_back(mcParticle.globalIndex());
      }
      if (isV0ToDecay) {
        genV0s.push_back(mcParticle.globalIndex());
      }

      multiplicityCounter++;
      o2::track::TrackParCov trackParCov;
      const bool isDecayDaughter = (mcParticle.getProcess() == TMCProcess::kPDecay);
      if (doExtraQA) {
        histos.fill(HIST("hSimTrackX"), trackParCov.getX());
      }

      bool reconstructed = true;
      int nTrkHits = 0;
      std::array<float, 2> hitRadii = {-1.f, -1.f}; // {innermost, outermost}
      if (enablePrimarySmearing) {
        if (fastPrimaryTrackerSettings.fastTrackPrimaries && longLivedToBeHandled) {
          o2::track::TrackParCov perfectTrackParCov = o2::upgrade::convertMCParticleToO2Track(mcParticle, pdgDB);
          perfectTrackParCov.setPID(pdgCodeToPID(mcParticle.pdgCode()));
          computeBremsstrahlungLoss(mcParticle, perfectTrackParCov);
          nTrkHits = fastTracker[icfg]->fastTrack(perfectTrackParCov, trackParCov, dNdEta);
          hitRadii = {fastTracker[icfg]->getTrackIU(), fastTracker[icfg]->getTrackOU()};
          if (nTrkHits < fastPrimaryTrackerSettings.minSiliconHits) {
            reconstructed = false;
          }
        } else if (fastPrimaryTrackerSettings.fastTrackShortLivedParticles && shortLivedToBeHandled) {
          o2::track::TrackParCov perfectTrackParCov = o2::upgrade::convertMCParticleToO2Track(mcParticle, pdgDB);
          perfectTrackParCov.setPID(pdgCodeToPID(mcParticle.pdgCode()));
          computeBremsstrahlungLoss(mcParticle, perfectTrackParCov);
          const std::array<float, 3> decayVtx = decayer.generateDecayVertex(mcParticle, pdgDB);
          const float decayRadius2D = std::hypot(decayVtx[0], decayVtx[1]);
          nTrkHits = fastTracker[icfg]->fastTrack(perfectTrackParCov, trackParCov, dNdEta, decayRadius2D);
          hitRadii = {fastTracker[icfg]->getTrackIU(), fastTracker[icfg]->getTrackOU()};
          if (nTrkHits < fastPrimaryTrackerSettings.minSiliconHits) {
            reconstructed = false;
          }
        } else {
          trackParCov = o2::upgrade::convertMCParticleToO2Track(mcParticle, pdgDB);
          computeBremsstrahlungLoss(mcParticle, trackParCov);
          reconstructed = mSmearer[icfg]->smearTrack(trackParCov, mcParticle.pdgCode(), dNdEta);
          nTrkHits = fastTrackerSettings.minSiliconHits;
        }
        getHist<TH1>("hPtGenerated")->Fill(mcParticle.pt());
        getHist<TH1>("hPhiGenerated")->Fill(mcParticle.phi());
        switch (std::abs(mcParticle.pdgCode())) {
          case kElectron:
            getHist<TH1>("hPtGeneratedEl")->Fill(mcParticle.pt());
            break;
          case kPiPlus:
            getHist<TH1>("hPtGeneratedPi")->Fill(mcParticle.pt());
            break;
          case kKPlus:
            getHist<TH1>("hPtGeneratedKa")->Fill(mcParticle.pt());
            break;
          case kProton:
            getHist<TH1>("hPtGeneratedPr")->Fill(mcParticle.pt());
            break;
          default:
            break;
        }

        if (!reconstructed && !processUnreconstructedTracks) {
          continue;
        }

        getHist<TH1>("hPtReconstructed")->Fill(trackParCov.getPt());
        switch (std::abs(mcParticle.pdgCode())) {
          case kElectron:
            getHist<TH1>("hPtReconstructedEl")->Fill(mcParticle.pt());
            break;
          case kPiPlus:
            getHist<TH1>("hPtReconstructedPi")->Fill(mcParticle.pt());
            break;
          case kKPlus:
            getHist<TH1>("hPtReconstructedKa")->Fill(mcParticle.pt());
            break;
          case kProton:
            getHist<TH1>("hPtReconstructedPr")->Fill(mcParticle.pt());
            break;
          default:
            break;
        }
      }
      if (doExtraQA) {
        getHist<TH2>("h2dPtRes")->Fill(trackParCov.getPt(), (trackParCov.getPt() - mcParticle.pt()) / trackParCov.getPt());
        getHist<TH2>("h2dPtResAbs")->Fill(trackParCov.getPt(), trackParCov.getPt() - mcParticle.pt());
        histos.fill(HIST("hRecoTrackX"), trackParCov.getX());
      }

      if (TMath::IsNaN(trackParCov.getZ())) {
        histos.fill(HIST("hNaNBookkeeping"), 0.0f, 0.0f);
        continue; // capture smearing mistakes
      }
      histos.fill(HIST("hNaNBookkeeping"), 0.0f, 1.0f); // ok!

      // Time associated to the mcParticle: collision time + smearing
      float trackTime = (eventCollisionTimeNS + gRandom->Gaus(0., TimeResolutionNs)) * NsToMus;
      TrackType trackType = reconstructed ? TrackType::kRecoPrimary : TrackType::kGhostPrimary;
      bool isPVContributor = trackType == TrackType::kRecoPrimary;
      if (reconstructed) {
        recoPrimaries.push_back(TrackAlice3{trackParCov, mcParticle.globalIndex(), trackTime, TimeResolutionUs, isDecayDaughter, isPVContributor, false, 0, nTrkHits, trackType});
        recoPrimaries.back().trackIU = hitRadii[0];
        recoPrimaries.back().trackOU = hitRadii[1];
      } else {
        ghostPrimaries.push_back(TrackAlice3{trackParCov, mcParticle.globalIndex(), trackTime, TimeResolutionUs, isDecayDaughter, isPVContributor, false, 0, nTrkHits, trackType});
        ghostPrimaries.back().trackIU = hitRadii[0];
        ghostPrimaries.back().trackOU = hitRadii[1];
      }
    }

    // Compute primary vertex with primary tracks
    o2::vertexing::PVertex primaryVertex;
    if (enablePrimaryVertexing && recoPrimaries.size() <= MinTracksForReconstructingPV) {
      LOG(info) << "Not enough primary tracks (" << recoPrimaries.size() << ") to compute vertex, skipping vertexing and collision population.";
      return;
    }
    computeVertex(mcCollision, recoPrimaries, primaryVertex);
    getHist<TH1>("hPVz")->Fill(primaryVertex.getZ());
    if (enablePrimarySmearing && doExtraQA) {
      fillPrimaryTracksQA(recoPrimaries, primaryVertex, mcParticles);
    }
    // populate collisions
    tableCollisions(-1, // BC is irrelevant in synthetic MC tests for now, could be adjusted in future
                    primaryVertex.getX(), primaryVertex.getY(), primaryVertex.getZ(),
                    primaryVertex.getSigmaX2(), primaryVertex.getSigmaXY(), primaryVertex.getSigmaY2(),
                    primaryVertex.getSigmaXZ(), primaryVertex.getSigmaYZ(), primaryVertex.getSigmaZ2(),
                    0, primaryVertex.getChi2(), primaryVertex.getNContributors(),
                    eventCollisionTimeNS, 0.f); // For the moment the event collision time is taken as the "GEANT" time, the computation of the event time is done a posteriori from the tracks in the OTF TOF PID task
    tableMcCollisionLabels(mcCollision.globalIndex(), 0);
    tableCollisionsAlice3(dNdEta);
    tableOTFLUTConfigId(icfg); // Populate OTF LUT configuration ID

    // Study V0s and cascades
    int trackTableOffset = tableStoredTracks.lastIndex();
    std::vector<TrackAlice3> tracksCascadeProngs;
    for (size_t iCasc = 0; iCasc < genCascades.size(); iCasc++) {
      auto genCasc = mcParticles.rawIteratorAt(genCascades[iCasc] - mcParticles.offset());
      studyCascade(trackTableOffset, genCasc, tracksCascadeProngs, primaryVertex, dNdEta, eventCollisionTimeNS);
      fillTracksInfo(tracksCascadeProngs, primaryVertex);
      trackTableOffset += tracksCascadeProngs.size(); // each cascade takes 4 tracks in the table (cascade + 3 daughters)
      tracksCascadeProngs.clear();
    }

    std::vector<TrackAlice3> tracksV0Daugs;
    for (size_t iV0 = 0; iV0 < genV0s.size(); iV0++) {
      auto genV0 = mcParticles.rawIteratorAt(genV0s[iV0] - mcParticles.offset());
      studyV0(trackTableOffset, genV0, tracksV0Daugs, dNdEta, eventCollisionTimeNS);
      fillTracksInfo(tracksV0Daugs, primaryVertex);
      trackTableOffset += tracksV0Daugs.size(); // each V0 takes 2 tracks in the table (2 daughters)
      tracksV0Daugs.clear();
    }

    // *+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*
    // populate tracks
    fillTracksInfo(recoPrimaries, primaryVertex);
    fillTracksInfo(ghostPrimaries, primaryVertex);

    // do bookkeeping of fastTracker tracking
    if (enableSecondarySmearing && !secondaryLutSettings.useSecondaryLUT) {
      histos.fill(HIST("hCovMatOK"), 0.0f, fastTracker[icfg]->getCovMatNotOK());
      histos.fill(HIST("hCovMatOK"), 1.0f, fastTracker[icfg]->getCovMatOK());
    }
    if (doExtraQA) {
      histos.fill(HIST("hRecoVsSimMultiplicity"), multiplicityCounter, recoPrimaries.size());
      getHist<TH1>("hSimMultiplicity")->Fill(multiplicityCounter);
      getHist<TH1>("hRecoMultiplicity")->Fill(recoPrimaries.size());
    }

    LOG(debug) << " <- Finished processing OTF tracking with LUT configuration ID " << icfg;
  } // end process

  void processOnTheFly(aod::McCollision const& mcCollision, aod::McParticles const& mcParticles)
  {
    for (size_t igeo = 0; igeo < mSmearer.size(); ++igeo) {
      LOG(debug) << "  -> Processing OTF tracking with LUT configuration ID " << icfg;
      icfg = igeo;
      histPath = "Configuration_" + std::to_string(icfg) + "/";
      processWithLUTs(mcCollision, mcParticles);
    }
  }

  template <typename TMcParticles>
  void processConfigurationDev(aod::McCollision const& mcCollision, TMcParticles const& mcParticles)
  {
    size_t nReconstructedPrimaries = 0;
    tracksAlice3.clear();
    ghostTracksAlice3.clear();
    bcData.clear();
    cascadesAlice3.clear();
    v0sAlice3.clear();

    // generate collision time
    auto ir = irSampler.generateCollisionTime();
    const float eventCollisionTimeNS = ir.timeInBCNS;

    // First we compute the number of charged particles in the event
    float dNdEta{0.f};
    computeDNDEta(dNdEta, mcParticles);

    uint32_t multiplicityCounter = 0;
    // Now that the multiplicity is known, we can process the particles to smear them
    for (const auto& mcParticle : mcParticles) {
      const bool longLivedToBeHandled = std::find(LongLivedHandledPDGs.begin(), LongLivedHandledPDGs.end(), std::abs(mcParticle.pdgCode())) != LongLivedHandledPDGs.end();
      const bool shortLivedToBeHandled = std::find(ShortLivedHandledPDGs.begin(), ShortLivedHandledPDGs.end(), std::abs(mcParticle.pdgCode())) != ShortLivedHandledPDGs.end();
      const bool nucleiToBeHandled = std::find(NucleiPDGs.begin(), NucleiPDGs.end(), std::abs(mcParticle.pdgCode())) != NucleiPDGs.end();
      const bool pdgsToBeHandled = longLivedToBeHandled || (enableNucleiSmearing && nucleiToBeHandled) ||
                                   (shortLivedToBeHandled && fastPrimaryTrackerSettings.fastTrackShortLivedParticles);

      o2::upgrade::OTFParticle otfParticle(mcParticle);
      otfParticle.setBits(mcParticle.decayerBits_raw());
      if (otfParticle.hasNaN()) {
        continue;
      }

      if (!pdgsToBeHandled) {
        continue;
      }

      if (std::fabs(mcParticle.eta()) > maxEta) {
        continue;
      }

      if (mcParticle.pt() < minPt) {
        continue;
      }

      if (enablePrimarySmearing) {
        getHist<TH1>("hPtGenerated")->Fill(mcParticle.pt());
        getHist<TH1>("hPhiGenerated")->Fill(mcParticle.phi());
        switch (std::abs(mcParticle.pdgCode())) {
          case kElectron:
            getHist<TH1>("hPtGeneratedEl")->Fill(mcParticle.pt());
            break;
          case kPiPlus:
            getHist<TH1>("hPtGeneratedPi")->Fill(mcParticle.pt());
            break;
          case kKPlus:
            getHist<TH1>("hPtGeneratedKa")->Fill(mcParticle.pt());
            break;
          case kProton:
            getHist<TH1>("hPtGeneratedPr")->Fill(mcParticle.pt());
            break;
        }
      }

      multiplicityCounter++;
      o2::track::TrackParCov trackParCov;
      const float time = (eventCollisionTimeNS + gRandom->Gaus(0., TimeResolutionNs)) * NsToMus;

      bool reconstructed = false;
      int nTrkHits = 0;
      std::array<float, 2> hitRadii = {-1.f, -1.f}; // {innermost, outermost}
      const bool isSecondary = !otfParticle.isPrimary() && otfParticle.checkBit(o2::upgrade::DecayerBits::ProducedByDecayer) && otfParticle.isAlive();
      if (enablePrimarySmearing && longLivedToBeHandled && otfParticle.isPrimary()) {
        trackParCov = o2::upgrade::convertMCParticleToO2Track(mcParticle, pdgDB);
        computeBremsstrahlungLoss(mcParticle, trackParCov);
        reconstructed = mSmearer[icfg]->smearTrack(trackParCov, mcParticle.pdgCode(), dNdEta);
      } else if (shortLivedToBeHandled && fastPrimaryTrackerSettings.fastTrackShortLivedParticles && !(secondaryLutSettings.useSecondaryLUT && isSecondary)) {
        o2::track::TrackParCov perfectTrackParCov = o2::upgrade::convertMCParticleToO2Track(mcParticle, pdgDB);
        perfectTrackParCov.setPID(pdgCodeToPID(mcParticle.pdgCode()));
        computeBremsstrahlungLoss(mcParticle, perfectTrackParCov);
        nTrkHits = fastTracker[icfg]->fastTrack(perfectTrackParCov, trackParCov, dNdEta, mcParticle.decayRadius());
        hitRadii = {fastTracker[icfg]->getTrackIU(), fastTracker[icfg]->getTrackOU()};
        getHist<TH2>("h2dGenShortLivedParticleRadius")->Fill(mcParticle.decayRadius(), perfectTrackParCov.getPt());
        getHist<TH2>("h2dGenRadiusIniVsDecay")->Fill(std::hypot(perfectTrackParCov.getX(), perfectTrackParCov.getY()), mcParticle.decayRadius());
        if (nTrkHits < fastPrimaryTrackerSettings.minSiliconHits) {
          reconstructed = false;
        } else {
          reconstructed = true;
          getHist<TH2>("h2dRecShortLivedParticleRadius")->Fill(mcParticle.decayRadius(), perfectTrackParCov.getPt());
          getHist<TH2>("h2dRecRadiusIniVsDecay")->Fill(std::hypot(perfectTrackParCov.getX(), perfectTrackParCov.getY()), mcParticle.decayRadius());
          getHist<TH2>("h2dDecayRadiusVsNhits")->Fill(mcParticle.decayRadius(), nTrkHits);
          LOG(info) << mcParticle.decayRadius();
        }
      } else if (enableSecondarySmearing && isSecondary) {
        o2::track::TrackParCov perfectTrackParCov = o2::upgrade::convertMCParticleToO2Track(mcParticle, pdgDB);
        // efficiency QA (doExtraQA) denominator: findable secondaries (>= minFindableSiliconLayers crossed
        // silicon layers) of the species that are tracked (with a secondary LUT if LUTs are used)
        const bool isTracked = !secondaryLutSettings.useSecondaryLUT || mSecondarySmearer[icfg]->hasTable(mcParticle.pdgCode());
        const bool isFindable = doExtraQA && isTracked && fastTracker[icfg]->countSiliconLayerHits(perfectTrackParCov).count >= minFindableSiliconLayers;
        if (isFindable) {
          fillSecondaryEffQA(mcParticle.pdgCode(), perfectTrackParCov, "Gen");
        }
        if (secondaryLutSettings.useSecondaryLUT) {
          trackParCov = perfectTrackParCov;
          computeBremsstrahlungLoss(mcParticle, trackParCov);
          trackParCov.setPID(pdgCodeToPID(mcParticle.pdgCode()));
          bool wasSmeared = false;
          reconstructed = smearSecondaryWithLUT(perfectTrackParCov, trackParCov, mcParticle.pdgCode(), dNdEta, nTrkHits, hitRadii, &wasSmeared);
          if (!wasSmeared) {
            continue;
          }
        } else {
          computeBremsstrahlungLoss(mcParticle, perfectTrackParCov);
          perfectTrackParCov.setPID(pdgCodeToPID(mcParticle.pdgCode()));
          nTrkHits = fastTracker[icfg]->fastTrack(perfectTrackParCov, trackParCov, dNdEta);
          hitRadii = {fastTracker[icfg]->getTrackIU(), fastTracker[icfg]->getTrackOU()};
          reconstructed = nTrkHits >= fastTrackerSettings.minSiliconHits;
        }
        if (reconstructed) {
          fillSecondaryPtResQA(mcParticle.pdgCode(), perfectTrackParCov, trackParCov);
          if (isFindable && !std::isnan(trackParCov.getZ())) {
            fillSecondaryEffQA(mcParticle.pdgCode(), perfectTrackParCov, "Reco");
          }
        }
      }

      if (!reconstructed && !processUnreconstructedTracks) {
        continue; // failed to reconstruct track
      }

      if (std::isnan(trackParCov.getZ())) {
        histos.fill(HIST("hNaNBookkeeping"), 0.0f, 0.0f);
        continue; // capture smearing mistakes
      }

      histos.fill(HIST("hNaNBookkeeping"), 0.0f, 1.0f);
      if (enablePrimarySmearing) {
        const float ptResolution = (trackParCov.getPt() - mcParticle.pt()) / trackParCov.getPt();
        getHist<TH1>("hPtReconstructed")->Fill(trackParCov.getPt());
        if (otfParticle.isPrimary()) {
          getHist<TH2>("h2dPrimaryPtRes")->Fill(trackParCov.getPt(), ptResolution);
        } else {
          getHist<TH2>("h2dSecondaryPtRes")->Fill(trackParCov.getPt(), ptResolution);
        }
        if (std::abs(mcParticle.pdgCode()) == kElectron) {
          getHist<TH1>("hPtReconstructedEl")->Fill(trackParCov.getPt());
          if (otfParticle.isPrimary()) {
            getHist<TH2>("h2dPrimaryElPtRes")->Fill(trackParCov.getPt(), ptResolution);
          } else {
            getHist<TH2>("h2dSecondaryElPtRes")->Fill(trackParCov.getPt(), ptResolution);
          }
        }
        if (std::abs(mcParticle.pdgCode()) == kPiPlus) {
          getHist<TH1>("hPtReconstructedPi")->Fill(trackParCov.getPt());
          if (otfParticle.isPrimary()) {
            getHist<TH2>("h2dPrimaryPiPtRes")->Fill(trackParCov.getPt(), ptResolution);
          } else {
            getHist<TH2>("h2dSecondaryPiPtRes")->Fill(trackParCov.getPt(), ptResolution);
          }
        }
        if (std::abs(mcParticle.pdgCode()) == kKPlus) {
          getHist<TH1>("hPtReconstructedKa")->Fill(trackParCov.getPt());
          if (otfParticle.isPrimary()) {
            getHist<TH2>("h2dPrimaryKaPtRes")->Fill(trackParCov.getPt(), ptResolution);
          } else {
            getHist<TH2>("h2dSecondaryKaPtRes")->Fill(trackParCov.getPt(), ptResolution);
          }
        }
        if (std::abs(mcParticle.pdgCode()) == kProton) {
          getHist<TH1>("hPtReconstructedPr")->Fill(trackParCov.getPt());
          if (otfParticle.isPrimary()) {
            getHist<TH2>("h2dPrimaryPrPtRes")->Fill(trackParCov.getPt(), ptResolution);
          } else {
            getHist<TH2>("h2dSecondaryPrPtRes")->Fill(trackParCov.getPt(), ptResolution);
          }
        }
      }

      if (reconstructed) {
        tracksAlice3.push_back(TrackAlice3{trackParCov, mcParticle.globalIndex(), time, TimeResolutionUs, isSecondary, true, false, 0, nTrkHits, kRecoPrimary});
        tracksAlice3.back().trackIU = hitRadii[0];
        tracksAlice3.back().trackOU = hitRadii[1];
        // Only reconstructed primaries count toward PV acceptance
        if (otfParticle.isPrimary()) {
          ++nReconstructedPrimaries;
        }
      } else {
        ghostTracksAlice3.push_back(TrackAlice3{trackParCov, mcParticle.globalIndex(), time, TimeResolutionUs, isSecondary, false, false, false, 0, nTrkHits, kGhostPrimary});
        ghostTracksAlice3.back().trackIU = hitRadii[0];
        ghostTracksAlice3.back().trackOU = hitRadii[1];
      }
    }

    o2::vertexing::PVertex primaryVertex;
    const auto vertexTrackCount = secondaryLutSettings.useSecondaryLUT ? nReconstructedPrimaries : recoPrimaries.size();
    if (enablePrimaryVertexing && vertexTrackCount <= MinTracksForReconstructingPV) {
      LOG(info) << "Not enough tracks (" << vertexTrackCount << ") to compute vertex, skipping vertexing and collision population.";
      return;
    }
    computeVertex(mcCollision, tracksAlice3, primaryVertex);

    getHist<TH1>("hSimMultiplicity")->Fill(multiplicityCounter);
    getHist<TH1>("hRecoMultiplicity")->Fill(tracksAlice3.size());
    getHist<TH1>("hPVz")->Fill(primaryVertex.getZ());
    if (enablePrimarySmearing && doExtraQA) {
      std::vector<TrackAlice3> primaryTracks;
      std::copy_if(tracksAlice3.begin(), tracksAlice3.end(), std::back_inserter(primaryTracks), [](const TrackAlice3& track) { return !track.isDecayDau; });
      fillPrimaryTracksQA(primaryTracks, primaryVertex, mcParticles);
    }

    // *+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*
    // populate collisions
    tableCollisions(-1, // BC is irrelevant in synthetic MC tests for now, could be adjusted in future
                    primaryVertex.getX(), primaryVertex.getY(), primaryVertex.getZ(),
                    primaryVertex.getSigmaX2(), primaryVertex.getSigmaXY(), primaryVertex.getSigmaY2(),
                    primaryVertex.getSigmaXZ(), primaryVertex.getSigmaYZ(), primaryVertex.getSigmaZ2(),
                    0, primaryVertex.getChi2(), primaryVertex.getNContributors(),
                    eventCollisionTimeNS, 0.f); // For the moment the event collision time is taken as the "GEANT" time, the computation of the event time is done a posteriori from the tracks in the OTF TOF PID task
    tableMcCollisionLabels(mcCollision.globalIndex(), 0);
    tableCollisionsAlice3(dNdEta);
    tableOTFLUTConfigId(icfg); // Populate OTF LUT configuration ID

    // *+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*+~+*
    // populate tracks
    fillTracksInfo(tracksAlice3, primaryVertex);
    fillTracksInfo(ghostTracksAlice3, primaryVertex);
  }

  void processDecayer(aod::McCollision const& mcCollision, soa::Join<aod::McParticles, aod::OTFParticleExtras> const& mcParticles)
  {
    for (size_t igeo = 0; igeo < mSmearer.size(); ++igeo) {
      LOG(debug) << "  -> Processing OTF tracking with LUT configuration ID " << igeo;
      icfg = igeo;
      histPath = "Configuration_" + std::to_string(icfg) + "/";
      processConfigurationDev(mcCollision, mcParticles);
    }
  }

  PROCESS_SWITCH(OnTheFlyTracker, processOnTheFly, "Enable default workflow", true);
  PROCESS_SWITCH(OnTheFlyTracker, processDecayer, "Enable experimental decayer workflow", false);
};

/// Extends TracksExtra if necessary
struct OnTheFlyTrackerInitializer {
  Spawns<aod::TracksExtra> tableStoredTracksExtra;
  void init(InitContext const&) {}
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<OnTheFlyTracker>(cfgc),
    adaptAnalysisTask<OnTheFlyTrackerInitializer>(cfgc)};
}
