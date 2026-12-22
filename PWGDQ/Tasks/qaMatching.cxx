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
/// \file qaMatching.cxx
/// \brief Task to compute and evaluate DCA quantities
/// \author Nicolas Bizé <nicolas.bize@cern.ch>, SUBATECH
//
#include "PWGDQ/Core/MuonMatchingMlResponse.h"
#include "PWGDQ/Core/VarManager.h"

#include "Common/CCDB/RCTSelectionFlags.h"
#include "Common/Core/fwdtrackUtilities.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/CollisionAssociationTables.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/FwdTrackReAlignTables.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/TrackSelectionTables.h"
#include "Tools/ML/MlResponse.h"

#include <CCDB/BasicCCDBManager.h>
#include <CCDB/CcdbApi.h>
#include <CommonConstants/LHCConstants.h>
#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <CommonDataFormat/TimeStamp.h>
#include <DCAFitter/FwdDCAFitterN.h>
#include <DataFormatsParameters/GRPMagField.h>
#include <DetectorsBase/GeometryManager.h>
#include <DetectorsBase/Propagator.h>
#include <Field/MagneticField.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Array2D.h>
#include <Framework/Configurable.h>
#include <Framework/DataTypes.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/runDataProcessing.h>
#include <GlobalTracking/MatchGlobalFwd.h>
#include <MCHTracking/TrackExtrap.h>
#include <MCHTracking/TrackParam.h>
#include <MFTTracking/Constants.h>
#include <MathUtils/Utils.h>
#include <ReconstructionDataFormats/GlobalFwdTrack.h>
#include <ReconstructionDataFormats/TrackFwd.h>
#include <ReconstructionDataFormats/Vertex.h>

#include <Math/MatrixFunctions.h>
#include <Math/MatrixRepresentationsStatic.h>
#include <Math/ProbFuncMathCore.h>
#include <Math/SMatrix.h>
#include <Math/SVector.h>
#include <Math/Vector3Dfwd.h>
#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>
#include <TAxis.h>
#include <TGeoGlobalMagField.h>
#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <THnSparse.h>
#include <TPDGCode.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <random>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::aod;

namespace qamatching
{
DECLARE_SOA_COLUMN(P, p, float);
DECLARE_SOA_COLUMN(Pt, pt, float);
DECLARE_SOA_COLUMN(Eta, eta, float);
DECLARE_SOA_COLUMN(Phi, phi, float);
DECLARE_SOA_COLUMN(InvQPt, invQPt, float);
DECLARE_SOA_COLUMN(Tanl, tanl, float);
DECLARE_SOA_COLUMN(MatchLabel, matchLabel, int8_t);
DECLARE_SOA_COLUMN(MatchType, matchType, int8_t);
DECLARE_SOA_COLUMN(MatchChi2, matchChi2, float);
DECLARE_SOA_COLUMN(MatchScore, matchScore, float);
DECLARE_SOA_COLUMN(MatchRanking, matchRanking, int32_t);
DECLARE_SOA_COLUMN(UPCMode, upcMode, bool);
DECLARE_SOA_COLUMN(MftMultiplicity, mftMultiplicity, int32_t);
DECLARE_SOA_COLUMN(TrackType, trackType, int8_t);
DECLARE_SOA_COLUMN(MftMatchAttempts, mftMatchAttempts, int32_t);
DECLARE_SOA_COLUMN(IsTagged, isTagged, bool);
DECLARE_SOA_COLUMN(XAtVtx, xAtVtx, float);
DECLARE_SOA_COLUMN(YAtVtx, yAtVtx, float);
DECLARE_SOA_COLUMN(ZAtVtx, zAtVtx, float);
DECLARE_SOA_COLUMN(FXAtPlaneZ2, fXAtPlaneZ2, float);
DECLARE_SOA_COLUMN(FYAtPlaneZ2, fYAtPlaneZ2, float);
DECLARE_SOA_COLUMN(FZAtPlaneZ2, fZAtPlaneZ2, float);
DECLARE_SOA_COLUMN(PxAtVtx, pxAtVtx, float);
DECLARE_SOA_COLUMN(PyAtVtx, pyAtVtx, float);
DECLARE_SOA_COLUMN(PzAtVtx, pzAtVtx, float);
DECLARE_SOA_COLUMN(ColX, colX, float);
DECLARE_SOA_COLUMN(ColY, colY, float);
DECLARE_SOA_COLUMN(ColZ, colZ, float);
} // namespace qamatching

namespace o2::aod
{
DECLARE_SOA_TABLE(QaMatchingEvents, "AOD", "QAMEVT",
                  o2::soa::Index<>,
                  qamatching::MftMultiplicity,
                  qamatching::UPCMode,
                  qamatching::ColX,
                  qamatching::ColY,
                  qamatching::ColZ);
} // namespace o2::aod

namespace qamatching
{
DECLARE_SOA_INDEX_COLUMN_FULL_CUSTOM(ReducedEvent, reducedEvent, int32_t, o2::aod::QaMatchingEvents, "QAMEVTs", "");
} // namespace qamatching

namespace o2::aod
{
DECLARE_SOA_TABLE(QaMatchingMCHTrack, "AOD", "QAMCHTRK",
                  o2::soa::Index<>,
                  qamatching::ReducedEventId,
                  qamatching::TrackType,
                  qamatching::P,
                  qamatching::Pt,
                  qamatching::Eta,
                  qamatching::Phi,
                  qamatching::InvQPt,
                  qamatching::Tanl,
                  qamatching::MftMatchAttempts,
                  qamatching::IsTagged,
                  qamatching::XAtVtx,
                  qamatching::YAtVtx,
                  qamatching::ZAtVtx,
                  qamatching::FXAtPlaneZ2,
                  qamatching::FYAtPlaneZ2,
                  qamatching::FZAtPlaneZ2,
                  qamatching::PxAtVtx,
                  qamatching::PyAtVtx,
                  qamatching::PzAtVtx);
} // namespace o2::aod

namespace qamatching
{
DECLARE_SOA_INDEX_COLUMN_FULL_CUSTOM(ReducedTrack, reducedTrack, int32_t, o2::aod::QaMatchingMCHTrack, "QAMCHTRKs", "");
} // namespace qamatching

namespace o2::aod
{
DECLARE_SOA_TABLE(QaMatchingCandidates, "AOD", "QAMCAND",
                  o2::soa::Index<>,
                  qamatching::ReducedEventId,
                  qamatching::ReducedTrackId,
                  qamatching::MatchLabel,
                  qamatching::P,
                  qamatching::Pt,
                  qamatching::Eta,
                  qamatching::Phi,
                  qamatching::InvQPt,
                  qamatching::Tanl,
                  qamatching::MatchType,
                  qamatching::MatchChi2,
                  qamatching::MatchScore,
                  qamatching::MatchRanking,
                  qamatching::XAtVtx,
                  qamatching::YAtVtx,
                  qamatching::ZAtVtx,
                  qamatching::FXAtPlaneZ2,
                  qamatching::FYAtPlaneZ2,
                  qamatching::FZAtPlaneZ2,
                  qamatching::PxAtVtx,
                  qamatching::PyAtVtx,
                  qamatching::PzAtVtx);
} // namespace o2::aod

namespace qamatching
{
DECLARE_SOA_INDEX_COLUMN_FULL_CUSTOM(Candidate, candidate, int32_t, o2::aod::QaMatchingCandidates, "QAMCANDs", "");
} // namespace qamatching

using MyEvents = soa::Join<aod::Collisions, aod::EvSels, aod::FT0Mults, aod::PVMults, aod::CentFT0Ms, aod::CentFT0As, aod::CentFT0Cs>;
using MyEventsMC = soa::Join<aod::Collisions, aod::McCollisionLabels, aod::EvSels, aod::FT0Mults, aod::PVMults, aod::CentFT0Ms, aod::CentFT0As, aod::CentFT0Cs>;
using MyMuons = soa::Join<aod::FwdTracks, aod::FwdTracksCov, aod::FwdTrkCompColls>;
using MyMuonsReAlign = soa::Join<aod::FwdTracksReAlign, aod::FwdTrksCovReAlign>;
using MyMuonsMC = soa::Join<aod::FwdTracks, aod::FwdTracksCov, aod::McFwdTrackLabels, aod::FwdTracksDCA, aod::FwdTrkCompColls>;
using MyMFTs = aod::MFTTracks;
using MyMFTCovariances = aod::MFTTracksCov;
using MyMFTsMC = soa::Join<aod::MFTTracks, aod::McMFTTrackLabels>;

using MyMuon = MyMuons::iterator;
using MyMuonMC = MyMuonsMC::iterator;
using MyMFT = MyMFTs::iterator;
using MyMFTCovariance = MyMFTCovariances::iterator;

using SMatrix55 = ROOT::Math::SMatrix<double, 5, 5, ROOT::Math::MatRepSym<double, 5>>;
using SMatrix5 = ROOT::Math::SVector<double, 5>;

static float chi2ToScore(float chi2, int ndf, float chi2max)
{
  double p = -std::log10(ROOT::Math::chisquared_cdf_c(chi2, ndf));
  double pnorm = -std::log10(ROOT::Math::chisquared_cdf_c(chi2max, ndf));
  double result = (1.f / (p / pnorm + 1.f));
  return static_cast<float>(result);
}

static void setMatchTypeAxisLabels(TAxis* axis)
{
  axis->SetBinLabel(1, "true (leading)");
  axis->SetBinLabel(2, "wrong (leading)");
  axis->SetBinLabel(3, "decay (leading)");
  axis->SetBinLabel(4, "fake (leading)");
  axis->SetBinLabel(5, "true (non leading)");
  axis->SetBinLabel(6, "wrong (non leading)");
  axis->SetBinLabel(7, "decay (non leading)");
  axis->SetBinLabel(8, "fake (non leading)");
  axis->SetBinLabel(9, "unknown");
}

// The sampling engine is seeded in init() before use, after task construction.
// NOLINTNEXTLINE(bugprone-random-generator-seed)
struct QaMatching {

  template <class T, int nr, int nc>
  using Matrix = std::array<std::array<T, nc>, nr>;

  enum MuonMatchType {
    kMatchTypeTrueLeading = 0,
    kMatchTypeWrongLeading = 1,
    kMatchTypeDecayLeading = 2,
    kMatchTypeFakeLeading = 3,
    kMatchTypeTrueNonLeading = 4,
    kMatchTypeWrongNonLeading = 5,
    kMatchTypeDecayNonLeading = 6,
    kMatchTypeFakeNonLeading = 7,
    kMatchTypeUndefined = 8
  };

  enum MyPdg {
    kOmega = 333,
    kPsi2S = 100443,
    kUpsilon1S = 553,
    kUpsilon2S = 100553,
    kUpsilon3S = 200553
  };

  static constexpr std::array<int, 7> sPdgCodes{kOmega, o2::constants::physics::kPhi, o2::constants::physics::kJPsi, kPsi2S, kUpsilon1S, kUpsilon2S, kUpsilon3S};

  static constexpr int GlobalTrackTypeMax = 2;
  static constexpr int UpcMchInclusive = 0;
  static constexpr int UpcMchSingle = 1;
  static constexpr int UpcMchOppositeSignPair = 2;
  static constexpr int MchMidTrackType = 3;
  static constexpr int MftTrackTypeStandard = 0;
  static constexpr int MftTrackTypeCA = 1;
  static constexpr int ThetaAbsBoundaryDeg = 3;
  static constexpr double SlopeResolutionZ = 535.;
  static constexpr int MatchingDegreesOfFreedom = 5;
  static constexpr size_t MinCandidatesForDeltaChi2 = 2;
  static constexpr float MatchingScoreChi2Max = 50.f;
  static constexpr float InvalidDeltaChi2 = -1.f;
  static constexpr int ExtrapolationMethodStandard = 0;
  static constexpr int ExtrapolationMethodMftFirstPoint = 2;
  static constexpr int ExtrapolationMethodVertex = 3;
  static constexpr int ExtrapolationMethodMftDca = 4;
  static constexpr int DecayRankingDirect = 2;
  static constexpr float MatchingPlaneDefaultZ = -77.5;

  struct MatchingCandidate {
    int64_t collisionId{-1};
    int64_t globalTrackId{-1};
    int64_t muonTrackId{-1};
    int64_t mftTrackId{-1};
    int trackType{-1};
    o2::track::TrackParCovFwd mftTrackProp;
    o2::track::TrackParCovFwd mchTrackProp;
    double matchScore{-1};
    double matchChi2{-1};
    int matchRanking{-1};
    double matchScoreProd{-1};
    double matchChi2Prod{-1};
    int matchRankingProd{-1};
    MuonMatchType matchType{kMatchTypeUndefined};
  };

  Configurable<bool> cfgIsMc{"cfgIsMc", true, "Wheter the processed data is from MC simulations"};

  ////   Variables to control the plots output
  struct : ConfigurableGroup {
    Configurable<bool> cfgEnableSingleMuonPlots{"cfgEnableSingleMuonPlots", true, ""};
    Configurable<bool> cfgEnableDiMuonPlots{"cfgEnableDiMuonPlots", true, ""};
    Configurable<bool> cfgEnableDecayLengthPlots{"cfgEnableDecayLengthPlots", true, ""};
    Configurable<bool> cfgEnableMatchingFeaturesPlots{"cfgEnableMatchingFeaturesPlots", false, ""};
    Configurable<float> cfgSamplingFraction{"cfgSamplingFraction", 1.f, "Fraction of randomly selected events to be processed"};
  } configAnalysis;

  ////   Variables for selecting the collisions
  Configurable<float> cfgVtxZLow{"cfgVtxZLow", -10.0f, "Lower limit for the vertex z position"};
  Configurable<float> cfgVtxZUp{"cfgVtxZUp", 10.0f, "Upper limit for the vertex z position"};

  ////   Variables for selecting muon tracks
  Configurable<float> cfgPMchLow{"cfgPMchLow", 0.0f, ""};
  Configurable<float> cfgPtMchLow{"cfgPtMchLow", 0.7f, ""};
  Configurable<float> cfgEtaMchLow{"cfgEtaMchLow", -4.0f, ""};
  Configurable<float> cfgEtaMchUp{"cfgEtaMchUp", -2.5f, ""};
  Configurable<float> cfgRabsLow{"cfgRabsLow", 17.6f, ""};
  Configurable<float> cfgRabsUp{"cfgRabsUp", 89.5f, ""};
  Configurable<float> cfgPdcaUp{"cfgPdcaUp", 6.f, ""};
  Configurable<float> cfgTrackChi2MchUp{"cfgTrackChi2MchUp", 5.f, ""};
  Configurable<float> cfgMatchingChi2MchMidUp{"cfgMatchingChi2MchMidUp", 999.f, ""};

  ////   Variables for selecting mft tracks
  Configurable<float> cfgEtaMftLow{"cfgEtaMftLow", -3.6f, ""};
  Configurable<float> cfgEtaMftUp{"cfgEtaMftUp", -2.5f, ""};
  Configurable<int> cfgTrackNClustMftLow{"cfgTrackNClustMftLow", 7, ""};
  Configurable<float> cfgTrackChi2MftUp{"cfgTrackChi2MftUp", 999.f, ""};

  ////   Variables for selecting global tracks
  Configurable<float> cfgMatchingChi2ScoreMftMchLow{"cfgMatchingChi2ScoreMftMchLow", chi2ToScore(50.f, 5, 50.f), ""};

  ////   Variables for selecting tagged muons
  Configurable<int> cfgMuonTaggingNCrossedMftPlanesLow{"cfgMuonTaggingNCrossedMftPlanesLow", 5, ""};
  Configurable<float> cfgMuonTaggingTrackChi2MchUp{"cfgMuonTaggingTrackChi2MchUp", 5.f, ""};
  Configurable<float> cfgMuonTaggingPMchLow{"cfgMuonTaggingPMchLow", 0.0f, ""};
  Configurable<float> cfgMuonTaggingPtMchLow{"cfgMuonTaggingPtMchLow", 0.7f, ""};
  Configurable<float> cfgMuonTaggingEtaMchLow{"cfgMuonTaggingEtaMchLow", -3.6f, ""};
  Configurable<float> cfgMuonTaggingEtaMchUp{"cfgMuonTaggingEtaMchUp", -2.5f, ""};
  Configurable<float> cfgMuonTaggingRabsLow{"cfgMuonTaggingRabsLow", 17.6f, ""};
  Configurable<float> cfgMuonTaggingRabsUp{"cfgMuonTaggingRabsUp", 89.5f, ""};
  Configurable<float> cfgMuonTaggingPdcaUp{"cfgMuonTaggingPdcaUp", 4.f, ""};
  Configurable<float> cfgMuonTaggingRadiusAtMftFrontLow{"cfgMuonTaggingRadiusAtMftFrontLow", 3.f, ""};
  Configurable<float> cfgMuonTaggingRadiusAtMftFrontUp{"cfgMuonTaggingRadiusAtMftFrontUp", 9.f, ""};
  Configurable<float> cfgMuonTaggingRadiusAtMftBackLow{"cfgMuonTaggingRadiusAtMftBackLow", 5.f, ""};
  Configurable<float> cfgMuonTaggingRadiusAtMftBackUp{"cfgMuonTaggingRadiusAtMftBackUp", 12.f, ""};
  Configurable<float> cfgMuonTaggingChi2DiffLow{"cfgMuonTaggingChi2DiffLow", 100.f, ""};

  ////   Variables for forward two-prong fitter
  struct : ConfigurableGroup {
    Configurable<bool> cfgFitterTwoProngFwdPropagateToPCA{"cfgFitterTwoProngFwdPropagateToPCA", true, ""};
    Configurable<float> cfgFitterTwoProngFwdMaxR{"cfgFitterTwoProngFwdMaxR", 200.f, ""};
    Configurable<float> cfgFitterTwoProngFwdMinParamChange{"cfgFitterTwoProngFwdMinParamChange", 1.0e-3f, ""};
    Configurable<float> cfgFitterTwoProngFwdMinRelChi2Change{"cfgFitterTwoProngFwdMinRelChi2Change", 0.9f, ""};
    Configurable<bool> cfgFitterTwoProngFwdUseAbsDCA{"cfgFitterTwoProngFwdUseAbsDCA", true, ""};
  } configFitterTwoProngFwd;

  ////   Variables for ccdb
  Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
  Configurable<std::string> grpPath{"grpPath", "GLO/GRP/GRP", "Path of the grp file"};
  Configurable<std::string> grpMagPath{"grpMagPath", "GLO/Config/GRPMagField", "CCDB path of the GRPMagField object"};
  Configurable<std::string> geoPath{"geoPath", "GLO/Config/GeometryAligned", "Path of the geometry file"};

  // CCDB connection configurables
  struct : ConfigurableGroup {
    Configurable<std::string> cfgCcdbUrl{"cfgCcdbUrl", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
    Configurable<int64_t> cfgCcdbNoLaterThan{"cfgCcdbNoLaterThan", std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count(), "latest acceptable timestamp of creation for the object"};
    Configurable<std::string> cfgGrpPath{"cfgGrpPath", "GLO/GRP/GRP", "Path of the grp file"};
    Configurable<std::string> cfgGeoPath{"cfgGeoPath", "GLO/Config/GeometryAligned", "Path of the geometry file"};
    Configurable<std::string> cfgGrpmagPath{"cfgGrpmagPath", "GLO/Config/GRPMagField", "CCDB path of the GRPMagField object"};
  } configCcdb;

  ///    Variables for histograms configuration
  Configurable<int> cfgNCandidatesMax{"cfgNCandidatesMax", 5, "Number of matching candidates stored for each muon track"};
  Configurable<int> cfgMftTrackMultiplicityMax{"cfgMftTrackMultiplicityMax", 1000, "Maximum number of MFT tracks per collision"};

  Configurable<int> cfgQaMatchingAodDebug{"cfgQaMatchingAodDebug", 0, "If >0, print AO2D filling debug (0=off, N=max collisions)"};
  Configurable<int> cfgUPCMode{"cfgUPCMode", -1, "UPC event selection (-1=all, 0=non-UPC, 1=UPC with cfgUPCMchSelection)"};

  // MCH selection applied only when cfgUPCMode=1. Change cfgUPCMchSelection in
  // the task configuration (or its default below) to choose:
  //   0 = inclusive: at least one MCH track, with no charge requirement;
  //   1 = single muon: exactly one MCH track, with either charge;
  //   2 = opposite-sign pair (default): exactly two MCH tracks, one of each sign.
  // Count collision-associated standalone MCH/MCH-MID rows before quality cuts,
  // not global matching candidates. Every mode also requires at least one MFT
  // track. For cfgUPCMode=0 or -1, this additional MCH selection is not applied.
  Configurable<int> cfgUPCMchSelection{"cfgUPCMchSelection", int{UpcMchOppositeSignPair}, "MCH selection for cfgUPCMode=1, before quality cuts (0=at least one MCH, 1=exactly one MCH, 2=exactly two opposite-sign MCH; default=2)"};

  double mBzAtMftCenter{0};

  o2::globaltracking::MatchGlobalFwd mExtrap;

  using MatchingFunc = std::function<std::tuple<double, int>(const o2::dataformats::GlobalFwdTrack& mchtrack, const o2::track::TrackParCovFwd& mfttrack)>;
  std::map<std::string, MatchingFunc> mMatchingFunctionMap; ///< MFT-MCH Matching function

  // Chi2 matching interface
  static constexpr int Chi2FunctionsNum = 5;
  struct : ConfigurableGroup {
    Configurable<std::string> cfgChi2FunctionLabel1{"cfgChi2FunctionLabel1", std::string{"ProdAll"}, "Text label identifying this chi2 matching method"};
    Configurable<std::string> cfgChi2FunctionLabel2{"cfgChi2FunctionLabel2", std::string{"MatchXYPhiTanlMom"}, "Text label identifying this chi2 matching method"};
    Configurable<std::string> cfgChi2FunctionLabel3{"cfgChi2FunctionLabel3", std::string{"MatchXYPhiTanl"}, "Text label identifying this chi2 matching method"};
    Configurable<std::string> cfgChi2FunctionLabel4{"cfgChi2FunctionLabel4", std::string{""}, "Text label identifying this chi2 matching method"};
    Configurable<std::string> cfgChi2FunctionLabel5{"cfgChi2FunctionLabel5", std::string{""}, "Text label identifying this chi2 matching method"};
    std::array<Configurable<std::string>*, Chi2FunctionsNum> functionLabels{
      &cfgChi2FunctionLabel1, &cfgChi2FunctionLabel2, &cfgChi2FunctionLabel3, &cfgChi2FunctionLabel4, &cfgChi2FunctionLabel5};

    Configurable<std::string> cfgChi2FunctionName1{"cfgChi2FunctionName1", std::string{"prod"}, "Name of the chi2 matching function"};
    Configurable<std::string> cfgChi2FunctionName2{"cfgChi2FunctionName2", std::string{"matchALL"}, "Name of the chi2 matching function"};
    Configurable<std::string> cfgChi2FunctionName3{"cfgChi2FunctionName3", std::string{"matchXYPhiTanl"}, "Name of the chi2 matching function"};
    Configurable<std::string> cfgChi2FunctionName4{"cfgChi2FunctionName4", std::string{""}, "Name of the chi2 matching function"};
    Configurable<std::string> cfgChi2FunctionName5{"cfgChi2FunctionName5", std::string{""}, "Name of the chi2 matching function"};
    std::array<Configurable<std::string>*, Chi2FunctionsNum> functionNames{
      &cfgChi2FunctionName1, &cfgChi2FunctionName2, &cfgChi2FunctionName3, &cfgChi2FunctionName4, &cfgChi2FunctionName5};

    Configurable<float> cfgChi2FunctionMatchingScoreCut1{"cfgChi2FunctionMatchingScoreCut1", 0.f, "Minimum score value for selecting good matches"};
    Configurable<float> cfgChi2FunctionMatchingScoreCut2{"cfgChi2FunctionMatchingScoreCut2", 0.5f, "Minimum score value for selecting good matches"};
    Configurable<float> cfgChi2FunctionMatchingScoreCut3{"cfgChi2FunctionMatchingScoreCut3", 0.5f, "Minimum score value for selecting good matches"};
    Configurable<float> cfgChi2FunctionMatchingScoreCut4{"cfgChi2FunctionMatchingScoreCut4", 0.5f, "Minimum score value for selecting good matches"};
    Configurable<float> cfgChi2FunctionMatchingScoreCut5{"cfgChi2FunctionMatchingScoreCut5", 0.5f, "Minimum score value for selecting good matches"};
    std::array<Configurable<float>*, Chi2FunctionsNum> matchingScoreCuts{
      &cfgChi2FunctionMatchingScoreCut1, &cfgChi2FunctionMatchingScoreCut2, &cfgChi2FunctionMatchingScoreCut3, &cfgChi2FunctionMatchingScoreCut4, &cfgChi2FunctionMatchingScoreCut5};

    Configurable<float> cfgChi2FunctionMatchingPlaneZ1{"cfgChi2FunctionMatchingPlaneZ1", static_cast<float>(o2::mft::constants::mft::LayerZCoordinate()[9]), "Z position of the matching plane"};
    Configurable<float> cfgChi2FunctionMatchingPlaneZ2{"cfgChi2FunctionMatchingPlaneZ2", static_cast<float>(o2::mft::constants::mft::LayerZCoordinate()[9]), "Z position of the matching plane"};
    Configurable<float> cfgChi2FunctionMatchingPlaneZ3{"cfgChi2FunctionMatchingPlaneZ3", static_cast<float>(o2::mft::constants::mft::LayerZCoordinate()[9]), "Z position of the matching plane"};
    Configurable<float> cfgChi2FunctionMatchingPlaneZ4{"cfgChi2FunctionMatchingPlaneZ4", static_cast<float>(o2::mft::constants::mft::LayerZCoordinate()[9]), "Z position of the matching plane"};
    Configurable<float> cfgChi2FunctionMatchingPlaneZ5{"cfgChi2FunctionMatchingPlaneZ5", static_cast<float>(o2::mft::constants::mft::LayerZCoordinate()[9]), "Z position of the matching plane"};
    std::array<Configurable<float>*, Chi2FunctionsNum> matchingPlaneZs{
      &cfgChi2FunctionMatchingPlaneZ1, &cfgChi2FunctionMatchingPlaneZ2, &cfgChi2FunctionMatchingPlaneZ3, &cfgChi2FunctionMatchingPlaneZ4, &cfgChi2FunctionMatchingPlaneZ5};

    Configurable<int> cfgChi2MatchingExtrapMethod1{"cfgChi2MatchingExtrapMethod1", 0, "Method for MCH track extrapolation to maching plane"};
    Configurable<int> cfgChi2MatchingExtrapMethod2{"cfgChi2MatchingExtrapMethod2", 0, "Method for MCH track extrapolation to maching plane"};
    Configurable<int> cfgChi2MatchingExtrapMethod3{"cfgChi2MatchingExtrapMethod3", 0, "Method for MCH track extrapolation to maching plane"};
    Configurable<int> cfgChi2MatchingExtrapMethod4{"cfgChi2MatchingExtrapMethod4", 0, "Method for MCH track extrapolation to maching plane"};
    Configurable<int> cfgChi2MatchingExtrapMethod5{"cfgChi2MatchingExtrapMethod5", 0, "Method for MCH track extrapolation to maching plane"};
    std::array<Configurable<int>*, Chi2FunctionsNum> matchingExtrapMethods{
      &cfgChi2MatchingExtrapMethod1, &cfgChi2MatchingExtrapMethod2, &cfgChi2MatchingExtrapMethod3, &cfgChi2MatchingExtrapMethod4, &cfgChi2MatchingExtrapMethod5};
  } configChi2MatchingOptions;

  // ML interface
  static constexpr int MlModelsNum = 5;
  struct : ConfigurableGroup {
    Configurable<std::string> cfgMlModelLabel1{"cfgMlModelLabel1", std::string{""}, "Text label identifying this group of ML models"};
    Configurable<std::string> cfgMlModelLabel2{"cfgMlModelLabel2", std::string{""}, "Text label identifying this group of ML models"};
    Configurable<std::string> cfgMlModelLabel3{"cfgMlModelLabel3", std::string{""}, "Text label identifying this group of ML models"};
    Configurable<std::string> cfgMlModelLabel4{"cfgMlModelLabel4", std::string{""}, "Text label identifying this group of ML models"};
    Configurable<std::string> cfgMlModelLabel5{"cfgMlModelLabel5", std::string{""}, "Text label identifying this group of ML models"};
    std::array<Configurable<std::string>*, MlModelsNum> modelLabels{
      &cfgMlModelLabel1, &cfgMlModelLabel2, &cfgMlModelLabel3, &cfgMlModelLabel4, &cfgMlModelLabel5};

    Configurable<std::string> cfgMlModelPathCcdb1{"cfgMlModelPathCcdb1", "Users/m/mcoquet/MLTest", "Paths of models on CCDB"};
    Configurable<std::string> cfgMlModelPathCcdb2{"cfgMlModelPathCcdb2", std::string{""}, "Paths of models on CCDB"};
    Configurable<std::string> cfgMlModelPathCcdb3{"cfgMlModelPathCcdb3", std::string{""}, "Paths of models on CCDB"};
    Configurable<std::string> cfgMlModelPathCcdb4{"cfgMlModelPathCcdb4", std::string{""}, "Paths of models on CCDB"};
    Configurable<std::string> cfgMlModelPathCcdb5{"cfgMlModelPathCcdb5", std::string{""}, "Paths of models on CCDB"};
    std::array<Configurable<std::string>*, MlModelsNum> modelPathCcds{
      &cfgMlModelPathCcdb1, &cfgMlModelPathCcdb2, &cfgMlModelPathCcdb3, &cfgMlModelPathCcdb4, &cfgMlModelPathCcdb5};

    Configurable<std::string> cfgMlModelName1{"cfgMlModelName1", "model.onnx", "ONNX file names for each pT bin (if not from CCDB full path)"};
    Configurable<std::string> cfgMlModelName2{"cfgMlModelName2", std::string{""}, "ONNX file names for each pT bin (if not from CCDB full path)"};
    Configurable<std::string> cfgMlModelName3{"cfgMlModelName3", std::string{""}, "ONNX file names for each pT bin (if not from CCDB full path)"};
    Configurable<std::string> cfgMlModelName4{"cfgMlModelName4", std::string{""}, "ONNX file names for each pT bin (if not from CCDB full path)"};
    Configurable<std::string> cfgMlModelName5{"cfgMlModelName5", std::string{""}, "ONNX file names for each pT bin (if not from CCDB full path)"};
    std::array<Configurable<std::string>*, MlModelsNum> modelNames{
      &cfgMlModelName1, &cfgMlModelName2, &cfgMlModelName3, &cfgMlModelName4, &cfgMlModelName5};

    Configurable<std::vector<std::string>> cfgMlInputFeatures1{"cfgMlInputFeatures1", std::vector<std::string>{"chi2MCHMFT"}, "Names of ML model input features"};
    Configurable<std::vector<std::string>> cfgMlInputFeatures2{"cfgMlInputFeatures2", std::vector<std::string>{}, "Names of ML model input features"};
    Configurable<std::vector<std::string>> cfgMlInputFeatures3{"cfgMlInputFeatures3", std::vector<std::string>{}, "Names of ML model input features"};
    Configurable<std::vector<std::string>> cfgMlInputFeatures4{"cfgMlInputFeatures4", std::vector<std::string>{}, "Names of ML model input features"};
    Configurable<std::vector<std::string>> cfgMlInputFeatures5{"cfgMlInputFeatures5", std::vector<std::string>{}, "Names of ML model input features"};
    std::array<Configurable<std::vector<std::string>>*, MlModelsNum> inputFeatures{
      &cfgMlInputFeatures1, &cfgMlInputFeatures2, &cfgMlInputFeatures3, &cfgMlInputFeatures4, &cfgMlInputFeatures5};

    Configurable<float> cfgMlModelMatchingScoreCut1{"cfgMlModelMatchingScoreCut1", 0.f, "Minimum score value for selecting good matches"};
    Configurable<float> cfgMlModelMatchingScoreCut2{"cfgMlModelMatchingScoreCut2", 0.f, "Minimum score value for selecting good matches"};
    Configurable<float> cfgMlModelMatchingScoreCut3{"cfgMlModelMatchingScoreCut3", 0.f, "Minimum score value for selecting good matches"};
    Configurable<float> cfgMlModelMatchingScoreCut4{"cfgMlModelMatchingScoreCut4", 0.f, "Minimum score value for selecting good matches"};
    Configurable<float> cfgMlModelMatchingScoreCut5{"cfgMlModelMatchingScoreCut5", 0.f, "Minimum score value for selecting good matches"};
    std::array<Configurable<float>*, MlModelsNum> matchingScoreCuts{
      &cfgMlModelMatchingScoreCut1, &cfgMlModelMatchingScoreCut2, &cfgMlModelMatchingScoreCut3, &cfgMlModelMatchingScoreCut4, &cfgMlModelMatchingScoreCut5};

    Configurable<float> cfgMlModelMatchingPlaneZ1{"cfgMlModelMatchingPlaneZ1", static_cast<float>(o2::mft::constants::mft::LayerZCoordinate()[9]), "Z position of the matching plane"};
    Configurable<float> cfgMlModelMatchingPlaneZ2{"cfgMlModelMatchingPlaneZ2", 0.f, "Z position of the matching plane"};
    Configurable<float> cfgMlModelMatchingPlaneZ3{"cfgMlModelMatchingPlaneZ3", 0.f, "Z position of the matching plane"};
    Configurable<float> cfgMlModelMatchingPlaneZ4{"cfgMlModelMatchingPlaneZ4", 0.f, "Z position of the matching plane"};
    Configurable<float> cfgMlModelMatchingPlaneZ5{"cfgMlModelMatchingPlaneZ5", 0.f, "Z position of the matching plane"};
    std::array<Configurable<float>*, MlModelsNum> matchingPlaneZs{
      &cfgMlModelMatchingPlaneZ1, &cfgMlModelMatchingPlaneZ2, &cfgMlModelMatchingPlaneZ3, &cfgMlModelMatchingPlaneZ4, &cfgMlModelMatchingPlaneZ5};

    Configurable<float> cfgMlModelMatchingPlane2Z1{"cfgMlModelMatchingPlane2Z1", 0.f, "Z position of the second matching plane, default value of 0.f  runs single plane matching"};
    Configurable<float> cfgMlModelMatchingPlane2Z2{"cfgMlModelMatchingPlane2Z2", 0.f, "Z position of the second matching plane, default value of 0.f  runs single plane matching"};
    Configurable<float> cfgMlModelMatchingPlane2Z3{"cfgMlModelMatchingPlane2Z3", 0.f, "Z position of the second matching plane, default value of 0.f  runs single plane matching"};
    Configurable<float> cfgMlModelMatchingPlane2Z4{"cfgMlModelMatchingPlane2Z4", 0.f, "Z position of the second matching plane, default value of 0.f  runs single plane matching"};
    Configurable<float> cfgMlModelMatchingPlane2Z5{"cfgMlModelMatchingPlane2Z5", 0.f, "Z position of the second matching plane, default value of 0.f  runs single plane matching"};
    std::array<Configurable<float>*, MlModelsNum> matchingPlanes2Z{
      &cfgMlModelMatchingPlane2Z1, &cfgMlModelMatchingPlane2Z2, &cfgMlModelMatchingPlane2Z3, &cfgMlModelMatchingPlane2Z4, &cfgMlModelMatchingPlane2Z5};

    Configurable<int> cfgMlMatchingExtrapMethod1{"cfgMlMatchingExtrapMethod1", 0, "Method for MCH track extrapolation to maching plane"};
    Configurable<int> cfgMlMatchingExtrapMethod2{"cfgMlMatchingExtrapMethod2", 0, "Method for MCH track extrapolation to maching plane"};
    Configurable<int> cfgMlMatchingExtrapMethod3{"cfgMlMatchingExtrapMethod3", 0, "Method for MCH track extrapolation to maching plane"};
    Configurable<int> cfgMlMatchingExtrapMethod4{"cfgMlMatchingExtrapMethod4", 0, "Method for MCH track extrapolation to maching plane"};
    Configurable<int> cfgMlMatchingExtrapMethod5{"cfgMlMatchingExtrapMethod5", 0, "Method for MCH track extrapolation to maching plane"};
    std::array<Configurable<int>*, MlModelsNum> matchingExtrapMethods{
      &cfgMlMatchingExtrapMethod1, &cfgMlMatchingExtrapMethod2, &cfgMlMatchingExtrapMethod3, &cfgMlMatchingExtrapMethod4, &cfgMlMatchingExtrapMethod5};
  } configMlOptions;

  std::vector<double> binsPtMl;
  std::array<double, 1> cutValues{};
  std::vector<int> cutDirMl;
  std::map<std::string, o2::analysis::MlResponseMFTMuonMatch<float>> matchingMlResponses;
  std::map<std::string, std::string> matchingChi2Functions;
  std::map<std::string, double> matchingPlanesZ;
  std::map<std::string, double> matchingPlanes2Z;
  std::map<std::string, double> matchingScoreCuts;
  std::map<std::string, int> matchingExtrapMethod;

  o2::vertexing::FwdDCAFitterN<2> fgFitterTwoProngFwd;

  int mRunNumber{0}; // needed to detect if the run changed and trigger update of magnetic field

  Service<o2::ccdb::BasicCCDBManager> ccdbManager{};
  o2::ccdb::CcdbApi fCCDBApi;

  o2::aod::rctsel::RCTFlagsChecker rctChecker{"CBT_muon_glo", false, false, true};

  std::uniform_real_distribution<double> mDistribution{0.0, 1.0};
  // The default state is unused: init() seeds the engine before sampling.
  std::mt19937 mGenerator; // NOLINT(bugprone-random-generator-seed)

  // vector of all MFT-MCH(-MID) matching candidates associated to the same MCH(-MID) track,
  // to be sorted in descending order with respect to the matching score
  // the map key is the MCH(-MID) track global index
  using MatchingCandidates = std::map<int64_t, std::vector<MatchingCandidate>>;

  struct TrackTimeInfo {
    // global BC number
    int64_t bc{-1};
    // track time relative to the global BC
    double time{-1};
    // time resolution
    double timeRes{-1};
  };
  // time information for MFT tracks
  std::unordered_map<int64_t, TrackTimeInfo> mMftTimeInfos;

  struct MchTrackInfo : public TrackTimeInfo {
    int64_t index{-1};
    // vector of MFT tracks that are time-compatible with this MCH track
    std::vector<int64_t> compatMftTracks;
  };
  //  extra information for MCH(-MID) tracks
  std::unordered_map<int64_t, MchTrackInfo> mMchTrackInfos;

  struct CollisionInfo {
    int64_t index{0};
    // internal index of this collision in the derived table
    int64_t reducedEventId{0};
    uint64_t bc{0};
    // z position of the collision
    double zVertex{0};
    // number of MFT tracks associated to the collision
    int mftTracksMultiplicity{0};
    // vector of MFT track indexes
    std::vector<int64_t> mftTracks;
    // vector of MCH track indexes
    std::vector<int64_t> mchTracks;
    // mapping between original and reduced MCH track indexes
    std::map<int64_t, int64_t> reducedMchTrackIds;
    // matching candidates
    MatchingCandidates matchingCandidates;
    // vector of MFT-MCH track index pairs belonging to the same MC muon particle
    std::vector<std::pair<int64_t, int64_t>> matchablePairs;
    // vector of MCH track indexes that are expected to have an associated MFT track
    std::vector<int64_t> taggedMuons;
  };

  using CollisionInfos = std::map<int64_t, CollisionInfo>;
  std::unordered_map<int64_t, int32_t> mftTrackCovs;
  using MuonPair = std::pair<std::pair<int64_t, uint64_t>, std::pair<int64_t, uint64_t>>;
  using GlobalMuonPair = std::pair<std::pair<int64_t, std::vector<MatchingCandidate>>, std::pair<int64_t, std::vector<MatchingCandidate>>>;

  HistogramRegistry registry{"registry", {}};
  HistogramRegistry registryMatching{"registryMatching", {}};
  HistogramRegistry registryMatching0{"registryMatching_0", {}};
  HistogramRegistry registryMatching1{"registryMatching_1", {}};
  HistogramRegistry registryMatching2{"registryMatching_2", {}};
  HistogramRegistry registryMatching3{"registryMatching_3", {}};
  HistogramRegistry registryMatching4{"registryMatching_4", {}};
  HistogramRegistry registryMatching5{"registryMatching_5", {}};
  HistogramRegistry registryMatching6{"registryMatching_6", {}};
  HistogramRegistry registryMatching7{"registryMatching_7", {}};
  HistogramRegistry registryMatching8{"registryMatching_8", {}};
  HistogramRegistry registryMatching9{"registryMatching_9", {}};
  std::vector<HistogramRegistry*> registryMatchingVec{{&registryMatching0,
                                                       &registryMatching1,
                                                       &registryMatching2,
                                                       &registryMatching3,
                                                       &registryMatching4,
                                                       &registryMatching5,
                                                       &registryMatching6,
                                                       &registryMatching7,
                                                       &registryMatching8,
                                                       &registryMatching9}};
  HistogramRegistry registryDimuon{"registryDimuon", {}};

  Produces<o2::aod::QaMatchingEvents> qaMatchingEvents;
  Produces<o2::aod::QaMatchingMCHTrack> qaMatchingMCHTrack;
  Produces<o2::aod::QaMatchingCandidates> qaMatchingCandidates;

  struct EfficiencyPlotter {
    o2::framework::HistPtr ptHist;
    o2::framework::HistPtr phiHist;
    o2::framework::HistPtr etaHist;
    o2::framework::HistPtr rAbsHist;

    EfficiencyPlotter(const std::string& path,
                      const std::string& title,
                      HistogramRegistry& registry)
    {
      AxisSpec pAxis = {100, 0, 100, "p (GeV/c)"};
      AxisSpec rejAccAxis{2, 0, 2., ""};
      AxisSpec multAxis{20, 0, 5, "log_{10}(match attempts)"};
      AxisSpec pTAxis = {100, 0, 10, "p_{T} (GeV/c)"};
      AxisSpec etaAxis = {100, -4, -2, "#eta"};
      AxisSpec phiAxis = {90, -180, 180, "#phi (degrees)"};
      AxisSpec rAbsAxis{100, 0., 100., "R_{Abs}"};

      int matchTypeMax = static_cast<int>(kMatchTypeUndefined) + 1;
      AxisSpec matchTypeAxis = {matchTypeMax, 0, static_cast<double>(matchTypeMax), "match type"};

      AxisSpec resonanceTypeAxis = {8, 0, 8, ""};
      o2::framework::HistPtr histPtr;
      auto setAxisLabels = [](const std::shared_ptr<THnSparse>& hn) {
        hn->GetAxis(4)->SetBinLabel(1, "");
        hn->GetAxis(4)->SetBinLabel(2, "#omega");
        hn->GetAxis(4)->SetBinLabel(3, "#phi");
        hn->GetAxis(4)->SetBinLabel(4, "J/#psi");
        hn->GetAxis(4)->SetBinLabel(5, "#psi(2S)");
        hn->GetAxis(4)->SetBinLabel(6, "#Upsilon(1S)");
        hn->GetAxis(4)->SetBinLabel(7, "#Upsilon(2S)");
        hn->GetAxis(4)->SetBinLabel(8, "#Upsilon(3S)");

        hn->GetAxis(5)->SetBinLabel(1, "rejected");
        hn->GetAxis(5)->SetBinLabel(2, "accepted");
      };

      std::string histName;
      std::string histTitle;

      // pT dependence
      histName = path + "pt";
      histTitle = title + " vs. p_{T}";
      ptHist = registry.add(histName.c_str(), histTitle.c_str(), {HistType::kTHnSparseF, {pTAxis, pAxis, multAxis, matchTypeAxis, resonanceTypeAxis, rejAccAxis}});
      setAxisLabels(std::get<std::shared_ptr<THnSparse>>(ptHist));

      // eta dependence
      histName = path + "eta";
      histTitle = title + " vs. #eta";
      etaHist = registry.add(histName.c_str(), histTitle.c_str(), {HistType::kTHnSparseF, {etaAxis, pAxis, multAxis, matchTypeAxis, resonanceTypeAxis, rejAccAxis}});
      setAxisLabels(std::get<std::shared_ptr<THnSparse>>(etaHist));

      // phi dependence
      histName = path + "phi";
      histTitle = title + " vs. #phi";
      phiHist = registry.add(histName.c_str(), histTitle.c_str(), {HistType::kTHnSparseF, {phiAxis, pAxis, multAxis, matchTypeAxis, resonanceTypeAxis, rejAccAxis}});
      setAxisLabels(std::get<std::shared_ptr<THnSparse>>(phiHist));

      // multiplicity dependence
      histName = path + "rabs";
      histTitle = title + " vs. R_{Abs}";
      rAbsHist = registry.add(histName.c_str(), histTitle.c_str(), {HistType::kTHnSparseF, {rAbsAxis, pAxis, multAxis, matchTypeAxis, resonanceTypeAxis, rejAccAxis}});
      setAxisLabels(std::get<std::shared_ptr<THnSparse>>(rAbsHist));
    }

    template <typename T>
    void fill(const T& track, int matchType, int mftMult, bool passed)
    {
      constexpr double RadToDeg = 180. / o2::constants::math::PI;
      double phi = track.phi() * RadToDeg;
      double logMftMult = (mftMult > 0) ? std::log10f(mftMult) : -1;
      int resonanceId = QaMatching::getMotherParticleId(track);
      int rejectedAccepted = passed ? 1 : 0;
      std::get<std::shared_ptr<THnSparse>>(ptHist)->Fill(track.pt(), track.p(), logMftMult, matchType, resonanceId, rejectedAccepted);
      std::get<std::shared_ptr<THnSparse>>(etaHist)->Fill(track.eta(), track.p(), logMftMult, matchType, resonanceId, rejectedAccepted);
      std::get<std::shared_ptr<THnSparse>>(phiHist)->Fill(phi, track.p(), logMftMult, matchType, resonanceId, rejectedAccepted);
      std::get<std::shared_ptr<THnSparse>>(rAbsHist)->Fill(track.rAtAbsorberEnd(), track.p(), logMftMult, matchType, resonanceId, rejectedAccepted);
    }
  };

  struct MatchFeaturesHistos {
    o2::framework::HistPtr hDeltaP;
    o2::framework::HistPtr hDeltaPt;
    o2::framework::HistPtr hDeltaX;
    o2::framework::HistPtr hDeltaY;
    o2::framework::HistPtr hDeltaPhi;
    o2::framework::HistPtr hDeltaTanl;
    o2::framework::HistPtr hDeltaEta;
    o2::framework::HistPtr hDeltaREtaPhi;
    o2::framework::HistPtr hRabs;
    o2::framework::HistPtr hPullPt;
    o2::framework::HistPtr hPullX;
    o2::framework::HistPtr hPullY;
    o2::framework::HistPtr hPullR;
    o2::framework::HistPtr hPullPhi;
    o2::framework::HistPtr hPullTanl;
    o2::framework::HistPtr hPullTot;

    MatchFeaturesHistos(const std::string& path, HistogramRegistry* registry, int numCandidates, double scoreMax)
    {
      AxisSpec indexAxis = {numCandidates, 0, static_cast<double>(numCandidates), "ranking index"};
      int matchTypeMax = static_cast<int>(kMatchTypeUndefined) + 1;
      AxisSpec matchTypeAxis = {matchTypeMax, 0, static_cast<double>(matchTypeMax), "match type"};
      AxisSpec taggedAxis = {2, 0, 2.0, "is tagged"};
      AxisSpec scoreAxis = {static_cast<int>(scoreMax * 4 / 10), 0, scoreMax, "match penalty"};
      AxisSpec scoreGapAxis = {static_cast<int>(scoreMax * 4 / 10), 0, scoreMax, "match penalty gap"};
      AxisSpec logpAxis = {16, -1, 3, "log_{10}(p)"};
      AxisSpec resonanceTypeAxis = {8, 0, 8, "resonance"};
      AxisSpec dxAxis = {100, -20, 20, "#Deltax (cm)"};
      AxisSpec dyAxis = {100, -20, 20, "#Deltay (cm)"};
      AxisSpec dRAxis = {250, 0, 50, "#DeltaR (cm)"};
      AxisSpec dpAxis = {100, -50, 50, "#Deltap (GeV/c)"};
      AxisSpec dptAxis = {100, -5, 5, "#Deltap_{T} (GeV/c)"};
      AxisSpec dphiAxis = {100, -5, 5, "#Delta#phi (rad)"};
      AxisSpec dtanlAxis = {100, -20, 20, "#Deltatanl"};
      AxisSpec detaAxis = {100, -2, 2, "#Delta#eta"};
      AxisSpec detaPhiAxis = {100, 0, 5, "#Delta#eta#phi"};
      AxisSpec rabsAxis = {100, 0, 100, "R_{abs}"};
      AxisSpec uxAxis = {100, -10, 10, "pull(x)"};
      AxisSpec uyAxis = {100, -10, 10, "pull(y)"};
      AxisSpec uRAxis = {100, 0, 10, "pull(R)"};
      AxisSpec uptAxis = {100, -10, 10, "pull(p_{T})"};
      AxisSpec uphiAxis = {100, -10, 10, "pull(#phi)"};
      AxisSpec utanlAxis = {100, -10, 10, "pull(tanl)"};
      AxisSpec utotAxis = {100, 0, 20, "pull(tot)"};

      auto setResonanceAxisLabels = [](const std::shared_ptr<THnSparse>& hn, int bin = 7) {
        hn->GetAxis(bin)->SetBinLabel(1, "");
        hn->GetAxis(bin)->SetBinLabel(2, "#omega");
        hn->GetAxis(bin)->SetBinLabel(3, "#phi");
        hn->GetAxis(bin)->SetBinLabel(4, "J/#psi");
        hn->GetAxis(bin)->SetBinLabel(5, "#psi(2S)");
        hn->GetAxis(bin)->SetBinLabel(6, "#Upsilon(1S)");
        hn->GetAxis(bin)->SetBinLabel(7, "#Upsilon(2S)");
        hn->GetAxis(bin)->SetBinLabel(8, "#Upsilon(3S)");
      };

      hDeltaP = registry->add((path + "/deltaP").c_str(), "MFT-MCH #Deltap", {HistType::kTHnSparseF, {dpAxis, logpAxis, scoreAxis, scoreGapAxis, indexAxis, matchTypeAxis, taggedAxis, resonanceTypeAxis}});
      setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(hDeltaP));
      hDeltaPt = registry->add((path + "/deltaPt").c_str(), "MFT-MCH #Deltap_{T}", {HistType::kTHnSparseF, {dptAxis, logpAxis, scoreAxis, scoreGapAxis, indexAxis, matchTypeAxis, taggedAxis, resonanceTypeAxis}});
      setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(hDeltaPt));
      hDeltaX = registry->add((path + "/deltaX").c_str(), "MFT-MCH #Deltax", {HistType::kTHnSparseF, {dxAxis, logpAxis, scoreAxis, scoreGapAxis, indexAxis, matchTypeAxis, taggedAxis, resonanceTypeAxis}});
      setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(hDeltaX));
      hDeltaY = registry->add((path + "/deltaY").c_str(), "MFT-MCH #Deltay", {HistType::kTHnSparseF, {dyAxis, logpAxis, scoreAxis, scoreGapAxis, indexAxis, matchTypeAxis, taggedAxis, resonanceTypeAxis}});
      setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(hDeltaY));
      hDeltaPhi = registry->add((path + "/deltaPhi").c_str(), "MFT-MCH #Delta#phi", {HistType::kTHnSparseF, {dphiAxis, logpAxis, scoreAxis, scoreGapAxis, indexAxis, matchTypeAxis, taggedAxis, resonanceTypeAxis}});
      setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(hDeltaPhi));
      hDeltaTanl = registry->add((path + "/deltaTanl").c_str(), "MFT-MCH #DeltaTanl", {HistType::kTHnSparseF, {dtanlAxis, logpAxis, scoreAxis, scoreGapAxis, indexAxis, matchTypeAxis, taggedAxis, resonanceTypeAxis}});
      setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(hDeltaTanl));
      hDeltaEta = registry->add((path + "/deltaEta").c_str(), "MFT-MCH #Delta#eta", {HistType::kTHnSparseF, {detaAxis, logpAxis, scoreAxis, scoreGapAxis, indexAxis, matchTypeAxis, taggedAxis, resonanceTypeAxis}});
      setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(hDeltaEta));
      hDeltaREtaPhi = registry->add((path + "/deltaREtaPhi").c_str(), "MFT-MCH #DeltaR#eta#phi", {HistType::kTHnSparseF, {dRAxis, detaPhiAxis, logpAxis, scoreAxis, scoreGapAxis, indexAxis, matchTypeAxis, taggedAxis, resonanceTypeAxis}});
      setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(hDeltaREtaPhi), 8);
      hRabs = registry->add((path + "/Rabs").c_str(), "MFT-MCH R_{abs}", {HistType::kTHnSparseF, {rabsAxis, logpAxis, scoreAxis, scoreGapAxis, indexAxis, matchTypeAxis, taggedAxis, resonanceTypeAxis}});
      setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(hRabs));

      hPullPt = registry->add((path + "/pullPt").c_str(), "MFT-MCH Pull p_{T}", {HistType::kTHnSparseF, {uptAxis, logpAxis, scoreAxis, scoreGapAxis, indexAxis, matchTypeAxis, taggedAxis, resonanceTypeAxis}});
      setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(hPullPt));
      hPullX = registry->add((path + "/pullX").c_str(), "MFT-MCH Pull x", {HistType::kTHnSparseF, {uxAxis, logpAxis, scoreAxis, scoreGapAxis, indexAxis, matchTypeAxis, taggedAxis, resonanceTypeAxis}});
      setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(hPullX));
      hPullY = registry->add((path + "/pullY").c_str(), "MFT-MCH Pull y", {HistType::kTHnSparseF, {uyAxis, logpAxis, scoreAxis, scoreGapAxis, indexAxis, matchTypeAxis, taggedAxis, resonanceTypeAxis}});
      setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(hPullY));
      hPullR = registry->add((path + "/pullR").c_str(), "MFT-MCH Pull R", {HistType::kTHnSparseF, {uRAxis, logpAxis, scoreAxis, scoreGapAxis, indexAxis, matchTypeAxis, taggedAxis, resonanceTypeAxis}});
      setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(hPullR));
      hPullPhi = registry->add((path + "/pullPhi").c_str(), "MFT-MCH Pull #phi", {HistType::kTHnSparseF, {uphiAxis, logpAxis, scoreAxis, scoreGapAxis, indexAxis, matchTypeAxis, taggedAxis, resonanceTypeAxis}});
      setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(hPullPhi));
      hPullTanl = registry->add((path + "/pullTanl").c_str(), "MFT-MCH Pull Tanl", {HistType::kTHnSparseF, {utanlAxis, logpAxis, scoreAxis, scoreGapAxis, indexAxis, matchTypeAxis, taggedAxis, resonanceTypeAxis}});
      setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(hPullTanl));
      hPullTot = registry->add((path + "/pullTot").c_str(), "MFT-MCH Pull Tot", {HistType::kTHnSparseF, {utotAxis, logpAxis, scoreAxis, scoreGapAxis, indexAxis, matchTypeAxis, taggedAxis, resonanceTypeAxis}});
      setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(hPullTot));
    }
  };

  struct MatchRankingHistos {
    o2::framework::HistPtr hist;
    o2::framework::HistPtr histVsP;
    o2::framework::HistPtr histVsPt;
    o2::framework::HistPtr histVsMcParticleDz;
    o2::framework::HistPtr histVsMftTrackMult;
    o2::framework::HistPtr histVsMatchAttempts;
    o2::framework::HistPtr histVsMftTrackType;
    o2::framework::HistPtr histVsDeltaChi2;
    o2::framework::HistPtr histVsProdRanking;

    MatchRankingHistos(const std::string& histName, const std::string& histTitle, HistogramRegistry* registry, int mftMultMax, int numCandidates)
    {
      AxisSpec pAxis = {100, 0, 100, "p (GeV/c)"};
      AxisSpec logpAxis = {32, -1, 3, "log_{10}(p)"};
      AxisSpec ptAxis = {100, 0, 10, "p_{T} (GeV/c)"};
      AxisSpec dzAxis = {100, -1, 4, "#Deltaz (cm)"};
      AxisSpec trackMultAxis = {mftMultMax / 10, 0, static_cast<double>(mftMultMax), "MFT track mult."};
      AxisSpec matchAttemptsAxis = {mftMultMax / 10, 0, static_cast<double>(mftMultMax), "match attempts"};
      AxisSpec matchAttemptsLogAxis{20, 0, 5, "log_{10}(match attempts)"};
      AxisSpec trackTypeAxis = {2, 0, 2, "MFT track type"};
      int matchTypeMax = static_cast<int>(kMatchTypeUndefined);
      AxisSpec matchTypeAxis = {matchTypeMax, 0, static_cast<double>(matchTypeMax), "match type"};
      AxisSpec dchi2Axis = {100, 0, 100, "#Delta#chi^{2}"};
      AxisSpec dqAxis = {3, -1.5, 1.5, "MFT #DeltaQ"};
      AxisSpec indexAxis = {numCandidates + 1, 0, static_cast<double>(numCandidates + 1), "ranking index"};
      AxisSpec indexProdAxis = {numCandidates + 1, 0, static_cast<double>(numCandidates + 1), "ranking index (production)"};
      AxisSpec resonanceTypeAxis = {8, 0, 8, "resonance"};
      AxisSpec promptNonPromptAxis = {2, 0, 2, ""};

      o2::framework::HistPtr histPtr;
      auto setResonanceAxisLabels = [](const std::shared_ptr<THnSparse>& hn) {
        hn->GetAxis(4)->SetBinLabel(1, "");
        hn->GetAxis(4)->SetBinLabel(2, "#omega");
        hn->GetAxis(4)->SetBinLabel(3, "#phi");
        hn->GetAxis(4)->SetBinLabel(4, "J/#psi");
        hn->GetAxis(4)->SetBinLabel(5, "#psi(2S)");
        hn->GetAxis(4)->SetBinLabel(6, "#Upsilon(1S)");
        hn->GetAxis(4)->SetBinLabel(7, "#Upsilon(2S)");
        hn->GetAxis(4)->SetBinLabel(8, "#Upsilon(3S)");
      };

      hist = registry->add(histName.c_str(), histTitle.c_str(), {HistType::kTHnSparseF, {indexAxis, pAxis, matchAttemptsLogAxis, dzAxis, resonanceTypeAxis, promptNonPromptAxis}});
      setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(hist));
      histVsP = registry->add((histName + "VsP").c_str(), (histTitle + " vs. p").c_str(), {HistType::kTH2F, {pAxis, indexAxis}});
      histVsPt = registry->add((histName + "VsPt").c_str(), (histTitle + " vs. p_{T}").c_str(), {HistType::kTH2F, {ptAxis, indexAxis}});
      histVsMcParticleDz = registry->add((histName + "VsMcParticleDz").c_str(), (histTitle + " vs. MC particle #Deltaz").c_str(), {HistType::kTH2F, {dzAxis, indexAxis}});
      histVsMftTrackMult = registry->add((histName + "VsMftTrackMult").c_str(), (histTitle + " vs. MFT track multiplicity").c_str(), {HistType::kTH2F, {trackMultAxis, indexAxis}});
      histVsMatchAttempts = registry->add((histName + "VsMatchAttempts").c_str(), (histTitle + " vs. MFT track multiplicity").c_str(), {HistType::kTH2F, {matchAttemptsAxis, indexAxis}});
      histVsMftTrackType = registry->add((histName + "VsMftTrackType").c_str(), (histTitle + " vs. MFT track type").c_str(), {HistType::kTH2F, {trackTypeAxis, indexAxis}});
      std::get<std::shared_ptr<TH2>>(histVsMftTrackType)->GetXaxis()->SetBinLabel(1, "Kalman");
      std::get<std::shared_ptr<TH2>>(histVsMftTrackType)->GetXaxis()->SetBinLabel(2, "CA");
      histVsDeltaChi2 = registry->add((histName + "VsDeltaChi2").c_str(), (histTitle + " vs. #Delta#chi^{2}").c_str(), {HistType::kTH2F, {dchi2Axis, indexAxis}});
      histVsProdRanking = registry->add((histName + "VsProdRanking").c_str(), (histTitle + " vs. prod ranking").c_str(), {HistType::kTHnSparseF, {indexProdAxis, indexAxis, logpAxis}});
    }
  };

  struct MatchingPlotter {
    std::unique_ptr<MatchRankingHistos> fMatchRanking;
    std::unique_ptr<MatchRankingHistos> fMatchRankingGoodMCH;
    std::unique_ptr<MatchRankingHistos> fMatchRankingPaired;
    std::unique_ptr<MatchRankingHistos> fMatchRankingPairedGoodMCH;

    std::unique_ptr<MatchFeaturesHistos> fMatchFeaturesGoodMCH;

    //-
    o2::framework::HistPtr fMissedMatches;
    o2::framework::HistPtr fMissedMatchesGoodMCH;
    //-
    o2::framework::HistPtr fMatchRankingWrtProd;
    o2::framework::HistPtr fMatchRankingWrtProdVsP;
    o2::framework::HistPtr fMatchRankingWrtProdVsPt;

    //-
    o2::framework::HistPtr fDecayRankingGoodMatches;
    o2::framework::HistPtr fDecayRankingNonLeadingMatches;
    o2::framework::HistPtr fDecayRankingMissedMatches;

    //-
    o2::framework::HistPtr fScoreGapLeadingTrueMatches;
    o2::framework::HistPtr fScoreGapNonLeadingTrueMatches;

    //-
    o2::framework::HistPtr fMatchType;
    o2::framework::HistPtr fMatchTypeVsP;
    o2::framework::HistPtr fMatchTypeVsPt;

    //-
    o2::framework::HistPtr fMatchScoreVsType;
    o2::framework::HistPtr fMatchScoreVsTypeVsP;
    o2::framework::HistPtr fMatchScoreVsTypeVsPt;
    //-
    o2::framework::HistPtr fMatchChi2VsType;
    o2::framework::HistPtr fMatchChi2VsTypeVsP;
    o2::framework::HistPtr fMatchChi2VsTypeVsPt;
    //-
    o2::framework::HistPtr fMatchScoreVsProd;
    o2::framework::HistPtr fMatchChi2VsProd;
    o2::framework::HistPtr fTrueMatchScoreVsProd;
    o2::framework::HistPtr fTrueMatchChi2VsProd;
    //-
    o2::framework::HistPtr fMatchChi2Leading;

    //-
    std::unique_ptr<EfficiencyPlotter> fMatchingPurityPlotter;
    std::unique_ptr<EfficiencyPlotter> fPairingEfficiencyPlotter;
    std::unique_ptr<EfficiencyPlotter> fMatchingEfficiencyPlotter;
    std::unique_ptr<EfficiencyPlotter> fFakeMatchingEfficiencyPlotter;

    HistogramRegistry* registry{nullptr};

    MatchingPlotter(const std::string& path,
                    HistogramRegistry* reg,
                    int mftMultMax,
                    int numCandidates,
                    bool isMc)
      : registry(reg)
    {
      AxisSpec pAxis = {100, 0, 100, "p (GeV/c)"};
      AxisSpec ptAxis = {100, 0, 10, "p_{T} (GeV/c)"};
      AxisSpec dzAxis = {100, 0, 50, "#Deltaz (cm)"};
      AxisSpec indexAxis = {6, 0, 6, "ranking index"};
      AxisSpec chi2Axis = {100, 0, 100, "matching #chi^{2}/NDF"};
      AxisSpec scoreAxis = {100, 0, 1, "matching score"};

      std::string histName;
      std::string histTitle;

      fMatchFeaturesGoodMCH = std::make_unique<MatchFeaturesHistos>(path + "matchFeaturesGoodMCH", registry, numCandidates, 100);

      if (isMc) {
        fMatchRanking = std::make_unique<MatchRankingHistos>(path + "matchRanking", "True match ranking", registry, mftMultMax, numCandidates);
        fMatchRankingGoodMCH = std::make_unique<MatchRankingHistos>(path + "matchRankingGoodMCH", "True match ranking (good MCH tracks)", registry, mftMultMax, numCandidates);
        fMatchRankingPaired = std::make_unique<MatchRankingHistos>(path + "matchRankingPaired", "True match ranking (paired MCH tracks)", registry, mftMultMax, numCandidates);
        fMatchRankingPairedGoodMCH = std::make_unique<MatchRankingHistos>(path + "matchRankingPairedGoodMCH", "True match ranking (good paired MCH tracks)", registry, mftMultMax, numCandidates);

        fMatchingPurityPlotter = std::make_unique<EfficiencyPlotter>(path + "matching-purity/", "Matching purity", *reg);
        fPairingEfficiencyPlotter = std::make_unique<EfficiencyPlotter>(path + "pairing-efficiency/", "Pairing efficiency", *reg);
        fMatchingEfficiencyPlotter = std::make_unique<EfficiencyPlotter>(path + "matching-efficiency/", "Matching efficiency", *reg);
        fFakeMatchingEfficiencyPlotter = std::make_unique<EfficiencyPlotter>(path + "fake-matching-efficiency/", "Fake matching efficiency", *reg);

        //-
        AxisSpec missedMatchAxis = {5, 0, 5, ""};
        histName = path + "missedMatches";
        histTitle = "Missed matches";
        fMissedMatches = registry->add(histName.c_str(), histTitle.c_str(), {HistType::kTH1F, {missedMatchAxis}});
        std::get<std::shared_ptr<TH1>>(fMissedMatches)->GetXaxis()->SetBinLabel(1, "not paired");
        std::get<std::shared_ptr<TH1>>(fMissedMatches)->GetXaxis()->SetBinLabel(2, "fake MCH");
        std::get<std::shared_ptr<TH1>>(fMissedMatches)->GetXaxis()->SetBinLabel(3, "not stored");
        histName = path + "missedMatchesGoodMCH";
        histTitle = "Missed matches - good MCH tracks";
        fMissedMatchesGoodMCH = registry->add(histName.c_str(), histTitle.c_str(), {HistType::kTH1F, {missedMatchAxis}});
        std::get<std::shared_ptr<TH1>>(fMissedMatchesGoodMCH)->GetXaxis()->SetBinLabel(1, "not paired");
        std::get<std::shared_ptr<TH1>>(fMissedMatchesGoodMCH)->GetXaxis()->SetBinLabel(2, "fake MCH");
        std::get<std::shared_ptr<TH1>>(fMissedMatchesGoodMCH)->GetXaxis()->SetBinLabel(3, "not stored");

        AxisSpec decayRankingAxis = {5, 0, 5, "decay ranking"};
        histName = path + "decayRankingGoodMatches";
        histTitle = "Decay ranking - good matches";
        fDecayRankingGoodMatches = registry->add(histName.c_str(), histTitle.c_str(), {HistType::kTH1F, {decayRankingAxis}});
        histName = path + "decayRankingNonLeadingMatches";
        histTitle = "Decay ranking - non-leading matches";
        fDecayRankingNonLeadingMatches = registry->add(histName.c_str(), histTitle.c_str(), {HistType::kTH1F, {decayRankingAxis}});
        histName = path + "decayRankingMissedMatches";
        histTitle = "Decay ranking - missed matches";
        fDecayRankingMissedMatches = registry->add(histName.c_str(), histTitle.c_str(), {HistType::kTH1F, {decayRankingAxis}});

        AxisSpec scoreGapAxis = {100, 0, 1, "match score difference"};
        histName = path + "scoreGapLeadingTrueMatches";
        histTitle = "Score gap between leading and subleading matches - good matches";
        fScoreGapLeadingTrueMatches = registry->add(histName.c_str(), histTitle.c_str(), {HistType::kTH1F, {scoreGapAxis}});
        histName = path + "scoreGapNonLeadingTrueMatches";
        histTitle = "Score gap between leading and subleading matches - non-leading matches";
        fScoreGapNonLeadingTrueMatches = registry->add(histName.c_str(), histTitle.c_str(), {HistType::kTH1F, {scoreGapAxis}});

        //-
        int matchTypeMax = static_cast<int>(kMatchTypeUndefined) + 1;
        AxisSpec matchTypeAxis = {matchTypeMax, 0, static_cast<double>(matchTypeMax), ""};
        histName = path + "matchType";
        histTitle = "Match type";
        fMatchType = registry->add(histName.c_str(), histTitle.c_str(), {HistType::kTH1F, {matchTypeAxis}});
        setMatchTypeAxisLabels(std::get<std::shared_ptr<TH1>>(fMatchType)->GetXaxis());
        histName = path + "matchTypeVsP";
        histTitle = "Match type vs. p";
        fMatchTypeVsP = registry->add(histName.c_str(), histTitle.c_str(), {HistType::kTH2F, {pAxis, matchTypeAxis}});
        setMatchTypeAxisLabels(std::get<std::shared_ptr<TH2>>(fMatchTypeVsP)->GetYaxis());
        histName = path + "matchTypeVsPt";
        histTitle = "Match type vs. p_{T}";
        fMatchTypeVsPt = registry->add(histName.c_str(), histTitle.c_str(), {HistType::kTH2F, {ptAxis, matchTypeAxis}});
        setMatchTypeAxisLabels(std::get<std::shared_ptr<TH2>>(fMatchTypeVsPt)->GetYaxis());

        histName = path + "matchChi2VsType";
        histTitle = "Match #chi^{2} vs. match type";
        fMatchChi2VsType = registry->add(histName.c_str(), histTitle.c_str(), {HistType::kTH2F, {matchTypeAxis, chi2Axis}});
        setMatchTypeAxisLabels(std::get<std::shared_ptr<TH2>>(fMatchChi2VsType)->GetXaxis());
        histName = path + "matchChi2VsTypeVsP";
        histTitle = "Match #chi^{2} vs. match type vs. p";
        fMatchChi2VsTypeVsP = registry->add(histName.c_str(), histTitle.c_str(), {HistType::kTH3F, {pAxis, matchTypeAxis, chi2Axis}});
        setMatchTypeAxisLabels(std::get<std::shared_ptr<TH3>>(fMatchChi2VsTypeVsP)->GetYaxis());
        histName = path + "matchChi2VsTypeVsPt";
        histTitle = "Match #chi^{2} vs. match type vs. p_{T}";
        fMatchChi2VsTypeVsPt = registry->add(histName.c_str(), histTitle.c_str(), {HistType::kTH3F, {ptAxis, matchTypeAxis, chi2Axis}});
        setMatchTypeAxisLabels(std::get<std::shared_ptr<TH3>>(fMatchChi2VsTypeVsPt)->GetYaxis());
        //-
        histName = path + "matchScoreVsType";
        histTitle = "Match score vs. match type";
        fMatchScoreVsType = registry->add(histName.c_str(), histTitle.c_str(), {HistType::kTH2F, {matchTypeAxis, scoreAxis}});
        setMatchTypeAxisLabels(std::get<std::shared_ptr<TH2>>(fMatchScoreVsType)->GetXaxis());
        histName = path + "matchScoreVsTypeVsP";
        histTitle = "Match score vs. match type vs. p";
        fMatchScoreVsTypeVsP = registry->add(histName.c_str(), histTitle.c_str(), {HistType::kTH3F, {pAxis, matchTypeAxis, scoreAxis}});
        setMatchTypeAxisLabels(std::get<std::shared_ptr<TH3>>(fMatchScoreVsTypeVsP)->GetYaxis());
        histName = path + "matchScoreVsTypeVsPt";
        histTitle = "Match score vs. match type vs. p_{T}";
        fMatchScoreVsTypeVsPt = registry->add(histName.c_str(), histTitle.c_str(), {HistType::kTH3F, {ptAxis, matchTypeAxis, scoreAxis}});
        setMatchTypeAxisLabels(std::get<std::shared_ptr<TH3>>(fMatchScoreVsTypeVsPt)->GetYaxis());
      }

      AxisSpec prodScoreAxis = {100, 0, 1, "matching score (prod)"};
      histName = path + "matchScoreVsProd";
      histTitle = "Match score vs. production";
      fMatchScoreVsProd = registry->add(histName.c_str(), histTitle.c_str(), {HistType::kTH2F, {prodScoreAxis, scoreAxis}});
      if (isMc) {
        histName = path + "trueMatchScoreVsProd";
        histTitle = "Match score vs. production - true match";
        fTrueMatchScoreVsProd = registry->add(histName.c_str(), histTitle.c_str(), {HistType::kTH2F, {prodScoreAxis, scoreAxis}});
      }

      histName = path + "matchChi2Leading";
      histTitle = "Match #chi^{2} (leading)";
      fMatchChi2Leading = registry->add(histName.c_str(), histTitle.c_str(), {HistType::kTH1F, {{500, 0, 500, "matching #chi^{2}"}}});

      AxisSpec prodChi2Axis = {100, 0, 100, "matching #chi^{2}/NDF (prod)"};
      histName = path + "matchChi2VsProd";
      histTitle = "Match #chi^{2} vs. production";
      fMatchChi2VsProd = registry->add(histName.c_str(), histTitle.c_str(), {HistType::kTH2F, {prodChi2Axis, chi2Axis}});
      if (isMc) {
        histName = path + "trueMatchChi2VsProd";
        histTitle = "Match #chi^{2} vs. production - true match";
        fTrueMatchChi2VsProd = registry->add(histName.c_str(), histTitle.c_str(), {HistType::kTH2F, {{100, 0, 10, "matching #chi^{2} (prod)"}, {100, 0, 10, "matching #chi^{2}"}}});
      }
    }
  };
  std::unique_ptr<MatchingPlotter> fChi2MatchingPlotter;
  std::map<std::string, std::unique_ptr<MatchingPlotter>> fMatchingPlotters;
  std::unique_ptr<MatchingPlotter> fTaggedMuonsMatchingPlotter;

  CollisionInfos fCollisionInfos;

  template <typename BC>
  void initCcdb(BC const& bc)
  {
    if (mRunNumber == bc.runNumber()) {
      return;
    }

    mRunNumber = bc.runNumber();
    std::map<std::string, std::string> metadata;
    auto soreor = o2::ccdb::BasicCCDBManager::getRunDuration(fCCDBApi, mRunNumber);
    auto ts = soreor.first;
    auto grpmag = fCCDBApi.retrieveFromTFileAny<o2::parameters::GRPMagField>(grpMagPath, metadata, ts);
    o2::base::Propagator::initFieldFromGRP(grpmag);
    LOGF(info, "Set field for muons");
    VarManager::SetupMuonMagField();
    if (!o2::base::GeometryManager::isGeometryLoaded()) {
      ccdbManager->get<TGeoManager>(geoPath);
    }
    o2::mch::TrackExtrap::setField();
    auto* fieldB = dynamic_cast<o2::field::MagneticField*>(TGeoGlobalMagField::Instance()->GetField());
    if (fieldB) {
      const std::array<double, 3> centerMft{0, 0, -61.4}; // Field at center of MFT
      mBzAtMftCenter = fieldB->getBz(centerMft.data());
    }

    fgFitterTwoProngFwd.setBz(grpmag->getNominalL3Field());
  }

  void createMatchingHistos()
  {
    AxisSpec chi2Axis = {1000, 0, 1000, "chi^{2}"};
    AxisSpec chi2AxisSmall = {200, 0, 100, "chi^{2}"};
    AxisSpec pAxis = {50, 0, 100, "p (GeV/c)"};
    AxisSpec pTAxis = {50, 0, 10, "p_{T} (GeV/c)"};
    AxisSpec etaAxis = {100, -4, -2, "#eta"};
    AxisSpec vzAxis = {20, -10, 10, "vertex_{z} (cm)"};
    AxisSpec rAxis = {60, 0, 15, "R_{track} (cm)"};
    AxisSpec mftNClusAxis = {6, 5, 11, "# of MFT clusters"};

    std::string histPath = cfgIsMc.value ? "matching/MC/" : "matching/";

    AxisSpec trackPositionXAtMftAxis = {100, -15, 15, "MFT x (cm)"};
    AxisSpec trackPositionYAtMftAxis = {100, -15, 15, "MFT y (cm)"};
    registry.add((histPath + "taggedMCHTracksAtMFT").c_str(), "Tagged MCH tracks position at MFT end", {HistType::kTH2F, {trackPositionXAtMftAxis, trackPositionYAtMftAxis}});
    if (cfgIsMc.value) {
      registry.add((histPath + "pairedMCHTracksAtMFT").c_str(), "Paired MCH tracks position at MFT end", {HistType::kTH2F, {trackPositionXAtMftAxis, trackPositionYAtMftAxis}});
      registry.add((histPath + "pairedMFTTracksAtMFT").c_str(), "Paired MFT tracks position at MFT end", {HistType::kTH2F, {trackPositionXAtMftAxis, trackPositionYAtMftAxis}});
      registry.add((histPath + "taggedMCHTracksAtMFTTrue").c_str(), "Tagged MCH tracks position at MFT end - true", {HistType::kTH2F, {trackPositionXAtMftAxis, trackPositionYAtMftAxis}});
      registry.add((histPath + "taggedMCHTracksAtMFTFake").c_str(), "Tagged MCH tracks position at MFT end - fake", {HistType::kTH2F, {trackPositionXAtMftAxis, trackPositionYAtMftAxis}});
    }

    registry.add((histPath + "muonTracksVsMchKine").c_str(), "Muon tracks vs. MCH kine", {HistType::kTHnSparseF, {etaAxis, pTAxis, vzAxis}});
    registry.add((histPath + "muonTracksVsMchKineAtVertex").c_str(), "Muon tracks vs. MCH kine at vertex", {HistType::kTHnSparseF, {etaAxis, pTAxis, vzAxis}});

    registry.add((histPath + "muonTracksRadiusAtMftFront").c_str(), "Muon tracks radius at MFT front", {HistType::kTHnSparseF, {rAxis, vzAxis, pAxis}});
    registry.add((histPath + "muonTracksRadiusAtMftBack").c_str(), "Muon tracks radius at MFT back", {HistType::kTHnSparseF, {rAxis, vzAxis, pAxis}});

    if (cfgIsMc.value) {
      registry.add((histPath + "muonTracksPairedVsMchKine").c_str(), "Paired muon tracks vs. MCH kine", {HistType::kTHnSparseF, {etaAxis, pTAxis, vzAxis, mftNClusAxis}});
      registry.add((histPath + "muonTracksPairedVsMchKineAtVertex").c_str(), "Paired muon tracks vs. MCH kine at vertex", {HistType::kTHnSparseF, {etaAxis, pTAxis, vzAxis, mftNClusAxis}});

      registry.add((histPath + "muonTracksRadiusPairedAtMftFront").c_str(), "Paired muon tracks radius at MFT front", {HistType::kTHnSparseF, {rAxis, vzAxis, pAxis}});
      registry.add((histPath + "muonTracksRadiusPairedAtMftBack").c_str(), "Paired muon tracks radius at MFT back", {HistType::kTHnSparseF, {rAxis, vzAxis, pAxis}});
    }

    fChi2MatchingPlotter = std::make_unique<MatchingPlotter>(histPath + "Prod/", &registryMatching, cfgMftTrackMultiplicityMax, cfgNCandidatesMax, cfgIsMc.value);
    int registryIndex = 0;
    for (const auto& [label, func] : matchingChi2Functions) {
      fMatchingPlotters[label] = std::make_unique<MatchingPlotter>(histPath + label + "/", registryMatchingVec[registryIndex], cfgMftTrackMultiplicityMax, cfgNCandidatesMax, cfgIsMc.value);
      registryIndex += 1;
    }
    for (const auto& [label, response] : matchingMlResponses) {
      fMatchingPlotters[label] = std::make_unique<MatchingPlotter>(histPath + label + "/", (registryMatchingVec[registryIndex]), cfgMftTrackMultiplicityMax, cfgNCandidatesMax, cfgIsMc.value);
      registryIndex += 1;
    }

    fTaggedMuonsMatchingPlotter = std::make_unique<MatchingPlotter>(histPath + "Tagged/", &registryMatching, cfgMftTrackMultiplicityMax, cfgNCandidatesMax, cfgIsMc.value);
  }

  void createDimuonHistos()
  {
    if (!configAnalysis.cfgEnableDiMuonPlots) {
      return;
    }

    AxisSpec invMassAxis = {1500, 0, 15, "M_{#mu^{+}#mu^{-}} (GeV/c^{2})"};
    AxisSpec invMassCorrelationAxis = {400, 0, 8, "M_{#mu^{+}#mu^{-}} (GeV/c^{2})"};
    AxisSpec invMassAxisFull = {5000, 0, 100, "M_{#mu^{+}#mu^{-}} (GeV/c^{2})"};
    AxisSpec tauzAxis = {2000, -10., 10., "#tau_{z}^{#mu#mu} (cm)"};
    AxisSpec pAxis = {50, 0, 100, "p (GeV/c)"};
    AxisSpec angleAxis = {100, 0, 0.5, "#mu^{+}#mu^{-} angle (rad)"};
    AxisSpec angleDiffAxis = {100, -0.05, 0.05, "#mu^{+}#mu^{-} angle difference (rad)"};
    AxisSpec resonanceTypeAxis = {8, 0, 8, "resonance"};
    AxisSpec promptNonPromptAxis = {3, -1, 2, ""};
    AxisSpec nonPromptMotherAxis = {5, 0, 5, ""};

    int matchTypeCombMax = (static_cast<int>(kMatchTypeTrueNonLeading) - 1) * 10 + static_cast<int>(kMatchTypeTrueNonLeading) - 1;
    AxisSpec matchTypeAxis = {matchTypeCombMax + 2, 0, static_cast<double>(matchTypeCombMax + 2), "match type"};

    AxisSpec correctMatchAxis = {4, 0, 4, "correct match"};
    AxisSpec correctAssociationAxis = {4, 0, 4, "correct association"};

    o2::framework::HistPtr histPtr;
    auto setResonanceAxisLabels = [](const std::shared_ptr<THnSparse>& hn) {
      hn->GetAxis(2)->SetBinLabel(1, "");
      hn->GetAxis(2)->SetBinLabel(2, "#omega");
      hn->GetAxis(2)->SetBinLabel(3, "#phi");
      hn->GetAxis(2)->SetBinLabel(4, "J/#psi");
      hn->GetAxis(2)->SetBinLabel(5, "#psi(2S)");
      hn->GetAxis(2)->SetBinLabel(6, "#Upsilon(1S)");
      hn->GetAxis(2)->SetBinLabel(7, "#Upsilon(2S)");
      hn->GetAxis(2)->SetBinLabel(8, "#Upsilon(3S)");
    };
    auto setPromptAxisLabels = [](const std::shared_ptr<THnSparse>& hn) {
      hn->GetAxis(3)->SetBinLabel(1, "undef");
      hn->GetAxis(3)->SetBinLabel(2, "prompt");
      hn->GetAxis(3)->SetBinLabel(3, "non-prompt");
    };
    auto setMotherAxisLabels = [](const std::shared_ptr<THnSparse>& hn) {
      hn->GetAxis(4)->SetBinLabel(1, "undef");
      hn->GetAxis(4)->SetBinLabel(2, "c mesons");
      hn->GetAxis(4)->SetBinLabel(3, "b mesons");
      hn->GetAxis(4)->SetBinLabel(4, "ccbar mesons");
      hn->GetAxis(4)->SetBinLabel(5, "bbbar mesons");
    };

    // MCH-MID tracks with MCH acceptance cuts
    histPtr = registryDimuon.add("dimuon/invariantMass_MuonKine_MuonCuts", "#mu^{+}#mu^{-} invariant mass (muon cuts)", {HistType::kTHnSparseF, {invMassAxis, matchTypeAxis, resonanceTypeAxis}});
    setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(histPtr));
    // MCH-MID tracks with MFT acceptance cuts
    histPtr = registryDimuon.add("dimuon/invariantMass_MuonKine_GlobalMuonCuts", "#mu^{+}#mu^{-} invariant mass (global muon cuts)", {HistType::kTHnSparseF, {invMassAxis, matchTypeAxis, resonanceTypeAxis}});
    setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(histPtr));
    // MCH-MID tracks with MFT acceptance cuts, good matches
    histPtr = registryDimuon.add("dimuon/invariantMass_MuonKine_GlobalMuonCuts_GoodMatches", "#mu^{+}#mu^{-} invariant mass (global muon cuts, good matches)", {HistType::kTHnSparseF, {invMassAxis, matchTypeAxis, resonanceTypeAxis}});
    setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(histPtr));

    // scaled kinematics (Hiroshima method)
    // MFT-MCH-MID tracks with MFT acceptance cuts
    histPtr = registryDimuon.add("dimuon/invariantMass_ScaledMftKine_GlobalMuonCuts", "#mu^{+}#mu^{-} invariant mass (global muon cuts, rescaled MFT)", {HistType::kTHnSparseF, {invMassAxis, matchTypeAxis, resonanceTypeAxis}});
    setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(histPtr));
    // MFT-MCH-MID tracks with MFT acceptance cuts, good matches
    histPtr = registryDimuon.add("dimuon/invariantMass_ScaledMftKine_GlobalMuonCuts_GoodMatches", "#mu^{+}#mu^{-} invariant mass (global muon cuts, rescaled MFT, good matches)", {HistType::kTHnSparseF, {invMassAxis, matchTypeAxis, resonanceTypeAxis}});
    setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(histPtr));

    // global kinematics as stored in candidates
    // MFT-MCH-MID tracks with MFT acceptance cuts
    histPtr = registryDimuon.add("dimuon/invariantMass_GlobalKine_GlobalMuonCuts", "#mu^{+}#mu^{-} invariant mass (global muon cuts, global kine)", {HistType::kTHnSparseF, {invMassAxis, matchTypeAxis, resonanceTypeAxis}});
    setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(histPtr));
    // MFT-MCH-MID tracks with MFT acceptance cuts, good matches
    histPtr = registryDimuon.add("dimuon/invariantMass_GlobalKine_GlobalMuonCuts_GoodMatches", "#mu^{+}#mu^{-} invariant mass (global muon cuts, global kine, good matches)", {HistType::kTHnSparseF, {invMassAxis, matchTypeAxis, resonanceTypeAxis}});
    setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(histPtr));

    // difference in mu+mu- opening angle between MCH and global muon tracks
    registryDimuon.add("dimuon/angle_GlobalMuonCuts", "#mu^{+}#mu^{-} opening angle difference (global muon cuts)", {HistType::kTHnSparseF, {angleDiffAxis, angleAxis, pAxis}});

    // decay length histograms
    if (configAnalysis.cfgEnableDecayLengthPlots) {
      histPtr = registryDimuon.add("dimuon/tauz_ScaledMftKine_GlobalMuonCuts", "#mu^{+}#mu^{-} pseudo-proper decay length (global muon cuts, rescaled MFT)", {HistType::kTHnSparseF, {tauzAxis, matchTypeAxis, resonanceTypeAxis, promptNonPromptAxis, nonPromptMotherAxis, correctMatchAxis, correctAssociationAxis}});
      setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(histPtr));
      setPromptAxisLabels(std::get<std::shared_ptr<THnSparse>>(histPtr));
      setMotherAxisLabels(std::get<std::shared_ptr<THnSparse>>(histPtr));
      histPtr = registryDimuon.add("dimuon/tauz_ScaledMftKine_GlobalMuonCuts_GoodMatches", "#mu^{+}#mu^{-} pseudo-proper decay length (global muon cuts, rescaled MFT, good matches)", {HistType::kTHnSparseF, {tauzAxis, matchTypeAxis, resonanceTypeAxis, promptNonPromptAxis, nonPromptMotherAxis, correctMatchAxis, correctAssociationAxis}});
      setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(histPtr));
      setPromptAxisLabels(std::get<std::shared_ptr<THnSparse>>(histPtr));
      setMotherAxisLabels(std::get<std::shared_ptr<THnSparse>>(histPtr));

      histPtr = registryDimuon.add("dimuon/tauz_GlobalKine_GlobalMuonCuts", "#mu^{+}#mu^{-} pseudo-proper decay length (global muon cuts, global kine)", {HistType::kTHnSparseF, {tauzAxis, matchTypeAxis, resonanceTypeAxis, promptNonPromptAxis, nonPromptMotherAxis, correctMatchAxis, correctAssociationAxis}});
      setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(histPtr));
      setPromptAxisLabels(std::get<std::shared_ptr<THnSparse>>(histPtr));
      setMotherAxisLabels(std::get<std::shared_ptr<THnSparse>>(histPtr));
      histPtr = registryDimuon.add("dimuon/tauz_GlobalKine_GlobalMuonCuts_GoodMatches", "#mu^{+}#mu^{-} pseudo-proper decay length (global muon cuts, global kine, good matches)", {HistType::kTHnSparseF, {tauzAxis, matchTypeAxis, resonanceTypeAxis, promptNonPromptAxis, nonPromptMotherAxis, correctMatchAxis, correctAssociationAxis}});
      setResonanceAxisLabels(std::get<std::shared_ptr<THnSparse>>(histPtr));
      setPromptAxisLabels(std::get<std::shared_ptr<THnSparse>>(histPtr));
      setMotherAxisLabels(std::get<std::shared_ptr<THnSparse>>(histPtr));
    }
  }

  void initMatchingFunctions()
  {
    using SMatrix55Std = ROOT::Math::SMatrix<double, 5>;
    using SMatrix55Sym = ROOT::Math::SMatrix<double, 5, 5, ROOT::Math::MatRepSym<double, 5>>;

    using SVector2 = ROOT::Math::SVector<double, 2>;
    using SVector4 = ROOT::Math::SVector<double, 4>;
    using SVector5 = ROOT::Math::SVector<double, 5>;

    using SMatrix44 = ROOT::Math::SMatrix<double, 4>;
    using SMatrix45 = ROOT::Math::SMatrix<double, 4, 5>;
    using SMatrix22 = ROOT::Math::SMatrix<double, 2>;
    using SMatrix25 = ROOT::Math::SMatrix<double, 2, 5>;

    // Define built-in matching functions
    //________________________________________________________________________________
    mMatchingFunctionMap["matchALL"] = [](const o2::dataformats::GlobalFwdTrack& mchTrack, const o2::track::TrackParCovFwd& mftTrack) -> std::tuple<double, int> {
      // Match two tracks evaluating all parameters: X,Y, phi, tanl & q/pt

      SMatrix55Sym hK, vK;
      SVector5 mK(mftTrack.getX(), mftTrack.getY(), mftTrack.getPhi(),
                  mftTrack.getTanl(), mftTrack.getInvQPt()),
        rKKminus1;
      const SVector5& globalMuonTrackParameters = mchTrack.getParameters();
      const SMatrix55Sym& globalMuonTrackCovariances = mchTrack.getCovariances();
      vK(0, 0) = mftTrack.getCovariances()(0, 0);
      vK(1, 1) = mftTrack.getCovariances()(1, 1);
      vK(2, 2) = mftTrack.getCovariances()(2, 2);
      vK(3, 3) = mftTrack.getCovariances()(3, 3);
      vK(4, 4) = mftTrack.getCovariances()(4, 4);
      hK(0, 0) = 1.0;
      hK(1, 1) = 1.0;
      hK(2, 2) = 1.0;
      hK(3, 3) = 1.0;
      hK(4, 4) = 1.0;

      // Covariance of residuals
      SMatrix55Std invResCov = (vK + ROOT::Math::Similarity(hK, globalMuonTrackCovariances));
      invResCov.Invert();

      // Update Parameters
      rKKminus1 = mK - hK * globalMuonTrackParameters; // Residuals of prediction

      // Restrict the phi residual to the [-pi, pi] range
      o2::math_utils::bringToPMPiGend(rKKminus1[2]);

      auto matchChi2Track = ROOT::Math::Similarity(rKKminus1, invResCov);

      // return chi2 and NDF
      return {matchChi2Track, 5};
    };

    //________________________________________________________________________________
    mMatchingFunctionMap["matchXYPhiTanl"] = [](const o2::dataformats::GlobalFwdTrack& mchTrack, const o2::track::TrackParCovFwd& mftTrack) -> std::tuple<double, int> {
      // Match two tracks evaluating positions & angles

      SMatrix45 hK;
      SMatrix44 vK;
      SVector4 mK(mftTrack.getX(), mftTrack.getY(), mftTrack.getPhi(),
                  mftTrack.getTanl()),
        rKKminus1;
      const SVector5& globalMuonTrackParameters = mchTrack.getParameters();
      const SMatrix55Sym& globalMuonTrackCovariances = mchTrack.getCovariances();
      vK(0, 0) = mftTrack.getCovariances()(0, 0);
      vK(1, 1) = mftTrack.getCovariances()(1, 1);
      vK(2, 2) = mftTrack.getCovariances()(2, 2);
      vK(3, 3) = mftTrack.getCovariances()(3, 3);
      hK(0, 0) = 1.0;
      hK(1, 1) = 1.0;
      hK(2, 2) = 1.0;
      hK(3, 3) = 1.0;

      // Covariance of residuals
      SMatrix44 invResCov = (vK + ROOT::Math::Similarity(hK, globalMuonTrackCovariances));
      invResCov.Invert();

      // Residuals of prediction
      rKKminus1 = mK - hK * globalMuonTrackParameters;

      // Restrict the phi residual to the [-pi, pi] range
      o2::math_utils::bringToPMPiGend(rKKminus1[2]);

      auto matchChi2Track = ROOT::Math::Similarity(rKKminus1, invResCov);

      // return chi2 and NDF
      return {matchChi2Track, 4};
    };

    //________________________________________________________________________________
    mMatchingFunctionMap["matchXY"] = [](const o2::dataformats::GlobalFwdTrack& mchTrack, const o2::track::TrackParCovFwd& mftTrack) -> std::tuple<double, int> {
      // Calculate Matching Chi2 - X and Y positions

      SMatrix25 hK;
      SMatrix22 vK;
      SVector2 mK(mftTrack.getX(), mftTrack.getY()), rKKminus1;
      const SVector5& globalMuonTrackParameters = mchTrack.getParameters();
      const SMatrix55Sym& globalMuonTrackCovariances = mchTrack.getCovariances();
      vK(0, 0) = mftTrack.getCovariances()(0, 0);
      vK(1, 1) = mftTrack.getCovariances()(1, 1);
      hK(0, 0) = 1.0;
      hK(1, 1) = 1.0;

      // Covariance of residuals
      SMatrix22 invResCov = (vK + ROOT::Math::Similarity(hK, globalMuonTrackCovariances));
      invResCov.Invert();

      // Residuals of prediction
      rKKminus1 = mK - hK * globalMuonTrackParameters;
      auto matchChi2Track = ROOT::Math::Similarity(rKKminus1, invResCov);

      // return reduced chi2
      return {matchChi2Track, 2};
    };
  }

  void init(o2::framework::InitContext&)
  {
    if (cfgUPCMode < -1 || cfgUPCMode > 1) {
      LOGF(warning, "Invalid cfgUPCMode=%d. Treating it as -1 and selecting all UPC modes.", static_cast<int>(cfgUPCMode));
    }

    if (cfgUPCMchSelection < UpcMchInclusive || cfgUPCMchSelection > UpcMchOppositeSignPair) {
      LOGF(fatal, "Invalid cfgUPCMchSelection=%d: use 0 (inclusive), 1 (exactly one MCH), or 2 (exactly two opposite-sign MCH).", static_cast<int>(cfgUPCMchSelection));
    }

    // Load geometry
    ccdbManager->setURL(ccdbUrl);
    ccdbManager->setCaching(true);
    ccdbManager->setLocalObjectValidityChecking();
    fCCDBApi.init(ccdbUrl);
    mRunNumber = 0;

    if (!o2::base::GeometryManager::isGeometryLoaded()) {
      LOGF(info, "Load geometry from CCDB");
      ccdbManager->get<TGeoManager>(geoPath);
    }

    // two-prong track fitter setup
    fgFitterTwoProngFwd.setPropagateToPCA(configFitterTwoProngFwd.cfgFitterTwoProngFwdPropagateToPCA.value);
    fgFitterTwoProngFwd.setMaxR(configFitterTwoProngFwd.cfgFitterTwoProngFwdMaxR.value);
    fgFitterTwoProngFwd.setMinParamChange(configFitterTwoProngFwd.cfgFitterTwoProngFwdMinParamChange.value);
    fgFitterTwoProngFwd.setMinRelChi2Change(configFitterTwoProngFwd.cfgFitterTwoProngFwdMinRelChi2Change.value);
    fgFitterTwoProngFwd.setUseAbsDCA(configFitterTwoProngFwd.cfgFitterTwoProngFwdUseAbsDCA.value);

    std::vector<std::string> matchMethodLabels{"Prod"};

    // Matching functions
    initMatchingFunctions();
    for (size_t funcId = 0; funcId < Chi2FunctionsNum; funcId++) {
      auto label = configChi2MatchingOptions.functionLabels[funcId]->value;
      auto funcName = configChi2MatchingOptions.functionNames[funcId]->value;
      auto scoreMin = configChi2MatchingOptions.matchingScoreCuts[funcId]->value;
      auto matchingPlaneZ = configChi2MatchingOptions.matchingPlaneZs[funcId]->value;
      auto extrapMethod = configChi2MatchingOptions.matchingExtrapMethods[funcId]->value;

      if (label == "" || funcName == "")
        continue;

      matchingChi2Functions[label] = funcName;

      matchingScoreCuts[label] = scoreMin;
      matchingPlanesZ[label] = matchingPlaneZ;
      matchingExtrapMethod[label] = extrapMethod;

      matchMethodLabels.push_back(label);
    }

    // Matching ML models
    // TODO : for now we use hard coded values since the current models use 1 pT bin
    binsPtMl = {-1e-6, 1000.0};
    cutValues = {0.0};
    cutDirMl = {cuts_ml::CutNot};
    o2::framework::LabeledArray<double> mycutsMl(cutValues.data(), 1, 1, std::vector<std::string>{"pT bin 0"}, std::vector<std::string>{"score"});

    for (size_t modelId = 0; modelId < MlModelsNum; modelId++) {
      auto label = configMlOptions.modelLabels[modelId]->value;
      auto modelPath = configMlOptions.modelPathCcds[modelId]->value;
      auto inputFeatures = configMlOptions.inputFeatures[modelId]->value;
      auto modelName = configMlOptions.modelNames[modelId]->value;
      auto scoreMin = configMlOptions.matchingScoreCuts[modelId]->value;
      auto matchingPlaneZ = configMlOptions.matchingPlaneZs[modelId]->value;
      auto matchingPlane2Z = configMlOptions.matchingPlanes2Z[modelId]->value;
      auto extrapMethod = configMlOptions.matchingExtrapMethods[modelId]->value;

      if (label == "" || modelPath == "" || inputFeatures.empty() || modelName == "")
        continue;

      matchingMlResponses[label].configure(binsPtMl, mycutsMl, cutDirMl, 1);
      matchingMlResponses[label].setModelPathsCCDB(std::vector<std::string>{modelName}, fCCDBApi, std::vector<std::string>{modelPath}, configCcdb.cfgCcdbNoLaterThan.value);
      matchingMlResponses[label].cacheInputFeaturesIndices(inputFeatures);
      matchingMlResponses[label].init();

      matchingScoreCuts[label] = scoreMin;
      matchingPlanesZ[label] = matchingPlaneZ;
      matchingPlanes2Z[label] = matchingPlane2Z;
      matchingExtrapMethod[label] = extrapMethod;

      matchMethodLabels.push_back(label);
    }

    int nTrackTypes = static_cast<int>(o2::aod::fwdtrack::ForwardTrackTypeEnum::MCHStandaloneTrack) + 1;
    AxisSpec trackTypeAxis = {nTrackTypes, 0.0, static_cast<double>(nTrackTypes), "track type"};
    registry.add("nTracksPerType", "Number of tracks per type", {HistType::kTH1F, {trackTypeAxis}});

    AxisSpec tracksMultiplicityAxis = {cfgMftTrackMultiplicityMax, 0, static_cast<double>(cfgMftTrackMultiplicityMax), "tracks multiplicity"};
    registry.add("tracksMultiplicityMFT", "MFT tracks multiplicity", {HistType::kTH1F, {tracksMultiplicityAxis}});
    registry.add("tracksMultiplicityMCH", "MCH tracks multiplicity", {HistType::kTH1F, {tracksMultiplicityAxis}});

    // Histogram for storing the index and label of the matching methods in the horizontal axis.
    // This is needed in order to associate the proper label to the match method index in the derived tables.
    AxisSpec matchMethodAxis = {static_cast<int>(matchMethodLabels.size()), 0.0, static_cast<double>(matchMethodLabels.size()), ""};
    auto matchMethodsHist = registry.add("matchMethods", "Match methods", {HistType::kTH1F, {matchMethodAxis}});
    for (size_t iLabel = 0; iLabel < matchMethodLabels.size(); iLabel++) {
      std::get<std::shared_ptr<TH1>>(matchMethodsHist)->GetXaxis()->SetBinLabel(iLabel + 1, matchMethodLabels[iLabel].c_str());
    }

    if (configAnalysis.cfgSamplingFraction < 1.0) {
      std::random_device rd;
      mGenerator = std::mt19937(rd());
    }
    auto hAcceptedEvents = std::get<std::shared_ptr<TH1>>(registry.add("acceptedEvents", "Accepted events", {HistType::kTH1F, {{2, 0, 2.f, ""}}}));
    hAcceptedEvents->GetXaxis()->SetBinLabel(1, "total");
    hAcceptedEvents->GetXaxis()->SetBinLabel(2, "accepted");

    createMatchingHistos();
    createDimuonHistos();
  }

  template <class T, class C>
  bool pDcaCut(const T& mchTrack, const C& collision, double nSigmaPDCA)
  {
    static const double sigmaPDCA23 = 80.;
    static const double sigmaPDCA310 = 54.;
    static const double relPRes = 0.0004;
    static const double slopeRes = 0.0005;

    constexpr double AbsorberEndZ = 505.;
    constexpr double RadToDeg = 180. / o2::constants::math::PI;
    double thetaAbs = std::atan(mchTrack.rAtAbsorberEnd() / AbsorberEndZ) * RadToDeg;

    // propagate muon track to vertex
    auto mchTrackAtVertex = VarManager::PropagateMuon(mchTrack, collision, VarManager::kToVertex);

    // double pUncorr = mchTrack.p();
    double p = mchTrackAtVertex.getP();

    double pDCA = mchTrack.pDca();
    double sigmaPDCA = (thetaAbs < ThetaAbsBoundaryDeg) ? sigmaPDCA23 : sigmaPDCA310;
    double nrp = nSigmaPDCA * relPRes * p;
    double pResEffect = sigmaPDCA / (1. - nrp / (1. + nrp));
    double slopeResEffect = SlopeResolutionZ * slopeRes * p;
    double sigmaPDCAWithRes = std::sqrt(pResEffect * pResEffect + slopeResEffect * slopeResEffect);
    if (pDCA > nSigmaPDCA * sigmaPDCAWithRes) {
      return false;
    }

    return true;
  }

  template <class T, class C>
  bool isGoodMuon(const T& mchTrack, const C& collision,
                  double chi2Cut,
                  double pCut,
                  double pTCut,
                  std::array<double, 2> etaCut,
                  std::array<double, 2> rAbsCut,
                  double nSigmaPdcaCut)
  {
    // chi2 cut
    if (mchTrack.chi2() > chi2Cut)
      return false;

    // momentum cut
    if (mchTrack.p() < pCut) {
      return false; // skip low-momentum tracks
    }

    // transverse momentum cut
    if (mchTrack.pt() < pTCut) {
      return false; // skip low-momentum tracks
    }

    // Eta cut
    double eta = mchTrack.eta();
    if ((eta < etaCut[0] || eta > etaCut[1])) {
      return false;
    }

    // RAbs cut
    double rAbs = mchTrack.rAtAbsorberEnd();
    if ((rAbs < rAbsCut[0] || rAbs > rAbsCut[1])) {
      return false;
    }

    // pDCA cut
    if (!pDcaCut(mchTrack, collision, nSigmaPdcaCut)) {
      return false;
    }

    return true;
  }

  template <class T, class C>
  bool isGoodMuon(const T& muonTrack, const C& collision)
  {
    return isGoodMuon(muonTrack, collision, cfgTrackChi2MchUp, cfgPMchLow, cfgPtMchLow, {cfgEtaMchLow, cfgEtaMchUp}, {cfgRabsLow, cfgRabsUp}, cfgPdcaUp);
  }

  template <class T, class C>
  bool isGoodGlobalMuon(const T& muonTrack, const C& collision)
  {
    return isGoodMuon(muonTrack, collision, cfgTrackChi2MchUp, cfgPMchLow, cfgPtMchLow, {cfgEtaMftLow, cfgEtaMftUp}, {cfgRabsLow, cfgRabsUp}, cfgPdcaUp);
  }

  template <class T>
  bool isGoodMft(const T& mftTrack,
                 double chi2Cut,
                 int nClustersCut)
  {
    //  chi2 cut
    if (mftTrack.chi2() > chi2Cut)
      return false;

    // number of clusters cut
    if (mftTrack.nClusters() < nClustersCut)
      return false;

    return true;
  }

  template <class T>
  bool isGoodMft(const T& mftTrack)
  {
    return isGoodMft(mftTrack, cfgTrackChi2MftUp, cfgTrackNClustMftLow);
  }

  bool isGoodGlobalMatching(const MatchingCandidate& candidate,
                            double matchingScoreCut)
  {
    if (static_cast<int>(candidate.trackType) > GlobalTrackTypeMax)
      return false;

    // MFT-MCH matching score cut
    if (candidate.matchScore < matchingScoreCut)
      return false;

    return true;
  }

  bool isGoodGlobalMatching(const MatchingCandidate& candidate)
  {
    return isGoodGlobalMatching(candidate, cfgMatchingChi2ScoreMftMchLow);
  }

  bool isTrueGlobalMatching(const MatchingCandidate& candidate, const std::vector<std::pair<int64_t, int64_t>>& matchablePairs)
  {
    if (candidate.trackType > GlobalTrackTypeMax)
      return false;

    int64_t mchTrackId = candidate.muonTrackId;
    int64_t mftTrackId = candidate.mftTrackId;

    std::pair<int64_t, int64_t> trackIndexes = std::make_pair(mchTrackId, mftTrackId);

    return (std::find(matchablePairs.begin(), matchablePairs.end(), trackIndexes) != matchablePairs.end());
  }

  bool isMatchableMch(int64_t mchTrackId, const std::vector<std::pair<int64_t, int64_t>>& matchablePairs)
  {
    for (const auto& [id1, id2] : matchablePairs) {
      if (mchTrackId == id1)
        return true;
    }
    return false;
  }

  std::optional<std::pair<int64_t, int64_t>> getMatchablePairForMch(int64_t mchTrackId, const std::vector<std::pair<int64_t, int64_t>>& matchablePairs)
  {
    for (const auto& pair : matchablePairs) {
      if (mchTrackId == pair.first)
        return pair;
    }
    return {};
  }

  template <typename T>
  o2::dataformats::GlobalFwdTrack fwdToTrackPar(const T& track)
  {
    double chi2 = track.chi2();
    SMatrix5 tpars(track.x(), track.y(), track.phi(), track.tgl(), track.signed1Pt());
    std::vector<double> v1{0, 0, 0, 0, 0,
                           0, 0, 0, 0, 0,
                           0, 0, 0, 0, 0};
    SMatrix55 tcovs(v1.begin(), v1.end());
    o2::track::TrackParCovFwd trackparCov{track.z(), tpars, tcovs, chi2};
    o2::dataformats::GlobalFwdTrack fwdtrack;
    fwdtrack.setParameters(trackparCov.getParameters());
    fwdtrack.setZ(trackparCov.getZ());
    fwdtrack.setCovariances(trackparCov.getCovariances());
    return fwdtrack;
  }

  template <typename T, typename C>
  o2::dataformats::GlobalFwdTrack fwdToTrackPar(const T& track, const C& cov)
  {
    double chi2 = track.chi2();
    SMatrix5 tpars(track.x(), track.y(), track.phi(), track.tgl(), track.signed1Pt());
    std::vector<double> v1{cov.cXX(), cov.cXY(), cov.cYY(), cov.cPhiX(), cov.cPhiY(),
                           cov.cPhiPhi(), cov.cTglX(), cov.cTglY(), cov.cTglPhi(), cov.cTglTgl(),
                           cov.c1PtX(), cov.c1PtY(), cov.c1PtPhi(), cov.c1PtTgl(), cov.c1Pt21Pt2()};
    SMatrix55 tcovs(v1.begin(), v1.end());
    o2::track::TrackParCovFwd trackparCov{track.z(), tpars, tcovs, chi2};
    o2::dataformats::GlobalFwdTrack fwdtrack;
    fwdtrack.setParameters(trackparCov.getParameters());
    fwdtrack.setZ(trackparCov.getZ());
    fwdtrack.setCovariances(trackparCov.getCovariances());
    return fwdtrack;
  }

  o2::dataformats::GlobalFwdTrack propagateToZMch(const o2::dataformats::GlobalFwdTrack& muon, const double z)
  {
    auto mchTrack = mExtrap.FwdtoMCH(muon);

    float absFront = -90.f;
    float absBack = -505.f;

    if (muon.getZ() < absBack) {
      // the track origin is downstream of the absorber
      if (z > absFront) {
        // the destination is upstream of the absorber
        // full extrapolation through the absorber in the upstream direction
        o2::mch::TrackExtrap::extrapToVertexWithoutBranson(mchTrack, z);
      } else {
        // the destination is inside or downstream of the absorber
        // 1. do a full extrapolation through the absorber to estimate the MS effect
        o2::mch::TrackExtrap::extrapToVertexWithoutBranson(mchTrack, absFront + 0.1f);
        // 2. extrapolate from there back to the destination z
        o2::mch::TrackExtrap::extrapToZCov(mchTrack, z);
      }
    } else {
      // all other cases
      o2::mch::TrackExtrap::extrapToZCov(mchTrack, z);
    }

    auto proptrack = mExtrap.MCHtoFwd(mchTrack);
    o2::dataformats::GlobalFwdTrack propmuon;
    propmuon.setParameters(proptrack.getParameters());
    propmuon.setZ(proptrack.getZ());
    propmuon.setCovariances(proptrack.getCovariances());

    return propmuon;
  }

  template <typename T>
  o2::dataformats::GlobalFwdTrack propagateToZMch(const T& muon, const double z)
  {
    double chi2 = muon.chi2();
    SMatrix5 tpars(muon.x(), muon.y(), muon.phi(), muon.tgl(), muon.signed1Pt());
    std::vector<double> v1{muon.cXX(), muon.cXY(), muon.cYY(), muon.cPhiX(), muon.cPhiY(),
                           muon.cPhiPhi(), muon.cTglX(), muon.cTglY(), muon.cTglPhi(), muon.cTglTgl(),
                           muon.c1PtX(), muon.c1PtY(), muon.c1PtPhi(), muon.c1PtTgl(), muon.c1Pt21Pt2()};
    SMatrix55 tcovs(v1.begin(), v1.end());
    o2::track::TrackParCovFwd fwdtrack{muon.z(), tpars, tcovs, chi2};
    o2::dataformats::GlobalFwdTrack track;
    track.setParameters(fwdtrack.getParameters());
    track.setZ(fwdtrack.getZ());
    track.setCovariances(fwdtrack.getCovariances());

    return propagateToZMch(track, z);
  }

  o2::dataformats::GlobalFwdTrack propagateToZMft(const o2::dataformats::GlobalFwdTrack& mftTrack, const double z)
  {
    o2::dataformats::GlobalFwdTrack fwdtrack{mftTrack};
    fwdtrack.propagateToZ(z, mBzAtMftCenter);
    return fwdtrack;
  }

  template <typename TMFT, typename CMFT>
  o2::dataformats::GlobalFwdTrack propagateToZMft(const TMFT& mftTrack, const CMFT& mftCov, const double z)
  {
    o2::dataformats::GlobalFwdTrack fwdtrack = fwdToTrackPar(mftTrack, mftCov);
    return propagateToZMft(fwdtrack, z);
  }

  // method 0: standard extrapolation
  // method 1: MFT extrapolation using MCH momentum
  // method 2: MCH track extrapolation constrained to the first MFT track point, MFT extrapolation using MCH momentum
  // method 3: MCH track extrapolation constrained to the collision point, MFT extrapolation using MCH momentum
  template <typename TMCH, typename TMFT, typename CMFT, typename C>
  o2::dataformats::GlobalFwdTrack propagateToMatchingPlaneMch(const TMCH& mchTrack, const TMFT& mftTrack, const CMFT& mftTrackCov, const C& collision, const double z, int method)
  {
    if (method == ExtrapolationMethodStandard || method == 1) {
      // simple extrapolation upstream through the absorber
      return propagateToZMch(mchTrack, z);
    }

    if (method == ExtrapolationMethodMftFirstPoint) {
      // extrapolation to the first MFT point and then back to the matching plane
      auto mftTrackPar = fwdToTrackPar(mftTrack, mftTrackCov);
      auto mchTrackAtMFT = propagateToVertexMch(fwdToTrackPar(mchTrack, mchTrack),
                                                mftTrackPar.getX(), mftTrackPar.getY(), mftTrackPar.getZ(),
                                                mftTrackPar.getSigma2X(), mftTrackPar.getSigma2Y());
      return propagateToZMch(mchTrackAtMFT, z);
    }

    if (method == ExtrapolationMethodVertex) {
      // extrapolation to the vertex and then back to the matching plane
      auto mchTrackAtVertex = VarManager::PropagateMuon(mchTrack, collision, VarManager::kToVertex);
      return propagateToZMch(mchTrackAtVertex, z);
    }

    if (method == ExtrapolationMethodMftDca) {
      // extrapolation to the MFT DCA and then back to the matching plane
      auto mftTrackDCA = propagateToZMft(fwdToTrackPar(mftTrack, mftTrackCov), collision.posZ());
      auto mchTrackAtDCA = propagateToVertexMch(fwdToTrackPar(mchTrack, mchTrack),
                                                mftTrackDCA.getX(), mftTrackDCA.getY(), mftTrackDCA.getZ(),
                                                mftTrackDCA.getSigma2X(), mftTrackDCA.getSigma2Y());
      return propagateToZMch(mchTrackAtDCA, z);
    }

    return {};
  }

  template <typename TMCH, typename TMFT, typename CMFT, typename C>
  o2::dataformats::GlobalFwdTrack propagateToMatchingPlaneMft(const TMCH& mchTrack, const TMFT& mftTrack, const CMFT& mftTrackCov, const C& collision, const double z, int method)
  {
    if (method == ExtrapolationMethodStandard) {
      // extrapolation with MFT tools
      return propagateToZMft(mftTrack, mftTrackCov, z);
    }

    if (method > 0) {
      // extrapolation with MCH tools
      auto mchTrackAtVertex = VarManager::PropagateMuon(mchTrack, collision, VarManager::kToVertex);
      double pMCH = mchTrackAtVertex.getP();
      double px = pMCH * std::sin(o2::constants::math::PIHalf - std::atan(mftTrack.tgl())) * std::cos(mftTrack.phi());
      double py = pMCH * std::sin(o2::constants::math::PIHalf - std::atan(mftTrack.tgl())) * std::sin(mftTrack.phi());
      double pt = std::hypot(px, py);
      double sign = mchTrack.sign();

      o2::dataformats::GlobalFwdTrack track = fwdToTrackPar(mftTrack, mftTrackCov);

      // update momentum in track parameters and errors
      auto newCov = track.getCovariances();
      newCov(4, 4) = mchTrackAtVertex.getSigma2InvQPt();
      track.setCovariances(newCov);
      track.setInvQPt(sign / pt);

      auto trackExt = mExtrap.FwdtoMCH(track);
      o2::mch::TrackExtrap::extrapToZCov(trackExt, z);

      o2::dataformats::GlobalFwdTrack propmuon;
      auto proptrack = mExtrap.MCHtoFwd(trackExt);
      propmuon.setParameters(proptrack.getParameters());
      propmuon.setZ(proptrack.getZ());
      propmuon.setCovariances(proptrack.getCovariances());

      return propmuon;
    }

    return {};
  }

  o2::dataformats::GlobalFwdTrack propagateToVertexMch(const o2::dataformats::GlobalFwdTrack& muon,
                                                       const double vx, const double vy, const double vz,
                                                       const double covVx, const double covVy)
  {
    auto mchTrack = mExtrap.FwdtoMCH(muon);

    o2::mch::TrackExtrap::extrapToVertex(mchTrack, vx, vy, vz, covVx, covVy);

    auto proptrack = mExtrap.MCHtoFwd(mchTrack);
    o2::dataformats::GlobalFwdTrack propmuon;
    propmuon.setParameters(proptrack.getParameters());
    propmuon.setZ(proptrack.getZ());
    propmuon.setCovariances(proptrack.getCovariances());

    return propmuon;
  }

  template <class TMCH, class C>
  o2::dataformats::GlobalFwdTrack propagateToVertexMch(const TMCH& muon,
                                                       const C& collision)
  {
    return propagateToVertexMch(fwdToTrackPar(muon, muon),
                                collision.posX(),
                                collision.posY(),
                                collision.posZ(),
                                std::sqrt(collision.covXX()),
                                std::sqrt(collision.covYY()));
  }

  template <class TMFT, class C>
  o2::dataformats::GlobalFwdTrack propagateToVertexMft(const TMFT& muon,
                                                       const C& collision)
  {
    auto fwdTrackProp = fwdtrackutils::propagateTrackParCovFwd(fwdToTrackPar(muon),
                                                               0,
                                                               collision,
                                                               fwdtrackutils::propagationPoint::kToVertex,
                                                               0,
                                                               mBzAtMftCenter);

    return fwdTrackProp;
  }

  template <typename TMCH, typename TMFT, class C>
  o2::dataformats::GlobalFwdTrack propagateToVertexMft(const TMFT& mftTrack,
                                                       const TMCH& mchTrack,
                                                       const C& collision)
  {
    // extrapolation with MCH tools
    auto mchTrackAtMFT = mExtrap.FwdtoMCH(fwdToTrackPar(mchTrack));
    o2::mch::TrackExtrap::extrapToVertex(mchTrackAtMFT,
                                         mftTrack.x(),
                                         mftTrack.y(),
                                         mftTrack.z(),
                                         0, 0);

    auto fwdTrackRefit = fwdtrackutils::refitGlobalMuonCov(mExtrap.MCHtoFwd(mchTrackAtMFT), fwdToTrackPar(mftTrack));

    auto fwdTrackProp = fwdtrackutils::propagateTrackParCovFwd(fwdTrackRefit,
                                                               0,
                                                               collision,
                                                               fwdtrackutils::propagationPoint::kToVertex,
                                                               0,
                                                               mBzAtMftCenter);

    return fwdTrackProp;
  }

  template <class MCP>
  static void getMotherParticles(MCP const& mcParticle, std::vector<std::pair<int64_t, int64_t>>& motherParticlesVec)
  {
    const auto& motherParticles = mcParticle.template mothers_as<aod::McParticles>();
    if (motherParticles.empty()) {
      return;
    }

    const auto& motherParticle = motherParticles[0];
    motherParticlesVec.emplace_back(std::make_pair(static_cast<int64_t>(motherParticle.pdgCode()), static_cast<int64_t>(motherParticle.globalIndex())));
    getMotherParticles(motherParticle, motherParticlesVec);
  }

  template <class T>
  static std::vector<std::pair<int64_t, int64_t>> getMotherParticles(T const& track)
  {
    std::vector<std::pair<int64_t, int64_t>> result;
    if (!track.has_mcParticle())
      return result;

    const auto& mcParticle = track.mcParticle();
    result.emplace_back(std::make_pair(static_cast<int64_t>(mcParticle.pdgCode()), static_cast<int64_t>(mcParticle.globalIndex())));

    getMotherParticles(mcParticle, result);

    return result;
  }

  template <class T>
  static int getMotherParticleId(T const& track)
  {
    // get the mother resonance, if existing
    auto motherParticles = getMotherParticles(track);
    int resonanceId = 0;
    if (motherParticles.size() > 1) {
      for (size_t pdgIt = 0; pdgIt < sPdgCodes.size(); pdgIt++) {
        if (sPdgCodes[pdgIt] == motherParticles[1].first) {
          resonanceId = static_cast<int>(pdgIt) + 1;
          break;
        }
      }
    }
    return resonanceId;
  }

  template <class T1, class T2>
  static int getMotherParticleId(T1 const& track1, T2 const& track2)
  {
    // get the mother resonance, if existing
    auto motherParticles1 = getMotherParticles(track1);
    auto motherParticles2 = getMotherParticles(track2);
    int resonanceId = 0;
    if (motherParticles1.size() > 1 && motherParticles2.size() > 1 && motherParticles1[1] == motherParticles2[1]) {
      for (size_t pdgIt = 0; pdgIt < sPdgCodes.size(); pdgIt++) {
        if (sPdgCodes[pdgIt] == motherParticles1[1].first) {
          resonanceId = static_cast<int>(pdgIt) + 1;
          break;
        }
      }
    }
    return resonanceId;
  }

  template <class TMCH, class TMFTs>
  int getDecayRanking(TMCH const& mchTrack, TMFTs const& mftTracks)
  {
    auto mchMotherParticles = getMotherParticles(mchTrack);

    int decayRanking = 0;
    // search for an MFT track that is associated to one of the MCH mother particles
    for (const auto& mftTrack : mftTracks) {
      // skip tracks that do not have an associated MC particle
      if (!mftTrack.has_mcParticle())
        continue;
      // get the index associated to the MC particle
      auto mftMcParticle = mftTrack.mcParticle();
      int64_t mftMcTrackIndex = mftMcParticle.globalIndex();

      int ranking = 1;
      for (const auto& mother : mchMotherParticles) {
        if (mother.second == mftMcTrackIndex) {
          decayRanking = ranking;
          break;
        }
        ranking += 1;
      }

      if (decayRanking > 0) {
        break;
      }
    }
    return decayRanking;
  }

  template <class TMUON, class TMFT>
  void fillMatchablePairsForMuon(CollisionInfo& collisionInfo,
                                 TMUON const& muonTrack,
                                 TMFT const& mftTracks)
  {
    // only consider MCH standalone or MCH-MID matches
    if (static_cast<int>(muonTrack.trackType()) <= GlobalTrackTypeMax) {
      return;
    }

    // skip tracks that do not have an associated MC particle
    if (!muonTrack.has_mcParticle()) {
      return;
    }
    // get the index associated to the MC particle
    auto muonMcParticle = muonTrack.mcParticle();

    int64_t muonMcTrackIndex = muonMcParticle.globalIndex();

    for (const auto& mftTrack : mftTracks) {
      // skip tracks that do not have an associated MC particle
      if (!mftTrack.has_mcParticle())
        continue;
      // get the index associated to the MC particle
      auto mftMcParticle = mftTrack.mcParticle();
      int64_t mftMcTrackIndex = mftMcParticle.globalIndex();

      if (muonMcTrackIndex == mftMcTrackIndex) {
        collisionInfo.matchablePairs.emplace_back(std::make_pair(static_cast<int64_t>(muonTrack.globalIndex()),
                                                                 static_cast<int64_t>(mftTrack.globalIndex())));
      }
    }
  }

  int getTrueMatchIndex(const std::vector<MatchingCandidate>& matchCandidatesVector,
                        const std::vector<std::pair<int64_t, int64_t>>& matchablePairs)
  {
    // find the index of the matching candidate that corresponds to the true match
    // index=1 corresponds to the leading candidate
    // index=0 means no candidate was found that corresponds to the true match
    int trueMatchIndex = 0;
    for (size_t i = 0; i < matchCandidatesVector.size(); i++) {
      if (isTrueGlobalMatching(matchCandidatesVector[i], matchablePairs)) {
        trueMatchIndex = i + 1;
        break;
      }
    }
    return trueMatchIndex;
  }

  template <class TMCH, class TMFT>
  bool isMuon(const TMCH& mchTrack,
              const TMFT& mftTrack)
  {
    // skip tracks that do not have an associated MC particle
    if (!mchTrack.has_mcParticle())
      return false;
    if (!mftTrack.has_mcParticle())
      return false;

    // get the index associated to the MC particles
    auto mchMcParticle = mchTrack.mcParticle();
    auto mftMcParticle = mftTrack.mcParticle();
    if (mchMcParticle.globalIndex() != mftMcParticle.globalIndex())
      return false;

    if (std::abs(mchMcParticle.pdgCode()) != kMuonMinus)
      return false;

    return true;
  }

  template <class TMUON, class TMUONS, class TMFTS>
  bool isMuon(const TMUON& muonTrack,
              TMUONS const& /*muonTracks*/,
              TMFTS const& /*mftTracks*/)
  {
    if (static_cast<int>(muonTrack.trackType()) >= GlobalTrackTypeMax)
      return false;

    auto const& mchTrack = muonTrack.template matchMCHTrack_as<TMUONS>();
    auto const& mftTrack = muonTrack.template matchMFTTrack_as<TMFTS>();

    return isMuon(mchTrack, mftTrack);
  }

  template <class TMUONS, class TMFTS>
  MuonMatchType getMatchType(const MatchingCandidate& candidate,
                             TMUONS const& muonTracks,
                             TMFTS const& mftTracks,
                             const std::vector<std::pair<int64_t, int64_t>>& matchablePairs,
                             int ranking)
  {
    if (candidate.trackType > GlobalTrackTypeMax)
      return kMatchTypeUndefined;

    auto const& mchTrack = muonTracks.rawIteratorAt(candidate.muonTrackId);

    bool isPairable = isMatchableMch(candidate.muonTrackId, matchablePairs);
    bool isTrueMatch = isTrueGlobalMatching(candidate, matchablePairs);
    int decayRanking = getDecayRanking(mchTrack, mftTracks);

    MuonMatchType result{kMatchTypeUndefined};
    if (isPairable) {
      if (isTrueMatch) {
        result = (ranking == 1) ? kMatchTypeTrueLeading : kMatchTypeTrueNonLeading;
      } else {
        result = (ranking == 1) ? kMatchTypeWrongLeading : kMatchTypeWrongNonLeading;
      }
    } else if (decayRanking == DecayRankingDirect) {
      result = (ranking == 1) ? kMatchTypeDecayLeading : kMatchTypeDecayNonLeading;
    } else {
      result = (ranking == 1) ? kMatchTypeFakeLeading : kMatchTypeFakeNonLeading;
    }

    return result;
  }

  // tag muons based on the track quality and the track position at the front and back MFT planes
  template <class TMUON, class C>
  void getTaggedMuons(const CollisionInfo& collisionInfo,
                      C const& collisions,
                      TMUON const& muonTracks,
                      std::vector<int64_t>& taggedMuons)
  {
    taggedMuons.clear();
    for (const auto& muonTrack : muonTracks) {

      // only consider MCH-MID matches
      if (static_cast<int>(muonTrack.trackType()) != MchMidTrackType) {
        continue;
      }

      // only select MCH-MID tracks from the current collision
      if (!muonTrack.has_collision())
        continue;
      if (static_cast<int64_t>(muonTrack.collisionId()) != collisionInfo.index)
        continue;

      const auto& collision = collisions.rawIteratorAt(muonTrack.collisionId());

      // select MCH tracks with strict quality cuts
      if (!isGoodMuon(muonTrack, collision,
                      cfgMuonTaggingTrackChi2MchUp,
                      cfgMuonTaggingPMchLow,
                      cfgMuonTaggingPtMchLow,
                      {cfgMuonTaggingEtaMchLow, cfgMuonTaggingEtaMchUp},
                      {cfgMuonTaggingRabsLow, cfgMuonTaggingRabsUp},
                      cfgMuonTaggingPdcaUp)) {
        continue;
      }

      // propagate MCH track to the vertex
      auto mchTrackAtVertex = VarManager::PropagateMuon(muonTrack, collision, VarManager::kToVertex);

      // propagate the track from the vertex to the first MFT plane
      const auto& extrapToMFTfirst = propagateToZMch(mchTrackAtVertex, o2::mft::constants::mft::LayerZCoordinate()[0]);
      double rFront = std::sqrt(extrapToMFTfirst.getX() * extrapToMFTfirst.getX() + extrapToMFTfirst.getY() * extrapToMFTfirst.getY());
      if (rFront < cfgMuonTaggingRadiusAtMftFrontLow.value || rFront > cfgMuonTaggingRadiusAtMftFrontUp.value)
        continue;

      // propagate the track from the vertex to the last MFT plane
      const auto& extrapToMFTlast = propagateToZMch(mchTrackAtVertex, o2::mft::constants::mft::LayerZCoordinate()[9]);
      double rBack = std::sqrt(extrapToMFTlast.getX() * extrapToMFTlast.getX() + extrapToMFTlast.getY() * extrapToMFTlast.getY());
      if (rBack < cfgMuonTaggingRadiusAtMftBackLow.value || rBack > cfgMuonTaggingRadiusAtMftBackUp.value)
        continue;

      int64_t muonTrackIndex = muonTrack.globalIndex();
      taggedMuons.emplace_back(muonTrackIndex);
    }
  }

  void getMuonPairs(const CollisionInfo& collisionInfo,
                    std::vector<MuonPair>& muonPairs,
                    std::vector<GlobalMuonPair>& globalMuonPairs)
  {
    // outer loop over muon tracks
    for (const auto& mchTrack1 : collisionInfo.mchTracks) {
      auto mchIndex1 = mchTrack1;
      // inner loop over muon tracks
      for (const auto& mchTrack2 : collisionInfo.mchTracks) {
        auto mchIndex2 = mchTrack2;
        // avoid double-counting of muon pairs
        if (mchIndex2 <= mchIndex1)
          continue;

        MuonPair muonPair{{collisionInfo.index, mchIndex1}, {collisionInfo.index, mchIndex2}};
        muonPairs.emplace_back(muonPair);
      }
    }

    // outer loop over global muon tracks
    for (const auto& [mchIndex1, matchingCandidates1] : collisionInfo.matchingCandidates) {

      // inner loop over global muon tracks
      for (const auto& [mchIndex2, matchingCandidates2] : collisionInfo.matchingCandidates) {
        // avoid double-counting of muon pairs
        if (mchIndex2 <= mchIndex1)
          continue;

        GlobalMuonPair muonPair{{collisionInfo.index, matchingCandidates1}, {collisionInfo.index, matchingCandidates2}};
        globalMuonPairs.emplace_back(muonPair);
      }
    }
  }

  double getMuMuInvariantMass(const o2::mch::TrackParam& track1, const o2::mch::TrackParam& track2)
  {
    ROOT::Math::PxPyPzMVector muon1{
      track1.px(),
      track1.py(),
      track1.pz(),
      o2::constants::physics::MassMuon};

    ROOT::Math::PxPyPzMVector muon2{
      track2.px(),
      track2.py(),
      track2.pz(),
      o2::constants::physics::MassMuon};

    auto dimuon = muon1 + muon2;

    return dimuon.M();
  }

  ROOT::Math::PxPyPzMVector getMuMu4Momentum(const o2::dataformats::GlobalFwdTrack& track1, const o2::dataformats::GlobalFwdTrack& track2)
  {
    ROOT::Math::PxPyPzMVector muon1{
      track1.getPx(),
      track1.getPy(),
      track1.getPz(),
      o2::constants::physics::MassMuon};

    ROOT::Math::PxPyPzMVector muon2{
      track2.getPx(),
      track2.getPy(),
      track2.getPz(),
      o2::constants::physics::MassMuon};

    return muon1 + muon2;
  }

  double getMuMuInvariantMass(const o2::dataformats::GlobalFwdTrack& track1, const o2::dataformats::GlobalFwdTrack& track2)
  {
    ROOT::Math::PxPyPzMVector muon1{
      track1.getPx(),
      track1.getPy(),
      track1.getPz(),
      o2::constants::physics::MassMuon};

    ROOT::Math::PxPyPzMVector muon2{
      track2.getPx(),
      track2.getPy(),
      track2.getPz(),
      o2::constants::physics::MassMuon};

    auto dimuon = muon1 + muon2;

    return dimuon.M();
  }

  double getMuMuAngle(const o2::dataformats::GlobalFwdTrack& track1, const o2::dataformats::GlobalFwdTrack& track2)
  {
    ROOT::Math::XYZVector muon1{
      track1.getPx(),
      track1.getPy(),
      track1.getPz()};

    ROOT::Math::XYZVector muon2{
      track2.getPx(),
      track2.getPy(),
      track2.getPz()};

    return std::acos(muon1.Unit().Dot(muon2.Unit()));
  }

  template <typename C>
  std::optional<std::pair<double, double>> getMuMuDecayLength(const o2::track::TrackParCovFwd& track1,
                                                              const o2::track::TrackParCovFwd& track2,
                                                              const C& collision)
  {
    auto progCode = fgFitterTwoProngFwd.process(track1, track2);

    if (progCode == 0) {
      return {};
    }

    // Get pca candidate from forward DCA fitter
    auto secondaryVertex = fgFitterTwoProngFwd.getPCACandidate();

    double Lxy = (collision.posX() - secondaryVertex[0]) * (collision.posX() - secondaryVertex[0]) +
                 (collision.posY() - secondaryVertex[1]) * (collision.posY() - secondaryVertex[1]);
    Lxy = std::sqrt(Lxy);

    double Lz = collision.posZ() - secondaryVertex[2];

    return {{Lxy, Lz}};
  }

  int getMftMchMatchAttempts(MchTrackInfo& mchTrackInfo,
                             const std::unordered_map<int64_t, TrackTimeInfo>& mftTracksInfos)
  {
    const auto& bcMch = mchTrackInfo.bc;
    int attempts{0};
    for (const auto& [mftTrackIndex, mftTrackInfo] : mftTracksInfos) {
      const auto& bcMft = mftTrackInfo.bc;

      int64_t deltaBc = bcMft - bcMch;
      double deltaBcNS = o2::constants::lhc::LHCBunchSpacingNS * deltaBc;
      double deltaTrackTime = mftTrackInfo.time - mchTrackInfo.time + deltaBcNS;
      double trackTimeResTot = mftTrackInfo.timeRes + mchTrackInfo.timeRes;

      if (std::fabs(deltaTrackTime) > trackTimeResTot) {
        continue;
      }
      attempts += 1;
      mchTrackInfo.compatMftTracks.push_back(mftTrackIndex);
    }

    return attempts;
  }

  template <class TMUON>
  void getMatchChi2AndScore(TMUON const& muonTrack, float& matchChi2, float& matchScore)
  {
    matchChi2 = muonTrack.chi2MatchMCHMFT() / MatchingDegreesOfFreedom;
    matchScore = muonTrack.matchScoreMCHMFT();
    if (matchScore >= 0 && matchChi2 < 0) {
      // match score from ML-based matching, we compute a chi2-like value from the score
      float matchScoreInv = (matchScore > 0) ? 1.0 / matchScore : std::numeric_limits<float>::max();
      matchChi2 = matchScoreInv - 1.f;
    } else {
      // we assume a standard chi2-based matching, and compute the score value from the chi2
      matchScore = chi2ToScore(muonTrack.chi2MatchMCHMFT(), MatchingDegreesOfFreedom, MatchingScoreChi2Max);
    }
  }

  template <bool isMC, class EVT, class BC, class TMUON, class TMFT>
  void fillCollisions(EVT const& collisions,
                      BC const& bcs,
                      TMUON const& muonTracks,
                      TMFT const& mftTracks,
                      MyMFTCovariances const& mftCovs,
                      CollisionInfos& collisionInfos)
  {
    collisionInfos.clear();
    mMftTimeInfos.clear();
    mMchTrackInfos.clear();

    registry.get<TH1>(HIST("acceptedEvents"))->Fill(0);
    // reject a randomly selected fraction of events
    if (configAnalysis.cfgSamplingFraction < 1.0) {
      double rnd = mDistribution(mGenerator);
      if (rnd > configAnalysis.cfgSamplingFraction) {
        return;
      }
    }
    registry.get<TH1>(HIST("acceptedEvents"))->Fill(1);

    std::vector<int64_t> collisionIds;
    for (const auto& collision : collisions) {
      collisionIds.push_back(collision.globalIndex());
    }

    if (collisionIds.empty())
      return;

    int64_t reducedMchTrackId = 0;
    for (size_t cid = 0; cid < collisionIds.size(); cid++) {
      const auto& collision = collisions.rawIteratorAt(collisionIds[cid]);
      int64_t collisionIndex = collision.globalIndex();
      auto bc = bcs.rawIteratorAt(collision.bcId());

      // remove vertices outside the allowed z range
      if ((collision.posZ() < cfgVtxZLow.value) || (collision.posZ() > cfgVtxZUp.value)) {
        continue;
      }

      // fill collision information for MFT standalone tracks
      for (const auto& mftTrack : mftTracks) {
        if (!mftTrack.has_collision())
          continue;

        if (collisionIndex != mftTrack.collisionId()) {
          continue;
        }

        int64_t mftTrackIndex = mftTrack.globalIndex();

        auto& collisionInfo = collisionInfos[collisionIndex];
        collisionInfo.index = collisionIndex;
        collisionInfo.bc = bc.globalBC();
        collisionInfo.zVertex = collision.posZ();

        collisionInfo.mftTracks.push_back(mftTrackIndex);

        auto& timeInfo = mMftTimeInfos[mftTrackIndex];
        timeInfo.bc = bc.globalBC();
        timeInfo.time = mftTrack.trackTime();
        timeInfo.timeRes = mftTrack.trackTimeRes();
      }

      // Keep the original time-compatibility pool, including rejected collisions.
      // Reject events before propagation, MC pairing and candidate construction.
      auto collisionInfoIt = collisionInfos.find(collisionIndex);
      if (collisionInfoIt == collisionInfos.end() || !acceptsUPCMode(collision)) {
        collisionInfos.erase(collisionIndex);
        continue;
      }
      auto& selectedCollisionInfo = collisionInfoIt->second;
      for (const auto& muonTrack : muonTracks) {
        if (muonTrack.has_collision() && muonTrack.collisionId() == collisionIndex &&
            static_cast<int>(muonTrack.trackType()) > GlobalTrackTypeMax) {
          selectedCollisionInfo.mchTracks.push_back(muonTrack.globalIndex());
        }
      }
      if (!shouldProcessCollision(selectedCollisionInfo, collision, muonTracks)) {
        collisionInfos.erase(collisionInfoIt);
        continue;
      }

      // fill collision information for global muon tracks (MFT-MCH-MID matches)
      for (const auto& muonTrack : muonTracks) {
        if (!muonTrack.has_collision()) {
          continue;
        }

        auto muonCollisionId = muonTrack.collisionId();
        if (collisionIndex != muonCollisionId) {
          continue;
        }

        auto& collisionInfo = collisionInfos[collisionIndex];
        collisionInfo.index = collisionIndex;
        collisionInfo.bc = bc.globalBC();
        collisionInfo.zVertex = collision.posZ();

        if (static_cast<int>(muonTrack.trackType()) > GlobalTrackTypeMax) {
          // standalone MCH or MCH-MID tracks
          int64_t mchTrackIndex = muonTrack.globalIndex();
          auto& mchTrackInfo = mMchTrackInfos[mchTrackIndex];
          mchTrackInfo.index = mchTrackIndex;
          mchTrackInfo.bc = bc.globalBC();
          mchTrackInfo.time = muonTrack.trackTime();
          mchTrackInfo.timeRes = muonTrack.trackTimeRes();
          getMftMchMatchAttempts(mchTrackInfo, mMftTimeInfos);

          if constexpr (isMC) {
            fillMatchablePairsForMuon(collisionInfo, muonTrack, mftTracks);
          }

          collisionInfo.reducedMchTrackIds[mchTrackIndex] = reducedMchTrackId;
          reducedMchTrackId += 1;
        } else {
          // global muon tracks (MFT-MCH or MFT-MCH-MID)
          int64_t muonTrackIndex = muonTrack.globalIndex();
          float matchChi2{-1};
          float matchScore{-1};
          getMatchChi2AndScore(muonTrack, matchChi2, matchScore);

          auto const& mchTrack = muonTrack.template matchMCHTrack_as<TMUON>();
          int64_t mchTrackIndex = mchTrack.globalIndex();
          auto const& mftTrack = muonTrack.template matchMFTTrack_as<TMFT>();
          int64_t mftTrackIndex = mftTrack.globalIndex();

          // get MFT track covariances
          if (mftTrackCovs.count(mftTrack.globalIndex()) < 1) {
            continue;
          }
          auto const& mftTrackCov = mftCovs.rawIteratorAt(mftTrackCovs[mftTrack.globalIndex()]);

          // propagate MCH and MFT tracks to matching plane
          auto mchTrackProp = propagateToMatchingPlaneMch(mchTrack, mftTrack, mftTrackCov, collision, MatchingPlaneDefaultZ, 0);
          auto mftTrackProp = propagateToMatchingPlaneMft(mchTrack, mftTrack, mftTrackCov, collision, MatchingPlaneDefaultZ, 0);

          // check if a vector of global muon candidates is already available for the current MCH index
          // if not, initialize a new one and add the current global muon track
          // bool globalMuonTrackFound = false;
          auto matchingCandidateIterator = collisionInfo.matchingCandidates.find(mchTrackIndex);
          if (matchingCandidateIterator != collisionInfo.matchingCandidates.end()) {
            matchingCandidateIterator->second.emplace_back(MatchingCandidate{
              .collisionId = collisionIndex,
              .globalTrackId = muonTrackIndex,
              .muonTrackId = mchTrackIndex,
              .mftTrackId = mftTrackIndex,
              .trackType = static_cast<int>(muonTrack.trackType()),
              .mftTrackProp = static_cast<const o2::track::TrackParCovFwd&>(mftTrackProp),
              .mchTrackProp = static_cast<const o2::track::TrackParCovFwd&>(mchTrackProp),
              .matchScore = matchScore,
              .matchChi2 = matchChi2,
              .matchRanking = -1,
              .matchScoreProd = matchScore,
              .matchChi2Prod = matchChi2,
              .matchRankingProd = -1,
              .matchType = kMatchTypeUndefined});
          } else {
            collisionInfo.matchingCandidates[mchTrackIndex].emplace_back(MatchingCandidate{
              .collisionId = collisionIndex,
              .globalTrackId = muonTrackIndex,
              .muonTrackId = mchTrackIndex,
              .mftTrackId = mftTrackIndex,
              .trackType = static_cast<int>(muonTrack.trackType()),
              .mftTrackProp = static_cast<const o2::track::TrackParCovFwd&>(mftTrackProp),
              .mchTrackProp = static_cast<const o2::track::TrackParCovFwd&>(mchTrackProp),
              .matchScore = matchScore,
              .matchChi2 = matchChi2,
              .matchRanking = -1,
              .matchScoreProd = matchScore,
              .matchChi2Prod = matchChi2,
              .matchRankingProd = -1,
              .matchType = kMatchTypeUndefined});
          }
        }
      }
    }

    // sort the vectors of matching candidates in ascending order based on the matching chi2 value
    auto compareMatchingChi2 = [](const MatchingCandidate& track1, const MatchingCandidate& track2) -> bool {
      return (track1.matchChi2 < track2.matchChi2);
    };

    int64_t reducedEventCounter{0};
    for (auto& [collisionIndex, collisionInfo] : collisionInfos) { // o2-linter: disable=const-ref-in-for-loop (object is modified in loop)
      // set the internal collision index
      collisionInfo.reducedEventId = reducedEventCounter;
      reducedEventCounter += 1;
      for (auto& [mchIndex, globalTracksVector] : collisionInfo.matchingCandidates) { // o2-linter: disable=const-ref-in-for-loop (object is modified in loop)
        std::sort(globalTracksVector.begin(), globalTracksVector.end(), compareMatchingChi2);

        int ranking = 1;
        for (auto& candidate : globalTracksVector) { // o2-linter: disable=const-ref-in-for-loop (object is modified in loop)
          candidate.matchRanking = ranking;
          candidate.matchRankingProd = ranking;
          if constexpr (isMC) {
            candidate.matchType = getMatchType(candidate, muonTracks, mftTracks, collisionInfo.matchablePairs, ranking);
          } else {
            candidate.matchType = kMatchTypeUndefined;
          }
          ranking += 1;
        }
      }
    }
  }

  template <class C, class TMUON>
  void fillMatchingPlots(C const& collision,
                         TMUON const& muonTracks,
                         const std::vector<int64_t>& taggedMuons,
                         const MatchingCandidates& matchingCandidates,
                         MatchingPlotter* plotter)
  {
    if (!configAnalysis.cfgEnableSingleMuonPlots) {
      return;
    }

    // ====================================
    // Matching features
    if (configAnalysis.cfgEnableMatchingFeaturesPlots) {
      for (const auto& [mchIndex, globalTracksVector] : matchingCandidates) {
        if (globalTracksVector.size() < 1)
          continue;

        // get the standalone MCH track
        auto const& mchTrack = muonTracks.rawIteratorAt(mchIndex);

        // skip global muon tracks that do not pass the MCH and MFT quality cuts
        if (!isGoodGlobalMuon(mchTrack, collision))
          continue;

        double logp = std::log10(mchTrack.p());

        int isTagged = 0;
        if (std::find(taggedMuons.begin(), taggedMuons.end(), mchIndex) != taggedMuons.end()) {
          isTagged = 1;
        }

        float chi2Gap = 0;
        if (globalTracksVector.size() > 1) {
          // we have at least two candidates, so we can check the score difference
          // between the leading and the sub-leading
          auto leadingChi2 = globalTracksVector[0].matchChi2;
          auto subleadingChi2 = globalTracksVector[1].matchChi2;
          chi2Gap = subleadingChi2 - leadingChi2;
        }

        for (const auto& candidate : globalTracksVector) {
          int resonanceId = 0;
          double dp = candidate.mchTrackProp.getP() - candidate.mftTrackProp.getP();
          double dpt = candidate.mchTrackProp.getPt() - candidate.mftTrackProp.getPt();
          double dx = candidate.mchTrackProp.getX() - candidate.mftTrackProp.getX();
          double dy = candidate.mchTrackProp.getY() - candidate.mftTrackProp.getY();
          double dR = std::hypot(dx, dy);
          double dphi = candidate.mchTrackProp.getPhi() - candidate.mftTrackProp.getPhi();
          double dtanl = candidate.mchTrackProp.getTanl() - candidate.mftTrackProp.getTanl();
          double deta = candidate.mchTrackProp.getEta() - candidate.mftTrackProp.getEta();
          double detaPhi = std::hypot(deta, dphi);
          int matchType = static_cast<int>(candidate.matchType);
          int ranking = candidate.matchRanking - 1;
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hDeltaP)->Fill(dp, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hDeltaPt)->Fill(dpt, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hDeltaX)->Fill(dx, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hDeltaY)->Fill(dy, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hDeltaPhi)->Fill(dphi, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hDeltaTanl)->Fill(dtanl, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hDeltaEta)->Fill(deta, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hDeltaREtaPhi)->Fill(dR, detaPhi, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hRabs)->Fill(mchTrack.rAtAbsorberEnd(), logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);

          double ptError = std::sqrt((1. / candidate.mchTrackProp.getSigma2InvQPt()) + (1. / candidate.mftTrackProp.getSigma2InvQPt()));
          double pullPt = (ptError > 0) ? dpt / ptError : 1.e6;
          double xError = std::sqrt(candidate.mchTrackProp.getSigma2X() + candidate.mftTrackProp.getSigma2X());
          double pullX = (xError > 0) ? dx / xError : 1.e6;
          double yError = std::sqrt(candidate.mchTrackProp.getSigma2Y() + candidate.mftTrackProp.getSigma2Y());
          double pullY = (yError > 0) ? dy / yError : 1.e6;
          double pullR = std::hypot(pullX, pullY);
          double phiError = std::sqrt(candidate.mchTrackProp.getSigma2Phi() + candidate.mftTrackProp.getSigma2Phi());
          double pullPhi = (phiError > 0) ? dphi / phiError : 1.e6;
          double tanlError = std::sqrt(candidate.mchTrackProp.getSigma2Tanl() + candidate.mftTrackProp.getSigma2Tanl());
          double pullTanl = (tanlError > 0) ? dtanl / tanlError : 1.e6;
          double pullTheta = std::hypot(pullPhi, pullTanl);
          double pullTot = std::hypot(pullR, pullTheta);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hPullPt)->Fill(pullPt, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hPullX)->Fill(pullX, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hPullY)->Fill(pullY, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hPullR)->Fill(pullR, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hPullPhi)->Fill(pullPhi, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hPullTanl)->Fill(pullTanl, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hPullTot)->Fill(pullTot, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
        }
      }
    }

    // ====================================
    // Matching chi2 and score vs. production values
    for (const auto& [mchIndex, globalTracksVector] : matchingCandidates) {
      if (globalTracksVector.size() < 1) {
        continue;
      }

      std::get<std::shared_ptr<TH1>>(plotter->fMatchChi2Leading)->Fill(globalTracksVector[0].matchChi2 * 5.f);

      // loop over candidates
      for (const auto& candidate : globalTracksVector) {
        float matchScore = candidate.matchScore;
        float matchChi2 = candidate.matchChi2;

        float matchChi2Prod = candidate.matchChi2Prod;
        float matchScoreProd = candidate.matchScoreProd;

        std::get<std::shared_ptr<TH2>>(plotter->fMatchScoreVsProd)->Fill(matchScoreProd, matchScore);
        std::get<std::shared_ptr<TH2>>(plotter->fMatchChi2VsProd)->Fill(matchChi2Prod, matchChi2);
      }
    }
  }

  template <class C, class TMUON, class TMFT>
  void fillMatchingPlotsMc(C const& collision,
                           const CollisionInfo& collisionInfo,
                           TMUON const& muonTracks,
                           TMFT const& mftTracks,
                           const std::vector<int64_t>& taggedMuons,
                           const MatchingCandidates& matchingCandidates,
                           const MatchingCandidates& matchingCandidatesProd,
                           const std::vector<std::pair<int64_t, int64_t>>& matchablePairs,
                           double matchingScoreCut,
                           MatchingPlotter* plotter,
                           bool /*verbose*/ = false)
  {
    if (!configAnalysis.cfgEnableSingleMuonPlots) {
      return;
    }

    int mftTrackMult = collisionInfo.mftTracks.size();

    double mcCollZ = -1000;
    if (collision.has_mcCollision()) {
      const auto& mcCollision = collision.template mcCollision_as<aod::McCollisions>();
      mcCollZ = mcCollision.posZ();
    }

    // ====================================
    // Matching candidates hierarchy

    for (const auto& [mchIndex, globalTracksVector] : matchingCandidates) {
      // check if the MCH track belongs to a matchable pair
      bool isPairedMCH = isMatchableMch(static_cast<int64_t>(mchIndex), matchablePairs);

      // get the standalone MCH track
      auto const& mchTrack = muonTracks.rawIteratorAt(mchIndex);
      double mchMom = mchTrack.p();
      double mchPt = mchTrack.pt();

      // MCH track quality flag
      bool isGoodMCH = isGoodGlobalMuon(mchTrack, collision);

      auto matchablePair = getMatchablePairForMch(static_cast<int64_t>(mchIndex), matchablePairs);
      bool hasMatchablePair = matchablePair.has_value();
      int decayRanking = 0;
      int mftTrackType = -1;
      float dchi2 = (globalTracksVector.size() >= MinCandidatesForDeltaChi2) ? globalTracksVector[1].matchChi2 - globalTracksVector[0].matchChi2 : InvalidDeltaChi2;
      if (hasMatchablePair) {
        auto const& pairedMftTrack = mftTracks.rawIteratorAt(matchablePair.value().second);
        mftTrackType = pairedMftTrack.isCA() ? MftTrackTypeCA : MftTrackTypeStandard;
        decayRanking = getDecayRanking(mchTrack, mftTracks);
      }
      double logp = std::log10(mchTrack.p());

      // find the index of the matching candidate that corresponds to the true match
      // index=1 corresponds to the leading candidate
      // index=0 means no candidate was found that corresponds to the true match
      int trueMatchIndex = getTrueMatchIndex(globalTracksVector, matchablePairs);
      const auto prodCandidatesIt = matchingCandidatesProd.find(mchIndex);
      int trueMatchIndexProd = (prodCandidatesIt != matchingCandidatesProd.end()) ? getTrueMatchIndex(prodCandidatesIt->second, matchablePairs) : 0;

      float mcParticleDz = -1000;
      if (mchTrack.has_mcParticle()) {
        const auto& mchMcParticle = mchTrack.mcParticle();
        mcParticleDz = mcCollZ - mchMcParticle.vz();
      }

      int matchAttempts = 0;
      if (const auto& mchTrackInfoIt = mMchTrackInfos.find(mchIndex); mchTrackInfoIt != mMchTrackInfos.end()) {
        matchAttempts = mchTrackInfoIt->second.compatMftTracks.size();
      }

      // get the mother resonance, if existing
      int resonanceId = getMotherParticleId(mchTrack);
      // determine wether the mother resonance is prompt or non-prompt
      int promptNonPrompt = 1;
      auto motherParticles = getMotherParticles(mchTrack);
      if (resonanceId > 0) {
        if (motherParticles.size() <= 3) {
          promptNonPrompt = 0;
        }
      } else {
        if (motherParticles.size() == 2) {
          promptNonPrompt = 0;
        }
      }

      std::get<std::shared_ptr<THnSparse>>(plotter->fMatchRanking->hist)->Fill(trueMatchIndex, mchMom, std::log10f(matchAttempts), mcParticleDz, resonanceId, promptNonPrompt);
      std::get<std::shared_ptr<TH2>>(plotter->fMatchRanking->histVsP)->Fill(mchMom, trueMatchIndex);
      std::get<std::shared_ptr<TH2>>(plotter->fMatchRanking->histVsPt)->Fill(mchPt, trueMatchIndex);
      std::get<std::shared_ptr<TH2>>(plotter->fMatchRanking->histVsMcParticleDz)->Fill(mcParticleDz, trueMatchIndex);
      std::get<std::shared_ptr<TH2>>(plotter->fMatchRanking->histVsMftTrackMult)->Fill(mftTrackMult, trueMatchIndex);
      std::get<std::shared_ptr<TH2>>(plotter->fMatchRanking->histVsMatchAttempts)->Fill(matchAttempts, trueMatchIndex);
      std::get<std::shared_ptr<TH2>>(plotter->fMatchRanking->histVsMftTrackType)->Fill(mftTrackType, trueMatchIndex);
      std::get<std::shared_ptr<THnSparse>>(plotter->fMatchRanking->histVsProdRanking)->Fill(trueMatchIndexProd, trueMatchIndex, logp);
      if (dchi2 >= 0)
        std::get<std::shared_ptr<TH2>>(plotter->fMatchRanking->histVsDeltaChi2)->Fill(dchi2, trueMatchIndex);

      if (isGoodMCH) {
        std::get<std::shared_ptr<THnSparse>>(plotter->fMatchRankingGoodMCH->hist)->Fill(trueMatchIndex, mchMom, std::log10f(matchAttempts), mcParticleDz, resonanceId, promptNonPrompt);
        std::get<std::shared_ptr<TH2>>(plotter->fMatchRankingGoodMCH->histVsP)->Fill(mchMom, trueMatchIndex);
        std::get<std::shared_ptr<TH2>>(plotter->fMatchRankingGoodMCH->histVsPt)->Fill(mchPt, trueMatchIndex);
        std::get<std::shared_ptr<TH2>>(plotter->fMatchRankingGoodMCH->histVsMcParticleDz)->Fill(mcParticleDz, trueMatchIndex);
        std::get<std::shared_ptr<TH2>>(plotter->fMatchRankingGoodMCH->histVsMftTrackMult)->Fill(mftTrackMult, trueMatchIndex);
        std::get<std::shared_ptr<TH2>>(plotter->fMatchRankingGoodMCH->histVsMatchAttempts)->Fill(matchAttempts, trueMatchIndex);
        std::get<std::shared_ptr<TH2>>(plotter->fMatchRankingGoodMCH->histVsMftTrackType)->Fill(mftTrackType, trueMatchIndex);
        std::get<std::shared_ptr<THnSparse>>(plotter->fMatchRankingGoodMCH->histVsProdRanking)->Fill(trueMatchIndexProd, trueMatchIndex, logp);
        if (dchi2 >= 0)
          std::get<std::shared_ptr<TH2>>(plotter->fMatchRankingGoodMCH->histVsDeltaChi2)->Fill(dchi2, trueMatchIndex);
      }

      if (isPairedMCH) {
        std::get<std::shared_ptr<THnSparse>>(plotter->fMatchRankingPaired->hist)->Fill(trueMatchIndex, mchMom, std::log10f(matchAttempts), mcParticleDz, resonanceId, promptNonPrompt);
        std::get<std::shared_ptr<TH2>>(plotter->fMatchRankingPaired->histVsP)->Fill(mchMom, trueMatchIndex);
        std::get<std::shared_ptr<TH2>>(plotter->fMatchRankingPaired->histVsPt)->Fill(mchPt, trueMatchIndex);
        std::get<std::shared_ptr<TH2>>(plotter->fMatchRankingPaired->histVsMcParticleDz)->Fill(mcParticleDz, trueMatchIndex);
        std::get<std::shared_ptr<TH2>>(plotter->fMatchRankingPaired->histVsMftTrackMult)->Fill(mftTrackMult, trueMatchIndex);
        std::get<std::shared_ptr<TH2>>(plotter->fMatchRankingPaired->histVsMatchAttempts)->Fill(matchAttempts, trueMatchIndex);
        std::get<std::shared_ptr<TH2>>(plotter->fMatchRankingPaired->histVsMftTrackType)->Fill(mftTrackType, trueMatchIndex);
        std::get<std::shared_ptr<THnSparse>>(plotter->fMatchRankingPaired->histVsProdRanking)->Fill(trueMatchIndexProd, trueMatchIndex, logp);
        if (dchi2 >= 0)
          std::get<std::shared_ptr<TH2>>(plotter->fMatchRankingPaired->histVsDeltaChi2)->Fill(dchi2, trueMatchIndex);
      }

      if (isGoodMCH && isPairedMCH) {
        std::get<std::shared_ptr<THnSparse>>(plotter->fMatchRankingPairedGoodMCH->hist)->Fill(trueMatchIndex, mchMom, std::log10f(matchAttempts), mcParticleDz, resonanceId, promptNonPrompt);
        std::get<std::shared_ptr<TH2>>(plotter->fMatchRankingPairedGoodMCH->histVsP)->Fill(mchMom, trueMatchIndex);
        std::get<std::shared_ptr<TH2>>(plotter->fMatchRankingPairedGoodMCH->histVsPt)->Fill(mchPt, trueMatchIndex);
        std::get<std::shared_ptr<TH2>>(plotter->fMatchRankingPairedGoodMCH->histVsMcParticleDz)->Fill(mcParticleDz, trueMatchIndex);
        std::get<std::shared_ptr<TH2>>(plotter->fMatchRankingPairedGoodMCH->histVsMftTrackMult)->Fill(mftTrackMult, trueMatchIndex);
        std::get<std::shared_ptr<TH2>>(plotter->fMatchRankingPairedGoodMCH->histVsMatchAttempts)->Fill(matchAttempts, trueMatchIndex);
        std::get<std::shared_ptr<TH2>>(plotter->fMatchRankingPairedGoodMCH->histVsMftTrackType)->Fill(mftTrackType, trueMatchIndex);
        std::get<std::shared_ptr<THnSparse>>(plotter->fMatchRankingPairedGoodMCH->histVsProdRanking)->Fill(trueMatchIndexProd, trueMatchIndex, logp);
        if (dchi2 >= 0)
          std::get<std::shared_ptr<TH2>>(plotter->fMatchRankingPairedGoodMCH->histVsDeltaChi2)->Fill(dchi2, trueMatchIndex);
      }

      if (isGoodMCH && configAnalysis.cfgEnableMatchingFeaturesPlots) {
        int isTagged = 0;
        if (std::find(taggedMuons.begin(), taggedMuons.end(), mchIndex) != taggedMuons.end()) {
          isTagged = 1;
        }

        float chi2Gap = 0;
        if (globalTracksVector.size() > 1) {
          // we have at least two candidates, so we can check the score difference
          // between the leading and the sub-leading
          auto leadingChi2 = globalTracksVector[0].matchChi2;
          auto subleadingChi2 = globalTracksVector[1].matchChi2;
          chi2Gap = subleadingChi2 - leadingChi2;
        }

        for (const auto& candidate : globalTracksVector) {
          double dp = candidate.mchTrackProp.getP() - candidate.mftTrackProp.getP();
          double dpt = candidate.mchTrackProp.getPt() - candidate.mftTrackProp.getPt();
          double dx = candidate.mchTrackProp.getX() - candidate.mftTrackProp.getX();
          double dy = candidate.mchTrackProp.getY() - candidate.mftTrackProp.getY();
          double dR = std::hypot(dx, dy);
          double dphi = candidate.mchTrackProp.getPhi() - candidate.mftTrackProp.getPhi();
          double dtanl = candidate.mchTrackProp.getTanl() - candidate.mftTrackProp.getTanl();
          double deta = candidate.mchTrackProp.getEta() - candidate.mftTrackProp.getEta();
          double detaPhi = std::hypot(deta, dphi);
          int matchType = static_cast<int>(candidate.matchType);
          int ranking = candidate.matchRanking - 1;
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hDeltaP)->Fill(dp, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hDeltaPt)->Fill(dpt, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hDeltaX)->Fill(dx, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hDeltaY)->Fill(dy, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hDeltaPhi)->Fill(dphi, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hDeltaTanl)->Fill(dtanl, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hDeltaEta)->Fill(deta, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hDeltaREtaPhi)->Fill(dR, detaPhi, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hRabs)->Fill(mchTrack.rAtAbsorberEnd(), logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);

          double ptError = std::sqrt((1. / candidate.mchTrackProp.getSigma2InvQPt()) + (1. / candidate.mftTrackProp.getSigma2InvQPt()));
          double pullPt = (ptError > 0) ? dpt / ptError : 1.e6;
          double xError = std::sqrt(candidate.mchTrackProp.getSigma2X() + candidate.mftTrackProp.getSigma2X());
          double pullX = (xError > 0) ? dx / xError : 1.e6;
          double yError = std::sqrt(candidate.mchTrackProp.getSigma2Y() + candidate.mftTrackProp.getSigma2Y());
          double pullY = (yError > 0) ? dy / yError : 1.e6;
          double pullR = std::hypot(pullX, pullY);
          double phiError = std::sqrt(candidate.mchTrackProp.getSigma2Phi() + candidate.mftTrackProp.getSigma2Phi());
          double pullPhi = (phiError > 0) ? dphi / phiError : 1.e6;
          double tanlError = std::sqrt(candidate.mchTrackProp.getSigma2Tanl() + candidate.mftTrackProp.getSigma2Tanl());
          double pullTanl = (tanlError > 0) ? dtanl / tanlError : 1.e6;
          double pullTheta = std::hypot(pullPhi, pullTanl);
          double pullTot = std::hypot(pullR, pullTheta);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hPullPt)->Fill(pullPt, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hPullX)->Fill(pullX, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hPullY)->Fill(pullY, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hPullR)->Fill(pullR, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hPullPhi)->Fill(pullPhi, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hPullTanl)->Fill(pullTanl, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
          std::get<std::shared_ptr<THnSparse>>(plotter->fMatchFeaturesGoodMCH->hPullTot)->Fill(pullTot, logp, candidate.matchChi2, chi2Gap, ranking, matchType, isTagged, resonanceId);
        }
      }

      if (trueMatchIndex == 0) {
        // missed matches
        if (!isPairedMCH) {
          // the MCH track does not have a corresponding MFT track for matching
          if (mchTrack.has_mcParticle()) {
            // the MCH track is not fake
            std::get<std::shared_ptr<TH1>>(plotter->fMissedMatches)->Fill(0);
            if (isGoodMCH) {
              std::get<std::shared_ptr<TH1>>(plotter->fMissedMatchesGoodMCH)->Fill(0);
            }
          } else {
            // the MCH track is fake
            std::get<std::shared_ptr<TH1>>(plotter->fMissedMatches)->Fill(1);
            if (isGoodMCH) {
              std::get<std::shared_ptr<TH1>>(plotter->fMissedMatchesGoodMCH)->Fill(1);
            }
          }
        } else {
          // the correct match is not among the stored candidates
          std::get<std::shared_ptr<TH1>>(plotter->fMissedMatches)->Fill(2);
          if (isGoodMCH) {
            std::get<std::shared_ptr<TH1>>(plotter->fMissedMatchesGoodMCH)->Fill(2);
          }
        }
      }

      if (globalTracksVector.size() > 1 && trueMatchIndex > 0) {
        // we have a matchable pair with at least two candidates, so we can check the score difference
        // between the leading and the sub-leading
        auto leadingScore = globalTracksVector[0].matchScore;
        auto subleadingScore = globalTracksVector[1].matchScore;
        if (trueMatchIndex == 1) {
          std::get<std::shared_ptr<TH1>>(plotter->fScoreGapLeadingTrueMatches)->Fill(leadingScore - subleadingScore);
        } else {
          std::get<std::shared_ptr<TH1>>(plotter->fScoreGapNonLeadingTrueMatches)->Fill(leadingScore - subleadingScore);
        }
      }

      if (trueMatchIndex == 0) {
        // missed matches
        std::get<std::shared_ptr<TH1>>(plotter->fDecayRankingMissedMatches)->Fill(decayRanking);
      } else if (trueMatchIndex == 1) {
        // good matches
        std::get<std::shared_ptr<TH1>>(plotter->fDecayRankingGoodMatches)->Fill(decayRanking);
      } else {
        // non-leading matches
        std::get<std::shared_ptr<TH1>>(plotter->fDecayRankingNonLeadingMatches)->Fill(decayRanking);
      }
    }

    // ====================================
    // Matching properties

    for (const auto& [mchIndex, globalTracksVector] : matchingCandidates) {
      if (globalTracksVector.size() < 1)
        continue;

      // get the standalone MCH track
      auto const& mchTrack = muonTracks.rawIteratorAt(mchIndex);

      // skip global muon tracks that do not pass the MCH and MFT quality cuts
      if (!isGoodGlobalMuon(mchTrack, collision))
        continue;

      double mchMom = mchTrack.p();
      double mchPt = mchTrack.pt();

      // matching score analysis
      for (const auto& candidate : globalTracksVector) {
        int matchType = static_cast<int>(candidate.matchType);
        std::get<std::shared_ptr<TH1>>(plotter->fMatchType)->Fill(matchType);
        std::get<std::shared_ptr<TH2>>(plotter->fMatchTypeVsP)->Fill(mchMom, matchType);
        std::get<std::shared_ptr<TH2>>(plotter->fMatchTypeVsPt)->Fill(mchPt, matchType);

        std::get<std::shared_ptr<TH2>>(plotter->fMatchChi2VsType)->Fill(matchType, candidate.matchChi2);
        std::get<std::shared_ptr<TH3>>(plotter->fMatchChi2VsTypeVsP)->Fill(mchMom, matchType, candidate.matchChi2);
        std::get<std::shared_ptr<TH3>>(plotter->fMatchChi2VsTypeVsPt)->Fill(mchPt, matchType, candidate.matchChi2);

        std::get<std::shared_ptr<TH2>>(plotter->fMatchScoreVsType)->Fill(matchType, candidate.matchScore);
        std::get<std::shared_ptr<TH3>>(plotter->fMatchScoreVsTypeVsP)->Fill(mchMom, matchType, candidate.matchScore);
        std::get<std::shared_ptr<TH3>>(plotter->fMatchScoreVsTypeVsPt)->Fill(mchPt, matchType, candidate.matchScore);
      }
    }

    for (const auto& [mchIndex, globalTracksVector] : matchingCandidates) {
      if (globalTracksVector.size() < 1)
        continue;

      int trueMatchIndex = getTrueMatchIndex(globalTracksVector, matchablePairs);

      // loop over candidates
      int candidateIndex = 1;
      for (const auto& candidate : globalTracksVector) {
        float matchScore = candidate.matchScore;
        float matchChi2 = candidate.matchChi2;

        float matchChi2Prod = candidate.matchChi2Prod;
        float matchScoreProd = candidate.matchScoreProd;

        std::get<std::shared_ptr<TH2>>(plotter->fMatchScoreVsProd)->Fill(matchScoreProd, matchScore);
        std::get<std::shared_ptr<TH2>>(plotter->fMatchChi2VsProd)->Fill(matchChi2Prod, matchChi2);

        if (candidateIndex == trueMatchIndex) {
          std::get<std::shared_ptr<TH2>>(plotter->fTrueMatchScoreVsProd)->Fill(matchScoreProd, matchScore);
          std::get<std::shared_ptr<TH2>>(plotter->fTrueMatchChi2VsProd)->Fill(matchChi2Prod, matchChi2);
        }

        candidateIndex += 1;
      }
    }

    // ====================================
    // Matching purity
    for (const auto& [mchIndex, globalTracksVector] : matchingCandidates) {
      if (globalTracksVector.size() < 1)
        continue;

      // get the standalone MCH and MFT tracks
      auto const& mchTrack = muonTracks.rawIteratorAt(mchIndex);

      // skip global muon tracks that do not pass the MCH and MFT quality cuts
      if (!isGoodGlobalMuon(mchTrack, collision))
        continue;

      // skip  candidates that do not pass the matching quality cuts
      if (!isGoodGlobalMatching(globalTracksVector[0], matchingScoreCut))
        continue;

      // match type
      int matchType = globalTracksVector[0].matchType;

      // check if the matching candidate is a true one
      bool isTrueMatch = isTrueGlobalMatching(globalTracksVector[0], matchablePairs);

      int mftMult = -1;
      const auto& trackInfoIt = mMchTrackInfos.find(mchIndex);
      if (trackInfoIt != mMchTrackInfos.end()) {
        mftMult = trackInfoIt->second.compatMftTracks.size();
      }

      // fill matching purity plots
      plotter->fMatchingPurityPlotter->fill(mchTrack, matchType, mftMult, isTrueMatch);
    }

    // ====================================
    // Matching efficiencies

    // outer loop on matchable pairs
    for (const auto& [matchableMchIndex, matchableMftIndex] : matchablePairs) {
      // get the standalone MCH track
      auto const& mchTrack = muonTracks.rawIteratorAt(matchableMchIndex);

      // skip  track pairs that do not pass the MCH and MFT quality cuts
      // we only consider matchable pairs that fulfill the track quality requirements
      if (!isGoodGlobalMuon(mchTrack, collision))
        continue;

      bool goodMatchFound = false;
      bool isTrueMatch = false;
      int matchType = -1;

      // check if we have some matching candidates for the current matchable MCH track
      if (matchingCandidates.count(matchableMchIndex) > 0) {
        const auto& globalTracksVector = matchingCandidates.at(static_cast<int64_t>(matchableMchIndex));
        if (!globalTracksVector.empty()) {
          // get the standalone MFT track index
          auto mftIndex = globalTracksVector[0].mftTrackId;

          goodMatchFound = isGoodGlobalMatching(globalTracksVector[0], matchingScoreCut);
          isTrueMatch = (mftIndex == matchableMftIndex);
          matchType = globalTracksVector[0].matchType;
        } else {
          LOGF(warning, "Matching candidates vector is empty!");
        }
      }

      if (cfgQaMatchingAodDebug > 0 && goodMatchFound && isTrueMatch) {
        LOGF(info,
             "[good&true] mchId=%lld trackType=%d p=%.3f pt=%.3f eta=%.3f phi=%.3f",
             static_cast<int64_t>(mchTrack.globalIndex()),
             static_cast<int>(mchTrack.trackType()),
             mchTrack.p(),
             mchTrack.pt(),
             mchTrack.eta(),
             mchTrack.phi());
      }

      int mftMult = -1;
      const auto& trackInfoIt = mMchTrackInfos.find(matchableMchIndex);
      if (trackInfoIt != mMchTrackInfos.end()) {
        mftMult = trackInfoIt->second.compatMftTracks.size();
      }

      // fill matching efficiency plots
      plotter->fPairingEfficiencyPlotter->fill(mchTrack, matchType, mftMult, goodMatchFound);
      plotter->fMatchingEfficiencyPlotter->fill(mchTrack, matchType, mftMult, (goodMatchFound && isTrueMatch));
      plotter->fFakeMatchingEfficiencyPlotter->fill(mchTrack, matchType, mftMult, (goodMatchFound && !isTrueMatch));
    }
  }

  template <class C, class TMUON, class TMFT>
  void fillDimuonPlots(const CollisionInfo& collisionInfo,
                       C const& collisions,
                       TMUON const& muonTracks,
                       TMFT const& mftTracks)
  {
    if (!configAnalysis.cfgEnableDiMuonPlots) {
      return;
    }

    std::vector<MuonPair> muonPairs;
    std::vector<GlobalMuonPair> globalMuonPairs;

    getMuonPairs(collisionInfo, muonPairs, globalMuonPairs);

    for (const auto& [muon1, muon2] : muonPairs) {
      auto const& collision = collisions.rawIteratorAt(muon1.first);

      auto mchIndex1 = muon1.second;
      auto mchIndex2 = muon2.second;
      auto const& muonTrack1 = muonTracks.rawIteratorAt(mchIndex1);
      auto const& muonTrack2 = muonTracks.rawIteratorAt(mchIndex2);
      int sign1 = muonTrack1.sign();
      int sign2 = muonTrack2.sign();

      // only consider opposite-sign pairs
      if ((sign1 * sign2) >= 0)
        continue;

      bool goodMuonTracks = (isGoodMuon(muonTrack1, collision) && isGoodMuon(muonTrack2, collision));

      if (goodMuonTracks) {
        double mass = getMuMuInvariantMass(propagateToVertexMch(muonTrack1, collision),
                                           propagateToVertexMch(muonTrack2, collision));
        registryDimuon.get<THnSparse>(HIST("dimuon/invariantMass_MuonKine_MuonCuts"))->Fill(mass, 0, 0);
      }
    }

    for (const auto& [muon1, muon2] : globalMuonPairs) {
      auto& candidates1 = muon1.second;
      auto& candidates2 = muon2.second;

      auto const& collision = collisions.rawIteratorAt(muon1.first);

      auto const& muonTrack1 = muonTracks.rawIteratorAt(candidates1[0].globalTrackId);
      auto const& muonTrack2 = muonTracks.rawIteratorAt(candidates2[0].globalTrackId);
      auto const& mchTrack1 = muonTracks.rawIteratorAt(candidates1[0].muonTrackId);
      auto const& mchTrack2 = muonTracks.rawIteratorAt(candidates2[0].muonTrackId);
      auto const& mftTrack1 = mftTracks.rawIteratorAt(candidates1[0].mftTrackId);
      auto const& mftTrack2 = mftTracks.rawIteratorAt(candidates2[0].mftTrackId);
      int sign1 = mchTrack1.sign();
      int sign2 = mchTrack2.sign();

      // only consider opposite-sign pairs
      if ((sign1 * sign2) >= 0)
        continue;

      bool goodGlobalMuonTracks = (isGoodGlobalMuon(mchTrack1, collision) && isGoodGlobalMuon(mchTrack2, collision));
      if (!goodGlobalMuonTracks) {
        continue;
      }

      bool goodGlobalMuonMatches = (isGoodGlobalMatching(candidates1[0]) && isGoodGlobalMatching(candidates2[0]));

      auto mchTrack1AtVertex = propagateToVertexMch(mchTrack1, collision);
      auto mchTrack2AtVertex = propagateToVertexMch(mchTrack2, collision);
      double massMCH = getMuMuInvariantMass(propagateToVertexMch(mchTrack1, collision),
                                            propagateToVertexMch(mchTrack2, collision));
      auto muonTrack1AtVertex = propagateToVertexMft(mftTrack1, mchTrack1, collision);
      auto muonTrack2AtVertex = propagateToVertexMft(mftTrack2, mchTrack2, collision);
      double massRescaledKine = getMuMuInvariantMass(propagateToVertexMft(mftTrack1, mchTrack1, collision),
                                                     propagateToVertexMft(mftTrack2, mchTrack2, collision));
      double massGlobalKine = getMuMuInvariantMass(propagateToVertexMft(muonTrack1, collision),
                                                   propagateToVertexMft(muonTrack2, collision));
      registryDimuon.get<THnSparse>(HIST("dimuon/invariantMass_MuonKine_GlobalMuonCuts"))->Fill(massMCH, 0, 0);
      registryDimuon.get<THnSparse>(HIST("dimuon/invariantMass_ScaledMftKine_GlobalMuonCuts"))->Fill(massRescaledKine, 0, 0);
      registryDimuon.get<THnSparse>(HIST("dimuon/invariantMass_GlobalKine_GlobalMuonCuts"))->Fill(massGlobalKine, 0, 0);

      if (goodGlobalMuonMatches) {
        registryDimuon.get<THnSparse>(HIST("dimuon/invariantMass_MuonKine_GlobalMuonCuts_GoodMatches"))->Fill(massMCH, 0, 0);
        registryDimuon.get<THnSparse>(HIST("dimuon/invariantMass_ScaledMftKine_GlobalMuonCuts_GoodMatches"))->Fill(massRescaledKine, 0, 0);
        registryDimuon.get<THnSparse>(HIST("dimuon/invariantMass_GlobalKine_GlobalMuonCuts_GoodMatches"))->Fill(massGlobalKine, 0, 0);

        double mchMuMuAngle = getMuMuAngle(mchTrack1AtVertex, mchTrack2AtVertex);
        double muonMuMuAngle = getMuMuAngle(muonTrack1AtVertex, muonTrack2AtVertex);
        registryDimuon.get<THnSparse>(HIST("dimuon/angle_GlobalMuonCuts"))->Fill(muonMuMuAngle - mchMuMuAngle, muonMuMuAngle, getMuMu4Momentum(mchTrack1AtVertex, mchTrack2AtVertex).P());
      }
    }
  }

  template <class C, class TMUON, class TMFT>
  void fillDimuonPlotsMc(const CollisionInfo& collisionInfo,
                         C const& collisions,
                         TMUON const& muonTracks,
                         TMFT const& mftTracks)
  {
    if (!configAnalysis.cfgEnableDiMuonPlots) {
      return;
    }

    std::vector<MuonPair> muonPairs;
    std::vector<GlobalMuonPair> globalMuonPairs;

    getMuonPairs(collisionInfo, muonPairs, globalMuonPairs);

    for (const auto& [muon1, muon2] : muonPairs) {
      auto const& collision = collisions.rawIteratorAt(muon1.first);

      auto mchIndex1 = muon1.second;
      auto mchIndex2 = muon2.second;
      auto const& muonTrack1 = muonTracks.rawIteratorAt(mchIndex1);
      auto const& muonTrack2 = muonTracks.rawIteratorAt(mchIndex2);
      int sign1 = muonTrack1.sign();
      int sign2 = muonTrack2.sign();

      // get the mother resonance, if existing
      int resonanceId = getMotherParticleId(muonTrack1, muonTrack2);

      // only consider opposite-sign pairs
      if ((sign1 * sign2) >= 0)
        continue;

      bool goodMuonTracks = (isGoodMuon(muonTrack1, collision) && isGoodMuon(muonTrack2, collision));

      if (goodMuonTracks) {
        double mass = getMuMuInvariantMass(propagateToVertexMch(muonTrack1, collision),
                                           propagateToVertexMch(muonTrack2, collision));
        registryDimuon.get<THnSparse>(HIST("dimuon/invariantMass_MuonKine_MuonCuts"))->Fill(mass, 0, resonanceId);
      }
    }

    for (const auto& [muon1, muon2] : globalMuonPairs) {
      auto& candidates1 = muon1.second;
      auto& candidates2 = muon2.second;

      auto const& collision = collisions.rawIteratorAt(muon1.first);

      auto const& muonTrack1 = muonTracks.rawIteratorAt(candidates1[0].globalTrackId);
      auto const& muonTrack2 = muonTracks.rawIteratorAt(candidates2[0].globalTrackId);
      auto const& mchTrack1 = muonTracks.rawIteratorAt(candidates1[0].muonTrackId);
      auto const& mchTrack2 = muonTracks.rawIteratorAt(candidates2[0].muonTrackId);
      auto const& mftTrack1 = mftTracks.rawIteratorAt(candidates1[0].mftTrackId);
      auto const& mftTrack2 = mftTracks.rawIteratorAt(candidates2[0].mftTrackId);
      int sign1 = mchTrack1.sign();
      int sign2 = mchTrack2.sign();

      // only consider opposite-sign pairs
      if ((sign1 * sign2) >= 0)
        continue;

      double p1 = mchTrack1.p();
      double p2 = mchTrack2.p();
      int matchType = 0;
      if (p1 >= p2) {
        matchType = candidates1[0].matchType * 10 + candidates2[0].matchType + 1;
      } else {
        matchType = candidates2[0].matchType * 10 + candidates1[0].matchType + 1;
      }

      bool goodGlobalMuonTracks = (isGoodGlobalMuon(mchTrack1, collision) && isGoodGlobalMuon(mchTrack2, collision));
      if (!goodGlobalMuonTracks) {
        continue;
      }

      bool goodGlobalMuonMatches = (isGoodGlobalMatching(candidates1[0]) && isGoodGlobalMatching(candidates2[0]));

      // get the mother resonance, if existing
      int resonanceId = getMotherParticleId(mchTrack1, mchTrack2);

      // determine wether the mother resonance is prompt or non-prompt
      int promptNonPrompt = -1;
      auto motherParticles1 = getMotherParticles(mchTrack1);
      auto motherParticles2 = getMotherParticles(mchTrack2);
      if (resonanceId > 0) {
        if (motherParticles1.size() <= 3 && motherParticles2.size() <= 3) {
          promptNonPrompt = 0;
        } else {
          promptNonPrompt = 1;
        }
      }

      // determine the type of decay chain that produced the muon pair:
      int motherType = -1;
      if (promptNonPrompt == 1) {
        motherType = 0; // unknown
        // get PDG code of first particle from collision
        auto code = (motherParticles1[motherParticles1.size() - 2].first % 1000);
        if (code >= 411 && code <= 435) {
          motherType = 1; // charmed mesons
        }
        if (code >= 511 && code <= 545) {
          motherType = 2; // bottom mesons
        }
        if (code >= 441 && code <= 445) {
          motherType = 3; // ccbar mesons
        }
        if (code >= 551 && code <= 557) {
          motherType = 4; // bbbar mesons
        }
      }

      int correctMatch = 0;
      if (candidates2[0].matchType == 0) {
        correctMatch += 1;
      }
      if (candidates1[0].matchType == 0) {
        correctMatch += 2;
      }

      int correctCollision = 0;
      int mcCollisionId = collision.mcCollisionId();
      int mcCollisionId1 = -1;
      if (mchTrack1.has_mcParticle()) {
        const auto& mcParticle = mchTrack1.mcParticle();
        mcCollisionId1 = mcParticle.mcCollisionId();
      }
      int mcCollisionId2 = -1;
      if (mchTrack2.has_mcParticle()) {
        const auto& mcParticle = mchTrack2.mcParticle();
        mcCollisionId2 = mcParticle.mcCollisionId();
      }
      if (mcCollisionId2 == mcCollisionId) {
        correctCollision += 1;
      }
      if (mcCollisionId1 == mcCollisionId) {
        correctCollision += 2;
      }

      auto mchTrack1AtVertex = propagateToVertexMch(mchTrack1, collision);
      auto mchTrack2AtVertex = propagateToVertexMch(mchTrack2, collision);
      double massMCH = getMuMuInvariantMass(mchTrack1AtVertex, mchTrack2AtVertex);
      auto muonTrack1AtVertex = propagateToVertexMft(mftTrack1, mchTrack1, collision);
      auto muonTrack2AtVertex = propagateToVertexMft(mftTrack2, mchTrack2, collision);
      double massRescaledKine = getMuMuInvariantMass(muonTrack1AtVertex, muonTrack2AtVertex);
      double massGlobalKine = getMuMuInvariantMass(propagateToVertexMft(muonTrack1, collision),
                                                   propagateToVertexMft(muonTrack2, collision));

      registryDimuon.get<THnSparse>(HIST("dimuon/invariantMass_MuonKine_GlobalMuonCuts"))->Fill(massMCH, matchType, resonanceId);
      registryDimuon.get<THnSparse>(HIST("dimuon/invariantMass_ScaledMftKine_GlobalMuonCuts"))->Fill(massRescaledKine, matchType, resonanceId);
      registryDimuon.get<THnSparse>(HIST("dimuon/invariantMass_GlobalKine_GlobalMuonCuts"))->Fill(massGlobalKine, matchType, resonanceId);

      if (goodGlobalMuonMatches) {
        registryDimuon.get<THnSparse>(HIST("dimuon/invariantMass_MuonKine_GlobalMuonCuts_GoodMatches"))->Fill(massMCH, matchType, resonanceId);
        registryDimuon.get<THnSparse>(HIST("dimuon/invariantMass_ScaledMftKine_GlobalMuonCuts_GoodMatches"))->Fill(massRescaledKine, matchType, resonanceId);
        registryDimuon.get<THnSparse>(HIST("dimuon/invariantMass_GlobalKine_GlobalMuonCuts_GoodMatches"))->Fill(massGlobalKine, matchType, resonanceId);

        double mchMuMuAngle = getMuMuAngle(mchTrack1AtVertex, mchTrack2AtVertex);
        double muonMuMuAngle = getMuMuAngle(muonTrack1AtVertex, muonTrack2AtVertex);
        registryDimuon.get<THnSparse>(HIST("dimuon/angle_GlobalMuonCuts"))->Fill(muonMuMuAngle - mchMuMuAngle, muonMuMuAngle, getMuMu4Momentum(mchTrack1AtVertex, mchTrack2AtVertex).P());
      }

      // decay length plots
      if (configAnalysis.cfgEnableDecayLengthPlots) {
        // compute the speudo-proper decay length for this global muon pair
        double tauz = 1.e6;
        auto decayLength = getMuMuDecayLength(muonTrack1AtVertex, muonTrack2AtVertex, collision);
        if (decayLength) {
          auto v12 = getMuMu4Momentum(muonTrack1AtVertex, muonTrack2AtVertex);
          tauz = 299792458.e-7 * 10. * decayLength->second * v12.M() / (TMath::Abs(v12.Pz()) * o2::constants::physics::LightSpeedCm2NS);
        }

        registryDimuon.get<THnSparse>(HIST("dimuon/tauz_ScaledMftKine_GlobalMuonCuts"))->Fill(tauz, matchType, resonanceId, promptNonPrompt, motherType, correctMatch, correctCollision);

        if (goodGlobalMuonMatches) {
          registryDimuon.get<THnSparse>(HIST("dimuon/tauz_ScaledMftKine_GlobalMuonCuts_GoodMatches"))->Fill(tauz, matchType, resonanceId, promptNonPrompt, motherType, correctMatch, correctCollision);
        }
      }
    }
  }

  template <bool isMC, class C, class TMUON, class TMFT, class CMFT>
  void runChi2Matching(C const& collisions,
                       TMUON const& muonTracks,
                       TMFT const& mftTracks,
                       CMFT const& mftCovs,
                       const std::string& funcName,
                       float matchingPlaneZ,
                       int extrapMethod,
                       const std::vector<std::pair<int64_t, int64_t>>& matchablePairs,
                       const MatchingCandidates& matchingCandidates,
                       MatchingCandidates& newMatchingCandidates)
  {
    newMatchingCandidates.clear();

    if (funcName == "prod") {
      newMatchingCandidates = matchingCandidates;
      return;
    }

    if (mMatchingFunctionMap.count(funcName) < 1)
      return;
    auto matchingFunc = mMatchingFunctionMap.at(funcName);

    for (const auto& [mchIndex, globalTracksVector] : matchingCandidates) {
      // get the MCH standalone track
      auto const& mchTrack = muonTracks.rawIteratorAt(mchIndex);

      for (const auto& candidate : globalTracksVector) {
        auto const& muonTrack = muonTracks.rawIteratorAt(candidate.globalTrackId);
        if (!muonTrack.has_collision())
          continue;

        auto collision = collisions.rawIteratorAt(muonTrack.collisionId());

        // get the MFT standalone track
        auto const& mftTrack = muonTrack.template matchMFTTrack_as<TMFT>();
        if (mftTrackCovs.count(mftTrack.globalIndex()) < 1) {
          continue;
        }
        auto const& mftTrackCov = mftCovs.rawIteratorAt(mftTrackCovs[mftTrack.globalIndex()]);

        // get tracks parameters in O2 format
        auto mftTrackProp = fwdToTrackPar(mftTrack, mftTrackCov);
        auto mchTrackProp = fwdToTrackPar(mchTrack, mchTrack);

        if (matchingPlaneZ < 0.) {
          mftTrackProp = propagateToMatchingPlaneMft(mchTrack, mftTrack, mftTrackCov, collision, matchingPlaneZ, extrapMethod);
          mchTrackProp = propagateToMatchingPlaneMch(mchTrack, mftTrack, mftTrackCov, collision, matchingPlaneZ, extrapMethod);
        }

        // run the chi2 matching function
        auto matchResult = matchingFunc(mchTrackProp, mftTrackProp);
        float matchChi2 = std::get<0>(matchResult) / std::get<1>(matchResult);
        float matchScore = chi2ToScore(std::get<0>(matchResult), std::get<1>(matchResult), 10.f * std::get<1>(matchResult));
        float matchChi2Prod = muonTrack.chi2MatchMCHMFT() / 5.f;
        float matchScoreProd = chi2ToScore(muonTrack.chi2MatchMCHMFT(), 5, 50.f);

        // check if a vector of global muon candidates is already available for the current MCH index
        // if not, initialize a new one and add the current global muon track
        auto matchingCandidateIterator = newMatchingCandidates.find(mchIndex);
        if (matchingCandidateIterator != newMatchingCandidates.end()) {
          matchingCandidateIterator->second.emplace_back(MatchingCandidate{
            muonTrack.collisionId(),
            candidate.globalTrackId,
            mchIndex,
            mftTrack.globalIndex(),
            candidate.trackType,
            static_cast<const o2::track::TrackParCovFwd&>(mftTrackProp),
            static_cast<const o2::track::TrackParCovFwd&>(mchTrackProp),
            matchScore,
            matchChi2,
            -1,
            matchScoreProd,
            matchChi2Prod,
            kMatchTypeUndefined});
        } else {
          newMatchingCandidates[mchIndex].emplace_back(MatchingCandidate{
            muonTrack.collisionId(),
            candidate.globalTrackId,
            mchIndex,
            mftTrack.globalIndex(),
            candidate.trackType,
            static_cast<const o2::track::TrackParCovFwd&>(mftTrackProp),
            static_cast<const o2::track::TrackParCovFwd&>(mchTrackProp),
            matchScore,
            matchChi2,
            -1,
            matchScoreProd,
            matchChi2Prod,
            kMatchTypeUndefined});
        }
      }
    }

    // sort the vectors of matching candidates in ascending order based on the matching chi2 value
    auto compareMatchingChi2 = [](const MatchingCandidate& track1, const MatchingCandidate& track2) -> bool {
      return (track1.matchChi2 < track2.matchChi2);
    };

    for (auto& [mchIndex, globalTracksVector] : newMatchingCandidates) { // o2-linter: disable=const-ref-in-for-loop (object is modified in loop)
      std::sort(globalTracksVector.begin(), globalTracksVector.end(), compareMatchingChi2);

      int ranking = 1;
      for (auto& candidate : globalTracksVector) { // o2-linter: disable=const-ref-in-for-loop (object is modified in loop)
        candidate.matchRanking = ranking;
        if constexpr (isMC) {
          candidate.matchType = getMatchType(candidate, muonTracks, mftTracks, matchablePairs, ranking);
        } else {
          candidate.matchType = kMatchTypeUndefined;
        }
        ranking += 1;
      }
    }
  }

  template <bool isMC, class C, class TMUON, class TMFT, class CMFT>
  void runChi2Matching(C const& collisions,
                       TMUON const& muonTracks,
                       TMFT const& mftTracks,
                       CMFT const& mftCovs,
                       const std::string& label,
                       const std::vector<std::pair<int64_t, int64_t>>& matchablePairs,
                       const MatchingCandidates& matchingCandidates,
                       MatchingCandidates& newMatchingCandidates)
  {
    newMatchingCandidates.clear();

    auto funcIter = matchingChi2Functions.find(label);
    if (funcIter == matchingChi2Functions.end())
      return;

    auto funcName = funcIter->second;

    if (funcName == "prod") {
      newMatchingCandidates = matchingCandidates;
      return;
    }

    if (mMatchingFunctionMap.count(funcName) < 1)
      return;

    // extrapolation parameters
    auto matchingPlaneZ = matchingPlanesZ[label];
    auto extrapMethod = matchingExtrapMethod[label];

    runChi2Matching<isMC>(collisions, muonTracks, mftTracks, mftCovs, funcName, matchingPlaneZ, extrapMethod, matchablePairs, matchingCandidates, newMatchingCandidates);
  }

  template <bool isMC, class C, class TMUON, class TMFT, class CMFT>
  void runMlMatching(C const& collisions,
                     TMUON const& muonTracks,
                     TMFT const& mftTracks,
                     CMFT const& mftCovs,
                     const std::string& label,
                     const std::vector<std::pair<int64_t, int64_t>>& matchablePairs,
                     const MatchingCandidates& matchingCandidates,
                     MatchingCandidates& newMatchingCandidates)
  {
    newMatchingCandidates.clear();
    auto mlIter = matchingMlResponses.find(label);
    if (mlIter == matchingMlResponses.end())
      return;

    auto& mlResponse = mlIter->second;
    for (const auto& [mchIndex, globalTracksVector] : matchingCandidates) {
      auto const& mchTrack = muonTracks.rawIteratorAt(mchIndex);
      for (const auto& candidate : globalTracksVector) {
        auto const& muonTrack = muonTracks.rawIteratorAt(candidate.globalTrackId);
        if (!muonTrack.has_collision())
          continue;

        auto collision = collisions.rawIteratorAt(muonTrack.collisionId());

        // get MFT standalone track
        auto const& mftTrack = muonTrack.template matchMFTTrack_as<TMFT>();
        if (mftTrackCovs.count(mftTrack.globalIndex()) < 1) {
          continue;
        }
        auto const& mftTrackCov = mftCovs.rawIteratorAt(mftTrackCovs[mftTrack.globalIndex()]);

        // get tracks parameters in O2 format
        auto mftTrackProp = fwdToTrackPar(mftTrack, mftTrackCov);
        auto mchTrackProp = fwdToTrackPar(mchTrack, mchTrack);
        auto mftTrackProp2 = mftTrackProp;
        auto mchTrackProp2 = mchTrackProp;
        auto matchingPlaneZ = matchingPlanesZ[label];
        auto matchingPlane2Z = matchingPlanes2Z[label];

        if (matchingPlaneZ < 0.) {
          mftTrackProp = propagateToZMft(mftTrackProp, matchingPlaneZ);
          mchTrackProp = propagateToZMch(mchTrackProp, matchingPlaneZ);
        }

        std::vector<float> inputML;
        // if a second matching plane is defined, propagate the tracks to that plane and call the 2-plane ML response function
        if (matchingPlane2Z < 0.f) {
          mftTrackProp2 = propagateToZMft(mftTrackProp, matchingPlane2Z);
          mchTrackProp2 = propagateToZMch(mchTrackProp, matchingPlane2Z);
          inputML = mlResponse.getInputFeatures(muonTrack, mftTrack, mchTrack, mftTrackProp, mchTrackProp, mftTrackProp2, mchTrackProp2, collision);
        } else {
          inputML = mlResponse.getInputFeatures(muonTrack, mftTrack, mchTrack, mftTrackProp, mchTrackProp, collision);
        }

        std::vector<float> output;
        mlResponse.isSelectedMl(inputML, 0, output);
        float matchScore = output[0];
        float matchScoreInv = (matchScore > 0) ? 1.0 / matchScore : std::numeric_limits<float>::max();
        float matchChi2 = matchScoreInv - 1.f;

        float matchChi2Prod{-1};
        float matchScoreProd{-1};
        getMatchChi2AndScore(muonTrack, matchChi2Prod, matchScoreProd);

        // check if a vector of global muon candidates is already available for the current MCH index
        // if not, initialize a new one and add the current global muon track
        auto matchingCandidateIterator = newMatchingCandidates.find(mchIndex);
        if (matchingCandidateIterator != newMatchingCandidates.end()) {
          matchingCandidateIterator->second.emplace_back(MatchingCandidate{
            muonTrack.collisionId(),
            candidate.globalTrackId,
            mchIndex,
            mftTrack.globalIndex(),
            candidate.trackType,
            static_cast<const o2::track::TrackParCovFwd&>(mftTrackProp),
            static_cast<const o2::track::TrackParCovFwd&>(mchTrackProp),
            matchScore,
            matchChi2,
            -1,
            matchScoreProd,
            matchChi2Prod,
            kMatchTypeUndefined});
        } else {
          newMatchingCandidates[mchIndex].emplace_back(MatchingCandidate{
            muonTrack.collisionId(),
            candidate.globalTrackId,
            mchIndex,
            mftTrack.globalIndex(),
            candidate.trackType,
            static_cast<const o2::track::TrackParCovFwd&>(mftTrackProp),
            static_cast<const o2::track::TrackParCovFwd&>(mchTrackProp),
            matchScore,
            matchChi2,
            -1,
            matchScoreProd,
            matchChi2Prod,
            kMatchTypeUndefined});
        }
      }
    }

    // sort the vectors of matching candidates in ascending order based on the matching score value
    auto compareMatchingScore = [](const MatchingCandidate& track1, const MatchingCandidate& track2) -> bool {
      return (track1.matchScore > track2.matchScore);
    };

    for (auto& [mchIndex, globalTracksVector] : newMatchingCandidates) { // o2-linter: disable=const-ref-in-for-loop (object is modified in loop)
      std::sort(globalTracksVector.begin(), globalTracksVector.end(), compareMatchingScore);

      int ranking = 1;
      for (auto& candidate : globalTracksVector) { // o2-linter: disable=const-ref-in-for-loop (object is modified in loop)
        candidate.matchRanking = ranking;
        if constexpr (isMC) {
          candidate.matchType = getMatchType(candidate, muonTracks, mftTracks, matchablePairs, ranking);
        } else {
          candidate.matchType = kMatchTypeUndefined;
        }
        ranking += 1;
      }
    }
  }

  template <bool isMC, class C, class TMUON, class TMFT, class CMFT>
  void processCollision(const CollisionInfo& collisionInfo,
                        C const& collisions,
                        TMUON const& muonTracks,
                        TMFT const& mftTracks,
                        CMFT const& mftCovs)
  {
    auto collision = collisions.rawIteratorAt(collisionInfo.index);

    std::vector<int64_t> taggedMuons;
    getTaggedMuons(collisionInfo, collisions, muonTracks, taggedMuons);

    const bool writeQaMatchingAod = shouldProcessCollision(collisionInfo, collision, muonTracks);
    int64_t savedEventId{-1};
    std::map<int64_t, int64_t> savedMchTrackIds;
    int debugCounter{0};
    if (writeQaMatchingAod) {
      fillQaMatchingAodEventForCollision(collisionInfo, collision, debugCounter);
      savedEventId = qaMatchingEvents.lastIndex();
      savedMchTrackIds = fillQaMatchingMchTracksForCollision(collision, muonTracks, taggedMuons, savedEventId, collisionInfo.reducedMchTrackIds);
    }

    registry.get<TH1>(HIST("tracksMultiplicityMFT"))->Fill(collisionInfo.mftTracks.size());
    registry.get<TH1>(HIST("tracksMultiplicityMCH"))->Fill(collisionInfo.mchTracks.size());

    for (const auto& mchIndex : collisionInfo.mchTracks) {
      auto const& mchTrack = muonTracks.rawIteratorAt(mchIndex);
      auto mchTrackAtVertex = VarManager::PropagateMuon(mchTrack, collision, VarManager::kToVertex);

      //  if (!isGoodMuon(mchTrack, collision)) {
      //    continue;
      //  }

      float mchEta = mchTrack.eta();
      float mchPt = mchTrack.pt();
      float mchP = mchTrack.p();
      float mchEtaAtVertex = mchTrackAtVertex.getEta();
      float mchPtAtVertex = mchTrackAtVertex.getPt();

      float zMftFront = o2::mft::constants::mft::LayerZCoordinate()[0];
      float zMftBack = o2::mft::constants::mft::LayerZCoordinate()[9];
      auto mchTrackAtMftFront = propagateToZMch(mchTrackAtVertex, zMftFront);
      auto mchTrackAtMftBack = propagateToZMch(mchTrackAtVertex, zMftBack);

      float rAtMftFront = std::hypot(mchTrackAtMftFront.getX(), mchTrackAtMftFront.getY());
      float rAtMftBack = std::hypot(mchTrackAtMftBack.getX(), mchTrackAtMftBack.getY());

      if (isMC) {
        registry.get<THnSparse>(HIST("matching/MC/muonTracksVsMchKine"))->Fill(mchEta, mchPt, collision.posZ());
        registry.get<THnSparse>(HIST("matching/MC/muonTracksVsMchKineAtVertex"))->Fill(mchEtaAtVertex, mchPtAtVertex, collision.posZ());
        registry.get<THnSparse>(HIST("matching/MC/muonTracksRadiusAtMftFront"))->Fill(rAtMftFront, collision.posZ(), mchP);
        registry.get<THnSparse>(HIST("matching/MC/muonTracksRadiusAtMftBack"))->Fill(rAtMftBack, collision.posZ(), mchP);
      } else {
        registry.get<THnSparse>(HIST("matching/muonTracksVsMchKine"))->Fill(mchEta, mchPt, collision.posZ());
        registry.get<THnSparse>(HIST("matching/muonTracksVsMchKineAtVertex"))->Fill(mchEtaAtVertex, mchPtAtVertex, collision.posZ());
        registry.get<THnSparse>(HIST("matching/muonTracksRadiusAtMftFront"))->Fill(rAtMftFront, collision.posZ(), mchP);
        registry.get<THnSparse>(HIST("matching/muonTracksRadiusAtMftBack"))->Fill(rAtMftBack, collision.posZ(), mchP);
      }

      if (isMC) {
        auto matchablePair = getMatchablePairForMch(mchIndex, collisionInfo.matchablePairs);
        if (!matchablePair) {
          continue;
        }
        auto const& mftTrack = mftTracks.rawIteratorAt(matchablePair.value().second);
        registry.get<THnSparse>(HIST("matching/MC/muonTracksPairedVsMchKine"))->Fill(mchEta, mchPt, collision.posZ(), mftTrack.nClusters());
        registry.get<THnSparse>(HIST("matching/MC/muonTracksPairedVsMchKineAtVertex"))->Fill(mchEtaAtVertex, mchPtAtVertex, collision.posZ(), mftTrack.nClusters());

        registry.get<THnSparse>(HIST("matching/MC/muonTracksRadiusPairedAtMftFront"))->Fill(rAtMftFront, collision.posZ(), mchP);
        registry.get<THnSparse>(HIST("matching/MC/muonTracksRadiusPairedAtMftBack"))->Fill(rAtMftBack, collision.posZ(), mchP);

        if (mftTrackCovs.count(mftTrack.globalIndex()) < 1) {
          continue;
        }
        auto const& mftTrackCov = mftCovs.rawIteratorAt(mftTrackCovs[mftTrack.globalIndex()]);

        // extrapolate the tracks to the matching plane
        auto mftTrackAtMftBack = propagateToZMft(fwdToTrackPar(mftTrack, mftTrackCov), zMftBack);

        registry.get<TH2>(HIST("matching/MC/pairedMCHTracksAtMFT"))->Fill(mchTrackAtMftBack.getX(), mchTrackAtMftBack.getY());
        registry.get<TH2>(HIST("matching/MC/pairedMFTTracksAtMFT"))->Fill(mftTrackAtMftBack.getX(), mftTrackAtMftBack.getY());
      }
    }

    int matchingMethodCounter{0};

    //-------------------------------
    // Chi2-based matching from production
    if (writeQaMatchingAod) {
      fillQaMatchingAodTablesForCollision(collision, muonTracks, mftTracks, collisionInfo.matchingCandidates, matchingMethodCounter, savedEventId, savedMchTrackIds, mftCovs);
    }
    if constexpr (isMC) {
      fillMatchingPlotsMc(collision, collisionInfo, muonTracks, mftTracks, taggedMuons, collisionInfo.matchingCandidates, collisionInfo.matchingCandidates, collisionInfo.matchablePairs, cfgMatchingChi2ScoreMftMchLow, fChi2MatchingPlotter.get(), false);
    } else {
      fillMatchingPlots(collision, muonTracks, taggedMuons, collisionInfo.matchingCandidates, fChi2MatchingPlotter.get());
    }

    //-------------------------------
    // Tagged muons
    MatchingCandidates taggedMatchingCandidates;
    for (const auto& [mchIndex, globalTracksVector] : collisionInfo.matchingCandidates) {
      if (std::find(taggedMuons.begin(), taggedMuons.end(), mchIndex) != taggedMuons.end()) {
        taggedMatchingCandidates[mchIndex] = globalTracksVector;
      }
    }
    if constexpr (isMC) {
      fillMatchingPlotsMc(collision, collisionInfo, muonTracks, mftTracks, taggedMuons, taggedMatchingCandidates, collisionInfo.matchingCandidates, collisionInfo.matchablePairs, cfgMatchingChi2ScoreMftMchLow, fTaggedMuonsMatchingPlotter.get());
    } else {
      fillMatchingPlots(collision, muonTracks, taggedMuons, taggedMatchingCandidates, fTaggedMuonsMatchingPlotter.get());
    }

    //-------------------------------
    // Custom chi2-based matching methods
    for (const auto& [label, func] : matchingChi2Functions) {
      MatchingCandidates matchingCandidates;
      runChi2Matching<isMC>(collisions, muonTracks, mftTracks, mftCovs, label, collisionInfo.matchablePairs, collisionInfo.matchingCandidates, matchingCandidates);

      auto* plotter = fMatchingPlotters.at(label).get();
      double matchingScoreCut = matchingScoreCuts.at(label);

      matchingMethodCounter += 1;
      if (writeQaMatchingAod) {
        fillQaMatchingAodTablesForCollision(collision, muonTracks, mftTracks, matchingCandidates, matchingMethodCounter, savedEventId, savedMchTrackIds, mftCovs);
      }
      if constexpr (isMC) {
        fillMatchingPlotsMc(collision, collisionInfo, muonTracks, mftTracks, taggedMuons, matchingCandidates, collisionInfo.matchingCandidates, collisionInfo.matchablePairs, matchingScoreCut, plotter, false);
      } else {
        fillMatchingPlots(collision, muonTracks, taggedMuons, matchingCandidates, plotter);
      }
    }

    //-------------------------------
    // Custom ML-based matching methods
    for (const auto& [label, mlResponse] : matchingMlResponses) {
      MatchingCandidates matchingCandidates;
      runMlMatching<isMC>(collisions, muonTracks, mftTracks, mftCovs, label, collisionInfo.matchablePairs, collisionInfo.matchingCandidates, matchingCandidates);

      auto* plotter = fMatchingPlotters.at(label).get();
      double matchingScoreCut = matchingScoreCuts.at(label);

      matchingMethodCounter += 1;
      if (writeQaMatchingAod) {
        fillQaMatchingAodTablesForCollision(collision, muonTracks, mftTracks, matchingCandidates, matchingMethodCounter, savedEventId, savedMchTrackIds, mftCovs);
      }
      if constexpr (isMC) {
        fillMatchingPlotsMc(collision, collisionInfo, muonTracks, mftTracks, taggedMuons, matchingCandidates, collisionInfo.matchingCandidates, collisionInfo.matchablePairs, matchingScoreCut, plotter);
      } else {
        fillMatchingPlots(collision, muonTracks, taggedMuons, matchingCandidates, plotter);
      }
    }

    //-------------------------------
    // Di-muon analysis
    if constexpr (isMC) {
      fillDimuonPlotsMc(collisionInfo, collisions, muonTracks, mftTracks);
    } else {
      fillDimuonPlots(collisionInfo, collisions, muonTracks, mftTracks);
    }
  }

  template <class TCOLLISION>
  bool acceptsUPCMode(TCOLLISION const& collision) const
  {
    const int upcModeFilter = cfgUPCMode.value;
    if (upcModeFilter != 0 && upcModeFilter != 1) {
      return true;
    }
    const bool upcMode = (collision.flags() & o2::dataformats::Vertex<o2::dataformats::TimeStamp<int>>::Flags::UPCMode) != 0;
    return static_cast<int>(upcMode) == upcModeFilter;
  }

  template <class TCOLLISION, class TMUON>
  bool shouldProcessCollision(const CollisionInfo& collisionInfo, TCOLLISION const& collision, TMUON const& muonTracks) const
  {
    if (collisionInfo.mchTracks.empty() || collisionInfo.mftTracks.empty() || !acceptsUPCMode(collision)) {
      return false;
    }
    if (cfgUPCMode.value == 1) {
      // The collection includes all associated MCH/MCH-MID rows before quality cuts.
      if (cfgUPCMchSelection.value == UpcMchInclusive) {
        return true; // Nonempty MCH and MFT collections were required above.
      }
      if (cfgUPCMchSelection.value == UpcMchSingle) {
        return collisionInfo.mchTracks.size() == 1;
      }
      if (cfgUPCMchSelection.value != UpcMchOppositeSignPair || collisionInfo.mchTracks.size() != 2) {
        return false;
      }
      const auto& first = muonTracks.rawIteratorAt(collisionInfo.mchTracks[0]);
      const auto& second = muonTracks.rawIteratorAt(collisionInfo.mchTracks[1]);
      return first.sign() * second.sign() < 0;
    }
    return true;
  }

  template <class TCOLLISION, class TMUON, class TMFT, class CMFT>
  void fillQaMatchingAodTablesForCollision(TCOLLISION const& collision,
                                           TMUON const& muonTracks,
                                           TMFT const& mftTracks,
                                           const MatchingCandidates& matchingCandidates,
                                           int8_t matchLabel,
                                           int32_t reducedEventId,
                                           std::map<int64_t, int64_t> reducedMchTrackIds,
                                           CMFT const& mftCovs)
  {
    for (const auto& [mchIndex, candidates] : matchingCandidates) {
      if (candidates.empty()) {
        continue;
      }

      const auto& mchTrack = muonTracks.rawIteratorAt(mchIndex);
      if (!isGoodGlobalMuon(mchTrack, collision)) {
        continue;
      }

      auto reducedMchTrackIdIt = reducedMchTrackIds.find(mchIndex);
      if (reducedMchTrackIdIt == reducedMchTrackIds.end()) {
        continue;
      }
      int64_t reducedMchTrackId = reducedMchTrackIdIt->second;

      for (const auto& candidate : candidates) {
        const auto& candidateTrack = muonTracks.rawIteratorAt(candidate.globalTrackId);
        const auto& mftTrack = mftTracks.rawIteratorAt(candidate.mftTrackId);
        if (mftTrackCovs.count(mftTrack.globalIndex()) < 1) {
          continue;
        }
        auto const& mftTrackCov = mftCovs.rawIteratorAt(mftTrackCovs[mftTrack.globalIndex()]);
        // propagate global forward track to vertex using momentum rescaling method
        auto candidateTrackAtVertex = propagateToVertexMft(mftTrack, mchTrack, collision);
        auto candidateTrackAtPlaneZ2 = propagateToZMft(mftTrack, mftTrackCov, o2::mft::constants::mft::LayerZCoordinate()[9]);
        qaMatchingCandidates(
          reducedEventId,
          reducedMchTrackId,
          matchLabel,
          static_cast<float>(candidateTrack.p()),
          static_cast<float>(candidateTrack.pt()),
          static_cast<float>(candidateTrack.eta()),
          static_cast<float>(candidateTrack.phi()),
          static_cast<float>(candidateTrack.signed1Pt()),
          static_cast<float>(candidateTrack.tgl()),
          static_cast<int8_t>(candidate.matchType),
          static_cast<float>(candidate.matchChi2),
          static_cast<float>(candidate.matchScore),
          static_cast<int32_t>(candidate.matchRanking),
          static_cast<float>(candidateTrackAtVertex.getX()),
          static_cast<float>(candidateTrackAtVertex.getY()),
          static_cast<float>(candidateTrackAtVertex.getZ()),
          static_cast<float>(candidateTrackAtPlaneZ2.getX()),
          static_cast<float>(candidateTrackAtPlaneZ2.getY()),
          static_cast<float>(candidateTrackAtPlaneZ2.getZ()),
          static_cast<float>(candidateTrackAtVertex.getPx()),
          static_cast<float>(candidateTrackAtVertex.getPy()),
          static_cast<float>(candidateTrackAtVertex.getPz()));
      }
    }
  }

  template <class TCOLLISION>
  void fillQaMatchingAodEventForCollision(const CollisionInfo& collisionInfo,
                                          TCOLLISION const& collision,
                                          int& debugCounter)
  {
    const bool upcMode = (collision.flags() & o2::dataformats::Vertex<o2::dataformats::TimeStamp<int>>::Flags::UPCMode) != 0;
    int32_t mftMultiplicity = static_cast<int32_t>(collisionInfo.mftTracks.size());
    qaMatchingEvents(
      mftMultiplicity,
      upcMode,
      static_cast<float>(collision.posX()),
      static_cast<float>(collision.posY()),
      static_cast<float>(collision.posZ()));

    if (cfgQaMatchingAodDebug > 0 && debugCounter < cfgQaMatchingAodDebug) {
      LOGF(info, "[AO2D] reducedEvent=%", qaMatchingEvents.lastIndex());
      debugCounter += 1;
    }
  }

  template <class TCOLLISION, class TMUON>
  std::map<int64_t, int64_t> fillQaMatchingMchTracksForCollision(TCOLLISION const& collision,
                                                                 TMUON const& muonTracks,
                                                                 const std::vector<int64_t>& taggedMuons,
                                                                 int32_t reducedEventId,
                                                                 const std::map<int64_t, int64_t>& reducedMchTrackIds)
  {
    std::map<int64_t, int64_t> savedMchTrackIds;
    std::vector<std::pair<int64_t, int64_t>> orderedMchIds;
    orderedMchIds.reserve(reducedMchTrackIds.size());
    for (const auto& [mchIndex, reducedMchTrackId] : reducedMchTrackIds) {
      orderedMchIds.emplace_back(reducedMchTrackId, mchIndex);
    }
    std::sort(orderedMchIds.begin(), orderedMchIds.end());

    for (const auto& [reducedMchTrackId, mchIndex] : orderedMchIds) {
      (void)reducedMchTrackId;
      auto const& mchTrack = muonTracks.rawIteratorAt(mchIndex);
      int mftMchMatchAttempts = 0;
      if (const auto& mchTrackInfoIt = mMchTrackInfos.find(mchIndex); mchTrackInfoIt != mMchTrackInfos.end()) {
        mftMchMatchAttempts = mchTrackInfoIt->second.compatMftTracks.size();
      }
      auto mchTrackAtVertex = VarManager::PropagateMuon(mchTrack, collision, VarManager::kToVertex);
      auto mchTrackAtPlaneZ2 = propagateToZMch(mchTrack, o2::mft::constants::mft::LayerZCoordinate()[9]);
      bool isTagged = false;
      if (std::find(taggedMuons.begin(), taggedMuons.end(), mchIndex) != taggedMuons.end()) {
        isTagged = true;
      }
      qaMatchingMCHTrack(
        reducedEventId,
        static_cast<int8_t>(mchTrack.trackType()),
        static_cast<float>(mchTrack.p()),
        static_cast<float>(mchTrack.pt()),
        static_cast<float>(mchTrack.eta()),
        static_cast<float>(mchTrack.phi()),
        static_cast<float>(mchTrack.signed1Pt()),
        static_cast<float>(mchTrack.tgl()),
        static_cast<int32_t>(mftMchMatchAttempts),
        isTagged,
        static_cast<float>(mchTrackAtVertex.getX()),
        static_cast<float>(mchTrackAtVertex.getY()),
        static_cast<float>(mchTrackAtVertex.getZ()),
        static_cast<float>(mchTrackAtPlaneZ2.getX()),
        static_cast<float>(mchTrackAtPlaneZ2.getY()),
        static_cast<float>(mchTrackAtPlaneZ2.getZ()),
        static_cast<float>(mchTrackAtVertex.getPx()),
        static_cast<float>(mchTrackAtVertex.getPy()),
        static_cast<float>(mchTrackAtVertex.getPz()));
      savedMchTrackIds[mchIndex] = qaMatchingMCHTrack.lastIndex();
    }
    return savedMchTrackIds;
  }

  void processQAMC(MyEventsMC const& collisions,
                   aod::BCsWithTimestamps const& bcs,
                   MyMuonsMC const& muonTracks,
                   MyMFTsMC const& mftTracks,
                   MyMFTCovariances const& mftCovs,
                   aod::McParticles const& /*mcParticles*/,
                   aod::McCollisions const& /*mcCollisions*/)
  {
    auto bc = bcs.begin();
    initCcdb(bc);

    for (const auto& muon : muonTracks) {
      registry.get<TH1>(HIST("nTracksPerType"))->Fill(static_cast<int>(muon.trackType()));
    }

    mftTrackCovs.clear();
    for (const auto& mftTrackCov : mftCovs) {
      mftTrackCovs[mftTrackCov.matchMFTTrackId()] = mftTrackCov.globalIndex();
    }

    fillCollisions<true>(collisions, bcs, muonTracks, mftTracks, mftCovs, fCollisionInfos);

    for (auto const& [collisionIndex, collisionInfo] : fCollisionInfos) {
      processCollision<true>(collisionInfo, collisions, muonTracks, mftTracks, mftCovs);
    }
  }

  PROCESS_SWITCH(QaMatching, processQAMC, "processQAMC", true);

  void processQA(MyEvents const& collisions,
                 aod::BCsWithTimestamps const& bcs,
                 MyMuons const& muonTracks,
                 MyMFTs const& mftTracks,
                 MyMFTCovariances const& mftCovs)
  {
    auto bc = bcs.begin();
    initCcdb(bc);

    for (const auto& muon : muonTracks) {
      registry.get<TH1>(HIST("nTracksPerType"))->Fill(static_cast<int>(muon.trackType()));
    }

    mftTrackCovs.clear();
    for (const auto& mftTrackCov : mftCovs) {
      mftTrackCovs[mftTrackCov.matchMFTTrackId()] = mftTrackCov.globalIndex();
    }

    fillCollisions<false>(collisions, bcs, muonTracks, mftTracks, mftCovs, fCollisionInfos);

    for (auto const& [collisionIndex, collisionInfo] : fCollisionInfos) {
      processCollision<false>(collisionInfo, collisions, muonTracks, mftTracks, mftCovs);
    }
  }

  PROCESS_SWITCH(QaMatching, processQA, "processQA", false);

  void processQAReAlign(MyEvents const& collisions,
                        aod::BCsWithTimestamps const& bcs,
                        MyMuonsReAlign const& muonTracks,
                        MyMFTs const& mftTracks,
                        MyMFTCovariances const& mftCovs)
  {
    auto bc = bcs.begin();
    initCcdb(bc);

    for (const auto& muon : muonTracks) {
      registry.get<TH1>(HIST("nTracksPerType"))->Fill(static_cast<int>(muon.trackType()));
    }

    mftTrackCovs.clear();
    for (const auto& mftTrackCov : mftCovs) {
      mftTrackCovs[mftTrackCov.matchMFTTrackId()] = mftTrackCov.globalIndex();
    }

    fillCollisions<false>(collisions, bcs, muonTracks, mftTracks, mftCovs, fCollisionInfos);

    for (auto const& [collisionIndex, collisionInfo] : fCollisionInfos) {
      processCollision<false>(collisionInfo, collisions, muonTracks, mftTracks, mftCovs);
    }
  }

  PROCESS_SWITCH(QaMatching, processQAReAlign, "processQAReAlign", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<QaMatching>(cfgc)};
};
