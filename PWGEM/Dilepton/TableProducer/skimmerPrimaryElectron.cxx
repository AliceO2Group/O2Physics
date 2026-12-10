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

/// \brief write relevant information about primary electrons.
/// \author daiki.sekihata@cern.ch

#include "PWGEM/Dilepton/DataModel/dileptonTables.h"
#include "PWGEM/Dilepton/Utils/MlResponseO2Track.h"
#include "PWGEM/Dilepton/Utils/PairUtilities.h"

#include "Common/Core/PID/PIDTOFParamService.h"
#include "Common/Core/TableHelper.h"
#include "Common/Core/trackUtilities.h"
#include "Common/DataModel/CollisionAssociationTables.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Tools/ML/MlResponse.h"

#include <CCDB/BasicCCDBManager.h>
#include <CCDB/CcdbApi.h>
#include <CommonConstants/PhysicsConstants.h>
#include <DataFormatsCalibration/MeanVertexObject.h>
#include <DataFormatsParameters/GRPMagField.h>
#include <DataFormatsParameters/GRPObject.h>
#include <DetectorsBase/MatLayerCylSet.h>
#include <DetectorsBase/Propagator.h>
#include <DetectorsVertexing/PVertexer.h>
#include <DetectorsVertexing/PVertexerParams.h>
#include <Framework/ASoAHelpers.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Array2D.h>
#include <Framework/Configurable.h>
#include <Framework/DataTypes.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>
#include <MathUtils/Utils.h>
#include <ReconstructionDataFormats/DCA.h>
#include <ReconstructionDataFormats/PID.h>
#include <ReconstructionDataFormats/Track.h>

#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>
#include <TH1.h>
#include <TMath.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include <math.h>

using namespace o2;
using namespace o2::soa;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::constants::physics;
using namespace o2::common::core;

using MyCollisions = soa::Join<aod::Collisions, aod::EvSels, aod::EMEvSels>;
using MyCollisionsWithSWT = soa::Join<MyCollisions, aod::EMSWTriggerBitsTMP>;

using MyTracks = soa::Join<aod::TracksIU, aod::TracksExtra, aod::TracksCovIU,
                           aod::pidTPCFullEl, aod::pidTPCFullMu, aod::pidTPCFullPi, aod::pidTPCFullKa, aod::pidTPCFullPr,
                           aod::pidTOFFullEl, /*aod::pidTOFFullMu,*/ aod::pidTOFFullPi, aod::pidTOFFullKa, aod::pidTOFFullPr, aod::pidTOFbeta, aod::TOFSignal, aod::TOFEvTime>;
using MyTrack = MyTracks::iterator;
using MyTracksMC = soa::Join<MyTracks, aod::McTrackLabels, aod::mcTPCTuneOnData>;
using MyTrackMC = MyTracksMC::iterator;

namespace o2::aod
{
namespace pwgem::dilepton::recalculatedtofpid
{
DECLARE_SOA_COLUMN(BetaRecalculated, betaRecalculated, float);
DECLARE_SOA_COLUMN(TOFNSigmaElRecalculated, tofNSigmaElRecalculated, float);
} // namespace pwgem::dilepton::recalculatedtofpid

DECLARE_SOA_TABLE(EMTOFNSigmas, "AOD", "EMTOFNSIGMA", // make std::map in your tasks later. // Don't store this table in the derived data.
                  o2::aod::emprimaryelectron::CollisionId, o2::aod::emprimaryelectron::TrackId,
                  o2::aod::pwgem::dilepton::recalculatedtofpid::BetaRecalculated, o2::aod::pwgem::dilepton::recalculatedtofpid::TOFNSigmaElRecalculated);

using EMTOFNSigma = EMTOFNSigmas::iterator;

namespace pwgem::dilepton::mlpid
{
DECLARE_SOA_COLUMN(BDTScore, bdtScore, float);
} // namespace pwgem::dilepton::mlpid

DECLARE_SOA_TABLE(EMMLPIDs, "AOD", "EMMLPID", // make std::map in your tasks later. // Don't store this table in the derived data.
                  o2::aod::emprimaryelectron::CollisionId, o2::aod::emprimaryelectron::TrackId, o2::aod::pwgem::dilepton::mlpid::BDTScore);
using EMMLPID = EMMLPIDs::iterator;

} // namespace o2::aod

struct skimmerPrimaryElectron {
  SliceCache cache;
  Preslice<aod::TracksIU> perCol = o2::aod::track::collisionId;
  Produces<aod::EMPrimaryElectrons> emprimaryelectrons;
  Produces<aod::EMPrimaryElectronsCov> emprimaryelectronscov;

  Produces<aod::EMTOFNSigmas> emtofs;
  Produces<aod::EMMLPIDs> emmlpids;

  // Configurables
  Configurable<bool> doPVrefit{"doPVrefit", false, "Store electron DCA to the primary vertex refitted without that electron when possible"};
  Configurable<std::string> ccdburl{"ccdb-url", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
  Configurable<std::string> grpPath{"grpPath", "GLO/GRP/GRP", "Path of the grp file"};
  Configurable<std::string> grpmagPath{"grpmagPath", "GLO/Config/GRPMagField", "CCDB path of the GRPMagField object"};
  Configurable<std::string> lutPath{"lutPath", "GLO/Param/MatLUT", "Path of the Lut parametrization"};
  Configurable<std::string> mVtxPath{"mVtxPath", "GLO/Calib/MeanVertex", "Path of the mean vertex file"};
  Configurable<bool> skipGRPOquery{"skipGRPOquery", true, "skip grpo query"};

  // Operation and minimisation criteria
  Configurable<bool> fillQAHistogram{"fillQAHistogram", false, "flag to fill QA histograms"};
  Configurable<float> d_bz_input{"d_bz_input", -999, "bz field in kG, -999 is automatic"};
  Configurable<int> min_ncluster_tpc{"min_ncluster_tpc", 0, "min ncluster tpc"};
  Configurable<int> mincrossedrows{"mincrossedrows", 70, "min. crossed rows"};
  Configurable<float> min_tpc_cr_findable_ratio{"min_tpc_cr_findable_ratio", 0.8, "min. TPC Ncr/Nf ratio"};
  Configurable<int> min_ncluster_its{"min_ncluster_its", 4, "min ncluster its"};
  Configurable<int> min_ncluster_itsib{"min_ncluster_itsib", 1, "min ncluster itsib"};
  Configurable<float> minchi2tpc{"minchi2tpc", 0.0, "min. chi2/NclsTPC"};
  Configurable<float> minchi2its{"minchi2its", 0.0, "min. chi2/NclsITS"};
  Configurable<float> maxchi2tpc{"maxchi2tpc", 5.0, "max. chi2/NclsTPC"};
  Configurable<float> maxchi2its{"maxchi2its", 6.0, "max. chi2/NclsITS"};
  Configurable<float> minpt{"minpt", 0.15, "min pt for ITS-TPC track"};
  Configurable<float> maxeta{"maxeta", 0.9, "eta acceptance"};
  Configurable<float> dca_xy_max{"dca_xy_max", 1.0, "max DCAxy in cm"};
  Configurable<float> dca_z_max{"dca_z_max", 1.0, "max DCAz in cm"};
  Configurable<float> dca_3d_sigma_max{"dca_3d_sigma_max", 1e+10, "max DCA 3D in sigma"};
  Configurable<float> minTPCNsigmaEl{"minTPCNsigmaEl", -2.5, "min. TPC n sigma for electron inclusion"};
  Configurable<float> maxTPCNsigmaEl{"maxTPCNsigmaEl", 3.5, "max. TPC n sigma for electron inclusion"};
  Configurable<float> maxTOFNsigmaEl{"maxTOFNsigmaEl", 3.5, "max. TOF n sigma for electron inclusion"};
  Configurable<float> minTPCNsigmaMu{"minTPCNsigmaMu", 0.0, "min. TPC n sigma for muon exclusion"};
  Configurable<float> maxTPCNsigmaMu{"maxTPCNsigmaMu", 0.0, "max. TPC n sigma for muon exclusion"};
  Configurable<float> maxTPCNsigmaPi{"maxTPCNsigmaPi", 2.5, "max. TPC n sigma for pion exclusion"};
  Configurable<float> minTPCNsigmaPi{"minTPCNsigmaPi", -1e+10, "min. TPC n sigma for pion exclusion"}; // set to -2 for lowB, -1e+10 for nominalB
  Configurable<float> maxTPCNsigmaKa{"maxTPCNsigmaKa", 2.5, "max. TPC n sigma for kaon exclusion"};
  Configurable<float> minTPCNsigmaKa{"minTPCNsigmaKa", -2.5, "min. TPC n sigma for kaon exclusion"};
  Configurable<float> maxTPCNsigmaPr{"maxTPCNsigmaPr", 2.5, "max. TPC n sigma for proton exclusion"};
  Configurable<float> minTPCNsigmaPr{"minTPCNsigmaPr", -2.5, "min. TPC n sigma for proton exclusion"};
  Configurable<bool> requireTOF{"requireTOF", false, "require TOF hit"};
  Configurable<float> min_pin_for_pion_rejection{"min_pin_for_pion_rejection", 0.0, "pion rejection is applied above this pin"}; // this is used only in TOFreq
  Configurable<float> max_pin_for_pion_rejection{"max_pin_for_pion_rejection", 0.5, "pion rejection is applied below this pin"};
  Configurable<float> max_frac_shared_clusters_tpc{"max_frac_shared_clusters_tpc", 999.f, "max fraction of shared clusters in TPC"};
  Configurable<float> maxMeanITSClusterSize{"maxMeanITSClusterSize", 16, "max <ITS cluster size> x cos(lambda)"};
  Configurable<bool> storeOnlyTrueElectronMC{"storeOnlyTrueElectronMC", false, "Flag to store only true electron in MC"};
  Configurable<int> minNelectron{"minNelectron", 0, "min number of electron candidates per collision"};
  Configurable<bool> includeITSsa{"includeITSsa", false, "Flag to include ITSsa tracks only for MC. switch ON only if needed."};
  Configurable<bool> useTOFNSigmaDeltaBC{"useTOFNSigmaDeltaBC", false, "Flag to shift delta BC for TOF n sigma (only with TTCA)"};

  // configuration for PID ML
  Configurable<bool> usePIDML{"usePIDML", false, "Flag to use PID ML"};
  Configurable<std::vector<std::string>> onnxFileNames{"onnxFileNames", std::vector<std::string>{"filename"}, "ONNX file names for each bin (if not from CCDB full path)"};
  Configurable<std::vector<std::string>> onnxPathsCCDB{"onnxPathsCCDB", std::vector<std::string>{"path"}, "Paths of models on CCDB"};
  Configurable<std::vector<double>> binsMl{"binsMl", std::vector<double>{0.1, 0.15, 0.2, 0.25, 0.4, 0.8, 1.6, 2.0, 20}, "Bin limits for ML application"};
  Configurable<std::vector<double>> cutsMl{"cutsMl", std::vector<double>{0.95, 0.95, 0.7, 0.7, 0.8, 0.8, 0.7, 0.7}, "ML cuts per bin"};
  Configurable<std::vector<std::string>> namesInputFeatures{"namesInputFeatures", std::vector<std::string>{"tpcInnerParam", "tpcNClsFound", "tpcChi2NCl", "tpcNSigmaEl", "tofNSigmaEl", "meanClusterSizeITSobCos"}, "Names of ML model input features"};
  Configurable<std::string> nameBinningFeature{"nameBinningFeature", "tpcInnerParam", "Names of ML model binning feature"};
  // Configurable<int64_t> timestampCCDB{"timestampCCDB", -1, "timestamp of the ONNX file for ML model used to query in CCDB.  Exceptions: > 0 for the specific timestamp, 0 gets the run dependent timestamp"};
  Configurable<bool> loadModelsFromCCDB{"loadModelsFromCCDB", false, "Flag to enable or disable the loading of models from CCDB"};
  Configurable<bool> enableOptimizations{"enableOptimizations", false, "Enables the ONNX extended model-optimization: sessionOptions.SetGraphOptimizationLevel(GraphOptimizationLevel::ORT_ENABLE_EXTENDED)"};

  HistogramRegistry fRegistry{"output", {}, OutputObjHandlingPolicy::AnalysisObject, false, false};
  o2::analysis::MlResponseO2Track<float> mlResponseSingleTrack;

  int mRunNumber;
  float d_bz;
  Service<o2::ccdb::BasicCCDBManager> ccdb;
  // o2::base::Propagator::MatCorrType matCorr = o2::base::Propagator::MatCorrType::USEMatCorrNONE;
  o2::base::Propagator::MatCorrType matCorr = o2::base::Propagator::MatCorrType::USEMatCorrLUT;
  o2::dataformats::VertexBase mVtx;
  const o2::dataformats::MeanVertexObject* mMeanVtx = nullptr;
  o2::base::MatLayerCylSet* lut = nullptr;
  o2::ccdb::CcdbApi ccdbApi;
  Service<o2::pid::tof::TOFResponse> mTOFResponse;

  enum class PVRefitStatus {
    Success,
    ContributorCountMismatch,
    PreparationFailure,
    FitFailure,
    PropagationFailure,
    NonContributor,
    Reassociated,
    Count
  };

  o2::vertexing::PVertexer pvRefitter;
  o2::dataformats::VertexBase pvRefitSeed;
  std::vector<int64_t> pvContributorIds;
  std::vector<bool> pvUseTrack;
  PVRefitStatus pvPreparationStatus = PVRefitStatus::PreparationFailure;

  void bookPVRefitQA()
  {
    // Use integer-width bins for low multiplicities and coarser bins in the tail.
    std::vector<double> multEdges;
    for (int n = 0; n <= 100; ++n) {
      multEdges.push_back(n - 0.5);
    }
    multEdges.insert(multEdges.end(), {149.5, 199.5, 299.5, 499.5, 999.5, 1999.5, 4999.5, 9999.5});
    const AxisSpec originalCount{multEdges, "Original N_{PV}"};
    const AxisSpec shift{400, -0.1, 0.1, "Refitted minus original PV (cm)"};
    const AxisSpec dca{500, -0.5, 0.5, "DCA (cm)"};
    const AxisSpec deltaDca{400, -100., 100., "Refitted minus original DCA (#mum)"};
    constexpr int nStatuses = static_cast<int>(PVRefitStatus::Count);
    fRegistry.add("PVRefit/hOriginalNContributors", "Original PV contributors per collision", kTH1F, {originalCount});
    fRegistry.add("PVRefit/hStatus", "PV refit outcome per selected electron", kTH1F, {{nStatuses, -0.5, nStatuses - 0.5, "Outcome"}});
    const std::array<const char*, nStatuses> labels{"Success", "Contributor count mismatch", "Preparation failed", "Fit failed", "Propagation failed", "Same-collision noncontributor", "TTCA reassociated"};
    for (int i = 0; i < nStatuses; ++i) {
      fRegistry.get<TH1>(HIST("PVRefit/hStatus"))->GetXaxis()->SetBinLabel(i + 1, labels[i]);
    }
    fRegistry.add("PVRefit/hAcceptedContributors", "Contributors accepted by the refit", kTH2F, {originalCount, {multEdges, "Accepted by refit"}});
    fRegistry.add("PVRefit/hDeltaX", "Signed PV x shift", kTH2F, {originalCount, shift});
    fRegistry.add("PVRefit/hDeltaY", "Signed PV y shift", kTH2F, {originalCount, shift});
    fRegistry.add("PVRefit/hDeltaZ", "Signed PV z shift", kTH2F, {originalCount, shift});
    fRegistry.add("PVRefit/hOriginalDCAxy", "Original PV DCA_{xy}", kTH2F, {originalCount, dca});
    fRegistry.add("PVRefit/hRefittedDCAxy", "Refitted PV DCA_{xy}", kTH2F, {originalCount, dca});
    fRegistry.add("PVRefit/hDeltaDCAxy", "Signed DCA_{xy} shift", kTH2F, {originalCount, deltaDca});
    fRegistry.add("PVRefit/hOriginalDCAz", "Original PV DCA_{z}", kTH2F, {originalCount, dca});
    fRegistry.add("PVRefit/hRefittedDCAz", "Refitted PV DCA_{z}", kTH2F, {originalCount, dca});
    fRegistry.add("PVRefit/hDeltaDCAz", "Signed DCA_{z} shift", kTH2F, {originalCount, deltaDca});
  }

  void init(InitContext& initContext)
  {
    mRunNumber = 0;
    d_bz = 0;

    ccdb->setURL(ccdburl);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setFatalWhenNull(false);
    ccdbApi.init(ccdburl);

    LOGF(info, "intializing TOFResponse");
    mTOFResponse->initSetup(ccdb, initContext);

    if (doPVrefit) {
      bookPVRefitQA();
      LOG(info) << "Electron PV refit uses pvertexer.useMeanVertexConstraint="
                << o2::vertexing::PVertexerParams::Instance().useMeanVertexConstraint;
    }

    if (fillQAHistogram) {
      fRegistry.add("Track/hPt", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);
      fRegistry.add("Track/hQoverPt", "q/pT;q/p_{T} (GeV/c)^{-1}", kTH1F, {{4000, -20, 20}}, false);
      fRegistry.add("Track/hEtaPhi", "#eta vs. #varphi;#varphi (rad.);#eta", kTH2F, {{180, 0, 2 * M_PI}, {20, -1.0f, 1.0f}}, false);
      fRegistry.add("Track/hDCAxyz", "DCA xy vs. z;DCA_{xy} (cm);DCA_{z} (cm)", kTH2F, {{200, -1.0f, 1.0f}, {200, -1.0f, 1.0f}}, false);
      fRegistry.add("Track/hDCAxyzSigma", "DCA xy vs. z;DCA_{xy} (#sigma);DCA_{z} (#sigma)", kTH2F, {{200, -10.0f, 10.0f}, {200, -10.0f, 10.0f}}, false);
      fRegistry.add("Track/hDCAxyRes_Pt", "DCA_{xy} resolution vs. pT;p_{T} (GeV/c);DCA_{xy} resolution (#mum)", kTH2F, {{1000, 0, 10}, {500, 0., 500}}, false);
      fRegistry.add("Track/hDCAzRes_Pt", "DCA_{z} resolution vs. pT;p_{T} (GeV/c);DCA_{z} resolution (#mum)", kTH2F, {{1000, 0, 10}, {500, 0., 500}}, false);
      fRegistry.add("Track/hNclsTPC", "number of TPC clusters", kTH1F, {{161, -0.5, 160.5}}, false);
      fRegistry.add("Track/hNcrTPC", "number of TPC crossed rows", kTH1F, {{161, -0.5, 160.5}}, false);
      fRegistry.add("Track/hChi2TPC", "chi2/number of TPC clusters", kTH1F, {{100, 0, 10}}, false);
      fRegistry.add("Track/hChi2TOF", "chi2 of TOF", kTH1F, {{100, 0, 10}}, false);
      fRegistry.add("Track/hTPCNcr2Nf", "TPC Ncr/Nfindable", kTH1F, {{200, 0, 2}}, false);
      fRegistry.add("Track/hTPCNcls2Nf", "TPC Ncls/Nfindable", kTH1F, {{200, 0, 2}}, false);
      fRegistry.add("Track/hTPCNclsShared", "TPC Ncls shared/Ncls;p_{T} (GeV/c);N_{cls}^{shared}/N_{cls} in TPC", kTH2F, {{1000, 0, 10}, {100, 0, 1}}, false);
      fRegistry.add("Track/hNclsITS", "number of ITS clusters", kTH1F, {{8, -0.5, 7.5}}, false);
      fRegistry.add("Track/hChi2ITS", "chi2/number of ITS clusters", kTH1F, {{100, 0, 10}}, false);
      fRegistry.add("Track/hITSClusterMap", "ITS cluster map", kTH1F, {{128, -0.5, 127.5}}, false);
      fRegistry.add("Track/hTPCdEdx", "TPC dE/dx;p_{in} (GeV/c);TPC dE/dx (a.u.)", kTH2F, {{1000, 0, 10}, {200, 0, 200}}, false);
      fRegistry.add("Track/hTPCdEdxMC", "TPC dE/dx;p_{in} (GeV/c);TPC dE/dx (a.u.)", kTH2F, {{1000, 0, 10}, {200, 0, 200}}, false);
      fRegistry.add("Track/hTPCNsigmaEl", "TPC n sigma el;p_{in} (GeV/c);n #sigma_{e}^{TPC}", kTH2F, {{1000, 0, 10}, {100, -5, +5}}, false);
      fRegistry.add("Track/hTPCNsigmaMu", "TPC n sigma mu;p_{in} (GeV/c);n #sigma_{#mu}^{TPC}", kTH2F, {{1000, 0, 10}, {100, -5, +5}}, false);
      fRegistry.add("Track/hTPCNsigmaPi", "TPC n sigma pi;p_{in} (GeV/c);n #sigma_{#pi}^{TPC}", kTH2F, {{1000, 0, 10}, {100, -5, +5}}, false);
      fRegistry.add("Track/hTPCNsigmaKa", "TPC n sigma ka;p_{in} (GeV/c);n #sigma_{K}^{TPC}", kTH2F, {{1000, 0, 10}, {100, -5, +5}}, false);
      fRegistry.add("Track/hTPCNsigmaPr", "TPC n sigma pr;p_{in} (GeV/c);n #sigma_{p}^{TPC}", kTH2F, {{1000, 0, 10}, {100, -5, +5}}, false);
      fRegistry.add("Track/hTOFbeta", "TOF beta;p_{pv} (GeV/c);#beta", kTH2F, {{1000, 0, 10}, {240, 0, 1.2}}, false);
      fRegistry.add("Track/hTOFNsigmaEl", "TOF n sigma el;p_{in} (GeV/c);n #sigma_{e}^{TOF}", kTH2F, {{1000, 0, 10}, {100, -5, +5}}, false);
      // fRegistry.add("Track/hTOFNsigmaMu", "TOF n sigma mu;p_{in} (GeV/c);n #sigma_{#mu}^{TOF}", kTH2F, {{1000, 0, 10}, {100, -5, +5}}, false);
      // fRegistry.add("Track/hTOFNsigmaPi", "TOF n sigma pi;p_{in} (GeV/c);n #sigma_{#pi}^{TOF}", kTH2F, {{1000, 0, 10}, {100, -5, +5}}, false);
      // fRegistry.add("Track/hTOFNsigmaKa", "TOF n sigma ka;p_{in} (GeV/c);n #sigma_{K}^{TOF}", kTH2F, {{1000, 0, 10}, {100, -5, +5}}, false);
      // fRegistry.add("Track/hTOFNsigmaPr", "TOF n sigma pr;p_{in} (GeV/c);n #sigma_{p}^{TOF}", kTH2F, {{1000, 0, 10}, {100, -5, +5}}, false);
      fRegistry.add("Track/hMeanClusterSizeITS", "mean cluster size ITS;p_{pv} (GeV/c);<ITS cluster size> #times cos(#lambda)", kTH2F, {{1000, 0, 10}, {150, 0, 15}}, false);
      fRegistry.add("Track/hMeanClusterSizeITSib", "mean cluster size ITSib;p_{pv} (GeV/c);<ITSib cluster size> #times cos(#lambda)", kTH2F, {{1000, 0, 10}, {150, 0, 15}}, false);
      fRegistry.add("Track/hMeanClusterSizeITSob", "mean cluster size ITSob;p_{pv} (GeV/c);<ITSob cluster size> #times cos(#lambda)", kTH2F, {{1000, 0, 10}, {150, 0, 15}}, false);
      fRegistry.add("Track/hProbElBDT", "probability to be e from BDT;p_{in} (GeV/c);BDT score;", kTH2F, {{1000, 0, 10}, {100, 0, 1}}, false);
      fRegistry.add("Track/hNe", "electron counts;N_{e} per collision", kTH1F, {{51, -0.5, 50.5}}, false);
    }
  }

  void initCCDB(aod::BCsWithTimestamps::iterator const& bc)
  {
    if (mRunNumber == bc.runNumber()) {
      return;
    }

    // load matLUT for this timestamp
    if (!lut) {
      LOG(info) << "Loading material look-up table for timestamp: " << bc.timestamp();
      lut = o2::base::MatLayerCylSet::rectifyPtrFromFile(ccdb->getForTimeStamp<o2::base::MatLayerCylSet>(lutPath, bc.timestamp()));
    } else {
      LOG(info) << "Material look-up table already in place. Not reloading.";
    }

    // In case override, don't proceed, please - no CCDB access required
    if (d_bz_input > -990) {
      d_bz = d_bz_input;
      o2::parameters::GRPMagField grpmag;
      if (std::fabs(d_bz) > 1e-5) {
        grpmag.setL3Current(30000.f / (d_bz / 5.0f));
      }
      o2::base::Propagator::initFieldFromGRP(&grpmag);
      o2::base::Propagator::Instance()->setMatLUT(lut);
      mMeanVtx = ccdb->getForTimeStamp<o2::dataformats::MeanVertexObject>(mVtxPath, bc.timestamp());
      mRunNumber = bc.runNumber();
      return;
    }

    auto run3grp_timestamp = bc.timestamp();
    o2::parameters::GRPObject* grpo = 0x0;
    o2::parameters::GRPMagField* grpmag = 0x0;
    if (!skipGRPOquery) {
      grpo = ccdb->getForTimeStamp<o2::parameters::GRPObject>(grpPath, run3grp_timestamp);
    }
    if (grpo) {
      o2::base::Propagator::initFieldFromGRP(grpo);
      o2::base::Propagator::Instance()->setMatLUT(lut);
      mMeanVtx = ccdb->getForTimeStamp<o2::dataformats::MeanVertexObject>(mVtxPath, bc.timestamp());
      // Fetch magnetic field from ccdb for current collision
      d_bz = grpo->getNominalL3Field();
      LOG(info) << "Retrieved GRP for timestamp " << run3grp_timestamp << " with magnetic field of " << d_bz << " kZG";
    } else {
      grpmag = ccdb->getForTimeStamp<o2::parameters::GRPMagField>(grpmagPath, run3grp_timestamp);
      if (!grpmag) {
        LOG(fatal) << "Got nullptr from CCDB for path " << grpmagPath << " of object GRPMagField and " << grpPath << " of object GRPObject for timestamp " << run3grp_timestamp;
      }
      o2::base::Propagator::initFieldFromGRP(grpmag);
      o2::base::Propagator::Instance()->setMatLUT(lut);
      mMeanVtx = ccdb->getForTimeStamp<o2::dataformats::MeanVertexObject>(mVtxPath, bc.timestamp());

      // Fetch magnetic field from ccdb for current collision
      d_bz = std::lround(5.f * grpmag->getL3Current() / 30000.f);
      LOG(info) << "Retrieved GRP for timestamp " << run3grp_timestamp << " with magnetic field of " << d_bz << " kZG";
    }

    if (usePIDML) {
      static constexpr int NClassesMl = 2;
      const std::vector<int> cutDirMl = {o2::cuts_ml::CutNot, o2::cuts_ml::CutSmaller};
      const std::vector<std::string> labelsClasses = {"Background", "Signal"};
      const uint32_t nBinsMl = binsMl.value.size() - 1;
      const std::vector<std::string> labelsBins(nBinsMl, "bin");
      std::vector<std::array<double, NClassesMl>> cutsMlArr(nBinsMl);
      for (uint32_t i = 0; i < nBinsMl; i++) {
        cutsMlArr[i][0] = 0.0;
        cutsMlArr[i][1] = cutsMl.value[i];
      }
      o2::framework::LabeledArray<double> cutsMl = {cutsMlArr.front().data(), nBinsMl, NClassesMl, labelsBins, labelsClasses};

      mlResponseSingleTrack.configure(binsMl.value, cutsMl, cutDirMl, NClassesMl);
      if (loadModelsFromCCDB) {
        ccdbApi.init(ccdburl);
        mlResponseSingleTrack.setModelPathsCCDB(onnxFileNames.value, ccdbApi, onnxPathsCCDB.value, bc.timestamp());
      } else {
        mlResponseSingleTrack.setModelPathsLocal(onnxFileNames.value);
      }
      mlResponseSingleTrack.cacheInputFeaturesIndices(namesInputFeatures);
      mlResponseSingleTrack.cacheBinningIndex(nameBinningFeature);
      mlResponseSingleTrack.init(enableOptimizations.value);
      mlResponseSingleTrack.useReassociatedTOF(useTOFNSigmaDeltaBC.value);
    } // end of PID ML

    mRunNumber = bc.runNumber();
  }

  template <bool isMC, typename TCollision, typename TTrack>
  bool checkTrack(TCollision const& collision, TTrack const& track)
  {
    if constexpr (isMC) {
      if (!track.has_mcParticle()) {
        return false;
      }
      if (storeOnlyTrueElectronMC) {
        const auto& mcParticle = track.template mcParticle_as<aod::McParticles>();
        if (std::abs(mcParticle.pdgCode()) != 11) {
          return false;
        }
      }
    }

    float tofNSigmaEl = mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())];
    if (requireTOF && !(track.hasTOF() && std::fabs(tofNSigmaEl) < maxTOFNsigmaEl)) {
      return false;
    }

    if (!track.hasITS()) {
      return false;
    }

    if (track.itsChi2NCl() < minchi2its || maxchi2its < track.itsChi2NCl()) {
      return false;
    }
    if (track.itsNCls() < min_ncluster_its) {
      return false;
    }
    if (track.itsNClsInnerBarrel() < min_ncluster_itsib) {
      return false;
    }

    if (!includeITSsa && (!track.hasITS() || !track.hasTPC())) {
      return false;
    }

    if (track.hasTPC()) {
      if (track.tpcChi2NCl() < minchi2tpc || maxchi2tpc < track.tpcChi2NCl()) {
        return false;
      }

      if (track.tpcNClsFound() < min_ncluster_tpc) {
        return false;
      }

      if (track.tpcNClsCrossedRows() < mincrossedrows) {
        return false;
      }

      if (track.tpcCrossedRowsOverFindableCls() < min_tpc_cr_findable_ratio) {
        return false;
      }

      if (track.tpcFractionSharedCls() > max_frac_shared_clusters_tpc) {
        return false;
      }
    }

    o2::dataformats::DCA mDcaInfoCov;
    mDcaInfoCov.set(999, 999, 999, 999, 999);
    auto trackParCov = getTrackParCov(track);
    trackParCov.setPID(o2::track::PID::Electron);
    mVtx.setPos({collision.posX(), collision.posY(), collision.posZ()});
    mVtx.setCov(collision.covXX(), collision.covXY(), collision.covYY(), collision.covXZ(), collision.covYZ(), collision.covZZ());
    bool isPropOK = o2::base::Propagator::Instance()->propagateToDCABxByBz(mVtx, trackParCov, 2.f, matCorr, &mDcaInfoCov);
    if (!isPropOK) {
      return false;
    }
    float dcaXY = mDcaInfoCov.getY();
    float dcaZ = mDcaInfoCov.getZ();

    if (std::fabs(dcaXY) > dca_xy_max || std::fabs(dcaZ) > dca_z_max) {
      return false;
    }

    float dca_3d = 999.f;
    float det = trackParCov.getSigmaY2() * trackParCov.getSigmaZ2() - trackParCov.getSigmaZY() * trackParCov.getSigmaZY();
    if (det < 0) {
      dca_3d = 999.f;
    } else {
      float chi2 = (dcaXY * dcaXY * trackParCov.getSigmaZ2() + dcaZ * dcaZ * trackParCov.getSigmaY2() - 2. * dcaXY * dcaZ * trackParCov.getSigmaZY()) / det;
      dca_3d = std::sqrt(std::fabs(chi2) / 2.);
    }
    if (dca_3d > dca_3d_sigma_max) {
      return false;
    }

    if (trackParCov.getPt() < minpt || std::fabs(trackParCov.getEta()) > maxeta) {
      return false;
    }

    int total_cluster_size = 0, nl = 0;
    for (unsigned int layer = 0; layer < 7; layer++) {
      int cluster_size_per_layer = track.itsClsSizeInLayer(layer);
      if (cluster_size_per_layer > 0) {
        nl++;
      }
      total_cluster_size += cluster_size_per_layer;
    }

    if (maxMeanITSClusterSize < static_cast<float>(total_cluster_size) / static_cast<float>(nl) * std::cos(std::atan(trackParCov.getTgl()))) {
      return false;
    }

    return true;
  }

  template <typename TCollision, typename TTrack>
  void fillMLPIDTable(TCollision const& collision, TTrack const& track)
  {
    if (usePIDML) {
      o2::dataformats::DCA mDcaInfoCov;
      mDcaInfoCov.set(999, 999, 999, 999, 999);
      auto trackParCov = getTrackParCov(track);
      trackParCov.setPID(o2::track::PID::Electron);

      // mVtx.setPos({collision.posX(), collision.posY(), collision.posZ()});
      // mVtx.setCov(collision.covXX(), collision.covXY(), collision.covYY(), collision.covXZ(), collision.covYZ(), collision.covZZ());
      // bool isPropOK = o2::base::Propagator::Instance()->propagateToDCABxByBz(mVtx, trackParCov, 2.f, matCorr, &mDcaInfoCov);
      // if (!isPropOK) {
      //   probaEl = 0.0;
      //   return false;
      // }
      std::vector<float> inputFeatures = mlResponseSingleTrack.getInputFeatures(track, trackParCov, collision, mapTOFBetaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())], mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())]);
      float binningFeature = mlResponseSingleTrack.getBinningFeature(track, trackParCov, collision, mapTOFBetaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())], mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())]);

      int pbin = lower_bound(binsMl.value.begin(), binsMl.value.end(), binningFeature) - binsMl.value.begin() - 1;
      if (pbin < 0) {
        pbin = 0;
      } else if (static_cast<int>(binsMl.value.size()) - 2 < pbin) {
        pbin = static_cast<int>(binsMl.value.size()) - 2;
      }
      // LOGF(info, "track.tpcInnerParam() = %f (GeV/c), pbin = %d", track.tpcInnerParam(), pbin);

      float probaEl = mlResponseSingleTrack.getModelOutput(inputFeatures, pbin)[1]; // 0: hadron, 1:electron
      mapProbaEl[std::make_pair(collision.globalIndex(), track.globalIndex())] = probaEl;
      emmlpids(collision.globalIndex(), track.globalIndex(), probaEl);
    } else {
      mapProbaEl[std::make_pair(collision.globalIndex(), track.globalIndex())] = 1.0;
      emmlpids(collision.globalIndex(), track.globalIndex(), 1.0);
    }
  }

  template <typename TCollision, typename TTrack>
  bool isElectron(TCollision const& collision, TTrack const& track)
  {
    if (usePIDML) {
      if (isElectron_TOFif(track, collision)) {
        auto trackParCov = getTrackParCov(track);
        // trackParCov.setPID(o2::track::PID::Electron);
        // o2::dataformats::DCA mDcaInfoCov;
        // mDcaInfoCov.set(999, 999, 999, 999, 999);
        // mVtx.setPos({collision.posX(), collision.posY(), collision.posZ()});
        // mVtx.setCov(collision.covXX(), collision.covXY(), collision.covYY(), collision.covXZ(), collision.covYZ(), collision.covZZ());
        // bool isPropOK = o2::base::Propagator::Instance()->propagateToDCABxByBz(mVtx, trackParCov, 2.f, matCorr, &mDcaInfoCov);
        // if (!isPropOK) {
        //   probaEl = 0.0;
        //   return false;
        // }
        // std::vector<float> inputFeatures = mlResponseSingleTrack.getInputFeatures(track, trackParCov, collision, mapTOFBetaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())], mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())]);
        float binningFeature = mlResponseSingleTrack.getBinningFeature(track, trackParCov, collision, mapTOFBetaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())], mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())]);

        int pbin = lower_bound(binsMl.value.begin(), binsMl.value.end(), binningFeature) - binsMl.value.begin() - 1;
        if (pbin < 0) {
          pbin = 0;
        } else if (static_cast<int>(binsMl.value.size()) - 2 < pbin) {
          pbin = static_cast<int>(binsMl.value.size()) - 2;
        }
        // LOGF(info, "track.tpcInnerParam() = %f (GeV/c), pbin = %d", track.tpcInnerParam(), pbin);

        return mapProbaEl[std::make_pair(collision.globalIndex(), track.globalIndex())] > cutsMl.value[pbin];
      } else {
        return false;
      }
    } else {
      return isElectron_TPChadrej(track, collision) || isElectron_TOFreq(track, collision);
    }
  }

  template <typename TTrack, typename TCollision>
  bool isElectron_TOFif(TTrack const& track, TCollision const& collision)
  {
    // collisionId must be collisionId after reassociation.
    // track.tofSignalInAnotherBC(bcTrack.globalBC(), bcCascade.globalBC())
    float tofNSigmaEl = mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())];
    bool is_EL_TPC = minTPCNsigmaEl < track.tpcNSigmaEl() && track.tpcNSigmaEl() < maxTPCNsigmaEl;
    bool is_EL_TOF = track.hasTOF() ? (std::fabs(tofNSigmaEl) < maxTOFNsigmaEl) : true; // TOFif
    return is_EL_TPC && is_EL_TOF;
  }

  template <typename TTrack, typename TCollision>
  bool isElectron_TPChadrej(TTrack const& track, TCollision const& collision)
  {
    float tofNSigmaEl = mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())];

    if (track.tpcNSigmaEl() < minTPCNsigmaEl || maxTPCNsigmaEl < track.tpcNSigmaEl()) {
      return false;
    }
    if (minTPCNsigmaMu < track.tpcNSigmaMu() && track.tpcNSigmaMu() < maxTPCNsigmaMu) {
      return false;
    }
    if (minTPCNsigmaPi < track.tpcNSigmaPi() && track.tpcNSigmaPi() < maxTPCNsigmaPi && track.tpcInnerParam() < max_pin_for_pion_rejection) {
      return false;
    }
    if (minTPCNsigmaKa < track.tpcNSigmaKa() && track.tpcNSigmaKa() < maxTPCNsigmaKa) {
      return false;
    }
    if (minTPCNsigmaPr < track.tpcNSigmaPr() && track.tpcNSigmaPr() < maxTPCNsigmaPr) {
      return false;
    }
    if (track.hasTOF() && (maxTOFNsigmaEl < std::fabs(tofNSigmaEl))) {
      return false;
    }
    return true;
  }

  template <typename TTrack, typename TCollision>
  bool isElectron_TOFreq(TTrack const& track, TCollision const& collision)
  {
    float tofNSigmaEl = mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())];

    if (minTPCNsigmaPi < track.tpcNSigmaPi() && track.tpcNSigmaPi() < maxTPCNsigmaPi && (min_pin_for_pion_rejection < track.tpcInnerParam() && track.tpcInnerParam() < max_pin_for_pion_rejection)) {
      return false;
    }
    return minTPCNsigmaEl < track.tpcNSigmaEl() && track.tpcNSigmaEl() < maxTPCNsigmaEl && std::fabs(tofNSigmaEl) < maxTOFNsigmaEl;
  }

  template <typename TCollision, typename TTracks>
  void preparePVRefit(TCollision const& collision, TTracks const& unfilteredTracks, bool hasElectronsToWrite)
  {
    pvPreparationStatus = PVRefitStatus::PreparationFailure;
    fRegistry.fill(HIST("PVRefit/hOriginalNContributors"), collision.numContrib());
    if (!hasElectronsToWrite) {
      return;
    }

    // Output is written in a second collision loop. Reestablish this
    // collision's field for both the original propagation and the refitter.
    initCCDB(collision.template foundBC_as<aod::BCsWithTimestamps>());
    pvContributorIds.clear();
    auto tracksPerCollision = unfilteredTracks.sliceBy(perCol, collision.globalIndex());
    std::vector<o2::track::TrackParCov> contributors;
    for (const auto& track : tracksPerCollision) {
      // The PV flag belongs to the track's original collision. The full slice
      // includes contributors that fail the electron filter or have no TTCA entry.
      if (track.collisionId() == collision.globalIndex() && track.isPVContributor()) {
        pvContributorIds.push_back(track.globalIndex());
        contributors.push_back(getTrackParCov(track));
      }
    }
    if (pvContributorIds.size() != collision.numContrib()) {
      pvPreparationStatus = PVRefitStatus::ContributorCountMismatch;
      return;
    }

    pvRefitSeed = getPrimaryVertex(collision);
    // Honor the configured constraint and use the existing CCDB calibration
    // whenever it is enabled. The original constraint settings are not in the AO2D.
    const bool useMeanVertexConstraint = o2::vertexing::PVertexerParams::Instance().useMeanVertexConstraint;
    if (useMeanVertexConstraint && !mMeanVtx) {
      return;
    }
    try {
      pvRefitter.init();
      if (useMeanVertexConstraint) {
        pvRefitter.setMeanVertex(mMeanVtx);
      }
    } catch (const std::runtime_error& error) {
      LOG(warning) << "Cannot initialize electron PV refit: " << error.what();
      return;
    }

    // PVertexer transports copies of the IU states to the seed PV with their
    // covariance. No prepropagated Tracks/TracksCov or DCA tables are needed.
    if (!pvRefitter.prepareVertexRefit(contributors, pvRefitSeed)) {
      return;
    }
    // The O2 refit implementation can index the prepared pool using the full
    // input count. Treat a partial pool as failed preparation before using it.
    if (pvRefitter.getTracksPool().size() != contributors.size()) {
      return;
    }
    pvUseTrack.assign(pvContributorIds.size(), true);
    pvPreparationStatus = PVRefitStatus::Success;
  }

  template <typename TCollision, typename TTrack>
  PVRefitStatus refitElectronPV(TCollision const& collision, TTrack const& track, o2::track::TrackParCov& trackAtPV, o2::dataformats::DCA& dcaAtPV)
  {
    if (track.collisionId() != collision.globalIndex()) {
      return PVRefitStatus::Reassociated;
    }
    if (!track.isPVContributor()) {
      return PVRefitStatus::NonContributor;
    }
    if (pvPreparationStatus != PVRefitStatus::Success) {
      return pvPreparationStatus;
    }
    auto contributor = std::find(pvContributorIds.begin(), pvContributorIds.end(), track.globalIndex());
    if (contributor == pvContributorIds.end()) {
      return PVRefitStatus::PreparationFailure;
    }

    // Each candidate starts with the full original contributor list. Restore
    // the mask immediately so even a failed fit or propagation cannot affect
    // the next candidate in this collision.
    const auto index = std::distance(pvContributorIds.begin(), contributor);
    pvUseTrack[index] = false;
    const auto refittedPV = pvRefitter.refitVertex(pvUseTrack, pvRefitSeed);
    pvUseTrack[index] = true;
    if (!(refittedPV.getChi2() >= 0.f)) {
      return PVRefitStatus::FitFailure;
    }

    const auto nPV = collision.numContrib();
    fRegistry.fill(HIST("PVRefit/hAcceptedContributors"), nPV, refittedPV.getNContributors());
    fRegistry.fill(HIST("PVRefit/hDeltaX"), nPV, refittedPV.getX() - pvRefitSeed.getX());
    fRegistry.fill(HIST("PVRefit/hDeltaY"), nPV, refittedPV.getY() - pvRefitSeed.getY());
    fRegistry.fill(HIST("PVRefit/hDeltaZ"), nPV, refittedPV.getZ() - pvRefitSeed.getZ());

    // Start both propagations from the IU state with the electron hypothesis.
    // Keep the already propagated original-PV state and DCA until both the
    // fit and propagation succeed. The output uses the propagated track
    // covariance, following the original skimmer convention.
    auto refittedTrack = getTrackParCov(track);
    refittedTrack.setPID(o2::track::PID::Electron);
    o2::dataformats::DCA refittedDCA;
    if (!o2::base::Propagator::Instance()->propagateToDCABxByBz(refittedPV, refittedTrack, 2.f, matCorr, &refittedDCA)) {
      return PVRefitStatus::PropagationFailure;
    }

    // Both vertices are now usable for the same candidate. Reuse the original
    // propagation from row filling for the paired QA, then replace the full state.
    // Convert the signed differences from cm to micrometers for the delta histograms.
    fRegistry.fill(HIST("PVRefit/hOriginalDCAxy"), nPV, dcaAtPV.getY());
    fRegistry.fill(HIST("PVRefit/hRefittedDCAxy"), nPV, refittedDCA.getY());
    fRegistry.fill(HIST("PVRefit/hDeltaDCAxy"), nPV, (refittedDCA.getY() - dcaAtPV.getY()) * 1.e4f);
    fRegistry.fill(HIST("PVRefit/hOriginalDCAz"), nPV, dcaAtPV.getZ());
    fRegistry.fill(HIST("PVRefit/hRefittedDCAz"), nPV, refittedDCA.getZ());
    fRegistry.fill(HIST("PVRefit/hDeltaDCAz"), nPV, (refittedDCA.getZ() - dcaAtPV.getZ()) * 1.e4f);
    trackAtPV = refittedTrack;
    dcaAtPV = refittedDCA;
    return PVRefitStatus::Success;
  }

  template <bool isMC, typename TCollision, typename TTrack>
  void fillTrackTable(TCollision const& collision, TTrack const& track)
  {
    if (std::find(stored_trackIds.begin(), stored_trackIds.end(), std::pair<int, int>{collision.globalIndex(), track.globalIndex()}) == stored_trackIds.end()) {
      o2::dataformats::DCA mDcaInfoCov;
      mDcaInfoCov.set(999, 999, 999, 999, 999);
      auto trackParCov = getTrackParCov(track);
      trackParCov.setPID(o2::track::PID::Electron);
      mVtx.setPos({collision.posX(), collision.posY(), collision.posZ()});
      mVtx.setCov(collision.covXX(), collision.covXY(), collision.covYY(), collision.covXZ(), collision.covYZ(), collision.covZZ());
      bool isPropOK = o2::base::Propagator::Instance()->propagateToDCABxByBz(mVtx, trackParCov, 2.f, matCorr, &mDcaInfoCov);
      if (!isPropOK) {
        return;
      }
      // All electron selection and the minimum-electron requirement were
      // evaluated with the original PV. Only the stored track state changes here.
      if (doPVrefit) {
        const auto status = refitElectronPV(collision, track, trackParCov, mDcaInfoCov);
        fRegistry.fill(HIST("PVRefit/hStatus"), static_cast<int>(status));
      }
      float dcaXY = mDcaInfoCov.getY();
      float dcaZ = mDcaInfoCov.getZ();

      float pt_recalc = trackParCov.getPt();
      float eta_recalc = trackParCov.getEta();
      float phi_recalc = trackParCov.getPhi();
      o2::math_utils::bringTo02Pi(phi_recalc);

      float tofNSigmaEl = mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())];
      float beta = mapTOFBetaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())];
      float probaEl = mapProbaEl[std::make_pair(collision.globalIndex(), track.globalIndex())];

      bool isAssociatedToMPC = collision.globalIndex() == track.collisionId();
      float mcTunedTPCSignal = 0.f;
      if constexpr (isMC) {
        mcTunedTPCSignal = track.mcTunedTPCSignal();
      }

      emprimaryelectrons(collision.globalIndex(), track.globalIndex(), track.sign(),
                         pt_recalc, eta_recalc, phi_recalc,
                         dcaXY, dcaZ, trackParCov.getSigmaY2(), trackParCov.getSigmaZY(), trackParCov.getSigmaZ2(),
                         track.tpcNClsFindable(), track.tpcNClsFindableMinusFound(), track.tpcNClsFindableMinusPID(), track.tpcNClsFindableMinusCrossedRows(), track.tpcNClsShared(),
                         track.tpcChi2NCl(), track.tpcInnerParam(),
                         track.tpcSignal(), track.tpcNSigmaEl(), track.tpcNSigmaMu(), track.tpcNSigmaPi(), track.tpcNSigmaKa(), track.tpcNSigmaPr(),
                         beta, tofNSigmaEl,
                         track.itsClusterSizes(),
                         track.itsChi2NCl(), track.tofChi2(), track.detectorMap(),
                         isAssociatedToMPC, false, probaEl, track.flags(), mcTunedTPCSignal);

      emprimaryelectronscov(
        trackParCov.getX(),
        trackParCov.getAlpha(),
        trackParCov.getY(),
        trackParCov.getZ(),
        trackParCov.getSnp(),
        // trackParCov.getTgl(),
        // trackParCov.getSigmaY2(),
        // trackParCov.getSigmaZY(),
        // trackParCov.getSigmaZ2(),
        trackParCov.getSigmaSnpY(),
        trackParCov.getSigmaSnpZ(),
        trackParCov.getSigmaSnp2(),
        trackParCov.getSigmaTglY(),
        trackParCov.getSigmaTglZ(),
        trackParCov.getSigmaTglSnp(),
        trackParCov.getSigmaTgl2(),
        trackParCov.getSigma1PtY(),
        trackParCov.getSigma1PtZ(),
        trackParCov.getSigma1PtSnp(),
        trackParCov.getSigma1PtTgl(),
        trackParCov.getSigma1Pt2());

      stored_trackIds.emplace_back(std::pair<int, int>{collision.globalIndex(), track.globalIndex()});

      if (fillQAHistogram) {
        // uint32_t itsClusterSizes = track.itsClusterSizes();
        int total_cluster_size = 0, nl = 0;
        for (unsigned int layer = 0; layer < 7; layer++) {
          int cluster_size_per_layer = track.itsClsSizeInLayer(layer);
          if (cluster_size_per_layer > 0) {
            nl++;
          }
          total_cluster_size += cluster_size_per_layer;
        }

        int total_cluster_size_ib = 0, nl_ib = 0;
        for (unsigned int layer = 0; layer < 3; layer++) {
          int cluster_size_per_layer = track.itsClsSizeInLayer(layer);
          if (cluster_size_per_layer > 0) {
            nl_ib++;
          }
          total_cluster_size_ib += cluster_size_per_layer;
        }

        int total_cluster_size_ob = 0, nl_ob = 0;
        for (unsigned int layer = 3; layer < 7; layer++) {
          int cluster_size_per_layer = track.itsClsSizeInLayer(layer);
          if (cluster_size_per_layer > 0) {
            nl_ob++;
          }
          total_cluster_size_ob += cluster_size_per_layer;
        }

        fRegistry.fill(HIST("Track/hPt"), pt_recalc);
        fRegistry.fill(HIST("Track/hQoverPt"), track.sign() / pt_recalc);
        fRegistry.fill(HIST("Track/hEtaPhi"), phi_recalc, eta_recalc);
        fRegistry.fill(HIST("Track/hDCAxyz"), dcaXY, dcaZ);
        fRegistry.fill(HIST("Track/hDCAxyzSigma"), dcaXY / std::sqrt(trackParCov.getSigmaY2()), dcaZ / std::sqrt(trackParCov.getSigmaZ2()));
        fRegistry.fill(HIST("Track/hDCAxyRes_Pt"), pt_recalc, std::sqrt(trackParCov.getSigmaY2()) * 1e+4); // convert cm to um
        fRegistry.fill(HIST("Track/hDCAzRes_Pt"), pt_recalc, std::sqrt(trackParCov.getSigmaZ2()) * 1e+4);  // convert cm to um
        fRegistry.fill(HIST("Track/hNclsITS"), track.itsNCls());
        fRegistry.fill(HIST("Track/hNclsTPC"), track.tpcNClsFound());
        fRegistry.fill(HIST("Track/hNcrTPC"), track.tpcNClsCrossedRows());
        fRegistry.fill(HIST("Track/hTPCNcr2Nf"), track.tpcCrossedRowsOverFindableCls());
        fRegistry.fill(HIST("Track/hTPCNcls2Nf"), track.tpcFoundOverFindableCls());
        fRegistry.fill(HIST("Track/hTPCNclsShared"), track.pt(), track.tpcFractionSharedCls());
        fRegistry.fill(HIST("Track/hChi2TPC"), track.tpcChi2NCl());
        fRegistry.fill(HIST("Track/hChi2ITS"), track.itsChi2NCl());
        fRegistry.fill(HIST("Track/hChi2TOF"), track.tofChi2());
        fRegistry.fill(HIST("Track/hITSClusterMap"), track.itsClusterMap());
        fRegistry.fill(HIST("Track/hTPCdEdx"), track.tpcInnerParam(), track.tpcSignal());
        fRegistry.fill(HIST("Track/hTPCdEdxMC"), track.tpcInnerParam(), mcTunedTPCSignal);
        fRegistry.fill(HIST("Track/hTPCNsigmaEl"), track.tpcInnerParam(), track.tpcNSigmaEl());
        fRegistry.fill(HIST("Track/hTPCNsigmaMu"), track.tpcInnerParam(), track.tpcNSigmaMu());
        fRegistry.fill(HIST("Track/hTPCNsigmaPi"), track.tpcInnerParam(), track.tpcNSigmaPi());
        fRegistry.fill(HIST("Track/hTPCNsigmaKa"), track.tpcInnerParam(), track.tpcNSigmaKa());
        fRegistry.fill(HIST("Track/hTPCNsigmaPr"), track.tpcInnerParam(), track.tpcNSigmaPr());
        fRegistry.fill(HIST("Track/hTOFbeta"), trackParCov.getP(), beta);
        fRegistry.fill(HIST("Track/hTOFNsigmaEl"), track.tpcInnerParam(), tofNSigmaEl);
        // fRegistry.fill(HIST("Track/hTOFNsigmaMu"), track.tpcInnerParam(), track.tofNSigmaMu());
        // fRegistry.fill(HIST("Track/hTOFNsigmaPi"), track.tpcInnerParam(), track.tofNSigmaPi());
        // fRegistry.fill(HIST("Track/hTOFNsigmaKa"), track.tpcInnerParam(), track.tofNSigmaKa());
        // fRegistry.fill(HIST("Track/hTOFNsigmaPr"), track.tpcInnerParam(), track.tofNSigmaPr());
        fRegistry.fill(HIST("Track/hMeanClusterSizeITS"), trackParCov.getP(), static_cast<float>(total_cluster_size) / static_cast<float>(nl) * std::cos(std::atan(trackParCov.getTgl())));
        fRegistry.fill(HIST("Track/hMeanClusterSizeITSib"), trackParCov.getP(), static_cast<float>(total_cluster_size_ib) / static_cast<float>(nl_ib) * std::cos(std::atan(trackParCov.getTgl())));
        fRegistry.fill(HIST("Track/hMeanClusterSizeITSob"), trackParCov.getP(), static_cast<float>(total_cluster_size_ob) / static_cast<float>(nl_ob) * std::cos(std::atan(trackParCov.getTgl())));
        fRegistry.fill(HIST("Track/hProbElBDT"), track.tpcInnerParam(), probaEl);
      }
    }
  }

  template <bool withTTCA, typename TCollisions, typename TBCs, typename TTracks, typename TTrackAssoc>
  void calculateTOFNSigmaWithReassociation(TCollisions const& collisions, TBCs const&, TTracks const& tracks, TTrackAssoc const& trackIndices)
  {
    if (useTOFNSigmaDeltaBC) {
      if constexpr (withTTCA) {
        for (const auto& collision : collisions) {
          if (mapCollisionTime.find(collision.globalIndex()) == mapCollisionTime.end()) {
            continue;
          }
          auto bcCollision = collision.template bc_as<TBCs>();
          auto trackIdsThisCollision = trackIndices.sliceBy(trackIndicesPerCollision, collision.globalIndex());
          for (const auto& trackId : trackIdsThisCollision) {
            auto track = trackId.template track_as<TTracks>();
            if (!track.hasITS() || !track.hasTPC()) { // apply only minimal cut
              continue;
            }

            if (track.hasTOF() && track.has_collision()) { // TTCA may use orphan tracks.
              auto bcTrack = track.template collision_as<TCollisions>().template bc_as<TBCs>();
              float tofNSigmaEl = mTOFResponse->nSigma<o2::track::PID::Electron>(track.tofSignalInAnotherBC(bcTrack.globalBC(), bcCollision.globalBC()), track.tofExpMom(), track.length(), track.p(), track.eta(), mapCollisionTime[collision.globalIndex()], mapCollisionTimeError[collision.globalIndex()]);
              float beta = track.length() / (track.tofSignalInAnotherBC(bcTrack.globalBC(), bcCollision.globalBC()) - mapCollisionTime[collision.globalIndex()]) / (TMath::C() * 1e+2 * 1e-12);
              mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())] = tofNSigmaEl;
              mapTOFBetaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())] = beta;
              emtofs(collision.globalIndex(), track.globalIndex(), mapTOFBetaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())], mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())]);
            } else {
              mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())] = track.tofNSigmaEl();
              mapTOFBetaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())] = track.beta();
              emtofs(collision.globalIndex(), track.globalIndex(), mapTOFBetaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())], mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())]);
            }
          } // end of track loop
        } // end of collision loop
      } else {
        for (const auto& collision : collisions) {
          auto tracks_per_coll = tracks.sliceBy(perCol, collision.globalIndex());
          for (const auto& track : tracks_per_coll) {
            if (!track.hasITS() || !track.hasTPC()) { // apply only minimal cut
              continue;
            }
            mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())] = track.tofNSigmaEl();
            mapTOFBetaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())] = track.beta();
            emtofs(collision.globalIndex(), track.globalIndex(), mapTOFBetaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())], mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())]);
          }
        } // end of track loop
      } // end of collision loop
    } else {
      if constexpr (withTTCA) {
        for (const auto& collision : collisions) {
          auto trackIdsThisCollision = trackIndices.sliceBy(trackIndicesPerCollision, collision.globalIndex());
          for (const auto& trackId : trackIdsThisCollision) {
            auto track = trackId.template track_as<TTracks>();
            if (!track.hasITS() || !track.hasTPC()) { // apply only minimal cut
              continue;
            }
            mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())] = track.tofNSigmaEl();
            mapTOFBetaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())] = track.beta();
            emtofs(collision.globalIndex(), track.globalIndex(), mapTOFBetaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())], mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())]);
          } // end of track loop
        } // end of collision loop
      } else {
        for (const auto& collision : collisions) {
          auto tracks_per_coll = tracks.sliceBy(perCol, collision.globalIndex());
          for (const auto& track : tracks_per_coll) {
            if (!track.hasITS() || !track.hasTPC()) { // apply only minimal cut
              continue;
            }
            mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())] = track.tofNSigmaEl();
            mapTOFBetaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())] = track.beta();
            emtofs(collision.globalIndex(), track.globalIndex(), mapTOFBetaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())], mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())]);
          }
        } // end of track loop
      } // end of collision loop
    }
  }

  Preslice<aod::TrackAssoc> trackIndicesPerCollision = aod::track_association::collisionId;
  std::vector<std::pair<int, int>> stored_trackIds;
  Filter trackFilter = ncheckbit(aod::track::v001::detectorMap, (uint8_t)o2::aod::track::ITS) == true && ncheckbit(aod::track::v001::detectorMap, (uint8_t)o2::aod::track::TPC) == true;
  using MyFilteredTracks = soa::Filtered<MyTracks>;

  Partition<MyTracks> posTracks = o2::aod::track::signed1Pt > 0.f;
  Partition<MyTracks> negTracks = o2::aod::track::signed1Pt < 0.f;

  std::unordered_multimap<int, int> multiMapTracksPerCollision; // collisionId -> trackIds

  std::unordered_map<int, double> mapCollisionTime;
  std::unordered_map<int, double> mapCollisionTimeError;

  std::map<std::pair<int, int>, float> mapProbaEl;               // map pair(collisionId, trackId) -> probaEl
  std::map<std::pair<int, int>, float> mapTOFNsigmaReassociated; // map pair(collisionId, trackId) -> tof n sigma
  std::map<std::pair<int, int>, float> mapTOFBetaReassociated;   // map pair(collisionId, trackId) -> tof beta

  // ---------- for data ----------

  void processRec_SA(MyCollisions const& collisions, aod::BCsWithTimestamps const& bcs, MyFilteredTracks const& tracks)
  {
    stored_trackIds.reserve(tracks.size());

    initCCDB(bcs.iteratorAt(0));
    mTOFResponse->processSetup(bcs.iteratorAt(0));

    calculateTOFNSigmaWithReassociation<false>(collisions, bcs, tracks, nullptr);

    for (const auto& collision : collisions) {
      auto bc = collision.template foundBC_as<aod::BCsWithTimestamps>();
      initCCDB(bc);

      if (!collision.isSelected()) {
        continue;
      }

      auto tracks_per_coll = tracks.sliceBy(perCol, collision.globalIndex());
      for (const auto& track : tracks_per_coll) {
        fillMLPIDTable(collision, track);
        if (!checkTrack<false>(collision, track)) {
          continue;
        }
        if (!isElectron(collision, track)) {
          continue;
        }
        multiMapTracksPerCollision.insert(std::make_pair(collision.globalIndex(), track.globalIndex()));
      }
    } // end of collision loop

    for (const auto& collision : collisions) {
      int count_electrons = multiMapTracksPerCollision.count(collision.globalIndex());
      if (fillQAHistogram) {
        fRegistry.fill(HIST("Track/hNe"), count_electrons);
      }
      if (doPVrefit) {
        // The filtered view inherits the full join; recover all rows for PV accounting.
        preparePVRefit(collision, static_cast<MyTracks const&>(tracks), count_electrons > 0 && count_electrons >= minNelectron);
      }
      if (count_electrons >= minNelectron) {
        auto range_electrons = multiMapTracksPerCollision.equal_range(collision.globalIndex());
        for (auto it = range_electrons.first; it != range_electrons.second; it++) {
          auto track = tracks.rawIteratorAt(it->second);
          fillTrackTable<false>(collision, track);
        }
      }
    } // end of collision loop

    mapProbaEl.clear();
    multiMapTracksPerCollision.clear();
    stored_trackIds.clear();
    stored_trackIds.shrink_to_fit();

    mapCollisionTime.clear();
    mapCollisionTimeError.clear();
    mapTOFNsigmaReassociated.clear();
    mapTOFBetaReassociated.clear();
  }
  PROCESS_SWITCH(skimmerPrimaryElectron, processRec_SA, "process reconstructed info only", true); // standalone

  void processRec_TTCA(MyCollisions const& collisions, aod::BCsWithTimestamps const& bcs, MyTracks const& tracks, aod::TrackAssoc const& trackIndices)
  {
    stored_trackIds.reserve(tracks.size() * 2);

    initCCDB(bcs.iteratorAt(0));
    mTOFResponse->processSetup(bcs.iteratorAt(0));

    for (const auto& track : tracks) {
      if (mapCollisionTime.find(track.collisionId()) == mapCollisionTime.end()) {
        // LOGF(info, "track.collisionId() = %d, track.tofEvTime() = %f, track.tofEvTimeErr() = %f", track.collisionId(), track.tofEvTime(), track.tofEvTimeErr());
        mapCollisionTime[track.collisionId()] = track.tofEvTime();
        mapCollisionTimeError[track.collisionId()] = track.tofEvTimeErr();
      }
    }
    calculateTOFNSigmaWithReassociation<true>(collisions, bcs, tracks, trackIndices);

    for (const auto& collision : collisions) {
      auto bc = collision.template foundBC_as<aod::BCsWithTimestamps>();
      initCCDB(bc);

      if (!collision.isSelected()) {
        continue;
      }

      auto trackIdsThisCollision = trackIndices.sliceBy(trackIndicesPerCollision, collision.globalIndex());

      for (const auto& trackId : trackIdsThisCollision) {
        auto track = trackId.template track_as<MyTracks>();
        fillMLPIDTable(collision, track);
        if (!checkTrack<false>(collision, track)) {
          continue;
        }
        if (!isElectron(collision, track)) {
          continue;
        }
        multiMapTracksPerCollision.insert(std::make_pair(collision.globalIndex(), track.globalIndex()));
      }
    } // end of collision loop

    for (const auto& collision : collisions) {
      int count_electrons = multiMapTracksPerCollision.count(collision.globalIndex());
      if (fillQAHistogram) {
        fRegistry.fill(HIST("Track/hNe"), count_electrons);
      }
      if (doPVrefit) {
        preparePVRefit(collision, tracks, count_electrons > 0 && count_electrons >= minNelectron);
      }
      if (count_electrons >= minNelectron) {
        auto range_electrons = multiMapTracksPerCollision.equal_range(collision.globalIndex());
        for (auto it = range_electrons.first; it != range_electrons.second; it++) {
          auto track = tracks.rawIteratorAt(it->second);
          fillTrackTable<false>(collision, track);
        }
      }
    } // end of collision loop

    mapProbaEl.clear();
    multiMapTracksPerCollision.clear();
    stored_trackIds.clear();
    stored_trackIds.shrink_to_fit();
    mapCollisionTime.clear();
    mapCollisionTimeError.clear();
    mapTOFNsigmaReassociated.clear();
    mapTOFBetaReassociated.clear();
  }
  PROCESS_SWITCH(skimmerPrimaryElectron, processRec_TTCA, "process reconstructed info only", false); // with TTCA

  void processRec_SA_SWT(MyCollisionsWithSWT const& collisions, aod::BCsWithTimestamps const& bcs, MyFilteredTracks const& tracks)
  {
    stored_trackIds.reserve(tracks.size());
    initCCDB(bcs.iteratorAt(0));
    mTOFResponse->processSetup(bcs.iteratorAt(0));
    calculateTOFNSigmaWithReassociation<false>(collisions, bcs, tracks, nullptr);

    for (const auto& collision : collisions) {
      auto bc = collision.template foundBC_as<aod::BCsWithTimestamps>();
      initCCDB(bc);

      if (!collision.isSelected()) {
        continue;
      }

      if (collision.triggerMask_raw() == 0) {
        continue;
      }

      auto tracks_per_coll = tracks.sliceBy(perCol, collision.globalIndex());
      for (const auto& track : tracks_per_coll) {
        fillMLPIDTable(collision, track);
        if (!checkTrack<false>(collision, track)) {
          continue;
        }
        if (!isElectron(collision, track)) {
          continue;
        }
        multiMapTracksPerCollision.insert(std::make_pair(collision.globalIndex(), track.globalIndex()));
      }

    } // end of collision loop

    for (const auto& collision : collisions) {
      int count_electrons = multiMapTracksPerCollision.count(collision.globalIndex());
      if (fillQAHistogram) {
        fRegistry.fill(HIST("Track/hNe"), count_electrons);
      }
      if (doPVrefit) {
        // The filtered view inherits the full join; recover all rows for PV accounting.
        preparePVRefit(collision, static_cast<MyTracks const&>(tracks), count_electrons > 0 && count_electrons >= minNelectron);
      }
      if (count_electrons >= minNelectron) {
        auto range_electrons = multiMapTracksPerCollision.equal_range(collision.globalIndex());
        for (auto it = range_electrons.first; it != range_electrons.second; it++) {
          auto track = tracks.rawIteratorAt(it->second);
          fillTrackTable<false>(collision, track);
        }
      }
    } // end of collision loop

    mapProbaEl.clear();
    multiMapTracksPerCollision.clear();
    stored_trackIds.clear();
    stored_trackIds.shrink_to_fit();
    mapCollisionTime.clear();
    mapCollisionTimeError.clear();
    mapTOFNsigmaReassociated.clear();
    mapTOFBetaReassociated.clear();
  }
  PROCESS_SWITCH(skimmerPrimaryElectron, processRec_SA_SWT, "process reconstructed info only", false); // standalone with swt

  void processRec_TTCA_SWT(MyCollisionsWithSWT const& collisions, aod::BCsWithTimestamps const& bcs, MyTracks const& tracks, aod::TrackAssoc const& trackIndices)
  {
    stored_trackIds.reserve(tracks.size() * 2);
    initCCDB(bcs.iteratorAt(0));
    mTOFResponse->processSetup(bcs.iteratorAt(0));
    for (const auto& track : tracks) {
      if (mapCollisionTime.find(track.collisionId()) == mapCollisionTime.end()) {
        // LOGF(info, "track.collisionId() = %d, track.tofEvTime() = %f, track.tofEvTimeErr() = %f", track.collisionId(), track.tofEvTime(), track.tofEvTimeErr());
        mapCollisionTime[track.collisionId()] = track.tofEvTime();
        mapCollisionTimeError[track.collisionId()] = track.tofEvTimeErr();
      }
    }
    calculateTOFNSigmaWithReassociation<true>(collisions, bcs, tracks, trackIndices);

    for (const auto& collision : collisions) {
      auto bc = collision.template foundBC_as<aod::BCsWithTimestamps>();
      initCCDB(bc);

      if (!collision.isSelected()) {
        continue;
      }
      if (collision.triggerMask_raw() == 0) {
        continue;
      }

      auto trackIdsThisCollision = trackIndices.sliceBy(trackIndicesPerCollision, collision.globalIndex());

      for (const auto& trackId : trackIdsThisCollision) {
        auto track = trackId.template track_as<MyTracks>();
        fillMLPIDTable(collision, track);
        if (!checkTrack<false>(collision, track)) {
          continue;
        }
        if (!isElectron(collision, track)) {
          continue;
        }
        multiMapTracksPerCollision.insert(std::make_pair(collision.globalIndex(), track.globalIndex()));
      }
    } // end of collision loop

    for (const auto& collision : collisions) {
      int count_electrons = multiMapTracksPerCollision.count(collision.globalIndex());
      if (fillQAHistogram) {
        fRegistry.fill(HIST("Track/hNe"), count_electrons);
      }
      if (doPVrefit) {
        preparePVRefit(collision, tracks, count_electrons > 0 && count_electrons >= minNelectron);
      }
      if (count_electrons >= minNelectron) {
        auto range_electrons = multiMapTracksPerCollision.equal_range(collision.globalIndex());
        for (auto it = range_electrons.first; it != range_electrons.second; it++) {
          auto track = tracks.rawIteratorAt(it->second);
          fillTrackTable<false>(collision, track);
        }
      }
    } // end of collision loop

    mapProbaEl.clear();
    multiMapTracksPerCollision.clear();
    stored_trackIds.clear();
    stored_trackIds.shrink_to_fit();
    mapCollisionTime.clear();
    mapCollisionTimeError.clear();
    mapTOFNsigmaReassociated.clear();
    mapTOFBetaReassociated.clear();
  }
  PROCESS_SWITCH(skimmerPrimaryElectron, processRec_TTCA_SWT, "process reconstructed info only", false); // with TTCA with swt

  // ---------- for MC ----------

  using MyFilteredTracksMC = soa::Filtered<MyTracksMC>;
  Partition<MyTracksMC> posTracksMC = o2::aod::track::signed1Pt > 0.f;
  Partition<MyTracksMC> negTracksMC = o2::aod::track::signed1Pt < 0.f;
  void processMC_SA(soa::Join<MyCollisions, aod::McCollisionLabels> const& collisions, aod::McCollisions const&, aod::BCsWithTimestamps const& bcs, MyFilteredTracksMC const& tracks, aod::McParticles const&)
  {
    stored_trackIds.reserve(tracks.size());
    initCCDB(bcs.iteratorAt(0));
    mTOFResponse->processSetup(bcs.iteratorAt(0));
    calculateTOFNSigmaWithReassociation<false>(collisions, bcs, tracks, nullptr);

    for (const auto& collision : collisions) {
      if (!collision.has_mcCollision()) {
        continue;
      }
      auto bc = collision.template foundBC_as<aod::BCsWithTimestamps>();
      initCCDB(bc);

      if (!collision.isSelected()) {
        continue;
      }

      auto tracks_per_coll = tracks.sliceBy(perCol, collision.globalIndex());
      for (const auto& track : tracks_per_coll) {
        fillMLPIDTable(collision, track);
        if (!checkTrack<true>(collision, track)) {
          continue;
        }
        if (!isElectron(collision, track)) {
          continue;
        }
        multiMapTracksPerCollision.insert(std::make_pair(collision.globalIndex(), track.globalIndex()));
      }
    } // end of collision loop

    for (const auto& collision : collisions) {
      int count_electrons = multiMapTracksPerCollision.count(collision.globalIndex());
      if (fillQAHistogram) {
        fRegistry.fill(HIST("Track/hNe"), count_electrons);
      }
      if (doPVrefit) {
        // The filtered view inherits the full join; recover all rows for PV accounting.
        preparePVRefit(collision, static_cast<MyTracksMC const&>(tracks), count_electrons > 0 && count_electrons >= minNelectron);
      }
      if (count_electrons >= minNelectron) {
        auto range_electrons = multiMapTracksPerCollision.equal_range(collision.globalIndex());
        for (auto it = range_electrons.first; it != range_electrons.second; it++) {
          auto track = tracks.rawIteratorAt(it->second);
          fillTrackTable<true>(collision, track);
        }
      }
    } // end of collision loop

    mapProbaEl.clear();
    multiMapTracksPerCollision.clear();
    stored_trackIds.clear();
    stored_trackIds.shrink_to_fit();
    mapCollisionTime.clear();
    mapCollisionTimeError.clear();
    mapTOFNsigmaReassociated.clear();
    mapTOFBetaReassociated.clear();
  }
  PROCESS_SWITCH(skimmerPrimaryElectron, processMC_SA, "process reconstructed and MC info ", false);

  void processMC_TTCA(soa::Join<MyCollisions, aod::McCollisionLabels> const& collisions, aod::McCollisions const&, aod::BCsWithTimestamps const& bcs, MyTracksMC const& tracks, aod::TrackAssoc const& trackIndices, aod::McParticles const&)
  {
    stored_trackIds.reserve(tracks.size() * 2);
    initCCDB(bcs.iteratorAt(0));
    mTOFResponse->processSetup(bcs.iteratorAt(0));
    for (const auto& track : tracks) {
      if (mapCollisionTime.find(track.collisionId()) == mapCollisionTime.end()) {
        // LOGF(info, "track.collisionId() = %d, track.tofEvTime() = %f, track.tofEvTimeErr() = %f", track.collisionId(), track.tofEvTime(), track.tofEvTimeErr());
        mapCollisionTime[track.collisionId()] = track.tofEvTime();
        mapCollisionTimeError[track.collisionId()] = track.tofEvTimeErr();
      }
    }
    calculateTOFNSigmaWithReassociation<true>(collisions, bcs, tracks, trackIndices);

    for (const auto& collision : collisions) {
      if (!collision.has_mcCollision()) {
        continue;
      }
      auto bc = collision.template foundBC_as<aod::BCsWithTimestamps>();
      initCCDB(bc);

      if (!collision.isSelected()) {
        continue;
      }

      auto trackIdsThisCollision = trackIndices.sliceBy(trackIndicesPerCollision, collision.globalIndex());

      for (const auto& trackId : trackIdsThisCollision) {
        auto track = trackId.template track_as<MyTracksMC>();
        fillMLPIDTable(collision, track);
        if (!checkTrack<true>(collision, track)) {
          continue;
        }
        if (!isElectron(collision, track)) {
          continue;
        }
        multiMapTracksPerCollision.insert(std::make_pair(collision.globalIndex(), track.globalIndex()));
      }
    } // end of collision loop

    for (const auto& collision : collisions) {
      int count_electrons = multiMapTracksPerCollision.count(collision.globalIndex());
      if (fillQAHistogram) {
        fRegistry.fill(HIST("Track/hNe"), count_electrons);
      }
      if (doPVrefit) {
        preparePVRefit(collision, tracks, count_electrons > 0 && count_electrons >= minNelectron);
      }
      if (count_electrons >= minNelectron) {
        auto range_electrons = multiMapTracksPerCollision.equal_range(collision.globalIndex());
        for (auto it = range_electrons.first; it != range_electrons.second; it++) {
          auto track = tracks.rawIteratorAt(it->second);
          fillTrackTable<true>(collision, track);
        }
      }
    } // end of collision loop

    mapProbaEl.clear();
    multiMapTracksPerCollision.clear();
    stored_trackIds.clear();
    stored_trackIds.shrink_to_fit();
    mapCollisionTime.clear();
    mapCollisionTimeError.clear();
    mapTOFNsigmaReassociated.clear();
    mapTOFBetaReassociated.clear();
  }
  PROCESS_SWITCH(skimmerPrimaryElectron, processMC_TTCA, "process reconstructed info only", false); // with TTCA
};

struct prefilterPrimaryElectron {
  Produces<aod::EMPrimaryElectronsPrefilterBit> ele_pfb;

  SliceCache cache;
  Preslice<aod::TracksIU> perCol_track = o2::aod::track::collisionId;
  PresliceUnsorted<aod::EMPrimaryElectrons> perCol_ele = o2::aod::emprimaryelectron::collisionId;

  // CCDB options
  Configurable<std::string> ccdburl{"ccdb-url", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
  Configurable<std::string> grpPath{"grpPath", "GLO/GRP/GRP", "Path of the grp file"};
  Configurable<std::string> grpmagPath{"grpmagPath", "GLO/Config/GRPMagField", "CCDB path of the GRPMagField object"};
  Configurable<std::string> lutPath{"lutPath", "GLO/Param/MatLUT", "Path of the Lut parametrization"};
  Configurable<std::string> mVtxPath{"mVtxPath", "GLO/Calib/MeanVertex", "Path of the mean vertex file"};
  Configurable<bool> skipGRPOquery{"skipGRPOquery", true, "skip grpo query"};

  // Operation and minimisation criteria
  Configurable<double> d_bz_input{"d_bz", -999, "bz field, -999 is automatic"};

  Configurable<bool> fillQAHistogram{"fillQAHistogram", false, "flag to fill QA histograms"};
  Configurable<float> max_dcaxy{"max_dcaxy", 1.0, "DCAxy To PV for loose track sample"};
  Configurable<float> max_dcaz{"max_dcaz", 1.0, "DCAz To PV for loose track sample"};
  Configurable<float> minpt{"minpt", 0.01, "min pt for ITS-TPC track"};
  Configurable<float> maxeta{"maxeta", 0.9, "eta acceptance for loose track sample"};
  Configurable<int> min_ncluster_tpc{"min_ncluster_tpc", 0, "min ncluster tpc"};
  Configurable<int> mincrossedrows{"mincrossedrows", 40, "min crossed rows"};
  Configurable<float> max_frac_shared_clusters_tpc{"max_frac_shared_clusters_tpc", 0.7f, "max fraction of shared clusters in TPC"};
  Configurable<float> min_tpc_cr_findable_ratio{"min_tpc_cr_findable_ratio", 0.8, "min. TPC Ncr/Nf ratio"};
  Configurable<float> maxchi2tpc{"maxchi2tpc", 5.0, "max chi2/NclsTPC"};
  Configurable<float> maxchi2its{"maxchi2its", 36.0, "max chi2/NclsITS"};
  Configurable<int> min_ncluster_its{"min_ncluster_its", 2, "min ncluster its"};
  Configurable<int> min_ncluster_itsib{"min_ncluster_itsib", 1, "min ncluster itsib"};
  Configurable<float> minTPCNsigmaEl{"minTPCNsigmaEl", -2.0, "min. TPC n sigma for electron inclusion"};
  Configurable<float> maxTPCNsigmaEl{"maxTPCNsigmaEl", 3.0, "max. TPC n sigma for electron inclusion"};
  Configurable<float> maxTOFNsigmaEl{"maxTOFNsigmaEl", 3.0, "max. TOF n sigma for electron inclusion"}; // TOFif
  Configurable<float> minTPCNsigmaMu{"minTPCNsigmaMu", 0.0, "min. TPC n sigma for muon exclusion"};
  Configurable<float> maxTPCNsigmaMu{"maxTPCNsigmaMu", 0.0, "max. TPC n sigma for muon exclusion"};
  Configurable<float> maxTPCNsigmaPi{"maxTPCNsigmaPi", 0, "max. TPC n sigma for pion exclusion"};
  Configurable<float> minTPCNsigmaPi{"minTPCNsigmaPi", 0, "min. TPC n sigma for pion exclusion"};
  Configurable<float> maxTPCNsigmaKa{"maxTPCNsigmaKa", 0, "max. TPC n sigma for kaon exclusion"};
  Configurable<float> minTPCNsigmaKa{"minTPCNsigmaKa", 0, "min. TPC n sigma for kaon exclusion"};
  Configurable<float> maxTPCNsigmaPr{"maxTPCNsigmaPr", 0, "max. TPC n sigma for proton exclusion"};
  Configurable<float> minTPCNsigmaPr{"minTPCNsigmaPr", 0, "min. TPC n sigma for proton exclusion"};
  Configurable<float> min_pin_for_pion_rejection{"min_pin_for_pion_rejection", 0.0, "pion rejection is applied above this pin"}; // this is used only in TOFreq
  Configurable<float> max_pin_for_pion_rejection{"max_pin_for_pion_rejection", 0.5, "pion rejection is applied below this pin"};
  Configurable<float> slope{"slope", 0.0185, "slope for m vs. phiv"};
  Configurable<float> intercept{"intercept", -0.0280, "intercept for m vs. phiv"};
  Configurable<float> maxMeanITSClusterSize{"maxMeanITSClusterSize", 16, "max <ITS cluster size> x cos(lambda)"};
  // Configurable<bool> useTOFNSigmaDeltaBC{"useTOFNSigmaDeltaBC", false, "Flag to shift delta BC for TOF n sigma (only with TTCA)"};

  Configurable<bool> usePIDML{"usePIDML", false, "Flag to use PID ML"};
  Configurable<std::vector<double>> binsMl{"binsMl", std::vector<double>{0.1, 0.15, 0.2, 0.25, 0.4, 0.8, 1.6, 2.0, 20}, "Bin limits for ML application"};
  Configurable<std::vector<double>> cutsMl{"cutsMl", std::vector<double>{0.85, 0.85, 0.6, 0.6, 0.7, 0.7, 0.6, 0.6}, "ML cuts per bin"};
  Configurable<std::string> nameBinningFeature{"nameBinningFeature", "tpcInnerParam", "Names of ML model binning feature"};

  o2::analysis::MlResponseO2Track<float> mlResponseSingleTrack;
  HistogramRegistry fRegistry{"output", {}, OutputObjHandlingPolicy::AnalysisObject, false, false};
  const std::vector<float> max_mee_vec{0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.14};

  int mRunNumber;
  float d_bz;
  Service<o2::ccdb::BasicCCDBManager> ccdb;
  // o2::base::Propagator::MatCorrType matCorr = o2::base::Propagator::MatCorrType::USEMatCorrNONE;
  o2::base::Propagator::MatCorrType matCorr = o2::base::Propagator::MatCorrType::USEMatCorrLUT;
  o2::dataformats::VertexBase mVtx;
  const o2::dataformats::MeanVertexObject* mMeanVtx = nullptr;
  o2::base::MatLayerCylSet* lut = nullptr;

  void init(InitContext& initContext)
  {
    mRunNumber = 0;
    d_bz = 0;

    ccdb->setURL(ccdburl);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setFatalWhenNull(false);

    if (!doprocessDummy && fillQAHistogram) {
      addHistograms();
    }

    // BDT files are inherited from skimmer-primary-electron task above.
    getTaskOptionValue(initContext, "skimmer-primary-electron", "usePIDML", usePIDML.value, true);
    // getTaskOptionValue(initContext, "skimmer-primary-electron", "useTOFNSigmaDeltaBC", useTOFNSigmaDeltaBC.value, true);

    if (usePIDML) {
      getTaskOptionValue(initContext, "skimmer-primary-electron", "binsMl.value", binsMl.value, true);
      // getTaskOptionValue(initContext, "skimmer-primary-electron", "cutsMl.value", cutsMl.value, true);
      getTaskOptionValue(initContext, "skimmer-primary-electron", "nameBinningFeature", nameBinningFeature.value, true);
    }

    if (usePIDML) {
      static constexpr int NClassesMl = 2;
      const std::vector<int> cutDirMl = {o2::cuts_ml::CutNot, o2::cuts_ml::CutSmaller};
      const std::vector<std::string> labelsClasses = {"Background", "Signal"};
      const uint32_t nBinsMl = binsMl.value.size() - 1;
      const std::vector<std::string> labelsBins(nBinsMl, "bin");
      std::vector<std::array<double, NClassesMl>> cutsMlArr(nBinsMl);
      for (uint32_t i = 0; i < nBinsMl; i++) {
        cutsMlArr[i][0] = 0.0;
        cutsMlArr[i][1] = cutsMl.value[i];
      }
      o2::framework::LabeledArray<double> cutsMl = {cutsMlArr.front().data(), nBinsMl, NClassesMl, labelsBins, labelsClasses};

      mlResponseSingleTrack.configure(binsMl.value, cutsMl, cutDirMl, NClassesMl);

      // if (loadModelsFromCCDB) {
      //   ccdbApi.init(ccdburl);
      //   mlResponseSingleTrack.setModelPathsCCDB(onnxFileNames.value, ccdbApi, onnxPathsCCDB.value, timestampCCDB.value);
      // } else {
      //   mlResponseSingleTrack.setModelPathsLocal(onnxFileNames.value);
      // }
      // mlResponseSingleTrack.cacheInputFeaturesIndices(namesInputFeatures);
      mlResponseSingleTrack.cacheBinningIndex(nameBinningFeature);
      // mlResponseSingleTrack.init(enableOptimizations.value);
      // mlResponseSingleTrack.useReassociatedTOF(useTOFNSigmaDeltaBC.value);
    } // end of PID ML
  }

  void addHistograms()
  {
    fRegistry.add("Track/hPt", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);
    fRegistry.add("Track/hEtaPhi", "#eta vs. #varphi;#varphi (rad.);#eta", kTH2F, {{90, 0, 2 * M_PI}, {40, -1.0f, 1.0f}}, false);
    fRegistry.add("Track/hTPCNsigmaEl", "loose track TPC PID", kTH2F, {{1000, 0.f, 10}, {100, -5, +5}});
    fRegistry.add("Track/hTOFNsigmaEl", "loose track TOF PID", kTH2F, {{1000, 0.f, 10}, {100, -5, +5}});
    fRegistry.add("Track/hProbElBDT", "BDT score", kTH2F, {{1000, 0.f, 10}, {100, 0, 1}});
    fRegistry.add("Pair/before/uls/hMvsPt", "mass vs. pT;m_{ee} (GeV/c^{2});p_{T,ee} (GeV/c)", kTH2F, {{500, 0, 0.5}, {100, 0, 1}});
    fRegistry.add("Pair/before/uls/hMvsPhiV", "mass vs. phiv;#varphi_{V} (rad.);m_{ee} (GeV/c^{2})", kTH2F, {{90, 0.f, M_PI}, {100, 0, 0.1}});
    fRegistry.addClone("Pair/before/uls/", "Pair/before/lspp/");
    fRegistry.addClone("Pair/before/uls/", "Pair/before/lsmm/");
    fRegistry.addClone("Pair/before/", "Pair/after/");
  }

  void initCCDB(aod::BCsWithTimestamps::iterator const& bc)
  {
    if (mRunNumber == bc.runNumber()) {
      return;
    }

    // load matLUT for this timestamp
    if (!lut) {
      LOG(info) << "Loading material look-up table for timestamp: " << bc.timestamp();
      lut = o2::base::MatLayerCylSet::rectifyPtrFromFile(ccdb->getForTimeStamp<o2::base::MatLayerCylSet>(lutPath, bc.timestamp()));
    } else {
      LOG(info) << "Material look-up table already in place. Not reloading.";
    }

    // In case override, don't proceed, please - no CCDB access required
    if (d_bz_input > -990) {
      d_bz = d_bz_input;
      o2::parameters::GRPMagField grpmag;
      if (std::fabs(d_bz) > 1e-5) {
        grpmag.setL3Current(30000.f / (d_bz / 5.0f));
      }
      o2::base::Propagator::initFieldFromGRP(&grpmag);
      o2::base::Propagator::Instance()->setMatLUT(lut);
      mMeanVtx = ccdb->getForTimeStamp<o2::dataformats::MeanVertexObject>(mVtxPath, bc.timestamp());
      mRunNumber = bc.runNumber();
      return;
    }

    auto run3grp_timestamp = bc.timestamp();
    o2::parameters::GRPObject* grpo = 0x0;
    o2::parameters::GRPMagField* grpmag = 0x0;
    if (!skipGRPOquery)
      grpo = ccdb->getForTimeStamp<o2::parameters::GRPObject>(grpPath, run3grp_timestamp);
    if (grpo) {
      o2::base::Propagator::initFieldFromGRP(grpo);
      o2::base::Propagator::Instance()->setMatLUT(lut);
      mMeanVtx = ccdb->getForTimeStamp<o2::dataformats::MeanVertexObject>(mVtxPath, bc.timestamp());
      // Fetch magnetic field from ccdb for current collision
      d_bz = grpo->getNominalL3Field();
      LOG(info) << "Retrieved GRP for timestamp " << run3grp_timestamp << " with magnetic field of " << d_bz << " kZG";
    } else {
      grpmag = ccdb->getForTimeStamp<o2::parameters::GRPMagField>(grpmagPath, run3grp_timestamp);
      if (!grpmag) {
        LOG(fatal) << "Got nullptr from CCDB for path " << grpmagPath << " of object GRPMagField and " << grpPath << " of object GRPObject for timestamp " << run3grp_timestamp;
      }
      o2::base::Propagator::initFieldFromGRP(grpmag);
      o2::base::Propagator::Instance()->setMatLUT(lut);
      mMeanVtx = ccdb->getForTimeStamp<o2::dataformats::MeanVertexObject>(mVtxPath, bc.timestamp());
      // Fetch magnetic field from ccdb for current collision
      d_bz = std::lround(5.f * grpmag->getL3Current() / 30000.f);
      LOG(info) << "Retrieved GRP for timestamp " << run3grp_timestamp << " with magnetic field of " << d_bz << " kZG";
    }
    mRunNumber = bc.runNumber();
  }

  o2::base::Propagator::MatCorrType noMatCorr = o2::base::Propagator::MatCorrType::USEMatCorrNONE;

  template <typename TCollision, typename TTrack>
  bool checkTrack(TCollision const& collision, TTrack const& track)
  {
    if (!track.hasITS() || !track.hasTPC()) {
      return false;
    }
    if (track.itsChi2NCl() > maxchi2its) {
      return false;
    }
    if (track.itsNCls() < min_ncluster_its) {
      return false;
    }
    if (track.itsNClsInnerBarrel() < min_ncluster_itsib) {
      return false;
    }

    // if (track.tpcNSigmaEl() < minTPCNsigmaEl || maxTPCNsigmaEl < track.tpcNSigmaEl()) {
    //   return false;
    // }

    if (track.tpcNClsFound() < min_ncluster_tpc) {
      return false;
    }
    if (track.tpcNClsCrossedRows() < mincrossedrows) {
      return false;
    }
    if (track.tpcCrossedRowsOverFindableCls() < min_tpc_cr_findable_ratio) {
      return false;
    }
    if (track.tpcFractionSharedCls() > max_frac_shared_clusters_tpc) {
      return false;
    }
    if (track.tpcChi2NCl() > maxchi2tpc) {
      return false;
    }

    o2::dataformats::DCA mDcaInfoCov;
    mDcaInfoCov.set(999, 999, 999, 999, 999);
    auto trackParCov = getTrackParCov(track);
    trackParCov.setPID(o2::track::PID::Electron);
    mVtx.setPos({collision.posX(), collision.posY(), collision.posZ()});
    mVtx.setCov(collision.covXX(), collision.covXY(), collision.covYY(), collision.covXZ(), collision.covYZ(), collision.covZZ());
    bool isPropOK = o2::base::Propagator::Instance()->propagateToDCABxByBz(mVtx, trackParCov, 2.f, matCorr, &mDcaInfoCov);
    if (!isPropOK) {
      return false;
    }
    float dcaXY = mDcaInfoCov.getY();
    float dcaZ = mDcaInfoCov.getZ();

    if (std::fabs(dcaXY) > max_dcaxy || std::fabs(dcaZ) > max_dcaz) {
      return false;
    }

    if (trackParCov.getPt() < minpt || std::fabs(trackParCov.getEta()) > maxeta) {
      return false;
    }

    int total_cluster_size = 0, nl = 0;
    for (unsigned int layer = 0; layer < 7; layer++) {
      int cluster_size_per_layer = track.itsClsSizeInLayer(layer);
      if (cluster_size_per_layer > 0) {
        nl++;
      }
      total_cluster_size += cluster_size_per_layer;
    }

    if (maxMeanITSClusterSize < static_cast<float>(total_cluster_size) / static_cast<float>(nl) * std::cos(std::atan(trackParCov.getTgl()))) {
      return false;
    }

    return true;
  }

  template <typename TCollision, typename TTrack>
  bool isElectron(TCollision const& collision, TTrack const& track)
  {
    if (usePIDML) {
      if (isElectron_TOFif(track, collision)) {
        auto trackParCov = getTrackParCov(track);
        // trackParCov.setPID(o2::track::PID::Electron);
        // o2::dataformats::DCA mDcaInfoCov;
        // mDcaInfoCov.set(999, 999, 999, 999, 999);
        // mVtx.setPos({collision.posX(), collision.posY(), collision.posZ()});
        // mVtx.setCov(collision.covXX(), collision.covXY(), collision.covYY(), collision.covXZ(), collision.covYZ(), collision.covZZ());
        // bool isPropOK = o2::base::Propagator::Instance()->propagateToDCABxByBz(mVtx, trackParCov, 2.f, matCorr, &mDcaInfoCov);
        // if (!isPropOK) {
        //   probaEl = 0.0;
        //   return false;
        // }
        // std::vector<float> inputFeatures = mlResponseSingleTrack.getInputFeatures(track, trackParCov, collision, mapTOFBetaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())], mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())]);
        float binningFeature = mlResponseSingleTrack.getBinningFeature(track, trackParCov, collision, mapTOFBetaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())], mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())]);

        int pbin = lower_bound(binsMl.value.begin(), binsMl.value.end(), binningFeature) - binsMl.value.begin() - 1;
        if (pbin < 0) {
          pbin = 0;
        } else if (static_cast<int>(binsMl.value.size()) - 2 < pbin) {
          pbin = static_cast<int>(binsMl.value.size()) - 2;
        }
        // LOGF(info, "track.tpcInnerParam() = %f (GeV/c), pbin = %d", track.tpcInnerParam(), pbin);

        return mapProbaEl[std::make_pair(collision.globalIndex(), track.globalIndex())] > cutsMl.value[pbin];
      } else {
        return false;
      }
    } else {
      return isElectron_TPChadrej(track, collision) || isElectron_TOFreq(track, collision);
    }
  }

  template <typename TTrack, typename TCollision>
  bool isElectron_TOFif(TTrack const& track, TCollision const& collision)
  {
    // collisionId must be collisionId after reassociation.
    // track.tofSignalInAnotherBC(bcTrack.globalBC(), bcCascade.globalBC())
    float tofNSigmaEl = mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())];
    bool is_EL_TPC = minTPCNsigmaEl < track.tpcNSigmaEl() && track.tpcNSigmaEl() < maxTPCNsigmaEl;
    bool is_EL_TOF = track.hasTOF() ? (std::fabs(tofNSigmaEl) < maxTOFNsigmaEl) : true; // TOFif
    return is_EL_TPC && is_EL_TOF;
  }

  template <typename TTrack, typename TCollision>
  bool isElectron_TPChadrej(TTrack const& track, TCollision const& collision)
  {
    float tofNSigmaEl = mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())];

    if (track.tpcNSigmaEl() < minTPCNsigmaEl || maxTPCNsigmaEl < track.tpcNSigmaEl()) {
      return false;
    }
    if (minTPCNsigmaMu < track.tpcNSigmaMu() && track.tpcNSigmaMu() < maxTPCNsigmaMu) {
      return false;
    }
    if (minTPCNsigmaPi < track.tpcNSigmaPi() && track.tpcNSigmaPi() < maxTPCNsigmaPi && track.tpcInnerParam() < max_pin_for_pion_rejection) {
      return false;
    }
    if (minTPCNsigmaKa < track.tpcNSigmaKa() && track.tpcNSigmaKa() < maxTPCNsigmaKa) {
      return false;
    }
    if (minTPCNsigmaPr < track.tpcNSigmaPr() && track.tpcNSigmaPr() < maxTPCNsigmaPr) {
      return false;
    }
    if (track.hasTOF() && (maxTOFNsigmaEl < std::fabs(tofNSigmaEl))) {
      return false;
    }
    return true;
  }

  template <typename TTrack, typename TCollision>
  bool isElectron_TOFreq(TTrack const& track, TCollision const& collision)
  {
    float tofNSigmaEl = mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())];

    if (minTPCNsigmaPi < track.tpcNSigmaPi() && track.tpcNSigmaPi() < maxTPCNsigmaPi && (min_pin_for_pion_rejection < track.tpcInnerParam() && track.tpcInnerParam() < max_pin_for_pion_rejection)) {
      return false;
    }
    return minTPCNsigmaEl < track.tpcNSigmaEl() && track.tpcNSigmaEl() < maxTPCNsigmaEl && std::fabs(tofNSigmaEl) < maxTOFNsigmaEl;
  }

  template <int loose_track_sign, typename TCollision, typename TTrack1, typename TTrack2>
  bool reconstructPC(TCollision const& collision, TTrack1 const& ele, TTrack2 const& pos)
  {
    float mee = 0, phiv = 0;
    o2::dataformats::DCA mDcaInfoCov;
    mDcaInfoCov.set(999, 999, 999, 999, 999);
    std::array<float, 3> pVec_recalc = {0, 0, 0}; // px, py, pz
    mVtx.setPos({collision.posX(), collision.posY(), collision.posZ()});
    mVtx.setCov(collision.covXX(), collision.covXY(), collision.covYY(), collision.covXZ(), collision.covYZ(), collision.covZZ());

    if constexpr (loose_track_sign > 0) { // positive track is loose track
      auto trackParCov = getTrackParCov(pos);
      trackParCov.setPID(o2::track::PID::Electron);
      bool isPropOK = o2::base::Propagator::Instance()->propagateToDCABxByBz(mVtx, trackParCov, 2.f, matCorr, &mDcaInfoCov);
      if (!isPropOK) {
        return false;
      }
      getPxPyPz(trackParCov, pVec_recalc);

      ROOT::Math::PtEtaPhiMVector v1(ele.pt(), ele.eta(), ele.phi(), o2::constants::physics::MassElectron);
      ROOT::Math::PtEtaPhiMVector v2(trackParCov.getPt(), trackParCov.getEta(), trackParCov.getPhi(), o2::constants::physics::MassElectron);
      ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
      mee = v12.M();
      phiv = o2::aod::pwgem::dilepton::utils::pairutil::getPhivPair(pVec_recalc[0], pVec_recalc[1], pVec_recalc[2], ele.px(), ele.py(), ele.pz(), pos.sign(), ele.sign(), d_bz);
    } else {
      auto trackParCov = getTrackParCov(ele);
      trackParCov.setPID(o2::track::PID::Electron);
      bool isPropOK = o2::base::Propagator::Instance()->propagateToDCABxByBz(mVtx, trackParCov, 2.f, matCorr, &mDcaInfoCov);
      if (!isPropOK) {
        return false;
      }
      getPxPyPz(trackParCov, pVec_recalc);

      ROOT::Math::PtEtaPhiMVector v1(trackParCov.getPt(), trackParCov.getEta(), trackParCov.getPhi(), o2::constants::physics::MassElectron);
      ROOT::Math::PtEtaPhiMVector v2(pos.pt(), pos.eta(), pos.phi(), o2::constants::physics::MassElectron);
      ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
      mee = v12.M();
      phiv = o2::aod::pwgem::dilepton::utils::pairutil::getPhivPair(pos.px(), pos.py(), pos.pz(), pVec_recalc[0], pVec_recalc[1], pVec_recalc[2], pos.sign(), ele.sign(), d_bz);
    }

    if (mee < slope * phiv + intercept) {
      return true;
    } else {
      return false;
    }
  }

  std::map<std::pair<int, int>, float> mapProbaEl;               // map pair(collisionId, trackId) -> probaEl
  std::map<std::pair<int, int>, float> mapTOFNsigmaReassociated; // map pair(collisionId, trackId) -> tof n sigma
  std::map<std::pair<int, int>, float> mapTOFBetaReassociated;   // map pair(collisionId, trackId) -> tof beta

  Preslice<aod::TrackAssoc> trackIndicesPerCollision = aod::track_association::collisionId;

  Filter trackFilter = ncheckbit(aod::track::v001::detectorMap, (uint8_t)o2::aod::track::ITS) == true && ncheckbit(aod::track::v001::detectorMap, (uint8_t)o2::aod::track::TPC) == true;
  using MyFilteredTracks = soa::Filtered<MyTracks>;
  Partition<MyFilteredTracks> posTracks = o2::aod::track::signed1Pt > 0.f;
  Partition<MyFilteredTracks> negTracks = o2::aod::track::signed1Pt < 0.f;

  Partition<aod::EMPrimaryElectrons> positrons = o2::aod::emprimaryelectron::sign > static_cast<int8_t>(0);
  Partition<aod::EMPrimaryElectrons> electrons = o2::aod::emprimaryelectron::sign < static_cast<int8_t>(0);

  void processPrefilter_TTCA(MyCollisions const& collisions, aod::BCsWithTimestamps const&, MyTracks const&, aod::EMPrimaryElectrons const& primaryelectrons, aod::TrackAssoc const& trackIndices, aod::EMTOFNSigmas const& emtofs, aod::EMMLPIDs const& emmlpids)
  {
    for (const auto& emtof : emtofs) {
      mapTOFNsigmaReassociated[std::make_pair(emtof.collisionId(), emtof.trackId())] = emtof.tofNSigmaElRecalculated();
      mapTOFBetaReassociated[std::make_pair(emtof.collisionId(), emtof.trackId())] = emtof.betaRecalculated();
    }
    for (const auto& emmlpid : emmlpids) {
      mapProbaEl[std::make_pair(emmlpid.collisionId(), emmlpid.trackId())] = emmlpid.bdtScore();
    }

    std::unordered_map<int, uint8_t> pfb_map; // map track.globalIndex -> prefilter bit

    for (const auto& collision : collisions) {
      auto bc = collision.template foundBC_as<aod::BCsWithTimestamps>();
      initCCDB(bc);
      if (!collision.isSelected()) {
        continue;
      }

      auto positrons_per_coll = positrons->sliceByCachedUnsorted(o2::aod::emprimaryelectron::collisionId, collision.globalIndex(), cache); // signal sample
      auto electrons_per_coll = electrons->sliceByCachedUnsorted(o2::aod::emprimaryelectron::collisionId, collision.globalIndex(), cache); // signal sample

      auto trackIdsThisCollision = trackIndices.sliceBy(trackIndicesPerCollision, collision.globalIndex());
      std::vector<MyTrack> posTracks_per_coll;
      std::vector<MyTrack> negTracks_per_coll;
      posTracks_per_coll.reserve(trackIdsThisCollision.size());
      negTracks_per_coll.reserve(trackIdsThisCollision.size());

      for (const auto& trackId : trackIdsThisCollision) {
        auto track = trackId.template track_as<MyTracks>();
        if (!checkTrack(collision, track)) {
          continue;
        }
        if (!isElectron(collision, track)) {
          continue;
        }
        if (fillQAHistogram) {
          fRegistry.fill(HIST("Track/hPt"), track.pt());
          fRegistry.fill(HIST("Track/hEtaPhi"), track.phi(), track.eta());
          fRegistry.fill(HIST("Track/hTPCNsigmaEl"), track.tpcInnerParam(), track.tpcNSigmaEl());
          fRegistry.fill(HIST("Track/hTOFNsigmaEl"), track.tpcInnerParam(), mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())]);
          fRegistry.fill(HIST("Track/hProbElBDT"), track.tpcInnerParam(), mapProbaEl[std::make_pair(collision.globalIndex(), track.globalIndex())]);
        }
        if (track.sign() > 0) {
          posTracks_per_coll.emplace_back(track);
        } else {
          negTracks_per_coll.emplace_back(track);
        }
      }

      for (const auto& ele : negTracks_per_coll) {
        // if (!checkTrack(collision, ele)) {
        //   continue;
        // }
        o2::dataformats::DCA mDcaInfoCov;
        mDcaInfoCov.set(999, 999, 999, 999, 999);
        std::array<float, 3> pVec_recalc = {0, 0, 0}; // px, py, pz
        auto trackParCov = getTrackParCov(ele);
        trackParCov.setPID(o2::track::PID::Electron);
        mVtx.setPos({collision.posX(), collision.posY(), collision.posZ()});
        mVtx.setCov(collision.covXX(), collision.covXY(), collision.covYY(), collision.covXZ(), collision.covYZ(), collision.covZZ());
        bool isPropOK = o2::base::Propagator::Instance()->propagateToDCABxByBz(mVtx, trackParCov, 2.f, matCorr, &mDcaInfoCov);
        if (!isPropOK) {
          continue;
        }
        getPxPyPz(trackParCov, pVec_recalc);

        for (const auto& empos : positrons_per_coll) {
          if (empos.trackId() == ele.globalIndex()) {
            continue;
          }

          ROOT::Math::PtEtaPhiMVector v1(trackParCov.getPt(), trackParCov.getEta(), trackParCov.getPhi(), o2::constants::physics::MassElectron); // loose track
          ROOT::Math::PtEtaPhiMVector v2(empos.pt(), empos.eta(), empos.phi(), o2::constants::physics::MassElectron);                            // signal track
          ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
          float phiv = o2::aod::pwgem::dilepton::utils::pairutil::getPhivPair(empos.px(), empos.py(), empos.pz(), pVec_recalc[0], pVec_recalc[1], pVec_recalc[2], empos.sign(), ele.sign(), d_bz);
          if (fillQAHistogram) {
            fRegistry.fill(HIST("Pair/before/uls/hMvsPhiV"), phiv, v12.M());
            fRegistry.fill(HIST("Pair/before/uls/hMvsPt"), v12.M(), v12.Pt());
          }
          for (int i = 0; i < static_cast<int>(max_mee_vec.size()); i++) {
            if (v12.M() < max_mee_vec.at(i)) {
              pfb_map[empos.globalIndex()] |= (static_cast<uint8_t>(1) << (static_cast<int>(o2::aod::pwgem::dilepton::utils::pairutil::DileptonPrefilterBit::kElFromPi0_20MeV) + i));
            }
          }

          if (v12.M() < slope * phiv + intercept) {
            pfb_map[empos.globalIndex()] |= (static_cast<uint8_t>(1) << static_cast<int>(o2::aod::pwgem::dilepton::utils::pairutil::DileptonPrefilterBit::kElFromPC));
          }

        } // end of signal positon loop
      } // end of loose electron loop

      for (const auto& pos : posTracks_per_coll) {
        // if (!checkTrack(collision, pos)) { // track cut is applied to loose sample
        //   continue;
        // }
        o2::dataformats::DCA mDcaInfoCov;
        mDcaInfoCov.set(999, 999, 999, 999, 999);
        std::array<float, 3> pVec_recalc = {0, 0, 0}; // px, py, pz
        auto trackParCov = getTrackParCov(pos);
        trackParCov.setPID(o2::track::PID::Electron);
        mVtx.setPos({collision.posX(), collision.posY(), collision.posZ()});
        mVtx.setCov(collision.covXX(), collision.covXY(), collision.covYY(), collision.covXZ(), collision.covYZ(), collision.covZZ());
        bool isPropOK = o2::base::Propagator::Instance()->propagateToDCABxByBz(mVtx, trackParCov, 2.f, matCorr, &mDcaInfoCov);
        if (!isPropOK) {
          continue;
        }
        getPxPyPz(trackParCov, pVec_recalc);
        for (const auto& emele : electrons_per_coll) {
          if (emele.trackId() == pos.globalIndex()) {
            continue;
          }

          ROOT::Math::PtEtaPhiMVector v1(emele.pt(), emele.eta(), emele.phi(), o2::constants::physics::MassElectron);                            // signal track
          ROOT::Math::PtEtaPhiMVector v2(trackParCov.getPt(), trackParCov.getEta(), trackParCov.getPhi(), o2::constants::physics::MassElectron); // loose track
          ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
          float phiv = o2::aod::pwgem::dilepton::utils::pairutil::getPhivPair(pVec_recalc[0], pVec_recalc[1], pVec_recalc[2], emele.px(), emele.py(), emele.pz(), pos.sign(), emele.sign(), d_bz);
          if (fillQAHistogram) {
            fRegistry.fill(HIST("Pair/before/uls/hMvsPhiV"), phiv, v12.M());
            fRegistry.fill(HIST("Pair/before/uls/hMvsPt"), v12.M(), v12.Pt());
          }
          for (int i = 0; i < static_cast<int>(max_mee_vec.size()); i++) {
            if (v12.M() < max_mee_vec.at(i)) {
              pfb_map[emele.globalIndex()] |= (static_cast<uint8_t>(1) << (static_cast<int>(o2::aod::pwgem::dilepton::utils::pairutil::DileptonPrefilterBit::kElFromPi0_20MeV) + i));
            }
          }

          if (v12.M() < slope * phiv + intercept) {
            pfb_map[emele.globalIndex()] |= (static_cast<uint8_t>(1) << static_cast<int>(o2::aod::pwgem::dilepton::utils::pairutil::DileptonPrefilterBit::kElFromPC));
          }
        } // end of signal electron loop
      } // end of loose positon loop

      for (const auto& pos : posTracks_per_coll) {
        // if (!checkTrack(collision, pos)) { // track cut is applied to loose sample
        //   continue;
        // }
        o2::dataformats::DCA mDcaInfoCov;
        mDcaInfoCov.set(999, 999, 999, 999, 999);
        std::array<float, 3> pVec_recalc = {0, 0, 0}; // px, py, pz
        auto trackParCov = getTrackParCov(pos);
        trackParCov.setPID(o2::track::PID::Electron);
        mVtx.setPos({collision.posX(), collision.posY(), collision.posZ()});
        mVtx.setCov(collision.covXX(), collision.covXY(), collision.covYY(), collision.covXZ(), collision.covYZ(), collision.covZZ());
        bool isPropOK = o2::base::Propagator::Instance()->propagateToDCABxByBz(mVtx, trackParCov, 2.f, matCorr, &mDcaInfoCov);
        if (!isPropOK) {
          continue;
        }
        getPxPyPz(trackParCov, pVec_recalc);
        for (const auto& empos : positrons_per_coll) {
          if (empos.trackId() == pos.globalIndex()) {
            continue;
          }

          ROOT::Math::PtEtaPhiMVector v1(empos.pt(), empos.eta(), empos.phi(), o2::constants::physics::MassElectron);                            // signal track
          ROOT::Math::PtEtaPhiMVector v2(trackParCov.getPt(), trackParCov.getEta(), trackParCov.getPhi(), o2::constants::physics::MassElectron); // loose track
          ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
          float phiv = o2::aod::pwgem::dilepton::utils::pairutil::getPhivPair(pVec_recalc[0], pVec_recalc[1], pVec_recalc[2], empos.px(), empos.py(), empos.pz(), pos.sign(), empos.sign(), d_bz);
          if (fillQAHistogram) {
            fRegistry.fill(HIST("Pair/before/lspp/hMvsPhiV"), phiv, v12.M());
            fRegistry.fill(HIST("Pair/before/lspp/hMvsPt"), v12.M(), v12.Pt());
          }
        } // end of signal positron loop
      } // end of loose positon loop

      for (const auto& ele : negTracks_per_coll) {
        // if (!checkTrack(collision, ele)) {
        //   continue;
        // }
        o2::dataformats::DCA mDcaInfoCov;
        mDcaInfoCov.set(999, 999, 999, 999, 999);
        std::array<float, 3> pVec_recalc = {0, 0, 0}; // px, py, pz
        auto trackParCov = getTrackParCov(ele);
        trackParCov.setPID(o2::track::PID::Electron);
        mVtx.setPos({collision.posX(), collision.posY(), collision.posZ()});
        mVtx.setCov(collision.covXX(), collision.covXY(), collision.covYY(), collision.covXZ(), collision.covYZ(), collision.covZZ());
        bool isPropOK = o2::base::Propagator::Instance()->propagateToDCABxByBz(mVtx, trackParCov, 2.f, matCorr, &mDcaInfoCov);
        if (!isPropOK) {
          continue;
        }
        getPxPyPz(trackParCov, pVec_recalc);

        for (const auto& emele : electrons_per_coll) {
          if (emele.trackId() == ele.globalIndex()) {
            continue;
          }

          ROOT::Math::PtEtaPhiMVector v1(trackParCov.getPt(), trackParCov.getEta(), trackParCov.getPhi(), o2::constants::physics::MassElectron); // loose track
          ROOT::Math::PtEtaPhiMVector v2(emele.pt(), emele.eta(), emele.phi(), o2::constants::physics::MassElectron);                            // signal track
          ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
          float phiv = o2::aod::pwgem::dilepton::utils::pairutil::getPhivPair(emele.px(), emele.py(), emele.pz(), pVec_recalc[0], pVec_recalc[1], pVec_recalc[2], emele.sign(), ele.sign(), d_bz);
          if (fillQAHistogram) {
            fRegistry.fill(HIST("Pair/before/lsmm/hMvsPhiV"), phiv, v12.M());
            fRegistry.fill(HIST("Pair/before/lsmm/hMvsPt"), v12.M(), v12.Pt());
          }

        } // end of signal electron loop
      } // end of loose electron loop

      posTracks_per_coll.clear();
      negTracks_per_coll.clear();
      posTracks_per_coll.shrink_to_fit();
      negTracks_per_coll.shrink_to_fit();
    } // end of collision loop

    for (const auto& ele : primaryelectrons) {
      ele_pfb(pfb_map[ele.globalIndex()]);
    }

    // check prefilter
    for (const auto& collision : collisions) {
      auto positrons_per_coll = positrons->sliceByCachedUnsorted(o2::aod::emprimaryelectron::collisionId, collision.globalIndex(), cache); // signal sample
      auto electrons_per_coll = electrons->sliceByCachedUnsorted(o2::aod::emprimaryelectron::collisionId, collision.globalIndex(), cache); // signal sample

      for (const auto& [ele, pos] : combinations(CombinationsFullIndexPolicy(electrons_per_coll, positrons_per_coll))) {
        if (pfb_map[ele.globalIndex()] != 0 || pfb_map[pos.globalIndex()] != 0) {
          continue;
        }

        ROOT::Math::PtEtaPhiMVector v1(ele.pt(), ele.eta(), ele.phi(), o2::constants::physics::MassElectron);
        ROOT::Math::PtEtaPhiMVector v2(pos.pt(), pos.eta(), pos.phi(), o2::constants::physics::MassElectron);
        ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
        float phiv = o2::aod::pwgem::dilepton::utils::pairutil::getPhivPair(pos.px(), pos.py(), pos.pz(), ele.px(), ele.py(), ele.pz(), pos.sign(), ele.sign(), d_bz);
        if (fillQAHistogram) {
          fRegistry.fill(HIST("Pair/after/uls/hMvsPhiV"), phiv, v12.M());
          fRegistry.fill(HIST("Pair/after/uls/hMvsPt"), v12.M(), v12.Pt());
        }
      } // end of ULS pairing
    } // end of collision loop

    pfb_map.clear();
    mapTOFNsigmaReassociated.clear();
    mapTOFBetaReassociated.clear();
    mapProbaEl.clear();
  }
  PROCESS_SWITCH(prefilterPrimaryElectron, processPrefilter_TTCA, "process prefilter with TTCA", false);

  void processPrefilter_SA(MyCollisions const& collisions, aod::BCsWithTimestamps const&, MyFilteredTracks const&, aod::EMPrimaryElectrons const& primaryelectrons, aod::EMTOFNSigmas const& emtofs, aod::EMMLPIDs const& emmlpids)
  {
    for (const auto& emtof : emtofs) {
      mapTOFNsigmaReassociated[std::make_pair(emtof.collisionId(), emtof.trackId())] = emtof.tofNSigmaElRecalculated();
      mapTOFBetaReassociated[std::make_pair(emtof.collisionId(), emtof.trackId())] = emtof.betaRecalculated();
    }
    for (const auto& emmlpid : emmlpids) {
      mapProbaEl[std::make_pair(emmlpid.collisionId(), emmlpid.trackId())] = emmlpid.bdtScore();
    }

    std::unordered_map<int, uint8_t> pfb_map; // map track.globalIndex -> prefilter bit

    for (const auto& collision : collisions) {
      auto bc = collision.template foundBC_as<aod::BCsWithTimestamps>();
      initCCDB(bc);
      if (!collision.isSelected()) {
        continue;
      }

      auto posTracks_per_coll = posTracks->sliceByCached(o2::aod::track::collisionId, collision.globalIndex(), cache); // loose track sample
      auto negTracks_per_coll = negTracks->sliceByCached(o2::aod::track::collisionId, collision.globalIndex(), cache); // loose track sample

      auto positrons_per_coll = positrons->sliceByCachedUnsorted(o2::aod::emprimaryelectron::collisionId, collision.globalIndex(), cache); // signal sample
      auto electrons_per_coll = electrons->sliceByCachedUnsorted(o2::aod::emprimaryelectron::collisionId, collision.globalIndex(), cache); // signal sample

      for (const auto& pos : posTracks_per_coll) {
        if (!checkTrack(collision, pos)) { // track cut is applied to loose sample
          continue;
        }
        if (!isElectron(collision, pos)) {
          continue;
        }
        if (fillQAHistogram) {
          fRegistry.fill(HIST("Track/hPt"), pos.pt());
          fRegistry.fill(HIST("Track/hEtaPhi"), pos.phi(), pos.eta());
          fRegistry.fill(HIST("Track/hTPCNsigmaEl"), pos.tpcInnerParam(), pos.tpcNSigmaEl());
          fRegistry.fill(HIST("Track/hTOFNsigmaEl"), pos.tpcInnerParam(), mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), pos.globalIndex())]);
          fRegistry.fill(HIST("Track/hProbElBDT"), pos.tpcInnerParam(), mapProbaEl[std::make_pair(collision.globalIndex(), pos.globalIndex())]);
        }
      }
      for (const auto& neg : negTracks_per_coll) {
        if (!checkTrack(collision, neg)) { // track cut is applied to loose sample
          continue;
        }
        if (!isElectron(collision, neg)) {
          continue;
        }
        if (fillQAHistogram) {
          fRegistry.fill(HIST("Track/hPt"), neg.pt());
          fRegistry.fill(HIST("Track/hEtaPhi"), neg.phi(), neg.eta());
          fRegistry.fill(HIST("Track/hTPCNsigmaEl"), neg.tpcInnerParam(), neg.tpcNSigmaEl());
          fRegistry.fill(HIST("Track/hTOFNsigmaEl"), neg.tpcInnerParam(), mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), neg.globalIndex())]);
          fRegistry.fill(HIST("Track/hProbElBDT"), neg.tpcInnerParam(), mapProbaEl[std::make_pair(collision.globalIndex(), neg.globalIndex())]);
        }
      }

      for (const auto& [ele, empos] : combinations(CombinationsFullIndexPolicy(negTracks_per_coll, positrons_per_coll))) {
        // auto pos = tracks.rawIteratorAt(empos.trackId()); // use rawIterator, if the table is filtered.
        if (!checkTrack(collision, ele)) { // track cut is applied to loose sample
          continue;
        }
        if (!isElectron(collision, ele)) {
          continue;
        }
        if (empos.trackId() == ele.globalIndex()) {
          continue;
        }

        ROOT::Math::PtEtaPhiMVector v1(ele.pt(), ele.eta(), ele.phi(), o2::constants::physics::MassElectron);       // loose track
        ROOT::Math::PtEtaPhiMVector v2(empos.pt(), empos.eta(), empos.phi(), o2::constants::physics::MassElectron); // signal track
        ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
        float phiv = o2::aod::pwgem::dilepton::utils::pairutil::getPhivPair(empos.px(), empos.py(), empos.pz(), ele.px(), ele.py(), ele.pz(), empos.sign(), ele.sign(), d_bz);
        if (fillQAHistogram) {
          fRegistry.fill(HIST("Pair/before/uls/hMvsPhiV"), phiv, v12.M());
          fRegistry.fill(HIST("Pair/before/uls/hMvsPt"), v12.M(), v12.Pt());
        }
        for (int i = 0; i < static_cast<int>(max_mee_vec.size()); i++) {
          if (v12.M() < max_mee_vec.at(i)) {
            pfb_map[empos.globalIndex()] |= (static_cast<uint8_t>(1) << (static_cast<int>(o2::aod::pwgem::dilepton::utils::pairutil::DileptonPrefilterBit::kElFromPi0_20MeV) + i));
          }
        }

        if (v12.M() < slope * phiv + intercept) {
          pfb_map[empos.globalIndex()] |= (static_cast<uint8_t>(1) << static_cast<int>(o2::aod::pwgem::dilepton::utils::pairutil::DileptonPrefilterBit::kElFromPC));
        }

      } // end of ULS pairing

      for (const auto& [pos, emele] : combinations(CombinationsFullIndexPolicy(posTracks_per_coll, electrons_per_coll))) {
        // auto ele = tracks.rawIteratorAt(emele.trackId()); // use rawIterator, if the table is filtered.
        if (!checkTrack(collision, pos)) { // track cut is applied to loose sample
          continue;
        }
        if (!isElectron(collision, pos)) {
          continue;
        }
        if (emele.trackId() == pos.globalIndex()) {
          continue;
        }

        ROOT::Math::PtEtaPhiMVector v1(emele.pt(), emele.eta(), emele.phi(), o2::constants::physics::MassElectron); // signal track
        ROOT::Math::PtEtaPhiMVector v2(pos.pt(), pos.eta(), pos.phi(), o2::constants::physics::MassElectron);       // loose track
        ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
        float phiv = o2::aod::pwgem::dilepton::utils::pairutil::getPhivPair(pos.px(), pos.py(), pos.pz(), emele.px(), emele.py(), emele.pz(), pos.sign(), emele.sign(), d_bz);
        if (fillQAHistogram) {
          fRegistry.fill(HIST("Pair/before/uls/hMvsPhiV"), phiv, v12.M());
          fRegistry.fill(HIST("Pair/before/uls/hMvsPt"), v12.M(), v12.Pt());
        }
        for (int i = 0; i < static_cast<int>(max_mee_vec.size()); i++) {
          if (v12.M() < max_mee_vec.at(i)) {
            pfb_map[emele.globalIndex()] |= (static_cast<uint8_t>(1) << (static_cast<int>(o2::aod::pwgem::dilepton::utils::pairutil::DileptonPrefilterBit::kElFromPi0_20MeV) + i));
          }
        }

        if (v12.M() < slope * phiv + intercept) {
          pfb_map[emele.globalIndex()] |= (static_cast<uint8_t>(1) << static_cast<int>(o2::aod::pwgem::dilepton::utils::pairutil::DileptonPrefilterBit::kElFromPC));
        }

      } // end of ULS pairing

      for (const auto& [pos, empos] : combinations(CombinationsFullIndexPolicy(posTracks_per_coll, positrons_per_coll))) {
        // auto pos = tracks.rawIteratorAt(empos.trackId()); // use rawIterator, if the table is filtered.
        if (!checkTrack(collision, pos)) { // track cut is applied to loose sample
          continue;
        }
        if (!isElectron(collision, pos)) {
          continue;
        }
        if (empos.trackId() == pos.globalIndex()) {
          continue;
        }

        ROOT::Math::PtEtaPhiMVector v1(pos.pt(), pos.eta(), pos.phi(), o2::constants::physics::MassElectron);       // loose track
        ROOT::Math::PtEtaPhiMVector v2(empos.pt(), empos.eta(), empos.phi(), o2::constants::physics::MassElectron); // signal track
        ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
        float phiv = o2::aod::pwgem::dilepton::utils::pairutil::getPhivPair(empos.px(), empos.py(), empos.pz(), pos.px(), pos.py(), pos.pz(), empos.sign(), pos.sign(), d_bz);
        if (fillQAHistogram) {
          fRegistry.fill(HIST("Pair/before/lspp/hMvsPhiV"), phiv, v12.M());
          fRegistry.fill(HIST("Pair/before/lspp/hMvsPt"), v12.M(), v12.Pt());
        }
      } // end of LS++ pairing

      for (const auto& [ele, emele] : combinations(CombinationsFullIndexPolicy(negTracks_per_coll, electrons_per_coll))) {
        // auto ele = tracks.rawIteratorAt(emele.trackId()); // use rawIterator, if the table is filtered.
        if (!checkTrack(collision, ele)) { // track cut is applied to loose sample
          continue;
        }
        if (!isElectron(collision, ele)) {
          continue;
        }
        if (emele.trackId() == ele.globalIndex()) {
          continue;
        }

        ROOT::Math::PtEtaPhiMVector v1(ele.pt(), ele.eta(), ele.phi(), o2::constants::physics::MassElectron);       // loose track
        ROOT::Math::PtEtaPhiMVector v2(emele.pt(), emele.eta(), emele.phi(), o2::constants::physics::MassElectron); // signal track
        ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
        float phiv = o2::aod::pwgem::dilepton::utils::pairutil::getPhivPair(emele.px(), emele.py(), emele.pz(), ele.px(), ele.py(), ele.pz(), emele.sign(), ele.sign(), d_bz);
        if (fillQAHistogram) {
          fRegistry.fill(HIST("Pair/before/lsmm/hMvsPhiV"), phiv, v12.M());
          fRegistry.fill(HIST("Pair/before/lsmm/hMvsPt"), v12.M(), v12.Pt());
        }
      } // end of LS-- pairing

    } // end of collision loop

    for (const auto& ele : primaryelectrons) {
      ele_pfb(pfb_map[ele.globalIndex()]);
    }

    // check prefilter
    for (const auto& collision : collisions) {
      auto positrons_per_coll = positrons->sliceByCachedUnsorted(o2::aod::emprimaryelectron::collisionId, collision.globalIndex(), cache); // signal sample
      auto electrons_per_coll = electrons->sliceByCachedUnsorted(o2::aod::emprimaryelectron::collisionId, collision.globalIndex(), cache); // signal sample

      for (const auto& [ele, pos] : combinations(CombinationsFullIndexPolicy(electrons_per_coll, positrons_per_coll))) {
        if (pfb_map[ele.globalIndex()] != 0 || pfb_map[pos.globalIndex()] != 0) {
          continue;
        }

        ROOT::Math::PtEtaPhiMVector v1(ele.pt(), ele.eta(), ele.phi(), o2::constants::physics::MassElectron);
        ROOT::Math::PtEtaPhiMVector v2(pos.pt(), pos.eta(), pos.phi(), o2::constants::physics::MassElectron);
        ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
        float phiv = o2::aod::pwgem::dilepton::utils::pairutil::getPhivPair(pos.px(), pos.py(), pos.pz(), ele.px(), ele.py(), ele.pz(), pos.sign(), ele.sign(), d_bz);
        if (fillQAHistogram) {
          fRegistry.fill(HIST("Pair/after/uls/hMvsPhiV"), phiv, v12.M());
          fRegistry.fill(HIST("Pair/after/uls/hMvsPt"), v12.M(), v12.Pt());
        }
      } // end of ULS pairing
    } // end of collision loop

    pfb_map.clear();
    mapTOFNsigmaReassociated.clear();
    mapTOFBetaReassociated.clear();
    mapProbaEl.clear();
  }
  PROCESS_SWITCH(prefilterPrimaryElectron, processPrefilter_SA, "process prefilter standalone", false);

  void processDummy(aod::EMPrimaryElectrons const& primaryelectrons)
  {
    for (int i = 0; i < primaryelectrons.size(); i++) {
      ele_pfb(0);
    }
  }
  PROCESS_SWITCH(prefilterPrimaryElectron, processDummy, "process dummy", true);
};

struct associateAmbiguousElectron {
  Produces<aod::EMAmbiguousElectronSelfIds> em_amb_ele_ids;

  SliceCache cache;
  PresliceUnsorted<aod::EMPrimaryElectrons> perTrack = o2::aod::emprimaryelectron::trackId;
  std::vector<int> ambele_self_Ids;

  void process(aod::EMPrimaryElectrons const& electrons)
  {
    for (const auto& electron : electrons) {
      auto electrons_with_same_trackId = electrons.sliceBy(perTrack, electron.trackId());
      ambele_self_Ids.reserve(electrons_with_same_trackId.size());
      for (const auto& amb_ele : electrons_with_same_trackId) {
        if (amb_ele.globalIndex() == electron.globalIndex()) { // don't store myself.
          continue;
        }
        ambele_self_Ids.emplace_back(amb_ele.globalIndex());
      }
      em_amb_ele_ids(ambele_self_Ids);
      ambele_self_Ids.clear();
      ambele_self_Ids.shrink_to_fit();
    }
  }
};
WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  o2::pid::tof::TOFResponseImpl::metadataInfo.initMetadata(cfgc);
  return WorkflowSpec{
    adaptAnalysisTask<skimmerPrimaryElectron>(cfgc, TaskName{"skimmer-primary-electron"}),
    adaptAnalysisTask<prefilterPrimaryElectron>(cfgc, TaskName{"prefilter-primary-electron"}),
    adaptAnalysisTask<associateAmbiguousElectron>(cfgc, TaskName{"associate-ambiguous-electron"})};
}
