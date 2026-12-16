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

/// \file skimmerPrimaryElectronFromDalitzEE.h
/// \brief write relevant information about primary electrons.
/// \author daiki.sekihata@cern.ch

#ifndef PWGEM_PHOTONMESON_TABLEPRODUCER_SKIMMERPRIMARYELECTRONFROMDALITZEE_H_
#define PWGEM_PHOTONMESON_TABLEPRODUCER_SKIMMERPRIMARYELECTRONFROMDALITZEE_H_

#include "PWGEM/Dilepton/Utils/PairUtilities.h"
#include "PWGEM/PhotonMeson/DataModel/EventTables.h"
#include "PWGEM/PhotonMeson/DataModel/gammaTables.h"

#include "Common/Core/PID/PIDTOFParamService.h"
#include "Common/DataModel/CollisionAssociationTables.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <DataFormatsParameters/GRPMagField.h>
#include <DetectorsBase/Propagator.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/Concepts.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>
#include <ReconstructionDataFormats/DCA.h>
#include <ReconstructionDataFormats/PID.h>

#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>
#include <TH2.h>
#include <TPDGCode.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <set>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

// NOLINTBEGIN(google-global-names-in-headers)
using o2::framework::AxisSpec;
using o2::framework::Configurable;
using o2::framework::ConfigurableGroup;
using o2::framework::HistType;
using o2::framework::kTH1D;
using o2::framework::kTH1F;
using o2::framework::kTH2F;
using o2::framework::kTHnSparseF;
using o2::framework::Preslice;
using o2::framework::Produces;
// NOLINTEND(google-global-names-in-headers)

using MyCollisions = o2::soa::Join<o2::aod::Collisions, o2::aod::EvSels, o2::aod::PMEvSels>;
using MyCollisionsWithSWT = o2::soa::Join<MyCollisions, o2::aod::EMSWTriggerBitsTMP>;
using MyBCs = o2::soa::Join<o2::aod::BCsWithTimestamps, o2::aod::PcmObjects>;

using MyCollisionsMC = o2::soa::Join<MyCollisions, o2::aod::McCollisionLabels>;
using MyTracks = o2::soa::Join<o2::aod::Tracks, o2::aod::TracksExtra, o2::aod::TracksDCA, o2::aod::TracksCov,
                               o2::aod::pidTPCFullEl, o2::aod::pidTPCFullPi, o2::aod::pidTPCFullKa, o2::aod::pidTPCFullPr,
                               o2::aod::pidTOFFullEl, o2::aod::pidTOFFullPi, o2::aod::pidTOFFullKa, o2::aod::pidTOFFullPr,
                               o2::aod::pidTOFbeta, o2::aod::TOFSignal, o2::aod::TOFEvTime>;
using MyTrack = MyTracks::iterator;
using MyTracksMC = o2::soa::Join<MyTracks, o2::aod::McTrackLabels, o2::aod::mcTPCTuneOnData>;
using MyTrackMC = MyTracksMC::iterator;

namespace o2::aod
{
namespace pwgem::pm::recalculatedtofpid
{
DECLARE_SOA_COLUMN(BetaRecalculated, betaRecalculated, float);
DECLARE_SOA_COLUMN(TOFNSigmaElRecalculated, tofNSigmaElRecalculated, float);
} // namespace pwgem::pm::recalculatedtofpid

DECLARE_SOA_TABLE(EMTOFNSigmas, "AOD", "EMTOFNSIGMA", // make std::map in your tasks later. // Don't store this table in the derived data.
                  o2::aod::emprimaryelectron::CollisionId, o2::aod::emprimaryelectron::TrackId,
                  o2::aod::pwgem::pm::recalculatedtofpid::BetaRecalculated, o2::aod::pwgem::pm::recalculatedtofpid::TOFNSigmaElRecalculated);

using EMTOFNSigma = EMTOFNSigmas::iterator;
} // namespace o2::aod

template <o2::soa::is_table TEMPrimaryElectronsFromDalitz, o2::soa::is_table TEMPrimaryElectronsDeDxMC, o2::soa::is_table TV0PhotonsKF>
struct skimmerPrimaryElectronFromDalitzEE {

  o2::framework::SliceCache cache;
  Preslice<o2::aod::Tracks> perCol = o2::aod::track::collisionId;
  o2::framework::PresliceOptional<MyTracksMC> perTracksCollision = o2::aod::track::collisionId;
  Preslice<TV0PhotonsKF> perCol_pcm = o2::aod::v0photonkf::collisionId; // o2::aod::V0PhotonsKF
  Preslice<o2::aod::TrackAssoc> trackIndicesPerCollision = o2::aod::track_association::collisionId;
  Produces<TEMPrimaryElectronsFromDalitz> emprimaryelectrons;
  Produces<TEMPrimaryElectronsDeDxMC> emprimaryelectronsDeDxMC;
  o2::framework::Service<o2::pid::tof::TOFResponse> mTOFResponse{};

  Produces<o2::aod::EMTOFNSigmas> emtofs;

  enum class enumFillingMode {
    SingleTrack = 1,
    EpEmPairs = 2,
    EpEmPairsAndPhoton = 3
  };

  enum RejectReason {
    kAllTracks = 0,
    kPassed,
    kNoMcParticle,
    kNotTrueElectron,
    kTOFRequired,
    kNoITS,
    kITSChi2,
    kITSNCls,
    kITSNClsInnerBarrel,
    kNoTPC,
    kTPCChi2,
    kTPCNClsFound,
    kTPCCrossedRows,
    kTPCCrossedRowsOverFindable,
    kTPCSharedFraction,
    kPropagation,
    kDCAxyz,
    kDCA3D,
    kPtEta,
    kITSClusterSize,
    kITSsaPt,
    kNotElectron,
    kNRejectReasons
  };
  static constexpr std::array<const char*, kNRejectReasons> RejectReasonLabels = {"all tracks", "accepted tracks", "no MC particle", "not true electron", "TOF required", "no ITS", "ITS chi2", "ITS Ncls", "ITS Ncls IB", "no TPC", "TPC chi2", "TPC Ncls found", "TPC crossed rows", "TPC Ncr/Nf", "TPC shared frac", "propagation", "DCAxy/z", "DCA 3D", "pt/eta", "ITS cluster size", "ITSsa pt", "not electron"};

  // Configurables
  Configurable<std::string> ccdburl{"ccdb-url", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
  Configurable<std::string> grpPath{"grpPath", "GLO/GRP/GRP", "Path of the grp file"};
  Configurable<std::string> grpmagPath{"grpmagPath", "GLO/Config/GRPMagField", "CCDB path of the GRPMagField object"};
  Configurable<bool> skipGRPOquery{"skipGRPOquery", true, "skip grpo query"};

  // Operation and minimisation criteria
  Configurable<float> dBzInput{"dBzInput", -999, "bz field in kG, -999 is automatic"};
  Configurable<int> min_ncluster_tpc{"min_ncluster_tpc", 0, "min ncluster tpc"}; // o2-linter: disable=name/function-variable (renaming configs would mess up hyperloop)
  Configurable<int> mincrossedrows{"mincrossedrows", 70, "min. crossed rows"};
  Configurable<float> min_tpc_cr_findable_ratio{"min_tpc_cr_findable_ratio", 0.8, "min. TPC Ncr/Nf ratio"};
  Configurable<float> max_frac_shared_clusters_tpc{"max_frac_shared_clusters_tpc", 999.f, "max fraction of shared clusters in TPC"};
  Configurable<int> min_ncluster_its{"min_ncluster_its", 4, "min ncluster its"};
  Configurable<int> min_ncluster_itsib{"min_ncluster_itsib", 1, "min ncluster itsib"};
  Configurable<float> minchi2tpc{"minchi2tpc", 0.0, "min. chi2/NclsTPC"};
  Configurable<float> maxchi2tpc{"maxchi2tpc", 5.0, "max. chi2/NclsTPC"};
  Configurable<float> minchi2its{"minchi2its", 0.0, "min. chi2/NclsITS"};
  Configurable<float> maxchi2its{"maxchi2its", 36.0, "max. chi2/NclsITS"};
  Configurable<float> minpt{"minpt", 0.05, "min pt for ITS-TPC track"};
  Configurable<float> maxeta{"maxeta", 2.0, "max eta acceptance"};
  Configurable<float> dca_xy_max{"dca_xy_max", 1, "max DCAxy in cm"};                 // o2-linter: disable=name/function-variable (renaming configs would mess up hyperloop)
  Configurable<float> dca_z_max{"dca_z_max", 1, "max DCAz in cm"};                    // o2-linter: disable=name/function-variable (renaming configs would mess up hyperloop)
  Configurable<float> dca_3d_sigma_max{"dca_3d_sigma_max", 2, "max DCA 3D in sigma"}; // o2-linter: disable=name/function-variable (renaming configs would mess up hyperloop)
  Configurable<float> minTPCNsigmaEl{"minTPCNsigmaEl", -2.5, "min. TPC n sigma for electron inclusion"};
  Configurable<float> maxTPCNsigmaEl{"maxTPCNsigmaEl", +3.5, "max. TPC n sigma for electron inclusion"};
  Configurable<float> maxTPCNsigmaPi{"maxTPCNsigmaPi", 0.0, "max. TPC n sigma for pion exclusion"};
  Configurable<float> minTPCNsigmaPi{"minTPCNsigmaPi", 0.0, "min. TPC n sigma for pion exclusion"};
  Configurable<float> minTOFNsigmaEl{"minTOFNsigmaEl", -3.5, "min. TOF n sigma for electron inclusion"};
  Configurable<float> maxTOFNsigmaEl{"maxTOFNsigmaEl", +3.5, "max. TOF n sigma for electron inclusion"};
  Configurable<float> minTPCNsigmaKa{"minTPCNsigmaKa", -2.5, "min. TPC n sigma for kaon exclusion"};
  Configurable<float> maxTPCNsigmaKa{"maxTPCNsigmaKa", 2.5, "max. TPC n sigma for kaon exclusion"};
  Configurable<float> minTPCNsigmaPr{"minTPCNsigmaPr", -2.5, "min. TPC n sigma for proton exclusion"};
  Configurable<float> maxTPCNsigmaPr{"maxTPCNsigmaPr", 2.5, "max. TPC n sigma for proton exclusion"};
  Configurable<bool> requireTOF{"requireTOF", false, "require TOF hit"};
  Configurable<float> min_pin_for_pion_rejection{"min_pin_for_pion_rejection", 0.0, "pion rejection is applied above this pin"}; // this is used only in TOFreq
  Configurable<float> max_pin_for_pion_rejection{"max_pin_for_pion_rejection", 0.5, "pion rejection is applied below this pin"};
  Configurable<float> minMee{"minMee", 0., "min. mee to store dalitz ee pairs"};
  Configurable<float> maxMee{"maxMee", 0.5, "max. mee to store dalitz ee pairs"};
  Configurable<float> minMeegamma{"minMeegamma", 0.3, "min. mee to store eegamma candidates"};
  Configurable<float> maxMeegamma{"maxMeegamma", 0.8, "max. mee to store eegamma candidates"};
  Configurable<bool> photonsNeeded{"photonsNeeded", true, "require a minimum of one photons per collision"};
  Configurable<bool> fillLS{"fillLS", true, "flag to fill LS histograms for QA"};
  Configurable<int> fillingMode{"fillingMode", 1, "Filling mode| 1: fill tracks without pair selection, 2: fill tracks from selected pairs, 3: fill tracks from selected pairs that can be combined with a photon"};
  Configurable<bool> fillWithEtaMassCut{"fillWithEtaMassCut", true, "only valid for fillingmode 3; true: filling tabled based on eta candidate selection with minMeegamma < M < maxMeegamma, false: fill identical to fillingmode 2"};
  Configurable<bool> includeITSsa{"includeITSsa", false, "Flag to include ITSsa tracks"};
  Configurable<float> maxpt_itssa{"maxpt_itssa", 0.15, "max pt for ITSsa track"}; // o2-linter: disable=name/function-variable (renaming configs would mess up hyperloop)
  Configurable<float> maxMeanITSClusterSize{"maxMeanITSClusterSize", 16, "max <ITS cluster size> x cos(lambda)"};
  Configurable<float> slope{"slope", 0.0185, "slope for m vs. phiv"};
  Configurable<float> intercept{"intercept", -0.0380, "intercept for m vs. phiv"};
  Configurable<bool> useTOFNSigmaDeltaBC{"useTOFNSigmaDeltaBC", false, "Flag to shift delta BC for TOF n sigma (only with TTCA)"};
  Configurable<bool> usePropagatedTrackParameters{"usePropagatedTrackParameters", true, "Use track parameters propagated to the associated collision for pairs and output"};
  Configurable<bool> storeOnlyTrueElectronMC{"storeOnlyTrueElectronMC", false, "Flag to store only true electron in MC"};
  Configurable<bool> fillHistogramsBeforeSelection{"fillHistogramsBeforeSelection", false, "Flag to fill track histograms before track selections (only for fillingMode 1)"};

  o2::framework::HistogramRegistry fRegistry{"output", {}, o2::framework::OutputObjHandlingPolicy::AnalysisObject, false, false};
  static constexpr std::array<std::string_view, 3> DileptonSigns = {"uls/", "lspp/", "lsmm/"};
  static constexpr std::array<std::string_view, 4> TrackDirs = {"Track/", "TrackTrueElec/", "TrackNoSel/", "TrackNoSelTrueElec/"};

  int mRunNumber = 0;
  float dBz = 0.;
  o2::framework::Service<o2::ccdb::BasicCCDBManager> ccdb{};
  o2::base::Propagator::MatCorrType matCorr = o2::base::Propagator::MatCorrType::USEMatCorrNONE;
  o2::dataformats::VertexBase mVtx;

  void init(o2::framework::InitContext& initContext)
  {
    // if (doprocessRec && doprocessRec_SWT) {
    //   LOGF(fatal, "Cannot enable doprocessRec and doprocessRec_SWT at the same time. Please choose one.");
    // }

    mRunNumber = 0;
    dBz = 0;

    ccdb->setURL(ccdburl);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setFatalWhenNull(false);

    LOGF(info, "before TOF initSetup");
    mTOFResponse->initSetup(ccdb, initContext);
    LOGF(info, "after TOF initSetup");

    fRegistry.add("Track/hPt", "pT;p_{T} (GeV/c)", kTH1F, {{1000, 0.0f, 10}}, false);
    fRegistry.add("Track/hEtaPhi", "#eta vs. #varphi;#varphi (rad.);#eta", kTH2F, {{180, 0, o2::constants::math::TwoPI}, {400, -2.0f, 2.0f}}, false);
    fRegistry.add("Track/hQoverPt", "q/pT;q/p_{T} (GeV/c)^{-1}", kTH1F, {{400, -20, 20}}, false);
    fRegistry.add("Track/hRelDeltaPt", "pT resolution;p_{T} (GeV/c);#Deltap_{T}/p_{T}", kTH2F, {{1000, 0, 10}, {100, 0, 0.1}}, false);
    fRegistry.add("Track/hDCAxyz", "DCA xy vs. z;DCA_{xy} (cm);DCA_{z} (cm)", kTH2F, {{200, -1.0f, 1.0f}, {200, -1.0f, 1.0f}}, false);
    fRegistry.add("Track/hDCAxy_Pt", "DCA_{xy} vs. pT;p_{T} (GeV/c);DCA_{xy} (cm)", kTH2F, {{200, 0, 10}, {200, -1, 1}}, false);
    fRegistry.add("Track/hDCAz_Pt", "DCA_{z} vs. pT;p_{T} (GeV/c);DCA_{z} (cm)", kTH2F, {{200, 0, 10}, {200, -1, 1}}, false);
    fRegistry.add("Track/hDCAxyzSigma", "DCA xy vs. z;DCA_{xy} (#sigma);DCA_{z} (#sigma)", kTH2F, {{200, -10.0f, 10.0f}, {200, -10.0f, 10.0f}}, false);
    fRegistry.add("Track/hDCAxyRes_Pt", "DCA_{xy} resolution vs. pT;p_{T} (GeV/c);DCA_{xy} resolution (#mum)", kTH2F, {{200, 0, 10}, {500, 0., 500}}, false);
    fRegistry.add("Track/hDCAzRes_Pt", "DCA_{z} resolution vs. pT;p_{T} (GeV/c);DCA_{z} resolution (#mum)", kTH2F, {{200, 0, 10}, {500, 0., 500}}, false);

    // TPC
    fRegistry.add("Track/hNclsTPC", "number of TPC clusters", kTH1F, {{161, -0.5, 160.5}}, false);
    fRegistry.add("Track/hNcrTPC", "number of TPC crossed rows", kTH1F, {{161, -0.5, 160.5}}, false);
    fRegistry.add("Track/hChi2TPC", "chi2/number of TPC clusters", kTH1F, {{100, 0, 10}}, false);
    fRegistry.add("Track/hTPCNcr2Nf", "TPC Ncr/Nfindable", kTH1F, {{200, 0, 2}}, false);
    fRegistry.add("Track/hTPCNcls2Nf", "TPC Ncls/Nfindable", kTH1F, {{200, 0, 2}}, false);
    fRegistry.add("Track/hTPCNclsShared", "TPC Ncls shared/Ncls;p_{T} (GeV/c);N_{cls}^{shared}/N_{cls} in TPC", kTH2F, {{1000, 0, 10}, {100, 0, 1}}, false);
    fRegistry.add("Track/hTPCdEdx", "TPC dE/dx;p_{in} (GeV/c);TPC dE/dx (a.u.)", kTH2F, {{1000, 0, 10}, {200, 0, 200}}, false);
    fRegistry.add("Track/hTPCdEdxMC", "TPC dE/dx;p_{in} (GeV/c);TPC dE/dx (a.u.)", kTH2F, {{1000, 0, 10}, {200, 0, 200}}, false);
    fRegistry.add("Track/hTPCNsigmaEl", "TPC n sigma el;p_{in} (GeV/c);n #sigma_{e}^{TPC}", kTH2F, {{1000, 0, 10}, {100, -5, +5}}, false);
    fRegistry.add("Track/hTPCNsigmaPi", "TPC n sigma pi;p_{in} (GeV/c);n #sigma_{#pi}^{TPC}", kTH2F, {{1000, 0, 10}, {100, -5, +5}}, false);

    // ITS
    fRegistry.add("Track/hNclsITS", "number of ITS clusters", kTH1F, {{8, -0.5, 7.5}}, false);
    fRegistry.add("Track/hChi2ITS", "chi2/number of ITS clusters", kTH1F, {{400, 0, 40}}, false);
    fRegistry.add("Track/hITSClusterMap", "ITS cluster map", kTH1F, {{128, -0.5, 127.5}}, false);
    fRegistry.add("Track/hMeanClusterSizeITS", "mean cluster size ITS;p_{pv} (GeV/c);<ITS cluster size> #times cos(#lambda)", kTH2F, {{1000, 0, 10}, {150, 0, 15}}, false);
    fRegistry.add("Track/hMeanClusterSizeITSib", "mean cluster size ITSib;p_{pv} (GeV/c);<ITSib cluster size> #times cos(#lambda)", kTH2F, {{1000, 0, 10}, {150, 0, 15}}, false);
    fRegistry.add("Track/hMeanClusterSizeITSob", "mean cluster size ITSob;p_{pv} (GeV/c);<ITSob cluster size> #times cos(#lambda)", kTH2F, {{1000, 0, 10}, {150, 0, 15}}, false);

    // TOF
    fRegistry.add("Track/hChi2TOF", "chi2 of TOF", kTH1F, {{100, 0, 10}}, false);
    fRegistry.add("Track/hTOFbeta", "TOF beta;p_{pv} (GeV/c);#beta", kTH2F, {{1000, 0, 10}, {240, 0, 1.2}}, false);
    fRegistry.add("Track/hTOFNsigmaEl", "TOF n sigma el;p_{pv} (GeV/c);n #sigma_{e}^{TOF}", kTH2F, {{1000, 0, 10}, {100, -5, +5}}, false);
    fRegistry.add("Track/hTOFNsigmaPi", "TOF n sigma pi;p_{pv} (GeV/c);n #sigma_{#pi}^{TOF}", kTH2F, {{1000, 0, 10}, {100, -5, +5}}, false);

    fRegistry.add("Track/hTrackRejectReason", "track rejection reason vs. p_{T};;p_{T} (GeV/c)", kTH2F, {{static_cast<int>(kNRejectReasons), -0.5, static_cast<double>(kNRejectReasons) - 0.5}, {200, 0, 20}}, false);
    auto hRejectReason = fRegistry.get<TH2>(HIST("Track/hTrackRejectReason"));
    for (int i = 0; i < kNRejectReasons; i++) {
      hRejectReason->GetXaxis()->SetBinLabel(i + 1, RejectReasonLabels[i]);
    }

    if (doprocessMC) {
      LOG(info) << "adding TrackTrueElec folder";
      fRegistry.addClone("Track/", "TrackTrueElec/");
    }

    if (fillHistogramsBeforeSelection) {
      fRegistry.addClone("Track/", "TrackNoSel/");
      if (doprocessMC) {
        fRegistry.addClone("Track/", "TrackNoSelTrueElec/");
      }
    }

    // pair
    fRegistry.add("Pair/uls/hTrackMvsPt", "m_{ee} vs. p_{T,ee};m_{ee} (GeV/c^{2});p_{T,ee} (GeV/c)", kTH2F, {{100, 0, 0.1}, {200, 0, 2}}, false);
    fRegistry.add("Pair/uls/hCheckEMvsPt", "m_{ee} vs. p_{T,ee};m_{ee} (GeV/c^{2});p_{T,ee} (GeV/c)", kTH2F, {{100, 0, 0.1}, {200, 0, 2}}, false);
    fRegistry.add("Pair/uls/hMvsPt", "m_{ee} vs. p_{T,ee};m_{ee} (GeV/c^{2});p_{T,ee} (GeV/c)", kTH2F, {{100, 0, 0.1}, {200, 0, 2}}, false);
    fRegistry.add("Pair/uls/hMCutMvsPt", "m_{ee} vs. p_{T,ee};m_{ee} (GeV/c^{2});p_{T,ee} (GeV/c)", kTH2F, {{100, 0, 0.1}, {200, 0, 2}}, false);
    fRegistry.add("Pair/uls/hMPhiCutMvsPt", "m_{ee} vs. p_{T,ee};m_{ee} (GeV/c^{2});p_{T,ee} (GeV/c)", kTH2F, {{100, 0, 0.1}, {200, 0, 2}}, false);

    fRegistry.add("Pair/uls/hTrackMvsPhiV", "m_{ee} vs. #varphi_{V};#varphi_{V} (rad.);m_{ee} (GeV/c^{2})", kTH2F, {{180, 0, o2::constants::math::PI}, {100, 0, 0.1}}, false);
    fRegistry.add("Pair/uls/hCheckEMvsPhiV", "m_{ee} vs. #varphi_{V};#varphi_{V} (rad.);m_{ee} (GeV/c^{2})", kTH2F, {{180, 0, o2::constants::math::PI}, {100, 0, 0.1}}, false);
    fRegistry.add("Pair/uls/hMvsPhiV", "m_{ee} vs. #varphi_{V};#varphi_{V} (rad.);m_{ee} (GeV/c^{2})", kTH2F, {{180, 0, o2::constants::math::PI}, {100, 0, 0.1}}, false);
    fRegistry.add("Pair/uls/hMCutMvsPhiV", "m_{ee} vs. #varphi_{V};#varphi_{V} (rad.);m_{ee} (GeV/c^{2})", kTH2F, {{180, 0, o2::constants::math::PI}, {100, 0, 0.1}}, false);
    fRegistry.add("Pair/uls/hMPhiCutMvsPhiV", "m_{ee} vs. #varphi_{V};#varphi_{V} (rad.);m_{ee} (GeV/c^{2})", kTH2F, {{180, 0, o2::constants::math::PI}, {100, 0, 0.1}}, false);

    fRegistry.addClone("Pair/uls/", "Pair/lspp/");
    fRegistry.addClone("Pair/uls/", "Pair/lsmm/");
  }

  void initCCDB(MyBCs::iterator const& bc)
  {
    if (mRunNumber == bc.runNumber()) {
      return;
    }
    mRunNumber = bc.runNumber();
    // In case override, don't proceed, please - no CCDB access required
    if (dBzInput > -990) { // o2-linter: disable=magic-number (check against some default number)
      dBz = dBzInput;
      o2::parameters::GRPMagField grpmag;
      if (std::fabs(dBz) > 1e-5) {                   // o2-linter: disable=magic-number (check against some default number)
        grpmag.setL3Current(30000.f / (dBz / 5.0f)); // o2-linter: disable=magic-number (override value)
      }
      o2::base::Propagator::initFieldFromGRP(&grpmag);
      return;
    }

    o2::base::Propagator::initFieldFromGRP(&bc.grpMagField());

    auto run3grpTimestamp = bc.timestamp();

    dBz = bc.grpMagField().getNominalL3Field();
    LOG(info) << "Retrieved GRP for timestamp " << run3grpTimestamp << " with magnetic field of " << dBz << " kZG";
  }

  template <bool withTTCA, o2::soa::is_table TCollisions, o2::soa::is_table TBCs, o2::soa::is_table TTracks, o2::soa::is_table TTrackAssoc>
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
              float beta = track.length() / (track.tofSignalInAnotherBC(bcTrack.globalBC(), bcCollision.globalBC()) - mapCollisionTime[collision.globalIndex()]) / (o2::constants::physics::LightSpeedCm2S * 1e-12);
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

  struct TrackParametersAtCollision {
    float pt;
    float eta;
    float phi;
    float dcaXY;
    float dcaZ;
    float sigmaY2;
    float sigmaZY;
    float sigmaZ2;
  };

  template <bool isMC, o2::soa::is_iterator TCollision, o2::soa::is_iterator TTrack>
  bool checkTrack(TCollision const& collision, TTrack const& track, int* rejectReason = nullptr, TrackParametersAtCollision* propagatedParameters = nullptr)
  {
    // Lambda function: Sets the reject reason to the correct value and returns false.
    // Used for every return statement in the checkTrack function where false is returned
    auto reject = [rejectReason](RejectReason reason) {
      if (rejectReason != nullptr) {
        *rejectReason = reason;
      }
      return false;
    };

    if constexpr (isMC) {
      if (!track.has_mcParticle()) {
        return reject(kNoMcParticle);
      }
      if (storeOnlyTrueElectronMC) {
        const auto& mcParticle = track.template mcParticle_as<o2::aod::McParticles>();
        if (std::abs(mcParticle.pdgCode()) != PDG_t::kElectron) {
          return reject(kNotTrueElectron);
        }
      }
    }

    float tofNSigmaEl = mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())];
    if (requireTOF && !(track.hasTOF() && std::fabs(tofNSigmaEl) < maxTOFNsigmaEl)) {
      return reject(kTOFRequired);
    }

    if (!track.hasITS()) {
      return reject(kNoITS);
    }

    if (track.itsChi2NCl() < minchi2its || maxchi2its < track.itsChi2NCl()) {
      return reject(kITSChi2);
    }

    if (track.itsNCls() < min_ncluster_its) {
      return reject(kITSNCls);
    }
    if (track.itsNClsInnerBarrel() < min_ncluster_itsib) {
      return reject(kITSNClsInnerBarrel);
    }

    if (!includeITSsa && !track.hasTPC()) {
      return reject(kNoTPC);
    }

    if (track.hasTPC()) {
      if (track.tpcChi2NCl() < minchi2tpc || maxchi2tpc < track.tpcChi2NCl()) {
        return reject(kTPCChi2);
      }

      if (track.tpcNClsFound() < min_ncluster_tpc) {
        return reject(kTPCNClsFound);
      }

      if (track.tpcNClsCrossedRows() < mincrossedrows) {
        return reject(kTPCCrossedRows);
      }

      if (track.tpcCrossedRowsOverFindableCls() < min_tpc_cr_findable_ratio) {
        return reject(kTPCCrossedRowsOverFindable);
      }

      if (track.tpcFractionSharedCls() > max_frac_shared_clusters_tpc) {
        return reject(kTPCSharedFraction);
      }
    }

    o2::dataformats::DCA mDcaInfoCov; // for Track association
    mDcaInfoCov.set(999, 999, 999, 999, 999);
    auto trackParCov = getTrackParCov(track);
    trackParCov.setPID(o2::track::PID::Electron);
    mVtx.setPos({collision.posX(), collision.posY(), collision.posZ()});
    mVtx.setCov(collision.covXX(), collision.covXY(), collision.covYY(), collision.covXZ(), collision.covYZ(), collision.covZZ());
    bool isPropOK = o2::base::Propagator::Instance()->propagateToDCABxByBz(mVtx, trackParCov, 2.f, matCorr, &mDcaInfoCov);
    if (!isPropOK) {
      return reject(kPropagation);
    }
    float dcaXY = mDcaInfoCov.getY();
    float dcaZ = mDcaInfoCov.getZ();

    if (std::fabs(dcaXY) > dca_xy_max || std::fabs(dcaZ) > dca_z_max) {
      return reject(kDCAxyz);
    }

    float dca3D = 999.f;
    float det = trackParCov.getSigmaY2() * trackParCov.getSigmaZ2() - trackParCov.getSigmaZY() * trackParCov.getSigmaZY();
    if (det < 0) {
      dca3D = 999.f;
    } else {
      float chi2 = (dcaXY * dcaXY * trackParCov.getSigmaZ2() + dcaZ * dcaZ * trackParCov.getSigmaY2() - 2. * dcaXY * dcaZ * trackParCov.getSigmaZY()) / det;
      dca3D = std::sqrt(std::fabs(chi2) / 2.);
    }
    if (dca3D > dca_3d_sigma_max) {
      return reject(kDCA3D);
    }

    if (trackParCov.getPt() < minpt || std::fabs(trackParCov.getEta()) > maxeta) {
      return reject(kPtEta);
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
      return reject(kITSClusterSize);
    }

    if ((track.hasITS() && !track.hasTPC() && !track.hasTRD() && !track.hasTOF()) && maxpt_itssa < track.pt()) {
      return reject(kITSsaPt);
    }

    if (propagatedParameters) {
      *propagatedParameters = {trackParCov.getPt(), trackParCov.getEta(), trackParCov.getPhi(), dcaXY, dcaZ,
                               trackParCov.getSigmaY2(), trackParCov.getSigmaZY(), trackParCov.getSigmaZ2()};
    }

    // if ((track.hasITS() && !track.hasTPC() && !track.hasTRD() && !track.hasTOF()) && maxpt_itssa < track.pt()) {
    //   return false;
    // }

    return true;
  }

  template <o2::soa::is_iterator TCollision, o2::soa::is_iterator TTrack>
  bool isElectron(TCollision const& collision, TTrack const& track)
  {
    if (includeITSsa && (track.hasITS() && !track.hasTPC() && !track.hasTRD() && !track.hasTOF())) [[unlikely]] {
      int total_cluster_size = 0, nl = 0;
      for (unsigned int layer = 0; layer < 7; layer++) {
        int cluster_size_per_layer = track.itsClsSizeInLayer(layer);
        if (cluster_size_per_layer > 0) {
          nl++;
        }
        total_cluster_size += cluster_size_per_layer;
      }

      return (maxMeanITSClusterSize > static_cast<float>(total_cluster_size) / static_cast<float>(nl) * std::cos(std::atan(track.tgl())));
    }
    return isElectron_TPChadrej(collision, track) || isElectron_TOFreq(collision, track);
  }

  template <o2::soa::is_iterator TCollision, o2::soa::is_iterator TTrack>
  bool isElectron_TPChadrej(TCollision const& collision, TTrack const& track)
  {
    float tofNSigmaEl = mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())];

    if (track.tpcNSigmaEl() < minTPCNsigmaEl || maxTPCNsigmaEl < track.tpcNSigmaEl()) {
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

  template <o2::soa::is_iterator TCollision, o2::soa::is_iterator TTrack>
  bool isElectron_TOFreq(TCollision const& collision, TTrack const& track)
  {
    float tofNSigmaEl = mapTOFNsigmaReassociated[std::make_pair(collision.globalIndex(), track.globalIndex())];

    if (minTPCNsigmaPi < track.tpcNSigmaPi() && track.tpcNSigmaPi() < maxTPCNsigmaPi && (min_pin_for_pion_rejection < track.tpcInnerParam() && track.tpcInnerParam() < max_pin_for_pion_rejection)) {
      return false;
    }
    return minTPCNsigmaEl < track.tpcNSigmaEl() && track.tpcNSigmaEl() < maxTPCNsigmaEl && std::fabs(tofNSigmaEl) < maxTOFNsigmaEl;
  }

  template <bool isMC, o2::soa::is_iterator TCollision, typename TTracks>
  void fillTrackInfo(TCollision const& collision, TTracks const& tracks)
  {
    for (const auto& track : tracks) {
      fillTrackTable<isMC>(collision, track);
    }
  }

  template <o2::soa::is_iterator TTrack>
  TrackParametersAtCollision getTrackParametersAtCollision(int collisionId, TTrack const& track)
  {
    auto parameters = mapTrackParametersAtCollision.find(std::make_pair(collisionId, track.globalIndex()));
    if (usePropagatedTrackParameters && parameters != mapTrackParametersAtCollision.end()) {
      return parameters->second;
    }
    return {track.pt(), track.eta(), track.phi(), track.dcaXY(), track.dcaZ(), track.cYY(), track.cZY(), track.cZZ()};
  }

  template <bool isMC, o2::soa::is_iterator TCollision, typename TTracks, typename TSelectedTracks, typename TPositiveTracks, typename TNegativeTracks>
  void selectElectronTracks(TCollision const& collision, TTracks const& tracks, TSelectedTracks& selectedTracks, TPositiveTracks& positiveTracks, TNegativeTracks& negativeTracks, bool fillTrackHistogramsForSelected)
  {
    for (const auto& track : tracks) {
      if (fillHistogramsBeforeSelection) {
        fillTrackHistograms<isMC, true>(track);
      }

      fRegistry.fill(HIST("Track/hTrackRejectReason"), kAllTracks, track.pt());
      int rejectReason = kPassed;
      TrackParametersAtCollision propagatedParameters;
      bool passesTrackSelection = checkTrack<isMC>(collision, track, &rejectReason, &propagatedParameters);
      bool passesElectronSelection = passesTrackSelection && isElectron(collision, track);
      if (passesTrackSelection && !passesElectronSelection) {
        rejectReason = kNotElectron;
      }
      fRegistry.fill(HIST("Track/hTrackRejectReason"), rejectReason, track.pt());
      if constexpr (isMC) {
        if (isTruePrimaryElectron(track)) {
          fRegistry.fill(HIST("TrackTrueElec/hTrackRejectReason"), kAllTracks, track.pt());
          fRegistry.fill(HIST("TrackTrueElec/hTrackRejectReason"), rejectReason, track.pt());
        }
      }

      if (passesElectronSelection) {
        selectedTracks.emplace_back(track);
        if (usePropagatedTrackParameters) {
          mapTrackParametersAtCollision[std::make_pair(collision.globalIndex(), track.globalIndex())] = propagatedParameters;
        }
        if (fillTrackHistogramsForSelected) {
          fillTrackHistograms<isMC>(track);
        }
        if (track.sign() > 0) {
          positiveTracks.emplace_back(track);
        } else {
          negativeTracks.emplace_back(track);
        }
      }
    }
  }

  template <bool isMC, int pairtype, typename TTracks1, typename TTracks2>
  void fillPairInfo(int collisionId, TTracks1 const& tracks1, TTracks2 const& tracks2)
  {
    if constexpr (pairtype == 0) { // ULS
      for (const auto& t1 : tracks1) {
        auto parameters1 = getTrackParametersAtCollision(collisionId, t1);
        for (const auto& t2 : tracks2) {
          auto parameters2 = getTrackParametersAtCollision(collisionId, t2);
          ROOT::Math::PtEtaPhiMVector v1(parameters1.pt, parameters1.eta, parameters1.phi, o2::constants::physics::MassElectron);
          ROOT::Math::PtEtaPhiMVector v2(parameters2.pt, parameters2.eta, parameters2.phi, o2::constants::physics::MassElectron);
          ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
          float phiv = o2::aod::pwgem::dilepton::utils::pairutil::getPhivPair(v1.Px(), v1.Py(), v1.Pz(), v2.Px(), v2.Py(), v2.Pz(), t1.sign(), t2.sign(), dBz);

          fRegistry.fill(HIST("Pair/") + HIST(DileptonSigns[pairtype]) + HIST("hMvsPt"), v12.M(), v12.Pt());
          fRegistry.fill(HIST("Pair/") + HIST(DileptonSigns[pairtype]) + HIST("hMvsPhiV"), phiv, v12.M());

          // to do: test if minMee > Mpion show effect on S/B
          if (v12.M() < minMee || v12.M() > maxMee) { // don't store   //|| v12.M() > maxMee
            continue;
          }

          fRegistry.fill(HIST("Pair/") + HIST(DileptonSigns[pairtype]) + HIST("hMCutMvsPt"), v12.M(), v12.Pt());
          fRegistry.fill(HIST("Pair/") + HIST(DileptonSigns[pairtype]) + HIST("hMCutMvsPhiV"), phiv, v12.M());

          if (v12.M() < slope * phiv + intercept) {
            continue;
          }

          fRegistry.fill(HIST("Pair/") + HIST(DileptonSigns[pairtype]) + HIST("hMPhiCutMvsPt"), v12.M(), v12.Pt());
          fRegistry.fill(HIST("Pair/") + HIST(DileptonSigns[pairtype]) + HIST("hMPhiCutMvsPhiV"), phiv, v12.M());

          if (t1.sign() > 0) { // for positron
            if (std::find(acceptedPosTrackIds_per_collision.begin(), acceptedPosTrackIds_per_collision.end(), t1.globalIndex()) == acceptedPosTrackIds_per_collision.end()) {
              fillTrackHistograms<isMC>(t1);
              acceptedPosTrackIds_per_collision.emplace_back(t1.globalIndex());
            }
          } else { // for electron
            if (std::find(acceptedNegTrackIds_per_collision.begin(), acceptedNegTrackIds_per_collision.end(), t1.globalIndex()) == acceptedNegTrackIds_per_collision.end()) {
              fillTrackHistograms<isMC>(t1);
              acceptedNegTrackIds_per_collision.emplace_back(t1.globalIndex());
            }
          }

          if (t2.sign() > 0) { // for positron
            if (std::find(acceptedPosTrackIds_per_collision.begin(), acceptedPosTrackIds_per_collision.end(), t2.globalIndex()) == acceptedPosTrackIds_per_collision.end()) {
              fillTrackHistograms<isMC>(t2);
              acceptedPosTrackIds_per_collision.emplace_back(t2.globalIndex());
            }
          } else { // for electron
            if (std::find(acceptedNegTrackIds_per_collision.begin(), acceptedNegTrackIds_per_collision.end(), t2.globalIndex()) == acceptedNegTrackIds_per_collision.end()) {
              fillTrackHistograms<isMC>(t2);
              acceptedNegTrackIds_per_collision.emplace_back(t2.globalIndex());
            }
          }
        }
      } // end of ULS pairing
    } else { // LS
      for (const auto& t1 : tracks1) {
        auto parameters1 = getTrackParametersAtCollision(collisionId, t1);
        for (const auto& t2 : tracks2) {
          if (t1.globalIndex() >= t2.globalIndex()) {
            continue;
          }

          auto parameters2 = getTrackParametersAtCollision(collisionId, t2);
          ROOT::Math::PtEtaPhiMVector v1(parameters1.pt, parameters1.eta, parameters1.phi, o2::constants::physics::MassElectron);
          ROOT::Math::PtEtaPhiMVector v2(parameters2.pt, parameters2.eta, parameters2.phi, o2::constants::physics::MassElectron);
          ROOT::Math::PtEtaPhiMVector v12 = v1 + v2;
          float phiv = o2::aod::pwgem::dilepton::utils::pairutil::getPhivPair(v1.Px(), v1.Py(), v1.Pz(), v2.Px(), v2.Py(), v2.Pz(), t1.sign(), t2.sign(), dBz);
          fRegistry.fill(HIST("Pair/") + HIST(DileptonSigns[pairtype]) + HIST("hMvsPt"), v12.M(), v12.Pt());
          fRegistry.fill(HIST("Pair/") + HIST(DileptonSigns[pairtype]) + HIST("hMvsPhiV"), phiv, v12.M());
        }
      } // end of LS pairing
    }
  }

  template <o2::soa::is_iterator TTrack>
  bool isTruePrimaryElectron(TTrack const& track)
  {
    if (!track.has_mcParticle()) {
      return false;
    }
    const auto mcParticle = track.template mcParticle_as<o2::aod::McParticles>();
    return std::abs(mcParticle.pdgCode()) == PDG_t::kElectron && mcParticle.isPhysicalPrimary(); // o2-linter: disable=pdg/explicit-code (electron)
  }

  template <bool isMC, bool beforeSelection = false, o2::soa::is_iterator TTrack>
  void fillTrackHistograms(TTrack const& track)
  {
    constexpr int kDirAllTracks = beforeSelection ? 2 : 0;
    fillTrackHistogramsImpl<isMC, kDirAllTracks>(track);
    if constexpr (isMC) {
      if (isTruePrimaryElectron(track)) {
        fillTrackHistogramsImpl<isMC, kDirAllTracks + 1>(track);
      }
    }
  }

  template <bool isMC, int trackType, o2::soa::is_iterator TTrack>
  void fillTrackHistogramsImpl(TTrack const& track)
  {
    float mcTunedTPCSignal = 0.f;
    if constexpr (isMC) {
      mcTunedTPCSignal = track.mcTunedTPCSignal();
    }

    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hPt"), track.pt());
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hEtaPhi"), track.phi(), track.eta());
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hQoverPt"), track.sign() / track.pt());
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hRelDeltaPt"), track.pt(), track.sigma1Pt() * track.pt());
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hDCAxyz"), track.dcaXY(), track.dcaZ());
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hDCAxy_Pt"), track.pt(), track.dcaXY());
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hDCAz_Pt"), track.pt(), track.dcaZ());
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hDCAxyzSigma"), track.dcaXY() / std::sqrt(track.cYY()), track.dcaZ() / std::sqrt(track.cZZ()));
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hDCAxyRes_Pt"), track.pt(), std::sqrt(track.cYY()) * 1e+4); // convert cm to um
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hDCAzRes_Pt"), track.pt(), std::sqrt(track.cZZ()) * 1e+4);  // convert cm to um

    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hNclsTPC"), track.tpcNClsFound());
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hNcrTPC"), track.tpcNClsCrossedRows());
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hChi2TPC"), track.tpcChi2NCl());
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hTPCNcr2Nf"), track.tpcCrossedRowsOverFindableCls());
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hTPCNcls2Nf"), track.tpcFoundOverFindableCls());
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hTPCNclsShared"), track.pt(), track.tpcFractionSharedCls());
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hTPCdEdx"), track.tpcInnerParam(), track.tpcSignal());
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hTPCdEdxMC"), track.tpcInnerParam(), mcTunedTPCSignal);
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hTPCNsigmaEl"), track.tpcInnerParam(), track.tpcNSigmaEl());
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hTPCNsigmaPi"), track.tpcInnerParam(), track.tpcNSigmaPi());

    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hChi2TOF"), track.tofChi2());
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hTOFbeta"), track.p(), track.beta());
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hTOFNsigmaEl"), track.p(), track.tofNSigmaEl());
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hTOFNsigmaPi"), track.p(), track.tofNSigmaPi());

    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hNclsITS"), track.itsNCls());
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hChi2ITS"), track.itsChi2NCl());
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hITSClusterMap"), track.itsClusterMap());

    int totalClusterSize = 0, nl = 0;
    for (unsigned int layer = 0; layer < 7; layer++) { // o2-linter: disable=magic-number (number of ITS layers)
      int clusterSizePerLayer = track.itsClsSizeInLayer(layer);
      if (clusterSizePerLayer > 0) {
        nl++;
      }
      totalClusterSize += clusterSizePerLayer;
    }

    int totalClusterSizeIb = 0, nl_ib = 0;
    for (unsigned int layer = 0; layer < 3; layer++) { // o2-linter: disable=magic-number (number of inner barrel layers)
      int clusterSizePerLayer = track.itsClsSizeInLayer(layer);
      if (clusterSizePerLayer > 0) {
        nl_ib++;
      }
      totalClusterSizeIb += clusterSizePerLayer;
    }

    int totalClusterSizeOb = 0, nlOb = 0;
    for (unsigned int layer = 3; layer < 7; layer++) { // o2-linter: disable=magic-number (number of outer barrel layers)
      int clusterSizePerLayer = track.itsClsSizeInLayer(layer);
      if (clusterSizePerLayer > 0) {
        nlOb++;
      }
      totalClusterSizeOb += clusterSizePerLayer;
    }
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hMeanClusterSizeITS"), track.p(), static_cast<float>(totalClusterSize) / static_cast<float>(nl) * std::cos(std::atan(track.tgl())));
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hMeanClusterSizeITSib"), track.p(), static_cast<float>(totalClusterSizeIb) / static_cast<float>(nl_ib) * std::cos(std::atan(track.tgl())));
    fRegistry.fill(HIST(TrackDirs[trackType]) + HIST("hMeanClusterSizeITSob"), track.p(), static_cast<float>(totalClusterSizeOb) / static_cast<float>(nlOb) * std::cos(std::atan(track.tgl())));
  }

  template <bool isMC, o2::soa::is_iterator TCollision, o2::soa::is_iterator TTrack>
  void fillTrackTable(TCollision const& collision, TTrack const& track)
  {
    auto parameters = getTrackParametersAtCollision(collision.globalIndex(), track);
    emprimaryelectrons(collision.globalIndex(), track.globalIndex(), track.sign(),
                       parameters.pt, parameters.eta, parameters.phi, parameters.dcaXY, parameters.dcaZ, parameters.sigmaY2, parameters.sigmaZY, parameters.sigmaZ2,
                       track.tpcNClsFindable(), track.tpcNClsFindableMinusFound(), track.tpcNClsFindableMinusCrossedRows(), track.tpcNClsShared(),
                       track.tpcChi2NCl(), track.tpcInnerParam(),
                       track.tpcSignal(), track.tpcNSigmaEl(), track.tpcNSigmaPi(), track.tpcNSigmaKa(), track.tpcNSigmaPr(),
                       track.beta(), track.tofNSigmaEl(),
                       track.itsClusterSizes(), track.itsChi2NCl(), track.tofChi2(), track.detectorMap());

    if constexpr (isMC) {
      emprimaryelectronsDeDxMC(track.mcTunedTPCSignal());
    }
  }

  std::vector<int> acceptedPosTrackIds_per_collision;
  std::vector<int> acceptedNegTrackIds_per_collision;
  // Filter trackFilter = minpt < o2::aod::track::pt && nabs(o2::aod::track::eta) < maxeta && o2::aod::track::itsChi2NCl < maxchi2its && ncheckbit(aod::track::v001::detectorMap, (uint8_t)o2::aod::track::ITS) == true && nabs(o2::aod::track::dcaXY) < dca_xy_max && nabs(o2::aod::track::dcaZ) < dca_z_max;
  // Filter trackFilter
  // using MyFilteredTracks = soa::Filtered<MyTracks>;
  o2::framework::Partition<MyTracks> posTracks = o2::aod::track::signed1Pt > 0.f;
  o2::framework::Partition<MyTracks> negTracks = o2::aod::track::signed1Pt < 0.f;

  std::unordered_map<int, double> mapCollisionTime;
  std::unordered_map<int, double> mapCollisionTimeError;

  std::map<std::pair<int, int>, float> mapTOFNsigmaReassociated; // map pair(collisionId, trackId) -> tof n sigma
  std::map<std::pair<int, int>, float> mapTOFBetaReassociated;   // map pair(collisionId, trackId) -> tof beta
  std::map<std::pair<int, int>, TrackParametersAtCollision> mapTrackParametersAtCollision;

  // ---------- for data ----------
  void processRec(MyCollisions const& collisions, MyBCs const& bcs, MyTracks const& tracks, TV0PhotonsKF const& v0photons, o2::aod::TrackAssoc const& trackIndices)
  {
    initCCDB(bcs.iteratorAt(0));
    mTOFResponse->processSetup(bcs.iteratorAt(0));

    for (const auto& track : tracks) {
      mapCollisionTime.try_emplace(track.collisionId(), track.tofEvTime());
      mapCollisionTimeError.try_emplace(track.collisionId(), track.tofEvTimeErr());
    }
    calculateTOFNSigmaWithReassociation<true>(collisions, bcs, tracks, trackIndices);

    for (const auto& collision : collisions) {
      if (!collision.isSelected()) {
        continue;
      }

      auto varFillingMode = static_cast<enumFillingMode>(fillingMode.value);

      const auto& v0photons_per_coll = v0photons.sliceBy(perCol_pcm, collision.globalIndex());
      if (photonsNeeded && v0photons_per_coll.size() == 0) {
        continue;
      }

      auto trackIdsThisCollision = trackIndices.sliceBy(trackIndicesPerCollision, collision.globalIndex());
      mapTrackParametersAtCollision.clear();
      std::vector<MyTrack> tracksPerCollision;
      std::vector<MyTrack> selectedTracksPerCollision;
      std::vector<MyTrack> posTracksPerCollision;
      std::vector<MyTrack> negTracksPerCollision;
      tracksPerCollision.reserve(trackIdsThisCollision.size());
      selectedTracksPerCollision.reserve(trackIdsThisCollision.size());
      posTracksPerCollision.reserve(trackIdsThisCollision.size());
      negTracksPerCollision.reserve(trackIdsThisCollision.size());
      acceptedPosTrackIds_per_collision.reserve(trackIdsThisCollision.size());
      acceptedNegTrackIds_per_collision.reserve(trackIdsThisCollision.size());

      for (const auto& trackId : trackIdsThisCollision) {
        auto track = trackId.template track_as<MyTracks>();
        tracksPerCollision.emplace_back(track);
      }
      selectElectronTracks<false>(collision, tracksPerCollision, selectedTracksPerCollision, posTracksPerCollision, negTracksPerCollision, varFillingMode == enumFillingMode::SingleTrack);

      auto iterEp = tracks.begin();
      auto iterEm = tracks.begin();
      auto iterTrack = tracks.begin();
      auto iterPhoton = v0photons.begin();

      switch (varFillingMode) {
        case enumFillingMode::SingleTrack:
          fillTrackInfo<false>(collision, selectedTracksPerCollision);
          break;
        case enumFillingMode::EpEmPairs:
          fillPairInfo<false, 0>(collision.globalIndex(), posTracksPerCollision, negTracksPerCollision); // ULS
          if (fillLS) {
            fillPairInfo<false, 1>(collision.globalIndex(), posTracksPerCollision, posTracksPerCollision); // LS++
            fillPairInfo<false, 2>(collision.globalIndex(), negTracksPerCollision, negTracksPerCollision); // LS--
          }
          if ((!acceptedPosTrackIds_per_collision.empty() && !acceptedNegTrackIds_per_collision.empty())) {
            for (const auto& posId : acceptedPosTrackIds_per_collision) {
              iterEp.setCursor(posId);
              fillTrackTable<false>(collision, iterEp);
            }
            for (const auto& eleId : acceptedNegTrackIds_per_collision) {
              iterEm.setCursor(eleId);
              fillTrackTable<false>(collision, iterEm);
            }
          }
          break;
        case enumFillingMode::EpEmPairsAndPhoton:
          std::set<int64_t> tracksToFill;

          fillPairInfo<false, 0>(collision.globalIndex(), posTracksPerCollision, negTracksPerCollision); // ULS
          if (fillLS) {
            fillPairInfo<false, 1>(collision.globalIndex(), posTracksPerCollision, posTracksPerCollision); // LS++
            fillPairInfo<false, 2>(collision.globalIndex(), negTracksPerCollision, negTracksPerCollision); // LS--
          }
          if (v0photons_per_coll.size() >= 1 && ((!acceptedPosTrackIds_per_collision.empty() && !acceptedNegTrackIds_per_collision.empty()))) {
            if (!fillWithEtaMassCut) {
              for (const auto& posId : acceptedPosTrackIds_per_collision) {
                iterEp.setCursor(posId);
                fillTrackTable<false>(collision, iterEp);
              }
              for (const auto& eleId : acceptedNegTrackIds_per_collision) {
                iterEm.setCursor(eleId);
                fillTrackTable<false>(collision, iterEm);
              }
            } else {
              for (const auto& posId : acceptedPosTrackIds_per_collision) {
                iterEp.setCursor(posId);
                ROOT::Math::PtEtaPhiMVector vEp(iterEp.pt(), iterEp.eta(), iterEp.phi(), o2::constants::physics::MassElectron);
                for (const auto& eleId : acceptedNegTrackIds_per_collision) {
                  iterEm.setCursor(eleId);
                  ROOT::Math::PtEtaPhiMVector vEm(iterEm.pt(), iterEm.eta(), iterEm.phi(), o2::constants::physics::MassElectron);
                  for (const auto& photonId : v0photons_per_coll) {
                    iterPhoton.setCursor(photonId.globalIndex());
                    ROOT::Math::PtEtaPhiMVector vPhoton(iterPhoton.pt(), iterPhoton.eta(), iterPhoton.phi(), o2::constants::physics::MassPhoton);
                    ROOT::Math::PtEtaPhiMVector vTotal = vEp + vEm + vPhoton;

                    if (vTotal.M() < minMeegamma || vTotal.M() > maxMeegamma) { // don't store
                      continue;
                    }
                    tracksToFill.insert(posId); // store independently
                    tracksToFill.insert(eleId);
                  }
                }
              }
            }
          }
          if (fillWithEtaMassCut) {
            for (const auto& trackId : tracksToFill) {
              iterTrack.setCursor(trackId);
              fillTrackTable<false>(collision, iterTrack);
            }
          }
          break;
      }

      acceptedPosTrackIds_per_collision.clear();
      acceptedNegTrackIds_per_collision.clear();
    } // end of collision loop
    mapCollisionTime.clear();
    mapCollisionTimeError.clear();
    mapTOFNsigmaReassociated.clear();
    mapTOFBetaReassociated.clear();
  }
  PROCESS_SWITCH(skimmerPrimaryElectronFromDalitzEE, processRec, "process reconstructed info only", false); // standalone

  // void processRec_SWT(MyCollisionsWithSWT const& collisions, MyBCs const& bcs, MyTracks const& tracks, aod::V0PhotonsKF const& v0photons, aod::TrackAssoc const& trackIndices)
  // {
  //   initCCDB(bcs.iteratorAt(0));

  //   mTOFResponse->processSetup(bcs.iteratorAt(0));
  //   for (const auto& track : tracks) {
  //     mapCollisionTime.try_emplace(track.collisionId(), track.tofEvTime());
  //     mapCollisionTimeError.try_emplace(track.collisionId(), track.tofEvTimeErr());
  //   }
  //   calculateTOFNSigmaWithReassociation<true>(collisions, bcs, tracks, trackIndices);

  //   for (const auto& collision : collisions) {
  //     if (!collision.isSelected()) {
  //       continue;
  //     }

  //     if (collision.swtaliastmp_raw() == 0) {
  //       continue;
  //     }

  //     const auto& v0photons_per_coll = v0photons.sliceBy(perCol_pcm, collision.globalIndex());
  //     const auto& posTracks_per_coll = posTracks->sliceByCached(o2::aod::track::collisionId, collision.globalIndex(), cache);
  //     const auto& negTracks_per_coll = negTracks->sliceByCached(o2::aod::track::collisionId, collision.globalIndex(), cache);
  //     const auto& slicedTracks = tracks.sliceBy(perTracksCollision, collision.globalIndex());
  //     acceptedPosTrackIds_per_collision.reserve(posTracks_per_coll.size());
  //     acceptedNegTrackIds_per_collision.reserve(negTracks_per_coll.size());

  //     if(!fillWithPairs){
  //       fillTrackInfo<false>(collision, slicedTracks);
  //     }else{
  //       fillPairInfo<false, 0>(collision, posTracks_per_coll, negTracks_per_coll); // ULS
  //       if (fillLS) {
  //         fillPairInfo<false, 1>(collision, posTracks_per_coll, posTracks_per_coll); // LS++
  //         fillPairInfo<false, 2>(collision, negTracks_per_coll, negTracks_per_coll); // LS--
  //       }

  //       if ((v0photons_per_coll.size() >= 1 &&  !acceptedPosTrackIds_per_collision.empty() && !acceptedNegTrackIds_per_collision.empty()) || (acceptedPosTrackIds_per_collision.size() >= 2 && acceptedNegTrackIds_per_collision.size() >= 2)) {
  //         // LOGF(info, "v0photons_per_coll.size() = %d, acceptedPosTrackIds_per_collision.size() = %d, acceptedNegTrackIds_per_collision.size() = %d", v0photons_per_coll.size(), acceptedPosTrackIds_per_collision.size(), acceptedNegTrackIds_per_collision.size());
  //         for (const auto& posId : acceptedPosTrackIds_per_collision) {
  //           const auto& pos = tracks.rawIteratorAt(posId);
  //           fillTrackTable<false>(collision, pos);
  //         }
  //         for (const auto& eleId : acceptedNegTrackIds_per_collision) {
  //           const auto& ele = tracks.rawIteratorAt(eleId);
  //           fillTrackTable<false>(collision, ele);
  //         }
  //       }
  //     }

  //     acceptedPosTrackIds_per_collision.clear();
  //     acceptedNegTrackIds_per_collision.clear();

  //   } // end of collision loop
  // }
  // PROCESS_SWITCH(skimmerPrimaryElectronFromDalitzEE, processRec_SWT, "process reconstructed info with CEFP", false); // with cefp

  // using MyFilteredTracksMC = soa::Filtered<MyTracksMC>;
  o2::framework::Partition<MyTracksMC> posTracksMC = o2::aod::track::signed1Pt > 0.f;
  o2::framework::Partition<MyTracksMC> negTracksMC = o2::aod::track::signed1Pt < 0.f;
  // ---------- for MC ----------
  void processMC(MyCollisionsMC const& collisions, o2::aod::McCollisions const&, MyBCs const& bcs, MyTracksMC const& tracks, TV0PhotonsKF const& v0photons, o2::aod::TrackAssoc const& trackIndices, o2::aod::McParticles const&)
  {
    uint64_t nCollisSel = 0;
    uint64_t nNoMcColl = 0;
    uint64_t nProcessedCollisions = 0;
    uint64_t nCheckTrack = 0;

    initCCDB(bcs.iteratorAt(0));

    mTOFResponse->processSetup(bcs.iteratorAt(0));
    for (const auto& track : tracks) {
      mapCollisionTime.try_emplace(track.collisionId(), track.tofEvTime());
      mapCollisionTimeError.try_emplace(track.collisionId(), track.tofEvTimeErr());
    }
    calculateTOFNSigmaWithReassociation<true>(collisions, bcs, tracks, trackIndices);

    for (const auto& collision : collisions) {
      if (!collision.has_mcCollision()) {
        nNoMcColl++;
        continue;
      }

      if (!collision.isSelected()) {
        nCollisSel++;
        continue;
      }
      nProcessedCollisions++;

      auto varFillingMode = static_cast<enumFillingMode>(fillingMode.value);

      const auto& v0photons_per_coll = v0photons.sliceBy(perCol_pcm, collision.globalIndex());
      if (photonsNeeded && v0photons_per_coll.size() == 0) {
        continue;
      }

      auto trackIdsThisCollision = trackIndices.sliceBy(trackIndicesPerCollision, collision.globalIndex());
      mapTrackParametersAtCollision.clear();
      std::vector<MyTrackMC> tracksPerCollision;
      std::vector<MyTrackMC> selectedTracksPerCollision;
      std::vector<MyTrackMC> posTracksPerCollision;
      std::vector<MyTrackMC> negTracksPerCollision;
      tracksPerCollision.reserve(trackIdsThisCollision.size());
      selectedTracksPerCollision.reserve(trackIdsThisCollision.size());
      posTracksPerCollision.reserve(trackIdsThisCollision.size());
      negTracksPerCollision.reserve(trackIdsThisCollision.size());
      acceptedPosTrackIds_per_collision.reserve(trackIdsThisCollision.size());
      acceptedNegTrackIds_per_collision.reserve(trackIdsThisCollision.size());

      for (const auto& trackId : trackIdsThisCollision) {
        auto track = trackId.template track_as<MyTracksMC>();
        tracksPerCollision.emplace_back(track);
      }
      selectElectronTracks<true>(collision, tracksPerCollision, selectedTracksPerCollision, posTracksPerCollision, negTracksPerCollision, varFillingMode == enumFillingMode::SingleTrack);

      auto iterEp = tracks.begin();
      auto iterEm = tracks.begin();
      auto iterTrack = tracks.begin();
      auto iterPhoton = v0photons.begin();

      switch (varFillingMode) {
        case enumFillingMode::SingleTrack:
          fillTrackInfo<true>(collision, selectedTracksPerCollision);
          break;
        case enumFillingMode::EpEmPairs:
          fillPairInfo<true, 0>(collision.globalIndex(), posTracksPerCollision, negTracksPerCollision); // ULS
          if (fillLS) {
            fillPairInfo<true, 1>(collision.globalIndex(), posTracksPerCollision, posTracksPerCollision); // LS++
            fillPairInfo<true, 2>(collision.globalIndex(), negTracksPerCollision, negTracksPerCollision); // LS--
          }
          if ((!acceptedPosTrackIds_per_collision.empty() && !acceptedNegTrackIds_per_collision.empty())) {
            for (const auto& posId : acceptedPosTrackIds_per_collision) {
              iterEp.setCursor(posId);
              fillTrackTable<true>(collision, iterEp);
            }
            for (const auto& eleId : acceptedNegTrackIds_per_collision) {
              iterEm.setCursor(eleId);
              fillTrackTable<true>(collision, iterEm);
            }
          }
          break;
        case enumFillingMode::EpEmPairsAndPhoton:
          std::set<int64_t> tracksToFill;

          fillPairInfo<true, 0>(collision.globalIndex(), posTracksPerCollision, negTracksPerCollision); // ULS
          if (fillLS) {
            fillPairInfo<true, 1>(collision.globalIndex(), posTracksPerCollision, posTracksPerCollision); // LS++
            fillPairInfo<true, 2>(collision.globalIndex(), negTracksPerCollision, negTracksPerCollision); // LS--
          }
          if (v0photons_per_coll.size() >= 1 && ((!acceptedPosTrackIds_per_collision.empty() && !acceptedNegTrackIds_per_collision.empty()))) {
            if (!fillWithEtaMassCut) {
              for (const auto& posId : acceptedPosTrackIds_per_collision) {
                iterEp.setCursor(posId);
                fillTrackTable<true>(collision, iterEp);
              }
              for (const auto& eleId : acceptedNegTrackIds_per_collision) {
                iterEm.setCursor(eleId);
                fillTrackTable<true>(collision, iterEm);
              }
            } else {
              for (const auto& posId : acceptedPosTrackIds_per_collision) {
                iterEp.setCursor(posId);
                ROOT::Math::PtEtaPhiMVector vEp(iterEp.pt(), iterEp.eta(), iterEp.phi(), o2::constants::physics::MassElectron);
                for (const auto& eleId : acceptedNegTrackIds_per_collision) {
                  iterEm.setCursor(eleId);
                  ROOT::Math::PtEtaPhiMVector vEm(iterEm.pt(), iterEm.eta(), iterEm.phi(), o2::constants::physics::MassElectron);
                  for (const auto& photonId : v0photons_per_coll) {
                    iterPhoton.setCursor(photonId.globalIndex());
                    ROOT::Math::PtEtaPhiMVector vPhoton(iterPhoton.pt(), iterPhoton.eta(), iterPhoton.phi(), o2::constants::physics::MassPhoton);
                    ROOT::Math::PtEtaPhiMVector vTotal = vEp + vEm + vPhoton;

                    if (vTotal.M() < minMeegamma || vTotal.M() > maxMeegamma) { // don't store
                      continue;
                    }
                    tracksToFill.insert(posId); // store independently
                    tracksToFill.insert(eleId);
                  }
                }
              }
            }
          }
          if (fillWithEtaMassCut) {
            for (const auto& trackId : tracksToFill) {
              iterTrack.setCursor(trackId);
              fillTrackTable<true>(collision, iterTrack);
            }
          }
          break;
      }

      acceptedPosTrackIds_per_collision.clear();
      acceptedNegTrackIds_per_collision.clear();
    } // end of collision loop
    mapCollisionTime.clear();
    mapCollisionTimeError.clear();
    mapTOFNsigmaReassociated.clear();
    mapTOFBetaReassociated.clear();

    LOG(info) << "Total collisions: " << collisions.size();
    LOG(info) << "No MC collision: " << nNoMcColl;
    LOG(info) << "Rejected by selection: " << nCollisSel;
    LOG(info) << "Processed collisions: " << nProcessedCollisions;
    LOG(info) << "Invalid track: " << nCheckTrack;
  }
  PROCESS_SWITCH(skimmerPrimaryElectronFromDalitzEE, processMC, "process reconstructed and MC info ", true);
};

#endif // PWGEM_PHOTONMESON_TABLEPRODUCER_SKIMMERPRIMARYELECTRONFROMDALITZEE_H_
