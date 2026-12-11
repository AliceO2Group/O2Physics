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

/// \author Maxim Virta (maxim.virta@cern.ch), junlee kim (junlee.kim@cern.ch)
/// \brief flow measurement with q-vectors
/// \file jEPFlowAnalysis.cxx
/// \since Jul 2024

#include "PWGCF/JCorran/Core/FlowJHistManager.h"
#include "PWGJE/DataModel/Jet.h"
#include "PWGJE/DataModel/JetReducedData.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/RCTSelectionFlags.h"
#include "Common/Core/EventPlaneHelper.h"
#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/FT0Corrected.h"
#include "Common/DataModel/Qvectors.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CCDB/CcdbApi.h>
#include <CommonConstants/MathConstants.h>
#include <FT0Base/Geometry.h>
#include <FV0Base/Geometry.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/Expressions.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <TComplex.h>
#include <TH3.h>
#include <THn.h>
#include <TProfile3D.h>

#include <RtypesCore.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::aod::rctsel;
using namespace o2::constants::physics;
using namespace std;

using MyCollisions = soa::Join<aod::Collisions, aod::EvSels, aod::Qvectors, aod::FT0sCorrected>;
using MyTracks = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection>;
using MyJetCollisions = soa::Join<aod::JCollisions, aod::JCollisionPIs>;
using MyJets = aod::ChargedJets;

using MyCollisionsMC = soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Cs, aod::McCollisionLabels>;
using MyTracksMC = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection, aod::McTrackLabels>;

struct JEPFlowAnalysis {
  enum Q2selMethod {
    kNosel = 0,
    kHsel,
    kHistsel
  };

  Service<o2::framework::O2DatabasePDG> pdg{};

  HistogramRegistry epFlowHistograms{"EPFlow", {}, OutputObjHandlingPolicy::AnalysisObject, true, true};
  EventPlaneHelper helperEP;
  o2::ft0::Geometry ft0geom;
  o2::fv0::Geometry* fv0geom = nullptr;
  FlowJHistManager histManager;
  bool debug = kFALSE;
  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  o2::ccdb::CcdbApi ccdbApi;

  struct : ConfigurableGroup {
    Configurable<std::string> cfgUrl{"cfgUrl",
                                     "http://alice-ccdb.cern.ch", "Address of the CCDB to browse"};
    Configurable<int64_t> nolaterthan{"nolaterthan",
                                      std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count(),
                                      "Latest acceptable timestamp of creation for the object"};
  } cfgCcdbParam;

  struct : ConfigurableGroup {
    Configurable<bool> requireRCTFlagChecker{"requireRCTFlagChecker", true, "Check event quality in run condition table"};
    Configurable<std::string> cfgEvtRCTFlagCheckerLabel{"cfgEvtRCTFlagCheckerLabel", "CBT_hadronPID", "Evt sel: RCT flag checker label"};
    Configurable<bool> cfgEvtRCTFlagCheckerZDCCheck{"cfgEvtRCTFlagCheckerZDCCheck", false, "Evt sel: RCT flag checker ZDC check"};
    Configurable<bool> cfgEvtRCTFlagCheckerLimitAcceptAsBad{"cfgEvtRCTFlagCheckerLimitAcceptAsBad", true, "Evt sel: RCT flag checker treat Limited Acceptance As Bad"};
  } rctCut;
  RCTFlagsChecker rctChecker;

  // Set Configurables here
  struct : ConfigurableGroup {
    Configurable<float> cfgPtMin{"cfgPtMin", 0.2f, "Minimum pT used for track seletion."};
    Configurable<float> cfgEtaMax{"cfgEtaMax", 1.f, "Maximum eta used for track selection."};
  } cfgTrackCuts;

  Configurable<bool> cfgAddEvtSel{"cfgAddEvtSel", true, "event selection"};
  Configurable<int> cfgEvtSel{"cfgEvtSel", 0, "Event selection flags\n0: Sel8\n1: Sel8+kIsGoodZvtxFT0vsPV+kNoSameBunchPileup\n2: Sel8+kIsGoodZvtxFT0vsPV+kNoSameBunchPileup+kNoCollInTimeRangeStandard\n3: Sel8+kNoSameBunchPileup"};
  Configurable<int> cfgMaxOccupancy{"cfgMaxOccupancy", 999999, "maximum occupancy of tracks in neighbouring collisions in a given time range"};
  Configurable<int> cfgMinOccupancy{"cfgMinOccupancy", 0, "maximum occupancy of tracks in neighbouring collisions in a given time range"};

  Configurable<bool> cfgEffCor{"cfgEffCor", false, "flag for efficiency correction"};
  Configurable<std::string> cfgEffCorDir{"cfgEffCorDir", "Users/n/nmallick/Run3OO/Eff/LHC25h3b_FT0C", "path for efficiency correction"};

  Configurable<bool> cfgGainEq{"cfgGainEq", false, "flag for gain equalization"};
  Configurable<std::string> cfgGainEqPath{"cfgGainEqPath", "Users/j/junlee/Qvector/GainEq", "CCDB path for gain equalization constants"};

  struct : ConfigurableGroup {
    Configurable<bool> cfgTrkSelFlag{"cfgTrkSelFlag", true, "flag for track selection"};
    Configurable<bool> cfgSystStudy{"cfgSystStudy", false, "flag for syst study"};
    Configurable<int> cfgITSNCls{"cfgITSNCls", 5, "minimum number of its clusters"};
    Configurable<int> cfgTPCNclsCR{"cfgTPCNclsCR", 70, "minimum number of tpc cluster crossed rows"};
    Configurable<float> cfgTPCChi2{"cfgTPCChi2", 4.0, "maximum TPC chi2"};
    Configurable<float> cfgITSChi2{"cfgITSChi2", 36.0, "maximum ITS chi2"};
    Configurable<float> cfgdcaZ{"cfgdcaZ", 2.0, "maximum dca z"};
    Configurable<float> cfgdcaXY0{"cfgdcaXY0", 0.0105, "maximum constant dca xy"};
    Configurable<float> cfgdcaXY1{"cfgdcaXY1", 0.035, "maximum pt deepdent dca xy"};
  } cfgTrackQualityCuts;

  Configurable<int> cfgnTotalSystem{"cfgnTotalSystem", 7, "Total number of detectors in qVectorsTable"};
  Configurable<int> cfgnMode{"cfgnMode", 1, "the number of modulations"};

  Configurable<bool> cfgManShiftCorr{"cfgManShiftCorr", false, "additional shift correction"};
  Configurable<std::string> cfgShiftPath{"cfgShiftPath", "Users/j/junlee/Qvector/QvecCalib/Shift", "Path for Shift"};
  Configurable<float> cfgVertexZ{"cfgVertexZ", 10.0, "Maximum vertex Z selection"};

  Configurable<int> cfgq2analysis{"cfgq2analysis", 0, "ese analysis selection mode"};
  Configurable<std::vector<float>> cfgMultq2SelBin{"cfgMultq2SelBin", {0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 100}, ""};
  Configurable<std::vector<float>> cfgMultq2high{"cfgMultq2high", {}, ""};
  Configurable<std::vector<float>> cfgMultq2low{"cfgMultq2low", {}, ""};
  Configurable<float> cfgQ2SelFrac{"cfgQ2SelFrac", 0.5, "ese analysis q2 selection with cfgq2analysis=2"};

  Configurable<int> cfgJetSubEvtSel{"cfgJetSubEvtSel", 0, "0: none, 1: Ratio, 2: relative ratio"};
  Configurable<std::vector<float>> cfgJetSubEvlSelVar{"cfgJetSubEvlSelVar", {}, ""};

  Configurable<std::string> cfgQselHistPath{"cfgQselHistPath", "", "CCDB path for q2 histogram"};
  Configurable<bool> cfgEventQAonly{"cfgEventQAonly", false, "event loop only"};

  Configurable<bool> cfgSelEvtTwoHP{"cfgSelEvtTwoHP", false, "event selection with two high pT"};
  Configurable<float> cfgHighPtSel{"cfgHighPtSel", 5.0, "pT threshold with cfgSelEvtTwoHP"};
  Configurable<float> cfgTwoLPAngle{"cfgTwoLPAngle", 0.5, "azimuthal difference between two LP"};
  Configurable<float> cfgEtaBalancing{"cfgEtaBalancing", 0.5, "pseudorapidity difference between two LP"};

  struct : ConfigurableGroup {
    Configurable<float> cfgJetR{"cfgJetR", 0.4, "Jet radius"};
    Configurable<float> cfgJetEtaMax{"cfgJetEtaMax", 0.4, "Jet eta acceptance"};
    Configurable<float> cfgJetPtMin{"cfgJetPtMin", 10.0, "Jet pt threshold"};
  } cfgJetCuts;

  Configurable<std::string> cfgDetName{"cfgDetName", "FT0C", "The name of detector to be analyzed"};
  Configurable<std::string> cfgRefAName{"cfgRefAName", "TPCPos", "The name of detector for reference A"};
  Configurable<std::string> cfgRefBName{"cfgRefBName", "TPCNeg", "The name of detector for reference B"};

  ConfigurableAxis cfgAxisCent{"cfgAxisCent", {100, 0, 100}, ""};
  ConfigurableAxis cfgAxisPt{"cfgAxisPt", {VARIABLE_WIDTH, 0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.5, 4.0, 4.5, 5.0, 6.0, 7.0, 8.0, 10.0, 12.0, 15.0, 30.0, 50.0, 70.0, 100.0}, ""};
  ConfigurableAxis cfgAxisEta{"cfgAxisEta", {20, -1, 1}, ""};
  ConfigurableAxis cfgAxisCos{"cfgAxisCos", {102, -1.02, 1.02}, ""};
  ConfigurableAxis cfgAxisQvec{"cfgAxisQvec", {200, -5.0, 5.0}, ""};
  ConfigurableAxis cfgAxisQ2{"cfgAxisQ2", {100, 0, 10}, ""};
  ConfigurableAxis cfgAxisAmp{"cfgAxisAmp", {100, 0, 1e5}, ""};
  ConfigurableAxis cfgAxisAmpR{"cfgAxisAmpR", {VARIABLE_WIDTH, 0.0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0}, ""};
  ConfigurableAxis cfgAxisActR{"cfgAxisActR", {100, 0, 100}, ""};

  ConfigurableAxis cfgAxisCentMC{"cfgAxisCentMC", {5, 0, 100}, ""};
  ConfigurableAxis cfgAxisVtxZMC{"cfgAxisVtxZMC", {20, -10, 10}, ""};
  ConfigurableAxis cfgAxisEtaMC{"cfgAxisEtaMC", {20, -1, 1}, ""};
  ConfigurableAxis cfgAxisPhiMC{"cfgAxisPhiMC", {36, 0, constants::math::PI * 2.0}, ""};
  ConfigurableAxis cfgAxisPtMC{"cfgAxisPtMC", {VARIABLE_WIDTH, 0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.5, 4.0, 4.5, 5.0, 6.0, 7.0, 8.0, 10.0, 12.0, 15.0, 30.0, 50.0, 70.0, 100.0}, ""};

  Filter trackFilter = (aod::track::pt > cfgTrackCuts.cfgPtMin) && (nabs(aod::track::eta) < cfgTrackCuts.cfgEtaMax);
  Preslice<MyJets> jetsPerCollision = aod::jet::collisionId;

  int detId = 0;
  int refAId = 4;
  int refBId = 5;
  int harmInd = 0;

  int currentRunNumber = -999;
  int lastRunNumber = -999;

  float cent = -1.;

  float minQvecAmp = 1e-5;
  float minChg = 0.1;
  float q2Mag = -1.;

  float activity = -1.;
  float qOvecM = -1.;

  float leadingPt = -1.;
  float leadingPhi = -999.;
  float leadingEta = -999.;

  float subleadingPt = -1.;
  float subleadingPhi = -999.;
  float subleadingEta = -999.;

  std::vector<TProfile3D*> shiftprofile;
  std::string fullCCDBShiftCorrPath;

  THn* effMap = nullptr;
  TH3F* q2Map = nullptr;
  float q2selHigh = 100.;
  float q2selLow = 0.;

  int nHighPt = 0;
  int minnHighPt = 2;

  std::vector<float> ft0RelGainConst;
  std::vector<float> fv0RelGainConst;

  bool q2sel(float q2, bool isHigh)
  {
    auto it = std::upper_bound(cfgMultq2SelBin->begin(), cfgMultq2SelBin->end(), cent);
    int idx = std::distance(cfgMultq2SelBin->begin(), it) - 1;

    if (idx < 0) {
      idx = 0;
    }

    if (isHigh) {
      if (idx >= static_cast<int>(cfgMultq2high->size())) {
        idx = cfgMultq2high->size() - 1;
      }
      float sel = cfgMultq2high->at(idx);
      return q2 > sel;
    }

    if (idx >= static_cast<int>(cfgMultq2low->size())) {
      idx = cfgMultq2low->size() - 1;
    }
    float sel = cfgMultq2low->at(idx);
    return q2 < sel;
  }

  template <typename T>
  int getdetId(const T& name)
  {
    if (name.value == "FT0C") {
      return 0;
    }
    if (name.value == "FT0A") {
      return 1;
    }
    if (name.value == "FT0M") {
      return 2;
    }
    if (name.value == "FV0A") {
      return 3;
    }
    if (name.value == "TPCPos") {
      return 4;
    }
    if (name.value == "TPCNeg") {
      return 5;
    }
    if (name.value == "TPCTot") {
      return 6;
    }
    return 0;
  }

  template <typename Col>
  bool eventSel(const Col& coll)
  {
    if (std::abs(coll.posZ()) > cfgVertexZ) {
      return false;
    }

    switch (cfgEvtSel) {
      case 0: // Sel8
        if (!coll.sel8()) {
          return false;
        }
        break;
      case 1: // PbPb standard
        if (!coll.sel8() || !coll.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV) || !coll.selection_bit(aod::evsel::kNoSameBunchPileup)) {
          return false;
        }
        break;
      case 2: // PbPb with pileup
        if (!coll.sel8() || !coll.selection_bit(o2::aod::evsel::kNoCollInTimeRangeStandard) ||
            !coll.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV) || !coll.selection_bit(aod::evsel::kNoSameBunchPileup)) {
          return false;
        }
        break;
      case 3: // Small systems (OO, NeNe, pp)
        if (!coll.sel8() || !coll.selection_bit(aod::evsel::kNoSameBunchPileup)) {
          return false;
        }
        break;

      default:
        return false;
    }
    // Check occupancy
    if (coll.trackOccupancyInTimeRange() > cfgMaxOccupancy || coll.trackOccupancyInTimeRange() < cfgMinOccupancy) {
      return false;
    }
    if (rctCut.requireRCTFlagChecker && !rctChecker(coll)) {
      return false;
    }
    return true;
  }

  template <typename Col>
  float calcFT0CRawQVecMag(const Col& coll, int nMode)
  {
    float ampFT0C = 0.f;

    if (!coll.has_foundFT0()) {
      return false;
    }

    auto ft0 = coll.foundFT0();
    TComplex qVecFT0C(0., 0.);

    for (std::size_t iChC = 0; iChC < ft0.channelC().size(); ++iChC) {
      int ft0CChId = ft0.channelC()[iChC] + 96;
      float ampl = ft0.amplitudeC()[iChC] / (cfgGainEq ? ft0RelGainConst[ft0CChId] : 1.);
      helperEP.SumQvectors(0, ft0CChId, ampl, nMode, qVecFT0C, ampFT0C, ft0geom, fv0geom);
    }

    return qVecFT0C.Rho();
  }

  template <typename Col>
  float calcFT0CLocalActivity(const Col& coll)
  {
    float amp = 0.0;
    float amp2 = 0.0;
    if (!coll.has_foundFT0()) {
      return false;
    }

    auto ft0 = coll.foundFT0();

    for (std::size_t iChC = 0; iChC < ft0.channelC().size(); ++iChC) {
      int ft0CChId = ft0.channelC()[iChC] + 96;
      float ampl = ft0.amplitudeC()[iChC] / (cfgGainEq ? ft0RelGainConst[ft0CChId] : 1.);
      amp += ampl;
      amp2 += ampl * ampl;
    }

    return amp2 / (amp * amp);
  }

  template <typename Trk>
  uint8_t trackSel(const Trk& track)
  {
    uint8_t tracksel = 0;
    if (!track.isGlobalTrack()) {
      tracksel += 1;
    }
    if (track.itsNCls() <= cfgTrackQualityCuts.cfgITSNCls && cfgTrackQualityCuts.cfgSystStudy) {
      tracksel += 2;
    }
    if (track.tpcNClsCrossedRows() <= cfgTrackQualityCuts.cfgTPCNclsCR && cfgTrackQualityCuts.cfgSystStudy) {
      tracksel += 4;
    }
    if (track.tpcChi2NCl() >= cfgTrackQualityCuts.cfgTPCChi2 && cfgTrackQualityCuts.cfgSystStudy) {
      tracksel += 8;
    }
    if (track.itsChi2NCl() >= cfgTrackQualityCuts.cfgITSChi2 && cfgTrackQualityCuts.cfgSystStudy) {
      tracksel += 16;
    }
    if (std::abs(track.dcaZ()) >= cfgTrackQualityCuts.cfgdcaZ && cfgTrackQualityCuts.cfgSystStudy) {
      tracksel += 32;
    }
    if (std::abs(track.dcaXY()) >= cfgTrackQualityCuts.cfgdcaXY0 + cfgTrackQualityCuts.cfgdcaXY1 / std::pow(track.pt(), 1.1) && cfgTrackQualityCuts.cfgSystStudy) {
      tracksel += 64;
    }

    return tracksel;
  }

  template <typename Col, typename Trk>
  void fillvn(const Col& coll, const Trk& tracks)
  {
    std::array<float, 3> eps{};
    std::array<float, 3> qx_shifted{};
    std::array<float, 3> qy_shifted{};

    for (int i = 0; i < cfgnMode; i++) {       // loop over different harmonic orders
      harmInd = cfgnTotalSystem * 4 * (i) + 3; // harmonic index to access corresponding Q-vector as all Q-vectors are in same vector
      eps[0] = helperEP.GetEventPlane(coll.qvecRe()[4 * detId + harmInd], coll.qvecIm()[4 * detId + harmInd], i + 2);
      eps[1] = helperEP.GetEventPlane(coll.qvecRe()[4 * refAId + harmInd], coll.qvecIm()[4 * refAId + harmInd], i + 2);
      eps[2] = helperEP.GetEventPlane(coll.qvecRe()[4 * refBId + harmInd], coll.qvecIm()[4 * refBId + harmInd], i + 2);

      auto deltapsiDet = 0.0;
      auto deltapsiRefA = 0.0;
      auto deltapsiRefB = 0.0;

      float weight = 1.0;

      qx_shifted[0] = coll.qvecRe()[4 * detId + harmInd];
      qy_shifted[0] = coll.qvecIm()[4 * detId + harmInd];
      qx_shifted[1] = coll.qvecRe()[4 * refAId + harmInd];
      qy_shifted[1] = coll.qvecIm()[4 * refAId + harmInd];
      qx_shifted[2] = coll.qvecRe()[4 * refBId + harmInd];
      qy_shifted[2] = coll.qvecIm()[4 * refBId + harmInd];

      if (cfgManShiftCorr) {
        constexpr int kShiftBins = 10;
        for (int ishift = 1; ishift <= kShiftBins; ishift++) {
          auto coeffshiftxDet = shiftprofile.at(i)->GetBinContent(shiftprofile.at(i)->FindBin(cent, 2.0 * detId + 0.5, ishift - 0.5));
          auto coeffshiftyDet = shiftprofile.at(i)->GetBinContent(shiftprofile.at(i)->FindBin(cent, 2.0 * detId + 1.5, ishift - 0.5));
          auto coeffshiftxRefA = shiftprofile.at(i)->GetBinContent(shiftprofile.at(i)->FindBin(cent, 2.0 * refAId + 0.5, ishift - 0.5));
          auto coeffshiftyRefA = shiftprofile.at(i)->GetBinContent(shiftprofile.at(i)->FindBin(cent, 2.0 * refAId + 1.5, ishift - 0.5));
          auto coeffshiftxRefB = shiftprofile.at(i)->GetBinContent(shiftprofile.at(i)->FindBin(cent, 2.0 * refBId + 0.5, ishift - 0.5));
          auto coeffshiftyRefB = shiftprofile.at(i)->GetBinContent(shiftprofile.at(i)->FindBin(cent, 2.0 * refBId + 1.5, ishift - 0.5));

          deltapsiDet += ((2. / (1.0 * ishift)) * (-coeffshiftxDet * std::cos(ishift * static_cast<float>(i + 2) * eps[0]) + coeffshiftyDet * std::sin(ishift * static_cast<float>(i + 2) * eps[0]))) / static_cast<float>(i + 2);
          deltapsiRefA += ((2. / (1.0 * ishift)) * (-coeffshiftxRefA * std::cos(ishift * static_cast<float>(i + 2) * eps[1]) + coeffshiftyRefA * std::sin(ishift * static_cast<float>(i + 2) * eps[1]))) / static_cast<float>(i + 2);
          deltapsiRefB += ((2. / (1.0 * ishift)) * (-coeffshiftxRefB * std::cos(ishift * static_cast<float>(i + 2) * eps[2]) + coeffshiftyRefB * std::sin(ishift * static_cast<float>(i + 2) * eps[2]))) / static_cast<float>(i + 2);
        }

        eps[0] += deltapsiDet;
        eps[1] += deltapsiRefA;
        eps[2] += deltapsiRefB;

        qx_shifted[0] = coll.qvecRe()[4 * detId + harmInd] * std::cos(deltapsiDet) - coll.qvecIm()[4 * detId + harmInd] * std::sin(deltapsiDet);
        qy_shifted[0] = coll.qvecRe()[4 * detId + harmInd] * std::sin(deltapsiDet) + coll.qvecIm()[4 * detId + harmInd] * std::cos(deltapsiDet);
        qx_shifted[1] = coll.qvecRe()[4 * refAId + harmInd] * std::cos(deltapsiRefA) - coll.qvecIm()[4 * refAId + harmInd] * std::sin(deltapsiRefA);
        qy_shifted[1] = coll.qvecRe()[4 * refAId + harmInd] * std::sin(deltapsiRefA) + coll.qvecIm()[4 * refAId + harmInd] * std::cos(deltapsiRefA);
        qx_shifted[2] = coll.qvecRe()[4 * refBId + harmInd] * std::cos(deltapsiRefB) - coll.qvecIm()[4 * refBId + harmInd] * std::sin(deltapsiRefB);
        qy_shifted[2] = coll.qvecRe()[4 * refBId + harmInd] * std::sin(deltapsiRefB) + coll.qvecIm()[4 * refBId + harmInd] * std::cos(deltapsiRefB);
      }
      float resNumA = helperEP.GetResolution(eps[0], eps[1], i + 2);
      float resNumB = helperEP.GetResolution(eps[0], eps[2], i + 2);
      float resDenom = helperEP.GetResolution(eps[1], eps[2], i + 2);

      q2Mag = std::sqrt(std::pow(qx_shifted[0], 2) + std::pow(qy_shifted[0], 2));

      if (cfgq2analysis == kHistsel) {
        q2selHigh = q2Map->GetBinContent(q2Map->GetXaxis()->FindBin(i + 2), q2Map->GetYaxis()->FindBin(cent), q2Map->GetZaxis()->FindBin(cfgQ2SelFrac));
        q2selLow = q2Map->GetBinContent(q2Map->GetXaxis()->FindBin(i + 2), q2Map->GetYaxis()->FindBin(cent), q2Map->GetZaxis()->FindBin(1. - cfgQ2SelFrac));
      }

      if (i == 0) {
        leadingPt = 0.0;
        leadingPhi = 0.0;
        leadingEta = 0.0;

        subleadingPt = 0.0;
        subleadingPhi = 0.0;
        subleadingEta = 0.0;

        nHighPt = 0;
      }

      if (cfgSelEvtTwoHP && i == 0) {
        for (const auto& track : tracks) {
          if (cfgTrackQualityCuts.cfgTrkSelFlag && trackSel(track) != 0) {
            continue;
          }

          if (leadingPt < track.pt()) {
            subleadingPt = leadingPt;
            subleadingPhi = leadingPhi;
            subleadingEta = leadingEta;

            leadingPt = track.pt();
            leadingPhi = track.phi();
            leadingEta = track.eta();
          } else if (track.pt() > subleadingPt) {
            subleadingPt = track.pt();
            subleadingPhi = track.phi();
            subleadingEta = track.eta();
          }

          if (track.pt() > cfgHighPtSel) {
            nHighPt++;
          }
        }
      }

      if (cfgSelEvtTwoHP && nHighPt < minnHighPt) {
        continue;
      }

      if (cfgSelEvtTwoHP && std::abs(RecoDecay::constrainAngle(leadingPhi - subleadingPhi, 0) - constants::math::PI) > cfgTwoLPAngle) {
        continue;
      }

      if (cfgSelEvtTwoHP && std::abs(leadingEta + subleadingEta) > cfgEtaBalancing) {
        continue;
      }

      epFlowHistograms.fill(HIST("EpDet"), i + 2, cent, eps[0]);
      epFlowHistograms.fill(HIST("EpRefA"), i + 2, cent, eps[1]);
      epFlowHistograms.fill(HIST("EpRefB"), i + 2, cent, eps[2]);

      epFlowHistograms.fill(HIST("EpResDetRefA"), i + 2, cent, resNumA);
      epFlowHistograms.fill(HIST("EpResDetRefB"), i + 2, cent, resNumB);
      epFlowHistograms.fill(HIST("EpResRefARefB"), i + 2, cent, resDenom);

      epFlowHistograms.fill(HIST("hQ2"), i + 2, cent, q2Mag);

      epFlowHistograms.fill(HIST("EpResQvecDetRefAxx"), i + 2, cent, qx_shifted[0] * qx_shifted[1] + qy_shifted[0] * qy_shifted[1]);
      epFlowHistograms.fill(HIST("EpResQvecDetRefAxy"), i + 2, cent, qx_shifted[1] * qy_shifted[0] - qx_shifted[0] * qy_shifted[1]);
      epFlowHistograms.fill(HIST("EpResQvecDetRefBxx"), i + 2, cent, qx_shifted[0] * qx_shifted[2] + qy_shifted[0] * qy_shifted[2]);
      epFlowHistograms.fill(HIST("EpResQvecDetRefBxy"), i + 2, cent, qx_shifted[2] * qy_shifted[0] - qx_shifted[0] * qy_shifted[2]);
      epFlowHistograms.fill(HIST("EpResQvecRefARefBxx"), i + 2, cent, qx_shifted[1] * qx_shifted[2] + qy_shifted[1] * qy_shifted[2]);
      epFlowHistograms.fill(HIST("EpResQvecRefARefBxy"), i + 2, cent, qx_shifted[2] * qy_shifted[1] - qx_shifted[1] * qy_shifted[2]);

      if (cfgJetSubEvtSel) {
        epFlowHistograms.fill(HIST("EpResQvecEvslDetRefAxx"), i + 2, cent, qx_shifted[0] * qx_shifted[1] + qy_shifted[0] * qy_shifted[1]);
        epFlowHistograms.fill(HIST("EpResQvecEvslDetRefBxx"), i + 2, cent, qx_shifted[0] * qx_shifted[2] + qy_shifted[0] * qy_shifted[2]);
        epFlowHistograms.fill(HIST("EpResQvecEvslRefARefBxx"), i + 2, cent, qx_shifted[1] * qx_shifted[2] + qy_shifted[1] * qy_shifted[2]);
      }

      if (cfgq2analysis == kHsel) {
        if (q2sel(q2Mag, true)) {
          epFlowHistograms.fill(HIST("EpResQvecDetRefAxx_q2high"), i + 2, cent, qx_shifted[0] * qx_shifted[1] + qy_shifted[0] * qy_shifted[1]);
          epFlowHistograms.fill(HIST("EpResQvecDetRefBxx_q2high"), i + 2, cent, qx_shifted[0] * qx_shifted[2] + qy_shifted[0] * qy_shifted[2]);
          epFlowHistograms.fill(HIST("EpResQvecRefARefBxx_q2high"), i + 2, cent, qx_shifted[1] * qx_shifted[2] + qy_shifted[1] * qy_shifted[2]);
        } else if (q2sel(q2Mag, false)) {
          epFlowHistograms.fill(HIST("EpResQvecDetRefAxx_q2low"), i + 2, cent, qx_shifted[0] * qx_shifted[1] + qy_shifted[0] * qy_shifted[1]);
          epFlowHistograms.fill(HIST("EpResQvecDetRefBxx_q2low"), i + 2, cent, qx_shifted[0] * qx_shifted[2] + qy_shifted[0] * qy_shifted[2]);
          epFlowHistograms.fill(HIST("EpResQvecRefARefBxx_q2low"), i + 2, cent, qx_shifted[1] * qx_shifted[2] + qy_shifted[1] * qy_shifted[2]);
        }
      } else if (cfgq2analysis == kHistsel) {
        if (q2Mag > q2selHigh) {
          epFlowHistograms.fill(HIST("EpResQvecDetRefAxx_q2high"), i + 2, cent, qx_shifted[0] * qx_shifted[1] + qy_shifted[0] * qy_shifted[1]);
          epFlowHistograms.fill(HIST("EpResQvecDetRefBxx_q2high"), i + 2, cent, qx_shifted[0] * qx_shifted[2] + qy_shifted[0] * qy_shifted[2]);
          epFlowHistograms.fill(HIST("EpResQvecRefARefBxx_q2high"), i + 2, cent, qx_shifted[1] * qx_shifted[2] + qy_shifted[1] * qy_shifted[2]);
        } else if (q2Mag < q2selLow) {
          epFlowHistograms.fill(HIST("EpResQvecDetRefAxx_q2low"), i + 2, cent, qx_shifted[0] * qx_shifted[1] + qy_shifted[0] * qy_shifted[1]);
          epFlowHistograms.fill(HIST("EpResQvecDetRefBxx_q2low"), i + 2, cent, qx_shifted[0] * qx_shifted[2] + qy_shifted[0] * qy_shifted[2]);
          epFlowHistograms.fill(HIST("EpResQvecRefARefBxx_q2low"), i + 2, cent, qx_shifted[1] * qx_shifted[2] + qy_shifted[1] * qy_shifted[2]);
        }
      }

      if (cfgEventQAonly) {
        continue;
      }

      leadingPt = 0.0;
      leadingPhi = 0.0;
      leadingEta = 0.0;
      for (const auto& track : tracks) {
        if (cfgTrackQualityCuts.cfgTrkSelFlag && trackSel(track) != 0) {
          continue;
        }

        if (cfgEffCor) {
          weight = getEfficiencyCorrection(effMap, track.eta(), track.pt(), cent, coll.posZ());
        }

        float vn = std::cos((i + 2) * (track.phi() - eps[0]));
        float vnSin = std::sin((i + 2) * (track.phi() - eps[0]));

        epFlowHistograms.fill(HIST("vncos"), i + 2, cent, track.pt(), vn, weight);
        epFlowHistograms.fill(HIST("vnsin"), i + 2, cent, track.pt(), vnSin, weight);

        epFlowHistograms.fill(HIST("SPvnxx"), i + 2, cent, track.pt(), track.eta(), (std::cos(track.phi() * static_cast<float>(i + 2)) * qx_shifted[0] + std::sin(track.phi() * static_cast<float>(i + 2)) * qy_shifted[0]), weight);
        epFlowHistograms.fill(HIST("SPvnxy"), i + 2, cent, track.pt(), track.eta(), (std::sin(track.phi() * static_cast<float>(i + 2)) * qx_shifted[0] - std::cos(track.phi() * static_cast<float>(i + 2)) * qy_shifted[0]), weight);

        if (cfgq2analysis == kHsel) {
          if (q2sel(q2Mag, true)) {
            epFlowHistograms.fill(HIST("SPvnxx_q2high"), i + 2, cent, track.pt(), track.eta(), (std::cos(track.phi() * static_cast<float>(i + 2)) * qx_shifted[0] + std::sin(track.phi() * static_cast<float>(i + 2)) * qy_shifted[0]), weight);
          } else if (q2sel(q2Mag, false)) {
            epFlowHistograms.fill(HIST("SPvnxx_q2low"), i + 2, cent, track.pt(), track.eta(), (std::cos(track.phi() * static_cast<float>(i + 2)) * qx_shifted[0] + std::sin(track.phi() * static_cast<float>(i + 2)) * qy_shifted[0]), weight);
          }
        } else if (cfgq2analysis == kHistsel) {
          if (q2Mag > q2selHigh) {
            epFlowHistograms.fill(HIST("SPvnxx_q2high"), i + 2, cent, track.pt(), track.eta(), (std::cos(track.phi() * static_cast<float>(i + 2)) * qx_shifted[0] + std::sin(track.phi() * static_cast<float>(i + 2)) * qy_shifted[0]), weight);
          } else if (q2Mag < q2selLow) {
            epFlowHistograms.fill(HIST("SPvnxx_q2low"), i + 2, cent, track.pt(), track.eta(), (std::cos(track.phi() * static_cast<float>(i + 2)) * qx_shifted[0] + std::sin(track.phi() * static_cast<float>(i + 2)) * qy_shifted[0]), weight);
          }
        }
      }
      if (i == 0) { // second harmonic only
        epFlowHistograms.fill(HIST("hQoverM"), cent, leadingPt, qOvecM);
        epFlowHistograms.fill(HIST("hActivity"), cent, leadingPt, activity);

        epFlowHistograms.fill(HIST("hQoverM2M"), cent, coll.qvecAmp()[detId], qOvecM);
        epFlowHistograms.fill(HIST("hQoverM2Q2"), cent, q2Mag, qOvecM);

        epFlowHistograms.fill(HIST("hQoverMdphi"), cent, RecoDecay::constrainAngle(leadingPhi - eps[0], -constants::math::PI), qOvecM);
        epFlowHistograms.fill(HIST("hActivitydphi"), cent, RecoDecay::constrainAngle(leadingPhi - eps[0], -constants::math::PI), leadingPt, activity);
      }
    }
  }

  template <typename Col, typename Trk, typename Jet>
  void fillvnWithJet(const Col& coll, const Trk& tracks, const Jet& jets)
  {
    leadingPt = -1.f;
    leadingPhi = 0.f;
    leadingEta = 0.f;

    subleadingPt = -1.f;
    subleadingPhi = 0.f;
    subleadingEta = 0.f;

    for (const auto& jet : jets) {
      if (jet.r() != std::round(cfgJetCuts.cfgJetR.value * 100.f)) {
        continue;
      }
      if (jet.pt() < cfgJetCuts.cfgJetPtMin) {
        continue;
      }
      if (std::abs(jet.eta()) > cfgJetCuts.cfgJetEtaMax) {
        continue;
      }
      if (jet.pt() > leadingPt) {
        subleadingPt = leadingPt;
        subleadingPhi = leadingPhi;
        subleadingEta = leadingEta;

        leadingPt = jet.pt();
        leadingPhi = jet.phi();
        leadingEta = jet.eta();
      } else if (jet.pt() > subleadingPt) {
        subleadingPt = jet.pt();
        subleadingPhi = jet.phi();
        subleadingEta = jet.eta();
      }
    }

    if (leadingPt < cfgJetCuts.cfgJetPtMin || subleadingPt < cfgJetCuts.cfgJetPtMin) {
      return;
    }

    if (std::abs(RecoDecay::constrainAngle(leadingPhi - subleadingPhi, 0) - constants::math::PI) > cfgTwoLPAngle) {
      return;
    }

    if (std::abs(leadingEta + subleadingEta) > cfgEtaBalancing) {
      return;
    }

    std::array<float, 3> eps{};
    std::array<float, 3> qx_shifted{};
    std::array<float, 3> qy_shifted{};

    for (int i = 0; i < cfgnMode; i++) {       // loop over different harmonic orders
      harmInd = cfgnTotalSystem * 4 * (i) + 3; // harmonic index to access corresponding Q-vector as all Q-vectors are in same vector
      eps[0] = helperEP.GetEventPlane(coll.qvecRe()[4 * detId + harmInd], coll.qvecIm()[4 * detId + harmInd], i + 2);
      eps[1] = helperEP.GetEventPlane(coll.qvecRe()[4 * refAId + harmInd], coll.qvecIm()[4 * refAId + harmInd], i + 2);
      eps[2] = helperEP.GetEventPlane(coll.qvecRe()[4 * refBId + harmInd], coll.qvecIm()[4 * refBId + harmInd], i + 2);

      float weight = 1.0;

      qx_shifted[0] = coll.qvecRe()[4 * detId + harmInd];
      qy_shifted[0] = coll.qvecIm()[4 * detId + harmInd];
      qx_shifted[1] = coll.qvecRe()[4 * refAId + harmInd];
      qy_shifted[1] = coll.qvecIm()[4 * refAId + harmInd];
      qx_shifted[2] = coll.qvecRe()[4 * refBId + harmInd];
      qy_shifted[2] = coll.qvecIm()[4 * refBId + harmInd];

      float resNumA = helperEP.GetResolution(eps[0], eps[1], i + 2);
      float resNumB = helperEP.GetResolution(eps[0], eps[2], i + 2);
      float resDenom = helperEP.GetResolution(eps[1], eps[2], i + 2);

      epFlowHistograms.fill(HIST("EpDet"), i + 2, cent, eps[0]);
      epFlowHistograms.fill(HIST("EpRefA"), i + 2, cent, eps[1]);
      epFlowHistograms.fill(HIST("EpRefB"), i + 2, cent, eps[2]);

      epFlowHistograms.fill(HIST("EpResDetRefA"), i + 2, cent, resNumA);
      epFlowHistograms.fill(HIST("EpResDetRefB"), i + 2, cent, resNumB);
      epFlowHistograms.fill(HIST("EpResRefARefB"), i + 2, cent, resDenom);

      epFlowHistograms.fill(HIST("EpResQvecDetRefAxx"), i + 2, cent, qx_shifted[0] * qx_shifted[1] + qy_shifted[0] * qy_shifted[1]);
      epFlowHistograms.fill(HIST("EpResQvecDetRefAxy"), i + 2, cent, qx_shifted[1] * qy_shifted[0] - qx_shifted[0] * qy_shifted[1]);
      epFlowHistograms.fill(HIST("EpResQvecDetRefBxx"), i + 2, cent, qx_shifted[0] * qx_shifted[2] + qy_shifted[0] * qy_shifted[2]);
      epFlowHistograms.fill(HIST("EpResQvecDetRefBxy"), i + 2, cent, qx_shifted[2] * qy_shifted[0] - qx_shifted[0] * qy_shifted[2]);
      epFlowHistograms.fill(HIST("EpResQvecRefARefBxx"), i + 2, cent, qx_shifted[1] * qx_shifted[2] + qy_shifted[1] * qy_shifted[2]);
      epFlowHistograms.fill(HIST("EpResQvecRefARefBxy"), i + 2, cent, qx_shifted[2] * qy_shifted[1] - qx_shifted[1] * qy_shifted[2]);

      for (const auto& track : tracks) {
        if (cfgTrackQualityCuts.cfgTrkSelFlag && trackSel(track) != 0) {
          continue;
        }

        if (cfgEffCor) {
          weight = getEfficiencyCorrection(effMap, track.eta(), track.pt(), cent, coll.posZ());
        }

        float vn = std::cos((i + 2) * (track.phi() - eps[0]));
        float vnSin = std::sin((i + 2) * (track.phi() - eps[0]));

        epFlowHistograms.fill(HIST("vncos"), i + 2, cent, track.pt(), vn, weight);
        epFlowHistograms.fill(HIST("vnsin"), i + 2, cent, track.pt(), vnSin, weight);

        epFlowHistograms.fill(HIST("SPvnxx"), i + 2, cent, track.pt(), track.eta(), (std::cos(track.phi() * static_cast<float>(i + 2)) * qx_shifted[0] + std::sin(track.phi() * static_cast<float>(i + 2)) * qy_shifted[0]), weight);
        epFlowHistograms.fill(HIST("SPvnxy"), i + 2, cent, track.pt(), track.eta(), (std::sin(track.phi() * static_cast<float>(i + 2)) * qx_shifted[0] - std::cos(track.phi() * static_cast<float>(i + 2)) * qy_shifted[0]), weight);
      }
    }
  }

  double getEfficiencyCorrection(THn* eff, float eta, float pt, float multiplicity, float posZ)
  {
    std::array<int, 4> effVars{};
    effVars[0] = eff->GetAxis(0)->FindBin(eta);
    effVars[1] = eff->GetAxis(1)->FindBin(pt);
    effVars[2] = eff->GetAxis(2)->FindBin(multiplicity);
    effVars[3] = eff->GetAxis(3)->FindBin(posZ);

    return eff->GetBinContent(effVars.data());
  }

  template <typename Col>
  bool prepareEvent(const Col& coll)
  {
    if (cfgAddEvtSel && !eventSel(coll)) {
      return false;
    }

    if (cfgEffCor || cfgGainEq) {
      auto bc = coll.template bc_as<aod::BCsWithTimestamps>();
      currentRunNumber = bc.runNumber();
      auto timestamp = bc.timestamp();

      if (currentRunNumber != lastRunNumber) {
        if (cfgEffCor) {
          effMap = ccdb->getForTimeStamp<THnT<float>>(cfgEffCorDir, timestamp);
        }

        if (cfgGainEq) {
          const auto objft0Gain = ccdb->getForTimeStamp<std::vector<float>>(cfgGainEqPath.value + "/FT0", timestamp);
          const auto objfv0Gain = ccdb->getForTimeStamp<std::vector<float>>(cfgGainEqPath.value + "/FV0", timestamp);

          if (objft0Gain) {
            ft0RelGainConst = *objft0Gain;
          } else {
            ft0RelGainConst.assign(208, 1.f);
          }

          if (objfv0Gain) {
            fv0RelGainConst = *objfv0Gain;
          } else {
            fv0RelGainConst.assign(48, 1.f);
          }
        }

        lastRunNumber = currentRunNumber;
      }
    }
    return true;
  }

  void init(InitContext const&)
  {
    ccdb->setURL(cfgCcdbParam.cfgUrl);
    ccdbApi.init("http://alice-ccdb.cern.ch");
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setCreatedNotAfter(std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count());

    rctChecker.init(rctCut.cfgEvtRCTFlagCheckerLabel, rctCut.cfgEvtRCTFlagCheckerZDCCheck, rctCut.cfgEvtRCTFlagCheckerLimitAcceptAsBad);

    fv0geom = o2::fv0::Geometry::instance(o2::fv0::Geometry::eUninitialized);
    ft0geom.calculateChannelCenter();

    detId = getdetId(cfgDetName);
    refAId = getdetId(cfgRefAName);
    refBId = getdetId(cfgRefBName);

    AxisSpec axisMod{cfgnMode, 2., cfgnMode + 2.};
    AxisSpec axisEvtPl{360, -constants::math::PI * 1.1, constants::math::PI * 1.1};
    AxisSpec axisVertex{150, -12.5, 12.5};

    AxisSpec axisCent{cfgAxisCent, "cent"};
    AxisSpec axisPt{cfgAxisPt, "pT"};
    AxisSpec axisEta{cfgAxisEta, "eta"};
    AxisSpec axisCos{cfgAxisCos, "cos"};
    AxisSpec axisQvec{cfgAxisQvec, "Qvec"};
    AxisSpec axisQ2{cfgAxisQ2, "Q2"};
    AxisSpec axisAmp{cfgAxisAmp, "M"};
    AxisSpec axisAmpR{cfgAxisAmpR, "QoverM"};
    AxisSpec axisActR{cfgAxisActR, "Activity"};

    AxisSpec axisCentMC{cfgAxisCentMC, "cent"};
    AxisSpec axisVtxZMC{cfgAxisVtxZMC, "vtxz"};
    AxisSpec axisEtaMC{cfgAxisEtaMC, "eta"};
    AxisSpec axisPhiMC{cfgAxisPhiMC, "phi"};
    AxisSpec axisPtMC{cfgAxisPtMC, "pt"};

    epFlowHistograms.add("EpDet", "", {HistType::kTH3F, {axisMod, axisCent, axisEvtPl}});
    epFlowHistograms.add("EpRefA", "", {HistType::kTH3F, {axisMod, axisCent, axisEvtPl}});
    epFlowHistograms.add("EpRefB", "", {HistType::kTH3F, {axisMod, axisCent, axisEvtPl}});

    epFlowHistograms.add("EpResDetRefA", "", {HistType::kTH3F, {axisMod, axisCent, axisEvtPl}});
    epFlowHistograms.add("EpResDetRefB", "", {HistType::kTH3F, {axisMod, axisCent, axisEvtPl}});
    epFlowHistograms.add("EpResRefARefB", "", {HistType::kTH3F, {axisMod, axisCent, axisEvtPl}});

    epFlowHistograms.add("hQ2", "", {HistType::kTH3F, {axisMod, axisCent, axisQ2}});

    epFlowHistograms.add("hQoverMCnt", "", {HistType::kTH2F, {axisCent, axisAmpR}});
    epFlowHistograms.add("hActivityCnt", "", {HistType::kTH2F, {axisCent, axisActR}});

    epFlowHistograms.add("hQoverM", "", {HistType::kTH3F, {axisCent, axisPt, axisAmpR}});
    epFlowHistograms.add("hQoverMdphi", "", {HistType::kTH3F, {axisCent, axisEvtPl, axisAmpR}});
    epFlowHistograms.add("hQoverM2M", "", {HistType::kTH3F, {axisCent, axisAmp, axisAmpR}});
    epFlowHistograms.add("hQoverM2Q2", "", {HistType::kTH3F, {axisCent, axisQ2, axisAmpR}});

    epFlowHistograms.add("hActivity", "", {HistType::kTH3F, {axisCent, axisPt, axisActR}});
    epFlowHistograms.add("hActivitydphi", "", {HistType::kTHnSparseF, {axisCent, axisEvtPl, axisPt, axisActR}});

    epFlowHistograms.add("vncos", "", {HistType::kTHnSparseF, {axisMod, axisCent, axisPt, axisCos}});
    epFlowHistograms.add("vnsin", "", {HistType::kTHnSparseF, {axisMod, axisCent, axisPt, axisCos}});

    epFlowHistograms.add("EpResQvecDetRefAxx", "", {HistType::kTH3F, {axisMod, axisCent, axisQvec}});
    epFlowHistograms.add("EpResQvecDetRefAxy", "", {HistType::kTH3F, {axisMod, axisCent, axisQvec}});
    epFlowHistograms.add("EpResQvecDetRefBxx", "", {HistType::kTH3F, {axisMod, axisCent, axisQvec}});
    epFlowHistograms.add("EpResQvecDetRefBxy", "", {HistType::kTH3F, {axisMod, axisCent, axisQvec}});
    epFlowHistograms.add("EpResQvecRefARefBxx", "", {HistType::kTH3F, {axisMod, axisCent, axisQvec}});
    epFlowHistograms.add("EpResQvecRefARefBxy", "", {HistType::kTH3F, {axisMod, axisCent, axisQvec}});

    epFlowHistograms.add("EpResQvecEvslDetRefAxx", "", {HistType::kTH3F, {axisMod, axisCent, axisQvec}});
    epFlowHistograms.add("EpResQvecEvslDetRefBxx", "", {HistType::kTH3F, {axisMod, axisCent, axisQvec}});
    epFlowHistograms.add("EpResQvecEvslRefARefBxx", "", {HistType::kTH3F, {axisMod, axisCent, axisQvec}});

    if (cfgq2analysis != 0) {
      epFlowHistograms.add("EpResQvecDetRefAxx_q2high", "", {HistType::kTH3F, {axisMod, axisCent, axisQvec}});
      epFlowHistograms.add("EpResQvecDetRefBxx_q2high", "", {HistType::kTH3F, {axisMod, axisCent, axisQvec}});
      epFlowHistograms.add("EpResQvecRefARefBxx_q2high", "", {HistType::kTH3F, {axisMod, axisCent, axisQvec}});
      epFlowHistograms.add("EpResQvecDetRefAxx_q2low", "", {HistType::kTH3F, {axisMod, axisCent, axisQvec}});
      epFlowHistograms.add("EpResQvecDetRefBxx_q2low", "", {HistType::kTH3F, {axisMod, axisCent, axisQvec}});
      epFlowHistograms.add("EpResQvecRefARefBxx_q2low", "", {HistType::kTH3F, {axisMod, axisCent, axisQvec}});
    }

    epFlowHistograms.add("SPvnxx", "", {HistType::kTHnSparseF, {axisMod, axisCent, axisPt, axisEta, axisQvec}});
    epFlowHistograms.add("SPvnxy", "", {HistType::kTHnSparseF, {axisMod, axisCent, axisPt, axisEta, axisQvec}});
    if (cfgq2analysis != 0) {
      epFlowHistograms.add("SPvnxx_q2high", "", {HistType::kTHnSparseF, {axisMod, axisCent, axisPt, axisEta, axisQvec}});
      epFlowHistograms.add("SPvnxx_q2low", "", {HistType::kTHnSparseF, {axisMod, axisCent, axisPt, axisEta, axisQvec}});
    }

    epFlowHistograms.add("hCentrality", "", {HistType::kTH1F, {axisCent}});
    epFlowHistograms.add("hVertex", "", {HistType::kTH1F, {axisVertex}});

    epFlowHistograms.add("MC/hPartGen", "", {kTHnSparseF, {cfgAxisCentMC, cfgAxisVtxZMC, cfgAxisEtaMC, cfgAxisPhiMC, cfgAxisPtMC}});
    epFlowHistograms.add("MC/hPartRecPr", "", {kTHnSparseF, {cfgAxisCentMC, cfgAxisVtxZMC, cfgAxisEtaMC, cfgAxisPhiMC, cfgAxisPtMC}});
    epFlowHistograms.add("MC/hPartRec", "", {kTHnSparseF, {cfgAxisCentMC, cfgAxisVtxZMC, cfgAxisEtaMC, cfgAxisPhiMC, cfgAxisPtMC}});
  }

  void processWithJet(MyCollisions::iterator const& coll, soa::Filtered<MyTracks> const& tracks, aod::BCsWithTimestamps const&, aod::FT0s const&, MyJetCollisions const& jetCollisions, MyJets const& jets)
  {
    if (jetCollisions.size() == 0) {
      return;
    }

    const auto& jetColl = *jetCollisions.begin();
    auto jetsInCollision = jets.sliceBy(jetsPerCollision, jetColl.globalIndex());
    if (jetsInCollision.size() < 2) {
      return;
    }

    if (!prepareEvent(coll)) {
      return;
    }

    cent = coll.cent();
    epFlowHistograms.fill(HIST("hCentrality"), cent);
    epFlowHistograms.fill(HIST("hVertex"), coll.posZ());

    if (coll.qvecAmp()[detId] < minQvecAmp || coll.qvecAmp()[refAId] < minQvecAmp || coll.qvecAmp()[refBId] < minQvecAmp) {
      return;
    }

    qOvecM = calcFT0CRawQVecMag(coll, 2) / coll.qvecAmp()[detId]; // second order
    activity = calcFT0CLocalActivity(coll);

    epFlowHistograms.fill(HIST("hQoverMCnt"), cent, qOvecM);
    epFlowHistograms.fill(HIST("hActivityCnt"), cent, activity);

    if ((cfgJetSubEvtSel & 1) != 0) {
      if (cfgJetSubEvlSelVar->at(0) < qOvecM) {
        return;
      }
    }
    if ((cfgJetSubEvtSel & 2) != 0) {
      if (cfgJetSubEvlSelVar->at(1) < activity) {
        return;
      }
    }
    fillvnWithJet(coll, tracks, jetsInCollision);
  }
  PROCESS_SWITCH(JEPFlowAnalysis, processWithJet, "default process", false);

  void processDefault(MyCollisions::iterator const& coll, soa::Filtered<MyTracks> const& tracks, aod::BCsWithTimestamps const&, aod::FT0s const&)
  {
    if (!prepareEvent(coll)) {
      return;
    }

    if (cfgq2analysis == kHistsel) {
      auto bc = coll.bc_as<aod::BCsWithTimestamps>();
      currentRunNumber = bc.runNumber();
      if (currentRunNumber != lastRunNumber) {
        std::string fullPath;
        fullPath = cfgQselHistPath;
        q2Map = ccdb->getForTimeStamp<TH3F>(cfgQselHistPath, bc.timestamp());
      }
    }

    cent = coll.cent();
    epFlowHistograms.fill(HIST("hCentrality"), cent);
    epFlowHistograms.fill(HIST("hVertex"), coll.posZ());

    if (cfgManShiftCorr) {
      auto bc = coll.bc_as<aod::BCsWithTimestamps>();
      currentRunNumber = bc.runNumber();
      if (currentRunNumber != lastRunNumber) {
        shiftprofile.clear();
        for (int i = 0; i < cfgnMode; i++) {
          fullCCDBShiftCorrPath = cfgShiftPath;
          fullCCDBShiftCorrPath += "/v";
          fullCCDBShiftCorrPath += std::to_string(i + 2);
          auto objshift = ccdb->getForTimeStamp<TProfile3D>(fullCCDBShiftCorrPath, bc.timestamp());
          shiftprofile.push_back(objshift);
        }
        lastRunNumber = currentRunNumber;
      }
    }

    if (coll.qvecAmp()[detId] < minQvecAmp || coll.qvecAmp()[refAId] < minQvecAmp || coll.qvecAmp()[refBId] < minQvecAmp) {
      return;
    }

    qOvecM = calcFT0CRawQVecMag(coll, 2) / coll.qvecAmp()[detId]; // second order
    activity = calcFT0CLocalActivity(coll);

    epFlowHistograms.fill(HIST("hQoverMCnt"), cent, qOvecM);
    epFlowHistograms.fill(HIST("hActivityCnt"), cent, activity);

    if ((cfgJetSubEvtSel & 1) != 0) {
      if (cfgJetSubEvlSelVar->at(0) < qOvecM) {
        return;
      }
    }
    if ((cfgJetSubEvtSel & 2) != 0) {
      if (cfgJetSubEvlSelVar->at(1) < activity) {
        return;
      }
    }
    fillvn(coll, tracks);
  }
  PROCESS_SWITCH(JEPFlowAnalysis, processDefault, "default process", true);

  void processMCRec(MyCollisionsMC::iterator const& coll, MyTracksMC const& tracks, aod::McParticles const& /*mcParticles*/, aod::McCollisions const& /*mcCollisions*/)
  {
    if (!coll.has_mcCollision()) {
      return;
    }

    if (cfgAddEvtSel) {
      if (!eventSel(coll)) {
        return;
      }
    }

    cent = coll.centFT0C();

    if (cfgEffCor) {
      auto bc = coll.bc_as<aod::BCsWithTimestamps>();
      currentRunNumber = bc.runNumber();
      if (currentRunNumber != lastRunNumber) {
        effMap = ccdb->getForTimeStamp<THnT<float>>(cfgEffCorDir, bc.timestamp());
        lastRunNumber = currentRunNumber;
      }
    }

    for (const auto& trk : tracks) {
      if (!trk.has_mcParticle()) {
        continue;
      }

      if (trackSel(trk) != 0) {
        continue;
      }

      epFlowHistograms.fill(HIST("MC/hPartRec"), cent, coll.posZ(), trk.eta(), trk.phi(), trk.pt());
      auto mctrk = trk.mcParticle();
      if (mctrk.isPhysicalPrimary()) {
        epFlowHistograms.fill(HIST("MC/hPartRecPr"), cent, coll.posZ(), trk.eta(), trk.phi(), trk.pt());
      }
    }
  }
  PROCESS_SWITCH(JEPFlowAnalysis, processMCRec, "process for MC", false);

  void processMCGen(MyCollisionsMC::iterator const& coll, aod::McParticles const& mcParticles, aod::McCollisions const&)
  {
    if (!coll.has_mcCollision()) {
      return;
    }
    const auto mcColl = coll.mcCollision();

    if (cfgAddEvtSel) {
      if (std::abs(mcColl.posZ()) > cfgVertexZ) {
        return;
      }
    }

    cent = coll.centFT0C();

    for (const auto& mcParticle : mcParticles) {
      if (std::abs(mcParticle.eta()) > cfgTrackCuts.cfgEtaMax) {
        continue;
      }

      auto p = pdg->GetParticle(mcParticle.pdgCode());
      if (p != nullptr) {
        if (std::abs(p->Charge()) < minChg) {
          continue;
        }
      }

      if (!mcParticle.isPhysicalPrimary()) {
        continue;
      }

      epFlowHistograms.fill(HIST("MC/hPartGen"), cent, mcColl.posZ(), mcParticle.eta(), mcParticle.phi(), mcParticle.pt());
    }
  }
  PROCESS_SWITCH(JEPFlowAnalysis, processMCGen, "process for MC", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<JEPFlowAnalysis>(cfgc)};
}
