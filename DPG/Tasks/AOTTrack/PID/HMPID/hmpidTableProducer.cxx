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
#include "tableHMPID.h"

#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <DataFormatsParameters/GRPMagField.h>
#include <DetectorsBase/MatLayerCylSet.h>
#include <DetectorsBase/Propagator.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/ServiceSpec.h>
#include <Framework/runDataProcessing.h>

#include <TGeoManager.h>

#include <HMPIDBase/Param.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <string>
#include <unordered_set>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

struct HmpidTableProducer {

  Produces<aod::HmpidAnalysis> hmpidAnalysis;
  Produces<aod::HmpidAnalysisMC> hmpidAnalysisMC;

  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject};

  AxisSpec axisEvtCounter{1, 0, +1, ""};
  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  struct : ConfigurableGroup {
    Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "URL of the CCDB repository"};
    Configurable<std::string> lutPath{"lutPath", "GLO/Param/MatLUT", "Path of the material LUT"};
    Configurable<std::string> geoPath{"geoPath", "GLO/Config/GeometryAligned", "Path of the aligned geometry"};
    Configurable<std::string> grpmagPath{"grpmagPath", "GLO/Config/GRPMagField", "CCDB path of GRPMagField"};
  } ccdbConfig;

  // -----------------------------------------------------------------------
  // Quality configurables
  // -----------------------------------------------------------------------
  Configurable<bool> requireITS{"requireITS", true, "Require ITS track"};
  Configurable<bool> requireTPC{"requireTPC", true, "Require TPC track"};
  Configurable<bool> requireTOF{"requireTOF", true, "Require TOF track"};

  // absorber geometry: global ALICE coordinates in cm, local axes rotated about Z.
  // Defaults extracted from simulation geometry
  Configurable<double> absorberThetaDeg{"absorberThetaDeg", 33.5, "Absorber rotation around Z (deg)"};
  Configurable<double> absorberCenterXRich2{"absorberCenterXRich2", 363.15727551025174, "RICH2 global center X (cm)"};
  Configurable<double> absorberCenterYRich2{"absorberCenterYRich2", 210.36855710340132, "RICH2 global center Y (cm)"};
  Configurable<double> absorberCenterZRich2{"absorberCenterZRich2", -155., "RICH2 global center Z (cm)"};
  Configurable<double> absorberHalfXRich2{"absorberHalfXRich2", 2., "RICH2 half thickness (cm)"};
  Configurable<double> absorberCenterXRich4{"absorberCenterXRich4", 362.74033259921816, "RICH4 global center X (cm)"};
  Configurable<double> absorberCenterYRich4{"absorberCenterYRich4", 210.09258861074528, "RICH4 global center Y (cm)"};
  Configurable<double> absorberCenterZRich4{"absorberCenterZRich4", 155., "RICH4 global center Z (cm)"};
  Configurable<double> absorberHalfXRich4{"absorberHalfXRich4", 4., "RICH4 half thickness (cm)"};
  Configurable<double> absorberHalfY{"absorberHalfY", 65., "Absorber half width (cm)"};
  Configurable<double> absorberHalfZ{"absorberHalfZ", 65., "Absorber half length along Z (cm)"};
  Configurable<double> absorberUpstreamMarginRich2{"absorberUpstreamMarginRich2", 0., "Extend RICH2 entrance upstream (cm)"};
  Configurable<double> absorberUpstreamMarginRich4{"absorberUpstreamMarginRich4", 0., "Extend RICH4 entrance upstream (cm)"};
  Configurable<bool> requireAbsorberZ{"requireAbsorberZ", true, "Require vertex within absorber Z extent"};
  // VMC code for hadronic inelastic scattering (G4 fHadronInelastic).
  static constexpr int HadronicInelasticProcess = 23;

  Configurable<int> absorberInteractionProcess{"absorberInteractionProcess", int{HadronicInelasticProcess}, "VMC daughter production process used for tagging"};
  // Legacy radial classification: maximum cylindrical radius of the nominal absorber.
  Configurable<bool> useLegacyRadialMethod{"useLegacyRadialMethod", false, "Use legacy radial classification instead of geometry and process"};
  Configurable<double> survivalThresholdRich2{"survivalThresholdRich2", 430.459126, "RICH2 legacy survival radius (cm)"};
  Configurable<double> survivalThresholdRich4{"survivalThresholdRich4", 431.926076, "RICH4 legacy survival radius (cm)"};

  using CollisionCandidates = o2::soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::CentFV0As>;
  using TrackCandidates = soa::Join<aod::Tracks, aod::TracksExtra,
                                    aod::TracksDCA, aod::TrackSelection,
                                    aod::pidTPCFullPi, aod::pidTPCFullKa,
                                    aod::pidTPCFullPr, aod::pidTPCFullDe,
                                    aod::pidTOFFullPi, aod::pidTOFFullKa,
                                    aod::pidTOFFullPr, aod::pidTOFFullDe>;
  using TrackCandidatesMC = soa::Join<aod::Tracks, aod::TracksExtra,
                                      aod::TracksDCA, aod::TrackSelection,
                                      aod::pidTPCFullPi, aod::pidTPCFullKa,
                                      aod::pidTPCFullPr, aod::pidTPCFullDe,
                                      aod::pidTOFFullPi, aod::pidTOFFullKa,
                                      aod::pidTOFFullPr, aod::pidTOFFullDe,
                                      aod::McTrackLabels>;

  std::unordered_set<uint32_t> mCollisionsWithHmpid;

  static constexpr int Rich2 = 2, Rich4 = 4;
  double mAbsCosT = 0., mAbsSinT = 0.;

  void init(o2::framework::InitContext&)
  {
    if (doprocessHmpidMC) {
      for (const double& value : {absorberThetaDeg.value, absorberCenterXRich2.value, absorberCenterYRich2.value, absorberCenterZRich2.value, absorberCenterXRich4.value, absorberCenterYRich4.value, absorberCenterZRich4.value, absorberHalfXRich2.value, absorberHalfXRich4.value, absorberHalfY.value, absorberHalfZ.value, absorberUpstreamMarginRich2.value, absorberUpstreamMarginRich4.value, survivalThresholdRich2.value, survivalThresholdRich4.value}) {
        if (!std::isfinite(value)) {
          LOGF(fatal, "MC absorber geometry must contain finite values");
        }
      }
      if (absorberHalfXRich2.value <= 0. || absorberHalfXRich4.value <= 0. || absorberHalfY.value <= 0. || absorberHalfZ.value <= 0. || absorberUpstreamMarginRich2.value < 0. || absorberUpstreamMarginRich4.value < 0.) {
        LOGF(fatal, "MC absorber dimensions must be positive and upstream margins non-negative");
      }
      if (survivalThresholdRich2.value <= 0. || survivalThresholdRich4.value <= 0.) {
        LOGF(fatal, "Legacy survival radii must be positive");
      }
      if (absorberInteractionProcess.value <= 0) {
        LOGF(fatal, "MC absorber interaction process must be a positive transport process code");
      }
      const double theta = absorberThetaDeg.value * std::numbers::pi_v<double> / 180.;
      mAbsCosT = std::cos(theta);
      mAbsSinT = std::sin(theta);
    }
    ccdb->setURL(ccdbConfig.ccdbUrl);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setFatalWhenNull(false);

    // event counters
    histos.add("eventCounter", "All events", kTH1F, {axisEvtCounter});
    histos.add("goodEventCounter", "Events passing sel8", kTH1F, {axisEvtCounter});
    histos.add("eventsHmpid", "Events with HMPID track", kTH1F, {axisEvtCounter});
    // chamber extraction quality checks - M1 propagation, M2 clusSize encoding, M3 hybrid configuration
    const AxisSpec axisCh{10, -1.5, 8.5, "Chamber"};
    histos.add("hChamberM1", "Chamber M1 (propagation)", kTH1F, {axisCh});
    histos.add("hChamberM2", "Chamber M2 (clusSize encoding)", kTH1F, {axisCh});
    histos.add("hChamberM3", "Chamber M3 (hybrid, in table)", kTH1F, {axisCh});
    histos.add("hChamberM1vsM2", "M1 vs M2; M2; M1", kTH2F, {axisCh, axisCh});
    histos.add("hChamberM3vsM2", "M3 vs M2; M2; M3", kTH2F, {axisCh, axisCh});

    histos.add("hClusSize", "Raw hmpidClusSize", kTH1F, {{500, -1.1e6, 1e6, "clusSize"}});
    histos.add("hClusSizeCorrupt", "Corrupt entries (<=0)", kTH1F, {{200, -1.1e6, 1., "clusSize"}});

    histos.add("hChamberAssignment",
               "Chamber assignment outcome; category; counts",
               kTH1F, {{4, -0.5, 3.5, ""}});
    histos.add("hDaughterRCyl_Rich2", "hDaughterRCyl_Rich2", kTH1F, {{600, 0., 600.}});
    histos.add("hDaughterRCyl_Rich4", "hDaughterRCyl_Rich4", kTH1F, {{600, 0., 600.}});
    histos.add("hDaughterRSph_Rich2", "hDaughterRSph_Rich2", kTH1F, {{600, 0., 600.}});
    histos.add("hDaughterRSph_Rich4", "hDaughterRSph_Rich4", kTH1F, {{600, 0., 600.}});

    if (doprocessHmpidMC) {
      const AxisSpec axisLocalX{2000, -450., 550., "Local x (cm)"};
      const AxisSpec axisProcess{64, -0.5, 63.5, "VMC process"};
      histos.add("hDaughterProcessVsLocalX_Rich2", "Daughter process vs local x, RICH2", kTH2F, {axisLocalX, axisProcess});
      histos.add("hDaughterProcessVsLocalX_Rich4", "Daughter process vs local x, RICH4", kTH2F, {axisLocalX, axisProcess});
      // One entry per reconstructed track and satisfied condition, not per daughter.
      // The chamber axis contains RICH2 and RICH4; no species selection is applied.
      histos.add("hAbsorberCutFlow", "Absorber classification checks", HistType::kTH3F, {{14, -0.5, 13.5, "Condition"}, {3, 1.5, 4.5, "Chamber"}, {100, 0., 5., "#it{p}_{HMPID} (GeV/#it{c})"}});
    }
  }
  // -----------------------------------------------------------------------
  // CCDB initialisation per run
  // -----------------------------------------------------------------------
  int mCCDBRunNumber = 0;

  void initCCDB(aod::BCsWithTimestamps::iterator const& bc)
  {
    if (mCCDBRunNumber == bc.runNumber()) {
      return;
    }
    mCCDBRunNumber = bc.runNumber();
    auto grpMag = ccdb->getForTimeStamp<o2::parameters::GRPMagField>(
      ccdbConfig.grpmagPath, bc.timestamp());
    if (!grpMag) {
      LOGF(fatal, "initCCDB: GRPMagField not found at %s",
           ccdbConfig.grpmagPath.value.c_str());
      return;
    }
    o2::base::Propagator::initFieldFromGRP(grpMag);

    auto lut = o2::base::MatLayerCylSet::rectifyPtrFromFile(
      ccdb->get<o2::base::MatLayerCylSet>(ccdbConfig.lutPath));
    o2::base::Propagator::Instance()->setMatLUT(lut);
    // Geometry needed by o2::hmpid::Param for mars2Lors
    if (!gGeoManager) {
      ccdb->get<TGeoManager>(ccdbConfig.geoPath);
    }

    LOGF(info, "initCCDB: run %d initialised (mag + LUT + geo)", bc.runNumber());
  }

  void propagateHelix(
    double len,
    double bz,
    int charge,
    std::array<double, 3>& x,
    std::array<double, 3>& p)
  {
    // Extrapolate track along simple helix in magnetic field

    constexpr double KB2C = 0.299792458e-3;
    double px = p[0];
    double py = p[1];
    double pz = p[2];

    double pmod = std::hypot(px, py, pz);
    double pt = std::hypot(px, py);

    if (pt < o2::constants::math::Almost0 || std::abs(bz) < o2::constants::math::Almost0) // straight-line tracks
    {
      x[0] += px / pmod * len;
      x[1] += py / pmod * len;
      x[2] += pz / pmod * len;

      return;
    }

    double a = -KB2C * bz * charge;
    double rho = a / pmod;
    double sinr = std::sin(rho * len);
    double cosr = std::cos(rho * len);

    x[0] += px * sinr / a - py * (1. - cosr) / a;
    x[1] += py * sinr / a + px * (1. - cosr) / a;
    x[2] += pz * len / pmod;

    double px0 = px;

    p[0] = px0 * cosr - py * sinr;
    p[1] = py * cosr + px0 * sinr;
    p[2] = pz;
  }

  bool intersectHelixPlane(
    double bz,
    int charge,
    const std::array<double, 3>& x0,
    const std::array<double, 3>& p0,
    const std::array<double, 3>& planePoint,
    const std::array<double, 3>& planeNormal,
    std::array<double, 3>& xOut,
    std::array<double, 3>& pOut)
  {
    // Intersect a helix with a plane defined by normals and points, using an iterative approach.
    double s =
      (planePoint[0] - x0[0]) * planeNormal[0] +
      (planePoint[1] - x0[1]) * planeNormal[1] +
      (planePoint[2] - x0[2]) * planeNormal[2];

    double dist = 99999., distPrev = dist;

    const double kConvThr = 0.00001;
    const int kMaxIter = 100;

    std::array<double, 3> x{};
    std::array<double, 3> p{};

    for (int iter = 0; iter < kMaxIter; ++iter) {

      x = x0;
      p = p0;
      propagateHelix(s, bz, charge, x, p);
      dist =
        (x[0] - planePoint[0]) * planeNormal[0] +
        (x[1] - planePoint[1]) * planeNormal[1] +
        (x[2] - planePoint[2]) * planeNormal[2];

      if (std::abs(dist) >= std::abs(distPrev)) {
        return false;
      }

      distPrev = dist;
      s -= dist;

      if (std::abs(dist) < kConvThr) {
        xOut = x;
        pOut = p;
        return true;
      }
    }

    return false;
  }

  int getHmpidChamber(
    const std::array<double, 3>& xIn,
    const std::array<double, 3>& pIn,
    double bz,
    int charge)
  {
    std::array<double, 3> x{};
    std::array<double, 3> p{};

    x = xIn;
    p = pIn;

    auto* param = o2::hmpid::Param::instance();

    for (int ch = o2::hmpid::Param::kMinCh; ch <= o2::hmpid::Param::kMaxCh; ++ch) {
      // Chamber module geometry: points and normals for radiators and PCs
      std::array<double, 3> pRad{}, pPc{};
      std::array<double, 3> nRad{}, nPc{};

      param->point(ch, pRad.data(), o2::hmpid::Param::kRad);
      param->norm(ch, nRad.data());
      param->point(ch, pPc.data(), o2::hmpid::Param::kPc);
      param->norm(ch, nPc.data());

      // Intersection track - radiator plane
      std::array<double, 3> xRad{}, pAtRad{};
      if (!intersectHelixPlane(bz, charge, x, p, pRad, nRad, xRad, pAtRad)) {
        continue;
      }

      // Intersection track - PC plane
      std::array<double, 3> xPc{}, pAtPc{};

      if (!intersectHelixPlane(bz, charge, xRad, pAtRad, pPc, nPc, xPc, pAtPc)) {
        continue;
      }

      double theta = 0., phi = 0.;
      param->mars2LorsVec(ch, pAtRad.data(), theta, phi);

      double xL = 0., yL = 0.;
      param->mars2Lors(ch, xPc.data(), xL, yL);
      // Use isInside to check Chamber intersected
      if (param->isInside(xL, yL, param->distCut())) {
        return ch;
      }
    }

    // No chamber intersected
    return -1;
  }

  // MC only: local x is along the absorber normal, increasing towards HMPID.
  std::array<double, 3> absorberLocalCoordinates(double vx, double vy, double vz, int chamber) const
  {
    const double dx = vx - (chamber == Rich2 ? absorberCenterXRich2.value : absorberCenterXRich4.value);
    const double dy = vy - (chamber == Rich2 ? absorberCenterYRich2.value : absorberCenterYRich4.value);
    const double dz = vz - (chamber == Rich2 ? absorberCenterZRich2.value : absorberCenterZRich4.value);
    return {dx * mAbsCosT + dy * mAbsSinT, -dx * mAbsSinT + dy * mAbsCosT, dz};
  }

  // MC only: evaluate both methods on the same daughters; the switch selects the stored flag.
  // The cut-flow uses independent checks, not sequential cuts.
  template <typename TMCParticle>
  bool hasAbsorberInteraction(TMCParticle const& mc, int chamber, double momentum)
  {
    if (chamber != Rich2 && chamber != Rich4) {
      return false;
    }

    const double halfX = chamber == Rich2 ? absorberHalfXRich2.value : absorberHalfXRich4.value;
    const double upstream = chamber == Rich2 ? absorberUpstreamMarginRich2.value : absorberUpstreamMarginRich4.value;
    const double radialThreshold = chamber == Rich2 ? survivalThresholdRich2.value : survivalThresholdRich4.value;
    bool hasDaughter = false, inWindowXY = false, inWindowXYZ = false;
    bool hasProcess = false, processInXY = false, processInXYZ = false;
    bool inelasticInAl = false, inelasticUpstream = false;
    bool hasValidDaughter = false, survivedRadial = false;

    const bool hasDaughterSlice = mc.has_daughters();
    if (hasDaughterSlice) {
      for (const auto& daughter : mc.template daughters_as<aod::McParticles>()) {
        // The daughter relation is a slice. Check the actual mother indices.
        bool isDirectDaughter = false;
        for (const auto& motherId : daughter.mothersIds()) {
          if (motherId == mc.globalIndex()) {
            isDirectDaughter = true;
            break;
          }
        }
        if (!isDirectDaughter) {
          continue;
        }

        hasDaughter = true;
        const double vx = daughter.vx(), vy = daughter.vy(), vz = daughter.vz();
        if (!std::isfinite(vx) || !std::isfinite(vy) || !std::isfinite(vz)) {
          continue;
        }

        // Inclusive daughter QA and legacy radial decision, without PDG or process cuts.
        const double rCyl = std::hypot(vx, vy), rSph = std::hypot(vx, vy, vz);
        hasValidDaughter = true;
        survivedRadial |= rCyl > radialThreshold;
        if (chamber == Rich2) {
          histos.fill(HIST("hDaughterRCyl_Rich2"), rCyl);
          histos.fill(HIST("hDaughterRSph_Rich2"), rSph);
        } else {
          histos.fill(HIST("hDaughterRCyl_Rich4"), rCyl);
          histos.fill(HIST("hDaughterRSph_Rich4"), rSph);
        }

        const auto local = absorberLocalCoordinates(vx, vy, vz, chamber);
        const int process = daughter.getProcess();
        if (chamber == Rich2) {
          histos.fill(HIST("hDaughterProcessVsLocalX_Rich2"), local[0], process);
        } else {
          histos.fill(HIST("hDaughterProcessVsLocalX_Rich4"), local[0], process);
        }

        const bool insideXY = local[0] >= -halfX - upstream && local[0] <= halfX && std::abs(local[1]) <= absorberHalfY.value;
        const bool insideXYZ = insideXY && std::abs(local[2]) <= absorberHalfZ.value;
        inWindowXY |= insideXY;
        inWindowXYZ |= insideXYZ;

        if (process != absorberInteractionProcess.value) {
          continue;
        }
        hasProcess = true;
        processInXY |= insideXY;
        processInXYZ |= insideXYZ;
        if (!(requireAbsorberZ.value ? insideXYZ : insideXY)) {
          continue;
        }
        if (local[0] >= -halfX) {
          inelasticInAl = true;
        } else {
          inelasticUpstream = true;
        }
      }
    }

    const bool geometricTag = inelasticInAl || inelasticUpstream;
    const bool radialTag = hasValidDaughter && !survivedRadial;
    const bool tagged = useLegacyRadialMethod.value ? radialTag : geometricTag;
    // Conditions 8, 11 and 12 count the stored, legacy and geometric tags respectively.
    // Condition 13 is reserved for tracks without an MC label.
    const std::array<bool, 13> conditions = {true, hasDaughterSlice, hasDaughter, inWindowXY, inWindowXYZ, hasProcess, processInXY, processInXYZ, tagged, inelasticInAl, inelasticUpstream && !inelasticInAl, radialTag, geometricTag};
    for (std::size_t stage = 0; stage < conditions.size(); ++stage) {
      if (conditions[stage]) {
        histos.fill(HIST("hAbsorberCutFlow"), static_cast<int>(stage), chamber, momentum);
      }
    }
    return tagged;
  }

  void processEvent(CollisionCandidates::iterator const& col,
                    aod::BCsWithTimestamps const&)
  {
    histos.fill(HIST("eventCounter"), 0.5);
    if (col.sel8()) {
      histos.fill(HIST("goodEventCounter"), 0.5);
    }
    initCCDB(col.bc_as<aod::BCsWithTimestamps>());
  }
  PROCESS_SWITCH(HmpidTableProducer, processEvent, "Process event level", true);

  template <bool isMC, typename TTrackTable, typename TMcParticles = int>
  void runHmpidAnalysis(
    aod::HMPIDs const& hmpids,
    TTrackTable const&,
    CollisionCandidates const&,
    aod::BCsWithTimestamps const&,
    TMcParticles const& = 0)
  {
    for (auto const& t : hmpids) { // begin loop over hmpids

      const auto& globalTrack = t.template track_as<TTrackTable>();

      if (!globalTrack.has_collision()) {
        continue;
      }
      const auto& col = globalTrack.template collision_as<CollisionCandidates>();
      initCCDB(col.template bc_as<aod::BCsWithTimestamps>());
      uint32_t collId = col.globalIndex();

      if ((requireITS && !globalTrack.hasITS()) ||
          (requireTPC && !globalTrack.hasTPC()) ||
          (requireTOF && !globalTrack.hasTOF())) {
        continue;
      }

      if (mCollisionsWithHmpid.insert(collId).second) {
        histos.fill(HIST("eventsHmpid"), 0.5);
      }
      // clusSize diagnostics
      histos.fill(HIST("hClusSize"), t.hmpidClusSize());
      bool isCorrupt = (t.hmpidClusSize() <= 0);
      if (isCorrupt) {
        histos.fill(HIST("hClusSizeCorrupt"), t.hmpidClusSize());
      }

      // --- M2: clusSize encoding ---
      int chamberM2 = t.hmpidClusSize() / 1000000;
      histos.fill(HIST("hChamberM2"), chamberM2);
      // --- M1: propagation
      // obtain global coordinates
      double sinA = std::sin(globalTrack.alpha());
      double cosA = std::cos(globalTrack.alpha());

      std::array<double, 3> x = {
        globalTrack.x() * cosA - globalTrack.y() * sinA,
        globalTrack.x() * sinA + globalTrack.y() * cosA,
        static_cast<double>(globalTrack.z())};
      std::array<double, 3> p = {
        static_cast<double>(globalTrack.px()),
        static_cast<double>(globalTrack.py()),
        static_cast<double>(globalTrack.pz())};

      int16_t charge = globalTrack.sign();

      auto prop = o2::base::Propagator::Instance();
      auto bz = static_cast<double>(prop->getNominalBz());

      int chamberM1 = getHmpidChamber(x, p, bz, charge);

      histos.fill(HIST("hChamberM1"), chamberM1);
      if (!isCorrupt) { // begin if(!isCorrupt) - fill M1vsM2
        histos.fill(HIST("hChamberM1vsM2"), chamberM2, chamberM1);
      } // end if(!isCorrupt) - fill M1vsM2

      // --- M3: hybrid ---
      int chamberM3 = -1;
      if (!isCorrupt) { // begin if/else - M3 assignment
        chamberM3 = chamberM2;
      } else {
        chamberM3 = chamberM1;
      } // end if/else - M3 assignment
      // Legend:
      // bin 0 = clusSize > 0,  chamber found   (M2 ok)
      // bin 1 = clusSize > 0,  chamber not found
      // bin 2 = clusSize <= 0, M1 recovery      (corrupt, M1 ok)
      // bin 3 = clusSize <= 0, M1 fails        (corrupt, skipped)
      if (!isCorrupt && chamberM3 >= 0) {
        histos.fill(HIST("hChamberAssignment"), 0.);
      } else if (!isCorrupt && chamberM3 < 0) {
        histos.fill(HIST("hChamberAssignment"), 1.);
      } else if (isCorrupt && chamberM3 >= 0) {
        histos.fill(HIST("hChamberAssignment"), 2.);
      } else {
        histos.fill(HIST("hChamberAssignment"), 3.);
      }

      histos.fill(HIST("hChamberM3"), chamberM3);
      histos.fill(HIST("hChamberM3vsM2"), chamberM2, chamberM3);
      if (chamberM3 < 0) {
        continue;
      }

      std::vector<float> hmpidPhotsCharge2(o2::aod::kDimPhotonsCharge, 0.f);

      for (int i = 0; i < o2::aod::kDimPhotonsCharge; i++) {
        hmpidPhotsCharge2[i] = t.hmpidPhotsCharge()[i];
      }
      // fill hmpid table
      hmpidAnalysis(
        t.hmpidSignal(), t.hmpidMom(),
        globalTrack.p(), t.hmpidXTrack(), t.hmpidYTrack(),
        t.hmpidXMip(), t.hmpidYMip(),
        t.hmpidNPhotons(), t.hmpidQMip(),
        (t.hmpidClusSize() % 1000000) / 1000,
        chamberM3,
        hmpidPhotsCharge2,
        globalTrack.eta(), globalTrack.phi(),
        globalTrack.px(), globalTrack.py(), globalTrack.pz(),
        globalTrack.itsNCls(), globalTrack.tpcNClsFound(), globalTrack.tpcNClsCrossedRows(),
        globalTrack.tpcChi2NCl(), globalTrack.itsChi2NCl(),
        globalTrack.dcaXY(), globalTrack.dcaZ(),
        globalTrack.tpcNSigmaPi(), globalTrack.tofNSigmaPi(),
        globalTrack.tpcNSigmaKa(), globalTrack.tofNSigmaKa(),
        globalTrack.tpcNSigmaPr(), globalTrack.tofNSigmaPr(),
        globalTrack.tpcNSigmaDe(), globalTrack.tofNSigmaDe(),
        col.centFV0A());
      // fill hmpid table for mc tracks if running on MC
      if constexpr (isMC) {
        if (globalTrack.has_mcParticle()) {
          const auto& mc = globalTrack.mcParticle();
          bool interactionInAbsorber = false;
          if (chamberM3 == Rich2 || chamberM3 == Rich4) {
            interactionInAbsorber = hasAbsorberInteraction(mc, chamberM3, std::abs(t.hmpidMom()));
          }
          hmpidAnalysisMC(mc.pdgCode(), mc.vx(), mc.vy(), mc.vz(),
                          mc.isPhysicalPrimary(), mc.getProcess(), interactionInAbsorber);
        } else {
          // No MC truth associated to this track
          if (chamberM3 == Rich2 || chamberM3 == Rich4) {
            histos.fill(HIST("hAbsorberCutFlow"), 0, chamberM3, std::abs(t.hmpidMom()));
            histos.fill(HIST("hAbsorberCutFlow"), 13, chamberM3, std::abs(t.hmpidMom()));
          }
          hmpidAnalysisMC(-999, -999.f, -999.f, -999.f, false, -100, false);
        }
      } // end if constexpr (isMC)

    } // end for - loop over hmpids
  } // end runHmpidAnalysis
  // process real data
  void processHmpid(aod::HMPIDs const& hmpids,
                    TrackCandidates const& tracks,
                    CollisionCandidates const& cols,
                    aod::BCsWithTimestamps const& bcs)
  {
    // isMC False
    runHmpidAnalysis<false>(hmpids, tracks, cols, bcs);
  }
  PROCESS_SWITCH(HmpidTableProducer, processHmpid, "Process HMPID entries", true);
  // process MC
  void processHmpidMC(aod::HMPIDs const& hmpids,
                      TrackCandidatesMC const& tracks,
                      CollisionCandidates const& cols,
                      aod::BCsWithTimestamps const& bcs,
                      aod::McParticles const& mcParticles)
  {
    runHmpidAnalysis<true>(hmpids, tracks, cols, bcs, mcParticles);
  }
  PROCESS_SWITCH(HmpidTableProducer, processHmpidMC, "Process HMPID MC entries", true);
};
WorkflowSpec defineDataProcessing(ConfigContext const& cfg)
{
  return WorkflowSpec{adaptAnalysisTask<HmpidTableProducer>(cfg)};
}
