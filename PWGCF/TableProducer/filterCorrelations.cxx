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

// o2-linter: disable=name/workflow-file (file contains several table-producer tasks)
#include "PWGCF/DataModel/CorrelationsDerived.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/TriggerAliases.h"
#include "Common/Core/TableHelper.h"
#include "Common/Core/Zorro.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/PIDResponseITS.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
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
#include <MathUtils/detail/TypeTruncation.h>
#include <ReconstructionDataFormats/PID.h>

#include <TFile.h>
#include <TH3.h>
#include <THn.h>
#include <TParticlePDG.h>

#include <Rtypes.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <experimental/type_traits> // required for is_detected
#include <limits>
#include <memory>
#include <optional>
#include <random>
#include <string>
#include <type_traits>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::math_utils::detail;

constexpr std::uint32_t kFloatPrecision = 0xFFFFFFF0u;
// clang-format off
#define O2_DEFINE_CONFIGURABLE(NAME, TYPE, DEFAULT, HELP) Configurable<TYPE> NAME { #NAME, (DEFAULT), (HELP) } // NOLINT(bugprone-macro-parentheses)
// clang-format on

struct FilterCF {
  Service<o2::framework::O2DatabasePDG> pdg{};
  Service<o2::ccdb::BasicCCDBManager> ccdb{};

  enum TrackSelectionCuts1 : uint8_t {
    kTrackSelected = BIT(0),
    kITS5Clusters = BIT(1),
    kTPCCrossedRows = BIT(2),
    kTPCClusters = BIT(3),
    kchi2perTPC = BIT(4),
    kchi2perITS = BIT(5),
  };

  enum TrackSelectionCuts2 : uint8_t {
    kPIDProton = BIT(1)
  };

  // Configuration
  O2_DEFINE_CONFIGURABLE(cfgCutVertex, float, 7.0f, "Accepted z-vertex range");
  O2_DEFINE_CONFIGURABLE(cfgCutPt, float, 0.5f, "Minimal pT for tracks");
  O2_DEFINE_CONFIGURABLE(cfgCutEta, float, 0.8f, "Eta range for tracks");
  O2_DEFINE_CONFIGURABLE(cfgCutMCPt, float, 0.5f, "Minimal pT for particles");
  O2_DEFINE_CONFIGURABLE(cfgCutMCEta, float, 0.8f, "Eta range for particles");
  O2_DEFINE_CONFIGURABLE(cfgVerbosity, int, 1, "Verbosity level (0 = major, 1 = per collision)");
  O2_DEFINE_CONFIGURABLE(cfgTrigger, int, 7, "Trigger choice: (0 = none, 7 = sel7, 8 = sel8, 9 = sel8 + kNoSameBunchPileup + kIsGoodZvtxFT0vsPV, 10 = sel8 before April, 2024, 11 = sel8 for MC, 12 = sel8 with low occupancy cut, 13 = sel8 + kNoSameBunchPileup + kIsGoodITSLayersAll -- for OO/NeNe, 14 = fHighTrackMult (pp), 15 = fHighMultFv0 (pp), 16 = fHighTrackMult || fHighMultFv0 (pp))");
  O2_DEFINE_CONFIGURABLE(cfgMinOcc, int, 0, "minimum occupancy selection");
  O2_DEFINE_CONFIGURABLE(cfgMaxOcc, int, 3000, "maximum occupancy selection");
  O2_DEFINE_CONFIGURABLE(cfgCollisionFlags, uint16_t, aod::collision::CollisionFlagsRun2::Run2VertexerTracks, "Request collision flags if non-zero (0 = off, 1 = Run2VertexerTracks)");
  O2_DEFINE_CONFIGURABLE(cfgTransientTables, bool, false, "Output transient tables for collision and track IDs to enable successive filtering tasks");
  O2_DEFINE_CONFIGURABLE(cfgTrackSelection, int, 0, "Type of track selection (0 = Run 2/3 without systematics | 1 = Run 3 with systematics |  2 = Run 3 with proton pid selection)");
  O2_DEFINE_CONFIGURABLE(cfgRequirePVContributor, bool, false, "Require tracks to be PV contributors");
  O2_DEFINE_CONFIGURABLE(cfgMinMultiplicity, float, -1, "Minimum multiplicity considered for filtering (if value positive)");
  O2_DEFINE_CONFIGURABLE(cfgMcSpecialPDGs, std::vector<int>, std::vector<int>{}, "Special MC PDG codes to include in the MC primary particle output (additional to charged particles). Empty = charged particles only."); // needed for some neutral particles
  O2_DEFINE_CONFIGURABLE(nsigmaCutTPCProton, float, 3, "proton nsigma TPC");
  O2_DEFINE_CONFIGURABLE(nsigmaCutTOFProton, float, 3, "proton nsigma TOF");
  O2_DEFINE_CONFIGURABLE(ITSProtonselection, bool, false, "flag for ITS proton nsigma selection");
  O2_DEFINE_CONFIGURABLE(nsigmaCutITSProton, float, 3, "proton nsigma ITS");
  O2_DEFINE_CONFIGURABLE(dcaxymax, float, 999.f, "maximum dcaxy of tracks");
  O2_DEFINE_CONFIGURABLE(dcazmax, float, 999.f, "maximum dcaz of tracks");
  O2_DEFINE_CONFIGURABLE(enablePtDepDCAxy, bool, false, "Enable pT-dependent DCAxy cut: |DCAxy| < a + b/pT");
  O2_DEFINE_CONFIGURABLE(dcaXyConst, float, 0.004f, "Constant term 'a' for pT-dependent DCAxy cut: |DCAxy| < a + b/pT (cm)");
  O2_DEFINE_CONFIGURABLE(dcaXySlope, float, 0.013f, "Slope term 'b' for pT-dependent DCAxy cut: |DCAxy| < a + b/pT (cm x GeV/c)");
  O2_DEFINE_CONFIGURABLE(itsnclusters, int, 5, "minimum number of ITS clusters for tracks");
  O2_DEFINE_CONFIGURABLE(tpcncrossedrows, int, 80, "minimum number of TPC crossed rows for tracks");
  O2_DEFINE_CONFIGURABLE(tpcnclusters, int, 50, "minimum number of TPC clusters found");
  O2_DEFINE_CONFIGURABLE(chi2pertpccluster, float, 2.5, "maximum Chi2 / cluster for the TPC track segment");
  O2_DEFINE_CONFIGURABLE(chi2peritscluster, float, 36, "maximum Chi2 / cluster for the ITS track segment");
  O2_DEFINE_CONFIGURABLE(cfgEstimatorBitMask, uint16_t, 0, "BitMask for multiplicity estimators to be included in the CFMultSet tables.");

  O2_DEFINE_CONFIGURABLE(cfgEfficiencyMultiplicity, std::string, "", "Multiplicity efficiency (RecoAll / MC): CCDB path or local ROOT file with a 4D ccdb_object (eta, pT, multiplicity, z-vtx); empty disables corrected-multiplicity output");
  O2_DEFINE_CONFIGURABLE(cfgLocalEfficiency, int, 0, "0 = CCDB efficiency, 1 = local ROOT efficiency");
  O2_DEFINE_CONFIGURABLE(cfgMultiplicityTrackBitMask, uint16_t, 0, "Required track-type bits for corrected multiplicity; match cfgTrackBitMask used to produce the efficiency (0 = all stored tracks)");
  O2_DEFINE_CONFIGURABLE(cfgMultiplicityPoisson, bool, false, "Also store reproducibly seeded Nvalid + Poisson(sum(1/eff - 1)) corrected multiplicity; skips eff > 1 tracks");
  O2_DEFINE_CONFIGURABLE(cfgMultiplicityPoissonSeed, uint32_t, 1, "Base seed for reproducible per-dataframe Poisson multiplicity sampling");

  // Filters and input definitions
  Filter collisionZVtxFilter = nabs(aod::collision::posZ) < cfgCutVertex;
  Filter collisionVertexTypeFilter = (cfgCollisionFlags == 0) || ((aod::collision::flags & cfgCollisionFlags) == cfgCollisionFlags);

  // TODO how to have this in the second task? For now they are copied
  Filter trackFilter = (nabs(aod::track::eta) < cfgCutEta) && (aod::track::pt > cfgCutPt);
  Filter trackSelection = (requireGlobalTrackInFilter()) || (aod::track::isGlobalTrackSDD == static_cast<uint8_t>(true));

  Filter mcCollisionFilter = nabs(aod::mccollision::posZ) < cfgCutVertex;

  OutputObj<TH3F> yields{TH3F("yields", "centrality vs pT vs eta", 100, 0, 100, 40, 0, 20, 100, -2, 2)};
  OutputObj<TH3F> etaphi{TH3F("etaphi", "centrality vs eta vs phi", 100, 0, 100, 100, -2, 2, 200, 0, o2::constants::math::TwoPI)};

  HistogramRegistry registrytrackQA{"TrackQA", {}, OutputObjHandlingPolicy::AnalysisObject, true, true};

  Zorro zorro;
  int zorroRun = 0;

  Produces<aod::CFCollisions> outputCollisions;
  Produces<aod::CFCollisionsExtra> outputCollisionsExtra;
  Produces<aod::CFCollisionsPoisson> outputCollisionsPoisson;
  Produces<aod::CFTracks> outputTracks;

  Produces<aod::CFCollLabels> outputMcCollisionLabels;
  Produces<aod::CFTrackLabels> outputTrackLabels;

  Produces<aod::CFMcCollisions> outputMcCollisions;
  Produces<aod::CFMcCollisionExtras> outputMcCollisionExtras;
  Produces<aod::CFMcParticles> outputMcParticles;

  Produces<aod::CFCollRefs> outputCollRefs;
  Produces<aod::CFTrackRefs> outputTrackRefs;
  Produces<aod::CFMcParticleRefs> outputMcParticleRefs;

  Produces<aod::CFMultSets> outputMultSets;
  std::vector<float> multiplicities;

  // Own local histograms independently of their input file. CCDB owns its objects.
  std::unique_ptr<THn> localMultiplicityEfficiency;
  THn* mEfficiency = nullptr;
  std::mt19937_64 mMultiplicityGenerator;
  static constexpr int MultiplicityEfficiencyDimensions = 4;

  struct CorrectedMultiplicities {
    float sumOfWeights = 0.f;
    std::optional<float> poisson;
  };

  // persistent caches
  std::vector<bool> mcReconstructedCache;
  std::vector<int> mcParticleLabelsCache;

  void init(InitContext& initContext)
  {
    if (cfgMultiplicityPoisson && !doprocessDataframeSeed) {
      LOGF(fatal, "Poisson multiplicity sampling requires processDataframeSeed");
    }
    if (!cfgEfficiencyMultiplicity.value.empty()) {
      bool processTracksEnabled = false;
      if (!o2::common::core::getTaskOptionValue(initContext, "multiplicity-selector", "processTracks", processTracksEnabled, false)) {
        LOGF(fatal, "Could not determine whether MultiplicitySelector::processTracks is enabled");
      }
      if (!processTracksEnabled) {
        LOGF(fatal, "Efficiency-corrected multiplicity requires MultiplicitySelector::processTracks");
      }
      if (cfgLocalEfficiency != 0 && cfgLocalEfficiency != 1) {
        LOGF(fatal, "cfgLocalEfficiency must be 0 (CCDB) or 1 (local ROOT file)");
      }
      if (cfgMultiplicityTrackBitMask > std::numeric_limits<uint8_t>::max()) {
        LOGF(fatal, "cfgMultiplicityTrackBitMask must fit the 8-bit track type");
      }
      if (cfgLocalEfficiency == 1) {
        std::unique_ptr<TFile> file(TFile::Open(cfgEfficiencyMultiplicity.value.c_str(), "READ"));
        if (!file) {
          LOGF(fatal, "Could not open multiplicity efficiency file %s", cfgEfficiencyMultiplicity.value.c_str());
          return;
        }
        if (file->IsZombie()) {
          LOGF(fatal, "Multiplicity efficiency file %s is invalid", cfgEfficiencyMultiplicity.value.c_str());
          return;
        }
        auto* efficiency = dynamic_cast<THn*>(file->Get("ccdb_object"));
        if (!efficiency || efficiency->GetNdimensions() != MultiplicityEfficiencyDimensions) {
          LOGF(fatal, "Multiplicity efficiency from %s must be a 4D THn with axes (eta, pT, multiplicity, z-vtx)", cfgEfficiencyMultiplicity.value.c_str());
          return;
        }
        localMultiplicityEfficiency.reset(dynamic_cast<THn*>(efficiency->Clone()));
      }
    }
    if ((cfgTrigger >= 14 && cfgTrigger <= 16) || (!cfgEfficiencyMultiplicity.value.empty() && cfgLocalEfficiency == 0)) { // o2-linter: disable=magic-number (documented legacy trigger-selection code)
      ccdb->setURL("http://alice-ccdb.cern.ch");
      ccdb->setCaching(true);
      ccdb->setLocalObjectValidityChecking();
    }
    if (doprocessTrackQA) {
      registrytrackQA.add("zvtx", "Z Vertex position;  posz (cm); Events", HistType::kTH1F, {{100, -12, 12}});
      registrytrackQA.add("eta", "eta distribution;  eta; arb. units", HistType::kTH1F, {{100, -2, 2}});
      registrytrackQA.add("pT", "pT distribution;  #it{p}_{T} (GeV/#it{c}); arb. units", HistType::kTH1F, {{1000, 0, 30}});
      registrytrackQA.add("ptdcaxy", "pT vs DCAxy;  #it{p}_{T} (GeV/#it{c}); DCA_{xy} (cm)", HistType::kTH2F, {{100, 0, 10}, {200, -1, 1}});
      registrytrackQA.add("ptdcaz", "pT vs DCAz; #it{p}_{T} (GeV/#it{c}); DCA_{z} (cm)", HistType::kTH2F, {{100, 0, 10}, {600, -3.0, 3.0}});
      registrytrackQA.add("tpcxrows", "TPC crossed rows; TPC X-rows; Counts", HistType::kTH1F, {{180, 0, 180}});
      registrytrackQA.add("tpcnclst", "TPC found clusters; TPC N_{cls}; Counts", HistType::kTH1F, {{180, 0, 180}});
      registrytrackQA.add("itsnclst", "ITS clusters; ITS N_{cls}; Counts", HistType::kTH1F, {{10, 0, 10}});
      registrytrackQA.add("chi2tpc", "Chi2 per TPC cluster; #chi^{2}/TPC cluster; Counts", HistType::kTH1F, {{100, 0, 10}});
      registrytrackQA.add("chi2its", "Chi2 per ITS cluster; #chi^{2}/ITS cluster; Counts", HistType::kTH1F, {{60, 0, 60}});
    }
  }

  template <typename TCollision>
  bool keepCollision(const TCollision& collision)
  {
    bool isMultSelected = false;
    if (collision.multiplicity() >= cfgMinMultiplicity) {
      isMultSelected = true;
    }
    if (cfgTrigger == 0) {
      return true;
    }
    if (cfgTrigger == 7) { // o2-linter: disable=magic-number (documented legacy trigger-selection code)
      return isMultSelected && collision.alias_bit(kINT7) && collision.sel7();
    }
    if (cfgTrigger == 8) { // o2-linter: disable=magic-number (documented legacy trigger-selection code)
      return isMultSelected && collision.sel8();
    }
    if (cfgTrigger == 9) { // relevant only for Pb-Pb; o2-linter: disable=magic-number (documented legacy trigger-selection code)
      return isMultSelected && collision.sel8() && collision.selection_bit(aod::evsel::kNoSameBunchPileup) && collision.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV) && collision.selection_bit(aod::evsel::kIsGoodITSLayersAll);
    }
    if (cfgTrigger == 10) { // TVX trigger only (sel8 selection before April, 2024); o2-linter: disable=magic-number (documented legacy trigger-selection code)
      return isMultSelected && collision.selection_bit(aod::evsel::kIsTriggerTVX);
    }
    if (cfgTrigger == 11) { // sel8 selection for MC; o2-linter: disable=magic-number (documented legacy trigger-selection code)
      return isMultSelected && collision.selection_bit(aod::evsel::kIsTriggerTVX) && collision.selection_bit(aod::evsel::kNoTimeFrameBorder);
    }
    if (cfgTrigger == 12) { // relevant only for Pb-Pb with occupancy cuts and rejection of nearby collisions; o2-linter: disable=magic-number (documented legacy trigger-selection code)
      int occupancy = collision.trackOccupancyInTimeRange();
      if (occupancy >= cfgMinOcc && occupancy < cfgMaxOcc) {
        return isMultSelected && collision.sel8() && collision.selection_bit(aod::evsel::kNoSameBunchPileup) && collision.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV) && collision.selection_bit(aod::evsel::kNoCollInTimeRangeStandard) && collision.selection_bit(aod::evsel::kIsGoodITSLayersAll);
      }
      return false;
    }
    if (cfgTrigger == 13) { // relevant for pO/OO/NeNe, recommended by Physics Board on 27.01.2026; o2-linter: disable=magic-number (documented legacy trigger-selection code)
      return isMultSelected && collision.sel8() && collision.selection_bit(aod::evsel::kNoSameBunchPileup) && collision.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV);
    }

    // Zorro-based trigger selection
    if (cfgTrigger >= 14 && cfgTrigger <= 16) { // o2-linter: disable=magic-number (documented legacy trigger-selection code)
      auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
      if (zorroRun != bc.runNumber()) {
        std::string zorroMask;
        if (cfgTrigger == 14) { // High-multiplicity pp trigger based on tracks (PWGMM/multFilter.cxx); o2-linter: disable=magic-number (documented legacy trigger-selection code)
          zorroMask = "fHighTrackMult";
        }
        if (cfgTrigger == 15) { // High-multiplicity pp trigger based on FV0 amplitude (PWGMM/multFilter.cxx); o2-linter: disable=magic-number (documented legacy trigger-selection code)
          zorroMask = "fHighMultFv0";
        }
        if (cfgTrigger == 16) { // High-multiplicity pp trigger based on tracks or FV0 amplitude (PWGMM/multFilter.cxx); o2-linter: disable=magic-number (documented legacy trigger-selection code)
          zorroMask = "fHighTrackMult,fHighMultFv0";
        }
        zorro.initCCDB(ccdb.service, bc.runNumber(), bc.timestamp(), zorroMask);
        zorroRun = bc.runNumber();
      }
      return isMultSelected && zorro.isSelected(bc.globalBC(), 0); // Set BC threshold to zero to not admit nearby low-multiplicity collisions
    }
    return false;
  }

  using TrackType = soa::Filtered<soa::Join<aod::Tracks, aod::TracksExtra, aod::TrackSelection, aod::pidTPCPr, aod::pidTOFPr, aod::TracksDCA>>;

  template <typename T>
  bool selectionPIDProton(const T& candidate)
  {
    o2::aod::ITSResponse itsResponse;

    if (ITSProtonselection && candidate.pt() <= 0.6 && !(itsResponse.nSigmaITS<o2::track::PID::Proton>(candidate) > nsigmaCutITSProton)) { // o2-linter: disable=magic-number (established proton PID momentum boundary)
      return false;
    }
    if (ITSProtonselection && candidate.pt() > 0.6 && candidate.pt() <= 0.8 && !(itsResponse.nSigmaITS<o2::track::PID::Proton>(candidate) > nsigmaCutITSProton)) { // o2-linter: disable=magic-number (established proton PID momentum boundaries)
      return false;
    }

    if (candidate.hasTOF()) {
      if (candidate.pt() < 0.7 && std::abs(candidate.tpcNSigmaPr()) < nsigmaCutTPCProton) { // o2-linter: disable=magic-number (established proton PID momentum boundary)
        return true;
      }
      if (candidate.p() >= 0.7 && std::abs(candidate.tpcNSigmaPr()) < nsigmaCutTPCProton && std::abs(candidate.tofNSigmaPr()) < nsigmaCutTOFProton) { // o2-linter: disable=magic-number (established proton PID momentum boundary)
        return true;
      }
    } else {
      if (std::abs(candidate.tpcNSigmaPr()) < nsigmaCutTPCProton) {
        return true;
      }
    }
    return false;
  }

  template <typename T, typename = void>
  struct HasProtonPID : std::false_type {
  };

  template <typename T>
  struct HasProtonPID<T, std::void_t<
                           decltype(std::declval<T>().tpcNSigmaPr()),
                           decltype(std::declval<T>().tofNSigmaPr()),
                           decltype(std::declval<T>().hasTOF())>>
    : std::true_type {
  };

  template <typename TTrack = TrackType>
  uint8_t getTrackType(const TTrack& track)
  {
    if (cfgTrackSelection == 0) {
      if (track.isGlobalTrack()) {
        return 1;
      }
      if (track.isGlobalTrackSDD()) {
        return 2;
      }
      return 0;
    }
    if (cfgTrackSelection == 1) {
      uint8_t trackType = 0;
      if (track.isGlobalTrack()) {
        trackType |= kTrackSelected;
        if (track.itsNCls() >= itsnclusters) {
          trackType |= kITS5Clusters;
        }
        if (track.tpcNClsCrossedRows() >= tpcncrossedrows) {
          trackType |= kTPCCrossedRows;
        }
        if (track.tpcNClsFound() >= tpcnclusters) {
          trackType |= kTPCClusters;
        }
        if (track.tpcChi2NCl() <= chi2pertpccluster) {
          trackType |= kchi2perTPC;
        }
        if (track.itsChi2NCl() <= chi2peritscluster) {
          trackType |= kchi2perITS;
        }
      }
      return trackType;
    }
    if (cfgTrackSelection == 2) { // o2-linter: disable=magic-number (documented track-selection mode)
      uint8_t trackType = 0;
      if constexpr (HasProtonPID<TTrack>::value) {
        if (track.isGlobalTrack() && (track.itsNCls() >= itsnclusters) && (track.tpcNClsCrossedRows() >= tpcncrossedrows) && selectionPIDProton(track)) {
          trackType |= kPIDProton;
        }
      }
      return trackType;
    }

    LOGF(fatal, "Invalid setting for cfgTrackSelection: %d", cfgTrackSelection.value);
    return 0;
  }

  inline float getMaxDCAxy(float pt)
  {
    if (!enablePtDepDCAxy) {
      return dcaxymax; // Use constant cut if pT-dependent cut is disabled
    }
    return dcaXyConst + dcaXySlope / pt; // a + b/pT
  }

  THn* loadMultiplicityEfficiency(uint64_t timestamp)
  {
    if (cfgLocalEfficiency == 1) {
      return localMultiplicityEfficiency.get();
    }
    if (!mEfficiency || !ccdb->isCachedObjectValid(cfgEfficiencyMultiplicity.value, timestamp)) {
      mEfficiency = ccdb->getForTimeStamp<THnT<float>>(cfgEfficiencyMultiplicity.value, timestamp);
    }
    if (!mEfficiency || mEfficiency->GetNdimensions() != MultiplicityEfficiencyDimensions) {
      LOGF(fatal, "Multiplicity efficiency from %s must be a 4D THn with axes (eta, pT, multiplicity, z-vtx)", cfgEfficiencyMultiplicity.value.c_str());
    }
    return mEfficiency;
  }

  template <typename TCollision, typename TTracks>
  CorrectedMultiplicities getCorrectedMultiplicities(const TCollision& collision, const TTracks& tracks, uint64_t timestamp)
  {
    auto* efficiency = loadMultiplicityEfficiency(timestamp);
    double sumOfWeightsMultiplicity = 0.;
    double poissonMultiplicity = 0.;
    double totalMeanMissing = 0.;
    size_t skippedTracks = 0;
    size_t skippedPoissonTracks = 0;
    for (const auto& track : tracks) {
      // Match the tracks written by the corresponding data/MC producer path.
      if (!isTrackSelected(track, true)) {
        continue;
      }
      // The map contains RecoAll / MC, not inverse-efficiency weights.
      // Keep the original estimator as the map coordinate, including for centrality.
      const std::array<double, MultiplicityEfficiencyDimensions> values{track.eta(), track.pt(), collision.multiplicity(), collision.posZ()};
      const double eff = efficiency->GetBinContent(efficiency->GetBin(values.data()));
      if (!std::isfinite(eff) || eff <= 0.) {
        ++skippedTracks;
        continue;
      }

      sumOfWeightsMultiplicity += 1. / eff;
      if (!cfgMultiplicityPoisson) {
        continue;
      }
      if (eff > 1.) {
        ++skippedPoissonTracks;
        continue;
      }
      poissonMultiplicity += 1.;
      totalMeanMissing += 1. / eff - 1.;
    }
    if (cfgVerbosity > 0 && skippedTracks > 0) {
      LOGF(warning, "Skipped %zu tracks with invalid efficiency while correcting collision %lld", skippedTracks, static_cast<int64_t>(collision.globalIndex()));
    }
    if (cfgVerbosity > 0 && skippedPoissonTracks > 0) {
      LOGF(warning, "Skipped %zu tracks with efficiency above one for Poisson multiplicity in collision %lld", skippedPoissonTracks, static_cast<int64_t>(collision.globalIndex()));
    }
    if (!std::isfinite(sumOfWeightsMultiplicity) || sumOfWeightsMultiplicity > std::numeric_limits<float>::max()) {
      LOGF(fatal, "Sum-of-weights corrected multiplicity cannot be represented as a float: %g", sumOfWeightsMultiplicity);
    }

    CorrectedMultiplicities correctedMultiplicities{static_cast<float>(sumOfWeightsMultiplicity), std::nullopt};
    if (!cfgMultiplicityPoisson) {
      return correctedMultiplicities;
    }
    if (!std::isfinite(totalMeanMissing) || totalMeanMissing >= static_cast<double>(std::numeric_limits<uint64_t>::max())) {
      LOGF(fatal, "Poisson multiplicity mean exceeds the sampling range: %g", totalMeanMissing);
      return correctedMultiplicities;
    }
    // Sample from sum of missing count (Poisson sum rule).
    if (totalMeanMissing > 0.) {
      poissonMultiplicity += std::poisson_distribution<uint64_t>(totalMeanMissing)(mMultiplicityGenerator);
    }
    if (!std::isfinite(poissonMultiplicity) || poissonMultiplicity > std::numeric_limits<float>::max()) {
      LOGF(fatal, "Poisson corrected multiplicity cannot be represented as a float: %g", poissonMultiplicity);
    }
    correctedMultiplicities.poisson = static_cast<float>(poissonMultiplicity);
    return correctedMultiplicities;
  }

  template <typename TTrack>
  bool isPVContributorSelected(const TTrack& track)
  {
    return !cfgRequirePVContributor || track.isPVContributor();
  }

  template <typename TTrack>
  bool isTrackSelected(const TTrack& track, bool checkTrackBitMask = false)
  {
    if (!isPVContributorSelected(track)) {
      return false;
    }
    const float maxDCAxy = getMaxDCAxy(track.pt());
    if (std::abs(track.dcaXY()) > maxDCAxy || std::abs(track.dcaZ()) > dcazmax) {
      return false;
    }
    if (checkTrackBitMask) {
      const auto mask = static_cast<uint8_t>(cfgMultiplicityTrackBitMask.value);
      if (mask != 0 && (getTrackType(track) & mask) != mask) {
        return false;
      }
    }
    return true;
  }

  // This process must run before the collision processes below.
  void processDataframeSeed(aod::Origins const& origins)
  {
    if (!cfgMultiplicityPoisson) {
      return;
    }
    if (origins.size() == 0) {
      LOGF(fatal, "Cannot seed Poisson multiplicity sampling without a dataframe ID");
      return;
    }
    const uint64_t dataframeId = origins.iteratorAt(0).dataframeID();
    std::seed_seq seed{cfgMultiplicityPoissonSeed.value, static_cast<uint32_t>(dataframeId),
                       static_cast<uint32_t>(dataframeId >> std::numeric_limits<uint32_t>::digits)};
    std::array<uint32_t, 2> seedWords{};
    seed.generate(seedWords.begin(), seedWords.end());
    // Speed up seeding by creating one 64-bit seed from the dataframe information.
    const uint64_t dataframeSeed = (static_cast<uint64_t>(seedWords[0]) << std::numeric_limits<uint32_t>::digits) | seedWords[1];
    mMultiplicityGenerator.seed(dataframeSeed);
  }
  PROCESS_SWITCH(FilterCF, processDataframeSeed, "Seed Poisson multiplicity sampling for each dataframe", false);

  template <class T>
  using HasMultTables = decltype(std::declval<T&>().multNTracksPV());

  template <class T>
  using HasNMPI = decltype(std::declval<T&>().nMPI());

  /// \brief Templetized process data for a given collision and its associated tracks
  /// \param collision The collision object containing information about the collision
  /// \param tracks The collection of tracks associated with the collision
  template <typename C1, typename T1>
  void processDataT(const C1& collision, const T1& tracks)
  {
    if (cfgVerbosity > 0) {
      LOGF(info, "processData: Tracks for collision: %d | Vertex: %.1f (%d) | INT7: %d | Multiplicity: %.1f", tracks.size(), collision.posZ(), collision.flags(), collision.sel7(), collision.multiplicity());
    }

    if (!keepCollision(collision)) {
      return;
    }

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    outputCollisions(bc.runNumber(), collision.posZ(), collision.multiplicity(), bc.timestamp());
    if (!cfgEfficiencyMultiplicity.value.empty()) {
      const auto correctedMultiplicities = getCorrectedMultiplicities(collision, tracks, bc.timestamp());
      outputCollisionsExtra(correctedMultiplicities.sumOfWeights);
      if (correctedMultiplicities.poisson.has_value()) {
        outputCollisionsPoisson(correctedMultiplicities.poisson.value());
      }
    }

    if constexpr (std::experimental::is_detected<HasMultTables, C1>::value) {
      multiplicities.clear();
      if (cfgEstimatorBitMask & aod::cfmultset::CentFT0C) {
        multiplicities.push_back(collision.centFT0C());
      }
      if (cfgEstimatorBitMask & aod::cfmultset::MultFV0A) {
        multiplicities.push_back(collision.multFV0A());
      }
      if (cfgEstimatorBitMask & aod::cfmultset::MultNTracksPV) {
        multiplicities.push_back(collision.multNTracksPV());
      }
      if (cfgEstimatorBitMask & aod::cfmultset::MultNTracksGlobal) {
        multiplicities.push_back(collision.multNTracksGlobal());
      }
      if (cfgEstimatorBitMask & aod::cfmultset::CentFT0M) {
        multiplicities.push_back(collision.centFT0M());
      }
      outputMultSets(multiplicities);
    }

    if (cfgTransientTables) {
      outputCollRefs(collision.globalIndex());
    }
    for (const auto& track : tracks) {
      if (!isTrackSelected(track)) {
        continue;
      }

      outputTracks(outputCollisions.lastIndex(), track.pt(), track.eta(), track.phi(), track.sign(), getTrackType(track));
      if (cfgTransientTables) {
        outputTrackRefs(collision.globalIndex(), track.globalIndex());
      }

      yields->Fill(collision.multiplicity(), track.pt(), track.eta());
      etaphi->Fill(collision.multiplicity(), track.eta(), track.phi());
    }
  }

  void processData(soa::Filtered<soa::Join<aod::Collisions, aod::EvSels, aod::CFMultiplicities>>::iterator const& collision, aod::BCsWithTimestamps const&, soa::Filtered<soa::Join<aod::Tracks, aod::TracksExtra, aod::TrackSelection, aod::TracksDCA>> const& tracks)
  {
    processDataT(collision, tracks);
  }
  PROCESS_SWITCH(FilterCF, processData, "Process data", true);

  void processDataPid(soa::Filtered<soa::Join<aod::Collisions, aod::EvSels, aod::CFMultiplicities>>::iterator const& collision, aod::BCsWithTimestamps const&, soa::Filtered<soa::Join<aod::Tracks, aod::TracksExtra, aod::TrackSelection, aod::pidTPCPr, aod::pidTOFPr, aod::TracksDCA>> const& tracks)
  {
    processDataT(collision, tracks);
  }
  PROCESS_SWITCH(FilterCF, processDataPid, "Process data with PID", false);

  void processDataMults(soa::Filtered<soa::Join<aod::Collisions, aod::EvSels, aod::CFMultiplicities, aod::CentFT0Ms, aod::CentFT0Cs, aod::PVMults, aod::FV0Mults, aod::MultsGlobal>>::iterator const& collision, aod::BCsWithTimestamps const&, soa::Filtered<soa::Join<aod::Tracks, aod::TracksExtra, aod::TrackSelection, aod::TracksDCA>> const& tracks)
  {
    processDataT(collision, tracks);
  }
  PROCESS_SWITCH(FilterCF, processDataMults, "Process data with multiplicity sets", false);

  void processTrackQA(soa::Filtered<soa::Join<aod::Collisions, aod::EvSels, aod::CFMultiplicities>>::iterator const& collision, aod::BCsWithTimestamps const&, soa::Filtered<soa::Join<aod::Tracks, aod::TracksExtra, aod::TrackSelection, aod::TracksDCA>> const& tracks)
  {
    if (!keepCollision(collision)) {
      return;
    }
    registrytrackQA.fill(HIST("zvtx"), collision.posZ());
    for (const auto& track : tracks) {
      if (!track.isGlobalTrack()) {
        continue; // trackQA for global tracks only
      }
      if (!isTrackSelected(track)) {
        continue;
      }
      registrytrackQA.fill(HIST("eta"), track.eta());
      registrytrackQA.fill(HIST("pT"), track.pt());
      registrytrackQA.fill(HIST("ptdcaxy"), track.pt(), track.dcaXY());
      registrytrackQA.fill(HIST("ptdcaz"), track.pt(), track.dcaZ());
      registrytrackQA.fill(HIST("tpcxrows"), track.tpcNClsCrossedRows());
      registrytrackQA.fill(HIST("tpcnclst"), track.tpcNClsFound());
      registrytrackQA.fill(HIST("itsnclst"), track.itsNCls());
      if (track.tpcNClsFound() > 0) {
        registrytrackQA.fill(HIST("chi2tpc"), track.tpcChi2NCl());
      }
      if (track.itsNCls() > 0) {
        registrytrackQA.fill(HIST("chi2its"), track.itsChi2NCl());
      }
    }
  }
  PROCESS_SWITCH(FilterCF, processTrackQA, "Process track QA", false);

  /// \brief Process MC data for a given set of MC collisions and associated particles and tracks
  /// \param mcCollisions The collection of MC collisions
  /// \param allParticles The collection of all MC particles
  /// \param allCollisions The collection of all collisions, joined with MC collision labels and
  ///                      event selections
  /// \param tracks The collection of tracks, filtered by selection criteria
  /// \param bcs The collection of bunch crossings with timestamps
  template <typename MCs, typename C1, typename T1>
  void processMCT(MCs const& mcCollisions, aod::McParticles const& allParticles,
                  C1 const& allCollisions,
                  T1 const& tracks,
                  aod::BCsWithTimestamps const&)
  {
    mcReconstructedCache.reserve(allParticles.size());
    mcParticleLabelsCache.reserve(allParticles.size());
    mcReconstructedCache.clear();
    mcParticleLabelsCache.clear();
    for (int i = 0; i < allParticles.size(); i++) {
      mcReconstructedCache.push_back(false);
      mcParticleLabelsCache.push_back(-1);
    }

    std::vector<int64_t> bestRecoCollisionIndices(mcCollisions.size(), -1);
    std::vector<int> bestRecoCollisionNContrib(mcCollisions.size(), -1);

    // PASS 1 on collisions: check which particles are kept
    for (const auto& collision : allCollisions) {
      auto groupedTracks = tracks.sliceBy(perCollision, collision.globalIndex());
      if (cfgVerbosity > 0) {
        LOGF(info, "processMC:   Tracks for collision %d: %d | Vertex: %.1f (%d) | INT7: %d", collision.globalIndex(), groupedTracks.size(), collision.posZ(), collision.flags(), collision.sel7());
      }

      if (!keepCollision(collision)) {
        continue;
      }

      const auto mcCollisionId = collision.mcCollisionId();
      if (mcCollisionId >= 0 && mcCollisionId < static_cast<int64_t>(bestRecoCollisionIndices.size()) && collision.numContrib() > bestRecoCollisionNContrib[mcCollisionId]) {
        bestRecoCollisionNContrib[mcCollisionId] = collision.numContrib();
        bestRecoCollisionIndices[mcCollisionId] = collision.globalIndex();
      }

      for (const auto& track : groupedTracks) {
        if (!isPVContributorSelected(track)) {
          continue;
        }
        if (track.has_mcParticle()) {
          mcReconstructedCache[track.mcParticleId()] = true;
        }
      }
    }

    for (const auto& mcCollision : mcCollisions) {
      auto particles = allParticles.sliceBy(perMcCollision, mcCollision.globalIndex());

      if (cfgVerbosity > 0) {
        LOGF(info, "processMC: Particles for MC collision %d: %d | Vertex: %.1f", mcCollision.globalIndex(), particles.size(), mcCollision.posZ());
      }

      // Store selected MC particles and MC collisions
      int multiplicity = 0;
      for (const auto& particle : particles) {
        int8_t sign = 0;
        TParticlePDG* pdgparticle = pdg->GetParticle(particle.pdgCode());
        if (pdgparticle != nullptr) {
          sign = (pdgparticle->Charge() > 0) ? 1 : ((pdgparticle->Charge() < 0) ? -1 : 0);
        }

        bool special = !cfgMcSpecialPDGs->empty() && std::find(cfgMcSpecialPDGs->begin(), cfgMcSpecialPDGs->end(), particle.pdgCode()) != cfgMcSpecialPDGs->end();
        bool primary = particle.isPhysicalPrimary() && sign != 0 && std::abs(particle.eta()) < cfgCutMCEta && particle.pt() > cfgCutMCPt;
        if (primary) {
          multiplicity++;
        }
        if (mcReconstructedCache[particle.globalIndex()] || primary || special) {
          // keep particle

          // use highest bit to flag if it is reconstructed
          uint8_t flags = particle.flags() & ~aod::cfmcparticle::kReconstructed; // clear bit in case of clashes in the future
          if (mcReconstructedCache[particle.globalIndex()]) {
            flags |= aod::cfmcparticle::kReconstructed;
          }

          // NOTE using "outputMcCollisions.lastIndex()+1" here to allow filling of outputMcCollisions *after* the loop
          outputMcParticles(outputMcCollisions.lastIndex() + 1, truncateFloatFraction(particle.pt(), kFloatPrecision), truncateFloatFraction(particle.eta(), kFloatPrecision),
                            truncateFloatFraction(particle.phi(), kFloatPrecision), sign, particle.pdgCode(), flags);
          if (cfgTransientTables) {
            outputMcParticleRefs(outputMcCollisions.lastIndex() + 1, particle.globalIndex());
          }

          // relabeling array
          mcParticleLabelsCache[particle.globalIndex()] = outputMcParticles.lastIndex();
        }
      }
      outputMcCollisions(mcCollision.posZ(), multiplicity);
      if constexpr (std::experimental::is_detected<HasNMPI, typename MCs::iterator>::value) {
        outputMcCollisionExtras(mcCollision.nMPI());
      }
    }

    // PASS 2 on collisions: store collisions and tracks
    for (const auto& collision : allCollisions) {
      auto groupedTracks = tracks.sliceBy(perCollision, collision.globalIndex());
      if (cfgVerbosity > 0) {
        LOGF(info, "processMC:   Tracks for collision %d: %d | Vertex: %.1f (%d) | INT7: %d", collision.globalIndex(), groupedTracks.size(), collision.posZ(), collision.flags(), collision.sel7());
      }

      if (!keepCollision(collision)) {
        continue;
      }

      auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
      // NOTE works only when we store all MC collisions (as we do here)
      outputCollisions(bc.runNumber(), collision.posZ(), collision.multiplicity(), bc.timestamp());
      if (!cfgEfficiencyMultiplicity.value.empty()) {
        const auto correctedMultiplicities = getCorrectedMultiplicities(collision, groupedTracks, bc.timestamp());
        outputCollisionsExtra(correctedMultiplicities.sumOfWeights);
        if (correctedMultiplicities.poisson.has_value()) {
          outputCollisionsPoisson(correctedMultiplicities.poisson.value());
        }
      }

      const auto mcCollisionId = collision.mcCollisionId();
      const bool bestRecoCollision = mcCollisionId >= 0 && mcCollisionId < static_cast<int64_t>(bestRecoCollisionIndices.size()) && bestRecoCollisionIndices[mcCollisionId] == collision.globalIndex();
      outputMcCollisionLabels(mcCollisionId, bestRecoCollision);

      if constexpr (std::experimental::is_detected<HasMultTables, C1>::value) {
        multiplicities.clear();
        if (cfgEstimatorBitMask & aod::cfmultset::CentFT0C) {
          multiplicities.push_back(collision.centFT0C());
        }
        if (cfgEstimatorBitMask & aod::cfmultset::MultFV0A) {
          multiplicities.push_back(collision.multFV0A());
        }
        if (cfgEstimatorBitMask & aod::cfmultset::MultNTracksPV) {
          multiplicities.push_back(collision.multNTracksPV());
        }
        if (cfgEstimatorBitMask & aod::cfmultset::MultNTracksGlobal) {
          multiplicities.push_back(collision.multNTracksGlobal());
        }
        if (cfgEstimatorBitMask & aod::cfmultset::CentFT0M) {
          multiplicities.push_back(collision.centFT0M());
        }
        outputMultSets(multiplicities);
      }

      if (cfgTransientTables) {
        outputCollRefs(collision.globalIndex());
      }

      for (const auto& track : groupedTracks) {
        if (!isPVContributorSelected(track)) {
          continue;
        }
        int mcParticleId = track.mcParticleId();
        if (mcParticleId >= 0) {
          mcParticleId = mcParticleLabelsCache[track.mcParticleId()];
          if (mcParticleId < 0) {
            LOGP(fatal, "processMC:     Track {} is referring to a MC particle which we do not store {} {} (reco flag {})", track.index(), track.mcParticleId(), mcParticleId, static_cast<bool>(mcReconstructedCache[track.mcParticleId()]));
          }
        }
        outputTracks(outputCollisions.lastIndex(), truncateFloatFraction(track.pt()), truncateFloatFraction(track.eta()), truncateFloatFraction(track.phi()), track.sign(), getTrackType(track));
        outputTrackLabels(mcParticleId);
        if (cfgTransientTables) {
          outputTrackRefs(collision.globalIndex(), track.globalIndex());
        }

        yields->Fill(collision.multiplicity(), track.pt(), track.eta());
        etaphi->Fill(collision.multiplicity(), track.eta(), track.phi());
      }
    }
  }

  // NOTE not filtering collisions here because in that case there can be tracks referring to MC particles which are not part of the selected MC collisions
  Preslice<aod::McParticles> perMcCollision = aod::mcparticle::mcCollisionId;
  Preslice<aod::Tracks> perCollision = aod::track::collisionId;
  using McCollisionsWithHepMC = soa::Join<aod::McCollisions, aod::HepMCXSections>;
  void processMC(aod::McCollisions const& mcCollisions, aod::McParticles const& allParticles,
                 soa::Join<aod::McCollisionLabels, aod::Collisions, aod::EvSels, aod::CFMultiplicities> const& allCollisions,
                 soa::Filtered<soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::McTrackLabels, aod::TrackSelection>> const& tracks,
                 aod::BCsWithTimestamps const& bcs)
  {
    processMCT(mcCollisions, allParticles, allCollisions, tracks, bcs);
  }
  PROCESS_SWITCH(FilterCF, processMC, "Process MC", false);

  void processMCWithHepMC(McCollisionsWithHepMC const& mcCollisions, aod::McParticles const& allParticles,
                          soa::Join<aod::McCollisionLabels, aod::Collisions, aod::EvSels, aod::CFMultiplicities> const& allCollisions,
                          soa::Filtered<soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::McTrackLabels, aod::TrackSelection>> const& tracks,
                          aod::BCsWithTimestamps const& bcs)
  {
    processMCT(mcCollisions, allParticles, allCollisions, tracks, bcs);
  }
  PROCESS_SWITCH(FilterCF, processMCWithHepMC, "Process MC with HepMC cross-section (nMPI)", false);

  // NOTE not filtering collisions here because in that case there can be tracks referring to MC particles which are not part of the selected MC collisions
  void processMCPid(aod::McCollisions const& mcCollisions, aod::McParticles const& allParticles,
                    soa::Join<aod::McCollisionLabels, aod::Collisions, aod::EvSels, aod::CFMultiplicities> const& allCollisions,
                    soa::Filtered<soa::Join<aod::Tracks, aod::TracksExtra, aod::McTrackLabels, aod::TrackSelection, aod::pidTPCPr, aod::pidTOFPr, aod::TracksDCA>> const& tracks,
                    aod::BCsWithTimestamps const& bcs)
  {
    processMCT(mcCollisions, allParticles, allCollisions, tracks, bcs);
  }
  PROCESS_SWITCH(FilterCF, processMCPid, "Process MC with PID", false);

  void processMCPidWithHepMC(McCollisionsWithHepMC const& mcCollisions, aod::McParticles const& allParticles,
                             soa::Join<aod::McCollisionLabels, aod::Collisions, aod::EvSels, aod::CFMultiplicities> const& allCollisions,
                             soa::Filtered<soa::Join<aod::Tracks, aod::TracksExtra, aod::McTrackLabels, aod::TrackSelection, aod::pidTPCPr, aod::pidTOFPr, aod::TracksDCA>> const& tracks,
                             aod::BCsWithTimestamps const& bcs)
  {
    processMCT(mcCollisions, allParticles, allCollisions, tracks, bcs);
  }
  PROCESS_SWITCH(FilterCF, processMCPidWithHepMC, "Process MC with PID and HepMC cross-section (nMPI)", false);

  void processMCMults(aod::McCollisions const& mcCollisions, aod::McParticles const& allParticles,
                      soa::Join<aod::McCollisionLabels, aod::Collisions, aod::EvSels, aod::CFMultiplicities, aod::CentFT0Cs, aod::PVMults, aod::FV0Mults, aod::MultsGlobal> const& allCollisions,
                      soa::Filtered<soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::McTrackLabels, aod::TrackSelection>> const& tracks,
                      aod::BCsWithTimestamps const& bcs)
  {
    processMCT(mcCollisions, allParticles, allCollisions, tracks, bcs);
  }

  PROCESS_SWITCH(FilterCF, processMCMults, "Process MC with multiplicity sets", false);

  void processMCMultsWithHepMC(McCollisionsWithHepMC const& mcCollisions, aod::McParticles const& allParticles,
                               soa::Join<aod::McCollisionLabels, aod::Collisions, aod::EvSels, aod::CFMultiplicities, aod::CentFT0Cs, aod::PVMults, aod::FV0Mults, aod::MultsGlobal> const& allCollisions,
                               soa::Filtered<soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::McTrackLabels, aod::TrackSelection>> const& tracks,
                               aod::BCsWithTimestamps const& bcs)
  {
    processMCT(mcCollisions, allParticles, allCollisions, tracks, bcs);
  }
  PROCESS_SWITCH(FilterCF, processMCMultsWithHepMC, "Process MC with multiplicity sets and HepMC cross-section (nMPI)", false);

  /// \brief Templated MCGen processing; stores nMPI only when the MC collision carries the HepMC cross-section table
  template <typename TMC>
  void processMCGenT(const TMC& mcCollision, aod::McParticles const& particles)
  {
    float multiplicity = 0.0f;
    for (const auto& particle : particles) {
      if (!particle.isPhysicalPrimary() || std::abs(particle.eta()) > cfgCutMCEta || particle.pt() < cfgCutMCPt) {
        continue;
      }
      int8_t sign = 0;
      if (TParticlePDG* pdgparticle = pdg->GetParticle(particle.pdgCode())) {
        sign = static_cast<int>(pdgparticle->Charge());
        if (sign != 0) {
          multiplicity += 1.0f;
        }
      }
      outputMcParticles(outputMcCollisions.lastIndex() + 1, truncateFloatFraction(particle.pt(), kFloatPrecision),
                        truncateFloatFraction(particle.eta(), kFloatPrecision),
                        truncateFloatFraction(particle.phi(), kFloatPrecision),
                        sign, particle.pdgCode(), particle.flags());
    }
    outputMcCollisions(mcCollision.posZ(), multiplicity);
    if constexpr (std::experimental::is_detected<HasNMPI, TMC>::value) {
      outputMcCollisionExtras(mcCollision.nMPI());
    }
  }

  void processMCGen(aod::McCollisions::iterator const& mcCollision, aod::McParticles const& particles)
  {
    processMCGenT(mcCollision, particles);
  }
  PROCESS_SWITCH(FilterCF, processMCGen, "Process MCGen", false);

  void processMCGenWithHepMC(McCollisionsWithHepMC::iterator const& mcCollision, aod::McParticles const& particles)
  {
    processMCGenT(mcCollision, particles);
  }
  PROCESS_SWITCH(FilterCF, processMCGenWithHepMC, "Process MCGen with HepMC cross-section (nMPI)", false);
};

struct MultiplicitySelector {
  Produces<aod::CFMultiplicities> output;

  O2_DEFINE_CONFIGURABLE(cfgCutPt, float, 0.5f, "Minimal pT for tracks");
  O2_DEFINE_CONFIGURABLE(cfgCutEta, float, 0.8f, "Eta range for tracks");

  Filter trackFilter = (nabs(aod::track::eta) < cfgCutEta) && (aod::track::pt > cfgCutPt);
  Filter trackSelection = (requireGlobalTrackInFilter()) || (aod::track::isGlobalTrackSDD == static_cast<uint8_t>(true));

  void init(InitContext&)
  {
    int enabledFunctions = 0;
    if (doprocessRun2V0M) {
      enabledFunctions++;
    }
    if (doprocessTracks) {
      enabledFunctions++;
    }
    if (doprocessFT0M) {
      enabledFunctions++;
    }
    if (doprocessFT0C) {
      enabledFunctions++;
    }
    if (doprocessFT0CVariant1) {
      enabledFunctions++;
    }
    if (doprocessFT0CVariant2) {
      enabledFunctions++;
    }
    if (doprocessFT0A) {
      enabledFunctions++;
    }
    if (doprocessCentNGlobal) {
      enabledFunctions++;
    }
    if (doprocessMCGen) {
      enabledFunctions++;
    }

    if (enabledFunctions != 1) {
      LOGP(fatal, "{} multiplicity selectors enabled but we need exactly 1.", enabledFunctions);
    }
  }

  void processTracks(aod::Collision const&, soa::Filtered<soa::Join<aod::Tracks, aod::TrackSelection>> const& tracks)
  {
    output(tracks.size());
  }
  PROCESS_SWITCH(MultiplicitySelector, processTracks, "Select track count as multiplicity", false);

  void processFT0M(aod::CentFT0Ms const& centralities)
  {
    for (const auto& c : centralities) {
      output(c.centFT0M());
    }
  }
  PROCESS_SWITCH(MultiplicitySelector, processFT0M, "Select FT0M centrality as multiplicity", false);

  void processFT0C(aod::CentFT0Cs const& centralities)
  {
    for (const auto& c : centralities) {
      output(c.centFT0C());
    }
  }
  PROCESS_SWITCH(MultiplicitySelector, processFT0C, "Select FT0C centrality as multiplicity", false);

  void processFT0CVariant1(aod::CentFT0CVariant1s const& centralities)
  {
    for (const auto& c : centralities) {
      output(c.centFT0CVariant1());
    }
  }
  PROCESS_SWITCH(MultiplicitySelector, processFT0CVariant1, "Select FT0CVariant1 centrality as multiplicity", false);

  void processFT0CVariant2(aod::CentFT0CVariant2s const& centralities)
  {
    for (const auto& c : centralities) {
      output(c.centFT0CVariant2());
    }
  }
  PROCESS_SWITCH(MultiplicitySelector, processFT0CVariant2, "Select FT0CVariant2 centrality as multiplicity", false);

  void processFT0A(aod::CentFT0As const& centralities)
  {
    for (const auto& c : centralities) {
      output(c.centFT0A());
    }
  }
  PROCESS_SWITCH(MultiplicitySelector, processFT0A, "Select FT0A centrality as multiplicity", false);

  void processCentNGlobal(aod::CentNGlobals const& centralities)
  {
    for (const auto& c : centralities) {
      output(c.centNGlobal());
    }
  }
  PROCESS_SWITCH(MultiplicitySelector, processCentNGlobal, "Select CentNGlobal centrality as multiplicity", false);

  void processRun2V0M(aod::CentRun2V0Ms const& centralities)
  {
    for (const auto& c : centralities) {
      output(c.centRun2V0M());
    }
  }
  PROCESS_SWITCH(MultiplicitySelector, processRun2V0M, "Select V0M centrality as multiplicity", true);

  void processMCGen(aod::McCollision const&, aod::McParticles const& particles)
  {
    output(particles.size());
  }
  PROCESS_SWITCH(MultiplicitySelector, processMCGen, "Select MC particle count as multiplicity", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<FilterCF>(cfgc),
    adaptAnalysisTask<MultiplicitySelector>(cfgc)};
}
