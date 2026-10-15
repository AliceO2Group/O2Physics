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

#include "PWGLF/DataModel/LFDoubleOmegaTables.h"
#include "PWGLF/DataModel/LFDoubleOmegaTrackTables.h"
#include "PWGLF/DataModel/LFStrangenessTables.h"
#include "PWGLF/Utils/doubleOmegaBuilderHelper.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/Core/RecoDecay.h"
#include "Common/Core/Zorro.h"
#include "Common/Core/ZorroSummary.h"
#include "Common/Core/trackUtilities.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <DataFormatsParameters/GRPMagField.h>
#include <DetectorsBase/MatLayerCylSet.h>
#include <DetectorsBase/Propagator.h>
#include <Framework/ASoAHelpers.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/BinningPolicy.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <TPDGCode.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <functional>
#include <iterator>
#include <optional>
#include <random>
#include <ratio>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::pwglf::doubleomega;

using CollisionsTable = soa::Join<aod::Collisions, aod::EvSels, aod::MultZeqs, aod::FT0Mults>;
using Collisions = CollisionsTable::iterator;
using CollisionsMC = soa::Join<aod::Collisions, aod::EvSels, aod::MultZeqs, aod::FT0Mults, aod::McCollisionLabels>;
using FullCascades = aod::CascDataExt;
// Innermost-update tracks: DCAs to the PV are recomputed in this task by propagation,
// so neither the propagated tracks nor TracksDCA are needed.
using TracksFull = soa::Join<aod::TracksIU, aod::TracksExtra, aod::TracksCovIU, aod::pidTPCPi, aod::pidTPCPr, aod::pidTPCKa, aod::pidTOFKa>;
using TracksFullMC = soa::Join<aod::TracksIU, aod::TracksExtra, aod::TracksCovIU, aod::pidTPCPi, aod::pidTPCPr, aod::pidTPCKa, aod::pidTOFKa, aod::McTrackLabels>;

struct DoubleOmegaMCInfo {
  int64_t motherId = -1;
  float pt = -999.f;
  float eta = -999.f;
  float phi = -999.f;
  float decayLength = -999.f;
  int pdgCode = 0;
  // Generated vertices: double-Omega production point (primary vertex), double-Omega
  // decay point, and Omega decay point.
  std::array<float, 3> genProductionVertex{-999.f, -999.f, -999.f};
  std::array<float, 3> genDecayVertex{-999.f, -999.f, -999.f};
  std::array<float, 3> genOmegaDecayVertex{-999.f, -999.f, -999.f};
  int8_t sign = 0;
};

// Same-event double-Omega candidate used as a seed of the candidate-level event mixing. Seeds are
// kept in a pool across dataframes, so they store copies of their daughters, with the collision and
// track indices made unique across dataframes (see uniqueIndex).
struct MixingSeed {
  int64_t collisionId = -1;
  std::array<float, 3> primaryVertex{};
  int runNumber = 0;
  float bz = 0.f;
  BuiltOmegaCandidate omega;
  BuiltLambdaCandidate lambda;
  BuiltKaonCandidate kaon;
};

struct BuiltKaonCandidate {
  o2::track::TrackParCov track;
  int64_t trackId = -1;
  int8_t sign = 0;
  float tpcNSigma = -999.f; // -999 when TPC is unavailable.
  float tofNSigma = -999.f; // -999 when TOF is unavailable.
  uint32_t detectorMap = 0;
};

// Omega, Lambda and kaon candidates of one collision, built once and paired afterwards.
// Lambdas and kaons are stored per charge of the Omega they can be paired with (see chargeIndex).
struct CollisionCandidates {
  std::array<float, 3> primaryVertex{};
  std::vector<BuiltOmegaCandidate> omegas;
  std::array<std::vector<BuiltLambdaCandidate>, 2> lambdas;
  std::array<std::vector<BuiltKaonCandidate>, 2> kaons;
};

// Same-event double-Omega candidate used as a seed of the candidate-level event mixing. Seeds are
// kept in a pool across dataframes, so they store copies of their daughters, with the collision and
// track indices made unique across dataframes (see uniqueIndex).
struct MixingSeed {
  int64_t collisionId = -1;
  std::array<float, 3> primaryVertex{};
  float bz = 0.f;
  BuiltOmegaCandidate omega;
  BuiltLambdaCandidate lambda;
  BuiltKaonCandidate kaon;
};

struct doubleOmegaTreeCreator {
  Produces<aod::DoubleOmegaTable> doubleOmegaTable;
  Produces<aod::DoubleOmegaTableMC> doubleOmegaTableMC;
  Produces<aod::DoubleOmegaMixedTable> doubleOmegaMixedTable;
  Produces<aod::DOmegaPrefilter> dOmegaPrefilter;
  Service<o2::ccdb::BasicCCDBManager> ccdb{};

  static constexpr int kDoubleOmegaPdg = 1060020020;
  static constexpr int kTwoOmegasPdg = 33343334;
  enum FindabilityStep : uint8_t {
    kAllGenerated,
    kOmegaLambdaKaon,
    kTwoLambdasTwoKaons,
    kFinalState,
    kFindable,
    kFindableSelectedTracks,
    kFindableCascadeAndV0,
    kFindableCascadeAndV0SelectedTracks,
    kFindableSkimCascadeAndV0, // processFindableTracksWithSkim: in DOmegaCascades + DOmegaV0s (tracks selected by the track BDT)
    kNFindabilitySteps
  };
  // MC/hFindableTrackCategories, MC/hFindableCandidateCategories (processFindableTracks*).
  // The exclusive categories are ordered by increasing information, used for the candidates (lowest of the daughters):
  // TPC only < ITS only < TPC + TOF < TPC + ITS < TPC + ITS + TOF. kCatNonTpcOnly and kCatAll are summary bins.
  enum FindableTrackCategory : uint8_t {
    kCatTpcOnly = 0,
    kCatItsOnly,
    kCatTpcTof,
    kCatTpcIts,
    kCatTpcItsTof,
    kCatNonTpcOnly,
    kCatAll,
    kNFindableTrackCategories
  };
  static constexpr std::array<const char*, kNFindableTrackCategories> FindableTrackCategoryLabels{
    "TPC only", "ITS only", "TPC + TOF", "TPC + ITS", "TPC + ITS + TOF", "Non TPC only", "All"};
  // Origin of the daughter tracks, in the order of daughterTrackIds in runFindableTracks
  enum FindableDaughter : uint8_t {
    kDauOmegaKaon = 0,  // K from Omega
    kDauOmegaLambdaPr,  // p from Lambda from Omega
    kDauOmegaLambdaPi,  // pi from Lambda from Omega
    kDauDirectLambdaPr, // p from direct Lambda
    kDauDirectLambdaPi, // pi from direct Lambda
    kDauDirectKaon,     // direct K
    kNFindableDaughters
  };
  static constexpr std::array<const char*, kNFindableDaughters> FindableDaughterLabels{
    "K(#leftarrow #Omega)", "p(#leftarrow #Lambda #leftarrow #Omega)", "#pi(#leftarrow #Lambda #leftarrow #Omega)",
    "p(#leftarrow #Lambda)", "#pi(#leftarrow #Lambda)", "K"};
  using DaughterTrackIds = std::array<int, kNFindableDaughters>; // Track index per FindableDaughter slot, -1 if none
  // MC/hDoubleOmegaCandidates (processMC, processMCFromSkim)
  enum CandidateCount : uint8_t {
    kCountInputV0s = 0,
    kCountInputCascades,
    kCountOmegas,
    kCountLambdas,
    kCountKaons,
    kCountDoubleOmegas,
    kCountTrue,
    kCountTwoOmegas,
    kCountTwoOmegasStored,
    kCountBackground,
    kCountBackgroundStored,
    kCountBackgroundSeveralDoubleOmegas, // daughters from two or more double Omegas: removed from the background
    kNCandidateCounts
  };
  enum MixingType : uint8_t {
    kSameEvent = 0,
    kMixedOmega,  // Lambda and kaon from the same collision, Omega from another one
    kMixedLambda, // Omega and kaon from the same collision, Lambda from another one
    kMixedKaon,   // Omega and Lambda from the same collision, kaon from another one
    kMixedAll,    // Omega, Lambda and kaon from three different collisions
    kNMixingTypes
  };
  std::vector<int64_t> reconstructedDoubleOmegaIds;

  Preslice<TracksFullMC> tracksPerCollision = aod::track::collisionId;
  Preslice<aod::Cascades> rawCascadesPerCollision = aod::cascade::collisionId;
  Preslice<aod::V0s> rawV0sPerCollision = aod::v0::collisionId;
  Preslice<aod::DOmegaCascades> skimCascadesPerCollision = aod::domegacascade::collisionId;
  Preslice<aod::DOmegaV0s> skimV0sPerCollision = aod::domegav0::collisionId;
  Preslice<aod::DOmegaCascadesWithMl> skimCascadesMlPerCollision = aod::domegacascade::collisionId;
  Preslice<aod::DOmegaV0sWithMl> skimV0sMlPerCollision = aod::domegav0::collisionId;
  Preslice<aod::DOmegaTracks> derivedTracksPerCollision = aod::domega::dOmegaCollId;
  Preslice<aod::DOmegaOmegas> derivedOmegasPerCollision = aod::domega::dOmegaCollId;
  Preslice<aod::DOmegaLambdas> derivedLambdasPerCollision = aod::domega::dOmegaCollId;

  int mRunNumber = 0;
  float mBz = 0.f;
  DoubleOmegaBuilderHelper helper;
  DoubleOmegaBuilderHelper skimHelper; // processMCFromSkim: V0s and cascades of the skim, without the track selections (skimOpts)
  std::mt19937 mRandom{std::random_device{}()};
  std::uniform_real_distribution<float> mUniform{0.f, 1.f};

  Zorro zorro;
  OutputObj<ZorroSummary> zorroSummary{"zorroSummary"};

  Configurable<bool> cfgSkimmedProcessing{"cfgSkimmedProcessing", false, "Skimmed dataset processing"};
  Configurable<bool> cfgApplyEventSelection{"cfgApplyEventSelection", true, "Apply the standard collision event selection"};
  Configurable<std::string> ccdburl{"ccdb-url", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
  Configurable<int> cfgMaterialCorrection{"cfgMaterialCorrection", static_cast<int>(o2::base::Propagator::MatCorrType::USEMatCorrLUT), "Material correction for the raw V0/cascade fits"};

  ConfigurableAxis zVtxAxis{"zVtxBins", {100, -20.f, 20.f}, "Binning for the vertex z in cm"};
  ConfigurableAxis massOmegaAxis{"massOmegaAxis", {400, o2::constants::physics::MassOmegaMinus - 0.05f, o2::constants::physics::MassOmegaMinus + 0.05f}, "binning for the Omega invariant-mass"};
  ConfigurableAxis massXiAxis{"massXiAxis", {400, o2::constants::physics::MassXiMinus - 0.05f, o2::constants::physics::MassXiMinus + 0.05f}, "binning for the Xi invariant-mass"};
  ConfigurableAxis massLambdaAxis{"massLambdaAxis", {400, o2::constants::physics::MassLambda0 - 0.05f, o2::constants::physics::MassLambda0 + 0.05f}, "binning for the Lambda invariant-mass"};
  ConfigurableAxis momAxis{"momAxisFine", {5.e2, 0.f, 5.f}, "momentum axis binning"};
  ConfigurableAxis doubleOmegaPtAxis{"doubleOmegaPtAxis", {100, 0.f, 10.f}, "binning for the generated double-Omega pT (MC/hFindable*Categories, MC/hFindable*Composition)"};
  ConfigurableAxis massDoubleOmegaAxis{"massDoubleOmegaAxis", {200, 3.2f, 3.6f}, "binning for the double-Omega invariant-mass (MC/hMassDoubleOmega)"};

  Configurable<float> zVtxMax{"zVtxMax", 10.0f, "maximum z position of the primary vertex"};
  Configurable<float> etaMax{"etaMax", 0.9f, "maximum eta"};
  Configurable<float> cascPtMin{"cascPtMin", 1.f, "minimum (anti)cascade pT (GeV/c)"};
  Configurable<float> cascPtMax{"cascPtMax", 5.f, "maximum (anti)cascade pT (GeV/c)"};

  Configurable<int> trackTypes{"trackTypes", DefaultTrackTypes, "Bitmask of the accepted track types: 1 ITS-TPC, 2 TPC-TOF without ITS, 4 TPC only (no ITS, no TOF), 8 ITS only; the ITS (TPC) quality cuts and the TPC PID apply only to the tracks with ITS (TPC)"};
  Configurable<float> minNCrossedRows{"minNCrossedRows", 100, "Minimum number of crossed TPC rows"};
  Configurable<float> minNITSClus{"minNITSClus", 0., "Minimum number of ITS clusters"};
  Configurable<float> minNTPCClus{"minNTPCClus", 80, "Minimum number of TPC clusters"};
  Configurable<float> maxNSharedTPCClus{"maxNSharedTPCClus", 5, "Maximum number of shared TPC clusters"};

  Configurable<float> nSigmaTPCCut{"nSigmaTPCCut", 3.f, "Number of sigmas for the TPC PID"};
  Configurable<float> dcaBachToPV{"dcaBachToPV", 0.05f, "Minimum DCA of a cascade bachelor to the primary vertex"};
  Configurable<float> dcaKaonToPV{"dcaKaonToPV", 0.05f, "Minimum absolute transverse DCA of the direct kaon to the primary vertex"};
  Configurable<float> dcaOmegaToPV{"dcaOmegaToPV", 0.f, "Minimum absolute transverse DCA of the Omega to the primary vertex"};
  Configurable<float> dcaDirectLambdaToPV{"dcaDirectLambdaToPV", 0.f, "Minimum absolute transverse DCA of the direct Lambda to the primary vertex"};
  Configurable<float> dcaV0DauToPV{"dcaV0DauToPV", 0.05f, "Minimum DCA of Lambda daughters to the primary vertex"};
  Configurable<float> dcaV0Bach{"dcaV0Bach", 1.f, "Maximum DCA between the V0 and cascade bachelor"};
  Configurable<float> dcaLambdaDaughters{"dcaLambdaDaughters", 1.f, "Maximum DCA between Lambda daughters"};
  Configurable<float> mXiWindow{"mXiWindow", 0.02f, "Xi mass window used by the cascade compatibility mode"};
  Configurable<float> mOmegaWindow{"mOmegaWindow", 0.01f, "Omega mass window"};
  Configurable<float> mLambdaWindow{"mLambdaWindow", 0.01f, "Lambda mass window"};
  Configurable<float> maxDoubleOmegaMass{"maxDoubleOmegaMass", 3.6f, "Maximum double-Omega invariant mass (GeV/c^2)"};
  Configurable<float> minCosPAOmega{"minCosPAOmega", -1.f, "Minimum Omega cosPA relative to the double-Omega decay vertex"};
  Configurable<float> minCosPADirectLambda{"minCosPADirectLambda", -1.f, "Minimum direct-Lambda cosPA relative to the double-Omega decay vertex"};
  Configurable<float> minCosPADoubleOmega{"minCosPADoubleOmega", -1.f, "Minimum double-Omega cosPA relative to the primary vertex"};
  Configurable<float> minDoubleOmegaDecayRadius{"minDoubleOmegaDecayRadius", 1.f, "Minimum double-Omega transverse decay radius in cm"};

  struct : ConfigurableGroup {
    std::string prefix = "mixingOpts";
    Configurable<int> nMixingCollisions{"nMixingCollisions", 5, "Number of neighbouring collisions in the same bin each collision is mixed with"};
    Configurable<int> mixingTypes{"mixingTypes", 0b1111, "Bitmask of the mixed backgrounds: 1 Omega, 2 Lambda, 4 kaon from another collision, 8 all from different collisions"};
    Configurable<float> maxDeltaPVz{"maxDeltaPVz", 1.f, "Maximum difference of the primary-vertex z among the mixed collisions (cm)"};
    ConfigurableAxis binsVtxZ{"binsVtxZ", {VARIABLE_WIDTH, -10.f, -8.f, -6.f, -4.f, -2.f, 0.f, 2.f, 4.f, 6.f, 8.f, 10.f}, "Mixing bins - primary-vertex z (cm)"};
    ConfigurableAxis binsMultiplicity{"binsMultiplicity", {VARIABLE_WIDTH, 0.f, 20.f, 50.f, 100.f, 200.f, 500.f, 1.e5f}, "Mixing bins - FT0M multiplicity"};
    // Candidate-level mixing (processDerivedMixingCandidates)
    Configurable<int> nMixingCandidates{"nMixingCandidates", 10, "Number of same-event candidates from other collisions each candidate is mixed with, per (R, phi, charge) bin"};
    Configurable<int> poolDepth{"poolDepth", 50, "Number of same-event candidates kept in the mixing pool per (R, phi, charge) bin, across dataframes"};
    Configurable<int> monitoringInterval{"monitoringInterval", 50, "Log the mixing pool size, memory and timing every this many dataframes (0: never)"};
    ConfigurableAxis binsRadius{"binsRadius", {VARIABLE_WIDTH, 0.f, 0.25f, 0.5f, 1.f, 2.f, 4.f, 10.f, 40.f}, "Mixing bins - double-Omega decay radius (cm)"};
    ConfigurableAxis binsPhi{"binsPhi", {VARIABLE_WIDTH, -o2::constants::math::PI, -2.f * o2::constants::math::PI / 3.f, -o2::constants::math::PI / 3.f, 0.f, o2::constants::math::PI / 3.f, 2.f * o2::constants::math::PI / 3.f, o2::constants::math::PI}, "Mixing bins - double-Omega momentum azimuth (rad)"};
  } mixingOpts;

  // processMC and processMCFromSkim
  struct : ConfigurableGroup {
    std::string prefix = "mcOpts";
    Configurable<bool> storeSignal{"storeSignal", true, "Write the true double-Omega candidates (reconstructed and generated) to the MC table (pdgCode +-1060020020)"};
    Configurable<bool> storeTwoOmegas{"storeTwoOmegas", false, "Write the reconstructed candidates from two distinct primary Omegas to the MC table (motherId -1, pdgCode +-33343334)"};
    Configurable<bool> storeBackground{"storeBackground", false, "Also write the other reconstructed candidates not matched to a double Omega or two primary Omegas to the MC table (motherId -1, pdgCode 0), for S/B"};
    Configurable<float> fractionBackground{"fractionBackground", 1.f, "Fraction of the background candidates written with storeBackground"};
    Configurable<int> randomSeed{"randomSeed", 0, "Seed of the background downsampling (0: random)"};
  } mcOpts;

  // buildSkimCollisionCandidates: Lambda of each skim V0 (per charge hypothesis) and DCA of each selected bachelor,
  // built once per collision and shared by the cascades (std::nullopt: rejected)
  std::array<std::unordered_map<int64_t, std::optional<BuiltLambdaCandidate>>, 2> skimLambdaCache;
  std::unordered_map<int64_t, std::optional<float>> skimBachelorCache;

  // processMCFromSkim: V0s and cascades of doubleOmegaTrackIndexSkimCreator
  struct : ConfigurableGroup {
    std::string prefix = "skimOpts";
    Configurable<bool> applyTrackSelections{"applyTrackSelections", false, "Also apply the track selections (track quality, TPC PID and DCA to the PV of the V0 and cascade daughters), mimicked by the track BDT of the skim; the topological selections are always applied"};
    Configurable<float> minV0BdtScore{"minV0BdtScore", -1.e3f, "Minimum Lambda BDT score (raw, DOmegaV0Mls) of the V0s used as direct Lambdas; the Lambdas of the cascades are not selected. Use the candMlOpts.lambdaThreshold of the skim: a V0 below it is stored if a selected cascade uses it. -999: score not evaluated"};
    Configurable<float> minCascadeBdtScore{"minCascadeBdtScore", -1.e3f, "Minimum Omega BDT score (raw, DOmegaCascadeMls) of the cascades (the skim already applies candMlOpts.omegaThreshold). -999: score not evaluated"};
  } skimOpts;

  // processPrefilterMassMC
  struct : ConfigurableGroup {
    std::string prefix = "prefilterOpts";
    Configurable<float> fractionBackground{"fractionBackground", 1.f, "Fraction of the candidates not matched to a true Lambda/Omega written to DOmegaPrefilter"};
  } prefilterOpts;

  using DerivedMixingBinning = ColumnBinningPolicy<aod::collision::PosZ, aod::domega::MultFT0M>;
  static constexpr float kBzTolerance = 1.e-3f; // kG

  // Magnetic fields of two collisions: kaons can be mixed between collisions recorded with the same or
  // the opposite field (see DoubleOmegaBuilderHelper::mirrorCharge), Omegas and Lambdas only between
  // collisions recorded with the same field.
  enum class FieldRelation : uint8_t {
    kSame,
    kOpposite,
    kIncompatible
  };

  static FieldRelation fieldRelation(float bz0, float bz1)
  {
    if (std::abs(bz0 - bz1) < kBzTolerance) {
      return FieldRelation::kSame;
    }
    if (std::abs(bz0 + bz1) < kBzTolerance) {
      return FieldRelation::kOpposite;
    }
    return FieldRelation::kIncompatible;
  }

  // Effective charge of a candidate: candidates of opposite charge recorded with opposite fields have
  // the same trajectories.
  static int8_t effectiveCharge(int8_t charge, float bz)
  {
    return bz < 0.f ? static_cast<int8_t>(-charge) : charge;
  }

  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject};

  template <class Bc>
  void initCCDB(Bc const& bc)
  {
    if (mRunNumber == bc.runNumber()) {
      return;
    }
    auto* grpmag = ccdb->getForTimeStamp<o2::parameters::GRPMagField>("GLO/Config/GRPMagField", bc.timestamp());
    if (!grpmag) {
      LOG(fatal) << "Could not retrieve GRPMagField for timestamp " << bc.timestamp();
    }
    o2::base::Propagator::initFieldFromGRP(grpmag);
    mBz = o2::base::Propagator::Instance()->getNominalBz();
    helper.setBz(mBz);
    skimHelper.setBz(mBz);

    if (static_cast<o2::base::Propagator::MatCorrType>(cfgMaterialCorrection.value) == o2::base::Propagator::MatCorrType::USEMatCorrLUT) {
      auto* lut = o2::base::MatLayerCylSet::rectifyPtrFromFile(ccdb->getForTimeStamp<o2::base::MatLayerCylSet>("GLO/Param/MatLUT", bc.timestamp()));
      if (!lut) {
        LOG(fatal) << "Could not retrieve material LUT for timestamp " << bc.timestamp();
      }
      o2::base::Propagator::Instance()->setMatLUT(lut);
    }
    helper.setMatCorrType(static_cast<o2::base::Propagator::MatCorrType>(cfgMaterialCorrection.value));
    skimHelper.setMatCorrType(static_cast<o2::base::Propagator::MatCorrType>(cfgMaterialCorrection.value));

    mRunNumber = bc.runNumber();
    if (cfgSkimmedProcessing) {
      zorro.initCCDB(ccdb.service, bc.runNumber(), bc.timestamp(), "fDoubleOmega,fOmegaXi");
      zorro.populateHistRegistry(histos, bc.runNumber());
    }
  }

  void printConfig() const
  {
    LOG(info) << "doubleOmegaTreeCreator runtime configuration (boolean values: 0=false, 1=true):";
    const auto printValue = [](auto const& config) {
      LOG(info) << config.name << " = " << config.value;
    };
    const auto printAxis = [](ConfigurableAxis const& axis) {
      std::ostringstream values;
      values << '[';
      for (size_t i = 0; i < axis.value.size(); ++i) {
        if (i > 0) {
          values << ", ";
        }
        values << axis.value[i];
      }
      values << ']';
      LOG(info) << axis.name << " = " << values.str();
    };

    printValue(cfgSkimmedProcessing);
    printValue(cfgApplyEventSelection);
    printValue(ccdburl);
    printValue(cfgMaterialCorrection);
    printAxis(zVtxAxis);
    printAxis(massOmegaAxis);
    printAxis(massXiAxis);
    printAxis(massLambdaAxis);
    printAxis(momAxis);
    printValue(zVtxMax);
    printValue(etaMax);
    printValue(cascPtMin);
    printValue(cascPtMax);
    printValue(trackTypes);
    printValue(minNCrossedRows);
    printValue(minNITSClus);
    printValue(minNTPCClus);
    printValue(maxNSharedTPCClus);
    printValue(nSigmaTPCCut);
    printValue(dcaBachToPV);
    printValue(dcaKaonToPV);
    printValue(dcaOmegaToPV);
    printValue(dcaDirectLambdaToPV);
    printValue(dcaV0DauToPV);
    printValue(dcaV0Bach);
    printValue(dcaLambdaDaughters);
    printValue(mXiWindow);
    printValue(mOmegaWindow);
    printValue(mLambdaWindow);
    printValue(maxDoubleOmegaMass);
    printValue(minCosPAOmega);
    printValue(minCosPADirectLambda);
    printValue(minCosPADoubleOmega);
    printValue(minDoubleOmegaDecayRadius);
    printValue(mixingOpts.nMixingCollisions);
    printValue(mixingOpts.mixingTypes);
    printValue(mixingOpts.maxDeltaPVz);
    printAxis(mixingOpts.binsVtxZ);
    printAxis(mixingOpts.binsMultiplicity);
    printValue(mixingOpts.nMixingCandidates);
    printValue(mixingOpts.poolDepth);
    printValue(mixingOpts.monitoringInterval);
    printAxis(mixingOpts.binsRadius);
    printAxis(mixingOpts.binsPhi);
    printAxis(massDoubleOmegaAxis);
    printValue(mcOpts.storeSignal);
    printValue(mcOpts.storeTwoOmegas);
    printValue(mcOpts.storeBackground);
    printValue(mcOpts.fractionBackground);
    printValue(mcOpts.randomSeed);
    printValue(skimOpts.applyTrackSelections);
    printValue(skimOpts.minV0BdtScore);
    printValue(skimOpts.minCascadeBdtScore);
    printValue(doprocessData);
    printValue(doprocessDataFromCascades);
    printValue(doprocessMC);
    printValue(doprocessMCFromSkim);
    printValue(doprocessFindableTracks);
    printValue(doprocessFindableTracksWithSkim);
    printValue(doprocessDerivedData);
    printValue(doprocessDerivedMixing);
    printValue(doprocessDerivedMixingCandidates);
  }

  // Logarithmic axis (timing, track and candidate counts per dataframe: they span several orders of magnitude)
  static AxisSpec logAxis(int nBins, double min, double max, std::string const& title)
  {
    std::vector<double> edges(nBins + 1);
    for (int i = 0; i <= nBins; ++i) {
      edges[i] = min * std::pow(max / min, static_cast<double>(i) / nBins);
    }
    return {edges, title};
  }

  void init(InitContext const&)
  {
    printConfig();
    if (doprocessFindableTracks && doprocessFindableTracksWithSkim) {
      LOG(fatal) << "processFindableTracks and processFindableTracksWithSkim are alternatives: enable only one of them";
    }
    if (doprocessMC && doprocessMCFromSkim) {
      LOG(fatal) << "processMC and processMCFromSkim write the same table: enable only one of them (one job per V0/cascade source)";
    }
    mRandom.seed(mcOpts.randomSeed.value != 0 ? static_cast<unsigned>(mcOpts.randomSeed.value) : std::random_device{}());

    ccdb->setURL(ccdburl);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setFatalWhenNull(false);

    auto& selections = helper.selections;
    selections.etaMax = etaMax;
    selections.trackTypes = static_cast<uint8_t>(trackTypes.value);
    selections.minNITSClus = minNITSClus;
    selections.minNTPCClus = minNTPCClus;
    selections.minNCrossedRows = minNCrossedRows;
    selections.maxNSharedTPCClus = maxNSharedTPCClus;
    selections.nSigmaTPCCut = nSigmaTPCCut;
    selections.dcaBachToPV = dcaBachToPV;
    selections.dcaKaonToPV = dcaKaonToPV;
    selections.dcaOmegaToPV = dcaOmegaToPV;
    selections.dcaDirectLambdaToPV = dcaDirectLambdaToPV;
    selections.dcaV0DauToPV = dcaV0DauToPV;
    selections.dcaV0Bach = dcaV0Bach;
    selections.dcaLambdaDaughters = dcaLambdaDaughters;
    selections.mOmegaWindow = mOmegaWindow;
    selections.mLambdaWindow = mLambdaWindow;
    selections.maxDoubleOmegaMass = maxDoubleOmegaMass;
    selections.minCosPAOmega = minCosPAOmega;
    selections.minCosPADirectLambda = minCosPADirectLambda;
    selections.minCosPADoubleOmega = minCosPADoubleOmega;
    selections.minDoubleOmegaDecayRadius = minDoubleOmegaDecayRadius;
    helper.initFitters();
    helper.setMatCorrType(static_cast<o2::base::Propagator::MatCorrType>(cfgMaterialCorrection.value));

    // Skim: same selections, without the track ones unless skimOpts.applyTrackSelections (the acceptance,
    // |eta| < etaMax, is kept). The direct kaons are selected by helper in both cases.
    skimHelper.selections = selections;
    if (!skimOpts.applyTrackSelections) {
      auto& skimSelections = skimHelper.selections;
      skimSelections.trackTypes = (1u << kNTrackTypes) - 1u; // As selected by the skim (its trackTypes)
      skimSelections.minNITSClus = 0.f;
      skimSelections.minNTPCClus = 0.f;
      skimSelections.minNCrossedRows = 0.f;
      skimSelections.minCrossedRowsOverFindable = 0.f;
      skimSelections.maxNSharedTPCClus = 1.e3f;
      skimSelections.nSigmaTPCCut = 1.e3f;
      skimSelections.dcaBachToPV = 0.f;
      skimSelections.dcaV0DauToPV = 0.f;
    }
    skimHelper.initFitters();
    skimHelper.setMatCorrType(static_cast<o2::base::Propagator::MatCorrType>(cfgMaterialCorrection.value));

    zorroSummary.setObject(zorro.getZorroSummary());

    histos.add<TH1>("QA/zVtx", ";#it{z}_{vtx} (cm);Entries", HistType::kTH1F, {zVtxAxis});
    histos.add<TH2>("QA/massXi", ";#it{p}_{T} (GeV/#it{c});#it{M}(#Lambda + #pi) (GeV/#it{c}^{2});Entries", HistType::kTH2F, {momAxis, massXiAxis});
    histos.add<TH2>("QA/massOmega", ";#it{p}_{T} (GeV/#it{c});#it{M}(#Lambda + K) (GeV/#it{c}^{2});Entries", HistType::kTH2F, {momAxis, massOmegaAxis});
    histos.add<TH2>("QA/massLambda", ";#it{p}_{T} (GeV/#it{c});#it{M}(p + #pi) (GeV/#it{c}^{2});Entries", HistType::kTH2F, {momAxis, massLambdaAxis});
    histos.add("MC/generatedAndFindable", ";Double-#Omega;Entries", HistType::kTH1F, {{kNFindabilitySteps, -0.5f, static_cast<float>(kNFindabilitySteps) - 0.5f}});
    auto generatedAndFindable = histos.get<TH1>(HIST("MC/generatedAndFindable"));
    generatedAndFindable->GetXaxis()->SetBinLabel(kAllGenerated + 1, "All generated");
    generatedAndFindable->GetXaxis()->SetBinLabel(kOmegaLambdaKaon + 1, "#Omega + #Lambda + K");
    generatedAndFindable->GetXaxis()->SetBinLabel(kTwoLambdasTwoKaons + 1, "2#Lambda + 2K");
    generatedAndFindable->GetXaxis()->SetBinLabel(kFinalState + 1, "2p + 2#pi^{-} + 2K^{-} (and c.c.)");
    generatedAndFindable->GetXaxis()->SetBinLabel(kFindable + 1, "Findable");
    generatedAndFindable->GetXaxis()->SetBinLabel(kFindableSelectedTracks + 1, "Findable, selected tracks");
    generatedAndFindable->GetXaxis()->SetBinLabel(kFindableCascadeAndV0 + 1, "Findable cascade + V0");
    generatedAndFindable->GetXaxis()->SetBinLabel(kFindableCascadeAndV0SelectedTracks + 1, "Findable cascade + V0, selected tracks");
    generatedAndFindable->GetXaxis()->SetBinLabel(kFindableSkimCascadeAndV0 + 1, "Findable skim cascade + V0");

    if (doprocessFindableTracks || doprocessFindableTracksWithSkim) {
      const AxisSpec categoryAxis{kNFindableTrackCategories, -0.5f, static_cast<float>(kNFindableTrackCategories) - 0.5f, "Track category"};
      // One entry per daughter track of the findable double Omegas
      auto hTrackCategories = histos.add<TH2>("MC/hFindableTrackCategories", ";#it{p}_{T}^{gen}(#Omega#Omega) (GeV/#it{c});Daughter track category;Tracks", HistType::kTH2F, {doubleOmegaPtAxis, categoryAxis});
      // One entry per findable double Omega in the category of its daughter with the least information, plus the summary bins
      auto hCandidateCategories = histos.add<TH2>("MC/hFindableCandidateCategories", ";#it{p}_{T}^{gen}(#Omega#Omega) (GeV/#it{c});Lowest daughter track category;Double-#Omega", HistType::kTH2F, {doubleOmegaPtAxis, categoryAxis});
      // Composition vs the generated double-Omega pT. The pT is on z: hadd (label merging) breaks a TH3 with bin labels on z
      // Composition: one entry per daughter track, by its origin in the decay chain
      auto hTrackComposition = histos.add<TH3>("MC/hFindableTrackComposition", ";Daughter;Daughter track category;#it{p}_{T}^{gen}(#Omega#Omega) (GeV/#it{c})", HistType::kTH3F,
                                               {{kNFindableDaughters, -0.5f, static_cast<float>(kNFindableDaughters) - 0.5f}, categoryAxis, doubleOmegaPtAxis});
      // Composition: one entry per double Omega (per filled category bin), x = bitmask of the daughters (bit i: FindableDaughter i)
      // in the lowest category, i.e. those that set the category of the candidate
      constexpr int kNMasks = 1 << kNFindableDaughters;
      auto hCandidateComposition = histos.add<TH3>("MC/hFindableCandidateComposition", ";Daughters in the lowest category (bitmask);Lowest daughter track category;#it{p}_{T}^{gen}(#Omega#Omega) (GeV/#it{c})", HistType::kTH3F,
                                                   {{kNMasks, -0.5f, static_cast<float>(kNMasks) - 0.5f}, categoryAxis, doubleOmegaPtAxis});
      for (int iCategory = 0; iCategory < kNFindableTrackCategories; ++iCategory) {
        hTrackCategories->GetYaxis()->SetBinLabel(iCategory + 1, FindableTrackCategoryLabels[iCategory]);
        hCandidateCategories->GetYaxis()->SetBinLabel(iCategory + 1, FindableTrackCategoryLabels[iCategory]);
        hTrackComposition->GetYaxis()->SetBinLabel(iCategory + 1, FindableTrackCategoryLabels[iCategory]);
        hCandidateComposition->GetYaxis()->SetBinLabel(iCategory + 1, FindableTrackCategoryLabels[iCategory]);
      }
      for (int iDaughter = 0; iDaughter < kNFindableDaughters; ++iDaughter) {
        hTrackComposition->GetXaxis()->SetBinLabel(iDaughter + 1, FindableDaughterLabels[iDaughter]);
      }
      for (int mask = 1; mask < kNMasks; ++mask) {
        std::string label;
        for (int iDaughter = 0; iDaughter < kNFindableDaughters; ++iDaughter) {
          if ((mask & (1 << iDaughter)) != 0) {
            label += (label.empty() ? "" : " + ") + std::string(FindableDaughterLabels[iDaughter]);
          }
        }
        hCandidateComposition->GetXaxis()->SetBinLabel(mask + 1, label.c_str());
      }
    }

    if (doprocessMC || doprocessMCFromSkim) {
      // Candidates and S/B: all the reconstructed candidates, also those not written (storeBackground, fractionBackground).
      histos.add("MC/hDoubleOmegaCandidates", ";;Entries", HistType::kTH1D, {{kNCandidateCounts, -0.5f, static_cast<float>(kNCandidateCounts) - 0.5f}});
      auto candidateCounts = histos.get<TH1>(HIST("MC/hDoubleOmegaCandidates"));
      candidateCounts->GetXaxis()->SetBinLabel(kCountInputV0s + 1, "Input V0s");
      candidateCounts->GetXaxis()->SetBinLabel(kCountInputCascades + 1, "Input cascades");
      candidateCounts->GetXaxis()->SetBinLabel(kCountOmegas + 1, "#Omega");
      candidateCounts->GetXaxis()->SetBinLabel(kCountLambdas + 1, "#Lambda");
      candidateCounts->GetXaxis()->SetBinLabel(kCountKaons + 1, "K");
      candidateCounts->GetXaxis()->SetBinLabel(kCountDoubleOmegas + 1, "#Omega#Omega candidates");
      candidateCounts->GetXaxis()->SetBinLabel(kCountTrue + 1, "#Omega#Omega true");
      candidateCounts->GetXaxis()->SetBinLabel(kCountTwoOmegas + 1, "#Omega + #Omega");
      candidateCounts->GetXaxis()->SetBinLabel(kCountTwoOmegasStored + 1, "#Omega + #Omega, stored");
      candidateCounts->GetXaxis()->SetBinLabel(kCountBackground + 1, "#Omega#Omega background");
      candidateCounts->GetXaxis()->SetBinLabel(kCountBackgroundStored + 1, "#Omega#Omega background, stored");
      candidateCounts->GetXaxis()->SetBinLabel(kCountBackgroundSeveralDoubleOmegas + 1, "#Omega#Omega background, from #geq 2 #Omega#Omega");
      histos.add("MC/hMassDoubleOmega", ";#it{M}(#Omega + #Lambda + K) (GeV/#it{c}^{2});Truth (0: background, 1: true #Omega#Omega, 2: #Omega + #Omega)", HistType::kTH2F, {massDoubleOmegaAxis, {3, -0.5f, 2.5f}});
      // CPU cost, one entry per dataframe (wall-clock time of the process function)
      const auto timeAxis = logAxis(160, 1., 1.e8, "Processing time per dataframe (ms)");
      histos.add("Timing/hProcessingTime", ";;Dataframes", HistType::kTH1D, {timeAxis});
      histos.add("Timing/hProcessingTimeVsCascades", ";;", HistType::kTH2D, {logAxis(160, 1., 1.e10, "Input cascades per dataframe"), timeAxis});
      histos.add("Timing/hProcessingTimeVsTracks", ";;", HistType::kTH2D, {logAxis(100, 1., 1.e8, "Tracks per dataframe"), timeAxis});
      // Totals, which cannot overflow and add up over the jobs
      auto timingTotals = histos.add<TH1>("Timing/hTotals", ";;Entries", HistType::kTH1D, {{2, -0.5f, 1.5f}});
      timingTotals->GetXaxis()->SetBinLabel(1, "Dataframes");
      timingTotals->GetXaxis()->SetBinLabel(2, "Processing time (s)");
    }

    if (doprocessDerivedMixingCandidates) {
      histos.add("Mixing/hSeedRadiusPhi", ";Double-#Omega decay radius (cm);Double-#Omega #varphi (rad);Same-event candidates", HistType::kTH2F, {mixingOpts.binsRadius, mixingOpts.binsPhi});
      // Resource monitoring of the candidate-level mixing, one entry per dataframe.
      histos.add("Mixing/hProcessingTime", ";Processing time per dataframe (ms);Dataframes", HistType::kTH1F, {{500, 0.f, 5000.f}});
      histos.add("Mixing/hPoolSeeds", ";Seeds in the mixing pool;Dataframes", HistType::kTH1F, {{500, 0.f, 50000.f}});
      histos.add("Mixing/hPoolMemory", ";Estimated mixing-pool memory (MB);Dataframes", HistType::kTH1F, {{500, 0.f, 50.f}});
      histos.add("Mixing/hProcessingTimeVsPoolSeeds", ";Seeds in the mixing pool;Processing time per dataframe (ms)", HistType::kTH2F, {{100, 0.f, 50000.f}, {100, 0.f, 5000.f}});
    }
    if (doprocessDerivedMixing || doprocessDerivedMixingCandidates) {
      histos.add("Mixing/hMixedCollisions", ";;Entries", HistType::kTH1F, {{4, -0.5f, 3.5f}});
      auto mixedCollisions = histos.get<TH1>(HIST("Mixing/hMixedCollisions"));
      mixedCollisions->GetXaxis()->SetBinLabel(1, "Pairs");
      mixedCollisions->GetXaxis()->SetBinLabel(2, "Pairs, #Delta#it{z}_{PV}, same or opposite #it{B}");
      mixedCollisions->GetXaxis()->SetBinLabel(3, "Triples");
      mixedCollisions->GetXaxis()->SetBinLabel(4, "Triples, #Delta#it{z}_{PV}, same or opposite #it{B}");
      histos.add("Mixing/hMixedCandidates", ";;Entries", HistType::kTH1F, {{kNMixingTypes - 1, 0.5f, static_cast<float>(kNMixingTypes) - 0.5f}});
      auto mixedCandidates = histos.get<TH1>(HIST("Mixing/hMixedCandidates"));
      mixedCandidates->GetXaxis()->SetBinLabel(kMixedOmega, "#Omega mixed");
      mixedCandidates->GetXaxis()->SetBinLabel(kMixedLambda, "#Lambda mixed");
      mixedCandidates->GetXaxis()->SetBinLabel(kMixedKaon, "K mixed");
      mixedCandidates->GetXaxis()->SetBinLabel(kMixedAll, "All mixed");
    }
  }

  static int doubleOmegaPdg(int8_t sign) { return sign < 0 ? kDoubleOmegaPdg : -kDoubleOmegaPdg; }
  static int kaonPdg(int8_t sign) { return sign < 0 ? PDG_t::kKMinus : PDG_t::kKPlus; }

  template <class McParticle>
  static bool hasMother(McParticle const& particle, int64_t motherId)
  {
    const auto& mothers = particle.mothersIds();
    return std::find(mothers.begin(), mothers.end(), motherId) != mothers.end();
  }

  // First mother of particle0 with the given PDG code that is also a mother of particle1, -1 if none
  template <class McParticle0, class McParticle1>
  static int64_t commonMother(McParticle0 const& particle0, McParticle1 const& particle1, int pdgCode)
  {
    for (const auto& mother : particle0.template mothers_as<aod::McParticles>()) {
      if (mother.pdgCode() == pdgCode && hasMother(particle1, mother.globalIndex())) {
        return mother.globalIndex();
      }
    }
    return -1;
  }

  template <class Track>
  int64_t getLambdaMCLabel(Track const& posTrack, Track const& negTrack, int8_t sign)
  {
    if (!posTrack.has_mcParticle() || !negTrack.has_mcParticle()) {
      return -1;
    }
    auto mcPosTrack = posTrack.template mcParticle_as<aod::McParticles>();
    auto mcNegTrack = negTrack.template mcParticle_as<aod::McParticles>();
    const int expectedPosPdg = sign < 0 ? PDG_t::kProton : PDG_t::kPiPlus;
    const int expectedNegPdg = sign < 0 ? PDG_t::kPiMinus : PDG_t::kProtonBar;
    if (mcPosTrack.pdgCode() != expectedPosPdg || mcNegTrack.pdgCode() != expectedNegPdg) {
      return -1;
    }
    return commonMother(mcPosTrack, mcNegTrack, sign < 0 ? PDG_t::kLambda0 : PDG_t::kLambda0Bar);
  }

  template <class Track, class McParticles>
  int64_t getOmegaMCLabel(Track const& posTrack, Track const& negTrack, Track const& bachelorTrack,
                          int8_t sign, McParticles const& mcParticles)
  {
    const int64_t lambdaLabel = getLambdaMCLabel(posTrack, negTrack, sign);
    if (lambdaLabel < 0 || !bachelorTrack.has_mcParticle()) {
      return -1;
    }
    auto mcBachelor = bachelorTrack.template mcParticle_as<aod::McParticles>();
    if (mcBachelor.pdgCode() != kaonPdg(sign)) {
      return -1;
    }
    return commonMother(mcParticles.rawIteratorAt(lambdaLabel), mcBachelor, sign < 0 ? PDG_t::kOmegaMinus : PDG_t::kOmegaPlusBar);
  }

  // MC particle of a track if it is a kaon of the given sign, nullopt otherwise
  template <class Track>
  static auto getMCKaon(Track const& track, int8_t sign) -> std::optional<std::decay_t<decltype(track.template mcParticle_as<aod::McParticles>())>>
  {
    if (!track.has_mcParticle()) {
      return std::nullopt;
    }
    auto mcKaon = track.template mcParticle_as<aod::McParticles>();
    if (mcKaon.pdgCode() != kaonPdg(sign)) {
      return std::nullopt;
    }
    return mcKaon;
  }

  template <class McParticle, class Predicate>
  static int64_t findMotherId(McParticle const& particle, Predicate const& accept)
  {
    for (const auto& mother : particle.template mothers_as<aod::McParticles>()) {
      if (accept(mother)) {
        return mother.globalIndex();
      }
    }
    return -1;
  }

  template <class McParticle>
  static int64_t getDoubleOmegaMotherId(McParticle const& particle, int8_t sign)
  {
    const int expectedPdg = sign < 0 ? kDoubleOmegaPdg : -kDoubleOmegaPdg;
    return findMotherId(particle, [expectedPdg](auto const& mother) { return mother.pdgCode() == expectedPdg; });
  }

  template <class Tracks, class McParticles>
  int64_t getDoubleOmegaMotherId(BuiltOmegaCandidate const& omega, Tracks const& tracks, McParticles const& mcParticles)
  {
    const int64_t omegaLabel = getOmegaMCLabel(tracks.rawIteratorAt(omega.posTrackId), tracks.rawIteratorAt(omega.negTrackId),
                                               tracks.rawIteratorAt(omega.bachelorId), omega.sign, mcParticles);
    return omegaLabel < 0 ? -1 : getDoubleOmegaMotherId(mcParticles.rawIteratorAt(omegaLabel), omega.sign);
  }

  template <class Tracks, class McParticles>
  int64_t getDoubleOmegaMotherId(BuiltLambdaCandidate const& lambda, int8_t sign, Tracks const& tracks, McParticles const& mcParticles)
  {
    const int64_t lambdaLabel = getLambdaMCLabel(tracks.rawIteratorAt(lambda.posTrackId), tracks.rawIteratorAt(lambda.negTrackId), sign);
    return lambdaLabel < 0 ? -1 : getDoubleOmegaMotherId(mcParticles.rawIteratorAt(lambdaLabel), sign);
  }

  template <class Tracks>
  int64_t getDoubleOmegaMotherId(BuiltKaonCandidate const& kaon, int8_t sign, Tracks const& tracks)
  {
    const auto mcKaon = getMCKaon(tracks.rawIteratorAt(kaon.trackId), sign);
    return mcKaon ? getDoubleOmegaMotherId(*mcKaon, sign) : -1;
  }

  template <class McParticle>
  static bool isPrimaryOmega(McParticle const& particle, int8_t sign)
  {
    const int expectedOmegaPdg = sign < 0 ? PDG_t::kOmegaMinus : PDG_t::kOmegaPlusBar;
    return particle.pdgCode() == expectedOmegaPdg && particle.isPhysicalPrimary();
  }

  template <class McParticle>
  static int64_t getPrimaryOmegaMotherId(McParticle const& particle, int8_t sign)
  {
    return findMotherId(particle, [sign](auto const& mother) { return isPrimaryOmega(mother, sign); });
  }

  template <class Tracks, class McParticles>
  int64_t getPrimaryOmegaId(BuiltOmegaCandidate const& omega, Tracks const& tracks, McParticles const& mcParticles)
  {
    const int64_t omegaLabel = getOmegaMCLabel(tracks.rawIteratorAt(omega.posTrackId), tracks.rawIteratorAt(omega.negTrackId),
                                               tracks.rawIteratorAt(omega.bachelorId), omega.sign, mcParticles);
    return (omegaLabel >= 0 && isPrimaryOmega(mcParticles.rawIteratorAt(omegaLabel), omega.sign)) ? omegaLabel : -1;
  }

  template <class Tracks, class McParticles>
  int64_t getPrimaryOmegaMotherId(BuiltLambdaCandidate const& lambda, int8_t sign, Tracks const& tracks, McParticles const& mcParticles)
  {
    const int64_t lambdaLabel = getLambdaMCLabel(tracks.rawIteratorAt(lambda.posTrackId), tracks.rawIteratorAt(lambda.negTrackId), sign);
    return lambdaLabel < 0 ? -1 : getPrimaryOmegaMotherId(mcParticles.rawIteratorAt(lambdaLabel), sign);
  }

  template <class Tracks>
  int64_t getPrimaryOmegaMotherId(BuiltKaonCandidate const& kaon, int8_t sign, Tracks const& tracks)
  {
    const auto track = tracks.rawIteratorAt(kaon.trackId);
    if (!track.has_mcParticle()) {
      return -1;
    }
    const auto mcKaon = track.template mcParticle_as<aod::McParticles>();
    return mcKaon.pdgCode() != (sign < 0 ? PDG_t::kKMinus : PDG_t::kKPlus) ? -1 : getPrimaryOmegaMotherId(mcKaon, sign);
  }

  template <class Tracks, class McParticles>
  bool getMCInfo(DoubleOmegaMCInfo& mcInfo, BuiltOmegaCandidate const& omega,
                 BuiltLambdaCandidate const& lambda, BuiltKaonCandidate const& kaon,
                 Tracks const& tracks, McParticles const& mcParticles)
  {
    const int64_t omegaLabel = getOmegaMCLabel(tracks.rawIteratorAt(omega.posTrackId), tracks.rawIteratorAt(omega.negTrackId),
                                               tracks.rawIteratorAt(omega.bachelorId), omega.sign, mcParticles);
    if (omegaLabel < 0) {
      return false;
    }
    const auto mcOmega = mcParticles.rawIteratorAt(omegaLabel);
    const int64_t motherId = getDoubleOmegaMotherId(mcOmega, omega.sign);
    if (motherId < 0 ||
        motherId != getDoubleOmegaMotherId(lambda, omega.sign, tracks, mcParticles) ||
        motherId != getDoubleOmegaMotherId(kaon, omega.sign, tracks)) {
      return false;
    }
    const auto omegaMother = mcParticles.rawIteratorAt(motherId);
    mcInfo.motherId = motherId;
    mcInfo.pt = omegaMother.pt();
    mcInfo.eta = omegaMother.eta();
    mcInfo.phi = omegaMother.phi();
    mcInfo.decayLength = std::hypot(mcOmega.vx() - omegaMother.vx(),
                                    mcOmega.vy() - omegaMother.vy(),
                                    mcOmega.vz() - omegaMother.vz());
    mcInfo.pdgCode = omegaMother.pdgCode();
    mcInfo.sign = omega.sign;
    return true;
  }

  template <class Tracks, class McParticles>
  bool getTwoOmegasMCInfo(DoubleOmegaMCInfo& mcInfo, BuiltOmegaCandidate const& omega,
                          BuiltLambdaCandidate const& lambda, BuiltKaonCandidate const& kaon,
                          Tracks const& tracks, McParticles const& mcParticles)
  {
    const int64_t omega1Id = getPrimaryOmegaId(omega, tracks, mcParticles);
    const int64_t omega2Id = getPrimaryOmegaMotherId(lambda, omega.sign, tracks, mcParticles);
    if (omega1Id < 0 || omega2Id < 0 || omega1Id == omega2Id ||
        omega2Id != getPrimaryOmegaMotherId(kaon, omega.sign, tracks)) {
      return false;
    }
    const auto mcOmega1 = mcParticles.rawIteratorAt(omega1Id);
    const auto mcOmega2 = mcParticles.rawIteratorAt(omega2Id);
    const std::array<float, 3> pairMomentum{mcOmega1.px() + mcOmega2.px(),
                                            mcOmega1.py() + mcOmega2.py(),
                                            mcOmega1.pz() + mcOmega2.pz()};
    mcInfo.motherId = -1;
    mcInfo.pt = std::hypot(pairMomentum[0], pairMomentum[1]);
    mcInfo.eta = RecoDecay::eta(pairMomentum);
    mcInfo.phi = std::atan2(pairMomentum[1], pairMomentum[0]);
    mcInfo.decayLength = 0.f;
    mcInfo.pdgCode = omega.sign < 0 ? kTwoOmegasPdg : -kTwoOmegasPdg;
    mcInfo.sign = omega.sign;
    return true;
  }

  // Index of the first daughter with each of the given PDG codes, -1 if none
  template <std::size_t N, class McParticle>
  static std::array<int64_t, N> findDaughters(McParticle const& particle, std::array<int, N> const& pdgCodes)
  {
    std::array<int64_t, N> ids{};
    ids.fill(-1);
    for (const auto& daughter : particle.template daughters_as<aod::McParticles>()) {
      for (std::size_t i = 0; i < N; ++i) {
        if (ids[i] < 0 && daughter.pdgCode() == pdgCodes[i]) {
          ids[i] = daughter.globalIndex();
          break;
        }
      }
    }
    return ids;
  }

  template <std::size_t N>
  static bool foundAll(std::array<int64_t, N> const& ids)
  {
    return std::all_of(ids.begin(), ids.end(), [](int64_t id) { return id >= 0; });
  }

  template <class McParticle, class McParticles>
  bool getGeneratedMCInfo(DoubleOmegaMCInfo& info, McParticle const& particle, McParticles const& mcParticles)
  {
    if (std::abs(particle.pdgCode()) != kDoubleOmegaPdg) {
      return false;
    }

    const bool isMatter = particle.pdgCode() > 0;
    const auto daughterIds = findDaughters(particle, std::array{isMatter ? static_cast<int>(PDG_t::kOmegaMinus) : static_cast<int>(PDG_t::kOmegaPlusBar),
                                                                isMatter ? static_cast<int>(PDG_t::kLambda0) : static_cast<int>(PDG_t::kLambda0Bar),
                                                                isMatter ? static_cast<int>(PDG_t::kKMinus) : static_cast<int>(PDG_t::kKPlus)});
    if (!foundAll(daughterIds)) {
      return false;
    }
    const auto omega = mcParticles.rawIteratorAt(daughterIds[0]);
    const std::array<float, 3> decayVertex{omega.vx(), omega.vy(), omega.vz()};
    std::array<float, 3> omegaDecayVertex{-999.f, -999.f, -999.f};
    // The Omega decay point is the production point of any of its daughters.
    for (const auto& omegaDaughter : omega.template daughters_as<aod::McParticles>()) {
      omegaDecayVertex = {omegaDaughter.vx(), omegaDaughter.vy(), omegaDaughter.vz()};
      break;
    }

    info.motherId = particle.globalIndex();
    info.pt = particle.pt();
    info.eta = particle.eta();
    info.phi = particle.phi();
    info.decayLength = std::hypot(decayVertex[0] - particle.vx(),
                                  decayVertex[1] - particle.vy(),
                                  decayVertex[2] - particle.vz());
    info.pdgCode = particle.pdgCode();
    info.genProductionVertex = {particle.vx(), particle.vy(), particle.vz()};
    info.genDecayVertex = decayVertex;
    info.genOmegaDecayVertex = omegaDecayVertex;
    info.sign = isMatter ? -1 : 1;
    return true;
  }

  // Columns of the reconstructed candidate (DOUBLE_OMEGA_RECO_COLUMNS), common to the data, mixed and MC tables
  static auto recoColumns(DoubleOmegaCandidate const& cand)
  {
    return std::make_tuple(cand.pt * cand.sign, cand.eta, cand.phi, cand.x, cand.y, cand.z, cand.pvX, cand.pvY, cand.pvZ,
                           cand.cosPAOmega, cand.cosPADirectLambda, cand.cosPADoubleOmega, cand.cosPAOmegaToPV, cand.cosPADirectLambdaToPV,
                           cand.dcaXYOmegaToPV, cand.dcaXYDirectLambdaToPV, cand.dcaXYDirectKaonToPV, cand.dcaXYOmegaKaonToPV,
                           cand.dcaXYOmegaProtonToPV, cand.dcaXYOmegaPionToPV, cand.dcaXYDirectProtonToPV, cand.dcaXYDirectPionToPV,
                           cand.tpcNSigmaDirectKaon, cand.tofNSigmaDirectKaon, cand.daughterDetectorMap,
                           cand.mass, cand.massOmega, cand.massXi);
  }

  void writeDataCandidate(DoubleOmegaCandidate const& cand)
  {
    doubleOmegaTable(cand.pt * cand.sign,
                     cand.eta,
                     cand.phi,
                     cand.x,
                     cand.y,
                     cand.z,
                     cand.pvX,
                     cand.pvY,
                     cand.pvZ,
                     cand.cosPAOmega,
                     cand.cosPADirectLambda,
                     cand.cosPADoubleOmega,
                     cand.cosPAOmegaToPV,
                     cand.cosPADirectLambdaToPV,
                     cand.cosPALambdaKaonToPV,
                     cand.dcaXYOmegaToPV,
                     cand.dcaXYDirectLambdaToPV,
                     cand.dcaXYDirectKaonToPV,
                     cand.dcaXYLambdaKaonToPV,
                     cand.dcaXYOmegaKaonToPV,
                     cand.dcaXYOmegaProtonToPV,
                     cand.dcaXYOmegaPionToPV,
                     cand.dcaXYDirectProtonToPV,
                     cand.dcaXYDirectPionToPV,
                     cand.tpcNSigmaDirectKaon,
                     cand.tofNSigmaDirectKaon,
                     cand.daughterDetectorMap,
                     cand.mass,
                     cand.massOmega,
                     cand.massXi,
                     cand.massDirectLambdaKaon);
  }

  void writeMixedCandidate(DoubleOmegaCandidate const& cand, MixingType mixingType)
  {
    doubleOmegaMixedTable(cand.pt * cand.sign,
                          cand.eta,
                          cand.phi,
                          cand.x,
                          cand.y,
                          cand.z,
                          cand.pvX,
                          cand.pvY,
                          cand.pvZ,
                          cand.cosPAOmega,
                          cand.cosPADirectLambda,
                          cand.cosPADoubleOmega,
                          cand.cosPAOmegaToPV,
                          cand.cosPADirectLambdaToPV,
                          cand.cosPALambdaKaonToPV,
                          cand.dcaXYOmegaToPV,
                          cand.dcaXYDirectLambdaToPV,
                          cand.dcaXYDirectKaonToPV,
                          cand.dcaXYLambdaKaonToPV,
                          cand.dcaXYOmegaKaonToPV,
                          cand.dcaXYOmegaProtonToPV,
                          cand.dcaXYOmegaPionToPV,
                          cand.dcaXYDirectProtonToPV,
                          cand.dcaXYDirectPionToPV,
                          cand.tpcNSigmaDirectKaon,
                          cand.tofNSigmaDirectKaon,
                          cand.daughterDetectorMap,
                          cand.mass,
                          cand.massOmega,
                          cand.massXi,
                          cand.massDirectLambdaKaon,
                          mixingType);
  }

  // Origin of a daughter track (DaughterOrigin column)
  enum DaughterOrigin : uint8_t {
    kOriginNoMC = 0,             // no MC particle
    kOriginDoubleOmega,          // from a double Omega, in the decay chain of its slot
    kOriginDoubleOmegaOtherRole, // from a double Omega, in another decay chain
    kOriginPrimary,              // physical primary, not from a double Omega
    kOriginWeakDecay,            // weak-decay secondary, not from a double Omega
    kOriginOtherSecondary        // other secondary (material), not from a double Omega
  };
  // |PDG| from the daughter up to (excluded) the double Omega, per slot in the order of the detector map
  static constexpr std::array<std::array<int, 3>, kNFindableDaughters> kDaughterChains{{{PDG_t::kKPlus, PDG_t::kOmegaMinus, 0},
                                                                                        {PDG_t::kProton, PDG_t::kLambda0, PDG_t::kOmegaMinus},
                                                                                        {PDG_t::kPiPlus, PDG_t::kLambda0, PDG_t::kOmegaMinus},
                                                                                        {PDG_t::kProton, PDG_t::kLambda0, 0},
                                                                                        {PDG_t::kPiPlus, PDG_t::kLambda0, 0},
                                                                                        {PDG_t::kKPlus, 0, 0}}};

  // Origin of the daughter in a slot and the index of its double-Omega ancestor (-1: none), following the first mothers
  template <class Track>
  std::pair<uint8_t, int64_t> getDaughterOrigin(Track const& track, aod::McParticles const& mcParticles, int slot)
  {
    if (!track.has_mcParticle()) {
      return {kOriginNoMC, -1};
    }
    constexpr int kMaxDepth = 10;
    std::array<int, kMaxDepth> chain{};
    int depth = 0;
    int64_t doubleOmegaId = -1;
    for (int64_t id = track.mcParticleId(); depth < kMaxDepth;) {
      const auto particle = mcParticles.rawIteratorAt(id);
      if (std::abs(particle.pdgCode()) == kDoubleOmegaPdg) {
        doubleOmegaId = id;
        break;
      }
      chain[depth++] = std::abs(particle.pdgCode());
      const auto& mothers = particle.mothersIds();
      if (mothers.empty() || mothers[0] < 0) {
        break;
      }
      id = mothers[0];
    }
    if (doubleOmegaId >= 0) {
      const auto& expected = kDaughterChains[slot];
      const int expectedDepth = static_cast<int>(std::count_if(expected.begin(), expected.end(), [](int pdg) { return pdg != 0; }));
      const bool sameChain = depth == expectedDepth && std::equal(expected.begin(), expected.begin() + expectedDepth, chain.begin());
      return {sameChain ? kOriginDoubleOmega : kOriginDoubleOmegaOtherRole, doubleOmegaId};
    }
    const auto particle = track.template mcParticle_as<aod::McParticles>();
    if (particle.isPhysicalPrimary()) {
      return {kOriginPrimary, -1};
    }
    return {particle.getProcess() == 4 ? kOriginWeakDecay : kOriginOtherSecondary, -1}; // 4: TMCProcess::kPDecay
  }

  // DaughterOrigin and DaughterDoubleOmega of a candidate
  std::pair<uint32_t, uint32_t> getDaughterOrigins(TracksFullMC const& tracks, aod::McParticles const& mcParticles,
                                                   BuiltOmegaCandidate const& omega, BuiltLambdaCandidate const& lambda,
                                                   BuiltKaonCandidate const& kaon)
  {
    const bool isMatter = omega.sign < 0; // proton: positive track for matter, negative for antimatter
    const std::array<int64_t, kNFindableDaughters> trackIds{omega.bachelorId,
                                                            isMatter ? omega.posTrackId : omega.negTrackId,
                                                            isMatter ? omega.negTrackId : omega.posTrackId,
                                                            isMatter ? lambda.posTrackId : lambda.negTrackId,
                                                            isMatter ? lambda.negTrackId : lambda.posTrackId,
                                                            kaon.trackId};
    std::array<int64_t, kNFindableDaughters> doubleOmegaIds{};
    int nDoubleOmegas = 0;
    uint32_t origins = 0;
    uint32_t doubleOmegas = 0;
    for (int slot = 0; slot < kNFindableDaughters; ++slot) {
      const auto [origin, doubleOmegaId] = getDaughterOrigin(tracks.rawIteratorAt(trackIds[slot]), mcParticles, slot);
      uint32_t index = 0;
      if (doubleOmegaId >= 0) {
        const auto found = std::find(doubleOmegaIds.begin(), doubleOmegaIds.begin() + nDoubleOmegas, doubleOmegaId);
        if (found == doubleOmegaIds.begin() + nDoubleOmegas) {
          doubleOmegaIds[nDoubleOmegas++] = doubleOmegaId;
          index = nDoubleOmegas;
        } else {
          index = static_cast<uint32_t>(found - doubleOmegaIds.begin()) + 1;
        }
      }
      origins |= static_cast<uint32_t>(origin) << (4 * slot);
      doubleOmegas |= index << (4 * slot);
    }
    return {origins, doubleOmegas};
  }

  // Number of different double Omegas the daughters of a candidate come from (the largest DaughterDoubleOmega index)
  static int nDaughterDoubleOmegas(uint32_t daughterDoubleOmegas)
  {
    int nDoubleOmegas = 0;
    for (int slot = 0; slot < kNFindableDaughters; ++slot) {
      nDoubleOmegas = std::max(nDoubleOmegas, static_cast<int>((daughterDoubleOmegas >> (4 * slot)) & 0xFu));
    }
    return nDoubleOmegas;
  }

  void writeMCCandidate(DoubleOmegaCandidate const& cand, DoubleOmegaMCInfo const& mcInfo, bool isReco,
                        std::pair<uint32_t, uint32_t> daughterOrigins = {0, 0})
  {
    doubleOmegaTableMC(cand.pt * cand.sign,
                       cand.eta,
                       cand.phi,
                       cand.x,
                       cand.y,
                       cand.z,
                       cand.pvX,
                       cand.pvY,
                       cand.pvZ,
                       cand.cosPAOmega,
                       cand.cosPADirectLambda,
                       cand.cosPADoubleOmega,
                       cand.cosPAOmegaToPV,
                       cand.cosPADirectLambdaToPV,
                       cand.cosPALambdaKaonToPV,
                       cand.dcaXYOmegaToPV,
                       cand.dcaXYDirectLambdaToPV,
                       cand.dcaXYDirectKaonToPV,
                       cand.dcaXYLambdaKaonToPV,
                       cand.dcaXYOmegaKaonToPV,
                       cand.dcaXYOmegaProtonToPV,
                       cand.dcaXYOmegaPionToPV,
                       cand.dcaXYDirectProtonToPV,
                       cand.dcaXYDirectPionToPV,
                       cand.tpcNSigmaDirectKaon,
                       cand.tofNSigmaDirectKaon,
                       cand.daughterDetectorMap,
                       cand.mass,
                       cand.massOmega,
                       cand.massXi,
                       cand.massDirectLambdaKaon,
                       mcInfo.pt * mcInfo.sign,
                       mcInfo.eta,
                       mcInfo.phi,
                       mcInfo.decayLength,
                       mcInfo.pdgCode,
                       mcInfo.motherId,
                       isReco,
                       daughterOrigins.first,
                       daughterOrigins.second);
  }

  template <class C>
  void logVertexComparison(C const& collision, DoubleOmegaCandidate const& cand,
                           BuiltOmegaCandidate const& omega, DoubleOmegaMCInfo const& mcInfo)
  {
    auto logVertex = [](const char* label, std::array<float, 3> const& reco, std::array<float, 3> const& gen) {
      LOG(debug) << label
                 << ": reco = (" << reco[0] << ", " << reco[1] << ", " << reco[2] << ") cm"
                 << " | gen = (" << gen[0] << ", " << gen[1] << ", " << gen[2] << ") cm"
                 << " | reco - gen = (" << reco[0] - gen[0] << ", " << reco[1] - gen[1] << ", " << reco[2] - gen[2] << ") cm";
    };
    LOG(debug) << "---------------------------------------- vertices, mother " << mcInfo.motherId
               << ", pdgCode = " << mcInfo.pdgCode << ", gen pt = " << mcInfo.pt << " GeV/c";
    logVertex("PV          ", {cand.pvX, cand.pvY, cand.pvZ}, mcInfo.genProductionVertex);
    logVertex("doubleOmega ", {cand.x, cand.y, cand.z}, mcInfo.genDecayVertex);
    logVertex("Omega       ", {omega.x, omega.y, omega.z}, mcInfo.genOmegaDecayVertex);
    LOG(debug) << "decay length: reco = "
               << std::hypot(cand.x - cand.pvX, cand.y - cand.pvY, cand.z - cand.pvZ)
               << " cm | gen = " << mcInfo.decayLength << " cm";
    LOG(debug) << "collision " << collision.globalIndex() << " (direct kaon), numContrib = " << collision.numContrib();
  }

  void fillOmegaQA(BuiltOmegaCandidate const& omega)
  {
    const float omegaPt = std::hypot(omega.px, omega.py);
    histos.fill(HIST("QA/massXi"), omegaPt, omega.massXi);
    histos.fill(HIST("QA/massOmega"), omegaPt, omega.massOmega);
  }

  void fillLambdaQA(BuiltLambdaCandidate const& lambda)
  {
    histos.fill(HIST("QA/massLambda"), std::hypot(lambda.candidate.px, lambda.candidate.py), lambda.candidate.mass);
  }

  void fillCandidateQA(CollisionCandidates const& candidates)
  {
    for (const auto& omega : candidates.omegas) {
      fillOmegaQA(omega);
    }
    for (const auto& lambdas : candidates.lambdas) {
      for (const auto& lambda : lambdas) {
        fillLambdaQA(lambda);
      }
    }
  }

  template <class C, class T, class Cascades, class V0s>
  CollisionCandidates buildCollisionCandidates(C const& collision, T const& tracks, Cascades const& cascades, V0s const& v0s, bool requireOmega)
  {
    auto candidates = helper.buildCollisionCandidates(collision, tracks, cascades, v0s, requireOmega);
    fillCandidateQA(candidates);
    return candidates;
  }

  template <class C, class T, class Cascades>
  void fillFromCascades(C const& collision, T const&, Cascades const& cascades)
  {
    for (const auto& omegaRow : cascades) {
      BuiltOmegaCandidate omega;
      if (!helper.buildOmega(collision, omegaRow.template posTrack_as<T>(), omegaRow.template negTrack_as<T>(), omegaRow.template bachelor_as<T>(), omega)) {
        continue;
      }
      fillOmegaQA(omega);
      const std::array<int64_t, 3> omegaTrackIds{omega.posTrackId, omega.negTrackId, omega.bachelorId};

      for (const auto& lambdaKaonSource : cascades) {
        if (lambdaKaonSource.globalIndex() == omegaRow.globalIndex() ||
            lambdaKaonSource.sign() != omega.sign) {
          continue;
        }

        const std::array<int64_t, 3> sourceTrackIds{
          lambdaKaonSource.posTrackId(), lambdaKaonSource.negTrackId(), lambdaKaonSource.bachelorId()};
        bool sharesTrack = false;
        for (const auto& omegaTrackId : omegaTrackIds) {
          if (std::find(sourceTrackIds.begin(), sourceTrackIds.end(), omegaTrackId) != sourceTrackIds.end()) {
            sharesTrack = true;
            break;
          }
        }
        if (sharesTrack) {
          continue;
        }

        auto kaon = lambdaKaonSource.template bachelor_as<T>();
        if (!helper.isSelectedKaon(kaon, omega.sign)) {
          continue;
        }
        BuiltLambdaCandidate lambda;
        if (!helper.buildLambda(collision, lambdaKaonSource.template posTrack_as<T>(), lambdaKaonSource.template negTrack_as<T>(), omega.sign, lambda)) {
          continue;
        }
        fillLambdaQA(lambda);
        DoubleOmegaCandidate cand;
        if (helper.buildDoubleOmega({collision.posX(), collision.posY(), collision.posZ()}, omega, lambda, DoubleOmegaBuilderHelper::buildKaon(kaon), cand)) {
          writeDataCandidate(cand);
        }
      }
    }
  }

  // Always take the vertex the direct kaon is associated with. To be improved
  template <class Kaon>
  int64_t selectFindableCollision(Kaon const& kaon)
  {
    return kaon.collisionId();
  }

  template <class C, class T>
  bool fillFromSelectedTracks(C const& collisions, T const& tracks,
                              DaughterTrackIds const& daughterTrackIds,
                              DoubleOmegaMCInfo const& mcInfo)
  {
    // Daughter slots: Omega kaon, Omega proton/pion, direct proton/pion, direct kaon.
    // Swap proton and pion slots for antimatter to pass positive/negative tracks.
    const bool isMatter = mcInfo.pdgCode > 0;
    const int8_t charge = isMatter ? -1 : 1;
    const auto bachelor = tracks.rawIteratorAt(daughterTrackIds[0]);
    if (bachelor.sign() != charge) {
      return false;
    }
    const auto omegaPosTrack = tracks.rawIteratorAt(daughterTrackIds[isMatter ? 1 : 2]);
    const auto omegaNegTrack = tracks.rawIteratorAt(daughterTrackIds[isMatter ? 2 : 1]);
    const auto lambdaPosTrack = tracks.rawIteratorAt(daughterTrackIds[isMatter ? 3 : 4]);
    const auto lambdaNegTrack = tracks.rawIteratorAt(daughterTrackIds[isMatter ? 4 : 3]);
    const auto kaon = tracks.rawIteratorAt(daughterTrackIds[5]);
    if (!helper.isSelectedKaon(kaon, charge)) {
      return false;
    }
    const int64_t collisionId = selectFindableCollision(kaon);
    if (collisionId < 0) {
      return false;
    }
    const auto collision = collisions.rawIteratorAt(collisionId);
    const auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    initCCDB(bc);

    BuiltOmegaCandidate omega;
    if (!helper.buildOmega(collision, omegaPosTrack, omegaNegTrack, bachelor, omega)) {
      return false;
    }
    fillOmegaQA(omega);
    BuiltLambdaCandidate lambda;
    if (!helper.buildLambda(collision, lambdaPosTrack, lambdaNegTrack, charge, lambda)) {
      return false;
    }
    fillLambdaQA(lambda);
    DoubleOmegaCandidate cand;
    if (!helper.buildDoubleOmega({collision.posX(), collision.posY(), collision.posZ()}, omega, lambda, DoubleOmegaBuilderHelper::buildKaon(kaon), cand)) {
      return false;
    }
    logVertexComparison(collision, cand, omega, mcInfo);
    writeMCCandidate(cand, mcInfo, true);
    return true;
  }

  template <class C>
  bool acceptCollision(C const& collision, aod::BCsWithTimestamps const&)
  {
    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    initCCDB(bc);

    if (cfgApplyEventSelection &&
        (!collision.sel8() ||
         std::abs(collision.posZ()) > zVtxMax ||
         !collision.selection_bit(aod::evsel::kNoITSROFrameBorder) ||
         !collision.selection_bit(aod::evsel::kNoTimeFrameBorder))) {
      return false;
    }
    if (cfgSkimmedProcessing) {
      zorro.isSelected(bc.globalBC());
    }
    histos.fill(HIST("QA/zVtx"), collision.posZ());
    return true;
  }

  void mix(CollisionCandidates const& reference, CollisionCandidates const& omegaSource,
           CollisionCandidates const& lambdaSource, CollisionCandidates const& kaonSource, MixingType mixingType)
  {
    if ((mixingOpts.mixingTypes & (1 << (mixingType - 1))) == 0) {
      return;
    }
    helper.combine(reference, omegaSource, lambdaSource, kaonSource, [&](DoubleOmegaCandidate const& cand, auto const&...) {
      histos.fill(HIST("Mixing/hMixedCandidates"), mixingType);
      writeMixedCandidate(cand, mixingType);
    });
  }

  // A mixed combination of the candidates of up to three collisions, built with respect to the primary
  // vertex and in the magnetic field of the reference collision.
  struct MixingJob {
    int64_t reference = -1;
    int64_t omegaSource = -1;
    int64_t lambdaSource = -1;
    int64_t kaonSource = -1;
    bool mirrorKaons = false; // Kaons from a collision recorded with the opposite field.
    MixingType type = kSameEvent;
  };

  // Two candidates from one collision and one from the other, in both directions. The collision
  // providing two candidates is the reference one. With opposite fields only the kaon is mixed.
  static void addPairJobs(std::vector<MixingJob>& jobs, int64_t collision0, int64_t collision1, FieldRelation relation)
  {
    if (relation == FieldRelation::kSame) {
      jobs.push_back({.reference = collision0, .omegaSource = collision1, .lambdaSource = collision0, .kaonSource = collision0, .mirrorKaons = false, .type = kMixedOmega});
      jobs.push_back({.reference = collision1, .omegaSource = collision0, .lambdaSource = collision1, .kaonSource = collision1, .mirrorKaons = false, .type = kMixedOmega});
      jobs.push_back({.reference = collision0, .omegaSource = collision0, .lambdaSource = collision1, .kaonSource = collision0, .mirrorKaons = false, .type = kMixedLambda});
      jobs.push_back({.reference = collision1, .omegaSource = collision1, .lambdaSource = collision0, .kaonSource = collision1, .mirrorKaons = false, .type = kMixedLambda});
    }
    const bool mirrorKaons = relation == FieldRelation::kOpposite;
    jobs.push_back({.reference = collision0, .omegaSource = collision0, .lambdaSource = collision0, .kaonSource = collision1, .mirrorKaons = mirrorKaons, .type = kMixedKaon});
    jobs.push_back({.reference = collision1, .omegaSource = collision1, .lambdaSource = collision1, .kaonSource = collision0, .mirrorKaons = mirrorKaons, .type = kMixedKaon});
  }

  // All the assignments of the Omega, Lambda and kaon to three different collisions, with the Omega and
  // Lambda from collisions recorded with the same field. The collision providing the Omega is the
  // reference one.
  static void addTripleJobs(std::vector<MixingJob>& jobs, std::array<int64_t, 3> const& collisions, std::array<float, 3> const& bz)
  {
    std::array<int, 3> roles{0, 1, 2}; // Sources of the Omega, Lambda and kaon.
    do {
      const auto [omega, lambda, kaon] = roles;
      const auto kaonRelation = fieldRelation(bz[omega], bz[kaon]);
      if (fieldRelation(bz[omega], bz[lambda]) != FieldRelation::kSame || kaonRelation == FieldRelation::kIncompatible) {
        continue;
      }
      jobs.push_back({.reference = collisions[omega], .omegaSource = collisions[omega], .lambdaSource = collisions[lambda], .kaonSource = collisions[kaon], .mirrorKaons = kaonRelation == FieldRelation::kOpposite, .type = kMixedAll});
    } while (std::next_permutation(roles.begin(), roles.end()));
  }

  // Builds the mixed combinations grouped by the field of the reference collision, so that the field is
  // switched as few times as possible.
  void runMixingJobs(std::vector<MixingJob>& jobs, std::unordered_map<int64_t, CollisionCandidates> const& candidatesPerCollision)
  {
    std::stable_sort(jobs.begin(), jobs.end(), [&](MixingJob const& job0, MixingJob const& job1) {
      return candidatesPerCollision.at(job0.reference).bz < candidatesPerCollision.at(job1.reference).bz;
    });
    std::unordered_map<int64_t, CollisionCandidates> mirroredKaonsPerCollision;
    for (const auto& job : jobs) {
      const auto& reference = candidatesPerCollision.at(job.reference);
      initCCDBForDerived(reference.runNumber, reference.bz);
      const auto& kaons = candidatesPerCollision.at(job.kaonSource);
      if (job.mirrorKaons) {
        auto mirrored = mirroredKaonsPerCollision.find(job.kaonSource);
        if (mirrored == mirroredKaonsPerCollision.end()) {
          mirrored = mirroredKaonsPerCollision.emplace(job.kaonSource, DoubleOmegaBuilderHelper::mirroredKaons(kaons)).first;
        }
        mix(reference, candidatesPerCollision.at(job.omegaSource), candidatesPerCollision.at(job.lambdaSource), mirrored->second, job.type);
      } else {
        mix(reference, candidatesPerCollision.at(job.omegaSource), candidatesPerCollision.at(job.lambdaSource), kaons, job.type);
      }
    }
  }

  void processData(Collisions const& collision,
                   TracksFull const& tracks,
                   aod::V0s const& v0s,
                   aod::Cascades const& cascades,
                   aod::BCsWithTimestamps const& bcs)
  {
    if (!acceptCollision(collision, bcs)) {
      return;
    }
    const auto candidates = buildCollisionCandidates(collision, tracks, cascades, v0s, true);
    helper.combine(candidates, candidates, candidates, candidates,
                   [&](DoubleOmegaCandidate const& cand, auto const&...) { writeDataCandidate(cand); });
  }
  PROCESS_SWITCH(doubleOmegaTreeCreator, processData, "Reconstruct Omega + Lambda + kaon from raw V0/cascade indices", true);

  void processDataFromCascades(Collisions const& collision,
                               TracksFull const& tracks,
                               FullCascades const& cascades,
                               aod::BCsWithTimestamps const& bcs)
  {
    if (acceptCollision(collision, bcs)) {
      fillFromCascades(collision, tracks, cascades);
    }
  }
  PROCESS_SWITCH(doubleOmegaTreeCreator, processDataFromCascades, "Reconstruct Omega + Lambda + kaon from two cascade rows", false);

  // Omega and Lambda candidates of a collision from the V0s and cascades of doubleOmegaTrackIndexSkimCreator, with
  // skimHelper (no track selections, see skimOpts); the direct kaons with helper, as in buildCollisionCandidates.
  // A skim V0 has one mass hypothesis (sign), so it gives a Lambda or an anti-Lambda, not both.
  // BDT scores of the skim (DOmegaV0Mls, DOmegaCascadeMls): skimOpts.minCascadeBdtScore on the cascades,
  // skimOpts.minV0BdtScore on the direct Lambdas only (the Lambda of a selected cascade is kept).
  // Many cascades share a V0 or a bachelor: each V0 is fitted and each bachelor selected once per collision
  // (skimLambdaCache, skimBachelorCache), with the same result as skimHelper.buildOmega on every cascade.
  template <class C, class T, class Cascades, class V0s>
  CollisionCandidates buildSkimCollisionCandidates(C const& collision, T const& tracks, Cascades const& cascades, V0s const& v0s)
  {
    CollisionCandidates candidates;
    candidates.primaryVertex = {collision.posX(), collision.posY(), collision.posZ()};
    for (auto& cache : skimLambdaCache) {
      cache.clear();
    }
    skimBachelorCache.clear();
    auto cachedLambda = [&](auto const& v0, int8_t charge) -> BuiltLambdaCandidate const* {
      auto [entry, isNew] = skimLambdaCache[DoubleOmegaBuilderHelper::chargeIndex(charge)].try_emplace(v0.globalIndex());
      if (isNew) {
        BuiltLambdaCandidate lambda;
        if (skimHelper.buildLambda(collision, v0.template posTrack_as<T>(), v0.template negTrack_as<T>(), charge, lambda)) {
          entry->second = lambda;
        }
      }
      return entry->second ? &*entry->second : nullptr;
    };

    for (const auto& cascade : cascades) {
      if (cascade.bdtScore() < skimOpts.minCascadeBdtScore) {
        continue;
      }
      const auto bachelor = cascade.template bachelor_as<T>();
      auto [bachelorEntry, isNewBachelor] = skimBachelorCache.try_emplace(bachelor.globalIndex());
      if (isNewBachelor) {
        float dcaXYBachelor = -999.f;
        if (skimHelper.selectBachelor(collision, bachelor, dcaXYBachelor)) {
          bachelorEntry->second = dcaXYBachelor;
        }
      }
      if (!bachelorEntry->second) {
        continue;
      }
      const auto* lambda = cachedLambda(cascade.template v0_as<aod::DOmegaV0sWithMl>(), static_cast<int8_t>(bachelor.sign()));
      if (lambda == nullptr) {
        continue;
      }
      BuiltOmegaCandidate omega;
      if (skimHelper.buildOmegaFromLambda(*lambda, bachelor, *bachelorEntry->second, omega)) {
        candidates.omegas.push_back(omega);
      }
    }
    if (candidates.omegas.empty()) {
      return candidates;
    }
    for (const auto& v0 : v0s) {
      if (v0.bdtScore() < skimOpts.minV0BdtScore) { // V0 stored only for a cascade (candMlOpts of the skim)
        continue;
      }
      const auto charge = static_cast<int8_t>(-v0.sign()); // Lambda (sign +1): charge -1, as the Omega- it is paired with
      if (const auto* lambda = cachedLambda(v0, charge)) {
        candidates.lambdas[DoubleOmegaBuilderHelper::chargeIndex(charge)].push_back(*lambda);
      }
    }
    for (const int8_t charge : {int8_t{-1}, int8_t{1}}) {
      for (const auto& track : tracks) {
        if (helper.isSelectedKaon(track, charge)) {
          candidates.kaons[DoubleOmegaBuilderHelper::chargeIndex(charge)].push_back(DoubleOmegaBuilderHelper::buildKaon(track));
        }
      }
    }
    fillCandidateQA(candidates);
    return candidates;
  }

  // Fits only the Omega + Lambda + kaon combinations that can be written, with the same
  // result as helper.combine followed by the selection of onCandidate:
  //  - the true ones, from the Omegas, Lambdas and kaons with a double-Omega mother (one pass over each list instead
  //    of one over all the combinations, whose number grows as the product of the three in central collisions);
  //  - with storeBackground, each of the other combinations with probability fractionBackground, drawn before the
  //    fit (independent of it, so the stored background is distributed as when sampling after the fit): the sampled
  //    combinations are reached directly, with geometric gaps, without visiting the others.
  template <class OnCandidate>
  void combineTrueAndSampled(CollisionCandidates const& candidates, TracksFullMC const& tracks, aod::McParticles const& mcParticles,
                             OnCandidate const& onCandidate)
  {
    if (!mcOpts.storeSignal && !mcOpts.storeTwoOmegas && (!mcOpts.storeBackground || mcOpts.fractionBackground <= 0.f)) {
      return;
    }
    auto fitCandidate = [&](BuiltOmegaCandidate const& omega, BuiltLambdaCandidate const& lambda, BuiltKaonCandidate const& kaon) {
      if (DoubleOmegaBuilderHelper::sharesTracks(omega, lambda, kaon)) {
        return;
      }
      DoubleOmegaCandidate cand;
      if (helper.buildDoubleOmega(candidates.primaryVertex, omega, lambda, kaon, cand)) {
        onCandidate(cand, omega, lambda, kaon);
      }
    };

    for (const int8_t sign : {int8_t{-1}, int8_t{1}}) {
      std::vector<const BuiltOmegaCandidate*> omegas;
      std::vector<int64_t> omegaMothers;
      std::vector<int64_t> primaryOmegaIds;
      for (const auto& omega : candidates.omegas) {
        if (omega.sign == sign) {
          omegas.push_back(&omega);
          omegaMothers.push_back(getDoubleOmegaMotherId(omega, tracks, mcParticles));
          primaryOmegaIds.push_back(getPrimaryOmegaId(omega, tracks, mcParticles));
        }
      }
      const auto& lambdas = candidates.lambdas[DoubleOmegaBuilderHelper::chargeIndex(sign)];
      const auto& kaons = candidates.kaons[DoubleOmegaBuilderHelper::chargeIndex(sign)];
      if (omegas.empty() || lambdas.empty() || kaons.empty()) {
        continue;
      }
      std::vector<int64_t> lambdaMothers;
      std::vector<int64_t> kaonMothers;
      std::vector<int64_t> lambdaPrimaryOmegaMothers;
      std::vector<int64_t> kaonPrimaryOmegaMothers;
      for (const auto& lambda : lambdas) {
        lambdaMothers.push_back(getDoubleOmegaMotherId(lambda, sign, tracks, mcParticles));
        lambdaPrimaryOmegaMothers.push_back(getPrimaryOmegaMotherId(lambda, sign, tracks, mcParticles));
      }
      for (const auto& kaon : kaons) {
        kaonMothers.push_back(getDoubleOmegaMotherId(kaon, sign, tracks));
        kaonPrimaryOmegaMothers.push_back(getPrimaryOmegaMotherId(kaon, sign, tracks));
      }
      auto isTrueDoubleOmega = [&](std::size_t iOmega, std::size_t iLambda, std::size_t iKaon) {
        const int64_t motherId = omegaMothers[iOmega];
        return motherId >= 0 && motherId == lambdaMothers[iLambda] && motherId == kaonMothers[iKaon];
      };
      auto isTrueTwoOmegas = [&](std::size_t iOmega, std::size_t iLambda, std::size_t iKaon) {
        const int64_t omega1Id = primaryOmegaIds[iOmega];
        const int64_t omega2Id = lambdaPrimaryOmegaMothers[iLambda];
        return omega1Id >= 0 && omega2Id >= 0 && omega1Id != omega2Id && omega2Id == kaonPrimaryOmegaMothers[iKaon];
      };

      // True double-Omega combinations
      if (mcOpts.storeSignal) {
        std::vector<std::size_t> trueLambdas;
        std::vector<std::size_t> trueKaons;
        for (std::size_t iLambda = 0; iLambda < lambdas.size(); ++iLambda) {
          if (lambdaMothers[iLambda] != -1) {
            trueLambdas.push_back(iLambda);
          }
        }
        for (std::size_t iKaon = 0; iKaon < kaons.size(); ++iKaon) {
          if (kaonMothers[iKaon] != -1) {
            trueKaons.push_back(iKaon);
          }
        }
        for (std::size_t iOmega = 0; iOmega < omegas.size(); ++iOmega) {
          if (omegaMothers[iOmega] == -1) {
            continue;
          }
          for (const auto iLambda : trueLambdas) {
            for (const auto iKaon : trueKaons) {
              if (isTrueDoubleOmega(iOmega, iLambda, iKaon)) {
                fitCandidate(*omegas[iOmega], lambdas[iLambda], kaons[iKaon]);
              }
            }
          }
        }
      }

      // True two-primary-Omega (Omega1 + Omega2) combinations
      if (mcOpts.storeTwoOmegas) {
        std::vector<std::size_t> primaryOmegaLambdas;
        std::vector<std::size_t> primaryOmegaKaons;
        for (std::size_t iLambda = 0; iLambda < lambdas.size(); ++iLambda) {
          if (lambdaPrimaryOmegaMothers[iLambda] != -1) {
            primaryOmegaLambdas.push_back(iLambda);
          }
        }
        for (std::size_t iKaon = 0; iKaon < kaons.size(); ++iKaon) {
          if (kaonPrimaryOmegaMothers[iKaon] != -1) {
            primaryOmegaKaons.push_back(iKaon);
          }
        }
        for (std::size_t iOmega = 0; iOmega < omegas.size(); ++iOmega) {
          if (primaryOmegaIds[iOmega] == -1) {
            continue;
          }
          for (const auto iLambda : primaryOmegaLambdas) {
            for (const auto iKaon : primaryOmegaKaons) {
              if (isTrueTwoOmegas(iOmega, iLambda, iKaon)) {
                fitCandidate(*omegas[iOmega], lambdas[iLambda], kaons[iKaon]);
              }
            }
          }
        }
      }

      // Sampled background: combination index i = (iOmega * nLambdas + iLambda) * nKaons + iKaon
      const double fraction = mcOpts.fractionBackground;
      if (!mcOpts.storeBackground || fraction <= 0.) {
        continue;
      }
      const uint64_t nLambdas = lambdas.size();
      const uint64_t nKaons = kaons.size();
      const uint64_t nCombinations = static_cast<uint64_t>(omegas.size()) * nLambdas * nKaons;
      std::geometric_distribution<uint64_t> gap(std::clamp(fraction, 1.e-12, 0.999999));
      auto nextGap = [&]() -> uint64_t { return fraction >= 1. ? 0 : gap(mRandom); };
      for (uint64_t index = nextGap(); index < nCombinations; index += 1 + nextGap()) {
        const std::size_t iOmega = index / (nLambdas * nKaons);
        const std::size_t iLambda = (index / nKaons) % nLambdas;
        const std::size_t iKaon = index % nKaons;
        if ((mcOpts.storeSignal && isTrueDoubleOmega(iOmega, iLambda, iKaon)) ||
            (mcOpts.storeTwoOmegas && isTrueTwoOmegas(iOmega, iLambda, iKaon))) {
          continue; // already fitted above
        }
        fitCandidate(*omegas[iOmega], lambdas[iLambda], kaons[iKaon]);
      }
    }
  }

  // Calls function(v0s, cascades) with the V0s and cascades of a collision, bound to the tracks (and the cascades to the V0s)
  template <class V0s, class Cascades, class V0sPerCollision, class CascadesPerCollision, class Function>
  static decltype(auto) withCollisionV0sAndCascades(int64_t collisionId, TracksFullMC const& tracks, V0s const& v0s, Cascades const& cascades,
                                                    V0sPerCollision const& v0sPerCollision, CascadesPerCollision const& cascadesPerCollision,
                                                    Function const& function)
  {
    auto v0sThisCollision = v0s.sliceBy(v0sPerCollision, collisionId);
    auto cascadesThisCollision = cascades.sliceBy(cascadesPerCollision, collisionId);
    v0sThisCollision.bindExternalIndices(&tracks);
    cascadesThisCollision.bindExternalIndices(&tracks);
    cascadesThisCollision.bindExternalIndices(&v0s);
    return function(v0sThisCollision, cascadesThisCollision);
  }

  // MC candidates of a dataframe: buildCandidates(collision) gives the Omegas, Lambdas and kaons of a selected
  // collision; nV0s and nCascades are the input V0s and cascades of the dataframe (monitoring).
  template <class BuildCandidates>
  void runMC(CollisionsMC const& collisions, TracksFullMC const& tracks, aod::McParticles const& mcParticles,
             aod::BCsWithTimestamps const& bcs, int64_t nV0s, int64_t nCascades, BuildCandidates const& buildCandidates)
  {
    const auto start = std::chrono::steady_clock::now();
    reconstructedDoubleOmegaIds.clear();
    histos.fill(HIST("MC/hDoubleOmegaCandidates"), kCountInputV0s, nV0s);
    histos.fill(HIST("MC/hDoubleOmegaCandidates"), kCountInputCascades, nCascades);

    for (const auto& collision : collisions) {
      if (!acceptCollision(collision, bcs)) {
        continue;
      }
      const auto candidates = buildCandidates(collision);
      histos.fill(HIST("MC/hDoubleOmegaCandidates"), kCountOmegas, candidates.omegas.size());
      for (int iCharge = 0; iCharge < 2; ++iCharge) {
        histos.fill(HIST("MC/hDoubleOmegaCandidates"), kCountLambdas, candidates.lambdas[iCharge].size());
        histos.fill(HIST("MC/hDoubleOmegaCandidates"), kCountKaons, candidates.kaons[iCharge].size());
      }
      auto onCandidate =
        [&](DoubleOmegaCandidate const& cand, BuiltOmegaCandidate const& omega, BuiltLambdaCandidate const& lambda, BuiltKaonCandidate const& kaon) {
          histos.fill(HIST("MC/hDoubleOmegaCandidates"), kCountDoubleOmegas);
          DoubleOmegaMCInfo mcInfo;
          const auto daughterOrigins = getDaughterOrigins(tracks, mcParticles, omega, lambda, kaon);
          if (getMCInfo(mcInfo, omega, lambda, kaon, tracks, mcParticles)) {
            histos.fill(HIST("MC/hDoubleOmegaCandidates"), kCountTrue);
            histos.fill(HIST("MC/hMassDoubleOmega"), cand.mass, 1);
            if (mcOpts.storeSignal) {
              reconstructedDoubleOmegaIds.push_back(mcInfo.motherId);
              writeMCCandidate(cand, mcInfo, true, daughterOrigins);
            }
            return;
          }
          // Daughters from two or more double Omegas: only in the MC (several injected per collision), not background
          if (nDaughterDoubleOmegas(daughterOrigins.second) > 1) {
            histos.fill(HIST("MC/hDoubleOmegaCandidates"), kCountBackgroundSeveralDoubleOmegas);
            return;
          }
          if (getTwoOmegasMCInfo(mcInfo, omega, lambda, kaon, tracks, mcParticles)) {
            histos.fill(HIST("MC/hDoubleOmegaCandidates"), kCountTwoOmegas);
            histos.fill(HIST("MC/hMassDoubleOmega"), cand.mass, 2);
            if (mcOpts.storeTwoOmegas) {
              histos.fill(HIST("MC/hDoubleOmegaCandidates"), kCountTwoOmegasStored);
              writeMCCandidate(cand, mcInfo, true, daughterOrigins);
            }
            return;
          }
          // Daughters from two or more double Omegas: only in the MC (several injected per collision), not background
          if (nDaughterDoubleOmegas(daughterOrigins.second) > 1) {
            histos.fill(HIST("MC/hDoubleOmegaCandidates"), kCountBackgroundSeveralDoubleOmegas);
            return;
          }
          histos.fill(HIST("MC/hDoubleOmegaCandidates"), kCountBackground);
          histos.fill(HIST("MC/hMassDoubleOmega"), cand.mass, 0);
          if (mcOpts.storeBackground) {
            histos.fill(HIST("MC/hDoubleOmegaCandidates"), kCountBackgroundStored);
            writeMCCandidate(cand, DoubleOmegaMCInfo{}, true, daughterOrigins);
          }
        };
      combineTrueAndSampled(candidates, tracks, mcParticles, onCandidate);
    }
    if (mcOpts.storeSignal) {
      for (const auto& mcParticle : mcParticles) {
        DoubleOmegaMCInfo mcInfo;
        if (!getGeneratedMCInfo(mcInfo, mcParticle, mcParticles)) {
          continue;
        }

        if (std::find(reconstructedDoubleOmegaIds.begin(), reconstructedDoubleOmegaIds.end(), mcInfo.motherId) != reconstructedDoubleOmegaIds.end()) {
          continue;
        }
        writeMCCandidate(DoubleOmegaCandidate{}, mcInfo, false);
      }
    }

    const double processingTime = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
    histos.fill(HIST("Timing/hProcessingTime"), processingTime);
    histos.fill(HIST("Timing/hProcessingTimeVsCascades"), nCascades, processingTime);
    histos.fill(HIST("Timing/hProcessingTimeVsTracks"), tracks.size(), processingTime);
    histos.fill(HIST("Timing/hTotals"), 0);
    histos.fill(HIST("Timing/hTotals"), 1, processingTime / 1000.);
  }

  void processMC(CollisionsMC const& collisions,
                 TracksFullMC const& tracks,
                 aod::V0s const& v0s,
                 aod::Cascades const& cascades,
                 aod::McParticles const& mcParticles,
                 aod::BCsWithTimestamps const& bcs)
  {
    runMC(collisions, tracks, mcParticles, bcs, v0s.size(), cascades.size(), [&](auto const& collision) {
      const auto tracksThisCollision = tracks.sliceBy(tracksPerCollision, collision.globalIndex());
      return withCollisionV0sAndCascades(collision.globalIndex(), tracks, v0s, cascades, rawV0sPerCollision, rawCascadesPerCollision,
                                         [&](auto const& v0sThisCollision, auto const& cascadesThisCollision) {
                                           return buildCollisionCandidates(collision, tracksThisCollision, cascadesThisCollision, v0sThisCollision, true);
                                         });
    });
  }
  PROCESS_SWITCH(doubleOmegaTreeCreator, processMC, "Reconstruct and truth-match Omega + Lambda + kaon in MC", false);

  // As processMC, with the V0s and cascades of doubleOmegaTrackIndexSkimCreator (processCandidates, in the same
  // workflow) instead of aod::V0s and aod::Cascades
  void processMCFromSkim(CollisionsMC const& collisions,
                         TracksFullMC const& tracks,
                         aod::DOmegaV0sWithMl const& v0s,
                         aod::DOmegaCascadesWithMl const& cascades,
                         aod::McParticles const& mcParticles,
                         aod::BCsWithTimestamps const& bcs)
  {
    runMC(collisions, tracks, mcParticles, bcs, v0s.size(), cascades.size(), [&](auto const& collision) {
      const auto tracksThisCollision = tracks.sliceBy(tracksPerCollision, collision.globalIndex());
      return withCollisionV0sAndCascades(collision.globalIndex(), tracks, v0s, cascades, skimV0sMlPerCollision, skimCascadesMlPerCollision,
                                         [&](auto const& v0sThisCollision, auto const& cascadesThisCollision) {
                                           return buildSkimCollisionCandidates(collision, tracksThisCollision, cascadesThisCollision, v0sThisCollision);
                                         });
    });
  }
  PROCESS_SWITCH(doubleOmegaTreeCreator, processMCFromSkim, "processMC with the V0s and cascades of doubleOmegaTrackIndexSkimCreator (DOmegaV0s, DOmegaCascades, with the BDT scores of DOmegaV0Mls, DOmegaCascadeMls)", false);

  // Check of the mass pre-selection of doubleOmegaTrackIndexSkimCreator: for each skim V0 and cascade, the mass from
  // the momenta at the innermost update (as in the skim) and after the loose fit at the decay vertex (skimHelper,
  // no mass, PID or DCA selection), with the MC truth. Run the skim with candOpts.lambdaMassWindow and
  // candOpts.omegaMassWindow negative, so that the pre-selection can be applied offline.
  void processPrefilterMassMC(CollisionsMC const& collisions,
                              TracksFullMC const& tracks,
                              aod::DOmegaV0s const& v0s,
                              aod::DOmegaCascades const& cascades,
                              aod::McParticles const& mcParticles,
                              aod::BCsWithTimestamps const& bcs)
  {
    constexpr float Invalid = -999.f;
    const auto momentum = [](auto const& track) { return std::array<float, 3>{track.px(), track.py(), track.pz()}; };
    const auto motherPdg = [&](int64_t label) {
      for (const auto& mother : mcParticles.rawIteratorAt(label).template mothers_as<aod::McParticles>()) {
        return mother.pdgCode();
      }
      return 0;
    };
    // Lambda detector map of a skim V0 (proton: positive track for a Lambda, v0Sign > 0)
    const auto v0DetectorMap = [](auto const& posTrack, auto const& negTrack, int8_t v0Sign) {
      const uint32_t posMap = DoubleOmegaBuilderHelper::detectorMap(posTrack);
      const uint32_t negMap = DoubleOmegaBuilderHelper::detectorMap(negTrack);
      return v0Sign > 0 ? lambdaDetectorMap(posMap, negMap) : lambdaDetectorMap(negMap, posMap);
    };
    const auto keep = [&](bool isTrue) { return isTrue || prefilterOpts.fractionBackground >= 1.f || mUniform(mRandom) < prefilterOpts.fractionBackground; };

    for (const auto& collision : collisions) {
      if (!acceptCollision(collision, bcs)) {
        continue;
      }
      auto v0sThisCollision = v0s.sliceBy(skimV0sPerCollision, collision.globalIndex());
      auto cascadesThisCollision = cascades.sliceBy(skimCascadesPerCollision, collision.globalIndex());
      v0sThisCollision.bindExternalIndices(&tracks);
      cascadesThisCollision.bindExternalIndices(&tracks);
      cascadesThisCollision.bindExternalIndices(&v0s);

      // Lambda IU mass of a skim V0 (proton: positive track for a Lambda) and its IU momenta
      const auto v0MassIU = [&](auto const& posTrack, auto const& negTrack, int8_t v0Sign) {
        const bool isMatter = v0Sign > 0;
        return RecoDecay::m(std::array{momentum(posTrack), momentum(negTrack)},
                            std::array{isMatter ? o2::constants::physics::MassProton : o2::constants::physics::MassPionCharged,
                                       isMatter ? o2::constants::physics::MassPionCharged : o2::constants::physics::MassProton});
      };

      for (const auto& v0 : v0sThisCollision) {
        const auto posTrack = v0.template posTrack_as<TracksFullMC>();
        const auto negTrack = v0.template negTrack_as<TracksFullMC>();
        const auto charge = static_cast<int8_t>(-v0.sign()); // charge of the Omega the Lambda goes with
        const int64_t label = getLambdaMCLabel(posTrack, negTrack, charge);
        if (!keep(label >= 0)) {
          continue;
        }
        const float massIU = v0MassIU(posTrack, negTrack, v0.sign());
        BuiltLambdaCandidate lambda;
        const bool fitted = skimHelper.buildLambda<true>(collision, posTrack, negTrack, charge, lambda);
        dOmegaPrefilter(false, v0.sign(), RecoDecay::pt(momentum(posTrack), momentum(negTrack)),
                        massIU, massIU,
                        fitted ? lambda.candidate.mass : Invalid,
                        fitted ? std::hypot(lambda.decayVertex[0], lambda.decayVertex[1]) : Invalid,
                        static_cast<uint8_t>(static_cast<int>(posTrack.hasITS()) + static_cast<int>(negTrack.hasITS())),
                        static_cast<uint16_t>(v0DetectorMap(posTrack, negTrack, v0.sign())),
                        label >= 0, label >= 0 ? motherPdg(label) : 0);
      }

      for (const auto& cascade : cascadesThisCollision) {
        const auto v0 = cascade.template v0_as<aod::DOmegaV0s>();
        const auto posTrack = v0.template posTrack_as<TracksFullMC>();
        const auto negTrack = v0.template negTrack_as<TracksFullMC>();
        const auto bachelor = cascade.template bachelor_as<TracksFullMC>();
        const int64_t label = getOmegaMCLabel(posTrack, negTrack, bachelor, cascade.sign(), mcParticles);
        if (!keep(label >= 0)) {
          continue;
        }
        const auto lambdaMomentum = RecoDecay::pVec(momentum(posTrack), momentum(negTrack));
        const float massIU = RecoDecay::m(std::array{lambdaMomentum, momentum(bachelor)},
                                          std::array{o2::constants::physics::MassLambda0, o2::constants::physics::MassKaonCharged});
        BuiltOmegaCandidate omega;
        const bool fitted = skimHelper.buildOmega<true>(collision, posTrack, negTrack, bachelor, omega);
        dOmegaPrefilter(true, cascade.sign(), RecoDecay::pt(RecoDecay::pVec(lambdaMomentum, momentum(bachelor))),
                        massIU, v0MassIU(posTrack, negTrack, v0.sign()),
                        fitted ? omega.massOmega : Invalid,
                        fitted ? std::hypot(omega.x, omega.y) : Invalid,
                        static_cast<uint8_t>(static_cast<int>(posTrack.hasITS()) + static_cast<int>(negTrack.hasITS()) + static_cast<int>(bachelor.hasITS())),
                        static_cast<uint16_t>(omegaDetectorMap(DoubleOmegaBuilderHelper::detectorMap(bachelor), v0DetectorMap(posTrack, negTrack, v0.sign()))),
                        label >= 0, label >= 0 ? motherPdg(label) : 0);
      }
    }
  }
  PROCESS_SWITCH(doubleOmegaTreeCreator, processPrefilterMassMC, "Mass pre-selection check of the V0s and cascades of doubleOmegaTrackIndexSkimCreator (DOmegaPrefilter, MC)", false);

  // Collision of the first row (V0 or cascade) whose tracks, rowTrackIds(row), include the daughter tracks
  // daughterTrackIds[first, last), whatever their order; nullopt if none
  template <class Rows, class RowTrackIds>
  static std::optional<int64_t> findRowWithTracks(Rows const& rows, RowTrackIds const& rowTrackIds, DaughterTrackIds const& daughterTrackIds,
                                                  int first, int last)
  {
    for (const auto& row : rows) {
      const auto trackIds = rowTrackIds(row);
      if (std::all_of(daughterTrackIds.begin() + first, daughterTrackIds.begin() + last,
                      [&](int trackId) { return std::find(trackIds.begin(), trackIds.end(), trackId) != trackIds.end(); })) {
        return row.collisionId();
      }
    }
    return std::nullopt;
  }

  // Collisions of the cascade made of the Omega tracks (daughterTrackIds 0-2) and of the V0 made of the direct-Lambda
  // tracks (daughterTrackIds 3-4), nullopt if not in the tables
  template <class Cascades, class V0s>
  static std::pair<std::optional<int64_t>, std::optional<int64_t>> findCascadeAndV0(Cascades const& cascades, V0s const& v0s,
                                                                                    DaughterTrackIds const& daughterTrackIds)
  {
    const auto cascadeTrackIds = [&](auto const& cascade) {
      const auto cascadeV0 = v0s.rawIteratorAt(cascade.v0Id());
      return std::array<int64_t, 3>{cascadeV0.posTrackId(), cascadeV0.negTrackId(), cascade.bachelorId()};
    };
    const auto v0TrackIds = [](auto const& v0) { return std::array<int64_t, 2>{v0.posTrackId(), v0.negTrackId()}; };
    return {findRowWithTracks(cascades, cascadeTrackIds, daughterTrackIds, kDauOmegaKaon, kDauDirectLambdaPr),
            findRowWithTracks(v0s, v0TrackIds, daughterTrackIds, kDauDirectLambdaPr, kDauDirectKaon)};
  }

  // Exclusive category of a track (kCatTpcOnly ... kCatTpcItsTof), -1 for a track with neither ITS nor TPC.
  // A track without TPC is ITS only (TOF needs the TPC); TRD is ignored.
  template <class Track>
  static int findableTrackCategory(Track const& track)
  {
    if (!track.hasTPC()) {
      return track.hasITS() ? kCatItsOnly : -1;
    }
    if (track.hasITS()) {
      return track.hasTOF() ? kCatTpcItsTof : kCatTpcIts;
    }
    return track.hasTOF() ? kCatTpcTof : kCatTpcOnly;
  }

  // Fills MC/hFindableTrackCategories (each daughter track) and MC/hFindableCandidateCategories (the candidate,
  // in the category of its daughter with the least information)
  template <class Tracks>
  void fillFindableCategories(Tracks const& tracks, DaughterTrackIds const& daughterTrackIds, float doubleOmegaPt)
  {
    std::array<int, kNFindableDaughters> categories{};
    int candidateCategory = kNFindableTrackCategories;
    for (int iDaughter = 0; iDaughter < kNFindableDaughters; ++iDaughter) {
      const int category = findableTrackCategory(tracks.rawIteratorAt(daughterTrackIds[iDaughter]));
      categories[iDaughter] = category;
      histos.fill(HIST("MC/hFindableTrackCategories"), doubleOmegaPt, kCatAll);
      histos.fill(HIST("MC/hFindableTrackComposition"), iDaughter, kCatAll, doubleOmegaPt);
      if (category < 0) {
        continue;
      }
      histos.fill(HIST("MC/hFindableTrackCategories"), doubleOmegaPt, category);
      histos.fill(HIST("MC/hFindableTrackComposition"), iDaughter, category, doubleOmegaPt);
      if (category != kCatTpcOnly) {
        histos.fill(HIST("MC/hFindableTrackCategories"), doubleOmegaPt, kCatNonTpcOnly);
        histos.fill(HIST("MC/hFindableTrackComposition"), iDaughter, kCatNonTpcOnly, doubleOmegaPt);
      }
      candidateCategory = std::min(candidateCategory, category);
    }

    // Daughters that set the category of the candidate (bit i: FindableDaughter i), 0 if no daughter has a category
    int lowestMask = 0;
    for (int iDaughter = 0; iDaughter < kNFindableDaughters; ++iDaughter) {
      if (categories[iDaughter] == candidateCategory) {
        lowestMask |= 1 << iDaughter;
      }
    }
    histos.fill(HIST("MC/hFindableCandidateCategories"), doubleOmegaPt, kCatAll);
    histos.fill(HIST("MC/hFindableCandidateComposition"), lowestMask, kCatAll, doubleOmegaPt);
    if (candidateCategory < kCatNonTpcOnly) {
      histos.fill(HIST("MC/hFindableCandidateCategories"), doubleOmegaPt, candidateCategory);
      histos.fill(HIST("MC/hFindableCandidateComposition"), lowestMask, candidateCategory, doubleOmegaPt);
      if (candidateCategory != kCatTpcOnly) {
        histos.fill(HIST("MC/hFindableCandidateCategories"), doubleOmegaPt, kCatNonTpcOnly);
        histos.fill(HIST("MC/hFindableCandidateComposition"), lowestMask, kCatNonTpcOnly, doubleOmegaPt);
      }
    }
  }

  // skimCascades, skimV0s: tables of doubleOmegaTrackIndexSkimCreator (processFindableTracksWithSkim), nullptr otherwise
  void runFindableTracks(soa::Join<aod::Collisions, aod::McCollisionLabels> const& collisions,
                         TracksFullMC const& tracks,
                         aod::Cascades const& cascades,
                         aod::V0s const& v0s,
                         aod::McParticles const& mcParticles,
                         aod::DOmegaCascades const* skimCascades,
                         aod::DOmegaV0s const* skimV0s)
  {
    std::unordered_map<int64_t, std::vector<int64_t>> tracksPerMcParticle; // Filled at the first double Omega
    for (const auto& mcParticle : mcParticles) {
      if (std::abs(mcParticle.pdgCode()) != kDoubleOmegaPdg) {
        continue;
      }
      histos.fill(HIST("MC/generatedAndFindable"), kAllGenerated);

      const int sign = mcParticle.pdgCode() > 0 ? 1 : -1;
      // First stage: double-Omega -> Omega + Lambda + kaon.
      const auto [omegaId, directLambdaId, directKaonId] =
        findDaughters(mcParticle, std::array{sign * PDG_t::kOmegaMinus, sign * PDG_t::kLambda0, -sign * PDG_t::kKPlus});
      if (omegaId < 0 || directLambdaId < 0 || directKaonId < 0) {
        continue;
      }
      histos.fill(HIST("MC/generatedAndFindable"), kOmegaLambdaKaon);

      // Second stage: Omega -> Lambda + kaon, giving two Lambdas and two kaons.
      const auto [omegaLambdaId, omegaKaonId] = findDaughters(mcParticles.rawIteratorAt(omegaId), std::array{sign * PDG_t::kLambda0, -sign * PDG_t::kKPlus});
      if (omegaLambdaId < 0 || omegaKaonId < 0) {
        continue;
      }
      histos.fill(HIST("MC/generatedAndFindable"), kTwoLambdasTwoKaons);

      // Third stage: both Lambdas -> proton + pion.
      const auto lambdaFinalState = [&](int64_t lambdaId) {
        return findDaughters(mcParticles.rawIteratorAt(lambdaId), std::array{sign * PDG_t::kProton, -sign * PDG_t::kPiPlus});
      };
      const auto omegaLambdaFinalStateIds = lambdaFinalState(omegaLambdaId);
      const auto directLambdaFinalStateIds = lambdaFinalState(directLambdaId);
      if (!foundAll(omegaLambdaFinalStateIds) || !foundAll(directLambdaFinalStateIds)) {
        continue;
      }
      histos.fill(HIST("MC/generatedAndFindable"), kFinalState);

      const std::array<int64_t, kNFindableDaughters> finalStateIds{
        omegaKaonId,
        omegaLambdaFinalStateIds[0],
        omegaLambdaFinalStateIds[1],
        directLambdaFinalStateIds[0],
        directLambdaFinalStateIds[1],
        directKaonId};
      // Match by generated daughter, independently of reconstructed collision association: the first track of each
      // daughter, and the first one passing the track selection.
      if (tracksPerMcParticle.empty()) {
        for (const auto& track : tracks) {
          if (track.has_mcParticle()) {
            tracksPerMcParticle[track.mcParticleId()].push_back(track.globalIndex());
          }
        }
      }
      DaughterTrackIds daughterTrackIds{};
      DaughterTrackIds selectedTrackIds{};
      daughterTrackIds.fill(-1);
      selectedTrackIds.fill(-1);
      for (int iDaughter = 0; iDaughter < kNFindableDaughters; ++iDaughter) {
        const auto daughterTracks = tracksPerMcParticle.find(finalStateIds[iDaughter]);
        if (daughterTracks == tracksPerMcParticle.end()) {
          continue;
        }
        daughterTrackIds[iDaughter] = static_cast<int>(daughterTracks->second.front());
        for (const auto trackId : daughterTracks->second) {
          if (helper.selectTrack(tracks.rawIteratorAt(trackId))) {
            selectedTrackIds[iDaughter] = static_cast<int>(trackId);
            break;
          }
        }
      }
      auto printDaughterTracks = [&](const char* tag) {
        LOG(debug) << "---------------------------------------- " << tag;
        for (std::size_t iDaughter = 0; iDaughter < daughterTrackIds.size(); ++iDaughter) {
          LOG(debug) << "+++++++";
          const auto daughterTrack = tracks.rawIteratorAt(daughterTrackIds[iDaughter]);
          const auto daughterMCParticle = daughterTrack.mcParticle_as<aod::McParticles>();
          LOG(debug) << "Dau" << iDaughter + 1
                     << ": hasITS = " << daughterTrack.hasITS()
                     << ", hasTPC = " << daughterTrack.hasTPC()
                     << ", hasTOF = " << daughterTrack.hasTOF()
                     << ", hasTRD = " << daughterTrack.hasTRD()
                     << ", isITSAfterburner = " << daughterTrack.isITSAfterburner();
          LOG(debug) << "Dau" << iDaughter + 1
                     << ": eta = " << daughterTrack.eta()
                     << ", pt = " << daughterTrack.pt()
                     << ", CollisionID = " << daughterTrack.collisionId()
                     << ", production point = (" << daughterMCParticle.vx()
                     << ", " << daughterMCParticle.vy()
                     << ", " << daughterMCParticle.vz() << ") cm";
        }
      };

      const auto found = [](int trackId) { return trackId >= 0; };
      const bool allDaughtersReconstructed = std::all_of(daughterTrackIds.begin(), daughterTrackIds.end(), found);
      const bool allDaughtersSelected = std::all_of(selectedTrackIds.begin(), selectedTrackIds.end(), found);
      if (allDaughtersReconstructed) {
        histos.fill(HIST("MC/generatedAndFindable"), kFindable);
        fillFindableCategories(tracks, daughterTrackIds, mcParticle.pt());
        const auto [cascadeCollisionId, directLambdaCollisionId] = findCascadeAndV0(cascades, v0s, daughterTrackIds);

        // The same with the V0s and cascades of doubleOmegaTrackIndexSkimCreator (tracks selected by the track BDT)
        if (skimCascades != nullptr && skimV0s != nullptr) {
          const auto [skimCascadeCollisionId, skimDirectLambdaCollisionId] = findCascadeAndV0(*skimCascades, *skimV0s, daughterTrackIds);
          // No track selection on top: the skim tracks are already selected by the track BDT
          if (skimCascadeCollisionId && skimDirectLambdaCollisionId) {
            histos.fill(HIST("MC/generatedAndFindable"), kFindableSkimCascadeAndV0);
          }
        }

        if (cascadeCollisionId && directLambdaCollisionId) {
          histos.fill(HIST("MC/generatedAndFindable"), kFindableCascadeAndV0);
          if (allDaughtersSelected) {
            histos.fill(HIST("MC/generatedAndFindable"), kFindableCascadeAndV0SelectedTracks);
          }
          const auto directKaonTrack = tracks.rawIteratorAt(daughterTrackIds[kDauDirectKaon]);
          LOG(debug) << "Findable collision IDs: cascade = " << *cascadeCollisionId
                     << ", direct Lambda = " << *directLambdaCollisionId
                     << ", direct kaon = " << directKaonTrack.collisionId();
          if (*cascadeCollisionId == *directLambdaCollisionId && *cascadeCollisionId == directKaonTrack.collisionId()) {
            LOG(debug) << "All findable daughter tracks are in the same collision.";
          }
          printDaughterTracks("findable cascade and V0");
        }
      }
      if (allDaughtersSelected) {
        histos.fill(HIST("MC/generatedAndFindable"), kFindableSelectedTracks);
        printDaughterTracks("findable selected tracks");
        DoubleOmegaMCInfo mcInfo;
        if (!getGeneratedMCInfo(mcInfo, mcParticle, mcParticles)) {
          continue;
        }
        const bool isReco = fillFromSelectedTracks(collisions, tracks, selectedTrackIds, mcInfo);
        if (!isReco) {
          writeMCCandidate(DoubleOmegaCandidate{}, mcInfo, false);
        }
      }
    }
  }

  void processFindableTracks(soa::Join<aod::Collisions, aod::McCollisionLabels> const& collisions,
                             TracksFullMC const& tracks,
                             aod::Cascades const& cascades,
                             aod::V0s const& v0s,
                             aod::McParticles const& mcParticles,
                             aod::McCollisions const&,
                             aod::BCsWithTimestamps const&)
  {
    runFindableTracks(collisions, tracks, cascades, v0s, mcParticles, nullptr, nullptr);
  }
  PROCESS_SWITCH(doubleOmegaTreeCreator, processFindableTracks, "Count findable double-Omega decays and reconstruct selected daughter tracks", false);

  // As processFindableTracks, and the findable double Omegas are also looked for in the V0s and cascades of
  // doubleOmegaTrackIndexSkimCreator (bin "Findable skim cascade + V0" of MC/generatedAndFindable; it needs
  // doubleOmegaTrackIndexSkimCreator with processCandidates in the same workflow)
  void processFindableTracksWithSkim(soa::Join<aod::Collisions, aod::McCollisionLabels> const& collisions,
                                     TracksFullMC const& tracks,
                                     aod::Cascades const& cascades,
                                     aod::V0s const& v0s,
                                     aod::DOmegaCascades const& skimCascades,
                                     aod::DOmegaV0s const& skimV0s,
                                     aod::McParticles const& mcParticles,
                                     aod::McCollisions const&,
                                     aod::BCsWithTimestamps const&)
  {
    runFindableTracks(collisions, tracks, cascades, v0s, mcParticles, &skimCascades, &skimV0s);
  }
  PROCESS_SWITCH(doubleOmegaTreeCreator, processFindableTracksWithSkim, "processFindableTracks, with the findable double Omegas also looked for in the DOmegaCascades and DOmegaV0s tables of doubleOmegaTrackIndexSkimCreator", false);

  // Bin index of value on a ConfigurableAxis (variable or fixed width), -1 outside the axis.
  static int findBin(std::vector<double> const& axis, double value)
  {
    if (axis.size() < 3) {
      return -1;
    }
    if (axis[0] == VARIABLE_WIDTH) {
      const auto edge = std::upper_bound(axis.begin() + 1, axis.end(), value);
      if (edge == axis.begin() + 1 || edge == axis.end()) {
        return -1;
      }
      return static_cast<int>(std::distance(axis.begin() + 2, edge));
    }
    const int nBins = static_cast<int>(axis[0]);
    if (value < axis[1] || value >= axis[2]) {
      return -1;
    }
    return static_cast<int>((value - axis[1]) / (axis[2] - axis[1]) * nBins);
  }

  static int nBins(std::vector<double> const& axis)
  {
    return axis[0] == VARIABLE_WIDTH ? static_cast<int>(axis.size()) - 2 : static_cast<int>(axis[0]);
  }

  // Daughter track indices identifying a combination. Seeds sharing a daughter would produce the same
  // combination more than once: each combination is written only once.
  using MixedCombination = std::array<int64_t, 6>;

  // Mixing pool of same-event candidates per (radius, phi, charge) bin, kept across dataframes.
  std::unordered_map<int, std::deque<MixingSeed>> mSeedPool;
  std::size_t mPoolSeeds = 0;
  int64_t mDataframeCounter = 0;
  double mProcessingTimeSum = 0.;

  // Indices are only unique within a dataframe: the dataframe counter goes in the upper bits.
  int64_t uniqueIndex(int64_t index) const
  {
    return index < 0 ? index : (mDataframeCounter << 32) | index;
  }

  // The track identifiers read from the derived tables (see trackFingerprint) already identify a track
  // in any dataframe; the collision index is made unique across dataframes.
  MixingSeed makeSeed(int64_t collisionId, CollisionCandidates const& candidates, BuiltOmegaCandidate const& omega,
                      BuiltLambdaCandidate const& lambda, BuiltKaonCandidate const& kaon) const
  {
    return MixingSeed{.collisionId = uniqueIndex(collisionId),
                      .primaryVertex = candidates.primaryVertex,
                      .runNumber = candidates.runNumber,
                      .bz = candidates.bz,
                      .omega = omega,
                      .lambda = lambda,
                      .kaon = kaon};
  }

  // Mixed candidates whose reference seed was recorded with a field different from the current one:
  // they are built after the other mixed candidates of the collision, switching the field only once.
  struct DeferredMix {
    std::array<float, 3> primaryVertex{};
    int runNumber = 0;
    float bz = 0.f;
    BuiltOmegaCandidate omega;
    BuiltLambdaCandidate lambda;
    BuiltKaonCandidate kaon;
    MixingType type = kSameEvent;
  };
  std::vector<DeferredMix> mDeferredMixes;

  void buildMixedCandidate(std::array<float, 3> const& primaryVertex, BuiltOmegaCandidate const& omega, BuiltLambdaCandidate const& lambda,
                           BuiltKaonCandidate const& kaon, MixingType mixingType)
  {
    DoubleOmegaCandidate cand;
    if (!helper.buildDoubleOmega(primaryVertex, omega, lambda, kaon, cand)) {
      return;
    }
    histos.fill(HIST("Mixing/hMixedCandidates"), mixingType);
    writeMixedCandidate(cand, mixingType);
  }

  void buildDeferredMixes()
  {
    std::stable_sort(mDeferredMixes.begin(), mDeferredMixes.end(), [](DeferredMix const& mix0, DeferredMix const& mix1) { return mix0.bz < mix1.bz; });
    for (const auto& deferred : mDeferredMixes) {
      initCCDBForDerived(deferred.runNumber, deferred.bz);
      buildMixedCandidate(deferred.primaryVertex, deferred.omega, deferred.lambda, deferred.kaon, deferred.type);
    }
    mDeferredMixes.clear();
  }

  // Mixed candidates whose reference seed was recorded with a field different from the current one:
  // they are built after the other mixed candidates of the collision, switching the field only once.
  struct DeferredMix {
    std::array<float, 3> primaryVertex{};
    int runNumber = 0;
    float bz = 0.f;
    BuiltOmegaCandidate omega;
    BuiltLambdaCandidate lambda;
    BuiltKaonCandidate kaon;
    MixingType type = kSameEvent;
  };
  std::vector<DeferredMix> mDeferredMixes;

  void buildMixedCandidate(std::array<float, 3> const& primaryVertex, BuiltOmegaCandidate const& omega, BuiltLambdaCandidate const& lambda,
                           BuiltKaonCandidate const& kaon, MixingType mixingType)
  {
    DoubleOmegaCandidate cand;
    if (!helper.buildDoubleOmega(primaryVertex, omega, lambda, kaon, cand)) {
      return;
    }
    buildMixedCandidate(reference.primaryVertex, omega, lambda, kaon, mixingType);
  }

  // Kaon of a seed as used with a seed recorded with the given field.
  static BuiltKaonCandidate kaonForField(MixingSeed const& seed, float bz)
  {
    return fieldRelation(seed.bz, bz) == FieldRelation::kOpposite ? DoubleOmegaBuilderHelper::mirrorCharge(seed.kaon) : seed.kaon;
  }

  void buildDeferredMixes()
  {
    std::stable_sort(mDeferredMixes.begin(), mDeferredMixes.end(), [](DeferredMix const& mix0, DeferredMix const& mix1) { return mix0.bz < mix1.bz; });
    for (const auto& deferred : mDeferredMixes) {
      initCCDBForDerived(deferred.runNumber, deferred.bz);
      buildMixedCandidate(deferred.primaryVertex, deferred.omega, deferred.lambda, deferred.kaon, deferred.type);
    }
    mDeferredMixes.clear();
  }

  // Builds and writes one mixed candidate, with the primary vertex of the reference seed.
  void mixSeedDaughters(MixingSeed const& reference, BuiltOmegaCandidate const& omega, BuiltLambdaCandidate const& lambda,
                        BuiltKaonCandidate const& kaon, MixingType mixingType, std::set<MixedCombination>& written)
  {
    if ((mixingOpts.mixingTypes & (1 << (mixingType - 1))) == 0) {
      return;
    }
    const MixedCombination combination{omega.posTrackId, omega.negTrackId, omega.bachelorId, lambda.posTrackId, lambda.negTrackId, kaon.trackId};
    if (!written.insert(combination).second || DoubleOmegaBuilderHelper::sharesTracks(omega, lambda, kaon)) {
      return;
    }
    if (std::abs(reference.bz - mBz) >= kBzTolerance) {
      mDeferredMixes.push_back({.primaryVertex = reference.primaryVertex, .runNumber = reference.runNumber, .bz = reference.bz, .omega = omega, .lambda = lambda, .kaon = kaon, .type = mixingType});
      return;
    }
    buildMixedCandidate(reference.primaryVertex, omega, lambda, kaon, mixingType);
  }

  // Kaon of a seed as used with a seed recorded with the given field.
  static BuiltKaonCandidate kaonForField(MixingSeed const& seed, float bz)
  {
    return fieldRelation(seed.bz, bz) == FieldRelation::kOpposite ? DoubleOmegaBuilderHelper::mirrorCharge(seed.kaon) : seed.kaon;
  }

  // One daughter of each seed replaced by the corresponding daughter of the other seed. The seed
  // keeping two of its daughters provides the primary vertex. With opposite fields only the kaon is
  // mixed, charge conjugated (the seeds have opposite charges, see effectiveCharge).
  void mixSeedPair(MixingSeed const& seed0, MixingSeed const& seed1, std::set<MixedCombination>& written)
  {
    if (fieldRelation(seed0.bz, seed1.bz) == FieldRelation::kSame) {
      mixSeedDaughters(seed0, seed1.omega, seed0.lambda, seed0.kaon, kMixedOmega, written);
      mixSeedDaughters(seed1, seed0.omega, seed1.lambda, seed1.kaon, kMixedOmega, written);
      mixSeedDaughters(seed0, seed0.omega, seed1.lambda, seed0.kaon, kMixedLambda, written);
      mixSeedDaughters(seed1, seed1.omega, seed0.lambda, seed1.kaon, kMixedLambda, written);
    }
    mixSeedDaughters(seed0, seed0.omega, seed0.lambda, kaonForField(seed1, seed0.bz), kMixedKaon, written);
    mixSeedDaughters(seed1, seed1.omega, seed1.lambda, kaonForField(seed0, seed1.bz), kMixedKaon, written);
  }

  // Two daughters of a seed replaced by those of two other seeds: Omega, Lambda and kaon from three
  // different collisions, in all the assignments with the Omega and Lambda recorded with the same field.
  // The seed providing the Omega is the reference.
  void mixSeedTriple(MixingSeed const& seed0, MixingSeed const& seed1, MixingSeed const& seed2, std::set<MixedCombination>& written)
  {
    const std::array<const MixingSeed*, 3> seeds{&seed0, &seed1, &seed2};
    std::array<int, 3> roles{0, 1, 2}; // Seeds providing the Omega, Lambda and kaon.
    do {
      const auto& omegaSeed = *seeds[roles[0]];
      const auto& lambdaSeed = *seeds[roles[1]];
      const auto& kaonSeed = *seeds[roles[2]];
      if (fieldRelation(omegaSeed.bz, lambdaSeed.bz) != FieldRelation::kSame) {
        continue;
      }
      mixSeedDaughters(omegaSeed, omegaSeed.omega, lambdaSeed.lambda, kaonForField(kaonSeed, omegaSeed.bz), kMixedAll, written);
    } while (std::next_permutation(roles.begin(), roles.end()));
  }

  // Seeds can be mixed if they come from different collisions with close primary vertices, recorded
  // with the same or the opposite magnetic field.
  bool canMix(MixingSeed const& seed0, MixingSeed const& seed1) const
  {
    return seed0.collisionId != seed1.collisionId &&
           fieldRelation(seed0.bz, seed1.bz) != FieldRelation::kIncompatible &&
           std::abs(seed0.primaryVertex[2] - seed1.primaryVertex[2]) <= mixingOpts.maxDeltaPVz.value;
  }

  // Mixes a new seed with the most recent compatible seeds of its pool bin: pairs with each of them,
  // triples with each pair of them coming from different collisions.
  void mixWithPool(MixingSeed const& seed, std::deque<MixingSeed> const& pool, std::set<MixedCombination>& written)
  {
    const auto nPartners = static_cast<std::size_t>(mixingOpts.nMixingCandidates.value);
    std::vector<const MixingSeed*> partners;
    for (auto partner = pool.rbegin(); partner != pool.rend() && partners.size() < nPartners; ++partner) {
      histos.fill(HIST("Mixing/hMixedCollisions"), 0);
      if (!canMix(seed, *partner)) {
        continue;
      }
      histos.fill(HIST("Mixing/hMixedCollisions"), 1);
      partners.push_back(&*partner);
      mixSeedPair(seed, *partner, written);
    }
    if ((mixingOpts.mixingTypes & (1 << (kMixedAll - 1))) == 0) {
      return;
    }
    for (std::size_t j = 0; j < partners.size(); ++j) {
      for (std::size_t k = j + 1; k < partners.size(); ++k) {
        histos.fill(HIST("Mixing/hMixedCollisions"), 2);
        if (!canMix(*partners[j], *partners[k])) {
          continue;
        }
        histos.fill(HIST("Mixing/hMixedCollisions"), 3);
        mixSeedTriple(seed, *partners[j], *partners[k], written);
      }
    }
  }

  // Same-event candidates of a collision become seeds, binned in decay radius, momentum azimuth and
  // effective charge (mixingOpts.binsRadius, mixingOpts.binsPhi, effectiveCharge). The seeds are mixed
  // with the pool first and added to it afterwards, so seeds of the same collision are never mixed with
  // each other.
  void mixCollisionSeeds(int64_t collisionId, CollisionCandidates const& candidates, std::set<MixedCombination>& written)
  {
    const int nPhiBins = nBins(mixingOpts.binsPhi.value);
    const auto poolDepth = static_cast<std::size_t>(mixingOpts.poolDepth.value);
    std::vector<std::pair<int, MixingSeed>> newSeeds;
    helper.combine(candidates, candidates, candidates, candidates,
                   [&](DoubleOmegaCandidate const& cand, BuiltOmegaCandidate const& omega, BuiltLambdaCandidate const& lambda, BuiltKaonCandidate const& kaon) {
                     const float radius = std::hypot(cand.x, cand.y);
                     const int radiusBin = findBin(mixingOpts.binsRadius.value, radius);
                     const int phiBin = findBin(mixingOpts.binsPhi.value, cand.phi);
                     if (radiusBin < 0 || phiBin < 0) {
                       return;
                     }
                     histos.fill(HIST("Mixing/hSeedRadiusPhi"), radius, cand.phi);
                     const int key = (radiusBin * nPhiBins + phiBin) * 2 + DoubleOmegaBuilderHelper::chargeIndex(effectiveCharge(cand.sign, candidates.bz));
                     newSeeds.emplace_back(key, makeSeed(collisionId, candidates, omega, lambda, kaon));
                   });
    for (const auto& [key, seed] : newSeeds) {
      mixWithPool(seed, mSeedPool[key], written);
    }
    if (!mDeferredMixes.empty()) {
      buildDeferredMixes();
      initCCDBForDerived(candidates.runNumber, candidates.bz);
    }
    for (const auto& [key, seed] : newSeeds) {
      auto& pool = mSeedPool[key];
      pool.push_back(seed);
      ++mPoolSeeds;
      if (pool.size() > poolDepth) {
        pool.pop_front();
        --mPoolSeeds;
      }
    }
  }

  void monitorMixing(std::chrono::steady_clock::time_point const& start)
  {
    const double processingTime = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
    mProcessingTimeSum += processingTime;
    // Lower bound: deque and hash-map bookkeeping are not included.
    const double poolMemory = static_cast<double>(mPoolSeeds * sizeof(MixingSeed)) / (1024. * 1024.);
    histos.fill(HIST("Mixing/hProcessingTime"), processingTime);
    histos.fill(HIST("Mixing/hPoolSeeds"), mPoolSeeds);
    histos.fill(HIST("Mixing/hPoolMemory"), poolMemory);
    histos.fill(HIST("Mixing/hProcessingTimeVsPoolSeeds"), mPoolSeeds, processingTime);
    if (mixingOpts.monitoringInterval > 0 && mDataframeCounter % mixingOpts.monitoringInterval == 0) {
      LOGP(info, "Candidate mixing, dataframe {}: {} seeds in {} pool bins ({:.2f} MB), {:.1f} ms in this dataframe, {:.1f} ms on average",
           mDataframeCounter, mPoolSeeds, mSeedPool.size(), poolMemory, processingTime, mProcessingTimeSum / mDataframeCounter);
    }
  }

  // ---------------------------------------------------------------------------------------------
  // Derived data produced by doubleOmegaBuilder, read on the fly or from saved (merged) derived data.

  // The derived tables store a track once per collision, so the same track can appear in the rows of
  // different collisions (V0s and cascades can use tracks associated to another collision). Tracks are
  // identified across collisions by their parameters, which are bitwise identical for the same track.
  template <class Row>
  static int64_t trackFingerprint(Row const& row)
  {
    std::size_t hash = 0;
    for (const float value : {row.x(), row.alpha(), row.y(), row.z(), row.snp(), row.tgl(), row.signed1Pt()}) {
      hash ^= std::hash<float>{}(value) + 0x9e3779b97f4a7c15ULL + (hash << 6) + (hash >> 2);
    }
    return static_cast<int64_t>(hash);
  }

  // Field objects of the derived collisions, one per nominal field, so that the mixing can switch between
  // the fields of the mixed collisions without accessing the CCDB again.
  std::vector<std::pair<float, o2::parameters::GRPMagField>> mGrpMagFields;
  bool mHasDerivedField = false;
  bool mMatLUTLoaded = false;

  // Derived collisions store the run number and the magnetic field: the propagator and the fitters are
  // configured again only when the field changes.
  void initCCDBForDerived(int runNumber, float bz)
  {
    if (mHasDerivedField && std::abs(bz - mBz) < kBzTolerance) {
      return;
    }
    auto grpmag = std::find_if(mGrpMagFields.begin(), mGrpMagFields.end(),
                               [&](auto const& field) { return std::abs(field.first - bz) < kBzTolerance; });
    if (grpmag == mGrpMagFields.end()) {
      auto* ccdbGrpmag = ccdb->getForRun<o2::parameters::GRPMagField>("GLO/Config/GRPMagField", runNumber);
      if (!ccdbGrpmag) {
        LOG(fatal) << "Could not retrieve GRPMagField for run " << runNumber;
      }
      mGrpMagFields.emplace_back(bz, *ccdbGrpmag);
      grpmag = std::prev(mGrpMagFields.end());
    }
    o2::base::Propagator::initFieldFromGRP(&grpmag->second);
    mBz = o2::base::Propagator::Instance()->getNominalBz();
    helper.setBz(mBz);
    // The material LUT does not depend on the field; it is set once the field is initialised.
    if (!mMatLUTLoaded && static_cast<o2::base::Propagator::MatCorrType>(cfgMaterialCorrection.value) == o2::base::Propagator::MatCorrType::USEMatCorrLUT) {
      auto* lut = o2::base::MatLayerCylSet::rectifyPtrFromFile(ccdb->getForRun<o2::base::MatLayerCylSet>("GLO/Param/MatLUT", runNumber));
      if (!lut) {
        LOG(fatal) << "Could not retrieve material LUT for run " << runNumber;
      }
      o2::base::Propagator::Instance()->setMatLUT(lut);
      mMatLUTLoaded = true;
    }
    mHasDerivedField = true;
    mRunNumber = runNumber;
  }

  // Reads the candidates of a derived collision back, applying again the selections that can be
  // tightened with respect to the production ones.
  template <class C>
  CollisionCandidates readCollisionCandidates(C const& collision, aod::DOmegaTracks const& tracks,
                                              aod::DOmegaOmegas const& omegas, aod::DOmegaLambdas const& lambdas)
  {
    CollisionCandidates candidates;
    candidates.primaryVertex = {collision.posX(), collision.posY(), collision.posZ()};
    candidates.runNumber = collision.runNumber();
    candidates.bz = collision.bz();

    for (const auto& row : omegas.sliceBy(derivedOmegasPerCollision, collision.globalIndex())) {
      const auto posTrack = tracks.rawIteratorAt(row.posTrackId());
      const auto negTrack = tracks.rawIteratorAt(row.negTrackId());
      const auto bachelor = tracks.rawIteratorAt(row.bachelorId());
      const bool isMatter = row.sign() < 0;
      const auto& proton = isMatter ? posTrack : negTrack;
      const auto& pion = isMatter ? negTrack : posTrack;
      const BuiltOmegaCandidate omega{row.px(), row.py(), row.pz(),
                                      row.decayX(), row.decayY(), row.decayZ(),
                                      row.massOmega(), row.massXi(),
                                      row.sign(),
                                      trackFingerprint(posTrack), trackFingerprint(negTrack), trackFingerprint(bachelor),
                                      getTrackParCov(row),
                                      omegaDetectorMap(bachelor.detectorMap(), lambdaDetectorMap(proton.detectorMap(), pion.detectorMap())),
                                      bachelor.dcaXYToPV(), proton.dcaXYToPV(), pion.dcaXYToPV(),
                                      row.dcaDaughters()};
      if (helper.isSelectedOmega(omega)) {
        candidates.omegas.push_back(omega);
      }
    }

    for (const auto& row : lambdas.sliceBy(derivedLambdasPerCollision, collision.globalIndex())) {
      const auto posTrack = tracks.rawIteratorAt(row.posTrackId());
      const auto negTrack = tracks.rawIteratorAt(row.negTrackId());
      const bool isMatter = row.sign() < 0;
      const auto& proton = isMatter ? posTrack : negTrack;
      const auto& pion = isMatter ? negTrack : posTrack;
      BuiltLambdaCandidate lambda;
      lambda.candidate = {.px = row.px(), .py = row.py(), .pz = row.pz(), .mass = row.massLambda()};
      lambda.parentTrack = getTrackParCov(row);
      lambda.parentTrack.setAbsCharge(0); // Neutral, as created by the V0 fit.
      lambda.decayVertex = {row.decayX(), row.decayY(), row.decayZ()};
      lambda.posTrackId = trackFingerprint(posTrack);
      lambda.negTrackId = trackFingerprint(negTrack);
      lambda.daughterDetectorMap = lambdaDetectorMap(proton.detectorMap(), pion.detectorMap());
      lambda.dcaXYProtonToPV = proton.dcaXYToPV();
      lambda.dcaXYPionToPV = pion.dcaXYToPV();
      lambda.dcaDaughters = row.dcaDaughters();
      if (helper.isSelectedLambda(lambda)) {
        candidates.lambdas[DoubleOmegaBuilderHelper::chargeIndex(row.sign())].push_back(lambda);
      }
    }

    for (const auto& row : tracks.sliceBy(derivedTracksPerCollision, collision.globalIndex())) {
      if (!row.isKaon()) {
        continue;
      }
      const BuiltKaonCandidate kaon{getTrackParCov(row),
                                    trackFingerprint(row),
                                    static_cast<int8_t>(row.sign()),
                                    row.tpcNSigmaKa(),
                                    row.tofNSigmaKa(),
                                    row.detectorMap()};
      if (helper.isSelectedKaon(kaon)) {
        candidates.kaons[DoubleOmegaBuilderHelper::chargeIndex(kaon.sign)].push_back(kaon);
      }
    }
    fillCandidateQA(candidates);
    return candidates;
  }

  void processDerivedData(aod::DOmegaColls const& collisions,
                          aod::DOmegaTracks const& tracks,
                          aod::DOmegaOmegas const& omegas,
                          aod::DOmegaLambdas const& lambdas)
  {
    for (const auto& collision : collisions) {
      initCCDBForDerived(collision.runNumber(), collision.bz());
      histos.fill(HIST("QA/zVtx"), collision.posZ());
      const auto candidates = readCollisionCandidates(collision, tracks, omegas, lambdas);
      helper.combine(candidates, candidates, candidates, candidates,
                     [&](DoubleOmegaCandidate const& cand, auto const&...) { writeDataCandidate(cand); });
    }
  }
  PROCESS_SWITCH(doubleOmegaTreeCreator, processDerivedData, "Same-event Omega + Lambda + kaon from the derived tables of doubleOmegaBuilder", false);

  // Mixed-event background from the derived tables. Saved derived data can be merged into large
  // dataframes, which provides many more mixing partners than the input AO2D dataframes. Omegas and
  // Lambdas are mixed only between collisions recorded with the same magnetic field, kaons also between
  // collisions recorded with opposite fields (charge conjugated, see DoubleOmegaBuilderHelper::mirrorCharge).
  void processDerivedMixing(aod::DOmegaColls const& collisions,
                            aod::DOmegaTracks const& tracks,
                            aod::DOmegaOmegas const& omegas,
                            aod::DOmegaLambdas const& lambdas)
  {
    std::unordered_map<int64_t, CollisionCandidates> candidatesPerCollision;
    for (const auto& collision : collisions) {
      candidatesPerCollision.emplace(collision.globalIndex(), readCollisionCandidates(collision, tracks, omegas, lambdas));
    }

    DerivedMixingBinning binning{{mixingOpts.binsVtxZ, mixingOpts.binsMultiplicity}, true};
    std::vector<MixingJob> jobs;
    for (const auto& [collision0, collision1] : selfPairCombinations(binning, mixingOpts.nMixingCollisions, -1, collisions)) {
      histos.fill(HIST("Mixing/hMixedCollisions"), 0);
      const auto relation = fieldRelation(collision0.bz(), collision1.bz());
      if (std::abs(collision0.posZ() - collision1.posZ()) > mixingOpts.maxDeltaPVz || relation == FieldRelation::kIncompatible) {
        continue;
      }
      histos.fill(HIST("Mixing/hMixedCollisions"), 1);
      addPairJobs(jobs, collision0.globalIndex(), collision1.globalIndex(), relation);
    }

    if ((mixingOpts.mixingTypes & (1 << (kMixedAll - 1))) != 0) {
      for (const auto& [collision0, collision1, collision2] : selfTripleCombinations(binning, mixingOpts.nMixingCollisions, -1, collisions)) {
        histos.fill(HIST("Mixing/hMixedCollisions"), 2);
        const auto [minPVz, maxPVz] = std::minmax({collision0.posZ(), collision1.posZ(), collision2.posZ()});
        if (maxPVz - minPVz > mixingOpts.maxDeltaPVz ||
            fieldRelation(collision0.bz(), collision1.bz()) == FieldRelation::kIncompatible ||
            fieldRelation(collision0.bz(), collision2.bz()) == FieldRelation::kIncompatible ||
            fieldRelation(collision1.bz(), collision2.bz()) == FieldRelation::kIncompatible) {
          continue;
        }
        histos.fill(HIST("Mixing/hMixedCollisions"), 3);
        addTripleJobs(jobs, {collision0.globalIndex(), collision1.globalIndex(), collision2.globalIndex()},
                      {collision0.bz(), collision1.bz(), collision2.bz()});
      }
    }
    runMixingJobs(jobs, candidatesPerCollision);
  }
  PROCESS_SWITCH(doubleOmegaTreeCreator, processDerivedMixing, "Mixed-event Omega + Lambda + kaon background from the derived tables of doubleOmegaBuilder", false);

  // Candidate-level mixed-event background from the derived tables of doubleOmegaBuilder, as in
  // decay3bodybuilder. The same-event candidates (seeds) are binned in decay radius, momentum azimuth
  // and charge, so seeds in the same bin have their decay vertex in the same region of the detector and
  // point in the same direction. Mixed candidates are built by swapping one (or two) daughters between
  // seeds of different collisions, which keeps the vertex topology without moving any track. Seeds are
  // pooled across dataframes.
  void processDerivedMixingCandidates(aod::DOmegaColls const& collisions,
                                      aod::DOmegaTracks const& tracks,
                                      aod::DOmegaOmegas const& omegas,
                                      aod::DOmegaLambdas const& lambdas)
  {
    const auto start = std::chrono::steady_clock::now();
    ++mDataframeCounter;
    std::set<MixedCombination> written; // Every combination has a daughter from this dataframe.

    for (const auto& collision : collisions) {
      // Mixed candidates whose reference seed was recorded with the opposite field are built in that
      // field (see mixSeedDaughters), the others in the field of the current collision.
      initCCDBForDerived(collision.runNumber(), collision.bz());
      histos.fill(HIST("QA/zVtx"), collision.posZ());
      const auto candidates = readCollisionCandidates(collision, tracks, omegas, lambdas);
      mixCollisionSeeds(collision.globalIndex(), candidates, written);
    }
    monitorMixing(start);
  }
  PROCESS_SWITCH(doubleOmegaTreeCreator, processDerivedMixingCandidates, "Candidate-level mixed-event background from the derived tables of doubleOmegaBuilder, seeds binned in decay radius and azimuth", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<doubleOmegaTreeCreator>(cfgc)};
}
