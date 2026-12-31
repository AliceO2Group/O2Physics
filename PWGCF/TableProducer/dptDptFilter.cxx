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

/// \file dptDptFilter.cxx
/// \brief Filters collisions and tracks according to selection criteria
/// \author victor.gonzalez.sebastian@gmail.com

#include "PWGCF/TableProducer/dptDptFilter.h"

#include "PWGCF/Core/AnalysisConfigurableCuts.h"
#include "PWGCF/DataModel/DptDptFiltered.h"

#include "Common/Core/TableHelper.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/CollisionAssociationTables.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/LHCConstants.h>
#include <CommonConstants/MathConstants.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Array2D.h>
#include <Framework/Configurable.h>
#include <Framework/InitContext.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/RunningWorkflowInfo.h>
#include <Framework/runDataProcessing.h>

#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <TList.h>
#include <TPDGCode.h>
#include <TParameter.h>
#include <TString.h>

#include <sys/types.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <ios>
#include <string>
#include <string_view>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::soa;
using namespace o2::framework::expressions;
using namespace o2::analysis;
using namespace o2::common::core;

#define DPTDPTFILTERLOGCOLLISIONS debug
#define DPTDPTFILTERLOGTRACKS debug

namespace o2::analysis::dptdptfilter
{
using DptDptFullTracks = soa::Join<aod::Tracks, aod::TracksExtra, aod::TrackSelection, aod::TracksDCA>;
using DptDptFullTracksAmbiguous = soa::Join<aod::Tracks, aod::TracksExtra, aod::TrackSelection, aod::TracksDCA, aod::TrackCompColls>;
using DptDptTracksPID = soa::Join<aod::pidTPCEl, aod::pidTPCMu, aod::pidTPCPi, aod::pidTPCKa, aod::pidTPCPr, aod::pidTPCDe, aod::pidTOFEl, aod::pidTOFMu, aod::pidTOFPi, aod::pidTOFKa, aod::pidTOFPr, aod::pidTOFDe, aod::pidTOFbeta>;
using DptDptTracksFullPID = soa::Join<aod::pidTPCFullEl, aod::pidTPCFullMu, aod::pidTPCFullPi, aod::pidTPCFullKa, aod::pidTPCFullPr, aod::pidTPCFullDe, aod::pidTOFFullEl, aod::pidTOFFullMu, aod::pidTOFFullPi, aod::pidTOFFullKa, aod::pidTOFFullPr, aod::pidTOFFullDe, aod::pidTOFbeta>;
using DptDptFullTracksPID = soa::Join<DptDptFullTracks, DptDptTracksPID>;
using DptDptFullTracksPIDAmbiguous = soa::Join<DptDptFullTracksAmbiguous, DptDptTracksPID>;
using DptDptFullTracksFullPID = soa::Join<DptDptFullTracks, DptDptTracksFullPID>;
using DptDptFullTracksFullPIDAmbiguous = soa::Join<DptDptFullTracksAmbiguous, DptDptTracksFullPID>;
using DptDptFullTracksDetLevel = soa::Join<aod::Tracks, aod::McTrackLabels, aod::TracksExtra, aod::TrackSelection, aod::TracksDCA>;
using DptDptFullTracksDetLevelAmbiguous = soa::Join<aod::Tracks, aod::McTrackLabels, aod::TracksExtra, aod::TrackSelection, aod::TracksDCA, aod::TrackCompColls>;
using DptDptFullTracksPIDDetLevel = soa::Join<DptDptFullTracksDetLevel, DptDptTracksPID>;
using DptDptFullTracksPIDDetLevelAmbiguous = soa::Join<DptDptFullTracksDetLevelAmbiguous, DptDptTracksPID>;
using DptDptFullTracksFullPIDDetLevel = soa::Join<DptDptFullTracksDetLevel, DptDptTracksFullPID>;
using DptDptFullTracksFullPIDDetLevelAmbiguous = soa::Join<DptDptFullTracksDetLevelAmbiguous, DptDptTracksFullPID>;

bool fullDerivedData = false; /* produce full derived data for its external storage */
TpcExcludeTrack tpcExcluder;  ///< the TPC excluder object instance

/// \enum MatchRecoGenSpecies
/// \brief The species considered by the matching test
enum MatchRecoGenSpecies {
  kDptDptCharged = 0,     ///< charged particle/track
  kDptDptElectron = 1,    ///< electron
  kDptDptMuon = 2,        ///< muon
  kDptDptPion = 3,        ///< pion
  kDptDptKaon = 4,        ///< kaon
  kDptDptProton = 5,      ///< proton
  kDptDptNoOfSpecies = 6, ///< the number of considered species
  kWrongSpecies = -1
};

const char* speciesName[kDptDptNoOfSpecies] = {"h", "e", "mu", "pi", "ka", "p"};

const char* speciesTitle[kDptDptNoOfSpecies] = {"", "e", "#mu", "#pi", "K", "p"};

/// \enum BeforeAfter
/// \brief when filling the histograms
enum BeforeAfter {
  BeforeAfterBEFORE = 0,     ///< filling the histograms before selections
  BeforeAfterBEFOREMULTCORR, ///< filling the histograms before outliers exclusion
  BeforeAfterAFTER,          ///< filling the histograms after selections
  BeforeAfterNOOFTIMES       ///< how many times fill the histograms
};

static const std::vector<std::string> beforeAfterName = {"before", "before outliers exclusion", ""};
static const std::vector<std::string> beforeAfterSuffix = {"B", "BO", "A"};

/* helpers for the multiplicity axes definition */
static constexpr float MultiplicityUpperLimitBase[11][8] = {
  /* T0A, T0C, T0M, V0A, V0C, V0M, tracks, PV contr. tracks */
  {30e3f, 10e3f, 40e3f, 50e3f, 70e3f, 100e3f, 10e3f, 400.0f}, /* no system */
  {30e3f, 10e3f, 40e3f, 50e3f, 70e3f, 50e3f, 5e3f, 400.0f},   /* pp Run2 */
  {30e3f, 10e3f, 40e3f, 50e3f, 70e3f, 100e3f, 10e3f, 400.0f}, /* pPb Run2 */
  {30e3f, 10e3f, 40e3f, 50e3f, 70e3f, 100e3f, 10e3f, 400.0f}, /* Pbp Run2 */
  {30e3f, 10e3f, 40e3f, 50e3f, 70e3f, 100e3f, 10e3f, 400.0f}, /* PbPb Run2 */
  {30e3f, 10e3f, 40e3f, 50e3f, 70e3f, 100e3f, 10e3f, 400.0f}, /* XeXe Run2 */
  {30e3f, 10e3f, 40e3f, 50e3f, 70e3f, 50e3f, 5e3f, 400.0f},   /* pp Run3 */
  {30e3f, 10e3f, 40e3f, 50e3f, 70e3f, 100e3f, 10e3f, 400.0f}, /* PbPb Run3 */
  {30e3f, 10e3f, 40e3f, 50e3f, 70e3f, 50e3f, 5e3f, 400.0f},   /* NeNe Run3 */
  {30e3f, 10e3f, 40e3f, 50e3f, 70e3f, 50e3f, 5e3f, 400.0f},   /* OO Run3 */
  {30e3f, 10e3f, 40e3f, 50e3f, 70e3f, 50e3f, 5e3f, 400.0f}    /* pO Run3 */
};

/* helpers for the multiplicity/centrality correlations exclusion formulae */
static const std::string multiplicityCentralityCorrelationsFormulaBase[11][1] = { // NOLINT
  /* no system */ {""},
  /* pp Run2   */ {""},
  /* pPb Run2  */ {""},
  /* Pbp Run2  */ {""},
  /* PbPb Run2 */ {""},
  /* XeXe Run2 */ {""},
  /* pp Run3   */ {""},
  /* PbPb Run3 */ {""},
  /* NeNe Run3 */ {"((221.987-0.706581*[CT0C]+0.00906828*[CT0C]*[CT0C]-23.5275*sqrt([CT0C])-2.5*(38.5823+2.00054*[CT0C]+0.0125088*[CT0C]*[CT0C]-8.47825*sqrt([CT0C])-0.273493*[CT0C]*sqrt([CT0C])))<=[MNGLTRK])&&((-0.0729502+0.79403*[MNPVC]+5.0*(0.032005+0.00372503*[MNPVC]-7.18977e-06*[MNPVC]*[MNPVC]+0.412714*sqrt([MNPVC])))>[MNGLTRK])&&((-0.0729502+0.79403*[MNPVC]-5.0*(0.032005+0.00372503*[MNPVC]-7.18977e-06*[MNPVC]*[MNPVC]+0.412714*sqrt([MNPVC])))<=[MNGLTRK])"},
  /* OO Run3   */ {"((180.584-0.211625*[CT0C]+0.00568101*[CT0C]*[CT0C]-20.9838*sqrt([CT0C])-2.5*(32.665+1.67341*[CT0C]+0.0113878*[CT0C]*[CT0C]-6.83271*sqrt([CT0C])-0.239428*[CT0C]*sqrt([CT0C])))<=[MNGLTRK])&&((-0.0533229+0.79235*[MNPVC]+5.0*(0.031512+0.0045874*[MNPVC]-1.06374e-05*[MNPVC]*[MNPVC]+0.407526*sqrt([MNPVC])))>[MNGLTRK])&&((-0.0533229+0.79235*[MNPVC]-5.0*(0.031512+0.0045874*[MNPVC]-1.06374e-05*[MNPVC]*[MNPVC]+0.407526*sqrt([MNPVC])))<=[MNGLTRK])"},
  /* pO Run3   */ {""}};

/* helpers for the system type assignment */
static const std::string periodsOnSystemType[11][1] = { // NOLINT
  /* no system */ {""},
  /* pp Run2   */ {""},
  /* pPb Run2  */ {""},
  /* Pbp Run2  */ {""},
  /* PbPb Run2 */ {"LHC18q,LHC18r"},
  /* XeXe Run2 */ {""},
  /* pp Run3   */ {"LHC22o"},
  /* PbPb Run3 */ {"LHC23zzh"},
  /* NeNe Run3 */ {"LHC25af"},
  /* OO Run3   */ {"LHC25ae"},
  /* pO Run3   */ {"LHC25ad"}};

//============================================================================================
// The DptDptFilter histogram objects
// TODO: consider registering in the histogram registry
//============================================================================================
/* event/collision histograms */
TH1D* fhEventSelection = nullptr;
TH1D* fhTriggerSelection = nullptr;
TH2D* fhTriggerSelectionCorrelations = nullptr;
TH1F* fhCentMultB = nullptr;
TH1F* fhCentMultA = nullptr;
TH1F* fhVertexZB = nullptr;
TH1F* fhVertexZA = nullptr;
TH1F* fhMultB = nullptr;
TH1F* fhMultA = nullptr;

/* multiplicty correlation histograms */
/* B: before, A: after collision selection */
/* credits: A. Dobrin team! */
TH2F* fhMultiplicityVsCentrality[BeforeAfterNOOFTIMES] = {nullptr};
TH2F* fhMultiplicityVsT0cMultiplicity[BeforeAfterNOOFTIMES] = {nullptr};
TH2F* fhMultiplicityVsT0aMultiplicity[BeforeAfterNOOFTIMES] = {nullptr};
TH2F* fhMultiplicityVsV0aMultiplicity[BeforeAfterNOOFTIMES] = {nullptr};
TH2F* fhMultiplicityVsPvMultiplicity[BeforeAfterNOOFTIMES] = {nullptr};
TH2F* fhPvMultiplicityVsCentrality[BeforeAfterNOOFTIMES] = {nullptr};
TH2F* fhPvMultiplicityVsT0cMultiplicity[BeforeAfterNOOFTIMES] = {nullptr};
TH2F* fhPvMultiplicityVsT0aMultiplicity[BeforeAfterNOOFTIMES] = {nullptr};
TH2F* fhPvMultiplicityVsV0aMultiplicity[BeforeAfterNOOFTIMES] = {nullptr};
TH2F* fhV0aMultiplicityVsCentrality[BeforeAfterNOOFTIMES] = {nullptr};
TH2F* fhV0aMultiplicityVsT0cMultiplicity[BeforeAfterNOOFTIMES] = {nullptr};
TH2F* fhV0aMultiplicityVsT0aMultiplicity[BeforeAfterNOOFTIMES] = {nullptr};
TH2F* fhT0cMultiplicityVsCentrality[BeforeAfterNOOFTIMES] = {nullptr};
TH2F* fhT0cMultiplicityVsT0aMultiplicity[BeforeAfterNOOFTIMES] = {nullptr};
TH2F* fhT0CentralityVsCentrality[BeforeAfterNOOFTIMES] = {nullptr};
TH2F* fhV0aCentralityVsCentrality[BeforeAfterNOOFTIMES] = {nullptr};
TH2F* fhNtpvCentralityVsCentrality[BeforeAfterNOOFTIMES] = {nullptr};

/* track histograms */
TH1F* fhPB = nullptr;
std::vector<TH1F*> fhPA;
TH1F* fhPtB = nullptr;
std::vector<TH1F*> fhPtA;
TH1F* fhPtPosB = nullptr;
std::vector<TH1F*> fhPtPosA;
TH1F* fhPtNegB = nullptr;
std::vector<TH1F*> fhPtNegA;
std::vector<TH2F*> fhNPosNegA;
std::vector<TH1F*> fhDeltaNA;

TH1F* fhEtaB = nullptr;
TH1F* fhEtaA = nullptr;

TH1F* fhPhiB = nullptr;
TH1F* fhPhiA = nullptr;

TH1F* fhDCAxyB = nullptr;
TH1F* fhDCAxyA = nullptr;
TH1F* fhFineDCAxyA = nullptr;
TH1F* fhDCAzB = nullptr;
TH1F* fhDCAzA = nullptr;
TH1F* fhFineDCAzA = nullptr;

TH2D* fhAmbiguousTrackType = nullptr;
TH2F* fhAmbiguousTrackPt = nullptr;
TH2F* fhAmbiguityDegree = nullptr;
TH2F* fhCompatibleCollisionsZVtxRms = nullptr;

/* MC generator level event/collision histograms */
TH1F* fhTrueCentMultB = nullptr;
TH1F* fhTrueCentMultA = nullptr;
TH1F* fhTrueVertexZB = nullptr;
TH1F* fhTrueVertexZA = nullptr;
TH1F* fhTrueVertexZAA = nullptr;

/* MC generator level particle histograms */
TH1F* fhTruePB = nullptr;
std::vector<TH1F*> fhTruePA;
TH1F* fhTruePtB = nullptr;
std::vector<TH1F*> fhTruePtA;
TH1F* fhTruePtPosB = nullptr;
std::vector<TH1F*> fhTruePtPosA;
TH1F* fhTruePtNegB = nullptr;
std::vector<TH1F*> fhTruePtNegA;
std::vector<TH2F*> fhTrueNPosNegA;
std::vector<TH1F*> fhTrueDeltaNA;

TH1F* fhTrueEtaB = nullptr;
TH1F* fhTrueEtaA = nullptr;

TH1F* fhTruePhiB = nullptr;
TH1F* fhTruePhiA = nullptr;

TH1F* fhTrueDCAxyB = nullptr;
TH1F* fhTrueDCAxyA = nullptr;
TH1F* fhTrueDCAzB = nullptr;
TH1F* fhTrueDCAxyBid = nullptr;
TH1F* fhTrueDCAzA = nullptr;

//============================================================================================
// The DptDptFilter multiplicity counters
//============================================================================================
std::vector<int> trkMultPos;  // multiplicity of positive tracks
std::vector<int> trkMultNeg;  // multiplicity of negative tracks
std::vector<int> partMultPos; // multiplicity of positive particles
std::vector<int> partMultNeg; // multiplicity of negative particles
} // namespace o2::analysis::dptdptfilter

using namespace dptdptfilter;

/* we need this for the time being from TableHelper.h */
/// Function to check for a specific configurable from another task in the current workflow and fetch its value. Useful for tasks that need to know the value of a configurable in another task.
/// @param initContext initContext of the init function
/// @param taskName name of the task to check for
/// @param optName name of the option to check for
/// @param value value of the option to set
/// @param verbose if true, print debug messages
template <>
bool o2::common::core::getTaskOptionValue(o2::framework::InitContext& initContext, const std::string& taskName, const std::string& optName, o2::framework::LabeledArray<std::string>& value, const bool verbose)
{
  if (verbose) {
    LOG(info) << "Checking for option '" << optName << "' in task '" << taskName << "'";
  }
  const auto& workflows = initContext.services().get<o2::framework::RunningWorkflowInfo const>();
  int deviceCounter = 0;
  bool found = false;
  for (auto const& device : workflows.devices) {
    if (verbose) {
      LOG(info) << " Device " << deviceCounter++ << " " << device.name;
    }
    if (device.name == taskName) { // Found the mother task
      int optionCounter = 0;
      for (o2::framework::ConfigParamSpec const& option : device.options) {
        if (verbose) {
          LOG(info) << "  Option " << optionCounter++ << " " << option.name << " of type " << static_cast<int>(option.type) << " = '" << option.defaultValue.asString() << "'";
        }
        if (option.name == optName) {
          value = option.defaultValue.get<o2::framework::LabeledArray<std::string>>();
          return true;
        }
      }
      return found;
    }
  }
  return false;
}

//////////////////////////////////////////////////////////////////////////////
// Multiplicity in principle for on the fly generated events
//////////////////////////////////////////////////////////////////////////////

/// \brief The generator level multiplicity of a collision, for the on the fly MC productions
/// Each estimator counts the charged particles in the pseudorapidity acceptance of a detector. A first pass fills, for
/// every estimator, its distribution versus dNch/deta in |eta| < 0.5; the percentile histograms built from them are
/// stored in the CCDB, and a second pass assigns the multiplicity class with the percentile histogram of its class estimator
struct Multiplicity {
  /// \brief The generator level multiplicity estimators
  enum MultEst {
    kV0M = 0, ///< Run 2 V0A plus V0C
    kCL1,     ///< |eta| < 1.4
    kCL1GAP,  ///< 0.8 < |eta| < 1.4
    kFT0M,    ///< FT0A plus FT0C
    kFT0A,    ///< FT0A
    kFT0C,    ///< FT0C
    kFV0A,    ///< FV0A
    kNoOfEstimators
  };

  /// \brief A pseudorapidity range: min < eta < max
  struct EtaRange {
    float min;
    float max;
  };

  /// \brief The definition of a generator level multiplicity estimator
  struct EstimatorDefinition {
    const char* name;                 ///< the estimator name
    std::vector<EtaRange> acceptance; ///< the pseudorapidity ranges where the charged particles are counted
    const char* multiplicityName;     ///< the name of the estimator versus dNch/deta histogram, first pass
    const char* percentileName;       ///< the name of the percentile histogram in the OTF CCDB list, second pass
  };

  /// \brief The estimator definitions, in estimator order. The names of the Run 2 estimators histograms are kept
  static inline const std::array<EstimatorDefinition, kNoOfEstimators> estimators = {{
    {.name = "V0M", .acceptance = {{.min = 2.8f, .max = 5.1f}, {.min = -3.7f, .max = -1.7f}}, .multiplicityName = "V0Multiplicity", .percentileName = "V0MCentMult"},
    {.name = "CL1", .acceptance = {{.min = -1.4f, .max = 1.4f}}, .multiplicityName = "CL1Multiplicity", .percentileName = "CL1MCentMult"},
    {.name = "CL1GAP", .acceptance = {{.min = -1.4f, .max = -0.8f}, {.min = 0.8f, .max = 1.4f}}, .multiplicityName = "CL1EtaGapMultiplicity", .percentileName = "CL1EtaGapMCentMult"},
    {.name = "FT0M", .acceptance = {{.min = 3.5f, .max = 4.9f}, {.min = -3.3f, .max = -2.1f}}, .multiplicityName = "FT0MMultiplicity", .percentileName = "FT0MCentMult"},
    {.name = "FT0A", .acceptance = {{.min = 3.5f, .max = 4.9f}}, .multiplicityName = "FT0AMultiplicity", .percentileName = "FT0ACentMult"},
    {.name = "FT0C", .acceptance = {{.min = -3.3f, .max = -2.1f}}, .multiplicityName = "FT0CMultiplicity", .percentileName = "FT0CCentMult"},
    {.name = "FV0A", .acceptance = {{.min = 2.2f, .max = 5.0f}}, .multiplicityName = "FV0AMultiplicity", .percentileName = "FV0ACentMult"},
  }};

  /// \brief The multiplicity class assigned when there is no class estimator or no percentile histogram for it
  static constexpr float MultiplicityClassWithoutPercentiles = 50.0f;
  /// \brief The multiplicity class of collisions which are not INEL > 0: outside every class
  static constexpr float MultiplicityClassNotInelGt0 = 105.0f;

  static constexpr float KForMultiplicityPtLowLimit = 0.001f;
  static constexpr float KForMultiplicityPtHighLimit = 50.0f;

  /// \brief The generator level estimator for a centrality/multiplicity estimator: false if there is none
  static bool getEstimatorFor(CentMultEstimatorType centMultEstimator, MultEst& estimator)
  {
    switch (centMultEstimator) {
      case CentMultV0M:
        estimator = kV0M;
        return true;
      case CentMultCL1:
        estimator = kCL1;
        return true;
      case CentMultFT0M:
        estimator = kFT0M;
        return true;
      case CentMultFT0A:
        estimator = kFT0A;
        return true;
      case CentMultFT0C:
        estimator = kFT0C;
        return true;
      case CentMultFV0A:
        estimator = kFV0A;
        return true;
      default:
        return false;
    }
  }

  /// \brief Sets the class estimator from the centrality/multiplicity estimator. With no estimator (NOCM) every
  /// INEL > 0 collision gets the multiplicity class MultiplicityClassWithoutPercentiles. Other estimators are not available at generator level
  void setClassEstimator(CentMultEstimatorType centMultEstimator)
  {
    hasClassEstimator = getEstimatorFor(centMultEstimator, classEstimator);
    if (!hasClassEstimator && centMultEstimator != CentMultNOCM) {
      LOGF(fatal, "Centrality/multiplicity estimator %s is not available at generator level. Use V0M, CL1, FT0M, FT0A, FT0C, FV0A or NOCM", getCentMultEstimatorName(centMultEstimator).data());
    }
    LOGF(info, "Generator level multiplicity classes from %s", hasClassEstimator ? estimators[classEstimator].name : "none: every INEL > 0 collision in the 50% class");
  }

  float getMultiplicityClass() const { return multiplicityClass; }
  float getMultiplicity() const { return multiplicity; }

  bool hasClassEstimator = false;                               ///< whether there is a class estimator
  MultEst classEstimator = kV0M;                                ///< the class estimator, if there is one
  float multiplicityClass = -1.0f;                              ///< the multiplicity class of the current collision
  float multiplicity = 0.0f;                                    ///< the class estimator multiplicity of the current collision
  bool inelgth0 = false;                                        ///< whether the current collision is INEL > 0
  bool fillEstimatorDistributions = false;                      ///< whether the estimator distributions are allocated and filled: first pass only
  std::array<int, kNoOfEstimators> estimatorCounts{};           ///< the charged particles counted by each estimator
  int dNchdEta = 0;                                             ///< the charged particles in |eta| < 0.5
  int nPart = 0;                                                ///< the charged particles analyzed
  TH1F* fhNPartTot = nullptr;                                   ///< total number of particles analyzed
  TH1F* fhMultiplicity = nullptr;                               ///< the multiplicity class distribution
  std::array<TH2F*, kNoOfEstimators> fhEstimatorMultiplicity{}; ///< each estimator versus dNch/deta, first pass only
  const TH1* fhClassPercentile = nullptr;                       ///< the percentile histogram of the class estimator, second pass

  /// \brief Allocates the histograms
  /// \param withEstimatorDistributions whether to allocate and fill the estimator distributions: the first pass, which
  /// produces them, does; the second pass, which takes the percentiles from the CCDB, does not need their memory
  void init(TList* hlist, bool withEstimatorDistributions)
  {
    fhNPartTot = new TH1F("CollisionNpart", "Collision analyzed particles;number of particles;counts", 8000, -0.5, 8000 - 0.5);
    fhMultiplicity = new TH1F("CollisionMultiplicity", "Event multiplicity;multiplicity (%);counts", 101, -0.5, 101 - 0.5);
    hlist->Add(fhNPartTot);
    hlist->Add(fhMultiplicity);
    fillEstimatorDistributions = withEstimatorDistributions;
    if (!fillEstimatorDistributions) {
      LOGF(info, "Generator level multiplicity: estimator distributions not produced, the percentiles come from the CCDB");
      return;
    }
    for (int est = 0; est < kNoOfEstimators; ++est) {
      const char* name = estimators[est].name;
      fhEstimatorMultiplicity[est] = new TH2F(estimators[est].multiplicityName, TString::Format("%s;%s;d#it{N}/d#eta;counts", name, name), 3000, -9.5, 3000 - 9.5, 2500, -9.5, 2500 - 9.5);
      hlist->Add(fhEstimatorMultiplicity[est]);
    }
  }

  /// \brief Takes the percentile histogram of the class estimator from the OTF CCDB list
  void setMultiplicityPercentiles(TList* list)
  {
    LOGF(info, "setMultiplicityPercentiles(). From list %s", list->GetName());
    if (!hasClassEstimator) {
      LOGF(info, "No class estimator: percentiles not used");
      return;
    }
    fhClassPercentile = dynamic_cast<TH1*>(list->FindObject(estimators[classEstimator].percentileName));
    if (fhClassPercentile == nullptr) {
      LOGF(fatal, "setMultiplicityPercentiles(). Percentile histogram %s for the %s estimator not found in the OTF list", estimators[classEstimator].percentileName, estimators[classEstimator].name);
    }
  }

  template <typename Particle>
  bool addParticleToMultiplicity(const Particle& p)
  {
    /* on the fly MC production                                  */
    /* event multiplicity as number of primary charged particles */
    /* based on AliAnalysisTaskPhiCorrelations implementation    */
    int pdgcode = std::abs(p.pdgCode());
    auto isIn = [](const Particle& p, EtaRange const& range) {
      return (range.min < p.eta() && p.eta() < range.max);
    };

    /* pdg checks */
    switch (pdgcode) {
      case kPiPlus:
      case kKPlus:
      case kProton:
        /* not clear if we should use IsPhysicalPrimary here */
        if (KForMultiplicityPtLowLimit < p.pt() && p.pt() < KForMultiplicityPtHighLimit) {
          if (p.eta() < 1.0f && -1.0f < p.eta()) {
            inelgth0 = true;
          }
          for (int est = 0; est < kNoOfEstimators; ++est) {
            for (auto const& range : estimators[est].acceptance) {
              if (isIn(p, range)) {
                estimatorCounts[est]++;
              }
            }
          }
          if (isIn(p, {.min = -0.5f, .max = 0.5f})) {
            dNchdEta++;
          }
          nPart++;
        }
        break;
      default:
        break;
    }
    return true;
  }

  template <typename CollisionParticles>
  void extractMultiplicity(const CollisionParticles& particles)
  {
    multiplicityClass = MultiplicityClassNotInelGt0;
    multiplicity = 0;
    inelgth0 = false;
    nPart = 0;
    estimatorCounts.fill(0);
    dNchdEta = 0;

    for (auto const& particle : particles) {
      addParticleToMultiplicity(particle);
    }

    if (inelgth0) {
      fhNPartTot->Fill(nPart);
      if (fillEstimatorDistributions) {
        for (int est = 0; est < kNoOfEstimators; ++est) {
          fhEstimatorMultiplicity[est]->Fill(estimatorCounts[est], dNchdEta);
        }
      }
      if (hasClassEstimator) {
        multiplicity = estimatorCounts[classEstimator];
        multiplicityClass = (fhClassPercentile != nullptr) ? fhClassPercentile->GetBinContent(fhClassPercentile->FindFixBin(multiplicity)) : MultiplicityClassWithoutPercentiles;
      } else {
        multiplicityClass = MultiplicityClassWithoutPercentiles;
      }
      fhMultiplicity->Fill(multiplicityClass);
    }
  }
};

//////////////////////////////////////////////////////////////////////////////////
/// Centrality/multiplicity correlations exclusion
/// TODO: adaptation to Run 1/Run 2
//////////////////////////////////////////////////////////////////////////////////
template <typename CollisionObject, typename TrackListObject>
inline void storeMultiplicitiesAndCentralities(CollisionObject const& collision, TrackListObject const& tracks)
{
  int nGlobalTracks = 0;
  for (auto const& track : tracks) {
    if (track.isGlobalTrack()) {
      nGlobalTracks++;
    }
  }
  for (CentMultCorrelationsParams ipar = CentMultCorrelationsMT0A; ipar < CentMultCorrelationsNOOFPARAMS; ++ipar) {
    switch (ipar) {
      case CentMultCorrelationsMT0A:
        collisionMultiplicityCentralityObservables[ipar] = collision.multFT0A();
        break;
      case CentMultCorrelationsMT0C:
        collisionMultiplicityCentralityObservables[ipar] = collision.multFT0C();
        break;
      case CentMultCorrelationsMT0M:
        collisionMultiplicityCentralityObservables[ipar] = collision.multFT0M();
        break;
      case CentMultCorrelationsMV0A:
        collisionMultiplicityCentralityObservables[ipar] = collision.multFV0A();
        break;
      case CentMultCorrelationsMV0C:
        collisionMultiplicityCentralityObservables[ipar] = collision.multFV0C();
        break;
      case CentMultCorrelationsMV0M:
        collisionMultiplicityCentralityObservables[ipar] = collision.multFV0M();
        break;
      case CentMultCorrelationsMNGLTRK:
        collisionMultiplicityCentralityObservables[ipar] = nGlobalTracks;
        break;
      case CentMultCorrelationsMNPVC:
        collisionMultiplicityCentralityObservables[ipar] = collision.multNTracksPV();
        break;
      case CentMultCorrelationsCT0A:
        if constexpr (framework::has_type_v<aod::cent::CentFT0A, typename CollisionObject::all_columns>) {
          collisionMultiplicityCentralityObservables[ipar] = collision.centFT0A();
        }
        break;
      case CentMultCorrelationsCT0C:
        if constexpr (framework::has_type_v<aod::cent::CentFT0C, typename CollisionObject::all_columns>) {
          collisionMultiplicityCentralityObservables[ipar] = collision.centFT0C();
        }
        break;
      case CentMultCorrelationsCT0M:
        if constexpr (framework::has_type_v<aod::cent::CentFT0M, typename CollisionObject::all_columns>) {
          collisionMultiplicityCentralityObservables[ipar] = collision.centFT0M();
        }
        break;
      case CentMultCorrelationsCV0A:
        if constexpr (framework::has_type_v<aod::cent::CentFV0A, typename CollisionObject::all_columns>) {
          collisionMultiplicityCentralityObservables[ipar] = collision.centFV0A();
        }
        break;
      case CentMultCorrelationsCNTPV:
        if constexpr (framework::has_type_v<aod::cent::CentNTPV, typename CollisionObject::all_columns>) {
          collisionMultiplicityCentralityObservables[ipar] = collision.centNTPV();
        }
        break;
      default:
        break;
    }
  }
}

//////////////////////////////////////////////////////////////////////////////
// The filter class
//////////////////////////////////////////////////////////////////////////////

struct DptDptFilter {
  struct : ConfigurableGroup {
    std::string prefix = "cfgCCDB";
    Configurable<std::string> url{"url", "http://ccdb-test.cern.ch:8080", "The CCDB url for the input file"};
    Configurable<std::string> pathNameCorrections{"pathNameCorrections", "", "The CCDB path for the corrections file. Default \"\", i.e. don't load from CCDB"};
    Configurable<std::string> pathNamePID{"pathNamePID", "", "The CCDB path for the PID adjusts file. Default \"\", i.e. don't load from CCDB"};
    Configurable<std::string> pathNameOTF{"pathNameOTF", "", "The CCDB path for the OTF configuration file. Default \"\", i.e. don't load from CCDB"};
    Configurable<std::string> dateCorrections{"dateCorrections", "20220307", "The CCDB date for the corrections input file"};
    Configurable<std::string> datePID{"datePID", "20220307", "The CCDB date for the PID adjustments input file"};
    Configurable<std::string> dateOTF{"dateOTF", "20260306", "The CCDB date for the OTF configuration file"};
    Configurable<std::string> suffix{"suffix", "", "Dataset period suffix for metadata discrimination"};
  } cfginputfile;
  Configurable<bool> cfgFullDerivedData{"cfgFullDerivedData", false, "Produce the full derived data for external storage. Default false"};
  Configurable<std::string> cfgCentMultEstimator{"cfgCentMultEstimator", "V0M", "Centrality/multiplicity estimator detector: V0M,CL0,CL1,FV0A,FT0M,FT0A,FT0C,NTPV,NOCM: none. Default V0M"};

  struct : ConfigurableGroup {
    std::string prefix = "cfgEventSelection";
    Configurable<bool> fillQc{"fillQc", false, "Fill the quality control histograms. Default: false"};
    Configurable<int64_t> minOrbit{"minOrbit", -1, "Lowest orbit to track"};
    Configurable<int64_t> maxOrbit{"maxOrbit", INT64_MAX, "Highest orbit to track"};
    Configurable<std::string> rctSource{"rctSource", "None", "RCT selection source: None,CBT,CBT_hadronPID,CBT_electronPID,CBT_calo,CBT_muon,CBT_muon_glo. Default: None"};
#define SYSTEMNAME(sysid) systemExternalNamesMap.at(sysid).data()
#define MULTSRCNAME(msrcid) multiplicitySourceConfigNamesMap.at(msrcid).data()
    Configurable<LabeledArray<float>> multiplicityUpperLimit{"multiplicityUpperLimit", {MultiplicityUpperLimitBase[0], 11, 8, {SYSTEMNAME(0), SYSTEMNAME(1), SYSTEMNAME(2), SYSTEMNAME(3), SYSTEMNAME(4), SYSTEMNAME(5), SYSTEMNAME(6), SYSTEMNAME(7), SYSTEMNAME(8), SYSTEMNAME(9), SYSTEMNAME(10)}, {MULTSRCNAME(0), MULTSRCNAME(1), MULTSRCNAME(2), MULTSRCNAME(3), MULTSRCNAME(4), MULTSRCNAME(5), MULTSRCNAME(6), MULTSRCNAME(7)}}, "Upper limits for the multiplicity observables"};
    Configurable<LabeledArray<std::string>> multiplicitiesExclusionFormula{"multiplicitiesExclusionFormula", {multiplicityCentralityCorrelationsFormulaBase[0], 11, 1, {SYSTEMNAME(0), SYSTEMNAME(1), SYSTEMNAME(2), SYSTEMNAME(3), SYSTEMNAME(4), SYSTEMNAME(5), SYSTEMNAME(6), SYSTEMNAME(7), SYSTEMNAME(8), SYSTEMNAME(9), SYSTEMNAME(10)}, {"Exclusion formula"}}, "Formula for excluding outliers of the multiplicities correlations. Use any parameter from centMultCorrelationsParamsMap"};
    Configurable<std::string> triggSel{"triggSel", "mb+nocollintrstd+nocollinrofstd+nosamebunchpup+isvtxitstpc+gooditslayerall", "Trigger selection: check \'triggerSelectionBitsMap\' for options. Default: mb+nocollintrstd+nocollinrofstd+nosamebunchpup+isvtxitstpc+gooditslayerall"};
    struct : ConfigurableGroup {
      std::string prefix = "cfgEventSelection.occupancySelection";
      Configurable<std::string> occupancyEstimation{"occupancyEstimation", "None", "Occupancy estimation: None, Tracks, FT0C. Default None"};
      Configurable<float> minOccupancy{"minOccupancy", 0.0f, "Minimum allowed occupancy. Depends on the occupancy estimation"};
      Configurable<float> maxOccupancy{"maxOccupancy", 1e6f, "Maximum allowed occupancy. Depends on the occupancy estimation"};
    } occupancySelection;
  } cfgEventSelection;
  Configurable<LabeledArray<std::string>> cfgSystemForPeriod{"cfgSystemForPeriod", {periodsOnSystemType[0], 11, 1, {SYSTEMNAME(0), SYSTEMNAME(1), SYSTEMNAME(2), SYSTEMNAME(3), SYSTEMNAME(4), SYSTEMNAME(5), SYSTEMNAME(6), SYSTEMNAME(7), SYSTEMNAME(8), SYSTEMNAME(9), SYSTEMNAME(10)}, {"Periods separated by commas"}}, "List of periods associated to each system type"};
  Configurable<std::string> cfgDataType{"cfgDataType", "data", "Data type: data, datanoevsel, MC, FastMC, OnTheFlyMC. Default data"};
  Configurable<std::string> cfgCentSpec{"cfgCentSpec", "00-10,10-20,20-30,30-40,40-50,50-60,60-70,70-80", "Centrality/multiplicity ranges in min-max separated by commas"};
  Configurable<float> cfgOverallMinP{"cfgOverallMinP", 0.0f, "The overall minimum momentum for the analysis. Default: 0.0"};
  struct : ConfigurableGroup {
    std::string prefix = "cfgTpcExclusion";
    Configurable<int> method{"method", 0, "The method for excluding tracks within the TPC. 0: no exclusion; 1: static; 2: dynamic. Default: 0"};
    Configurable<std::string> positiveLowCut{"positiveLowCut", "0.0787/x - 0.0236", "The lower cut function for positive tracks"};
    Configurable<std::string> positiveUpCut{"positiveUpCut", "0.0892/x + 0.0251", "The upper cut function for positive tracks"};
    Configurable<std::string> negativeLowCut{"negativeLowCut", "pi/9.0 - (0.0892/x + 0.0251)", "The lower cut function for negative tracks"};
    Configurable<std::string> negativeUpCut{"negativeUpCut", "pi/9 - (0.0787/x - 0.0236)", "The upper cut function for negative tracks"};
  } cfgTpcExclusion;
  Configurable<o2::analysis::DptDptBinningCuts> cfgBinning{"cfgBinning",
                                                           {.mZVtxbins = 28, .mZVtxmin = -7.0, .mZVtxmax = 7.0, .mPTbins = 18, .mPTmin = 0.2, .mPTmax = 2.0, .mEtabins = 16, .mEtamin = -0.8, .mEtamax = 0.8, .mPhibins = 72, .mPhibinshift = 0.5},
                                                           "triplets - nbins, min, max - for z_vtx, pT, eta and phi, binning plus bin fraction of phi origin shift"};
  Configurable<bool> cfgTraceCollId0{"cfgTraceCollId0", false, "Trace particles in collisions id 0. Default false"};

  OutputObj<TList> fOutput{"DptDptFilterCollisionsInfo", OutputObjHandlingPolicy::AnalysisObject};

  Produces<aod::DptDptCFAcceptedCollisions> acceptedcollisions;
  Produces<aod::DptDptCFCollisionsInfo> collisionsinfo;
  Produces<aod::DptDptCFAcceptedTrueCollisions> acceptedtrueevents;
  Produces<aod::DptDptCFGenCollisionsInfo> gencollisionsinfo;

  Multiplicity multiplicity;
  std::string otfGenerator;
  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  bool storedCcdbInfo = false;
  Preslice<DptDptFullTracksDetLevel> perCollision = aod::track::collisionId;

  void init(InitContext& initContext)
  {
    using namespace dptdptfilter;

    LOGF(info, "DptDptFilterTask::init()");

    fullDerivedData = cfgFullDerivedData;

    /* update with the configurable values */
    /* the binning */
    ptbins = cfgBinning->mPTbins;
    ptlow = cfgBinning->mPTmin;
    ptup = cfgBinning->mPTmax;
    etabins = cfgBinning->mEtabins;
    etalow = cfgBinning->mEtamin;
    etaup = cfgBinning->mEtamax;
    zvtxbins = cfgBinning->mZVtxbins;
    zvtxlow = cfgBinning->mZVtxmin;
    zvtxup = cfgBinning->mZVtxmax;
    /* the track types and combinations */
    /* the centrality/multiplicity estimation */
    if (doprocessWithoutCent || doprocessWithoutCentDetectorLevel || doprocessWithoutCentGeneratorLevel) {
      fCentMultEstimator = CentMultNOCM;
    } else {
      fCentMultEstimator = getCentMultEstimator(cfgCentMultEstimator.value.c_str());
    }
    /* RCT information usage */
    if (cfgEventSelection.rctSource.value == "None") {
      useRctInformation = false;
    } else {
      /* for the time being we don't require ZDC and treat limited acceptance as faulty */
      rctChecker.init(cfgEventSelection.rctSource.value, false, true);
      useRctInformation = true;
    }

    /* the occupancy selection */
    fOccupancyEstimation = getOccupancyEstimator(cfgEventSelection.occupancySelection.occupancyEstimation.value.c_str());
    fMinOccupancy = cfgEventSelection.occupancySelection.minOccupancy;
    fMaxOccupancy = cfgEventSelection.occupancySelection.maxOccupancy;

    /* the trigger selection */
    triggerSelectionFlags = getTriggerSelection(cfgEventSelection.triggSel.value.c_str());
    traceCollId0 = cfgTraceCollId0;

    /* get the data type and the system type */
    fDataType = getDataType(cfgDataType);
    if (fDataType != kOnTheFly) {
      fSystem = getSystemType(cfgSystemForPeriod.value);
      fLhcRun = multRunForSystemMap.at(fSystem);
    } else {
      std::string tmpstr;
      getTaskOptionValue(initContext, "generator-task", "configFile", tmpstr, false);
      TString fullPath = tmpstr;
      auto tokens = fullPath.Tokenize("/");
      if (tokens->GetEntries() > 0) {
        otfGenerator = TString(tokens->At(tokens->GetEntries() - 1)->GetName()).ReplaceAll(".ini", "");
      } else {
        /* let's take it from the time being from the data type string */
        otfGenerator = TString(cfgDataType).ReplaceAll("OnTheFlyMC_", "");
      }
      delete tokens;
      LOGF(info, "The generator configuration file: %s", otfGenerator.c_str());
    }

    /* the multiplicities outliers exclusion */
    multiplicityCentralityCorrelationsExclusion = getExclusionFormula(cfgEventSelection.multiplicitiesExclusionFormula->getData()[fSystem][0].c_str());

    /* create the output list which will own the task histograms */
    TList* fOutputList = new TList();
    fOutputList->SetOwner(true);
    fOutput.setObject(fOutputList);

    if ((fDataType == kData) || (fDataType == kDataNoEvtSel) || (fDataType == kMC)) {
      /* create the reconstructed data histograms */
      fhEventSelection = new TH1D("EventSelection", ";;counts", CollSelNOOFFLAGS, -0.5f, static_cast<float>(CollSelNOOFFLAGS) - 0.5f);
      for (int ix = 0; ix < CollSelNOOFFLAGS; ++ix) {
        fhEventSelection->GetXaxis()->SetBinLabel(ix + 1, collisionSelectionExternalNamesMap.at(ix).data());
      }
      fhTriggerSelection = new TH1D("TriggerSelection", ";;counts", TriggSelNOOFTRIGGERS, -0.5f, static_cast<float>(TriggSelNOOFTRIGGERS) - 0.5f);
      for (int ix = 0; ix < TriggSelNOOFTRIGGERS; ++ix) {
        fhTriggerSelection->GetXaxis()->SetBinLabel(ix + 1, TString::Format("#color[%d]{%s}", triggerSelectionFlags.test(ix) ? 2 : 1, triggerSelectionExternalNamesMap.at(ix).data()).Data());
      }
      fhTriggerSelectionCorrelations = new TH2D("TriggerSelectionCorrelations", ";;;counts",
                                                TriggSelNOOFTRIGGERS, -0.5f, static_cast<float>(TriggSelNOOFTRIGGERS) - 0.5f,
                                                TriggSelNOOFTRIGGERS, -0.5f, static_cast<float>(TriggSelNOOFTRIGGERS) - 0.5f);
      for (int ixy = 0; ixy < TriggSelNOOFTRIGGERS; ++ixy) {
        fhTriggerSelectionCorrelations->GetXaxis()->SetBinLabel(ixy + 1, TString::Format("#color[%d]{%s}", triggerSelectionFlags.test(ixy) ? 2 : 1, triggerSelectionExternalNamesMap.at(ixy).data()).Data());
        fhTriggerSelectionCorrelations->GetYaxis()->SetBinLabel(ixy + 1, TString::Format("#color[%d]{%s}", triggerSelectionFlags.test(ixy) ? 2 : 1, triggerSelectionExternalNamesMap.at(ixy).data()).Data());
      }

      fhVertexZB = new TH1F("VertexZB", "Vertex Z; z_{vtx}", 60, -15, 15);
      fhVertexZA = new TH1F("VertexZA", "Vertex Z; z_{vtx}", zvtxbins, zvtxlow, zvtxup);

/* helpers for the multiplicity/centrality axes definition */
#define DPTDPTCENTRALITYAXIS 105, 0.f, 105.0f
#define DPTDPTFWMULTIPLICITYAXIS(est) 1000, 0.0f, cfgEventSelection.multiplicityUpperLimit->getData()[fSystem][est]
#define DPTDPTMULTIPLICITYAXIS(est) cfgEventSelection.multiplicityUpperLimit->getData()[fSystem][est] + 1, 0.0f, cfgEventSelection.multiplicityUpperLimit->getData()[fSystem][est] + 1.0f

      std::string_view multestimator = getCentMultEstimatorName(fCentMultEstimator);
      fhCentMultB = new TH1F("CentralityB", "Centrality before cut; centrality (%)", DPTDPTCENTRALITYAXIS);
      fhCentMultA = new TH1F("CentralityA", "Centrality; centrality (%)", DPTDPTCENTRALITYAXIS);
      fhMultB = new TH1F("MultB", TString::Format("%s Multiplicity before cut;%s Multiplicity;Collisions", multestimator.data(), multestimator.data()), DPTDPTFWMULTIPLICITYAXIS(estimatorMultiplicitySourceMap.at(fCentMultEstimator)));
      fhMultA = new TH1F("MultA", TString::Format("%s Multiplicity;%s Multiplicity;Collisions", multestimator.data(), multestimator.data()), DPTDPTFWMULTIPLICITYAXIS(estimatorMultiplicitySourceMap.at(fCentMultEstimator)));

      if (cfgEventSelection.fillQc) {
        /* the quality control histograms */
        for (int i = 0; i < BeforeAfterNOOFTIMES; ++i) {
          fhMultiplicityVsCentrality[i] = new TH2F(TString::Format("MultiplicityVsCentrality%s", beforeAfterSuffix[i].c_str()).Data(), TString::Format("%s;%s centrality (%%);Global tracks", beforeAfterName[i].c_str(), multestimator.data()).Data(), DPTDPTCENTRALITYAXIS, DPTDPTMULTIPLICITYAXIS(MultSourceNtracks));
          fhMultiplicityVsT0cMultiplicity[i] = new TH2F(TString::Format("MultiplicityVsT0cMultiplicity%s", beforeAfterSuffix[i].c_str()).Data(), TString::Format("%s;T0C Multiplicity;Global tracks", beforeAfterName[i].c_str()).Data(), DPTDPTFWMULTIPLICITYAXIS(MultSourceT0C), DPTDPTMULTIPLICITYAXIS(MultSourceNtracks));
          fhMultiplicityVsT0aMultiplicity[i] = new TH2F(TString::Format("MultiplicityVsT0aMultiplicity%s", beforeAfterSuffix[i].c_str()).Data(), TString::Format("%s;T0A Multiplicity;Global tracks", beforeAfterName[i].c_str()).Data(), DPTDPTFWMULTIPLICITYAXIS(MultSourceT0A), DPTDPTMULTIPLICITYAXIS(MultSourceNtracks));
          fhMultiplicityVsV0aMultiplicity[i] = new TH2F(TString::Format("MultiplicityVsV0aMultiplicity%s", beforeAfterSuffix[i].c_str()).Data(), TString::Format("%s;V0A Multiplicity;Global tracks", beforeAfterName[i].c_str()).Data(), DPTDPTFWMULTIPLICITYAXIS(MultSourceV0A), DPTDPTMULTIPLICITYAXIS(MultSourceNtracks));
          fhMultiplicityVsPvMultiplicity[i] = new TH2F(TString::Format("MultiplicityVsPvMultiplicity%s", beforeAfterSuffix[i].c_str()).Data(), TString::Format("%s;PV contributors;Global tracks", beforeAfterName[i].c_str()).Data(), DPTDPTMULTIPLICITYAXIS(MultSourcePvContributors), DPTDPTMULTIPLICITYAXIS(MultSourceNtracks));
          fhPvMultiplicityVsCentrality[i] = new TH2F(TString::Format("PvMultiplicityVsCentrality%s", beforeAfterSuffix[i].c_str()).Data(), TString::Format("%s;%s centrality (%%);PV contributors", beforeAfterName[i].c_str(), multestimator.data()).Data(), DPTDPTCENTRALITYAXIS, DPTDPTMULTIPLICITYAXIS(MultSourcePvContributors));
          fhPvMultiplicityVsT0cMultiplicity[i] = new TH2F(TString::Format("PvMultiplicityVsT0cMultiplicity%s", beforeAfterSuffix[i].c_str()).Data(), TString::Format("%s;T0C multiplicity;PV contributors", beforeAfterName[i].c_str()).Data(), DPTDPTFWMULTIPLICITYAXIS(MultSourceT0C), DPTDPTMULTIPLICITYAXIS(MultSourcePvContributors));
          fhPvMultiplicityVsT0aMultiplicity[i] = new TH2F(TString::Format("PvMultiplicityVsT0aMultiplicity%s", beforeAfterSuffix[i].c_str()).Data(), TString::Format("%s;T0A multiplicity;PV contributors", beforeAfterName[i].c_str()).Data(), DPTDPTFWMULTIPLICITYAXIS(MultSourceT0A), DPTDPTMULTIPLICITYAXIS(MultSourcePvContributors));
          fhPvMultiplicityVsV0aMultiplicity[i] = new TH2F(TString::Format("PvMultiplicityVsV0aMultiplicity%s", beforeAfterSuffix[i].c_str()).Data(), TString::Format("%s;V0A multiplicity;PV contributors", beforeAfterName[i].c_str()).Data(), DPTDPTFWMULTIPLICITYAXIS(MultSourceV0A), DPTDPTMULTIPLICITYAXIS(MultSourcePvContributors));
          fhV0aMultiplicityVsCentrality[i] = new TH2F(TString::Format("V0aMultiplicityVsCentrality%s", beforeAfterSuffix[i].c_str()).Data(), TString::Format("%s;%s centrality (%%);V0A multiplicity", beforeAfterName[i].c_str(), multestimator.data()).Data(), DPTDPTCENTRALITYAXIS, DPTDPTFWMULTIPLICITYAXIS(MultSourceV0A));
          fhV0aMultiplicityVsT0cMultiplicity[i] = new TH2F(TString::Format("V0aMultiplicityVsT0cMultiplicity%s", beforeAfterSuffix[i].c_str()).Data(), TString::Format("%s;T0C multiplicity;V0A multiplicity", beforeAfterName[i].c_str()).Data(), DPTDPTFWMULTIPLICITYAXIS(MultSourceT0C), DPTDPTFWMULTIPLICITYAXIS(MultSourceV0A));
          fhV0aMultiplicityVsT0aMultiplicity[i] = new TH2F(TString::Format("V0aMultiplicityVsT0aMultiplicity%s", beforeAfterSuffix[i].c_str()).Data(), TString::Format("%s;T0A multiplicity;V0A multiplicity", beforeAfterName[i].c_str()).Data(), DPTDPTFWMULTIPLICITYAXIS(MultSourceT0A), DPTDPTFWMULTIPLICITYAXIS(MultSourceV0A));
          fhT0cMultiplicityVsCentrality[i] = new TH2F(TString::Format("T0cMultiplicityVsCentrality%s", beforeAfterSuffix[i].c_str()).Data(), TString::Format("%s;%s centrality (%%);T0C multiplicity", beforeAfterName[i].c_str(), multestimator.data()).Data(), DPTDPTCENTRALITYAXIS, DPTDPTFWMULTIPLICITYAXIS(MultSourceT0C));
          fhT0cMultiplicityVsT0aMultiplicity[i] = new TH2F(TString::Format("T0cMultiplicityVsT0aMultiplicity%s", beforeAfterSuffix[i].c_str()).Data(), TString::Format("%s;T0A multiplicity;T0C multiplicity", beforeAfterName[i].c_str()).Data(), DPTDPTFWMULTIPLICITYAXIS(MultSourceT0A), DPTDPTFWMULTIPLICITYAXIS(MultSourceT0C));
          fhT0CentralityVsCentrality[i] = new TH2F(TString::Format("T0CentralityVsCentrality%s", beforeAfterSuffix[i].c_str()).Data(), TString::Format("%s;%s centrality (%%);T0 centrality(%%)", beforeAfterName[i].c_str(), multestimator.data()).Data(), DPTDPTCENTRALITYAXIS, DPTDPTCENTRALITYAXIS);
          fhV0aCentralityVsCentrality[i] = new TH2F(TString::Format("V0aCentralityVsCentrality%s", beforeAfterSuffix[i].c_str()).Data(), TString::Format("%s;%s centrality (%%);V0A centrality (%%)", beforeAfterName[i].c_str(), multestimator.data()).Data(), DPTDPTCENTRALITYAXIS, DPTDPTCENTRALITYAXIS);
          fhNtpvCentralityVsCentrality[i] = new TH2F(TString::Format("NtpvCentralityVsCentrality%s", beforeAfterSuffix[i].c_str()).Data(), TString::Format("%s;%s centrality (%%);NTPV centrality (%%)", beforeAfterName[i].c_str(), multestimator.data()).Data(), DPTDPTCENTRALITYAXIS, DPTDPTCENTRALITYAXIS);
        }
      }

      /* add the hstograms to the output list */
      fOutputList->Add(fhEventSelection);
      fOutputList->Add(fhTriggerSelection);
      fOutputList->Add(fhTriggerSelectionCorrelations);
      fOutputList->Add(fhCentMultB);
      fOutputList->Add(fhCentMultA);
      fOutputList->Add(fhMultB);
      fOutputList->Add(fhMultA);
      fOutputList->Add(fhVertexZB);
      fOutputList->Add(fhVertexZA);
      if (cfgEventSelection.fillQc) {
        for (int i = 0; i < BeforeAfterNOOFTIMES; ++i) {
          /* the quality control histograms */
          fOutputList->Add(fhMultiplicityVsCentrality[i]);
          fOutputList->Add(fhMultiplicityVsT0cMultiplicity[i]);
          fOutputList->Add(fhMultiplicityVsT0aMultiplicity[i]);
          fOutputList->Add(fhMultiplicityVsV0aMultiplicity[i]);
          fOutputList->Add(fhMultiplicityVsPvMultiplicity[i]);
          fOutputList->Add(fhPvMultiplicityVsCentrality[i]);
          fOutputList->Add(fhPvMultiplicityVsT0cMultiplicity[i]);
          fOutputList->Add(fhPvMultiplicityVsT0aMultiplicity[i]);
          fOutputList->Add(fhPvMultiplicityVsV0aMultiplicity[i]);
          fOutputList->Add(fhV0aMultiplicityVsCentrality[i]);
          fOutputList->Add(fhV0aMultiplicityVsT0cMultiplicity[i]);
          fOutputList->Add(fhV0aMultiplicityVsT0aMultiplicity[i]);
          fOutputList->Add(fhT0cMultiplicityVsCentrality[i]);
          fOutputList->Add(fhT0cMultiplicityVsT0aMultiplicity[i]);
          fOutputList->Add(fhT0CentralityVsCentrality[i]);
          fOutputList->Add(fhV0aCentralityVsCentrality[i]);
          fOutputList->Add(fhNtpvCentralityVsCentrality[i]);
        }
      }
    }

    if ((fDataType != kData) && (fDataType != kDataNoEvtSel)) {
      /* create the true data histograms */
      fhTrueCentMultB = new TH1F("TrueCentralityB", "Centrality before (truth); centrality (%)", 100, 0, 100);
      fhTrueCentMultA = new TH1F("TrueCentralityA", "Centrality (truth); centrality (%)", 100, 0, 100);
      fhTrueVertexZB = new TH1F("TrueVertexZB", "Vertex Z before (truth); z_{vtx}", 60, -15, 15);
      fhTrueVertexZA = new TH1F("TrueVertexZA", "Vertex Z (truth); z_{vtx}", zvtxbins, zvtxlow, zvtxup);
      if (!doprocessOnTheFlyGeneratorLevel) {
        fhTrueVertexZAA = new TH1F("TrueVertexZAA", "Vertex Z (truth rec associated); z_{vtx}", zvtxbins, zvtxlow, zvtxup);
      }

      /* add the hstograms to the output list */
      fOutputList->Add(fhTrueCentMultB);
      fOutputList->Add(fhTrueCentMultA);
      fOutputList->Add(fhTrueVertexZB);
      fOutputList->Add(fhTrueVertexZA);
      if (doprocessOnTheFlyGeneratorLevel) {
        multiplicity.setClassEstimator(fCentMultEstimator);
        multiplicity.init(fOutputList, !isOtfConfigurationFromCCDB());
      } else {
        fOutputList->Add(fhTrueVertexZAA);
      }
    }
    /* initialize access to the CCDB */
    ccdb->setURL(cfginputfile.url);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
  }

  /// \brief Whether the OTF configuration, the generator level multiplicity percentiles, comes from the CCDB: second pass
  bool isOtfConfigurationFromCCDB() const
  {
    return (cfginputfile.dateOTF.value.length() > 0) && (cfginputfile.pathNameOTF.value.length() > 0);
  }

  void getCCDBInformation()
  {
    /* let's get a potential OTF configuration */
    if (isOtfConfigurationFromCCDB() && !storedCcdbInfo) {
      LOGF(info, "Getting information for OTF configuration from %s, at %s", cfginputfile.pathNameOTF.value.c_str(), cfginputfile.dateOTF.value.c_str());
      TList* otfinfo = getCCDBInput(ccdb, cfginputfile.pathNameOTF.value.c_str(), cfginputfile.dateOTF.value.c_str(), true, otfGenerator);
      if (otfinfo == nullptr) {
        /* the estimator distributions were not produced: without the percentiles the pass has no use */
        LOGF(fatal, "The OTF configuration could not be loaded from %s, at %s, for %s", cfginputfile.pathNameOTF.value.c_str(), cfginputfile.dateOTF.value.c_str(), otfGenerator.c_str());
      }
      multiplicity.setMultiplicityPercentiles(otfinfo);
      storedCcdbInfo = true;
    }
  }

  template <typename CollisionObject, typename TracksObject>
  void processReconstructed(CollisionObject const& collision, TracksObject const& ftracks, float centormult);

  void processWithCent(aod::CollisionEvSelCent const& collision, DptDptFullTracks const& ftracks, const aod::BCsWithTimestamps&);
  PROCESS_SWITCH(DptDptFilter, processWithCent, "Process reco with centrality", false);

  void processWithRun2Cent(aod::CollisionEvSelRun2Cent const& collision, DptDptFullTracks const& ftracks, const aod::BCsWithTimestamps&);
  PROCESS_SWITCH(DptDptFilter, processWithRun2Cent, "Process reco with Run !/2 centrality", false);

  void processWithoutCent(aod::CollisionEvSel const& collision, DptDptFullTracks const& ftracks, const aod::BCsWithTimestamps&);
  PROCESS_SWITCH(DptDptFilter, processWithoutCent, "Process reco without centrality", false);

  void processWithCentDetectorLevel(aod::CollisionEvSelCent const& collision, DptDptFullTracksDetLevel const& ftracks, aod::McParticles const&, const aod::BCsWithTimestamps&);
  PROCESS_SWITCH(DptDptFilter, processWithCentDetectorLevel, "Process MC detector level with centrality", false);

  void processWithRun2CentDetectorLevel(aod::CollisionEvSelRun2Cent const& collision, DptDptFullTracksDetLevel const& ftracks, aod::McParticles const&, const aod::BCsWithTimestamps&);
  PROCESS_SWITCH(DptDptFilter, processWithRun2CentDetectorLevel, "Process MC detector level with centrality", false);

  void processWithoutCentDetectorLevel(aod::CollisionEvSel const& collision, DptDptFullTracksDetLevel const& ftracks, aod::McParticles const&, const aod::BCsWithTimestamps&);
  PROCESS_SWITCH(DptDptFilter, processWithoutCentDetectorLevel, "Process MC detector level without centrality", false);

  void processWithoutCentWithoutEvSelDetectorLevel(soa::Join<aod::Collisions, aod::Mults>::iterator const& collision, DptDptFullTracksDetLevel const& ftracks, aod::McParticles const&, const aod::BCsWithTimestamps&);
  PROCESS_SWITCH(DptDptFilter, processWithoutCentWithoutEvSelDetectorLevel, "Process MC detector level without centrality nor event selections", false);

  template <typename CollisionObject, typename ParticlesList>
  bool processGenerated(CollisionObject const& mccollision, ParticlesList const& mcparticles, float centormult);

  template <typename CollisionsGroup, typename AllCollisions, typename AllTracks>
  void processGeneratorLevel(aod::McCollision const& mccollision,
                             CollisionsGroup const& collisions,
                             aod::McParticles const& mcparticles,
                             AllCollisions const& allcollisions,
                             AllTracks const& alltracks,
                             float defaultcent);

  void processWithCentGeneratorLevel(aod::McCollision const& mccollision,
                                     soa::SmallGroups<soa::Join<aod::CollisionsEvSelCent, aod::McCollisionLabels>> const& collisions,
                                     aod::McParticles const& mcparticles,
                                     aod::CollisionsEvSelCent const& allcollisions,
                                     DptDptFullTracksDetLevel const& alltracks);
  PROCESS_SWITCH(DptDptFilter, processWithCentGeneratorLevel, "Process generated with centrality", false);

  void processWithRun2CentGeneratorLevel(aod::McCollision const& mccollision,
                                         soa::SmallGroups<soa::Join<aod::CollisionsEvSelRun2Cent, aod::McCollisionLabels>> const& collisions,
                                         aod::McParticles const& mcparticles,
                                         aod::CollisionsEvSelRun2Cent const& allcollisions,
                                         DptDptFullTracksDetLevel const& alltracks);
  PROCESS_SWITCH(DptDptFilter, processWithRun2CentGeneratorLevel, "Process generated with centrality", false);

  void processWithoutCentGeneratorLevel(aod::McCollision const& mccollision,
                                        soa::SmallGroups<soa::Join<aod::CollisionsEvSel, aod::McCollisionLabels>> const& collisions,
                                        aod::McParticles const& mcparticles,
                                        aod::CollisionsEvSel const& allcollisions,
                                        DptDptFullTracksDetLevel const& alltracks);
  PROCESS_SWITCH(DptDptFilter, processWithoutCentGeneratorLevel, "Process generated without centrality", false);

  void processOnTheFlyGeneratorLevel(aod::McCollision const& mccollision,
                                     aod::McParticles const& mcparticles);
  PROCESS_SWITCH(DptDptFilter, processOnTheFlyGeneratorLevel, "Process on the fly generated events", false);

  void processVertexGenerated(aod::McCollisions const&);
  PROCESS_SWITCH(DptDptFilter, processVertexGenerated, "Process vertex generator level", false);
};

template <typename CollisionObject, typename TracksObject>
void DptDptFilter::processReconstructed(CollisionObject const& collision, TracksObject const& ftracks, float tentativecentmult)
{
  using namespace dptdptfilter;

  LOGF(DPTDPTFILTERLOGCOLLISIONS, "DptDptFilterTask::processReconstructed(). New collision with %d tracks", ftracks.size());

  float mult = extractMultiplicity(collision, fCentMultEstimator);
  static const int32_t nBCsPerOrbit = o2::constants::lhc::LHCMaxBunches;

  fhCentMultB->Fill(tentativecentmult);
  fhMultB->Fill(mult);
  fhVertexZB->Fill(collision.posZ());
  uint8_t acceptedevent = static_cast<uint8_t>(false);
  float centormult = tentativecentmult;
  int64_t orbit = collision.template bc_as<aod::BCsWithTimestamps>().globalBC() / nBCsPerOrbit;
  bool withinOrbitOfInterest = (cfgEventSelection.minOrbit <= orbit) && (orbit < cfgEventSelection.maxOrbit);
  storeMultiplicitiesAndCentralities(collision, ftracks);
  if (withinOrbitOfInterest && isEventSelected(collision, centormult)) {
    acceptedevent = true;
    fhCentMultA->Fill(centormult);
    fhMultA->Fill(mult);
    fhVertexZA->Fill(collision.posZ());
    if (fullDerivedData) {
      acceptedcollisions(collision.bcId(), collision.posZ(), acceptedevent, centormult);
    } else {
      collisionsinfo(acceptedevent, centormult);
    }
  } else {
    if (!fullDerivedData) {
      /* the tracks are done at a different level */
      collisionsinfo(static_cast<uint8_t>(false), 105.0);
    }
  }
  /* report the trigger and event selection */
  for (int iflag = 0; iflag < TriggSelNOOFTRIGGERS; ++iflag) {
    if (triggerFlags.test(iflag)) {
      fhTriggerSelection->Fill(iflag);
      for (int jflag = 0; jflag < TriggSelNOOFTRIGGERS; ++jflag) {
        if (triggerFlags.test(jflag)) {
          fhTriggerSelectionCorrelations->Fill(iflag, jflag);
        }
      }
    }
  }
  for (int iflag = 0; iflag < CollSelNOOFFLAGS; ++iflag) {
    if (collisionFlags.test(iflag)) {
      fhEventSelection->Fill(iflag);
    } else {
      if (iflag >= CollSelTRIGGSELBIT) {
        /* don't report not accepted events */
        break;
      }
    }
  }
  /* report QC information if required */
  if (cfgEventSelection.fillQc) {
    auto fillHistograms = [&](int step) {
      fhMultiplicityVsCentrality[step]->Fill(centormult, collisionMultiplicityCentralityObservables[CentMultCorrelationsMNGLTRK]);
      fhMultiplicityVsT0cMultiplicity[step]->Fill(collisionMultiplicityCentralityObservables[CentMultCorrelationsMT0C], collisionMultiplicityCentralityObservables[CentMultCorrelationsMNGLTRK]);
      fhMultiplicityVsT0aMultiplicity[step]->Fill(collisionMultiplicityCentralityObservables[CentMultCorrelationsMT0A], collisionMultiplicityCentralityObservables[CentMultCorrelationsMNGLTRK]);
      fhMultiplicityVsV0aMultiplicity[step]->Fill(collisionMultiplicityCentralityObservables[CentMultCorrelationsMV0A], collisionMultiplicityCentralityObservables[CentMultCorrelationsMNGLTRK]);
      fhMultiplicityVsPvMultiplicity[step]->Fill(collisionMultiplicityCentralityObservables[CentMultCorrelationsMNPVC], collisionMultiplicityCentralityObservables[CentMultCorrelationsMNGLTRK]);
      fhPvMultiplicityVsCentrality[step]->Fill(centormult, collisionMultiplicityCentralityObservables[CentMultCorrelationsMNPVC]);
      fhPvMultiplicityVsT0cMultiplicity[step]->Fill(collisionMultiplicityCentralityObservables[CentMultCorrelationsMT0C], collisionMultiplicityCentralityObservables[CentMultCorrelationsMNPVC]);
      fhPvMultiplicityVsT0aMultiplicity[step]->Fill(collisionMultiplicityCentralityObservables[CentMultCorrelationsMT0A], collisionMultiplicityCentralityObservables[CentMultCorrelationsMNPVC]);
      fhPvMultiplicityVsV0aMultiplicity[step]->Fill(collisionMultiplicityCentralityObservables[CentMultCorrelationsMV0A], collisionMultiplicityCentralityObservables[CentMultCorrelationsMNPVC]);
      fhV0aMultiplicityVsCentrality[step]->Fill(centormult, collisionMultiplicityCentralityObservables[CentMultCorrelationsMV0A]);
      fhV0aMultiplicityVsT0cMultiplicity[step]->Fill(collisionMultiplicityCentralityObservables[CentMultCorrelationsMT0C], collisionMultiplicityCentralityObservables[CentMultCorrelationsMV0A]);
      fhV0aMultiplicityVsT0aMultiplicity[step]->Fill(collisionMultiplicityCentralityObservables[CentMultCorrelationsMT0A], collisionMultiplicityCentralityObservables[CentMultCorrelationsMV0A]);
      fhT0cMultiplicityVsCentrality[step]->Fill(centormult, collisionMultiplicityCentralityObservables[CentMultCorrelationsMT0C]);
      fhT0cMultiplicityVsT0aMultiplicity[step]->Fill(collisionMultiplicityCentralityObservables[CentMultCorrelationsMT0A], collisionMultiplicityCentralityObservables[CentMultCorrelationsMT0C]);
      if constexpr (framework::has_type_v<aod::cent::CentFV0A, typename CollisionObject::all_columns>) {
        fhT0CentralityVsCentrality[step]->Fill(centormult, collisionMultiplicityCentralityObservables[CentMultCorrelationsCT0M]);
        fhV0aCentralityVsCentrality[step]->Fill(centormult, collisionMultiplicityCentralityObservables[CentMultCorrelationsCV0A]);
        fhNtpvCentralityVsCentrality[step]->Fill(centormult, collisionMultiplicityCentralityObservables[CentMultCorrelationsCNTPV]);
      }
    };
    for (int i = 0; i < BeforeAfterNOOFTIMES; ++i) {
      switch (static_cast<BeforeAfter>(i)) {
        case BeforeAfterBEFORE:
          fillHistograms(i);
          break;
        case BeforeAfterBEFOREMULTCORR:
          if ((collisionFlags & CollSelPREMULTACCEPTEDRUN3) == CollSelPREMULTACCEPTEDRUN3) {
            fillHistograms(i);
          }
          break;
        case BeforeAfterAFTER:
          if (acceptedevent) {
            fillHistograms(i);
          }
          break;
        default:
          break;
      }
    }
  }
}

void DptDptFilter::processWithCent(aod::CollisionEvSelCent const& collision, DptDptFullTracks const& ftracks, aod::BCsWithTimestamps const&)
{
  processReconstructed(collision, ftracks, getCentMultPercentile(collision));
}

void DptDptFilter::processWithRun2Cent(aod::CollisionEvSelRun2Cent const& collision, DptDptFullTracks const& ftracks, aod::BCsWithTimestamps const&)
{
  processReconstructed(collision, ftracks, getCentMultPercentile(collision));
}

void DptDptFilter::processWithoutCent(aod::CollisionEvSel const& collision, DptDptFullTracks const& ftracks, aod::BCsWithTimestamps const&)
{
  processReconstructed(collision, ftracks, 50.0);
}

void DptDptFilter::processWithCentDetectorLevel(aod::CollisionEvSelCent const& collision, DptDptFullTracksDetLevel const& ftracks, aod::McParticles const&, aod::BCsWithTimestamps const&)
{
  processReconstructed(collision, ftracks, getCentMultPercentile(collision));
}

void DptDptFilter::processWithRun2CentDetectorLevel(aod::CollisionEvSelRun2Cent const& collision, DptDptFullTracksDetLevel const& ftracks, aod::McParticles const&, aod::BCsWithTimestamps const&)
{
  processReconstructed(collision, ftracks, getCentMultPercentile(collision));
}

void DptDptFilter::processWithoutCentDetectorLevel(aod::CollisionEvSel const& collision, DptDptFullTracksDetLevel const& ftracks, aod::McParticles const&, aod::BCsWithTimestamps const&)
{
  processReconstructed(collision, ftracks, 50.0);
}

void DptDptFilter::processWithoutCentWithoutEvSelDetectorLevel(soa::Join<aod::Collisions, aod::Mults>::iterator const& collision, DptDptFullTracksDetLevel const& ftracks, aod::McParticles const&, aod::BCsWithTimestamps const&)
{
  processReconstructed(collision, ftracks, 50.0);
}

template <typename CollisionObject, typename ParticlesList>
bool DptDptFilter::processGenerated(CollisionObject const& mccollision, ParticlesList const&, float centormult)
{
  using namespace dptdptfilter;

  uint8_t acceptedevent = static_cast<uint8_t>(false);
  if (isEventSelected(mccollision, centormult)) {
    acceptedevent = static_cast<uint8_t>(true);
  }
  if (fullDerivedData) {
    acceptedtrueevents(mccollision.bcId(), mccollision.posZ(), acceptedevent, centormult);
  } else {
    gencollisionsinfo(acceptedevent, centormult);
  }
  return static_cast<bool>(acceptedevent);
}

template <typename CollisionsGroup, typename AllCollisions, typename AllTracks>
void DptDptFilter::processGeneratorLevel(aod::McCollision const& mccollision,
                                         CollisionsGroup const& collisions,
                                         aod::McParticles const& mcparticles,
                                         AllCollisions const& allcollisions,
                                         AllTracks const& alltracks,
                                         float defaultcent)
{
  using namespace dptdptfilter;

  LOGF(DPTDPTFILTERLOGCOLLISIONS, "DptDptFilterTask::processGeneratorLevel(). New generated collision with %d reconstructed collisions and %d particles", collisions.size(), mcparticles.size());

  if (collisions.size() > 1) {
    LOGF(DPTDPTFILTERLOGCOLLISIONS, "DptDptFilterTask::processGeneratorLevel(). Generated collision with more than one reconstructed collisions. Processing only the first accepted for centrality/multiplicity classes extraction");
  }

  bool processed = false;
  for (auto const& tmpcollision : collisions) {
    if (tmpcollision.has_mcCollision()) {
      if (tmpcollision.mcCollisionId() == mccollision.globalIndex()) {
        typename AllCollisions::iterator const& collision = allcollisions.iteratorAt(tmpcollision.globalIndex());
        auto collisionTracks = alltracks.sliceBy(perCollision, collision.globalIndex());
        storeMultiplicitiesAndCentralities(collision, collisionTracks);
        if (isEventSelected(collision, defaultcent)) {
          if (processGenerated(mccollision, mcparticles, defaultcent)) {
            fhTrueVertexZAA->Fill((mccollision.posZ()));
          }
          processed = true;
          break; /* TODO: only processing the first reconstructed accepted collision */
        }
      }
    }
  }
  if (!processed && !fullDerivedData) {
    gencollisionsinfo(static_cast<uint8_t>(false), 105.0);
  }
}

void DptDptFilter::processWithCentGeneratorLevel(aod::McCollision const& mccollision,
                                                 soa::SmallGroups<soa::Join<aod::CollisionsEvSelCent, aod::McCollisionLabels>> const& collisions,
                                                 aod::McParticles const& mcparticles,
                                                 aod::CollisionsEvSelCent const& allcollisions,
                                                 DptDptFullTracksDetLevel const& alltracks)
{
  processGeneratorLevel(mccollision, collisions, mcparticles, allcollisions, alltracks, 50.0);
}

void DptDptFilter::processWithRun2CentGeneratorLevel(aod::McCollision const& mccollision,
                                                     soa::SmallGroups<soa::Join<aod::CollisionsEvSelRun2Cent, aod::McCollisionLabels>> const& collisions,
                                                     aod::McParticles const& mcparticles,
                                                     aod::CollisionsEvSelRun2Cent const& allcollisions,
                                                     DptDptFullTracksDetLevel const& alltracks)
{
  processGeneratorLevel(mccollision, collisions, mcparticles, allcollisions, alltracks, 50.0);
}

void DptDptFilter::processWithoutCentGeneratorLevel(aod::McCollision const& mccollision,
                                                    soa::SmallGroups<soa::Join<aod::CollisionsEvSel, aod::McCollisionLabels>> const& collisions,
                                                    aod::McParticles const& mcparticles,
                                                    aod::CollisionsEvSel const& allcollisions,
                                                    DptDptFullTracksDetLevel const& alltracks)
{
  processGeneratorLevel(mccollision, collisions, mcparticles, allcollisions, alltracks, 50.0);
}

void DptDptFilter::processOnTheFlyGeneratorLevel(aod::McCollision const& mccollision,
                                                 aod::McParticles const& mcparticles)
{
  uint8_t acceptedEvent = static_cast<uint8_t>(false);
  fhTrueVertexZB->Fill(mccollision.posZ());
  /* we assign a default value for the time being */
  float centormult = 50.0f;
  /* ask for configuration */
  getCCDBInformation();
  if (isEventSelected(mccollision, centormult)) {
    acceptedEvent = true;
    multiplicity.extractMultiplicity(mcparticles);
    fhTrueVertexZA->Fill((mccollision.posZ()));
    centormult = multiplicity.getMultiplicityClass();
  }
  if (fullDerivedData) {
    acceptedtrueevents(mccollision.bcId(), mccollision.posZ(), acceptedEvent, centormult);
  } else {
    gencollisionsinfo(acceptedEvent, centormult);
  }
}

void DptDptFilter::processVertexGenerated(aod::McCollisions const& mccollisions)
{
  for (aod::McCollision const& mccollision : mccollisions) {
    fhTrueVertexZB->Fill(mccollision.posZ());
    /* we assign a default value */
    float centmult = 50.0f;
    if (isEventSelected(mccollision, centmult)) {
      fhTrueVertexZA->Fill((mccollision.posZ()));
    }
  }
}

/// RMS calculation. Taken from PWGHF/Tasks/taskMcValidation.cxx
/// \param vec  vector of values to compute RMS
template <typename T>
T computeRMS(std::vector<T>& vec)
{
  T sum = std::accumulate(vec.begin(), vec.end(), 0.0);
  T mean = sum / vec.size();

  std::vector<T> diff(vec.size());
  std::transform(vec.begin(), vec.end(), diff.begin(), [mean](T x) { return x - mean; });
  T sqSum = std::inner_product(diff.begin(), diff.end(), diff.begin(), 0.0);
  T stdDev = std::sqrt(sqSum / vec.size());

  return stdDev;
}

struct DptDptFilterTracks {
  Produces<aod::ScannedTracks> scannedtracks;
  Produces<aod::DptDptCFTracksInfo> tracksinfo;
  Produces<aod::ScannedTrueTracks> scannedgentracks;
  Produces<aod::DptDptCFGenTracksInfo> gentracksinfo;

  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  bool storedccdbinfo = false;

  std::string cfgCCDBUrl{"http://ccdb-test.cern.ch:8080"};
  std::string cfgCCDBPathNamePID;
  std::string cfgCCDBDatePID{"20220307"};

  Configurable<bool> cfgOutDebugInfo{"cfgOutDebugInfo", false, "Out detailed debug information per track into a text file. Default false"};
  Configurable<bool> cfgFullDerivedData{"cfgFullDerivedData", false, "Produce the full derived data for external storage. Default false"};
  Configurable<int> cfgTrackType{"cfgTrackType", 4, "Type of selected tracks: 0 = no selection;1 = Run2 global tracks FB96;3 = Run3 tracks;4 = Run3 tracks MM sel;5 = Run2 TPC only tracks;7 = Run 3 TPC only tracks;30-33 = any/two on 3 ITS,any/all in 7 ITS;40-43 same as 30-33 w tighter DCAxy;50-53 w tighter pT DCAz. Default 4"};
  Configurable<bool> cfgOnlyInOneSide{"cfgOnlyInOneSide", false, "select tracks that don't cross the TPC central membrane. Default false"};
  Configurable<o2::analysis::CheckRangeCfg> cfgTraceDCAOutliers{"cfgTraceDCAOutliers", {.mDoIt = false, .mLowValue = 0.0, .mUpValue = 0.0}, "Track the generator level DCAxy outliers: false/true, low dcaxy, up dcaxy. Default {false,0.0,0.0}"};
  Configurable<bool> cfgTraceOutOfSpeciesParticles{"cfgTraceOutOfSpeciesParticles", false, "Track the particles which are not e,mu,pi,K,p,d: false/true. Default false"};
  Configurable<int> cfgRecoIdMethod{"cfgRecoIdMethod", 0, "Method for identifying reconstructed tracks: 0 No PID, 1 PID, 2 mcparticle, 3 mcparticle only primaries, 4 mcparticle only sec, 5 mcparicle only sec from decays, 6 mcparticle only sec from material. Default 0"};
  Configurable<o2::analysis::TrackSelectionTuneCfg> cfgTuneTrackSelection{"cfgTuneTrackSelection", {}, "Track selection: {useit: true/false, tpccls-useit, tpcxrws-useit, tpcxrfc-useit, tpcshcls-useit, dcaxy-useit, dcaz-useit}. Default {false,0.70,false,0.8,false,0.4,false,2.4,false,3.2,false}"};
  Configurable<o2::analysis::TrackSelectionPIDCfg> cfgPionPIDSelection{"cfgPionPIDSelection",
                                                                       {},
                                                                       "PID criteria for pions"};
  Configurable<o2::analysis::TrackSelectionPIDCfg> cfgKaonPIDSelection{"cfgKaonPIDSelection",
                                                                       {},
                                                                       "PID criteria for kaons"};
  Configurable<o2::analysis::TrackSelectionPIDCfg> cfgProtonPIDSelection{"cfgProtonPIDSelection",
                                                                         {},
                                                                         "PID criteria for protons"};
  Configurable<o2::analysis::TrackSelectionPIDCfg> cfgElectronPIDSelection{"cfgElectronPIDSelection",
                                                                           {},
                                                                           "PID criteria for electrons"};
  Configurable<o2::analysis::TrackSelectionPIDCfg> cfgMuonPIDSelection{"cfgMuonPIDSelection",
                                                                       {},
                                                                       "PID criteria for muons"};
  Configurable<o2::analysis::TrackSelectionPIDCfg> cfgDeuteronPIDSelection{"cfgDeuteronPIDSelection",
                                                                           {},
                                                                           "PID criteria for deuterons"};

  OutputObj<TList> fOutput{"DptDptFilterTracksInfo", OutputObjHandlingPolicy::AnalysisObject};
  Service<o2::framework::O2DatabasePDG> fPDG{};
  PIDSpeciesSelection pidselector;
  bool checkAmbiguousTracks = false;

  std::vector<bool> particleReconstructed;

  void init(InitContext& initContext)
  {
    LOGF(info, "DptDptFilterTracks::init()");

    fullDerivedData = cfgFullDerivedData;

    /* update with the configurable values */
    /* self configure the binning */
    getTaskOptionValue(initContext, "dpt-dpt-filter", "cfgOverallMinP", overallminp, false);
    getTaskOptionValue(initContext, "dpt-dpt-filter", "cfgBinning.mZVtxbins", zvtxbins, false);
    getTaskOptionValue(initContext, "dpt-dpt-filter", "cfgBinning.mZVtxmin", zvtxlow, false);
    getTaskOptionValue(initContext, "dpt-dpt-filter", "cfgBinning.mZVtxmax", zvtxup, false);
    getTaskOptionValue(initContext, "dpt-dpt-filter", "cfgBinning.mPTbins", ptbins, false);
    getTaskOptionValue(initContext, "dpt-dpt-filter", "cfgBinning.mPTmin", ptlow, false);
    getTaskOptionValue(initContext, "dpt-dpt-filter", "cfgBinning.mPTmax", ptup, false);
    getTaskOptionValue(initContext, "dpt-dpt-filter", "cfgBinning.mEtabins", etabins, false);
    getTaskOptionValue(initContext, "dpt-dpt-filter", "cfgBinning.mEtamin", etalow, false);
    getTaskOptionValue(initContext, "dpt-dpt-filter", "cfgBinning.mEtamax", etaup, false);
    getTaskOptionValue(initContext, "dpt-dpt-filter", "cfgBinning.mPhibins", phibins, false);
    getTaskOptionValue(initContext, "dpt-dpt-filter", "cfgBinning.mPhibinshift", phibinshift, false);

    TpcExclusionMethod tpcExclude = kNOEXCLUSION; ///< exclude tracks within the TPC according to this method
    std::string pLowCut;
    std::string pUpCut;
    std::string nLowCut;
    std::string nUpCut;
    {
      int tmpTpcExclude = 0;
      getTaskOptionValue(initContext, "dpt-dpt-filter", "cfgTpcExclusion.method", tmpTpcExclude, false);
      getTaskOptionValue(initContext, "dpt-dpt-filter", "cfgTpcExclusion.positiveLowCut", pLowCut, false);
      getTaskOptionValue(initContext, "dpt-dpt-filter", "cfgTpcExclusion.positiveUpCut", pUpCut, false);
      getTaskOptionValue(initContext, "dpt-dpt-filter", "cfgTpcExclusion.negativeLowCut", nLowCut, false);
      getTaskOptionValue(initContext, "dpt-dpt-filter", "cfgTpcExclusion.negativeUpCut", nUpCut, false);
      tpcExclude = static_cast<TpcExclusionMethod>(tmpTpcExclude);
    }
    /* self configure the CCDB access to the input file */
    getTaskOptionValue(initContext, "dpt-dpt-filter", "cfgCCDB.url", cfgCCDBUrl, false);
    getTaskOptionValue(initContext, "dpt-dpt-filter", "cfgCCDB.pathNamePID", cfgCCDBPathNamePID, false);
    getTaskOptionValue(initContext, "dpt-dpt-filter", "cfgCCDB.datePID", cfgCCDBDatePID, false);

    /* create the output list which will own the task histograms */
    TList* fOutputList = new TList();
    fOutputList->SetOwner(true);
    fOutput.setObject(fOutputList);

    /* the track types and combinations */
    tracktype = cfgTrackType.value;

    /* incorporate configuration parameters to the output */
    fOutputList->Add(new TParameter<int>("TrackType", cfgTrackType, 'f'));
    fOutputList->Add(new TParameter<int>("TrackOneCharge", 1, 'f'));
    fOutputList->Add(new TParameter<int>("TrackTwoCharge", -1, 'f'));

    DptDptTrackSelection::initializeTrackSelection(cfgTuneTrackSelection.value, fOutputList);
    traceDCAOutliers = cfgTraceDCAOutliers;
    traceOutOfSpeciesParticles = cfgTraceOutOfSpeciesParticles;
    recoIdMethod = cfgRecoIdMethod;
    onlyInOneSide = cfgOnlyInOneSide.value;

    /* the TPC excluder object instance */
    tpcExcluder = TpcExcludeTrack(tpcExclude);
    tpcExcluder.setCuts(pLowCut, pUpCut, nLowCut, nUpCut);

    /* self configure data type and system */
    std::string tmpstr;
    getTaskOptionValue(initContext, "dpt-dpt-filter", "cfgDataType", tmpstr, false);
    fDataType = getDataType(tmpstr);
    o2::framework::LabeledArray<std::string> tmpLabeledArray = {};
    getTaskOptionValue(initContext, "dpt-dpt-filter", "cfgSystemForPeriod", tmpLabeledArray, false);
    fSystem = getSystemType(tmpLabeledArray);

    /* required ambiguous tracks checks? */
    if (dofilterDetectorLevelWithoutPIDAmbiguous || dofilterDetectorLevelWithPIDAmbiguous || dofilterDetectorLevelWithFullPIDAmbiguous ||
        dofilterRecoWithoutPIDAmbiguous || dofilterRecoWithPIDAmbiguous || dofilterRecoWithFullPIDAmbiguous) {
      checkAmbiguousTracks = true;
    }

    /* configure the PID selection */
    auto insertInPIDselector = [&](auto cfg, uint sp) {
      if (cfg.value.mUseIt) {
        if (cfg.value.mExclude) {
          pidselector.addExcludedSpecies(sp, &(cfg.value));
          LOGF(info, "Incorporated species: %s to PID selection for exclusion", pidselector.spnames[sp].data());
        } else {
          pidselector.addSpecies(sp, &(cfg.value));
          LOGF(info, "Incorporated species: %s to PID selection", pidselector.spnames[sp].data());
        }
      }
    };
    insertInPIDselector(cfgElectronPIDSelection, 0);
    insertInPIDselector(cfgMuonPIDSelection, 1);
    insertInPIDselector(cfgPionPIDSelection, 2);
    insertInPIDselector(cfgKaonPIDSelection, 3);
    insertInPIDselector(cfgProtonPIDSelection, 4);
    insertInPIDselector(cfgDeuteronPIDSelection, 5);

    if ((fDataType == kData) || (fDataType == kDataNoEvtSel) || (fDataType == kMC)) {
      /* create the reconstructed data histograms */
      fhPB = new TH1F("fHistPB", "p distribution for reconstructed before;p (GeV/c);dN/dp (c/GeV)", 100, 0.0, 15.0);
      fhPtB = new TH1F("fHistPtB", "p_{T} distribution for reconstructed before;p_{T} (GeV/c);dN/dP_{T} (c/GeV)", 100, 0.0, 15.0);
      fhPtPosB = new TH1F("fHistPtPosB", "P_{T} distribution for reconstructed (#plus) before;P_{T} (GeV/c);dN/dP_{T} (c/GeV)", 100, 0.0, 15.0);
      fhPtNegB = new TH1F("fHistPtNegB", "P_{T} distribution for reconstructed (#minus) before;P_{T} (GeV/c);dN/dP_{T} (c/GeV)", 100, 0.0, 15.0);
      fhEtaB = new TH1F("fHistEtaB", "#eta distribution for reconstructed before;#eta;counts", 40, -2.0, 2.0);
      fhEtaA = new TH1F("fHistEtaA", "#eta distribution for reconstructed;#eta;counts", etabins, etalow, etaup);
      fhPhiB = new TH1F("fHistPhiB", "#phi distribution for reconstructed before;#phi;counts", 360, 0.0, constants::math::TwoPI);
      fhPhiA = new TH1F("fHistPhiA", "#phi distribution for reconstructed;#phi;counts", 360, 0.0, constants::math::TwoPI);
      fhDCAxyB = new TH1F("DCAxyB", "DCA_{xy} distribution for reconstructed before;DCA_{xy} (cm);counts", 1000, -4.0, 4.0);
      fhDCAxyA = new TH1F("DCAxyA", "DCA_{xy} distribution for reconstructed;DCA_{xy} (cm);counts", 1000, -4., 4.0);
      fhFineDCAxyA = new TH1F("FineDCAxyA", "DCA_{xy} distribution for reconstructed;DCA_{xy} (cm);counts", 4000, -1.0, 1.0);
      fhDCAzB = new TH1F("DCAzB", "DCA_{z} distribution for reconstructed before;DCA_{z} (cm);counts", 1000, -4.0, 4.0);
      fhDCAzA = new TH1F("DCAzA", "DCA_{z} distribution for reconstructed;DCA_{z} (cm);counts", 1000, -4.0, 4.0);
      fhFineDCAzA = new TH1F("FineDCAzA", "DCA_{z} distribution for reconstructed;DCA_{z} (cm);counts", 4000, -1.0, 1.0);

      if (checkAmbiguousTracks) {
        /* let's allocate the ambigous tracks tracking histograms*/
        fhAmbiguousTrackType = new TH2D("fHistAmbiguousTracksType", "Ambiguous tracks type vs. multiplicity class;Ambiguous track type;Multiplicity (%);counts", 4, -0.5, 3.5, 101, -0.5, 100.5);
        fhAmbiguousTrackPt = new TH2F("fHistAmbiguousTracksPt", "Ambiguous tracks #it{p}_{T} vs. multiplicity class;#it{p}_{T} (GeV/#it{c});Multiplicity (%);counts", 100, 0.0, 15.0, 101, -0.5, 100.5);
        fhAmbiguityDegree = new TH2F("fHistAmbiguityDegree", "Ambiguity degree vs. multiplicity class;Ambiguity degree;Multiplicity (%);counts", 31, -0.5, 30.5, 101, -0.5, 100.5);
        fhCompatibleCollisionsZVtxRms = new TH2F("fHistCompatibleCollisionsZVtxRms", "Compatible collisions #it{z}_{vtx} RMS;#sigma_{#it{z}_{vtx}};Multiplicity (%);counts", 100, -10.0, 10.0, 101, -0.5, 100.5);
      }

      uint nspecies = pidselector.getNSpecies();
      auto reserveHistos = [&](uint n) {
        fhPA.reserve(n);
        fhPtA.reserve(n);
        fhPtPosA.reserve(n);
        fhPtNegA.reserve(n);
        fhNPosNegA.reserve(n);
        fhDeltaNA.reserve(n);
        trkMultPos.reserve(n);
        trkMultNeg.reserve(n);
      };
      auto createHistos = [&](uint ix, auto name, auto title) {
        fhPA[ix] = new TH1F(TString::Format("fHistPA_%s", name).Data(),
                            TString::Format("#it{p} distribution for reconstructed %s;#it{p} (GeV/#it{c});d#it{N}/d#it{p} (#it{c}/GeV)", title).Data(),
                            ptbins, ptlow, ptup);
        fhPtA[ix] = new TH1F(TString::Format("fHistPtA_%s", name).Data(),
                             TString::Format("#it{p}_{T} distribution for reconstructed %s;#it{p}_{T} (GeV/#it{c});d#it{N}/d#it{P}_{T} (#it{c}/GeV)", title).Data(),
                             ptbins, ptlow, ptup);
        fhPtPosA[ix] = new TH1F(TString::Format("fHistPtPosA_%s", name).Data(),
                                TString::Format("#it{p}_{T} distribution for reconstructed  %s^{#plus};#it{p}_{T} (GeV/#it{c});d#it{N}/d#it{p}_{T} (#it{c}/GeV)", title).Data(),
                                ptbins, ptlow, ptup);
        fhPtNegA[ix] = new TH1F(TString::Format("fHistPtNegA_%s", name).Data(),
                                TString::Format("#it{p}_{T} distribution for reconstructed  %s^{#minus};#it{p}_{T} (GeV/#it{c});d#it{N}/d#it{p}_{T} (#it{c}/GeV)", title).Data(),
                                ptbins, ptlow, ptup);
        fhNPosNegA[ix] = new TH2F(TString::Format("fhNPosNegA_%s", name).Data(),
                                  TString::Format("#it{N}(%s^{#plus}) #it{N}(%s^{#minus}) distribution for reconstructed;#it{N}(%s^{#plus});#it{N}(%s^{#minus})", title, title, title, title).Data(),
                                  40, -0.5, 39.5, 40, -0.5, 39.5);
        fhDeltaNA[ix] = new TH1F(TString::Format("fhDeltaNA_%s", name).Data(),
                                 TString::Format("#it{N}(%s^{#plus}) #minus #it{N}(%s^{#minus}) distribution for reconstructed;#it{N}(%s^{#plus}) #minus #it{N}(%s^{#minus})", title, title, title, title).Data(),
                                 79, -39.5, 39.5);
        trkMultPos[ix] = 0;
        trkMultNeg[ix] = 0;
      };
      if (nspecies == 0) {
        /* no species so charged tracks analysis*/
        LOGF(info, "Unidentified analysis");
        reserveHistos(1);
        createHistos(0, pidselector.getHadFName(), pidselector.getHadTitle());
      } else {
        reserveHistos(nspecies);
        LOGF(info, "Identified analysis with %d species", nspecies);
        for (uint sp = 0; sp < nspecies; ++sp) {
          LOGF(info, "Adding species %s", pidselector.getSpeciesFName(sp));
          createHistos(sp, pidselector.getSpeciesFName(sp), pidselector.getSpeciesTitle(sp));
        }
      }

      /* add the hstograms to the output list */
      fOutputList->Add(fhPB);
      fOutputList->Add(fhPtB);
      fOutputList->Add(fhPtPosB);
      fOutputList->Add(fhPtNegB);
      fOutputList->Add(fhEtaB);
      fOutputList->Add(fhEtaA);
      fOutputList->Add(fhPhiB);
      fOutputList->Add(fhPhiA);
      fOutputList->Add(fhDCAxyB);
      fOutputList->Add(fhDCAxyA);
      fOutputList->Add(fhFineDCAxyA);
      fOutputList->Add(fhDCAzB);
      fOutputList->Add(fhDCAzA);
      fOutputList->Add(fhFineDCAzA);
      if (checkAmbiguousTracks) {
        fOutputList->Add(fhAmbiguousTrackType);
        fOutputList->Add(fhAmbiguousTrackPt);
        fOutputList->Add(fhAmbiguityDegree);
        fOutputList->Add(fhCompatibleCollisionsZVtxRms);
      }
      uint nhsets = (nspecies > 0) ? nspecies : 1;
      for (uint sp = 0; sp < nhsets; ++sp) {
        fOutputList->Add(fhPA[sp]);
        fOutputList->Add(fhPtA[sp]);
        fOutputList->Add(fhPtPosA[sp]);
        fOutputList->Add(fhPtNegA[sp]);
        fOutputList->Add(fhNPosNegA[sp]);
        fOutputList->Add(fhDeltaNA[sp]);
      }
    }

    if ((fDataType != kData) && (fDataType != kDataNoEvtSel)) {
      /* create the true data histograms */
      fhTruePB = new TH1F("fTrueHistPB", "#it{p} distribution before (truth);#it{p} (GeV/#it{c});d#it{N}/d#it{p} (#it{c}/GeV)", 100, 0.0, 15.0);
      fhTruePtB = new TH1F("fTrueHistPtB", "#it{p}_{T} distribution before (truth);#it{p}_{T} (GeV/#it{c});d#it{N}/d#it{p}_{T} (#it{c}/GeV)", 100, 0.0, 15.0);
      fhTruePtPosB = new TH1F("fTrueHistPtPosB", "#it{p}_{T} distribution (#plus) before (truth);#it{p}_{T} (GeV/#it{c});d#it{N}/d#it{p}_{T} (#it{c}/GeV)", 100, 0.0, 15.0);
      fhTruePtNegB = new TH1F("fTrueHistPtNegB", "#it{p}_{T} distribution (#minus) before (truth);#it{p}_{T} (GeV/#it{c});d#it{N}/d#it{p}_{T} (#it{c}/GeV)", 100, 0.0, 15.0);
      fhTrueEtaB = new TH1F("fTrueHistEtaB", "#eta distribution before (truth);#eta;counts", 40, -2.0, 2.0);
      fhTrueEtaA = new TH1F("fTrueHistEtaA", "#eta distribution (truth);#eta;counts", etabins, etalow, etaup);
      fhTruePhiB = new TH1F("fTrueHistPhiB", "#phi distribution before (truth);#phi;counts", 360, 0.0, constants::math::TwoPI);
      fhTruePhiA = new TH1F("fTrueHistPhiA", "#phi distribution (truth);#phi;counts", 360, 0.0, constants::math::TwoPI);
      fhTrueDCAxyB = new TH1F("TrueDCAxyB", "DCA_{#it{xy}} distribution for generated before;DCA_{#it{xy}} (cm);counts", 1000, -4.0, 4.0);
      if (traceDCAOutliers.mDoIt) {
        fhTrueDCAxyBid = new TH1F("PDGCodeDCAxyB",
                                  TString::Format("PDG code within %.2f<|DCA_{#it{xy}}|<%.2f; PDG code", traceDCAOutliers.mLowValue, traceDCAOutliers.mUpValue).Data(),
                                  100, 0.5, 100.5);
      }
      fhTrueDCAxyA = new TH1F("TrueDCAxyA", "DCA_{#it{xy}} distribution for generated;DCA_{#it{xy}};counts (cm)", 1000, -4., 4.0);
      fhTrueDCAzB = new TH1F("TrueDCAzB", "DCA_{#it{z}} distribution for generated before;DCA_{#it{z}} (cm);counts", 1000, -4.0, 4.0);
      fhTrueDCAzA = new TH1F("TrueDCAzA", "DCA_{#it{z}} distribution for generated;DCA_{#it{z}} (cm);counts", 1000, -4.0, 4.0);

      auto reserveTruthHistos = [&](uint n) {
        fhTruePA.reserve(n);
        fhTruePtA.reserve(n);
        fhTruePtPosA.reserve(n);
        fhTruePtNegA.reserve(n);
        fhTrueNPosNegA.reserve(n);
        fhTrueDeltaNA.reserve(n);
        partMultPos.reserve(n);
        partMultNeg.reserve(n);
      };
      auto createTruthHistos = [&](uint ix, auto name, auto title) {
        fhTruePA[ix] = new TH1F(TString::Format("fTrueHistPA_%s", name).Data(),
                                TString::Format("#it{p} distribution %s (truth);#it{p} (GeV/#it{c});d#it{N}/d#it{p} (#it{c}/GeV)", title).Data(),
                                ptbins, ptlow, ptup);
        fhTruePtA[ix] = new TH1F(TString::Format("fTrueHistPtA_%s", name).Data(),
                                 TString::Format("#it{p}_{T} distribution %s (truth);#it{p}_{T} (GeV/#it{c});d#it{N}/d#it{p}_{T} (#it{c}/GeV)", title).Data(),
                                 ptbins, ptlow, ptup);
        fhTruePtPosA[ix] = new TH1F(TString::Format("fTrueHistPtPosA_%s", name).Data(),
                                    TString::Format("#it{p}_{T} distribution %s^{#plus} (truth);#it{p}_{T} (GeV/#it{c});d#it{N}/d#it{p}_{T} (#it{c}/GeV)", title).Data(),
                                    ptbins, ptlow, ptup);
        fhTruePtNegA[ix] = new TH1F(TString::Format("fTrueHistPtNegA_%s", name).Data(),
                                    TString::Format("#it{p}_{T} distribution %s^{#minus} (truth);#it{p}_{T} (GeV/#it{c});d#it{N}/d#it{p}_{T} (#it{c}/GeV)", title).Data(),
                                    ptbins, ptlow, ptup);
        fhTrueNPosNegA[ix] = new TH2F(TString::Format("fhTrueNPosNegA_%s", name).Data(),
                                      TString::Format("#it{N}(%s^{#plus}) #it{N}(%s^{#minus}) distribution (truth);#it{N}(%s^{#plus});#it{N}(%s^{#minus})", title, title, title, title).Data(),
                                      40, -0.5, 39.5, 40, -0.5, 39.5);
        fhTrueDeltaNA[ix] = new TH1F(TString::Format("fhTrueDeltaNA_%s", name).Data(),
                                     TString::Format("#it{N}(%s^{#plus}) #minus #it{N}(%s^{#minus}) distribution (truth);#it{N}(%s^{#plus}) #minus #it{N}(%s^{#minus})", title, title, title, title).Data(),
                                     79, -39.5, 39.5);
        partMultPos[ix] = 0;
        partMultNeg[ix] = 0;
      };
      uint nspecies = pidselector.getNSpecies();
      if (nspecies == 0) {
        reserveTruthHistos(1);
        createTruthHistos(0, pidselector.getHadFName(), pidselector.getHadTitle());
      } else {
        reserveTruthHistos(nspecies);
        for (uint sp = 0; sp < nspecies; ++sp) {
          createTruthHistos(sp, pidselector.getSpeciesFName(sp), pidselector.getSpeciesTitle(sp));
        }
      }

      /* add the hstograms to the output list */
      fOutputList->Add(fhTruePB);
      fOutputList->Add(fhTruePtB);
      fOutputList->Add(fhTruePtPosB);
      fOutputList->Add(fhTruePtNegB);
      fOutputList->Add(fhTrueEtaB);
      fOutputList->Add(fhTrueEtaA);
      fOutputList->Add(fhTruePhiB);
      fOutputList->Add(fhTruePhiA);
      fOutputList->Add(fhTrueDCAxyB);
      if (traceDCAOutliers.mDoIt) {
        fOutputList->Add(fhTrueDCAxyBid);
      }
      fOutputList->Add(fhTrueDCAxyA);
      fOutputList->Add(fhTrueDCAzB);
      fOutputList->Add(fhTrueDCAzA);
      uint nhsets = (nspecies > 0) ? nspecies : 1;
      for (uint sp = 0; sp < nhsets; ++sp) {
        fOutputList->Add(fhTruePA[sp]);
        fOutputList->Add(fhTruePtA[sp]);
        fOutputList->Add(fhTruePtPosA[sp]);
        fOutputList->Add(fhTruePtNegA[sp]);
        fOutputList->Add(fhTrueNPosNegA[sp]);
        fOutputList->Add(fhTrueDeltaNA[sp]);
      }
    }
    /* initialize access to the CCDB */
    ccdb->setURL(cfgCCDBUrl);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    /* the debug info output file if required */
    if (cfgOutDebugInfo) {
      debugstream.open("tracings.csv");
      debugstream << "p,piw,pt,hastof,dEdx,beta,tpcnEl,tpcnMu,tpcnPi,tpcnKa,tpcnPr,tpcnDe,tofnEl,tofnMu,tofnPi,tofnKa,tofnPr,tofnDe,tpcnElSft,tpcnMuSft,tpcnPiSft,tpcnKaSft,tpcnPrSft,tpcnDeSft,tofnElSft,tofnMuSft,tofnPiSft,tofnKaSft,tofnPrSft,tofnDeSft,idcode,pid,pid2,truepid,phprim,process\n";
      debugstream.close();
    }
  }

  void getCCDBInformation()
  {
    using namespace analysis::dptdptfilter;

    /* let's get a potential PID adjustment */
    if ((cfgCCDBDatePID.length() > 0) && (cfgCCDBPathNamePID.length() > 0) && !storedccdbinfo) {
      LOGF(info, "Getting information for PID adjustment from %s, at %s", cfgCCDBPathNamePID.c_str(), cfgCCDBDatePID.c_str());
      TList* pidinfo = getCCDBInput(ccdb, cfgCCDBPathNamePID.c_str(), cfgCCDBDatePID.c_str());
      if (pidinfo != nullptr) {
        pidselector.storePIDAdjustments(pidinfo);
      }
      storedccdbinfo = true;
    }
  }

  template <StrongDebugging outdebug, typename TrackObject>
  int8_t trackIdentification(TrackObject const& track);
  template <StrongDebugging outdebug, typename CollisionsObject, typename TrackObject>
  int8_t selectTrack(TrackObject const& track);
  template <StrongDebugging outdebug, typename CollisionObjects, typename TrackObject>
  int8_t selectTrackAmbiguousCheck(CollisionObjects const& collisions, TrackObject const& track);
  template <typename ParticleObject>
  int8_t identifyParticle(ParticleObject const& particle);
  template <typename ParticleObject>
  int8_t identifyPrimaryParticle(ParticleObject const& particle);
  template <typename ParticleObject>
  int8_t identifySecondaryParticle(ParticleObject const& particle);
  template <typename ParticleObject>
  int8_t identifySecFromDecayParticle(ParticleObject const& particle);
  template <typename ParticleObject>
  int8_t identifySecFromMaterialParticle(ParticleObject const& particle);
  template <typename ParticleObject, typename MCCollisionObject>
  int8_t selectParticle(ParticleObject const& particle, MCCollisionObject const& mccollision);
  template <typename TrackObject>
  void fillTrackHistosBeforeSelection(TrackObject const& track);
  template <typename TrackObject>
  void fillTrackHistosAfterSelection(TrackObject const& track, int8_t sp);
  template <typename ParticleObject, typename MCCollisionObject>
  void fillParticleHistosBeforeSelection(ParticleObject const& particle,
                                         MCCollisionObject const& collision,
                                         float charge);
  template <typename ParticleObject, typename MCCollisionObject>
  void fillParticleHistosAfterSelection(ParticleObject const& particle,
                                        MCCollisionObject const& collision,
                                        float charge,
                                        int8_t sp);

  /* TODO: as it is now when the derived data is stored (fullDerivedData = true) */
  /* the collision index stored with the track is wrong. This has to be fixed    */
  template <StrongDebugging outdebug, typename passedtracks>
  void filterTracks(soa::Join<aod::Collisions, aod::DptDptCFCollisionsInfo> const& collisions,
                    passedtracks const& tracks)
  {
    /* do check for special adjustments */
    getCCDBInformation();

    int naccepted = 0;
    int ncollaccepted = 0;
    if (!fullDerivedData) {
      tracksinfo.reserve(tracks.size());
    }
    for (auto const& collision : collisions) {
      if (collision.collisionaccepted()) {
        ncollaccepted++;
      }
    }
    for (auto const& track : tracks) {
      int8_t pid = -1;
      if (track.has_collision() && (track.template collision_as<soa::Join<aod::Collisions, aod::DptDptCFCollisionsInfo>>()).collisionaccepted()) {
        pid = selectTrackAmbiguousCheck<outdebug>(collisions, track);
        if (!(pid < 0)) {
          naccepted++;
          if (fullDerivedData) {
            LOGF(fatal, "Stored derived data not prepared for saving the proper new collision id");
            scannedtracks((track.template collision_as<soa::Join<aod::Collisions, aod::DptDptCFCollisionsInfo>>()).globalIndex(), pid, track.pt(), track.eta(), track.phi());
          } else {
            tracksinfo(pid);
          }
        } else {
          if (!fullDerivedData) {
            /* track not accepted */
            tracksinfo(pid);
          }
        }
      } else {
        if (!fullDerivedData) {
          /* track collision not accepted */
          tracksinfo(pid);
        }
      }
    }
    LOGF(DPTDPTFILTERLOGCOLLISIONS,
         "Processed %d accepted collisions out of a total of %d with  %d accepted tracks out of a "
         "total of %d",
         ncollaccepted,
         collisions.size(),
         naccepted,
         tracks.size());
  }

  /* filter the tracks but not creating the filtered tracks table */
  /* the aim is to fill the structure of the generated particles  */
  /* that were reconstructed                                      */
  template <typename passedtracks>
  void filterTracksSpecial(soa::Join<aod::Collisions, aod::DptDptCFCollisionsInfo> const&, passedtracks const& tracks)
  {
    /* do check for special adjustments */
    getCCDBInformation();

    for (auto const& track : tracks) {
      int8_t pid = -1;
      if (track.has_collision() && (track.template collision_as<soa::Join<aod::Collisions, aod::DptDptCFCollisionsInfo>>()).collisionaccepted()) {
        pid = selectTrack<kNODEBUG, soa::Join<aod::Collisions, aod::DptDptCFCollisionsInfo>>(track);
        if (!(pid < 0)) {
          particleReconstructed[track.mcParticleId()] = true;
        }
      }
    }
  }

  /* TODO: for the time being the full derived data is still not supported  */
  /* for doing that we need to get the index of the associated mc collision */
  void filterParticles(soa::Join<aod::McCollisions, aod::DptDptCFGenCollisionsInfo> const& gencollisions, aod::McParticles const& particles)
  {
    using namespace dptdptfilter;

    int acceptedparticles = 0;
    int acceptedcollisions = 0;
    if (!fullDerivedData) {
      gentracksinfo.reserve(particles.size());
    }

    for (auto const& gencoll : gencollisions) {
      if (gencoll.collisionaccepted()) {
        acceptedcollisions++;
      }
    }

    for (auto const& particle : particles) {
      int8_t pid = -1;
      auto pdgpart = fPDG->GetParticle(particle.pdgCode());
      float charge = pdgpart != nullptr ? getCharge(pdgpart->Charge()) : 0;

      if (charge != 0) {
        if (particle.has_mcCollision() && (particle.template mcCollision_as<soa::Join<aod::McCollisions, aod::DptDptCFGenCollisionsInfo>>()).collisionaccepted()) {
          auto mccollision = particle.template mcCollision_as<soa::Join<aod::McCollisions, aod::DptDptCFGenCollisionsInfo>>();
          pid = selectParticle(particle, mccollision);
          if (!(pid < 0)) {
            acceptedparticles++;
          }
        }
      } else {
        if ((particle.mcCollisionId() == 0) && traceCollId0) {
          LOGF(DPTDPTFILTERLOGTRACKS, "Particle %d with fractional charge or equal to zero", particle.globalIndex());
        }
      }
      if (!fullDerivedData) {
        gentracksinfo(pid);
      }
    }
    LOGF(DPTDPTFILTERLOGCOLLISIONS,
         "Processed %d accepted generated collisions out of a total of %d with  %d accepted particles out of a "
         "total of %d",
         acceptedcollisions,
         gencollisions.size(),
         acceptedparticles,
         particles.size());
  }

  /* we produce the derived particle table incoporating only the particles that were accepted but not were reconstructed */
  void filterParticlesSpecial(soa::Join<aod::McCollisions, aod::DptDptCFGenCollisionsInfo> const& gencollisions, aod::McParticles const& particles)
  {
    using namespace dptdptfilter;

    int acceptedparticles = 0;
    int acceptedcollisions = 0;
    if (!fullDerivedData) {
      gentracksinfo.reserve(particles.size());
    }

    for (auto const& gencoll : gencollisions) {
      if (gencoll.collisionaccepted()) {
        acceptedcollisions++;
      }
    }

    for (auto const& particle : particles) {
      int8_t pid = -1;
      auto pdgpart = fPDG->GetParticle(particle.pdgCode());
      float charge = pdgpart != nullptr ? getCharge(pdgpart->Charge()) : 0;

      if (charge != 0) {
        if (particle.has_mcCollision() && (particle.template mcCollision_as<soa::Join<aod::McCollisions, aod::DptDptCFGenCollisionsInfo>>()).collisionaccepted()) {
          auto mccollision = particle.template mcCollision_as<soa::Join<aod::McCollisions, aod::DptDptCFGenCollisionsInfo>>();
          pid = selectParticle(particle, mccollision);
          if (!(pid < 0)) {
            if (particleReconstructed[particle.globalIndex()]) {
              /* the particle was reconstructed and accepted, reject it */
              pid = -1;
            } else {
              acceptedparticles++;
            }
          }
        }
      } else {
        if ((particle.mcCollisionId() == 0) && traceCollId0) {
          LOGF(DPTDPTFILTERLOGTRACKS, "Particle %d with fractional charge or equal to zero", particle.globalIndex());
        }
      }
      if (!fullDerivedData) {
        gentracksinfo(pid);
      }
    }
    LOGF(DPTDPTFILTERLOGCOLLISIONS,
         "Processed %d accepted generated collisions out of a total of %d with  %d accepted particles out of a "
         "total of %d",
         acceptedcollisions,
         gencollisions.size(),
         acceptedparticles,
         particles.size());
  }

  template <typename passedtracks>
  void doFilterTracks(soa::Join<aod::Collisions, aod::DptDptCFCollisionsInfo> const& collisions, passedtracks const& tracks)
  {
    if (cfgOutDebugInfo) {
      debugstream.open("tracings.csv", std::ios::app);
      filterTracks<kDEBUG>(collisions, tracks);
      debugstream.close();
    } else {
      filterTracks<kNODEBUG>(collisions, tracks);
    }
  }

  void filterRecoWithPID(soa::Join<aod::Collisions, aod::DptDptCFCollisionsInfo>& collisions, DptDptFullTracksPID const& tracks)
  {
    doFilterTracks(collisions, tracks);
  }
  PROCESS_SWITCH(DptDptFilterTracks, filterRecoWithPID, "Not stored derived data track filtering", false)

  void filterRecoWithFullPID(soa::Join<aod::Collisions, aod::DptDptCFCollisionsInfo>& collisions, DptDptFullTracksFullPID const& tracks)
  {
    doFilterTracks(collisions, tracks);
  }
  PROCESS_SWITCH(DptDptFilterTracks, filterRecoWithFullPID, "Not stored derived data track filtering", false)

  void filterRecoWithPIDAmbiguous(soa::Join<aod::Collisions, aod::DptDptCFCollisionsInfo>& collisions, DptDptFullTracksPIDAmbiguous const& tracks)
  {
    doFilterTracks(collisions, tracks);
  }
  PROCESS_SWITCH(DptDptFilterTracks, filterRecoWithPIDAmbiguous, "Not stored derived data track filtering with ambiguous tracks check", false)

  void filterRecoWithFullPIDAmbiguous(soa::Join<aod::Collisions, aod::DptDptCFCollisionsInfo>& collisions, DptDptFullTracksFullPIDAmbiguous const& tracks)
  {
    doFilterTracks(collisions, tracks);
  }
  PROCESS_SWITCH(DptDptFilterTracks, filterRecoWithFullPIDAmbiguous, "Not stored derived data track filtering with ambiguous tracks check", false)

  void filterDetectorLevelWithPID(soa::Join<aod::Collisions, aod::DptDptCFCollisionsInfo>& collisions, DptDptFullTracksPIDDetLevel const& tracks, aod::McParticles const&)
  {
    doFilterTracks(collisions, tracks);
  }
  PROCESS_SWITCH(DptDptFilterTracks, filterDetectorLevelWithPID, "Not stored derived data detector level track filtering", false)

  void filterDetectorLevelWithFullPID(soa::Join<aod::Collisions, aod::DptDptCFCollisionsInfo>& collisions, DptDptFullTracksFullPIDDetLevel const& tracks, aod::McParticles const&)
  {
    doFilterTracks(collisions, tracks);
  }
  PROCESS_SWITCH(DptDptFilterTracks, filterDetectorLevelWithFullPID, "Not stored derived data detector level track filtering", false)

  void filterDetectorLevelWithPIDAmbiguous(soa::Join<aod::Collisions, aod::DptDptCFCollisionsInfo>& collisions, DptDptFullTracksPIDDetLevelAmbiguous const& tracks, aod::McParticles const&)
  {
    doFilterTracks(collisions, tracks);
  }
  PROCESS_SWITCH(DptDptFilterTracks, filterDetectorLevelWithPIDAmbiguous, "Not stored derived data detector level track filtering with ambiguous tracks check", false)

  void filterDetectorLevelWithFullPIDAmbiguous(soa::Join<aod::Collisions, aod::DptDptCFCollisionsInfo>& collisions, DptDptFullTracksFullPIDDetLevelAmbiguous const& tracks, aod::McParticles const&)
  {
    doFilterTracks(collisions, tracks);
  }
  PROCESS_SWITCH(DptDptFilterTracks, filterDetectorLevelWithFullPIDAmbiguous, "Not stored derived data detector level track filtering with ambiguous tracks check", false)

  void filterRecoWithoutPID(soa::Join<aod::Collisions, aod::DptDptCFCollisionsInfo> const& collisions, DptDptFullTracks const& tracks)
  {
    doFilterTracks(collisions, tracks);
  }
  PROCESS_SWITCH(DptDptFilterTracks, filterRecoWithoutPID, "Track filtering without PID information", true)

  void filterRecoWithoutPIDAmbiguous(soa::Join<aod::Collisions, aod::DptDptCFCollisionsInfo> const& collisions, DptDptFullTracksAmbiguous const& tracks)
  {
    doFilterTracks(collisions, tracks);
  }
  PROCESS_SWITCH(DptDptFilterTracks, filterRecoWithoutPIDAmbiguous, "Track filtering without PID information with ambiguous tracks check", false)

  void filterDetectorLevelWithoutPID(soa::Join<aod::Collisions, aod::DptDptCFCollisionsInfo> const& collisions, DptDptFullTracksDetLevel const& tracks, aod::McParticles const&)
  {
    doFilterTracks(collisions, tracks);
  }
  PROCESS_SWITCH(DptDptFilterTracks, filterDetectorLevelWithoutPID, "Detector level track filtering without PID information", false)

  void filterDetectorLevelWithoutPIDAmbiguous(soa::Join<aod::Collisions, aod::DptDptCFCollisionsInfo> const& collisions, DptDptFullTracksDetLevelAmbiguous const& tracks, aod::McParticles const&)
  {
    doFilterTracks(collisions, tracks);
  }
  PROCESS_SWITCH(DptDptFilterTracks, filterDetectorLevelWithoutPIDAmbiguous, "Detector level track filtering without PID information with ambiguous tracks check", false)

  void filterGenerated(soa::Join<aod::McCollisions, aod::DptDptCFGenCollisionsInfo> const& gencollisions, aod::McParticles const& particles)
  {
    filterParticles(gencollisions, particles);
  }
  PROCESS_SWITCH(DptDptFilterTracks, filterGenerated, "Generated particles filtering", true)

  void filterGeneratedNotReconstructed(soa::Join<aod::McCollisions, aod::DptDptCFGenCollisionsInfo> const& gencollisions, aod::McParticles const& particles,
                                       soa::Join<aod::Collisions, aod::DptDptCFCollisionsInfo>& collisions, DptDptFullTracksPIDDetLevel const& tracks)
  {
    particleReconstructed.resize(particles.size());
    filterTracksSpecial(collisions, tracks);
    filterParticlesSpecial(gencollisions, particles);
    particleReconstructed.clear();
  }
  PROCESS_SWITCH(DptDptFilterTracks, filterGeneratedNotReconstructed, "Generated particles filtering selecting not reconstructed using PID", false)

  void filterGeneratedNotReconstructedWithoutPID(soa::Join<aod::McCollisions, aod::DptDptCFGenCollisionsInfo> const& gencollisions, aod::McParticles const& particles,
                                                 soa::Join<aod::Collisions, aod::DptDptCFCollisionsInfo>& collisions, DptDptFullTracksDetLevel const& tracks)
  {
    particleReconstructed.resize(particles.size());
    filterTracksSpecial(collisions, tracks);
    filterParticlesSpecial(gencollisions, particles);
    particleReconstructed.clear();
  }
  PROCESS_SWITCH(DptDptFilterTracks, filterGeneratedNotReconstructedWithoutPID, "Generated particles filtering selecting not reconstructed inclusive", false)
};

template <StrongDebugging outdebug, typename TrackObject>
int8_t DptDptFilterTracks::trackIdentification(TrackObject const& track)
{
  using namespace dptdptfilter;

  int8_t sp = -127;
  if (recoIdMethod == 0) {
    sp = 0;
  } else if (recoIdMethod == 1) {
    if constexpr (framework::has_type_v<aod::pidtpc_tiny::TPCNSigmaStorePi, typename TrackObject::all_columns> || framework::has_type_v<aod::pidtpc::TPCNSigmaPi, typename TrackObject::all_columns>) {
      sp = pidselector.whichSpecies<outdebug>(track);
    } else {
      LOGF(fatal, "Track identification required but PID information not present");
    }
  } else {
    if constexpr (framework::has_type_v<aod::mctracklabel::McParticleId, typename TrackObject::all_columns>) {
      switch (recoIdMethod) {
        case 2:
          sp = identifyParticle(track.template mcParticle_as<aod::McParticles>());
          break;
        case 3:
          sp = identifyPrimaryParticle(track.template mcParticle_as<aod::McParticles>());
          break;
        case 4:
          sp = identifySecondaryParticle(track.template mcParticle_as<aod::McParticles>());
          break;
        case 5:
          sp = identifySecFromDecayParticle(track.template mcParticle_as<aod::McParticles>());
          break;
        case 6:
          sp = identifySecFromMaterialParticle(track.template mcParticle_as<aod::McParticles>());
          break;
        default:
          LOGF(fatal, "Track identification method %d not recognized. Fix it!", recoIdMethod);
      }
    } else {
      LOGF(fatal, "Track identification required from MC particle but MC information not present");
    }
  }
  return sp;
}

template <StrongDebugging outdebug, typename CollisionsObject, typename TrackObject>
int8_t DptDptFilterTracks::selectTrack(TrackObject const& track)
{
  using namespace dptdptfilter;

  /* before track selection */
  fillTrackHistosBeforeSelection(track);

  /* track selection */
  int8_t sp = -127;
  if (acceptTrack<CollisionsObject>(track)) {
    /* the track has been accepted */
    /* let's identify it */
    sp = trackIdentification<outdebug>(track);
    if (!(sp < 0)) {
      /* fill the species histograms */
      fillTrackHistosAfterSelection(track, sp);
      /* update species multiplicities */
      if (track.sign() > 0) {
        trkMultPos[sp]++;
        /* positive tracks even pid */
        sp = sp * 2;
      } else if (track.sign() < 0) {
        trkMultNeg[sp]++;
        /* negative tracks odd pid */
        sp = sp * 2 + 1;
      }
    }
  }
  return sp;
}

template <StrongDebugging outdebug, typename CollisionObjects, typename TrackObject>
int8_t DptDptFilterTracks::selectTrackAmbiguousCheck(CollisionObjects const& collisions, TrackObject const& track)
{
  enum AmbiguityTypes {
    kNoAmbiguous = 0,             /* no ambiguous track */
    kOnePossibilitySame = 1,      /* the track is present in the collision association table but has the same associated collision so the track is not ambiguous */
    kOnePossibilityDifferent = 2, /* the track is present in the collision association table and has a diffetent collision associeted so the track is ambiguous */
    kMoreThanOnePossibility = 3   /* the track is associated to more than one collision in the collision association table so the track is ambiguous */
  };
  bool ambiguoustrack = false;
  AmbiguityTypes ambtracktype = kNoAmbiguous;
  std::vector<double> zvertexes{};
  /* ambiguous tracks checks if required */
  if constexpr (has_type_v<aod::track_association::CollisionIds, typename TrackObject::all_columns>) {
    if (track.compatibleCollIds().size() > 0) {
      if (track.compatibleCollIds().size() == 1) {
        if (track.collisionId() != track.compatibleCollIds()[0]) {
          /* ambiguous track! */
          ambiguoustrack = true;
          /* in principle we should not be here because the track is associated to two collisions at least */
          ambtracktype = kOnePossibilityDifferent;
          zvertexes.push_back(collisions.iteratorAt(track.collisionId()).posZ());
          zvertexes.push_back(collisions.iteratorAt(track.compatibleCollIds()[0]).posZ());
        } else {
          /* we consider the track as no ambiguous */
          ambtracktype = kOnePossibilitySame;
        }
      } else {
        /* ambiguous track! */
        ambiguoustrack = true;
        ambtracktype = kMoreThanOnePossibility;
        /* the track is associated to more than one collision */
        for (const auto& collIdx : track.compatibleCollIds()) {
          zvertexes.push_back(collisions.iteratorAt(collIdx).posZ());
        }
      }
    }
  }

  float multiplicityClass = (track.template collision_as<CollisionObjects>()).centmult();
  if (ambiguoustrack) {
    /* keep track of ambiguous tracks */
    fhAmbiguousTrackType->Fill(ambtracktype, multiplicityClass);
    fhAmbiguousTrackPt->Fill(track.pt(), multiplicityClass);
    fhAmbiguityDegree->Fill(zvertexes.size(), multiplicityClass);
    if (ambtracktype == kOnePossibilityDifferent) {
      fhCompatibleCollisionsZVtxRms->Fill(-computeRMS(zvertexes), multiplicityClass);
    } else {
      fhCompatibleCollisionsZVtxRms->Fill(computeRMS(zvertexes), multiplicityClass);
    }
    return -1;
  } else {
    if (checkAmbiguousTracks) {
      /* feedback of no ambiguous tracks only if checks required */
      fhAmbiguousTrackType->Fill(ambtracktype, multiplicityClass);
    }
    return selectTrack<outdebug, CollisionObjects>(track);
  }
}

template <typename TrackObject>
void DptDptFilterTracks::fillTrackHistosBeforeSelection(TrackObject const& track)
{
  fhPB->Fill(track.p());
  fhPtB->Fill(track.pt());
  fhEtaB->Fill(track.eta());
  fhPhiB->Fill(track.phi());
  if (track.sign() > 0) {
    fhPtPosB->Fill(track.pt());
  } else {
    fhPtNegB->Fill(track.pt());
  }
  fhDCAxyB->Fill(track.dcaXY());
  fhDCAzB->Fill(track.dcaZ());
}

template <typename TrackObject>
void DptDptFilterTracks::fillTrackHistosAfterSelection(TrackObject const& track, int8_t sp)
{
  fhEtaA->Fill(track.eta());
  fhPhiA->Fill(track.phi());
  fhDCAxyA->Fill(track.dcaXY());
  fhDCAzA->Fill(track.dcaZ());
  if (track.dcaXY() < 1.0) {
    fhFineDCAxyA->Fill(track.dcaXY());
  }
  if (track.dcaZ() < 1.0) {
    fhFineDCAzA->Fill(track.dcaZ());
  }
  fhPA[sp]->Fill(track.p());
  fhPtA[sp]->Fill(track.pt());
  if (track.sign() > 0) {
    fhPtPosA[sp]->Fill(track.pt());
  } else {
    fhPtNegA[sp]->Fill(track.pt());
  }
}

template <typename ParticleObject>
inline int8_t DptDptFilterTracks::identifyParticle(ParticleObject const& particle)
{
  using namespace dptdptfilter;
  return pidselector.whichTruthSpecies(particle);
}

template <typename ParticleObject>
inline int8_t DptDptFilterTracks::identifyPrimaryParticle(ParticleObject const& particle)
{
  using namespace dptdptfilter;
  return pidselector.whichTruthPrimarySpecies(particle);
}

template <typename ParticleObject>
inline int8_t DptDptFilterTracks::identifySecondaryParticle(ParticleObject const& particle)
{
  using namespace dptdptfilter;
  return pidselector.whichTruthSecondarySpecies(particle);
}

template <typename ParticleObject>
inline int8_t DptDptFilterTracks::identifySecFromDecayParticle(ParticleObject const& particle)
{
  using namespace dptdptfilter;
  return pidselector.whichTruthSecFromDecaySpecies(particle);
}

template <typename ParticleObject>
inline int8_t DptDptFilterTracks::identifySecFromMaterialParticle(ParticleObject const& particle)
{
  using namespace dptdptfilter;
  return pidselector.whichTruthSecFromMaterialSpecies(particle);
}

template <typename ParticleObject, typename MCCollisionObject>
inline int8_t DptDptFilterTracks::selectParticle(ParticleObject const& particle, MCCollisionObject const& mccollision)
{
  int8_t sp = -127;
  auto pdgpart = fPDG->GetParticle(particle.pdgCode());
  float charge = pdgpart != nullptr ? getCharge(pdgpart->Charge()) : 0;
  if (charge != 0) {
    /* before particle selection */
    fillParticleHistosBeforeSelection(particle, mccollision, charge);

    /* track selection */
    if (acceptParticle(particle, mccollision)) {
      /* the particle has been accepted */
      /* the particle is only accepted if it is a primary particle */
      /* let's identify the particle */
      sp = identifyParticle(particle);
      if (!(sp < 0)) {
        /* fill the species  histograms */
        fillParticleHistosAfterSelection(particle, mccollision, charge, sp);
        /* update species multiplicities */
        if (charge > 0) {
          partMultPos[sp]++;
          /* positive species even pid */
          sp = sp * 2;
        } else {
          partMultNeg[sp]++;
          /* negative species odd pid */
          sp = sp * 2 + 1;
        }
      }
    }
  }
  return sp;
}

template <typename ParticleObject, typename MCCollisionObject>
void DptDptFilterTracks::fillParticleHistosBeforeSelection(ParticleObject const& particle, MCCollisionObject const& collision, float charge)
{
  fhTruePB->Fill(particle.p());
  fhTruePtB->Fill(particle.pt());
  fhTrueEtaB->Fill(particle.eta());
  fhTruePhiB->Fill(particle.phi());
  if (charge > 0) {
    fhTruePtPosB->Fill(particle.pt());
  } else if (charge < 0) {
    fhTruePtNegB->Fill(particle.pt());
  }

  float dcaxy = std::sqrt((particle.vx() - collision.posX()) * (particle.vx() - collision.posX()) +
                          (particle.vy() - collision.posY()) * (particle.vy() - collision.posY()));
  if (traceDCAOutliers.mDoIt && (traceDCAOutliers.mLowValue < dcaxy) && (dcaxy < traceDCAOutliers.mUpValue)) {
    fhTrueDCAxyBid->Fill(TString::Format("%d", particle.pdgCode()).Data(), 1.0);
  }

  fhTrueDCAxyB->Fill(std::sqrt((particle.vx() - collision.posX()) * (particle.vx() - collision.posX()) +
                               (particle.vy() - collision.posY()) * (particle.vy() - collision.posY())));
  fhTrueDCAzB->Fill((particle.vz() - collision.posZ()));
}

template <typename ParticleObject, typename MCCollisionObject>
void DptDptFilterTracks::fillParticleHistosAfterSelection(ParticleObject const& particle, MCCollisionObject const& collision, float charge, int8_t sp)
{
  fhTrueEtaA->Fill(particle.eta());
  fhTruePhiA->Fill(particle.phi());
  float dcaxy = std::sqrt((particle.vx() - collision.posX()) * (particle.vx() - collision.posX()) +
                          (particle.vy() - collision.posY()) * (particle.vy() - collision.posY()));
  if (traceDCAOutliers.mDoIt && (traceDCAOutliers.mLowValue < dcaxy) && (dcaxy < traceDCAOutliers.mUpValue)) {
    LOGF(info, "DCAxy outlier: Particle with index %d and pdg code %d assigned to MC collision %d, pT: %f, phi: %f, eta: %f",
         particle.globalIndex(), particle.pdgCode(), particle.mcCollisionId(), particle.pt(), particle.phi(), particle.eta());
    LOGF(info, "               With status %d and flags %0X", particle.statusCode(), particle.flags());
  }

  fhTrueDCAxyA->Fill(std::sqrt((particle.vx() - collision.posX()) * (particle.vx() - collision.posX()) +
                               (particle.vy() - collision.posY()) * (particle.vy() - collision.posY())));
  fhTrueDCAzA->Fill((particle.vz() - collision.posZ()));
  fhTruePA[sp]->Fill(particle.p());
  fhTruePtA[sp]->Fill(particle.pt());
  if (charge > 0) {
    fhTruePtPosA[sp]->Fill(particle.pt());
  } else {
    fhTruePtNegA[sp]->Fill(particle.pt());
  }
}

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  metadataInfo.initMetadata(cfgc);
  WorkflowSpec workflow{adaptAnalysisTask<DptDptFilter>(cfgc),
                        adaptAnalysisTask<DptDptFilterTracks>(cfgc)};
  return workflow;
}
