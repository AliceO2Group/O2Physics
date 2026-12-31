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
///
/// \file phiStrangeCorrelation.cxx
/// \brief Analysis task for phi-strangeness rapidity correlations analysis
/// \author Stefano Cannito (stefano.cannito@cern.ch)

#include "PWGLF/DataModel/LFPhiStrangeCorrelationTables.h"
#include "PWGLF/DataModel/LFStrangenessTables.h"
#include "PWGLF/DataModel/mcCentrality.h"
#include "PWGLF/Utils/phiStrangeSelectionModule.h"

#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoAHelpers.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/BinningPolicy.h>
#include <Framework/Configurable.h>
#include <Framework/GroupedCombinations.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/SliceCache.h>
#include <Framework/StaticFor.h>
#include <Framework/runDataProcessing.h>

#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <TPDGCode.h>
#include <TProfile.h>

#include <fmt/format.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <deque>
#include <functional>
#include <iterator>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <variant>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::pwglf::phistrangeselection;

enum AnalysisMode {
  kOldNormalization = 0,
  kMassvsMass,
  kDeltaYvsDeltaPhi
};

enum PhiMassRegion {
  kSignalRegion = 0,
  kSidebandRegion,
  kPhiMassRegions
};

// Non-owning: CCDB owns its objects. With caching on (the default) the manager keeps each map and deletes it when a
// newer one replaces it, so wrapping the pointer in a smart pointer deletes the map while the cache still serves it
using EffMapPtr = std::variant<const TH2*, const TH3*>;

struct BoundEfficiencyMap {
  using CoordsTuple = std::tuple<float, float, float>;

  const EffMapPtr* effMap;
  CoordsTuple coords;

  BoundEfficiencyMap(const EffMapPtr& effMap, float x, float y, float z) : effMap(&effMap), coords(x, y, z) {}
  BoundEfficiencyMap(const EffMapPtr& effMap, const CoordsTuple& coords) : effMap(&effMap), coords(coords) {}

  [[nodiscard]] float getBinEfficiency() const
  {
    return std::visit(
      [this](auto&& mapPtr) -> float {
        if (!mapPtr) {
          return 1.0f;
        }

        const auto& [x, y, z] = coords;

        // Compile-time branching on the alternative held (TH2 or TH3): generates the exact correct function call
        if constexpr (std::is_same_v<std::decay_t<decltype(mapPtr)>, const TH2*>) {
          return mapPtr->GetBinContent(mapPtr->FindFixBin(y, z)); // 2D case only
        } else {
          return mapPtr->GetBinContent(mapPtr->FindFixBin(x, y, z)); // Full 3D case
        }
      },
      *effMap);
  }

  [[nodiscard]] float interpolateEfficiency() const
  {
    return std::visit(
      [this](auto&& mapPtr) -> float {
        if (!mapPtr) {
          return 1.0f;
        }

        const auto& [x, y, z] = coords;

        if constexpr (std::is_same_v<std::decay_t<decltype(mapPtr)>, const TH2*>) {
          return mapPtr->Interpolate(y, z); // Native 2D interpolation
        } else {
          return mapPtr->Interpolate(x, y, z); // Native 3D interpolation
        }
      },
      *effMap);
  }
};

template <AssocPartType PartType, typename TCands>
struct AssocInput {
  static constexpr AssocPartType Type = PartType;
  TCands const* candidates = nullptr;
};

template <AssocPartType PartType, typename TCands>
constexpr auto makeAssocInput(TCands const& cands)
{
  return AssocInput<PartType, TCands>{&cands};
}

struct PhiStrangeCorrelation {
  HistogramRegistry histos{"phiStrangenessCorrelation", {}, OutputObjHandlingPolicy::AnalysisObject, true, true};

  // Configurable for selection type
  Configurable<int> eventSelectionType{"eventSelectionType", 0, "Event selection type: 0 - default selection only, 1 - default + phi meson selection"};

  // Configurable for analysis mode
  Configurable<int> analysisMode{"analysisMode", kDeltaYvsDeltaPhi, "Analysis mode: 0 - old method with online normalization, 1 - new method with offline normlization, 2 - deltay vs deltaphi"};

  // Configurable for event selection
  Configurable<float> cutZVertex{"cutZVertex", 10.0f, "Accepted z-vertex range (cm)"};

  // Configurable on multiplicity bins
  Configurable<std::vector<double>> binsMult{"binsMult", std::vector<double>{MultEdges}, "Multiplicity bin limits"};

  // Configurables on phi mass selection
  struct : ConfigurableGroup {
    Configurable<std::pair<float, float>> rangeMPhiSignal{"rangeMPhiSignal", {1.0f, 1.05f}, "Phi mass range for signal extraction"};
    Configurable<std::pair<float, float>> rangeMPhiSideband{"rangeMPhiSideband", {1.06f, 1.08f}, "Phi mass range for sideband extraction"};
  } phiConfigs;

  // Configurables for K0s selection
  struct : ConfigurableGroup {
    Configurable<bool> selectK0sInSigRegion{"selectK0sInSigRegion", true, "Select K0s candidates in signal region"};
    Configurable<std::pair<float, float>> rangeMK0sSignal{"rangeMK0sSignal", {0.475f, 0.515f}, "K0S mass range for signal extraction"};
  } k0sConfigs;

  // Configurables for Lambda selection
  struct : ConfigurableGroup {
    Configurable<bool> selectLambdaInSigRegion{"selectLambdaInSigRegion", true, "Select Lambda candidates in signal region"};
    Configurable<std::pair<float, float>> rangeMLambdaSignal{"rangeMLambdaSignal", {1.105f, 1.128f}, "Lambda mass range for signal extraction"};
  } lambdaConfigs;

  // Configurables for Xi selection
  struct : ConfigurableGroup {
    Configurable<bool> selectXiInSigRegion{"selectXiInSigRegion", true, "Select Xi candidates in signal region"};
    Configurable<std::pair<float, float>> rangeMXiSignal{"rangeMXiSignal", {1.305f, 1.335f}, "Xi mass range for signal extraction"};
  } xiConfigs;

  // Configurables for Omega selection
  struct : ConfigurableGroup {
    Configurable<bool> selectOmegaInSigRegion{"selectOmegaInSigRegion", true, "Select Omega candidates in signal region"};
    Configurable<std::pair<float, float>> rangeMOmegaSignal{"rangeMOmegaSignal", {1.655f, 1.685f}, "Omega mass range for signal extraction"};
  } omegaConfigs;

  // Configurables on the mass window of the strange species, applied where select<X>InSigRegion is on: the fixed ranges
  // above, or a number of effective widths around the peak, which gets wider with pT
  struct : ConfigurableGroup {
    Configurable<int> nMassWidths{"nMassWidths", 0, "Mass window of K0S, Lambda, AntiLambda, Xi and Omega: 0 - the fixed rangeM<X>Signal, n > 0 - centre +- n effective widths of the peak, per pT bin, from the maps in ccdbMassPeakPath"};
    Configurable<std::string> ccdbMassPeakPath{"ccdbMassPeakPath", "", "CCDB path of the maps of the mass peaks (pT bins of binspT<X> x {centre, effective width}), completed with the name of the species; read with nMassWidths > 0 only"};
  } massWindowConfigs;

  // Configurables for Pions selection
  struct : ConfigurableGroup {
    Configurable<bool> selectPionInSigRegion{"selectPionInSigRegion", true, "Select Pion candidates in signal region"};
    Configurable<float> pidTPCMax{"pidTPCMax", 3.0f, "Maximum nSigma TPC"};
    Configurable<float> pidTOFMax{"pidTOFMax", 3.0f, "Maximum nSigma TOF"};
  } pionConfigs;

  // Configurables on phi pT bins
  Configurable<std::vector<double>> binspTPhi{"binspTPhi", {0.4, 0.8, 1.4, 2.0, 2.8, 4.0, 6.0, 10.0}, "pT bin limits for Phi"};
  Configurable<std::vector<double>> binspTPhiExt{"binspTPhiExt", {0.0, 0.4, 0.8, 1.4, 2.0, 2.8, 4.0, 6.0, 10.0}, "pT bin limits for Phi extended for MC Gen"};

  // Configurable on K0S pT bins
  Configurable<std::vector<double>> binspTK0S{"binspTK0S", {0.0, 0.3, 0.5, 0.8, 1.2, 1.6, 2.0, 2.4, 3.0, 4.2, 6.4}, "pT bin limits for K0S"};
  Configurable<std::vector<double>> binspTK0SExt{"binspTK0SExt", {0.0, 0.1, 0.5, 0.8, 1.2, 1.6, 2.0, 2.5, 3.0, 4.0, 6.0}, "pT bin limits for K0S extended for MC Gen"};

  // Configurable on Lambda pT bins
  Configurable<std::vector<double>> binspTLambda{"binspTLambda", {0.8, 1.2, 1.6, 2.0, 2.4, 3.0, 4.2, 6.4}, "pT bin limits for Lambda"};
  Configurable<std::vector<double>> binspTLambdaExt{"binspTLambdaExt", {0.0, 0.1, 0.5, 0.8, 1.2, 1.6, 2.0, 2.5, 3.0, 4.0, 6.0}, "pT bin limits for Lambda extended for MC Gen"};

  // Configurable on Xi pT bins
  Configurable<std::vector<double>> binspTXi{"binspTXi", {0.8, 1.2, 1.6, 2.0, 2.4, 3.0, 4.2, 6.4}, "pT bin limits for Xi"};
  Configurable<std::vector<double>> binspTXiExt{"binspTXiExt", {0.0, 0.4, 0.8, 1.2, 1.6, 2.0, 2.5, 3.0, 4.0, 6.0}, "pT bin limits for Xi extended for MC Gen"};
  Configurable<std::vector<double>> binspTXiFeedDown{"binspTXiFeedDown", std::vector<double>{PtEdgesXiFeedDown}, "pT bin limits of the generated Xi in the Lambda feed-down denominators, the same as binspTXi of phi-strange-correlator"};

  // Configurable on Omega pT bins
  Configurable<std::vector<double>> binspTOmega{"binspTOmega", {0.8, 1.2, 1.6, 2.0, 2.4, 3.0, 4.2, 6.4}, "pT bin limits for Omega"};
  Configurable<std::vector<double>> binspTOmegaExt{"binspTOmegaExt", {0.0, 0.4, 0.8, 1.2, 1.6, 2.0, 2.5, 3.0, 4.0, 6.0}, "pT bin limits for Omega extended for MC Gen"};

  // Configurable on pion pT bins
  Configurable<std::vector<double>> binspTPi{"binspTPi", {0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 3.0}, "pT bin limits for Pions"};
  Configurable<std::vector<double>> binspTPiExt{"binspTPiExt", {0.0, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 3.0}, "pT bin limits for Pions extended for MC Gen"};

  // The species correlated with the phi, by name (those of AssocParticleLabels): a train configuration then says which
  // species were on, which an array of switches, written as bare elements, does not
  Configurable<std::vector<std::string>> activeCorrelationTypes{"activeCorrelationTypes", {"K0S", "Lambda", "AntiLambda", "Xi", "Omega", "Pi"}, "Species correlated with the phi, any of: K0S, Lambda, AntiLambda, Xi, Omega, Pi"};

  // Configurables for delta y selection
  struct : ConfigurableGroup {
    Configurable<int> nBinsY{"nBinsY", 20, "Number of bins in y axis"};
    Configurable<int> nBinsDeltaY{"nBinsDeltaY", 20, "Number of bins in deltay axis"};
    Configurable<float> cfgYAcceptance{"cfgYAcceptance", 0.5f, "Rapidity acceptance"};
    Configurable<std::vector<float>> cfgDeltaYAcceptanceBins{"cfgDeltaYAcceptanceBins", {0.5f}, "Rapidity acceptance bins"};
  } yConfigs;

  // Configurables to apply efficiency online and how to
  struct : ConfigurableGroup {
    Configurable<bool> applyEfficiency{"applyEfficiency", false, "Use efficiency for filling histograms"};
    Configurable<bool> useEffInterpolation{"useEffInterpolation", false, "If true, interpolates efficiency map, else uses bin center"};
    Configurable<bool> applyPhiEfficiency{"applyPhiEfficiency", false, "Apply efficiency for Phi candidates"};
    Configurable<bool> perPeriodEfficiency{"perPeriodEfficiency", false, "Use per period efficiency maps"};
  } efficiencyConfigs;

  // Configurable for event mixing
  Configurable<int> cfgNoMixedEvents{"cfgNoMixedEvents", 5, "Number of mixed events per event"};

  // Configurables for CCDB
  Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "url of the ccdb repository to use"};
  Configurable<std::string> ccdbEfficiencyPath{"ccdbEfficiencyPath", "Users/s/scannito/Efficiencies/h3EffMap", "Correction path to file"};

  // Configurables for minimum pt selection in McGen
  struct : ConfigurableGroup {
    Configurable<float> minPtPhi{"minPtPhi", 0.4f, "Minimum pT for Phi candidates"};
    Configurable<float> minPtK0S{"minPtK0S", 0.0f, "Minimum pT for K0S candidates"};
    Configurable<float> minPtLambda{"minPtLambda", 0.8f, "Minimum pT for Lambda candidates"};
    Configurable<float> minPtXi{"minPtXi", 0.8f, "Minimum pT for Xi candidates"};
    Configurable<float> minPtOmega{"minPtOmega", 0.8f, "Minimum pT for Omega candidates"};
    Configurable<float> minPtPion{"minPtPion", 0.2f, "Minimum pT for Pion candidates"};
    Configurable<bool> bypassPtCut{"bypassPtCut", false, "Bypass the minimum pt cut at MCGen level"};
  } minPtMcGenConfigs;

  // The generated phi of the efficiency: every channel by default, so that the phi efficiency holds the BR to K+K- as
  // every other efficiency holds that of its channel; or phi -> K+K- only, the BR then left to be applied explicitly
  Configurable<bool> phiEfficiencyKKOnly{"phiEfficiencyKKOnly", false, "Generated phi of the efficiency: false - every decay channel (the efficiency includes the BR to K+K-), true - phi -> K+K- only"};

  // Filter on the selection level: the default event selection. eventSelectionType 1 keeps the events with a phi among
  // them in the processes (isEventKeptFromProducer), because in the processes ...InTask the phi that decide it are
  // selected here
  Filter collisionFilter = aod::lf_selection_event::selectionLevel >= static_cast<uint8_t>(aod::lf_selection_event::kDefault);

  // Defining the type of the collisions for data and MC
  using SelCollisions = soa::Filtered<soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::PVMults, aod::PhiStrangeEvtSelDataLike>>;
  using SimCollisions = soa::Filtered<soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::PVMults, aod::PhiStrangeEvtSelDataLike, aod::McCollisionLabels>>;
  using MCCollisions = soa::Filtered<soa::Join<aod::McCollisions, aod::McCentFT0Ms, aod::PhiStrangeEvtSelMcGen>>;

  // Phi, V0s, cascades and pions selected here, in the processes ...InTask, instead of read from the tables of
  // phi-meson-cand-producer, v0-reduced-cand-producer, cascade-reduced-cand-producer and pion-track-producer: the same
  // cuts, from the same groups, which the subwagons of this task can vary
  PhiSelectionConfigurables phiSelectionOpts;
  // What makes an event an event with a phi (eventSelectionType 1) in the processes ...InTask, the group of
  // event-selection-producer, which decides it for the others
  EventWithPhiConfigurables eventWithPhiOpts;
  V0SelectionConfigurables v0SelectionOpts;
  CascadeSelectionConfigurables cascadeSelectionOpts;
  PionSelectionConfigurables pionSelectionOpts;

  Configurable<std::vector<double>> binspTK0SCandidatesMass{"binspTK0SCandidatesMass", std::vector<double>{PtEdgesK0S}, "pT bin limits of k0s/h3K0sCandidatesMass, the mass spectrum of the K0S selected in the task (the binspTK0S of v0-reduced-cand-producer)"};
  Configurable<std::vector<double>> binspTLambdaCandidatesMass{"binspTLambdaCandidatesMass", std::vector<double>{PtEdgesLambda}, "pT bin limits of lambda/h3LambdaCandidatesMass and antilambda/h3AntiLambdaCandidatesMass, the mass spectra of the Lambda and AntiLambda selected in the task, and of the Lambda in their feed-down numerators (the binspTLambda of v0-reduced-cand-producer)"};
  Configurable<std::vector<double>> binspTXiCandidatesMass{"binspTXiCandidatesMass", std::vector<double>{PtEdgesCascade}, "pT bin limits of xi/h3XiCandidatesMass, the mass spectrum of the Xi selected in the task (the binspTXi of cascade-reduced-cand-producer)"};
  Configurable<std::vector<double>> binspTOmegaCandidatesMass{"binspTOmegaCandidatesMass", std::vector<double>{PtEdgesCascade}, "pT bin limits of omega/h3OmegaCandidatesMass, the mass spectrum of the Omega selected in the task (the binspTOmega of cascade-reduced-cand-producer)"};
  Configurable<std::vector<double>> binspTPiCandidates{"binspTPiCandidates", std::vector<double>{PtEdgesPion}, "pT bin limits of the nSigma and DCA histograms in pi/ of the pions selected in the task (the binspTPi of pion-track-producer)"};

  Filter v0PreFilter = makeV0PreFilter(v0SelectionOpts);
  Filter cascadePreFilter = makeCascadePreFilter(cascadeSelectionOpts);

  // The tables the selections read are those of the module. The pions and kaons are Tracks (at the primary vertex), the
  // V0 and cascade daughters TracksIU: two joins on one index target, and DPL binds the posTrack/negTrack/bachelor
  // indices to the last of them in a process signature. So in the signatures of the processes ...InTask PidTracks come
  // before DauTracks (DauMCTracks), which posTrack_as needs bound; the pions and kaons dereference no track index

  // Not filtered: the generated multiplicity of the pions selected in the task in MC, that of pion-track-producer
  using McCollisionsWithCent = soa::Join<aod::McCollisions, aod::McCentFT0Ms>;

  // Slice cache and Preslices for table slicing
  SliceCache cache;

  struct : PresliceGroup {
#define DEFINE_PRESLICE(PREF, TAB_PREF, COL_ID)                                              \
  Preslice<aod::TAB_PREF##CandidatesData> PREF##DataPerCollision = aod::COL_ID::collisionId; \
  Preslice<aod::TAB_PREF##CandidatesMcReco> PREF##McRecoPerCollision = aod::COL_ID::collisionId;

    // Trigger
    DEFINE_PRESLICE(phiCand, Phimeson, lf_selection_phi_candidate)

    // Associated Strangeness
    DEFINE_PRESLICE(k0s, K0sReduced, lf_selection_strange_reduced)
    DEFINE_PRESLICE(lambda, LambdaReduced, lf_selection_strange_reduced)
    DEFINE_PRESLICE(antiLambda, AntiLambdaReduced, lf_selection_strange_reduced)
    DEFINE_PRESLICE(xi, XiReduced, lf_selection_strange_reduced)
    DEFINE_PRESLICE(omega, OmegaReduced, lf_selection_strange_reduced)
#undef DEFINE_PRESLICE

    Preslice<aod::PionTracksData> pionTrackDataPerCollision = aod::lf_selection_pion_track::collisionId;
    Preslice<aod::PionTracksMcReco> pionTrackMcRecoPerCollision = aod::lf_selection_pion_track::collisionId;

    Preslice<aod::McParticles> mcPartPerMcCollision = aod::mcparticle::mcCollisionId;
    Preslice<aod::V0Datas> v0PerCollision = aod::v0data::collisionId;
    Preslice<aod::CascDatas> cascadePerCollision = aod::cascdata::collisionId;
    Preslice<aod::Tracks> trackPerCollision = aod::track::collisionId;
  } preslices;

  // Necessary service to retrieve efficiency maps from CCDB
  Service<ccdb::BasicCCDBManager> ccdb{};

  EffMapPtr effMapPhi;
  std::array<EffMapPtr, kAssocPartSize> effMapsAssoc{};
  std::array<bool, kAssocPartSize> isCorrelationTypeActive{}; // from activeCorrelationTypes, in init

  // The mass window of a strange species in each of its pT bins (binspT<X>); without windows every mass is kept
  struct MassWindows {
    std::vector<double> ptEdges;
    // The window the candidates are cut in, per pT bin: that of the current run
    std::vector<std::pair<float, float>> windows;
    // Its edges in the output, for the purity to be taken in the same window. Not used for the cut: they are profiles,
    // averaged over the runs and over the merged jobs
    std::shared_ptr<TProfile> low;
    std::shared_ptr<TProfile> high;
  };
  std::array<MassWindows, kPion> massWindows{};

  // Binning policy and axes for mixed event
  ConfigurableAxis axisVertexMixing{"axisVertexMixing", {10, -10.0f, 10.0f}, "Z vertex axis binning for mixing"};
  ConfigurableAxis axisCentralityMixing{"axisCentralityMixing", {VARIABLE_WIDTH, 0.0f, 1.0f, 5.0f, 10.0f, 15.0f, 20.0f, 30.0f, 40.0f, 50.0f, 70.0f, 100.0f}, "Multiplicity percentage binning for mixing"};

  using BinningTypeVertexCent = ColumnBinningPolicy<aod::collision::PosZ, aod::cent::CentFT0M>;
  BinningTypeVertexCent binningOnVertexAndCent{{axisVertexMixing, axisCentralityMixing}};

  static constexpr std::array<std::string_view, kPhiMassRegions> PhiMassRegionLabels{"Signal", "Sideband"};

  // Light structures to store only the necessary information for the correlation analysis at MCGen level
  struct MiniParticle {
    float pt{};
    float y{};
    float phi{};
  };

  using MiniAssocs = std::array<std::vector<MiniParticle>, kAssocPartSize>; // the associated particles of one event, by species

  // Buffer for the mixed event of the closure: for each multiplicity bin, the associated particles of the past events
  std::vector<std::deque<MiniAssocs>> eventBuffer;

  int mLastRunNumber{-1};

  void init(InitContext&)
  {
    isCorrelationTypeActive = activeByName(activeCorrelationTypes.value, std::array{kK0S, kLambda, kAntiLambda, kXi, kOmega, kPion}, "activeCorrelationTypes");

    // The phi and every associated species from one source in every process, the producers' tables (...FromProducer) or
    // the selection here (...InTask): both would count pairs twice, and with different cuts, and a mixed event with the
    // phi of one source and the same event with those of the other would not describe the same trigger. The closure,
    // which reads no candidates, is among them for the events with a phi
    const bool anyFromProducer = doprocessPhiAssocSEDataLikeFromProducer || doprocessPhiAssocSEMCWithPDGFromProducer || doprocessParticleEfficiencyFromProducer || doprocessMCGenClosureFromProducer ||
                                 doprocessPhiK0SMEDataLikeFromProducer || doprocessPhiK0SMEMCWithPDGFromProducer || doprocessPhiLambdaMEDataLikeFromProducer || doprocessPhiLambdaMEMCWithPDGFromProducer ||
                                 doprocessPhiAntiLambdaMEDataLikeFromProducer || doprocessPhiAntiLambdaMEMCWithPDGFromProducer || doprocessPhiXiMEDataLikeFromProducer || doprocessPhiXiMEMCWithPDGFromProducer ||
                                 doprocessPhiOmegaMEDataLikeFromProducer || doprocessPhiOmegaMEMCWithPDGFromProducer || doprocessPhiPionMEDataLikeFromProducer || doprocessPhiPionMEMCWithPDGFromProducer;
    const bool anyInTask = doprocessPhiAssocSEDataLikeInTask || doprocessPhiAssocSEMCWithPDGInTask || doprocessParticleEfficiencyInTask || doprocessMCGenClosureInTask ||
                           doprocessPhiAssocMEDataLikeInTask || doprocessPhiAssocMEMCWithPDGInTask;
    if (anyFromProducer && anyInTask) {
      LOG(fatal) << "Processes ...InTask, which select the phi and the associated particles here, and processes ...FromProducer, which read the producers' tables, are both on: switch one set off";
    }

    AxisSpec vertexZAxis = {100, -cutZVertex, cutZVertex, "vrtx_{Z} [cm]"};
    AxisSpec yAxis = {yConfigs.nBinsY, -yConfigs.cfgYAcceptance, yConfigs.cfgYAcceptance, "#it{y}"};
    AxisSpec deltayAxis = {yConfigs.nBinsDeltaY, -1.0f, 1.0f, "#Delta#it{y}"};
    AxisSpec deltaphiAxis = {72, -o2::constants::math::PIHalf, o2::constants::math::PIHalf * 3, "#Delta#varphi"};
    AxisSpec binnedmultAxis{std::vector<double>(binsMult), "centFT0M"};
    AxisSpec massPhiAxis = {200, 0.9f, 1.2f, "#it{M}_{inv} [GeV/#it{c}^{2}]"};
    AxisSpec binnedpTPhiAxis{std::vector<double>(binspTPhi), "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec binnedpTPhiAxisExt{std::vector<double>(binspTPhiExt), "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec massK0SAxis = {200, 0.45f, 0.55f, "#it{M}_{inv} [GeV/#it{c}^{2}]"};
    AxisSpec binnedpTK0SAxis{std::vector<double>(binspTK0S), "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec binnedpTK0SAxisExt{std::vector<double>(binspTK0SExt), "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec massLambdaAxis = {200, 1.1f, 1.13f, "#it{M}_{inv} [GeV/#it{c}^{2}]"};
    AxisSpec binnedpTLambdaAxis{std::vector<double>(binspTLambda), "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec binnedpTLambdaAxisExt{std::vector<double>(binspTLambdaExt), "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec massXiAxis = {200, 1.3f, 1.4f, "#it{M}_{inv} [GeV/#it{c}^{2}]"};
    AxisSpec binnedpTXiAxis{std::vector<double>(binspTXi), "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec binnedpTXiAxisExt{std::vector<double>(binspTXiExt), "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec binnedpTXiFeedDownAxis{std::vector<double>(binspTXiFeedDown), "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec massOmegaAxis = {200, 1.65f, 1.7f, "#it{M}_{inv} [GeV/#it{c}^{2}]"};
    AxisSpec binnedpTOmegaAxis{std::vector<double>(binspTOmega), "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec binnedpTOmegaAxisExt{std::vector<double>(binspTOmegaExt), "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec nSigmaPiAxis = {100, -10.0f, 10.0f, "N#sigma #pi"};
    AxisSpec binnedpTPiAxis{std::vector<double>(binspTPi), "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec binnedpTPiAxisExt{std::vector<double>(binspTPiExt), "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec pTBeyondMapAxis = {100, 0.0f, 50.0f, "#it{p}_{T} (GeV/#it{c})"}; // the binned pT axes end where these candidates begin

    // The candidates selected in the task, in h3<X>CandidatesMass, in the Lambda feed-down numerators and in the pions'
    // nSigma and DCA histograms: the axes of the producers' histograms
    AxisSpec binnedpTK0SCandidatesAxis{std::vector<double>(binspTK0SCandidatesMass), "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec binnedpTLambdaCandidatesAxis{std::vector<double>(binspTLambdaCandidatesMass), "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec binnedpTXiCandidatesAxis{std::vector<double>(binspTXiCandidatesMass), "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec binnedpTOmegaCandidatesAxis{std::vector<double>(binspTOmegaCandidatesMass), "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec binnedpTPiCandidatesAxis{std::vector<double>(binspTPiCandidates), "#it{p}_{T} (GeV/#it{c})"};

    std::array<AxisSpec, kAssocPartSize> massAxes = {massK0SAxis, massLambdaAxis, massLambdaAxis, massXiAxis, massOmegaAxis, nSigmaPiAxis};
    std::array<AxisSpec, kAssocPartSize> binnedpTAxes = {binnedpTK0SAxis, binnedpTLambdaAxis, binnedpTLambdaAxis, binnedpTXiAxis, binnedpTOmegaAxis, binnedpTPiAxis};
    std::array<AxisSpec, kAssocPartSize> binnedpTExtAxes = {binnedpTK0SAxisExt, binnedpTLambdaAxisExt, binnedpTLambdaAxisExt, binnedpTXiAxisExt, binnedpTOmegaAxisExt, binnedpTPiAxisExt};

    std::array<std::string, kAssocPartSize> assocTitles = {"K0Short", "Lambda", "AntiLambda", "Xi", "Omega", "Pion"};
    std::array<std::string, kAssocPartSize> dirNames = {"k0s", "lambda", "antilambda", "xi", "omega", "pi"};

    histos.add("phi/h3PhiData", "Invariant mass of Phi in Data", kTH3F, {binnedmultAxis, binnedpTPhiAxis, massPhiAxis}, true);

    // Entries dropped because an efficiency could not be computed (see computeWeight), in the coordinates of the
    // particle whose efficiency failed: SE counts phi candidates (each with all its pairs) and pairs lost to the
    // associated efficiency, ME the pairs lost to the associated efficiency (its phi are those of SE)
    histos.add("zeroEfficiency/SE/h3Phi", "Phi candidates dropped for zero Phi efficiency, SE", kTH3F, {binnedmultAxis, binnedpTPhiAxis, yAxis});

    // Entries dropped because the particle is at or beyond the last pT bin of its efficiency map (isPhiBeyondMap,
    // isAssocBeyondMap), counted as zeroEfficiency/ is
    histos.add("outOfMap/SE/h3Phi", "Phi candidates dropped beyond the Phi efficiency map, SE", kTH3F, {binnedmultAxis, pTBeyondMapAxis, yAxis});

    histos.add("phi/h4PhiMCReco", "Phi in MC Reco", kTHnSparseF, {vertexZAxis, binnedmultAxis, binnedpTPhiAxis, yAxis});
    histos.add("phi/h3PhiMCGen", "Phi in MC Gen", kTH3F, {binnedmultAxis, binnedpTPhiAxis, yAxis});
    histos.add("phi/h4PhiMCGenAssocReco", "Phi in MC Gen Assoc Reco", kTHnSparseF, {vertexZAxis, binnedmultAxis, binnedpTPhiAxis, yAxis});

    histos.add("phi/h3PhiMCClosureGen", "Phi in MC Gen for MC Closure Test", kTH3F, {binnedmultAxis, binnedpTPhiAxisExt, yAxis});

    for (size_t i = 0; i < kAssocPartSize; ++i) {
      std::string pName(AssocParticleLabels[i]);
      std::string pTitle = assocTitles[i];
      std::string dir = dirNames[i];

      if (i == kPion) {
        histos.add("phiPi/h6PhiPiTPCData", "Invariant mass of Phi vs nSigmaTPC of Pion in Data", kTHnSparseF, {binnedmultAxis, binnedpTPhiAxis, binnedpTAxes[i], deltayAxis, massPhiAxis, massAxes[i]}, true);
        histos.add("phiPi/h6PhiPiTPCDataME", "Invariant mass of Phi vs nSigmaTPC of Pion in Data ME", kTHnSparseF, {binnedmultAxis, binnedpTPhiAxis, binnedpTAxes[i], deltayAxis, massPhiAxis, massAxes[i]}, true);
        histos.add("phiPi/h6PhiPiTOFData", "Invariant mass of Phi vs nSigmaTOF of Pion in Data", kTHnSparseF, {binnedmultAxis, binnedpTPhiAxis, binnedpTAxes[i], deltayAxis, massPhiAxis, massAxes[i]}, true);
        histos.add("phiPi/h6PhiPiTOFDataME", "Invariant mass of Phi vs nSigmaTOF of Pion in Data ME", kTHnSparseF, {binnedmultAxis, binnedpTPhiAxis, binnedpTAxes[i], deltayAxis, massPhiAxis, massAxes[i]}, true);
      } else {
        histos.add(fmt::format("phi{}/h6Phi{}Data", pName, pName).c_str(), fmt::format("Invariant mass of Phi vs Invariant mass of {} in Data", pTitle).c_str(), kTHnSparseF, {binnedmultAxis, binnedpTPhiAxis, binnedpTAxes[i], deltayAxis, massPhiAxis, massAxes[i]}, true);
        histos.add(fmt::format("phi{}/h6Phi{}DataME", pName, pName).c_str(), fmt::format("Invariant mass of Phi vs Invariant mass of {} in Data ME", pTitle).c_str(), kTHnSparseF, {binnedmultAxis, binnedpTPhiAxis, binnedpTAxes[i], deltayAxis, massPhiAxis, massAxes[i]}, true);

        // The edges of the mass window the pairs are counted in, filled by setMassWindows; empty without the cut
        massWindows[i].low = histos.add<TProfile>(fmt::format("phi{}/p{}MassWindowLow", pName, pName).c_str(), fmt::format("Low edge of the mass window of {}", pTitle).c_str(), kTProfile, {binnedpTAxes[i]});
        massWindows[i].high = histos.add<TProfile>(fmt::format("phi{}/p{}MassWindowHigh", pName, pName).c_str(), fmt::format("High edge of the mass window of {}", pTitle).c_str(), kTProfile, {binnedpTAxes[i]});
      }

      for (const auto& label : PhiMassRegionLabels) {
        histos.add(fmt::format("phi{}/h5Phi{}Data{}", pName, pName, label).c_str(), fmt::format("Deltay vs deltaphi for Phi and {} in Data", pTitle).c_str(), kTHnSparseF, {binnedmultAxis, binnedpTPhiAxis, binnedpTAxes[i], deltayAxis, deltaphiAxis}, true);
        histos.add(fmt::format("phi{}/h5Phi{}DataME{}", pName, pName, label).c_str(), fmt::format("Deltay vs deltaphi for Phi and {} in Data ME", pTitle).c_str(), kTHnSparseF, {binnedmultAxis, binnedpTPhiAxis, binnedpTAxes[i], deltayAxis, deltaphiAxis}, true);
      }

      histos.add(fmt::format("zeroEfficiency/SE/h3{}", pName).c_str(), fmt::format("Phi-{} pairs dropped for zero {} efficiency, SE", pTitle, pTitle).c_str(), kTH3F, {binnedmultAxis, binnedpTAxes[i], yAxis});
      histos.add(fmt::format("zeroEfficiency/ME/h3{}", pName).c_str(), fmt::format("Phi-{} pairs dropped for zero {} efficiency, ME", pTitle, pTitle).c_str(), kTH3F, {binnedmultAxis, binnedpTAxes[i], yAxis});
      histos.add(fmt::format("outOfMap/SE/h3{}", pName).c_str(), fmt::format("Phi-{} pairs dropped beyond the {} efficiency map, SE", pTitle, pTitle).c_str(), kTH3F, {binnedmultAxis, pTBeyondMapAxis, yAxis});
      histos.add(fmt::format("outOfMap/ME/h3{}", pName).c_str(), fmt::format("Phi-{} pairs dropped beyond the {} efficiency map, ME", pTitle, pTitle).c_str(), kTH3F, {binnedmultAxis, pTBeyondMapAxis, yAxis});

      // h4<X>MCReco is cut in the signal region (mass window, pion nSigma window) only if select<X>InSigRegion is on,
      // as the pairs are (isAssocValid). With selectPionInSigRegion off, the pions' is the efficiency without the
      // window, whose own efficiency is then taken from the producer's nSigma histograms (MC) or from the data fits
      histos.add(fmt::format("{}/h4{}MCReco", dir, pName).c_str(), fmt::format("{} in MC Reco", pTitle).c_str(), kTHnSparseF, {vertexZAxis, binnedmultAxis, binnedpTAxes[i], yAxis});
      histos.add(fmt::format("{}/h3{}MCGen", dir, pName).c_str(), fmt::format("{} in MC Gen", pTitle).c_str(), kTH3F, {binnedmultAxis, binnedpTAxes[i], yAxis});
      histos.add(fmt::format("{}/h4{}MCGenAssocReco", dir, pName).c_str(), fmt::format("{} in MC Gen Assoc Reco", pTitle).c_str(), kTHnSparseF, {vertexZAxis, binnedmultAxis, binnedpTAxes[i], yAxis});

      histos.add(fmt::format("phi{}/h5Phi{}ClosureMCGen", pName, pName).c_str(), fmt::format("Deltay vs deltaphi for Phi and {} in MCGen", pTitle).c_str(), kTHnSparseF, {binnedmultAxis, binnedpTPhiAxisExt, binnedpTExtAxes[i], deltayAxis, deltaphiAxis});
      histos.add(fmt::format("phi{}/h5Phi{}ClosureMCGenME", pName, pName).c_str(), fmt::format("Deltay vs deltaphi for Phi and {} in MCGen ME", pTitle).c_str(), kTHnSparseF, {binnedmultAxis, binnedpTPhiAxisExt, binnedpTExtAxes[i], deltayAxis, deltaphiAxis});
    }

    // Denominators of the Lambda feed-down matrix, whose numerators are filled by phi-strange-correlator with the same
    // Xi binning, or here in the processes ...InTask: the primary Xi of the generated events with a reconstructed
    // collision, as h4XiMCGenAssocReco, but without minPtXi, since Xi below the first Lambda bin feed it. With
    // eventSelectionType 1 they count the events with a phi only, while the producer's numerators count every selected
    // event: the two divide each other only with eventSelectionType 0, or with the numerators filled here
    histos.add("xi/h2XiMinusMCGenAssocRecoFeedDown", "#Xi^{-} in MC Gen Assoc Reco, feed-down binning", kTH2F, {binnedmultAxis, binnedpTXiFeedDownAxis});
    histos.add("xi/h2XiPlusMCGenAssocRecoFeedDown", "#bar{#Xi}^{+} in MC Gen Assoc Reco, feed-down binning", kTH2F, {binnedmultAxis, binnedpTXiFeedDownAxis});

    // The histograms of the candidates selected in the task, those of the producers with the cuts of this task, so that
    // each subwagon carries its own. With eventSelectionType 1 they are filled in the events with a phi only, those of
    // the producers in every selected event
    if (doprocessPhiAssocSEDataLikeInTask) {
      addCandidatesMassHisto<kK0S>(histos, "k0s/", binnedmultAxis, binnedpTK0SCandidatesAxis);
      addCandidatesMassHisto<kLambda>(histos, "lambda/", binnedmultAxis, binnedpTLambdaCandidatesAxis);
      addCandidatesMassHisto<kAntiLambda>(histos, "antilambda/", binnedmultAxis, binnedpTLambdaCandidatesAxis);
      addCandidatesMassHisto<kXi>(histos, "xi/", binnedmultAxis, binnedpTXiCandidatesAxis);
      addCandidatesMassHisto<kOmega>(histos, "omega/", binnedmultAxis, binnedpTOmegaCandidatesAxis);
    }

    // The nSigma and DCA histograms of the pions selected in the task, those of pion-track-producer, in pi/
    if (doprocessPhiAssocSEDataLikeInTask || doprocessPhiAssocSEMCWithPDGInTask) {
      addPionSelectionHistos(histos, "pi/", binnedmultAxis, binnedpTPiCandidatesAxis);
    }

    // The numerators of the Lambda feed-down matrix with the Lambda selected in the task, those of
    // v0-reduced-cand-producer: (MC pT of the reconstructed Lambda, pT of the mother Xi), with the denominators' Xi
    // binning
    if (doprocessPhiAssocSEMCWithPDGInTask) {
      addFeedDownXiHistos<kLambda>(histos, "lambda/", binnedpTLambdaCandidatesAxis, binnedpTXiFeedDownAxis);
      addFeedDownXiHistos<kAntiLambda>(histos, "antilambda/", binnedpTLambdaCandidatesAxis, binnedpTXiFeedDownAxis);
    }

    histos.add("event/hRecoMCMultiplicityPercent", "RecoMC Multiplicity Percentile", kTH1F, {binnedmultAxis});
    histos.add("event/h2RecoMCVertexZvsMult", "RecoMC Vertex Z vs Multiplicity Percentile", kTH2F, {vertexZAxis, binnedmultAxis});
    histos.add("event/hSplitVertexZ", "Split in z-vtx", kTH1F, {{100, -5.0f, 5.0f}});
    histos.add("event/hGenMCMultiplicityPercent", "Generated MC Multiplicity Percentile", kTH1F, {binnedmultAxis});
    histos.add("event/hGenMCAssocRecoMultiplicityPercent", "Generated MC associated Multiplicity Percentile", kTH1F, {binnedmultAxis});
    histos.add("event/h2GenMCAssocRecoVertexZvsMult", "Generated MC associated reco Vertex Z vs multiplicity", kTH2F, {vertexZAxis, binnedmultAxis});

    const bool massWindowsFromPeak = massWindowConfigs.nMassWidths > 0;

    if (efficiencyConfigs.applyEfficiency || massWindowsFromPeak) {
      ccdb->setURL(ccdbUrl);
      ccdb->setCaching(true);
      ccdb->setLocalObjectValidityChecking();
      ccdb->setFatalWhenNull(false);
    }

    // Load efficiency maps from CCDB
    if (efficiencyConfigs.applyEfficiency && !efficiencyConfigs.perPeriodEfficiency) {
      loadEfficiencyMaps();
    }

    initMassWindows(massWindowsFromPeak);

    eventBuffer.resize(binsMult->size() - 1);
  }

  // The fixed windows are set here, those around the peak by loadPeakMassWindows, which needs a run: only for the
  // active species, so that the map of one that is off is not asked for
  void initMassWindows(bool fromPeak)
  {
    if (massWindowConfigs.nMassWidths < 0) {
      LOG(fatal) << "nMassWidths is " << massWindowConfigs.nMassWidths.value << ": set 0 for the fixed mass windows, or a positive number of widths";
    }
    if (fromPeak && massWindowConfigs.ccdbMassPeakPath.value.empty()) {
      LOG(fatal) << "nMassWidths is " << massWindowConfigs.nMassWidths.value << " and ccdbMassPeakPath is empty: set the CCDB path of the mass peak maps";
    }

    const std::array<bool, kPion> selectInSigRegion = {k0sConfigs.selectK0sInSigRegion, lambdaConfigs.selectLambdaInSigRegion, lambdaConfigs.selectLambdaInSigRegion, xiConfigs.selectXiInSigRegion, omegaConfigs.selectOmegaInSigRegion};
    const std::array<std::pair<float, float>, kPion> fixedWindows = {k0sConfigs.rangeMK0sSignal, lambdaConfigs.rangeMLambdaSignal, lambdaConfigs.rangeMLambdaSignal, xiConfigs.rangeMXiSignal, omegaConfigs.rangeMOmegaSignal};
    const std::array<std::vector<double>, kPion> ptEdges = {binspTK0S, binspTLambda, binspTLambda, binspTXi, binspTOmega};

    for (size_t i = 0; i < kPion; ++i) {
      if (analysisMode != kDeltaYvsDeltaPhi || !selectInSigRegion[i] || (fromPeak && !isCorrelationTypeActive[i])) {
        continue;
      }
      // The width of the map is that of the peak in data, and the efficiency is defined without a mass window
      if (fromPeak && (doprocessParticleEfficiencyFromProducer || doprocessParticleEfficiencyInTask)) {
        LOG(fatal) << "nMassWidths > 0 with the efficiency process on: the " << AssocParticleLabels[i] << " of the efficiency are not cut in mass, switch its select<X>InSigRegion off";
      }

      MassWindows& species = massWindows[i];
      species.ptEdges = ptEdges[i];
      if (!fromPeak) {
        // The same window in every pT bin: isAssocValid always takes that of the bin, whether fixed or around the peak
        setMassWindows(species, std::vector(species.ptEdges.size() - 1, fixedWindows[i]));
      }
    }
  }

  // The windows of a species from now on, their edges written in the output
  void setMassWindows(MassWindows& species, std::vector<std::pair<float, float>> windows)
  {
    for (size_t ptBin = 0; ptBin < windows.size(); ++ptBin) {
      const double pt = 0.5 * (species.ptEdges[ptBin] + species.ptEdges[ptBin + 1]);
      species.low->Fill(pt, windows[ptBin].first);
      species.high->Fill(pt, windows[ptBin].second);
    }
    species.windows = std::move(windows);
  }

  // The windows of a species around its peak, in the pT bins of the task, from the map valid for the run. A map that is
  // missing, in other pT bins or with a bin without a peak stops the run: with a default in its place the pairs would be
  // counted in a window nobody chose
  std::vector<std::pair<float, float>> fetchPeakMassWindowsFromCCDB(const std::vector<double>& ptEdges, std::string_view particleName, int runNumber)
  {
    constexpr int CentreBin = 1; // on the y axis of the map
    constexpr int WidthBin = 2;
    constexpr double EdgeTolerance = 1e-6;

    const std::string path = fmt::format("{}{}", massWindowConfigs.ccdbMassPeakPath.value, particleName);
    const auto* map = dynamic_cast<const TH2*>(ccdb->getForRun<TH1>(path, runNumber));
    if (!map) {
      LOG(fatal) << "Could not load the mass peak map '" << path << "' (a TH2) from CCDB for run " << runNumber;
    }

    const int nPtBins = static_cast<int>(ptEdges.size()) - 1;
    bool sameBinning = map->GetNbinsX() == nPtBins && map->GetNbinsY() == WidthBin;
    for (int edge = 0; sameBinning && edge <= nPtBins; ++edge) {
      sameBinning = std::abs(map->GetXaxis()->GetBinUpEdge(edge) - ptEdges[edge]) < EdgeTolerance;
    }
    if (!sameBinning) {
      LOG(fatal) << "The mass peak map '" << path << "' for run " << runNumber << " is not in the pT bins of " << particleName << " in this task x {centre, width}";
    }

    std::vector<std::pair<float, float>> windows;
    for (int bin = 1; bin <= nPtBins; ++bin) {
      const double centre = map->GetBinContent(bin, CentreBin);
      const double width = map->GetBinContent(bin, WidthBin);
      if (!(centre > 0.0) || !(width > 0.0) || !std::isfinite(centre) || !std::isfinite(width)) {
        LOG(fatal) << "The mass peak map '" << path << "' for run " << runNumber << " has no peak in pT bin " << bin << ": centre " << centre << ", width " << width;
      }
      const double halfWindow = massWindowConfigs.nMassWidths * width;
      windows.emplace_back(centre - halfWindow, centre + halfWindow);
    }
    return windows;
  }

  void loadPeakMassWindows(int runNumber)
  {
    for (size_t i = 0; i < kPion; ++i) {
      if (!massWindows[i].ptEdges.empty()) { // cut in mass
        setMassWindows(massWindows[i], fetchPeakMassWindowsFromCCDB(massWindows[i].ptEdges, AssocParticleLabels[i], runNumber));
      }
    }
    LOG(info) << "Mass windows of " << massWindowConfigs.nMassWidths.value << " widths loaded from CCDB for run " << runNumber;
  }

  void fetchSingleEfficiencyMapFromCCDB(EffMapPtr& effMap, std::string_view particleName, std::optional<int> runNumber = std::nullopt)
  {
    std::string path = fmt::format("{}{}", ccdbEfficiencyPath.value, particleName);

    // Fetch once as TH1, the common base, and dispatch on the actual type: the CCDB cache is keyed by path only and
    // hands back whatever it holds cast to the requested type, so asking the same path as TH3D and then as TH2D
    // would return a TH2 as a non-null TH3 on a cache hit
    const TH1* map = runNumber ? ccdb->getForRun<TH1>(path, *runNumber) : ccdb->get<TH1>(path);

    if (const auto* map3D = dynamic_cast<const TH3*>(map)) {
      effMap = map3D;
      LOG(debug) << "Efficiency map (TH3) for " << particleName << " loaded from CCDB";
      return;
    }

    if (const auto* map2D = dynamic_cast<const TH2*>(map)) {
      effMap = map2D;
      LOG(debug) << "Efficiency map (TH2) for " << particleName << " loaded from CCDB";
      return;
    }

    std::string runSuffix = runNumber ? fmt::format(" for run {}", *runNumber) : "";
    LOG(fatal) << "Could not load efficiency map (neither TH3 nor TH2) for " << particleName << " from CCDB" << runSuffix << "!";
  }

  void loadEfficiencyMaps(std::optional<int> runNumber = std::nullopt)
  {
    // Load the Trigger (Phi) map if requested by analysis method
    if (efficiencyConfigs.applyPhiEfficiency) {
      fetchSingleEfficiencyMapFromCCDB(effMapPhi, "Phi", runNumber);
    }

    // Only load the associated maps that are explicitly enabled
    for (size_t i = 0; i < kAssocPartSize; ++i) {
      if (isCorrelationTypeActive[i]) {
        fetchSingleEfficiencyMapFromCCDB(effMapsAssoc[i], AssocParticleLabels[i], runNumber);
      }
    }

    if (runNumber) {
      LOG(info) << "Efficiency maps successfully updated from CCDB for run " << *runNumber;
    } else {
      LOG(info) << "Global efficiency maps successfully loaded from CCDB";
    }
  }

  // Weight of an entry: the inverse of the product of the efficiencies of the maps it reads. Only the weight goes into
  // the histograms, whose Sumw2 then gives the statistical variance, sum of w^2. The uncertainty of the maps is not
  // added per entry: it is the same for every entry reading a map bin, so it adds linearly within the bin, which a
  // per-entry sum in quadrature underestimates by sqrt(N); it is propagated offline.
  //
  // Empty when an efficiency cannot be computed: a map bin without reconstructed MC, or a candidate outside the map,
  // reads 0, and interpolation near such bins can give a non-positive or non-finite value. Such an entry is dropped and
  // counted (zeroEfficiency/), as the candidates beyond the last pT bin of the maps are (outOfMap/): a weight of 1
  // instead would mix corrected and uncorrected entries in one bin
  template <typename... BoundEffMaps>
  std::optional<float> computeWeight(const BoundEffMaps&... boundEffMaps)
  {
    if (!efficiencyConfigs.applyEfficiency) {
      return 1.0f;
    }

    float effTot = 1.0f;

    auto processMap = [&](const auto& boundMap) {
      const float eff = efficiencyConfigs.useEffInterpolation ? boundMap.interpolateEfficiency() : boundMap.getBinEfficiency();
      if (!(eff > 0.0f) || !std::isfinite(eff)) {
        return false;
      }
      effTot *= eff;
      return true;
    };

    if (!(processMap(boundEffMaps) && ...)) { // Fold expression, stops at the first efficiency that cannot be computed
      return std::nullopt;
    }

    return 1.0f / effTot;
  }

  template <AssocPartType PartType>
  std::optional<float> computePhiAssocWeight(float multiplicity, const auto& phiCand, const auto& assocCand)
  {
    return computeWeight(BoundEfficiencyMap(effMapPhi, multiplicity, phiCand.pt(), phiCand.y()),
                         BoundEfficiencyMap(effMapsAssoc[PartType], multiplicity, assocCand.pt(), assocCand.y()));
  }

  float getDeltaPhi(float phiTrigger, float phiAssociated)
  {
    return RecoDecay::constrainAngle(phiTrigger - phiAssociated, -o2::constants::math::PIHalf);
  }

  int getCentBin(float multiplicity)
  {
    if (multiplicity < binsMult->front() || multiplicity >= binsMult->back()) {
      return -1;
    }

    auto it = std::upper_bound(binsMult->begin(), binsMult->end(), multiplicity);
    return std::distance(binsMult->begin(), it) - 1;
  }

  template <AssocPartType PartType>
  auto getProducerPreslice()
  {
    if constexpr (PartType == kK0S) {
      return preslices.k0sMcRecoPerCollision;
    } else if constexpr (PartType == kLambda) {
      return preslices.lambdaMcRecoPerCollision;
    } else if constexpr (PartType == kAntiLambda) {
      return preslices.antiLambdaMcRecoPerCollision;
    } else if constexpr (PartType == kXi) {
      return preslices.xiMcRecoPerCollision;
    } else if constexpr (PartType == kOmega) {
      return preslices.omegaMcRecoPerCollision;
    } else if constexpr (PartType == kPion) {
      return preslices.pionTrackMcRecoPerCollision;
    } else {
      static_assert(PartType == kK0S || PartType == kLambda || PartType == kAntiLambda ||
                      PartType == kXi || PartType == kOmega || PartType == kPion,
                    "Unsupported particle type in getProducerPreslice");
      return preslices.k0sMcRecoPerCollision;
    }
  }

  template <AssocPartType PartType>
  float getMinGenPt() const
  {
    if constexpr (PartType == kK0S) {
      return minPtMcGenConfigs.minPtK0S.value;
    } else if constexpr (PartType == kLambda || PartType == kAntiLambda) {
      return minPtMcGenConfigs.minPtLambda.value;
    } else if constexpr (PartType == kXi) {
      return minPtMcGenConfigs.minPtXi.value;
    } else if constexpr (PartType == kOmega) {
      return minPtMcGenConfigs.minPtOmega.value;
    } else if constexpr (PartType == kPion) {
      return minPtMcGenConfigs.minPtPion.value;
    } else {
      static_assert(PartType == kK0S || PartType == kLambda || PartType == kAntiLambda ||
                      PartType == kXi || PartType == kOmega || PartType == kPion,
                    "Unsupported particle type in getMinGenPt");
      return 0.f;
    }
  }

  // A candidate at or beyond the last pT bin of its efficiency map has no efficiency to read: with the efficiencies
  // applied it is dropped, and counted in outOfMap/
  bool isPhiBeyondMap(float pt)
  {
    return efficiencyConfigs.applyEfficiency && efficiencyConfigs.applyPhiEfficiency && pt >= binspTPhi.value.back();
  }

  template <AssocPartType PartType>
  bool isAssocBeyondMap(float pt)
  {
    if (!efficiencyConfigs.applyEfficiency) {
      return false;
    }
    if constexpr (PartType == kK0S) {
      return pt >= binspTK0S.value.back();
    } else if constexpr (PartType == kLambda || PartType == kAntiLambda) {
      return pt >= binspTLambda.value.back();
    } else if constexpr (PartType == kXi) {
      return pt >= binspTXi.value.back();
    } else if constexpr (PartType == kOmega) {
      return pt >= binspTOmega.value.back();
    } else {
      static_assert(PartType == kPion, "Unsupported particle type in isAssocBeyondMap");
      return pt >= binspTPi.value.back();
    }
  }

  // The signal-region selection (mass or nSigma window) of an associated candidate, for the pairs and for the MC
  // reconstructed of the efficiency alike; the pT range of the efficiency maps is checked apart (isAssocBeyondMap), only
  // where an efficiency is applied
  template <AssocPartType PartType, typename TAssoc>
  bool isAssocValid(TAssoc const& assoc)
  {
    if constexpr (PartType == kPion) {
      const bool applyNSigmaCut = (analysisMode == kDeltaYvsDeltaPhi) && pionConfigs.selectPionInSigRegion;
      return !applyNSigmaCut || assoc.inNSigmaRegion(pionConfigs.pidTPCMax, pionConfigs.pidTOFMax);
    } else {
      static_assert(PartType < kPion, "Unsupported particle type in isAssocValid");
      const MassWindows& species = massWindows[PartType];
      if (species.windows.empty()) {
        return true;
      }
      // Searched among the inner edges only, so that a pT outside the bins takes the window of the nearest one
      const auto firstInnerEdge = species.ptEdges.begin() + 1;
      const auto lastEdge = species.ptEdges.end() - 1; // the end of the search, not in it
      const auto ptBin = std::distance(firstInnerEdge, std::upper_bound(firstInnerEdge, lastEdge, assoc.pt()));
      const auto& [minMass, maxMass] = species.windows[ptBin];
      return assoc.inMassRegion(minMass, maxMass);
    }
  }

  template <AssocPartType PartType>
  bool isGenSpeciesValid(const auto& mcParticle, bool allowBypass) const
  {
    return mcParticle.isPhysicalPrimary() && (allowBypass || mcParticle.pt() >= getMinGenPt<PartType>());
  }

  template <AssocPartType PartType, bool IsME, typename TPhiCand, typename TAssoc>
  void fillPhiAssocCorrelation(TPhiCand const& phiCand, TAssoc const& assoc, float multiplicity, float weight)
  {
    const std::array<std::pair<float, float>, kPhiMassRegions> phiMassRegions = {phiConfigs.rangeMPhiSignal, phiConfigs.rangeMPhiSideband};

    float deltaY = phiCand.y() - assoc.y();
    float deltaPhi = getDeltaPhi(phiCand.phi(), assoc.phi());

    if (analysisMode == kMassvsMass) {

#define FILL_MASS_CASE(PART_ENUM, PART_STR)                                                                                                         \
  if constexpr (PartType == PART_ENUM) {                                                                                                            \
    if constexpr (IsME) {                                                                                                                           \
      histos.fill(HIST("phi" PART_STR "/h6Phi" PART_STR "DataME"), multiplicity, phiCand.pt(), assoc.pt(), deltaY, phiCand.m(), assoc.m(), weight); \
    } else {                                                                                                                                        \
      histos.fill(HIST("phi" PART_STR "/h6Phi" PART_STR "Data"), multiplicity, phiCand.pt(), assoc.pt(), deltaY, phiCand.m(), assoc.m(), weight);   \
    }                                                                                                                                               \
  }

      FILL_MASS_CASE(kK0S, "K0S");
      FILL_MASS_CASE(kLambda, "Lambda");
      FILL_MASS_CASE(kAntiLambda, "AntiLambda");
      FILL_MASS_CASE(kXi, "Xi");
      FILL_MASS_CASE(kOmega, "Omega");
      if constexpr (PartType == kPion) {
        if constexpr (IsME) {
          histos.fill(HIST("phiPi/h6PhiPiTPCDataME"), multiplicity, phiCand.pt(), assoc.pt(), deltaY, phiCand.m(), assoc.nSigmaTPC(), weight);
          histos.fill(HIST("phiPi/h6PhiPiTOFDataME"), multiplicity, phiCand.pt(), assoc.pt(), deltaY, phiCand.m(), assoc.nSigmaTOF(), weight);
        } else {
          histos.fill(HIST("phiPi/h6PhiPiTPCData"), multiplicity, phiCand.pt(), assoc.pt(), deltaY, phiCand.m(), assoc.nSigmaTPC(), weight);
          histos.fill(HIST("phiPi/h6PhiPiTOFData"), multiplicity, phiCand.pt(), assoc.pt(), deltaY, phiCand.m(), assoc.nSigmaTOF(), weight);
        }
      }
#undef FILL_MASS_CASE

    } else if (analysisMode == kDeltaYvsDeltaPhi) {
      std::function<void()> fillSignal;
      std::function<void()> fillSideband;

#define FILL_DYDP_CASE(PART_ENUM, PART_STR)                                                                                                                             \
  if constexpr (PartType == PART_ENUM) {                                                                                                                                \
    if constexpr (IsME) {                                                                                                                                               \
      fillSignal = [&]() { histos.fill(HIST("phi" PART_STR "/h5Phi" PART_STR "DataMESignal"), multiplicity, phiCand.pt(), assoc.pt(), deltaY, deltaPhi, weight); };     \
      fillSideband = [&]() { histos.fill(HIST("phi" PART_STR "/h5Phi" PART_STR "DataMESideband"), multiplicity, phiCand.pt(), assoc.pt(), deltaY, deltaPhi, weight); }; \
    } else {                                                                                                                                                            \
      fillSignal = [&]() { histos.fill(HIST("phi" PART_STR "/h5Phi" PART_STR "DataSignal"), multiplicity, phiCand.pt(), assoc.pt(), deltaY, deltaPhi, weight); };       \
      fillSideband = [&]() { histos.fill(HIST("phi" PART_STR "/h5Phi" PART_STR "DataSideband"), multiplicity, phiCand.pt(), assoc.pt(), deltaY, deltaPhi, weight); };   \
    }                                                                                                                                                                   \
  }

      FILL_DYDP_CASE(kK0S, "K0S");
      FILL_DYDP_CASE(kLambda, "Lambda");
      FILL_DYDP_CASE(kAntiLambda, "AntiLambda");
      FILL_DYDP_CASE(kXi, "Xi");
      FILL_DYDP_CASE(kOmega, "Omega");
      FILL_DYDP_CASE(kPion, "Pi");
#undef FILL_DYDP_CASE

      static_for<0, kPhiMassRegions - 1>([&](auto i_idx) {
        constexpr unsigned int Idx = i_idx.value;
        const auto& [minMassPhi, maxMassPhi] = phiMassRegions[Idx];
        if (!phiCand.inMassRegion(minMassPhi, maxMassPhi)) {
          return;
        }
        if constexpr (Idx == kSignalRegion) {
          fillSignal();
        } else {
          fillSideband();
        }
      });
    }
  }

  // The group of cuts of the family of a species, V0s or cascades
  template <AssocPartType PartType>
  auto const& selectionOptsOf() const
  {
    if constexpr (PartType == kXi || PartType == kOmega) {
      return cascadeSelectionOpts;
    } else {
      return v0SelectionOpts;
    }
  }

  // The candidates of species PartType of one collision selected in the task, none if the species is not active.
  // onMcMatched as in selectStrangeAssocs, in MC
  template <bool IsMC, AssocPartType PartType, typename TCollision, typename TCands, typename TMcParticles = NoMcParticles, typename TOnMcMatched = IgnoreMcMatched>
  std::vector<SelectedCandidate> selectInTask(TCollision const& collision, TCands const& cands,
                                              TMcParticles const& mcParticles = {}, TOnMcMatched onMcMatched = {})
  {
    if (!isCorrelationTypeActive[PartType]) {
      return {};
    }
    return selectStrangeAssocs<IsMC, PartType>(collision, cands, selectionOptsOf<PartType>(), mcParticles, onMcMatched);
  }

  // The pions of one collision selected in the task, none if the pions are not active. pionHistos fills the nSigma and
  // DCA histograms in pi/, in the same event only
  template <bool IsMC, typename TTracks, typename TMcParticles = NoMcParticles, typename TPionHistos = NoPionSelectionHistos>
  std::vector<SelectedPion> selectPionsInTask(TTracks const& tracks, TMcParticles const& mcParticles = {}, TPionHistos const& pionHistos = {})
  {
    if (!isCorrelationTypeActive[kPion]) {
      return {};
    }
    return selectPions<IsMC>(tracks, pionSelectionOpts, mcParticles, pionHistos);
  }

  // The associated candidates of one collision selected in the task
  struct SelectedAssocs {
    std::array<std::vector<SelectedCandidate>, kPion> strange; // indexed by kK0S ... kOmega
    std::vector<SelectedPion> pions;
  };

  // The active species of one collision selected from its V0s, cascades and tracks. FillCandHistos also fills the
  // histograms of the selected candidates, once per collision, so in the same event only: the mass spectra in data, the
  // numerators of the Lambda feed-down in MC, the nSigma and DCA ones of the pions in both
  template <bool IsMC, bool FillCandHistos, typename TCollision, typename TV0s, typename TCascades, typename TTracks, typename TMcParticles = NoMcParticles>
  SelectedAssocs selectAssocsInTask(TCollision const& collision, TV0s const& v0s, TCascades const& cascades, TTracks const& tracks,
                                    TMcParticles const& mcParticles = {})
  {
    SelectedAssocs assocs;

    const auto selectSpecies = [&]<AssocPartType PartType>(auto const& cands, [[maybe_unused]] auto dir) {
      if constexpr (FillCandHistos) {
        if constexpr (IsMC) {
          if constexpr (PartType == kLambda || PartType == kAntiLambda) {
            assocs.strange[PartType] = selectInTask<true, PartType>(collision, cands, mcParticles, fillFeedDownXi<PartType>(histos, dir, mcParticles));
          } else {
            assocs.strange[PartType] = selectInTask<true, PartType>(collision, cands, mcParticles);
          }
        } else {
          assocs.strange[PartType] = selectInTask<false, PartType>(collision, cands);
          for (const auto& cand : assocs.strange[PartType]) {
            fillCandidatesMass<PartType>(histos, dir, collision.centFT0M(), cand);
          }
        }
      } else {
        assocs.strange[PartType] = selectInTask<IsMC, PartType>(collision, cands, mcParticles);
      }
    }; // NOLINT(readability/braces)
    selectSpecies.template operator()<kK0S>(v0s, HIST("k0s/"));
    selectSpecies.template operator()<kLambda>(v0s, HIST("lambda/"));
    selectSpecies.template operator()<kAntiLambda>(v0s, HIST("antilambda/"));
    selectSpecies.template operator()<kXi>(cascades, HIST("xi/"));
    selectSpecies.template operator()<kOmega>(cascades, HIST("omega/"));

    if constexpr (FillCandHistos) {
      // In MC in the generated multiplicity, as pion-track-producer: a collision passing the event selection has an MC
      // collision
      float multiplicity{};
      if constexpr (IsMC) {
        multiplicity = collision.template mcCollision_as<McCollisionsWithCent>().centFT0M();
      } else {
        multiplicity = collision.centFT0M();
      }
      assocs.pions = selectPionsInTask<IsMC>(tracks, mcParticles, makePionSelectionHistos(histos, HIST("pi/"), multiplicity));
    } else {
      assocs.pions = selectPionsInTask<IsMC>(tracks, mcParticles);
    }
    return assocs;
  }

  // eventSelectionType 1 keeps the events with a phi: those event-selection-producer marked from the phi of
  // phi-meson-cand-producer, or, in the processes ...InTask, those whose phi selected here pass eventWithPhiOpts (in MC
  // too the reconstructed pairs, as the producers decide it). eventSelectionType 0 keeps every event of the filter. The
  // standard event selection (sel8, or TVX and the frame borders in MC, vertex z, INEL>0, RCT) is for now made only by
  // event-selection-producer, for the processes ...InTask too: collisionFilter reads its result
  template <typename TCollision>
  bool isEventKeptFromProducer(TCollision const& collision) const
  {
    return eventSelectionType.value == 0 || collision.selectionLevel() == static_cast<uint8_t>(aod::lf_selection_event::kDefaultWithPhi);
  }

  // The three below decide it in the processes ...InTask. In data from the phi candidates of the event, already
  // selected because they are its triggers too
  template <typename TPhis>
  bool isEventKeptInTaskData(TPhis const& phis) const
  {
    return eventSelectionType.value == 0 || isEventWithPhi(phis, eventWithPhiOpts);
  }

  // In MC the triggers are the true phi only, while a reconstructed event is decided as in data, by every K+K- pair:
  // they are selected here from its tracks, only if eventSelectionType asks for them
  template <typename TTracks>
  bool isEventKeptInTaskMCReco(TTracks const& tracksOfCollision) const
  {
    return eventSelectionType.value == 0 || isEventWithPhi(selectPhis<false>(tracksOfCollision, phiSelectionOpts), eventWithPhiOpts);
  }

  // A generated event is decided by its generated phi
  template <typename TMcParticles>
  bool isEventKeptInTaskMCGen(TMcParticles const& mcParticlesOfCollision) const
  {
    return eventSelectionType.value == 0 || isEventWithPhi(selectGenPhis(mcParticlesOfCollision, phiSelectionOpts), eventWithPhiOpts);
  }

  template <AssocPartType PartType, bool IsME, typename TPhiCand, typename TAssoc>
  void processOneAssocPair(TPhiCand const& phiCand, TAssoc const& assoc, float multiplicity)
  {
    if (isAssocBeyondMap<PartType>(assoc.pt())) {
      if constexpr (IsME) {
        histos.fill(HIST("outOfMap/ME/h3") + HIST(AssocParticleLabels[PartType]), multiplicity, assoc.pt(), assoc.y());
      } else {
        histos.fill(HIST("outOfMap/SE/h3") + HIST(AssocParticleLabels[PartType]), multiplicity, assoc.pt(), assoc.y());
      }
      return;
    }

    if (!isAssocValid<PartType>(assoc)) {
      return;
    }

    // The callers have already checked the phi efficiency, so a weight that cannot be computed here comes from the
    // associated one
    const auto weight = computePhiAssocWeight<PartType>(multiplicity, phiCand, assoc);
    if (!weight) {
      if constexpr (IsME) {
        histos.fill(HIST("zeroEfficiency/ME/h3") + HIST(AssocParticleLabels[PartType]), multiplicity, assoc.pt(), assoc.y());
      } else {
        histos.fill(HIST("zeroEfficiency/SE/h3") + HIST(AssocParticleLabels[PartType]), multiplicity, assoc.pt(), assoc.y());
      }
      return;
    }

    fillPhiAssocCorrelation<PartType, IsME>(phiCand, assoc, multiplicity, *weight);
  }

  // A species left out of activeCorrelationTypes has no pairs, and no efficiency map loaded, whose absence would read
  // as an efficiency of 1
  template <AssocPartType PartType, bool IsME, typename TPhiCand, typename TAssocCands>
  void processOneAssocSpecies(TPhiCand const& phiCand, TAssocCands const& assocCands, float multiplicity)
  {
    if (!isCorrelationTypeActive[PartType]) {
      return;
    }

    for (const auto& assoc : assocCands) {
      processOneAssocPair<PartType, IsME>(phiCand, assoc, multiplicity);
    }
  }

  // The pairs of the phi of collision with the associated candidates of each input: those of the same collision (same
  // event), or of the other collision of a mixed pair (mixed event, where collision is the one of the phi). The phi are
  // counted, as triggers and as out of the map or without efficiency, in the same event only: in the mixed event they
  // are the phi of a same event, already counted there once each
  template <bool IsME, typename TCollision, typename TPhiCands, typename... TAssocInputs>
  void processPhiAssocPairs(TCollision const& collision, TPhiCands const& phiCandidates, TAssocInputs const&... assocInputs)
  {
    float multiplicity = collision.centFT0M();

    const int runNumber = collision.template bc_as<aod::BCs>().runNumber();
    if (runNumber != mLastRunNumber) {
      mLastRunNumber = runNumber;
      if (efficiencyConfigs.applyEfficiency && efficiencyConfigs.perPeriodEfficiency) {
        loadEfficiencyMaps(runNumber);
      }
      if (massWindowConfigs.nMassWidths > 0) {
        loadPeakMassWindows(runNumber);
      }
    }

    for (const auto& phiCand : phiCandidates) {
      if (isPhiBeyondMap(phiCand.pt())) {
        if constexpr (!IsME) {
          histos.fill(HIST("outOfMap/SE/h3Phi"), multiplicity, phiCand.pt(), phiCand.y());
        }
        continue;
      }

      // Checked once per candidate, before the trigger count and the pairs, so that both see the same phi candidates
      const auto weightPhi = computeWeight(BoundEfficiencyMap(effMapPhi, multiplicity, phiCand.pt(), phiCand.y()));
      if (!weightPhi) {
        if constexpr (!IsME) {
          histos.fill(HIST("zeroEfficiency/SE/h3Phi"), multiplicity, phiCand.pt(), phiCand.y());
        }
        continue;
      }

      if constexpr (!IsME) {
        histos.fill(HIST("phi/h3PhiData"), multiplicity, phiCand.pt(), phiCand.m(), *weightPhi);
      }

      // Fold expression: elaborate the correlation for each associated particle type in the parameter pack
      (processOneAssocSpecies<TAssocInputs::Type, IsME>(phiCand, *assocInputs.candidates, multiplicity), ...);
    }
  }

  // The same with the associated candidates selected in the task
  template <bool IsME, typename TCollision>
  void processPhiAssocPairs(TCollision const& collision, std::vector<SelectedCandidate> const& phiCandidates, SelectedAssocs const& assocs)
  {
    processPhiAssocPairs<IsME>(collision, phiCandidates,
                               makeAssocInput<kK0S>(assocs.strange[kK0S]),
                               makeAssocInput<kLambda>(assocs.strange[kLambda]),
                               makeAssocInput<kAntiLambda>(assocs.strange[kAntiLambda]),
                               makeAssocInput<kXi>(assocs.strange[kXi]),
                               makeAssocInput<kOmega>(assocs.strange[kOmega]),
                               makeAssocInput<kPion>(assocs.pions));
  }

  void processPhiAssocSEDataLikeFromProducer(SelCollisions::iterator const& collision,
                                             aod::PhimesonCandidatesData const& phiCandidates,
                                             aod::K0sReducedCandidatesData const& k0sReduced,
                                             aod::LambdaReducedCandidatesData const& lambdaReduced,
                                             aod::AntiLambdaReducedCandidatesData const& antilambdaReduced,
                                             aod::XiReducedCandidatesData const& xiReduced,
                                             aod::OmegaReducedCandidatesData const& omegaReduced,
                                             aod::PionTracksData const& pionTracks,
                                             aod::BCs const&)
  {
    if (!isEventKeptFromProducer(collision)) {
      return;
    }
    processPhiAssocPairs<false>(collision, phiCandidates,
                                makeAssocInput<kK0S>(k0sReduced),
                                makeAssocInput<kLambda>(lambdaReduced),
                                makeAssocInput<kAntiLambda>(antilambdaReduced),
                                makeAssocInput<kXi>(xiReduced),
                                makeAssocInput<kOmega>(omegaReduced),
                                makeAssocInput<kPion>(pionTracks));
  }

  PROCESS_SWITCH(PhiStrangeCorrelation, processPhiAssocSEDataLikeFromProducer, "Process function for Phi-Associated 2D Correlations in Data or MC w/o PDG SE, from the producers' tables", false);

  void processPhiAssocSEMCWithPDGFromProducer(SimCollisions::iterator const& collision,
                                              aod::PhimesonCandidatesMcReco const& phiCandidates,
                                              aod::K0sReducedCandidatesMcReco const& k0sReduced,
                                              aod::LambdaReducedCandidatesMcReco const& lambdaReduced,
                                              aod::AntiLambdaReducedCandidatesMcReco const& antilambdaReduced,
                                              aod::XiReducedCandidatesMcReco const& xiReduced,
                                              aod::OmegaReducedCandidatesMcReco const& omegaReduced,
                                              aod::PionTracksMcReco const& pionTracks,
                                              aod::BCs const&)
  {
    if (!isEventKeptFromProducer(collision)) {
      return;
    }
    processPhiAssocPairs<false>(collision, phiCandidates,
                                makeAssocInput<kK0S>(k0sReduced),
                                makeAssocInput<kLambda>(lambdaReduced),
                                makeAssocInput<kAntiLambda>(antilambdaReduced),
                                makeAssocInput<kXi>(xiReduced),
                                makeAssocInput<kOmega>(omegaReduced),
                                makeAssocInput<kPion>(pionTracks));
  }

  PROCESS_SWITCH(PhiStrangeCorrelation, processPhiAssocSEMCWithPDGFromProducer, "Process function for Phi-Associated 2D Correlations in MC with PDG SE, from the producers' tables", false);

  void processPhiAssocSEDataLikeInTask(SelCollisions::iterator const& collision,
                                       FilteredV0s const& v0s,
                                       FilteredCascades const& cascades,
                                       PidTracks const& tracks,
                                       DauTracks const&,
                                       aod::BCs const&)
  {
    const auto phiCandidates = selectPhis<false>(tracks, phiSelectionOpts);
    if (!isEventKeptInTaskData(phiCandidates)) {
      return;
    }
    processPhiAssocPairs<false>(collision, phiCandidates, selectAssocsInTask<false, true>(collision, v0s, cascades, tracks));
  }

  PROCESS_SWITCH(PhiStrangeCorrelation, processPhiAssocSEDataLikeInTask, "As processPhiAssocSEDataLikeFromProducer, with the phi and associated particles selected in the task", false);

  void processPhiAssocSEMCWithPDGInTask(SimCollisions::iterator const& collision,
                                        FilteredMCV0s const& v0s,
                                        FilteredMCCascades const& cascades,
                                        PidMCTracks const& tracks,
                                        DauMCTracks const&,
                                        McCollisionsWithCent const&,
                                        aod::McParticles const& mcParticles,
                                        aod::BCs const&)
  {
    if (!isEventKeptInTaskMCReco(tracks)) {
      return;
    }
    const auto phiCandidates = selectPhis<true>(tracks, phiSelectionOpts, mcParticles);
    processPhiAssocPairs<false>(collision, phiCandidates, selectAssocsInTask<true, true>(collision, v0s, cascades, tracks, mcParticles));
  }

  PROCESS_SWITCH(PhiStrangeCorrelation, processPhiAssocSEMCWithPDGInTask, "As processPhiAssocSEMCWithPDGFromProducer, with the phi and associated particles selected in the task", false);

  // The pool of the kept collisions as a table of the same type, so that each finds its partners among them, as with a
  // filter: skipping the pairs of a collision without a phi would leave it fewer partners. Built from the rows of the
  // filtered table, a subset of its selection, with its index bindings: a table built by hand has none to other tables,
  // and the run number of the efficiency maps is read from the BC of the collision
  template <typename TCollisions, typename TIsKept>
  TCollisions keptCollisionsOf(TCollisions const& collisions, TIsKept isKept)
  {
    soa::SelectionVector keptRows;
    keptRows.reserve(collisions.size());
    for (const auto& collision : collisions) {
      if (isKept(collision)) {
        keptRows.push_back(collision.index());
      }
    }
    TCollisions keptCollisions{std::vector{collisions.asArrowTableRef()}, std::move(keptRows)};
    collisions.copyIndexBindings(keptCollisions);
    return keptCollisions;
  }

  // Mixed event from the producers' tables, one species per process
  template <AssocPartType PartType, typename TCollisions, typename TPhiCands, typename TAssocCands>
  void processPhiAssocMEFromProducer(TCollisions const& collisions, TPhiCands const& phiCandidates, TAssocCands const& assocCands)
  {
    if (!isCorrelationTypeActive[PartType]) {
      return;
    }

    const auto keptCollisions = keptCollisionsOf(collisions, [&](auto const& collision) { return isEventKeptFromProducer(collision); });
    auto tuplePhiAssoc = std::make_tuple(phiCandidates, assocCands);
    Pair<TCollisions, TPhiCands, TAssocCands, BinningTypeVertexCent> pairPhiAssoc{binningOnVertexAndCent, cfgNoMixedEvents, -1, keptCollisions, tuplePhiAssoc, &cache};

    for (const auto& [c1, phiSlice, c2, assocSlice] : pairPhiAssoc) {
      processPhiAssocPairs<true>(c1, phiSlice, makeAssocInput<PartType>(assocSlice));
    }
  }

#define DEFINE_ME_PROCESSES_FROM_PRODUCER(PART_NAME, PART_ENUM, TABLE_DATA, TABLE_MC)                                                                                  \
  void processPhi##PART_NAME##MEDataLikeFromProducer(SelCollisions const& collisions,                                                                                  \
                                                     aod::PhimesonCandidatesData const& phiCandidates,                                                                 \
                                                     TABLE_DATA const& assocReduced,                                                                                   \
                                                     aod::BCs const&)                                                                                                  \
  {                                                                                                                                                                    \
    processPhiAssocMEFromProducer<PART_ENUM>(collisions, phiCandidates, assocReduced);                                                                                 \
  }                                                                                                                                                                    \
                                                                                                                                                                       \
  PROCESS_SWITCH(PhiStrangeCorrelation, processPhi##PART_NAME##MEDataLikeFromProducer, "Phi-" #PART_NAME " ME Data or MC w/o PDG, from the producers' tables", false); \
                                                                                                                                                                       \
  void processPhi##PART_NAME##MEMCWithPDGFromProducer(SimCollisions const& collisions,                                                                                 \
                                                      aod::PhimesonCandidatesMcReco const& phiCandidates,                                                              \
                                                      TABLE_MC const& assocReduced,                                                                                    \
                                                      aod::BCs const&)                                                                                                 \
  {                                                                                                                                                                    \
    processPhiAssocMEFromProducer<PART_ENUM>(collisions, phiCandidates, assocReduced);                                                                                 \
  }                                                                                                                                                                    \
                                                                                                                                                                       \
  PROCESS_SWITCH(PhiStrangeCorrelation, processPhi##PART_NAME##MEMCWithPDGFromProducer, "Phi-" #PART_NAME " ME MC w/ PDG, from the producers' tables", false);

  DEFINE_ME_PROCESSES_FROM_PRODUCER(K0S, kK0S, aod::K0sReducedCandidatesData, aod::K0sReducedCandidatesMcReco)
  DEFINE_ME_PROCESSES_FROM_PRODUCER(Lambda, kLambda, aod::LambdaReducedCandidatesData, aod::LambdaReducedCandidatesMcReco)
  DEFINE_ME_PROCESSES_FROM_PRODUCER(AntiLambda, kAntiLambda, aod::AntiLambdaReducedCandidatesData, aod::AntiLambdaReducedCandidatesMcReco)
  DEFINE_ME_PROCESSES_FROM_PRODUCER(Xi, kXi, aod::XiReducedCandidatesData, aod::XiReducedCandidatesMcReco)
  DEFINE_ME_PROCESSES_FROM_PRODUCER(Omega, kOmega, aod::OmegaReducedCandidatesData, aod::OmegaReducedCandidatesMcReco)
  DEFINE_ME_PROCESSES_FROM_PRODUCER(Pion, kPion, aod::PionTracksData, aod::PionTracksMcReco)
#undef DEFINE_ME_PROCESSES_FROM_PRODUCER

  // The candidates of one collision for the mixed event selected in the task: its phi, used as c1, and its associated
  // candidates of every species, used as c2
  struct MixingCandidates {
    std::vector<SelectedCandidate> phis;
    SelectedAssocs assocs;
  };

  // Mixed event with the phi and the associated candidates selected in the task, every species in one process. The
  // collisions are paired as Pair<> pairs them, with its policy on the kept collisions, but without slicing the tables
  // at every pair: Pair<> builds the slices of both collisions for each pair, and on the wide tables of tracks, V0s and
  // cascades that took ~75% of the task's time (profile of 21 December), the selection ~5%. Here each collision is
  // sliced and its candidates selected once per DF. Per species the pairs are filled in the order of
  // processPhiAssocMEFromProducer
  template <bool IsMC, typename TCollisions, typename TTracks, typename TV0s, typename TCascades, typename TMcParticles = NoMcParticles>
  void processPhiAssocMEInTask(TCollisions const& collisions, TTracks const& tracks, TV0s const& v0s, TCascades const& cascades,
                               TMcParticles const& mcParticles = {})
  {
    std::unordered_map<int64_t, MixingCandidates> candidatesOf;
    for (const auto& collision : collisions) {
      const auto tracksThisColl = tracks.sliceBy(preslices.trackPerCollision, collision.globalIndex());
      std::vector<SelectedCandidate> phis;
      if constexpr (IsMC) {
        // The reconstructed pairs decide the event, in MC too, as in the same event
        if (!isEventKeptInTaskMCReco(tracksThisColl)) {
          continue;
        }
        phis = selectPhis<true>(tracksThisColl, phiSelectionOpts, mcParticles);
      } else {
        phis = selectPhis<false>(tracksThisColl, phiSelectionOpts);
        if (!isEventKeptInTaskData(phis)) {
          continue;
        }
      }
      const auto v0sThisColl = v0s.sliceBy(preslices.v0PerCollision, collision.globalIndex());
      const auto cascadesThisColl = cascades.sliceBy(preslices.cascadePerCollision, collision.globalIndex());
      candidatesOf.emplace(collision.globalIndex(), MixingCandidates{.phis = std::move(phis), .assocs = selectAssocsInTask<IsMC, false>(collision, v0sThisColl, cascadesThisColl, tracksThisColl, mcParticles)});
    }

    const auto keptCollisions = keptCollisionsOf(collisions, [&](auto const& collision) { return candidatesOf.contains(collision.globalIndex()); });
    for (const auto& [c1, c2] : soa::selfCombinations(binningOnVertexAndCent, cfgNoMixedEvents.value, -1, keptCollisions, keptCollisions)) {
      processPhiAssocPairs<true>(c1, candidatesOf.at(c1.globalIndex()).phis, candidatesOf.at(c2.globalIndex()).assocs);
    }
  }

  void processPhiAssocMEDataLikeInTask(SelCollisions const& collisions, PidTracks const& tracks, FilteredV0s const& v0s, FilteredCascades const& cascades,
                                       DauTracks const&, aod::BCs const&)
  {
    processPhiAssocMEInTask<false>(collisions, tracks, v0s, cascades);
  }

  PROCESS_SWITCH(PhiStrangeCorrelation, processPhiAssocMEDataLikeInTask, "As processPhi<X>MEDataLikeFromProducer for every species, with the phi and associated particles selected in the task", false);

  void processPhiAssocMEMCWithPDGInTask(SimCollisions const& collisions, PidMCTracks const& tracks, FilteredMCV0s const& v0s, FilteredMCCascades const& cascades,
                                        DauMCTracks const&, aod::McParticles const& mcParticles, aod::BCs const&)
  {
    processPhiAssocMEInTask<true>(collisions, tracks, v0s, cascades, mcParticles);
  }

  PROCESS_SWITCH(PhiStrangeCorrelation, processPhiAssocMEMCWithPDGInTask, "As processPhi<X>MEMCWithPDGFromProducer for every species, with the phi and associated particles selected in the task", false);

  // What differs between the candidates of the producers' tables and those selected here comes from the process, as
  // functions: whether a reconstructed collision and a generated one, with its particles, are kept, and the phi and the
  // associated candidates (assocsOf<PartType>) of a reconstructed collision
  template <typename TIsRecoKept, typename TIsGenKept, typename TPhisOf, typename TAssocsOf>
  void particleEfficiency(MCCollisions const& mcCollisions,
                          SimCollisions const& collisions,
                          aod::McParticles const& mcParticles,
                          TIsRecoKept isRecoKept, TIsGenKept isGenKept, TPhisOf phisOf, TAssocsOf assocsOf)
  {
    std::unordered_map<int, std::vector<int>> collsGrouped;
    collsGrouped.reserve(mcCollisions.size());

    for (const auto& collision : collisions) {
      if (!collision.has_mcCollision() || !isRecoKept(collision)) {
        continue;
      }
      const auto& mcCollision = collision.mcCollision_as<MCCollisions>();
      collsGrouped[mcCollision.globalIndex()].push_back(collision.globalIndex());
    }

    std::vector<float> zVtxs;
    zVtxs.reserve(3); // Reasonable number of associated collisions to expect at most

    for (const auto& mcCollision : mcCollisions) {
      const auto mcParticlesThisMcColl = mcParticles.sliceBy(preslices.mcPartPerMcCollision, mcCollision.globalIndex());
      if (!isGenKept(mcCollision, mcParticlesThisMcColl)) {
        continue;
      }

      uint16_t numberAssocColls{0};
      zVtxs.clear();

      // const auto& collIndexesThisMcColl = collsGrouped[mcCollision.globalIndex()];
      auto it = collsGrouped.find(mcCollision.globalIndex());
      if (it != collsGrouped.end()) {
        const auto& collIndexesThisMcColl = it->second;

        for (const auto& collIndex : collIndexesThisMcColl) {
          const auto& collision = collisions.rawIteratorAt(collIndex);

          histos.fill(HIST("event/hRecoMCMultiplicityPercent"), mcCollision.centFT0M());
          histos.fill(HIST("event/h2RecoMCVertexZvsMult"), collision.posZ(), mcCollision.centFT0M());

          zVtxs.push_back(collision.posZ());

          if (eventSelectionType == 0) {
            const auto phiCandidatesThisColl = phisOf(collision);
            for (const auto& phiCand : phiCandidatesThisColl) {
              histos.fill(HIST("phi/h4PhiMCReco"), collision.posZ(), mcCollision.centFT0M(), phiCand.pt(), phiCand.y());
            }
          }

          auto fillRecoAssocSpecies = [&]<AssocPartType PartType>(auto histoKey) {
            if (!isCorrelationTypeActive[PartType]) {
              return;
            }

            const auto assocThisColl = assocsOf.template operator()<PartType>(collision);

            for (const auto& assoc : assocThisColl) {
              if (!isAssocValid<PartType>(assoc)) {
                continue;
              }

              histos.fill(histoKey, collision.posZ(), mcCollision.centFT0M(), assoc.pt(), assoc.y());
            }
          }; // NOLINT(readability/braces)

          fillRecoAssocSpecies.template operator()<kK0S>(HIST("k0s/h4K0SMCReco"));
          fillRecoAssocSpecies.template operator()<kLambda>(HIST("lambda/h4LambdaMCReco"));
          fillRecoAssocSpecies.template operator()<kAntiLambda>(HIST("antilambda/h4AntiLambdaMCReco"));
          fillRecoAssocSpecies.template operator()<kXi>(HIST("xi/h4XiMCReco"));
          fillRecoAssocSpecies.template operator()<kOmega>(HIST("omega/h4OmegaMCReco"));
          fillRecoAssocSpecies.template operator()<kPion>(HIST("pi/h4PiMCReco"));

          numberAssocColls++;
        }
      }

      histos.fill(HIST("event/hGenMCMultiplicityPercent"), mcCollision.centFT0M());

      const bool hasAssoc = (numberAssocColls > 0);
      const float zVtxRef = hasAssoc ? zVtxs[0] : 0.0f;

      if (hasAssoc) {
        if (zVtxs.size() > 1) {
          for (size_t i = 1; i < zVtxs.size(); ++i) {
            histos.fill(HIST("event/hSplitVertexZ"), zVtxs[i] - zVtxRef);
          }
        }

        histos.fill(HIST("event/hGenMCAssocRecoMultiplicityPercent"), mcCollision.centFT0M());
        histos.fill(HIST("event/h2GenMCAssocRecoVertexZvsMult"), zVtxRef, mcCollision.centFT0M());
      }

      for (const auto& mcParticle : mcParticlesThisMcColl) {
        if (std::abs(mcParticle.y()) > yConfigs.cfgYAcceptance) {
          continue;
        }

        auto fillGenHistos = [&](auto h3Key, auto h4Key) {
          histos.fill(h3Key, mcCollision.centFT0M(), mcParticle.pt(), mcParticle.y());
          if (hasAssoc) {
            histos.fill(h4Key, zVtxRef, mcCollision.centFT0M(), mcParticle.pt(), mcParticle.y());
          }
        };

        auto fillGenAssocSpecies = [&]<AssocPartType PartType>(auto h3Key, auto h4Key) {
          if (!isCorrelationTypeActive[PartType] || !isGenSpeciesValid<PartType>(mcParticle, false)) {
            return;
          }

          fillGenHistos(h3Key, h4Key);
        }; // NOLINT(readability/braces)

        switch (std::abs(mcParticle.pdgCode())) {
          case o2::constants::physics::Pdg::kPhi:
            if (eventSelectionType == 0 && mcParticle.pt() >= minPtMcGenConfigs.minPtPhi &&
                (!phiEfficiencyKKOnly || RecoDecay::isMatchedMCGen(mcParticles, mcParticle, o2::constants::physics::Pdg::kPhi, std::array{-PDG_t::kKPlus, +PDG_t::kKPlus}))) {
              fillGenHistos(HIST("phi/h3PhiMCGen"), HIST("phi/h4PhiMCGenAssocReco"));
            }
            break;
          case getPdgCode<kK0S>():
            fillGenAssocSpecies.template operator()<kK0S>(HIST("k0s/h3K0SMCGen"), HIST("k0s/h4K0SMCGenAssocReco"));
            break;
          case getPdgCode<kLambda>(): // the switch is on |PDG|: the sign tells Lambda from AntiLambda
            if (mcParticle.pdgCode() == getPdgCode<kLambda>()) {
              fillGenAssocSpecies.template operator()<kLambda>(HIST("lambda/h3LambdaMCGen"), HIST("lambda/h4LambdaMCGenAssocReco"));
            } else {
              fillGenAssocSpecies.template operator()<kAntiLambda>(HIST("antilambda/h3AntiLambdaMCGen"), HIST("antilambda/h4AntiLambdaMCGenAssocReco"));
            }
            break;
          case getPdgCode<kXi>():
            fillGenAssocSpecies.template operator()<kXi>(HIST("xi/h3XiMCGen"), HIST("xi/h4XiMCGenAssocReco"));
            // The Xi- that feed the Lambda and their antiparticles the AntiLambda, active Xi or not. true: no minPtXi
            if (hasAssoc && isGenSpeciesValid<kXi>(mcParticle, true)) {
              if (mcParticle.pdgCode() == getPdgCode<kXi>() && isCorrelationTypeActive[kLambda]) {
                histos.fill(HIST("xi/h2XiMinusMCGenAssocRecoFeedDown"), mcCollision.centFT0M(), mcParticle.pt());
              } else if (mcParticle.pdgCode() == -getPdgCode<kXi>() && isCorrelationTypeActive[kAntiLambda]) {
                histos.fill(HIST("xi/h2XiPlusMCGenAssocRecoFeedDown"), mcCollision.centFT0M(), mcParticle.pt());
              }
            }
            break;
          case getPdgCode<kOmega>():
            fillGenAssocSpecies.template operator()<kOmega>(HIST("omega/h3OmegaMCGen"), HIST("omega/h4OmegaMCGenAssocReco"));
            break;
          case getPdgCode<kPion>():
            fillGenAssocSpecies.template operator()<kPion>(HIST("pi/h3PiMCGen"), HIST("pi/h4PiMCGenAssocReco"));
            break;
          default:
            break;
        }
      }
    }
  }

  void processParticleEfficiencyFromProducer(MCCollisions const& mcCollisions,
                                             SimCollisions const& collisions,
                                             aod::PhimesonCandidatesMcReco const& phiCandidates,
                                             aod::K0sReducedCandidatesMcReco const& k0sReduced,
                                             aod::LambdaReducedCandidatesMcReco const& lambdaReduced,
                                             aod::AntiLambdaReducedCandidatesMcReco const& antilambdaReduced,
                                             aod::XiReducedCandidatesMcReco const& xiReduced,
                                             aod::OmegaReducedCandidatesMcReco const& omegaReduced,
                                             aod::PionTracksMcReco const& pionTracks, aod::McParticles const& mcParticles)
  {
    const auto assocTables = std::tie(k0sReduced, lambdaReduced, antilambdaReduced, xiReduced, omegaReduced, pionTracks); // in the order of AssocPartType
    particleEfficiency(
      mcCollisions, collisions, mcParticles,
      [&](auto const& collision) { return isEventKeptFromProducer(collision); },
      [&](auto const& mcCollision, auto const& /*mcParticlesOfCollision*/) { return isEventKeptFromProducer(mcCollision); },
      [&](auto const& collision) { return phiCandidates.sliceBy(preslices.phiCandMcRecoPerCollision, collision.globalIndex()); },
      [&]<AssocPartType PartType>(auto const& collision) { return std::get<PartType>(assocTables).sliceBy(getProducerPreslice<PartType>(), collision.globalIndex()); });
  }

  PROCESS_SWITCH(PhiStrangeCorrelation, processParticleEfficiencyFromProducer, "Process function for Efficiency Computation for Particles of Interest, from the producers' tables", false);

  void processParticleEfficiencyInTask(MCCollisions const& mcCollisions,
                                       SimCollisions const& collisions,
                                       FilteredMCV0s const& v0s,
                                       FilteredMCCascades const& cascades,
                                       PidMCTracks const& tracks,
                                       DauMCTracks const&, aod::McParticles const& mcParticles)
  {
    const auto tracksOf = [&](auto const& collision) { return tracks.sliceBy(preslices.trackPerCollision, collision.globalIndex()); };
    particleEfficiency(
      mcCollisions, collisions, mcParticles,
      [&](auto const& collision) { return isEventKeptInTaskMCReco(tracksOf(collision)); },
      [&](auto const& /*mcCollision*/, auto const& mcParticlesOfCollision) { return isEventKeptInTaskMCGen(mcParticlesOfCollision); },
      [&](auto const& collision) { return selectPhis<true>(tracksOf(collision), phiSelectionOpts, mcParticles); },
      [&]<AssocPartType PartType>(auto const& collision) {
        if constexpr (PartType == kPion) {
          return selectPionsInTask<true>(tracksOf(collision), mcParticles);
        } else if constexpr (PartType == kXi || PartType == kOmega) {
          return selectInTask<true, PartType>(collision, cascades.sliceBy(preslices.cascadePerCollision, collision.globalIndex()), mcParticles);
        } else {
          return selectInTask<true, PartType>(collision, v0s.sliceBy(preslices.v0PerCollision, collision.globalIndex()), mcParticles);
        }
      });
  }

  PROCESS_SWITCH(PhiStrangeCorrelation, processParticleEfficiencyInTask, "As processParticleEfficiencyFromProducer, with the phi and associated particles selected in the task", false);

  // The generated pairs of one kept event, same event and mixed with the past ones of its multiplicity bin
  template <typename TMCCollision>
  void mcGenClosure(TMCCollision const& mcCollision, aod::McParticles const& mcParticles)
  {
    float multiplicity = mcCollision.centFT0M();

    std::vector<MiniParticle> phiParticles;
    MiniAssocs assocParticles;

    // Preliminary loop to fill vectors of particles of interest for the current event, applying pt and y cuts
    for (const auto& mcParticle : mcParticles) {
      if (std::abs(mcParticle.y()) > yConfigs.cfgYAcceptance) {
        continue;
      }

      auto fillPartCollection = [&]<AssocPartType PartType>() {
        if (isCorrelationTypeActive[PartType] && isGenSpeciesValid<PartType>(mcParticle, minPtMcGenConfigs.bypassPtCut.value)) {
          assocParticles[PartType].emplace_back(mcParticle.pt(), mcParticle.y(), mcParticle.phi());
        }
      }; // NOLINT(readability/braces)

      switch (std::abs(mcParticle.pdgCode())) {
        case o2::constants::physics::Pdg::kPhi:
          // Only phi -> K+K-, the trigger of data: a phi in another channel would be correlated with its own daughters
          // (the K0S of K0S K0L, the pions of pi+pi-pi0), pairs data do not have
          if ((minPtMcGenConfigs.bypassPtCut || mcParticle.pt() >= minPtMcGenConfigs.minPtPhi) &&
              RecoDecay::isMatchedMCGen(mcParticles, mcParticle, o2::constants::physics::Pdg::kPhi, std::array{-PDG_t::kKPlus, +PDG_t::kKPlus})) {
            phiParticles.emplace_back(mcParticle.pt(), mcParticle.y(), mcParticle.phi());
          }
          break;
        case getPdgCode<kK0S>():
          fillPartCollection.template operator()<kK0S>();
          break;
        case getPdgCode<kLambda>(): // the switch is on |PDG|: the sign tells Lambda from AntiLambda
          if (mcParticle.pdgCode() == getPdgCode<kLambda>()) {
            fillPartCollection.template operator()<kLambda>();
          } else {
            fillPartCollection.template operator()<kAntiLambda>();
          }
          break;
        case getPdgCode<kXi>():
          fillPartCollection.template operator()<kXi>();
          break;
        case getPdgCode<kOmega>():
          fillPartCollection.template operator()<kOmega>();
          break;
        case getPdgCode<kPion>():
          fillPartCollection.template operator()<kPion>();
          break;
        default:
          break;
      }
    }

    int multBin = getCentBin(multiplicity);
    if (multBin < 0) {
      return;
    }

    // Same Event Correlations
    for (const auto& phiParticle : phiParticles) {
      histos.fill(HIST("phi/h3PhiMCClosureGen"), multiplicity, phiParticle.pt, phiParticle.y);

      static_for<0, AssocParticleLabels.size() - 1>([&](auto i_idx) {
        constexpr unsigned int Idx = i_idx.value;
        if (!isCorrelationTypeActive[Idx]) {
          return;
        }

        for (const auto& assocParticle : assocParticles[Idx]) {
          histos.fill(HIST("phi") + HIST(AssocParticleLabels[Idx]) + HIST("/h5Phi") + HIST(AssocParticleLabels[Idx]) + HIST("ClosureMCGen"),
                      multiplicity, phiParticle.pt, assocParticle.pt,
                      phiParticle.y - assocParticle.y,
                      getDeltaPhi(phiParticle.phi, assocParticle.phi));
        }
      });
    }

    // Mixed Event Correlations
    // Loop over past events in the same multiplicity bin and fill histograms with all combinations of current phi particles and past associated particles
    for (const auto& pastAssocs : eventBuffer[multBin]) {
      for (const auto& phiParticle : phiParticles) {
        static_for<0, AssocParticleLabels.size() - 1>([&](auto i_idx) {
          constexpr unsigned int Idx = i_idx.value;
          if (!isCorrelationTypeActive[Idx]) {
            return;
          }

          for (const auto& assocParticle : pastAssocs[Idx]) {
            histos.fill(HIST("phi") + HIST(AssocParticleLabels[Idx]) + HIST("/h5Phi") + HIST(AssocParticleLabels[Idx]) + HIST("ClosureMCGenME"),
                        multiplicity, phiParticle.pt, assocParticle.pt,
                        phiParticle.y - assocParticle.y,
                        getDeltaPhi(phiParticle.phi, assocParticle.phi));
          }
        });
      }
    }

    // Every kept event, with no particle of interest too, as the mixing of the reconstructed collisions does: with a
    // condition on the content the pool of one species would depend on which others are active
    eventBuffer[multBin].push_front(std::move(assocParticles));
    if (eventBuffer[multBin].size() > static_cast<std::size_t>(cfgNoMixedEvents.value)) {
      eventBuffer[multBin].pop_back();
    }
  }

  void processMCGenClosureFromProducer(MCCollisions::iterator const& mcCollision, aod::McParticles const& mcParticles)
  {
    if (isEventKeptFromProducer(mcCollision)) {
      mcGenClosure(mcCollision, mcParticles);
    }
  }

  PROCESS_SWITCH(PhiStrangeCorrelation, processMCGenClosureFromProducer, "Process function for MC Gen Closure Test in SE and ME, with the events with a phi (eventSelectionType 1) decided by event-selection-producer", false);

  void processMCGenClosureInTask(MCCollisions::iterator const& mcCollision, aod::McParticles const& mcParticles)
  {
    if (isEventKeptInTaskMCGen(mcParticles)) {
      mcGenClosure(mcCollision, mcParticles);
    }
  }

  PROCESS_SWITCH(PhiStrangeCorrelation, processMCGenClosureInTask, "As processMCGenClosureFromProducer, with the events with a phi (eventSelectionType 1) decided in the task", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<PhiStrangeCorrelation>(cfgc)};
}
