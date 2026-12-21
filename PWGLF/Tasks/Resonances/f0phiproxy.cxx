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

/// \file f0phiproxy.cxx
/// \brief Dipion-based half-momentum kaon proxies with kaon/phi and pion/K*0 bachelors, in data and MC.
/// \author Sushanta Tripathy

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/ProcessingContext.h>
#include <Framework/runDataProcessing.h>

#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>
#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <THn.h>
#include <THnSparse.h>
#include <TPDGCode.h>
#include <TParticlePDG.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <initializer_list>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;

struct F0phiproxy {
  using Collisions = soa::Join<aod::Collisions, aod::EvSels, aod::Mults, aod::CentFT0Ms>;
  using Tracks = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA,
                           aod::TrackSelection, aod::pidTPCFullPi, aod::pidTOFFullPi,
                           aod::pidTPCFullKa, aod::pidTOFFullKa>;
  using CollisionsMC = soa::Join<Collisions, aod::McCollisionLabels>;
  using TracksMC = soa::Join<Tracks, aod::McTrackLabels>;
  using FourVector = ROOT::Math::PxPyPzMVector;
  Preslice<Tracks> perCollision = aod::track::collisionId;
  Preslice<TracksMC> perCollisionMC = aod::track::collisionId;
  Service<o2::framework::O2DatabasePDG> pdgDB{};
  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject};

  Configurable<float> vertexMax{"vertexMax", 10.f, "Maximum absolute vertex z (cm)"};
  Configurable<bool> requireSel8{"requireSel8", true, "Require sel8"};
  Configurable<bool> requireINELgt0{"requireINELgt0", true, "Require at least one PV track in |eta|<1; MC gen uses charged physical primaries"};
  Configurable<bool> requireNoSameBunchPileup{"requireNoSameBunchPileup", false, "Require kNoSameBunchPileup, as in Lambda-star trigger mode 4"};
  Configurable<bool> requireGoodZvtxFT0vsPV{"requireGoodZvtxFT0vsPV", false, "Require kIsGoodZvtxFT0vsPV, as in Lambda-star trigger mode 4"};
  Configurable<bool> useFT0M{"useFT0M", true, "Use calibrated FT0M percentiles for reconstructed data/MC; false retains legacy NPV axes and mixing"};
  ConfigurableAxis ft0mAxis{"ft0mAxis", {0., 0., 1., 5., 10., 15., 20., 30., 40., 50., 70., 100.}, "FT0M percentile classes; first zero selects variable-width bins; must cover [0,100]"};
  Configurable<float> trackPtMin{"trackPtMin", 0.15f, "Minimum track pT (GeV/c)"};
  Configurable<float> trackEtaMax{"trackEtaMax", 0.8f, "Maximum track |eta|"};
  Configurable<bool> requireGlobalTrack{"requireGlobalTrack", true, "Require global track selection"};
  Configurable<bool> requirePVContributor{"requirePVContributor", true, "Require PV contributor"};
  Configurable<float> pionTPC{"pionTPC", 3.f, "Pion TPC base/fallback cut; also the matched TPC cap except in uncapped radial mode"};
  Configurable<float> pionTOF{"pionTOF", 3.f, "Pion rectangular TOF cut in modes 0, 1 and 2; radial modes use pionCombined"};
  Configurable<float> kaonTPC{"kaonTPC", 3.f, "Kaon TPC base/fallback cut; also the matched TPC cap except in uncapped radial mode"};
  Configurable<float> kaonTOF{"kaonTOF", 3.f, "Kaon rectangular TOF cut in modes 0, 1 and 2; radial modes use kaonCombined"};
  Configurable<bool> requireTOF{"requireTOF", false, "Legacy PID mode 0 only: require TOF rather than use a conditional veto"};
  Configurable<int> pionPIDMode{"pionPIDMode", 0, "0=legacy requireTOF, 1=TPC+TOF veto, 2=TPC+TOF required, 3=TPC only, 4=radial TOF veto, 5=radial veto with TPC cap"};
  Configurable<int> kaonPIDMode{"kaonPIDMode", 0, "0=legacy requireTOF, 1=TPC+TOF veto, 2=TPC+TOF required, 3=TPC only, 4=radial TOF veto, 5=radial veto with TPC cap"};
  Configurable<float> pionCombined{"pionCombined", 3.f, "Pion sqrt(nSigmaTPC^2+nSigmaTOF^2) cut in radial modes"};
  Configurable<float> kaonCombined{"kaonCombined", 3.f, "Kaon sqrt(nSigmaTPC^2+nSigmaTOF^2) cut in radial modes"};
  Configurable<float> pionTPCWithTOF{"pionTPCWithTOF", -1.f, "Matched pion TPC cut; -1 inherits pionTPC or momentum profile; unused in TPC-only and uncapped radial modes"};
  Configurable<float> kaonTPCWithTOF{"kaonTPCWithTOF", -1.f, "Matched kaon TPC cut; -1 inherits kaonTPC or momentum profile; unused in TPC-only and uncapped radial modes"};
  Configurable<std::vector<float>> pionTPCMomentumEdges{"pionTPCMomentumEdges", std::vector<float>{}, "Optional increasing total track p boundaries (GeV/c), not pT"};
  Configurable<std::vector<float>> pionTPCMomentumCuts{"pionTPCMomentumCuts", std::vector<float>{}, "Pion TPC cuts in total-p intervals; one more cut than edges; empty uses pionTPC"};
  Configurable<std::vector<float>> kaonTPCMomentumEdges{"kaonTPCMomentumEdges", std::vector<float>{}, "Optional increasing total track p boundaries (GeV/c), not pT"};
  Configurable<std::vector<float>> kaonTPCMomentumCuts{"kaonTPCMomentumCuts", std::vector<float>{}, "Kaon TPC cuts in total-p intervals; one more cut than edges; empty uses kaonTPC"};
  Configurable<bool> pionRejectKaonCompatible{"pionRejectKaonCompatible", false, "Optional reflection control: reject a pion if it also passes the configured kaon PID before overlap vetoes"};
  Configurable<bool> kaonRejectPionCompatible{"kaonRejectPionCompatible", false, "Optional reflection control: reject a kaon if it also passes the configured pion PID before overlap vetoes"};
  Configurable<float> dipionYMax{"dipionYMax", 0.5f, "Maximum dipion |y|"};
  Configurable<float> proxyYMax{"proxyYMax", 0.5f, "Maximum proxy+bachelor and standard-control |y|"};
  Configurable<float> dipionMassMin{"dipionMassMin", 0.6f, "Lower dipion mass for proxy construction"};
  Configurable<float> dipionMassMax{"dipionMassMax", 1.4f, "Upper dipion mass for proxy construction"};
  Configurable<int> mixDepth{"mixDepth", 5, "Previous events per mixing bin; zero disables ME booking and mixing"};
  Configurable<float> mixZWidth{"mixZWidth", 2.f, "Vertex bin width (cm)"};
  Configurable<float> mixMultWidth{"mixMultWidth", 20.f, "PV multiplicity bin width"};
  Configurable<float> mixFT0MWidth{"mixFT0MWidth", 1.f, "FT0M mixing width in percentage points; pools also respect analysis-class boundaries"};

  Configurable<bool> enablePhiProxy{"enablePhiProxy", true, "Dipion/2 as on-shell K plus bachelor K"};
  Configurable<bool> enableKstarProxy{"enableKstarProxy", false, "Dipion/2 as on-shell K plus bachelor pion; use the dedicated Kstar configuration"};
  Configurable<bool> enableF0PiStudy{"enableF0PiStudy", false, "Store three-pion SE/ME spectra and their relation to the Kstar proxy mass"};
  Configurable<float> f0PiYMax{"f0PiYMax", 0.5f, "Maximum absolute rapidity of the reconstructed three-pion system"};
  Configurable<bool> enablePhiControls{"enablePhiControls", true, "Standard KK SE/ME OS/LS spectra"};
  Configurable<bool> enableKstarControls{"enableKstarControls", false, "Standard K pi SE/ME OS/LS spectra"};
  Configurable<bool> enableCompactProxy{"enableCompactProxy", true, "Proxy maps retaining mass, pT, dipion mass, grouped multiplicity, charges and TOF"};
  Configurable<bool> enableFullProxySparse{"enableFullProxySparse", false, "Diagnostic 7D maps including multiplicity, bachelor charge and TOF; expensive to merge"};
  Configurable<bool> enablePidQA{"enablePidQA", false, "Book/fill the four PID QA histograms"};
  Configurable<bool> enablePidSelectionQA{"enablePidSelectionQA", false, "Joint before/after PID, selected marginals and decision overlap; enable once per shared track sample"};
  Configurable<int> multiplicityBins{"multiplicityBins", 100, "Multiplicity bins in dipion/control and full diagnostic maps; identical settings required for merging"};
  Configurable<int> proxyDipionMassBins{"proxyDipionMassBins", 300, "Dipion mass bins in compact proxy maps; default preserves original 5 MeV resolution"};
  ConfigurableAxis proxyMultiplicityAxis{"proxyMultiplicityAxis", {0., 0., 20., 50., 200., 1000000.}, "Compact proxy NPV intervals; first zero selects variable-width bins"};
  ConfigurableAxis proxyPtAxis{"proxyPtAxis", {0., 0., 0.3, 1., 2., 3., 4., 6., 10.}, "Compact proxy pT intervals covering both the data and Kstar-study selections"};
  Configurable<int> phiMassBins{"phiMassBins", 600, "KK and phi-proxy mass bins over 0.9-1.5 GeV; default preserves the original 1 MeV bins"};
  Configurable<int> kstarMassBins{"kstarMassBins", 200, "K pi and Kstar-proxy mass bins over 0.6-1.4 GeV; 200 gives the study's 4 MeV bins"};
  Configurable<bool> mcPrimaryOnly{"mcPrimaryOnly", true, "Generated daughters must be physical primaries; strong-decay daughters are included"};
  Configurable<int> mcF0PdgCode{"mcF0PdgCode", 0, "0 resolves f0_980 from the O2 PDG service; override only for a verified generator convention"};

  // Independent of the legacy QA and proxy maps. Only event resampling acts on the entire task.
  struct : ConfigurableGroup {
    Configurable<bool> enableF0PiControls{"enableF0PiControls", false, "Three-pion charge, qinv, pairing and MC controls, independent of enableF0PiStudy"};
    Configurable<bool> enableKstarMassSplit{"enableKstarMassSplit", false, "Partition the full Kstar proxy selection by three-pion mass and rapidity, including LS"};
    Configurable<bool> enableF0PiDetails{"enableF0PiDetails", true, "Book inclusive qinv, pairing and alternative mass maps when the corresponding study is enabled"};
    Configurable<int> f0PiMinPartners{"f0PiMinPartners", 0, "Require this many previous events for study SE and ME, retain all events in the pools"};
    Configurable<double> f0PiMinDeltaR{"f0PiMinDeltaR", 0., "Minimum bachelor-daughter separation in eta and wrapped phi at the vertex for both daughters"};
    Configurable<float> f0PiMaxTPCSharedFraction{"f0PiMaxTPCSharedFraction", -1.f, "Maximum TPC shared-cluster fraction per selected reco pion, negative disables"};
    Configurable<int> f0PiNFolds{"f0PiNFolds", 0, "Number of run plus bunch-crossing groups for delete-one-group resampling, zero disables"};
    Configurable<int> f0PiOmitFold{"f0PiOmitFold", -1, "Omit this zero-based fold BEFORE all counters and mixing in this task, -1 keeps all"};
    Configurable<double> f0PiGateMin{"f0PiGateMin", 1.38, "Lower inclusive three-pion mass for Kstar proxy split (GeV/c^2)"};
    Configurable<double> f0PiGateMax{"f0PiGateMax", 1.46, "Upper exclusive three-pion mass for Kstar proxy split (GeV/c^2)"};
    Configurable<double> f0PiControlPtMax{"f0PiControlPtMax", 3., "Upper pT for detailed qinv/pairing maps only, using the plotted system (GeV/c)"};
    Configurable<double> f0PiQMinSame{"f0PiQMinSame", 0., "Minimum qinv of bachelor with each like-charge daughter (GeV/c), new maps only"};
    Configurable<double> f0PiQMinOpposite{"f0PiQMinOpposite", 0., "Minimum qinv of bachelor with each opposite-charge daughter (GeV/c), new maps only"};
    Configurable<int> f0PiPairingMode{"f0PiPairingMode", 0, "0 all, 1 closest eligible OS assignment (LS unchanged), 2 veto any other eligible OS pair in W"};
    Configurable<double> f0PiPairMass{"f0PiPairMass", 0.980, "Reference dipion mass for assignment tests (GeV/c^2)"};
    Configurable<double> f0PiPairHalfWidth{"f0PiPairHalfWidth", 0.020, "Half width of W for alternative-pair veto and Dalitz map (GeV/c^2)"};
  } study;

  static constexpr size_t Phi = 0;
  static constexpr size_t Kstar = 1;
  static constexpr size_t NChannels = 2;
  static constexpr size_t NCharges = 3;
  static constexpr size_t NMixClasses = 2;
  static constexpr size_t NTruthClasses = 4;
  static constexpr double ProxyMomentumScale = 0.5;
  static constexpr double F0PiMassMin = 1.10;
  static constexpr double F0PiMassMax = 1.90;
  static constexpr double F0PiDipionMassMin = 0.60;
  static constexpr double F0PiDipionMassMax = 1.60;
  static constexpr double ControlDipionMin = 0.8;
  static constexpr double ControlDipionMax = 1.2;
  static constexpr int ControlDipionBins = 80;
  static constexpr int ControlMassBins = 40;
  static constexpr int ControlCharges = 6;
  static constexpr int GateRegions = 3;
  static constexpr int PairingClasses = 6;
  static constexpr int MaxStudyFolds = 10000;
  static constexpr int MaxAlternativePairs = 2;
  static constexpr size_t PIDDetectorsPerSpecies = 2;
  static constexpr int VetoOtherPair = 2;
  static constexpr int ClosestPair = 1;
  static constexpr double NoPartner = -0.5;
  static constexpr int PdgPion = static_cast<int>(PDG_t::kPiPlus);
  static constexpr int PdgKaon = static_cast<int>(PDG_t::kKPlus);
  static constexpr int PdgPhi = static_cast<int>(constants::physics::Pdg::kPhi);
  static constexpr int PdgKstar = static_cast<int>(constants::physics::Pdg::kK0Star892);
  static constexpr size_t TwoBodyDaughters = 2;
  static constexpr int IonCodeThreshold = 1000000000;
  static constexpr int IonZDivisor = 10000;
  static constexpr int IonZModulo = 1000;
  static constexpr float FT0MPercentileMax = 100.f;
  static constexpr size_t MinAxisSpecificationSize = 3;
  static constexpr double MaxUniformFT0MBins = 10000.;
  int resolvedF0Code = 0;
  std::vector<double> ft0mEdges;

  // BEGIN PID selection helpers: also compiled verbatim by the standalone regression test.
  enum class PIDMode : int {
    Legacy = 0,
    TPCWithTOFVeto = 1,
    TPCWithTOFRequired = 2,
    TPCOnly = 3,
    RadialWithTPCFallback = 4,
    RadialWithTPCCap = 5
  };
  struct PIDSelection {
    int mode = 0;
    float tpc = 3.f;
    float tof = 3.f;
    float combined = 3.f;
    float tpcWithTOF = -1.f;
    bool requireTOF = false;
    std::vector<float> momentumEdges;
    std::vector<float> momentumCuts;
  };

  static void validatePID(PIDSelection const& selection)
  {
    auto positive = [](float value) { return std::isfinite(value) && value > 0.f; };
    if (selection.mode < static_cast<int>(PIDMode::Legacy) || selection.mode > static_cast<int>(PIDMode::RadialWithTPCCap) ||
        !positive(selection.tpc) || !positive(selection.tof) || !positive(selection.combined) ||
        (selection.tpcWithTOF != -1.f && !positive(selection.tpcWithTOF))) {
      throw std::runtime_error("Invalid PID mode or nSigma threshold");
    }
    if (!selection.momentumEdges.empty() || !selection.momentumCuts.empty()) {
      if (selection.momentumCuts.size() != selection.momentumEdges.size() + 1 ||
          !std::all_of(selection.momentumEdges.begin(), selection.momentumEdges.end(), positive) ||
          !std::all_of(selection.momentumCuts.begin(), selection.momentumCuts.end(), positive) ||
          std::adjacent_find(selection.momentumEdges.begin(), selection.momentumEdges.end(), [](float a, float b) { return a >= b; }) != selection.momentumEdges.end()) {
        throw std::runtime_error("Invalid total-momentum PID profile: increasing positive edges and one more positive cut are required");
      }
    }
  }

  static PIDMode resolvedPIDMode(PIDSelection const& selection)
  {
    const auto mode = static_cast<PIDMode>(selection.mode);
    return mode == PIDMode::Legacy ? (selection.requireTOF ? PIDMode::TPCWithTOFRequired : PIDMode::TPCWithTOFVeto) : mode;
  }

  static float tpcPIDThreshold(PIDSelection const& selection, bool useMatchedCut, float momentum)
  {
    if (useMatchedCut && selection.tpcWithTOF > 0.f) {
      return selection.tpcWithTOF;
    }
    if (selection.momentumCuts.empty()) {
      return selection.tpc;
    }
    if (!std::isfinite(momentum) || momentum < 0.f) {
      return std::numeric_limits<float>::quiet_NaN();
    }
    const auto interval = static_cast<size_t>(std::upper_bound(selection.momentumEdges.begin(), selection.momentumEdges.end(), momentum) - selection.momentumEdges.begin());
    return selection.momentumCuts[interval];
  }

  static bool acceptPID(PIDSelection const& selection, float tpc, float tof, bool matched, float momentum)
  {
    if (!std::isfinite(tpc)) {
      return false;
    }
    const auto mode = resolvedPIDMode(selection);
    if (mode == PIDMode::TPCWithTOFRequired && !matched) {
      return false;
    }
    if (mode == PIDMode::TPCOnly) {
      return std::abs(tpc) < tpcPIDThreshold(selection, false, momentum);
    }
    if (mode == PIDMode::RadialWithTPCFallback && matched) {
      // This ALICE alternative deliberately has no separate TPC cap for matched tracks.
      return std::isfinite(tof) && static_cast<double>(tpc) * tpc + static_cast<double>(tof) * tof < static_cast<double>(selection.combined) * selection.combined;
    }
    if (!(std::abs(tpc) < tpcPIDThreshold(selection, matched, momentum))) {
      return false;
    }
    if (!matched) {
      return mode == PIDMode::TPCWithTOFVeto || mode == PIDMode::RadialWithTPCFallback || mode == PIDMode::RadialWithTPCCap;
    }
    if (!std::isfinite(tof)) {
      return false;
    }
    if (mode == PIDMode::RadialWithTPCCap) {
      // November-9 K* note: TPC cap AND radial cut; unmatched tracks use TPC only.
      return static_cast<double>(tpc) * tpc + static_cast<double>(tof) * tof < static_cast<double>(selection.combined) * selection.combined;
    }
    return (mode == PIDMode::TPCWithTOFVeto || mode == PIDMode::TPCWithTOFRequired) && std::abs(tof) < selection.tof;
  }

  static std::pair<bool, bool> resolvePIDOverlap(bool pionPass, bool kaonPass, bool rejectKaonCompatiblePion, bool rejectPionCompatibleKaon)
  {
    // Use both original decisions, so enabling both vetoes removes both ambiguous assignments.
    return {pionPass && !(rejectKaonCompatiblePion && kaonPass), kaonPass && !(rejectPionCompatibleKaon && pionPass)};
  }
  // END PID selection helpers.
  PIDSelection pionSelection{}, kaonSelection{};

  struct TruthInfo {
    int64_t id = -1;
    int collisionId = -1;
    int pdg = 0;
    double px = 0., py = 0., pz = 0.;
    bool primary = false;
    std::vector<std::pair<int64_t, int>> parents;
    // Keep parent links only for the optional same-event three-pion study.
    struct DecayLink {
      int64_t f0Id;
      int64_t parentId;
      int parentPdg;
    };
    std::vector<DecayLink> f0Ancestors;
    std::vector<std::pair<int64_t, int>> pionParents;
  };
  struct TrackCandidate {
    int64_t id = -1;
    int sign = 0;
    double px = 0., py = 0., pz = 0.;
    bool hasTOF = false;
    TruthInfo truth{};
    bool sharedClustersOK = true;
    [[nodiscard]] FourVector vector(double mass) const { return {px, py, pz, mass}; }
  };
  struct Event {
    std::vector<TrackCandidate> pions, kaons;
  };

  using MixingKey = std::tuple<int, int, int, int>;
  enum EventStage : int { Received = 1,
                          VertexAccepted = 2,
                          Sel8Accepted = 3,
                          InelAccepted = 4,
                          QualityAccepted = 5,
                          ActivityAccepted = 6,
                          NEventStages = ActivityAccepted };
  std::shared_ptr<TH1> eventSelection, eventStages, selectedEvents, ft0mStatusQA, mixPartners;
  std::shared_ptr<TH2> eventStagesByActivity, activityVsNPV, activityVsVertex, mixPartnersByActivity;
  std::array<std::shared_ptr<TH2>, 4> pidQA{};
  std::array<std::shared_ptr<TH3>, 4> pidQAByActivity{};
  // Joint maps are matched-track only; post-TPC marginals also include accepted unmatched tracks.
  std::array<std::array<std::shared_ptr<TH3>, 2>, 2> pidSelectionJoint{};
  std::array<std::shared_ptr<TH2>, 4> pidSelectionAfter{};
  std::array<std::shared_ptr<TH3>, 4> pidSelectionAfterByActivity{};
  std::shared_ptr<TH3> pidSelectionByActivity;
  std::shared_ptr<TH1> pidSelectionNonfinite;

  std::array<std::shared_ptr<THnSparse>, NMixClasses> dipionSpectra{};
  std::array<std::shared_ptr<THnSparse>, NMixClasses> f0PiMassSpectra{}, f0PiProxyMassSpectra{};
  std::array<std::array<std::shared_ptr<THnSparse>, NMixClasses>, NChannels> compactProxy{}, fullProxy{};
  std::array<std::array<std::array<std::shared_ptr<THnSparse>, NCharges>, NMixClasses>, NChannels> controls{};
  // Group plain histogram handles so the C++20 DPL visitor stays below its 100-member limit.
  struct MCRecoOutput {
    std::array<std::array<std::shared_ptr<TH2>, NTruthClasses>, NChannels> components{};
    std::array<std::shared_ptr<TH2>, NChannels> trueParent{}, ptResponse{}, proxyPtResponse{};
    std::shared_ptr<TH2> trueF0;
    std::array<std::array<std::shared_ptr<THnSparse>, NTruthClasses>, NChannels> componentsByActivity{};
    std::array<std::shared_ptr<THnSparse>, NChannels> trueParentByActivity{}, ptResponseByActivity{}, proxyPtResponseByActivity{};
    std::shared_ptr<THnSparse> trueF0ByActivity;
  } mcReco;
  enum class TripletTruth : int {
    OtherPions,
    TruePair,
    CommonParent,
    OtherPair,
    Misidentified,
    RepeatedLabel,
    Unmatched,
    Count
  };
  struct StudyMaps {
    std::array<std::shared_ptr<THnSparse>, NMixClasses> mass{}, gate{};
    std::array<std::shared_ptr<THn>, NMixClasses> q{}, pairing{}, dalitz{}, proxyQ{}, proxyPairing{};
    std::shared_ptr<THnSparse> massTruth, gateTruth, chainPdg;
    std::array<std::shared_ptr<THnSparse>, NMixClasses> massTruePair{}, gateTruePair{};
    std::shared_ptr<TH3> massResponse, ptResponse, gateResponse, proxyMassResponse, proxyPtResponse;
  };
  struct StudyOutput {
    StudyMaps reco, gen;
    std::shared_ptr<TH1> genPartners, genEvents, recoEvents, genFolds, recoFolds;
    std::map<MixingKey, std::deque<Event>> genPools;
  } studyOutput;

  bool studiesEnabled() const { return study.enableF0PiControls.value || study.enableKstarMassSplit.value; }

  enum GenSpectrum : size_t { GenDipion,
                              GenF0,
                              GenPhi,
                              GenPhiTrue,
                              GenKstar,
                              GenKstarTrue,
                              GenProxyPhi,
                              GenProxyPhiF0,
                              GenProxyKstar,
                              GenProxyKstarF0,
                              NGenSpectra };
  std::array<std::shared_ptr<TH2>, NGenSpectra> generated{};

  bool mixingEnabled() const { return mixDepth.value > 0; }
  bool channelEnabled(size_t channel) const { return channel == Phi ? enablePhiProxy.value : enableKstarProxy.value; }
  bool controlEnabled(size_t channel) const { return channel == Phi ? enablePhiControls.value : enableKstarControls.value; }
  static double bachelorMass(size_t channel) { return channel == Phi ? constants::physics::MassKaonCharged : constants::physics::MassPionCharged; }
  static int bachelorPdg(size_t channel) { return channel == Phi ? PdgKaon : PdgPion; }

  std::string recoName(std::string const& name) const
  {
    return useFT0M.value ? std::string("FT0M/").append(name) : name;
  }

  static int ft0mStatus(float percentile)
  {
    if (!std::isfinite(percentile)) {
      return 1;
    }
    if (percentile < 0.f) {
      return 2;
    }
    return percentile < FT0MPercentileMax ? 0 : 3;
  }

  static std::vector<double> resolveFT0MEdges(std::vector<double> const& specification)
  {
    if (specification.size() < MinAxisSpecificationSize ||
        !std::all_of(specification.begin(), specification.end(), [](double x) { return std::isfinite(x); })) {
      throw std::runtime_error("Invalid FT0M axis specification");
    }
    std::vector<double> edges;
    if (specification.front() == 0.) {
      edges.assign(specification.begin() + 1, specification.end());
    } else {
      const double bins = specification.front();
      if (specification.size() != MinAxisSpecificationSize || bins < 1. || bins > MaxUniformFT0MBins || std::floor(bins) != bins) {
        throw std::runtime_error("Invalid uniform FT0M axis specification");
      }
      for (int i = 0; i <= static_cast<int>(bins); ++i) {
        edges.push_back(specification[1] + (specification[2] - specification[1]) * i / bins);
      }
    }
    if (edges.front() != 0. || edges.back() != FT0MPercentileMax ||
        std::adjacent_find(edges.begin(), edges.end(), [](double a, double b) { return a >= b; }) != edges.end()) {
      throw std::runtime_error("FT0M classes must have increasing edges covering [0,100]");
    }
    return edges;
  }

  AxisSpec activityAxis(bool compact = false) const
  {
    if (useFT0M.value) {
      return AxisSpec{ft0mEdges, "FT0M percentile (MB>0), calibrated"};
    }
    return compact ? AxisSpec{proxyMultiplicityAxis, "N_{PV}(|#eta|<1), grouped"} : AxisSpec{multiplicityBins.value, 0., 200., "N_{PV}(|#eta|<1)"};
  }

  int ft0mClass(float percentile) const
  {
    if (ft0mStatus(percentile) != 0) {
      return -1;
    }
    return static_cast<int>(std::upper_bound(ft0mEdges.begin(), ft0mEdges.end(), percentile) - ft0mEdges.begin()) - 1;
  }

  MixingKey mixingKey(int run, float vertex, float mult, bool generatedLevel = false) const
  {
    const bool percentile = useFT0M.value && !generatedLevel;
    const int activityClass = percentile ? ft0mClass(mult) : 0;
    if (percentile && activityClass < 0) {
      throw std::runtime_error("Invalid FT0M event cannot enter a mixing pool");
    }
    const float width = percentile ? mixFT0MWidth.value : mixMultWidth.value;
    auto bin = [](float value, float binWidth) {
      const double index = std::floor(value / binWidth);
      if (!std::isfinite(index) || index < std::numeric_limits<int>::min() || index > std::numeric_limits<int>::max()) {
        throw std::runtime_error("Mixing coordinate cannot be represented by the configured bin width");
      }
      return static_cast<int>(index);
    };
    return {run, bin(vertex, mixZWidth.value), activityClass, bin(mult, width)};
  }

  void init(InitContext const&)
  {
    pionSelection = {.mode = pionPIDMode.value, .tpc = pionTPC.value, .tof = pionTOF.value, .combined = pionCombined.value, .tpcWithTOF = pionTPCWithTOF.value, .requireTOF = requireTOF.value, .momentumEdges = pionTPCMomentumEdges.value, .momentumCuts = pionTPCMomentumCuts.value};
    kaonSelection = {.mode = kaonPIDMode.value, .tpc = kaonTPC.value, .tof = kaonTOF.value, .combined = kaonCombined.value, .tpcWithTOF = kaonTPCWithTOF.value, .requireTOF = requireTOF.value, .momentumEdges = kaonTPCMomentumEdges.value, .momentumCuts = kaonTPCMomentumCuts.value};
    validatePID(pionSelection);
    validatePID(kaonSelection);
    if (doprocess && doprocessMCReco) {
      throw std::runtime_error("Enable either process (data) or processMCReco, never both");
    }
    if (mixDepth.value < 0 || !std::isfinite(mixZWidth.value) || mixZWidth.value <= 0.f ||
        !std::isfinite(mixMultWidth.value) || mixMultWidth.value <= 0.f ||
        !std::isfinite(mixFT0MWidth.value) || mixFT0MWidth.value <= 0.f ||
        vertexMax.value <= 0.f || trackPtMin.value < 0.f || trackEtaMax.value <= 0.f ||
        pionTPC.value <= 0.f || pionTOF.value <= 0.f || kaonTPC.value <= 0.f || kaonTOF.value <= 0.f ||
        dipionMassMin.value >= dipionMassMax.value || dipionYMax.value <= 0.f || proxyYMax.value <= 0.f ||
        multiplicityBins.value <= 0 || proxyDipionMassBins.value <= 0 || phiMassBins.value <= 0 || kstarMassBins.value <= 0 || mcF0PdgCode.value < 0) {
      throw std::runtime_error("Invalid F0PhiProxy configuration");
    }
    if (useFT0M.value) {
      ft0mEdges = resolveFT0MEdges(ft0mAxis.value);
    }
    validateStudies();
    if ((enableF0PiStudy.value || studiesEnabled()) && (!std::isfinite(f0PiYMax.value) || f0PiYMax.value <= 0.f)) {
      throw std::runtime_error("f0PiYMax must be finite and positive");
    }
    if (doprocess || doprocessMCReco) {
      if ((enablePhiProxy.value || enableKstarProxy.value) && !enableCompactProxy.value && !enableFullProxySparse.value) {
        throw std::runtime_error("Enable compact or full proxy output when a proxy channel is enabled");
      }
      bookReco();
    }
    if (doprocessMCReco || doprocessMCGen) {
      resolvedF0Code = mcF0PdgCode.value;
      if (resolvedF0Code == 0) {
        auto const* particle = pdgDB->GetParticle("f0_980");
        if (!particle) {
          throw std::runtime_error("f0_980 not found in O2 PDG service; configure mcF0PdgCode explicitly");
        }
        resolvedF0Code = particle->PdgCode();
      }
      bookMC();
    }
  }

  // Use only stable event identifiers. Keep split collisions from the same BC
  // together. The fold is removed before filling any histogram or mixing pool.
  int eventFold(int run, uint64_t globalBC) const
  {
    if (study.f0PiNFolds.value == 0) {
      return -1;
    }
    const auto key = globalBC ^ (static_cast<uint64_t>(run) << 32U);
    constexpr uint64_t Multiplier = 11400714819323198485ULL;
    const auto spread = (key * Multiplier) >> 32U;
    return static_cast<int>((spread * static_cast<uint64_t>(study.f0PiNFolds.value)) >> 32U);
  }

  void validateStudies() const
  {
    const auto& s = study;
    if (s.f0PiNFolds.value < 0 || s.f0PiNFolds.value == 1 || s.f0PiNFolds.value > MaxStudyFolds ||
        s.f0PiOmitFold.value < -1 || s.f0PiOmitFold.value >= s.f0PiNFolds.value ||
        (s.f0PiNFolds.value != 0 && !studiesEnabled())) {
      throw std::runtime_error("Fold resampling needs an enabled study, 2 to 10000 groups and a valid omitted group");
    }
    if (!studiesEnabled()) {
      return;
    }
    if (s.f0PiMinPartners.value < 0 || s.f0PiMinPartners.value > mixDepth.value ||
        !std::isfinite(s.f0PiMinDeltaR.value) || s.f0PiMinDeltaR.value < 0. ||
        !std::isfinite(s.f0PiMaxTPCSharedFraction.value) || s.f0PiMaxTPCSharedFraction.value > 1.) {
      throw std::runtime_error("Invalid study mixing requirement, angular separation or shared-cluster fraction");
    }
    if (!std::isfinite(s.f0PiGateMin.value) || !std::isfinite(s.f0PiGateMax.value) ||
        s.f0PiGateMin.value < F0PiMassMin || s.f0PiGateMin.value >= s.f0PiGateMax.value || s.f0PiGateMax.value > F0PiMassMax ||
        !std::isfinite(s.f0PiControlPtMax.value) || s.f0PiControlPtMax.value <= 0. ||
        !std::isfinite(s.f0PiQMinSame.value) || !std::isfinite(s.f0PiQMinOpposite.value) ||
        s.f0PiQMinSame.value < 0. || s.f0PiQMinOpposite.value < 0. ||
        s.f0PiPairingMode.value < 0 || s.f0PiPairingMode.value > VetoOtherPair ||
        !std::isfinite(s.f0PiPairMass.value) || !std::isfinite(s.f0PiPairHalfWidth.value) || s.f0PiPairHalfWidth.value <= 0. ||
        s.f0PiPairMass.value - s.f0PiPairHalfWidth.value < ControlDipionMin ||
        s.f0PiPairMass.value + s.f0PiPairHalfWidth.value > ControlDipionMax) {
      throw std::runtime_error("Invalid f0pi control gate, pT, qinv, pairing mode or dipion window");
    }
  }

  void bookStudies(StudyMaps& maps, bool gen, bool mc)
  {
    const auto name = [&](std::string const& key) { return gen ? "hMCGen" + key : recoName("h" + key); };
    const AxisSpec m3{80, F0PiMassMin, F0PiMassMax, "m_{3#pi} (GeV/c^{2})"};
    const AxisSpec m2{200, F0PiDipionMassMin, F0PiDipionMassMax, "m_{#pi#pi} (GeV/c^{2})"};
    const AxisSpec mProxy{kstarMassBins.value, 0.6, 1.4, "M_{proxy} (GeV/c^{2})"};
    const AxisSpec mProxyDipion{proxyDipionMassBins.value, 0.2, 1.7, "m_{#pi#pi} (GeV/c^{2})"};
    const AxisSpec pt3{proxyPtAxis, "p_{T}^{3#pi} (GeV/c)"};
    const AxisSpec ptProxy{proxyPtAxis, "p_{T}^{proxy} (GeV/c)"};
    const AxisSpec activity = gen ? AxisSpec{proxyMultiplicityAxis, "Generated primary N_{ch} (|#eta|<1)"} : activityAxis(true);
    const AxisSpec charge{3, -0.5, 2.5, "dipion: 0=unlike, 1=++, 2=--"};
    const AxisSpec bachelorSign{2, -1.5, 1.5, "bachelor charge"};
    const AxisSpec assignment{ControlCharges, -0.5, ControlCharges - 0.5, "2*dipion category + (positive bachelor)"};
    const AxisSpec region{GateRegions, -0.5, GateRegions - 0.5, "0=outside mass, 1=inside mass and y, 2=inside mass outside y"};
    const AxisSpec tag{static_cast<int>(TripletTruth::Count), -0.5, static_cast<int>(TripletTruth::Count) - 0.5, "0=other pions, 1=true f0, 2=chain, 3=alternative f0, 4=PID, 5=clone, 6=unmatched"};
    // Keep the high-occupancy QA maps small. Never put two continuous q axes on the full FT0M map.
    const AxisSpec studyMass{ControlMassBins, F0PiMassMin, F0PiMassMax, "m_{3#pi} (GeV/c^{2})"};
    const AxisSpec studyProxy{ControlMassBins, 0.6, 1.4, "M_{proxy} (GeV/c^{2})"};
    const AxisSpec studyPair{ControlDipionBins, ControlDipionMin, ControlDipionMax, "m_{#pi#pi} (GeV/c^{2})"};
    const std::vector<double> qEdges{-1., 0., 0.02, 0.04, 0.06, 0.10, 0.15, 0.20, 0.30, 0.50, 10.};
    const AxisSpec qSame{qEdges, "min q_{inv} of bachelor and like charge (GeV/c), negative=absent"};
    const AxisSpec qOpposite{qEdges, "min q_{inv} of bachelor and opposite charge (GeV/c), negative=absent"};
    const AxisSpec pairing{PairingClasses, -0.5, PairingClasses - 0.5, "0=no alt, 1/2=prefer/lose, 3/4=prefer/lose alt in W, 5=two alt in W"};
    const AxisSpec pairA{80, 0.2, 1.8, "m_{b,#pi} (opposite for ULS, lower for LS)"};
    const AxisSpec pairB{80, 0.2, 1.8, "m_{b,#pi} (like for ULS, higher for LS)"};
    auto& events = gen ? studyOutput.genEvents : studyOutput.recoEvents;
    events = histos.add<TH1>(name("StudyEvents").c_str(), "Study events after partner requirement, including empty candidates", HistType::kTH1D, {activity});
    if (study.f0PiNFolds.value > 0) {
      auto& folds = gen ? studyOutput.genFolds : studyOutput.recoFolds;
      folds = histos.add<TH1>(name("StudyFolds").c_str(), "Retained study events by run and BC fold", HistType::kTH1D, {{study.f0PiNFolds.value, -0.5, study.f0PiNFolds.value - 0.5}});
    }
    if (gen && mixingEnabled()) {
      studyOutput.genPartners = histos.add<TH1>("hMCGenStudyMixPartners", "Available generated mixing partners", HistType::kTH1D, {{101, -0.5, 100.5}});
    }
    for (size_t mix = 0; mix < NMixClasses; ++mix) {
      if (mix != 0 && !mixingEnabled()) {
        continue;
      }
      const std::string suffix = mix == 0 ? "SE" : "ME";
      auto sparse = [&](std::string const& key, std::vector<AxisSpec> const& axes) {
        return histos.add<THnSparse>(name(key + suffix).c_str(), "Raw assignments before background subtraction", HistType::kTHnSparseD, axes);
      };
      auto detail = [&](std::string const& key, std::vector<AxisSpec> const& axes) {
        if (!study.enableF0PiDetails.value) {
          return std::shared_ptr<THn>{};
        }
        return histos.add<THn>(name(key + suffix).c_str(), "Assignments below f0PiControlPtMax, inclusive in activity", HistType::kTHnD, axes);
      };
      if (study.enableF0PiControls.value) {
        maps.mass[mix] = sparse("F0PiControl", {m3, m2, pt3, activity, charge, bachelorSign});
        maps.q[mix] = detail("F0PiQ", {studyMass, studyPair, assignment, qSame, qOpposite});
        maps.pairing[mix] = detail("F0PiPairing", {studyMass, studyPair, assignment, pairing});
        maps.dalitz[mix] = detail("F0PiOtherMass", {studyMass, pairA, pairB, assignment});
      }
      if (study.enableKstarMassSplit.value) {
        maps.gate[mix] = sparse("KstarProxyMassSplit", {mProxy, ptProxy, mProxyDipion, activity, charge, region});
        maps.proxyQ[mix] = detail("KstarProxyQ", {studyProxy, studyPair, assignment, qSame, qOpposite});
        maps.proxyPairing[mix] = detail("KstarProxyPairing", {studyProxy, studyPair, assignment, pairing});
      }
    }
    if (!mc) {
      return;
    }
    auto truth = [&](std::string const& key, std::vector<AxisSpec> const& axes) {
      const auto fullName = gen ? "hMCGen" + key : recoName("hMCReco" + key);
      return histos.add<THnSparse>(fullName.c_str(), "Unweighted assignment counts, inclusive in activity", HistType::kTHnSparseD, axes);
    };
    if (study.enableF0PiControls.value) {
      maps.massTruth = truth("F0PiTruthSE", {m3, m2, pt3, charge, tag});
      maps.massTruePair[0] = truth("F0PiTruePairSE", {m3, m2, pt3});
      if (mixingEnabled()) {
        maps.massTruePair[1] = truth("F0PiTruePairME", {m3, m2, pt3});
      }
      maps.chainPdg = truth("F0PiParentSE", {m3, {10000000, -0.5, 9999999.5, "Absolute direct parent PDG"}, {2, -1.5, 1.5, "PDG sign"}});
      if (!gen) {
        maps.massResponse = histos.add<TH3>(recoName("hMCRecoF0PiMassResponse").c_str(), "Matched pions, true mass vs selected mass", HistType::kTH3D, {m3, m3, tag});
        maps.ptResponse = histos.add<TH3>(recoName("hMCRecoF0PiPtResponse").c_str(), "Matched pions, true pT vs selected pT", HistType::kTH3D, {pt3, pt3, tag});
      }
    }
    if (study.enableKstarMassSplit.value) {
      maps.gateTruth = truth("KstarProxySplitTruthSE", {mProxy, ptProxy, mProxyDipion, charge, region, tag});
      maps.gateTruePair[0] = truth("KstarProxySplitTruePairSE", {mProxy, ptProxy, mProxyDipion, region});
      if (mixingEnabled()) {
        maps.gateTruePair[1] = truth("KstarProxySplitTruePairME", {mProxy, ptProxy, mProxyDipion, region});
      }
      if (!gen) {
        maps.proxyMassResponse = histos.add<TH3>(recoName("hMCRecoKstarSplitMassResponse").c_str(), "Matched pions, true proxy mass vs selected proxy mass", HistType::kTH3D, {mProxy, mProxy, tag});
        maps.proxyPtResponse = histos.add<TH3>(recoName("hMCRecoKstarSplitPtResponse").c_str(), "Matched pions, true proxy pT vs selected proxy pT", HistType::kTH3D, {ptProxy, ptProxy, tag});
        maps.gateResponse = histos.add<TH3>(recoName("hMCRecoKstarGateResponse").c_str(), "Matched pions, true vs selected gate category", HistType::kTH3D, {region, region, tag});
      }
    }
  }

  void bookReco()
  {
    const AxisSpec massPi{300, 0.2, 1.7, "m_{#pi#pi} (GeV/c^{2})"};
    const AxisSpec compactMassPi{proxyDipionMassBins.value, 0.2, 1.7, "m_{#pi#pi} (GeV/c^{2})"};
    const AxisSpec pt{100, 0., 10., "p_{T} (GeV/c)"};
    const AxisSpec mult = activityAxis();
    const AxisSpec compactMult = activityAxis(true);
    const AxisSpec compactPt{proxyPtAxis, "proxy pair p_{T} (GeV/c), grouped"};
    const AxisSpec charge{3, -0.5, 2.5, "dipion: 0=unlike, 1=++, 2=--"};
    const AxisSpec bachelorCharge{2, -1.5, 1.5, "bachelor charge"};
    const AxisSpec tof{2, -0.5, 1.5, "bachelor has TOF"};
    eventSelection = histos.add<TH1>(recoName("hEventSelection").c_str(), "Received; selected including activity validity", HistType::kTH1D, {{2, 0.5, 2.5}});
    eventSelection->GetXaxis()->SetBinLabel(1, "Received");
    eventSelection->GetXaxis()->SetBinLabel(2, "Selected");
    const AxisSpec stages{NEventStages, 0.5, static_cast<double>(NEventStages) + 0.5, "Event selection stage"};
    eventStages = histos.add<TH1>(recoName("hEventSelectionSteps").c_str(), "Reconstructed event cut flow", HistType::kTH1D, {stages});
    eventStagesByActivity = histos.add<TH2>(recoName("hEventSelectionVsMultiplicity").c_str(), "Valid-activity collisions;activity;selection stage", HistType::kTH2D, {compactMult, stages});
    const std::array<const char*, NEventStages> stageNames{"Received", "Vertex", "sel8 or disabled", "INEL>0 or disabled", "Quality flags or disabled", "Valid activity selected"};
    for (int i = 0; i < NEventStages; ++i) {
      eventStages->GetXaxis()->SetBinLabel(i + 1, stageNames[i]);
      eventStagesByActivity->GetYaxis()->SetBinLabel(i + 1, stageNames[i]);
    }
    selectedEvents = histos.add<TH1>(recoName("hSelectedEvents").c_str(), "Selected collisions counted once, including zero-candidate events;activity;Events", HistType::kTH1D, {compactMult});
    activityVsNPV = histos.add<TH2>(recoName("hMultiplicityVsNPV").c_str(), "Selected collisions;activity;N_{PV}(|#eta|<1), overflow retained", HistType::kTH2D, {compactMult, {400, 0., 400.}});
    activityVsVertex = histos.add<TH2>(recoName("hMultiplicityVsVertex").c_str(), "Selected collisions;activity;vertex z (cm)", HistType::kTH2D, {compactMult, {100, -vertexMax.value, vertexMax.value}});
    auto estimator = histos.add<TH1>("hMultiplicityEstimator", "Configured reconstructed estimator;mode;Workers", HistType::kTH1D, {{2, -0.5, 1.5}});
    estimator->GetXaxis()->SetBinLabel(1, "NPV");
    estimator->GetXaxis()->SetBinLabel(2, "FT0M");
    estimator->Fill(useFT0M.value ? 1. : 0.);
    if (useFT0M.value) {
      ft0mStatusQA = histos.add<TH1>("FT0M/hPercentileStatus", "After base event selection;FT0M status;Events", HistType::kTH1D, {{4, -0.5, 3.5}});
      const std::array<const char*, 4> statusNames{"Valid [0,100)", "Nonfinite", "Below zero", "At or above 100"};
      for (size_t i = 0; i < statusNames.size(); ++i) {
        ft0mStatusQA->GetXaxis()->SetBinLabel(static_cast<int>(i + 1), statusNames[i]);
      }
    }
    if (mixingEnabled()) {
      mixPartnersByActivity = histos.add<TH2>(recoName("hMixPartnersVsMultiplicity").c_str(), "Available previous events;activity;mixing partners", HistType::kTH2D, {compactMult, {101, -0.5, 100.5}});
      mixPartners = histos.add<TH1>(recoName("hMixPartners").c_str(), "Mixing partners;N", HistType::kTH1D, {{101, -0.5, 100.5}});
    }
    if (enablePidQA.value) {
      const std::array<const char*, 4> names{"hPionTPC", "hPionTOF", "hKaonTPC", "hKaonTOF"};
      for (size_t i = 0; i < names.size(); ++i) {
        pidQA[i] = histos.add<TH2>(recoName(names[i]).c_str(), "Quality-selected tracks, before PID;pT;nSigma", HistType::kTH2F, {pt, {100, -10., 10.}});
        if (useFT0M.value) {
          const std::string name = std::string(names[i]).append("ByMultiplicity");
          pidQAByActivity[i] = histos.add<TH3>(recoName(name).c_str(), "Quality-selected tracks, before PID;pT;nSigma;FT0M percentile", HistType::kTH3F, {pt, {100, -10., 10.}, compactMult});
        }
      }
    }
    if (enablePidSelectionQA.value) {
      const AxisSpec pidPt{std::vector<double>{0., 0.15, 0.3, 0.5, 0.8, 1., 1.5, 2., 3., 4., 6., 10., 20.}, "track p_{T} (GeV/c); overflow retained"};
      const AxisSpec pidNSigmaTPC{60, -6., 6., "TPC n#sigma; flow retained"};
      const AxisSpec pidNSigmaTOF{60, -6., 6., "TOF n#sigma; flow retained"};
      const std::array<std::array<const char*, 2>, 2> jointNames{{{"hPionTPCvsTOFBeforePID", "hPionTPCvsTOFAfterPID"}, {"hKaonTPCvsTOFBeforePID", "hKaonTPCvsTOFAfterPID"}}};
      for (size_t species = 0; species < jointNames.size(); ++species) {
        for (size_t stage = 0; stage < jointNames[species].size(); ++stage) {
          pidSelectionJoint[species][stage] = histos.add<TH3>(recoName(jointNames[species][stage]).c_str(), stage == 0 ? "Matched quality tracks with finite TPC/TOF, before species PID" : "Matched accepted tracks with finite TPC/TOF, after species PID", HistType::kTH3F, {pidPt, pidNSigmaTPC, pidNSigmaTOF});
          pidSelectionJoint[species][stage]->Sumw2();
        }
      }
      const std::array<const char*, 4> afterNames{"hPionTPCAfterPID", "hPionTOFAfterPID", "hKaonTPCAfterPID", "hKaonTOFAfterPID"};
      for (size_t index = 0; index < afterNames.size(); ++index) {
        const AxisSpec& response = index % PIDDetectorsPerSpecies == 0 ? pidNSigmaTPC : pidNSigmaTOF;
        pidSelectionAfter[index] = histos.add<TH2>(recoName(afterNames[index]).c_str(), "After final species PID; TPC all accepted, TOF matched accepted;track pT;nSigma", HistType::kTH2F, {pidPt, response});
        pidSelectionAfter[index]->Sumw2();
        if (useFT0M.value) {
          const std::string name = std::string(afterNames[index]).append("ByMultiplicity");
          pidSelectionAfterByActivity[index] = histos.add<TH3>(recoName(name).c_str(), "After final species PID; TPC all accepted, TOF matched accepted", HistType::kTH3F, {pidPt, response, compactMult});
          pidSelectionAfterByActivity[index]->Sumw2();
        }
      }
      const AxisSpec selectionStage{7, -0.5, 6.5, "PID decision category (not exclusive)"};
      pidSelectionByActivity = histos.add<TH3>(recoName("hPIDSelectionByActivity").c_str(), "Track-level PID decisions;track pT;activity;decision category", HistType::kTH3D, {pidPt, compactMult, selectionStage});
      pidSelectionByActivity->Sumw2();
      const std::array<const char*, 7> selectionNames{"Quality", "TOF matched", "Pion accepted (final)", "Kaon accepted (final)", "Both accepted (final)", "Neither accepted (final)", "Both accepted before ambiguity veto"};
      for (size_t index = 0; index < selectionNames.size(); ++index) {
        pidSelectionByActivity->GetZaxis()->SetBinLabel(static_cast<int>(index + 1), selectionNames[index]);
      }
      pidSelectionNonfinite = histos.add<TH1>(recoName("hPIDSelectionNonfinite").c_str(), "Nonfinite responses excluded from numerical PID QA;response;Tracks", HistType::kTH1D, {{5, -0.5, 4.5}});
      pidSelectionNonfinite->Sumw2();
      const std::array<const char*, 5> nonfiniteNames{"Track pT", "Pion TPC", "Pion TOF (matched)", "Kaon TPC", "Kaon TOF (matched)"};
      for (size_t index = 0; index < nonfiniteNames.size(); ++index) {
        pidSelectionNonfinite->GetXaxis()->SetBinLabel(static_cast<int>(index + 1), nonfiniteNames[index]);
      }
    }
    const std::array<const char*, NMixClasses> dipionNames{"hDipionSE", "hDipionME"};
    for (size_t mix = 0; mix < dipionNames.size(); ++mix) {
      if (mix != 0 && !mixingEnabled()) {
        continue;
      }
      dipionSpectra[mix] = histos.add<THnSparse>(recoName(dipionNames[mix]).c_str(), "Dipion SE or raw ME", HistType::kTHnSparseF, {massPi, pt, mult, charge});
    }
    if (enableF0PiStudy.value) {
      const AxisSpec massThreePions{80, F0PiMassMin, F0PiMassMax, "m_{3#pi} (GeV/c^{2})"};
      const AxisSpec massStudyDipion{200, F0PiDipionMassMin, F0PiDipionMassMax, "m_{#pi#pi} (GeV/c^{2})"};
      const AxisSpec ptThreePions{proxyPtAxis, "three-pion p_{T} (GeV/c), grouped"};
      const AxisSpec massKstarProxy{60, 0.6, 1.2, "m_{(f_{0}/2)#pi} (GeV/c^{2})"};
      const std::array<const char*, NMixClasses> f0PiNames{"hF0PiMassSE", "hF0PiMassME"};
      const std::array<const char*, NMixClasses> f0PiProxyNames{"hF0PiVsKstarProxySE", "hF0PiVsKstarProxyME"};
      for (size_t mix = 0; mix < NMixClasses; ++mix) {
        if (mix != 0 && !mixingEnabled()) {
          continue;
        }
        f0PiMassSpectra[mix] = histos.add<THnSparse>(recoName(f0PiNames[mix]).c_str(), "Three-pion counts by dipion assignment", HistType::kTHnSparseD, {massThreePions, massStudyDipion, ptThreePions, compactMult, charge, bachelorCharge});
        f0PiProxyMassSpectra[mix] = histos.add<THnSparse>(recoName(f0PiProxyNames[mix]).c_str(), "Three-pion and Kstar proxy masses for unlike-sign dipions passing both selections", HistType::kTHnSparseD, {massThreePions, massStudyDipion, massKstarProxy, compactPt});
      }
    }
    if (studiesEnabled()) {
      bookStudies(studyOutput.reco, false, doprocessMCReco);
    }
    const std::array<std::array<const char*, NMixClasses>, NChannels> compactNames{{{"hProxyCompactSE", "hProxyCompactME"}, {"hKstarProxyCompactSE", "hKstarProxyCompactME"}}};
    const std::array<std::array<const char*, NMixClasses>, NChannels> fullNames{{{"hProxySE", "hProxyME"}, {"hKstarProxySE", "hKstarProxyME"}}};
    const std::array<std::array<std::array<const char*, NCharges>, NMixClasses>, NChannels> controlNames{{{{{"hPhiKK", "hPhiKKLikePP", "hPhiKKLikeMM"}, {"hPhiKKMixed", "hPhiKKMixedLikePP", "hPhiKKMixedLikeMM"}}},
                                                                                                          {{{"hKstarKPi", "hKstarKPiLikePP", "hKstarKPiLikeMM"}, {"hKstarKPiMixed", "hKstarKPiMixedLikePP", "hKstarKPiMixedLikeMM"}}}}};
    for (size_t channel = 0; channel < NChannels; ++channel) {
      const AxisSpec mass = channel == Phi ? AxisSpec{phiMassBins.value, 0.9, 1.5, "m_{K,proxy K} (GeV/c^{2})"} : AxisSpec{kstarMassBins.value, 0.6, 1.4, "m_{K,proxy #pi} (GeV/c^{2})"};
      for (size_t mix = 0; mix < NMixClasses; ++mix) {
        if (mix != 0 && !mixingEnabled()) {
          continue;
        }
        if (channelEnabled(channel)) {
          // The measured dipion mass is retained; a mass window is not an f0 tag.
          if (enableCompactProxy.value) {
            compactProxy[channel][mix] = histos.add<THnSparse>(recoName(compactNames[channel][mix]).c_str(), "Grouped-pT/multiplicity proxy; no constituent charge is measured", HistType::kTHnSparseF, {mass, compactPt, compactMassPi, compactMult, charge, bachelorCharge, tof});
          }
          if (enableFullProxySparse.value) {
            fullProxy[channel][mix] = histos.add<THnSparse>(recoName(fullNames[channel][mix]).c_str(), "Diagnostic full proxy", HistType::kTHnSparseF, {mass, pt, massPi, mult, charge, bachelorCharge, tof});
          }
        }
        if (controlEnabled(channel)) {
          for (size_t sign = 0; sign < NCharges; ++sign) {
            controls[channel][mix][sign] = histos.add<THnSparse>(recoName(controlNames[channel][mix][sign]).c_str(), "Standard control SE or raw ME", HistType::kTHnSparseF, {mass, pt, mult});
          }
        }
      }
    }
  }

  void fillPIDSelectionQA(float trackPt, float activity, bool matched,
                          float pionTPCValue, float pionTOFValue, float kaonTPCValue, float kaonTOFValue,
                          bool pionPIDAccepted, bool kaonPIDAccepted, bool pionAccepted, bool kaonAccepted)
  {
    if (!enablePidSelectionQA.value) {
      return;
    }
    if (!std::isfinite(trackPt)) {
      pidSelectionNonfinite->Fill(0.);
      return;
    }
    pidSelectionByActivity->Fill(trackPt, activity, 0.);
    if (matched) {
      pidSelectionByActivity->Fill(trackPt, activity, 1.);
    }
    if (pionAccepted) {
      pidSelectionByActivity->Fill(trackPt, activity, 2.);
    }
    if (kaonAccepted) {
      pidSelectionByActivity->Fill(trackPt, activity, 3.);
    }
    if (pionAccepted && kaonAccepted) {
      pidSelectionByActivity->Fill(trackPt, activity, 4.);
    }
    if (!pionAccepted && !kaonAccepted) {
      pidSelectionByActivity->Fill(trackPt, activity, 5.);
    }
    if (pionPIDAccepted && kaonPIDAccepted) {
      pidSelectionByActivity->Fill(trackPt, activity, 6.);
    }
    const std::array<float, 2> tpcValues{pionTPCValue, kaonTPCValue};
    const std::array<float, 2> tofValues{pionTOFValue, kaonTOFValue};
    const std::array<bool, 2> accepted{pionAccepted, kaonAccepted};
    for (size_t species = 0; species < accepted.size(); ++species) {
      const bool finiteTPC = std::isfinite(tpcValues[species]);
      const bool finiteTOF = matched && std::isfinite(tofValues[species]);
      const size_t tpcIndex = 2 * species;
      const size_t tofIndex = tpcIndex + 1;
      if (!finiteTPC) {
        pidSelectionNonfinite->Fill(static_cast<double>(tpcIndex + 1));
      }
      if (matched && !finiteTOF) {
        pidSelectionNonfinite->Fill(static_cast<double>(tofIndex + 1));
      }
      if (finiteTPC && finiteTOF) {
        pidSelectionJoint[species][0]->Fill(trackPt, tpcValues[species], tofValues[species]);
        if (accepted[species]) {
          pidSelectionJoint[species][1]->Fill(trackPt, tpcValues[species], tofValues[species]);
        }
      }
      if (!accepted[species]) {
        continue;
      }
      auto fillAfter = [&](size_t index, float value) {
        pidSelectionAfter[index]->Fill(trackPt, value);
        if (pidSelectionAfterByActivity[index]) {
          pidSelectionAfterByActivity[index]->Fill(trackPt, value, activity);
        }
      };
      if (finiteTPC) {
        fillAfter(tpcIndex, tpcValues[species]);
      }
      if (finiteTOF) {
        fillAfter(tofIndex, tofValues[species]);
      }
    }
  }

  void bookMC()
  {
    const AxisSpec pt{100, 0., 10., "pair pT (GeV/c)"};
    const AxisSpec pionMass{300, 0.2, 1.7, "dipion mass (GeV/c2)"};
    const std::array<AxisSpec, NChannels> mass{AxisSpec{phiMassBins.value, 0.9, 1.5, "KK mass (GeV/c2)"}, AxisSpec{kstarMassBins.value, 0.6, 1.4, "K pi mass (GeV/c2)"}};
    if (doprocessMCGen) {
      if (studiesEnabled()) {
        bookStudies(studyOutput.gen, true, true);
      }
      histos.add("hMCGenEventSelection", "Generated events;1=all,2=vertex,3=truth INEL>0", HistType::kTH1D, {{3, 0.5, 3.5}});
      const std::array<const char*, NGenSpectra> names{"hMCGenDipion", "hMCGenTrueF0", "hMCGenPhiKK", "hMCGenTruePhi", "hMCGenKstarKPi", "hMCGenTrueKstar", "hMCGenProxyPhi", "hMCGenProxyPhiTrueF0", "hMCGenProxyKstar", "hMCGenProxyKstarTrueF0"};
      for (size_t i = 0; i < names.size(); ++i) {
        const AxisSpec axis = i <= GenF0 ? pionMass : (i == GenKstar || i == GenKstarTrue || i >= GenProxyKstar ? mass[Kstar] : mass[Phi]);
        generated[i] = histos.add<TH2>(names[i], "Generated unweighted fiducial spectrum; no detector FT0M selection", HistType::kTH2D, {axis, pt}, true);
      }
    }
    if (doprocessMCReco) {
      mcReco.trueF0 = histos.add<TH2>(recoName("hMCRecoTrueF0").c_str(), "Selected common-parent f0 -> pi pi", HistType::kTH2D, {pionMass, pt}, true);
      if (useFT0M.value) {
        mcReco.trueF0ByActivity = histos.add<THnSparse>("FT0M/hMCRecoTrueF0ByMultiplicity", "Selected common-parent f0;dipion mass;pair pT;FT0M percentile", HistType::kTHnSparseD, {pionMass, pt, activityAxis(true)}, true);
      }
      const std::array<const char*, NChannels> channelNames{"Phi", "Kstar"};
      const std::array<const char*, NTruthClasses> classNames{"TrueF0", "Combinatorial", "MisID", "Unmatched"};
      for (size_t channel = 0; channel < NChannels; ++channel) {
        if (channelEnabled(channel)) {
          for (size_t category = 0; category < classNames.size(); ++category) {
            const std::string name = std::string("hMCRecoProxy").append(channelNames[channel]).append(classNames[category]);
            mcReco.components[channel][category] = histos.add<TH2>(recoName(name).c_str(), "Exclusive proxy truth component; not a coalescence ancestry tag", HistType::kTH2D, {mass[channel], pt}, true);
            if (useFT0M.value) {
              mcReco.componentsByActivity[channel][category] = histos.add<THnSparse>(recoName(std::string(name).append("ByMultiplicity")).c_str(), "Exclusive proxy truth component; not coalescence ancestry", HistType::kTHnSparseD, {mass[channel], pt, activityAxis(true)}, true);
            }
          }
          const std::string name = std::string("hMCRecoProxy").append(channelNames[channel]).append("PtResponse");
          mcReco.proxyPtResponse[channel] = histos.add<TH2>(recoName(name).c_str(), "Primary true f0 daughters and true bachelor;generated proxy pair pT;reconstructed proxy pair pT", HistType::kTH2D, {pt, pt}, true);
          if (useFT0M.value) {
            mcReco.proxyPtResponseByActivity[channel] = histos.add<THnSparse>(recoName(std::string(name).append("ByMultiplicity")).c_str(), "Selected true-f0 proxy response;generated pair pT;reconstructed pair pT;FT0M percentile", HistType::kTHnSparseD, {pt, pt, activityAxis(true)}, true);
          }
        }
        if (controlEnabled(channel)) {
          const std::string truthName = std::string("hMCRecoTrue").append(channelNames[channel]);
          const std::string responseName = std::string("hMCReco").append(channelNames[channel]).append("PtResponse");
          mcReco.trueParent[channel] = histos.add<TH2>(recoName(truthName).c_str(), "Selected exact common-parent standard control", HistType::kTH2D, {mass[channel], pt}, true);
          mcReco.ptResponse[channel] = histos.add<TH2>(recoName(responseName).c_str(), "Selected standard control;generated pair pT;reconstructed pair pT", HistType::kTH2D, {pt, pt}, true);
          if (useFT0M.value) {
            mcReco.trueParentByActivity[channel] = histos.add<THnSparse>(recoName(std::string(truthName).append("ByMultiplicity")).c_str(), "Selected exact common-parent standard control", HistType::kTHnSparseD, {mass[channel], pt, activityAxis(true)}, true);
            mcReco.ptResponseByActivity[channel] = histos.add<THnSparse>(recoName(std::string(responseName).append("ByMultiplicity")).c_str(), "Selected standard response;generated pair pT;reconstructed pair pT;FT0M percentile", HistType::kTHnSparseD, {pt, pt, activityAxis(true)}, true);
          }
        }
      }
    }
  }

  static void fillSparse(std::shared_ptr<THnSparse> const& histogram, std::initializer_list<double> coordinates)
  {
    if (histogram) {
      histogram->Fill(coordinates.begin());
    }
  }

  static int chargeCategory(int a, int b) { return a != b ? 0 : (a > 0 ? 1 : 2); }
  static FourVector constituent(FourVector const& dipion)
  {
    return {ProxyMomentumScale * dipion.Px(), ProxyMomentumScale * dipion.Py(), ProxyMomentumScale * dipion.Pz(), constants::physics::MassKaonCharged};
  }
  int chargeFromPdg(int code) const
  {
    const int absolute = std::abs(code);
    if (absolute >= IonCodeThreshold) {
      const int z = (absolute / IonZDivisor) % IonZModulo;
      return code > 0 ? z : -z;
    }
    if (auto const* particle = pdgDB->GetParticle(code)) {
      return static_cast<int>(std::lround(particle->Charge() / 3.));
    }
    return 0;
  }
  template <typename TParticle>
  TruthInfo particleTruth(TParticle const& particle) const
  {
    TruthInfo truth{.id = particle.globalIndex(), .collisionId = particle.mcCollisionId(), .pdg = particle.pdgCode(), .px = particle.px(), .py = particle.py(), .pz = particle.pz(), .primary = particle.isPhysicalPrimary(), .parents = {}, .f0Ancestors = {}, .pionParents = {}};
    for (auto const& mother : particle.template mothers_as<aod::McParticles>()) {
      const int code = std::abs(mother.pdgCode());
      const bool trackParent = code == resolvedF0Code || code == PdgPhi || code == PdgKstar;
      const bool studyPion = studiesEnabled() && std::abs(truth.pdg) == PdgPion;
      if (mother.mcCollisionId() != truth.collisionId || (!trackParent && !studyPion) ||
          mother.template daughters_as<aod::McParticles>().size() != TwoBodyDaughters) {
        continue;
      }
      if (trackParent) {
        truth.parents.emplace_back(mother.globalIndex(), code);
      }
      if (studyPion) {
        truth.pionParents.emplace_back(mother.globalIndex(), mother.pdgCode());
        if (code == resolvedF0Code) {
          for (auto const& parent : mother.template mothers_as<aod::McParticles>()) {
            if (parent.mcCollisionId() == truth.collisionId && parent.template daughters_as<aod::McParticles>().size() == TwoBodyDaughters) {
              truth.f0Ancestors.push_back({.f0Id = mother.globalIndex(), .parentId = parent.globalIndex(), .parentPdg = parent.pdgCode()});
            }
          }
        }
      }
    }
    return truth;
  }
  template <typename TTrack>
  TruthInfo trackTruth(TTrack const& track, int collisionId) const
  {
    if (collisionId < 0 || !track.has_mcParticle()) {
      return {};
    }
    auto particle = track.template mcParticle_as<aod::McParticles>();
    return particle.mcCollisionId() == collisionId ? particleTruth(particle) : TruthInfo{};
  }
  static bool commonParent(TruthInfo const& first, TruthInfo const& second, int parentCode)
  {
    if (first.id < 0 || second.id < 0 || first.id == second.id || first.collisionId != second.collisionId) {
      return false;
    }
    return std::any_of(first.parents.begin(), first.parents.end(), [&second, parentCode](auto const& parent) {
      return parent.second == parentCode && std::find(second.parents.begin(), second.parents.end(), parent) != second.parents.end();
    });
  }
  static bool identified(TrackCandidate const& candidate, int positiveCode)
  {
    return candidate.truth.id >= 0 && candidate.truth.pdg == candidate.sign * positiveCode;
  }
  bool trueF0(TrackCandidate const& daughterA, TrackCandidate const& daughterB) const
  {
    return daughterA.sign != daughterB.sign && identified(daughterA, PdgPion) && identified(daughterB, PdgPion) && commonParent(daughterA.truth, daughterB.truth, resolvedF0Code);
  }
  static double truthPairPt(TruthInfo const& first, TruthInfo const& second)
  {
    return std::hypot(first.px + second.px, first.py + second.py);
  }
  size_t proxyTruthClass(TrackCandidate const& first, TrackCandidate const& second, TrackCandidate const& bachelor, size_t channel) const
  {
    if (first.truth.id < 0 || second.truth.id < 0 || bachelor.truth.id < 0 ||
        first.truth.collisionId != second.truth.collisionId || first.truth.collisionId != bachelor.truth.collisionId) {
      return NTruthClasses - 1;
    }
    if (!identified(first, PdgPion) || !identified(second, PdgPion) || !identified(bachelor, bachelorPdg(channel))) {
      return 2;
    }
    const bool distinctBachelor = bachelor.truth.id != first.truth.id && bachelor.truth.id != second.truth.id;
    return distinctBachelor && trueF0(first, second) ? 0 : 1;
  }

  void fillProxy(FourVector const& dipion, TrackCandidate const& first, TrackCandidate const& second,
                 std::vector<TrackCandidate> const& bachelors, float mult, bool mixed, size_t channel, bool mc = false)
  {
    if (!channelEnabled(channel)) {
      return;
    }
    const FourVector proxy = constituent(dipion);
    const int category = chargeCategory(first.sign, second.sign);
    const auto mix = static_cast<size_t>(mixed);
    for (auto const& bachelor : bachelors) {
      if (!mixed && (bachelor.id == first.id || bachelor.id == second.id)) {
        continue;
      }
      const auto pair = proxy + bachelor.vector(bachelorMass(channel));
      if (std::abs(pair.Rapidity()) >= proxyYMax.value) {
        continue;
      }
      // Neutral dipion: one entry per bachelor. There is no measured proxy-kaon charge.
      fillSparse(compactProxy[channel][mix], {pair.M(), pair.Pt(), dipion.M(), mult, static_cast<double>(category), static_cast<double>(bachelor.sign), static_cast<double>(bachelor.hasTOF)});
      fillSparse(fullProxy[channel][mix], {pair.M(), pair.Pt(), dipion.M(), mult, static_cast<double>(category), static_cast<double>(bachelor.sign), static_cast<double>(bachelor.hasTOF)});
      if (mc && !mixed) {
        const size_t truthClass = proxyTruthClass(first, second, bachelor, channel);
        mcReco.components[channel][truthClass]->Fill(pair.M(), pair.Pt());
        fillSparse(mcReco.componentsByActivity[channel][truthClass], {pair.M(), pair.Pt(), mult});
        if (truthClass == 0 && first.truth.primary && second.truth.primary && bachelor.truth.primary &&
            bachelor.truth.id != first.truth.id && bachelor.truth.id != second.truth.id) {
          const double px = ProxyMomentumScale * (first.truth.px + second.truth.px) + bachelor.truth.px;
          const double py = ProxyMomentumScale * (first.truth.py + second.truth.py) + bachelor.truth.py;
          mcReco.proxyPtResponse[channel]->Fill(std::hypot(px, py), pair.Pt());
          fillSparse(mcReco.proxyPtResponseByActivity[channel], {std::hypot(px, py), pair.Pt(), mult});
        }
      }
    }
  }

  void fillControlPair(TrackCandidate const& first, TrackCandidate const& second, float mult, bool mixed, size_t channel, bool mc = false)
  {
    if ((!mixed && first.id == second.id) || !controlEnabled(channel)) {
      return;
    }
    const auto pair = first.vector(constants::physics::MassKaonCharged) + second.vector(bachelorMass(channel));
    if (std::abs(pair.Rapidity()) >= proxyYMax.value) {
      return;
    }
    const auto mix = static_cast<size_t>(mixed);
    fillSparse(controls[channel][mix][chargeCategory(first.sign, second.sign)], {pair.M(), pair.Pt(), mult});
    const int parent = channel == Phi ? PdgPhi : PdgKstar;
    if (mc && !mixed && first.sign != second.sign && identified(first, PdgKaon) && identified(second, bachelorPdg(channel)) && commonParent(first.truth, second.truth, parent)) {
      mcReco.trueParent[channel]->Fill(pair.M(), pair.Pt());
      mcReco.ptResponse[channel]->Fill(truthPairPt(first.truth, second.truth), pair.Pt());
      fillSparse(mcReco.trueParentByActivity[channel], {pair.M(), pair.Pt(), mult});
      fillSparse(mcReco.ptResponseByActivity[channel], {truthPairPt(first.truth, second.truth), pair.Pt(), mult});
    }
  }
  void fillControls(Event const& event, std::deque<Event> const& pool, float mult, bool mc)
  {
    for (size_t i = 0; i < event.kaons.size(); ++i) {
      auto const& kaon = event.kaons[i];
      if (enablePhiControls.value) {
        for (size_t j = i + 1; j < event.kaons.size(); ++j) {
          fillControlPair(kaon, event.kaons[j], mult, false, Phi, mc);
        }
      }
      if (enableKstarControls.value) {
        for (auto const& pion : event.pions) {
          fillControlPair(kaon, pion, mult, false, Kstar, mc);
        }
      }
      for (auto const& previous : pool) {
        if (enablePhiControls.value) {
          for (auto const& other : previous.kaons) {
            fillControlPair(kaon, other, mult, true, Phi);
          }
        }
        if (enableKstarControls.value) {
          for (auto const& pion : previous.pions) {
            fillControlPair(kaon, pion, mult, true, Kstar);
          }
        }
      }
    }
    if (enableKstarControls.value) {
      // Both K(current)-pi(previous) and K(previous)-pi(current) are included.
      for (auto const& previous : pool) {
        for (auto const& kaon : previous.kaons) {
          for (auto const& pion : event.pions) {
            fillControlPair(kaon, pion, mult, true, Kstar);
          }
        }
      }
    }
  }

  struct PairTests {
    double qSame = NoPartner, qOpposite = NoPartner;
    double massA = 0., massB = 0.;
    int pairing = 0;
    bool preferred = true;
    int alternativesInWindow = 0;
  };

  bool separated(TrackCandidate const& daughter, TrackCandidate const& bachelor) const
  {
    if (study.f0PiMinDeltaR.value == 0.) {
      return true;
    }
    const auto d = daughter.vector(constants::physics::MassPionCharged);
    const auto b = bachelor.vector(constants::physics::MassPionCharged);
    const double dPhi = std::atan2(d.Px() * b.Py() - d.Py() * b.Px(), d.Px() * b.Px() + d.Py() * b.Py());
    return std::hypot(d.Eta() - b.Eta(), dPhi) >= study.f0PiMinDeltaR.value;
  }

  static double relativeMomentum(FourVector const& pair)
  {
    // Equal pion mass hypotheses: -(p1-p2)^2 = (p1+p2)^2 - 4*m_pi^2.
    constexpr double PionMass = constants::physics::MassPionCharged;
    return std::sqrt(std::max(0., pair.M2() - 4. * PionMass * PionMass));
  }

  bool inPairWindow(double mass) const
  {
    return mass >= study.f0PiPairMass.value - study.f0PiPairHalfWidth.value &&
           mass < study.f0PiPairMass.value + study.f0PiPairHalfWidth.value;
  }

  int gateRegion(FourVector const& triplet) const
  {
    if (triplet.M() < study.f0PiGateMin.value || triplet.M() >= study.f0PiGateMax.value) {
      return 0;
    }
    return std::abs(triplet.Rapidity()) < f0PiYMax.value ? 1 : 2;
  }

  // The competing assignment must pass the same pair and system requirements.
  // For a mixed candidate it is a kinematic comparison only. Never promote a
  // mixed pair into a seed or compare the bachelor id to a track from another event.
  PairTests pairTests(TrackCandidate const& first, TrackCandidate const& second, TrackCandidate const& bachelor,
                      FourVector const& pion, double seedMass, bool proxyStudy, bool mixed) const
  {
    PairTests tests;
    const auto a = first.vector(constants::physics::MassPionCharged) + pion;
    const auto b = second.vector(constants::physics::MassPionCharged) + pion;
    const bool unlike = first.sign != second.sign;
    const bool firstOpposite = first.sign != bachelor.sign;
    const bool reverse = unlike ? !firstOpposite : a.M() > b.M();
    tests.massA = reverse ? b.M() : a.M();
    tests.massB = reverse ? a.M() : b.M();
    int eligible = 0;
    auto inspect = [&](FourVector const& other, TrackCandidate const& daughter, TrackCandidate const& remaining) {
      const auto q = relativeMomentum(other);
      const bool same = daughter.sign == bachelor.sign;
      auto& minQ = same ? tests.qSame : tests.qOpposite;
      if (minQ < 0. || q < minQ) {
        minQ = q;
      }
      if (same || std::abs(other.Rapidity()) >= dipionYMax.value) {
        return;
      }
      const double m = other.M();
      if (proxyStudy) {
        if (m < dipionMassMin.value || m >= dipionMassMax.value ||
            std::abs((constituent(other) + remaining.vector(constants::physics::MassPionCharged)).Rapidity()) >= proxyYMax.value) {
          return;
        }
      } else if (m < F0PiDipionMassMin || m >= F0PiDipionMassMax) {
        return;
      }
      ++eligible;
      if (inPairWindow(m)) {
        ++tests.alternativesInWindow;
      }
      const auto delta = std::abs(m - study.f0PiPairMass.value);
      const auto seedDelta = std::abs(seedMass - study.f0PiPairMass.value);
      // Break exact SE ties consistently under interchange of the two assignments.
      if (unlike && (delta < seedDelta || (!mixed && delta == seedDelta && remaining.id < bachelor.id))) {
        tests.preferred = false;
      }
    };
    inspect(a, first, second);
    inspect(b, second, first);
    if (eligible > 0) {
      tests.pairing = (tests.alternativesInWindow > 0 ? 3 : 1) + static_cast<int>(!tests.preferred);
      if (tests.alternativesInWindow == MaxAlternativePairs) {
        tests.pairing = PairingClasses - 1;
      }
    }
    return tests;
  }

  bool acceptsStudy(PairTests const& tests) const
  {
    if ((tests.qSame >= 0. && tests.qSame < study.f0PiQMinSame.value) ||
        (tests.qOpposite >= 0. && tests.qOpposite < study.f0PiQMinOpposite.value)) {
      return false;
    }
    if (study.f0PiPairingMode.value == ClosestPair) {
      return tests.preferred;
    }
    return study.f0PiPairingMode.value != VetoOtherPair || tests.alternativesInWindow == 0;
  }

  struct TripletMatch {
    TripletTruth tag = TripletTruth::Unmatched;
    int parentPdg = 0;
  };

  TripletMatch matchTriplet(TrackCandidate const& first, TrackCandidate const& second, TrackCandidate const& bachelor) const
  {
    auto const& one = first.truth;
    auto const& two = second.truth;
    auto const& third = bachelor.truth;
    if (one.id < 0 || two.id < 0 || third.id < 0 || one.collisionId < 0 ||
        one.collisionId != two.collisionId || one.collisionId != third.collisionId) {
      return {};
    }
    if (one.id == two.id || one.id == third.id || two.id == third.id) {
      return {.tag = TripletTruth::RepeatedLabel};
    }
    if (!identified(first, PdgPion) || !identified(second, PdgPion) || !identified(bachelor, PdgPion)) {
      return {.tag = TripletTruth::Misidentified};
    }
    if (trueF0(first, second)) {
      for (auto const& link : one.f0Ancestors) {
        if (std::find(two.parents.begin(), two.parents.end(), std::make_pair(link.f0Id, resolvedF0Code)) != two.parents.end() &&
            std::find(third.pionParents.begin(), third.pionParents.end(), std::make_pair(link.parentId, link.parentPdg)) != third.pionParents.end()) {
          return {.tag = TripletTruth::CommonParent, .parentPdg = link.parentPdg};
        }
      }
      return {.tag = TripletTruth::TruePair};
    }
    const bool alternativeF0 = trueF0(first, bachelor) || trueF0(second, bachelor);
    return {.tag = alternativeF0 ? TripletTruth::OtherPair : TripletTruth::OtherPions};
  }

  static void fillDetail(std::shared_ptr<THn> const& map, std::initializer_list<double> coordinates)
  {
    map->Fill(coordinates.begin());
  }

  void studyDipion(StudyMaps& maps, TrackCandidate const& first, TrackCandidate const& second,
                   FourVector const& dipion, Event const& event, std::deque<Event> const& pool, float mult, bool mc)
  {
    const auto mass = dipion.M();
    const bool massSeed = study.enableF0PiControls.value && mass >= F0PiDipionMassMin && mass < F0PiDipionMassMax;
    const bool proxySeed = study.enableKstarMassSplit.value && mass >= dipionMassMin.value && mass < dipionMassMax.value;
    if ((!massSeed && !proxySeed) || !first.sharedClustersOK || !second.sharedClustersOK) {
      return;
    }
    const auto proxy = constituent(dipion);
    const int category = chargeCategory(first.sign, second.sign);
    const bool applyTests = study.f0PiQMinSame.value > 0. || study.f0PiQMinOpposite.value > 0. || study.f0PiPairingMode.value != 0;
    const bool detailMass = study.enableF0PiDetails.value && mass >= ControlDipionMin && mass < ControlDipionMax;
    const bool tagged = mc && trueF0(first, second);
    auto fill = [&](TrackCandidate const& bachelor, bool mixed) {
      if ((!mixed && (first.id == bachelor.id || second.id == bachelor.id)) || !bachelor.sharedClustersOK ||
          !separated(first, bachelor) || !separated(second, bachelor)) {
        return;
      }
      const auto pion = bachelor.vector(constants::physics::MassPionCharged);
      const auto triplet = dipion + pion;
      const auto candidate = proxy + pion;
      bool useMass = massSeed && triplet.M() >= F0PiMassMin && triplet.M() < F0PiMassMax && std::abs(triplet.Rapidity()) < f0PiYMax.value;
      // Do not impose a three-pion mass or rapidity preselection on the proxy.
      bool useProxy = proxySeed && std::abs(candidate.Rapidity()) < proxyYMax.value;
      if (!useMass && !useProxy) {
        return;
      }
      const auto mix = static_cast<size_t>(mixed);
      const double assignment = 2 * category + (bachelor.sign > 0 ? 1 : 0);
      const double charge = category;
      const bool massDetail = useMass && detailMass && triplet.Pt() < study.f0PiControlPtMax.value;
      const bool proxyDetail = useProxy && detailMass && candidate.Pt() < study.f0PiControlPtMax.value;
      PairTests massCuts, proxyCuts;
      if (massDetail || (useMass && applyTests)) {
        massCuts = pairTests(first, second, bachelor, pion, mass, false, mixed);
        useMass = acceptsStudy(massCuts);
      }
      if (proxyDetail || (useProxy && applyTests)) {
        proxyCuts = pairTests(first, second, bachelor, pion, mass, true, mixed);
        useProxy = acceptsStudy(proxyCuts);
      }
      const double region = gateRegion(triplet);
      if (useMass) {
        fillSparse(maps.mass[mix], {triplet.M(), mass, triplet.Pt(), mult, charge, static_cast<double>(bachelor.sign)});
        if (massDetail) {
          fillDetail(maps.q[mix], {triplet.M(), mass, assignment, massCuts.qSame, massCuts.qOpposite});
          fillDetail(maps.pairing[mix], {triplet.M(), mass, assignment, static_cast<double>(massCuts.pairing)});
          if (inPairWindow(mass)) {
            fillDetail(maps.dalitz[mix], {triplet.M(), massCuts.massA, massCuts.massB, assignment});
          }
        }
      }
      if (useProxy) {
        fillSparse(maps.gate[mix], {candidate.M(), candidate.Pt(), mass, mult, charge, region});
        if (proxyDetail) {
          fillDetail(maps.proxyQ[mix], {candidate.M(), mass, assignment, proxyCuts.qSame, proxyCuts.qOpposite});
          fillDetail(maps.proxyPairing[mix], {candidate.M(), mass, assignment, static_cast<double>(proxyCuts.pairing)});
        }
      }
      if (!mc || (!useMass && !useProxy)) {
        return;
      }
      if (tagged && useMass) {
        fillSparse(maps.massTruePair[mix], {triplet.M(), mass, triplet.Pt()});
      }
      if (tagged && useProxy) {
        fillSparse(maps.gateTruePair[mix], {candidate.M(), candidate.Pt(), mass, region});
      }
      if (mixed) {
        return;
      }
      const auto match = matchTriplet(first, second, bachelor);
      const auto tag = static_cast<double>(match.tag);
      if (useMass) {
        fillSparse(maps.massTruth, {triplet.M(), mass, triplet.Pt(), charge, tag});
        if (match.tag == TripletTruth::CommonParent) {
          fillSparse(maps.chainPdg, {triplet.M(), static_cast<double>(std::abs(match.parentPdg)), match.parentPdg > 0 ? 1. : -1.});
        }
      }
      if (useProxy) {
        fillSparse(maps.gateTruth, {candidate.M(), candidate.Pt(), mass, charge, region, tag});
      }
      if ((maps.massResponse || maps.gateResponse) && match.tag < TripletTruth::Misidentified) {
        const auto truthPion = [](TruthInfo const& p) {
          return FourVector{p.px, p.py, p.pz, constants::physics::MassPionCharged};
        };
        const auto genDipion = truthPion(first.truth) + truthPion(second.truth);
        const auto genBachelor = truthPion(bachelor.truth);
        const auto genTriplet = genDipion + genBachelor;
        if (useMass) {
          maps.massResponse->Fill(genTriplet.M(), triplet.M(), tag);
          maps.ptResponse->Fill(genTriplet.Pt(), triplet.Pt(), tag);
        }
        if (useProxy) {
          const auto genProxy = constituent(genDipion) + genBachelor;
          maps.proxyMassResponse->Fill(genProxy.M(), candidate.M(), tag);
          maps.proxyPtResponse->Fill(genProxy.Pt(), candidate.Pt(), tag);
          maps.gateResponse->Fill(gateRegion(genTriplet), region, tag);
        }
      }
    };
    for (auto const& bachelor : event.pions) {
      fill(bachelor, false);
    }
    for (auto const& previous : pool) {
      for (auto const& bachelor : previous.pions) {
        fill(bachelor, true);
      }
    }
  }

  void fillF0Pi(FourVector const& dipion, double dipionMass, TrackCandidate const& first, TrackCandidate const& second,
                std::vector<TrackCandidate> const& bachelors, float mult, bool mixed)
  {
    const int category = chargeCategory(first.sign, second.sign);
    const auto mix = static_cast<size_t>(mixed);
    const bool matchProxySelection = category == 0 && dipionMass >= dipionMassMin.value && dipionMass < dipionMassMax.value;
    const FourVector proxy = constituent(dipion);
    for (auto const& bachelor : bachelors) {
      if (!mixed && (bachelor.id == first.id || bachelor.id == second.id)) {
        continue;
      }
      const FourVector pion = bachelor.vector(constants::physics::MassPionCharged);
      const FourVector triplet = dipion + pion;
      const double mass = triplet.M();
      const bool accepted = mass >= F0PiMassMin && mass < F0PiMassMax && std::abs(triplet.Rapidity()) < f0PiYMax.value;
      if (!accepted) {
        continue;
      }
      // Keep every dipion assignment, including both unlike-sign pairings of a charged triplet.
      fillSparse(f0PiMassSpectra[mix], {mass, dipionMass, triplet.Pt(), mult, static_cast<double>(category), static_cast<double>(bachelor.sign)});
      if (matchProxySelection) {
        const FourVector proxyPair = proxy + pion;
        if (std::abs(proxyPair.Rapidity()) < proxyYMax.value) {
          fillSparse(f0PiProxyMassSpectra[mix], {mass, dipionMass, proxyPair.M(), proxyPair.Pt()});
        }
      }
    }
  }

  template <bool IsMC, typename TCollisions, typename TTracks, typename TSlice>
  void processReco(TCollisions const& collisions, TTracks const& tracks, TSlice const& slice)
  {
    // Pools reset at each dataframe; the key also separates runs, z and multiplicity.
    std::map<MixingKey, std::deque<Event>> pools;
    const std::deque<Event> emptyPool;
    for (auto const& collision : collisions) {
      int fold = -1;
      if (study.f0PiNFolds.value > 0) {
        const auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
        fold = eventFold(bc.runNumber(), bc.globalBC());
        if (fold == study.f0PiOmitFold.value) {
          continue;
        }
      }
      const float npv = collision.multNTracksPVeta1();
      const float mult = useFT0M.value ? collision.centFT0M() : npv;
      const bool validActivity = useFT0M.value ? ft0mStatus(mult) == 0 : std::isfinite(mult) && mult >= 0.f;
      auto stage = [&](int step) {
        eventStages->Fill(step);
        if (validActivity) {
          eventStagesByActivity->Fill(mult, step);
        }
      };
      eventSelection->Fill(1.);
      stage(Received);
      if (!std::isfinite(collision.posZ()) || std::abs(collision.posZ()) >= vertexMax.value) {
        continue;
      }
      stage(VertexAccepted);
      if (requireSel8.value && !collision.sel8()) {
        continue;
      }
      stage(Sel8Accepted);
      if (requireINELgt0.value && npv < 1.f) {
        continue;
      }
      stage(InelAccepted);
      if ((requireNoSameBunchPileup.value && !collision.selection_bit(aod::evsel::kNoSameBunchPileup)) ||
          (requireGoodZvtxFT0vsPV.value && !collision.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV))) {
        continue;
      }
      stage(QualityAccepted);
      if (useFT0M.value) {
        // Missing calibration (105) and non-INEL markers (100.5) are not percentiles.
        // Never substitute NPV in an FT0M histogram or pool.
        ft0mStatusQA->Fill(ft0mStatus(mult));
      }
      if (!validActivity) {
        continue;
      }
      stage(ActivityAccepted);
      eventSelection->Fill(2.);
      selectedEvents->Fill(mult);
      activityVsNPV->Fill(mult, npv);
      activityVsVertex->Fill(mult, collision.posZ());
      std::deque<Event>* activePool = nullptr;
      if (mixingEnabled()) {
        const int run = collision.template bc_as<aod::BCsWithTimestamps>().runNumber();
        activePool = &pools[mixingKey(run, collision.posZ(), mult)];
        mixPartners->Fill(activePool->size());
        mixPartnersByActivity->Fill(mult, activePool->size());
      }
      auto const& pool = activePool ? *activePool : emptyPool;
      if (studiesEnabled() && hasStudyPartners(pool)) {
        studyOutput.recoEvents->Fill(mult);
        if (studyOutput.recoFolds) {
          studyOutput.recoFolds->Fill(fold);
        }
      }
      Event event;
      auto selected = tracks.sliceBy(slice, collision.globalIndex());
      for (auto const& track : selected) {
        if (track.sign() == 0 || track.pt() < trackPtMin.value || std::abs(track.eta()) >= trackEtaMax.value ||
            (requireGlobalTrack.value && !track.isGlobalTrack()) || (requirePVContributor.value && !track.isPVContributor())) {
          continue;
        }
        const bool tof = track.hasTOF();
        if (enablePidQA.value) {
          auto fillPID = [&](size_t index, float value) {
            pidQA[index]->Fill(track.pt(), value);
            if (pidQAByActivity[index]) {
              pidQAByActivity[index]->Fill(track.pt(), value, mult);
            }
          };
          fillPID(0, track.tpcNSigmaPi());
          fillPID(2, track.tpcNSigmaKa());
          if (tof) {
            fillPID(1, track.tofNSigmaPi());
            fillPID(3, track.tofNSigmaKa());
          }
        }
        TrackCandidate candidate{.id = track.globalIndex(), .sign = track.sign(), .px = track.px(), .py = track.py(), .pz = track.pz(), .hasTOF = tof, .truth = {}};
        if constexpr (IsMC) {
          candidate.truth = trackTruth(track, collision.mcCollisionId());
        }
        const float momentum = track.p();
        const bool pionPIDAccepted = acceptPID(pionSelection, track.tpcNSigmaPi(), track.tofNSigmaPi(), tof, momentum);
        const bool kaonPIDAccepted = acceptPID(kaonSelection, track.tpcNSigmaKa(), track.tofNSigmaKa(), tof, momentum);
        const auto accepted = resolvePIDOverlap(pionPIDAccepted, kaonPIDAccepted, pionRejectKaonCompatible.value, kaonRejectPionCompatible.value);
        const bool pionAccepted = accepted.first;
        const bool kaonAccepted = accepted.second;
        fillPIDSelectionQA(track.pt(), mult, tof, track.tpcNSigmaPi(), track.tofNSigmaPi(), track.tpcNSigmaKa(), track.tofNSigmaKa(), pionPIDAccepted, kaonPIDAccepted, pionAccepted, kaonAccepted);
        if (pionAccepted) {
          if (studiesEnabled() && study.f0PiMaxTPCSharedFraction.value >= 0.) {
            const double fraction = track.tpcFractionSharedCls();
            candidate.sharedClustersOK = std::isfinite(fraction) && fraction >= 0. && fraction <= study.f0PiMaxTPCSharedFraction.value;
          }
          event.pions.push_back(candidate);
        }
        if (kaonAccepted) {
          event.kaons.push_back(candidate);
        }
      }
      fillDipions(event, pool, mult, IsMC);
      fillControls(event, pool, mult, IsMC);
      if (activePool) {
        // Mixed events never use ancestry; release that storage before caching.
        if constexpr (IsMC) {
          for (auto const& collection : {&event.pions, &event.kaons}) {
            for (size_t i = 0; i < collection->size(); ++i) {
              (*collection)[i].truth = {};
            }
          }
        }
        activePool->push_back(std::move(event));
        if (activePool->size() > static_cast<size_t>(mixDepth.value)) {
          activePool->pop_front();
        }
      }
    }
  }

  bool hasStudyPartners(std::deque<Event> const& pool) const
  {
    return pool.size() >= static_cast<size_t>(study.f0PiMinPartners.value);
  }

  void fillDipions(Event const& event, std::deque<Event> const& pool, float mult, bool mc)
  {
    for (size_t i = 0; i < event.pions.size(); ++i) {
      auto const& first = event.pions[i];
      for (size_t j = i + 1; j < event.pions.size(); ++j) {
        auto const& second = event.pions[j];
        const auto pair = first.vector(constants::physics::MassPionCharged) + second.vector(constants::physics::MassPionCharged);
        if (std::abs(pair.Rapidity()) >= dipionYMax.value) {
          continue;
        }
        const double mass = pair.M();
        fillSparse(dipionSpectra[0], {mass, pair.Pt(), mult, static_cast<double>(chargeCategory(first.sign, second.sign))});
        if (mc && trueF0(first, second)) {
          mcReco.trueF0->Fill(mass, pair.Pt());
          fillSparse(mcReco.trueF0ByActivity, {mass, pair.Pt(), mult});
        }
        if (studiesEnabled() && hasStudyPartners(pool)) {
          studyDipion(studyOutput.reco, first, second, pair, event, pool, mult, mc);
        }
        if (enableF0PiStudy.value && mass >= F0PiDipionMassMin && mass < F0PiDipionMassMax) {
          fillF0Pi(pair, mass, first, second, event.pions, mult, false);
          for (auto const& previous : pool) {
            fillF0Pi(pair, mass, first, second, previous.pions, mult, true);
          }
        }
        if (mass < dipionMassMin.value || mass >= dipionMassMax.value) {
          continue;
        }
        fillProxy(pair, first, second, event.kaons, mult, false, Phi, mc);
        fillProxy(pair, first, second, event.pions, mult, false, Kstar, mc);
        for (auto const& previous : pool) {
          fillProxy(pair, first, second, previous.kaons, mult, true, Phi);
          fillProxy(pair, first, second, previous.pions, mult, true, Kstar);
        }
      }
      for (auto const& previous : pool) {
        for (auto const& second : previous.pions) {
          const auto pair = first.vector(constants::physics::MassPionCharged) + second.vector(constants::physics::MassPionCharged);
          if (std::abs(pair.Rapidity()) < dipionYMax.value) {
            fillSparse(dipionSpectra[1], {pair.M(), pair.Pt(), mult, static_cast<double>(chargeCategory(first.sign, second.sign))});
          }
        }
      }
    }
  }

  void fillGenerated(Event const& event, std::deque<Event> const& pool = {}, float nch = 0.f)
  {
    for (size_t i = 0; i < event.pions.size(); ++i) {
      auto const& first = event.pions[i];
      for (size_t j = i + 1; j < event.pions.size(); ++j) {
        auto const& second = event.pions[j];
        if (!studiesEnabled() && first.sign == second.sign) {
          continue;
        }
        const auto pair = first.vector(constants::physics::MassPionCharged) + second.vector(constants::physics::MassPionCharged);
        if (std::abs(pair.Rapidity()) >= dipionYMax.value) {
          continue;
        }
        if (studiesEnabled() && hasStudyPartners(pool)) {
          studyDipion(studyOutput.gen, first, second, pair, event, pool, nch, true);
        }
        if (first.sign == second.sign) {
          continue;
        }
        const bool tagged = trueF0(first, second);
        generated[GenDipion]->Fill(pair.M(), pair.Pt());
        if (tagged) {
          generated[GenF0]->Fill(pair.M(), pair.Pt());
        }
        if (pair.M() < dipionMassMin.value || pair.M() >= dipionMassMax.value) {
          continue;
        }
        const FourVector proxy = constituent(pair);
        for (size_t channel = 0; channel < NChannels; ++channel) {
          if (!channelEnabled(channel)) {
            continue;
          }
          auto const& bachelors = channel == Phi ? event.kaons : event.pions;
          for (auto const& bachelor : bachelors) {
            if (bachelor.id == first.id || bachelor.id == second.id) {
              continue;
            }
            const auto candidate = proxy + bachelor.vector(bachelorMass(channel));
            if (std::abs(candidate.Rapidity()) >= proxyYMax.value) {
              continue;
            }
            generated[channel == Phi ? GenProxyPhi : GenProxyKstar]->Fill(candidate.M(), candidate.Pt());
            if (tagged) {
              generated[channel == Phi ? GenProxyPhiF0 : GenProxyKstarF0]->Fill(candidate.M(), candidate.Pt());
            }
          }
        }
      }
    }
    for (size_t channel = 0; channel < NChannels; ++channel) {
      if (!controlEnabled(channel)) {
        continue;
      }
      for (size_t i = 0; i < event.kaons.size(); ++i) {
        auto const& first = event.kaons[i];
        auto const& others = channel == Phi ? event.kaons : event.pions;
        const size_t start = channel == Phi ? i + 1 : 0;
        for (size_t j = start; j < others.size(); ++j) {
          auto const& second = others[j];
          if (first.id == second.id || first.sign == second.sign) {
            continue;
          }
          const auto pair = first.vector(constants::physics::MassKaonCharged) + second.vector(bachelorMass(channel));
          if (std::abs(pair.Rapidity()) >= proxyYMax.value) {
            continue;
          }
          generated[channel == Phi ? GenPhi : GenKstar]->Fill(pair.M(), pair.Pt());
          if (commonParent(first.truth, second.truth, channel == Phi ? PdgPhi : PdgKstar)) {
            generated[channel == Phi ? GenPhiTrue : GenKstarTrue]->Fill(pair.M(), pair.Pt());
          }
        }
      }
    }
  }

  void processData(Collisions const& collisions, Tracks const& tracks, aod::BCsWithTimestamps const&)
  {
    processReco<false>(collisions, tracks, perCollision);
  }
  // Keep the original JSON option "process"; no unconditional process() method.
  PROCESS_SWITCH_FULL(F0phiproxy, processData, process, "Dipion phi/Kstar proxies in data", true);

  void processMCReco(CollisionsMC const& collisions, TracksMC const& tracks, aod::McParticles const&, aod::BCsWithTimestamps const&)
  {
    processReco<true>(collisions, tracks, perCollisionMC);
  }
  PROCESS_SWITCH(F0phiproxy, processMCReco, "Data-identical reconstruction with truth components and responses", false);

  // DPL invokes run once per dataframe before the per-collision generator callback.
  void run(ProcessingContext&)
  {
    studyOutput.genPools.clear();
  }

  void processMCGen(aod::McCollision const& collision, aod::McParticles const& particles, aod::BCs const&)
  {
    int fold = -1;
    if (study.f0PiNFolds.value > 0) {
      if (!collision.has_bc()) {
        throw std::runtime_error("MC collision without a BC cannot enter a run/BC resampling group");
      }
      const auto bc = collision.bc();
      fold = eventFold(bc.runNumber(), bc.globalBC());
      if (fold == study.f0PiOmitFold.value) {
        return;
      }
    }
    histos.fill(HIST("hMCGenEventSelection"), 1.);
    if (std::abs(collision.posZ()) >= vertexMax.value) {
      return;
    }
    histos.fill(HIST("hMCGenEventSelection"), 2.);
    int nch = 0;
    for (auto const& particle : particles) {
      // O2 ASoA row iterators and their end sentinel are not STL input iterators.
      // cppcheck-suppress useStlAlgorithm
      if (particle.isPhysicalPrimary() && std::abs(particle.eta()) < 1.f && chargeFromPdg(particle.pdgCode()) != 0) {
        ++nch;
        if (!studiesEnabled()) {
          break;
        }
      }
    }
    if (requireINELgt0.value && nch == 0) {
      return;
    }
    histos.fill(HIST("hMCGenEventSelection"), 3.);
    Event event;
    for (auto const& particle : particles) {
      const int absolute = std::abs(particle.pdgCode());
      if ((absolute != PdgPion && absolute != PdgKaon) || particle.pt() < trackPtMin.value ||
          std::abs(particle.eta()) >= trackEtaMax.value || (mcPrimaryOnly.value && !particle.isPhysicalPrimary())) {
        continue;
      }
      TrackCandidate candidate{.id = particle.globalIndex(), .sign = particle.pdgCode() > 0 ? 1 : -1, .px = particle.px(), .py = particle.py(), .pz = particle.pz(), .hasTOF = false, .truth = particleTruth(particle)};
      (absolute == PdgPion ? event.pions : event.kaons).push_back(std::move(candidate));
    }
    // Unweighted primary-daughter fiducial spectra, with no detector selection.
    // Native f0 truth is not a resonance-fed coalescence ancestry tag.
    if (!studiesEnabled()) {
      fillGenerated(event);
      return;
    }
    auto countStudyEvent = [&]() {
      studyOutput.genEvents->Fill(nch);
      if (studyOutput.genFolds) {
        studyOutput.genFolds->Fill(fold);
      }
    };
    if (!mixingEnabled() || !collision.has_bc()) {
      if (studyOutput.genPartners) {
        studyOutput.genPartners->Fill(0.);
      }
      if (study.f0PiMinPartners.value == 0) {
        countStudyEvent();
      }
      fillGenerated(event, {}, nch);
      return;
    }
    auto& pool = studyOutput.genPools[mixingKey(collision.bc().runNumber(), collision.posZ(), nch, true)];
    studyOutput.genPartners->Fill(pool.size());
    if (hasStudyPartners(pool)) {
      countStudyEvent();
    }
    fillGenerated(event, pool, nch);
    // Only bachelor momenta and charge are needed for mixing. Never compare labels across events.
    for (size_t i = 0; i < event.pions.size(); ++i) {
      event.pions[i].truth = {};
    }
    pool.push_back({.pions = std::move(event.pions), .kaons = {}});
    if (pool.size() > static_cast<size_t>(mixDepth.value)) {
      pool.pop_front();
    }
  }
  PROCESS_SWITCH(F0phiproxy, processMCGen, "Independent generated fiducial spectra and exact common-parent tags", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  return WorkflowSpec{adaptAnalysisTask<F0phiproxy>(context)};
}
