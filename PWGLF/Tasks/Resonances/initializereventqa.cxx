// Copyright 2019-2025 CERN and copyright holders of ALICE O2.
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
/// \file initializereventqa.cxx
/// \brief Standalone generator-level event-loss and signal-loss QA for resonance analyses.
///
/// Generator selections mirror resonanceModuleInitializer without consuming derived tables.
/// The signal-loss numerator counts generated particles in events with at least
/// one accepted reconstructed collision, not reconstructed particles.
///
/// \author Minjae Kim (minjae.kim@cern.ch)

#include "PWGLF/DataModel/mcCentrality.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/CCDB/RCTSelectionFlags.h"
#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"

#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/runDataProcessing.h>

#include <TH1.h>
#include <TMCProcess.h>
#include <TPDGCode.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::framework;

namespace
{
using GenMCCollisions = soa::Join<aod::McCollisions, aod::McCentFT0Ms, aod::McCentFT0Cs, aod::McCentFV0As, aod::MultsExtraMC>;
using GenMCCollisionsFT0M = soa::Join<aod::McCollisions, aod::McCentFT0Ms, aod::MultsExtraMC>;
using GenMCCollisionsFT0C = soa::Join<aod::McCollisions, aod::McCentFT0Cs, aod::MultsExtraMC>;
using GenMCCollisionsFV0A = soa::Join<aod::McCollisions, aod::McCentFV0As, aod::MultsExtraMC>;
using GenMCCollisionsNoCent = soa::Join<aod::McCollisions, aod::MultsExtraMC>;
using BCsWithRCT = soa::Join<aod::BCsWithTimestamps, aod::BcSels>;

constexpr float DefaultRapidityLimit = 0.5f;
constexpr float HalfEta = 0.5f;
constexpr int SignalLossPiKP = 1;
constexpr int SignalLossStrangeBaryons = 2;
constexpr int SignalLossAll = 3;
constexpr int Xi1530Code = 3324;
constexpr int PdgProton = PDG_t::kProton;
constexpr int PdgLambda0 = PDG_t::kLambda0;
constexpr int PdgXiMinus = PDG_t::kXiMinus;
constexpr int PdgXi0 = o2::constants::physics::Pdg::kXi0;
constexpr int PdgOmegaMinus = PDG_t::kOmegaMinus;

inline bool isSignalLossReference(int pdg)
{
  const auto absPdg = std::abs(pdg);
  return absPdg == PdgProton || absPdg == PdgLambda0 || absPdg == PdgXiMinus || absPdg == PdgXi0 || absPdg == PdgOmegaMinus;
}

float getParentRapidity(aod::McParticle const& parent)
{
  constexpr int MinDirectDaughters = 2;
  const float generated = parent.y();
  if (isSignalLossReference(parent.pdgCode()) || !parent.has_daughters()) {
    return generated;
  }
  const auto daughterIds = parent.daughtersIds();
  if (daughterIds.front() >= daughterIds.back()) {
    return generated;
  }
  std::array<double, 3> decayMomentum{};
  double decayEnergy = 0.;
  int nDirectDaughters = 0;
  for (const auto& daughter : parent.daughters_as<aod::McParticles>()) {
    // The stored interval can also contain descendants and material secondaries.
    const auto motherIds = daughter.mothersIds();
    if (daughter.globalIndex() == parent.globalIndex() ||
        std::find(motherIds.begin(), motherIds.end(), parent.globalIndex()) == motherIds.end() ||
        (!daughter.producedByGenerator() && daughter.getProcess() != TMCProcess::kPDecay)) {
      continue;
    }
    decayMomentum[0] += daughter.px();
    decayMomentum[1] += daughter.py();
    decayMomentum[2] += daughter.pz();
    decayEnergy += daughter.e();
    ++nDirectDaughters;
  }
  const double massSquared = RecoDecay::m2(decayMomentum, decayEnergy);
  if (nDirectDaughters >= MinDirectDaughters && std::isfinite(decayEnergy) && std::isfinite(massSquared) &&
      massSquared >= 0. && decayEnergy > std::abs(decayMomentum[2])) {
    const double y = RecoDecay::y(decayMomentum, std::sqrt(massSquared));
    if (std::isfinite(y)) {
      return static_cast<float>(y);
    }
  }
  return generated;
}

struct GenEvent {
  int type = 0;
  float centrality = 100.5f;
  float multiplicity = -1.f;
  float impactParameter = 0.f;
  int nReco = 0;
  int nRecoInelGt0 = 0;
  std::array<int, 2> contributors{};

  template <typename Name>
  void fill(HistogramRegistry& registry, Name name, float pt) const
  {
    registry.fill(name, type, pt, centrality, multiplicity, impactParameter);
  }
};

// Match the module initializer Gen options without introducing a task dependency.
struct GenConfig : framework::ConfigurableGroup {
  Configurable<bool> cfgGenBCRCT{"cfgGenBCRCT", false, "GenEvent: apply the RCT flag checker to the associated BC"};
  Configurable<bool> cfgGenRCTCheckTableValidity{"cfgGenRCTCheckTableValidity", false, "GenEvent: reject MC collisions when the RCT CCDB payload is unavailable"};
  Configurable<bool> cfgGenMult05{"cfgGenMult05", true, "GenEvent: multiplicity in |eta| < 0.5"};
  Configurable<bool> cfgGenMult10{"cfgGenMult10", false, "GenEvent: multiplicity in |eta| < 1.0"};
  Configurable<bool> cfgGenMultFT0M{"cfgGenMultFT0M", false, "GenEvent: generated charged-particle multiplicity in the FT0A + FT0C acceptance"};
  Configurable<bool> cfgGenMultFT0C{"cfgGenMultFT0C", false, "GenEvent: generated charged-particle multiplicity in the FT0C acceptance"};
  Configurable<bool> cfgGenMultFV0A{"cfgGenMultFV0A", false, "GenEvent: generated charged-particle multiplicity in the FV0A acceptance"};
  Configurable<bool> cfgGenMultPercentile{"cfgGenMultPercentile", true, "Use the configured FT0M, FT0C, or FV0A MC percentile for generator QA only"};
  Configurable<bool> isZvtxcutGen{"isZvtxcutGen", true, "Apply the generator-collision z-vertex cut"};
  Configurable<float> cutzvertexGen{"cutzvertexGen", 10.f, "Maximum absolute generator-collision z vertex (cm)"};
  Configurable<bool> checkIsTrueINELgt0{"checkIsTrueINELgt0", true, "Classify true INEL>0 generator collisions"};
  ConfigurableAxis binsCentGen{"binsCentGen",
                               {framework::VARIABLE_WIDTH, 0., 0.01, 0.1, 1., 5., 10., 15., 20., 30., 40., 50., 60., 70., 80., 90., 100., 105.},
                               "Generator centrality axis"};
  ConfigurableAxis ptAxisGen{"ptAxisGen", {400, 0.f, 20.f}, "#it{p}_{T} (GeV/#it{c})"};
  ConfigurableAxis impactParameterAxis{"impactParameterAxis", {500, 0.f, 50.f}, "Impact parameter (fm)"};
  Configurable<bool> isDaughterCheck{"isDaughterCheck", true, "Require the configured two-body decay"};
  Configurable<float> cfgRapidityCutMinGen{"cfgRapidityCutMinGen", -DefaultRapidityLimit, "Minimum generated-particle rapidity"};
  Configurable<float> cfgRapidityCutMaxGen{"cfgRapidityCutMaxGen", static_cast<float>(DefaultRapidityLimit), "Maximum generated-particle rapidity"};
  Configurable<int> pdgTruthMother{"pdgTruthMother", static_cast<int>(Xi1530Code), "Absolute PDG code of the generated mother"};
  Configurable<int> pdgTruthDaughter1{"pdgTruthDaughter1", static_cast<int>(PdgXiMinus), "Absolute PDG code of the first daughter"};
  Configurable<int> pdgTruthDaughter2{"pdgTruthDaughter2", PDG_t::kPiPlus, "Absolute PDG code of the second daughter"};

  void validateMultiplicity() const
  {
    const std::array estimators{cfgGenMult05.value, cfgGenMult10.value, cfgGenMultFT0M.value, cfgGenMultFT0C.value, cfgGenMultFV0A.value};
    if (std::count(estimators.begin(), estimators.end(), true) != 1) {
      LOGF(fatal, "Enable exactly one of cfgGenMult05, cfgGenMult10, cfgGenMultFT0M, cfgGenMultFT0C or cfgGenMultFV0A");
    }
  }

  void validate(bool all, bool ft0m, bool ft0c, bool fv0a, bool noCent, std::string const& estimator) const
  {
    const std::array processes{all, ft0m, ft0c, fv0a, noCent};
    if (std::count(processes.begin(), processes.end(), true) > 1) {
      LOGF(fatal, "Enable only one generator process: processMCgen, processMCgenFT0M, processMCgenFT0C, processMCgenFV0A or processMCgenNoCent");
    }
    if (noCent && cfgGenMultPercentile.value) {
      LOGF(fatal, "processMCgenNoCent requires cfgGenMultPercentile=false");
    }
    if ((ft0m || ft0c || fv0a) && !cfgGenMultPercentile.value) {
      LOGF(fatal, "The estimator-specific generator processes require cfgGenMultPercentile=true; use processMCgenNoCent otherwise");
    }
    if (all && cfgGenMultPercentile.value && estimator != "FT0M" && estimator != "FT0C" && estimator != "FV0A") {
      LOGF(fatal, "processMCgen with cfgGenMultPercentile supports cfgMultName=FT0M, FT0C, or FV0A");
    }
    if (isZvtxcutGen.value && (!std::isfinite(cutzvertexGen.value) || cutzvertexGen.value <= 0.f)) {
      LOGF(fatal, "cutzvertexGen must be finite and positive when the generator vertex cut is enabled");
    }
    if (!std::isfinite(cfgRapidityCutMinGen.value) || !std::isfinite(cfgRapidityCutMaxGen.value) ||
        cfgRapidityCutMinGen.value >= cfgRapidityCutMaxGen.value) {
      LOGF(fatal, "Generator rapidity limits must be finite and satisfy cfgRapidityCutMinGen < cfgRapidityCutMaxGen");
    }
  }

  [[nodiscard]] std::vector<AxisSpec> spectrumAxes(ConfigurableAxis const& multAxis, bool includeCentrality = true) const
  {
    if (!includeCentrality) {
      return {{2, 0.f, 2.f, "Event type"}, ptAxisGen, multAxis, impactParameterAxis};
    }
    return {{2, 0.f, 2.f, "Event type"}, ptAxisGen, {binsCentGen, "Centrality (%)"}, multAxis, impactParameterAxis};
  }

  void addHistograms(HistogramRegistry& registry, ConfigurableAxis const& multAxis) const
  {
    using framework::HistType;
    constexpr std::array<char const*, 5> MCEventLabels{"All", "z vertex", "BC RCT", "INEL", "INEL>0"};
    AxisSpec centAxisGen = {binsCentGen, "Centrality (%)"};
    AxisSpec eventTypeAxis = {2, 0.f, 2.f, "Event type"};
    registry.add("EventGen/hNEventsMC", "Generator event selection", HistType::kTH1D, {{5, 0.f, 5.f}});
    auto eventCounter = registry.get<TH1>(HIST("EventGen/hNEventsMC"));
    for (std::size_t i = 0; i < MCEventLabels.size(); ++i) {
      eventCounter->GetXaxis()->SetBinLabel(static_cast<int>(i + 1), MCEventLabels[i]);
    }
    registry.add("EventGen/h5ResonanceTruth", "Generated resonance", HistType::kTHnSparseD,
                 spectrumAxes(multAxis));
    registry.add("EventGen/h5ResonanceTruthAnti", "Generated anti-resonance", HistType::kTHnSparseD,
                 spectrumAxes(multAxis));
    registry.add("EventGen/hZCollisionGen", "Generator collision z vertex", HistType::kTH1D, {{200, -20.f, 20.f}});
    registry.add("EventGen/h4MultCent_genMC", "Generator-event multiplicity and centrality", HistType::kTHnSparseD,
                 {eventTypeAxis, centAxisGen, multAxis, impactParameterAxis});
    registry.add("EventGen/h4MultCent_recMC", "Reconstructed-event multiplicity and centrality", HistType::kTHnSparseD,
                 {eventTypeAxis, centAxisGen, multAxis, impactParameterAxis});
  }

  template <typename MCCollision>
  [[nodiscard]] float getMCMultiplicity(MCCollision const& mcCollision) const
  {
    if (cfgGenMult05.value) {
      return mcCollision.multMCNParticlesEta05();
    }
    if (cfgGenMult10.value) {
      return mcCollision.multMCNParticlesEta10();
    }
    if (cfgGenMultFT0M.value) {
      return mcCollision.multMCFT0A() + mcCollision.multMCFT0C();
    }
    if (cfgGenMultFT0C.value) {
      return mcCollision.multMCFT0C();
    }
    if (cfgGenMultFV0A.value) {
      return mcCollision.multMCFV0A();
    }
    return -1.f;
  }

  [[nodiscard]] bool passesRapidity(float y) const
  {
    return y > cfgRapidityCutMinGen.value && y < cfgRapidityCutMaxGen.value;
  }

  // Preserve the module's configurable two-slot decay check. Dedicated charm
  // channels inspect the full decay tree independently of this selection.
  bool fillResonance(HistogramRegistry& registry, GenEvent const& event, aod::McParticles const& particles, aod::McParticle const& parent) const
  {
    if (std::abs(parent.pdgCode()) != std::abs(pdgTruthMother.value) || !passesRapidity(getParentRapidity(parent))) {
      return false;
    }
    if (isDaughterCheck.value) {
      if (!parent.has_daughters()) {
        return false;
      }
      const auto ids = parent.daughtersIds();
      const auto first = std::abs(particles.rawIteratorAt(ids.front() - particles.offset()).pdgCode());
      const auto last = std::abs(particles.rawIteratorAt(ids.back() - particles.offset()).pdgCode());
      const int d1 = std::abs(pdgTruthDaughter1.value);
      const int d2 = std::abs(pdgTruthDaughter2.value);
      const bool matches = (first == d1 && last == d2) || (first == d2 && last == d1);
      if (!matches) {
        return false;
      }
    }
    if (parent.pdgCode() > 0) {
      event.fill(registry, HIST("EventGen/h5ResonanceTruth"), parent.pt());
    } else {
      event.fill(registry, HIST("EventGen/h5ResonanceTruthAnti"), parent.pt());
    }
    return true;
  }
};
} // namespace

using GenRecoCollisions = soa::Join<aod::Collisions, aod::McCollisionLabels, aod::EvSels, aod::PVMults, aod::MultsExtra,
                                    aod::CentFT0Ms, aod::CentFT0Cs, aod::CentFT0As, aod::CentFV0As>;

struct Initializereventqa {
  HistogramRegistry registry{"registry"};

  // Axes
  ConfigurableAxis ptAxis{"ptAxis", {400, 0.0f, 20.0f}, "#it{p}_{T} (GeV/#it{c})"};
  ConfigurableAxis centFT0MAxis{"centFT0MAxis",
                                {VARIABLE_WIDTH, 0.0, 1.0, 5.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 70.0, 100.0, 110.0},
                                "FT0M (%)"};
  ConfigurableAxis centFV0AAxis{"centFV0AAxis",
                                {VARIABLE_WIDTH, 0.0, 1.0, 5.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 70.0, 100.0, 110.0},
                                "FV0A (%)"};
  ConfigurableAxis centFT0CAxis{"centFT0CAxis",
                                {VARIABLE_WIDTH, 0.0, 1.0, 5.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 70.0, 100.0, 110.0},
                                "FT0C (%)"};
  ConfigurableAxis eventTypeAxis{"eventTypeAxis", {2, -0.5f, 1.5f}, "Event Type"};
  ConfigurableAxis nAssocCollAxis{"nAssocCollAxis", {11, -0.5f, 10.5f}, "Selected PV count axis; use the same binning for all files to be merged"};

  ConfigurableAxis nChargedFT0MGenAxis{"nChargedFT0MGenAxis", {300, 0, 300}, "N_{FT0M, gen.}"};
  ConfigurableAxis nChargedFV0AGenAxis{"nChargedFV0AGenAxis", {300, 0, 300}, "N_{FV0A, gen.}"};
  ConfigurableAxis nChargedFT0CGenAxis{"nChargedFT0CGenAxis", {300, 0, 300}, "N_{FT0C, gen.}"};
  ConfigurableAxis multNTracksAxis{"multNTracksAxis", {500, 0, 500}, "N_{tracks}"};
  ConfigurableAxis signalFT0MAxis{"signalFT0MAxis", {4000, 0, 40000}, "FT0M amplitude"};
  ConfigurableAxis signalFV0AAxis{"signalFV0AAxis", {4000, 0, 40000}, "FV0A amplitude"};
  ConfigurableAxis signalFT0CAxis{"signalFT0CAxis", {4000, 0, 40000}, "FT0C amplitude"};
  ConfigurableAxis massAxis{"massAxis", {400, 1.4f, 1.8f}, "#it{M} (GeV/#it{c}^{2})"};

  // Event selection criteria
  Configurable<float> cutzvertex{"cutzvertex", 10.0f, "Accepted reconstructed z-vertex range (cm)"};
  Configurable<bool> isZvtxcut{"isZvtxcut", 1, "Apply the reconstructed z-vertex cut"};
  Configurable<bool> isVertexITSTPC{"isVertexITSTPC", 0, "Select collisions with at least one ITS-TPC track"};
  Configurable<bool> isNoSameBunchPileup{"isNoSameBunchPileup", 0, "Same found-by-T0 bunch crossing rejection"};
  Configurable<bool> isGoodZvtxFT0vsPV{"isGoodZvtxFT0vsPV", 0, "z of PV by tracks and z of PV from FT0 A-C time difference cut"};
  Configurable<bool> isVertexTOFmatched{"isVertexTOFmatched", 0, "Is Vertex TOF matched"};

  Configurable<bool> isTriggerTVX{"isTriggerTVX", 1, "TVX trigger"};
  Configurable<bool> isNoTimeFrameBorder{"isNoTimeFrameBorder", 1, "TF border cut"};
  Configurable<bool> isNoITSROFrameBorder{"isNoITSROFrameBorder", false, "Apply the ITS ROF border cut in addition to the configured event selection"};
  Configurable<bool> isNoCollInTimeRangeNarrow{"isNoCollInTimeRangeNarrow", 0, "No collisions in +-2us window"};

  // QA histograms for the multiplicity estimation
  Configurable<bool> multQA{"multQA", true, "Correlate enabled estimators with PV contributors"};
  Configurable<float> cfgPVContributorEtaMax{"cfgPVContributorEtaMax", 1.f, "PV contributor QA only: |eta| < 0.5 or 1"};
  Configurable<bool> cfgQAFT0M{"cfgQAFT0M", true, "Fill FT0M QA"};
  Configurable<bool> cfgQAFV0A{"cfgQAFV0A", true, "Fill FV0A QA"};
  Configurable<bool> cfgQAFT0C{"cfgQAFT0C", true, "Fill FT0C QA"};

  GenConfig genCuts;
  ConfigurableAxis genMultNTracksAxis{"genMultNTracksAxis", {500, 0.f, 5000.f}, "Number of charged particles"};
  Configurable<float> cfgRapidityCut{"cfgRapidityCut", static_cast<float>(DefaultRapidityLimit), "Legacy symmetric rapidity limit if no Gen rapidity range is specified"};
  Configurable<std::string> cfgMultName{"cfgMultName", "FT0M", "Centrality for processMCgen or processMCgenNoCent: FT0M, FT0C, FT0A (reco only), or FV0A"};
  std::string centralityEstimator;
  Configurable<bool> cfgFillXic{"cfgFillXic", true, "Separate prompt and non-prompt Xi_c -> Xi pi and Xi pi pi, including antiparticles"};
  Configurable<bool> cfgFillTruthMass{"cfgFillTruthMass", false, "Fill resonance and anti-resonance truth mass spectra with FT0M QA and MC FT0M percentiles"};
  Configurable<bool> cfgDoSignalLoss{"cfgDoSignalLoss", false, "Count selected primary species with and without a selected reco collision"};
  Configurable<int> cfgSignalLossMode{"cfgSignalLossMode", int{SignalLossAll}, "Signal loss including antiparticles: 1 = K, pi, p; 2 = Lambda, Xi, Omega; 3 = both"};
  Configurable<bool> cfgEvtOfflineCheck{"cfgEvtOfflineCheck", false, "Require sel8 for reconstructed collisions"};
  Configurable<int> cfgEvtOccupancyInTimeRange{"cfgEvtOccupancyInTimeRange", -1, "Maximum track occupancy for reconstructed collisions"};
  Configurable<bool> cfgEvtUseRCTFlagChecker{"cfgEvtUseRCTFlagChecker", true, "Apply RCT to reco collisions in both Reco QA and Gen association"};
  Configurable<bool> cfgEvtBCRCT{"cfgEvtBCRCT", false, "Check reco RCT at BC rather than collision level"};
  Configurable<std::string> cfgEvtRCTFlagCheckerLabel{"cfgEvtRCTFlagCheckerLabel", "CBT_hadronPID", "RCT selection label"};
  Configurable<bool> cfgEvtRCTFlagCheckerZDCCheck{"cfgEvtRCTFlagCheckerZDCCheck", false, "Check ZDC in RCT"};
  Configurable<bool> cfgEvtRCTFlagCheckerLimitAcceptAsBad{"cfgEvtRCTFlagCheckerLimitAcceptAsBad", false, "Treat limited acceptance as bad"};
  Configurable<bool> cfgEvtRCTCheckTableValidity{"cfgEvtRCTCheckTableValidity", false, "Reject reco collisions if RCT is unavailable"};
  aod::rctsel::RCTFlagsChecker recoRCTChecker;
  aod::rctsel::RCTFlagsChecker genRCTChecker;

  [[nodiscard]] bool hasGenProcess() const
  {
    return doprocessMCgen.value || doprocessMCgenFT0M.value || doprocessMCgenFT0C.value || doprocessMCgenFV0A.value || doprocessMCgenNoCent.value;
  }

  [[nodiscard]] bool includesSignalLossGroup(int group) const
  {
    return cfgSignalLossMode.value == group || cfgSignalLossMode.value == SignalLossAll;
  }

  void addEstimatorQA(std::string const& detector, ConfigurableAxis const& centAxis, ConfigurableAxis const& nchAxis, ConfigurableAxis const& signalAxis, bool hasGenPercentile)
  {
    const AxisSpec genNch{nchAxis, "Generated N_{ch} (" + detector + ")"};
    const AxisSpec genCent{centAxis, "MC " + detector + " (%)"};
    const AxisSpec recoCent{centAxis, "Reco " + detector + " (%)"};
    const AxisSpec genType{eventTypeAxis, "MC event type"};
    const AxisSpec recoType{eventTypeAxis, "Reco event type"};
    const AxisSpec pvCountAxis{nAssocCollAxis, "Number of selected PVs"};
    const auto add = [&](std::string const& name, std::vector<AxisSpec> const& axes) {
      registry.add(name, name.c_str(), kTHnSparseD, axes);
    };
    const auto cent = "hCent" + detector;
    const auto nch = "hNch" + detector;
    if (hasGenProcess()) {
      // Project axes 0 and 2 over all PV counts (including overflow) for Nch or centrality vs event type.
      for (auto const& suffix : {"NAssocMCCollisions", "NAssocMCCollisionsSameType"}) {
        if (hasGenPercentile) {
          registry.add("PVCounts/" + cent + suffix, (cent + suffix).c_str(), kTHnSparseD, {genCent, pvCountAxis, genType});
        }
        registry.add("PVCounts/" + nch + suffix, (nch + suffix).c_str(), kTHnSparseD, {genNch, pvCountAxis, genType});
      }
    }
    if (!doprocessMCrec) {
      return;
    }
    registry.add(cent + "_corr", (detector + " centrality per matched PV").c_str(), kTHnSparseD, {recoCent, genCent});
    if (multQA) {
      const AxisSpec contributors{multNTracksAxis, cfgPVContributorEtaMax.value == HalfEta ? "PV contributors (|#eta| < 0.5)" : "PV contributors (|#eta| < 1)"};
      add(nch + "PVContr", {genNch, contributors, recoType});
      add("h" + detector + "pvContr", {recoCent, contributors, recoType});
      add("h" + detector + "signalPVContr", {{signalAxis, detector + " amplitude"}, contributors, recoType});
    } else {
      // Without the PV contributor axis there is no 3D reco distribution to project.
      add(cent + "_rec", {recoCent, recoType});
    }
  }

  void init(InitContext const&)
  {
    if (doprocessMCrec && multQA && cfgPVContributorEtaMax.value != HalfEta && cfgPVContributorEtaMax.value != 1.f) {
      LOGF(fatal, "cfgPVContributorEtaMax must be 0.5 or 1 (available PVMults acceptances)");
    }
    recoRCTChecker.init(cfgEvtRCTFlagCheckerLabel, cfgEvtRCTFlagCheckerZDCCheck, cfgEvtRCTFlagCheckerLimitAcceptAsBad, cfgEvtRCTCheckTableValidity.value);
    if (hasGenProcess()) {
      // Keep the old symmetric option for configurations without custom Gen bounds.
      if (genCuts.cfgRapidityCutMinGen.value == -DefaultRapidityLimit && genCuts.cfgRapidityCutMaxGen.value == DefaultRapidityLimit) {
        genCuts.cfgRapidityCutMinGen.value = -cfgRapidityCut.value;
        genCuts.cfgRapidityCutMaxGen.value = cfgRapidityCut.value;
      }
      // Dedicated Gen processes select the same estimator on both sides of the association.
      centralityEstimator = cfgMultName.value;
      if (doprocessMCgenFT0M) {
        centralityEstimator = "FT0M";
      } else if (doprocessMCgenFT0C) {
        centralityEstimator = "FT0C";
      } else if (doprocessMCgenFV0A) {
        centralityEstimator = "FV0A";
      }
      if (centralityEstimator != "FT0M" && centralityEstimator != "FT0C" && centralityEstimator != "FV0A" && centralityEstimator != "FT0A") {
        LOGF(fatal, "Unknown centrality estimator %s", centralityEstimator.c_str());
      }
      if (centralityEstimator != cfgMultName.value) {
        LOGF(info, "Using %s for both MC and reco centrality instead of cfgMultName=%s", centralityEstimator.c_str(), cfgMultName.value.c_str());
      }
      genCuts.validateMultiplicity();
      genCuts.validate(doprocessMCgen, doprocessMCgenFT0M, doprocessMCgenFT0C, doprocessMCgenFV0A, doprocessMCgenNoCent, centralityEstimator);
      genRCTChecker.init(cfgEvtRCTFlagCheckerLabel, cfgEvtRCTFlagCheckerZDCCheck, cfgEvtRCTFlagCheckerLimitAcceptAsBad, genCuts.cfgGenRCTCheckTableValidity.value);
      genCuts.addHistograms(registry, genMultNTracksAxis);
      const auto axes = genCuts.spectrumAxes(genMultNTracksAxis);
      if (cfgFillXic) {
        for (auto const& name : {"Xic0", "AntiXic0", "XicPlus", "XicMinus"}) {
          registry.add(std::string("EventGen/Prompt/") + name, name, kTHnSparseD, axes);
        }
        registry.addClone("EventGen/Prompt/", "EventGen/NonPrompt/");
      }
      if (cfgDoSignalLoss) {
        if (cfgSignalLossMode.value < SignalLossPiKP || cfgSignalLossMode.value > SignalLossAll) {
          LOGF(fatal, "cfgSignalLossMode must be 1 (K, pi, p), 2 (Lambda, Xi, Omega) or 3 (both)");
        }
        // Reco percentiles are undefined for lost events. Never condition a loss measurement on a reco PV.
        const std::string prefix = genCuts.cfgGenMultPercentile ? "SignalLoss/" : "SignalLoss/ByMultiplicity/";
        const auto lossAxes = genCuts.spectrumAxes(genMultNTracksAxis, genCuts.cfgGenMultPercentile);
        if (includesSignalLossGroup(SignalLossPiKP)) {
          for (auto const& name : {"KPlus", "KMinus", "Proton", "AntiProton", "PiPlus", "PiMinus"}) {
            registry.add(prefix + "Denominator/" + name, name, kTHnSparseD, lossAxes);
          }
        }
        if (includesSignalLossGroup(SignalLossStrangeBaryons)) {
          for (auto const& name : {"Lambda", "AntiLambda", "XiMinus", "AntiXiPlus", "OmegaMinus", "AntiOmegaPlus"}) {
            registry.add(prefix + "Denominator/" + name, name, kTHnSparseD, lossAxes);
          }
        }
        registry.addClone(prefix + "Denominator/", prefix + "Numerator/");
      }
    }

    constexpr std::array<char const*, 6> MCEventLabels{"All", "z vrtx", "INEL", "INEL>0", "At least one selected reco PV", "At least one selected INEL>0 reco PV"};
    constexpr std::array<char const*, 12> RecoEventLabels{"All", "kIsTriggerTVX", "kNoTimeFrameBorder", "kNoITSROFrameBorder", "kIsVertexITSTPC", "kNoSameBunchPileup", "kIsGoodZvtxFT0vsPV", "isVertexTOFmatched", "kNoCollInTimeRangeNarrow", "z vrtx", "INEL", "INEL>0"};

    registry.add("hNEvents", "hNEvents", {HistType::kTH1D, {{12, 0.f, 12.f}}});

    for (int n = 1; n <= registry.get<TH1>(HIST("hNEvents"))->GetNbinsX(); n++) {
      registry.get<TH1>(HIST("hNEvents"))->GetXaxis()->SetBinLabel(n, RecoEventLabels[n - 1]);
    }
    registry.add("hZCollision", "hZCollision", {HistType::kTH1D, {{200, -20.f, 20.f}}});

    registry.add("fakeEvents", "fakeEvents", {HistType::kTH1F, {{1, -0.5f, 0.5f}}});

    registry.add("hNEventsMC", "hNEventsMC", {HistType::kTH1D, {{6, 0.f, 6.f}}});
    for (int n = 1; n <= registry.get<TH1>(HIST("hNEventsMC"))->GetNbinsX(); n++) {
      registry.get<TH1>(HIST("hNEventsMC"))->GetXaxis()->SetBinLabel(n, MCEventLabels[n - 1]);
    }
    registry.add("hNContributorsCorrelation", "hNContributorsCorrelation", {HistType::kTHnSparseD, {{250, -0.5f, 249.5f, "Secondary Contributor"}, {250, -0.5f, 249.5f, "Main Contributor"}}});
    if (cfgQAFT0M) {
      const bool hasGenFT0M = doprocessMCgen || doprocessMCgenFT0M;
      addEstimatorQA("FT0M", centFT0MAxis, nChargedFT0MGenAxis, signalFT0MAxis, hasGenFT0M);
      if (cfgFillTruthMass && hasGenFT0M) {
        registry.add("h4ResonanceTruthMass", "pT-mass distribution of True Resonance", kTHnSparseD, {eventTypeAxis, ptAxis, massAxis, centFT0MAxis});
        registry.add("h4ResonanceTruthAntiMass", "pT-mass distribution of True Resonance Anti", kTHnSparseD, {eventTypeAxis, ptAxis, massAxis, centFT0MAxis});
      }
    }
    if (cfgQAFV0A) {
      addEstimatorQA("FV0A", centFV0AAxis, nChargedFV0AGenAxis, signalFV0AAxis, doprocessMCgen || doprocessMCgenFV0A);
    }
    if (cfgQAFT0C) {
      addEstimatorQA("FT0C", centFT0CAxis, nChargedFT0CGenAxis, signalFT0CAxis, doprocessMCgen || doprocessMCgenFT0C);
    }
  }

  template <typename TCollision>
  bool acceptEvent(TCollision const& collision, bool isFillEventSelectionQA)
  {
    if (isFillEventSelectionQA) {
      registry.fill(HIST("hNEvents"), 0.5);
    }

    // kIsTriggerTVX selection
    if (isTriggerTVX && !collision.selection_bit(aod::evsel::kIsTriggerTVX)) {
      return false;
    }

    if (isFillEventSelectionQA) {
      registry.fill(HIST("hNEvents"), 1.5);
    }

    // kNoTimeFrameBorder selection
    if (isNoTimeFrameBorder && !collision.selection_bit(aod::evsel::kNoTimeFrameBorder)) {
      return false;
    }

    if (isFillEventSelectionQA) {
      registry.fill(HIST("hNEvents"), 2.5);
    }

    // kNoITSROFrameBorder selection
    if (isNoITSROFrameBorder && !collision.selection_bit(aod::evsel::kNoITSROFrameBorder)) {
      return false;
    }

    if (isFillEventSelectionQA) {
      registry.fill(HIST("hNEvents"), 3.5);
    }

    // kIsVertexITSTPC selection
    if (isVertexITSTPC && !collision.selection_bit(aod::evsel::kIsVertexITSTPC)) {
      return false;
    }
    if (isFillEventSelectionQA) {
      registry.fill(HIST("hNEvents"), 4.5);
    }
    // kNoSameBunchPileup selection
    if (isNoSameBunchPileup && !collision.selection_bit(aod::evsel::kNoSameBunchPileup)) {
      return false;
    }
    if (isFillEventSelectionQA) {
      registry.fill(HIST("hNEvents"), 5.5);
    }
    // kIsGoodZvtxFT0vsPV selection
    if (isGoodZvtxFT0vsPV && !collision.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV)) {
      return false;
    }
    if (isFillEventSelectionQA) {
      registry.fill(HIST("hNEvents"), 6.5);
    }
    // isVertexTOFmatched selection
    if (isVertexTOFmatched && !collision.selection_bit(aod::evsel::kIsVertexTOFmatched)) {
      return false;
    }
    if (isFillEventSelectionQA) {
      registry.fill(HIST("hNEvents"), 7.5);
    }
    // kNoCollInTimeRangeNarrow selection
    if (isNoCollInTimeRangeNarrow && !collision.selection_bit(aod::evsel::kNoCollInTimeRangeNarrow)) {
      return false;
    }
    if (isFillEventSelectionQA) {
      registry.fill(HIST("hNEvents"), 8.5);
    }

    // Z vertex selection
    if (isZvtxcut && std::fabs(collision.posZ()) > cutzvertex) {
      return false;
    }
    if ((cfgEvtOfflineCheck && !collision.sel8()) ||
        (cfgEvtOccupancyInTimeRange > 0 && collision.trackOccupancyInTimeRange() > cfgEvtOccupancyInTimeRange)) {
      return false;
    }
    if (cfgEvtUseRCTFlagChecker) {
      const bool accepted = cfgEvtBCRCT ? recoRCTChecker(collision.template bc_as<BCsWithRCT>()) : recoRCTChecker(collision);
      if (!accepted) {
        return false;
      }
    }
    if (isFillEventSelectionQA) {
      registry.fill(HIST("hNEvents"), 9.5);
      registry.fill(HIST("hZCollision"), collision.posZ());
    }

    return true;
  }

  void fillTruthMass(aod::McParticles const& mcParticles, aod::McParticle const& mcPart, float cent, int eventType)
  {
    if (!mcPart.has_daughters()) {
      return;
    }
    auto daughter01 = mcParticles.rawIteratorAt(mcPart.daughtersIds()[0] - mcParticles.offset());
    auto daughter02 = mcParticles.rawIteratorAt(mcPart.daughtersIds()[1] - mcParticles.offset());
    const float daughterPx = daughter01.px() + daughter02.px();
    const float daughterPy = daughter01.py() + daughter02.py();
    const float daughterPz = daughter01.pz() + daughter02.pz();
    const float daughterEnergy = daughter01.e() + daughter02.e();
    const float daughterP2 = daughterPx * daughterPx + daughterPy * daughterPy + daughterPz * daughterPz;
    const float mcMass = std::sqrt(std::max(0.f, daughterEnergy * daughterEnergy - daughterP2));

    if (mcPart.pdgCode() > 0) {
      registry.fill(HIST("h4ResonanceTruthMass"), eventType, mcPart.pt(), mcMass, cent);
    } else {
      registry.fill(HIST("h4ResonanceTruthAntiMass"), eventType, mcPart.pt(), mcMass, cent);
    }
  }

  template <typename Name>
  void fillXicOrigin(GenEvent const& event, aod::McParticles const& particles, aod::McParticle const& particle, Name name)
  {
    const int origin = RecoDecay::getCharmHadronOrigin(particles, particle, false);
    if (origin == RecoDecay::OriginType::Prompt) {
      event.fill(registry, HIST("EventGen/Prompt/") + name, particle.pt());
    } else if (origin == RecoDecay::OriginType::NonPrompt) {
      event.fill(registry, HIST("EventGen/NonPrompt/") + name, particle.pt());
    }
  }

  void fillXic(GenEvent const& event, aod::McParticles const& particles, aod::McParticle const& particle)
  {
    using o2::constants::physics::Pdg;
    const int pdg = particle.pdgCode();
    if (std::abs(pdg) != Pdg::kXiC0 && std::abs(pdg) != Pdg::kXiCPlus) {
      return;
    }
    if (!genCuts.passesRapidity(getParentRapidity(particle))) {
      return;
    }
    if (std::abs(pdg) == Pdg::kXiC0) {
      if (RecoDecay::isMatchedMCGen<false, true>(particles, particle, Pdg::kXiC0, std::array{+kXiMinus, +kPiPlus}, true)) {
        if (pdg > 0) {
          fillXicOrigin(event, particles, particle, HIST("Xic0"));
        } else {
          fillXicOrigin(event, particles, particle, HIST("AntiXic0"));
        }
      }
      return;
    }
    // As in the HF Xi_c+ analysis, include Xi(1530) pi as well as direct Xi pi pi.
    if (RecoDecay::isMatchedMCGen<false, true>(particles, particle, Pdg::kXiCPlus, std::array{+kXiMinus, +kPiPlus, +kPiPlus}, true, nullptr, 2)) {
      if (pdg > 0) {
        fillXicOrigin(event, particles, particle, HIST("XicPlus"));
      } else {
        fillXicOrigin(event, particles, particle, HIST("XicMinus"));
      }
    }
  }

  // Count generated particles, not reconstructed tracks or split PVs.
  template <typename Name>
  void fillSignalLoss(GenEvent const& event, Name name, float pt)
  {
    if (!genCuts.cfgGenMultPercentile) {
      registry.fill(HIST("SignalLoss/ByMultiplicity/Denominator/") + name, event.type, pt, event.multiplicity, event.impactParameter);
      if (event.nReco > 0) {
        registry.fill(HIST("SignalLoss/ByMultiplicity/Numerator/") + name, event.type, pt, event.multiplicity, event.impactParameter);
      }
      return;
    }
    event.fill(registry, HIST("SignalLoss/Denominator/") + name, pt);
    if (event.nReco > 0) {
      event.fill(registry, HIST("SignalLoss/Numerator/") + name, pt);
    }
  }

  void fillPrimary(GenEvent const& event, aod::McParticle const& particle)
  {
    if (!particle.isPhysicalPrimary() || !genCuts.passesRapidity(particle.y())) {
      return;
    }
    if (includesSignalLossGroup(SignalLossPiKP)) {
      switch (particle.pdgCode()) {
        case PDG_t::kKPlus:
          fillSignalLoss(event, HIST("KPlus"), particle.pt());
          return;
        case -PDG_t::kKPlus:
          fillSignalLoss(event, HIST("KMinus"), particle.pt());
          return;
        case PDG_t::kProton:
          fillSignalLoss(event, HIST("Proton"), particle.pt());
          return;
        case -PDG_t::kProton:
          fillSignalLoss(event, HIST("AntiProton"), particle.pt());
          return;
        case PDG_t::kPiPlus:
          fillSignalLoss(event, HIST("PiPlus"), particle.pt());
          return;
        case -PDG_t::kPiPlus:
          fillSignalLoss(event, HIST("PiMinus"), particle.pt());
          return;
        default:
          break;
      }
    }
    if (includesSignalLossGroup(SignalLossStrangeBaryons)) {
      switch (particle.pdgCode()) {
        case PDG_t::kLambda0:
          fillSignalLoss(event, HIST("Lambda"), particle.pt());
          return;
        case -PDG_t::kLambda0:
          fillSignalLoss(event, HIST("AntiLambda"), particle.pt());
          return;
        case PDG_t::kXiMinus:
          fillSignalLoss(event, HIST("XiMinus"), particle.pt());
          return;
        case -PDG_t::kXiMinus:
          fillSignalLoss(event, HIST("AntiXiPlus"), particle.pt());
          return;
        case PDG_t::kOmegaMinus:
          fillSignalLoss(event, HIST("OmegaMinus"), particle.pt());
          return;
        case -PDG_t::kOmegaMinus:
          fillSignalLoss(event, HIST("AntiOmegaPlus"), particle.pt());
          return;
        default:
          break;
      }
    }
  }

  // Count selected PVs once per generated collision, including collisions with no selected PV.
  template <typename Name>
  void fillPVCounts(Name key, float value, GenEvent const& event)
  {
    const int sameType = event.type == 1 ? event.nRecoInelGt0 : event.nReco;
    registry.fill(HIST("PVCounts/") + key + HIST("NAssocMCCollisions"), value, event.nReco, event.type);
    registry.fill(HIST("PVCounts/") + key + HIST("NAssocMCCollisionsSameType"), value, sameType, event.type);
  }

  template <typename Name>
  void fillRecoEstimatorQA(Name detector, int eventType, float recoCent, float mcCent, int nch, float signal, int nPV)
  {
    registry.fill(HIST("hCent") + detector + HIST("_corr"), recoCent, mcCent);
    if (multQA) {
      registry.fill(HIST("hNch") + detector + HIST("PVContr"), nch, nPV, eventType);
      registry.fill(HIST("h") + detector + HIST("pvContr"), recoCent, nPV, eventType);
      registry.fill(HIST("h") + detector + HIST("signalPVContr"), signal, nPV, eventType);
    } else {
      registry.fill(HIST("hCent") + detector + HIST("_rec"), recoCent, eventType);
    }
  }

  void processMCrec(soa::Join<aod::Collisions, aod::McCollisionLabels, aod::EvSels,
                              aod::PVMults, aod::FT0Mults, aod::FV0Mults,
                              aod::CentFT0Ms, aod::CentFV0As, aod::CentFT0Cs>::iterator const& collision,
                    GenMCCollisions const&,
                    BCsWithRCT const&)
  {
    if (!acceptEvent(collision, true)) {
      return;
    }

    if (!collision.has_mcCollision()) {
      registry.fill(HIST("fakeEvents"), 0); // no assoc. MC collisions
      return;
    }

    int evType = 0;
    registry.fill(HIST("hNEvents"), 10.5); // reco INEL
    if (collision.isInelGt0()) {
      evType += 1;
      registry.fill(HIST("hNEvents"), 11.5); // reco INEL>0
    }
    if (!cfgQAFT0M && !cfgQAFV0A && !cfgQAFT0C) {
      return;
    }

    const auto mcCollision = collision.mcCollision_as<GenMCCollisions>();
    int nTracksPVcontr = 0;
    if (multQA) {
      nTracksPVcontr = cfgPVContributorEtaMax.value == HalfEta ? collision.multNTracksPVetaHalf() : collision.multNTracksPVeta1();
    }

    if (cfgQAFT0M) {
      fillRecoEstimatorQA(HIST("FT0M"), evType, collision.centFT0M(), mcCollision.centFT0M(),
                          mcCollision.multMCFT0A() + mcCollision.multMCFT0C(), collision.multFT0M(), nTracksPVcontr);
    }
    if (cfgQAFV0A) {
      fillRecoEstimatorQA(HIST("FV0A"), evType, collision.centFV0A(), mcCollision.centFV0A(),
                          mcCollision.multMCFV0A(), collision.multFV0A(), nTracksPVcontr);
    }
    if (cfgQAFT0C) {
      fillRecoEstimatorQA(HIST("FT0C"), evType, collision.centFT0C(), mcCollision.centFT0C(),
                          mcCollision.multMCFT0C(), collision.multFT0C(), nTracksPVcontr);
    }
  }

  template <typename Collision>
  float getCentrality(Collision const& collision) const
  {
    if (centralityEstimator == "FT0C") {
      return collision.centFT0C();
    }
    if (centralityEstimator == "FV0A") {
      return collision.centFV0A();
    }
    if constexpr (requires { collision.centFT0A(); }) {
      if (centralityEstimator == "FT0A") {
        return collision.centFT0A();
      }
    }
    return collision.centFT0M();
  }

  // Reduce the set of selected PVs to one generator event. Use the PV with
  // most contributors for centrality; keep the counts for splitting QA.
  template <typename MCCollision>
  std::optional<GenEvent> selectGenEvent(MCCollision const& mcCollision, soa::SmallGroups<GenRecoCollisions> const& collisions, float generatorCentrality)
  {
    registry.fill(HIST("EventGen/hNEventsMC"), 0.5);
    // Include the vertex boundary, as in resonanceModuleInitializer's generator selection.
    if (genCuts.isZvtxcutGen.value && std::abs(mcCollision.posZ()) > genCuts.cutzvertexGen.value) {
      return std::nullopt;
    }
    registry.fill(HIST("EventGen/hNEventsMC"), 1.5);
    if (genCuts.cfgGenBCRCT.value && !genRCTChecker(mcCollision.template bc_as<BCsWithRCT>())) {
      return std::nullopt;
    }
    registry.fill(HIST("EventGen/hNEventsMC"), 2.5);
    registry.fill(HIST("EventGen/hZCollisionGen"), mcCollision.posZ());

    GenEvent event;
    event.multiplicity = genCuts.getMCMultiplicity(mcCollision);
    event.impactParameter = mcCollision.impactParameter();
    registry.fill(HIST("EventGen/hNEventsMC"), 3.5);
    if (genCuts.checkIsTrueINELgt0.value && mcCollision.isInelGt0()) {
      event.type = 1;
      registry.fill(HIST("EventGen/hNEventsMC"), 4.5);
    }

    float recoCent = 100.5f;
    int largestNContributors = -1;
    for (const auto& collision : collisions) {
      if (!acceptEvent(collision, false)) {
        continue;
      }
      const int nContributors = collision.multPVTotalContributors();
      if (nContributors > largestNContributors) {
        largestNContributors = nContributors;
        recoCent = getCentrality(collision);
      }
      if (event.nReco < static_cast<int>(event.contributors.size())) {
        event.contributors[event.nReco] = collision.numContrib();
      }
      ++event.nReco;
      if (collision.isInelGt0()) {
        ++event.nRecoInelGt0;
      }
    }
    event.centrality = genCuts.cfgGenMultPercentile.value ? generatorCentrality : recoCent;
    registry.fill(HIST("EventGen/h4MultCent_genMC"), event.type, event.centrality, event.multiplicity, event.impactParameter);
    if (event.nReco > 0) {
      registry.fill(HIST("EventGen/h4MultCent_recMC"), event.type, recoCent, event.multiplicity, event.impactParameter);
    }
    return event;
  }

  template <typename MCCollision>
  void processMCgenQA(MCCollision const& mcCollision,
                      aod::McParticles const& mcParticles,
                      soa::SmallGroups<GenRecoCollisions> const& collisions,
                      float generatorCentrality)
  {
    registry.fill(HIST("hNEventsMC"), 0.5);
    const auto event = selectGenEvent(mcCollision, collisions, generatorCentrality);
    if (!event) {
      return;
    }

    // Preserve standalone event-splitting QA without counting multiple PVs as multiple MC events.
    registry.fill(HIST("hNEventsMC"), 1.5);
    registry.fill(HIST("hNEventsMC"), 2.5);
    if (event->type == 1) {
      registry.fill(HIST("hNEventsMC"), 3.5);
    }
    // Count each MC event once per applicable association, independently of its Gen INEL>0 flag.
    if (event->nReco > 0) {
      registry.fill(HIST("hNEventsMC"), 4.5);
    }
    if (event->nRecoInelGt0 > 0) {
      registry.fill(HIST("hNEventsMC"), 5.5);
    }
    // Use the same MultsExtraMC counts as MC centrality. Dedicated joins expose only one percentile.
    if (cfgQAFT0M) {
      fillPVCounts(HIST("hNchFT0M"), mcCollision.multMCFT0A() + mcCollision.multMCFT0C(), *event);
      if constexpr (requires { mcCollision.centFT0M(); }) {
        fillPVCounts(HIST("hCentFT0M"), mcCollision.centFT0M(), *event);
      }
    }
    if (cfgQAFV0A) {
      fillPVCounts(HIST("hNchFV0A"), mcCollision.multMCFV0A(), *event);
      if constexpr (requires { mcCollision.centFV0A(); }) {
        fillPVCounts(HIST("hCentFV0A"), mcCollision.centFV0A(), *event);
      }
    }
    if (cfgQAFT0C) {
      fillPVCounts(HIST("hNchFT0C"), mcCollision.multMCFT0C(), *event);
      if constexpr (requires { mcCollision.centFT0C(); }) {
        fillPVCounts(HIST("hCentFT0C"), mcCollision.centFT0C(), *event);
      }
    }
    if (event->nReco == static_cast<int>(event->contributors.size())) {
      const auto [secondary, main] = std::minmax(event->contributors[0], event->contributors[1]);
      registry.fill(HIST("hNContributorsCorrelation"), secondary, main);
    }

    for (const auto& particle : mcParticles) {
      const bool selected = genCuts.fillResonance(registry, *event, mcParticles, particle);
      if constexpr (requires { mcCollision.centFT0M(); }) {
        if (selected && cfgFillTruthMass && cfgQAFT0M) {
          fillTruthMass(mcParticles, particle, mcCollision.centFT0M(), event->type);
        }
      }
      if (cfgFillXic) {
        fillXic(*event, mcParticles, particle);
      }
      if (cfgDoSignalLoss) {
        fillPrimary(*event, particle);
      }
    }
  }

  PROCESS_SWITCH(Initializereventqa, processMCrec, "Process Run 3 reconstructed MC", true);

  void processMCgen(GenMCCollisions::iterator const& mcCollision,
                    aod::McParticles const& mcParticles,
                    soa::SmallGroups<GenRecoCollisions> const& collisions,
                    BCsWithRCT const&)
  {
    processMCgenQA(mcCollision, mcParticles, collisions, genCuts.cfgGenMultPercentile ? getCentrality(mcCollision) : 100.5f);
  }
  PROCESS_SWITCH(Initializereventqa, processMCgen, "Process generator-level MC QA with all MC percentile inputs", true);

  void processMCgenFT0M(GenMCCollisionsFT0M::iterator const& mcCollision,
                        aod::McParticles const& mcParticles,
                        soa::SmallGroups<GenRecoCollisions> const& collisions,
                        BCsWithRCT const&)
  {
    processMCgenQA(mcCollision, mcParticles, collisions, mcCollision.centFT0M());
  }
  PROCESS_SWITCH(Initializereventqa, processMCgenFT0M, "Process generator-level MC QA with only the FT0M MC percentile input", false);

  void processMCgenFT0C(GenMCCollisionsFT0C::iterator const& mcCollision,
                        aod::McParticles const& mcParticles,
                        soa::SmallGroups<GenRecoCollisions> const& collisions,
                        BCsWithRCT const&)
  {
    processMCgenQA(mcCollision, mcParticles, collisions, mcCollision.centFT0C());
  }
  PROCESS_SWITCH(Initializereventqa, processMCgenFT0C, "Process generator-level MC QA with only the FT0C MC percentile input", false);

  void processMCgenFV0A(GenMCCollisionsFV0A::iterator const& mcCollision,
                        aod::McParticles const& mcParticles,
                        soa::SmallGroups<GenRecoCollisions> const& collisions,
                        BCsWithRCT const&)
  {
    processMCgenQA(mcCollision, mcParticles, collisions, mcCollision.centFV0A());
  }
  PROCESS_SWITCH(Initializereventqa, processMCgenFV0A, "Process generator-level MC QA with only the FV0A MC percentile input", false);

  void processMCgenNoCent(GenMCCollisionsNoCent::iterator const& mcCollision,
                          aod::McParticles const& mcParticles,
                          soa::SmallGroups<GenRecoCollisions> const& collisions,
                          BCsWithRCT const&)
  {
    processMCgenQA(mcCollision, mcParticles, collisions, 100.5f);
  }
  PROCESS_SWITCH(Initializereventqa, processMCgenNoCent, "Process generator-level MC QA using reconstructed centrality without MC percentile inputs", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  return WorkflowSpec{
    adaptAnalysisTask<Initializereventqa>(context),
  };
}
