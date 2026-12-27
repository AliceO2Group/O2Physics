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
//
/// \file hResonanceCorrelation.cxx
/// \brief This task serves to do hadron-resonance correlation studies.
///  The yield will be calculated using the two-particle correlation method.
///  Trigger particle : Hadrons
///  Associated Particles : Phi, K*0
///  this task requires the hResonanceCorrelationFilter to have been run before.
///
/// \author Hirak Kumar Koley (hirak.koley@cern.ch)

#include "PWGLF/DataModel/LFHResonanceCorrelationTables.h"
#include "PWGLF/DataModel/mcCentrality.h"
#include "PWGLF/Utils/inelGt.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <DataFormatsParameters/GRPMagField.h>
#include <Framework/ASoA.h>
#include <Framework/ASoAHelpers.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/BinningPolicy.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/StaticFor.h>
#include <Framework/runDataProcessing.h>

#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <THn.h>
#include <TList.h>
#include <TPDGCode.h>
#include <TString.h>

#include <fmt/format.h>

#include <Rtypes.h>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

using namespace o2;
using namespace o2::constants::math;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::constants::physics;

using TracksComplete = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA>;
using AssocPhis = soa::Join<aod::AssocPhis>;
using AssocKstars = soa::Join<aod::AssocKstars>;

struct HResonanceCorrelation {
  // for efficiency corrections if requested
  Service<o2::ccdb::BasicCCDBManager> ccdb{};

  Service<o2::framework::O2DatabasePDG> pdgDB{};
  o2::pwglf::ParticleCounter<o2::framework::O2DatabasePDG> mCounter;

  HistogramRegistry histos{"Histos", {}, OutputObjHandlingPolicy::AnalysisObject};

  struct : ConfigurableGroup {
    std::string prefix = "masterConfigurations";
    Configurable<int> collisionHasTriggOrAssoc{"collisionHasTriggOrAssoc", 0, "require the collisions containing (0:no requirement 1:trig 2:assoc 3:trig or assoc 4:trig and assoc"};
    Configurable<bool> doFullCorrelationStudy{"doFullCorrelationStudy", true, "if true, do full correlation study by creating all THnSparse histograms for the correlation function"};
    Configurable<bool> doCorrelationHadron{"doCorrelationHadron", false, "do Hadron correlation"};
    Configurable<bool> doCorrelationPhi{"doCorrelationPhi", false, "do Phi correlation"};
    Configurable<bool> doCorrelationKstar{"doCorrelationKstar", false, "do K*0 correlation"};
    Configurable<bool> doCorrelationPion{"doCorrelationPion", false, "do Pion correlation"};
    Configurable<bool> doCorrelationKaon{"doCorrelationKaon", false, "do Kaon correlation"};
    Configurable<bool> doGenEventSelection{"doGenEventSelection", true, "use event selections when performing closure test for the gen events"};
    // Used by the generator-level (MC-truth) selection in processPrediction,
    // not by isSelectedEvents() below -- that's a different, reconstructed-
    // level selection now driven entirely by configEvents.* to match the
    // filter task (hResonanceCorrelationFilter.cxx) exactly.
    Configurable<bool> selectINELgtZERO{"selectINELgtZERO", true, "select INEL>0 events (generator level, see processPrediction)"};
    // Still used directly by the closure-test/prediction blocks (reconstructed
    // vs. generated z-vertex checks), independent of isSelectedEvents().
    Configurable<float> zVertexCut{"zVertexCut", 10, "Cut on PV position (closure test / prediction only)"};
    Configurable<bool> skipUnderOverflowInTHn{"skipUnderOverflowInTHn", false, "skip under/overflow in THns"};
    Configurable<int> mixingParameter{"mixingParameter", 10, "how many events are mixed"};
    Configurable<bool> doMCassociation{"doMCassociation", false, "fill everything only for MC associated"};
    Configurable<bool> doTriggPhysicalPrimary{"doTriggPhysicalPrimary", false, "require physical primary for trigger particles"};
    Configurable<bool> doSeparateFT0Prediction{"doSeparateFT0Prediction", false, "separate FT0M to FT0A and FT0C in prediction process"};
    Configurable<bool> useCentralityinPrediction{"useCentralityinPrediction", false, "if true, use centrality instead of multiplisity"};
    Configurable<bool> doMirroringInDelataEta{"doMirroringInDelataEta", false, "if true, fill only positive delta eta and mirror the negative side in post processing, Adjust the delta axis!"};
    Configurable<bool> fillCorrelationHistWithMass{"fillCorrelationHistWithMass", false, "if true, fill correlation histograms with particle mass"};
  } masterConfigurations;

  // h-K*0 candidate-type options. Both need the AssocKstars table written by
  // hResonanceCorrelationFilter.cxx with the kstarType column; like-sign
  // candidates additionally need the filter run with
  // configKstarLikeSign.doLikeSignKstar=true. The existing combined outputs
  // (sameEvent|mixedEvent/{Signal,LeftBg,RightBg}/Kstar0, hKstarInvMass,
  // hKstarMixedEventInvMass) always hold ONLY the unlike-sign K*0 + anti-K*0
  // candidates, whatever these two switches are set to.
  //   doKstarSeparately: additionally fill K*0 (K+pi-) and anti-K*0 (K-pi+)
  //                     separately -> .../Kstar0Part and .../Kstar0Anti
  //                     (Signal, LeftBg, RightBg), plus hKstarInvMassPart/Anti.
  //   doKstarLikeSign : fill like-sign K+pi+ / K-pi- candidates ->
  //                     .../Kstar0LSPos and .../Kstar0LSNeg (signal-mass window
  //                     only; in mass mode the full mass axis), plus
  //                     hKstarInvMassLSPos/LSNeg.
  // Not supported with processMixedEventHKstarsInBuffer (use
  // processMixedEventHKstars for these outputs).
  // Memory: every extra THnF is as large as the existing Kstar0 ones; the
  // split adds 6 SE + 6 ME THnFs, the like-sign 2 SE + 2 ME.
  Configurable<bool> doKstarSeparately{"doKstarSeparately", false, "fill K*0 (K+pi-) and anti-K*0 (K-pi+) correlations separately, in addition to the combined ones"};
  Configurable<bool> requireKstarDecayToKPi{"requireKstarDecayToKPi", true, "generated K*0 (efficiency denominator): count only K*0 -> K+- pi-+ (exactly one kaon and one pion daughter, opposite charge)"};
  Configurable<bool> doKstarLikeSign{"doKstarLikeSign", false, "fill like-sign (K+pi+, K-pi-) K*0 candidates for the combinatorial-background estimate (needs configKstarLikeSign.doLikeSignKstar in the filter)"};

  // Trigger-selection-mode flags: which trigger-pT bin to require (if
  // processSelectEventWithTrigger is enabled), a charge cut on the trigger
  // particle, and whether to use the event's leading particle as the sole
  // trigger instead of every trigger candidate.
  struct : ConfigurableGroup {
    std::string prefix = "triggerSelection";
    Configurable<int> triggerBinToSelect{"triggerBinToSelect", 0, "trigger bin to select on if processSelectEventWithTrigger enabled"};
    Configurable<int> triggerParticleCharge{"triggerParticleCharge", 0, "For checks, if 0 all charged tracks, if -1 only neg., if 1 only positive"};
    Configurable<bool> useTheLeadingParticleAsTrigger{"useTheLeadingParticleAsTrigger", false, "if true, use the leading particle in the event as trigger particle"};
  } triggerSelection;

  // MC-truth physical-primary requirements, reconstructed-level and
  // generator-level respectively.
  struct : ConfigurableGroup {
    std::string prefix = "mcSelections";
    Configurable<bool> doAssocPhysicalPrimary{"doAssocPhysicalPrimary", false, "require physical primary for associated particles"};
    Configurable<bool> doAssocPhysicalPrimaryInGen{"doAssocPhysicalPrimaryInGen", false, "require physical primary for associated particles in Generated Partilces"};
  } mcSelections;

  // Histogram-booking/filling toggles, not physics cuts.
  struct : ConfigurableGroup {
    std::string prefix = "qaSwitches";
    Configurable<bool> doMixingQAandEventQA{"doMixingQAandEventQA", true, "if true, add EvnetQA and MixingQA hist to histos"};
    Configurable<bool> doDeltaPhiStarCheck{"doDeltaPhiStarCheck", false, "if true, create and fill delta phi star histograms"};
  } qaSwitches;

  // Generic phase-space cuts used across trigger, associated AND gen-level
  // (MC-truth) particles alike -- not species- or reco/gen-specific, so not
  // folded into configTriggerTracks/configAssocTracks.
  struct : ConfigurableGroup {
    std::string prefix = "phaseSpaceSelections";
    Configurable<float> etaSel{"etaSel", 0.8, "Selection in eta for trigger and associated particles"};
    Configurable<float> ySel{"ySel", 0.5, "Selection in rapidity for consistency checks"};
  } phaseSpaceSelections;

  // Reconstructed-event selection cuts -- deliberately the same cut set and
  // names as configEvents in hResonanceCorrelationFilter.cxx, so a collision
  // that was selected to produce the trigger/associated/candidate tables is
  // selected identically here (previously this task re-derived its own,
  // different cut list via isisCollisionSelect()/isisCollisionSelectPbPb(),
  // which could disagree with the filter task's selection).
  struct : ConfigurableGroup {
    std::string prefix = "configEvents";
    Configurable<float> cfgEvtZvtx{"cfgEvtZvtx", 10.0f, "Evt sel: Max. z-Vertex (cm)"};
    Configurable<bool> cfgEvtTriggerTVXSel{"cfgEvtTriggerTVXSel", true, "Evt sel: triggerTVX selection (MB)"};
    Configurable<bool> cfgEvtNoTFBorderCut{"cfgEvtNoTFBorderCut", true, "Evt sel: apply TF border cut"};
    Configurable<bool> cfgEvtNoITSROFrameBorderCut{"cfgEvtNoITSROFrameBorderCut", true, "Evt sel: apply NoITSRO border cut"};
    Configurable<bool> cfgEvtSel8{"cfgEvtSel8", true, "Evt Sel 8 check for offline selection"};
    Configurable<bool> cfgEvtNoSameBunchPileupCut{"cfgEvtNoSameBunchPileupCut", true, "Evt sel: reject collisions associated with the same found-by-T0 bunch crossing"};
    Configurable<bool> cfgEvtIsINELgt0{"cfgEvtIsINELgt0", true, "Evt sel: require INEL>0 (>=1 PV track in |eta|<1); same cut for data, MC-reco and the generated-level denominators"};
    Configurable<bool> cfgEvtGoodZvtxFT0vsPVCut{"cfgEvtGoodZvtxFT0vsPVCut", true, "Evt sel: require small difference between z-vertex from PV and from FT0"};
  } configEvents;

  // Axes - configurable for smaller sizes
  struct : ConfigurableGroup {
    std::string prefix = "axesConfigurations";
    ConfigurableAxis axisMult{"axisMult", {VARIABLE_WIDTH, 0.0f, 0.01f, 1.0f, 10.0f, 20.0f, 30.0f, 40.0f, 50.0f, 70.0f, 100.0f}, "Mixing bins - multiplicity"};
    ConfigurableAxis axisVtxZ{"axisVtxZ", {VARIABLE_WIDTH, -10.0f, -8.f, -6.f, -4.f, -2.f, 0.f, 2.f, 4.f, 6.f, 8.f, 10.f}, "Mixing bins - z-vertex"};
    ConfigurableAxis axisPhi{"axisPhi", {72, 0, TwoPI}, "#phi"};
    ConfigurableAxis axisEta{"axisEta", {80, -0.8, +0.8}, "#eta"};
    ConfigurableAxis axisDeltaPhi{"axisDeltaPhi", {72, -PIHalf, PIHalf * 3}, "delta #varphi axis for histograms"};
    ConfigurableAxis axisDeltaEta{"axisDeltaEta", {50, -1.6, 1.6}, "delta eta axis for histograms"};
    ConfigurableAxis axisPtAssoc{"axisPtAssoc", {VARIABLE_WIDTH, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 10.0}, "pt associated axis for histograms"};
    ConfigurableAxis axisPtTrigger{"axisPtTrigger", {VARIABLE_WIDTH, 0.0, 1.0, 2.0, 3.0, 100}, "pt associated axis for histograms"};
    ConfigurableAxis axisPtQA{"axisPtQA", {VARIABLE_WIDTH, 0.0f, 0.1f, 0.2f, 0.3f, 0.4f, 0.5f, 0.6f, 0.7f, 0.8f, 0.9f, 1.0f, 1.1f, 1.2f, 1.3f, 1.4f, 1.5f, 1.6f, 1.7f, 1.8f, 1.9f, 2.0f, 2.2f, 2.4f, 2.6f, 2.8f, 3.0f, 3.2f, 3.4f, 3.6f, 3.8f, 4.0f, 4.4f, 4.8f, 5.2f, 5.6f, 6.0f, 6.5f, 7.0f, 7.5f, 8.0f, 9.0f, 10.0f, 11.0f, 12.0f, 13.0f, 14.0f, 15.0f, 17.0f, 19.0f, 21.0f, 23.0f, 25.0f, 30.0f, 35.0f, 40.0f, 50.0f}, "pt axis for QA histograms"};
    ConfigurableAxis axisMassNSigma{"axisMassNSigma", {40, -2, 2}, "Axis for mass Nsigma"};
    // Bounds must stay >= the filter task's own acceptance pre-cut
    // (hResonanceCorrelationFilter.cxx: peakMass +/- maxMassNSigma*sigma,
    // ~[0.998, 1.041] GeV for Phi and ~[0.654, 1.137] GeV for K*0 by
    // default) -- anything narrower here silently underflows/overflows
    // candidates the filter already let through, before fillCorrelationHistWithMass
    // ever gets a chance to keep them. Bin count trimmed from the previous
    // 300 (which spanned mostly-empty ranges, e.g. Phi out to 1.31 GeV) down
    // to what the narrower, physically-relevant range actually needs while
    // keeping comparable or finer MeV/bin resolution for the post-processing fit.
    ConfigurableAxis axisPhiMass{"axisPhiMass", {100, 0.99f, 1.05f}, "Inv. Mass (GeV/c^{2})"};
    ConfigurableAxis axisMultEfficiency{"axisMultEfficiency", {105, 0.0f, 105.0f}, "fine multiplicity axis for the K*0 efficiency histograms (as in kstar0analysis)"};
    ConfigurableAxis axisKstarMass{"axisKstarMass", {150, 0.65f, 1.15f}, "Inv. Mass (GeV/c^{2})"};
    ConfigurableAxis axisMultiplicity{"axisMultiplicity", {VARIABLE_WIDTH, 0, 20, 40, 60, 100, 120, 140, 160, 180, 200, 220, 240, 260, 280, 300}, "Binning of the Multiplicity axis in model prediction process"};
    ConfigurableAxis axisMidrapidityMultiplicity{"axisMidrapidityMultiplicity", {VARIABLE_WIDTH, 0, 20, 40, 60, 100, 120, 140, 160, 180, 200, 220, 240, 260, 280, 300}, "Binning of the Midrapidity Multiplicity axis in model prediction process"};
  } axesConfigurations;

  // for topo var QA
  // Per-species, peak-relative mass windows: a single shared
  // `massWindowConfigurations` comparing raw assocCandidate.mass() directly
  // against these bounds would break isLeftBg structurally (it requires a
  // NEGATIVE mass, which raw mass never is), and sharing one window between
  // Phi and K*0 leaves one species' tuned range (Phi's, ~1.0-1.04 GeV)
  // entirely outside the other's candidate mass range (K*0's filter-level
  // cut is 0.796-0.996 GeV), making K*0's RightBg structurally unreachable.
  //
  // Instead, classify using delta = mass - peakMass (a real signed quantity,
  // so isLeftBg is reachable), with each species' own peak mass and its own
  // effective sigma, in its own struct. maxPeakNSigma/minBgNSigma/maxBgNSigma
  // are genuinely "number of sigma" (2, 3, 6 by default), multiplied by
  // `sigma` (in GeV) to get the actual mass-offset bounds.
  //
  // `sigma` defaults here are PDG Gamma/2.355 (treating the natural
  // Breit-Wigner width as if it were a Gaussian FWHM) -- a reasonable
  // placeholder for K*0, where the ~47 MeV natural width likely dominates
  // over detector resolution, but LIKELY AN UNDERESTIMATE for Phi, whose
  // ~4.2 MeV natural width is probably smaller than your actual track
  // momentum resolution. Refit both from your own reconstructed invariant
  // mass peak (Voigt / BW (x) Gaussian) once you have statistics, and update
  // `sigma` here -- everything else (the Nsigma multipliers) stays valid.
  struct : ConfigurableGroup {
    std::string prefix = "massWindowConfigurationsPhi";
    Configurable<float> peakMass{"peakMass", 1.019455f, "Phi(1020) PDG mass (GeV), used as delta = mass - peakMass"};
    Configurable<float> sigma{"sigma", 0.0018f, "effective width (GeV) for the Nsigma windows below -- PDG Gamma/2.355 placeholder, refit from your own peak"};
    Configurable<float> maxPeakNSigma{"maxPeakNSigma", 2, "Signal region half-width, in units of sigma"};
    Configurable<float> minBgNSigma{"minBgNSigma", 3, "Bg region edge closest to peak, in units of sigma"};
    Configurable<float> maxBgNSigma{"maxBgNSigma", 6, "Bg region edge furthest from peak, in units of sigma"};
  } massWindowConfigurationsPhi; // allows for gap between peak and bg in case someone wants to

  struct : ConfigurableGroup {
    std::string prefix = "massWindowConfigurationsKstar";
    Configurable<float> peakMass{"peakMass", 0.89555f, "K*0(892) PDG mass (GeV), used as delta = mass - peakMass"};
    Configurable<float> sigma{"sigma", 0.0201f, "effective width (GeV) for the Nsigma windows below -- PDG Gamma/2.355 placeholder, refit from your own peak"};
    Configurable<float> maxPeakNSigma{"maxPeakNSigma", 2, "Signal region half-width, in units of sigma"};
    Configurable<float> minBgNSigma{"minBgNSigma", 3, "Bg region edge closest to peak, in units of sigma"};
    Configurable<float> maxBgNSigma{"maxBgNSigma", 6, "Bg region edge furthest from peak, in units of sigma"};
  } massWindowConfigurationsKstar; // allows for gap between peak and bg in case someone wants to

  // Implementation of on-the-spot efficiency correction
  struct : ConfigurableGroup {
    std::string prefix = "efficiencyFlags";
    Configurable<bool> applyEfficiencyCorrection{"applyEfficiencyCorrection", false, "apply efficiency correction"};
    Configurable<bool> applyEfficiencyForTrigger{"applyEfficiencyForTrigger", false, "apply efficiency correction for the trigger particle"};
    Configurable<bool> applyEfficiencyPropagation{"applyEfficiencyPropagation", false, "propagate also the efficiency uncertainty"};
    Configurable<bool> applyPurityHadron{"applyPurityHadron", false, "apply the purity correction for associated hadrons"};
    Configurable<bool> applyPurityTrigger{"applyPurityTrigger", false, "apply the purity correction for trigger particle"};
    Configurable<bool> applyEffAsFunctionOfMult{"applyEffAsFunctionOfMult", false, "apply efficiency as a function of multiplicity as well"};
    Configurable<bool> applyEffAsFunctionOfMultAndPhi{"applyEffAsFunctionOfMultAndPhi", false, "apply efficiency as a function of multiplicity and phi"};
  } efficiencyFlags;
  struct : ConfigurableGroup {
    std::string prefix = "ccdbConfigurations";
    Configurable<std::string> ccdburl{"ccdburl", "http://alice-ccdb.cern.ch", "url of the ccdb repository to use"};
    Configurable<std::string> efficiencyCCDBPath{"efficiencyCCDBPath", "GLO/Config/GeometryAligned", "Path of the efficiency corrections"};
  } ccdbConfigurations;

  // Configurables for doing subwagon systematics.
  // Split by who they apply to (trigger hadron vs. associated particle).
  // requireDCAzCut is the one genuinely shared switch (it toggles the DCAz
  // cut for BOTH isValidTrigger() and the assoc selection); rather than its
  // own single-entry group, it lives in `checks` below alongside the other
  // small behavioral toggles.
  struct : ConfigurableGroup {
    std::string prefix = "configTriggerTracks";
    Configurable<int> minTPCNCrossedRowsTrigger{"minTPCNCrossedRowsTrigger", 70, "Minimum TPC crossed rows (trigger)"};
    Configurable<bool> triggerRequireITS{"triggerRequireITS", true, "require ITS signal in trigger tracks"};
    Configurable<int> triggerMaxTPCSharedClusters{"triggerMaxTPCSharedClusters", 200, "maximum number of shared TPC clusters (inclusive)"};
    Configurable<bool> triggerRequireL0{"triggerRequireL0", false, "require ITS L0 cluster for trigger"};
    // DCA variation from basic formula: |DCAxy| <  0.004f + (0.013f / pt)
    Configurable<float> dcaXYconstant{"dcaXYconstant", 0.004, "[0] in |DCAxy| < [0]+[1]/pT"};
    Configurable<float> dcaXYpTdep{"dcaXYpTdep", 0.013, "[1] in |DCAxy| < [0]+[1]/pT"};
    Configurable<float> dcaZconstant{"dcaZconstant", 0.004, "[0] in |DCAz| < [0]+[1]/pT"};
    Configurable<float> dcaZpTdep{"dcaZpTdep", 0.013, "[1] in |DCAz| < [0]+[1]/pT"};
  } configTriggerTracks;

  struct : ConfigurableGroup {
    std::string prefix = "configAssocTracks";
    Configurable<int> minTPCNCrossedRowsAssociated{"minTPCNCrossedRowsAssociated", 70, "Minimum TPC crossed rows (associated)"};
    Configurable<bool> assocRequireITS{"assocRequireITS", true, "require ITS signal in associated primary tracks"};
    Configurable<int> assocMaxTPCSharedClusters{"assocMaxTPCSharedClusters", 200, "maximum number of shared TPC clusters (inclusive) for assoc primary tracks"};
    Configurable<bool> assocRequireL0{"assocRequireL0", true, "require ITS L0 cluster for assoc primary track"};
    // DCA variation from basic formula: |DCAxy| <  0.004f + (0.013f / pt)
    Configurable<float> dcaXYconstantAssoc{"dcaXYconstantAssoc", 0.004, "[0] in |DCAxy| < [0]+[1]/pT"};
    Configurable<float> dcaXYpTdepAssoc{"dcaXYpTdepAssoc", 0.013, "[1] in |DCAxy| < [0]+[1]/pT"};
    Configurable<float> dcaZconstantAssoc{"dcaZconstantAssoc", 0.004, "[0] in |DCAz| < [0]+[1]/pT"};
    Configurable<float> dcaZpTdepAssoc{"dcaZpTdepAssoc", 0.013, "[1] in |DCAz| < [0]+[1]/pT"};
  } configAssocTracks;

  struct : ConfigurableGroup {
    std::string prefix = "checks";

    // on the fly correction instead of mixingParameter
    Configurable<bool> doOnTheFlyFlattening{"doOnTheFlyFlattening", 0, "enable an on-the-fly correction instead of using mixing"};
    Configurable<bool> doAutocorrelationRejection{"doAutocorrelationRejection", true, "reject pairs where trigger Id is the same as daughter particle Id"};
    Configurable<bool> requireDCAzCut{"requireDCAzCut", false, "require DCAz cut for trigger and associated primary tracks"};
  } checks;

  struct ValidCollision {
    struct ValidParticle {
      float eta = 0.f;
      float phi = 0.f;
      float pt = 0.f;
      int region = -1;
      float efficiency = 1.f;
      float efficiencyError = 0.f;
      float mass = 0.f; // only meaningful for Phi/K*0 buffered candidates when
                        // masterConfigurations.fillCorrelationHistWithMass is
                        // set; unused (stays 0) for trigger particles and for
                        // Pion/Kaon/Hadron, which never carry a mass axis.
      // no species tag stored here: the `type` argument to addValidParticle
      // below (-1 = trigger, else Phi/K*0) only decides which vector this
      // particle goes into; once stored, nothing reads it back.
    };
    float pvz = 0.f;
    float mult = 0.f;
    std::vector<ValidParticle> trigParticles;
    std::vector<ValidParticle> assocParticles;
    void addValidParticle(float eta, float phi, float pt, int region, float efficiency, float efficiencyError, int type, float mass = 0.f)
    {
      ValidParticle particle{.eta = eta, .phi = phi, .pt = pt, .region = region, .efficiency = efficiency, .efficiencyError = efficiencyError, .mass = mass};

      if (type == -1) {
        trigParticles.push_back(particle);
      } else {
        assocParticles.push_back(particle);
      }
    }
  };

  using ValidCollisions = std::vector<std::vector<ValidCollision>>;
  ValidCollisions validCollisions;

  // objects to use for efficiency corrections
  TH2F* hEfficiencyTrigger = nullptr;
  TH3F* hEfficiencyTriggerMult = nullptr;
  THnF* hEfficiencyTriggerMultVsPhi = nullptr;
  TH2F* hEfficiencyPion = nullptr;
  TH2F* hEfficiencyKaon = nullptr;
  TH2F* hEfficiencyPhi = nullptr;
  THnF* hEfficiencyPhiMultVsPhi = nullptr;
  TH2F* hEfficiencyKstar = nullptr;
  THnF* hEfficiencyKstarMultVsPhi = nullptr;
  TH2F* hEfficiencyHadron = nullptr;
  TH3F* hEfficiencyHadronMult = nullptr;
  TH1F* hPurityHadron = nullptr;
  TH2F* hPurityHadronMult = nullptr;

  // objects to propagate the efficiency uncertainty
  TH2F* hEfficiencyUncertaintyTrigger = nullptr;
  TH3F* hEfficiencyUncertaintyTriggerMult = nullptr;
  TH2F* hEfficiencyUncertaintyPion = nullptr;
  TH2F* hEfficiencyUncertaintyKaon = nullptr;
  TH2F* hEfficiencyUncertaintyPhi = nullptr;
  TH2F* hEfficiencyUncertaintyKstar = nullptr;
  TH2F* hEfficiencyUncertaintyHadron = nullptr;
  TH3F* hEfficiencyUncertaintyHadronMult = nullptr;
  TH1F* hPurityUncertaintyHadron = nullptr;
  TH2F* hPurityUncertaintyHadronMult = nullptr;

  using BinningTypePP = ColumnBinningPolicy<aod::collision::PosZ, aod::cent::CentFT0M>;
  using BinningTypePbPb = ColumnBinningPolicy<aod::collision::PosZ, aod::cent::CentFT0C>;

  // collision slicing for mixed events
  Preslice<aod::TriggerTracks> collisionSliceTracks = aod::triggerTracks::collisionId;
  Preslice<aod::AssocHadrons> collisionSliceHadrons = aod::assocHadrons::collisionId;
  Preslice<aod::McParticles> perCollision = aod::mcparticle::mcCollisionId;
  Preslice<aod::AssocPhis> collisionSlicePhis = aod::assocPhis::collisionId;
  Preslice<aod::AssocKstars> collisionSliceKstars = aod::assocKstars::collisionId;

  // Kaon sits after Pion, taking the slot Hadron used to occupy (Hadron
  // moves to IndexHadron below) -- same reason Hadron itself sits outside
  // AssocParticleTypesNoHadron: the generator-level MC-truth matching used by
  // the closure test/prediction blocks further down is "intentionally
  // restricted to Pion only" (see the NOTE comments at their static_for<...>
  // calls) and was never extended to Kstar0 either, so Kaon joins Hadron
  // outside that group rather than shifting Pion's/Kstar0's/Phi's indices or
  // AssocParticleTypesNoHadron's boundary.
  static constexpr std::string_view Particlenames[] = {"Phi", "Kstar0", "Pion", "Kaon", "Hadron"};
  static constexpr int PdgCodes[] = {333, 313, 211, 321, 0}; // Hadron has no single PDG code; 0 is a harmless placeholder

  static constexpr int IndexPhi = 0;
  static constexpr int IndexKstar = 1;
  static constexpr int IndexPion = 2;
  static constexpr int IndexKaon = 3;
  static constexpr int IndexHadron = 4;

  uint16_t doCorrelation = 0;
  // Which species' processSameEventH<X>() is responsible for filling the
  // shared CollCutCounts/EventQA histograms for a given collision, computed
  // once in init() -- see the comment there. -1 means none of the same-event
  // process functions are actually enabled (bit + switch), so nothing fills them.
  int eventQAOwnerIndex = -1;
  int mRunNumber = 0;

  std::vector<std::vector<float>> axisRanges;

  static constexpr float MinRadiusTPC = 0.8;
  static constexpr float MaxRadiusTPC = 2.5;

  static constexpr float Neutral = 0.0;

  static constexpr int AssocParticleTypes = 5;         // Phi, Kstar0, Pion, Kaon, Hadron
  static constexpr int AssocParticleTypesNoHadron = 3; // Phi, Kstar0, Pion (Kaon excluded too -- see the comment above IndexKaon)

  /// Function to aid in calculating delta-phi
  /// \param phi1 first phi value
  /// \param phi2 second phi value
  double computeDeltaPhi(double phi1, double phi2)
  {
    double deltaPhi = phi1 - phi2;
    double shiftedDeltaPhi = RecoDecay::constrainAngle(deltaPhi, -PIHalf);
    return shiftedDeltaPhi;
  }

  /// Function to load efficiencies to memory from CCDB
  /// \param bc provided such that the run number can be used
  void initEfficiencyFromCCDB(aod::BCsWithTimestamps::iterator const& bc)
  {
    if (mRunNumber == bc.runNumber()) {
      return;
    }
    mRunNumber = bc.runNumber();
    LOG(info) << "Loading efficiencies from CCDB for run " << mRunNumber << " now...";
    auto timeStamp = bc.timestamp();

    TList* listEfficiencies = ccdb->getForTimeStamp<TList>(ccdbConfigurations.efficiencyCCDBPath, timeStamp);

    if (!listEfficiencies) {
      LOG(fatal) << "Problem getting TList object with efficiencies!";
    }

    hEfficiencyTrigger = dynamic_cast<TH2F*>(listEfficiencies->FindObject("hEfficiencyTrigger"));
    hEfficiencyTriggerMult = dynamic_cast<TH3F*>(listEfficiencies->FindObject("hEfficiencyTriggerMult"));
    hEfficiencyTriggerMultVsPhi = dynamic_cast<THnF*>(listEfficiencies->FindObject("hEfficiencyTriggerMultVsPhi"));
    hEfficiencyPhi = dynamic_cast<TH2F*>(listEfficiencies->FindObject("hEfficiencyPhi"));
    hEfficiencyPhiMultVsPhi = dynamic_cast<THnF*>(listEfficiencies->FindObject("hEfficiencyPhiMultVsPhi"));
    hEfficiencyKstar = dynamic_cast<TH2F*>(listEfficiencies->FindObject("hEfficiencyKstar"));
    hEfficiencyKstarMultVsPhi = dynamic_cast<THnF*>(listEfficiencies->FindObject("hEfficiencyKstarMultVsPhi"));
    hEfficiencyHadron = dynamic_cast<TH2F*>(listEfficiencies->FindObject("hEfficiencyHadron"));
    hEfficiencyHadronMult = dynamic_cast<TH3F*>(listEfficiencies->FindObject("hEfficiencyHadronMult"));
    hEfficiencyPion = dynamic_cast<TH2F*>(listEfficiencies->FindObject("hEfficiencyPion"));
    hEfficiencyKaon = dynamic_cast<TH2F*>(listEfficiencies->FindObject("hEfficiencyKaon"));
    hPurityHadron = dynamic_cast<TH1F*>(listEfficiencies->FindObject("hPurityHadron"));
    hPurityHadronMult = dynamic_cast<TH2F*>(listEfficiencies->FindObject("hPurityHadronMult"));
    hEfficiencyUncertaintyTrigger = dynamic_cast<TH2F*>(listEfficiencies->FindObject("hEfficiencyUncertaintyTrigger"));
    hEfficiencyUncertaintyTriggerMult = dynamic_cast<TH3F*>(listEfficiencies->FindObject("hEfficiencyUncertaintyTriggerMult"));
    hEfficiencyUncertaintyPhi = dynamic_cast<TH2F*>(listEfficiencies->FindObject("hEfficiencyUncertaintyPhi"));
    hEfficiencyUncertaintyKstar = dynamic_cast<TH2F*>(listEfficiencies->FindObject("hEfficiencyUncertaintyKstar"));
    hEfficiencyUncertaintyPion = dynamic_cast<TH2F*>(listEfficiencies->FindObject("hEfficiencyUncertaintyPion"));
    hEfficiencyUncertaintyKaon = dynamic_cast<TH2F*>(listEfficiencies->FindObject("hEfficiencyUncertaintyKaon"));
    hEfficiencyUncertaintyHadron = dynamic_cast<TH2F*>(listEfficiencies->FindObject("hEfficiencyUncertaintyHadron"));
    hEfficiencyUncertaintyHadronMult = dynamic_cast<TH3F*>(listEfficiencies->FindObject("hEfficiencyUncertaintyHadronMult"));
    hPurityUncertaintyHadron = dynamic_cast<TH1F*>(listEfficiencies->FindObject("hPurityUncertaintyHadron"));
    hPurityUncertaintyHadronMult = dynamic_cast<TH2F*>(listEfficiencies->FindObject("hPurityUncertaintyHadronMult"));
    if (efficiencyFlags.applyEfficiencyPropagation && !efficiencyFlags.applyEffAsFunctionOfMultAndPhi && !hEfficiencyUncertaintyTrigger)
      LOG(fatal) << "Problem getting hEfficiencyUncertaintyTrigger!";
    if (efficiencyFlags.applyEffAsFunctionOfMult && !hEfficiencyTriggerMult)
      LOG(fatal) << "Problem getting hEfficiencyTriggerMult!";
    LOG(info) << "Efficiencies now loaded for " << mRunNumber;
  }

  void init(InitContext const&)
  {
    mRunNumber = 0;
    hEfficiencyPion = 0x0;
    hEfficiencyKaon = 0x0;
    hEfficiencyPhi = 0x0;
    hEfficiencyKstar = 0x0;
    hEfficiencyUncertaintyTrigger = 0x0;
    hEfficiencyUncertaintyPion = 0x0;
    hEfficiencyUncertaintyKaon = 0x0;
    hEfficiencyUncertaintyPhi = 0x0;
    hEfficiencyUncertaintyKstar = 0x0;

    hEfficiencyHadron = 0x0;
    hPurityHadron = 0x0;
    hPurityUncertaintyHadron = 0x0;
    hEfficiencyUncertaintyHadron = 0x0;

    // set bitmap for convenience
    doCorrelation = 0;
    if (masterConfigurations.doCorrelationPhi)
      SETBIT(doCorrelation, IndexPhi);
    if (masterConfigurations.doCorrelationKstar)
      SETBIT(doCorrelation, IndexKstar);
    if (masterConfigurations.doCorrelationPion)
      SETBIT(doCorrelation, IndexPion);
    if (masterConfigurations.doCorrelationKaon)
      SETBIT(doCorrelation, IndexKaon);
    if (masterConfigurations.doCorrelationHadron)
      SETBIT(doCorrelation, IndexHadron);

    // Pick exactly one "owner" species for the shared CollCutCounts/EventQA
    // fills: the highest-priority species (Phi > Kstar > Pion > Kaon >
    // Hadron) that will actually run its processSameEventH<X>() (both its
    // doCorrelation bit AND its PROCESS_SWITCH on). Every processSameEventH<X>
    // calls isSelectedEvents(collision, eventQAOwnerIndex == IndexX) -- only
    // the owner's call passes fillHist=true, so a collision examined by
    // several same-event process functions in the same run (e.g. Phi and
    // K*0 both enabled) is still only counted once, instead of once per
    // enabled species.
    if (TESTBIT(doCorrelation, IndexPhi) && doprocessSameEventHPhis) {
      eventQAOwnerIndex = IndexPhi;
    } else if (TESTBIT(doCorrelation, IndexKstar) && doprocessSameEventHKstars) {
      eventQAOwnerIndex = IndexKstar;
    } else if (TESTBIT(doCorrelation, IndexPion) && doprocessSameEventHPions) {
      eventQAOwnerIndex = IndexPion;
    } else if (TESTBIT(doCorrelation, IndexKaon) && doprocessSameEventHKaons) {
      eventQAOwnerIndex = IndexKaon;
    } else if (TESTBIT(doCorrelation, IndexHadron) && doprocessSameEventHHadrons) {
      eventQAOwnerIndex = IndexHadron;
    }

    // Store axis ranges to prevent spurious filling
    // axis status:
    // --- Delta-phi is safe -> math forbids insanity
    // --- Delta-eta depends on pre-filter -> check
    // --- pT assoc depends on binning -> check
    // --- vertex Z is safe -> skipped at evsel level
    // --- multiplicity -> check

    // grab axis edge from ConfigurableAxes
    const AxisSpec preAxisDeltaPhi{axesConfigurations.axisDeltaPhi, "#Delta#varphi"};
    const AxisSpec preAxisDeltaEta{axesConfigurations.axisDeltaEta, "#Delta#eta"};
    const AxisSpec preAxisPtAssoc{axesConfigurations.axisPtAssoc, "#it{p}_{T}^{assoc} (GeV/c)"};
    const AxisSpec preAxisPtTrigger{axesConfigurations.axisPtTrigger, "#it{p}_{T}^{trigger} (GeV/c)"};
    const AxisSpec preAxisVtxZ{axesConfigurations.axisVtxZ, "vertex Z (cm)"};
    const AxisSpec preAxisMult{axesConfigurations.axisMult, "mult percentile"};
    const AxisSpec axisPtPhi{axesConfigurations.axisPtAssoc, "#it{p}_{T}^{#phi} (GeV/c)"};
    const AxisSpec preAxisMultiplicity{axesConfigurations.axisMultiplicity, "multiplicity"};

    // store the original axes in specific TH1Cs for completeness
    histos.add("axes/hDeltaPhiAxis", "", kTH1C, {preAxisDeltaPhi});
    histos.add("axes/hDeltaEtaAxis", "", kTH1C, {preAxisDeltaEta});
    histos.add("axes/hPtAssocAxis", "", kTH1C, {preAxisPtAssoc});
    histos.add("axes/hPtTriggerAxis", "", kTH1C, {preAxisPtTrigger});
    histos.add("axes/hVertexZAxis", "", kTH1C, {preAxisVtxZ});
    histos.add("axes/hMultAxis", "", kTH1C, {preAxisMult});
    histos.add("axes/hMultiplicityAxis", "", kTH1C, {preAxisMultiplicity});

    std::vector<double> edgesDeltaPhiOrig = preAxisDeltaPhi.binEdges;
    std::vector<double> edgesDeltaEtaOrig = preAxisDeltaEta.binEdges;
    std::vector<double> edgesPtAssocOrig = preAxisPtAssoc.binEdges;
    std::vector<double> edgesPtTriggerOrig = preAxisPtTrigger.binEdges;
    std::vector<double> edgesVtxZOrig = preAxisVtxZ.binEdges;
    std::vector<double> edgesMultOrig = preAxisMult.binEdges;
    std::vector<double> edgesMultiplicityOrig = preAxisMultiplicity.binEdges;

    std::vector<float> rangesDeltaPhi = {static_cast<float>(edgesDeltaPhiOrig[0]), static_cast<float>(edgesDeltaPhiOrig[edgesDeltaPhiOrig.size() - 1])};
    std::vector<float> rangesDeltaEta = {static_cast<float>(edgesDeltaEtaOrig[0]), static_cast<float>(edgesDeltaEtaOrig[edgesDeltaEtaOrig.size() - 1])};
    std::vector<float> rangesPtAssoc = {static_cast<float>(edgesPtAssocOrig[0]), static_cast<float>(edgesPtAssocOrig[edgesPtAssocOrig.size() - 1])};
    std::vector<float> rangesPtTrigger = {static_cast<float>(edgesPtTriggerOrig[0]), static_cast<float>(edgesPtTriggerOrig[edgesPtTriggerOrig.size() - 1])};
    std::vector<float> rangesVtxZ = {static_cast<float>(edgesVtxZOrig[0]), static_cast<float>(edgesVtxZOrig[edgesVtxZOrig.size() - 1])};
    std::vector<float> rangesMult = {static_cast<float>(edgesMultOrig[0]), static_cast<float>(edgesMultOrig[edgesMultOrig.size() - 1])};
    std::vector<float> rangesMultiplicity = {static_cast<float>(edgesMultiplicityOrig[0]), static_cast<float>(edgesMultiplicityOrig[edgesMultiplicityOrig.size() - 1])};

    axisRanges.emplace_back(rangesDeltaPhi);
    axisRanges.emplace_back(rangesDeltaEta);
    axisRanges.emplace_back(rangesPtAssoc);
    axisRanges.emplace_back(rangesPtTrigger);
    axisRanges.emplace_back(rangesVtxZ);
    axisRanges.emplace_back(rangesMult);
    axisRanges.emplace_back(rangesMultiplicity);

    std::vector<double> edgesDeltaPhi;
    std::vector<double> edgesDeltaEta;
    std::vector<double> edgesPtAssoc;
    std::vector<double> edgesPtTrigger;
    std::vector<double> edgesVtxZ;
    std::vector<double> edgesMult;
    std::vector<double> edgesMultiplicity;

    // v--- skipUnderOverflowInTHn ---v
    //
    // if enabled, this will change the axes such that they will solely cover the interval from
    // edge[1] to edge[n-1]; this will mean that the bin 1 and bin N will be stored in
    // under / overflow bins and will have to be manually unpacked. Do not forget to do the manual
    // unpacking a posteriori!
    //
    // this feature is meant to save memory conveniently.
    // it should actually be implemented centrally in ROOT but ok, this will do it for now.

    int offset = masterConfigurations.skipUnderOverflowInTHn ? 1 : 0;
    // ===] delta-phi [===
    if (!preAxisDeltaPhi.nBins.has_value()) {
      // variable binning, use bins provided
      for (int i = offset; i < static_cast<int>(edgesDeltaPhiOrig.size()) - offset; i++)
        edgesDeltaPhi.emplace_back(edgesDeltaPhiOrig[i]);
    } else {
      // fixed binning, generate the bin edges on-the-spot
      double min = edgesDeltaPhiOrig[0];
      double delta = (edgesDeltaPhiOrig[1] - edgesDeltaPhiOrig[0]) / preAxisDeltaPhi.nBins.value();
      for (int i = offset; i < preAxisDeltaPhi.nBins.value() + 1 - offset; i++)
        edgesDeltaPhi.emplace_back(min + static_cast<double>(i) * delta);
    }
    // ===] delta-eta [===
    if (!preAxisDeltaEta.nBins.has_value()) {
      // variable binning, use bins provided
      for (int i = offset; i < static_cast<int>(edgesDeltaEtaOrig.size()) - offset; i++)
        edgesDeltaEta.emplace_back(edgesDeltaEtaOrig[i]);
    } else {
      // fixed binning, generate the bin edges on-the-spot
      double min = edgesDeltaEtaOrig[0];
      double delta = (edgesDeltaEtaOrig[1] - edgesDeltaEtaOrig[0]) / preAxisDeltaEta.nBins.value();
      for (int i = offset; i < preAxisDeltaEta.nBins.value() + 1 - offset; i++)
        edgesDeltaEta.emplace_back(min + static_cast<double>(i) * delta);
    }
    // ===] pt assoc [===
    if (!preAxisPtAssoc.nBins.has_value()) {
      // variable binning, use bins provided
      for (int i = offset; i < static_cast<int>(edgesPtAssocOrig.size()) - offset; i++)
        edgesPtAssoc.emplace_back(edgesPtAssocOrig[i]);
    } else {
      // fixed binning, generate the bin edges on-the-spot
      double min = edgesPtAssocOrig[0];
      double delta = (edgesPtAssocOrig[1] - edgesPtAssocOrig[0]) / preAxisPtAssoc.nBins.value();
      for (int i = offset; i < preAxisPtAssoc.nBins.value() + 1 - offset; i++)
        edgesPtAssoc.emplace_back(min + static_cast<double>(i) * delta);
    }
    // ===] pt trigger [===
    if (!preAxisPtTrigger.nBins.has_value()) {
      // variable binning, use bins provided
      for (int i = offset; i < static_cast<int>(edgesPtTriggerOrig.size()) - offset; i++)
        edgesPtTrigger.emplace_back(edgesPtTriggerOrig[i]);
    } else {
      // fixed binning, generate the bin edges on-the-spot
      double min = edgesPtTriggerOrig[0];
      double delta = (edgesPtTriggerOrig[1] - edgesPtTriggerOrig[0]) / preAxisPtTrigger.nBins.value();
      for (int i = offset; i < preAxisPtTrigger.nBins.value() + 1 - offset; i++)
        edgesPtTrigger.emplace_back(min + static_cast<double>(i) * delta);
    }
    // ===] vtx Z [===
    if (!preAxisVtxZ.nBins.has_value()) {
      // variable binning, use bins provided
      for (int i = offset; i < static_cast<int>(edgesVtxZOrig.size()) - offset; i++)
        edgesVtxZ.emplace_back(edgesVtxZOrig[i]);
    } else {
      // fixed binning, generate the bin edges on-the-spot
      double min = edgesVtxZOrig[0];
      double delta = (edgesVtxZOrig[1] - edgesVtxZOrig[0]) / preAxisVtxZ.nBins.value();
      for (int i = offset; i < preAxisVtxZ.nBins.value() + 1 - offset; i++)
        edgesVtxZ.emplace_back(min + static_cast<double>(i) * delta);
    }
    // ===] mult percentile [===
    if (!preAxisMult.nBins.has_value()) {
      // variable binning, use bins provided
      for (int i = offset; i < static_cast<int>(edgesMultOrig.size()) - offset; i++)
        edgesMult.emplace_back(edgesMultOrig[i]);
    } else {
      // fixed binning, generate the bin edges on-the-spot
      double min = edgesMultOrig[0];
      double delta = (edgesMultOrig[1] - edgesMultOrig[0]) / preAxisMult.nBins.value();
      for (int i = offset; i < preAxisMult.nBins.value() + 1 - offset; i++)
        edgesMult.emplace_back(min + static_cast<double>(i) * delta);
    }
    // ===] multiplicity count [===
    if (!preAxisMultiplicity.nBins.has_value()) {
      // variable binning, use bins provided
      for (int i = offset; i < static_cast<int>(edgesMultiplicityOrig.size()) - offset; i++)
        edgesMultiplicity.emplace_back(edgesMultiplicityOrig[i]);
    } else {
      // fixed binning, generate the bin edges on-the-spot
      double min = edgesMultiplicityOrig[0];
      double delta = (edgesMultiplicityOrig[1] - edgesMultiplicityOrig[0]) / preAxisMultiplicity.nBins.value();
      for (int i = offset; i < preAxisMultiplicity.nBins.value() + 1 - offset; i++)
        edgesMultiplicity.emplace_back(min + static_cast<double>(i) * delta);
    }

    LOGF(info, "Initialized THnF axis delta-phi with %i bins.", edgesDeltaPhi.size() - 1);
    LOGF(info, "Initialized THnF axis delta-eta with %i bins.", edgesDeltaEta.size() - 1);
    LOGF(info, "Initialized THnF axis pTassoc with %i bins.", edgesPtAssoc.size() - 1);
    LOGF(info, "Initialized THnF axis pTtrigger with %i bins.", edgesPtTrigger.size() - 1);
    LOGF(info, "Initialized THnF axis vertex-Z with %i bins.", edgesVtxZ.size() - 1);
    LOGF(info, "Initialized THnF axis mult cent with %i bins.", edgesMult.size() - 1);
    LOGF(info, "Initialized THnF axis multiplicity with %i bins.", edgesMultiplicity.size() - 1);

    const AxisSpec axisDeltaPhiNDim{edgesDeltaPhi, "#Delta#varphi"};
    const AxisSpec axisDeltaEtaNDim{edgesDeltaEta, "#Delta#eta"};
    const AxisSpec axisPtAssocNDim{edgesPtAssoc, "#it{p}_{T}^{assoc} (GeV/c)"};
    const AxisSpec axisPtTriggerNDim{edgesPtTrigger, "#it{p}_{T}^{trigger} (GeV/c)"};
    const AxisSpec axisVtxZNDim{edgesVtxZ, "vertex Z (cm)"};
    const AxisSpec axisMultNDim{edgesMult, "mult percentile"};
    const AxisSpec axisMultiplicityNDim{edgesMultiplicity, "Multiplicity"};

    if (doprocessMixedEventHPhisInBuffer || doprocessMixedEventHKstarsInBuffer) {
      validCollisions.resize(histos.get<TH1>(HIST("axes/hMultAxis"))->GetNbinsX() * histos.get<TH1>(HIST("axes/hVertexZAxis"))->GetNbinsX());
      for (size_t i = 0; i < validCollisions.size(); ++i) {
        validCollisions[i].reserve(masterConfigurations.mixingParameter);
      }
    }
    // Event-selection cut-flow, same cut set/order/labels as CollCutCounts in
    // hResonanceCorrelationFilter.cxx, filled by isSelectedEvents() -- see
    // eventQAOwnerIndex above for why only one process function fills it.
    if (eventQAOwnerIndex != -1) {
      histos.add("CollCutCounts", "No. of event after cuts", kTH1I, {{10, 0, 10}});
      histos.get<TH1>(HIST("CollCutCounts"))->GetXaxis()->SetBinLabel(1, "All Events");
      histos.get<TH1>(HIST("CollCutCounts"))->GetXaxis()->SetBinLabel(2, "|Vz| < cut");
      histos.get<TH1>(HIST("CollCutCounts"))->GetXaxis()->SetBinLabel(3, "kIsTriggerTVX");
      histos.get<TH1>(HIST("CollCutCounts"))->GetXaxis()->SetBinLabel(4, "kNoTimeFrameBorder");
      histos.get<TH1>(HIST("CollCutCounts"))->GetXaxis()->SetBinLabel(5, "kNoITSROFrameBorder");
      histos.get<TH1>(HIST("CollCutCounts"))->GetXaxis()->SetBinLabel(6, "sel8");
      histos.get<TH1>(HIST("CollCutCounts"))->GetXaxis()->SetBinLabel(7, "kNoSameBunchPileup");
      histos.get<TH1>(HIST("CollCutCounts"))->GetXaxis()->SetBinLabel(8, "kIsGoodZvtxFT0vsPV");
      histos.get<TH1>(HIST("CollCutCounts"))->GetXaxis()->SetBinLabel(9, "INEL>0");
      histos.get<TH1>(HIST("CollCutCounts"))->GetXaxis()->SetBinLabel(10, "All Passed Events");
    }

    // ========================================================================
    // SHARED QA HISTOGRAMS
    // ========================================================================
    bool anySameEvent = doprocessSameEventHPhis || doprocessSameEventHKstars || doprocessSameEventHPions || doprocessSameEventHKaons || doprocessSameEventHHadrons;
    bool anyMixedEvent = doprocessMixedEventHPhis || doprocessMixedEventHPhisInBuffer || doprocessMixedEventHKstars || doprocessMixedEventHKstarsInBuffer || doprocessMixedEventHPions || doprocessMixedEventHKaons || doprocessMixedEventHHadrons;

    if (qaSwitches.doMixingQAandEventQA && (anySameEvent || anyMixedEvent)) {
      if (anySameEvent)
        histos.add("MixingQA/hSECollisionBins", ";bin;Entries", kTH1F, {{140, -0.5, 139.5}});
      if (anyMixedEvent) {
        histos.add("MixingQA/hMECollisionBins", ";bin;Entries", kTH1F, {{140, -0.5, 139.5}});
        histos.add("MixingQA/hMEpvz1", ";pvz;Entries", kTH1F, {{30, -15, 15}});
        histos.add("MixingQA/hMEpvz2", ";pvz;Entries", kTH1F, {{30, -15, 15}});
        histos.add("MixingQA/hMixingQA", "mixing QA", kTH1F, {{2, -0.5, 1.5}});
      }
      histos.add("EventQA/hMult", "Multiplicity", kTH1F, {axesConfigurations.axisMult});
      histos.add("EventQA/hPvz", ";pvz;Entries", kTH1F, {{30, -15, 15}});
    }

    if (anySameEvent) {
      histos.add("hTriggerAllSelectedEtaVsPt", "hTriggerAllSelectedEtaVsPt", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMult});
      histos.add("hTriggerPtResolution", ";p_{T}^{reconstructed} (GeV/c); p_{T}^{generated} (GeV/c)", kTH2F, {axesConfigurations.axisPtQA, axesConfigurations.axisPtQA});
      histos.add("hTrackEtaVsPtVsPhi", "hTrackEtaVsPtVsPhi", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisPhi});
      if (!efficiencyFlags.applyEffAsFunctionOfMultAndPhi) {
        histos.add("hTriggerPrimaryEtaVsPt", "hTriggerPrimaryEtaVsPt", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMult});
      } else {
        histos.add("hTriggerPrimaryEtaVsPt", "hTriggerPrimaryEtaVsPt", kTHnF, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisPhi, axesConfigurations.axisMult});
      }
    }

    // ========================================================================
    // MAIN CORRELATION LOOP (SE & ME)
    // ========================================================================
    bool needsSignalBgCloneSE = false;
    bool needsSignalBgCloneME = false;
    for (int i = 0; i < AssocParticleTypes; i++) {
      if (TESTBIT(doCorrelation, i)) {

        bool doSE = false;
        bool doME = false;
        if (i == IndexPhi) { // Phi
          doSE = doprocessSameEventHPhis;
          doME = doprocessMixedEventHPhis || doprocessMixedEventHPhisInBuffer;
        } else if (i == IndexKstar) { // K*0
          doSE = doprocessSameEventHKstars;
          doME = doprocessMixedEventHKstars || doprocessMixedEventHKstarsInBuffer;
        } else if (i == IndexPion) { // Pion
          doSE = doprocessSameEventHPions;
          doME = doprocessMixedEventHPions;
        } else if (i == IndexKaon) { // Kaon
          doSE = doprocessSameEventHKaons;
          doME = doprocessMixedEventHKaons;
        } else { // Hadron
          doSE = doprocessSameEventHHadrons;
          doME = doprocessMixedEventHHadrons;
        }

        // Same-/mixed-event invariant-mass cross-check (Phi/K*0 only). Booked
        // independent of doFullCorrelationStudy/fillCorrelationHistWithMass
        // since these are standalone QA histograms, not part of the
        // Signal/LeftBg/RightBg THnF family -- just need doSE/doME (the
        // process switch(es) for this species) to actually get filled.
        if (i == IndexPhi && doSE) {
          histos.add("hPhiInvMass", "Phi candidate invariant mass, same event", kTH3F, {axesConfigurations.axisPhiMass, axesConfigurations.axisPtAssoc, axesConfigurations.axisMult});
        }
        if (i == IndexKstar && doSE && masterConfigurations.doMCassociation) {
          // K*0 efficiency numerator, same output as kstar0analysis (Result/MC/h3k892Recoinvmass):
          // truth-matched reconstructed K*0 / anti-K*0 (candidates of the filter's AssocKstars table with
          // mcTrueKstar), |y| < ySel, after the same event selection as the correlations. The mass axis
          // allows the efficiency to be taken in the signal window (+-maxPeakNSigma) or over the full range.
          histos.add("Result/MC/h3k892Recoinvmass", "Invariant mass of Reconstructed MC K(892)0", kTHnSparseF, {axesConfigurations.axisMultEfficiency, axesConfigurations.axisPtQA, axesConfigurations.axisKstarMass});
          histos.add("Result/MC/h3antik892Recoinvmass", "Invariant mass of Reconstructed MC Anti-K(892)0", kTHnSparseF, {axesConfigurations.axisMultEfficiency, axesConfigurations.axisPtQA, axesConfigurations.axisKstarMass});
        }
        if (i == IndexKstar && doSE) {
          histos.add("hKstarInvMass", "K*0 candidate invariant mass, same event", kTH3F, {axesConfigurations.axisKstarMass, axesConfigurations.axisPtAssoc, axesConfigurations.axisMult});
          if (doKstarSeparately) {
            histos.add("hKstarInvMassPart", "K*0 (K+pi-) candidate invariant mass, same event", kTH3F, {axesConfigurations.axisKstarMass, axesConfigurations.axisPtAssoc, axesConfigurations.axisMult});
            histos.add("hKstarInvMassAnti", "anti-K*0 (K-pi+) candidate invariant mass, same event", kTH3F, {axesConfigurations.axisKstarMass, axesConfigurations.axisPtAssoc, axesConfigurations.axisMult});
          }
          if (doKstarLikeSign) {
            histos.add("hKstarInvMassLSPos", "like-sign K+pi+ candidate invariant mass, same event", kTH3F, {axesConfigurations.axisKstarMass, axesConfigurations.axisPtAssoc, axesConfigurations.axisMult});
            histos.add("hKstarInvMassLSNeg", "like-sign K-pi- candidate invariant mass, same event", kTH3F, {axesConfigurations.axisKstarMass, axesConfigurations.axisPtAssoc, axesConfigurations.axisMult});
          }
        }
        if (i == IndexPhi && doME) {
          histos.add("hPhiMixedEventInvMass", "Phi candidate invariant mass, mixed event", kTH3F, {axesConfigurations.axisPhiMass, axesConfigurations.axisPtAssoc, axesConfigurations.axisMult});
        }
        if (i == IndexKstar && doME) {
          histos.add("hKstarMixedEventInvMass", "K*0 candidate invariant mass, mixed event", kTH3F, {axesConfigurations.axisKstarMass, axesConfigurations.axisPtAssoc, axesConfigurations.axisMult});
          if (doKstarSeparately) {
            histos.add("hKstarMixedEventInvMassPart", "K*0 (K+pi-) candidate invariant mass, mixed event", kTH3F, {axesConfigurations.axisKstarMass, axesConfigurations.axisPtAssoc, axesConfigurations.axisMult});
            histos.add("hKstarMixedEventInvMassAnti", "anti-K*0 (K-pi+) candidate invariant mass, mixed event", kTH3F, {axesConfigurations.axisKstarMass, axesConfigurations.axisPtAssoc, axesConfigurations.axisMult});
          }
          if (doKstarLikeSign) {
            histos.add("hKstarMixedEventInvMassLSPos", "like-sign K+pi+ candidate invariant mass, mixed event", kTH3F, {axesConfigurations.axisKstarMass, axesConfigurations.axisPtAssoc, axesConfigurations.axisMult});
            histos.add("hKstarMixedEventInvMassLSNeg", "like-sign K-pi- candidate invariant mass, mixed event", kTH3F, {axesConfigurations.axisKstarMass, axesConfigurations.axisPtAssoc, axesConfigurations.axisMult});
          }
        }

        // Kinematic QA (Only for Phi)
        if (i < IndexPion && (doSE || doME || doprocessPrediction || doprocessClosureTest)) {
          if (!efficiencyFlags.applyEffAsFunctionOfMultAndPhi) {
            histos.add(fmt::format("h{}EtaVsPtVsPhi", Particlenames[i]).c_str(), "", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisPhi});
            histos.add(fmt::format("h{}EtaVsPtVsPhiBg", Particlenames[i]).c_str(), "", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisPhi});
          } else {
            histos.add(fmt::format("h{}EtaVsPtVsPhiVsCent", Particlenames[i]).c_str(), "", kTHnF, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisPhi, axesConfigurations.axisMult});
            histos.add(fmt::format("h{}EtaVsPtVsPhiVsCentBg", Particlenames[i]).c_str(), "", kTHnF, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisPhi, axesConfigurations.axisMult});
          }
          histos.add(fmt::format("h3d{}Spectrum", Particlenames[i]).c_str(), fmt::format("h3d{}Spectrum", Particlenames[i]).c_str(), kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisMult, axesConfigurations.axisMassNSigma});
          histos.add(fmt::format("h3d{}SpectrumY", Particlenames[i]).c_str(), fmt::format("h3d{}SpectrumY", Particlenames[i]).c_str(), kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisMult, axesConfigurations.axisMassNSigma});

          // REMOVED (2026-09-24): hITSClusters{Phi,Kstar0}{Positive,Negative}Daughter{Toward,Transverse}.
          // These were registered but never filled anywhere in this file (confirmed by
          // exhaustive grep for any fill using these names). The V0/cascade analog in
          // hStrangeCorrelation.cxx fills the equivalent histograms with the DAUGHTER's
          // ITS cluster count vs the V0's DECAY RADIUS (assoc.v0radius()), split into
          // "Toward"/"Transverse" via a delta-phi cut using checks.towardDeltaEtaRange /
          // checks.transwerseDeltaEtaRangeMin/Max -- but neither of those two things has
          // an equivalent here: Phi/K*0 candidates are reconstructed at the primary
          // vertex from track pairs, not displaced V0 decays, so there is no "decay
          // radius" analog on AssocPhis/AssocKstars, and the towardDeltaEtaRange /
          // transwerseDeltaEtaRangeMin/Max configurables that drive the region split
          // don't exist in this task's `checks` struct at all (only doOnTheFlyFlattening
          // does). Implementing this would mean inventing both a physical observable for
          // the third axis and the region-cut configurables, so it's removed rather than
          // guessed. If you want it back, tell me what the third axis should represent
          // for a non-displaced daughter pair (e.g. a DCA quantity, or drop to a TH2),
          // and I'll add the config fields and fill it properly.
        }

        // Core Correlation THnFs
        if (masterConfigurations.doFullCorrelationStudy) {
          if (doSE) {
            if (masterConfigurations.fillCorrelationHistWithMass && (i == IndexPhi || i == IndexKstar)) {
              // Mass is ADDED as its own axis here, not swapped in for
              // Delta-eta: the mixed-event acceptance correction needs
              // Delta-eta (pair acceptance isn't flat in it), so it has to
              // stay present even when mass is also kept for post-processing
              // signal/sideband extraction. 7 axes total; see
              // fillCorrelationsPhi/fillCorrelationsKstar's binFillThnMass
              // for the matching fill order.
              histos.add(fmt::format("sameEvent/Signal/{}", Particlenames[i]).c_str(), "", kTHnF, {axisDeltaPhiNDim, axisDeltaEtaNDim, (i == IndexPhi ? axesConfigurations.axisPhiMass : axesConfigurations.axisKstarMass), axisPtAssocNDim, axisPtTriggerNDim, axisVtxZNDim, axisMultNDim});
            } else {
              histos.add(fmt::format("sameEvent/Signal/{}", Particlenames[i]).c_str(), "", kTHnF, {axisDeltaPhiNDim, axisDeltaEtaNDim, axisPtAssocNDim, axisPtTriggerNDim, axisVtxZNDim, axisMultNDim});
            }
            if (qaSwitches.doDeltaPhiStarCheck)
              histos.add(fmt::format("sameEvent/Signal/{}DeltaPhiStar", Particlenames[i]).c_str(), "", kTH3F, {{100, -0.3, 0.3}, {50, -0.05, 0.05}, {2, -1, 1}});
            if ((i == IndexPhi || i == IndexKstar) && !masterConfigurations.fillCorrelationHistWithMass) {
              needsSignalBgCloneSE = true;
            }
          }

          if (doME) {
            if (masterConfigurations.fillCorrelationHistWithMass && (i == IndexPhi || i == IndexKstar)) {
              // Same 7-axis layout as the sameEvent/Signal booking above --
              // must match, since CorrelationBuilder-style same/mixed
              // acceptance correction requires identical axis definitions on
              // both sides.
              histos.add(fmt::format("mixedEvent/Signal/{}", Particlenames[i]).c_str(), "", kTHnF, {axisDeltaPhiNDim, axisDeltaEtaNDim, (i == IndexPhi ? axesConfigurations.axisPhiMass : axesConfigurations.axisKstarMass), axisPtAssocNDim, axisPtTriggerNDim, axisVtxZNDim, axisMultNDim});
            } else {
              histos.add(fmt::format("mixedEvent/Signal/{}", Particlenames[i]).c_str(), "", kTHnF, {axisDeltaPhiNDim, axisDeltaEtaNDim, axisPtAssocNDim, axisPtTriggerNDim, axisVtxZNDim, axisMultNDim});
            }
            if (qaSwitches.doDeltaPhiStarCheck)
              histos.add(fmt::format("mixedEvent/Signal/{}DeltaPhiStar", Particlenames[i]).c_str(), "", kTH3F, {{100, -0.3, 0.3}, {50, -0.05, 0.05}, {2, -1, 1}});
            if ((i == IndexPhi || i == IndexKstar) && !masterConfigurations.fillCorrelationHistWithMass) {
              needsSignalBgCloneME = true;
            }
          }
        }
      }
    }
    // Clone Signal/ into LeftBg/ and RightBg/ once, after all species for this
    // loop have booked their Signal/ histograms (Phi and/or K*0 use sideband
    // subtraction; avoids cloning the same prefix twice, which the histogram
    // registry does not allow).
    if (needsSignalBgCloneSE) {
      histos.addClone("sameEvent/Signal/", "sameEvent/LeftBg/");
      histos.addClone("sameEvent/Signal/", "sameEvent/RightBg/");
    }
    if (needsSignalBgCloneME) {
      histos.addClone("mixedEvent/Signal/", "mixedEvent/LeftBg/");
      histos.addClone("mixedEvent/Signal/", "mixedEvent/RightBg/");
    }

    // ------------------------------------------------------------------------
    // K*0 candidate-type THnFs (doKstarSeparately / doKstarLikeSign). Booked AFTER the
    // Signal -> LeftBg/RightBg clone above on purpose: addClone() copies every
    // histogram under the prefix, which would also give the like-sign THnFs a
    // LeftBg/RightBg they do not need. Same axes/ordering as the combined
    // Kstar0 THnFs so the same post-processing and the same-/mixed-event
    // acceptance correction apply unchanged.
    //   K*0 / anti-K*0 : Signal, LeftBg, RightBg (mass mode: Signal only, full mass axis)
    //   like-sign      : Signal only (signal-mass window; mass mode: full mass axis)
    // ------------------------------------------------------------------------
    if (TESTBIT(doCorrelation, IndexKstar) && masterConfigurations.doFullCorrelationStudy &&
        (doKstarSeparately || doKstarLikeSign)) {
      if (doprocessMixedEventHKstarsInBuffer) {
        LOGF(warning, "doKstarSeparately/doKstarLikeSign: the per-type K*0 THnFs are not filled by processMixedEventHKstarsInBuffer (their mixed-event versions stay empty); use processMixedEventHKstars.");
      }
      const bool kstarMassMode = masterConfigurations.fillCorrelationHistWithMass;
      auto bookKstarTypeFamily = [&](std::string const& mode, std::string const& name, bool withSidebands) {
        if (kstarMassMode) {
          histos.add(fmt::format("{}/Signal/{}", mode, name).c_str(), "", kTHnF, {axisDeltaPhiNDim, axisDeltaEtaNDim, axesConfigurations.axisKstarMass, axisPtAssocNDim, axisPtTriggerNDim, axisVtxZNDim, axisMultNDim});
        } else {
          histos.add(fmt::format("{}/Signal/{}", mode, name).c_str(), "", kTHnF, {axisDeltaPhiNDim, axisDeltaEtaNDim, axisPtAssocNDim, axisPtTriggerNDim, axisVtxZNDim, axisMultNDim});
          if (withSidebands) {
            histos.add(fmt::format("{}/LeftBg/{}", mode, name).c_str(), "", kTHnF, {axisDeltaPhiNDim, axisDeltaEtaNDim, axisPtAssocNDim, axisPtTriggerNDim, axisVtxZNDim, axisMultNDim});
            histos.add(fmt::format("{}/RightBg/{}", mode, name).c_str(), "", kTHnF, {axisDeltaPhiNDim, axisDeltaEtaNDim, axisPtAssocNDim, axisPtTriggerNDim, axisVtxZNDim, axisMultNDim});
          }
        }
      };
      auto bookKstarTypeMode = [&](std::string const& mode) {
        if (doKstarSeparately) {
          bookKstarTypeFamily(mode, "Kstar0Part", true);
          bookKstarTypeFamily(mode, "Kstar0Anti", true);
        }
        if (doKstarLikeSign) {
          bookKstarTypeFamily(mode, "Kstar0LSPos", false);
          bookKstarTypeFamily(mode, "Kstar0LSNeg", false);
        }
      };
      if (doprocessSameEventHKstars) {
        bookKstarTypeMode("sameEvent");
      }
      if (doprocessMixedEventHKstars) {
        bookKstarTypeMode("mixedEvent");
      }
    }

    // ========================================================================
    // TRIGGER AND ASSOC SPECIFIC QA
    // ========================================================================
    if (TESTBIT(doCorrelation, IndexPhi) && doprocessSameEventHPhis && masterConfigurations.doFullCorrelationStudy) {
      histos.add("sameEvent/TriggerParticlesPhi", "TriggersPhi", kTH2F, {axesConfigurations.axisPtQA, axesConfigurations.axisMult});
      histos.add("hNumberOfRejectedPairsPhi", "hNumberOfRejectedPairsPhi", kTH1F, {{1, 0, 1}});
    }

    if (TESTBIT(doCorrelation, IndexKstar) && doprocessSameEventHKstars && masterConfigurations.doFullCorrelationStudy) {
      histos.add("sameEvent/TriggerParticlesKstar0", "TriggersKstar0", kTH2F, {axesConfigurations.axisPtQA, axesConfigurations.axisMult});
      histos.add("hNumberOfRejectedPairsKstar0", "hNumberOfRejectedPairsKstar0", kTH1F, {{1, 0, 1}});
    }

    if (TESTBIT(doCorrelation, IndexPion) && doprocessSameEventHPions) {
      if (masterConfigurations.doFullCorrelationStudy) {
        histos.add("sameEvent/TriggerParticlesPion", "TriggersPion", kTH2F, {axesConfigurations.axisPtQA, axesConfigurations.axisMult});
      }
      histos.add("hNumberOfRejectedPairsPion", "hNumberOfRejectedPairsPion", kTH1F, {{1, 0, 1}});
      histos.add("hPionEtaVsPtAllSelected", "", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMult});
      histos.add("hPionEtaVsPt", "", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMult});
      histos.add("hPositivePionEtaVsPt", "", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMult});
      histos.add("hNegativePionEtaVsPt", "", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMult});
    }

    if (TESTBIT(doCorrelation, IndexKaon) && doprocessSameEventHKaons) {
      if (masterConfigurations.doFullCorrelationStudy) {
        histos.add("sameEvent/TriggerParticlesKaon", "TriggersKaon", kTH2F, {axesConfigurations.axisPtQA, axesConfigurations.axisMult});
      }
      histos.add("hNumberOfRejectedPairsKaon", "hNumberOfRejectedPairsKaon", kTH1F, {{1, 0, 1}});
      histos.add("hKaonEtaVsPtAllSelected", "", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMult});
      histos.add("hKaonEtaVsPt", "", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMult});
      histos.add("hPositiveKaonEtaVsPt", "", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMult});
      histos.add("hNegativeKaonEtaVsPt", "", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMult});
    }

    if (TESTBIT(doCorrelation, IndexHadron) && doprocessSameEventHHadrons) {
      if (masterConfigurations.doFullCorrelationStudy) {
        histos.add("sameEvent/TriggerParticlesHadron", "TriggersHadron", kTH2F, {axesConfigurations.axisPtQA, axesConfigurations.axisMult});
      }
      histos.add("hNumberOfRejectedPairsHadron", "hNumberOfRejectedPairsHadron", kTH1F, {{1, 0, 1}});
      histos.add("hDCAzTriggerHadron", "hDCAzTriggerHadron", kTH2F, {{200, -0.5, 0.5}, axesConfigurations.axisPtQA});
      histos.add("hDCAxyTriggerHadron", "hDCAxyTriggerHadron", kTH2F, {{200, -0.5, 0.5}, axesConfigurations.axisPtQA});
      histos.add("hDCAzAssociatedHadron", "hDCAzAssociatedHadron", kTH2F, {{200, -0.5, 0.5}, axesConfigurations.axisPtQA});
      histos.add("hDCAxyAssociatedHadron", "hDCAxyAssociatedHadron", kTH2F, {{200, -0.5, 0.5}, axesConfigurations.axisPtQA});
      histos.add("hAsssocTrackEtaVsPtVsPhi", "", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisPhi});
      histos.add("hAssocPrimaryEtaVsPt", "", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMult});
      histos.add("hAssocHadronsAllSelectedEtaVsPt", "", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMult});
      histos.add("hAssocPtResolution", ";p_{T}^{reconstructed} (GeV/c); p_{T}^{generated} (GeV/c)", kTH2F, {axesConfigurations.axisPtQA, axesConfigurations.axisPtQA});
    }

    LOGF(info, "Init THnFs done");

    // ========================================================================
    // MC GENERATED, CLOSURE TEST, AND PREDICTION
    // ========================================================================
    if (doprocessMCGenerated) {
      histos.add("hGeneratedQAPtTrigger", "hGeneratedQAPtTrigger", kTH2F, {axesConfigurations.axisPtQA, {5, -0.5f, 4.5f}});
      histos.add("hGeneratedQAPtAssociatedPhi", "hGeneratedQAPtAssociatedPhi", kTH2F, {axesConfigurations.axisPtQA, {5, -0.5f, 4.5f}});
      histos.add("hClosureTestEventCounter", "hClosureTestEventCounter", kTH1F, {{10, 0, 10}});

      if (!efficiencyFlags.applyEffAsFunctionOfMultAndPhi) {
        histos.add("Generated/hTrigger", "", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMult});
      } else {
        histos.add("Generated/hTrigger", "", kTHnF, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisPhi, axesConfigurations.axisMult});
      }
      histos.add("Generated/hPositiveTrigger", "", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMult});
      histos.add("Generated/hNegativeTrigger", "", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMult});

      for (int i = 0; i < AssocParticleTypes; i++) {
        if (TESTBIT(doCorrelation, i)) { // Fixed missing check here
          if (!efficiencyFlags.applyEffAsFunctionOfMultAndPhi) {
            histos.add(fmt::format("Generated/h{}", Particlenames[i]).c_str(), "", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMult});
          } else {
            histos.add(fmt::format("Generated/h{}", Particlenames[i]).c_str(), "", kTHnF, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisPhi, axesConfigurations.axisMult});
          }
          if (i == IndexPion) {
            histos.add(fmt::format("Generated/hPositive{}", Particlenames[i]).c_str(), "", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMult});
            histos.add(fmt::format("Generated/hNegative{}", Particlenames[i]).c_str(), "", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMult});
          }
        }
      }
      histos.addClone("Generated/", "GeneratedWithPV/");

      // K*0 efficiency denominator, same output as kstar0analysis (Result/MC/Genk892pt): generated
      // K*0 / anti-K*0 -> K pi, |y| < ySel, after event selection && INEL>0, vs (pT, mult)
      if (TESTBIT(doCorrelation, IndexKstar)) {
        histos.add("Result/MC/Genk892pt", "pT distribution of True MC K(892)0", kTH2F, {axesConfigurations.axisPtQA, axesConfigurations.axisMultEfficiency});
        histos.add("Result/MC/Genantik892pt", "pT distribution of True MC Anti-K(892)0", kTH2F, {axesConfigurations.axisPtQA, axesConfigurations.axisMultEfficiency});
      }

      for (int i = 0; i < AssocParticleTypesNoHadron; i++) {
        if (TESTBIT(doCorrelation, i)) {
          histos.add(fmt::format("GeneratedWithPV/h{}_MidYVsMult", Particlenames[i]).c_str(), "", kTH2F, {axesConfigurations.axisPtQA, axesConfigurations.axisMult});
          histos.add(fmt::format("GeneratedWithPV/h{}_MidYVsMult_TwoPVsOrMore", Particlenames[i]).c_str(), "", kTH2F, {axesConfigurations.axisPtQA, axesConfigurations.axisMult});
        }
      }
    }

    if (doprocessClosureTest) {
      if (!doprocessMCGenerated)
        histos.add("hClosureTestEventCounter", "hClosureTestEventCounter", kTH1F, {{10, 0, 10}});
      histos.add("hClosureQAPtTrigger", "hClosureQAPtTrigger", kTH2F, {axesConfigurations.axisPtQA, {5, -0.5f, 4.5f}});
      histos.add("hClosureQAPtAssociatedPhi", "hClosureQAPtAssociatedPhi", kTH2F, {axesConfigurations.axisPtQA, {5, -0.5f, 4.5f}});

      for (int i = 0; i < AssocParticleTypes; i++) {
        if (TESTBIT(doCorrelation, i)) {
          histos.add(fmt::format("ClosureTest/sameEvent/{}", Particlenames[i]).c_str(), "", kTHnF, {axisDeltaPhiNDim, axisDeltaEtaNDim, axisPtAssocNDim, axisPtTriggerNDim, axisVtxZNDim, axisMultNDim});
          histos.add(fmt::format("ClosureTest/h{}", Particlenames[i]).c_str(), "", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisPhi});
        }
      }
      histos.add("ClosureTest/hTrigger", "Trigger Tracks", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMult});
    }

    if (doprocessPrediction) {
      mCounter.mPdgDatabase = pdgDB.service;
      mCounter.mSelectPrimaries = mcSelections.doAssocPhysicalPrimary.value;
      histos.add("Prediction/hEventSelection", "hEventSelection", kTH1F, {{3, 0, 3}});
      TString eventSelLabel[] = {"Read", "INELgt0", "|Z|<10"};
      for (int i = 1; i <= histos.get<TH1>(HIST("Prediction/hEventSelection"))->GetNbinsX(); i++) {
        histos.get<TH1>(HIST("Prediction/hEventSelection"))->GetXaxis()->SetBinLabel(i, eventSelLabel[i - 1]);
      }
      if (masterConfigurations.useCentralityinPrediction) {
        if (masterConfigurations.doSeparateFT0Prediction) {
          histos.add("Prediction/hTriggerFT0A", "Trigger Tracks FT0A", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMult});
          histos.add("Prediction/hTriggerFT0C", "Trigger Tracks FT0C", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMult});
        }
        histos.add("Prediction/hTrigger", "Trigger Tracks", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMult});
      } else {
        if (masterConfigurations.doSeparateFT0Prediction) {
          histos.add("Prediction/hTriggerFT0A", "Trigger Tracks FT0A", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMultiplicity});
          histos.add("Prediction/hFT0AvsNchEta08", "Nch in 0.8 vs FT0A multiplicity", kTH2F, {axesConfigurations.axisMultiplicity, axesConfigurations.axisMidrapidityMultiplicity});
          histos.add("Prediction/hFT0AvsNchEta05", "Nch in 0.5 vs FT0A multiplicity", kTH2F, {axesConfigurations.axisMultiplicity, axesConfigurations.axisMidrapidityMultiplicity});
          histos.add("Prediction/hTriggerFT0C", "Trigger Tracks FT0C", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMultiplicity});
          histos.add("Prediction/hFT0CvsNchEta08", "Nch in 0.8 vs FT0C multiplicity", kTH2F, {axesConfigurations.axisMultiplicity, axesConfigurations.axisMidrapidityMultiplicity});
          histos.add("Prediction/hFT0CvsNchEta05", "Nch in 0.5 vs FT0C multiplicity", kTH2F, {axesConfigurations.axisMultiplicity, axesConfigurations.axisMidrapidityMultiplicity});
        }
        histos.add("Prediction/hTrigger", "Trigger Tracks", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisMultiplicity});
        histos.add("Prediction/hFT0MvsNchEta08", "Nch in 0.8 vs FT0M multiplicity", kTH2F, {axesConfigurations.axisMultiplicity, axesConfigurations.axisMidrapidityMultiplicity});
        histos.add("Prediction/hFT0MvsNchEta05", "Nch in 0.5 vs FT0M multiplicity", kTH2F, {axesConfigurations.axisMultiplicity, axesConfigurations.axisMidrapidityMultiplicity});
      }
      for (int i = 0; i < AssocParticleTypes; i++) {
        if (TESTBIT(doCorrelation, i)) {
          histos.add(fmt::format("Prediction/h{}", Particlenames[i]).c_str(), "", kTH3F, {axesConfigurations.axisPtQA, axesConfigurations.axisEta, axesConfigurations.axisPhi});
          if (masterConfigurations.useCentralityinPrediction) {
            histos.add(fmt::format("Prediction/sameEvent/{}", Particlenames[i]).c_str(), "", kTHnF, {axisDeltaPhiNDim, axisDeltaEtaNDim, axisPtAssocNDim, axisPtTriggerNDim, axisVtxZNDim, axisMultNDim});
          } else {
            histos.add(fmt::format("Prediction/sameEvent/{}", Particlenames[i]).c_str(), "", kTHnF, {axisDeltaPhiNDim, axisDeltaEtaNDim, axisPtAssocNDim, axisPtTriggerNDim, axisVtxZNDim, axisMultiplicityNDim});
          }
        }
      }
      if (masterConfigurations.doSeparateFT0Prediction) {
        histos.addClone("Prediction/sameEvent/", "Prediction/sameEventFT0A/");
        histos.addClone("Prediction/sameEvent/", "Prediction/sameEventFT0C/");
      }
    }

    // visual inspection of sizes
    histos.print();

    // initialize CCDB *only* if efficiency correction requested
    // skip if not requested, saves a bit of time
    if (efficiencyFlags.applyEfficiencyCorrection) {
      ccdb->setURL(ccdbConfigurations.ccdburl);
      ccdb->setCaching(true);
      ccdb->setLocalObjectValidityChecking();
      ccdb->setFatalWhenNull(false);
    }
  }

  // Single event-selection predicate, cut-for-cut and bin-for-bin the same as
  // isSelectedEvents() in hResonanceCorrelationFilter.cxx, so a collision is
  // selected identically whether the filter task is producing its tables or
  // this task is correlating them. Replaces the former isisCollisionSelect()
  // (pp) / isisCollisionSelectPbPb() (Pb-Pb) pair, which carried their own,
  // different cut lists (centrality-range, INEL>0, ITS-good-layers, TPC
  // occupancy) that could disagree with the filter task's selection.
  //
  // fillHist controls the CollCutCounts cut-flow and EventQA/hMult+hPvz
  // fills: pass true only from the one process function that "owns" this
  // collision for QA purposes (see eventQAOwnerIndex in init()) so a
  // collision examined by several enabled same-event process functions is
  // still only counted once. Mixed-event callers always pass false, since ME
  // revisits the same collisions many times per mixing pool and has its own
  // separate MixingQA histograms.
  template <typename TCollision>
  bool isSelectedEvents(TCollision const& collision, bool fillHist = true)
  {
    auto applyCut = [&](bool enabled, bool condition, int bin) {
      if (!enabled) {
        return true;
      }
      if (!condition) {
        return false;
      }
      if (fillHist) {
        histos.fill(HIST("CollCutCounts"), bin);
      }
      return true;
    };

    if (fillHist) {
      histos.fill(HIST("CollCutCounts"), 0);
    }

    if (!applyCut(true, std::abs(collision.posZ()) <= configEvents.cfgEvtZvtx, 1)) {
      return false;
    }

    if (!applyCut(configEvents.cfgEvtTriggerTVXSel,
                  collision.selection_bit(aod::evsel::kIsTriggerTVX), 2)) {
      return false;
    }

    if (!applyCut(configEvents.cfgEvtNoTFBorderCut,
                  collision.selection_bit(aod::evsel::kNoTimeFrameBorder), 3)) {
      return false;
    }

    if (!applyCut(configEvents.cfgEvtNoITSROFrameBorderCut,
                  collision.selection_bit(aod::evsel::kNoITSROFrameBorder), 4)) {
      return false;
    }

    if (!applyCut(configEvents.cfgEvtSel8, collision.sel8(), 5)) {
      return false;
    }

    if (!applyCut(configEvents.cfgEvtNoSameBunchPileupCut,
                  collision.selection_bit(aod::evsel::kNoSameBunchPileup), 6)) {
      return false;
    }

    if (!applyCut(configEvents.cfgEvtGoodZvtxFT0vsPVCut,
                  collision.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV), 7)) {
      return false;
    }

    if constexpr (requires { collision.isInelGt0(); }) {
      if (!applyCut(configEvents.cfgEvtIsINELgt0, collision.isInelGt0(), 8)) {
        return false;
      }
    }

    if (fillHist) {
      histos.fill(HIST("CollCutCounts"), 9);
      histos.fill(HIST("EventQA/hMult"), collision.centFT0M());
      histos.fill(HIST("EventQA/hPvz"), collision.posZ());
    }

    return true;
  }

  template <class TTrack>
  bool isValidTrigger(TTrack const& track, bool isLeading)
  {
    if (track.tpcNClsCrossedRows() < configTriggerTracks.minTPCNCrossedRowsTrigger) {
      return false; // crossed rows
    }
    if (!track.hasITS() && configTriggerTracks.triggerRequireITS) {
      return false; // skip, doesn't have ITS signal (skips lots of TPC-only!)
    }
    if (track.tpcNClsShared() > configTriggerTracks.triggerMaxTPCSharedClusters) {
      return false; // skip, has shared clusters
    }
    if (!(TESTBIT(track.itsClusterMap(), 0)) && configTriggerTracks.triggerRequireL0) {
      return false; // skip, doesn't have cluster in ITS L0
    }
    // systematic variations: trigger DCAxy
    if (std::abs(track.dcaXY()) > configTriggerTracks.dcaXYconstant + configTriggerTracks.dcaXYpTdep * std::abs(track.signed1Pt())) {
      return false;
    }
    // systematic variations: trigger DCAz
    if (checks.requireDCAzCut && std::abs(track.dcaZ()) > configTriggerTracks.dcaZconstant + configTriggerTracks.dcaZpTdep * std::abs(track.signed1Pt())) {
      return false;
    }
    if (track.pt() > axisRanges[3][1] || track.pt() < axisRanges[3][0]) {
      return false;
    }
    if (triggerSelection.triggerParticleCharge > 0 && track.sign() < 0) {
      return false;
    }
    if (triggerSelection.triggerParticleCharge < 0 && track.sign() > 0) {
      return false;
    }
    if (triggerSelection.useTheLeadingParticleAsTrigger && !isLeading) {
      return false;
    }
    return true;
  }
  template <class TTrack>
  bool isValidAssocHadron(TTrack const& track)
  {
    if (track.tpcNClsCrossedRows() < configAssocTracks.minTPCNCrossedRowsAssociated) {
      return false; // crossed rows
    }
    if (!track.hasITS() && configAssocTracks.assocRequireITS) {
      return false; // skip, doesn't have ITS signal (skips lots of TPC-only!)
    }
    if (track.tpcNClsShared() > configAssocTracks.assocMaxTPCSharedClusters) {
      return false; // skip, has shared clusters
    }
    if (!(TESTBIT(track.itsClusterMap(), 0)) && configAssocTracks.assocRequireL0) {
      return false; // skip, doesn't have cluster in ITS L0
    }
    // systematic variations: trigger DCAxy
    if (std::abs(track.dcaXY()) > configAssocTracks.dcaXYconstantAssoc + configAssocTracks.dcaXYpTdepAssoc * std::abs(track.signed1Pt())) {
      return false;
    }
    // systematic variations: trigger DCAz
    if (checks.requireDCAzCut && std::abs(track.dcaZ()) > configAssocTracks.dcaZconstantAssoc + configAssocTracks.dcaZpTdepAssoc * std::abs(track.signed1Pt())) {
      return false;
    }
    if (track.pt() > axisRanges[2][1] || track.pt() < axisRanges[2][0]) {
      return false;
    }
    return true;
  }

  double calculateAverageDeltaPhiStar(const double* trigg, const double* assoc, double B)
  {
    double dPhiStar = 0;
    double dPhiStarMean = 0;

    double dPhi = assoc[0] - trigg[0];
    double phaseProton = (-0.3 * B * assoc[2]) / (2 * assoc[1]);
    double phaseTrack = (-0.3 * B * trigg[2]) / (2 * trigg[1]);

    constexpr double kRadiusStep = 0.05;
    int nSteps = static_cast<int>((MaxRadiusTPC - MinRadiusTPC) / kRadiusStep);
    for (int iR = 0; iR <= nSteps; ++iR) {
      double r = MinRadiusTPC + iR * kRadiusStep;
      dPhiStar = dPhi + std::asin(phaseProton * r) - std::asin(phaseTrack * r);
      dPhiStarMean += (dPhiStar / 34);
    }

    return dPhiStarMean;
  }
  void fillTriggerHistogram(std::shared_ptr<TH2> const& hist, double pt, double mult, float eff, float effUncert, float purity, float purityErr)
  {
    int binx = hist->GetXaxis()->FindBin(pt);
    int biny = hist->GetYaxis()->FindBin(mult);
    float previousContent = hist->GetBinContent(binx, biny);
    float previousUncert = hist->GetBinError(binx, biny);
    float newContent = previousContent + purity / eff;
    float newUncert = std::sqrt(previousUncert * previousUncert + std::pow(purity / eff, 2) + std::pow(purityErr / eff, 2) + std::pow(effUncert, 2) / std::pow(eff, 4));
    hist->SetBinContent(binx, biny, newContent);
    hist->SetBinError(binx, biny, newUncert);
  }
  void fillCorrelationHistogram(std::shared_ptr<THn> const& hist, double binFillThn[], float etaWeight, float efficiency, float totalEffUncert, float purity, float totalPurityUncert)
  {
    const int bin = hist->GetBin(binFillThn);
    const float previousContent = hist->GetBinContent(bin);
    const float previousError2 = hist->GetBinError2(bin);
    const float currentContent = previousContent + etaWeight * purity / (efficiency);
    const float currentError2 = previousError2 + std::pow(etaWeight * purity / (efficiency), 2) + std::pow(etaWeight * totalPurityUncert / (efficiency), 2) + std::pow(totalEffUncert * purity * etaWeight, 2) / std::pow(efficiency, 4);
    hist->SetBinContent(bin, currentContent);
    hist->SetBinError2(bin, currentError2);
  }

  // Species is an explicit compile-time tag (IndexPion, IndexKaon or
  // IndexHadron) rather than inferred from column presence on THadrons:
  // Pion's and Kaon's assoc tables are both Join<AssocHadrons, AssocPID>
  // (AssocPID carries all four species' nSigmas generically), so a
  // `requires { assocTrack.nSigmaTPCPi(); }` check can no longer tell them
  // apart the way it could tell Pion apart from the plain (no-PID) Hadron
  // table. Only Hadron's THadrons type lacks PID columns at all.
  template <int Species, typename TTriggers, typename THadrons>
  void fillCorrelationsHadron(TTriggers const& triggers, THadrons const& assocs, bool mixing, float pvz, float mult, double bField)
  {
    static_assert(Species == IndexPion || Species == IndexKaon || Species == IndexHadron,
                  "fillCorrelationsHadron: Species must be IndexPion, IndexKaon or IndexHadron");

    for (auto const& triggerTrack : triggers) {
      if (masterConfigurations.doTriggPhysicalPrimary && !triggerTrack.mcPhysicalPrimary())
        continue;
      auto trigg = triggerTrack.template track_as<TracksComplete>();
      if (!isValidTrigger(trigg, triggerTrack.isLeading()))
        continue;

      float efficiencyTrigger = 1.0f;
      float efficiencyTriggerError = 0.0f;
      float purityTrigger = 1.0f;
      float purityTriggerError = 0.0f;
      if (efficiencyFlags.applyEfficiencyForTrigger) {
        if (efficiencyFlags.applyEffAsFunctionOfMult)
          efficiencyTrigger = hEfficiencyTriggerMult->Interpolate(trigg.pt(), trigg.eta(), mult);
        else
          efficiencyTrigger = hEfficiencyTrigger->Interpolate(trigg.pt(), trigg.eta());
        if (efficiencyFlags.applyPurityTrigger) {
          if (efficiencyFlags.applyEffAsFunctionOfMult)
            purityTrigger = hPurityHadronMult->Interpolate(trigg.pt(), mult);
          else
            purityTrigger = hPurityHadron->Interpolate(trigg.pt());
        }
        if (efficiencyFlags.applyEfficiencyPropagation) {
          if (efficiencyFlags.applyEffAsFunctionOfMult)
            efficiencyTriggerError = hEfficiencyUncertaintyTriggerMult->Interpolate(trigg.pt(), trigg.eta(), mult);
          else
            efficiencyTriggerError = hEfficiencyUncertaintyTrigger->Interpolate(trigg.pt(), trigg.eta());
          if (efficiencyFlags.applyPurityTrigger) {
            if (efficiencyFlags.applyEffAsFunctionOfMult)
              purityTriggerError = hPurityUncertaintyHadronMult->Interpolate(trigg.pt(), mult);
            else
              purityTriggerError = hPurityUncertaintyHadron->Interpolate(trigg.pt());
          }
        }
        if (efficiencyTrigger == 0) { // check for zero efficiency, do not apply if the case
          efficiencyTrigger = 1;
          efficiencyTriggerError = 0;
        }
      }
      if (!mixing) {
        if constexpr (Species == IndexPion)
          fillTriggerHistogram(histos.get<TH2>(HIST("sameEvent/TriggerParticlesPion")), trigg.pt(), mult, efficiencyTrigger, efficiencyTriggerError, purityTrigger, purityTriggerError);
        else if constexpr (Species == IndexKaon)
          fillTriggerHistogram(histos.get<TH2>(HIST("sameEvent/TriggerParticlesKaon")), trigg.pt(), mult, efficiencyTrigger, efficiencyTriggerError, purityTrigger, purityTriggerError);
        else
          fillTriggerHistogram(histos.get<TH2>(HIST("sameEvent/TriggerParticlesHadron")), trigg.pt(), mult, efficiencyTrigger, efficiencyTriggerError, purityTrigger, purityTriggerError);
      }
      double triggSign = trigg.sign();
      const double triggForDeltaPhiStar[] = {trigg.phi(), trigg.pt(), triggSign};
      for (auto const& assocTrack : assocs) {
        auto assoc = assocTrack.template track_as<TracksComplete>();

        //---] removing autocorrelations [---
        if (checks.doAutocorrelationRejection) {
          if (trigg.globalIndex() == assoc.globalIndex()) {
            if constexpr (Species == IndexPion)
              histos.fill(HIST("hNumberOfRejectedPairsPion"), 0.5);
            else if constexpr (Species == IndexKaon)
              histos.fill(HIST("hNumberOfRejectedPairsKaon"), 0.5);
            else
              histos.fill(HIST("hNumberOfRejectedPairsHadron"), 0.5);
            continue;
          }
        }
        //---] track quality check [---
        if (!isValidAssocHadron(assoc))
          continue;
        if (mcSelections.doAssocPhysicalPrimary && !assocTrack.mcPhysicalPrimary()) {
          continue;
        }
        float deltaphi = computeDeltaPhi(trigg.phi(), assoc.phi());
        float deltaeta = trigg.eta() - assoc.eta();
        if (masterConfigurations.doMirroringInDelataEta) {
          deltaeta = std::abs(deltaeta);
        }
        float ptassoc = assoc.pt();
        float pttrigger = trigg.pt();

        double assocSign = assoc.sign();
        const double assocForDeltaPhiStar[] = {assoc.phi(), assoc.pt(), assocSign};

        float etaWeight = 1.;
        if (checks.doOnTheFlyFlattening) {
          float preWeight = 1 - std::abs(deltaeta) / 1.6;
          etaWeight = preWeight != 0 ? 1.0f / preWeight : 1.0f;
        }

        // skip if basic ranges not met
        if (deltaphi < axisRanges[0][0] || deltaphi > axisRanges[0][1])
          continue;
        if (deltaeta < axisRanges[1][0] || deltaeta > axisRanges[1][1])
          continue;
        if (ptassoc < axisRanges[2][0] || ptassoc > axisRanges[2][1])
          continue;

        float efficiency = 1;
        float purity = 1.0f;
        float purityUncertainty = 0.0f;
        float totalEffUncert = 0.0;
        float efficiencyUncertainty = 0.0f;
        float totalPurityUncert = 0.0;
        if (efficiencyFlags.applyEfficiencyCorrection) {
          if constexpr (Species == IndexPion) {
            efficiency = hEfficiencyPion->Interpolate(ptassoc, assoc.eta());
            if (efficiencyFlags.applyEfficiencyPropagation)
              efficiencyUncertainty = hEfficiencyUncertaintyPion->Interpolate(ptassoc, assoc.eta());
          } else if constexpr (Species == IndexKaon) {
            efficiency = hEfficiencyKaon->Interpolate(ptassoc, assoc.eta());
            if (efficiencyFlags.applyEfficiencyPropagation)
              efficiencyUncertainty = hEfficiencyUncertaintyKaon->Interpolate(ptassoc, assoc.eta());
          } else {
            if (efficiencyFlags.applyEffAsFunctionOfMult)
              efficiency = hEfficiencyHadronMult->Interpolate(ptassoc, assoc.eta(), mult);
            else
              efficiency = hEfficiencyHadron->Interpolate(ptassoc, assoc.eta());
            if (efficiencyFlags.applyPurityHadron) {
              if (efficiencyFlags.applyEffAsFunctionOfMult)
                purity = hPurityHadronMult->Interpolate(ptassoc, mult);
              else
                purity = hPurityHadron->Interpolate(ptassoc);
            }
            if (efficiencyFlags.applyEfficiencyPropagation) {
              if (efficiencyFlags.applyEffAsFunctionOfMult)
                efficiencyUncertainty = hEfficiencyUncertaintyHadronMult->Interpolate(ptassoc, assoc.eta(), mult);
              else
                efficiencyUncertainty = hEfficiencyUncertaintyHadron->Interpolate(ptassoc, assoc.eta());
              if (efficiencyFlags.applyPurityHadron) {
                if (efficiencyFlags.applyEffAsFunctionOfMult)
                  purityUncertainty = hPurityUncertaintyHadronMult->Interpolate(ptassoc, mult);
                else
                  purityUncertainty = hPurityUncertaintyHadron->Interpolate(ptassoc);
              }
            }
          }
        }
        if (efficiency == 0) { // check for zero efficiency, do not apply if the case
          efficiency = 1;
          efficiencyUncertainty = 0.0;
        }
        if (efficiencyFlags.applyEfficiencyPropagation) {
          totalEffUncert = std::sqrt(std::pow(efficiencyTrigger * efficiencyUncertainty, 2) + std::pow(efficiencyTriggerError * efficiency, 2));
          totalPurityUncert = std::sqrt(std::pow(purityTrigger * purityUncertainty, 2) + std::pow(purity * purityTriggerError, 2));
        }

        double binFillThn[6] = {deltaphi, deltaeta, ptassoc, pttrigger, pvz, mult};
        double deltaPhiStar = calculateAverageDeltaPhiStar(triggForDeltaPhiStar, assocForDeltaPhiStar, bField);
        if (!mixing) {
          if constexpr (Species == IndexPion) {
            fillCorrelationHistogram(histos.get<THn>(HIST("sameEvent/Signal/Pion")), binFillThn, etaWeight, efficiency * efficiencyTrigger, totalEffUncert, purity * purityTrigger, totalPurityUncert);
            if (triggSign == assocSign && qaSwitches.doDeltaPhiStarCheck) {
              histos.fill(HIST("sameEvent/Signal/Pion") + HIST("DeltaPhiStar"), deltaPhiStar, trigg.eta() - assoc.eta(), 0.5);
            } else if (qaSwitches.doDeltaPhiStarCheck) {
              histos.fill(HIST("sameEvent/Signal/Pion") + HIST("DeltaPhiStar"), deltaPhiStar, trigg.eta() - assoc.eta(), -0.5);
            }
          } else if constexpr (Species == IndexKaon) {
            fillCorrelationHistogram(histos.get<THn>(HIST("sameEvent/Signal/Kaon")), binFillThn, etaWeight, efficiency * efficiencyTrigger, totalEffUncert, purity * purityTrigger, totalPurityUncert);
            if (triggSign == assocSign && qaSwitches.doDeltaPhiStarCheck) {
              histos.fill(HIST("sameEvent/Signal/Kaon") + HIST("DeltaPhiStar"), deltaPhiStar, trigg.eta() - assoc.eta(), 0.5);
            } else if (qaSwitches.doDeltaPhiStarCheck) {
              histos.fill(HIST("sameEvent/Signal/Kaon") + HIST("DeltaPhiStar"), deltaPhiStar, trigg.eta() - assoc.eta(), -0.5);
            }
          } else {
            if (triggSign == assocSign && qaSwitches.doDeltaPhiStarCheck) {
              histos.fill(HIST("sameEvent/Signal/Hadron") + HIST("DeltaPhiStar"), deltaPhiStar, trigg.eta() - assoc.eta(), 0.5);
            } else if (qaSwitches.doDeltaPhiStarCheck) {
              histos.fill(HIST("sameEvent/Signal/Hadron") + HIST("DeltaPhiStar"), deltaPhiStar, trigg.eta() - assoc.eta(), -0.5);
            }
            fillCorrelationHistogram(histos.get<THn>(HIST("sameEvent/Signal/Hadron")), binFillThn, etaWeight, efficiency * efficiencyTrigger, totalEffUncert, purity * purityTrigger, totalPurityUncert);
          }
        } else {
          if constexpr (Species == IndexPion) {
            fillCorrelationHistogram(histos.get<THn>(HIST("mixedEvent/Signal/Pion")), binFillThn, 1, efficiency * efficiencyTrigger, totalEffUncert, purity * purityTrigger, totalPurityUncert);
          } else if constexpr (Species == IndexKaon) {
            fillCorrelationHistogram(histos.get<THn>(HIST("mixedEvent/Signal/Kaon")), binFillThn, 1, efficiency * efficiencyTrigger, totalEffUncert, purity * purityTrigger, totalPurityUncert);
          } else {
            fillCorrelationHistogram(histos.get<THn>(HIST("mixedEvent/Signal/Hadron")), binFillThn, 1, efficiency * efficiencyTrigger, totalEffUncert, purity * purityTrigger, totalPurityUncert);
          }
        }
      }
    }
  }

  // ---- OPTIMIZED (2026-09-24): daughter-track resolution, efficiency lookup and
  // mass-window classification hoisted out of the trigger loop; see comment block
  // originally delivered in fillCorrelationsPhi_Kstar_optimized.cxx for rationale ----
  void fillCorrelationsPhi(aod::TriggerTracks const& triggers, aod::AssocPhis const& assocs, bool mixing, bool mixingInBf, float pvz, float mult, double bField)
  {
    ValidCollision currentCollision;
    int binMult = 0;
    int nBinsMult = 0;
    int nBinsVtxZ = 0;
    int binVtxZ = 0;
    currentCollision.pvz = pvz;
    currentCollision.mult = mult;
    if (mixingInBf) {
      nBinsMult = histos.get<TH1>(HIST("axes/hMultAxis"))->GetNbinsX();
      binMult = histos.get<TH1>(HIST("axes/hMultAxis"))->GetXaxis()->FindBin(mult) - 1;
      nBinsVtxZ = histos.get<TH1>(HIST("axes/hVertexZAxis"))->GetNbinsX();
      binVtxZ = histos.get<TH1>(HIST("axes/hVertexZAxis"))->GetXaxis()->FindBin(pvz) - 1;
    }

    // ---------------------------------------------------------------------
    // Pre-resolve everything that does NOT depend on the trigger, once per
    // assoc candidate instead of once per (trigger, assoc) pair.
    // ---------------------------------------------------------------------
    struct CachedPhi {
      float phi, eta, pt, mass;
      float phiKplus, etaKplus, ptKplus, signKplus;
      float phiKminus, etaKminus, ptKminus, signKminus;
      int32_t globalIndexPos, globalIndexNeg;
      float efficiency, efficiencyError;
      bool isLeftBg, isSignal, isRightBg;
      bool passesMcSelection; // (!doMCassociation || mcTruePhi()) && (!mcSelections.doAssocPhysicalPrimary || mcPhysicalPrimary())
    };
    std::vector<CachedPhi> cache;
    cache.reserve(assocs.size());
    for (auto const& assocCandidate : assocs) {
      auto postrack = assocCandidate.posTrackDaughter_as<TracksComplete>();
      auto negtrack = assocCandidate.negTrackDaughter_as<TracksComplete>();

      CachedPhi c{};
      c.phi = assocCandidate.phi();
      c.eta = assocCandidate.eta();
      c.pt = assocCandidate.pt();
      c.mass = assocCandidate.mass();

      c.phiKplus = postrack.phi();
      c.etaKplus = postrack.eta();
      c.ptKplus = postrack.pt();
      c.signKplus = postrack.sign();
      c.phiKminus = negtrack.phi();
      c.etaKminus = negtrack.eta();
      c.ptKminus = negtrack.pt();
      c.signKminus = negtrack.sign();
      c.globalIndexPos = postrack.globalIndex();
      c.globalIndexNeg = negtrack.globalIndex();

      c.efficiency = 1.0f;
      c.efficiencyError = 0.0f;
      if (efficiencyFlags.applyEfficiencyCorrection) {
        if (!efficiencyFlags.applyEffAsFunctionOfMultAndPhi) {
          c.efficiency = hEfficiencyPhi->Interpolate(c.pt, c.eta);
          if (efficiencyFlags.applyEfficiencyPropagation)
            c.efficiencyError = hEfficiencyUncertaintyPhi->Interpolate(c.pt, c.eta);
        } else {
          double bin[4] = {c.pt, c.eta, c.phi, mult};
          c.efficiency = hEfficiencyPhiMultVsPhi->GetBinContent(hEfficiencyPhiMultVsPhi->GetBin(bin));
          if (efficiencyFlags.applyEfficiencyPropagation)
            c.efficiencyError = hEfficiencyPhiMultVsPhi->GetBinError(hEfficiencyPhiMultVsPhi->GetBin(bin));
        }
      }

      // Peak-relative classification using Phi's own mass window.
      float delta = c.mass - massWindowConfigurationsPhi.peakMass;
      float sig = massWindowConfigurationsPhi.sigma;
      c.isLeftBg = (-massWindowConfigurationsPhi.maxBgNSigma * sig < delta && delta < -massWindowConfigurationsPhi.minBgNSigma * sig);
      c.isSignal = (-massWindowConfigurationsPhi.maxPeakNSigma * sig < delta && delta < massWindowConfigurationsPhi.maxPeakNSigma * sig);
      c.isRightBg = (massWindowConfigurationsPhi.minBgNSigma * sig < delta && delta < massWindowConfigurationsPhi.maxBgNSigma * sig);

      c.passesMcSelection = (!masterConfigurations.doMCassociation || assocCandidate.mcTruePhi()) &&
                            (!mcSelections.doAssocPhysicalPrimary || assocCandidate.mcPhysicalPrimary());

      // Candidate-level kinematic/spectrum QA, ported from the equivalent
      // block in hStrangeCorrelation.cxx (h3d<Species>Spectrum[Y],
      // h<Species>EtaVsPtVsPhi[Bg]). These are registered (histos.add(...)
      // above) but only filled here. Filled once per candidate per
      // SAME EVENT only (never during mixing -- these are candidate QA, not
      // correlation-pair QA, so filling them again per mixed pair would
      // overcount each candidate by the mixing-pool depth).
      // "SpectrumY" mirrors the V0 analog's rapidity cut (std::abs(rapidity) <
      // phaseSpaceSelections.ySel); AssocPhis has no exposed rapidity() accessor in this file, so
      // pseudorapidity (c.eta) is used as a stand-in -- swap in a real
      // rapidity() call here if/when the table exposes one.
      if (!mixing) {
        float nSigmaVal = delta / sig;
        histos.fill(HIST("h3dPhiSpectrum"), c.pt, mult, nSigmaVal);
        if (std::abs(c.eta) < phaseSpaceSelections.ySel) {
          histos.fill(HIST("h3dPhiSpectrumY"), c.pt, mult, nSigmaVal);
        }
        // matches the two registration branches above (TH3F vs THnF-with-mult,
        // selected by efficiencyFlags.applyEffAsFunctionOfMultAndPhi)
        if (!efficiencyFlags.applyEffAsFunctionOfMultAndPhi) {
          if (c.isSignal) {
            histos.fill(HIST("hPhiEtaVsPtVsPhi"), c.pt, c.eta, c.phi);
          }
          if (c.isLeftBg || c.isRightBg) {
            histos.fill(HIST("hPhiEtaVsPtVsPhiBg"), c.pt, c.eta, c.phi);
          }
        } else {
          if (c.isSignal) {
            histos.fill(HIST("hPhiEtaVsPtVsPhiVsCent"), c.pt, c.eta, c.phi, mult);
          }
          if (c.isLeftBg || c.isRightBg) {
            histos.fill(HIST("hPhiEtaVsPtVsPhiVsCentBg"), c.pt, c.eta, c.phi, mult);
          }
        }
      }

      cache.push_back(c);
    }
    // ---------------------------------------------------------------------

    bool firstLoop = false;
    for (auto const& triggerTrack : triggers) {
      if (masterConfigurations.doTriggPhysicalPrimary && !triggerTrack.mcPhysicalPrimary())
        continue;
      auto trigg = triggerTrack.track_as<TracksComplete>();
      if (!isValidTrigger(trigg, triggerTrack.isLeading()))
        continue;

      float efficiencyTrigg = 1.0f;
      float efficiencyTriggError = 0.0f;
      float purityTrigg = 1.0f;
      float purityTriggErr = 0.0;
      double bintrig[4] = {trigg.pt(), trigg.eta(), trigg.phi(), mult};

      if (efficiencyFlags.applyEfficiencyForTrigger) {
        if (!efficiencyFlags.applyEffAsFunctionOfMultAndPhi) {
          efficiencyTrigg = hEfficiencyTrigger->Interpolate(trigg.pt(), trigg.eta());
          if (efficiencyFlags.applyPurityTrigger)
            purityTrigg = hPurityHadron->Interpolate(trigg.pt());
          if (efficiencyFlags.applyEfficiencyPropagation) {
            efficiencyTriggError = hEfficiencyUncertaintyTrigger->Interpolate(trigg.pt(), trigg.eta());
            if (efficiencyFlags.applyPurityTrigger)
              purityTriggErr = hPurityHadron->Interpolate(trigg.pt());
          }
        } else {
          efficiencyTrigg = hEfficiencyTriggerMultVsPhi->GetBinContent(hEfficiencyTriggerMultVsPhi->GetBin(bintrig));
          if (efficiencyFlags.applyEfficiencyPropagation) {
            efficiencyTriggError = hEfficiencyTriggerMultVsPhi->GetBinError(hEfficiencyTriggerMultVsPhi->GetBin(bintrig));
          }
        }
        if (efficiencyTrigg == 0) {
          efficiencyTrigg = 1;
          efficiencyTriggError = 0;
        }
      }

      if (!mixing) {
        fillTriggerHistogram(histos.get<TH2>(HIST("sameEvent/TriggerParticlesPhi")), trigg.pt(), mult, efficiencyTrigg, efficiencyTriggError, purityTrigg, purityTriggErr);
      }

      double triggSign = trigg.sign();
      const double triggForDeltaPhiStar[] = {trigg.phi(), trigg.pt(), triggSign};

      if (mixingInBf) {
        currentCollision.addValidParticle(trigg.eta(), trigg.phi(), trigg.pt(), -1, efficiencyTrigg, efficiencyTriggError, -1);
        if (firstLoop)
          continue;
      }

      for (auto const& c : cache) {
        firstLoop = true;

        //---] removing autocorrelations [---
        if (checks.doAutocorrelationRejection) {
          if (trigg.globalIndex() == c.globalIndexPos || trigg.globalIndex() == c.globalIndexNeg) {
            histos.fill(HIST("hNumberOfRejectedPairsPhi"), 0.5);
            continue;
          }
        }

        float deltaphi = computeDeltaPhi(trigg.phi(), c.phi);
        float deltaeta = trigg.eta() - c.eta;
        if (masterConfigurations.doMirroringInDelataEta) {
          deltaeta = std::abs(deltaeta);
        }
        float ptassoc = c.pt;
        float pttrigger = trigg.pt();
        float massassoc = c.mass;

        // skip if basic ranges not met
        if (deltaphi < axisRanges[0][0] || deltaphi > axisRanges[0][1])
          continue;
        if (deltaeta < axisRanges[1][0] || deltaeta > axisRanges[1][1])
          continue;
        if (ptassoc < axisRanges[2][0] || ptassoc > axisRanges[2][1])
          continue;

        float etaWeight = 1;
        if (checks.doOnTheFlyFlattening) {
          float preWeight = 1 - std::abs(deltaeta) / 1.6;
          etaWeight = preWeight != 0 ? 1.0f / preWeight : 1.0f;
        }

        float totalEffUncert = 0.0f;
        if (efficiencyFlags.applyEfficiencyPropagation) {
          totalEffUncert = std::sqrt(std::pow(efficiencyTrigg * c.efficiencyError, 2) + std::pow(efficiencyTriggError * c.efficiency, 2));
        }

        double binFillThn[6] = {deltaphi, deltaeta, ptassoc, pttrigger, pvz, mult};
        // 7-slot layout matching the mass-mode Signal booking above: mass
        // ADDED after Delta-eta, everything else shifted one slot right.
        double binFillThnMass[7] = {deltaphi, deltaeta, massassoc, ptassoc, pttrigger, pvz, mult};

        const double assocForDeltaPhiStarPlus[] = {c.phiKplus, c.ptKplus, c.signKplus};
        const double assocForDeltaPhiStarMinus[] = {c.phiKminus, c.ptKminus, c.signKminus};

        if (!c.passesMcSelection)
          continue;

        if (!mixing && c.isLeftBg && !masterConfigurations.fillCorrelationHistWithMass) {
          fillCorrelationHistogram(histos.get<THn>(HIST("sameEvent/LeftBg/Phi")), binFillThn, etaWeight, c.efficiency * efficiencyTrigg, totalEffUncert, purityTrigg, purityTriggErr);
          if (qaSwitches.doDeltaPhiStarCheck) {
            double deltaPhiStarPlus = calculateAverageDeltaPhiStar(triggForDeltaPhiStar, assocForDeltaPhiStarPlus, bField);
            double deltaPhiStarMinus = calculateAverageDeltaPhiStar(triggForDeltaPhiStar, assocForDeltaPhiStarMinus, bField);
            if (triggSign > 0) {
              histos.fill(HIST("sameEvent/Signal/PhiDeltaPhiStar"), deltaPhiStarPlus, trigg.eta() - c.etaKplus, +0.5);
              histos.fill(HIST("sameEvent/Signal/PhiDeltaPhiStar"), deltaPhiStarMinus, trigg.eta() - c.etaKminus, -0.5);
            } else {
              histos.fill(HIST("sameEvent/Signal/PhiDeltaPhiStar"), deltaPhiStarPlus, trigg.eta() - c.etaKplus, -0.5);
              histos.fill(HIST("sameEvent/Signal/PhiDeltaPhiStar"), deltaPhiStarMinus, trigg.eta() - c.etaKminus, +0.5);
            }
          }
        }
        if (!mixing && (masterConfigurations.fillCorrelationHistWithMass || c.isSignal)) {
          fillCorrelationHistogram(histos.get<THn>(HIST("sameEvent/Signal/Phi")), masterConfigurations.fillCorrelationHistWithMass ? binFillThnMass : binFillThn, etaWeight, c.efficiency * efficiencyTrigg, totalEffUncert, purityTrigg, purityTriggErr);
          if (qaSwitches.doDeltaPhiStarCheck) {
            double deltaPhiStarPlus = calculateAverageDeltaPhiStar(triggForDeltaPhiStar, assocForDeltaPhiStarPlus, bField);
            double deltaPhiStarMinus = calculateAverageDeltaPhiStar(triggForDeltaPhiStar, assocForDeltaPhiStarMinus, bField);
            if (triggSign > 0) {
              histos.fill(HIST("sameEvent/Signal/PhiDeltaPhiStar"), deltaPhiStarPlus, trigg.eta() - c.etaKplus, +0.5);
              histos.fill(HIST("sameEvent/Signal/PhiDeltaPhiStar"), deltaPhiStarMinus, trigg.eta() - c.etaKminus, -0.5);
            } else {
              histos.fill(HIST("sameEvent/Signal/PhiDeltaPhiStar"), deltaPhiStarPlus, trigg.eta() - c.etaKplus, -0.5);
              histos.fill(HIST("sameEvent/Signal/PhiDeltaPhiStar"), deltaPhiStarMinus, trigg.eta() - c.etaKminus, +0.5);
            }
          }
        }
        if (!mixing && c.isRightBg && !masterConfigurations.fillCorrelationHistWithMass) {
          fillCorrelationHistogram(histos.get<THn>(HIST("sameEvent/RightBg/Phi")), binFillThn, etaWeight, c.efficiency * efficiencyTrigg, totalEffUncert, purityTrigg, purityTriggErr);
          if (qaSwitches.doDeltaPhiStarCheck) {
            double deltaPhiStarPlus = calculateAverageDeltaPhiStar(triggForDeltaPhiStar, assocForDeltaPhiStarPlus, bField);
            double deltaPhiStarMinus = calculateAverageDeltaPhiStar(triggForDeltaPhiStar, assocForDeltaPhiStarMinus, bField);
            if (triggSign > 0) {
              histos.fill(HIST("sameEvent/Signal/PhiDeltaPhiStar"), deltaPhiStarPlus, trigg.eta() - c.etaKplus, +0.5);
              histos.fill(HIST("sameEvent/Signal/PhiDeltaPhiStar"), deltaPhiStarMinus, trigg.eta() - c.etaKminus, -0.5);
            } else {
              histos.fill(HIST("sameEvent/Signal/PhiDeltaPhiStar"), deltaPhiStarPlus, trigg.eta() - c.etaKplus, -0.5);
              histos.fill(HIST("sameEvent/Signal/PhiDeltaPhiStar"), deltaPhiStarMinus, trigg.eta() - c.etaKminus, +0.5);
            }
          }
        }

        // Mixed Event Logic buffered in ValidCollision. LeftBg/RightBg are
        // only booked when !fillCorrelationHistWithMass (see booking above),
        // so both are skipped entirely in mass mode -- filling/replaying into
        // an unbooked histogram would abort. Signal carries a real mass
        // value through the buffer (ValidParticle::mass) so the replay loop
        // below can build the correct 7-slot fill array in mass mode too.
        if (mixing && c.isLeftBg && !masterConfigurations.fillCorrelationHistWithMass) {
          if (mixingInBf) {
            currentCollision.addValidParticle(c.eta, c.phi, c.pt, 0, c.efficiency, c.efficiencyError, 0 /* 0 = Phi type */);
          } else {
            fillCorrelationHistogram(histos.get<THn>(HIST("mixedEvent/LeftBg/Phi")), binFillThn, 1, c.efficiency * efficiencyTrigg, totalEffUncert, purityTrigg, purityTriggErr);
          }
        }
        if (mixing && (masterConfigurations.fillCorrelationHistWithMass || c.isSignal)) {
          if (mixingInBf) {
            currentCollision.addValidParticle(c.eta, c.phi, c.pt, 1, c.efficiency, c.efficiencyError, 0, c.mass);
          } else {
            fillCorrelationHistogram(histos.get<THn>(HIST("mixedEvent/Signal/Phi")), masterConfigurations.fillCorrelationHistWithMass ? binFillThnMass : binFillThn, 1, c.efficiency * efficiencyTrigg, totalEffUncert, purityTrigg, purityTriggErr);
          }
        }
        if (mixing && c.isRightBg && !masterConfigurations.fillCorrelationHistWithMass) {
          if (mixingInBf) {
            currentCollision.addValidParticle(c.eta, c.phi, c.pt, 2, c.efficiency, c.efficiencyError, 0);
          } else {
            fillCorrelationHistogram(histos.get<THn>(HIST("mixedEvent/RightBg/Phi")), binFillThn, 1, c.efficiency * efficiencyTrigg, totalEffUncert, purityTrigg, purityTriggErr);
          }
        }
      }
    }

    // Process Buffer for Mixed Events -- unchanged from original.
    if (!mixingInBf || binVtxZ < 0 || binVtxZ > nBinsVtxZ - 1 || binMult < 0 || binMult > nBinsMult - 1)
      return;

    int binnumb = binMult * nBinsVtxZ + binVtxZ;
    int hastirgorassoc = masterConfigurations.collisionHasTriggOrAssoc;
    if ((hastirgorassoc == 1 && currentCollision.trigParticles.empty()) ||
        (hastirgorassoc == 2 && currentCollision.assocParticles.empty()) ||
        (hastirgorassoc == 3 && currentCollision.trigParticles.empty() && currentCollision.assocParticles.empty()) ||
        (hastirgorassoc == 4 && (currentCollision.trigParticles.empty() || currentCollision.assocParticles.empty())))
      return;

    for (const auto& collision : validCollisions[binnumb]) {
      BinningTypePP colBinning{{axesConfigurations.axisVtxZ, axesConfigurations.axisMult}, true};
      histos.fill(HIST("MixingQA/hMECollisionBins"), colBinning.getBin({collision.pvz, collision.mult}));

      for (const auto& trigger : collision.trigParticles) {
        for (const auto& assoc : currentCollision.assocParticles) {
          float deltaeta = trigger.eta - assoc.eta;
          float deltaphi = computeDeltaPhi(trigger.phi, assoc.phi);
          float efficiencyTrigg = trigger.efficiency;
          float efficiencyAssoc = assoc.efficiency;
          float efficiencyTriggError = trigger.efficiencyError;
          float efficiencyAssocError = assoc.efficiencyError;
          float totalEffUncert = 0.0;
          float ptassoc = assoc.pt;
          float pttrigger = trigger.pt;

          if (efficiencyFlags.applyEfficiencyPropagation) {
            totalEffUncert = std::sqrt(std::pow(efficiencyTrigg * efficiencyAssocError, 2) + std::pow(efficiencyTriggError * efficiencyAssoc, 2));
          }
          if (masterConfigurations.doMirroringInDelataEta) {
            deltaeta = std::abs(deltaeta);
          }
          double binFillThn[6] = {deltaphi, deltaeta, ptassoc, pttrigger, pvz, mult};
          double binFillThnMass[7] = {deltaphi, deltaeta, assoc.mass, ptassoc, pttrigger, pvz, mult};

          // region 0/2 (LeftBg/RightBg) are never buffered in mass mode (see
          // the buffering guard above), so no separate guard is needed here
          // beyond region itself never being 0/2 in that case; region 1
          // (Signal) picks the 7-slot mass array when mass mode is on, to
          // match the booking above.
          if (assoc.region == 0) {
            fillCorrelationHistogram(histos.get<THn>(HIST("mixedEvent/LeftBg/Phi")), binFillThn, 1, efficiencyTrigg * efficiencyAssoc, totalEffUncert, 1., 0.);
          }
          if (assoc.region == 1) {
            fillCorrelationHistogram(histos.get<THn>(HIST("mixedEvent/Signal/Phi")), masterConfigurations.fillCorrelationHistWithMass ? binFillThnMass : binFillThn, 1, efficiencyTrigg * efficiencyAssoc, totalEffUncert, 1., 0.);
          }
          if (assoc.region == 2) {
            fillCorrelationHistogram(histos.get<THn>(HIST("mixedEvent/RightBg/Phi")), binFillThn, 1, efficiencyTrigg * efficiencyAssoc, totalEffUncert, 1., 0.);
          }
        }
      }
    }

    if (validCollisions[binnumb].size() >= static_cast<size_t>(masterConfigurations.mixingParameter)) {
      validCollisions[binnumb].erase(validCollisions[binnumb].begin());
    }
    if (!currentCollision.trigParticles.empty())
      validCollisions[binnumb].push_back(currentCollision);
  }

  // ============================================================================
  // K*0 invariant-mass spectra per candidate type. hKstarInvMass /
  // hKstarMixedEventInvMass keep holding ONLY the unlike-sign (K*0 + anti-K*0)
  // candidates exactly as before; the per-type spectra are optional extras
  // (doKstarSeparately / doKstarLikeSign). Like-sign candidates are never counted in the
  // combined spectra.
  // ============================================================================
  template <typename TCand>
  void fillKstarMassSpectra(TCand const& cand, float mult, bool mixedEvent)
  {
    const uint8_t type = cand.kstarType();
    const bool isLikeSign = (type >= aod::assocKstars::KstarTypeLikeSignPos);
    if (isLikeSign) {
      if (!doKstarLikeSign) {
        return;
      }
      const bool isPos = (type == aod::assocKstars::KstarTypeLikeSignPos);
      if (!mixedEvent) {
        if (isPos) {
          histos.fill(HIST("hKstarInvMassLSPos"), cand.mass(), cand.pt(), mult);
        } else {
          histos.fill(HIST("hKstarInvMassLSNeg"), cand.mass(), cand.pt(), mult);
        }
      } else {
        if (isPos) {
          histos.fill(HIST("hKstarMixedEventInvMassLSPos"), cand.mass(), cand.pt(), mult);
        } else {
          histos.fill(HIST("hKstarMixedEventInvMassLSNeg"), cand.mass(), cand.pt(), mult);
        }
      }
      return;
    }
    const bool isPart = (type == aod::assocKstars::KstarTypeKstar0);
    if (!mixedEvent) {
      histos.fill(HIST("hKstarInvMass"), cand.mass(), cand.pt(), mult);
      if (doKstarSeparately) {
        if (isPart) {
          histos.fill(HIST("hKstarInvMassPart"), cand.mass(), cand.pt(), mult);
        } else {
          histos.fill(HIST("hKstarInvMassAnti"), cand.mass(), cand.pt(), mult);
        }
      }
    } else {
      histos.fill(HIST("hKstarMixedEventInvMass"), cand.mass(), cand.pt(), mult);
      if (doKstarSeparately) {
        if (isPart) {
          histos.fill(HIST("hKstarMixedEventInvMassPart"), cand.mass(), cand.pt(), mult);
        } else {
          histos.fill(HIST("hKstarMixedEventInvMassAnti"), cand.mass(), cand.pt(), mult);
        }
      }
    }
  }

  // ============================================================================
  // fillCorrelationsKstar -- identical restructuring, mirrors fillCorrelationsPhi
  // exactly (K*0 has no separate LeftBg/Signal/RightBg physics difference from
  // Phi in this file -- same three-region sideband pattern, same daughter-pair
  // caching opportunity). mcTruePhi() -> mcTrueKstar() is the only selection
  // difference, and hEfficiencyPhi* -> hEfficiencyKstar* for the efficiency
  // histograms.
  // ============================================================================

  void fillCorrelationsKstar(aod::TriggerTracks const& triggers, aod::AssocKstars const& assocs, bool mixing, bool mixingInBf, float pvz, float mult, double bField)
  {
    ValidCollision currentCollision;
    int binMult = 0;
    int nBinsMult = 0;
    int nBinsVtxZ = 0;
    int binVtxZ = 0;
    currentCollision.pvz = pvz;
    currentCollision.mult = mult;
    if (mixingInBf) {
      nBinsMult = histos.get<TH1>(HIST("axes/hMultAxis"))->GetNbinsX();
      binMult = histos.get<TH1>(HIST("axes/hMultAxis"))->GetXaxis()->FindBin(mult) - 1;
      nBinsVtxZ = histos.get<TH1>(HIST("axes/hVertexZAxis"))->GetNbinsX();
      binVtxZ = histos.get<TH1>(HIST("axes/hVertexZAxis"))->GetXaxis()->FindBin(pvz) - 1;
    }

    // ---------------------------------------------------------------------
    // Same pre-pass as fillCorrelationsPhi -- this matters most for K*0,
    // since assocKstars typically has far more candidates per event than
    // assocPhis, so the N_trig-fold redundant daughter-track resolution is
    // multiplied by a much bigger candidate count here than for Phi.
    // ---------------------------------------------------------------------
    struct CachedKstar {
      float phi, eta, pt, mass;
      float phiPos, etaPos, ptPos, signPos;
      float phiNeg, etaNeg, ptNeg, signNeg;
      int32_t globalIndexPos, globalIndexNeg;
      float efficiency, efficiencyError;
      bool isLeftBg, isSignal, isRightBg;
      bool passesMcSelection; // (!doMCassociation || mcTrueKstar()) && (!mcSelections.doAssocPhysicalPrimary || mcPhysicalPrimary())
      uint8_t type;           // aod::assocKstars::KstarTypeEnum (0 K*0, 1 anti-K*0, 2 like-sign K+pi+, 3 like-sign K-pi-)
      bool isLikeSign;        // type >= KstarTypeLikeSignPos
    };
    std::vector<CachedKstar> cache;
    cache.reserve(assocs.size());
    for (auto const& assocCandidate : assocs) {
      // Like-sign candidates are only used when requested; otherwise they are
      // dropped here so they can never leak into the combined K*0 outputs.
      const uint8_t kstarType = assocCandidate.kstarType();
      const bool isLikeSignCand = (kstarType >= aod::assocKstars::KstarTypeLikeSignPos);
      if (isLikeSignCand && !doKstarLikeSign) {
        continue;
      }

      auto postrack = assocCandidate.posTrackDaughter_as<TracksComplete>();
      auto negtrack = assocCandidate.negTrackDaughter_as<TracksComplete>();

      CachedKstar c{};
      c.type = kstarType;
      c.isLikeSign = isLikeSignCand;
      c.phi = assocCandidate.phi();
      c.eta = assocCandidate.eta();
      c.pt = assocCandidate.pt();
      c.mass = assocCandidate.mass();

      c.phiPos = postrack.phi();
      c.etaPos = postrack.eta();
      c.ptPos = postrack.pt();
      c.signPos = postrack.sign();
      c.phiNeg = negtrack.phi();
      c.etaNeg = negtrack.eta();
      c.ptNeg = negtrack.pt();
      c.signNeg = negtrack.sign();
      c.globalIndexPos = postrack.globalIndex();
      c.globalIndexNeg = negtrack.globalIndex();

      c.efficiency = 1.0f;
      c.efficiencyError = 0.0f;
      if (efficiencyFlags.applyEfficiencyCorrection) {
        if (!efficiencyFlags.applyEffAsFunctionOfMultAndPhi) {
          c.efficiency = hEfficiencyKstar->Interpolate(c.pt, c.eta);
          if (efficiencyFlags.applyEfficiencyPropagation)
            c.efficiencyError = hEfficiencyUncertaintyKstar->Interpolate(c.pt, c.eta);
        } else {
          double bin[4] = {c.pt, c.eta, c.phi, mult};
          c.efficiency = hEfficiencyKstarMultVsPhi->GetBinContent(hEfficiencyKstarMultVsPhi->GetBin(bin));
          if (efficiencyFlags.applyEfficiencyPropagation)
            c.efficiencyError = hEfficiencyKstarMultVsPhi->GetBinError(hEfficiencyKstarMultVsPhi->GetBin(bin));
        }
      }

      // Peak-relative classification using K*0's own mass window.
      float delta = c.mass - massWindowConfigurationsKstar.peakMass;
      float sig = massWindowConfigurationsKstar.sigma;
      c.isLeftBg = (-massWindowConfigurationsKstar.maxBgNSigma * sig < delta && delta < -massWindowConfigurationsKstar.minBgNSigma * sig);
      c.isSignal = (-massWindowConfigurationsKstar.maxPeakNSigma * sig < delta && delta < massWindowConfigurationsKstar.maxPeakNSigma * sig);
      c.isRightBg = (massWindowConfigurationsKstar.minBgNSigma * sig < delta && delta < massWindowConfigurationsKstar.maxBgNSigma * sig);

      c.passesMcSelection = (!masterConfigurations.doMCassociation || assocCandidate.mcTrueKstar()) &&
                            (!mcSelections.doAssocPhysicalPrimary || assocCandidate.mcPhysicalPrimary());

      // Same candidate-level Spectrum/EtaVsPtVsPhi QA as fillCorrelationsPhi
      // above -- see the comment there for rationale.
      if (!mixing && !c.isLikeSign) {
        float nSigmaVal = delta / sig;
        histos.fill(HIST("h3dKstar0Spectrum"), c.pt, mult, nSigmaVal);
        if (std::abs(c.eta) < phaseSpaceSelections.ySel) {
          histos.fill(HIST("h3dKstar0SpectrumY"), c.pt, mult, nSigmaVal);
        }
        if (!efficiencyFlags.applyEffAsFunctionOfMultAndPhi) {
          if (c.isSignal) {
            histos.fill(HIST("hKstar0EtaVsPtVsPhi"), c.pt, c.eta, c.phi);
          }
          if (c.isLeftBg || c.isRightBg) {
            histos.fill(HIST("hKstar0EtaVsPtVsPhiBg"), c.pt, c.eta, c.phi);
          }
        } else {
          if (c.isSignal) {
            histos.fill(HIST("hKstar0EtaVsPtVsPhiVsCent"), c.pt, c.eta, c.phi, mult);
          }
          if (c.isLeftBg || c.isRightBg) {
            histos.fill(HIST("hKstar0EtaVsPtVsPhiVsCentBg"), c.pt, c.eta, c.phi, mult);
          }
        }
      }

      cache.push_back(c);
    }
    // ---------------------------------------------------------------------

    // Optional per-candidate-type THnFs (doKstarSeparately / doKstarLikeSign), resolved once per
    // call: index = KstarTypeEnum (0 K*0, 1 anti-K*0, 2 LS K+pi+, 3 LS K-pi-).
    // Left empty (and never touched) for the collision-buffer mixing mode.
    const bool kstarMassMode = masterConfigurations.fillCorrelationHistWithMass;
    std::shared_ptr<THn> hTypeSig[4], hTypeLeft[4], hTypeRight[4];
    if (!mixingInBf) {
      if (!mixing) {
        if (doKstarSeparately) {
          hTypeSig[0] = histos.get<THn>(HIST("sameEvent/Signal/Kstar0Part"));
          hTypeSig[1] = histos.get<THn>(HIST("sameEvent/Signal/Kstar0Anti"));
          if (!kstarMassMode) {
            hTypeLeft[0] = histos.get<THn>(HIST("sameEvent/LeftBg/Kstar0Part"));
            hTypeLeft[1] = histos.get<THn>(HIST("sameEvent/LeftBg/Kstar0Anti"));
            hTypeRight[0] = histos.get<THn>(HIST("sameEvent/RightBg/Kstar0Part"));
            hTypeRight[1] = histos.get<THn>(HIST("sameEvent/RightBg/Kstar0Anti"));
          }
        }
        if (doKstarLikeSign) {
          hTypeSig[2] = histos.get<THn>(HIST("sameEvent/Signal/Kstar0LSPos"));
          hTypeSig[3] = histos.get<THn>(HIST("sameEvent/Signal/Kstar0LSNeg"));
        }
      } else {
        if (doKstarSeparately) {
          hTypeSig[0] = histos.get<THn>(HIST("mixedEvent/Signal/Kstar0Part"));
          hTypeSig[1] = histos.get<THn>(HIST("mixedEvent/Signal/Kstar0Anti"));
          if (!kstarMassMode) {
            hTypeLeft[0] = histos.get<THn>(HIST("mixedEvent/LeftBg/Kstar0Part"));
            hTypeLeft[1] = histos.get<THn>(HIST("mixedEvent/LeftBg/Kstar0Anti"));
            hTypeRight[0] = histos.get<THn>(HIST("mixedEvent/RightBg/Kstar0Part"));
            hTypeRight[1] = histos.get<THn>(HIST("mixedEvent/RightBg/Kstar0Anti"));
          }
        }
        if (doKstarLikeSign) {
          hTypeSig[2] = histos.get<THn>(HIST("mixedEvent/Signal/Kstar0LSPos"));
          hTypeSig[3] = histos.get<THn>(HIST("mixedEvent/Signal/Kstar0LSNeg"));
        }
      }
    }

    bool firstLoop = false;
    for (auto const& triggerTrack : triggers) {
      if (masterConfigurations.doTriggPhysicalPrimary && !triggerTrack.mcPhysicalPrimary())
        continue;
      auto trigg = triggerTrack.track_as<TracksComplete>();
      if (!isValidTrigger(trigg, triggerTrack.isLeading()))
        continue;

      float efficiencyTrigg = 1.0f;
      float efficiencyTriggError = 0.0f;
      float purityTrigg = 1.0f;
      float purityTriggErr = 0.0;
      double bintrig[4] = {trigg.pt(), trigg.eta(), trigg.phi(), mult};

      if (efficiencyFlags.applyEfficiencyForTrigger) {
        if (!efficiencyFlags.applyEffAsFunctionOfMultAndPhi) {
          efficiencyTrigg = hEfficiencyTrigger->Interpolate(trigg.pt(), trigg.eta());
          if (efficiencyFlags.applyPurityTrigger)
            purityTrigg = hPurityHadron->Interpolate(trigg.pt());
          if (efficiencyFlags.applyEfficiencyPropagation) {
            efficiencyTriggError = hEfficiencyUncertaintyTrigger->Interpolate(trigg.pt(), trigg.eta());
            if (efficiencyFlags.applyPurityTrigger)
              purityTriggErr = hPurityHadron->Interpolate(trigg.pt());
          }
        } else {
          efficiencyTrigg = hEfficiencyTriggerMultVsPhi->GetBinContent(hEfficiencyTriggerMultVsPhi->GetBin(bintrig));
          if (efficiencyFlags.applyEfficiencyPropagation) {
            efficiencyTriggError = hEfficiencyTriggerMultVsPhi->GetBinError(hEfficiencyTriggerMultVsPhi->GetBin(bintrig));
          }
        }
        if (efficiencyTrigg == 0) {
          efficiencyTrigg = 1;
          efficiencyTriggError = 0;
        }
      }

      if (!mixing) {
        fillTriggerHistogram(histos.get<TH2>(HIST("sameEvent/TriggerParticlesKstar0")), trigg.pt(), mult, efficiencyTrigg, efficiencyTriggError, purityTrigg, purityTriggErr);
      }

      double triggSign = trigg.sign();
      const double triggForDeltaPhiStar[] = {trigg.phi(), trigg.pt(), triggSign};

      if (mixingInBf) {
        currentCollision.addValidParticle(trigg.eta(), trigg.phi(), trigg.pt(), -1, efficiencyTrigg, efficiencyTriggError, -1);
        if (firstLoop)
          continue;
      }

      for (auto const& c : cache) {
        firstLoop = true;

        //---] removing autocorrelations [---
        if (checks.doAutocorrelationRejection) {
          if (trigg.globalIndex() == c.globalIndexPos || trigg.globalIndex() == c.globalIndexNeg) {
            if (!c.isLikeSign) {
              histos.fill(HIST("hNumberOfRejectedPairsKstar0"), 0.5);
            }
            continue;
          }
        }

        float deltaphi = computeDeltaPhi(trigg.phi(), c.phi);
        float deltaeta = trigg.eta() - c.eta;
        if (masterConfigurations.doMirroringInDelataEta) {
          deltaeta = std::abs(deltaeta);
        }
        float ptassoc = c.pt;
        float pttrigger = trigg.pt();
        float massassoc = c.mass;

        // skip if basic ranges not met
        if (deltaphi < axisRanges[0][0] || deltaphi > axisRanges[0][1])
          continue;
        if (deltaeta < axisRanges[1][0] || deltaeta > axisRanges[1][1])
          continue;
        if (ptassoc < axisRanges[2][0] || ptassoc > axisRanges[2][1])
          continue;

        float etaWeight = 1;
        if (checks.doOnTheFlyFlattening) {
          float preWeight = 1 - std::abs(deltaeta) / 1.6;
          etaWeight = preWeight != 0 ? 1.0f / preWeight : 1.0f;
        }

        float totalEffUncert = 0.0f;
        if (efficiencyFlags.applyEfficiencyPropagation) {
          totalEffUncert = std::sqrt(std::pow(efficiencyTrigg * c.efficiencyError, 2) + std::pow(efficiencyTriggError * c.efficiency, 2));
        }

        double binFillThn[6] = {deltaphi, deltaeta, ptassoc, pttrigger, pvz, mult};
        // 7-slot layout matching the mass-mode Signal booking above: mass
        // ADDED after Delta-eta, everything else shifted one slot right.
        double binFillThnMass[7] = {deltaphi, deltaeta, massassoc, ptassoc, pttrigger, pvz, mult};

        const double assocForDeltaPhiStarPlus[] = {c.phiPos, c.ptPos, c.signPos};
        const double assocForDeltaPhiStarMinus[] = {c.phiNeg, c.ptNeg, c.signNeg};

        if (!c.passesMcSelection)
          continue;

        // ---- optional K*0 candidate-type outputs (doKstarSeparately / doKstarLikeSign) ----
        // Same weights and bins as the combined fills below; mixed-event
        // entries use unit eta weight exactly like the combined ones.
        if (!mixingInBf) {
          const float typeEtaWeight = mixing ? 1.0f : etaWeight;
          if (c.isLikeSign) {
            // like-sign background candidates: signal-mass window only (full mass axis in mass mode)
            if (hTypeSig[c.type] && (kstarMassMode || c.isSignal)) {
              fillCorrelationHistogram(hTypeSig[c.type], kstarMassMode ? binFillThnMass : binFillThn, typeEtaWeight, c.efficiency * efficiencyTrigg, totalEffUncert, purityTrigg, purityTriggErr);
            }
          } else if (c.type < 2 && hTypeSig[c.type]) {
            if (kstarMassMode) {
              fillCorrelationHistogram(hTypeSig[c.type], binFillThnMass, typeEtaWeight, c.efficiency * efficiencyTrigg, totalEffUncert, purityTrigg, purityTriggErr);
            } else {
              if (c.isLeftBg) {
                fillCorrelationHistogram(hTypeLeft[c.type], binFillThn, typeEtaWeight, c.efficiency * efficiencyTrigg, totalEffUncert, purityTrigg, purityTriggErr);
              }
              if (c.isSignal) {
                fillCorrelationHistogram(hTypeSig[c.type], binFillThn, typeEtaWeight, c.efficiency * efficiencyTrigg, totalEffUncert, purityTrigg, purityTriggErr);
              }
              if (c.isRightBg) {
                fillCorrelationHistogram(hTypeRight[c.type], binFillThn, typeEtaWeight, c.efficiency * efficiencyTrigg, totalEffUncert, purityTrigg, purityTriggErr);
              }
            }
          }
        }
        // Like-sign candidates never enter the combined K*0 outputs below
        // (nor the collision buffer of the InBuffer mixing mode).
        if (c.isLikeSign)
          continue;

        if (!mixing && c.isLeftBg && !masterConfigurations.fillCorrelationHistWithMass) {
          fillCorrelationHistogram(histos.get<THn>(HIST("sameEvent/LeftBg/Kstar0")), binFillThn, etaWeight, c.efficiency * efficiencyTrigg, totalEffUncert, purityTrigg, purityTriggErr);
          if (qaSwitches.doDeltaPhiStarCheck) {
            double deltaPhiStarPlus = calculateAverageDeltaPhiStar(triggForDeltaPhiStar, assocForDeltaPhiStarPlus, bField);
            double deltaPhiStarMinus = calculateAverageDeltaPhiStar(triggForDeltaPhiStar, assocForDeltaPhiStarMinus, bField);
            if (triggSign > 0) {
              histos.fill(HIST("sameEvent/Signal/Kstar0DeltaPhiStar"), deltaPhiStarPlus, trigg.eta() - c.etaPos, +0.5);
              histos.fill(HIST("sameEvent/Signal/Kstar0DeltaPhiStar"), deltaPhiStarMinus, trigg.eta() - c.etaNeg, -0.5);
            } else {
              histos.fill(HIST("sameEvent/Signal/Kstar0DeltaPhiStar"), deltaPhiStarPlus, trigg.eta() - c.etaPos, -0.5);
              histos.fill(HIST("sameEvent/Signal/Kstar0DeltaPhiStar"), deltaPhiStarMinus, trigg.eta() - c.etaNeg, +0.5);
            }
          }
        }
        if (!mixing && (masterConfigurations.fillCorrelationHistWithMass || c.isSignal)) {
          fillCorrelationHistogram(histos.get<THn>(HIST("sameEvent/Signal/Kstar0")), masterConfigurations.fillCorrelationHistWithMass ? binFillThnMass : binFillThn, etaWeight, c.efficiency * efficiencyTrigg, totalEffUncert, purityTrigg, purityTriggErr);
          if (qaSwitches.doDeltaPhiStarCheck) {
            double deltaPhiStarPlus = calculateAverageDeltaPhiStar(triggForDeltaPhiStar, assocForDeltaPhiStarPlus, bField);
            double deltaPhiStarMinus = calculateAverageDeltaPhiStar(triggForDeltaPhiStar, assocForDeltaPhiStarMinus, bField);
            if (triggSign > 0) {
              histos.fill(HIST("sameEvent/Signal/Kstar0DeltaPhiStar"), deltaPhiStarPlus, trigg.eta() - c.etaPos, +0.5);
              histos.fill(HIST("sameEvent/Signal/Kstar0DeltaPhiStar"), deltaPhiStarMinus, trigg.eta() - c.etaNeg, -0.5);
            } else {
              histos.fill(HIST("sameEvent/Signal/Kstar0DeltaPhiStar"), deltaPhiStarPlus, trigg.eta() - c.etaPos, -0.5);
              histos.fill(HIST("sameEvent/Signal/Kstar0DeltaPhiStar"), deltaPhiStarMinus, trigg.eta() - c.etaNeg, +0.5);
            }
          }
        }
        if (!mixing && c.isRightBg && !masterConfigurations.fillCorrelationHistWithMass) {
          fillCorrelationHistogram(histos.get<THn>(HIST("sameEvent/RightBg/Kstar0")), binFillThn, etaWeight, c.efficiency * efficiencyTrigg, totalEffUncert, purityTrigg, purityTriggErr);
          if (qaSwitches.doDeltaPhiStarCheck) {
            double deltaPhiStarPlus = calculateAverageDeltaPhiStar(triggForDeltaPhiStar, assocForDeltaPhiStarPlus, bField);
            double deltaPhiStarMinus = calculateAverageDeltaPhiStar(triggForDeltaPhiStar, assocForDeltaPhiStarMinus, bField);
            if (triggSign > 0) {
              histos.fill(HIST("sameEvent/Signal/Kstar0DeltaPhiStar"), deltaPhiStarPlus, trigg.eta() - c.etaPos, +0.5);
              histos.fill(HIST("sameEvent/Signal/Kstar0DeltaPhiStar"), deltaPhiStarMinus, trigg.eta() - c.etaNeg, -0.5);
            } else {
              histos.fill(HIST("sameEvent/Signal/Kstar0DeltaPhiStar"), deltaPhiStarPlus, trigg.eta() - c.etaPos, -0.5);
              histos.fill(HIST("sameEvent/Signal/Kstar0DeltaPhiStar"), deltaPhiStarMinus, trigg.eta() - c.etaNeg, +0.5);
            }
          }
        }

        // Mixed-event logic: buffered into ValidCollision when mixing via the
        // collision pool (processMixedEventHKstarsInBuffer), filled directly
        // otherwise (processMixedEventHKstars). LeftBg/RightBg are only
        // booked when !fillCorrelationHistWithMass (see booking above), so
        // both are skipped entirely in mass mode -- filling/replaying into an
        // unbooked histogram would abort. Signal carries a real mass value
        // through the buffer (ValidParticle::mass) so the replay loop below
        // can build the correct 7-slot fill array in mass mode too.
        if (mixing && c.isLeftBg && !masterConfigurations.fillCorrelationHistWithMass) {
          if (mixingInBf) {
            currentCollision.addValidParticle(c.eta, c.phi, c.pt, 0, c.efficiency, c.efficiencyError, 1 /* 1 = Kstar0 type */);
          } else {
            fillCorrelationHistogram(histos.get<THn>(HIST("mixedEvent/LeftBg/Kstar0")), binFillThn, 1, c.efficiency * efficiencyTrigg, totalEffUncert, purityTrigg, purityTriggErr);
          }
        }
        if (mixing && (masterConfigurations.fillCorrelationHistWithMass || c.isSignal)) {
          if (mixingInBf) {
            currentCollision.addValidParticle(c.eta, c.phi, c.pt, 1, c.efficiency, c.efficiencyError, 1, c.mass);
          } else {
            fillCorrelationHistogram(histos.get<THn>(HIST("mixedEvent/Signal/Kstar0")), masterConfigurations.fillCorrelationHistWithMass ? binFillThnMass : binFillThn, 1, c.efficiency * efficiencyTrigg, totalEffUncert, purityTrigg, purityTriggErr);
          }
        }
        if (mixing && c.isRightBg && !masterConfigurations.fillCorrelationHistWithMass) {
          if (mixingInBf) {
            currentCollision.addValidParticle(c.eta, c.phi, c.pt, 2, c.efficiency, c.efficiencyError, 1);
          } else {
            fillCorrelationHistogram(histos.get<THn>(HIST("mixedEvent/RightBg/Kstar0")), binFillThn, 1, c.efficiency * efficiencyTrigg, totalEffUncert, purityTrigg, purityTriggErr);
          }
        }
      }
    }

    // Process buffer for mixed events (mirrors fillCorrelationsPhi; reached
    // when called from processMixedEventHKstarsInBuffer with mixingInBf=true)
    if (!mixingInBf || binVtxZ < 0 || binVtxZ > nBinsVtxZ - 1 || binMult < 0 || binMult > nBinsMult - 1)
      return;

    int binnumb = binMult * nBinsVtxZ + binVtxZ;
    int hastirgorassoc = masterConfigurations.collisionHasTriggOrAssoc;
    if ((hastirgorassoc == 1 && currentCollision.trigParticles.empty()) ||
        (hastirgorassoc == 2 && currentCollision.assocParticles.empty()) ||
        (hastirgorassoc == 3 && currentCollision.trigParticles.empty() && currentCollision.assocParticles.empty()) ||
        (hastirgorassoc == 4 && (currentCollision.trigParticles.empty() || currentCollision.assocParticles.empty())))
      return;

    for (const auto& collision : validCollisions[binnumb]) {
      BinningTypePP colBinning{{axesConfigurations.axisVtxZ, axesConfigurations.axisMult}, true};
      histos.fill(HIST("MixingQA/hMECollisionBins"), colBinning.getBin({collision.pvz, collision.mult}));

      for (const auto& trigger : collision.trigParticles) {
        for (const auto& assoc : currentCollision.assocParticles) {
          float deltaeta = trigger.eta - assoc.eta;
          float deltaphi = computeDeltaPhi(trigger.phi, assoc.phi);
          float efficiencyTrigg = trigger.efficiency;
          float efficiencyAssoc = assoc.efficiency;
          float efficiencyTriggError = trigger.efficiencyError;
          float efficiencyAssocError = assoc.efficiencyError;
          float totalEffUncert = 0.0;
          float ptassoc = assoc.pt;
          float pttrigger = trigger.pt;

          if (efficiencyFlags.applyEfficiencyPropagation) {
            totalEffUncert = std::sqrt(std::pow(efficiencyTrigg * efficiencyAssocError, 2) + std::pow(efficiencyTriggError * efficiencyAssoc, 2));
          }
          if (masterConfigurations.doMirroringInDelataEta) {
            deltaeta = std::abs(deltaeta);
          }
          double binFillThn[6] = {deltaphi, deltaeta, ptassoc, pttrigger, pvz, mult};
          double binFillThnMass[7] = {deltaphi, deltaeta, assoc.mass, ptassoc, pttrigger, pvz, mult};

          // region 0/2 (LeftBg/RightBg) are never buffered in mass mode (see
          // the buffering guard above); region 1 (Signal) picks the 7-slot
          // mass array when mass mode is on, to match the booking above.
          if (assoc.region == 0) {
            fillCorrelationHistogram(histos.get<THn>(HIST("mixedEvent/LeftBg/Kstar0")), binFillThn, 1, efficiencyTrigg * efficiencyAssoc, totalEffUncert, 1., 0.);
          }
          if (assoc.region == 1) {
            fillCorrelationHistogram(histos.get<THn>(HIST("mixedEvent/Signal/Kstar0")), masterConfigurations.fillCorrelationHistWithMass ? binFillThnMass : binFillThn, 1, efficiencyTrigg * efficiencyAssoc, totalEffUncert, 1., 0.);
          }
          if (assoc.region == 2) {
            fillCorrelationHistogram(histos.get<THn>(HIST("mixedEvent/RightBg/Kstar0")), binFillThn, 1, efficiencyTrigg * efficiencyAssoc, totalEffUncert, 1., 0.);
          }
        }
      }
    }

    if (validCollisions[binnumb].size() >= static_cast<size_t>(masterConfigurations.mixingParameter)) {
      validCollisions[binnumb].erase(validCollisions[binnumb].begin());
    }
    if (!currentCollision.trigParticles.empty())
      validCollisions[binnumb].push_back(currentCollision);
  }

  double getMagneticField(uint64_t timestamp)
  {
    static parameters::GRPMagField* grpo = nullptr;
    if (grpo == nullptr) {
      grpo = ccdb->getForTimeStamp<parameters::GRPMagField>("GLO/Config/GRPMagField", timestamp);
      if (grpo == nullptr) {
        LOGF(fatal, "GRP object not found for timestamp %llu", timestamp);
        return 0;
      }
      LOGF(info, "Retrieved GRP for timestamp %llu with magnetic field of %d kG", timestamp, grpo->getNominalL3Field());
    }

    return 0.1 * (grpo->getNominalL3Field()); // 1 T = 10 kG
  }
  // if this process function is enabled, it will be such that only events with trigger particles within a given
  // trigger pt bin are taken for the entire processing. This allows for the calculation of e.g. efficiencies
  // within an event class that has a trigger (which may differ with respect to other cases, to be checked)

  // for map determining which trigger bins are present and which aren't
  std::vector<uint32_t> triggerPresenceMap;

  void processSelectEventWithTrigger(soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::PVMults> const& collisions, aod::TriggerTracks const& triggerTracks, TracksComplete const&, aod::BCsWithTimestamps const&)
  {
    // setup
    triggerPresenceMap.clear();
    triggerPresenceMap.resize(collisions.size(), 0);

    for (auto const& collision : collisions) {
      // ________________________________________________
      // Perform basic event selection
      if (!isSelectedEvents(collision, false)) {
        continue;
      }

      // do not forget to re-group ...
      auto slicedTriggerTracks = triggerTracks.sliceBy(collisionSliceTracks, collision.globalIndex());

      for (auto const& triggerTrack : slicedTriggerTracks) {
        auto track = triggerTrack.track_as<TracksComplete>();
        if (!isValidTrigger(track, triggerTrack.isLeading())) {
          continue;
        }
        auto binNumber = histos.get<TH1>(HIST("axes/hPtTriggerAxis"))->FindFixBin(track.pt()) - 1;
        SETBIT(triggerPresenceMap[collision.globalIndex()], binNumber);
      }
    }
  }

  void processSameEventHHadrons(soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::PVMults>::iterator const& collision, aod::AssocHadrons const& assocHadrons, aod::TriggerTracks const& triggerTracks, TracksComplete const&, aod::BCsWithTimestamps const&)
  {
    // Guard against the fatal "histogram not found" crash: the per-species
    // histograms this function fills are only booked in init() when
    // TESTBIT(doCorrelation, IndexHadron) is also set (see init(), ~line 831)
    // -- doCorrelation defaults to 0 (masterConfigurations.doCorrelationHadron
    // defaults false) while this PROCESS_SWITCH defaults true, so without this
    // guard the default config fills unbooked histograms and crashes.
    if (!TESTBIT(doCorrelation, IndexHadron)) {
      return;
    }

    BinningTypePP colBinning{{axesConfigurations.axisVtxZ, axesConfigurations.axisMult}, true}; // true is for 'ignore overflows' (true by default). Underflows and overflows will have bin -1.

    // ________________________________________________
    // skip if desired trigger not found
    if (triggerPresenceMap.size() > 0 && !TESTBIT(triggerPresenceMap[collision.globalIndex()], triggerSelection.triggerBinToSelect)) {
      return;
    }

    auto bc = collision.bc_as<aod::BCsWithTimestamps>();
    auto bField = getMagneticField(bc.timestamp());

    if (efficiencyFlags.applyEfficiencyCorrection) {
      initEfficiencyFromCCDB(bc);
    }

    // ________________________________________________
    // Perform basic event selection. fillHist=true only from the owning
    // species (see eventQAOwnerIndex in init()) so CollCutCounts/EventQA
    // aren't multi-counted when several same-event species run together.
    if (!isSelectedEvents(collision, eventQAOwnerIndex == IndexHadron)) {
      return;
    }
    // ________________________________________________
    if (eventQAOwnerIndex == IndexHadron && qaSwitches.doMixingQAandEventQA) {
      histos.fill(HIST("MixingQA/hSECollisionBins"), colBinning.getBin({collision.posZ(), collision.centFT0M()}));
    }

    // Do basic QA
    if (!doprocessSameEventHPhis && !doprocessSameEventHKstars && !doprocessSameEventHPions && !doprocessSameEventHKaons) {
      for (auto const& triggerTrack : triggerTracks) {
        auto track = triggerTrack.track_as<TracksComplete>();
        if (!isValidTrigger(track, triggerTrack.isLeading()))
          continue;
        histos.fill(HIST("hDCAzTriggerHadron"), track.dcaZ(), track.pt());
        histos.fill(HIST("hDCAxyTriggerHadron"), track.dcaXY(), track.pt());
        float efficiency = 1.0f;
        if (efficiencyFlags.applyEfficiencyCorrection) {
          efficiency = hEfficiencyTrigger->Interpolate(track.pt(), track.eta());
        }
        if (efficiency == 0) { // check for zero efficiency, do not apply if the case
          efficiency = 1;
        }
        float weight = efficiencyFlags.applyEfficiencyCorrection ? 1. / efficiency : 1.0f;
        histos.fill(HIST("hTriggerAllSelectedEtaVsPt"), track.pt(), track.eta(), collision.centFT0M());
        histos.fill(HIST("hTriggerPtResolution"), track.pt(), triggerTrack.mcOriginalPt());
        if (masterConfigurations.doTriggPhysicalPrimary && !triggerTrack.mcPhysicalPrimary())
          continue;
        histos.fill(HIST("hTriggerPrimaryEtaVsPt"), track.pt(), track.eta(), collision.centFT0M());
        histos.fill(HIST("hTrackEtaVsPtVsPhi"), track.pt(), track.eta(), track.phi(), weight);
      }
    }
    for (auto const& assocTrack : assocHadrons) {
      auto assoc = assocTrack.track_as<TracksComplete>();
      if (!isValidAssocHadron(assoc))
        continue;
      float efficiency = 1.0f;
      float purity = 1.0f;
      histos.fill(HIST("hDCAzAssociatedHadron"), assoc.dcaZ(), assoc.pt());
      histos.fill(HIST("hDCAxyAssociatedHadron"), assoc.dcaXY(), assoc.pt());
      if (efficiencyFlags.applyEfficiencyCorrection) {
        efficiency = hEfficiencyHadron->Interpolate(assoc.pt(), assoc.eta());
        if (efficiencyFlags.applyPurityHadron)
          purity = hPurityHadron->Interpolate(assoc.pt());
      }
      if (efficiency == 0) { // check for zero efficiency, do not apply if the case
        efficiency = 1;
      }
      float weight = efficiencyFlags.applyEfficiencyCorrection ? purity / efficiency : 1.0f;
      histos.fill(HIST("hAssocHadronsAllSelectedEtaVsPt"), assoc.pt(), assoc.eta(), collision.centFT0M(), weight);
      histos.fill(HIST("hAssocPtResolution"), assoc.pt(), assocTrack.mcOriginalPt());
      if (mcSelections.doAssocPhysicalPrimary && !assocTrack.mcPhysicalPrimary())
        continue;
      histos.fill(HIST("hAssocPrimaryEtaVsPt"), assoc.pt(), assoc.eta(), collision.centFT0M());
      histos.fill(HIST("hAsssocTrackEtaVsPtVsPhi"), assoc.pt(), assoc.eta(), assoc.phi(), weight);
    }

    // ________________________________________________
    // Do hadron - hadron correlations
    if (masterConfigurations.doFullCorrelationStudy)
      fillCorrelationsHadron<IndexHadron>(triggerTracks, assocHadrons, false, collision.posZ(), collision.centFT0M(), bField);
  }

  void processSameEventHPions(soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::PVMults>::iterator const& collision, soa::Join<aod::AssocHadrons, aod::AssocPID> const& associatedPions, soa::Join<aod::TriggerTracks, aod::TriggerTrackExtras> const& triggerTracks, TracksComplete const&, aod::BCsWithTimestamps const&)
  {
    // See the matching comment in processSameEventHHadrons: without this,
    // the default config (doCorrelationPion=false, this switch=true) fills
    // hPionEtaVsPtAllSelected etc. before they're booked -> fatal.
    if (!TESTBIT(doCorrelation, IndexPion)) {
      return;
    }

    BinningTypePP colBinning{{axesConfigurations.axisVtxZ, axesConfigurations.axisMult}, true};
    // ________________________________________________
    // skip if desired trigger not found
    if (triggerPresenceMap.size() > 0 && !TESTBIT(triggerPresenceMap[collision.globalIndex()], triggerSelection.triggerBinToSelect)) {
      return;
    }
    auto bc = collision.bc_as<aod::BCsWithTimestamps>();
    auto bField = getMagneticField(bc.timestamp());

    if (efficiencyFlags.applyEfficiencyCorrection) {
      initEfficiencyFromCCDB(bc);
    }

    // ________________________________________________
    // Perform basic event selection. See the matching comment in
    // processSameEventHHadrons for fillHist/eventQAOwnerIndex.
    if (!isSelectedEvents(collision, eventQAOwnerIndex == IndexPion)) {
      return;
    }
    // ________________________________________________
    if (eventQAOwnerIndex == IndexPion && qaSwitches.doMixingQAandEventQA) {
      histos.fill(HIST("MixingQA/hSECollisionBins"), colBinning.getBin({collision.posZ(), collision.centFT0M()}));
    }
    // Do basic QA
    for (auto const& pion : associatedPions) {
      auto pionTrack = pion.track_as<TracksComplete>();
      if (!isValidAssocHadron(pionTrack))
        continue;

      histos.fill(HIST("hPionEtaVsPtAllSelected"), pionTrack.pt(), pionTrack.eta(), collision.centFT0M());
      if (mcSelections.doAssocPhysicalPrimary && !pion.mcPhysicalPrimary())
        continue;
      if (masterConfigurations.doMCassociation && std::abs(pion.pdgCode()) != PdgCodes[IndexPion])
        continue;
      histos.fill(HIST("hPionEtaVsPt"), pionTrack.pt(), pionTrack.eta(), collision.centFT0M());
      if (pionTrack.sign() > 0)
        histos.fill(HIST("hPositivePionEtaVsPt"), pionTrack.pt(), pionTrack.eta(), collision.centFT0M());
      else
        histos.fill(HIST("hNegativePionEtaVsPt"), pionTrack.pt(), pionTrack.eta(), collision.centFT0M());
    }
    if (!doprocessSameEventHPhis && !doprocessSameEventHKstars) {
      for (auto const& triggerTrack : triggerTracks) {
        auto track = triggerTrack.track_as<TracksComplete>();
        if (!isValidTrigger(track, triggerTrack.isLeading()))
          continue;
        histos.fill(HIST("hTriggerAllSelectedEtaVsPt"), track.pt(), track.eta(), collision.centFT0M());
        histos.fill(HIST("hTriggerPtResolution"), track.pt(), triggerTrack.mcOriginalPt());
        if (masterConfigurations.doTriggPhysicalPrimary && !triggerTrack.mcPhysicalPrimary())
          continue;
        histos.fill(HIST("hTriggerPrimaryEtaVsPt"), track.pt(), track.eta(), collision.centFT0M());
        histos.fill(HIST("hTrackEtaVsPtVsPhi"), track.pt(), track.eta(), track.phi());
      }
    }

    // ________________________________________________
    // Do hadron - Pion correlations
    if (masterConfigurations.doFullCorrelationStudy)
      fillCorrelationsHadron<IndexPion>(triggerTracks, associatedPions, false, collision.posZ(), collision.centFT0M(), bField);
  }

  void processSameEventHKaons(soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::PVMults>::iterator const& collision, soa::Join<aod::AssocHadrons, aod::AssocPID> const& associatedKaons, soa::Join<aod::TriggerTracks, aod::TriggerTrackExtras> const& triggerTracks, TracksComplete const&, aod::BCsWithTimestamps const&)
  {
    // See the matching comment in processSameEventHHadrons: without this,
    // the default config (doCorrelationKaon=false, this switch=true) fills
    // hKaonEtaVsPtAllSelected etc. before they're booked -> fatal (this is
    // the exact FATAL reported: "hKaonEtaVsPtAllSelected" not found).
    if (!TESTBIT(doCorrelation, IndexKaon)) {
      return;
    }

    BinningTypePP colBinning{{axesConfigurations.axisVtxZ, axesConfigurations.axisMult}, true};
    // ________________________________________________
    // skip if desired trigger not found
    if (triggerPresenceMap.size() > 0 && !TESTBIT(triggerPresenceMap[collision.globalIndex()], triggerSelection.triggerBinToSelect)) {
      return;
    }
    auto bc = collision.bc_as<aod::BCsWithTimestamps>();
    auto bField = getMagneticField(bc.timestamp());

    if (efficiencyFlags.applyEfficiencyCorrection) {
      initEfficiencyFromCCDB(bc);
    }

    // ________________________________________________
    // Perform basic event selection. See the matching comment in
    // processSameEventHHadrons for fillHist/eventQAOwnerIndex.
    if (!isSelectedEvents(collision, eventQAOwnerIndex == IndexKaon)) {
      return;
    }
    // ________________________________________________
    if (eventQAOwnerIndex == IndexKaon && qaSwitches.doMixingQAandEventQA) {
      histos.fill(HIST("MixingQA/hSECollisionBins"), colBinning.getBin({collision.posZ(), collision.centFT0M()}));
    }
    // Do basic QA
    for (auto const& kaon : associatedKaons) {
      auto kaonTrack = kaon.track_as<TracksComplete>();
      if (!isValidAssocHadron(kaonTrack))
        continue;

      histos.fill(HIST("hKaonEtaVsPtAllSelected"), kaonTrack.pt(), kaonTrack.eta(), collision.centFT0M());
      if (mcSelections.doAssocPhysicalPrimary && !kaon.mcPhysicalPrimary())
        continue;
      if (masterConfigurations.doMCassociation && std::abs(kaon.pdgCode()) != PdgCodes[IndexKaon])
        continue;
      histos.fill(HIST("hKaonEtaVsPt"), kaonTrack.pt(), kaonTrack.eta(), collision.centFT0M());
      if (kaonTrack.sign() > 0)
        histos.fill(HIST("hPositiveKaonEtaVsPt"), kaonTrack.pt(), kaonTrack.eta(), collision.centFT0M());
      else
        histos.fill(HIST("hNegativeKaonEtaVsPt"), kaonTrack.pt(), kaonTrack.eta(), collision.centFT0M());
    }
    if (!doprocessSameEventHPhis && !doprocessSameEventHKstars && !doprocessSameEventHPions) {
      for (auto const& triggerTrack : triggerTracks) {
        auto track = triggerTrack.track_as<TracksComplete>();
        if (!isValidTrigger(track, triggerTrack.isLeading()))
          continue;
        histos.fill(HIST("hTriggerAllSelectedEtaVsPt"), track.pt(), track.eta(), collision.centFT0M());
        histos.fill(HIST("hTriggerPtResolution"), track.pt(), triggerTrack.mcOriginalPt());
        if (masterConfigurations.doTriggPhysicalPrimary && !triggerTrack.mcPhysicalPrimary())
          continue;
        histos.fill(HIST("hTriggerPrimaryEtaVsPt"), track.pt(), track.eta(), collision.centFT0M());
        histos.fill(HIST("hTrackEtaVsPtVsPhi"), track.pt(), track.eta(), track.phi());
      }
    }

    // ________________________________________________
    // Do hadron - Kaon correlations
    if (masterConfigurations.doFullCorrelationStudy)
      fillCorrelationsHadron<IndexKaon>(triggerTracks, associatedKaons, false, collision.posZ(), collision.centFT0M(), bField);
  }

  void processSameEventHPhis(soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::PVMults>::iterator const& collision, aod::AssocPhis const& associatedPhis, aod::TriggerTracks const& triggerTracks, TracksComplete const&, aod::BCsWithTimestamps const&)
  {
    // See the matching comment in processSameEventHHadrons: without this,
    // the default config (doCorrelationPhi=false, this switch=true) fills
    // sameEvent/Signal/Phi etc. before they're booked -> fatal.
    if (!TESTBIT(doCorrelation, IndexPhi)) {
      return;
    }

    BinningTypePP colBinning{{axesConfigurations.axisVtxZ, axesConfigurations.axisMult}, true};

    // Skip if desired trigger not found
    if (triggerPresenceMap.size() > 0 && !TESTBIT(triggerPresenceMap[collision.globalIndex()], triggerSelection.triggerBinToSelect)) {
      return;
    }

    auto bc = collision.bc_as<aod::BCsWithTimestamps>();
    auto bField = getMagneticField(bc.timestamp());

    if (efficiencyFlags.applyEfficiencyCorrection) {
      initEfficiencyFromCCDB(bc);
    }

    // See the matching comment in processSameEventHHadrons for
    // fillHist/eventQAOwnerIndex.
    if (!isSelectedEvents(collision, eventQAOwnerIndex == IndexPhi)) {
      return;
    }

    if (eventQAOwnerIndex == IndexPhi && qaSwitches.doMixingQAandEventQA) {
      histos.fill(HIST("MixingQA/hSECollisionBins"), colBinning.getBin({collision.posZ(), collision.centFT0M()}));
    }

    // -----------------------------
    // Trigger QA
    // -----------------------------
    for (auto const& triggerTrack : triggerTracks) {
      auto track = triggerTrack.track_as<TracksComplete>();

      if (!isValidTrigger(track, triggerTrack.isLeading())) {
        continue;
      }

      histos.fill(HIST("hTriggerAllSelectedEtaVsPt"), track.pt(), track.eta(), collision.centFT0M());

      histos.fill(HIST("hTriggerPtResolution"), track.pt(), triggerTrack.mcOriginalPt());

      if (masterConfigurations.doTriggPhysicalPrimary && !triggerTrack.mcPhysicalPrimary()) {
        continue;
      }

      histos.fill(HIST("hTriggerPrimaryEtaVsPt"), track.pt(), track.eta(), collision.centFT0M());

      histos.fill(HIST("hTrackEtaVsPtVsPhi"), track.pt(), track.eta(), track.phi());
    }

    // Same-event invariant-mass cross-check: raw per-candidate mass, read
    // straight off the already-computed Mass column -- no kinematics
    // recomputed here. See the matching comment at hPhiMixedEventInvMass's
    // booking in init() for why this is the mixed-event counterpart.
    for (auto const& cand : associatedPhis) {
      histos.fill(HIST("hPhiInvMass"), cand.mass(), cand.pt(), collision.centFT0M());
    }

    // -----------------------------
    // h-phi correlation
    // -----------------------------
    // Guarded by doFullCorrelationStudy to match how sameEvent/Signal/Phi is
    // booked in init() (~line 753) -- this call used to be unconditional,
    // which would fill that THnF even when doFullCorrelationStudy=false (and
    // it was therefore never booked).
    if (masterConfigurations.doFullCorrelationStudy) {
      fillCorrelationsPhi(triggerTracks, associatedPhis, false, false, collision.posZ(), collision.centFT0M(), bField);
    }
  }

  void processSameEventHKstars(soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::PVMults>::iterator const& collision, aod::AssocKstars const& associatedKstars, aod::TriggerTracks const& triggerTracks, TracksComplete const&, aod::BCsWithTimestamps const&)
  {
    // See the matching comment in processSameEventHHadrons: without this,
    // the default config (doCorrelationKstar=false, this switch=true) fills
    // sameEvent/Signal/Kstar0 etc. before they're booked -> fatal.
    if (!TESTBIT(doCorrelation, IndexKstar)) {
      return;
    }

    BinningTypePP colBinning{{axesConfigurations.axisVtxZ, axesConfigurations.axisMult}, true};

    // Skip if desired trigger not found
    if (triggerPresenceMap.size() > 0 && !TESTBIT(triggerPresenceMap[collision.globalIndex()], triggerSelection.triggerBinToSelect)) {
      return;
    }

    auto bc = collision.bc_as<aod::BCsWithTimestamps>();
    auto bField = getMagneticField(bc.timestamp());

    if (efficiencyFlags.applyEfficiencyCorrection) {
      initEfficiencyFromCCDB(bc);
    }

    // See the matching comment in processSameEventHHadrons for
    // fillHist/eventQAOwnerIndex.
    if (!isSelectedEvents(collision, eventQAOwnerIndex == IndexKstar)) {
      return;
    }

    if (eventQAOwnerIndex == IndexKstar && qaSwitches.doMixingQAandEventQA) {
      histos.fill(HIST("MixingQA/hSECollisionBins"), colBinning.getBin({collision.posZ(), collision.centFT0M()}));
    }

    // -----------------------------
    // K*0 efficiency numerator (MC): truth-matched reconstructed K*0 / anti-K*0, |y| < ySel, filled
    // after the same event selection as the correlations, in the same format as kstar0analysis
    // (Result/MC/h3k892Recoinvmass: mult, pT, mass). Denominator: Result/MC/Genk892pt (processMCGenerated).
    // -----------------------------
    if (masterConfigurations.doMCassociation) {
      for (auto const& cand : associatedKstars) {
        if (!cand.mcTrueKstar())
          continue;
        if (mcSelections.doAssocPhysicalPrimary && !cand.mcPhysicalPrimary())
          continue;
        if (std::abs(cand.rapidity()) >= phaseSpaceSelections.ySel)
          continue;
        if (cand.kstarType() == aod::assocKstars::KstarTypeKstar0) {
          histos.fill(HIST("Result/MC/h3k892Recoinvmass"), collision.centFT0M(), cand.pt(), cand.mass());
        } else if (cand.kstarType() == aod::assocKstars::KstarTypeKstar0Bar) {
          histos.fill(HIST("Result/MC/h3antik892Recoinvmass"), collision.centFT0M(), cand.pt(), cand.mass());
        }
      }
    }

    // -----------------------------
    // Trigger QA
    // -----------------------------
    for (auto const& triggerTrack : triggerTracks) {
      auto track = triggerTrack.track_as<TracksComplete>();

      if (!isValidTrigger(track, triggerTrack.isLeading())) {
        continue;
      }

      histos.fill(HIST("hTriggerAllSelectedEtaVsPt"), track.pt(), track.eta(), collision.centFT0M());

      histos.fill(HIST("hTriggerPtResolution"), track.pt(), triggerTrack.mcOriginalPt());

      if (masterConfigurations.doTriggPhysicalPrimary && !triggerTrack.mcPhysicalPrimary()) {
        continue;
      }

      histos.fill(HIST("hTriggerPrimaryEtaVsPt"), track.pt(), track.eta(), collision.centFT0M());

      histos.fill(HIST("hTrackEtaVsPtVsPhi"), track.pt(), track.eta(), track.phi());
    }

    // Same-event invariant-mass cross-check -- see the matching comment in
    // processSameEventHPhis.
    for (auto const& cand : associatedKstars) {
      fillKstarMassSpectra(cand, collision.centFT0M(), false);
    }

    // -----------------------------
    // h-K*0 correlation
    // -----------------------------
    // Guarded by doFullCorrelationStudy for the same reason as the Phi call
    // above -- matches how sameEvent/Signal/Kstar0 is booked in init().
    if (masterConfigurations.doFullCorrelationStudy) {
      fillCorrelationsKstar(triggerTracks, associatedKstars, false, false, collision.posZ(), collision.centFT0M(), bField);
    }
  }

  void
    processMixedEventHHadrons(soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::PVMults> const& collisions, aod::AssocHadrons const& assocHadrons, aod::TriggerTracks const& triggerTracks, TracksComplete const&, aod::BCsWithTimestamps const&)
  {
    // See the matching comment in processSameEventHHadrons -- mixedEvent/Signal/Hadron
    // is booked only when TESTBIT(doCorrelation, IndexHadron) is set.
    if (!TESTBIT(doCorrelation, IndexHadron)) {
      return;
    }
    BinningTypePP colBinning{{axesConfigurations.axisVtxZ, axesConfigurations.axisMult}, true};
    for (auto const& [collision1, collision2] : soa::selfCombinations(colBinning, masterConfigurations.mixingParameter, -1, collisions, collisions)) {
      auto bc = collision1.bc_as<aod::BCsWithTimestamps>();
      auto bField = getMagneticField(bc.timestamp());
      // ________________________________________________
      if (efficiencyFlags.applyEfficiencyCorrection) {
        initEfficiencyFromCCDB(bc);
      }
      // ________________________________________________
      // skip if desired trigger not found
      if (triggerPresenceMap.size() > 0 && (!TESTBIT(triggerPresenceMap[collision1.globalIndex()], triggerSelection.triggerBinToSelect) || !TESTBIT(triggerPresenceMap[collision2.globalIndex()], triggerSelection.triggerBinToSelect))) {
        return;
      }

      // ________________________________________________
      // Perform basic event selection on both collisions
      if (!isSelectedEvents(collision1, false) || !isSelectedEvents(collision2, false)) {
        continue;
      }
      if (collision1.centFT0M() > axisRanges[5][1] || collision1.centFT0M() < axisRanges[5][0])
        continue;
      if (collision2.centFT0M() > axisRanges[5][1] || collision2.centFT0M() < axisRanges[5][0])
        continue;
      if (qaSwitches.doMixingQAandEventQA) {
        if (collision1.globalIndex() == collision2.globalIndex()) {
          histos.fill(HIST("MixingQA/hMixingQA"), 0.0f); // same-collision pair counting
        }
        histos.fill(HIST("MixingQA/hMEpvz1"), collision1.posZ());
        histos.fill(HIST("MixingQA/hMEpvz2"), collision2.posZ());
        histos.fill(HIST("MixingQA/hMECollisionBins"), colBinning.getBin({collision1.posZ(), collision1.centFT0M()}));
      }
      // ________________________________________________
      // Do slicing
      auto slicedTriggerTracks = triggerTracks.sliceBy(collisionSliceTracks, collision1.globalIndex());
      auto slicedAssocHadrons = assocHadrons.sliceBy(collisionSliceHadrons, collision2.globalIndex());
      // ________________________________________________
      // Do hadron - hadron correlations
      if (masterConfigurations.doFullCorrelationStudy)
        fillCorrelationsHadron<IndexHadron>(slicedTriggerTracks, slicedAssocHadrons, true, collision1.posZ(), collision1.centFT0M(), bField);
    }
  }

  void processMixedEventHPions(soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::PVMults> const& collisions, soa::Join<aod::AssocHadrons, aod::AssocPID> const& assocPions, soa::Join<aod::TriggerTracks, aod::TriggerTrackExtras> const& triggerTracks, TracksComplete const&, aod::BCsWithTimestamps const&)
  {
    // See the matching comment in processSameEventHHadrons -- mixedEvent/Signal/Pion
    // is booked only when TESTBIT(doCorrelation, IndexPion) is set.
    if (!TESTBIT(doCorrelation, IndexPion)) {
      return;
    }
    BinningTypePP colBinning{{axesConfigurations.axisVtxZ, axesConfigurations.axisMult}, true};
    for (auto const& [collision1, collision2] : soa::selfCombinations(colBinning, masterConfigurations.mixingParameter, -1, collisions, collisions)) {
      auto bc = collision1.bc_as<aod::BCsWithTimestamps>();
      auto bField = getMagneticField(bc.timestamp());
      // ________________________________________________
      if (efficiencyFlags.applyEfficiencyCorrection) {
        initEfficiencyFromCCDB(bc);
      }
      // ________________________________________________
      // skip if desired trigger not found
      if (triggerPresenceMap.size() > 0 && (!TESTBIT(triggerPresenceMap[collision1.globalIndex()], triggerSelection.triggerBinToSelect) || !TESTBIT(triggerPresenceMap[collision2.globalIndex()], triggerSelection.triggerBinToSelect))) {
        continue;
      }

      // ________________________________________________
      // Perform basic event selection on both collisions
      if (!isSelectedEvents(collision1, false) || !isSelectedEvents(collision2, false)) {
        continue;
      }
      if (collision1.centFT0M() > axisRanges[5][1] || collision1.centFT0M() < axisRanges[5][0])
        continue;
      if (collision2.centFT0M() > axisRanges[5][1] || collision2.centFT0M() < axisRanges[5][0])
        continue;
      if (qaSwitches.doMixingQAandEventQA) {
        if (collision1.globalIndex() == collision2.globalIndex()) {
          histos.fill(HIST("MixingQA/hMixingQA"), 0.0f); // same-collision pair counting
        }
        histos.fill(HIST("MixingQA/hMEpvz1"), collision1.posZ());
        histos.fill(HIST("MixingQA/hMEpvz2"), collision2.posZ());
        histos.fill(HIST("MixingQA/hMECollisionBins"), colBinning.getBin({collision1.posZ(), collision1.centFT0M()}));
      }
      // ________________________________________________
      // Do slicing
      auto slicedTriggerTracks = triggerTracks.sliceBy(collisionSliceTracks, collision1.globalIndex());
      auto slicedAssocPions = assocPions.sliceBy(collisionSliceHadrons, collision2.globalIndex());
      // ________________________________________________
      // Do hadron - phi correlations
      if (masterConfigurations.doFullCorrelationStudy)
        fillCorrelationsHadron<IndexPion>(slicedTriggerTracks, slicedAssocPions, true, collision1.posZ(), collision1.centFT0M(), bField);
    }
  }

  void processMixedEventHKaons(soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::PVMults> const& collisions, soa::Join<aod::AssocHadrons, aod::AssocPID> const& assocKaons, soa::Join<aod::TriggerTracks, aod::TriggerTrackExtras> const& triggerTracks, TracksComplete const&, aod::BCsWithTimestamps const&)
  {
    // See the matching comment in processSameEventHHadrons -- mixedEvent/Signal/Kaon
    // is booked only when TESTBIT(doCorrelation, IndexKaon) is set.
    if (!TESTBIT(doCorrelation, IndexKaon)) {
      return;
    }
    BinningTypePP colBinning{{axesConfigurations.axisVtxZ, axesConfigurations.axisMult}, true};
    for (auto const& [collision1, collision2] : soa::selfCombinations(colBinning, masterConfigurations.mixingParameter, -1, collisions, collisions)) {
      auto bc = collision1.bc_as<aod::BCsWithTimestamps>();
      auto bField = getMagneticField(bc.timestamp());
      // ________________________________________________
      if (efficiencyFlags.applyEfficiencyCorrection) {
        initEfficiencyFromCCDB(bc);
      }
      // ________________________________________________
      // skip if desired trigger not found
      if (triggerPresenceMap.size() > 0 && (!TESTBIT(triggerPresenceMap[collision1.globalIndex()], triggerSelection.triggerBinToSelect) || !TESTBIT(triggerPresenceMap[collision2.globalIndex()], triggerSelection.triggerBinToSelect))) {
        continue;
      }

      // ________________________________________________
      // Perform basic event selection on both collisions
      if (!isSelectedEvents(collision1, false) || !isSelectedEvents(collision2, false)) {
        continue;
      }
      if (collision1.centFT0M() > axisRanges[5][1] || collision1.centFT0M() < axisRanges[5][0])
        continue;
      if (collision2.centFT0M() > axisRanges[5][1] || collision2.centFT0M() < axisRanges[5][0])
        continue;
      if (qaSwitches.doMixingQAandEventQA) {
        if (collision1.globalIndex() == collision2.globalIndex()) {
          histos.fill(HIST("MixingQA/hMixingQA"), 0.0f); // same-collision pair counting
        }
        histos.fill(HIST("MixingQA/hMEpvz1"), collision1.posZ());
        histos.fill(HIST("MixingQA/hMEpvz2"), collision2.posZ());
        histos.fill(HIST("MixingQA/hMECollisionBins"), colBinning.getBin({collision1.posZ(), collision1.centFT0M()}));
      }
      // ________________________________________________
      // Do slicing
      auto slicedTriggerTracks = triggerTracks.sliceBy(collisionSliceTracks, collision1.globalIndex());
      auto slicedAssocKaons = assocKaons.sliceBy(collisionSliceHadrons, collision2.globalIndex());
      // ________________________________________________
      // Do hadron - Kaon correlations
      if (masterConfigurations.doFullCorrelationStudy)
        fillCorrelationsHadron<IndexKaon>(slicedTriggerTracks, slicedAssocKaons, true, collision1.posZ(), collision1.centFT0M(), bField);
    }
  }

  void processMixedEventHPhis(soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::PVMults> const& collisions, aod::AssocPhis const& assocPhis, aod::TriggerTracks const& triggerTracks, TracksComplete const&, aod::BCsWithTimestamps const&)
  {
    // See the matching comment in processSameEventHHadrons -- mixedEvent/Signal/Phi
    // is booked only when TESTBIT(doCorrelation, IndexPhi) is set.
    if (!TESTBIT(doCorrelation, IndexPhi)) {
      return;
    }
    BinningTypePP colBinning{{axesConfigurations.axisVtxZ, axesConfigurations.axisMult}, true};

    for (auto const& [collision1, collision2] : soa::selfCombinations(colBinning, masterConfigurations.mixingParameter, -1, collisions, collisions)) {

      auto bc = collision1.bc_as<aod::BCsWithTimestamps>();
      auto bField = getMagneticField(bc.timestamp());

      if (efficiencyFlags.applyEfficiencyCorrection) {
        initEfficiencyFromCCDB(bc);
      }

      if (triggerPresenceMap.size() > 0 && (!TESTBIT(triggerPresenceMap[collision1.globalIndex()], triggerSelection.triggerBinToSelect) || !TESTBIT(triggerPresenceMap[collision2.globalIndex()], triggerSelection.triggerBinToSelect))) {
        continue;
      }

      if (!isSelectedEvents(collision1, false) || !isSelectedEvents(collision2, false)) {
        continue;
      }

      if (collision1.centFT0M() > axisRanges[5][1] || collision1.centFT0M() < axisRanges[5][0]) {
        continue;
      }

      if (collision2.centFT0M() > axisRanges[5][1] || collision2.centFT0M() < axisRanges[5][0]) {
        continue;
      }

      if (qaSwitches.doMixingQAandEventQA) {
        histos.fill(HIST("MixingQA/hMEpvz1"), collision1.posZ());
        histos.fill(HIST("MixingQA/hMEpvz2"), collision2.posZ());
        histos.fill(HIST("MixingQA/hMECollisionBins"), colBinning.getBin({collision1.posZ(), collision1.centFT0M()}));
      }

      auto slicedTriggerTracks = triggerTracks.sliceBy(collisionSliceTracks, collision1.globalIndex());

      auto slicedAssocPhis = assocPhis.sliceBy(collisionSlicePhis, collision2.globalIndex());

      // Mixed-event invariant-mass cross-check: reuses the Mass/Rapidity
      // columns already stored by the filter task (no kinematics
      // recomputed here) and this same mixing pool, so it's directly
      // comparable to the same-event mass QA and to the real ME background.
      for (auto const& cand : slicedAssocPhis) {
        histos.fill(HIST("hPhiMixedEventInvMass"), cand.mass(), cand.pt(), collision1.centFT0M());
      }

      if (masterConfigurations.doFullCorrelationStudy) {
        // Use the per-collision slices computed above, not the full unsliced
        // triggerTracks/assocPhis tables -- passing the whole dataframe here
        // would mix every trigger with every candidate in the TF regardless
        // of which two collisions are actually being paired.
        fillCorrelationsPhi(slicedTriggerTracks, slicedAssocPhis, true, false, collision1.posZ(), collision1.centFT0M(), bField);
      }
    }
  }

  void processMixedEventHKstars(soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::PVMults> const& collisions, aod::AssocKstars const& assocKstars, aod::TriggerTracks const& triggerTracks, TracksComplete const&, aod::BCsWithTimestamps const&)
  {
    // See the matching comment in processSameEventHHadrons -- mixedEvent/Signal/Kstar0
    // is booked only when TESTBIT(doCorrelation, IndexKstar) is set.
    if (!TESTBIT(doCorrelation, IndexKstar)) {
      return;
    }
    BinningTypePP colBinning{{axesConfigurations.axisVtxZ, axesConfigurations.axisMult}, true};

    for (auto const& [collision1, collision2] : soa::selfCombinations(colBinning, masterConfigurations.mixingParameter, -1, collisions, collisions)) {

      auto bc = collision1.bc_as<aod::BCsWithTimestamps>();
      auto bField = getMagneticField(bc.timestamp());

      if (efficiencyFlags.applyEfficiencyCorrection) {
        initEfficiencyFromCCDB(bc);
      }

      if (triggerPresenceMap.size() > 0 && (!TESTBIT(triggerPresenceMap[collision1.globalIndex()], triggerSelection.triggerBinToSelect) || !TESTBIT(triggerPresenceMap[collision2.globalIndex()], triggerSelection.triggerBinToSelect))) {
        continue;
      }

      if (!isSelectedEvents(collision1, false) || !isSelectedEvents(collision2, false)) {
        continue;
      }

      if (collision1.centFT0M() > axisRanges[5][1] || collision1.centFT0M() < axisRanges[5][0]) {
        continue;
      }

      if (collision2.centFT0M() > axisRanges[5][1] || collision2.centFT0M() < axisRanges[5][0]) {
        continue;
      }

      if (qaSwitches.doMixingQAandEventQA) {
        histos.fill(HIST("MixingQA/hMEpvz1"), collision1.posZ());
        histos.fill(HIST("MixingQA/hMEpvz2"), collision2.posZ());
        histos.fill(HIST("MixingQA/hMECollisionBins"), colBinning.getBin({collision1.posZ(), collision1.centFT0M()}));
      }

      auto slicedTriggerTracks = triggerTracks.sliceBy(collisionSliceTracks, collision1.globalIndex());

      auto slicedAssocKstars = assocKstars.sliceBy(collisionSliceKstars, collision2.globalIndex());

      // Mixed-event invariant-mass cross-check -- see the matching comment
      // in processMixedEventHPhis.
      for (auto const& cand : slicedAssocKstars) {
        fillKstarMassSpectra(cand, collision1.centFT0M(), true);
      }

      if (masterConfigurations.doFullCorrelationStudy) {
        // Same reasoning as processMixedEventHPhis above -- use this collision
        // pair's own slices, not the full unsliced triggerTracks/assocKstars.
        fillCorrelationsKstar(slicedTriggerTracks, slicedAssocKstars, true, false, collision1.posZ(), collision1.centFT0M(), bField);
      }
    }
  }

  // Generated K*0 / anti-K*0 -> K pi decay-channel check, used for the generated
  // (efficiency denominator) K*0 in processMCGenerated. PYTHIA also decays
  // K*0 -> K0 pi0 (1/3), which the reconstruction cannot see.
  template <typename McPartType>
  bool isGeneratedKstarToKPi(McPartType const& mcParticle)
  {
    if (!requireKstarDecayToKPi)
      return true;
    int nKaon = 0;
    int nPion = 0;
    int nOther = 0;
    int kaonPdg = 0;
    int pionPdg = 0;
    for (auto const& daughter : mcParticle.template daughters_as<aod::McParticles>()) {
      const int pdg = daughter.pdgCode();
      if (std::abs(pdg) == PDG_t::kKPlus) {
        ++nKaon;
        kaonPdg = pdg;
      } else if (std::abs(pdg) == PDG_t::kPiPlus) {
        ++nPion;
        pionPdg = pdg;
      } else {
        ++nOther;
      }
    }
    return nKaon == 1 && nPion == 1 && nOther == 0 && (kaonPdg * pionPdg < 0);
  }

  void processMCGenerated(aod::McCollision const& /*mcCollision*/, soa::SmallGroups<soa::Join<aod::McCollisionLabels, aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::CentFT0Cs, aod::PVMults>> const& collisions, aod::McParticles const& mcParticles)
  {
    histos.fill(HIST("hClosureTestEventCounter"), 2.5f);

    // Multiplicity of the best reconstructed collision (largest numContrib), used as the
    // multiplicity coordinate of the "Generated/" histograms (filled before event selection).
    // MC events without a reconstructed collision keep -1 (underflow bin).
    float genMultFT0M = -1.f;
    float genMultFT0C = -1.f;
    {
      int nContribsMax = -1;
      for (auto const& collision : collisions) {
        if (collision.numContrib() <= nContribsMax)
          continue;
        nContribsMax = collision.numContrib();
        genMultFT0M = collision.centFT0M();
        genMultFT0C = collision.centFT0C();
      }
    }

    //---------------------------------------------
    // Generated particles before event selection
    //---------------------------------------------

    for (auto const& mcParticle : mcParticles) {

      if (std::abs(mcParticle.eta()) > phaseSpaceSelections.etaSel)
        continue;

      float pt = mcParticle.pt();

      // trigger particles
      if (std::abs(mcParticle.pdgCode()) == PDG_t::kPiPlus || std::abs(mcParticle.pdgCode()) == PDG_t::kKPlus || std::abs(mcParticle.pdgCode()) == PDG_t::kProton || std::abs(mcParticle.pdgCode()) == PDG_t::kElectron || std::abs(mcParticle.pdgCode()) == PDG_t::kMuonMinus) {
        if (!masterConfigurations.doTriggPhysicalPrimary || mcParticle.isPhysicalPrimary()) {
          histos.fill(HIST("hGeneratedQAPtTrigger"), pt, 0.0f);
        }
      }

      // generated phi

      if (std::abs(mcParticle.pdgCode()) == Pdg::kPhi && masterConfigurations.doCorrelationPhi) {

        histos.fill(HIST("hGeneratedQAPtAssociatedPhi"), pt, 0.0f);
      }
    }

    for (auto const& mcParticle : mcParticles) {

      // phi
      if (std::abs(mcParticle.pdgCode()) == Pdg::kPhi && TESTBIT(doCorrelation, IndexPhi)) {
        if (efficiencyFlags.applyEffAsFunctionOfMultAndPhi) {
          histos.fill(HIST("Generated/hPhi"), mcParticle.pt(), mcParticle.eta(), mcParticle.phi(), genMultFT0C);
        } else {
          histos.fill(HIST("Generated/hPhi"), mcParticle.pt(), mcParticle.eta(), genMultFT0M);
        }
      }

      // generated K*0 / anti-K*0 (efficiency denominator before event selection):
      // same rapidity window as the filter's cfgCutRapidity (phaseSpaceSelections.ySel)
      if (TESTBIT(doCorrelation, IndexKstar) && std::abs(mcParticle.pdgCode()) == PdgCodes[IndexKstar] &&
          std::abs(mcParticle.y()) < phaseSpaceSelections.ySel && isGeneratedKstarToKPi(mcParticle) &&
          (!mcSelections.doAssocPhysicalPrimaryInGen || mcParticle.isPhysicalPrimary())) {
        if (efficiencyFlags.applyEffAsFunctionOfMultAndPhi) {
          histos.fill(HIST("Generated/hKstar0"), mcParticle.pt(), mcParticle.eta(), mcParticle.phi(), genMultFT0C);
        } else {
          histos.fill(HIST("Generated/hKstar0"), mcParticle.pt(), mcParticle.eta(), genMultFT0M);
        }
      }

      // Generated/hPion, hPositivePion, hNegativePion are booked only if the pion correlation is on
      if (!TESTBIT(doCorrelation, IndexPion))
        continue;
      if (mcSelections.doAssocPhysicalPrimaryInGen && !mcParticle.isPhysicalPrimary())
        continue;
      // NOTE: intentionally restricted to Pion only (IndexPion..IndexPion); Kstar0 is
      // not extended to processMCGenerated/ClosureTest/Prediction in this version.
      static_for<IndexPion, IndexPion>([&](auto i) {
        constexpr int Index = i.value;
        if (i == IndexPion && mcParticle.pdgCode() > Neutral) {
          histos.fill(HIST("Generated/hPositive") + HIST(Particlenames[Index]), mcParticle.pt(), mcParticle.eta(), genMultFT0M);
        } else if (i == IndexPion && mcParticle.pdgCode() < Neutral) {
          histos.fill(HIST("Generated/hNegative") + HIST(Particlenames[Index]), mcParticle.pt(), mcParticle.eta(), genMultFT0M);
        } else if (mcParticle.pdgCode() == PdgCodes[i]) {
          if (efficiencyFlags.applyEffAsFunctionOfMultAndPhi) {
            histos.fill(HIST("Generated/h") + HIST(Particlenames[Index]), mcParticle.pt(), mcParticle.eta(), mcParticle.phi(), genMultFT0C);
          } else {
            histos.fill(HIST("Generated/h") + HIST(Particlenames[Index]), mcParticle.pt(), mcParticle.eta(), genMultFT0M);
          }
        }
      });
    }

    //---------------------------------------------
    // Require reconstructed collision
    //---------------------------------------------

    if (collisions.size() < 1)
      return;

    int biggestNContribs = -1;
    float bestCollisionFT0Mpercentile = -1.f;
    float bestCollisionFT0Cpercentile = -1.f;
    bool isCollisionSelect = false;
    uint32_t bestCollisionTriggerPresenceMap = 0;

    for (auto const& collision : collisions) {

      if (collision.numContrib() <= biggestNContribs)
        continue;

      biggestNContribs = collision.numContrib();

      bestCollisionFT0Mpercentile = collision.centFT0M();
      bestCollisionFT0Cpercentile = collision.centFT0C();

      // isSelectedEvents() is the single event selection of this task
      // (data, MC-reco, closure and the generated-level denominators).
      isCollisionSelect = isSelectedEvents(collision, false);

      if (triggerPresenceMap.size() > 0)
        bestCollisionTriggerPresenceMap = triggerPresenceMap[collision.globalIndex()];
    }

    if (collisions.size() > 1) {
      for (auto const& mcParticle : mcParticles) {

        if (std::abs(mcParticle.y()) > phaseSpaceSelections.ySel)
          continue;
        if (TESTBIT(doCorrelation, IndexPhi) && std::abs(mcParticle.pdgCode()) == Pdg::kPhi) {
          histos.fill(HIST("GeneratedWithPV/hPhi") + HIST("_MidYVsMult_TwoPVsOrMore"), mcParticle.pt(), bestCollisionFT0Mpercentile);
        }

        if (TESTBIT(doCorrelation, IndexKstar) && std::abs(mcParticle.pdgCode()) == PdgCodes[IndexKstar] &&
            isGeneratedKstarToKPi(mcParticle) &&
            (!mcSelections.doAssocPhysicalPrimaryInGen || mcParticle.isPhysicalPrimary())) {
          histos.fill(HIST("GeneratedWithPV/hKstar0") + HIST("_MidYVsMult_TwoPVsOrMore"), mcParticle.pt(), bestCollisionFT0Mpercentile);
        }

        if (!TESTBIT(doCorrelation, IndexPion))
          continue;
        if (mcSelections.doAssocPhysicalPrimaryInGen && !mcParticle.isPhysicalPrimary())
          continue;

        // NOTE: Pion only, see note above; Kstar0 not extended here.
        static_for<IndexPion, IndexPion>([&](auto i) {
          constexpr int Index = i.value;

          if (std::abs(mcParticle.pdgCode()) == std::abs(PdgCodes[i]))
            histos.fill(HIST("GeneratedWithPV/h") + HIST(Particlenames[Index]) + HIST("_MidYVsMult_TwoPVsOrMore"), mcParticle.pt(), bestCollisionFT0Mpercentile);
        });
      }
    }

    //---------------------------------------------
    // Collision selection
    //---------------------------------------------

    if (triggerPresenceMap.size() > 0 && !TESTBIT(bestCollisionTriggerPresenceMap, triggerSelection.triggerBinToSelect))
      return;

    if (!isCollisionSelect)
      return;

    histos.fill(HIST("hClosureTestEventCounter"), 3.5f);

    //---------------------------------------------
    // Generated particles after event selection
    //---------------------------------------------

    for (auto const& mcParticle : mcParticles) {

      if (std::abs(mcParticle.eta()) > phaseSpaceSelections.etaSel)
        continue;

      float pt = mcParticle.pt();

      // trigger QA

      if (std::abs(mcParticle.pdgCode()) == PDG_t::kPiPlus || std::abs(mcParticle.pdgCode()) == PDG_t::kKPlus || std::abs(mcParticle.pdgCode()) == PDG_t::kProton || std::abs(mcParticle.pdgCode()) == PDG_t::kElectron || std::abs(mcParticle.pdgCode()) == PDG_t::kMuonMinus) {

        if (!masterConfigurations.doTriggPhysicalPrimary || mcParticle.isPhysicalPrimary()) {
          histos.fill(HIST("hGeneratedQAPtTrigger"), pt, 1.0f);
        }
      }

      // generated phi

      if (std::abs(mcParticle.pdgCode()) != Pdg::kPhi)
        continue;

      histos.fill(HIST("hGeneratedQAPtAssociatedPhi"), pt, 1.0f);
    }

    for (auto const& mcParticle : mcParticles) {

      double eta = mcParticle.eta();
      double pt = mcParticle.pt();

      // generated phi

      if (TESTBIT(doCorrelation, IndexPhi) && std::abs(mcParticle.pdgCode()) == Pdg::kPhi) {

        if (efficiencyFlags.applyEffAsFunctionOfMultAndPhi) {

          histos.fill(HIST("GeneratedWithPV/hPhi"), pt, mcParticle.eta(), mcParticle.phi(), bestCollisionFT0Cpercentile);

        } else {
          histos.fill(HIST("GeneratedWithPV/hPhi"), pt, mcParticle.eta(), bestCollisionFT0Mpercentile);
        }
        if (std::abs(mcParticle.y()) < phaseSpaceSelections.ySel)
          histos.fill(HIST("GeneratedWithPV/hPhi") + HIST("_MidYVsMult"), pt, bestCollisionFT0Mpercentile);
      }

      // generated K*0 / anti-K*0 in events with a reconstructed collision (efficiency denominator).
      // Multiplicity: FT0M percentile, the same estimator as the reconstructed K*0 (collision.centFT0M()).
      if (TESTBIT(doCorrelation, IndexKstar) && std::abs(mcParticle.pdgCode()) == PdgCodes[IndexKstar] &&
          isGeneratedKstarToKPi(mcParticle) &&
          (!mcSelections.doAssocPhysicalPrimaryInGen || mcParticle.isPhysicalPrimary())) {
        if (std::abs(mcParticle.y()) < phaseSpaceSelections.ySel) {
          if (efficiencyFlags.applyEffAsFunctionOfMultAndPhi) {
            histos.fill(HIST("GeneratedWithPV/hKstar0"), pt, mcParticle.eta(), mcParticle.phi(), bestCollisionFT0Mpercentile);
          } else {
            histos.fill(HIST("GeneratedWithPV/hKstar0"), pt, mcParticle.eta(), bestCollisionFT0Mpercentile);
          }
          histos.fill(HIST("GeneratedWithPV/hKstar0") + HIST("_MidYVsMult"), pt, bestCollisionFT0Mpercentile);
        }
      }

      // kstar0analysis-style generated K*0 (Result/MC/Genk892pt): |y| < ySel, K pi decay, pT vs mult
      if (TESTBIT(doCorrelation, IndexKstar) && std::abs(mcParticle.pdgCode()) == PdgCodes[IndexKstar] &&
          std::abs(mcParticle.y()) < phaseSpaceSelections.ySel && isGeneratedKstarToKPi(mcParticle) &&
          (!mcSelections.doAssocPhysicalPrimaryInGen || mcParticle.isPhysicalPrimary())) {
        if (mcParticle.pdgCode() > 0) {
          histos.fill(HIST("Result/MC/Genk892pt"), pt, bestCollisionFT0Mpercentile);
        } else {
          histos.fill(HIST("Result/MC/Genantik892pt"), pt, bestCollisionFT0Mpercentile);
        }
      }

      if (mcSelections.doAssocPhysicalPrimaryInGen && !mcParticle.isPhysicalPrimary()) {
        continue;
      }
      if (std::abs(mcParticle.pdgCode()) == PDG_t::kPiPlus || std::abs(mcParticle.pdgCode()) == PDG_t::kKPlus || std::abs(mcParticle.pdgCode()) == PDG_t::kProton || std::abs(mcParticle.pdgCode()) == PDG_t::kElectron || std::abs(mcParticle.pdgCode()) == PDG_t::kMuonMinus) {
        if (efficiencyFlags.applyEffAsFunctionOfMultAndPhi) {
          histos.fill(HIST("GeneratedWithPV/hTrigger"), pt, eta, mcParticle.phi(), bestCollisionFT0Cpercentile);
        } else {
          histos.fill(HIST("GeneratedWithPV/hTrigger"), pt, eta, bestCollisionFT0Mpercentile);
        }
        if (mcParticle.pdgCode() > 0)
          histos.fill(HIST("GeneratedWithPV/hPositiveTrigger"), pt, eta, bestCollisionFT0Mpercentile);
        else
          histos.fill(HIST("GeneratedWithPV/hNegativeTrigger"), pt, eta, bestCollisionFT0Mpercentile);
      }

      // NOTE: Pion only, see note above; Kstar0 not extended here.
      if (TESTBIT(doCorrelation, IndexPion)) {
        static_for<IndexPion, IndexPion>([&](auto i) {
          constexpr int Index = i.value;
          if (i == IndexPion && std::abs(mcParticle.pdgCode()) == std::abs(PdgCodes[i]) && mcParticle.pdgCode() > Neutral) {
            histos.fill(HIST("GeneratedWithPV/hPositive") + HIST(Particlenames[Index]), mcParticle.pt(), mcParticle.eta(), bestCollisionFT0Mpercentile);
          } else if (i == IndexPion && std::abs(mcParticle.pdgCode()) == std::abs(PdgCodes[i]) && mcParticle.pdgCode() < Neutral) {
            histos.fill(HIST("GeneratedWithPV/hNegative") + HIST(Particlenames[Index]), mcParticle.pt(), mcParticle.eta(), bestCollisionFT0Mpercentile);
          }

          if (std::abs(mcParticle.pdgCode()) == std::abs(PdgCodes[i])) {
            if (efficiencyFlags.applyEffAsFunctionOfMultAndPhi) {
              histos.fill(HIST("GeneratedWithPV/h") + HIST(Particlenames[Index]), pt, eta, mcParticle.phi(), bestCollisionFT0Cpercentile);
            } else {
              histos.fill(HIST("GeneratedWithPV/h") + HIST(Particlenames[Index]), pt, eta, bestCollisionFT0Mpercentile);
            }
            if (std::abs(mcParticle.y()) < phaseSpaceSelections.ySel)
              histos.fill(HIST("GeneratedWithPV/h") + HIST(Particlenames[Index]) + HIST("_MidYVsMult"), pt, bestCollisionFT0Mpercentile);
          }
        });
      }
    }
  }

  void processClosureTest(aod::McCollision const& /*mcCollision*/, soa::SmallGroups<soa::Join<aod::McCollisionLabels, aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::PVMults>> const& recCollisions, aod::McParticles const& mcParticles)
  {

    std::vector<uint32_t> triggerIndices;
    std::vector<std::vector<uint32_t>> associatedIndices;
    std::vector<uint32_t> assocHadronIndices;
    std::vector<uint32_t> piIndices;
    std::vector<uint32_t> phiIndices;
    std::vector<uint32_t> kstarIndices; // intentionally left unpopulated: Kstar0 is not
                                        // extended to this process function in this version

    for (auto const& mcParticle : mcParticles) {
      double geta = mcParticle.eta();
      if (std::abs(geta) > phaseSpaceSelections.etaSel) {
        continue;
      }
      double gpt = mcParticle.pt();
      if (std::abs(mcParticle.pdgCode()) == PDG_t::kPiPlus || std::abs(mcParticle.pdgCode()) == PDG_t::kKPlus || std::abs(mcParticle.pdgCode()) == PDG_t::kProton || std::abs(mcParticle.pdgCode()) == PDG_t::kElectron || std::abs(mcParticle.pdgCode()) == PDG_t::kMuonMinus) {
        if (!masterConfigurations.doTriggPhysicalPrimary || mcParticle.isPhysicalPrimary()) {
          histos.fill(HIST("hClosureQAPtTrigger"), gpt, 0.0f); // step 1: no event selection whatsoever
        }
      }

      if (std::abs(mcParticle.pdgCode()) == Pdg::kPhi && masterConfigurations.doCorrelationPhi) {
        histos.fill(HIST("hClosureQAPtAssociatedPhi"), gpt, 0.0f); // step 1: no event selection whatsoever
      }
    }

    histos.fill(HIST("hClosureTestEventCounter"), 0.5f);

    float bestCollisionFT0Mpercentile = -1.f;
    float bestCollisionVtxZ = 0.0f; // only used to fill the closure-test THns
    bool isCollisionSelect = false;
    int biggestNContribs = -1;
    uint32_t bestCollisionTriggerPresenceMap = 0;

    for (auto const& recCollision : recCollisions) {
      if (biggestNContribs < recCollision.numContrib()) {
        biggestNContribs = recCollision.numContrib();
        bestCollisionFT0Mpercentile = recCollision.centFT0M();
        bestCollisionVtxZ = recCollision.posZ();
        isCollisionSelect = isSelectedEvents(recCollision, false);
        if (triggerPresenceMap.size() > 0)
          bestCollisionTriggerPresenceMap = triggerPresenceMap[recCollision.globalIndex()];
      }
    }
    // ________________________________________________
    // skip if desired trigger not found
    if (triggerPresenceMap.size() > 0 && !TESTBIT(bestCollisionTriggerPresenceMap, triggerSelection.triggerBinToSelect)) {
      return;
    }

    if (masterConfigurations.doGenEventSelection) {
      if (!isCollisionSelect)
        return;
      if (bestCollisionFT0Mpercentile > axisRanges[5][1] || bestCollisionFT0Mpercentile < axisRanges[5][0]) {
        return;
      }
    }

    histos.fill(HIST("hClosureTestEventCounter"), 1.5f);

    for (auto const& mcParticle : mcParticles) {
      double geta = mcParticle.eta();
      if (std::abs(geta) > phaseSpaceSelections.etaSel) {
        continue;
      }
      double gpt = mcParticle.pt();
      if (std::abs(mcParticle.pdgCode()) == PDG_t::kPiPlus || std::abs(mcParticle.pdgCode()) == PDG_t::kKPlus || std::abs(mcParticle.pdgCode()) == PDG_t::kProton || std::abs(mcParticle.pdgCode()) == PDG_t::kElectron || std::abs(mcParticle.pdgCode()) == PDG_t::kMuonMinus) {
        if (!masterConfigurations.doTriggPhysicalPrimary || mcParticle.isPhysicalPrimary()) {
          histos.fill(HIST("hClosureQAPtTrigger"), gpt, 1.0f); // step 2: after event selection
        }
      }

      if (std::abs(mcParticle.pdgCode()) == Pdg::kPhi && masterConfigurations.doCorrelationPhi) {
        histos.fill(HIST("hClosureQAPtAssociatedPhi"), gpt, 1.0f); // step 2: after event selection
      }
    }

    int iteratorNum = -1;
    for (auto const& mcParticle : mcParticles) {
      iteratorNum = iteratorNum + 1;
      double geta = mcParticle.eta();
      double gpt = mcParticle.pt();
      double gphi = mcParticle.phi();
      if (std::abs(geta) > phaseSpaceSelections.etaSel) {
        continue;
      }
      if (std::abs(mcParticle.pdgCode()) == PDG_t::kPiPlus || std::abs(mcParticle.pdgCode()) == PDG_t::kKPlus || std::abs(mcParticle.pdgCode()) == PDG_t::kProton || std::abs(mcParticle.pdgCode()) == PDG_t::kElectron || std::abs(mcParticle.pdgCode()) == PDG_t::kMuonMinus) {
        if (!masterConfigurations.doTriggPhysicalPrimary || mcParticle.isPhysicalPrimary()) {
          triggerIndices.emplace_back(iteratorNum);
          histos.fill(HIST("ClosureTest/hTrigger"), gpt, geta, bestCollisionFT0Mpercentile);
        }
        if (masterConfigurations.doCorrelationHadron) {
          if (!mcSelections.doAssocPhysicalPrimary || mcParticle.isPhysicalPrimary()) {
            assocHadronIndices.emplace_back(iteratorNum);
            histos.fill(HIST("ClosureTest/hHadron"), gpt, geta, gphi);
          }
        }
      }
      if (!mcSelections.doAssocPhysicalPrimary || mcParticle.isPhysicalPrimary()) {
        if (std::abs(mcParticle.pdgCode()) == PDG_t::kPiPlus && masterConfigurations.doCorrelationPion) {
          piIndices.emplace_back(iteratorNum);
          histos.fill(HIST("ClosureTest/hPion"), gpt, geta, gphi);
        }
      }
      if (std::abs(mcParticle.pdgCode()) == Pdg::kPhi && masterConfigurations.doCorrelationPhi) {
        phiIndices.emplace_back(iteratorNum);
        histos.fill(HIST("ClosureTest/hPhi"), gpt, geta, gphi);
      }
    }

    associatedIndices.emplace_back(phiIndices);         // IndexPhi   = 0
    associatedIndices.emplace_back(kstarIndices);       // IndexKstar = 1 (always empty here)
    associatedIndices.emplace_back(piIndices);          // IndexPion  = 2
    associatedIndices.emplace_back(assocHadronIndices); // Hadron = 3

    for (std::size_t iTrigger = 0; iTrigger < triggerIndices.size(); iTrigger++) {
      auto triggerParticle = mcParticles.iteratorAt(triggerIndices[iTrigger]);
      // check range of trigger particle
      if (triggerParticle.pt() > axisRanges[3][1] || triggerParticle.pt() < axisRanges[3][0]) {
        continue;
      }
      double getatrigger = triggerParticle.eta();
      double gphitrigger = triggerParticle.phi();
      double pttrigger = triggerParticle.pt();

      auto mothers = triggerParticle.mothers_as<aod::McParticles>();
      auto globalIndex = (mothers.size() > 0) ? triggerParticle.mothers_first_as<aod::McParticles>().globalIndex() : -1;

      static_for<0, 3>([&](auto i) { // associated loop (Kstar0 slot is always empty, see above)
        constexpr int Index = i.value;
        for (std::size_t iassoc = 0; iassoc < associatedIndices[Index].size(); iassoc++) {
          auto assocParticle = mcParticles.iteratorAt(associatedIndices[Index][iassoc]);
          if (triggerIndices[iTrigger] != associatedIndices[Index][iassoc] && globalIndex != assocParticle.globalIndex()) { // avoid self
            double getaassoc = assocParticle.eta();
            double gphiassoc = assocParticle.phi();
            double ptassoc = assocParticle.pt();
            double deltaphi = computeDeltaPhi(gphitrigger, gphiassoc);
            double deltaeta = getatrigger - getaassoc;

            // skip if basic ranges not met
            if (deltaphi < axisRanges[0][0] || deltaphi > axisRanges[0][1])
              continue;
            if (deltaeta < axisRanges[1][0] || deltaeta > axisRanges[1][1])
              continue;
            if (ptassoc < axisRanges[2][0] || ptassoc > axisRanges[2][1])
              continue;
            if (TESTBIT(doCorrelation, i))
              histos.fill(HIST("ClosureTest/sameEvent/") + HIST(Particlenames[Index]), computeDeltaPhi(gphitrigger, gphiassoc), deltaeta, ptassoc, pttrigger, bestCollisionVtxZ, bestCollisionFT0Mpercentile);
          }
        }
      });
    }
  }

  void processMixedEventHPhisInBuffer(soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::PVMults> const& collisions, aod::TriggerTracks const& triggerTracks, aod::AssocPhis const& assocPhis, TracksComplete const&, aod::BCsWithTimestamps const&)
  {
    // See the matching comment in processSameEventHHadrons -- mixedEvent/Signal/Phi
    // is booked only when TESTBIT(doCorrelation, IndexPhi) is set.
    if (!TESTBIT(doCorrelation, IndexPhi)) {
      return;
    }
    for (auto const& collision : collisions) {

      auto bc = collision.bc_as<aod::BCsWithTimestamps>();
      auto dBz = getMagneticField(bc.timestamp());

      // Slice down to this collision's own triggers/candidates before
      // buffering into ValidCollision -- without this, every collision would
      // buffer the entire dataframe's triggers/candidates instead of just
      // its own, defeating the point of per-collision buffering.
      auto slicedTriggerTracks = triggerTracks.sliceBy(collisionSliceTracks, collision.globalIndex());
      auto slicedAssocPhis = assocPhis.sliceBy(collisionSlicePhis, collision.globalIndex());

      // Mixed-event invariant-mass cross-check -- see the matching comment
      // and fill in processMixedEventHPhis. This InBuffer variant used to
      // skip it entirely (it only ever called fillCorrelationsPhi below),
      // which left hPhiMixedEventInvMass empty whenever
      // processMixedEventHPhisInBuffer was the enabled mixing method instead
      // of processMixedEventHPhis.
      for (auto const& cand : slicedAssocPhis) {
        histos.fill(HIST("hPhiMixedEventInvMass"), cand.mass(), cand.pt(), collision.centFT0M());
      }

      // Guarded by doFullCorrelationStudy -- see the matching comment in
      // processSameEventHPhis; this call used to be unconditional.
      if (masterConfigurations.doFullCorrelationStudy) {
        fillCorrelationsPhi(slicedTriggerTracks, slicedAssocPhis, true, true, collision.posZ(), collision.centFT0M(), dBz);
      }
    }
  }

  void processMixedEventHKstarsInBuffer(soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::PVMults> const& collisions, aod::TriggerTracks const& triggerTracks, aod::AssocKstars const& assocKstars, TracksComplete const&, aod::BCsWithTimestamps const&)
  {
    // See the matching comment in processSameEventHHadrons -- mixedEvent/Signal/Kstar0
    // is booked only when TESTBIT(doCorrelation, IndexKstar) is set.
    if (!TESTBIT(doCorrelation, IndexKstar)) {
      return;
    }
    for (auto const& collision : collisions) {

      auto bc = collision.bc_as<aod::BCsWithTimestamps>();
      auto dBz = getMagneticField(bc.timestamp());

      auto slicedTriggerTracks = triggerTracks.sliceBy(collisionSliceTracks, collision.globalIndex());
      auto slicedAssocKstars = assocKstars.sliceBy(collisionSliceKstars, collision.globalIndex());

      // Mixed-event invariant-mass cross-check -- see the matching comment
      // and fill in processMixedEventHKstars. This InBuffer variant used to
      // skip it entirely (it only ever called fillCorrelationsKstar below),
      // which left hKstarMixedEventInvMass empty whenever
      // processMixedEventHKstarsInBuffer was the enabled mixing method
      // instead of processMixedEventHKstars.
      for (auto const& cand : slicedAssocKstars) {
        fillKstarMassSpectra(cand, collision.centFT0M(), true);
      }

      // Guarded by doFullCorrelationStudy -- see the matching comment above.
      if (masterConfigurations.doFullCorrelationStudy) {
        fillCorrelationsKstar(slicedTriggerTracks, slicedAssocKstars, true, true, collision.posZ(), collision.centFT0M(), dBz);
      }
    }
  }

  void processPrediction(soa::Join<aod::McCollisions, aod::McCentFT0Ms, aod::McCentFT0Cs, aod::McCentFT0As>::iterator const& mcCollision, aod::McParticles const& mcParticles)
  {
    std::vector<uint32_t> triggerIndices;
    std::vector<std::vector<uint32_t>> associatedIndices;
    std::vector<uint32_t> assocHadronIndices;
    std::vector<uint32_t> piIndices;
    std::vector<uint32_t> phiIndices;
    std::vector<uint32_t> kstarIndices; // intentionally left unpopulated: Kstar0 is not
                                        // extended to this process function in this version
    float centMultFT0M = -1;
    float centMultFT0A = -1;
    float centMultFT0C = -1;
    float multFT0M = -1;
    float multFT0A = -1;
    float multFT0C = -1;
    float multEta08 = -1;
    float multEta05 = -1;
    histos.fill(HIST("Prediction/hEventSelection"), 0.5);
    if (masterConfigurations.selectINELgtZERO && !o2::pwglf::isINELgt0mc(mcParticles, pdgDB)) {
      return;
    }
    histos.fill(HIST("Prediction/hEventSelection"), 1.5);
    if (std::abs(mcCollision.posZ()) > masterConfigurations.zVertexCut) {
      return;
    }
    histos.fill(HIST("Prediction/hEventSelection"), 2.5);
    if (masterConfigurations.useCentralityinPrediction) {
      centMultFT0M = mcCollision.centFT0M();
      centMultFT0A = mcCollision.centFT0A();
      centMultFT0C = mcCollision.centFT0C();
    } else {
      multFT0M = mCounter.countFT0A(mcParticles) + mCounter.countFT0C(mcParticles);
      multFT0A = mCounter.countFT0A(mcParticles);
      multFT0C = mCounter.countFT0C(mcParticles);
      multEta08 = mCounter.countEta08(mcParticles);
      multEta05 = mCounter.countEta05(mcParticles);
    }
    if (!masterConfigurations.useCentralityinPrediction) {
      if (masterConfigurations.doSeparateFT0Prediction) {
        histos.fill(HIST("Prediction/hFT0AvsNchEta08"), multFT0A, multEta08);
        histos.fill(HIST("Prediction/hFT0AvsNchEta05"), multFT0A, multEta05);
        histos.fill(HIST("Prediction/hFT0CvsNchEta08"), multFT0C, multEta08);
        histos.fill(HIST("Prediction/hFT0CvsNchEta05"), multFT0C, multEta05);
      }
      histos.fill(HIST("Prediction/hFT0MvsNchEta08"), multFT0M, multEta08);
      histos.fill(HIST("Prediction/hFT0MvsNchEta05"), multFT0M, multEta05);
    }
    int iteratorNum = -1;
    for (auto const& mcParticle : mcParticles) {
      iteratorNum = iteratorNum + 1;
      double geta = mcParticle.eta();
      double gpt = mcParticle.pt();
      double gphi = mcParticle.phi();
      if (std::abs(geta) > phaseSpaceSelections.etaSel) {
        continue;
      }
      if (std::abs(mcParticle.pdgCode()) == PDG_t::kPiPlus || std::abs(mcParticle.pdgCode()) == PDG_t::kKPlus || std::abs(mcParticle.pdgCode()) == PDG_t::kProton || std::abs(mcParticle.pdgCode()) == PDG_t::kElectron || std::abs(mcParticle.pdgCode()) == PDG_t::kMuonMinus) {
        if (!masterConfigurations.doTriggPhysicalPrimary || mcParticle.isPhysicalPrimary()) {
          triggerIndices.emplace_back(iteratorNum);
          if (masterConfigurations.useCentralityinPrediction) {
            if (masterConfigurations.doSeparateFT0Prediction) {
              histos.fill(HIST("Prediction/hTriggerFT0A"), gpt, geta, centMultFT0A);
              histos.fill(HIST("Prediction/hTriggerFT0C"), gpt, geta, centMultFT0C);
            }
            histos.fill(HIST("Prediction/hTrigger"), gpt, geta, centMultFT0M);
          } else {
            if (masterConfigurations.doSeparateFT0Prediction) {
              histos.fill(HIST("Prediction/hTriggerFT0A"), gpt, geta, multFT0A);
              histos.fill(HIST("Prediction/hTriggerFT0C"), gpt, geta, multFT0C);
            }
            histos.fill(HIST("Prediction/hTrigger"), gpt, geta, multFT0M);
          }
        }
        if (masterConfigurations.doCorrelationHadron) {
          if (!mcSelections.doAssocPhysicalPrimary || mcParticle.isPhysicalPrimary()) {
            assocHadronIndices.emplace_back(iteratorNum);
            histos.fill(HIST("Prediction/hHadron"), gpt, geta, gphi);
          }
        }
      }
      if (!mcSelections.doAssocPhysicalPrimary || mcParticle.isPhysicalPrimary()) {
        if (std::abs(mcParticle.pdgCode()) == PDG_t::kPiPlus && masterConfigurations.doCorrelationPion) {
          piIndices.emplace_back(iteratorNum);
          histos.fill(HIST("Prediction/hPion"), gpt, geta, gphi);
        }
      }
      if (std::abs(mcParticle.pdgCode()) == Pdg::kPhi && masterConfigurations.doCorrelationPhi) {
        phiIndices.emplace_back(iteratorNum);
        histos.fill(HIST("Prediction/hPhi"), gpt, geta, gphi);
      }
    }

    associatedIndices.emplace_back(phiIndices);         // IndexPhi   = 0
    associatedIndices.emplace_back(kstarIndices);       // IndexKstar = 1 (always empty here)
    associatedIndices.emplace_back(piIndices);          // IndexPion  = 2
    associatedIndices.emplace_back(assocHadronIndices); // Hadron = 3
    for (std::size_t iTrigger = 0; iTrigger < triggerIndices.size(); iTrigger++) {
      auto triggerParticle = mcParticles.iteratorAt(triggerIndices[iTrigger]);
      // check range of trigger particle
      if (triggerParticle.pt() > axisRanges[3][1] || triggerParticle.pt() < axisRanges[3][0]) {
        continue;
      }
      double getatrigger = triggerParticle.eta();
      double gphitrigger = triggerParticle.phi();
      double pttrigger = triggerParticle.pt();
      auto mothers = triggerParticle.mothers_as<aod::McParticles>();
      auto globalIndex = (mothers.size() > 0) ? triggerParticle.mothers_first_as<aod::McParticles>().globalIndex() : -1;
      static_for<0, 3>([&](auto i) { // associated loop (Kstar0 slot is always empty, see above)
        constexpr int Index = i.value;
        for (std::size_t iassoc = 0; iassoc < associatedIndices[Index].size(); iassoc++) {
          auto assocParticle = mcParticles.iteratorAt(associatedIndices[Index][iassoc]);
          if (triggerIndices[iTrigger] != associatedIndices[Index][iassoc] && globalIndex != assocParticle.globalIndex()) { // avoid self
            double getaassoc = assocParticle.eta();
            double gphiassoc = assocParticle.phi();
            double ptassoc = assocParticle.pt();
            double deltaphi = computeDeltaPhi(gphitrigger, gphiassoc);
            double deltaeta = getatrigger - getaassoc;

            // skip if basic ranges not met
            if (deltaphi < axisRanges[0][0] || deltaphi > axisRanges[0][1])
              continue;
            if (deltaeta < axisRanges[1][0] || deltaeta > axisRanges[1][1])
              continue;
            if (ptassoc < axisRanges[2][0] || ptassoc > axisRanges[2][1])
              continue;
            if (TESTBIT(doCorrelation, i)) {
              if (masterConfigurations.useCentralityinPrediction) {
                histos.fill(HIST("Prediction/sameEvent/") + HIST(Particlenames[Index]), computeDeltaPhi(gphitrigger, gphiassoc), deltaeta, ptassoc, pttrigger, mcCollision.posZ(), centMultFT0M);
                if (masterConfigurations.doSeparateFT0Prediction) {
                  histos.fill(HIST("Prediction/sameEventFT0A/") + HIST(Particlenames[Index]), computeDeltaPhi(gphitrigger, gphiassoc), deltaeta, ptassoc, pttrigger, mcCollision.posZ(), centMultFT0A);
                  histos.fill(HIST("Prediction/sameEventFT0C/") + HIST(Particlenames[Index]), computeDeltaPhi(gphitrigger, gphiassoc), deltaeta, ptassoc, pttrigger, mcCollision.posZ(), centMultFT0C);
                }
              } else {
                histos.fill(HIST("Prediction/sameEvent/") + HIST(Particlenames[Index]), computeDeltaPhi(gphitrigger, gphiassoc), deltaeta, ptassoc, pttrigger, mcCollision.posZ(), multFT0M);
                if (masterConfigurations.doSeparateFT0Prediction) {
                  histos.fill(HIST("Prediction/sameEventFT0A/") + HIST(Particlenames[Index]), computeDeltaPhi(gphitrigger, gphiassoc), deltaeta, ptassoc, pttrigger, mcCollision.posZ(), multFT0A);
                  histos.fill(HIST("Prediction/sameEventFT0C/") + HIST(Particlenames[Index]), computeDeltaPhi(gphitrigger, gphiassoc), deltaeta, ptassoc, pttrigger, mcCollision.posZ(), multFT0C);
                }
              }
            }
          }
        }
      });
    }
  }

  PROCESS_SWITCH(HResonanceCorrelation, processSelectEventWithTrigger, "Select events with trigger only", true);

  PROCESS_SWITCH(HResonanceCorrelation, processSameEventHPions, "Process same events, h-Pion", true);
  PROCESS_SWITCH(HResonanceCorrelation, processSameEventHKaons, "Process same events, h-Kaon", true);
  PROCESS_SWITCH(HResonanceCorrelation, processSameEventHHadrons, "Process same events, h-h", true);
  PROCESS_SWITCH(HResonanceCorrelation, processSameEventHPhis, "Process same events, h-phi", true);
  PROCESS_SWITCH(HResonanceCorrelation, processSameEventHKstars, "Process same events, h-K*0", true);

  PROCESS_SWITCH(HResonanceCorrelation, processMixedEventHPions, "Process mixed events, h-Pion", true);
  PROCESS_SWITCH(HResonanceCorrelation, processMixedEventHKaons, "Process mixed events, h-Kaon", true);
  PROCESS_SWITCH(HResonanceCorrelation, processMixedEventHHadrons, "Process mixed events, h-h", true);
  PROCESS_SWITCH(HResonanceCorrelation, processMixedEventHPhis, "Process mixed events, h-phi", true);
  PROCESS_SWITCH(HResonanceCorrelation, processMixedEventHPhisInBuffer, "Process mixed-event, h-phi using collision buffer", false);
  PROCESS_SWITCH(HResonanceCorrelation, processMixedEventHKstars, "Process mixed events, h-K*0", true);
  PROCESS_SWITCH(HResonanceCorrelation, processMixedEventHKstarsInBuffer, "Process mixed-event, h-K*0 using collision buffer", false);

  PROCESS_SWITCH(HResonanceCorrelation, processMCGenerated, "Process MC generated", false);
  PROCESS_SWITCH(HResonanceCorrelation, processClosureTest, "Process Closure Test", false);
  PROCESS_SWITCH(HResonanceCorrelation, processPrediction, "process model prediction", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<HResonanceCorrelation>(cfgc)};
}
