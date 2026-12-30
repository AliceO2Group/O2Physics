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

/// \file statPromptPhoton.cxx
/// \brief Statistical prompt-photon analysis. For every photon candidate the charged-particle
///        cone sum is filled versus energy; the same distribution is filled for the Sternheimer
///        decay-photon estimate from all charged particles in the tracking acceptance. No
///        isolation is applied: the prompt yield is extracted offline from the difference of the
///        normalised cone-sum shapes (see statPromptPhotonAnalysis.py). MC closure: the estimate
///        divided by all true prompt photons in the same acceptance, at particle level (GEN) and
///        detector level (REC). Event, track and cluster selections and the cluster/photon truth
///        tagging are identical to promptphotonQA.cxx.
/// \author Adrian Fereydon Nassirpour <adrian.fereydon.nassirpour@cern.ch>

#include "PWGJE/Core/JetDerivedDataUtilities.h"
#include "PWGJE/DataModel/JetReducedData.h"

#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include "CommonConstants/MathConstants.h"
#include "Framework/O2DatabasePDGPlugin.h"
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <TPDGCode.h>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>
using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

#include <TAxis.h>
#include <TH1.h>
#include <TH2.h>
#include <TVector2.h>

#include <algorithm>
#include <array>
#include <memory>
#include <stdexcept>

struct StatPromptPhoton {
  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject};
  Service<o2::framework::O2DatabasePDG> pdg{};

  // Shared counts, generator status codes and numerical validation bounds (as in promptphotonQA).
  static constexpr int NSamples = 2; // 0 = REC (MC), 1 = DATA
  static constexpr int NEventCuts = 7;
  static constexpr int NClusterCuts = 9;
  static constexpr int NTruthLabelStatuses = 4;
  static constexpr int HadronCodeLowerBound = 100;
  static constexpr int NucleusCodeLowerBound = 1000000000;
  static constexpr int FinalGeneratorStatusEnd = 81;
  static constexpr int HardProcessStatus = -23;
  // PYTHIA status classes of a prompt photon's top copy (as in gammaJetTreeProducer):
  // |status| < 40 hard or MPI scattering (direct), 40-89 ISR / FSR / remnant (fragmentation).
  static constexpr int MinShowerStatus = 40;
  static constexpr int PromptMaxStatus = 90;
  static constexpr int MaxCopyDepth = 64;
  static constexpr float MaxContributorFraction = 1.0001f;
  static constexpr double MaxContributorFractionSum = 1.001;
  static constexpr double MaxExtrapolationAbsEta = 10.;
  static constexpr double MinMatchingExtrapolationPhi = -10.;
  // jet-deriveddata-producer writes ptHard = 999 when it does not read HepMCXSections.
  static constexpr double PtHardPlaceholder = 998.;
  // Isospin: (pi+ + pi-)/2 approximates the pi0 yield.
  static constexpr double ChargedPionToPi0 = 0.5;

  // basic enum for cateogrization of prompt photons
  enum class Origin : int { Unclassified = 0,
                            Direct = 1,
                            Fragmentation = 2,
                            Decay = 3,
                            Excluded = 4,
                            Mixed = 5 };
  struct OriginalResult {
    Origin origin = Origin::Unclassified;
    bool leptonBranch = false;
    bool fromStatus = false; // classified by the top-copy status fallback (no hard-scattering endpoint)
    std::vector<int64_t> directHardIndices;
    std::vector<int64_t> fragmentationHardIndices;
  };

  // Configuration and framework filters. Names and defaults follow promptphotonQA.
  Configurable<double> cfgMaxDCArToPVcut{"cfgMaxDCArToPVcut", 0.5, "Track DCAr cut to PV Maximum"};
  Configurable<double> cfgMaxDCAzToPVcut{"cfgMaxDCAzToPVcut", 2.0, "Track DCAz cut to PV Maximum"};
  Configurable<bool> cfgPrimaryTrack{"cfgPrimaryTrack", true, "Primary track selection"};
  Configurable<bool> cfgConnectedToPV{"cfgConnectedToPV", true, "PV contributor track selection"};
  Configurable<bool> cfgGlobalWoDCATrack{"cfgGlobalWoDCATrack", true, "Global track selection without DCA"};
  Configurable<double> cfgnFindableTPCClusters{"cfgnFindableTPCClusters", 50, "nFindable TPC Clusters"};
  Configurable<double> cfgnTPCCrossedRows{"cfgnTPCCrossedRows", 70, "nCrossed TPC Rows"};
  Configurable<double> cfgnRowsOverFindable{"cfgnRowsOverFindable", 1.2, "Maximum TPC crossed rows / findable clusters (old selection)"};
  Configurable<double> cfgTpcChi2{"cfgTpcChi2", 4.0, "nTPC Chi2 per Cluster"};
  Configurable<double> cfgItsChi2{"cfgItsChi2", 36.0, "nITS Chi2 per Cluster"};
  Configurable<int> cfgClusterDefinition{"cfgClusterDefinition", 10, "cluster definition to be selected, e.g. 10=kV3Default, 0 = kV1Default"};
  Configurable<float> cfgMinTime{"cfgMinTime", -30., "Minimum cluster time for time cut"};
  Configurable<float> cfgMaxTime{"cfgMaxTime", +35., "Maximum cluster time for time cut"};
  Configurable<float> cfgMinClusterEnergy{"cfgMinClusterEnergy", 0.7f, "Minimal cluster energy"};
  Configurable<int> cfgMinNCells{"cfgMinNCells", 2, "Minimal amount of cells per cluster"};
  Configurable<int> cfgMaxNLM{"cfgMaxNLM", 2, "Maximal amount of local Maxima per cluster"};
  Configurable<bool> cfgExoticContribution{"cfgExoticContribution", false, "Exotic cluster in the data"};
  Configurable<double> cfgtrkMinPt{"cfgtrkMinPt", 0.15, "set track min pT"};
  Configurable<double> cfgtrkMaxEta{"cfgtrkMaxEta", 0.6, "set track max Eta"};
  Configurable<float> cfgVtxCut{"cfgVtxCut", 10.0, "V_z cut selection"};
  Configurable<float> cfgLowM02{"cfgLowM02", 0.1, "Lower-bound M02 cut"};
  Configurable<float> cfgHighM02{"cfgHighM02", 0.3, "Higher-bound M02 cut"};
  Configurable<float> cfgLowClusterE{"cfgLowClusterE", 0.5, "Higher-bound Cluster E cut"};
  Configurable<float> cfgHighClusterE{"cfgHighClusterE", 500, "Lower-bound Cluster E cut"};
  Configurable<bool> cfgEmcTrigger{"cfgEmcTrigger", true, "Require EMC readout for event"};
  Configurable<bool> cfgPtClusterCut{"cfgPtClusterCut", true, "Performs Pt-dependent cluster-track matching"};
  Configurable<std::string> cfgTrackFilter{"cfgTrackFilter", "globalTracks", "set track selections"};
  Configurable<bool> cfgJETracks{"cfgJETracks", false, "Use JE track-selection bits instead of original track quality cuts"};
  Configurable<bool> cfgUseEmcalResiduals{"cfgUseEmcalResiduals", false, "cluster-track residuals from JEMCTracks etaDiff/phiDiff (computed by the EMCal matcher w.r.t. the vertex-corrected cluster); false: extrapolated track eta/phi minus cluster eta/phi, as in promptphotonQA (track position measured from (0,0,0), cluster from the primary vertex)"};
  Configurable<bool> cfgReqRecPsRec{"cfgReqRecPsRec", true, "Apply EMCal/DCal fiducial acceptance to reconstructed clusters in both modes"};
  Configurable<float> cfgEMClowPSphi{"cfgEMClowPSphi", static_cast<float>(80.f * o2::constants::math::Deg2Rad), "lower limit of the EMC acceptance if Rec PS is required"};
  Configurable<float> cfgEMChighPSphi{"cfgEMChighPSphi", static_cast<float>(187.f * o2::constants::math::Deg2Rad), "higher limit of the EMC acceptance if Rec PS is required"};
  Configurable<float> cfgEMChighPSeta{"cfgEMChighPSeta", 0.7, "symmetric eta cut if Rec PS is required"};
  Configurable<float> cfgDClowPSphi{"cfgDClowPSphi", static_cast<float>(260.f * o2::constants::math::Deg2Rad), "lower limit of the DCal acceptance if Rec PS is required"};
  Configurable<float> cfgDChighPSphi{"cfgDChighPSphi", static_cast<float>(327.f * o2::constants::math::Deg2Rad), "higher limit of the DCal acceptance if Rec PS is required"};
  Configurable<float> cfgDCGapEndPhi{"cfgDCGapEndPhi", static_cast<float>(320. * o2::constants::math::Deg2Rad), "End of full-size DCal modules (rad)"};
  Configurable<float> cfgDCGapEta{"cfgDCGapEta", 0.22f, "Minimum |eta| in full-size DCal modules"};
  Configurable<std::string> cfgTriggerMasks{"cfgTriggerMasks", "", "possible JE Trigger masks: fJetChLowPt,fJetChHighPt,fTrackLowPt,fTrackHighPt,fJetD0ChLowPt,fJetD0ChHighPt,fJetLcChLowPt,fJetLcChHighPt,fEMCALReadout,fJetFullHighPt,fJetFullLowPt,fJetNeutralHighPt,fJetNeutralLowPt,fGammaVeryHighPtEMCAL,fGammaVeryHighPtDCAL,fGammaHighPtEMCAL,fGammaHighPtDCAL,fGammaLowPtEMCAL,fGammaLowPtDCAL,fGammaVeryLowPtEMCAL,fGammaVeryLowPtDCAL"};
  Configurable<float> cfgMinPromptFraction{"cfgMinPromptFraction", 0.5f, "Exclusive minimum single-contributor energy fraction for truth dominance; also used for prompt tagging"};
  Configurable<bool> cfgRecoverHighEOverSumPt{"cfgRecoverHighEOverSumPt", false, "Allow matched cluster with E/sumPt >= threshold to pass charged veto"};
  Configurable<float> cfgEOverSumPtMin{"cfgEOverSumPtMin", 1.7f, "E/sumPt threshold for optional recovery"};
  // Counterpart means any reconstructed collision carrying this MC label, before REC event cuts.
  Configurable<bool> cfgGenReqRec{"cfgGenReqRec", false, "Require a reconstructed counterpart for GEN events"};
  Configurable<bool> cfgGenVtxCut{"cfgGenVtxCut", true, "Apply |MC V_z| < cfgVtxCut to GEN events"};
  Configurable<bool> cfgRequireEventTrack{"cfgRequireEventTrack", false, "Require a selected track in both MC and data (old data-only cut)"};

  Configurable<float> cfgIsoRadius{"cfgIsoRadius", 0.4f, "Radius of the charged cone sum around candidates and Sternheimer parents"};
  Configurable<float> cfgIsoInnerRadius{"cfgIsoInnerRadius", 0.f, "Inner radius of the cone sum (0 = full cone; old task used 0.1)"};
  Configurable<bool> cfgIsoExcludeMatchedTracks{"cfgIsoExcludeMatchedTracks", false, "Exclude tracks matched to the candidate cluster from reconstructed cone sums"};

  // Sternheimer: a parent of pT x yields dN/dpT = 2/x photons on [0, x] (massless two-body decay).
  Configurable<float> cfgSternParentScale{"cfgSternParentScale", 0.5f, "Scale for the charged-hadron Sternheimer estimate (0.5 = isospin (h+ + h-)/2 -> pi0)"};
  Configurable<float> cfgSternMinParentPt{"cfgSternMinParentPt", 0.f, "Minimum Sternheimer parent pT (GeV/c)"};
  // Particle-level (GEN) closure, as in the PYTHIA-only macros: photons in |eta| < cfgtrkMaxEta over
  // full phi, cone particles out to |eta| < cfgGenConeMaxEta so every cone is complete.
  Configurable<float> cfgGenConeMaxEta{"cfgGenConeMaxEta", 1.0f, "GEN: |eta| range of charged particles entering the cone sum"};
  Configurable<bool> cfgGenCaloAcceptance{"cfgGenCaloAcceptance", false, "GEN: restrict true photons to the EMCal/DCal phi acceptance (default: full phi)"};
  // MC only: a cluster is attached to a reconstructed collision by bunch crossing, so it can come from a
  // different MC collision (e.g. a prompt-photon event overlapping a minimum-bias one) and would then be
  // filled with the wrong event weight. As tagClusterForCollision in promptphotonQA, keep only clusters
  // whose leading contributor belongs to the collision's own MC collision.
  Configurable<bool> cfgMcSameCollisionClusters{"cfgMcSameCollisionClusters", true, "MC: use only clusters whose leading contributor comes from the collision's own MC collision"};
  Configurable<bool> cfgSternRequireCaloPhi{"cfgSternRequireCaloPhi", false, "Restrict Sternheimer parents to the EMCal/DCal phi acceptance (default: all charged particles in the tracking acceptance)"};
  Configurable<float> cfgSternMaxParentPt{"cfgSternMaxParentPt", -1.f, "Maximum Sternheimer parent pT (GeV/c); <0 = no limit. An upper cut removes photons above it."};

  // Outlier rejection, as kOutlier in sternheimer_check.C: in pT-hat-weighted MC a rare low-pT-hat
  // event with a large weight and an unusually hard pi0/photon creates a spike in the photon
  // spectra and a flat shelf in the Sternheimer estimate. Such events are dropped everywhere.
  Configurable<float> cfgOutlierPtHatFactor{"cfgOutlierPtHatFactor", 3.f, "Reject MC events whose leading pi0/photon pT exceeds this factor x pT-hat (<= 0 disables)"};
  Configurable<bool> cfgPtHatFromWeight{"cfgPtHatFromWeight", false, "Derive pT-hat from the event weight (cfgPtHatRef / weight^(1/cfgPtHatExponent)) instead of JMcCollisions::ptHard()"};
  Configurable<float> cfgPtHatRef{"cfgPtHatRef", 10.f, "Reference pT-hat of the weight convention (GeV/c)"};
  Configurable<float> cfgPtHatExponent{"cfgPtHatExponent", 6.f, "Exponent of the pT-hat weight convention"};

  ConfigurableAxis cfgEnergyBins{"cfgEnergyBins", {VARIABLE_WIDTH, 2., 4., 6., 8., 10., 12., 14., 16., 18., 20., 25., 30., 35., 40., 50., 60., 80., 100., 150., 200.}, "Photon energy binning of the statistical analysis (GeV)"};
  ConfigurableAxis cfgConeSumBins{"cfgConeSumBins", {VARIABLE_WIDTH, 0., 0.2, 0.4, 0.6, 0.8, 1., 1.2, 1.4, 1.6, 1.8, 2., 2.5, 3., 3.5, 4., 4.5, 5., 6., 7., 8., 9., 10., 12., 14., 16., 18., 20., 25., 30., 40., 50., 75., 100., 200., 500.}, "Charged cone sum pT binning (GeV/c)"};

  // Common baseline for both reconstructed samples (identical to promptphotonQA).
  Filter clusterDefinitionSelection =
    (aod::jcluster::definition == cfgClusterDefinition) &&
    (aod::jcluster::time >= cfgMinTime) &&
    (aod::jcluster::time <= cfgMaxTime) &&
    (nabs(aod::jcluster::time) <= std::numeric_limits<float>::max()) &&
    (aod::jcluster::energy > cfgMinClusterEnergy) &&
    (aod::jcluster::energy <= std::numeric_limits<float>::max()) &&
    (aod::jcluster::nCells >= cfgMinNCells) &&
    (aod::jcluster::nlm <= cfgMaxNLM) &&
    (aod::jcluster::isExotic == cfgExoticContribution);

  using TrackCandidates = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection>;
  using RecoTracks = soa::Join<aod::JTracks, aod::JTrackExtras, aod::JTrackPIs>;
  using DataCollisions = soa::Join<aod::JCollisions, aod::JCollisionPIs, aod::EvSels, aod::JEMCCollisionLbs>;
  using MCCollisions = soa::Join<aod::JCollisions, aod::JCollisionPIs, aod::EvSels, aod::JEMCCollisionLbs, aod::JMcCollisionLbs>;
  // Cluster-track links come from JEMCTracks (one row per matched cluster-track pair, with the
  // track's extrapolated eta/phi on the EMCal surface); JClusterTracks no longer exists.
  using DataClusters = aod::JClusters;
  using MCClusters = soa::Join<aod::JClusters, aod::JMcClusterLbs>;
  using FilteredDataClusters = soa::Filtered<DataClusters>;
  using FilteredMCClusters = soa::Filtered<MCClusters>;
  using BcCandidates = soa::Join<aod::JBCs, aod::JBCPIs>;

  Preslice<aod::JEMCTracks> emcTrackPerCluster = aod::jemctrack::clusterId;
  Preslice<aod::JClusters> clustersPerCollision = aod::jcluster::collisionId;
  Preslice<aod::JTracks> tracksPerCollision = aod::jtrack::collisionId;
  Preslice<aod::JMcParticles> particlesPerMcCollision = aod::jmcparticle::mcCollisionId;
  int trackFilter = -1;
  std::vector<int> triggerMaskBits;

  // Weighted / unweighted wrappers (as in promptphotonQA). The optional factor multiplies
  // both fills: the Sternheimer bin fraction must enter the unweighted copy as well,
  // otherwise the unweighted histogram would count each parent once per photon bin.
  struct QA1 {
    std::shared_ptr<TH1> weighted, unweighted;
    void fill(double x, double weight, double factor = 1.)
    {
      weighted->Fill(x, weight * factor);
      if (unweighted) {
        unweighted->Fill(x, factor);
      }
    }
    void setBinLabel(int bin, const char* label)
    {
      weighted->GetXaxis()->SetBinLabel(bin, label);
      if (unweighted) {
        unweighted->GetXaxis()->SetBinLabel(bin, label);
      }
    }
  };
  struct QA2 {
    std::shared_ptr<TH2> weighted, unweighted;
    void fill(double x, double y, double weight, double factor = 1.)
    {
      weighted->Fill(x, y, weight * factor);
      if (unweighted) {
        unweighted->Fill(x, y, factor);
      }
    }
  };

  // Exclusive truth categories (identical to promptphotonQA energy stacks).
  enum class ClusterOrigin : int { Direct,
                                   Fragmentation,
                                   MixedPrompt,
                                   Decay,
                                   Charged,
                                   Other,
                                   NoDominant,
                                   UnknownTruth,
                                   Count };
  static constexpr int NClusterOrigins = static_cast<int>(ClusterOrigin::Count);
  inline static const std::array<std::string, NClusterOrigins> clusterOrigins{
    "direct", "fragmentation", "mixedPrompt", "decay", "charged",
    "other", "noDominant", "unknownTruth"};

  // Truth photon classes. Inclusive, prompt and promptFromStatus (subset of prompt) are overlays; the rest follow contributorOrigin,
  // the same function that assigns the cluster stack category. decayFromPi0 is a subset of decay.
  enum TruthPhotonClass { Inclusive,
                          Prompt,
                          Direct,
                          Fragmentation,
                          MixedPrompt,
                          Decay,
                          DecayFromPi0,
                          OtherPhoton,
                          PromptFromStatus,
                          NTruthPhotonClasses };
  inline static const std::array<std::string, NTruthPhotonClasses> truthPhotonClasses{
    "inclusive", "prompt", "direct", "fragmentation", "mixedPrompt", "decay", "decayFromPi0", "other", "promptFromStatus"};

  enum SternParent { Pi0Parent,
                     ChargedPionParent,
                     ChargedHadronParent,
                     NSternParents };
  inline static const std::array<std::string, NSternParents> sternParents{"pi0", "chargedPion", "chargedHadron"};

  enum TruthSample { GenSample,
                     RecAcceptedSample,
                     NTruthSamples };

  struct ConeParticle {
    double pt = 0., eta = 0., phi = 0.;
    int64_t trackId = -1; // Reconstructed track or generator particle identity.
  };

  // All statistical-analysis histograms are (photon energy, charged cone sum pT).
  struct RecoStatQA {
    std::shared_ptr<QA2> total;       // all neutral candidates in the photon acceptance
    std::shared_ptr<QA2> sternheimer; // Sternheimer photons from all selected tracks
  };
  struct TruthStatQA {
    std::shared_ptr<QA1> nEvents;
    // [Inclusive] is the particle-level "total"; [Prompt] is the closure reference.
    std::array<std::shared_ptr<QA2>, NTruthPhotonClasses> photons;
    // [ChargedHadronParent] is the particle-level estimate; pi0 and chargedPion are diagnostics.
    std::array<std::shared_ptr<QA2>, NSternParents> sternheimer;
  };

  // GEN QA of the Sternheimer conversion, in parity with sternheimer_check.C (only the weight differs:
  // event weight here, hSigma per file there). Generator particles only; |eta| < cfgtrkMaxEta and full
  // phi for parents and photons; parents in 0.5 GeV bins up to 5000, converted at the parent bin
  // centre with 2 * (min(hi, x) - lo) / x; parent overflow omitted. [0] in pT, [1] in energy.
  enum SternQASpectrum { QADecay,
                         QADecayFromPi0,
                         QASternPi0,
                         QASternChargedPion,
                         QASternChargedHadron,
                         QAParentPi0,
                         QAParentChargedPion,
                         QAParentChargedHadron,
                         NSternQASpectra };
  inline static const std::array<std::string, NSternQASpectra> sternQANames{
    "decayPhotons", "decayPhotonsFromPi0", "sternheimerPi0", "sternheimerChargedPion", "sternheimerChargedHadron",
    "parentPi0", "parentChargedPion", "parentChargedHadron"};

  struct QAState {
    std::array<std::array<std::shared_ptr<QA1>, NSternQASpectra>, 2> sternQA; // [pT, E]
    std::array<RecoStatQA, 2> reco; // 0 = REC, 1 = DATA
    std::array<std::shared_ptr<QA1>, 2> outliers;   // [GEN, REC]: kept / rejected MC events
    std::shared_ptr<QA1> clustersOwnCollision, clustersOtherCollision, clustersNoLabel; // REC, by cluster E
    std::array<std::shared_ptr<QA1>, 2> leadOverPtHat; // [GEN, REC]: leading pi0/photon pT / pT-hat
    // REC only: candidates split by the dominant-contributor truth category.
    std::array<std::shared_ptr<QA2>, NClusterOrigins> candidatesByOrigin;
    std::shared_ptr<QA2> promptCandidates;
    // Same, but a leading e+- or transport photon is traced back to its generator photon first
    // (photon conversions in front of the calorimeter); diagnostic only, the tagging is unchanged.
    std::shared_ptr<QA2> promptCandidatesWithConversions;
    // Truth: GEN events, and MC events accepted by the REC event selection.
    std::array<TruthStatQA, NTruthSamples> truth;
    // Reconstructed samples: 0 = REC, 1 = DATA.
    std::array<std::shared_ptr<QA1>, 2> eventCuts, clusterCuts, sumPt, eOverSumPt;
    std::array<std::shared_ptr<QA1>, 2> nLinked, nMatched, nLinkedValid, invalidMatchingPt;
    std::array<std::shared_ptr<QA2>, 2> allClusterMap, matchedEOverP, matchResidual;
    std::shared_ptr<QA1> truthStatus, maxPromptFraction, totalPromptFraction;
    std::shared_ptr<QA2> promptFractionEnergy;
    bool recoEventAccepted = false;
  };
  QAState qaState;

  //**************************************************
  // HISTOGRAM BOOKING HELPERS (as in promptphotonQA)
  //**************************************************
  static double phi02pi(double phi)
  {
    return RecoDecay::constrainAngle(phi);
  }

  static bool isPrompt(Origin origin)
  {
    return origin == Origin::Direct || origin == Origin::Fragmentation || origin == Origin::Mixed;
  }

  static std::string unweightedTitle(std::string title)
  {
    for (auto const& word : {std::string("Weighted "), std::string("weighted ")}) {
      std::size_t pos = 0;
      while ((pos = title.find(word)) != std::string::npos) {
        title.erase(pos, word.size());
      }
    }
    auto pos = title.find("Sum weights");
    if (pos != std::string::npos) {
      title.replace(pos, 11, "Events");
    }
    return title;
  }

  static bool isMCPath(std::string const& name)
  {
    return name.starts_with("REC/") || name.starts_with("GEN/");
  }
  static std::string weightPath(std::string const& name, bool weighted)
  {
    const auto slash = name.find('/');
    return name.substr(0, slash + 1) + (weighted ? "weighted/" : "unweighted/") + name.substr(slash + 1);
  }

  std::shared_ptr<QA1> h1(std::string const& name, std::string const& title, AxisSpec const& axis)
  {
    auto result = std::make_shared<QA1>();
    const bool paired = isMCPath(name);
    const auto mainTitle = paired ? title : unweightedTitle(title);
    result->weighted = histos.add<TH1>(paired ? weightPath(name, true) : name, mainTitle.c_str(), kTH1D, {axis}, true);
    if (paired) {
      result->unweighted = histos.add<TH1>(weightPath(name, false), unweightedTitle(title).c_str(), kTH1D, {axis}, true);
    }
    return result;
  }

  std::shared_ptr<QA2> h2(std::string const& name, std::string const& title, AxisSpec const& x, AxisSpec const& y)
  {
    auto result = std::make_shared<QA2>();
    const bool paired = isMCPath(name);
    const auto mainTitle = paired ? title : unweightedTitle(title);
    result->weighted = histos.add<TH2>(paired ? weightPath(name, true) : name, mainTitle.c_str(), kTH2D, {x, y}, true);
    if (paired) {
      result->unweighted = histos.add<TH2>(weightPath(name, false), unweightedTitle(title).c_str(), kTH2D, {x, y}, true);
    }
    return result;
  }

  std::shared_ptr<QA2> bookMap(std::string const& path)
  {
    return h2(path, ";#eta;#varphi (rad)", {100, -1, 1}, {144, 0, o2::constants::math::TwoPI});
  }

  std::shared_ptr<QA2> bookStat(std::string const& path, std::string const& what, AxisSpec const& eAxis, AxisSpec const& coneAxis)
  {
    return h2(path, ";#it{E}^{#gamma} (GeV);Charged cone #Sigma#it{p}_{T} (GeV/#it{c}) [Weighted " + what + "]", eAxis, coneAxis);
  }

  void init(InitContext const&)
  {
    if (doprocessMCGen && doprocessMCGenOnly) {
      throw std::runtime_error("Select only one GEN input: processMCGen (JE truth with reco labels) or processMCGenOnly");
    }
    if (doprocessMCGenOnly && cfgGenReqRec) {
      throw std::runtime_error("cfgGenReqRec needs reconstructed collisions: use processMCGen");
    }
    if (cfgMinPromptFraction <= 0.f || cfgMinPromptFraction > 1.f) {
      throw std::runtime_error("cfgMinPromptFraction must be in (0,1]");
    }
    if (cfgLowM02 > cfgHighM02 || cfgMinTime > cfgMaxTime || cfgLowClusterE > cfgHighClusterE) {
      throw std::runtime_error("Invalid cluster selection bounds");
    }
    const bool validIsolation = cfgIsoRadius > 0.f && cfgIsoInnerRadius >= 0.f && cfgIsoInnerRadius < cfgIsoRadius;
    if (!validIsolation) {
      throw std::runtime_error("Invalid cone radii");
    }
    const bool validGeometry = cfgDCGapEta >= 0.f && cfgDCGapEta < cfgEMChighPSeta &&
                               cfgDClowPSphi < cfgDCGapEndPhi && cfgDCGapEndPhi <= cfgDChighPSphi;
    if (!validGeometry) {
      throw std::runtime_error("Invalid DCal geometry");
    }
    if (!(cfgSternParentScale > 0.f) || cfgSternMinParentPt < 0.f ||
        (cfgSternMaxParentPt >= 0.f && cfgSternMaxParentPt <= cfgSternMinParentPt)) {
      throw std::runtime_error("Invalid Sternheimer parent selection");
    }

    if (cfgPtHatFromWeight && !(cfgPtHatRef > 0.f && cfgPtHatExponent > 0.f)) {
      throw std::runtime_error("cfgPtHatRef and cfgPtHatExponent must be positive");
    }

    triggerMaskBits = jetderiveddatautilities::initialiseTriggerMaskBits(cfgTriggerMasks);
    trackFilter = jetderiveddatautilities::initialiseTrackSelection(static_cast<std::string>(cfgTrackFilter));

    const AxisSpec eAxis{cfgEnergyBins, "#it{E}^{#gamma} (GeV)"};
    const AxisSpec coneAxis{cfgConeSumBins, "#Sigma#it{p}_{T} (GeV/#it{c})"};

    for (int sample = 0; sample < NSamples; ++sample) {
      const std::string p = sample == 0 ? "REC" : "DATA";
      qaState.eventCuts[sample] = h1(p + "/eventCutFlow", ";Selection;Weighted events", {7, -0.5, 6.5});
      const std::array<const char*, NEventCuts> labels{"valid weight", "vertex", "sel8", "EMC readout", "trigger", "event track", "missing EMC extrapolation"};
      for (int b = 0; b < NEventCuts; ++b) {
        qaState.eventCuts[sample]->setBinLabel(b + 1, labels[b]);
      }
      qaState.clusterCuts[sample] = h1(p + "/clusterCutFlow", ";Selection;Weighted clusters", {9, -0.5, 8.5});
      const std::array<const char*, NClusterCuts> clabels{"all", "definition", "time", "minimum energy", "cells", "NLM", "exotic", "energy+acceptance", "M02"};
      for (int b = 0; b < NClusterCuts; ++b) {
        qaState.clusterCuts[sample]->setBinLabel(b + 1, clabels[b]);
      }
      qaState.allClusterMap[sample] = bookMap(p + "/allClusterEtaPhi");
      qaState.matchedEOverP[sample] = h2(p + "/association/eOverP", ";Track p (GeV/c);Cluster E / track p", {250, 0, 250}, {200, 0, 10});
      qaState.nLinked[sample] = h1(p + "/association/nLinked", ";Linked tracks;Clusters after M02", {32, -0.5, 31.5});
      qaState.nLinkedValid[sample] = h1(p + "/association/nLinkedValid", ";Linked tracks;Clusters with valid matching", {32, -0.5, 31.5});
      qaState.invalidMatchingPt[sample] = h1(p + "/association/invalidMatchingPt", ";Cluster pT;Clusters with unusable matching", {250, 0, 500});
      qaState.nMatched[sample] = h1(p + "/association/nMatched", ";Tracks passing matching window;Clusters with valid matching", {32, -0.5, 31.5});
      qaState.sumPt[sample] = h1(p + "/matchedSumPt", ";Sum matched track pT (GeV/c);Weighted clusters", {250, 0, 250});
      qaState.eOverSumPt[sample] = h1(p + "/energyOverSumPt", ";E / sum pT;Weighted matched clusters", {200, 0, 10});
      qaState.matchResidual[sample] = h2(p + "/trackMatchResidual", ";Delta phi at EMCal;Delta eta at EMCal", {200, -0.1, 0.1}, {200, -0.1, 0.1});

      qaState.reco[sample].total = bookStat(p + "/stat/total", "neutral candidates", eAxis, coneAxis);
      qaState.reco[sample].sternheimer = bookStat(p + "/stat/sternheimer", "Sternheimer photons from tracks", eAxis, coneAxis);
    }
    for (int i = 0; i < NClusterOrigins; ++i) {
      qaState.candidatesByOrigin[i] = bookStat("REC/stat/candidates/" + clusterOrigins[i], "neutral candidates", eAxis, coneAxis);
    }
    qaState.promptCandidates = bookStat("REC/stat/candidates/prompt", "prompt-dominated neutral candidates", eAxis, coneAxis);
    qaState.promptCandidatesWithConversions = bookStat("REC/stat/candidates/promptWithConversions",
                                                       "neutral candidates whose leading contributor traces back to a prompt photon", eAxis, coneAxis);

    qaState.truthStatus = h1("REC/truthStatus", ";Status;Weighted clusters before M02", {4, -0.5, 3.5});
    const std::array<const char*, NTruthLabelStatuses> tlabels{"valid labels", "no labels", "size mismatch", "invalid label/fraction"};
    for (int b = 0; b < NTruthLabelStatuses; ++b) {
      qaState.truthStatus->setBinLabel(b + 1, tlabels[b]);
    }
    qaState.maxPromptFraction = h1("REC/maxPromptFraction", ";Largest single prompt fraction;Weighted clusters", {101, 0, 1.01});
    qaState.totalPromptFraction = h1("REC/totalPromptFraction", ";Sum prompt energy fractions;Weighted clusters", {101, 0, 1.01});
    qaState.promptFractionEnergy = h2("REC/maxPromptFractionVsEnergy", ";Cluster E (GeV);Largest prompt fraction", {250, 0, 500}, {101, 0, 1.01});

    qaState.clustersOwnCollision = h1("REC/clusterOrigin/ownMcCollision", ";Cluster #it{E} (GeV);Weighted clusters (leading contributor from own MC collision)", {250, 0., 500.});
    qaState.clustersOtherCollision = h1("REC/clusterOrigin/otherMcCollision", ";Cluster #it{E} (GeV);Weighted clusters (leading contributor from another MC collision)", {250, 0., 500.});
    qaState.clustersNoLabel = h1("REC/clusterOrigin/noValidLabel", ";Cluster #it{E} (GeV);Weighted clusters (no valid MC label)", {250, 0., 500.});

    const std::array<std::string, 2> outlierBases{"GEN", "REC"};
    for (int i = 0; i < 2; ++i) {
      qaState.outliers[i] = h1(outlierBases[i] + "/outlierRejection", ";;Weighted MC events", {3, -0.5, 2.5});
      qaState.outliers[i]->setBinLabel(1, "kept");
      qaState.outliers[i]->setBinLabel(2, "rejected (lead pT > factor x pT-hat)");
      qaState.outliers[i]->setBinLabel(3, "kept, no pT-hat (e.g. diffractive)");
      qaState.leadOverPtHat[i] = h1(outlierBases[i] + "/leadOverPtHat", ";Leading #pi^{0}/#gamma #it{p}_{T} / #it{p}_{T}-hat;MC events", {200, 0., 20.});
    }

    const std::array<std::string, 2> qaVars{"pt", "energy"};
    const std::array<std::string, 2> qaTitles{"#it{p}_{T} (GeV/#it{c})", "#it{E} (GeV)"};
    for (int v = 0; v < 2; ++v) {
      for (int i = 0; i < NSternQASpectra; ++i) {
        const bool parent = i >= QAParentPi0;
        qaState.sternQA[v][i] = h1("GEN/sternheimerQA/" + qaVars[v] + "/" + sternQANames[i],
                                   ";" + qaTitles[v] + (parent ? ";Weighted parents" : ";Weighted photons"),
                                   parent ? AxisSpec{10000, 0., 5000.} : AxisSpec{200, 0., 100.});
      }
    }

    const std::array<std::string, NTruthSamples> truthBases{"GEN", "REC/truth"};
    for (int t = 0; t < NTruthSamples; ++t) {
      auto& q = qaState.truth[t];
      const auto& b = truthBases[t];
      q.nEvents = h1(b + "/nEvents", ";MC events;Sum weights", {1, 0, 1});
      q.photons[Inclusive] = bookStat(b + "/stat/total", "true photons (all origins)", eAxis, coneAxis);
      for (int c = Inclusive + 1; c < NTruthPhotonClasses; ++c) {
        q.photons[c] = bookStat(b + "/stat/photons/" + truthPhotonClasses[c], "true photons", eAxis, coneAxis);
      }
      q.sternheimer[ChargedHadronParent] = bookStat(b + "/stat/sternheimer", "Sternheimer photons from charged primaries", eAxis, coneAxis);
      q.sternheimer[ChargedPionParent] = bookStat(b + "/stat/sternheimerDiagnostics/chargedPion", "Sternheimer photons from pi+- x 0.5", eAxis, coneAxis);
      q.sternheimer[Pi0Parent] = bookStat(b + "/stat/sternheimerDiagnostics/pi0", "Sternheimer photons from true pi0", eAxis, coneAxis);
    }
  }

  //*********************************************
  // TRUTH CLASSIFICATION (verbatim from promptphotonQA)
  //*********************************************

  // Truth classification: follow photon copies, then only quark/gluon ancestors
  // of a parton emission. Stop each branch at its nearest hard endpoint.
  // DIFFERS FROM promptphotonQA: a non-decay photon whose ancestry never reaches the main hard
  // scattering (ISR photons, photons from MPI scatterings, FSR off ISR/MPI partons) is classified by
  // the status of its top copy, as gammaJetTreeProducer does: |status| < 40 -> direct,
  // 40 <= |status| < 90 -> fragmentation. Prompt (= not from a hadron decay) then has parity with
  // gammaJetTreeProducer; photons the ancestry walk already classifies are unchanged.
  template <typename ParticleTable, typename Particle, typename Table>
  OriginalResult classifyOriginal(Particle const& photon, Table const& particles) const
  {
    OriginalResult result;
    const int64_t first = particles.offset();
    const int64_t count = particles.size();
    if (!photon.isPhysicalPrimary() || photon.getGenStatusCode() < 0 || photon.getGenStatusCode() >= FinalGeneratorStatusEnd) {
      return result;
    }
    std::vector<std::pair<int64_t, bool>> pending;
    std::set<std::pair<int64_t, bool>> visited;
    auto addMothers = [&](auto const& row, bool partonBranch) {
      for (auto const& mother : row.template mothers_as<ParticleTable>()) {
        pending.emplace_back(mother.globalIndex(), partonBranch);
      }
    };
    addMothers(photon, false);
    while (!pending.empty()) {
      auto [id, partonBranch] = pending.back();
      pending.pop_back();
      const auto local = id - first;
      if (local < 0 || local >= count ||
          !visited.emplace(id, partonBranch).second) {
        continue;
      }
      auto mother = particles.rawIteratorAt(local);
      const int code = std::abs(mother.pdgCode());
      const bool parton = (code >= kDown && code <= kTop) || code == kGluon;
      if ((!parton && code != kGamma) || (partonBranch && code == kGamma)) {
        result.leptonBranch |= code == kElectron || code == kMuonMinus || code == kTauMinus;
        continue;
      }
      if (mother.getGenStatusCode() == HardProcessStatus) {
        auto& endpoints = parton ? result.fragmentationHardIndices : result.directHardIndices;
        endpoints.push_back(id);
        continue;
      }
      addMothers(mother, parton);
    }
    const bool direct = !result.directHardIndices.empty();
    const bool frag = !result.fragmentationHardIndices.empty();
    result.origin = direct ? (frag ? Origin::Mixed : Origin::Direct)
                           : (frag ? Origin::Fragmentation : Origin::Unclassified);
    if (result.origin == Origin::Unclassified) {
      // Top copy: follow photon -> photon links while the mother is unique (gammaJetTreeProducer::iTopCopy).
      int topStatus = photon.getGenStatusCode();
      int64_t current = photon.globalIndex() - first;
      for (int depth = 0; depth < MaxCopyDepth && current >= 0 && current < count; ++depth) {
        int64_t next = -1;
        bool unique = true;
        const auto row = particles.rawIteratorAt(current);
        for (auto const& mother : row.template mothers_as<ParticleTable>()) {
          if (next < 0) {
            next = mother.globalIndex();
          } else if (mother.globalIndex() != next) {
            unique = false;
            break;
          }
        }
        if (!unique || next < first || next >= first + count) {
          break;
        }
        const auto mother = particles.rawIteratorAt(next - first);
        if (mother.pdgCode() != kGamma) {
          break;
        }
        topStatus = mother.getGenStatusCode();
        current = next - first;
      }
      const int top = std::abs(topStatus);
      if (top > 0 && top < PromptMaxStatus) {
        result.origin = top < MinShowerStatus ? Origin::Direct : Origin::Fragmentation;
        result.fromStatus = true;
      }
    }
    return result;
  }

  // Track, calorimeter and cone selections
  template <typename T>
  static bool finiteTrack(T const& t)
  {
    return std::isfinite(t.pt()) && std::isfinite(t.eta()) && std::isfinite(t.phi());
  }

  template <typename TrackType>
  bool trackSelection(const TrackType& track)
  {
    if (!finiteTrack(track) || !std::isfinite(track.dcaXY()) || !std::isfinite(track.dcaZ()) ||
        !std::isfinite(track.tpcCrossedRowsOverFindableCls()) || !std::isfinite(track.tpcChi2NCl()) ||
        !std::isfinite(track.itsChi2NCl())) {
      return false;
    }
    // Basic track cuts
    if (track.pt() < cfgtrkMinPt) {
      return false;
    }

    if (std::abs(track.eta()) > cfgtrkMaxEta) {
      return false;
    }

    if (std::abs(track.dcaXY()) > cfgMaxDCArToPVcut) {
      return false;
    }

    if (std::abs(track.dcaZ()) > cfgMaxDCAzToPVcut) {
      return false;
    }

    if (cfgPrimaryTrack && !track.isPrimaryTrack()) {
      return false;
    }

    if (track.tpcNClsFindable() < cfgnFindableTPCClusters) {
      return false;
    }

    if (track.tpcNClsCrossedRows() < cfgnTPCCrossedRows) {
      return false;
    }

    if (track.tpcCrossedRowsOverFindableCls() > cfgnRowsOverFindable) {
      return false;
    }

    if (track.tpcChi2NCl() > cfgTpcChi2) {
      return false;
    }

    if (track.itsChi2NCl() > cfgItsChi2) {
      return false;
    }

    if (cfgConnectedToPV && !track.isPVContributor()) {
      return false;
    }

    return true;
  }; // end of track selection

  template <typename T>
  bool selectedTrack(T const& track)
  {
    if (!finiteTrack(track) || track.pt() < cfgtrkMinPt || std::abs(track.eta()) > cfgtrkMaxEta) {
      return false;
    }
    if (cfgJETracks) {
      return jetderiveddatautilities::selectTrack(track, trackFilter);
    }
    auto original = track.template track_as<TrackCandidates>();
    return trackSelection(original) && original.isGlobalTrack() &&
           (!cfgGlobalWoDCATrack || original.isGlobalTrackWoDCA());
  }

  bool inCalo(double eta, double phi)
  {
    if (!(std::abs(eta) < cfgEMChighPSeta)) {
      return false;
    }
    phi = phi02pi(phi);
    if (phi > cfgEMClowPSphi && phi < cfgEMChighPSphi) {
      return true;
    }
    return phi > cfgDClowPSphi && phi < cfgDChighPSphi &&
           (phi >= cfgDCGapEndPhi || std::abs(eta) > cfgDCGapEta);
  }

  // Cluster truth tagging
  template <typename Particle>
  bool isDecayPhoton(Particle const& photon, aod::JMcParticles const& particles)
  {
    const int64_t first = particles.offset();
    const int64_t count = particles.size();
    const int64_t end = first + count;
    std::vector<int64_t> pending;
    std::set<int64_t> visited;
    for (auto const& mother : photon.template mothers_as<aod::JMcParticles>()) {
      pending.push_back(mother.globalIndex());
    }
    while (!pending.empty()) {
      const int64_t id = pending.back();
      pending.pop_back();
      if (id < first || id >= end || !visited.insert(id).second) {
        continue;
      }
      const auto mother = particles.rawIteratorAt(id - first);
      const int code = std::abs(mother.pdgCode());
      if (code > HadronCodeLowerBound && code < NucleusCodeLowerBound) {
        return true;
      }
      if (code != kGamma) {
        continue;
      }
      for (auto const& ancestor : mother.template mothers_as<aod::JMcParticles>()) {
        pending.push_back(ancestor.globalIndex());
      }
    }
    return false;
  }

  template <typename Particle>
  ClusterOrigin contributorOrigin(Particle const& particle, aod::JMcParticles const& particles)
  {
    if (particle.pdgCode() == kGamma) {
      const auto result = classifyOriginal<aod::JMcParticles>(particle, particles);
      if (result.origin == Origin::Direct) {
        return ClusterOrigin::Direct;
      }
      if (result.origin == Origin::Fragmentation) {
        return ClusterOrigin::Fragmentation;
      }
      if (result.origin == Origin::Mixed) {
        return ClusterOrigin::MixedPrompt;
      }
      return isDecayPhoton(particle, particles) ? ClusterOrigin::Decay : ClusterOrigin::Other;
    }
    // Classify the labelled contributor itself. Do not double-count its ancestors.
    auto* species = pdg->GetParticle(particle.pdgCode());
    return species && species->Charge() != 0. ? ClusterOrigin::Charged : ClusterOrigin::Other;
  }

  struct TruthTag {
    ClusterOrigin stackOrigin = ClusterOrigin::UnknownTruth;
    bool fiducialDirect = false, coneFiducialDirect = false;
    bool labelsValid = false;
    bool anyPrompt = false;
    double maxPromptFraction = 0., totalPromptFraction = 0.;
    bool prompt = false, direct = false, fragmentation = false;
    std::array<std::vector<int64_t>, 2> efficiencyIds;
  };

  template <typename C>
  TruthTag tagCluster(C const& c, aod::JMcParticles const& particles, double w)
  {
    TruthTag tag;
    const auto ids = c.mcParticlesIds();
    const auto fractions = c.amplitudeA(); // EMCAL producer stores getEnergyFractions(), NOT energies.
    if (ids.size() != fractions.size()) {
      qaState.truthStatus->fill(2, w);
      return tag;
    }
    if (ids.empty()) {
      qaState.truthStatus->fill(1, w);
      return tag;
    }
    // Validate the complete association before assigning any tag. Never index invalid labels.
    const int64_t first = particles.offset();
    const int64_t end = first + particles.size();
    double fractionSum = 0.;
    for (std::size_t i = 0; i < ids.size(); ++i) {
      if (ids[i] < first || ids[i] >= end || !std::isfinite(fractions[i]) || fractions[i] < 0.f || fractions[i] > MaxContributorFraction) {
        qaState.truthStatus->fill(3, w);
        return tag;
      }
      fractionSum += fractions[i];
    }
    if (fractionSum <= 0. || fractionSum > MaxContributorFractionSum) {
      qaState.truthStatus->fill(3, w);
      return tag;
    }
    tag.labelsValid = true;
    tag.stackOrigin = ClusterOrigin::NoDominant;
    double leadingFraction = -1.;
    int64_t leadingId = std::numeric_limits<int64_t>::max();
    qaState.truthStatus->fill(0.0, w);
    double maximum = 0., total = 0.;
    std::size_t i = 0;
    for (auto const& particle : c.template mcParticles_as<aod::JMcParticles>()) {
      const double fraction = fractions[i++];
      // The largest qualifying contributor gets exactly one stack category.
      // Below a 50% threshold several contributors can qualify; ties use the lowest ID.
      if (fraction > cfgMinPromptFraction &&
          (fraction > leadingFraction || (fraction == leadingFraction && particle.globalIndex() < leadingId))) {
        leadingFraction = fraction;
        leadingId = particle.globalIndex();
        tag.stackOrigin = contributorOrigin(particle, particles);
      }
      if (particle.pdgCode() != kGamma) {
        continue;
      }
      const auto result = classifyOriginal<aod::JMcParticles>(particle, particles);
      if (!isPrompt(result.origin)) {
        continue;
      }
      tag.anyPrompt |= fraction > 0.;
      maximum = std::max(maximum, fraction);
      total += fraction;
      if (fraction <= cfgMinPromptFraction) {
        continue;
      }
      tag.efficiencyIds[0].push_back(particle.globalIndex());
      if (!result.directHardIndices.empty()) {
        tag.efficiencyIds[1].push_back(particle.globalIndex());
      }
      tag.prompt = true;
      tag.direct |= !result.directHardIndices.empty();
      tag.fragmentation |= !result.fragmentationHardIndices.empty();
    }
    tag.maxPromptFraction = maximum;
    tag.totalPromptFraction = total;
    qaState.maxPromptFraction->fill(maximum, w);
    qaState.totalPromptFraction->fill(total, w);
    qaState.promptFractionEnergy->fill(c.energy(), maximum, w);
    return tag;
  }

  template <typename Particle>
  bool trackingTruthSelected(Particle const& p)
  {
    if (!p.isPhysicalPrimary() || !finiteTrack(p) || p.pt() < cfgtrkMinPt ||
        std::abs(p.eta()) > cfgtrkMaxEta) {
      return false;
    }
    auto* species = pdg->GetParticle(p.pdgCode());
    return species && species->Charge() != 0.;
  }

  // The first six cut-flow bins include clusters rejected by the framework
  // filter. Read only the bare cluster table for these diagnostic counts.
  void fillBaselineCutFlow(aod::JClusters const& rawClusters, int sample, double w)
  {
    for (auto const& c : rawClusters) {
      qaState.clusterCuts[sample]->fill(0.0, w);
      if (c.definition() != cfgClusterDefinition) {
        continue;
      }
      if (std::isfinite(c.eta()) && std::isfinite(c.phi())) {
        qaState.allClusterMap[sample]->fill(c.eta(), phi02pi(c.phi()), w);
      }
      qaState.clusterCuts[sample]->fill(1, w);
      if (!std::isfinite(c.time()) || c.time() < cfgMinTime || c.time() > cfgMaxTime) {
        continue;
      }
      qaState.clusterCuts[sample]->fill(2, w);
      if (!std::isfinite(c.energy()) || c.energy() <= cfgMinClusterEnergy) {
        continue;
      }
      qaState.clusterCuts[sample]->fill(3, w);
      if (c.nCells() < cfgMinNCells) {
        continue;
      }
      qaState.clusterCuts[sample]->fill(4, w);
      if (c.nlm() > cfgMaxNLM) {
        continue;
      }
      qaState.clusterCuts[sample]->fill(5, w);
    }
  }

  struct ClusterMatch {
    bool valid, matched;
    double sumPt, sumP;
  };

  template <typename Cluster>
  ClusterMatch matchCluster(Cluster const& c, aod::JEMCTracks const& emctracks, int sample,
                            double w, double clusterPt, bool& missingExtrapolation,
                            std::set<int64_t>& matchedTrackIds)
  {
    double matchedPt = 0., matchedP = 0.;
    bool matched = false, validMatching = true;
    auto links = emctracks.sliceBy(emcTrackPerCluster, c.globalIndex());
    qaState.nLinked[sample]->fill(links.size(), w);
    int matchedCount = 0;
    for (auto const& link : links) {
      auto track = link.template track_as<RecoTracks>();
      if (!finiteTrack(track)) {
        validMatching = false;
        continue;
      }
      if (!selectedTrack(track)) {
        continue;
      }
      double etaT = 0., phiT = 0.;
      if (cfgJETracks) {
        etaT = link.etaEmcal();
        phiT = link.phiEmcal();
      } else {
        auto original = track.template track_as<TrackCandidates>();
        etaT = original.trackEtaEmcal();
        phiT = original.trackPhiEmcal();
      }
      if (!std::isfinite(etaT) || !std::isfinite(phiT) || std::abs(etaT) > MaxExtrapolationAbsEta || phiT < MinMatchingExtrapolationPhi) {
        missingExtrapolation = true;
        validMatching = false;
        continue;
      }
      double dEta = etaT - c.eta(), dPhi = TVector2::Phi_mpi_pi(phiT - c.phi());
      if (cfgUseEmcalResiduals) {
        dEta = link.etaDiff();
        dPhi = TVector2::Phi_mpi_pi(link.phiDiff());
        if (!std::isfinite(dEta) || !std::isfinite(dPhi)) {
          missingExtrapolation = true;
          validMatching = false;
          continue;
        }
      }
      qaState.matchResidual[sample]->fill(dPhi, dEta, w);
      const double etaWindow = cfgPtClusterCut ? 0.010 + std::pow(track.pt() + 4.07, -2.5) : 0.05;
      const double phiWindow = cfgPtClusterCut ? 0.015 + std::pow(track.pt() + 3.65, -2.0) : 0.05;
      if (std::abs(dEta) < etaWindow && std::abs(dPhi) < phiWindow) {
        ++matchedCount;
        matchedTrackIds.insert(track.globalIndex());
        const double momentum = track.pt() * std::cosh(track.eta());
        if (momentum > 0.) {
          qaState.matchedEOverP[sample]->fill(momentum, c.energy() / momentum, w);
        }
        matchedP += momentum;
        matched = true;
        matchedPt += track.pt();
      }
    }

    // Incomplete matching cannot establish that a cluster is neutral.
    if (!validMatching) {
      qaState.invalidMatchingPt[sample]->fill(clusterPt, w);
      return {.valid = false, .matched = matched, .sumPt = matchedPt, .sumP = matchedP};
    }
    qaState.nLinkedValid[sample]->fill(links.size(), w);
    qaState.nMatched[sample]->fill(matchedCount, w);
    return {.valid = true, .matched = matched, .sumPt = matchedPt, .sumP = matchedP};
  }

  //*********************************************
  // STATISTICAL-ANALYSIS HELPERS
  //*********************************************

  // Photon candidates and true photons: EMCal/DCal acceptance within the tracking acceptance.
  bool photonAcceptance(double eta, double phi)
  {
    return inCalo(eta, phi) && std::abs(eta) <= cfgtrkMaxEta;
  }

  // GEN photons: |eta| < cfgtrkMaxEta, full phi unless cfgGenCaloAcceptance.
  bool genPhotonAcceptance(double eta, double phi)
  {
    return std::abs(eta) <= cfgtrkMaxEta && (!cfgGenCaloAcceptance || inCalo(eta, phi));
  }

  // Sternheimer parents: every charged particle in the tracking acceptance. The estimate is
  // used as a normalised cone-sum shape, so the larger azimuthal coverage only adds statistics.
  bool sternParentSelected(double pt, double eta, double phi)
  {
    if (!std::isfinite(pt) || !std::isfinite(eta) || !std::isfinite(phi) || !(pt > 0.)) {
      return false;
    }
    if (pt < cfgSternMinParentPt || (cfgSternMaxParentPt >= 0.f && pt >= cfgSternMaxParentPt)) {
      return false;
    }
    return std::abs(eta) <= cfgtrkMaxEta && (!cfgSternRequireCaloPhi || inCalo(eta, phi));
  }

  // Charged cone sum (dR < R, raw pT sum) around a candidate or parent, with no isolation
  // requirement. The Sternheimer parent itself is excluded via selfId.
  double coneSumPt(double eta, double phi, std::vector<ConeParticle> const& particles,
                   int64_t selfId = -1, std::set<int64_t> const* excludedTracks = nullptr)
  {
    const double outer2 = cfgIsoRadius * cfgIsoRadius;
    const double inner2 = cfgIsoInnerRadius * cfgIsoInnerRadius;
    double sumPt = 0.;
    for (auto const& particle : particles) {
      if (particle.trackId >= 0 && particle.trackId == selfId) {
        continue;
      }
      if (excludedTracks && excludedTracks->contains(particle.trackId)) {
        continue;
      }
      const double dEta = particle.eta - eta;
      const double dPhi = TVector2::Phi_mpi_pi(particle.phi - phi);
      const double dR2 = dEta * dEta + dPhi * dPhi;
      if (dR2 >= outer2 || dR2 < inner2) {
        continue;
      }
      sumPt += particle.pt;
    }
    return sumPt;
  }

  // Sternheimer conversion, identical to sternheimer_check.C but with the exact parent energy
  // instead of a parent bin centre. A (massless) parent of energy x gives dN/dE = 2/x on [0, x]:
  // photon bin [lo, hi) receives 2 * (min(hi, x) - lo) / x. Parts below/above the axis go to the
  // under/overflow, so every parent contributes exactly 2 photons (times scale) in total.
  template <typename FillFraction>
  static void distributeSternheimer(TAxis const* axis, double parentPt, FillFraction&& fill)
  {
    if (!std::isfinite(parentPt) || !(parentPt > 0.)) {
      return;
    }
    const double xmin = axis->GetXmin();
    const double xmax = axis->GetXmax();
    if (xmin > 0.) {
      fill(std::nextafter(xmin, -std::numeric_limits<double>::infinity()), 2. * std::min(xmin, parentPt) / parentPt);
    }
    for (int j = 1; j <= axis->GetNbins(); ++j) {
      const double lo = std::max(axis->GetBinLowEdge(j), 0.);
      if (lo >= parentPt) {
        return;
      }
      const double hi = std::min(axis->GetBinUpEdge(j), parentPt);
      if (hi > lo) {
        fill(axis->GetBinCenter(j), 2. * (hi - lo) / parentPt);
      }
    }
    if (parentPt > xmax) {
      fill(xmax, 2. * (parentPt - std::max(xmax, 0.)) / parentPt); // xmax is the overflow bin
    }
  }

  // One parent -> its Sternheimer photons, all carrying the parent's cone sum.
  // w is the event (MC) weight; scale converts the parent species to a pi0 yield.
  static void fillSternheimer(QA2& q, double parentEnergy, double coneSum, double w, double scale)
  {
    distributeSternheimer(q.weighted->GetXaxis(), parentEnergy, [&](double x, double fraction) {
      q.fill(x, coneSum, w, scale * fraction);
    });
  }

  // Generator-level particle (the PYTHIA trees of sternheimer_check.C contain no transport
  // products). getGenStatusCode() is -1 for particles not produced by the generator.
  template <typename Particle>
  static bool fromGenerator(Particle const& p)
  {
    return p.getGenStatusCode() != -1;
  }

  // One parent: fill its spectrum, then convert it exactly like sternheimer() in the macro: the
  // parent enters at the centre of its 0.5 GeV parent bin, photon bin [lo, hi) receives
  // 2 * (min(hi, x) - lo) / x, and parents beyond the parent range (overflow) are omitted.
  void sternheimerQAParent(int sternIndex, int parentIndex, std::array<double, 2> const& x, double w, double scale)
  {
    for (int v = 0; v < 2; ++v) {
      auto& parentHist = *qaState.sternQA[v][parentIndex];
      parentHist.fill(x[v], w);
      const TAxis* parentAxis = parentHist.weighted->GetXaxis();
      const int bin = parentAxis->FindFixBin(x[v]);
      if (bin < 1 || bin > parentAxis->GetNbins()) {
        continue;
      }
      const double centre = parentAxis->GetBinCenter(bin);
      auto& q = *qaState.sternQA[v][sternIndex];
      const TAxis* axis = q.weighted->GetXaxis();
      for (int j = 1; j <= axis->GetNbins(); ++j) {
        const double lo = axis->GetBinLowEdge(j);
        const double overlap = std::min(axis->GetBinUpEdge(j), centre) - lo;
        if (centre > 0. && overlap > 0.) {
          q.fill(axis->GetBinCenter(j), w, scale * 2. * overlap / centre);
        }
      }
    }
  }

  // GEN Sternheimer QA for one MC collision, with the macro's definitions:
  //   parents: every generator pi0 with |eta| < etaMax (any status);
  //   truth:   final-state generator photons (status > 0) with |eta| < etaMax; decayPhotons are
  //            those classified Decay, decayPhotonsFromPi0 those with a pi0 mother.
  // Charged parents (not in the macro) use the analysis definition (charged physical primaries).
  template <typename EventParticles>
  void fillSternheimerQA(EventParticles const& eventParticles, aod::JMcParticles const& allParticles, double w)
  {
    for (auto const& particle : eventParticles) {
      if (!fromGenerator(particle) || !finiteTrack(particle) || !std::isfinite(particle.e()) ||
          !(std::abs(particle.eta()) < cfgtrkMaxEta)) {
        continue;
      }
      const int code = particle.pdgCode();
      const std::array<double, 2> pt{particle.pt(), particle.e()};
      if (code == kPi0) {
        sternheimerQAParent(QASternPi0, QAParentPi0, pt, w, 1.);
        continue;
      }
      if (code == kGamma) {
        if (particle.getGenStatusCode() <= 0) {
          continue;
        }
        bool fromPi0 = false;
        for (auto const& mother : particle.template mothers_as<aod::JMcParticles>()) {
          fromPi0 |= mother.pdgCode() == kPi0;
        }
        const bool decay = contributorOrigin(particle, allParticles) == ClusterOrigin::Decay;
        for (int v = 0; v < 2; ++v) {
          if (decay) {
            qaState.sternQA[v][QADecay]->fill(pt[v], w);
          }
          if (fromPi0) {
            qaState.sternQA[v][QADecayFromPi0]->fill(pt[v], w);
          }
        }
        continue;
      }
      if (trackingTruthSelected(particle)) {
        const std::array<double, 2> px{particle.pt(), particle.pt() * std::cosh(particle.eta())};
        sternheimerQAParent(QASternChargedHadron, QAParentChargedHadron, px, w, cfgSternParentScale);
        if (std::abs(code) == kPiPlus) {
          sternheimerQAParent(QASternChargedPion, QAParentChargedPion, px, w, ChargedPionToPi0);
        }
      }
    }
  }

  // Origin of the cluster's leading contributor, following conversions: a leading e+- or a photon not
  // made by the generator is traced up its mothers (through e+- and photons only) to the generator
  // photon it descends from, which is then classified with contributorOrigin. Diagnostic only.
  static constexpr int MaxConversionDepth = 32;
  template <typename C>
  bool leadingTracesToPrompt(C const& c, aod::JMcParticles const& particles)
  {
    const auto ids = c.mcParticlesIds();
    const auto fractions = c.amplitudeA();
    if (ids.empty() || ids.size() != fractions.size()) {
      return false;
    }
    std::size_t lead = 0;
    for (std::size_t i = 1; i < ids.size(); ++i) {
      if (fractions[i] > fractions[lead]) {
        lead = i;
      }
    }
    int64_t local = ids[lead] - particles.offset();
    for (int depth = 0; depth < MaxConversionDepth; ++depth) {
      if (local < 0 || local >= static_cast<int64_t>(particles.size())) {
        return false;
      }
      const auto p = particles.rawIteratorAt(local);
      const int code = std::abs(p.pdgCode());
      if (code == kGamma && fromGenerator(p)) {
        const auto origin = contributorOrigin(p, particles);
        return origin == ClusterOrigin::Direct || origin == ClusterOrigin::Fragmentation ||
               origin == ClusterOrigin::MixedPrompt;
      }
      if (code != kElectron && code != kGamma) {
        return false; // not a conversion chain
      }
      int64_t next = -1;
      for (auto const& mother : p.template mothers_as<aod::JMcParticles>()) {
        next = mother.globalIndex() - particles.offset();
        break;
      }
      if (next < 0) {
        return false;
      }
      local = next;
    }
    return false;
  }

  // MC collision of the cluster's leading (largest energy fraction) contributor; -1 if no valid label.
  template <typename C>
  int64_t leadingContributorMcCollision(C const& c, aod::JMcParticles const& particles)
  {
    const auto ids = c.mcParticlesIds();
    const auto fractions = c.amplitudeA();
    if (ids.empty() || ids.size() != fractions.size()) {
      return -1;
    }
    std::size_t lead = 0;
    for (std::size_t i = 1; i < ids.size(); ++i) {
      if (fractions[i] > fractions[lead]) {
        lead = i;
      }
    }
    const int64_t local = ids[lead] - particles.offset();
    if (local < 0 || local >= static_cast<int64_t>(particles.size())) {
      return -1;
    }
    const auto particle = particles.rawIteratorAt(local);
    return particle.has_mcCollision() ? static_cast<int64_t>(particle.mcCollisionId()) : -1;
  }

  // Shared reconstructed-event processing for MC and data. Event, track and cluster
  // selection are copied from promptphotonQA::processReco.
  template <typename Collision, typename Clusters, typename Tagger, typename ClusterFilter, typename PromptTrace>
  void processReco(Collision const& collision, Clusters const& clusters, aod::JClusters const& rawClusters,
                   RecoTracks const& tracks,
                   aod::JEMCTracks const& emctracks, int sample, double w, Tagger tagger, ClusterFilter keepCluster,
                   PromptTrace tracesToPrompt)
  {
    qaState.recoEventAccepted = false;
    if (!std::isfinite(w)) {
      throw std::runtime_error("Non-finite MC event weight");
    }
    qaState.eventCuts[sample]->fill(0.0, w);
    if (!std::isfinite(collision.posZ()) || std::abs(collision.posZ()) >= cfgVtxCut) {
      return;
    }
    qaState.eventCuts[sample]->fill(1, w);
    if (!collision.sel8()) {
      return;
    }
    qaState.eventCuts[sample]->fill(2, w);
    if (cfgEmcTrigger && !collision.isEmcalReadout()) {
      return;
    }
    qaState.eventCuts[sample]->fill(3, w);
    if (!jetderiveddatautilities::selectTrigger(collision, triggerMaskBits)) {
      return;
    }
    qaState.eventCuts[sample]->fill(4, w);
    if (cfgRequireEventTrack) {
      bool found = false;
      for (auto const& track : tracks) {
        if (selectedTrack(track)) {
          found = true;
          break;
        }
      }
      if (!found) {
        return;
      }
    }
    qaState.eventCuts[sample]->fill(5, w);
    qaState.recoEventAccepted = true;
    bool missingExtrapolation = false;
    std::vector<ConeParticle> constituents;
    for (auto const& track : tracks) {
      if (!selectedTrack(track)) {
        continue;
      }
      constituents.push_back({track.pt(), track.eta(), track.phi(), track.globalIndex()});
    }

    // Sternheimer estimate from every selected track (all charged particles in the tracking
    // acceptance). Photon energy from the parent momentum p = pT cosh(eta); the parent's own
    // track is not part of its cone sum.
    for (auto const& parent : constituents) {
      if (!sternParentSelected(parent.pt, parent.eta, parent.phi)) {
        continue;
      }
      const double sum = coneSumPt(parent.eta, parent.phi, constituents, parent.trackId);
      fillSternheimer(*qaState.reco[sample].sternheimer, parent.pt * std::cosh(parent.eta), sum, w, cfgSternParentScale);
    }

    fillBaselineCutFlow(rawClusters, sample, w);
    for (auto const& c : clusters) {
      qaState.clusterCuts[sample]->fill(6, w);
      if (!std::isfinite(c.eta()) || !std::isfinite(c.phi()) || !std::isfinite(c.m02()) || !std::isfinite(c.m20())) {
        continue;
      }
      if (c.energy() < cfgLowClusterE || c.energy() > cfgHighClusterE || (cfgReqRecPsRec && !inCalo(c.eta(), c.phi()))) {
        continue;
      }
      qaState.clusterCuts[sample]->fill(7, w);
      if (!keepCluster(c)) {
        continue;
      }
      auto tag = tagger(c);
      if (c.m02() < cfgLowM02 || c.m02() > cfgHighM02) {
        continue;
      }
      qaState.clusterCuts[sample]->fill(8, w);
      const double clusterPt = c.energy() / std::cosh(c.eta());
      std::set<int64_t> matchedTrackIds;
      const auto match = matchCluster(c, emctracks, sample, w, clusterPt, missingExtrapolation, matchedTrackIds);
      if (!match.valid) {
        continue;
      }
      qaState.sumPt[sample]->fill(match.sumPt, w);
      bool charged = match.matched;
      if (match.matched && match.sumPt > 0.) {
        const double ratio = c.energy() / match.sumPt;
        qaState.eOverSumPt[sample]->fill(ratio, w);
        if (cfgRecoverHighEOverSumPt && ratio >= cfgEOverSumPtMin) {
          charged = false;
        }
      }
      // Neutral candidates (promptphotonQA "neutral" stage) inside the shared fiducial region.
      if (charged || !photonAcceptance(c.eta(), c.phi())) {
        continue;
      }
      // Every neutral candidate (all photons plus residual charged impurities), no isolation.
      auto const* excludedTracks = cfgIsoExcludeMatchedTracks ? &matchedTrackIds : nullptr;
      const double sum = coneSumPt(c.eta(), c.phi(), constituents, -1, excludedTracks);
      qaState.reco[sample].total->fill(c.energy(), sum, w);
      if (sample == 0) {
        qaState.candidatesByOrigin[static_cast<int>(tag.stackOrigin)]->fill(c.energy(), sum, w);
        if (tag.stackOrigin == ClusterOrigin::Direct || tag.stackOrigin == ClusterOrigin::Fragmentation ||
            tag.stackOrigin == ClusterOrigin::MixedPrompt) {
          qaState.promptCandidates->fill(c.energy(), sum, w);
        }
        if (tracesToPrompt(c)) {
          qaState.promptCandidatesWithConversions->fill(c.energy(), sum, w);
        }
      }
    }
    if (missingExtrapolation) {
      qaState.eventCuts[sample]->fill(6, w);
    }
  }

  // Truth photons use the same selection as promptphotonQA GEN photons.
  template <typename Particle>
  static bool truthPhotonSelected(Particle const& photon)
  {
    return photon.pdgCode() == kGamma && photon.isPhysicalPrimary() && photon.getGenStatusCode() >= 0 &&
           std::isfinite(photon.pt()) && std::isfinite(photon.e()) &&
           std::isfinite(photon.eta()) && std::isfinite(photon.phi());
  }

  double eventPtHat(double ptHard, double weight)
  {
    if (cfgPtHatFromWeight) {
      return cfgPtHatRef / std::pow(weight, 1. / cfgPtHatExponent);
    }
    // 999 is the JE placeholder written when HepMCXSections is not read: a configuration error.
    // A pT-hat of 0 is legitimate (e.g. Pythia diffractive events have no hard scattering).
    if (ptHard >= PtHardPlaceholder) {
      throw std::runtime_error("Outlier rejection needs pT-hat, but JMcCollisions::ptHard() is the JE placeholder 999: "
                               "enable jet-deriveddata-producer:processMcCollisionsWithoutCentralityAndMultiplicity "
                               "(reads HepMCXSections), or set cfgPtHatFromWeight, or cfgOutlierPtHatFactor <= 0.");
    }
    return ptHard;
  }

  // Same test as sternheimer_check.C: leading generator pi0 or photon, any status, no eta cut.
  // index 0 = GEN, 1 = REC. Returns true if the event must be dropped.
  template <typename EventParticles>
  bool isOutlierEvent(int index, EventParticles const& eventParticles, double ptHard, double w)
  {
    if (cfgOutlierPtHatFactor <= 0.f) {
      return false;
    }
    const double ptHat = eventPtHat(ptHard, w);
    if (!(ptHat > 0.)) {
      // No hard scattering (e.g. diffractive): nothing to compare with; the event is kept.
      qaState.outliers[index]->fill(2., w);
      return false;
    }
    double lead = 0.;
    for (auto const& particle : eventParticles) {
      const int code = particle.pdgCode();
      if ((code == kPi0 || code == kGamma) && fromGenerator(particle) && std::isfinite(particle.pt())) {
        lead = std::max(lead, static_cast<double>(particle.pt()));
      }
    }
    qaState.leadOverPtHat[index]->fill(lead / ptHat, w);
    const bool outlier = lead > cfgOutlierPtHatFactor * ptHat;
    qaState.outliers[index]->fill(outlier ? 1. : 0., w);
    return outlier;
  }

  // Particle-level version of the method for one MC collision: all true photons in the photon
  // acceptance play the calorimeter candidates, true charged primaries feed the Sternheimer
  // estimate, and the true prompt photons are the reference. eventParticles iterates this
  // collision; allParticles is used for ancestry lookups (classification is identical either way).
  template <typename EventParticles>
  void fillTruth(int sample, EventParticles const& eventParticles, aod::JMcParticles const& allParticles, double w)
  {
    if (!std::isfinite(w)) {
      throw std::runtime_error("Non-finite generator weight");
    }
    auto& q = qaState.truth[sample];
    q.nEvents->fill(0.5, w);

    // Closure 1 (GenSample): all phase space -> photons |eta| < cfgtrkMaxEta over full phi, cone particles
    //   out to |eta| < cfgGenConeMaxEta so every cone is complete.
    // Closure 2 (RecAcceptedSample): only what the detector can find -> photons inside the EMCal/DCal
    //   acceptance (total and prompt reference alike), cone particles within the track acceptance.
    // Cone constituents: charged physical primaries with pT > cfgtrkMinPt.
    const bool detectorPhaseSpace = sample == RecAcceptedSample;
    const double coneMaxEta = detectorPhaseSpace ? static_cast<double>(cfgtrkMaxEta) : static_cast<double>(cfgGenConeMaxEta);
    std::vector<ConeParticle> constituents;
    std::set<int64_t> pi0Parents;
    for (auto const& particle : eventParticles) {
      if (truthPhotonSelected(particle)) {
        // pi0 parents are those of selected photons, so both sides of the pi0 diagnostic
        // use the same decay-photon population.
        for (auto const& mother : particle.template mothers_as<aod::JMcParticles>()) {
          if (mother.pdgCode() == kPi0) {
            pi0Parents.insert(mother.globalIndex());
          }
        }
      }
      if (!particle.isPhysicalPrimary() || !finiteTrack(particle) ||
          particle.pt() < cfgtrkMinPt || std::abs(particle.eta()) > coneMaxEta) {
        continue;
      }
      auto* species = pdg->GetParticle(particle.pdgCode());
      if (!species || species->Charge() == 0.) {
        continue;
      }
      constituents.push_back({particle.pt(), particle.eta(), particle.phi(), particle.globalIndex()});
    }

    if (sample == GenSample) {
      fillSternheimerQA(eventParticles, allParticles, w);
    }
    for (auto const& photon : eventParticles) {
      const bool accepted = detectorPhaseSpace ? photonAcceptance(photon.eta(), photon.phi())
                                               : genPhotonAcceptance(photon.eta(), photon.phi());
      if (!truthPhotonSelected(photon) || !accepted) {
        continue;
      }
      const double e = photon.e();
      const double sum = coneSumPt(photon.eta(), photon.phi(), constituents, photon.globalIndex());
      q.photons[Inclusive]->fill(e, sum, w);
      // contributorOrigin is the same function that assigns the cluster stack category.
      const auto origin = contributorOrigin(photon, allParticles);
      switch (origin) {
        case ClusterOrigin::Direct:
          q.photons[Prompt]->fill(e, sum, w);
          q.photons[Direct]->fill(e, sum, w);
          break;
        case ClusterOrigin::Fragmentation:
          q.photons[Prompt]->fill(e, sum, w);
          q.photons[Fragmentation]->fill(e, sum, w);
          break;
        case ClusterOrigin::MixedPrompt:
          q.photons[Prompt]->fill(e, sum, w);
          q.photons[MixedPrompt]->fill(e, sum, w);
          break;
        case ClusterOrigin::Decay:
          q.photons[Decay]->fill(e, sum, w);
          break;
        default:
          q.photons[OtherPhoton]->fill(e, sum, w);
          break;
      }
      // Subset of prompt: photons recovered by the top-copy status fallback (ISR, MPI, FSR off
      // ISR/MPI partons). Before the fallback these were counted as "other".
      if ((origin == ClusterOrigin::Direct || origin == ClusterOrigin::Fragmentation) &&
          classifyOriginal<aod::JMcParticles>(photon, allParticles).fromStatus) {
        q.photons[PromptFromStatus]->fill(e, sum, w);
      }
      for (auto const& mother : photon.template mothers_as<aod::JMcParticles>()) {
        if (mother.pdgCode() == kPi0) {
          q.photons[DecayFromPi0]->fill(e, sum, w);
          break;
        }
      }
    }

    // The estimate (charged primaries, same parent energy and scale as for tracks) and the
    // diagnostics: true pi0 Sternheimer vs decayFromPi0 tests the conversion itself;
    // chargedPion x 0.5 vs pi0 the isospin proxy; chargedHadron vs chargedPion the K/p admixture.
    for (auto const id : pi0Parents) {
      const int64_t local = id - allParticles.offset();
      if (local < 0 || local >= static_cast<int64_t>(allParticles.size())) {
        continue;
      }
      const auto pi0 = allParticles.rawIteratorAt(local);
      if (!std::isfinite(pi0.e()) || !sternParentSelected(pi0.pt(), pi0.eta(), pi0.phi())) {
        continue;
      }
      fillSternheimer(*q.sternheimer[Pi0Parent], pi0.e(), coneSumPt(pi0.eta(), pi0.phi(), constituents), w, 1.);
    }
    for (auto const& particle : eventParticles) {
      if (!trackingTruthSelected(particle) || !sternParentSelected(particle.pt(), particle.eta(), particle.phi())) {
        continue;
      }
      const double p = particle.pt() * std::cosh(particle.eta());
      const double sum = coneSumPt(particle.eta(), particle.phi(), constituents, particle.globalIndex());
      fillSternheimer(*q.sternheimer[ChargedHadronParent], p, sum, w, cfgSternParentScale);
      if (std::abs(particle.pdgCode()) == kPiPlus) {
        fillSternheimer(*q.sternheimer[ChargedPionParent], p, sum, w, ChargedPionToPi0);
      }
    }
  }

  void fillMCReco(MCCollisions const& collisions, FilteredMCClusters const& clusters,
                  aod::JClusters const& rawClusters, RecoTracks const& tracks,
                  aod::JMcParticles const& particles, aod::JEMCTracks const& emctracks)
  {
    // Split vertices: each accepted MC collision enters the truth reference once.
    std::map<int64_t, double> acceptedMC;
    std::map<int64_t, bool> outlierMC; // decided once per MC collision
    for (auto const& collision : collisions) {
      if (!collision.has_mcCollision()) {
        continue;
      }
      const auto mcCollision = collision.mcCollision_as<aod::JMcCollisions>();
      const double weight = mcCollision.weight();
      auto known = outlierMC.find(mcCollision.globalIndex());
      if (known == outlierMC.end()) {
        auto eventParticles = particles.sliceBy(particlesPerMcCollision, mcCollision.globalIndex());
        known = outlierMC.emplace(mcCollision.globalIndex(),
                                  isOutlierEvent(1, eventParticles, mcCollision.ptHard(), weight))
                  .first;
      }
      if (known->second) {
        continue;
      }
      auto eventClusters = clusters.sliceBy(clustersPerCollision, collision.globalIndex());
      auto rawEventClusters = rawClusters.sliceBy(clustersPerCollision, collision.globalIndex());
      auto eventTracks = tracks.sliceBy(tracksPerCollision, collision.globalIndex());
      const int64_t ownMc = mcCollision.globalIndex();
      processReco(collision, eventClusters, rawEventClusters, eventTracks, emctracks, 0, weight,
                  [&](auto const& c) {
                    return tagCluster(c, particles, weight);
                  },
                  [&](auto const& c) {
                    const int64_t origin = leadingContributorMcCollision(c, particles);
                    if (origin < 0) {
                      qaState.clustersNoLabel->fill(c.energy(), weight);
                      return !cfgMcSameCollisionClusters;
                    }
                    if (origin != ownMc) {
                      qaState.clustersOtherCollision->fill(c.energy(), weight);
                      return !cfgMcSameCollisionClusters;
                    }
                    qaState.clustersOwnCollision->fill(c.energy(), weight);
                    return true;
                  },
                  [&](auto const& c) {
                    return leadingTracesToPrompt(c, particles);
                  });
      if (qaState.recoEventAccepted) {
        acceptedMC.emplace(mcCollision.globalIndex(), weight);
      }
    }
    for (auto const& [mcCollisionId, weight] : acceptedMC) {
      auto eventParticles = particles.sliceBy(particlesPerMcCollision, mcCollisionId);
      fillTruth(RecAcceptedSample, eventParticles, particles, weight);
    }
  }

  //******************************************
  // PROCESS FUNCTIONS
  //******************************************

  void processMCRec(MCCollisions const& collisions, FilteredMCClusters const& clusters,
                    aod::JClusters const& rawClusters,
                    RecoTracks const& tracks, TrackCandidates const&, aod::JMcParticles const& particles,
                    BcCandidates const&, aod::JEMCTracks const& emctracks, aod::JMcCollisions const&)
  {
    fillMCReco(collisions, clusters, rawClusters, tracks, particles, emctracks);
  }
  PROCESS_SWITCH(StatPromptPhoton, processMCRec, "Weighted reconstructed MC: candidates, track Sternheimer, truth in accepted events", false);

  void processData(DataCollisions::iterator const& collision, FilteredDataClusters const& clusters,
                   aod::JClusters const& rawClusters,
                   RecoTracks const& tracks, TrackCandidates const&, BcCandidates const&,
                   aod::JEMCTracks const& emctracks)
  {
    processReco(collision, clusters, rawClusters, tracks, emctracks, 1, 1., [](auto const&) { return TruthTag{}; },
                [](auto const&) { return true; }, [](auto const&) { return false; });
  }
  PROCESS_SWITCH(StatPromptPhoton, processData, "Real-data candidates and track Sternheimer", false);

  // O2 groups the JE collision rows used by processMCRec by their JE MC label.
  // Test for existence before event selection; split vertices count once.
  void processMCGen(aod::JMcCollisions::iterator const& collision,
                    soa::SmallGroups<MCCollisions> const& recoCollisions,
                    aod::JMcParticles const& particles)
  {
    if (cfgGenReqRec && recoCollisions.size() == 0) {
      return;
    }
    if (cfgGenVtxCut && !(std::abs(collision.posZ()) < cfgVtxCut)) {
      return;
    }
    if (isOutlierEvent(0, particles, collision.ptHard(), collision.weight())) {
      return;
    }
    fillTruth(GenSample, particles, particles, collision.weight());
  }
  PROCESS_SWITCH(StatPromptPhoton, processMCGen, "Particle-level closure on JE truth, optional reconstructed counterpart", true);

  // Generator-only input (no reconstructed tables, e.g. JE derived data with isMCGenOnly).
  void processMCGenOnly(aod::JMcCollisions::iterator const& collision, aod::JMcParticles const& particles)
  {
    if (cfgGenVtxCut && !(std::abs(collision.posZ()) < cfgVtxCut)) {
      return;
    }
    if (isOutlierEvent(0, particles, collision.ptHard(), collision.weight())) {
      return;
    }
    fillTruth(GenSample, particles, particles, collision.weight());
  }
  PROCESS_SWITCH(StatPromptPhoton, processMCGenOnly, "Particle-level closure on generator-only input", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<StatPromptPhoton>(cfgc)};
}
