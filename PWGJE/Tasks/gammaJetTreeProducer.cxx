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

/// \file gammaJetTreeProducer.cxx
/// \brief Task to produce a tree for gamma-jet analysis, including photons (and information of isolation) and charged jets
/// \author Florian Jonas <florian.jonas@cern.ch>, UC Berkeley/LBNL
/// \since 02.08.2024

#include "PWGJE/Core/FastJetUtilities.h"
#include "PWGJE/Core/JetDerivedDataUtilities.h"
#include "PWGJE/Core/JetFinder.h"
#include "PWGJE/DataModel/GammaJetAnalysisTree.h"
#include "PWGJE/DataModel/Jet.h"
#include "PWGJE/DataModel/JetReducedData.h"
#include "PWGJE/DataModel/JetSubtraction.h"

#include "Common/Core/RecoDecay.h"

#include <CommonConstants/MathConstants.h>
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
#include <Framework/runDataProcessing.h>

#include <TH1.h>
#include <THnSparse.h>
#include <TKDTree.h>
#include <TPDGCode.h>
#include <TString.h>
#include <TVector2.h>

#include <fastjet/ClusterSequenceArea.hh>
#include <fastjet/JetDefinition.hh>
#include <fastjet/PseudoJet.hh>
#include <sys/types.h>

#include <Rtypes.h>

#include <algorithm>
#include <array>
#include <bitset>
#include <cstddef>
#include <cstdint>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

// \struct GammaJetTreeProducer
/// \brief Task to produce a tree for gamma-jet analysis, including photons (and information of isolation) and charged and full jets
/// \author Florian Jonas <florian.jonas@cern.ch>, UC Berkeley/LBNL
/// \since 02.08.2024
///
using namespace o2;
using namespace o2::aod;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::constants::physics;
using EmcClusters = o2::soa::Join<o2::aod::JClusters, o2::aod::JClusterTracks>;
using EmcMCClusters = o2::soa::Join<o2::aod::JMcClusterLbs, o2::aod::JClusters, o2::aod::JClusterTracks>;

struct GammaJetTreeProducer {
  // analysis tree
  // charged jets
  // photon candidates
  Produces<aod::GjChargedJets> chargedJetsTable;               // detector level jets
  Produces<aod::GjEvents> eventsTable;                         // rec events
  Produces<aod::GjGammas> gammasTable;                         // detector level clusters
  Produces<aod::GjMCEvents> mcEventsTable;                     // mc collisions information
  Produces<aod::GjMCParticles> mcParticlesTable;               // gen level particles (photons and pi0)
  Produces<aod::GjGammaMCInfos> gammaMCInfosTable;             // detector level clusters MC information
  Produces<aod::GjChJetMCInfos> chJetMCInfosTable;             // detector level charged jets MC information
  Produces<aod::GjMCJets> mcJetsTable;                         // gen level jets
  Produces<aod::GjJetSubstructures> jetSubstructuresTable;     // jet substructure observables
  Produces<aod::GjMCJetSubstructures> mcJetSubstructuresTable; // MC gen-level jet substructure observables

  HistogramRegistry mHistograms{"GammaJetTreeProducerHisto"};

  Service<o2::framework::O2DatabasePDG> pdg{};

  // ---------------
  // Configureables
  // ---------------

  // event cuts
  Configurable<double> vertexCut{"vertexCut", 10.0, "apply z-vertex cut with value in cm"};
  Configurable<std::string> eventSelections{"eventSelections", "sel8", "choose event selection"};
  Configurable<std::string> triggerMasks{"triggerMasks", "", "possible JE Trigger masks: fJetChLowPt,fJetChHighPt,fTrackLowPt,fTrackHighPt,fJetD0ChLowPt,fJetD0ChHighPt,fJetLcChLowPt,fJetLcChHighPt,fEMCALReadout,fJetFullHighPt,fJetFullLowPt,fJetNeutralHighPt,fJetNeutralLowPt,fGammaVeryHighPtEMCAL,fGammaVeryHighPtDCAL,fGammaHighPtEMCAL,fGammaHighPtDCAL,fGammaLowPtEMCAL,fGammaLowPtDCAL,fGammaVeryLowPtEMCAL,fGammaVeryLowPtDCAL"};
  Configurable<std::string> trackSelections{"trackSelections", "globalTracks", "set track selections"};
  Configurable<std::string> rctLabel{"rctLabel", "CBT_calo", "RCT label"};
  Configurable<float> trackMinPt{"trackMinPt", 0.15, "minimum track pT cut"};
  Configurable<float> jetPtMin{"jetPtMin", 5.0, "minimum jet pT cut"};
  Configurable<float> isoR{"isoR", 0.4, "isolation cone radius"};
  Configurable<float> perpConeJetR{"perpConeJetR", 0.4, "perpendicular cone radius used to calculate perp cone rho for jet"};
  Configurable<float> trackMatchingEoverP{"trackMatchingEoverP", 2.0, "closest track is required to have E/p < value"};
  Configurable<float> minClusterETrigger{"minClusterETrigger", 0.0, "minimum cluster energy to trigger"};
  Configurable<float> minMCGenPt{"minMCGenPt", 0.0, "minimum pt of mc gen particles to store"};
  Configurable<bool> calculateJetSubstructure{"calculateJetSubstructure", false, "calculate jet substructure"};
  int mRunNumber = 0;
  std::vector<int> eventSelectionBits;
  int trackSelection = -1;
  static constexpr int MaxRecursionDepth = 100;
  static constexpr int PromptMaxStatus = 90;
  static constexpr int MinFSRStatus = 40;

  // event selection steps, used to determine the highest step a MC collision reached (via any of its rec collisions)
  enum EventSelectionStep {
    kNoRecCollision = 0,
    kRecCollision,
    kVertex,
    kSel8,
    kRCT,
    kTriggerMask,
    kEMCalReadout,
    kClusterE,
    kNEventSelectionSteps
  };

  // origin categories of gen level photons for the event selection THnSparse
  enum GenPhotonCategory {
    kDirectPrompt = 0,
    kFragmentation,
    kDecay,
    kOther,
    kNGenPhotonCategories
  };

  struct StoredCollision {
    int64_t index;         // row in the events table
    bool passedClusterCut; // if false, only gen level tables are filled for this collision
  };
  std::unordered_map<int32_t, StoredCollision> collisionMapping;
  std::unordered_map<int32_t, int> mcJetIndexMapping; // maps the global index to the index in the mc jets table (per event). This is because later we want to later construct all trees on a per event level, and we need to know at what position in the table per event this is stored
  std::vector<int> triggerMaskBits;
  std::vector<int32_t> mcCollisionsMultiRecCollisions;    // used for MC. global index of MC collisions that have multiple matched rec collisions
  std::unordered_set<int32_t> mcCollisionsWithPrimaryRec; // used for MC. global index of MC collisions for which a primary rec collision was already stored

  // kd tree for tracks and mc particles (used for fast isolation calculation)
  std::vector<float> trackEta;
  std::vector<float> trackPhi;
  std::vector<float> trackPt;
  std::vector<int> trackSourceIndex;
  std::vector<float> mcParticleEta;
  std::vector<float> mcParticlePhi;
  std::vector<float> mcParticlePt;
  std::vector<int> mcParticleSourceIndex;
  TKDTree<int, float>* trackTree = nullptr;
  TKDTree<int, float>* mcParticleTree = nullptr;

  // for substructure calculation
  std::vector<fastjet::PseudoJet> jetConstituents;
  std::vector<fastjet::PseudoJet> jetReclustered;
  JetFinder jetReclusterer;
  std::vector<float> energyMotherVec;
  std::vector<float> ptLeadingVec;
  std::vector<float> ptSubLeadingVec;
  std::vector<float> thetaVec;

  // other constants
  static constexpr float InvalidValue = -99.0f;
  static constexpr float MaxGenPhotonEta = 1.0f; // eta range of gen level photons in the event selection THnSparse

  // keeping track of the current collision index
  // to determine if we need to rebuild the kdTree
  // this makes loadorder more robust
  int32_t curTrackTreeColIndex = -1;
  int32_t curMcParticleTreeColIndex = -1;

  void init(InitContext const&)
  {
    using O2HistType = HistType;
    using O2Axis = AxisSpec;

    eventSelectionBits = jetderiveddatautilities::initialiseEventSelectionBits(eventSelections);
    triggerMaskBits = jetderiveddatautilities::initialiseTriggerMaskBits(triggerMasks);
    trackSelection = jetderiveddatautilities::initialiseTrackSelection(trackSelections);

    // for substructure calculation
    jetReclusterer.isReclustering = true;
    jetReclusterer.algorithm = fastjet::JetAlgorithm::cambridge_algorithm;
    jetReclusterer.ghostRepeatN = 0;

    // create histograms
    LOG(info) << "Creating histograms";

    const O2Axis ptAxis{100, 0, 200, "p_{T} (GeV/c)"};
    const O2Axis ptRecAxis{100, 0, 200, "p_{T}^{rec} (GeV/c)"};
    const O2Axis ptGenAxis{100, 0, 200, "p_{T}^{gen} (GeV/c)"};
    const O2Axis energyAxis{100, 0, 100, "E (GeV)"};
    const O2Axis m02Axis{100, 0, 3, "m02"};
    const O2Axis etaAxis{100, -1, 1, "#eta"};
    const O2Axis phiAxis{100, 0, o2::constants::math::TwoPI, "#phi"};
    const O2Axis dRAxis{100, 0, 1, "dR"};
    const O2Axis occupancyAxis{300, 0, 30000, "occupancy"};
    const O2Axis nCollisionsAxis{10, -0.5, 9.5, "nCollisions"};
    mHistograms.add("clusterE", "Energy of cluster", O2HistType::kTH1F, {energyAxis});
    mHistograms.add("trackPt", "pT of track", O2HistType::kTH1F, {ptAxis});
    mHistograms.add("chjetPt", "pT of charged jet", O2HistType::kTH1F, {ptAxis});
    mHistograms.add("chjetPtEtaPhi", "pT of charged jet", O2HistType::kTHnSparseF, {ptAxis, etaAxis, phiAxis});
    mHistograms.add("chjetpt_vs_constpt", "pT of charged jet vs pT of constituents", O2HistType::kTH2F, {ptRecAxis, ptGenAxis});

    // track QA THnSparse
    mHistograms.add("trackPtEtaPhi", "Track QA", O2HistType::kTHnSparseF, {ptAxis, etaAxis, phiAxis});
    mHistograms.add("trackPtEtaOccupancy", "Track QA vs occupancy", O2HistType::kTHnSparseF, {ptAxis, etaAxis, occupancyAxis});

    // QA for MC collisions to rec collision matching
    // number of reconstructed and matched collisions for each MC collision vs mc gen photon energy
    mHistograms.add("numberRecCollisionsVsPhotonPt", "Number of rec collisions vs photon energy", O2HistType::kTH2F, {nCollisionsAxis, energyAxis});

    // Cluster MC histograms
    mHistograms.add("clusterMC_E_All", "Cluster energy for photons", O2HistType::kTH1F, {energyAxis});
    mHistograms.add("clusterMC_E_Photon", "Cluster energy for photons", O2HistType::kTH1F, {energyAxis});
    mHistograms.add("clusterMC_E_PromptPhoton", "Cluster energy for prompt photons", O2HistType::kTH1F, {energyAxis});
    mHistograms.add("clusterMC_E_DirectPromptPhoton", "Cluster energy for direct prompt photons", O2HistType::kTH1F, {energyAxis});
    mHistograms.add("clusterMC_E_FragmentationPhoton", "Cluster energy for fragmentation photons", O2HistType::kTH1F, {energyAxis});
    mHistograms.add("clusterMC_E_DecayPhoton", "Cluster energy for decay photons", O2HistType::kTH1F, {energyAxis});
    mHistograms.add("clusterMC_E_DecayPhotonPi0", "Cluster energy for decay photons from pi0", O2HistType::kTH1F, {energyAxis});
    mHistograms.add("clusterMC_E_DecayPhotonEta", "Cluster energy for decay photons from eta", O2HistType::kTH1F, {energyAxis});
    mHistograms.add("clusterMC_E_MergedPi0", "Cluster energy for merged pi0s", O2HistType::kTH1F, {energyAxis});
    mHistograms.add("clusterMC_E_MergedEta", "Cluster energy for merged etas", O2HistType::kTH1F, {energyAxis});
    mHistograms.add("clusterMC_E_ConvertedPhoton", "Cluster energy for converted photons", O2HistType::kTH1F, {energyAxis});
    mHistograms.add("clusterMC_m02_Photon", "M02 for photons", O2HistType::kTH1F, {m02Axis});
    mHistograms.add("clusterMC_m02_PromptPhoton", "M02 for prompt photons", O2HistType::kTH1F, {m02Axis});
    mHistograms.add("clusterMC_m02_DirectPromptPhoton", "M02 for direct prompt photons", O2HistType::kTH1F, {m02Axis});
    mHistograms.add("clusterMC_m02_FragmentationPhoton", "M02 for fragmentation photons", O2HistType::kTH1F, {m02Axis});
    mHistograms.add("clusterMC_m02_DecayPhoton", "M02 for decay photons", O2HistType::kTH1F, {m02Axis});
    mHistograms.add("clusterMC_m02_DecayPhotonPi0", "M02 for decay photons from pi0", O2HistType::kTH1F, {m02Axis});
    mHistograms.add("clusterMC_m02_DecayPhotonEta", "M02 for decay photons from eta", O2HistType::kTH1F, {m02Axis});
    mHistograms.add("clusterMC_m02_MergedPi0", "M02 for merged pi0s", O2HistType::kTH1F, {m02Axis});
    mHistograms.add("clusterMC_m02_MergedEta", "M02 for merged etas", O2HistType::kTH1F, {m02Axis});
    mHistograms.add("clusterMC_m02_ConvertedPhoton", "M02 for converted photons", O2HistType::kTH1F, {m02Axis});

    // MC Gen trigger particle histograms
    mHistograms.add("mcGenTrigger_Eta", "eta of mc gen trigger particle", O2HistType::kTH1F, {etaAxis});
    mHistograms.add("mcGenTrigger_Phi", "phi of mc gen trigger particle", O2HistType::kTH1F, {phiAxis});
    mHistograms.add("mcGenTrigger_Pt", "pT of mc gen trigger particle", O2HistType::kTH1F, {ptAxis});
    mHistograms.add("mcGenTrigger_E", "E of mc gen trigger particle", O2HistType::kTH1F, {energyAxis});
    mHistograms.add("mcGenTrigger_E_PromptPhoton", "E of mc gen trigger prompt photon", O2HistType::kTH1F, {energyAxis});
    mHistograms.add("mcGenTrigger_E_DirectPromptPhoton", "E of mc gen trigger direct prompt photon", O2HistType::kTH1F, {energyAxis});
    mHistograms.add("mcGenTrigger_E_FragmentationPhoton", "E of mc gen trigger fragmentation photon", O2HistType::kTH1F, {energyAxis});
    mHistograms.add("mcGenTrigger_E_DecayPhoton", "E of mc gen trigger decay photon", O2HistType::kTH1F, {energyAxis});
    mHistograms.add("mcGenTrigger_E_DecayPhotonPi0", "E of mc gen trigger decay photon from pi0", O2HistType::kTH1F, {energyAxis});
    mHistograms.add("mcGenTrigger_E_DecayPhotonEta", "E of mc gen trigger decay photon from eta", O2HistType::kTH1F, {energyAxis});
    mHistograms.add("mcGenTrigger_E_DecayPhotonOther", "E of mc gen trigger decay photon from other", O2HistType::kTH1F, {energyAxis});
    mHistograms.add("mcGenTrigger_E_Pi0", "E of mc gen trigger pi0", O2HistType::kTH1F, {energyAxis});

    // MC Particle level jet histograms
    mHistograms.add("mcpJetPt", "pT of mc particle level jet", O2HistType::kTH1F, {ptAxis});

    // MC Detector level jet matching jet histograms
    mHistograms.add("mcdJetPtVsTrueJetPtMatchingGeo", "pT rec (x-axis) of detector level jets vs pT true (y-axis) of mc particle level jet (geo matching)", O2HistType::kTH2F, {ptRecAxis, ptGenAxis});
    mHistograms.add("mcdJetPtVsTrueJetPtMatchingPt", "pT rec (x-axis) of detector level jets vs pT true (y-axis) of mc particle level jet (pt matching)", O2HistType::kTH2F, {ptRecAxis, ptGenAxis});

    // Event QA histogram
    const int nEventBins = 8;
    const std::array<TString, nEventBins> eventLabels = {"All", "AfterVertexCut", "AfterCollisionSelection", "AfterTriggerSelection", "AfterEMCALSelection", "AfterClusterESelection", "Has MC collision", "is not MB Gap"};
    mHistograms.add("eventQA", "Event QA", O2HistType::kTH1F, {{nEventBins, -0.5, 7.5}});
    for (int iBin = 0; iBin < nEventBins; iBin++) {
      mHistograms.get<TH1>(HIST("eventQA"))->GetXaxis()->SetBinLabel(iBin + 1, eventLabels[iBin]);
    }

    // MC collisions QA histograms)
    const int nRecCollisionBins = 4;
    const std::array<TString, nRecCollisionBins> recCollisionLabels = {"All", "1 Rec collision", "More than 1 rec collisions", "No rec collisions"};
    mHistograms.add("mcCollisionsWithRecCollisions", "MC collisions with rec collisions", O2HistType::kTH1F, {{nRecCollisionBins, -0.5, 3.5}});
    for (int iBin = 0; iBin < nRecCollisionBins; iBin++) {
      mHistograms.get<TH1>(HIST("mcCollisionsWithRecCollisions"))->GetXaxis()->SetBinLabel(iBin + 1, recCollisionLabels[iBin]);
    }

    // gen level photons in all MC collisions vs the highest event selection step reached by any of the matched rec collisions (weighted)
    // used to calculate the event selection efficiency and the fraction of photons in multiple assigned MC collisions
    const O2Axis genPtAxis{100, 0, 200, "#it{p}_{T}^{gen} (GeV/#it{c})"};
    const O2Axis genEtaAxis{40, -1, 1, "#eta^{gen}"};
    const O2Axis genIsoAxis{50, 0, 25, "#it{p}_{T}^{iso, gen} (GeV/#it{c})"};
    const O2Axis genCategoryAxis{kNGenPhotonCategories, -0.5, static_cast<double>(kNGenPhotonCategories) - 0.5, "origin"};
    const O2Axis eventSelectionStepAxis{kNEventSelectionSteps, -0.5, static_cast<double>(kNEventSelectionSteps) - 0.5, "highest event selection step"};
    const O2Axis nSelectedRecCollisionsAxis{3, -0.5, 2.5, "selected rec collisions"};
    auto hGenPhotonEventSelection = mHistograms.add<THnSparse>("mcGenPhotonEventSelection", "gen level photons vs event selection", O2HistType::kTHnSparseD, {genPtAxis, genEtaAxis, genIsoAxis, genCategoryAxis, eventSelectionStepAxis, nSelectedRecCollisionsAxis}, true);
    const std::array<TString, kNGenPhotonCategories> genCategoryLabels = {"direct prompt", "fragmentation", "decay", "other"};
    for (int iBin = 0; iBin < kNGenPhotonCategories; iBin++) {
      hGenPhotonEventSelection->GetAxis(3)->SetBinLabel(iBin + 1, genCategoryLabels[iBin]);
    }
    const std::array<TString, kNEventSelectionSteps> eventSelectionStepLabels = {"no rec collision", "rec collision", "vertex", "sel8", "RCT", "trigger mask", "EMCal readout", "cluster E"};
    for (int iBin = 0; iBin < kNEventSelectionSteps; iBin++) {
      hGenPhotonEventSelection->GetAxis(4)->SetBinLabel(iBin + 1, eventSelectionStepLabels[iBin]);
    }
    const std::array<TString, 3> nSelectedRecCollisionsLabels = {"0", "1", ">=2"};
    for (int iBin = 0; iBin < 3; iBin++) {
      hGenPhotonEventSelection->GetAxis(5)->SetBinLabel(iBin + 1, nSelectedRecCollisionsLabels[iBin]);
    }
  }

  // ---------------------
  // Helper functions
  // ---------------------

  /// \brief Builds the kd tree for the tracks or mc particles (used for fast isolation calculation)
  /// \param collision The collision the objects belong to (rec collision for tracks, MC collision for mc particles)
  /// \param objects The objects to build the kd tree for (tracks or mc particles)
  template <typename T>
  void buildKdTree(const auto& collision, const T& objects)
  {
    // check if we need to rebuild the kdTree
    if constexpr (std::is_same_v<typename std::decay_t<T>, aod::JetTracks>) {
      if (curTrackTreeColIndex == collision.globalIndex()) {
        return;
      }
      curTrackTreeColIndex = collision.globalIndex();
    } else if constexpr (std::is_same_v<typename std::decay_t<T>, aod::JetParticles>) {
      if (curMcParticleTreeColIndex == collision.globalIndex()) {
        return;
      }
      curMcParticleTreeColIndex = collision.globalIndex();
    }

    // if the track type is aod::JetTracks, we need to build the kd tree for the tracks
    if constexpr (std::is_same_v<typename std::decay_t<T>, aod::JetTracks>) {
      trackEta.clear();
      trackPhi.clear();
      trackPt.clear();
      trackSourceIndex.clear();
      const float maxMatchingDistance = std::max(static_cast<float>(isoR), static_cast<float>(perpConeJetR));
      const float additionalMargin = 0.05f;
      for (const auto& track : objects) {
        if (!isTrackSelected(track)) {
          continue;
        }
        const float phi = RecoDecay::constrainAngle(track.phi(), 0.0);
        const int originalIndex = static_cast<int>(trackPt.size());
        trackEta.push_back(track.eta());
        trackPhi.push_back(phi);
        trackPt.push_back(track.pt());
        trackSourceIndex.push_back(originalIndex);
        if (phi <= (maxMatchingDistance + additionalMargin)) {
          trackEta.push_back(track.eta());
          trackPhi.push_back(phi + o2::constants::math::TwoPI); // o2-linter: disable=two-pi-add-subtract (periodic KD-tree ghost copy)
          trackPt.push_back(track.pt());
          trackSourceIndex.push_back(originalIndex);
        }
        if (phi >= (o2::constants::math::TwoPI - (maxMatchingDistance + additionalMargin))) {
          trackEta.push_back(track.eta());
          trackPhi.push_back(phi - o2::constants::math::TwoPI); // o2-linter: disable=two-pi-add-subtract (periodic KD-tree ghost copy)
          trackPt.push_back(track.pt());
          trackSourceIndex.push_back(originalIndex);
        }
      }
      if (!trackEta.empty()) {
        delete trackTree;
        trackTree = new TKDTree<int, float>(trackEta.size(), 2, 1);
        trackTree->SetData(0, trackEta.data());
        trackTree->SetData(1, trackPhi.data());
        trackTree->Build();
      } else {
        // Keep tree state consistent with the current event content.
        delete trackTree;
        trackTree = nullptr;
      }
    }
    // if the track type is aod::JetParticles, we need to build the kd tree for the mc particles
    if constexpr (std::is_same_v<typename std::decay_t<T>, aod::JetParticles>) {
      mcParticleEta.clear();
      mcParticlePhi.clear();
      mcParticlePt.clear();
      mcParticleSourceIndex.clear();
      const float maxMatchingDistance = std::max(static_cast<float>(isoR), static_cast<float>(perpConeJetR));
      const float additionalMargin = 0.05f;
      for (const auto& particle : objects) {
        if (!particle.isPhysicalPrimary()) {
          continue;
        }
        if (!isCharged(particle)) {
          continue;
        }
        if (particle.pt() < trackMinPt) {
          continue;
        }
        const float phi = RecoDecay::constrainAngle(particle.phi(), 0.0);
        const int originalIndex = static_cast<int>(mcParticlePt.size());
        mcParticleEta.push_back(particle.eta());
        mcParticlePhi.push_back(phi);
        mcParticlePt.push_back(particle.pt());
        mcParticleSourceIndex.push_back(originalIndex);
        if (phi <= (maxMatchingDistance + additionalMargin)) {
          mcParticleEta.push_back(particle.eta());
          mcParticlePhi.push_back(phi + o2::constants::math::TwoPI); // o2-linter: disable=two-pi-add-subtract (periodic KD-tree ghost copy)
          mcParticlePt.push_back(particle.pt());
          mcParticleSourceIndex.push_back(originalIndex);
        }
        if (phi >= (o2::constants::math::TwoPI - (maxMatchingDistance + additionalMargin))) {
          mcParticleEta.push_back(particle.eta());
          mcParticlePhi.push_back(phi - o2::constants::math::TwoPI); // o2-linter: disable=two-pi-add-subtract (periodic KD-tree ghost copy)
          mcParticlePt.push_back(particle.pt());
          mcParticleSourceIndex.push_back(originalIndex);
        }
      }
      if (!mcParticleEta.empty()) {
        delete mcParticleTree;
        mcParticleTree = new TKDTree<int, float>(mcParticleEta.size(), 2, 1);
        mcParticleTree->SetData(0, mcParticleEta.data());
        mcParticleTree->SetData(1, mcParticlePhi.data());
        mcParticleTree->Build();
      } else {
        // Keep tree state consistent with the current event content.
        delete mcParticleTree;
        mcParticleTree = nullptr;
      }
    }
  }
  /// \brief Checks if a track passes the selection criteria
  /// \param track The track to be checked
  /// \return true if track passes all selection criteria, false otherwise
  bool isTrackSelected(const auto& track)
  {
    if (!jetderiveddatautilities::selectTrack(track, trackSelection)) {
      return false;
    }
    if (track.pt() < trackMinPt) {
      return false;
    }

    return true;
  }

  /// \brief Gets the stored collision index from the collision mapping
  /// \param collision The collision to look up
  /// \param requireClusterCut If true, collisions that failed the cluster energy cut are treated as not stored (use false for gen level tables)
  /// \return The stored collision index, or -1 if not found
  int getStoredColIndex(const auto& collision, bool requireClusterCut = true)
  {
    auto foundCol = collisionMapping.find(collision.globalIndex());
    if (foundCol == collisionMapping.end()) {
      return -1;
    }
    if (requireClusterCut && !foundCol->second.passedClusterCut) {
      return -1;
    }
    return foundCol->second.index;
  }

  /// \brief Determines the highest event selection step (without cluster energy cut) passed by a rec collision
  /// \param collision The collision to check
  /// \return The highest passed step, kEMCalReadout if all selection criteria are passed
  EventSelectionStep getEventSelectionStep(const auto& collision)
  {
    if (std::abs(collision.posZ()) > vertexCut) {
      return kRecCollision;
    }
    if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, true, false)) {
      return kVertex;
    }
    if (!jetderiveddatautilities::selectCollision(collision, {}, false, true, rctLabel)) {
      return kSel8;
    }
    if (!jetderiveddatautilities::selectTrigger(collision, triggerMaskBits)) {
      return kRCT;
    }
    if (!jetderiveddatautilities::eventEMCAL(collision)) {
      return kTriggerMask;
    }
    return kEMCalReadout;
  }

  /// \brief Checks if an event passes all selection criteria except the cluster energy cut
  /// \param collision The collision to check
  /// \return true if event passes all selection criteria, false otherwise
  bool isEventAccepted(const auto& collision)
  {
    EventSelectionStep step = getEventSelectionStep(collision);
    mHistograms.fill(HIST("eventQA"), 0);
    if (step >= kVertex) {
      mHistograms.fill(HIST("eventQA"), 1);
    }
    if (step >= kRCT) {
      mHistograms.fill(HIST("eventQA"), 2);
    }
    if (step >= kTriggerMask) {
      mHistograms.fill(HIST("eventQA"), 3);
    }
    if (step >= kEMCalReadout) {
      mHistograms.fill(HIST("eventQA"), 4);
    }
    return step == kEMCalReadout;
  }

  /// \brief Checks if an event contains a cluster with energy > minClusterETrigger
  /// \param clusters The EMCAL clusters in the event
  /// \return true if such a cluster is found, false otherwise
  bool hasClusterAboveThreshold(const auto& clusters)
  {
    for (const auto& cluster : clusters) {
      if (cluster.energy() > minClusterETrigger) {
        return true;
      }
    }
    return false;
  }

  /// \brief Assigns a gen level photon to an origin category for the event selection THnSparse
  /// \param origin The origin bitmask from getMCParticleOrigin
  /// \return The origin category
  GenPhotonCategory getGenPhotonCategory(uint16_t origin)
  {
    if (TESTBIT(origin, static_cast<uint16_t>(gjanalysis::ParticleOrigin::kDirectPromptPhoton))) {
      return kDirectPrompt;
    }
    if (TESTBIT(origin, static_cast<uint16_t>(gjanalysis::ParticleOrigin::kFragmentationPhoton))) {
      return kFragmentation;
    }
    if (TESTBIT(origin, static_cast<uint16_t>(gjanalysis::ParticleOrigin::kDecayPhoton))) {
      return kDecay;
    }
    return kOther;
  }

  /// \brief Checks if a particle is charged
  /// \param particle The MC particle to check
  /// \return true if particle has non-zero charge, false otherwise
  bool isCharged(const auto& particle)
  {
    return std::abs(pdg->GetParticle(particle.pdgCode())->Charge()) >= 1.;
  }

  /// \brief Checks if a gen level particle is stored in the mc particles table (photons and pi0s above minMCGenPt)
  /// \param particle The MC particle to check
  /// \return true if the particle is stored, false otherwise
  bool isStoredGenParticle(const auto& particle)
  {
    if (particle.pt() < minMCGenPt) {
      return false;
    }
    // Test if a particle is a physical primary according to the following definition:
    // Particles produced in the collision including products of strong and
    // electromagnetic decay and excluding feed-down from weak decays of strange
    // particles.
    if (!particle.isPhysicalPrimary() && particle.pdgCode() != PDG_t::kPi0) {
      return false;
    }
    return particle.pdgCode() == PDG_t::kPi0 || particle.pdgCode() == PDG_t::kGamma;
  }

  /// \brief Sums pt values once per unique source index from KD-tree query indices
  /// \param indices KD-tree result indices
  /// \param sourceIndexMap Maps KD-tree entry index to original object index
  /// \param ptValues pt values of original objects
  /// \param uniqueSourceIndices Set used to deduplicate source indices
  /// \return Sum of unique pt values for the given indices
  double sumUniquePtFromIndices(const std::vector<int>& indices,
                                const std::vector<int>& sourceIndexMap,
                                const std::vector<float>& ptValues,
                                std::unordered_set<int>& uniqueSourceIndices)
  {
    double ptSum = 0;
    for (const auto& index : indices) {
      if (index < 0 || static_cast<size_t>(index) >= sourceIndexMap.size()) {
        continue;
      }
      const int sourceIndex = sourceIndexMap[index];
      if (sourceIndex < 0 || static_cast<size_t>(sourceIndex) >= ptValues.size()) {
        continue;
      }
      if (uniqueSourceIndices.insert(sourceIndex).second) {
        ptSum += ptValues[sourceIndex];
      }
    }
    return ptSum;
  }

  /// \brief Calculates the charged particle isolation in a cone of given size using a pre-built kd tree
  /// \param particle The particle to calculate the isolation for
  /// \param radius The cone radius
  /// \param mcGenIso Whether to use the mc gen particle tree (if false, use the track tree)
  /// \return The charged particle isolation
  template <typename T>
  double chIsoInCone(const T& particle, float radius = 0.4, bool mcGenIso = false)
  {
    double iso = 0;
    std::array<float, 2> point = {particle.eta(), RecoDecay::constrainAngle(particle.phi(), 0.0)};
    std::vector<int> indices;
    std::unordered_set<int> uniqueSourceIndices;

    if (!mcGenIso) {
      if (trackTree) {
        trackTree->FindInRange(point.data(), radius, indices);
        iso += sumUniquePtFromIndices(indices, trackSourceIndex, trackPt, uniqueSourceIndices);
      } else {
        LOG(error) << "Track tree not found";
        return 0;
      }
    } else {
      if (mcParticleTree) {
        mcParticleTree->FindInRange(point.data(), radius, indices);
        iso += sumUniquePtFromIndices(indices, mcParticleSourceIndex, mcParticlePt, uniqueSourceIndices);
      } else {
        LOG(error) << "MC particle tree not found";
        return 0;
      }
    }
    return iso;
  }

  /// \brief Calculates the charged particle density in perpendicular cones
  /// \param object The reference object (cluster or jet)
  /// \param tracks The tracks to check
  /// \param radius The cone radius for density calculation
  /// \return The average charged particle density in the perpendicular cones
  template <typename T>
  double chPerpConeRho(const T& object, float radius = 0.4, bool mcGenIso = false)
  {
    double ptSumLeft = 0;
    double ptSumRight = 0;

    double cPhi = TVector2::Phi_0_2pi(object.phi());

    // rotate cone left by 90 degrees
    float cPhiLeft = RecoDecay::constrainAngle(cPhi - o2::constants::math::PIHalf, 0.0);
    float cPhiRight = RecoDecay::constrainAngle(cPhi + o2::constants::math::PIHalf, 0.0);

    std::array<float, 2> pointLeft = {object.eta(), cPhiLeft};
    std::array<float, 2> pointRight = {object.eta(), cPhiRight};

    std::vector<int> indicesLeft;
    std::vector<int> indicesRight;
    std::unordered_set<int> uniqueSourceIndicesLeft;
    std::unordered_set<int> uniqueSourceIndicesRight;

    if (!mcGenIso) {
      if (trackTree) {
        trackTree->FindInRange(pointLeft.data(), radius, indicesLeft);
        trackTree->FindInRange(pointRight.data(), radius, indicesRight);
      } else {
        LOG(error) << "Track tree not found";
        return 0;
      }

      ptSumLeft += sumUniquePtFromIndices(indicesLeft, trackSourceIndex, trackPt, uniqueSourceIndicesLeft);
      ptSumRight += sumUniquePtFromIndices(indicesRight, trackSourceIndex, trackPt, uniqueSourceIndicesRight);
    } else {
      if (mcParticleTree) {
        mcParticleTree->FindInRange(pointLeft.data(), radius, indicesLeft);
        mcParticleTree->FindInRange(pointRight.data(), radius, indicesRight);
      } else {
        LOG(error) << "MC particle tree not found";
        return 0;
      }
      ptSumLeft += sumUniquePtFromIndices(indicesLeft, mcParticleSourceIndex, mcParticlePt, uniqueSourceIndicesLeft);
      ptSumRight += sumUniquePtFromIndices(indicesRight, mcParticleSourceIndex, mcParticlePt, uniqueSourceIndicesRight);
    }

    float rho = (ptSumLeft + ptSumRight) / (o2::constants::math::TwoPI * radius * radius);
    return rho;
  }

  /// \brief Fills track QA histograms for a given collision
  /// \param collision The collision containing the tracks
  /// \param tracks The tracks to analyze
  void runTrackQA(const auto& collision, aod::JetTracks const& tracks)
  {
    for (const auto& track : tracks) {
      if (!isTrackSelected(track)) {
        continue;
      }
      mHistograms.fill(HIST("trackPt"), track.pt());
      mHistograms.fill(HIST("trackPtEtaPhi"), track.pt(), track.eta(), track.phi());
      mHistograms.fill(HIST("trackPtEtaOccupancy"), track.pt(), track.eta(), collision.trackOccupancyInTimeRange());
    }
  }

  /// \brief Prints the mother chain of a given MC particle.
  /// \param particle The particle to print the mother chain for
  template <typename T>
  void printMotherChain(const T& particle) const
  {
    T current = particle;
    int depth = 0;
    while (depth < MaxRecursionDepth) {
      LOG(info) << "Level " << depth
                << " | PDG: " << current.pdgCode()
                << " | E: " << current.energy()
                << " | pt: " << current.pt()
                << " | eta: " << current.eta()
                << " | phi: " << current.phi()
                << " | genStatusCode: " << current.getGenStatusCode()
                << " | globalIndex: " << current.globalIndex();
      auto mothers = current.template mothers_as<aod::JMcParticles>();
      if (mothers.size() == 0) {
        break;
      }
      // Handle case with potentially duplicate mothers
      int selectedMother = -1;
      if (mothers.size() == 1 || (mothers.size() == 2 && // o2-linter: disable=magic-number (it is just counting number of mothers)
                                  mothers[0].globalIndex() == mothers[1].globalIndex() &&
                                  mothers[0].pdgCode() == mothers[1].pdgCode() &&
                                  mothers[0].getGenStatusCode() == mothers[1].getGenStatusCode())) {
        selectedMother = 0;
      }
      if (selectedMother == -1) {
        LOG(info) << "Branching in mother chain or unclear mothers, stopping trace.";
        break;
      }
      current = mothers[selectedMother];
      ++depth;
    }
  }

  /// \brief Finds the top-most copy of a particle in the decay chain (following carbon copies)
  /// \param particle The particle to start from
  /// \return The top-most copy of the particle
  template <typename T>
  T iTopCopy(const T& particle) const
  {
    int iUp = particle.globalIndex();
    T currentParticle = particle;
    int pdgCode = particle.pdgCode();
    auto mothers = particle.template mothers_as<aod::JMcParticles>();
    // sometimes the particle will have two identical mothers, not sure why, but we need to cover this case
    // if there are two mothers, but they are not identical, we will stop
    bool twoMothersIdentical = false;
    int selectedMother = -1;
    if (mothers.size() == 1) {
      selectedMother = 0;
    } else if (mothers.size() == 2) { // o2-linter: disable=magic-number (it is just counting number of mothers)
      twoMothersIdentical = (mothers[0].globalIndex() == mothers[1].globalIndex() &&
                             mothers[0].pdgCode() == mothers[1].pdgCode() &&
                             mothers[0].getGenStatusCode() == mothers[1].getGenStatusCode());
      if (twoMothersIdentical) {
        selectedMother = 0;
      }
    }
    while (iUp > 0 && selectedMother >= 0 && mothers[selectedMother].globalIndex() > 0 && mothers[selectedMother].pdgCode() == pdgCode) {
      iUp = mothers[selectedMother].globalIndex();
      currentParticle = mothers[selectedMother];
      mothers = currentParticle.template mothers_as<aod::JMcParticles>();
      selectedMother = -1;
      twoMothersIdentical = false;
      if (mothers.size() == 1) {
        selectedMother = 0;
      } else if (mothers.size() == 2) { // o2-linter: disable=magic-number (it is just counting number of mothers)
        twoMothersIdentical = (mothers[0].globalIndex() == mothers[1].globalIndex() &&
                               mothers[0].pdgCode() == mothers[1].pdgCode() &&
                               mothers[0].getGenStatusCode() == mothers[1].getGenStatusCode());
        if (twoMothersIdentical) {
          selectedMother = 0;
        }
      }
    }
    return currentParticle;
  }

  /// \brief Checks if a particle is a prompt photon
  /// \param particle The MC particle to check
  /// \return true if particle is a prompt photon, false otherwise
  bool isPromptPhoton(const auto& particle)
  {
    return static_cast<bool>(particle.pdgCode() == PDG_t::kGamma && particle.isPhysicalPrimary() && std::abs(particle.getGenStatusCode()) < PromptMaxStatus);
  }
  /// \brief Checks if a particle is a direct prompt photon
  /// \param particle The particle to check
  /// \return true if particle is a direct prompt photon, false otherwise
  bool isDirectPromptPhoton(const auto& particle)
  {
    // check if particle isa prompt photon
    if (particle.pdgCode() == PDG_t::kGamma && particle.isPhysicalPrimary() && std::abs(particle.getGenStatusCode()) < PromptMaxStatus) {
      // find the top carbon copy
      auto topCopy = iTopCopy(particle);
      if (topCopy.pdgCode() == PDG_t::kGamma && std::abs(topCopy.getGenStatusCode()) < MinFSRStatus) { // < 40 is particle directly produced in hard scattering
        return true;
      }
    }
    return false;
  }
  /// \brief Checks if a particle is a fragmentation photon
  /// \param particle The particle to check
  /// \return true if particle is a fragmentation photon, false otherwise
  bool isFragmentationPhoton(const auto& particle)
  {
    if (particle.pdgCode() == PDG_t::kGamma && particle.isPhysicalPrimary() && std::abs(particle.getGenStatusCode()) < PromptMaxStatus) {
      // find the top carbon copy
      auto topCopy = iTopCopy(particle);
      if (topCopy.pdgCode() == PDG_t::kGamma && std::abs(topCopy.getGenStatusCode()) >= MinFSRStatus) { // frag photon
        return true;
      }
    }
    return false;
  }
  /// \brief Checks if a particle is a decay photon
  /// \param particle The particle to check
  /// \return true if particle is a decay photon, false otherwise
  bool isDecayPhoton(const auto& particle)
  {
    return static_cast<bool>(particle.pdgCode() == PDG_t::kGamma && particle.isPhysicalPrimary() && std::abs(particle.getGenStatusCode()) >= PromptMaxStatus);
  }
  /// \brief Checks if a particle is a decay photon from pi0
  /// \param particle The particle to check
  /// \return true if particle is a decay photon from pi0, false otherwise
  template <typename T>
  bool isDecayPhotonPi0(const T& particle)
  {
    if (particle.pdgCode() == PDG_t::kGamma && particle.isPhysicalPrimary() && std::abs(particle.getGenStatusCode()) >= PromptMaxStatus) {
      // check if it has mothers that are pi0s
      const auto& mothers = particle.template mothers_as<aod::JMcParticles>();
      for (const auto& mother : mothers) {
        if (mother.pdgCode() == PDG_t::kPi0) {
          return true;
        }
      }
    }
    return false;
  }
  /// \brief Checks if a particle is a decay photon from eta
  /// \param particle The particle to check
  /// \return true if particle is a decay photon from eta, false otherwise
  template <typename T>
  bool isDecayPhotonEta(const T& particle)
  {
    if (particle.pdgCode() == PDG_t::kGamma && particle.isPhysicalPrimary() && std::abs(particle.getGenStatusCode()) >= PromptMaxStatus) {
      // check if it has mothers that are etas
      const auto& mothers = particle.template mothers_as<aod::JMcParticles>();
      for (const auto& mother : mothers) {
        if (mother.pdgCode() == Pdg::kEta) {
          return true;
        }
      }
    }
    return false;
  }
  /// \brief Checks if a particle is a decay photon from other sources
  /// \param particle The particle to check
  /// \return true if particle is a decay photon from other sources, false otherwise
  template <typename T>
  bool isDecayPhotonOther(const T& particle)
  {
    if (particle.pdgCode() == PDG_t::kGamma && particle.isPhysicalPrimary() && std::abs(particle.getGenStatusCode()) >= PromptMaxStatus) {
      // check if you find a pi0 mother or a eta mother
      const auto& mothers = particle.template mothers_as<aod::JMcParticles>();
      for (const auto& mother : mothers) {
        if (mother.pdgCode() == PDG_t::kPi0 || mother.pdgCode() == Pdg::kEta) {
          return false;
        }
      }
      return true;
    }
    return false;
  }
  /// \brief Checks if a particle is a pi0
  /// \param particle The particle to check
  /// \return true if particle is a pi0, false otherwise
  bool isPi0(const auto& particle)
  {
    return static_cast<bool>(particle.pdgCode() == PDG_t::kPi0);
  }

  /// \brief Gets the  bitmap for a MC particle that indicated what type of particle it is
  /// \param particle The particle to check
  /// \return A bitmap indicating the particle's origin
  uint16_t getMCParticleOrigin(const auto& particle)
  {
    uint16_t origin = 0;
    if (isPromptPhoton(particle)) {
      SETBIT(origin, static_cast<uint16_t>(gjanalysis::ParticleOrigin::kPromptPhoton));
    }
    if (isDirectPromptPhoton(particle)) {
      SETBIT(origin, static_cast<uint16_t>(gjanalysis::ParticleOrigin::kDirectPromptPhoton));
    }
    if (isFragmentationPhoton(particle)) {
      SETBIT(origin, static_cast<uint16_t>(gjanalysis::ParticleOrigin::kFragmentationPhoton));
    }
    if (isDecayPhoton(particle)) {
      SETBIT(origin, static_cast<uint16_t>(gjanalysis::ParticleOrigin::kDecayPhoton));
    }
    if (isDecayPhotonPi0(particle)) {
      SETBIT(origin, static_cast<uint16_t>(gjanalysis::ParticleOrigin::kDecayPhotonPi0));
    }
    if (isDecayPhotonEta(particle)) {
      SETBIT(origin, static_cast<uint16_t>(gjanalysis::ParticleOrigin::kDecayPhotonEta));
    }
    if (isDecayPhotonOther(particle)) {
      SETBIT(origin, static_cast<uint16_t>(gjanalysis::ParticleOrigin::kDecayPhotonOther));
    }
    if (isPi0(particle)) {
      SETBIT(origin, static_cast<uint16_t>(gjanalysis::ParticleOrigin::kPi0));
    }
    return origin;
  }

  /// \brief Gets the index of a mother particle with specific PDG code in the decay chain (upwards)
  /// \param particle The particle to start from
  /// \param mcParticles The MC particles collection
  /// \param pdgCode The PDG code to search for
  /// \return The index of the mother particle, or -1 if not found
  template <typename T>
  int getIndexMotherChain(const T& particle, aod::JMcParticles const& mcParticles, int pdgCode, int depth = 0)
  {
    // Limit recursion depth to avoid infinite loops
    if (depth > MaxRecursionDepth) { // 100 generations should be more than enough
      return -1;
    }
    const auto& mothers = particle.template mothers_as<aod::JMcParticles>();
    for (const auto& mother : mothers) {
      if (mother.pdgCode() == pdgCode) {
        return mother.globalIndex();
      }
      return getIndexMotherChain(mother, mcParticles, pdgCode, depth + 1);
    }
    return -1;
  }
  // return recursive list of all daughter IDs
  /// \brief Gets all daughter particle IDs in the decay chain
  /// \param particle The particle to start from
  /// \param mcParticles The MC particles collection
  /// \return Vector of daughter particle IDs
  template <typename T, typename U>
  void getDaughtersInChain(const T& particle, U const& mcParticles, std::vector<int>& daughters, int depth = 0)
  {
    // Limit recursion depth to avoid infinite loops
    if (depth > MaxRecursionDepth) { // 100 generations should be more than enough
      return;
    }

    if (!particle.has_daughters()) {
      return;
    }

    // Daughter indices are a contiguous inclusive range. Resolve them on the full table
    // so the IDs match cluster MC labels.
    const auto daughterIds = particle.daughtersIds();
    for (int daughterId = daughterIds[0]; daughterId <= daughterIds[1]; ++daughterId) {
      daughters.push_back(daughterId);
      getDaughtersInChain(mcParticles.iteratorAt(daughterId), mcParticles, daughters, depth + 1);
    }
  }
  /// \brief Finds the first physical primary particle in the decay chain (upwards)
  /// \param particle The particle to start from
  /// \return The index of the first physical primary particle, or -1 if not found
  template <typename T>
  int findPhysicalPrimaryInChain(const T& particle, int depth = 0)
  {
    // Limit recursion depth to avoid infinite loops
    if (depth > MaxRecursionDepth) { // 100 generations should be more than enough
      return -1;
    }

    // first check if current particle is physical primary
    if (particle.isPhysicalPrimary()) {
      return particle.globalIndex();
    }

    // check if the particle has mothers
    if (!particle.has_mothers()) {
      return -1;
    }

    // now get mothers
    const auto mothers = particle.template mothers_as<aod::JMcParticles>();
    if (mothers.size() == 0) {
      return -1;
    }

    // get first mother
    for (const auto& mother : mothers) {
      int primaryIndex = findPhysicalPrimaryInChain(mother, depth + 1);
      if (primaryIndex >= 0) {
        return primaryIndex;
      }
      break; // only check first mother
    }

    return -1;
  }

  /// \brief Checks if a cluster is merged from particles of a specific PDG decay to two gammas. A cluster is considered merged if the leading and subleading contribution to a cluster come from two photons that are part of a pi0 decay
  /// \param cluster The cluster to check
  /// \param mcParticles The MC particles collection
  /// \param pdgCode The PDG code to check for
  /// \return true if cluster is merged from the specified decay, false otherwise
  template <typename T, typename U>
  bool isMergedFromPDGDecay(const T& cluster, U const& mcParticles, int pdgCode)
  {
    auto inducerIDs = cluster.mcParticlesIds();
    if (inducerIDs.size() < 2) { // o2-linter: disable=magic-number (it is just counting number of inducers)
      return false;
    }

    bool isMerged = false;
    int motherIndex = getIndexMotherChain(mcParticles.iteratorAt(inducerIDs[0]), mcParticles, pdgCode);
    if (motherIndex != -1) {
      const auto& mother = mcParticles.iteratorAt(motherIndex);

      // Daughter indices are the inclusive [first, last] range stored on the mother.
      // Resolve them on the full MC table, same index space as the cluster labels.
      if (mother.has_daughters()) {
        const auto daughterIds = mother.daughtersIds();
        const bool hasTwoDaughters = daughterIds[1] == daughterIds[0] + 1; // o2-linter: disable=magic-number (two-body decay)
        if (hasTwoDaughters) {
          const auto& daughter1 = mcParticles.iteratorAt(daughterIds[0]);
          const auto& daughter2 = mcParticles.iteratorAt(daughterIds[1]);
          if (daughter1.pdgCode() == PDG_t::kGamma && daughter2.pdgCode() == PDG_t::kGamma) {
            // include the decay photons themselves, since unconverted photons are usually the cluster inducers
            std::vector<int> fullDecayChain1{daughterIds[0]};
            std::vector<int> fullDecayChain2{daughterIds[1]};
            getDaughtersInChain(daughter1, mcParticles, fullDecayChain1);
            getDaughtersInChain(daughter2, mcParticles, fullDecayChain2);
            bool photon1Found = false;
            bool photon2Found = false;

            // check if any of the particles in the fullDecayChain are leading or subleading in the cluster
            for (const auto& particleID : fullDecayChain1) {
              if (particleID == inducerIDs[0] || particleID == inducerIDs[1]) {
                photon1Found = true;
              }
            }
            for (const auto& particleID : fullDecayChain2) {
              if (particleID == inducerIDs[0] || particleID == inducerIDs[1]) {
                photon2Found = true;
              }
            }
            if (photon1Found && photon2Found) {
              isMerged = true;
            }
          }
        }
      }
    }
    return isMerged;
  }

  // determine cluster origin
  /// \brief Gets the origin bitmap for a cluster
  /// \param cluster The cluster to check
  /// \param mcParticles The MC particles collection
  /// \return A pair containing the bitmap of the origin of the particle, as well as the MC index of the associated MC gen particle
  template <typename T, typename U>
  std::pair<uint16_t, int> getClusterOrigin(const T& cluster, U const& mcParticles)
  {
    uint16_t origin = 0;
    int returnMCIndex = -1;
    auto inducerIDs = cluster.mcParticlesIds();
    if (inducerIDs.size() == 0) {
      SETBIT(origin, static_cast<uint16_t>(gjanalysis::ClusterOrigin::kUnknown));
      return std::make_pair(origin, returnMCIndex);
    }

    // loop over all inducers and print their energy
    LOG(debug) << "Cluster with energy: " << cluster.energy() << " and nInducers: " << inducerIDs.size();
    LOG(debug) << "Number of stored amplitudes: " << cluster.amplitudeA().size();
    int aCounter = 0;
    for (const auto& inducerID : inducerIDs) {
      const auto& inducer = mcParticles.iteratorAt(inducerID);
      int motherPDG = -1;
      if (inducer.has_mothers()) {
        motherPDG = inducer.template mothers_as<aod::JMcParticles>()[0].pdgCode();
      }
      LOG(debug) << "Inducer energy: " << inducer.energy() << " amplitude: " << cluster.amplitudeA()[aCounter] << " and PDG: " << inducer.pdgCode() << " isPhysicalPrimary: " << inducer.isPhysicalPrimary() << " motherPDG: " << motherPDG;
      aCounter++;
    }

    // check if leading energy contribution is from a photon
    const auto& leadingParticle = mcParticles.iteratorAt(inducerIDs[0]);
    LOG(debug) << "Leading particle: PDG" << leadingParticle.pdgCode();
    // leading particle primary ID
    int leadingParticlePrimaryID = findPhysicalPrimaryInChain(leadingParticle);
    LOG(debug) << "Leading particle primary ID: " << leadingParticlePrimaryID;
    if (leadingParticlePrimaryID == -1) {
      SETBIT(origin, static_cast<uint16_t>(gjanalysis::ClusterOrigin::kUnknown));
      return std::make_pair(origin, returnMCIndex);
    }
    const auto& leadingParticlePrimary = mcParticles.iteratorAt(leadingParticlePrimaryID);
    LOG(debug) << "Leading particle primary PDG: " << leadingParticlePrimary.pdgCode();
    if (leadingParticlePrimary.pdgCode() == PDG_t::kGamma) {
      LOG(debug) << "Leading particle primary is a photon";
      SETBIT(origin, static_cast<uint16_t>(gjanalysis::ClusterOrigin::kPhoton));
    }
    if (isPromptPhoton(leadingParticlePrimary)) {
      SETBIT(origin, static_cast<uint16_t>(gjanalysis::ClusterOrigin::kPromptPhoton));
      LOG(debug) << "Leading particle primary is a prompt photon";
    }
    if (isDirectPromptPhoton(leadingParticlePrimary)) {
      SETBIT(origin, static_cast<uint16_t>(gjanalysis::ClusterOrigin::kDirectPromptPhoton));
      LOG(debug) << "Leading particle primary is a direct prompt photon";
    }
    if (isFragmentationPhoton(leadingParticlePrimary)) {
      SETBIT(origin, static_cast<uint16_t>(gjanalysis::ClusterOrigin::kFragmentationPhoton));
      LOG(debug) << "Leading particle primary is a fragmentation photon";
    }
    if (isDecayPhoton(leadingParticlePrimary)) {
      SETBIT(origin, static_cast<uint16_t>(gjanalysis::ClusterOrigin::kDecayPhoton));
      LOG(debug) << "Leading particle primary is a decay photon";
    }
    if (isDecayPhotonPi0(leadingParticlePrimary)) {
      SETBIT(origin, static_cast<uint16_t>(gjanalysis::ClusterOrigin::kDecayPhotonPi0));
      LOG(debug) << "Leading particle primary is a decay photon from pi0";
    }
    if (isDecayPhotonEta(leadingParticlePrimary)) {
      SETBIT(origin, static_cast<uint16_t>(gjanalysis::ClusterOrigin::kDecayPhotonEta));
      LOG(debug) << "Leading particle primary is a decay photon from eta";
    }

    // for all the cases so far, we can use as MC index the index of the leading particle primary
    returnMCIndex = leadingParticlePrimaryID;

    // Do checks if a cluster is a merged pi0 decay
    // we classify a cluster as merged pi0 if the leading and subleading contribution to a cluster come from two photons that are part of a pi0 decay
    if (isMergedFromPDGDecay(cluster, mcParticles, PDG_t::kPi0)) {
      SETBIT(origin, static_cast<uint16_t>(gjanalysis::ClusterOrigin::kMergedPi0));
      LOG(debug) << "Cluster is a merged pi0";
      // if this is a merged pion decay, it should return the MC index of the pi0 mother (it is ensured that this is properly returned otherwise we would not be in this if statement)
      returnMCIndex = getIndexMotherChain(mcParticles.iteratorAt(inducerIDs[0]), mcParticles, PDG_t::kPi0);
    }
    if (isMergedFromPDGDecay(cluster, mcParticles, Pdg::kEta)) {
      SETBIT(origin, static_cast<uint16_t>(gjanalysis::ClusterOrigin::kMergedEta));
      LOG(debug) << "Cluster is a merged eta";
      returnMCIndex = getIndexMotherChain(mcParticles.iteratorAt(inducerIDs[0]), mcParticles, Pdg::kEta);
    }

    // check if photon conversion
    // check that leading contribution is an electron or positron
    LOG(debug) << "Checking if cluster is a converted photon";
    if (std::abs(leadingParticle.pdgCode()) == PDG_t::kElectron) {
      // make sure this electron is not a physicsl primary and has mothers
      if (!leadingParticle.isPhysicalPrimary() && leadingParticle.has_mothers()) {
        const auto mothers = leadingParticle.template mothers_as<aod::JMcParticles>();
        if (mothers.size() > 0) {
          LOG(debug) << "Got the mother";
          const auto& mother = mothers[0];
          if (mother.pdgCode() == PDG_t::kGamma && mother.has_daughters()) {
            LOG(debug) << "Got the mother with PDG 22 and daughters";
            const auto& daughters = mother.template daughters_as<aod::JMcParticles>();
            // check that mother has exactly two daughters which are e+ and e-
            if (daughters.size() == 2) { // o2-linter: disable=magic-number (it is just counting number of daughters)
              LOG(debug) << "Got the daughters";
              if ((daughters.iteratorAt(0).pdgCode() == PDG_t::kElectron && daughters.iteratorAt(1).pdgCode() == PDG_t::kPositron) || (daughters.iteratorAt(0).pdgCode() == PDG_t::kPositron && daughters.iteratorAt(1).pdgCode() == PDG_t::kElectron)) {
                SETBIT(origin, static_cast<uint16_t>(gjanalysis::ClusterOrigin::kConvertedPhoton));
                LOG(debug) << "Cluster is a converted photon";
                // if we found a converted photon, it should use for the the MC index the one of the photon
                returnMCIndex = mother.globalIndex();
              }
            }
          }
        }
      }
    }
    // display bit origin
    LOG(debug) << "Origin bits: " << std::bitset<16>(origin);
    return std::make_pair(origin, returnMCIndex);
  }

  // ---------------------
  // Processing functions
  // ---------------------
  // WARNING: This function always has to run first in the processing chain
  /// \brief Clears collision mapping at the start of each dataframe
  /// \param collisions The collisions collection
  void processClearMaps(aod::JetCollisions const&)
  {
    collisionMapping.clear();
    mcCollisionsMultiRecCollisions.clear();
    mcCollisionsWithPrimaryRec.clear();
    mcJetIndexMapping.clear();
  }

  // WARNING: This function always has to run second in the processing chain
  Preslice<EmcClusters> clustersPerCollision = aod::jcluster::collisionId;
  /// \brief Processes MC event matching QA and fills the gen level photon event selection THnSparse
  /// \param mcCollision The MC collision to process
  /// \param collisions The rec collisions collection
  /// \param mcgenparticles The MC particles collection
  /// \param clusters The EMCAL clusters collection
  void processMCCollisionsMatching(aod::JetMcCollision const& mcCollision, soa::SmallGroups<aod::JetCollisionsMCD> const& collisions, aod::JetParticles const& mcgenparticles, EmcClusters const& clusters)
  {
    if (mcCollision.weight() == 0) {
      return;
    }

    // determine number of selected rec collisions and the highest event selection step reached by any rec collision
    int nRecCollisions = 0;
    EventSelectionStep highestStep = kNoRecCollision;
    mHistograms.fill(HIST("mcCollisionsWithRecCollisions"), 0);
    for (auto const& collision : collisions) {
      EventSelectionStep step = getEventSelectionStep(collision);
      if (step == kEMCalReadout) {
        nRecCollisions++;
        auto clustersOfCollision = clusters.sliceBy(clustersPerCollision, collision.globalIndex());
        if (hasClusterAboveThreshold(clustersOfCollision)) {
          step = kClusterE;
        }
      }
      highestStep = std::max(highestStep, step);
    }
    if (nRecCollisions == 0) {
      mHistograms.fill(HIST("mcCollisionsWithRecCollisions"), 3);
    }
    if (nRecCollisions == 1) {
      mHistograms.fill(HIST("mcCollisionsWithRecCollisions"), 1);
    }
    if (nRecCollisions > 1) {
      mHistograms.fill(HIST("mcCollisionsWithRecCollisions"), 2);
      mcCollisionsMultiRecCollisions.push_back(mcCollision.globalIndex());
    }

    // loop over mcgenparticles
    for (auto const& particle : mcgenparticles) {
      if (!particle.isPhysicalPrimary()) {
        continue;
      }
      if (particle.pdgCode() != PDG_t::kGamma) {
        continue;
      }
      mHistograms.fill(HIST("numberRecCollisionsVsPhotonPt"), nRecCollisions, particle.pt());
    }

    // fill gen level photon event selection THnSparse (MB gap events are never stored, so they are excluded here as well)
    if (mcCollision.getSubGeneratorId() == jetderiveddatautilities::JCollisionSubGeneratorId::mbGap) {
      return;
    }
    buildKdTree(mcCollision, mcgenparticles);
    const int nSelectedRecCollisionsBin = std::min(nRecCollisions, 2);
    for (auto const& particle : mcgenparticles) {
      if (!particle.isPhysicalPrimary() || particle.pdgCode() != PDG_t::kGamma) {
        continue;
      }
      if (particle.pt() < minMCGenPt || std::abs(particle.eta()) > MaxGenPhotonEta) {
        continue;
      }
      double mcIsolation = chIsoInCone(particle, isoR, true);
      GenPhotonCategory category = getGenPhotonCategory(getMCParticleOrigin(particle));
      mHistograms.fill(HIST("mcGenPhotonEventSelection"), particle.pt(), particle.eta(), mcIsolation, category, highestStep, nSelectedRecCollisionsBin, mcCollision.weight());
    }
  }

  /// \brief Processes data events in data fill event table
  /// \param collision The collision to process
  /// \param clusters The EMCAL clusters in the event
  void processEventData(soa::Join<aod::JetCollisions, aod::BkgChargedRhos>::iterator const& collision, EmcClusters const& clusters)
  {
    if (!isEventAccepted(collision) || !hasClusterAboveThreshold(clusters)) {
      return;
    }
    mHistograms.fill(HIST("eventQA"), 5);

    eventsTable(collision.multFT0M(), collision.centFT0M(), collision.rho(), collision.eventSel(), collision.trackOccupancyInTimeRange(), collision.alias_raw());
    collisionMapping[collision.globalIndex()] = {.index = eventsTable.lastIndex(), .passedClusterCut = true};
  }

  using MCCol = o2::soa::Join<aod::JMcCollisions, aod::BkgChargedMcRhos>;

  /// \brief Processes MC events and fills rec and MC event tables (disable processEventData)
  /// Events failing only the cluster energy cut are stored as well (flagged via passedClusterCut), but only gen level tables are filled for them
  /// \param collision The collision to process
  /// \param clusters The EMCAL clusters in the event
  /// \param mcgenparticles The MC particles collection
  /// \param mcCollisions The MC collisions collection
  void processEventMC(soa::Join<aod::JetCollisions, aod::BkgChargedRhos, JMcCollisionLbs>::iterator const& collision, EmcClusters const& clusters, aod::JetParticles const& mcgenparticles, MCCol const&)
  {
    if (!isEventAccepted(collision)) {
      return;
    }
    bool passedClusterCut = hasClusterAboveThreshold(clusters);
    if (passedClusterCut) {
      mHistograms.fill(HIST("eventQA"), 5);
    }

    // check that this event has a MC collision
    if (!collision.has_mcCollision()) {
      return;
    }
    if (passedClusterCut) {
      mHistograms.fill(HIST("eventQA"), 6);
    }

    // check if this event is not MB gap event
    if (collision.getSubGeneratorId() == jetderiveddatautilities::JCollisionSubGeneratorId::mbGap) {
      return;
    }
    if (passedClusterCut) {
      mHistograms.fill(HIST("eventQA"), 7);
    }

    // events failing the cluster energy cut are only stored if they contain at least one gen level particle that would be stored
    if (!passedClusterCut) {
      auto particlesPerMcCollision = mcgenparticles.sliceBy(particlesPerMcCollisions, collision.mcCollisionId());
      bool hasStoredGenParticle = false;
      for (const auto& particle : particlesPerMcCollision) {
        if (isStoredGenParticle(particle)) {
          hasStoredGenParticle = true;
          break;
        }
      }
      if (!hasStoredGenParticle) {
        return;
      }
    }

    // fill rec collision table
    eventsTable(collision.multFT0M(), collision.centFT0M(), collision.rho(), collision.eventSel(), collision.trackOccupancyInTimeRange(), collision.alias_raw());

    // fill collision mapping
    collisionMapping[collision.globalIndex()] = {.index = eventsTable.lastIndex(), .passedClusterCut = passedClusterCut};

    auto mcCollision = collision.mcCollision_as<MCCol>();

    bool isMultipleAssigned = false;
    // check if we are dealing with a rec collision matched to a MC collision that was matched to multiple rec collisions
    if (std::find(mcCollisionsMultiRecCollisions.begin(), mcCollisionsMultiRecCollisions.end(), mcCollision.globalIndex()) != mcCollisionsMultiRecCollisions.end()) {
      isMultipleAssigned = true;
    }
    // the first stored rec collision of each MC collision is flagged as primary
    bool isPrimaryRecCollision = mcCollisionsWithPrimaryRec.insert(mcCollision.globalIndex()).second;
    mcEventsTable(eventsTable.lastIndex(), mcCollision.weight(), mcCollision.rho(), mcCollision.ptHard(), isMultipleAssigned, passedClusterCut, isPrimaryRecCollision);
  }

  // ---------------------
  // Processing functions can be safely added below this line
  // ---------------------

  // define cluster filter. It selects only those clusters which are of the type
  // sadly passing of the string at runtime is not possible for technical region so cluster definition is
  // an integer instead
  PresliceUnsorted<aod::JEMCTracks> emcTrackPerTrack = aod::jemctrack::trackId;
  // Process clusters
  /// \brief Processes clusters and fills cluster table
  /// \param collision The collision to process
  /// \param clusters The EMCAL clusters to process
  /// \param tracks The tracks collection
  /// \param emctracks The EMCAL tracks collection from track matching
  void processClusters(soa::Join<aod::JetCollisions, aod::BkgChargedRhos>::iterator const& collision, EmcClusters const& clusters, aod::JetTracks const& tracks, aod::JEMCTracks const& emctracks)
  {
    // event selection
    int32_t storedColIndex = getStoredColIndex(collision);
    if (storedColIndex == -1) {
      return;
    }

    // loop over tracks one time for QA
    runTrackQA(collision, tracks);

    // build kd tree for tracks and mc particles
    buildKdTree(collision, tracks);

    // loop over clusters
    for (const auto& cluster : clusters) {

      // fill histograms
      mHistograms.fill(HIST("clusterE"), cluster.energy());

      double isoraw = chIsoInCone(cluster, isoR, false);
      double perpconerho = chPerpConeRho(cluster, isoR, false);

      // find closest matched track
      double dEta = 0;
      double dPhi = 0;
      // double dRMin = 100;
      double p = -1;

      // do track matching
      auto tracksofcluster = cluster.matchedTracks_as<aod::JetTracks>();
      for (const auto& track : tracksofcluster) {
        if (!isTrackSelected(track)) {
          continue;
        }
        auto emcTracksPerTrack = emctracks.sliceBy(emcTrackPerTrack, track.globalIndex());
        auto emcTrack = emcTracksPerTrack.iteratorAt(0);
        // find closest track that still has E/p < trackMatchingEoverP
        if (cluster.energy() / track.p() > trackMatchingEoverP) {
          continue;
        }
        dEta = cluster.eta() - emcTrack.etaEmcal();
        dPhi = RecoDecay::constrainAngle(RecoDecay::constrainAngle(emcTrack.phiEmcal(), -o2::constants::math::PI) - RecoDecay::constrainAngle(cluster.phi(), -o2::constants::math::PI), -o2::constants::math::PI);
        p = track.p();
        break;
      }
      gammasTable(storedColIndex, cluster.energy(), cluster.definition(), cluster.eta(), cluster.phi(), cluster.m02(), cluster.m20(), cluster.nCells(), cluster.time(), cluster.isExotic(), cluster.distanceToBadChannel(), cluster.nlm(), isoraw, perpconerho, dPhi, dEta, p);
    }

    // dummy loop over tracks
    for (const auto& track : tracks) {
      mHistograms.fill(HIST("trackPt"), track.pt());
    }
  }
  /// \brief Processes MC cluster information (rec level)
  /// \param collision The collision to process
  /// \param mcClusters The MC clusters to process
  /// \param mcParticles The MC particles collection
  void processClustersMCInfo(soa::Join<aod::JetCollisions, aod::BkgChargedRhos>::iterator const& collision, EmcMCClusters const& mcClusters, aod::JMcParticles const& mcParticles)
  {
    // event selection
    int32_t storedColIndex = getStoredColIndex(collision);
    if (storedColIndex == -1) {
      return;
    }
    // loop over mcClusters
    // TODO: add weights
    for (const auto& mcCluster : mcClusters) {
      mHistograms.fill(HIST("clusterMC_E_All"), mcCluster.energy());
      auto [origin, mcIndex] = getClusterOrigin(mcCluster, mcParticles);
      // amplitudes are already stored as energy fractions
      // check is needed because in rare cases xtalk produces empty list
      const auto& amplitudes = mcCluster.amplitudeA();
      float leadingEnergyFraction = amplitudes.empty() ? InvalidValue : amplitudes[0];
      // Fill MC origin QA histograms
      if (TESTBIT(origin, static_cast<uint16_t>(gjanalysis::ClusterOrigin::kPhoton))) {
        mHistograms.fill(HIST("clusterMC_E_Photon"), mcCluster.energy());
        mHistograms.fill(HIST("clusterMC_m02_Photon"), mcCluster.m02());
      }
      if (TESTBIT(origin, static_cast<uint16_t>(gjanalysis::ClusterOrigin::kPromptPhoton))) {
        mHistograms.fill(HIST("clusterMC_E_PromptPhoton"), mcCluster.energy());
        mHistograms.fill(HIST("clusterMC_m02_PromptPhoton"), mcCluster.m02());
      }
      if (TESTBIT(origin, static_cast<uint16_t>(gjanalysis::ClusterOrigin::kDirectPromptPhoton))) {
        mHistograms.fill(HIST("clusterMC_E_DirectPromptPhoton"), mcCluster.energy());
        mHistograms.fill(HIST("clusterMC_m02_DirectPromptPhoton"), mcCluster.m02());
      }
      if (TESTBIT(origin, static_cast<uint16_t>(gjanalysis::ClusterOrigin::kFragmentationPhoton))) {
        mHistograms.fill(HIST("clusterMC_E_FragmentationPhoton"), mcCluster.energy());
        mHistograms.fill(HIST("clusterMC_m02_FragmentationPhoton"), mcCluster.m02());
      }
      if (TESTBIT(origin, static_cast<uint16_t>(gjanalysis::ClusterOrigin::kDecayPhoton))) {
        mHistograms.fill(HIST("clusterMC_E_DecayPhoton"), mcCluster.energy());
        mHistograms.fill(HIST("clusterMC_m02_DecayPhoton"), mcCluster.m02());
      }
      if (TESTBIT(origin, static_cast<uint16_t>(gjanalysis::ClusterOrigin::kDecayPhotonPi0))) {
        mHistograms.fill(HIST("clusterMC_E_DecayPhotonPi0"), mcCluster.energy());
        mHistograms.fill(HIST("clusterMC_m02_DecayPhotonPi0"), mcCluster.m02());
      }
      if (TESTBIT(origin, static_cast<uint16_t>(gjanalysis::ClusterOrigin::kDecayPhotonEta))) {
        mHistograms.fill(HIST("clusterMC_E_DecayPhotonEta"), mcCluster.energy());
        mHistograms.fill(HIST("clusterMC_m02_DecayPhotonEta"), mcCluster.m02());
      }
      if (TESTBIT(origin, static_cast<uint16_t>(gjanalysis::ClusterOrigin::kMergedPi0))) {
        mHistograms.fill(HIST("clusterMC_E_MergedPi0"), mcCluster.energy());
        mHistograms.fill(HIST("clusterMC_m02_MergedPi0"), mcCluster.m02());
      }
      if (TESTBIT(origin, static_cast<uint16_t>(gjanalysis::ClusterOrigin::kMergedEta))) {
        mHistograms.fill(HIST("clusterMC_E_MergedEta"), mcCluster.energy());
        mHistograms.fill(HIST("clusterMC_m02_MergedEta"), mcCluster.m02());
      }
      if (TESTBIT(origin, static_cast<uint16_t>(gjanalysis::ClusterOrigin::kConvertedPhoton))) {
        mHistograms.fill(HIST("clusterMC_E_ConvertedPhoton"), mcCluster.energy());
        mHistograms.fill(HIST("clusterMC_m02_ConvertedPhoton"), mcCluster.m02());
      }

      // determine properties fo particle that produced the given cluster
      float mcIsolation = -1;
      float mcEnergy = InvalidValue;
      float mcPt = InvalidValue;
      float mcEta = InvalidValue;
      float mcPhi = InvalidValue;
      if (mcIndex != -1) {
        const auto& mcParticle = mcParticles.iteratorAt(mcIndex);
        mcIsolation = chIsoInCone(mcParticle, isoR, true);
        mcEnergy = mcParticle.energy();
        mcPt = mcParticle.pt();
        mcEta = mcParticle.eta();
        mcPhi = mcParticle.phi();
      }

      // fill table
      gammaMCInfosTable(storedColIndex, origin, leadingEnergyFraction, mcEta, mcPhi, mcEnergy, mcPt, mcIsolation);
    }
  }

  /// \brief Fills the charged jet table with jet information and calculates jet properties
  /// \param storedColIndex The stored collision index
  /// \param jet The jet to process
  /// \param tracks The tracks collection
  template <typename T, typename U>
  void fillChargedJetTable(int32_t storedColIndex, T const& jet, U const& /*tracks*/)
  {
    if (jet.pt() < jetPtMin) {
      return;
    }
    ushort nconst = 0;
    float leadingTrackPt = 0;
    for (const auto& constituent : jet.template tracks_as<aod::JetTracks>()) {
      mHistograms.fill(HIST("chjetpt_vs_constpt"), jet.pt(), constituent.pt());
      nconst++;
      if (constituent.pt() > leadingTrackPt) {
        leadingTrackPt = constituent.pt();
      }
    }
    double perpconerho = chPerpConeRho(jet, perpConeJetR, false);
    chargedJetsTable(storedColIndex, jet.pt(), jet.eta(), jet.phi(), jet.r(), jet.energy(), jet.mass(), jet.area(), leadingTrackPt, perpconerho, nconst);
    mHistograms.fill(HIST("chjetPtEtaPhi"), jet.pt(), jet.eta(), jet.phi());
    mHistograms.fill(HIST("chjetPt"), jet.pt());
  }

  /// \brief Fills the substructure table with z and theta values for each splitting in the jet
  /// \param jetGlobalIndex The global index of the stored jet in the GjChargedJets table
  /// \param jet The jet to process
  /// \param tracks The tracks collection
  template <typename T, typename U>
  void fillSubstructureTable(int32_t storedColIndex, T const& jet, U const& /*tracks*/)
  {
    // adjust settings according to the jet radius
    jetReclusterer.jetR = jet.r() / 100.0;
    // clear vectors
    energyMotherVec.clear();
    ptLeadingVec.clear();
    ptSubLeadingVec.clear();
    thetaVec.clear();
    jetReclustered.clear();
    jetConstituents.clear();

    if (jet.pt() < jetPtMin) {
      return;
    }
    for (const auto& jetConstituent : jet.template tracks_as<U>()) {
      fastjetutilities::fillTracks(jetConstituent, jetConstituents, jetConstituent.globalIndex());
    }

    fastjet::ClusterSequenceArea clusterSeq(jetReclusterer.findJets(jetConstituents, jetReclustered));
    jetReclustered = sorted_by_pt(jetReclustered);

    if (jetReclustered.empty()) {
      return;
    }

    fastjet::PseudoJet daughterSubJet = jetReclustered[0];
    fastjet::PseudoJet parentSubJet1;
    fastjet::PseudoJet parentSubJet2;

    // Iterate through the Cambridge/Aachen tree and store all z, theta pairs
    while (daughterSubJet.has_parents(parentSubJet1, parentSubJet2)) {
      if (parentSubJet1.perp() < parentSubJet2.perp()) {
        std::swap(parentSubJet1, parentSubJet2);
      }

      energyMotherVec.push_back(daughterSubJet.e());
      ptLeadingVec.push_back(parentSubJet1.pt());
      ptSubLeadingVec.push_back(parentSubJet2.pt());
      thetaVec.push_back(parentSubJet1.delta_R(parentSubJet2));

      // Continue with harder parent
      daughterSubJet = parentSubJet1;
    }

    // Fill one row per jet with all splittings stored as vectors
    // Pass the jet's global index to associate this substructure entry with the jet
    jetSubstructuresTable(storedColIndex, energyMotherVec, ptLeadingVec, ptSubLeadingVec, thetaVec);
  }

  /// \brief Fills the MC gen-level substructure table for each splitting in the jet
  /// \param storedColIndex The stored collision index
  /// \param jet The MC particle-level jet to process
  /// \param mcparticles The MC particles collection
  template <typename T, typename U>
  void fillMCSubstructureTable(int32_t storedColIndex, T const& jet, U const& /*mcparticles*/)
  {
    // adjust settings according to the jet radius
    jetReclusterer.jetR = jet.r() / 100.0;
    // clear vectors
    energyMotherVec.clear();
    ptLeadingVec.clear();
    ptSubLeadingVec.clear();
    thetaVec.clear();
    jetReclustered.clear();
    jetConstituents.clear();

    if (jet.pt() < jetPtMin) {
      return;
    }
    for (const auto& jetConstituent : jet.template tracks_as<U>()) {
      fastjetutilities::fillTracks(jetConstituent, jetConstituents, jetConstituent.globalIndex());
    }

    fastjet::ClusterSequenceArea clusterSeq(jetReclusterer.findJets(jetConstituents, jetReclustered));
    jetReclustered = sorted_by_pt(jetReclustered);

    if (jetReclustered.empty()) {
      return;
    }

    fastjet::PseudoJet daughterSubJet = jetReclustered[0];
    fastjet::PseudoJet parentSubJet1;
    fastjet::PseudoJet parentSubJet2;

    while (daughterSubJet.has_parents(parentSubJet1, parentSubJet2)) {
      if (parentSubJet1.perp() < parentSubJet2.perp()) {
        std::swap(parentSubJet1, parentSubJet2);
      }

      energyMotherVec.push_back(daughterSubJet.e());
      ptLeadingVec.push_back(parentSubJet1.pt());
      ptSubLeadingVec.push_back(parentSubJet2.pt());
      thetaVec.push_back(parentSubJet1.delta_R(parentSubJet2));

      // Continue with harder parent
      daughterSubJet = parentSubJet1;
    }

    mcJetSubstructuresTable(storedColIndex, energyMotherVec, ptLeadingVec, ptSubLeadingVec, thetaVec);
  }

  Filter jetCuts = aod::jet::pt > jetPtMin;
  /// \brief Processes charged jets and fills jet table
  /// \param collision The collision to process
  /// \param chargedJets The charged jets to process
  /// \param tracks The tracks collection
  void processChargedJetsData(soa::Join<aod::JetCollisions, aod::BkgChargedRhos>::iterator const& collision, soa::Filtered<soa::Join<aod::ChargedJets, aod::ChargedJetConstituents>> const& chargedJets, aod::JetTracks const& tracks)
  {
    // event selection
    int32_t storedColIndex = getStoredColIndex(collision);
    if (storedColIndex == -1) {
      return;
    }

    // build kd tree for tracks (needed for perpendicular cone rho calculation)
    buildKdTree(collision, tracks);

    // loop over charged jets
    for (const auto& jet : chargedJets) {
      // Fill jet table and get the stored jet's global index
      fillChargedJetTable(storedColIndex, jet, tracks);

      // Fill substructure table if enabled and jet was stored
      if (calculateJetSubstructure) {
        fillSubstructureTable(storedColIndex, jet, tracks);
      }
    }
  }

  Preslice<aod::JetParticles> particlesPerMcCollisions = aod::jmcparticle::mcCollisionId;
  /// \brief Processes MC particles and fills MC particle table
  /// \param collision The collision to process
  /// \param mcgenparticles The MC particles to process
  void processMCParticles(soa::Join<aod::JetCollisions, aod::BkgChargedRhos, JMcCollisionLbs>::iterator const& collision, aod::JetParticles const& mcgenparticles, MCCol const&)
  {
    // event selection (without cluster energy cut)
    int32_t storedColIndex = getStoredColIndex(collision, false);
    if (storedColIndex == -1) {
      return;
    }

    if (!collision.has_mcCollision()) {
      return;
    }

    // only storing MC particles if we found a reconstructed collision
    auto particlesPerMcCollision = mcgenparticles.sliceBy(particlesPerMcCollisions, collision.mcCollisionId());

    // build kd tree for mc particles
    buildKdTree(collision.mcCollision_as<MCCol>(), particlesPerMcCollision);

    // Now we want to store every pi0 and every prompt photon that we find on generator level
    for (const auto& particle : particlesPerMcCollision) {
      // only store photons and pi0s above a given threshold
      if (!isStoredGenParticle(particle)) {
        continue;
      }

      // check the origin of the particle
      uint16_t origin = getMCParticleOrigin(particle);
      double mcIsolation = chIsoInCone(particle, isoR, true);
      mcParticlesTable(storedColIndex, particle.energy(), particle.eta(), particle.phi(), particle.pt(), particle.pdgCode(), mcIsolation, origin);

      // DEBUGGING for photons. If it is a photon, print the origin and then print the chain
      // leaving this in here
      // if (particle.pdgCode() == PDG_t::kGamma) {
      //   LOG(info) << "Particle PDG: " << particle.pdgCode() << " isPhysicalPrimary: " << particle.isPhysicalPrimary() << " getGenStatusCode: " << particle.getGenStatusCode();
      //   LOG(info) << "Origin: " << "kPromptPhoton (" << (origin & (1 << static_cast<uint16_t>(gjanalysis::ParticleOrigin::kPromptPhoton))) << "), kDirectPromptPhoton (" << (origin & (1 << static_cast<uint16_t>(gjanalysis::ParticleOrigin::kDirectPromptPhoton))) << "), kFragmentationPhoton (" << (origin & (1 << static_cast<uint16_t>(gjanalysis::ParticleOrigin::kFragmentationPhoton))) << "), kDecayPhoton (" << (origin & (1 << static_cast<uint16_t>(gjanalysis::ParticleOrigin::kDecayPhoton))) << "), kDecayPhotonPi0 (" << (origin & (1 << static_cast<uint16_t>(gjanalysis::ParticleOrigin::kDecayPhotonPi0))) << "), kDecayPhotonEta (" << (origin & (1 << static_cast<uint16_t>(gjanalysis::ParticleOrigin::kDecayPhotonEta))) << "), kDecayPhotonOther (" << (origin & (1 << static_cast<uint16_t>(gjanalysis::ParticleOrigin::kDecayPhotonOther))) << "), kPi0 (" << (origin & (1 << static_cast<uint16_t>(gjanalysis::ParticleOrigin::kPi0))) << ")";
      //   LOG(info) << "Mother chain: ";
      //   printMotherChain(particle);
      // }

      // fill mc gen trigger particle histograms
      mHistograms.fill(HIST("mcGenTrigger_E"), particle.energy());
      mHistograms.fill(HIST("mcGenTrigger_Eta"), particle.eta());
      mHistograms.fill(HIST("mcGenTrigger_Phi"), particle.phi());
      mHistograms.fill(HIST("mcGenTrigger_Pt"), particle.pt());
      if (TESTBIT(origin, static_cast<uint16_t>(gjanalysis::ParticleOrigin::kPromptPhoton))) {
        mHistograms.fill(HIST("mcGenTrigger_E_PromptPhoton"), particle.energy());
      }
      if (TESTBIT(origin, static_cast<uint16_t>(gjanalysis::ParticleOrigin::kDirectPromptPhoton))) {
        mHistograms.fill(HIST("mcGenTrigger_E_DirectPromptPhoton"), particle.energy());
      }
      if (TESTBIT(origin, static_cast<uint16_t>(gjanalysis::ParticleOrigin::kFragmentationPhoton))) {
        mHistograms.fill(HIST("mcGenTrigger_E_FragmentationPhoton"), particle.energy());
      }
      if (TESTBIT(origin, static_cast<uint16_t>(gjanalysis::ParticleOrigin::kDecayPhoton))) {
        mHistograms.fill(HIST("mcGenTrigger_E_DecayPhoton"), particle.energy());
      }
      if (TESTBIT(origin, static_cast<uint16_t>(gjanalysis::ParticleOrigin::kDecayPhotonPi0))) {
        mHistograms.fill(HIST("mcGenTrigger_E_DecayPhotonPi0"), particle.energy());
      }
      if (TESTBIT(origin, static_cast<uint16_t>(gjanalysis::ParticleOrigin::kDecayPhotonEta))) {
        mHistograms.fill(HIST("mcGenTrigger_E_DecayPhotonEta"), particle.energy());
      }
      if (TESTBIT(origin, static_cast<uint16_t>(gjanalysis::ParticleOrigin::kDecayPhotonOther))) {
        mHistograms.fill(HIST("mcGenTrigger_E_DecayPhotonOther"), particle.energy());
      }
      if (TESTBIT(origin, static_cast<uint16_t>(gjanalysis::ParticleOrigin::kPi0))) {
        mHistograms.fill(HIST("mcGenTrigger_E_Pi0"), particle.energy());
      }
    }
  }

  // NOTE: The KD tree is now built lazily in each function that needs it, so execution order is no longer critical
  Preslice<aod::ChargedMCParticleLevelJets> pJetsPerMcCollisions = aod::jmcparticle::mcCollisionId;
  /// \brief Processes MC particle level charged jets and fills MC jet table
  /// \param collision The collision to process
  /// \param chargedJets The MC particle level charged jets to process
  /// \param mcgenparticles The MC particles collection
  /// \param mcCollisions The MC collisions collection
  void processChargedJetsMCP(soa::Join<aod::JetCollisions, aod::BkgChargedRhos, JMcCollisionLbs>::iterator const& collision, soa::Filtered<soa::Join<aod::ChargedMCParticleLevelJets, aod::ChargedMCParticleLevelJetConstituents>> const& chargedJets, aod::JetParticles const& mcgenparticles, MCCol const&)
  {
    // event selection (without cluster energy cut)
    int32_t storedColIndex = getStoredColIndex(collision, false);
    if (storedColIndex == -1) {
      return;
    }
    // loop over charged jets
    if (!collision.has_mcCollision()) {
      return;
    }

    // build kd tree for mc particles (needed for perpendicular cone rho calculation)
    auto particlesPerMcCollision = mcgenparticles.sliceBy(particlesPerMcCollisions, collision.mcCollisionId());
    buildKdTree(collision.mcCollision_as<MCCol>(), particlesPerMcCollision);

    int localIndex = 0;
    auto pjetsPerMcCollision = chargedJets.sliceBy(pJetsPerMcCollisions, collision.mcCollisionId());
    for (const auto& pjet : pjetsPerMcCollision) {
      // fill MC particle level jet table
      float perpconerho = chPerpConeRho(pjet, perpConeJetR, true);
      mcJetsTable(storedColIndex, pjet.pt(), pjet.eta(), pjet.phi(), pjet.r(), pjet.energy(), pjet.mass(), pjet.area(), perpconerho);
      mcJetIndexMapping[pjet.globalIndex()] = localIndex;
      localIndex++;
      mHistograms.fill(HIST("mcpJetPt"), pjet.pt());

      if (calculateJetSubstructure) {
        fillMCSubstructureTable(storedColIndex, pjet, mcgenparticles);
      }
    }
  }

  // NOTE: It is important that this function runs after the processChargedJetsMCP function (where the mc jet index mapping is built)
  using JetMCPTable = soa::Filtered<soa::Join<aod::ChargedMCParticleLevelJets, aod::ChargedMCParticleLevelJetConstituents, aod::ChargedMCParticleLevelJetsMatchedToChargedMCDetectorLevelJets>>;
  Filter jetCutsMCD = aod::jet::pt > jetPtMin;
  /// \brief Processes MC detector level charged jets and fills jet matching information
  /// \param collision The collision to process
  /// \param chargedJets The MC detector level charged jets to process
  /// \param tracks The tracks collection
  /// \param pjets The MC particle level jets collection (just loaded to have subscription to the table)
  void processChargedJetsMCD(soa::Join<aod::JetCollisions, aod::BkgChargedRhos>::iterator const& collision, soa::Filtered<soa::Join<aod::ChargedMCDetectorLevelJets, aod::ChargedMCDetectorLevelJetConstituents, aod::ChargedMCDetectorLevelJetsMatchedToChargedMCParticleLevelJets>> const& chargedJets, aod::JetTracks const& tracks, JetMCPTable const& /*pjets*/)
  {
    // event selection
    int32_t storedColIndex = getStoredColIndex(collision);
    if (storedColIndex == -1) {
      return;
    }

    // build kd tree for tracks (needed for perpendicular cone rho calculation)
    buildKdTree(collision, tracks);

    // loop over charged jets
    for (const auto& jet : chargedJets) {
      // Fill jet table and get the stored jet's global index
      fillChargedJetTable(storedColIndex, jet, tracks);

      // Fill substructure table if enabled and jet was stored
      if (calculateJetSubstructure) {
        fillSubstructureTable(storedColIndex, jet, tracks);
      }

      // Fill Matching information
      int iLocalIndexGeo = -1;
      int iLocalIndexPt = -1;
      // We will always store the information for both in our tree
      if (jet.has_matchedJetGeo()) {
        const auto& pjet = jet.template matchedJetGeo_first_as<JetMCPTable>();
        iLocalIndexGeo = mcJetIndexMapping[pjet.globalIndex()];
        mHistograms.fill(HIST("mcdJetPtVsTrueJetPtMatchingGeo"), jet.pt(), pjet.pt());
      }
      if (jet.has_matchedJetPt()) {
        const auto& pjet = jet.template matchedJetPt_first_as<JetMCPTable>();
        iLocalIndexPt = mcJetIndexMapping[pjet.globalIndex()];
        mHistograms.fill(HIST("mcdJetPtVsTrueJetPtMatchingPt"), jet.pt(), pjet.pt());
      }
      chJetMCInfosTable(storedColIndex, iLocalIndexGeo, iLocalIndexPt);
    }
  }
  // definition of all process switches, ordering is important!
  PROCESS_SWITCH(GammaJetTreeProducer, processClearMaps, "process function that clears all the maps in each dataframe", true); // always run first
  PROCESS_SWITCH(GammaJetTreeProducer, processMCCollisionsMatching, "Process MC event matching QA", false);
  PROCESS_SWITCH(GammaJetTreeProducer, processEventData, "Process event data", true);
  PROCESS_SWITCH(GammaJetTreeProducer, processEventMC, "Process MC event MC", false);
  PROCESS_SWITCH(GammaJetTreeProducer, processClusters, "Process EMCal clusters", true);
  PROCESS_SWITCH(GammaJetTreeProducer, processMCParticles, "Process MC particles", false); // has to run before processClustersMCInfo
  PROCESS_SWITCH(GammaJetTreeProducer, processClustersMCInfo, "Process MC cluster information", false);
  PROCESS_SWITCH(GammaJetTreeProducer, processChargedJetsData, "Process charged jets", true);
  PROCESS_SWITCH(GammaJetTreeProducer, processChargedJetsMCP, "Process MC particle level jets", false);
  PROCESS_SWITCH(GammaJetTreeProducer, processChargedJetsMCD, "Process MC detector level jets", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  WorkflowSpec workflow{
    adaptAnalysisTask<GammaJetTreeProducer>(context)};
  return workflow;
}
