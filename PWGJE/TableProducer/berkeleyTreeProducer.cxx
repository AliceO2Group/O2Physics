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

/// \file berkeleyTreeProducer.cxx
/// \brief Task to save MC events into the BerkeleyTree format
/// \author Vassu Doomra <vdoomra@berkeley.edu>
/// \author Tucker Hwang <mhwang@cern.ch>

#include "PWGJE/Core/JetDerivedDataUtilities.h"
#include "PWGJE/DataModel/GammaJetAnalysisTree.h"
#include "PWGJE/DataModel/Jet.h"
#include "PWGJE/DataModel/JetReducedData.h"

#include "Common/Core/RecoDecay.h"

#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/runDataProcessing.h>
#include <MathUtils/detail/TypeTruncation.h>

#include <TH1.h>
#include <TPDGCode.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

namespace o2::aod
{
namespace berkeleytree
{
DECLARE_SOA_COLUMN(RunNumber, runNumber, int);
DECLARE_SOA_COLUMN(VtxZ, vtxZ, float);
DECLARE_SOA_COLUMN(Weight, weight, float);
DECLARE_SOA_COLUMN(PtHat, ptHat, float);
DECLARE_SOA_COLUMN(Multiplicity, multiplicity, float);
DECLARE_SOA_COLUMN(Occupancy, occupancy, int);
DECLARE_SOA_COLUMN(EventSel, eventSel, uint16_t);
DECLARE_SOA_BITMAP_COLUMN(Rct, rct, 32);

DECLARE_SOA_COLUMN(DetPt, detPt, std::vector<float>);
DECLARE_SOA_COLUMN(DetEta, detEta, std::vector<float>);
DECLARE_SOA_COLUMN(DetPhi, detPhi, std::vector<float>);
DECLARE_SOA_COLUMN(DetTrackSel, detTrackSel, std::vector<uint8_t>);
DECLARE_SOA_COLUMN(DetMcId, detMcId, std::vector<int64_t>);

DECLARE_SOA_COLUMN(GenPt, genPt, std::vector<float>);
DECLARE_SOA_COLUMN(GenEta, genEta, std::vector<float>);
DECLARE_SOA_COLUMN(GenPhi, genPhi, std::vector<float>);
DECLARE_SOA_COLUMN(GenE, genE, std::vector<float>);
DECLARE_SOA_COLUMN(GenCharge, genCharge, std::vector<int>);
DECLARE_SOA_COLUMN(GenMcId, genMcId, std::vector<int64_t>);
DECLARE_SOA_COLUMN(PdgId, pdgId, std::vector<int>);

// GJ-specific extra columns
DECLARE_SOA_COLUMN(ClusE, clusE, std::vector<float>);
DECLARE_SOA_COLUMN(ClusEta, clusEta, std::vector<float>);
DECLARE_SOA_COLUMN(ClusPhi, clusPhi, std::vector<float>);
DECLARE_SOA_COLUMN(ClusM02, clusM02, std::vector<float>);
DECLARE_SOA_COLUMN(ClusM20, clusM20, std::vector<float>);
DECLARE_SOA_COLUMN(ClusTime, clusTime, std::vector<float>);
DECLARE_SOA_COLUMN(ClusNCells, clusNCells, std::vector<uint16_t>);
DECLARE_SOA_COLUMN(ClusNlm, clusNlm, std::vector<uint8_t>);
DECLARE_SOA_COLUMN(ClusExotic, clusExotic, std::vector<uint8_t>);
DECLARE_SOA_COLUMN(ClusDistBadCh, clusDistBadCh, std::vector<float>);
// DECLARE_SOA_COLUMN(ClusLeadCellE, clusLeadCellE, std::vector<float>); // just in case, might be useful later
DECLARE_SOA_COLUMN(ClusNMatch, clusNMatch, std::vector<uint8_t>); // stored in cluster order

// Cluster MC classification
DECLARE_SOA_COLUMN(ClusOrigin, clusOrigin, std::vector<uint16_t>);      // o2::aod::gjanalysis::ClusterOrigin
DECLARE_SOA_COLUMN(ClusTruthMcId, clusTruthMcId, std::vector<int64_t>); // leading contributor MC ID
DECLARE_SOA_COLUMN(ClusLeadFrac, clusLeadFrac, std::vector<float>);     // energy fraction of leading contributor (amplitudeA()[0]), -99 if no label

// Matched tracks
DECLARE_SOA_COLUMN(MatchPt, matchPt, std::vector<float>);
DECLARE_SOA_COLUMN(MatchP, matchP, std::vector<float>);
DECLARE_SOA_COLUMN(MatchTrackSel, matchTrackSel, std::vector<uint8_t>);
DECLARE_SOA_COLUMN(MatchDEta, matchDEta, std::vector<float>);
DECLARE_SOA_COLUMN(MatchDPhi, matchDPhi, std::vector<float>);

// Photons
DECLARE_SOA_COLUMN(PhotonPt, photonPt, std::vector<float>);
DECLARE_SOA_COLUMN(PhotonEta, photonEta, std::vector<float>);
DECLARE_SOA_COLUMN(PhotonPhi, photonPhi, std::vector<float>);
DECLARE_SOA_COLUMN(PhotonMcId, photonMcId, std::vector<int64_t>);
DECLARE_SOA_COLUMN(PhotonOrigin, photonOrigin, std::vector<uint16_t>); // o2::aod::gjanalysis::ParticleOrigin

} // namespace berkeleytree

DECLARE_SOA_TABLE(BerkeleyTree, "AOD", "BERKELEYTREE",
                  berkeleytree::RunNumber,
                  berkeleytree::VtxZ,
                  berkeleytree::Weight,
                  berkeleytree::PtHat,
                  berkeleytree::Multiplicity,
                  berkeleytree::EventSel,
                  berkeleytree::Occupancy,
                  berkeleytree::Rct,
                  berkeleytree::DetPt,
                  berkeleytree::DetEta,
                  berkeleytree::DetPhi,
                  berkeleytree::DetTrackSel,
                  berkeleytree::DetMcId,
                  berkeleytree::GenPt,
                  berkeleytree::GenEta,
                  berkeleytree::GenPhi,
                  berkeleytree::GenE,
                  berkeleytree::GenCharge,
                  berkeleytree::GenMcId,
                  berkeleytree::PdgId);

DECLARE_SOA_TABLE(BerkeleyTreeGJ, "AOD", "BERKELEYTREEGJ",
                  // events
                  berkeleytree::RunNumber,
                  berkeleytree::VtxZ,
                  berkeleytree::Weight,
                  berkeleytree::PtHat,
                  berkeleytree::Multiplicity,
                  berkeleytree::EventSel,
                  berkeleytree::Occupancy,
                  berkeleytree::Rct,
                  // tracks
                  berkeleytree::DetPt,
                  berkeleytree::DetEta,
                  berkeleytree::DetPhi,
                  berkeleytree::DetTrackSel,
                  berkeleytree::DetMcId,
                  // particles
                  berkeleytree::GenPt,
                  berkeleytree::GenEta,
                  berkeleytree::GenPhi,
                  berkeleytree::GenE,
                  berkeleytree::GenCharge,
                  berkeleytree::GenMcId,
                  berkeleytree::PdgId,
                  // clusters
                  berkeleytree::ClusE,
                  berkeleytree::ClusEta,
                  berkeleytree::ClusPhi,
                  berkeleytree::ClusM02,
                  berkeleytree::ClusM20,
                  berkeleytree::ClusTime,
                  berkeleytree::ClusNCells,
                  berkeleytree::ClusNlm,
                  berkeleytree::ClusExotic,
                  berkeleytree::ClusDistBadCh,
                  // berkeleytree::ClusLeadCellE,
                  berkeleytree::ClusNMatch,
                  berkeleytree::ClusOrigin,
                  berkeleytree::ClusTruthMcId,
                  berkeleytree::ClusLeadFrac,
                  // matched tracks
                  berkeleytree::MatchPt,
                  berkeleytree::MatchP,
                  berkeleytree::MatchTrackSel,
                  berkeleytree::MatchDEta,
                  berkeleytree::MatchDPhi,
                  // photons
                  berkeleytree::PhotonPt,
                  berkeleytree::PhotonEta,
                  berkeleytree::PhotonPhi,
                  berkeleytree::PhotonMcId,
                  berkeleytree::PhotonOrigin);

} // namespace o2::aod

struct BerkeleyTreeProducer {
  Service<o2::framework::O2DatabasePDG> pdg;

  Configurable<float> vertexZCut{"vertexZCut", 10.0f, "maximum Z vertex"};
  Configurable<float> etaMaxDet{"etaMaxDet", 0.9f, "maximum eta for det-level tracks"};
  Configurable<float> etaMaxGen{"etaMaxGen", 0.9f, "maximum eta for gen-level particles"};
  Configurable<float> ptMinDet{"ptMinDet", 0.15f, "minimum pt (GeV) for det-level tracks"};
  Configurable<float> ptMinGen{"ptMinGen", 0.15f, "minimum pt (GeV) for gen-level particles"};

  Configurable<std::string> eventSelections{"eventSelections", "sel8", ""};
  Configurable<std::string> trackSelections{"trackSelections", "globalTracks", ""};
  Configurable<bool> skipMBGapEvents{"skipMBGapEvents", true, "skip MB gap events"};

  Configurable<bool> truncateFloats{"truncateFloats", true, "truncate stored floats to 13 mantissa bits, only on GJ"};

  // GJ-specific configurables
  Configurable<int> clusterDefinition{"clusterDefinition", 0, "clusterizer definition to use (default: 0 = kV3NoSplit)"};
  Configurable<float> photonPtMin{"photonPtMin", 1., "minimum pT (GeV) for gen-level photons"};
  Configurable<float> minLeadingClusterPt{"minLeadingClusterPt", 5., "minimum pT for leading cluster, set < 0 to disable cluster cut entirely (i.e. accepts no cluster events)"};
  Configurable<float> minPtHat{"minPtHat", 5., "minimum pThat, set < 0 to disable pThat cut"};

  Produces<aod::BerkeleyTree> tree;
  Produces<aod::BerkeleyTreeGJ> treeGJ;

  HistogramRegistry registry;

  std::vector<int> eventSelectionBits;
  int trackSelection = -1;
  uint32_t floatTruncationMask = FloatTruncationMask13Bits;

  Preslice<aod::JMcParticles> particlesPerMcCollision = aod::jmcparticle::mcCollisionId;
  Preslice<aod::JEMCTracks> emcTracksPerCluster = aod::jemctrack::clusterId;
  Preslice<aod::JTracks> tracksPerCollision = aod::jtrack::collisionId;
  Preslice<aod::JClusters> clustersPerCollision = aod::jcluster::collisionId;

  static constexpr int PdgPi0 = static_cast<int>(PDG_t::kPi0);
  static constexpr int PdgEta = static_cast<int>(o2::constants::physics::Pdg::kEta);
  // taken from gammaJetTreeProducer
  static constexpr int MaxRecursionDepth = 100;
  static constexpr int PromptMaxStatus = 90;
  static constexpr int MinFSRStatus = 40;
  static constexpr float InvalidEnergyFraction = -99.;

  static constexpr uint32_t FloatTruncationMask13Bits = 0xFFFFFC00; // same as jet derived data writer

  enum SelectionOutcome {
    OutcomeNoRecoCollision = 0,
    OutcomeFailedEventSelection,
    OutcomeFailedVertex,
    OutcomeSelected,
    OutcomeSplit,
    NSelectionOutcomes
  };

  bool isChargedParticle(int code)
  {
    const float chargeUnit = 3.;
    auto p = pdg->GetParticle(code);
    auto charge = 0.;
    if (p != nullptr) {
      charge = p->Charge();
    }
    return std::abs(charge) >= chargeUnit;
  }

  int getCharge(int code)
  {
    auto p = pdg->GetParticle(code);
    if (!p) {
      LOG(fatal) << "Cannot find particle with PDG code " << code;
      return 0;
    }
    auto charge = p->Charge() / 3.0;
    return std::lround(charge);
  }

  void init(InitContext const&)
  {
    if (doprocessMCJJ && doprocessMCGJ) {
      LOGP(fatal, "Cannot do both JJ and GJ conversions at once!");
    }

    eventSelectionBits = jetderiveddatautilities::initialiseEventSelectionBits(eventSelections);
    trackSelection = jetderiveddatautilities::initialiseTrackSelection(trackSelections);

    floatTruncationMask = truncateFloats ? FloatTruncationMask13Bits : 0xFFFFFFFF; // all F does no truncation

    if (doprocessMCNorm) {
      registry.add("hNormalisation", "MC sample normalisation;;", {HistType::kTH1D, {{2, -0.5, 1.5}}}, true);
      auto hNorm = registry.get<TH1>(HIST("hNormalisation"));
      hNorm->GetXaxis()->SetBinLabel(1, "MC collisions");
      hNorm->GetXaxis()->SetBinLabel(2, "sum of weights");
      registry.add("pXsection", "Mean cross section (weighted by nAccepted);;#sigma_{gen}", {HistType::kTProfile, {{1, 0., 1.}}}); // scale = pXsection mean / hNormalisation bin 2
    }
  }

  using JetParticlesWithOriginal = soa::Join<aod::JetParticles, aod::JMcParticlePIs>;
  void processMCJJ(aod::JetCollisionsMCD::iterator const& collision, aod::JetTracksMCD const& tracks, JetParticlesWithOriginal const& mcParticles, aod::JetMcCollisions const&, aod::JBCs const&)
  {
    // do not do any RCT selections, will be done on analysis level
    if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, false, "", false, false))
      return;
    if (std::abs(collision.posZ()) > vertexZCut)
      return;

    float weight = collision.has_mcCollision() ? collision.mcCollision().weight() : 1.f;
    float pthat = collision.has_mcCollision() ? collision.mcCollision().ptHard() : 1.f;
    int runNumber = collision.bc_as<aod::JBCs>().runNumber();

    std::vector<float> detPt, detEta, detPhi;
    std::vector<uint8_t> detTrackSel;
    std::vector<int64_t> detMcId; // track.mcParticleId() returns int/int32_t, casting to int64_t

    std::vector<float> genPt, genEta, genPhi, genE;
    std::vector<int> genCharge, pdgId;
    std::vector<int64_t> genMcId; // mcParticle.globalIndex() returns long/int64_t

    for (auto const& track : tracks) {
      if (!jetderiveddatautilities::selectTrack(track, trackSelection))
        continue;

      if (std::fabs(track.eta()) > etaMaxDet)
        continue;
      if (track.pt() < ptMinDet)
        continue;

      detPt.push_back(track.pt());
      detEta.push_back(track.eta());
      detPhi.push_back(track.phi());
      detTrackSel.push_back(track.trackSel());
      if (track.has_mcParticle())
        detMcId.push_back(track.mcParticleId());
      else
        detMcId.push_back(-1);
    }

    int mcId = collision.has_mcCollision() ? collision.mcCollisionId() : -1;

    if (mcId >= 0) {
      auto particles = mcParticles.sliceBy(particlesPerMcCollision, mcId);

      for (auto const& p : particles) {
        if (!p.isPhysicalPrimary())
          continue;
        if (std::fabs(p.eta()) > etaMaxGen)
          continue;
        if (p.pt() < ptMinGen)
          continue;
        if (!isChargedParticle(p.pdgCode()))
          continue;

        genPt.push_back(p.pt());
        genEta.push_back(p.eta());
        genPhi.push_back(p.phi());
        genE.push_back(p.e());
        genCharge.push_back(getCharge(p.pdgCode()));
        genMcId.push_back(p.globalIndex());
        pdgId.push_back(p.pdgCode());
      }
    }

    tree(runNumber, collision.posZ(), weight, pthat, collision.multFT0C(), collision.eventSel(), collision.trackOccupancyInTimeRange(), collision.rct_raw(), detPt, detEta, detPhi, detTrackSel, detMcId, genPt, genEta, genPhi, genE, genCharge, genMcId, pdgId);
  }

  PROCESS_SWITCH(BerkeleyTreeProducer, processMCJJ, "MC processing for JJ simulations", false);

  using CollisionsMCDGJ = soa::Join<aod::JetCollisionsMCD, aod::JEMCCollisionLbs>;
  using ClustersMCD = soa::Join<aod::JClusters, aod::JMcClusterLbs>;

  float truncateFloat(float value) const
  {
    // just a shortcut
    return o2::math_utils::detail::truncateFloatFraction(value, floatTruncationMask);
  }

  template <typename E>
  static uint16_t originBit(E bit)
  {
    return static_cast<uint16_t>(1u << static_cast<int>(bit));
  }

  template <typename Particles>
  static bool isValidMcIndex(Particles const& particles, int64_t id)
  {
    return id >= static_cast<int64_t>(particles.offset()) && id < static_cast<int64_t>(particles.offset() + particles.size());
  }

  template <typename Particles>
  static auto mcParticleAt(Particles const& particles, int64_t id)
  {
    return particles.rawIteratorAt(id - particles.offset());
  }

  // mother followed by iTopCopy:
  template <typename Particles>
  static int64_t selectedMother(Particles const& particles, int64_t id)
  {
    auto mothers = mcParticleAt(particles, id).mothersIds();
    if (mothers.size() == 1 || (mothers.size() == 2 && mothers[0] == mothers[1])) { // o2-linter: disable=magic-number (it is just counting number of mothers)
      return isValidMcIndex(particles, mothers[0]) ? static_cast<int64_t>(mothers[0]) : -1;
    }
    return -1;
  }

  // gammaJetTreeProducer::iTopCopy
  template <typename Particles>
  static int64_t iTopCopy(Particles const& particles, int64_t id)
  {
    const int pdgCode = mcParticleAt(particles, id).pdgCode();
    int64_t iUp = id;
    int64_t current = id;
    int64_t mother = selectedMother(particles, current);
    while (iUp > 0 && mother > 0 && mcParticleAt(particles, mother).pdgCode() == pdgCode) {
      iUp = mother;
      current = mother;
      mother = selectedMother(particles, current);
    }
    return current;
  }

  // gammaJetTreeProducer::isPromptPhoton
  template <typename Particle>
  static bool isPromptPhoton(Particle const& p)
  {
    return p.pdgCode() == PDG_t::kGamma && p.isPhysicalPrimary() && std::abs(p.getGenStatusCode()) < PromptMaxStatus;
  }

  // gammaJetTreeProducer::isDirectPromptPhoton
  template <typename Particles>
  static bool isDirectPromptPhoton(Particles const& particles, int64_t id)
  {
    auto p = mcParticleAt(particles, id);
    return isPromptPhoton(p) && std::abs(mcParticleAt(particles, iTopCopy(particles, id)).getGenStatusCode()) < MinFSRStatus;
  }

  template <typename Particles>
  static bool isFragmentationPhoton(Particles const& particles, int64_t id)
  {
    auto p = mcParticleAt(particles, id);
    return isPromptPhoton(p) && std::abs(mcParticleAt(particles, iTopCopy(particles, id)).getGenStatusCode()) >= MinFSRStatus;
  }

  // gammaJetTreeProducer::isDecayPhoton
  template <typename Particle>
  static bool isDecayPhoton(Particle const& p)
  {
    return p.pdgCode() == PDG_t::kGamma && p.isPhysicalPrimary() && std::abs(p.getGenStatusCode()) >= PromptMaxStatus;
  }

  // gammaJetTreeProducer::isDecayPhotonPi0 / isDecayPhotonEta
  template <typename Particles>
  static bool isDecayPhotonFrom(Particles const& particles, int64_t id, int motherPdg)
  {
    auto p = mcParticleAt(particles, id);
    if (!isDecayPhoton(p)) {
      return false;
    }
    for (auto const& m : p.mothersIds()) {
      if (isValidMcIndex(particles, m) && mcParticleAt(particles, m).pdgCode() == motherPdg) {
        return true;
      }
    }
    return false;
  }

  // gammaJetTreeProducer::getMCParticleOrigin
  template <typename Particles>
  static uint16_t getMCParticleOrigin(Particles const& particles, int64_t id)
  {
    using o2::aod::gjanalysis::ParticleOrigin;
    uint16_t origin = 0;
    auto p = mcParticleAt(particles, id);
    if (isPromptPhoton(p)) {
      origin |= originBit(ParticleOrigin::kPromptPhoton);
    }
    if (isDirectPromptPhoton(particles, id)) {
      origin |= originBit(ParticleOrigin::kDirectPromptPhoton);
    }
    if (isFragmentationPhoton(particles, id)) {
      origin |= originBit(ParticleOrigin::kFragmentationPhoton);
    }
    if (isDecayPhoton(p)) {
      origin |= originBit(ParticleOrigin::kDecayPhoton);
      const bool fromPi0 = isDecayPhotonFrom(particles, id, PdgPi0);
      const bool fromEta = isDecayPhotonFrom(particles, id, PdgEta);
      if (fromPi0) {
        origin |= originBit(ParticleOrigin::kDecayPhotonPi0);
      }
      if (fromEta) {
        origin |= originBit(ParticleOrigin::kDecayPhotonEta);
      }
      if (!fromPi0 && !fromEta) {
        origin |= originBit(ParticleOrigin::kDecayPhotonOther);
      }
    }
    if (p.pdgCode() == PDG_t::kPi0) {
      origin |= originBit(ParticleOrigin::kPi0);
    }
    return origin;
  }

  // gammaJetTreeProducer::getIndexMotherChain
  template <typename Particles>
  static int64_t getIndexMotherChain(Particles const& particles, int64_t id, int pdgCode)
  {
    for (int depth = 0; depth <= MaxRecursionDepth; ++depth) {
      auto mothers = mcParticleAt(particles, id).mothersIds();
      if (mothers.size() == 0 || !isValidMcIndex(particles, mothers[0])) {
        return -1;
      }
      id = mothers[0];
      if (mcParticleAt(particles, id).pdgCode() == pdgCode) {
        return id;
      }
    }
    return -1;
  }

  // gammaJetTreeProducer::getDaughtersInChain
  template <typename Particles>
  static void getDaughtersInChain(Particles const& particles, int64_t id, std::vector<int64_t>& daughters, int depth = 0)
  {
    if (depth > MaxRecursionDepth) {
      return;
    }
    auto p = mcParticleAt(particles, id);
    if (!p.has_daughters()) {
      return;
    }
    const auto daughterIds = p.daughtersIds();
    for (int64_t daughterId = daughterIds[0]; daughterId <= daughterIds[1]; ++daughterId) {
      if (!isValidMcIndex(particles, daughterId)) {
        continue;
      }
      daughters.push_back(daughterId);
      getDaughtersInChain(particles, daughterId, daughters, depth + 1);
    }
  }

  // gammaJetTreeProducer::findPhysicalPrimaryInChain
  template <typename Particles>
  static int64_t findPhysicalPrimaryInChain(Particles const& particles, int64_t id)
  {
    for (int depth = 0; depth <= MaxRecursionDepth; ++depth) {
      if (!isValidMcIndex(particles, id)) {
        return -1;
      }
      auto p = mcParticleAt(particles, id);
      if (p.isPhysicalPrimary()) {
        return id;
      }
      auto mothers = p.mothersIds();
      if (mothers.size() == 0) {
        return -1;
      }
      id = mothers[0];
    }
    return -1;
  }

  // gammaJetTreeProducer::isMergedFromPDGDecay
  template <typename Cluster, typename Particles>
  static bool isMergedFromPDGDecay(Cluster const& cluster, Particles const& particles, int pdgCode)
  {
    auto inducerIDs = cluster.mcParticlesIds();
    if (inducerIDs.size() < 2 || !isValidMcIndex(particles, inducerIDs[0])) { // o2-linter: disable=magic-number (it is just counting number of inducers)
      return false;
    }
    const int64_t motherIndex = getIndexMotherChain(particles, inducerIDs[0], pdgCode);
    if (motherIndex < 0) {
      return false;
    }
    auto mother = mcParticleAt(particles, motherIndex);
    if (!mother.has_daughters()) {
      return false;
    }
    const auto daughterIds = mother.daughtersIds();
    if (daughterIds[1] != daughterIds[0] + 1 || !isValidMcIndex(particles, daughterIds[0]) || !isValidMcIndex(particles, daughterIds[1])) {
      return false;
    }
    if (mcParticleAt(particles, daughterIds[0]).pdgCode() != PDG_t::kGamma || mcParticleAt(particles, daughterIds[1]).pdgCode() != PDG_t::kGamma) {
      return false;
    }
    std::vector<int64_t> fullDecayChain1{daughterIds[0]};
    std::vector<int64_t> fullDecayChain2{daughterIds[1]};
    getDaughtersInChain(particles, daughterIds[0], fullDecayChain1);
    getDaughtersInChain(particles, daughterIds[1], fullDecayChain2);
    auto containsInducer = [&inducerIDs](std::vector<int64_t> const& chain) {
      return std::any_of(chain.begin(), chain.end(), [&inducerIDs](int64_t id) { return id == inducerIDs[0] || id == inducerIDs[1]; });
    };
    return containsInducer(fullDecayChain1) && containsInducer(fullDecayChain2);
  }

  // gammaJetTreeProducer::getClusterOrigin
  template <typename Cluster, typename Particles>
  static std::pair<uint16_t, int64_t> getClusterOrigin(Cluster const& cluster, Particles const& particles)
  {
    using o2::aod::gjanalysis::ClusterOrigin;
    uint16_t origin = 0;
    int64_t returnMCIndex = -1;
    auto inducerIDs = cluster.mcParticlesIds();
    if (inducerIDs.size() == 0 || !isValidMcIndex(particles, inducerIDs[0])) {
      return {originBit(ClusterOrigin::kUnknown), returnMCIndex};
    }
    const int64_t leadingId = inducerIDs[0];
    const int64_t leadingPrimaryId = findPhysicalPrimaryInChain(particles, leadingId);
    if (leadingPrimaryId < 0) {
      return {originBit(ClusterOrigin::kUnknown), returnMCIndex};
    }
    auto leadingPrimary = mcParticleAt(particles, leadingPrimaryId);
    if (leadingPrimary.pdgCode() == PDG_t::kGamma) {
      origin |= originBit(ClusterOrigin::kPhoton);
    }
    if (isPromptPhoton(leadingPrimary)) {
      origin |= originBit(ClusterOrigin::kPromptPhoton);
    }
    if (isDirectPromptPhoton(particles, leadingPrimaryId)) {
      origin |= originBit(ClusterOrigin::kDirectPromptPhoton);
    }
    if (isFragmentationPhoton(particles, leadingPrimaryId)) {
      origin |= originBit(ClusterOrigin::kFragmentationPhoton);
    }
    if (isDecayPhoton(leadingPrimary)) {
      origin |= originBit(ClusterOrigin::kDecayPhoton);
    }
    if (isDecayPhotonFrom(particles, leadingPrimaryId, PdgPi0)) {
      origin |= originBit(ClusterOrigin::kDecayPhotonPi0);
    }
    if (isDecayPhotonFrom(particles, leadingPrimaryId, PdgEta)) {
      origin |= originBit(ClusterOrigin::kDecayPhotonEta);
    }
    returnMCIndex = leadingPrimaryId;

    if (isMergedFromPDGDecay(cluster, particles, PdgPi0)) {
      origin |= originBit(ClusterOrigin::kMergedPi0);
      returnMCIndex = getIndexMotherChain(particles, leadingId, PdgPi0);
    }
    if (isMergedFromPDGDecay(cluster, particles, PdgEta)) {
      origin |= originBit(ClusterOrigin::kMergedEta);
      returnMCIndex = getIndexMotherChain(particles, leadingId, PdgEta);
    }

    // conversion: the leading label is a secondary e+- whose first mother is a photon with exactly the e+e- pair as daughters
    auto leading = mcParticleAt(particles, leadingId);
    if (std::abs(leading.pdgCode()) == PDG_t::kElectron && !leading.isPhysicalPrimary()) {
      auto mothers = leading.mothersIds();
      if (mothers.size() > 0 && isValidMcIndex(particles, mothers[0])) {
        auto mother = mcParticleAt(particles, mothers[0]);
        if (mother.pdgCode() == PDG_t::kGamma && mother.has_daughters()) {
          const auto daughterIds = mother.daughtersIds();
          if (daughterIds[1] == daughterIds[0] + 1 && isValidMcIndex(particles, daughterIds[0]) && isValidMcIndex(particles, daughterIds[1])) {
            const int pdg0 = mcParticleAt(particles, daughterIds[0]).pdgCode();
            const int pdg1 = mcParticleAt(particles, daughterIds[1]).pdgCode();
            if ((pdg0 == PDG_t::kElectron && pdg1 == PDG_t::kPositron) || (pdg0 == PDG_t::kPositron && pdg1 == PDG_t::kElectron)) {
              origin |= originBit(ClusterOrigin::kConvertedPhoton);
              returnMCIndex = mothers[0];
            }
          }
        }
      }
    }
    return {origin, returnMCIndex};
  }

  template <typename Collision>
  SelectionOutcome getCollisionSelectionOutcome(Collision const& collision)
  {
    if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, false, "", false, false))
      return OutcomeFailedEventSelection;
    if (std::abs(collision.posZ()) > vertexZCut)
      return OutcomeFailedVertex;
    return OutcomeSelected;
  }

  template <typename McCollision, typename Collision, typename Tracks, typename Clusters, typename Particles>
  void fillGJCollision(McCollision const& mcCollision, Collision const& collision,
                       Tracks const& tracks, Clusters const& clusters,
                       aod::JEMCTracks const& emcTracks, Particles const& particles)
  {
    bool recoPass = false;
    if (minLeadingClusterPt < 0.) {
      // need this in case cut is disabled but there are no clusters
      recoPass = true;
    } else {
      for (auto const& cluster : clusters) {
        if (cluster.definition() == clusterDefinition && (cluster.energy() / std::cosh(cluster.eta()) >= minLeadingClusterPt)) {
          recoPass = true;
          break;
        }
      }
    }
    const bool genPass = mcCollision.ptHard() >= minPtHat;
    if (!recoPass && !genPass) {
      return;
    }

    std::vector<float> detPt, detEta, detPhi;
    std::vector<uint8_t> detTrackSel;
    std::vector<int64_t> detMcId;
    std::vector<float> clusE, clusEta, clusPhi, clusM02, clusM20, clusTime, clusDistBadCh, clusLeadFrac;
    // std::vector<float> clusLeadCellE;
    std::vector<uint16_t> clusNCells, clusOrigin;
    std::vector<uint8_t> clusNlm, clusExotic, clusNMatch;
    std::vector<int64_t> clusTruthMcId;
    std::vector<float> matchPt, matchP;
    std::vector<uint8_t> matchTrackSel;
    std::vector<float> matchDEta, matchDPhi;

    if (recoPass) {
      for (auto const& track : tracks) {
        if (!jetderiveddatautilities::selectTrack(track, trackSelection) || std::fabs(track.eta()) > etaMaxDet || track.pt() < ptMinDet)
          continue;
        detPt.push_back(truncateFloat(track.pt()));
        detEta.push_back(truncateFloat(track.eta()));
        detPhi.push_back(truncateFloat(track.phi()));
        detTrackSel.push_back(track.trackSel());
        detMcId.push_back(track.has_mcParticle() ? static_cast<int64_t>(track.mcParticleId()) : -1);
      }

      for (auto const& cluster : clusters) {
        if (cluster.definition() != clusterDefinition)
          continue;
        clusE.push_back(truncateFloat(cluster.energy()));
        clusEta.push_back(truncateFloat(cluster.eta()));
        clusPhi.push_back(truncateFloat(cluster.phi()));
        clusM02.push_back(truncateFloat(cluster.m02()));
        clusM20.push_back(truncateFloat(cluster.m20()));
        clusTime.push_back(truncateFloat(cluster.time()));
        clusNCells.push_back(static_cast<uint16_t>(std::clamp(cluster.nCells(), 0, static_cast<int>(UINT16_MAX))));
        clusNlm.push_back(static_cast<uint8_t>(std::clamp(cluster.nlm(), 0, static_cast<int>(UINT8_MAX))));
        clusExotic.push_back(static_cast<uint8_t>(cluster.isExotic()));
        clusDistBadCh.push_back(truncateFloat(cluster.distanceToBadChannel()));
        // clusLeadCellE.push_back(truncateFloat(cluster.leadingCellEnergy()));

        uint8_t nMatch = 0;
        for (auto const& emcTrack : emcTracks.sliceBy(emcTracksPerCluster, cluster.globalIndex())) {
          if (nMatch == UINT8_MAX) {
            // just in case, store up to 255 matches
            // should never get this high, and in any case the closest matches are first
            break;
          }
          auto matchedTrack = emcTrack.template track_as<aod::JetTracksMCD>();
          matchPt.push_back(truncateFloat(matchedTrack.pt()));
          matchP.push_back(truncateFloat(matchedTrack.p()));
          matchTrackSel.push_back(matchedTrack.trackSel());
          matchDEta.push_back(truncateFloat(emcTrack.etaDiff()));
          matchDPhi.push_back(truncateFloat(RecoDecay::constrainAngle(emcTrack.phiDiff(), -o2::constants::math::PI)));
          ++nMatch;
        }
        clusNMatch.push_back(nMatch);

        const auto [origin, truthId] = getClusterOrigin(cluster, particles);
        const auto fractions = cluster.amplitudeA();
        clusOrigin.push_back(origin);
        clusTruthMcId.push_back(truthId);
        clusLeadFrac.push_back(fractions.empty() ? InvalidEnergyFraction : truncateFloat(fractions[0]));
      }
    }

    std::vector<float> genPt, genEta, genPhi, genE;
    std::vector<int> genCharge, genPdg;
    std::vector<int64_t> genMcId;
    std::vector<float> photonPt, photonEta, photonPhi;
    std::vector<int64_t> photonMcId;
    std::vector<uint16_t> photonOrigin;

    for (auto const& p : particles) {
      if (!p.isPhysicalPrimary() || std::fabs(p.eta()) > etaMaxGen)
        continue;
      if (p.pdgCode() == PDG_t::kGamma && p.pt() >= photonPtMin) {
        // save all physical primary photons within barrel acceptance and above pT threshold
        photonPt.push_back(truncateFloat(p.pt()));
        photonEta.push_back(truncateFloat(p.eta()));
        photonPhi.push_back(truncateFloat(p.phi()));
        photonMcId.push_back(p.globalIndex());
        photonOrigin.push_back(getMCParticleOrigin(particles, p.globalIndex()));
        continue;
      }
      if (p.pt() < ptMinGen || !isChargedParticle(p.pdgCode())) {
        continue;
      }
      // save all physical primary charged particles
      genPt.push_back(truncateFloat(p.pt()));
      genEta.push_back(truncateFloat(p.eta()));
      genPhi.push_back(truncateFloat(p.phi()));
      genE.push_back(truncateFloat(p.e()));
      genCharge.push_back(getCharge(p.pdgCode()));
      genMcId.push_back(p.globalIndex());
      genPdg.push_back(p.pdgCode());
    }

    const int runNumber = collision.template bc_as<aod::JBCs>().runNumber();

    treeGJ(runNumber, truncateFloat(collision.posZ()), mcCollision.weight(), mcCollision.ptHard(), truncateFloat(collision.multFT0C()), collision.eventSel(), collision.trackOccupancyInTimeRange(), collision.rct_raw(),
           detPt, detEta, detPhi, detTrackSel, detMcId,
           genPt, genEta, genPhi, genE, genCharge, genMcId, genPdg,
           clusE, clusEta, clusPhi, clusM02, clusM20, clusTime, clusNCells, clusNlm, clusExotic, clusDistBadCh, /* clusLeadCellE, */ clusNMatch,
           clusOrigin, clusTruthMcId, clusLeadFrac,
           matchPt, matchP, matchTrackSel, matchDEta, matchDPhi,
           photonPt, photonEta, photonPhi, photonMcId, photonOrigin);
  }

  void processMCGJ(aod::JetMcCollisions::iterator const& mcCollision,
                   soa::SmallGroups<CollisionsMCDGJ> const& collisions,
                   aod::JetTracksMCD const& tracks,
                   ClustersMCD const& clusters,
                   aod::JEMCTracks const& emcTracks,
                   aod::JetParticles const& particles,
                   aod::JBCs const&)
  {
    if (skipMBGapEvents && mcCollision.getSubGeneratorId() == jetderiveddatautilities::JCollisionSubGeneratorId::mbGap)
      return;
    if (std::abs(mcCollision.posZ()) > vertexZCut)
      return;

    int outcome = OutcomeNoRecoCollision;
    int nSelected = 0;
    for (auto const& collision : collisions) {
      const SelectionOutcome step = getCollisionSelectionOutcome(collision);
      outcome = std::max(outcome, static_cast<int>(step));
      if (step == OutcomeSelected) {
        nSelected += 1;
      }
    }
    if (nSelected > 1) {
      outcome = OutcomeSplit;
    }

    if (outcome != OutcomeSelected) {
      return;
    }
    for (auto const& collision : collisions) {
      if (getCollisionSelectionOutcome(collision) != OutcomeSelected)
        continue;
      auto collisionTracks = tracks.sliceBy(tracksPerCollision, collision.globalIndex());
      auto collisionClusters = clusters.sliceBy(clustersPerCollision, collision.globalIndex());
      fillGJCollision(mcCollision, collision, collisionTracks, collisionClusters, emcTracks, particles);
      break; // can break safely since we know this is the only reco selected collision
    }
  }

  PROCESS_SWITCH(BerkeleyTreeProducer, processMCGJ, "MC processing for GJ (gamma-jet) simulations", false);

  void processMCNorm(aod::JetMcCollisions const& mcCollisions)
  {
    for (auto const& mcCollision : mcCollisions) {
      if (skipMBGapEvents && mcCollision.getSubGeneratorId() == jetderiveddatautilities::JCollisionSubGeneratorId::mbGap)
        continue;
      registry.fill(HIST("hNormalisation"), 0.);
      registry.fill(HIST("hNormalisation"), 1., mcCollision.weight());
      registry.fill(HIST("pXsection"), 0.5, mcCollision.xsectGen(), static_cast<double>(mcCollision.accepted()));
    }
  }

  PROCESS_SWITCH(BerkeleyTreeProducer, processMCNorm, "MC sample normalisation histograms", true);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<BerkeleyTreeProducer>(cfgc)};
}
