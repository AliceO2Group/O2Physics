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
/// \file deltaResonanceTreeCreator.cxx
/// \brief Produces a TTree with machine learning variables for Delta++ resonance in the LF group
/// \author Durgesh Bhatt (durgesh.bhatt@cern.ch)

#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CommonConstants/PhysicsConstants.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/InitContext.h>
#include <Framework/runDataProcessing.h>

#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>
#include <TPDGCode.h>

#include <cmath>
#include <cstdint>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

namespace o2::aod
{
namespace resomlcandidates
{
// Multiplicity class
DECLARE_SOA_COLUMN(MultClass, multClass, float); //! Event multiplicity class
// Daughter 1 (proton)
DECLARE_SOA_COLUMN(PtDaughter1, ptDaughter1, float);                 //! Transverse momentum of daughter1 (GeV/c)
DECLARE_SOA_COLUMN(PDaughter1, pDaughter1, float);                   //! Momentum of daughter1 (GeV/c)
DECLARE_SOA_COLUMN(PhiDaughter1, phiDaughter1, float);               //! Azimuthal angle of daughter1 (rad)
DECLARE_SOA_COLUMN(EtaDaughter1, etaDaughter1, float);               //! Pseudorapidity of daughter1
DECLARE_SOA_COLUMN(YDaughter1, yDaughter1, float);                   //! Rapidity of daughter1
DECLARE_SOA_COLUMN(DCAxyDaughter1, dCAxyDaughter1, float);           //! DCA of daughter1 to primary vertex (cm)
DECLARE_SOA_COLUMN(ErrorDCAxyDaughter1, errorDCAxyDaughter1, float); //! Error of DCAxy of daughter1
DECLARE_SOA_COLUMN(DCAzDaughter1, dCAzDaughter1, float);             //! DCA of daughter1 to primary vertex in z (cm)
DECLARE_SOA_COLUMN(ErrorDCAzDaughter1, errorDCAzDaughter1, float);   //! Error of DCAz of daughter1
DECLARE_SOA_COLUMN(NSigTpcPi1, nSigTpcPi1, float);                   //! TPC Nsigma separation for daughter1 with pion mass hypothesis
DECLARE_SOA_COLUMN(NSigTpcPr1, nSigTpcPr1, float);                   //! TPC Nsigma separation for daughter1 with proton mass hypothesis
DECLARE_SOA_COLUMN(NSigTofPi1, nSigTofPi1, float);                   //! TOF Nsigma separation for daughter1 with pion mass hypothesis
DECLARE_SOA_COLUMN(NSigTofPr1, nSigTofPr1, float);                   //! TOF Nsigma separation for daughter1 with proton mass hypothesis
DECLARE_SOA_COLUMN(NSigTpcTofPi1, nSigTpcTofPi1, float);             //! TPC and TOF combined Nsigma separation for daughter1 with pion mass hypothesis
DECLARE_SOA_COLUMN(NSigTpcTofPr1, nSigTpcTofPr1, float);             //! TPC and TOF combined Nsigma separation for daughter1 with proton mass hypothesis

// Daughter 2 (pion)
DECLARE_SOA_COLUMN(PtDaughter2, ptDaughter2, float);                 //! Transverse momentum of daughter2 (GeV/c)
DECLARE_SOA_COLUMN(PDaughter2, pDaughter2, float);                   //! Momentum of daughter2 (in GeV/c)
DECLARE_SOA_COLUMN(PhiDaughter2, phiDaughter2, float);               //! Azimuthal angle of daughter2 (rad)
DECLARE_SOA_COLUMN(EtaDaughter2, etaDaughter2, float);               //! Pseudorapidity of daughter2
DECLARE_SOA_COLUMN(YDaughter2, yDaughter2, float);                   //! Rapidity of daughter2
DECLARE_SOA_COLUMN(DCAxyDaughter2, dCAxyDaughter2, float);           //! DCA of daughter2 to primary vertex (cm)
DECLARE_SOA_COLUMN(ErrorDCAxyDaughter2, errorDCAxyDaughter2, float); //! Error of DCAxy of daughter2
DECLARE_SOA_COLUMN(DCAzDaughter2, dCAzDaughter2, float);             //! DCA of daughter2 to primary vertex in z (cm)
DECLARE_SOA_COLUMN(ErrorDCAzDaughter2, errorDCAzDaughter2, float);   //! Error of DCAz of daughter2
DECLARE_SOA_COLUMN(NSigTpcPi2, nSigTpcPi2, float);                   //! TPC Nsigma separation for daughter2 with pion mass hypothesis
DECLARE_SOA_COLUMN(NSigTpcPr2, nSigTpcPr2, float);                   //! TPC Nsigma separation for daughter2 with proton mass hypothesis
DECLARE_SOA_COLUMN(NSigTofPi2, nSigTofPi2, float);                   //! TOF Nsigma separation for daughter2 with pion mass hypothesis
DECLARE_SOA_COLUMN(NSigTofPr2, nSigTofPr2, float);                   //! TOF Nsigma separation for daughter2 with proton mass hypothesis
DECLARE_SOA_COLUMN(NSigTpcTofPi2, nSigTpcTofPi2, float);             //! TPC and TOF combined Nsigma separation for daughter2 with pion mass hypothesis
DECLARE_SOA_COLUMN(NSigTpcTofPr2, nSigTpcTofPr2, float);             //! TPC and TOF combined Nsigma separation for daughter2 with proton mass hypothesis

// Candidate
DECLARE_SOA_COLUMN(M, m, float);                                                               //! Invariant mass of candidate (GeV/c2)
DECLARE_SOA_COLUMN(Pt, pt, float);                                                             //! Transverse momentum of candidate (GeV/c)
DECLARE_SOA_COLUMN(P, p, float);                                                               //! Momentum of candidate (GeV/c)
DECLARE_SOA_COLUMN(Phi, phi, float);                                                           //! Azimuth angle of candidate
DECLARE_SOA_COLUMN(Eta, eta, float);                                                           //! Pseudorapidity of candidate
DECLARE_SOA_COLUMN(Y, y, float);                                                               //! Rapidity of candidate
DECLARE_SOA_COLUMN(Sign, sign, int8_t);                                                        //! Sign of the candidate
DECLARE_SOA_COLUMN(ImpactParameterProduct, impactParameterProduct, float);                     //! Product of DCAxy of daughter1 and daughter2
DECLARE_SOA_COLUMN(NormalisedImpactParameterProduct, normalisedImpactParameterProduct, float); //! Normalised product of DCAxy of daughter1 and daughter2

} // namespace resomlcandidates

DECLARE_SOA_TABLE(ResoMLCandidates, "AOD", "RESOMLCANDIDATES",
                  resomlcandidates::MultClass,
                  resomlcandidates::PtDaughter1,
                  resomlcandidates::PDaughter1,
                  resomlcandidates::PhiDaughter1,
                  resomlcandidates::EtaDaughter1,
                  resomlcandidates::YDaughter1,
                  resomlcandidates::DCAxyDaughter1,
                  resomlcandidates::ErrorDCAxyDaughter1,
                  resomlcandidates::DCAzDaughter1,
                  resomlcandidates::ErrorDCAzDaughter1,
                  resomlcandidates::NSigTpcPi1,
                  resomlcandidates::NSigTpcPr1,
                  resomlcandidates::NSigTofPi1,
                  resomlcandidates::NSigTofPr1,
                  resomlcandidates::NSigTpcTofPi1,
                  resomlcandidates::NSigTpcTofPr1,
                  resomlcandidates::PtDaughter2,
                  resomlcandidates::PDaughter2,
                  resomlcandidates::PhiDaughter2,
                  resomlcandidates::EtaDaughter2,
                  resomlcandidates::YDaughter2,
                  resomlcandidates::DCAxyDaughter2,
                  resomlcandidates::ErrorDCAxyDaughter2,
                  resomlcandidates::DCAzDaughter2,
                  resomlcandidates::ErrorDCAzDaughter2,
                  resomlcandidates::NSigTpcPi2,
                  resomlcandidates::NSigTpcPr2,
                  resomlcandidates::NSigTofPi2,
                  resomlcandidates::NSigTofPr2,
                  resomlcandidates::NSigTpcTofPi2,
                  resomlcandidates::NSigTpcTofPr2,
                  resomlcandidates::M,
                  resomlcandidates::Pt,
                  resomlcandidates::P,
                  resomlcandidates::Phi,
                  resomlcandidates::Eta,
                  resomlcandidates::Y,
                  resomlcandidates::Sign,
                  resomlcandidates::ImpactParameterProduct,
                  resomlcandidates::NormalisedImpactParameterProduct);
} // namespace o2::aod

struct DeltaResonanceTreeCreator {
  // Production of the TTree
  Produces<aod::ResoMLCandidates> resoMLCandidates;

  // Configurables for track selection
  Configurable<float> cfgCutCharge{"cfgCutCharge", 0.0f, "Cut on the signed transverse momentum to select positive or negative tracks"};
  Configurable<float> cfgNSigmaTpcCut{"cfgNSigmaTpcCut", 6.0f, "Loose TPC nSigma cut for proton (daughter1) and pion (daughter2)"};
  Configurable<float> cfgNSigmaTofCut{"cfgNSigmaTofCut", 6.0f, "Loose TOF nSigma cut (applied only when TOF hit is available)"};
  Configurable<float> cfgNSigmaTpcTofCut{"cfgNSigmaTpcTofCut", 6.0f, "Loose combined TPC+TOF circular nSigma cut"};

  // Configurables for production of training samples
  Configurable<bool> fillOnlySignal{"fillOnlySignal", false, "Flag to fill derived tables with signal for ML trainings"};
  Configurable<bool> fillOnlyBackground{"fillOnlyBackground", false, "Flag to fill derived tables with background for ML trainings"};
  Configurable<float> downSampleBkgFactor{"downSampleBkgFactor", 0.5f, "Fraction of background candidates to keep for ML trainings"};
  Configurable<float> ptMaxForDownSample{"ptMaxForDownSample", 10.0f, "Maximum pt for the application of the downsampling factor"};

  // Defining the type of the collisions for data and MC
  using SelCollisions = soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms, aod::PVMults>;
  using SimCollisions = soa::Join<SelCollisions, aod::McCollisionLabels>;

  // Defining the type of the tracks for data and MC
  using FullTracks = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksCov, aod::TracksDCA, aod::TracksDCACov, aod::TrackSelection, aod::pidTPCFullPi,
                               aod::pidTOFFullPi, aod::pidTPCFullPr, aod::pidTOFFullPr>;
  using FullMCTracks = soa::Join<FullTracks, aod::McTrackLabels>;

  Partition<FullTracks> posTracks = aod::track::signed1Pt > cfgCutCharge;
  Partition<FullTracks> negTracks = aod::track::signed1Pt < cfgCutCharge;

  Partition<FullMCTracks> posMCTracks = aod::track::signed1Pt > cfgCutCharge;
  Partition<FullMCTracks> negMCTracks = aod::track::signed1Pt < cfgCutCharge;

  // Cache for manual slicing
  SliceCache cache;

  enum ParticleType {
    Pi,
    Pr
  };

  // Constants
  double massPi = o2::constants::physics::MassPiPlus;
  double massPr = o2::constants::physics::MassProton;
  static constexpr int DeltaPlusPlusPdg = 2224; // o2-linter: disable=pdg/explicit-code (PDG code of Delta++, not available in o2::constants::physics::Pdg)

  void init(InitContext&)
  {
  }

  // Combine Nsigma values from TPC and TOF
  template <int massHypo, typename T>
  float combineNSigma(const T& track)
  {
    float nSigmaTPC = -999.f;
    float nSigmaTOF = -999.f;
    switch (massHypo) {
      case Pi:
        nSigmaTPC = track.tpcNSigmaPi();
        nSigmaTOF = track.tofNSigmaPi();
        break;
      case Pr:
        nSigmaTPC = track.tpcNSigmaPr();
        nSigmaTOF = track.tofNSigmaPr();
        break;
      default:
        break;
    }

    static constexpr float DefaultNSigmaTolerance = .1f;
    static constexpr float DefaultNSigma = -999.f + DefaultNSigmaTolerance;

    if (nSigmaTPC > DefaultNSigma && nSigmaTOF > DefaultNSigma) {
      return std::sqrt(0.5f * std::pow(nSigmaTPC, 2) + std::pow(nSigmaTOF, 2));
    }
    if (nSigmaTPC > DefaultNSigma) {
      return std::abs(nSigmaTPC);
    }
    if (nSigmaTOF > DefaultNSigma) {
      return std::abs(nSigmaTOF);
    }
    return nSigmaTPC;
  }

  // Loose PID selection: TPC, TOF (when available) and combined circular cut
  template <int massHypo, typename T>
  bool passesLoosePID(const T& track)
  {
    float nSigmaTPC = -999.f;
    float nSigmaTOF = -999.f;
    switch (massHypo) {
      case Pi:
        nSigmaTPC = track.tpcNSigmaPi();
        nSigmaTOF = track.tofNSigmaPi();
        break;
      case Pr:
        nSigmaTPC = track.tpcNSigmaPr();
        nSigmaTOF = track.tofNSigmaPr();
        break;
      default:
        return false;
    }

    // TPC cut always applied
    if (std::abs(nSigmaTPC) > cfgNSigmaTpcCut) {
      return false;
    }

    static constexpr float DefaultNSigmaTolerance = .1f;
    static constexpr float DefaultNSigma = -999.f + DefaultNSigmaTolerance;

    // TOF and combined cuts only when TOF info is available
    if (nSigmaTOF > DefaultNSigma) {
      if (std::abs(nSigmaTOF) > cfgNSigmaTofCut) {
        return false;
      }
      float combined = std::sqrt(nSigmaTPC * nSigmaTPC + nSigmaTOF * nSigmaTOF);
      if (combined > cfgNSigmaTpcTofCut) {
        return false;
      }
    }

    return true;
  }

  // Reconstruct the candidate 4-momentum from two daughter tracks
  template <typename T>
  ROOT::Math::PxPyPzMVector recMother(const T& track1, const T& track2, float masstrack1, float masstrack2)
  {
    ROOT::Math::PxPyPzMVector daughter1(track1.px(), track1.py(), track1.pz(), masstrack1);
    ROOT::Math::PxPyPzMVector daughter2(track2.px(), track2.py(), track2.pz(), masstrack2);
    ROOT::Math::PxPyPzMVector mother = daughter1 + daughter2;

    return mother;
  }

  template <typename T1, typename T2>
  void fillCandidateTree4ML(const T1& collision, const T2& track1, const T2& track2, float masstrack1, float masstrack2)
  {
    auto tpctofPi1 = combineNSigma<Pi>(track1);
    auto tpctofPr1 = combineNSigma<Pr>(track1);
    auto tpctofPi2 = combineNSigma<Pi>(track2);
    auto tpctofPr2 = combineNSigma<Pr>(track2);

    ROOT::Math::PxPyPzMVector recCandidate = recMother(track1, track2, masstrack1, masstrack2);

    if (downSampleBkgFactor < 1.) {
      float pseudoRndm = track1.pt() * 1000. - static_cast<int64_t>(track1.pt() * 1000);
      if (recCandidate.pt() < ptMaxForDownSample && pseudoRndm >= downSampleBkgFactor) {
        return;
      }
    }

    // Normalized impact parameter product for the candidate
    float normImpactParamProduct = 1.0 / (std::sqrt(std::pow(track1.sigmaDcaXY2() / track1.dcaXY(), 2) + std::pow(track2.sigmaDcaXY2() / track2.dcaXY(), 2)));

    resoMLCandidates(collision.centFT0M(),
                     track1.pt(), track1.p(), track1.phi(), track1.eta(), track1.rapidity(masstrack1), track1.dcaXY(), track1.sigmaDcaXY2(), track1.dcaZ(), track1.sigmaDcaZ2(),
                     track1.tpcNSigmaPi(), track1.tpcNSigmaPr(), track1.tofNSigmaPi(), track1.tofNSigmaPr(), tpctofPi1, tpctofPr1,
                     track2.pt(), track2.p(), track2.phi(), track2.eta(), track2.rapidity(masstrack2), track2.dcaXY(), track2.sigmaDcaXY2(), track2.dcaZ(), track2.sigmaDcaZ2(),
                     track2.tpcNSigmaPi(), track2.tpcNSigmaPr(), track2.tofNSigmaPi(), track2.tofNSigmaPr(), tpctofPi2, tpctofPr2,
                     recCandidate.M(), recCandidate.Pt(), recCandidate.P(), recCandidate.Phi(),
                     recCandidate.Eta(), recCandidate.Rapidity(), track1.sign() + track2.sign(), track1.dcaXY() * track2.dcaXY(), normImpactParamProduct);
  }

  template <typename T>
  bool isMCDelta(const T& track1, const T& track2, const aod::McParticles& mcParticles)
  {
    if (!track1.has_mcParticle() || !track2.has_mcParticle()) {
      return false;
    }

    auto mcTrack1 = mcParticles.rawIteratorAt(track1.mcParticleId());
    auto mcTrack2 = mcParticles.rawIteratorAt(track2.mcParticleId());

    if (!mcTrack1.isPhysicalPrimary() || !mcTrack2.isPhysicalPrimary()) {
      return false;
    }
    const bool isDelta = (mcTrack1.pdgCode() == PDG_t::kProton && mcTrack2.pdgCode() == PDG_t::kPiPlus);
    const bool isAntiDelta = (mcTrack1.pdgCode() == PDG_t::kProtonBar && mcTrack2.pdgCode() == PDG_t::kPiMinus);
    if (!isDelta && !isAntiDelta) {
      return false;
    }

    const auto mcTrack1MotherIndexes = mcTrack1.mothersIds();
    const auto mcTrack2MotherIndexes = mcTrack2.mothersIds();
    const int expectedMotherPdg = isDelta ? DeltaPlusPlusPdg : -DeltaPlusPlusPdg;

    for (const auto& mcTrack1MotherIndex : mcTrack1MotherIndexes) {
      for (const auto& mcTrack2MotherIndex : mcTrack2MotherIndexes) {
        if (mcTrack1MotherIndex != mcTrack2MotherIndex) {
          continue;
        }

        const auto mother = mcParticles.rawIteratorAt(mcTrack1MotherIndex);
        if (mother.pdgCode() == expectedMotherPdg) {
          return true;
        }
      }
    }
    return false;
  }

  void processData4MLDelta(SelCollisions::iterator const& collision, FullTracks const&)
  {
    auto posThisColl = posTracks->sliceByCached(aod::track::collisionId, collision.globalIndex(), cache);
    auto negThisColl = negTracks->sliceByCached(aod::track::collisionId, collision.globalIndex(), cache);

    // Delta++ -> p pi+ (positive x positive)
    for (const auto& track1 : posThisColl) {
      if (!passesLoosePID<Pr>(track1)) {
        continue;
      }
      for (const auto& track2 : posThisColl) {
        if (track1.globalIndex() == track2.globalIndex()) {
          continue;
        }
        if (!passesLoosePID<Pi>(track2)) {
          continue;
        }
        fillCandidateTree4ML(collision, track1, track2, massPr, massPi);
      }
    }

    // anti-Delta-- -> pbar pi- (negative x negative)
    for (const auto& track1 : negThisColl) {
      if (!passesLoosePID<Pr>(track1)) {
        continue;
      }
      for (const auto& track2 : negThisColl) {
        if (track1.globalIndex() == track2.globalIndex()) {
          continue;
        }
        if (!passesLoosePID<Pi>(track2)) {
          continue;
        }
        fillCandidateTree4ML(collision, track1, track2, massPr, massPi);
      }
    }
  }

  PROCESS_SWITCH(DeltaResonanceTreeCreator, processData4MLDelta, "Fill ResoMLCandidates for Delta in Data", true);

  void processMC4MLDelta(SimCollisions::iterator const& collision, FullMCTracks const&, aod::McParticles const& mcParticles)
  {
    auto posThisColl = posMCTracks->sliceByCached(aod::track::collisionId, collision.globalIndex(), cache);
    auto negThisColl = negMCTracks->sliceByCached(aod::track::collisionId, collision.globalIndex(), cache);

    // Delta++ -> p pi+ (positive x positive)
    for (const auto& track1 : posThisColl) {
      if (!passesLoosePID<Pr>(track1)) {
        continue;
      }
      for (const auto& track2 : posThisColl) {
        if (track1.globalIndex() == track2.globalIndex()) {
          continue;
        }
        if (!passesLoosePID<Pi>(track2)) {
          continue;
        }
        const bool isSignal = isMCDelta(track1, track2, mcParticles);
        if (fillOnlySignal && !isSignal) {
          continue;
        }
        if (fillOnlyBackground && isSignal) {
          continue;
        }
        fillCandidateTree4ML(collision, track1, track2, massPr, massPi);
      }
    }

    // anti-Delta-- -> pbar pi- (negative x negative)
    for (const auto& track1 : negThisColl) {
      if (!passesLoosePID<Pr>(track1)) {
        continue;
      }
      for (const auto& track2 : negThisColl) {
        if (track1.globalIndex() == track2.globalIndex()) {
          continue;
        }
        if (!passesLoosePID<Pi>(track2)) {
          continue;
        }
        const bool isSignal = isMCDelta(track1, track2, mcParticles);
        if (fillOnlySignal && !isSignal) {
          continue;
        }
        if (fillOnlyBackground && isSignal) {
          continue;
        }
        fillCandidateTree4ML(collision, track1, track2, massPr, massPi);
      }
    }
  }
  PROCESS_SWITCH(DeltaResonanceTreeCreator, processMC4MLDelta, "Fill ResoMLCandidates for Delta in MC", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  return WorkflowSpec{adaptAnalysisTask<DeltaResonanceTreeCreator>(context)};
}
