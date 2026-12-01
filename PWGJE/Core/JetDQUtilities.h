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

/// \file JetDQUtilities.h
/// \brief Jet DQ related utilities
///
/// \author Nima Zardoshti <nima.zardoshti@cern.ch>

#ifndef PWGJE_CORE_JETDQUTILITIES_H_
#define PWGJE_CORE_JETDQUTILITIES_H_

#include "PWGJE/DataModel/Jet.h"

#include "Common/Core/RecoDecay.h"

#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoA.h>

#include <TPDGCode.h>

#include <Rtypes.h>

#include <array>
#include <cstdint>
#include <string>
#include <type_traits>

namespace jetdqutilities
{

/**
 * returns true if the candidate is from a Dielectron table
 */
template <typename T>
constexpr bool isDielectronCandidate()
{
  return std::is_same_v<std::decay_t<T>, o2::aod::CandidatesDielectronData::iterator> || std::is_same_v<std::decay_t<T>, o2::aod::CandidatesDielectronData::filtered_iterator> || std::is_same_v<std::decay_t<T>, o2::aod::CandidatesDielectronMCD::iterator> || std::is_same_v<std::decay_t<T>, o2::aod::CandidatesDielectronMCD::filtered_iterator>;
}

/**
 * returns true if the candidate is from a MC Dielectron table
 */
template <typename T>
constexpr bool isDielectronMcCandidate()
{
  return std::is_same_v<std::decay_t<T>, o2::aod::CandidatesDielectronMCP::iterator> || std::is_same_v<std::decay_t<T>, o2::aod::CandidatesDielectronMCP::filtered_iterator>;
}

/**
 * returns true if the table is a Dielectron table
 */
template <typename T>
constexpr bool isDielectronTable()
{
  return isDielectronCandidate<typename T::iterator>() || isDielectronCandidate<typename T::filtered_iterator>();
}

/**
 * returns true if the table is a Dielectron MC table
 */
template <typename T>
constexpr bool isDielectronMcTable()
{
  return isDielectronMcCandidate<typename T::iterator>() || isDielectronMcCandidate<typename T::filtered_iterator>();
}

/**
 * returns true if the candidate is from a Dimuon table
 */
template <typename T>
constexpr bool isDimuonCandidate()
{
  return std::is_same_v<std::decay_t<T>, o2::aod::CandidatesDimuonData::iterator> || std::is_same_v<std::decay_t<T>, o2::aod::CandidatesDimuonData::filtered_iterator> || std::is_same_v<std::decay_t<T>, o2::aod::CandidatesDimuonMCD::iterator> || std::is_same_v<std::decay_t<T>, o2::aod::CandidatesDimuonMCD::filtered_iterator>;
}

/**
 * returns true if the candidate is from a MC Dimuon table
 */
template <typename T>
constexpr bool isDimuonMcCandidate()
{
  return std::is_same_v<std::decay_t<T>, o2::aod::CandidatesDimuonMCP::iterator> || std::is_same_v<std::decay_t<T>, o2::aod::CandidatesDimuonMCP::filtered_iterator>;
}

/**
 * returns true if the table is a Dimuon table
 */
template <typename T>
constexpr bool isDimuonTable()
{
  return isDimuonCandidate<typename T::iterator>() || isDimuonCandidate<typename T::filtered_iterator>();
}

/**
 * returns true if the table is a Dimuon MC table
 */
template <typename T>
constexpr bool isDimuonMcTable()
{
  return isDimuonMcCandidate<typename T::iterator>() || isDimuonMcCandidate<typename T::filtered_iterator>();
}

/**
 * returns true if the candidate is from a DQ table
 * * @param candidate candidate that is being checked
 */
template <typename T>
constexpr bool isDQCandidate()
{
  if constexpr (isDielectronCandidate<T>()) {
    return true;
  } else if constexpr (isDimuonCandidate<T>()) {
    return true;
  } else {
    return false;
  }
}

/**
 * returns true if the candidate is from a DQ MC candidate table
 * * @param candidate candidate that is being checked
 */
template <typename T>
constexpr bool isDQMcCandidate()
{
  if constexpr (isDielectronMcCandidate<T>()) {
    return true;
  } else if constexpr (isDimuonMcCandidate<T>()) {
    return true;
  } else {
    return false;
  }
}

/**
 * returns true if the table type is a DQ table
 */
template <typename T>
constexpr bool isDQTable()
{
  if constexpr (isDielectronCandidate<typename T::iterator>() || isDielectronCandidate<typename T::filtered_iterator>()) {
    return true;
  } else if constexpr (isDimuonCandidate<typename T::iterator>() || isDimuonCandidate<typename T::filtered_iterator>()) {
    return true;
  } else {
    return false;
  }
}

/**
 * returns true if the table type is a DQ MC table
 */
template <typename T>
constexpr bool isDQMcTable()
{
  if constexpr (isDielectronMcCandidate<typename T::iterator>() || isDielectronMcCandidate<typename T::filtered_iterator>()) {
    return true;
  } else if constexpr (isDimuonMcCandidate<typename T::iterator>() || isDimuonMcCandidate<typename T::filtered_iterator>()) {
    return true;
  } else {
    return false;
  }
}

/**
 * returns the PDG of the candidate based on Dielectron Table
 *
 * @param candidate dielectron candidate that is being checked
 */
template <typename T>
int getDQCandidatePDG(T const& /*candidate*/)
{
  if constexpr (isDielectronCandidate<T>() || isDielectronMcCandidate<T>()) {
    return static_cast<int>(o2::constants::physics::Pdg::kJPsi);
  } else if constexpr (isDimuonCandidate<T>() || isDimuonMcCandidate<T>()) {
    return static_cast<int>(o2::constants::physics::Pdg::kJPsi);
  } else {
    return 0;
  }
}

/**
 * returns the PDG of the candidates in the table type
 */
template <typename T>
int getDQTablePDG()
{
  if constexpr (isDielectronTable<T>() || isDielectronMcTable<T>()) {
    return static_cast<int>(o2::constants::physics::Pdg::kJPsi);
  } else if constexpr (isDimuonTable<T>() || isDimuonMcTable<T>()) {
    return static_cast<int>(o2::constants::physics::Pdg::kJPsi);
  } else {
    return 0;
  }
}

/**
 * returns the mass of the candidate based on DQ Table
 *
 * @param candidate DQ candidate that is being checked
 */
template <typename T>
float getDQCandidatePDGMass(T const& /*candidate*/)
{
  if constexpr (isDielectronCandidate<T>() || isDielectronMcCandidate<T>()) {
    return static_cast<float>(o2::constants::physics::MassJPsi);
  } else if constexpr (isDimuonCandidate<T>() || isDimuonMcCandidate<T>()) {
    return static_cast<float>(o2::constants::physics::MassJPsi);
  } else {
    return -1.0;
  }
}

/**
 * returns the mass of the candidates in the table type
 *
 */
template <typename T>
float getDQTablePDGMass()
{
  if constexpr (isDielectronTable<T>() || isDielectronMcTable<T>()) {
    return static_cast<float>(o2::constants::physics::MassJPsi);
  } else if constexpr (isDimuonTable<T>() || isDimuonMcTable<T>()) {
    return static_cast<float>(o2::constants::physics::MassJPsi);
  } else {
    return -1.0;
  }
}

/**
 * returns the mass of the candidate based on DQ Table
 *
 * @param candidate DQ candidate that is being checked
 */
template <typename T>
float getDQCandidateInvariantMass(T const& candidate)
{
  return candidate.mass();
}

/**
 * returns true if the candidate is matched to a reconstructed level candidate with the correct decay
 * * @param candidate candidate that is being checked
 */
template <typename T>
constexpr bool isMatchedDQCandidate(T const& /*candidate*/)
{
  if constexpr (isDielectronCandidate<T>()) {
    // For now the decision to select signals is done in the DQ framework
    return true;
  } else if constexpr (isDielectronMcCandidate<T>()) {
    return true; // this is true because we always only select Jpsi in our decay channel. If more channels are added this needs to be expanded
  } else if constexpr (isDimuonCandidate<T>()) {
    // For now the decision to select signals is done in the DQ framework
    return true;
  } else if constexpr (isDimuonMcCandidate<T>()) {
    return true; // this is true because we always only select Jpsi in our decay channel. If more channels are added this needs to be expanded
  } else {
    return false;
  }
}

/**
 * returns true if the track is a daughter of the dielectron candidate
 *
 * @param track track that is being checked
 * @param candidate Dielectron candidate that is being checked
 */
template <typename T, typename U>
bool isDQDaughterTrack(T& track, U& candidate)
{
  if constexpr (isDielectronCandidate<U>() || isDimuonCandidate<U>()) {
    if (candidate.prong0Id() == track.globalIndex() || candidate.prong1Id() == track.globalIndex()) {
      return true;
    } else {
      return false;
    }
  } else {
    return false;
  }
}

/**
 * returns the index of the JMcParticle matched to the DQ candidate
 *
 * @param candidate dq candidate that is being checked
 * @param tracks track table
 * @param particles particle table
 */
template <typename T, typename U, typename V>
auto matchedDQParticleId(const T& candidate, const U& /*tracks*/, const V& particles)
{
  return RecoDecay::getMother(particles, candidate.template prong0_as<U>().template mcParticle_as<V>(), getDQCandidatePDG(candidate), true);
}

/**
 * returns the JMcParticle matched to the DQ candidate
 *
 * @param candidate d1 candidate that is being checked
 * @param tracks track table
 * @param particles particle table
 */
template <typename T, typename U, typename V>
auto matchedDQParticle(const T& candidate, const U& /*tracks*/, const V& particles)
{
  return particles.iteratorAt(RecoDecay::getMother(particles, candidate.template prong0_as<U>().template mcParticle_as<V>(), getDQCandidatePDG(candidate), true));
}

/**
 * returns a slice of the table depending on the index of the Dielectron candidate
 *
 * @param candidate dielectron candidate that is being checked
 * @param table the table to be sliced
 */
template <typename T, typename U, typename V>
auto slicedPerDielectronCandidate(T const& table, U const& candidate, V const& perDielectronCandidate)
{
  if constexpr (isDielectronCandidate<U>()) {
    return table.sliceBy(perDielectronCandidate, candidate.globalIndex());
  } else {
    return table;
  }
}

/**
 * returns a slice of the table depending on the index of the Dielectron jet
 * @param DielectronTable dielectron table type
 * @param jet jet that the slice is based on
 * @param table the table to be sliced
 */
template <typename DielectronTable, typename T, typename U, typename V>
auto slicedPerDielectronJet(T const& table, U const& jet, V const& perDielectronJet)
{
  if constexpr (isDielectronTable<DielectronTable>() || isDielectronMcTable<DielectronTable>()) {
    return table.sliceBy(perDielectronJet, jet.globalIndex());
  } else {
    return table;
  }
}

/**
 * returns the Dielectron collision Id of candidate based on type of Dielectron candidate
 *
 * @param candidate dielectron candidate that is being checked
 */
template <typename T>
int getDQCandidateCollisionId(T const& candidate)
{
  return candidate.reducedeventId();
}

/**
 * returns the Dielectron Mc collision Id of candidate based on type of Dielectron candidate
 *
 * @param candidate dielectron candidate that is being checked
 */
template <typename T>
int getDQMcCandidateCollisionId(T const& candidate)
{
  if constexpr (isDielectronMcCandidate<T>()) {
    return candidate.dielectronmccollisionId();
  } else if constexpr (isDimuonMcCandidate<T>()) {
    return candidate.dimuonmccollisionId();
  } else {
    return -1;
  }
}

template <typename T, typename U>
bool isDielectronParticle(T const& particles, U const& particle)
{
  return RecoDecay::isMatchedMCGen(particles, particle, o2::constants::physics::Pdg::kJPsi, std::array{+kElectron, -kElectron}, true);
}

template <typename T, typename U>
bool isDimuonParticle(T const& particles, U const& particle)
{
  return RecoDecay::isMatchedMCGen(particles, particle, o2::constants::physics::Pdg::kJPsi, std::array{+kMuonPlus, +kMuonMinus}, true);
}

enum JQParticleDecays {
  JPsiToEE = 0,
  JPsiToMuMu = 1
};
/*
template <typename T>
bool selectDielectronParticleDecay(T const& dielectronParticle, int dielectronParticleDecaySelection = -1)
{
  if (dielectronParticleDecaySelection == -1) {
    return true;
  }
  return (dielectronParticle.decayFlag() & (1 << dielectronParticleDecaySelection));
}

int initialiseDielectronParticleDecaySelection(const std::string& dielectronParticleDecaySelection)
{
  if (dielectronParticleDecaySelection == "JPsiToEE") {
    return JQParticleDecays::JPsiToEE;
  }
  return -1;
}
*/
template <typename T, typename U>
uint8_t setDQParticleDecayBit(T const& particles, U const& particle)
{
  uint8_t bit = 0;
  if (RecoDecay::isMatchedMCGen(particles, particle, o2::constants::physics::Pdg::kJPsi, std::array{+kElectron, -kElectron}, true)) {
    SETBIT(bit, JQParticleDecays::JPsiToEE);
  }
  if (RecoDecay::isMatchedMCGen(particles, particle, o2::constants::physics::Pdg::kJPsi, std::array{+kMuonPlus, +kMuonMinus}, true)) {
    SETBIT(bit, JQParticleDecays::JPsiToMuMu);
  }
  return bit;
}

template <typename T, typename U>
void fillDQCollisionTable(T const& collision, U& DQCollisionTable)
{
  DQCollisionTable(collision.tag_raw(), collision.runNumber(), collision.posX(), collision.posY(), collision.posZ(), collision.numContrib(), collision.collisionTime(), collision.collisionTimeRes());
}

template <typename T, typename U>
void fillDQMcCollisionTable(T const& mcCollision, U& DQMcCollisionTable)
{
  DQMcCollisionTable(mcCollision.posX(), mcCollision.posY(), mcCollision.posZ());
}

template <typename T, typename U, typename V>
void fillDielectronCandidateTable(T const& candidate, int32_t collisionIndex, U& DielectronTable, V& DielectronAllTable)
{
  DielectronTable(collisionIndex, candidate.mass(), candidate.pt(), candidate.eta(), candidate.phi(), candidate.sign(), candidate.filterMap_raw(), candidate.mcDecision());

  DielectronAllTable(
    candidate.mass(), candidate.pt(), candidate.eta(), candidate.phi(), candidate.sign(),
    candidate.filterMap_raw(), candidate.mcDecision(),

    candidate.pt1(), candidate.eta1(), candidate.phi1(),
    candidate.itsClusterMap1(), candidate.itsChi2NCl1(),
    candidate.tpcNClsCR1(), candidate.tpcNClsFound1(), candidate.tpcChi2NCl1(),
    candidate.dcaXY1(), candidate.dcaZ1(),
    candidate.tpcSignal1(), candidate.tpcNSigmaEl1(), candidate.tpcNSigmaPi1(), candidate.tpcNSigmaPr1(),
    candidate.tofBeta1(), candidate.tofNSigmaEl1(), candidate.tofNSigmaPi1(), candidate.tofNSigmaPr1(),

    candidate.pt2(), candidate.eta2(), candidate.phi2(),
    candidate.itsClusterMap2(), candidate.itsChi2NCl2(),
    candidate.tpcNClsCR2(), candidate.tpcNClsFound2(), candidate.tpcChi2NCl2(),
    candidate.dcaXY2(), candidate.dcaZ2(),
    candidate.tpcSignal2(), candidate.tpcNSigmaEl2(), candidate.tpcNSigmaPi2(), candidate.tpcNSigmaPr2(),
    candidate.tofBeta2(), candidate.tofNSigmaEl2(), candidate.tofNSigmaPi2(), candidate.tofNSigmaPr2(),

    candidate.dcaxyztrk0KF(), candidate.dcaxyztrk1KF(), candidate.dcaxyzbetweentrksKF(),
    candidate.dcaxytrk0KF(), candidate.dcaxytrk1KF(), candidate.dcaxybetweentrksKF(),
    candidate.deviationTrk0KF(), candidate.deviationTrk1KF(),
    candidate.deviationxyTrk0KF(), candidate.deviationxyTrk1KF(),
    candidate.massKFGeo(), candidate.chi2overndfKFGeo(),
    candidate.decaylengthKFGeo(), candidate.decaylengthovererrKFGeo(),
    candidate.decaylengthxyKFGeo(), candidate.decaylengthxyovererrKFGeo(),
    candidate.pseudoproperdecaytimeKFGeo(), candidate.pseudoproperdecaytimeErrKFGeo(), candidate.cosPAKFGeo(),
    candidate.pairDCAxyz(), candidate.pairDCAxy(),
    candidate.deviationPairKF(), candidate.deviationxyPairKF(),
    candidate.massKFGeoTop(), candidate.chi2overndfKFGeoTop(),
    candidate.tauz(), candidate.tauxy(), candidate.lz(), candidate.lxy());
}

template <typename T, typename U, typename V>
void fillDimuonCandidateTable(T const& candidate, int32_t collisionIndex, U& DimuonTable, V& DimuonAllTable)
{
  DimuonTable(collisionIndex, candidate.mass(), candidate.pt(), candidate.eta(), candidate.phi(), candidate.sign(), candidate.filterMap_raw(), candidate.mcDecision());

  DimuonAllTable(
    candidate.posX(), candidate.posY(), candidate.posZ(), candidate.numContrib(),
    candidate.selection_raw(), candidate.evSelection_raw(),
    candidate.mcPosX(), candidate.mcPosY(), candidate.mcPosZ(),
    candidate.mass(),
    candidate.mcDecision(),
    candidate.pt(), candidate.eta(), candidate.phi(), candidate.sign(), candidate.chi2pca(),
    candidate.tauz(), candidate.tauzErr(),
    candidate.tauxy(), candidate.tauxyErr(),
    candidate.cosPointingAngle(),
    candidate.pt1(), candidate.eta1(), candidate.phi1(), candidate.sign1(),
    candidate.pt2(), candidate.eta2(), candidate.phi2(), candidate.sign2(),
    candidate.fwdDcaX1(), candidate.fwdDcaY1(), candidate.fwdDcaX2(), candidate.fwdDcaY2(),
    candidate.mcMask1(), candidate.mcMask2(),
    candidate.chi2MatchMCHMID1(), candidate.chi2MatchMCHMID2(),
    candidate.chi2MatchMCHMFT1(), candidate.chi2MatchMCHMFT2(),
    candidate.chi21(), candidate.chi22(),
    candidate.ptMC1(), candidate.etaMC1(), candidate.phiMC1(), candidate.eMC1(),
    candidate.ptMC2(), candidate.etaMC2(), candidate.phiMC2(), candidate.eMC2(),
    candidate.vx1(), candidate.vy1(), candidate.vz1(), candidate.vt1(),
    candidate.vx2(), candidate.vy2(), candidate.vz2(), candidate.vt2(),
    candidate.isAmbig1(), candidate.isAmbig2(),
    candidate.isCorrectAssoc1(), candidate.isCorrectAssoc2(),
    candidate.u2q2(),
    candidate.u3q3(),
    candidate.r2epab(),
    candidate.r2spab(),
    candidate.centft0c(),
    candidate.cos2deltaphi(),
    candidate.cos3deltaphi(),
    candidate.corr2poi(),
    candidate.corr4poi(),
    candidate.m01poi(),
    candidate.m0111poi(),
    candidate.multdimuons(),
    candidate.vertexPz(),
    candidate.sVertex());
}

template <typename T, typename U>
void fillDQCandidateMcTable(T const& candidate, int32_t mcCollisionIndex, U& DQMcTable)
{
  DQMcTable(mcCollisionIndex, candidate.pt(), candidate.eta(), candidate.phi(), candidate.y(), candidate.e(), candidate.m(), candidate.vx(), candidate.vy(), candidate.vz(), candidate.vt(), candidate.pdgCode(), candidate.statusCode(), candidate.flags(), candidate.decayFlag(), candidate.origin());
}

}; // namespace jetdqutilities

#endif // PWGJE_CORE_JETDQUTILITIES_H_
