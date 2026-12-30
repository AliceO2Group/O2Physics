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

/// \file JetTagging.h
/// \brief Table definitions for hf jet tagging
///
/// \author Nima Zardoshti <nima.zardoshti@cern.ch>
/// \author Hanseo Park <hanseo.park@cern.ch>

#ifndef PWGJE_DATAMODEL_JETTAGGING_H_
#define PWGJE_DATAMODEL_JETTAGGING_H_

#include "PWGJE/Core/JetTaggingUtilities.h"
#include "PWGJE/DataModel/Jet.h" // IWYU pragma: keep
#include "PWGJE/DataModel/JetReducedData.h"

#include "Common/Core/RecoDecay.h"

#include <Framework/ASoA.h>

#include <Rtypes.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace o2::aod
{

// One row per original JTrack so DCA, PID and MC labels remain joinable.
// Dropped tracks have zero pT and are absent from the EWCS jet constituents.
DECLARE_SOA_TABLE(BJetEwcsTracks, "AOD", "BJEWCSTRACK",
                  o2::soa::Index<>,
                  jtrack::JCollisionId,
                  jtrack::Pt,
                  jtrack::Eta,
                  jtrack::Phi,
                  jtrack::TrackSel,
                  jtrack::Px<jtrack::Pt, jtrack::Phi>,
                  jtrack::Py<jtrack::Pt, jtrack::Phi>,
                  jtrack::Pz<jtrack::Pt, jtrack::Eta>,
                  jtrack::P<jtrack::Pt, jtrack::Eta>,
                  jtrack::Energy<jtrack::Pt, jtrack::Eta>,
                  jtrack::Sign<jtrack::TrackSel>);

#ifdef PWGJE_BJET_EWCS
// Keep the native EWCS jets. Only their constituent references need translation
// from compact subtraction rows to the original track and MC particle tables.
using BJetDataJets = ChargedEventWiseSubtractedJets;
DECLARE_SOA_TABLE(BJetDataConstituents, "AOD", "BJEWCCONSTS", Chargedjetconstituents::JTrackIds);
using BJetMCDJets = ChargedMCDetectorLevelEventWiseSubtractedJets;
DECLARE_SOA_TABLE(BJetMCDConstituents, "AOD", "BJEWDCONSTS", ChargedMCDetectorLeveljetconstituents::JTrackIds);
using BJetMCPJets = ChargedMCParticleLevelEventWiseSubtractedJets;
DECLARE_SOA_TABLE(BJetMCPConstituents, "AOD", "BJEWPCONSTS", ChargedMCParticleLeveljetconstituents::JMcParticleIds);

DECLARE_SOA_TABLE(BJetMCDMatches, "AOD", "BJEWD2P",
                  ChargedMCParticleLevelEventWiseSubtractedjetmatchingGeo::ChargedMCParticleLevelEventWiseSubtractedJetIds,
                  ChargedMCParticleLevelEventWiseSubtractedjetmatchingPt::ChargedMCParticleLevelEventWiseSubtractedJetIds,
                  ChargedMCParticleLevelEventWiseSubtractedjetmatchingCand::ChargedMCParticleLevelEventWiseSubtractedJetIds);
DECLARE_SOA_TABLE(BJetMCPMatches, "AOD", "BJEWP2D",
                  ChargedMCDetectorLevelEventWiseSubtractedjetmatchingGeo::ChargedMCDetectorLevelEventWiseSubtractedJetIds,
                  ChargedMCDetectorLevelEventWiseSubtractedjetmatchingPt::ChargedMCDetectorLevelEventWiseSubtractedJetIds,
                  ChargedMCDetectorLevelEventWiseSubtractedjetmatchingCand::ChargedMCDetectorLevelEventWiseSubtractedJetIds);
// EWCS outlier decisions belong to the b-jet workflow, independently of raw jets.
DECLARE_SOA_TABLE(BJetCollisionOutliers, "AOD", "BJEWCOLLOUT", jcollision::IsOutlier);
DECLARE_SOA_TABLE(BJetMcCollisionOutliers, "AOD", "BJEWMCCOLLOUT", jmccollision::IsOutlier);
using BJetInputTracks = BJetEwcsTracks;
inline constexpr bool BJetUsesEwcs = true;
#else
using BJetDataJets = ChargedJets;
using BJetDataConstituents = ChargedJetConstituents;
using BJetMCDJets = ChargedMCDetectorLevelJets;
using BJetMCDConstituents = ChargedMCDetectorLevelJetConstituents;
using BJetMCPJets = ChargedMCParticleLevelJets;
using BJetMCPConstituents = ChargedMCParticleLevelJetConstituents;
using BJetMCDMatches = ChargedMCDetectorLevelJetsMatchedToChargedMCParticleLevelJets;
using BJetMCPMatches = ChargedMCParticleLevelJetsMatchedToChargedMCDetectorLevelJets;
using BJetCollisionOutliers = JCollisionOutliers;
using BJetMcCollisionOutliers = JMcCollisionOutliers;
using BJetInputTracks = JTracks;
inline constexpr bool BJetUsesEwcs = false;
#endif
using BJetInputTracksMCD = o2::soa::Join<BJetInputTracks, JMcTrackLbs>;

// Defines derived extension data inside jets for tagging
namespace jtracktag
{
DECLARE_SOA_COLUMN(DcaXYZ, dcaXYZ, float);
DECLARE_SOA_COLUMN(SigmaDcaXYZ2, sigmaDcaXYZ2, float);
} // namespace jtracktag

DECLARE_SOA_TABLE(JTracksTag, "AOD", "JTracksTag",
                  jtracktag::DcaXYZ,
                  jtracktag::SigmaDcaXYZ2);

using JTrackTag = JTracksTag::iterator;

namespace secondary_vertex_params
{
DECLARE_SOA_COLUMN(XPrimaryVertex, xPrimaryVertex, float);
DECLARE_SOA_COLUMN(YPrimaryVertex, yPrimaryVertex, float);
DECLARE_SOA_COLUMN(ZPrimaryVertex, zPrimaryVertex, float);
DECLARE_SOA_COLUMN(XSecondaryVertex, xSecondaryVertex, float);
DECLARE_SOA_COLUMN(YSecondaryVertex, ySecondaryVertex, float);
DECLARE_SOA_COLUMN(ZSecondaryVertex, zSecondaryVertex, float);
DECLARE_SOA_COLUMN(Px, px, float);
DECLARE_SOA_COLUMN(Py, py, float);
DECLARE_SOA_COLUMN(Pz, pz, float);
DECLARE_SOA_COLUMN(E, e, float);
DECLARE_SOA_COLUMN(M, m, float);
DECLARE_SOA_COLUMN(Chi2PCA, chi2PCA, float);
DECLARE_SOA_COLUMN(Dispersion, dispersion, float);
DECLARE_SOA_COLUMN(ErrorDecayLength, errorDecayLength, float);
DECLARE_SOA_COLUMN(ErrorDecayLengthXY, errorDecayLengthXY, float);
DECLARE_SOA_DYNAMIC_COLUMN(RSecondaryVertex, rSecondaryVertex, [](float xVtxS, float yVtxS) -> float { return RecoDecay::sqrtSumOfSquares(xVtxS, yVtxS); });
DECLARE_SOA_DYNAMIC_COLUMN(Pt, pt, [](float px, float py) -> float { return RecoDecay::pt(px, py); });
DECLARE_SOA_DYNAMIC_COLUMN(P, p, [](float px, float py, float pz) -> float { return RecoDecay::p(px, py, pz); });
DECLARE_SOA_DYNAMIC_COLUMN(PVector, pVector, [](float px, float py, float pz) -> std::array<float, 3> { return std::array{px, py, pz}; });
DECLARE_SOA_DYNAMIC_COLUMN(Eta, eta, [](float px, float py, float pz) -> float { return RecoDecay::eta(std::array{px, py, pz}); });
DECLARE_SOA_DYNAMIC_COLUMN(Phi, phi, [](float px, float py) -> float { return RecoDecay::phi(px, py); });
DECLARE_SOA_DYNAMIC_COLUMN(Y, y, [](float px, float py, float pz, double m) -> float { return RecoDecay::y(std::array{px, py, pz}, m); });
DECLARE_SOA_DYNAMIC_COLUMN(DecayLength, decayLength, [](float xVtxP, float yVtxP, float zVtxP, float xVtxS, float yVtxS, float zVtxS) -> float { return RecoDecay::distance(std::array{xVtxP, yVtxP, zVtxP}, std::array{xVtxS, yVtxS, zVtxS}); });
DECLARE_SOA_DYNAMIC_COLUMN(DecayLengthXY, decayLengthXY, [](float xVtxP, float yVtxP, float xVtxS, float yVtxS) -> float { return RecoDecay::distanceXY(std::array{xVtxP, yVtxP}, std::array{xVtxS, yVtxS}); });
DECLARE_SOA_DYNAMIC_COLUMN(DecayLengthNormalised, decayLengthNormalised, [](float xVtxP, float yVtxP, float zVtxP, float xVtxS, float yVtxS, float zVtxS, float err) -> float { return RecoDecay::distance(std::array{xVtxP, yVtxP, zVtxP}, std::array{xVtxS, yVtxS, zVtxS}) / err; });
DECLARE_SOA_DYNAMIC_COLUMN(DecayLengthXYNormalised, decayLengthXYNormalised, [](float xVtxP, float yVtxP, float xVtxS, float yVtxS, float err) -> float { return RecoDecay::distanceXY(std::array{xVtxP, yVtxP}, std::array{xVtxS, yVtxS}) / err; });
DECLARE_SOA_DYNAMIC_COLUMN(Cpa, cpa, [](float xVtxP, float yVtxP, float zVtxP, float xVtxS, float yVtxS, float zVtxS, float px, float py, float pz) -> float { return RecoDecay::cpa(std::array{xVtxP, yVtxP, zVtxP}, std::array{xVtxS, yVtxS, zVtxS}, std::array{px, py, pz}); });
DECLARE_SOA_DYNAMIC_COLUMN(ImpactParameterXY, impactParameterXY, [](float xVtxP, float yVtxP, float zVtxP, float xVtxS, float yVtxS, float zVtxS, float px, float py, float pz) -> float { return RecoDecay::impParXY(std::array{xVtxP, yVtxP, zVtxP}, std::array{xVtxS, yVtxS, zVtxS}, std::array{px, py, pz}); });
} // namespace secondary_vertex_params

#define DECLARE_SV_TABLE(_jet_type_, _name_, _description_, _datatype_)                                                                                                                                                                                                                                                                                                                                             \
  namespace _datatype_##_name_##parameters                                                                                                                                                                                                                                                                                                                                                                          \
  {                                                                                                                                                                                                                                                                                                                                                                                                                 \
    DECLARE_SOA_INDEX_COLUMN(_jet_type_, jetIndex);                                                                                                                                                                                                                                                                                                                                                                 \
  }                                                                                                                                                                                                                                                                                                                                                                                                                 \
  DECLARE_SOA_TABLE(_datatype_##_name_##s, "AOD", _description_,                                                                                                                                                                                                                                                                                                                                                    \
                    o2::soa::Index<>,                                                                                                                                                                                                                                                                                                                                                                               \
                    _datatype_##_name_##parameters::_jet_type_##Id,                                                                                                                                                                                                                                                                                                                                                 \
                    secondary_vertex_params::XPrimaryVertex,                                                                                                                                                                                                                                                                                                                                                        \
                    secondary_vertex_params::YPrimaryVertex,                                                                                                                                                                                                                                                                                                                                                        \
                    secondary_vertex_params::ZPrimaryVertex,                                                                                                                                                                                                                                                                                                                                                        \
                    secondary_vertex_params::XSecondaryVertex,                                                                                                                                                                                                                                                                                                                                                      \
                    secondary_vertex_params::YSecondaryVertex,                                                                                                                                                                                                                                                                                                                                                      \
                    secondary_vertex_params::ZSecondaryVertex,                                                                                                                                                                                                                                                                                                                                                      \
                    secondary_vertex_params::Px,                                                                                                                                                                                                                                                                                                                                                                    \
                    secondary_vertex_params::Py,                                                                                                                                                                                                                                                                                                                                                                    \
                    secondary_vertex_params::Pz,                                                                                                                                                                                                                                                                                                                                                                    \
                    secondary_vertex_params::E,                                                                                                                                                                                                                                                                                                                                                                     \
                    secondary_vertex_params::M,                                                                                                                                                                                                                                                                                                                                                                     \
                    secondary_vertex_params::Chi2PCA,                                                                                                                                                                                                                                                                                                                                                               \
                    secondary_vertex_params::Dispersion,                                                                                                                                                                                                                                                                                                                                                            \
                    secondary_vertex_params::ErrorDecayLength,                                                                                                                                                                                                                                                                                                                                                      \
                    secondary_vertex_params::ErrorDecayLengthXY,                                                                                                                                                                                                                                                                                                                                                    \
                    secondary_vertex_params::RSecondaryVertex<secondary_vertex_params::XSecondaryVertex, secondary_vertex_params::YSecondaryVertex>,                                                                                                                                                                                                                                                                \
                    secondary_vertex_params::Pt<secondary_vertex_params::Px, secondary_vertex_params::Py>,                                                                                                                                                                                                                                                                                                          \
                    secondary_vertex_params::P<secondary_vertex_params::Px, secondary_vertex_params::Py, secondary_vertex_params::Pz>,                                                                                                                                                                                                                                                                              \
                    secondary_vertex_params::PVector<secondary_vertex_params::Px, secondary_vertex_params::Py, secondary_vertex_params::Pz>,                                                                                                                                                                                                                                                                        \
                    secondary_vertex_params::Eta<secondary_vertex_params::Px, secondary_vertex_params::Py, secondary_vertex_params::Pz>,                                                                                                                                                                                                                                                                            \
                    secondary_vertex_params::Phi<secondary_vertex_params::Px, secondary_vertex_params::Py>,                                                                                                                                                                                                                                                                                                         \
                    secondary_vertex_params::Y<secondary_vertex_params::Px, secondary_vertex_params::Py, secondary_vertex_params::Pz, secondary_vertex_params::M>,                                                                                                                                                                                                                                                  \
                    secondary_vertex_params::DecayLength<secondary_vertex_params::XPrimaryVertex, secondary_vertex_params::YPrimaryVertex, secondary_vertex_params::ZPrimaryVertex, secondary_vertex_params::XSecondaryVertex, secondary_vertex_params::YSecondaryVertex, secondary_vertex_params::ZSecondaryVertex>,                                                                                               \
                    secondary_vertex_params::DecayLengthXY<secondary_vertex_params::XPrimaryVertex, secondary_vertex_params::YPrimaryVertex, secondary_vertex_params::XSecondaryVertex, secondary_vertex_params::YSecondaryVertex>,                                                                                                                                                                                 \
                    secondary_vertex_params::DecayLengthNormalised<secondary_vertex_params::XPrimaryVertex, secondary_vertex_params::YPrimaryVertex, secondary_vertex_params::ZPrimaryVertex, secondary_vertex_params::XSecondaryVertex, secondary_vertex_params::YSecondaryVertex, secondary_vertex_params::ZSecondaryVertex, secondary_vertex_params::ErrorDecayLength>,                                          \
                    secondary_vertex_params::DecayLengthXYNormalised<secondary_vertex_params::XPrimaryVertex, secondary_vertex_params::YPrimaryVertex, secondary_vertex_params::XSecondaryVertex, secondary_vertex_params::YSecondaryVertex, secondary_vertex_params::ErrorDecayLengthXY>,                                                                                                                          \
                    secondary_vertex_params::Cpa<secondary_vertex_params::XPrimaryVertex, secondary_vertex_params::YPrimaryVertex, secondary_vertex_params::ZPrimaryVertex, secondary_vertex_params::XSecondaryVertex, secondary_vertex_params::YSecondaryVertex, secondary_vertex_params::ZSecondaryVertex, secondary_vertex_params::Px, secondary_vertex_params::Py, secondary_vertex_params::Pz>,                \
                    secondary_vertex_params::ImpactParameterXY<secondary_vertex_params::XPrimaryVertex, secondary_vertex_params::YPrimaryVertex, secondary_vertex_params::ZPrimaryVertex, secondary_vertex_params::XSecondaryVertex, secondary_vertex_params::YSecondaryVertex, secondary_vertex_params::ZSecondaryVertex, secondary_vertex_params::Px, secondary_vertex_params::Py, secondary_vertex_params::Pz>); \
  namespace _name_##indices                                                                                                                                                                                                                                                                                                                                                                                         \
  {                                                                                                                                                                                                                                                                                                                                                                                                                 \
    DECLARE_SOA_ARRAY_INDEX_COLUMN(_datatype_##_name_, secondaryVertices);                                                                                                                                                                                                                                                                                                                                          \
  }                                                                                                                                                                                                                                                                                                                                                                                                                 \
  DECLARE_SOA_TABLE(_datatype_##_name_##Indices, "AOD", _description_ "SVs", _name_##indices::_datatype_##_name_##Ids);

#define JETSV_TABLES_DEF(_jet_type_, _name_, _description_)      \
  DECLARE_SV_TABLE(_jet_type_##Jet, _name_, _description_, Data) \
  DECLARE_SV_TABLE(_jet_type_##MCDetectorLevelJet, _name_, _description_ "MCD", MCD)

JETSV_TABLES_DEF(Charged, SecondaryVertex3Prong, "3PRONG");
JETSV_TABLES_DEF(Charged, SecondaryVertex2Prong, "2PRONG");
JETSV_TABLES_DEF(Charged, SecondaryVertexNProng, "NPRONG");

// Defines the jet tagging table definition
namespace jettagging
{
namespace flavourdef
{
DECLARE_SOA_COLUMN(Origin, origin, int8_t);
DECLARE_SOA_COLUMN(NOpenB, nOpenB, int);                                                     //! Independent open-beauty chains associated to the MCP jet, or -1 if truth is unavailable
DECLARE_SOA_COLUMN(HasClosedB, hasClosedB, bool);                                            //! Whether a bottomonium is in the HF matching cone
DECLARE_SOA_COLUMN(HasOpenBFromClosedB, hasOpenBFromClosedB, bool);                          //! Whether an associated open-beauty hadron has a bottomonium ancestor
DECLARE_SOA_COLUMN(NOpenBFromConstituents, nOpenBFromConstituents, bool);                    //! Whether MCP decay products define the jet's beauty content
DECLARE_SOA_COLUMN(FlavourMcpJetId, flavourMcpJetId, int32_t);                               //! MCP jet selected for the detector jet's flavour, -1 if unmatched
DECLARE_SOA_COLUMN(LeadingBPairOrigin, leadingBPairOrigin, int8_t);                          //! -2 no pair, -1 unknown, 0 other, 1 gluon, 2 gamma/Z/H
DECLARE_SOA_ARRAY_INDEX_COLUMN_FULL(BeautyHadron, beautyHadrons, int32_t, JMcParticles, ""); //! Earliest open-beauty hadron per independent chain, ordered by decreasing pT
} // namespace flavourdef
DECLARE_SOA_COLUMN(BitTaggedjet, bitTaggedjet, uint16_t);
DECLARE_SOA_COLUMN(JetProb, jetProb, float);
DECLARE_SOA_COLUMN(ScoreML, scoreML, float);
DECLARE_SOA_DYNAMIC_COLUMN(IsTagged, isTagged, [](uint16_t bit, BJetTaggingMethod method) -> bool { return TESTBIT(bit, method); });
} // namespace jettagging

#define JETFLAVOURDEF_TABLE_DEF(_jet_type_, _name_, _description_)                                              \
  DECLARE_SOA_TABLE(_jet_type_##FlavourDef, "AOD", _description_ "FlavourDef", jettagging::flavourdef::Origin); \
  DECLARE_SOA_TABLE(_jet_type_##FlavourDefMultipleB, "AOD", _description_ "FlavourDefMB",                       \
                    jettagging::flavourdef::NOpenB,                                                             \
                    jettagging::flavourdef::HasClosedB,                                                         \
                    jettagging::flavourdef::HasOpenBFromClosedB,                                                \
                    jettagging::flavourdef::LeadingBPairOrigin,                                                 \
                    jettagging::flavourdef::NOpenBFromConstituents);

#define JETTAGGING_TABLE_DEF(_jet_type_, _name_, _description_)                       \
  namespace _name_##util                                                              \
  {                                                                                   \
    DECLARE_SOA_DYNAMIC_COLUMN(Dummy##_jet_type_##tagging, dummy##_jet_type##tagging, \
                               []() -> int { return 0; });                            \
  }                                                                                   \
  DECLARE_SOA_TABLE(_jet_type_##Tags, "AOD", _description_ "Tags",                    \
                    jettagging::BitTaggedjet, jettagging::JetProb,                    \
                    jettagging::ScoreML, jettagging::IsTagged<jettagging::BitTaggedjet>, _name_##util::Dummy##_jet_type_##tagging<>);

#define JETTAGGING_TABLES_DEF(_jet_type_, _description_)                                                       \
  JETTAGGING_TABLE_DEF(_jet_type_##Jet, _jet_type_##jet, _description_)                                        \
  JETFLAVOURDEF_TABLE_DEF(_jet_type_##MCDetectorLevelJet, _jet_type_##mcdetectorleveljet, _description_ "MCD") \
  JETTAGGING_TABLE_DEF(_jet_type_##MCDetectorLevelJet, _jet_type_##mcdetectorleveljet, _description_ "MCD")    \
  JETFLAVOURDEF_TABLE_DEF(_jet_type_##MCParticleLevelJet, _jet_type_##mcparticleleveljet, _description_ "MCP") \
  JETTAGGING_TABLE_DEF(_jet_type_##MCParticleLevelJet, _jet_type_##mcparticleleveljet, _description_ "MCP")

JETTAGGING_TABLES_DEF(Charged, "C");
JETTAGGING_TABLES_DEF(Full, "F");

// Same selected MCP jet and representatives used to assign nOpenB to each MCD jet.
DECLARE_SOA_TABLE(ChargedMCDetectorLevelJetBeautyHadronIds, "AOD", "CMCDBHADRONIDS", jettagging::flavourdef::FlavourMcpJetId, jettagging::flavourdef::BeautyHadronIds);

// One row per particle-level jet in processMCPByDistanceMultipleB, including jets without open beauty.
DECLARE_SOA_TABLE(ChargedMCParticleLevelJetBeautyHadronIds, "AOD", "CMCPBHADRONIDS", jettagging::flavourdef::BeautyHadronIds);

// Tables for full inference of GNN-based b-jet tagger (including track origin, vertex predictions)
namespace jetgnnindex
{
DECLARE_SOA_INDEX_COLUMN(JTrack, track);             //! index in JTracks of this GNN input track (not the parent AOD Tracks index)
DECLARE_SOA_COLUMN(TrackIndex, trackIndex, uint8_t); //! node index (0..255) in the GNN input after track selection/truncation; need not match the constituent-array position
// DECLARE_SOA_COLUMN(EdgeIndex, edgeIndex, uint8_t);    //! unique in-jet edge index for the (i,j) constituent-track pair, i<j, triangular order i*(2N-i-1)/2+(j-i-1)
// DECLARE_SOA_DYNAMIC_COLUMN(TrackIds, trackIds, //! inverse of the triangular edge indexing above: for n constituent tracks, recovers the (i,j) in-jet track index pair (i<j) this edge connects
//                           [](uint8_t edgeIndex, int n) -> std::pair<uint8_t, uint8_t> {
//                             int i = 0;
//                             int offset = 0;
//                             while (offset + (n - 1 - i) <= static_cast<int>(edgeIndex)) {
//                               offset += (n - 1 - i);
//                               i++;
//                             }
//                             int j = i + 1 + (static_cast<int>(edgeIndex) - offset);
//                             return std::pair<uint8_t, uint8_t>{static_cast<uint8_t>(i), static_cast<uint8_t>(j)};
//                           });
} // namespace jetgnnindex

namespace jetgnnlabel
{
DECLARE_SOA_COLUMN(Origin, origin, uint8_t);                           //! Spatial: 0 background, 1 charm, 2 beauty, 3 PV, 4 other secondary. Decay chains: 0 background, 1 light primary, 2 light secondary, 3 prompt charm, 4 charm from open beauty, 5 other open-beauty decay.
DECLARE_SOA_COLUMN(ChainBeautyHadronId, chainBeautyHadronId, int32_t); //! Representative JMcParticle of this truth chain, -1 if unassigned
DECLARE_SOA_COLUMN(VertexIndex, vertexIndex, int16_t);                 //! Spatial: -1 unassigned, 0 PV, positive secondary ranks. Decay chains: 0 unassigned, positive ranks by descending open-beauty hadron truth pT.
// DECLARE_SOA_COLUMN(SameVertex, sameVertex, bool);      //! true if the (i,j) constituent-track pair of this edge share the same in-jet vertex cluster (same trkVtxIndex from vertexClustering())
} // namespace jetgnnlabel

namespace jetgnnscore
{
DECLARE_SOA_COLUMN(TrackScoreML, trackScoreML, float);      //! GNN track-origin D_b per GnnTracks row.
DECLARE_SOA_COLUMN(VertexIndexML, vertexIndexML, uint16_t); //! Predicted vertex index in the jet, with 0 for no assigned vertex.
DECLARE_SOA_COLUMN(DoubleBScore, doubleBScore, float);      //! GNN score for exactly two open-beauty hadrons, or -1 if unavailable.
DECLARE_SOA_COLUMN(NOpenBML, nOpenBML, int8_t);             //! Argmax of the four nOpenB logits (0, 1, 2, >2), or -1 if unavailable.
enum class TrackPid : int8_t {
  Missing = -1,
  Background = 0,
  Pion = 1,
  Kaon = 2,
  Proton = 3,
  Electron = 4,
  Muon = 5,
  Other = 6
};
DECLARE_SOA_COLUMN(TrackPidML, trackPidML, int8_t); //! TrackPid in canonical order, independent of the ONNX class order.
// Raw ONNX head order. Missing predictions and unused class slots are negative infinity.
template <std::size_t N>
constexpr std::array<float, N> missingLogits()
{
  std::array<float, N> logits{};
  logits.fill(-std::numeric_limits<float>::infinity());
  return logits;
}
inline constexpr auto MissingFlavourLogits = missingLogits<3>();
inline constexpr auto MissingOpenBLogits = missingLogits<4>();
inline constexpr auto MissingTrackPidLogits = missingLogits<7>();
inline constexpr auto MissingTrackOriginLogits = missingLogits<6>();
// NOLINTBEGIN(modernize-avoid-c-arrays) -- O2 maps float[N] to a fixed-size Arrow column.
DECLARE_SOA_COLUMN(FlavourLogits, flavourLogits, float[MissingFlavourLogits.size()]);             //! b, c, light
DECLARE_SOA_COLUMN(OpenBLogits, openBLogits, float[MissingOpenBLogits.size()]);                   //! 0, 1, 2, >=3
DECLARE_SOA_COLUMN(TrackPidLogits, trackPidLogits, float[MissingTrackPidLogits.size()]);          //! Manifest track_pid_classes order
DECLARE_SOA_COLUMN(TrackOriginLogits, trackOriginLogits, float[MissingTrackOriginLogits.size()]); //! Manifest origin_names, padded at the end for five-class models
// NOLINTEND(modernize-avoid-c-arrays)
} // namespace jetgnnscore

// GnnTracks has one row per evaluated (jet, track) pair. Its jet and track indices
// identify the pair independently of the ordering in JetConstituents.
// GnnTrackIds is a positional jet extension: write one row for every jet in
// Jets order, including an empty array for jets without evaluated tracks. Store
// GnnTracks row indices (e.g. the backbone producer's lastIndex()), not JTrackIds.
#define DECLARE_JET_GNNTRACKINDEX_TABLE(_jet_type_, _input_jet_, _description_)                               \
  namespace _jet_type_##gnntrackindextable                                                                    \
  {                                                                                                           \
    DECLARE_SOA_INDEX_COLUMN(_input_jet_, jet);                                                               \
  }                                                                                                           \
  DECLARE_SOA_TABLE(_jet_type_##GnnTracks, "AOD", _description_,                                              \
                    o2::soa::Index<>,                                                                         \
                    _jet_type_##gnntrackindextable::_input_jet_##Id,                                          \
                    jetgnnindex::JTrackId,                                                                    \
                    jetgnnindex::TrackIndex);                                                                 \
  namespace _jet_type_##gnntrackindices                                                                       \
  {                                                                                                           \
    DECLARE_SOA_ARRAY_INDEX_COLUMN_FULL(_jet_type_##GnnTrack, tracksGnn, int32_t, _jet_type_##GnnTracks, ""); \
  }                                                                                                           \
  DECLARE_SOA_TABLE(_jet_type_##GnnTrackIds, "AOD", _description_ "I",                                        \
                    _jet_type_##gnntrackindices::_jet_type_##GnnTrackIds);

/*
#define DECLARE_JET_GNNEDGEINDEX_TABLE(_jet_type_, _description_)          \
  namespace _jet_type_##gnnedgeindextable                                 \
  {                                                                       \
    DECLARE_SOA_INDEX_COLUMN(_jet_type_, jet);                           \
  }                                                                      \
  DECLARE_SOA_TABLE(_jet_type_##GnnEdges, "AOD", _description_,          \
                    o2::soa::Index<>,                                   \
                    _jet_type_##gnnedgeindextable::_jet_type_##Id,      \
                    jetgnnindex::EdgeIndex,                             \
                    jetgnnindex::TrackIds<jetgnnindex::EdgeIndex>);     \
  namespace _jet_type_##gnnedgeindices                                  \
  {                                                                     \
    DECLARE_SOA_ARRAY_INDEX_COLUMN(_jet_type_##GnnEdge, edges);         \
  }                                                                     \
  DECLARE_SOA_TABLE(_jet_type_##GnnEdgeIds, "AOD", _description_ "I", \
                    _jet_type_##gnnedgeindices::_jet_type_##GnnEdgeIds);
*/

// In-jet track/edge index backbone tables (own the in-jet ordering + the back-reference to the original track)
#ifdef PWGJE_BJET_EWCS
DECLARE_JET_GNNTRACKINDEX_TABLE(ChargedJet, ChargedEventWiseSubtractedJet, "CJGNT");
DECLARE_JET_GNNTRACKINDEX_TABLE(ChargedMCDetectorLevelJet, ChargedMCDetectorLevelEventWiseSubtractedJet, "CDJGNT");
#else
DECLARE_JET_GNNTRACKINDEX_TABLE(ChargedJet, ChargedJet, "CJGNT");
DECLARE_JET_GNNTRACKINDEX_TABLE(ChargedMCDetectorLevelJet, ChargedMCDetectorLevelJet, "CDJGNT");
#endif
// DECLARE_JET_GNNEDGEINDEX_TABLE(ChargedJet, "CJGNE");
// DECLARE_JET_GNNEDGEINDEX_TABLE(ChargedMCDetectorLevelJet, "CDJGNE");

#undef DECLARE_JET_GNNTRACKINDEX_TABLE
// #undef DECLARE_JET_GNNEDGEINDEX_TABLE

// Truth labels from vertexClustering() (MC detector level only). Thin tables: join positionally with
// ChargedMCDetectorLevelJetGnnTracks / ChargedMCDetectorLevelJetGnnEdges (same producer loop, same row order).
// TrackOriginDef must have exactly one row per GnnTracks backbone row, aligned
// with GnnTrackOriginTags after GNN input selection/truncation. It is not a JTracks
// extension: a JTrack used by multiple jets has a truth row for each backbone row.
// tracksGnnIds() addresses this shared row position through a join containing
// the backbone, the origin definition and the prediction scores.
// VertexIndexDef uses the same GnnTracks row order and keeps the full-jet vertex
// labels, without renumbering after GNN track selection/truncation.
DECLARE_SOA_TABLE(ChargedMCDetectorLevelJetTrackOriginDef, "AOD", "CDJTOD", jetgnnlabel::Origin);
DECLARE_SOA_TABLE(ChargedMCDetectorLevelJetVertexIndexDef, "AOD", "CDJTVD", jetgnnlabel::VertexIndex, jetgnnlabel::ChainBeautyHadronId);
// DECLARE_SOA_TABLE(ChargedMCDetectorLevelJetEdgeDef, "AOD", "CDJEDF", jetgnnlabel::SameVertex);

// GNN track outputs in the same row order as the GnnTracks backbone.
// Full PID inference always emits the compact flag, also when writing raw logits.
DECLARE_SOA_TABLE(ChargedJetGnnTrackPidTags, "AOD", "CJTRKPID", jetgnnscore::TrackPidML);
DECLARE_SOA_TABLE(ChargedMCDetectorLevelJetGnnTrackPidTags, "AOD", "CDJTRKPID", jetgnnscore::TrackPidML);
DECLARE_SOA_TABLE(ChargedJetTrackPidLogits, "AOD", "CJTRKPIDLOG", jetgnnscore::TrackPidLogits);
DECLARE_SOA_TABLE(ChargedMCDetectorLevelJetTrackPidLogits, "AOD", "CDJTRKPIDLOG", jetgnnscore::TrackPidLogits);
DECLARE_SOA_TABLE(ChargedJetGnnTrackOriginTags, "AOD", "CJTRKT", jetgnnscore::TrackScoreML, jetgnnscore::VertexIndexML);
DECLARE_SOA_TABLE(ChargedMCDetectorLevelJetGnnTrackOriginTags, "AOD", "CDJTRKT", jetgnnscore::TrackScoreML, jetgnnscore::VertexIndexML);

// Full-inference predictions in the same row order as the corresponding jet tables.
DECLARE_SOA_TABLE(ChargedJetDoubleBTags, "AOD", "CJDBTAG", jetgnnscore::DoubleBScore);
DECLARE_SOA_TABLE(ChargedMCDetectorLevelJetDoubleBTags, "AOD", "CDJDBTAG", jetgnnscore::DoubleBScore);
DECLARE_SOA_TABLE(ChargedJetOpenBTags, "AOD", "CJOBTAG", jetgnnscore::NOpenBML);
DECLARE_SOA_TABLE(ChargedMCDetectorLevelJetOpenBTags, "AOD", "CDJOBTAG", jetgnnscore::NOpenBML);

// Optional positional extensions for raw inference. The track extension carries
// the same vertex assignment as the legacy track-Db extension.
DECLARE_SOA_TABLE(ChargedJetFlavourLogits, "AOD", "CJFLLOGIT", jetgnnscore::FlavourLogits);
DECLARE_SOA_TABLE(ChargedMCDetectorLevelJetFlavourLogits, "AOD", "CDJFLLOGIT", jetgnnscore::FlavourLogits);
DECLARE_SOA_TABLE(ChargedJetOpenBLogits, "AOD", "CJOBLOGIT", jetgnnscore::OpenBLogits);
DECLARE_SOA_TABLE(ChargedMCDetectorLevelJetOpenBLogits, "AOD", "CDJOBLOGIT", jetgnnscore::OpenBLogits);
DECLARE_SOA_TABLE(ChargedJetTrackOriginLogits, "AOD", "CJTRKLOGIT", jetgnnscore::TrackOriginLogits, jetgnnscore::VertexIndexML);
DECLARE_SOA_TABLE(ChargedMCDetectorLevelJetTrackOriginLogits, "AOD", "CDJTRKLOGIT", jetgnnscore::TrackOriginLogits, jetgnnscore::VertexIndexML);

namespace jetdecaychain
{
#ifdef PWGJE_BJET_EWCS
DECLARE_SOA_INDEX_COLUMN(ChargedEventWiseSubtractedJet, jet);
DECLARE_SOA_INDEX_COLUMN(ChargedMCDetectorLevelEventWiseSubtractedJet, mcdJet);
using ChargedJetId = ChargedEventWiseSubtractedJetId;
using ChargedMCDetectorLevelJetId = ChargedMCDetectorLevelEventWiseSubtractedJetId;
#else
DECLARE_SOA_INDEX_COLUMN(ChargedJet, jet);
DECLARE_SOA_INDEX_COLUMN(ChargedMCDetectorLevelJet, mcdJet);
#endif
DECLARE_SOA_ARRAY_INDEX_COLUMN_FULL(ChargedJetGnnTrack, tracksGnn, int32_t, ChargedJetGnnTracks, "");
DECLARE_SOA_ARRAY_INDEX_COLUMN_FULL(ChargedMCDetectorLevelJetGnnTrack, tracksGnn, int32_t, ChargedMCDetectorLevelJetGnnTracks, "");
DECLARE_SOA_COLUMN(ClusterId, clusterId, uint16_t);       //! Positive jet-local ID from vertexIndexML or vertexIndex.
DECLARE_SOA_COLUMN(SharedTracks, sharedTracks, uint16_t); //! GNN nodes shared by the matched clusters.
DECLARE_SOA_COLUMN(MatchIoU, matchIoU, float);            //! Track intersection over union. Zero for unmatched clusters.
} // namespace jetdecaychain

// Sparse cluster tables. Both prediction and truth momentum sum the selected
// detector-level tracks with the charged-pion mass hypothesis.
DECLARE_SOA_TABLE(ChargedJetDecayChainClusters, "AOD", "CJDCRECO",
                  o2::soa::Index<>, jetdecaychain::ChargedJetId, jetdecaychain::ClusterId, jetdecaychain::ChargedJetGnnTrackIds,
                  secondary_vertex_params::Px, secondary_vertex_params::Py, secondary_vertex_params::Pz, secondary_vertex_params::E, secondary_vertex_params::M);
DECLARE_SOA_TABLE(ChargedMCDetectorLevelJetTruthDecayClusters, "AOD", "CDJDCTRUTH",
                  o2::soa::Index<>, jetdecaychain::ChargedMCDetectorLevelJetId, jetdecaychain::ClusterId, jetdecaychain::ChargedMCDetectorLevelJetGnnTrackIds,
                  secondary_vertex_params::Px, secondary_vertex_params::Py, secondary_vertex_params::Pz, secondary_vertex_params::E, secondary_vertex_params::M, jetgnnlabel::ChainBeautyHadronId);

namespace jetdecaychain
{
DECLARE_SOA_INDEX_COLUMN_FULL(TruthDecayCluster, truthDecayCluster, int32_t, ChargedMCDetectorLevelJetTruthDecayClusters, ""); //! -1 for unmatched reconstructed clusters.
} // namespace jetdecaychain

DECLARE_SOA_TABLE(ChargedMCDetectorLevelJetDecayChainClusters, "AOD", "CDJDCRECO",
                  o2::soa::Index<>, jetdecaychain::ChargedMCDetectorLevelJetId, jetdecaychain::ClusterId, jetdecaychain::ChargedMCDetectorLevelJetGnnTrackIds,
                  secondary_vertex_params::Px, secondary_vertex_params::Py, secondary_vertex_params::Pz, secondary_vertex_params::E, secondary_vertex_params::M,
                  jetdecaychain::TruthDecayClusterId, jetdecaychain::SharedTracks, jetdecaychain::MatchIoU, jetgnnlabel::ChainBeautyHadronId);

// GNN ScoreML outputs, edge level, data and MC detector level. Thin tables: join positionally with
// ChargedJetGnnEdges / ChargedMCDetectorLevelJetGnnEdges.
// DECLARE_SOA_TABLE(ChargedJetGnnEdgeTags, "AOD", "CJEDGT", jettagging::ScoreML);
// DECLARE_SOA_TABLE(ChargedMCDetectorLevelJetGnnEdgeTags, "AOD", "CDJEDGT", jettagging::ScoreML);

} // namespace o2::aod

namespace o2::soa
{
DECLARE_EQUIVALENT_FOR_INDEX(aod::JTracks, aod::BJetEwcsTracks);
} // namespace o2::soa

#endif // PWGJE_DATAMODEL_JETTAGGING_H_
