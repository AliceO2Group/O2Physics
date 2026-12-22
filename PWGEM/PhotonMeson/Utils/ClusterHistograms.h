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

/// \file ClusterHistograms.h
/// \brief Header file for histograms used in EMC cluster QA
/// \author N. Strangmann, nicolas.strangmann@cern.ch

#ifndef PWGEM_PHOTONMESON_UTILS_CLUSTERHISTOGRAMS_H_
#define PWGEM_PHOTONMESON_UTILS_CLUSTERHISTOGRAMS_H_

#include "PWGEM/PhotonMeson/Core/EMCPhotonCut.h"

#include <CommonConstants/MathConstants.h>
#include <Framework/Concepts.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>

#include <TH2.h>

#include <array>
#include <cstddef>
#include <string_view>

namespace o2::aod::pwgem::photonmeson::utils::clusterhistogram
{
/// \brief add the EMC cluster QA histograms to the registry (Cluster/before/ and Cluster/after/)
/// \param fRegistry histogram registry
/// \param do2DQA if true, cluster properties and track matching quantities are stored as a function of the cluster energy
/// \param thAxisEnergy cluster energy axis used for all cluster energy dependent histograms
/// \param thAxisMomentum track pT axis used for all track pT dependent histograms
inline void addClusterHistograms(o2::framework::HistogramRegistry* fRegistry, bool do2DQA,
                                 o2::framework::AxisSpec const& thAxisEnergy = {500, 0., 50., "#it{E}_{cluster} (GeV)"},
                                 o2::framework::AxisSpec const& thAxisMomentum = {250, 0., 25., "#it{p}_{T,track} (GeV/#it{c})"})
{
  const o2::framework::AxisSpec thAxisDEta{200, -0.1, 0.1, "#Delta#eta"};
  const o2::framework::AxisSpec thAxisDPhi{200, -0.1, 0.1, "#Delta#varphi (rad)"};
  const o2::framework::AxisSpec thAxisEta{320, -0.8, 0.8, "#eta"};
  const o2::framework::AxisSpec thAxisPhi{500, 0, o2::constants::math::TwoPI, "#varphi (rad)"};
  const o2::framework::AxisSpec thAxisNCell{51, -0.5, 50.5, "#it{N}_{cells}"};
  const o2::framework::AxisSpec thAxisM02{200, 0, 2, "#it{M}_{02} (cm)"};
  const o2::framework::AxisSpec thAxisTime{300, -150, 150, "#it{t}_{cls} (ns)"};
  const o2::framework::AxisSpec thAxisEOverP{200, 0., 5., "#it{E}_{cluster}/#it{p}_{track} (#it{c})"};
  const o2::framework::AxisSpec thAxisNTracks{20, -0.5, 19.5, "#it{N}_{tracks}"};

  fRegistry->add("Cluster/before/hE", "E_{cluster};#it{E}_{cluster} (GeV);#it{N}_{cluster}", o2::framework::HistType::kTH1D, {thAxisEnergy}, true);
  fRegistry->add("Cluster/before/hPt", "Transverse momenta of clusters;#it{p}_{T} (GeV/c);#it{N}_{cluster}", o2::framework::HistType::kTH1D, {{500, 0.0f, 50}}, true);
  fRegistry->add("Cluster/before/hNgamma", "Number of #gamma candidates per collision;#it{N}_{#gamma} per collision;#it{N}_{collisions}", o2::framework::HistType::kTH1D, {{1001, -0.5f, 1000.5f}}, true);
  fRegistry->add("Cluster/before/hEtaPhi", "#eta vs #varphi;#eta;#varphi (rad.)", o2::framework::HistType::kTH2D, {thAxisEta, thAxisPhi}, true);
  // number of matched tracks per cluster: all tracks stored in the derived data and tracks that fulfill the track matching criteria of the EMCPhotonCut
  fRegistry->add("Cluster/before/hNTracks", "Number of matched tracks in derived data;#it{N}_{tracks};#it{E}_{cluster} (GeV)", o2::framework::HistType::kTH2D, {thAxisNTracks, thAxisEnergy}, true);
  fRegistry->add("Cluster/before/hNTracksMatched", "Number of tracks passing the TM criteria;#it{N}_{tracks};#it{E}_{cluster} (GeV)", o2::framework::HistType::kTH2D, {thAxisNTracks, thAxisEnergy}, true);
  fRegistry->add("Cluster/before/hNSecTracks", "Number of matched secondary tracks in derived data;#it{N}_{tracks};#it{E}_{cluster} (GeV)", o2::framework::HistType::kTH2D, {thAxisNTracks, thAxisEnergy}, true);
  fRegistry->add("Cluster/before/hNSecTracksMatched", "Number of secondary tracks passing the secondary TM criteria;#it{N}_{tracks};#it{E}_{cluster} (GeV)", o2::framework::HistType::kTH2D, {thAxisNTracks, thAxisEnergy}, true);
  fRegistry->add("Cluster/before/hTrackdEtadPhi", "d#eta vs. d#varphi of matched tracks;d#eta;d#varphi (rad.)", o2::framework::HistType::kTH2D, {thAxisDEta, thAxisDPhi}, true);
  fRegistry->add("Cluster/before/hTrackdEtaPt", "d#eta vs. track pT of matched tracks;d#eta;#it{p}_{T,track} (GeV/#it{c})", o2::framework::HistType::kTH2D, {thAxisDEta, thAxisMomentum}, true);
  fRegistry->add("Cluster/before/hTrackdPhiPt", "d#varphi vs. track pT of matched tracks;d#varphi (rad.);#it{p}_{T,track} (GeV/#it{c})", o2::framework::HistType::kTH2D, {thAxisDPhi, thAxisMomentum}, true);
  fRegistry->add("Cluster/before/hSecTrackdEtadPhi", "d#eta vs. d#varphi of matched secondary tracks;d#eta;d#varphi (rad.)", o2::framework::HistType::kTH2D, {thAxisDEta, thAxisDPhi}, true);
  fRegistry->add("Cluster/before/hSecTrackdEtaPt", "d#eta vs. track pT of matched secondary tracks;d#eta;#it{p}_{T,track} (GeV/#it{c})", o2::framework::HistType::kTH2D, {thAxisDEta, thAxisMomentum}, true);
  fRegistry->add("Cluster/before/hSecTrackdPhiPt", "d#varphi vs. track pT of matched secondary tracks;d#varphi (rad.);#it{p}_{T,track} (GeV/#it{c})", o2::framework::HistType::kTH2D, {thAxisDPhi, thAxisMomentum}, true);

  if (do2DQA) { // Check if 2D QA histograms were selected in em-qc task
    fRegistry->add("Cluster/before/hNCell", "#it{N}_{cells};#it{N}_{cells};#it{E}_{cluster} (GeV)", o2::framework::HistType::kTH2D, {thAxisNCell, thAxisEnergy}, true);
    fRegistry->add("Cluster/before/hM02", "Long ellipse axis;#it{M}_{02} (cm);#it{E}_{cluster} (GeV)", o2::framework::HistType::kTH2D, {thAxisM02, thAxisEnergy}, true);
    fRegistry->add("Cluster/before/hTime", "Cluster time;#it{t}_{cls} (ns);#it{E}_{cluster} (GeV)", o2::framework::HistType::kTH2D, {thAxisTime, thAxisEnergy}, true);
    fRegistry->add("Cluster/before/hTrackdEta", "d#eta vs. E of matched tracks;d#eta;#it{E}_{cluster} (GeV)", o2::framework::HistType::kTH2D, {thAxisDEta, thAxisEnergy}, true);
    fRegistry->add("Cluster/before/hTrackdPhi", "d#varphi vs. E of matched tracks;d#varphi (rad.);#it{E}_{cluster} (GeV)", o2::framework::HistType::kTH2D, {thAxisDPhi, thAxisEnergy}, true);
    fRegistry->add("Cluster/before/hTrackEOverP", "Energy of cluster divided by momentum of matched tracks;#it{E}_{cluster}/#it{p}_{track} (#it{c});#it{E}_{cluster} (GeV)", o2::framework::HistType::kTH2D, {thAxisEOverP, thAxisEnergy}, true);
    fRegistry->add("Cluster/before/hTrackEOverPPt", "Energy of cluster divided by momentum of matched tracks vs. track pT;#it{E}_{cluster}/#it{p}_{track} (#it{c});#it{p}_{T,track} (GeV/#it{c})", o2::framework::HistType::kTH2D, {thAxisEOverP, thAxisMomentum}, true);
    fRegistry->add("Cluster/before/hSecTrackdEta", "d#eta vs. E of matched secondary tracks;d#eta;#it{E}_{cluster} (GeV)", o2::framework::HistType::kTH2D, {thAxisDEta, thAxisEnergy}, true);
    fRegistry->add("Cluster/before/hSecTrackdPhi", "d#varphi vs. E of matched secondary tracks;d#varphi (rad.);#it{E}_{cluster} (GeV)", o2::framework::HistType::kTH2D, {thAxisDPhi, thAxisEnergy}, true);
    fRegistry->add("Cluster/before/hSecTrackEOverP", "Energy of cluster divided by momentum of matched secondary tracks;#it{E}_{cluster}/#it{p}_{track} (#it{c});#it{E}_{cluster} (GeV)", o2::framework::HistType::kTH2D, {thAxisEOverP, thAxisEnergy}, true);
    fRegistry->add("Cluster/before/hSecTrackEOverPPt", "Energy of cluster divided by momentum of matched secondary tracks vs. track pT;#it{E}_{cluster}/#it{p}_{track} (#it{c});#it{p}_{T,track} (GeV/#it{c})", o2::framework::HistType::kTH2D, {thAxisEOverP, thAxisMomentum}, true);
  } else {
    fRegistry->add("Cluster/before/hNCell", "#it{N}_{cells};#it{N}_{cells};#it{N}_{cluster}", o2::framework::HistType::kTH1D, {thAxisNCell}, true);
    fRegistry->add("Cluster/before/hM02", "Long ellipse axis;#it{M}_{02} (cm);#it{N}_{cluster}", o2::framework::HistType::kTH1D, {{400, 0, 2}}, true);
    fRegistry->add("Cluster/before/hTime", "Cluster time;#it{t}_{cls} (ns);#it{N}_{cluster}", o2::framework::HistType::kTH1D, {{600, -150, 150}}, true);
    fRegistry->add("Cluster/before/hTrackEOverP", "Energy of cluster divided by momentum of matched tracks;#it{E}_{cluster}/#it{p}_{track} (#it{c})", o2::framework::HistType::kTH1D, {thAxisEOverP}, true);
    fRegistry->add("Cluster/before/hSecTrackEOverP", "Energy of cluster divided by momentum of matched secondary tracks;#it{E}_{cluster}/#it{p}_{track} (#it{c})", o2::framework::HistType::kTH1D, {thAxisEOverP}, true);
  }

  auto hClusterQualityCuts = fRegistry->add<TH2>("Cluster/hClusterQualityCuts", "Energy at which clusters are removed by a given cut;;#it{E} (GeV)", o2::framework::HistType::kTH2D, {{static_cast<int>(EMCPhotonCut::EMCPhotonCuts::kNCuts) + 2, -0.5, static_cast<double>(EMCPhotonCut::EMCPhotonCuts::kNCuts) + 1.5}, {500, 0, 50}}, true);
  hClusterQualityCuts->GetXaxis()->SetBinLabel(1, "In");
  hClusterQualityCuts->GetXaxis()->SetBinLabel(2, "Definition");
  hClusterQualityCuts->GetXaxis()->SetBinLabel(3, "Energy");
  hClusterQualityCuts->GetXaxis()->SetBinLabel(4, "NCell");
  hClusterQualityCuts->GetXaxis()->SetBinLabel(5, "M02");
  hClusterQualityCuts->GetXaxis()->SetBinLabel(6, "Timing");
  hClusterQualityCuts->GetXaxis()->SetBinLabel(7, "TM");
  hClusterQualityCuts->GetXaxis()->SetBinLabel(8, "Sec. TM");
  hClusterQualityCuts->GetXaxis()->SetBinLabel(9, "Exotic");
  hClusterQualityCuts->GetXaxis()->SetBinLabel(10, "Out");

  fRegistry->addClone("Cluster/before/", "Cluster/after/");
}

inline void fillTrackQA1D(
  o2::framework::HistogramRegistry* reg,
  const auto& histbase,
  float e, float p, float w)
{
  reg->fill(histbase + HIST("hTrackEOverP"), e / p, w);
}

inline void fillTrackQA2D(
  o2::framework::HistogramRegistry* reg,
  const auto& histbase,
  float e, float dEta, float dPhi, float p, float pt, float w)
{
  reg->fill(histbase + HIST("hTrackdEtadPhi"), dEta, dPhi, w);
  reg->fill(histbase + HIST("hTrackEOverP"), e / p, e, w);
  reg->fill(histbase + HIST("hTrackEOverPPt"), e / p, pt, w);
  reg->fill(histbase + HIST("hTrackdEta"), dEta, e, w);
  reg->fill(histbase + HIST("hTrackdPhi"), dPhi, e, w);
  reg->fill(histbase + HIST("hTrackdEtaPt"), dEta, pt, w);
  reg->fill(histbase + HIST("hTrackdPhiPt"), dPhi, pt, w);
}

/// \brief fill the EMC cluster QA histograms
/// \param fRegistry histogram registry
/// \param cluster cluster to be filled
/// \param do2DQA flag that was used when adding the histograms
/// \param weight weight of the event
/// \param primTracks matched primary tracks of this cluster (optional)
/// \param secTracks matched secondary tracks of this cluster (optional)
/// \param emcCut EMCPhotonCut used to count how many of the matched tracks fulfill the (secondary) track matching criteria (optional)
template <const int cls_id, o2::soa::is_iterator TCluster, is_optional_table TMatchedTracks = std::nullptr_t, is_optional_table TMatchedSecondaries = std::nullptr_t>
inline void fillClusterHistograms(o2::framework::HistogramRegistry* fRegistry, TCluster cluster, bool do2DQA, float weight = 1.f, TMatchedTracks const& primTracks = nullptr, TMatchedSecondaries const& secTracks = nullptr, EMCPhotonCut const* emcCut = nullptr)
{
  const auto e = cluster.e();
  const auto eta = cluster.eta();
  const auto phi = cluster.phi();

  static constexpr std::array<std::string_view, 2> ClusterTypes = {"Cluster/before/", "Cluster/after/"};

  if constexpr (HasTrackMatching<TCluster>) {
    // primary matched tracks are stored directly inside cluster
    int nMatched = 0;
    for (size_t iTrack = 0; iTrack < cluster.deltaEta().size(); ++iTrack) {
      const float dEta = cluster.deltaEta()[iTrack];
      const float dPhi = cluster.deltaPhi()[iTrack];
      const float p = cluster.trackp()[iTrack];
      const float pt = cluster.trackpt()[iTrack];

      if (do2DQA) {
        fillTrackQA2D(fRegistry, HIST(ClusterTypes[cls_id]), e, dEta, dPhi, p, pt, weight);
      } else {
        fillTrackQA1D(fRegistry, HIST(ClusterTypes[cls_id]), e, p, weight);
      }
      if (emcCut != nullptr && emcCut->IsPrimaryTrackMatched(e, dEta, dPhi, pt, p)) {
        ++nMatched;
      }
    }
    fRegistry->fill(HIST(ClusterTypes[cls_id]) + HIST("hNTracks"), cluster.deltaEta().size(), e, weight);
    if (emcCut != nullptr) {
      fRegistry->fill(HIST(ClusterTypes[cls_id]) + HIST("hNTracksMatched"), nMatched, e, weight);
    }
  } else if constexpr (HasPrimaries<TMatchedTracks> && IsFullTrackContainer<TMatchedTracks>) {
    // primary matched tracks are stored as their own table
    int nMatched = 0;
    for (const auto& primTrack : primTracks) {
      const auto dEta = primTrack.deltaEta();
      const auto dPhi = primTrack.deltaPhi();
      const auto trackP = primTrack.trackP();
      const auto trackPt = primTrack.trackPt();
      if (do2DQA) {
        fillTrackQA2D(fRegistry, HIST(ClusterTypes[cls_id]), e, dEta, dPhi, trackP, trackPt, weight);
      } else {
        fillTrackQA1D(fRegistry, HIST(ClusterTypes[cls_id]), e, trackP, weight);
      }
      if (emcCut != nullptr && emcCut->IsPrimaryTrackMatched(e, dEta, dPhi, trackPt, trackP)) {
        ++nMatched;
      }
    }
    fRegistry->fill(HIST(ClusterTypes[cls_id]) + HIST("hNTracks"), primTracks.size(), e, weight);
    if (emcCut != nullptr) {
      fRegistry->fill(HIST(ClusterTypes[cls_id]) + HIST("hNTracksMatched"), nMatched, e, weight);
    }
  }

  if constexpr (HasSecondaries<TMatchedSecondaries> && IsFullTrackContainer<TMatchedSecondaries>) {
    // secondary matched tracks are stored as their own table
    int nMatched = 0;
    for (const auto& secTrack : secTracks) {
      const auto dEta = secTrack.deltaEta();
      const auto dPhi = secTrack.deltaPhi();
      const auto trackP = secTrack.trackP();
      const auto trackPt = secTrack.trackPt();
      if (do2DQA) {
        fRegistry->fill(HIST(ClusterTypes[cls_id]) + HIST("hSecTrackdEtadPhi"), dEta, dPhi, weight);
        fRegistry->fill(HIST(ClusterTypes[cls_id]) + HIST("hSecTrackEOverP"), e / trackP, e, weight);
        fRegistry->fill(HIST(ClusterTypes[cls_id]) + HIST("hSecTrackEOverPPt"), e / trackP, trackPt, weight);
        fRegistry->fill(HIST(ClusterTypes[cls_id]) + HIST("hSecTrackdEta"), dEta, e, weight);
        fRegistry->fill(HIST(ClusterTypes[cls_id]) + HIST("hSecTrackdPhi"), dPhi, e, weight);
        fRegistry->fill(HIST(ClusterTypes[cls_id]) + HIST("hSecTrackdEtaPt"), dEta, trackPt, weight);
        fRegistry->fill(HIST(ClusterTypes[cls_id]) + HIST("hSecTrackdPhiPt"), dPhi, trackPt, weight);
      } else {
        fRegistry->fill(HIST(ClusterTypes[cls_id]) + HIST("hSecTrackEOverP"), e / trackP, weight);
      }
      if (emcCut != nullptr && emcCut->IsSecondaryTrackMatched(dEta, dPhi, trackPt)) {
        ++nMatched;
      }
    }
    fRegistry->fill(HIST(ClusterTypes[cls_id]) + HIST("hNSecTracks"), secTracks.size(), e, weight);
    if (emcCut != nullptr) {
      fRegistry->fill(HIST(ClusterTypes[cls_id]) + HIST("hNSecTracksMatched"), nMatched, e, weight);
    }
  }

  fRegistry->fill(HIST(ClusterTypes[cls_id]) + HIST("hE"), e, weight);
  fRegistry->fill(HIST(ClusterTypes[cls_id]) + HIST("hPt"), cluster.pt(), weight);
  fRegistry->fill(HIST(ClusterTypes[cls_id]) + HIST("hEtaPhi"), eta, phi, weight);

  if (do2DQA) {
    fRegistry->fill(HIST(ClusterTypes[cls_id]) + HIST("hNCell"), cluster.nCells(), e, weight);
    fRegistry->fill(HIST(ClusterTypes[cls_id]) + HIST("hM02"), cluster.m02(), e, weight);
    fRegistry->fill(HIST(ClusterTypes[cls_id]) + HIST("hTime"), cluster.time(), e, weight);
  } else {
    fRegistry->fill(HIST(ClusterTypes[cls_id]) + HIST("hNCell"), cluster.nCells(), weight);
    fRegistry->fill(HIST(ClusterTypes[cls_id]) + HIST("hM02"), cluster.m02(), weight);
    fRegistry->fill(HIST(ClusterTypes[cls_id]) + HIST("hTime"), cluster.time(), weight);
  }
}

} // namespace o2::aod::pwgem::photonmeson::utils::clusterhistogram

#endif // PWGEM_PHOTONMESON_UTILS_CLUSTERHISTOGRAMS_H_
