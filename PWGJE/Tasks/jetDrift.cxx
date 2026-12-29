// Copyright 2019-2026 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file jetDrift.cxx
/// \brief Jet drift (event-plane dependent jet-hadron correlation) analysis task using O2Physics framework
/// \author Seokhwan

#include "PWGJE/Core/JetDerivedDataUtilities.h"
#include "PWGJE/DataModel/Jet.h"
#include "PWGJE/DataModel/JetSubtraction.h"

#include "Common/Core/EventPlaneHelper.h"
#include "Common/DataModel/Qvectors.h"

#include <CommonConstants/MathConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/runDataProcessing.h>

#include <TH1.h>
#include <TMath.h>
#include <TRandom3.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <deque>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

namespace
{
struct TrackInfo {
  float eta;
  float phi;
  float pt;
};

struct BufferedEvent {
  std::array<std::vector<TrackInfo>, 2> particles; // Binned by associate pt
  double psiEP = 0.0;
};

inline float DeltaPhi_mpi2_3pi2(float phi_trig, float phi_assoc)
{
  float dphi = phi_trig - phi_assoc;
  while (dphi > TMath::Pi()) {
    dphi -= 2.0f * TMath::Pi();
  }
  while (dphi <= -TMath::Pi()) {
    dphi += 2.0f * TMath::Pi();
  }
  if (dphi < -TMath::Pi() / 2.0f) {
    dphi += 2.0f * TMath::Pi();
  }
  return dphi;
}

inline int JetPhiRegion(float phi, float psiEP)
{
  float dphi = phi - psiEP;
  while (dphi < -TMath::Pi() / 6.0) {
    dphi += 2.0 * TMath::Pi();
  }
  while (dphi >= 11.0 * TMath::Pi() / 6.0) {
    dphi -= 2.0 * TMath::Pi();
  }

  if (dphi >= -TMath::Pi() / 6.0 && dphi < TMath::Pi() / 6.0) {
    return 0;
  }
  if (dphi >= TMath::Pi() / 6.0 && dphi < TMath::Pi() / 3.0) {
    return 1;
  }
  if (dphi >= TMath::Pi() / 3.0 && dphi < 2.0 * TMath::Pi() / 3.0) {
    return 2;
  }
  if (dphi >= 2.0 * TMath::Pi() / 3.0 && dphi < 5.0 * TMath::Pi() / 6.0) {
    return 3;
  }
  if (dphi >= 5.0 * TMath::Pi() / 6.0 && dphi < 7.0 * TMath::Pi() / 6.0) {
    return 4;
  }
  if (dphi >= 7.0 * TMath::Pi() / 6.0 && dphi < 4.0 * TMath::Pi() / 3.0) {
    return 5;
  }
  if (dphi >= 4.0 * TMath::Pi() / 3.0 && dphi < 5.0 * TMath::Pi() / 3.0) {
    return 6;
  }
  if (dphi >= 5.0 * TMath::Pi() / 3.0 && dphi < 11.0 * TMath::Pi() / 6.0) {
    return 7;
  }
  return -1;
}
} // namespace

struct jetDrift {
  EventPlaneHelper helperEP;
  HistogramRegistry registry{"registry", {// Region 0: Phi0
                                          {"PhiRegion_Phi0/hS_r0_a0", "Signal;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_Phi0/hS_r0_a1", "Signal;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_Phi0/hM_v2_r0_a0", "Mixed Background;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_Phi0/hM_v2_r0_a1", "Mixed Background;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},

                                          // Region 1: PhiPi4
                                          {"PhiRegion_PhiPi4/hS_r1_a0", "Signal;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_PhiPi4/hS_r1_a1", "Signal;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_PhiPi4/hM_v2_r1_a0", "Mixed Background;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_PhiPi4/hM_v2_r1_a1", "Mixed Background;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},

                                          // Region 2: PhiPi2
                                          {"PhiRegion_PhiPi2/hS_r2_a0", "Signal;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_PhiPi2/hS_r2_a1", "Signal;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_PhiPi2/hM_v2_r2_a0", "Mixed Background;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_PhiPi2/hM_v2_r2_a1", "Mixed Background;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},

                                          // Region 3: Phi3Pi4
                                          {"PhiRegion_Phi3Pi4/hS_r3_a0", "Signal;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_Phi3Pi4/hS_r3_a1", "Signal;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_Phi3Pi4/hM_v2_r3_a0", "Mixed Background;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_Phi3Pi4/hM_v2_r3_a1", "Mixed Background;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},

                                          // Region 4: PhiPi
                                          {"PhiRegion_PhiPi/hS_r4_a0", "Signal;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_PhiPi/hS_r4_a1", "Signal;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_PhiPi/hM_v2_r4_a0", "Mixed Background;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_PhiPi/hM_v2_r4_a1", "Mixed Background;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},

                                          // Region 5: Phi5Pi4
                                          {"PhiRegion_Phi5Pi4/hS_r5_a0", "Signal;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_Phi5Pi4/hS_r5_a1", "Signal;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_Phi5Pi4/hM_v2_r5_a0", "Mixed Background;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_Phi5Pi4/hM_v2_r5_a1", "Mixed Background;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},

                                          // Region 6: Phi3Pi2
                                          {"PhiRegion_Phi3Pi2/hS_r6_a0", "Signal;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_Phi3Pi2/hS_r6_a1", "Signal;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_Phi3Pi2/hM_v2_r6_a0", "Mixed Background;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_Phi3Pi2/hM_v2_r6_a1", "Mixed Background;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},

                                          // Region 7: Phi7Pi4
                                          {"PhiRegion_Phi7Pi4/hS_r7_a0", "Signal;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_Phi7Pi4/hS_r7_a1", "Signal;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_Phi7Pi4/hM_v2_r7_a0", "Mixed Background;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"PhiRegion_Phi7Pi4/hM_v2_r7_a1", "Mixed Background;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},

                                          // Register global backgrounds
                                          {"InclusiveBackground/hB_global_a0", "Global Flat Background;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},
                                          {"InclusiveBackground/hB_global_a1", "Global Flat Background;#Delta#eta;#Delta#phi", {HistType::kTH2D, {{100, -0.5, 0.5}, {100, -0.5, 0.5}}}},

                                          // Register normalization tracking histograms
                                          {"hTrigW", "Trigger weight sum per region;region;weight", {HistType::kTH1F, {{8, -0.5, 7.5}}}},

                                          // 1. Event QA histograms
                                          {"QA/h_event_status", "Event cutflow;event status;entries", {HistType::kTH1F, {{5, 0.0, 5.0}}}},
                                          {"QA/h_collisions", "Centrality;centrality (%);entries", {HistType::kTH1F, {{100, 0.0, 100.0}}}},
                                          {"QA/h_z_vertex", "Z-vertex distribution (before cut);z_{vtx} (cm);entries", {HistType::kTH1F, {{200, -20.0, 20.0}}}},
                                          {"QA/h_z_vertex_sel", "Z-vertex distribution (after cuts);z_{vtx} (cm);entries", {HistType::kTH1F, {{200, -20.0, 20.0}}}},
                                          {"QA/h_occupancy_before", "Track occupancy (before cut);occupancy;entries", {HistType::kTH1F, {{150, 0.0, 15000.0}}}},
                                          {"QA/h_occupancy_after", "Track occupancy (after cut);occupancy;entries", {HistType::kTH1F, {{150, 0.0, 15000.0}}}},
                                          {"QA/h2_centrality_occupancy", "Centrality vs occupancy;centrality (%);occupancy", {HistType::kTH2F, {{100, 0.0, 100.0}, {100, 0.0, 10000.0}}}},
                                          {"QA/h_multiplicity", "Track multiplicity;N_{tracks};entries", {HistType::kTH1F, {{500, 0.0, 2000.0}}}},

                                          // 2. Track QA histograms
                                          {"QA/h_track_pt", "track pT;#it{p}_{T,track} (GeV/#it{c});entries", {HistType::kTH1F, {{2000, 0.0, 200.0}}}},
                                          {"QA/h_track_eta", "track #eta;#eta_{track};entries", {HistType::kTH1F, {{1000, -1.0, 1.0}}}},
                                          {"QA/h_track_phi", "track #varphi;#varphi_{track};entries", {HistType::kTH1F, {{800, -1.0, 7.0}}}},
                                          {"QA/h2_track_eta_phi", "track #eta vs #varphi;#eta_{track};#varphi_{track}", {HistType::kTH2F, {{100, -1.0, 1.0}, {120, 0.0, o2::constants::math::TwoPI}}}},
                                          {"QA/h2_track_pt_phi", "track pT vs #varphi;#it{p}_{T,track} (GeV/#it{c});#varphi_{track}", {HistType::kTH2F, {{200, 0.0, 100.0}, {120, 0.0, o2::constants::math::TwoPI}}}},

                                          // 3. Event Plane & Q-vector QA histograms (from jetChargedV2)
                                          {"QA/h_q2_mag", "Q_{2} vector magnitude;|Q_{2}|;entries", {HistType::kTH1F, {{150, 0.0, 3.0}}}},
                                          {"QA/h2_qvec_uncor", "Q_{2} Uncorrected;Q_{2,x};Q_{2,y}", {HistType::kTH2F, {{100, -1.0, 1.0}, {100, -1.0, 1.0}}}},
                                          {"QA/h2_qvec_rectr", "Q_{2} Recentered;Q_{2,x};Q_{2,y}", {HistType::kTH2F, {{100, -1.0, 1.0}, {100, -1.0, 1.0}}}},
                                          {"QA/h2_qvec_twist", "Q_{2} Twisted;Q_{2,x};Q_{2,y}", {HistType::kTH2F, {{100, -1.0, 1.0}, {100, -1.0, 1.0}}}},
                                          {"QA/h2_qvec_final", "Q_{2} Final (Rescaled);Q_{2,x};Q_{2,y}", {HistType::kTH2F, {{100, -3.0, 3.0}, {100, -3.0, 3.0}}}},
                                          {"QA/h_ep2_uncor", "#Psi_{EP,2} Uncorrected;#Psi_{EP,2};entries", {HistType::kTH1F, {{180, -o2::constants::math::PIHalf, o2::constants::math::PIHalf}}}},
                                          {"QA/h_ep2_rectr", "#Psi_{EP,2} Recentered;#Psi_{EP,2};entries", {HistType::kTH1F, {{180, -o2::constants::math::PIHalf, o2::constants::math::PIHalf}}}},
                                          {"QA/h_ep2_twist", "#Psi_{EP,2} Twisted;#Psi_{EP,2};entries", {HistType::kTH1F, {{180, -o2::constants::math::PIHalf, o2::constants::math::PIHalf}}}},
                                          {"QA/h_ep2_final", "#Psi_{EP,2} Final;#Psi_{EP,2};entries", {HistType::kTH1F, {{180, -o2::constants::math::PIHalf, o2::constants::math::PIHalf}}}},
                                          {"QA/h2_ep2_res_sig_refA", "3-subevent resolution (FT0C vs TPCpos);cos[2(#Psi_{FT0C}-#Psi_{TPC+})];centrality (%)", {HistType::kTH2F, {{200, -1.0, 1.0}, {100, 0.0, 100.0}}}},
                                          {"QA/h2_ep2_res_sig_refB", "3-subevent resolution (FT0C vs TPCneg);cos[2(#Psi_{FT0C}-#Psi_{TPC-})];centrality (%)", {HistType::kTH2F, {{200, -1.0, 1.0}, {100, 0.0, 100.0}}}},
                                          {"QA/h2_ep2_res_refA_refB", "3-subevent resolution (TPCpos vs TPCneg);cos[2(#Psi_{TPC+}-#Psi_{TPC-})];centrality (%)", {HistType::kTH2F, {{200, -1.0, 1.0}, {100, 0.0, 100.0}}}},
                                          {"QA/h_v2", "Event-averaged v_{2};#LTv_{2}#GT;entries", {HistType::kTH1F, {{200, -0.5f, 0.5f}}}},
                                          {"QA/p_v2_pt", "v_{2}(p_{T});p_{T} (GeV/c);v_{2}", {HistType::kTProfile, {{100, 0.0f, 10.0f}}}},

                                          // 4. Jet & UE QA histograms
                                          {"QA/h_jet_pt", "raw jet pT;#it{p}_{T,jet} (GeV/#it{c});entries", {HistType::kTH1F, {{2000, 0.0, 200.0}}}},
                                          {"QA/h_jet_pt_corr", "corrected jet pT (before cuts);#it{p}_{T,jet,corr} (GeV/#it{c});entries", {HistType::kTH1F, {{2000, -50.0, 150.0}}}},
                                          {"QA/h_jet_eta", "raw jet #eta;#eta_{jet};entries", {HistType::kTH1F, {{1000, -1.0, 1.0}}}},
                                          {"QA/h_jet_phi", "raw jet #varphi;#varphi_{jet};entries", {HistType::kTH1F, {{800, -1.0, 7.0}}}},
                                          {"QA/h_jet_pt_corr_sel", "corrected jet pT (after area/eta/lead cuts);#it{p}_{T,jet,corr} (GeV/#it{c});entries", {HistType::kTH1F, {{2000, -50.0, 150.0}}}},
                                          {"QA/h_jet_eta_sel", "selected jet #eta;#eta_{jet};entries", {HistType::kTH1F, {{100, -1.0, 1.0}}}},
                                          {"QA/h_jet_phi_sel", "selected jet #varphi;#varphi_{jet};entries", {HistType::kTH1F, {{120, 0.0, o2::constants::math::TwoPI}}}},
                                          {"QA/h2_jet_pt_area", "raw jet pT vs area;#it{p}_{T,jet} (GeV/#it{c});Area_{jet}", {HistType::kTH2F, {{200, 0.0, 200.0}, {100, 0.0, 1.0}}}},
                                          {"QA/h2_jet_pt_corr_dphi_ep", "corrected jet pT vs |#Delta#varphi(jet, #Psi_{EP,2})|;#it{p}_{T,jet,corr} (GeV/#it{c});|#varphi_{jet} - #Psi_{EP,2}|", {HistType::kTH2F, {{200, -50.0, 150.0}, {60, 0.0, o2::constants::math::PIHalf}}}},
                                          {"QA/h2_rho_cent", "background density #rho vs centrality;centrality (%);#rho (GeV/#it{c})", {HistType::kTH2F, {{100, 0.0, 100.0}, {200, 0.0, 200.0}}}}}};

  // Event level configurables
  Configurable<std::string> eventSelections{"eventSelections", "sel8FullPbPb", "Choose event selection"};
  Configurable<float> vertexZCut{"vertexZCut", 10.0f, "Accepted z-vertex range"};
  Configurable<int> centralityMode{"centralityMode", 0, "0 = FT0C (default), 1 = FT0M, 2 = FT0A"};
  Configurable<float> centralityMin{"centralityMin", -999.0f, "Minimum centrality"};
  Configurable<float> centralityMax{"centralityMax", 999.0f, "Maximum centrality"};
  Configurable<int> trackOccupancyInTimeRangeMin{"trackOccupancyInTimeRangeMin", -999999, "Minimum track occupancy in time range"};
  Configurable<int> trackOccupancyInTimeRangeMax{"trackOccupancyInTimeRangeMax", 1000, "Maximum track occupancy in time range"};
  Configurable<bool> skipMBGapEvents{"skipMBGapEvents", false, "Reject min. bias gap events"};
  Configurable<bool> applyRCTSelections{"applyRCTSelections", true, "Apply RCT event selections"};

  // Jet level configurables
  Configurable<float> jetPtMin{"jetPtMin", 50.0f, "Minimum corrected jet pT"};
  Configurable<float> jetPtMax{"jetPtMax", 200.0f, "Maximum corrected jet pT"};
  Configurable<float> jetR{"jetR", 0.4f, "Jet resolution parameter"};
  Configurable<float> jetEtaMax{"jetEtaMax", 0.6f, "Maximum jet pseudorapidity (e.g. 0.9 - R)"};
  Configurable<float> areaMin{"areaMin", 0.35f, "Minimum absolute jet area"};
  Configurable<float> jetAreaFractionMin{"jetAreaFractionMin", 0.6f, "Minimum jet area as fraction of pi*R^2 (<=0 to disable)"};
  Configurable<float> leadingConstituentPtMin{"leadingConstituentPtMin", 3.0f, "Minimum leading constituent track pT (<=0 to disable)"};

  // Track level configurables
  Configurable<std::string> trackSelections{"trackSelections", "globalTracks", "Set track selections"};
  Configurable<float> trackPtMin{"trackPtMin", 0.15f, "Minimum track pT"};
  Configurable<float> trackPtMax{"trackPtMax", 140.0f, "Maximum track pT"};
  Configurable<float> trackEtaMin{"trackEtaMin", -0.9f, "Minimum track eta"};
  Configurable<float> trackEtaMax{"trackEtaMax", 0.9f, "Maximum track eta"};
  Configurable<std::vector<float>> assocPtMin{"assocPtMin", {0.2f, 2.0f}, "Associate track pt minimum limits"};
  Configurable<std::vector<float>> assocPtMax{"assocPtMax", {2.0f, 4.0f}, "Associate track pt maximum limits"};

  // Event plane & Q-vector configurables (matching jetChargedV2)
  Configurable<int> epDetId{"epDetId", 0, "Detector ID for EP (0=FT0C, 1=FT0A, 2=FT0M, 3=FV0A, 4=TPCpos, 5=TPCneg, 6=TPCall)"};
  Configurable<int> epRefAId{"epRefAId", 4, "Reference A detector ID for 3-subevent resolution (4=TPCpos)"};
  Configurable<int> epRefBId{"epRefBId", 5, "Reference B detector ID for 3-subevent resolution (5=TPCneg)"};
  Configurable<float> qvecAmpMin{"qvecAmpMin", 1e-8f, "Minimum Q-vector amplitude"};

  // Mixing level configurables
  Configurable<int> numberEventsMixed{"numberEventsMixed", 100, "Number of events to mix"};
  Configurable<int> maxBufferSize{"maxBufferSize", 1000, "Maximum buffer size for mixed events"};

  Filter jetCuts = aod::jet::r == nround(jetR.node() * 100.0f);

  std::vector<int> eventSelectionBits;
  int trackSelection = -1;
  TRandom3 randGen{0};
  std::deque<BufferedEvent> eventBuffer;

  template <typename TColl>
  float getCentrality(TColl const& collision)
  {
    switch (centralityMode) {
      case 1:
        return collision.centFT0M();
      case 2:
        return collision.centFT0A();
      default:
        return collision.centFT0C();
    }
  }

  template <typename TColl>
  bool applyCollisionCuts(TColl const& collision, float& cent)
  {
    cent = getCentrality(collision);
    registry.fill(HIST("QA/h_event_status"), 0.5);

    if (!jetderiveddatautilities::selectCollision(collision, eventSelectionBits, skipMBGapEvents, applyRCTSelections)) {
      return false;
    }
    registry.fill(HIST("QA/h_event_status"), 1.5);

    registry.fill(HIST("QA/h_z_vertex"), collision.posZ());
    if (std::abs(collision.posZ()) > vertexZCut) {
      return false;
    }
    registry.fill(HIST("QA/h_event_status"), 2.5);

    registry.fill(HIST("QA/h_collisions"), cent);
    if (cent < centralityMin || cent >= centralityMax) {
      return false;
    }
    registry.fill(HIST("QA/h_event_status"), 3.5);

    int occ = collision.trackOccupancyInTimeRange();
    registry.fill(HIST("QA/h_occupancy_before"), occ);
    registry.fill(HIST("QA/h2_centrality_occupancy"), cent, occ);
    if (occ < trackOccupancyInTimeRangeMin || occ > trackOccupancyInTimeRangeMax) {
      return false;
    }
    registry.fill(HIST("QA/h_event_status"), 4.5);
    registry.fill(HIST("QA/h_occupancy_after"), occ);
    registry.fill(HIST("QA/h_z_vertex_sel"), collision.posZ());

    return true;
  }

  void fillSignal(int r, int a, double dEta, double dPhi)
  {
    if (a == 0) {
      switch (r) {
        case 0:
          registry.fill(HIST("PhiRegion_Phi0/hS_r0_a0"), dEta, dPhi);
          break;
        case 1:
          registry.fill(HIST("PhiRegion_PhiPi4/hS_r1_a0"), dEta, dPhi);
          break;
        case 2:
          registry.fill(HIST("PhiRegion_PhiPi2/hS_r2_a0"), dEta, dPhi);
          break;
        case 3:
          registry.fill(HIST("PhiRegion_Phi3Pi4/hS_r3_a0"), dEta, dPhi);
          break;
        case 4:
          registry.fill(HIST("PhiRegion_PhiPi/hS_r4_a0"), dEta, dPhi);
          break;
        case 5:
          registry.fill(HIST("PhiRegion_Phi5Pi4/hS_r5_a0"), dEta, dPhi);
          break;
        case 6:
          registry.fill(HIST("PhiRegion_Phi3Pi2/hS_r6_a0"), dEta, dPhi);
          break;
        case 7:
          registry.fill(HIST("PhiRegion_Phi7Pi4/hS_r7_a0"), dEta, dPhi);
          break;
        default:
          break;
      }
    } else {
      switch (r) {
        case 0:
          registry.fill(HIST("PhiRegion_Phi0/hS_r0_a1"), dEta, dPhi);
          break;
        case 1:
          registry.fill(HIST("PhiRegion_PhiPi4/hS_r1_a1"), dEta, dPhi);
          break;
        case 2:
          registry.fill(HIST("PhiRegion_PhiPi2/hS_r2_a1"), dEta, dPhi);
          break;
        case 3:
          registry.fill(HIST("PhiRegion_Phi3Pi4/hS_r3_a1"), dEta, dPhi);
          break;
        case 4:
          registry.fill(HIST("PhiRegion_PhiPi/hS_r4_a1"), dEta, dPhi);
          break;
        case 5:
          registry.fill(HIST("PhiRegion_Phi5Pi4/hS_r5_a1"), dEta, dPhi);
          break;
        case 6:
          registry.fill(HIST("PhiRegion_Phi3Pi2/hS_r6_a1"), dEta, dPhi);
          break;
        case 7:
          registry.fill(HIST("PhiRegion_Phi7Pi4/hS_r7_a1"), dEta, dPhi);
          break;
        default:
          break;
      }
    }
  }

  void fillMixed(int r, int a, double dEta, double dPhi, double weight)
  {
    if (a == 0) {
      switch (r) {
        case 0:
          registry.fill(HIST("PhiRegion_Phi0/hM_v2_r0_a0"), dEta, dPhi, weight);
          break;
        case 1:
          registry.fill(HIST("PhiRegion_PhiPi4/hM_v2_r1_a0"), dEta, dPhi, weight);
          break;
        case 2:
          registry.fill(HIST("PhiRegion_PhiPi2/hM_v2_r2_a0"), dEta, dPhi, weight);
          break;
        case 3:
          registry.fill(HIST("PhiRegion_Phi3Pi4/hM_v2_r3_a0"), dEta, dPhi, weight);
          break;
        case 4:
          registry.fill(HIST("PhiRegion_PhiPi/hM_v2_r4_a0"), dEta, dPhi, weight);
          break;
        case 5:
          registry.fill(HIST("PhiRegion_Phi5Pi4/hM_v2_r5_a0"), dEta, dPhi, weight);
          break;
        case 6:
          registry.fill(HIST("PhiRegion_Phi3Pi2/hM_v2_r6_a0"), dEta, dPhi, weight);
          break;
        case 7:
          registry.fill(HIST("PhiRegion_Phi7Pi4/hM_v2_r7_a0"), dEta, dPhi, weight);
          break;
        default:
          break;
      }
    } else {
      switch (r) {
        case 0:
          registry.fill(HIST("PhiRegion_Phi0/hM_v2_r0_a1"), dEta, dPhi, weight);
          break;
        case 1:
          registry.fill(HIST("PhiRegion_PhiPi4/hM_v2_r1_a1"), dEta, dPhi, weight);
          break;
        case 2:
          registry.fill(HIST("PhiRegion_PhiPi2/hM_v2_r2_a1"), dEta, dPhi, weight);
          break;
        case 3:
          registry.fill(HIST("PhiRegion_Phi3Pi4/hM_v2_r3_a1"), dEta, dPhi, weight);
          break;
        case 4:
          registry.fill(HIST("PhiRegion_PhiPi/hM_v2_r4_a1"), dEta, dPhi, weight);
          break;
        case 5:
          registry.fill(HIST("PhiRegion_Phi5Pi4/hM_v2_r5_a1"), dEta, dPhi, weight);
          break;
        case 6:
          registry.fill(HIST("PhiRegion_Phi3Pi2/hM_v2_r6_a1"), dEta, dPhi, weight);
          break;
        case 7:
          registry.fill(HIST("PhiRegion_Phi7Pi4/hM_v2_r7_a1"), dEta, dPhi, weight);
          break;
        default:
          break;
      }
    }
  }

  void fillBGlobal(int a, double dEta, double dPhiFlat, double weight)
  {
    if (a == 0) {
      registry.fill(HIST("InclusiveBackground/hB_global_a0"), dEta, dPhiFlat, weight);
    } else {
      registry.fill(HIST("InclusiveBackground/hB_global_a1"), dEta, dPhiFlat, weight);
    }
  }

  void init(o2::framework::InitContext&)
  {
    eventSelectionBits = jetderiveddatautilities::initialiseEventSelectionBits(static_cast<std::string>(eventSelections));
    trackSelection = jetderiveddatautilities::initialiseTrackSelection(static_cast<std::string>(trackSelections));

    auto hStatus = registry.get<TH1>(HIST("QA/h_event_status"));
    hStatus->GetXaxis()->SetBinLabel(1, "allColl");
    hStatus->GetXaxis()->SetBinLabel(2, "qualitySel");
    hStatus->GetXaxis()->SetBinLabel(3, "vertexZ");
    hStatus->GetXaxis()->SetBinLabel(4, "centralityCut");
    hStatus->GetXaxis()->SetBinLabel(5, "occupancyCut");
  }

  void processData(soa::Join<aod::JetCollisions, aod::BkgChargedRhos, aod::Qvectors>::iterator const& collision,
                   soa::Filtered<soa::Join<aod::ChargedJets, aod::ChargedJetConstituents>> const& jets,
                   aod::JetTracks const& tracks)
  {
    float cent = -1.0f;
    if (!applyCollisionCuts(collision, cent)) {
      return;
    }

    // 1. Validate Q-vector availability and fill Event Plane QA (n = 2)
    int detInd = epDetId * 4;
    int refAInd = epRefAId * 4;
    int refBInd = epRefBId * 4;
    const auto& qvecRe = collision.qvecRe();
    const auto& qvecIm = collision.qvecIm();
    const auto& qvecAmp = collision.qvecAmp();

    if (static_cast<int>(qvecAmp.size()) <= epDetId || static_cast<int>(qvecRe.size()) <= detInd + 3 || static_cast<int>(qvecIm.size()) <= detInd + 3) {
      return;
    }
    if (qvecAmp[epDetId] <= qvecAmpMin) {
      return;
    }

    double q2Re = qvecRe[detInd + 3];
    double q2Im = qvecIm[detInd + 3];
    double q2Mag = std::sqrt(q2Re * q2Re + q2Im * q2Im);
    double psiReco = helperEP.GetEventPlane(q2Re, q2Im, 2);

    registry.fill(HIST("QA/h_q2_mag"), q2Mag);
    registry.fill(HIST("QA/h2_qvec_uncor"), qvecRe[detInd], qvecIm[detInd]);
    registry.fill(HIST("QA/h2_qvec_rectr"), qvecRe[detInd + 1], qvecIm[detInd + 1]);
    registry.fill(HIST("QA/h2_qvec_twist"), qvecRe[detInd + 2], qvecIm[detInd + 2]);
    registry.fill(HIST("QA/h2_qvec_final"), q2Re, q2Im);

    registry.fill(HIST("QA/h_ep2_uncor"), helperEP.GetEventPlane(qvecRe[detInd], qvecIm[detInd], 2));
    registry.fill(HIST("QA/h_ep2_rectr"), helperEP.GetEventPlane(qvecRe[detInd + 1], qvecIm[detInd + 1], 2));
    registry.fill(HIST("QA/h_ep2_twist"), helperEP.GetEventPlane(qvecRe[detInd + 2], qvecIm[detInd + 2], 2));
    registry.fill(HIST("QA/h_ep2_final"), psiReco);

    // 3-subevent Event Plane resolution QA (FT0C vs TPCpos vs TPCneg)
    if (static_cast<int>(qvecAmp.size()) > epRefAId && static_cast<int>(qvecAmp.size()) > epRefBId &&
        static_cast<int>(qvecRe.size()) > refAInd + 3 && static_cast<int>(qvecRe.size()) > refBInd + 3 &&
        qvecAmp[epRefAId] > qvecAmpMin && qvecAmp[epRefBId] > qvecAmpMin) {
      double psiTpcPos = helperEP.GetEventPlane(qvecRe[refAInd + 3], qvecIm[refAInd + 3], 2);
      double psiTpcNeg = helperEP.GetEventPlane(qvecRe[refBInd + 3], qvecIm[refBInd + 3], 2);
      registry.fill(HIST("QA/h2_ep2_res_sig_refA"), helperEP.GetResolution(psiReco, psiTpcPos, 2), cent);
      registry.fill(HIST("QA/h2_ep2_res_sig_refB"), helperEP.GetResolution(psiReco, psiTpcNeg, 2), cent);
      registry.fill(HIST("QA/h2_ep2_res_refA_refB"), helperEP.GetResolution(psiTpcPos, psiTpcNeg, 2), cent);
    }

    registry.fill(HIST("QA/h2_rho_cent"), cent, collision.rho());

    // 2. Single-pass Track QA, v2 QA, and associate track binning
    int nSelectedTracks = 0;
    double sumV2 = 0.0;
    int nV2Tracks = 0;
    std::array<std::vector<TrackInfo>, 2> curTracks;

    for (auto const& track : tracks) {
      if (!jetderiveddatautilities::selectTrack(track, trackSelection)) {
        continue;
      }
      float pt = track.pt();
      float eta = track.eta();
      float phi = track.phi();
      if (pt < trackPtMin || pt > trackPtMax || eta < trackEtaMin || eta > trackEtaMax) {
        continue;
      }

      nSelectedTracks++;
      registry.fill(HIST("QA/h_track_pt"), pt);
      registry.fill(HIST("QA/h_track_eta"), eta);
      registry.fill(HIST("QA/h_track_phi"), phi);
      registry.fill(HIST("QA/h2_track_eta_phi"), eta, phi);
      registry.fill(HIST("QA/h2_track_pt_phi"), pt, phi);

      if (std::abs(eta) < 0.8f && pt >= 0.2f) {
        double v2 = std::cos(2.0 * (phi - psiReco));
        registry.fill(HIST("QA/p_v2_pt"), pt, v2);
        sumV2 += v2;
        nV2Tracks++;
      }

      for (int a = 0; a < 2; ++a) {
        if (pt >= assocPtMin->at(a) && pt < assocPtMax->at(a)) {
          curTracks[a].push_back({.eta = eta, .phi = phi, .pt = pt});
        }
      }
    }
    registry.fill(HIST("QA/h_multiplicity"), static_cast<float>(nSelectedTracks));
    if (nV2Tracks > 0) {
      registry.fill(HIST("QA/h_v2"), static_cast<float>(sumV2 / nV2Tracks));
    }

    // 3. Process jets and fill same-event / mixed-event correlations
    double minAreaFrac = (jetAreaFractionMin > 0.0f) ? (jetAreaFractionMin * o2::constants::math::PI * jetR * jetR) : 0.0;
    double effectiveAreaMin = std::max(static_cast<double>(areaMin), minAreaFrac);

    for (auto const& jet : jets) {
      registry.fill(HIST("QA/h_jet_pt"), jet.pt());
      registry.fill(HIST("QA/h_jet_eta"), jet.eta());
      registry.fill(HIST("QA/h_jet_phi"), jet.phi());
      registry.fill(HIST("QA/h2_jet_pt_area"), jet.pt(), jet.area());

      double ptCorr = jet.pt() - collision.rho() * jet.area();
      registry.fill(HIST("QA/h_jet_pt_corr"), ptCorr);

      if (std::abs(jet.eta()) >= jetEtaMax || jet.area() <= effectiveAreaMin) {
        continue;
      }

      // Find the highest pt constituent track (trigger track)
      float highestPt = -1.0;
      float triggerEta = jet.eta();
      float triggerPhi = jet.phi();
      for (const auto& constituent : jet.tracks_as<aod::JetTracks>()) {
        if (constituent.pt() > highestPt) {
          highestPt = constituent.pt();
          triggerEta = constituent.eta();
          triggerPhi = constituent.phi();
        }
      }

      if (leadingConstituentPtMin > 0.0f && highestPt < leadingConstituentPtMin) {
        continue;
      }

      // Selected jet QA (after area, eta, leading constituent cuts; before jetPtMin)
      registry.fill(HIST("QA/h_jet_pt_corr_sel"), ptCorr);
      registry.fill(HIST("QA/h_jet_eta_sel"), jet.eta());
      registry.fill(HIST("QA/h_jet_phi_sel"), jet.phi());

      double dPhiEP = std::abs(DeltaPhi_mpi2_3pi2(jet.phi(), static_cast<float>(psiReco)));
      while (dPhiEP > o2::constants::math::PI) {
        dPhiEP = o2::constants::math::TwoPI - dPhiEP;
      }
      if (dPhiEP > o2::constants::math::PIHalf) {
        dPhiEP = o2::constants::math::PI - dPhiEP;
      }
      registry.fill(HIST("QA/h2_jet_pt_corr_dphi_ep"), ptCorr, dPhiEP);

      if (ptCorr <= jetPtMin || ptCorr >= jetPtMax) {
        continue;
      }

      int r = JetPhiRegion(jet.phi(), psiReco);
      if (r >= 0) {
        registry.fill(HIST("hTrigW"), static_cast<float>(r));

        // Same Event Correlation
        for (int a = 0; a < 2; ++a) {
          for (const auto& p : curTracks[a]) {
            // Exclude the trigger track
            if (std::abs(p.pt - highestPt) < 1e-5 &&
                std::abs(p.eta - triggerEta) < 1e-5 &&
                std::abs(p.phi - triggerPhi) < 1e-5) {
              continue;
            }
            double dEta = triggerEta - p.eta;
            double dPhi = DeltaPhi_mpi2_3pi2(triggerPhi, p.phi);
            fillSignal(r, a, dEta, dPhi);
          }
        }

        // Mixed Event Correlation
        if (static_cast<int>(eventBuffer.size()) >= numberEventsMixed) {
          for (int a = 0; a < 2; ++a) {
            int nMix = curTracks[a].size() * 100;
            for (int im = 0; im < nMix; ++im) {
              const auto& bevt = eventBuffer[randGen.Integer(eventBuffer.size())];
              if (bevt.particles[a].empty()) {
                continue;
              }
              const auto& p = bevt.particles[a][randGen.Integer(bevt.particles[a].size())];

              // Flow Aligned Mixed Background
              double corrected_phi = p.phi - bevt.psiEP + psiReco;
              double dEta = triggerEta - p.eta;
              double dPhi = DeltaPhi_mpi2_3pi2(triggerPhi, corrected_phi);
              fillMixed(r, a, dEta, dPhi, 0.01);

              // Inclusive (Flat) Mixed Background
              double dPhiFlat = DeltaPhi_mpi2_3pi2(triggerPhi, p.phi);
              fillBGlobal(a, dEta, dPhiFlat, 0.01);
            }
          }
        }
      }
    }

    // 4. Update Event Buffer
    if (static_cast<int>(eventBuffer.size()) >= maxBufferSize) {
      eventBuffer.pop_front();
    }
    BufferedEvent bevt;
    bevt.particles[0] = curTracks[0];
    bevt.particles[1] = curTracks[1];
    bevt.psiEP = psiReco;
    eventBuffer.push_back(bevt);
  }

  PROCESS_SWITCH(jetDrift, processData, "Jet drift correlation task", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<jetDrift>(cfgc, TaskName{"jet-drift"})};
}
