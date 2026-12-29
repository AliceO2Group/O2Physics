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
/// \author sourav kundu & Sawan Sawan

/// \file phiphimctrigger.cxx
/// \brief Data-like reconstructed four-track templates and independent generated fiducial reference.

#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/PIDResponseITS.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>
#include <ReconstructionDataFormats/PID.h>

#include <Math/Vector4D.h> // IWYU pragma: keep
#include <Math/Vector4Dfwd.h>
#include <TAxis.h>
#include <TH1.h>
#include <TPDGCode.h>
#include <TVector2.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;

struct PhiPhiMCTrigger {
  using CollisionsMC = soa::Join<aod::Collisions, aod::EvSels, aod::McCollisionLabels>;
  using TracksMC = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection,
                             aod::pidTPCFullKa, aod::pidTOFFullKa, aod::McTrackLabels,
                             aod::pidTOFbeta, aod::TrackSelectionExtension>;
  using KaonVector = ROOT::Math::PxPyPzMVector;
  using ParticleId = std::int64_t;

  struct KaonCandidate {
    KaonVector p4;
    ParticleId mcParticleId{-1};
    ParticleId phiMotherId{-1};                         // Direct true phi -> K+K-.
    std::vector<std::pair<ParticleId, int>> phiParents; // direct mothers of this phi, (global ID, signed PDG)
  };

  struct : ConfigurableGroup {
    Configurable<bool> mcQAptShare{"mcQAptShare", true, "For pT-sharing and deltaR QA"};
    Configurable<bool> isSel8{"isSel8", true, "Require sel8"};
    Configurable<float> vertexZCut{"vertexZCut", 10.f, "Maximum absolute vertex z"};
    Configurable<bool> isGlobalTrack{"isGlobalTrack", true, "Require global tracks"};
    Configurable<bool> isPVContributor{"isPVContributor", true, "Require PV contributors"};
    Configurable<float> minKaonPt{"minKaonPt", 0.1f, "Strict lower daughter pT (data cfgCutPT)"};
    Configurable<float> maxKaonPt{"maxKaonPt", 100.f, "Maximum reconstructed kaon pT"};
    Configurable<float> trackEtaCut{"trackEtaCut", 0.8f, "Maximum absolute reconstructed kaon eta"};
    Configurable<float> cutDCAxy{"cutDCAxy", 0.1f, "Maximum absolute DCAxy"};
    Configurable<float> cutDCAz{"cutDCAz", 0.1f, "Maximum absolute DCAz"};
    Configurable<int> cfgITSclusters{"cfgITSclusters", 4, "Require ITS clusters strictly greater than this value"};
    Configurable<int> cfgTPCclusters{"cfgTPCclusters", 80, "Require both TPC found clusters and crossed rows strictly greater than this value"};
    Configurable<bool> requireTPCFound{"requireTPCFound", true, "Require TPC found clusters above cfgTPCclusters"};
    Configurable<bool> requireTPCCrossedRows{"requireTPCCrossedRows", true, "Require TPC crossed rows above cfgTPCclusters"};
    Configurable<bool> isApplyITSPIDselection{"isApplyITSPIDselection", true, "Apply |ITS kaon nSigma| < 3 (retrieved data table producer)"};
    Configurable<int> PIDStrategy{"PIDStrategy", 2003, "Final data opti5 kaon PID strategy (2003 supported)"};
    Configurable<float> cutNsigmaTPC{"cutNsigmaTPC", 2.f, "Final opti5 TPC-only upper n-sigma cut"};
    Configurable<float> skimTPCPreSel{"skimTPCPreSel", 2.5f, "Data skim absolute TPC n-sigma preselection"};
    Configurable<float> skimTPCNsigma{"skimTPCNsigma", 2.5f, "Data skim absolute TPC n-sigma"};
    Configurable<float> skimTOFNsigma{"skimTOFNsigma", 2.5f, "Data skim absolute TOF n-sigma"};
    Configurable<float> skimTOFBetaMin{"skimTOFBetaMin", 0.5f, "Data skim minimum TOF beta"};
    Configurable<bool> applySkimPID{"applySkimPID", true, "Apply upstream data table producer PID"};
    Configurable<float> minPhiPt{"minPhiPt", 0.f, "Minimum nominal reconstructed phi pT"};
    Configurable<float> maxPhiPt{"maxPhiPt", 100.f, "Maximum nominal reconstructed phi pT"};
    Configurable<float> minPhiMass{"minPhiMass", 1.00f, "Lower upstream KK mass cut"};
    Configurable<float> maxPhiMass{"maxPhiMass", 1.04f, "Upper upstream KK mass cut"};
    Configurable<double> minPhiMassForDoublePhi{"minPhiMassForDoublePhi", 1.00, "Lower reconstructed KK mass in double-phi selection"};
    Configurable<double> maxPhiMassForDoublePhi{"maxPhiMassForDoublePhi", 1.04, "Upper reconstructed KK mass in double-phi selection"};
    Configurable<float> minDoublePhiPtRec{"minDoublePhiPtRec", 0.f, "Minimum reconstructed 4K pT"};
    Configurable<float> maxDoublePhiPtRec{"maxDoublePhiPtRec", 1.e10f, "Maximum reconstructed 4K pT (effectively disabled)"};
  } config;

  // Additional pair/cross-pair selections
  Configurable<float> cfgResponseCrossPhiLow{"cfgResponseCrossPhiLow", 1.01f, "Cross-pair mass lower edge (GeV/c^2)"};
  Configurable<float> cfgResponseCrossPhiHigh{"cfgResponseCrossPhiHigh", 1.03f, "Cross-pair mass upper edge (GeV/c^2)"};
  Configurable<bool> cfgResponseCrossPairRejection{"cfgResponseCrossPairRejection", false, "Apply alternative pairing veto (disabled in data JSON)"};
  Configurable<float> cfgResponseYMax{"cfgResponseYMax", -1.f, "Maximum absolute 4K rapidity (< 0 disables)"};

  // Axes for the 5D THnSparse objects: (mass, pT, deltaM, phi1Mass, phi2Mass)
  ConfigurableAxis sparseMassAxis{"sparseMassAxis", {1200, 2.2, 3.4}, "M_{4K} (GeV/c^{2})"};
  ConfigurableAxis sparsePtAxis{"sparsePtAxis", {VARIABLE_WIDTH, 0., 1., 2., 3., 4., 4.5, 5., 5.5, 6., 6.5, 7., 7.5, 8., 8.5, 9., 10., 11., 12., 13., 14., 15., 20., 30., 40., 50., 100., 200.}, "p_{T,4K} (GeV/c)"};
  ConfigurableAxis sparseDeltaMAxis{"sparseDeltaMAxis", {80, 0.0, 0.08}, "#DeltaM = #sqrt{(M_{#phi_{1}} - m_{#phi}^{PDG})^{2} + (M_{#phi_{2}} - m_{#phi}^{PDG})^{2}} (GeV/c^{2})"};
  ConfigurableAxis sparsePhiMassAxis{"sparsePhiMassAxis", {40, 1.00, 1.04}, "M_{K^{+}K^{-}} (GeV/c^{2})"};
  ConfigurableAxis configThnAxisA{"configThnAxisA", {10, 0.0, 1.0}, "ApT"};
  ConfigurableAxis configThnAxisDeltaRPhi{"configThnAxisDeltaRPhi", {120, 0.0, 6.0}, "ΔR(φ,φ)"};

  HistogramRegistry registry{"registry", {}, OutputObjHandlingPolicy::AnalysisObject};
  aod::ITSResponse itsResponse;
  const double mPhiPDG = static_cast<double>(o2::constants::physics::MassPhi);

  void init(InitContext const&)
  {
    if (doprocessReco && config.PIDStrategy.value != 2003) {
      throw std::invalid_argument("phiphimctrigger implements data PID strategy 2003 only");
    }
    const AxisSpec axisMass{sparseMassAxis, "M_{4K} (GeV/c^{2})"};
    const AxisSpec axisPt{sparsePtAxis, "p_{T,4K} (GeV/c)"};
    const AxisSpec axisDeltaM{sparseDeltaMAxis, "#DeltaM (GeV/c^{2})"};
    const AxisSpec axisPhi1Mass{sparsePhiMassAxis, "M_{#phi_{1}} (GeV/c^{2})"};
    const AxisSpec axisPhi2Mass{sparsePhiMassAxis, "M_{#phi_{2}} (GeV/c^{2})"};

    if (doprocessReco) {
      // Reconstructed-level 5D THnSparse histograms: (mass, pT, deltaM, phi1Mass, phi2Mass)
      registry.add("Sparse/hSparsePhiPhi",
                   "Genuine #phi#phi pairs;M_{4K} (GeV/c^{2});p_{T,4K} (GeV/c);#DeltaM (GeV/c^{2});M_{#phi_{1}} (GeV/c^{2});M_{#phi_{2}} (GeV/c^{2})",
                   kTHnSparseF, {axisMass, axisPt, axisDeltaM, axisPhi1Mass, axisPhi2Mass});
      registry.add("Sparse/hSparsePhiKK",
                   "One genuine #phi + one combinatorial pair of true kaons;M_{4K} (GeV/c^{2});p_{T,4K} (GeV/c);#DeltaM (GeV/c^{2});M_{#phi_{1}} (GeV/c^{2});M_{#phi_{2}} (GeV/c^{2})",
                   kTHnSparseF, {axisMass, axisPt, axisDeltaM, axisPhi1Mass, axisPhi2Mass});
      registry.add("Sparse/hSparseKKKK",
                   "Four distinct true kaons (0 genuine #phi);M_{4K} (GeV/c^{2});p_{T,4K} (GeV/c);#DeltaM (GeV/c^{2});M_{#phi_{1}} (GeV/c^{2});M_{#phi_{2}} (GeV/c^{2})",
                   kTHnSparseF, {axisMass, axisPt, axisDeltaM, axisPhi1Mass, axisPhi2Mass});
      registry.add("Sparse/hSparseAllBkg",
                   "All non-#phi#phi background (phiKK, KKKK and remaining);M_{4K} (GeV/c^{2});p_{T,4K} (GeV/c);#DeltaM (GeV/c^{2});M_{#phi_{1}} (GeV/c^{2});M_{#phi_{2}} (GeV/c^{2})",
                   kTHnSparseF, {axisMass, axisPt, axisDeltaM, axisPhi1Mass, axisPhi2Mass});

      registry.add("Sparse/hSparseRemaining",
                   "Other 4K candidates: misidentified, unmatched, wrong collision or duplicate MC labels",
                   kTHnSparseF, {axisMass, axisPt, axisDeltaM, axisPhi1Mass, axisPhi2Mass});
      registry.add("Sparse/hSparseAll",
                   "All reconstructed candidates passing data-like selections",
                   kTHnSparseF, {axisMass, axisPt, axisDeltaM, axisPhi1Mass, axisPhi2Mass});

      // For QA: reconstructed level 6D THnSparse histograms (mass, pt, phi1Mass, phi2Mass, Apt, deltaR)
      if (config.mcQAptShare) {
        registry.add("Sparse/QA/hSparsePhiPhiQA", "Reconstructed 6D histogram;M_{4K};p_{T,4K};M_{#phi_{1}};M_{#phi_{2}};A_{pT};#DeltaR",
                     kTHnSparseF, {axisMass, axisPt, axisPhi1Mass, axisPhi2Mass, configThnAxisA, configThnAxisDeltaRPhi});

        registry.add("Sparse/QA/hSparsePhiKKQA", "Reconstructed 6D histogram;M_{4K};p_{T,4K};M_{#phi_{1}};M_{#phi_{2}};A_{pT};#DeltaR",
                     kTHnSparseF, {axisMass, axisPt, axisPhi1Mass, axisPhi2Mass, configThnAxisA, configThnAxisDeltaRPhi});

        registry.add("Sparse/QA/hSparseKKKKQA", "Reconstructed 6D histogram;M_{4K};p_{T,4K};M_{#phi_{1}};M_{#phi_{2}};A_{pT};#DeltaR",
                     kTHnSparseF, {axisMass, axisPt, axisPhi1Mass, axisPhi2Mass, configThnAxisA, configThnAxisDeltaRPhi});

        registry.add("Sparse/QA/hSparseAllBkgQA", "Reconstructed 6D histogram;M_{4K};p_{T,4K};M_{#phi_{1}};M_{#phi_{2}};A_{pT};#DeltaR",
                     kTHnSparseF, {axisMass, axisPt, axisPhi1Mass, axisPhi2Mass, configThnAxisA, configThnAxisDeltaRPhi});

        registry.add("Sparse/QA/hSparseAllQA", "Reconstructed 6D histogram;M_{4K};p_{T,4K};M_{#phi_{1}};M_{#phi_{2}};A_{pT};#DeltaR",
                     kTHnSparseF, {axisMass, axisPt, axisPhi1Mass, axisPhi2Mass, configThnAxisA, configThnAxisDeltaRPhi});
      }

      const AxisSpec axisMotherPDG{20001, -10000.5, 10000.5, "Signed common direct mother PDG"};
      registry.add("QA/Pair/hCommonPhiPhiMotherPDG", "Common direct mother PDG, all selected true phi pairs", kTH1D, {axisMotherPDG});
      registry.add("QA/Pair/hCommonPhiPhiMotherPDGNominal", "Common direct mother, pT > 9 and deltaM < 0.005;Signed PDG;Entries", kTH1D, {axisMotherPDG});
      registry.add("Sparse/hSparseCommonPhiPhiMother", "Common direct mother;M_{4K};p_{T,4K};#DeltaM;PDG",
                   kTHnSparseF, {axisMass, axisPt, axisDeltaM, axisMotherPDG});
      // Exact signed PDG outside the requested range: code = 10000 * quotient + remainder.
      registry.add("Sparse/hSparseCommonMotherPDGOutside",
                   "Out-of-range mother PDG;M_{4K};p_{T,4K};#DeltaM;PDG/10000 (integer);PDG%10000",
                   kTHnSparseF, {axisMass, axisPt, axisDeltaM, AxisSpec{429497, -214748.5, 214748.5}, AxisSpec{19999, -9999.5, 9999.5}});
      auto hMotherQA = registry.add<TH1>("QA/Pair/hPhiPhiMotherStatus", "Genuine phi-phi common direct mother status", kTH1D, {{3, 0.5, 3.5}});
      hMotherQA->GetXaxis()->SetBinLabel(1, "No common direct mother");
      hMotherQA->GetXaxis()->SetBinLabel(2, "One common direct mother");
      hMotherQA->GetXaxis()->SetBinLabel(3, "Multiple common direct mothers");

      // QA Histograms: Event level (Reconstructed)
      auto hEventQA = registry.add<TH1>("QA/Event/hEventCutFlow", "Event selection cut flow;Cut;Events", kTH1D, {{5, 0.5, 5.5}});
      hEventQA->GetXaxis()->SetBinLabel(1, "All reconstructed collisions");
      hEventQA->GetXaxis()->SetBinLabel(2, "sel8 and vertex z");
      hEventQA->GetXaxis()->SetBinLabel(3, ">=2 selected positive and negative tracks");
      hEventQA->GetXaxis()->SetBinLabel(4, ">=1 selected 4K candidate");
      hEventQA->GetXaxis()->SetBinLabel(5, ">=1 selected 4K in nominal pT and deltaM");

      registry.add("QA/Event/hVertexZBefore", "Primary vertex Z before cut;V_{z} (cm);Events", kTH1D, {{300, -15., 15.}});
      registry.add("QA/Event/hVertexZAfter", "Primary vertex Z after cut;V_{z} (cm);Events", kTH1D, {{300, -15., 15.}});
      registry.add("QA/Event/hKaonMult", "Selected kaon multiplicity per event;N(K^{+});N(K^{-})", kTH2D, {{30, -0.5, 29.5}, {30, -0.5, 29.5}});

      // QA Histograms: Track & PID level
      auto hTrackQA = registry.add<TH1>("QA/Track/hTrackCutFlow", "Track selection cut flow;Cut;Tracks", kTH1D, {{6, 0.5, 6.5}});
      hTrackQA->GetXaxis()->SetBinLabel(1, "All tracks in collision");
      hTrackQA->GetXaxis()->SetBinLabel(2, "Track quality");
      hTrackQA->GetXaxis()->SetBinLabel(3, "Skim PID and ITS PID");
      hTrackQA->GetXaxis()->SetBinLabel(4, "Final opti5 PID");
      hTrackQA->GetXaxis()->SetBinLabel(5, "True K with matching charge and collision");
      hTrackQA->GetXaxis()->SetBinLabel(6, "From true #phi (PDG 333)");

      registry.add("QA/Track/hKaonPt", "Selected kaon candidate p_{T};p_{T} (GeV/c);Tracks", kTH1D, {{200, 0., 20.}});
      registry.add("QA/Track/hKaonEta", "Selected kaon candidate #eta;#eta;Tracks", kTH1D, {{100, -1.0, 1.0}});
      registry.add("QA/Track/hKaonPhi", "Selected kaon candidate #varphi;#varphi (rad);Tracks", kTH1D, {{100, 0., 2. * o2::constants::math::PI}});
      registry.add("QA/Track/hDCAxyVsPt", "Selected kaon DCA_{xy} vs p_{T};p_{T} (GeV/c);DCA_{xy} (cm)", kTH2F, {{100, 0., 10.}, {200, -0.2, 0.2}});
      registry.add("QA/Track/hDCAzVsPt", "Selected kaon DCA_{z} vs p_{T};p_{T} (GeV/c);DCA_{z} (cm)", kTH2F, {{100, 0., 10.}, {200, -0.2, 0.2}});
      registry.add("QA/Track/hTPCClusters", "Selected kaon TPC clusters;N_{cls}^{TPC};Tracks", kTH1D, {{165, -0.5, 164.5}});
      registry.add("QA/Track/hITSClusters", "Selected kaon ITS clusters;N_{cls}^{ITS};Tracks", kTH1D, {{10, -0.5, 9.5}});
      registry.add("QA/PID/hNSigmaTPCVsPt", "Selected kaon n#sigma_{TPC} vs p_{T};p_{T} (GeV/c);n#sigma_{TPC}(K)", kTH2F, {{100, 0., 10.}, {200, -5., 5.}});
      registry.add("QA/PID/hNSigmaTOFVsPt", "Selected kaon n#sigma_{TOF} vs p_{T} (hasTOF);p_{T} (GeV/c);n#sigma_{TOF}(K)", kTH2F, {{100, 0., 10.}, {200, -5., 5.}});
      registry.add("QA/PID/hNSigmaTPCVsTOF", "Selected kaon n#sigma_{TPC} vs n#sigma_{TOF} vs p_{T};n#sigma_{TOF}(K);n#sigma_{TPC}(K);p_{T} (GeV/c)", kTH3D, {{200, -5., 5.}, {200, -5., 5.}, {100, 0., 10.}});

      // QA Histograms: K+K- pair & 4K candidate level (Reconstructed)
      registry.add("QA/Pair/hKKMassAll", "All K^{+}K^{-} pairs passing passesPhiKinematics;M_{K^{+}K^{-}} (GeV/c^{2});Pairs", kTH1D, {{200, 0.9, 1.1}});
      registry.add("QA/Pair/hKKMassTruePhi", "True #phi #rightarrow K^{+}K^{-} pairs;M_{K^{+}K^{-}} (GeV/c^{2});Pairs", kTH1D, {{200, 0.9, 1.1}});
      registry.add("QA/Pair/hKKMassComb", "Combinatorial K^{+}K^{-} pairs;M_{K^{+}K^{-}} (GeV/c^{2});Pairs", kTH1D, {{200, 0.9, 1.1}});
      registry.add("QA/Pair/hPhi1VsPhi2MassBeforeCut", "M_{#phi_{1}} vs M_{#phi_{2}} before cross-pair veto;M_{#phi_{1}} (GeV/c^{2});M_{#phi_{2}} (GeV/c^{2})", kTH2F, {sparsePhiMassAxis, sparsePhiMassAxis});
      registry.add("QA/Pair/hPhi1VsPhi2MassAfterCut", "M_{#phi_{1}} vs M_{#phi_{2}} after all selections;M_{#phi_{1}} (GeV/c^{2});M_{#phi_{2}} (GeV/c^{2})", kTH2F, {sparsePhiMassAxis, sparsePhiMassAxis});
      registry.add("QA/Pair/h4KRapidity", "Selected 4K candidate rapidity;y_{4K};Candidates", kTH1D, {{160, -0.8, 0.8}});

      auto hCatQA = registry.add<TH1>("QA/Pair/hCandidateCategories", "4K candidate truth classification;Category;Candidates", kTH1D, {{4, 0.5, 4.5}});
      hCatQA->GetXaxis()->SetBinLabel(1, "Genuine #phi#phi");
      hCatQA->GetXaxis()->SetBinLabel(2, "1 genuine #phi + 1 KK");
      hCatQA->GetXaxis()->SetBinLabel(3, "Four true kaons, zero genuine #phi");
      hCatQA->GetXaxis()->SetBinLabel(4, "Remaining (fake, unmatched or duplicate truth)");
    }

    if (doprocessGen) {
      // Generated-level 5D THnSparse histograms: (mass, pT, deltaM, phi1Mass, phi2Mass)
      registry.add("SparseGen/hSparsePhiPhi",
                   "Generated genuine #phi#phi pairs;M_{4K}^{gen} (GeV/c^{2});p_{T,4K}^{gen} (GeV/c);#DeltaM^{gen} (GeV/c^{2});M_{#phi_{1}}^{gen} (GeV/c^{2});M_{#phi_{2}}^{gen} (GeV/c^{2})",
                   kTHnSparseF, {axisMass, axisPt, axisDeltaM, axisPhi1Mass, axisPhi2Mass});
      registry.add("SparseGen/hSparsePhiKK",
                   "Generated one genuine #phi + one combinatorial KK pair;M_{4K}^{gen} (GeV/c^{2});p_{T,4K}^{gen} (GeV/c);#DeltaM^{gen} (GeV/c^{2});M_{#phi_{1}}^{gen} (GeV/c^{2});M_{#phi_{2}}^{gen} (GeV/c^{2})",
                   kTHnSparseF, {axisMass, axisPt, axisDeltaM, axisPhi1Mass, axisPhi2Mass});
      registry.add("SparseGen/hSparseKKKK",
                   "Generated pure combinatorial KKKK (0 genuine #phi);M_{4K}^{gen} (GeV/c^{2});p_{T,4K}^{gen} (GeV/c);#DeltaM^{gen} (GeV/c^{2});M_{#phi_{1}}^{gen} (GeV/c^{2});M_{#phi_{2}}^{gen} (GeV/c^{2})",
                   kTHnSparseF, {axisMass, axisPt, axisDeltaM, axisPhi1Mass, axisPhi2Mass});
      registry.add("SparseGen/hSparseAllBkg",
                   "Generated all non-#phi#phi background (#phi-KK, KK-#phi, and KKKK);M_{4K}^{gen} (GeV/c^{2});p_{T,4K}^{gen} (GeV/c);#DeltaM^{gen} (GeV/c^{2});M_{#phi_{1}}^{gen} (GeV/c^{2});M_{#phi_{2}}^{gen} (GeV/c^{2})",
                   kTHnSparseF, {axisMass, axisPt, axisDeltaM, axisPhi1Mass, axisPhi2Mass});

      registry.add("SparseGen/hSparseAll", "All selected generated four-kaon candidates",
                   kTHnSparseF, {axisMass, axisPt, axisDeltaM, axisPhi1Mass, axisPhi2Mass});

      // 6D THnSparse for QA: (mass, pt, phi1Mass, phi2Mass, Apt, deltaR)
      if (config.mcQAptShare) {
        registry.add("SparseGen/QA/hSparsePhiPhiQA", "Generated 6D histogram;M_{4K};p_{T,4K};M_{#phi_{1}};M_{#phi_{2}};A_{pT};#DeltaR",
                     kTHnSparseF, {axisMass, axisPt, axisPhi1Mass, axisPhi2Mass, configThnAxisA, configThnAxisDeltaRPhi});

        registry.add("SparseGen/QA/hSparsePhiKKQA", "Generated 6D histogram;M_{4K};p_{T,4K};M_{#phi_{1}};M_{#phi_{2}};A_{pT};#DeltaR",
                     kTHnSparseF, {axisMass, axisPt, axisPhi1Mass, axisPhi2Mass, configThnAxisA, configThnAxisDeltaRPhi});

        registry.add("SparseGen/QA/hSparseKKKKQA", "Generated 6D histogram;M_{4K};p_{T,4K};M_{#phi_{1}};M_{#phi_{2}};A_{pT};#DeltaR",
                     kTHnSparseF, {axisMass, axisPt, axisPhi1Mass, axisPhi2Mass, configThnAxisA, configThnAxisDeltaRPhi});

        registry.add("SparseGen/QA/hSparseAllBkgQA", "Generated 6D histogram;M_{4K};p_{T,4K};M_{#phi_{1}};M_{#phi_{2}};A_{pT};#DeltaR",
                     kTHnSparseF, {axisMass, axisPt, axisPhi1Mass, axisPhi2Mass, configThnAxisA, configThnAxisDeltaRPhi});

        registry.add("SparseGen/QA/hSparseAllQA", "Generated 6D histogram;M_{4K};p_{T,4K};M_{#phi_{1}};M_{#phi_{2}};A_{pT};#DeltaR",
                     kTHnSparseF, {axisMass, axisPt, axisPhi1Mass, axisPhi2Mass, configThnAxisA, configThnAxisDeltaRPhi});
      }

      const AxisSpec axisMotherPDG{20001, -10000.5, 10000.5, "Signed common direct mother PDG"};
      registry.add("QA/Gen/hCommonPhiPhiMotherPDG", "Generated common direct mother PDG", kTH1D, {axisMotherPDG});
      registry.add("QA/Gen/hCommonPhiPhiMotherPDGNominal", "Generated common direct mother PDG, nominal pT and deltaM", kTH1D, {axisMotherPDG});
      registry.add("SparseGen/hSparseCommonPhiPhiMother", "Generated common direct mother;M_{4K};p_{T,4K};#DeltaM;PDG",
                   kTHnSparseF, {axisMass, axisPt, axisDeltaM, axisMotherPDG});
      registry.add("SparseGen/hSparseCommonMotherPDGOutside", "Generated out-of-range mother PDG",
                   kTHnSparseF, {axisMass, axisPt, axisDeltaM, AxisSpec{429497, -214748.5, 214748.5}, AxisSpec{19999, -9999.5, 9999.5}});
      // QA Histograms: Generated level
      auto hGenEventQA = registry.add<TH1>("QA/Gen/hEventCutFlow", "Generated event selection cut flow;Cut;Events", kTH1D, {{4, 0.5, 4.5}});
      hGenEventQA->GetXaxis()->SetBinLabel(1, "All MC collisions");
      hGenEventQA->GetXaxis()->SetBinLabel(2, "Generated vertex z selection");
      hGenEventQA->GetXaxis()->SetBinLabel(3, ">=2 K+ and >=2 K- (gen)");
      hGenEventQA->GetXaxis()->SetBinLabel(4, ">=1 selected 4K candidate (gen)");

      registry.add("QA/Gen/hKaonMult", "Generated accepted kaon multiplicity per event;N_{gen}(K^{+});N_{gen}(K^{-})", kTH2D, {{30, -0.5, 29.5}, {30, -0.5, 29.5}});
      registry.add("QA/Gen/hKKMassAll", "Generated K^{+}K^{-} pairs passing passesPhiKinematics;M_{K^{+}K^{-}}^{gen} (GeV/c^{2});Pairs", kTH1D, {{200, 0.9, 1.1}});
      registry.add("QA/Gen/hKKMassTruePhi", "Generated true #phi #rightarrow K^{+}K^{-} pairs;M_{K^{+}K^{-}}^{gen} (GeV/c^{2});Pairs", kTH1D, {{200, 0.9, 1.1}});
      registry.add("QA/Gen/hKKMassComb", "Generated combinatorial K^{+}K^{-} pairs;M_{K^{+}K^{-}}^{gen} (GeV/c^{2});Pairs", kTH1D, {{200, 0.9, 1.1}});
      registry.add("QA/Gen/hPhi1VsPhi2MassBeforeCut", "Generated M_{#phi_{1}} vs M_{#phi_{2}} before cross-pair veto;M_{#phi_{1}}^{gen} (GeV/c^{2});M_{#phi_{2}}^{gen} (GeV/c^{2})", kTH2F, {sparsePhiMassAxis, sparsePhiMassAxis});
      registry.add("QA/Gen/hPhi1VsPhi2MassAfterCut", "Generated M_{#phi_{1}} vs M_{#phi_{2}} after all selections;M_{#phi_{1}}^{gen} (GeV/c^{2});M_{#phi_{2}}^{gen} (GeV/c^{2})", kTH2F, {sparsePhiMassAxis, sparsePhiMassAxis});
      registry.add("QA/Gen/h4KRapidity", "Generated 4K candidate rapidity;y_{4K}^{gen};Candidates", kTH1D, {{160, -0.8, 0.8}});

      auto hGenCatQA = registry.add<TH1>("QA/Gen/hCandidateCategories", "Generated 4K candidate truth classification;Category;Candidates", kTH1D, {{3, 0.5, 3.5}});
      hGenCatQA->GetXaxis()->SetBinLabel(1, "Genuine #phi#phi");
      hGenCatQA->GetXaxis()->SetBinLabel(2, "1 genuine #phi + 1 KK");
      hGenCatQA->GetXaxis()->SetBinLabel(3, "KKKK (0 genuine #phi)");
    }
  }

  template <typename T>
  bool selectionEvent(const T& collision)
  {
    if (config.isSel8 && !collision.sel8()) {
      return false;
    }
    if (!(std::abs(collision.posZ()) < config.vertexZCut)) {
      return false;
    }
    return true;
  }

  bool selectionPID(float nsigmaTPC, float nsigmaTOF, bool hasTOF, int pidStrategy, float ptcand) const
  {
    if (pidStrategy == 2003) {
      constexpr float radius2Max = 2.5f * 2.5f;

      if (!hasTOF) {
        // TPC-only branch
        if (ptcand < 0.5f) {
          return std::abs(nsigmaTPC) < config.cutNsigmaTPC.value;
        } else {
          return nsigmaTPC > -2.0f && nsigmaTPC < config.cutNsigmaTPC.value;
        }
      } else {
        // TPC+TOF branch
        const float radius2 = nsigmaTPC * nsigmaTPC + nsigmaTOF * nsigmaTOF;
        if (!(radius2 < radius2Max)) {
          return false;
        }

        // Circle only below 2 GeV/c
        if (ptcand < 2.0f) {
          return true;
        }

        float slope = 0.0f;
        float intercept = 0.0f;

        if (ptcand < 2.5f) {
          slope = 1.29f;
          intercept = 3.34f;
        } else if (ptcand < 3.0f) {
          slope = 0.94f;
          intercept = 2.45f;
        } else if (ptcand < 4.0f) {
          slope = 0.62f;
          intercept = 1.55f;
        } else if (ptcand < 5.0f) {
          slope = 0.32f;
          intercept = 1.45f;
        } else if (ptcand < 7.0f) {
          slope = 0.22f;
          intercept = 1.35f;
        } else {
          slope = 0.10f;
          intercept = 1.25f;
        }

        return nsigmaTPC < slope * nsigmaTOF + intercept;
      }
    }

    return false;
  }

  template <typename T>
  bool selectionTrack(const T& candidate)
  {
    if (config.isGlobalTrack && !candidate.isGlobalTrack()) {
      return false;
    }
    if (config.isPVContributor && !candidate.isPVContributor()) {
      return false;
    }
    if (!(candidate.pt() > config.minKaonPt.value && candidate.pt() <= config.maxKaonPt.value &&
          std::abs(candidate.eta()) < config.trackEtaCut.value &&
          std::abs(candidate.dcaXY()) < config.cutDCAxy.value &&
          std::abs(candidate.dcaZ()) < config.cutDCAz.value)) {
      return false;
    }
    if ((config.requireTPCFound.value && candidate.tpcNClsFound() <= config.cfgTPCclusters.value) ||
        (config.requireTPCCrossedRows.value && candidate.tpcNClsCrossedRows() <= config.cfgTPCclusters.value) ||
        candidate.itsNCls() <= config.cfgITSclusters.value) {
      return false;
    }
    return true;
  }

  template <typename T>
  bool selectionSkimPID(const T& candidate)
  {
    if (!(std::abs(candidate.tpcNSigmaKa()) < config.skimTPCPreSel.value)) {
      return false;
    }
    if (config.applySkimPID.value) {
      if (!(std::abs(candidate.tpcNSigmaKa()) < config.skimTPCNsigma.value)) {
        return false;
      }
      if (candidate.hasTOF() &&
          !(candidate.beta() > config.skimTOFBetaMin.value &&
            std::abs(candidate.tofNSigmaKa()) < config.skimTOFNsigma.value)) {
        return false;
      }
    }
    if (config.isApplyITSPIDselection.value) {
      const auto nSigmaITS = itsResponse.nSigmaITS<o2::track::PID::Kaon>(candidate);
      if (!(nSigmaITS > -3.f && nSigmaITS < 3.f)) {
        return false;
      }
    }
    return true;
  }

  bool passesPhiKinematics(const KaonVector& phi) const
  {
    return phi.M() > config.minPhiMass.value && phi.M() < config.maxPhiMass.value &&
           phi.Pt() >= config.minPhiPt.value && phi.Pt() <= config.maxPhiPt.value;
  }

  bool passesResponsePhi(const KaonVector& phi) const
  {
    return passesPhiKinematics(phi) &&
           phi.M() >= config.minPhiMassForDoublePhi.value &&
           phi.M() <= config.maxPhiMassForDoublePhi.value;
  }

  bool passesMotherRapidity(double rapidity) const
  {
    return std::isfinite(rapidity) && (cfgResponseYMax.value < 0.f || std::abs(rapidity) < cfgResponseYMax.value);
  }

  bool passesResponsePair(const KaonVector& kp1, const KaonVector& km1,
                          const KaonVector& kp2, const KaonVector& km2,
                          const KaonVector& p1, const KaonVector& p2,
                          const KaonVector& parent) const
  {
    if (!passesResponsePhi(p1) || !passesResponsePhi(p2) || !passesMotherRapidity(parent.Rapidity())) {
      return false;
    }
    if (parent.Pt() <= config.minDoublePhiPtRec.value || parent.Pt() > config.maxDoublePhiPtRec.value) {
      return false;
    }
    if (cfgResponseCrossPairRejection.value) {
      const double m1 = (kp1 + km2).M();
      const double m2 = (kp2 + km1).M();
      if (m1 > cfgResponseCrossPhiLow.value && m1 < cfgResponseCrossPhiHigh.value &&
          m2 > cfgResponseCrossPhiLow.value && m2 < cfgResponseCrossPhiHigh.value &&
          std::hypot(m1 - o2::constants::physics::MassPhi, m2 - o2::constants::physics::MassPhi) <
            std::hypot(p1.M() - o2::constants::physics::MassPhi, p2.M() - o2::constants::physics::MassPhi)) {
        return false;
      }
    }
    return true;
  }

  // Returns the MC globalIndex of the mother phi (PDG 333) if the kaon comes from a true phi -> K+K- decay, else -1
  static ParticleId getTruePhiMotherId(const aod::McParticle& mcKaon)
  {
    for (const auto& mother : mcKaon.mothers_as<aod::McParticles>()) {
      if (mother.pdgCode() == o2::constants::physics::kPhi) {
        const auto daughters = mother.daughters_as<aod::McParticles>();
        if (daughters.size() == 2) {
          bool hasKp = false;
          bool hasKm = false;
          for (const auto& d : daughters) {
            if (d.pdgCode() == PDG_t::kKPlus) {
              hasKp = true;
            } else if (d.pdgCode() == -PDG_t::kKPlus) {
              hasKm = true;
            }
          }
          if (hasKp && hasKm) {
            return mother.globalIndex();
          }
        }
      }
    }
    return -1;
  }

  // Truth is attached after selection, never used to veto reconstructed candidates.
  static void attachTruth(KaonCandidate& cand, const aod::McParticle& particle)
  {
    cand.mcParticleId = particle.globalIndex();
    cand.phiMotherId = getTruePhiMotherId(particle);
    if (cand.phiMotherId < 0) {
      return;
    }
    for (const auto& phi : particle.mothers_as<aod::McParticles>()) {
      if (phi.globalIndex() != cand.phiMotherId) {
        continue;
      }
      for (const auto& mother : phi.mothers_as<aod::McParticles>()) {
        const auto entry = std::make_pair(static_cast<ParticleId>(mother.globalIndex()), static_cast<int>(mother.pdgCode()));
        if (std::find(cand.phiParents.begin(), cand.phiParents.end(), entry) == cand.phiParents.end()) {
          cand.phiParents.push_back(entry);
        }
      }
    }
  }

  static bool fourDistinctTrueKaons(const KaonCandidate& kp1, const KaonCandidate& km1,
                                    const KaonCandidate& kp2, const KaonCandidate& km2)
  {
    const auto a = kp1.mcParticleId;
    const auto b = km1.mcParticleId;
    const auto c = kp2.mcParticleId;
    const auto d = km2.mcParticleId;
    return a >= 0 && b >= 0 && c >= 0 && d >= 0 &&
           a != b && a != c && a != d && b != c && b != d && c != d;
  }

  // Compare global mother IDs, not PDG codes: equal species alone is not a common mother.
  static std::vector<int> commonPhiMotherPDGs(const KaonCandidate& phi1Kaon, const KaonCandidate& phi2Kaon)
  {
    std::vector<int> result;
    for (const auto& mother1 : phi1Kaon.phiParents) {
      for (const auto& mother2 : phi2Kaon.phiParents) {
        if (mother1.first == mother2.first) {
          result.push_back(mother1.second);
        }
      }
    }
    return result;
  }

  // Reconstructed-level process function
  void processReco(CollisionsMC::iterator const& collision, TracksMC const& tracks,
                   aod::McParticles const& /*mcParticles*/)
  {
    registry.fill(HIST("QA/Event/hEventCutFlow"), 1);
    registry.fill(HIST("QA/Event/hVertexZBefore"), collision.posZ());
    if (!selectionEvent(collision)) {
      return;
    }
    registry.fill(HIST("QA/Event/hEventCutFlow"), 2);
    registry.fill(HIST("QA/Event/hVertexZAfter"), collision.posZ());

    std::vector<KaonCandidate> kPlusList;
    std::vector<KaonCandidate> kMinusList;

    for (const auto& track : tracks) {
      registry.fill(HIST("QA/Track/hTrackCutFlow"), 1);
      if (track.sign() == 0 || !selectionTrack(track)) {
        continue;
      }
      registry.fill(HIST("QA/Track/hTrackCutFlow"), 2);
      if (!selectionSkimPID(track)) {
        continue;
      }
      registry.fill(HIST("QA/Track/hTrackCutFlow"), 3);
      if (!selectionPID(track.tpcNSigmaKa(), track.tofNSigmaKa(), track.hasTOF(), config.PIDStrategy, track.pt())) {
        continue;
      }
      registry.fill(HIST("QA/Track/hTrackCutFlow"), 4);

      KaonCandidate cand{};
      cand.p4 = KaonVector{track.px(), track.py(), track.pz(), o2::constants::physics::MassKPlus};
      // No truth gate. Unknown, misidentified and wrong-collision tracks remain in data-like spectra.
      if (track.has_mcParticle()) {
        const auto mcKaon = track.mcParticle();
        if (collision.has_mcCollision() &&
            mcKaon.mcCollisionId() == collision.mcCollisionId() &&
            mcKaon.pdgCode() == track.sign() * PDG_t::kKPlus) {
          attachTruth(cand, mcKaon);
          registry.fill(HIST("QA/Track/hTrackCutFlow"), 5);
          if (cand.phiMotherId >= 0) {
            registry.fill(HIST("QA/Track/hTrackCutFlow"), 6);
          }
        }
      }

      // Track & PID QA histograms
      registry.fill(HIST("QA/Track/hKaonPt"), track.pt());
      registry.fill(HIST("QA/Track/hKaonEta"), track.eta());
      registry.fill(HIST("QA/Track/hKaonPhi"), track.phi());
      registry.fill(HIST("QA/Track/hDCAxyVsPt"), track.pt(), track.dcaXY());
      registry.fill(HIST("QA/Track/hDCAzVsPt"), track.pt(), track.dcaZ());
      registry.fill(HIST("QA/Track/hTPCClusters"), track.tpcNClsFound());
      registry.fill(HIST("QA/Track/hITSClusters"), track.itsNCls());
      registry.fill(HIST("QA/PID/hNSigmaTPCVsPt"), track.pt(), track.tpcNSigmaKa());
      if (track.hasTOF()) {
        registry.fill(HIST("QA/PID/hNSigmaTOFVsPt"), track.pt(), track.tofNSigmaKa());
        registry.fill(HIST("QA/PID/hNSigmaTPCVsTOF"), track.tofNSigmaKa(), track.tpcNSigmaKa(), track.pt());
      }

      if (track.sign() > 0) {
        kPlusList.push_back(std::move(cand));
      } else {
        kMinusList.push_back(std::move(cand));
      }
    }

    registry.fill(HIST("QA/Event/hKaonMult"), kPlusList.size(), kMinusList.size());

    if (kPlusList.size() < 2 || kMinusList.size() < 2) {
      return;
    }
    registry.fill(HIST("QA/Event/hEventCutFlow"), 3);

    // Cache accepted KK pairs once, as in opti5. Keep both allowed pairings
    // of the same four reconstructed tracks because the data veto is disabled.
    struct PhiCandidate {
      std::size_t plusIndex{0};
      std::size_t minusIndex{0};
      KaonVector p4;
    };
    std::vector<PhiCandidate> phiCandidates;
    for (std::size_t ip = 0; ip < kPlusList.size(); ++ip) {
      for (std::size_t im = 0; im < kMinusList.size(); ++im) {
        const auto pKK = kPlusList[ip].p4 + kMinusList[im].p4;
        if (!passesPhiKinematics(pKK)) {
          continue;
        }
        registry.fill(HIST("QA/Pair/hKKMassAll"), pKK.M());
        const bool isTruePhi = (kPlusList[ip].phiMotherId >= 0) &&
                               (kPlusList[ip].phiMotherId == kMinusList[im].phiMotherId);
        if (isTruePhi) {
          registry.fill(HIST("QA/Pair/hKKMassTruePhi"), pKK.M());
        } else {
          registry.fill(HIST("QA/Pair/hKKMassComb"), pKK.M());
        }
        if (passesResponsePhi(pKK)) {
          phiCandidates.push_back({.plusIndex = ip, .minusIndex = im, .p4 = pKK});
        }
      }
    }

    bool hasAnyCandidate = false;
    bool hasNominalCandidate = false;
    for (std::size_t i1 = 0; i1 < phiCandidates.size(); ++i1) {
      const auto& phi1 = phiCandidates[i1];
      const auto& kp1 = kPlusList[phi1.plusIndex];
      const auto& km1 = kMinusList[phi1.minusIndex];
      const auto& p1 = phi1.p4;
      for (std::size_t i2 = i1 + 1; i2 < phiCandidates.size(); ++i2) {
        const auto& phi2 = phiCandidates[i2];
        // Reject shared reconstructed tracks, never shared MC labels.
        if (phi1.plusIndex == phi2.plusIndex || phi1.minusIndex == phi2.minusIndex) {
          continue;
        }
        const auto& kp2 = kPlusList[phi2.plusIndex];
        const auto& km2 = kMinusList[phi2.minusIndex];
        const auto& p2 = phi2.p4;
        const auto parent = p1 + p2;
        if (passesMotherRapidity(parent.Rapidity()) &&
            parent.Pt() >= config.minDoublePhiPtRec.value &&
            parent.Pt() <= config.maxDoublePhiPtRec.value) {
          registry.fill(HIST("QA/Pair/hPhi1VsPhi2MassBeforeCut"), p1.M(), p2.M());
        }

        if (!passesResponsePair(kp1.p4, km1.p4, kp2.p4, km2.p4, p1, p2, parent)) {
          continue;
        }

        hasAnyCandidate = true;
        registry.fill(HIST("QA/Pair/hPhi1VsPhi2MassAfterCut"), p1.M(), p2.M());
        registry.fill(HIST("QA/Pair/h4KRapidity"), parent.Rapidity());

        // Truth check for genuine phi (PDG 333 -> K+ K-) in each pair
        const bool pair1IsGenuinePhi = (kp1.phiMotherId >= 0) && (kp1.phiMotherId == km1.phiMotherId);
        const bool pair2IsGenuinePhi = (kp2.phiMotherId >= 0) && (kp2.phiMotherId == km2.phiMotherId) &&
                                       (kp2.phiMotherId != kp1.phiMotherId);

        const double mass4K = parent.M();
        const double pt4K = parent.Pt();
        const double phi1Mass = p1.M();
        const double phi2Mass = p2.M();
        const double deltaM = std::hypot(phi1Mass - mPhiPDG, phi2Mass - mPhiPDG);

        const auto phiPtAsymmetry = [](const auto& phi1, const auto& phi2) -> double {
          const double sumPt = phi1.Pt() + phi2.Pt();
          if (sumPt <= 0.) {
            return -1.;
          }

          return std::abs(phi1.Pt() - phi2.Pt()) / sumPt;
        };

        const auto deltaR = [](double phi1, double eta1, double phi2, double eta2) {
          const double dphi = std::abs(TVector2::Phi_mpi_pi(phi1 - phi2));
          const double deta = eta1 - eta2;
          return std::sqrt(dphi * dphi + deta * deta);
        };

        const double phiPtAsym = phiPtAsymmetry(p1, p2);
        const double dRphi = deltaR(p1.Phi(), p1.Eta(), p2.Phi(), p2.Eta());

        registry.fill(HIST("Sparse/hSparseAll"), mass4K, pt4K, deltaM, phi1Mass, phi2Mass);
        if (config.mcQAptShare) {
          registry.fill(HIST("Sparse/QA/hSparseAllQA"), mass4K, pt4K, phi1Mass, phi2Mass, phiPtAsym, dRphi);
        }

        const bool nominal = pt4K > 9. && deltaM < 0.005;
        hasNominalCandidate = hasNominalCandidate || nominal;
        const bool allTrueDistinct = fourDistinctTrueKaons(kp1, km1, kp2, km2);

        if (allTrueDistinct && pair1IsGenuinePhi && pair2IsGenuinePhi) {
          registry.fill(HIST("QA/Pair/hCandidateCategories"), 1);
          registry.fill(HIST("Sparse/hSparsePhiPhi"), mass4K, pt4K, deltaM, phi1Mass, phi2Mass);
          if (config.mcQAptShare) {
            registry.fill(HIST("Sparse/QA/hSparsePhiPhiQA"), mass4K, pt4K, phi1Mass, phi2Mass, phiPtAsym, dRphi);
          }
          const auto mothers = commonPhiMotherPDGs(kp1, kp2);
          registry.fill(HIST("QA/Pair/hPhiPhiMotherStatus"), mothers.empty() ? 1 : (mothers.size() == 1 ? 2 : 3));
          for (const int pdg : mothers) {
            registry.fill(HIST("QA/Pair/hCommonPhiPhiMotherPDG"), pdg);
            if (nominal) {
              registry.fill(HIST("QA/Pair/hCommonPhiPhiMotherPDGNominal"), pdg);
            }
            registry.fill(HIST("Sparse/hSparseCommonPhiPhiMother"), mass4K, pt4K, deltaM, pdg);
            if (pdg < -10000 || pdg > 10000) {
              registry.fill(HIST("Sparse/hSparseCommonMotherPDGOutside"), mass4K, pt4K, deltaM, pdg / 10000, pdg % 10000);
            }
          }
        } else {
          registry.fill(HIST("Sparse/hSparseAllBkg"), mass4K, pt4K, deltaM, phi1Mass, phi2Mass);
          if (config.mcQAptShare) {
            registry.fill(HIST("Sparse/QA/hSparseAllBkgQA"), mass4K, pt4K, phi1Mass, phi2Mass, phiPtAsym, dRphi);
          }
          if (!allTrueDistinct) {
            registry.fill(HIST("QA/Pair/hCandidateCategories"), 4);
            registry.fill(HIST("Sparse/hSparseRemaining"), mass4K, pt4K, deltaM, phi1Mass, phi2Mass);
          } else if (pair1IsGenuinePhi || pair2IsGenuinePhi) {
            registry.fill(HIST("QA/Pair/hCandidateCategories"), 2);
            registry.fill(HIST("Sparse/hSparsePhiKK"), mass4K, pt4K, deltaM, phi1Mass, phi2Mass);
            if (config.mcQAptShare) {
              registry.fill(HIST("Sparse/QA/hSparsePhiKKQA"), mass4K, pt4K, phi1Mass, phi2Mass, phiPtAsym, dRphi);
            }
          } else {
            registry.fill(HIST("QA/Pair/hCandidateCategories"), 3);
            registry.fill(HIST("Sparse/hSparseKKKK"), mass4K, pt4K, deltaM, phi1Mass, phi2Mass);
            if (config.mcQAptShare) {
              registry.fill(HIST("Sparse/QA/hSparseKKKKQA"), mass4K, pt4K, phi1Mass, phi2Mass, phiPtAsym, dRphi);
            }
          }
        }
      }
    }

    if (hasAnyCandidate) {
      registry.fill(HIST("QA/Event/hEventCutFlow"), 4);
    }
    if (hasNominalCandidate) {
      registry.fill(HIST("QA/Event/hEventCutFlow"), 5);
    }
  }
  PROCESS_SWITCH(PhiPhiMCTrigger, processReco, "Fill reconstructed-level 4K THnSparse histograms", true);

  // Independent generated fiducial reference, not an efficiency denominator.
  // No PID, no reconstructed-event requirement. Keep primary kaons and direct phi daughters.
  void processGen(aod::McCollisions::iterator const& mcCollision, aod::McParticles const& mcParticles)
  {
    registry.fill(HIST("QA/Gen/hEventCutFlow"), 1);
    if (!(std::abs(mcCollision.posZ()) < config.vertexZCut.value)) {
      return;
    }
    registry.fill(HIST("QA/Gen/hEventCutFlow"), 2);

    std::vector<KaonCandidate> genKPlusList;
    std::vector<KaonCandidate> genKMinusList;

    for (const auto& mcParticle : mcParticles) {
      if (mcParticle.mcCollisionId() != mcCollision.globalIndex()) {
        continue;
      }
      const int pdg = mcParticle.pdgCode();
      if (std::abs(pdg) != PDG_t::kKPlus) {
        continue;
      }
      const ParticleId phiMotherId = getTruePhiMotherId(mcParticle);
      if (!mcParticle.isPhysicalPrimary() && phiMotherId < 0) {
        continue;
      }
      const double pt = mcParticle.pt();
      const double eta = mcParticle.eta();
      if (!(pt > config.minKaonPt.value && pt <= config.maxKaonPt.value && std::abs(eta) < config.trackEtaCut.value)) {
        continue;
      }

      KaonCandidate cand{};
      cand.p4 = KaonVector{mcParticle.px(), mcParticle.py(), mcParticle.pz(), o2::constants::physics::MassKPlus};
      attachTruth(cand, mcParticle);

      if (pdg > 0) {
        genKPlusList.push_back(std::move(cand));
      } else {
        genKMinusList.push_back(std::move(cand));
      }
    }

    registry.fill(HIST("QA/Gen/hKaonMult"), genKPlusList.size(), genKMinusList.size());

    if (genKPlusList.size() < 2 || genKMinusList.size() < 2) {
      return;
    }
    registry.fill(HIST("QA/Gen/hEventCutFlow"), 3);

    // Single K+K- pair QA at generated level
    for (std::size_t ip = 0; ip < genKPlusList.size(); ++ip) {
      for (std::size_t im = 0; im < genKMinusList.size(); ++im) {
        const auto pKK = genKPlusList[ip].p4 + genKMinusList[im].p4;
        if (!passesPhiKinematics(pKK)) {
          continue;
        }
        registry.fill(HIST("QA/Gen/hKKMassAll"), pKK.M());
        const bool isTruePhi = (genKPlusList[ip].phiMotherId >= 0) &&
                               (genKPlusList[ip].phiMotherId == genKMinusList[im].phiMotherId);
        if (isTruePhi) {
          registry.fill(HIST("QA/Gen/hKKMassTruePhi"), pKK.M());
        } else {
          registry.fill(HIST("QA/Gen/hKKMassComb"), pKK.M());
        }
      }
    }

    // Build unique unordered pairs of generated (K+K-)_1 and (K+K-)_2 using 4 distinct MC particles
    bool hasAnyGenCandidate = false;

    for (std::size_t i1 = 0; i1 < genKPlusList.size(); ++i1) {
      for (std::size_t j1 = 0; j1 < genKMinusList.size(); ++j1) {
        const auto& kp1 = genKPlusList[i1];
        const auto& km1 = genKMinusList[j1];
        const auto p1 = kp1.p4 + km1.p4;
        if (!passesResponsePhi(p1)) {
          continue;
        }

        for (std::size_t i2 = i1 + 1; i2 < genKPlusList.size(); ++i2) {
          const auto& kp2 = genKPlusList[i2];
          for (std::size_t j2 = 0; j2 < genKMinusList.size(); ++j2) {
            if (j2 == j1) {
              continue;
            }
            const auto& km2 = genKMinusList[j2];
            const auto p2 = kp2.p4 + km2.p4;
            if (!passesResponsePhi(p2)) {
              continue;
            }

            const auto parent = p1 + p2;
            if (passesMotherRapidity(parent.Rapidity()) &&
                parent.Pt() >= config.minDoublePhiPtRec.value &&
                parent.Pt() <= config.maxDoublePhiPtRec.value) {
              registry.fill(HIST("QA/Gen/hPhi1VsPhi2MassBeforeCut"), p1.M(), p2.M());
            }

            if (!passesResponsePair(kp1.p4, km1.p4, kp2.p4, km2.p4, p1, p2, parent)) {
              continue;
            }

            hasAnyGenCandidate = true;
            registry.fill(HIST("QA/Gen/hPhi1VsPhi2MassAfterCut"), p1.M(), p2.M());
            registry.fill(HIST("QA/Gen/h4KRapidity"), parent.Rapidity());

            const bool pair1IsGenuinePhi = (kp1.phiMotherId >= 0) && (kp1.phiMotherId == km1.phiMotherId);
            const bool pair2IsGenuinePhi = (kp2.phiMotherId >= 0) && (kp2.phiMotherId == km2.phiMotherId) &&
                                           (kp2.phiMotherId != kp1.phiMotherId);

            const double mass4K = parent.M();
            const double pt4K = parent.Pt();
            const double phi1Mass = p1.M();
            const double phi2Mass = p2.M();
            const double deltaM = std::hypot(phi1Mass - mPhiPDG, phi2Mass - mPhiPDG);

            const auto phiPtAsymmetry = [](const auto& phi1, const auto& phi2) -> double {
              const double sumPt = phi1.Pt() + phi2.Pt();
              if (sumPt <= 0.) {
                return -1.;
              }

              return std::abs(phi1.Pt() - phi2.Pt()) / sumPt;
            };

            const auto deltaR = [](double phi1, double eta1, double phi2, double eta2) {
              const double dphi = std::abs(TVector2::Phi_mpi_pi(phi1 - phi2));
              const double deta = eta1 - eta2;
              return std::sqrt(dphi * dphi + deta * deta);
            };

            const double phiPtAsym = phiPtAsymmetry(p1, p2);
            const double dRphi = deltaR(p1.Phi(), p1.Eta(), p2.Phi(), p2.Eta());

            registry.fill(HIST("SparseGen/hSparseAll"), mass4K, pt4K, deltaM, phi1Mass, phi2Mass);
            if (config.mcQAptShare) {
              registry.fill(HIST("SparseGen/QA/hSparseAllQA"), mass4K, pt4K, phi1Mass, phi2Mass, phiPtAsym, dRphi);
            }

            if (pair1IsGenuinePhi && pair2IsGenuinePhi) {
              registry.fill(HIST("QA/Gen/hCandidateCategories"), 1);
              for (const int pdg : commonPhiMotherPDGs(kp1, kp2)) {
                registry.fill(HIST("QA/Gen/hCommonPhiPhiMotherPDG"), pdg);
                if (pt4K > 9. && deltaM < 0.005) {
                  registry.fill(HIST("QA/Gen/hCommonPhiPhiMotherPDGNominal"), pdg);
                }
                registry.fill(HIST("SparseGen/hSparseCommonPhiPhiMother"), mass4K, pt4K, deltaM, pdg);
                if (pdg < -10000 || pdg > 10000) {
                  registry.fill(HIST("SparseGen/hSparseCommonMotherPDGOutside"), mass4K, pt4K, deltaM, pdg / 10000, pdg % 10000);
                }
              }
              registry.fill(HIST("SparseGen/hSparsePhiPhi"), mass4K, pt4K, deltaM, phi1Mass, phi2Mass);
              if (config.mcQAptShare) {
                registry.fill(HIST("SparseGen/QA/hSparsePhiPhiQA"), mass4K, pt4K, phi1Mass, phi2Mass, phiPtAsym, dRphi);
              }
            } else {
              registry.fill(HIST("SparseGen/hSparseAllBkg"), mass4K, pt4K, deltaM, phi1Mass, phi2Mass);
              if (config.mcQAptShare) {
                registry.fill(HIST("SparseGen/QA/hSparseAllBkgQA"), mass4K, pt4K, phi1Mass, phi2Mass, phiPtAsym, dRphi);
              }

              if (pair1IsGenuinePhi || pair2IsGenuinePhi) {
                registry.fill(HIST("QA/Gen/hCandidateCategories"), 2);
                registry.fill(HIST("SparseGen/hSparsePhiKK"), mass4K, pt4K, deltaM, phi1Mass, phi2Mass);
                if (config.mcQAptShare) {
                  registry.fill(HIST("SparseGen/QA/hSparsePhiKKQA"), mass4K, pt4K, phi1Mass, phi2Mass, phiPtAsym, dRphi);
                }
              } else {
                registry.fill(HIST("QA/Gen/hCandidateCategories"), 3);
                registry.fill(HIST("SparseGen/hSparseKKKK"), mass4K, pt4K, deltaM, phi1Mass, phi2Mass);
                if (config.mcQAptShare) {
                  registry.fill(HIST("SparseGen/QA/hSparseKKKKQA"), mass4K, pt4K, phi1Mass, phi2Mass, phiPtAsym, dRphi);
                }
              }
            }
          }
        }
      }
    }

    if (hasAnyGenCandidate) {
      registry.fill(HIST("QA/Gen/hEventCutFlow"), 4);
    }
  }
  PROCESS_SWITCH(PhiPhiMCTrigger, processGen, "Fill generated-level 4K THnSparse histograms", true);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<PhiPhiMCTrigger>(cfgc, TaskName{"phiphimctrigger"})};
}
