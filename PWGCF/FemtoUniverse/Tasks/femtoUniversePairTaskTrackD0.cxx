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

/// \file femtoUniversePairTaskTrackD0.cxx
/// \brief Tasks that reads the track tables and D0/D0bar mesons and build track-D0 pairs
/// \author Katarzyna Gwiździel, WUT Warsaw, katarzyna.gwizdziel@cern.ch

#include "PWGCF/FemtoUniverse/Core/FemtoUniverseAngularContainer.h"
#include "PWGCF/FemtoUniverse/Core/FemtoUniverseDetaDphiStar.h"
#include "PWGCF/FemtoUniverse/Core/FemtoUniverseEfficiencyCalculator.h"
#include "PWGCF/FemtoUniverse/Core/FemtoUniverseEventHisto.h"
#include "PWGCF/FemtoUniverse/Core/FemtoUniversePairCleaner.h"
#include "PWGCF/FemtoUniverse/Core/FemtoUniverseParticleHisto.h"
#include "PWGCF/FemtoUniverse/Core/FemtoUniverseSoftPionRemoval.h"
#include "PWGCF/FemtoUniverse/Core/FemtoUniverseTrackSelection.h"
#include "PWGCF/FemtoUniverse/DataModel/FemtoDerived.h"
#include "PWGHF/Core/DecayChannels.h"
#include "PWGHF/Core/SelectorCuts.h"

#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoA.h>
#include <Framework/ASoAHelpers.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/BinningPolicy.h>
#include <Framework/Configurable.h>
#include <Framework/Expressions.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/SliceCache.h>
#include <Framework/runDataProcessing.h>
#include <ReconstructionDataFormats/PID.h>

#include <TH1.h>
#include <THnSparse.h>
#include <TPDGCode.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <numeric>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::analysis;
using namespace o2::analysis::femto_universe;
using namespace o2::analysis::femto_universe::efficiency;
using namespace o2::constants::physics;
using namespace o2::constants::math;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::soa;

namespace
{
const int8_t genPromptD0 = 1;
const int8_t genNonPromptD0 = 2;

enum AdditionalTrackCut : int {
  kNoCut = 0,
  kTpcCls = 1,
  kTpcCrossedRows = 2,
  kItsCls = 3,
  kDCAxy = 4
};
} // namespace

struct FemtoUniversePairTaskTrackD0 {

  Service<o2::framework::O2DatabasePDG> pdgMC{};

  using FemtoFullParticles = soa::Join<aod::FDParticles, aod::FDExtParticles>;
  using FemtoFullSigmaParticles = soa::Join<aod::FDParticles, aod::FDExtParticles, aod::FDSigmaParticles>;
  SliceCache cache;
  Preslice<FemtoFullParticles> perCol = aod::femtouniverseparticle::fdCollisionId;
  Preslice<FemtoFullSigmaParticles> perColFullSigma = aod::femtouniverseparticle::fdCollisionId;

  using FemtoMcParticles = soa::Join<aod::FDParticles, aod::FDExtParticles, aod::FDMCLabels>;
  Preslice<FemtoMcParticles> perColMc = aod::femtouniverseparticle::fdCollisionId;

  /// Table for both particles
  struct : o2::framework::ConfigurableGroup {
    Configurable<bool> confIsMC{"confIsMC", false, "Enable additional Histogramms in the case of a MonteCarlo Run"};
    Configurable<bool> confIsDebug{"confIsDebug", true, "Enable filling additional histograms for track and D0"};
    Configurable<bool> confUse3D{"confUse3D", false, "Enable three dimensional histogramms (to be used only for analysis with high statistics): k* vs mT vs multiplicity"};
    Configurable<int> confPhiBins{"confPhiBins", 29, "Number of phi bins in deta dphi"};
    Configurable<int> confEtaBins{"confEtaBins", 29, "Number of eta bins in deta dphi"};
    ConfigurableAxis confDeltaEtaAxis{"confDeltaEtaAxis", {100, -0.15, 0.15}, "DeltaEta"};
    ConfigurableAxis confDeltaPhiStarAxis{"confDeltaPhiStarAxis", {100, -0.15, 0.15}, "DeltaPhiStar"};
    ConfigurableAxis confNSigmaTPCTOFAxis{"confNSigmaTPCTOFAxis", {200, -4.975, 5.025}, "Binning and range for nSigma axis"};
    ConfigurableAxis confNSigmaCombAxis{"confNSigmaCombAxis", {200, 0.0, 5.025}, "Binning and range for nSigma axis"};
  } ConfBothTracks;

  /// Particle 1 --- IDENTIFIED TRACK
  struct : o2::framework::ConfigurableGroup {
    Configurable<int> confTrkPdgCode{"confTrkPdgCode", 2212, "PDG code of the track"};
    Configurable<int> confTrkSign{"confTrkSign", 1, "Track sign"};
    Configurable<bool> confTrkSignCheck{"confTrkSignCheck", true, "Enable sign check for track"};
    Configurable<bool> confIsTrackIdentified{"confIsTrackIdentified", true, "Enable PID for the track"};
    Configurable<float> confTrkPtMin{"confTrkPtMin", 0.4, "Low pT cut of the track"};
    Configurable<float> confTrkPtMax{"confTrkPtMax", 2.5, "High pT cut of the track"};
    Configurable<float> confTrkEtaMax{"confTrkEtaMax", 0.8, "Max. pseudorapidity of the track"};
    // Particle identification
    Configurable<bool> confUsePtThresholdForPid{"confUsePtThresholdForPid", false, "Use pT threshold instead of p for the TPC/TOF PID"};
    Configurable<float> minMomPidTpcTofProton{"minMomPidTpcTofProton", 0.8, "Momentum threshold for change of the PID method (from using TPC to TPC and TOF)."};
    Configurable<float> minMomPidTpcTofPion{"minMomPidTpcTofPion", 0.7, "Momentum threshold for change of the PID method (from using TPC to TPC and TOF)."};
    Configurable<float> minMomPidTpcTofKaon{"minMomPidTpcTofKaon", 0.5, "Momentum threshold for change of the PID method (from using TPC to TPC and TOF)."};
    // Configurables with nSigma values for particle selection
    Configurable<float> confNsigmaCombinedProton{"confNsigmaCombinedProton", 3.0, "TPC and TOF Proton Sigma (combined)"};
    Configurable<float> confNsigmaTPCProton{"confNsigmaTPCProton", 3.0, "TPC Proton Sigma"};
    Configurable<float> confNsigmaCombinedPion{"confNsigmaCombinedPion", 3.0, "TPC and TOF Pion Sigma (combined)"};
    Configurable<float> confNsigmaTPCPion{"confNsigmaTPCPion", 3.0, "TPC Pion Sigma"};
    Configurable<float> confNsigmaCombinedKaon{"confNsigmaCombinedKaon", 3.0, "TPC and TOF Kaon Sigma (combined)"};
    Configurable<float> confNsigmaTPCKaon{"confNsigmaTPCKaon", 3.0, "TPC Kaon Sigma"};
    // Configurable with nSigma values for protons rejection
    Configurable<float> confNsigmaTPCPrRejectPiNsigma{"confNsigmaTPCPrRejectPiNsigma", 3.0, "Reject if a proton could be a pion within a givien TPC nSigma value"};
    Configurable<float> confNsigmaTPCPrRejectKaNsigma{"confNsigmaTPCPrRejectKaNsigma", 2.0, "Reject if a proton could be a kaon within a givien TPC nSigma value"};
    Configurable<float> confNsigmaCombPrRejectPiNsigma{"confNsigmaCombPrRejectPiNsigma", 4.2, "Reject if a proton could be a pion within a givien nSigma comb. value"};
    Configurable<float> confNsigmaCombPrRejectKaNsigma{"confNsigmaCombPrRejectKaNsigma", 2.8, "Reject if a proton could be a kaon within a givien nSigma comb. value"};
    // Configurable with nSigma values for kaons rejection
    Configurable<float> confNsigmaTPCKaRejectPiNsigma{"confNsigmaTPCKaRejectPiNsigma", 1.0, "Reject if a kaon could be a pion within a given TPC nSigma value"};
    Configurable<float> confNsigmaTPCKaRejectPrNsigma{"confNsigmaTPCKaRejectPrNsigma", 2.0, "Reject if a kaon could be a proton within a given TPC nSigma value"};
    Configurable<float> confNsigmaCombKaRejectPiNsigma{"confNsigmaCombKaRejectPiNsigma", 1.4, "Reject if a kaon could be a pion within a given comb. nSigma value"};
    Configurable<float> confNsigmaCombKaRejectPrNsigma{"confNsigmaCombKaRejectPrNsigma", 2.8, "Reject if a kaon could be a proton within a given comb. nSigma value"};
    // Configurables with nSigma values for pions rejection
    Configurable<float> confNsigmaTPCPiRejectKaNsigma{"confNsigmaTPCPiRejectKaNsigma", 2.0, "Reject if a pion could be a kaon within a givien TPC nSigma value"};
    Configurable<float> confNsigmaTPCPiRejectPrNsigma{"confNsigmaTPCPiRejectPrNsigma", 2.0, "Reject if a pion could be a proton within a givien TPC nSigma value"};
    Configurable<float> confNsigmaCombPiRejectKaNsigma{"confNsigmaCombPiRejectKaNsigma", 2.8, "Reject if a pion could be a kaon within a givien comb. nSigma value"};
    Configurable<float> confNsigmaCombPiRejectPrNsigma{"confNsigmaCombPiRejectPrNsigma", 2.8, "Reject if a pion could be a proton within a givien comb. nSigma value"};
    // Configurable to enable particle rejection
    Configurable<bool> confDoPartNsigmaRejection{"confDoPartNsigmaRejection", false, "Enable particle nSigma rejection"};
    // Configurables to set up track selection
    Configurable<int> confTrkAdditionalCut{"confTrkAdditionalCut", 0, "Additional track cut: 0=none, 1=TPC clusters, 2=TPC crossed rows, 3=ITS clusters, 4=DCAxy"};
    Configurable<int> confTrkMinTpcCls{"confTrkMinTpcCls", 70, "Minimum number of found TPC clusters"};
    Configurable<int> confTrkMinTpcCRows{"confTrkMinTpcCRows", 80, "Minimum number of TPC crossed rows"};
    Configurable<int> confTrkMinItsCls{"confTrkMinItsCls", 4, "Minimum number of ITS clusters"};
    Configurable<float> confTrkDCAxyCutPar1{"confTrkDCAxyCutPar1", 0.0105, "Value for [1] custom DCAxy cut -> |DCAxy| < [1] + [2]/pT"};
    Configurable<float> confTrkDCAxyCutPar2{"confTrkDCAxyCutPar2", 0.035, "Value for [2] custom DCAxy cut -> |DCAxy| < [1] + [2]/pT"};
  } ConfTrack;

  /// Particle 2 --- D0/D0bar meson
  struct : o2::framework::ConfigurableGroup {
    Configurable<int> confD0CandPdgCode{"confD0CandPdgCode", 421, "PDG code of the D0/D0bar candidate"};
    Configurable<float> confD0CandPtMin{"confD0CandPtMin", 1.0, "D0/D0bar sel. - min. pT"};
    Configurable<float> confD0CandPtMax{"confD0CandPtMax", 3.0, "D0/D0bar sel. - max. pT"};
    Configurable<uint8_t> confD0CandOrigin{"confD0CandOrigin", 0, "D0/D0bar origin: 0 - prompt, 1 - non-prompt"};
    Configurable<float> confD0CandPtMinReco{"confD0CandPtMinReco", 0.5, "MC Reco - D0/D0bar sel. - min. pT"};
    Configurable<float> confD0CandPtMaxReco{"confD0CandPtMaxReco", 24.0, "MC Reco - D0/D0bar sel. - max. pT"};
    Configurable<float> confD0CandSignalMin{"confD0CandSignalMin", 1.81, "Min. inv. mass of D0/D0bar for signal region"};
    Configurable<float> confD0CandSignalMax{"confD0CandSignalMax", 1.92, "Max. inv. mass of D0/D0bar for signal region"};
    Configurable<float> confD0CandLeftSbMin{"confD0CandLeftSbMin", 1.65, "Min. inv. mass of D0/D0bar for left SB region"};
    Configurable<float> confD0CandLeftSbMax{"confD0CandLeftSbMax", 1.76, "Max. inv. mass of D0/D0bar for left SB region"};
    Configurable<float> confD0CandRightSbMin{"confD0CandRightSbMin", 1.97, "Min. inv. mass of D0/D0bar for right SB region"};
    Configurable<float> confD0CandRightSbMax{"confD0CandRightSbMax", 2.09, "Max. inv. mass of D0/D0bar for right SB region"};
    // Soft pion dedicated configurabes
    Configurable<bool> confRemoveSoftPions{"confRemoveSoftPions", false, "Enable to remove soft pions from D* decays"};
    Configurable<bool> confSoftPionD0Flag{"confSoftPionD0Flag", false, "Enable soft pion check for D0s"};
    Configurable<bool> confSoftPionD0barFlag{"confSoftPionD0barFlag", false, "Enable soft pion check for D0bars"};
    Configurable<float> sigmaSoftPiInvMass{"sigmaSoftPiInvMass", 0.1, "Sigma value from the inv. mass fit for soft pions"};
  } ConfDmesons;

  struct : o2::framework::ConfigurableGroup {
    Configurable<float> confMlProbPromptMin{"confMlProbPromptMin", 0.0, "ML: minimum prob. that D0/D0bar cand. is prompt"};
    Configurable<float> confMlProbNonPromptMax{"confMlProbNonPromptMax", 1.0, "ML: maximum prob. that D0/D0bar cand. is non-prompt"};
  } ConfMlProb;

  Configurable<std::vector<double>> binsPt{"binsPt", std::vector<double>{hf_cuts_d0_to_pi_k::vecBinsPt}, "pT bin limits"};
  Configurable<std::vector<double>> binsPtFive{"binsPtFive", std::vector<double>{hf_cuts_d0_to_pi_k::vecBinsPt}, "pT bin limits"};
  Configurable<uint8_t> confChooseD0trackCorr{"confChooseD0trackCorr", 0, "If 0 correlations with D0s, if 1 with D0bars"};
  struct : o2::framework::ConfigurableGroup {
    // Correlated background for D0/D0bar candidates
    Configurable<bool> fillCorrBkgs{"fillCorrBkgs", false, "Fill histograms with correlated background candidates"};
    // Configurable to enable filling histograms with BDT scores values
    Configurable<bool> fillBDTvsPtVsMass{"fillBDTvsPtVsMass", false, "Fill BDT vs pT vs mass histograms for D0/D0bar candidates"};
  } ConfFill;
  // Efficiency
  Configurable<bool> doEfficiencyCorr{"doEfficiencyCorr", false, "Apply efficiency corrections"};

  /// Partitions for particle 1
  Partition<FemtoFullParticles> partsTrack = (aod::femtouniverseparticle::partType == static_cast<uint8_t>(aod::femtouniverseparticle::ParticleType::kTrack)) && (ifnode(ConfTrack.confTrkSignCheck.node(), aod::femtouniverseparticle::sign == as<int8_t>(ConfTrack.confTrkSign), true)) && (aod::femtouniverseparticle::pt > ConfTrack.confTrkPtMin) && (aod::femtouniverseparticle::pt < ConfTrack.confTrkPtMax) && (nabs(aod::femtouniverseparticle::eta) < ConfTrack.confTrkEtaMax);
  Partition<FemtoFullSigmaParticles> partsTrackFullSigma = (aod::femtouniverseparticle::partType == static_cast<uint8_t>(aod::femtouniverseparticle::ParticleType::kTrack)) && (ifnode(ConfTrack.confTrkSignCheck.node(), aod::femtouniverseparticle::sign == as<int8_t>(ConfTrack.confTrkSign), true)) && (aod::femtouniverseparticle::pt > ConfTrack.confTrkPtMin) && (aod::femtouniverseparticle::pt < ConfTrack.confTrkPtMax) && (nabs(aod::femtouniverseparticle::eta) < ConfTrack.confTrkEtaMax);
  Partition<FemtoMcParticles> partsTrackMCReco = (aod::femtouniverseparticle::partType == static_cast<uint8_t>(aod::femtouniverseparticle::ParticleType::kTrack)) && (ifnode(ConfTrack.confTrkSignCheck.node(), aod::femtouniverseparticle::sign == as<int8_t>(ConfTrack.confTrkSign), true)) && (aod::femtouniverseparticle::pt > ConfTrack.confTrkPtMin) && (aod::femtouniverseparticle::pt < ConfTrack.confTrkPtMax) && (nabs(aod::femtouniverseparticle::eta) < ConfTrack.confTrkEtaMax);
  Partition<FemtoMcParticles> partsTrackMCTruth = (aod::femtouniverseparticle::partType == static_cast<uint8_t>(aod::femtouniverseparticle::ParticleType::kMCTruthTrack)) && (aod::femtouniverseparticle::tempFitVar == as<float>(ConfTrack.confTrkPdgCode)) && (aod::femtouniverseparticle::pt > ConfTrack.confTrkPtMin) && (aod::femtouniverseparticle::pt < ConfTrack.confTrkPtMax) && (nabs(aod::femtouniverseparticle::eta) < ConfTrack.confTrkEtaMax);

  /// Partitions for particle 2
  /// Partition with all D0/D0bar mesons (which pass one and double mass hypothesis)
  Partition<FemtoFullParticles> partsAllDmesons = (aod::femtouniverseparticle::partType == static_cast<uint8_t>(aod::femtouniverseparticle::ParticleType::kD0)) && ((aod::femtouniverseparticle::mLambda > 0.0f) || (aod::femtouniverseparticle::mAntiLambda > 0.0f)) && (aod::femtouniverseparticle::decayVtxZ < ConfMlProb.confMlProbNonPromptMax);
  /// Partition with D0 mesons only (one and double mass hypothesis)
  Partition<FemtoFullParticles> partSigD0D0bars = (aod::femtouniverseparticle::partType == static_cast<uint8_t>(aod::femtouniverseparticle::ParticleType::kD0)) && ((aod::femtouniverseparticle::mLambda > ConfDmesons.confD0CandSignalMin && aod::femtouniverseparticle::mLambda < ConfDmesons.confD0CandSignalMax) || (aod::femtouniverseparticle::mAntiLambda > ConfDmesons.confD0CandSignalMin && aod::femtouniverseparticle::mAntiLambda < ConfDmesons.confD0CandSignalMax)) && (aod::femtouniverseparticle::pt > ConfDmesons.confD0CandPtMin) && (aod::femtouniverseparticle::pt < ConfDmesons.confD0CandPtMax) && (aod::femtouniverseparticle::decayVtxZ < ConfMlProb.confMlProbNonPromptMax);
  /// Partition with D0 mesons only (one and double mass hypothesis)
  Partition<FemtoFullParticles> partSigD0s = (aod::femtouniverseparticle::partType == static_cast<uint8_t>(aod::femtouniverseparticle::ParticleType::kD0)) && (aod::femtouniverseparticle::mLambda > ConfDmesons.confD0CandSignalMin) && (aod::femtouniverseparticle::mLambda < ConfDmesons.confD0CandSignalMax) && (aod::femtouniverseparticle::pt > ConfDmesons.confD0CandPtMin) && (aod::femtouniverseparticle::pt < ConfDmesons.confD0CandPtMax) && (aod::femtouniverseparticle::decayVtxZ < ConfMlProb.confMlProbNonPromptMax);
  // Partition with D0/D0bar candidates from side-band regions
  Partition<FemtoFullParticles> partSidebandD0D0bars = (aod::femtouniverseparticle::partType == static_cast<uint8_t>(aod::femtouniverseparticle::ParticleType::kD0)) && ((aod::femtouniverseparticle::mLambda > ConfDmesons.confD0CandLeftSbMin && aod::femtouniverseparticle::mLambda < ConfDmesons.confD0CandLeftSbMax) || (aod::femtouniverseparticle::mLambda > ConfDmesons.confD0CandRightSbMin && aod::femtouniverseparticle::mLambda < ConfDmesons.confD0CandRightSbMax) || (aod::femtouniverseparticle::mAntiLambda > ConfDmesons.confD0CandLeftSbMin && aod::femtouniverseparticle::mAntiLambda < ConfDmesons.confD0CandLeftSbMax) || (aod::femtouniverseparticle::mAntiLambda > ConfDmesons.confD0CandRightSbMin && aod::femtouniverseparticle::mAntiLambda < ConfDmesons.confD0CandRightSbMax)) && (aod::femtouniverseparticle::pt > ConfDmesons.confD0CandPtMin) && (aod::femtouniverseparticle::pt < ConfDmesons.confD0CandPtMax) && (aod::femtouniverseparticle::decayVtxZ < ConfMlProb.confMlProbNonPromptMax);
  /// Partition with D0s selected from the side-band (SB) regions (candidates with double mass hypothesis included)
  Partition<FemtoFullParticles> partSidebandD0s = (aod::femtouniverseparticle::partType == static_cast<uint8_t>(aod::femtouniverseparticle::ParticleType::kD0)) && ((aod::femtouniverseparticle::mLambda > ConfDmesons.confD0CandLeftSbMin && aod::femtouniverseparticle::mLambda < ConfDmesons.confD0CandLeftSbMax) || (aod::femtouniverseparticle::mLambda > ConfDmesons.confD0CandRightSbMin && aod::femtouniverseparticle::mLambda < ConfDmesons.confD0CandRightSbMax)) && (aod::femtouniverseparticle::pt > ConfDmesons.confD0CandPtMin) && (aod::femtouniverseparticle::pt < ConfDmesons.confD0CandPtMax) && (aod::femtouniverseparticle::decayVtxZ < ConfMlProb.confMlProbNonPromptMax);
  /// Partition with D0bar mesons only (one and double mass hypothesis)
  Partition<FemtoFullParticles> partSigD0bars = (aod::femtouniverseparticle::partType == static_cast<uint8_t>(aod::femtouniverseparticle::ParticleType::kD0)) && (aod::femtouniverseparticle::mAntiLambda > ConfDmesons.confD0CandSignalMin) && (aod::femtouniverseparticle::mAntiLambda < ConfDmesons.confD0CandSignalMax) && (aod::femtouniverseparticle::pt > ConfDmesons.confD0CandPtMin) && (aod::femtouniverseparticle::pt < ConfDmesons.confD0CandPtMax) && (aod::femtouniverseparticle::decayVtxZ < ConfMlProb.confMlProbNonPromptMax);
  /// Partition with D0bars selected from the side-band (SB) regions (candidates with double mass hypothesis included)
  Partition<FemtoFullParticles> partSidebandD0bars = (aod::femtouniverseparticle::partType == static_cast<uint8_t>(aod::femtouniverseparticle::ParticleType::kD0)) && ((aod::femtouniverseparticle::mAntiLambda > ConfDmesons.confD0CandLeftSbMin && aod::femtouniverseparticle::mAntiLambda < ConfDmesons.confD0CandLeftSbMax) || (aod::femtouniverseparticle::mAntiLambda > ConfDmesons.confD0CandRightSbMin && aod::femtouniverseparticle::mAntiLambda < ConfDmesons.confD0CandRightSbMax)) && (aod::femtouniverseparticle::pt > ConfDmesons.confD0CandPtMin) && (aod::femtouniverseparticle::pt < ConfDmesons.confD0CandPtMax) && (aod::femtouniverseparticle::decayVtxZ < ConfMlProb.confMlProbNonPromptMax);
  /// Partition for MC Reco prompt D0/D0bar mesons
  Partition<FemtoMcParticles> partsPromptD0MCReco = (aod::femtouniverseparticle::partType == static_cast<uint8_t>(aod::femtouniverseparticle::ParticleType::kD0)) && (aod::femtouniverseparticle::mLambda > ConfDmesons.confD0CandSignalMin) && (aod::femtouniverseparticle::mLambda < ConfDmesons.confD0CandSignalMax) && (aod::femtouniverseparticle::pt > ConfDmesons.confD0CandPtMin) && (aod::femtouniverseparticle::pt < ConfDmesons.confD0CandPtMax) && (aod::femtouniverseparticle::tpcNClsFound == ConfDmesons.confD0CandOrigin);
  Partition<FemtoMcParticles> partsPromptD0barMCReco = (aod::femtouniverseparticle::partType == static_cast<uint8_t>(aod::femtouniverseparticle::ParticleType::kD0)) && (aod::femtouniverseparticle::mAntiLambda > ConfDmesons.confD0CandSignalMin) && (aod::femtouniverseparticle::mAntiLambda < ConfDmesons.confD0CandSignalMax) && (aod::femtouniverseparticle::pt > ConfDmesons.confD0CandPtMin) && (aod::femtouniverseparticle::pt < ConfDmesons.confD0CandPtMax) && (aod::femtouniverseparticle::tpcNClsFound == ConfDmesons.confD0CandOrigin);
  /// Partition for MC Reco prompt D0/D0bar mesons (sideband candidates)
  Partition<FemtoMcParticles> partsPromptD0MCRecoSB = (aod::femtouniverseparticle::partType == static_cast<uint8_t>(aod::femtouniverseparticle::ParticleType::kD0)) && ((aod::femtouniverseparticle::mLambda > ConfDmesons.confD0CandLeftSbMin && aod::femtouniverseparticle::mLambda < ConfDmesons.confD0CandLeftSbMax) || (aod::femtouniverseparticle::mLambda > ConfDmesons.confD0CandRightSbMin && aod::femtouniverseparticle::mLambda < ConfDmesons.confD0CandRightSbMax)) && (aod::femtouniverseparticle::pt > ConfDmesons.confD0CandPtMin) && (aod::femtouniverseparticle::pt < ConfDmesons.confD0CandPtMax) && (aod::femtouniverseparticle::tpcNClsFound == ConfDmesons.confD0CandOrigin);
  Partition<FemtoMcParticles> partsPromptD0barMCRecoSB = (aod::femtouniverseparticle::partType == static_cast<uint8_t>(aod::femtouniverseparticle::ParticleType::kD0)) && ((aod::femtouniverseparticle::mAntiLambda > ConfDmesons.confD0CandLeftSbMin && aod::femtouniverseparticle::mAntiLambda < ConfDmesons.confD0CandLeftSbMax) || (aod::femtouniverseparticle::mAntiLambda > ConfDmesons.confD0CandRightSbMin && aod::femtouniverseparticle::mAntiLambda < ConfDmesons.confD0CandRightSbMax)) && (aod::femtouniverseparticle::pt > ConfDmesons.confD0CandPtMin) && (aod::femtouniverseparticle::pt < ConfDmesons.confD0CandPtMax) && (aod::femtouniverseparticle::tpcNClsFound == ConfDmesons.confD0CandOrigin);
  // MC Truth D0/D0bar candidates
  Partition<FemtoMcParticles> partsD0MCTruth = (aod::femtouniverseparticle::partType == static_cast<uint8_t>(aod::femtouniverseparticle::ParticleType::kMCTruthTrack)) && (aod::femtouniverseparticle::tempFitVar == static_cast<float>(ConfDmesons.confD0CandPdgCode)) && (aod::femtouniverseparticle::pt > ConfDmesons.confD0CandPtMin) && (aod::femtouniverseparticle::pt < ConfDmesons.confD0CandPtMax);
  /// Partition for D0/D0bar daughters
  Partition<FemtoFullParticles> partsDmesonsChildren = aod::femtouniverseparticle::partType == static_cast<uint8_t>(aod::femtouniverseparticle::ParticleType::kD0Child);

  /// Histogramming for particle 1
  FemtoUniverseParticleHisto<aod::femtouniverseparticle::ParticleType::kTrack, 0> trackHistoPartTrack;

  /// Histogramming for particle 2
  FemtoUniverseParticleHisto<aod::femtouniverseparticle::ParticleType::kD0, 0> trackHistoPartD0D0bar;

  /// Histogramming for Event
  FemtoUniverseEventHisto eventHisto;

  /// particle part
  struct : o2::framework::ConfigurableGroup {
    ConfigurableAxis confTempFitVarBins{"confTempFitVarBins", {300, -0.15, 0.15}, "binning of the TempFitVar in the pT vs. TempFitVar plot"};
    ConfigurableAxis confTempFitVarInvMassBins{"confTempFitVarInvMassBins", {6000, 0.9, 4.0}, "binning of the TempFitVar in the pT vs. TempFitVar plot"};
    ConfigurableAxis confTempFitVarpTBins{"confTempFitVarpTBins", {20, 0.5, 4.05}, "pT binning of the pT vs. TempFitVar plot"};
  } ConfTempFitVar;
  /// Correlation part
  ConfigurableAxis confMultBins{"confMultBins", {VARIABLE_WIDTH, 0.0f, 4.0f, 8.0f, 12.0f, 16.0f, 20.0f, 24.0f, 28.0f, 32.0f, 36.0f, 40.0f, 44.0f, 48.0f, 52.0f, 56.0f, 60.0f, 64.0f, 68.0f, 72.0f, 76.0f, 80.0f, 84.0f, 88.0f, 92.0f, 96.0f, 100.0f, 200.0f, 99999.f}, "Mixing bins - multiplicity"}; // \todo to be obtained from the hash task
  ConfigurableAxis confVtxBins{"confVtxBins", {VARIABLE_WIDTH, -10.0f, -8.f, -6.f, -4.f, -2.f, 0.f, 2.f, 4.f, 6.f, 8.f, 10.f}, "Mixing bins - z-vertex"};
  ConfigurableAxis confmTBins3D{"confmTBins3D", {VARIABLE_WIDTH, 1.02f, 1.14f, 1.20f, 1.26f, 1.38f, 1.56f, 1.86f, 4.50f}, "mT Binning for the 3Dimensional plot: k* vs multiplicity vs mT (set <<ConfBothTracks.confUse3D>> to true in order to use)"};
  ConfigurableAxis confmultBins3D{"confmultBins3D", {VARIABLE_WIDTH, 0.0f, 20.0f, 30.0f, 40.0f, 99999.0f}, "multiplicity Binning for the 3Dimensional plot: k* vs multiplicity vs mT (set <<ConfBothTracks.confUse3D>> to true in order to use)"};

  ColumnBinningPolicy<aod::collision::PosZ, aod::femtouniversecollision::MultNtr> colBinning{{confVtxBins, confMultBins}};

  ConfigurableAxis confkstarBins{"confkstarBins", {1500, 0., 6.}, "binning kstar"};
  ConfigurableAxis confkTBins{"confkTBins", {150, 0., 9.}, "binning kT"};
  ConfigurableAxis confmTBins{"confmTBins", {225, 0., 7.5}, "binning mT"};
  ConfigurableAxis confPtBins{"confPtBins", {360, 0., 36.}, "binning pT"};
  ConfigurableAxis confInvMassBins{"confInvMassBins", {500, 0., 5.0}, "binning inv. mass"};

  struct : o2::framework::ConfigurableGroup {
    ConfigurableAxis thnConfigAxisNonPromptScore{"thnConfigAxisNonPromptScore", {100, 0., 1.}, "Non-prompt score bins"};
    ConfigurableAxis thnConfigAxisPromptScore{"thnConfigAxisPromptScore", {100, 0., 1.}, "Prompt score bins"};
    ConfigurableAxis thnConfigAxisBkgScore{"thnConfigAxisBkgScore", {100, 0., 1.}, "Background score bins"};
    ConfigurableAxis thnConfigAxisMass{"thnConfigAxisMass", {500, 0., 5.0}, "Cand. inv-mass bins"};
    ConfigurableAxis thnConfigAxisPt{"thnConfigAxisPt", {360, 0., 36.}, "Cand. pT bins"};
  } ConfThnAxes;

  struct : o2::framework::ConfigurableGroup {
    Configurable<bool> confIsCPR{"confIsCPR", true, "Close Pair Rejection"};
    Configurable<bool> confCPRPlotPerRadii{"confCPRPlotPerRadii", false, "Plot CPR per radii"};
    Configurable<float> confCPRdeltaPhiCutMax{"confCPRdeltaPhiCutMax", 0.0, "Delta Phi max cut for Close Pair Rejection"};
    Configurable<float> confCPRdeltaPhiCutMin{"confCPRdeltaPhiCutMin", 0.0, "Delta Phi min cut for Close Pair Rejection"};
    Configurable<float> confCPRdeltaEtaCutMax{"confCPRdeltaEtaCutMax", 0.0, "Delta Eta max cut for Close Pair Rejection"};
    Configurable<float> confCPRdeltaEtaCutMin{"confCPRdeltaEtaCutMin", 0.0, "Delta Eta min cut for Close Pair Rejection"};
    Configurable<float> confCPRChosenRadii{"confCPRChosenRadii", 0.80, "Delta Eta cut for Close Pair Rejection"};
  } ConfCPR;
  // Event mixing configurables
  Configurable<int> confNEventsMix{"confNEventsMix", 5, "Number of events for mixing"};

  FemtoUniverseAngularContainer<femto_universe_angular_container::EventType::same, femto_universe_angular_container::Observable::kstar, 0> sameEventAngularCont;
  FemtoUniverseAngularContainer<femto_universe_angular_container::EventType::mixed, femto_universe_angular_container::Observable::kstar, 0> mixedEventAngularCont;
  // Angular containers for LS and ULS pairs
  FemtoUniverseAngularContainer<femto_universe_angular_container::EventType::same, femto_universe_angular_container::Observable::kstar, 1> sameEventLS;
  FemtoUniverseAngularContainer<femto_universe_angular_container::EventType::mixed, femto_universe_angular_container::Observable::kstar, 1> mixedEventLS;
  FemtoUniverseAngularContainer<femto_universe_angular_container::EventType::same, femto_universe_angular_container::Observable::kstar, 2> sameEventULS;
  FemtoUniverseAngularContainer<femto_universe_angular_container::EventType::mixed, femto_universe_angular_container::Observable::kstar, 2> mixedEventULS;

  FemtoUniversePairCleaner<aod::femtouniverseparticle::ParticleType::kTrack, aod::femtouniverseparticle::ParticleType::kD0> pairCleaner;
  FemtoUniverseDetaDphiStar<aod::femtouniverseparticle::ParticleType::kTrack, aod::femtouniverseparticle::ParticleType::kD0> pairCloseRejection;
  FemtoUniverseSoftPionRemoval<aod::femtouniverseparticle::ParticleType::kTrack, aod::femtouniverseparticle::ParticleType::kD0> softPionRemoval;
  FemtoUniverseTrackSelection trackCuts;
  // Axis for BDT score classes' histograms
  AxisSpec axisBdtScore{100, 0.f, 1.f};

  /// Histogram output
  HistogramRegistry qaRegistry{"TrackQA", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry resultRegistry{"Correlations", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry resultRegistryLS{"CorrelationsLS", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry resultRegistryULS{"CorrelationsULS", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry mixQaRegistry{"mixQaRegistry", {}, OutputObjHandlingPolicy::AnalysisObject};
  HistogramRegistry mcRecoRegistry{"McRecoHistos", {}, OutputObjHandlingPolicy::AnalysisObject, false, true};
  HistogramRegistry mcTruthRegistry{"McGenHistos", {}, OutputObjHandlingPolicy::AnalysisObject, false, true};

  // Efficiency
  EfficiencyConfigurableGroup effConfGroup;
  EfficiencyCalculator<TH1> efficiencyCalculator{&effConfGroup};
  float weight = 1.0;

  HistogramRegistry registry{"registry",
                             {{"hPtD0", "D^{0} cand.;#it{p}_{T} (GeV/#it{c});counts", {HistType::kTH1F, {confPtBins}}},
                              {"hPtD0bar", "#bar{D^{0}};#it{p}_{T} (GeV/#it{c});counts", {HistType::kTH1F, {confPtBins}}},
                              {"hPtD0D0bar", "#bar{D^{0}};#it{p}_{T} (GeV/#it{c});counts", {HistType::kTH1F, {confPtBins}}},
                              {"hPhiD0D0bar", ";#varphi (rad);counts", {HistType::kTH1F, {{80, 0., TwoPI}}}},
                              {"hPhiD0", ";#varphi (rad);counts", {HistType::kTH1F, {{80, 0., TwoPI}}}},
                              {"hPhiD0bar", ";#varphi (rad);counts", {HistType::kTH1F, {{80, 0., TwoPI}}}},
                              {"hEtaD0D0bar", ";#eta ;counts", {HistType::kTH1F, {{200, -1., 1.}}}},
                              {"hEtaD0", ";#eta ;counts", {HistType::kTH1F, {{200, -1., 1.}}}},
                              {"hEtaD0bar", ";#eta ;counts", {HistType::kTH1F, {{200, -1., 1.}}}},
                              {"hYD0D0bar", ";y ;counts", {HistType::kTH1F, {{200, -1., 1.}}}},
                              {"hPtDaughters", ";#it{p}_{T} (GeV/#it{c});counts", {HistType::kTH1F, {{300, 0., 12.}}}},
                              {"hSignDaughters", ";sign ;counts", {HistType::kTH1F, {{10, -2.5, 2.5}}}}}};

  // PID for protons
  bool isProtonNSigma(float mom, float nsigmaTPCPr, float nsigmaTOFPr) // previous version from: https://github.com/alisw/AliPhysics/blob/master/PWGCF/FEMTOSCOPY/AliFemtoUser/AliFemtoMJTrackCut.cxx
  {
    if (mom <= ConfTrack.minMomPidTpcTofProton) {
      return std::abs(nsigmaTPCPr) < ConfTrack.confNsigmaTPCProton;
    }
    return std::hypot(nsigmaTOFPr, nsigmaTPCPr) < ConfTrack.confNsigmaCombinedProton;
  }

  bool isProtonNSigmaRejected(float mom, float nsigmaTPCPi, float nsigmaTOFPi, float nsigmaTPCKa, float nsigmaTOFKa)
  {
    if (mom <= ConfTrack.minMomPidTpcTofProton) {
      return std::abs(nsigmaTPCPi) < ConfTrack.confNsigmaTPCPrRejectPiNsigma || std::abs(nsigmaTPCKa) < ConfTrack.confNsigmaTPCPrRejectKaNsigma;
    }
    return std::hypot(nsigmaTOFPi, nsigmaTPCPi) < ConfTrack.confNsigmaCombPrRejectPiNsigma || std::hypot(nsigmaTOFKa, nsigmaTPCKa) < ConfTrack.confNsigmaCombPrRejectKaNsigma;
  }

  bool isKaonNSigma(float mom, float nsigmaTPCKa, float nsigmaTOFKa)
  {
    if (mom <= ConfTrack.minMomPidTpcTofKaon) {
      return std::abs(nsigmaTPCKa) < ConfTrack.confNsigmaTPCKaon;
    }
    return std::hypot(nsigmaTOFKa, nsigmaTPCKa) < ConfTrack.confNsigmaCombinedKaon;
  }

  bool isKaonNSigmaRejected(float mom, float nsigmaTPCPi, float nsigmaTOFPi, float nsigmaTPCPr, float nsigmaTOFPr)
  {
    if (mom <= ConfTrack.minMomPidTpcTofKaon) {
      return std::abs(nsigmaTPCPi) < ConfTrack.confNsigmaTPCKaRejectPiNsigma || std::abs(nsigmaTPCPr) < ConfTrack.confNsigmaTPCKaRejectPrNsigma;
    }
    return std::hypot(nsigmaTOFPi, nsigmaTPCPi) < ConfTrack.confNsigmaCombKaRejectPiNsigma || std::hypot(nsigmaTOFPr, nsigmaTPCPr) < ConfTrack.confNsigmaCombKaRejectPrNsigma;
  }

  bool isPionNSigma(float mom, float nsigmaTPCPi, float nsigmaTOFPi)
  {
    if (mom <= ConfTrack.minMomPidTpcTofPion) {
      return std::abs(nsigmaTPCPi) < ConfTrack.confNsigmaTPCPion;
    }
    return std::hypot(nsigmaTOFPi, nsigmaTPCPi) < ConfTrack.confNsigmaCombinedPion;
  }

  bool isPionNSigmaRejected(float mom, float nsigmaTPCKa, float nsigmaTOFKa, float nsigmaTPCPr, float nsigmaTOFPr)
  {
    if (mom <= ConfTrack.minMomPidTpcTofPion) {
      return std::abs(nsigmaTPCKa) < ConfTrack.confNsigmaTPCPiRejectKaNsigma || std::abs(nsigmaTPCPr) < ConfTrack.confNsigmaTPCPiRejectPrNsigma;
    }
    return std::hypot(nsigmaTOFKa, nsigmaTPCKa) < ConfTrack.confNsigmaCombPiRejectKaNsigma || std::hypot(nsigmaTOFPr, nsigmaTPCPr) < ConfTrack.confNsigmaCombPiRejectPrNsigma;
  }

  bool isParticleNSigma(float mom, float nsigmaTPCPr, float nsigmaTOFPr, float nsigmaTPCPi, float nsigmaTOFPi, float nsigmaTPCK, float nsigmaTOFK)
  {
    switch (ConfTrack.confTrkPdgCode) {
      case 2212:  // Proton
      case -2212: // Antiproton
        return isProtonNSigma(mom, nsigmaTPCPr, nsigmaTOFPr);
        break;
      case 211:  // Pion+
      case -211: // Pion-
        return isPionNSigma(mom, nsigmaTPCPi, nsigmaTOFPi);
        break;
      case 321:  // Kaon+
      case -321: // Kaon-
        return isKaonNSigma(mom, nsigmaTPCK, nsigmaTOFK);
        break;
      default:
        return false;
    }
  }

  bool isParticleNSigmaRejected(float mom, float nsigmaTPCPi, float nsigmaTOFPi, float nsigmaTPCKa, float nsigmaTOFKa, float nsigmaTPCPr, float nsigmaTOFPr)
  {
    switch (ConfTrack.confTrkPdgCode) {
      case 2212:  // Proton
      case -2212: // Antiproton
        return isProtonNSigmaRejected(mom, nsigmaTPCPi, nsigmaTOFPi, nsigmaTPCKa, nsigmaTOFKa);
        break;
      case 211:  // Pion+
      case -211: // Pion-
        return isPionNSigmaRejected(mom, nsigmaTPCKa, nsigmaTOFKa, nsigmaTPCPr, nsigmaTOFPr);
        break;
      case 321:  // Kaon+
      case -321: // Kaon-
        return isKaonNSigmaRejected(mom, nsigmaTPCPi, nsigmaTOFPi, nsigmaTPCPr, nsigmaTOFPr);
        break;
      default:
        return false;
    }
  }

  template <typename TrackType>
  bool passesAdditionalTrackCut(TrackType const& track)
  {
    switch (static_cast<AdditionalTrackCut>(ConfTrack.confTrkAdditionalCut.value)) {
      case kNoCut:
        return true;
      case kTpcCls:
        return track.tpcNClsFound() > ConfTrack.confTrkMinTpcCls;
      case kTpcCrossedRows:
        return track.tpcNClsCrossedRows() > ConfTrack.confTrkMinTpcCRows;
      case kItsCls:
        return track.itsNCls() > ConfTrack.confTrkMinItsCls;
      case kDCAxy:
        return std::abs(track.dcaXY()) < (ConfTrack.confTrkDCAxyCutPar1 + ConfTrack.confTrkDCAxyCutPar2 / track.pt());
      default:
        return false;
    }
  }

  void init(InitContext&)
  {
    // checks for process functions
    const std::array<bool, 24> processes{
      doprocessAllDmesons,
      doprocessD0Children,

      doprocessSameEventSigD0,
      doprocessSameEventSigD0bar,
      doprocessSameEventSigChargeConj,
      doprocessSameEventSideBandD0,
      doprocessSameEventSideBandD0bar,
      doprocessSameEventSideBandChargeConj,
      doprocessSameEventMCRecoSignal,
      doprocessSameEventMCRecoSB,
      doprocessSameEventMcTruth,

      doprocessMixedEventSigD0,
      doprocessMixedEventSigD0bar,
      doprocessMixedEventSigChargeConj,
      doprocessMixedEventSideBandD0,
      doprocessMixedEventSideBandD0bar,
      doprocessMixedEventSideBandChargeConj,
      doprocessMixedEventMCRecoSignal,
      doprocessMixedEventMCRecoSB,
      doprocessMixedEventMCTruth,

      doprocessMcReco,
      doprocessMcRecoD0InvMass,
      doprocessMcTruth,
      doprocessPurityQA};
    // check if any process is enabled
    const int nEnabledProcesses = std::accumulate(processes.begin(), processes.end(), 0);
    if (nEnabledProcesses == 0) {
      LOGF(fatal, "At least one process function should be enabled at a time.");
    }
    // PurityQA must run by itself because it requires a different process function at the producer level
    if (doprocessPurityQA && nEnabledProcesses > 1) {
      LOGF(fatal, "processPurityQA cannot be enabled together with any other process");
    }
    // check for Same Event processes
    if ((doprocessSameEventSigD0 || doprocessSameEventSigD0bar || doprocessSameEventSigChargeConj) && (doprocessSameEventSideBandD0 || doprocessSameEventSideBandD0bar || doprocessSameEventSideBandChargeConj) && doprocessPurityQA) {
      LOGF(fatal, "Cannot run SameEvent for signal and sideband D candidates together. Please choose one type.");
    }
    // check for Mixed Event processes
    if ((doprocessMixedEventSigD0 || doprocessMixedEventSigD0bar || doprocessMixedEventSigChargeConj) && (doprocessMixedEventSideBandD0 || doprocessMixedEventSideBandD0bar || doprocessMixedEventSideBandChargeConj) && doprocessPurityQA) {
      LOGF(fatal, "Cannot run MixedEvent for signal and sideband D candidates together. Please choose one type.");
    }
    efficiencyCalculator.init();

    eventHisto.init(&qaRegistry);
    if (doprocessD0Children) {
      qaRegistry.add("D0_pos_daugh/nSigmaTPC", "; #it{p} (GeV/#it{c}); n#sigma_{TPC}", kTH2F, {{100, 0, 10}, {200, -4.975, 5.025}});
      qaRegistry.add("D0_pos_daugh/nSigmaTOF", "; #it{p} (GeV/#it{c}); n#sigma_{TOF}", kTH2F, {{100, 0, 10}, {200, -4.975, 5.025}});
      qaRegistry.add("D0_pos_daugh/pt", "; #it{p_T} (GeV/#it{c}); Counts", kTH1F, {{100, 0, 10}});
      qaRegistry.add("D0_pos_daugh/eta", "; #it{eta}; Counts", kTH1F, {{200, -1.5, 1.5}});
      qaRegistry.add("D0_pos_daugh/phi", "; #it{varphi}; Counts", kTH1F, {{200, 0, TwoPI}});
      qaRegistry.add("D0_pos_daugh/hDCAxy", "; #it{p}_{T} (GeV/#it{c}); DCA_{xy} (cm)", kTH2F, {{100, 0, 10}, {500, -5, 5}});

      qaRegistry.add("D0_neg_daugh/nSigmaTPC", "; #it{p} (GeV/#it{c}); n#sigma_{TPC}", kTH2F, {{100, 0, 10}, {200, -4.975, 5.025}});
      qaRegistry.add("D0_neg_daugh/nSigmaTOF", "; #it{p} (GeV/#it{c}); n#sigma_{TOF}", kTH2F, {{100, 0, 10}, {200, -4.975, 5.025}});
      qaRegistry.add("D0_neg_daugh/pt", "; #it{p_T} (GeV/#it{c}); Counts", kTH1F, {{100, 0, 10}});
      qaRegistry.add("D0_neg_daugh/eta", "; #it{eta}; Counts", kTH1F, {{200, -1.5, 1.5}});
      qaRegistry.add("D0_neg_daugh/phi", "; #it{varphi}; Counts", kTH1F, {{200, 0, TwoPI}});
      qaRegistry.add("D0_neg_daugh/hDCAxy", "; #it{p}_{T} (GeV/#it{c}); DCA_{xy} (cm)", kTH2F, {{100, 0, 10}, {500, -5, 5}});

      qaRegistry.add("D0bar_pos_daugh/nSigmaTPC", "; #it{p} (GeV/#it{c}); n#sigma_{TPC}", kTH2F, {{100, 0, 10}, {200, -4.975, 5.025}});
      qaRegistry.add("D0bar_pos_daugh/nSigmaTOF", "; #it{p} (GeV/#it{c}); n#sigma_{TOF}", kTH2F, {{100, 0, 10}, {200, -4.975, 5.025}});
      qaRegistry.add("D0bar_pos_daugh/pt", "; #it{p_T} (GeV/#it{c}); Counts", kTH1F, {{100, 0, 10}});
      qaRegistry.add("D0bar_pos_daugh/eta", "; #it{eta}; Counts", kTH1F, {{200, -1.5, 1.5}});
      qaRegistry.add("D0bar_pos_daugh/phi", "; #it{varphi}; Counts", kTH1F, {{200, 0, TwoPI}});
      qaRegistry.add("D0bar_pos_daugh/hDCAxy", "; #it{p}_{T} (GeV/#it{c}); DCA_{xy} (cm)", kTH2F, {{100, 0, 10}, {500, -5, 5}});

      qaRegistry.add("D0bar_neg_daugh/nSigmaTPC", "; #it{p} (GeV/#it{c}); n#sigma_{TPC}", kTH2F, {{100, 0, 10}, {200, -4.975, 5.025}});
      qaRegistry.add("D0bar_neg_daugh/nSigmaTOF", "; #it{p} (GeV/#it{c}); n#sigma_{TOF}", kTH2F, {{100, 0, 10}, {200, -4.975, 5.025}});
      qaRegistry.add("D0bar_neg_daugh/pt", "; #it{p_T} (GeV/#it{c}); Counts", kTH1F, {{100, 0, 10}});
      qaRegistry.add("D0bar_neg_daugh/eta", "; #it{eta}; Counts", kTH1F, {{200, -1.5, 1.5}});
      qaRegistry.add("D0bar_neg_daugh/phi", "; #it{varphi}; Counts", kTH1F, {{200, 0, TwoPI}});
      qaRegistry.add("D0bar_neg_daugh/hDCAxy", "; #it{p}_{T} (GeV/#it{c}); DCA_{xy} (cm)", kTH2F, {{100, 0, 10}, {500, -5, 5}});
    }
    if (doprocessPurityQA) {
      qaRegistry.add("PurityQA/hTPCdEdX", "; #it{p}_{T} (GeV/#it{c}); TPC Signal", kTH2F, {{100, 0., 5.}, {1000, 0, 1000}});
    }
    if (doprocessPurityQA && std::abs(ConfTrack.confTrkPdgCode) == PDG_t::kProton) {
      qaRegistry.add("PurityQA/nSigmaFullTPCPr", "; #it{p} (GeV/#it{c}); #it{p}_{T} (GeV/#it{c}); n#sigma_{TPCPr}", kTH3F, {{250, 0, 5}, {300, 0., 3.}, ConfBothTracks.confNSigmaTPCTOFAxis});
      qaRegistry.add("PurityQA/nSigmaFullTOFPr", "; #it{p} (GeV/#it{c}); #it{p}_{T} (GeV/#it{c}); n#sigma_{TOFPr}", kTH3F, {{250, 0, 5}, {300, 0., 3.}, ConfBothTracks.confNSigmaTPCTOFAxis});
      qaRegistry.add("PurityQA/nSigmaFullCombPr", "; #it{p} (GeV/#it{c}); #it{p}_{T} (GeV/#it{c}); n#sigma^{combined}_{Pr}", kTH3F, {{250, 0, 5}, {300, 0., 3.}, ConfBothTracks.confNSigmaCombAxis});
    } else if (doprocessPurityQA && std::abs(ConfTrack.confTrkPdgCode) == PDG_t::kPiPlus) {
      qaRegistry.add("PurityQA/nSigmaFullTPCPi", "; #it{p} (GeV/#it{c}); #it{p}_{T} (GeV/#it{c}); n#sigma_{TPCPi}", kTH3F, {{250, 0, 5}, {300, 0., 3.}, ConfBothTracks.confNSigmaTPCTOFAxis});
      qaRegistry.add("PurityQA/nSigmaFullTOFPi", "; #it{p} (GeV/#it{c}); #it{p}_{T} (GeV/#it{c}); n#sigma_{TOFPi}", kTH3F, {{250, 0, 5}, {300, 0., 3.}, ConfBothTracks.confNSigmaTPCTOFAxis});
      qaRegistry.add("PurityQA/nSigmaFullCombPi", "; #it{p} (GeV/#it{c}); #it{p}_{T} (GeV/#it{c}); n#sigma^{combined}_{Pi}", kTH3F, {{250, 0, 5}, {300, 0., 3.}, ConfBothTracks.confNSigmaCombAxis});
    } else if (doprocessPurityQA && std::abs(ConfTrack.confTrkPdgCode) == PDG_t::kKPlus) {
      qaRegistry.add("PurityQA/nSigmaFullTPCKa", "; #it{p} (GeV/#it{c}); #it{p}_{T} (GeV/#it{c}); n#sigma_{TPCKa}", kTH3F, {{250, 0, 5}, {300, 0., 3.}, ConfBothTracks.confNSigmaTPCTOFAxis});
      qaRegistry.add("PurityQA/nSigmaFullTOFKa", "; #it{p} (GeV/#it{c}); #it{p}_{T} (GeV/#it{c}); n#sigma_{TOFKa}", kTH3F, {{250, 0, 5}, {300, 0., 3.}, ConfBothTracks.confNSigmaTPCTOFAxis});
      qaRegistry.add("PurityQA/nSigmaFullCombKa", "; #it{p} (GeV/#it{c}); #it{p}_{T} (GeV/#it{c}); n#sigma^{combined}_{Ka}", kTH3F, {{250, 0, 5}, {300, 0., 3.}, ConfBothTracks.confNSigmaCombAxis});
    }

    // D0/D0bar histograms
    auto vbins = binsPt.value;
    auto vFivePtBins = binsPtFive.value;
    // Axes for THnSparse
    const AxisSpec thnAxisNonPromptScore{ConfThnAxes.thnConfigAxisNonPromptScore, "BDT score non-prompt"};
    const AxisSpec thnAxisPromptScore{ConfThnAxes.thnConfigAxisPromptScore, "BDT score prompt"};
    const AxisSpec thnAxisBkgScore{ConfThnAxes.thnConfigAxisBkgScore, "BDT score background"};
    const AxisSpec thnAxisMass{ConfThnAxes.thnConfigAxisMass, "inv. mass (#pi K) (GeV/#it{c}^{2})"};
    const AxisSpec thnAxisPt{vbins, "#it{p}_{T} (GeV/#it{c})"};
    const AxisSpec thnAxisPtWiderBins{vFivePtBins, "#it{p}_{T} (GeV/#it{c})"};
    std::vector<AxisSpec> axesTHn = {thnAxisPromptScore, thnAxisNonPromptScore, thnAxisMass, thnAxisPt};
    std::vector<AxisSpec> axesTHnMc = {thnAxisBkgScore, thnAxisPromptScore, thnAxisNonPromptScore, thnAxisPt};
    std::vector<AxisSpec> axesTHnFD = {thnAxisBkgScore, thnAxisPromptScore, thnAxisNonPromptScore, thnAxisPtWiderBins};

    if (doEfficiencyCorr) {
      registry.add("D0D0bar_oneMassHypo/hMassVsPtEffCorr", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
      registry.add("D0D0bar_oneMassHypo/hMassVsPtD0EffCorr", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
      registry.add("D0D0bar_oneMassHypo/hMassVsPtD0barEffCorr", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
      registry.add("D0D0bar_doubleMassHypo/hMassVsPtEffCorr", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
      registry.add("D0D0bar_doubleMassHypo/hMassVsPtD0EffCorr", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
      registry.add("D0D0bar_doubleMassHypo/hMassVsPtD0barEffCorr", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
    } else {
      registry.add("D0D0bar_oneMassHypo/hMassVsPt", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
      registry.add("D0D0bar_oneMassHypo/hMassVsPtD0", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
      registry.add("D0D0bar_oneMassHypo/hMassVsPtD0bar", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
      registry.add("D0D0bar_doubleMassHypo/hMassVsPt", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
      registry.add("D0D0bar_doubleMassHypo/hMassVsPtD0", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
      registry.add("D0D0bar_doubleMassHypo/hMassVsPtD0bar", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
    }
    // Histograms for BDT score classes' check
    registry.add("DebugBdt/hBdtScore0", ";BDT score;Entries", {HistType::kTH1F, {axisBdtScore}});
    registry.add("DebugBdt/hBdtScore1", ";BDT score;Entries", {HistType::kTH1F, {axisBdtScore}});
    registry.add("DebugBdt/hBdtScore2", ";BDT score;Entries", {HistType::kTH1F, {axisBdtScore}});
    registry.add("DebugBdtMcReco/hBdtScoresVsPtD0", "Thn for reconstructed D0 candidates", HistType::kTHnSparseD, axesTHnMc);
    registry.get<THnSparse>(HIST("DebugBdtMcReco/hBdtScoresVsPtD0"))->Sumw2();
    registry.add("DebugBdtMcReco/hBdtScoresVsPtD0bar", "Thn for reconstructed D0bar candidates", HistType::kTHnSparseD, axesTHnMc);
    registry.get<THnSparse>(HIST("DebugBdtMcReco/hBdtScoresVsPtD0bar"))->Sumw2();
    registry.add("DebugBdtMcReco/hBdtScoresVsPtPromptD0", "Thn for reconstructed prompt D0 candidates", HistType::kTHnSparseD, axesTHnFD);
    registry.get<THnSparse>(HIST("DebugBdtMcReco/hBdtScoresVsPtPromptD0"))->Sumw2();
    registry.add("DebugBdtMcReco/hBdtScoresVsPtNonPromptD0", "Thn for reconstructed non-prompt D0 candidates", HistType::kTHnSparseD, axesTHnFD);
    registry.get<THnSparse>(HIST("DebugBdtMcReco/hBdtScoresVsPtNonPromptD0"))->Sumw2();
    registry.add("DebugBdtMcReco/hBdtScoresVsPtPromptD0bar", "Thn for reconstructed prompt D0bar candidates", HistType::kTHnSparseD, axesTHnFD);
    registry.get<THnSparse>(HIST("DebugBdtMcReco/hBdtScoresVsPtPromptD0bar"))->Sumw2();
    registry.add("DebugBdtMcReco/hBdtScoresVsPtNonPromptD0bar", "Thn for reconstructed non-prompt D0bar candidates", HistType::kTHnSparseD, axesTHnFD);
    registry.get<THnSparse>(HIST("DebugBdtMcReco/hBdtScoresVsPtNonPromptD0bar"))->Sumw2();
    if (ConfFill.fillBDTvsPtVsMass) {
      registry.add("DebugBdt/hBdtScoresVsMassVsPtD0", "Thn for D0 candidates", HistType::kTHnSparseD, axesTHn);
      registry.get<THnSparse>(HIST("DebugBdt/hBdtScoresVsMassVsPtD0"))->Sumw2();
      registry.add("DebugBdt/hBdtScoresVsMassVsPtD0bar", "Thn for D0bar candidates", HistType::kTHnSparseD, axesTHn);
      registry.get<THnSparse>(HIST("DebugBdt/hBdtScoresVsMassVsPtD0bar"))->Sumw2();
    }
    // MC Reco
    mcRecoRegistry.add("hMcRecD0", "MC Reco all D0s;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{vbins, "#it{p}_{T} (GeV/#it{c})"}, {400, -1.0, 1.0}}});
    mcRecoRegistry.add("hMcRecD0Pt", "MC Reco all D0s;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {vbins}});
    mcRecoRegistry.add("hMcRecD0Prompt", "MC Reco prompt D0s;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{vbins, "#it{p}_{T} (GeV/#it{c})"}, {400, -1.0, 1.0}}});
    mcRecoRegistry.add("hMcRecD0PromptPt", "MC Reco prompt D0s;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {vbins}});
    mcRecoRegistry.add("hMcRecD0NonPrompt", "MC Reco non-prompt D0s;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{vbins, "#it{p}_{T} (GeV/#it{c})"}, {400, -1.0, 1.0}}});
    mcRecoRegistry.add("hMcRecD0NonPromptPt", "MC Reco non-prompt D0s;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {vbins}});
    mcRecoRegistry.add("hMcRecD0Phi", "MC Reco all D0s;#varphi (rad); counts", {HistType::kTH1F, {{80, 0., TwoPI}}});
    mcRecoRegistry.add("hMcRecD0PromptPhi", "MC Reco prompt D0s;#varphi (rad); counts", {HistType::kTH1F, {{80, 0., TwoPI}}});
    mcRecoRegistry.add("hMcRecD0NonPromptPhi", "MC Reco non-prompt D0s;#varphi (rad); counts", {HistType::kTH1F, {{80, 0., TwoPI}}});
    mcRecoRegistry.add("hMcRecD0bar", "MC Reco all D0bars;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{vbins, "#it{p}_{T} (GeV/#it{c})"}, {400, -1.0, 1.0}}});
    mcRecoRegistry.add("hMcRecD0barPt", "MC Reco all D0bars;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {vbins}});
    mcRecoRegistry.add("hMcRecD0barPrompt", "MC Reco prompt D0bars;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{vbins, "#it{p}_{T} (GeV/#it{c})"}, {400, -1.0, 1.0}}});
    mcRecoRegistry.add("hMcRecD0barPromptPt", "MC Reco prompt D0bars;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {vbins}});
    mcRecoRegistry.add("hMcRecD0barNonPrompt", "MC Reco non-prompt D0bars;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{vbins, "#it{p}_{T} (GeV/#it{c})"}, {400, -1.0, 1.0}}});
    mcRecoRegistry.add("hMcRecD0barNonPromptPt", "MC Reco non-prompt D0bars;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {vbins}});
    mcRecoRegistry.add("hMcRecD0barPhi", "MC Reco all D0bars;#varphi (rad); counts", {HistType::kTH1F, {{80, 0., TwoPI}}});
    // Inv. mass histograms
    mcRecoRegistry.add("hMassVsPtD0Sig", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
    mcRecoRegistry.add("hMassVsPtD0Refl", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
    mcRecoRegistry.add("hMassVsPtD0Bkg", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
    mcRecoRegistry.add("hMassVsPtD0Prompt", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
    mcRecoRegistry.add("hMassVsPtD0NonPrompt", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
    mcRecoRegistry.add("hMassVsPtD0barSig", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
    mcRecoRegistry.add("hMassVsPtD0barRefl", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
    mcRecoRegistry.add("hMassVsPtD0barBkg", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
    mcRecoRegistry.add("hMassVsPtD0barPrompt", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
    mcRecoRegistry.add("hMassVsPtD0barNonPrompt", "2-prong candidates;inv. mass (#pi K) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
    // Histograms for D0/D0bar correlated backgrounds
    if (ConfFill.fillCorrBkgs) {
      mcRecoRegistry.add("hMassVsPtD0ToPiKaPi", "2-prong candidates;inv. mass (#pi^{+} K^{-} #pi^{0}) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
      mcRecoRegistry.add("hMassVsPtD0ToPiPi", "2-prong candidates;inv. mass (#pi^{+} #pi^{-}) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
      mcRecoRegistry.add("hMassVsPtD0ToPiPiPi", "2-prong candidates;inv. mass (#pi^{+} #pi^{-} #pi^{0}) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
      mcRecoRegistry.add("hMassVsPtD0ToKaKa", "2-prong candidates;inv. mass (K^{+} K^{-}) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
      mcRecoRegistry.add("hMassVsPtD0barToPiKaPi", "2-prong candidates;inv. mass (#pi^{+} K^{-} #pi^{0}) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
      mcRecoRegistry.add("hMassVsPtD0barToPiPi", "2-prong candidates;inv. mass (#pi^{+} #pi^{-}) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
      mcRecoRegistry.add("hMassVsPtD0barToPiPiPi", "2-prong candidates;inv. mass (#pi^{+} #pi^{-} #pi^{0}) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
      mcRecoRegistry.add("hMassVsPtD0barToKaKa", "2-prong candidates;inv. mass (K^{+} K^{-}) (GeV/#it{c}^{2});entries", {HistType::kTH2F, {confInvMassBins, {vbins, "#it{p}_{T} (GeV/#it{c})"}}});
    }
    // Histograms for identified hadrons
    mcRecoRegistry.add("hMcRecKpPt", "MC Reco K+;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {{500, 0, 5}}});
    mcRecoRegistry.add("hMcRecKpPtGenEtaGen", "MC Reco K+;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{500, 0, 5}, {400, -1.0, 1.0}}});
    mcRecoRegistry.add("hMcRecKmPt", "MC Reco K-;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {{500, 0, 5}}});
    mcRecoRegistry.add("hMcRecKmPtGenEtaGen", "MC Reco K-;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{500, 0, 5}, {400, -1.0, 1.0}}});
    mcRecoRegistry.add("hMcRecPipPt", "MC Reco #pi+;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {{500, 0, 5}}});
    mcRecoRegistry.add("hMcRecPipPtGenEtaGen", "MC Reco #pi+;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{500, 0, 5}, {400, -1.0, 1.0}}});
    mcRecoRegistry.add("hMcRecPimPt", "MC Reco #pi-;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {{500, 0, 5}}});
    mcRecoRegistry.add("hMcRecPimPtGenEtaGen", "MC Reco #pi-;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{500, 0, 5}, {400, -1.0, 1.0}}});
    mcRecoRegistry.add("hMcRecPrPt", "MC Reco proton;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {{500, 0, 5}}});
    mcRecoRegistry.add("hMcRecPrPtGenEtaGen", "MC Reco proton;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{500, 0, 5}, {400, -1.0, 1.0}}});
    mcRecoRegistry.add("hMcRecAntiPrPt", "MC Reco antiproton;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {{500, 0, 5}}});
    mcRecoRegistry.add("hMcRecAntiPrPtGenEtaGen", "MC Reco antiproton;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{500, 0, 5}, {400, -1.0, 1.0}}});
    // MC truth
    if (doprocessMcTruth) {
      mcTruthRegistry.add("hMcGenD0", "MC Truth all D0s;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{vbins, "#it{p}_{T} (GeV/#it{c})"}, {400, -1.0, 1.0}}});
      mcTruthRegistry.add("hMcGenD0Pt", "MC Truth all D0s;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {vbins}});
      mcTruthRegistry.add("hMcGenD0Prompt", "MC Truth prompt D0s;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{vbins, "#it{p}_{T} (GeV/#it{c})"}, {400, -1.0, 1.0}}});
      mcTruthRegistry.add("hMcGenD0PromptPt", "MC Truth prompt D0s;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {vbins}});
      mcTruthRegistry.add("hMcGenD0PromptPtLessBins", "MC Truth prompt D0s;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {vFivePtBins}});
      mcTruthRegistry.add("hMcGenD0NonPrompt", "MC Truth non-prompt D0s;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{vbins, "#it{p}_{T} (GeV/#it{c})"}, {400, -1.0, 1.0}}});
      mcTruthRegistry.add("hMcGenD0NonPromptPt", "MC Truth non-prompt D0s;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {vbins}});
      mcTruthRegistry.add("hMcGenD0NonPromptPtLessBins", "MC Truth non-prompt D0s;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {vFivePtBins}});
      mcTruthRegistry.add("hMcGenD0bar", "MC Truth all D0bars;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{vbins, "#it{p}_{T} (GeV/#it{c})"}, {400, -1.0, 1.0}}});
      mcTruthRegistry.add("hMcGenD0barPt", "MC Truth all D0bars;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {vbins}});
      mcTruthRegistry.add("hMcGenD0barPrompt", "MC Truth prompt D0bars;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{vbins, "#it{p}_{T} (GeV/#it{c})"}, {400, -1.0, 1.0}}});
      mcTruthRegistry.add("hMcGenD0barPromptPt", "MC Truth prompt D0s;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {vbins}});
      mcTruthRegistry.add("hMcGenD0barPromptPtLessBins", "MC Truth prompt D0s;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {vFivePtBins}});
      mcTruthRegistry.add("hMcGenD0barNonPrompt", "MC Truth non-prompt D0bars;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{vbins, "#it{p}_{T} (GeV/#it{c})"}, {400, -1.0, 1.0}}});
      mcTruthRegistry.add("hMcGenD0barNonPromptPt", "MC Truth non-prompt D0s;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {vbins}});
      mcTruthRegistry.add("hMcGenD0barNonPromptPtLessBins", "MC Truth non-prompt D0s;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {vFivePtBins}});
      mcTruthRegistry.add("hMcGenAllPositivePt", "MC Truth all positive;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {{500, 0, 5}}});
      mcTruthRegistry.add("hMcGenAllNegativePt", "MC Truth all negative;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {{500, 0, 5}}});
      mcTruthRegistry.add("hMcGenKpPtVsEta", "MC Truth K+;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{500, 0, 5}, {400, -1.0, 1.0}}});
      mcTruthRegistry.add("hMcGenKmPtVsEta", "MC Truth K-;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{500, 0, 5}, {400, -1.0, 1.0}}});
      mcTruthRegistry.add("hMcGenPipPtVsEta", "MC Truth #pi+;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{500, 0, 5}, {400, -1.0, 1.0}}});
      mcTruthRegistry.add("hMcGenPimPtVsEta", "MC Truth #pi-;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{500, 0, 5}, {400, -1.0, 1.0}}});
      mcTruthRegistry.add("hMcGenPrPtVsEta", "MC Truth proton;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{500, 0, 5}, {400, -1.0, 1.0}}});
      mcTruthRegistry.add("hMcGenAntiPrPtVsEta", "MC Truth antiproton;#it{p}_{T} (GeV/c); #eta", {HistType::kTH2F, {{500, 0, 5}, {400, -1.0, 1.0}}});
      mcTruthRegistry.add("hMcGenKpPt", "MC Truth K+;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {{500, 0, 5}}});
      mcTruthRegistry.add("hMcGenKmPt", "MC Truth K-;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {{500, 0, 5}}});
      mcTruthRegistry.add("hMcGenPipPt", "MC Truth #pi+;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {{500, 0, 5}}});
      mcTruthRegistry.add("hMcGenPimPt", "MC Truth #pi-;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {{500, 0, 5}}});
      mcTruthRegistry.add("hMcGenPrPt", "MC Truth proton;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {{500, 0, 5}}});
      mcTruthRegistry.add("hMcGenAntiPrPt", "MC Truth antiproton;#it{p}_{T} (GeV/c); counts", {HistType::kTH1F, {{500, 0, 5}}});
    }
    trackHistoPartTrack.init(&qaRegistry, ConfTempFitVar.confTempFitVarpTBins, ConfTempFitVar.confTempFitVarBins, ConfBothTracks.confIsMC, ConfTrack.confTrkPdgCode, ConfBothTracks.confIsDebug);
    trackHistoPartD0D0bar.init(&qaRegistry, ConfTempFitVar.confTempFitVarpTBins, ConfTempFitVar.confTempFitVarInvMassBins, ConfBothTracks.confIsMC, ConfDmesons.confD0CandPdgCode, ConfBothTracks.confIsDebug);

    mixQaRegistry.add("MixingQA/hSECollisionBins", ";bin;Entries", kTH1F, {{120, -0.5, 119.5}});
    mixQaRegistry.add("MixingQA/hMECollisionBins", ";bin;Entries", kTH1F, {{120, -0.5, 119.5}});

    sameEventAngularCont.init(&resultRegistry, confkstarBins, confMultBins, confkTBins, confmTBins, confmultBins3D, confmTBins3D, ConfBothTracks.confEtaBins, ConfBothTracks.confPhiBins, ConfBothTracks.confIsMC, ConfBothTracks.confUse3D);
    mixedEventAngularCont.init(&resultRegistry, confkstarBins, confMultBins, confkTBins, confmTBins, confmultBins3D, confmTBins3D, ConfBothTracks.confEtaBins, ConfBothTracks.confPhiBins, ConfBothTracks.confIsMC, ConfBothTracks.confUse3D);

    sameEventLS.init(&resultRegistryLS, confkstarBins, confMultBins, confkTBins, confmTBins, confmultBins3D, confmTBins3D, ConfBothTracks.confEtaBins, ConfBothTracks.confPhiBins, ConfBothTracks.confIsMC, ConfBothTracks.confUse3D);
    mixedEventLS.init(&resultRegistryLS, confkstarBins, confMultBins, confkTBins, confmTBins, confmultBins3D, confmTBins3D, ConfBothTracks.confEtaBins, ConfBothTracks.confPhiBins, ConfBothTracks.confIsMC, ConfBothTracks.confUse3D);

    sameEventULS.init(&resultRegistryULS, confkstarBins, confMultBins, confkTBins, confmTBins, confmultBins3D, confmTBins3D, ConfBothTracks.confEtaBins, ConfBothTracks.confPhiBins, ConfBothTracks.confIsMC, ConfBothTracks.confUse3D);
    mixedEventULS.init(&resultRegistryULS, confkstarBins, confMultBins, confkTBins, confmTBins, confmultBins3D, confmTBins3D, ConfBothTracks.confEtaBins, ConfBothTracks.confPhiBins, ConfBothTracks.confIsMC, ConfBothTracks.confUse3D);

    sameEventAngularCont.setPDGCodes(pdgMC, ConfDmesons.confD0CandPdgCode, ConfTrack.confTrkPdgCode);
    mixedEventAngularCont.setPDGCodes(pdgMC, ConfDmesons.confD0CandPdgCode, ConfTrack.confTrkPdgCode);

    sameEventLS.setPDGCodes(pdgMC, ConfDmesons.confD0CandPdgCode, ConfTrack.confTrkPdgCode);
    mixedEventLS.setPDGCodes(pdgMC, ConfDmesons.confD0CandPdgCode, ConfTrack.confTrkPdgCode);

    sameEventULS.setPDGCodes(pdgMC, ConfDmesons.confD0CandPdgCode, ConfTrack.confTrkPdgCode);
    mixedEventULS.setPDGCodes(pdgMC, ConfDmesons.confD0CandPdgCode, ConfTrack.confTrkPdgCode);

    softPionRemoval.init(&qaRegistry);
    pairCleaner.init(&qaRegistry);
    if (ConfCPR.confIsCPR.value) {
      pairCloseRejection.init(&resultRegistry, &qaRegistry, ConfBothTracks.confDeltaEtaAxis, ConfBothTracks.confDeltaPhiStarAxis, ConfCPR.confCPRdeltaPhiCutMin.value, ConfCPR.confCPRdeltaPhiCutMax.value, ConfCPR.confCPRdeltaEtaCutMin.value, ConfCPR.confCPRdeltaEtaCutMax.value, ConfCPR.confCPRChosenRadii.value, ConfCPR.confCPRPlotPerRadii.value);
    }
  }

  template <typename CollisionType>
  void fillCollision(CollisionType const& col)
  {
    mixQaRegistry.fill(HIST("MixingQA/hSECollisionBins"), colBinning.getBin({col.posZ(), col.multNtr()}));
    eventHisto.fillQA(col);
  }

  void processAllDmesons(o2::aod::FdCollision const& col, FemtoFullParticles const&)
  {
    auto groupPartsAllD0D0barCands = partsAllDmesons->sliceByCached(aod::femtouniverseparticle::fdCollisionId, col.globalIndex(), cache);

    // loop over D0/D0bar mesons
    for (auto const& d0d0bar : groupPartsAllD0D0barCands) {

      registry.fill(HIST("hPtD0D0bar"), d0d0bar.pt());
      registry.fill(HIST("hPhiD0D0bar"), d0d0bar.phi());
      registry.fill(HIST("hEtaD0D0bar"), d0d0bar.eta());
      registry.fill(HIST("hYD0D0bar"), d0d0bar.transRadius());
      // BDT score classes
      registry.fill(HIST("DebugBdt/hBdtScore0"), d0d0bar.decayVtxX());
      registry.fill(HIST("DebugBdt/hBdtScore1"), d0d0bar.decayVtxY());
      registry.fill(HIST("DebugBdt/hBdtScore2"), d0d0bar.decayVtxZ());

      weight = 1.0f;
      if (doEfficiencyCorr) {
        weight = efficiencyCalculator.getWeight(ParticleNo::TWO, d0d0bar.pt());
        if (d0d0bar.mLambda() > 0.0f) {
          registry.fill(HIST("D0D0bar_doubleMassHypo/hMassVsPtEffCorr"), d0d0bar.mLambda(), d0d0bar.pt(), weight);
          registry.fill(HIST("D0D0bar_doubleMassHypo/hMassVsPtD0EffCorr"), d0d0bar.mLambda(), d0d0bar.pt(), weight);
          if (d0d0bar.mAntiLambda() < 0.0f) {
            registry.fill(HIST("D0D0bar_oneMassHypo/hMassVsPtEffCorr"), d0d0bar.mLambda(), d0d0bar.pt(), weight);
            registry.fill(HIST("D0D0bar_oneMassHypo/hMassVsPtD0EffCorr"), d0d0bar.mLambda(), d0d0bar.pt(), weight);
            registry.fill(HIST("hPtD0"), d0d0bar.pt());
            registry.fill(HIST("hPhiD0"), d0d0bar.phi());
            registry.fill(HIST("hEtaD0"), d0d0bar.eta());
          }
        }
        if (d0d0bar.mAntiLambda() > 0.0f) {
          registry.fill(HIST("D0D0bar_doubleMassHypo/hMassVsPtEffCorr"), d0d0bar.mAntiLambda(), d0d0bar.pt(), weight);
          registry.fill(HIST("D0D0bar_doubleMassHypo/hMassVsPtD0barEffCorr"), d0d0bar.mAntiLambda(), d0d0bar.pt(), weight);
          if (d0d0bar.mLambda() < 0.0f) {
            registry.fill(HIST("D0D0bar_oneMassHypo/hMassVsPtEffCorr"), d0d0bar.mAntiLambda(), d0d0bar.pt(), weight);
            registry.fill(HIST("D0D0bar_oneMassHypo/hMassVsPtD0barEffCorr"), d0d0bar.mAntiLambda(), d0d0bar.pt(), weight);
            registry.fill(HIST("hPtD0bar"), d0d0bar.pt());
            registry.fill(HIST("hPhiD0bar"), d0d0bar.phi());
            registry.fill(HIST("hEtaD0bar"), d0d0bar.eta());
          }
        }
      } else {
        if (d0d0bar.mLambda() > 0.0f) {
          registry.fill(HIST("D0D0bar_doubleMassHypo/hMassVsPt"), d0d0bar.mLambda(), d0d0bar.pt());
          registry.fill(HIST("D0D0bar_doubleMassHypo/hMassVsPtD0"), d0d0bar.mLambda(), d0d0bar.pt());
          if (ConfFill.fillBDTvsPtVsMass) {
            registry.fill(HIST("DebugBdt/hBdtScoresVsMassVsPtD0"), d0d0bar.decayVtxY(), d0d0bar.decayVtxZ(), d0d0bar.mLambda(), d0d0bar.pt());
          }
          if (d0d0bar.mAntiLambda() < 0.0f) {
            registry.fill(HIST("D0D0bar_oneMassHypo/hMassVsPt"), d0d0bar.mLambda(), d0d0bar.pt());
            registry.fill(HIST("D0D0bar_oneMassHypo/hMassVsPtD0"), d0d0bar.mLambda(), d0d0bar.pt());
            registry.fill(HIST("hPtD0"), d0d0bar.pt());
            registry.fill(HIST("hPhiD0"), d0d0bar.phi());
            registry.fill(HIST("hEtaD0"), d0d0bar.eta());
          }
        }
        if (d0d0bar.mAntiLambda() > 0.0f) {
          registry.fill(HIST("D0D0bar_doubleMassHypo/hMassVsPt"), d0d0bar.mAntiLambda(), d0d0bar.pt());
          registry.fill(HIST("D0D0bar_doubleMassHypo/hMassVsPtD0bar"), d0d0bar.mAntiLambda(), d0d0bar.pt());
          if (ConfFill.fillBDTvsPtVsMass) {
            registry.fill(HIST("DebugBdt/hBdtScoresVsMassVsPtD0bar"), d0d0bar.decayVtxY(), d0d0bar.decayVtxZ(), d0d0bar.mAntiLambda(), d0d0bar.pt());
          }
          if (d0d0bar.mLambda() < 0.0f) {
            registry.fill(HIST("D0D0bar_oneMassHypo/hMassVsPt"), d0d0bar.mAntiLambda(), d0d0bar.pt());
            registry.fill(HIST("D0D0bar_oneMassHypo/hMassVsPtD0bar"), d0d0bar.mAntiLambda(), d0d0bar.pt());
            registry.fill(HIST("hPtD0bar"), d0d0bar.pt());
            registry.fill(HIST("hPhiD0bar"), d0d0bar.phi());
            registry.fill(HIST("hEtaD0bar"), d0d0bar.eta());
          }
        }
      }
    }
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processAllDmesons, "Enable processing over all D meson candidates", false);

  void processD0Children(o2::aod::FdCollision const& col, FemtoFullParticles const&)
  {
    auto groupPartsD0D0barChildren = partsDmesonsChildren->sliceByCached(aod::femtouniverseparticle::fdCollisionId, col.globalIndex(), cache);

    // loop over D mesons childen
    for (auto const& daughD0D0bar : groupPartsD0D0barChildren) {
      registry.fill(HIST("hPtDaughters"), daughD0D0bar.pt());
      registry.fill(HIST("hSignDaughters"), daughD0D0bar.mLambda());
      // filling QA plots for D0 mesons' positive daughters (K+)
      if (daughD0D0bar.mLambda() == 1 && (daughD0D0bar.mAntiLambda() == 1 || daughD0D0bar.mAntiLambda() == 0)) {
        qaRegistry.fill(HIST("D0_pos_daugh/pt"), daughD0D0bar.pt());
        qaRegistry.fill(HIST("D0_pos_daugh/eta"), daughD0D0bar.eta());
        qaRegistry.fill(HIST("D0_pos_daugh/phi"), daughD0D0bar.phi());
      }
      // filling QA plots for D0 mesons' negative daughters (pi-)
      if (daughD0D0bar.mLambda() == -1 && (daughD0D0bar.mAntiLambda() == 1 || daughD0D0bar.mAntiLambda() == 0)) {
        qaRegistry.fill(HIST("D0_neg_daugh/pt"), daughD0D0bar.pt());
        qaRegistry.fill(HIST("D0_neg_daugh/eta"), daughD0D0bar.eta());
        qaRegistry.fill(HIST("D0_neg_daugh/phi"), daughD0D0bar.phi());
      }
      // filling QA plots for D0bar mesons' positive daughters (pi+)
      if (daughD0D0bar.mLambda() == 1 && (daughD0D0bar.mAntiLambda() == -1 || daughD0D0bar.mAntiLambda() == 0)) {
        qaRegistry.fill(HIST("D0bar_pos_daugh/pt"), daughD0D0bar.pt());
        qaRegistry.fill(HIST("D0bar_pos_daugh/eta"), daughD0D0bar.eta());
        qaRegistry.fill(HIST("D0bar_pos_daugh/phi"), daughD0D0bar.phi());
      }
      // filling QA plots for D0bar mesons' negative daughters (K-)
      if (daughD0D0bar.mLambda() == -1 && (daughD0D0bar.mAntiLambda() == -1 || daughD0D0bar.mAntiLambda() == 0)) {
        qaRegistry.fill(HIST("D0bar_neg_daugh/pt"), daughD0D0bar.pt());
        qaRegistry.fill(HIST("D0bar_neg_daugh/eta"), daughD0D0bar.eta());
        qaRegistry.fill(HIST("D0bar_neg_daugh/phi"), daughD0D0bar.phi());
      }
    }
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processD0Children, "Enable processing over daughters of D0 meson candidates", false);

  /// This function processes the same event and takes care of all the histogramming
  /// \todo the trivial loops over the tracks should be factored out since they will be common to all combinations of T-T, T-V0, V0-V0, ...
  /// @tparam PartitionType
  /// @tparam PartType
  /// @tparam isMC: enables Monte Carlo truth specific histograms
  /// @param groupPartsTrack partition for the first particle passed by the process function
  /// @param groupPartsD0 partition for the second particle passed by the process function
  /// @param parts femtoUniverseParticles table (in case of Monte Carlo joined with FemtoUniverseMCLabels)
  /// @param magFieldTesla magnetic field of the collision
  /// @param multCol multiplicity of the collision
  template <bool isMC, typename PartitionType, typename PartType>
  void doSameEvent(PartitionType const& groupPartsTrack, PartitionType const& groupPartsD0, PartType const& parts, float magFieldTesla, int multCol, bool fillChargeConjugate = false)
  {
    /// Loop over D0/D0bar mesons; filling QA plots for D0/D0bar candidates
    for (auto const& d0candidate : groupPartsD0) {
      trackHistoPartD0D0bar.fillQA<isMC, false>(d0candidate);
    }
    // Loop over tracks; filling QA plots for tracks
    for (auto const& track : groupPartsTrack) {
      if (!passesAdditionalTrackCut(track)) {
        continue;
      }
      if (ConfTrack.confIsTrackIdentified) {
        const float pidMomentum = ConfTrack.confUsePtThresholdForPid ? track.pt() : track.p();
        if (!isParticleNSigma(pidMomentum, trackCuts.getNsigmaTPC(track, o2::track::PID::Proton), trackCuts.getNsigmaTOF(track, o2::track::PID::Proton), trackCuts.getNsigmaTPC(track, o2::track::PID::Pion), trackCuts.getNsigmaTOF(track, o2::track::PID::Pion), trackCuts.getNsigmaTPC(track, o2::track::PID::Kaon), trackCuts.getNsigmaTOF(track, o2::track::PID::Kaon))) {
          continue;
        }
        if (ConfTrack.confDoPartNsigmaRejection && isParticleNSigmaRejected(pidMomentum, trackCuts.getNsigmaTPC(track, o2::track::PID::Pion), trackCuts.getNsigmaTOF(track, o2::track::PID::Pion), trackCuts.getNsigmaTPC(track, o2::track::PID::Kaon), trackCuts.getNsigmaTOF(track, o2::track::PID::Kaon), trackCuts.getNsigmaTPC(track, o2::track::PID::Proton), trackCuts.getNsigmaTOF(track, o2::track::PID::Proton))) {
          continue;
        }
      }
      trackHistoPartTrack.fillQA<isMC, true>(track);
    }
    /// Now build the combinations
    for (auto const& [track, d0candidate] : combinations(CombinationsFullIndexPolicy(groupPartsTrack, groupPartsD0))) {
      if (!passesAdditionalTrackCut(track)) {
        continue;
      }
      if (ConfTrack.confIsTrackIdentified) {
        const float pidMomentum = ConfTrack.confUsePtThresholdForPid ? track.pt() : track.p();
        if (!isParticleNSigma(pidMomentum, trackCuts.getNsigmaTPC(track, o2::track::PID::Proton), trackCuts.getNsigmaTOF(track, o2::track::PID::Proton), trackCuts.getNsigmaTPC(track, o2::track::PID::Pion), trackCuts.getNsigmaTOF(track, o2::track::PID::Pion), trackCuts.getNsigmaTPC(track, o2::track::PID::Kaon), trackCuts.getNsigmaTOF(track, o2::track::PID::Kaon))) {
          continue;
        }
        if (ConfTrack.confDoPartNsigmaRejection && isParticleNSigmaRejected(pidMomentum, trackCuts.getNsigmaTPC(track, o2::track::PID::Pion), trackCuts.getNsigmaTOF(track, o2::track::PID::Pion), trackCuts.getNsigmaTPC(track, o2::track::PID::Kaon), trackCuts.getNsigmaTOF(track, o2::track::PID::Kaon), trackCuts.getNsigmaTPC(track, o2::track::PID::Proton), trackCuts.getNsigmaTOF(track, o2::track::PID::Proton))) {
          continue;
        }
      }
      // Soft Pion Removal
      if (ConfDmesons.confRemoveSoftPions) {
        if (softPionRemoval.isSoftPion(track, d0candidate, parts, ConfDmesons.confSoftPionD0Flag, ConfDmesons.confSoftPionD0barFlag, ConfDmesons.sigmaSoftPiInvMass)) {
          continue;
        }
      }
      // // Close Pair Rejection
      if (ConfCPR.confIsCPR.value) {
        if (pairCloseRejection.isClosePair(track, d0candidate, parts, magFieldTesla, femto_universe_container::EventType::same)) {
          continue;
        }
      }
      // Track Cleaning
      if (!pairCleaner.isCleanPair(track, d0candidate, parts)) {
        continue;
      }
      // Efficiency
      weight = 1.0f;
      if (doEfficiencyCorr) {
        weight = efficiencyCalculator.getWeight(ParticleNo::ONE, track.pt()) * efficiencyCalculator.getWeight(ParticleNo::TWO, d0candidate.pt());
      }
      // Enable part-part or part-antipart pairs
      const bool isLS = d0candidate.mLambda() * track.sign() > 0 || d0candidate.mAntiLambda() * track.sign() > 0;
      const bool isULS = d0candidate.mLambda() * track.sign() < 0 || d0candidate.mAntiLambda() * track.sign() < 0;

      if (fillChargeConjugate) {
        if (isLS) {
          sameEventLS.setPair<isMC>(track, d0candidate, multCol, ConfBothTracks.confUse3D, weight);
        }
        if (isULS) {
          sameEventULS.setPair<isMC>(track, d0candidate, multCol, ConfBothTracks.confUse3D, weight);
        }
      } else {
        sameEventAngularCont.setPair<isMC>(track, d0candidate, multCol, ConfBothTracks.confUse3D, weight);
      }
    }
  }

  /// process function to call doSameEvent with Data
  /// call this process function if you want to get signal D0-track pairs
  /// \param col subscribe to the collision table (Data)
  /// \param parts subscribe to the femtoUniverseParticleTable
  void processSameEventSigD0(o2::aod::FdCollision const& col, FemtoFullParticles const& parts)
  {
    fillCollision(col);

    auto groupedTracks = partsTrack->sliceByCached(aod::femtouniverseparticle::fdCollisionId, col.globalIndex(), cache);
    auto groupedD0s = partSigD0s->sliceByCached(aod::femtouniverseparticle::fdCollisionId, col.globalIndex(), cache);

    doSameEvent<false>(groupedTracks, groupedD0s, parts, col.magField(), col.multNtr());
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processSameEventSigD0, "Enable processing same event for signal D0-track pairs", false);

  void processSameEventSigD0bar(o2::aod::FdCollision const& col, FemtoFullParticles const& parts)
  {
    fillCollision(col);

    auto groupedTracks = partsTrack->sliceByCached(aod::femtouniverseparticle::fdCollisionId, col.globalIndex(), cache);
    auto groupedD0bars = partSigD0bars->sliceByCached(aod::femtouniverseparticle::fdCollisionId, col.globalIndex(), cache);

    doSameEvent<false>(groupedTracks, groupedD0bars, parts, col.magField(), col.multNtr());
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processSameEventSigD0bar, "Enable processing same event for signal D0bar-track pairs", false);

  /// process function for to call doSameEvent with Data
  /// call this process function to obtain corrrelations of LS ((anti-)part-(anti-)part) and ULS (part-antipart) pairs
  void processSameEventSigChargeConj(o2::aod::FdCollision const& col, FemtoFullParticles const& parts)
  {
    fillCollision(col);

    auto groupedTracks = partsTrack->sliceByCached(aod::femtouniverseparticle::fdCollisionId, col.globalIndex(), cache);
    auto groupedD0D0bars = partSigD0D0bars->sliceByCached(aod::femtouniverseparticle::fdCollisionId, col.globalIndex(), cache);

    doSameEvent<false>(groupedTracks, groupedD0D0bars, parts, col.magField(), col.multNtr(), true);
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processSameEventSigChargeConj, "Enable processing same event with signal D cand. for either LS or ULS pairs", false);

  /// process function to call doSameEvent with Data
  /// call processSameEventSideBandD0 to obtain the correlation for D0 candidates from side-band regions
  void processSameEventSideBandD0(o2::aod::FdCollision const& col, FemtoFullParticles const& parts)
  {
    fillCollision(col);

    auto groupedTracks = partsTrack->sliceByCached(aod::femtouniverseparticle::fdCollisionId, col.globalIndex(), cache);
    auto groupedD0s = partSidebandD0s->sliceByCached(aod::femtouniverseparticle::fdCollisionId, col.globalIndex(), cache);

    doSameEvent<false>(groupedTracks, groupedD0s, parts, col.magField(), col.multNtr());
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processSameEventSideBandD0, "Enable processing same event for sideband D0-track pairs", false);

  void processSameEventSideBandD0bar(o2::aod::FdCollision const& col, FemtoFullParticles const& parts)
  {
    fillCollision(col);

    auto groupedTracks = partsTrack->sliceByCached(aod::femtouniverseparticle::fdCollisionId, col.globalIndex(), cache);
    auto groupedD0bars = partSidebandD0bars->sliceByCached(aod::femtouniverseparticle::fdCollisionId, col.globalIndex(), cache);

    doSameEvent<false>(groupedTracks, groupedD0bars, parts, col.magField(), col.multNtr());
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processSameEventSideBandD0bar, "Enable processing same event for sideband D0bar-track pairs", false);

  void processSameEventSideBandChargeConj(o2::aod::FdCollision const& col, FemtoFullParticles const& parts)
  {
    fillCollision(col);

    auto groupedTracks = partsTrack->sliceByCached(aod::femtouniverseparticle::fdCollisionId, col.globalIndex(), cache);
    auto groupedD0D0bars = partSidebandD0D0bars->sliceByCached(aod::femtouniverseparticle::fdCollisionId, col.globalIndex(), cache);

    doSameEvent<false>(groupedTracks, groupedD0D0bars, parts, col.magField(), col.multNtr(), true);
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processSameEventSideBandChargeConj, "Enable processing same event with sideband D cand. for either LS or ULS pairs", false);

  /// process function for to call doSameEvent with Monte Carlo
  /// \param col subscribe to the collision table (Monte Carlo Reconstructed)
  /// \param parts subscribe to joined table FemtoUniverseParticles and FemtoUniverseMCLables to access Monte Carlo truth
  /// \param FemtoUniverseMCParticles subscribe to the Monte Carlo truth table
  void processSameEventMCRecoSignal(aod::FdCollision const& col, FemtoMcParticles const& parts, aod::FdMCParticles const&)
  {
    fillCollision(col);

    auto theGroupPartsD0 = partsPromptD0MCReco->sliceByCached(aod::femtouniverseparticle::fdCollisionId, col.globalIndex(), cache);
    auto theGroupPartsD0bar = partsPromptD0barMCReco->sliceByCached(aod::femtouniverseparticle::fdCollisionId, col.globalIndex(), cache);
    auto theGroupPartsTrack = partsTrackMCReco->sliceByCached(aod::femtouniverseparticle::fdCollisionId, col.globalIndex(), cache);

    switch (confChooseD0trackCorr) {
      case 0:
        doSameEvent<false>(theGroupPartsTrack, theGroupPartsD0, parts, col.magField(), col.multNtr());
        break;
      case 1:
        doSameEvent<false>(theGroupPartsTrack, theGroupPartsD0bar, parts, col.magField(), col.multNtr());
        break;
      default:
        break;
    }
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processSameEventMCRecoSignal, "MC Reco - enable processing same event for D0/D0bar signal cand.", false);

  /// process function for to call doSameEvent with Monte Carlo
  /// \param col subscribe to the collision table (Monte Carlo Reconstructed)
  /// \param parts subscribe to joined table FemtoUniverseParticles and FemtoUniverseMCLables to access Monte Carlo truth
  /// \param FemtoUniverseMCParticles subscribe to the Monte Carlo truth table
  void processSameEventMCRecoSB(aod::FdCollision const& col, FemtoMcParticles const& parts, aod::FdMCParticles const&)
  {
    fillCollision(col);

    auto theGroupPartsD0 = partsPromptD0MCRecoSB->sliceByCached(aod::femtouniverseparticle::fdCollisionId, col.globalIndex(), cache);
    auto theGroupPartsD0bar = partsPromptD0barMCRecoSB->sliceByCached(aod::femtouniverseparticle::fdCollisionId, col.globalIndex(), cache);
    auto theGroupPartsTrack = partsTrackMCReco->sliceByCached(aod::femtouniverseparticle::fdCollisionId, col.globalIndex(), cache);

    switch (confChooseD0trackCorr) {
      case 0:
        doSameEvent<false>(theGroupPartsTrack, theGroupPartsD0, parts, col.magField(), col.multNtr());
        break;
      case 1:
        doSameEvent<false>(theGroupPartsTrack, theGroupPartsD0bar, parts, col.magField(), col.multNtr());
        break;
      default:
        break;
    }
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processSameEventMCRecoSB, "MC Reco - enable processing same event for D0/D0bar side-band cand.", false);

  /// process function for to call doSameEvent with Monte Carlo
  /// \param col subscribe to the collision table
  /// \param parts subscribe to the joined table FemtoUniverseParticles and FemtoUniverseMCLables to access Monte Carlo truth
  /// \param FdMCParticles subscribe to the Monte Carlo truth table
  void processSameEventMcTruth(aod::FdCollision const& col, FemtoMcParticles const& parts, aod::FdMCParticles const&)
  {
    fillCollision(col);
    /// !!! needs to be finished -> add possibility to change between D0 and D0bar
    auto theGroupTruthD0s = partsD0MCTruth->sliceByCached(aod::femtouniverseparticle::fdCollisionId, col.globalIndex(), cache);
    auto theGroupTruthTracks = partsTrackMCTruth->sliceByCached(aod::femtouniverseparticle::fdCollisionId, col.globalIndex(), cache);

    doSameEvent<true>(theGroupTruthTracks, theGroupTruthD0s, parts, col.magField(), col.multNtr());
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processSameEventMcTruth, "MC Truth - enable processing same event", false);

  /// This function processes the mixed event
  /// \todo the trivial loops over the collisions and tracks should be factored out since they will be common to all combinations of T-T, T-V0, V0-V0, ...
  /// \tparam PartitionType
  /// \tparam PartType
  /// \tparam isMC: enables Monte Carlo truth specific histograms
  /// \param groupPartsTrack partition for the identified passed by the process function
  /// \param groupPartsD0 partition for D0 meson passed by the process function
  /// \param parts femtoUniverseParticles table (in case of Monte Carlo joined with FemtoUniverseMCLabels)
  /// \param magFieldTesla magnetic field of the collision
  /// \param multCol multiplicity of the collision
  template <bool isMC, typename PartitionType, typename PartType>
  void doMixedEvent(PartitionType const& groupPartsTrack, PartitionType const& groupPartsD0, PartType const& parts, float magFieldTesla, int multCol, bool fillChargeConjugate = false)
  {
    for (auto const& [track, d0candidate] : combinations(CombinationsFullIndexPolicy(groupPartsTrack, groupPartsD0))) {
      if (!passesAdditionalTrackCut(track)) {
        continue;
      }
      if (ConfTrack.confIsTrackIdentified) {
        const float pidMomentum = ConfTrack.confUsePtThresholdForPid ? track.pt() : track.p();
        if (!isParticleNSigma(pidMomentum, trackCuts.getNsigmaTPC(track, o2::track::PID::Proton), trackCuts.getNsigmaTOF(track, o2::track::PID::Proton), trackCuts.getNsigmaTPC(track, o2::track::PID::Pion), trackCuts.getNsigmaTOF(track, o2::track::PID::Pion), trackCuts.getNsigmaTPC(track, o2::track::PID::Kaon), trackCuts.getNsigmaTOF(track, o2::track::PID::Kaon))) {
          continue;
        }
        if (ConfTrack.confDoPartNsigmaRejection && isParticleNSigmaRejected(pidMomentum, trackCuts.getNsigmaTPC(track, o2::track::PID::Pion), trackCuts.getNsigmaTOF(track, o2::track::PID::Pion), trackCuts.getNsigmaTPC(track, o2::track::PID::Kaon), trackCuts.getNsigmaTOF(track, o2::track::PID::Kaon), trackCuts.getNsigmaTPC(track, o2::track::PID::Proton), trackCuts.getNsigmaTOF(track, o2::track::PID::Proton))) {
          continue;
        }
      }
      // // Soft Pion Removal
      if (ConfDmesons.confRemoveSoftPions) {
        if (softPionRemoval.isSoftPion(track, d0candidate, parts, ConfDmesons.confSoftPionD0Flag, ConfDmesons.confSoftPionD0barFlag, ConfDmesons.sigmaSoftPiInvMass)) {
          continue;
        }
      }
      // // Close Pair Rejection
      if (ConfCPR.confIsCPR.value) {
        if (pairCloseRejection.isClosePair(track, d0candidate, parts, magFieldTesla, femto_universe_container::EventType::mixed)) {
          continue;
        }
      }
      // // Track Cleaning
      if (!pairCleaner.isCleanPair(track, d0candidate, parts)) {
        continue;
      }
      // Efficiency
      weight = 1.0f;
      if (doEfficiencyCorr) {
        weight = efficiencyCalculator.getWeight(ParticleNo::ONE, track.pt()) * efficiencyCalculator.getWeight(ParticleNo::TWO, d0candidate.pt());
      }
      // Enable part-part or part-antipart pairs
      const bool isLS = d0candidate.mLambda() * track.sign() > 0 || d0candidate.mAntiLambda() * track.sign() > 0;
      const bool isULS = d0candidate.mLambda() * track.sign() < 0 || d0candidate.mAntiLambda() * track.sign() < 0;

      if (fillChargeConjugate) {
        if (isLS) {
          mixedEventLS.setPair<isMC>(track, d0candidate, multCol, ConfBothTracks.confUse3D, weight);
        }
        if (isULS) {
          mixedEventULS.setPair<isMC>(track, d0candidate, multCol, ConfBothTracks.confUse3D, weight);
        }
      } else {
        mixedEventAngularCont.setPair<isMC>(track, d0candidate, multCol, ConfBothTracks.confUse3D, weight);
      }
    }
  }

  /// process function for to call doMixedEvent with Data
  /// call this process function if you need D0-track ME function
  /// @param cols subscribe to the collisions table (Data)
  /// @param parts subscribe to the femtoUniverseParticleTable
  void processMixedEventSigD0(o2::aod::FdCollisions const& cols, FemtoFullParticles const& parts)
  {
    for (auto const& [collision1, collision2] : soa::selfCombinations(colBinning, confNEventsMix, -1, cols, cols)) {

      const int multiplicityCol = collision1.multNtr();
      mixQaRegistry.fill(HIST("MixingQA/hMECollisionBins"), colBinning.getBin({collision1.posZ(), multiplicityCol}));

      auto groupedTracks = partsTrack->sliceByCached(aod::femtouniverseparticle::fdCollisionId, collision2.globalIndex(), cache);
      auto groupedD0s = partSigD0s->sliceByCached(aod::femtouniverseparticle::fdCollisionId, collision1.globalIndex(), cache);

      const auto& magFieldTesla1 = collision1.magField();
      const auto& magFieldTesla2 = collision2.magField();

      if (magFieldTesla1 != magFieldTesla2) {
        continue;
      }
      doMixedEvent<false>(groupedTracks, groupedD0s, parts, magFieldTesla1, multiplicityCol);
    }
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processMixedEventSigD0, "Enable processing signal D0-track mixed events", false);

  void processMixedEventSigD0bar(o2::aod::FdCollisions const& cols, FemtoFullParticles const& parts)
  {
    for (auto const& [collision1, collision2] : soa::selfCombinations(colBinning, confNEventsMix, -1, cols, cols)) {

      const int multiplicityCol = collision1.multNtr();
      mixQaRegistry.fill(HIST("MixingQA/hMECollisionBins"), colBinning.getBin({collision1.posZ(), multiplicityCol}));

      auto groupedTracks = partsTrack->sliceByCached(aod::femtouniverseparticle::fdCollisionId, collision2.globalIndex(), cache);
      auto groupedD0bars = partSigD0bars->sliceByCached(aod::femtouniverseparticle::fdCollisionId, collision1.globalIndex(), cache);

      const auto& magFieldTesla1 = collision1.magField();
      const auto& magFieldTesla2 = collision2.magField();

      if (magFieldTesla1 != magFieldTesla2) {
        continue;
      }
      doMixedEvent<false>(groupedTracks, groupedD0bars, parts, magFieldTesla1, multiplicityCol);
    }
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processMixedEventSigD0bar, "Enable processing signal D0bar-track mixed events", false);

  /// process function for to call doMixedEvent with Data
  /// call this process function to include candidates which pass as well the selection for both D0 and D0bar candidates
  /// @param cols subscribe to the collisions table (Data)
  /// @param parts subscribe to the femtoUniverseParticleTable
  void processMixedEventSigChargeConj(o2::aod::FdCollisions const& cols, FemtoFullParticles const& parts)
  {
    for (auto const& [collision1, collision2] : soa::selfCombinations(colBinning, confNEventsMix, -1, cols, cols)) {

      const int multiplicityCol = collision1.multNtr();
      mixQaRegistry.fill(HIST("MixingQA/hMECollisionBins"), colBinning.getBin({collision1.posZ(), multiplicityCol}));

      auto groupedTracks = partsTrack->sliceByCached(aod::femtouniverseparticle::fdCollisionId, collision2.globalIndex(), cache);
      auto groupedD0D0bars = partSigD0D0bars->sliceByCached(aod::femtouniverseparticle::fdCollisionId, collision1.globalIndex(), cache);

      const auto& magFieldTesla1 = collision1.magField();
      const auto& magFieldTesla2 = collision2.magField();

      if (magFieldTesla1 != magFieldTesla2) {
        continue;
      }
      doMixedEvent<false>(groupedTracks, groupedD0D0bars, parts, magFieldTesla1, multiplicityCol, true);
    }
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processMixedEventSigChargeConj, "Enable processing mixed events with D cand. for either LS or ULS pairs", false);

  /// process function for to call doMixedEvent with Data
  /// call this process to obtain the function for D0/D0bar candidates from side-band regions
  /// @param cols subscribe to the collisions table (Data)
  /// @param parts subscribe to the femtoUniverseParticleTable
  void processMixedEventSideBandD0(o2::aod::FdCollisions const& cols, FemtoFullParticles const& parts)
  {
    for (auto const& [collision1, collision2] : soa::selfCombinations(colBinning, confNEventsMix, -1, cols, cols)) {

      const int multiplicityCol = collision1.multNtr();
      mixQaRegistry.fill(HIST("MixingQA/hMECollisionBins"), colBinning.getBin({collision1.posZ(), multiplicityCol}));

      auto groupedTracks = partsTrack->sliceByCached(aod::femtouniverseparticle::fdCollisionId, collision2.globalIndex(), cache);
      auto groupedD0s = partSidebandD0s->sliceByCached(aod::femtouniverseparticle::fdCollisionId, collision1.globalIndex(), cache);

      const auto& magFieldTesla1 = collision1.magField();
      const auto& magFieldTesla2 = collision2.magField();

      if (magFieldTesla1 != magFieldTesla2) {
        continue;
      }
      doMixedEvent<false>(groupedTracks, groupedD0s, parts, magFieldTesla1, multiplicityCol);
    }
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processMixedEventSideBandD0, "Enable processing mixed events for D0-track pairs", false);

  void processMixedEventSideBandD0bar(o2::aod::FdCollisions const& cols, FemtoFullParticles const& parts)
  {
    for (auto const& [collision1, collision2] : soa::selfCombinations(colBinning, confNEventsMix, -1, cols, cols)) {

      const int multiplicityCol = collision1.multNtr();
      mixQaRegistry.fill(HIST("MixingQA/hMECollisionBins"), colBinning.getBin({collision1.posZ(), multiplicityCol}));

      auto groupedTracks = partsTrack->sliceByCached(aod::femtouniverseparticle::fdCollisionId, collision2.globalIndex(), cache);
      auto groupedD0bars = partSidebandD0bars->sliceByCached(aod::femtouniverseparticle::fdCollisionId, collision1.globalIndex(), cache);

      const auto& magFieldTesla1 = collision1.magField();
      const auto& magFieldTesla2 = collision2.magField();

      if (magFieldTesla1 != magFieldTesla2) {
        continue;
      }
      doMixedEvent<false>(groupedTracks, groupedD0bars, parts, magFieldTesla1, multiplicityCol);
    }
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processMixedEventSideBandD0bar, "Enable processing mixed events for D0bar-track pairs", false);

  void processMixedEventSideBandChargeConj(o2::aod::FdCollisions const& cols, FemtoFullParticles const& parts)
  {
    for (auto const& [collision1, collision2] : soa::selfCombinations(colBinning, confNEventsMix, -1, cols, cols)) {

      const int multiplicityCol = collision1.multNtr();
      mixQaRegistry.fill(HIST("MixingQA/hMECollisionBins"), colBinning.getBin({collision1.posZ(), multiplicityCol}));

      auto groupedTracks = partsTrack->sliceByCached(aod::femtouniverseparticle::fdCollisionId, collision2.globalIndex(), cache);
      auto groupedD0D0bars = partSidebandD0D0bars->sliceByCached(aod::femtouniverseparticle::fdCollisionId, collision1.globalIndex(), cache);

      const auto& magFieldTesla1 = collision1.magField();
      const auto& magFieldTesla2 = collision2.magField();

      if (magFieldTesla1 != magFieldTesla2) {
        continue;
      }
      doMixedEvent<false>(groupedTracks, groupedD0D0bars, parts, magFieldTesla1, multiplicityCol, true);
    }
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processMixedEventSideBandChargeConj, "Enable processing mixed events for D0bar-track pairs", false);

  /// brief process function for to call doMixedEvent with Monte Carlo
  /// @param cols subscribe to the collisions table (Monte Carlo Reconstructed)
  /// @param parts subscribe to joined table FemtoUniverseParticles and FemtoUniverseMCLables to access Monte Carlo truth
  /// @param FemtoUniverseMCParticles subscribe to the Monte Carlo truth table
  void processMixedEventMCRecoSignal(aod::FdCollisions const& cols, FemtoMcParticles const& parts, aod::FdMCParticles const&)
  {
    for (auto const& [collision1, collision2] : soa::selfCombinations(colBinning, confNEventsMix, -1, cols, cols)) {

      const int multiplicityCol = collision1.multNtr();
      mixQaRegistry.fill(HIST("MixingQA/hMECollisionBins"), colBinning.getBin({collision1.posZ(), multiplicityCol}));

      auto groupPartsTrack = partsTrackMCReco->sliceByCached(aod::femtouniverseparticle::fdCollisionId, collision2.globalIndex(), cache);
      auto groupPartsD0 = partsPromptD0MCReco->sliceByCached(aod::femtouniverseparticle::fdCollisionId, collision1.globalIndex(), cache);
      auto groupPartsD0bar = partsPromptD0barMCReco->sliceByCached(aod::femtouniverseparticle::fdCollisionId, collision1.globalIndex(), cache);

      const auto& magFieldTesla1 = collision1.magField();
      const auto& magFieldTesla2 = collision2.magField();

      if (magFieldTesla1 != magFieldTesla2) {
        continue;
      }

      switch (confChooseD0trackCorr) {
        case 0:
          doMixedEvent<false>(groupPartsTrack, groupPartsD0, parts, magFieldTesla1, multiplicityCol);
          break;
        case 1:
          doMixedEvent<false>(groupPartsTrack, groupPartsD0bar, parts, magFieldTesla1, multiplicityCol);
          break;
        default:
          break;
      }
    }
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processMixedEventMCRecoSignal, "MC Reco - enable processing mixed events for D0/D0bar signal cand.", false);

  /// brief process function for to call doMixedEvent with Monte Carlo Reco
  /// @param cols subscribe to the collisions table (Monte Carlo Reconstructed)
  /// @param parts subscribe to joined table FemtoUniverseParticles and FemtoUniverseMCLables to access Monte Carlo truth
  /// @param FemtoUniverseMCParticles subscribe to the Monte Carlo truth table
  void processMixedEventMCRecoSB(aod::FdCollisions const& cols, FemtoMcParticles const& parts, aod::FdMCParticles const&)
  {
    for (auto const& [collision1, collision2] : soa::selfCombinations(colBinning, confNEventsMix, -1, cols, cols)) {

      const int multiplicityCol = collision1.multNtr();
      mixQaRegistry.fill(HIST("MixingQA/hMECollisionBins"), colBinning.getBin({collision1.posZ(), multiplicityCol}));

      auto groupPartsTrack = partsTrackMCReco->sliceByCached(aod::femtouniverseparticle::fdCollisionId, collision2.globalIndex(), cache);
      auto groupPartsD0 = partsPromptD0MCRecoSB->sliceByCached(aod::femtouniverseparticle::fdCollisionId, collision1.globalIndex(), cache);
      auto groupPartsD0bar = partsPromptD0barMCRecoSB->sliceByCached(aod::femtouniverseparticle::fdCollisionId, collision1.globalIndex(), cache);

      const auto& magFieldTesla1 = collision1.magField();
      const auto& magFieldTesla2 = collision2.magField();

      if (magFieldTesla1 != magFieldTesla2) {
        continue;
      }

      switch (confChooseD0trackCorr) {
        case 0:
          doMixedEvent<false>(groupPartsTrack, groupPartsD0, parts, magFieldTesla1, multiplicityCol);
          break;
        case 1:
          doMixedEvent<false>(groupPartsTrack, groupPartsD0bar, parts, magFieldTesla1, multiplicityCol);
          break;
        default:
          break;
      }
    }
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processMixedEventMCRecoSB, "MC Reco - enable processing mixed events for D0/D0bar side-band cand.", false);

  /// brief process function for to call doMixedEvent with Monte Carlo Reco
  /// @param cols subscribe to the collisions table (Monte Carlo Reconstructed reconstructed)
  /// @param parts subscribe to joined table FemtoUniverseParticles and FemtoUniverseMCLables to access Monte Carlo truth
  /// @param FemtoUniverseMCParticles subscribe to the Monte Carlo truth table
  void processMixedEventMCTruth(aod::FdCollisions const& cols, FemtoMcParticles const& parts, aod::FdMCParticles const&)
  {
    for (auto const& [collision1, collision2] : soa::selfCombinations(colBinning, confNEventsMix, -1, cols, cols)) {

      const int multiplicityCol = collision1.multNtr();
      mixQaRegistry.fill(HIST("MixingQA/hMECollisionBins"), colBinning.getBin({collision1.posZ(), multiplicityCol}));

      auto groupPartsTrack = partsTrackMCReco->sliceByCached(aod::femtouniverseparticle::fdCollisionId, collision2.globalIndex(), cache);
      auto groupPartsD0 = partsD0MCTruth->sliceByCached(aod::femtouniverseparticle::fdCollisionId, collision1.globalIndex(), cache);

      const auto& magFieldTesla1 = collision1.magField();
      const auto& magFieldTesla2 = collision2.magField();

      if (magFieldTesla1 != magFieldTesla2) {
        continue;
      }

      doMixedEvent<true>(groupPartsTrack, groupPartsD0, parts, magFieldTesla1, multiplicityCol);
    }
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processMixedEventMCTruth, "MC Truth - enable processing mixed events for gen. D0/D0bar", false);

  void processMcReco(FemtoMcParticles const& recoParts, aod::FdMCParticles const& mcParts)
  {
    for (auto const& part : recoParts) {
      auto mcPartId = part.fdMCParticleId();
      if (mcPartId == -1) {
        continue; // no MC particle
      }
      const auto& mcpart = mcParts.iteratorAt(mcPartId);
      weight = 1.0f;

      // filling the histograms for identified hadrons
      if ((part.partType() == aod::femtouniverseparticle::ParticleType::kTrack) && (part.pt() > ConfTrack.confTrkPtMin) && (part.pt() < ConfTrack.confTrkPtMax) && (std::abs(part.eta()) < ConfTrack.confTrkEtaMax)) {
        if (part.sign() > 0) {
          if ((mcpart.pdgMCTruth() == PDG_t::kProton) && isProtonNSigma(part.p(), trackCuts.getNsigmaTPC(part, o2::track::PID::Proton), trackCuts.getNsigmaTOF(part, o2::track::PID::Proton))) {
            mcRecoRegistry.fill(HIST("hMcRecPrPt"), part.pt());
            if (mcpart.partOriginMCTruth() == aod::femtouniverse_mc_particle::ParticleOriginMCTruth::kPrimary) {
              mcRecoRegistry.fill(HIST("hMcRecPrPtGenEtaGen"), mcpart.pt(), mcpart.eta());
            }
          }
          if ((mcpart.pdgMCTruth() == PDG_t::kPiPlus) && isPionNSigma(part.p(), trackCuts.getNsigmaTPC(part, o2::track::PID::Pion), trackCuts.getNsigmaTOF(part, o2::track::PID::Pion))) {
            mcRecoRegistry.fill(HIST("hMcRecPipPt"), part.pt());
            if (mcpart.partOriginMCTruth() == aod::femtouniverse_mc_particle::ParticleOriginMCTruth::kPrimary) {
              mcRecoRegistry.fill(HIST("hMcRecPipPtGenEtaGen"), mcpart.pt(), mcpart.eta());
            }
          }
          if ((mcpart.pdgMCTruth() == PDG_t::kKPlus) && isKaonNSigma(part.p(), trackCuts.getNsigmaTPC(part, o2::track::PID::Kaon), trackCuts.getNsigmaTOF(part, o2::track::PID::Kaon))) {
            mcRecoRegistry.fill(HIST("hMcRecKpPt"), part.pt());
            if (mcpart.partOriginMCTruth() == aod::femtouniverse_mc_particle::ParticleOriginMCTruth::kPrimary) {
              mcRecoRegistry.fill(HIST("hMcRecKpPtGenEtaGen"), mcpart.pt(), mcpart.eta());
            }
          }
        } else if (part.sign() < 0) {
          if ((mcpart.pdgMCTruth() == -PDG_t::kProton) && isProtonNSigma(part.p(), trackCuts.getNsigmaTPC(part, o2::track::PID::Proton), trackCuts.getNsigmaTOF(part, o2::track::PID::Proton))) {
            mcRecoRegistry.fill(HIST("hMcRecAntiPrPt"), part.pt());
            if (mcpart.partOriginMCTruth() == aod::femtouniverse_mc_particle::ParticleOriginMCTruth::kPrimary) {
              mcRecoRegistry.fill(HIST("hMcRecAntiPrPtGenEtaGen"), mcpart.pt(), mcpart.eta());
            }
          }
          if ((mcpart.pdgMCTruth() == -PDG_t::kPiPlus) && isPionNSigma(part.p(), trackCuts.getNsigmaTPC(part, o2::track::PID::Pion), trackCuts.getNsigmaTOF(part, o2::track::PID::Pion))) {
            mcRecoRegistry.fill(HIST("hMcRecPimPt"), part.pt());
            if (mcpart.partOriginMCTruth() == aod::femtouniverse_mc_particle::ParticleOriginMCTruth::kPrimary) {
              mcRecoRegistry.fill(HIST("hMcRecPimPtGenEtaGen"), mcpart.pt(), mcpart.eta());
            }
          }
          if ((mcpart.pdgMCTruth() == -PDG_t::kKPlus) && isKaonNSigma(part.p(), trackCuts.getNsigmaTPC(part, o2::track::PID::Kaon), trackCuts.getNsigmaTOF(part, o2::track::PID::Kaon))) {
            mcRecoRegistry.fill(HIST("hMcRecKmPt"), part.pt());
            if (mcpart.partOriginMCTruth() == aod::femtouniverse_mc_particle::ParticleOriginMCTruth::kPrimary) {
              mcRecoRegistry.fill(HIST("hMcRecKmPtGenEtaGen"), mcpart.pt(), mcpart.eta());
            }
          }
        }
      } else if ((part.partType() == aod::femtouniverseparticle::ParticleType::kD0) && (part.pt() > ConfDmesons.confD0CandPtMinReco) && (part.pt() < ConfDmesons.confD0CandPtMaxReco) && (part.decayVtxZ() < ConfMlProb.confMlProbNonPromptMax)) {

        if (mcpart.pdgMCTruth() == Pdg::kD0) {
          mcRecoRegistry.fill(HIST("hMcRecD0"), part.pt(), part.eta());
          mcRecoRegistry.fill(HIST("hMcRecD0Pt"), part.pt());
          mcRecoRegistry.fill(HIST("hMcRecD0Phi"), part.phi());
          registry.fill(HIST("DebugBdtMcReco/hBdtScoresVsPtD0"), part.decayVtxX(), part.decayVtxY(), part.decayVtxZ(), part.pt());

          if (part.tpcNClsFound() == 0) { // prompt candidates
            mcRecoRegistry.fill(HIST("hMcRecD0Prompt"), part.pt(), part.eta());
            mcRecoRegistry.fill(HIST("hMcRecD0PromptPt"), part.pt());
            mcRecoRegistry.fill(HIST("hMcRecD0PromptPhi"), part.phi());
            registry.fill(HIST("DebugBdtMcReco/hBdtScoresVsPtPromptD0"), part.decayVtxX(), part.decayVtxY(), part.decayVtxZ(), part.pt());
          } else if (part.tpcNClsFound() == 1) { // non-prompt candidates
            mcRecoRegistry.fill(HIST("hMcRecD0NonPrompt"), part.pt(), part.eta());
            mcRecoRegistry.fill(HIST("hMcRecD0NonPromptPt"), part.pt());
            mcRecoRegistry.fill(HIST("hMcRecD0NonPromptPhi"), part.phi());
            registry.fill(HIST("DebugBdtMcReco/hBdtScoresVsPtNonPromptD0"), part.decayVtxX(), part.decayVtxY(), part.decayVtxZ(), part.pt());
          }
        } else if (mcpart.pdgMCTruth() == Pdg::kD0Bar) {
          mcRecoRegistry.fill(HIST("hMcRecD0bar"), part.pt(), part.eta());
          mcRecoRegistry.fill(HIST("hMcRecD0barPt"), part.pt());
          mcRecoRegistry.fill(HIST("hMcRecD0barPhi"), part.phi());
          registry.fill(HIST("DebugBdtMcReco/hBdtScoresVsPtD0bar"), part.decayVtxX(), part.decayVtxY(), part.decayVtxZ(), part.pt());

          if (part.tpcNClsFound() == 0) { // prompt candidates
            mcRecoRegistry.fill(HIST("hMcRecD0barPrompt"), part.pt(), part.eta());
            mcRecoRegistry.fill(HIST("hMcRecD0barPromptPt"), part.pt());
            registry.fill(HIST("DebugBdtMcReco/hBdtScoresVsPtPromptD0bar"), part.decayVtxX(), part.decayVtxY(), part.decayVtxZ(), part.pt());
          } else if (part.tpcNClsFound() == 1) { // non-prompt candidates
            mcRecoRegistry.fill(HIST("hMcRecD0barNonPrompt"), part.pt(), part.eta());
            mcRecoRegistry.fill(HIST("hMcRecD0barNonPromptPt"), part.pt());
            registry.fill(HIST("DebugBdtMcReco/hBdtScoresVsPtNonPromptD0bar"), part.decayVtxX(), part.decayVtxY(), part.decayVtxZ(), part.pt());
          }
        }
      }
    }
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processMcReco, "Process MC reco data", false);

  void processMcRecoD0InvMass(FemtoMcParticles const& recoParts)
  {
    for (auto const& part : recoParts) {
      // filling the histograms for identified hadrons
      if ((part.partType() == aod::femtouniverseparticle::ParticleType::kD0) && (part.pt() > ConfDmesons.confD0CandPtMinReco) && (part.pt() < ConfDmesons.confD0CandPtMaxReco) && (part.decayVtxZ() < ConfMlProb.confMlProbNonPromptMax)) {
        // getting the efficiency value
        if (doEfficiencyCorr) {
          weight = efficiencyCalculator.getWeight(ParticleNo::TWO, part.pt());
        } else {
          weight = 1.0f;
        }
        // filling the inv. mass histograms
        if (part.mLambda() > 0) {
          if (part.sign() == o2::hf_decay::hf_cand_2prong::DecayChannelMain::D0ToPiK) {
            mcRecoRegistry.fill(HIST("hMassVsPtD0Sig"), part.mLambda(), part.pt(), weight);
          } else if (part.sign() == -o2::hf_decay::hf_cand_2prong::DecayChannelMain::D0ToPiK) {
            mcRecoRegistry.fill(HIST("hMassVsPtD0Refl"), part.mLambda(), part.pt(), weight);
          } else {
            mcRecoRegistry.fill(HIST("hMassVsPtD0Bkg"), part.mLambda(), part.pt(), weight);
          }
          if (ConfFill.fillCorrBkgs) {
            if (part.sign() == o2::hf_decay::hf_cand_2prong::DecayChannelMain::D0ToPiKPi0) { // D0 -> pi+K-pi0
              mcRecoRegistry.fill(HIST("hMassVsPtD0ToPiKaPi"), part.mLambda(), part.pt(), weight);
            } else if (part.sign() == o2::hf_decay::hf_cand_2prong::DecayChannelMain::D0ToPiPi) { // D0 -> pi+pi-
              mcRecoRegistry.fill(HIST("hMassVsPtD0ToPiPi"), part.mLambda(), part.pt(), weight);
            } else if (part.sign() == o2::hf_decay::hf_cand_2prong::DecayChannelMain::D0ToPiPiPi0) { // D0 -> pi+pi-pi0
              mcRecoRegistry.fill(HIST("hMassVsPtD0ToPiPiPi"), part.mLambda(), part.pt(), weight);
            } else if (part.sign() == o2::hf_decay::hf_cand_2prong::DecayChannelMain::D0ToKK) { // D0 -> K+K-
              mcRecoRegistry.fill(HIST("hMassVsPtD0ToKaKa"), part.mLambda(), part.pt(), weight);
            }
          }
          if (part.tpcNClsFound() == 0) { // prompt candidates
            mcRecoRegistry.fill(HIST("hMassVsPtD0Prompt"), part.mLambda(), part.pt(), weight);
          } else if (part.tpcNClsFound() == 1) { // non-prompt candidates
            mcRecoRegistry.fill(HIST("hMassVsPtD0NonPrompt"), part.mLambda(), part.pt(), weight);
          }
        } else if (part.mAntiLambda() > 0) {
          if (part.sign() == -o2::hf_decay::hf_cand_2prong::DecayChannelMain::D0ToPiK) {
            mcRecoRegistry.fill(HIST("hMassVsPtD0barSig"), part.mAntiLambda(), part.pt(), weight);
          } else if (part.sign() == o2::hf_decay::hf_cand_2prong::DecayChannelMain::D0ToPiK) {
            mcRecoRegistry.fill(HIST("hMassVsPtD0barRefl"), part.mAntiLambda(), part.pt(), weight);
          } else {
            mcRecoRegistry.fill(HIST("hMassVsPtD0barBkg"), part.mAntiLambda(), part.pt(), weight);
          }
          if (ConfFill.fillCorrBkgs) {
            if (part.sign() == -o2::hf_decay::hf_cand_2prong::DecayChannelMain::D0ToPiKPi0) { // D0 -> pi+K-pi0
              mcRecoRegistry.fill(HIST("hMassVsPtD0barToPiKaPi"), part.mAntiLambda(), part.pt(), weight);
            } else if (part.sign() == -o2::hf_decay::hf_cand_2prong::DecayChannelMain::D0ToPiPi) { // D0 -> pi+pi-
              mcRecoRegistry.fill(HIST("hMassVsPtD0barToPiPi"), part.mAntiLambda(), part.pt(), weight);
            } else if (part.sign() == -o2::hf_decay::hf_cand_2prong::DecayChannelMain::D0ToPiPiPi0) { // D0 -> pi+pi-pi0
              mcRecoRegistry.fill(HIST("hMassVsPtD0barToPiPiPi"), part.mAntiLambda(), part.pt(), weight);
            } else if (part.sign() == -o2::hf_decay::hf_cand_2prong::DecayChannelMain::D0ToKK) { // D0 -> K+K-
              mcRecoRegistry.fill(HIST("hMassVsPtD0barToKaKa"), part.mAntiLambda(), part.pt(), weight);
            }
          }
          if (part.tpcNClsFound() == 0) { // prompt candidates
            mcRecoRegistry.fill(HIST("hMassVsPtD0barPrompt"), part.mAntiLambda(), part.pt(), weight);
          } else if (part.tpcNClsFound() == 1) { // non-prompt candidates
            mcRecoRegistry.fill(HIST("hMassVsPtD0barNonPrompt"), part.mAntiLambda(), part.pt(), weight);
          }
        }
      }
    }
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processMcRecoD0InvMass, "Process MC reco inv. mass histograms for D0", false);

  void processMcTruth(aod::FDParticles const& parts)
  {
    for (auto const& part : parts) {
      if (part.partType() != static_cast<uint8_t>(aod::femtouniverseparticle::ParticleType::kMCTruthTrack)) {
        continue;
      }

      const int pdgCode = static_cast<int>(part.tempFitVar());
      const int8_t hfFlagMcGen = static_cast<int8_t>(part.mLambda());
      const int8_t hfFlagMcOrigin = static_cast<int8_t>(part.mAntiLambda());
      const auto& pdgParticle = pdgMC->GetParticle(pdgCode);
      if (!pdgParticle) {
        continue;
      }
      // filling the histograms for generated D0 and D0bar mesons
      if (pdgCode == Pdg::kD0) {
        if (hfFlagMcGen == o2::hf_decay::hf_cand_2prong::DecayChannelMain::D0ToPiK) {
          mcTruthRegistry.fill(HIST("hMcGenD0"), part.pt(), part.eta());
          mcTruthRegistry.fill(HIST("hMcGenD0Pt"), part.pt());
          if (hfFlagMcOrigin == genPromptD0) {
            mcTruthRegistry.fill(HIST("hMcGenD0Prompt"), part.pt(), part.eta());
            mcTruthRegistry.fill(HIST("hMcGenD0PromptPt"), part.pt());
            mcTruthRegistry.fill(HIST("hMcGenD0PromptPtLessBins"), part.pt());
          } else if (hfFlagMcOrigin == genNonPromptD0) {
            mcTruthRegistry.fill(HIST("hMcGenD0NonPrompt"), part.pt(), part.eta());
            mcTruthRegistry.fill(HIST("hMcGenD0NonPromptPt"), part.pt());
            mcTruthRegistry.fill(HIST("hMcGenD0NonPromptPtLessBins"), part.pt());
          }
        }
      }
      if (pdgCode == Pdg::kD0Bar) {
        if (hfFlagMcGen == -o2::hf_decay::hf_cand_2prong::DecayChannelMain::D0ToPiK) {
          mcTruthRegistry.fill(HIST("hMcGenD0bar"), part.pt(), part.eta());
          mcTruthRegistry.fill(HIST("hMcGenD0barPt"), part.pt());
          if (hfFlagMcOrigin == genPromptD0) {
            mcTruthRegistry.fill(HIST("hMcGenD0barPrompt"), part.pt(), part.eta());
            mcTruthRegistry.fill(HIST("hMcGenD0barPromptPt"), part.pt());
            mcTruthRegistry.fill(HIST("hMcGenD0barPromptPtLessBins"), part.pt());
          } else if (hfFlagMcOrigin == genNonPromptD0) {
            mcTruthRegistry.fill(HIST("hMcGenD0barNonPrompt"), part.pt(), part.eta());
            mcTruthRegistry.fill(HIST("hMcGenD0barNonPromptPt"), part.pt());
            mcTruthRegistry.fill(HIST("hMcGenD0barNonPromptPtLessBins"), part.pt());
          }
        }
      }
      // filling the histograms for identified hadrons
      if (part.pt() < ConfTrack.confTrkPtMin || part.pt() > ConfTrack.confTrkPtMax || std::abs(part.eta()) > ConfTrack.confTrkEtaMax) {
        continue;
      }
      if (pdgParticle->Charge() > 0.0) {
        mcTruthRegistry.fill(HIST("hMcGenAllPositivePt"), part.pt());
      }
      if (pdgCode == PDG_t::kPiPlus) {
        mcTruthRegistry.fill(HIST("hMcGenPipPtVsEta"), part.pt(), part.eta());
        mcTruthRegistry.fill(HIST("hMcGenPipPt"), part.pt());
      }
      if (pdgCode == PDG_t::kKPlus) {
        mcTruthRegistry.fill(HIST("hMcGenKpPtVsEta"), part.pt(), part.eta());
        mcTruthRegistry.fill(HIST("hMcGenKpPt"), part.pt());
      }

      if (pdgCode == PDG_t::kProton) {
        mcTruthRegistry.fill(HIST("hMcGenPrPtVsEta"), part.pt(), part.eta());
        mcTruthRegistry.fill(HIST("hMcGenPrPt"), part.pt());
      }

      if (pdgParticle->Charge() < 0.0) {
        mcTruthRegistry.fill(HIST("hMcGenAllNegativePt"), part.pt());
      }
      if (pdgCode == PDG_t::kPiMinus) {
        mcTruthRegistry.fill(HIST("hMcGenPimPtVsEta"), part.pt(), part.eta());
        mcTruthRegistry.fill(HIST("hMcGenPimPt"), part.pt());
      }
      if (pdgCode == PDG_t::kKMinus) {
        mcTruthRegistry.fill(HIST("hMcGenKmPtVsEta"), part.pt(), part.eta());
        mcTruthRegistry.fill(HIST("hMcGenKmPt"), part.pt());
      }
      if (pdgCode == -PDG_t::kProton) {
        mcTruthRegistry.fill(HIST("hMcGenAntiPrPtVsEta"), part.pt(), part.eta());
        mcTruthRegistry.fill(HIST("hMcGenAntiPrPt"), part.pt());
      }
    }
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processMcTruth, "Process MC truth data", false);

  /// \param col subscribe to the collision table (Data)
  /// \param parts subscribe to the femtoUniverseParticleTable
  void processPurityQA(aod::FdCollision const& col, FemtoFullSigmaParticles const&)
  {
    fillCollision(col);

    auto theGroupPartsOne = partsTrackFullSigma->sliceByCached(aod::femtouniverseparticle::fdCollisionId, col.globalIndex(), cache);

    for (const auto& part : theGroupPartsOne) {
      const float pidMomentum = ConfTrack.confUsePtThresholdForPid ? part.pt() : part.p();
      if (!isParticleNSigma(pidMomentum, part.tpcFullNSigmaPr(), part.tofFullNSigmaPr(), part.tpcFullNSigmaPi(), part.tofFullNSigmaPi(), part.tpcFullNSigmaKa(), part.tofFullNSigmaKa())) {
        continue;
      }
      if (ConfTrack.confDoPartNsigmaRejection && isParticleNSigmaRejected(pidMomentum, part.tpcFullNSigmaPi(), part.tofFullNSigmaPi(), part.tpcFullNSigmaKa(), part.tofFullNSigmaKa(), part.tpcFullNSigmaPr(), part.tofFullNSigmaPr())) {
        continue;
      }

      trackHistoPartTrack.fillQA<false, true>(part);
      qaRegistry.fill(HIST("PurityQA/hTPCdEdX"), part.pt(), part.tpcSignal());
      if (std::abs(ConfTrack.confTrkPdgCode) == PDG_t::kProton) {
        qaRegistry.fill(HIST("PurityQA/nSigmaFullTPCPr"), part.p(), part.pt(), part.tpcFullNSigmaPr());
        qaRegistry.fill(HIST("PurityQA/nSigmaFullTOFPr"), part.p(), part.pt(), part.tofFullNSigmaPr());
        qaRegistry.fill(HIST("PurityQA/nSigmaFullCombPr"), part.p(), part.pt(), std::hypot(part.tpcFullNSigmaPr(), part.tofFullNSigmaPr()));
      } else if (std::abs(ConfTrack.confTrkPdgCode) == PDG_t::kPiPlus) {
        qaRegistry.fill(HIST("PurityQA/nSigmaFullTPCPi"), part.p(), part.pt(), part.tpcFullNSigmaPi());
        qaRegistry.fill(HIST("PurityQA/nSigmaFullTOFPi"), part.p(), part.pt(), part.tofFullNSigmaPi());
        qaRegistry.fill(HIST("PurityQA/nSigmaFullCombPi"), part.p(), part.pt(), std::hypot(part.tpcFullNSigmaPi(), part.tofFullNSigmaPi()));
      } else if (std::abs(ConfTrack.confTrkPdgCode) == PDG_t::kKPlus) {
        qaRegistry.fill(HIST("PurityQA/nSigmaFullTPCKa"), part.p(), part.pt(), part.tpcFullNSigmaKa());
        qaRegistry.fill(HIST("PurityQA/nSigmaFullTOFKa"), part.p(), part.pt(), part.tofFullNSigmaKa());
        qaRegistry.fill(HIST("PurityQA/nSigmaFullCombKa"), part.p(), part.pt(), std::hypot(part.tpcFullNSigmaKa(), part.tofFullNSigmaKa()));
      }
    }
  }
  PROCESS_SWITCH(FemtoUniversePairTaskTrackD0, processPurityQA, "Enable processing QA for purity estimation", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  WorkflowSpec workflow{
    adaptAnalysisTask<FemtoUniversePairTaskTrackD0>(cfgc),
  };
  return workflow;
}
