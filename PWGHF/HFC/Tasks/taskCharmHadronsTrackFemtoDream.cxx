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

/// \file taskCharmHadronsTrackFemtoDream.cxx
/// \brief Tasks that reads the track tables used for the pairing and builds pairs of two tracks
/// \author Ravindra SIngh, GSI, ravindra.singh@cern.ch
/// \author Biao Zhang, Heidelberg University, biao.zhang@cern.ch
/// \author Yunfan Liu, Central China Normal University, yunfan.l@cern.ch

#include "PWGCF/DataModel/FemtoDerived.h"
#include "PWGCF/FemtoDream/Core/femtoDreamContainer.h"
#include "PWGCF/FemtoDream/Core/femtoDreamDetaDphiStar.h"
#include "PWGCF/FemtoDream/Core/femtoDreamEventHisto.h"
#include "PWGCF/FemtoDream/Core/femtoDreamMath.h"
#include "PWGCF/FemtoDream/Core/femtoDreamPairCleaner.h"
#include "PWGCF/FemtoDream/Core/femtoDreamParticleHisto.h"
#include "PWGCF/FemtoDream/Core/femtoDreamUtils.h"
#include "PWGHF/Core/DecayChannels.h"
#include "PWGHF/Core/DecayChannelsLegacy.h"
#include "PWGHF/HFC/DataModel/CharmHadronsTrackFemtoTables.h"

#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/Multiplicity.h"

#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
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
#include <Framework/Logger.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <TH1.h>
#include <TPDGCode.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <deque>
#include <map>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::aod;
using namespace o2::soa;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::analysis::femtoDream;
using namespace o2::hf_decay;
using namespace o2::hf_decay::hf_cand_3prong;
using namespace o2::constants::physics;

inline o2::framework::expressions::Node coshEta(o2::framework::expressions::Node&& eta)
{
  auto e1 = std::move(eta);
  auto e2 = e1;

  return (nexp(std::move(e1)) + nexp(std::move(e2) * (-1.0f))) * 0.5f;
}

// Track origin stored in FDHfTrk (originMcTrack) for kaons and pions from beauty-hadron decays, outside the ParticleOriginMCTruth range.
// With the charm/beauty split enabled, kSecondaryFromHF then means tracks from charm-hadron decays.
constexpr int OriginMcTrackFromBeauty = o2::aod::femtodreamMCparticle::ParticleOriginMCTruth::kNOriginMCTruthTypes;

struct HfTaskCharmHadronsTrackFemtoDream {

  enum TrackCharge {
    PositiveCharge = 1,
    NegativeCharge = -1
  };

  enum PairSign {
    PairNotDefined = 0,
    LikeSignPair = 1,
    UnLikeSignPair = 2,
    ReflectedPair = 3
  };
  // decay channels
  enum DecayChannel { DplusToPiKPi = 0,
                      LcToPKPi,
                      D0ToPiK,
                      DstarToD0Pi,
                      XicToXiPiPi,
                      ScToLcPi,
                      DsToKKPi
  };

  constexpr static int OriginRecPrompt = 1;
  constexpr static int OriginRecFD = 2;
  constexpr static uint32_t CutBitChargePositive = 2u;
  constexpr static uint32_t PidTrackPass = 1u;
  static constexpr int ChargeDoublyCharged = 2;

  struct : ProducesGroup {
    Produces<o2::aod::FDHfCharmTrkPairs> rowFemtoResultPairs;
    Produces<o2::aod::FDHfCharm3Prong> rowFemtoResultCharm3Prong;
    Produces<o2::aod::FDHfCharm2Prong> rowFemtoResultCharm2Prong;
    Produces<o2::aod::FDHfCharmDstar> rowFemtoResultCharmDstar;
    Produces<o2::aod::FDHfCharmSc> rowFemtoResultCharmSc;
    Produces<o2::aod::FDHfTrk> rowFemtoResultTrk;
    Produces<o2::aod::FDHfColl> rowFemtoResultColl;
    // additional information for the offline analysis of the pairs
    Produces<o2::aod::FDHfCharmProngs> rowFemtoResultCharmProngs;
    Produces<o2::aod::FDHfCharmXiDaus> rowFemtoResultCharmXiDaus;
    Produces<o2::aod::FDHfTrkExtras> rowFemtoResultTrkExtra;
    Produces<o2::aod::FDHfCollExtras> rowFemtoResultCollExtra;
    // MC truth for the Λc± and Ξc± channels
    Produces<o2::aod::FDHfCharmTruths> rowFemtoTruthCharm;
    Produces<o2::aod::FDHfTrkTruths> rowFemtoTruthTrk;
  } tables;

  /// Particle 2 (Charm Hadrons)
  struct : ConfigurableGroup {
    Configurable<float> charmHadBkgBDTmax{"charmHadBkgBDTmax", 1., "Maximum background bdt score for Charm Hadron (particle 2)"};
    Configurable<int> charmHadCandSel{"charmHadCandSel", 1, "candidate selection for charm hadron"};
    Configurable<int> charmHadMcSel{"charmHadMcSel", DecayChannelMain::LcToPKPi, "MC matching flag for the selected charm hadron decay channel"};
    Configurable<float> charmHadFdBDTmin{"charmHadFdBDTmin", 0., "Minimum feed-down bdt score Charm Hadron (particle 2)"};
    Configurable<float> charmHadFdBDTmax{"charmHadFdBDTmax", 1., "Maximum feed-down bdt score Charm Hadron (particle 2)"};
    Configurable<float> charmHadMaxInvMass{"charmHadMaxInvMass", 2.45, "Maximum charm invariant mass or DeltaM (GeV/c2)"};
    Configurable<float> charmHadMinInvMass{"charmHadMinInvMass", 2.15, "Minimum charm invariant mass or DeltaM (GeV/c2)"};
    Configurable<float> charmHadMinPt{"charmHadMinPt", 0., "Minimum pT of Charm Hadron (particle 2)"};
    Configurable<float> charmHadMaxPt{"charmHadMaxPt", 999., "Maximum pT of Charm Hadron (particle 2)"};
    Configurable<float> charmHadPromptBDTmin{"charmHadPromptBDTmin", 0., "Minimum prompt bdt score Charm Hadron (particle 2)"};
    Configurable<float> charmHadPromptBDTmax{"charmHadPromptBDTmax", 1., "Maximum prompt bdt score Charm Hadron (particle 2)"};
  } charmSel;
  /// General options
  struct : ConfigurableGroup {
    Configurable<float> cprDeltaEtaMax{"cprDeltaEtaMax", 0.01, "Max. Delta Eta for Close Pair Rejection"};
    Configurable<float> cprDeltaPhiMax{"cprDeltaPhiMax", 0.01, "Max. Delta Phi for Close Pair Rejection"};
    Configurable<bool> cprPlotPerRadii{"cprPlotPerRadii", false, "Plot CPR per radii"};
    Configurable<bool> extendedPlots{"extendedPlots", false, "Enable additional three dimensional histogramms. High memory consumption. Use for debugging"};
    Configurable<bool> use4D{"use4D", false, "Enable four dimensional histogramms (to be used only for analysis with high statistics): k* vs multiplicity vs multiplicity percentil vs mT"};
    Configurable<bool> useCPR{"useCPR", false, "Close Pair Rejection"};
    Configurable<bool> smearingByOrigin{"smearingByOrigin", false, "Obtain the smearing matrix differential in the MC origin of particle 1 and particle 2. High memory consumption. Use with care!"};
    Configurable<float> highkstarCut{"highkstarCut", 100000., "Set a cut for high k*, above which the pairs are rejected"};
  } pairQASetting;
  Configurable<bool> isMc{"isMc", false, "Set true in the case of a MonteCarlo Run"};
  Configurable<bool> fillTableWithCharm{"fillTableWithCharm", true, "Write charm/tracks/collision table only if >=1 charm hadron in this collision"};

  // Mixing configurables
  struct : ConfigurableGroup {
    Configurable<bool> doMixEvent{"doMixEvent", false, "choose do mix-event online"};
    Configurable<int> mixingBinPolicy{"mixingBinPolicy", 0, "Binning policy for mixing - 0: multiplicity, 1: multipliciy percentile, 2: both"};
    Configurable<int> mixingDepth{"mixingDepth", 5, "Number of events for mixing"};
  } mixSetting;
  /// Event selection
  struct : ConfigurableGroup {
    std::string prefix = "eventSel";
    Configurable<int> multMin{"multMin", 0, "Minimum Multiplicity (MultNtr)"};
    Configurable<int> multMax{"multMax", 99999, "Maximum Multiplicity (MultNtr)"};
    Configurable<float> multPercentileMin{"multPercentileMin", 0, "Maximum Multiplicity Percentile"};
    Configurable<float> multPercentileMax{"multPercentileMax", 100, "Minimum Multiplicity Percentile"};
  } eventSel;

  /// Particle 1 (track)
  struct : ConfigurableGroup {
    Configurable<femtodreamparticle::cutContainerType> cutBitTrack1{"cutBitTrack1", 8188, "Particle 1 (Track) - Selection bit from cutCulator"};
    Configurable<int> pdgCodeTrack1{"pdgCodeTrack1", kProton, "PDG code of Particle 1 (Track)"};
    Configurable<float> pidThresTrack1{"pidThresTrack1", 0.75, "Momentum threshold for PID selection for particle 1 (Track)"};
    Configurable<femtodreamparticle::cutContainerType> tpcBitTrack1{"tpcBitTrack1", 4, "PID TPC bit from cutCulator for particle 1 (Track)"};
    Configurable<femtodreamparticle::cutContainerType> tpcTofBitTrack1{"tpcTofBitTrack1", 2, "PID TPCTOF bit from cutCulator for particle 1 (Track)"};
    Configurable<float> etaTrack1Max{"etaTrack1Max", 10., "Maximum eta of partricle 1 (Track)"};
    Configurable<float> ptTrack1Max{"ptTrack1Max", 999., "Maximum pT of partricle 1 (Track)"};
    Configurable<float> etaTrack1Min{"etaTrack1Min", -10., "Minimum eta of partricle 1 (Track)"};
    Configurable<float> ptTrack1Min{"ptTrack1Min", 0., "Minimum pT of partricle 1 (Track)"};
    Configurable<int> confTempFitVarMomentum{"confTempFitVarMomentum", 0, "Momentum used for binning: 0 -> pt; 1 -> preco; 2 -> ptpc"};
  } trackSel;
  struct : ConfigurableGroup {
    ConfigurableAxis binGenKstar{"binGenKstar", {200, 0., 2.}, "Generated k* binning (GeV/c)"};
    ConfigurableAxis binGenPtCharm{"binGenPtCharm", {32, 0., 16.}, "Generated charm pT binning (GeV/c)"};
    ConfigurableAxis binGenPtTrack{"binGenPtTrack", {20, 0., 10.}, "Generated proton pT binning (GeV/c)"};
    Configurable<double> genKstarMin{"genKstarMin", 0., "Minimum k* for 1D Gen QA histograms (GeV/c)"};
    Configurable<double> genKstarMax{"genKstarMax", 2., "Maximum k* for 1D Gen QA histograms (GeV/c)"};
    Configurable<int> genKstarNBins{"genKstarNBins", 200, "Number of k* bins for 1D Gen QA histograms"};
    Configurable<float> genCharmAbsYMax{"genCharmAbsYMax", 999., "Maximum |y| of the generated charm hadron"};
    Configurable<float> genCharmDauAbsEtaMax{"genCharmDauAbsEtaMax", 999., "Maximum |eta| of the final daughters (p, K, pi) of the generated charm hadron (Lc and Xic)"};
    Configurable<float> genCharmDauPtMin{"genCharmDauPtMin", -1., "Minimum pT of the final daughters (p, K, pi) of the generated charm hadron (Lc and Xic) (GeV/c)"};
    Configurable<bool> genPoolWithCharm{"genPoolWithCharm", false, "Mix the last mixingDepth generated collisions with an accepted charm hadron, across data frames, in the multiplicity classes only"};
  } genCfg;
  SliceCache cache;

  /// Generated particle with the information needed for the pairs
  struct HfGenParticle {
    float ptGen{0.f};
    float etaGen{0.f};
    float phiGen{0.f};
    int pdgCode{0};
    int origin{0};
    int idAncestor{-1};
    int idParton{-1};
    [[nodiscard]] float pt() const { return ptGen; }
    [[nodiscard]] float eta() const { return etaGen; }
    [[nodiscard]] float phi() const { return phiGen; }
  };
  /// Accepted generated tracks and charm hadrons of a collision
  struct HfGenParticles {
    std::vector<HfGenParticle> tracks;
    std::vector<HfGenParticle> charmHadrons;
  };

  using GenCollisions = soa::Join<aod::McCollisions, aod::MultsExtraMC>;
  using CharmGenCandidates = soa::Join<aod::FDHfCandMCGen, aod::FDMCCollisions>;
  using CharmGenCandidatesTruth = soa::Join<CharmGenCandidates, aod::FDHfGenTruths>;

  using FilteredCharmCand3Prongs = soa::Filtered<aod::FDHfCand3Prong>;
  using FilteredCharmCand3Prong = FilteredCharmCand3Prongs::iterator;

  using FilteredCharmCand3ProngsXic = soa::Filtered<soa::Join<aod::FDHfCand3ProngXic, aod::FDHfCand3ProngXicQa>>;
  using FilteredCharmCand3ProngXic = FilteredCharmCand3ProngsXic::iterator;

  using FilteredCharmCand2Prongs = soa::Filtered<aod::FDHfCand2Prong>;
  using FilteredCharmCand2Prong = FilteredCharmCand2Prongs::iterator;

  using FilteredCharmCandDstars = soa::Filtered<aod::FDHfCandDstar>;
  using FilteredCharmCandDstar = FilteredCharmCandDstars::iterator;
  using FilteredCharmCandScs = soa::Filtered<aod::FDHfCandSc>;
  using FilteredCharmMcCandScs = soa::Filtered<soa::Join<aod::FDHfCandSc, aod::FDHfCandMC>>;

  using FilteredCharmMcCand3Prongs = soa::Filtered<soa::Join<aod::FDHfCand3Prong, aod::FDHfCandMC>>;
  using FilteredCharmMcCand3Prong = FilteredCharmMcCand3Prongs::iterator;

  using FilteredCharmMcCand3ProngsXic = soa::Filtered<soa::Join<aod::FDHfCand3ProngXic, aod::FDHfCand3ProngXicQa, aod::FDHfCandMC>>;
  using FilteredCharmMcCand3ProngXic = FilteredCharmMcCand3ProngsXic::iterator;

  using FilteredCharmMcCand2Prongs = soa::Filtered<soa::Join<aod::FDHfCand2Prong, aod::FDHfCandMC>>;
  using FilteredCharmMcCand2Prong = FilteredCharmMcCand2Prongs::iterator;

  using FilteredCharmMcCandDstars = soa::Filtered<soa::Join<aod::FDHfCandDstar, aod::FDHfCandMC>>;
  using FilteredCharmMcCandDstar = FilteredCharmMcCandDstars::iterator;

  using FilteredCollisions = soa::Filtered<soa::Join<FDCollisions, FDColMasks>>;
  using FilteredCollision = FilteredCollisions::iterator;

  using FilteredMcColisions = soa::Filtered<soa::Join<aod::FDCollisions, FDColMasks, aod::FDMCCollLabels>>;
  using FilteredMcColision = FilteredMcColisions::iterator;

  using FilteredFDMcParts = soa::Filtered<soa::Join<aod::FDParticles, aod::FDParticlesIndex, aod::FDExtParticles, aod::FDTrkTimeStamp, aod::FDMCLabels, aod::FDExtMCLabels>>;
  using FilteredFDMcPart = FilteredFDMcParts::iterator;

  using FilteredFDParticles = soa::Filtered<soa::Join<aod::FDParticles, aod::FDExtParticles, aod::FDParticlesIndex, aod::FDTrkTimeStamp>>;
  using FilteredFDParticle = FilteredFDParticles::iterator;

  Filter eventMultiplicity = aod::femtodreamcollision::multNtr >= eventSel.multMin && aod::femtodreamcollision::multNtr <= eventSel.multMax;
  Filter eventMultiplicityPercentile = aod::femtodreamcollision::multV0M >= eventSel.multPercentileMin && aod::femtodreamcollision::multV0M <= eventSel.multPercentileMax;
  Filter hfCandSelFilter = aod::fdhf::candidateSelFlag >= charmSel.charmHadCandSel;
  Filter hfMcSelFilter = ifnode(o2::framework::expressions::PlaceholderNode{false, std::string{"processMcScTrk"}},
                                (nabs(aod::fdhf::flagMc) == static_cast<int>(o2::hf_decay::hf_cand_sigmac::DecayChannelMain::Sc0ToPKPiPi) ||
                                 nabs(aod::fdhf::flagMc) == static_cast<int>(o2::hf_decay::hf_cand_sigmac::DecayChannelMain::ScplusplusToPKPiPi)),
                                ifnode(o2::framework::expressions::PlaceholderNode{false, std::string{"processMcXicTrk"}},
                                       (nabs(aod::fdhf::flagMc) == static_cast<int>(1u << o2::aod::hf_cand_xic_to_xi_pi_pi::DecayType::XicToXiPiPi) ||
                                        nabs(aod::fdhf::flagMc) == static_cast<int>(1u << o2::aod::hf_cand_xic_to_xi_pi_pi::DecayType::XicToXiResPiToXiPiPi)),
                                       nabs(aod::fdhf::flagMc) == charmSel.charmHadMcSel));
  Filter trackEtaFilterLow = ifnode(aod::femtodreamparticle::partType == static_cast<uint8_t>(aod::femtodreamparticle::ParticleType::kTrack), aod::femtodreamparticle::eta < trackSel.etaTrack1Max, true);
  Filter trackEtaFilterUp = ifnode(aod::femtodreamparticle::partType == static_cast<uint8_t>(aod::femtodreamparticle::ParticleType::kTrack), aod::femtodreamparticle::eta > trackSel.etaTrack1Min, true);
  Filter trackPtFilterLow = ifnode(aod::femtodreamparticle::partType == static_cast<uint8_t>(aod::femtodreamparticle::ParticleType::kTrack), aod::femtodreamparticle::pt < trackSel.ptTrack1Max, true);
  Filter trackPtFilterUp = ifnode(aod::femtodreamparticle::partType == static_cast<uint8_t>(aod::femtodreamparticle::ParticleType::kTrack), aod::femtodreamparticle::pt > trackSel.ptTrack1Min, true);

  struct : PresliceGroup {
    Preslice<FilteredFDParticles> perCol = aod::femtodreamparticle::fdCollisionId;
    Preslice<FilteredCharmCand3Prongs> perHf3ProngByCol = aod::femtodreamparticle::fdCollisionId;
    Preslice<FilteredCharmCand3ProngsXic> perHf3ProngXicByCol = aod::femtodreamparticle::fdCollisionId;
    Preslice<FilteredCharmCand2Prongs> perHf2ProngByCol = aod::femtodreamparticle::fdCollisionId;
    Preslice<FilteredCharmCandDstars> perHfDstarByCol = aod::femtodreamparticle::fdCollisionId;
    Preslice<FilteredCharmCandScs> perHfScByCol = aod::femtodreamparticle::fdCollisionId;
    PresliceOptional<CharmGenCandidates> perGenMcCol = aod::femtodreamMCcollision::multMCgenPartEta08;
  } preslices;

  /// Partition for particle 1
  Partition<FilteredFDParticles> partitionTrk1 = (aod::femtodreamparticle::partType == static_cast<uint8_t>(aod::femtodreamparticle::ParticleType::kTrack)) && (ncheckbit(aod::femtodreamparticle::cut, trackSel.cutBitTrack1)) && ifnode(aod::femtodreamparticle::pt * coshEta(aod::femtodreamparticle::eta) <= trackSel.pidThresTrack1, ncheckbit(aod::femtodreamparticle::pidcut, trackSel.tpcBitTrack1), ncheckbit(aod::femtodreamparticle::pidcut, trackSel.tpcTofBitTrack1));
  Partition<FilteredFDParticles> partitionTrk1Ka = (aod::femtodreamparticle::partType == static_cast<uint8_t>(aod::femtodreamparticle::ParticleType::kTrack)) && (ncheckbit(aod::femtodreamparticle::cut, trackSel.cutBitTrack1)) && (aod::femtodreamparticle::pidcut == PidTrackPass);

  Partition<FilteredFDMcParts> partitionMcTrk1 = (aod::femtodreamparticle::partType == static_cast<uint8_t>(aod::femtodreamparticle::ParticleType::kTrack)) &&
                                                 (ncheckbit(aod::femtodreamparticle::cut, trackSel.cutBitTrack1)) &&
                                                 ifnode(aod::femtodreamparticle::pt * coshEta(aod::femtodreamparticle::eta) <= trackSel.pidThresTrack1, ncheckbit(aod::femtodreamparticle::pidcut, trackSel.tpcBitTrack1), ncheckbit(aod::femtodreamparticle::pidcut, trackSel.tpcTofBitTrack1));

  Partition<FilteredFDMcParts> partitionMcTrk1Ka = (aod::femtodreamparticle::partType == static_cast<uint8_t>(aod::femtodreamparticle::ParticleType::kTrack)) && (ncheckbit(aod::femtodreamparticle::cut, trackSel.cutBitTrack1)) && (aod::femtodreamparticle::pidcut == PidTrackPass);

  /// Partition for particle 2
  Partition<FilteredCharmCand3Prongs> partitionCharmHadron3Prong = aod::fdhf::bdtBkg < charmSel.charmHadBkgBDTmax && aod::fdhf::bdtFD < charmSel.charmHadFdBDTmax && aod::fdhf::bdtFD > charmSel.charmHadFdBDTmin&& aod::fdhf::bdtPrompt<charmSel.charmHadPromptBDTmax && aod::fdhf::bdtPrompt> charmSel.charmHadPromptBDTmin;
  Partition<FilteredCharmCand3ProngsXic> partitionCharmHadron3ProngXic = aod::fdhf::bdtBkg < charmSel.charmHadBkgBDTmax && aod::fdhf::bdtFD < charmSel.charmHadFdBDTmax && aod::fdhf::bdtFD > charmSel.charmHadFdBDTmin&& aod::fdhf::bdtPrompt<charmSel.charmHadPromptBDTmax && aod::fdhf::bdtPrompt> charmSel.charmHadPromptBDTmin;
  Partition<FilteredCharmCand2Prongs> partitionCharmHadron2Prong = aod::fdhf::bdtBkg < charmSel.charmHadBkgBDTmax && aod::fdhf::bdtFD < charmSel.charmHadFdBDTmax && aod::fdhf::bdtFD > charmSel.charmHadFdBDTmin&& aod::fdhf::bdtPrompt<charmSel.charmHadPromptBDTmax && aod::fdhf::bdtPrompt> charmSel.charmHadPromptBDTmin;
  Partition<FilteredCharmCandDstars> partitionCharmHadronDstar = aod::fdhf::bdtBkg < charmSel.charmHadBkgBDTmax && aod::fdhf::bdtFD < charmSel.charmHadFdBDTmax && aod::fdhf::bdtFD > charmSel.charmHadFdBDTmin&& aod::fdhf::bdtPrompt<charmSel.charmHadPromptBDTmax && aod::fdhf::bdtPrompt> charmSel.charmHadPromptBDTmin;
  Partition<FilteredCharmCandScs> partitionCharmHadronSc = aod::fdhf::bdtBkg < charmSel.charmHadBkgBDTmax && aod::fdhf::bdtFD < charmSel.charmHadFdBDTmax && aod::fdhf::bdtFD > charmSel.charmHadFdBDTmin&& aod::fdhf::bdtPrompt<charmSel.charmHadPromptBDTmax && aod::fdhf::bdtPrompt> charmSel.charmHadPromptBDTmin;

  Partition<FilteredCharmMcCand3Prongs> partitionMcCharmHadron3Prong = aod::fdhf::originMcRec == OriginRecPrompt || aod::fdhf::originMcRec == OriginRecFD;
  Partition<FilteredCharmMcCand3ProngsXic> partitionMcCharmHadron3ProngXic = aod::fdhf::originMcRec == OriginRecPrompt || aod::fdhf::originMcRec == OriginRecFD;
  Partition<FilteredCharmMcCand2Prongs> partitionMcCharmHadron2Prong = aod::fdhf::originMcRec == OriginRecPrompt || aod::fdhf::originMcRec == OriginRecFD;
  Partition<FilteredCharmMcCandDstars> partitionMcCharmHadronDstar = aod::fdhf::originMcRec == OriginRecPrompt || aod::fdhf::originMcRec == OriginRecFD;
  Partition<FilteredCharmMcCandScs> partitionMcCharmHadronSc = aod::fdhf::originMcRec == OriginRecPrompt || aod::fdhf::originMcRec == OriginRecFD;

  /// Axis configurables
  ConfigurableAxis dummy{"dummy", {1, 0, 1}, "dummy axis"};
  /// Binning configurables
  ConfigurableAxis bin4Dkstar{"bin4Dkstar", {1500, 0., 6.}, "binning kstar for the 4Dimensional plot: k* vs multiplicity vs multiplicity percentile vs mT (set <<Confuse4D>> to true in order to use)"};
  ConfigurableAxis bin4DMult{"bin4DMult", {VARIABLE_WIDTH, 0.0f, 4.0f, 8.0f, 12.0f, 16.0f, 20.0f, 24.0f, 28.0f, 32.0f, 36.0f, 40.0f, 44.0f, 48.0f, 52.0f, 56.0f, 60.0f, 64.0f, 68.0f, 72.0f, 76.0f, 80.0f, 84.0f, 88.0f, 92.0f, 96.0f, 100.0f, 200.0f}, "multiplicity Binning for the 4Dimensional plot: k* vs multiplicity vs multiplicity percentile vs mT (set <<Confuse4D>> to true in order to use)"};
  ConfigurableAxis bin4DmT{"bin4DmT", {VARIABLE_WIDTH, 1.02f, 1.14f, 1.20f, 1.26f, 1.38f, 1.56f, 1.86f, 4.50f}, "mT Binning for the 4Dimensional plot: k* vs multiplicity vs multiplicity percentile vs mT (set <<Confuse4D>> to true in order to use)"};
  ConfigurableAxis bin4DmultPercentile{"bin4DmultPercentile", {10, 0.0f, 100.0f}, "multiplicity percentile Binning for the 4Dimensional plot: k* vs multiplicity vs multiplicity percentile vs mT (set <<Confuse4D>> to true in order to use)"};
  ConfigurableAxis binInvMass{"binInvMass", {400, 2.10, 2.50}, "Charm invariant mass binning"};
  ConfigurableAxis binpTCharm{"binpTCharm", {360, 0, 36}, "pT binning of charm hadron"};
  ConfigurableAxis binTempFitVarTrack{"binTempFitVarTrack", {300, -0.15, 0.15}, "binning of the TempFitVar in the pT vs. TempFitVar plot (Track)"};
  ConfigurableAxis binmT{"binmT", {225, 0., 7.5}, "binning mT"};
  ConfigurableAxis binmultTempFit{"binmultTempFit", {1, 0, 1}, "multiplicity Binning for the TempFitVar plot"};
  ConfigurableAxis binMulPercentile{"binMulPercentile", {10, 0.0f, 100.0f}, "multiplicity percentile Binning"};
  ConfigurableAxis binpTTrack{"binpTTrack", {50, 0.5, 10.05}, "pT binning of the pT vs. TempFitVar plot (Track)"};
  ConfigurableAxis binEta{"binEta", {{200, -1.5, 1.5}}, "eta binning"};
  ConfigurableAxis binPhi{"binPhi", {{200, 0, o2::constants::math::TwoPI}}, "phi binning"};
  ConfigurableAxis binkT{"binkT", {150, 0., 9.}, "binning kT"};
  ConfigurableAxis binkstar{"binkstar", {1500, 0., 6.}, "binning kstar"};
  ConfigurableAxis binNSigmaTPC{"binNSigmaTPC", {1600, -8, 8}, "Binning of Nsigma TPC plot"};
  ConfigurableAxis binNSigmaTOF{"binNSigmaTOF", {3000, -15, 15}, "Binning of the Nsigma TOF plot"};
  ConfigurableAxis binNSigmaTPCTOF{"binNSigmaTPCTOF", {3000, -15, 15}, "Binning of the Nsigma TPC+TOF plot"};
  ConfigurableAxis binTPCClusters{"binTPCClusters", {163, -0.5, 162.5}, "Binning of TPC found clusters plot"};
  // Mixing axis configurables
  ConfigurableAxis mixingBinMult{"mixingBinMult", {VARIABLE_WIDTH, 0.0f, 20.0f, 60.0f, 200.0f}, "Mixing bins - multiplicity"};
  ConfigurableAxis mixingBinMultPercentile{"mixingBinMultPercentile", {VARIABLE_WIDTH, 0.0f, 100.f}, "Mixing bins - multiplicity percentile"};
  ConfigurableAxis mixingBinVztx{"mixingBinVztx", {VARIABLE_WIDTH, -10.0f, -4.f, 0.f, 4.f, 10.f}, "Mixing bins - z-vertex"};

  ColumnBinningPolicy<aod::collision::PosZ, aod::femtodreamcollision::MultNtr> colBinningMult{{mixingBinVztx, mixingBinMult}};
  ColumnBinningPolicy<aod::collision::PosZ, aod::femtodreamcollision::MultV0M> colBinningMultPercentile{{mixingBinVztx, mixingBinMultPercentile}};
  ColumnBinningPolicy<aod::collision::PosZ, aod::femtodreamcollision::MultNtr, aod::femtodreamcollision::MultV0M> colBinningMultMultPercentile{{mixingBinVztx, mixingBinMult, mixingBinMultPercentile}};

  FemtoDreamContainer<femtoDreamContainer::EventType::same, femtoDreamContainer::Observable::kstar> sameEventCont;
  FemtoDreamContainer<femtoDreamContainer::EventType::mixed, femtoDreamContainer::Observable::kstar> mixedEventCont;
  FemtoDreamPairCleaner<aod::femtodreamparticle::ParticleType::kTrack, aod::femtodreamparticle::ParticleType::kCharmHadron3Prong> pairCleaner3Prong;
  FemtoDreamDetaDphiStar<aod::femtodreamparticle::ParticleType::kTrack, aod::femtodreamparticle::ParticleType::kCharmHadron3Prong> pairCloseRejectionSE3Prong;
  FemtoDreamDetaDphiStar<aod::femtodreamparticle::ParticleType::kTrack, aod::femtodreamparticle::ParticleType::kCharmHadron3Prong> pairCloseRejectionME3Prong;

  FemtoDreamPairCleaner<aod::femtodreamparticle::ParticleType::kTrack, aod::femtodreamparticle::ParticleType::kCharmHadron2Prong> pairCleaner2Prong;
  FemtoDreamDetaDphiStar<aod::femtodreamparticle::ParticleType::kTrack, aod::femtodreamparticle::ParticleType::kCharmHadron2Prong> pairCloseRejectionSE2Prong;
  FemtoDreamDetaDphiStar<aod::femtodreamparticle::ParticleType::kTrack, aod::femtodreamparticle::ParticleType::kCharmHadron2Prong> pairCloseRejectionME2Prong;

  FemtoDreamPairCleaner<aod::femtodreamparticle::ParticleType::kTrack, aod::femtodreamparticle::ParticleType::kCharmHadronDstar> pairCleanerDstar;
  FemtoDreamDetaDphiStar<aod::femtodreamparticle::ParticleType::kTrack, aod::femtodreamparticle::ParticleType::kCharmHadronDstar> pairCloseRejectionSEDstar;
  FemtoDreamDetaDphiStar<aod::femtodreamparticle::ParticleType::kTrack, aod::femtodreamparticle::ParticleType::kCharmHadronDstar> pairCloseRejectionMEDstar;

  static constexpr femtodreamcollision::BitMaskType BitMask = 1u;

  /// Histogramming for particle 1
  FemtoDreamParticleHisto<aod::femtodreamparticle::ParticleType::kTrack, 1> allTrackHisto;
  FemtoDreamParticleHisto<aod::femtodreamparticle::ParticleType::kTrack, 5> selectedTrackHisto;

  /// Histogramming for Event
  FemtoDreamEventHisto eventHisto;
  /// Histogram output
  HistogramRegistry registry{"CorrelationsAndQA", {}, OutputObjHandlingPolicy::AnalysisObject};
  bool fillHfTemplates{false}; // fill the charm/beauty split of the HF DCA template of kaons and pions
  HistogramRegistry registryMixQa{"registryMixQa"};
  HistogramRegistry registryCharmHadronQa{"registryCharmHadronQa"};

  float massOne = 0.f;
  float massTwo = 0.f;

  void init(InitContext& /*context*/)
  {
    std::array<bool, 20> processes = {doprocessDataScTrk, doprocessMcScTrk, doprocessDataLcTrk, doprocessMcLcTrk, doprocessMcLcTrkWithTruth, doprocessMcLcTrkGen,
                                      doprocessDataDplusTrk, doprocessMcDplusTrk, doprocessMcDplusTrkGen,
                                      doprocessDataDsTrk, doprocessMcDsTrk, doprocessMcDsTrkGen,
                                      doprocessDataD0Trk, doprocessMcD0Trk, doprocessDataDstarTrk, doprocessMcDstarTrk,
                                      doprocessMcDstarTrkGen, doprocessDataXicTrk, doprocessMcXicTrk, doprocessMcXicTrkGen};
    const int nProcesses = std::accumulate(processes.begin(), processes.end(), 0);
    const bool isSingleProcess = (nProcesses == 1);
    constexpr int GenRecProcessCount{2};
    const bool isMatchingGenRecPair = (nProcesses == GenRecProcessCount && ((doprocessMcDstarTrkGen && doprocessMcDstarTrk) ||
                                                                            (doprocessMcDplusTrkGen && doprocessMcDplusTrk) ||
                                                                            (doprocessMcDsTrkGen && doprocessMcDsTrk) ||
                                                                            (doprocessMcLcTrkGen && (doprocessMcLcTrk || doprocessMcLcTrkWithTruth)) ||
                                                                            (doprocessMcXicTrkGen && doprocessMcXicTrk)));
    if (!isSingleProcess && !isMatchingGenRecPair) {
      LOGP(fatal, "Enable one process, or corresponding reconstructed and generated MC processes together.");
    }
    bool process3Prong = doprocessDataDsTrk || doprocessMcDsTrk || doprocessDataLcTrk || doprocessDataDplusTrk || doprocessDataXicTrk || doprocessMcLcTrk || doprocessMcLcTrkWithTruth || doprocessMcDplusTrk || doprocessMcXicTrk;
    bool process2Prong = doprocessDataD0Trk || doprocessMcD0Trk;
    bool processDstar = doprocessDataDstarTrk || doprocessMcDstarTrk;

    bool const processSc = doprocessDataScTrk || doprocessMcScTrk;
    if (processSc) {
      isMc.value = doprocessMcScTrk.value;
      if (charmSel.charmHadMinInvMass.value >= charmSel.charmHadMaxInvMass.value) {
        LOG(fatal) << "Invalid SigmaC mass window.";
      }
    }

    massOne = o2::analysis::femtoDream::getMass(trackSel.pdgCodeTrack1.value);
    int charmHadPDGCode = -1;
    // The mass hypothesis of the charm hadron enters the pair kT, k* and mT and the
    // internal calculations of the container, so it is defined by the process function in use.
    if (processSc) {
      // the mass is set per candidate, since it depends on the SigmaC charge; a supported
      // placeholder is needed here, because the containers are initialised with it
      charmHadPDGCode = Pdg::kSigmaCPlusPlus;
    } else if (doprocessDataLcTrk || doprocessMcLcTrk || doprocessMcLcTrkWithTruth || doprocessMcLcTrkGen) {
      charmHadPDGCode = Pdg::kLambdaCPlus;
    } else if (doprocessDataDsTrk || doprocessMcDsTrk || doprocessMcDsTrkGen) {
      charmHadPDGCode = Pdg::kDS;
      isMc.value = doprocessMcDsTrk || doprocessMcDsTrkGen;
      if ((doprocessDataDsTrk || doprocessMcDsTrk) && (charmSel.charmHadMinInvMass.value > MassDS || charmSel.charmHadMaxInvMass.value < MassDS)) {
        LOG(warning) << "The configured invariant-mass window excludes the Ds mass.";
      }
      if (doprocessMcDsTrk && charmSel.charmHadMcSel.value != DecayChannelMain::DsToPiKK) {
        LOGP(warning, "Set charmHadMcSel to {} to select matched Ds candidates.", static_cast<int>(DecayChannelMain::DsToPiKK));
      }
    } else if (doprocessDataDplusTrk || doprocessMcDplusTrk || doprocessMcDplusTrkGen) {
      charmHadPDGCode = Pdg::kDPlus;
    } else if (doprocessDataD0Trk || doprocessMcD0Trk) {
      charmHadPDGCode = Pdg::kD0;
    } else if (doprocessDataXicTrk || doprocessMcXicTrk || doprocessMcXicTrkGen) {
      charmHadPDGCode = Pdg::kXiCPlus;
    } else {
      charmHadPDGCode = Pdg::kDStar;
    }
    massTwo = processSc ? 0.f : o2::analysis::femtoDream::getMass(charmHadPDGCode);

    if (doprocessMcDstarTrkGen || doprocessMcDplusTrkGen || doprocessMcDsTrkGen || doprocessMcLcTrkGen || doprocessMcXicTrkGen) {
      AxisSpec axisOrigin{2, static_cast<double>(RecoDecay::OriginType::Prompt) - 0.5, static_cast<double>(RecoDecay::OriginType::NonPrompt) + 0.5, "Charm origin"};
      AxisSpec axisSign{2, static_cast<double>(LikeSignPair) - 0.5, static_cast<double>(UnLikeSignPair) + 0.5, "Pair sign"};
      std::vector<AxisSpec> axesGenPair{genCfg.binGenKstar, genCfg.binGenPtCharm, genCfg.binGenPtTrack, axisOrigin, axisSign};
      const char* pairTitle = ";k* (GeV/c);pT D (GeV/c);pT proton (GeV/c);Charm origin;Pair sign";
      if (doprocessMcDsTrkGen) {
        pairTitle = ";k* (GeV/c);pT D_{s} (GeV/c);pT track (GeV/c);Charm origin;Pair sign";
      } else if (doprocessMcLcTrkGen || doprocessMcXicTrkGen) {
        pairTitle = doprocessMcLcTrkGen ? ";k* (GeV/c);pT #Lambda_{c} (GeV/c);pT track (GeV/c);Charm origin;Pair sign;Multiplicity" : ";k* (GeV/c);pT #Xi_{c} (GeV/c);pT track (GeV/c);Charm origin;Pair sign;Multiplicity";
        // classes of the event mixing, to weight the mixed events of each class with its number of same-event pairs
        axesGenPair.emplace_back(mixingBinMult, "Multiplicity");
        // subsets of the same-event pairs, in which the track and the charm hadron come from the decay of the same particle or from the same parton
        registryCharmHadronQa.add("Gen/hSESameDecay", pairTitle, {HistType::kTHnSparseD, axesGenPair}, true);
        registryCharmHadronQa.add("Gen/hSESameParton", pairTitle, {HistType::kTHnSparseD, axesGenPair}, true);
      }
      registryCharmHadronQa.add("Gen/hSE", pairTitle, {HistType::kTHnSparseD, axesGenPair}, true);
      registryCharmHadronQa.add("Gen/hME", pairTitle, {HistType::kTHnSparseD, axesGenPair}, true);
      registryCharmHadronQa.add("Gen/hPtCharm", ";pT D (GeV/c);Charm origin", {HistType::kTH2D, {genCfg.binGenPtCharm, axisOrigin}}, true);
      const AxisSpec axisKstar1D{genCfg.genKstarNBins.value, genCfg.genKstarMin.value, genCfg.genKstarMax.value, "k* (GeV/c)"};
      registryCharmHadronQa.add("Gen/hSEPairs", ";k* (GeV/c);Entries", {HistType::kTH1D, {axisKstar1D}}, true);
      registryCharmHadronQa.add("Gen/hMEPairs", ";k* (GeV/c);Entries", {HistType::kTH1D, {axisKstar1D}}, true);
      registryCharmHadronQa.add("Gen/hRawCF", ";k* (GeV/c);SE / ME", {HistType::kTH1D, {axisKstar1D}}, true);
    }

    // setup columnpolicy for binning
    colBinningMult = {{mixingBinVztx, mixingBinMult}};
    colBinningMultPercentile = {{mixingBinVztx, mixingBinMultPercentile}};
    colBinningMultMultPercentile = {{mixingBinVztx, mixingBinMult, mixingBinMultPercentile}};
    eventHisto.init(&registry);
    allTrackHisto.init(&registry, binmultTempFit, binMulPercentile, binpTTrack, binEta, binPhi, binTempFitVarTrack, binNSigmaTPC, binNSigmaTOF, binNSigmaTPCTOF, binTPCClusters, dummy, dummy, isMc, trackSel.pdgCodeTrack1, true);
    selectedTrackHisto.init(&registry, binmultTempFit, binMulPercentile, binpTTrack, binEta, binPhi, binTempFitVarTrack, binNSigmaTPC, binNSigmaTOF, binNSigmaTPCTOF, binTPCClusters, dummy, dummy, isMc, trackSel.pdgCodeTrack1, true);
    if (isMc && (std::abs(trackSel.pdgCodeTrack1.value) == kKPlus || std::abs(trackSel.pdgCodeTrack1.value) == kPiPlus)) {
      // DCA templates of kaons and pions from heavy-flavour decays, split into charm and beauty origin (to reweight them separately).
      // For tracks from beauty-hadron decays the producer stores the PDG code of the beauty-hadron ancestor in motherPDG.
      // Booked next to hDCAxy_SecondaryFromHF of all tracks (Track_one_MC) and of the tracks in same-event pairs (Track_allSelected_MC).
      const AxisSpec axisPt{binpTTrack, "#it{p}_{T} (GeV/#it{c})"};
      const AxisSpec axisDcaXy{binTempFitVarTrack, "DCA_{xy} (cm)"};
      const AxisSpec axisDcaZ{binTempFitVarTrack, "DCA_{z} (cm)"};
      const AxisSpec axisMult{binmultTempFit, "Multiplicity"};
      for (const auto& folder : {"Track_one_MC", "Track_allSelected_MC"}) {
        if (std::abs(trackSel.pdgCodeTrack1.value) == kPiPlus) {
          // FemtoDreamParticleHisto books the SecondaryFromHF histograms for kaons only, but fills them for every track with this origin
          registry.add((std::string(folder) + "/Debug/hPDGmother_SecondaryFromHF").c_str(), "; PDG mother; Entries", kTH1I, {{12001, -6000.5, 6000.5}});
          registry.add((std::string(folder) + "/hDCAxy_SecondaryFromHF").c_str(), "; #it{p}_{T} (GeV/#it{c}); DCA_{xy} (cm)", kTHnSparseF, {axisPt, axisDcaXy, axisDcaZ, axisMult});
        }
        registry.add((std::string(folder) + "/hDCAxy_SecondaryFromCharm").c_str(), "Tracks from charm-hadron decays; #it{p}_{T} (GeV/#it{c}); DCA_{xy} (cm)", kTHnSparseF, {axisPt, axisDcaXy, axisDcaZ, axisMult});
        registry.add((std::string(folder) + "/hDCAxy_SecondaryFromBeauty").c_str(), "Tracks from beauty-hadron decays; #it{p}_{T} (GeV/#it{c}); DCA_{xy} (cm)", kTHnSparseF, {axisPt, axisDcaXy, axisDcaZ, axisMult});
      }
      fillHfTemplates = true;
    }

    sameEventCont.init(&registry,
                       binkstar, binpTTrack, binkT, binmT, mixingBinMult, mixingBinMultPercentile,
                       bin4Dkstar, bin4DmT, bin4DMult, bin4DmultPercentile,
                       isMc, pairQASetting.use4D, pairQASetting.extendedPlots,
                       pairQASetting.highkstarCut,
                       pairQASetting.smearingByOrigin, binInvMass);

    sameEventCont.setPDGCodes(trackSel.pdgCodeTrack1.value, charmHadPDGCode);
    mixedEventCont.init(&registry,
                        binkstar, binpTTrack, binkT, binmT, mixingBinMult, mixingBinMultPercentile,
                        bin4Dkstar, bin4DmT, bin4DMult, bin4DmultPercentile,
                        isMc, pairQASetting.use4D, pairQASetting.extendedPlots,
                        pairQASetting.highkstarCut,
                        pairQASetting.smearingByOrigin, binInvMass);

    mixedEventCont.setPDGCodes(trackSel.pdgCodeTrack1.value, charmHadPDGCode);
    registryMixQa.add("MixingQA/hSECollisionBins", "; bin; Entries", kTH1F, {{120, -0.5, 119.5}});
    registryMixQa.add("MixingQA/hSECollisionPool", "; Vz (cm); Mul", kTH2F, {{100, -10, 10}, {200, 0, 200}});
    registryMixQa.add("MixingQA/hMECollisionBins", "; bin; Entries", kTH1F, {{120, -0.5, 119.5}});
    registryCharmHadronQa.add("CharmHadronQA/hPtVsMass", "; #it{p}_{T} (GeV/#it{c}); inv. mass (GeV/#it{c}^{2})", kTH2F, {binpTCharm, binInvMass});

    if (pairQASetting.useCPR.value && process3Prong) {
      pairCleaner3Prong.init(&registry);
      pairCloseRejectionSE3Prong.init(&registry, &registry, pairQASetting.cprDeltaPhiMax.value, pairQASetting.cprDeltaEtaMax.value, pairQASetting.cprPlotPerRadii.value, 1);
      pairCloseRejectionME3Prong.init(&registry, &registry, pairQASetting.cprDeltaPhiMax.value, pairQASetting.cprDeltaEtaMax.value, pairQASetting.cprPlotPerRadii.value, 2);
    } else if (pairQASetting.useCPR.value && process2Prong) {
      pairCleaner2Prong.init(&registry);
      pairCloseRejectionSE2Prong.init(&registry, &registry, pairQASetting.cprDeltaPhiMax.value, pairQASetting.cprDeltaEtaMax.value, pairQASetting.cprPlotPerRadii.value, 1);
      pairCloseRejectionME2Prong.init(&registry, &registry, pairQASetting.cprDeltaPhiMax.value, pairQASetting.cprDeltaEtaMax.value, pairQASetting.cprPlotPerRadii.value, 2);
    } else if (pairQASetting.useCPR.value && processDstar) {
      pairCleanerDstar.init(&registry);
      pairCloseRejectionSEDstar.init(&registry, &registry, pairQASetting.cprDeltaPhiMax.value, pairQASetting.cprDeltaEtaMax.value, pairQASetting.cprPlotPerRadii.value, 1);
      pairCloseRejectionMEDstar.init(&registry, &registry, pairQASetting.cprDeltaPhiMax.value, pairQASetting.cprDeltaEtaMax.value, pairQASetting.cprPlotPerRadii.value, 2);
    }
  }

  template <typename CollisionType>
  void fillCollision(CollisionType const& col)
  {
    registryMixQa.fill(HIST("MixingQA/hSECollisionBins"), colBinningMult.getBin({col.posZ(), col.multNtr()}));
    registryMixQa.fill(HIST("MixingQA/hSECollisionPool"), col.posZ(), col.multNtr());
  }

  /// Compute the charm hadron candidates mass with the daughter masses
  template <DecayChannel Channel, typename Candidate>
  float getCharmHadronMass(const Candidate& cand, bool ReturnDaughMass = false)
  {
    float invMass = 0.0f;
    if constexpr (Channel == DecayChannel::ScToLcPi) {
      return ReturnDaughMass ? cand.massLc() : cand.deltaMass();
    } else if constexpr (Channel == DecayChannel::LcToPKPi) {
      if (cand.candidateSelFlag() == 1) {
        invMass = cand.m(std::array{MassProton, MassKPlus, MassPiPlus});
        return invMass;
      }
      invMass = cand.m(std::array{MassPiPlus, MassKPlus, MassProton});
      return invMass;
    } else if constexpr (Channel == DecayChannel::DsToKKPi) {
      if (cand.candidateSelFlag() == 1) {
        return cand.m(std::array{MassKPlus, MassKPlus, MassPiPlus});
      }
      return cand.m(std::array{MassPiPlus, MassKPlus, MassKPlus});
    } else if constexpr (Channel == DecayChannel::DplusToPiKPi) { // D+ → π K π (PDG: 411)
      invMass = cand.m(std::array{MassPiPlus, MassKPlus, MassPiPlus});
      return invMass;
    } else if constexpr (Channel == DecayChannel::D0ToPiK) { // D0 → π K  (PDG: 421)
      if (cand.candidateSelFlag() == 1) {
        invMass = cand.m(std::array{MassPiPlus, MassKPlus});
        return invMass;
      }
      invMass = cand.m(std::array{MassKPlus, MassPiPlus});
      return invMass;
    } else if constexpr (Channel == DecayChannel::DstarToD0Pi) { // D* → D0π (PDG: 413)
      float mDstar = 0.f;
      float mD0 = 0.f;
      if (cand.charge() > 0.f) {
        mDstar = cand.m(std::array{MassPiPlus, MassKPlus, MassPiPlus});
        mD0 = cand.mDaughD0(std::array{MassPiPlus, MassKPlus});
      } else {
        mDstar = cand.m(std::array{MassKPlus, MassPiPlus, MassPiPlus});
        mD0 = cand.mDaughD0(std::array{MassKPlus, MassPiPlus});
      }
      if (ReturnDaughMass) {
        return mD0;
      }
      return mDstar - mD0;
    } else if constexpr (Channel == DecayChannel::XicToXiPiPi) {
      invMass = cand.m(std::array{MassXiMinus, MassPiPlus, MassPiPlus});
      return invMass;
    }
    // Add more channels as needed
    return 0.f;
  }

  template <DecayChannel Channel, typename Candidate, typename Track>
  float getCharmHadronTrackMass(const Candidate& cand,
                                const Track& trk,
                                int trkPDGCode)
  {
    auto pVecProng0 = RecoDecayPtEtaPhi::pVector(cand.prong0Pt(), cand.prong0Eta(), cand.prong0Phi());
    auto pVecProng1 = RecoDecayPtEtaPhi::pVector(cand.prong1Pt(), cand.prong1Eta(), cand.prong1Phi());
    auto pVecTrack = RecoDecayPtEtaPhi::pVector(trk.pt(), trk.eta(), trk.phi());

    double trackMassHyp = 0.;
    switch (trkPDGCode) {
      case kProton:
        trackMassHyp = MassProton;
        break;
      case kPiPlus:
        trackMassHyp = MassPiPlus;
        break;
      case kKPlus:
        trackMassHyp = MassKPlus;
        break;
      case kDeuteron:
        trackMassHyp = MassDeuteron;
        break;
      default:
        LOG(fatal) << "Invalid PDG code for track mass hypothesis: " << trkPDGCode;
    }

    if constexpr (Channel == DecayChannel::ScToLcPi) {
      auto pVecSc = RecoDecayPtEtaPhi::pVector(cand.pt(), cand.eta(), cand.phi());
      return RecoDecay::m(std::array{pVecSc, pVecTrack}, std::array{static_cast<double>(cand.massLc() + cand.deltaMass()), trackMassHyp});
    }

    // D0 → K π + track (2-prong)
    if constexpr (Channel == DecayChannel::D0ToPiK) {
      const auto pVecCharmTrk = std::array{pVecProng0, pVecProng1, pVecTrack};
      std::array<double, 3> massCharmTrk{};

      if (cand.candidateSelFlag() == 1) {
        massCharmTrk = {MassPiPlus, MassKPlus, trackMassHyp};
      } else {
        massCharmTrk = {MassKPlus, MassPiPlus, trackMassHyp};
      }

      return static_cast<float>(RecoDecay::m(pVecCharmTrk, massCharmTrk));
    }

    // Ξc⁺ → Ξ π π + track
    if constexpr (Channel == DecayChannel::XicToXiPiPi) {
      auto pVecProng2 = RecoDecayPtEtaPhi::pVector(cand.prong2Pt(), cand.prong2Eta(), cand.prong2Phi());
      const auto pVecCharmTrk = std::array{pVecProng0, pVecProng1, pVecProng2, pVecTrack};
      const std::array<double, 4> massCharmTrk{MassXiMinus, MassPiPlus, MassPiPlus, trackMassHyp};
      return static_cast<float>(RecoDecay::m(pVecCharmTrk, massCharmTrk));
    }

    // 3-prong: Λc → p K π, Ds → K K π, D+ → π K π, D* → D0π + track
    if constexpr (Channel == DecayChannel::LcToPKPi || Channel == DecayChannel::DsToKKPi || Channel == DecayChannel::DplusToPiKPi || Channel == DecayChannel::DstarToD0Pi) {
      auto pVecProng2 = RecoDecayPtEtaPhi::pVector(cand.prong2Pt(), cand.prong2Eta(), cand.prong2Phi());
      const auto pVecCharmTrk = std::array{pVecProng0, pVecProng1, pVecProng2, pVecTrack};
      std::array<double, 4> massCharmTrk{};

      if constexpr (Channel == DecayChannel::LcToPKPi) {
        // Λc⁺ → p K π
        if (cand.candidateSelFlag() == 1) {
          massCharmTrk = {MassProton, MassKPlus, MassPiPlus, trackMassHyp};
        } else {
          massCharmTrk = {MassPiPlus, MassKPlus, MassProton, trackMassHyp};
        }
      } else if constexpr (Channel == DecayChannel::DsToKKPi) {
        if (cand.candidateSelFlag() == 1) {
          massCharmTrk = {MassKPlus, MassKPlus, MassPiPlus, trackMassHyp};
        } else {
          massCharmTrk = {MassPiPlus, MassKPlus, MassKPlus, trackMassHyp};
        }
      } else if constexpr (Channel == DecayChannel::DplusToPiKPi) {
        // D⁺ → π K π
        massCharmTrk = {MassPiPlus, MassKPlus, MassPiPlus, trackMassHyp};
      } else if constexpr (Channel == DecayChannel::DstarToD0Pi) {
        // D* → D0π
        if (cand.candidateSelFlag() == 1) {
          massCharmTrk = {MassPiPlus, MassKPlus, MassPiPlus, trackMassHyp};
        } else {
          massCharmTrk = {MassKPlus, MassPiPlus, MassPiPlus, trackMassHyp};
        }
      }

      return static_cast<float>(RecoDecay::m(pVecCharmTrk, massCharmTrk));
    }
    return -1.f;
  }

  template <DecayChannel Channel, typename Candidate>
  bool isCharmCandidateSelected(Candidate const& candidate, float mass) const
  {
    if constexpr (Channel == DecayChannel::ScToLcPi) {
      int const chargeAbs = std::abs(candidate.charge());
      return (chargeAbs == 0 || chargeAbs == ChargeDoublyCharged) &&
             mass >= charmSel.charmHadMinInvMass.value && mass <= charmSel.charmHadMaxInvMass.value &&
             candidate.pt() >= charmSel.charmHadMinPt.value && candidate.pt() <= charmSel.charmHadMaxPt.value;
    }
    return mass >= charmSel.charmHadMinInvMass.value && mass <= charmSel.charmHadMaxInvMass.value;
  }

  template <DecayChannel Channel, typename Candidate>
  float getCharmHadronPdgMass(Candidate const& candidate) const
  {
    if constexpr (Channel == DecayChannel::ScToLcPi) {
      return candidate.charge() == 0 ? MassSigmaC0 : MassSigmaCPlusPlus;
    }
    return massTwo;
  }

  template <bool IsMc, DecayChannel Channel, typename Container, typename Track, typename Candidate, typename Collision>
  void fillPairHistogram(Container& container, Track const& track, Candidate const& candidate, Collision const& col)
  {
    if constexpr (Channel == DecayChannel::ScToLcPi) {
      int const pdg = candidate.charge() == 0 ? Pdg::kSigmaC0 : Pdg::kSigmaCPlusPlus;
      container.setPDGCodes(trackSel.pdgCodeTrack1.value, pdg);
    }
    container.template setPair<IsMc, true>(track, candidate, col.multNtr(), col.multV0M(), pairQASetting.use4D, pairQASetting.extendedPlots, pairQASetting.smearingByOrigin);
  }

  /// Whether a track from a heavy-flavour decay (kSecondaryFromHF) comes from a beauty-hadron decay
  /// (for these tracks the producer stores the PDG code of the beauty-hadron ancestor in motherPDG)
  template <typename TrackType>
  bool isHfTrackFromBeauty(TrackType const& track)
  {
    const int pdgHfAncestor = std::abs(track.fdExtMCParticle().motherPDG());
    return pdgHfAncestor / RecoDecay::PdgDivisorMeson == kBottom || pdgHfAncestor / RecoDecay::PdgDivisorBaryon == kBottom;
  }

  /// Fill the DCA templates of kaons and pions from heavy-flavour decays, split into charm and beauty origin
  /// \tparam IsPairTrack true for a track in a same-event pair (folder Track_allSelected_MC), false for all tracks (folder Track_one_MC)
  template <bool IsPairTrack, typename TrackType>
  void fillHfOriginTemplates(TrackType const& track, const int mult)
  {
    if (!fillHfTemplates || !track.has_fdMCParticle() ||
        track.fdMCParticle().partOriginMCTruth() != aod::femtodreamMCparticle::ParticleOriginMCTruth::kSecondaryFromHF) {
      return;
    }
    const bool isFromBeauty = isHfTrackFromBeauty(track);
    if constexpr (IsPairTrack) {
      if (isFromBeauty) {
        registry.fill(HIST("Track_allSelected_MC/hDCAxy_SecondaryFromBeauty"), track.pt(), track.tempFitVar(), track.dcaZ(), mult);
      } else {
        registry.fill(HIST("Track_allSelected_MC/hDCAxy_SecondaryFromCharm"), track.pt(), track.tempFitVar(), track.dcaZ(), mult);
      }
    } else {
      if (isFromBeauty) {
        registry.fill(HIST("Track_one_MC/hDCAxy_SecondaryFromBeauty"), track.pt(), track.tempFitVar(), track.dcaZ(), mult);
      } else {
        registry.fill(HIST("Track_one_MC/hDCAxy_SecondaryFromCharm"), track.pt(), track.tempFitVar(), track.dcaZ(), mult);
      }
    }
  }

  /// This function processes the same event and takes care of all the histogramming
  template <bool IsMc, DecayChannel Channel, typename CandType, typename PartitionType, typename TableTracks, typename Collision>
  void doSameEvent(CandType& sliceCharmHad, PartitionType& sliceTrk1, TableTracks const& parts, Collision const& col)
  {
    fillCollision(col);
    constexpr int64_t ProcessType = 1; // same event
    for (auto const& [p1, p2] : combinations(CombinationsFullIndexPolicy(sliceTrk1, sliceCharmHad))) {

      if constexpr (Channel == DecayChannel::D0ToPiK) {
        if (p1.trackId() == p2.prong0Id() || p1.trackId() == p2.prong1Id()) {
          continue;
        }

        if (pairQASetting.useCPR.value) {
          if (pairCloseRejectionSE2Prong.isClosePair(p1, p2, parts, col.magField())) {
            continue;
          }
        }

        if (!pairCleaner2Prong.isCleanPair(p1, p2, parts)) {
          continue;
        }
      }

      if constexpr (Channel == DecayChannel::LcToPKPi || Channel == DecayChannel::DsToKKPi || Channel == DecayChannel::DplusToPiKPi) {
        if (p1.trackId() == p2.prong0Id() || p1.trackId() == p2.prong1Id() || p1.trackId() == p2.prong2Id()) {
          continue;
        }
        if (pairQASetting.useCPR.value) {
          if (pairCloseRejectionSE3Prong.isClosePair(p1, p2, parts, col.magField())) {
            continue;
          }
        }

        if (!pairCleaner3Prong.isCleanPair(p1, p2, parts)) {
          continue;
        }
      }

      if constexpr (Channel == DecayChannel::XicToXiPiPi) {
        if (p1.trackId() == p2.prong1Id() || p1.trackId() == p2.prong2Id() ||
            p1.trackId() == p2.cascBachelorTrackId() ||
            p1.trackId() == p2.cascPosTrackId() || p1.trackId() == p2.cascNegTrackId()) {
          continue;
        }
        if (pairQASetting.useCPR.value) {
          if (pairCloseRejectionSE3Prong.isClosePair(p1, p2, parts, col.magField())) {
            continue;
          }
        }
      }

      if constexpr (Channel == DecayChannel::ScToLcPi) {
        if (p1.trackId() == p2.prong0Id() || p1.trackId() == p2.prong1Id() ||
            p1.trackId() == p2.prong2Id() || p1.trackId() == p2.softPiId()) {
          continue;
        }
      }

      if constexpr (Channel == DecayChannel::DstarToD0Pi) {
        if (p1.trackId() == p2.prong0Id() || p1.trackId() == p2.prong1Id() || p1.trackId() == p2.prong2Id()) {
          continue;
        }
        if (pairQASetting.useCPR.value) {
          if (pairCloseRejectionSEDstar.isClosePair(p1, p2, parts, col.magField())) {
            continue;
          }
        }

        if (!pairCleanerDstar.isCleanPair(p1, p2, parts)) {
          continue;
        }
      }

      float const charmMass = getCharmHadronPdgMass<Channel>(p2);
      float kstar = FemtoDreamMath::getkstar(p1, massOne, p2, charmMass);
      if (kstar > pairQASetting.highkstarCut) {
        continue;
      }
      float invMass = getCharmHadronMass<Channel>(p2);

      if (!isCharmCandidateSelected<Channel>(p2, invMass)) {
        continue;
      }

      if (p2.pt() < charmSel.charmHadMinPt || p2.pt() > charmSel.charmHadMaxPt) {
        continue;
      }

      float massForPairDifference = invMass;
      if constexpr (Channel == DecayChannel::ScToLcPi) {
        massForPairDifference += p2.massLc();
      }
      float deltaInvMassPair = getCharmHadronTrackMass<Channel>(p2, p1, trackSel.pdgCodeTrack1.value) - massForPairDifference;

      // associated track charge
      float chargeTrack = 0.;
      if ((p1.cut() & CutBitChargePositive) == CutBitChargePositive) {
        chargeTrack = PositiveCharge;
      } else {
        chargeTrack = NegativeCharge;
      }
      int pairSign = 0;
      if constexpr (Channel == DecayChannel::ScToLcPi) {
        pairSign = p2.charge() == 0 ? PairNotDefined : (chargeTrack * p2.charge() > 0 ? LikeSignPair : UnLikeSignPair);
      } else if (chargeTrack == p2.charge()) {
        pairSign = LikeSignPair;
      } else if (chargeTrack == -p2.charge()) {
        pairSign = UnLikeSignPair;
      } else {
        pairSign = ReflectedPair;
      }

      /// Filling QA histograms of the selected tracks
      selectedTrackHisto.fillQA<IsMc, true>(p1, static_cast<aod::femtodreamparticle::MomentumType>(trackSel.confTempFitVarMomentum.value), col.multNtr(), col.multV0M());
      if constexpr (IsMc) {
        fillHfOriginTemplates<true>(p1, col.multNtr());
      }

      int charmHadMc = 0;
      int originType = 0;
      int flagMcResonance = 0;
      if constexpr (IsMc) {
        charmHadMc = p2.flagMc();
        originType = p2.originMcRec();
        flagMcResonance = p2.flagMcResonance();
      }

      tables.rowFemtoResultPairs(
        invMass,
        p2.pt(),
        p1.pt(),
        p2.bdtBkg(),
        p2.bdtPrompt(),
        p2.bdtFD(),
        kstar,
        FemtoDreamMath::getkT(p1, massOne, p2, charmMass),
        FemtoDreamMath::getmT(p1, massOne, p2, charmMass),
        col.multNtr(),
        col.multV0M(),
        p2.charge(),
        pairSign,
        deltaInvMassPair,
        ProcessType,
        charmHadMc,
        originType, flagMcResonance);

      fillPairHistogram<IsMc, Channel>(sameEventCont, p1, p2, col);
    }
  }

  template <bool IsMc, DecayChannel Channel, typename CollisionType, typename PartitionType1, typename PartitionType2, typename TableTracks, typename BinningType>
  void doMixedEvent(CollisionType const& cols, PartitionType1& charms, PartitionType2& trks, TableTracks const& parts, BinningType const& policy)
  {
    constexpr int64_t ProcessType = 2; // mixed event
    // Mixed events that contain the pair of interest
    Partition<CollisionType> partitionMaskedCol1 = (aod::femtodreamcollision::bitmaskTrackOne & BitMask) == BitMask;
    partitionMaskedCol1.bindTable(cols);

    Partition<CollisionType> partitionMaskedCol2 = (aod::femtodreamcollision::bitmaskTrackTwo & BitMask) == BitMask;
    partitionMaskedCol2.bindTable(cols);

    for (auto const& [collision1, collision2] : combinations(soa::CombinationsBlockFullIndexPolicy(policy, mixSetting.mixingDepth, -1, *partitionMaskedCol1.mFiltered, *partitionMaskedCol2.mFiltered))) {
      // make sure that tracks in the same events are not mixed
      if (collision1.globalIndex() == collision2.globalIndex()) {
        continue;
      }

      const int multiplicityCol = collision1.multNtr();
      registryMixQa.fill(HIST("MixingQA/hMECollisionBins"), colBinningMult.getBin({collision1.posZ(), multiplicityCol}));

      auto sliceTrk1 = trks->sliceByCached(aod::femtodreamparticle::fdCollisionId, collision1.globalIndex(), cache);
      auto sliceCharmHad = charms->sliceByCached(aod::femtodreamparticle::fdCollisionId, collision2.globalIndex(), cache);
      for (const auto& [p1, p2] : combinations(CombinationsFullIndexPolicy(sliceTrk1, sliceCharmHad))) {

        if constexpr (Channel == DecayChannel::D0ToPiK) {

          if (pairQASetting.useCPR.value) {
            if (pairCloseRejectionME2Prong.isClosePair(p1, p2, parts, collision1.magField())) {
              continue;
            }
          }

          if (!pairCleaner2Prong.isCleanPair(p1, p2, parts)) {
            continue;
          }
        }

        if constexpr (Channel == DecayChannel::DplusToPiKPi || Channel == DecayChannel::LcToPKPi || Channel == DecayChannel::DsToKKPi) {

          if (pairQASetting.useCPR.value) {
            if (pairCloseRejectionME3Prong.isClosePair(p1, p2, parts, collision1.magField())) {
              continue;
            }
          }

          if (!pairCleaner3Prong.isCleanPair(p1, p2, parts)) {
            continue;
          }
        }

        if constexpr (Channel == DecayChannel::XicToXiPiPi) {
          if (pairQASetting.useCPR.value) {
            if (pairCloseRejectionME3Prong.isClosePair(p1, p2, parts, collision1.magField())) {
              continue;
            }
          }
        }

        if constexpr (Channel == DecayChannel::DstarToD0Pi) {

          if (pairQASetting.useCPR.value) {
            if (pairCloseRejectionME3Prong.isClosePair(p1, p2, parts, collision1.magField())) {
              continue;
            }
          }

          if (!pairCleanerDstar.isCleanPair(p1, p2, parts)) {
            continue;
          }
        }

        float const charmMass = getCharmHadronPdgMass<Channel>(p2);
        float kstar = FemtoDreamMath::getkstar(p1, massOne, p2, charmMass);
        if (kstar > pairQASetting.highkstarCut) {
          continue;
        }

        float invMass = getCharmHadronMass<Channel>(p2);

        if (!isCharmCandidateSelected<Channel>(p2, invMass)) {
          continue;
        }

        if (p2.pt() < charmSel.charmHadMinPt || p2.pt() > charmSel.charmHadMaxPt) {
          continue;
        }

        float massForPairDifference = invMass;
        if constexpr (Channel == DecayChannel::ScToLcPi) {
          massForPairDifference += p2.massLc();
        }
        float deltaInvMassPair = getCharmHadronTrackMass<Channel>(p2, p1, trackSel.pdgCodeTrack1.value) - massForPairDifference;

        // associated track charge
        float chargeTrack = 0.;
        if ((p1.cut() & CutBitChargePositive) == CutBitChargePositive) {
          chargeTrack = PositiveCharge;
        } else {
          chargeTrack = NegativeCharge;
        }
        int pairSign = 0;
        if constexpr (Channel == DecayChannel::ScToLcPi) {
          pairSign = p2.charge() == 0 ? PairNotDefined : (chargeTrack * p2.charge() > 0 ? LikeSignPair : UnLikeSignPair);
        } else if (chargeTrack == p2.charge()) {
          pairSign = LikeSignPair;
        } else if (chargeTrack == -p2.charge()) {
          pairSign = UnLikeSignPair;
        } else {
          pairSign = ReflectedPair;
        }

        int charmHadMc = 0;
        int originType = 0;
        int flagMcResonance = 0;
        if constexpr (IsMc) {
          charmHadMc = p2.flagMc();
          originType = p2.originMcRec();
          flagMcResonance = p2.flagMcResonance();
        }

        tables.rowFemtoResultPairs(
          invMass,
          p2.pt(),
          p1.pt(),
          p2.bdtBkg(),
          p2.bdtPrompt(),
          p2.bdtFD(),
          kstar,
          FemtoDreamMath::getkT(p1, massOne, p2, charmMass),
          FemtoDreamMath::getmT(p1, massOne, p2, charmMass),
          collision1.multNtr(),
          collision1.multV0M(),
          p2.charge(),
          pairSign,
          deltaInvMassPair,
          ProcessType,
          charmHadMc,
          originType, flagMcResonance);

        fillPairHistogram<IsMc, Channel>(mixedEventCont, p1, p2, collision1);
      }
    }
  }

  /// Copy the MC truth of a particle from the producer to the output tables
  /// \param truths  table of the producer with one row per row of the table of the particle
  template <typename TableType, typename TruthsType, typename ParticleType>
  static void fillMcTruth(TableType& table, TruthsType const& truths, ParticleType const& particle)
  {
    const auto truth = truths.rawIteratorAt(particle.globalIndex() - truths.offset());
    table(truth.pdgCode(), truth.ptGen(), truth.etaGen(), truth.phiGen(), truth.pdgCodeMother(), truth.pdgCodeAncestor(), truth.idAncestor(), truth.idCharmHadron(), truth.idParton());
  }

  /// \param candTruths  table with the MC truth of all charm-hadron candidates, nullptr if it is not available
  /// \param trkTruths  table with the MC truth of all tracks, nullptr if it is not available
  template <bool IsMc, DecayChannel Channel, typename TrackType, typename CandType, typename CollType>
  void fillTables(const CollType& col,
                  const TrackType& sliceTrk1,
                  const CandType& sliceCharmHad,
                  [[maybe_unused]] aod::FDHfCandTruths const* candTruths = nullptr,
                  [[maybe_unused]] aod::FDHfPartTruths const* trkTruths = nullptr)
  {
    int64_t timeStamp = -999;

    // ---- Fill Charm-Hadron Table ----
    for (auto const& part : sliceCharmHad) {
      float invMass = getCharmHadronMass<Channel>(part);
      registryCharmHadronQa.fill(
        HIST("CharmHadronQA/hPtVsMass"),
        part.pt(), invMass);

      if constexpr (Channel == DecayChannel::ScToLcPi) {
        if (!isCharmCandidateSelected<Channel>(part, invMass)) {
          continue;
        }
      }
      timeStamp = part.timeStamp();

      int charmHadMc = 0;
      int originType = 0;
      int flagMcResonance = 0;
      if constexpr (IsMc) {
        charmHadMc = part.flagMc();
        originType = part.originMcRec();
        flagMcResonance = part.flagMcResonance();
      }

      if constexpr (Channel == DecayChannel::DplusToPiKPi || Channel == DecayChannel::LcToPKPi || Channel == DecayChannel::DsToKKPi || Channel == DecayChannel::XicToXiPiPi) {
        tables.rowFemtoResultCharmProngs(
          part.candidateSelFlag(),
          part.prong0Pt(),
          part.prong1Pt(),
          part.prong2Pt(),
          part.prong0Eta(),
          part.prong1Eta(),
          part.prong2Eta(),
          part.prong0Phi(),
          part.prong1Phi(),
          part.prong2Phi());
        if constexpr (IsMc) {
          if (candTruths != nullptr) {
            fillMcTruth(tables.rowFemtoTruthCharm, *candTruths, part);
          }
        }
      }

      if constexpr (Channel == DecayChannel::DplusToPiKPi || Channel == DecayChannel::LcToPKPi || Channel == DecayChannel::DsToKKPi) {

        tables.rowFemtoResultCharm3Prong(
          col.globalIndex(),
          timeStamp,
          invMass,
          part.pt(),
          part.eta(),
          part.phi(),
          part.prong0Id(),
          part.prong1Id(),
          part.prong2Id(),
          part.charge(),
          part.bdtBkg(),
          part.bdtPrompt(),
          part.bdtFD(),
          charmHadMc,
          originType, flagMcResonance);
      } else if constexpr (Channel == DecayChannel::ScToLcPi) {
        tables.rowFemtoResultCharmSc(col.globalIndex(),
                                     timeStamp,
                                     invMass,
                                     part.massLc(),
                                     part.pt(),
                                     part.eta(),
                                     part.phi(),
                                     part.prong0Id(),
                                     part.prong1Id(),
                                     part.prong2Id(),
                                     part.softPiId(),
                                     part.chargeLc(),
                                     part.sourceScId(),
                                     part.candidateSelFlag(),
                                     part.charge(),
                                     part.bdtBkg(),
                                     part.bdtPrompt(),
                                     part.bdtFD(),
                                     charmHadMc,
                                     originType, flagMcResonance);
      } else if constexpr (Channel == DecayChannel::XicToXiPiPi) {
        tables.rowFemtoResultCharm3Prong(
          col.globalIndex(),
          timeStamp,
          invMass,
          part.pt(),
          part.eta(),
          part.phi(),
          part.cascId(),
          part.prong1Id(),
          part.prong2Id(),
          part.charge(),
          part.bdtBkg(),
          part.bdtPrompt(),
          part.bdtFD(),
          charmHadMc,
          originType, flagMcResonance);
        tables.rowFemtoResultCharmXiDaus(
          part.cascBachelorTrackId(),
          part.cascPosTrackId(),
          part.cascNegTrackId(),
          part.cascBachelorPt(),
          part.cascPosPt(),
          part.cascNegPt(),
          part.cascBachelorEta(),
          part.cascPosEta(),
          part.cascNegEta(),
          part.cascBachelorPhi(),
          part.cascPosPhi(),
          part.cascNegPhi());
      } else if constexpr (Channel == DecayChannel::D0ToPiK) {
        tables.rowFemtoResultCharm2Prong(
          col.globalIndex(),
          timeStamp,
          invMass,
          part.pt(),
          part.eta(),
          part.phi(),
          part.prong0Id(),
          part.prong1Id(),
          part.charge(),
          part.bdtBkg(),
          part.bdtPrompt(),
          part.bdtFD(),
          charmHadMc,
          originType, flagMcResonance);
      } else if constexpr (Channel == DecayChannel::DstarToD0Pi) {
        float invMassD0 = getCharmHadronMass<Channel>(part, true);
        tables.rowFemtoResultCharmDstar(
          col.globalIndex(),
          timeStamp,
          invMass,
          invMassD0,
          part.pt(),
          part.eta(),
          part.phi(),
          part.prong0Id(),
          part.prong1Id(),
          part.prong2Id(),
          part.charge(),
          part.bdtBkg(),
          part.bdtPrompt(),
          part.bdtFD(),
          charmHadMc,
          originType, flagMcResonance);
      }
    }
    // ---- Fill Track Table ----
    for (auto const& part : sliceTrk1) {
      allTrackHisto.fillQA<IsMc, true>(
        part,
        static_cast<aod::femtodreamparticle::MomentumType>(trackSel.confTempFitVarMomentum.value),
        col.multNtr(),
        col.multV0M());
      if constexpr (IsMc) {
        fillHfOriginTemplates<false>(part, col.multNtr());
      }

      float chargeTrack = ((part.cut() & CutBitChargePositive) == CutBitChargePositive)
                            ? PositiveCharge
                            : NegativeCharge;

      timeStamp = part.timeStamp();
      float tpcNSigma = 999.f;
      float tofNSigma = 999.f;
      switch (trackSel.pdgCodeTrack1.value) {
        case kProton:
          tpcNSigma = part.tpcNSigmaPr();
          tofNSigma = part.tofNSigmaPr();
          break;
        case kPiPlus:
          tpcNSigma = part.tpcNSigmaPi();
          tofNSigma = part.tofNSigmaPi();
          break;
        case kKPlus:
          tpcNSigma = part.tpcNSigmaKa();
          tofNSigma = part.tofNSigmaKa();
          break;
        case kDeuteron:
          tpcNSigma = part.tpcNSigmaDe();
          tofNSigma = part.tofNSigmaDe();
          break;
        default:
          LOG(fatal) << "Unhandled PDG code in PID switch: "
                     << trackSel.pdgCodeTrack1.value;
          break;
      }
      int originMcTrack = -1;
      if constexpr (IsMc) {
        if (part.has_fdMCParticle()) {
          originMcTrack = static_cast<int>(part.fdMCParticle().partOriginMCTruth());
          // tracks from beauty-hadron decays get their own value, so that the derived table keeps the charm/beauty split
          if (fillHfTemplates && originMcTrack == aod::femtodreamMCparticle::ParticleOriginMCTruth::kSecondaryFromHF && isHfTrackFromBeauty(part)) {
            originMcTrack = OriginMcTrackFromBeauty;
          }
        }
      }
      tables.rowFemtoResultTrk(
        col.globalIndex(),
        timeStamp,
        part.pt(),
        part.eta(),
        part.phi(),
        part.trackId(),
        chargeTrack,
        part.tpcNClsFound(),
        part.tpcNClsFindable(),
        part.tpcNClsCrossedRows(),
        tpcNSigma,
        tofNSigma,
        part.dcaXY(),
        originMcTrack);
      tables.rowFemtoResultTrkExtra(
        part.dcaZ(),
        part.tpcNClsShared(),
        part.tpcInnerParam(),
        part.itsNCls(),
        part.itsNClsInnerBarrel(),
        part.tpcNSigmaEl(),
        part.tpcNSigmaPi(),
        part.tpcNSigmaKa(),
        part.tpcNSigmaPr(),
        part.tofNSigmaPi(),
        part.tofNSigmaKa(),
        part.tofNSigmaPr());
      if constexpr (IsMc) {
        if (trkTruths != nullptr) {
          fillMcTruth(tables.rowFemtoTruthTrk, *trkTruths, part);
        }
      }
    }

    // ---- Fill Collision Table ----
    if (sliceCharmHad.size() > 0 || sliceTrk1.size() > 0) {
      tables.rowFemtoResultColl(
        col.globalIndex(),
        timeStamp,
        col.posZ(),
        col.multNtr());
      tables.rowFemtoResultCollExtra(
        col.multV0M(),
        col.sphericity(),
        col.magField());
    }
  }

  template <DecayChannel Channel>
  void runDataThreeProng(FilteredCollisions const& cols,
                         FilteredFDParticles const& parts,
                         FilteredCharmCand3Prongs const& candidates)
  {
    tables.rowFemtoResultCharm3Prong.reserve(2 * candidates.size() + 1);
    tables.rowFemtoResultTrk.reserve(parts.size() + 1);
    for (const auto& col : cols) {
      eventHisto.fillQA(col);
      auto* partitionTrk1Selected = &partitionTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionTrk1Ka;
      }
      auto sliceTrk1 = partitionTrk1Selected->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);
      auto sliceCharmHad = partitionCharmHadron3Prong->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);
      if (fillTableWithCharm.value && sliceCharmHad.size() == 0) {
        continue;
      }
      fillTables<false, Channel>(col, sliceTrk1, sliceCharmHad);
      if (sliceCharmHad.size() > 0 && sliceTrk1.size() > 0) {
        doSameEvent<false, Channel, FilteredCharmCand3Prongs>(sliceCharmHad, sliceTrk1, parts, col);
      }
    }
    if (mixSetting.doMixEvent) {
      auto* partitionTrk1Selected = &partitionTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionTrk1Ka;
      }
      switch (mixSetting.mixingBinPolicy) {
        case femtodreamcollision::kMult:
          doMixedEvent<false, Channel, FilteredCollisions>(cols, partitionCharmHadron3Prong, *partitionTrk1Selected, parts, colBinningMult);
          break;
        case femtodreamcollision::kMultPercentile:
          doMixedEvent<false, Channel, FilteredCollisions>(cols, partitionCharmHadron3Prong, *partitionTrk1Selected, parts, colBinningMultPercentile);
          break;
        case femtodreamcollision::kMultMultPercentile:
          doMixedEvent<false, Channel, FilteredCollisions>(cols, partitionCharmHadron3Prong, *partitionTrk1Selected, parts, colBinningMultMultPercentile);
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    }
  }

  void processDataLcTrk(FilteredCollisions const& cols,
                        FilteredFDParticles const& parts,
                        FilteredCharmCand3Prongs const& candidates)
  {
    runDataThreeProng<DecayChannel::LcToPKPi>(cols, parts, candidates);
  }
  PROCESS_SWITCH(HfTaskCharmHadronsTrackFemtoDream, processDataLcTrk, "Enable processing LcToPKPi and Tracks correlation", false);

  void processDataDsTrk(FilteredCollisions const& cols,
                        FilteredFDParticles const& parts,
                        FilteredCharmCand3Prongs const& candidates)
  {
    runDataThreeProng<DecayChannel::DsToKKPi>(cols, parts, candidates);
  }
  PROCESS_SWITCH(HfTaskCharmHadronsTrackFemtoDream, processDataDsTrk, "Enable processing DsToKKPi and Tracks correlation", false);

  void processDataDplusTrk(FilteredCollisions const& cols,
                           FilteredFDParticles const& parts,
                           FilteredCharmCand3Prongs const& candidates)
  {
    tables.rowFemtoResultCharm3Prong.reserve(candidates.size() + 1);
    tables.rowFemtoResultTrk.reserve(parts.size() + 1);
    for (const auto& col : cols) {
      eventHisto.fillQA(col);
      auto* partitionTrk1Selected = &partitionTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionTrk1Ka;
      }
      auto sliceTrk1 = partitionTrk1Selected->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);
      auto sliceCharmHad = partitionCharmHadron3Prong->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);

      if (fillTableWithCharm.value && sliceCharmHad.size() == 0) {
        continue;
      }
      fillTables<false, DecayChannel::DplusToPiKPi>(col, sliceTrk1, sliceCharmHad);
      if (sliceCharmHad.size() > 0 && sliceTrk1.size() > 0) {
        doSameEvent<false, DecayChannel::DplusToPiKPi, FilteredCharmCand3Prongs>(sliceCharmHad, sliceTrk1, parts, col);
      }
    }
    if (mixSetting.doMixEvent) {
      auto* partitionTrk1Selected = &partitionTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionTrk1Ka;
      }
      switch (mixSetting.mixingBinPolicy) {
        case femtodreamcollision::kMult:
          doMixedEvent<false, DecayChannel::DplusToPiKPi, FilteredCollisions>(cols, partitionCharmHadron3Prong, *partitionTrk1Selected, parts, colBinningMult);
          break;
        case femtodreamcollision::kMultPercentile:
          doMixedEvent<false, DecayChannel::DplusToPiKPi, FilteredCollisions>(cols, partitionCharmHadron3Prong, *partitionTrk1Selected, parts, colBinningMultPercentile);
          break;
        case femtodreamcollision::kMultMultPercentile:
          doMixedEvent<false, DecayChannel::DplusToPiKPi, FilteredCollisions>(cols, partitionCharmHadron3Prong, *partitionTrk1Selected, parts, colBinningMultMultPercentile);
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    }
  }
  PROCESS_SWITCH(HfTaskCharmHadronsTrackFemtoDream, processDataDplusTrk, "Enable processing DplusToPiKPi and Tracks correlation", false);

  void processDataD0Trk(FilteredCollisions const& cols,
                        FilteredFDParticles const& parts,
                        FilteredCharmCand2Prongs const& candidates)
  {
    tables.rowFemtoResultCharm2Prong.reserve(candidates.size() * 2 + 1);
    tables.rowFemtoResultTrk.reserve(parts.size() + 1);
    for (const auto& col : cols) {
      eventHisto.fillQA(col);
      auto* partitionTrk1Selected = &partitionTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionTrk1Ka;
      }
      auto sliceTrk1 = partitionTrk1Selected->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);
      auto sliceCharmHad = partitionCharmHadron2Prong->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);
      if (fillTableWithCharm.value && sliceCharmHad.size() == 0) {
        continue;
      }
      fillTables<false, DecayChannel::D0ToPiK>(col, sliceTrk1, sliceCharmHad);
      if (sliceCharmHad.size() > 0 && sliceTrk1.size() > 0) {
        doSameEvent<false, DecayChannel::D0ToPiK, FilteredCharmCand2Prongs>(sliceCharmHad, sliceTrk1, parts, col);
      }
    }
    if (mixSetting.doMixEvent) {
      auto* partitionTrk1Selected = &partitionTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionTrk1Ka;
      }
      switch (mixSetting.mixingBinPolicy) {
        case femtodreamcollision::kMult:
          doMixedEvent<false, DecayChannel::D0ToPiK, FilteredCollisions>(cols, partitionCharmHadron2Prong, *partitionTrk1Selected, parts, colBinningMult);
          break;
        case femtodreamcollision::kMultPercentile:
          doMixedEvent<false, DecayChannel::D0ToPiK, FilteredCollisions>(cols, partitionCharmHadron2Prong, *partitionTrk1Selected, parts, colBinningMultPercentile);
          break;
        case femtodreamcollision::kMultMultPercentile:
          doMixedEvent<false, DecayChannel::D0ToPiK, FilteredCollisions>(cols, partitionCharmHadron2Prong, *partitionTrk1Selected, parts, colBinningMultMultPercentile);
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    }
  }
  PROCESS_SWITCH(HfTaskCharmHadronsTrackFemtoDream, processDataD0Trk, "Enable processing D0ToPiK and Tracks correlation", false);

  void processDataScTrk(FilteredCollisions const& cols,
                        FilteredFDParticles const& parts,
                        FilteredCharmCandScs const& candidates)
  {
    tables.rowFemtoResultCharmSc.reserve(candidates.size() + 1);
    tables.rowFemtoResultTrk.reserve(parts.size() + 1);
    for (const auto& col : cols) {
      eventHisto.fillQA(col);
      auto* partitionTrk1Selected = &partitionTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionTrk1Ka;
      }
      auto sliceTrk1 = partitionTrk1Selected->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);
      auto sliceCharmHad = partitionCharmHadronSc->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);
      if (fillTableWithCharm.value && sliceCharmHad.size() == 0) {
        continue;
      }
      fillTables<false, DecayChannel::ScToLcPi>(col, sliceTrk1, sliceCharmHad);
      if (sliceCharmHad.size() > 0 && sliceTrk1.size() > 0) {
        doSameEvent<false, DecayChannel::ScToLcPi, FilteredCharmCandScs>(sliceCharmHad, sliceTrk1, parts, col);
      }
    }
    if (mixSetting.doMixEvent) {
      auto* partitionTrk1Selected = &partitionTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionTrk1Ka;
      }
      switch (mixSetting.mixingBinPolicy) {
        case femtodreamcollision::kMult:
          doMixedEvent<false, DecayChannel::ScToLcPi, FilteredCollisions>(cols, partitionCharmHadronSc, *partitionTrk1Selected, parts, colBinningMult);
          break;
        case femtodreamcollision::kMultPercentile:
          doMixedEvent<false, DecayChannel::ScToLcPi, FilteredCollisions>(cols, partitionCharmHadronSc, *partitionTrk1Selected, parts, colBinningMultPercentile);
          break;
        case femtodreamcollision::kMultMultPercentile:
          doMixedEvent<false, DecayChannel::ScToLcPi, FilteredCollisions>(cols, partitionCharmHadronSc, *partitionTrk1Selected, parts, colBinningMultMultPercentile);
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    }
  }
  PROCESS_SWITCH(HfTaskCharmHadronsTrackFemtoDream, processDataScTrk, "Enable processing ScToLcPi and Tracks correlation", false);

  void processDataDstarTrk(FilteredCollisions const& cols,
                           FilteredFDParticles const& parts,
                           FilteredCharmCandDstars const& candidates)
  {
    tables.rowFemtoResultCharmDstar.reserve(candidates.size() + 1);
    tables.rowFemtoResultTrk.reserve(parts.size() + 1);
    for (const auto& col : cols) {
      eventHisto.fillQA(col);
      auto* partitionTrk1Selected = &partitionTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionTrk1Ka;
      }
      auto sliceTrk1 = partitionTrk1Selected->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);
      auto sliceCharmHad = partitionCharmHadronDstar->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);
      if (fillTableWithCharm.value && sliceCharmHad.size() == 0) {
        continue;
      }
      fillTables<false, DecayChannel::DstarToD0Pi>(col, sliceTrk1, sliceCharmHad);
      if (sliceCharmHad.size() > 0 && sliceTrk1.size() > 0) {
        doSameEvent<false, DecayChannel::DstarToD0Pi, FilteredCharmCandDstars>(sliceCharmHad, sliceTrk1, parts, col);
      }
    }
    if (mixSetting.doMixEvent) {
      auto* partitionTrk1Selected = &partitionTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionTrk1Ka;
      }
      switch (mixSetting.mixingBinPolicy) {
        case femtodreamcollision::kMult:
          doMixedEvent<false, DecayChannel::DstarToD0Pi, FilteredCollisions>(cols, partitionCharmHadronDstar, *partitionTrk1Selected, parts, colBinningMult);
          break;
        case femtodreamcollision::kMultPercentile:
          doMixedEvent<false, DecayChannel::DstarToD0Pi, FilteredCollisions>(cols, partitionCharmHadronDstar, *partitionTrk1Selected, parts, colBinningMultPercentile);
          break;
        case femtodreamcollision::kMultMultPercentile:
          doMixedEvent<false, DecayChannel::DstarToD0Pi, FilteredCollisions>(cols, partitionCharmHadronDstar, *partitionTrk1Selected, parts, colBinningMultMultPercentile);
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    }
  }
  PROCESS_SWITCH(HfTaskCharmHadronsTrackFemtoDream, processDataDstarTrk, "Enable processing DstarToD0Pi and Tracks correlation", false);

  void processDataXicTrk(FilteredCollisions const& cols,
                         FilteredFDParticles const& parts,
                         FilteredCharmCand3ProngsXic const&)
  {
    for (const auto& col : cols) {
      eventHisto.fillQA(col);
      auto* partitionTrk1Selected = &partitionTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionTrk1Ka;
      }
      auto sliceTrk1 = partitionTrk1Selected->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);
      auto sliceCharmHad = partitionCharmHadron3ProngXic->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);
      if (fillTableWithCharm.value && sliceCharmHad.size() == 0) {
        continue;
      }
      fillTables<false, DecayChannel::XicToXiPiPi>(col, sliceTrk1, sliceCharmHad);
      if (sliceCharmHad.size() > 0 && sliceTrk1.size() > 0) {
        doSameEvent<false, DecayChannel::XicToXiPiPi, FilteredCharmCand3ProngsXic>(sliceCharmHad, sliceTrk1, parts, col);
      }
    }
    if (mixSetting.doMixEvent) {
      auto* partitionTrk1Selected = &partitionTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionTrk1Ka;
      }
      switch (mixSetting.mixingBinPolicy) {
        case femtodreamcollision::kMult:
          doMixedEvent<false, DecayChannel::XicToXiPiPi, FilteredCollisions>(cols, partitionCharmHadron3ProngXic, *partitionTrk1Selected, parts, colBinningMult);
          break;
        case femtodreamcollision::kMultPercentile:
          doMixedEvent<false, DecayChannel::XicToXiPiPi, FilteredCollisions>(cols, partitionCharmHadron3ProngXic, *partitionTrk1Selected, parts, colBinningMultPercentile);
          break;
        case femtodreamcollision::kMultMultPercentile:
          doMixedEvent<false, DecayChannel::XicToXiPiPi, FilteredCollisions>(cols, partitionCharmHadron3ProngXic, *partitionTrk1Selected, parts, colBinningMultMultPercentile);
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    }
  }
  PROCESS_SWITCH(HfTaskCharmHadronsTrackFemtoDream, processDataXicTrk, "Enable processing XicToXiPiPi and Tracks correlation", false);

  template <DecayChannel Channel>
  void runMcThreeProng(FilteredMcColisions const& cols, FilteredFDMcParts const& parts, aod::FDHfCandTruths const* candTruths = nullptr, aod::FDHfPartTruths const* trkTruths = nullptr)
  {
    for (const auto& col : cols) {
      eventHisto.fillQA(col);
      auto* partitionTrk1Selected = &partitionMcTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionMcTrk1Ka;
      }
      auto sliceMcTrk1 = partitionTrk1Selected->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);
      auto sliceMcCharmHad = partitionMcCharmHadron3Prong->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);
      if ((col.bitmaskTrackOne() & BitMask) != BitMask || (col.bitmaskTrackTwo() & BitMask) != BitMask) {
        continue;
      }
      if (fillTableWithCharm.value && sliceMcCharmHad.size() == 0) {
        continue;
      }
      fillTables<true, Channel>(col, sliceMcTrk1, sliceMcCharmHad, candTruths, trkTruths);
      doSameEvent<true, Channel, FilteredCharmMcCand3Prongs>(sliceMcCharmHad, sliceMcTrk1, parts, col);
    }
    if (mixSetting.doMixEvent) {
      auto* partitionTrk1Selected = &partitionMcTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionMcTrk1Ka;
      }
      switch (mixSetting.mixingBinPolicy) {
        case femtodreamcollision::kMult:
          doMixedEvent<true, Channel, FilteredMcColisions>(cols, partitionMcCharmHadron3Prong, *partitionTrk1Selected, parts, colBinningMult);
          break;
        case femtodreamcollision::kMultPercentile:
          doMixedEvent<true, Channel, FilteredMcColisions>(cols, partitionMcCharmHadron3Prong, *partitionTrk1Selected, parts, colBinningMultPercentile);
          break;
        case femtodreamcollision::kMultMultPercentile:
          doMixedEvent<true, Channel, FilteredMcColisions>(cols, partitionMcCharmHadron3Prong, *partitionTrk1Selected, parts, colBinningMultMultPercentile);
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    }
  }

  void processMcLcTrk(FilteredMcColisions const& cols,
                      FilteredFDMcParts const& parts,
                      o2::aod::FDMCParticles const&,
                      o2::aod::FDExtMCParticles const&,
                      FilteredCharmMcCand3Prongs const&)
  {
    runMcThreeProng<DecayChannel::LcToPKPi>(cols, parts);
  }
  PROCESS_SWITCH(HfTaskCharmHadronsTrackFemtoDream, processMcLcTrk, "Enable processing LcToPKPi and Tracks correlation for Monte Carlo", false);

  void processMcLcTrkWithTruth(FilteredMcColisions const& cols,
                               FilteredFDMcParts const& parts,
                               o2::aod::FDMCParticles const&,
                               o2::aod::FDExtMCParticles const&,
                               FilteredCharmMcCand3Prongs const&,
                               aod::FDHfCandTruths const& candTruths,
                               aod::FDHfPartTruths const& trkTruths)
  {
    runMcThreeProng<DecayChannel::LcToPKPi>(cols, parts, &candTruths, &trkTruths);
  }
  PROCESS_SWITCH(HfTaskCharmHadronsTrackFemtoDream, processMcLcTrkWithTruth, "Enable processing LcToPKPi and Tracks correlation for Monte Carlo, with the tables of the MC truth", false);

  void processMcDsTrk(FilteredMcColisions const& cols,
                      FilteredFDMcParts const& parts,
                      o2::aod::FDMCParticles const&,
                      o2::aod::FDExtMCParticles const&,
                      FilteredCharmMcCand3Prongs const&)
  {
    runMcThreeProng<DecayChannel::DsToKKPi>(cols, parts);
  }
  PROCESS_SWITCH(HfTaskCharmHadronsTrackFemtoDream, processMcDsTrk, "Enable processing DsToKKPi and Tracks correlation for Monte Carlo", false);

  void processMcDplusTrk(FilteredMcColisions const& cols,
                         FilteredFDMcParts const& parts,
                         o2::aod::FDMCParticles const&,
                         o2::aod::FDExtMCParticles const&,
                         FilteredCharmMcCand3Prongs const&)
  {
    for (const auto& col : cols) {
      eventHisto.fillQA(col);
      auto* partitionTrk1Selected = &partitionMcTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionMcTrk1Ka;
      }
      auto sliceMcTrk1 = partitionTrk1Selected->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);
      auto sliceMcCharmHad = partitionMcCharmHadron3Prong->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);
      if ((col.bitmaskTrackOne() & BitMask) != BitMask || (col.bitmaskTrackTwo() & BitMask) != BitMask) {
        continue;
      }
      if (fillTableWithCharm.value && sliceMcCharmHad.size() == 0) {
        continue;
      }
      fillTables<true, DecayChannel::DplusToPiKPi>(col, sliceMcTrk1, sliceMcCharmHad);
      doSameEvent<true, DecayChannel::DplusToPiKPi, FilteredCharmMcCand3Prongs>(sliceMcCharmHad, sliceMcTrk1, parts, col);
    }
    if (mixSetting.doMixEvent) {
      auto* partitionTrk1Selected = &partitionMcTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionMcTrk1Ka;
      }
      switch (mixSetting.mixingBinPolicy) {
        case femtodreamcollision::kMult:
          doMixedEvent<true, DecayChannel::DplusToPiKPi, FilteredMcColisions>(cols, partitionMcCharmHadron3Prong, *partitionTrk1Selected, parts, colBinningMult);
          break;
        case femtodreamcollision::kMultPercentile:
          doMixedEvent<true, DecayChannel::DplusToPiKPi, FilteredMcColisions>(cols, partitionMcCharmHadron3Prong, *partitionTrk1Selected, parts, colBinningMultPercentile);
          break;
        case femtodreamcollision::kMultMultPercentile:
          doMixedEvent<true, DecayChannel::DplusToPiKPi, FilteredMcColisions>(cols, partitionMcCharmHadron3Prong, *partitionTrk1Selected, parts, colBinningMultMultPercentile);
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    }
  }
  PROCESS_SWITCH(HfTaskCharmHadronsTrackFemtoDream, processMcDplusTrk, "Enable processing DplusToPiKPi and Tracks correlation for Monte Carlo", false);

  void processMcD0Trk(FilteredMcColisions const& cols,
                      FilteredFDMcParts const& parts,
                      o2::aod::FDMCParticles const&,
                      o2::aod::FDExtMCParticles const&,
                      FilteredCharmMcCand2Prongs const&)
  {
    for (const auto& col : cols) {
      eventHisto.fillQA(col);
      auto* partitionTrk1Selected = &partitionMcTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionMcTrk1Ka;
      }
      auto sliceMcTrk1 = partitionTrk1Selected->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);
      auto sliceMcCharmHad = partitionMcCharmHadron2Prong->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);
      if ((col.bitmaskTrackOne() & BitMask) != BitMask || (col.bitmaskTrackTwo() & BitMask) != BitMask) {
        continue;
      }
      if (fillTableWithCharm.value && sliceMcCharmHad.size() == 0) {
        continue;
      }
      fillTables<true, DecayChannel::D0ToPiK>(col, sliceMcTrk1, sliceMcCharmHad);
      doSameEvent<true, DecayChannel::D0ToPiK, FilteredCharmMcCand2Prongs>(sliceMcCharmHad, sliceMcTrk1, parts, col);
    }
    if (mixSetting.doMixEvent) {
      auto* partitionTrk1Selected = &partitionMcTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionMcTrk1Ka;
      }
      switch (mixSetting.mixingBinPolicy) {
        case femtodreamcollision::kMult:
          doMixedEvent<true, DecayChannel::D0ToPiK, FilteredMcColisions>(cols, partitionMcCharmHadron2Prong, *partitionTrk1Selected, parts, colBinningMult);
          break;
        case femtodreamcollision::kMultPercentile:
          doMixedEvent<true, DecayChannel::D0ToPiK, FilteredMcColisions>(cols, partitionMcCharmHadron2Prong, *partitionTrk1Selected, parts, colBinningMultPercentile);
          break;
        case femtodreamcollision::kMultMultPercentile:
          doMixedEvent<true, DecayChannel::D0ToPiK, FilteredMcColisions>(cols, partitionMcCharmHadron2Prong, *partitionTrk1Selected, parts, colBinningMultMultPercentile);
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    }
  }
  PROCESS_SWITCH(HfTaskCharmHadronsTrackFemtoDream, processMcD0Trk, "Enable processing D0ToPiK and Tracks correlation for Monte Carlo", false);

  void processMcScTrk(FilteredMcColisions const& cols,
                      FilteredFDMcParts const& parts,
                      o2::aod::FDMCParticles const&,
                      o2::aod::FDExtMCParticles const&,
                      FilteredCharmMcCandScs const&)
  {
    for (const auto& col : cols) {
      eventHisto.fillQA(col);
      auto* partitionTrk1Selected = &partitionMcTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionMcTrk1Ka;
      }
      auto sliceMcTrk1 = partitionTrk1Selected->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);
      auto sliceMcCharmHad = partitionMcCharmHadronSc->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);
      if ((col.bitmaskTrackOne() & BitMask) != BitMask || (col.bitmaskTrackTwo() & BitMask) != BitMask) {
        continue;
      }
      if (fillTableWithCharm.value && sliceMcCharmHad.size() == 0) {
        continue;
      }
      fillTables<true, DecayChannel::ScToLcPi>(col, sliceMcTrk1, sliceMcCharmHad);
      doSameEvent<true, DecayChannel::ScToLcPi, FilteredCharmMcCandScs>(sliceMcCharmHad, sliceMcTrk1, parts, col);
    }
    if (mixSetting.doMixEvent) {
      auto* partitionTrk1Selected = &partitionMcTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionMcTrk1Ka;
      }
      switch (mixSetting.mixingBinPolicy) {
        case femtodreamcollision::kMult:
          doMixedEvent<true, DecayChannel::ScToLcPi, FilteredMcColisions>(cols, partitionMcCharmHadronSc, *partitionTrk1Selected, parts, colBinningMult);
          break;
        case femtodreamcollision::kMultPercentile:
          doMixedEvent<true, DecayChannel::ScToLcPi, FilteredMcColisions>(cols, partitionMcCharmHadronSc, *partitionTrk1Selected, parts, colBinningMultPercentile);
          break;
        case femtodreamcollision::kMultMultPercentile:
          doMixedEvent<true, DecayChannel::ScToLcPi, FilteredMcColisions>(cols, partitionMcCharmHadronSc, *partitionTrk1Selected, parts, colBinningMultMultPercentile);
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    }
  }
  PROCESS_SWITCH(HfTaskCharmHadronsTrackFemtoDream, processMcScTrk, "Enable processing ScToLcPi and Tracks correlation for Monte Carlo", false);

  void processMcDstarTrk(FilteredMcColisions const& cols,
                         FilteredFDMcParts const& parts,
                         o2::aod::FDMCParticles const&,
                         o2::aod::FDExtMCParticles const&,
                         FilteredCharmMcCandDstars const&)
  {
    for (const auto& col : cols) {
      eventHisto.fillQA(col);
      auto* partitionTrk1Selected = &partitionMcTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionMcTrk1Ka;
      }
      auto sliceMcTrk1 = partitionTrk1Selected->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);
      auto sliceMcCharmHad = partitionMcCharmHadronDstar->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);
      if ((col.bitmaskTrackOne() & BitMask) != BitMask || (col.bitmaskTrackTwo() & BitMask) != BitMask) {
        continue;
      }
      if (fillTableWithCharm.value && sliceMcCharmHad.size() == 0) {
        continue;
      }
      fillTables<true, DecayChannel::DstarToD0Pi>(col, sliceMcTrk1, sliceMcCharmHad);
      doSameEvent<true, DecayChannel::DstarToD0Pi, FilteredCharmMcCandDstars>(sliceMcCharmHad, sliceMcTrk1, parts, col);
    }
    if (mixSetting.doMixEvent) {
      auto* partitionTrk1Selected = &partitionMcTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionMcTrk1Ka;
      }
      switch (mixSetting.mixingBinPolicy) {
        case femtodreamcollision::kMult:
          doMixedEvent<true, DecayChannel::DstarToD0Pi, FilteredMcColisions>(cols, partitionMcCharmHadronDstar, *partitionTrk1Selected, parts, colBinningMult);
          break;
        case femtodreamcollision::kMultPercentile:
          doMixedEvent<true, DecayChannel::DstarToD0Pi, FilteredMcColisions>(cols, partitionMcCharmHadronDstar, *partitionTrk1Selected, parts, colBinningMultPercentile);
          break;
        case femtodreamcollision::kMultMultPercentile:
          doMixedEvent<true, DecayChannel::DstarToD0Pi, FilteredMcColisions>(cols, partitionMcCharmHadronDstar, *partitionTrk1Selected, parts, colBinningMultMultPercentile);
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    }
  }
  PROCESS_SWITCH(HfTaskCharmHadronsTrackFemtoDream, processMcDstarTrk, "Enable processing DstarToD0Pi and Tracks correlation for Monte Carlo", false);

  template <DecayChannel Channel, typename CandType>
  void processMcGen(GenCollisions const& cols, CandType const& candidates)
  {
    constexpr int8_t FlagMcGenTrack = 0; // Matches generated tracks tagged in producerCharmHadronsTrackFemtoDream.
    constexpr bool HasTruth = Channel == DecayChannel::LcToPKPi || Channel == DecayChannel::XicToXiPiPi;
    // Whether a track is a decay product of a signal charm hadron in its own collision
    auto isCharmDaughter = [&](auto const& track, auto const& sliceGen) {
      if (track.idCharmHadron() < 0) {
        return false;
      }
      for (auto const& part : sliceGen) {
        if (part.flagMc() != FlagMcGenTrack && part.idCharmHadron() == track.idCharmHadron()) {
          return true;
        }
      }
      return false;
    };
    auto makeGenParticle = [&](auto const& part) {
      const auto particle = part.fdMCParticle();
      HfGenParticle genParticle{particle.pt(), particle.eta(), particle.phi(), particle.pdgMCTruth(), part.originMcGen()};
      if constexpr (HasTruth) {
        genParticle.idAncestor = part.idAncestor();
        genParticle.idParton = part.idParton();
      }
      return genParticle;
    };
    auto getTracks = [&](auto const& sliceGen) {
      std::vector<HfGenParticle> tracks;
      for (auto const& part : sliceGen) {
        if (part.flagMc() != FlagMcGenTrack) {
          continue;
        }
        const auto track = makeGenParticle(part);
        if (track.pt() <= trackSel.ptTrack1Min || track.pt() >= trackSel.ptTrack1Max || track.eta() <= trackSel.etaTrack1Min || track.eta() >= trackSel.etaTrack1Max) {
          continue;
        }
        if constexpr (HasTruth) {
          if (isCharmDaughter(part, sliceGen)) {
            continue;
          }
        }
        tracks.push_back(track);
      }
      return tracks;
    };
    auto getCharmHadrons = [&](auto const& sliceGen) {
      std::vector<HfGenParticle> charmHadrons;
      for (auto const& part : sliceGen) {
        if (part.flagMc() == FlagMcGenTrack) {
          continue;
        }
        if constexpr (HasTruth) {
          if (part.absEtaMaxDau() > genCfg.genCharmDauAbsEtaMax || part.ptMinDau() < genCfg.genCharmDauPtMin) {
            continue;
          }
        }
        const auto charmHadron = makeGenParticle(part);
        if (charmHadron.pt() < charmSel.charmHadMinPt || charmHadron.pt() > charmSel.charmHadMaxPt || std::abs(RecoDecayPtEtaPhi::y(charmHadron.pt(), charmHadron.eta(), massTwo)) > genCfg.genCharmAbsYMax) {
          continue;
        }
        charmHadrons.push_back(charmHadron);
      }
      return charmHadrons;
    };
    auto fillPairs = [&](std::vector<HfGenParticle> const& tracks, std::vector<HfGenParticle> const& charmHadrons, bool isSameEvent, [[maybe_unused]] int multiplicity) {
      for (auto const& track : tracks) {
        for (auto const& charmHadron : charmHadrons) {
          float kstar = FemtoDreamMath::getkstar(track, massOne, charmHadron, massTwo);
          if (kstar > pairQASetting.highkstarCut) {
            continue;
          }
          int pairSign = (track.pdgCode > 0) == (charmHadron.pdgCode > 0) ? LikeSignPair : UnLikeSignPair;
          auto fillPair = [&](auto const& histName) {
            if constexpr (HasTruth) {
              registryCharmHadronQa.fill(histName, kstar, charmHadron.pt(), track.pt(), charmHadron.origin, pairSign, multiplicity);
            } else {
              registryCharmHadronQa.fill(histName, kstar, charmHadron.pt(), track.pt(), charmHadron.origin, pairSign);
            }
          };
          if (isSameEvent) {
            fillPair(HIST("Gen/hSE"));
            registryCharmHadronQa.fill(HIST("Gen/hSEPairs"), kstar);
            if constexpr (HasTruth) {
              if (track.idAncestor == charmHadron.idAncestor) {
                fillPair(HIST("Gen/hSESameDecay"));
              }
              if (track.idParton >= 0 && track.idParton == charmHadron.idParton) {
                fillPair(HIST("Gen/hSESameParton"));
              }
            }
          } else {
            fillPair(HIST("Gen/hME"));
            registryCharmHadronQa.fill(HIST("Gen/hMEPairs"), kstar);
          }
        }
      }
    };

    // Last collisions with an accepted charm hadron in each multiplicity class, kept across data frames
    static std::map<int, std::deque<HfGenParticles>> pools;
    // Generated collisions provide multiplicity, not a reconstructed percentile.
    ColumnBinningPolicy<aod::mult::MultMCNParticlesEta08> colBinningGenMult{{mixingBinMult}, true};
    std::vector<int64_t> trackCollIds;
    std::vector<int64_t> charmCollIds;
    for (auto const& col : cols) {
      const int multiplicity = col.multMCNParticlesEta08();
      if (multiplicity < eventSel.multMin || multiplicity > eventSel.multMax) {
        continue;
      }
      auto sliceGen = candidates.sliceByCached(aod::femtodreamMCcollision::multMCgenPartEta08, static_cast<int>(col.globalIndex()), cache);
      bool hasTrack = false;
      bool hasCharm = false;
      for (auto const& part : sliceGen) {
        if (part.flagMc() == FlagMcGenTrack) {
          hasTrack = true;
        } else {
          hasCharm = true;
        }
      }
      if (hasTrack) {
        trackCollIds.push_back(col.globalIndex());
      }
      if (!hasCharm) {
        continue;
      }
      charmCollIds.push_back(col.globalIndex());

      HfGenParticles particles{getTracks(sliceGen), getCharmHadrons(sliceGen)};
      if (particles.charmHadrons.empty()) {
        continue;
      }
      for (auto const& charmHadron : particles.charmHadrons) {
        registryCharmHadronQa.fill(HIST("Gen/hPtCharm"), charmHadron.pt(), charmHadron.origin);
      }
      fillPairs(particles.tracks, particles.charmHadrons, true, multiplicity);

      const int multClass = colBinningGenMult.getBin({multiplicity});
      if (mixSetting.doMixEvent && genCfg.genPoolWithCharm && multClass >= 0) {
        auto& pool = pools[multClass];
        for (auto const& mixed : pool) {
          fillPairs(mixed.tracks, particles.charmHadrons, false, multiplicity);
          fillPairs(particles.tracks, mixed.charmHadrons, false, multiplicity);
        }
        pool.push_back(std::move(particles));
        if (static_cast<int>(pool.size()) > mixSetting.mixingDepth) {
          pool.pop_front();
        }
      }
    }

    if (mixSetting.doMixEvent && !genCfg.genPoolWithCharm) {
      ColumnBinningPolicy<aod::mccollision::PosZ, aod::mult::MultMCNParticlesEta08> colBinningGen{{mixingBinVztx, mixingBinMult}, true};
      soa::Filtered<GenCollisions> trackCollisions{{cols.asArrowTable()}, trackCollIds};
      soa::Filtered<GenCollisions> charmCollisions{{cols.asArrowTable()}, charmCollIds};
      constexpr int InvalidMixingBin = -1;
      for (auto const& [collision1, collision2] : combinations(soa::CombinationsBlockFullIndexPolicy(colBinningGen, mixSetting.mixingDepth, InvalidMixingBin, trackCollisions, charmCollisions))) {
        if (collision1.globalIndex() == collision2.globalIndex()) {
          continue;
        }
        auto sliceGenTrk1 = candidates.sliceByCached(aod::femtodreamMCcollision::multMCgenPartEta08, static_cast<int>(collision1.globalIndex()), cache);
        auto sliceGenCharmHad = candidates.sliceByCached(aod::femtodreamMCcollision::multMCgenPartEta08, static_cast<int>(collision2.globalIndex()), cache);
        const auto charmHadrons = getCharmHadrons(sliceGenCharmHad);
        if (!charmHadrons.empty()) {
          fillPairs(getTracks(sliceGenTrk1), charmHadrons, false, collision2.multMCNParticlesEta08());
        }
      }
    }

    auto hSE = registryCharmHadronQa.get<TH1>(HIST("Gen/hSEPairs"));
    auto hME = registryCharmHadronQa.get<TH1>(HIST("Gen/hMEPairs"));
    auto hCF = registryCharmHadronQa.get<TH1>(HIST("Gen/hRawCF"));
    hCF->Divide(hSE.get(), hME.get());
  }

  void processMcDstarTrkGen(GenCollisions const& cols, CharmGenCandidates const& candidates, aod::FDMCParticles const&)
  {
    processMcGen<DecayChannel::DstarToD0Pi>(cols, candidates);
  }
  PROCESS_SWITCH(HfTaskCharmHadronsTrackFemtoDream, processMcDstarTrkGen, "Add generated Dstar-proton SE/ME histograms to MC reconstruction processing", false);

  void processMcDplusTrkGen(GenCollisions const& cols, CharmGenCandidates const& candidates, aod::FDMCParticles const&)
  {
    processMcGen<DecayChannel::DplusToPiKPi>(cols, candidates);
  }
  PROCESS_SWITCH(HfTaskCharmHadronsTrackFemtoDream, processMcDplusTrkGen, "Add generated Dplus-proton SE/ME histograms to MC reconstruction processing", false);

  void processMcDsTrkGen(GenCollisions const& cols, CharmGenCandidates const& candidates, aod::FDMCParticles const&)
  {
    processMcGen<DecayChannel::DsToKKPi>(cols, candidates);
  }
  PROCESS_SWITCH(HfTaskCharmHadronsTrackFemtoDream, processMcDsTrkGen, "Add generated Ds-track SE/ME histograms to MC reconstruction processing", false);

  void processMcLcTrkGen(GenCollisions const& cols, CharmGenCandidatesTruth const& candidates, aod::FDMCParticles const&)
  {
    processMcGen<DecayChannel::LcToPKPi>(cols, candidates);
  }
  PROCESS_SWITCH(HfTaskCharmHadronsTrackFemtoDream, processMcLcTrkGen, "Add generated Lc-track SE/ME histograms to MC reconstruction processing", false);

  void processMcXicTrk(FilteredMcColisions const& cols,
                       FilteredFDMcParts const& parts,
                       o2::aod::FDMCParticles const&,
                       o2::aod::FDExtMCParticles const&,
                       FilteredCharmMcCand3ProngsXic const&,
                       aod::FDHfCandTruths const& candTruths,
                       aod::FDHfPartTruths const& trkTruths)
  {
    for (const auto& col : cols) {
      eventHisto.fillQA(col);
      auto* partitionTrk1Selected = &partitionMcTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionMcTrk1Ka;
      }
      auto sliceMcTrk1 = partitionTrk1Selected->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);
      auto sliceMcCharmHad = partitionMcCharmHadron3ProngXic->sliceByCached(aod::femtodreamparticle::fdCollisionId, col.globalIndex(), cache);
      if ((col.bitmaskTrackOne() & BitMask) != BitMask || (col.bitmaskTrackTwo() & BitMask) != BitMask) {
        continue;
      }
      if (fillTableWithCharm.value && sliceMcCharmHad.size() == 0) {
        continue;
      }
      fillTables<true, DecayChannel::XicToXiPiPi>(col, sliceMcTrk1, sliceMcCharmHad, &candTruths, &trkTruths);
      doSameEvent<true, DecayChannel::XicToXiPiPi, FilteredCharmMcCand3ProngsXic>(sliceMcCharmHad, sliceMcTrk1, parts, col);
    }
    if (mixSetting.doMixEvent) {
      auto* partitionTrk1Selected = &partitionMcTrk1;
      if (trackSel.pdgCodeTrack1.value == kKPlus) {
        partitionTrk1Selected = &partitionMcTrk1Ka;
      }
      switch (mixSetting.mixingBinPolicy) {
        case femtodreamcollision::kMult:
          doMixedEvent<true, DecayChannel::XicToXiPiPi, FilteredMcColisions>(cols, partitionMcCharmHadron3ProngXic, *partitionTrk1Selected, parts, colBinningMult);
          break;
        case femtodreamcollision::kMultPercentile:
          doMixedEvent<true, DecayChannel::XicToXiPiPi, FilteredMcColisions>(cols, partitionMcCharmHadron3ProngXic, *partitionTrk1Selected, parts, colBinningMultPercentile);
          break;
        case femtodreamcollision::kMultMultPercentile:
          doMixedEvent<true, DecayChannel::XicToXiPiPi, FilteredMcColisions>(cols, partitionMcCharmHadron3ProngXic, *partitionTrk1Selected, parts, colBinningMultMultPercentile);
          break;
        default:
          LOG(fatal) << "Invalid binning policiy specifed. Breaking...";
      }
    }
  }
  PROCESS_SWITCH(HfTaskCharmHadronsTrackFemtoDream, processMcXicTrk, "Enable processing XicToXiPiPi and Tracks correlation for Monte Carlo", false);

  void processMcXicTrkGen(GenCollisions const& cols, CharmGenCandidatesTruth const& candidates, aod::FDMCParticles const&)
  {
    processMcGen<DecayChannel::XicToXiPiPi>(cols, candidates);
  }
  PROCESS_SWITCH(HfTaskCharmHadronsTrackFemtoDream, processMcXicTrkGen, "Add generated Xic-track SE/ME histograms to MC reconstruction processing", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<HfTaskCharmHadronsTrackFemtoDream>(cfgc)};
}
