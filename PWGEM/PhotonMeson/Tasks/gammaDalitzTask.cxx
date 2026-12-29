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

/// \file gammaDalitzTask.cxx
/// \brief Analysis task for Pi0-Dalitz and dir-Gamma Analysis
/// \author Joshua Koenig, joshua.konig@cern.ch

#include "PWGEM/Dilepton/Utils/EventMixingHandler.h"
#include "PWGEM/PhotonMeson/Core/DalitzEECut.h"
#include "PWGEM/PhotonMeson/Core/EMPhotonEventCut.h"
#include "PWGEM/PhotonMeson/Core/V0PhotonCut.h"
#include "PWGEM/PhotonMeson/DataModel/EventTables.h"
#include "PWGEM/PhotonMeson/DataModel/gammaTables.h"
#include "PWGEM/PhotonMeson/Utils/EMPhoton.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/PhysicsConstants.h>
#include <DataFormatsParameters/GRPMagField.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>
#include <TH2.h>
#include <TH3.h>
#include <TMCProcess.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <tuple>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::soa;

/// Builds PCM-inclusive photon spectra and pi0/eta -> e+e-gamma candidates versus the real photon pT.
/// Enable processNM + processGamma for data or processNMMC + processGammaMC for MC, and disable processDummy.
/// MC modes also fill the reconstructed spectra; enabling a data mode together with its MC counterpart is forbidden.
struct GammaDalitzTask {
  using Collisions = Join<aod::PMEvents, aod::EMEventsAlias, aod::EMEventsCent_000>;
  using Photons = Join<aod::V0PhotonsKF, aod::V0KFEMEventIds>;
  using Electrons = Join<aod::EMPrimaryElectronsFromDalitz, aod::EMPrimaryElectronDaEMEventIds>;
  using MCCollisions = Join<aod::PMEvents, aod::EMEventsAlias, aod::EMEventsCent_000, aod::EMMCEventLabels>;
  using MCEventsDalitz = Join<aod::EMMCEvents, aod::BinnedGenDalitzPhotons>;
  using MCEventsGamma = Join<aod::EMMCEvents, aod::BinnedGenPts>;
  using MCLegs = Join<aod::V0Legs, aod::V0LegMCLabels>;
  using MCElectrons = Join<aod::EMPrimaryElectronsFromDalitz, aod::EMPrimaryElectronDaEMEventIds, aod::EMPrimaryElectronMCLabels>;

  Configurable<float> maxY{"maxY", 0.8f, "maximum absolute meson rapidity"};
  struct : ConfigurableGroup {
    std::string prefix = "eventcut_group";
    Configurable<float> maxZvtx{"maxZvtx", 10.f, "maximum absolute collision vertex z"};
    Configurable<bool> applyCentrality{"applyCentrality", false, "select collisions by centrality"};
    Configurable<int> centralityEstimator{"centralityEstimator", 0, "centrality estimator: 0 FT0M, 1 FT0A, 2 FT0C"};
    Configurable<float> minCentrality{"minCentrality", 0.f, "minimum centrality percentile (inclusive)"};
    Configurable<float> maxCentrality{"maxCentrality", 100.f, "maximum centrality percentile (exclusive)"};
    Configurable<bool> requireSel8{"requireSel8", true, "require sel8"};
    Configurable<bool> requireFT0AND{"requireFT0AND", true, "require FT0AND"};
  } eventcuts;
  Configurable<bool> doLikeSign{"doLikeSign", true, "fill like-sign background"};
  struct : ConfigurableGroup {
    std::string prefix = "mixing_group";
    Configurable<bool> enabled{"enabled", true, "fill mixed-event background"};
    Configurable<int> depth{"depth", 10, "maximum number of previous events per mixing bin"};
    Configurable<uint64_t> minBCDifference{"minBCDifference", 594, "minimum bunch-crossing separation between mixed events"};
    Configurable<std::vector<float>> vertexBins{"vertexBins", {-10.f, -8.f, -6.f, -4.f, -2.f, 0.f, 2.f, 4.f, 6.f, 8.f, 10.f}, "mixing vertex z bin edges"};
    Configurable<std::vector<float>> centralityBins{"centralityBins", {0.f, 5.f, 10.f, 20.f, 30.f, 40.f, 50.f, 60.f, 70.f, 80.f, 90.f, 100.f}, "mixing centrality bin edges"};
  } mixing;
  Configurable<float> bzOverride{"bzOverride", -999.f, "magnetic field in kG, -999 uses CCDB"};
  Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "CCDB URL"};
  struct : ConfigurableGroup {
    std::string prefix = "pcmcut_group";
    Configurable<float> maxPhotonEta{"maxPhotonEta", 0.8f, "maximum absolute photon pseudorapidity"};
    Configurable<float> producerPhotonEta{"producerPhotonEta", 0.8f, "cfg_max_eta_gamma used when producing BinnedGenDalitzPhotons"};
    Configurable<float> minPhotonPt{"minPhotonPt", 0.1f, "minimum PCM photon pT"};
    Configurable<float> minRadius{"minRadius", 4.f, "minimum conversion radius"};
    Configurable<float> maxRadius{"maxRadius", 90.f, "maximum conversion radius"};
    Configurable<float> minCosPA{"minCosPA", 0.999f, "minimum PCM pointing angle cosine"};
    Configurable<float> maxPCA{"maxPCA", 1.5f, "maximum PCM leg distance"};
    Configurable<float> maxQt{"maxQt", 0.01f, "maximum Armenteros qT"};
    Configurable<float> maxAlpha{"maxAlpha", 0.95f, "maximum Armenteros alpha"};
    Configurable<int> minPcmRows{"minPcmRows", 40, "minimum PCM leg TPC crossed rows"};
    Configurable<float> maxPcmTPCChi2{"maxPcmTPCChi2", 4.f, "maximum PCM leg TPC chi2 per cluster"};
    Configurable<float> minPcmTPCNsigma{"minPcmTPCNsigma", -3.f, "minimum PCM leg electron TPC n-sigma"};
    Configurable<float> maxPcmTPCNsigma{"maxPcmTPCNsigma", 3.f, "maximum PCM leg electron TPC n-sigma"};
    Configurable<bool> rejectPcmITSib{"rejectPcmITSib", true, "reject conversions on the ITS inner barrel"};
  } pcmcuts;
  struct : ConfigurableGroup {
    std::string prefix = "dileptoncut_group";
    Configurable<float> minElectronPt{"minElectronPt", 0.1f, "minimum electron pT"};
    Configurable<float> maxElectronEta{"maxElectronEta", 0.8f, "maximum electron absolute eta"};
    Configurable<float> maxMee{"maxMee", 0.6f, "maximum dielectron mass"};
    Configurable<bool> applyPhiV{"applyPhiV", true, "apply phiV conversion rejection"};
    Configurable<float> phiVSlope{"phiVSlope", 0.0185f, "mass versus phiV slope"};
    Configurable<float> phiVIntercept{"phiVIntercept", -0.028f, "mass versus phiV intercept"};
    Configurable<int> minElectronRows{"minElectronRows", 70, "minimum electron TPC crossed rows"};
    Configurable<int> minElectronITS{"minElectronITS", 5, "minimum electron ITS clusters"};
    Configurable<bool> requireElectronITSib1st{"requireElectronITSib1st", true, "require a hit in the first ITS layer"};
    Configurable<float> maxElectronTPCChi2{"maxElectronTPCChi2", 4.f, "maximum electron TPC chi2 per cluster"};
    Configurable<int> electronPIDScheme{"electronPIDScheme", static_cast<int>(DalitzEECut::PIDSchemes::kTOFif), "electron PID scheme: 0 TOF-if, 1 TPC only"};
    Configurable<float> minElectronTPCNsigma{"minElectronTPCNsigma", -2.f, "minimum electron TPC n-sigma"};
    Configurable<float> maxElectronTPCNsigma{"maxElectronTPCNsigma", 3.f, "maximum electron TPC n-sigma"};
    Configurable<float> minPionTPCNsigma{"minPionTPCNsigma", -2.f, "minimum pion TPC n-sigma exclusion"};
    Configurable<float> maxPionTPCNsigma{"maxPionTPCNsigma", 2.f, "maximum pion TPC n-sigma exclusion"};
    Configurable<float> minKaonTPCNsigma{"minKaonTPCNsigma", -2.5f, "minimum kaon TPC n-sigma exclusion"};
    Configurable<float> maxKaonTPCNsigma{"maxKaonTPCNsigma", 2.5f, "maximum kaon TPC n-sigma exclusion"};
    Configurable<float> minProtonTPCNsigma{"minProtonTPCNsigma", -2.5f, "minimum proton TPC n-sigma exclusion"};
    Configurable<float> maxProtonTPCNsigma{"maxProtonTPCNsigma", 2.5f, "maximum proton TPC n-sigma exclusion"};
    Configurable<float> minElectronTOFNsigma{"minElectronTOFNsigma", -3.f, "minimum electron TOF n-sigma"};
    Configurable<float> maxElectronTOFNsigma{"maxElectronTOFNsigma", 3.f, "maximum electron TOF n-sigma"};
    Configurable<float> maxElectronDca{"maxElectronDca", 0.05f, "maximum electron DCA xy and z"};
    Configurable<float> maxElectronDcaSigma{"maxElectronDcaSigma", 1.5f, "maximum electron DCA 3D significance"};
  } dileptoncuts;
  ConfigurableAxis axisPt{"axisPt", {VARIABLE_WIDTH, 0.f, 0.5f, 1.f, 1.5f, 2.f, 2.5f, 3.f, 4.f, 5.f, 6.f, 8.f, 10.f, 20.f}, "pT bins"};
  ConfigurableAxis axisMass{"axisMass", {400, 0.f, 0.8f}, "meson mass bins"};

  EMPhotonEventCut eventCut;
  V0PhotonCut pcmCut;
  DalitzEECut electronCut;
  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  int runNumber = -1;
  float bz = 0.f;
  HistogramRegistry registry{"output", {}, OutputObjHandlingPolicy::AnalysisObject, false, false};
  Preslice<Photons> photonsPerCollision = aod::v0photonkf::pmeventId;
  Preslice<Electrons> electronsPerCollision = aod::emprimaryelectronda::pmeventId;
  Preslice<MCElectrons> mcElectronsPerCollision = aod::emprimaryelectronda::pmeventId;
  std::unique_ptr<TH2D> genGammaBinning;
  std::unique_ptr<TH3D> genDalitzBinning;
  using MixingBin = std::tuple<int, int, int>;
  using MixingObject = aod::pwgem::photonmeson::utils::EMPhoton;
  using MixingPool = aod::pwgem::dilepton::utils::EventMixingHandler<MixingBin, uint64_t, MixingObject>;
  struct MixingEvent {
    uint64_t globalBC;
    uint64_t frame;
    int mcEventId;
  };
  MixingPool photonPool;
  MixingPool dielectronPool;
  std::map<uint64_t, MixingEvent> mixingEvents;
  uint64_t mixingEventId = 0;
  uint64_t mixingFrame = 0;

  void init(InitContext&)
  {
    auto validBins = [](std::vector<float> const& edges) {
      return edges.size() >= 2 && std::all_of(edges.begin(), edges.end(), [](float edge) { return std::isfinite(edge); }) &&
             std::adjacent_find(edges.begin(), edges.end(), [](float first, float second) { return first >= second; }) == edges.end();
    };
    if (mixing.enabled && (mixing.depth <= 0 || !validBins(mixing.vertexBins.value) || !validBins(mixing.centralityBins.value))) {
      LOGF(fatal, "Invalid event mixing depth or bin edges");
    }
    if (mixing.enabled) {
      photonPool.SetNdepth(mixing.depth);
      dielectronPool.SetNdepth(mixing.depth);
    }
    if (eventcuts.centralityEstimator < 0 || eventcuts.centralityEstimator > 2 || eventcuts.minCentrality < 0.f || eventcuts.maxCentrality > 100.f || eventcuts.minCentrality >= eventcuts.maxCentrality) {
      LOGF(fatal, "Invalid centrality estimator or interval");
    }
    if (doprocessDummy && (doprocessNM || doprocessNMMC || doprocessGamma || doprocessGammaMC)) {
      LOGF(fatal, "Disable processDummy when enabling an analysis process");
    }
    if ((doprocessNM && doprocessNMMC) || (doprocessGamma && doprocessGammaMC)) {
      LOGF(fatal, "Enable only one of processNM/processNMMC and one of processGamma/processGammaMC");
    }
    // A binned generated distribution cannot be cut at an interior point of a rapidity bin.
    if ((doprocessNMMC || doprocessGammaMC) && std::abs(maxY - 0.8f) > 1.e-5f && std::abs(maxY - 0.9f) > 1.e-5f) {
      LOGF(fatal, "MC maxY must match a generated |y| bin edge (0.8 or 0.9)");
    }
    // producerPhotonEta must be set to the production setting; it is not stored in the table.
    if (doprocessNMMC && std::abs(pcmcuts.maxPhotonEta - pcmcuts.producerPhotonEta) > 1.e-5f) {
      LOGF(fatal, "maxPhotonEta must match the producer cfg_max_eta_gamma");
    }
    if (doprocessGammaMC && std::abs(pcmcuts.maxPhotonEta - 0.8f) > 1.e-5f && std::abs(pcmcuts.maxPhotonEta - 0.9f) > 1.e-5f) {
      LOGF(fatal, "MC maxPhotonEta must match a generated |y| bin edge (0.8 or 0.9)");
    }
    if (dileptoncuts.applyPhiV && std::abs(dileptoncuts.phiVSlope) < 1.e-10f) {
      LOGF(fatal, "phiVSlope must be nonzero when the phiV cut is enabled");
    }
    eventCut = EMPhotonEventCut("eventCut", "eventCut");
    eventCut.SetRequireSel8(eventcuts.requireSel8);
    eventCut.SetRequireFT0AND(eventcuts.requireFT0AND);
    eventCut.SetZvtxRange(-eventcuts.maxZvtx, eventcuts.maxZvtx);
    pcmCut = V0PhotonCut("pcmCut", "pcmCut");
    pcmCut.SetV0PtRange(pcmcuts.minPhotonPt, 1.e10f);
    pcmCut.SetV0EtaRange(-pcmcuts.maxPhotonEta, pcmcuts.maxPhotonEta);
    pcmCut.SetMinCosPA(pcmcuts.minCosPA);
    pcmCut.SetMaxPCA(pcmcuts.maxPCA);
    pcmCut.SetMaxChi2KF(1.e10f);
    pcmCut.SetRxyRange(pcmcuts.minRadius, pcmcuts.maxRadius, -1.f, -1.f);
    pcmCut.SetAPRange(pcmcuts.maxAlpha, pcmcuts.maxQt);
    pcmCut.RejectITSib(pcmcuts.rejectPcmITSib);
    pcmCut.SetMinNClustersTPC(0);
    pcmCut.SetMinNCrossedRowsTPC(pcmcuts.minPcmRows);
    pcmCut.SetMinNCrossedRowsOverFindableClustersTPC(0.8f);
    pcmCut.SetMaxFracSharedClustersTPC(999.f);
    pcmCut.SetChi2PerClusterTPC(0.f, pcmcuts.maxPcmTPCChi2);
    pcmCut.SetTPCNsigmaElRange(pcmcuts.minPcmTPCNsigma, pcmcuts.maxPcmTPCNsigma);
    pcmCut.SetChi2PerClusterITS(-1.e10f, 36.f);
    pcmCut.SetNClustersITS(0, 7);
    pcmCut.SetMeanClusterSizeITSob(0.f, 16.f);
    electronCut = DalitzEECut("electronCut", "electronCut");
    electronCut.SetMeeRange(0.f, dileptoncuts.maxMee);
    electronCut.SetMaxPhivPairMeeDep([this](float mass) { return (mass - dileptoncuts.phiVIntercept) / dileptoncuts.phiVSlope; });
    electronCut.ApplyPhiV(dileptoncuts.applyPhiV);
    electronCut.RequireITSib1st(dileptoncuts.requireElectronITSib1st);
    electronCut.SetTrackPtRange(dileptoncuts.minElectronPt, 1.e10f);
    electronCut.SetTrackEtaRange(-dileptoncuts.maxElectronEta, dileptoncuts.maxElectronEta);
    electronCut.SetMinNClustersTPC(0);
    electronCut.SetMinNCrossedRowsTPC(dileptoncuts.minElectronRows);
    electronCut.SetMinNCrossedRowsOverFindableClustersTPC(0.8f);
    electronCut.SetMaxFracSharedClustersTPC(999.f);
    electronCut.SetChi2PerClusterTPC(0.f, dileptoncuts.maxElectronTPCChi2);
    electronCut.SetChi2PerClusterITS(0.f, 36.f);
    electronCut.SetNClustersITS(dileptoncuts.minElectronITS, 7);
    electronCut.SetMaxDcaXY(dileptoncuts.maxElectronDca);
    electronCut.SetMaxDcaZ(dileptoncuts.maxElectronDca);
    electronCut.SetTrackDca3DRange(0.f, dileptoncuts.maxElectronDcaSigma);
    electronCut.SetPIDScheme(dileptoncuts.electronPIDScheme);
    electronCut.SetTPCNsigmaElRange(dileptoncuts.minElectronTPCNsigma, dileptoncuts.maxElectronTPCNsigma);
    electronCut.SetTPCNsigmaPiRange(dileptoncuts.minPionTPCNsigma, dileptoncuts.maxPionTPCNsigma);
    electronCut.SetTPCNsigmaKaRange(dileptoncuts.minKaonTPCNsigma, dileptoncuts.maxKaonTPCNsigma);
    electronCut.SetTPCNsigmaPrRange(dileptoncuts.minProtonTPCNsigma, dileptoncuts.maxProtonTPCNsigma);
    electronCut.SetTOFNsigmaElRange(dileptoncuts.minElectronTOFNsigma, dileptoncuts.maxElectronTOFNsigma);
    ccdb->setURL(ccdbUrl);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setFatalWhenNull(false);
    const AxisSpec pt{axisPt, "p_{T} (GeV/c)"};
    const AxisSpec mass{axisMass, "m_{ee#gamma} (GeV/c^{2})"};
    registry.add("NM/Unlike", "unlike sign;m_{ee#gamma};p_{T,ee#gamma};p_{T,#gamma}", HistType::kTH3D, {mass, pt, pt});
    registry.add("NM/Mixed", "mixed-event unlike sign;m_{ee#gamma};p_{T,ee#gamma};p_{T,#gamma}", HistType::kTH3D, {mass, pt, pt});
    registry.add("NM/LikePP", "positive like sign;m_{ee#gamma};p_{T,ee#gamma};p_{T,#gamma}", HistType::kTH3D, {mass, pt, pt});
    registry.add("NM/LikeMM", "negative like sign;m_{ee#gamma};p_{T,ee#gamma};p_{T,#gamma}", HistType::kTH3D, {mass, pt, pt});
    registry.add("Gamma/Reco", "inclusive PCM photons;p_{T,#gamma};counts", HistType::kTH1D, {pt});
    registry.add("NM/SelectedEvents", "selected reconstructed collisions;event;counts", HistType::kTH1D, {{1, 0., 1.}});
    registry.add("Gamma/SelectedEvents", "selected reconstructed collisions;event;counts", HistType::kTH1D, {{1, 0., 1.}});
    registry.add("NM/AssociatedEvents", "selected reconstructed collisions with MC event;event;counts", HistType::kTH1D, {{1, 0., 1.}});
    registry.add("Gamma/AssociatedEvents", "selected reconstructed collisions with MC event;event;counts", HistType::kTH1D, {{1, 0., 1.}});
    // These temporary histograms decode the producer's ROOT global-bin indices, including flow bins.
    const auto ptBins = aod::emmcbinnedgen::generatedPtBins();
    const auto yBins = aod::emmcbinnedgen::generatedAbsYBins();
    const AxisSpec genPt{ptBins, "generated p_{T} (GeV/c)"};
    const AxisSpec genY{yBins, "generated |y|"};
    genGammaBinning = std::make_unique<TH2D>("genGammaBinning", "", ptBins.size() - 1, ptBins.data(), yBins.size() - 1, yBins.data());
    genDalitzBinning = std::make_unique<TH3D>("genDalitzBinning", "", ptBins.size() - 1, ptBins.data(), ptBins.size() - 1, ptBins.data(), yBins.size() - 1, yBins.data());
    registry.add("NM/Pi0/Generated", "generated pi0 Dalitz;meson p_{T};photon p_{T};|y_{meson}|", HistType::kTH3D, {genPt, genPt, genY}, true);
    registry.add("NM/Eta/Generated", "generated eta Dalitz;meson p_{T};photon p_{T};|y_{meson}|", HistType::kTH3D, {genPt, genPt, genY}, true);
    registry.add("NM/Pi0/Candidates", "true pi0 candidates;m_{ee#gamma};reco meson p_{T};reco photon p_{T}", HistType::kTH3D, {mass, pt, pt});
    registry.add("NM/Eta/Candidates", "true eta candidates;m_{ee#gamma};reco meson p_{T};reco photon p_{T}", HistType::kTH3D, {mass, pt, pt});
    registry.add("NM/Pi0/Response", "first candidate per true pi0 per collision;gen meson p_{T};gen photon p_{T};reco meson p_{T};reco photon p_{T};reco mass", HistType::kTHnSparseD, {genPt, genPt, pt, pt, mass});
    registry.add("NM/Eta/Response", "first candidate per true eta per collision;gen meson p_{T};gen photon p_{T};reco meson p_{T};reco photon p_{T};reco mass", HistType::kTHnSparseD, {genPt, genPt, pt, pt, mass});
    registry.add("Gamma/Generated", "generated primary photons;p_{T};|y|", HistType::kTH2D, {genPt, genY}, true);
    registry.add("Gamma/TruthClass", "PCM truth;reco p_{T};class", HistType::kTH2D, {pt, {10, -0.5, 9.5, "class"}});
    const std::array<const char*, 10> truthClassLabels{"primary", "weak", "material", "K0S", "Lambda", "other non-photon", "combinatorial", "missing", "unknown ancestry", "genuine unknown origin"};
    auto truthClassAxis = registry.get<TH2>(HIST("Gamma/TruthClass"))->GetYaxis();
    for (size_t index = 0; index < truthClassLabels.size(); ++index) {
      truthClassAxis->SetBinLabel(index + 1, truthClassLabels[index]);
    }
    registry.add("Gamma/Response", "first candidate per primary photon per collision;gen p_{T};reco p_{T}", HistType::kTH2D, {genPt, pt});
    registry.add("Gamma/MatchedCandidates", "primary matched PCM candidates;gen p_{T};reco p_{T}", HistType::kTH2D, {genPt, pt});
  }

  /// Use one event selection for the inclusive-photon and meson channels.
  template <typename TCollision>
  bool selectedEvent(TCollision const& collision) const
  {
    if (!eventCut.IsSelected(collision)) {
      return false;
    }
    if (!eventcuts.applyCentrality.value) {
      return true;
    }
    const std::array<float, 3> centralities{collision.centFT0M(), collision.centFT0A(), collision.centFT0C()};
    const auto centrality = centralities[eventcuts.centralityEstimator.value];
    return centrality >= eventcuts.minCentrality.value && centrality < eventcuts.maxCentrality.value;
  }

  template <typename TCollision>
  void initField(TCollision const& collision)
  {
    if (runNumber == collision.runNumber()) {
      return;
    }
    runNumber = collision.runNumber();
    if (bzOverride > -990.f) {
      bz = bzOverride;
    } else {
      auto* field = ccdb->getForRun<o2::parameters::GRPMagField>("GLO/Config/GRPMagField", runNumber);
      if (!field) {
        LOGF(fatal, "Could not retrieve magnetic field for run %d", runNumber);
      }
      bz = field->getNominalL3Field();
    }
    pcmCut.SetD_Bz(bz);
  }

  /// Apply the same track and pair cuts to unlike- and like-sign pairs, excluding shared PCM legs.
  template <typename TLegs, typename TPhoton, typename TTrack1, typename TTrack2>
  bool selectedPair(TPhoton const& photon, TTrack1 const& first, TTrack2 const& second, ROOT::Math::PtEtaPhiMVector& meson)
  {
    auto positiveLeg = photon.template posTrack_as<TLegs>();
    auto negativeLeg = photon.template negTrack_as<TLegs>();
    if (first.trackId() == second.trackId() || first.trackId() == positiveLeg.trackId() || first.trackId() == negativeLeg.trackId() || second.trackId() == positiveLeg.trackId() || second.trackId() == negativeLeg.trackId() || !electronCut.IsSelected(first, second, bz)) {
      return false;
    }
    ROOT::Math::PtEtaPhiMVector gamma(photon.pt(), photon.eta(), photon.phi(), 0.);
    ROOT::Math::PtEtaPhiMVector electron1(first.pt(), first.eta(), first.phi(), o2::constants::physics::MassElectron);
    ROOT::Math::PtEtaPhiMVector electron2(second.pt(), second.eta(), second.phi(), o2::constants::physics::MassElectron);
    meson = gamma + electron1 + electron2;
    return std::abs(meson.Rapidity()) < maxY;
  }

  template <typename TLegs, typename TCollision, typename TPhotons, typename TElectrons>
  void mixEvent(TCollision const& collision, TPhotons const& photons, TElectrons const& electrons, int mcEventId = -1)
  {
    if (!mixing.enabled) {
      return;
    }
    const std::array<float, 3> centralities{collision.centFT0M(), collision.centFT0A(), collision.centFT0C()};
    auto findBin = [](std::vector<float> const& edges, float value) {
      if (!std::isfinite(value) || value < edges.front() || value >= edges.back()) {
        return -1;
      }
      return static_cast<int>(std::upper_bound(edges.begin(), edges.end(), value) - edges.begin()) - 1;
    };
    const int vertexBin = findBin(mixing.vertexBins.value, collision.posZ());
    const int centralityBin = findBin(mixing.centralityBins.value, centralities[eventcuts.centralityEstimator.value]);
    if (vertexBin < 0 || centralityBin < 0) {
      return;
    }
    const MixingBin bin{collision.runNumber(), vertexBin, centralityBin};
    std::vector<MixingObject> selectedPhotons;
    std::vector<MixingObject> selectedPairs;
    for (auto const& photon : photons) {
      if (pcmCut.IsSelected<decltype(photon), TLegs>(photon)) {
        selectedPhotons.emplace_back(photon.pt(), photon.eta(), photon.phi(), 0.f);
      }
    }
    for (auto const& first : electrons) {
      for (auto const& second : electrons) {
        if (first.globalIndex() >= second.globalIndex() || first.sign() * second.sign() >= 0 || first.trackId() == second.trackId() || !electronCut.IsSelected(first, second, bz)) {
          continue;
        }
        ROOT::Math::PtEtaPhiMVector electron1(first.pt(), first.eta(), first.phi(), o2::constants::physics::MassElectron);
        ROOT::Math::PtEtaPhiMVector electron2(second.pt(), second.eta(), second.phi(), o2::constants::physics::MassElectron);
        const auto pair = electron1 + electron2;
        selectedPairs.emplace_back(pair.Pt(), pair.Eta(), pair.Phi(), pair.M());
      }
    }
    if (selectedPhotons.empty() && selectedPairs.empty()) {
      return;
    }
    auto fillMixed = [this](MixingObject const& photon, MixingObject const& pair) {
      ROOT::Math::PtEtaPhiMVector gamma(photon.pt(), photon.eta(), photon.phi(), 0.);
      ROOT::Math::PtEtaPhiMVector dielectron(pair.pt(), pair.eta(), pair.phi(), pair.mass());
      const auto meson = gamma + dielectron;
      if (std::abs(meson.Rapidity()) < maxY) {
        registry.fill(HIST("NM/Mixed"), meson.M(), meson.Pt(), photon.pt());
      }
    };
    for (auto const& previousId : photonPool.GetCollisionIdsFromEventPool(bin)) {
      const auto& previous = mixingEvents.at(previousId);
      const uint64_t diffBC = std::max(collision.globalBC(), previous.globalBC) - std::min(collision.globalBC(), previous.globalBC);
      if (diffBC < mixing.minBCDifference || (mcEventId >= 0 && previous.mcEventId == mcEventId && previous.frame == mixingFrame)) {
        continue;
      }
      for (auto const& photon : selectedPhotons) {
        for (auto const& pair : dielectronPool.GetTracksPerCollision(previousId)) {
          fillMixed(photon, pair);
        }
      }
      for (auto const& photon : photonPool.GetTracksPerCollision(previousId)) {
        for (auto const& pair : selectedPairs) {
          fillMixed(photon, pair);
        }
      }
    }
    const uint64_t currentId = mixingEventId++;
    for (auto const& photon : selectedPhotons) {
      photonPool.AddTrackToEventPool(currentId, photon);
    }
    for (auto const& pair : selectedPairs) {
      dielectronPool.AddTrackToEventPool(currentId, pair);
    }
    mixingEvents.emplace(currentId, MixingEvent{collision.globalBC(), mixingFrame, mcEventId});
    const auto evicted = photonPool.AddCollisionIdAtLast(bin, currentId);
    dielectronPool.AddCollisionIdAtLast(bin, currentId);
    if (evicted) {
      mixingEvents.erase(*evicted);
    }
  }

  void processNM(Collisions const& collisions, Photons const& photons, aod::V0Legs const&, Electrons const& electrons)
  {
    ++mixingFrame;
    for (auto const& collision : collisions) {
      if (!selectedEvent(collision)) {
        continue;
      }
      registry.fill(HIST("NM/SelectedEvents"), 0.5);
      initField(collision);
      auto eventPhotons = photons.sliceBy(photonsPerCollision, collision.globalIndex());
      auto eventElectrons = electrons.sliceBy(electronsPerCollision, collision.globalIndex());
      mixEvent<aod::V0Legs>(collision, eventPhotons, eventElectrons);
      for (auto const& photon : eventPhotons) {
        if (!pcmCut.IsSelected<decltype(photon), aod::V0Legs>(photon)) {
          continue;
        }
        for (auto const& first : eventElectrons) {
          for (auto const& second : eventElectrons) {
            if (first.globalIndex() >= second.globalIndex()) {
              continue;
            }
            ROOT::Math::PtEtaPhiMVector meson;
            if (!selectedPair<aod::V0Legs>(photon, first, second, meson)) {
              continue;
            }
            if (first.sign() * second.sign() < 0) {
              registry.fill(HIST("NM/Unlike"), meson.M(), meson.Pt(), photon.pt());
            } else if (doLikeSign && first.sign() > 0 && second.sign() > 0) {
              registry.fill(HIST("NM/LikePP"), meson.M(), meson.Pt(), photon.pt());
            } else if (doLikeSign && first.sign() < 0 && second.sign() < 0) {
              registry.fill(HIST("NM/LikeMM"), meson.M(), meson.Pt(), photon.pt());
            }
          }
        }
      }
    }
  }
  PROCESS_SWITCH(GammaDalitzTask, processNM, "same-event Dalitz candidates", false);

  void processGamma(Collisions const& collisions, Photons const& photons, aod::V0Legs const&)
  {
    for (auto const& collision : collisions) {
      if (!selectedEvent(collision)) {
        continue;
      }
      registry.fill(HIST("Gamma/SelectedEvents"), 0.5);
      initField(collision);
      for (auto const& photon : photons.sliceBy(photonsPerCollision, collision.globalIndex())) {
        if (pcmCut.IsSelected<decltype(photon), aod::V0Legs>(photon)) {
          registry.fill(HIST("Gamma/Reco"), photon.pt());
        }
      }
    }
  }
  PROCESS_SWITCH(GammaDalitzTask, processGamma, "inclusive PCM photons", false);

  /// Return the first stored direct mother, or -1 if unavailable in the skimmed MC stack.
  template <typename TParticle>
  int motherIndex(TParticle const& particle, aod::EMMCParticles const& particles) const
  {
    if (!particle.has_mothers()) {
      return -1;
    }
    const int index = particle.mothersIds()[0];
    return index >= 0 && index < particles.size() ? index : -1;
  }

  /// Classify a PCM candidate and return its common true photon index, or -1 for a non-photon.
  /// TruthClass bins 0-9 are defined on Gamma/TruthClass; weak ancestry follows first mothers only,
  /// and material class 2 covers the explicit production processes tested below, not every secondary photon.
  template <typename TPhoton>
  int photonMother(TPhoton const& photon, aod::EMMCParticles const& particles, int eventId, int& truthClass) const
  {
    auto positive = photon.template posTrack_as<MCLegs>();
    auto negative = photon.template negTrack_as<MCLegs>();
    const int positiveId = positive.emmcparticleId();
    const int negativeId = negative.emmcparticleId();
    truthClass = 7;
    if (positiveId < 0 || negativeId < 0 || positiveId >= particles.size() || negativeId >= particles.size()) {
      return -1;
    }
    auto positiveMC = particles.iteratorAt(positiveId);
    auto negativeMC = particles.iteratorAt(negativeId);
    if (positiveMC.emmceventId() != eventId || negativeMC.emmceventId() != eventId) {
      return -1;
    }
    const int motherPositive = motherIndex(positiveMC, particles);
    const int motherNegative = motherIndex(negativeMC, particles);
    truthClass = 8;
    if (motherPositive < 0 || motherNegative < 0) {
      return -1;
    }
    truthClass = 6;
    if (positiveId == negativeId || motherPositive != motherNegative) {
      return -1;
    }
    auto mother = particles.iteratorAt(motherPositive);
    if (mother.emmceventId() != eventId) {
      truthClass = 8;
      return -1;
    }
    truthClass = 5;
    if (mother.pdgCode() != 22) {
      if (std::abs(mother.pdgCode()) == 310) {
        truthClass = 3;
      } else if (std::abs(mother.pdgCode()) == 3122) {
        truthClass = 4;
      }
      return -1;
    }
    if (std::abs(positiveMC.pdgCode()) != 11 || positiveMC.pdgCode() != -negativeMC.pdgCode()) {
      truthClass = 6;
      return -1;
    }
    if (mother.isPhysicalPrimary() || mother.producedByGenerator()) {
      truthClass = 0;
    } else {
      truthClass = 9;
      int ancestor = motherIndex(mother, particles);
      std::set<int> visited;
      while (ancestor >= 0 && visited.insert(ancestor).second) {
        auto parent = particles.iteratorAt(ancestor);
        if (parent.emmceventId() != eventId) {
          break;
        }
        const int pdg = std::abs(parent.pdgCode());
        if (pdg == 310 || pdg == 130 || pdg == 3122) {
          truthClass = 1;
          break;
        }
        ancestor = motherIndex(parent, particles);
      }
      if (truthClass == 9 && (mother.getProcess() == TMCProcess::kPBrem || mother.getProcess() == TMCProcess::kPAnnihilation || mother.getProcess() == TMCProcess::kPHadronic)) {
        truthClass = 2;
      }
    }
    return motherPositive;
  }

  /// Decode per-event Dalitz counts in (meson pT, photon pT, |meson y|) order.
  /// Rapidity flow bins are discarded; pT flow bins remain in the output histogram.
  template <typename TVector>
  void fillGeneratedDalitz(TVector const& data, bool isPi0)
  {
    if (data.size() != static_cast<size_t>(genDalitzBinning->GetNcells())) {
      LOGF(fatal, "Invalid generated Dalitz table size: %zu, expected %d", data.size(), genDalitzBinning->GetNcells());
    }
    for (int bin = 0; bin < genDalitzBinning->GetNcells(); ++bin) {
      if (!data[bin]) {
        continue;
      }
      int mesonBin = -999, photonBin = -999, yBin = -999;
      genDalitzBinning->GetBinXYZ(bin, mesonBin, photonBin, yBin);
      if (yBin < 1 || yBin > genDalitzBinning->GetNbinsZ() || genDalitzBinning->GetZaxis()->GetBinUpEdge(yBin) > maxY + 1.e-6f) {
        continue;
      }
      const auto mesonPt = genDalitzBinning->GetXaxis()->GetBinCenter(mesonBin);
      const auto photonPt = genDalitzBinning->GetYaxis()->GetBinCenter(photonBin);
      const auto rapidity = genDalitzBinning->GetZaxis()->GetBinCenter(yBin);
      if (isPi0) {
        registry.fill(HIST("NM/Pi0/Generated"), mesonPt, photonPt, rapidity, static_cast<double>(data[bin]));
      } else {
        registry.fill(HIST("NM/Eta/Generated"), mesonPt, photonPt, rapidity, static_cast<double>(data[bin]));
      }
    }
  }

  /// Decode inclusive photon counts in (photon pT, |photon y|) order using the producer's bins.
  template <typename TVector>
  void fillGeneratedGamma(TVector const& data)
  {
    if (data.size() != static_cast<size_t>(genGammaBinning->GetNcells())) {
      LOGF(fatal, "Invalid generated photon table size: %zu, expected %d", data.size(), genGammaBinning->GetNcells());
    }
    for (int bin = 0; bin < genGammaBinning->GetNcells(); ++bin) {
      if (!data[bin]) {
        continue;
      }
      int ptBin = -999, yBin = -999, unused = -999;
      genGammaBinning->GetBinXYZ(bin, ptBin, yBin, unused);
      if (yBin < 1 || yBin > genGammaBinning->GetNbinsY() || genGammaBinning->GetYaxis()->GetBinUpEdge(yBin) > pcmcuts.maxPhotonEta + 1.e-6f) {
        continue;
      }
      registry.fill(HIST("Gamma/Generated"), genGammaBinning->GetXaxis()->GetBinCenter(ptBin), genGammaBinning->GetYaxis()->GetBinCenter(yBin), static_cast<double>(data[bin]));
    }
  }

  /// Fill generated counts per selected reconstructed collision and match reconstructed Dalitz candidates.
  /// An MC event associated with multiple selected reconstructed collisions is counted for each association.
  void processNMMC(MCCollisions const& collisions, Photons const& photons, MCLegs const&, MCElectrons const& electrons, MCEventsDalitz const& mcEvents, aod::EMMCParticles const& particles)
  {
    ++mixingFrame;
    for (auto const& collision : collisions) {
      if (!selectedEvent(collision)) {
        continue;
      }
      registry.fill(HIST("NM/SelectedEvents"), 0.5);
      initField(collision);
      const bool hasMCEvent = collision.emmceventId() >= 0 && collision.emmceventId() < mcEvents.size();
      if (hasMCEvent) {
        registry.fill(HIST("NM/AssociatedEvents"), 0.5);
        auto mcEvent = mcEvents.iteratorAt(collision.emmceventId());
        fillGeneratedDalitz(mcEvent.generatedPi0DalitzPhoton(), true);
        fillGeneratedDalitz(mcEvent.generatedEtaDalitzPhoton(), false);
      }
      std::set<int> usedMesons;
      auto eventElectrons = electrons.sliceBy(mcElectronsPerCollision, collision.globalIndex());
      auto eventPhotons = photons.sliceBy(photonsPerCollision, collision.globalIndex());
      mixEvent<MCLegs>(collision, eventPhotons, eventElectrons, hasMCEvent ? collision.emmceventId() : -1);
      for (auto const& photon : eventPhotons) {
        if (!pcmCut.IsSelected<decltype(photon), MCLegs>(photon)) {
          continue;
        }
        int truthClass = 0;
        const int photonId = hasMCEvent ? photonMother(photon, particles, collision.emmceventId(), truthClass) : -1;
        for (auto const& first : eventElectrons) {
          for (auto const& second : eventElectrons) {
            if (first.globalIndex() >= second.globalIndex()) {
              continue;
            }
            ROOT::Math::PtEtaPhiMVector meson;
            if (!selectedPair<MCLegs>(photon, first, second, meson)) {
              continue;
            }
            if (first.sign() * second.sign() > 0) {
              if (doLikeSign && first.sign() > 0) {
                registry.fill(HIST("NM/LikePP"), meson.M(), meson.Pt(), photon.pt());
              } else if (doLikeSign && first.sign() < 0) {
                registry.fill(HIST("NM/LikeMM"), meson.M(), meson.Pt(), photon.pt());
              }
              continue;
            }
            if (first.sign() * second.sign() >= 0) {
              continue;
            }
            registry.fill(HIST("NM/Unlike"), meson.M(), meson.Pt(), photon.pt());
            const int firstId = first.emmcparticleId();
            const int secondId = second.emmcparticleId();
            if (photonId < 0 || firstId < 0 || secondId < 0 || firstId >= particles.size() || secondId >= particles.size() || firstId == secondId) {
              continue;
            }
            auto gammaMC = particles.iteratorAt(photonId);
            auto firstMC = particles.iteratorAt(firstId);
            auto secondMC = particles.iteratorAt(secondId);
            if (firstMC.emmceventId() != collision.emmceventId() || secondMC.emmceventId() != collision.emmceventId() || std::abs(firstMC.pdgCode()) != 11 || firstMC.pdgCode() != -secondMC.pdgCode()) {
              continue;
            }
            const int mesonId = motherIndex(gammaMC, particles);
            if (mesonId < 0 || motherIndex(firstMC, particles) != mesonId || motherIndex(secondMC, particles) != mesonId) {
              continue;
            }
            auto mesonMC = particles.iteratorAt(mesonId);
            if (mesonMC.emmceventId() != collision.emmceventId() || !(mesonMC.isPhysicalPrimary() || mesonMC.producedByGenerator()) || std::abs(mesonMC.y()) >= maxY || std::abs(gammaMC.eta()) >= pcmcuts.maxPhotonEta) {
              continue;
            }
            const bool isPi0 = mesonMC.pdgCode() == 111;
            if (!isPi0 && mesonMC.pdgCode() != 221) {
              continue;
            }
            if (isPi0) {
              registry.fill(HIST("NM/Pi0/Candidates"), meson.M(), meson.Pt(), photon.pt());
            } else {
              registry.fill(HIST("NM/Eta/Candidates"), meson.M(), meson.Pt(), photon.pt());
            }
            // Candidate spectra keep duplicates; the response keeps only the first match per true meson and collision.
            if (usedMesons.insert(mesonId).second) {
              if (isPi0) {
                registry.fill(HIST("NM/Pi0/Response"), mesonMC.pt(), gammaMC.pt(), meson.Pt(), photon.pt(), meson.M());
              } else {
                registry.fill(HIST("NM/Eta/Response"), mesonMC.pt(), gammaMC.pt(), meson.Pt(), photon.pt(), meson.M());
              }
            }
          }
        }
      }
    }
  }
  PROCESS_SWITCH(GammaDalitzTask, processNMMC, "Dalitz candidates and MC truth", false);

  /// Fill reconstructed and generated inclusive photons, truth categories, and the primary-photon response.
  /// As for mesons, matched candidates include duplicates while the response keeps the first per collision.
  void processGammaMC(MCCollisions const& collisions, Photons const& photons, MCLegs const&, MCEventsGamma const& mcEvents, aod::EMMCParticles const& particles)
  {
    for (auto const& collision : collisions) {
      if (!selectedEvent(collision)) {
        continue;
      }
      registry.fill(HIST("Gamma/SelectedEvents"), 0.5);
      initField(collision);
      const bool hasMCEvent = collision.emmceventId() >= 0 && collision.emmceventId() < mcEvents.size();
      if (hasMCEvent) {
        registry.fill(HIST("Gamma/AssociatedEvents"), 0.5);
        fillGeneratedGamma(mcEvents.iteratorAt(collision.emmceventId()).generatedGamma());
      }
      std::set<int> usedPhotons;
      for (auto const& photon : photons.sliceBy(photonsPerCollision, collision.globalIndex())) {
        if (!pcmCut.IsSelected<decltype(photon), MCLegs>(photon)) {
          continue;
        }
        registry.fill(HIST("Gamma/Reco"), photon.pt());
        int truthClass = 7;
        const int photonId = hasMCEvent ? photonMother(photon, particles, collision.emmceventId(), truthClass) : -1;
        registry.fill(HIST("Gamma/TruthClass"), photon.pt(), truthClass);
        if (photonId < 0 || truthClass != 0) {
          continue;
        }
        auto gammaMC = particles.iteratorAt(photonId);
        if (std::abs(gammaMC.y()) >= pcmcuts.maxPhotonEta) {
          continue;
        }
        registry.fill(HIST("Gamma/MatchedCandidates"), gammaMC.pt(), photon.pt());
        if (usedPhotons.insert(photonId).second) {
          registry.fill(HIST("Gamma/Response"), gammaMC.pt(), photon.pt());
        }
      }
    }
  }
  PROCESS_SWITCH(GammaDalitzTask, processGammaMC, "inclusive PCM photons and MC truth", false);
  void processDummy(aod::Collisions const&) {}
  PROCESS_SWITCH(GammaDalitzTask, processDummy, "Dummy process", true);
};

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  return WorkflowSpec{adaptAnalysisTask<GammaDalitzTask>(context, TaskName{"gamma-dalitz-task"})};
}
