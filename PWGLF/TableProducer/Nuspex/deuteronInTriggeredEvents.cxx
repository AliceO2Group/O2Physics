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
//
/// \file deuteronInTriggeredEvents.cxx
/// \brief nuclei and antinuclei spectra analysis task in MB and triggered events
///
/// \author Cristian Moscatelli <cristian.moscatelli@cern.ch>
/// \since 05/2026
// ================
//
// Based on PWGLF/TableProducer/Nuspex/nucleiSpectra.cxx
//
// Executable + dependencies:
//
// data (run3):
// o2-analysis-lf-deuteron-in-triggered-events, o2-analysis-event-selection-service
// o2-analysis-propagationservice, o2-analysis-trackselection, o2-analysis-track-extra-v002-converter
// o2-analysis-pid-tof-merge, o2-analysis-pid-tpc-service, o2-analysis-ft0-corrected-table
//
//  mc:
// same as Data and o2-analysis-mccollision-converter

#include "PWGLF/DataModel/LFSlimNucleiTables.h"
#include "PWGLF/Utils/inelGt.h"
//
#include "PWGJE/Core/JetBkgSubUtils.h"
#include "PWGJE/Core/JetUtilities.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/Core/PID/PIDTOF.h"
#include "Common/Core/Zorro.h"
#include "Common/Core/ZorroSummary.h"
#include "Common/Core/trackUtilities.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/PIDResponseITS.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/PhysicsConstants.h>
#include <DataFormatsParameters/GRPMagField.h>
#include <DetectorsBase/MatLayerCylSet.h>
#include <DetectorsBase/Propagator.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Array2D.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>
#include <GPU/GPUROOTCartesianFwd.h>
#include <MathUtils/BetheBlochAleph.h>
#include <ReconstructionDataFormats/DCA.h>
#include <ReconstructionDataFormats/PID.h>
#include <ReconstructionDataFormats/TrackParametrizationWithError.h>

#include <Math/GenVector/LorentzVector.h>
#include <Math/GenVector/PtEtaPhiM4D.h>
#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <THnSparse.h>
#include <TMCProcess.h>
#include <TPDGCode.h> // for PDG codes
#include <TRandom3.h>

#include <fastjet/AreaDefinition.hh>
#include <fastjet/ClusterSequenceArea.hh>
#include <fastjet/GhostedAreaSpec.hh>
#include <fastjet/JetDefinition.hh>
#include <fastjet/PseudoJet.hh>
#include <fmt/format.h>

#include <Rtypes.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::constants::physics;

struct NucleusCandidate {
  int globalIndex = 0;
  int collTrackIndex = 0;
  float pt = 0.f;
  float eta = 0.f;
  float phi = 0.f;
  float tpcInnerParam = 0.f;
  float beta = 0.f;
  float zVertex = 0.f;
  int nContrib = 0;
  float dcaXY = 0.f;
  float dcaZ = 0.f;
  float tpcSignal = 0.f;
  float itsChi2 = 0.f;
  float tpcChi2 = 0.f;
  float tofChi2 = 0.f;
  std::array<float, 5> nSigmaTPC{};
  std::array<float, 5> tofMasses{};
  bool fillTree = false;
  bool fillDCAHist = false;
  bool correctPV = false;
  bool isSecondary = false;
  bool fromWeakDecay = false;
  uint16_t flags = 0;
  uint8_t tpcFindableCls = 0;
  uint8_t tpcCrossedRows = 0;
  uint8_t itsClsMap = 0;
  uint8_t tpcNCls = 0;
  uint8_t tpcNClsShared = 0;
  uint8_t itsNCls = 0;
  uint32_t clusterSizesITS = 0;
};

namespace nuclei
{
constexpr double BBMomScalingDefault[5][2]{
  {1., 1.},
  {1., 1.},
  {1., 1.},
  {1., 1.},
  {1., 1.}};
constexpr double BetheBlochDefault[5][6]{
  {-136.71, 0.441, 0.2269, 1.347, 0.8035, 0.09},
  {-136.71, 0.441, 0.2269, 1.347, 0.8035, 0.09},
  {-239.99, 1.155, 1.099, 1.137, 1.006, 0.09},
  {-321.34, 0.6539, 1.591, 0.8225, 2.363, 0.09},
  {-586.66, 1.859, 4.435, 0.282, 3.201, 0.09}};
constexpr double NSigmaTPCdefault[5][2]{
  {-5., 5.},
  {-5., 5.},
  {-5., 5.},
  {-5., 5.},
  {-5., 5.}};
constexpr double DCAcutDefault[5][2]{
  {1., 1.},
  {1., 1.},
  {1., 1.},
  {1., 1.},
  {1., 1.}};
constexpr int TreeConfigDefault[5][2]{
  {0, 0},
  {0, 0},
  {0, 0},
  {0, 0},
  {0, 0}};
constexpr int DCAHistDefault[5][2]{
  {0, 0},
  {0, 0},
  {0, 0},
  {0, 0},
  {0, 0}};
constexpr double DownscalingDefault[5][1]{
  {1.},
  {1.},
  {1.},
  {1.},
  {1.}};
constexpr int Species{5};                                                                    // Number of analysed species
constexpr int Codes[5]{2212, 1000010020, 1000010030, 1000020030, 1000020040};                // PGD code of these particles
constexpr float Charges[5]{1.f, 1.f, 1.f, 2.f, 2.f};                                         // Their charge
constexpr float Masses[5]{MassProton, MassDeuteron, MassTriton, MassHelium3, MassAlpha};     // Their masses
static const std::vector<std::string> matter{"M", "A"};                                      // Type of particles (matter or antimatter)
static const std::vector<std::string> pidName{"TPC", "TOF"};                                 // Type of PID
static const std::vector<int> hfMothCodes{511, 521, 531, 541, 5122};                         // b-mesons + Lambda_b
static const std::vector<std::string> names{"proton", "deuteron", "triton", "He3", "alpha"}; // Particles name
static const std::vector<std::string> treeConfigNames{"Filter trees", "Use TOF selection"};
static const std::vector<std::string> dcaConfigNames{"Save DCA hist", "Matter/Antimatter"};
static const std::vector<std::string> nSigmaConfigName{"nsigma_min", "nsigma_max"};                   // label for nsigmaTPC selection
static const std::vector<std::string> nDCAConfigName{"max dcaXY", "max dcaZ"};                        // label for DCA selection
static const std::vector<std::string> downscalingConfigName{"Fraction of kept candidates"};           // Fraction of candidates to be kept
static const std::vector<std::string> betheBlochParNames{"p0", "p1", "p2", "p3", "p4", "resolution"}; // BB paramteters
static const std::vector<std::string> binnedVariableNames{"DCAxy", "dcaZ", "TPCnsigma", "TOFnsigma", "TOFmass"};
static const std::vector<std::string> chargeLabelNames{"Positive", "Negative"}; // Particles charge (pos or neg)

float pidCuts[2][5][2];
// This is a set of 2x5x2 3D histograms
// described by smart pointer.
// Keep in mind: first index: TPC or TOF. Second index: type of particle. Third index: charge.
std::shared_ptr<TH2> hNsigma[2][5][2];
std::shared_ptr<TH2> hTOFmass[5][2];
std::shared_ptr<TH1> hGenNuclei[5][2];
std::shared_ptr<TH2> hMomRes[5][2];
std::shared_ptr<TH3> hNsigmaEta[2][5][2];
std::shared_ptr<TH3> hTOFmassEta[5][2];
std::shared_ptr<TH2> hDCAxy[2][5][2];
std::shared_ptr<TH2> hDCAz[2][5][2];
std::shared_ptr<TH3> hDCAxyTOFmass[5][2];
std::shared_ptr<TH3> hTOFmassItsNsigma[5][2];
std::shared_ptr<TH2> hGloTOFtracks[2];
std::shared_ptr<TH2> hDeltaP[2][5];
std::shared_ptr<THnSparse> hDCAHists[2][5];
o2::base::MatLayerCylSet* lut = nullptr; // describe detector material

std::vector<NucleusCandidate> candidates;

enum EvSel {
  kTVX = 0,
  kTFBorder, // Here we can substitute with sel8
  kITSROFborder,
  kZvtx,
  kNoSameBunchPileup,
  kIsGoodZvtxFT0vsPV,
  kIsGoodITSLayersAll,
  kIsEPtriggered,
  kINELgt0,
  kIsJetTriggered, // Check: evSel for event with at least one jet over pT-threshold
  kNevSels
};

static const std::vector<std::string> eventSelectionTitle{"Event selections"};
static const std::vector<std::string> eventSelectionLabels{"TVX", "TF border", "ITS ROF border", "Z vtx", "No same-bunch pile-up", "kIsGoodZvtxFT0vsPV", "isGoodITSLayersAll", "isEPtriggered", "IsINELgt0", "IsJetTriggered"};

constexpr int EvSelDefault[10][1]{
  {1},
  {1},
  {1}, // Default: sel8
  {0},
  {0},
  {0},
  {0},
  {0},
  {0},  // INEL > 0
  {1}}; // Triggered on jets

enum EvGenSel : uint8_t {
  kGenIsINELgt0 = 1 << 0,
  kGenIsJetTriggered = 1 << 1,
  kGenHasRecoEv = 1 << 2
};
} // namespace nuclei

struct DeuteronInTriggeredEvents {
  enum {
    kProton = BIT(0),
    kDeuteron = BIT(1),
    kTriton = BIT(2),
    kHe3 = BIT(3),
    kHe4 = BIT(4),
    kHasTOF = BIT(5),
    kHasTRD = BIT(6),
    kIsAmbiguous = BIT(7), /// just a placeholder now
    kITSrof = BIT(8),
    kIsPhysicalPrimary = BIT(9), /// MC flags starting from the second half of the short
    kIsSecondaryFromMaterial = BIT(10),
    kIsSecondaryFromWeakDecay = BIT(11) /// the last 4 bits are reserved for the PID in tracking
  };

  Produces<o2::aod::NucleiTable> nucleiTable;                       // For data
  Produces<o2::aod::NucleiTableMCExtension> nucleiTableMCExtension; // For MC analysis
  Produces<o2::aod::GenEventMCSel> genEventMCSel;                   // For MC reco events
  Produces<o2::aod::NucleiTableMC> nucleiTableMC;                   // For MC analysis as data
  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  Service<o2::framework::O2DatabasePDG> pdgDB{}; // For INELgt0 gen MC selection
  Zorro zorro;                                 // Definition of Zorro: helpful for skimmed data
  OutputObj<ZorroSummary> zorroSummary{"zorroSummary"};

  // Initialize ITS PID Response object
  o2::aod::ITSResponse itsResponse;

  Configurable<bool> cfgCompensatePIDinTracking{"cfgCompensatePIDinTracking", false, "If true, divide tpcInnerParam by the electric charge"};

  struct : o2::framework::ConfigurableGroup {
    Configurable<LabeledArray<double>> dcaMax{"dcaMax", {nuclei::DCAcutDefault[0], 5, 2, nuclei::names, nuclei::nDCAConfigName}, "Max DCAxy and dcaZ for light nuclei"};
    Configurable<float> etaMax{"etaMax", 0.8f, "Max Eta for tracks"};
    Configurable<int> itsNClusMin{"itsNClusMin", 5, "Minimum number of ITS clusters"};
    Configurable<float> itsChi2ClusMax{"itsChi2ClusMax", 36.f, "Max ITS Chi2 per cluster"};
    Configurable<float> rapidityMax{"rapidityMax", 1.f, "Maximum rapidity for tracks"};
    Configurable<float> rapidityMin{"rapidityMin", -1.f, "Minimum rapidity for tracks"};
    Configurable<bool> rapidityToggle{"rapidityToggle", false, "If true, use rapidity cuts"};
    Configurable<float> tpcChi2ClusMax{"tpcChi2ClusMax", 4.f, "Max TPC Chi2 per cluster"};
    Configurable<int> tpcNCrossedRowsMin{"tpcNCrossedRowsMin", 70, "Minimum number of TPC crossed rows"};
    Configurable<int> tpcNClsMin{"tpcNClsMin", 80, "Minimum number of TPC clusters"};
    Configurable<float> tpcRigidityMin{"tpcRigidityMin", 0.5f, "Minimum TPC rigidity for tracks"};
    Configurable<LabeledArray<double>> tpcNSigmaMax{"tpcNSigmaMax", {nuclei::NSigmaTPCdefault[0], 5, 2, nuclei::names, nuclei::nSigmaConfigName}, "TPC nsigma selection for light nuclei"};
    // Part related to ITS cut
    Configurable<bool> applyItsPid{"applyItsPid", false, "Apply ITS PID"};
    Configurable<bool> setMCDefaultParams{"setMCDefaultParams", false, "Use params in MC ITS PID"};
    Configurable<float> ptMaxItsPid{"ptMaxItsPid", 1.0, "Max pt for ITS PID"};
    Configurable<float> nSigmaItsMin{"nSigmaItsMin", -3.0, "Min nsigma in ITS"};
    Configurable<float> nSigmaItsMax{"nSigmaItsMax", 3.0, "Max nsigma in ITS"};
  } cfgTrackCut;

  Configurable<float> cfgCutPtMinTree{"cfgCutPtMinTree", 0.2f, "Minimum track transverse momentum for tree saving"};
  Configurable<float> cfgCutPtMaxTree{"cfgCutPtMaxTree", 15.0f, "Maximum track transverse momentum for tree saving"};

  // Event selections
  Configurable<LabeledArray<int>> cfgEventSelections{"cfgEventSelections", {nuclei::EvSelDefault[0], 10, 1, nuclei::eventSelectionLabels, nuclei::eventSelectionTitle}, "Event selections"};
  Configurable<float> cfgCutVertex{"cfgCutVertex", 10.0f, "Accepted z-vertex range"};

  Configurable<LabeledArray<double>> cfgMomentumScalingBetheBloch{"cfgMomentumScalingBetheBloch", {nuclei::BBMomScalingDefault[0], 5, 2, nuclei::names, nuclei::chargeLabelNames}, "TPC Bethe-Bloch momentum scaling for light nuclei"};
  Configurable<LabeledArray<double>> cfgBetheBlochParams{"cfgBetheBlochParams", {nuclei::BetheBlochDefault[0], 5, 6, nuclei::names, nuclei::betheBlochParNames}, "TPC Bethe-Bloch parameterisation for light nuclei"};
  Configurable<LabeledArray<double>> cfgDownscaling{"cfgDownscaling", {nuclei::DownscalingDefault[0], 5, 1, nuclei::names, nuclei::downscalingConfigName}, "Fraction of kept candidates for light nuclei"};
  Configurable<LabeledArray<int>> cfgTreeConfig{"cfgTreeConfig", {nuclei::TreeConfigDefault[0], 5, 2, nuclei::names, nuclei::treeConfigNames}, "Filtered trees configuration"};
  Configurable<int> cfgFillGenSecondaries{"cfgFillGenSecondaries", 0, "Fill generated secondaries (0: no, 1: only weak decays, 2: all of them)"};
  Configurable<LabeledArray<int>> cfgDCAHists{"cfgDCAHists", {nuclei::DCAHistDefault[0], 5, 2, nuclei::names, nuclei::dcaConfigNames}, "DCA hist configuration"};

  Configurable<bool> cfgRemoveTOFtrack{"cfgRemoveTOFtrack", false, "Remove TOF tracks with TPC PID incorrect"};
  Configurable<float> cfgNsigmaTPCvetoLF{"cfgNsigmaTPCvetoLF", 3.f, "TPC nsigma cut for tracks compatible with light flavor hadrons"};
  Configurable<double> cfgNsigmaTPCcutDCAhists{"cfgNsigmaTPCcutDCAhists", 3., "TPC nsigma cut for DCA hists"};
  Configurable<double> cfgDeltaTOFmassCutDCAhists{"cfgDeltaTOFmassCutDCAhists", 0.2, "Delta TOF mass cut for DCA hists"};
  Configurable<double> cfgNsigmaTPCcutTOFhists{"cfgNsigmaTPCcutTOFhists", 3., "TPC nsigma cut for TOF analysis"};
  ConfigurableAxis cfgDCAxyBinsProtons{"cfgDCAxyBinsProtons", {1500, -1.5f, 1.5f}, "DCAxy binning for Protons"};
  ConfigurableAxis cfgDCAxyBinsDeuterons{"cfgDCAxyBinsDeuterons", {1500, -1.5f, 1.5f}, "DCAxy binning for Deuterons"};
  ConfigurableAxis cfgDCAxyBinsTritons{"cfgDCAxyBinsTritons", {1500, -1.5f, 1.5f}, "DCAxy binning for Tritons"};
  ConfigurableAxis cfgDCAxyBinsHe3{"cfgDCAxyBinsHe3", {1500, -1.5f, 1.5f}, "DCAxy binning for He3"};
  ConfigurableAxis cfgDCAxyBinsAlpha{"cfgDCAxyBinsAlpha", {1500, -1.5f, 1.5f}, "DCAxy binning for Alpha"};
  ConfigurableAxis cfgDCAxyBinsPrimTOF{"cfgDCAxyBinsPrimTOF", {200, -0.2f, 0.2f}, "DCAxy binning (TOF f_prim)"};
  ConfigurableAxis cfgItsNsigmaBinsTOFmass{"cfgItsNsigmaBinsTOFmass", {100, -6.f, 4.f}, "nsigma_ITS binning"};

  ConfigurableAxis cfgPtBinsProtons{"cfgPtBinsProtons", {100, 0., 10.}, "Pt binning for Protons"};
  ConfigurableAxis cfgPtBinsDeuterons{"cfgPtBinsDeuterons", {100, 0., 10.}, "Pt binning for Deuterons"};
  ConfigurableAxis cfgPtBinsTritons{"cfgPtBinsTritons", {100, 0., 10.}, "Pt binning for Tritons"};
  ConfigurableAxis cfgPtBinsHe3{"cfgPtBinsHe3", {100, 0., 10.}, "Pt binning for He3"};
  ConfigurableAxis cfgPtBinsAlpha{"cfgPtBinsAlpha", {100, 0., 10.}, "Pt binning for Alpha"};
  ConfigurableAxis cfgPtBinsPrimTOF{"cfgPtBinsPrimTOF", {VARIABLE_WIDTH, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.2, 2.4, 2.6, 2.8, 3.2, 3.6, 4.0}, "pT binning (TOF f_prim)"};

  Configurable<float> cfgCMrapidity{"cfgCMrapidity", 0.f, "Rapidity of the center of mass (only for p-Pb)"};
  ConfigurableAxis cfgMomResBins{"cfgMomResBins", {200, -1., 1.}, "Momentum resolution binning"};
  ConfigurableAxis cfgNsigmaTPCbins{"cfgNsigmaTPCbins", {100, -5., 5.}, "nsigma_TPC binning"};
  ConfigurableAxis cfgNsigmaTOFbins{"cfgNsigmaTOFbins", {100, -5., 5.}, "nsigma_TOF binning"};
  ConfigurableAxis cfgTOFmassBins{"cfgTOFmassBins", {200, -5., 5.}, "TOF mass binning"};
  ConfigurableAxis cfgTOFmassBinsPrimTOF{"cfgTOFmassBinsPrimTOF", {250, -1.f, 1.5f}, "TOF mass - PDG mass binning (TOF f_prim)"};
  ConfigurableAxis cfgNITSClusBins{"cfgNITSClusBins", {3, 4.5, 7.5}, "N ITS clusters binning"};
  ConfigurableAxis cfgNTPCClusBins{"cfgNTPCClusBins", {3, 89.5, 159.5}, "N TPC clusters binning"};

  // Configurable for working with skimmed data
  Configurable<bool> cfgApplyMCEvSel{"cfgApplyMCEvSel", false, "If true, apply jet-trigger selection on gen events"};
  Configurable<bool> cfgSkimmedProcessing{"cfgSkimmedProcessing", false, "Skimmed dataset processing"};
  Configurable<std::string> cfgTriggerList{"cfgTriggerList", "fH2", "Trigger List"};
  Configurable<bool> cfgSelectTrgEv{"cfgSelectTrgEv", false, "If true, select events with active trigger list"};

  // Configurable for primaries studies
  Configurable<bool> cfgFillPrimariesTOF{"cfgFillPrimariesTOF", false, "If true, fill histo for primaries in TOF"};
  // Configurable for investigating ITS-TPC mismatched tracks
  Configurable<bool> cfgFillTOFmassItsNsigma{"cfgFillTOFmassItsNsigma", false, "If true, fill pT x TOF mass x nsigma_ITS for deuterons"};

  // Configurable for jet identification
  Configurable<double> cfgRJet{"cfgRJet", 0.6, "R_jet"};
  Configurable<double> cfgEtaJet{"cfgEtaJet", 0.9, "Jet acceptance"};

  // running variables for track tuner
  o2::dataformats::DCA mDcaInfoCov;
  o2::track::TrackParametrizationWithError<float> mTrackParCov;
  o2::base::Propagator::MatCorrType matCorr = o2::base::Propagator::MatCorrType::USEMatCorrLUT;

  // CCDB options
  Configurable<int> cfgMaterialCorrection{"cfgMaterialCorrection", static_cast<int>(o2::base::Propagator::MatCorrType::USEMatCorrLUT), "Type of material correction"};
  Configurable<std::string> cfgCCDBurl{"cfgCCDBurl", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
  Configurable<std::string> cfgZorroCCDBpath{"cfgZorroCCDBpath", "EventFiltering/Zorro/", "path to the zorro ccdb objects"};
  int mRunNumber = 0;
  float mBz = 0.f;

  // Utility object for jet background subtraction methods
  JetBkgSubUtils backgroundSub;

  using TrackCandidates = soa::Join<aod::TracksIU, aod::TracksCovIU, aod::TracksExtra, aod::TOFSignal, aod::TOFEvTime, aod::Tracks, aod::TrackSelection, aod::TrackSelectionExtension, aod::TracksDCA, aod::pidTPCFullPi, aod::pidTPCFullKa, aod::pidTPCFullPr>;

  HistogramRegistry spectra{"spectra", {}, OutputObjHandlingPolicy::AnalysisObject, true, true};

  double computeAbsoDecL(const aod::McParticles::iterator& particle)
  {
    if (!particle.has_daughters())
      return -1.f;

    const float mothVtx[3]{particle.vx(), particle.vy(), particle.vz()};
    float dauVtx[3]{0.f, 0.f, 0.f};
    auto daughters = particle.daughters_as<aod::McParticles>();
    for (const auto& dau : daughters) {
      if (std::abs(dau.pdgCode()) != PDG_t::kGamma && std::abs(dau.pdgCode()) != PDG_t::kElectron) {
        dauVtx[0] = dau.vx();
        dauVtx[1] = dau.vy();
        dauVtx[2] = dau.vz();
        break;
      }
    }
    return std::hypot(mothVtx[0] - dauVtx[0], mothVtx[1] - dauVtx[1], mothVtx[2] - dauVtx[2]);
  }

  template <class Tcoll>
  bool eventSelectionWithHisto(Tcoll& collision)
  {
    spectra.fill(HIST("hEventSelections"), 0);

    if (cfgEventSelections->get(nuclei::EvSel::kTVX) && !collision.selection_bit(o2::aod::evsel::kIsTriggerTVX)) {
      return false;
    }
    spectra.fill(HIST("hEventSelections"), nuclei::EvSel::kTVX + 1);

    if (cfgEventSelections->get(nuclei::EvSel::kTFBorder) && !collision.selection_bit(o2::aod::evsel::kNoTimeFrameBorder)) {
      return false;
    }
    spectra.fill(HIST("hEventSelections"), nuclei::EvSel::kTFBorder + 1);

    if (cfgEventSelections->get(nuclei::EvSel::kITSROFborder) && !collision.selection_bit(o2::aod::evsel::kNoITSROFrameBorder)) {
      return false;
    }
    spectra.fill(HIST("hEventSelections"), nuclei::EvSel::kITSROFborder + 1);

    if (cfgEventSelections->get(nuclei::EvSel::kZvtx) && std::abs(collision.posZ()) > cfgCutVertex) {
      return false;
    }
    spectra.fill(HIST("hEventSelections"), nuclei::EvSel::kZvtx + 1);

    if (cfgEventSelections->get(nuclei::EvSel::kNoSameBunchPileup) && !collision.selection_bit(aod::evsel::kNoSameBunchPileup)) {
      return false;
    }
    spectra.fill(HIST("hEventSelections"), nuclei::EvSel::kNoSameBunchPileup + 1);

    if (cfgEventSelections->get(nuclei::EvSel::kIsGoodZvtxFT0vsPV) && !collision.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV)) {
      return false;
    }
    spectra.fill(HIST("hEventSelections"), nuclei::EvSel::kIsGoodZvtxFT0vsPV + 1);

    if (cfgEventSelections->get(nuclei::EvSel::kIsGoodITSLayersAll) && !collision.selection_bit(aod::evsel::kIsGoodITSLayersAll)) {
      return false;
    }
    spectra.fill(HIST("hEventSelections"), nuclei::EvSel::kIsGoodITSLayersAll + 1);

    if constexpr (
      requires {
        collision.triggereventep();
      }) {
      if (cfgEventSelections->get(nuclei::EvSel::kIsEPtriggered) && !collision.triggereventep()) {
        return false;
      }
      spectra.fill(HIST("hEventSelections"), nuclei::EvSel::kIsEPtriggered + 1);
    }

    if (cfgEventSelections->get(nuclei::EvSel::kINELgt0) && !collision.selection_bit(aod::kINELgtZERO)) {
      return false;
    }
    spectra.fill(HIST("hEventSelections"), nuclei::EvSel::kINELgt0 + 1);

    auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
    initCCDB(bc);

    gRandom->SetSeed(bc.timestamp());

    if (cfgSkimmedProcessing) {
      bool isTriggered = zorro.isSelected(bc.globalBC()); /// Just let Zorro do the accounting
      if (!isTriggered && cfgSelectTrgEv)
        return false;
    }

    spectra.fill(HIST("hEventSelections"), nuclei::EvSel::kIsJetTriggered + 1);

    return true;
  }

  void initCCDB(aod::BCsWithTimestamps::iterator const& bc)
  {
    if (mRunNumber == bc.runNumber()) {
      return;
    }
    if (cfgSkimmedProcessing) {
      zorro.initCCDB(ccdb.service, bc.runNumber(), bc.timestamp(), cfgTriggerList);
      zorro.populateHistRegistry(spectra, bc.runNumber());
    }
    auto timestamp = bc.timestamp();
    mRunNumber = bc.runNumber();

    o2::parameters::GRPMagField* grpmag = ccdb->getForTimeStamp<o2::parameters::GRPMagField>("GLO/Config/GRPMagField", timestamp);
    o2::base::Propagator::initFieldFromGRP(grpmag);
    o2::base::Propagator::Instance()->setMatLUT(nuclei::lut);
    mBz = static_cast<float>(grpmag->getNominalL3Field());
    LOGF(info, "Retrieved GRP for timestamp %ull (%i) with magnetic field of %1.2f kZG", timestamp, mRunNumber, mBz);
  }

  void init(o2::framework::InitContext&)
  {
    zorroSummary.setObject(zorro.getZorroSummary());
    zorro.setBaseCCDBPath(cfgZorroCCDBpath.value);
    ccdb->setURL(cfgCCDBurl);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setFatalWhenNull(false);

    // Set default MC parametrization for ITS response
    if (cfgTrackCut.setMCDefaultParams) {
      itsResponse.setMCDefaultParameters();
    }

    const AxisSpec nSigmaAxes[2]{{cfgNsigmaTPCbins, "n#sigma_{TPC}"}, {cfgNsigmaTOFbins, "n#sigma_{TOF}"}};
    const AxisSpec tofMassAxis{cfgTOFmassBins, "TOF mass - PDG mass"};
    const AxisSpec ptResAxis{cfgMomResBins, "#Delta#it{p}_{T}/#it{p}_{T}"};
    const AxisSpec nITSClusAxis{cfgNITSClusBins, "N ITS clusters"};
    const AxisSpec nTPCClusAxis{cfgNTPCClusBins, "N TPC clusters"};
    const AxisSpec hasTRDAxis{2, -0.5, 1.5, "Has TRD"};
    const AxisSpec correctPVAxis{2, -0.5, 1.5, "Correct PV"};
    const AxisSpec isSecondaryAxis{2, -0.5, 1.5, "Is secondary"};
    const AxisSpec fromWeakDecayAxis{2, -0.5, 1.5, "From weak decay"};

    const AxisSpec ptAxes[5]{
      {cfgPtBinsProtons, "#it{p}_{T} (GeV/#it{c})"},
      {cfgPtBinsDeuterons, "#it{p}_{T} (GeV/#it{c})"},
      {cfgPtBinsTritons, "#it{p}_{T} (GeV/#it{c})"},
      {cfgPtBinsHe3, "#it{p}_{T} (GeV/#it{c})"},
      {cfgPtBinsAlpha, "#it{p}_{T} (GeV/#it{c})"}};
    const AxisSpec dcaxyAxes[5]{
      {cfgDCAxyBinsProtons, "DCA_{xy} (cm)"},
      {cfgDCAxyBinsDeuterons, "DCA_{xy} (cm)"},
      {cfgDCAxyBinsTritons, "DCA_{xy} (cm)"},
      {cfgDCAxyBinsHe3, "DCA_{xy} (cm)"},
      {cfgDCAxyBinsAlpha, "DCA_{xy} (cm)"}};
    const AxisSpec dcazAxes[5]{
      {cfgDCAxyBinsProtons, "DCA_{z} (cm)"},
      {cfgDCAxyBinsDeuterons, "DCA_{z} (cm)"},
      {cfgDCAxyBinsTritons, "DCA_{z} (cm)"},
      {cfgDCAxyBinsHe3, "DCA_{z} (cm)"},
      {cfgDCAxyBinsAlpha, "DCA_{z} (cm)"}};
    const AxisSpec etaAxis{40, -1., 1., "#eta"};

    spectra.add("hEventSelections", "hEventSelections", {HistType::kTH1D, {{nuclei::EvSel::kNevSels + 1, -0.5f, static_cast<float>(nuclei::EvSel::kNevSels) + 0.5f}}});
    spectra.get<TH1>(HIST("hEventSelections"))->GetXaxis()->SetBinLabel(1, "all");
    spectra.get<TH1>(HIST("hEventSelections"))->GetXaxis()->SetBinLabel(nuclei::EvSel::kTVX + 2, "TVX");
    spectra.get<TH1>(HIST("hEventSelections"))->GetXaxis()->SetBinLabel(nuclei::EvSel::kTFBorder + 2, "TFborder");
    spectra.get<TH1>(HIST("hEventSelections"))->GetXaxis()->SetBinLabel(nuclei::EvSel::kITSROFborder + 2, "ITSROFborder");
    spectra.get<TH1>(HIST("hEventSelections"))->GetXaxis()->SetBinLabel(nuclei::EvSel::kZvtx + 2, "Zvtx");
    spectra.get<TH1>(HIST("hEventSelections"))->GetXaxis()->SetBinLabel(nuclei::EvSel::kNoSameBunchPileup + 2, "kNoSameBunchPileup");
    spectra.get<TH1>(HIST("hEventSelections"))->GetXaxis()->SetBinLabel(nuclei::EvSel::kIsGoodZvtxFT0vsPV + 2, "isGoodZvtxFT0vsPV");
    spectra.get<TH1>(HIST("hEventSelections"))->GetXaxis()->SetBinLabel(nuclei::EvSel::kIsGoodITSLayersAll + 2, "IsGoodITSLayersAll");
    spectra.get<TH1>(HIST("hEventSelections"))->GetXaxis()->SetBinLabel(nuclei::EvSel::kIsEPtriggered + 2, "IsEPtriggered");
    spectra.get<TH1>(HIST("hEventSelections"))->GetXaxis()->SetBinLabel(nuclei::EvSel::kINELgt0 + 2, "IsINELgt0");
    spectra.get<TH1>(HIST("hEventSelections"))->GetXaxis()->SetBinLabel(nuclei::EvSel::kIsJetTriggered + 2, "IsJetTriggered");

    // Distribution of z-vertex of selected events
    spectra.add("hRecVtxZData", "collision z position", HistType::kTH1F, {{200, -20., +20., "z position (cm)"}});
    // Distribution of z-vertex of generated events
    if (doprocessMC) {
      spectra.add("hGenVtxZ", " generated collision z position", HistType::kTH1F, {{200, -20., +20., "z position (cm)"}});
    }
    spectra.add("hTpcSignalData", "Specific energy loss", HistType::kTH2F, {{600, -6., 6., "#it{p} (GeV/#it{c})"}, {1400, 0, 1400, "d#it{E} / d#it{X} (a. u.)"}});
    spectra.add("hTpcSignalDataSelected", "Specific energy loss for selected particles", HistType::kTH2F, {{600, -6., 6., "#it{p} (GeV/#it{c})"}, {1400, 0, 1400, "d#it{E} / d#it{X} (a. u.)"}});
    spectra.add("hTofSignalData", "TOF beta", HistType::kTH2F, {{500, 0., 5., "#it{p} (GeV/#it{c})"}, {750, 0, 1.5, "TOF #beta"}});
    spectra.add("hItsNsigmaDeuteron", "n#sigma_{ITS}", HistType::kTH2F, {{1000, 0., 5., "#it{p}_{T} (GeV/#it{c})"}, {600, -6., 6., "n#sigma_{ITS}"}});

    for (unsigned int iC{0}; iC < nuclei::matter.size(); ++iC) {
      nuclei::hGloTOFtracks[iC] = spectra.add<TH2>(fmt::format("hTPCTOFtracks{}", nuclei::matter[iC]).data(), fmt::format("Global vs TOF matched {} tracks in a collision", nuclei::chargeLabelNames[iC]).data(), HistType::kTH2D, {{300, -0.5, 300.5, "Number of global tracks"}, {300, -0.5, 300.5, "Number of TOF matched tracks"}});

      for (int iS{0}; iS < nuclei::Species; ++iS) {
        nuclei::hNsigma[0][iS][iC] = spectra.add<TH2>(fmt::format("h{}nsigma{}_{}", nuclei::pidName[0], nuclei::matter[iC], nuclei::names[iS]).data(), fmt::format("n#sigma_{{}} {} {}", nuclei::pidName[0], nuclei::matter[iC], nuclei::names[iS]).data(), HistType::kTH2D, {ptAxes[iS], nSigmaAxes[0]});
        nuclei::hNsigmaEta[0][iS][iC] = spectra.add<TH3>(fmt::format("h{}nsigmaEta{}_{}", nuclei::pidName[0], nuclei::matter[iC], nuclei::names[iS]).data(), fmt::format("n#sigma_{{}} {} {} vs #eta", nuclei::pidName[0], nuclei::matter[iC], nuclei::names[iS]).data(), HistType::kTH3D, {etaAxis, ptAxes[iS], nSigmaAxes[0]});

        for (unsigned int iPID{0}; iPID < nuclei::matter.size(); ++iPID) {
          nuclei::hDCAxy[iPID][iS][iC] = spectra.add<TH2>(fmt::format("hDCAxy{}_{}_{}", nuclei::pidName[iPID], nuclei::matter[iC], nuclei::names[iS]).data(), fmt::format("DCAxy {} {} {}", nuclei::pidName[iPID], nuclei::matter[iC], nuclei::names[iS]).data(), HistType::kTH2D, {ptAxes[iS], dcaxyAxes[iS]});
          nuclei::hDCAz[iPID][iS][iC] = spectra.add<TH2>(fmt::format("hDCAz{}_{}_{}", nuclei::pidName[iPID], nuclei::matter[iC], nuclei::names[iS]).data(), fmt::format("dcaZ {} {} {}", nuclei::pidName[iPID], nuclei::matter[iC], nuclei::names[iS]).data(), HistType::kTH2D, {ptAxes[iS], dcazAxes[iS]});
        }
        if (cfgFillPrimariesTOF && iS == 1) {
          nuclei::hDCAxyTOFmass[iS][iC] = spectra.add<TH3>(fmt::format("hDCAxyTOFmass{}_{}", nuclei::matter[iC], nuclei::names[iS]).data(),
                                                           fmt::format("DCA_{{xy}} vs TOF mass - {} PDG mass vs #it{{p}}_{{T}}", nuclei::names[iS]).data(), HistType::kTH3F,
                                                           {{cfgPtBinsPrimTOF, "#it{p}_{T} (GeV/#it{c})"}, {cfgDCAxyBinsPrimTOF, "DCA_{xy} (cm)"}, {cfgTOFmassBinsPrimTOF, "TOF mass - PDG mass"}});
        }
        if (cfgFillTOFmassItsNsigma && iS == 1) {
          nuclei::hTOFmassItsNsigma[iS][iC] = spectra.add<TH3>(fmt::format("h{}TOFmassItsNsigma{}", nuclei::matter[iC], nuclei::names[iS]).data(),
                                                               fmt::format("TOF mass - {} PDG mass vs n#sigma_{{ITS}}", nuclei::names[iS]).data(), HistType::kTH3F,
                                                               {{cfgPtBinsPrimTOF, "#it{p}_{T} (GeV/#it{c})"}, {cfgTOFmassBinsPrimTOF, "TOF mass - PDG mass"}, {cfgItsNsigmaBinsTOFmass, "n#sigma_{ITS}(d)"}});
        }
        nuclei::hTOFmass[iS][iC] = spectra.add<TH2>(fmt::format("h{}TOFmass{}", nuclei::matter[iC], nuclei::names[iS]).data(), fmt::format("TOF mass - {}  PDG mass", nuclei::names[iS]).data(), HistType::kTH2D, {ptAxes[iS], tofMassAxis});
        nuclei::hTOFmassEta[iS][iC] = spectra.add<TH3>(fmt::format("h{}TOFmassEta{}", nuclei::matter[iC], nuclei::names[iS]).data(), fmt::format("TOF mass - {}  PDG mass", nuclei::names[iS]).data(), HistType::kTH3D, {etaAxis, ptAxes[iS], tofMassAxis});
        nuclei::hDeltaP[iC][iS] = spectra.add<TH2>(fmt::format("hDeltaP{}_{}", nuclei::matter[iC], nuclei::names[iS]).data(), fmt::format("#Delta#it{{p}}/#it{{p}} {} {}", nuclei::matter[iC], nuclei::names[iS]).data(), HistType::kTH2D, {{232, 0.2, 6., "#it{p} (GeV/#it{{c}})"}, {200, -1.0, 1.0, "(#it{p}_{IU} - #it{p}_{TPC}) / #it{p}"}});
        if (doprocessMC) {
          nuclei::hMomRes[iS][iC] = spectra.add<TH2>(fmt::format("h{}MomRes{}", nuclei::matter[iC], nuclei::names[iS]).data(), fmt::format("Momentum resolution {}", nuclei::names[iS]).data(), HistType::kTH2D, {ptAxes[iS], ptResAxis});
          nuclei::hGenNuclei[iS][iC] = spectra.add<TH1>(fmt::format("h{}Gen{}", nuclei::matter[iC], nuclei::names[iS]).data(), fmt::format("Generated {}", nuclei::names[iS]).data(), HistType::kTH1D, {ptAxes[iS]});
          nuclei::hDCAHists[iC][iS] = spectra.add<THnSparse>(fmt::format("hDCAHists{}_{}", nuclei::matter[iC], nuclei::names[iS]).data(), fmt::format("DCA histograms {} {}", nuclei::matter[iC], nuclei::names[iS]).data(), HistType::kTHnSparseF, {ptAxes[iS], dcaxyAxes[iS], dcazAxes[iS], nSigmaAxes[0], tofMassAxis, nITSClusAxis, nTPCClusAxis, correctPVAxis, isSecondaryAxis, fromWeakDecayAxis});
        } else {
          nuclei::hDCAHists[iC][iS] = spectra.add<THnSparse>(fmt::format("hDCAHists{}_{}", nuclei::matter[iC], nuclei::names[iS]).data(), fmt::format("DCA histograms {} {}", nuclei::matter[iC], nuclei::names[iS]).data(), HistType::kTHnSparseF, {ptAxes[iS], dcaxyAxes[iS], dcazAxes[iS], nSigmaAxes[0], tofMassAxis, nITSClusAxis, nTPCClusAxis});
        }
      }
    }

    // Setting the nsigma interval in which the the candidate is kept
    // The first index is set to 0 because it is for TPC
    for (int iS{0}; iS < nuclei::Species; ++iS) {
      for (unsigned int iMax{0}; iMax < nuclei::pidName.size(); ++iMax) {
        nuclei::pidCuts[0][iS][iMax] = cfgTrackCut.tpcNSigmaMax->get(iS, iMax);
      }
    }

    nuclei::lut = o2::base::MatLayerCylSet::rectifyPtrFromFile(ccdb->get<o2::base::MatLayerCylSet>("GLO/Param/MatLUT"));
  }

  // Find hit on ITS layer
  template <typename TrackIts>
  bool hasHitITS(const TrackIts& track, int layer)
  {
    int ibit = layer - 1;
    return (track.itsClusterMap() & (1 << ibit));
  }

  template <typename Ttrks>
  bool isJetTriggered(Ttrks const& tracks)
  {
    // Defining trigger condition
    double jetPtThreshold(0.0);

    if (cfgTriggerList.value == "fChJetLowPt") {
      jetPtThreshold = 30.0;
    } else if (cfgTriggerList.value == "fChJetHighPt") {
      jetPtThreshold = 55.0;
    } else {
      return false;
    }

    // Loop over tracks
    int id(-1);
    std::vector<fastjet::PseudoJet> fjParticles;
    fjParticles.clear();
    for (auto const& track : tracks) {
      id++;
      if (!passedTrackSelectionForJetReconstruction(track))
        continue;

      // 4-momentum representation of a particle
      fastjet::PseudoJet fourMomentum(track.px(), track.py(), track.pz(), track.energy(MassPionCharged));
      fourMomentum.set_user_index(id);
      fjParticles.emplace_back(fourMomentum);
    }

    if (fjParticles.empty())
      return false; // reject 0-particles events

    // Cluster particles using the the anti-kT algorithm
    fastjet::JetDefinition jetDef(fastjet::antikt_algorithm, cfgRJet);                    // Defining the algorithm to cluster, and the jet radius
    fastjet::AreaDefinition areaDef(fastjet::active_area, fastjet::GhostedAreaSpec(1.0)); // Activate area evaluation, and set area evaluation method
    fastjet::ClusterSequenceArea cs(fjParticles, jetDef, areaDef);                        // Declare the will of applying clustering algorithm with area evaluation to the selected candidates
    std::vector<fastjet::PseudoJet> jets = fastjet::sorted_by_pt(cs.inclusive_jets());

    if (jets.empty())
      return false; // skip events with no reconstructed jets
    auto [rhoPerp, rhoMPerp] = jetutilities::estimateRhoPerpCone(fjParticles, jets[0], cfgRJet);

    // Analyse only leading jet
    const auto& jet = jets[0];
    if (std::fabs(jet.eta()) > cfgEtaJet)
      return false; // Jet must be fully contained in the acceptance

    // Jet pt must be larger than threshold
    auto jetForSub = jet;
    fastjet::PseudoJet jetMinusBkg = backgroundSub.doRhoAreaSub(jetForSub, rhoPerp, rhoMPerp);
    if (jetMinusBkg.pt() < jetPtThreshold)
      return false;

    return true;
  }

  template <typename McParts>
  bool isMCJetTriggered(McParts const& McParticles, aod::McParticles const& particlesMC)
  {
    // Defining trigger condition
    double jetPtThreshold(0.0);

    if (cfgTriggerList.value == "fChJetLowPt") {
      jetPtThreshold = 30.0;
    } else if (cfgTriggerList.value == "fChJetHighPt") {
      jetPtThreshold = 55.0;
    } else {
      return false;
    }

    std::vector<fastjet::PseudoJet> fjParticles;
    fjParticles.clear();

    for (auto const& particle : McParticles) {

      // MC particles per collision
      if (!isPhysicalPrimaryOrFromHF(particle, particlesMC))
        continue;

      double minPtParticle = 0.1;
      if (std::fabs(particle.eta()) > cfgEtaJet || particle.pt() < minPtParticle)
        continue;

      // Build 4-momentum assuming charged pion mass
      static constexpr float KMassPionChargedSquared = o2::constants::physics::MassPionCharged * o2::constants::physics::MassPionCharged;
      const double energy = std::sqrt(particle.p() * particle.p() + KMassPionChargedSquared);
      fastjet::PseudoJet fourMomentum(particle.px(), particle.py(), particle.pz(), energy);
      fourMomentum.set_user_index(particle.pdgCode());
      fjParticles.emplace_back(fourMomentum);
    }

    if (fjParticles.empty())
      return false; // reject 0-particles events

    // Cluster particles using the the anti-kT algorithm
    fastjet::JetDefinition jetDef(fastjet::antikt_algorithm, cfgRJet);                    // Defining the algorithm to cluster, and the jet radius
    fastjet::AreaDefinition areaDef(fastjet::active_area, fastjet::GhostedAreaSpec(1.0)); // Activate area evaluation, and set area evaluation method
    fastjet::ClusterSequenceArea cs(fjParticles, jetDef, areaDef);                        // Declare the will of applying clustering algorithm with area evaluation to the selected candidates
    std::vector<fastjet::PseudoJet> jets = fastjet::sorted_by_pt(cs.inclusive_jets());

    if (jets.empty())
      return false; // skip events with no reconstructed jets
    auto [rhoPerp, rhoMPerp] = jetutilities::estimateRhoPerpCone(fjParticles, jets[0], cfgRJet);

    // Analyse only leading jet
    const auto& jet = jets[0];
    if (std::fabs(jet.eta()) > cfgEtaJet)
      return false; // Jet must be fully contained in the acceptance

    // Jet pt must be larger than threshold
    auto jetForSub = jet;
    fastjet::PseudoJet jetMinusBkg = backgroundSub.doRhoAreaSub(jetForSub, rhoPerp, rhoMPerp);
    if (jetMinusBkg.pt() < jetPtThreshold)
      return false;

    return true;
  }

  // Check if particle is a physical primary or a decay product of a heavy-flavor hadron
  bool isPhysicalPrimaryOrFromHF(aod::McParticle const& particle, aod::McParticles const& mcParticles)
  {
    // Keep only pi, K, p, e, mu
    int pdg = std::abs(particle.pdgCode());
    if (!(pdg == PDG_t::kPiPlus || pdg == PDG_t::kKPlus || pdg == PDG_t::kProton || pdg == PDG_t::kElectron || pdg == PDG_t::kMuonMinus))
      return false;

    // Constants for identifying heavy-flavor (charm and bottom) content from PDG codes
    static constexpr int KCharmQuark = 4;
    static constexpr int KBottomQuark = 5;
    static constexpr int Hundreds = 100;
    static constexpr int Thousands = 1000;

    // Check if particle is from heavy-flavor decay
    bool fromHF = false;
    if (particle.has_mothers()) {
      auto mother = mcParticles.iteratorAt(particle.mothersIds()[0]);
      int motherPdg = std::abs(mother.pdgCode());
      fromHF = (motherPdg / Hundreds == KCharmQuark || motherPdg / Hundreds == KBottomQuark || motherPdg / Thousands == KCharmQuark || motherPdg / Thousands == KBottomQuark);
    }

    // Select only physical primary particles or from heavy-flavor
    return (particle.isPhysicalPrimary() || fromHF);
  }

  // Track selection criteria for creating jets
  template <typename JetTrack>
  bool passedTrackSelectionForJetReconstruction(const JetTrack& track)
  {
    static constexpr int MinTpcCr = 70;
    static constexpr double MaxChi2Tpc = 4.0;
    static constexpr double MaxChi2Its = 36.0;
    static constexpr double MinPtTrack = 0.1;
    static constexpr double DcaxyMaxTrackPar0 = 0.0105;
    static constexpr double DcaxyMaxTrackPar1 = 0.035;
    static constexpr double DcaxyMaxTrackPar2 = 1.1;
    static constexpr double DcazMaxTrack = 2.0;

    // General part
    if (std::fabs(track.eta()) > cfgEtaJet)
      return false;
    if (track.pt() < MinPtTrack)
      return false;
    if (std::fabs(track.dcaXY()) > (DcaxyMaxTrackPar0 + DcaxyMaxTrackPar1 / std::pow(track.pt(), DcaxyMaxTrackPar2)))
      return false; // DCAxy cut
    if (std::fabs(track.dcaZ()) > DcazMaxTrack)
      return false; // DCAz cut
    // Part relative to ITS
    if (!track.hasITS())
      return false;
    if ((!hasHitITS(track, 1)) && (!hasHitITS(track, 2)) && (!hasHitITS(track, 3)))
      return false; // Has Inner Barrel hit
    if (track.itsChi2NCl() >= MaxChi2Its)
      return false;
    // Part relative to TPC
    if (!track.hasTPC())
      return false;
    if (track.tpcNClsCrossedRows() < MinTpcCr)
      return false;
    if (track.tpcChi2NCl() >= MaxChi2Tpc)
      return false;

    return true;
  }

  template <typename Tcoll, typename Ttrks>
  void fillDataInfo(Tcoll const& collision, Ttrks const& tracks)
  {
    spectra.fill(HIST("hRecVtxZData"), collision.posZ());

    const o2::math_utils::Point3D<float> collVtx{collision.posX(), collision.posY(), collision.posZ()};

    const double bgScalings[5][2]{
      {nuclei::Charges[0] * cfgMomentumScalingBetheBloch->get(0u, 0u) / nuclei::Masses[0], nuclei::Charges[0] * cfgMomentumScalingBetheBloch->get(0u, 1u) / nuclei::Masses[0]},
      {nuclei::Charges[1] * cfgMomentumScalingBetheBloch->get(1u, 0u) / nuclei::Masses[1], nuclei::Charges[1] * cfgMomentumScalingBetheBloch->get(1u, 1u) / nuclei::Masses[1]},
      {nuclei::Charges[2] * cfgMomentumScalingBetheBloch->get(2u, 0u) / nuclei::Masses[2], nuclei::Charges[2] * cfgMomentumScalingBetheBloch->get(2u, 1u) / nuclei::Masses[2]},
      {nuclei::Charges[3] * cfgMomentumScalingBetheBloch->get(3u, 0u) / nuclei::Masses[3], nuclei::Charges[3] * cfgMomentumScalingBetheBloch->get(3u, 1u) / nuclei::Masses[3]},
      {nuclei::Charges[4] * cfgMomentumScalingBetheBloch->get(4u, 0u) / nuclei::Masses[4], nuclei::Charges[4] * cfgMomentumScalingBetheBloch->get(4u, 1u) / nuclei::Masses[4]}};

    int nGloTracks[2]{0, 0}, nTOFTracks[2]{0, 0};

    constexpr float MinMomentumForDeltaP = 0.2f;

    for (const auto& track : tracks) { // start loop over tracks
      if (std::abs(track.eta()) > cfgTrackCut.etaMax ||
          track.tpcInnerParam() < cfgTrackCut.tpcRigidityMin ||
          track.itsNCls() < cfgTrackCut.itsNClusMin ||
          track.tpcNClsFound() < cfgTrackCut.tpcNClsMin ||
          track.tpcNClsCrossedRows() < cfgTrackCut.tpcNCrossedRowsMin ||
          track.tpcChi2NCl() > cfgTrackCut.tpcChi2ClusMax ||
          track.itsChi2NCl() > cfgTrackCut.itsChi2ClusMax) {
        continue;
      }

      double nSigmaIts = static_cast<double>(itsResponse.nSigmaITS<o2::track::PID::Deuteron>(track));
      spectra.fill(HIST("hItsNsigmaDeuteron"), track.pt(), nSigmaIts);

      // ITS Logic for PID Selection
      if (cfgTrackCut.applyItsPid && track.pt() < cfgTrackCut.ptMaxItsPid && (nSigmaIts < cfgTrackCut.nSigmaItsMin || nSigmaIts > cfgTrackCut.nSigmaItsMax)) {
        continue;
      }

      // temporary fix: tpcInnerParam() returns the momentum in all the software tags before
      bool heliumPID = track.pidForTracking() == o2::track::PID::Helium3 || track.pidForTracking() == o2::track::PID::Alpha;
      float correctedTpcInnerParam = (heliumPID && cfgCompensatePIDinTracking) ? track.tpcInnerParam() / 2 : track.tpcInnerParam();

      spectra.fill(HIST("hTpcSignalData"), correctedTpcInnerParam * track.sign(), track.tpcSignal());
      float nSigma[2][5]{
        {-10., -10., -10., -10., -10.},
        {0.f, 0.f, 0.f, 0.f, 0.f}}; /// then we will calibrate the TOF mass for the He3 and Alpha
      const int iC{track.sign() < 0};

      /// Checking if we have outliers in the TPC-TOF correlation
      nGloTracks[iC]++;
      if (track.hasTOF()) {
        nTOFTracks[iC]++;
      }

      bool selectedTPC[5]{false}, goodToAnalyse{false};
      std::array<float, 5> nSigmaTPC{};

      // This part apply a selection on tracks:
      // if the nsigma of the track is less than a certain value, it is accepted
      for (int iS{0}; iS < nuclei::Species; ++iS) { // The first index here is set to 0 because it is TPC analysis
        double expBethe{common::BetheBlochAleph(static_cast<double>(correctedTpcInnerParam * bgScalings[iS][iC]), cfgBetheBlochParams->get(iS, 0u), cfgBetheBlochParams->get(iS, 1u), cfgBetheBlochParams->get(iS, 2u), cfgBetheBlochParams->get(iS, 3u), cfgBetheBlochParams->get(iS, 4u))};
        double expSigma{expBethe * cfgBetheBlochParams->get(iS, 5u)};
        nSigma[0][iS] = static_cast<float>((track.tpcSignal() - expBethe) / expSigma);
        nSigmaTPC[iS] = nSigma[0][iS];
        selectedTPC[iS] = (nSigma[0][iS] > nuclei::pidCuts[0][iS][0] && nSigma[0][iS] < nuclei::pidCuts[0][iS][1]);
        goodToAnalyse = goodToAnalyse || selectedTPC[iS];
        if (selectedTPC[iS] && track.p() > MinMomentumForDeltaP) {
          nuclei::hDeltaP[iC][iS]->Fill(track.p(), 1 - correctedTpcInnerParam / track.p()); // Important: see of there is a shift between track momentum and tpc innerparam
        }
      }
      if (!goodToAnalyse) {
        continue;
      }

      mDcaInfoCov.set(999, 999, 999, 999, 999);
      setTrackParCov(track, mTrackParCov);
      mTrackParCov.setPID(track.pidForTracking());
      std::array<float, 2> dcaInfo{};
      o2::base::Propagator::Instance()->propagateToDCA(collVtx, mTrackParCov, mBz, 2.f, static_cast<o2::base::Propagator::MatCorrType>(cfgMaterialCorrection.value), &dcaInfo);

      float beta{o2::pid::tof::Beta::GetBeta(track)};
      spectra.fill(HIST("hTpcSignalDataSelected"), correctedTpcInnerParam * track.sign(), track.tpcSignal());
      spectra.fill(HIST("hTofSignalData"), correctedTpcInnerParam, beta);
      beta = std::min(1.f - 1.e-6f, std::max(1.e-4f, beta));                       /// sometimes beta > 1 or < 0
      uint16_t flag = static_cast<uint16_t>((track.pidForTracking() & 0xF) << 12); // Store the PID of the track in the 12-15 bit
      std::array<float, 5> tofMasses{-3.f, -3.f, -3.f, -3.f, -3.f};
      bool fillTree{false};
      bool fillDCAHist{false};
      bool correctPV{false};
      bool isSecondary{false};
      bool fromWeakDecay{false};

      if (track.hasTOF()) {
        flag |= kHasTOF;
      }
      if (track.hasTRD()) {
        flag |= kHasTRD;
      }
      if (!collision.selection_bit(o2::aod::evsel::kNoITSROFrameBorder)) {
        flag |= kITSrof;
      }

      // Part for identifying tracks which are compatible to proton, kaons and pions
      bool isCompatibleWithLF{false};
      double nSigmaTpcPion = track.tpcNSigmaPi();
      double nSigmaTpcKaon = track.tpcNSigmaKa();
      double nSigmaTpcProt = track.tpcNSigmaPr();

      if (cfgRemoveTOFtrack && (std::abs(nSigmaTpcPion) < cfgNsigmaTPCvetoLF || std::abs(nSigmaTpcKaon) < cfgNsigmaTPCvetoLF || std::abs(nSigmaTpcProt) < cfgNsigmaTPCvetoLF))
        isCompatibleWithLF = true;

      for (int iS{0}; iS < nuclei::Species; ++iS) {
        bool selectedTOF{false};
        if (std::abs(dcaInfo[1]) > cfgTrackCut.dcaMax->get(iS, 1)) {
          continue;
        }
        ROOT::Math::LorentzVector<ROOT::Math::PtEtaPhiM4D<float>> fvector{mTrackParCov.getPt() * nuclei::Charges[iS], mTrackParCov.getEta(), mTrackParCov.getPhi(), nuclei::Masses[iS]};
        float y{fvector.Rapidity() + cfgCMrapidity};
        for (unsigned int iPID{0}; iPID < nuclei::pidName.size(); ++iPID) { /// 0 TPC, 1 TOF
          if (selectedTPC[iS]) {
            if (iPID && !track.hasTOF()) {
              continue;
            } else if (iPID) {
              selectedTOF = true; /// temporarly skipped
              float charge{nuclei::Charges[iS]};
              tofMasses[iS] = correctedTpcInnerParam * charge * std::sqrt(1.f / (beta * beta) - 1.f) - nuclei::Masses[iS];
            }
            if (!cfgTrackCut.rapidityToggle || (y > cfgTrackCut.rapidityMin && y < cfgTrackCut.rapidityMax)) {
              if (std::abs(nSigmaTPC[iS]) < cfgNsigmaTPCcutDCAhists && (!iPID || std::abs(tofMasses[iS]) < cfgDeltaTOFmassCutDCAhists)) {
                nuclei::hDCAxy[iPID][iS][iC]->Fill(fvector.pt(), dcaInfo[0]);
                nuclei::hDCAz[iPID][iS][iC]->Fill(fvector.pt(), dcaInfo[1]);
              }
              if (iPID && nuclei::hDCAxyTOFmass[iS][iC] && std::abs(nSigmaTPC[iS]) < cfgNsigmaTPCcutTOFhists && !isCompatibleWithLF) {
                nuclei::hDCAxyTOFmass[iS][iC]->Fill(fvector.pt(), dcaInfo[0], tofMasses[iS]);
              }
              if (std::abs(dcaInfo[0]) < cfgTrackCut.dcaMax->get(iS, 0u)) {
                if (!iPID) { /// temporary exclusion of the TOF nsigma PID for the He3 and Alpha
                  nuclei::hNsigma[iPID][iS][iC]->Fill(fvector.pt(), nSigma[iPID][iS]);
                  nuclei::hNsigmaEta[iPID][iS][iC]->Fill(fvector.eta(), fvector.pt(), nSigma[iPID][iS]);
                }
                if (iPID && std::abs(nSigmaTPC[iS]) < cfgNsigmaTPCcutTOFhists && !isCompatibleWithLF) { // Apply nsigmaTPC cut on TOF tracks
                  nuclei::hTOFmass[iS][iC]->Fill(fvector.pt(), tofMasses[iS]);
                  nuclei::hTOFmassEta[iS][iC]->Fill(fvector.eta(), fvector.pt(), tofMasses[iS]);
                  if (nuclei::hTOFmassItsNsigma[iS][iC]) {
                    nuclei::hTOFmassItsNsigma[iS][iC]->Fill(fvector.pt(), tofMasses[iS], nSigmaIts);
                  }
                }
              }
            }
          }
        }
        if (selectedTPC[iS]) {
          if (cfgTreeConfig->get(iS, 1u) && !selectedTOF) {
            continue;
          }
          !fillTree && cfgTreeConfig->get(iS, 0u) ? fillTree = true : fillTree;
          !fillDCAHist && cfgDCAHists->get(iS, iC) ? fillDCAHist = true : fillDCAHist;
          bool setPartFlag = cfgTreeConfig->get(iS, 0u) || cfgDCAHists->get(iS, iC);
          if (setPartFlag) {
            if (cfgDownscaling->get(iS) < 1. && gRandom->Rndm() > cfgDownscaling->get(iS)) {
              continue;
            }
            flag |= BIT(iS);
          }
        }
      }
      if (flag & (kProton | kDeuteron | kTriton | kHe3 | kHe4) || doprocessMC) { /// ignore PID pre-selections for the MC
        if (fillTree) {
          if (flag & kTriton) {
            if (track.pt() < cfgCutPtMinTree || track.pt() > cfgCutPtMaxTree || track.sign() > 0)
              continue;
          }
        }
        nuclei::candidates.emplace_back(NucleusCandidate{
          static_cast<int>(track.globalIndex()), static_cast<int>(track.collisionId()), (1 - 2 * iC) * mTrackParCov.getPt(), mTrackParCov.getEta(), mTrackParCov.getPhi(),
          correctedTpcInnerParam, beta, collision.posZ(), collision.numContrib(), dcaInfo[0], dcaInfo[1], track.tpcSignal(), track.itsChi2NCl(), track.tpcChi2NCl(), track.tofChi2(),
          nSigmaTPC, tofMasses, fillTree, fillDCAHist, correctPV, isSecondary, fromWeakDecay, flag, track.tpcNClsFindable(), static_cast<uint8_t>(track.tpcNClsCrossedRows()), track.itsClusterMap(),
          static_cast<uint8_t>(track.tpcNClsFound()), static_cast<uint8_t>(track.tpcNClsShared()), static_cast<uint8_t>(track.itsNCls()), static_cast<uint32_t>(track.itsClusterSizes())});
      }
    } // end loop over tracks

    nuclei::hGloTOFtracks[0]->Fill(nGloTracks[0], nTOFTracks[0]);
    nuclei::hGloTOFtracks[1]->Fill(nGloTracks[1], nTOFTracks[1]);
  }

  void processData(soa::Join<aod::Collisions, aod::EvSels>::iterator const& collision, TrackCandidates const& tracks, aod::BCsWithTimestamps const&)
  {
    nuclei::candidates.clear();
    if (!eventSelectionWithHisto(collision)) {
      return;
    }

    fillDataInfo(collision, tracks); // Apply selection on track candidates and saving in structure nuclei

    for (size_t i1{0}; i1 < nuclei::candidates.size(); ++i1) {
      auto& c1 = nuclei::candidates[i1];
      if (c1.fillTree) {
        nucleiTable(c1.pt, c1.eta, c1.phi, c1.tpcInnerParam, c1.beta, c1.zVertex, c1.nContrib, c1.dcaXY, c1.dcaZ, c1.tpcSignal, c1.itsChi2, c1.tpcChi2, c1.tofChi2, c1.flags, c1.tpcFindableCls, c1.tpcCrossedRows, c1.itsClsMap, c1.tpcNCls, c1.tpcNClsShared, c1.clusterSizesITS);
      }
      if (c1.fillDCAHist) {
        for (int iS{0}; iS < nuclei::Species; ++iS) {
          if (c1.flags & BIT(iS)) {
            nuclei::hDCAHists[c1.pt < 0][iS]->Fill(std::abs(c1.pt), c1.dcaXY, c1.dcaZ, c1.nSigmaTPC[iS], c1.tofMasses[iS], c1.itsNCls, c1.tpcNCls);
          }
        }
      }
    }
  }
  PROCESS_SWITCH(DeuteronInTriggeredEvents, processData, "Data analysis", true);

  Preslice<TrackCandidates> tracksPerCollisions = aod::track::collisionId;
  Preslice<o2::aod::McParticles> perMcCollision = aod::mcparticle::mcCollisionId;
  void processMC(soa::Join<aod::Collisions, aod::EvSels, aod::McCollisionLabels> const& collisions, aod::McCollisions const& mcCollisions, soa::Join<TrackCandidates, aod::McTrackLabels> const& tracks, aod::McParticles const& particlesMC, aod::BCsWithTimestamps const&)
  {
    nuclei::candidates.clear();

    std::vector<bool> goodCollisions(mcCollisions.size(), false);
    std::vector<uint8_t> eventMask(mcCollisions.size(), 0);

    for (const auto& c : mcCollisions) {

      spectra.fill(HIST("hGenVtxZ"), c.posZ());

      auto mcParticlesPerColl = particlesMC.sliceBy(perMcCollision, c.globalIndex());
      auto& mask = eventMask[c.globalIndex()];

      if (o2::pwglf::isINELgt0mc(mcParticlesPerColl, pdgDB))
        mask |= nuclei::kGenIsINELgt0;

      if (isMCJetTriggered(mcParticlesPerColl, particlesMC))
        mask |= nuclei::kGenIsJetTriggered;
    }

    for (const auto& collision : collisions) {
      if (!eventSelectionWithHisto(collision)) {
        continue;
      }

      // Avoid unwanted memory leaks
      if (!collision.has_mcCollision())
        continue;

      int mcId = collision.mcCollisionId();
      if (mcId < 0 || mcId >= static_cast<int>(eventMask.size()))
        continue;

      const auto& slicedTracks = tracks.sliceBy(tracksPerCollisions, collision.globalIndex());

      if (cfgApplyMCEvSel) {
        if (!isJetTriggered(slicedTracks))
          continue;
      }

      goodCollisions[mcId] = true;
      auto& mask = eventMask[mcId];
      mask |= nuclei::kGenHasRecoEv;

      fillDataInfo(collision, slicedTracks);
    }

    for (const auto& c : mcCollisions) {
      genEventMCSel(eventMask[c.globalIndex()]);
    }

    std::vector<bool> isReconstructed(particlesMC.size(), false);
    for (auto& c : nuclei::candidates) { // o2-linter: disable=const-ref-in-for-loop (candidate is modified in loop)
      auto label = tracks.iteratorAt(c.globalIndex);
      if (label.mcParticleId() < 0 || label.mcParticleId() >= particlesMC.size()) {
        continue;
      }
      auto particle = particlesMC.iteratorAt(label.mcParticleId());
      bool storeIt{false};
      for (int iS{0}; iS < nuclei::Species; ++iS) {
        if (std::abs(particle.pdgCode()) == nuclei::Codes[iS]) {
          if (c.fillTree && !storeIt) {
            nuclei::hMomRes[iS][particle.pdgCode() < 0]->Fill(std::abs(c.pt * nuclei::Charges[iS]), 1. - std::abs(c.pt * nuclei::Charges[iS]) / particle.pt());
            storeIt = cfgTreeConfig->get(iS, 0u) || cfgTreeConfig->get(iS, 1u); /// store only the particles of interest
          }
          auto coll = collisions.iteratorAt(c.collTrackIndex);
          int collMCGlobId = coll.mcCollisionId();
          if (particle.mcCollisionId() == collMCGlobId) {
            c.correctPV = true;
          }
          if (!c.correctPV) {
            c.flags |= kIsAmbiguous;
          }
          if (c.fillDCAHist && cfgDCAHists->get(iS, c.pt < 0)) {
            nuclei::hDCAHists[c.pt < 0][iS]->Fill(std::abs(c.pt), c.dcaXY, c.dcaZ, c.nSigmaTPC[iS], c.tofMasses[iS], c.itsNCls, c.tpcNCls, c.correctPV, c.isSecondary, c.fromWeakDecay);
          }
        }
      }
      if (!storeIt) {
        continue;
      }
      if (particle.y() < cfgTrackCut.rapidityMin || particle.y() > cfgTrackCut.rapidityMax) {
        continue;
      }

      int motherPdgCode = 0;
      float motherDecRadius = -1;
      isReconstructed[particle.globalIndex()] = true;
      if (particle.isPhysicalPrimary()) {
        c.flags |= kIsPhysicalPrimary;
        if (particle.has_mothers()) {
          for (const auto& motherparticle : particle.mothers_as<aod::McParticles>()) {
            if (std::find(nuclei::hfMothCodes.begin(), nuclei::hfMothCodes.end(), std::abs(motherparticle.pdgCode())) != nuclei::hfMothCodes.end()) {
              c.flags |= kIsSecondaryFromWeakDecay;
              motherPdgCode = motherparticle.pdgCode();
              motherDecRadius = std::hypot(particle.vx() - motherparticle.vx(), particle.vy() - motherparticle.vy());
              break;
            }
          }
        }
      } else if (particle.getProcess() == TMCProcess::kPDecay) {
        c.flags |= kIsSecondaryFromWeakDecay;
        for (const auto& motherparticle : particle.mothers_as<aod::McParticles>()) {
          motherPdgCode = motherparticle.pdgCode();
          motherDecRadius = std::hypot(particle.vx() - motherparticle.vx(), particle.vy() - motherparticle.vy());
        }
      } else {
        c.flags |= kIsSecondaryFromMaterial;
      }

      isReconstructed[particle.globalIndex()] = true;
      float absoDecL = computeAbsoDecL(particle);
      nucleiTableMCExtension(c.pt, c.eta, c.phi, c.tpcInnerParam, c.beta, c.zVertex, c.nContrib, c.dcaXY, c.dcaZ, c.tpcSignal, c.itsChi2, c.tpcChi2, c.tofChi2, c.flags, c.tpcFindableCls, c.tpcCrossedRows, c.itsClsMap, c.tpcNCls, c.tpcNClsShared, c.clusterSizesITS, goodCollisions[particle.mcCollisionId()], particle.pt(), particle.eta(), particle.phi(), particle.pdgCode(), motherPdgCode, motherDecRadius, absoDecL, eventMask[particle.mcCollisionId()]);
    }

    int index{0};
    for (const auto& particle : particlesMC) {
      int pdg{std::abs(particle.pdgCode())};
      for (int iS{0}; iS < nuclei::Species; ++iS) {
        if (pdg != nuclei::Codes[iS]) {
          continue;
        }
        if (particle.y() < cfgTrackCut.rapidityMin || particle.y() > cfgTrackCut.rapidityMax) {
          continue;
        }

        uint16_t flags = 0;
        int motherPdgCode = 0;
        float motherDecRadius = -1;
        if (particle.isPhysicalPrimary()) {
          flags |= kIsPhysicalPrimary;
          nuclei::hGenNuclei[iS][particle.pdgCode() < 0]->Fill(particle.pt());
          // antinuclei from B hadrons are classified as physical primaries
          if (particle.has_mothers()) {
            for (const auto& motherparticle : particle.mothers_as<aod::McParticles>()) {
              if (std::find(nuclei::hfMothCodes.begin(), nuclei::hfMothCodes.end(), std::abs(motherparticle.pdgCode())) != nuclei::hfMothCodes.end()) {
                flags |= kIsSecondaryFromWeakDecay;
                motherPdgCode = motherparticle.pdgCode();
                motherDecRadius = std::hypot(particle.vx() - motherparticle.vx(), particle.vy() - motherparticle.vy());
                break;
              }
            }
          }
        } else if (particle.getProcess() == TMCProcess::kPDecay) {
          if (!particle.has_mothers()) {
            continue; // skip secondaries from weak decay without mothers
          }
          flags |= kIsSecondaryFromWeakDecay;
          for (const auto& motherparticle : particle.mothers_as<aod::McParticles>()) {
            motherPdgCode = motherparticle.pdgCode();
            motherDecRadius = std::hypot(particle.vx() - motherparticle.vx(), particle.vy() - motherparticle.vy());
          }
        } else {
          flags |= kIsSecondaryFromMaterial;
        }

        if (!isReconstructed[index] && (cfgTreeConfig->get(iS, 0u) || cfgTreeConfig->get(iS, 1u))) {
          if ((flags & kIsPhysicalPrimary) == 0 && cfgFillGenSecondaries == 0) {
            continue; // skip secondaries if not requested
          }
          if ((flags & (kIsPhysicalPrimary | kIsSecondaryFromWeakDecay)) == 0 && cfgFillGenSecondaries == 1) {
            continue; // skip secondaries from material if not requested
          }
          float absDecL = computeAbsoDecL(particle);
          nucleiTableMCExtension(999., 999., 999., 0., 0., 999., -1, 999., 999., -1, -1, -1, -1, flags, 0, 0, 0, 0, 0, 0, goodCollisions[particle.mcCollisionId()], particle.pt(), particle.eta(), particle.phi(), particle.pdgCode(), motherPdgCode, motherDecRadius, absDecL, eventMask[particle.mcCollisionId()]);
        }
        break;
      }
      index++;
    }
  }
  PROCESS_SWITCH(DeuteronInTriggeredEvents, processMC, "MC analysis", false);

  void processMCasData(soa::Join<aod::Collisions, aod::EvSels, aod::McCollisionLabels> const& collisions, aod::McCollisions const& mcCollisions, soa::Join<TrackCandidates, aod::McTrackLabels> const& tracks, aod::McParticles const& particlesMC, aod::BCsWithTimestamps const&)
  {
    nuclei::candidates.clear();
    std::vector<bool> goodCollisions(mcCollisions.size(), false);

    for (const auto& collision : collisions) {
      if (!eventSelectionWithHisto(collision)) {
        continue;
      }

      // Avoid unwanted memory leaks
      if (!collision.has_mcCollision())
        continue;

      int mcId = collision.mcCollisionId();
      if (mcId < 0 || mcId >= static_cast<int>(mcCollisions.size()))
        continue;

      goodCollisions[collision.mcCollisionId()] = true;
      const auto& slicedTracks = tracks.sliceBy(tracksPerCollisions, collision.globalIndex());
      fillDataInfo(collision, slicedTracks);
    }

    std::vector<bool> isReconstructed(particlesMC.size(), false);
    for (size_t i{0}; i < nuclei::candidates.size(); ++i) {
      auto& c = nuclei::candidates[i];
      if (c.fillTree) {
        auto label = tracks.iteratorAt(c.globalIndex);

        if (label.mcParticleId() < 0 || label.mcParticleId() >= particlesMC.size()) {
          continue;
        }

        auto particle = particlesMC.iteratorAt(label.mcParticleId());

        int motherPdgCode = 0;
        float motherDecRadius = -1;
        isReconstructed[particle.globalIndex()] = true;

        if (particle.isPhysicalPrimary()) {
          c.flags |= kIsPhysicalPrimary;
          if (particle.has_mothers()) {
            for (const auto& motherparticle : particle.mothers_as<aod::McParticles>()) {
              if (std::find(nuclei::hfMothCodes.begin(), nuclei::hfMothCodes.end(), std::abs(motherparticle.pdgCode())) != nuclei::hfMothCodes.end()) {
                c.flags |= kIsSecondaryFromWeakDecay;
                motherPdgCode = motherparticle.pdgCode();
                motherDecRadius = std::hypot(particle.vx() - motherparticle.vx(), particle.vy() - motherparticle.vy());
                break;
              }
            }
          }
        } else if (particle.getProcess() == TMCProcess::kPDecay) {
          c.flags |= kIsSecondaryFromWeakDecay;
          for (const auto& motherparticle : particle.mothers_as<aod::McParticles>()) {
            motherPdgCode = motherparticle.pdgCode();
            motherDecRadius = std::hypot(particle.vx() - motherparticle.vx(), particle.vy() - motherparticle.vy());
          }
        } else {
          c.flags |= kIsSecondaryFromMaterial;
        }

        isReconstructed[particle.globalIndex()] = true;
        float absoDecL = computeAbsoDecL(particle);

        nucleiTableMC(c.pt, c.eta, c.phi, c.tpcInnerParam, c.beta, c.zVertex, c.nContrib, c.dcaXY, c.dcaZ, c.tpcSignal, c.itsChi2, c.tpcChi2, c.tofChi2, c.flags, c.tpcFindableCls, c.tpcCrossedRows, c.itsClsMap, c.tpcNCls, c.tpcNClsShared, c.clusterSizesITS, goodCollisions[particle.mcCollisionId()], particle.pt(), particle.eta(), particle.phi(), particle.pdgCode(), motherPdgCode, motherDecRadius, absoDecL);
      }
    }
  }

  PROCESS_SWITCH(DeuteronInTriggeredEvents, processMCasData, "MC as data analysis", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<DeuteronInTriggeredEvents>(cfgc)};
}
