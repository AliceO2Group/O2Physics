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
// Build hypertriton candidates from V0s and tracks

#include "PWGLF/DataModel/EPCalibrationTables.h"
#include "PWGLF/DataModel/LFHypernucleiTables.h"
#include "PWGLF/Utils/svPoolCreator.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/Core/PID/PIDTOF.h"
#include "Common/Core/RecoDecay.h"
#include "Common/Core/Zorro.h"
#include "Common/Core/ZorroSummary.h"
#include "Common/Core/trackUtilities.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/PIDResponseTOF.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/PhysicsConstants.h>
#include <DCAFitter/DCAFitterN.h>
#include <DataFormatsParameters/GRPMagField.h>
#include <DataFormatsParameters/GRPObject.h>
#include <DetectorsBase/Propagator.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Array2D.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>
#include <MathUtils/BetheBlochAleph.h>
#include <MathUtils/Primitive2D.h>
#include <ReconstructionDataFormats/PID.h>

#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>
#include <TH1.h>
#include <TH2.h>
#include <TPDGCode.h>
#include <TString.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using std::array;

using CollBracket = o2::math_utils::Bracket<int>;
using TracksFull = soa::Join<aod::TracksIU, aod::TracksExtra, aod::TracksCovIU, aod::TOFSignal, aod::TOFEvTime>;
using CollisionsFull = soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0As, aod::CentFT0Cs, aod::CentFT0Ms>;
using CollisionsFullMC = soa::Join<aod::Collisions, aod::McCollisionLabels, aod::EvSels, aod::CentFT0As, aod::CentFT0Cs, aod::CentFT0Ms>;

using CollisionsFullWithFlow = soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0As, aod::CentFT0Cs, aod::CentFT0Ms, aod::FT0Mults, aod::FV0Mults, aod::TPCMults, aod::EPCalibrationTables>;

using McCollisionMults = soa::Join<aod::McCollisions, aod::MultMCExtras>;
using EventCandidatesMC = soa::Join<aod::Collisions, aod::EvSels, aod::McCollisionLabels, aod::CentFT0Ms, aod::CentFT0As, aod::CentFT0Cs, aod::CentFV0As, aod::Mults>;

namespace
{
constexpr double betheBlochDefault[1][6]{{-1.e32, -1.e32, -1.e32, -1.e32, -1.e32, -1.e32}};
constexpr double UseCCDBMagneticFieldThreshold = -990.;
constexpr float MaxAbsVertexZ = 10.f;
constexpr int NumBetheBlochParameters = 5;
static const std::vector<std::string> betheBlochParNames{"p0", "p1", "p2", "p3", "p4", "resolution"};
static const std::vector<std::string> particleName{"He3"};

} // namespace

struct hyperCandidate {
  [[nodiscard]] float recoPtHe3() const { return std::hypot(momHe3[0], momHe3[1]); }
  [[nodiscard]] float recoPhiHe3() const { return std::atan2(momHe3[1], momHe3[0]); }
  [[nodiscard]] float recoEtaHe3() const { return std::asinh(momHe3[2] / recoPtHe3()); }
  [[nodiscard]] float recoPtPi() const { return std::hypot(momPi[0], momPi[1]); }
  [[nodiscard]] float recoPhiPi() const { return std::atan2(momPi[1], momPi[0]); }
  [[nodiscard]] float recoEtaPi() const { return std::asinh(momPi[2] / recoPtPi()); }
  [[nodiscard]] float genPt() const { return std::hypot(gMom[0], gMom[1]); }
  [[nodiscard]] float genPtHe3() const { return std::hypot(gMomHe3[0], gMomHe3[1]); }
  [[nodiscard]] float genPhi() const { return std::atan2(gMom[1], gMom[0]); }
  [[nodiscard]] float genEta() const { return std::asinh(gMom[2] / genPt()); }

  int v0ID = -1;
  int heTrackID = -1;
  int piTrackID = -1;
  float dcaV0dau = -10;
  float cosPA = -10;
  float nSigmaHe3 = -10;
  float he3DCAXY = -10;
  float piDCAXY = -10;
  float momHe3TPC = -10.f;
  float momPiTPC = -10.f;
  std::array<float, 3> momHe3{};
  std::array<float, 3> momPi{};
  std::array<float, 3> decVtx{};
  std::array<float, 3> gMom{};
  std::array<float, 3> gMomHe3{};
  std::array<float, 3> gDecVtx{};
  uint16_t tpcSignalHe3 = 0u;
  uint16_t tpcSignalPi = 0u;
  float tpcChi2He3 = 0.f;
  float itsChi2He3 = 0.f;
  float itsChi2Pi = 0.f;
  float massTOFHe3 = 0.f;
  uint8_t nTPCClustersHe3 = 0u;
  uint8_t nTPCClustersPi = 0u;
  uint8_t nTPCpidClusHe3 = 0u;
  uint8_t nTPCpidClusPi = 0u;
  uint8_t nTPCCrossedRowsHe3 = 0u;
  uint8_t nTPCCrossedRowsPi = 0u;
  uint32_t clusterSizeITSHe3 = 0u;
  uint32_t clusterSizeITSPi = 0u;

  // collision information
  int64_t collisionID = 0;

  bool isMatter = false;
  bool isSignal = false;           // true MC signal
  bool isReco = false;             // true if the candidate is actually reconstructed
  uint8_t isFakeHeOnITSLayer = 0u; // bit map for fake He on ITS layers

  bool isRecoMCCollision = false; // true if the corresponding MC collision has been reconstructed
  bool isSurvEvSelection = false; // true if the corresponding event passed the event selection
  int pdgCode = 0;                // PDG code of the hypernucleus
  uint8_t flags = 0u;             // flags for dughter particles
};

struct HyperRecoTask {

  Produces<aod::DataHypCands> outputDataTable;
  Produces<aod::DataHypCandsFlow> outputDataTableWithFlow;
  Produces<aod::MCHypCands> outputMCTable;
  Produces<aod::MCHypCandsWColl> outputMCTableWithCollID;
  Produces<aod::DataHypCandsWColl> outputDataTableWithCollID;
  Service<o2::ccdb::BasicCCDBManager> ccdb{};
  Zorro zorro;
  OutputObj<ZorroSummary> zorroSummary{"zorroSummary"};

  // PDG codes
  Configurable<int> hyperPdg{"hyperPdg", 1010010030, "PDG code of the hyper-mother (could be 3LamH or 4LamH)"};
  Configurable<int> heDauPdg{"heDauPdg", 1000020030, "PDG code of the helium (could be 3He or 4He)"};
  Configurable<int> piDauPdg{"piDauPdg", 211, "PDG code of pion"};

  // Selection criteria
  Configurable<double> v0CosPaCut{"v0CosPaCut", 0.95, "V0 CosPA"};
  Configurable<float> massWidth{"massWidth", 0.06, "Mass width (GeV/c^2)"};
  Configurable<float> dcaToPvPion{"dcaToPvPion", 0., "DCA to PV pion"};
  Configurable<float> dcaToPvHe{"dcaToPvHe", 0., "DCA to PV helium"};
  Configurable<float> dcaV0Dau{"dcaV0Dau", 1.0, "DCA V0 Daughters"};
  Configurable<float> ptMin{"ptMin", 0.5, "Minimum pT of the hypercandidate"};
  Configurable<float> tpcRigidityMinHe{"tpcRigidityMinHe", 0.2, "Minimum rigidity of the helium candidate"};
  Configurable<float> etaMax{"etaMax", 1., "eta daughter"};
  Configurable<float> nSigmaMaxHe{"nSigmaMaxHe", 5, "helium dEdx cut (n sigma)"};
  Configurable<float> nTPCClusMinHe{"nTPCClusMinHe", 70, "helium NTPC clusters cut"};
  Configurable<float> nTPCClusMinPi{"nTPCClusMinPi", -1., "pion NTPC clusters cut"};
  Configurable<float> nTPCCrossedRowsMinHe{"nTPCCrossedRowsMinHe", 70, "helium minimum crossed rows"};
  Configurable<float> nTPCCrossedRowsMinPi{"nTPCCrossedRowsMinPi", -1., "pion minimum crossed rows"};
  Configurable<bool> mcSignalOnly{"mcSignalOnly", true, "If true, save only signal in MC"};
  Configurable<bool> useLikeSignPairs{"useLikeSignPairs", false, "If true, reconstruct like-sign pairs for background estimation. Does not work with processDataTracked"};
  Configurable<bool> cfgSkimmedProcessing{"cfgSkimmedProcessing", false, "Skimmed dataset processing"};
  Configurable<bool> isEventUsedForEPCalibration{"isEventUsedForEPCalibration", 1, "Event is used for EP calibration"};

  // Define o2 fitter, 2-prong, active memory (no need to redefine per event)
  o2::vertexing::DCAFitterN<2> fitter;
  svPoolCreator svCreator{heDauPdg, PDG_t::kPiPlus};

  // daughter masses
  float he3Mass = o2::constants::physics::MassHelium3;
  float he4Mass = o2::constants::physics::MassAlpha;
  float piMass = o2::constants::physics::MassPionCharged;

  Configurable<bool> useCustomVertexer{"useCustomVertexer", false, "Use custom vertexer"};
  Configurable<bool> skipAmbiTracks{"skipAmbiTracks", false, "Skip ambiguous tracks"};
  Configurable<bool> disableITSROFCut{"disableITSROFCut", false, "Disable ITS ROC cut for event selection"};
  Configurable<float> customVertexerTimeMargin{"customVertexerTimeMargin", 800, "Time margin for custom vertexer (ns)"};
  Configurable<LabeledArray<double>> cfgBetheBlochParams{"cfgBetheBlochParams", {betheBlochDefault[0], 1, 6, particleName, betheBlochParNames}, "TPC Bethe-Bloch parameterisation for He3"};
  Configurable<bool> cfgCompensatePIDinTracking{"cfgCompensatePIDinTracking", true, "If true, divide tpcInnerParam by the electric charge"};
  Configurable<int> cfgMaterialCorrection{"cfgMaterialCorrection", static_cast<int>(o2::base::Propagator::MatCorrType::USEMatCorrNONE), "Type of material correction"};
  Configurable<bool> cfgEvSelkNoSameBunchPileup{"cfgEvSelkNoSameBunchPileup", false, "Rejects collisions which are associated with the same found-by-T0 bunch crossing"};
  Configurable<bool> cfgEvSelkIsGoodZvtxFT0vsPV{"cfgEvSelkIsGoodZvtxFT0vsPV", false, "Verifies the consistency between the primary vertex z position from tracking and the z position of the PV from FT0 timing"};

  // CCDB options
  Configurable<double> dBzInput{"dBzInput", -999, "bz field, -999 is automatic"};
  Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
  Configurable<std::string> grpPath{"grpPath", "GLO/GRP/GRP", "Path of the grp file"};
  Configurable<std::string> grpmagPath{"grpmagPath", "GLO/Config/GRPMagField", "CCDB path of the GRPMagField object"};
  Configurable<std::string> lutPath{"lutPath", "GLO/Param/MatLUT", "Path of the Lut parametrization"};
  Configurable<std::string> geoPath{"geoPath", "GLO/Config/GeometryAligned", "Path of the geometry file"};
  Configurable<std::string> pidPath{"pidPath", "", "Path to the PID response object"};

  // histogram axes
  ConfigurableAxis rigidityBins{"rigidityBins", {200, -10.f, 10.f}, "Binning for rigidity #it{p}^{TPC}/#it{z}"};
  ConfigurableAxis dedxBins{"dedxBins", {1000, 0.f, 1000.f}, "Binning for dE/dx"};
  ConfigurableAxis nSigmaBins{"nSigmaBins", {200, -5.f, 5.f}, "Binning for n sigma"};
  ConfigurableAxis zVtxBins{"zVtxBins", {100, -20.f, 20.f}, "Binning for n sigma"};
  ConfigurableAxis centBins{"centBins", {100, 0.f, 100.f}, "Binning for centrality"};

  // histogram axes for EvtLossMC
  ConfigurableAxis binsImpactPar{"binsImpactPar", {80, 0, 16}, "Binning of the impact parameter axis"};
  ConfigurableAxis binsCent{"binsCent", {10, 0.0, 100.0}, "Binning of the centrality axis"};
  ConfigurableAxis binsPt{"binsPt", {20, 0, 10}, "Binning of the pt"};
  ConfigurableAxis binsFT0CMult{"binsFT0CMult", {500, 0.0f, +500.0f}, "Binning of the FT0C multiplicity"};
  ConfigurableAxis binsMult{"binsMult", {500, 0.0f, +500.0f}, ""};

  // std vector of candidates
  std::vector<hyperCandidate> hyperCandidates;
  // vector to keep track of MC mothers already filled
  std::vector<unsigned int> filledMothers;
  // vector to keep track of the collisions passing the event selection in the MC
  std::vector<int> recoCollisionIds;
  std::vector<bool> isSurvEvSelCollision;
  std::vector<bool> goodCollision;
  std::vector<int> trackedClSize;

  Preslice<aod::V0s> perCollision = o2::aod::v0::collisionId;

  HistogramRegistry qaRegistry{"QA", {}, OutputObjHandlingPolicy::AnalysisObject};

  int mRunNumber = -1;
  float d_bz = 0.f;
  std::array<float, 6> mBBparamsHe{};

  void init(InitContext const&)
  {
    zorroSummary.setObject(zorro.getZorroSummary());

    mRunNumber = 0;
    d_bz = 0;

    ccdb->setURL(ccdbUrl);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
    ccdb->setFatalWhenNull(false);

    fitter.setPropagateToPCA(true);
    fitter.setMaxR(200.);
    fitter.setMinParamChange(1e-3);
    fitter.setMinRelChi2Change(0.9);
    fitter.setMaxDZIni(1e9);
    fitter.setMaxChi2(1e9);
    fitter.setUseAbsDCA(true);
    int mat{static_cast<int>(cfgMaterialCorrection)};
    fitter.setMatCorrType(static_cast<o2::base::Propagator::MatCorrType>(mat));

    svCreator.setPDGs(heDauPdg, piDauPdg);
    svCreator.setTimeMargin(customVertexerTimeMargin);
    if (skipAmbiTracks) {
      svCreator.setSkipAmbiTracks();
    }

    const AxisSpec rigidityAxis{rigidityBins, "#it{p}^{TPC}/#it{z}"};
    const AxisSpec dedxAxis{dedxBins, "d#it{E}/d#it{x}"};
    const AxisSpec nSigma3HeAxis{nSigmaBins, "n_{#sigma}({}^{3}He)"};
    const AxisSpec zVtxAxis{zVtxBins, "z_{vtx} (cm)"};
    const AxisSpec centAxis{centBins, "Centrality"};
    const AxisSpec impactParamAxis{binsImpactPar, "Impact Parameter (b)"};
    const AxisSpec centFT0CAxis{binsCent, "Centrality (FT0C %)"};
    const AxisSpec binsFT0CMultAxis{binsFT0CMult, "FT0C multiplicity"};
    const AxisSpec ptAxis{binsPt, "#it{p}_{T} (GeV/#it{c})"};
    const AxisSpec multAxis = {binsMult, "Multiplicity #eta <0.5"};

    qaRegistry.add<TH2>("hNsigma3HeSel", "; p_{TPC}/z (GeV/#it{c}); n_{#sigma} ({}^{3}He)", HistType::kTH2F, {rigidityAxis, nSigma3HeAxis});
    qaRegistry.add<TH2>("hDeDx3HeSel", ";p_{TPC}/z (GeV/#it{c}); dE/dx", HistType::kTH2F, {rigidityAxis, dedxAxis});
    qaRegistry.add<TH2>("hDeDxTot", ";p_{TPC}/z (GeV/#it{c}); dE/dx", HistType::kTH2F, {rigidityAxis, dedxAxis});
    qaRegistry.add<TH1>("hH3LMassBefSel", ";M (GeV/#it{c}^{2}); ", HistType::kTH1D, {{60, 2.96, 3.04}});
    qaRegistry.add<TH1>("hH3LMassTracked", ";M (GeV/#it{c}^{2}); ", HistType::kTH1D, {{60, 2.96, 3.04}});
    qaRegistry.add<TH1>("hH4LMassBefSel", ";M (GeV/#it{c}^{2}); ", HistType::kTH1D, {{60, 3.76, 3.84}});
    qaRegistry.add<TH1>("hH4LMassTracked", ";M (GeV/#it{c}^{2}); ", HistType::kTH1D, {{60, 3.76, 3.84}});

    const auto hEvents = qaRegistry.add<TH1>("hEvents", ";Events; ", HistType::kTH1D, {{5, -0.5, 4.5}});
    hEvents->GetXaxis()->SetBinLabel(1, "All");
    hEvents->GetXaxis()->SetBinLabel(2, "sel8");
    hEvents->GetXaxis()->SetBinLabel(3, "z_{vtx}");
    hEvents->GetXaxis()->SetBinLabel(4, "kNoSameBunchPileup");
    hEvents->GetXaxis()->SetBinLabel(5, "kIsGoodZvtxFT0vsPV");

    const auto hEventsZorro = qaRegistry.add<TH1>("hEventsZorro", ";Events; ", HistType::kTH1D, {{2, -0.5, 1.5}});
    hEventsZorro->GetXaxis()->SetBinLabel(1, "Zorro before evsel");
    hEventsZorro->GetXaxis()->SetBinLabel(2, "Zorro after evsel");

    if (doprocessMC || doprocessMCWithCollID || doprocessMCTracked) {
      const auto hDecayChannel = qaRegistry.add<TH1>("hDecayChannel", ";Decay channel; ", HistType::kTH1D, {{2, -0.5, 1.5}});
      hDecayChannel->GetXaxis()->SetBinLabel(1, "2-body");
      hDecayChannel->GetXaxis()->SetBinLabel(2, "3-body");
      const auto hIsMatterGen = qaRegistry.add<TH1>("hIsMatterGen", ";; ", HistType::kTH1D, {{2, -0.5, 1.5}});
      hIsMatterGen->GetXaxis()->SetBinLabel(1, "Matter");
      hIsMatterGen->GetXaxis()->SetBinLabel(2, "Antimatter");
      const auto hIsMatterGenTwoBody = qaRegistry.add<TH1>("hIsMatterGenTwoBody", ";; ", HistType::kTH1D, {{2, -0.5, 1.5}});
      hIsMatterGenTwoBody->GetXaxis()->SetBinLabel(1, "Matter");
      hIsMatterGenTwoBody->GetXaxis()->SetBinLabel(2, "Antimatter");
    }
    qaRegistry.add<TH1>("hZvtx", ";z_{vtx} (cm); ", HistType::kTH1D, {{100, -20, 20}});
    qaRegistry.add<TH1>("hCentFT0A", ";Centrality; ", HistType::kTH1D, {{100, 0, 100}});
    qaRegistry.add<TH1>("hCentFT0C", ";Centrality; ", HistType::kTH1D, {{100, 0, 100}});
    qaRegistry.add<TH1>("hCentFT0M", ";Centrality; ", HistType::kTH1D, {{100, 0, 100}});

    if (doprocessEventLossMC) {
      // Infomation for all generated collisions
      const auto hEvtMC = qaRegistry.add<TH1>("QAEvent/hEvtMC", ";; ", HistType::kTH1D, {{3, -0.5, 2.5}});
      hEvtMC->GetXaxis()->SetBinLabel(1, "All gen evts");
      hEvtMC->GetXaxis()->SetBinLabel(2, "Gen evts with al least one reconstructed");
      hEvtMC->GetXaxis()->SetBinLabel(3, "Gen evts with no reconstructed collisions");
      const auto hGenEventsNchEta05 = qaRegistry.add<TH2>("QAEvent/hGenEventsNchEta05", ";;", HistType::kTH2D, {{multAxis}, {2, -0.5f, +1.5f}});
      hGenEventsNchEta05->GetYaxis()->SetBinLabel(1, "All gen. events");
      hGenEventsNchEta05->GetYaxis()->SetBinLabel(2, "Gen evts with at least 1 rec. collisions");
      const auto hGenEventsNchEta08 = qaRegistry.add<TH2>("QAEvent/hGenEventsNchEta08", ";;", HistType::kTH2D, {{multAxis}, {2, -0.5f, +1.5f}});
      hGenEventsNchEta08->GetYaxis()->SetBinLabel(1, "All gen. events");
      hGenEventsNchEta08->GetYaxis()->SetBinLabel(2, "Gen evts with at least 1 rec. collisions");
      qaRegistry.add<TH1>("QAEvent/McColAll/hImpactParamGen", "Impact parameter of generated MC events; Impact Parameter (b); Counts", HistType::kTH1D, {impactParamAxis});
      // Infomation for generated collisions which at least one rec. collision and passed the event selection
      qaRegistry.add<TH1>("QAEvent/McColPassedEvSel/hImpactParamGenOneReco", "Impact parameter of generated MC events with at least one rec. evt and passed the event selection; Impact Parameter (b); Counts", HistType::kTH1D, {impactParamAxis});
      qaRegistry.add<TH1>("QAEvent/McColPassedEvSel/hGenOneRecoCentrality", "Centrality distribution of generated MC events with at least one rec. evt and passed the event selection; Centrality (FT0C %); Counts", HistType::kTH1D, {centFT0CAxis});
      qaRegistry.add<TH2>("QAEvent/McColPassedEvSel/hGenCentralityColvsMultiplicityGenEta05", "Correlation between FT0C centrality and charged particle multiplicity in generated MC events with at least one rec. evt and passed the event selection; Multiplicity #eta <0.5; Counts", HistType::kTH2D, {centFT0CAxis, multAxis});
      qaRegistry.add<TH2>("QAEvent/McColPassedEvSel/hGenCentralityColvsMultiplicityGenEta08", "Correlation between FT0C centrality and charged particle multiplicity in generated MC events with at least one rec. evt and passed the event selection; Multiplicity #eta <0.8; Counts", HistType::kTH2D, {centFT0CAxis, multAxis});
      qaRegistry.add<TH2>("QAEvent/McColPassedEvSel/hGenCentralityColvsImpactParamGen", "Correlation between FT0C centrality and impact parameter in generated MC events with at least one rec. evt and passed the event selection; Multiplicity #eta <0.8; Counts", HistType::kTH2D, {centFT0CAxis, impactParamAxis});
      qaRegistry.add<TH2>("QAEvent/McColPassedEvSel/hGenCentralityColvsFT0Cmultiplicity", "Correlation between FT0C centrality and FT0C multiplicity in generated MC events with at least one rec. evt and passed the event selection; FT0c multiplicity", HistType::kTH2D, {centFT0CAxis, binsFT0CMultAxis});
      // Infomation for all reconstructed collisions passed the event selection (for Event Splitting)
      qaRegistry.add<TH1>("QAEvent/McColAll/hImpactParamReco", "Impact parameter of generated MC events with at least one rec. evt; Impact Parameter (b); Counts", HistType::kTH1D, {impactParamAxis});
      qaRegistry.add<TH1>("QAEvent/McColAll/hRecoCentrality", "Centrality distribution of reconstructed MC events passed the event selection; Centrality (FT0C %); Counts", HistType::kTH1D, {centFT0CAxis});
      qaRegistry.add<TH2>("QAEvent/McColAll/hRecoCentralityColvsMultiplicityRecoEta05", "Correlation between FT0C centrality and charged particle multiplicity in reconstructed MC events passed the event selection; Multiplicity #eta <0.5; Counts", HistType::kTH2D, {centFT0CAxis, multAxis});
      qaRegistry.add<TH2>("QAEvent/McColAll/hRecoCentralityColvsMultiplicityRecoEta08", "Correlation between FT0C centrality and charged particle multiplicity in reconstructed MC events passed the event selection; Multiplicity #eta <0.8; Counts", HistType::kTH2D, {centFT0CAxis, multAxis});
      qaRegistry.add<TH2>("QAEvent/McColAll/hRecoCentralityColvsImpactParamReco", "Correlation between FT0C centrality and impact parameter in reconstructed MC events passed the event selection; Impact Parameter (b); Counts", HistType::kTH2D, {centFT0CAxis, impactParamAxis});
      qaRegistry.add<TH2>("QAEvent/McColAll/hRecoCentralityColvsFT0Cmultiplicity", "Correlation between FT0C centrality and FT0C multiplicity in reconstructed MC events passed the event selection; FT0C (%); FT0c multiplicity", HistType::kTH2D, {centFT0CAxis, binsFT0CMultAxis});
      // Information of generated 3HL in generated events
      qaRegistry.add<TH1>("QAEvent/McCol3HL/hGen3HLBeforeEvtSel", "3HL generated #it{p}_{T} distribution in all gen evt;#it{p}_{T} (GeV/#it{c}); Counts", HistType::kTH1D, {ptAxis});
      qaRegistry.add<TH2>("QAEvent/McCol3HL/hGen3HLvsImpactParameterBeforeEvtSel", "Correlation 3HL generated #it{p}_{T} and impact parameter in all gen evt;#it{p}_{T} (GeV/#it{c}); Impact parameter (b)", HistType::kTH2D, {ptAxis, impactParamAxis});
      qaRegistry.add<TH2>("QAEvent/McCol3HL/hGen3HLvsMultiplicityGenEta05BeforeEvtSel", "Correlation 3HL generated #it{p}_{T} and charged particle multiplicity in all gen evt;#it{p}_{T} (GeV/#it{c}); Multiplicity #eta <0.5", HistType::kTH2D, {ptAxis, multAxis});
      qaRegistry.add<TH2>("QAEvent/McCol3HL/hGen3HLvsMultiplicityGenEta08BeforeEvtSel", "Correlation 3HL generated #it{p}_{T} and charged particle multiplicity in all gen evt;#it{p}_{T} (GeV/#it{c}); Multiplicity #eta <0.8", HistType::kTH2D, {ptAxis, multAxis});
      qaRegistry.add<TH2>("QAEvent/McCol3HL/hGen3HLvsMultiplicityFT0CBeforeEvtSel", "Correlation 3HL generated #it{p}_{T} and FT0C multiplicity in all gen evt;#it{p}_{T} (GeV/#it{c}); FT0C Multiplicity", HistType::kTH2D, {ptAxis, binsFT0CMultAxis});
      // Information of generated 3HL in generated events with at least one rec. event and passed the event selection
      qaRegistry.add<TH1>("QAEvent/McCol3HL/hGen3HLAfterSel", "3HL generated #it{p}_{T} distribution in gen. evts with at least one rec. evt; #it{p}_{T} (GeV/#it{c}); Counts", HistType::kTH1D, {ptAxis});
      qaRegistry.add<TH2>("QAEvent/McCol3HL/hGen3HLvsImpactParameterAfterSel", "Correlation 3HL generated #it{p}_{T} and impact parameter in gen. evts with at least one rec. evt;#it{p}_{T} (GeV/#it{c}); Impact parameter (b)", HistType::kTH2D, {ptAxis, impactParamAxis});
      qaRegistry.add<TH2>("QAEvent/McCol3HL/hGen3HLvsMultiplicityGenEta05AfterSel", "Correlation 3HL generated #it{p}_{T} and charged particle multiplicity in gen. evts with at least one rec. evt;#it{p}_{T} (GeV/#it{c}); Multiplicity #eta <0.5", HistType::kTH2D, {ptAxis, multAxis});
      qaRegistry.add<TH2>("QAEvent/McCol3HL/hGen3HLvsMultiplicityGenEta08AfterSel", "Correlation 3HL generated #it{p}_{T} and charged particle multiplicity in gen. evts with at least one rec. evt;#it{p}_{T} (GeV/#it{c}); Multiplicity #eta <0.8", HistType::kTH2D, {ptAxis, multAxis});
      qaRegistry.add<TH2>("QAEvent/McCol3HL/hGen3HLvsMultiplicityFT0CAfterSel", "Correlation 3HL generated #it{p}_{T} and FT0C multiplicity in gen. evts with at least one rec;#it{p}_{T} (GeV/#it{c}); FT0C Multiplicity", HistType::kTH2D, {ptAxis, binsFT0CMultAxis});
    }
  }

  void initCCDB(aod::BCsWithTimestamps::iterator const& bc)
  {
    if (mRunNumber == bc.runNumber()) {
      return;
    }
    if (cfgSkimmedProcessing) {
      zorro.initCCDB(ccdb.service, bc.runNumber(), bc.timestamp(), "fHe");
      zorro.populateHistRegistry(qaRegistry, bc.runNumber());
    }
    auto run3grp_timestamp = bc.timestamp();

    o2::parameters::GRPObject* grpo = ccdb->getForTimeStamp<o2::parameters::GRPObject>(grpPath, run3grp_timestamp);
    o2::parameters::GRPMagField* grpmag = 0x0;
    if (grpo) {
      o2::base::Propagator::initFieldFromGRP(grpo);
      if (dBzInput < UseCCDBMagneticFieldThreshold) {
        // Fetch magnetic field from ccdb for current collision
        d_bz = grpo->getNominalL3Field();
        LOG(info) << "Retrieved GRP for timestamp " << run3grp_timestamp << " with magnetic field of " << d_bz << " kZG";
      } else {
        d_bz = dBzInput;
      }
    } else {
      grpmag = ccdb->getForTimeStamp<o2::parameters::GRPMagField>(grpmagPath, run3grp_timestamp);
      if (!grpmag) {
        LOG(fatal) << "Got nullptr from CCDB for path " << grpmagPath << " of object GRPMagField and " << grpPath << " of object GRPObject for timestamp " << run3grp_timestamp;
      }
      o2::base::Propagator::initFieldFromGRP(grpmag);
      if (dBzInput < UseCCDBMagneticFieldThreshold) {
        // Fetch magnetic field from ccdb for current collision
        d_bz = std::lround(5.f * grpmag->getL3Current() / 30000.f);
        LOG(info) << "Retrieved GRP for timestamp " << run3grp_timestamp << " with magnetic field of " << d_bz << " kZG";
      } else {
        d_bz = dBzInput;
      }
    }
    if (!pidPath.value.empty()) {
      auto he3pid = ccdb->getForTimeStamp<std::array<float, 6>>(pidPath.value + "_He3", run3grp_timestamp);
      std::copy(he3pid->begin(), he3pid->end(), mBBparamsHe.begin());
    } else {
      for (int i = 0; i < NumBetheBlochParameters; i++) {
        mBBparamsHe[i] = cfgBetheBlochParams->get("He3", Form("p%i", i));
      }
      mBBparamsHe[NumBetheBlochParameters] = cfgBetheBlochParams->get("He3", "resolution");
    }
    fitter.setBz(d_bz);
    mRunNumber = bc.runNumber();
  }

  template <typename T>
  float computeNSigmaHe3(const T& candidate)
  {
    bool heliumPID = candidate.pidForTracking() == o2::track::PID::Helium3 || candidate.pidForTracking() == o2::track::PID::Alpha;
    float correctedTPCinnerParam = (heliumPID && cfgCompensatePIDinTracking) ? candidate.tpcInnerParam() / 2.f : candidate.tpcInnerParam();
    float expTPCSignal = o2::common::BetheBlochAleph(static_cast<float>(correctedTPCinnerParam * 2.f / constants::physics::MassHelium3), mBBparamsHe[0], mBBparamsHe[1], mBBparamsHe[2], mBBparamsHe[3], mBBparamsHe[4]);
    double resoTPC{expTPCSignal * mBBparamsHe[5]};
    return static_cast<float>((candidate.tpcSignal() - expTPCSignal) / resoTPC);
  }

  template <class Tcoll>
  void selectGoodCollisions(const Tcoll& collisions)
  {
    for (const auto& collision : collisions) {
      auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
      initCCDB(bc);
      qaRegistry.fill(HIST("hEvents"), 0.);

      if (!collision.selection_bit(aod::evsel::kNoITSROFrameBorder) && !disableITSROFCut) {
        continue;
      }

      bool zorroSelected = false;
      if (cfgSkimmedProcessing) {
        // accounting done after ITS border cut, to properly correct with the MC
        zorroSelected = zorro.isSelected(collision.template bc_as<aod::BCsWithTimestamps>().globalBC());
        if (zorroSelected) {
          qaRegistry.fill(HIST("hEventsZorro"), 0.);
        }
      }

      if (!collision.selection_bit(aod::evsel::kIsTriggerTVX) || !collision.selection_bit(aod::evsel::kNoTimeFrameBorder)) {
        continue;
      }

      qaRegistry.fill(HIST("hEvents"), 1.);

      if (std::abs(collision.posZ()) > MaxAbsVertexZ) {
        continue;
      }
      qaRegistry.fill(HIST("hEvents"), 2.);

      if (zorroSelected) {
        qaRegistry.fill(HIST("hEventsZorro"), 1.);
      }

      if (cfgEvSelkNoSameBunchPileup) {
        if (!collision.selection_bit(aod::evsel::kNoSameBunchPileup)) {
          continue;
        }
        qaRegistry.fill(HIST("hEvents"), 3.);
      }
      if (cfgEvSelkIsGoodZvtxFT0vsPV) {
        if (!collision.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV)) {
          continue;
        }
        qaRegistry.fill(HIST("hEvents"), 4.);
      }

      goodCollision[collision.globalIndex()] = true;
      qaRegistry.fill(HIST("hZvtx"), collision.posZ());
      qaRegistry.fill(HIST("hCentFT0A"), collision.centFT0A());
      qaRegistry.fill(HIST("hCentFT0C"), collision.centFT0C());
      qaRegistry.fill(HIST("hCentFT0M"), collision.centFT0M());
    }
  }

  template <class Tcoll>
  void selectGoodCollisionsMC(const Tcoll& collisions)
  {
    for (const auto& collision : collisions) {
      auto bc = collision.template bc_as<aod::BCsWithTimestamps>();
      initCCDB(bc);
      qaRegistry.fill(HIST("hEvents"), 0.);
      if (collision.has_mcCollision()) {
        recoCollisionIds[collision.mcCollisionId()] = collision.globalIndex();
      }
      if (!collision.selection_bit(aod::evsel::kIsTriggerTVX) || !collision.selection_bit(aod::evsel::kNoTimeFrameBorder)) {
        continue;
      }

      qaRegistry.fill(HIST("hEvents"), 1.);

      if (std::abs(collision.posZ()) > MaxAbsVertexZ) {
        continue;
      }
      qaRegistry.fill(HIST("hEvents"), 2.);

      if (cfgEvSelkNoSameBunchPileup) {
        if (!collision.selection_bit(aod::evsel::kNoSameBunchPileup)) {
          continue;
        }
        qaRegistry.fill(HIST("hEvents"), 3.);
      }
      if (cfgEvSelkIsGoodZvtxFT0vsPV) {
        if (!collision.selection_bit(aod::evsel::kIsGoodZvtxFT0vsPV)) {
          continue;
        }
        qaRegistry.fill(HIST("hEvents"), 4.);
      }

      if (collision.has_mcCollision()) {
        isSurvEvSelCollision[collision.mcCollisionId()] = true;
      }
      goodCollision[collision.globalIndex()] = true;
      qaRegistry.fill(HIST("hZvtx"), collision.posZ());
      qaRegistry.fill(HIST("hCentFT0A"), collision.centFT0A());
      qaRegistry.fill(HIST("hCentFT0C"), collision.centFT0C());
      qaRegistry.fill(HIST("hCentFT0M"), collision.centFT0M());
    }
  }
  template <class Ttrack, class Tcolls>
  void fillHyperCand(Ttrack& heTrack, Ttrack& piTrack, CollBracket collBracket, const Tcolls& collisions, hyperCandidate& hypCand)
  {

    hypCand.isMatter = heTrack.sign() > 0;
    hypCand.nSigmaHe3 = computeNSigmaHe3(heTrack);
    hypCand.nTPCClustersHe3 = heTrack.tpcNClsFound();
    hypCand.nTPCCrossedRowsHe3 = heTrack.tpcNClsCrossedRows();
    hypCand.tpcSignalHe3 = heTrack.tpcSignal();
    hypCand.nTPCpidClusHe3 = static_cast<int16_t>(heTrack.tpcNClsFindable()) - heTrack.tpcNClsFindableMinusPID();
    hypCand.clusterSizeITSHe3 = heTrack.itsClusterSizes();
    hypCand.nTPCClustersPi = piTrack.tpcNClsFound();
    hypCand.nTPCCrossedRowsPi = piTrack.tpcNClsCrossedRows();
    hypCand.nTPCpidClusPi = static_cast<int16_t>(piTrack.tpcNClsFindable()) - piTrack.tpcNClsFindableMinusPID();
    hypCand.tpcSignalPi = piTrack.tpcSignal();
    hypCand.tpcChi2He3 = heTrack.tpcChi2NCl();
    hypCand.itsChi2He3 = heTrack.itsChi2NCl();
    hypCand.itsChi2Pi = piTrack.itsChi2NCl();
    hypCand.clusterSizeITSPi = piTrack.itsClusterSizes();
    bool heliumPID = heTrack.pidForTracking() == o2::track::PID::Helium3 || heTrack.pidForTracking() == o2::track::PID::Alpha;
    hypCand.momHe3TPC = (heliumPID && cfgCompensatePIDinTracking) ? heTrack.tpcInnerParam() / 2 : heTrack.tpcInnerParam();
    if (hypCand.momHe3TPC < tpcRigidityMinHe) {
      return;
    }
    hypCand.momPiTPC = piTrack.tpcInnerParam();
    qaRegistry.fill(HIST("hDeDxTot"), hypCand.momHe3TPC * heTrack.sign(), heTrack.tpcSignal());
    qaRegistry.fill(HIST("hDeDxTot"), hypCand.momPiTPC * piTrack.sign(), piTrack.tpcSignal());
    hypCand.flags |= static_cast<uint8_t>((heTrack.pidForTracking() & 0xF) << 4);
    hypCand.flags |= static_cast<uint8_t>(piTrack.pidForTracking() & 0xF);
    auto heTrackCov = getTrackParCov(heTrack);
    auto piTrackCov = getTrackParCov(piTrack);

    int nCand = 0;
    try {
      nCand = fitter.process(heTrackCov, piTrackCov);
    } catch (...) {
      LOG(error) << "Exception caught in DCA fitter process call!";
      return;
    }
    if (nCand == 0) {
      return;
    }

    auto& hePropTrack = fitter.getTrack(0);
    auto& piPropTrack = fitter.getTrack(1);
    hePropTrack.getPxPyPzGlo(hypCand.momHe3);
    piPropTrack.getPxPyPzGlo(hypCand.momPi);
    // the momentum has to be multiplied by 2 (charge)
    for (std::size_t i = 0; i < hypCand.momHe3.size(); i++) {
      hypCand.momHe3[i] *= 2;
    }
    float heP2 = hypCand.momHe3[0] * hypCand.momHe3[0] + hypCand.momHe3[1] * hypCand.momHe3[1] + hypCand.momHe3[2] * hypCand.momHe3[2];
    float piP2 = hypCand.momPi[0] * hypCand.momPi[0] + hypCand.momPi[1] * hypCand.momPi[1] + hypCand.momPi[2] * hypCand.momPi[2];
    float he3E = std::sqrt(heP2 + he3Mass * he3Mass);
    float he4E = std::sqrt(heP2 + he4Mass * he4Mass);
    float piE = std::sqrt(piP2 + piMass * piMass);
    float h3lE = he3E + piE;
    float h4lE = he4E + piE;
    std::array<float, 3> hypMom{};
    const auto& vtx = fitter.getPCACandidate();
    for (std::size_t i = 0; i < hypCand.decVtx.size(); i++) {
      hypCand.decVtx[i] = vtx[i];
      hypMom[i] = hypCand.momHe3[i] + hypCand.momPi[i];
    }
    float hypPt = std::hypot(hypMom[0], hypMom[1]);
    if (hypPt < ptMin) {
      return;
    }
    float massH3L = std::sqrt(h3lE * h3lE - hypMom[0] * hypMom[0] - hypMom[1] * hypMom[1] - hypMom[2] * hypMom[2]);
    float massH4L = std::sqrt(h4lE * h4lE - hypMom[0] * hypMom[0] - hypMom[1] * hypMom[1] - hypMom[2] * hypMom[2]);
    bool isHypMass = false;
    if (massH3L > o2::constants::physics::MassHyperTriton - massWidth && massH3L < o2::constants::physics::MassHyperTriton + massWidth) {
      isHypMass = true;
    }
    if (massH4L > o2::constants::physics::MassHyperhydrog4 - massWidth && massH4L < o2::constants::physics::MassHyperhydrog4 + massWidth) {
      isHypMass = true;
    }
    if (!isHypMass) {
      return;
    }

    qaRegistry.fill(HIST("hH3LMassBefSel"), massH3L);
    qaRegistry.fill(HIST("hH4LMassBefSel"), massH4L);
    if (!trackedClSize.empty() && trackedClSize[hypCand.v0ID] > 0) {
      qaRegistry.fill(HIST("hH3LMassTracked"), massH3L);
      qaRegistry.fill(HIST("hH4LMassTracked"), massH4L);
    }

    hypCand.dcaV0dau = std::sqrt(fitter.getChi2AtPCACandidate());
    if (hypCand.dcaV0dau > dcaV0Dau) {
      return;
    }

    // select the collision that maximizes the cosine of the pointing angle
    double cosPAmax = -2;
    unsigned int collIDmax = 0;

    for (int collID = collBracket.getMin(); collID <= collBracket.getMax(); collID++) {
      auto collision = collisions.rawIteratorAt(collID);
      std::array<float, 3> collVtx = {collision.posX(), collision.posY(), collision.posZ()};
      double cosPA = RecoDecay::cpa(collVtx, hypCand.decVtx, hypMom);
      if (cosPA > cosPAmax) {
        cosPAmax = cosPA;
        collIDmax = collID;
      }
    }

    if (!goodCollision[collIDmax]) {
      return;
    }

    if (cosPAmax < v0CosPaCut) {
      return;
    }

    auto collision = collisions.rawIteratorAt(collIDmax);
    std::array<float, 3> primVtx = {collision.posX(), collision.posY(), collision.posZ()};
    for (std::size_t i = 0; i < hypCand.decVtx.size(); i++) {
      hypCand.decVtx[i] = hypCand.decVtx[i] - primVtx[i];
    }

    // if survived all selections, propagate decay daughters to PV
    std::array<float, 2> dcaInfo{};
    o2::base::Propagator::Instance()->propagateToDCABxByBz({collision.posX(), collision.posY(), collision.posZ()}, heTrackCov, 2.f, fitter.getMatCorrType(), &dcaInfo);
    hypCand.he3DCAXY = dcaInfo[0];
    o2::base::Propagator::Instance()->propagateToDCABxByBz({collision.posX(), collision.posY(), collision.posZ()}, piTrackCov, 2.f, fitter.getMatCorrType(), &dcaInfo);
    hypCand.piDCAXY = dcaInfo[0];

    if (std::abs(hypCand.piDCAXY) < dcaToPvPion || std::abs(hypCand.he3DCAXY) < dcaToPvHe) {
      return;
    }

    // finally, fill collision info and push back the candidate
    hypCand.isReco = true;
    hypCand.heTrackID = heTrack.globalIndex();
    hypCand.piTrackID = piTrack.globalIndex();
    hypCand.collisionID = collision.globalIndex();

    if (heTrack.hasTOF()) {
      float beta = o2::pid::tof::Beta::GetBeta(heTrack);
      beta = std::min(1.f - 1.e-6f, std::max(1.e-4f, beta)); /// sometimes beta > 1 or < 0, to be checked
      hypCand.massTOFHe3 = hypCand.momHe3TPC * 2.f * std::sqrt(1.f / (beta * beta) - 1.f);
    }

    qaRegistry.fill(HIST("hDeDx3HeSel"), heTrack.sign() * hypCand.momHe3TPC, heTrack.tpcSignal());
    qaRegistry.fill(HIST("hNsigma3HeSel"), heTrack.sign() * hypCand.momHe3TPC, hypCand.nSigmaHe3);
    hyperCandidates.push_back(hypCand);
  }

  template <class Tcolls, class Ttracks>
  void fillV0s(const Tcolls& collisions, const Ttracks& tracks, aod::V0s const& V0s)
  {
    if (mBBparamsHe[5] < 0) {
      LOG(fatal) << "Bethe-Bloch parameters for He3 not set, please check your CCDB and configuration";
    }
    for (const auto& v0 : V0s) {
      // if(v0.isStandardV0())
      //   continue;
      auto posTrack = tracks.rawIteratorAt(v0.posTrackId());
      auto negTrack = tracks.rawIteratorAt(v0.negTrackId());

      if (std::abs(posTrack.eta()) > etaMax || std::abs(negTrack.eta()) > etaMax) {
        continue;
      }

      // temporary fix: tpcInnhRecoCentralityColvsFT0CmultiplicityerParam() returns the momentum in all the software tags before: https://github.com/AliceO2Group/AliceO2/pull/12521
      auto nSigmaTPCpos = computeNSigmaHe3(posTrack);
      auto nSigmaTPCneg = computeNSigmaHe3(negTrack);
      // ITS only tracks do not have TPC information. TPCnSigma: only lower cut to allow for both hypertriton and hyperhydrogen4 reconstruction
      bool isHe = posTrack.hasTPC() && nSigmaTPCpos > -1 * nSigmaMaxHe;
      bool isAntiHe = negTrack.hasTPC() && nSigmaTPCneg > -1 * nSigmaMaxHe;
      if (!isHe && !isAntiHe) {
        continue;
      }
      auto& heTrack = isHe ? posTrack : negTrack;
      auto& piTrack = isHe ? negTrack : posTrack;
      if (heTrack.tpcNClsFound() < nTPCClusMinHe || piTrack.tpcNClsFound() < nTPCClusMinPi) {
        continue;
      }
      if (heTrack.tpcNClsCrossedRows() < nTPCCrossedRowsMinHe || piTrack.tpcNClsCrossedRows() < nTPCCrossedRowsMinPi) {
        continue;
      }

      hyperCandidate hypCand;
      hypCand.v0ID = v0.globalIndex();

      int collIdx = v0.collision_as<Tcolls>().globalIndex();
      CollBracket collBracket{collIdx, collIdx};

      fillHyperCand(heTrack, piTrack, collBracket, collisions, hypCand);
    }
  }

  template <class Tcolls, class Ttracks>
  void fillCustomV0s(const Tcolls& collisions, const Ttracks& tracks, aod::AmbiguousTracks const& ambiguousTracks, aod::BCsWithTimestamps const& bcs)
  {

    svCreator.clearPools();
    svCreator.fillBC2Coll(collisions, bcs);

    for (const auto& track : tracks) {

      if (std::abs(track.eta()) > etaMax) {
        continue;
      }

      if (!track.hasITS()) {
        continue;
      }

      auto nSigmaHe = computeNSigmaHe3(track);
      bool isHe = nSigmaHe > -1 * nSigmaMaxHe;
      int pdgHypo = isHe ? heDauPdg : PDG_t::kPiPlus;
      // LOG(info) << "ncls found: " << track.tpcNClsFound();
      if (isHe && track.tpcNClsFound() < nTPCClusMinHe) {
        continue;
      }
      if (!isHe && track.tpcNClsFound() < nTPCClusMinPi) {
        continue;
      }
      if (isHe && track.tpcNClsCrossedRows() < nTPCCrossedRowsMinHe) {
        continue;
      }
      if (!isHe && track.tpcNClsCrossedRows() < nTPCCrossedRowsMinPi) {
        continue;
      }

      svCreator.appendTrackCand(track, collisions, pdgHypo, ambiguousTracks, bcs);
    }
    auto& svPool = svCreator.getSVCandPool(collisions, useLikeSignPairs);
    LOG(debug) << "SV pool size: " << svPool.size();

    for (const auto& svCand : svPool) {
      auto heTrack = tracks.rawIteratorAt(svCand.tr0Idx);
      auto piTrack = tracks.rawIteratorAt(svCand.tr1Idx);
      auto collIdxs = svCand.collBracket;
      hyperCandidate hypCand;
      hypCand.v0ID = -1;
      fillHyperCand(heTrack, piTrack, collIdxs, collisions, hypCand);
    }
  }
  void fillMCinfo(aod::McTrackLabels const& trackLabels, aod::McParticles const&)
  {
    for (auto& hypCand : hyperCandidates) { // o2-linter: disable=const-ref-in-for-loop (candidate is enriched with MC information in this loop)
      auto mcLabHe = trackLabels.rawIteratorAt(hypCand.heTrackID);
      auto mcLabPi = trackLabels.rawIteratorAt(hypCand.piTrackID);

      if (mcLabHe.has_mcParticle() && mcLabPi.has_mcParticle()) {
        auto mcTrackHe = mcLabHe.mcParticle_as<aod::McParticles>();
        auto mcTrackPi = mcLabPi.mcParticle_as<aod::McParticles>();
        if (mcTrackHe.has_mothers() && mcTrackPi.has_mothers()) {
          for (const auto& heMother : mcTrackHe.mothers_as<aod::McParticles>()) {
            for (const auto& piMother : mcTrackPi.mothers_as<aod::McParticles>()) {
              if (heMother.globalIndex() != piMother.globalIndex()) {
                continue;
              }
              if (std::abs(mcTrackHe.pdgCode()) != heDauPdg || std::abs(mcTrackPi.pdgCode()) != PDG_t::kPiPlus) {
                continue;
              }
              if (std::abs(heMother.pdgCode()) != hyperPdg) {
                continue;
              }

              auto primVtx = std::array<float, 3>{heMother.vx(), heMother.vy(), heMother.vz()};
              auto secVtx = std::array<float, 3>{mcTrackHe.vx(), mcTrackHe.vy(), mcTrackHe.vz()};
              hypCand.gMom = std::array<float, 3>{heMother.px(), heMother.py(), heMother.pz()};
              hypCand.gMomHe3 = std::array<float, 3>{mcTrackHe.px(), mcTrackHe.py(), mcTrackHe.pz()};
              for (std::size_t i = 0; i < hypCand.gDecVtx.size(); i++) {
                hypCand.gDecVtx[i] = secVtx[i] - primVtx[i];
              }
              hypCand.isSignal = true;
              hypCand.isFakeHeOnITSLayer = mcLabHe.mcMask() & 0x7F; // check if any of the first 7 bits is set
              hypCand.pdgCode = heMother.pdgCode();
              hypCand.isRecoMCCollision = recoCollisionIds[heMother.mcCollisionId()] >= 0;
              hypCand.isSurvEvSelection = isSurvEvSelCollision[heMother.mcCollisionId()];
              filledMothers.push_back(heMother.globalIndex());
            }
          }
        }
      }
    }
  }

  template <bool withCollID, typename... Columns>
  void fillMCCandidate(int64_t collisionId, int64_t heTrackId, int64_t piTrackId, Columns const&... columns)
  {
    if constexpr (withCollID) {
      outputMCTableWithCollID(collisionId, heTrackId, piTrackId, columns...);
    } else {
      outputMCTable(columns...);
    }
  }

  template <bool withCollID>
  void runMC(CollisionsFullMC const& collisions, aod::McCollisions const& mcCollisions, aod::V0s const& V0s, TracksFull const& tracks, aod::AmbiguousTracks const& ambiTracks, aod::BCsWithTimestamps const& bcs, aod::McTrackLabels const& trackLabelsMC, aod::McParticles const& particlesMC)
  {
    filledMothers.clear();
    recoCollisionIds.clear();
    recoCollisionIds.resize(mcCollisions.size(), -1);
    isSurvEvSelCollision.clear();
    isSurvEvSelCollision.resize(mcCollisions.size(), false);
    goodCollision.clear();
    goodCollision.resize(collisions.size(), false);
    hyperCandidates.clear();

    selectGoodCollisionsMC(collisions);
    useCustomVertexer ? fillCustomV0s(collisions, tracks, ambiTracks, bcs) : fillV0s(collisions, tracks, V0s);
    fillMCinfo(trackLabelsMC, particlesMC);
    for (const auto& hypCand : hyperCandidates) {
      auto collision = collisions.rawIteratorAt(hypCand.collisionID);
      if (!hypCand.isSignal && mcSignalOnly) {
        continue;
      }
      int chargeFactor = -1 + 2 * (hypCand.pdgCode > 0);
      float trackedHypClSize = !trackedClSize.empty() ? trackedClSize[hypCand.v0ID] : 0;
      fillMCCandidate<withCollID>(hypCand.collisionID, hypCand.heTrackID, hypCand.piTrackID,
                                  collision.centFT0A(), collision.centFT0C(), collision.centFT0M(),
                                  collision.trackOccupancyInTimeRange(), collision.ft0cOccupancyInTimeRange(),
                                  collision.posX(), collision.posY(), collision.posZ(),
                                  mRunNumber, hypCand.isMatter,
                                  hypCand.recoPtHe3(), hypCand.recoPhiHe3(), hypCand.recoEtaHe3(),
                                  hypCand.recoPtPi(), hypCand.recoPhiPi(), hypCand.recoEtaPi(),
                                  hypCand.decVtx[0], hypCand.decVtx[1], hypCand.decVtx[2],
                                  hypCand.dcaV0dau, hypCand.he3DCAXY, hypCand.piDCAXY,
                                  hypCand.nSigmaHe3, hypCand.nTPCClustersHe3, hypCand.nTPCClustersPi, hypCand.nTPCpidClusHe3, hypCand.nTPCpidClusPi, hypCand.nTPCCrossedRowsHe3, hypCand.nTPCCrossedRowsPi,
                                  hypCand.momHe3TPC, hypCand.momPiTPC, hypCand.tpcSignalHe3, hypCand.tpcSignalPi, hypCand.tpcChi2He3, hypCand.itsChi2He3, hypCand.itsChi2Pi,
                                  hypCand.massTOFHe3,
                                  hypCand.clusterSizeITSHe3, hypCand.clusterSizeITSPi, hypCand.flags, trackedHypClSize,
                                  chargeFactor * hypCand.genPt(), hypCand.genPhi(), hypCand.genEta(), hypCand.genPtHe3(),
                                  hypCand.gDecVtx[0], hypCand.gDecVtx[1], hypCand.gDecVtx[2],
                                  hypCand.isReco, hypCand.isFakeHeOnITSLayer, hypCand.isSignal, hypCand.isRecoMCCollision, hypCand.isSurvEvSelection, 1, 0);
    }

    // now we fill only the signal candidates that were not reconstructed
    for (const auto& mcPart : particlesMC) {

      if (std::abs(mcPart.pdgCode()) != hyperPdg) {
        continue;
      }
      std::array<float, 3> secVtx{0.f, 0.f, 0.f};
      std::array<float, 3> lastDaugVtx{0.f, 0.f, 0.f};
      std::array<float, 3> primVtx = {mcPart.vx(), mcPart.vy(), mcPart.vz()};
      std::array<float, 3> momMother = {mcPart.px(), mcPart.py(), mcPart.pz()};
      std::array<float, 3> momHe3{0.f, 0.f, 0.f};
      bool isHeFound = false;
      int mcProcess = {0};
      for (const auto& mcDaught : mcPart.daughters_as<aod::McParticles>()) {
        if (mcDaught.pdgCode() != PDG_t::kElectron) { // we do not care about delta electrons
          lastDaugVtx = {mcDaught.vx(), mcDaught.vy(), mcDaught.vz()};
          mcProcess = mcDaught.getProcess();
        }
        if (std::abs(mcDaught.pdgCode()) == heDauPdg) {
          secVtx = lastDaugVtx;
          momHe3 = {mcDaught.px(), mcDaught.py(), mcDaught.pz()};
          isHeFound = true;
        }
      }
      if (mcPart.pdgCode() > 0) {
        qaRegistry.fill(HIST("hIsMatterGen"), 0.);
      } else {
        qaRegistry.fill(HIST("hIsMatterGen"), 1.);
      }
      if (!isHeFound) {
        qaRegistry.fill(HIST("hDecayChannel"), 1.);
      }
      qaRegistry.fill(HIST("hDecayChannel"), 0.);
      if (mcPart.pdgCode() > 0) {
        qaRegistry.fill(HIST("hIsMatterGenTwoBody"), 0.);
      } else {
        qaRegistry.fill(HIST("hIsMatterGenTwoBody"), 1.);
      }
      if (std::find(filledMothers.begin(), filledMothers.end(), mcPart.globalIndex()) != std::end(filledMothers)) {
        continue;
      }
      hyperCandidate hypCand;
      hypCand.pdgCode = mcPart.pdgCode();
      hypCand.isRecoMCCollision = recoCollisionIds[mcPart.mcCollisionId()] >= 0;
      hypCand.isSurvEvSelection = isSurvEvSelCollision[mcPart.mcCollisionId()];
      int chargeFactor = -1 + 2 * (hypCand.pdgCode > 0);
      for (std::size_t i = 0; i < hypCand.gDecVtx.size(); i++) {
        hypCand.gDecVtx[i] = (isHeFound ? secVtx[i] : lastDaugVtx[i]) - primVtx[i];
        hypCand.gMom[i] = momMother[i];
        hypCand.gMomHe3[i] = momHe3[i];
      }
      hypCand.heTrackID = -1;
      hypCand.piTrackID = -1;
      hypCand.isSignal = true;

      float centFT0A = -1, centFT0C = -1, centFT0M = -1;
      int trackOccupancyInTimeRange = -1;
      float ft0cOccupancyInTimeRange = -1.f;
      int recoCollisionId = -1;
      if (hypCand.isRecoMCCollision) {
        recoCollisionId = recoCollisionIds[mcPart.mcCollisionId()];
        auto recoCollision = collisions.rawIteratorAt(recoCollisionId);
        centFT0A = recoCollision.centFT0A();
        centFT0C = recoCollision.centFT0C();
        centFT0M = recoCollision.centFT0M();
        trackOccupancyInTimeRange = recoCollision.trackOccupancyInTimeRange();
        ft0cOccupancyInTimeRange = recoCollision.ft0cOccupancyInTimeRange();
      }

      fillMCCandidate<withCollID>(recoCollisionId, -1, -1,
                                  centFT0A, centFT0C, centFT0M,
                                  trackOccupancyInTimeRange, ft0cOccupancyInTimeRange,
                                  primVtx[0], primVtx[1], primVtx[2],
                                  mRunNumber, 0,
                                  -1, -1, -1,
                                  -1, -1, -1,
                                  -1, -1, -1,
                                  -1, -1, -1,
                                  -1, -1, -1, -1, -1, -1, -1,
                                  -1, -1, -1, -1, 0, 0, 0, 0,
                                  -1, -1, -1, false,
                                  chargeFactor * hypCand.genPt(), hypCand.genPhi(), hypCand.genEta(), hypCand.genPtHe3(),
                                  hypCand.gDecVtx[0], hypCand.gDecVtx[1], hypCand.gDecVtx[2],
                                  hypCand.isReco, -1, hypCand.isSignal, hypCand.isRecoMCCollision, hypCand.isSurvEvSelection, isHeFound, mcProcess);
    }
  }

  void processDataTracked(CollisionsFull const& collisions, aod::V0s const& V0s, aod::TrackedV0s const& tV0s, TracksFull const& tracks, aod::AmbiguousTracks const& ambiTracks, aod::BCsWithTimestamps const& bcs)
  {
    trackedClSize.clear();
    trackedClSize.resize(V0s.size(), 0);
    for (const auto& tV0 : tV0s) {
      trackedClSize[tV0.v0Id()] = tV0.itsClsSize();
    }
    processData(collisions, V0s, tracks, ambiTracks, bcs);
  }
  PROCESS_SWITCH(HyperRecoTask, processDataTracked, "Data analysis wit tracked V0s information", false);

  void processData(CollisionsFull const& collisions, aod::V0s const& V0s, TracksFull const& tracks, aod::AmbiguousTracks const& ambiTracks, aod::BCsWithTimestamps const& bcs)
  {
    goodCollision.clear();
    goodCollision.resize(collisions.size(), false);
    hyperCandidates.clear();

    selectGoodCollisions(collisions);
    useCustomVertexer ? fillCustomV0s(collisions, tracks, ambiTracks, bcs) : fillV0s(collisions, tracks, V0s);

    for (const auto& hypCand : hyperCandidates) {
      auto collision = collisions.rawIteratorAt(hypCand.collisionID);
      float trackedHypClSize = !trackedClSize.empty() ? trackedClSize[hypCand.v0ID] : 0;
      outputDataTable(collision.centFT0A(), collision.centFT0C(), collision.centFT0M(),
                      collision.trackOccupancyInTimeRange(), collision.ft0cOccupancyInTimeRange(),
                      collision.posX(), collision.posY(), collision.posZ(),
                      mRunNumber, hypCand.isMatter,
                      hypCand.recoPtHe3(), hypCand.recoPhiHe3(), hypCand.recoEtaHe3(),
                      hypCand.recoPtPi(), hypCand.recoPhiPi(), hypCand.recoEtaPi(),
                      hypCand.decVtx[0], hypCand.decVtx[1], hypCand.decVtx[2],
                      hypCand.dcaV0dau, hypCand.he3DCAXY, hypCand.piDCAXY,
                      hypCand.nSigmaHe3, hypCand.nTPCClustersHe3, hypCand.nTPCClustersPi,
                      hypCand.nTPCpidClusHe3, hypCand.nTPCpidClusPi,
                      hypCand.nTPCCrossedRowsHe3, hypCand.nTPCCrossedRowsPi,
                      hypCand.momHe3TPC, hypCand.momPiTPC, hypCand.tpcSignalHe3, hypCand.tpcSignalPi, hypCand.tpcChi2He3, hypCand.itsChi2He3, hypCand.itsChi2Pi,
                      hypCand.massTOFHe3,
                      hypCand.clusterSizeITSHe3, hypCand.clusterSizeITSPi, hypCand.flags, trackedHypClSize);
    }
  }
  PROCESS_SWITCH(HyperRecoTask, processData, "Data analysis", true);

  void processDataWithFlow(CollisionsFullWithFlow const& collisions, aod::V0s const& V0s, TracksFull const& tracks, aod::AmbiguousTracks const& ambiTracks, aod::BCsWithTimestamps const& bcs)
  {

    goodCollision.clear();
    goodCollision.resize(collisions.size(), false);
    hyperCandidates.clear();

    selectGoodCollisions(collisions);
    useCustomVertexer ? fillCustomV0s(collisions, tracks, ambiTracks, bcs) : fillV0s(collisions, tracks, V0s);

    for (const auto& hypCand : hyperCandidates) {
      auto collision = collisions.rawIteratorAt(hypCand.collisionID);
      if (isEventUsedForEPCalibration && !collision.triggereventep()) {
        return;
      }
      float trackedHypClSize = !trackedClSize.empty() ? trackedClSize[hypCand.v0ID] : 0;
      outputDataTableWithFlow(collision.centFT0A(), collision.centFT0C(), collision.centFT0M(),
                              collision.trackOccupancyInTimeRange(), collision.ft0cOccupancyInTimeRange(),
                              collision.psiFT0A(), collision.multFT0A(),
                              collision.psiFT0C(), collision.multFT0C(), collision.qFT0C(),
                              collision.psiTPC(), collision.multTPC(),
                              collision.posX(), collision.posY(), collision.posZ(),
                              mRunNumber, hypCand.isMatter,
                              hypCand.recoPtHe3(), hypCand.recoPhiHe3(), hypCand.recoEtaHe3(),
                              hypCand.recoPtPi(), hypCand.recoPhiPi(), hypCand.recoEtaPi(),
                              hypCand.decVtx[0], hypCand.decVtx[1], hypCand.decVtx[2],
                              hypCand.dcaV0dau, hypCand.he3DCAXY, hypCand.piDCAXY,
                              hypCand.nSigmaHe3, hypCand.nTPCClustersHe3, hypCand.nTPCClustersPi,
                              hypCand.nTPCpidClusHe3, hypCand.nTPCpidClusPi,
                              hypCand.nTPCCrossedRowsHe3, hypCand.nTPCCrossedRowsPi,
                              hypCand.momHe3TPC, hypCand.momPiTPC, hypCand.tpcSignalHe3, hypCand.tpcSignalPi, hypCand.tpcChi2He3, hypCand.itsChi2He3, hypCand.itsChi2Pi,
                              hypCand.massTOFHe3,
                              hypCand.clusterSizeITSHe3, hypCand.clusterSizeITSPi, hypCand.flags, trackedHypClSize);
    }
  }
  PROCESS_SWITCH(HyperRecoTask, processDataWithFlow, "Data analysis with flow", false);

  void processDataWithCollID(CollisionsFull const& collisions, aod::V0s const& V0s, TracksFull const& tracks, aod::AmbiguousTracks const& ambiTracks, aod::BCsWithTimestamps const& bcs)
  {
    goodCollision.clear();
    goodCollision.resize(collisions.size(), false);
    hyperCandidates.clear();

    selectGoodCollisions(collisions);
    useCustomVertexer ? fillCustomV0s(collisions, tracks, ambiTracks, bcs) : fillV0s(collisions, tracks, V0s);

    for (const auto& hypCand : hyperCandidates) {
      auto collision = collisions.rawIteratorAt(hypCand.collisionID);
      float trackedHypClSize = !trackedClSize.empty() ? trackedClSize[hypCand.v0ID] : 0;
      outputDataTableWithCollID(hypCand.collisionID, hypCand.heTrackID, hypCand.piTrackID,
                                collision.centFT0A(), collision.centFT0C(), collision.centFT0M(),
                                collision.trackOccupancyInTimeRange(), collision.ft0cOccupancyInTimeRange(),
                                collision.posX(), collision.posY(), collision.posZ(),
                                mRunNumber, hypCand.isMatter,
                                hypCand.recoPtHe3(), hypCand.recoPhiHe3(), hypCand.recoEtaHe3(),
                                hypCand.recoPtPi(), hypCand.recoPhiPi(), hypCand.recoEtaPi(),
                                hypCand.decVtx[0], hypCand.decVtx[1], hypCand.decVtx[2],
                                hypCand.dcaV0dau, hypCand.he3DCAXY, hypCand.piDCAXY,
                                hypCand.nSigmaHe3, hypCand.nTPCClustersHe3, hypCand.nTPCClustersPi,
                                hypCand.nTPCpidClusHe3, hypCand.nTPCpidClusPi,
                                hypCand.nTPCCrossedRowsHe3, hypCand.nTPCCrossedRowsPi,
                                hypCand.momHe3TPC, hypCand.momPiTPC, hypCand.tpcSignalHe3, hypCand.tpcSignalPi, hypCand.tpcChi2He3, hypCand.itsChi2He3, hypCand.itsChi2Pi,
                                hypCand.massTOFHe3,
                                hypCand.clusterSizeITSHe3, hypCand.clusterSizeITSPi, hypCand.flags, trackedHypClSize);
    }
  }
  PROCESS_SWITCH(HyperRecoTask, processDataWithCollID, "Data analysis with collision ID", false);

  void processMC(CollisionsFullMC const& collisions, aod::McCollisions const& mcCollisions, aod::V0s const& V0s, TracksFull const& tracks, aod::AmbiguousTracks const& ambiTracks, aod::BCsWithTimestamps const& bcs, aod::McTrackLabels const& trackLabelsMC, aod::McParticles const& particlesMC)
  {
    runMC<false>(collisions, mcCollisions, V0s, tracks, ambiTracks, bcs, trackLabelsMC, particlesMC);
  }
  PROCESS_SWITCH(HyperRecoTask, processMC, "MC analysis", false);

  void processMCWithCollID(CollisionsFullMC const& collisions, aod::McCollisions const& mcCollisions, aod::V0s const& V0s, TracksFull const& tracks, aod::AmbiguousTracks const& ambiTracks, aod::BCsWithTimestamps const& bcs, aod::McTrackLabels const& trackLabelsMC, aod::McParticles const& particlesMC)
  {
    runMC<true>(collisions, mcCollisions, V0s, tracks, ambiTracks, bcs, trackLabelsMC, particlesMC);
  }
  PROCESS_SWITCH(HyperRecoTask, processMCWithCollID, "MC analysis with collision ID", false);

  void processMCTracked(CollisionsFullMC const& collisions, aod::McCollisions const& mcCollisions, aod::V0s const& V0s, aod::TrackedV0s const& tV0s, TracksFull const& tracks, aod::AmbiguousTracks const& ambiTracks, aod::BCsWithTimestamps const& bcs, aod::McTrackLabels const& trackLabelsMC, aod::McParticles const& particlesMC)
  {
    trackedClSize.clear();
    trackedClSize.resize(V0s.size(), 0);
    for (const auto& tV0 : tV0s) {
      trackedClSize[tV0.v0Id()] = tV0.itsClsSize();
    }
    processMC(collisions, mcCollisions, V0s, tracks, ambiTracks, bcs, trackLabelsMC, particlesMC);
  }
  PROCESS_SWITCH(HyperRecoTask, processMCTracked, "MC analysis with tracked V0s", false);

  template <typename CollType>
  bool passEvtSel(const CollType& collision)
  {
    if (!collision.sel8()) {
      return false;
    }

    if ((std::abs(collision.posZ())) > MaxAbsVertexZ) {
      return false;
    }

    if (cfgEvSelkNoSameBunchPileup && !collision.selection_bit(aod::evsel::kNoSameBunchPileup)) {
      return false;
    }

    if (cfgEvSelkIsGoodZvtxFT0vsPV && !collision.selection_bit(o2::aod::evsel::kIsGoodZvtxFT0vsPV)) {
      return false;
    }

    return true;
  }

  void processEventLossMC(McCollisionMults::iterator const& mcCollision, soa::SmallGroups<EventCandidatesMC> const& collisions, aod::McParticles const& GenParticles)
  {
    if (std::abs(mcCollision.posZ()) > MaxAbsVertexZ) {
      return;
    }

    //////////// Event loss estimation via impact parameter and multiplicity by MCFT0C

    // Fill all generated events
    qaRegistry.fill(HIST("QAEvent/hEvtMC"), 0);
    qaRegistry.fill(HIST("QAEvent/McColAll/hImpactParamGen"), mcCollision.impactParameter());
    qaRegistry.fill(HIST("QAEvent/hGenEventsNchEta05"), mcCollision.multMCNParticlesEta05(), 0);
    qaRegistry.fill(HIST("QAEvent/hGenEventsNchEta08"), mcCollision.multMCNParticlesEta08(), 0);

    // Fill generated events with no reconstructed collisions
    if (collisions.size() == 0) {
      qaRegistry.fill(HIST("QAEvent/hEvtMC"), 1);
    }

    // Define the generated events with at least one reconstructed event
    bool atLeastOneRecoEvt = false;
    auto centralityFT0C = -999.;
    int biggestNContribs = -1;

    for (auto const& col : collisions) {
      if (!passEvtSel(col)) {
        continue;
      }
      // In case of multiple reconstructed collisions associated to the same generated one, only consider the one with the biggest number of contributors
      if (biggestNContribs < col.numContrib()) {
        biggestNContribs = col.numContrib();
        centralityFT0C = col.centFT0C();
      }
      atLeastOneRecoEvt = true;
      qaRegistry.fill(HIST("QAEvent/McColAll/hImpactParamReco"), mcCollision.impactParameter());
      qaRegistry.fill(HIST("QAEvent/McColAll/hRecoCentrality"), col.centFT0C());
      qaRegistry.fill(HIST("QAEvent/McColAll/hRecoCentralityColvsMultiplicityRecoEta05"), col.centFT0C(), mcCollision.multMCNParticlesEta05());
      qaRegistry.fill(HIST("QAEvent/McColAll/hRecoCentralityColvsMultiplicityRecoEta08"), col.centFT0C(), mcCollision.multMCNParticlesEta08());
      qaRegistry.fill(HIST("QAEvent/McColAll/hRecoCentralityColvsImpactParamReco"), col.centFT0C(), mcCollision.impactParameter());
      qaRegistry.fill(HIST("QAEvent/McColAll/hRecoCentralityColvsFT0Cmultiplicity"), col.centFT0C(), mcCollision.multMCFT0C());
    }

    if (atLeastOneRecoEvt) {
      qaRegistry.fill(HIST("QAEvent/hEvtMC"), 2);
      qaRegistry.fill(HIST("QAEvent/hGenEventsNchEta05"), mcCollision.multMCNParticlesEta05(), 1);
      qaRegistry.fill(HIST("QAEvent/hGenEventsNchEta08"), mcCollision.multMCNParticlesEta08(), 1);
      qaRegistry.fill(HIST("QAEvent/McColPassedEvSel/hImpactParamGenOneReco"), mcCollision.impactParameter());
      qaRegistry.fill(HIST("QAEvent/McColPassedEvSel/hGenOneRecoCentrality"), centralityFT0C);
      qaRegistry.fill(HIST("QAEvent/McColPassedEvSel/hGenCentralityColvsMultiplicityGenEta05"), centralityFT0C, mcCollision.multMCNParticlesEta05());
      qaRegistry.fill(HIST("QAEvent/McColPassedEvSel/hGenCentralityColvsMultiplicityGenEta08"), centralityFT0C, mcCollision.multMCNParticlesEta08());
      qaRegistry.fill(HIST("QAEvent/McColPassedEvSel/hGenCentralityColvsImpactParamGen"), centralityFT0C, mcCollision.impactParameter());
      qaRegistry.fill(HIST("QAEvent/McColPassedEvSel/hGenCentralityColvsFT0Cmultiplicity"), centralityFT0C, mcCollision.multMCFT0C());
    }
    // Construct the H3L 4-vector based on the generated daugthers identification by PDG
    ROOT::Math::PxPyPzMVector daugh1, daugh2, mother;

    for (const auto& genParticle : GenParticles) {
      if (std::abs(genParticle.y()) > 1) {
        continue;
      }
      if (std::abs(genParticle.pdgCode()) != hyperPdg) {
        continue;
      }

      auto daughters = genParticle.daughters_as<aod::McParticles>();

      bool dauHe3 = false, dauPiMinus = false, dauAntiHe3 = false, dauPiPos = true;

      for (const auto& daughter : daughters) {
        if (daughter.pdgCode() == heDauPdg) {
          dauHe3 = true;
          daugh1 = ROOT::Math::PxPyPzMVector(daughter.px(), daughter.py(), daughter.pz(), he3Mass);
        } else if (daughter.pdgCode() == -piDauPdg) {
          dauPiMinus = true;
          daugh2 = ROOT::Math::PxPyPzMVector(daughter.px(), daughter.py(), daughter.pz(), piMass);
        }
        if (daughter.pdgCode() == -heDauPdg) {
          dauAntiHe3 = true;
          daugh1 = ROOT::Math::PxPyPzMVector(daughter.px(), daughter.py(), daughter.pz(), he3Mass);
        } else if (daughter.pdgCode() == piDauPdg) {
          dauPiPos = true;
          daugh2 = ROOT::Math::PxPyPzMVector(daughter.px(), daughter.py(), daughter.pz(), piMass);
        }
      }
      // Check pairs to avoid wrong charge associations
      if (!((dauHe3 && dauPiMinus) || !(dauAntiHe3 && dauPiPos))) {
        continue;
      }

      mother = daugh1 + daugh2;

      // Fill informations for generated 3HL in all generated events
      qaRegistry.fill(HIST("QAEvent/McCol3HL/hGen3HLBeforeEvtSel"), mother.pt());
      qaRegistry.fill(HIST("QAEvent/McCol3HL/hGen3HLvsImpactParameterBeforeEvtSel"), mother.pt(), mcCollision.impactParameter());
      qaRegistry.fill(HIST("QAEvent/McCol3HL/hGen3HLvsMultiplicityGenEta05BeforeEvtSel"), mother.pt(), mcCollision.multMCNParticlesEta05());
      qaRegistry.fill(HIST("QAEvent/McCol3HL/hGen3HLvsMultiplicityGenEta08BeforeEvtSel"), mother.pt(), mcCollision.multMCNParticlesEta08());
      qaRegistry.fill(HIST("QAEvent/McCol3HL/hGen3HLvsMultiplicityFT0CBeforeEvtSel"), mother.pt(), mcCollision.multMCFT0C());

      // Fill informations for generated 3HL in generated events with at least one reconstructed event
      if (atLeastOneRecoEvt) {
        qaRegistry.fill(HIST("QAEvent/McCol3HL/hGen3HLAfterSel"), mother.pt());
        qaRegistry.fill(HIST("QAEvent/McCol3HL/hGen3HLvsImpactParameterAfterSel"), mother.pt(), mcCollision.impactParameter());
        qaRegistry.fill(HIST("QAEvent/McCol3HL/hGen3HLvsMultiplicityGenEta05AfterSel"), mother.pt(), mcCollision.multMCNParticlesEta05());
        qaRegistry.fill(HIST("QAEvent/McCol3HL/hGen3HLvsMultiplicityGenEta08AfterSel"), mother.pt(), mcCollision.multMCNParticlesEta08());
        qaRegistry.fill(HIST("QAEvent/McCol3HL/hGen3HLvsMultiplicityFT0CAfterSel"), mother.pt(), mcCollision.multMCFT0C());
      }
    }
  }
  PROCESS_SWITCH(HyperRecoTask, processEventLossMC, "Event loss analysis", false);
};

WorkflowSpec
  defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<HyperRecoTask>(cfgc)};
}
