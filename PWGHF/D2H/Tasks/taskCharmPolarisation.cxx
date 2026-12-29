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

/// \file taskCharmPolarisation.cxx
/// \brief Analysis task for non-scalar charm hadron polarisation
///
/// \author F. Grosa (CERN) fabrizio.grosa@cern.ch
/// \author S. Kundu (CERN) sourav.kundu@cern.ch
/// \author M. Faggin (CERN) mattia.faggin@cern.ch
/// \author M. Li (CCNU) mingze.li@cern.ch

#include "PWGHF/Core/CentralityEstimation.h"
#include "PWGHF/Core/DecayChannels.h"
#include "PWGHF/Core/HfHelper.h"
#include "PWGHF/D2H/Utils/utilsFlow.h"
#include "PWGHF/DataModel/CandidateReconstructionTables.h"
#include "PWGHF/DataModel/CandidateSelectionTables.h"
#include "PWGHF/Utils/utilsEvSelHf.h"

#include "Common/Core/EventPlaneHelper.h"
#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/Qvectors.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/runDataProcessing.h>

#include <Math/GenVector/Boost.h>
#include <Math/GenVector/RotationZ.h>
#include <Math/Vector3D.h> // IWYU pragma: keep (do not replace with Math/Vector3Dfwd.h)
#include <Math/Vector3Dfwd.h>
#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>
#include <TH1.h>
#include <TH3.h>
#include <THnSparse.h>
#include <TPDGCode.h>
#include <TRandom3.h>

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <numeric>
#include <string>
#include <unordered_set>
#include <vector>

using namespace o2;
using namespace o2::aod;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::constants::physics;
using namespace o2::hf_centrality;
using namespace o2::hf_occupancy;
using namespace o2::hf_evsel;
using namespace o2::analysis::hf_flow_utils;

namespace o2::aod
{
namespace charm_polarisation
{
enum CosThetaStarType : uint8_t {
  Helicity = 0,
  Production,
  Beam,
  Random,
  EP,
  NTypes
};
enum DecayChannel : uint8_t {
  DstarToDzeroPi = 0,
  LcToPKPi,
  LcToPK0S,
  NChannels
};
enum MassHyposLcToPKPi : uint8_t {
  PKPi = 0,
  PiKP,
  NMassHypoLcToPKPi
};
enum QvecEstimator : uint8_t {
  FV0A = 0,
  FT0M,
  FT0C,
};

/// columns for table to study the Lc->PKPi background
DECLARE_SOA_COLUMN(MassLc, massLc, float);
DECLARE_SOA_COLUMN(PtLc, ptLc, float);
DECLARE_SOA_COLUMN(RapidityLc, rapidityLc, float);
DECLARE_SOA_COLUMN(CosThetaStar, cosThetaStar, float);
DECLARE_SOA_COLUMN(PdgMotherProng0, pdgMotherProng0, int);
DECLARE_SOA_COLUMN(PdgMotherProng1, pdgMotherProng1, int);
DECLARE_SOA_COLUMN(PdgMotherProng2, pdgMotherProng2, int);
DECLARE_SOA_COLUMN(MassKPi, massKPi, float);
DECLARE_SOA_COLUMN(MassKProton, massKProton, float);
DECLARE_SOA_COLUMN(MassPiProton, massPiProton, float);
DECLARE_SOA_COLUMN(BdtBkgScore, bdtBkgScore, float);
DECLARE_SOA_COLUMN(BdtNonPromptScore, bdtNonPromptScore, float);
DECLARE_SOA_COLUMN(IsRealPKPi, isRealPKPi, int8_t);
DECLARE_SOA_COLUMN(IsRealLcPKPi, isRealLcPKPi, int8_t);
DECLARE_SOA_COLUMN(IsReflected, isReflected, int8_t);
DECLARE_SOA_COLUMN(Charge, charge, int8_t);
DECLARE_SOA_COLUMN(Origin, origin, int8_t);

} // namespace charm_polarisation

/// table to study the Lc->PKPi background
DECLARE_SOA_TABLE(HfLcPolBkg, "AOD", "HFLCPOLBKG",
                  charm_polarisation::MassLc,
                  charm_polarisation::PtLc,
                  charm_polarisation::RapidityLc,
                  charm_polarisation::CosThetaStar,
                  charm_polarisation::PdgMotherProng0,
                  charm_polarisation::PdgMotherProng1,
                  charm_polarisation::PdgMotherProng2,
                  charm_polarisation::MassKPi,
                  charm_polarisation::MassKProton,
                  charm_polarisation::MassPiProton,
                  charm_polarisation::BdtBkgScore,
                  charm_polarisation::BdtNonPromptScore,
                  charm_polarisation::IsRealPKPi,
                  charm_polarisation::IsRealLcPKPi,
                  charm_polarisation::IsReflected,
                  charm_polarisation::Charge,
                  charm_polarisation::Origin);

} // namespace o2::aod

struct HfTaskCharmPolarisation {
  Produces<o2::aod::HfLcPolBkg> rowCandLcBkg;

  float bkgRotationAngleStep{0.f};

  uint8_t nMassHypos{0u};

  Configurable<bool> selectionFlagDstarToD0Pi{"selectionFlagDstarToD0Pi", true, "Selection Flag for D* decay to D0 Pi"};
  Configurable<int> selectionFlagLcToPKPi{"selectionFlagLcToPKPi", 1, "Selection Flag for Lc decay to P K Pi"};
  Configurable<int> selectionFlagLcToPK0S{"selectionFlagLcToPK0S", 1, "Selection Flag for Lc decay to P K0S"};

  // Configurable<int> harmonic{"harmonic", 2, "harmonic number"};
  Configurable<int> qVecDetector{"qVecDetector", 2, "Detector for Q vector estimation (FV0A: 0, FT0M: 1, FT0C: 2)"};
  Configurable<int> centEstimator{"centEstimator", 2, "Centrality estimator ((None: 0, FT0C: 2, FT0M: 3))"};
  Configurable<int> centralityMin{"centralityMin", 30, "Minimum centrality (0-100) to be considered in the analysis"};
  Configurable<int> centralityMax{"centralityMax", 50, "Maximum centrality (0-100) to be considered in the analysis"};
  Configurable<int> occEstimator{"occEstimator", 0, "If enabled, replace number of PV contributors with occupancy estimation (0: don't use, 1: ITS, 2: FT0C)"};
  Configurable<bool> activateAxisRotation{"activateAxisRotation", false, "Activate the rotation of the quantisation axis for cos(Theta*) calculation for phi dependence studies"};
  Configurable<float> axisRotationAngle{"axisRotationAngle", 0.f, "Rotation angle of the quantisation axis for cos(Theta*) calculation for phi dependence studies (in rad)"};

  /// activate rotational background
  Configurable<int> nBkgRotations{"nBkgRotations", 0, "Number of rotated copies (background) per each original candidate"};
  Configurable<float> minRotAngleMultByPi{"minRotAngleMultByPi", 5. / 6, "Minimum angle rotation for track rotation, to be multiplied by pi"};
  Configurable<float> maxRotAngleMultByPi{"maxRotAngleMultByPi", 7. / 6, "Maximum angle rotation for track rotation, to be multiplied by pi"};

  // activate study of systematic uncertainties of tracking
  Configurable<bool> activateTrackingSys{"activateTrackingSys", false, "Activate the study of systematic uncertainties of tracking"};

  /// output THnSparses
  Configurable<bool> activateTHnSparseCosThStarHelicity{"activateTHnSparseCosThStarHelicity", true, "Activate the THnSparse with cosThStar w.r.t. helicity axis"};
  Configurable<bool> activateTHnSparseCosThStarProduction{"activateTHnSparseCosThStarProduction", true, "Activate the THnSparse with cosThStar w.r.t. production axis"};
  Configurable<bool> activateTHnSparseCosThStarBeam{"activateTHnSparseCosThStarBeam", true, "Activate the THnSparse with cosThStar w.r.t. beam axis"};
  Configurable<bool> activateTHnSparseCosThStarRandom{"activateTHnSparseCosThStarRandom", true, "Activate the THnSparse with cosThStar w.r.t. random axis"};
  Configurable<bool> activateTHnSparseCosThStarEP{"activateTHnSparseCosThStarEP", false, "Activate the THnSparse with cosThStar w.r.t. reaction plane axis"};
  Configurable<bool> activateTHnSparsePhiAndCosSqStarEP{"activateTHnSparsePhiAndCosSqStarEP", false, "Activate the THnSparse with cos(2PhiStar) and cosSq(ThStar) w.r.t. reaction plane axis"};

  Configurable<bool> activatePartRecoDstar{"activatePartRecoDstar", false, "Activate the study of partly reconstructed D*+ -> D0 (-> KPiPi0) Pi decays"};
  float minInvMass{0.f};
  float maxInvMass{1000.f};
  Configurable<float> ptMinCosPhiCosSqTheta{"ptMinCosPhiCosSqTheta", 10., "Minimum pt to fill the hCosPhiCosSqThetaEP ThnSparse"};

  /// table for Lc->pKpi background studies in MC
  Configurable<int> cosThStarAxisLcPKPiBkgMc{"cosThStarAxisLcPKPiBkgMc", 1, "cos(Theta*) axis for background studies (1 = helicity; 2 = production; 3 = beam; 4 = random)"};

  /// veto conditions for Lc->pKpi analysis
  struct : ConfigurableGroup {
    Configurable<bool> applyLcBkgVeto{"applyLcBkgVeto", false, "Flag to enable the veto on D+ and Ds+ background for Lc->pKpi analysis"};
    /// background from D+->K-pi+pi+
    Configurable<bool> enableLcBkgVetoDplusKPiPi{"enableLcBkgVetoDplusKPiPi", false, "Flag to enable the veto on D+->K-pi+pi+ for Lc->pKpi analysis"};
    Configurable<float> massDplusKPiPiMinVeto{"massDplusKPiPiMinVeto", 1.85, "Min. value for D+->K-pi+pi+ veto"};
    Configurable<float> massDplusKPiPiMaxVeto{"massDplusKPiPiMaxVeto", 1.90, "Max. value for D+->K-pi+pi+ veto"};
    /// background from D+->K+K-pi+
    Configurable<bool> enableLcBkgVetoDplusKKPi{"enableLcBkgVetoDplusKKPi", false, "Flag to enable the veto on D+->K+K-pi+ for Lc->pKpi analysis"};
    Configurable<float> massDplusKKPiMinVeto{"massDplusKKPiMinVeto", 1.85, "Min. value for D+->K+K-pi+ veto"}; // one can use also massDplusKPiPiMinVeto, but this allows more flexibility in analysis
    Configurable<float> massDplusKKPiMaxVeto{"massDplusKKPiMaxVeto", 1.90, "Max. value for D+->K+K-pi+ veto"}; // one can use also massDplusKPiPiMaxVeto, but this allows more flexibility in analysis
    /// background from Ds+->K+K-pi+
    Configurable<bool> enableLcBkgVetoDsKKPi{"enableLcBkgVetoDsKKPi", false, "Flag to enable the veto on Ds+->K+K-pi+ for Lc->pKpi analysis"};
    Configurable<float> massDsKKPiMinVeto{"massDsKKPiMinVeto", 1.94, "Min. value for Ds+->K+K-pi+ veto"};
    Configurable<float> massDsKKPiMaxVeto{"massDsKKPiMaxVeto", 2.00, "Max. value for Ds+->K+K-pi+ veto"};
  } lcBkgVeto;
  struct : ConfigurableGroup {
    /// monitoring histograms (Dalitz plot)
    Configurable<bool> activateTHnLcChannelMonitor{"activateTHnLcChannelMonitor", false, "Flag to switch on the monitoring THnSparse of M2(Kpi), M2(pK), M2(ppi), pt correlation for Lc -> pKpi"};
    ConfigurableAxis configThnAxisInvMass2KPiLcMonitoring{"configThnAxisInvMass2KPiLcMonitoring", {200, 0.3f, 2.3f}, "#it{M}^{2}(K#pi) from #Lambda_{c}^{+} (GeV/#it{c}^{2})"};
    ConfigurableAxis configThnAxisInvMass2PKLcMonitoring{"configThnAxisInvMass2PKLcMonitoring", {320, 2.f, 5.2f}, "#it{M}^{2}(pK) from #Lambda_{c}^{+} (GeV/#it{c}^{2})"};
    ConfigurableAxis configThnAxisInvMass2PPiLcMonitoring{"configThnAxisInvMass2PPiLcMonitoring", {400, 1.f, 5.f}, "#it{M}^{2}(p#pi) from #Lambda_{c}^{+} (GeV/#it{c}^{2})"};

    /// veto conditions on Lc->pKpi signals
    Configurable<bool> applyLcSignalVeto{"applyLcSignalVeto", false, "Flag to enable the veto on Lc->pKpi resonant channels"};
    Configurable<float> mass2PPiLcMinVeto{"mass2PPiLcMinVeto", 1.f, "Min. value for Delta++(<-Lc) mass veto"};
    Configurable<float> mass2PPiLcMaxVeto{"mass2PPiLcMaxVeto", 1.6f, "Max. value for Delta++(<-Lc) mass veto"};

  } lcPKPiChannels;

  /// Monitoring of phi Euler angle
  Configurable<bool> activateTHnEulerPhiMonitor{"activateTHnEulerPhiMonitor", false, "Flag to switch on the monitoring THnSparse vs. Euler angle phi (Lc -> pKpi)"};

  struct : ConfigurableGroup {
    Configurable<float> rapidityCut{"rapidityCut", 999.f, "Max. value of reconstructed candidate rapidity (abs. value)"};
    Configurable<float> ptMinLcPol{"ptMinLcPol", 1.f, "Minimum Lc transverse momentum"};
    Configurable<float> ptMaxLcPol{"ptMaxLcPol", 12.f, "Maximum Lc transverse momentum"};
    Configurable<float> etaMaxProtonLcPol{"etaMaxProtonLcPol", 0.8f, "Maximum absolute proton pseudorapidity"};
    Configurable<float> etaMaxPionLcPol{"etaMaxPionLcPol", 0.8f, "Maximum absolute K0S daughter pseudorapidity"};
    Configurable<float> yMaxK0sLcPol{"yMaxK0sLcPol", 0.8f, "Maximum absolute K0S rapidity"};
    Configurable<float> massWindowK0sLcPol{"massWindowK0sLcPol", 0.015f, "Maximum absolute K0S mass deviation in GeV/c2"};
    Configurable<float> massVetoLambdaLcPol{"massVetoLambdaLcPol", 0.002f, "Lambda and anti-Lambda mass veto window in GeV/c2"};
    Configurable<bool> usePdgMassForLcLongBoost{"usePdgMassForLcLongBoost", false, "Use the PDG Lc mass for the longitudinal polarisation boost"};

    // Longitudinal polarisation corrections.
    Configurable<bool> applyLcLongResolutionCorr{"applyLcLongResolutionCorr", false, "Apply FT0C event-plane resolution correction"};
    Configurable<bool> applyLcLongAcceptanceCorr{"applyLcLongAcceptanceCorr", false, "Apply Lc longitudinal angular acceptance correction"};
    Configurable<std::string> ccdbPathLcLongResolution{"ccdbPathLcLongResolution", "", "CCDB path of the FT0C resolution TH1D"};
    Configurable<std::string> ccdbPathLcLongAcceptancePlus{"ccdbPathLcLongAcceptancePlus", "", "CCDB path of the Lc+ acceptance TH3D (pt,y,centrality)"};
    Configurable<std::string> ccdbPathLcLongAcceptanceMinus{"ccdbPathLcLongAcceptanceMinus", "", "CCDB path of the anti-Lc acceptance TH3D (pt,y,centrality)"};

    // Optional longitudinal polarisation histograms.
    Configurable<bool> fillLcLongRawWithCorrections{"fillLcLongRawWithCorrections", false, "Also fill raw polarisation when corrections are enabled"};
    Configurable<bool> fillLcLongAcceptance{"fillLcLongAcceptance", true, "Fill cos squared theta acceptance calibration"};
    Configurable<bool> fillLcLongSignedCosTheta{"fillLcLongSignedCosTheta", false, "Fill signed cos theta acceptance QA"};
    Configurable<bool> fillLcLongDifferential{"fillLcLongDifferential", false, "Fill polarisation versus event-plane-relative azimuth"};
    Configurable<bool> fillLcLongAcceptanceVsPsi{"fillLcLongAcceptanceVsPsi", false, "Fill azimuth-dependent acceptance QA"};
    Configurable<bool> fillLcLongNullCos{"fillLcLongNullCos", false, "Fill orthogonal cosine null test"};

    // Optional event-level QA and resolution.
    Configurable<bool> fillLcLongEventQA{"fillLcLongEventQA", true, "Fill centrality event-selection QA"};
    Configurable<bool> fillLcLongQvecQA{"fillLcLongQvecQA", false, "Fill Q-vector distributions and calibration moments"};
    Configurable<bool> fillLcLongShiftQA{"fillLcLongShiftQA", false, "Fill residual event-plane Fourier moments"};
    Configurable<int> lcLongMaxShiftOrder{"lcLongMaxShiftOrder", 10, "Maximum residual shift harmonic order"};
    Configurable<bool> fillLcLongResolutionProfiles{"fillLcLongResolutionProfiles", true, "Fill three-subevent resolution profiles"};
  } lcPolCuts;

  SliceCache cache;
  EventPlaneHelper epHelper; // event plane helper
  HfEventSelection hfEvSel;  // event selection and monitoring
  o2::framework::Service<o2::ccdb::BasicCCDBManager> ccdb{};
  // Runs excluded because of missing longpolarisation corrections.
  std::unordered_set<int> lcLongRunsWithoutCorrections;

  using CollisionsWithMcLabels = soa::SmallGroups<soa::Join<aod::Collisions, aod::EvSels, aod::PVMults, aod::McCollisionLabels>>;
  using CollisionsWithMcLabelsAndCent = soa::SmallGroups<soa::Join<aod::Collisions, aod::EvSels, aod::PVMults, aod::McCollisionLabels, aod::CentFT0Ms, aod::CentFT0Cs>>;
  using CollsWithQVecs = soa::Join<aod::Collisions, aod::EvSels, aod::PVMults, aod::QvectorFT0Cs, aod::QvectorFT0As, aod::QvectorFT0Ms, aod::QvectorFV0As, aod::QvectorBPoss, aod::QvectorBNegs, aod::QvectorBTots, aod::CentFT0Ms, aod::CentFT0Cs>;
  using TracksWithMcLabels = soa::Join<aod::Tracks, aod::TracksExtra, aod::McTrackLabels>;
  using TracksWithExtra = soa::Join<aod::Tracks, aod::TracksExtra>;

  using McParticlesDstarMatched = soa::Join<aod::McParticles, aod::HfCandDstarMcGen>;
  using McParticles3ProngMatched = soa::Join<aod::McParticles, aod::HfCand3ProngMcGen>;
  using McParticlesCascadeMatched = soa::Join<aod::McParticles, aod::HfCandCascadeMcGen>;

  using CandDstarWSelFlag = soa::Join<aod::HfCandDstars, aod::HfSelDstarToD0Pi>;
  using CandLcToPKPiWSelFlag = soa::Join<aod::HfCand3Prong, aod::HfSelLc>;
  using CandLcToPK0SWSelFlag = soa::Join<aod::HfCandCascade, aod::HfSelLcToK0sP>;

  using FilteredCandDstarWSelFlag = soa::Filtered<CandDstarWSelFlag>;
  using FilteredCandDstarWSelFlagAndMl = soa::Filtered<soa::Join<CandDstarWSelFlag, aod::HfMlDstarToD0Pi>>;
  using FilteredCandDstarWSelFlagAndMc = soa::Filtered<soa::Join<CandDstarWSelFlag, aod::HfCandDstarMcRec>>;
  using FilteredCandDstarWSelFlagAndMcAndMl = soa::Filtered<soa::Join<CandDstarWSelFlag, aod::HfMlDstarToD0Pi, aod::HfCandDstarMcRec>>;

  using FilteredCandLcToPKPiWSelFlag = soa::Filtered<CandLcToPKPiWSelFlag>;
  using FilteredCandLcToPKPiWSelFlagAndMl = soa::Filtered<soa::Join<CandLcToPKPiWSelFlag, aod::HfMlLcToPKPi>>;
  using FilteredCandLcToPKPiWSelFlagAndMc = soa::Filtered<soa::Join<CandLcToPKPiWSelFlag, aod::HfCand3ProngMcRec>>;
  using FilteredCandLcToPKPiWSelFlagAndMcAndMl = soa::Filtered<soa::Join<CandLcToPKPiWSelFlag, aod::HfCand3ProngMcRec, aod::HfMlLcToPKPi>>;

  using FilteredCandLcToPK0SWSelFlag = soa::Filtered<CandLcToPK0SWSelFlag>;
  using FilteredCandLcToPK0SWSelFlagAndMl = soa::Filtered<soa::Join<CandLcToPK0SWSelFlag, aod::HfMlLcToK0sP>>;
  using FilteredCandLcToPK0SWSelFlagAndMc = soa::Filtered<soa::Join<CandLcToPK0SWSelFlag, aod::HfCandCascadeMcRec>>;
  using FilteredCandLcToPK0SWSelFlagAndMcAndMl = soa::Filtered<soa::Join<CandLcToPK0SWSelFlag, aod::HfCandCascadeMcRec, aod::HfMlLcToK0sP>>;

  Filter filterSelectDstarCandidates = aod::hf_sel_candidate_dstar::isSelDstarToD0Pi == selectionFlagDstarToD0Pi;
  Filter filterSelectLcToPKPiCandidates = (aod::hf_sel_candidate_lc::isSelLcToPKPi >= selectionFlagLcToPKPi) || (aod::hf_sel_candidate_lc::isSelLcToPiKP >= selectionFlagLcToPKPi);
  Filter filterSelectLcToPK0SCandidates = aod::hf_sel_candidate_lc_to_k0s_p::isSelLcToK0sP >= selectionFlagLcToPK0S;

  Preslice<FilteredCandDstarWSelFlag> dstarPerCollision = aod::hf_cand::collisionId;
  Preslice<FilteredCandDstarWSelFlagAndMl> dstarWithMlPerCollision = aod::hf_cand::collisionId;
  Preslice<FilteredCandDstarWSelFlagAndMc> dstarWithMcPerCollision = aod::hf_cand::collisionId;
  Preslice<FilteredCandDstarWSelFlagAndMcAndMl> dstarWithMcAndMlPerCollision = aod::hf_cand::collisionId;

  Preslice<FilteredCandLcToPKPiWSelFlag> lcToPKPiPerCollision = aod::hf_cand::collisionId;
  Preslice<FilteredCandLcToPKPiWSelFlagAndMl> lcToPKPiWithMlPerCollision = aod::hf_cand::collisionId;
  Preslice<FilteredCandLcToPKPiWSelFlagAndMc> lcToPKPiWithMcPerCollision = aod::hf_cand::collisionId;
  Preslice<FilteredCandLcToPKPiWSelFlagAndMcAndMl> lcToPKPiWithMcAndMlPerCollision = aod::hf_cand::collisionId;

  Preslice<FilteredCandLcToPK0SWSelFlag> lcToPK0SPerCollision = aod::hf_cand::collisionId;
  Preslice<FilteredCandLcToPK0SWSelFlagAndMl> lcToPK0SWithMlPerCollision = aod::hf_cand::collisionId;
  Preslice<FilteredCandLcToPK0SWSelFlagAndMc> lcToPK0SWithMcPerCollision = aod::hf_cand::collisionId;
  Preslice<FilteredCandLcToPK0SWSelFlagAndMcAndMl> lcToPK0SWithMcAndMlPerCollision = aod::hf_cand::collisionId;

  PresliceUnsorted<aod::McCollisionLabels> colPerMcCollision = aod::mcparticle::mcCollisionId;

  ConfigurableAxis configTHnAxisEulerPhi{"configTHnAxisEulerPhi", {24, -o2::constants::math::PI, o2::constants::math::PI}, "Euler polar angle #phi"};
  ConfigurableAxis configThnAxisInvMass{"configThnAxisInvMass", {200, 0.139f, 0.179f}, "#it{M} (GeV/#it{c}^{2})"}; // o2-linter: disable=pdg/explicit-mass (false positive)
  ConfigurableAxis configThnAxisPt{"configThnAxisPt", {100, 0.f, 100.f}, "#it{p}_{T} (GeV/#it{c})"};
  ConfigurableAxis configThnAxisY{"configThnAxisY", {20, -1.f, 1.f}, "#it{y}"};
  struct : ConfigurableGroup {
    ConfigurableAxis configThnAxisCosThetaStarHelicity{"configThnAxisCosThetaStarHelicity", {20, -1.f, 1.f}, "cos(#vartheta_{helicity})"};
    ConfigurableAxis configThnAxisCosThetaStarProduction{"configThnAxisCosThetaStarProduction", {20, -1.f, 1.f}, "cos(#vartheta_{production})"};
    ConfigurableAxis configThnAxisCosThetaStarRandom{"configThnAxisCosThetaStarRandom", {20, -1.f, 1.f}, "cos(#vartheta_{random})"};
    ConfigurableAxis configThnAxisCosThetaStarBeam{"configThnAxisCosThetaStarBeam", {20, -1.f, 1.f}, "cos(#vartheta_{beam})"};
    ConfigurableAxis configThnAxisCosThetaStarEP{"configThnAxisCosThetaStarEP", {20, -1.f, 1.f}, "cos(#vartheta_{EP})"};
    ConfigurableAxis configThnAxisCosPhiStarEP{"configThnAxisCosPhiStarEP", {100, -1.f, 1.f}, "cos(2#varphi_{EP})"};
    ConfigurableAxis configThnAxisCosSqThetaStarEP{"configThnAxisCosSqThetaStarEP", {100, 0., 1.f}, "cos^{2}(#vartheta_{EP})"};
    ConfigurableAxis configThnAxisLcLongPzs2{"configThnAxisLcLongPzs2", {401, -1.f, 1.f}, "Raw longitudinal polarisation moment"};
    ConfigurableAxis configThnAxisLcLongCosTheta{"configThnAxisLcLongCosTheta", {201, -1.f, 1.f}, "Signed proton cos(theta*)"};
    ConfigurableAxis configThnAxisLcLongCos2Theta{"configThnAxisLcLongCos2Theta", {100, 0.f, 1.f}, "Proton cos squared(theta*)"};
    ConfigurableAxis configThnAxisLcLongPsiDiff{"configThnAxisLcLongPsiDiff", {24, 0.f, o2::constants::math::TwoPI}, "2(phi-Psi2)"};

    ConfigurableAxis configThnAxisLcLongCorrected{"configThnAxisLcLongCorrected", {4001, -20.f, 20.f}, "Corrected longitudinal estimator before division by alpha"};
    ConfigurableAxis configThnAxisLcLongResoCent{"configThnAxisLcLongResoCent", {100, 0.f, 100.f}, "Lc resolution profile centrality"};
    ConfigurableAxis configThnAxisLcLongQACent{"configThnAxisLcLongQACent", {20, 0.f, 100.f}, "Lc event-plane QA centrality"};
    ConfigurableAxis configThnAxisLcLongQ{"configThnAxisLcLongQ", {400, -2.f, 2.f}, "Lc Q-vector component QA"};
    ConfigurableAxis configThnAxisLcLongPsi{"configThnAxisLcLongPsi", {120, -o2::constants::math::PIHalf, o2::constants::math::PIHalf}, "Lc event-plane angle QA"};
  } angularAxes;

  ConfigurableAxis configThnAxisMlBkg{"configThnAxisMlBkg", {100, 0.f, 1.f}, "ML bkg"};
  ConfigurableAxis configThnAxisInvMassD0{"configThnAxisInvMassD0", {250, 1.65f, 2.15f}, "#it{M}(D^{0}) (GeV/#it{c}^{2})"};                           // only for D*+
  ConfigurableAxis configThnAxisInvMassKPiLc{"configThnAxisInvMassKPiLc", {120, 0.65f, 1.25f}, "#it{M}(K#pi) from #Lambda_{c}^{+} (GeV/#it{c}^{2})"}; // only for Lc+->pKpi
  // ConfigurableAxis configThnAxisMlPrompt{"configThnAxisMlPrompt", {100, 0.f, 1.f}, "ML prompt"};
  ConfigurableAxis configThnAxisMlNonPrompt{"configThnAxisMlNonPrompt", {100, 0.f, 1.f}, "ML non-prompt"};
  ConfigurableAxis configThnAxisCent{"configThnAxisCent", {102, -1.f, 101.f}, "centrality (%)"};
  ConfigurableAxis configThnAxisNumPvContributors{"configThnAxisNumPvContributors", {300, -0.5f, 299.5f}, "num PV contributors"};
  ConfigurableAxis configThnAxisPtB{"configThnAxisPtB", {3000, 0.f, 300.f}, "#it{p}_{T}(B mother) (GeV/#it{c})"};
  ConfigurableAxis configThnAxisAbsEtaTrackMin{"configThnAxisAbsEtaTrackMin", {3, 0.f, 0.3f}, "min |#it{#eta_{track}}|"};
  ConfigurableAxis configThnAxisNumItsClsMin{"configThnAxisNumItsClsMin", {4, 3.5f, 7.5f}, "min #it{N}_{cls ITS}"};
  ConfigurableAxis configThnAxisNumTpcClsMin{"configThnAxisNumTpcClsMin", {3, 79.5f, 140.5f}, "min #it{N}_{cls TPC}"};
  ConfigurableAxis configThnAxisCharge{"configThnAxisCharge", {2, -2.f, 2.f}, "electric charge"};
  ConfigurableAxis configThnAxisCentrality{"configThnAxisCentrality", {100, 0.f, 100.f}, "centrality (%)"};

  HistogramRegistry registry{"registry", {}};

  /// Check the common reconstructed Lc -> pK0S
  /// selections for polarisation in PbPb.
  template <typename TCandidate>
  bool passesLcToPK0SPolSelection(TCandidate const& candidate)
  {
    const auto ptLc = candidate.pt();
    const auto yLc = HfHelper::yLc(candidate);

    // Lc kinematic acceptance
    if (!std::isfinite(ptLc) ||
        !std::isfinite(yLc) ||
        ptLc < lcPolCuts.ptMinLcPol ||
        ptLc >= lcPolCuts.ptMaxLcPol ||
        std::abs(yLc) >= lcPolCuts.rapidityCut) {
      return false;
    }

    // Proton pseudorapidity
    const auto etaProton = RecoDecay::eta(std::array{candidate.pxProng0(), candidate.pyProng0(), candidate.pzProng0()});
    // Positive pion pseudorapidity
    const auto etaPionPos = RecoDecay::eta(std::array{candidate.pxpos(), candidate.pypos(), candidate.pzpos()});
    // Negative pion pseudorapidity
    const auto etaPionNeg = RecoDecay::eta(std::array{candidate.pxneg(), candidate.pyneg(), candidate.pzneg()});
    // K0S rapidity
    const auto yK0s = RecoDecay::y(candidate.pVectorProng1(), MassK0Short);

    // Charged-daughter and K0S acceptance
    if (!std::isfinite(etaProton) ||
        !std::isfinite(etaPionPos) ||
        !std::isfinite(etaPionNeg) ||
        !std::isfinite(yK0s) ||
        std::abs(etaProton) >= lcPolCuts.etaMaxProtonLcPol ||
        std::abs(etaPionPos) >= lcPolCuts.etaMaxPionLcPol ||
        std::abs(etaPionNeg) >= lcPolCuts.etaMaxPionLcPol ||
        std::abs(yK0s) >= lcPolCuts.yMaxK0sLcPol) {
      return false;
    }

    // V0 invariant masses
    const auto massK0s = candidate.mK0Short();
    const auto massLambda = candidate.mLambda();
    const auto massAntiLambda = candidate.mAntiLambda();

    if (!std::isfinite(massK0s) ||
        !std::isfinite(massLambda) ||
        !std::isfinite(massAntiLambda) ||
        massK0s < 0.f ||
        massLambda < 0.f ||
        massAntiLambda < 0.f) {
      return false;
    }

    // K0S mass selection
    if (std::abs(massK0s - MassK0Short) > lcPolCuts.massWindowK0sLcPol) {
      return false;
    }

    // Lambda and anti-Lambda rejection
    if (std::abs(massLambda - MassLambda0) < lcPolCuts.massVetoLambdaLcPol || std::abs(massAntiLambda - MassLambda0) < lcPolCuts.massVetoLambdaLcPol) {
      return false;
    }

    return true;
  }

  void init(InitContext&)
  {
    /// check process functions
    std::array<int, 19> processes = {doprocessDstar, doprocessDstarWithMl, doprocessLcToPKPi, doprocessLcToPKPiWithMl, doprocessDstarMc, doprocessDstarMcWithMl, doprocessLcToPKPiMc, doprocessLcToPKPiMcWithMl, doprocessLcToPKPiBackgroundMcWithMl, doprocessDstarInPbPb, doprocessDstarWithMlInPbPb, doprocessDstarMcInPbPb, doprocessDstarMcWithMlInPbPb, doprocessLcToPK0S, doprocessLcToPK0SWithMl, doprocessLcToPK0SMc, doprocessLcToPK0SMcWithMl, doprocessLcToPK0SInPbPb, doprocessLcToPK0SWithMlInPbPb};
    const int nProcesses = std::accumulate(processes.begin(), processes.end(), 0);
    if (nProcesses > 1) {
      LOGP(fatal, "Only one process function should be enabled at a time, please check your configuration");
    } else if (nProcesses == 0) {
      LOGP(fatal, "No process function enabled");
    }

    const bool isLcPbPbData = doprocessLcToPK0SInPbPb || doprocessLcToPK0SWithMlInPbPb;

    if (isLcPbPbData) {

      if (centralityMin.value < 0 || centralityMax.value > 100 || centralityMin.value >= centralityMax.value) {
        LOGP(fatal, "Invalid Lc longitudinal centrality selection.");
      }
      if (lcPolCuts.applyLcLongResolutionCorr && lcPolCuts.ccdbPathLcLongResolution.value.empty()) {
        LOGP(fatal, "Lc resolution correction requested without a CCDB path.");
      }
      if (lcPolCuts.applyLcLongAcceptanceCorr && (lcPolCuts.ccdbPathLcLongAcceptancePlus.value.empty() || lcPolCuts.ccdbPathLcLongAcceptanceMinus.value.empty())) {
        LOGP(fatal, "Lc acceptance correction requested without both CCDB paths.");
      }
      if (lcPolCuts.applyLcLongResolutionCorr && lcPolCuts.applyLcLongAcceptanceCorr && (lcPolCuts.ccdbPathLcLongResolution.value == lcPolCuts.ccdbPathLcLongAcceptancePlus.value || lcPolCuts.ccdbPathLcLongResolution.value == lcPolCuts.ccdbPathLcLongAcceptanceMinus.value)) {
        LOGP(fatal, "Resolution and acceptance must use different CCDB paths.");
      }

      if (qVecDetector.value != charm_polarisation::QvecEstimator::FT0C || centEstimator.value != CentralityEstimator::FT0C) {
        LOGP(fatal, "The initial Lc PbPb implementation requires FT0C event plane and FT0C centrality.");
      }
      if (nBkgRotations > 0) {
        LOGP(fatal, "Background rotation is not supported for Lc to pK0S PbPb polarisation.");
      }

      if (activateTHnSparseCosThStarHelicity || activateTHnSparseCosThStarProduction || activateTHnSparseCosThStarBeam || activateTHnSparseCosThStarRandom || activateTHnSparseCosThStarEP || activateTHnSparsePhiAndCosSqStarEP || activateTHnEulerPhiMonitor) {
        LOGP(fatal, "Disable the original angular histogram modes when running Lc longitudinal polarisation in PbPb.");
      }
    }

    /// check output THnSparses
    std::array<int, 5> sparses = {activateTHnSparseCosThStarHelicity, activateTHnSparseCosThStarProduction, activateTHnSparseCosThStarBeam, activateTHnSparseCosThStarRandom, activateTHnSparseCosThStarEP};
    if (std::accumulate(sparses.begin(), sparses.end(), 0) == 0 && !isLcPbPbData) {
      LOGP(fatal, "No output THnSparses enabled");
    } else {
      if (activateTHnSparseCosThStarHelicity) {
        LOGP(info, "THnSparse with cosThStar w.r.t. helicity axis active.");
      }
      if (activateTHnSparseCosThStarProduction) {
        LOGP(info, "THnSparse with cosThStar w.r.t. production axis active.");
      }
      if (activateTHnSparseCosThStarBeam) {
        LOGP(info, "THnSparse with cosThStar w.r.t. beam axis active.");
      }
      if (activateTHnSparseCosThStarRandom) {
        LOGP(info, "THnSparse with cosThStar w.r.t. random axis active.");
      }
      if (activateTHnSparseCosThStarEP) {
        LOGP(info, "THnSparse with cosThStar w.r.t. event plane axis active.");
      }
    }

    if (activatePartRecoDstar && !(doprocessDstarMc || doprocessDstarMcWithMl || doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb)) {
      LOGP(fatal, "Check on partly reconstructed D* mesons only possible for processDstarMc and processDstarMcWithMl");
    }

    // check bkg rotation for MC (not supported currently)
    if (nBkgRotations > 0 && (doprocessDstarMc || doprocessDstarMcWithMl || doprocessLcToPKPiMc || doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl || doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb)) {
      LOGP(fatal, "No background rotation supported for MC.");
    }

    bkgRotationAngleStep = (nBkgRotations > 1) ? (maxRotAngleMultByPi - minRotAngleMultByPi) * constants::math::PI / (nBkgRotations - 1) : 0.;

    const AxisSpec thnAxisInvMass{configThnAxisInvMass, "#it{M} (GeV/#it{c}^{2})"};
    const AxisSpec thnAxisInvMassD0{configThnAxisInvMassD0, "#it{M}(D^{0}) (GeV/#it{c}^{2})"};
    const AxisSpec thnAxisInvMassKPiLc{configThnAxisInvMassKPiLc, "#it{M}(K#pi) from #Lambda_{c}^{+} (GeV/#it{c}^{2})"};
    const AxisSpec thnAxisPt{configThnAxisPt, "#it{p}_{T} (GeV/#it{c})"};
    const AxisSpec thnAxisY{configThnAxisY, "#it{y}"};
    const AxisSpec thnAxisCosThetaStarHelicity{angularAxes.configThnAxisCosThetaStarHelicity, "cos(#vartheta_{helicity})"};
    const AxisSpec thnAxisCosThetaStarProduction{angularAxes.configThnAxisCosThetaStarProduction, "cos(#vartheta_{production})"};
    const AxisSpec thnAxisCosThetaStarRandom{angularAxes.configThnAxisCosThetaStarRandom, "cos(#vartheta_{random})"};
    const AxisSpec thnAxisCosThetaStarBeam{angularAxes.configThnAxisCosThetaStarBeam, "cos(#vartheta_{beam})"};
    std::string hAxisName = "Rotated cos(#vartheta_{EP}) with" + std::to_string(axisRotationAngle) + " rad";
    const AxisSpec thnAxisCosThetaStarEP{angularAxes.configThnAxisCosThetaStarEP, activateAxisRotation ? hAxisName.c_str() : "cos(#vartheta_{EP})"}; // reaction plane
    // const AxisSpec thnAxisCosThetaStarEP{configThnAxisCosThetaStarEP, "cos(#vartheta_{EP})"}; // reaction plane
    const AxisSpec thnAxisCosPhiStarEP{angularAxes.configThnAxisCosPhiStarEP, "cos(2#varphi_{EP})"};              // reaction plane
    const AxisSpec thnAxisCosSqThetaStarEP{angularAxes.configThnAxisCosSqThetaStarEP, "cos^{2}(#vartheta_{EP})"}; // reaction plane
    const AxisSpec thnAxisMlBkg{configThnAxisMlBkg, "ML bkg"};
    const AxisSpec thnAxisMlNonPrompt{configThnAxisMlNonPrompt, "ML non-prompt"};
    const AxisSpec thnAxisIsRotatedCandidate{2, -0.5f, 1.5f, "rotated bkg"};
    const AxisSpec thnAxisNumPvContributors{configThnAxisNumPvContributors, (occEstimator > 0) ? "occupancy" : "num PV contributors"};
    const AxisSpec thnAxisPtB{configThnAxisPtB, "#it{p}_{T}(B mother) (GeV/#it{c})"};
    const AxisSpec thnAxisDausAcc{2, -0.5f, 1.5f, "daughters in acceptance"};
    const AxisSpec thnAxisDauToMuons{4, -0.5f, 3.5f, "daughters decayed to muons"};
    const AxisSpec thnAxisResoChannelLc{4, -0.5, 3.5, "0: direct  1,2,3: resonant"}; // 0: direct; 1: Λc± → p± K*; 2: Λc± → Δ(1232)±± K∓; 3: Λc± → Λ(1520) π±
    const AxisSpec thnAxisAbsEtaTrackMin{configThnAxisAbsEtaTrackMin, "min |#it{#eta_{track}}|"};
    const AxisSpec thnAxisNumItsClsMin{configThnAxisNumItsClsMin, "min #it{N}_{cls ITS}"};
    const AxisSpec thnAxisNumTpcClsMin{configThnAxisNumTpcClsMin, "min #it{N}_{cls TPC}"};
    const AxisSpec thnAxisCharge{configThnAxisCharge, "charge"};
    const AxisSpec thnAxisInvMass2KPiLcMonitoring{lcPKPiChannels.configThnAxisInvMass2KPiLcMonitoring, "#it{M}^{2}(K#pi) from #Lambda_{c}^{+} (GeV/#it{c}^{2}"};
    const AxisSpec thnAxisInvMass2PKLcMonitoring{lcPKPiChannels.configThnAxisInvMass2PKLcMonitoring, "#it{M}^{2}(pK) from #Lambda_{c}^{+} (GeV/#it{c}^{2})"};
    const AxisSpec thnAxisInvMass2PPiLcMonitoring{lcPKPiChannels.configThnAxisInvMass2PPiLcMonitoring, "#it{M}^{2}(p#pi) from #Lambda_{c}^{+} (GeV/#it{c}^{2})"};
    const AxisSpec thnAxisTHnAxisEulerPhi{configTHnAxisEulerPhi, "Euler polar angle #phi"};
    const AxisSpec thnAxisCentrality{configThnAxisCentrality, "centrality (%)"};

    auto invMassBins = thnAxisInvMass.binEdges;
    minInvMass = invMassBins.front();
    maxInvMass = invMassBins.back();

    // Histograms for longitudinal Lc polarisation in PbPb
    // Observable-axis sparse histograms for
    // longitudinal Lc polarisation in PbPb.
    if (isLcPbPbData) {

      if (minInvMass >= MassLambdaCPlus || maxInvMass <= MassLambdaCPlus) {
        LOGP(fatal, "Configure an invariant-mass axis containing the nominal Lc mass.");
      }

      // Check coverage of the selected physics phase space.
      auto coversRange = [](const AxisSpec& axis, double lower, double upper) {
        return axis.binEdges.size() >= 2 && axis.binEdges.front() <= lower && axis.binEdges.back() >= upper;
      };
      if (!coversRange(thnAxisCentrality, centralityMin.value, centralityMax.value)) {
        LOGP(fatal, "Lc physics centrality axis does not cover the selected interval.");
      }
      if (!std::isfinite(lcPolCuts.ptMinLcPol.value) || !std::isfinite(lcPolCuts.ptMaxLcPol.value) || lcPolCuts.ptMinLcPol.value < 0.f || lcPolCuts.ptMinLcPol.value >= lcPolCuts.ptMaxLcPol.value ||
          !coversRange(thnAxisPt, lcPolCuts.ptMinLcPol.value, lcPolCuts.ptMaxLcPol.value)) {
        LOGP(fatal, "Invalid Lc pt selection or insufficient histogram coverage.");
      }
      if (!std::isfinite(lcPolCuts.rapidityCut.value) || lcPolCuts.rapidityCut.value <= 0.f) {
        LOGP(fatal, "Invalid Lc rapidity selection.");
      }
      const bool needsRapidityAxis = lcPolCuts.fillLcLongAcceptance || lcPolCuts.fillLcLongSignedCosTheta || lcPolCuts.fillLcLongAcceptanceVsPsi;
      if (needsRapidityAxis && !coversRange(thnAxisY, -lcPolCuts.rapidityCut.value, lcPolCuts.rapidityCut.value)) {
        LOGP(fatal, "Lc acceptance rapidity axis does not cover the selected rapidity range.");
      }

      const AxisSpec axisPzs2{angularAxes.configThnAxisLcLongPzs2, "cos(#theta^{*}) sin(2(#varphi-#Psi_{2}))"};
      const AxisSpec axisCosTheta{angularAxes.configThnAxisLcLongCosTheta, "cos(#theta^{*})"};
      const AxisSpec axisCos2Theta{angularAxes.configThnAxisLcLongCos2Theta, "cos^{2}(#theta^{*})"};
      const AxisSpec axisPsiDiff{angularAxes.configThnAxisLcLongPsiDiff, "2(#varphi-#Psi_{2})"};
      const AxisSpec axisNullCos{angularAxes.configThnAxisLcLongPzs2, "cos(#theta^{*}) cos(2(#varphi-#Psi_{2}))"};
      if (!coversRange(axisPzs2, -1., 1.) || !coversRange(axisCosTheta, -1., 1.) || !coversRange(axisCos2Theta, 0., 1.) || !coversRange(axisPsiDiff, 0., o2::constants::math::TwoPI)) {
        LOGP(fatal, "Lc angular axes must cover their full physical domains.");
      }
      if (doprocessLcToPK0SWithMlInPbPb && (!coversRange(thnAxisMlBkg, 0., 1.) || !coversRange(thnAxisMlNonPrompt, 0., 1.))) {
        LOGP(fatal, "Lc ML histogram axes must cover the full score range.");
      }
      auto addLongHist = [&](const char* name,
                             const char* title,
                             std::vector<AxisSpec> axes) {
        if (doprocessLcToPK0SWithMlInPbPb) {
          axes.push_back(thnAxisMlBkg);
          axes.push_back(thnAxisMlNonPrompt);
        }

        registry.add(name, title, HistType::kTHnSparseF, axes);
      };

      const bool applyCorrections = lcPolCuts.applyLcLongResolutionCorr || lcPolCuts.applyLcLongAcceptanceCorr;
      const bool fillRaw = !applyCorrections || lcPolCuts.fillLcLongRawWithCorrections;
      // Raw longitudinal polarisation.
      if (fillRaw) {
        addLongHist("hLcLongPzs2Raw", "Raw longitudinal polarisation moment", {thnAxisCentrality, thnAxisCharge, thnAxisPt, thnAxisInvMass, axisPzs2});

        if (lcPolCuts.fillLcLongDifferential) {
          addLongHist("hLcLongPzVsPsiRaw", "Raw longitudinal polarisation versus event plane", {thnAxisCentrality, thnAxisCharge, thnAxisPt, thnAxisInvMass, axisCosTheta, axisPsiDiff});
        }
      }
      // Acceptance calibration.
      if (lcPolCuts.fillLcLongAcceptance) {
        addLongHist("hLcLongCos2Theta", "Angular acceptance", {thnAxisCentrality, thnAxisCharge, thnAxisY, thnAxisPt, thnAxisInvMass, axisCos2Theta});
      }
      // Signed angular distribution.
      if (lcPolCuts.fillLcLongSignedCosTheta) {
        addLongHist("hLcLongCosTheta", "Signed proton angular distribution", {thnAxisCentrality, thnAxisCharge, thnAxisY, thnAxisPt, thnAxisInvMass, axisCosTheta});
      }
      // Azimuth-dependent acceptance.
      if (lcPolCuts.fillLcLongAcceptanceVsPsi) {
        addLongHist("hLcLongCos2ThetaVsPsi", "Angular acceptance versus event plane", {thnAxisCentrality, thnAxisCharge, thnAxisY, thnAxisPt, thnAxisInvMass, axisCos2Theta, axisPsiDiff});
      }
      // Orthogonal null test.
      if (lcPolCuts.fillLcLongNullCos) {
        addLongHist("hLcLongNullCos", "Orthogonal cosine moment", {thnAxisCentrality, thnAxisCharge, thnAxisPt, thnAxisInvMass, axisNullCos});
      }
      // Corrected longitudinal polarisation.
      if (applyCorrections) {
        const AxisSpec axisCorrected{angularAxes.configThnAxisLcLongCorrected, "Corrected angular estimator before division by #alpha"};
        addLongHist("hLcLongPzs2", "Corrected longitudinal Fourier estimator", {thnAxisCentrality, thnAxisCharge, thnAxisPt, thnAxisInvMass, axisCorrected});
        if (lcPolCuts.fillLcLongDifferential) {
          addLongHist("hLcLongPzVsPsi", "Corrected longitudinal estimator versus event plane", {thnAxisCentrality, thnAxisCharge, thnAxisPt, thnAxisInvMass, axisCorrected, axisPsiDiff});
        }
      }

      // Event-level QA and resolution always use 1% centrality bins.
      const AxisSpec axisQACent{angularAxes.configThnAxisLcLongQACent, "centrality (%)"};
      const AxisSpec axisResoCent{angularAxes.configThnAxisLcLongResoCent, "centrality (%)"};
      const AxisSpec axisDetector{3, -0.5, 2.5, "0=FT0C, 1=TPC+, 2=TPC-"};
      const AxisSpec axisQ{angularAxes.configThnAxisLcLongQ, "Q_{2} component"};
      const AxisSpec axisPsi{angularAxes.configThnAxisLcLongPsi, "#Psi_{2}"};
      if (lcPolCuts.fillLcLongEventQA) {
        registry.add("lcLongQA/hCentBeforeEvSel", "Centrality before event selection", HistType::kTH1D, {axisQACent});
        registry.add("lcLongQA/hCentAfterEvSel", "Centrality before Q-vector selection", HistType::kTH1D, {axisQACent});
        registry.add("lcLongQA/hCentAfterFT0C", "Centrality with valid FT0C", HistType::kTH1D, {axisQACent});
        registry.add("lcLongQA/hCentAfterAllQ", "Centrality with valid FT0C and TPC subevents", HistType::kTH1D, {axisQACent});
      }
      if (lcPolCuts.fillLcLongQvecQA) {
        registry.add("lcLongQA/hQx", "Qx distribution", HistType::kTH3F, {axisQACent, axisDetector, axisQ});
        registry.add("lcLongQA/hQy", "Qy distribution", HistType::kTH3F, {axisQACent, axisDetector, axisQ});
        registry.add("lcLongQA/hPsi2", "Event-plane distribution", HistType::kTH3F, {axisQACent, axisDetector, axisPsi});
        registry.add("lcLongQA/pMeanQx", "Mean Qx", HistType::kTProfile2D, {axisQACent, axisDetector});
        registry.add("lcLongQA/pMeanQy", "Mean Qy", HistType::kTProfile2D, {axisQACent, axisDetector});
        registry.add("lcLongQA/pMeanQx2", "Mean Qx squared", HistType::kTProfile2D, {axisQACent, axisDetector});
        registry.add("lcLongQA/pMeanQy2", "Mean Qy squared", HistType::kTProfile2D, {axisQACent, axisDetector});
        registry.add("lcLongQA/pMeanQxQy", "Mean Qx Qy", HistType::kTProfile2D, {axisQACent, axisDetector});
      }
      if (lcPolCuts.fillLcLongShiftQA) {
        if (lcPolCuts.lcLongMaxShiftOrder.value < 1) {
          LOGP(fatal, "Lc shift QA requires at least one harmonic order.");
        }
        const AxisSpec axisShiftOrder{lcPolCuts.lcLongMaxShiftOrder.value, 0.5, lcPolCuts.lcLongMaxShiftOrder.value + 0.5, "k"};
        registry.add("lcLongQA/pShiftSin", "Residual sin(2k Psi2)", HistType::kTProfile3D, {axisQACent, axisDetector, axisShiftOrder});
        registry.add("lcLongQA/pShiftCos", "Residual cos(2k Psi2)", HistType::kTProfile3D, {axisQACent, axisDetector, axisShiftOrder});
      }
      if (lcPolCuts.fillLcLongResolutionProfiles) {
        if (axisResoCent.binEdges.front() > centralityMin.value || axisResoCent.binEdges.back() < centralityMax.value) {
          LOGP(fatal, "Lc resolution profile axis must cover the selected centrality range.");
        }
        registry.add("lcLongQA/pResoFT0CTPCpos", "Mean cos(2(PsiFT0C-PsiTPC+))", HistType::kTProfile, {axisResoCent});
        registry.add("lcLongQA/pResoFT0CTPCneg", "Mean cos(2(PsiFT0C-PsiTPC-))", HistType::kTProfile, {axisResoCent});
        registry.add("lcLongQA/pResoTPCposTPCneg", "Mean cos(2(PsiTPC+-PsiTPC-))", HistType::kTProfile, {axisResoCent});
      }
    }

    registry.add("hNumPvContributorsAll", "Number of PV contributors for all events ;num. PV contributors; counts", HistType::kTH1D, {thnAxisNumPvContributors});
    registry.add("hNumPvContributorsCand", "Number of PV contributors for events with candidates;num. PV contributors; counts", HistType::kTH1D, {thnAxisNumPvContributors});
    registry.add("hNumPvContributorsCandInMass", "Number of PV contributors for events with candidates in the signal region;num. PV contributors; counts", HistType::kTH1D, {thnAxisNumPvContributors});
    if (doprocessDstarInPbPb || doprocessDstarMcInPbPb || doprocessDstarWithMlInPbPb || doprocessDstarMcWithMlInPbPb || isLcPbPbData) {
      registry.add("hCentrality", "Centrality distribution for D*+ Or Lc candidates;centrality (%); counts", HistType::kTH1D, {thnAxisCentrality});
    }

    if (activateTHnSparseCosThStarHelicity) {
      std::vector<AxisSpec> hHelicityaxes = {thnAxisInvMass, thnAxisPt, thnAxisNumPvContributors, thnAxisY};
      if (doprocessDstar || doprocessDstarMc || doprocessDstarWithMl || doprocessDstarMcWithMl || doprocessDstarInPbPb || doprocessDstarMcInPbPb || doprocessDstarWithMlInPbPb || doprocessDstarMcWithMlInPbPb) {
        hHelicityaxes.insert(hHelicityaxes.end(), {thnAxisInvMassD0, thnAxisCosThetaStarHelicity});
        if (doprocessDstarWithMl || doprocessDstarMcWithMl || doprocessDstarWithMlInPbPb || doprocessDstarMcWithMlInPbPb) {
          hHelicityaxes.insert(hHelicityaxes.end(), {thnAxisMlBkg, thnAxisMlNonPrompt});
        }
        if (activateTrackingSys) {
          hHelicityaxes.insert(hHelicityaxes.end(), {thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin});
        }
        if (doprocessDstarMc || doprocessDstarMcWithMl || doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb) {
          std::vector<AxisSpec> hRecoPromptHelicityAxes(hHelicityaxes);
          hRecoPromptHelicityAxes.insert(hRecoPromptHelicityAxes.end(), {thnAxisDauToMuons});
          std::vector<AxisSpec> hRecoNonPromptHelicityAxes(hHelicityaxes);
          hRecoNonPromptHelicityAxes.insert(hRecoNonPromptHelicityAxes.end(), {thnAxisDauToMuons, thnAxisPtB});
          registry.add("hRecoPromptHelicity", "THn for polarisation studies with cosThStar w.r.t. helicity axis and BDT scores for reconstructed prompt D*+ candidates", HistType::kTHnSparseF, hRecoPromptHelicityAxes);
          registry.add("hRecoNonPromptHelicity", "THn for polarisation studies with cosThStar w.r.t. helicity axis and BDT scores for reconstructed non-prompt D*+ candidates", HistType::kTHnSparseF, hRecoNonPromptHelicityAxes);
          if (activatePartRecoDstar) {
            registry.add("hPartRecoPromptHelicity", "THn for polarisation studies with cosThStar w.r.t. helicity axis and BDT scores for partially reconstructed prompt D*+ candidates", HistType::kTHnSparseF, hRecoPromptHelicityAxes);
            registry.add("hPartRecoNonPromptHelicity", "THn for polarisation studies with cosThStar w.r.t. helicity axis and BDT scores for partially reconstructed non-prompt D*+ candidates", HistType::kTHnSparseF, hRecoNonPromptHelicityAxes);
          }
        } else {
          if (nBkgRotations > 0) {
            hHelicityaxes.push_back(thnAxisIsRotatedCandidate);
          }
          registry.add("hHelicity", "THn for polarisation studies with cosThStar w.r.t. helicity axis and BDT scores", HistType::kTHnSparseF, hHelicityaxes);
        }
      } else if (doprocessLcToPKPiWithMl || doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl || doprocessLcToPKPi || doprocessLcToPKPiMc) { // Lc->pKpi
        hHelicityaxes.insert(hHelicityaxes.end(), {thnAxisInvMassKPiLc, thnAxisCosThetaStarHelicity});
        if (doprocessLcToPKPiWithMl || doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl) { // Lc->pKpi with ML
          hHelicityaxes.insert(hHelicityaxes.end(), {thnAxisMlBkg, thnAxisMlNonPrompt});
        }
        if (doprocessLcToPKPiMc || doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl) { // Lc->pKpi MC
          std::vector<AxisSpec> hRecoHelicityAxes(hHelicityaxes);
          if (doprocessLcToPKPiMc) { // Lc->pKpi MC without ML, have one more axis for rotated candidates
            hRecoHelicityAxes.insert(hRecoHelicityAxes.end(), {thnAxisResoChannelLc, thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin, thnAxisIsRotatedCandidate, thnAxisCharge});
          } else {
            hRecoHelicityAxes.insert(hRecoHelicityAxes.end(), {thnAxisResoChannelLc, thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin, thnAxisCharge});
          }
          registry.add("hRecoPromptHelicity", "THn for polarisation studies with cosThStar w.r.t. helicity axis and BDT scores for reconstructed prompt Lc+ candidates", HistType::kTHnSparseF, hRecoHelicityAxes);
          registry.add("hRecoNonPromptHelicity", "THn for polarisation studies with cosThStar w.r.t. helicity axis and BDT scores for reconstructed non-prompt Lc+ candidates", HistType::kTHnSparseF, hRecoHelicityAxes);
        }
        hHelicityaxes.insert(hHelicityaxes.end(), {thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin, thnAxisIsRotatedCandidate, thnAxisCharge});
        registry.add("hHelicity", "THn for polarisation studies with cosThStar w.r.t. helicity axis and BDT scores", HistType::kTHnSparseF, hHelicityaxes);

        if (activateTHnEulerPhiMonitor) {
          std::vector<AxisSpec> hEulerPhiAxes = {thnAxisInvMass, thnAxisPt, thnAxisInvMassKPiLc, thnAxisTHnAxisEulerPhi};
          if (doprocessLcToPKPiWithMl || doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl) {
            hEulerPhiAxes.insert(hEulerPhiAxes.end(), {thnAxisMlBkg, thnAxisMlNonPrompt});
          }
          if (doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl || doprocessLcToPKPiMc) {
            hEulerPhiAxes.insert(hEulerPhiAxes.end(), {thnAxisResoChannelLc});
          }
          hEulerPhiAxes.push_back(thnAxisCharge);
          if (doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl || doprocessLcToPKPiMc) {
            registry.add("hRecPromptEulerPhiHelicity", "THn for polarisation studies with Euler phi w.r.t. helicity axis and BDT scores -- reco prompt signal", HistType::kTHnSparseF, hEulerPhiAxes);
            registry.add("hRecNonPromptEulerPhiHelicity", "THn for polarisation studies with Euler phi w.r.t. helicity axis and BDT scores -- reco non-prompt signal", HistType::kTHnSparseF, hEulerPhiAxes);
          } else {
            registry.add("hEulerPhiHelicity", "THn for polarisation studies with Euler phi w.r.t. helicity axis", HistType::kTHnSparseF, hEulerPhiAxes);
          }
        }
      } else if (doprocessLcToPK0S || doprocessLcToPK0SMc || doprocessLcToPK0SWithMl || doprocessLcToPK0SMcWithMl) {
        hHelicityaxes.insert(hHelicityaxes.end(), {thnAxisCosThetaStarHelicity});
        if (doprocessLcToPK0SWithMl || doprocessLcToPK0SMcWithMl) {
          hHelicityaxes.insert(hHelicityaxes.end(), {thnAxisMlBkg, thnAxisMlNonPrompt});
        }
        if (doprocessLcToPK0SMc || doprocessLcToPK0SMcWithMl) {
          std::vector<AxisSpec> hRecoHelicityAxes(hHelicityaxes);
          hRecoHelicityAxes.insert(hRecoHelicityAxes.end(), {thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin, thnAxisCharge});
          registry.add("hRecoPromptHelicity", "THn for Lc->pK0S prompt", HistType::kTHnSparseF, hRecoHelicityAxes);
          registry.add("hRecoNonPromptHelicity", "THn for Lc->pK0S non-prompt", HistType::kTHnSparseF, hRecoHelicityAxes);
        }
        hHelicityaxes.insert(hHelicityaxes.end(), {thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin, thnAxisCharge});
        registry.add("hHelicity", "THn for Lc->pK0S polarisation studies", HistType::kTHnSparseF, hHelicityaxes);
        if (activateTHnEulerPhiMonitor) {
          std::vector<AxisSpec> hEulerPhiAxes = {thnAxisInvMass, thnAxisPt, thnAxisTHnAxisEulerPhi};
          if (doprocessLcToPK0SWithMl || doprocessLcToPK0SMcWithMl) {
            hEulerPhiAxes.insert(hEulerPhiAxes.end(), {thnAxisMlBkg, thnAxisMlNonPrompt});
          }
          hEulerPhiAxes.push_back(thnAxisCharge);
          if (doprocessLcToPK0SMcWithMl || doprocessLcToPK0SMc) {
            registry.add("hRecPromptEulerPhiHelicity", "THn for Lc->pK0S Euler phi (prompt)", HistType::kTHnSparseF, hEulerPhiAxes);
            registry.add("hRecNonPromptEulerPhiHelicity", "THn for Lc->pK0S Euler phi (non-prompt)", HistType::kTHnSparseF, hEulerPhiAxes);
          } else {
            registry.add("hEulerPhiHelicity", "THn for Lc->pK0S Euler phi", HistType::kTHnSparseF, hEulerPhiAxes);
          }
        }
      }
      if (doprocessDstarMc || doprocessDstarMcWithMl || doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb || doprocessLcToPKPiMc || doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl) {
        std::vector<AxisSpec> const hgenPromptAxes = {thnAxisPt, thnAxisNumPvContributors, thnAxisY, thnAxisCosThetaStarHelicity, thnAxisDausAcc, thnAxisResoChannelLc, thnAxisCharge};
        std::vector<AxisSpec> const hgenNonPromptAxes = {thnAxisPt, thnAxisNumPvContributors, thnAxisY, thnAxisCosThetaStarHelicity, thnAxisPtB, thnAxisDausAcc, thnAxisResoChannelLc, thnAxisCharge};
        registry.add("hGenPromptHelicity", "THn for polarisation studies with cosThStar w.r.t. helicity axis and BDT scores for generated prompt D*+ candidates", HistType::kTHnSparseF, hgenPromptAxes);
        registry.add("hGenNonPromptHelicity", "THn for polarisation studies with cosThStar w.r.t. helicity axis and BDT scores for generated non-prompt D*+ candidates", HistType::kTHnSparseF, hgenNonPromptAxes);
        if (activatePartRecoDstar) {
          registry.add("hGenPartRecoPromptHelicity", "THn for polarisation studies with cosThStar w.r.t. helicity axis and BDT scores for partially reconstructed generated prompt D*+ candidates", HistType::kTHnSparseF, hgenPromptAxes);
          registry.add("hGenPartRecoNonPromptHelicity", "THn for polarisation studies with cosThStar w.r.t. helicity axis and BDT scores for partially reconstructed generated non-prompt D*+ candidates", HistType::kTHnSparseF, hgenNonPromptAxes);
        }
      }
      if (doprocessLcToPK0SMc || doprocessLcToPK0SMcWithMl) {
        std::vector<AxisSpec> const hgenPromptAxesLcToPK0S = {thnAxisPt, thnAxisNumPvContributors, thnAxisY, thnAxisCosThetaStarHelicity, thnAxisDausAcc, thnAxisCharge};
        std::vector<AxisSpec> const hgenNonPromptAxesLcToPK0S = {thnAxisPt, thnAxisNumPvContributors, thnAxisY, thnAxisCosThetaStarHelicity, thnAxisPtB, thnAxisDausAcc, thnAxisCharge};
        registry.add("hGenPromptHelicity", "Generated prompt Lc->pK0S, helicity axis", HistType::kTHnSparseF, hgenPromptAxesLcToPK0S);
        registry.add("hGenNonPromptHelicity", "Generated non-prompt Lc->pK0S, helicity axis", HistType::kTHnSparseF, hgenNonPromptAxesLcToPK0S);
      }
    }

    if (activateTHnSparseCosThStarProduction) {
      std::vector<AxisSpec> hProductionaxes = {thnAxisInvMass, thnAxisPt, thnAxisNumPvContributors, thnAxisY};
      if (doprocessDstar || doprocessDstarMc || doprocessDstarWithMl || doprocessDstarMcWithMl || doprocessDstarInPbPb || doprocessDstarMcInPbPb || doprocessDstarWithMlInPbPb || doprocessDstarMcWithMlInPbPb) {

        hProductionaxes.insert(hProductionaxes.end(), {thnAxisInvMassD0, thnAxisCosThetaStarProduction});
        if (doprocessDstarWithMl || doprocessDstarMcWithMl || doprocessDstarWithMlInPbPb || doprocessDstarMcWithMlInPbPb) {
          hProductionaxes.insert(hProductionaxes.end(), {thnAxisMlBkg, thnAxisMlNonPrompt});
        }
        if (activateTrackingSys) {
          hProductionaxes.insert(hProductionaxes.end(), {thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin});
        }
        if (doprocessDstarMc || doprocessDstarMcWithMl || doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb) {
          std::vector<AxisSpec> hRecoPromptProductionAxes(hProductionaxes);
          hRecoPromptProductionAxes.insert(hRecoPromptProductionAxes.end(), {thnAxisDauToMuons});
          std::vector<AxisSpec> hRecoNonPromptProductionAxes(hProductionaxes);
          hRecoNonPromptProductionAxes.insert(hRecoNonPromptProductionAxes.end(), {thnAxisDauToMuons, thnAxisPtB});
          registry.add("hRecoPromptProduction", "THn for polarisation studies with cosThStar w.r.t. production axis and BDT scores for reconstructed prompt D*+ candidates", HistType::kTHnSparseF, hRecoPromptProductionAxes);
          registry.add("hRecoNonPromptProduction", "THn for polarisation studies with cosThStar w.r.t. production axis and BDT scores for reconstructed non-prompt D*+ candidates", HistType::kTHnSparseF, hRecoNonPromptProductionAxes);
          if (activatePartRecoDstar) {
            registry.add("hPartRecoPromptProduction", "THn for polarisation studies with cosThStar w.r.t. production axis and BDT scores for partially reconstructed prompt D*+ candidates", HistType::kTHnSparseF, hRecoPromptProductionAxes);
            registry.add("hPartRecoNonPromptProduction", "THn for polarisation studies with cosThStar w.r.t. production axis and BDT scores for partially reconstructed non-prompt D*+ candidates", HistType::kTHnSparseF, hRecoNonPromptProductionAxes);
          }
        } else {
          if (nBkgRotations > 0) {
            hProductionaxes.push_back(thnAxisIsRotatedCandidate);
          }
          registry.add("hProduction", "THn for polarisation studies with cosThStar w.r.t. production axis and BDT scores", HistType::kTHnSparseF, hProductionaxes);
        }
      } else if (doprocessLcToPKPiWithMl || doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl || doprocessLcToPKPi || doprocessLcToPKPiMc) {
        hProductionaxes.insert(hProductionaxes.end(), {thnAxisInvMassKPiLc, thnAxisCosThetaStarProduction});
        if (doprocessLcToPKPiWithMl || doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl) {
          hProductionaxes.insert(hProductionaxes.end(), {thnAxisMlBkg, thnAxisMlNonPrompt});
        }
        if (doprocessLcToPKPiMc || doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl) {
          std::vector<AxisSpec> hRecoProductionAxes(hProductionaxes);
          if (doprocessLcToPKPiMc) {
            hRecoProductionAxes.insert(hRecoProductionAxes.end(), {thnAxisResoChannelLc, thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin, thnAxisIsRotatedCandidate, thnAxisCharge});
          } else {
            hRecoProductionAxes.insert(hRecoProductionAxes.end(), {thnAxisResoChannelLc, thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin, thnAxisCharge});
          }
          registry.add("hRecoPromptProduction", "THn for polarisation studies with cosThStar w.r.t. production axis and BDT scores for reconstructed prompt Lc+ candidates", HistType::kTHnSparseF, hRecoProductionAxes);
          registry.add("hRecoNonPromptProduction", "THn for polarisation studies with cosThStar w.r.t. production axis and BDT scores for reconstructed non-prompt Lc+ candidates", HistType::kTHnSparseF, hRecoProductionAxes);
        }
        hProductionaxes.insert(hProductionaxes.end(), {thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin, thnAxisIsRotatedCandidate, thnAxisCharge});
        registry.add("hProduction", "THn for polarisation studies with cosThStar w.r.t. production axis and BDT scores", HistType::kTHnSparseF, hProductionaxes);
        if (activateTHnEulerPhiMonitor) {
          std::vector<AxisSpec> hEulerPhiAxes = {thnAxisInvMass, thnAxisPt, thnAxisInvMassKPiLc, thnAxisTHnAxisEulerPhi};
          if (doprocessLcToPKPiWithMl || doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl) {
            hEulerPhiAxes.insert(hEulerPhiAxes.end(), {thnAxisMlBkg, thnAxisMlNonPrompt});
          }
          if (doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl || doprocessLcToPKPiMc) {
            hEulerPhiAxes.insert(hEulerPhiAxes.end(), {thnAxisResoChannelLc});
          }
          hEulerPhiAxes.push_back(thnAxisCharge);
          if (doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl || doprocessLcToPKPiMc) {
            registry.add("hRecPromptEulerPhiProduction", "THn for polarisation studies with Euler phi w.r.t. production axis and BDT scores -- reco prompt signal", HistType::kTHnSparseF, hEulerPhiAxes);
            registry.add("hRecNonPromptEulerPhiProduction", "THn for polarisation studies with Euler phi w.r.t. production axis and BDT scores -- reco non-prompt signal", HistType::kTHnSparseF, hEulerPhiAxes);
          } else {
            registry.add("hEulerPhiProduction", "THn for polarisation studies with Euler phi w.r.t. production axis", HistType::kTHnSparseF, hEulerPhiAxes);
          }
        }
      } else if (doprocessLcToPK0SWithMl || doprocessLcToPK0SMcWithMl || doprocessLcToPK0S || doprocessLcToPK0SMc) {
        hProductionaxes.insert(hProductionaxes.end(), {thnAxisCosThetaStarProduction});
        if (doprocessLcToPK0SWithMl || doprocessLcToPK0SMcWithMl) {
          hProductionaxes.insert(hProductionaxes.end(), {thnAxisMlBkg, thnAxisMlNonPrompt});
        }
        if (doprocessLcToPK0SMc || doprocessLcToPK0SMcWithMl) {
          std::vector<AxisSpec> hRecoProductionAxes(hProductionaxes);
          hRecoProductionAxes.insert(hRecoProductionAxes.end(), {thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin, thnAxisCharge});
          registry.add("hRecoPromptProduction", "THn for polarisation studies with cosThStar w.r.t. production axis and BDT scores for reconstructed prompt Lc+ candidates", HistType::kTHnSparseF, hRecoProductionAxes);
          registry.add("hRecoNonPromptProduction", "THn for polarisation studies with cosThStar w.r.t. production axis and BDT scores for reconstructed non-prompt Lc+ candidates", HistType::kTHnSparseF, hRecoProductionAxes);
        }
        hProductionaxes.insert(hProductionaxes.end(), {thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin, thnAxisCharge});
        registry.add("hProduction", "THn for polarisation studies with cosThStar w.r.t. production axis and BDT scores", HistType::kTHnSparseF, hProductionaxes);
        if (activateTHnEulerPhiMonitor) {
          std::vector<AxisSpec> hEulerPhiAxes = {thnAxisInvMass, thnAxisPt, thnAxisTHnAxisEulerPhi};
          if (doprocessLcToPK0SWithMl || doprocessLcToPK0SMcWithMl) {
            hEulerPhiAxes.insert(hEulerPhiAxes.end(), {thnAxisMlBkg, thnAxisMlNonPrompt});
          }
          hEulerPhiAxes.push_back(thnAxisCharge);
          if (doprocessLcToPK0SMcWithMl || doprocessLcToPK0SMc) {
            registry.add("hRecPromptEulerPhiProduction", "THn for polarisation studies with Euler phi w.r.t. production axis and BDT scores -- reco prompt signal", HistType::kTHnSparseF, hEulerPhiAxes);
            registry.add("hRecNonPromptEulerPhiProduction", "THn for polarisation studies with Euler phi w.r.t. production axis and BDT scores -- reco non-prompt signal", HistType::kTHnSparseF, hEulerPhiAxes);
          } else {
            registry.add("hEulerPhiProduction", "THn for polarisation studies with Euler phi w.r.t. production axis", HistType::kTHnSparseF, hEulerPhiAxes);
          }
        }
      }
      if (doprocessDstarMc || doprocessDstarMcWithMl || doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb || doprocessLcToPKPiMc || doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl) {
        std::vector<AxisSpec> const hgenPromptAxes = {thnAxisPt, thnAxisNumPvContributors, thnAxisY, thnAxisCosThetaStarProduction, thnAxisDausAcc, thnAxisResoChannelLc, thnAxisCharge};
        std::vector<AxisSpec> const hgenNonPromptAxes = {thnAxisPt, thnAxisNumPvContributors, thnAxisY, thnAxisCosThetaStarProduction, thnAxisPtB, thnAxisDausAcc, thnAxisResoChannelLc, thnAxisCharge};
        registry.add("hGenPromptProduction", "THn for polarisation studies with cosThStar w.r.t. production axis and BDT scores for generated prompt D*+ candidates", HistType::kTHnSparseF, hgenPromptAxes);
        registry.add("hGenNonPromptProduction", "THn for polarisation studies with cosThStar w.r.t. production axis and BDT scores for generated non-prompt D*+ candidates", HistType::kTHnSparseF, hgenNonPromptAxes);
        if (activatePartRecoDstar) {
          registry.add("hGenPartRecoPromptProduction", "THn for polarisation studies with cosThStar w.r.t. production axis and BDT scores for partially reconstructed generated prompt D*+ candidates", HistType::kTHnSparseF, hgenPromptAxes);
          registry.add("hGenPartRecoNonPromptProduction", "THn for polarisation studies with cosThStar w.r.t. production axis and BDT scores for partially reconstructed generated non-prompt D*+ candidates", HistType::kTHnSparseF, hgenNonPromptAxes);
        }
      }
      if (doprocessLcToPK0SMc || doprocessLcToPK0SMcWithMl) {
        std::vector<AxisSpec> const hgenPromptAxesLcToPK0S = {thnAxisPt, thnAxisNumPvContributors, thnAxisY, thnAxisCosThetaStarProduction, thnAxisDausAcc, thnAxisCharge};
        std::vector<AxisSpec> const hgenNonPromptAxesLcToPK0S = {thnAxisPt, thnAxisNumPvContributors, thnAxisY, thnAxisCosThetaStarProduction, thnAxisPtB, thnAxisDausAcc, thnAxisCharge};
        registry.add("hGenPromptProduction", "Generated prompt Lc->pK0S, production axis", HistType::kTHnSparseF, hgenPromptAxesLcToPK0S);
        registry.add("hGenNonPromptProduction", "Generated non-prompt Lc->pK0S, production axis", HistType::kTHnSparseF, hgenNonPromptAxesLcToPK0S);
      }
    }

    if (activateTHnSparseCosThStarBeam) {
      std::vector<AxisSpec> hBeamaxes = {thnAxisInvMass, thnAxisPt, thnAxisNumPvContributors, thnAxisY};
      if (doprocessDstar || doprocessDstarMc || doprocessDstarWithMl || doprocessDstarMcWithMl || doprocessDstarInPbPb || doprocessDstarMcInPbPb || doprocessDstarWithMlInPbPb || doprocessDstarMcWithMlInPbPb) {
        hBeamaxes.insert(hBeamaxes.end(), {thnAxisInvMassD0, thnAxisCosThetaStarBeam});
        if (doprocessDstarWithMl || doprocessDstarMcWithMl || doprocessDstarWithMlInPbPb || doprocessDstarMcWithMlInPbPb) {
          hBeamaxes.insert(hBeamaxes.end(), {thnAxisMlBkg, thnAxisMlNonPrompt});
        }
        if (activateTrackingSys) {
          hBeamaxes.insert(hBeamaxes.end(), {thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin});
        }
        if (doprocessDstarMc || doprocessDstarMcWithMl || doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb) {
          std::vector<AxisSpec> hRecoPromptBeamAxes(hBeamaxes);
          hRecoPromptBeamAxes.insert(hRecoPromptBeamAxes.end(), {thnAxisDauToMuons});
          std::vector<AxisSpec> hRecoNonPromptBeamAxes(hBeamaxes);
          hRecoNonPromptBeamAxes.insert(hRecoNonPromptBeamAxes.end(), {thnAxisDauToMuons, thnAxisPtB});
          registry.add("hRecoPromptBeam", "THn for polarisation studies with cosThStar w.r.t. beam axis and BDT scores for reconstructed prompt D*+ candidates", HistType::kTHnSparseF, hRecoPromptBeamAxes);
          registry.add("hRecoNonPromptBeam", "THn for polarisation studies with cosThStar w.r.t. beam axis and BDT scores for reconstructed non-prompt D*+ candidates", HistType::kTHnSparseF, hRecoNonPromptBeamAxes);
          if (activatePartRecoDstar) {
            registry.add("hPartRecoPromptBeam", "THn for polarisation studies with cosThStar w.r.t. beam axis and BDT scores for partially reconstructed prompt D*+ candidates", HistType::kTHnSparseF, hRecoPromptBeamAxes);
            registry.add("hPartRecoNonPromptBeam", "THn for polarisation studies with cosThStar w.r.t. beam axis and BDT scores for partially reconstructed non-prompt D*+ candidates", HistType::kTHnSparseF, hRecoNonPromptBeamAxes);
          }
        } else {
          if (nBkgRotations > 0) {
            hBeamaxes.push_back(thnAxisIsRotatedCandidate);
          }
          registry.add("hBeam", "THn for polarisation studies with cosThStar w.r.t. beam axis and BDT scores", HistType::kTHnSparseF, hBeamaxes);
        }
      } else if (doprocessLcToPKPiWithMl || doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl || doprocessLcToPKPi || doprocessLcToPKPiMc) {
        hBeamaxes.insert(hBeamaxes.end(), {thnAxisInvMassKPiLc, thnAxisCosThetaStarBeam});
        if (doprocessLcToPKPiWithMl || doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl) {
          hBeamaxes.insert(hBeamaxes.end(), {thnAxisMlBkg, thnAxisMlNonPrompt});
        }
        if (doprocessLcToPKPiMc || doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl) {
          std::vector<AxisSpec> hRecoBeamAxes(hBeamaxes);
          if (doprocessLcToPKPiMc) {
            hRecoBeamAxes.insert(hRecoBeamAxes.end(), {thnAxisResoChannelLc, thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin, thnAxisIsRotatedCandidate, thnAxisCharge});
          } else {
            hRecoBeamAxes.insert(hRecoBeamAxes.end(), {thnAxisResoChannelLc, thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin, thnAxisCharge});
          }
          registry.add("hRecoPromptBeam", "THn for polarisation studies with cosThStar w.r.t. beam axis and BDT scores for reconstructed prompt Lc+ candidates", HistType::kTHnSparseF, hRecoBeamAxes);
          registry.add("hRecoNonPromptBeam", "THn for polarisation studies with cosThStar w.r.t. beam axis and BDT scores for reconstructed non-prompt Lc+ candidates", HistType::kTHnSparseF, hRecoBeamAxes);
        }
        hBeamaxes.insert(hBeamaxes.end(), {thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin, thnAxisIsRotatedCandidate, thnAxisCharge});
        registry.add("hBeam", "THn for polarisation studies with cosThStar w.r.t. beam axis and BDT scores", HistType::kTHnSparseF, hBeamaxes);
        if (activateTHnEulerPhiMonitor) {
          std::vector<AxisSpec> hEulerPhiAxes = {thnAxisInvMass, thnAxisPt, thnAxisInvMassKPiLc, thnAxisTHnAxisEulerPhi};
          if (doprocessLcToPKPiWithMl || doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl) {
            hEulerPhiAxes.insert(hEulerPhiAxes.end(), {thnAxisMlBkg, thnAxisMlNonPrompt});
          }
          if (doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl || doprocessLcToPKPiMc) {
            hEulerPhiAxes.insert(hEulerPhiAxes.end(), {thnAxisResoChannelLc});
          }
          hEulerPhiAxes.push_back(thnAxisCharge);
          if (doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl || doprocessLcToPKPiMc) {
            registry.add("hRecPromptEulerPhiBeam", "THn for polarisation studies with Euler phi w.r.t. beam axis and BDT scores -- reco prompt signal", HistType::kTHnSparseF, hEulerPhiAxes);
            registry.add("hRecNonPromptEulerPhiBeam", "THn for polarisation studies with Euler phi w.r.t. beam axis and BDT scores -- reco non-prompt signal", HistType::kTHnSparseF, hEulerPhiAxes);
          } else {
            registry.add("hEulerPhiBeam", "THn for polarisation studies with Euler phi w.r.t. beam axis", HistType::kTHnSparseF, hEulerPhiAxes);
          }
        }
      } else if (doprocessLcToPK0SWithMl || doprocessLcToPK0SMcWithMl || doprocessLcToPK0S || doprocessLcToPK0SMc) {
        hBeamaxes.insert(hBeamaxes.end(), {thnAxisCosThetaStarBeam});
        if (doprocessLcToPK0SWithMl || doprocessLcToPK0SMcWithMl) {
          hBeamaxes.insert(hBeamaxes.end(), {thnAxisMlBkg, thnAxisMlNonPrompt});
        }
        if (doprocessLcToPK0SMc || doprocessLcToPK0SMcWithMl) {
          std::vector<AxisSpec> hRecoBeamAxes(hBeamaxes);
          hRecoBeamAxes.insert(hRecoBeamAxes.end(), {thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin, thnAxisCharge});
          registry.add("hRecoPromptBeam", "THn for polarisation studies with cosThStar w.r.t. beam axis for Lc -> pK0S", HistType::kTHnSparseF, hRecoBeamAxes);
          registry.add("hRecoNonPromptBeam", "THn for polarisation studies with cosThStar w.r.t. beam axis for Lc -> pK0S", HistType::kTHnSparseF, hRecoBeamAxes);
        }
        hBeamaxes.insert(hBeamaxes.end(), {thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin, thnAxisCharge});
        registry.add("hBeam", "THn for polarisation studies with cosThStar w.r.t. beam axis for Lc -> pK0S", HistType::kTHnSparseF, hBeamaxes);
        if (activateTHnEulerPhiMonitor) {
          std::vector<AxisSpec> hEulerPhiAxes = {thnAxisInvMass, thnAxisPt, thnAxisTHnAxisEulerPhi};
          if (doprocessLcToPK0SWithMl || doprocessLcToPK0SMcWithMl) {
            hEulerPhiAxes.insert(hEulerPhiAxes.end(), {thnAxisMlBkg, thnAxisMlNonPrompt});
          }
          hEulerPhiAxes.push_back(thnAxisCharge);
          if (doprocessLcToPK0SMcWithMl || doprocessLcToPK0SMc) {
            registry.add("hRecPromptEulerPhiBeam", "THn for Euler phi w.r.t. beam axis -- reco prompt signal (Lc->pK0S)", HistType::kTHnSparseF, hEulerPhiAxes);
            registry.add("hRecNonPromptEulerPhiBeam", "THn for Euler phi w.r.t. beam axis -- reco non-prompt signal (Lc->pK0S)", HistType::kTHnSparseF, hEulerPhiAxes);
          } else {
            registry.add("hEulerPhiBeam", "THn for Euler phi w.r.t. beam axis (Lc->pK0S)", HistType::kTHnSparseF, hEulerPhiAxes);
          }
        }
      }
      if (doprocessDstarMc || doprocessDstarMcWithMl || doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb || doprocessLcToPKPiMc || doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl) {
        std::vector<AxisSpec> const hgenPromptAxes = {thnAxisPt, thnAxisNumPvContributors, thnAxisY, thnAxisCosThetaStarBeam, thnAxisDausAcc, thnAxisResoChannelLc, thnAxisCharge};
        std::vector<AxisSpec> const hgenNonPromptAxes = {thnAxisPt, thnAxisNumPvContributors, thnAxisY, thnAxisCosThetaStarBeam, thnAxisPtB, thnAxisDausAcc, thnAxisResoChannelLc, thnAxisCharge};
        registry.add("hGenPromptBeam", "THn for polarisation studies with cosThStar w.r.t. beam axis and BDT scores for generated prompt D*+ candidates", HistType::kTHnSparseF, hgenPromptAxes);
        registry.add("hGenNonPromptBeam", "THn for polarisation studies with cosThStar w.r.t. beam axis and BDT scores for generated non-prompt D*+ candidates", HistType::kTHnSparseF, hgenNonPromptAxes);
        if (activatePartRecoDstar) {
          registry.add("hGenPartRecoPromptBeam", "THn for polarisation studies with cosThStar w.r.t. beam axis and BDT scores for partially reconstructed generated prompt D*+ candidates", HistType::kTHnSparseF, hgenPromptAxes);
          registry.add("hGenPartRecoNonPromptBeam", "THn for polarisation studies with cosThStar w.r.t. beam axis and BDT scores for partially reconstructed generated non-prompt D*+ candidates", HistType::kTHnSparseF, hgenNonPromptAxes);
        }
      }
      if (doprocessLcToPK0SMc || doprocessLcToPK0SMcWithMl) {
        std::vector<AxisSpec> const hgenPromptAxesLcToPK0S = {thnAxisPt, thnAxisNumPvContributors, thnAxisY, thnAxisCosThetaStarBeam, thnAxisDausAcc, thnAxisCharge};
        std::vector<AxisSpec> const hgenNonPromptAxesLcToPK0S = {thnAxisPt, thnAxisNumPvContributors, thnAxisY, thnAxisCosThetaStarBeam, thnAxisPtB, thnAxisDausAcc, thnAxisCharge};
        registry.add("hGenPromptBeam", "Generated prompt Lc->pK0S, beam axis", HistType::kTHnSparseF, hgenPromptAxesLcToPK0S);
        registry.add("hGenNonPromptBeam", "Generated non-prompt Lc->pK0S, beam axis", HistType::kTHnSparseF, hgenNonPromptAxesLcToPK0S);
      }
    }

    if (activateTHnSparseCosThStarRandom) {
      std::vector<AxisSpec> hRandomaxes = {thnAxisInvMass, thnAxisPt, thnAxisNumPvContributors, thnAxisY};
      if (doprocessDstar || doprocessDstarMc || doprocessDstarWithMl || doprocessDstarMcWithMl || doprocessDstarInPbPb || doprocessDstarMcInPbPb || doprocessDstarWithMlInPbPb || doprocessDstarMcWithMlInPbPb) {

        hRandomaxes.insert(hRandomaxes.end(), {thnAxisInvMassD0, thnAxisCosThetaStarRandom});
        if (doprocessDstarWithMl || doprocessDstarMcWithMl || doprocessDstarWithMlInPbPb || doprocessDstarMcWithMlInPbPb) {
          hRandomaxes.insert(hRandomaxes.end(), {thnAxisMlBkg, thnAxisMlNonPrompt});
        }
        if (activateTrackingSys) {
          hRandomaxes.insert(hRandomaxes.end(), {thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin});
        }
        if (doprocessDstarMc || doprocessDstarMcWithMl || doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb) {
          std::vector<AxisSpec> hRecoPromptRandomAxes(hRandomaxes);
          hRecoPromptRandomAxes.insert(hRecoPromptRandomAxes.end(), {thnAxisDauToMuons});
          std::vector<AxisSpec> hRecoNonPromptRandomAxes(hRandomaxes);
          hRecoNonPromptRandomAxes.insert(hRecoNonPromptRandomAxes.end(), {thnAxisDauToMuons, thnAxisPtB});
          if (doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb) {
            hRecoPromptRandomAxes.push_back(thnAxisCentrality);
            hRecoNonPromptRandomAxes.push_back(thnAxisCentrality);
          }
          registry.add("hRecoPromptRandom", "THn for polarisation studies with cosThStar w.r.t. random axis and BDT scores for reconstructed prompt D*+ candidates", HistType::kTHnSparseF, hRecoPromptRandomAxes);
          registry.add("hRecoNonPromptRandom", "THn for polarisation studies with cosThStar w.r.t. random axis and BDT scores for reconstructed non-prompt D*+ candidates", HistType::kTHnSparseF, hRecoNonPromptRandomAxes);
          if (activatePartRecoDstar) {
            registry.add("hPartRecoPromptRandom", "THn for polarisation studies with cosThStar w.r.t. random axis and BDT scores for partially reconstructed prompt D*+ candidates", HistType::kTHnSparseF, hRecoPromptRandomAxes);
            registry.add("hPartRecoNonPromptRandom", "THn for polarisation studies with cosThStar w.r.t. random axis and BDT scores for partially reconstructed non-prompt D*+ candidates", HistType::kTHnSparseF, hRecoNonPromptRandomAxes);
          }
        } else {
          if (nBkgRotations > 0) {
            hRandomaxes.push_back(thnAxisIsRotatedCandidate);
          }
          registry.add("hRandom", "THn for polarisation studies with cosThStar w.r.t. random axis and BDT scores", HistType::kTHnSparseF, hRandomaxes);
        }
      } else if (doprocessLcToPKPiWithMl || doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl || doprocessLcToPKPi || doprocessLcToPKPiMc) {
        hRandomaxes.insert(hRandomaxes.end(), {thnAxisInvMassKPiLc, thnAxisCosThetaStarRandom});
        if (doprocessLcToPKPiWithMl || doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl) {
          hRandomaxes.insert(hRandomaxes.end(), {thnAxisMlBkg, thnAxisMlNonPrompt});
        }
        if (doprocessLcToPKPiMc || doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl) {
          std::vector<AxisSpec> hRecoRandomAxes(hRandomaxes);
          if (doprocessLcToPKPiMc) {
            hRecoRandomAxes.insert(hRecoRandomAxes.end(), {thnAxisResoChannelLc, thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin, thnAxisIsRotatedCandidate, thnAxisCharge});
          } else {
            hRecoRandomAxes.insert(hRecoRandomAxes.end(), {thnAxisResoChannelLc, thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin, thnAxisCharge});
          }
          registry.add("hRecoPromptRandom", "THn for polarisation studies with cosThStar w.r.t. random axis and BDT scores for reconstructed prompt Lc+ candidates", HistType::kTHnSparseF, hRecoRandomAxes);
          registry.add("hRecoNonPromptRandom", "THn for polarisation studies with cosThStar w.r.t. random axis and BDT scores for reconstructed non-prompt Lc+ candidates", HistType::kTHnSparseF, hRecoRandomAxes);
        }
        hRandomaxes.insert(hRandomaxes.end(), {thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin, thnAxisIsRotatedCandidate, thnAxisCharge});
        registry.add("hRandom", "THn for polarisation studies with cosThStar w.r.t. random axis and BDT scores", HistType::kTHnSparseF, hRandomaxes);
      } else if (doprocessLcToPK0SWithMl || doprocessLcToPK0SMcWithMl || doprocessLcToPK0S || doprocessLcToPK0SMc) {
        hRandomaxes.insert(hRandomaxes.end(), {thnAxisCosThetaStarRandom});
        if (doprocessLcToPK0SWithMl || doprocessLcToPK0SMcWithMl) {
          hRandomaxes.insert(hRandomaxes.end(), {thnAxisMlBkg, thnAxisMlNonPrompt});
        }
        if (doprocessLcToPK0SMc || doprocessLcToPK0SMcWithMl) {
          std::vector<AxisSpec> hRecoRandomAxes(hRandomaxes);
          hRecoRandomAxes.insert(hRecoRandomAxes.end(), {thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin, thnAxisCharge});
          registry.add("hRecoPromptRandom", "THn for Lc->pK0S prompt, random axis", HistType::kTHnSparseF, hRecoRandomAxes);
          registry.add("hRecoNonPromptRandom", "THn for Lc->pK0S non-prompt, random axis", HistType::kTHnSparseF, hRecoRandomAxes);
        }
        hRandomaxes.insert(hRandomaxes.end(), {thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin, thnAxisCharge});
        registry.add("hRandom", "THn for Lc->pK0S polarisation studies with random axis", HistType::kTHnSparseF, hRandomaxes);
      }
      if (doprocessDstarMc || doprocessDstarMcWithMl || doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb || doprocessLcToPKPiMc || doprocessLcToPKPiMcWithMl || doprocessLcToPKPiBackgroundMcWithMl) {
        std::vector<AxisSpec> hgenPromptAxes = {thnAxisPt, thnAxisNumPvContributors, thnAxisY, thnAxisCosThetaStarRandom, thnAxisDausAcc, thnAxisResoChannelLc, thnAxisCharge};
        std::vector<AxisSpec> hgenNonPromptAxes = {thnAxisPt, thnAxisNumPvContributors, thnAxisY, thnAxisCosThetaStarRandom, thnAxisPtB, thnAxisDausAcc, thnAxisResoChannelLc, thnAxisCharge};
        if (doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb) {
          hgenPromptAxes.push_back(thnAxisCentrality);
          hgenNonPromptAxes.push_back(thnAxisCentrality);
        }
        registry.add("hGenPromptRandom", "THn for polarisation studies with cosThStar w.r.t. random axis and BDT scores for generated prompt D*+ candidates", HistType::kTHnSparseF, hgenPromptAxes);
        registry.add("hGenNonPromptRandom", "THn for polarisation studies with cosThStar w.r.t. random axis and BDT scores for generated non-prompt D*+ candidates", HistType::kTHnSparseF, hgenNonPromptAxes);
        if (activatePartRecoDstar) {
          registry.add("hGenPartRecoPromptRandom", "THn for polarisation studies with cosThStar w.r.t. random axis and BDT scores for partially reconstructed generated prompt D*+ candidates", HistType::kTHnSparseF, hgenPromptAxes);
          registry.add("hGenPartRecoNonPromptRandom", "THn for polarisation studies with cosThStar w.r.t. random axis and BDT scores for partially reconstructed generated non-prompt D*+ candidates", HistType::kTHnSparseF, hgenNonPromptAxes);
        }
      }
      if (doprocessLcToPK0SMc || doprocessLcToPK0SMcWithMl) {
        std::vector<AxisSpec> hgenPromptAxesLcToPK0S = {thnAxisPt, thnAxisNumPvContributors, thnAxisY, thnAxisCosThetaStarRandom, thnAxisDausAcc, thnAxisCharge};
        std::vector<AxisSpec> hgenNonPromptAxesLcToPK0S = {thnAxisPt, thnAxisNumPvContributors, thnAxisY, thnAxisCosThetaStarRandom, thnAxisPtB, thnAxisDausAcc, thnAxisCharge};
        registry.add("hGenPromptRandom", "Generated prompt Lc->pK0S, random axis", HistType::kTHnSparseF, hgenPromptAxesLcToPK0S);
        registry.add("hGenNonPromptRandom", "Generated non-prompt Lc->pK0S, random axis", HistType::kTHnSparseF, hgenNonPromptAxesLcToPK0S);
      }
    }

    if (activateTHnSparseCosThStarEP && !(doprocessDstarInPbPb || doprocessDstarWithMlInPbPb || doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb)) {
      LOGP(fatal, "THnSparse with cosThStar w.r.t. event plane axis is not supported for pp analysis, please check the configuration!");
    } else if (activateTHnSparseCosThStarEP) {
      std::vector<AxisSpec> hEPaxes = {thnAxisInvMass, thnAxisPt, thnAxisNumPvContributors, thnAxisY};
      hEPaxes.insert(hEPaxes.end(), {thnAxisInvMassD0, thnAxisCosThetaStarEP});
      if (doprocessDstarInPbPb || doprocessDstarWithMlInPbPb) {
        if (doprocessDstarWithMlInPbPb) {
          hEPaxes.insert(hEPaxes.end(), {thnAxisMlBkg, thnAxisMlNonPrompt});
        }
        if (activateTrackingSys) {
          hEPaxes.insert(hEPaxes.end(), {thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin});
        }
        if (nBkgRotations > 0) {
          hEPaxes.push_back(thnAxisIsRotatedCandidate);
        }
        hEPaxes.push_back(thnAxisCentrality);
        registry.add("hEP", "THn for polarisation studies with cosThStar w.r.t. event plane axis and BDT scores", HistType::kTHnSparseF, hEPaxes);
        if (activateTHnSparsePhiAndCosSqStarEP) {
          std::vector<AxisSpec> phiStarAxes = {thnAxisInvMass, thnAxisPt, thnAxisY, thnAxisCosPhiStarEP, thnAxisCosSqThetaStarEP};
          if (doprocessDstarWithMlInPbPb) {
            phiStarAxes.insert(phiStarAxes.end(), {thnAxisMlBkg, thnAxisMlNonPrompt});
          }
          phiStarAxes.push_back(thnAxisCentrality);
          registry.add("hCosPhiCosSqThetaEP", "THn for cos(2PhiStar) and cosSqThStar studies w.r.t. event plane axis and BDT scores", HistType::kTHnSparseF, phiStarAxes);
        }
      } else {
        std::vector<AxisSpec> hRecoPromptEPAxes(hEPaxes);
        std::vector<AxisSpec> hRecoNonPromptEPAxes(hEPaxes);
        if (doprocessDstarMcWithMlInPbPb) {
          hRecoPromptEPAxes.insert(hRecoPromptEPAxes.end(), {thnAxisMlBkg, thnAxisMlNonPrompt});
          hRecoNonPromptEPAxes.insert(hRecoNonPromptEPAxes.end(), {thnAxisMlBkg, thnAxisMlNonPrompt});
        }
        if (activateTrackingSys) {
          hRecoPromptEPAxes.insert(hRecoPromptEPAxes.end(), {thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin});
          hRecoNonPromptEPAxes.insert(hRecoNonPromptEPAxes.end(), {thnAxisAbsEtaTrackMin, thnAxisNumItsClsMin, thnAxisNumTpcClsMin});
        }
        hRecoPromptEPAxes.insert(hRecoPromptEPAxes.end(), {thnAxisDauToMuons, thnAxisCentrality});
        hRecoNonPromptEPAxes.insert(hRecoNonPromptEPAxes.end(), {thnAxisDauToMuons, thnAxisPtB, thnAxisCentrality});
        registry.add("hRecoPromptEP", "THn for polarisation studies with cosThStar w.r.t. event plane axis and BDT scores for reconstructed prompt D*+ candidates", HistType::kTHnSparseF, hRecoPromptEPAxes);
        registry.add("hRecoNonPromptEP", "THn for polarisation studies with cosThStar w.r.t. event plane axis and BDT scores for reconstructed non-prompt D*+ candidates", HistType::kTHnSparseF, hRecoNonPromptEPAxes);
        if (activatePartRecoDstar) {
          registry.add("hPartRecoPromptEP", "THn for polarisation studies with cosThStar w.r.t. event plane axis and BDT scores for partially reconstructed prompt D*+ candidates", HistType::kTHnSparseF, hRecoPromptEPAxes);
          registry.add("hPartRecoNonPromptEP", "THn for polarisation studies with cosThStar w.r.t. event plane axis and BDT scores for partially reconstructed non-prompt D*+ candidates", HistType::kTHnSparseF, hRecoNonPromptEPAxes);
        }

        std::vector<AxisSpec> hgenPromptAxes = {thnAxisPt, thnAxisNumPvContributors, thnAxisY, thnAxisCosThetaStarEP, thnAxisDausAcc, thnAxisResoChannelLc, thnAxisCharge, thnAxisCentrality};
        std::vector<AxisSpec> hgenNonPromptAxes = {thnAxisPt, thnAxisNumPvContributors, thnAxisY, thnAxisCosThetaStarEP, thnAxisPtB, thnAxisDausAcc, thnAxisResoChannelLc, thnAxisCharge, thnAxisCentrality};
        registry.add("hGenPromptEP", "THn for polarisation studies with cosThStar w.r.t. event plane axis and BDT scores for generated prompt D*+ candidates", HistType::kTHnSparseF, hgenPromptAxes);
        registry.add("hGenNonPromptEP", "THn for polarisation studies with cosThStar w.r.t. event plane axis and BDT scores for generated non-prompt D*+ candidates", HistType::kTHnSparseF, hgenNonPromptAxes);
        if (activatePartRecoDstar) {
          registry.add("hGenPartRecoPromptEP", "THn for polarisation studies with cosThStar w.r.t. event plane axis and BDT scores for partially reconstructed generated prompt D*+ candidates", HistType::kTHnSparseF, hgenPromptAxes);
          registry.add("hGenPartRecoNonPromptEP", "THn for polarisation studies with cosThStar w.r.t. event plane axis and BDT scores for partially reconstructed generated non-prompt D*+ candidates", HistType::kTHnSparseF, hgenNonPromptAxes);
        }
      }
    }

    /// control plots for Lc->pKPi
    if ((doprocessLcToPKPi || doprocessLcToPKPiWithMl || doprocessLcToPKPiMc || doprocessLcToPKPiMcWithMl) && lcPKPiChannels.activateTHnLcChannelMonitor) {
      registry.add("hMass2PairsLcPKPi", "THnSparse to monitor M2(Kpi), M2(pK), M2(ppi), pt correlation for Lc -> pKpi", HistType::kTHnSparseF, {thnAxisInvMass2KPiLcMonitoring, thnAxisInvMass2PKLcMonitoring, thnAxisInvMass2PPiLcMonitoring, thnAxisPt});
    }

    /// Event-plane related histograms
    if (doprocessResolEventPlane) {
      const AxisSpec axisCosDeltaPhi{1000, -1., 1., "cos(2(#Psi_{2}(A) #minus #Psi_{2}(B)))"};
      const AxisSpec axisPsi{180, -o2::constants::math::PIHalf, o2::constants::math::PIHalf, "#Psi_{2}"};

      registry.add("resolEvPlane/hEvPlaneAngleFV0A", ";centrality;#Psi_{2} (FV0A)", {HistType::kTH2F, {thnAxisCentrality, axisPsi}});
      registry.add("resolEvPlane/hEvPlaneAngleFT0A", ";centrality;#Psi_{2} (FT0A)", {HistType::kTH2F, {thnAxisCentrality, axisPsi}});
      registry.add("resolEvPlane/hEvPlaneAngleFT0C", ";centrality;#Psi_{2} (FT0C)", {HistType::kTH2F, {thnAxisCentrality, axisPsi}});
      registry.add("resolEvPlane/hEvPlaneAngleFT0M", ";centrality;#Psi_{2} (FT0M)", {HistType::kTH2F, {thnAxisCentrality, axisPsi}});
      registry.add("resolEvPlane/hEvPlaneAngleTPCpos", ";centrality;#Psi_{2} (TPC pos)", {HistType::kTH2F, {thnAxisCentrality, axisPsi}});
      registry.add("resolEvPlane/hEvPlaneAngleTPCneg", ";centrality;#Psi_{2} (TPC neg)", {HistType::kTH2F, {thnAxisCentrality, axisPsi}});
      registry.add("resolEvPlane/hEvPlaneAngleTPCtot", ";centrality;#Psi_{2} (TPC)", {HistType::kTH2F, {thnAxisCentrality, axisPsi}});

      registry.add("resolEvPlane/hResolEvPlaneFT0CFT0A", "hResolEvPlaneFT0CFT0A; centrality; cos(2(#Psi_{2}(FT0C) #minus #Psi_{2}(FT0A)))", {HistType::kTH2F, {thnAxisCentrality, axisCosDeltaPhi}});
      registry.add("resolEvPlane/hResolEvPlaneFT0CFV0A", "hResolEvPlaneFT0CFV0A; centrality; cos(2(#Psi_{2}(FT0C) #minus #Psi_{2}(FV0A)))", {HistType::kTH2F, {thnAxisCentrality, axisCosDeltaPhi}});
      registry.add("resolEvPlane/hResolEvPlaneFT0CTPCpos", "hResolEvPlaneFT0CTPCpos; centrality; cos(2(#Psi_{2}(FT0C) #minus #Psi_{2}(TPC pos)))", {HistType::kTH2F, {thnAxisCentrality, axisCosDeltaPhi}});
      registry.add("resolEvPlane/hResolEvPlaneFT0CTPCneg", "hResolEvPlaneFT0CTPCneg; centrality; cos(2(#Psi_{2}(FT0C) #minus #Psi_{2}(TPC neg)))", {HistType::kTH2F, {thnAxisCentrality, axisCosDeltaPhi}});
      registry.add("resolEvPlane/hResolEvPlaneFT0CTPCtot", "hResolEvPlaneFT0CTPCtot; centrality; cos(2(#Psi_{2}(FT0C) #minus #Psi_{2}(TPC tot)))", {HistType::kTH2F, {thnAxisCentrality, axisCosDeltaPhi}});
      registry.add("resolEvPlane/hResolEvPlaneFT0AFV0A", "hResolEvPlaneFT0AFV0A; centrality; cos(2(#Psi_{2}(FT0A) #minus #Psi_{2}(FV0A)))", {HistType::kTH2F, {thnAxisCentrality, axisCosDeltaPhi}});
      registry.add("resolEvPlane/hResolEvPlaneFT0ATPCpos", "hResolEvPlaneFT0ATPCpos; centrality; cos(2(#Psi_{2}(FT0A) #minus #Psi_{2}(TPC pos)))", {HistType::kTH2F, {thnAxisCentrality, axisCosDeltaPhi}});
      registry.add("resolEvPlane/hResolEvPlaneFT0ATPCneg", "hResolEvPlaneFT0ATPCneg; centrality; cos(2(#Psi_{2}(FT0A) #minus #Psi_{2}(TPC neg)))", {HistType::kTH2F, {thnAxisCentrality, axisCosDeltaPhi}});
      registry.add("resolEvPlane/hResolEvPlaneFT0ATPCtot", "hResolEvPlaneFT0ATPCtot; centrality; cos(2(#Psi_{2}(FT0A) #minus #Psi_{2}(TPC)))", {HistType::kTH2F, {thnAxisCentrality, axisCosDeltaPhi}});
      registry.add("resolEvPlane/hResolEvPlaneFT0MFV0A", "hResolEvPlaneFT0MFV0A; centrality; cos(2(#Psi_{2}(FV0A) #minus #Psi_{2}(FV0A)))", {HistType::kTH2F, {thnAxisCentrality, axisCosDeltaPhi}});
      registry.add("resolEvPlane/hResolEvPlaneFT0MTPCpos", "hResolEvPlaneFT0MTPCpos; centrality; cos(2(#Psi_{2}(FT0M) #minus #Psi_{2}(TPC pos)))", {HistType::kTH2F, {thnAxisCentrality, axisCosDeltaPhi}});
      registry.add("resolEvPlane/hResolEvPlaneFT0MTPCneg", "hResolEvPlaneFT0MTPCneg; centrality; cos(2(#Psi_{2}(FT0M) #minus #Psi_{2}(TPC neg)))", {HistType::kTH2F, {thnAxisCentrality, axisCosDeltaPhi}});
      registry.add("resolEvPlane/hResolEvPlaneFT0MTPCtot", "hResolEvPlaneFT0MTPCtot; centrality; cos(2(#Psi_{2}(FT0M) #minus #Psi_{2}(TPC tot)))", {HistType::kTH2F, {thnAxisCentrality, axisCosDeltaPhi}});
      registry.add("resolEvPlane/hResolEvPlaneFV0ATPCpos", "hResolEvPlaneFV0ATPCpos; centrality; cos(2(#Psi_{2}(FV0A) #minus #Psi_{2}(TPC pos)))", {HistType::kTH2F, {thnAxisCentrality, axisCosDeltaPhi}});
      registry.add("resolEvPlane/hResolEvPlaneFV0ATPCneg", "hResolEvPlaneFV0ATPCneg; centrality; cos(2(#Psi_{2}(FV0A) #minus #Psi_{2}(TPC neg)))", {HistType::kTH2F, {thnAxisCentrality, axisCosDeltaPhi}});
      registry.add("resolEvPlane/hResolEvPlaneFV0ATPCtot", "hResolEvPlaneFV0ATPCtot; centrality; cos(2(#Psi_{2}(FV0A) #minus #Psi_{2}(TPC)))", {HistType::kTH2F, {thnAxisCentrality, axisCosDeltaPhi}});
      registry.add("resolEvPlane/hResolEvPlaneTPCposTPCneg", "hResolEvPlaneTPCposTPCneg; centrality; cos(2(#Psi_{2}(TPC pos) #minus #Psi_{2}(TPC neg)))", {HistType::kTH2F, {thnAxisCentrality, axisCosDeltaPhi}});
    }

    // inv. mass hypothesis to loop over
    // e.g.: Lc->pKpi has the ambiguity pKpi vs. piKp
    if (doprocessLcToPKPi || doprocessLcToPKPiWithMl) {
      nMassHypos = charm_polarisation::MassHyposLcToPKPi::NMassHypoLcToPKPi;
    } else {
      // D*, Lc->pK0s
      nMassHypos = 1;
    }

    if (doprocessResolEventPlane || isLcPbPbData) {
      hfEvSel.init(registry);
      ccdb->setURL("http://alice-ccdb.cern.ch");
      ccdb->setCaching(true);
      ccdb->setLocalObjectValidityChecking();
    }
  }; // end init

  /// \param ptCharmHad is the pt of the candidate
  double sampleDeltaPhi(float ptCharmHad)
  {

    double y0 = 6.49e-2;
    double cons = 8.42e-1;
    double coef = -3.78e-1;
    double x0 = -6.37e-1;
    double norm = -3.64e-1;
    double mu = 4.68e-2;
    double sigma = 1.513;

    double sigmoid = y0 + (cons - y0) / (1 + std::exp(-coef * (ptCharmHad - x0)));
    double peak = norm * std::exp(-(ptCharmHad - mu) * (ptCharmHad - mu) / (2 * sigma * sigma));

    double v2 = sigmoid + peak;
    const double funcMax = 1.0 + 2.0 * std::abs(v2);

    while (true) {
      double deltaPhi = gRandom->Uniform(0, constants::math::TwoPI);
      double funcVal = gRandom->Uniform(0, funcMax);

      double funcDeltaPhi = 1.0 + 2.0 * v2 * std::cos(2.0 * deltaPhi);

      if (funcVal < funcDeltaPhi)
        return deltaPhi;
    }

    return -1.;
  }

  /// \param invMassCharmHad is the invariant-mass of the candidate
  /// \param ptCharmHad is the pt of the candidate
  /// \param numPvContributors is the number of PV contributors
  /// \param rapCharmHad is the rapidity of the candidate
  /// \param invMassD0 is the invariant-mass of the D0 daugher (only for D*+)
  /// \param invMassKPiLc is the invariant-mass of the K-pi pair (only for Lc+)
  /// \param invMassPKLc is the invariant-mass of the p-K pair (only for Lc+)
  /// \param invMassPPiLc is the invariant-mass of the p-pi pair (only for Lc+)
  /// \param cosThetaStar is the cosThetaStar of the candidate
  /// \param outputMl is the array with ML output scores
  /// \param isRotatedCandidate is a flag that keeps the info of the rotation of the candidate for bkg studies
  /// \param origin is the MC origin
  /// \param ptBhadMother is the pt of the b-hadron mother (only in case of non-prompt)
  /// \param resoChannelLc indicates the Lc decay channel (direct, resonant)
  /// \param absEtaMin is the minimum absolute eta of the daughter tracks
  /// \param numItsClsMin is the minimum number of ITS clusters of the daughter tracks
  /// \param numTpcClsMin is the minimum number of TPC clusters of the daughter tracks
  /// \param charge is the charge of the hadron
  /// \param nMuons is the number of muons from daughter decays
  /// \param isPartRecoDstar is a flag indicating if it is a partly reconstructed Dstar meson (MC only)
  template <charm_polarisation::DecayChannel Channel, bool WithMl, bool DoMc, charm_polarisation::CosThetaStarType CosThetaStarType, typename T>
  void fillRecoHistos(float invMassCharmHad, float ptCharmHad, T numPvContributors, float rapCharmHad, float invMassD0, float invMassKPiLc, float cosThetaStar, float phiEuler, std::array<float, 3> outputMl, int isRotatedCandidate, int8_t origin, float ptBhadMother, int8_t resoChannelLc, float absEtaMin, int numItsClsMin, int numTpcClsMin, int8_t charge, int8_t nMuons, bool isPartRecoDstar, float centrality = -999.f)
  {
    if constexpr (CosThetaStarType == charm_polarisation::CosThetaStarType::Helicity) { // Helicity
      if constexpr (!DoMc) {                                                            // data
        if constexpr (WithMl) {                                                         // with ML
          if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) {
            if (activateTrackingSys) {
              if (nBkgRotations > 0) {
                registry.fill(HIST("hHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, isRotatedCandidate);
              } else {
                registry.fill(HIST("hHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin);
              }
            } else {
              if (nBkgRotations > 0) {
                registry.fill(HIST("hHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], isRotatedCandidate);
              } else {
                registry.fill(HIST("hHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2]);
              }
            }
          } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
            registry.fill(HIST("hHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, isRotatedCandidate, charge);
            if (activateTHnEulerPhiMonitor) {
              registry.fill(HIST("hEulerPhiHelicity"), invMassCharmHad, ptCharmHad, invMassKPiLc, phiEuler, outputMl[0], /*outputMl[1],*/ outputMl[2], charge);
            }
          } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ -> pK0s
            registry.fill(HIST("hHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, charge);
            if (activateTHnEulerPhiMonitor) {
              registry.fill(HIST("hEulerPhiHelicity"), invMassCharmHad, ptCharmHad, phiEuler, outputMl[0], /*outputMl[1],*/ outputMl[2], charge);
            }
          }
        } else {                                                                       // without ML
          if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
            if (activateTrackingSys) {
              if (nBkgRotations > 0) {
                registry.fill(HIST("hHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, isRotatedCandidate);
              } else {
                registry.fill(HIST("hHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin);
              }
            } else {
              if (nBkgRotations > 0) {
                registry.fill(HIST("hHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, isRotatedCandidate);
              } else {
                registry.fill(HIST("hHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar);
              }
            }
          } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
            registry.fill(HIST("hHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, isRotatedCandidate, charge);
            if (activateTHnEulerPhiMonitor) {
              registry.fill(HIST("hEulerPhiHelicity"), invMassCharmHad, ptCharmHad, invMassKPiLc, phiEuler, charge);
            }
          } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ -> pK0s
            registry.fill(HIST("hHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, charge);
            if (activateTHnEulerPhiMonitor) {
              registry.fill(HIST("hEulerPhiHelicity"), invMassCharmHad, ptCharmHad, phiEuler, charge);
            }
          }
        }
      } else {                                                                           // MC --> no distinction among channels, since rotational bkg not supported
        if constexpr (WithMl) {                                                          // with ML
          if (origin == RecoDecay::OriginType::Prompt) {                                 // prompt
            if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
              if (activateTrackingSys) {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons);
                } else {
                  registry.fill(HIST("hPartRecoPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons);
                }
              } else {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons);
                } else {
                  registry.fill(HIST("hPartRecoPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons);
                }
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
              registry.fill(HIST("hRecoPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], resoChannelLc, absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecPromptEulerPhiHelicity"), invMassCharmHad, ptCharmHad, invMassKPiLc, phiEuler, outputMl[0], /*outputMl[1],*/ outputMl[2], resoChannelLc, charge);
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ -> pK0s
              registry.fill(HIST("hRecoPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecPromptEulerPhiHelicity"), invMassCharmHad, ptCharmHad, phiEuler, outputMl[0], /*outputMl[1],*/ outputMl[2], charge);
              }
            }
          } else {                                                                       // non-prompt
            if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
              if (activateTrackingSys) {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoNonPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother);
                } else {
                  registry.fill(HIST("hPartRecoNonPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother);
                }
              } else {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoNonPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons, ptBhadMother);
                } else {
                  registry.fill(HIST("hPartRecoNonPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons, ptBhadMother);
                }
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
              registry.fill(HIST("hRecoNonPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], resoChannelLc, absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecNonPromptEulerPhiHelicity"), invMassCharmHad, ptCharmHad, invMassKPiLc, phiEuler, outputMl[0], /*outputMl[1],*/ outputMl[2], resoChannelLc, charge);
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ -> pK0s
              registry.fill(HIST("hRecoNonPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecNonPromptEulerPhiHelicity"), invMassCharmHad, ptCharmHad, phiEuler, outputMl[0], /*outputMl[1],*/ outputMl[2], charge);
              }
            }
          }
        } else {                                                                         // without ML
          if (origin == RecoDecay::OriginType::Prompt) {                                 // prompt
            if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
              if (activateTrackingSys) {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons);
                } else {
                  registry.fill(HIST("hPartRecoPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons);
                }
              } else {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, nMuons);
                } else {
                  registry.fill(HIST("hPartRecoPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, nMuons);
                }
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
              registry.fill(HIST("hRecoPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, resoChannelLc, absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecPromptEulerPhiHelicity"), invMassCharmHad, ptCharmHad, invMassKPiLc, phiEuler, resoChannelLc, charge);
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ -> pK0s
              registry.fill(HIST("hRecoPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecPromptEulerPhiHelicity"), invMassCharmHad, ptCharmHad, phiEuler, charge);
              }
            }
          } else {                                                                       // non-prompt
            if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
              if (activateTrackingSys) {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoNonPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother);
                } else {
                  registry.fill(HIST("hPartRecoNonPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother);
                }
              } else {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoNonPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, nMuons, ptBhadMother);
                } else {
                  registry.fill(HIST("hPartRecoNonPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, nMuons, ptBhadMother);
                }
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
              registry.fill(HIST("hRecoNonPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, resoChannelLc, absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecNonPromptEulerPhiHelicity"), invMassCharmHad, ptCharmHad, invMassKPiLc, phiEuler, resoChannelLc, charge);
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ -> pK0s
              registry.fill(HIST("hRecoNonPromptHelicity"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecNonPromptEulerPhiHelicity"), invMassCharmHad, ptCharmHad, phiEuler, charge);
              }
            }
          }
        }
      }
    } else if constexpr (CosThetaStarType == charm_polarisation::CosThetaStarType::Production) { // Production
      if constexpr (!DoMc) {                                                                     // data
        if constexpr (WithMl) {                                                                  // with ML
          if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) {           // D*+
            if (activateTrackingSys) {
              if (nBkgRotations > 0) {
                registry.fill(HIST("hProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, isRotatedCandidate);
              } else {
                registry.fill(HIST("hProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin);
              }
            } else {
              if (nBkgRotations > 0) {
                registry.fill(HIST("hProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], isRotatedCandidate);
              } else {
                registry.fill(HIST("hProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2]);
              }
            }
          } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
            registry.fill(HIST("hProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, isRotatedCandidate, charge);
            if (activateTHnEulerPhiMonitor) {
              registry.fill(HIST("hEulerPhiProduction"), invMassCharmHad, ptCharmHad, invMassKPiLc, phiEuler, outputMl[0], /*outputMl[1],*/ outputMl[2], charge);
            }
          } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ -> pK0s
            registry.fill(HIST("hProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, charge);
            if (activateTHnEulerPhiMonitor) {
              registry.fill(HIST("hEulerPhiProduction"), invMassCharmHad, ptCharmHad, phiEuler, outputMl[0], /*outputMl[1],*/ outputMl[2], charge);
            }
          }
        } else {                                                                       // without ML
          if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
            if (activateTrackingSys) {
              if (nBkgRotations > 0) {
                registry.fill(HIST("hProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, isRotatedCandidate);
              } else {
                registry.fill(HIST("hProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin);
              }
            } else {
              if (nBkgRotations > 0) {
                registry.fill(HIST("hProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, isRotatedCandidate);
              } else {
                registry.fill(HIST("hProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar);
              }
            }
          } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
            registry.fill(HIST("hProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, isRotatedCandidate, charge);
            if (activateTHnEulerPhiMonitor) {
              registry.fill(HIST("hEulerPhiProduction"), invMassCharmHad, ptCharmHad, invMassKPiLc, phiEuler, charge);
            }
          } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ -> pK0s
            registry.fill(HIST("hProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, charge);
            if (activateTHnEulerPhiMonitor) {
              registry.fill(HIST("hEulerPhiProduction"), invMassCharmHad, ptCharmHad, phiEuler, charge);
            }
          }
        }
      } else {                                                                           // MC --> no distinction among channels, since rotational bkg not supported
        if constexpr (WithMl) {                                                          // with ML
          if (origin == RecoDecay::OriginType::Prompt) {                                 // prompt
            if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
              if (activateTrackingSys) {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons);
                } else {
                  registry.fill(HIST("hPartRecoPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons);
                }
              } else {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons);
                } else {
                  registry.fill(HIST("hPartRecoPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons);
                }
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
              registry.fill(HIST("hRecoPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], resoChannelLc, absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecPromptEulerPhiProduction"), invMassCharmHad, ptCharmHad, invMassKPiLc, phiEuler, outputMl[0], /*outputMl[1],*/ outputMl[2], resoChannelLc, charge);
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ -> pK0s
              registry.fill(HIST("hRecoPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecPromptEulerPhiProduction"), invMassCharmHad, ptCharmHad, phiEuler, outputMl[0], /*outputMl[1],*/ outputMl[2], charge);
              }
            }
          } else {                                                                       // non-prompt
            if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
              if (activateTrackingSys) {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoNonPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother);
                } else {
                  registry.fill(HIST("hPartRecoNonPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother);
                }
              } else {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoNonPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons, ptBhadMother);
                } else {
                  registry.fill(HIST("hPartRecoNonPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons, ptBhadMother);
                }
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
              registry.fill(HIST("hRecoNonPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], resoChannelLc, absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecNonPromptEulerPhiProduction"), invMassCharmHad, ptCharmHad, invMassKPiLc, phiEuler, outputMl[0], /*outputMl[1],*/ outputMl[2], resoChannelLc, charge);
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ -> pK0s
              registry.fill(HIST("hRecoNonPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecNonPromptEulerPhiProduction"), invMassCharmHad, ptCharmHad, phiEuler, outputMl[0], /*outputMl[1],*/ outputMl[2], charge);
              }
            }
          }
        } else {                                                                         // without ML
          if (origin == RecoDecay::OriginType::Prompt) {                                 // prompt
            if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
              if (activateTrackingSys) {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons);
                } else {
                  registry.fill(HIST("hPartRecoPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons);
                }
              } else {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, nMuons);
                } else {
                  registry.fill(HIST("hPartRecoPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, nMuons);
                }
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
              registry.fill(HIST("hRecoPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, resoChannelLc, absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecPromptEulerPhiProduction"), invMassCharmHad, ptCharmHad, invMassKPiLc, phiEuler, resoChannelLc, charge);
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ -> pK0s
              registry.fill(HIST("hRecoPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecPromptEulerPhiProduction"), invMassCharmHad, ptCharmHad, phiEuler, charge);
              }
            }
          } else {                                                                       // non-prompt
            if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
              if (activateTrackingSys) {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoNonPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother);
                } else {
                  registry.fill(HIST("hPartRecoNonPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother);
                }
              } else {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoNonPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, nMuons, ptBhadMother);
                } else {
                  registry.fill(HIST("hPartRecoNonPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, nMuons, ptBhadMother);
                }
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
              registry.fill(HIST("hRecoNonPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, resoChannelLc, absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecNonPromptEulerPhiProduction"), invMassCharmHad, ptCharmHad, invMassKPiLc, phiEuler, resoChannelLc, charge);
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ -> pK0s
              registry.fill(HIST("hRecoNonPromptProduction"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecNonPromptEulerPhiProduction"), invMassCharmHad, ptCharmHad, phiEuler, charge);
              }
            }
          }
        }
      }
    } else if constexpr (CosThetaStarType == charm_polarisation::CosThetaStarType::Beam) { // Beam
      if constexpr (!DoMc) {                                                               // data
        if constexpr (WithMl) {                                                            // with ML
          if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) {     // D*+
            if (activateTrackingSys) {
              if (nBkgRotations > 0) {
                registry.fill(HIST("hBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, isRotatedCandidate);
              } else {
                registry.fill(HIST("hBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin);
              }
            } else {
              if (nBkgRotations > 0) {
                registry.fill(HIST("hBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], isRotatedCandidate);
              } else {
                registry.fill(HIST("hBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2]);
              }
            }
          } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
            registry.fill(HIST("hBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, isRotatedCandidate, charge);
            if (activateTHnEulerPhiMonitor) {
              registry.fill(HIST("hEulerPhiBeam"), invMassCharmHad, ptCharmHad, invMassKPiLc, phiEuler, outputMl[0], /*outputMl[1],*/ outputMl[2], charge);
            }
          } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ -> pK0s
            registry.fill(HIST("hBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, charge);
            if (activateTHnEulerPhiMonitor) {
              registry.fill(HIST("hEulerPhiBeam"), invMassCharmHad, ptCharmHad, phiEuler, outputMl[0], /*outputMl[1],*/ outputMl[2], charge);
            }
          }
        } else {                                                                       // without ML
          if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
            if (activateTrackingSys) {
              if (nBkgRotations > 0) {
                registry.fill(HIST("hBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, isRotatedCandidate);
              } else {
                registry.fill(HIST("hBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin);
              }
            } else {
              if (nBkgRotations > 0) {
                registry.fill(HIST("hBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, isRotatedCandidate);
              } else {
                registry.fill(HIST("hBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar);
              }
            }
          } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
            registry.fill(HIST("hBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, isRotatedCandidate, charge);
            if (activateTHnEulerPhiMonitor) {
              registry.fill(HIST("hEulerPhiBeam"), invMassCharmHad, ptCharmHad, invMassKPiLc, phiEuler, charge);
            }
          } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ -> pK0s
            registry.fill(HIST("hBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, charge);
            if (activateTHnEulerPhiMonitor) {
              registry.fill(HIST("hEulerPhiBeam"), invMassCharmHad, ptCharmHad, phiEuler, charge);
            }
          }
        }
      } else {                                                                           // MC --> no distinction among channels, since rotational bkg not supported
        if constexpr (WithMl) {                                                          // with ML
          if (origin == RecoDecay::OriginType::Prompt) {                                 // prompt
            if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
              if (activateTrackingSys) {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons);
                } else {
                  registry.fill(HIST("hPartRecoPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons);
                }
              } else {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons);
                } else {
                  registry.fill(HIST("hPartRecoPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons);
                }
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
              registry.fill(HIST("hRecoPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], resoChannelLc, absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecPromptEulerPhiBeam"), invMassCharmHad, ptCharmHad, invMassKPiLc, phiEuler, outputMl[0], /*outputMl[1],*/ outputMl[2], resoChannelLc, charge);
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ -> pK0s
              registry.fill(HIST("hRecoPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecPromptEulerPhiBeam"), invMassCharmHad, ptCharmHad, phiEuler, outputMl[0], /*outputMl[1],*/ outputMl[2], charge);
              }
            }
          } else {                                                                       // non-prompt
            if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
              if (activateTrackingSys) {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoNonPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother);
                } else {
                  registry.fill(HIST("hPartRecoNonPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother);
                }
              } else {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoNonPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons, ptBhadMother);
                } else {
                  registry.fill(HIST("hPartRecoNonPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons, ptBhadMother);
                }
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
              registry.fill(HIST("hRecoNonPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], resoChannelLc, absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecNonPromptEulerPhiBeam"), invMassCharmHad, ptCharmHad, invMassKPiLc, phiEuler, outputMl[0], /*outputMl[1],*/ outputMl[2], resoChannelLc, charge);
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ -> pK0s
              registry.fill(HIST("hRecoNonPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecNonPromptEulerPhiBeam"), invMassCharmHad, ptCharmHad, phiEuler, outputMl[0], /*outputMl[1],*/ outputMl[2], charge);
              }
            }
          }
        } else {                                                                         // without ML
          if (origin == RecoDecay::OriginType::Prompt) {                                 // prompt
            if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
              if (activateTrackingSys) {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons);
                } else {
                  registry.fill(HIST("hPartRecoPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons);
                }
              } else {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, nMuons);
                } else {
                  registry.fill(HIST("hPartRecoPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, nMuons);
                }
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
              registry.fill(HIST("hRecoPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, resoChannelLc, absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecPromptEulerPhiBeam"), invMassCharmHad, ptCharmHad, invMassKPiLc, phiEuler, resoChannelLc, charge);
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ -> pK0s
              registry.fill(HIST("hRecoPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecPromptEulerPhiBeam"), invMassCharmHad, ptCharmHad, phiEuler, charge);
              }
            }
          } else {                                                                       // non-prompt
            if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
              if (activateTrackingSys) {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoNonPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother);
                } else {
                  registry.fill(HIST("hPartRecoNonPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother);
                }
              } else {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoNonPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, nMuons, ptBhadMother);
                } else {
                  registry.fill(HIST("hPartRecoNonPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, nMuons, ptBhadMother);
                }
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
              registry.fill(HIST("hRecoNonPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, resoChannelLc, absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecNonPromptEulerPhiBeam"), invMassCharmHad, ptCharmHad, invMassKPiLc, phiEuler, resoChannelLc, charge);
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ -> pK0s
              registry.fill(HIST("hRecoNonPromptBeam"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, charge);
              if (activateTHnEulerPhiMonitor) {
                registry.fill(HIST("hRecNonPromptEulerPhiBeam"), invMassCharmHad, ptCharmHad, phiEuler, charge);
              }
            }
          }
        }
      }
    } else if constexpr (CosThetaStarType == charm_polarisation::CosThetaStarType::Random) { // Random
      if constexpr (!DoMc) {                                                                 // data
        if constexpr (WithMl) {                                                              // with ML
          if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) {       // D*+
            if (activateTrackingSys) {
              if (nBkgRotations > 0) {
                registry.fill(HIST("hRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, isRotatedCandidate);
              } else {
                registry.fill(HIST("hRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin);
              }
            } else {
              if (nBkgRotations > 0) {
                registry.fill(HIST("hRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], isRotatedCandidate);
              } else {
                registry.fill(HIST("hRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2]);
              }
            }
          } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
            registry.fill(HIST("hRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, isRotatedCandidate, charge);
          } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ -> pK0s
            registry.fill(HIST("hRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, charge);
          }
        } else {                                                                       // without ML
          if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
            if (activateTrackingSys) {
              if (nBkgRotations > 0) {
                registry.fill(HIST("hRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, isRotatedCandidate);
              } else {
                registry.fill(HIST("hRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin);
              }
            } else {
              if (nBkgRotations > 0) {
                registry.fill(HIST("hRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, isRotatedCandidate);
              } else {
                registry.fill(HIST("hRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar);
              }
            }
          } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
            registry.fill(HIST("hRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, isRotatedCandidate, charge);
          } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ -> pK0s
            registry.fill(HIST("hRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, charge);
          }
        }
      } else {                                                                           // MC --> no distinction among channels, since rotational bkg not supported
        if constexpr (WithMl) {                                                          // with ML
          if (origin == RecoDecay::OriginType::Prompt) {                                 // prompt
            if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
              if (activateTrackingSys) {
                if (!isPartRecoDstar) {
                  if (doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb) {
                    registry.fill(HIST("hRecoPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons, centrality);
                  } else {
                    registry.fill(HIST("hRecoPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons);
                  }
                } else {
                  if (doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb) {
                    registry.fill(HIST("hPartRecoPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons, centrality);
                  } else {
                    registry.fill(HIST("hPartRecoPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons);
                  }
                }
              } else {
                if (!isPartRecoDstar) {
                  if (doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb) {
                    registry.fill(HIST("hRecoPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons, centrality);
                  } else {
                    registry.fill(HIST("hRecoPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons);
                  }
                } else {
                  if (doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb) {
                    registry.fill(HIST("hPartRecoPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons, centrality);
                  } else {
                    registry.fill(HIST("hPartRecoPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons);
                  }
                }
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
              registry.fill(HIST("hRecoPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], resoChannelLc, absEtaMin, numItsClsMin, numTpcClsMin, charge);
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ -> pK0s
              registry.fill(HIST("hRecoPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, charge);
            }
          } else {                                                                       // non-prompt
            if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
              if (activateTrackingSys) {
                if (!isPartRecoDstar) {
                  if (doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb) {
                    registry.fill(HIST("hRecoNonPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother, centrality);
                  } else {
                    registry.fill(HIST("hRecoNonPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother);
                  }
                } else {
                  if (doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb) {
                    registry.fill(HIST("hPartRecoNonPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother, centrality);
                  } else {
                    registry.fill(HIST("hPartRecoNonPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother);
                  }
                }
              } else {
                if (!isPartRecoDstar) {
                  if (doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb) {
                    registry.fill(HIST("hRecoNonPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons, ptBhadMother, centrality);
                  } else {
                    registry.fill(HIST("hRecoNonPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons, ptBhadMother);
                  }
                } else {
                  if (doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb) {
                    registry.fill(HIST("hPartRecoNonPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons, ptBhadMother, centrality);
                  } else {
                    registry.fill(HIST("hPartRecoNonPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons, ptBhadMother);
                  }
                }
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
              registry.fill(HIST("hRecoNonPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], resoChannelLc, absEtaMin, numItsClsMin, numTpcClsMin, charge);
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ -> pK0s
              registry.fill(HIST("hRecoNonPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, charge);
            }
          }
        } else {                                                                         // without ML
          if (origin == RecoDecay::OriginType::Prompt) {                                 // prompt
            if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
              if (!isPartRecoDstar) {
                if (doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb) {
                  registry.fill(HIST("hRecoPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons, centrality);
                } else {
                  registry.fill(HIST("hRecoPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons);
                }
              } else {
                if (doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb) {
                  registry.fill(HIST("hPartRecoPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons, centrality);
                } else {
                  registry.fill(HIST("hPartRecoPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons);
                }
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
              registry.fill(HIST("hRecoPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, resoChannelLc, absEtaMin, numItsClsMin, numTpcClsMin, charge);
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { //  Lc+ -> pK0s
              registry.fill(HIST("hRecoPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, charge);
            }
          } else {                                                                       // non-prompt
            if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
              if (!isPartRecoDstar) {
                if (doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb) {
                  registry.fill(HIST("hRecoNonPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother, centrality);
                } else {
                  registry.fill(HIST("hRecoNonPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother);
                }
              } else {
                if (doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb) {
                  registry.fill(HIST("hPartRecoNonPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother, centrality);
                } else {
                  registry.fill(HIST("hPartRecoNonPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother);
                }
              }
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) { // Lc+
              registry.fill(HIST("hRecoNonPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassKPiLc, cosThetaStar, resoChannelLc, absEtaMin, numItsClsMin, numTpcClsMin, charge);
            } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ -> pK0s
              registry.fill(HIST("hRecoNonPromptRandom"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, charge);
            }
          }
        }
      }
    } else if constexpr (CosThetaStarType == charm_polarisation::CosThetaStarType::EP) { // EP
      if constexpr (!DoMc) {                                                             // data
        if constexpr (WithMl) {                                                          // with ML
          if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) {   // D*+
            if (activateTrackingSys) {
              if (nBkgRotations > 0) {
                registry.fill(HIST("hEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, isRotatedCandidate, centrality);
                if (activateTHnSparsePhiAndCosSqStarEP && ptCharmHad > ptMinCosPhiCosSqTheta) {
                  registry.fill(HIST("hCosPhiCosSqThetaEP"), invMassCharmHad, ptCharmHad, std::abs(rapCharmHad), std::cos(2 * phiEuler), cosThetaStar * cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], centrality);
                }
              } else {
                registry.fill(HIST("hEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, centrality);
                if (activateTHnSparsePhiAndCosSqStarEP && ptCharmHad > ptMinCosPhiCosSqTheta) {
                  registry.fill(HIST("hCosPhiCosSqThetaEP"), invMassCharmHad, ptCharmHad, std::abs(rapCharmHad), std::cos(2 * phiEuler), cosThetaStar * cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], centrality);
                }
              }
            } else {
              if (nBkgRotations > 0) {
                registry.fill(HIST("hEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], isRotatedCandidate, centrality);
                if (activateTHnSparsePhiAndCosSqStarEP && ptCharmHad > ptMinCosPhiCosSqTheta) {
                  registry.fill(HIST("hCosPhiCosSqThetaEP"), invMassCharmHad, ptCharmHad, std::abs(rapCharmHad), std::cos(2 * phiEuler), cosThetaStar * cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], centrality);
                }
              } else {
                registry.fill(HIST("hEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], centrality);
                if (activateTHnSparsePhiAndCosSqStarEP && ptCharmHad > ptMinCosPhiCosSqTheta) {
                  registry.fill(HIST("hCosPhiCosSqThetaEP"), invMassCharmHad, ptCharmHad, std::abs(rapCharmHad), std::cos(2 * phiEuler), cosThetaStar * cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], centrality);
                }
              }
            }
          }
        } else {
          if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
            if (activateTrackingSys) {
              if (nBkgRotations > 0) {
                registry.fill(HIST("hEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, isRotatedCandidate, centrality);
              } else {
                registry.fill(HIST("hEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, centrality);
              }
            } else {
              if (nBkgRotations > 0) {
                registry.fill(HIST("hEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, isRotatedCandidate, centrality);
              } else {
                registry.fill(HIST("hEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, centrality);
              }
            }
          }
        }
      } else {
        if constexpr (WithMl) {                                                          // with ML
          if (origin == RecoDecay::OriginType::Prompt) {                                 // prompt
            if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
              if (activateTrackingSys) {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoPromptEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons, centrality);
                } else {
                  registry.fill(HIST("hPartRecoPromptEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons, centrality);
                }
              } else {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoPromptEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons, centrality);
                } else {
                  registry.fill(HIST("hPartRecoPromptEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons, centrality);
                }
              }
            }
          } else {                                                                       // non-prompt
            if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
              if (activateTrackingSys) {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoNonPromptEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother, centrality);
                } else {
                  registry.fill(HIST("hPartRecoNonPromptEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother, centrality);
                }
              } else {
                if (!isPartRecoDstar) {
                  registry.fill(HIST("hRecoNonPromptEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons, ptBhadMother, centrality);
                } else {
                  registry.fill(HIST("hPartRecoNonPromptEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, outputMl[0], /*outputMl[1],*/ outputMl[2], nMuons, ptBhadMother, centrality);
                }
              }
            }
          }
        } else {
          if (origin == RecoDecay::OriginType::Prompt) {                                 // prompt
            if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
              if (!isPartRecoDstar) {
                if (activateTrackingSys) {
                  registry.fill(HIST("hRecoPromptEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons, centrality);
                } else {
                  registry.fill(HIST("hRecoPromptEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, nMuons, centrality);
                }
              } else {
                if (activateTrackingSys) {
                  registry.fill(HIST("hPartRecoPromptEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons, centrality);
                } else {
                  registry.fill(HIST("hPartRecoPromptEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, nMuons, centrality);
                }
              }
            }
          } else {                                                                       // non-prompt
            if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
              if (!isPartRecoDstar) {
                if (activateTrackingSys) {
                  registry.fill(HIST("hRecoNonPromptEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother, centrality);
                } else {
                  registry.fill(HIST("hRecoNonPromptEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, nMuons, ptBhadMother, centrality);
                }
              } else {
                if (activateTrackingSys) {
                  registry.fill(HIST("hPartRecoNonPromptEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, absEtaMin, numItsClsMin, numTpcClsMin, nMuons, ptBhadMother, centrality);
                } else {
                  registry.fill(HIST("hPartRecoNonPromptEP"), invMassCharmHad, ptCharmHad, numPvContributors, std::abs(rapCharmHad), invMassD0, cosThetaStar, nMuons, ptBhadMother, centrality);
                }
              }
            }
          }
        }
      }
    }
  }

  /// \param ptCharmHad is the pt of the particle
  /// \param numPvContributors is the number of PV contributors
  /// \param rapCharmHad is the rapidity of the particle
  /// \param cosThetaStar is the cosThetaStar of the particle
  /// \param origin is the MC origin
  /// \param ptBhadMother is the pt of the b-hadron mother (only in case of non-prompt)
  /// \param areDausInAcc is a flag indicating whether the daughters are in acceptance or not
  /// \param resoChannelLc indicates the Lc decay channel (direct, resonant)
  /// \param isPartRecoDstar is a flag indicating if it is a partly reconstructed Dstar->D0pi->Kpipipi0 meson (MC only)
  template <charm_polarisation::CosThetaStarType CosThetaStarType, charm_polarisation::DecayChannel Channel, typename T>
  void fillGenHistos(float ptCharmHad, T numPvContributors, float rapCharmHad, float cosThetaStar, int8_t origin, float ptBhadMother, bool areDausInAcc, uint8_t resoChannelLc, int8_t charge, bool isPartRecoDstar, float centrality = -999.f)
  {
    if constexpr (CosThetaStarType == charm_polarisation::CosThetaStarType::Helicity) { // Helicity
      if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) {            // Lc+ -> pK0s remove the axis of resochannel
        if (origin == RecoDecay::OriginType::Prompt) {
          registry.fill(HIST("hGenPromptHelicity"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, areDausInAcc, charge);
        } else { // non-prompt
          registry.fill(HIST("hGenNonPromptHelicity"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, ptBhadMother, areDausInAcc, charge);
        }
      } else { // Dstar or Lc->pKpi
        if (origin == RecoDecay::OriginType::Prompt) {
          if (!isPartRecoDstar) {
            registry.fill(HIST("hGenPromptHelicity"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, areDausInAcc, resoChannelLc, charge);
          } else {
            registry.fill(HIST("hGenPartRecoPromptHelicity"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, areDausInAcc, resoChannelLc, charge);
          }
        } else { // non-prompt
          if (!isPartRecoDstar) {
            registry.fill(HIST("hGenNonPromptHelicity"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, ptBhadMother, areDausInAcc, resoChannelLc, charge);
          } else {
            registry.fill(HIST("hGenPartRecoNonPromptHelicity"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, ptBhadMother, areDausInAcc, resoChannelLc, charge);
          }
        }
      }
    } else if constexpr (CosThetaStarType == charm_polarisation::CosThetaStarType::Production) { // Production
      if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) {                     // Lc+ -> pK0s remove the axis of resochannel
        if (origin == RecoDecay::OriginType::Prompt) {
          registry.fill(HIST("hGenPromptProduction"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, areDausInAcc, charge);
        } else { // non-prompt
          registry.fill(HIST("hGenNonPromptProduction"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, ptBhadMother, areDausInAcc, charge);
        }
      } else { // Dstar or Lc->pKpi
        if (origin == RecoDecay::OriginType::Prompt) {
          if (!isPartRecoDstar) {
            registry.fill(HIST("hGenPromptProduction"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, areDausInAcc, resoChannelLc, charge);
          } else {
            registry.fill(HIST("hGenPartRecoPromptProduction"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, areDausInAcc, resoChannelLc, charge);
          }
        } else { // non-prompt
          if (!isPartRecoDstar) {
            registry.fill(HIST("hGenNonPromptProduction"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, ptBhadMother, areDausInAcc, resoChannelLc, charge);
          } else {
            registry.fill(HIST("hGenPartRecoNonPromptProduction"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, ptBhadMother, areDausInAcc, resoChannelLc, charge);
          }
        }
      }
    } else if constexpr (CosThetaStarType == charm_polarisation::CosThetaStarType::Beam) { // Beam
      if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) {               // Lc+ -> pK0s remove the axis of resochannel
        if (origin == RecoDecay::OriginType::Prompt) {                                     // prompt
          registry.fill(HIST("hGenPromptBeam"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, areDausInAcc, charge);
        } else { // non-prompt
          registry.fill(HIST("hGenNonPromptBeam"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, ptBhadMother, areDausInAcc, charge);
        }
      } else { // Dstar or Lc->pKpi
        if (origin == RecoDecay::OriginType::Prompt) {
          if (!isPartRecoDstar) {
            registry.fill(HIST("hGenPromptBeam"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, areDausInAcc, resoChannelLc, charge);
          } else {
            registry.fill(HIST("hGenPartRecoPromptBeam"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, areDausInAcc, resoChannelLc, charge);
          }
        } else { // non-prompt
          if (!isPartRecoDstar) {
            registry.fill(HIST("hGenNonPromptBeam"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, ptBhadMother, areDausInAcc, resoChannelLc, charge);
          } else {
            registry.fill(HIST("hGenPartRecoNonPromptBeam"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, ptBhadMother, areDausInAcc, resoChannelLc, charge);
          }
        }
      }
    } else if constexpr (CosThetaStarType == charm_polarisation::CosThetaStarType::Random) { // Random
      if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) {                 // Lc+ -> pK0s remove the axis of resochannel
        if (origin == RecoDecay::OriginType::Prompt) {
          registry.fill(HIST("hGenPromptRandom"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, areDausInAcc, charge);
        } else { // non-prompt
          registry.fill(HIST("hGenNonPromptRandom"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, ptBhadMother, areDausInAcc, charge);
        }
      } else { // Dstar or Lc->pKpi
        if (origin == RecoDecay::OriginType::Prompt) {
          if (!isPartRecoDstar) {
            if (doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb) {
              registry.fill(HIST("hGenPromptRandom"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, areDausInAcc, resoChannelLc, charge, centrality);
            } else {
              registry.fill(HIST("hGenPromptRandom"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, areDausInAcc, resoChannelLc, charge);
            }
          } else {
            if (doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb) {
              registry.fill(HIST("hGenPartRecoPromptRandom"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, areDausInAcc, resoChannelLc, charge, centrality);
            } else {
              registry.fill(HIST("hGenPartRecoPromptRandom"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, areDausInAcc, resoChannelLc, charge);
            }
          }
        } else { // non-prompt
          if (!isPartRecoDstar) {
            if (doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb) {
              registry.fill(HIST("hGenNonPromptRandom"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, ptBhadMother, areDausInAcc, resoChannelLc, charge, centrality);
            } else {
              registry.fill(HIST("hGenNonPromptRandom"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, ptBhadMother, areDausInAcc, resoChannelLc, charge);
            }
          } else {
            if (doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb) {
              registry.fill(HIST("hGenPartRecoNonPromptRandom"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, ptBhadMother, areDausInAcc, resoChannelLc, charge, centrality);
            } else {
              registry.fill(HIST("hGenPartRecoNonPromptRandom"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, ptBhadMother, areDausInAcc, resoChannelLc, charge);
            }
          }
        }
      }
    } else if constexpr (CosThetaStarType == charm_polarisation::CosThetaStarType::EP) { // EP
                                                                                         // Dstar or Lc->pKpi
      if (origin == RecoDecay::OriginType::Prompt) {
        if (!isPartRecoDstar) {
          registry.fill(HIST("hGenPromptEP"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, areDausInAcc, resoChannelLc, charge, centrality);
        } else {
          registry.fill(HIST("hGenPartRecoPromptEP"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, areDausInAcc, resoChannelLc, charge, centrality);
        }
      } else { // non-prompt
        if (!isPartRecoDstar) {
          registry.fill(HIST("hGenNonPromptEP"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, ptBhadMother, areDausInAcc, resoChannelLc, charge, centrality);
        } else {
          registry.fill(HIST("hGenPartRecoNonPromptEP"), ptCharmHad, numPvContributors, std::abs(rapCharmHad), cosThetaStar, ptBhadMother, areDausInAcc, resoChannelLc, charge, centrality);
        }
      }
    }
  }

  /// \param numPvContributors is the number of PV contributors
  /// \param nCands is the number of candidates associated to a collision
  /// \param nCandsInMass is the number of candidates in the signal mass region associated to a colslision
  void fillMultHistos(int numPvContributors, int nCands, int nCandsInMass)
  {
    registry.fill(HIST("hNumPvContributorsAll"), numPvContributors);
    if (nCands > 0) {
      registry.fill(HIST("hNumPvContributorsCand"), numPvContributors);
    }
    if (nCandsInMass > 0) {
      registry.fill(HIST("hNumPvContributorsCandInMass"), numPvContributors);
    }
  }

  /// \param invMass is the invariant mass
  /// \return true if candidate in signal region
  template <charm_polarisation::DecayChannel Channel>
  bool isInSignalRegion(float invMass)
  {
    float invMassMin{0.f};
    float invMassMax{0.f};
    if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) { // D*+
      invMassMin = 0.142f;
      invMassMax = 0.15f;
      if (invMassMin < invMass && invMass < invMassMax) {
        return true;
      }
    } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi || Channel == charm_polarisation::DecayChannel::LcToPK0S) { // Lc+ (to be tuned!)
      invMassMin = 2.25f;
      invMassMax = 2.35f;
      if (invMassMin < invMass && invMass < invMassMax) {
        return true;
      }
    }

    return false;
  }

  /// \param daughter is the daughter particle
  /// \param ptMin is the minimum pt
  /// \param etaMax is the maximum eta
  /// \return true if daughter is in acceptance
  template <typename Part>
  bool isDaughterInAcceptance(Part const& daughter, float ptMin, float etaMax)
  {
    if (daughter.pt() < ptMin) {
      return false;
    }
    if (std::abs(daughter.eta()) > etaMax) {
      return false;
    }

    return true;
  }

  /// \param prongTrack is the track we want to find the mother of
  /// \param idMothers is the vector containing the mother IDs
  /// \param particles are the MC particles
  template <typename Trk, typename Part>
  void searchFirstLevelMother(Trk const& prongTrack, std::vector<int>& idMothers, Part const& /*particles*/)
  {
    /// particle associated to the prong track
    if (!prongTrack.has_mcParticle()) {
      return;
    }
    auto prongParticle = prongTrack.template mcParticle_as<Part>();
    /// leave the vector of mother indices empty if the currect paticle has no mothers
    if (!prongParticle.has_mothers()) {
      return;
    }
    // loop over the mother particles of the analysed particle
    for (auto iMother = prongParticle.mothersIds().front(); iMother <= prongParticle.mothersIds().back(); ++iMother) {
      idMothers.push_back(iMother);
      break; // we keep only the first one
    }
  };

  /// prongTracks is the vector of daughter tracks
  /// etaMin is the minimum eta
  /// nItsClsMin is the minumum number of clusters in ITS
  /// nTpcClsMin is the minumum number of clusters in TPC
  template <typename Trk>
  void getTrackingInfos(std::vector<Trk> const& prongTracks, float& etaMin, int& nItsClsMin, int& nTpcClsMin)
  {
    etaMin = 10.f;
    nItsClsMin = 10;
    nTpcClsMin = 1000;

    for (const auto& track : prongTracks) {
      if (std::abs(track.eta()) < etaMin) {
        etaMin = std::abs(track.eta());
      }
      if (track.itsNCls() < nItsClsMin) {
        nItsClsMin = track.itsNCls();
      }
      if (track.tpcNClsCrossedRows() < nTpcClsMin) {
        nTpcClsMin = track.tpcNClsCrossedRows();
      }
    }
  }

  /// \param candidates are the selected candidates
  /// \param bkgRotationId is the id for the background rotation
  /// \param numPvContributors is the number of PV contributors
  /// \param particles are the generated particles
  /// \param tracks are the reconstructed tracks
  /// \return true if candidate in signal region
  template <charm_polarisation::DecayChannel Channel, bool WithMl, bool DoMc, bool StudyLcPkPiBkgMc = false, bool WithEp = false, typename Cand, typename Part, typename Trk, typename T, typename QVecs = void>
  bool runPolarisationAnalysis(Cand const& candidate, int bkgRotationId, T numPvContributors, Part const& particles, Trk const& /*tracks*/, float centrality = -999.f, QVecs const* qVecs = nullptr, double lcLongResolution = 1., const TH3D* lcLongAcceptancePlus = nullptr, const TH3D* lcLongAcceptanceMinus = nullptr)
  {
    if constexpr (WithEp && !DoMc) {
      if (qVecs == nullptr) {
        LOGF(fatal, "EP analysis requested but qVecs == nullptr");
      }
      if (centrality < -900.f) {
        LOGF(fatal, "EP analysis requested but centrality is invalid");
      }
    }

    constexpr std::size_t NScores{3u};

    bool isCandidateInSignalRegion{false};
    int8_t origin{RecoDecay::OriginType::None};
    int8_t massHypoMcTruth{-1};
    float ptBhadMother{-1.f};
    int8_t resoChannelLc = -1;
    int8_t charge = -99;
    bool partRecoDstar{false};
    if constexpr (DoMc) {
      if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) {
        partRecoDstar = std::abs(candidate.flagMcMatchRec()) == hf_decay::hf_cand_dstar::DecayChannelMain::DstarToPiKPiPi0 && std::abs(candidate.flagMcMatchRecD0()) == hf_decay::hf_cand_2prong::DecayChannelMain::D0ToPiKPi0;
        bool const signalDstar = std::abs(candidate.flagMcMatchRec()) == hf_decay::hf_cand_dstar::DecayChannelMain::DstarToPiKPi && std::abs(candidate.flagMcMatchRecD0()) == hf_decay::hf_cand_2prong::DecayChannelMain::D0ToPiK;
        if (!signalDstar && (!partRecoDstar || !activatePartRecoDstar)) { // this candidate is not signal and not partially reconstructed signal, skip
          return isCandidateInSignalRegion;
        }
        origin = candidate.originMcRec();
        ptBhadMother = candidate.ptBhadMotherPart();
        int const pdgBhadMother = candidate.pdgBhadMotherPart();
        // For unknown reasons there are charm hadrons coming directly from beauty diquarks without an intermediate B-hadron which have an unreasonable correlation between the pT of the charm hadron and the beauty mother. We also remove charm hadrons from quarkonia.
        if (origin == RecoDecay::OriginType::NonPrompt && (pdgBhadMother == 5101 || pdgBhadMother == 5103 || pdgBhadMother == 5201 || pdgBhadMother == 5203 || pdgBhadMother == 5301 || pdgBhadMother == 5303 || pdgBhadMother == 5401 || pdgBhadMother == 5403 || pdgBhadMother == 5503 || pdgBhadMother == 553 || pdgBhadMother == 555 || pdgBhadMother == 557)) { // o2-linter: disable=pdg/explicit-code, magic-number (constants not in the PDG header)
          return isCandidateInSignalRegion;
        }
      } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) {
        if constexpr (!StudyLcPkPiBkgMc) {                                                                    // skip this if studyLcPKPiBkgMc is true, since we are interested in background
          if (std::abs(candidate.flagMcMatchRec()) != hf_decay::hf_cand_3prong::DecayChannelMain::LcToPKPi) { // this candidate is not signal, skip
            return isCandidateInSignalRegion;
          }
          origin = candidate.originMcRec();
          if (candidate.isCandidateSwapped()) {
            massHypoMcTruth = charm_polarisation::MassHyposLcToPKPi::PiKP;
          } else {
            massHypoMcTruth = charm_polarisation::MassHyposLcToPKPi::PKPi;
          }
          resoChannelLc = candidate.flagMcDecayChanRec(); /// 0: direct; 1: Λc± → p± K*; 2: Λc± → Δ(1232)±± K∓; 3: Λc± → Λ(1520) π±
        }

        /// Lc electric charge from MC truth
        /// This is checked when the reconstructed 3-prong candidate is matched to MC with RecoDecay::getMatchedMCRec
        int8_t const flagMc = candidate.flagMcMatchRec();
        charge = std::abs(flagMc) > 0 ? flagMc / std::abs(flagMc) : 0; /// 0 should never happen, debug protection
      } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) {
        int8_t const flagMc = candidate.flagMcMatchRec();
        if (std::abs(flagMc) != 1) {
          return isCandidateInSignalRegion;
        }
        origin = candidate.originMcRec();
        charge = (flagMc > 0) ? 1 : -1;
      }
    } else {
      /// data
      if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi || Channel == charm_polarisation::DecayChannel::LcToPK0S) {
        /// Calculate the electric charge from reconstructed daughter tracks
        /// Lc charge == first daughter charge
        auto trackProng0 = candidate.template prong0_as<Trk>();
        charge = static_cast<int8_t>(trackProng0.sign());
      }
    }

    // loop over mass hypotheses
    for (uint8_t iMass = 0u; iMass < nMassHypos; iMass++) {

      // variable definition
      float pxDau{-1000.f}, pyDau{-1000.f}, pzDau{-1000.f};
      float pxCharmHad{-1000.f}, pyCharmHad{-1000.f}, pzCharmHad{-1000.f};
      double massDau{0.}, invMassCharmHad{0.}, invMassCharmHadForSparse{0.}, invMassD0{0.}, invMassKPiLc{0.}, invMassPKLc{0.}, invMassPPiLc{0.};
      float rapidity{-999.f};
      std::array<float, 3> outputMl{-1.f, -1.f, -1.f};
      int isRotatedCandidate = 0; // currently meaningful only for Lc->pKpi

      if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) {
        // Dstar analysis
        // polarization measured from the soft-pion daughter (*)

        massDau = MassPiPlus; // (*)
        const float bkgRotAngle = (bkgRotationId > 0) ? minRotAngleMultByPi * constants::math::PI + bkgRotationAngleStep * (bkgRotationId - 1) : 0;

        std::array<float, 3> threeVecSoftPi{candidate.pxSoftPi() * std::cos(bkgRotAngle) - candidate.pySoftPi() * std::sin(bkgRotAngle), candidate.pxSoftPi() * std::sin(bkgRotAngle) + candidate.pySoftPi() * std::cos(bkgRotAngle), candidate.pzSoftPi()}; // we rotate the soft pion
        std::array<float, 3> threeVecD0Prong0{candidate.pVectorProng0()};
        std::array<float, 3> threeVecD0Prong1{candidate.pVectorProng1()};
        if (bkgRotationId > 0) {
          isRotatedCandidate = 1;
          pxDau = threeVecSoftPi[0];
          pyDau = threeVecSoftPi[1];
          pzDau = threeVecSoftPi[2];
          pxCharmHad = threeVecSoftPi[0] + threeVecD0Prong0[0] + threeVecD0Prong1[0];
          pyCharmHad = threeVecSoftPi[1] + threeVecD0Prong0[1] + threeVecD0Prong1[1];
          pzCharmHad = threeVecSoftPi[2] + threeVecD0Prong0[2] + threeVecD0Prong1[2];
          if (candidate.signSoftPi() > 0) {
            invMassCharmHad = RecoDecay::m(std::array{threeVecD0Prong0, threeVecD0Prong1, threeVecSoftPi}, std::array{MassPiPlus, MassKaonCharged, MassPiPlus});
            invMassD0 = RecoDecay::m(std::array{threeVecD0Prong0, threeVecD0Prong1}, std::array{MassPiPlus, MassKaonCharged});
          } else {
            invMassCharmHad = RecoDecay::m(std::array{threeVecD0Prong0, threeVecD0Prong1, threeVecSoftPi}, std::array{MassKaonCharged, MassPiPlus, MassPiPlus});
            invMassD0 = RecoDecay::m(std::array{threeVecD0Prong0, threeVecD0Prong1}, std::array{MassKaonCharged, MassPiPlus});
          }
          rapidity = RecoDecay::y(std::array{pxCharmHad, pyCharmHad, pzCharmHad}, MassDStar);
        } else {
          isRotatedCandidate = 0;
          pxDau = candidate.pxSoftPi();
          pyDau = candidate.pySoftPi();
          pzDau = candidate.pzSoftPi();
          pxCharmHad = candidate.pxDstar();
          pyCharmHad = candidate.pyDstar();
          pzCharmHad = candidate.pzDstar();
          if (candidate.signSoftPi() > 0) {
            invMassCharmHad = candidate.invMassDstar();
            invMassD0 = candidate.invMassD0();
          } else {
            invMassCharmHad = candidate.invMassAntiDstar();
            invMassD0 = candidate.invMassD0Bar();
          }
          rapidity = candidate.y(MassDStar);
        }
        invMassCharmHadForSparse = invMassCharmHad - invMassD0;

        if constexpr (WithMl) {
          outputMl[0] = candidate.mlProbDstarToD0Pi()[0];
          outputMl[1] = candidate.mlProbDstarToD0Pi()[1];
          outputMl[2] = candidate.mlProbDstarToD0Pi()[2];
        }
      } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) {
        // Lc->pKpi analysis
        // polarization measured from the proton daughter (*)

        if constexpr (DoMc) { // we keep only the good hypo in the MC
          if ((iMass == charm_polarisation::MassHyposLcToPKPi::PiKP && massHypoMcTruth == charm_polarisation::MassHyposLcToPKPi::PKPi) || (iMass == charm_polarisation::MassHyposLcToPKPi::PKPi && massHypoMcTruth == charm_polarisation::MassHyposLcToPKPi::PiKP)) {
            continue;
          }
        }

        /// mass-hypothesis-independent variables
        /// daughters momenta
        const float bkgRotAngle = (bkgRotationId > 0) ? minRotAngleMultByPi * constants::math::PI + bkgRotationAngleStep * (bkgRotationId - 1) : 0;

        std::array<float, 3> threeVecLcProng0{candidate.pVectorProng0()};
        std::array<float, 3> threeVecLcRotatedProng1{candidate.pxProng1() * std::cos(bkgRotAngle) - candidate.pyProng1() * std::sin(bkgRotAngle), candidate.pxProng1() * std::sin(bkgRotAngle) + candidate.pyProng1() * std::cos(bkgRotAngle), candidate.pzProng1()};
        std::array<float, 3> threeVecLcProng2{candidate.pVectorProng2()};
        if (bkgRotationId > 0) {
          /// rotational background - pt of the kaon track rotated
          /// update candidate momentum
          isRotatedCandidate = 1;
          pxCharmHad = threeVecLcProng0[0] + threeVecLcRotatedProng1[0] + threeVecLcProng2[0];
          pyCharmHad = threeVecLcProng0[1] + threeVecLcRotatedProng1[1] + threeVecLcProng2[1];
          pzCharmHad = threeVecLcProng0[2] + threeVecLcRotatedProng1[2] + threeVecLcProng2[2];
        } else {
          /// original candidate (kaon track not rotated)
          isRotatedCandidate = 0;
          pxCharmHad = candidate.px();
          pyCharmHad = candidate.py();
          pzCharmHad = candidate.pz();
        }
        massDau = MassProton; // (*)
        rapidity = RecoDecay::y(candidate.pVector(), MassLambdaCPlus);

        /// mass-hypothesis-dependent variables
        float invMassPiKPi = 0.f; // bkg. from D+ -> K+pi-pi-
        float invMassKKPi = 0.f;  // bkg. from D+, Ds+ -> K+K-pi+ (1st mass hypothesis)
        float invMassPiKK = 0.f;  // bkg. from D+, Ds+ -> pi+K-K+ (2nd mass hypothesis)
        if (iMass == charm_polarisation::MassHyposLcToPKPi::PKPi && candidate.isSelLcToPKPi() >= selectionFlagLcToPKPi) {
          // reconstructed as pKpi
          pxDau = candidate.pxProng0();
          pyDau = candidate.pyProng0();
          pzDau = candidate.pzProng0();
          if (bkgRotationId) {
            /// rotational background - pt of the kaon track rotated
            invMassCharmHad = RecoDecay::m(std::array{threeVecLcProng0, threeVecLcRotatedProng1, threeVecLcProng2}, std::array{MassProton, MassKaonCharged, MassPiPlus});
            invMassCharmHadForSparse = invMassCharmHad;
          } else {
            /// original candidate (kaon track not rotated)
            invMassCharmHad = HfHelper::invMassLcToPKPi(candidate);
            invMassCharmHadForSparse = HfHelper::invMassLcToPKPi(candidate);
          }
          if constexpr (WithMl) {
            if (candidate.mlProbLcToPKPi().size() == NScores) {
              // protect from empty vectors
              // the BDT output score might be empty if no preselections were enabled (selectionFlag null)
              // !!! NB: each rotated candidates inherits the BDT scores of the original candidate, even if the candidate pt changed after the rotation of the kaon-track pt !!!
              outputMl[0] = candidate.mlProbLcToPKPi()[0];
              outputMl[1] = candidate.mlProbLcToPKPi()[1];
              outputMl[2] = candidate.mlProbLcToPKPi()[2];
            }
          }
          // invariant mass of the KPi pair
          invMassKPiLc = HfHelper::invMassKPiPairLcToPKPi(candidate);
          invMassPKLc = HfHelper::invMassPKPairLcToPKPi(candidate);
          invMassPPiLc = HfHelper::invMassPPiPairLcToPKPi(candidate);

          // D+ and Ds+ invariant mass values, to put a veto on background sources
          invMassPiKPi = HfHelper::invMassDplusToPiKPi(candidate); // bkg. from D+ -> K+pi-pi-
          invMassKKPi = HfHelper::invMassDsToKKPi(candidate);      // bkg. from D+, Ds+ -> K+K-pi+ (1st mass hypothesis)
          invMassPiKK = HfHelper::invMassDsToPiKK(candidate);      // bkg. from D+, Ds+ -> pi+K-K+ (2nd mass hypothesis)

        } else if (iMass == charm_polarisation::MassHyposLcToPKPi::PiKP && candidate.isSelLcToPiKP() >= selectionFlagLcToPKPi) {
          // reconstructed as piKp
          pxDau = candidate.pxProng2();
          pyDau = candidate.pyProng2();
          pzDau = candidate.pzProng2();
          if (bkgRotationId) {
            /// rotational background - pt of the kaon track rotated
            invMassCharmHad = RecoDecay::m(std::array{threeVecLcProng0, threeVecLcRotatedProng1, threeVecLcProng2}, std::array{MassPiPlus, MassKaonCharged, MassProton});
            invMassCharmHadForSparse = invMassCharmHad;
          } else {
            /// original candidate (kaon track not rotated)
            invMassCharmHad = HfHelper::invMassLcToPiKP(candidate);
            invMassCharmHadForSparse = HfHelper::invMassLcToPiKP(candidate);
          }
          if constexpr (WithMl) {
            if (candidate.mlProbLcToPiKP().size() == NScores) {
              // protect from empty vectors
              // the BDT output score might be empty if no preselections were enabled (selectionFlag null)
              // !!! NB: each rotated candidates inherits the BDT scores of the original candidate, even if the candidate pt changed after the rotation of the kaon-track pt !!!
              outputMl[0] = candidate.mlProbLcToPiKP()[0];
              outputMl[1] = candidate.mlProbLcToPiKP()[1];
              outputMl[2] = candidate.mlProbLcToPiKP()[2];
            }
          }
          // invariant mass of the KPi pair
          invMassKPiLc = HfHelper::invMassKPiPairLcToPiKP(candidate);
          invMassPKLc = HfHelper::invMassPKPairLcToPiKP(candidate);
          invMassPPiLc = HfHelper::invMassPPiPairLcToPiKP(candidate);

          // D+ and Ds+ invariant mass values, to put a veto on background sources
          invMassPiKPi = HfHelper::invMassDplusToPiKPi(candidate); // bkg. from D+ -> K+pi-pi-
          invMassKKPi = HfHelper::invMassDsToKKPi(candidate);      // bkg. from D+, Ds+ -> K+K-pi+ (1st mass hypothesis)
          invMassPiKK = HfHelper::invMassDsToPiKK(candidate);      // bkg. from D+, Ds+ -> pi+K-K+ (2nd mass hypothesis)

        } else {
          // NB: no need to check cases in which candidate.isSelLcToPKPi() and candidate.isSelLcToPiKP() are both false, because they are rejected already by the Filter
          // ... but we need to put this protections here!
          // Otherwise, a candidate selected as pKpi only has invMassCharmHad==0 when iMass == charm_polarisation::MassHyposLcToPKPi::PiKP and viceversa
          continue;
        }

        /// put veto on D+, Ds+ inv. masses, to reduce the background
        if (lcBkgVeto.applyLcBkgVeto && ((lcBkgVeto.enableLcBkgVetoDplusKPiPi && lcBkgVeto.massDplusKPiPiMinVeto < invMassPiKPi && invMassPiKPi < lcBkgVeto.massDplusKPiPiMaxVeto) /*bkg. from D+ -> K+pi-pi-*/ ||
                                         (lcBkgVeto.enableLcBkgVetoDplusKKPi && lcBkgVeto.massDplusKKPiMinVeto < invMassKKPi && invMassKKPi < lcBkgVeto.massDplusKKPiMaxVeto) /*bkg. from D+ -> K+K-pi+ (1st mass hypothesis)*/ ||
                                         (lcBkgVeto.enableLcBkgVetoDplusKKPi && lcBkgVeto.massDplusKKPiMinVeto < invMassPiKK && invMassPiKK < lcBkgVeto.massDplusKKPiMaxVeto) /*bkg. from D+ -> K+K-pi+ (2nd mass hypothesis)*/ ||
                                         (lcBkgVeto.enableLcBkgVetoDsKKPi && lcBkgVeto.massDsKKPiMinVeto < invMassKKPi && invMassKKPi < lcBkgVeto.massDsKKPiMaxVeto) /*bkg. from Ds+ -> K+K-pi+ (1st mass hypothesis)*/ ||
                                         (lcBkgVeto.enableLcBkgVetoDsKKPi && lcBkgVeto.massDsKKPiMinVeto < invMassPiKK && invMassPiKK < lcBkgVeto.massDsKKPiMaxVeto)) /*bkg. from Ds+ -> K+K-pi+ (2nd mass hypothesis)*/) {
          /// this candidate has D+ and/or Ds+ in the veto range, let's reject it
          continue;
        }

        /// control plots on pair masses
        double const invMass2KPiLc = invMassKPiLc * invMassKPiLc;
        double const invMass2PKLc = invMassPKLc * invMassPKLc;
        double const invMass2PPiLc = invMassPPiLc * invMassPPiLc;
        if (lcPKPiChannels.activateTHnLcChannelMonitor && bkgRotationId == 0) {
          /// fill Dalitz plot only for genuine candidates (i.e. non-rotated)
          registry.fill(HIST("hMass2PairsLcPKPi"), invMass2KPiLc, invMass2PKLc, invMass2PPiLc, candidate.pt());
        }

        /// veto cut on pair masses
        if (lcPKPiChannels.applyLcSignalVeto && lcPKPiChannels.mass2PPiLcMinVeto < invMass2PPiLc && invMass2PPiLc < lcPKPiChannels.mass2PPiLcMaxVeto) {
          /// this candidate has a significant contribution from Lc+ -> Delta++ K-, let's reject it
          continue;
        }

      } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) {
        if (bkgRotationId > 0) {
          continue;
        }
        if constexpr (WithMl) {
          if (candidate.mlProbLcToK0sP().size() == NScores) {
            outputMl[0] = candidate.mlProbLcToK0sP()[0];
            outputMl[1] = candidate.mlProbLcToK0sP()[1];
            outputMl[2] = candidate.mlProbLcToK0sP()[2];
          }
        }
        isRotatedCandidate = 0;
        std::array<float, 3> threeVecProton = candidate.pVectorProng0();
        std::array<float, 3> threeVecK0s = candidate.pVectorProng1();
        pxCharmHad = threeVecProton[0] + threeVecK0s[0];
        pyCharmHad = threeVecProton[1] + threeVecK0s[1];
        pzCharmHad = threeVecProton[2] + threeVecK0s[2];
        pxDau = threeVecProton[0];
        pyDau = threeVecProton[1];
        pzDau = threeVecProton[2];
        massDau = MassProton;
        invMassCharmHad = HfHelper::invMassLcToK0sP(candidate);
        invMassCharmHadForSparse = invMassCharmHad;
        rapidity = RecoDecay::y(std::array{pxCharmHad, pyCharmHad, pzCharmHad}, MassLambdaCPlus);
      }

      if (invMassCharmHadForSparse < minInvMass || invMassCharmHadForSparse > maxInvMass) {
        continue;
      }

      /// apply rapidity selection on the reconstructed candidate
      if (std::abs(rapidity) > lcPolCuts.rapidityCut) {
        continue;
      }

      float const phiRandom = gRandom->Uniform(0.f, constants::math::TwoPI);
      float const thetaRandom = gRandom->Uniform(0.f, constants::math::PI);
      double massMotherForBoost = invMassCharmHad;
      if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S && WithEp && !DoMc) {
        if (lcPolCuts.usePdgMassForLcLongBoost) {
          massMotherForBoost = MassLambdaCPlus;
        }
      }
      ROOT::Math::PxPyPzMVector const fourVecDau = ROOT::Math::PxPyPzMVector(pxDau, pyDau, pzDau, massDau);
      ROOT::Math::PxPyPzMVector const fourVecMother = ROOT::Math::PxPyPzMVector(pxCharmHad, pyCharmHad, pzCharmHad, massMotherForBoost);
      ROOT::Math::Boost const boost{fourVecMother.BoostToCM()};
      ROOT::Math::PxPyPzMVector const fourVecDauCM = boost(fourVecDau);
      ROOT::Math::XYZVector const threeVecDauCM = fourVecDauCM.Vect();

      float const ptCharmHad = std::sqrt(pxCharmHad * pxCharmHad + pyCharmHad * pyCharmHad); // this definition is valid for both rotated and original candidates

      if (!isCandidateInSignalRegion) { // it could be that only one mass hypothesis is in signal region
        isCandidateInSignalRegion = isInSignalRegion<Channel>(invMassCharmHadForSparse);
      }

      float absEtaTrackMin{-1.f};
      int numItsClsMin{-1}, numTpcClsMin{-1};

      if (activateTrackingSys) {
        if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) {
          auto trackProng0 = candidate.template prong0_as<Trk>();
          auto trackProng1 = candidate.template prong1_as<Trk>();
          auto trackProng2 = candidate.template prongPi_as<Trk>();
          getTrackingInfos(std::vector{trackProng0, trackProng1, trackProng2}, absEtaTrackMin, numItsClsMin, numTpcClsMin);
        } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) {
          auto trackProng0 = candidate.template prong0_as<Trk>();
          auto trackProng1 = candidate.template prong1_as<Trk>();
          auto trackProng2 = candidate.template prong2_as<Trk>();
          getTrackingInfos(std::vector{trackProng0, trackProng1, trackProng2}, absEtaTrackMin, numItsClsMin, numTpcClsMin);
        } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) {
          auto trackProton = candidate.template prong0_as<Trk>();
          auto trackPiPlus = candidate.template posTrack_as<Trk>();
          auto trackPiMinus = candidate.template negTrack_as<Trk>();
          getTrackingInfos(std::vector{trackProton, trackPiPlus, trackPiMinus}, absEtaTrackMin, numItsClsMin, numTpcClsMin);
        }
      }

      // helicity
      ROOT::Math::XYZVector const helicityVec = fourVecMother.Vect();
      float cosThetaStarHelicity = -10.f;
      float phiHelicity = -10.f;
      // production
      ROOT::Math::XYZVector const normalVec = ROOT::Math::XYZVector(pyCharmHad, -pxCharmHad, 0.f);
      float cosThetaStarProduction = -10.f;
      float phiProduction = -10.f;
      // beam
      ROOT::Math::XYZVector const beamVec = ROOT::Math::XYZVector(0.f, 0.f, 1.f);
      float cosThetaStarBeam = -10.f;
      float phiBeam = -10.f;
      // random
      float cosThetaStarRandom = -10.f;

      int8_t nMuons{0u};
      if constexpr (DoMc) {
        if constexpr (Channel != charm_polarisation::DecayChannel::LcToPK0S) {
          nMuons = candidate.nTracksDecayed();
        } else {
          /// TODO: add π → μ in the data model for Λc → pK0s
          nMuons = 0;
        }
      }

      // Longitudinal polarisation of Lc -> pK0S in PbPb
      if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S && WithEp && !DoMc) {
        const double pStarSq = threeVecDauCM.Mag2();
        if (!std::isfinite(pStarSq) || pStarSq <= 0. || !std::isfinite(invMassCharmHadForSparse) || !std::isfinite(ptCharmHad) || !std::isfinite(rapidity) || !std::isfinite(centrality) || (charge != 1 && charge != -1) || invMassCharmHadForSparse >= maxInvMass) {
          return false;
        }

        // Check ML scores when ML is enabled.
        if constexpr (WithMl) {
          for (const auto score : outputMl) {
            if (!std::isfinite(score) || score < 0.f || score > 1.f) {
              return false;
            }
          }
        }

        // Signed cosine of the proton polar angle
        // in the Lc rest frame, relative to the beam.
        const double cosThetaLong = beamVec.Dot(threeVecDauCM) / std::sqrt(pStarSq);
        // Second-order event-plane angle
        const double psi2 = epHelper.GetEventPlane(qVecs->at(0), qVecs->at(1), 2);
        // Mother Lc azimuthal angle in the laboratory frame
        const double phiLc = std::atan2(pyCharmHad, pxCharmHad);
        const double delta2 = 2. * (phiLc - psi2);
        const double sinDelta2 = std::sin(delta2);
        const double cosDelta2 = std::cos(delta2);

        if (!std::isfinite(cosThetaLong) || !std::isfinite(sinDelta2) || !std::isfinite(cosDelta2)) {
          return false;
        }

        // Protect against numerical roundoff.
        const double u = std::clamp(cosThetaLong, -1., 1.);
        // Main observable.
        const double longitudinalMoment = u * sinDelta2;
        // Acceptance observable.
        const double acceptanceMoment = u * u;
        // Second-harmonic angular difference in [0, 2pi).
        const double twoPi = o2::constants::math::TwoPI;
        double psiDiff = std::atan2(sinDelta2, cosDelta2);
        if (psiDiff < 0.) {
          psiDiff += twoPi;
        }
        if (psiDiff >= twoPi) {
          psiDiff = 0.;
        }
        // ROOT treats the upper axis boundary as overflow.
        auto belowUpperEdge = [](double value) { return value >= 1. ? static_cast<double>(std::nextafter(1.f, 0.f)) : value; };

        // Fill the observable coordinates with unit weight.
        // Append the ML axes only for the ML process.
        auto fillLongPol = [&](auto const& histName,
                               auto... coordinates) {
          if constexpr (WithMl) {
            registry.fill(histName, coordinates..., belowUpperEdge(outputMl[0]), belowUpperEdge(outputMl[2]));
          } else {
            registry.fill(histName, coordinates...);
          }
        };

        const bool applyCorrections = lcPolCuts.applyLcLongResolutionCorr || lcPolCuts.applyLcLongAcceptanceCorr;
        const bool fillRaw = !applyCorrections || lcPolCuts.fillLcLongRawWithCorrections;
        // Raw longitudinal polarisation.
        if (fillRaw) {
          fillLongPol(HIST("hLcLongPzs2Raw"), centrality, charge, ptCharmHad, invMassCharmHadForSparse, belowUpperEdge(longitudinalMoment));
          if (lcPolCuts.fillLcLongDifferential) {
            fillLongPol(HIST("hLcLongPzVsPsiRaw"), centrality, charge, ptCharmHad, invMassCharmHadForSparse, belowUpperEdge(u), psiDiff);
          }
        }
        // Acceptance calibration.
        if (lcPolCuts.fillLcLongAcceptance) {
          fillLongPol(HIST("hLcLongCos2Theta"), centrality, charge, rapidity, ptCharmHad, invMassCharmHadForSparse, belowUpperEdge(acceptanceMoment));
        }
        // Signed angular distribution.
        if (lcPolCuts.fillLcLongSignedCosTheta) {
          fillLongPol(HIST("hLcLongCosTheta"), centrality, charge, rapidity, ptCharmHad, invMassCharmHadForSparse, belowUpperEdge(u));
        }
        // Differential acceptance.
        if (lcPolCuts.fillLcLongAcceptanceVsPsi) {
          fillLongPol(HIST("hLcLongCos2ThetaVsPsi"), centrality, charge, rapidity, ptCharmHad, invMassCharmHadForSparse, belowUpperEdge(acceptanceMoment), psiDiff);
        }
        // Orthogonal null test.
        if (lcPolCuts.fillLcLongNullCos) {
          fillLongPol(HIST("hLcLongNullCos"), centrality, charge, ptCharmHad, invMassCharmHadForSparse, belowUpperEdge(u * cosDelta2));
        }

        // Apply longitudinal polarisation corrections.
        if (applyCorrections) {
          double acceptance = 1.;
          if (lcPolCuts.applyLcLongAcceptanceCorr) {
            // Select the acceptance map according to charge.
            const auto* acceptanceMap = (charge > 0) ? lcLongAcceptancePlus : lcLongAcceptanceMinus;
            if (!acceptanceMap) {
              LOGP(fatal, "Missing charge-dependent Lc acceptance map.");
              return false;
            }

            // Acceptance map axes:
            // X = pt
            // Y = signed rapidity
            // Z = centrality
            const int binPt = acceptanceMap->GetXaxis()->FindFixBin(ptCharmHad);
            const int binY = acceptanceMap->GetYaxis()->FindFixBin(rapidity);
            const int binCent = acceptanceMap->GetZaxis()->FindFixBin(centrality);
            // Protect against underflow and overflow.
            if (binPt < 1 || binPt > acceptanceMap->GetNbinsX() || binY < 1 || binY > acceptanceMap->GetNbinsY() || binCent < 1 || binCent > acceptanceMap->GetNbinsZ()) {
              LOGP(fatal, "Acceptance map does not cover pt={}, y={}, centrality={}", ptCharmHad, rapidity, centrality);
              return false;
            }

            acceptance = acceptanceMap->GetBinContent(binPt, binY, binCent);

            if (!std::isfinite(acceptance) || acceptance <= 0. || acceptance > 1.) {
              LOGP(fatal, "Invalid acceptance {} at pt={}, y={}, centrality={}", acceptance, ptCharmHad, rapidity, centrality);
              return false;
            }
          }

          // Combined acceptance and resolution correction.
          const double correction = acceptance * lcLongResolution;
          // Direct longitudinal Fourier estimator.
          const double pzs2Corrected = longitudinalMoment / correction;
          // Differential estimator following the LF convention.
          const double pzVsPsiCorrected = u / correction;
          // We will add the histogram filling here.
          // Verify that the corrected observables are finite.
          if (!std::isfinite(pzs2Corrected) || (lcPolCuts.fillLcLongDifferential && !std::isfinite(pzVsPsiCorrected))) {
            LOGP(fatal, "Non-finite corrected Lc polarisation estimator.");
            return false;
          }
          // Check the actual corrected-observable histogram axis.
          const auto* correctedAxis = registry.get<THnSparse>(HIST("hLcLongPzs2"))->GetAxis(4);
          if (pzs2Corrected < correctedAxis->GetXmin() || pzs2Corrected >= correctedAxis->GetXmax() || (lcPolCuts.fillLcLongDifferential && (pzVsPsiCorrected < correctedAxis->GetXmin() || pzVsPsiCorrected >= correctedAxis->GetXmax()))) {
            LOGP(fatal, "Corrected Lc observable outside histogram range: {}, {}", pzs2Corrected, pzVsPsiCorrected);
            return false;
          }
          // Corrected longitudinal Fourier observable.
          fillLongPol(HIST("hLcLongPzs2"), centrality, charge, ptCharmHad, invMassCharmHadForSparse, pzs2Corrected);
          // Corrected longitudinal polarisation versus event plane.
          if (lcPolCuts.fillLcLongDifferential) {
            fillLongPol(HIST("hLcLongPzVsPsi"), centrality, charge, ptCharmHad, invMassCharmHadForSparse, pzVsPsiCorrected, psiDiff);
          }
        }
      }
      //////////////////////////////////////////////////////////////////////

      if (activateTHnSparseCosThStarEP) {
        if constexpr (WithEp && !DoMc) {
          // EP analysis for data
          float const xQvec = (*qVecs).at(0);
          float const yQvec = (*qVecs).at(1);
          ROOT::Math::XYZVector qVecNorm = ROOT::Math::XYZVector(yQvec, -xQvec, 0.f);
          if (activateAxisRotation) {
            qVecNorm = ROOT::Math::RotationZ(axisRotationAngle)(qVecNorm);
          }
          float const phiStarBeam = std::atan2(threeVecDauCM.Y(), threeVecDauCM.X());
          float const psiAngle = epHelper.GetEventPlane(xQvec, yQvec, 2);
          float const deltaPhiStarEP = RecoDecay::constrainAngle(phiStarBeam - psiAngle, 0., 2);
          float const cosThetaStarEP = qVecNorm.Dot(threeVecDauCM) / std::sqrt(threeVecDauCM.Mag2()) / std::sqrt(qVecNorm.Mag2());
          fillRecoHistos<Channel, WithMl, DoMc, charm_polarisation::CosThetaStarType::EP>(invMassCharmHadForSparse, ptCharmHad, numPvContributors, rapidity, invMassD0, invMassKPiLc, cosThetaStarEP, deltaPhiStarEP, outputMl, isRotatedCandidate, origin, ptBhadMother, resoChannelLc, absEtaTrackMin, numItsClsMin, numTpcClsMin, charge, nMuons, partRecoDstar, centrality);
        }
        if (DoMc) {
          // EP analysis for MC
          double const deltaPhi = sampleDeltaPhi(ptCharmHad);
          double psi = candidate.phi() - deltaPhi;
          ROOT::Math::XYZVector qVecNorm = ROOT::Math::XYZVector(-std::sin(psi), std::cos(psi), 0.f);
          if (activateAxisRotation) {
            qVecNorm = ROOT::Math::RotationZ(axisRotationAngle)(qVecNorm);
          }
          float const cosThetaStarEP = qVecNorm.Dot(threeVecDauCM) / std::sqrt(threeVecDauCM.Mag2());
          fillRecoHistos<Channel, WithMl, DoMc, charm_polarisation::CosThetaStarType::EP>(invMassCharmHadForSparse, ptCharmHad, numPvContributors, rapidity, invMassD0, invMassKPiLc, cosThetaStarEP, -99.f, outputMl, isRotatedCandidate, origin, ptBhadMother, resoChannelLc, absEtaTrackMin, numItsClsMin, numTpcClsMin, charge, nMuons, partRecoDstar, centrality);
        }
      }

      if (activateTHnSparseCosThStarHelicity) {
        // helicity
        cosThetaStarHelicity = helicityVec.Dot(threeVecDauCM) / std::sqrt(threeVecDauCM.Mag2()) / std::sqrt(helicityVec.Mag2());
        phiHelicity = std::atan2(beamVec.Dot(threeVecDauCM) / std::sqrt(threeVecDauCM.Mag2()), normalVec.Dot(threeVecDauCM) / (std::sqrt(threeVecDauCM.Mag2()) * std::sqrt(normalVec.Mag2())));
        fillRecoHistos<Channel, WithMl, DoMc, charm_polarisation::CosThetaStarType::Helicity>(invMassCharmHadForSparse, ptCharmHad, numPvContributors, rapidity, invMassD0, invMassKPiLc, cosThetaStarHelicity, phiHelicity, outputMl, isRotatedCandidate, origin, ptBhadMother, resoChannelLc, absEtaTrackMin, numItsClsMin, numTpcClsMin, charge, nMuons, partRecoDstar);
      }
      if (activateTHnSparseCosThStarProduction) {
        // production
        cosThetaStarProduction = normalVec.Dot(threeVecDauCM) / std::sqrt(threeVecDauCM.Mag2()) / std::sqrt(normalVec.Mag2());
        phiProduction = std::atan2(normalVec.Dot(threeVecDauCM) / (std::sqrt(threeVecDauCM.Mag2()) * std::sqrt(normalVec.Mag2())), helicityVec.Dot(threeVecDauCM) / (std::sqrt(threeVecDauCM.Mag2()) * std::sqrt(helicityVec.Mag2())));
        fillRecoHistos<Channel, WithMl, DoMc, charm_polarisation::CosThetaStarType::Production>(invMassCharmHadForSparse, ptCharmHad, numPvContributors, rapidity, invMassD0, invMassKPiLc, cosThetaStarProduction, phiProduction, outputMl, isRotatedCandidate, origin, ptBhadMother, resoChannelLc, absEtaTrackMin, numItsClsMin, numTpcClsMin, charge, nMuons, partRecoDstar);
      }
      if (activateTHnSparseCosThStarBeam) {
        // beam
        cosThetaStarBeam = beamVec.Dot(threeVecDauCM) / std::sqrt(threeVecDauCM.Mag2());
        phiBeam = std::atan2(helicityVec.Dot(threeVecDauCM) / (std::sqrt(threeVecDauCM.Mag2()) * std::sqrt(helicityVec.Mag2())), beamVec.Dot(threeVecDauCM) / std::sqrt(threeVecDauCM.Mag2()));
        fillRecoHistos<Channel, WithMl, DoMc, charm_polarisation::CosThetaStarType::Beam>(invMassCharmHadForSparse, ptCharmHad, numPvContributors, rapidity, invMassD0, invMassKPiLc, cosThetaStarBeam, phiBeam, outputMl, isRotatedCandidate, origin, ptBhadMother, resoChannelLc, absEtaTrackMin, numItsClsMin, numTpcClsMin, charge, nMuons, partRecoDstar);
      }
      if (activateTHnSparseCosThStarRandom) {
        // random
        ROOT::Math::XYZVector const randomVec = ROOT::Math::XYZVector(std::sin(thetaRandom) * std::cos(phiRandom), std::sin(thetaRandom) * std::sin(phiRandom), std::cos(thetaRandom));
        cosThetaStarRandom = randomVec.Dot(threeVecDauCM) / std::sqrt(threeVecDauCM.Mag2());
        if (doprocessDstarMcInPbPb || doprocessDstarMcWithMlInPbPb) {
          fillRecoHistos<Channel, WithMl, DoMc, charm_polarisation::CosThetaStarType::Random>(invMassCharmHadForSparse, ptCharmHad, numPvContributors, rapidity, invMassD0, invMassKPiLc, cosThetaStarRandom, -99.f, outputMl, isRotatedCandidate, origin, ptBhadMother, resoChannelLc, absEtaTrackMin, numItsClsMin, numTpcClsMin, charge, nMuons, partRecoDstar, centrality);
        } else {
          fillRecoHistos<Channel, WithMl, DoMc, charm_polarisation::CosThetaStarType::Random>(invMassCharmHadForSparse, ptCharmHad, numPvContributors, rapidity, invMassD0, invMassKPiLc, cosThetaStarRandom, -99.f, outputMl, isRotatedCandidate, origin, ptBhadMother, resoChannelLc, absEtaTrackMin, numItsClsMin, numTpcClsMin, charge, nMuons, partRecoDstar);
        }
      }

      /// Table for Lc->pKpi background studies
      /// Defined only in MC simulations, to study resonances and reflected signal
      if constexpr (DoMc && Channel == charm_polarisation::DecayChannel::LcToPKPi) {
        if constexpr (StudyLcPkPiBkgMc) {
          /******************************************************************************************
          The code below can work only without grouping on "mcCollision".
          In fact, grouping by "mcCollision" introduces the following inconsistencies:

            1) the particle getters "track.template mcParticle_as<Part>()" retrieve the daughter particles quering the full particle table in the dataframe.
               In other words, even if the 3-prong candidate is reconstructed in a completely wrong reco. collision due to the track-to-collision associator,
               therefore this collision points to a "mcCollision" different from the current one and the daughter particles are associated to this different "mcCollision",
               the getter "mcParticle_as<Part>" works anyway, because it works with unbound tables ignoring the fact that "particles" is grouped;

            2) when we look for the mother index from the daughter particles of the previous point, but the daughter particles belong to a "mcCollision" different from the current one,
               then also the mother particle belongs to this different "mcCollision". This means that the mother index ( - "particles.offset()") is outside the "particles.size()",
               because the table "particles" is grouped w.r.t. the current "mcCollision".
          *******************************************************************************************/

          /// check if the tracks are associated to a pion + a kaon + a proton
          int8_t isRealPKPi = 0; /// true only if the triplet is formed by a MC pion + a MC kaon + a MC proton
          bool isGenPKPi = false;
          bool isGenPiKP = false;
          auto trackProng0 = candidate.template prong0_as<Trk>();
          auto trackProng1 = candidate.template prong1_as<Trk>();
          auto trackProng2 = candidate.template prong2_as<Trk>();
          int pdgProng0 = 0;
          int pdgProng1 = 0;
          int pdgProng2 = 0;
          int8_t originProng0 = -1;
          int8_t originProng1 = -1;
          int8_t originProng2 = -1;
          std::vector<int> idxBhadMothersProng0{};
          std::vector<int> idxBhadMothersProng1{};
          std::vector<int> idxBhadMothersProng2{};
          if (trackProng0.has_mcParticle()) {
            /// BEWARE: even when grouping by mcCollision, mcParticle_as<> gets the mcParticle even if it belongs to a different mcCollision
            /// because _as<> works with unbound tables. (*)
            auto particleProng0 = trackProng0.template mcParticle_as<Part>();
            pdgProng0 = particleProng0.pdgCode();
            originProng0 = RecoDecay::getCharmHadronOrigin(particles, particleProng0, false, &idxBhadMothersProng0);
          }
          if (trackProng1.has_mcParticle()) {
            /// BEWARE: even when grouping by mcCollision, mcParticle_as<> gets the mcParticle even if it belongs to a different mcCollision
            /// because _as<> works with unbound tables. (*)
            auto particleProng1 = trackProng1.template mcParticle_as<Part>();
            pdgProng1 = particleProng1.pdgCode();
            originProng1 = RecoDecay::getCharmHadronOrigin(particles, particleProng1, false, &idxBhadMothersProng1);
          }
          if (trackProng2.has_mcParticle()) {
            /// BEWARE: even when grouping by mcCollision, mcParticle_as<> gets the mcParticle even if it belongs to a different mcCollision
            /// because _as<> works with unbound tables. (*)
            auto particleProng2 = trackProng2.template mcParticle_as<Part>();
            pdgProng2 = particleProng2.pdgCode();
            originProng2 = RecoDecay::getCharmHadronOrigin(particles, particleProng2, false, &idxBhadMothersProng2);
          }
          isGenPKPi = std::abs(pdgProng0) == kProton && std::abs(pdgProng1) == kKPlus && std::abs(pdgProng2) == kPiPlus;
          isGenPiKP = std::abs(pdgProng0) == kPiPlus && std::abs(pdgProng1) == kKPlus && std::abs(pdgProng2) == kProton;
          if (isGenPKPi || isGenPiKP) {
            isRealPKPi = 1;
          }

          /// check if the triplet is reflected or not
          /// i.e. generated as pKpi but reconstructed as piKp, or viceversa
          int8_t isReflected = 0;
          if (isRealPKPi && ((iMass == charm_polarisation::MassHyposLcToPKPi::PKPi && candidate.isSelLcToPKPi() >= selectionFlagLcToPKPi && isGenPiKP) || (iMass == charm_polarisation::MassHyposLcToPKPi::PiKP && candidate.isSelLcToPiKP() >= selectionFlagLcToPKPi && isGenPKPi))) {
            isReflected = 1;
          }

          /// check the origin (prompt, non-prompt of the triplet)
          /// need to check each prong, since they might come from combinatorial background
          /// convention:
          ///  - all 3 prongs from the same B hadron: non-prompt
          ///  - all 3 prongs claimed to be prompt: prompt  -->  check on same charm mother done offline with prong PDG daughters (more difficult for beauty, due to more intermediate resonances) and checking that the distribution peaks somehow (otherwise: combinatorial background)
          ///  - otherwise: none
          int8_t originTriplet = RecoDecay::OriginType::None;
          if (originProng0 == RecoDecay::OriginType::Prompt && originProng1 == RecoDecay::OriginType::Prompt && originProng2 == RecoDecay::OriginType::Prompt) {
            /// we claim this triplet as prong w/o checking if all triplets have the same mother
            originTriplet = RecoDecay::OriginType::Prompt;
          } else if (originProng0 == RecoDecay::OriginType::NonPrompt && originProng1 == RecoDecay::OriginType::NonPrompt && originProng2 == RecoDecay::OriginType::NonPrompt) {
            /// check if the three particles share the same B-hadron id. If yes: claim the triplet as "non-prompt"
            int const idBMotherProng0 = idxBhadMothersProng0.at(0);
            int const idBMotherProng1 = idxBhadMothersProng1.at(0);
            int const idBMotherProng2 = idxBhadMothersProng2.at(0);
            if (idBMotherProng0 == idBMotherProng1 && idBMotherProng1 == idBMotherProng2) {
              originTriplet = RecoDecay::OriginType::NonPrompt;
            }
          }

          /// check if the pKpi triplet is a Lc->pKpi
          int8_t isRealLcPKPi = 0;
          if (isRealPKPi && (std::abs(candidate.flagMcMatchRec()) == hf_decay::hf_cand_3prong::DecayChannelMain::LcToPKPi)) {
            isRealLcPKPi = 1;
          }

          /// look for daughters' mothers (1st level only)
          std::vector<int> idMothersProng0 = {};
          std::vector<int> idMothersProng1 = {};
          std::vector<int> idMothersProng2 = {};
          searchFirstLevelMother(trackProng0, idMothersProng0, particles);
          searchFirstLevelMother(trackProng1, idMothersProng1, particles);
          searchFirstLevelMother(trackProng2, idMothersProng2, particles);

          /// check if daughter pairs have the same mother
          /// it should be enough to check the 1st one only (only particles from partonic events, or interactions with material, can have more than 1 mother)
          int pdgMotherProng0 = -1;
          int pdgMotherProng1 = -1;
          int pdgMotherProng2 = -1;
          bool const atLeast2ProngsFromSameMother = (!idMothersProng0.empty() && !idMothersProng1.empty() && idMothersProng0.at(0) == idMothersProng1.at(0)) ||
                                                    (!idMothersProng1.empty() && !idMothersProng2.empty() && idMothersProng1.at(0) == idMothersProng2.at(0)) ||
                                                    (!idMothersProng0.empty() && !idMothersProng2.empty() && idMothersProng0.at(0) == idMothersProng2.at(0));
          if (atLeast2ProngsFromSameMother) {
            if (!idMothersProng0.empty()) {
              /// BEWARE: in case of mcCollision grouping, the idMother can anyway point to a particle in another collision (*)
              /// therefore the rawIteratorAt call might crash the code because one goes above the (grouped) particles table size
              auto mother = particles.rawIteratorAt(idMothersProng0.at(0) - particles.offset());
              pdgMotherProng0 = std::abs(mother.pdgCode()); // PDG code of the mother
            }
            if (!idMothersProng1.empty()) {
              /// BEWARE: in case of mcCollision grouping, the idMother can anyway point to a particle in another collision (*)
              /// therefore the rawIteratorAt call might crash the code because one goes above the (grouped) particles table size
              auto mother = particles.rawIteratorAt(idMothersProng1.at(0) - particles.offset());
              pdgMotherProng1 = std::abs(mother.pdgCode()); // PDG code of the mother
            }
            if (!idMothersProng2.empty()) {
              /// BEWARE: in case of mcCollision grouping, the idMother can anyway point to a particle in another collision (*)
              /// therefore the rawIteratorAt call might crash the code because one goes above the (grouped) particles table size
              auto mother = particles.rawIteratorAt(idMothersProng2.at(0) - particles.offset());
              pdgMotherProng2 = std::abs(mother.pdgCode()); // PDG code of the mother
            }
          }

          /// calculate inv. masses for pairs, depending on mass hypothesis
          std::array<float, 3> pVecPion = {};
          std::array<float, 3> const pVecKaon = candidate.pVectorProng1();
          std::array<float, 3> pVecProton = {};
          if (iMass == charm_polarisation::MassHyposLcToPKPi::PKPi && candidate.isSelLcToPKPi() >= selectionFlagLcToPKPi) {
            pVecProton = candidate.pVectorProng0();
            pVecPion = candidate.pVectorProng2();
          } else if (iMass == charm_polarisation::MassHyposLcToPKPi::PiKP && candidate.isSelLcToPiKP() >= selectionFlagLcToPKPi) {
            pVecProton = candidate.pVectorProng2();
            pVecPion = candidate.pVectorProng0();
          }
          const float massKPi = RecoDecay::m(std::array{pVecKaon, pVecPion}, std::array{o2::constants::physics::MassKPlus, o2::constants::physics::MassPiPlus});
          const float massKProton = RecoDecay::m(std::array{pVecKaon, pVecProton}, std::array{o2::constants::physics::MassKPlus, o2::constants::physics::MassProton});
          const float massPiProton = RecoDecay::m(std::array{pVecPion, pVecProton}, std::array{o2::constants::physics::MassPiPlus, o2::constants::physics::MassProton});

          /// Fill the table for selected candidates
          /// No need to check explicitly if candidates are selected, since the Filter is applied
          float cosThetaStarForTable = -10.f;
          switch (cosThStarAxisLcPKPiBkgMc) {
            case 1:
              cosThetaStarForTable = cosThetaStarHelicity;
              break;
            case 2:
              cosThetaStarForTable = cosThetaStarProduction;
              break;
            case 3:
              cosThetaStarForTable = cosThetaStarBeam;
              break;
            case 4:
              cosThetaStarForTable = cosThetaStarRandom;
              break;
            default:
              LOG(fatal) << "cosThStarAxisLcPKPiBkgMc must be between 1 and 4 (1: helicity; 2: production; 3: beam; 4: random), but cosThStarAxisLcPKPiBkgMc = " << cosThStarAxisLcPKPiBkgMc << ". Fix it!";
              break;
          }
          rowCandLcBkg(invMassCharmHadForSparse, ptCharmHad, rapidity,
                       cosThetaStarForTable,
                       pdgMotherProng0, pdgMotherProng1, pdgMotherProng2,
                       massKPi, massKProton, massPiProton,
                       outputMl.at(0), outputMl.at(2),
                       isRealPKPi, isRealLcPKPi, isReflected,
                       charge, originTriplet);
        } // end studyLcPKPiBkgMc
      } // end table for Lc->pKpi background studies

    } /// end loop over mass hypotheses

    return isCandidateInSignalRegion;
  }

  /// \param mcParticle is the Mc particle
  /// \param mcParticles is the table of Mc particles
  /// \param numPvContributors is the number of PV contributors in the associated reco collision
  template <charm_polarisation::DecayChannel Channel, bool WithCent = false, typename Part, typename Particles, typename T, typename Cent = void>
  void runMcGenPolarisationAnalysis(Part const& mcParticle, Particles const& mcParticles, T numPvContributors, Cent const* centrality = nullptr)
  {
    if constexpr (WithCent) {
      if (centrality == nullptr) {
        LOGF(fatal, "Centrality analysis requested but centrality == nullptr");
      }
      if (*centrality < centralityMin || *centrality > centralityMax) {
        return; // skip this collision if outside of the centrality range
      }
    }

    int8_t origin{RecoDecay::OriginType::None};
    std::vector<int> listDaughters{};
    float massDau{0.f}, massCharmHad{0.f};
    float ptBhadMother{-1.f};
    bool areDauInAcc{true};
    int8_t resoChannelLc = -1;
    int8_t charge = -99;
    bool partRecoDstar{false};
    if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) {
      partRecoDstar = (std::abs(mcParticle.flagMcMatchGen()) == hf_decay::hf_cand_dstar::DecayChannelMain::DstarToPiKPiPi0) && (std::abs(mcParticle.flagMcMatchGenD0()) == hf_decay::hf_cand_2prong::DecayChannelMain::D0ToPiKPi0);
      bool const signalDstar = (std::abs(mcParticle.flagMcMatchGen()) == hf_decay::hf_cand_dstar::DecayChannelMain::DstarToPiKPi) && (std::abs(mcParticle.flagMcMatchGenD0()) == hf_decay::hf_cand_2prong::DecayChannelMain::D0ToPiK);

      if (!signalDstar && (!activatePartRecoDstar || !partRecoDstar)) { // this particle is not signal and not partially reconstructed signal, skip
        return;
      }
      origin = mcParticle.originMcGen();
      if (origin == RecoDecay::OriginType::NonPrompt) {
        auto bHadMother = mcParticles.rawIteratorAt(mcParticle.idxBhadMotherPart() - mcParticles.offset());
        int const pdgBhadMother = std::abs(bHadMother.pdgCode());
        // For unknown reasons there are charm hadrons coming directly from beauty diquarks without an intermediate B-hadron which have an unreasonable correlation between the pT of the charm hadron and the beauty mother. We also remove charm hadrons from quarkonia.
        if (pdgBhadMother == 5101 || pdgBhadMother == 5103 || pdgBhadMother == 5201 || pdgBhadMother == 5203 || pdgBhadMother == 5301 || pdgBhadMother == 5303 || pdgBhadMother == 5401 || pdgBhadMother == 5403 || pdgBhadMother == 5503 || pdgBhadMother == 553 || pdgBhadMother == 555 || pdgBhadMother == 557) { // o2-linter: disable=pdg/explicit-code, magic-number (constants not in the PDG header)
          return;
        }
        ptBhadMother = bHadMother.pt();
      }

      std::array<int, 2> const dauPdgs = {kPiPlus, o2::constants::physics::Pdg::kD0};
      RecoDecay::getDaughters(mcParticle, &listDaughters, dauPdgs, 1);
      massDau = MassPiPlus;
      massCharmHad = MassDStar;
    } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi) {
      if (std::abs(mcParticle.flagMcMatchGen()) != hf_decay::hf_cand_3prong::DecayChannelMain::LcToPKPi) { // this particle is not signal, skip
        return;
      }
      origin = mcParticle.originMcGen();
      resoChannelLc = mcParticle.flagMcDecayChanGen();
      std::array<int, 3> const dauPdgs = {kProton, -kKPlus, kPiPlus};
      RecoDecay::getDaughters(mcParticle, &listDaughters, dauPdgs, 2);
      massDau = MassProton;
      massCharmHad = MassLambdaCPlus;

      /// electric charge from PDG code
      int const pdgCode = mcParticle.pdgCode();
      charge = static_cast<int8_t>(pdgCode / std::abs(pdgCode));
    } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPK0S) {
      if (std::abs(mcParticle.flagMcMatchGen()) != 1) {
        return;
      }
      origin = mcParticle.originMcGen();
      std::array<int, 2> const dauPdgs = {kProton, kK0Short};
      RecoDecay::getDaughters(mcParticle, &listDaughters, dauPdgs, 2);
      massDau = MassProton;
      massCharmHad = MassLambdaCPlus;
      int const pdgCode = mcParticle.pdgCode();
      charge = static_cast<int8_t>(pdgCode / std::abs(pdgCode));
    }

    float const rapidity = mcParticle.y();
    if (std::abs(rapidity) > 1.f) { // we do not keep particles with |y| > 1
      return;
    }

    float const pxCharmHad = mcParticle.px();
    float const pyCharmHad = mcParticle.py();
    float const pzCharmHad = mcParticle.pz();
    float const ptCharmHad = mcParticle.pt();

    float pxDau{-1000.f}, pyDau{-1000.f}, pzDau{-1000.f};
    for (const auto& dauIdx : listDaughters) {
      auto dauPart = mcParticles.rawIteratorAt(dauIdx - mcParticles.offset());
      if constexpr (Channel == charm_polarisation::DecayChannel::DstarToDzeroPi) {
        if (std::abs(dauPart.pdgCode()) == kPiPlus) {
          pxDau = dauPart.px();
          pyDau = dauPart.py();
          pzDau = dauPart.pz();
          if (areDauInAcc) {
            areDauInAcc = isDaughterInAcceptance(dauPart, 0.1, 0.8);
          }
        } else if (areDauInAcc) { // check also D0 daughters
          std::vector<int> listDaughtersD0{};
          std::array<int, 2> const dauPdgsD0 = {kPiPlus, -kKPlus};
          RecoDecay::getDaughters(mcParticle, &listDaughtersD0, dauPdgsD0, 1);
          for (const auto& dauIdxD0 : listDaughtersD0) {
            auto dauPartD0 = mcParticles.rawIteratorAt(dauIdxD0 - mcParticles.offset());
            areDauInAcc = isDaughterInAcceptance(dauPartD0, 0.3, 0.8);
          }
        }
      } else if constexpr (Channel == charm_polarisation::DecayChannel::LcToPKPi || Channel == charm_polarisation::DecayChannel::LcToPK0S) {
        if (std::abs(dauPart.pdgCode()) == kProton) {
          pxDau = dauPart.px();
          pyDau = dauPart.py();
          pzDau = dauPart.pz();
        }
        if (areDauInAcc) {
          areDauInAcc = isDaughterInAcceptance(dauPart, 0.3, 0.8);
        }
      }
    }

    float const phiRandom = gRandom->Uniform(0.f, constants::math::TwoPI);
    float const thetaRandom = gRandom->Uniform(0.f, constants::math::PI);
    ROOT::Math::PxPyPzMVector const fourVecDau = ROOT::Math::PxPyPzMVector(pxDau, pyDau, pzDau, massDau);
    ROOT::Math::PxPyPzMVector const fourVecMother = ROOT::Math::PxPyPzMVector(pxCharmHad, pyCharmHad, pzCharmHad, massCharmHad);
    ROOT::Math::Boost const boost{fourVecMother.BoostToCM()};
    ROOT::Math::PxPyPzMVector const fourVecDauCM = boost(fourVecDau);
    ROOT::Math::XYZVector const threeVecDauCM = fourVecDauCM.Vect();

    if (activateTHnSparseCosThStarHelicity) {
      ROOT::Math::XYZVector const helicityVec = fourVecMother.Vect();
      float const cosThetaStarHelicity = helicityVec.Dot(threeVecDauCM) / std::sqrt(threeVecDauCM.Mag2()) / std::sqrt(helicityVec.Mag2());
      fillGenHistos<charm_polarisation::CosThetaStarType::Helicity, Channel>(ptCharmHad, numPvContributors, rapidity, cosThetaStarHelicity, origin, ptBhadMother, areDauInAcc, resoChannelLc, charge, partRecoDstar);
    }
    if (activateTHnSparseCosThStarProduction) {
      ROOT::Math::XYZVector const normalVec = ROOT::Math::XYZVector(pyCharmHad, -pxCharmHad, 0.f);
      float const cosThetaStarProduction = normalVec.Dot(threeVecDauCM) / std::sqrt(threeVecDauCM.Mag2()) / std::sqrt(normalVec.Mag2());
      fillGenHistos<charm_polarisation::CosThetaStarType::Production, Channel>(ptCharmHad, numPvContributors, rapidity, cosThetaStarProduction, origin, ptBhadMother, areDauInAcc, resoChannelLc, charge, partRecoDstar);
    }
    if (activateTHnSparseCosThStarBeam) {
      ROOT::Math::XYZVector const beamVec = ROOT::Math::XYZVector(0.f, 0.f, 1.f);
      float const cosThetaStarBeam = beamVec.Dot(threeVecDauCM) / std::sqrt(threeVecDauCM.Mag2());
      fillGenHistos<charm_polarisation::CosThetaStarType::Beam, Channel>(ptCharmHad, numPvContributors, rapidity, cosThetaStarBeam, origin, ptBhadMother, areDauInAcc, resoChannelLc, charge, partRecoDstar);
    }
    if (activateTHnSparseCosThStarRandom) {
      ROOT::Math::XYZVector const randomVec = ROOT::Math::XYZVector(std::sin(thetaRandom) * std::cos(phiRandom), std::sin(thetaRandom) * std::sin(phiRandom), std::cos(thetaRandom));
      float const cosThetaStarRandom = randomVec.Dot(threeVecDauCM) / std::sqrt(threeVecDauCM.Mag2());
      if constexpr (WithCent) {
        fillGenHistos<charm_polarisation::CosThetaStarType::Random, Channel>(ptCharmHad, numPvContributors, rapidity, cosThetaStarRandom, origin, ptBhadMother, areDauInAcc, resoChannelLc, charge, partRecoDstar, *centrality);
      } else {
        fillGenHistos<charm_polarisation::CosThetaStarType::Random, Channel>(ptCharmHad, numPvContributors, rapidity, cosThetaStarRandom, origin, ptBhadMother, areDauInAcc, resoChannelLc, charge, partRecoDstar);
      }
    }
    if (activateTHnSparseCosThStarEP) {
      double const deltaPhi = sampleDeltaPhi(ptCharmHad);
      double psi = mcParticle.phi() - deltaPhi;
      ROOT::Math::XYZVector qVecNorm = ROOT::Math::XYZVector(-std::sin(psi), std::cos(psi), 0.f);
      if (activateAxisRotation) {
        qVecNorm = ROOT::Math::RotationZ(axisRotationAngle)(qVecNorm);
      }
      float const cosThetaStarEP = qVecNorm.Dot(threeVecDauCM) / std::sqrt(threeVecDauCM.Mag2());
      if constexpr (WithCent) {
        fillGenHistos<charm_polarisation::CosThetaStarType::EP, Channel>(ptCharmHad, numPvContributors, rapidity, cosThetaStarEP, origin, ptBhadMother, areDauInAcc, resoChannelLc, charge, partRecoDstar, *centrality);
      } else {
        fillGenHistos<charm_polarisation::CosThetaStarType::EP, Channel>(ptCharmHad, numPvContributors, rapidity, cosThetaStarEP, origin, ptBhadMother, areDauInAcc, resoChannelLc, charge, partRecoDstar);
      }
    }
  }

  /////////////////////////
  //   Dstar analysis   ///
  /////////////////////////

  // Dstar with rectangular cuts
  void processDstar(aod::Collisions const& collisions,
                    FilteredCandDstarWSelFlag const& dstarCandidates,
                    TracksWithExtra const& tracks)
  {
    for (const auto& collision : collisions) {
      auto thisCollId = collision.globalIndex();
      int const numPvContributors = collision.numContrib();

      auto groupedDstarCandidates = dstarCandidates.sliceBy(dstarPerCollision, thisCollId);
      int nCands{0}, nCandsInSignalRegion{0};

      for (const auto& dstarCandidate : groupedDstarCandidates) {
        nCands++;
        if (runPolarisationAnalysis<charm_polarisation::DecayChannel::DstarToDzeroPi, false, false>(dstarCandidate, 0, numPvContributors, -1 /*MC particles*/, tracks)) {
          nCandsInSignalRegion++;
        }

        for (int iRotation{1}; iRotation <= nBkgRotations; ++iRotation) {
          runPolarisationAnalysis<charm_polarisation::DecayChannel::DstarToDzeroPi, false, false>(dstarCandidate, iRotation, numPvContributors, -1 /*MC particles*/, tracks);
        }
      }
      fillMultHistos(numPvContributors, nCands, nCandsInSignalRegion);
    }
  }
  PROCESS_SWITCH(HfTaskCharmPolarisation, processDstar, "Process Dstar candidates without ML", true);

  // Dstar with ML cuts
  void processDstarWithMl(aod::Collisions const& collisions,
                          FilteredCandDstarWSelFlagAndMl const& dstarCandidates,
                          TracksWithExtra const& tracks)
  {
    for (const auto& collision : collisions) {
      auto thisCollId = collision.globalIndex();
      int const numPvContributors = collision.numContrib();
      auto groupedDstarCandidates = dstarCandidates.sliceBy(dstarWithMlPerCollision, thisCollId);
      int nCands{0}, nCandsInSignalRegion{0};

      for (const auto& dstarCandidate : groupedDstarCandidates) {
        nCands++;
        if (runPolarisationAnalysis<charm_polarisation::DecayChannel::DstarToDzeroPi, true, false>(dstarCandidate, 0, numPvContributors, -1 /*MC particles*/, tracks)) {
          nCandsInSignalRegion++;
        }

        for (int iRotation{1}; iRotation <= nBkgRotations; ++iRotation) {
          runPolarisationAnalysis<charm_polarisation::DecayChannel::DstarToDzeroPi, true, false>(dstarCandidate, iRotation, numPvContributors, -1 /*MC particles*/, tracks);
        }
      }
      fillMultHistos(numPvContributors, nCands, nCandsInSignalRegion);
    }
  }
  PROCESS_SWITCH(HfTaskCharmPolarisation, processDstarWithMl, "Process Dstar candidates with ML", false);

  // Dstar in MC with rectangular cuts
  void processDstarMc(aod::McCollisions::iterator const&,
                      McParticlesDstarMatched const& mcParticles,
                      CollisionsWithMcLabels const& collisions, // this is grouped with SmallGroupsCollisionsWithMcLabels const& collisions,
                      FilteredCandDstarWSelFlagAndMc const& dstarCandidates,
                      TracksWithExtra const& tracks)
  {
    int numPvContributorsGen{0};
    for (const auto& collision : collisions) { // loop over reco collisions associated to this gen collision
      auto thisCollId = collision.globalIndex();
      int const numPvContributors = collision.numContrib();
      auto groupedDstarCandidates = dstarCandidates.sliceBy(dstarWithMcPerCollision, thisCollId);
      int nCands{0}, nCandsInSignalRegion{0};

      if (numPvContributors > numPvContributorsGen) { // we take the associated reconstructed collision with higher number of PV contributors
        numPvContributorsGen = numPvContributors;
      }

      for (const auto& dstarCandidate : groupedDstarCandidates) {
        nCands++;
        if (runPolarisationAnalysis<charm_polarisation::DecayChannel::DstarToDzeroPi, false, true>(dstarCandidate, 0, numPvContributors, -1 /*MC particles*/, tracks)) {
          nCandsInSignalRegion++;
        }
      }
      fillMultHistos(numPvContributors, nCands, nCandsInSignalRegion);
    }

    for (const auto& mcParticle : mcParticles) {
      runMcGenPolarisationAnalysis<charm_polarisation::DecayChannel::DstarToDzeroPi>(mcParticle, mcParticles, numPvContributorsGen);
    }
  }
  PROCESS_SWITCH(HfTaskCharmPolarisation, processDstarMc, "Process Dstar candidates in MC without ML", false);

  // Dstar in MC with ML cuts
  void processDstarMcWithMl(aod::McCollisions::iterator const&,
                            McParticlesDstarMatched const& mcParticles,
                            CollisionsWithMcLabels const& collisions, // this is grouped with SmallGroupsCollisionsWithMcLabels const& collisions,
                            FilteredCandDstarWSelFlagAndMcAndMl const& dstarCandidates,
                            TracksWithExtra const& tracks)
  {
    int numPvContributorsGen{0};
    for (const auto& collision : collisions) { // loop over reco collisions associated to this gen collision
      auto thisCollId = collision.globalIndex();
      int const numPvContributors = collision.numContrib();
      auto groupedDstarCandidates = dstarCandidates.sliceBy(dstarWithMcAndMlPerCollision, thisCollId);
      int nCands{0}, nCandsInSignalRegion{0};

      if (numPvContributors > numPvContributorsGen) { // we take the associated reconstructed collision with higher number of PV contributors
        numPvContributorsGen = numPvContributors;
      }

      for (const auto& dstarCandidate : groupedDstarCandidates) {
        nCands++;
        if (runPolarisationAnalysis<charm_polarisation::DecayChannel::DstarToDzeroPi, true, true>(dstarCandidate, 0, numPvContributors, -1 /*MC particles*/, tracks)) {
          nCandsInSignalRegion++;
        }
      }
      fillMultHistos(numPvContributors, nCands, nCandsInSignalRegion);
    }

    for (const auto& mcParticle : mcParticles) {
      runMcGenPolarisationAnalysis<charm_polarisation::DecayChannel::DstarToDzeroPi>(mcParticle, mcParticles, numPvContributorsGen);
    }
  }
  PROCESS_SWITCH(HfTaskCharmPolarisation, processDstarMcWithMl, "Process Dstar candidates in MC with ML", false);

  void processDstarInPbPb(CollsWithQVecs const& collisions,
                          FilteredCandDstarWSelFlag const& dstarCandidates,
                          TracksWithExtra const& tracks)
  {
    for (const auto& collision : collisions) {
      const auto centrality = getCentralityColl(collision, centEstimator);
      if (centrality < centralityMin || centrality > centralityMax) {
        continue; // skip this collision if outside of the centrality range
      }
      registry.fill(HIST("hCentrality"), centrality);

      auto thisCollId = collision.globalIndex();
      int const numPvContributors = collision.numContrib();
      auto const occupancy = o2::hf_occupancy::getOccupancyColl(collision, occEstimator);
      auto groupedDstarCandidates = dstarCandidates.sliceBy(dstarPerCollision, thisCollId);
      int nCands{0}, nCandsInSignalRegion{0};

      std::array<float, 3> const qVecs = getQvec(collision, qVecDetector.value);

      for (const auto& dstarCandidate : groupedDstarCandidates) {
        nCands++;
        if (runPolarisationAnalysis<charm_polarisation::DecayChannel::DstarToDzeroPi, false, false, false, true>(dstarCandidate, 0, (occEstimator > 0) ? occupancy : numPvContributors, -1 /*MC particles*/, tracks, centrality, &qVecs)) {
          nCandsInSignalRegion++;
        }
      }
      fillMultHistos(numPvContributors, nCands, nCandsInSignalRegion);
    }
  }
  PROCESS_SWITCH(HfTaskCharmPolarisation, processDstarInPbPb, "Process Dstar candidates in PbPb collisions", false);

  void processDstarWithMlInPbPb(CollsWithQVecs const& collisions,
                                FilteredCandDstarWSelFlagAndMl const& dstarCandidates,
                                TracksWithExtra const& tracks)
  {
    for (const auto& collision : collisions) {
      const auto centrality = getCentralityColl(collision, centEstimator);
      if (centrality < centralityMin || centrality > centralityMax) {
        continue; // skip this collision if outside of the centrality range
      }
      registry.fill(HIST("hCentrality"), centrality);

      auto thisCollId = collision.globalIndex();
      int const numPvContributors = collision.numContrib();
      auto const occupancy = o2::hf_occupancy::getOccupancyColl(collision, occEstimator);
      auto groupedDstarCandidates = dstarCandidates.sliceBy(dstarWithMlPerCollision, thisCollId);
      int nCands{0}, nCandsInSignalRegion{0};

      std::array<float, 3> const qVecs = getQvec(collision, qVecDetector.value);

      for (const auto& dstarCandidate : groupedDstarCandidates) {
        nCands++;
        if (runPolarisationAnalysis<charm_polarisation::DecayChannel::DstarToDzeroPi, true, false, false, true>(dstarCandidate, 0, (occEstimator > 0) ? occupancy : numPvContributors, -1 /*MC particles*/, tracks, centrality, &qVecs)) {
          nCandsInSignalRegion++;
        }
      }
      fillMultHistos(numPvContributors, nCands, nCandsInSignalRegion);
    }
  }
  PROCESS_SWITCH(HfTaskCharmPolarisation, processDstarWithMlInPbPb, "Process Dstar candidates with ML in PbPb collisions", false);

  void processDstarMcInPbPb(aod::McCollisions::iterator const&,
                            McParticlesDstarMatched const& mcParticles,
                            CollisionsWithMcLabelsAndCent const& collisions, // this is grouped with SmallGroupsCollisionsWithMcLabels const& collisions,
                            FilteredCandDstarWSelFlagAndMc const& dstarCandidates,
                            TracksWithExtra const& tracks)
  {
    int numPvContributorsGen{0};

    for (const auto& collision : collisions) { // loop over reco collisions associated to this gen collision
      const auto centrality = getCentralityColl(collision, centEstimator);
      if (centrality < centralityMin || centrality > centralityMax) {
        continue; // skip this collision if outside of the centrality range
      }
      registry.fill(HIST("hCentrality"), centrality);

      auto thisCollId = collision.globalIndex();
      int const numPvContributors = collision.numContrib();
      auto const occupancy = o2::hf_occupancy::getOccupancyColl(collision, occEstimator);
      auto groupedDstarCandidates = dstarCandidates.sliceBy(dstarWithMcPerCollision, thisCollId);
      int nCands{0}, nCandsInSignalRegion{0};

      if (numPvContributors > numPvContributorsGen) { // we take the associated reconstructed collision with higher number of PV contributors
        numPvContributorsGen = numPvContributors;
      }

      for (const auto& dstarCandidate : groupedDstarCandidates) {
        nCands++;
        if (runPolarisationAnalysis<charm_polarisation::DecayChannel::DstarToDzeroPi, false, true>(dstarCandidate, 0, (occEstimator > 0) ? occupancy : numPvContributors, -1 /*MC particles*/, tracks, centrality)) {
          nCandsInSignalRegion++;
        }
      }
      fillMultHistos(numPvContributors, nCands, nCandsInSignalRegion);
    }
    for (const auto& mcParticle : mcParticles) {
      const auto& recoCollsPerMcColl = collisions.sliceBy(colPerMcCollision, mcParticle.mcCollision().globalIndex());
      const auto cent = getCentralityGenColl(recoCollsPerMcColl, centEstimator);
      const auto occupancy = o2::hf_occupancy::getOccupancyGenColl(recoCollsPerMcColl, occEstimator);
      runMcGenPolarisationAnalysis<charm_polarisation::DecayChannel::DstarToDzeroPi, true>(mcParticle, mcParticles, (occEstimator > 0) ? occupancy : numPvContributorsGen, &cent);
    }
  }
  PROCESS_SWITCH(HfTaskCharmPolarisation, processDstarMcInPbPb, "Process Dstar candidates in PbPb MC without ML", false);

  void processDstarMcWithMlInPbPb(aod::McCollisions::iterator const&,
                                  McParticlesDstarMatched const& mcParticles,
                                  CollisionsWithMcLabelsAndCent const& collisions, // this is grouped with SmallGroupsCollisionsWithMcLabels const& collisions,
                                  FilteredCandDstarWSelFlagAndMcAndMl const& dstarCandidates,
                                  TracksWithExtra const& tracks)
  {
    int numPvContributorsGen{0};

    for (const auto& collision : collisions) { // loop over reco collisions associated to this gen collision
      const auto centrality = getCentralityColl(collision, centEstimator);
      if (centrality < centralityMin || centrality > centralityMax) {
        continue; // skip this collision if outside of the centrality range
      }
      registry.fill(HIST("hCentrality"), centrality);

      auto thisCollId = collision.globalIndex();
      int const numPvContributors = collision.numContrib();
      auto const occupancy = o2::hf_occupancy::getOccupancyColl(collision, occEstimator);
      auto groupedDstarCandidates = dstarCandidates.sliceBy(dstarWithMcAndMlPerCollision, thisCollId);
      int nCands{0}, nCandsInSignalRegion{0};

      if (numPvContributors > numPvContributorsGen) { // we take the associated reconstructed collision with higher number of PV contributors
        numPvContributorsGen = numPvContributors;
      }

      for (const auto& dstarCandidate : groupedDstarCandidates) {
        nCands++;
        if (runPolarisationAnalysis<charm_polarisation::DecayChannel::DstarToDzeroPi, true, true>(dstarCandidate, 0, (occEstimator > 0) ? occupancy : numPvContributors, -1 /*MC particles*/, tracks, centrality)) {
          nCandsInSignalRegion++;
        }
      }
      fillMultHistos(numPvContributors, nCands, nCandsInSignalRegion);
    }
    for (const auto& mcParticle : mcParticles) {
      const auto& recoCollsPerMcColl = collisions.sliceBy(colPerMcCollision, mcParticle.mcCollision().globalIndex());
      const auto cent = getCentralityGenColl(recoCollsPerMcColl, centEstimator);
      const auto occupancy = o2::hf_occupancy::getOccupancyGenColl(recoCollsPerMcColl, occEstimator);
      runMcGenPolarisationAnalysis<charm_polarisation::DecayChannel::DstarToDzeroPi, true>(mcParticle, mcParticles, (occEstimator > 0) ? occupancy : numPvContributorsGen, &cent);
    }
  }
  PROCESS_SWITCH(HfTaskCharmPolarisation, processDstarMcWithMlInPbPb, "Process Dstar candidates in PbPb MC with ML", false);

  /////////////////////////////////////////
  //   Lc->pKpi and Lc->pK0s analysis   ///
  /////////////////////////////////////////

  // Lc->pKpi with rectangular cuts
  void processLcToPKPi(aod::Collisions const& collisions,
                       FilteredCandLcToPKPiWSelFlag const& lcCandidates,
                       TracksWithExtra const& tracks)
  {
    for (const auto& collision : collisions) {
      auto thisCollId = collision.globalIndex();
      int const numPvContributors = collision.numContrib();
      auto groupedLcCandidates = lcCandidates.sliceBy(lcToPKPiPerCollision, thisCollId);
      int nCands{0}, nCandsInSignalRegion{0};

      for (const auto& lcCandidate : groupedLcCandidates) {
        nCands++;
        if (runPolarisationAnalysis<charm_polarisation::DecayChannel::LcToPKPi, false, false>(lcCandidate, 0, numPvContributors, -1 /*MC particles*/, tracks)) {
          nCandsInSignalRegion++;
        }

        /// rotational background
        for (int iRotation{1}; iRotation <= nBkgRotations; ++iRotation) {
          runPolarisationAnalysis<charm_polarisation::DecayChannel::LcToPKPi, false, false>(lcCandidate, iRotation, numPvContributors, -1 /*MC particles*/, tracks);
        }
      }
      fillMultHistos(numPvContributors, nCands, nCandsInSignalRegion);
    }
  }
  PROCESS_SWITCH(HfTaskCharmPolarisation, processLcToPKPi, "Process Lc candidates without ML", false);
  // Lc->pK0s with rectangular cuts
  void processLcToPK0S(aod::Collisions const& collisions,
                       FilteredCandLcToPK0SWSelFlag const& lcCandidates,
                       TracksWithExtra const& tracks)
  {
    for (const auto& collision : collisions) {
      auto thisCollId = collision.globalIndex();
      int const numPvContributors = collision.numContrib();
      auto groupedLcCandidates = lcCandidates.sliceBy(lcToPK0SPerCollision, thisCollId);
      int nCands{0}, nCandsInSignalRegion{0};
      for (const auto& lcCandidate : groupedLcCandidates) {
        nCands++;
        if (runPolarisationAnalysis<charm_polarisation::DecayChannel::LcToPK0S, false, false>(lcCandidate, 0, numPvContributors, -1 /*MC particles*/, tracks)) {
          nCandsInSignalRegion++;
        }
      }
      fillMultHistos(numPvContributors, nCands, nCandsInSignalRegion);
    }
  }

  PROCESS_SWITCH(HfTaskCharmPolarisation, processLcToPK0S, "Process Lc PK0s candidates without ML", false);

  // Lc->pKpi with ML cuts
  void processLcToPKPiWithMl(aod::Collisions const& collisions,
                             FilteredCandLcToPKPiWSelFlagAndMl const& lcCandidates,
                             TracksWithExtra const& tracks)
  {
    for (const auto& collision : collisions) {
      auto thisCollId = collision.globalIndex();
      int const numPvContributors = collision.numContrib();
      auto groupedLcCandidates = lcCandidates.sliceBy(lcToPKPiWithMlPerCollision, thisCollId);
      int nCands{0}, nCandsInSignalRegion{0};

      for (const auto& lcCandidate : groupedLcCandidates) {
        nCands++;
        if (runPolarisationAnalysis<charm_polarisation::DecayChannel::LcToPKPi, true, false>(lcCandidate, 0, numPvContributors, -1 /*MC particles*/, tracks)) {
          nCandsInSignalRegion++;
        }

        /// rotational background
        for (int iRotation{1}; iRotation <= nBkgRotations; ++iRotation) {
          runPolarisationAnalysis<charm_polarisation::DecayChannel::LcToPKPi, true, false>(lcCandidate, iRotation, numPvContributors, -1 /*MC particles*/, tracks);
        }
      }
      fillMultHistos(numPvContributors, nCands, nCandsInSignalRegion);
    }
  }
  PROCESS_SWITCH(HfTaskCharmPolarisation, processLcToPKPiWithMl, "Process Lc candidates with ML", false);
  // Lc->pK0s with ML cuts
  void processLcToPK0SWithMl(aod::Collisions const& collisions,
                             FilteredCandLcToPK0SWSelFlagAndMl const& lcCandidates,
                             TracksWithExtra const& tracks)
  {
    for (const auto& collision : collisions) {
      auto thisCollId = collision.globalIndex();
      int const numPvContributors = collision.numContrib();
      auto groupedLcCandidates = lcCandidates.sliceBy(lcToPK0SWithMlPerCollision, thisCollId);
      int nCands{0}, nCandsInSignalRegion{0};

      for (const auto& lcCandidate : groupedLcCandidates) {
        nCands++;
        if (runPolarisationAnalysis<charm_polarisation::DecayChannel::LcToPK0S, true, false>(lcCandidate, 0, numPvContributors, -1 /*MC particles*/, tracks)) {
          nCandsInSignalRegion++;
        }
      }
      fillMultHistos(numPvContributors, nCands, nCandsInSignalRegion);
    }
  }
  PROCESS_SWITCH(HfTaskCharmPolarisation, processLcToPK0SWithMl, "Process Lc PK0S candidates with ML", false);

  /// Common PbPb processing for Lc -> pK0S candidates.
  template <bool WithMl, typename TCandidates, typename TPreslice>
  void runLcToPK0SInPbPb(CollsWithQVecs const& collisions, TCandidates const& lcCandidates, TracksWithExtra const& tracks, TPreslice& candidatesPerCollision)
  {
    for (const auto& collision : collisions) {
      // Skip runs already identified as missing correction maps.
      if (lcPolCuts.applyLcLongResolutionCorr ||
          lcPolCuts.applyLcLongAcceptanceCorr) {

        const auto bc = collision.bc_as<aod::BCsWithTimestamps>();
        if (lcLongRunsWithoutCorrections.count(bc.runNumber()) != 0) {
          continue;
        }
      }
      const float centralityBefore = collision.centFT0C();
      if (lcPolCuts.fillLcLongEventQA && std::isfinite(centralityBefore) && centralityBefore >= 0.f && centralityBefore < 100.f) {
        registry.fill(HIST("lcLongQA/hCentBeforeEvSel"), centralityBefore);
      }

      float centrality{-1.f};
      const auto rejectionMask = hfEvSel.getHfCollisionRejectionMask<true, CentralityEstimator::FT0C, aod::BCsWithTimestamps>(collision, centrality, ccdb, registry);
      if (rejectionMask != 0 || !std::isfinite(centrality) || centrality < 0.f || centrality >= 100.f || centrality < centralityMin || centrality >= centralityMax) {
        continue;
      }
      if (lcPolCuts.fillLcLongEventQA) {
        registry.fill(HIST("lcLongQA/hCentAfterEvSel"), centrality);
      }

      using FlowQvec = o2::analysis::hf_flow_utils::QvecEstimator;
      const auto qVecs = getQvec(collision, FlowQvec::FT0C);
      const auto qTPCpos = getQvec(collision, FlowQvec::TPCPos);
      const auto qTPCneg = getQvec(collision, FlowQvec::TPCNeg);

      auto validQvec = [](const std::array<float, 3>& q) { return std::isfinite(q[0]) && std::isfinite(q[1]) && std::isfinite(q[2]) && q[2] > 1.e-8f && std::abs(q[0]) < 990.f && std::abs(q[1]) < 990.f && std::hypot(q[0], q[1]) > 0.f; };

      if (!collision.isCalibrated() || !validQvec(qVecs)) {
        continue;
      }
      if (lcPolCuts.fillLcLongEventQA) {
        registry.fill(HIST("lcLongQA/hCentAfterFT0C"), centrality);
      }
      if (!validQvec(qTPCpos) || !validQvec(qTPCneg)) {
        continue;
      }

      // Corrections for the current collision.
      double lcLongResolution = 1.;
      const TH3D* lcLongAcceptancePlus = nullptr;
      const TH3D* lcLongAcceptanceMinus = nullptr;

      // Retrieve corrections using the collision timestamp.
      if (lcPolCuts.applyLcLongResolutionCorr || lcPolCuts.applyLcLongAcceptanceCorr) {

        const auto bc = collision.bc_as<aod::BCsWithTimestamps>();
        const auto timestamp = bc.timestamp();
        const int runNumber = bc.runNumber();

        // Event-plane resolution.
        if (lcPolCuts.applyLcLongResolutionCorr) {

          // Allow missing correction objects without aborting the job.
          const bool fatalWhenNull = ccdb->getFatalWhenNull();
          ccdb->setFatalWhenNull(false);
          const auto* resolutionMap = ccdb->getForTimeStamp<TH1D>(lcPolCuts.ccdbPathLcLongResolution.value, timestamp);

          // Restore the original CCDB behaviour.
          ccdb->setFatalWhenNull(fatalWhenNull);

          if (!resolutionMap) {
            LOGP(warning, "Missing Lc resolution correction map for run {}. Path: {}. Timestamp: {}. Skipping this run.", runNumber, lcPolCuts.ccdbPathLcLongResolution.value, timestamp);

            lcLongRunsWithoutCorrections.insert(runNumber);
            continue;
          }

          // The uploaded map defines its own centrality binning.
          const int bin = resolutionMap->GetXaxis()->FindFixBin(centrality);

          if (bin < 1 || bin > resolutionMap->GetNbinsX()) {
            LOGP(fatal, "Lc resolution map for run {} does not cover centrality {}", runNumber, centrality);
            return;
          }

          lcLongResolution = resolutionMap->GetBinContent(bin);

          if (!std::isfinite(lcLongResolution) || lcLongResolution <= 0. || lcLongResolution > 1.) {
            LOGP(fatal, "Invalid FT0C resolution {} for run {} at centrality {}", lcLongResolution, runNumber, centrality);
            return;
          }
        }

        // Angular acceptance maps.
        if (lcPolCuts.applyLcLongAcceptanceCorr) {
          const bool fatalWhenNull = ccdb->getFatalWhenNull();
          ccdb->setFatalWhenNull(false);
          lcLongAcceptancePlus = ccdb->getForTimeStamp<TH3D>(lcPolCuts.ccdbPathLcLongAcceptancePlus.value, timestamp);
          lcLongAcceptanceMinus = ccdb->getForTimeStamp<TH3D>(lcPolCuts.ccdbPathLcLongAcceptanceMinus.value, timestamp);
          // Restore the original CCDB behaviour.
          ccdb->setFatalWhenNull(fatalWhenNull);
          if (!lcLongAcceptancePlus || !lcLongAcceptanceMinus) {
            LOGP(warning, "Missing Lc angular acceptance correction map for run {}. Plus available: {}. Minus available: {}. Timestamp: {}. Skipping this run.", runNumber, lcLongAcceptancePlus != nullptr, lcLongAcceptanceMinus != nullptr, timestamp);
            lcLongRunsWithoutCorrections.insert(runNumber);
            continue;
          }
        }
      }
      if (lcPolCuts.fillLcLongEventQA) {
        registry.fill(HIST("lcLongQA/hCentAfterAllQ"), centrality);
      }

      // Calculate event-level observables only when required.
      if (lcPolCuts.fillLcLongQvecQA || lcPolCuts.fillLcLongShiftQA || lcPolCuts.fillLcLongResolutionProfiles) {
        const std::array<std::array<float, 3>, 3> qVectors{qVecs, qTPCpos, qTPCneg};
        std::array<double, 3> psi2{};
        for (std::size_t det = 0; det < qVectors.size(); ++det) {
          const auto& q = qVectors[det];
          const double detector = static_cast<double>(det);
          psi2[det] = epHelper.GetEventPlane(q[0], q[1], 2);
          // Optional Q-vector calibration QA.
          if (lcPolCuts.fillLcLongQvecQA) {
            registry.fill(HIST("lcLongQA/hQx"), centrality, detector, q[0]);
            registry.fill(HIST("lcLongQA/hQy"), centrality, detector, q[1]);
            registry.fill(HIST("lcLongQA/hPsi2"), centrality, detector, psi2[det]);
            registry.fill(HIST("lcLongQA/pMeanQx"), centrality, detector, q[0]);
            registry.fill(HIST("lcLongQA/pMeanQy"), centrality, detector, q[1]);
            registry.fill(HIST("lcLongQA/pMeanQx2"), centrality, detector, q[0] * q[0]);
            registry.fill(HIST("lcLongQA/pMeanQy2"), centrality, detector, q[1] * q[1]);
            registry.fill(HIST("lcLongQA/pMeanQxQy"), centrality, detector, q[0] * q[1]);
          }

          // Optional residual shift QA.
          if (lcPolCuts.fillLcLongShiftQA) {
            for (int k = 1; k <= lcPolCuts.lcLongMaxShiftOrder.value; ++k) {
              const double angle = 2. * k * psi2[det];
              registry.fill(HIST("lcLongQA/pShiftSin"), centrality, detector, k, std::sin(angle));
              registry.fill(HIST("lcLongQA/pShiftCos"), centrality, detector, k, std::cos(angle));
            }
          }
        }

        // Resolution calculation.
        if (lcPolCuts.fillLcLongResolutionProfiles) {
          registry.fill(HIST("lcLongQA/pResoFT0CTPCpos"), centrality, std::cos(2. * (psi2[0] - psi2[1])));
          registry.fill(HIST("lcLongQA/pResoFT0CTPCneg"), centrality, std::cos(2. * (psi2[0] - psi2[2])));
          registry.fill(HIST("lcLongQA/pResoTPCposTPCneg"), centrality, std::cos(2. * (psi2[1] - psi2[2])));
        }
      }

      registry.fill(HIST("hCentrality"), centrality);
      const auto thisCollId = collision.globalIndex();
      int const numPvContributors = collision.numContrib();

      const auto occupancy = (occEstimator.value > 0) ? o2::hf_occupancy::getOccupancyColl(collision, occEstimator.value) : static_cast<float>(numPvContributors);
      auto groupedLcCandidates = lcCandidates.sliceBy(candidatesPerCollision, thisCollId);

      int nCands{0};
      int nCandsInSignalRegion{0};

      for (const auto& lcCandidate : groupedLcCandidates) {

        if (!passesLcToPK0SPolSelection(lcCandidate)) {
          continue;
        }
        nCands++;

        if (runPolarisationAnalysis<charm_polarisation::DecayChannel::LcToPK0S, WithMl, false, false, true>(lcCandidate, 0, (occEstimator > 0) ? occupancy : numPvContributors, -1, tracks, centrality, &qVecs, lcLongResolution, lcLongAcceptancePlus, lcLongAcceptanceMinus)) {
          nCandsInSignalRegion++;
        }
      }
      fillMultHistos(numPvContributors, nCands, nCandsInSignalRegion);
    }
  }

  void processLcToPK0SInPbPb(CollsWithQVecs const& collisions, FilteredCandLcToPK0SWSelFlag const& lcCandidates, TracksWithExtra const& tracks, aod::BCsWithTimestamps const&)
  {
    runLcToPK0SInPbPb<false>(collisions, lcCandidates, tracks, lcToPK0SPerCollision);
  }

  PROCESS_SWITCH(HfTaskCharmPolarisation, processLcToPK0SInPbPb, "Process Lc to pK0S candidates in PbPb collisions", false);

  void processLcToPK0SWithMlInPbPb(CollsWithQVecs const& collisions, FilteredCandLcToPK0SWSelFlagAndMl const& lcCandidates, TracksWithExtra const& tracks, aod::BCsWithTimestamps const&)
  {
    runLcToPK0SInPbPb<true>(collisions, lcCandidates, tracks, lcToPK0SWithMlPerCollision);
  }

  PROCESS_SWITCH(HfTaskCharmPolarisation, processLcToPK0SWithMlInPbPb, "Process Lc to pK0S candidates with ML in PbPb collisions", false);

  // Lc->pKpi in MC with rectangular cuts
  void processLcToPKPiMc(aod::McCollisions::iterator const&,
                         McParticles3ProngMatched const& mcParticles,
                         CollisionsWithMcLabels const& collisions, // this is grouped with SmallGroupsCollisionsWithMcLabels const& collisions,
                         FilteredCandLcToPKPiWSelFlagAndMc const& lcCandidates,
                         TracksWithExtra const& tracks)
  {
    int numPvContributorsGen{0};
    for (const auto& collision : collisions) { // loop over reco collisions associated to this gen collision
      auto thisCollId = collision.globalIndex();
      int const numPvContributors = collision.numContrib();
      auto groupedLcCandidates = lcCandidates.sliceBy(lcToPKPiWithMcAndMlPerCollision, thisCollId);
      int nCands{0}, nCandsInSignalRegion{0};

      if (numPvContributors > numPvContributorsGen) { // we take the associated reconstructed collision with higher number of PV contributors
        numPvContributorsGen = numPvContributors;
      }

      for (const auto& lcCandidate : groupedLcCandidates) {
        nCands++;
        if (runPolarisationAnalysis<charm_polarisation::DecayChannel::LcToPKPi, false, true>(lcCandidate, 0, numPvContributors, -1 /*MC particles*/, tracks)) {
          nCandsInSignalRegion++;
        }
      }
      fillMultHistos(numPvContributors, nCands, nCandsInSignalRegion);
    }

    for (const auto& mcParticle : mcParticles) {
      runMcGenPolarisationAnalysis<charm_polarisation::DecayChannel::LcToPKPi>(mcParticle, mcParticles, numPvContributorsGen);
    }
  }
  PROCESS_SWITCH(HfTaskCharmPolarisation, processLcToPKPiMc, "Process Lc candidates in MC without ML", false);
  // Lc->pK0s in MC with rectangular cuts
  void processLcToPK0SMc(aod::McCollisions::iterator const&,
                         McParticlesCascadeMatched const& mcParticles,
                         CollisionsWithMcLabels const& collisions, // this is grouped with SmallGroupsCollisionsWithMcLabels const& collisions,
                         FilteredCandLcToPK0SWSelFlagAndMc const& lcCandidates,
                         TracksWithExtra const& tracks)
  {
    int numPvContributorsGen{0};
    for (const auto& collision : collisions) { // loop over reco collisions associated to this gen collision
      auto thisCollId = collision.globalIndex();
      int const numPvContributors = collision.numContrib();
      auto groupedLcCandidates = lcCandidates.sliceBy(lcToPK0SWithMcAndMlPerCollision, thisCollId);
      int nCands{0}, nCandsInSignalRegion{0};

      if (numPvContributors > numPvContributorsGen) { // we take the associated reconstructed collision with higher number of PV contributors
        numPvContributorsGen = numPvContributors;
      }
      for (const auto& lcCandidate : groupedLcCandidates) {
        nCands++;
        if (runPolarisationAnalysis<charm_polarisation::DecayChannel::LcToPK0S, false, true>(lcCandidate, 0, numPvContributors, -1 /*MC particles*/, tracks)) {
          nCandsInSignalRegion++;
        }
      }
      fillMultHistos(numPvContributors, nCands, nCandsInSignalRegion);
    }

    for (const auto& mcParticle : mcParticles) {
      runMcGenPolarisationAnalysis<charm_polarisation::DecayChannel::LcToPK0S>(mcParticle, mcParticles, numPvContributorsGen);
    }
  }
  PROCESS_SWITCH(HfTaskCharmPolarisation, processLcToPK0SMc, "Process Lc PK0s candidates in MC without ML", false);

  // Lc->pKpi in MC with ML cuts
  void processLcToPKPiMcWithMl(aod::McCollisions::iterator const&,
                               McParticles3ProngMatched const& mcParticles,
                               CollisionsWithMcLabels const& collisions, // this is grouped with SmallGroups
                               FilteredCandLcToPKPiWSelFlagAndMcAndMl const& lcCandidates,
                               TracksWithExtra const& tracks)
  {
    int numPvContributorsGen{0};
    for (const auto& collision : collisions) { // loop over reco collisions associated to this gen collision
      auto thisCollId = collision.globalIndex();
      int const numPvContributors = collision.numContrib();
      auto groupedLcCandidates = lcCandidates.sliceBy(lcToPKPiWithMcAndMlPerCollision, thisCollId);
      int nCands{0}, nCandsInSignalRegion{0};

      if (numPvContributors > numPvContributorsGen) { // we take the associated reconstructed collision with higher number of PV contributors
        numPvContributorsGen = numPvContributors;
      }

      for (const auto& lcCandidate : groupedLcCandidates) {
        nCands++;
        if (runPolarisationAnalysis<charm_polarisation::DecayChannel::LcToPKPi, true, true>(lcCandidate, 0, numPvContributors, -1 /*MC particles*/, tracks)) {
          nCandsInSignalRegion++;
        }
      }
      fillMultHistos(numPvContributors, nCands, nCandsInSignalRegion);
    }

    for (const auto& mcParticle : mcParticles) {
      runMcGenPolarisationAnalysis<charm_polarisation::DecayChannel::LcToPKPi>(mcParticle, mcParticles, numPvContributorsGen);
    }
  }
  PROCESS_SWITCH(HfTaskCharmPolarisation, processLcToPKPiMcWithMl, "Process Lc candidates in MC with ML", false);
  // Lc->pK0s in MC with ML cuts
  void processLcToPK0SMcWithMl(aod::McCollisions::iterator const&,
                               McParticlesCascadeMatched const& mcParticles,
                               CollisionsWithMcLabels const& collisions, // this is grouped with SmallGroups
                               FilteredCandLcToPK0SWSelFlagAndMcAndMl const& lcCandidates,
                               TracksWithExtra const& tracks)
  {
    int numPvContributorsGen{0};
    for (const auto& collision : collisions) { // loop over reco collisions associated to this gen collision
      auto thisCollId = collision.globalIndex();
      int const numPvContributors = collision.numContrib();
      auto groupedLcCandidates = lcCandidates.sliceBy(lcToPK0SWithMcAndMlPerCollision, thisCollId);
      int nCands{0}, nCandsInSignalRegion{0};

      if (numPvContributors > numPvContributorsGen) { // we take the associated reconstructed collision with higher number of PV contributors
        numPvContributorsGen = numPvContributors;
      }
      for (const auto& lcCandidate : groupedLcCandidates) {
        nCands++;
        if (runPolarisationAnalysis<charm_polarisation::DecayChannel::LcToPK0S, true, true>(lcCandidate, 0, numPvContributors, -1 /*MC particles*/, tracks)) {
          nCandsInSignalRegion++;
        }
      }
      fillMultHistos(numPvContributors, nCands, nCandsInSignalRegion);
    }
    for (const auto& mcParticle : mcParticles) {
      runMcGenPolarisationAnalysis<charm_polarisation::DecayChannel::LcToPK0S>(mcParticle, mcParticles, numPvContributorsGen);
    }
  }
  PROCESS_SWITCH(HfTaskCharmPolarisation, processLcToPK0SMcWithMl, "Process Lc PK0s candidates in MC with ML", false);

  // Lc->pKpi in MC with ML cuts w/o mcCollision grouping (to study Lc background)
  void processLcToPKPiBackgroundMcWithMl(McParticles3ProngMatched const& mcParticles,
                                         FilteredCandLcToPKPiWSelFlagAndMcAndMl const& lcCandidates,
                                         TracksWithMcLabels const& tracks)
  {
    for (const auto& lcCandidate : lcCandidates) {
      runPolarisationAnalysis<charm_polarisation::DecayChannel::LcToPKPi, true, true, true>(lcCandidate, 0, /*numPvContributors*/ -1, mcParticles, tracks);
    }

    for (const auto& mcParticle : mcParticles) {
      runMcGenPolarisationAnalysis<charm_polarisation::DecayChannel::LcToPKPi>(mcParticle, mcParticles, /*numPvContributorsGen*/ -1);
    }
  }
  PROCESS_SWITCH(HfTaskCharmPolarisation, processLcToPKPiBackgroundMcWithMl, "Process Lc candidates in MC with ML w/o mcCollision grouping", false);

  // Event-plane resolution
  void processResolEventPlane(CollsWithQVecs::iterator const& collision,
                              aod::BCsWithTimestamps const&)
  {
    float centrality{-1.f};
    const auto rejectionMask = hfEvSel.getHfCollisionRejectionMask<true, CentralityEstimator::FT0C, aod::BCsWithTimestamps>(collision, centrality, ccdb, registry);
    if (rejectionMask != 0) {
      return;
    }
    centrality = getCentralityColl(collision, CentralityEstimator::FT0C);

    float const psiFT0a = epHelper.GetEventPlane(collision.qvecFT0ARe(), collision.qvecFT0AIm(), 2);
    float const psiFT0c = epHelper.GetEventPlane(collision.qvecFT0CRe(), collision.qvecFT0CIm(), 2);
    float const psiFT0m = epHelper.GetEventPlane(collision.qvecFT0MRe(), collision.qvecFT0MIm(), 2);
    float const psiFV0a = epHelper.GetEventPlane(collision.qvecFV0ARe(), collision.qvecFV0AIm(), 2);
    float const psiBPoss = epHelper.GetEventPlane(collision.qvecBPosRe(), collision.qvecBPosIm(), 2);
    float const psiBNegs = epHelper.GetEventPlane(collision.qvecBNegRe(), collision.qvecBNegIm(), 2);
    float const psiBTots = epHelper.GetEventPlane(collision.qvecBTotRe(), collision.qvecBTotIm(), 2);
    registry.fill(HIST("resolEvPlane/hEvPlaneAngleFV0A"), centrality, psiFV0a);
    registry.fill(HIST("resolEvPlane/hEvPlaneAngleFT0A"), centrality, psiFT0a);
    registry.fill(HIST("resolEvPlane/hEvPlaneAngleFT0C"), centrality, psiFT0c);
    registry.fill(HIST("resolEvPlane/hEvPlaneAngleFT0M"), centrality, psiFT0m);
    registry.fill(HIST("resolEvPlane/hEvPlaneAngleTPCpos"), centrality, psiBPoss);
    registry.fill(HIST("resolEvPlane/hEvPlaneAngleTPCneg"), centrality, psiBNegs);
    registry.fill(HIST("resolEvPlane/hEvPlaneAngleTPCtot"), centrality, psiBTots);

    registry.fill(HIST("resolEvPlane/hResolEvPlaneFT0CFT0A"), centrality, std::cos(2 * getDeltaPsiInRange(psiFT0c, psiFT0a, 2)));
    registry.fill(HIST("resolEvPlane/hResolEvPlaneFT0CFV0A"), centrality, std::cos(2 * getDeltaPsiInRange(psiFT0c, psiFV0a, 2)));
    registry.fill(HIST("resolEvPlane/hResolEvPlaneFT0CTPCpos"), centrality, std::cos(2 * getDeltaPsiInRange(psiFT0c, psiBPoss, 2)));
    registry.fill(HIST("resolEvPlane/hResolEvPlaneFT0CTPCneg"), centrality, std::cos(2 * getDeltaPsiInRange(psiFT0c, psiBNegs, 2)));
    registry.fill(HIST("resolEvPlane/hResolEvPlaneFT0CTPCtot"), centrality, std::cos(2 * getDeltaPsiInRange(psiFT0c, psiBTots, 2)));
    registry.fill(HIST("resolEvPlane/hResolEvPlaneFT0AFV0A"), centrality, std::cos(2 * getDeltaPsiInRange(psiFT0a, psiFV0a, 2)));
    registry.fill(HIST("resolEvPlane/hResolEvPlaneFT0ATPCpos"), centrality, std::cos(2 * getDeltaPsiInRange(psiFT0a, psiBPoss, 2)));
    registry.fill(HIST("resolEvPlane/hResolEvPlaneFT0ATPCneg"), centrality, std::cos(2 * getDeltaPsiInRange(psiFT0a, psiBNegs, 2)));
    registry.fill(HIST("resolEvPlane/hResolEvPlaneFT0ATPCtot"), centrality, std::cos(2 * getDeltaPsiInRange(psiFT0a, psiBTots, 2)));
    registry.fill(HIST("resolEvPlane/hResolEvPlaneFT0MFV0A"), centrality, std::cos(2 * getDeltaPsiInRange(psiFT0m, psiFV0a, 2)));
    registry.fill(HIST("resolEvPlane/hResolEvPlaneFT0MTPCpos"), centrality, std::cos(2 * getDeltaPsiInRange(psiFT0m, psiBPoss, 2)));
    registry.fill(HIST("resolEvPlane/hResolEvPlaneFT0MTPCneg"), centrality, std::cos(2 * getDeltaPsiInRange(psiFT0m, psiBNegs, 2)));
    registry.fill(HIST("resolEvPlane/hResolEvPlaneFT0MTPCtot"), centrality, std::cos(2 * getDeltaPsiInRange(psiFT0m, psiBTots, 2)));
    registry.fill(HIST("resolEvPlane/hResolEvPlaneFV0ATPCpos"), centrality, std::cos(2 * getDeltaPsiInRange(psiFV0a, psiBPoss, 2)));
    registry.fill(HIST("resolEvPlane/hResolEvPlaneFV0ATPCneg"), centrality, std::cos(2 * getDeltaPsiInRange(psiFV0a, psiBNegs, 2)));
    registry.fill(HIST("resolEvPlane/hResolEvPlaneFV0ATPCtot"), centrality, std::cos(2 * getDeltaPsiInRange(psiFV0a, psiBTots, 2)));
    registry.fill(HIST("resolEvPlane/hResolEvPlaneTPCposTPCneg"), centrality, std::cos(2 * getDeltaPsiInRange(psiBPoss, psiBNegs, 2)));
  }
  PROCESS_SWITCH(HfTaskCharmPolarisation, processResolEventPlane, "Process event-plane resolution", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<HfTaskCharmPolarisation>(cfgc)};
}
