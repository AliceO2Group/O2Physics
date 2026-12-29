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

/// \file closePairRejection.h
/// \brief Definition of ClosePairRejection class
/// \author Anton Riedel, TU München, anton.riedel@tum.de

#ifndef PWGCF_FEMTO_CORE_CLOSEPAIRREJECTION_H_
#define PWGCF_FEMTO_CORE_CLOSEPAIRREJECTION_H_

#include "PWGCF/Femto/Core/decayKinematics.h"
#include "PWGCF/Femto/Core/decayTrajectories.h"
#include "PWGCF/Femto/Core/histManager.h"
#include "PWGCF/Femto/Core/modes.h"

#include "Common/Core/RecoDecay.h"

#include <CommonConstants/MathConstants.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/Logger.h>

#include <TH1.h>

#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <numeric>
#include <random>
#include <string>
#include <type_traits>
#include <vector>

namespace o2::analysis::femto::closepairrejection
{
// enum for track histograms
enum CprHist {
  // kinemtics
  kAverage,
  kRadius0,
  kRadius1,
  kRadius2,
  kRadius3,
  kRadius4,
  kRadius5,
  kRadius6,
  kRadius7,
  kRadius8,
  kKinematic, // kinematic variable of the pair/triplet which are blocked
  kPhi1VsPhi2,
  kEta1VsEta2,
  kStats, // number of analysed and blocked pairs
  kCprHistogramLast
};

// bin indices (0-based fill values) of the kStats histogram; analysed = passed + rejected close + rejected invalid
enum CprStatsBin {
  kCprAllAnalyzed = 0,
  kCprRejectedClose = 1,   // rejected by the deta-dphistar cut
  kCprRejectedInvalid = 2, // rejected because eta*/phi* could not be computed: no TPC radius is reached by both particles
  kCprStatsBinLast = 3,
};

// shape of the cut in the deta-dphistar plane
enum class CprCutType : int {
  kEllipsoidal = 0, // reject if ((deta - detaCenter)/detaMax)^2 + ((dphistar - dphistarCenter)/dphistarMax)^2 < 1
  kRectangular,     // reject if |deta - detaCenter| < detaMax and |dphistar - dphistarCenter| < dphistarMax
  kCprCutTypeLast
};

// quantity the cut is applied to
enum class CprCutVariable : int {
  kAverage = 0, // deta-dphistar averaged over the TPC radii
  kAnyRadius,   // deta-dphistar at any of the TPC radii
  kBoth,        // reject if either the average or any radius is inside the cut
  kCprCutVariableLast
};

// template configurable group for Cpr
// DefaultActivateCut: default of activateCut (e.g. false for pairs of generated particles, where no detector effects are present)
// DefaultKinematicVariable: default of kinematicVariable (e.g. Q3 for triplets, kstar for pairs)
template <auto& Prefix, bool DefaultActivateCut = true, modes::KinematicVariable DefaultKinematicVariable = modes::KinematicVariable::kKstar>
struct ConfCpr : o2::framework::ConfigurableGroup {
  std::string prefix = std::string(Prefix);
  o2::framework::Configurable<bool> activateCut{"activateCut", DefaultActivateCut, "Activate the close pair rejection cut. If false, no pair is rejected (histograms are still filled if activatePlots is true)"};
  o2::framework::Configurable<bool> activatePlots{"activatePlots", true, "Activate the close pair rejection histograms. If false, no histograms are booked or filled"};
  o2::framework::Configurable<int> cutType{"cutType", static_cast<int>(CprCutType::kEllipsoidal), "Shape of the cut in the deta-dphistar plane (0->ellipsoidal, 1->rectangular)"};
  o2::framework::Configurable<int> cutVariable{"cutVariable", static_cast<int>(CprCutVariable::kAverage), "Quantity the cut is applied to (0->average deta-dphistar over the radii, 1->deta-dphistar at any radius, 2->both)"};
  o2::framework::Configurable<bool> plotAllRadii{"plotAllRadii", true, "Plot deta-dphi distribution at all radii"};
  o2::framework::Configurable<bool> plotAverage{"plotAverage", true, "Plot average deta dphi distribution"};
  o2::framework::Configurable<bool> plotAngularCorrelation{"plotAngularCorrelation", false, "Plot angular correlation of particles (eta1 vs eta2 & phi1 vs phi2)"};
  o2::framework::Configurable<bool> plotKinematic{"plotKinematic", true, "Plot kinematic (kstar/Q3) distribution of blocked pairs/triplets"};
  o2::framework::Configurable<int> kinematicVariable{"kinematicVariable", static_cast<int>(DefaultKinematicVariable), "Type of kinematic variable (0->kstar, 1->kT, 2->mT, 3->Q3) reported by the kinematic plot"};
  o2::framework::Configurable<float> detaMax{"detaMax", 0.01f, "Maximium deta"};
  o2::framework::Configurable<float> dphistarMax{"dphistarMax", 0.01f, "Maximum dphistar"};
  o2::framework::Configurable<float> detaCenter{"detaCenter", 0.f, "Center of deta cut"};
  o2::framework::Configurable<float> dphistarCenter{"dphistarCenter", 0.f, "Center of dphistar cut"};
  o2::framework::Configurable<float> kinematicMin{"kinematicMin", -1.f, "Minimum kstar/Q3 of pair/triplet for plotting (Set to negative value to turn off the cut)"};
  o2::framework::Configurable<float> kinematicMax{"kinematicMax", -1.f, "Maximum kstar/Q3 of pair/triplet for plotting (Set to negative value to turn off the cut)"};
  o2::framework::ConfigurableAxis binningKinematic{"binningKinematic", {100, 0, 1}, "Binning of kinematic variable of pair/triplet which are cut"};
  o2::framework::ConfigurableAxis binningDeta{"binningDeta", {{250, -0.5, 0.5}}, "deta"};
  o2::framework::ConfigurableAxis binningDphistar{"binningDphistar", {{250, -0.5, 0.5}}, "dphi"};
  o2::framework::ConfigurableAxis binningCorrelationPhi{"binningCorrelationPhi", {{720, 0, o2::constants::math::TwoPI}}, "Phi binning for correlation plot"};
  o2::framework::ConfigurableAxis binningCorrelationEta{"binningCorrelationEta", {{160, -0.8, 0.8}}, "Eta binning for correlation plot"};
  o2::framework::Configurable<int> seed{"seed", -1, "Seed to randomize particle 1 and particle 2. Set to negative value to deactivate. Set to 0 to generate unique seed in time."};
  o2::framework::Configurable<float> magField{"magField", 5, "MC ONLY: In case of pure MC processing (no reconstruction), set magnetic field in kG"};
};

inline constexpr const char PrefixCprTrackTrack[] = "CprTrackTrack";
inline constexpr const char PrefixCprTrackV0Daughter[] = "CprTrackV0Daughter";
inline constexpr const char PrefixCprTrackSigma0Daughter[] = "CprTrackSigma0Daughter";
inline constexpr const char PrefixCprTrackD0Daughter[] = "CprTrackD0Daughter";
inline constexpr const char PrefixCprTrackLcProton[] = "CprTrackLcProton";
inline constexpr const char PrefixCprTrackLcKaon[] = "CprTrackLcKaon";
inline constexpr const char PrefixCprTrackLcPion[] = "CprTrackLcPion";
inline constexpr const char PrefixCprD0DaughterD0DaughterPos[] = "CprD0DaughterD0DaughterPos";
inline constexpr const char PrefixCprD0DaughterD0DaughterNeg[] = "CprD0DaughterD0DaughterNeg";
inline constexpr const char PrefixCprTrackResonanceDaughter[] = "CprTrackResonanceDaughter";
inline constexpr const char PrefixCprTrackTwoPhotonResonanceDaughter[] = "CprTrackTwoPhotonResonanceDaughter";
inline constexpr const char PrefixCprTrackTwoTrackTwoPhotonResonanceDaughter[] = "CprTrackTwoTrackTwoPhotonResonanceDaughter";
inline constexpr const char PrefixCprTrackKinkDaughter[] = "CprTrackKinkDaughter";
inline constexpr const char PrefixCprV0DaughterV0DaughterPos[] = "CprV0DaughterV0DaughterPos";
inline constexpr const char PrefixCprV0DaughterV0DaughterNeg[] = "CprV0DaughterV0DaughterNeg";
inline constexpr const char PrefixCprV0DaughterResoDaughterPos[] = "CprV0DaughterResoDaughterPos";
inline constexpr const char PrefixCprV0DaughterResoDaughterNeg[] = "CprV0DaughterResoDaughterNeg";
inline constexpr const char PrefixCprTrackCascadeBachelor[] = "CprTrackCascadeBachelor";
inline constexpr const char PrefixCprMcParticleMcParticle[] = "CprMcParticleMcParticle";

// pairs
using ConfCprTrackTrack = ConfCpr<PrefixCprTrackTrack>;
using ConfCprTrackV0Daughter = ConfCpr<PrefixCprTrackV0Daughter>;
using ConfCprTrackSigma0Daughter = ConfCpr<PrefixCprTrackSigma0Daughter>;
using ConfCprTrackD0Daughter = ConfCpr<PrefixCprTrackD0Daughter>;
using ConfCprTrackLcProton = ConfCpr<PrefixCprTrackLcProton>;
using ConfCprTrackLcKaon = ConfCpr<PrefixCprTrackLcKaon>;
using ConfCprTrackLcPion = ConfCpr<PrefixCprTrackLcPion>;
using ConfCprD0DaugherD0DaughterPos = ConfCpr<PrefixCprD0DaughterD0DaughterPos>;
using ConfCprD0DaugherD0DaughterNeg = ConfCpr<PrefixCprD0DaughterD0DaughterNeg>;
using ConfCprTrackResonanceDaughter = ConfCpr<PrefixCprTrackResonanceDaughter>;
// no cut by default: CPR is a no-op for two-photon resonances (see ClosePairRejectionTrackTwoPhotonResonance)
using ConfCprTrackTwoPhotonResonanceDaughter = ConfCpr<PrefixCprTrackTwoPhotonResonanceDaughter, false>;
using ConfCprTrackKinkDaughter = ConfCpr<PrefixCprTrackKinkDaughter>;
using ConfCprV0DaugherV0DaughterPos = ConfCpr<PrefixCprV0DaughterV0DaughterPos>;
using ConfCprV0DaugherV0DaughterNeg = ConfCpr<PrefixCprV0DaughterV0DaughterNeg>;
using ConfCprV0DaughterResoDaughterPos = ConfCpr<PrefixCprV0DaughterResoDaughterPos>;
using ConfCprV0DaughterResoDaughterNeg = ConfCpr<PrefixCprV0DaughterResoDaughterNeg>;
using ConfCprTrackCascadeBachelor = ConfCpr<PrefixCprTrackCascadeBachelor>;
using ConfCprMcParticleMcParticle = ConfCpr<PrefixCprMcParticleMcParticle, false>; // generated particles, no cut by default
using ConfCprTrackTwoTrackTwoPhotonResonanceDaughter = ConfCpr<PrefixCprTrackTwoTrackTwoPhotonResonanceDaughter>;

// tpc radii for computing phistar
constexpr int Nradii = 9;
constexpr std::array<float, Nradii> TpcRadii = {85., 105., 125., 145., 165., 185., 205., 225., 245.}; // in cm

// directory names
inline constexpr char PrefixTrackTrackSe[] = "CPR_TrackTrack/SE/";
inline constexpr char PrefixTrackTrackMe[] = "CPR_TrackTrack/ME/";
inline constexpr char PrefixTrackV0DaughterSe[] = "CPR_TrackV0Dau/SE/";
inline constexpr char PrefixTrackV0DaughterMe[] = "CPR_TrackV0Dau/ME/";
inline constexpr char PrefixTrackSigma0DaughterSe[] = "CPR_TrackSigma0Dau/SE/";
inline constexpr char PrefixTrackSigma0DaughterMe[] = "CPR_TrackSigma0Dau/ME/";
inline constexpr char PrefixTrackD0DaughterSe[] = "CPR_TrackD0Dau/SE/";
inline constexpr char PrefixTrackD0DaughterMe[] = "CPR_TrackD0Dau/ME/";
inline constexpr char PrefixD0D0PosSe[] = "CPR_D0D0_PosDau/SE/";
inline constexpr char PrefixD0D0NegSe[] = "CPR_D0D0_NegDau/SE/";
inline constexpr char PrefixD0D0PosMe[] = "CPR_D0D0_PosDau/ME/";
inline constexpr char PrefixD0D0NegMe[] = "CPR_D0D0_NegDau/ME/";
inline constexpr char PrefixTrackLcProtonSe[] = "CPR_TrackLc_Proton/SE/";
inline constexpr char PrefixTrackLcKaonSe[] = "CPR_TrackLc_Kaon/SE/";
inline constexpr char PrefixTrackLcPionSe[] = "CPR_TrackLc_Pion/SE/";
inline constexpr char PrefixTrackLcProtonMe[] = "CPR_TrackLc_Proton/ME/";
inline constexpr char PrefixTrackLcKaonMe[] = "CPR_TrackLc_Kaon/ME/";
inline constexpr char PrefixTrackLcPionMe[] = "CPR_TrackLc_Pion/ME/";
inline constexpr char PrefixV0V0PosSe[] = "CPR_V0V0_PosDau/SE/";
inline constexpr char PrefixV0V0NegSe[] = "CPR_V0V0_NegDau/SE/";
inline constexpr char PrefixV0V0PosMe[] = "CPR_V0V0_PosDau/ME/";
inline constexpr char PrefixV0V0NegMe[] = "CPR_V0V0_NegDau/ME/";
inline constexpr char PrefixV0TwoTrackResonancePosSe[] = "CPR_V0Resonance_PosDau/SE/";
inline constexpr char PrefixV0TwoTrackResonanceNegSe[] = "CPR_V0Resonance_NegDau/SE/";
inline constexpr char PrefixV0TwoTrackResonancePosMe[] = "CPR_V0Resonance_PosDau/ME/";
inline constexpr char PrefixV0TwoTrackResonanceNegMe[] = "CPR_V0Resonance_NegDau/ME/";
inline constexpr char PrefixTrackTwoTrackResonanceSe[] = "CPR_TrackResonanceDau/SE/";
inline constexpr char PrefixTrackTwoTrackResonanceMe[] = "CPR_TrackResonanceDau/ME/";
inline constexpr char PrefixTrackTwoPhotonResonanceSe[] = "CPR_TrackTwoPhotonResonanceDau/SE/";
inline constexpr char PrefixTrackTwoPhotonResonanceMe[] = "CPR_TrackTwoPhotonResonanceDau/ME/";
inline constexpr char PrefixTrackTwoTrackTwoPhotonResonanceSe[] = "CPR_TrackTwoTrackTwoPhotonResonanceDau/SE/";
inline constexpr char PrefixTrackTwoTrackTwoPhotonResonanceMe[] = "CPR_TrackTwoTrackTwoPhotonResonanceDau/ME/";
inline constexpr char PrefixTrackCascadeBachelorSe[] = "CPR_TrackCascadeBachelor/SE/";
inline constexpr char PrefixTrackCascadeBachelorMe[] = "CPR_TrackCascadeBachelor/ME/";
inline constexpr char PrefixTrackKinkSe[] = "CPR_TrackKink/SE/";
inline constexpr char PrefixTrackKinkMe[] = "CPR_TrackKink/ME/";
inline constexpr char PrefixMcParticleMcParticleSe[] = "CPR_McParticleMcParticle/SE/";
inline constexpr char PrefixMcParticleMcParticleMe[] = "CPR_McParticleMcParticle/ME/";

// must be in sync with enum TrackVariables
// the enum gives the correct index in the array
constexpr std::array<histmanager::HistInfo<CprHist>, kCprHistogramLast> HistTable = {
  {{kAverage, o2::framework::HistType::kTH2F, "hAverage", "#Delta #eta vs #Delta #phi* (averaged over all radii); #Delta #eta; #Delta #phi*"},
   {kRadius0, o2::framework::HistType::kTH2F, "hRadius0", "Radius 0: #Delta #eta vs #Delta #phi*; #Delta #eta; #Delta #phi*"},
   {kRadius1, o2::framework::HistType::kTH2F, "hRadius1", "Radius 1: #Delta #eta vs #Delta #phi*; #Delta #eta; #Delta #phi*"},
   {kRadius2, o2::framework::HistType::kTH2F, "hRadius2", "Radius 2: #Delta #eta vs #Delta #phi*; #Delta #eta; #Delta #phi*"},
   {kRadius3, o2::framework::HistType::kTH2F, "hRadius3", "Radius 3: #Delta #eta vs #Delta #phi*; #Delta #eta; #Delta #phi*"},
   {kRadius4, o2::framework::HistType::kTH2F, "hRadius4", "Radius 4: #Delta #eta vs #Delta #phi*; #Delta #eta; #Delta #phi*"},
   {kRadius5, o2::framework::HistType::kTH2F, "hRadius5", "Radius 5: #Delta #eta vs #Delta #phi*; #Delta #eta; #Delta #phi*"},
   {kRadius6, o2::framework::HistType::kTH2F, "hRadius6", "Radius 6: #Delta #eta vs #Delta #phi*; #Delta #eta; #Delta #phi*"},
   {kRadius7, o2::framework::HistType::kTH2F, "hRadius7", "Radius 7: #Delta #eta vs #Delta #phi*; #Delta #eta; #Delta #phi*"},
   {kRadius8, o2::framework::HistType::kTH2F, "hRadius8", "Radius 8: #Delta #eta vs #Delta #phi*; #Delta #eta; #Delta #phi*"},
   {kKinematic, o2::framework::HistType::kTH1F, "hKinematic", "Kinematic distribution of blocked pairs; kinematic Variable (GeV/#it{c}); Entries"},
   {kPhi1VsPhi2, o2::framework::HistType::kTH2F, "hPhi1vsPhi2", "#phi_{1} vs #phi_{2}; #phi_{1}; #phi_{2}"},
   {kEta1VsEta2, o2::framework::HistType::kTH2F, "hEta1VsEta2", "#eta_{1} vs #eta_{2}; #eta_{1}; #eta_{2}"},
   {kStats, o2::framework::HistType::kTH1F, "hStats", "Stats; ; Entries"}}};

template <typename T>
auto makeCprHistSpecMap(const T& confCpr)
{
  return std::map<CprHist, std::vector<o2::framework::AxisSpec>>{
    {kAverage, {confCpr.binningDeta, confCpr.binningDphistar}},
    {kRadius0, {confCpr.binningDeta, confCpr.binningDphistar}},
    {kRadius1, {confCpr.binningDeta, confCpr.binningDphistar}},
    {kRadius2, {confCpr.binningDeta, confCpr.binningDphistar}},
    {kRadius3, {confCpr.binningDeta, confCpr.binningDphistar}},
    {kRadius4, {confCpr.binningDeta, confCpr.binningDphistar}},
    {kRadius5, {confCpr.binningDeta, confCpr.binningDphistar}},
    {kRadius6, {confCpr.binningDeta, confCpr.binningDphistar}},
    {kRadius7, {confCpr.binningDeta, confCpr.binningDphistar}},
    {kRadius8, {confCpr.binningDeta, confCpr.binningDphistar}},
    {kKinematic, {confCpr.binningKinematic}},
    {kPhi1VsPhi2, {confCpr.binningCorrelationPhi, confCpr.binningCorrelationPhi}},
    {kEta1VsEta2, {confCpr.binningCorrelationEta, confCpr.binningCorrelationEta}},
  };
};

/// angular positions of one side of a pair at the TPC radii used by the close pair rejection
struct CprPositions : decaykinematics::AngularPositions<Nradii> {
  float phiAtStart = 0.f; // direction at the start of the trajectory, for the angular correlation histograms
  float etaAtStart = 0.f;
};

template <auto& prefix>
class CloseTrackRejection
{
 public:
  CloseTrackRejection() = default;
  ~CloseTrackRejection() = default;

  template <typename T>
  void init(o2::framework::HistogramRegistry* registry,
            std::map<CprHist, std::vector<o2::framework::AxisSpec>> const& specs,
            T const& confCpr,
            int chargeAbsTrack1,
            int chargeAbsTrack2)
  {
    mDetaMax = confCpr.detaMax.value;
    mDphistarMax = confCpr.dphistarMax.value;

    // check the limits
    if (mDetaMax <= 0 || mDphistarMax <= 0) {
      LOG(fatal) << "Limits for Close Pair Rejection are invalid (0 or negative). Breaking...";
    }

    mDetaCenter = confCpr.detaCenter.value;
    mDphistarCenter = confCpr.dphistarCenter.value;

    mChargeAbsTrack1 = std::abs(chargeAbsTrack1);
    mChargeAbsTrack2 = std::abs(chargeAbsTrack2);

    mActivateCut = confCpr.activateCut.value;
    if (confCpr.cutType.value < 0 || confCpr.cutType.value >= static_cast<int>(CprCutType::kCprCutTypeLast)) {
      LOG(fatal) << "Invalid cut type for Close Pair Rejection: " << confCpr.cutType.value << " (0->ellipsoidal, 1->rectangular). Breaking...";
    }
    mCutType = static_cast<CprCutType>(confCpr.cutType.value);
    if (confCpr.cutVariable.value < 0 || confCpr.cutVariable.value >= static_cast<int>(CprCutVariable::kCprCutVariableLast)) {
      LOG(fatal) << "Invalid cut variable for Close Pair Rejection: " << confCpr.cutVariable.value << " (0->average, 1->any radius, 2->both). Breaking...";
    }
    mCutVariable = static_cast<CprCutVariable>(confCpr.cutVariable.value);

    mKinematicMin = confCpr.kinematicMin.value;
    mKinematicMax = confCpr.kinematicMax.value;

    // activatePlots is the master switch for all histograms
    const bool activatePlots = confCpr.activatePlots.value;
    mPlotAverage = activatePlots && confCpr.plotAverage.value;
    mPlotAllRadii = activatePlots && confCpr.plotAllRadii.value;
    mPlotAngularCorrelation = activatePlots && confCpr.plotAngularCorrelation.value;
    mPlotKinematic = activatePlots && confCpr.plotKinematic.value;
    mPlotStats = activatePlots;
    mKinematicVariable = static_cast<modes::KinematicVariable>(confCpr.kinematicVariable.value);

    if (confCpr.seed.value >= 0) {
      uint64_t randomSeed = 0;
      mRandomizeTracks = true;
      if (confCpr.seed.value == 0) {
        randomSeed = static_cast<uint64_t>(std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count());
      } else {
        randomSeed = static_cast<uint64_t>(confCpr.seed.value);
      }
      mRng = std::mt19937(randomSeed);
    }

    // check if we need to apply any cut or if a plot is requested
    // (the kinematic histogram is only filled for rejected pairs, so it alone does not need the computation)
    mIsActivated = mActivateCut || mPlotAverage || mPlotAllRadii || mPlotAngularCorrelation || mPlotStats;

    mHistogramRegistry = registry;

    if (mPlotStats) {
      const int nStatBins = static_cast<int>(kCprStatsBinLast);
      const o2::framework::AxisSpec axisStats = {nStatBins, -0.5, nStatBins - 0.5};
      mHistogramRegistry->add(std::string(prefix) + getHistNameV2(kStats, HistTable), getHistDesc(kStats, HistTable), getHistType(kStats, HistTable), {axisStats});
      auto* axis = mHistogramRegistry->get<TH1>(HIST(prefix) + HIST(histmanager::getHistName(kStats, HistTable)))->GetXaxis();
      axis->SetBinLabel(1 + kCprAllAnalyzed, "All analyzed pairs");
      axis->SetBinLabel(1 + kCprRejectedClose, "Rejected (close)");
      axis->SetBinLabel(1 + kCprRejectedInvalid, "Rejected (no common TPC radius)");
    }

    if (mPlotKinematic) {
      std::string kinematicDesc = histmanager::replaceFirstAxisTitle(getHistDesc(kKinematic, HistTable), modes::kinematicVariableToAxisTitle(mKinematicVariable));
      mHistogramRegistry->add(std::string(prefix) + getHistNameV2(kKinematic, HistTable), kinematicDesc.c_str(), getHistType(kKinematic, HistTable), {specs.at(kKinematic)});
    }

    if (mPlotAverage) {
      mHistogramRegistry->add(std::string(prefix) + getHistNameV2(kAverage, HistTable), getHistDesc(kAverage, HistTable), getHistType(kAverage, HistTable), {specs.at(kAverage)});
    }
    if (mPlotAllRadii) {
      mHistogramRegistry->add(std::string(prefix) + getHistNameV2(kRadius0, HistTable), getHistDesc(kRadius0, HistTable), getHistType(kRadius0, HistTable), {specs.at(kRadius0)});
      mHistogramRegistry->add(std::string(prefix) + getHistNameV2(kRadius1, HistTable), getHistDesc(kRadius1, HistTable), getHistType(kRadius1, HistTable), {specs.at(kRadius1)});
      mHistogramRegistry->add(std::string(prefix) + getHistNameV2(kRadius2, HistTable), getHistDesc(kRadius2, HistTable), getHistType(kRadius2, HistTable), {specs.at(kRadius2)});
      mHistogramRegistry->add(std::string(prefix) + getHistNameV2(kRadius3, HistTable), getHistDesc(kRadius3, HistTable), getHistType(kRadius3, HistTable), {specs.at(kRadius3)});
      mHistogramRegistry->add(std::string(prefix) + getHistNameV2(kRadius4, HistTable), getHistDesc(kRadius4, HistTable), getHistType(kRadius4, HistTable), {specs.at(kRadius4)});
      mHistogramRegistry->add(std::string(prefix) + getHistNameV2(kRadius5, HistTable), getHistDesc(kRadius5, HistTable), getHistType(kRadius5, HistTable), {specs.at(kRadius5)});
      mHistogramRegistry->add(std::string(prefix) + getHistNameV2(kRadius6, HistTable), getHistDesc(kRadius6, HistTable), getHistType(kRadius6, HistTable), {specs.at(kRadius6)});
      mHistogramRegistry->add(std::string(prefix) + getHistNameV2(kRadius7, HistTable), getHistDesc(kRadius7, HistTable), getHistType(kRadius7, HistTable), {specs.at(kRadius7)});
      mHistogramRegistry->add(std::string(prefix) + getHistNameV2(kRadius8, HistTable), getHistDesc(kRadius8, HistTable), getHistType(kRadius8, HistTable), {specs.at(kRadius8)});
    }

    if (mPlotAngularCorrelation) {
      mHistogramRegistry->add(std::string(prefix) + getHistNameV2(kPhi1VsPhi2, HistTable), getHistDesc(kPhi1VsPhi2, HistTable), getHistType(kPhi1VsPhi2, HistTable), {specs.at(kPhi1VsPhi2)});
      mHistogramRegistry->add(std::string(prefix) + getHistNameV2(kEta1VsEta2, HistTable), getHistDesc(kEta1VsEta2, HistTable), getHistType(kEta1VsEta2, HistTable), {specs.at(kEta1VsEta2)});
    }
  }

  void setMagField(float magField) { mMagField = magField; }

  // checks if the cut is activated; if so, computes deta/dphistar for the pair,
  // fills the "blocked" or "passed" histograms accordingly, and returns whether
  // the pair was rejected. If the cut is not activated, does nothing and returns false.
  // pairHistManager must expose getKinematic() (same interface PcManager::isCleanPair expects).
  // particles are either rows of a primary track table (starting at the primary vertex) or trajectories (e.g. of daughters
  // starting at their decay vertex, see decayTrajectories.h). The angular separation is computed from the positions of the
  // particles at the TPC radii, seen from the primary vertex (phi* and eta*)
  template <typename T1, typename T2, typename T3>
  [[nodiscard]] bool isClosePair(T1 const& particle1, T2 const& particle2, T3 const& pairHistManager)
  {
    if (!mIsActivated) {
      return false;
    }

    compute(positions(particle1, mChargeAbsTrack1), positions(particle2, mChargeAbsTrack2));

    bool isClose = mActivateCut && isClosePairCut();

    if (mPlotStats) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(getHistName(kStats, HistTable)), kCprAllAnalyzed);
      if (isClose) {
        mHistogramRegistry->fill(HIST(prefix) + HIST(getHistName(kStats, HistTable)), mHasCommonRadius ? kCprRejectedClose : kCprRejectedInvalid);
      }
    }

    if (isClose) {
      fillBlocked(pairHistManager.getKinematic(mKinematicVariable));
    } else {
      fillPassed(pairHistManager.getKinematic(mKinematicVariable));
    }

    return isClose;
  }

 private:
  /// angular positions of one side of the pair at all TPC radii: a primary particle row or a trajectory
  /// (e.g. of a daughter starting at its decay vertex), computed once per particle and pair
  template <typename T>
  CprPositions positions(T const& particle, int chargeAbs) const
  {
    decaykinematics::Trajectory trajectory;
    if constexpr (std::is_same_v<T, decaykinematics::Trajectory>) {
      trajectory = particle;
      trajectory.signedPt *= static_cast<float>(chargeAbs);
    } else {
      trajectory = decaytrajectories::primaryTrajectory(particle, chargeAbs);
    }
    return {decaykinematics::angularPositionsAtRadii(trajectory, TpcRadii, mMagField), trajectory.phi, trajectory.eta};
  }

  void compute(CprPositions const& positions1, CprPositions const& positions2)
  {
    // reset values
    mAverageDphistar = 0.f;
    mDeta = 0.f;
    int count = 0;
    mDphistar.fill(0.f);
    mDetastar.fill(0.f);
    mDphistarMask.fill(false);

    // if configured, randomly swap particle 1 and particle 2
    bool swapTracks = false;
    if (mRandomizeTracks) {
      swapTracks = (mSwapDist(mRng) == 1);
    }
    auto const& p1 = swapTracks ? positions2 : positions1;
    auto const& p2 = swapTracks ? positions1 : positions2;

    for (size_t i = 0; i < TpcRadii.size(); i++) {
      if (p1.valid[i] && p2.valid[i]) {
        mDphistar[i] = RecoDecay::constrainAngle(p1.phi[i] - p2.phi[i], -o2::constants::math::PI); // constrain angular difference between -pi and pi
        mDetastar[i] = p1.eta[i] - p2.eta[i];
        mDphistarMask[i] = true;
        count++;
      }
    }
    // for small momenta (or daughters of decays at large radii) the position might not exist at one or more radii;
    // without any common radius the separation is unknown, such a pair is rejected (if the cut is active) and not
    // plotted in the average
    mHasCommonRadius = count > 0;
    if (mHasCommonRadius) {
      mAverageDphistar = std::accumulate(mDphistar.begin(), mDphistar.end(), 0.f) / count; // only average values if the positions could be computed
      mDeta = std::accumulate(mDetastar.begin(), mDetastar.end(), 0.f) / count;
    }

    if (mPlotAngularCorrelation) {
      mPhi1 = p1.phiAtStart;
      mPhi2 = p2.phiAtStart;
      mEta1 = p1.etaAtStart;
      mEta2 = p2.etaAtStart;
    }
  }

  // checks if a deta-dphistar point lies inside the cut region (ellipse or rectangle around the configured center)
  [[nodiscard]] bool isInsideCut(float deta, float dphistar) const
  {
    if (mCutType == CprCutType::kEllipsoidal) {
      return std::hypot((dphistar - mDphistarCenter) / mDphistarMax, (deta - mDetaCenter) / mDetaMax) < 1.f;
    }
    return std::fabs(dphistar - mDphistarCenter) < mDphistarMax && std::fabs(deta - mDetaCenter) < mDetaMax;
  }

  [[nodiscard]] bool isClosePairCut() const
  {
    if (!mHasCommonRadius) {
      return true; // no radius reached by both particles (should not happen for tracks in the TPC), reject the pair
    }
    if (mCutVariable != CprCutVariable::kAnyRadius && isInsideCut(mDeta, mAverageDphistar)) {
      return true;
    }
    if (mCutVariable != CprCutVariable::kAverage) {
      for (size_t i = 0; i < TpcRadii.size(); i++) {
        if (mDphistarMask.at(i) && isInsideCut(mDetastar.at(i), mDphistar.at(i))) {
          return true;
        }
      }
    }
    return false;
  }

  // fill the "normal" distributions (deta-dphistar, angular correlation) for pairs that passed the cut
  void fillPassed(float kinematic) const
  {
    if (mKinematicMin > 0.f && kinematic < mKinematicMin) {
      return;
    }

    if (mKinematicMax > 0.f && kinematic > mKinematicMax) {
      return;
    }

    if (mPlotAngularCorrelation) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(getHistName(kPhi1VsPhi2, HistTable)), mPhi1, mPhi2);
      mHistogramRegistry->fill(HIST(prefix) + HIST(getHistName(kEta1VsEta2, HistTable)), mEta1, mEta2);
    }

    // fill average hist
    if (mPlotAverage && mHasCommonRadius) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(getHistName(kAverage, HistTable)), mDeta, mAverageDphistar);
    }

    // fill radii hists (each radius on its own: daughters of decays start beyond the inner radii)
    if (mPlotAllRadii) {
      if (mDphistarMask.at(0)) {
        mHistogramRegistry->fill(HIST(prefix) + HIST(getHistName(kRadius0, HistTable)), mDetastar.at(0), mDphistar.at(0));
      }
      if (mDphistarMask.at(1)) {
        mHistogramRegistry->fill(HIST(prefix) + HIST(getHistName(kRadius1, HistTable)), mDetastar.at(1), mDphistar.at(1));
      }
      if (mDphistarMask.at(2)) {
        mHistogramRegistry->fill(HIST(prefix) + HIST(getHistName(kRadius2, HistTable)), mDetastar.at(2), mDphistar.at(2));
      }
      if (mDphistarMask.at(3)) {
        mHistogramRegistry->fill(HIST(prefix) + HIST(getHistName(kRadius3, HistTable)), mDetastar.at(3), mDphistar.at(3));
      }
      if (mDphistarMask.at(4)) {
        mHistogramRegistry->fill(HIST(prefix) + HIST(getHistName(kRadius4, HistTable)), mDetastar.at(4), mDphistar.at(4));
      }
      if (mDphistarMask.at(5)) {
        mHistogramRegistry->fill(HIST(prefix) + HIST(getHistName(kRadius5, HistTable)), mDetastar.at(5), mDphistar.at(5));
      }
      if (mDphistarMask.at(6)) {
        mHistogramRegistry->fill(HIST(prefix) + HIST(getHistName(kRadius6, HistTable)), mDetastar.at(6), mDphistar.at(6));
      }
      if (mDphistarMask.at(7)) {
        mHistogramRegistry->fill(HIST(prefix) + HIST(getHistName(kRadius7, HistTable)), mDetastar.at(7), mDphistar.at(7));
      }
      if (mDphistarMask.at(8)) {
        mHistogramRegistry->fill(HIST(prefix) + HIST(getHistName(kRadius8, HistTable)), mDetastar.at(8), mDphistar.at(8));
      }
    }
  }

  // fill the kinematic (kstar/Q3) distribution of pairs that were blocked by the CPR cut
  void fillBlocked(float kinematic) const
  {
    if (!mPlotKinematic) {
      return;
    }

    if (mKinematicMin > 0.f && kinematic < mKinematicMin) {
      return;
    }

    if (mKinematicMax > 0.f && kinematic > mKinematicMax) {
      return;
    }
    mHistogramRegistry->fill(HIST(prefix) + HIST(getHistName(kKinematic, HistTable)), kinematic);
  }

  o2::framework::HistogramRegistry* mHistogramRegistry = nullptr;
  bool mPlotAllRadii = false;
  bool mPlotAverage = false;
  bool mPlotAngularCorrelation = false;
  bool mPlotKinematic = false;
  bool mPlotStats = false;
  modes::KinematicVariable mKinematicVariable = modes::KinematicVariable::kKstar;

  float mKinematicMin = -1.f;
  float mKinematicMax = -1.f;

  bool mActivateCut = false;
  CprCutType mCutType = CprCutType::kEllipsoidal;
  CprCutVariable mCutVariable = CprCutVariable::kAverage;

  bool mIsActivated = false;

  int mChargeAbsTrack1 = 0;
  int mChargeAbsTrack2 = 0;
  float mMagField = 0.f;
  float mDetaMax = 0.f;
  float mDphistarMax = 0.f;
  float mDetaCenter = 0.f;
  float mDphistarCenter = 0.f;

  float mAverageDphistar = 0.f;
  float mDeta = 0.f;             // average deta* over the radii
  bool mHasCommonRadius = false; // true if both particles reach at least one of the radii

  float mPhi1 = 0.f;
  float mPhi2 = 0.f;
  float mEta1 = 0.f;
  float mEta2 = 0.f;

  std::array<float, Nradii> mDphistar = {0.f};
  std::array<float, Nradii> mDetastar = {0.f};
  std::array<bool, Nradii> mDphistarMask = {false};

  bool mRandomizeTracks = false;
  std::mt19937 mRng;
  std::uniform_int_distribution<int> mSwapDist{0, 1};
};

template <auto& prefix>
class ClosePairRejectionTrackTrack
{
 public:
  template <typename T1>
  void init(o2::framework::HistogramRegistry* registry,
            std::map<CprHist, std::vector<o2::framework::AxisSpec>> const& specs,
            T1 const& confCpr,
            int absChargeTrack1,
            int absChargeTrack2)
  {
    mCtr.init(registry, specs, confCpr, absChargeTrack1, absChargeTrack2);
  }

  void setMagField(float magField) { mCtr.setMagField(magField); }

  template <typename T1, typename T2, typename T3>
  [[nodiscard]] bool isClosePair(T1 const& track1, T2 const& track2, T3 const& pairHistManager)
  {
    return mCtr.isClosePair(track1, track2, pairHistManager);
  }

 private:
  CloseTrackRejection<prefix> mCtr;
};

template <auto& prefixPosDaus, auto& prefixNegDaus>
class ClosePairRejectionV0V0
{
 public:
  template <typename T1, typename T2>
  void init(o2::framework::HistogramRegistry* registry,
            std::map<CprHist, std::vector<o2::framework::AxisSpec>> const& specsPos,
            std::map<CprHist, std::vector<o2::framework::AxisSpec>> const& specsNeg,
            T1 const& confCprPos,
            T2 const& confCprNeg)
  {
    mCtrPos.init(registry, specsPos, confCprPos, 1, 1);
    mCtrNeg.init(registry, specsNeg, confCprNeg, 1, 1);
  }

  void setMagField(float magField)
  {
    mCtrPos.setMagField(magField);
    mCtrNeg.setMagField(magField);
  }

  template <typename T1, typename T2, typename T3, typename T4>
  [[nodiscard]] bool isClosePair(T1 const& v01, T2 const& v02, T3 const& tracks, T4 const& pairHistManager)
  {
    const auto daughters1 = daughterTrajectories(v01, tracks);
    const auto daughters2 = daughterTrajectories(v02, tracks);
    bool isClosePos = mCtrPos.isClosePair(daughters1[0], daughters2[0], pairHistManager);
    bool isCloseNeg = mCtrNeg.isClosePair(daughters1[1], daughters2[1], pairHistManager);
    return isClosePos || isCloseNeg;
  }

 private:
  /// trajectories of the positive and negative daughter: from the decay tables for V0s (starting at the decay vertex)
  /// and D0s (starting at the primary vertex), from the track table for resonances
  template <typename T1, typename T2>
  static std::array<decaykinematics::Trajectory, 2> daughterTrajectories(T1 const& candidate, T2 const& tracks)
  {
    if constexpr (requires { candidate.thetaStar(); }) {
      return decaytrajectories::twoBodyDaughterTrajectories(candidate);
    } else {
      return {decaytrajectories::primaryTrajectory(tracks.rawIteratorAt(candidate.posDauId() - tracks.offset())),
              decaytrajectories::primaryTrajectory(tracks.rawIteratorAt(candidate.negDauId() - tracks.offset()))};
    }
  }

  CloseTrackRejection<prefixPosDaus> mCtrPos;
  CloseTrackRejection<prefixNegDaus> mCtrNeg;
};

template <auto& prefixTrackV0>
class ClosePairRejectionTrackV0 // can also be used for any particle type that has pos/neg daughters, like resonances
{
 public:
  template <typename T1>
  void init(o2::framework::HistogramRegistry* registry,
            std::map<CprHist, std::vector<o2::framework::AxisSpec>> const& specs,
            T1 const& confCpr,
            int absChargeTrack)
  {
    mCtr.init(registry, specs, confCpr, absChargeTrack, 1);
  }

  void setMagField(float magField) { mCtr.setMagField(magField); }

  template <typename T1, typename T2, typename T3, typename T4>
  [[nodiscard]] bool isClosePair(T1 const& track, T2 const& v0, T3 const& trackTable, T4 const& pairHistManager)
  {
    if constexpr (requires { v0.thetaStar(); }) {
      // daughters from the decay tables (V0s: starting at the decay vertex, D0s: at the primary vertex); compare with the same-charge daughter
      const auto daughters = decaytrajectories::twoBodyDaughterTrajectories(v0);
      return mCtr.isClosePair(track, track.sign() > 0 ? daughters[0] : daughters[1], pairHistManager);
    } else {
      // particles decaying at the primary vertex (e.g. resonances): the daughters are primary tracks
      if (track.sign() > 0) {
        auto posDau = trackTable.rawIteratorAt(v0.posDauId() - trackTable.offset());
        return mCtr.isClosePair(track, posDau, pairHistManager);
      }
      auto negDau = trackTable.rawIteratorAt(v0.negDauId() - trackTable.offset());
      return mCtr.isClosePair(track, negDau, pairHistManager);
    }
  }

 private:
  CloseTrackRejection<prefixTrackV0> mCtr;
};

template <auto& prefixProton, auto& prefixKaon, auto& prefixPion>
class ClosePairRejectionTrackLc
{
 public:
  template <typename T1, typename T2, typename T3>
  void init(o2::framework::HistogramRegistry* registry,
            std::map<CprHist, std::vector<o2::framework::AxisSpec>> const& specsProton,
            std::map<CprHist, std::vector<o2::framework::AxisSpec>> const& specsKaon,
            std::map<CprHist, std::vector<o2::framework::AxisSpec>> const& specsPion,
            T1 const& confCprProton,
            T2 const& confCprKaon,
            T3 const& confCprPion,
            int absChargeTrack)
  {
    mCtrProton.init(registry, specsProton, confCprProton, absChargeTrack, 1);
    mCtrKaon.init(registry, specsKaon, confCprKaon, absChargeTrack, 1);
    mCtrPion.init(registry, specsPion, confCprPion, absChargeTrack, 1);
  }

  void setMagField(float magField)
  {
    mCtrProton.setMagField(magField);
    mCtrKaon.setMagField(magField);
    mCtrPion.setMagField(magField);
  }

  /// prongs from the Lc decay table (proton, kaon, pion), starting at the primary vertex
  template <typename T1, typename T2, typename T3>
  [[nodiscard]] bool isClosePair(T1 const& track, T2 const& lc, T3 const& pairHistManager)
  {
    const auto prongs = decaytrajectories::lcDaughterTrajectories(lc); // decoded once for all three prongs
    bool isCloseProton = mCtrProton.isClosePair(track, prongs[0], pairHistManager);
    bool isCloseKaon = mCtrKaon.isClosePair(track, prongs[1], pairHistManager);
    bool isClosePion = mCtrPion.isClosePair(track, prongs[2], pairHistManager);
    return isCloseProton || isCloseKaon || isClosePion;
  }

 private:
  CloseTrackRejection<prefixProton> mCtrProton;
  CloseTrackRejection<prefixKaon> mCtrKaon;
  CloseTrackRejection<prefixPion> mCtrPion;
};

template <auto& prefixBachelor, auto& prefixV0Daughter, modes::Cascade cascadeType>
class ClosePairRejectionTrackCascade
{
 public:
  template <typename T1, typename T2>
  void init(o2::framework::HistogramRegistry* registry,
            std::map<CprHist, std::vector<o2::framework::AxisSpec>> const& specsBachelor,
            std::map<CprHist, std::vector<o2::framework::AxisSpec>> const& specsV0Daughter,
            T1 const& confCprBachelor,
            T2 const& confCprV0Daughter,
            int absChargeTrack)
  {
    mCtrBachelor.init(registry, specsBachelor, confCprBachelor, absChargeTrack, 1);
    mCtrV0Daughter.init(registry, specsV0Daughter, confCprV0Daughter, absChargeTrack, 1);
  }

  void setMagField(float magField)
  {
    mCtrBachelor.setMagField(magField);
    mCtrV0Daughter.setMagField(magField);
  }

  template <typename T1, typename T2, typename T3, typename T4>
  [[nodiscard]] bool isClosePair(T1 const& track, T2 const& cascade, T3 const& trackTable, T4 const& pairHistManager)
  {
    if constexpr (requires { cascade.thetaStar(); }) {
      // daughters from the decay tables: the bachelor starts at the cascade vertex, the Lambda daughters at the V0 vertex
      const auto daughters = decaytrajectories::cascadeDaughterTrajectories<cascadeType>(cascade);
      bool isCloseBachelor = mCtrBachelor.isClosePair(track, daughters[0], pairHistManager);
      bool isCloseV0Daughter = mCtrV0Daughter.isClosePair(track, track.sign() > 0 ? daughters[1] : daughters[2], pairHistManager);
      return isCloseBachelor || isCloseV0Daughter;
    } else {
      auto bachelor = trackTable.rawIteratorAt(cascade.bachelorId() - trackTable.offset());
      bool isCloseBachelor = mCtrBachelor.isClosePair(track, bachelor, pairHistManager);

      bool isCloseV0Daughter = false;
      if (track.sign() > 0) {
        auto posDau = trackTable.rawIteratorAt(cascade.posDauId() - trackTable.offset());
        isCloseV0Daughter = mCtrV0Daughter.isClosePair(track, posDau, pairHistManager);
      } else {
        auto negDau = trackTable.rawIteratorAt(cascade.negDauId() - trackTable.offset());
        isCloseV0Daughter = mCtrV0Daughter.isClosePair(track, negDau, pairHistManager);
      }

      return isCloseBachelor || isCloseV0Daughter;
    }
  }

 private:
  CloseTrackRejection<prefixBachelor> mCtrBachelor;
  CloseTrackRejection<prefixV0Daughter> mCtrV0Daughter;
};

template <auto& prefix, modes::Kink kinkType>
class ClosePairRejectionTrackKink
{
 public:
  template <typename T1>
  void init(o2::framework::HistogramRegistry* registry,
            std::map<CprHist, std::vector<o2::framework::AxisSpec>> const& specs,
            T1 const& confCpr,
            int absChargeTrack)
  {
    mCtr.init(registry, specs, confCpr, absChargeTrack, 1);
  }

  void setMagField(float magField)
  {
    mCtr.setMagField(magField);
  }

  template <typename T1, typename T2, typename T3, typename T4>
  [[nodiscard]] bool isClosePair(T1 const& track, T2 const& kink, T3 const& trackTable, T4 const& pairHistManager)
  {
    if constexpr (requires { kink.thetaStar(); }) {
      // charged daughter from the decay table, starting at the kink vertex
      return mCtr.isClosePair(track, decaytrajectories::kinkDaughterTrajectory<kinkType>(kink), pairHistManager);
    } else {
      auto daughter = trackTable.rawIteratorAt(kink.chaDauId() - trackTable.offset());
      return mCtr.isClosePair(track, daughter, pairHistManager);
    }
  }

 private:
  CloseTrackRejection<prefix> mCtr;
};

// photon legs are not in the Track table so Sigma0 pairs only need to cross-check aganist dau lambda
template <auto& prefixV0Daughter>
class ClosePairRejectionTrackSigma0
{
 public:
  template <typename T1>
  void init(o2::framework::HistogramRegistry* registry,
            std::map<CprHist, std::vector<o2::framework::AxisSpec>> const& specsV0Daughter,
            T1 const& confCprV0Daughter,
            int absChargeTrack)
  {
    mCtrV0Daughter.init(registry, specsV0Daughter, confCprV0Daughter, absChargeTrack, 1);
  }

  void setMagField(float magField)
  {
    mCtrV0Daughter.setMagField(magField);
  }

  template <typename T1, typename T2, typename T3, typename T4, typename T5>
  [[nodiscard]] bool isClosePair(T1 const& track, T2 const& sigma0, T3 const& lambdaTable, T4 const& trackTable, T5 const& pairHistManager)
  {
    // the Lambda daughters are reached through the Lambda row of the Sigma0
    auto lambda = lambdaTable.rawIteratorAt(sigma0.lambdaId() - lambdaTable.offset());
    if constexpr (requires { lambda.thetaStar(); }) {
      // Lambda daughters from the decay table of the Lambda, starting at the Lambda decay vertex
      const auto daughters = decaytrajectories::v0DaughterTrajectories(lambda);
      return mCtrV0Daughter.isClosePair(track, track.sign() > 0 ? daughters[0] : daughters[1], pairHistManager);
    } else {
      bool isCloseV0Daughter = false;
      if (track.sign() > 0) {
        auto posDau = trackTable.rawIteratorAt(lambda.posDauId() - trackTable.offset());
        isCloseV0Daughter = mCtrV0Daughter.isClosePair(track, posDau, pairHistManager);
      } else {
        auto negDau = trackTable.rawIteratorAt(lambda.negDauId() - trackTable.offset());
        isCloseV0Daughter = mCtrV0Daughter.isClosePair(track, negDau, pairHistManager);
      }

      return isCloseV0Daughter;
    }
  }

 private:
  CloseTrackRejection<prefixV0Daughter> mCtrV0Daughter;
};

// PCM photon daughters are, for now, not indexed into the track table (see photonBuilder.h):
// they are TPC-only tracks, so they cannot be confused for a global track the way two V0
// daughters or a track and a V0 daughter can -- there is no detector-overlap effect to correct
// for. This is a no-op placeholder so Track-TwoPhotonResonance pairs can use the same generic
// pair-building code path.
template <auto& prefix>
class ClosePairRejectionTrackTwoPhotonResonance
{
 public:
  template <typename T1>
  void init(o2::framework::HistogramRegistry* /*registry*/,
            std::map<CprHist, std::vector<o2::framework::AxisSpec>> const& /*specs*/,
            T1 const& /*confCpr*/,
            int /*absChargeTrack*/)
  {
  }

  void setMagField(float /*magField*/) {}

  template <typename T1, typename T2, typename T3>
  [[nodiscard]] bool isClosePair(T1 const& /*track*/, T2 const& /*resonance*/, T3 const& /*pairHistManager*/)
  {
    return false;
  }
};

template <auto& prefix>
class ClosePairRejectionMcParticleMcParticle
{
 public:
  /// confSelection1/2: the mc particle selections of the two particles. Their chargeSign sets the charge used for the
  /// curvature; for chargeSign = 0 (both signs selected) the sign of the stored signed pt is used
  template <typename T1, typename T2, typename T3>
  void init(o2::framework::HistogramRegistry* registry,
            std::map<CprHist, std::vector<o2::framework::AxisSpec>> const& specs,
            T1 const& confCpr,
            T2 const& confSelection1,
            T3 const& confSelection2)
  {
    mChargeSign1 = confSelection1.chargeSign.value;
    mChargeSign2 = confSelection2.chargeSign.value;
    mCtr.init(registry, specs, confCpr, 1, 1);
    mCtr.setMagField(confCpr.magField.value);
  }

  template <typename T1, typename T2, typename T3>
  [[nodiscard]] bool isClosePair(T1 const& mcParticle1, T2 const& mcParticle2, T3 const& pairHistManager)
  {
    return mCtr.isClosePair(trajectory(mcParticle1, mChargeSign1), trajectory(mcParticle2, mChargeSign2), pairHistManager);
  }

 private:
  template <typename T>
  static decaykinematics::Trajectory trajectory(T const& mcParticle, int chargeSign)
  {
    const float signedPt = chargeSign == 0 ? mcParticle.signedPt() : static_cast<float>(chargeSign) * std::abs(mcParticle.signedPt());
    return decaykinematics::Trajectory{signedPt, mcParticle.eta(), mcParticle.phi(), 0.f, 0.f, 0.f};
  }

  int mChargeSign1 = 0;
  int mChargeSign2 = 0;
  CloseTrackRejection<prefix> mCtr;
};

}; // namespace o2::analysis::femto::closepairrejection
#endif // PWGCF_FEMTO_CORE_CLOSEPAIRREJECTION_H_
