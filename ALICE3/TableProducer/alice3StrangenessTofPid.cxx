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
/// \file alice3StrangenessTofPid.cxx
/// \brief This task produces tof strangeness pid tables
/// \author Jesper Karlsson Gumprecht
///

#include "PWGLF/DataModel/LFStrangenessTables.h"

#include "ALICE3/Core/TrackUtilities.h"
#include "ALICE3/DataModel/OTFStrangeness.h"
#include "ALICE3/Utils/a3StrangenessTofPidHelper.h"
#include "Common/Core/TableHelper.h"
#include "Common/Core/trackUtilities.h"

#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>
#include <ReconstructionDataFormats/Track.h>
#include <ReconstructionDataFormats/TrackParametrization.h>

#include <TPDGCode.h>

#include <array>
#include <cmath>
#include <cstdlib>
#include <string>
#include <string_view>

using namespace o2;
using namespace o2::framework;
using namespace o2::upgrade::stratofpid;

using CascTofResults = StrangenessTofResults<Topology::Cascade>;
using V0TofResults = StrangenessTofResults<Topology::V0>;
using Alice3Tracks = soa::Join<aod::Tracks, aod::TracksCov, aod::McTrackLabels>;
using FullV0Candidates = soa::Join<aod::V0CandidateIndices, aod::V0CandidateCores>;
using FullCascadeCandidates = soa::Join<aod::StoredCascCores, aod::CascIndices, aod::A3CascadeMcLabels>;
using Alice3Collision = soa::Join<aod::Collisions, aod::McCollisionLabels>::iterator;

namespace daughter
{
enum Type : int { Pos = 0,
                  Neg,
                  Bach,
                  NDaughters };
constexpr auto Names = std::to_array<std::string_view>({"Pos", "Neg", "Bach"});
} // namespace daughter

// Candidate hypotheses, with the histogram folder, mother PDG and expected daughter PDGs (pos, neg, bach) of each
namespace species
{
enum Type : int { K0S = 0,
                  Lambda,
                  AntiLambda,
                  Xi,
                  AntiXi,
                  Omega,
                  AntiOmega };
constexpr auto Dirs = std::to_array<std::string_view>({"K0S/", "Lambda/", "AntiLambda/", "Xi/", "AntiXi/", "Omega/", "AntiOmega/"});
constexpr auto MotherPdgs = std::to_array<int>({PDG_t::kK0Short, PDG_t::kLambda0, PDG_t::kLambda0Bar, PDG_t::kXiMinus, PDG_t::kXiPlusBar, PDG_t::kOmegaMinus, PDG_t::kOmegaPlusBar});
constexpr auto DaughterPdgs = std::to_array<std::array<int, daughter::NDaughters>>({{PDG_t::kPiPlus, PDG_t::kPiMinus, 0},
                                                                                    {PDG_t::kProton, PDG_t::kPiMinus, 0},
                                                                                    {PDG_t::kPiPlus, PDG_t::kProtonBar, 0},
                                                                                    {PDG_t::kProton, PDG_t::kPiMinus, PDG_t::kPiMinus},
                                                                                    {PDG_t::kPiPlus, PDG_t::kProtonBar, PDG_t::kPiPlus},
                                                                                    {PDG_t::kProton, PDG_t::kPiMinus, PDG_t::kKMinus},
                                                                                    {PDG_t::kPiPlus, PDG_t::kProtonBar, PDG_t::kKPlus}});
} // namespace species

namespace category
{
enum Type : int { All = 0,
                  TrueCandidate,
                  TrueDaughter };
constexpr auto Dirs = std::to_array<std::string_view>({"All/", "TrueCandidate/", "TrueDaughter/"});
} // namespace category

namespace layer
{
enum Type : int { Inner = 0,
                  Outer };
constexpr auto Names = std::to_array<std::string_view>({"Inner", "Outer"});
} // namespace layer

struct Alice3StrangenessTofPid {
  Produces<aod::A3K0SInnerTofPid> tableA3K0SInnerTofPid;                     // contains K0S strangeness iTOF nsigma
  Produces<aod::A3K0SOuterTofPid> tableA3K0SOuterTofPid;                     // contains K0S strangeness oTOF nsigma
  Produces<aod::A3LambdaInnerTofPid> tableA3LambdaInnerTofPid;               // contains lambda strangeness iTOF nsigma
  Produces<aod::A3LambdaOuterTofPid> tableA3LambdaOuterTofPid;               // contains lambda strangeness oTOF nsigma
  Produces<aod::A3K0SExpectedInnerTimes> tableA3K0SExpectedInnerTimes;       // contains K0S strangeness iTOF info
  Produces<aod::A3K0SExpectedOuterTimes> tableA3K0SExpectedOuterTimes;       // contains K0S strangeness oTOF info
  Produces<aod::A3LambdaExpectedInnerTimes> tableA3LambdaExpectedInnerTimes; // contains lambda strangeness iTOF info
  Produces<aod::A3LambdaExpectedOuterTimes> tableA3LambdaExpectedOuterTimes; // contains lambda strangeness oTOF info
  Produces<aod::A3XiInnerTofPid> tableA3XiInnerTofPid;                       // contains xi strangeness iTOF nsigma
  Produces<aod::A3XiOuterTofPid> tableA3XiOuterTofPid;                       // contains xi strangeness oTOF nsigma
  Produces<aod::A3OmegaInnerTofPid> tableA3OmegaInnerTofPid;                 // contains omega strangeness iTOF nsigma
  Produces<aod::A3OmegaOuterTofPid> tableA3OmegaOuterTofPid;                 // contains omega strangeness oTOF nsigma
  Produces<aod::A3XiExpectedInnerTimes> tableA3XiExpectedInnerTimes;         // contains xi strangeness iTOF info
  Produces<aod::A3XiExpectedOuterTimes> tableA3XiExpectedOuterTimes;         // contains xi strangeness oTOF info
  Produces<aod::A3OmegaExpectedInnerTimes> tableA3OmegaExpectedInnerTimes;   // contains omega strangeness iTOF info
  Produces<aod::A3OmegaExpectedOuterTimes> tableA3OmegaExpectedOuterTimes;   // contains omega strangeness oTOF info

  struct : ConfigurableGroup {
    ConfigurableAxis axisNSigma{"axisNSigma", {200, -10, 10}, "N sigma axis"};
    ConfigurableAxis axisCollisionTime{"axisCollisionTime", {200, -1e-3, 1e-3}, "Time delta axis"};
    ConfigurableAxis axisTimeDelta{"axisTimeDelta", {300, -1500, 1500}, "Time delta axis"};
    ConfigurableAxis axisTime{"axisTime", {1000, 0, 10000}, "Time axis"};
    ConfigurableAxis axisPt{"axisPt", {VARIABLE_WIDTH, 0.0f, 0.1f, 0.2f, 0.3f, 0.4f, 0.5f, 0.6f, 0.7f, 0.8f, 0.9f, 1.0f, 1.1f, 1.2f, 1.3f, 1.4f, 1.5f, 1.6f, 1.7f, 1.8f, 1.9f, 2.0f, 2.2f, 2.4f, 2.6f, 2.8f, 3.0f, 3.2f, 3.4f, 3.6f, 3.8f, 4.0f, 4.4f, 4.8f, 5.2f, 5.6f, 6.0f, 6.5f, 7.0f, 7.5f, 8.0f, 9.0f, 10.0f, 11.0f, 12.0f, 13.0f, 14.0f, 15.0f, 17.0f, 19.0f, 21.0f, 23.0f, 25.0f, 30.0f, 35.0f, 40.0f, 50.0f}, "pt axis for QA histograms"};
  } axes;

  struct : ConfigurableGroup {
    std::string prefix = "cfgTof";

    // Time Of Flight
    Configurable<float> innerRadius{"innerRadius", 21., "Radius of iTOF (cm)"};
    Configurable<float> innerResolution{"innerResolution", 20., "Timing resolution of iTOF (ps)"};
    Configurable<float> outerRadius{"outerRadius", 92., "Radius of oTOF (cm)"};
    Configurable<float> outerResolution{"outerResolution", 20., "Timing resolution of oTOF (ps)"};
    Configurable<float> innerLength{"innerLength", 124., "Length of iTOF (cm)"};
    Configurable<float> outerLength{"outerLength", 250., "Length of oTOF (cm)"};
  } cfgTof;

  struct : ConfigurableGroup {
    std::string prefix = "produce";

    // Tables
    Configurable<bool> tableInnerNSigmaK0S{"tableInnerNSigmaK0S", true, "Produce NSigma tables for K0S candidate"};
    Configurable<bool> tableOuterNSigmaK0S{"tableOuterNSigmaK0S", true, "Produce NSigma tables for K0S candidate"};
    Configurable<bool> tableInnerExpectedTimesK0S{"tableInnerExpectedTimesK0S", false, "Produce expected and measured times tables for K0S candidate"};
    Configurable<bool> tableOuterExpectedTimesK0S{"tableOuterExpectedTimesK0S", false, "Produce expected and measured times tables for K0S candidate"};
    Configurable<bool> tableInnerNSigmaLambda{"tableInnerNSigmaLambda", true, "Produce NSigma tables for Lambda candidate"};
    Configurable<bool> tableOuterNSigmaLambda{"tableOuterNSigmaLambda", true, "Produce NSigma tables for Lambda candidate"};
    Configurable<bool> tableInnerExpectedTimesLambda{"tableInnerExpectedTimesLambda", false, "Produce expected and measured times tables for Lambda candidate"};
    Configurable<bool> tableOuterExpectedTimesLambda{"tableOuterExpectedTimesLambda", false, "Produce expected and measured times tables for Lambda candidate"};
    Configurable<bool> tableInnerNSigmaXi{"tableInnerNSigmaXi", true, "Produce NSigma tables for xi candidate"};
    Configurable<bool> tableOuterNSigmaXi{"tableOuterNSigmaXi", true, "Produce NSigma tables for xi candidate"};
    Configurable<bool> tableInnerExpectedTimesXi{"tableInnerExpectedTimesXi", false, "Produce expected and measured times tables for xi candidate"};
    Configurable<bool> tableOuterExpectedTimesXi{"tableOuterExpectedTimesXi", false, "Produce expected and measured times tables for xi candidate"};
    Configurable<bool> tableInnerNSigmaOmega{"tableInnerNSigmaOmega", true, "Produce NSigma tables for omega candidate"};
    Configurable<bool> tableOuterNSigmaOmega{"tableOuterNSigmaOmega", true, "Produce NSigma tables for omega candidate"};
    Configurable<bool> tableInnerExpectedTimesOmega{"tableInnerExpectedTimesOmega", false, "Produce expected and measured times tables for omega candidate"};
    Configurable<bool> tableOuterExpectedTimesOmega{"tableOuterExpectedTimesOmega", false, "Produce expected and measured times tables for omega candidate"};

    // Histograms
    Configurable<bool> histosK0S{"histosK0S", false, "Produce histograms for K0S candidates"};
    Configurable<bool> histosLambda{"histosLambda", false, "Produce histograms for lambda candidates"};
    Configurable<bool> histosAntiLambda{"histosAntiLambda", false, "Produce histograms for anti lambda candidates"};
    Configurable<bool> histosXi{"histosXi", false, "Produce histograms for xi candidates"};
    Configurable<bool> histosAntiXi{"histosAntiXi", false, "Produce histograms for anti xi candidates"};
    Configurable<bool> histosOmega{"histosOmega", false, "Produce histograms for omega candidates"};
    Configurable<bool> histosAntiOmega{"histosAntiOmega", false, "Produce histograms for anti omega candidates"};
  } produce;

  Configurable<float> magneticField{"magneticField", 20.0f, "Magnetic field (in kilogauss)"};
  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject};
  StrangenessTofPid<Topology::Cascade> tofPidCasc;
  StrangenessTofPid<Topology::V0> tofPidV0;
  Service<o2::framework::O2DatabasePDG> pdgDB{};
  static constexpr float NanoToPico = 1e+3;
  static constexpr int ChargeV0 = 0;
  static constexpr std::array<float, o2::track::kLabCovMatSize> ParentTrackCovMatrix{};

  struct TrueTrackInfo {
    float productionTime{};
    float mass{};
    o2::track::TrackParCov track;
    float decayRadius{-1.f};
  };

  // nsigma of a track in one TOF layer, or NoPidSignal if the track has no hit in that layer
  static float nSigmaForTable(const TrackTofResult& track, const layer::Type tofLayer)
  {
    if (tofLayer == layer::Inner) {
      return track.hasInnerTof ? track.nSigmaInner : o2::upgrade::pid::NoPidSignal;
    }
    return track.hasOuterTof ? track.nSigmaOuter : o2::upgrade::pid::NoPidSignal;
  }

  template <typename TMcParticle>
  TrueTrackInfo getTrueTrackInfo(const TMcParticle& particle)
  {
    TrueTrackInfo info{particle.vt(), static_cast<float>(pdgDB->Mass(particle.pdgCode())), o2::upgrade::convertMCParticleToO2Track(particle, pdgDB)};
    if (particle.has_daughters()) {
      const auto daughter = particle.template daughters_as<aod::McParticles>().begin();
      info.decayRadius = std::hypot(daughter.vx(), daughter.vy());
    }
    return info;
  }

  template <typename TMcParticle>
  int getV0MotherPdg(const TMcParticle& posParticle, const TMcParticle& negParticle)
  {
    if (!posParticle.has_mothers() || !negParticle.has_mothers()) {
      return 0;
    }
    if (posParticle.mothersIds().front() != negParticle.mothersIds().front()) {
      return 0;
    }
    return posParticle.template mothers_first_as<aod::McParticles>().pdgCode();
  }

  template <typename TMcParticle>
  int getCascadeMotherPdg(const TMcParticle& posParticle, const TMcParticle& negParticle, const TMcParticle& bachParticle)
  {
    if (std::abs(getV0MotherPdg(posParticle, negParticle)) != PDG_t::kLambda0 || !bachParticle.has_mothers()) {
      return 0;
    }
    const auto v0Particle = posParticle.template mothers_first_as<aod::McParticles>();
    if (!v0Particle.has_mothers() || v0Particle.mothersIds().front() != bachParticle.mothersIds().front()) {
      return 0;
    }
    return bachParticle.template mothers_first_as<aod::McParticles>().pdgCode();
  }

  // Book, for every category, TOF layer and daughter: nsigma and measured - expected time vs pT,
  // expected and measured arrival time, and measured vs expected; plus the candidate pT (not for TrueDaughter)
  void addCategoryHistos(const species::Type speciesType, const bool hasBachelor)
  {
    const int nDaughters = hasBachelor ? daughter::NDaughters : daughter::Bach;
    for (int iCategory = 0; iCategory < static_cast<int>(std::size(category::Dirs)); ++iCategory) {
      const std::string dir = std::string(species::Dirs[speciesType]) + std::string(category::Dirs[iCategory]);
      if (iCategory != category::TrueDaughter) {
        histos.add((dir + "hPt").c_str(), "hPt;#it{p}_{T} (GeV/#it{c});Counts", kTH1D, {{axes.axisPt}});
      }
      for (const auto& layerName : layer::Names) {
        for (int iDaughter = 0; iDaughter < nDaughters; ++iDaughter) {
          const std::string prefix = "h" + std::string(layerName);
          const std::string suffix = std::string(daughter::Names[iDaughter]);
          const std::string nameNSigma = std::string(prefix).append("NSigma").append(suffix).append("VsPt");
          const std::string nameTimeDelta = std::string(prefix).append("TimeDelta").append(suffix).append("VsPt");
          const std::string nameExpected = std::string(prefix).append("ExpectedArrivalTime").append(suffix);
          const std::string nameMeasured = std::string(prefix).append("MeasuredArrivalTime").append(suffix);
          const std::string nameMeasuredVsExpected = std::string(prefix).append("MeasuredVsExpectedArrivalTime").append(suffix);
          histos.add((dir + nameNSigma).c_str(), (nameNSigma + ";#it{p}_{T} (GeV/#it{c});n#sigma").c_str(), kTH2D, {{axes.axisPt}, {axes.axisNSigma}});
          histos.add((dir + nameTimeDelta).c_str(), (nameTimeDelta + ";#it{p}_{T} (GeV/#it{c});t_{meas} - t_{exp} (ps)").c_str(), kTH2D, {{axes.axisPt}, {axes.axisTimeDelta}});
          histos.add((dir + nameExpected).c_str(), (nameExpected + ";Expected time (ps);Counts").c_str(), kTH1D, {{axes.axisTime}});
          histos.add((dir + nameMeasured).c_str(), (nameMeasured + ";Measured time (ps);Counts").c_str(), kTH1D, {{axes.axisTime}});
          histos.add((dir + nameMeasuredVsExpected).c_str(), (nameMeasuredVsExpected + ";Measured time (ps);Expected time (ps)").c_str(), kTH2D, {{axes.axisTime}, {axes.axisTime}});
        }
      }
    }
  }

  // Fill the histograms of one daughter track in one TOF layer
  template <species::Type S, category::Type C, layer::Type L, daughter::Type D>
  void fillTrackHistos(const TrackTofResult& track, const float pt)
  {
    const bool hasTof = (L == layer::Inner) ? track.hasInnerTof : track.hasOuterTof;
    if (!hasTof) {
      return;
    }
    const float nSigma = (L == layer::Inner) ? track.nSigmaInner : track.nSigmaOuter;
    const float measuredTime = ((L == layer::Inner) ? track.measuredTimeInner : track.measuredTimeOuter) * NanoToPico;
    const float expectedTime = ((L == layer::Inner) ? track.expectedTimeInner : track.expectedTimeOuter) * NanoToPico;

    constexpr auto Prefix = HIST(species::Dirs[S]) + HIST(category::Dirs[C]) + HIST("h") + HIST(layer::Names[L]);
    histos.fill(Prefix + HIST("NSigma") + HIST(daughter::Names[D]) + HIST("VsPt"), pt, nSigma);
    histos.fill(Prefix + HIST("TimeDelta") + HIST(daughter::Names[D]) + HIST("VsPt"), pt, measuredTime - expectedTime);
    histos.fill(Prefix + HIST("ExpectedArrivalTime") + HIST(daughter::Names[D]), expectedTime);
    histos.fill(Prefix + HIST("MeasuredArrivalTime") + HIST(daughter::Names[D]), measuredTime);
    histos.fill(Prefix + HIST("MeasuredVsExpectedArrivalTime") + HIST(daughter::Names[D]), measuredTime, expectedTime);
  }

  // Fill one category; fillDaughter selects which daughters are filled
  template <species::Type S, category::Type C, bool HasBachelor, typename TResults>
  void fillCategoryHistos(const TResults& results, const float pt, const std::array<bool, daughter::NDaughters>& fillDaughter)
  {
    if constexpr (C != category::TrueDaughter) {
      histos.fill(HIST(species::Dirs[S]) + HIST(category::Dirs[C]) + HIST("hPt"), pt);
    }
    if (fillDaughter[daughter::Pos]) {
      fillTrackHistos<S, C, layer::Inner, daughter::Pos>(results.pos, pt);
      fillTrackHistos<S, C, layer::Outer, daughter::Pos>(results.pos, pt);
    }
    if (fillDaughter[daughter::Neg]) {
      fillTrackHistos<S, C, layer::Inner, daughter::Neg>(results.neg, pt);
      fillTrackHistos<S, C, layer::Outer, daughter::Neg>(results.neg, pt);
    }
    if constexpr (HasBachelor) {
      if (fillDaughter[daughter::Bach]) {
        fillTrackHistos<S, C, layer::Inner, daughter::Bach>(results.bach, pt);
        fillTrackHistos<S, C, layer::Outer, daughter::Bach>(results.bach, pt);
      }
    }
  }

  // Fill all categories for one hypothesis; motherPdg is the MC truth of the candidate, daughterPdgs of its tracks
  template <species::Type S, bool HasBachelor, typename TResults>
  void fillSpeciesHistos(const TResults& results, const float pt, const int motherPdg, const std::array<int, daughter::NDaughters>& daughterPdgs)
  {
    static constexpr std::array<bool, daughter::NDaughters> AllDaughters{true, true, true};
    fillCategoryHistos<S, category::All, HasBachelor>(results, pt, AllDaughters);
    if (motherPdg == species::MotherPdgs[S]) {
      fillCategoryHistos<S, category::TrueCandidate, HasBachelor>(results, pt, AllDaughters);
    }
    const std::array<bool, daughter::NDaughters> trueDaughters{daughterPdgs[daughter::Pos] == species::DaughterPdgs[S][daughter::Pos],
                                                               daughterPdgs[daughter::Neg] == species::DaughterPdgs[S][daughter::Neg],
                                                               daughterPdgs[daughter::Bach] == species::DaughterPdgs[S][daughter::Bach]};
    fillCategoryHistos<S, category::TrueDaughter, HasBachelor>(results, pt, trueDaughters);
  }

  struct TimeOfFlight {
    float iTofResolution{}, iTofRadius{};
    float oTofResolution{}, oTofRadius{};
    float iTofLength{}, oTofLength{};
  } tof;

  void init(InitContext& initContext)
  {
    auto tryGetCfgFromTask = [&](const char* targetCfg, float& localVariable, float localCfg) {
      if (!common::core::getTaskOptionValue(initContext, "on-the-fly-tof-pid", targetCfg, localVariable, false)) {
        LOG(info) << "Failed to get '" << targetCfg << "' from on-the-fly-tof-pid, using localCfg value " << localCfg;
        localVariable = localCfg;
      } else {
        LOG(info) << "Got '" << targetCfg << "' = " << localVariable << " from on-the-fly-tof-pid";
      }
    };

    tryGetCfgFromTask("innerTOFTimeReso", tof.iTofResolution, cfgTof.innerResolution);
    tryGetCfgFromTask("innerTOFRadius", tof.iTofRadius, cfgTof.innerRadius);
    tryGetCfgFromTask("outerTOFTimeReso", tof.oTofResolution, cfgTof.outerResolution);
    tryGetCfgFromTask("outerTOFRadius", tof.oTofRadius, cfgTof.outerRadius);
    tryGetCfgFromTask("innerTOFLength", tof.iTofLength, cfgTof.innerLength);
    tryGetCfgFromTask("outerTOFLength", tof.oTofLength, cfgTof.outerLength);

    tofPidCasc.setResolution(tof.iTofResolution, tof.oTofResolution);
    tofPidCasc.setRadius(tof.iTofRadius, tof.oTofRadius);
    tofPidCasc.setMagneticField(magneticField);
    tofPidCasc.setLength(tof.iTofLength, tof.oTofLength);
    tofPidV0.setResolution(tof.iTofResolution, tof.oTofResolution);
    tofPidV0.setRadius(tof.iTofRadius, tof.oTofRadius);
    tofPidV0.setMagneticField(magneticField);
    tofPidV0.setLength(tof.iTofLength, tof.oTofLength);

    if (doprocessV0s) {
      if (produce.histosK0S) {
        addCategoryHistos(species::K0S, false);
      }
      if (produce.histosLambda) {
        addCategoryHistos(species::Lambda, false);
      }
      if (produce.histosAntiLambda) {
        addCategoryHistos(species::AntiLambda, false);
      }
    }
    if (doprocessCascades) {
      if (produce.histosXi) {
        addCategoryHistos(species::Xi, true);
      }
      if (produce.histosAntiXi) {
        addCategoryHistos(species::AntiXi, true);
      }
      if (produce.histosOmega) {
        addCategoryHistos(species::Omega, true);
      }
      if (produce.histosAntiOmega) {
        addCategoryHistos(species::AntiOmega, true);
      }
    }
    histos.print();
  }

  void processV0s(Alice3Collision const& collision, FullV0Candidates const& v0Candidates, Alice3Tracks const&, aod::McParticles const&, aod::McCollisions const&)
  {
    const std::array<float, 3> vtx = {collision.posX(), collision.posY(), collision.posZ()};
    for (const auto& v0 : v0Candidates) {
      const std::array<float, 3> v0SV = {v0.x(), v0.y(), v0.z()};
      const std::array<float, 3> v0P = {v0.px(), v0.py(), v0.pz()};
      o2::track::TrackParCov trackParCovV0(v0SV, v0P, ParentTrackCovMatrix, ChargeV0);

      const auto posTrack = v0.template posTrack_as<Alice3Tracks>();
      const auto posParticle = posTrack.template mcParticle_as<aod::McParticles>();
      o2::track::TrackParCov positive = getTrackParCov(posTrack);

      const auto negTrack = v0.template negTrack_as<Alice3Tracks>();
      const auto negParticle = negTrack.template mcParticle_as<aod::McParticles>();
      o2::track::TrackParCov negative = getTrackParCov(negTrack);

      const TrueTrackInfo posTrue = getTrueTrackInfo(posParticle);
      const TrueTrackInfo negTrue = getTrueTrackInfo(negParticle);

      tofPidV0.reset();
      tofPidV0.setTrack(TrackType::Positive, positive, posTrue.productionTime, posTrue.mass, posTrue.track, posTrue.decayRadius);
      tofPidV0.setTrack(TrackType::Negative, negative, negTrue.productionTime, negTrue.mass, negTrue.track, negTrue.decayRadius);
      tofPidV0.setTrack(TrackType::V0, trackParCovV0); // no track time

      V0TofResults straTofResultsK0S{}, straTofResultsLambda{}, straTofResultsAntiLambda{};
      straTofResultsK0S = tofPidV0.findNSigmas<CandidateType::K0S>(vtx, v0SV);
      straTofResultsLambda = tofPidV0.findNSigmas<CandidateType::Lambda>(vtx, v0SV);
      straTofResultsAntiLambda = tofPidV0.findNSigmas<CandidateType::AntiLambda>(vtx, v0SV);

      const int v0MotherPdg = getV0MotherPdg(posParticle, negParticle);
      const std::array<int, daughter::NDaughters> v0DaughterPdgs{posParticle.pdgCode(), negParticle.pdgCode(), 0};
      const float v0Pt = v0.pt();
      if (produce.histosK0S) {
        fillSpeciesHistos<species::K0S, false>(straTofResultsK0S, v0Pt, v0MotherPdg, v0DaughterPdgs);
      }
      if (produce.histosLambda) {
        fillSpeciesHistos<species::Lambda, false>(straTofResultsLambda, v0Pt, v0MotherPdg, v0DaughterPdgs);
      }
      if (produce.histosAntiLambda) {
        fillSpeciesHistos<species::AntiLambda, false>(straTofResultsAntiLambda, v0Pt, v0MotherPdg, v0DaughterPdgs);
      }

      if (produce.tableInnerNSigmaK0S) {
        tableA3K0SInnerTofPid(
          nSigmaForTable(straTofResultsK0S.pos, layer::Inner),
          nSigmaForTable(straTofResultsK0S.neg, layer::Inner));
      }
      if (produce.tableOuterNSigmaK0S) {
        tableA3K0SOuterTofPid(
          nSigmaForTable(straTofResultsK0S.pos, layer::Outer),
          nSigmaForTable(straTofResultsK0S.neg, layer::Outer));
      }
      if (produce.tableInnerNSigmaLambda) {
        tableA3LambdaInnerTofPid(
          nSigmaForTable(straTofResultsLambda.pos, layer::Inner),
          nSigmaForTable(straTofResultsAntiLambda.pos, layer::Inner),
          nSigmaForTable(straTofResultsAntiLambda.neg, layer::Inner),
          nSigmaForTable(straTofResultsLambda.neg, layer::Inner));
      }
      if (produce.tableOuterNSigmaLambda) {
        tableA3LambdaOuterTofPid(
          nSigmaForTable(straTofResultsLambda.pos, layer::Outer),
          nSigmaForTable(straTofResultsAntiLambda.pos, layer::Outer),
          nSigmaForTable(straTofResultsAntiLambda.neg, layer::Outer),
          nSigmaForTable(straTofResultsLambda.neg, layer::Outer));
      }
      if (produce.tableInnerExpectedTimesK0S) {
        tableA3K0SExpectedInnerTimes(
          straTofResultsK0S.pos.expectedTimeInner,
          straTofResultsK0S.neg.expectedTimeInner,
          straTofResultsK0S.pos.measuredTimeInner,
          straTofResultsK0S.neg.measuredTimeInner);
      }
      if (produce.tableOuterExpectedTimesK0S) {
        tableA3K0SExpectedOuterTimes(
          straTofResultsK0S.pos.expectedTimeOuter,
          straTofResultsK0S.neg.expectedTimeOuter,
          straTofResultsK0S.pos.measuredTimeOuter,
          straTofResultsK0S.neg.measuredTimeOuter);
      }
      if (produce.tableInnerExpectedTimesLambda) {
        tableA3LambdaExpectedInnerTimes(
          straTofResultsLambda.pos.expectedTimeInner,
          straTofResultsAntiLambda.pos.expectedTimeInner,
          straTofResultsAntiLambda.neg.expectedTimeInner,
          straTofResultsLambda.neg.expectedTimeInner,
          straTofResultsLambda.pos.measuredTimeInner,
          straTofResultsAntiLambda.pos.measuredTimeInner,
          straTofResultsAntiLambda.neg.measuredTimeInner,
          straTofResultsLambda.neg.measuredTimeInner);
      }
      if (produce.tableOuterExpectedTimesLambda) {
        tableA3LambdaExpectedOuterTimes(
          straTofResultsLambda.pos.expectedTimeOuter,
          straTofResultsAntiLambda.pos.expectedTimeOuter,
          straTofResultsAntiLambda.neg.expectedTimeOuter,
          straTofResultsLambda.neg.expectedTimeOuter,
          straTofResultsLambda.pos.measuredTimeOuter,
          straTofResultsAntiLambda.pos.measuredTimeOuter,
          straTofResultsAntiLambda.neg.measuredTimeOuter,
          straTofResultsLambda.neg.measuredTimeOuter);
      }
    }
  }

  void processCascades(Alice3Collision const& collision, FullCascadeCandidates const& cascadeCandidates, Alice3Tracks const&, aod::McParticles const&, aod::McCollisions const&)
  {
    const std::array<float, 3> vtx = {collision.posX(), collision.posY(), collision.posZ()};
    for (const auto& casc : cascadeCandidates) {
      const std::array<float, 3> cascSV = {casc.x(), casc.y(), casc.z()};
      const std::array<float, 3> cascP = {casc.px(), casc.py(), casc.pz()};
      const int chargeCascade = (casc.sign() > 0) ? 1 : -1;
      o2::track::TrackParCov trackParCovCasc(cascSV, cascP, ParentTrackCovMatrix, chargeCascade);

      const std::array<float, 3> v0SV = {casc.xlambda(), casc.ylambda(), casc.zlambda()};
      const std::array<float, 3> v0P = {casc.pxpos() + casc.pxneg(), casc.pypos() + casc.pyneg(), casc.pzpos() + casc.pzneg()};
      o2::track::TrackParCov trackParCovV0(v0SV, v0P, ParentTrackCovMatrix, ChargeV0);

      const auto bachTrack = casc.template bachelor_as<Alice3Tracks>();
      const auto bachParticle = bachTrack.template mcParticle_as<aod::McParticles>();
      o2::track::TrackParCov bachelor = getTrackParCov(bachTrack);

      const auto posTrack = casc.template posTrack_as<Alice3Tracks>();
      const auto posParticle = posTrack.template mcParticle_as<aod::McParticles>();
      o2::track::TrackParCov positive = getTrackParCov(posTrack);

      const auto negTrack = casc.template negTrack_as<Alice3Tracks>();
      const auto negParticle = negTrack.template mcParticle_as<aod::McParticles>();
      o2::track::TrackParCov negative = getTrackParCov(negTrack);

      const TrueTrackInfo posTrue = getTrueTrackInfo(posParticle);
      const TrueTrackInfo negTrue = getTrueTrackInfo(negParticle);
      const TrueTrackInfo bachTrue = getTrueTrackInfo(bachParticle);

      tofPidCasc.reset();
      tofPidCasc.setTrack(TrackType::Positive, positive, posTrue.productionTime, posTrue.mass, posTrue.track, posTrue.decayRadius);
      tofPidCasc.setTrack(TrackType::Negative, negative, negTrue.productionTime, negTrue.mass, negTrue.track, negTrue.decayRadius);
      tofPidCasc.setTrack(TrackType::Bachelor, bachelor, bachTrue.productionTime, bachTrue.mass, bachTrue.track, bachTrue.decayRadius);
      tofPidCasc.setTrack(TrackType::V0, trackParCovV0);        // no track time
      tofPidCasc.setTrack(TrackType::Cascade, trackParCovCasc); // no track time

      CascTofResults straTofResultsXi{}, straTofResultsAntiXi{}, straTofResultsOmega{}, straTofResultsAntiOmega{};
      straTofResultsXi = tofPidCasc.findNSigmas<CandidateType::Xi>(vtx, cascSV, v0SV);
      straTofResultsAntiXi = tofPidCasc.findNSigmas<CandidateType::AntiXi>(vtx, cascSV, v0SV);
      straTofResultsOmega = tofPidCasc.findNSigmas<CandidateType::Omega>(vtx, cascSV, v0SV);
      straTofResultsAntiOmega = tofPidCasc.findNSigmas<CandidateType::AntiOmega>(vtx, cascSV, v0SV);

      const int cascMotherPdg = getCascadeMotherPdg(posParticle, negParticle, bachParticle);
      const std::array<int, daughter::NDaughters> cascDaughterPdgs{posParticle.pdgCode(), negParticle.pdgCode(), bachParticle.pdgCode()};
      const float cascPt = std::hypot(cascP[0], cascP[1]);
      if (produce.histosXi) {
        fillSpeciesHistos<species::Xi, true>(straTofResultsXi, cascPt, cascMotherPdg, cascDaughterPdgs);
      }
      if (produce.histosAntiXi) {
        fillSpeciesHistos<species::AntiXi, true>(straTofResultsAntiXi, cascPt, cascMotherPdg, cascDaughterPdgs);
      }
      if (produce.histosOmega) {
        fillSpeciesHistos<species::Omega, true>(straTofResultsOmega, cascPt, cascMotherPdg, cascDaughterPdgs);
      }
      if (produce.histosAntiOmega) {
        fillSpeciesHistos<species::AntiOmega, true>(straTofResultsAntiOmega, cascPt, cascMotherPdg, cascDaughterPdgs);
      }

      if (produce.tableInnerNSigmaXi) {
        tableA3XiInnerTofPid(
          nSigmaForTable(straTofResultsXi.bach, layer::Inner),
          nSigmaForTable(straTofResultsXi.pos, layer::Inner),
          nSigmaForTable(straTofResultsAntiXi.pos, layer::Inner),
          nSigmaForTable(straTofResultsAntiXi.neg, layer::Inner),
          nSigmaForTable(straTofResultsXi.neg, layer::Inner));
      }
      if (produce.tableOuterNSigmaXi) {
        tableA3XiOuterTofPid(
          nSigmaForTable(straTofResultsXi.bach, layer::Outer),
          nSigmaForTable(straTofResultsXi.pos, layer::Outer),
          nSigmaForTable(straTofResultsAntiXi.pos, layer::Outer),
          nSigmaForTable(straTofResultsAntiXi.neg, layer::Outer),
          nSigmaForTable(straTofResultsXi.neg, layer::Outer));
      }
      if (produce.tableInnerNSigmaOmega) {
        tableA3OmegaInnerTofPid(
          nSigmaForTable(straTofResultsOmega.bach, layer::Inner),
          nSigmaForTable(straTofResultsOmega.pos, layer::Inner),
          nSigmaForTable(straTofResultsAntiOmega.pos, layer::Inner),
          nSigmaForTable(straTofResultsAntiOmega.neg, layer::Inner),
          nSigmaForTable(straTofResultsOmega.neg, layer::Inner));
      }
      if (produce.tableOuterNSigmaOmega) {
        tableA3OmegaOuterTofPid(
          nSigmaForTable(straTofResultsOmega.bach, layer::Outer),
          nSigmaForTable(straTofResultsOmega.pos, layer::Outer),
          nSigmaForTable(straTofResultsAntiOmega.pos, layer::Outer),
          nSigmaForTable(straTofResultsAntiOmega.neg, layer::Outer),
          nSigmaForTable(straTofResultsOmega.neg, layer::Outer));
      }

      if (produce.tableInnerExpectedTimesXi) {
        tableA3XiExpectedInnerTimes(
          straTofResultsXi.bach.expectedTimeInner,
          straTofResultsXi.pos.expectedTimeInner,
          straTofResultsAntiXi.pos.expectedTimeInner,
          straTofResultsAntiXi.neg.expectedTimeInner,
          straTofResultsXi.neg.expectedTimeInner,
          straTofResultsXi.bach.measuredTimeInner,
          straTofResultsXi.pos.measuredTimeInner,
          straTofResultsAntiXi.pos.measuredTimeInner,
          straTofResultsAntiXi.neg.measuredTimeInner,
          straTofResultsXi.neg.measuredTimeInner);
      }
      if (produce.tableOuterExpectedTimesXi) {
        tableA3XiExpectedOuterTimes(
          straTofResultsXi.bach.expectedTimeOuter,
          straTofResultsXi.pos.expectedTimeOuter,
          straTofResultsAntiXi.pos.expectedTimeOuter,
          straTofResultsAntiXi.neg.expectedTimeOuter,
          straTofResultsXi.neg.expectedTimeOuter,
          straTofResultsXi.bach.measuredTimeOuter,
          straTofResultsXi.pos.measuredTimeOuter,
          straTofResultsAntiXi.pos.measuredTimeOuter,
          straTofResultsAntiXi.neg.measuredTimeOuter,
          straTofResultsXi.neg.measuredTimeOuter);
      }
      if (produce.tableInnerExpectedTimesOmega) {
        tableA3OmegaExpectedInnerTimes(
          straTofResultsOmega.bach.expectedTimeInner,
          straTofResultsOmega.pos.expectedTimeInner,
          straTofResultsAntiOmega.pos.expectedTimeInner,
          straTofResultsAntiOmega.neg.expectedTimeInner,
          straTofResultsOmega.neg.expectedTimeInner,
          straTofResultsOmega.bach.measuredTimeInner,
          straTofResultsOmega.pos.measuredTimeInner,
          straTofResultsAntiOmega.pos.measuredTimeInner,
          straTofResultsAntiOmega.neg.measuredTimeInner,
          straTofResultsOmega.neg.measuredTimeInner);
      }
      if (produce.tableOuterExpectedTimesOmega) {
        tableA3OmegaExpectedOuterTimes(
          straTofResultsOmega.bach.expectedTimeOuter,
          straTofResultsOmega.pos.expectedTimeOuter,
          straTofResultsAntiOmega.pos.expectedTimeOuter,
          straTofResultsAntiOmega.neg.expectedTimeOuter,
          straTofResultsOmega.neg.expectedTimeOuter,
          straTofResultsOmega.bach.measuredTimeOuter,
          straTofResultsOmega.pos.measuredTimeOuter,
          straTofResultsAntiOmega.pos.measuredTimeOuter,
          straTofResultsAntiOmega.neg.measuredTimeOuter,
          straTofResultsOmega.neg.measuredTimeOuter);
      }
    }
  }

  PROCESS_SWITCH(Alice3StrangenessTofPid, processV0s, "", true);
  PROCESS_SWITCH(Alice3StrangenessTofPid, processCascades, "", true);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<Alice3StrangenessTofPid>(cfgc)};
}
