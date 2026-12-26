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
/// \brief Species-dependent invariant mass shift study
/// \author sourav kundu
/// \since 25/12/2026

#include "PWGDQ/DataModel/ReducedInfoTables.h"
#include "PWGHF/DataModel/CandidateReconstructionTables.h"
#include "PWGHF/DataModel/CandidateSelectionTables.h"
#include "PWGLF/DataModel/LFStrangenessTables.h"

#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CommonConstants/PhysicsConstants.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::constants::physics;

namespace
{
using Momentum = std::array<double, 3>;

constexpr double PhiReferenceMass = 1.01946;
constexpr double K0ShortReferenceMass = 0.497611;
constexpr double LambdaReferenceMass = 1.115683;
constexpr double XiReferenceMass = 1.32171;
constexpr double OmegaReferenceMass = 1.67245;
constexpr double D0ReferenceMass = 1.86484;
constexpr double JpsiReferenceMass = 3.0969;
constexpr double ElectronMass = 0.00051099895;
constexpr double MinDenominator = 1.e-12;

enum class Species { Phi,
                     K0Short,
                     Lambda,
                     Xi,
                     Omega,
                     D0,
                     Jpsi };

struct Kinematics {
  double mass = 0.;
  double sensitivity = 0.;
  double pt = 0.;
  double rapidity = 0.;
  bool valid = false;
};

double norm2(const Momentum& p)
{
  return p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
}

double restMomentum(double mass, double m1, double m2)
{
  const double sum = m1 + m2;
  const double diff = m1 - m2;
  return std::sqrt(std::max(0., (mass * mass - sum * sum) * (mass * mass - diff * diff))) / (2. * mass);
}

// S = (E * sum_i(p_i^2/E_i) - |P|^2)/M
//   = M - E/M * sum_i(m_i^2/E_i).
// The optional reference evaluation prevents the mass on the x axis from
// being used directly as the mass in S. It preserves parent momentum and
// helicity angle, and does not modify the measured mass or momentum.
Kinematics twoBodyKinematics(const Momentum& p1, const Momentum& p2, double m1, double m2,
                             double referenceMass, bool useReferenceMass)
{
  const Momentum total{p1[0] + p2[0], p1[1] + p2[1], p1[2] + p2[2]};
  const double e1 = std::sqrt(norm2(p1) + m1 * m1);
  const double e2 = std::sqrt(norm2(p2) + m2 * m2);
  const double energy = e1 + e2;
  const double pSquared = norm2(total);
  const double massSquared = energy * energy - pSquared;
  if (!(massSquared > 0.) || !(e1 > 0.) || !(e2 > 0.)) {
    return {};
  }

  const double mass = std::sqrt(massSquared);
  const double pt = std::hypot(total[0], total[1]);
  const double rapidity = std::asinh(total[2] / std::hypot(mass, pt));
  double sensitivity = mass - energy / mass * (m1 * m1 / e1 + m2 * m2 / e2);

  if (useReferenceMass) {
    if (!(referenceMass > m1 + m2)) {
      return {};
    }
    const double p = std::sqrt(pSquared);
    const double beta = p / energy;
    const double e1Star = (massSquared + m1 * m1 - m2 * m2) / (2. * mass);
    const double denominator = beta * restMomentum(mass, m1, m2);
    const double cosTheta = denominator > MinDenominator
                              ? std::clamp((e1 * mass / energy - e1Star) / denominator, -1., 1.)
                              : 0.;
    const double refSquared = referenceMass * referenceMass;
    const double betaRef = p / std::sqrt(pSquared + refSquared);
    const double qRef = restMomentum(referenceMass, m1, m2);
    const double e1Ref = (refSquared + m1 * m1 - m2 * m2) / (2. * referenceMass);
    const double e2Ref = referenceMass - e1Ref;
    const double z1 = (e1Ref + betaRef * qRef * cosTheta) / referenceMass;
    const double z2 = (e2Ref - betaRef * qRef * cosTheta) / referenceMass;
    if (!(z1 > 0.) || !(z2 > 0.)) {
      return {};
    }
    sensitivity = referenceMass - (m1 * m1 / z1 + m2 * m2 / z2) / referenceMass;
  }

  if (!std::isfinite(mass) || !std::isfinite(sensitivity) || !std::isfinite(pt) || !std::isfinite(rapidity)) {
    return {};
  }
  return {.mass = mass, .sensitivity = std::max(0., sensitivity), .pt = pt, .rapidity = rapidity, .valid = true};
}

template <typename T>
Momentum momentum(const T& track)
{
  return {track.px(), track.py(), track.pz()};
}
} // namespace

struct MassShiftSpeciesDep {
  using Collisions = soa::Join<aod::Collisions, aod::EvSels>;
  using PhiTracks = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection,
                              aod::pidTPCFullKa, aod::pidTOFFullKa>;
  using StrangenessTracks = soa::Join<aod::Tracks, aod::TracksExtra, aod::pidTPCFullPi,
                                      aod::pidTPCFullKa, aod::pidTPCFullPr>;
  using D0Candidates = soa::Join<aod::HfCand2Prong, aod::HfSelD0>;
  using Dielectrons = soa::Join<aod::Dielectrons, aod::DielectronsExtra>;

  Configurable<bool> cfgRequireSel8{"cfgRequireSel8", true, "Require sel8 for full AOD collisions"};
  Configurable<float> cfgVertexZMax{"cfgVertexZMax", 10.f, "Maximum absolute collision z (cm)"};
  Configurable<float> cfgYMax{"cfgYMax", 0.8f, "Maximum absolute candidate rapidity"};
  Configurable<bool> cfgUseReferenceMassForS{"cfgUseReferenceMassForS", true, "Evaluate S at reference mass; false uses measured invariant mass"};
  ConfigurableAxis axisS{"axisS", {700, 0., 3.5}, "Sensitivity (GeV/c^2)"};
  ConfigurableAxis axisPt{"axisPt", {VARIABLE_WIDTH, 0., 0.5, 1., 1.5, 2., 2.5, 3., 4., 5., 6., 7., 8., 9., 10., 12., 15., 20., 25., 30., 40., 50.}, "Candidate transverse momentum (GeV/c)"};

  Configurable<float> cfgTrackEtaMax{"cfgTrackEtaMax", 0.8f, "Maximum absolute daughter track eta"};
  Configurable<float> cfgPhiMinTrackPt{"cfgPhiMinTrackPt", 0.15f, "Minimum kaon transverse momentum (GeV/c)"};
  Configurable<float> cfgPhiDcaMax{"cfgPhiDcaMax", 0.1f, "Maximum absolute kaon DCAxy and DCAz (cm)"};
  Configurable<int> cfgPhiMinTpcClusters{"cfgPhiMinTpcClusters", 70, "Minimum kaon TPC found clusters"};
  Configurable<bool> cfgPhiRequireGlobal{"cfgPhiRequireGlobal", true, "Require global kaon track"};
  Configurable<bool> cfgPhiRequirePVContributor{"cfgPhiRequirePVContributor", true, "Require kaon PV contributor"};
  Configurable<float> cfgPhiTpcNSigma{"cfgPhiTpcNSigma", 2.5f, "TPC-only kaon n sigma upper limit"};
  Configurable<float> cfgPhiCombinedNSigma{"cfgPhiCombinedNSigma", 2.5f, "Combined TPC-TOF kaon n sigma radius"};

  Configurable<int> cfgStrangenessMinTpcRows{"cfgStrangenessMinTpcRows", 70, "Minimum V0/cascade daughter TPC crossed rows"};
  Configurable<float> cfgStrangenessPidNSigma{"cfgStrangenessPidNSigma", 3.f, "Maximum absolute TPC n sigma for V0/cascade daughters"};
  Configurable<float> cfgV0RadiusMin{"cfgV0RadiusMin", 0.5f, "Minimum V0 decay radius (cm)"};
  Configurable<float> cfgV0CosPaMin{"cfgV0CosPaMin", 0.995f, "Minimum primary V0 pointing angle cosine"};
  Configurable<float> cfgV0DcaDaughtersMax{"cfgV0DcaDaughtersMax", 1.f, "Maximum V0 daughter DCA (cm)"};
  Configurable<float> cfgV0DcaToPvMin{"cfgV0DcaToPvMin", 0.05f, "Minimum absolute V0 daughter DCA to PV (cm)"};
  Configurable<float> cfgCascRadiusMin{"cfgCascRadiusMin", 0.5f, "Minimum cascade decay radius (cm)"};
  Configurable<float> cfgCascCosPaMin{"cfgCascCosPaMin", 0.995f, "Minimum cascade pointing angle cosine"};
  Configurable<float> cfgCascV0CosPaMin{"cfgCascV0CosPaMin", 0.97f, "Minimum cascade V0 pointing angle cosine"};
  Configurable<float> cfgCascDcaDaughtersMax{"cfgCascDcaDaughtersMax", 1.f, "Maximum cascade daughter DCA (cm)"};
  Configurable<float> cfgCascV0DcaToPvMin{"cfgCascV0DcaToPvMin", 0.05f, "Minimum V0 DCA to PV (cm) in cascade"};
  Configurable<float> cfgCascBachDcaToPvMin{"cfgCascBachDcaToPvMin", 0.03f, "Minimum bachelor DCA to PV (cm)"};
  Configurable<float> cfgLambdaMassWindow{"cfgLambdaMassWindow", 0.006f, "Maximum Lambda mass difference inside cascade (GeV/c^2)"};
  Configurable<float> cfgOmegaXiRejection{"cfgOmegaXiRejection", 0.008f, "Reject Omega candidates within this Xi mass window (GeV/c^2); zero disables"};

  Configurable<int> cfgD0SelectionMin{"cfgD0SelectionMin", 1, "Minimum upstream HfSelD0 selection status"};

  HistogramRegistry registry{"registry", {}, OutputObjHandlingPolicy::AnalysisObject};

  void init(InitContext const&)
  {
    const AxisSpec sensitivityAxis{axisS, "#it{S} (GeV/#it{c}^{2})"};
    const AxisSpec ptAxis{axisPt, "#it{p}_{T} (GeV/#it{c})"};
    registry.add("hMassVsSVsPt_Phi", "K^{+}K^{-}", HistType::kTHnSparseF, {{500, 0.98, 1.105, "#it{M}_{KK} (GeV/#it{c}^{2})"}, sensitivityAxis, ptAxis});
    registry.add("hMassVsSVsPt_K0Short", "K^{0}_{S}", HistType::kTHnSparseF, {{400, 0.40, 0.60, "#it{M}_{#pi#pi} (GeV/#it{c}^{2})"}, sensitivityAxis, ptAxis});
    registry.add("hMassVsSVsPt_Lambda", "#Lambda and #bar{#Lambda}", HistType::kTHnSparseF, {{400, 1.075, 1.155, "#it{M}_{p#pi} (GeV/#it{c}^{2})"}, sensitivityAxis, ptAxis});
    registry.add("hMassVsSVsPt_Xi", "#Xi^{-} and #bar{#Xi}^{+}", HistType::kTHnSparseF, {{500, 1.27, 1.37, "#it{M}_{#Lambda#pi} (GeV/#it{c}^{2})"}, sensitivityAxis, ptAxis});
    registry.add("hMassVsSVsPt_Omega", "#Omega^{-} and #bar{#Omega}^{+}", HistType::kTHnSparseF, {{500, 1.62, 1.72, "#it{M}_{#Lambda K} (GeV/#it{c}^{2})"}, sensitivityAxis, ptAxis});
    registry.add("hMassVsSVsPt_D0", "D^{0} and #bar{D}^{0}", HistType::kTHnSparseF, {{350, 1.70, 2.05, "#it{M}_{K#pi} (GeV/#it{c}^{2})"}, sensitivityAxis, ptAxis});
    registry.add("hMassVsSVsPt_Jpsi", "J/#psi", HistType::kTHnSparseF, {{600, 2.0, 3.5, "#it{M}_{ee} (GeV/#it{c}^{2})"}, sensitivityAxis, ptAxis});
  }

  bool acceptCollision(const Collisions::iterator& collision) const
  {
    return (!cfgRequireSel8.value || collision.sel8()) && std::abs(collision.posZ()) < cfgVertexZMax.value;
  }

  // Use the same reconstructed daughter momenta for the mass, S and parent pT.
  // In reference mode only S is evaluated on the nominal mass hypothesis.
  void fillCandidate(Species species, const Momentum& p1, const Momentum& p2,
                     double m1, double m2, double referenceMass)
  {
    const auto result = twoBodyKinematics(p1, p2, m1, m2, referenceMass, cfgUseReferenceMassForS.value);
    if (!result.valid || std::abs(result.rapidity) >= cfgYMax.value) {
      return;
    }
    switch (species) {
      case Species::Phi:
        registry.fill(HIST("hMassVsSVsPt_Phi"), result.mass, result.sensitivity, result.pt);
        break;
      case Species::K0Short:
        registry.fill(HIST("hMassVsSVsPt_K0Short"), result.mass, result.sensitivity, result.pt);
        break;
      case Species::Lambda:
        registry.fill(HIST("hMassVsSVsPt_Lambda"), result.mass, result.sensitivity, result.pt);
        break;
      case Species::Xi:
        registry.fill(HIST("hMassVsSVsPt_Xi"), result.mass, result.sensitivity, result.pt);
        break;
      case Species::Omega:
        registry.fill(HIST("hMassVsSVsPt_Omega"), result.mass, result.sensitivity, result.pt);
        break;
      case Species::D0:
        registry.fill(HIST("hMassVsSVsPt_D0"), result.mass, result.sensitivity, result.pt);
        break;
      case Species::Jpsi:
        registry.fill(HIST("hMassVsSVsPt_Jpsi"), result.mass, result.sensitivity, result.pt);
        break;
    }
  }

  bool acceptPhiTrack(const PhiTracks::iterator& track) const
  {
    if ((cfgPhiRequireGlobal.value && !track.isGlobalTrack()) ||
        (cfgPhiRequirePVContributor.value && !track.isPVContributor()) ||
        track.pt() < cfgPhiMinTrackPt.value || std::abs(track.eta()) >= cfgTrackEtaMax.value ||
        std::abs(track.dcaXY()) >= cfgPhiDcaMax.value || std::abs(track.dcaZ()) >= cfgPhiDcaMax.value ||
        track.tpcNClsFound() < cfgPhiMinTpcClusters.value) {
      return false;
    }
    // Kaon PID strategy 2003, as in the single-phi calibration task.
    const float tpc = track.tpcNSigmaKa();
    if (!track.hasTOF()) {
      return track.pt() < 0.5f ? std::abs(tpc) < cfgPhiTpcNSigma.value : tpc > -2.f && tpc < cfgPhiTpcNSigma.value;
    }
    const float tof = track.tofNSigmaKa();
    if (tpc * tpc + tof * tof >= cfgPhiCombinedNSigma.value * cfgPhiCombinedNSigma.value) {
      return false;
    }
    const float pt = track.pt();
    if (pt < 2.f) {
      return true;
    }
    if (pt < 2.5f) {
      return tpc < 1.29f * tof + 3.34f;
    }
    if (pt < 3.f) {
      return tpc < 0.94f * tof + 2.45f;
    }
    if (pt < 4.f) {
      return tpc < 0.62f * tof + 1.55f;
    }
    if (pt < 5.f) {
      return tpc < 0.32f * tof + 1.45f;
    }
    if (pt < 7.f) {
      return tpc < 0.22f * tof + 1.35f;
    }
    return tpc < 0.10f * tof + 1.25f;
  }

  bool acceptStrangenessTrack(const StrangenessTracks::iterator& track) const
  {
    return std::abs(track.eta()) < cfgTrackEtaMax.value &&
           track.tpcNClsCrossedRows() >= cfgStrangenessMinTpcRows.value;
  }

  void processPhi(Collisions::iterator const& collision, PhiTracks const& tracks)
  {
    if (!acceptCollision(collision)) {
      return;
    }
    std::vector<Momentum> positive;
    std::vector<Momentum> negative;
    for (const auto& track : tracks) {
      if (!acceptPhiTrack(track)) {
        continue;
      }
      if (track.sign() > 0) {
        positive.push_back(momentum(track));
      } else if (track.sign() < 0) {
        negative.push_back(momentum(track));
      }
    }
    for (const auto& pos : positive) {
      for (const auto& neg : negative) {
        fillCandidate(Species::Phi, pos, neg, MassKaonCharged, MassKaonCharged, PhiReferenceMass);
      }
    }
  }
  PROCESS_SWITCH(MassShiftSpeciesDep, processPhi, "Process phi to charged kaons", true);

  void processV0(Collisions::iterator const& collision, aod::V0Datas const& v0s, StrangenessTracks const&)
  {
    if (!acceptCollision(collision)) {
      return;
    }
    for (const auto& v0 : v0s) {
      if (v0.mK0Short() <= 0.f || v0.v0radius() < cfgV0RadiusMin.value ||
          v0.v0cosPA() < cfgV0CosPaMin.value || v0.dcaV0daughters() > cfgV0DcaDaughtersMax.value ||
          std::abs(v0.dcapostopv()) < cfgV0DcaToPvMin.value ||
          std::abs(v0.dcanegtopv()) < cfgV0DcaToPvMin.value) {
        continue;
      }
      const auto posTrack = v0.posTrack_as<StrangenessTracks>();
      const auto negTrack = v0.negTrack_as<StrangenessTracks>();
      if (!acceptStrangenessTrack(posTrack) || !acceptStrangenessTrack(negTrack)) {
        continue;
      }
      const Momentum pos{v0.pxpos(), v0.pypos(), v0.pzpos()};
      const Momentum neg{v0.pxneg(), v0.pyneg(), v0.pzneg()};
      const bool posPi = std::abs(posTrack.tpcNSigmaPi()) < cfgStrangenessPidNSigma.value;
      const bool negPi = std::abs(negTrack.tpcNSigmaPi()) < cfgStrangenessPidNSigma.value;
      const bool posPr = std::abs(posTrack.tpcNSigmaPr()) < cfgStrangenessPidNSigma.value;
      const bool negPr = std::abs(negTrack.tpcNSigmaPr()) < cfgStrangenessPidNSigma.value;
      if (posPi && negPi) {
        fillCandidate(Species::K0Short, pos, neg, MassPionCharged, MassPionCharged, K0ShortReferenceMass);
      }
      if (posPr && negPi) {
        fillCandidate(Species::Lambda, pos, neg, MassProton, MassPionCharged, LambdaReferenceMass);
      }
      if (posPi && negPr) {
        fillCandidate(Species::Lambda, pos, neg, MassPionCharged, MassProton, LambdaReferenceMass);
      }
    }
  }
  PROCESS_SWITCH(MassShiftSpeciesDep, processV0, "Process K0S, Lambda and anti-Lambda", true);

  void processCascade(Collisions::iterator const& collision, aod::CascDatas const& cascades, StrangenessTracks const&)
  {
    if (!acceptCollision(collision)) {
      return;
    }
    for (const auto& casc : cascades) {
      if (casc.sign() == 0 || casc.cascradius() < cfgCascRadiusMin.value ||
          casc.v0radius() < cfgV0RadiusMin.value ||
          casc.casccosPA(collision.posX(), collision.posY(), collision.posZ()) < cfgCascCosPaMin.value ||
          casc.v0cosPA(collision.posX(), collision.posY(), collision.posZ()) < cfgCascV0CosPaMin.value ||
          casc.dcaV0daughters() > cfgV0DcaDaughtersMax.value ||
          casc.dcacascdaughters() > cfgCascDcaDaughtersMax.value ||
          std::abs(casc.dcapostopv()) < cfgV0DcaToPvMin.value ||
          std::abs(casc.dcanegtopv()) < cfgV0DcaToPvMin.value ||
          std::abs(casc.dcabachtopv()) < cfgCascBachDcaToPvMin.value ||
          std::abs(casc.dcav0topv(collision.posX(), collision.posY(), collision.posZ())) < cfgCascV0DcaToPvMin.value ||
          std::abs(casc.mLambda() - MassLambda0) >= cfgLambdaMassWindow.value) {
        continue;
      }
      const auto posTrack = casc.posTrack_as<StrangenessTracks>();
      const auto negTrack = casc.negTrack_as<StrangenessTracks>();
      const auto bachelor = casc.bachelor_as<StrangenessTracks>();
      if (!acceptStrangenessTrack(posTrack) || !acceptStrangenessTrack(negTrack) || !acceptStrangenessTrack(bachelor)) {
        continue;
      }
      const bool isNegative = casc.sign() < 0;
      const float protonNSigma = isNegative ? posTrack.tpcNSigmaPr() : negTrack.tpcNSigmaPr();
      const float pionNSigma = isNegative ? negTrack.tpcNSigmaPi() : posTrack.tpcNSigmaPi();
      if (std::abs(protonNSigma) >= cfgStrangenessPidNSigma.value ||
          std::abs(pionNSigma) >= cfgStrangenessPidNSigma.value) {
        continue;
      }

      // Match the usual cascade mass hypothesis: Lambda with fixed mass
      // and bachelor pion/kaon, at the cascade decay vertex.
      const Momentum lambda{casc.pxlambda(), casc.pylambda(), casc.pzlambda()};
      const Momentum bach{casc.pxbach(), casc.pybach(), casc.pzbach()};
      if (std::abs(bachelor.tpcNSigmaPi()) < cfgStrangenessPidNSigma.value) {
        fillCandidate(Species::Xi, lambda, bach, MassLambda0, MassPionCharged, XiReferenceMass);
      }
      if (std::abs(bachelor.tpcNSigmaKa()) < cfgStrangenessPidNSigma.value &&
          std::abs(casc.mXi() - MassXiMinus) >= cfgOmegaXiRejection.value) {
        fillCandidate(Species::Omega, lambda, bach, MassLambda0, MassKaonCharged, OmegaReferenceMass);
      }
    }
  }
  PROCESS_SWITCH(MassShiftSpeciesDep, processCascade, "Process Xi, Omega and charge conjugates", true);

  void processD0(Collisions::iterator const& collision, D0Candidates const& candidates)
  {
    if (!acceptCollision(collision)) {
      return;
    }
    for (const auto& candidate : candidates) {
      const Momentum p0{candidate.pxProng0(), candidate.pyProng0(), candidate.pzProng0()};
      const Momentum p1{candidate.pxProng1(), candidate.pyProng1(), candidate.pzProng1()};
      if (candidate.isSelD0() >= cfgD0SelectionMin.value) {
        fillCandidate(Species::D0, p0, p1, MassPionCharged, MassKaonCharged, D0ReferenceMass);
      }
      if (candidate.isSelD0bar() >= cfgD0SelectionMin.value) {
        fillCandidate(Species::D0, p0, p1, MassKaonCharged, MassPionCharged, D0ReferenceMass);
      }
    }
  }
  PROCESS_SWITCH(MassShiftSpeciesDep, processD0, "Process upstream selected D0 to K pi and charge conjugate", true);

  void processJpsi(Dielectrons const& pairs, aod::ReducedTracks const&)
  {
    // The DQ table reader must produce both Dielectrons and DielectronsExtra
    // from selected electrons. The DQ event and electron cuts are upstream.
    for (const auto& pair : pairs) {
      if (pair.sign() != 0 || pair.index0Id() < 0 || pair.index1Id() < 0 || pair.index0Id() == pair.index1Id()) {
        continue;
      }
      const auto electron0 = pair.index0_as<aod::ReducedTracks>();
      const auto electron1 = pair.index1_as<aod::ReducedTracks>();
      if (electron0.sign() * electron1.sign() >= 0 ||
          std::abs(electron0.eta()) >= cfgTrackEtaMax.value ||
          std::abs(electron1.eta()) >= cfgTrackEtaMax.value) {
        continue;
      }
      fillCandidate(Species::Jpsi, momentum(electron0), momentum(electron1), ElectronMass, ElectronMass, JpsiReferenceMass);
    }
  }
  PROCESS_SWITCH(MassShiftSpeciesDep, processJpsi, "Process DQ unlike-sign dielectrons", true);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<MassShiftSpeciesDep>(cfgc, TaskName{"massshiftspeciesdep"})};
}
