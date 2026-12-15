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

// \brief PID analysis task using HMPID data
// \authors rocco.liotino@cern.ch

#include "tableHMPID.h"

#include <CommonConstants/PhysicsConstants.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <TMath.h>
#include <TRandom.h>

#include <array>
#include <cmath>

using namespace o2;
using namespace o2::framework;

double expectedSignal(double mass, float mom, double nMean)
{
  // expected theoretical values
  double chAngleTh = -999.;

  double cosChAngleTh = (std::hypot(mass, mom)) / (nMean * mom);
  if (cosChAngleTh > 1) {
    return chAngleTh;
  }

  chAngleTh = std::acos(cosChAngleTh);

  return chAngleTh;
}

double expectedSigma(int iPart, float mom)
{
  constexpr int NSpecies = 3;
  constexpr int NMaxSigmas = 6;

  // Polynomial coefficients from angular resolution fits (mrad)
  static constexpr std::array<std::array<double, NMaxSigmas>, NSpecies> FitSigma = {{
    {42.8961, -49.8723, 26.2311, -6.59093, 0.754578, -0.0286546}, // Pions
    {76.9786, -103.655, 61.7533, -18.7436, 2.87855, -0.178318},   // Kaons
    {299.466, -383.277, 201.127, -52.2554, 6.67285, -0.334106}    // Protons
  }};

  // Empirical scaling factors and relative sigma fluctuations
  static constexpr std::array<double, NSpecies> ScaleFactors = {1., 0.8, 0.6};
  static constexpr std::array<double, NSpecies> RelativeFluctuations = {0.1, 0.15, 0.1};

  if (iPart < 0 || iPart >= NSpecies) {
    return 0.;
  }

  const auto& coefficients = FitSigma[iPart];

  // Evaluate the fifth-order polynomial using Horner's method
  double sigma = coefficients.back();

  for (int i = NMaxSigmas - 2; i >= 0; --i) {
    sigma = sigma * mom + coefficients[i];
  }

  // Convert mrad to rad and apply the original fluctuations
  return ScaleFactors[iPart] * gRandom->Gaus(sigma / 1000., RelativeFluctuations[iPart] * sigma / 1000.);
}

// Amplitude method for calculating particle probabilities based on the Cherenkov angle and momentum
void getProbability(float hmpidSignal, float hmpidMomentum, double* probs, double nMean)
{
  // Calculate pion, kaon and proton probabilities using the amplitude method.
  // Adapted from AliHMPIDPIDResponse (AliRoot).

  constexpr int NSpecies = 3;
  constexpr float AngleZeroHeight = 900.;
  constexpr double UniformProbability = 1.0 / NSpecies;

  // Assign uniform probabilities if no valid Cherenkov signal is available
  if (hmpidSignal <= 0.) {
    for (int iPart = 0; iPart < NSpecies; ++iPart) {
      probs[iPart] = UniformProbability;
    }
    return;
  }

  // Particle masses in GeV/c^2
  static constexpr std::array<double, NSpecies> Mass = {
    o2::constants::physics::MassPionCharged,
    o2::constants::physics::MassKaonCharged,
    o2::constants::physics::MassProton};

  // Gaussian amplitudes and their normalization
  std::array<double, NSpecies> h{};
  double hTot = 0.;

  // Flag indicating whether the signal is far from all expected responses
  bool desert = true;

  for (int iPart = 0; iPart < NSpecies; ++iPart) {

    const double thetaCerTh = expectedSignal(Mass[iPart], hmpidMomentum, nMean);

    if (thetaCerTh > AngleZeroHeight) {
      continue;
    }

    const double sigmaRing = expectedSigma(iPart, hmpidMomentum);
    const float maxSigmaRing = 4. * sigmaRing;

    if (sigmaRing == 0.) {
      continue;
    }

    if (std::abs(hmpidSignal - thetaCerTh) < maxSigmaRing) {
      desert = false;
    }

    h[iPart] = TMath::Gaus(thetaCerTh, hmpidSignal, sigmaRing, true);
    hTot += h[iPart];
  }

  // Normalize the Gaussian amplitudes or assign uniform probabilities
  for (int iPart = 0; iPart < NSpecies; ++iPart) {
    probs[iPart] = desert ? UniformProbability : h[iPart] / hTot;
  }
}

struct HmpidPid {

  HistogramRegistry registry{"registry", {}, OutputObjHandlingPolicy::AnalysisObject};

  // Track quality selection
  Configurable<float> minReqClusterITS{"minReqClusterITS", 4.0f, "min number of clusters required in ITS"};
  Configurable<float> minTPCnClsFound{"minTPCnClsFound", 50.0f, "minTPCnClsFound"};
  Configurable<float> minNCrossedRowsTPC{"minNCrossedRowsTPC", 70.0f, "min number of crossed rows TPC"};
  Configurable<float> maxChi2ITS{"maxChi2ITS", 36.0f, "max chi2 per cluster ITS"};
  Configurable<float> maxChi2TPC{"maxChi2TPC", 4.0f, "max chi2 per cluster TPC"};
  Configurable<float> maxDCAxy{"maxDCAxy", 0.5f, "maxDCAxy"};
  Configurable<float> maxDCAz{"maxDCAz", 0.5f, "maxDCAz"};

  // Collision system
  Configurable<bool> collisionsPbPb{"collisionsPbPb", false, "Enable PbPb-specific PID selection"};

  // Reference value for radiator refractive index
  Configurable<float> nMean{"nMean", 1.28947f, "Reference value for radiator refractive index"}; // using value from HMPIDBase/Param.cxx

  // Configurables for QA selection
  Configurable<float> qMipMin{"qMipMin", 200.0f, "minimum MIP charge for QA selection"};
  Configurable<float> qMipMax{"qMipMax", 2500.0f, "maximum MIP charge for QA selection"};
  Configurable<float> cutDistanceMipTrack{"cutDistanceMipTrack", 3.0f, "maximum raw MIP-track distance for QA selection"};

  // PID performance selection
  Configurable<float> minProbParticle{"minProbParticle", 0.7f, "minimum value for particle association probability"};
  Configurable<float> maxDistanceForProb{"maxDistanceForProb", 1.5f, "maximum MIP-track distance for PID performance"};
  Configurable<float> minNumPhotonsForProb{"minNumPhotonsForProb", 7.0f, "minimum number of photons for PbPb selection"};
  Configurable<float> maxNumPhotonsForProb{"maxNumPhotonsForProb", 16.0f, "maximum number of photons for PbPb selection"};

  // Configurables for plotting
  Configurable<int> momNBins{"momNBins", 490, "Momentum bins"};
  Configurable<float> momMin{"momMin", 0.1f, "Momentum min"};
  Configurable<float> momMax{"momMax", 5.0f, "Momentum max"};

  Configurable<int> nBinsChAngle{"nBinsChAngle", 800, "Number of cherenkov angle bins"};
  Configurable<float> minChAngle{"minChAngle", 0.f, "Minimum cherenkov angle plotted (rad)"};
  Configurable<float> maxChAngle{"maxChAngle", 0.8f, "Maximum cherenkov angle plotted (rad)"};

  Configurable<int> nBinsCentrality{"nBinsCentrality", 100, "Number of centrality bins"};
  Configurable<float> minCentrality{"minCentrality", 0.f, "Minimum centrality plotted"};
  Configurable<float> maxCentrality{"maxCentrality", 100.f, "Maximum centrality plotted"};

  Configurable<int> massNBins{"massNBins", 1000, "Mass-squared bins"};
  Configurable<float> massMin{"massMin", -10.0f, "Mass-squared minimum"};
  Configurable<float> massMax{"massMax", 10.0f, "Mass-squared maximum"};

  static constexpr int Rich2 = 2, Rich4 = 4;

  void init(o2::framework::InitContext const&)
  {
    // Axes for histograms
    AxisSpec axisMom{momNBins, momMin, momMax, "Momentum (GeV/#it{c})", "axisMom"};
    AxisSpec axisChAngle{nBinsChAngle, minChAngle, maxChAngle, "Cherenkov angle (rad)", "axisChAngle"};
    AxisSpec axisCentrality{nBinsCentrality, minCentrality, maxCentrality, "FV0A percentile (%)", "axisCentrality"};
    AxisSpec axisMass{massNBins, massMin, massMax, "#it{m}^{2} (GeV^{2}/#it{c}^{4})", "axisMass"};

    // Particle spectra: pT, Cherenkov angle, FV0A percentile
    registry.add("hChAngleSparsePos", "Positive tracks", HistType::kTHnSparseF, {axisMom, axisChAngle, axisCentrality});
    registry.add("hChAngleSparseNeg", "Negative tracks", HistType::kTHnSparseF, {axisMom, axisChAngle, axisCentrality});
    registry.add("hChAngleSparseAll", "All charged tracks", HistType::kTHnSparseF, {axisMom, axisChAngle, axisCentrality});

    // PID performance: common histogram names for pp and PbPb.
    // NoCut: after the system-specific matching, MIP charge and chamber selection.
    // Cut: after the additional probability (pp) or photon-count (PbPb) selection.
    registry.add("hChAngle_VsHmpidMom_NoCut", "Before additional PID selection", HistType::kTH2F, {axisMom, axisChAngle});
    registry.add("hChAngle_VsHmpidMom_Cut", "After additional PID selection", HistType::kTH2F, {axisMom, axisChAngle});

    // Reconstructed mass-squared distribution
    registry.add("hMassHmpid", "Reconstructed mass squared", HistType::kTH2F, {axisMass, axisCentrality});
  } // end init

  void process(aod::HmpidAnalysis const& hmpidTable)
  {
    for (const auto& hmpid : hmpidTable) {

      // -------------------------
      // track filters
      // -------------------------
      if (hmpid.itsNCluster() < minReqClusterITS) {
        continue;
      }
      if (hmpid.tpcNCluster() < minTPCnClsFound) {
        continue;
      }
      if (hmpid.tpcNClsCrossedRows() < minNCrossedRowsTPC) {
        continue;
      }
      if (hmpid.tpcChi2() > maxChi2TPC) {
        continue;
      }
      if (hmpid.itsChi2() > maxChi2ITS) {
        continue;
      }
      if (std::abs(hmpid.dcaXY()) > maxDCAxy) {
        continue;
      }
      if (std::abs(hmpid.dcaZ()) > maxDCAz) {
        continue;
      }

      // -------------------------
      // Derived quantities
      // -------------------------
      const float momHmpid = hmpid.momentumHmpid();
      const float momAbs = std::abs(momHmpid);
      const float pT = std::hypot(hmpid.px(), hmpid.py());
      const float chAngle = hmpid.chAngle();
      const float centrality = hmpid.centrality();
      const float qMip = hmpid.chargeMip();
      const float nPhotons = hmpid.nPhotons();
      const float chamber = hmpid.chamber();

      const float distanceMipToTrack = std::hypot(hmpid.xMip() - hmpid.xTrack(), hmpid.yMip() - hmpid.yTrack());

      const bool isPos = momHmpid > 0.f;
      const bool isNeg = momHmpid < 0.f;
      const bool isPhysChAngle = chAngle > 0.f;
      const bool distanceCondition = distanceMipToTrack < cutDistanceMipTrack;
      const bool mipChargeCondition = qMip > qMipMin && qMip < qMipMax;

      // -------------------------
      // Particle spectra (pT)
      // -------------------------
      if (isPhysChAngle && distanceCondition && mipChargeCondition) {
        if (isPos) {
          registry.fill(HIST("hChAngleSparsePos"), pT, chAngle, centrality);
        }
        if (isNeg) {
          registry.fill(HIST("hChAngleSparseNeg"), pT, chAngle, centrality);
        }
        registry.fill(HIST("hChAngleSparseAll"), pT, chAngle, centrality);
      }

      // -------------------------
      // Reconstructed mass squared (GeV^2/c^4)
      // -------------------------
      if (isPhysChAngle) {
        const double nCosTheta = nMean * std::cos(static_cast<double>(chAngle));
        const double massSquared = momAbs * momAbs * (nCosTheta * nCosTheta - 1.);

        registry.fill(HIST("hMassHmpid"), massSquared, centrality);
      }

      // -------------------------
      // HMPID PID performance (pHMPID)
      // -------------------------
      if (!collisionsPbPb) {

        // pp: amplitude method
        if (distanceMipToTrack <= maxDistanceForProb && qMip >= qMipMin) {
          registry.fill(HIST("hChAngle_VsHmpidMom_NoCut"), momAbs, chAngle);

          std::array<double, 3> probsHMP{};
          getProbability(chAngle, momAbs, probsHMP.data(), nMean);

          const bool passProbability = probsHMP[0] >= minProbParticle || probsHMP[1] >= minProbParticle || probsHMP[2] >= minProbParticle;

          if (passProbability) {
            registry.fill(HIST("hChAngle_VsHmpidMom_Cut"), momAbs, chAngle);
          }
        }

      } else {

        // PbPb: photon-count selection
        const bool chamberCondition = chamber != Rich2 && chamber != Rich4;
        const bool distanceProbCondition = distanceMipToTrack < maxDistanceForProb;

        if (chamberCondition && distanceProbCondition && mipChargeCondition) {
          registry.fill(HIST("hChAngle_VsHmpidMom_NoCut"), momAbs, chAngle);

          const bool photonCondition = nPhotons >= minNumPhotonsForProb && nPhotons <= maxNumPhotonsForProb;

          if (photonCondition) {
            registry.fill(HIST("hChAngle_VsHmpidMom_Cut"), momAbs, chAngle);
          }
        }
      }

    } // end of loop over hmpidTable
  } // end of process
};

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  return WorkflowSpec{
    adaptAnalysisTask<HmpidPid>(context),
  };
}
