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
/// \author Alexander Tiekoetter <alexander.tiekoetter@cern.ch>, Muenster
/// \brief Header file for definition of constants in the DQ framework
/// \file DQConstants.h

#ifndef PWGDQ_CORE_DQCONSTANTS_H_
#define PWGDQ_CORE_DQCONSTANTS_H_

#include <array>

namespace o2::dqconstants
{
// Numerical conventions
inline constexpr float InvalidValueF = -9999.f;
inline constexpr int InvalidValueI = -9999;
inline constexpr int InvalidIndex = -1;

inline constexpr float EmptyVariable = 0.0f;

inline constexpr double MillisecondsPerMinute = 60000.0;

inline constexpr int TwoProng = 2;
inline constexpr int ThreeProng = 3;
inline constexpr int FourProng = 4;

inline constexpr int TPCCalibTypeStart = 0;
inline constexpr int TPCCalibTypeEnd = 2;

inline constexpr float InvalidDCA = 998.0f;
inline constexpr float InvalidStdDev = -1.0;

// Checks
inline constexpr auto IsCoordinateValid = [](float value) constexpr -> bool {
  return value < 0.f;
};

inline constexpr auto IsDCAInvalid = [](float value) constexpr -> bool {
  return value > InvalidDCA;
};

inline constexpr auto IsStdDevValid = [](float value) constexpr -> bool {
  return value < 0.f;
};

inline constexpr auto IsProcCodeInvalid = [](int procCode) constexpr -> bool {
  return procCode == 0;
};

inline constexpr auto CheckCalibrationTypeInvalid = [](int type) constexpr -> bool {
  return type < TPCCalibTypeStart || type > TPCCalibTypeEnd;
};

inline constexpr auto GetNumDegreesOfFreedom = [](int Ntrk) constexpr -> int {
  return 2 * Ntrk - 3;
};

template <typename TVarManager>
inline constexpr bool IsValidMCEventCutVariable(int var)
{
  // Check for the following variables as possible MC event variables to
  // avoid confusion with regular vars in MC event cuts
  switch (var) {
    case TVarManager::kMCVtxX:
    case TVarManager::kMCVtxY:
    case TVarManager::kMCVtxZ:
    case TVarManager::kMCEventTime:
    case TVarManager::kMCEventWeight:
    case TVarManager::kMCEventImpParam:
    case TVarManager::kMultMCNParticlesEta05:
    case TVarManager::kMultMCNParticlesEta08:
    case TVarManager::kMultMCNParticlesEta10:
    case TVarManager::kMultMCGlobalParticles:
      return true;

    default:
      return false;
  }
}

// Shared histogram class names
namespace histograms
{
// Event histograms names
inline constexpr const char* EventBeforeCuts = "Event_BeforeCuts";
inline constexpr const char* EventAfterCuts = "Event_AfterCuts";
inline constexpr const char* EventsMC = "EventsMC";
inline constexpr const char* EventMCTruth = "Event_MCTruth";

// Track histogram names
inline constexpr const char* TrackBarrelBeforeCuts = "TrackBarrel_BeforeCuts";
inline constexpr const char* TrackBarrelAfterCuts = "TrackBarrel_";

inline constexpr const char* PairsBarrelSEPM = "PairsBarrelSEPM";
inline constexpr const char* PairsBarrelSEPP = "PairsBarrelSEPP";
inline constexpr const char* PairsBarrelSEMM = "PairsBarrelSEMM";

inline constexpr const char* PairsBarrelMEPM = "PairsBarrelMEPM";
inline constexpr const char* PairsBarrelMEPP = "PairsBarrelMEPP";
inline constexpr const char* PairsBarrelMEMM = "PairsBarrelMEMM";

// Muon histogram names
inline constexpr const char* MuonBeforeCuts = "Muons_BeforeCuts";
inline constexpr const char* TrackMuonBeforeCuts = "TrackMuon_BeforeCuts";
inline constexpr const char* TrackMuonAfterCuts = "TrackMuon_";

inline constexpr const char* PairsMuonSEPM = "PairsMuonSEPM";
inline constexpr const char* PairsMuonSEPP = "PairsMuonSEPP";
inline constexpr const char* PairsMuonSEMM = "PairsMuonSEMM";

inline constexpr const char* PairsMuonMEPM = "PairsMuonMEPM";
inline constexpr const char* PairsMuonMEPP = "PairsMuonMEPP";
inline constexpr const char* PairsMuonMEMM = "PairsMuonMEMM";
} // namespace histograms

namespace devices
{
inline constexpr const char* EventSelection = "analysis-event-selection";
inline constexpr const char* TrackSelection = "analysis-track-selection";
inline constexpr const char* MuonSelection = "analysis-muon-selection";
inline constexpr const char* PrefilterSelection = "analysis-prefilter-selection";
inline constexpr const char* SameEventPairing = "analysis-same-event-pairing";
inline constexpr const char* AsymmetricPairing = "analysis-asymmetric-pairing";
inline constexpr const char* DileptonTrack = "analysis-dilepton-track";
inline constexpr const char* DileptonTrackTrack = "analysis-dilepton-track-track";
} // namespace devices

namespace messages
{
inline constexpr const char* DummyAndProcessError = "Invalid configuration: processDummy cannot be enabled together with other process functions.";
inline constexpr const char* DummyEnabled = "processDummy is enabled, task will not be initialized.";
} // namespace messages

// Defaults
namespace defaults
{
// Event selection defaults
inline constexpr int EventTagStartBit = 56;
inline constexpr float MaxAbsVertexZCm = 10.f;
inline constexpr const char* DefaultRCTLabel = "CBT";

inline constexpr int NumDalitzSelections = 8;

inline constexpr int NumTPCPostCalibrationTypes = 4;

// Track defaults
inline constexpr int NumDCAPars = 2;
inline constexpr int IndexDCAxy = 0;
inline constexpr int IndexDCAz = 1;
inline constexpr double InitialDCA = 1e10;

inline constexpr int RotationType1 = 1;
inline constexpr int RotationType2 = 2;
inline constexpr int RotationType3 = 3;

inline constexpr int BdtSingleClassOutput = 1;
inline constexpr int BdtMultiClassOutput = 3;

// Bimodality defaults
inline constexpr int BimodalMinDataSize = 3;
inline constexpr float BimodalityInvalidBinWidth = -1.0;
inline constexpr float BimodalityBinWidth = 0.005;

// DCA thresholds in cm: 100 µm, 200 µm, 500 µm, 1 mm, 2 mm, 5 mm, 10 mm
inline constexpr std::array<float, 7> BimodalityDCAThresholdsCm{
  0.01f, 0.02f, 0.05f, 0.1f,
  0.2f, 0.5f, 1.0f};

// KFParticle defaults
inline constexpr int KFParticleMassConstrainedConstruction = 2;
inline constexpr int KFParticleLegacyConstructionMethod = 3;

inline constexpr int TrkCovEntries = 21;
inline constexpr int NumTrkCovPars = 6;

inline constexpr int TrkCovEntriesNoX = 15;
inline constexpr int NumTrkCovParsNoX = 5;

inline constexpr int NumTrkComponents = 3;

// Vertexing defaults
inline constexpr float InvalidVertexingError = 1.e8f;
inline constexpr float VertexingLxyzTolerance = 1.0e-8f;
inline constexpr float InitialShift = 0.0f;

inline constexpr float GJMinMagnitude = 1.e-6f;

// Detector defaults
inline constexpr int PostCalibElectron = 0;
inline constexpr int PostCalibPion = 1;
inline constexpr int PostCalibKaon = 2;
inline constexpr int PostCalibProton = 3;

inline constexpr int TPCPIDCalibrationMeanSigma = 1;
inline constexpr int TPCPIDCalibrationMeanSigmaStatus = 2;

inline constexpr float tpcOuterReferenceRadius = 147.f;       // cm
inline constexpr float curvatureConversion = 0.000299792458f; // (GeV/c)/(kG cm)
inline constexpr float minPtOuterTPCReferenceR = 0.5f * curvatureConversion * tpcOuterReferenceRadius;

inline constexpr int NumITSLayers = 7;

inline constexpr int NumMFTLayers = 10;
inline constexpr float MuonAbsorberExitZ = -505.; // cm

inline constexpr double InvalidZnEnergy = -1.e12;
inline constexpr int ZDCNeutronNTowers = 4;

inline constexpr float CurvatureNormalizationFactor = 2.466;

// Hadron defaults
inline constexpr float InitialHadronMass = 0.0f;

// Lifetimes
inline constexpr float LifetimeBPlus = 1.638e-12f; // s
inline constexpr float LifetimeB0 = 1.517e-12f;    // s

// ALICE 3

// Based on Scoping document target values
inline constexpr float multipleScatteringResLimit = 3.422;
inline constexpr float trackResolutionResLimit = 2.051;

inline constexpr float TOFResolutionPs = 20.f;
inline constexpr float RichSigmaRad = 1.5e-3f;
inline constexpr float AerogelIndex = 1.03;

} // namespace defaults

} // namespace o2::dqconstants

#endif // PWGDQ_CORE_DQCONSTANTS_H_
