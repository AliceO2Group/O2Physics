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

/// \file FastTracker.h
/// \brief On the fly implementation of DelphesO2 solveTrack
/// \author David Dobrigkeit Chinellato
/// \author Nicolò Jacazio
/// \author Jesper Karlsson Gumprecht

#ifndef ALICE3_CORE_FASTTRACKER_H_
#define ALICE3_CORE_FASTTRACKER_H_

#include "DetLayer.h"
#include "GeometryContainer.h"

#include <CCDB/BasicCCDBManager.h>
#include <ReconstructionDataFormats/Track.h>

#include <TString.h>

#include <Rtypes.h>

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace o2::fastsim
{

// +-~-<*>-~-+-~-<*>-~-+-~-<*>-~-+-~-<*>-~-+-~-<*>-~-+-~-<*>-~-+-~-<*>-~-+-~-<*>-~-+

// this class implements a synthetic smearer that allows
// for on-demand smearing of TrackParCovs in a certain flexible t
// detector layout.
class FastTracker
{
 public:
  // Constructor/destructor
  FastTracker() = default;
  // Destructor
  virtual ~FastTracker() = default;

  // Layer and layer configuration
  DetLayer* addLayer(const TString& name, float r, float z, float x0, float xrho, float resRPhi = 0.0f, float resZ = 0.0f, float eff = 0.0f, int type = 0);

  /// Add a dead region in phi for a specific layer
  /// \param layerName Name of the layer to modify
  /// \param phiStart Start angle of the dead region (in radians)
  /// \param phiEnd End angle of the dead region (in radians)
  void addDeadPhiRegionInLayer(const std::string& layerName, float phiStart, float phiEnd);
  [[nodiscard]] DetLayer getLayer(const int layer) const { return layers[layer]; }
  [[nodiscard]] const std::vector<DetLayer>& getLayers() const { return layers; }
  [[nodiscard]] int getLayerIndex(const std::string& name) const;
  [[nodiscard]] size_t getNLayers() const { return layers.size(); }
  [[nodiscard]] bool isLayerInert(const int layer) const { return layers[layer].isInert(); }
  void clearLayers() { layers.clear(); }
  void setRadiationLength(const std::string& layerName, float x0) { layers[getLayerIndex(layerName)].setRadiationLength(x0); }
  void setRadius(const std::string& layerName, float r) { layers[getLayerIndex(layerName)].setRadius(r); }
  void setResolutionRPhi(const std::string& layerName, float resRPhi) { layers[getLayerIndex(layerName)].setResolutionRPhi(resRPhi); }
  void setResolutionZ(const std::string& layerName, float resZ) { layers[getLayerIndex(layerName)].setResolutionZ(resZ); }
  void setResolution(const std::string& layerName, float resRPhi, float resZ)
  {
    setResolutionRPhi(layerName, resRPhi);
    setResolutionZ(layerName, resZ);
  }

  void addTPC(float phiResMean, float zResMean);

  /**
   * @brief Adds a generic detector configuration from the specified file.
   *
   * This function loads and integrates a detector configuration into the tracker
   * using the provided filename. The file should contain the necessary parameters
   * and settings for the detector to be added.
   *
   * @param configMap Configuration map describing the detector.
   */
  void addGenericDetector(const o2::fastsim::GeometryEntry& configMap, o2::ccdb::BasicCCDBManager* ccdbManager = nullptr);

  void print();

  /**
   * @brief Performs fast tracking on the input track parameters.
   *
   * Propagates the given input track through the detector layers, applying
   * relevant corrections and updates, and stores the result in outputTrack.
   * Silicon disks are not included in this tracking calculation.
   *
   * @param inputTrack The input track parameters and covariance (const, by value).
   * @param outputTrack Reference to the output track parameters and covariance, to be filled.
   * @param nch Charged particle multiplicity (used for hit density calculations).
   * @return int i.e. number of intercepts (implementation-defined).
   */
  int fastTrack(o2::track::TrackParCov inputTrack, o2::track::TrackParCov& outputTrack, const float nch, const float maxRadius = 100.f);

  struct SiliconLayerHits {
    int count = 0;
    float innerRadius = -1.f;
    float outerRadius = -1.f;
  };
  /// Count distinct silicon cylinders and disks crossed in the first turn of
  /// the ideal production helix, including their longitudinal/radial acceptance.
  /// Material, dead regions and layer efficiencies are not applied. count is -1 on error.
  [[nodiscard]] SiliconLayerHits countSiliconLayerHits(const o2::track::TrackParCov& track) const;

  // For efficiency calculation
  float dist(float z, float radius);
  float oneEventHitDensity(float multiplicity, float radius);
  float integratedHitDensity(float multiplicity, float radius);
  float upcHitDensity(float radius);
  float hitDensity(float radius);
  float probGoodChiSqHit(float radius, float searchRadiusRPhi, float searchRadiusZ);

  // Setters and getters for configuration
  void setIntegrationTime(float t) { integrationTime = t; }
  void setMaxRadiusOfSlowDetectors(float r) { maxRadiusSlowDet = r; }
  void setAvgRapidity(float y) { avgRapidity = y; }
  void setdNdEtaCent(int d) { dNdEtaCent = d; }
  void setLhcUPCscale(float s) { lhcUPCScale = s; }
  void setBField(float b) { magneticField = b; }
  void setMinRadTrack(float r) { fMinRadTrack = r; }
  void setMaxSnp(float snp) { mMaxSnp = snp; }
  void setMagneticField(float b) { magneticField = b; }
  void setApplyZacceptance(bool b) { mApplyZacceptance = b; }
  void setApplyMSCorrection(bool b) { mApplyMSCorrection = b; }
  void setApplyElossCorrection(bool b) { mApplyElossCorrection = b; }
  void setApplyEffCorrection(bool b) { mApplyEffCorrection = b; }

  // Getters for the last track
  [[nodiscard]] int getNIntercepts() const { return nIntercepts; }
  [[nodiscard]] int getNSiliconPoints() const { return nSiliconPoints; }
  [[nodiscard]] int getNGasPoints() const { return nGasPoints; }
  [[nodiscard]] float getTrackIU() const { return trackIU; }
  [[nodiscard]] float getTrackOU() const { return trackOU; }
  [[nodiscard]] float getGoodHitProb(int layer) const
  {
    return (layer >= 0 && static_cast<size_t>(layer) < goodHitProbability.size()) ? goodHitProbability[layer] : 0.0f;
  }
  [[nodiscard]] std::size_t getNHits() const { return hits.size(); }
  [[nodiscard]] float getHitX(const int i) const { return hits[i][0]; }
  [[nodiscard]] float getHitY(const int i) const { return hits[i][1]; }
  [[nodiscard]] float getHitZ(const int i) const { return hits[i][2]; }
  uint64_t getCovMatOK() const { return covMatOK; }
  uint64_t getCovMatNotOK() const { return covMatNotOK; }

 private:
  // Definition of detector layers
  std::vector<DetLayer> layers;
  std::vector<std::vector<float>> hits; // bookkeep last added hits

  /// configuration parameters
  bool mApplyZacceptance = false;       /// check z acceptance or not
  bool mApplyMSCorrection = true;       /// Apply correction for multiple scattering
  bool mApplyElossCorrection = true;    /// Apply correction for eloss (requires MS correction)
  bool mApplyEffCorrection = true;      /// Apply correction for hit efficiency
  int mVerboseLevel = 0;                /// 0: not verbose, >0 more verbose
  const float mCrossSectionMinB = 8;    /// Minimum bias Cross section for event under study (PbPb MinBias ~ 8 Barns)
  float dNdEtaCent = 2200.f;            /// dN/deta e.g. at centrality 0-5% (for 5 TeV PbPb)
  float dNdEtaMinB = 1.f;               /// dN/deta for minimum bias events
  float integrationTime = 0.02f;        /// Integration time in ms
  float magneticField = 20.f;           /// Magnetic field in kiloGauss (5 = 0.5T, 20 = 2T, etc)
  float covMatFactor = 0.99f;           /// covmat off-diagonal factor to use for covmat fix (negative: no factor)
  float sigmaD = 6.0f;                  /// sigma for the detector resolution in cm
  float luminosity = 1.e27f;            /// luminosity in cm^-2 s^-1 (e.g. 1.e27 for PbPb at 5 TeV)
  float otherBackground = 0.0f;         /// background from other sources, e.g. pileup, in [0, 1]
  float maxRadiusSlowDet = 10.f;        /// maximum radius of slow detectors in cm
  float avgRapidity = 0.45f;            /// average rapidity for hit density calculation
  float lhcUPCScale = 1.0f;             /// scale factor for LHC UPC events
  float upcBackgroundMultiplier = 1.0f; /// multiplier for UPC background
  float fMinRadTrack = 132.f;           /// minimum radius for track propagation in cm
  float mMaxSnp = 0.85f;                /// max. |sin(phi)| at a layer in its own frame for the layer to count as reached (DetectorK fMaxSnp)

  /// counters for covariance matrix statuses
  uint64_t covMatOK = 0;    /// cov mat has positive eigenvals
  uint64_t covMatNotOK = 0; /// cov mat has negative eigenvals

  /// last track information
  int nIntercepts = 0;    /// found in first outward propagation
  int nSiliconPoints = 0; /// silicon-based space points added to track
  int nGasPoints = 0;     /// tpc-based space points added to track
  float trackIU = -1.f;   /// innermost update: radius of the innermost active-layer hit added to track
  float trackOU = -1.f;   /// outermost update: radius of the outermost active-layer hit added to track
  std::vector<float> goodHitProbability;

  ClassDef(FastTracker, 1);
};

// +-~-<*>-~-+-~-<*>-~-+-~-<*>-~-+-~-<*>-~-+-~-<*>-~-+-~-<*>-~-+-~-<*>-~-+-~-<*>-~-+

} // namespace o2::fastsim

#endif // ALICE3_CORE_FASTTRACKER_H_
