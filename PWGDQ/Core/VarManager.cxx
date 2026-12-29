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
/// \author Ionut Cristian Arsene  <iarsene@cern.ch, i.c.arsene@fys.uio.no>, Oslo
/// \brief Class to handle analysis variables
/// \file VarManager.cxx

#include "PWGDQ/Core/VarManager.h"

#include "PWGDQ/Core/DQConstants.h"

#include "Common/Core/RecoDecay.h"
#include "Tools/KFparticle/KFUtilities.h"

#include <CommonConstants/LHCConstants.h>
#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <DCAFitter/DCAFitterN.h>
#include <DCAFitter/FwdDCAFitterN.h>
#include <DataFormatsParameters/GRPLHCIFData.h>
#include <Framework/Logger.h>
#include <GlobalTracking/MatchGlobalFwd.h>

#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>
#include <TH2.h>
#include <TH3.h>
#include <THn.h>
#include <TObject.h>
#include <TRandom.h>
#include <TString.h>

#include <KFParticle.h>

#include <Rtypes.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <map>
#include <numeric>
#include <tuple>
#include <vector>

using namespace o2::constants::physics;

TString VarManager::fgVariableNames[VarManager::kNVars] = {""};
TString VarManager::fgVariableUnits[VarManager::kNVars] = {""};
std::map<TString, int> VarManager::fgVarNamesMap;
bool VarManager::fgUsedVars[VarManager::kNVars] = {false};
bool VarManager::fgUsedKF = false;
bool VarManager::fgPVrecalKF = true;
float VarManager::fgMagField = 0.5;
float VarManager::fgzMatching = -77.5;
float VarManager::fgxShiftFwd = 0.0;
float VarManager::fgyShiftFwd = 0.0;
float VarManager::fgzShiftFwd = 0.0;
bool VarManager::fgUseTopBottomShift = false;
float VarManager::fgxShiftFwdBottom = 0.0;
float VarManager::fgyShiftFwdBottom = 0.0;
float VarManager::fgzShiftFwdBottom = 0.0;
float VarManager::fgValues[VarManager::kNVars] = {0.0f};
float VarManager::fgTPCInterSectorBoundary = 1.0; // cm
int VarManager::fgITSROFbias = 0;
int VarManager::fgITSROFlength = 100;
int VarManager::fgITSROFBorderMarginLow = 0;
int VarManager::fgITSROFBorderMarginHigh = 0;
uint64_t VarManager::fgSOR = 0;
uint64_t VarManager::fgEOR = 0;
ROOT::Math::PxPyPzEVector VarManager::fgBeamA(0, 0, 6799.99, 6800);  // GeV, beam from A-side 4-momentum vector
ROOT::Math::PxPyPzEVector VarManager::fgBeamC(0, 0, -6799.99, 6800); // GeV, beam from C-side 4-momentum vector
o2::vertexing::DCAFitterN<2> VarManager::fgFitterTwoProngBarrel;
o2::vertexing::DCAFitterN<3> VarManager::fgFitterThreeProngBarrel;
o2::vertexing::DCAFitterN<4> VarManager::fgFitterFourProngBarrel;
o2::vertexing::FwdDCAFitterN<2> VarManager::fgFitterTwoProngFwd;
o2::vertexing::FwdDCAFitterN<3> VarManager::fgFitterThreeProngFwd;
o2::globaltracking::MatchGlobalFwd VarManager::mMatching;
std::map<VarManager::CalibObjects, TObject*> VarManager::fgCalibs;
std::array<bool, 4> VarManager::fgRunTPCPostCalibration = {false, false, false, false};
int VarManager::fgCalibrationType = 0;                // 0 - no calibration, 1 - calibration vs (TPCncls,pIN,eta) typically for pp, 2 - calibration vs (eta,nPV,nLong,tLong) typically for PbPb
bool VarManager::fgUseInterpolatedCalibration = true; // use interpolated calibration histograms (default: true)
int VarManager::fgEfficiencyType = 0;                 // type of efficiency to be applied, default is no efficiency
TObject* VarManager::fgEfficiencyHist = nullptr;      // histogram for efficiency
TObject* VarManager::fgPosiPhiMap = nullptr;
TObject* VarManager::fgNegaPhiMap = nullptr;
bool VarManager::fgUsePhiCorrection = false;
//__________________________________________________________________
VarManager::VarManager()
{
  //
  // constructor
  //
  SetDefaultVarNames();
}

//__________________________________________________________________
VarManager::~VarManager() = default;

//__________________________________________________________________
void VarManager::SetVariableDependencies()
{
  //
  // Set as used variables on which other variables calculation depends
  //
  if (fgUsedVars[kP]) {
    fgUsedVars[kPt] = true;
    fgUsedVars[kEta] = true;
  }

  if (fgUsedVars[kVertexingLxyOverErr]) {
    fgUsedVars[kVertexingLxy] = true;
    fgUsedVars[kVertexingLxyErr] = true;
  }
  if (fgUsedVars[kVertexingLzOverErr]) {
    fgUsedVars[kVertexingLz] = true;
    fgUsedVars[kVertexingLzErr] = true;
  }
  if (fgUsedVars[kVertexingLxyzOverErr]) {
    fgUsedVars[kVertexingLxyz] = true;
    fgUsedVars[kVertexingLxyzErr] = true;
  }
  if (fgUsedVars[kKFTracksDCAxyzMax]) {
    fgUsedVars[kKFTrack0DCAxyz] = true;
    fgUsedVars[kKFTrack1DCAxyz] = true;
  }
  if (fgUsedVars[kKFTracksDCAxyMax]) {
    fgUsedVars[kKFTrack0DCAxy] = true;
    fgUsedVars[kKFTrack1DCAxy] = true;
  }
  if (fgUsedVars[kTrackIsInsideTPCModule]) {
    fgUsedVars[kPhiTPCOuter] = true;
    fgUsedVars[kLocalSectorPhi] = true;
  }
  if (fgUsedVars[kLocalSectorPhi]) {
    fgUsedVars[kPhiTPCOuter] = true;
  }
}

//__________________________________________________________________
void VarManager::ComputeITSROFTags(std::vector<EstimatorCollision> const& collisions, int64_t firstBC, int64_t lastBC, std::map<int32_t, uint64_t>& tags)
{
  tags.clear();
  const auto rofConfig = VarManager::GetITSROFBorderselection();
  const auto bias = std::get<0>(rofConfig);
  const auto length = std::get<1>(rofConfig);
  if (length <= 0) {
    LOG(fatal) << "Invalid ITS ROF length";
    return;
  }
  const auto rofId = [bias, length](int64_t bc) {
    return (bc + o2::constants::lhc::LHCMaxBunches - bias) / length;
  };
  const auto firstROF = rofId(firstBC);
  const auto lastROF = rofId(lastBC);
  std::map<int64_t, size_t> collisionsPerROF, hadronicPerROF;
  for (const auto& collision : collisions) {
    const auto rof = rofId(collision.globalBC);
    ++collisionsPerROF[rof];
    if (collision.hadronic) {
      ++hadronicPerROF[rof];
    }
  }
  for (const auto& collision : collisions) {
    const auto rof = rofId(collision.globalBC);
    const bool isHadronic = collision.hadronic;
    auto& tag = tags[collision.index];
    if (collisionsPerROF[rof] > 1) {
      tag |= uint64_t{1} << VarManager::EventTagBits::kHasCollisionInITSROF;
    }
    if (hadronicPerROF[rof] > static_cast<size_t>(isHadronic)) {
      tag |= uint64_t{1} << VarManager::EventTagBits::kHasHadronicCollisionInITSROF;
    }
    if (rof > firstROF && collisionsPerROF[rof - 1] > 0) {
      tag |= uint64_t{1} << VarManager::EventTagBits::kHasCollisionInPreviousITSROF;
    }
    if (rof > firstROF && hadronicPerROF[rof - 1] > 0) {
      tag |= uint64_t{1} << VarManager::EventTagBits::kHasHadronicCollisionInPreviousITSROF;
    }
    if (rof < lastROF && collisionsPerROF[rof + 1] > 0) {
      tag |= uint64_t{1} << VarManager::EventTagBits::kHasCollisionInNextITSROF;
    }
    if (rof < lastROF && hadronicPerROF[rof + 1] > 0) {
      tag |= uint64_t{1} << VarManager::EventTagBits::kHasHadronicCollisionInNextITSROF;
    }
  }
}

//__________________________________________________________________
void VarManager::ComputeOccupancyEstimators(std::vector<EstimatorCollision> const& collisions, float shortPast, float shortFuture, float longPast, float longFuture, bool excludeShort, OccupancyEstimators& result)
{
  // clear the occupancy maps for this time frame
  result.oMeanTimeLongA.clear();
  result.oMeanTimeLongC.clear();
  result.oMeanTimeShortA.clear();
  result.oMeanTimeShortC.clear();
  result.oMedianTimeLongA.clear();
  result.oMedianTimeLongC.clear();
  result.oMedianTimeShortA.clear();
  result.oMedianTimeShortC.clear();
  result.oContribLongA.clear();
  result.oContribLongC.clear();
  result.oContribShortA.clear();
  result.oContribShortC.clear();

  std::map<int64_t, int64_t> oBC;                      // key: collision index; value: global BC
  std::map<int64_t, std::vector<int64_t>> oBCreversed; // key: global BC, value: list of collisions attached to this BC
  std::map<int64_t, float> oVtxZ;                      // key: collision index; value: vtx-z position
  std::map<int64_t, int32_t> collMultPos;              // key: collision index; value: tpc multiplicity on the A side
  std::map<int64_t, int32_t> collMultNeg;              // key: collision index; value: tpc multiplicity on the C side

  const double bcUS = o2::constants::lhc::LHCBunchSpacingNS / 1000.0; // BC spacing in micro-seconds
  const double vdrift = 2.5;                                          // cm / mus
  int32_t bcShortPast = std::lrint(shortPast / bcUS);                 // (close in time collisions) 8 micro-seconds in BC intervals
  int32_t bcShortFuture = std::lrint(shortFuture / bcUS);             // (close in time collisions) 8 micro-seconds in BC intervals
  int32_t bcLongPast = std::lrint(longPast / bcUS);                   // (wide time range collisions) past 40 micro-seconds in BC intervals
  int32_t bcLongFuture = std::lrint(longFuture / bcUS);               // (wide time range collisions) future 100 micro-seconds in BC intervals

  // Loop over collisions and extract needed info (BC, vtxZ, multiplicity separately in A and C sides)
  for (const auto& collision : collisions) {

    int64_t bc = collision.globalBC;
    oBC[collision.index] = bc;
    oVtxZ[collision.index] = collision.posZ;
    // if more than one collision per bunch, add that collision to the list for that bunch
    if (!oBCreversed.contains(bc)) {
      std::vector<int64_t> evs = {collision.index};
      oBCreversed[bc] = evs;
    } else {
      auto& evs = oBCreversed[bc];
      evs.push_back(collision.index);
    }

    collMultPos[collision.index] = collision.multPos;
    collMultNeg[collision.index] = collision.multNeg;
  }

  // loop over collisions and sum the multiplicity in the past and future
  for (const auto& [collision, bc] : oBC) {

    const int64_t pastShortBC = bc - bcShortPast;
    const int64_t futureShortBC = bc + bcShortFuture;

    result.oContribLongA[collision] = 0;
    result.oContribLongC[collision] = 0;
    result.oMeanTimeLongA[collision] = 0.0;
    result.oMeanTimeLongC[collision] = 0.0;
    result.oContribShortA[collision] = 0;
    result.oContribShortC[collision] = 0;
    result.oMeanTimeShortA[collision] = 0.0;
    result.oMeanTimeShortC[collision] = 0.0;
    std::map<float, int> oTimeMapShortA;
    std::map<float, int> oTimeMapShortC;
    std::map<float, int> oTimeMapLongA;
    std::map<float, int> oTimeMapLongC;
    // loop over the BCs in the past and future wrt this one
    for (auto bcIt = oBCreversed.lower_bound(bc - bcLongPast), end = oBCreversed.lower_bound(bc + bcLongFuture); bcIt != end; ++bcIt) {
      int64_t thisBC = bcIt->first;
      auto colls = bcIt->second;
      // delta time due to the different BCs
      float dt = (thisBC - bc) * bcUS;
      // check if this collision is also within the short time range
      bool isShort = (thisBC >= pastShortBC && thisBC < futureShortBC);
      // loop over all collisions in this BC
      for (const auto& thisColl : colls) {
        // skip if this is the same collision
        if (thisColl == collision) {
          continue;
        }
        // compute the delta time due to the difference in longitudinal position
        float dtDrift = (oVtxZ[thisColl] - oVtxZ[collision]) / vdrift;

        if (!(excludeShort && isShort)) {
          // sum the collision multiplicity on A and C sides
          result.oContribLongA[collision] += collMultPos[thisColl];
          result.oContribLongC[collision] += collMultNeg[thisColl];
          // compute the multiplicity weighted average time
          result.oMeanTimeLongA[collision] += collMultPos[thisColl] * (dt + dtDrift);
          result.oMeanTimeLongC[collision] += collMultNeg[thisColl] * (dt - dtDrift);
          // fill the time map
          oTimeMapLongA[dt + dtDrift] += collMultPos[thisColl];
          oTimeMapLongC[dt - dtDrift] += collMultNeg[thisColl];
        }

        if (isShort) {
          result.oContribShortA[collision] += collMultPos[thisColl];
          result.oContribShortC[collision] += collMultNeg[thisColl];
          result.oMeanTimeShortA[collision] += collMultPos[thisColl] * (dt + dtDrift);
          result.oMeanTimeShortC[collision] += collMultNeg[thisColl] * (dt - dtDrift);
          oTimeMapShortA[dt + dtDrift] += collMultPos[thisColl];
          oTimeMapShortC[dt - dtDrift] += collMultNeg[thisColl];
        }
      }
    } // end loop over BCs
    // normalize to obtain the mean time
    if (result.oContribLongA[collision] > 0) {
      result.oMeanTimeLongA[collision] /= result.oContribLongA[collision];
    }
    if (result.oContribLongC[collision] > 0) {
      result.oMeanTimeLongC[collision] /= result.oContribLongC[collision];
    }
    if (result.oContribShortA[collision] > 0) {
      result.oMeanTimeShortA[collision] /= result.oContribShortA[collision];
    }
    if (result.oContribShortC[collision] > 0) {
      result.oMeanTimeShortC[collision] /= result.oContribShortC[collision];
    }
    // iterate over the time maps to obtain the median time
    result.oMedianTimeLongA[collision] = 0.0;
    float sumMult = 0.0;
    if (!oTimeMapLongA.empty()) {
      for (const auto& [dt, mult] : oTimeMapLongA) {
        sumMult += mult;
        if (sumMult > result.oContribLongA[collision] / 2.0) {
          result.oMedianTimeLongA[collision] = dt;
          break;
        }
      }
    }
    result.oMedianTimeLongC[collision] = 0.0;
    sumMult = 0.0;
    if (!oTimeMapLongC.empty()) {
      for (const auto& [dt, mult] : oTimeMapLongC) {
        sumMult += mult;
        if (sumMult > result.oContribLongC[collision] / 2.0) {
          result.oMedianTimeLongC[collision] = dt;
          break;
        }
      }
    }
    result.oMedianTimeShortA[collision] = 0.0;
    sumMult = 0.0;
    if (!oTimeMapShortA.empty()) {
      for (const auto& [dt, mult] : oTimeMapShortA) {
        sumMult += mult;
        if (sumMult > result.oContribShortA[collision] / 2.0) {
          result.oMedianTimeShortA[collision] = dt;
          break;
        }
      }
    }
    result.oMedianTimeShortC[collision] = 0.0;
    sumMult = 0.0;
    if (!oTimeMapShortC.empty()) {
      for (const auto& [dt, mult] : oTimeMapShortC) {
        sumMult += mult;
        if (sumMult > result.oContribShortC[collision] / 2.0) {
          result.oMedianTimeShortC[collision] = dt;
          break;
        }
      }
    }
  } // end loop over collisions
}

//__________________________________________________________________
void VarManager::ComputeCollMergingTag(std::vector<int32_t> const& collisionIndices, std::function<void(int32_t)> const& fillTracks, CollisionMergingTag& result)
{
  // this function uses the standard track - collision association to compute several quantities which could be related to collision merging
  // clear the maps for this time frame
  result.bimodalityCoeffDCAz.clear();
  result.bimodalityCoeffDCAzBinned.clear();
  result.bimodalityCoeffDCAzBinnedTrimmed1.clear();
  result.bimodalityCoeffDCAzBinnedTrimmed2.clear();
  result.bimodalityCoeffDCAzBinnedTrimmed3.clear();
  result.meanDCAz.clear();
  result.meanDCAzBinnedTrimmed1.clear();
  result.meanDCAzBinnedTrimmed2.clear();
  result.meanDCAzBinnedTrimmed3.clear();
  result.rmsDCAz.clear();
  result.rmsDCAzBinnedTrimmed1.clear();
  result.rmsDCAzBinnedTrimmed2.clear();
  result.rmsDCAzBinnedTrimmed3.clear();
  result.skewnessDCAz.clear();
  result.kurtosisDCAz.clear();
  result.fraction100umDCAz.clear();
  result.fraction200umDCAz.clear();
  result.fraction500umDCAz.clear();
  result.fraction1mmDCAz.clear();
  result.fraction2mmDCAz.clear();
  result.fraction5mmDCAz.clear();
  result.fraction10mmDCAz.clear();
  result.nPeaksDCAz.clear();
  result.nPeaksDCAzTrimmed1.clear();
  result.nPeaksDCAzTrimmed2.clear();
  result.nPeaksDCAzTrimmed3.clear();

  for (const auto collision : collisionIndices) {
    VarManager::ResetValues(VarManager::kDCAzBimodalityCoefficient, VarManager::kDCAzNPeaksTrimmed3 + 1);
    fillTracks(collision);
    // add the computed variables to the maps with the collision index as key
    result.bimodalityCoeffDCAz[collision] = VarManager::fgValues[VarManager::kDCAzBimodalityCoefficient];
    result.bimodalityCoeffDCAzBinned[collision] = VarManager::fgValues[VarManager::kDCAzBimodalityCoefficientBinned];
    result.bimodalityCoeffDCAzBinnedTrimmed1[collision] = VarManager::fgValues[VarManager::kDCAzBimodalityCoefficientBinnedTrimmed1];
    result.bimodalityCoeffDCAzBinnedTrimmed2[collision] = VarManager::fgValues[VarManager::kDCAzBimodalityCoefficientBinnedTrimmed2];
    result.bimodalityCoeffDCAzBinnedTrimmed3[collision] = VarManager::fgValues[VarManager::kDCAzBimodalityCoefficientBinnedTrimmed3];
    result.meanDCAz[collision] = VarManager::fgValues[VarManager::kDCAzMean];
    result.meanDCAzBinnedTrimmed1[collision] = VarManager::fgValues[VarManager::kDCAzMeanBinnedTrimmed1];
    result.meanDCAzBinnedTrimmed2[collision] = VarManager::fgValues[VarManager::kDCAzMeanBinnedTrimmed2];
    result.meanDCAzBinnedTrimmed3[collision] = VarManager::fgValues[VarManager::kDCAzMeanBinnedTrimmed3];
    result.rmsDCAz[collision] = VarManager::fgValues[VarManager::kDCAzRMS];
    result.rmsDCAzBinnedTrimmed1[collision] = VarManager::fgValues[VarManager::kDCAzRMSBinnedTrimmed1];
    result.rmsDCAzBinnedTrimmed2[collision] = VarManager::fgValues[VarManager::kDCAzRMSBinnedTrimmed2];
    result.rmsDCAzBinnedTrimmed3[collision] = VarManager::fgValues[VarManager::kDCAzRMSBinnedTrimmed3];
    result.skewnessDCAz[collision] = VarManager::fgValues[VarManager::kDCAzSkewness];
    result.kurtosisDCAz[collision] = VarManager::fgValues[VarManager::kDCAzKurtosis];
    result.fraction100umDCAz[collision] = VarManager::fgValues[VarManager::kDCAzFracAbove100um];
    result.fraction200umDCAz[collision] = VarManager::fgValues[VarManager::kDCAzFracAbove200um];
    result.fraction500umDCAz[collision] = VarManager::fgValues[VarManager::kDCAzFracAbove500um];
    result.fraction1mmDCAz[collision] = VarManager::fgValues[VarManager::kDCAzFracAbove1mm];
    result.fraction2mmDCAz[collision] = VarManager::fgValues[VarManager::kDCAzFracAbove2mm];
    result.fraction5mmDCAz[collision] = VarManager::fgValues[VarManager::kDCAzFracAbove5mm];
    result.fraction10mmDCAz[collision] = VarManager::fgValues[VarManager::kDCAzFracAbove10mm];
    result.nPeaksDCAz[collision] = static_cast<int>(VarManager::fgValues[VarManager::kDCAzNPeaks]);
    result.nPeaksDCAzTrimmed1[collision] = static_cast<int>(VarManager::fgValues[VarManager::kDCAzNPeaksTrimmed1]);
    result.nPeaksDCAzTrimmed2[collision] = static_cast<int>(VarManager::fgValues[VarManager::kDCAzNPeaksTrimmed2]);
    result.nPeaksDCAzTrimmed3[collision] = static_cast<int>(VarManager::fgValues[VarManager::kDCAzNPeaksTrimmed3]);
  }
}

//__________________________________________________________________
void VarManager::ResetValues(int startValue, int endValue, float* values)
{
  //
  // reset all variables to an "innocent" value
  // NOTE: here we use -9999.0 as a neutral value, but depending on situation, this may not be the case
  if (!values) {
    values = fgValues;
  }
  for (int i = startValue; i < endValue; ++i) {
    values[i] = -9999.;
  }
}

//__________________________________________________________________
void VarManager::SetCollisionSystem(const TString& system, float energy)
{
  //
  // Set the collision system and the center of mass energy
  //
  int NumberOfNucleonsA = 1; // default value for pp collisions
  int NumberOfNucleonsC = 1; // default value for pp collisions
  int NumberOfProtonsA = 1;  // default value for pp collisions
  int NumberOfProtonsC = 1;  // default value for pp collisions
  if (system.EqualTo("PbPb")) {
    NumberOfNucleonsA = 208;
    NumberOfNucleonsC = 208;
    NumberOfProtonsA = 82; // Pb has 82 protons
    NumberOfProtonsC = 82; // Pb has 82 protons
  } else if (system.EqualTo("pp")) {
    NumberOfNucleonsA = 1;
    NumberOfNucleonsC = 1;
    NumberOfProtonsA = 1; // proton has 1 proton
    NumberOfProtonsC = 1; // proton has 1 proton
  } else if (system.EqualTo("XeXe")) {
    NumberOfNucleonsA = 129;
    NumberOfNucleonsC = 129;
    NumberOfProtonsA = 54; // Xe has 54 protons
    NumberOfProtonsC = 54; // Xe has 54 protons
  } else if (system.EqualTo("pPb")) {
    NumberOfNucleonsA = 1;
    NumberOfNucleonsC = 208;
    NumberOfProtonsA = 1;  // proton has 1 proton
    NumberOfProtonsC = 82; // Pb has 82 protons
  } else if (system.EqualTo("Pbp")) {
    NumberOfNucleonsA = 208;
    NumberOfNucleonsC = 1;
    NumberOfProtonsA = 82; // Pb has 82 protons
    NumberOfProtonsC = 1;  // proton has 1 proton
  } else if (system.EqualTo("OO")) {
    NumberOfNucleonsA = 16;
    NumberOfNucleonsC = 16;
    NumberOfProtonsA = 8; // O has 8 protons
    NumberOfProtonsC = 8; // O has 8 protons
  } else if (system.EqualTo("pO")) {
    NumberOfNucleonsA = 1;
    NumberOfNucleonsC = 16;
    NumberOfProtonsA = 1; // proton has 1 proton
    NumberOfProtonsC = 8; // O has 8 protons
  } else if (system.EqualTo("NeNe")) {
    NumberOfNucleonsA = 20;
    NumberOfNucleonsC = 20;
    NumberOfProtonsA = 10; // Ne has 5 protons
    NumberOfProtonsC = 10; // Ne has 5 protons
  }
  // TO Do: add more systems

  // set the beam 4-momentum vectors
  float beamAEnergy = energy / 2.0f * std::sqrt(static_cast<float>(NumberOfProtonsA) * NumberOfProtonsC / NumberOfProtonsC / NumberOfProtonsA); // GeV
  float beamCEnergy = energy / 2.0f * std::sqrt(static_cast<float>(NumberOfProtonsC) * NumberOfProtonsA / NumberOfProtonsA / NumberOfProtonsC); // GeV
  float beamAMomentum = std::sqrt(beamAEnergy * beamAEnergy - NumberOfNucleonsA * NumberOfNucleonsA * MassProton * MassProton);
  float beamCMomentum = std::sqrt(beamCEnergy * beamCEnergy - NumberOfNucleonsC * NumberOfNucleonsC * MassProton * MassProton);
  fgBeamA.SetPxPyPzE(0, 0, beamAMomentum, beamAEnergy);
  fgBeamC.SetPxPyPzE(0, 0, -beamCMomentum, beamCEnergy);
}

//__________________________________________________________________
void VarManager::SetCollisionSystem(o2::parameters::GRPLHCIFData* grplhcif)
{
  //
  // Set the collision system and the center of mass energy from the GRP information
  double beamAEnergy = grplhcif->getBeamEnergyPerNucleonInGeV(o2::constants::lhc::BeamDirection::BeamA);
  double beamCEnergy = grplhcif->getBeamEnergyPerNucleonInGeV(o2::constants::lhc::BeamDirection::BeamC);
  double beamANucleons = grplhcif->getBeamA(o2::constants::lhc::BeamDirection::BeamA);
  double beamCNucleons = grplhcif->getBeamA(o2::constants::lhc::BeamDirection::BeamC);
  double beamAMomentum = std::sqrt(beamAEnergy * beamAEnergy - beamANucleons * beamANucleons * MassProton * MassProton);
  double beamCMomentum = std::sqrt(beamCEnergy * beamCEnergy - beamCNucleons * beamCNucleons * MassProton * MassProton);
  fgBeamA.SetPxPyPzE(0, 0, beamAMomentum, beamAEnergy);
  fgBeamC.SetPxPyPzE(0, 0, -beamCMomentum, beamCEnergy);
}

//__________________________________________________________________
// void VarManager::FillEventDerived(float* values)
// {
//   //
//   // Fill event-wise derived quantities (these are all quantities which can be computed just based on the values already filled in the FillEvent() function)
//   //
// }

//__________________________________________________________________
void VarManager::FillTrackDerived(float* values)
{
  //
  // Fill track-wise derived quantities (these are all quantities which can be computed just based on the values already filled in the FillTrack() function)
  //
  if (fgUsedVars[kP]) {
    values[kP] = values[kPt] * std::cosh(values[kEta]);
  }
}

//__________________________________________________________________
float VarManager::calculateCosPA(const KFParticle& kfp, const KFParticle& PV)
{
  return cpaFromKF(kfp, PV);
}

//__________________________________________________________________
double VarManager::ComputePIDcalibration(int species, double nSigmaValue)
{
  // species: 0 - electron, 1 - pion, 2 - kaon, 3 - proton
  // Depending on the PID calibration type, we use different types of calibration histograms

  if (fgCalibrationType == o2::dqconstants::defaults::TPCPIDCalibrationMeanSigma) {
    // get the calibration histograms
    CalibObjects calibMean = kTPCElectronMean;
    CalibObjects calibSigma = kTPCElectronSigma;
    switch (species) {
      case o2::dqconstants::defaults::PostCalibElectron:
        calibMean = kTPCElectronMean;
        calibSigma = kTPCElectronSigma;
        break;
      case o2::dqconstants::defaults::PostCalibPion:
        calibMean = kTPCPionMean;
        calibSigma = kTPCPionSigma;
        break;
      case o2::dqconstants::defaults::PostCalibKaon:
        calibMean = kTPCKaonMean;
        calibSigma = kTPCKaonSigma;
        break;
      case o2::dqconstants::defaults::PostCalibProton:
        calibMean = kTPCProtonMean;
        calibSigma = kTPCProtonSigma;
        break;
      default:
        LOG(fatal) << "Invalid species for PID calibration: " << species;
        return o2::dqconstants::InvalidValueI; // Return zero if species is invalid
    }

    TH3F* calibMeanHist = dynamic_cast<TH3F*>(fgCalibs[calibMean]);
    TH3F* calibSigmaHist = dynamic_cast<TH3F*>(fgCalibs[calibSigma]);
    if (!calibMeanHist || !calibSigmaHist) {
      LOG(fatal) << "Calibration histograms not found for species: " << species;
      return o2::dqconstants::InvalidValueI; // Return zero if histograms are not found
    }

    // Get the bin indices for the calibration histograms
    int binTPCncls = calibMeanHist->GetXaxis()->FindBin(fgValues[kTPCncls]);
    binTPCncls = (binTPCncls == 0 ? 1 : binTPCncls);
    binTPCncls = (binTPCncls > calibMeanHist->GetXaxis()->GetNbins() ? calibMeanHist->GetXaxis()->GetNbins() : binTPCncls);
    int binPin = calibMeanHist->GetYaxis()->FindBin(fgValues[kPin]);
    binPin = (binPin == 0 ? 1 : binPin);
    binPin = (binPin > calibMeanHist->GetYaxis()->GetNbins() ? calibMeanHist->GetYaxis()->GetNbins() : binPin);
    int binEta = calibMeanHist->GetZaxis()->FindBin(fgValues[kEta]);
    binEta = (binEta == 0 ? 1 : binEta);
    binEta = (binEta > calibMeanHist->GetZaxis()->GetNbins() ? calibMeanHist->GetZaxis()->GetNbins() : binEta);

    double mean = calibMeanHist->GetBinContent(binTPCncls, binPin, binEta);
    double sigma = calibSigmaHist->GetBinContent(binTPCncls, binPin, binEta);
    return (nSigmaValue - mean) / sigma; // Return the calibrated nSigma value
  } else if (fgCalibrationType == o2::dqconstants::defaults::TPCPIDCalibrationMeanSigmaStatus) {
    // get the calibration histograms
    CalibObjects calibMean = kTPCElectronMean;
    CalibObjects calibSigma = kTPCElectronSigma;
    CalibObjects calibStatus = kTPCElectronStatus;
    switch (species) {
      case o2::dqconstants::defaults::PostCalibElectron:
        calibMean = kTPCElectronMean;
        calibSigma = kTPCElectronSigma;
        calibStatus = kTPCElectronStatus;
        break;
      case o2::dqconstants::defaults::PostCalibPion:
        calibMean = kTPCPionMean;
        calibSigma = kTPCPionSigma;
        calibStatus = kTPCPionStatus;
        break;
      case o2::dqconstants::defaults::PostCalibKaon:
        calibMean = kTPCKaonMean;
        calibSigma = kTPCKaonSigma;
        calibStatus = kTPCKaonStatus;
        break;
      case o2::dqconstants::defaults::PostCalibProton:
        calibMean = kTPCProtonMean;
        calibSigma = kTPCProtonSigma;
        calibStatus = kTPCProtonStatus;
        break;
      default:
        LOG(fatal) << "Invalid species for PID calibration: " << species;
        return o2::dqconstants::InvalidValueI; // Return zero if species is invalid
    }

    THnF* calibMeanHist = dynamic_cast<THnF*>(fgCalibs[calibMean]);
    THnF* calibSigmaHist = dynamic_cast<THnF*>(fgCalibs[calibSigma]);
    THnF* calibStatusHist = dynamic_cast<THnF*>(fgCalibs[calibStatus]);
    if (!calibMeanHist || !calibSigmaHist || !calibStatusHist) {
      LOG(fatal) << "Calibration histograms not found for species: " << species;
      return o2::dqconstants::InvalidValueI; // Return zero if histograms are not found
    }

    // Get the bin indices for the calibration histograms
    int binEta = calibMeanHist->GetAxis(0)->FindBin(fgValues[kEta]);
    binEta = (binEta == 0 ? 1 : binEta);
    binEta = (binEta > calibMeanHist->GetAxis(0)->GetNbins() ? calibMeanHist->GetAxis(0)->GetNbins() : binEta);
    int binNpv = calibMeanHist->GetAxis(1)->FindBin(fgValues[kVtxNcontribReal]);
    binNpv = (binNpv == 0 ? 1 : binNpv);
    binNpv = (binNpv > calibMeanHist->GetAxis(1)->GetNbins() ? calibMeanHist->GetAxis(1)->GetNbins() : binNpv);
    int binNlong = calibMeanHist->GetAxis(2)->FindBin(fgValues[kNTPCcontribLongA]);
    binNlong = (binNlong == 0 ? 1 : binNlong);
    binNlong = (binNlong > calibMeanHist->GetAxis(2)->GetNbins() ? calibMeanHist->GetAxis(2)->GetNbins() : binNlong);
    int binTlong = calibMeanHist->GetAxis(3)->FindBin(fgValues[kNTPCmedianTimeLongA]);
    binTlong = (binTlong == 0 ? 1 : binTlong);
    binTlong = (binTlong > calibMeanHist->GetAxis(3)->GetNbins() ? calibMeanHist->GetAxis(3)->GetNbins() : binTlong);

    std::array<int, 4> bin{binEta, binNpv, binNlong, binTlong};
    int status = static_cast<int>(calibStatusHist->GetBinContent(bin.data()));
    double mean = calibMeanHist->GetBinContent(bin.data());
    double sigma = calibSigmaHist->GetBinContent(bin.data());
    switch (status) {
      case 0:
        // good calibration, return the calibrated nSigma value
        return (nSigmaValue - mean) / sigma;
        break;
      case 1:
      case 4:
        // calibration not valid or interpolation failed, return the original nSigma value
        return nSigmaValue;
        break;
      case 2: // calibration constant has poor stat uncertainty, consider the user option for what to do
      case 3:
        // calibration constants have been interpolated
        if (fgUseInterpolatedCalibration) {
          return (nSigmaValue - mean) / sigma;
        } else {
          // return the original nSigma value
          return nSigmaValue;
        }
        break;
      default:
        return nSigmaValue; // unknown status, return the original nSigma value
        break;
    }
  } else {
    // unknown calibration type, return the original nSigma value
    LOG(fatal) << "Unknown calibration type: " << fgCalibrationType;
    return nSigmaValue; // Return the original nSigma value
  }
}

//__________________________________________________________________
void VarManager::SetEfficiencyObject(int efficiencyType, TObject* obj)
{
  // check the type of the efficiency object and set it accordingly
  if (efficiencyType >= kNEfficiencyTypes || efficiencyType < 0) {
    LOG(warning) << "SetEfficiencyObject: unknown efficiency type " << efficiencyType;
    return;
  }

  // set the efficiency type
  fgEfficiencyType = efficiencyType;
  // set the efficiency object
  fgEfficiencyHist = obj;
}

void VarManager::FillEfficiency(float* values)
{
  // depending on the efficiency type, we use different types of efficiency histograms and different variables to get the efficiency value
  if (!values) {
    values = fgValues;
  }

  if (fgEfficiencyType == kNone) {
    values[kPairEfficiency] = 1.0; // if no efficiency is to be applied, set the efficiency value to 1
    values[kPairWeight] = 1.0;     // set the weight to 1
  } else if (fgEfficiencyType == kPairPtCentFT0cCosThetaStarFT0c) {
    if (!fgEfficiencyHist) {
      LOG(fatal) << "efficiency histogram not set";
      return;
    }
    TH3F* efficiencyHist = dynamic_cast<TH3F*>(fgEfficiencyHist);
    // Get the bin indices for the efficiency histogram
    int binPt = efficiencyHist->GetXaxis()->FindBin(values[kPt]);
    binPt = (binPt == 0 ? 1 : binPt);
    binPt = (binPt > efficiencyHist->GetXaxis()->GetNbins() ? efficiencyHist->GetXaxis()->GetNbins() : binPt);
    int binCent = efficiencyHist->GetYaxis()->FindBin(values[kCentFT0C]);
    binCent = (binCent == 0 ? 1 : binCent);
    binCent = (binCent > efficiencyHist->GetYaxis()->GetNbins() ? efficiencyHist->GetYaxis()->GetNbins() : binCent);
    int binCosThetaStarFT0c = efficiencyHist->GetZaxis()->FindBin(values[kCosThetaStarFT0C]);
    binCosThetaStarFT0c = (binCosThetaStarFT0c == 0 ? 1 : binCosThetaStarFT0c);
    binCosThetaStarFT0c = (binCosThetaStarFT0c > efficiencyHist->GetZaxis()->GetNbins() ? efficiencyHist->GetZaxis()->GetNbins() : binCosThetaStarFT0c);

    // get the efficiency value from the histogram
    values[kPairEfficiency] = efficiencyHist->GetBinContent(binPt, binCent, binCosThetaStarFT0c);
    values[kPairWeight] = 1.0 / (values[kPairEfficiency] > 0 ? values[kPairEfficiency] : 1.0); // set the weight as the inverse of the efficiency, but avoid division by zero
  } else if (fgEfficiencyType == kPairPtCentFT0cCosThetaStarRandom) {
    if (!fgEfficiencyHist) {
      LOG(fatal) << "efficiency histogram not set";
      return;
    }
    TH3F* efficiencyHist = dynamic_cast<TH3F*>(fgEfficiencyHist);
    // Get the bin indices for the efficiency histogram
    int binPt = efficiencyHist->GetXaxis()->FindBin(values[kPt]);
    binPt = (binPt == 0 ? 1 : binPt);
    binPt = (binPt > efficiencyHist->GetXaxis()->GetNbins() ? efficiencyHist->GetXaxis()->GetNbins() : binPt);
    int binCent = efficiencyHist->GetYaxis()->FindBin(values[kCentFT0C]);
    binCent = (binCent == 0 ? 1 : binCent);
    binCent = (binCent > efficiencyHist->GetYaxis()->GetNbins() ? efficiencyHist->GetYaxis()->GetNbins() : binCent);
    int binCosThetaStarRandom = efficiencyHist->GetZaxis()->FindBin(values[kCosThetaStarRandom]);
    binCosThetaStarRandom = (binCosThetaStarRandom == 0 ? 1 : binCosThetaStarRandom);
    binCosThetaStarRandom = (binCosThetaStarRandom > efficiencyHist->GetZaxis()->GetNbins() ? efficiencyHist->GetZaxis()->GetNbins() : binCosThetaStarRandom);

    // get the efficiency value from the histogram
    values[kPairEfficiency] = efficiencyHist->GetBinContent(binPt, binCent, binCosThetaStarRandom);
    values[kPairWeight] = 1.0 / (values[kPairEfficiency] > 0 ? values[kPairEfficiency] : 1.0); // set the weight as the inverse of the efficiency, but avoid division by zero
  } else if (fgEfficiencyType == kLegEtaCentFT0C) {
    if (!fgEfficiencyHist) {
      LOG(fatal) << "efficiency histogram not set";
      return;
    }
    TH2F* efficiencyHist = dynamic_cast<TH2F*>(fgEfficiencyHist);
    // Get the bin indices for the efficiency histogram
    int binLegEta1 = efficiencyHist->GetXaxis()->FindBin(values[kEta1]);
    binLegEta1 = (binLegEta1 == 0 ? 1 : binLegEta1);
    binLegEta1 = (binLegEta1 > efficiencyHist->GetXaxis()->GetNbins() ? efficiencyHist->GetXaxis()->GetNbins() : binLegEta1);
    int binLegEta2 = efficiencyHist->GetXaxis()->FindBin(values[kEta2]);
    binLegEta2 = (binLegEta2 == 0 ? 1 : binLegEta2);
    binLegEta2 = (binLegEta2 > efficiencyHist->GetXaxis()->GetNbins() ? efficiencyHist->GetXaxis()->GetNbins() : binLegEta2);
    int binCent = efficiencyHist->GetYaxis()->FindBin(values[kCentFT0C]);
    binCent = (binCent == 0 ? 1 : binCent);
    binCent = (binCent > efficiencyHist->GetYaxis()->GetNbins() ? efficiencyHist->GetYaxis()->GetNbins() : binCent);

    // get the efficiency value from the histogram
    values[kPairEfficiency] = efficiencyHist->GetBinContent(binLegEta1, binCent) * efficiencyHist->GetBinContent(binLegEta2, binCent);
    values[kPairWeight] = 1.0 / (values[kPairEfficiency] > 0 ? values[kPairEfficiency] : 1.0); // set the weight as the inverse of the efficiency, but avoid division by zero
  } else {
    LOG(warning) << "FillEfficiency: unknown efficiency type " << fgEfficiencyType << ", using default efficiency = 1";
    values[kPairEfficiency] = 1;
    values[kPairWeight] = 1;
  }
}

void VarManager::SetPhiMap(TObject* hposi, TObject* hnega, bool option)
{
  fgPosiPhiMap = hposi;
  fgNegaPhiMap = hnega;
  fgUsePhiCorrection = option;
}

double VarManager::SampleRotationPhi(double pt, double eta, int charge)
{
  // each type only alarm once
  static bool warnedEmptyPhi = false;

  if (!fgUsePhiCorrection) {
    return gRandom->Uniform(0., o2::constants::math::TwoPI);
  } else {

    TH3D* hMap = nullptr;
    if (charge > 0) {
      hMap = dynamic_cast<TH3D*>(fgPosiPhiMap);
    } else {
      hMap = dynamic_cast<TH3D*>(fgNegaPhiMap);
    }

    if (!hMap) {
      LOGF(fatal, "Phi map is not a TH3D");
    }
    // TH3 axes: X=pT, Y=phi, Z=eta
    int ptBin = hMap->GetXaxis()->FindBin(pt);
    int etaBin = hMap->GetZaxis()->FindBin(eta);

    ptBin = std::clamp(ptBin, 1, hMap->GetNbinsX());
    etaBin = std::clamp(etaBin, 1, hMap->GetNbinsZ());

    TH1D* hPhi = hMap->ProjectionY(
      Form("hTRPhi_tmp_charge%d_ptbin%d_etabin%d",
           charge, ptBin, etaBin),
      ptBin,
      ptBin,
      etaBin,
      etaBin);

    if (!hPhi || hPhi->Integral(1, hPhi->GetNbinsX()) <= 0.) {
      if (!warnedEmptyPhi) {
        LOGF(warn,
             "Empty phi distribution for "
             "pt=%f, eta=%f, charge=%d, ptBin=%d, etaBin=%d. "
             "Falling back to uniform phi sampling.",
             pt,
             eta,
             charge,
             ptBin,
             etaBin);

        warnedEmptyPhi = true;
      }

      delete hPhi;

      return gRandom->Uniform(0., o2::constants::math::TwoPI);
    }

    const double phi = RecoDecay::constrainAngle(hPhi->GetRandom());

    delete hPhi;
    return phi;
  }
}

//__________________________________________________________________
std::tuple<float, float, float, float, float> VarManager::BimodalityCoefficientUnbinned(const std::vector<float>& data)
{
  // Bimodality coefficient = (skewness^2 + 1) / kurtosis
  // return a tuple including the coefficient, mean, RMS, skewness, and kurtosis
  size_t n = data.size();
  if (n < o2::dqconstants::defaults::BimodalMinDataSize) {
    return std::make_tuple(-1.0, -1.0, -1.0, -1.0, -1.0);
  }
  float mean = std::accumulate(data.begin(), data.end(), 0.0) / n;

  float m2 = 0.0, m3 = 0.0, m4 = 0.0;
  for (const float& x : data) {
    const float diff = x - mean;
    const float diff2 = diff * diff;
    m2 += diff2;
    m3 += diff2 * diff;
    m4 += diff2 * diff2;
  }

  m2 /= n;
  m3 /= n;
  m4 /= n;

  if (m2 == 0.0) {
    return std::make_tuple(-1.0, -1.0, -1.0, -1.0, -1.0);
  }

  float stddev = std::sqrt(m2);
  float skewness = m3 / (stddev * stddev * stddev);
  float kurtosis = m4 / (m2 * m2);

  return std::make_tuple((skewness * skewness + 1.0) / kurtosis, mean, stddev, skewness, kurtosis);
}

std::tuple<float, float, float, float, float, int> VarManager::BimodalityCoefficientAndNPeaks(const std::vector<float>& data, float binWidth, int trim, float min, float max)
{
  // Bimodality coefficient = (skewness^2 + 1) / kurtosis
  // return a tuple including the coefficient, mean, RMS, skewness, and kurtosis

  // if the binWidth is < 0, use the unbinned calculation
  if (binWidth < 0) {
    // get the tuple from the unbinned calculation
    auto result = BimodalityCoefficientUnbinned(data);
    return std::make_tuple(std::get<0>(result), std::get<1>(result), std::get<2>(result), std::get<3>(result), std::get<4>(result), -1);
  }

  // bin the data and put it in a vector
  int nBins = static_cast<int>((max - min) / binWidth);
  std::vector<int> counts(nBins, 0.0);

  for (const float& x : data) {
    if (x < min || x >= max) {
      continue; // skip out-of-range values
    }
    int bin = static_cast<int>((x - min) / binWidth);
    if (bin >= 0 && bin < nBins) {
      counts[bin]++;
    }
  }

  // trim the distribution if requested, by requiring a minimum of "trim" counts in each bin
  if (trim > 0) {
    for (int i = 0; i < nBins; ++i) {
      // if the count in the bin is less than the trim value, set it to zero
      if (counts[i] < trim) {
        // set the count to zero only if this is an isolated bin,
        // i.e. if this count belongs to a peak, we want to keep it even if it has counts below the trim limit, as long as the whole peak is not below the trim limit
        // check the previous bins until we find an empty bin or we reach the beginning of the histogram
        int localPeakCount = counts[i];
        for (int j = i - 1; j >= 0; --j) {
          if (counts[j] == 0) {
            break;
          }
          localPeakCount += counts[j];
        }
        // check the next bins until we find an empty bin or we reach the end of the histogram
        for (int j = i + 1; j < nBins; ++j) {
          if (counts[j] == 0) {
            break;
          }
          localPeakCount += counts[j];
        }
        if (localPeakCount < trim) {
          counts[i] = 0;
        }
      }
    }
  }
  if (trim < 0) {
    // if trim is negative, then we remove all counts belonging to local peaks with an integrated count below 1/abs(trim)
    for (int i = 0; i < nBins; ++i) {
      if (counts[i] == 0) {
        continue; // skip empty bins
      }
      // check the previous bins until we find an empty bin or we reach the beginning of the histogram
      int localPeakCount = counts[i];
      for (int j = i - 1; j >= 0; --j) {
        if (counts[j] == 0) {
          break;
        }
        localPeakCount += counts[j];
      }
      // check the next bins until we find an empty bin or we reach the end of the histogram
      for (int j = i + 1; j < nBins; ++j) {
        if (counts[j] == 0) {
          break;
        }
        localPeakCount += counts[j];
      }
      if (localPeakCount < (1.0 / std::abs(trim)) * data.size()) {
        // set all bins belonging to this local peak to zero
        for (int j = i; j >= 0; --j) {
          if (counts[j] == 0) {
            break;
          }
          counts[j] = 0;
        }
        for (int j = i + 1; j < nBins; ++j) {
          if (counts[j] == 0) {
            break;
          }
          counts[j] = 0;
        }
      }
    }
  }

  // count the number of peaks
  int nPeaks = 0;
  bool inPeak = false;
  for (int i = 0; i < nBins; ++i) {
    if (counts[i] > 0) {
      if (!inPeak) {
        inPeak = true;
        nPeaks++;
      }
    } else {
      inPeak = false;
    }
  }

  // first compute the mean
  float mean = 0.0;
  float totalCounts = 0.0;
  for (int i = 0; i < nBins; ++i) {
    float binCenter = min + (i + 0.5) * binWidth;
    mean += counts[i] * binCenter;
    totalCounts += counts[i];
  }

  if (totalCounts == 0) {
    return std::make_tuple(-1.0, -1.0, -1.0, -1.0, -1.0, nPeaks);
  }
  mean /= totalCounts;

  // then compute the second, third, and fourth central moments
  float m2 = 0.0, m3 = 0.0, m4 = 0.0;
  for (int i = 0; i < nBins; ++i) {
    if (counts[i] == 0) {
      continue; // skip empty bins
    }
    const float binCenter = min + (i + 0.5f) * binWidth;
    const float diff = binCenter - mean;
    const float diff2 = diff * diff;
    m2 += counts[i] * diff2;
    m3 += counts[i] * diff2 * diff;
    m4 += counts[i] * diff2 * diff2;
  }

  m2 /= totalCounts;
  m3 /= totalCounts;
  m4 /= totalCounts;

  if (m2 == 0.0) {
    return std::make_tuple(-1.0, -1.0, -1.0, -1.0, -1.0, nPeaks);
  }

  float stddev = std::sqrt(m2);
  float skewness = m3 / (stddev * stddev * stddev);
  float kurtosis = m4 / (m2 * m2); // Pearson's kurtosis, not excess

  return std::make_tuple((skewness * skewness + 1.0) / kurtosis, mean, stddev, skewness, kurtosis, nPeaks);
}

//__________________________________________________________________
void VarManager::SetDefaultVarNames()
{
  //
  // Set default variable names
  //
  for (int ivar = 0; ivar < kNVars; ++ivar) {
    fgVariableNames[ivar] = "DEFAULT NOT DEFINED";
    fgVariableUnits[ivar] = "n/a";
  }

  fgVariableNames[kRunNo] = "Run number";
  fgVariableUnits[kRunNo] = "";
  fgVariableNames[kTFNBCs] = "Number of bunch crossings per TF";
  fgVariableUnits[kTFNBCs] = "";
  fgVariableNames[kTFNCollisions] = "Number of collisions per TF";
  fgVariableUnits[kTFNCollisions] = "";
  fgVariableNames[kTFNMCCollisions] = "Number of MC collisions per TF";
  fgVariableUnits[kTFNMCCollisions] = "";
  fgVariableNames[kTFNTracks] = "Number of tracks per TF";
  fgVariableUnits[kTFNTracks] = "";
  fgVariableNames[kTFNMuons] = "Number of muons per TF";
  fgVariableUnits[kTFNMuons] = "";
  fgVariableNames[kTFNMFTs] = "Number of MFT tracks per TF";
  fgVariableUnits[kTFNMFTs] = "";
  fgVariableNames[kBC] = "Bunch crossing";
  fgVariableUnits[kBC] = "";
  fgVariableNames[kTimeFromSOR] = "time since SOR";
  fgVariableUnits[kTimeFromSOR] = "min.";
  fgVariableNames[kBCOrbit] = "Bunch crossing";
  fgVariableUnits[kBCOrbit] = "";
  fgVariableNames[kCollisionRandom] = "Random number (collision-level)";
  fgVariableUnits[kCollisionRandom] = "";
  fgVariableNames[kIsPhysicsSelection] = "Physics selection";
  fgVariableUnits[kIsPhysicsSelection] = "";
  fgVariableNames[kIsRCTSelected] = "RCT selected";
  fgVariableUnits[kIsRCTSelected] = "";
  fgVariableNames[kVtxX] = "Vtx X ";
  fgVariableUnits[kVtxX] = "cm";
  fgVariableNames[kVtxY] = "Vtx Y ";
  fgVariableUnits[kVtxY] = "cm";
  fgVariableNames[kVtxZ] = "Vtx Z ";
  fgVariableUnits[kVtxZ] = "cm";
  fgVariableNames[kCollisionTime] = "collision time wrt BC";
  fgVariableUnits[kCollisionTime] = "ns";
  fgVariableNames[kCollisionTimeRes] = "collision time resolution";
  fgVariableUnits[kCollisionTimeRes] = "ns";
  fgVariableNames[kVtxNcontrib] = "Vtx contrib.";
  fgVariableUnits[kVtxNcontrib] = "";
  fgVariableNames[kVtxNcontribReal] = "Real Vtx contrib.";
  fgVariableUnits[kVtxNcontribReal] = "";
  fgVariableNames[kMultNtrkGlobal] = "Global tracks";
  fgVariableUnits[kMultNtrkGlobal] = "";
  fgVariableNames[kMultCorrelationSigma] = "(N_{trk} - #mu(N_{PV}))/#sigma(N_{PV})";
  fgVariableUnits[kMultCorrelationSigma] = "";
  fgVariableNames[kVtxCovXX] = "Vtx covXX";
  fgVariableUnits[kVtxCovXX] = "cm";
  fgVariableNames[kVtxCovXY] = "Vtx covXY";
  fgVariableUnits[kVtxCovXY] = "cm";
  fgVariableNames[kVtxCovXZ] = "Vtx covXZ";
  fgVariableUnits[kVtxCovXZ] = "cm";
  fgVariableNames[kVtxCovYY] = "Vtx covYY";
  fgVariableUnits[kVtxCovYY] = "cm";
  fgVariableNames[kVtxCovYZ] = "Vtx covYZ";
  fgVariableUnits[kVtxCovYZ] = "cm";
  fgVariableNames[kVtxCovZZ] = "Vtx covZZ";
  fgVariableUnits[kVtxCovZZ] = "cm";
  fgVariableNames[kVtxChi2] = "Vtx chi2";
  fgVariableUnits[kVtxChi2] = "";
  fgVariableNames[kCentVZERO] = "Centrality VZERO";
  fgVariableUnits[kCentVZERO] = "%";
  fgVariableNames[kCentFT0C] = "Centrality FT0C";
  fgVariableUnits[kCentFT0C] = "%";
  fgVariableNames[kCentFT0A] = "Centrality FT0A";
  fgVariableUnits[kCentFT0A] = "%";
  fgVariableNames[kCentFT0M] = "Centrality FT0M";
  fgVariableUnits[kCentFT0M] = "%";
  fgVariableNames[kMultTPC] = "Multiplicity TPC";
  fgVariableUnits[kMultTPC] = "";
  fgVariableNames[kMultFV0A] = "Multiplicity FV0A";
  fgVariableUnits[kMultFV0A] = "";
  fgVariableNames[kMultFV0C] = "Multiplicity FV0C";
  fgVariableUnits[kMultFV0C] = "";
  fgVariableNames[kMultFT0A] = "Multiplicity FT0A";
  fgVariableUnits[kMultFT0A] = "";
  fgVariableNames[kMultFT0C] = "Multiplicity FT0C";
  fgVariableUnits[kMultFT0C] = "";
  fgVariableNames[kMultFDDA] = "Multiplicity FDDA";
  fgVariableUnits[kMultFDDA] = "";
  fgVariableNames[kMultFDDC] = "Multiplicity FDDC";
  fgVariableUnits[kMultFDDC] = "";
  fgVariableNames[kMultZNA] = "Multiplicity ZNA";
  fgVariableUnits[kMultZNA] = "";
  fgVariableNames[kMultZNC] = "Multiplicity ZNC";
  fgVariableUnits[kMultZNC] = "";
  fgVariableNames[kMultTracklets] = "Multiplicity Tracklets";
  fgVariableUnits[kMultTracklets] = "";
  fgVariableNames[kMultDimuons] = "Multiplicity Dimuons Unlike Sign";
  fgVariableUnits[kMultDimuons] = "";
  fgVariableNames[kMultDimuonsME] = "Multiplicity Dimuons Unlike Sign Mixed Events";
  fgVariableUnits[kMultDimuonsME] = "";
  fgVariableNames[kCentFT0C] = "Centrality FT0C";
  fgVariableUnits[kCentFT0C] = "%";
  fgVariableNames[kMCEventGeneratorId] = "MC Generator ID";
  fgVariableNames[kMCEventSubGeneratorId] = "MC SubGenerator ID";
  fgVariableNames[kMCVtxX] = "MC Vtx X";
  fgVariableNames[kMCVtxY] = "MC Vtx Y";
  fgVariableNames[kMCVtxZ] = "MC Vtx Z";
  fgVariableNames[kVtxDeltaX] = "MC Vtx X - Reco Vtx X";
  fgVariableNames[kVtxDeltaY] = "MC Vtx Y - Reco Vtx Y";
  fgVariableNames[kVtxDeltaZ] = "MC Vtx Z - Reco Vtx Z";
  fgVariableNames[kVtxDeltaXYZ] = "MC Vtx XYZ - Reco Vtx XYZ";
  fgVariableNames[kVtxMatchChi2] = "Vtx match chi2";
  fgVariableNames[kMCEventTime] = "MC event time";
  fgVariableNames[kMCEventWeight] = "MC event weight";
  fgVariableNames[kMCEventImpParam] = "MC impact parameter";
  fgVariableNames[kMCEventPlaneAngle] = "MC event plane angle";
  fgVariableNames[kMCEventCentrFT0C] = "MC Centrality FT0C";
  fgVariableNames[kMultMCNParticlesEta05] = "MC Multiplicity Central Barrel for |eta| < 0.5";
  fgVariableNames[kMultMCNParticlesEta08] = "MC Multiplicity Central Barrel for |eta| < 0.8";
  fgVariableNames[kMultMCNParticlesEta10] = "MC Multiplicity Central Barrel for |eta| < 1.0";
  fgVariableNames[kMultMCGlobalParticles] = "MC Multiplicity corresponding to global track definition";
  fgVariableUnits[kMCEventGeneratorId] = "";
  fgVariableUnits[kMCEventSubGeneratorId] = "";
  fgVariableUnits[kMCVtxX] = "cm";
  fgVariableUnits[kMCVtxY] = "cm";
  fgVariableUnits[kMCVtxZ] = "cm";
  fgVariableUnits[kVtxDeltaX] = "cm";
  fgVariableUnits[kVtxDeltaY] = "cm";
  fgVariableUnits[kVtxDeltaZ] = "cm";
  fgVariableUnits[kVtxDeltaXYZ] = "cm";
  fgVariableUnits[kVtxMatchChi2] = "";
  fgVariableUnits[kMCEventTime] = ""; // TODO: add proper unit
  fgVariableUnits[kMCEventWeight] = "";
  fgVariableUnits[kMCEventImpParam] = "b";
  fgVariableUnits[kMCEventPlaneAngle] = "";
  fgVariableUnits[kMCEventCentrFT0C] = "%";
  fgVariableUnits[kMultMCNParticlesEta05] = "Multiplicity_eta05";
  fgVariableUnits[kMultMCNParticlesEta08] = "Multiplicity_eta08";
  fgVariableUnits[kMultMCNParticlesEta10] = "Multiplicity_eta10";
  fgVariableUnits[kMultMCGlobalParticles] = "Multiplicity_globalTrk";
  fgVariableNames[kTwoEvPosZ1] = "vtx-z_{1}";
  fgVariableUnits[kTwoEvPosZ1] = "cm";
  fgVariableNames[kTwoEvPosZ2] = "vtx-z_{2}";
  fgVariableUnits[kTwoEvPosZ2] = "cm";
  fgVariableNames[kTwoEvPosR1] = "vtx-R_{1}";
  fgVariableUnits[kTwoEvPosR1] = "cm";
  fgVariableNames[kTwoEvPosR2] = "vtx-R_{2}";
  fgVariableUnits[kTwoEvPosR2] = "cm";
  fgVariableNames[kTwoEvDeltaZ] = "#Delta_{z}";
  fgVariableUnits[kTwoEvDeltaZ] = "cm";
  fgVariableNames[kTwoEvDeltaR] = "#Delta_{R}";
  fgVariableUnits[kTwoEvDeltaR] = "cm";
  fgVariableNames[kTwoEvDeltaX] = "#Delta_{x}";
  fgVariableUnits[kTwoEvDeltaX] = "cm";
  fgVariableNames[kTwoEvDeltaY] = "#Delta_{y}";
  fgVariableUnits[kTwoEvDeltaY] = "cm";
  fgVariableNames[kTwoEvPVcontrib1] = "n.contrib 1";
  fgVariableUnits[kTwoEvPVcontrib1] = "";
  fgVariableNames[kTwoEvPVcontrib2] = "n.contrib 2";
  fgVariableUnits[kTwoEvPVcontrib2] = "";
  fgVariableNames[kEnergyCommonZNA] = "ZNA common energy";
  fgVariableUnits[kEnergyCommonZNA] = "";
  fgVariableNames[kEnergyCommonZNC] = "ZNC common energy";
  fgVariableUnits[kEnergyCommonZNC] = "";
  fgVariableNames[kEnergyCommonZPA] = "ZPA common energy";
  fgVariableUnits[kEnergyCommonZPA] = "";
  fgVariableNames[kEnergyCommonZPC] = "ZPC common energy";
  fgVariableUnits[kEnergyCommonZPC] = "";
  fgVariableNames[kTimeZNA] = "ZNA time";
  fgVariableUnits[kTimeZNA] = "";
  fgVariableNames[kTimeZNC] = "ZNC time";
  fgVariableUnits[kTimeZNC] = "";
  fgVariableNames[kTimeZPA] = "ZPA time";
  fgVariableUnits[kTimeZPA] = "";
  fgVariableNames[kTimeZPC] = "ZPC time";
  fgVariableUnits[kTimeZPC] = "";
  fgVariableNames[kMultNTracksHasITS] = "#tracks in PV with ITS";
  fgVariableUnits[kMultNTracksHasITS] = "";
  fgVariableNames[kMultNTracksHasTPC] = "#tracks in PV with TPC";
  fgVariableUnits[kMultNTracksHasTPC] = "";
  fgVariableNames[kMultNTracksHasTOF] = "#tracks in PV with TOF";
  fgVariableUnits[kMultNTracksHasTOF] = "";
  fgVariableNames[kMultNTracksHasTRD] = "#tracks in PV with TRD";
  fgVariableUnits[kMultNTracksHasTRD] = "";
  fgVariableNames[kMultNTracksITSOnly] = "# ITS only tracks in PV";
  fgVariableUnits[kMultNTracksITSOnly] = "";
  fgVariableNames[kMultNTracksTPCOnly] = "# TPC only tracks in PV";
  fgVariableUnits[kMultNTracksTPCOnly] = "";
  fgVariableNames[kMultNTracksITSTPC] = "# ITS-TPC tracks in PV";
  fgVariableUnits[kMultNTracksITSTPC] = "";
  fgVariableNames[kMultNTracksPVeta1] = "# Mult Tracks PV |#eta| < 1";
  fgVariableUnits[kMultNTracksPVeta1] = "";
  fgVariableNames[kMultNTracksPVetaHalf] = "# Mult Tracks PV |#eta| < 0.5";
  fgVariableUnits[kMultNTracksPVetaHalf] = "";
  fgVariableNames[kTrackOccupancyInTimeRange] = "track occupancy in TPC drift time (PV tracks)";
  fgVariableUnits[kTrackOccupancyInTimeRange] = "";
  fgVariableNames[kFT0COccupancyInTimeRange] = "FT0C occupancy";
  fgVariableUnits[kFT0COccupancyInTimeRange] = "";
  fgVariableNames[kNoCollInTimeRangeStandard] = "track occupancy in TPC drift standart time";
  fgVariableUnits[kNoCollInTimeRangeStandard] = "";
  fgVariableNames[kMultAllTracksITSTPC] = "# ITS-TPC tracks";
  fgVariableUnits[kMultAllTracksITSTPC] = "";
  fgVariableNames[kMultAllTracksTPCOnly] = "# TPC only tracks";
  fgVariableUnits[kMultAllTracksTPCOnly] = "";
  fgVariableNames[kNTPCpileupContribA] = "# TPC pileup contributors on A side";
  fgVariableUnits[kNTPCpileupContribA] = "";
  fgVariableNames[kNTPCpileupContribC] = "# TPC pileup contributors on C side";
  fgVariableUnits[kNTPCpileupContribC] = "";
  fgVariableNames[kNTPCpileupZA] = "# TPC pileup mean-Z on A side";
  fgVariableUnits[kNTPCpileupZA] = "";
  fgVariableNames[kNTPCpileupZC] = "# TPC pileup mean-Z on C side";
  fgVariableUnits[kNTPCpileupZC] = "";
  fgVariableNames[kNTPCtracksInPast] = "# TPC tracks in past";
  fgVariableUnits[kNTPCtracksInPast] = "";
  fgVariableNames[kNTPCtracksInFuture] = "# TPC tracks in future";
  fgVariableUnits[kNTPCtracksInFuture] = "";
  fgVariableNames[kNTPCcontribLongA] = "# TPC-A pileup, long time range";
  fgVariableUnits[kNTPCcontribLongA] = "";
  fgVariableNames[kNTPCcontribLongC] = "# TPC-C pileup, long time range";
  fgVariableUnits[kNTPCcontribLongC] = "";
  fgVariableNames[kNTPCmeanTimeLongA] = "# TPC-A pileup mean time, long time range";
  fgVariableUnits[kNTPCmeanTimeLongA] = "#mu s";
  fgVariableNames[kNTPCmeanTimeLongC] = "# TPC-C pileup mean time, long time range";
  fgVariableUnits[kNTPCmeanTimeLongC] = "#mu s";
  fgVariableNames[kNTPCmedianTimeLongA] = "# TPC-A pileup median time, long time range";
  fgVariableUnits[kNTPCmedianTimeLongA] = "#mu s";
  fgVariableNames[kNTPCmedianTimeLongC] = "# TPC-C pileup median time, long time range";
  fgVariableUnits[kNTPCmedianTimeLongC] = "#mu s";
  fgVariableNames[kNTPCcontribShortA] = "# TPC-A pileup, short time range";
  fgVariableUnits[kNTPCcontribShortA] = "";
  fgVariableNames[kNTPCcontribShortC] = "# TPC-C pileup, short time range";
  fgVariableUnits[kNTPCcontribShortC] = "";
  fgVariableNames[kNTPCmeanTimeShortA] = "# TPC-A pileup mean time, short time range";
  fgVariableUnits[kNTPCmeanTimeShortA] = "#mu s";
  fgVariableNames[kNTPCmeanTimeShortC] = "# TPC-C pileup mean time, short time range";
  fgVariableUnits[kNTPCmeanTimeShortC] = "#mu s";
  fgVariableNames[kNTPCmedianTimeShortA] = "# TPC-A pileup median time, short time range";
  fgVariableUnits[kNTPCmedianTimeShortA] = "#mu s";
  fgVariableNames[kNTPCmedianTimeShortC] = "# TPC-C pileup median time, short time range";
  fgVariableUnits[kNTPCmedianTimeShortC] = "#mu s";
  fgVariableNames[kTagHasCollisionInITSROF] = "Has collision in ITS-ROF";
  fgVariableNames[kTagHasCollisionInPreviousITSROF] = "Has collision in previous ITS-ROF";
  fgVariableNames[kTagHasCollisionInNextITSROF] = "Has collision in next ITS-ROF";
  fgVariableNames[kTagHasHadronicCollisionInITSROF] = "Has hadronic collision in ITS-ROF";
  fgVariableNames[kTagHasHadronicCollisionInPreviousITSROF] = "Has hadronic collision in previous ITS-ROF";
  fgVariableNames[kTagHasHadronicCollisionInNextITSROF] = "Has hadronic collision in next ITS-ROF";
  fgVariableUnits[kTagHasCollisionInITSROF] = "";
  fgVariableUnits[kTagHasCollisionInPreviousITSROF] = "";
  fgVariableUnits[kTagHasCollisionInNextITSROF] = "";
  fgVariableUnits[kTagHasHadronicCollisionInITSROF] = "";
  fgVariableUnits[kTagHasHadronicCollisionInPreviousITSROF] = "";
  fgVariableUnits[kTagHasHadronicCollisionInNextITSROF] = "";
  fgVariableNames[kDCAzBimodalityCoefficient] = "Unbinned Bimodality Coeff of DCAz distribution";
  fgVariableUnits[kDCAzBimodalityCoefficient] = "";
  fgVariableNames[kDCAzBimodalityCoefficientBinned] = "Binned Bimodality Coeff of DCAz distribution";
  fgVariableUnits[kDCAzBimodalityCoefficientBinned] = "";
  fgVariableNames[kDCAzBimodalityCoefficientBinnedTrimmed1] = "Binned Bimodality Coeff of DCAz distribution (trimmed 1)";
  fgVariableUnits[kDCAzBimodalityCoefficientBinnedTrimmed1] = "";
  fgVariableNames[kDCAzBimodalityCoefficientBinnedTrimmed2] = "Binned Bimodality Coeff of DCAz distribution (trimmed 2)";
  fgVariableUnits[kDCAzBimodalityCoefficientBinnedTrimmed2] = "";
  fgVariableNames[kDCAzBimodalityCoefficientBinnedTrimmed3] = "Binned Bimodality Coeff of DCAz distribution (trimmed 3)";
  fgVariableUnits[kDCAzBimodalityCoefficientBinnedTrimmed3] = "";
  fgVariableNames[kDCAzMean] = "Mean of DCAz distribution";
  fgVariableUnits[kDCAzMean] = "cm";
  fgVariableNames[kDCAzMeanBinnedTrimmed1] = "Mean of DCAz distribution (trimmed 1)";
  fgVariableUnits[kDCAzMeanBinnedTrimmed1] = "cm";
  fgVariableNames[kDCAzMeanBinnedTrimmed2] = "Mean of DCAz distribution (trimmed 2)";
  fgVariableUnits[kDCAzMeanBinnedTrimmed2] = "cm";
  fgVariableNames[kDCAzMeanBinnedTrimmed3] = "Mean of DCAz distribution (trimmed 3)";
  fgVariableUnits[kDCAzMeanBinnedTrimmed3] = "cm";
  fgVariableNames[kDCAzRMS] = "RMS of DCAz distribution";
  fgVariableUnits[kDCAzRMS] = "cm";
  fgVariableNames[kDCAzRMSBinnedTrimmed1] = "RMS of DCAz distribution (trimmed 1)";
  fgVariableUnits[kDCAzRMSBinnedTrimmed1] = "cm";
  fgVariableNames[kDCAzRMSBinnedTrimmed2] = "RMS of DCAz distribution (trimmed 2)";
  fgVariableUnits[kDCAzRMSBinnedTrimmed2] = "cm";
  fgVariableNames[kDCAzRMSBinnedTrimmed3] = "RMS of DCAz distribution (trimmed 3)";
  fgVariableUnits[kDCAzRMSBinnedTrimmed3] = "cm";
  fgVariableNames[kDCAzSkewness] = "Skewness of DCAz distribution";
  fgVariableUnits[kDCAzSkewness] = "";
  fgVariableNames[kDCAzKurtosis] = "Kurtosis of DCAz distribution";
  fgVariableUnits[kDCAzKurtosis] = "";
  fgVariableNames[kDCAzFracAbove100um] = "Fraction of tracks with |DCAz| > 100 um";
  fgVariableUnits[kDCAzFracAbove100um] = "";
  fgVariableNames[kDCAzFracAbove200um] = "Fraction of tracks with |DCAz| > 200 um";
  fgVariableUnits[kDCAzFracAbove200um] = "";
  fgVariableNames[kDCAzFracAbove500um] = "Fraction of tracks with |DCAz| > 500 um";
  fgVariableUnits[kDCAzFracAbove500um] = "";
  fgVariableNames[kDCAzFracAbove1mm] = "Fraction of tracks with |DCAz| > 1 mm";
  fgVariableUnits[kDCAzFracAbove1mm] = "";
  fgVariableNames[kDCAzFracAbove2mm] = "Fraction of tracks with |DCAz| > 2 mm";
  fgVariableUnits[kDCAzFracAbove2mm] = "";
  fgVariableNames[kDCAzFracAbove5mm] = "Fraction of tracks with |DCAz| > 5 mm";
  fgVariableUnits[kDCAzFracAbove5mm] = "";
  fgVariableNames[kDCAzFracAbove10mm] = "Fraction of tracks with |DCAz| > 10 mm";
  fgVariableUnits[kDCAzFracAbove10mm] = "";
  fgVariableNames[kDCAzNPeaks] = "Number of peaks in DCAz distribution";
  fgVariableUnits[kDCAzNPeaks] = "";
  fgVariableNames[kDCAzNPeaksTrimmed1] = "Number of peaks in binned DCAz distribution (trimmed 1)";
  fgVariableUnits[kDCAzNPeaksTrimmed1] = "";
  fgVariableNames[kDCAzNPeaksTrimmed2] = "Number of peaks in binned DCAz distribution (trimmed 2)";
  fgVariableUnits[kDCAzNPeaksTrimmed2] = "";
  fgVariableNames[kDCAzNPeaksTrimmed3] = "Number of peaks in binned DCAz distribution (trimmed 3)";
  fgVariableUnits[kDCAzNPeaksTrimmed3] = "";
  fgVariableNames[kInteractionRate] = "Interaction rate";
  fgVariableUnits[kInteractionRate] = "kHz";
  fgVariableNames[kMuPerBc] = "#mu";
  fgVariableUnits[kMuPerBc] = "";
  fgVariableNames[kPt] = "p_{T}";
  fgVariableUnits[kPt] = "GeV/c";
  fgVariableNames[kPt1] = "p_{T1}";
  fgVariableUnits[kPt1] = "GeV/c";
  fgVariableNames[kP1] = "p_{1}";
  fgVariableUnits[kP1] = "GeV/c";
  fgVariableNames[kPt2] = "p_{T2}";
  fgVariableUnits[kPt2] = "GeV/c";
  fgVariableNames[kP2] = "p_{2}";
  fgVariableUnits[kP2] = "GeV/c";
  fgVariableNames[kPt3] = "p_{T3}";
  fgVariableUnits[kPt3] = "GeV/c";
  fgVariableNames[kP3] = "p_{3}";
  fgVariableUnits[kP3] = "GeV/c";
  fgVariableNames[kEta1] = "#eta_{1}";
  fgVariableUnits[kEta1] = "";
  fgVariableNames[kEta2] = "#eta_{2}";
  fgVariableUnits[kEta2] = "";
  fgVariableNames[kEta3] = "#eta_{3}";
  fgVariableUnits[kEta3] = "";
  fgVariableNames[kPhi1] = "#phi_{1}";
  fgVariableUnits[kPhi1] = "";
  fgVariableNames[kPhi2] = "#phi_{2}";
  fgVariableUnits[kPhi2] = "";
  fgVariableNames[kPhi3] = "#phi_{3}";
  fgVariableUnits[kPhi3] = "";
  fgVariableNames[kInvPt] = "1/p_{T}";
  fgVariableUnits[kInvPt] = "1/(GeV/c)";
  fgVariableNames[kP] = "p";
  fgVariableUnits[kP] = "GeV/c";
  fgVariableNames[kPx] = "p_{x}";
  fgVariableUnits[kPy] = "GeV/c";
  fgVariableNames[kPy] = "p_{y}";
  fgVariableUnits[kPz] = "GeV/c";
  fgVariableNames[kPz] = "p_{z}";
  fgVariableUnits[kPx] = "GeV/c";
  fgVariableNames[kEta] = "#eta";
  fgVariableUnits[kEta] = "";
  fgVariableNames[kPhi] = "#varphi";
  fgVariableUnits[kPhi] = "rad.";
  fgVariableNames[kLocalSectorPhi] = "local sector #varphi";
  fgVariableUnits[kLocalSectorPhi] = "rad.";
  fgVariableNames[kRap] = "y";
  fgVariableUnits[kRap] = "";
  fgVariableNames[kMass] = "mass";
  fgVariableUnits[kMass] = "GeV/c2";
  fgVariableNames[kDeltaPtotTracks] = "#it{p}_{Tot}^{#mu+} - #it{p}_{Tot}^{#mu-}";
  fgVariableUnits[kDeltaPtotTracks] = "GeV/c";
  fgVariableNames[kCharge] = "charge";
  fgVariableUnits[kCharge] = "";
  fgVariableNames[kCharge1] = "charge track 1";
  fgVariableUnits[kCharge1] = "";
  fgVariableNames[kCharge2] = "charge track 2";
  fgVariableUnits[kCharge2] = "";
  fgVariableNames[kCharge3] = "charge track 2";
  fgVariableUnits[kCharge3] = "";
  fgVariableNames[kPin] = "p_{IN}";
  fgVariableUnits[kPin] = "GeV/c";
  fgVariableNames[kPin_leg1] = "p_{IN, 1}";
  fgVariableUnits[kPin_leg1] = "GeV/c";
  fgVariableNames[kPin_leg2] = "p_{IN, 2}";
  fgVariableUnits[kPin_leg2] = "GeV/c";
  fgVariableNames[kSignedPin] = "p_{IN} x charge";
  fgVariableUnits[kSignedPin] = "GeV/c";
  fgVariableNames[kTOFExpMom] = "TOF expected momentum";
  fgVariableUnits[kTOFExpMom] = "GeV/c";
  fgVariableNames[kTrackTime] = "Track time wrt collision().bc()";
  fgVariableUnits[kTrackTime] = "ns";
  fgVariableNames[kTrackTimeRes] = "Resolution of the track time";
  fgVariableUnits[kTrackTimeRes] = "ns";
  fgVariableNames[kTrackTimeResRelative] = "Relative resolution of the track time";
  fgVariableUnits[kTrackTimeResRelative] = "";
  fgVariableNames[kTrackAssocDeltaTime] = "Track-collision association #Deltat";
  fgVariableUnits[kTrackAssocDeltaTime] = "ns";
  fgVariableNames[kTrackAssocTimeThreshold] = "Track-collision association time threshold";
  fgVariableUnits[kTrackAssocTimeThreshold] = "ns";
  fgVariableNames[kTrackAssocDeltaTimeNorm] = "|#Deltat| / threshold";
  fgVariableUnits[kTrackAssocDeltaTimeNorm] = "";
  fgVariableNames[kDetectorMap] = "DetectorMap";
  fgVariableUnits[kDetectorMap] = "";
  fgVariableNames[kHasITS] = "HasITS";
  fgVariableUnits[kHasITS] = "";
  fgVariableNames[kHasTRD] = "HasTRD";
  fgVariableUnits[kHasTRD] = "";
  fgVariableNames[kHasTOF] = "HasTOF";
  fgVariableUnits[kHasTOF] = "";
  fgVariableNames[kHasTPC] = "HasTPC";
  fgVariableUnits[kHasTPC] = "";
  fgVariableNames[kITSncls] = "ITS #cls";
  fgVariableUnits[kITSncls] = "";
  fgVariableUnits[kITSClusterMap] = "ITSClusterMap";
  fgVariableNames[kITSchi2] = "ITS chi2";
  fgVariableUnits[kITSchi2] = "";
  fgVariableNames[kITSlayerHit] = "ITS layer";
  fgVariableUnits[kITSlayerHit] = "";
  fgVariableNames[kITSmeanClsSize] = "ITS mean Cls Size";
  fgVariableUnits[kITSmeanClsSize] = "";
  fgVariableNames[kTPCncls] = "TPC #cls";
  fgVariableUnits[kTPCncls] = "";
  fgVariableNames[kTPCnclsCR] = "TPC #cls crossed rows";
  fgVariableUnits[kTPCnclsCR] = "";
  fgVariableNames[kTPCnCRoverFindCls] = "TPC crossed rows over findable cls";
  fgVariableUnits[kTPCnCRoverFindCls] = "";
  fgVariableNames[kTPCchi2] = "TPC chi2";
  fgVariableUnits[kTPCchi2] = "";
  fgVariableNames[kTPCFractionSharedCls] = "TPC fraction shared clusters";
  fgVariableUnits[kTPCFractionSharedCls] = "";
  fgVariableNames[kTPCsignal] = "TPC dE/dx";
  fgVariableUnits[kTPCsignal] = "";
  fgVariableNames[kPhiTPCOuter] = "#varphi_{TPCout}";
  fgVariableUnits[kPhiTPCOuter] = "rad.";
  fgVariableNames[kTrackIsInsideTPCModule] = "Track is in TPC module";
  fgVariableUnits[kTrackIsInsideTPCModule] = "";
  fgVariableNames[kTRDsignal] = "TRD dE/dx";
  fgVariableUnits[kTRDsignal] = "";
  fgVariableNames[kTOFbeta] = "TOF #beta";
  fgVariableUnits[kTOFbeta] = "";
  fgVariableNames[kEMCalEnergy] = "EMCal cluster energy";
  fgVariableUnits[kEMCalEnergy] = "GeV";
  fgVariableNames[kEMCalCoreEnergy] = "EMCal cluster core energy";
  fgVariableUnits[kEMCalCoreEnergy] = "GeV";
  fgVariableNames[kEMCalRawEnergy] = "EMCal cluster raw energy";
  fgVariableUnits[kEMCalRawEnergy] = "GeV";
  fgVariableNames[kEMCalEta] = "EMCal cluster #eta";
  fgVariableUnits[kEMCalEta] = "";
  fgVariableNames[kEMCalPhi] = "EMCal cluster #varphi";
  fgVariableUnits[kEMCalPhi] = "rad.";
  fgVariableNames[kEMCalM02] = "EMCal cluster M02";
  fgVariableUnits[kEMCalM02] = "";
  fgVariableNames[kEMCalM20] = "EMCal cluster M20";
  fgVariableUnits[kEMCalM20] = "";
  fgVariableNames[kEMCalNCells] = "EMCal cluster no. cells";
  fgVariableUnits[kEMCalNCells] = "";
  fgVariableNames[kEMCalTime] = "EMCal cluster time";
  fgVariableUnits[kEMCalTime] = "ns";
  fgVariableNames[kEMCalIsExotic] = "EMCal cluster is exotic";
  fgVariableUnits[kEMCalIsExotic] = "";
  fgVariableNames[kEMCalDistanceToBadChannel] = "EMCal cluster distance to bad channel";
  fgVariableUnits[kEMCalDistanceToBadChannel] = "";
  fgVariableNames[kEMCalNLM] = "EMCal cluster no. local maxima";
  fgVariableUnits[kEMCalNLM] = "";
  fgVariableNames[kEMCalDefinition] = "EMCal cluster definition";
  fgVariableUnits[kEMCalDefinition] = "";
  fgVariableNames[kEMCalEoverP] = "E_{EMCal}/p_{track}";
  fgVariableUnits[kEMCalEoverP] = "";
  fgVariableNames[kEMCalMatchDeltaEta] = "#Delta#eta (track-cluster)";
  fgVariableUnits[kEMCalMatchDeltaEta] = "";
  fgVariableNames[kEMCalMatchDeltaPhi] = "#Delta#varphi (track-cluster)";
  fgVariableUnits[kEMCalMatchDeltaPhi] = "";
  fgVariableNames[kTrackLength] = "track length";
  fgVariableUnits[kTrackLength] = "cm";
  fgVariableNames[kTrackDCAxy] = "DCA_{xy}";
  fgVariableUnits[kTrackDCAxy] = "cm";
  fgVariableNames[kTrackDCAz] = "DCA_{z}";
  fgVariableUnits[kTrackDCAz] = "cm";
  fgVariableNames[kDCAxy1] = "DCA_{xy}";
  fgVariableUnits[kDCAxy1] = "cm";
  fgVariableNames[kDCAz1] = "DCA_{z}";
  fgVariableUnits[kDCAz1] = "cm";
  fgVariableNames[kDCAxy2] = "DCA_{xy}";
  fgVariableUnits[kDCAxy2] = "cm";
  fgVariableNames[kDCAz2] = "DCA_{z}";
  fgVariableUnits[kDCAz2] = "cm";
  fgVariableNames[kDCAxy3] = "DCA_{xy}";
  fgVariableUnits[kDCAxy3] = "cm";
  fgVariableNames[kDCAz3] = "DCA_{z}";
  fgVariableUnits[kDCAz3] = "cm";
  fgVariableNames[kDCAxyOverSig1] = "DCA_{xy}/#sigma_{DCA_{xy}}";
  fgVariableUnits[kDCAxyOverSig1] = "";
  fgVariableNames[kDCAzOverSig1] = "DCA_{z}/#sigma_{DCA_{z}}";
  fgVariableUnits[kDCAzOverSig1] = "";
  fgVariableNames[kDCAxyOverSig2] = "DCA_{xy}/#sigma_{DCA_{xy}}";
  fgVariableUnits[kDCAxyOverSig2] = "";
  fgVariableNames[kDCAzOverSig2] = "DCA_{z}/#sigma_{DCA_{z}}";
  fgVariableUnits[kDCAzOverSig2] = "";
  fgVariableNames[kTPCnSigmaEl] = "n #sigma_{e}^{TPC}";
  fgVariableUnits[kTPCnSigmaEl] = "";
  fgVariableNames[kTPCnSigmaEl_Corr] = "n #sigma_{e}^{TPC} Corr.";
  fgVariableUnits[kTPCnSigmaEl_Corr] = "";
  fgVariableNames[kTPCnSigmaMu] = "n #sigma_{#mu}^{TPC}";
  fgVariableUnits[kTPCnSigmaMu] = "";
  fgVariableNames[kTPCnSigmaPi] = "n #sigma_{#pi}^{TPC}";
  fgVariableUnits[kTPCnSigmaPi] = "";
  fgVariableNames[kTPCnSigmaPi_Corr] = "n #sigma_{#pi}^{TPC} Corr.";
  fgVariableUnits[kTPCnSigmaPi_Corr] = "";
  fgVariableNames[kTPCnSigmaKa] = "n #sigma_{K}^{TPC}";
  fgVariableUnits[kTPCnSigmaKa] = "";
  fgVariableNames[kTPCnSigmaEl1] = "n #sigma_{el}^{TPC}";
  fgVariableUnits[kTPCnSigmaEl1] = "";
  fgVariableNames[kTPCnSigmaEl2] = "n #sigma_{el}^{TPC}";
  fgVariableUnits[kTPCnSigmaEl2] = "";
  fgVariableNames[kTPCnSigmaKa_leg1] = "n #sigma_{K}^{TPC}";
  fgVariableUnits[kTPCnSigmaKa_leg1] = "";
  fgVariableNames[kTPCnSigmaKa_Corr] = "n #sigma_{K}^{TPC} Corr.";
  fgVariableUnits[kTPCnSigmaKa_Corr] = "";
  fgVariableNames[kTPCnSigmaPr] = "n #sigma_{p}^{TPC}";
  fgVariableUnits[kTPCnSigmaPr] = "";
  fgVariableNames[kTPCnSigmaPr_Corr] = "n #sigma_{p}^{TPC} Corr.";
  fgVariableUnits[kTPCnSigmaPr_Corr] = "";
  fgVariableNames[kTOFnSigmaEl] = "n #sigma_{e}^{TOF}";
  fgVariableUnits[kTOFnSigmaEl] = "";
  fgVariableNames[kTOFnSigmaMu] = "n #sigma_{#mu}^{TOF}";
  fgVariableUnits[kTOFnSigmaMu] = "";
  fgVariableNames[kTOFnSigmaPi] = "n #sigma_{#pi}^{TOF}";
  fgVariableUnits[kTOFnSigmaPi] = "";
  fgVariableNames[kTOFnSigmaKa] = "n #sigma_{K}^{TOF}";
  fgVariableUnits[kTOFnSigmaKa] = "";
  fgVariableNames[kTOFnSigmaPr] = "n #sigma_{p}^{TOF}";
  fgVariableUnits[kTOFnSigmaPr] = "";
  fgVariableNames[kIsAmbiguous] = "is ambiguous track";
  fgVariableUnits[kIsAmbiguous] = "";
  fgVariableNames[kIsLegFromGamma] = "is leg from #gamma #rightarror e^{+}e^{-}";
  fgVariableUnits[kIsLegFromGamma] = "";
  fgVariableNames[kIsLegFromK0S] = "is leg from K_{S}^{0} #rightarror #pi^{+}#pi^{-}";
  fgVariableUnits[kIsLegFromK0S] = "";
  fgVariableNames[kIsLegFromLambda] = "is leg from #Lambda #rightarror p#pi^{-}";
  fgVariableUnits[kIsLegFromLambda] = "";
  fgVariableNames[kIsLegFromAntiLambda] = "is leg from #bar{#Lambda} #rightarrow #bar{p}#pi^{+}";
  fgVariableUnits[kIsLegFromAntiLambda] = "";
  fgVariableNames[kIsLegFromOmega] = "is leg from #Omega^{#mp} #rightarrow #LambdaKi^{#pm}";
  fgVariableUnits[kIsLegFromOmega] = "";
  fgVariableNames[kMuonNClusters] = "muon n-clusters";
  fgVariableUnits[kMuonNClusters] = "";
  fgVariableNames[kMftNClusters] = "MFT n-clusters";
  fgVariableUnits[kMftNClusters] = "";
  fgVariableNames[kMftClusterSize] = "MFT cluster size";
  fgVariableUnits[kMftClusterSize] = "";
  fgVariableNames[kMftMeanClusterSize] = "<MFT cluster size>";
  fgVariableUnits[kMftMeanClusterSize] = "";
  fgVariableNames[kMuonRAtAbsorberEnd] = "R at the end of the absorber";
  fgVariableUnits[kMuonRAtAbsorberEnd] = "cm";
  fgVariableNames[kMuonPDca] = "p x dca";
  fgVariableUnits[kMuonPDca] = "cm x GeV/c";
  fgVariableNames[kMCHBitMap] = "MCH bitmap";
  fgVariableUnits[kMCHBitMap] = "";
  fgVariableNames[kMuonChi2] = "#chi^{2}";
  fgVariableUnits[kMuonChi2] = "";
  fgVariableNames[kMuonChi2MatchMCHMID] = "#chi^{2} MCH-MID";
  fgVariableUnits[kMuonChi2MatchMCHMID] = "";
  fgVariableNames[kMuonChi2MatchMCHMFT] = "#chi^{2} MCH-MFT";
  fgVariableUnits[kMuonChi2MatchMCHMFT] = "";
  fgVariableNames[kMuonMatchScoreMCHMFT] = "match score MCH-MFT";
  fgVariableUnits[kMuonMatchScoreMCHMFT] = "";
  fgVariableNames[kMuonDCAx] = "dca_X";
  fgVariableUnits[kMuonDCAx] = "cm";
  fgVariableNames[kMuonDCAy] = "dca_Y";
  fgVariableUnits[kMuonDCAy] = "cm";
  fgVariableNames[kMuonCXX] = "cov XX";
  fgVariableUnits[kMuonCXX] = "";
  fgVariableNames[kMuonCYY] = "cov YY";
  fgVariableUnits[kMuonCYY] = "";
  fgVariableNames[kMuonCPhiPhi] = "cov PhiPhi";
  fgVariableUnits[kMuonCPhiPhi] = "";
  fgVariableNames[kMuonCTglTgl] = "cov TglTgl";
  fgVariableUnits[kMuonCTglTgl] = "";
  fgVariableNames[kMuonC1Pt21Pt2] = "cov 1Pt1Pt";
  fgVariableUnits[kMuonC1Pt21Pt2] = "";
  fgVariableNames[kMuonTime] = "Track time wrt collision().bc()";
  fgVariableUnits[kMuonTime] = "ns";
  fgVariableNames[kMuonTimeRes] = "Resolution of the track time";
  fgVariableUnits[kMuonTimeRes] = "ns";
  fgVariableNames[kMCPdgCode] = "MC PDG code";
  fgVariableUnits[kMCPdgCode] = "";
  fgVariableNames[kMCCosTheta] = "Cos#theta";
  fgVariableUnits[kMCCosTheta] = "";
  fgVariableNames[kMCHadronPdgCode] = "HadronPdgCode";
  fgVariableUnits[kMCHadronPdgCode] = "";
  fgVariableNames[kMCCosChi] = "Cos#chi";
  fgVariableUnits[kMCCosChi] = "";
  fgVariableNames[kMCJpsiPt] = "Jpsi p_{T}";
  fgVariableUnits[kMCJpsiPt] = "GeV/c";
  fgVariableNames[kMCHadronPt] = "Hadron p_{T}";
  fgVariableUnits[kMCHadronPt] = "GeV/c";
  fgVariableNames[kMCHadronEta] = "Hadron #eta";
  fgVariableUnits[kMCHadronEta] = "";
  fgVariableNames[kMCdeltaphi] = "#Delta#phi";
  fgVariableUnits[kMCdeltaphi] = "";
  fgVariableNames[kMCdeltaeta] = "#Delta#eta";
  fgVariableUnits[kMCdeltaeta] = "";
  fgVariableNames[kMCParticleWeight] = "MC particle weight";
  fgVariableUnits[kMCParticleWeight] = "";
  fgVariableNames[kMCPx] = "MC px";
  fgVariableUnits[kMCPx] = "GeV/c";
  fgVariableNames[kMCPy] = "MC py";
  fgVariableUnits[kMCPy] = "GeV/c";
  fgVariableNames[kMCPz] = "MC pz";
  fgVariableUnits[kMCPz] = "GeV/c";
  fgVariableNames[kMCPt] = "MC p_{T}";
  fgVariableUnits[kMCPt] = "GeV/c";
  fgVariableNames[kMCPhi] = "#varphi";
  fgVariableUnits[kMCPhi] = "rad";
  fgVariableNames[kMCEta] = "MC #eta";
  fgVariableUnits[kMCEta] = "";
  fgVariableNames[kMCY] = "MC y";
  fgVariableUnits[kMCY] = "";
  fgVariableNames[kMCE] = "MC Energy";
  fgVariableUnits[kMCE] = "GeV";
  fgVariableNames[kMCMass] = "MC Mass";
  fgVariableUnits[kMCMass] = "GeV/c2";
  fgVariableNames[kMCPt1] = "MC p_{T} leg 1";
  fgVariableUnits[kMCPt1] = "GeV/c";
  fgVariableNames[kMCEta1] = "MC #eta leg 1";
  fgVariableUnits[kMCEta1] = "";
  fgVariableNames[kMCPt2] = "MC p_{T} leg 2";
  fgVariableUnits[kMCPt2] = "GeV/c";
  fgVariableNames[kMCEta2] = "MC #eta leg 2";
  fgVariableUnits[kMCEta2] = "";
  fgVariableNames[kMCP1] = "MC p leg 1";
  fgVariableUnits[kMCP1] = "GeV/c";
  fgVariableNames[kMCP2] = "MC p leg 2";
  fgVariableUnits[kMCP2] = "GeV/c";
  fgVariableNames[kMCVx] = "MC vx";
  fgVariableUnits[kMCVx] = "cm"; // TODO: check the unit
  fgVariableNames[kMCVy] = "MC vy";
  fgVariableUnits[kMCVy] = "cm"; // TODO: check the unit
  fgVariableNames[kMCVz] = "MC vz";
  fgVariableUnits[kMCVz] = "cm"; // TODO: check the unit
  fgVariableNames[kMCCosThetaHE] = "MC cos(#theta_{HE})";
  fgVariableUnits[kMCCosThetaHE] = "";
  fgVariableNames[kMCPhiHE] = "MC #varphi_{HE}";
  fgVariableUnits[kMCPhiHE] = "rad";
  fgVariableNames[kMCPhiTildeHE] = "MC #tilde{#varphi}_{HE}";
  fgVariableUnits[kMCPhiTildeHE] = "rad";
  fgVariableNames[kMCCosThetaCS] = "MC cos(#theta_{CS})";
  fgVariableUnits[kMCCosThetaCS] = "";
  fgVariableNames[kMCPhiCS] = "MC #varphi_{CS}";
  fgVariableUnits[kMCPhiCS] = "rad";
  fgVariableNames[kMCPhiTildeCS] = "MC #tilde{#varphi}_{CS}";
  fgVariableUnits[kMCPhiTildeCS] = "rad";
  fgVariableNames[kMCCosThetaGJB1] = "MC cos#it{#theta}_{GJ1}";
  fgVariableUnits[kMCCosThetaGJB1] = "";
  fgVariableNames[kMCPhiGJB1] = "MC #varphi_{GJ1}";
  fgVariableUnits[kMCPhiGJB1] = "rad";
  fgVariableNames[kMCPhiTildeGJB1] = "MC #tilde{#varphi}_{GJ1}";
  fgVariableUnits[kMCPhiTildeGJB1] = "rad";
  fgVariableNames[kMCCosThetaGJB2] = "MC cos#it{#theta}_{GJ2}";
  fgVariableUnits[kMCCosThetaGJB2] = "";
  fgVariableNames[kMCPhiGJB2] = "MC #varphi_{GJ2}";
  fgVariableUnits[kMCPhiGJB2] = "rad";
  fgVariableNames[kMCPhiTildeGJB2] = "MC #tilde{#varphi}_{GJ2}";
  fgVariableUnits[kMCPhiTildeGJB2] = "rad";
  fgVariableNames[kMCCosThetaPP] = "MC cos(#theta_{PP})";
  fgVariableUnits[kMCCosThetaPP] = "";
  fgVariableNames[kMCPhiPP] = "MC #varphi_{PP}";
  fgVariableUnits[kMCPhiPP] = "rad";
  fgVariableNames[kMCPhiTildePP] = "MC #tilde{#varphi}_{PP}";
  fgVariableUnits[kMCPhiTildePP] = "rad";
  fgVariableNames[kMCCosThetaRM] = "MC cos(#theta_{RM})";
  fgVariableUnits[kMCCosThetaRM] = "";
  fgVariableNames[kCandidateId] = "";
  fgVariableUnits[kCandidateId] = "";
  fgVariableNames[kPairType] = "Pair type";
  fgVariableUnits[kPairType] = "";
  fgVariableNames[kVertexingLxy] = "Pair Lxy";
  fgVariableUnits[kVertexingLxy] = "cm";
  fgVariableNames[kMCVertexingLxy] = "MC Lxy";
  fgVariableUnits[kMCVertexingLxy] = "cm";
  fgVariableNames[kVertexingLz] = "Pair Lz";
  fgVariableUnits[kVertexingLz] = "cm";
  fgVariableNames[kMCVertexingLz] = "MC Lz";
  fgVariableUnits[kMCVertexingLz] = "cm";
  fgVariableNames[kVertexingLxyz] = "Pair Lxyz";
  fgVariableUnits[kVertexingLxyz] = "cm";
  fgVariableNames[kMCVertexingLxyz] = "MC Lxyz";
  fgVariableUnits[kMCVertexingLxyz] = "cm";
  fgVariableNames[kMCLxyExpected] = "MC Expected Lxy";
  fgVariableUnits[kMCLxyExpected] = "cm";
  fgVariableNames[kMCLxyzExpected] = "MC Expected Lxyz";
  fgVariableUnits[kMCLxyzExpected] = "cm";
  fgVariableNames[kVertexingLxyErr] = "Pair Lxy err.";
  fgVariableUnits[kVertexingLxyErr] = "cm";
  fgVariableNames[kVertexingLzErr] = "Pair Lz err.";
  fgVariableUnits[kVertexingLzErr] = "cm";
  fgVariableNames[kVertexingLxyzErr] = "Pair Lxyz err.";
  fgVariableUnits[kVertexingLxyzErr] = "cm";
  fgVariableNames[kVertexingTauz] = "Pair pseudo-proper Tauz";
  fgVariableUnits[kVertexingTauz] = "ns";
  fgVariableNames[kVertexingTauxy] = "Pair pseudo-proper Tauxy";
  fgVariableUnits[kVertexingTauxy] = "ns";
  fgVariableNames[kMCVertexingTauz] = "MC pseudo-proper Tauz";
  fgVariableUnits[kMCVertexingTauz] = "ns";
  fgVariableNames[kMCVertexingTauxy] = "MC pseudo-proper Tauxy";
  fgVariableUnits[kMCVertexingTauxy] = "ns";
  fgVariableNames[kVertexingTauzErr] = "Pair pseudo-proper Tauz err.";
  fgVariableUnits[kVertexingTauzErr] = "ns";
  fgVariableNames[kVertexingLxyProjected] = "Pair Lxy";
  fgVariableUnits[kVertexingLxyProjected] = "cm";
  fgVariableNames[kVertexingLzProjected] = "Pair Lz";
  fgVariableUnits[kVertexingLzProjected] = "cm";
  fgVariableNames[kVertexingLxyzProjected] = "Pair Lxyz";
  fgVariableUnits[kVertexingLxyzProjected] = "cm";
  fgVariableNames[kVertexingTauzProjected] = "Pair pseudo-proper Tauz";
  fgVariableUnits[kVertexingTauzProjected] = "ns";
  // Change of incorrect unit labeling (from ns to cm)
  fgVariableNames[kVertexingTauxyProjected] = "Pair pseudo-proper decay length";
  fgVariableUnits[kVertexingTauxyProjected] = "cm";
  fgVariableNames[kVertexingTauxyProjectedPoleJPsiMass] = "Pair pseudo-proper decay length (with pole JPsi mass)";
  fgVariableUnits[kVertexingTauxyProjectedPoleJPsiMass] = "cm";
  fgVariableNames[kVertexingTauxyProjectedNs] = "Pair pseudo-proper decay time";
  fgVariableUnits[kVertexingTauxyProjectedNs] = "ns";
  fgVariableNames[kVertexingTauxyzProjected] = "Pair pseudo-proper decay length";
  fgVariableUnits[kVertexingTauxyzProjected] = "cm";

  fgVariableNames[kMCVertexingLxyProjected] = "MC Lxy_{proj}";
  fgVariableUnits[kMCVertexingLxyProjected] = "cm";
  fgVariableNames[kMCVertexingLzProjected] = "MC Lz_{proj}";
  fgVariableUnits[kMCVertexingLzProjected] = "cm";
  fgVariableNames[kMCVertexingLxyzProjected] = "MC Lxyz_{proj}";
  fgVariableUnits[kMCVertexingLxyzProjected] = "cm";
  fgVariableNames[kMCVertexingTauzProjected] = "MC Tauz_{proj}";
  fgVariableUnits[kMCVertexingTauzProjected] = "ns";
  fgVariableNames[kMCVertexingTauxyProjected] = "MC Tauxy_{proj}";
  fgVariableUnits[kMCVertexingTauxyProjected] = "ns";
  fgVariableNames[kMCVertexingTauxyzProjected] = "MC Tauxyz_{proj}";
  fgVariableUnits[kMCVertexingTauxyzProjected] = "ns";
  fgVariableNames[kCosPointingAngle] = "cos(#theta_{pointing})";
  fgVariableUnits[kCosPointingAngle] = "";
  fgVariableNames[kVertexingImpactParameter] = "d_{0}";
  fgVariableUnits[kVertexingImpactParameter] = "cm";
  fgVariableNames[kMCCosPointingAngle] = "MC cos(#theta_{pointing})";
  fgVariableUnits[kMCCosPointingAngle] = "";
  fgVariableNames[kDCADaughters] = "DCA of daughters";
  fgVariableUnits[kDCADaughters] = "#mu m^{2}";
  fgVariableNames[kDCAResolution] = "DCA resolution";
  fgVariableUnits[kDCAResolution] = "#mu m";
  fgVariableNames[kDCASignificance] = "DCA Significance";
  fgVariableUnits[kDCASignificance] = "";
  fgVariableNames[kVertexingPz] = "Pz Pair";
  fgVariableUnits[kVertexingPz] = "GeV/c";
  fgVariableNames[kVertexingSV] = "Secondary Vertexing z";
  fgVariableUnits[kVertexingSV] = "cm";
  fgVariableNames[kVertexingTauxyErr] = "Pair pseudo-proper Tauxy err.";
  fgVariableUnits[kVertexingTauxyErr] = "ns";
  fgVariableNames[kVertexingProcCode] = "DCAFitterN<2> processing code";
  fgVariableUnits[kVertexingProcCode] = "";
  fgVariableNames[kVertexingChi2PCA] = "Pair #chi^{2} at PCA";
  fgVariableUnits[kVertexingChi2PCA] = "";
  fgVariableNames[kVertexingLxyOverErr] = "Pair Lxy/DLxy";
  fgVariableUnits[kVertexingLxyOverErr] = "";
  fgVariableNames[kVertexingLzOverErr] = "Pair Lz/DLz";
  fgVariableUnits[kVertexingLzOverErr] = "";
  fgVariableNames[kVertexingLxyzOverErr] = "Pair Lxyz/DLxyz";
  fgVariableUnits[kVertexingLxyzOverErr] = "";
  fgVariableNames[kKFTrack0DCAxyz] = "Daughter0 DCAxyz";
  fgVariableUnits[kKFTrack0DCAxyz] = "cm";
  fgVariableNames[kKFTrack1DCAxyz] = "Daughter1 DCAxyz";
  fgVariableUnits[kKFTrack1DCAxyz] = "cm";
  fgVariableNames[kKFTracksDCAxyzMax] = "Maximum DCAxyz of two daughters";
  fgVariableUnits[kKFTracksDCAxyzMax] = "cm";
  fgVariableNames[kKFDCAxyzBetweenProngs] = "DCAxyz between two daughters";
  fgVariableUnits[kKFDCAxyzBetweenProngs] = "cm";
  fgVariableNames[kKFTrack0DCAxy] = "Daughter0 DCAxy";
  fgVariableUnits[kKFTrack0DCAxy] = "cm";
  fgVariableNames[kKFTrack1DCAxy] = "Daughter1 DCAxy";
  fgVariableUnits[kKFTrack1DCAxy] = "cm";
  fgVariableNames[kKFTracksDCAxyMax] = "Maximum DCAxy of two daughters";
  fgVariableUnits[kKFTracksDCAxyMax] = "cm";
  fgVariableNames[kKFDCAxyBetweenProngs] = "DCAxy between two daughters";
  fgVariableUnits[kKFDCAxyBetweenProngs] = "cm";
  fgVariableNames[kKFChi2OverNDFGeo] = "Pair geometrical #chi^{2}/ndf";
  fgVariableUnits[kKFChi2OverNDFGeo] = "";
  fgVariableNames[kKFCosPA] = "cosPA";
  fgVariableUnits[kKFCosPA] = "";
  fgVariableNames[kKFNContributorsPV] = "Real Number of Trks to PV";
  fgVariableUnits[kKFNContributorsPV] = "";
  fgVariableNames[kQ1ZNAX] = "Q_{1,x}^{ZNA} ";
  fgVariableUnits[kQ1ZNAX] = "";
  fgVariableNames[kQ1ZNAY] = "Q_{1,y}^{ZNA} ";
  fgVariableUnits[kQ1ZNAY] = "";
  fgVariableNames[kQ1ZNCX] = "Q_{1,x}^{ZNC} ";
  fgVariableUnits[kQ1ZNCX] = "";
  fgVariableNames[kQ1ZNCY] = "Q_{1,y}^{ZNC} ";
  fgVariableUnits[kQ1ZNCY] = "";
  fgVariableNames[KIntercalibZNA] = "ZNA^{common} - (ZNA1 + ZNA2 + ZNA3 + ZNA4)";
  fgVariableUnits[KIntercalibZNA] = "";
  fgVariableNames[KIntercalibZNC] = "ZNC^{common} - (ZNC1 + ZNC2 + ZNC3 + ZNC4)";
  fgVariableUnits[KIntercalibZNC] = "";
  fgVariableNames[kQ1ZNACXX] = "Q_{1,x}^{ZNC} #dot Q_{1,x}^{ZNA} ";
  fgVariableUnits[kQ1ZNACXX] = "";
  fgVariableNames[kQ1ZNACYY] = "Q_{1,y}^{ZNC} #dot Q_{1,y}^{ZNA} ";
  fgVariableUnits[kQ1ZNACYY] = "";
  fgVariableNames[kQ1ZNACYX] = "Q_{1,y}^{ZNC} #dot Q_{1,x}^{ZNA} ";
  fgVariableUnits[kQ1ZNACYX] = "";
  fgVariableNames[kQ1ZNACXY] = "Q_{1,x}^{ZNC} #dot Q_{1,y}^{ZNA} ";
  fgVariableUnits[kQ1ZNACXY] = "";
  fgVariableNames[kQ1X0A] = "Q_{1,x}^{A} ";
  fgVariableUnits[kQ1X0A] = "";
  fgVariableNames[kQ1Y0A] = "Q_{1,y}^{A} ";
  fgVariableUnits[kQ1Y0A] = "";
  fgVariableNames[kQ1X0B] = "Q_{1,x}^{B} ";
  fgVariableUnits[kQ1X0B] = "";
  fgVariableNames[kQ1Y0B] = "Q_{1,y}^{B} ";
  fgVariableUnits[kQ1Y0B] = "";
  fgVariableNames[kQ1X0C] = "Q_{1,x}^{C} ";
  fgVariableUnits[kQ1X0C] = "";
  fgVariableNames[kQ1Y0C] = "Q_{1,y}^{C} ";
  fgVariableUnits[kQ1Y0C] = "";
  fgVariableNames[kQ2X0A] = "Q_{2,x}^{A} ";
  fgVariableUnits[kQ2X0A] = "";
  fgVariableNames[kQ2Y0A] = "Q_{2,y}^{A} ";
  fgVariableUnits[kQ2Y0A] = "";
  fgVariableNames[kQ2X0B] = "Q_{2,x}^{B} ";
  fgVariableUnits[kQ2X0B] = "";
  fgVariableNames[kQ2Y0B] = "Q_{2,y}^{B} ";
  fgVariableUnits[kQ2Y0B] = "";
  fgVariableNames[kQ2X0C] = "Q_{2,x}^{C} ";
  fgVariableUnits[kQ2X0C] = "";
  fgVariableNames[kQ2Y0C] = "Q_{2,y}^{C} ";
  fgVariableUnits[kQ2Y0C] = "";
  fgVariableNames[kQ2YYAB] = "<Q_{2,y}^{A}*Q_{2,y}^{B}> ";
  fgVariableUnits[kQ2YYAB] = "";
  fgVariableNames[kQ2XXAB] = "<Q_{2,x}^{A}*Q_{2,x}^{B}> ";
  fgVariableUnits[kQ2XXAB] = "";
  fgVariableNames[kQ2XYAB] = "<Q_{2,x}^{A}*Q_{2,y}^{B}> ";
  fgVariableUnits[kQ2XYAB] = "";
  fgVariableNames[kQ2YXAB] = "<Q_{2,y}^{A}*Q_{2,x}^{B}> ";
  fgVariableUnits[kQ2YXAB] = "";
  fgVariableNames[kQ2YYAC] = "<Q_{2,y}^{A}*Q_{2,y}^{C}> ";
  fgVariableUnits[kQ2YYAC] = "";
  fgVariableNames[kQ2XXAC] = "<Q_{2,x}^{A}*Q_{2,x}^{C}> ";
  fgVariableUnits[kQ2XXAC] = "";
  fgVariableNames[kQ2XYAC] = "<Q_{2,x}^{A}*Q_{2,y}^{C}> ";
  fgVariableUnits[kQ2XYAC] = "";
  fgVariableNames[kQ2YXAC] = "<Q_{2,y}^{A}*Q_{2,x}^{C}> ";
  fgVariableUnits[kQ2YXAC] = "";
  fgVariableNames[kQ2YYBC] = "<Q_{2,y}^{B}*Q_{2,y}^{C}> ";
  fgVariableUnits[kQ2YYBC] = "";
  fgVariableNames[kQ2XXBC] = "<Q_{2,x}^{B}*Q_{2,x}^{C}> ";
  fgVariableUnits[kQ2XXBC] = "";
  fgVariableNames[kQ2XYBC] = "<Q_{2,x}^{B}*Q_{2,y}^{C}> ";
  fgVariableUnits[kQ2XYBC] = "";
  fgVariableNames[kQ2YXBC] = "<Q_{2,y}^{B}*Q_{2,x}^{C}> ";
  fgVariableUnits[kQ2YXBC] = "";
  fgVariableNames[kMultA] = "N_{ch}^{A} ";
  fgVariableUnits[kMultA] = "";
  fgVariableNames[kMultB] = "N_{ch}^{B} ";
  fgVariableUnits[kMultB] = "";
  fgVariableNames[kMultC] = "N_{ch}^{C} ";
  fgVariableUnits[kMultC] = "";
  fgVariableNames[kQ3X0A] = "Q_{3,x}^{A} ";
  fgVariableUnits[kQ3X0A] = "";
  fgVariableNames[kQ3Y0A] = "Q_{3,y}^{A} ";
  fgVariableUnits[kQ3Y0A] = "";
  fgVariableNames[kQ3X0B] = "Q_{3,x}^{B} ";
  fgVariableUnits[kQ3X0B] = "";
  fgVariableNames[kQ3Y0B] = "Q_{3,y}^{B} ";
  fgVariableUnits[kQ3Y0B] = "";
  fgVariableNames[kQ3X0C] = "Q_{3,x}^{C} ";
  fgVariableUnits[kQ3X0C] = "";
  fgVariableNames[kQ3Y0C] = "Q_{3,y}^{C} ";
  fgVariableUnits[kQ3Y0C] = "";
  fgVariableNames[kQ4X0A] = "Q_{4,x}^{A} ";
  fgVariableUnits[kQ4X0A] = "";
  fgVariableNames[kQ4Y0A] = "Q_{4,y}^{A} ";
  fgVariableUnits[kQ4Y0A] = "";
  fgVariableNames[kQ4X0B] = "Q_{4,x}^{B} ";
  fgVariableUnits[kQ4X0B] = "";
  fgVariableNames[kQ4Y0B] = "Q_{4,y}^{B} ";
  fgVariableUnits[kQ4Y0B] = "";
  fgVariableNames[kQ4X0C] = "Q_{4,x}^{C} ";
  fgVariableUnits[kQ4X0C] = "";
  fgVariableNames[kQ4Y0C] = "Q_{4,y}^{C} ";
  fgVariableUnits[kQ4Y0C] = "";
  fgVariableNames[kU2Q2] = "u_{2}Q_{2}^{A} ";
  fgVariableUnits[kU2Q2] = "";
  fgVariableNames[kU2Q2FT0A] = "u_{2}Q_{2}^{FT0A} "; // Added variable for the U2Q2-values for FT0A
  fgVariableUnits[kU2Q2FT0A] = "";
  fgVariableNames[kU2Q2FT0C] = "u_{2}Q_{2}^{FT0C} "; // Added variable for the U2Q2-values for FT0C
  fgVariableUnits[kU2Q2FT0C] = "";
  fgVariableNames[kU3Q3] = "u_{3}Q_{3}^{A} ";
  fgVariableUnits[kU3Q3] = "";
  fgVariableNames[kQ42XA] = "Q_{42,x}^{A} ";
  fgVariableUnits[kQ42XA] = "";
  fgVariableNames[kQ42YA] = "Q_{42,y}^{A} ";
  fgVariableUnits[kQ42YA] = "";
  fgVariableNames[kQ23XA] = "Q_{23,x}^{A} ";
  fgVariableUnits[kQ23XA] = "";
  fgVariableNames[kQ23YA] = "Q_{23,y}^{A} ";
  fgVariableUnits[kQ23YA] = "";
  fgVariableNames[kS11A] = "S_{11}^{A} ";
  fgVariableUnits[kS11A] = "";
  fgVariableNames[kS12A] = "S_{12}^{A} ";
  fgVariableUnits[kS12A] = "";
  fgVariableNames[kS13A] = "S_{13}^{A} ";
  fgVariableUnits[kS13A] = "";
  fgVariableNames[kS31A] = "S_{31}^{A} ";
  fgVariableUnits[kS31A] = "";
  fgVariableNames[kM11REF] = "M_{11}^{REF} ";
  fgVariableUnits[kM11REF] = "";
  fgVariableNames[kM11REFetagap] = "M_{11}^{REF}-etagap ";
  fgVariableUnits[kM11REFetagap] = "";
  fgVariableNames[kM01POI] = "M^{'}_{01}^{POI} ";
  fgVariableUnits[kM01POI] = "";
  fgVariableNames[kM1111REF] = "M_{1111}^{REF} ";
  fgVariableUnits[kM1111REF] = "";
  fgVariableNames[kM11M1111REF] = "M_{11}_{REF}M_{1111}_{REF}";
  fgVariableUnits[kM11M1111REF] = "";
  fgVariableNames[kM11M1111REFoverMp] = "M_{11}_{REF}M_{1111}_{REF} / M_{p}  ";
  fgVariableUnits[kM11M1111REFoverMp] = "";
  fgVariableNames[kM01M0111POIoverMp] = "M_{01}_{POI}M_{0111}_{POI} / M_{p}";
  fgVariableUnits[kM01M0111POIoverMp] = "";
  fgVariableNames[kCORR2CORR4REF] = "<2><4>";
  fgVariableUnits[kCORR2CORR4REF] = "";
  fgVariableNames[kCORR2POICORR4POI] = "<2'><4'>";
  fgVariableUnits[kCORR2POICORR4POI] = "";
  fgVariableNames[kCORR2REFCORR4POI] = "<2><4'>";
  fgVariableUnits[kCORR2REFCORR4POI] = "";
  fgVariableNames[kCORR2REFCORR2POI] = "<2><2'>";
  fgVariableUnits[kCORR2REFCORR2POI] = "";
  fgVariableNames[kM01M0111overMp] = "M_{01}_{POI} M_{0111}_{POI} / M_{p}  ";
  fgVariableUnits[kM01M0111overMp] = "";
  fgVariableNames[kM11M0111overMp] = "M_{11}_{REF}M_{0111}_{POI} / M_{p}  ";
  fgVariableUnits[kM11M0111overMp] = "";
  fgVariableNames[kM11M01overMp] = "M_{11}_{REF}M_{01}_{POI} / M_{p}  ";
  fgVariableUnits[kM11M01overMp] = "";
  fgVariableNames[kM0111POI] = "M^{'}_{0111}^{POI} ";
  fgVariableUnits[kM0111POI] = "";
  fgVariableNames[kCORR2REF] = "<2> ";
  fgVariableUnits[kCORR2REF] = "";
  fgVariableNames[kCORR2REFbydimuons] = "<2> only for events with dimuons";
  fgVariableUnits[kCORR2REFbydimuons] = "";
  fgVariableNames[kCORR2REFetagap] = "<2-etagap> ";
  fgVariableUnits[kCORR2REFetagap] = "";
  fgVariableNames[kCORR2POI] = "<2'> ";
  fgVariableUnits[kCORR2POI] = "";
  fgVariableNames[kCORR4REF] = "<4> ";
  fgVariableUnits[kCORR4REF] = "";
  fgVariableNames[kCORR4REFbydimuons] = "<4> only for events with dimuons";
  fgVariableUnits[kCORR4REFbydimuons] = "";
  fgVariableNames[kCORR4POI] = "<4'> ";
  fgVariableUnits[kCORR4POI] = "";
  fgVariableNames[kM11REFoverMp] = "M_{11}^{REF}/M_{p} ";
  fgVariableUnits[kM11REFoverMp] = "";
  fgVariableNames[kM01POIoverMp] = "M^{'}_{01}^{POI}/M_{p} ";
  fgVariableUnits[kM01POIoverMp] = "";
  fgVariableNames[kM1111REFoverMp] = "M_{1111}^{REF}/M_{p} ";
  fgVariableUnits[kM1111REFoverMp] = "";
  fgVariableNames[kM0111POIoverMp] = "M^{'}_{0111}^{POI}/M_{p} ";
  fgVariableUnits[kM0111POIoverMp] = "";
  fgVariableNames[kCORR2POIMp] = "<2'> M_{p} ";
  fgVariableUnits[kCORR2POIMp] = "";
  fgVariableNames[kCORR4POIMp] = "<4'> M_{p} ";
  fgVariableUnits[kCORR4POIMp] = "";
  fgVariableNames[kMultMuons] = "Multiplicity muons";
  fgVariableUnits[kMultMuons] = "";
  fgVariableNames[kMultAntiMuons] = "Multiplicity anti-muons";
  fgVariableUnits[kMultAntiMuons] = "";
  fgVariableNames[kM01POIplus] = "M_{01}_{POI}^{+} ";
  fgVariableUnits[kM01POIplus] = "";
  fgVariableNames[kM0111POIplus] = "M^{'}_{0111}^{POI+} ";
  fgVariableUnits[kM0111POIplus] = "";
  fgVariableNames[kM01POIminus] = "M_{01}_{POI}^{-} ";
  fgVariableUnits[kM01POIminus] = "";
  fgVariableNames[kM0111POIminus] = "M^{'}_{0111}^{POI-} ";
  fgVariableUnits[kM0111POIminus] = "";
  fgVariableNames[kM01POIoverMpminus] = "M_{01}_{POI}^{-} / M_{p} ";
  fgVariableUnits[kM01POIoverMpminus] = "";
  fgVariableNames[kM01POIoverMpplus] = "M_{01}_{POI}^{+} / M_{p} ";
  fgVariableUnits[kM01POIoverMpplus] = "";
  fgVariableNames[kM01POIoverMpmoins] = "M_{01}_{POI}^{-} / M_{p} ";
  fgVariableUnits[kM01POIoverMpmoins] = "";
  fgVariableNames[kM01POIoverMpplus] = "M_{01}_{POI}^{+} / M_{p} ";
  fgVariableUnits[kM01POIoverMpplus] = "";
  fgVariableNames[kM01POIoverMpmoins] = "M_{01}_{POI}^{-} / M_{p} ";
  fgVariableUnits[kM01POIoverMpmoins] = "";
  fgVariableNames[kM0111POIoverMpminus] = "M^{'}_{0111}^{POI-} / M_{p} ";
  fgVariableUnits[kM0111POIoverMpminus] = "";
  fgVariableNames[kM0111POIoverMpplus] = "M^{'}_{0111}^{POI+} / M_{p} ";
  fgVariableUnits[kM0111POIoverMpplus] = "";
  fgVariableNames[kCORR2POIplus] = "<2>_{POI}^{+} ";
  fgVariableUnits[kCORR2POIplus] = "";
  fgVariableNames[kCORR2POIminus] = "<2>_{POI}^{-} ";
  fgVariableUnits[kCORR2POIminus] = "";
  fgVariableNames[kCORR4POIplus] = "<4>_{POI}^{+} ";
  fgVariableUnits[kCORR4POIplus] = "";
  fgVariableNames[kCORR4POIminus] = "<4>_{POI}^{-} ";
  fgVariableUnits[kCORR4POIminus] = "";
  fgVariableNames[kM11REFoverMpminus] = "M^{-}_{11}^{REF}/M^{-}_{p} ";
  fgVariableUnits[kM11REFoverMpminus] = "";
  fgVariableNames[kM11REFoverMpplus] = "M^{+}_{11}^{REF}/M^{+}_{p} ";
  fgVariableUnits[kM11REFoverMpplus] = "";
  fgVariableNames[kM1111REFoverMpplus] = "M^{+}_{1111}^{REF}/M^{+}_{p} ";
  fgVariableUnits[kM1111REFoverMpplus] = "";
  fgVariableNames[kM1111REFoverMpminus] = "M^{-}_{1111}^{REF}/M^{-}_{p} ";
  fgVariableUnits[kM1111REFoverMpminus] = "";
  fgVariableNames[kM01POIME] = "M_{01}^{POI, ME}";
  fgVariableUnits[kM01POIME] = "";
  fgVariableNames[kM0111POIME] = "M_{0111}^{POI, ME}";
  fgVariableUnits[kM0111POIME] = "";
  fgVariableNames[kCORR2POIME] = "CORR2^{POI, ME}";
  fgVariableUnits[kCORR2POIME] = "";
  fgVariableNames[kCORR4POIME] = "CORR4^{POI, ME}";
  fgVariableUnits[kCORR4POIME] = "";
  fgVariableNames[kM01POIoverMpME] = "M_{01}^{POI, ME} / M_p";
  fgVariableUnits[kM01POIoverMpME] = "";
  fgVariableNames[kM0111POIoverMpME] = "M_{0111}^{POI, ME} / M_p";
  fgVariableUnits[kM0111POIoverMpME] = "";
  fgVariableNames[kM11REFoverMpME] = "M_{11}^{REF} / M_p";
  fgVariableUnits[kM11REFoverMpME] = "";
  fgVariableNames[kM1111REFoverMpME] = "M_{1111}^{REF} / M_p";
  fgVariableUnits[kM1111REFoverMpME] = "";
  fgVariableNames[kCORR2REFbydimuonsME] = "CORR2^{REF} / dimuons ME";
  fgVariableUnits[kCORR2REFbydimuonsME] = "";
  fgVariableNames[kCORR4REFbydimuonsME] = "CORR4^{REF} / dimuons ME";
  fgVariableUnits[kCORR4REFbydimuonsME] = "";
  fgVariableNames[kCos2DeltaPhi] = "cos 2(#varphi-#Psi_{2}^{A}) ";
  fgVariableUnits[kCos2DeltaPhi] = "";
  fgVariableNames[kCos3DeltaPhi] = "cos 3(#varphi-#Psi_{3}^{A}) ";
  fgVariableUnits[kCos3DeltaPhi] = "";
  fgVariableNames[kPsi2A] = "#Psi_{2}^{A} ";
  fgVariableUnits[kPsi2A] = "";
  fgVariableNames[kPsi2B] = "#Psi_{2}^{B} ";
  fgVariableUnits[kPsi2B] = "";
  fgVariableNames[kPsi2C] = "#Psi_{2}^{C} ";
  fgVariableUnits[kPsi2C] = "";
  fgVariableNames[kRandomPsi2] = "Random #Psi_{2} ";
  fgVariableUnits[kRandomPsi2] = "";
  fgVariableNames[kR2SP_AB] = "R_{2}^{SP} (AB) ";
  fgVariableUnits[kR2SP_AB] = "";
  fgVariableNames[kR2SP_AC] = "R_{2}^{SP} (AC) ";
  fgVariableUnits[kR2SP_AC] = "";
  fgVariableNames[kR2SP_BC] = "R_{2}^{SP} (BC) ";
  fgVariableUnits[kR2SP_BC] = "";
  fgVariableNames[kR2SP_FT0CTPCPOS] = "R_{2}^{SP} (FT0C-TPCpos) ";
  fgVariableUnits[kR2SP_FT0CTPCPOS] = "";
  fgVariableNames[kR2SP_FT0CTPCNEG] = "R_{2}^{SP}  (FT0C-TPCneg) ";
  fgVariableUnits[kR2SP_FT0CTPCNEG] = "";
  fgVariableNames[kR2SP_FT0ATPCPOS] = "R_{2}^{SP} (FT0A-TPCpos) ";
  fgVariableUnits[kR2SP_FT0ATPCPOS] = "";
  fgVariableNames[kR2SP_FT0ATPCNEG] = "R_{2}^{SP} (FT0A-TPCneg) ";
  fgVariableUnits[kR2SP_FT0ATPCNEG] = "";
  fgVariableNames[kR2EP_AB] = "R_{2}^{EP} (TPC-FT0A) ";
  fgVariableUnits[kR2EP_AB] = "";
  fgVariableNames[kR2EP_AC] = "R_{2}^{EP} (TPC-FT0C) ";
  fgVariableUnits[kR2EP_AC] = "";
  fgVariableNames[kR2EP_BC] = "R_{2}^{EP} (FT0C-FT0A) ";
  fgVariableUnits[kR2EP_BC] = "";
  fgVariableNames[kR2EP_FT0CTPCPOS] = "R_{2}^{EP} (FT0C-TPCpos) ";
  fgVariableUnits[kR2EP_FT0CTPCPOS] = "";
  fgVariableNames[kR2EP_FT0CTPCNEG] = "R_{2}^{EP}  (FT0C-TPCneg) ";
  fgVariableUnits[kR2EP_FT0CTPCNEG] = "";
  fgVariableNames[kR2EP_FT0ATPCPOS] = "R_{2}^{EP} (FT0A-TPCpos) ";
  fgVariableUnits[kR2EP_FT0ATPCPOS] = "";
  fgVariableNames[kR2EP_FT0ATPCNEG] = "R_{2}^{EP} (FT0A-TPCneg) ";
  fgVariableUnits[kR2EP_FT0ATPCNEG] = "";
  fgVariableNames[kR3SP] = "R_{3}^{SP} ";
  fgVariableUnits[kR3SP] = "";
  fgVariableNames[kR3EP] = "R_{3}^{EP} ";
  fgVariableUnits[kR3EP] = "";
  fgVariableNames[kNPairsPerEvent] = "number of pairs per event";
  fgVariableUnits[kNPairsPerEvent] = "";
  fgVariableNames[kNSelTracksForPairing] = "number of selected tracks for pairing";
  fgVariableUnits[kNSelTracksForPairing] = "";
  fgVariableNames[kPairMass] = "mass";
  fgVariableUnits[kPairMass] = "GeV/c2";
  fgVariableNames[kPairMassDau] = "mass dilepton";
  fgVariableUnits[kPairMassDau] = "GeV/c2";
  fgVariableNames[kDeltaMass] = "mass - dilepton mass";
  fgVariableUnits[kDeltaMass] = "GeV/c2";
  fgVariableNames[kMassDau] = "mass HF";
  fgVariableUnits[kMassDau] = "GeV/c2";
  fgVariableNames[kPairPt] = "p_{T}";
  fgVariableUnits[kPairPt] = "GeV/c";
  fgVariableNames[kPairEta] = "#eta";
  fgVariableUnits[kPairEta] = "";
  fgVariableNames[kPairRap] = "#rap";
  fgVariableUnits[kPairRap] = "";
  fgVariableNames[kPairPhi] = "#varphi";
  fgVariableUnits[kPairPhi] = "rad.";
  fgVariableNames[kPairPhiv] = "#varphi_{V}";
  fgVariableUnits[kPairPhiv] = "rad.";
  fgVariableNames[kDileptonHadronKstar] = "Dilepton-hadron k^{*}";
  fgVariableUnits[kDileptonHadronKstar] = "GeV/c^{2}";
  fgVariableNames[kDeltaEta] = "#Delta#eta";
  fgVariableUnits[kDeltaEta] = "";
  fgVariableNames[kDeltaPhi] = "#Delta#phi";
  fgVariableUnits[kDeltaPhi] = "rad.";
  fgVariableNames[kDeltaPhiSym] = "#Delta#phi";
  fgVariableUnits[kDeltaPhiSym] = "rad.";
  fgVariableNames[kCosChi] = "Cos#chi";
  fgVariableUnits[kCosChi] = "";
  fgVariableNames[kCosTheta] = "Cos#theta";
  fgVariableUnits[kCosTheta] = "";
  fgVariableNames[kPtDau] = "hadron P_{T}";
  fgVariableUnits[kPtDau] = "GeV/c";
  fgVariableNames[kEtaDau] = "hadron #eta";
  fgVariableUnits[kEtaDau] = "";
  fgVariableNames[kPhiDau] = "hadron #phi";
  fgVariableUnits[kPhiDau] = "";
  fgVariableNames[kCosThetaHE] = "cos#it{#theta}";
  fgVariableUnits[kCosThetaHE] = "";
  fgVariableNames[kPhiHE] = "#varphi_{HE}";
  fgVariableUnits[kPhiHE] = "rad.";
  fgVariableNames[kPhiTildeHE] = "#tilde{#varphi}_{HE}";
  fgVariableUnits[kPhiTildeHE] = "rad.";
  fgVariableNames[kCosThetaCS] = "cos#it{#theta}_{CS}";
  fgVariableUnits[kCosThetaCS] = "";
  fgVariableNames[kPhiCS] = "#varphi_{CS}";
  fgVariableUnits[kPhiCS] = "rad.";
  fgVariableNames[kPhiTildeCS] = "#tilde{#varphi}_{CS}";
  fgVariableUnits[kPhiTildeCS] = "rad.";
  fgVariableNames[kCosThetaGJB1] = "cos#it{#theta}_{GJ1}";
  fgVariableUnits[kCosThetaGJB1] = "";
  fgVariableNames[kPhiGJB1] = "#varphi_{GJ1}";
  fgVariableUnits[kPhiGJB1] = "rad.";
  fgVariableNames[kPhiTildeGJB1] = "#tilde{#varphi}_{GJ1}";
  fgVariableUnits[kPhiTildeGJB1] = "rad.";
  fgVariableNames[kCosThetaGJB2] = "cos#it{#theta}_{GJ2}";
  fgVariableUnits[kCosThetaGJB2] = "";
  fgVariableNames[kPhiGJB2] = "#varphi_{GJ2}";
  fgVariableUnits[kPhiGJB2] = "rad.";
  fgVariableNames[kPhiTildeGJB2] = "#tilde{#varphi}_{GJ2}";
  fgVariableUnits[kPhiTildeGJB2] = "rad.";
  fgVariableNames[kCosThetaPP] = "cos#it{#theta}_{PP}";
  fgVariableUnits[kCosThetaPP] = "";
  fgVariableNames[kPhiPP] = "#varphi_{PP}";
  fgVariableUnits[kPhiPP] = "rad.";
  fgVariableNames[kPhiTildePP] = "#tilde{#varphi}_{PP}";
  fgVariableUnits[kPhiTildePP] = "rad.";
  fgVariableNames[kCosThetaRM] = "cos#it{#theta}_{RM}";
  fgVariableUnits[kCosThetaRM] = "";
  fgVariableNames[kCosThetaStarTPC] = "cos#it{#theta}^{*}_{TPC}";
  fgVariableUnits[kCosThetaStarTPC] = "";
  fgVariableNames[kCosThetaStarFT0A] = "cos#it{#theta}^{*}_{FT0A}";
  fgVariableUnits[kCosThetaStarFT0A] = "";
  fgVariableNames[kCosThetaStarFT0C] = "cos#it{#theta}^{*}_{FT0C}";
  fgVariableUnits[kCosThetaStarFT0C] = "";
  fgVariableNames[kAbsCosThetaStarFT0C] = "|cos#it{#theta}^{*}_{FT0C}|";
  fgVariableUnits[kAbsCosThetaStarFT0C] = "";
  fgVariableNames[kCos2ThetaStarFT0C] = "cos^{2}#it{#theta}^{*}_{FT0C}";
  fgVariableUnits[kCos2ThetaStarFT0C] = "";
  fgVariableNames[kDeltaPhiPairFT0C] = "#Delta#phi_{pair, FT0C}";
  fgVariableUnits[kDeltaPhiPairFT0C] = "rad.";
  fgVariableNames[kCosThetaStarRandom] = "cos#it{#theta}^{*}_{Random}";
  fgVariableUnits[kCosThetaStarRandom] = "";
  fgVariableNames[kAbsCosThetaStarRandom] = "|cos#it{#theta}^{*}_{Random}|";
  fgVariableUnits[kAbsCosThetaStarRandom] = "";
  fgVariableNames[kCos2ThetaStarRandom] = "cos^{2}#it{#theta}^{*}_{Random}";
  fgVariableUnits[kCos2ThetaStarRandom] = "";
  fgVariableNames[kDeltaPhiPairRandom] = "#Delta#phi_{pair, Random}";
  fgVariableUnits[kDeltaPhiPairRandom] = "rad.";
  fgVariableNames[kMCCosThetaStar] = "cos#it{#theta}^{*}_{MC}";
  fgVariableUnits[kMCCosThetaStar] = "";
  fgVariableNames[kPairWeight] = "weight";
  fgVariableUnits[kPairWeight] = "";
  fgVariableNames[kCosPhiVP] = "cos#it{#varphi}_{VP}";
  fgVariableUnits[kCosPhiVP] = "";
  fgVariableNames[kPhiVP] = "#varphi_{VP} - #Psi_{2}";
  fgVariableUnits[kPhiVP] = "rad.";
  fgVariableNames[kDeltaPhiPair2] = "#Delta#phi";
  fgVariableUnits[kDeltaPhiPair2] = "rad.";
  fgVariableNames[kDeltaEtaPair2] = "#Delta#eta";
  fgVariableUnits[kDeltaEtaPair2] = "";
  fgVariableNames[kPsiPair] = "#Psi_{pair}";
  fgVariableUnits[kPsiPair] = "rad.";
  fgVariableNames[kDeltaPhiPair] = "#Delta#phi";
  fgVariableUnits[kDeltaPhiPair] = "rad.";
  fgVariableNames[kOpeningAngle] = "Opening angle";
  fgVariableUnits[kOpeningAngle] = "rad.";
  fgVariableNames[kQuadDCAabsXY] = "DCA_{xy}^{quad}";
  fgVariableUnits[kQuadDCAabsXY] = "cm";
  fgVariableNames[kQuadDCAsigXY] = "DCA_{xy}^{quad}";
  fgVariableUnits[kQuadDCAsigXY] = "#sigma";
  fgVariableNames[kQuadDCAabsZ] = "DCA_{z}^{quad}";
  fgVariableUnits[kQuadDCAabsZ] = "cm";
  fgVariableNames[kQuadDCAsigZ] = "DCA_{z}^{quad}";
  fgVariableUnits[kQuadDCAsigZ] = "#sigma";
  fgVariableNames[kQuadDCAsigXYZ] = "DCA_{xyz}^{quad}";
  fgVariableUnits[kQuadDCAsigXYZ] = "#sigma";
  fgVariableNames[kSignQuadDCAsigXY] = "signDCA_{xy}^{quad}";
  fgVariableUnits[kSignQuadDCAsigXY] = "#sigma";
  fgVariableNames[kTrackDCAsigXY] = "DCA_{xy}";
  fgVariableUnits[kTrackDCAsigXY] = "#sigma";
  fgVariableNames[kTrackDCAsigZ] = "DCA_{z}";
  fgVariableUnits[kTrackDCAsigZ] = "#sigma";
  fgVariableNames[kTrackDCAresXY] = "#Delta DCA_{xy}";
  fgVariableUnits[kTrackDCAresXY] = "cm";
  fgVariableNames[kTrackDCAresZ] = "#Delta DCA_{z}";
  fgVariableUnits[kTrackDCAresZ] = "cm";
  fgVariableNames[kBitMapIndex] = " ";
  fgVariableUnits[kBitMapIndex] = "";
  fgVariableNames[kMassCharmHadron] = "mass (charm hadron)";
  fgVariableUnits[kMassCharmHadron] = "GeV/c2";
  fgVariableNames[kPtCharmHadron] = "p_{T} (charm hadron)";
  fgVariableUnits[kPtCharmHadron] = "GeV/c";
  fgVariableNames[kRapCharmHadron] = "y (charm hadron)";
  fgVariableUnits[kRapCharmHadron] = " ";
  fgVariableNames[kPhiCharmHadron] = "#varphi (charm hadron)";
  fgVariableUnits[kPhiCharmHadron] = "rad.";
  fgVariableNames[kBdtCharmHadron] = "BDT score (charm hadron)";
  fgVariableUnits[kBdtCharmHadron] = " ";
  fgVariableNames[kDeltaPt] = "pT Reco - pT MC ";
  fgVariableUnits[kDeltaPt] = "GeV/c";
  fgVariableNames[kPtResolution] = "Resolution (pT Reco - pT MC) / pT MC";
  fgVariableUnits[kPtResolution] = "";
  fgVariableNames[kEtaResolution] = "Resolution (eta Reco - eta MC)";
  fgVariableUnits[kEtaResolution] = "";
  fgVariableNames[kIsDoubleGap] = "is double gap event";
  fgVariableUnits[kIsDoubleGap] = "";
  fgVariableNames[kIsSingleGapA] = "is single gap event side A";
  fgVariableUnits[kIsSingleGapA] = "";
  fgVariableNames[kIsSingleGapC] = "is single gap event side C";
  fgVariableUnits[kIsSingleGapC] = "";
  fgVariableNames[kIsSingleGap] = "is single gap event";
  fgVariableUnits[kIsSingleGap] = "";
  fgVariableNames[kIsNoGap] = "is no gap event";
  fgVariableUnits[kIsNoGap] = "";
  fgVariableNames[kIsITSUPCMode] = "UPC settings used";
  fgVariableUnits[kIsITSUPCMode] = "";
  fgVariableNames[kQuadMass] = "mass quadruplet";
  fgVariableUnits[kQuadMass] = "GeV/c2";
  fgVariableNames[kQuadPt] = "p_{T}";
  fgVariableUnits[kQuadPt] = "GeV/c";
  fgVariableNames[kQuadEta] = "#eta";
  fgVariableUnits[kQuadEta] = "";
  fgVariableNames[kQuadPhi] = "#varphi";
  fgVariableUnits[kQuadPhi] = "rad.";
  fgVariableNames[kCosthetaDileptonDitrack] = "cos#it{#theta}_{dilepton-ditrack}";
  fgVariableUnits[kCosthetaDileptonDitrack] = "";
  fgVariableNames[kDitrackMass] = "mass di-track";
  fgVariableUnits[kDitrackMass] = "GeV/c2";
  fgVariableNames[kDitrackPt] = "p_{T}";
  fgVariableUnits[kDitrackPt] = "GeV/c";
  fgVariableNames[kQ] = "mass difference";
  fgVariableUnits[kQ] = "GeV/c2";
  fgVariableNames[kDeltaR1] = "angular distance prong 1";
  fgVariableUnits[kDeltaR1] = "";
  fgVariableNames[kDeltaR2] = "angular distance prong 2";
  fgVariableUnits[kDeltaR2] = "";
  fgVariableNames[kDeltaR] = "angular distance";
  fgVariableUnits[kDeltaR] = "";
  fgVariableNames[kDeltaRLeptonTrackMin] = "min #DeltaR lepton-track";
  fgVariableUnits[kDeltaRLeptonTrackMin] = "";
  fgVariableNames[kDeltaRLeptonTrackMax] = "max #DeltaR lepton-track";
  fgVariableUnits[kDeltaRLeptonTrackMax] = "";
  fgVariableNames[kDeltaPhiDileptonDitrack] = "#Delta#varphi_{dilepton-ditrack}";
  fgVariableUnits[kDeltaPhiDileptonDitrack] = "rad.";
  fgVariableNames[kPtBalanceDileptonDitrack] = "p_{T} balance dilepton-ditrack";
  fgVariableUnits[kPtBalanceDileptonDitrack] = "";
  fgVariableNames[kCosThetaDileptonQuadHelicity] = "cos#it{#theta}_{HE}^{dilepton}";
  fgVariableUnits[kCosThetaDileptonQuadHelicity] = "";
  fgVariableNames[kCosThetaTrackDitrackHelicity] = "cos#it{#theta}_{HE}^{track}";
  fgVariableUnits[kCosThetaTrackDitrackHelicity] = "";
  fgVariableNames[kPhiDecayPlanes] = "angle between decay planes";
  fgVariableUnits[kPhiDecayPlanes] = "rad.";
  fgVariableNames[kCosOpenDileptonTrackMax] = "max cos#it{#theta}_{dilepton-track}";
  fgVariableUnits[kCosOpenDileptonTrackMax] = "";
  fgVariableNames[kCosOpenDileptonTrackMin] = "min cos#it{#theta}_{dilepton-track}";
  fgVariableUnits[kCosOpenDileptonTrackMin] = "";
  fgVariableNames[kCosOpenTracksQuadRest] = "cos#it{#theta}_{track-track}";
  fgVariableUnits[kCosOpenTracksQuadRest] = "";
  fgVariableNames[kV22m] = "v_{2}(2)_{#mu^{-}}";
  fgVariableUnits[kV22m] = "";
  fgVariableNames[kV24m] = "v_{2}(4)_{#mu^{-}}";
  fgVariableUnits[kV24m] = "";
  fgVariableNames[kV22p] = "v_{2}(2)_{#mu^{+}}";
  fgVariableUnits[kV22p] = "";
  fgVariableNames[kV24p] = "v_{2}(4)_{#mu^{+}}";
  fgVariableUnits[kV24p] = "";
  fgVariableNames[kV22ME] = "v_{2}(2)_{ME}";
  fgVariableUnits[kV22ME] = "";
  fgVariableNames[kV24ME] = "v_{2}(4)_{ME}";
  fgVariableUnits[kV24ME] = "";
  fgVariableNames[kWV22ME] = "W_{2}(2)_{ME}";
  fgVariableUnits[kWV22ME] = "";
  fgVariableNames[kWV24ME] = "W_{2}(4)_{ME}";
  fgVariableUnits[kWV24ME] = "";
  fgVariableNames[kS12] = "m_{12}^{2}";
  fgVariableUnits[kS12] = "GeV^{2}/c^{4}";
  fgVariableNames[kS13] = "m_{13}^{2}";
  fgVariableUnits[kS13] = "GeV^{2}/c^{4}";
  fgVariableNames[kS23] = "m_{23}^{2}";
  fgVariableUnits[kS23] = "GeV^{2}/c^{4}";
  fgVariableNames[kBdtBackground] = "kBdtBackground";
  fgVariableUnits[kBdtBackground] = " ";
  fgVariableNames[kBdtPrompt] = "kBdtPrompt";
  fgVariableUnits[kBdtPrompt] = " ";
  fgVariableNames[kBdtNonprompt] = "kBdtNonprompt";
  fgVariableUnits[kBdtNonprompt] = " ";
  fgVariableNames[kAmplitudeFT0A] = "FT0A amplitude";
  fgVariableUnits[kAmplitudeFT0A] = "a.u.";
  fgVariableNames[kAmplitudeFT0C] = "FT0C amplitude";
  fgVariableUnits[kAmplitudeFT0C] = "a.u.";
  fgVariableNames[kAmplitudeFT0M] = "FT0M amplitude";
  fgVariableUnits[kAmplitudeFT0M] = "a.u.";
  fgVariableNames[kTimeFT0A] = "FT0A time";
  fgVariableUnits[kTimeFT0A] = "ns";
  fgVariableNames[kTimeFT0C] = "FT0C time";
  fgVariableUnits[kTimeFT0C] = "ns";
  fgVariableNames[kTriggerMaskFT0] = "FT0 trigger mask";
  fgVariableUnits[kTriggerMaskFT0] = "";
  fgVariableNames[kNFiredChannelsFT0A] = "FT0A fired channels";
  fgVariableUnits[kNFiredChannelsFT0A] = "";
  fgVariableNames[kNFiredChannelsFT0C] = "FT0C fired channels";
  fgVariableUnits[kNFiredChannelsFT0C] = "";
  fgVariableNames[kAmplitudeFDDA] = "FDDA amplitude";
  fgVariableUnits[kAmplitudeFDDA] = "a.u.";
  fgVariableNames[kAmplitudeFDDC] = "FDDC amplitude";
  fgVariableUnits[kAmplitudeFDDC] = "a.u.";
  fgVariableNames[kTimeFDDA] = "FDDA time";
  fgVariableUnits[kTimeFDDA] = "ns";
  fgVariableNames[kTimeFDDC] = "FDDC time";
  fgVariableUnits[kTimeFDDC] = "ns";
  fgVariableNames[kTriggerMaskFDD] = "FDD trigger mask";
  fgVariableUnits[kTriggerMaskFDD] = "";
  fgVariableNames[kAmplitudeFV0A] = "FV0A amplitude";
  fgVariableUnits[kAmplitudeFV0A] = "a.u.";
  fgVariableNames[kTimeFV0A] = "FV0A time";
  fgVariableUnits[kTimeFV0A] = "ns";
  fgVariableNames[kTriggerMaskFV0A] = "FV0A trigger mask";
  fgVariableUnits[kTriggerMaskFV0A] = "";
  fgVariableNames[kNFiredChannelsFV0A] = "FV0A fired channels";
  fgVariableUnits[kNFiredChannelsFV0A] = "";
  fgVariableNames[kBBFT0Apf] = "FT0A BB pileup flag";
  fgVariableUnits[kBBFT0Apf] = "";
  fgVariableNames[kBGFT0Apf] = "FT0A BG pileup flag";
  fgVariableUnits[kBGFT0Apf] = "";
  fgVariableNames[kBBFT0Cpf] = "FT0C BB pileup flag";
  fgVariableUnits[kBBFT0Cpf] = "";
  fgVariableNames[kBGFT0Cpf] = "FT0C BG pileup flag";
  fgVariableUnits[kBGFT0Cpf] = "";
  fgVariableNames[kBBFV0Apf] = "FV0A BB pileup flag";
  fgVariableUnits[kBBFV0Apf] = "";
  fgVariableNames[kBGFV0Apf] = "FV0A BG pileup flag";
  fgVariableUnits[kBGFV0Apf] = "";
  fgVariableNames[kBBFDDApf] = "FDDA BB pileup flag";
  fgVariableUnits[kBBFDDApf] = "";
  fgVariableNames[kBGFDDApf] = "FDDA BG pileup flag";
  fgVariableUnits[kBGFDDApf] = "";
  fgVariableNames[kBBFDDCpf] = "FDDC BB pileup flag";
  fgVariableUnits[kBBFDDCpf] = "";
  fgVariableNames[kBGFDDCpf] = "FDDC BG pileup flag";
  fgVariableUnits[kBGFDDCpf] = "";
  fgVariableNames[kMultDensity] = "dNdeta ALICE3";
  fgVariableUnits[kMultDensity] = "";
  fgVariableNames[kCent] = "Centrality ALICE3";
  fgVariableUnits[kCent] = "";
  fgVariableNames[kMultPV] = "Mult PV ALICE3";
  fgVariableUnits[kMultPV] = "";
  fgVariableNames[kMultPVeta1] = "Mult PV ALICE3 in |eta| < 1";
  fgVariableUnits[kMultPVeta1] = "";
  fgVariableNames[kMultPVetaHalf] = "Mult PV ALICE3 in |eta| < 0.5";
  fgVariableUnits[kMultPVetaHalf] = "";
  fgVariableNames[kMultGlobalTracks] = "Mult global tracks ALICE3";
  fgVariableUnits[kMultGlobalTracks] = "";
  fgVariableNames[kMultGlobalTracksPV] = "Mult global tracks that are PV ALICE3";
  fgVariableUnits[kMultGlobalTracksPV] = "";
  fgVariableNames[kMultMCNParticlesAll] = "Multiplicity MC all";
  fgVariableUnits[kMultMCNParticlesAll] = "";
  fgVariableNames[kMultMCNParticlesEta25] = "Multiplicity MC |eta| < 2.5";
  fgVariableUnits[kMultMCNParticlesEta25] = "";
  fgVariableNames[kMultMCNParticlesEta125] = "Multiplicity MC |eta| < 1.25";
  fgVariableUnits[kMultMCNParticlesEta125] = "";
  fgVariableNames[kMultMCNParticlesEta09] = "Multiplicity MC |eta| < 0.9";
  fgVariableUnits[kMultMCNParticlesEta09] = "";
  fgVariableNames[kIsReconstructed] = "is track reconstructed";
  fgVariableUnits[kIsReconstructed] = "";
  fgVariableNames[kNSiliconHits] = "Number of hits in silicon layers";
  fgVariableUnits[kNSiliconHits] = "";
  fgVariableNames[kNTPCHits] = "Number of TPC hits";
  fgVariableUnits[kNTPCHits] = "";
  fgVariableNames[kOTTOTSignal] = "time over threshold signal in OT";
  fgVariableUnits[kOTTOTSignal] = "";
  fgVariableNames[kOTnSigmaEl] = "n #sigma_{e}^{OT}";
  fgVariableUnits[kOTnSigmaEl] = "";
  fgVariableNames[kOTnSigmaMu] = "n #sigma_{Mu}^{OT}";
  fgVariableUnits[kOTnSigmaMu] = "";
  fgVariableNames[kOTnSigmaPi] = "n #sigma_{Pi}^{OT}";
  fgVariableUnits[kOTnSigmaPi] = "";
  fgVariableNames[kOTnSigmaKa] = "n #sigma_{Ka}^{OT}";
  fgVariableUnits[kOTnSigmaKa] = "";
  fgVariableNames[kOTnSigmaPr] = "n #sigma_{Pr}^{OT}";
  fgVariableUnits[kOTnSigmaPr] = "";
  fgVariableNames[kOTnSigmaDe] = "n #sigma_{De}^{OT}";
  fgVariableUnits[kOTnSigmaDe] = "";
  fgVariableNames[kOTnSigmaTr] = "n #sigma_{Tr}^{OT}";
  fgVariableUnits[kOTnSigmaTr] = "";
  fgVariableNames[kOTnSigmaHe3] = "n #sigma_{He3}^{OT}";
  fgVariableUnits[kOTnSigmaHe3] = "";
  fgVariableNames[kOTnSigmaAl] = "n #sigma_{Al}^{OT}";
  fgVariableUnits[kOTnSigmaAl] = "";
  fgVariableNames[kHasRICHSig] = "Has signal in RICH barrel";
  fgVariableUnits[kHasRICHSig] = "";
  fgVariableNames[kHasRICHSigInGas] = "Has signal in RICH gas radiator";
  fgVariableUnits[kHasRICHSigInGas] = "";
  fgVariableNames[kHasRICHSigEl] = "Has El signal in RICH";
  fgVariableUnits[kHasRICHSigEl] = "";
  fgVariableNames[kHasRICHSigMu] = "Has Mu signal in RICH";
  fgVariableUnits[kHasRICHSigMu] = "";
  fgVariableNames[kHasRICHSigPi] = "Has Pi signal in RICH";
  fgVariableUnits[kHasRICHSigPi] = "";
  fgVariableNames[kHasRICHSigKa] = "Has Ka signal in RICH";
  fgVariableUnits[kHasRICHSigKa] = "";
  fgVariableNames[kHasRICHSigPr] = "Has Pr signal in RICH";
  fgVariableUnits[kHasRICHSigPr] = "";
  fgVariableNames[kHasRICHSigDe] = "Has De signal in RICH";
  fgVariableUnits[kHasRICHSigDe] = "";
  fgVariableNames[kHasRICHSigTr] = "Has Tr signal in RICH";
  fgVariableUnits[kHasRICHSigTr] = "";
  fgVariableNames[kHasRICHSigHe3] = "Has He3 signal in RICH";
  fgVariableUnits[kHasRICHSigHe3] = "";
  fgVariableNames[kHasRICHSigAl] = "Has Al signal in RICH";
  fgVariableUnits[kHasRICHSigAl] = "";
  fgVariableNames[kRICHnSigmaEl] = "n #sigma_{El}^{RHICH}";
  fgVariableUnits[kRICHnSigmaEl] = "";
  fgVariableNames[kRICHnSigmaMu] = "n #sigma_{Mu}^{RHICH}";
  fgVariableUnits[kRICHnSigmaMu] = "";
  fgVariableNames[kRICHnSigmaPi] = "n #sigma_{Pi}^{RHICH}";
  fgVariableUnits[kRICHnSigmaPi] = "";
  fgVariableNames[kRICHnSigmaKa] = "n #sigma_{Ka}^{RHICH}";
  fgVariableUnits[kRICHnSigmaKa] = "";
  fgVariableNames[kRICHnSigmaPr] = "n #sigma_{Pr}^{RHICH}";
  fgVariableUnits[kRICHnSigmaPr] = "";
  fgVariableNames[kRICHnSigmaDe] = "n #sigma_{De}^{RHICH}";
  fgVariableUnits[kRICHnSigmaDe] = "";
  fgVariableNames[kRICHnSigmaTr] = "n #sigma_{Tr}^{RHICH}";
  fgVariableUnits[kRICHnSigmaTr] = "";
  fgVariableNames[kRICHnSigmaHe3] = "n #sigma_{He3}^{RHICH}";
  fgVariableUnits[kRICHnSigmaHe3] = "";
  fgVariableNames[kRICHnSigmaAl] = "n #sigma_{Al}^{RHICH}";
  fgVariableUnits[kRICHnSigmaAl] = "";
  fgVariableNames[kRICHSeparationKPi] = "RICH Separation power between K/#pi";
  fgVariableUnits[kRICHSeparationKPi] = "";
  fgVariableNames[kRICHSeparationKPr] = "RICH Separation power between K/p";
  fgVariableUnits[kRICHSeparationKPr] = "";
  fgVariableNames[kRICHSeparationKEl] = "RICH Separation power between K/el";
  fgVariableUnits[kRICHSeparationKEl] = "";
  fgVariableNames[kRICHSeparationPiPr] = "RICH Separation power between #pi/p";
  fgVariableUnits[kRICHSeparationPiPr] = "";
  fgVariableNames[kRICHSeparationPiEl] = "RICH Separation power between #pi/el";
  fgVariableUnits[kRICHSeparationPiEl] = "";
  fgVariableNames[kRICHSeparationPrEl] = "RICH Separation power between p/el";
  fgVariableUnits[kRICHSeparationPrEl] = "";
  fgVariableNames[kInnerTOFSeparationKPi] = "iTOF Separation power between K/#pi";
  fgVariableUnits[kInnerTOFSeparationKPi] = "";
  fgVariableNames[kInnerTOFSeparationKPr] = "iTOF Separation power between K/p";
  fgVariableUnits[kInnerTOFSeparationKPr] = "";
  fgVariableNames[kInnerTOFSeparationKEl] = "iTOF Separation power between K/el";
  fgVariableUnits[kInnerTOFSeparationKEl] = "";
  fgVariableNames[kInnerTOFSeparationPiPr] = "iTOF Separation power between #pi/p";
  fgVariableUnits[kInnerTOFSeparationPiPr] = "";
  fgVariableNames[kInnerTOFSeparationPiEl] = "iTOF Separation power between #pi/el";
  fgVariableUnits[kInnerTOFSeparationPiEl] = "";
  fgVariableNames[kInnerTOFSeparationPrEl] = "iTOF Separation power between p/el";
  fgVariableUnits[kInnerTOFSeparationPrEl] = "";
  fgVariableNames[kOuterTOFSeparationKPi] = "oTOF Separation power between K/#pi";
  fgVariableUnits[kOuterTOFSeparationKPi] = "";
  fgVariableNames[kOuterTOFSeparationKPr] = "oTOF Separation power between K/p";
  fgVariableUnits[kOuterTOFSeparationKPr] = "";
  fgVariableNames[kOuterTOFSeparationKEl] = "oTOF Separation power between K/el";
  fgVariableUnits[kOuterTOFSeparationKEl] = "";
  fgVariableNames[kOuterTOFSeparationPiPr] = "oTOF Separation power between #pi/p";
  fgVariableUnits[kOuterTOFSeparationPiPr] = "";
  fgVariableNames[kOuterTOFSeparationPiEl] = "oTOF Separation power between #pi/el";
  fgVariableUnits[kOuterTOFSeparationPiEl] = "";
  fgVariableNames[kOuterTOFSeparationPrEl] = "oTOF Separation power between p/el";
  fgVariableUnits[kOuterTOFSeparationPrEl] = "";
  fgVariableNames[kTOFEventTime] = "Event time reconstructed with ALICE3 TOF";
  fgVariableUnits[kTOFEventTime] = "ns";
  fgVariableNames[kTOFEventTimeErr] = "Event time error reconstructed with ALICE3 TOF";
  fgVariableUnits[kTOFEventTimeErr] = "ns";
  fgVariableNames[koTOFBeta] = "oTOF #beta";
  fgVariableUnits[koTOFBeta] = "";
  fgVariableNames[kOuterTOFnSigmaEl] = "n #sigma_{El}^{oTOF}";
  fgVariableUnits[kOuterTOFnSigmaEl] = "";
  fgVariableNames[kOuterTOFnSigmaMu] = "n #sigma_{Mu}^{oTOF}";
  fgVariableUnits[kOuterTOFnSigmaMu] = "";
  fgVariableNames[kOuterTOFnSigmaPi] = "n #sigma_{Pi}^{oTOF}";
  fgVariableUnits[kOuterTOFnSigmaPi] = "";
  fgVariableNames[kOuterTOFnSigmaKa] = "n #sigma_{Ka}^{oTOF}";
  fgVariableUnits[kOuterTOFnSigmaKa] = "";
  fgVariableNames[kOuterTOFnSigmaPr] = "n #sigma_{Pr}^{oTOF}";
  fgVariableUnits[kOuterTOFnSigmaPr] = "";
  fgVariableNames[kOuterTOFnSigmaDe] = "n #sigma_{De}^{oTOF}";
  fgVariableUnits[kOuterTOFnSigmaDe] = "";
  fgVariableNames[kOuterTOFnSigmaTr] = "n #sigma_{Tr}^{oTOF}";
  fgVariableUnits[kOuterTOFnSigmaTr] = "";
  fgVariableNames[kOuterTOFnSigmaHe3] = "n #sigma_{He3}^{oTOF}";
  fgVariableUnits[kOuterTOFnSigmaHe3] = "";
  fgVariableNames[kOuterTOFnSigmaAl] = "n #sigma_{Al}^{oTOF}";
  fgVariableUnits[kOuterTOFnSigmaAl] = "";
  fgVariableNames[kiTOFBeta] = "iTOF #beta";
  fgVariableUnits[kiTOFBeta] = "";
  fgVariableNames[kInnerTOFnSigmaEl] = "n #sigma_{El}^{iTOF}";
  fgVariableUnits[kInnerTOFnSigmaEl] = "";
  fgVariableNames[kInnerTOFnSigmaMu] = "n #sigma_{Mu}^{iTOF}";
  fgVariableUnits[kInnerTOFnSigmaMu] = "";
  fgVariableNames[kInnerTOFnSigmaPi] = "n #sigma_{Pi}^{iTOF}";
  fgVariableUnits[kInnerTOFnSigmaPi] = "";
  fgVariableNames[kInnerTOFnSigmaKa] = "n #sigma_{Ka}^{iTOF}";
  fgVariableUnits[kInnerTOFnSigmaKa] = "";
  fgVariableNames[kInnerTOFnSigmaPr] = "n #sigma_{Pr}^{iTOF}";
  fgVariableUnits[kInnerTOFnSigmaPr] = "";
  fgVariableNames[kInnerTOFnSigmaDe] = "n #sigma_{De}^{iTOF}";
  fgVariableUnits[kInnerTOFnSigmaDe] = "";
  fgVariableNames[kInnerTOFnSigmaTr] = "n #sigma_{Tr}^{iTOF}";
  fgVariableUnits[kInnerTOFnSigmaTr] = "";
  fgVariableNames[kInnerTOFnSigmaHe3] = "n #sigma_{He3}^{iTOF}";
  fgVariableUnits[kInnerTOFnSigmaHe3] = "";
  fgVariableNames[kInnerTOFnSigmaAl] = "n #sigma_{Al}^{iTOF}";
  fgVariableUnits[kInnerTOFnSigmaAl] = "";

  // Set the variables short names map. This is needed for dynamic configuration via JSON files
  fgVarNamesMap["kNothing"] = kNothing;
  fgVarNamesMap["kRunNo"] = kRunNo;
  fgVarNamesMap["kTFNBCs"] = kTFNBCs;
  fgVarNamesMap["kTFNCollisions"] = kTFNCollisions;
  fgVarNamesMap["kTFNMCCollisions"] = kTFNMCCollisions;
  fgVarNamesMap["kTFNTracks"] = kTFNTracks;
  fgVarNamesMap["kTFNMuons"] = kTFNMuons;
  fgVarNamesMap["kTFNMFTs"] = kTFNMFTs;
  fgVarNamesMap["kNRunWiseVariables"] = kNRunWiseVariables;
  fgVarNamesMap["kTimestamp"] = kTimestamp;
  fgVarNamesMap["kTimeFromSOR"] = kTimeFromSOR;
  fgVarNamesMap["kCollisionTime"] = kCollisionTime;
  fgVarNamesMap["kCollisionTimeRes"] = kCollisionTimeRes;
  fgVarNamesMap["kBC"] = kBC;
  fgVarNamesMap["kBCOrbit"] = kBCOrbit;
  fgVarNamesMap["kCollisionRandom"] = kCollisionRandom;
  fgVarNamesMap["kIsPhysicsSelection"] = kIsPhysicsSelection;
  fgVarNamesMap["kIsRCTSelected"] = kIsRCTSelected;
  fgVarNamesMap["kIsTVXTriggered"] = kIsTVXTriggered;
  fgVarNamesMap["kIsNoTFBorder"] = kIsNoTFBorder;
  fgVarNamesMap["kIsNoITSROFBorder"] = kIsNoITSROFBorder;
  fgVarNamesMap["kIsNoITSROFBorderRecomputed"] = kIsNoITSROFBorderRecomputed;
  fgVarNamesMap["kIsNoSameBunch"] = kIsNoSameBunch;
  fgVarNamesMap["kIsGoodZvtxFT0vsPV"] = kIsGoodZvtxFT0vsPV;
  fgVarNamesMap["kIsVertexITSTPC"] = kIsVertexITSTPC;
  fgVarNamesMap["kIsVertexTOFmatched"] = kIsVertexTOFmatched;
  fgVarNamesMap["kIsSel8"] = kIsSel8;
  fgVarNamesMap["kIsGoodITSLayer3"] = kIsGoodITSLayer3;
  fgVarNamesMap["kIsGoodITSLayer0123"] = kIsGoodITSLayer0123;
  fgVarNamesMap["kIsGoodITSLayersAll"] = kIsGoodITSLayersAll;
  fgVarNamesMap["kIsTriggerZNAZNC"] = kIsTriggerZNAZNC;
  fgVarNamesMap["kIsINT7"] = kIsINT7;
  fgVarNamesMap["kIsEMC7"] = kIsEMC7;
  fgVarNamesMap["kIsINT7inMUON"] = kIsINT7inMUON;
  fgVarNamesMap["kIsMuonSingleLowPt7"] = kIsMuonSingleLowPt7;
  fgVarNamesMap["kIsMuonSingleHighPt7"] = kIsMuonSingleHighPt7;
  fgVarNamesMap["kIsMuonUnlikeLowPt7"] = kIsMuonUnlikeLowPt7;
  fgVarNamesMap["kIsMuonLikeLowPt7"] = kIsMuonLikeLowPt7;
  fgVarNamesMap["kIsCUP8"] = kIsCUP8;
  fgVarNamesMap["kIsCUP9"] = kIsCUP9;
  fgVarNamesMap["kIsMUP10"] = kIsMUP10;
  fgVarNamesMap["kIsMUP11"] = kIsMUP11;
  fgVarNamesMap["kVtxX"] = kVtxX;
  fgVarNamesMap["kVtxY"] = kVtxY;
  fgVarNamesMap["kVtxZ"] = kVtxZ;
  fgVarNamesMap["kVtxNcontrib"] = kVtxNcontrib;
  fgVarNamesMap["kVtxNcontribReal"] = kVtxNcontribReal;
  fgVarNamesMap["kMultNtrkGlobal"] = kMultNtrkGlobal;
  fgVarNamesMap["kMultCorrelationSigma"] = kMultCorrelationSigma;
  fgVarNamesMap["kVtxCovXX"] = kVtxCovXX;
  fgVarNamesMap["kVtxCovXY"] = kVtxCovXY;
  fgVarNamesMap["kVtxCovXZ"] = kVtxCovXZ;
  fgVarNamesMap["kVtxCovYY"] = kVtxCovYY;
  fgVarNamesMap["kVtxCovYZ"] = kVtxCovYZ;
  fgVarNamesMap["kVtxCovZZ"] = kVtxCovZZ;
  fgVarNamesMap["kVtxChi2"] = kVtxChi2;
  fgVarNamesMap["kCentVZERO"] = kCentVZERO;
  fgVarNamesMap["kCentFT0C"] = kCentFT0C;
  fgVarNamesMap["kCentFT0A"] = kCentFT0A;
  fgVarNamesMap["kCentFT0M"] = kCentFT0M;
  fgVarNamesMap["kMultTPC"] = kMultTPC;
  fgVarNamesMap["kMultFV0A"] = kMultFV0A;
  fgVarNamesMap["kMultFV0C"] = kMultFV0C;
  fgVarNamesMap["kMultFT0A"] = kMultFT0A;
  fgVarNamesMap["kMultFT0C"] = kMultFT0C;
  fgVarNamesMap["kMultFDDA"] = kMultFDDA;
  fgVarNamesMap["kMultFDDC"] = kMultFDDC;
  fgVarNamesMap["kMultZNA"] = kMultZNA;
  fgVarNamesMap["kMultZNC"] = kMultZNC;
  fgVarNamesMap["kMultTracklets"] = kMultTracklets;
  fgVarNamesMap["kMultDimuons"] = kMultDimuons;
  fgVarNamesMap["kMultDimuonsME"] = kMultDimuonsME;
  fgVarNamesMap["kMultNTracksHasITS"] = kMultNTracksHasITS;
  fgVarNamesMap["kMultNTracksHasTPC"] = kMultNTracksHasTPC;
  fgVarNamesMap["kMultNTracksHasTOF"] = kMultNTracksHasTOF;
  fgVarNamesMap["kMultNTracksHasTRD"] = kMultNTracksHasTRD;
  fgVarNamesMap["kMultNTracksITSOnly"] = kMultNTracksITSOnly;
  fgVarNamesMap["kMultNTracksTPCOnly"] = kMultNTracksTPCOnly;
  fgVarNamesMap["kMultNTracksITSTPC"] = kMultNTracksITSTPC;
  fgVarNamesMap["kMultNTracksPVeta1"] = kMultNTracksPVeta1;
  fgVarNamesMap["kMultNTracksPVetaHalf"] = kMultNTracksPVetaHalf;
  fgVarNamesMap["kTrackOccupancyInTimeRange"] = kTrackOccupancyInTimeRange;
  fgVarNamesMap["kFT0COccupancyInTimeRange"] = kFT0COccupancyInTimeRange;
  fgVarNamesMap["kNoCollInTimeRangeStandard"] = kNoCollInTimeRangeStandard;
  fgVarNamesMap["kMultAllTracksTPCOnly"] = kMultAllTracksTPCOnly;
  fgVarNamesMap["kMultAllTracksITSTPC"] = kMultAllTracksITSTPC;
  fgVarNamesMap["kNTPCpileupContribA"] = kNTPCpileupContribA;
  fgVarNamesMap["kNTPCpileupContribC"] = kNTPCpileupContribC;
  fgVarNamesMap["kNTPCpileupZA"] = kNTPCpileupZA;
  fgVarNamesMap["kNTPCpileupZC"] = kNTPCpileupZC;
  fgVarNamesMap["kNTPCtracksInPast"] = kNTPCtracksInPast;
  fgVarNamesMap["kNTPCtracksInFuture"] = kNTPCtracksInFuture;
  fgVarNamesMap["kNTPCcontribLongA"] = kNTPCcontribLongA;
  fgVarNamesMap["kNTPCcontribLongC"] = kNTPCcontribLongC;
  fgVarNamesMap["kNTPCmeanTimeLongA"] = kNTPCmeanTimeLongA;
  fgVarNamesMap["kNTPCmeanTimeLongC"] = kNTPCmeanTimeLongC;
  fgVarNamesMap["kNTPCmedianTimeLongA"] = kNTPCmedianTimeLongA;
  fgVarNamesMap["kNTPCmedianTimeLongC"] = kNTPCmedianTimeLongC;
  fgVarNamesMap["kNTPCcontribShortA"] = kNTPCcontribShortA;
  fgVarNamesMap["kNTPCcontribShortC"] = kNTPCcontribShortC;
  fgVarNamesMap["kNTPCmeanTimeShortA"] = kNTPCmeanTimeShortA;
  fgVarNamesMap["kNTPCmeanTimeShortC"] = kNTPCmeanTimeShortC;
  fgVarNamesMap["kNTPCmedianTimeShortA"] = kNTPCmedianTimeShortA;
  fgVarNamesMap["kNTPCmedianTimeShortC"] = kNTPCmedianTimeShortC;
  fgVarNamesMap["kTagHasCollisionInITSROF"] = kTagHasCollisionInITSROF;
  fgVarNamesMap["kTagHasCollisionInPreviousITSROF"] = kTagHasCollisionInPreviousITSROF;
  fgVarNamesMap["kTagHasCollisionInNextITSROF"] = kTagHasCollisionInNextITSROF;
  fgVarNamesMap["kTagHasHadronicCollisionInITSROF"] = kTagHasHadronicCollisionInITSROF;
  fgVarNamesMap["kTagHasHadronicCollisionInPreviousITSROF"] = kTagHasHadronicCollisionInPreviousITSROF;
  fgVarNamesMap["kTagHasHadronicCollisionInNextITSROF"] = kTagHasHadronicCollisionInNextITSROF;
  fgVarNamesMap["kDCAzBimodalityCoefficient"] = kDCAzBimodalityCoefficient;
  fgVarNamesMap["kDCAzBimodalityCoefficientBinned"] = kDCAzBimodalityCoefficientBinned;
  fgVarNamesMap["kDCAzBimodalityCoefficientBinnedTrimmed1"] = kDCAzBimodalityCoefficientBinnedTrimmed1;
  fgVarNamesMap["kDCAzBimodalityCoefficientBinnedTrimmed2"] = kDCAzBimodalityCoefficientBinnedTrimmed2;
  fgVarNamesMap["kDCAzBimodalityCoefficientBinnedTrimmed3"] = kDCAzBimodalityCoefficientBinnedTrimmed3;
  fgVarNamesMap["kDCAzMean"] = kDCAzMean;
  fgVarNamesMap["kDCAzMeanBinnedTrimmed1"] = kDCAzMeanBinnedTrimmed1;
  fgVarNamesMap["kDCAzMeanBinnedTrimmed2"] = kDCAzMeanBinnedTrimmed2;
  fgVarNamesMap["kDCAzMeanBinnedTrimmed3"] = kDCAzMeanBinnedTrimmed3;
  fgVarNamesMap["kDCAzRMS"] = kDCAzRMS;
  fgVarNamesMap["kDCAzRMSBinnedTrimmed1"] = kDCAzRMSBinnedTrimmed1;
  fgVarNamesMap["kDCAzRMSBinnedTrimmed2"] = kDCAzRMSBinnedTrimmed2;
  fgVarNamesMap["kDCAzRMSBinnedTrimmed3"] = kDCAzRMSBinnedTrimmed3;
  fgVarNamesMap["kDCAzSkewness"] = kDCAzSkewness;
  fgVarNamesMap["kDCAzKurtosis"] = kDCAzKurtosis;
  fgVarNamesMap["kDCAzFracAbove100um"] = kDCAzFracAbove100um;
  fgVarNamesMap["kDCAzFracAbove200um"] = kDCAzFracAbove200um;
  fgVarNamesMap["kDCAzFracAbove500um"] = kDCAzFracAbove500um;
  fgVarNamesMap["kDCAzFracAbove1mm"] = kDCAzFracAbove1mm;
  fgVarNamesMap["kDCAzFracAbove2mm"] = kDCAzFracAbove2mm;
  fgVarNamesMap["kDCAzFracAbove5mm"] = kDCAzFracAbove5mm;
  fgVarNamesMap["kDCAzFracAbove10mm"] = kDCAzFracAbove10mm;
  fgVarNamesMap["kDCAzNPeaks"] = kDCAzNPeaks;
  fgVarNamesMap["kDCAzNPeaksTrimmed1"] = kDCAzNPeaksTrimmed1;
  fgVarNamesMap["kDCAzNPeaksTrimmed2"] = kDCAzNPeaksTrimmed2;
  fgVarNamesMap["kDCAzNPeaksTrimmed3"] = kDCAzNPeaksTrimmed3;
  fgVarNamesMap["kMCEventGeneratorId"] = kMCEventGeneratorId;
  fgVarNamesMap["kMCEventSubGeneratorId"] = kMCEventSubGeneratorId;
  fgVarNamesMap["kMCVtxX"] = kMCVtxX;
  fgVarNamesMap["kMCVtxY"] = kMCVtxY;
  fgVarNamesMap["kMCVtxZ"] = kMCVtxZ;
  fgVarNamesMap["kVtxDeltaX"] = kVtxDeltaX;
  fgVarNamesMap["kVtxDeltaY"] = kVtxDeltaY;
  fgVarNamesMap["kVtxDeltaZ"] = kVtxDeltaZ;
  fgVarNamesMap["kVtxDeltaXYZ"] = kVtxDeltaXYZ;
  fgVarNamesMap["kVtxMatchChi2"] = kVtxMatchChi2;
  fgVarNamesMap["kMCEventTime"] = kMCEventTime;
  fgVarNamesMap["kMCEventWeight"] = kMCEventWeight;
  fgVarNamesMap["kMCEventImpParam"] = kMCEventImpParam;
  fgVarNamesMap["kMCEventPlaneAngle"] = kMCEventPlaneAngle;
  fgVarNamesMap["kMCEventCentrFT0C"] = kMCEventCentrFT0C;
  fgVarNamesMap["kMultMCNParticlesEta05"] = kMultMCNParticlesEta05;
  fgVarNamesMap["kMultMCNParticlesEta08"] = kMultMCNParticlesEta08;
  fgVarNamesMap["kMultMCNParticlesEta10"] = kMultMCNParticlesEta10;
  fgVarNamesMap["kMultMCGlobalParticles"] = kMultMCGlobalParticles;
  fgVarNamesMap["kQ1ZNAX"] = kQ1ZNAX;
  fgVarNamesMap["kQ1ZNAY"] = kQ1ZNAY;
  fgVarNamesMap["kQ1ZNCX"] = kQ1ZNCX;
  fgVarNamesMap["kQ1ZNCY"] = kQ1ZNCY;
  fgVarNamesMap["KIntercalibZNA"] = KIntercalibZNA;
  fgVarNamesMap["KIntercalibZNC"] = KIntercalibZNC;
  fgVarNamesMap["kQ1ZNACXX"] = kQ1ZNACXX;
  fgVarNamesMap["kQ1ZNACYY"] = kQ1ZNACYY;
  fgVarNamesMap["kQ1ZNACYX"] = kQ1ZNACYX;
  fgVarNamesMap["kQ1ZNACXY"] = kQ1ZNACXY;
  fgVarNamesMap["kQ1X0A"] = kQ1X0A;
  fgVarNamesMap["kQ1Y0A"] = kQ1Y0A;
  fgVarNamesMap["kQ1X0B"] = kQ1X0B;
  fgVarNamesMap["kQ1Y0B"] = kQ1Y0B;
  fgVarNamesMap["kQ1X0C"] = kQ1X0C;
  fgVarNamesMap["kQ1Y0C"] = kQ1Y0C;
  fgVarNamesMap["kQ2X0A"] = kQ2X0A;
  fgVarNamesMap["kQ2Y0A"] = kQ2Y0A;
  fgVarNamesMap["kQ2X0APOS"] = kQ2X0APOS;
  fgVarNamesMap["kQ2Y0APOS"] = kQ2Y0APOS;
  fgVarNamesMap["kQ2X0ANEG"] = kQ2X0ANEG;
  fgVarNamesMap["kQ2Y0ANEG"] = kQ2Y0ANEG;
  fgVarNamesMap["kQ2X0B"] = kQ2X0B;
  fgVarNamesMap["kQ2Y0B"] = kQ2Y0B;
  fgVarNamesMap["kQ2X0C"] = kQ2X0C;
  fgVarNamesMap["kQ2Y0C"] = kQ2Y0C;
  fgVarNamesMap["kQ2YYAB"] = kQ2YYAB;
  fgVarNamesMap["kQ2XXAB"] = kQ2XXAB;
  fgVarNamesMap["kQ2XYAB"] = kQ2XYAB;
  fgVarNamesMap["kQ2YXAB"] = kQ2YXAB;
  fgVarNamesMap["kQ2YYAC"] = kQ2YYAC;
  fgVarNamesMap["kQ2XXAC"] = kQ2XXAC;
  fgVarNamesMap["kQ2XYAC"] = kQ2XYAC;
  fgVarNamesMap["kQ2YXAC"] = kQ2YXAC;
  fgVarNamesMap["kQ2YYBC"] = kQ2YYBC;
  fgVarNamesMap["kQ2XXBC"] = kQ2XXBC;
  fgVarNamesMap["kQ2XYBC"] = kQ2XYBC;
  fgVarNamesMap["kQ2YXBC"] = kQ2YXBC;
  fgVarNamesMap["kMultA"] = kMultA;
  fgVarNamesMap["kMultAPOS"] = kMultAPOS;
  fgVarNamesMap["kMultANEG"] = kMultANEG;
  fgVarNamesMap["kMultB"] = kMultB;
  fgVarNamesMap["kMultC"] = kMultC;
  fgVarNamesMap["kQ3X0A"] = kQ3X0A;
  fgVarNamesMap["kQ3Y0A"] = kQ3Y0A;
  fgVarNamesMap["kQ3X0B"] = kQ3X0B;
  fgVarNamesMap["kQ3Y0B"] = kQ3Y0B;
  fgVarNamesMap["kQ3X0C"] = kQ3X0C;
  fgVarNamesMap["kQ3Y0C"] = kQ3Y0C;
  fgVarNamesMap["kQ4X0A"] = kQ4X0A;
  fgVarNamesMap["kQ4Y0A"] = kQ4Y0A;
  fgVarNamesMap["kQ4X0B"] = kQ4X0B;
  fgVarNamesMap["kQ4Y0B"] = kQ4Y0B;
  fgVarNamesMap["kQ4X0C"] = kQ4X0C;
  fgVarNamesMap["kQ4Y0C"] = kQ4Y0C;
  fgVarNamesMap["kR2SP_AB"] = kR2SP_AB;
  fgVarNamesMap["kR2SP_AC"] = kR2SP_AC;
  fgVarNamesMap["kR2SP_BC"] = kR2SP_BC;
  fgVarNamesMap["kWR2SP_AB"] = kWR2SP_AB;
  fgVarNamesMap["kWR2SP_AC"] = kWR2SP_AC;
  fgVarNamesMap["kWR2SP_BC"] = kWR2SP_BC;
  fgVarNamesMap["kR2SP_AB_Im"] = kR2SP_AB_Im;
  fgVarNamesMap["kR2SP_AC_Im"] = kR2SP_AC_Im;
  fgVarNamesMap["kR2SP_BC_Im"] = kR2SP_BC_Im;
  fgVarNamesMap["kWR2SP_AB_Im"] = kWR2SP_AB_Im;
  fgVarNamesMap["kWR2SP_AC_Im"] = kWR2SP_AC_Im;
  fgVarNamesMap["kWR2SP_BC_Im"] = kWR2SP_BC_Im;
  fgVarNamesMap["kR2SP_FT0CTPCPOS"] = kR2SP_FT0CTPCPOS;
  fgVarNamesMap["kR2SP_FT0CTPCNEG"] = kR2SP_FT0CTPCNEG;
  fgVarNamesMap["kR2SP_FT0ATPCPOS"] = kR2SP_FT0ATPCPOS;
  fgVarNamesMap["kR2SP_FT0ATPCNEG"] = kR2SP_FT0ATPCNEG;
  fgVarNamesMap["kR2SP_FT0MTPCPOS"] = kR2SP_FT0MTPCPOS;
  fgVarNamesMap["kR2SP_FT0MTPCNEG"] = kR2SP_FT0MTPCNEG;
  fgVarNamesMap["kR2SP_FV0ATPCPOS"] = kR2SP_FV0ATPCPOS;
  fgVarNamesMap["kR2SP_FV0ATPCNEG"] = kR2SP_FV0ATPCNEG;
  fgVarNamesMap["kR3SP"] = kR3SP;
  fgVarNamesMap["kR2EP_AB"] = kR2EP_AB;
  fgVarNamesMap["kR2EP_AC"] = kR2EP_AC;
  fgVarNamesMap["kR2EP_BC"] = kR2EP_BC;
  fgVarNamesMap["kWR2EP_AB"] = kWR2EP_AB;
  fgVarNamesMap["kWR2EP_AC"] = kWR2EP_AC;
  fgVarNamesMap["kWR2EP_BC"] = kWR2EP_BC;
  fgVarNamesMap["kR2EP_AB_Im"] = kR2EP_AB_Im;
  fgVarNamesMap["kR2EP_AC_Im"] = kR2EP_AC_Im;
  fgVarNamesMap["kR2EP_BC_Im"] = kR2EP_BC_Im;
  fgVarNamesMap["kWR2EP_AB_Im"] = kWR2EP_AB_Im;
  fgVarNamesMap["kWR2EP_AC_Im"] = kWR2EP_AC_Im;
  fgVarNamesMap["kWR2EP_BC_Im"] = kWR2EP_BC_Im;
  fgVarNamesMap["kR2EP_FT0CTPCPOS"] = kR2EP_FT0CTPCPOS;
  fgVarNamesMap["kR2EP_FT0CTPCNEG"] = kR2EP_FT0CTPCNEG;
  fgVarNamesMap["kR2EP_FT0ATPCPOS"] = kR2EP_FT0ATPCPOS;
  fgVarNamesMap["kR2EP_FT0ATPCNEG"] = kR2EP_FT0ATPCNEG;
  fgVarNamesMap["kR2EP_FT0MTPCPOS"] = kR2EP_FT0MTPCPOS;
  fgVarNamesMap["kR2EP_FT0MTPCNEG"] = kR2EP_FT0MTPCNEG;
  fgVarNamesMap["kR2EP_FV0ATPCPOS"] = kR2EP_FV0ATPCPOS;
  fgVarNamesMap["kR2EP_FV0ATPCNEG"] = kR2EP_FV0ATPCNEG;
  fgVarNamesMap["kR3EP"] = kR3EP;
  fgVarNamesMap["kIsDoubleGap"] = kIsDoubleGap;
  fgVarNamesMap["kIsSingleGapA"] = kIsSingleGapA;
  fgVarNamesMap["kIsSingleGapC"] = kIsSingleGapC;
  fgVarNamesMap["kIsSingleGap"] = kIsSingleGap;
  fgVarNamesMap["kIsNoGap"] = kIsNoGap;
  fgVarNamesMap["kIsITSUPCMode"] = kIsITSUPCMode;
  fgVarNamesMap["kTwoEvPosZ1"] = kTwoEvPosZ1;
  fgVarNamesMap["kTwoEvPosZ2"] = kTwoEvPosZ2;
  fgVarNamesMap["kTwoEvPosR1"] = kTwoEvPosR1;
  fgVarNamesMap["kTwoEvPosR2"] = kTwoEvPosR2;
  fgVarNamesMap["kTwoEvCentFT0C1"] = kTwoEvCentFT0C1;
  fgVarNamesMap["kTwoEvCentFT0C2"] = kTwoEvCentFT0C2;
  fgVarNamesMap["kTwoEvPVcontrib1"] = kTwoEvPVcontrib1;
  fgVarNamesMap["kTwoEvPVcontrib2"] = kTwoEvPVcontrib2;
  fgVarNamesMap["kTwoEvDeltaZ"] = kTwoEvDeltaZ;
  fgVarNamesMap["kTwoEvDeltaX"] = kTwoEvDeltaX;
  fgVarNamesMap["kTwoEvDeltaY"] = kTwoEvDeltaY;
  fgVarNamesMap["kTwoEvDeltaR"] = kTwoEvDeltaR;
  fgVarNamesMap["kEnergyCommonZNA"] = kEnergyCommonZNA;
  fgVarNamesMap["kEnergyCommonZNC"] = kEnergyCommonZNC;
  fgVarNamesMap["kEnergyCommonZPA"] = kEnergyCommonZPA;
  fgVarNamesMap["kEnergyCommonZPC"] = kEnergyCommonZPC;
  fgVarNamesMap["kEnergyZNA1"] = kEnergyZNA1;
  fgVarNamesMap["kEnergyZNA2"] = kEnergyZNA2;
  fgVarNamesMap["kEnergyZNA3"] = kEnergyZNA3;
  fgVarNamesMap["kEnergyZNA4"] = kEnergyZNA4;
  fgVarNamesMap["kEnergyZNC1"] = kEnergyZNC1;
  fgVarNamesMap["kEnergyZNC2"] = kEnergyZNC2;
  fgVarNamesMap["kEnergyZNC3"] = kEnergyZNC3;
  fgVarNamesMap["kEnergyZNC4"] = kEnergyZNC4;
  fgVarNamesMap["kTimeZNA"] = kTimeZNA;
  fgVarNamesMap["kTimeZNC"] = kTimeZNC;
  fgVarNamesMap["kTimeZPA"] = kTimeZPA;
  fgVarNamesMap["kTimeZPC"] = kTimeZPC;
  fgVarNamesMap["kQ2X0A1"] = kQ2X0A1;
  fgVarNamesMap["kQ2X0A2"] = kQ2X0A2;
  fgVarNamesMap["kQ2Y0A1"] = kQ2Y0A1;
  fgVarNamesMap["kQ2Y0A2"] = kQ2Y0A2;
  fgVarNamesMap["kU2Q2Ev1"] = kU2Q2Ev1;
  fgVarNamesMap["kU2Q2Ev2"] = kU2Q2Ev2;
  fgVarNamesMap["kCos2DeltaPhiEv1"] = kCos2DeltaPhiEv1;
  fgVarNamesMap["kCos2DeltaPhiEv2"] = kCos2DeltaPhiEv2;
  fgVarNamesMap["kV2SP1"] = kV2SP1;
  fgVarNamesMap["kV2SP2"] = kV2SP2;
  fgVarNamesMap["kV2EP1"] = kV2EP1;
  fgVarNamesMap["kV2EP2"] = kV2EP2;
  fgVarNamesMap["kV2ME_SP"] = kV2ME_SP;
  fgVarNamesMap["kV2ME_EP"] = kV2ME_EP;
  fgVarNamesMap["kWV2ME_SP"] = kWV2ME_SP;
  fgVarNamesMap["kWV2ME_EP"] = kWV2ME_EP;
  fgVarNamesMap["kTwoR2SP1"] = kTwoR2SP1;
  fgVarNamesMap["kTwoR2SP2"] = kTwoR2SP2;
  fgVarNamesMap["kTwoR2EP1"] = kTwoR2EP1;
  fgVarNamesMap["kTwoR2EP2"] = kTwoR2EP2;
  fgVarNamesMap["kNPairsPerEvent"] = kNPairsPerEvent;
  fgVarNamesMap["kNSelTracksForPairing"] = kNSelTracksForPairing;
  fgVarNamesMap["kInteractionRate"] = kInteractionRate;
  fgVarNamesMap["kMuPerBc"] = kMuPerBc;
  fgVarNamesMap["kNEventWiseVariables"] = kNEventWiseVariables;
  fgVarNamesMap["kX"] = kX;
  fgVarNamesMap["kY"] = kY;
  fgVarNamesMap["kZ"] = kZ;
  fgVarNamesMap["kPt"] = kPt;
  fgVarNamesMap["kSignedPt"] = kSignedPt;
  fgVarNamesMap["kInvPt"] = kInvPt;
  fgVarNamesMap["kEta"] = kEta;
  fgVarNamesMap["kTgl"] = kTgl;
  fgVarNamesMap["kPhi"] = kPhi;
  fgVarNamesMap["kP"] = kP;
  fgVarNamesMap["kPx"] = kPx;
  fgVarNamesMap["kPy"] = kPy;
  fgVarNamesMap["kPz"] = kPz;
  fgVarNamesMap["kRap"] = kRap;
  fgVarNamesMap["kMass"] = kMass;
  fgVarNamesMap["kCharge"] = kCharge;
  fgVarNamesMap["kNBasicTrackVariables"] = kNBasicTrackVariables;
  fgVarNamesMap["kUsedKF"] = kUsedKF;
  fgVarNamesMap["kKFMass"] = kKFMass;
  fgVarNamesMap["kKFMassGeoTop"] = kKFMassGeoTop;
  fgVarNamesMap["kLocalSectorPhi"] = kLocalSectorPhi;
  fgVarNamesMap["kPt1"] = kPt1;
  fgVarNamesMap["kP1"] = kP1;
  fgVarNamesMap["kEta1"] = kEta1;
  fgVarNamesMap["kPhi1"] = kPhi1;
  fgVarNamesMap["kCharge1"] = kCharge1;
  fgVarNamesMap["kDCAxy1"] = kDCAxy1;
  fgVarNamesMap["kDCAz1"] = kDCAz1;
  fgVarNamesMap["kDCAxyOverSig1"] = kDCAxyOverSig1;
  fgVarNamesMap["kDCAzOverSig1"] = kDCAzOverSig1;
  fgVarNamesMap["kITSclusterMap1"] = kITSclusterMap1;
  fgVarNamesMap["kTPCnSigmaEl1"] = kTPCnSigmaEl1;
  fgVarNamesMap["kPin_leg1"] = kPin_leg1;
  fgVarNamesMap["kTPCnSigmaKa_leg1"] = kTPCnSigmaKa_leg1;
  fgVarNamesMap["kPin_leg2"] = kPin_leg2;
  fgVarNamesMap["kPt2"] = kPt2;
  fgVarNamesMap["kP2"] = kP2;
  fgVarNamesMap["kEta2"] = kEta2;
  fgVarNamesMap["kPhi2"] = kPhi2;
  fgVarNamesMap["kCharge2"] = kCharge2;
  fgVarNamesMap["kDCAxy2"] = kDCAxy2;
  fgVarNamesMap["kDCAz2"] = kDCAz2;
  fgVarNamesMap["kDCAxyOverSig2"] = kDCAxyOverSig2;
  fgVarNamesMap["kDCAzOverSig2"] = kDCAzOverSig2;
  fgVarNamesMap["kITSclusterMap2"] = kITSclusterMap2;
  fgVarNamesMap["kTPCnSigmaEl2"] = kTPCnSigmaEl2;
  fgVarNamesMap["kPt3"] = kPt3;
  fgVarNamesMap["kP3"] = kP3;
  fgVarNamesMap["kEta3"] = kEta3;
  fgVarNamesMap["kPhi3"] = kPhi3;
  fgVarNamesMap["kCharge3"] = kCharge3;
  fgVarNamesMap["kDCAxy3"] = kDCAxy3;
  fgVarNamesMap["kDCAz3"] = kDCAz3;
  fgVarNamesMap["kPin"] = kPin;
  fgVarNamesMap["kSignedPin"] = kSignedPin;
  fgVarNamesMap["kTOFExpMom"] = kTOFExpMom;
  fgVarNamesMap["kTrackTime"] = kTrackTime;
  fgVarNamesMap["kTrackTimeRes"] = kTrackTimeRes;
  fgVarNamesMap["kTrackTimeResRelative"] = kTrackTimeResRelative;
  fgVarNamesMap["kTrackAssocDeltaTime"] = kTrackAssocDeltaTime;
  fgVarNamesMap["kTrackAssocTimeThreshold"] = kTrackAssocTimeThreshold;
  fgVarNamesMap["kTrackAssocDeltaTimeNorm"] = kTrackAssocDeltaTimeNorm;
  fgVarNamesMap["kDetectorMap"] = kDetectorMap;
  fgVarNamesMap["kHasITS"] = kHasITS;
  fgVarNamesMap["kHasTRD"] = kHasTRD;
  fgVarNamesMap["kHasTOF"] = kHasTOF;
  fgVarNamesMap["kHasTPC"] = kHasTPC;
  fgVarNamesMap["kIsGlobalTrack"] = kIsGlobalTrack;
  fgVarNamesMap["kIsGlobalTrackSDD"] = kIsGlobalTrackSDD;
  fgVarNamesMap["kIsITSrefit"] = kIsITSrefit;
  fgVarNamesMap["kIsSPDany"] = kIsSPDany;
  fgVarNamesMap["kIsSPDfirst"] = kIsSPDfirst;
  fgVarNamesMap["kIsSPDboth"] = kIsSPDboth;
  fgVarNamesMap["kIsITSibAny"] = kIsITSibAny;
  fgVarNamesMap["kIsITSibFirst"] = kIsITSibFirst;
  fgVarNamesMap["kIsITSibAll"] = kIsITSibAll;
  fgVarNamesMap["kITSncls"] = kITSncls;
  fgVarNamesMap["kITSchi2"] = kITSchi2;
  fgVarNamesMap["kITSlayerHit"] = kITSlayerHit;
  fgVarNamesMap["kITSmeanClsSize"] = kITSmeanClsSize;
  fgVarNamesMap["kIsTPCrefit"] = kIsTPCrefit;
  fgVarNamesMap["kTPCncls"] = kTPCncls;
  fgVarNamesMap["kITSClusterMap"] = kITSClusterMap;
  fgVarNamesMap["kTPCnclsCR"] = kTPCnclsCR;
  fgVarNamesMap["kTPCnCRoverFindCls"] = kTPCnCRoverFindCls;
  fgVarNamesMap["kTPCchi2"] = kTPCchi2;
  fgVarNamesMap["kTPCFractionSharedCls"] = kTPCFractionSharedCls;
  fgVarNamesMap["kTPCsignal"] = kTPCsignal;
  fgVarNamesMap["kPhiTPCOuter"] = kPhiTPCOuter;
  fgVarNamesMap["kTrackIsInsideTPCModule"] = kTrackIsInsideTPCModule;
  fgVarNamesMap["kTRDsignal"] = kTRDsignal;
  fgVarNamesMap["kTRDPattern"] = kTRDPattern;
  fgVarNamesMap["kTOFbeta"] = kTOFbeta;
  fgVarNamesMap["kEMCalEnergy"] = kEMCalEnergy;
  fgVarNamesMap["kEMCalCoreEnergy"] = kEMCalCoreEnergy;
  fgVarNamesMap["kEMCalRawEnergy"] = kEMCalRawEnergy;
  fgVarNamesMap["kEMCalEta"] = kEMCalEta;
  fgVarNamesMap["kEMCalPhi"] = kEMCalPhi;
  fgVarNamesMap["kEMCalM02"] = kEMCalM02;
  fgVarNamesMap["kEMCalM20"] = kEMCalM20;
  fgVarNamesMap["kEMCalNCells"] = kEMCalNCells;
  fgVarNamesMap["kEMCalTime"] = kEMCalTime;
  fgVarNamesMap["kEMCalIsExotic"] = kEMCalIsExotic;
  fgVarNamesMap["kEMCalDistanceToBadChannel"] = kEMCalDistanceToBadChannel;
  fgVarNamesMap["kEMCalNLM"] = kEMCalNLM;
  fgVarNamesMap["kEMCalDefinition"] = kEMCalDefinition;
  fgVarNamesMap["kEMCalEoverP"] = kEMCalEoverP;
  fgVarNamesMap["kEMCalMatchDeltaEta"] = kEMCalMatchDeltaEta;
  fgVarNamesMap["kEMCalMatchDeltaPhi"] = kEMCalMatchDeltaPhi;
  fgVarNamesMap["kTrackLength"] = kTrackLength;
  fgVarNamesMap["kTrackDCAxy"] = kTrackDCAxy;
  fgVarNamesMap["kTrackDCAxyProng1"] = kTrackDCAxyProng1;
  fgVarNamesMap["kTrackDCAxyProng2"] = kTrackDCAxyProng2;
  fgVarNamesMap["kTrackDCAz"] = kTrackDCAz;
  fgVarNamesMap["kTrackDCAzProng1"] = kTrackDCAzProng1;
  fgVarNamesMap["kTrackDCAzProng2"] = kTrackDCAzProng2;
  fgVarNamesMap["kTrackDCAsigXY"] = kTrackDCAsigXY;
  fgVarNamesMap["kTrackDCAsigZ"] = kTrackDCAsigZ;
  fgVarNamesMap["kTrackDCAresXY"] = kTrackDCAresXY;
  fgVarNamesMap["kTrackDCAresZ"] = kTrackDCAresZ;
  fgVarNamesMap["kIsGoldenChi2"] = kIsGoldenChi2;
  fgVarNamesMap["kTrackCYY"] = kTrackCYY;
  fgVarNamesMap["kTrackCZZ"] = kTrackCZZ;
  fgVarNamesMap["kTrackCSnpSnp"] = kTrackCSnpSnp;
  fgVarNamesMap["kTrackCTglTgl"] = kTrackCTglTgl;
  fgVarNamesMap["kTrackC1Pt21Pt2"] = kTrackC1Pt21Pt2;
  fgVarNamesMap["kTPCnSigmaEl"] = kTPCnSigmaEl;
  fgVarNamesMap["kTPCnSigmaMu"] = kTPCnSigmaMu;
  fgVarNamesMap["kTPCnSigmaPi"] = kTPCnSigmaPi;
  fgVarNamesMap["kTPCnSigmaKa"] = kTPCnSigmaKa;
  fgVarNamesMap["kTPCnSigmaPr"] = kTPCnSigmaPr;
  fgVarNamesMap["kTPCnSigmaEl_Corr"] = kTPCnSigmaEl_Corr;
  fgVarNamesMap["kTPCnSigmaPi_Corr"] = kTPCnSigmaPi_Corr;
  fgVarNamesMap["kTPCnSigmaKa_Corr"] = kTPCnSigmaKa_Corr;
  fgVarNamesMap["kTPCnSigmaPr_Corr"] = kTPCnSigmaPr_Corr;
  fgVarNamesMap["kTOFnSigmaEl"] = kTOFnSigmaEl;
  fgVarNamesMap["kTOFnSigmaMu"] = kTOFnSigmaMu;
  fgVarNamesMap["kTOFnSigmaPi"] = kTOFnSigmaPi;
  fgVarNamesMap["kTOFnSigmaKa"] = kTOFnSigmaKa;
  fgVarNamesMap["kTOFnSigmaPr"] = kTOFnSigmaPr;
  fgVarNamesMap["kTrackTimeResIsRange"] = kTrackTimeResIsRange;
  fgVarNamesMap["kPVContributor"] = kPVContributor;
  fgVarNamesMap["kOrphanTrack"] = kOrphanTrack;
  fgVarNamesMap["kIsAmbiguous"] = kIsAmbiguous;
  fgVarNamesMap["kIsLegFromGamma"] = kIsLegFromGamma;
  fgVarNamesMap["kIsLegFromK0S"] = kIsLegFromK0S;
  fgVarNamesMap["kIsLegFromLambda"] = kIsLegFromLambda;
  fgVarNamesMap["kIsLegFromAntiLambda"] = kIsLegFromAntiLambda;
  fgVarNamesMap["kIsLegFromOmega"] = kIsLegFromOmega;
  fgVarNamesMap["kIsProtonFromLambdaAndAntiLambda"] = kIsProtonFromLambdaAndAntiLambda;
  fgVarNamesMap["kIsDalitzLeg"] = kIsDalitzLeg;
  fgVarNamesMap["kBarrelNAssocsInBunch"] = kBarrelNAssocsInBunch;
  fgVarNamesMap["kBarrelNAssocsOutOfBunch"] = kBarrelNAssocsOutOfBunch;
  fgVarNamesMap["kNBarrelTrackVariables"] = kNBarrelTrackVariables;
  fgVarNamesMap["kMuonNClusters"] = kMuonNClusters;
  fgVarNamesMap["kMuonPDca"] = kMuonPDca;
  fgVarNamesMap["kMuonRAtAbsorberEnd"] = kMuonRAtAbsorberEnd;
  fgVarNamesMap["kMCHBitMap"] = kMCHBitMap;
  fgVarNamesMap["kMuonChi2"] = kMuonChi2;
  fgVarNamesMap["kMuonChi2MatchMCHMID"] = kMuonChi2MatchMCHMID;
  fgVarNamesMap["kMuonChi2MatchMCHMFT"] = kMuonChi2MatchMCHMFT;
  fgVarNamesMap["kMuonMatchScoreMCHMFT"] = kMuonMatchScoreMCHMFT;
  fgVarNamesMap["kMuonCXX"] = kMuonCXX;
  fgVarNamesMap["kMuonCXY"] = kMuonCXY;
  fgVarNamesMap["kMuonCYY"] = kMuonCYY;
  fgVarNamesMap["kMuonCPhiX"] = kMuonCPhiX;
  fgVarNamesMap["kMuonCPhiY"] = kMuonCPhiY;
  fgVarNamesMap["kMuonCPhiPhi"] = kMuonCPhiPhi;
  fgVarNamesMap["kMuonCTglX"] = kMuonCTglX;
  fgVarNamesMap["kMuonCTglY"] = kMuonCTglY;
  fgVarNamesMap["kMuonCTglPhi"] = kMuonCTglPhi;
  fgVarNamesMap["kMuonCTglTgl"] = kMuonCTglTgl;
  fgVarNamesMap["kMuonC1Pt2X"] = kMuonC1Pt2X;
  fgVarNamesMap["kMuonC1Pt2Y"] = kMuonC1Pt2Y;
  fgVarNamesMap["kMuonC1Pt2Phi"] = kMuonC1Pt2Phi;
  fgVarNamesMap["kMuonC1Pt2Tgl"] = kMuonC1Pt2Tgl;
  fgVarNamesMap["kMuonC1Pt21Pt2"] = kMuonC1Pt21Pt2;
  fgVarNamesMap["kMuonTrackType"] = kMuonTrackType;
  fgVarNamesMap["kMuonDCAx"] = kMuonDCAx;
  fgVarNamesMap["kMuonDCAy"] = kMuonDCAy;
  fgVarNamesMap["kMuonTime"] = kMuonTime;
  fgVarNamesMap["kMuonTimeRes"] = kMuonTimeRes;
  fgVarNamesMap["kMftNClusters"] = kMftNClusters;
  fgVarNamesMap["kMftClusterSize"] = kMftClusterSize;
  fgVarNamesMap["kMftMeanClusterSize"] = kMftMeanClusterSize;
  fgVarNamesMap["kMuonNAssocsInBunch"] = kMuonNAssocsInBunch;
  fgVarNamesMap["kMuonNAssocsOutOfBunch"] = kMuonNAssocsOutOfBunch;
  fgVarNamesMap["kNMuonTrackVariables"] = kNMuonTrackVariables;
  fgVarNamesMap["kMCPdgCode"] = kMCPdgCode;
  fgVarNamesMap["kMCCosTheta"] = kMCCosTheta;
  fgVarNamesMap["kMCHadronPdgCode"] = kMCHadronPdgCode;
  fgVarNamesMap["kMCAccweight"] = kMCAccweight;
  fgVarNamesMap["kMCCosChi"] = kMCCosChi;
  fgVarNamesMap["kMCHadronPt"] = kMCHadronPt;
  fgVarNamesMap["kMCWeight_before"] = kMCWeight_before;
  fgVarNamesMap["kMCEWeight_before"] = kMCEWeight_before;
  fgVarNamesMap["kMCdeltaeta"] = kMCdeltaeta;
  fgVarNamesMap["kMCHadronPt"] = kMCHadronPt;
  fgVarNamesMap["kMCHadronEta"] = kMCHadronEta;
  fgVarNamesMap["kMCHadronPhi"] = kMCHadronPhi;
  fgVarNamesMap["kMCWeight"] = kMCWeight;
  fgVarNamesMap["kMCCosChi_randomPhi_toward"] = kMCCosChi_randomPhi_toward;
  fgVarNamesMap["kMCWeight_randomPhi_toward"] = kMCWeight_randomPhi_toward;
  fgVarNamesMap["kMCCosChi_randomPhi_away"] = kMCCosChi_randomPhi_away;
  fgVarNamesMap["kMCWeight_randomPhi_away"] = kMCWeight_randomPhi_away;
  fgVarNamesMap["kMCCosChi_randomPhi_trans"] = kMCCosChi_randomPhi_trans;
  fgVarNamesMap["kMCWeight_randomPhi_trans"] = kMCWeight_randomPhi_trans;
  fgVarNamesMap["kMCdeltaphi_randomPhi_toward"] = kMCdeltaphi_randomPhi_toward;
  fgVarNamesMap["kMCdeltaphi_randomPhi_away"] = kMCdeltaphi_randomPhi_away;
  fgVarNamesMap["kMCdeltaphi_randomPhi_trans"] = kMCdeltaphi_randomPhi_trans;
  fgVarNamesMap["kMCHadronpt_randomPhi_trans"] = kMCHadronpt_randomPhi_trans;
  fgVarNamesMap["kMCCosChi_gen"] = kMCCosChi_gen;
  fgVarNamesMap["kMCWeight_gen"] = kMCWeight_gen;
  fgVarNamesMap["kMCdeltaeta_gen"] = kMCdeltaeta_gen;
  fgVarNamesMap["kMCCosChi_rec"] = kMCCosChi_rec;
  fgVarNamesMap["kMCWeight_rec"] = kMCWeight_rec;
  fgVarNamesMap["kMCdeltaeta_rec"] = kMCdeltaeta_rec;
  fgVarNamesMap["kMCCosChi_randomPhi_trans_rec"] = kMCCosChi_randomPhi_trans_rec;
  fgVarNamesMap["kMCWeight_randomPhi_trans_rec"] = kMCWeight_randomPhi_trans_rec;
  fgVarNamesMap["kMCCosChi_randomPhi_trans_gen"] = kMCCosChi_randomPhi_trans_gen;
  fgVarNamesMap["kMCWeight_randomPhi_trans_gen"] = kMCWeight_randomPhi_trans_gen;
  fgVarNamesMap["kMCParticleWeight"] = kMCParticleWeight;
  fgVarNamesMap["kMCCosTheta"] = kMCCosTheta;
  fgVarNamesMap["kMCdeltaphi"] = kMCdeltaphi;
  fgVarNamesMap["kMCJpsiPt"] = kMCJpsiPt;
  fgVarNamesMap["kMCPx"] = kMCPx;
  fgVarNamesMap["kMCPy"] = kMCPy;
  fgVarNamesMap["kMCPz"] = kMCPz;
  fgVarNamesMap["kMCE"] = kMCE;
  fgVarNamesMap["kMCVx"] = kMCVx;
  fgVarNamesMap["kMCVy"] = kMCVy;
  fgVarNamesMap["kMCVz"] = kMCVz;
  fgVarNamesMap["kMCPt"] = kMCPt;
  fgVarNamesMap["kMCPhi"] = kMCPhi;
  fgVarNamesMap["kMCEta"] = kMCEta;
  fgVarNamesMap["kMCY"] = kMCY;
  fgVarNamesMap["kMCMass"] = kMCMass;
  fgVarNamesMap["kMCPt1"] = kMCPt1;
  fgVarNamesMap["kMCEta1"] = kMCEta1;
  fgVarNamesMap["kMCPt2"] = kMCPt2;
  fgVarNamesMap["kMCEta2"] = kMCEta2;
  fgVarNamesMap["kMCP1"] = kMCP1;
  fgVarNamesMap["kMCP2"] = kMCP2;
  fgVarNamesMap["kMCCosThetaHE"] = kMCCosThetaHE;
  fgVarNamesMap["kMCPhiHE"] = kMCPhiHE;
  fgVarNamesMap["kMCPhiTildeHE"] = kMCPhiTildeHE;
  fgVarNamesMap["kMCCosThetaCS"] = kMCCosThetaCS;
  fgVarNamesMap["kMCPhiCS"] = kMCPhiCS;
  fgVarNamesMap["kMCPhiTildeCS"] = kMCPhiTildeCS;
  fgVarNamesMap["kMCCosThetaGJB1"] = kMCCosThetaGJB1;
  fgVarNamesMap["kMCPhiGJB1"] = kMCPhiGJB1;
  fgVarNamesMap["kMCPhiTildeGJB1"] = kMCPhiTildeGJB1;
  fgVarNamesMap["kMCCosThetaGJB2"] = kMCCosThetaGJB2;
  fgVarNamesMap["kMCPhiGJB2"] = kMCPhiGJB2;
  fgVarNamesMap["kMCPhiTildeGJB2"] = kMCPhiTildeGJB2;
  fgVarNamesMap["kMCCosThetaPP"] = kMCCosThetaPP;
  fgVarNamesMap["kMCPhiPP"] = kMCPhiPP;
  fgVarNamesMap["kMCPhiTildePP"] = kMCPhiTildePP;
  fgVarNamesMap["kMCCosThetaRM"] = kMCCosThetaRM;
  fgVarNamesMap["kMCParticleGeneratorId"] = kMCParticleGeneratorId;
  fgVarNamesMap["kNMCParticleVariables"] = kNMCParticleVariables;
  fgVarNamesMap["kMCMotherPdgCode"] = kMCMotherPdgCode;
  fgVarNamesMap["kCandidateId"] = kCandidateId;
  fgVarNamesMap["kPairType"] = kPairType;
  fgVarNamesMap["kVertexingLxy"] = kVertexingLxy;
  fgVarNamesMap["kVertexingLxyErr"] = kVertexingLxyErr;
  fgVarNamesMap["kMCVertexingLxy"] = kMCVertexingLxy;
  fgVarNamesMap["kVertexingPseudoCTau"] = kVertexingPseudoCTau;
  fgVarNamesMap["kVertexingLxyz"] = kVertexingLxyz;
  fgVarNamesMap["kVertexingLxyzErr"] = kVertexingLxyzErr;
  fgVarNamesMap["kMCVertexingLxyz"] = kMCVertexingLxyz;
  fgVarNamesMap["kVertexingLz"] = kVertexingLz;
  fgVarNamesMap["kVertexingLzErr"] = kVertexingLzErr;
  fgVarNamesMap["kMCVertexingLz"] = kMCVertexingLz;
  fgVarNamesMap["kVertexingTauxy"] = kVertexingTauxy;
  fgVarNamesMap["kVertexingTauxyErr"] = kVertexingTauxyErr;
  fgVarNamesMap["kMCVertexingTauxy"] = kMCVertexingTauxy;
  fgVarNamesMap["kVertexingLzProjected"] = kVertexingLzProjected;
  fgVarNamesMap["kVertexingLxyProjected"] = kVertexingLxyProjected;
  fgVarNamesMap["kVertexingLxyzProjected"] = kVertexingLxyzProjected;
  fgVarNamesMap["kVertexingTauzProjected"] = kVertexingTauzProjected;
  fgVarNamesMap["kVertexingTauxyProjected"] = kVertexingTauxyProjected;
  fgVarNamesMap["kVertexingTauxyProjectedPoleJPsiMass"] = kVertexingTauxyProjectedPoleJPsiMass;
  fgVarNamesMap["kVertexingTauxyProjectedNs"] = kVertexingTauxyProjectedNs;
  fgVarNamesMap["kVertexingTauxyzProjected"] = kVertexingTauxyzProjected;
  fgVarNamesMap["kMCVertexingTauzProjected"] = kVertexingTauzProjected;
  fgVarNamesMap["kMCVertexingTauxyProjected"] = kVertexingTauxyProjected;
  fgVarNamesMap["kMCVertexingTauxyzProjected"] = kVertexingTauxyzProjected;
  fgVarNamesMap["kVertexingTauz"] = kVertexingTauz;
  fgVarNamesMap["kVertexingTauzErr"] = kVertexingTauzErr;
  fgVarNamesMap["kMCVertexingTauz"] = kMCVertexingTauz;
  fgVarNamesMap["kVertexingPz"] = kVertexingPz;
  fgVarNamesMap["kVertexingSV"] = kVertexingSV;
  fgVarNamesMap["kVertexingProcCode"] = kVertexingProcCode;
  fgVarNamesMap["kVertexingChi2PCA"] = kVertexingChi2PCA;
  fgVarNamesMap["kCosThetaHE"] = kCosThetaHE;
  fgVarNamesMap["kPhiHE"] = kPhiHE;
  fgVarNamesMap["kPhiTildeHE"] = kPhiTildeHE;
  fgVarNamesMap["kCosThetaCS"] = kCosThetaCS;
  fgVarNamesMap["kPhiCS"] = kPhiCS;
  fgVarNamesMap["kPhiTildeCS"] = kPhiTildeCS;
  fgVarNamesMap["kCosThetaGJB1"] = kCosThetaGJB1;
  fgVarNamesMap["kPhiGJB1"] = kPhiGJB1;
  fgVarNamesMap["kPhiTildeGJB1"] = kPhiTildeGJB1;
  fgVarNamesMap["kCosThetaGJB2"] = kCosThetaGJB2;
  fgVarNamesMap["kPhiGJB2"] = kPhiGJB2;
  fgVarNamesMap["kPhiTildeGJB2"] = kPhiTildeGJB2;
  fgVarNamesMap["kCosThetaPP"] = kCosThetaPP;
  fgVarNamesMap["kPhiPP"] = kPhiPP;
  fgVarNamesMap["kPhiTildePP"] = kPhiTildePP;
  fgVarNamesMap["kCosThetaRM"] = kCosThetaRM;
  fgVarNamesMap["kCosThetaStarTPC"] = kCosThetaStarTPC;
  fgVarNamesMap["kCosThetaStarFT0A"] = kCosThetaStarFT0A;
  fgVarNamesMap["kCosThetaStarFT0C"] = kCosThetaStarFT0C;
  fgVarNamesMap["kAbsCosThetaStarFT0C"] = kAbsCosThetaStarFT0C;
  fgVarNamesMap["kCos2ThetaStarFT0C"] = kCos2ThetaStarFT0C;
  fgVarNamesMap["kDeltaPhiPairFT0C"] = kDeltaPhiPairFT0C;
  fgVarNamesMap["kCosThetaStarRandom"] = kCosThetaStarRandom;
  fgVarNamesMap["kAbsCosThetaStarRandom"] = kAbsCosThetaStarRandom;
  fgVarNamesMap["kCos2ThetaStarRandom"] = kCos2ThetaStarRandom;
  fgVarNamesMap["kDeltaPhiPairRandom"] = kDeltaPhiPairRandom;
  fgVarNamesMap["kMCCosThetaStar"] = kMCCosThetaStar;
  fgVarNamesMap["kPairWeight"] = kPairWeight;
  fgVarNamesMap["kCosPhiVP"] = kCosPhiVP;
  fgVarNamesMap["kPhiVP"] = kPhiVP;
  fgVarNamesMap["kDeltaPhiPair2"] = kDeltaPhiPair2;
  fgVarNamesMap["kDeltaEtaPair2"] = kDeltaEtaPair2;
  fgVarNamesMap["kPsiPair"] = kPsiPair;
  fgVarNamesMap["kDeltaPhiPair"] = kDeltaPhiPair;
  fgVarNamesMap["kOpeningAngle"] = kOpeningAngle;
  fgVarNamesMap["kQuadDCAabsXY"] = kQuadDCAabsXY;
  fgVarNamesMap["kQuadDCAsigXY"] = kQuadDCAsigXY;
  fgVarNamesMap["kQuadDCAabsZ"] = kQuadDCAabsZ;
  fgVarNamesMap["kQuadDCAsigZ"] = kQuadDCAsigZ;
  fgVarNamesMap["kQuadDCAsigXYZ"] = kQuadDCAsigXYZ;
  fgVarNamesMap["kSignQuadDCAsigXY"] = kSignQuadDCAsigXY;
  fgVarNamesMap["kCosPointingAngle"] = kCosPointingAngle;
  fgVarNamesMap["kVertexingImpactParameter"] = kVertexingImpactParameter;
  fgVarNamesMap["kMCCosPointingAngle"] = kMCCosPointingAngle;
  fgVarNamesMap["kDCADaughters"] = kDCADaughters;
  fgVarNamesMap["kDCAResolution"] = kDCAResolution;
  fgVarNamesMap["kDCASignificance"] = kDCASignificance;
  fgVarNamesMap["kImpParXYJpsi"] = kImpParXYJpsi;
  fgVarNamesMap["kImpParXYK"] = kImpParXYK;
  fgVarNamesMap["kDCATrackProd"] = kDCATrackProd;
  fgVarNamesMap["kDCATrackVtxProd"] = kDCATrackVtxProd;
  fgVarNamesMap["kV2SP"] = kV2SP;
  fgVarNamesMap["kV2EP"] = kV2EP;
  fgVarNamesMap["kV2EP_FT0C"] = kV2EP_FT0C;
  fgVarNamesMap["kA2EP_TPC"] = kA2EP_TPC;
  fgVarNamesMap["kA2EP_FT0A"] = kA2EP_FT0A;
  fgVarNamesMap["kA2EP_FT0C"] = kA2EP_FT0C;
  fgVarNamesMap["kA2EPME_TPC"] = kA2EPME_TPC;
  fgVarNamesMap["kA2EPME_FT0A"] = kA2EPME_FT0A;
  fgVarNamesMap["kA2EPME_FT0C"] = kA2EPME_FT0C;
  fgVarNamesMap["kWV2SP"] = kWV2SP;
  fgVarNamesMap["kWV2EP"] = kWV2EP;
  fgVarNamesMap["kU2Q2"] = kU2Q2;
  fgVarNamesMap["kU2Q2FT0A"] = kU2Q2FT0A; // Added variable names for U2Q2 in FT0A
  fgVarNamesMap["kU2Q2FT0C"] = kU2Q2FT0C; // Added variable names for U2Q2 in FT0C
  fgVarNamesMap["kU3Q3"] = kU3Q3;
  fgVarNamesMap["kQ42XA"] = kQ42XA;
  fgVarNamesMap["kQ42YA"] = kQ42YA;
  fgVarNamesMap["kQ23XA"] = kQ23XA;
  fgVarNamesMap["kQ23YA"] = kQ23YA;
  fgVarNamesMap["kS11A"] = kS11A;
  fgVarNamesMap["kS12A"] = kS12A;
  fgVarNamesMap["kS13A"] = kS13A;
  fgVarNamesMap["kS31A"] = kS31A;
  fgVarNamesMap["kM11REF"] = kM11REF;
  fgVarNamesMap["kM11REFetagap"] = kM11REFetagap;
  fgVarNamesMap["kM01POI"] = kM01POI;
  fgVarNamesMap["kM1111REF"] = kM1111REF;
  fgVarNamesMap["kM11M1111REF"] = kM11M1111REF;
  fgVarNamesMap["kM11M1111REFoverMp"] = kM11M1111REFoverMp;
  fgVarNamesMap["kM01M0111POIoverMp"] = kM01M0111POIoverMp;
  fgVarNamesMap["kM0111POI"] = kM0111POI;
  fgVarNamesMap["kCORR2REF"] = kCORR2REF;
  fgVarNamesMap["kCORR2REFbydimuons"] = kCORR2REFbydimuons;
  fgVarNamesMap["kMultAntiMuons"] = kMultAntiMuons;
  fgVarNamesMap["kMultMuons"] = kMultMuons;
  fgVarNamesMap["kM01POIplus"] = kM01POIplus;
  fgVarNamesMap["kM0111POIplus"] = kM0111POIplus;
  fgVarNamesMap["kM01POIminus"] = kM01POIminus;
  fgVarNamesMap["kM0111POIminus"] = kM0111POIminus;
  fgVarNamesMap["kM01POIoverMpminus"] = kM01POIoverMpminus;
  fgVarNamesMap["kM01POIoverMpplus"] = kM01POIoverMpplus;
  fgVarNamesMap["kM01POIoverMpmoins"] = kM01POIoverMpmoins;
  fgVarNamesMap["kM0111POIoverMpminus"] = kM0111POIoverMpminus;
  fgVarNamesMap["kM0111POIoverMpplus"] = kM0111POIoverMpplus;
  fgVarNamesMap["kCORR2POIplus"] = kCORR2POIplus;
  fgVarNamesMap["kCORR2POIminus"] = kCORR2POIminus;
  fgVarNamesMap["kCORR4POIplus"] = kCORR4POIplus;
  fgVarNamesMap["kCORR4POIminus"] = kCORR4POIminus;
  fgVarNamesMap["kM11REFoverMpminus"] = kM11REFoverMpminus;
  fgVarNamesMap["kM11REFoverMpplus"] = kM11REFoverMpplus;
  fgVarNamesMap["kM1111REFoverMpplus"] = kM1111REFoverMpplus;
  fgVarNamesMap["kM1111REFoverMpminus"] = kM1111REFoverMpminus;
  fgVarNamesMap["kCORR2REFetagap"] = kCORR2REFetagap;
  fgVarNamesMap["kCORR2POI"] = kCORR2POI;
  fgVarNamesMap["kCORR2POICORR4POI"] = kCORR2POICORR4POI;
  fgVarNamesMap["kCORR2REFCORR4POI"] = kCORR2REFCORR4POI;
  fgVarNamesMap["kCORR2REFCORR2POI"] = kCORR2REFCORR2POI;
  fgVarNamesMap["kM01M0111overMp"] = kM01M0111overMp;
  fgVarNamesMap["kM11M0111overMp"] = kM11M0111overMp;
  fgVarNamesMap["kM11M01overMp"] = kM11M01overMp;
  fgVarNamesMap["kCORR2CORR4REF"] = kCORR2CORR4REF;
  fgVarNamesMap["kCORR4REF"] = kCORR4REF;
  fgVarNamesMap["kCORR4REFbydimuons"] = kCORR4REFbydimuons;
  fgVarNamesMap["kCORR4POI"] = kCORR4POI;
  fgVarNamesMap["kM11REFoverMp"] = kM11REFoverMp;
  fgVarNamesMap["kM01POIoverMp"] = kM01POIoverMp;
  fgVarNamesMap["kM1111REFoverMp"] = kM1111REFoverMp;
  fgVarNamesMap["kM0111POIoverMp"] = kM0111POIoverMp;
  fgVarNamesMap["kCORR2POIMp"] = kCORR2POIMp;
  fgVarNamesMap["kCORR4POIMp"] = kCORR4POIMp;
  fgVarNamesMap["kM01POIME"] = kM01POIME;
  fgVarNamesMap["kMultDimuonsME"] = kMultDimuonsME;
  fgVarNamesMap["kM0111POIME"] = kM0111POIME;
  fgVarNamesMap["kCORR2POIME"] = kCORR2POIME;
  fgVarNamesMap["kCORR4POIME"] = kCORR4POIME;
  fgVarNamesMap["kM01POIoverMpME"] = kM01POIoverMpME;
  fgVarNamesMap["kM0111POIoverMpME"] = kM0111POIoverMpME;
  fgVarNamesMap["kM11REFoverMpME"] = kM11REFoverMpME;
  fgVarNamesMap["kM1111REFoverMpME"] = kM1111REFoverMpME;
  fgVarNamesMap["kCORR2REFbydimuonsME"] = kCORR2REFbydimuonsME;
  fgVarNamesMap["kCORR4REFbydimuonsME"] = kCORR4REFbydimuonsME;
  fgVarNamesMap["kR2SP"] = kR2SP;
  fgVarNamesMap["kR2EP"] = kR2EP;
  fgVarNamesMap["kPsi2A"] = kPsi2A;
  fgVarNamesMap["kPsi2APOS"] = kPsi2APOS;
  fgVarNamesMap["kPsi2ANEG"] = kPsi2ANEG;
  fgVarNamesMap["kPsi2B"] = kPsi2B;
  fgVarNamesMap["kPsi2C"] = kPsi2C;
  fgVarNamesMap["kRandomPsi2"] = kRandomPsi2;
  fgVarNamesMap["kCos2DeltaPhi"] = kCos2DeltaPhi;
  fgVarNamesMap["kCos2DeltaPhiMu1"] = kCos2DeltaPhiMu1;
  fgVarNamesMap["kCos2DeltaPhiMu2"] = kCos2DeltaPhiMu2;
  fgVarNamesMap["kCos3DeltaPhi"] = kCos3DeltaPhi;
  fgVarNamesMap["kDeltaPhi_TPC"] = kDeltaPhi_TPC;
  fgVarNamesMap["kDeltaPhi_FT0A"] = kDeltaPhi_FT0A;
  fgVarNamesMap["kDeltaPhi_FT0C"] = kDeltaPhi_FT0C;
  fgVarNamesMap["kDeltaPhi_Random"] = kDeltaPhi_Random;
  fgVarNamesMap["kDeltaPhi_MC"] = kDeltaPhi_MC;
  fgVarNamesMap["kCos2DeltaPhi_TPC"] = kCos2DeltaPhi_TPC;
  fgVarNamesMap["kCos2DeltaPhi_FT0A"] = kCos2DeltaPhi_FT0A;
  fgVarNamesMap["kCos2DeltaPhi_FT0C"] = kCos2DeltaPhi_FT0C;
  fgVarNamesMap["kCos2DeltaPhi_Random"] = kCos2DeltaPhi_Random;
  fgVarNamesMap["kCos2DeltaPhi_MC"] = kCos2DeltaPhi_MC;
  fgVarNamesMap["kDeltaPhiME_TPC"] = kDeltaPhiME_TPC;
  fgVarNamesMap["kDeltaPhiME_FT0A"] = kDeltaPhiME_FT0A;
  fgVarNamesMap["kDeltaPhiME_FT0C"] = kDeltaPhiME_FT0C;
  fgVarNamesMap["kCos2DeltaPhiME_TPC"] = kCos2DeltaPhiME_TPC;
  fgVarNamesMap["kCos2DeltaPhiME_FT0A"] = kCos2DeltaPhiME_FT0A;
  fgVarNamesMap["kCos2DeltaPhiME_FT0C"] = kCos2DeltaPhiME_FT0C;
  fgVarNamesMap["kDeltaPtotTracks"] = kDeltaPtotTracks;
  fgVarNamesMap["kVertexingLxyOverErr"] = kVertexingLxyOverErr;
  fgVarNamesMap["kVertexingLzOverErr"] = kVertexingLzOverErr;
  fgVarNamesMap["kVertexingLxyzOverErr"] = kVertexingLxyzOverErr;
  fgVarNamesMap["kKFTrack0DCAxyz"] = kKFTrack0DCAxyz;
  fgVarNamesMap["kKFTrack1DCAxyz"] = kKFTrack1DCAxyz;
  fgVarNamesMap["kKFTracksDCAxyzMax"] = kKFTracksDCAxyzMax;
  fgVarNamesMap["kKFDCAxyzBetweenProngs"] = kKFDCAxyzBetweenProngs;
  fgVarNamesMap["kKFTrack0DCAxy"] = kKFTrack0DCAxy;
  fgVarNamesMap["kKFTrack1DCAxy"] = kKFTrack1DCAxy;
  fgVarNamesMap["kKFTracksDCAxyMax"] = kKFTracksDCAxyMax;
  fgVarNamesMap["kKFDCAxyBetweenProngs"] = kKFDCAxyBetweenProngs;
  fgVarNamesMap["kKFTrack0DeviationFromPV"] = kKFTrack0DeviationFromPV;
  fgVarNamesMap["kKFTrack1DeviationFromPV"] = kKFTrack1DeviationFromPV;
  fgVarNamesMap["kKFTrack0DeviationxyFromPV"] = kKFTrack0DeviationxyFromPV;
  fgVarNamesMap["kKFTrack1DeviationxyFromPV"] = kKFTrack1DeviationxyFromPV;
  fgVarNamesMap["kKFChi2OverNDFGeo"] = kKFChi2OverNDFGeo;
  fgVarNamesMap["kKFNContributorsPV"] = kKFNContributorsPV;
  fgVarNamesMap["kKFCosPA"] = kKFCosPA;
  fgVarNamesMap["kKFChi2OverNDFGeoTop"] = kKFChi2OverNDFGeoTop;
  fgVarNamesMap["kKFJpsiDCAxyz"] = kKFJpsiDCAxyz;
  fgVarNamesMap["kKFJpsiDCAxy"] = kKFJpsiDCAxy;
  fgVarNamesMap["kKFPairDeviationFromPV"] = kKFPairDeviationFromPV;
  fgVarNamesMap["kKFPairDeviationxyFromPV"] = kKFPairDeviationxyFromPV;
  fgVarNamesMap["kS12"] = kS12,
  fgVarNamesMap["kS13"] = kS13,
  fgVarNamesMap["kS23"] = kS23,
  fgVarNamesMap["kNPairVariables"] = kNPairVariables;
  fgVarNamesMap["kPairMass"] = kPairMass;
  fgVarNamesMap["kPairMassDau"] = kPairMassDau;
  fgVarNamesMap["kMassDau"] = kMassDau;
  fgVarNamesMap["kPairPt"] = kPairPt;
  fgVarNamesMap["kPairPtDau"] = kPairPtDau;
  fgVarNamesMap["kPairEta"] = kPairEta;
  fgVarNamesMap["kPairRap"] = kPairRap;
  fgVarNamesMap["kPairPhi"] = kPairPhi;
  fgVarNamesMap["kPairPhiv"] = kPairPhiv;
  fgVarNamesMap["kDileptonHadronKstar"] = kDileptonHadronKstar;
  fgVarNamesMap["kDeltaEta"] = kDeltaEta;
  fgVarNamesMap["kDeltaPhi"] = kDeltaPhi;
  fgVarNamesMap["kDeltaPhiSym"] = kDeltaPhiSym;
  fgVarNamesMap["kCosTheta"] = kCosTheta;
  fgVarNamesMap["kCosChi"] = kCosChi;
  fgVarNamesMap["kWeight"] = kWeight;
  fgVarNamesMap["kECWeight"] = kECWeight;
  fgVarNamesMap["kEWeight_before"] = kEWeight_before;
  fgVarNamesMap["kWeight_before"] = kWeight_before;
  fgVarNamesMap["kPtDau"] = kPtDau;
  fgVarNamesMap["kEtaDau"] = kEtaDau;
  fgVarNamesMap["kPhiDau"] = kPhiDau;
  fgVarNamesMap["kCosChi_randomPhi_trans"] = kCosChi_randomPhi_trans;
  fgVarNamesMap["kCosChi_randomPhi_toward"] = kCosChi_randomPhi_toward;
  fgVarNamesMap["kCosChi_randomPhi_away"] = kCosChi_randomPhi_away;
  fgVarNamesMap["kWeight_randomPhi_trans"] = kWeight_randomPhi_trans;
  fgVarNamesMap["kWeight_randomPhi_toward"] = kWeight_randomPhi_toward;
  fgVarNamesMap["kWeight_randomPhi_away"] = kWeight_randomPhi_away;
  fgVarNamesMap["kdeltaphi_randomPhi_trans"] = kdeltaphi_randomPhi_trans;
  fgVarNamesMap["kdeltaphi_randomPhi_toward"] = kdeltaphi_randomPhi_toward;
  fgVarNamesMap["kdeltaphi_randomPhi_away"] = kdeltaphi_randomPhi_away;
  fgVarNamesMap["kPtDau_randomPhi_trans"] = kPtDau_randomPhi_trans;
  fgVarNamesMap["kdileptonmass"] = kdileptonmass;
  fgVarNamesMap["kNCorrelationVariables"] = kNCorrelationVariables;
  fgVarNamesMap["kQuadMass"] = kQuadMass;
  fgVarNamesMap["kQuadDefaultDileptonMass"] = kQuadDefaultDileptonMass;
  fgVarNamesMap["kQuadPt"] = kQuadPt;
  fgVarNamesMap["kQuadEta"] = kQuadEta;
  fgVarNamesMap["kQuadPhi"] = kQuadPhi;
  fgVarNamesMap["kCosthetaDileptonDitrack"] = kCosthetaDileptonDitrack;
  fgVarNamesMap["kDitrackMass"] = kDitrackMass;
  fgVarNamesMap["kDitrackPt"] = kDitrackPt;
  fgVarNamesMap["kQ"] = kQ;
  fgVarNamesMap["kDeltaR1"] = kDeltaR1;
  fgVarNamesMap["kDeltaR2"] = kDeltaR2;
  fgVarNamesMap["kDeltaR"] = kDeltaR;
  fgVarNamesMap["kDeltaRLeptonTrackMin"] = kDeltaRLeptonTrackMin;
  fgVarNamesMap["kDeltaRLeptonTrackMax"] = kDeltaRLeptonTrackMax;
  fgVarNamesMap["kDeltaPhiDileptonDitrack"] = kDeltaPhiDileptonDitrack;
  fgVarNamesMap["kPtBalanceDileptonDitrack"] = kPtBalanceDileptonDitrack;
  fgVarNamesMap["kCosThetaDileptonQuadHelicity"] = kCosThetaDileptonQuadHelicity;
  fgVarNamesMap["kCosThetaTrackDitrackHelicity"] = kCosThetaTrackDitrackHelicity;
  fgVarNamesMap["kPhiDecayPlanes"] = kPhiDecayPlanes;
  fgVarNamesMap["kCosOpenDileptonTrackMax"] = kCosOpenDileptonTrackMax;
  fgVarNamesMap["kCosOpenDileptonTrackMin"] = kCosOpenDileptonTrackMin;
  fgVarNamesMap["kCosOpenTracksQuadRest"] = kCosOpenTracksQuadRest;
  fgVarNamesMap["kMassCharmHadron"] = kMassCharmHadron;
  fgVarNamesMap["kPtCharmHadron"] = kPtCharmHadron;
  fgVarNamesMap["kRapCharmHadron"] = kRapCharmHadron;
  fgVarNamesMap["kPhiCharmHadron"] = kPhiCharmHadron;
  fgVarNamesMap["kBdtCharmHadron"] = kBdtCharmHadron;
  fgVarNamesMap["kBitMapIndex"] = kBitMapIndex;
  fgVarNamesMap["kDeltaMass"] = kDeltaMass;
  fgVarNamesMap["kDeltaMass_jpsi"] = kDeltaMass_jpsi;
  fgVarNamesMap["kV22m"] = kV22m;
  fgVarNamesMap["kV24m"] = kV24m;
  fgVarNamesMap["kV22p"] = kV22p;
  fgVarNamesMap["kV24p"] = kV24p;
  fgVarNamesMap["kV22ME"] = kV22ME;
  fgVarNamesMap["kV24ME"] = kV24ME;
  fgVarNamesMap["kWV22ME"] = kWV22ME;
  fgVarNamesMap["kWV24ME"] = kWV24ME;
  fgVarNamesMap["kBdtBackground"] = kBdtBackground;
  fgVarNamesMap["kBdtPrompt"] = kBdtPrompt;
  fgVarNamesMap["kBdtNonprompt"] = kBdtNonprompt;
  fgVarNamesMap["kAmplitudeFT0A"] = kAmplitudeFT0A;
  fgVarNamesMap["kAmplitudeFT0C"] = kAmplitudeFT0C;
  fgVarNamesMap["kAmplitudeFT0M"] = kAmplitudeFT0M;
  fgVarNamesMap["kFT0OrA"] = kFT0OrA;
  fgVarNamesMap["kFT0OrC"] = kFT0OrC;
  fgVarNamesMap["kTimeFT0A"] = kTimeFT0A;
  fgVarNamesMap["kTimeFT0C"] = kTimeFT0C;
  fgVarNamesMap["kTriggerMaskFT0"] = kTriggerMaskFT0;
  fgVarNamesMap["kNFiredChannelsFT0A"] = kNFiredChannelsFT0A;
  fgVarNamesMap["kNFiredChannelsFT0C"] = kNFiredChannelsFT0C;
  fgVarNamesMap["kAmplitudeFDDA"] = kAmplitudeFDDA;
  fgVarNamesMap["kAmplitudeFDDC"] = kAmplitudeFDDC;
  fgVarNamesMap["kTimeFDDA"] = kTimeFDDA;
  fgVarNamesMap["kTimeFDDC"] = kTimeFDDC;
  fgVarNamesMap["kTriggerMaskFDD"] = kTriggerMaskFDD;
  fgVarNamesMap["kAmplitudeFV0A"] = kAmplitudeFV0A;
  fgVarNamesMap["kTimeFV0A"] = kTimeFV0A;
  fgVarNamesMap["kTriggerMaskFV0A"] = kTriggerMaskFV0A;
  fgVarNamesMap["kNFiredChannelsFV0A"] = kNFiredChannelsFV0A;
  fgVarNamesMap["kBBFT0Apf"] = kBBFT0Apf;
  fgVarNamesMap["kBGFT0Apf"] = kBGFT0Apf;
  fgVarNamesMap["kBBFT0Cpf"] = kBBFT0Cpf;
  fgVarNamesMap["kBGFT0Cpf"] = kBGFT0Cpf;
  fgVarNamesMap["kBBFV0Apf"] = kBBFV0Apf;
  fgVarNamesMap["kBGFV0Apf"] = kBGFV0Apf;
  fgVarNamesMap["kBBFDDApf"] = kBBFDDApf;
  fgVarNamesMap["kBGFDDApf"] = kBGFDDApf;
  fgVarNamesMap["kBBFDDCpf"] = kBBFDDCpf;
  fgVarNamesMap["kBGFDDCpf"] = kBGFDDCpf;
  fgVarNamesMap["kMultDensity"] = kMultDensity;
  fgVarNamesMap["kCent"] = kCent;
  fgVarNamesMap["kMultPV"] = kMultPV;
  fgVarNamesMap["kMultPVeta1"] = kMultPVeta1;
  fgVarNamesMap["kMultPVetaHalf"] = kMultPVetaHalf;
  fgVarNamesMap["kMultGlobalTracks"] = kMultGlobalTracks;
  fgVarNamesMap["kMultGlobalTracksPV"] = kMultGlobalTracksPV;
  fgVarNamesMap["kMultMCNParticlesAll"] = kMultMCNParticlesAll;
  fgVarNamesMap["kMultMCNParticlesEta25"] = kMultMCNParticlesEta25;
  fgVarNamesMap["kMultMCNParticlesEta125"] = kMultMCNParticlesEta125;
  fgVarNamesMap["kMultMCNParticlesEta09"] = kMultMCNParticlesEta09;
  fgVarNamesMap["kIsReconstructed"] = kIsReconstructed;
  fgVarNamesMap["kNSiliconHits"] = kNSiliconHits;
  fgVarNamesMap["kNTPCHits"] = kNTPCHits;
  fgVarNamesMap["kOTTOTSignal"] = kOTTOTSignal;
  fgVarNamesMap["kOTnSigmaEl"] = kOTnSigmaEl;
  fgVarNamesMap["kOTnSigmaMu"] = kOTnSigmaMu;
  fgVarNamesMap["kOTnSigmaPi"] = kOTnSigmaPi;
  fgVarNamesMap["kOTnSigmaKa"] = kOTnSigmaKa;
  fgVarNamesMap["kOTnSigmaPr"] = kOTnSigmaPr;
  fgVarNamesMap["kOTnSigmaDe"] = kOTnSigmaDe;
  fgVarNamesMap["kOTnSigmaTr"] = kOTnSigmaTr;
  fgVarNamesMap["kOTnSigmaHe3"] = kOTnSigmaHe3;
  fgVarNamesMap["kOTnSigmaAl"] = kOTnSigmaAl;
  fgVarNamesMap["kHasRICHSig"] = kHasRICHSig;
  fgVarNamesMap["kHasRICHSigInGas"] = kHasRICHSigInGas;
  fgVarNamesMap["kHasRICHSigEl"] = kHasRICHSigEl;
  fgVarNamesMap["kHasRICHSigMu"] = kHasRICHSigMu;
  fgVarNamesMap["kHasRICHSigPi"] = kHasRICHSigPi;
  fgVarNamesMap["kHasRICHSigKa"] = kHasRICHSigKa;
  fgVarNamesMap["kHasRICHSigPr"] = kHasRICHSigPr;
  fgVarNamesMap["kHasRICHSigDe"] = kHasRICHSigDe;
  fgVarNamesMap["kHasRICHSigTr"] = kHasRICHSigTr;
  fgVarNamesMap["kHasRICHSigHe3"] = kHasRICHSigHe3;
  fgVarNamesMap["kHasRICHSigAl"] = kHasRICHSigAl;
  fgVarNamesMap["kRICHnSigmaEl"] = kRICHnSigmaEl;
  fgVarNamesMap["kRICHnSigmaMu"] = kRICHnSigmaMu;
  fgVarNamesMap["kRICHnSigmaPi"] = kRICHnSigmaPi;
  fgVarNamesMap["kRICHnSigmaKa"] = kRICHnSigmaKa;
  fgVarNamesMap["kRICHnSigmaPr"] = kRICHnSigmaPr;
  fgVarNamesMap["kRICHnSigmaDe"] = kRICHnSigmaDe;
  fgVarNamesMap["kRICHnSigmaTr"] = kRICHnSigmaTr;
  fgVarNamesMap["kRICHnSigmaHe3"] = kRICHnSigmaHe3;
  fgVarNamesMap["kRICHnSigmaAl"] = kRICHnSigmaAl;
  fgVarNamesMap["kOuterTOFnSigmaEl"] = kOuterTOFnSigmaEl;
  fgVarNamesMap["kOuterTOFnSigmaMu"] = kOuterTOFnSigmaMu;
  fgVarNamesMap["kOuterTOFnSigmaPi"] = kOuterTOFnSigmaPi;
  fgVarNamesMap["kOuterTOFnSigmaKa"] = kOuterTOFnSigmaKa;
  fgVarNamesMap["kOuterTOFnSigmaPr"] = kOuterTOFnSigmaPr;
  fgVarNamesMap["kOuterTOFnSigmaDe"] = kOuterTOFnSigmaDe;
  fgVarNamesMap["kOuterTOFnSigmaTr"] = kOuterTOFnSigmaTr;
  fgVarNamesMap["kOuterTOFnSigmaHe3"] = kOuterTOFnSigmaHe3;
  fgVarNamesMap["kOuterTOFnSigmaAl"] = kOuterTOFnSigmaAl;
  fgVarNamesMap["kInnerTOFnSigmaEl"] = kInnerTOFnSigmaEl;
  fgVarNamesMap["kInnerTOFnSigmaMu"] = kInnerTOFnSigmaMu;
  fgVarNamesMap["kInnerTOFnSigmaPi"] = kInnerTOFnSigmaPi;
  fgVarNamesMap["kInnerTOFnSigmaKa"] = kInnerTOFnSigmaKa;
  fgVarNamesMap["kInnerTOFnSigmaPr"] = kInnerTOFnSigmaPr;
  fgVarNamesMap["kInnerTOFnSigmaDe"] = kInnerTOFnSigmaDe;
  fgVarNamesMap["kInnerTOFnSigmaTr"] = kInnerTOFnSigmaTr;
  fgVarNamesMap["kInnerTOFnSigmaHe3"] = kInnerTOFnSigmaHe3;
  fgVarNamesMap["kInnerTOFnSigmaAl"] = kInnerTOFnSigmaAl;
  fgVarNamesMap["kRICHSeparationKPi"] = kRICHSeparationKPi;
  fgVarNamesMap["kRICHSeparationKPr"] = kRICHSeparationKPr;
  fgVarNamesMap["kRICHSeparationKEl"] = kRICHSeparationKEl;
  fgVarNamesMap["kRICHSeparationPiPr"] = kRICHSeparationPiPr;
  fgVarNamesMap["kRICHSeparationPiEl"] = kRICHSeparationPiEl;
  fgVarNamesMap["kRICHSeparationPrEl"] = kRICHSeparationPrEl;
  fgVarNamesMap["kInnerTOFSeparationKPi"] = kInnerTOFSeparationKPi;
  fgVarNamesMap["kInnerTOFSeparationKPr"] = kInnerTOFSeparationKPr;
  fgVarNamesMap["kInnerTOFSeparationKEl"] = kInnerTOFSeparationKEl;
  fgVarNamesMap["kInnerTOFSeparationPiPr"] = kInnerTOFSeparationPiPr;
  fgVarNamesMap["kInnerTOFSeparationPiEl"] = kInnerTOFSeparationPiEl;
  fgVarNamesMap["kInnerTOFSeparationPrEl"] = kInnerTOFSeparationPrEl;
  fgVarNamesMap["kOuterTOFSeparationKPi"] = kOuterTOFSeparationKPi;
  fgVarNamesMap["kOuterTOFSeparationKPr"] = kOuterTOFSeparationKPr;
  fgVarNamesMap["kOuterTOFSeparationKEl"] = kOuterTOFSeparationKEl;
  fgVarNamesMap["kOuterTOFSeparationPiPr"] = kOuterTOFSeparationPiPr;
  fgVarNamesMap["kOuterTOFSeparationPiEl"] = kOuterTOFSeparationPiEl;
  fgVarNamesMap["kOuterTOFSeparationPrEl"] = kOuterTOFSeparationPrEl;
}

//__________________________________________________________________
bool VarManager::computeBarrelAssocTimeCompat(float trackTime, float trackTimeRes, bool timeResIsRange, bool isPVContributor,
                                              int64_t origBC, float origCollTime, int origNumContrib,
                                              int64_t collBC, float collTime, float collTimeRes,
                                              float nSigma, float timeMargin, int bcWindowForOneSigma,
                                              int usePVAssociation, int maxPvContribLowMult, float* values)
{
  //
  // Mirrors the time-based association of Common/Core/CollisionAssociation.h::runAssocWithTime for central barrel tracks.
  // Every arithmetic step is kept identical to the associator (including the double->int64 truncations),
  //   so that re-applying it on skimmed associations with a smaller timeMargin reproduces a skim produced directly with that margin.
  // Only tracks assigned to a collision in the AO2D are handled (this is always the case for tracks written by the DQ table makers).
  //
  if (!values) {
    values = fgValues;
  }
  values[kTrackAssocDeltaTime] = -9999.f;
  values[kTrackAssocTimeThreshold] = 0.f;
  values[kTrackAssocDeltaTimeNorm] = 9999.f;

  constexpr double BunchSpacingNS = o2::constants::lhc::LHCBunchSpacingNS;

  // (1) BC pre-window (CollisionAssociation.h: trackBCCache, bcOffsetMax, bcOffsetWindow)
  //     NOTE: the associator uses the raw trackTime here also for PV contributors
  const int64_t bcOffsetMax = static_cast<int64_t>(bcWindowForOneSigma * nSigma + timeMargin / BunchSpacingNS);
  const int64_t trackBCCache = static_cast<int64_t>(static_cast<double>(origBC) + static_cast<double>(trackTime) / BunchSpacingNS);
  if (std::abs(trackBCCache - collBC) > bcOffsetMax) {
    return false;
  }

  // (2) PV-contributor handling (usePVAssociation: 0 off, 1 OnlySameBc, 2 SameBcAndLowMult)
  constexpr int OnlySameBc = 1;
  constexpr int SameBcAndLowMult = 2;
  const bool pvMode = (usePVAssociation == OnlySameBc && isPVContributor) ||
                      (usePVAssociation == SameBcAndLowMult && isPVContributor && origNumContrib > maxPvContribLowMult);
  float tTrack = trackTime;
  float tTrackRes = trackTimeRes;
  if (pvMode) {
    tTrack = origCollTime;                          // time of the ORIGINAL collision
    tTrackRes = static_cast<float>(BunchSpacingNS); // 1 BC
  }

  // (3) time difference and threshold
  const int64_t bcOffset = origBC - collBC;
  const float collTimeRes2 = collTimeRes * collTimeRes;
  const float deltaTime = tTrack - collTime + bcOffset * static_cast<float>(BunchSpacingNS);
  float threshold = 0.f;
  if (pvMode) {
    threshold = tTrackRes; // margin NOT applied
  } else if (timeResIsRange) {
    threshold = tTrackRes + nSigma * std::sqrt(collTimeRes2) + timeMargin;
  } else {
    threshold = nSigma * std::sqrt(collTimeRes2 + tTrackRes * tTrackRes) + timeMargin;
  }

  values[kTrackAssocDeltaTime] = deltaTime;
  values[kTrackAssocTimeThreshold] = threshold;
  values[kTrackAssocDeltaTimeNorm] = (threshold > 0.f) ? std::abs(deltaTime) / threshold : 9999.f;
  return std::abs(deltaTime) < threshold;
}
