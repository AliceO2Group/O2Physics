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

/// \file UPCRofHelpers.h
/// \brief Time structure (TF, orbit, ITS ROF, BC) of a run and helpers for ITS-ROF-based UPC analyses
/// \author Minjung Kim (CERN)

#ifndef PWGUD_CORE_UPCROFHELPERS_H_
#define PWGUD_CORE_UPCROFHELPERS_H_

#include <CommonConstants/LHCConstants.h>

#include <algorithm>
#include <bitset>
#include <cmath>
#include <cstdint>
#include <map>
#include <utility>

namespace o2::upc::rof
{
constexpr int NBCsPerOrbit = o2::constants::lhc::LHCMaxBunches;

/// Time structure of one run: TF length and border margins, ITS ROF length / bias / border margins, filling scheme.
/// Conventions as in EventSelectionModule: bcInTF = (globalBC - bcSOR) % nBCsPerTF, ROF index in the TF
/// rofInTF = (bcInTF + rofLength - rofOffset) / rofLength (index 0 merges the partial ROFs at the TF start and end).
struct RunTiming {
  int runNumber = -1;
  int64_t bcSOR = 0;
  int64_t nBCsPerTF = 0;
  int tfStartBorder = 0;
  int tfEndBorder = 0;
  int rofOffset = 0;
  int rofLength = 0;
  int rofStartBorder = 0;
  int rofEndBorder = 0;
  int nRofPerTF = 0;
  std::bitset<NBCsPerOrbit> collidingBCs;

  [[nodiscard]] uint32_t tfId(int64_t globalBC) const { return static_cast<uint32_t>((globalBC - bcSOR) / nBCsPerTF); }
  [[nodiscard]] int64_t bcInTF(int64_t globalBC) const { return (globalBC - bcSOR) % nBCsPerTF; }
  [[nodiscard]] int64_t tfStartBC(uint32_t tf) const { return bcSOR + static_cast<int64_t>(tf) * nBCsPerTF; }
  [[nodiscard]] int rofInTF(int64_t bcTF) const { return static_cast<int>((bcTF + rofLength - rofOffset) / rofLength % nRofPerTF); }
  /// first BC (in TF) of ROF k >= 1
  [[nodiscard]] int64_t rofStartInTF(int k) const { return rofOffset + static_cast<int64_t>(k - 1) * rofLength; }
  [[nodiscard]] int bcInRof(int64_t bcTF) const { return static_cast<int>((bcTF + rofLength - rofOffset) % rofLength); }
  [[nodiscard]] int rofSlot(int bcInOrbit) const { return ((bcInOrbit - rofOffset) % NBCsPerOrbit + NBCsPerOrbit) % NBCsPerOrbit / rofLength; }
  [[nodiscard]] bool noTFBorder(int64_t bcTF) const { return bcTF > tfStartBorder && bcTF < nBCsPerTF - tfEndBorder; }
  [[nodiscard]] bool noRofBorder(int64_t bcTF) const
  {
    const int b = bcInRof(bcTF);
    return b > rofStartBorder && b < rofLength - rofEndBorder;
  }
  /// ROF k (>= 1) lies fully inside the TF border margins
  [[nodiscard]] bool rofInsideTF(int k) const
  {
    const int64_t s = rofStartInTF(k);
    return s > tfStartBorder && s + rofLength - 1 < nBCsPerTF - tfEndBorder;
  }
  [[nodiscard]] bool isColliding(int64_t globalBC) const { return collidingBCs[globalBC % NBCsPerOrbit]; }
};

/// BC offset given by the TOF-matched PV contributors of a vertex: majority vote of round(trackTime / 25 ns) over the
/// PV contributors with TOF and trackTimeRes <= maxTimeRes. Returns {offset, number of contributors with that offset}.
template <typename TracksT>
std::pair<int16_t, uint8_t> tofBcOffset(TracksT const& tracks, float maxTimeRes)
{
  std::map<int, int> votes;
  for (const auto& track : tracks) {
    if (track.isPVContributor() && track.hasTOF() && track.trackTimeRes() > 0.f && track.trackTimeRes() <= maxTimeRes) {
      votes[static_cast<int>(std::lround(track.trackTime() / o2::constants::lhc::LHCBunchSpacingNS))]++;
    }
  }
  int16_t offset = 0;
  uint8_t n = 0;
  for (const auto& [k, c] : votes) {
    if (c > n) {
      n = static_cast<uint8_t>(std::min(c, 255));
      offset = static_cast<int16_t>(k);
    }
  }
  return {offset, n};
}

} // namespace o2::upc::rof

#endif // PWGUD_CORE_UPCROFHELPERS_H_
