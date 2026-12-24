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

/// \file PIDHelpers.h
/// \brief Lightweight PID helper functions, usable without the full PID modules

#ifndef COMMON_CORE_PID_PIDHELPERS_H_
#define COMMON_CORE_PID_PIDHELPERS_H_

#include <CommonConstants/PhysicsConstants.h>
#include <ReconstructionDataFormats/PID.h>

#include <TPDGCode.h>

#include <cstdlib>

namespace o2::aod::pid
{
/// Get O2 PID index corresponding to MC PDG code.
/// \param pdgCode PDG code of the particle (the sign is ignored)
/// \param defaultPid value returned for PDG codes not among the species handled by o2::track::PID
///        (pion by default, as needed for the TPC Tune-on-Data sampling; pass -1 to flag them instead)
inline int getPIDIndex(const int pdgCode, const int defaultPid = o2::track::PID::Pion)
{
  switch (std::abs(pdgCode)) {
    case static_cast<int>(kElectron):
      return o2::track::PID::Electron;
    case static_cast<int>(kMuonMinus):
      return o2::track::PID::Muon;
    case static_cast<int>(kPiPlus):
      return o2::track::PID::Pion;
    case static_cast<int>(kKPlus):
      return o2::track::PID::Kaon;
    case static_cast<int>(kProton):
      return o2::track::PID::Proton;
    case static_cast<int>(o2::constants::physics::Pdg::kDeuteron):
      return o2::track::PID::Deuteron;
    case static_cast<int>(o2::constants::physics::Pdg::kTriton):
      return o2::track::PID::Triton;
    case static_cast<int>(o2::constants::physics::Pdg::kHelium3):
      return o2::track::PID::Helium3;
    case static_cast<int>(o2::constants::physics::Pdg::kAlpha):
      return o2::track::PID::Alpha;
    default:
      return defaultPid;
  }
}
} // namespace o2::aod::pid

#endif // COMMON_CORE_PID_PIDHELPERS_H_
