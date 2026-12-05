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

/// \file pairHistManagerDirs.h
/// \brief directory-name constants shared by PairHistManager and all of its submanagers
///        (pairAngularHistManager.h, pairHelicityHistManager.h, pairKstarHistManager.h,
///        pairResonanceHistManager.h, pairShHistManager.h, pairThreeDHistManager.h) -- split out
///        into their own header so every one of those files is independently compilable, rather
///        than relying on being textually included (in a specific order) from pairHistManager.h
/// \author Anton Riedel, TU München, anton.riedel@tum.de

#ifndef PWGCF_FEMTO_CORE_PAIRHISTMANAGERDIRS_H_
#define PWGCF_FEMTO_CORE_PAIRHISTMANAGERDIRS_H_

#include <string_view>

namespace o2::analysis::femto::pairhistmanager
{
constexpr std::string_view AnalysisDir = "Analysis/";
constexpr std::string_view MixingQaDir = "MixingQA/";
constexpr std::string_view McDir = "MC/";
} // namespace o2::analysis::femto::pairhistmanager

#endif // PWGCF_FEMTO_CORE_PAIRHISTMANAGERDIRS_H_
