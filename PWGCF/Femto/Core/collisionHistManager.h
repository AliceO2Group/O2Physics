// Copyright 2019-2022 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file collisionHistManager.h
/// \brief collision histogram manager
/// \author anton.riedel@tum.de, TU München, anton.riedel@tum.de

#ifndef PWGCF_FEMTO_CORE_COLLISIONHISTMANAGER_H_
#define PWGCF_FEMTO_CORE_COLLISIONHISTMANAGER_H_

#include "PWGCF/Femto/Core/femtoUtils.h"
#include "PWGCF/Femto/Core/histManager.h"
#include "PWGCF/Femto/Core/modes.h"

#include <CommonConstants/MathConstants.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>

#include <array>
#include <cmath>
#include <map>
#include <string>
#include <string_view>
#include <vector>

namespace o2::analysis::femto::colhistmanager
{
enum ColHist {
  kPosZ,
  kMult,
  kCent,
  kMagField,
  // qa
  kPosX,
  kPosY,
  kPos,
  kOccupancy,
  kSphericity,
  // 2d
  kPoszVsMult,
  kPoszVsCent,
  kCentVsMult,
  kCentVsSphericity,
  kMultVsSphericity,
  kFT0AvsFT0C,
  // event shape
  kQvector,
  kEventPlaneAngle,
  // mc
  kTruePosZ,       // pure mc-truth, no reco collision (kMc without kReco)
  kTrueCent,       // pure mc-truth, no reco collision (kMc without kReco)
  kTrueMult,       // pure mc-truth, no reco collision (kMc without kReco)
  kTruePosZVsPosZ, // reco-vs-truth correlation (kReco and kMc both set)
  kTrueCentVsCent, // reco-vs-truth correlation (kReco and kMc both set)
  kTrueMultVsMult, // reco-vs-truth correlation (kReco and kMc both set)
  kColHistLast
};

constexpr std::string_view AnalysisDir = "Analysis/";
constexpr std::string_view QaDir = "QA/";
constexpr std::string_view McDir = "MC/";

// prefixes: dedicated to the collision histograms, independent of whatever pair/triplet-type
// prefix the enclosing builder uses for its other managers -- keeps every collision histogram
// under one shared "Collision/" directory regardless of which pair/triplet type produced it.
// Standalone QA tasks have no SE/ME split, so they use PrefixQa directly.
inline constexpr char PrefixQa[] = "Collision/";
inline constexpr char PrefixSe[] = "Collision/SE/";
inline constexpr char PrefixMe[] = "Collision/ME/";

constexpr std::array<histmanager::HistInfo<ColHist>, kColHistLast> HistTable = {
  {
    {kPosZ, o2::framework::HistType::kTH1F, "hPosZ", "Vertex Z; V_{Z} (cm); Entries"},
    {kMult, o2::framework::HistType::kTH1F, "hMult", "Multiplicity; Multiplicity; Entries"},
    {kCent, o2::framework::HistType::kTH1F, "hCent", "Centrality; Centrality (%); Entries"},
    {kMagField, o2::framework::HistType::kTH1F, "hMagField", "Magnetic Field; B (kG); Entries"},
    // qa
    {kPosX, o2::framework::HistType::kTH1F, "hPosX", "Vertex X; V_{X} (cm); Entries"},
    {kPosY, o2::framework::HistType::kTH1F, "hPosY", "Vertex Y; V_{Y} (cm); Entries"},
    {kPos, o2::framework::HistType::kTH1F, "hPos", "Primary vertex; V_{pos} (cm); Entries"},
    {kSphericity, o2::framework::HistType::kTH1F, "hSphericity", "Sphericity; Sphericity; Entries"},
    {kOccupancy, o2::framework::HistType::kTH1F, "hOccupancy", "Occupancy; Occupancy; Entries"},
    // 2d
    {kPoszVsMult, o2::framework::HistType::kTH2F, "hPoszVsMult", "Vertex Z vs Multiplicity; V_{Z} (cm); Multiplicity"},
    {kPoszVsCent, o2::framework::HistType::kTH2F, "hPoszVsCent", "Vertex Z vs Centrality; V_{Z} (cm); Centrality (%)"},
    {kCentVsMult, o2::framework::HistType::kTH2F, "hCentVsMult", "Centrality vs Multiplicity; Centrality (%); Multiplicity"},
    {kMultVsSphericity, o2::framework::HistType::kTH2F, "hMultVsSphericity", "Multiplicity vs Sphericity; Multiplicity; Sphericity"},
    {kCentVsSphericity, o2::framework::HistType::kTH2F, "hCentVsSphericity", "Centrality vs Sphericity; Centrality (%); Sphericity"},
    {kFT0AvsFT0C, o2::framework::HistType::kTH2F, "hFT0AvsFT0C", "FT0A centrality vs FT0C centrality; Centrality_{FT0A} (%); Centrality_{FT0C} (%)"},
    // event shape
    {kQvector, o2::framework::HistType::kTH1F, "hQvector", "q-vector; q-vector; Entries"},
    {kEventPlaneAngle, o2::framework::HistType::kTH1F, "hEventPlaneAngle", "Event Plane angle; #Psi_{EP}; Entries"},
    // mc
    {kTruePosZ, o2::framework::HistType::kTH1F, "hTruePosZ", "True vertex Z (mc-truth collision); V_{Z,True} (cm); Entries"},
    {kTrueCent, o2::framework::HistType::kTH1F, "hTrueCent", "True centrality (mc-truth collision); Centrality_{True} (%); Entries"},
    {kTrueMult, o2::framework::HistType::kTH1F, "hTrueMult", "True multiplicity (mc-truth collision); Multiplicity_{True}; Entries"},
    {kTruePosZVsPosZ, o2::framework::HistType::kTH2F, "hTruePosZVsPosZ", "True Vertex Z vs Vertex Z; V_{Z,True} (cm); V_{Z} (cm)"},
    {kTrueCentVsCent, o2::framework::HistType::kTH2F, "hTrueCentVsCent", "True centrality vs centrality; Centrality_{True} (%); Centrality (%)"},
    {kTrueMultVsMult, o2::framework::HistType::kTH2F, "hTrueMultVsMult", "True multiplicity vs multiplicity; Multiplicity_{True}; Multiplicity"},
  }};

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define COL_HIST_ANALYSIS_MAP(conf) \
  {kPosZ, {(conf).vtxZ}},           \
    {kMult, {(conf).mult}},         \
    {kCent, {(conf).cent}},         \
    {kMagField, {(conf).magField}}, \
    {kQvector, {(conf).qvector}},   \
    {kEventPlaneAngle, {(conf).eventPlaneAngle}},

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define COL_HIST_QA_MAP(confAnalysis, confQa)                        \
  {kPosX, {(confQa).vtxXY}},                                         \
    {kPosY, {(confQa).vtxXY}},                                       \
    {kPos, {(confQa).vtx}},                                          \
    {kSphericity, {(confQa).sphericity}},                            \
    {kOccupancy, {(confQa).occupancy}},                              \
    {kPoszVsMult, {(confAnalysis).vtxZ, (confAnalysis).mult}},       \
    {kPoszVsCent, {(confAnalysis).vtxZ, (confAnalysis).cent}},       \
    {kCentVsMult, {(confAnalysis).cent, (confAnalysis).mult}},       \
    {kMultVsSphericity, {(confAnalysis).mult, (confQa).sphericity}}, \
    {kCentVsSphericity, {(confAnalysis).cent, (confQa).sphericity}}, \
    {kFT0AvsFT0C, {(confAnalysis).cent, (confAnalysis).cent}},

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define COL_HIST_MC_MAP(conf)                      \
  {kTruePosZ, {(conf).vtxZ}},                      \
    {kTrueCent, {(conf).cent}},                    \
    {kTrueMult, {(conf).mult}},                    \
    {kTruePosZVsPosZ, {(conf).vtxZ, (conf).vtxZ}}, \
    {kTrueCentVsCent, {(conf).cent, (conf).cent}}, \
    {kTrueMultVsMult, {(conf).mult, (conf).mult}},

template <typename T>
auto makeColHistSpecMap(const T& confBinningAnalysis)
{
  return std::map<ColHist, std::vector<o2::framework::AxisSpec>>{
    COL_HIST_ANALYSIS_MAP(confBinningAnalysis)};
}

template <typename T>
auto makeColMcHistSpecMap(const T& confBinningAnalysis)
{
  return std::map<ColHist, std::vector<o2::framework::AxisSpec>>{
    COL_HIST_ANALYSIS_MAP(confBinningAnalysis)
      COL_HIST_MC_MAP(confBinningAnalysis)};
}

template <typename T1, typename T2>
auto makeColQaHistSpecMap(const T1& confBinningAnalysis, const T2& confBinningQa)
{
  return std::map<ColHist, std::vector<o2::framework::AxisSpec>>{
    COL_HIST_ANALYSIS_MAP(confBinningAnalysis)
      COL_HIST_QA_MAP(confBinningAnalysis, confBinningQa)};
}

template <typename T1, typename T2>
auto makeColMcQaHistSpecMap(const T1& confBinningAnalysis, const T2& confBinningQa)
{
  return std::map<ColHist, std::vector<o2::framework::AxisSpec>>{
    COL_HIST_ANALYSIS_MAP(confBinningAnalysis)
      COL_HIST_QA_MAP(confBinningAnalysis, confBinningQa)
        COL_HIST_MC_MAP(confBinningAnalysis)};
}

// pure mc-truth collision (no reco counterpart) uses kTruePosZ/kTrueCent/kTrueMult,
// which are already included in makeColMcHistSpecMap()/makeColMcQaHistSpecMap() above —
// no separate spec-map builder needed; just don't pass a reco collision to fill().

#undef COL_HIST_ANALYSIS_MAP
#undef COL_HIST_QA_MAP
#undef COL_HIST_MC_MAP

struct ConfCollisionBinning : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("CollisionBinning");
  o2::framework::ConfigurableAxis vtxZ{"vtxZ", {200, -10, 10}, "Vertex Z binning"};
  o2::framework::ConfigurableAxis mult{"mult", {200, 0, 200}, "Multiplicity binning"};
  o2::framework::ConfigurableAxis cent{"cent", {100, 0.0f, 100.0f}, "Centrality (multiplicity percentile) binning"};
  o2::framework::ConfigurableAxis magField{"magField", {11, -5.5, 5.5}, "Magnetic field binning"};
  o2::framework::Configurable<bool> plotEventShape{"plotEventShape", false, "Activate histograms for event shape (qvector, event plane angle)"};
  o2::framework::ConfigurableAxis qvector{"qvector", {100, 0.0f, 100.0f}, "Q-vector binning"};
  o2::framework::ConfigurableAxis eventPlaneAngle{"eventPlaneAngle", {720, 0, 1.f * o2::constants::math::PI}, "Event plane angle binning"};
};

struct ConfCollisionQaBinning : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("CollisionQaBinning");
  o2::framework::Configurable<bool> plot2d{"plot2d", true, "Enable 2d QA histograms"};
  o2::framework::ConfigurableAxis vtx{"vtx", {120, 0.f, 12.f}, "Vertex position binning"};
  o2::framework::ConfigurableAxis vtxXY{"vtxXY", {100, -1.f, 1.f}, "Vertex X/Y binning"};
  o2::framework::ConfigurableAxis sphericity{"sphericity", {100, 0.f, 1.f}, "Sphericity Binning"};
  o2::framework::ConfigurableAxis occupancy{"occupancy", {500, 0.f, 5000.f}, "Occupancy Binning"};
};

template <auto& prefix>
class CollisionHistManager
{
 public:
  CollisionHistManager() = default;
  ~CollisionHistManager() = default;

  template <modes::Mode mode, typename T>
  void init(o2::framework::HistogramRegistry* registry,
            std::map<ColHist, std::vector<o2::framework::AxisSpec>> const& Specs,
            T const& ConfCollisionBinning)
  {
    mHistogramRegistry = registry;
    mPlotEventShape = ConfCollisionBinning.plotEventShape.value;
    if constexpr (isFlagSet(mode, modes::Mode::kReco)) {
      initAnalysis(Specs);
    }
    if constexpr (isFlagSet(mode, modes::Mode::kQa)) {
      initQa(Specs);
    }
    // reco-vs-truth correlation: requires BOTH a reco collision and mc info
    if constexpr (isFlagSet(mode, modes::Mode::kReco) && isFlagSet(mode, modes::Mode::kMc)) {
      initMc(Specs);
    }
    // pure mc-truth collision: requires mc info WITHOUT a reco collision
    if constexpr (isFlagSet(mode, modes::Mode::kMc) && !isFlagSet(mode, modes::Mode::kReco)) {
      initMcTruth(Specs);
    }
  }

  template <typename T>
  void enableOptionalHistograms(T const& ConfBinningQa)
  {
    mPlot2d = ConfBinningQa.plot2d.value;
  }

  template <modes::Mode mode, typename T1, typename T2>
  void init(o2::framework::HistogramRegistry* registry,
            std::map<ColHist, std::vector<o2::framework::AxisSpec>> const& Specs,
            T1 const& ConfCollisionBinning,
            T2 const& ConfBinningQa)
  {
    enableOptionalHistograms(ConfBinningQa);
    init<mode>(registry, Specs, ConfCollisionBinning);
  }

  // single-collision fill: reco-only, qa-only, or pure mc-truth (kMc without kReco)
  template <modes::Mode mode, typename T>
  void fill(T const& col)
  {
    if constexpr (isFlagSet(mode, modes::Mode::kReco)) {
      fillAnalysis(col);
    }
    if constexpr (isFlagSet(mode, modes::Mode::kQa)) {
      fillQa(col);
    }
    if constexpr (isFlagSet(mode, modes::Mode::kMc) && !isFlagSet(mode, modes::Mode::kReco)) {
      fillMc(col);
    }
  }

  // two-argument fill: reco collision + its matched mc collision, for True-vs-Reco correlation
  template <modes::Mode mode, typename T1, typename T2>
  void fill(T1 const& col, T2 const& mcCols)
  {
    if constexpr (isFlagSet(mode, modes::Mode::kReco)) {
      fillAnalysis(col);
    }
    if constexpr (isFlagSet(mode, modes::Mode::kQa)) {
      fillQa(col);
    }
    if constexpr (isFlagSet(mode, modes::Mode::kReco) && isFlagSet(mode, modes::Mode::kMc)) {
      fillMc(col, mcCols);
    }
  }

 private:
  void initAnalysis(std::map<ColHist, std::vector<o2::framework::AxisSpec>> const& Specs)
  {
    std::string analysisDir = std::string(prefix) + std::string(AnalysisDir);
    mHistogramRegistry->add(analysisDir + getHistNameV2(kPosZ, HistTable), getHistDesc(kPosZ, HistTable), getHistType(kPosZ, HistTable), {Specs.at(kPosZ)});
    mHistogramRegistry->add(analysisDir + getHistNameV2(kMult, HistTable), getHistDesc(kMult, HistTable), getHistType(kMult, HistTable), {Specs.at(kMult)});
    mHistogramRegistry->add(analysisDir + getHistNameV2(kCent, HistTable), getHistDesc(kCent, HistTable), getHistType(kCent, HistTable), {Specs.at(kCent)});
    mHistogramRegistry->add(analysisDir + getHistNameV2(kMagField, HistTable), getHistDesc(kMagField, HistTable), getHistType(kMagField, HistTable), {Specs.at(kMagField)});

    if (mPlotEventShape) {
      mHistogramRegistry->add(analysisDir + getHistNameV2(kQvector, HistTable), getHistDesc(kQvector, HistTable), getHistType(kQvector, HistTable), {Specs.at(kQvector)});
      mHistogramRegistry->add(analysisDir + getHistNameV2(kEventPlaneAngle, HistTable), getHistDesc(kEventPlaneAngle, HistTable), getHistType(kEventPlaneAngle, HistTable), {Specs.at(kEventPlaneAngle)});
    }
  }

  void initQa(std::map<ColHist, std::vector<o2::framework::AxisSpec>> const& Specs)
  {
    std::string qaDir = std::string(prefix) + std::string(QaDir);
    mHistogramRegistry->add(qaDir + getHistNameV2(kPosX, HistTable), getHistDesc(kPosX, HistTable), getHistType(kPosX, HistTable), {Specs.at(kPosX)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kPosY, HistTable), getHistDesc(kPosY, HistTable), getHistType(kPosY, HistTable), {Specs.at(kPosY)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kPos, HistTable), getHistDesc(kPos, HistTable), getHistType(kPos, HistTable), {Specs.at(kPos)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kSphericity, HistTable), getHistDesc(kSphericity, HistTable), getHistType(kSphericity, HistTable), {Specs.at(kSphericity)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kOccupancy, HistTable), getHistDesc(kOccupancy, HistTable), getHistType(kOccupancy, HistTable), {Specs.at(kOccupancy)});
    if (mPlot2d) {
      mHistogramRegistry->add(qaDir + getHistNameV2(kPoszVsMult, HistTable), getHistDesc(kPoszVsMult, HistTable), getHistType(kPoszVsMult, HistTable), {Specs.at(kPoszVsMult)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kPoszVsCent, HistTable), getHistDesc(kPoszVsCent, HistTable), getHistType(kPoszVsCent, HistTable), {Specs.at(kPoszVsCent)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kCentVsMult, HistTable), getHistDesc(kCentVsMult, HistTable), getHistType(kCentVsMult, HistTable), {Specs.at(kCentVsMult)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kMultVsSphericity, HistTable), getHistDesc(kMultVsSphericity, HistTable), getHistType(kMultVsSphericity, HistTable), {Specs.at(kMultVsSphericity)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kCentVsSphericity, HistTable), getHistDesc(kCentVsSphericity, HistTable), getHistType(kCentVsSphericity, HistTable), {Specs.at(kCentVsSphericity)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kFT0AvsFT0C, HistTable), getHistDesc(kFT0AvsFT0C, HistTable), getHistType(kFT0AvsFT0C, HistTable), {Specs.at(kFT0AvsFT0C)});
    }
  }

  // reco-vs-truth correlation histograms (kReco and kMc both set)
  void initMc(std::map<ColHist, std::vector<o2::framework::AxisSpec>> const& Specs)
  {
    std::string mcDir = std::string(prefix) + std::string(McDir);
    mHistogramRegistry->add(mcDir + getHistNameV2(kTruePosZVsPosZ, HistTable), getHistDesc(kTruePosZVsPosZ, HistTable), getHistType(kTruePosZVsPosZ, HistTable), {Specs.at(kTruePosZVsPosZ)});
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueCentVsCent, HistTable), getHistDesc(kTrueCentVsCent, HistTable), getHistType(kTrueCentVsCent, HistTable), {Specs.at(kTrueCentVsCent)});
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueMultVsMult, HistTable), getHistDesc(kTrueMultVsMult, HistTable), getHistType(kTrueMultVsMult, HistTable), {Specs.at(kTrueMultVsMult)});
  }

  // pure mc-truth collision: 1D only, no reco collision exists (kMc without kReco)
  void initMcTruth(std::map<ColHist, std::vector<o2::framework::AxisSpec>> const& Specs)
  {
    std::string mcDir = std::string(prefix) + std::string(McDir);
    mHistogramRegistry->add(mcDir + getHistNameV2(kTruePosZ, HistTable), getHistDesc(kTruePosZ, HistTable), getHistType(kTruePosZ, HistTable), {Specs.at(kTruePosZ)});
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueCent, HistTable), getHistDesc(kTrueCent, HistTable), getHistType(kTrueCent, HistTable), {Specs.at(kTrueCent)});
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueMult, HistTable), getHistDesc(kTrueMult, HistTable), getHistType(kTrueMult, HistTable), {Specs.at(kTrueMult)});
  }

  template <typename T>
  void fillAnalysis(T const& col)
  {
    mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kPosZ, HistTable)), col.posZ());
    mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kMult, HistTable)), col.mult());
    mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kCent, HistTable)), col.cent());
    mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kMagField, HistTable)), col.magField());

    if (mPlotEventShape) {
      if constexpr (utils::HasEventShape<T>) {
        mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kQvector, HistTable)), col.qvec());
        mHistogramRegistry->fill(HIST(prefix) + HIST(AnalysisDir) + HIST(getHistName(kEventPlaneAngle, HistTable)), col.eventPlaneAngle());
      }
    }
  }

  template <typename T>
  void fillQa(T const& col)
  {
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPosX, HistTable)), col.posX());
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPosY, HistTable)), col.posY());
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPos, HistTable)), std::hypot(col.posX(), col.posY(), col.posZ()));
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kSphericity, HistTable)), col.sphericity());
    mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kOccupancy, HistTable)), col.trackOccupancyInTimeRange());
    if (mPlot2d) {
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPoszVsMult, HistTable)), col.posZ(), col.mult());
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kPoszVsCent, HistTable)), col.posZ(), col.cent());
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kCentVsMult, HistTable)), col.cent(), col.mult());
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kMultVsSphericity, HistTable)), col.mult(), col.sphericity());
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kCentVsSphericity, HistTable)), col.cent(), col.sphericity());
      mHistogramRegistry->fill(HIST(prefix) + HIST(QaDir) + HIST(getHistName(kFT0AvsFT0C, HistTable)), col.centFT0A(), col.centFT0C());
    }
  }

  // reco collision + matched mc collision: fill reco-vs-truth 2D correlations
  template <typename T1, typename T2>
  void fillMc(T1 const& col, T2 const& /*mcCols*/)
  {
    if (!col.has_fMcCol()) {
      return;
    }
    auto mcCol = col.template fMcCol_as<T2>();
    mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTruePosZVsPosZ, HistTable)), mcCol.posZ(), col.posZ());
    mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueCentVsCent, HistTable)), mcCol.cent(), col.cent());
    mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueMultVsMult, HistTable)), mcCol.mult(), col.mult());
  }

  // pure mc-truth collision: 'col' here IS the truth collision, no reco object exists
  template <typename T>
  void fillMc(T const& col)
  {
    mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTruePosZ, HistTable)), col.posZ());
    mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueCent, HistTable)), col.cent());
    mHistogramRegistry->fill(HIST(prefix) + HIST(McDir) + HIST(getHistName(kTrueMult, HistTable)), col.mult());
  }

  o2::framework::HistogramRegistry* mHistogramRegistry = nullptr;
  bool mPlotEventShape = false;
  bool mPlot2d = false;
};
} // namespace o2::analysis::femto::colhistmanager
#endif // PWGCF_FEMTO_CORE_COLLISIONHISTMANAGER_H_
