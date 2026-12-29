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

/// \file photonHistManager.h
/// \brief histogram manager for photon (PCM) histograms
/// \author Anton Riedel, TU München, anton.riedel@tum.de

#ifndef PWGCF_FEMTO_CORE_PHOTONHISTMANAGER_H_
#define PWGCF_FEMTO_CORE_PHOTONHISTMANAGER_H_

#include "PWGCF/Femto/Core/histManager.h"
#include "PWGCF/Femto/Core/modes.h"

#include <CommonConstants/MathConstants.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>

#include <TH1.h>
#include <TPDGCode.h>

#include <array>
#include <map>
#include <string>
#include <string_view>
#include <vector>

namespace o2::analysis::femto::photonhistmanager
{
// enum for photon (PCM) histograms
enum PhotonHist {
  // analysis
  kPt,
  kEta,
  kPhi,
  // qa variables
  kCosPa,
  kPa,
  kDcaToPvXY,
  kDcaToPvZ,
  kChi2Ndf,
  kV0Radius,
  kDecayVtxX,
  kDecayVtxY,
  kDecayVtxZ,
  kDecayVtx,
  kPosDauTpcNSigmaEl,
  kNegDauTpcNSigmaEl,
  kPosDauPt,
  kNegDauPt,
  kAlpha,
  kQtArm,
  kPca,
  kPosDauTpcCrossedRows,
  kNegDauTpcCrossedRows,
  kPosDauTpcNCls,
  kNegDauTpcNCls,
  kPosDauTpcChi2NCl,
  kNegDauTpcChi2NCl,
  kPosDauItsNCls,
  kNegDauItsNCls,
  kPosDauItsLayerHits,
  kNegDauItsLayerHits,
  // 2d qa
  kPtVsEta,
  kPtVsPhi,
  kPhiVsEta,
  kPtVsCosPa,
  kPosDauVsNegDauTpcNSigmaEl,
  kPosDauTpcSignalVsP,
  kNegDauTpcSignalVsP,
  kArmenteros,
  kV0RadiusVsDecayVtxZ,
  // mc
  kOrigin,
  kPdg,
  kPdgMother,
  kTruePtVsPt,
  kTrueEtaVsEta,
  kTruePhiVsPhi,

  kPhotonHistLast
};

struct ConfPhotonBinning : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("PhotonBinning");
  o2::framework::ConfigurableAxis pt{"pt", {{600, 0, 6}}, "Pt"};
  o2::framework::ConfigurableAxis eta{"eta", {{300, -1.5, 1.5}}, "Eta"};
  o2::framework::ConfigurableAxis phi{"phi", {{720, 0, 1.f * o2::constants::math::TwoPI}}, "Phi"};
  o2::framework::ConfigurableAxis pdgCodes{"pdgCodes", {{8001, -4000.5, 4000.5}}, "MC ONLY: PDG codes of the photon and its mother"};
};

struct ConfPhotonQaBinning : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("PhotonQaBinning");
  o2::framework::Configurable<bool> plot2d{"plot2d", true, "Generate various 2D QA plots"};
  o2::framework::ConfigurableAxis cosPa{"cosPa", {{100, 0.95, 1}}, "Cosine of pointing angle"};
  o2::framework::ConfigurableAxis pa{"pa", {{180, 0, 1.f * o2::constants::math::PI}}, "Pointing angle"};
  o2::framework::ConfigurableAxis dcaToPv{"dcaToPv", {{200, -1, 1}}, "DCA of the photon to the PV (cm)"};
  o2::framework::ConfigurableAxis chi2Ndf{"chi2Ndf", {{100, 0, 50}}, "Chi2/NDF of the KF conversion vertex"};
  o2::framework::ConfigurableAxis v0Radius{"v0Radius", {{200, 0, 200}}, "Transverse radius of the conversion point (cm)"};
  o2::framework::ConfigurableAxis decayVertex{"decayVertex", {{200, 0, 200}}, "Distance of the conversion point from the nominal interaction point (cm)"};
  o2::framework::ConfigurableAxis decayVertexXyz{"decayVertexXyz", {{400, -200, 200}}, "X/Y/Z coordinate of the conversion point (cm)"};
  o2::framework::ConfigurableAxis tpcNSigmaEl{"tpcNSigmaEl", {{200, -10, 10}}, "TPC n sigma electron for daughters"};
  o2::framework::ConfigurableAxis dauPt{"dauPt", {{300, 0, 3}}, "Pt of the daughters"};
  o2::framework::ConfigurableAxis dauTpcInnerParam{"dauTpcInnerParam", {{200, 0, 4}}, "Momentum of the daughters at the inner wall of the TPC (GeV/#it{c})"};
  o2::framework::ConfigurableAxis dauTpcSignal{"dauTpcSignal", {{200, 0, 200}}, "TPC dE/dx of the daughters"};
  o2::framework::ConfigurableAxis alpha{"alpha", {{200, -1, 1}}, "Armenteros-Podolanski alpha"};
  o2::framework::ConfigurableAxis qtArm{"qtArm", {{250, 0, 0.25}}, "Armenteros-Podolanski qT (GeV/#it{c})"};
  o2::framework::ConfigurableAxis pca{"pca", {{100, 0, 5}}, "Distance of closest approach between the legs (cm)"};
  o2::framework::ConfigurableAxis dauTpcCrossedRows{"dauTpcCrossedRows", {{161, -0.5, 160.5}}, "TPC crossed rows of the daughters"};
  o2::framework::ConfigurableAxis dauTpcNCls{"dauTpcNCls", {{161, -0.5, 160.5}}, "TPC found clusters of the daughters"};
  o2::framework::ConfigurableAxis dauItsNCls{"dauItsNCls", {{8, -0.5, 7.5}}, "ITS clusters of the daughters"};
  o2::framework::ConfigurableAxis dauTpcChi2NCl{"dauTpcChi2NCl", {{100, 0, 10}}, "TPC chi2/cluster of the daughters"};
};

// must be in sync with enum PhotonHist
constexpr std::array<histmanager::HistInfo<PhotonHist>, kPhotonHistLast> HistTable = {
  {{kPt, o2::framework::HistType::kTH1F, "hPt", "Transverse Momentum; p_{T} (GeV/#it{c}); Entries"},
   {kEta, o2::framework::HistType::kTH1F, "hEta", "Pseudorapdity; #eta; Entries"},
   {kPhi, o2::framework::HistType::kTH1F, "hPhi", "Azimuthal angle; #varphi; Entries"},
   {kCosPa, o2::framework::HistType::kTH1F, "hCosPa", "Cosine of pointing angle; cos(#alpha); Entries"},
   {kPa, o2::framework::HistType::kTH1F, "hPa", "Pointing angle; #alpha; Entries"},
   {kDcaToPvXY, o2::framework::HistType::kTH1F, "hDcaToPvXY", "DCA_{xy} to PV; DCA_{xy} (cm); Entries"},
   {kDcaToPvZ, o2::framework::HistType::kTH1F, "hDcaToPvZ", "DCA_{z} to PV; DCA_{z} (cm); Entries"},
   {kChi2Ndf, o2::framework::HistType::kTH1F, "hChi2Ndf", "Chi2/NDF of KF conversion vertex; #chi^{2}/NDF; Entries"},
   {kV0Radius, o2::framework::HistType::kTH1F, "hV0Radius", "Transverse radius; r_{xy} (cm); Entries"},
   {kDecayVtxX, o2::framework::HistType::kTH1F, "hDecayVtxX", "X coordinate of conversion point; DV_{X} (cm); Entries"},
   {kDecayVtxY, o2::framework::HistType::kTH1F, "hDecayVtxY", "Y coordinate of conversion point; DV_{Y} (cm); Entries"},
   {kDecayVtxZ, o2::framework::HistType::kTH1F, "hDecayVtxZ", "Z coordinate of conversion point; DV_{Z} (cm); Entries"},
   {kDecayVtx, o2::framework::HistType::kTH1F, "hDecayVtx", "Distance of conversion point from primary vertex; DV (cm); Entries"},
   {kPosDauTpcNSigmaEl, o2::framework::HistType::kTH1F, "hPosDauTpcNSigmaEl", "TPC n#sigma_{e} of positive daughter; n#sigma_{TPC,e}; Entries"},
   {kNegDauTpcNSigmaEl, o2::framework::HistType::kTH1F, "hNegDauTpcNSigmaEl", "TPC n#sigma_{e} of negative daughter; n#sigma_{TPC,e}; Entries"},
   {kPosDauPt, o2::framework::HistType::kTH1F, "hPosDauPt", "p_{T} of positive daughter; p_{T} (GeV/#it{c}); Entries"},
   {kNegDauPt, o2::framework::HistType::kTH1F, "hNegDauPt", "p_{T} of negative daughter; p_{T} (GeV/#it{c}); Entries"},
   {kAlpha, o2::framework::HistType::kTH1F, "hAlpha", "Armenteros-Podolanski #alpha; #alpha; Entries"},
   {kQtArm, o2::framework::HistType::kTH1F, "hQtArm", "Armenteros-Podolanski q_{T}; q_{T} (GeV/#it{c}); Entries"},
   {kPca, o2::framework::HistType::kTH1F, "hPca", "Distance of closest approach between legs; DCA_{legs} (cm); Entries"},
   {kPosDauTpcCrossedRows, o2::framework::HistType::kTH1F, "hPosDauTpcCrossedRows", "TPC crossed rows of positive daughter; TPC crossed rows; Entries"},
   {kNegDauTpcCrossedRows, o2::framework::HistType::kTH1F, "hNegDauTpcCrossedRows", "TPC crossed rows of negative daughter; TPC crossed rows; Entries"},
   {kPosDauTpcNCls, o2::framework::HistType::kTH1F, "hPosDauTpcNCls", "TPC found clusters of positive daughter; TPC clusters; Entries"},
   {kNegDauTpcNCls, o2::framework::HistType::kTH1F, "hNegDauTpcNCls", "TPC found clusters of negative daughter; TPC clusters; Entries"},
   {kPosDauTpcChi2NCl, o2::framework::HistType::kTH1F, "hPosDauTpcChi2NCl", "TPC #chi^{2}/cluster of positive daughter; #chi^{2}_{TPC}/N_{cls}; Entries"},
   {kNegDauTpcChi2NCl, o2::framework::HistType::kTH1F, "hNegDauTpcChi2NCl", "TPC #chi^{2}/cluster of negative daughter; #chi^{2}_{TPC}/N_{cls}; Entries"},
   {kPosDauItsNCls, o2::framework::HistType::kTH1F, "hPosDauItsNCls", "ITS clusters of positive daughter; ITS clusters; Entries"},
   {kNegDauItsNCls, o2::framework::HistType::kTH1F, "hNegDauItsNCls", "ITS clusters of negative daughter; ITS clusters; Entries"},
   {kPosDauItsLayerHits, o2::framework::HistType::kTH1F, "hPosDauItsLayerHits", "ITS hits per layer of positive daughter; ITS layer; Entries"},
   {kNegDauItsLayerHits, o2::framework::HistType::kTH1F, "hNegDauItsLayerHits", "ITS hits per layer of negative daughter; ITS layer; Entries"},
   {kPtVsEta, o2::framework::HistType::kTH2F, "hPtVsEta", "p_{T} vs #eta; p_{T} (GeV/#it{c}) ; #eta"},
   {kPtVsPhi, o2::framework::HistType::kTH2F, "hPtVsPhi", "p_{T} vs #varphi; p_{T} (GeV/#it{c}) ; #varphi"},
   {kPhiVsEta, o2::framework::HistType::kTH2F, "hPhiVsEta", "#varphi vs #eta; #varphi ; #eta"},
   {kPtVsCosPa, o2::framework::HistType::kTH2F, "hPtVsCosPa", "p_{T} vs cosine of pointing angle; p_{T} (GeV/#it{c}); cos(#alpha)"},
   {kPosDauVsNegDauTpcNSigmaEl, o2::framework::HistType::kTH2F, "hPosDauVsNegDauTpcNSigmaEl", "TPC n#sigma_{e} of positive vs negative daughter; n#sigma_{TPC,e} (pos.); n#sigma_{TPC,e} (neg.)"},
   {kPosDauTpcSignalVsP, o2::framework::HistType::kTH2F, "hPosDauTpcSignalVsP", "TPC dE/dx vs p of positive daughter; p_{TPC} (GeV/#it{c}); dE/dx"},
   {kNegDauTpcSignalVsP, o2::framework::HistType::kTH2F, "hNegDauTpcSignalVsP", "TPC dE/dx vs p of negative daughter; p_{TPC} (GeV/#it{c}); dE/dx"},
   {kArmenteros, o2::framework::HistType::kTH2F, "hArmenteros", "Armenteros-Podolanski plot; #alpha; q_{T} (GeV/#it{c})"},
   {kV0RadiusVsDecayVtxZ, o2::framework::HistType::kTH2F, "hV0RadiusVsDecayVtxZ", "Conversion point in the RZ plane; DV_{Z} (cm); r_{xy} (cm)"},
   {kOrigin, o2::framework::HistType::kTH1F, "hOrigin", "Status Codes (=Origin); Status Code; Entries"},
   {kPdg, o2::framework::HistType::kTH1F, "hPdg", "PDG Codes of the common mother of the legs; PDG Code; Entries"},
   {kPdgMother, o2::framework::HistType::kTH1F, "hPdgMother", "PDG Codes of the mother of the photon; PDG Code; Entries"},
   {kTruePtVsPt, o2::framework::HistType::kTH2F, "hTruePtVsPt", "True transverse momentum vs transverse momentum; p_{T,True} (GeV/#it{c}); p_{T} (GeV/#it{c})"},
   {kTrueEtaVsEta, o2::framework::HistType::kTH2F, "hTrueEtaVsEta", "True pseudorapidity vs pseudorapidity; #eta_{True}; #eta"},
   {kTruePhiVsPhi, o2::framework::HistType::kTH2F, "hTruePhiVsPhi", "True azimuthal angle vs azimuthal angle; #varphi_{True}; #varphi"}},
};

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define PHOTON_HIST_ANALYSIS_MAP(conf) \
  {kPt, {(conf).pt}},                  \
    {kEta, {(conf).eta}},              \
    {kPhi, {(conf).phi}},

// the mc histograms are only booked in mc processing (mode with kMc), so they are always part of the spec maps
// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define PHOTON_HIST_MC_MAP(conf)               \
  {kTruePtVsPt, {(conf).pt, (conf).pt}},       \
    {kTrueEtaVsEta, {(conf).eta, (conf).eta}}, \
    {kTruePhiVsPhi, {(conf).phi, (conf).phi}}, \
    {kPdg, {(conf).pdgCodes}},                 \
    {kPdgMother, {(conf).pdgCodes}},

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define PHOTON_HIST_QA_MAP(confAnalysis, confQa)                                \
  {kCosPa, {(confQa).cosPa}},                                                   \
    {kPa, {(confQa).pa}},                                                       \
    {kDcaToPvXY, {(confQa).dcaToPv}},                                           \
    {kDcaToPvZ, {(confQa).dcaToPv}},                                            \
    {kChi2Ndf, {(confQa).chi2Ndf}},                                             \
    {kV0Radius, {(confQa).v0Radius}},                                           \
    {kDecayVtxX, {(confQa).decayVertexXyz}},                                    \
    {kDecayVtxY, {(confQa).decayVertexXyz}},                                    \
    {kDecayVtxZ, {(confQa).decayVertexXyz}},                                    \
    {kDecayVtx, {(confQa).decayVertex}},                                        \
    {kPosDauTpcNSigmaEl, {(confQa).tpcNSigmaEl}},                               \
    {kNegDauTpcNSigmaEl, {(confQa).tpcNSigmaEl}},                               \
    {kPosDauPt, {(confQa).dauPt}},                                              \
    {kNegDauPt, {(confQa).dauPt}},                                              \
    {kAlpha, {(confQa).alpha}},                                                 \
    {kQtArm, {(confQa).qtArm}},                                                 \
    {kPca, {(confQa).pca}},                                                     \
    {kPosDauTpcCrossedRows, {(confQa).dauTpcCrossedRows}},                      \
    {kNegDauTpcCrossedRows, {(confQa).dauTpcCrossedRows}},                      \
    {kPosDauTpcNCls, {(confQa).dauTpcNCls}},                                    \
    {kNegDauTpcNCls, {(confQa).dauTpcNCls}},                                    \
    {kPosDauTpcChi2NCl, {(confQa).dauTpcChi2NCl}},                              \
    {kNegDauTpcChi2NCl, {(confQa).dauTpcChi2NCl}},                              \
    {kPosDauItsNCls, {(confQa).dauItsNCls}},                                    \
    {kNegDauItsNCls, {(confQa).dauItsNCls}},                                    \
    {kPosDauItsLayerHits, {{7, -0.5, 6.5}}},                                    \
    {kNegDauItsLayerHits, {{7, -0.5, 6.5}}},                                    \
    {kPtVsEta, {(confAnalysis).pt, (confAnalysis).eta}},                        \
    {kPtVsPhi, {(confAnalysis).pt, (confAnalysis).phi}},                        \
    {kPhiVsEta, {(confAnalysis).phi, (confAnalysis).eta}},                      \
    {kPtVsCosPa, {(confAnalysis).pt, (confQa).cosPa}},                          \
    {kPosDauVsNegDauTpcNSigmaEl, {(confQa).tpcNSigmaEl, (confQa).tpcNSigmaEl}}, \
    {kPosDauTpcSignalVsP, {(confQa).dauTpcInnerParam, (confQa).dauTpcSignal}},  \
    {kNegDauTpcSignalVsP, {(confQa).dauTpcInnerParam, (confQa).dauTpcSignal}},  \
    {kArmenteros, {(confQa).alpha, (confQa).qtArm}},                            \
    {kV0RadiusVsDecayVtxZ, {(confQa).decayVertexXyz, (confQa).v0Radius}},

template <typename T>
auto makePhotonHistSpecMap(const T& confBinningAnalysis)
{
  return std::map<PhotonHist, std::vector<o2::framework::AxisSpec>>{
    PHOTON_HIST_ANALYSIS_MAP(confBinningAnalysis)
      PHOTON_HIST_MC_MAP(confBinningAnalysis)};
}

template <typename T1, typename T2>
std::map<PhotonHist, std::vector<o2::framework::AxisSpec>> makePhotonQaHistSpecMap(T1 const& confBinningAnalysis, T2 const& confBinningQa)
{
  return std::map<PhotonHist, std::vector<o2::framework::AxisSpec>>{
    PHOTON_HIST_ANALYSIS_MAP(confBinningAnalysis)
      PHOTON_HIST_QA_MAP(confBinningAnalysis, confBinningQa)
        PHOTON_HIST_MC_MAP(confBinningAnalysis)};
}

#undef PHOTON_HIST_ANALYSIS_MAP
#undef PHOTON_HIST_QA_MAP
#undef PHOTON_HIST_MC_MAP

inline constexpr char PrefixPhotonQa[] = "PhotonQA/";
// used only by the standalone QA task
inline constexpr char PrefixTwoPhotonResonanceDau1Qa[] = "TwoPhotonResonanceDau1Qa/";
inline constexpr char PrefixTwoPhotonResonanceDau2Qa[] = "TwoPhotonResonanceDau2Qa/";
// same-event siblings, used only by a pair builder's same-event resonance manager
inline constexpr char PrefixTwoPhotonResonanceDau1Se[] = "TwoPhotonResonanceDau1/SE/";
inline constexpr char PrefixTwoPhotonResonanceDau2Se[] = "TwoPhotonResonanceDau2/SE/";
// mixed-event siblings, used only by a pair builder's mixed-event resonance manager
inline constexpr char PrefixTwoPhotonResonanceDau1Me[] = "TwoPhotonResonanceDau1/ME/";
inline constexpr char PrefixTwoPhotonResonanceDau2Me[] = "TwoPhotonResonanceDau2/ME/";

inline constexpr char PrefixSigma0PhotonDauQa[] = "Sigma0PhotonDauQa/";
inline constexpr char PrefixSigma0PhotonDauSe[] = "Sigma0PhotonDau/SE/";
inline constexpr char PrefixSigma0PhotonDauMe[] = "Sigma0PhotonDau/ME/";

constexpr std::string_view AnalysisDir = "Analysis/";
constexpr std::string_view QaDir = "QA/";
constexpr std::string_view McDir = "MC/";

/// \class PhotonHistManager
/// \brief Histogram manager for PCM photon candidates
/// In mc processing the photon has to be joined with FPhotonLabels, which point to the common mother of the legs
template <auto& Prefix>
class PhotonHistManager
{
 public:
  PhotonHistManager() = default;
  ~PhotonHistManager() = default;

  // init for analysis only
  template <modes::Mode mode>
  void init(o2::framework::HistogramRegistry* registry, std::map<PhotonHist, std::vector<o2::framework::AxisSpec>> const& specs)
  {
    mHistogramRegistry = registry;
    if constexpr (modes::isFlagSet(mode, modes::Mode::kReco)) {
      this->initAnalysis(specs);
    }
    if constexpr (modes::isFlagSet(mode, modes::Mode::kMc)) {
      this->initMc(specs);
    }
  }

  // init for analysis + qa
  template <modes::Mode mode, typename T>
  void init(o2::framework::HistogramRegistry* registry, std::map<PhotonHist, std::vector<o2::framework::AxisSpec>> const& specs, T const& confQaBinning)
  {
    mHistogramRegistry = registry;
    mPlot2d = confQaBinning.plot2d.value;
    if constexpr (modes::isFlagSet(mode, modes::Mode::kReco)) {
      this->initAnalysis(specs);
    }
    if constexpr (modes::isFlagSet(mode, modes::Mode::kQa)) {
      this->initQa(specs);
    }
    if constexpr (modes::isFlagSet(mode, modes::Mode::kMc)) {
      this->initMc(specs);
    }
  }

  template <modes::Mode mode, typename T>
  void fill(T const& photon)
  {
    if constexpr (modes::isFlagSet(mode, modes::Mode::kReco)) {
      this->fillAnalysis(photon);
    }
    if constexpr (modes::isFlagSet(mode, modes::Mode::kQa)) {
      this->fillQa(photon);
    }
  }

  /// photon: additionally joined with FPhotonLabels
  template <modes::Mode mode, typename T1, typename T2, typename T3>
  void fill(T1 const& photon, T2 const& col, T3 const& /*mcParticles*/)
  {
    this->template fill<mode>(photon);
    if constexpr (modes::isFlagSet(mode, modes::Mode::kMc)) {
      this->template fillMc<T3>(photon, col);
    }
  }

 private:
  void initMc(std::map<PhotonHist, std::vector<o2::framework::AxisSpec>> const& specs)
  {
    std::string mcDir = std::string(Prefix) + std::string(McDir);
    for (auto const& hist : {kTruePtVsPt, kTrueEtaVsEta, kTruePhiVsPhi, kPdg, kPdgMother}) {
      mHistogramRegistry->add(mcDir + getHistNameV2(hist, HistTable), getHistDesc(hist, HistTable), getHistType(hist, HistTable), {specs.at(hist)});
    }
    const o2::framework::AxisSpec axisOrigin = {static_cast<int>(modes::McOrigin::kMcOriginLast), -0.5, static_cast<double>(modes::McOrigin::kMcOriginLast) - 0.5};
    mHistogramRegistry->add(mcDir + getHistNameV2(kOrigin, HistTable), getHistDesc(kOrigin, HistTable), getHistType(kOrigin, HistTable), {axisOrigin});
    auto* axis = mHistogramRegistry->get<TH1>(HIST(Prefix) + HIST(McDir) + HIST(histmanager::getHistName(kOrigin, HistTable)))->GetXaxis();
    for (auto const& origin : {modes::McOrigin::kNoMcParticle, modes::McOrigin::kFromWrongCollision, modes::McOrigin::kPhysicalPrimary,
                               modes::McOrigin::kFromSecondaryDecay, modes::McOrigin::kFromMaterial, modes::McOrigin::kMissidentified}) {
      axis->SetBinLabel(1 + static_cast<int>(origin), modes::mcOriginToString(origin));
    }
  }

  /// same classification as for the other particles: no common mother of the legs (fake), wrong collision,
  /// common mother is not a photon (e.g. a pi0 Dalitz decay) -> misidentified, otherwise the origin of the photon
  template <typename T1, typename T2, typename T3>
  void fillMc(T2 const& photon, T3 const& col)
  {
    if (!photon.has_fMcParticle()) {
      mHistogramRegistry->fill(HIST(Prefix) + HIST(McDir) + HIST(getHistName(kPdg, HistTable)), 0);
      mHistogramRegistry->fill(HIST(Prefix) + HIST(McDir) + HIST(getHistName(kOrigin, HistTable)), static_cast<float>(modes::McOrigin::kNoMcParticle));
      return;
    }
    auto mcParticle = photon.template fMcParticle_as<T1>();
    if (mcParticle.fMcColId() != col.fMcColId()) {
      mHistogramRegistry->fill(HIST(Prefix) + HIST(McDir) + HIST(getHistName(kOrigin, HistTable)), static_cast<float>(modes::McOrigin::kFromWrongCollision));
    } else if (mcParticle.pdgCode() != PDG_t::kGamma) {
      mHistogramRegistry->fill(HIST(Prefix) + HIST(McDir) + HIST(getHistName(kOrigin, HistTable)), static_cast<float>(modes::McOrigin::kMissidentified));
    } else {
      mHistogramRegistry->fill(HIST(Prefix) + HIST(McDir) + HIST(getHistName(kOrigin, HistTable)), mcParticle.origin());
    }
    mHistogramRegistry->fill(HIST(Prefix) + HIST(McDir) + HIST(getHistName(kPdg, HistTable)), mcParticle.pdgCode());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(McDir) + HIST(getHistName(kTruePtVsPt, HistTable)), mcParticle.pt(), photon.pt());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(McDir) + HIST(getHistName(kTrueEtaVsEta, HistTable)), mcParticle.eta(), photon.eta());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(McDir) + HIST(getHistName(kTruePhiVsPhi, HistTable)), mcParticle.phi(), photon.phi());
    if (mcParticle.has_fMcMother()) {
      auto mother = mcParticle.template fMcMother_as<T1>();
      mHistogramRegistry->fill(HIST(Prefix) + HIST(McDir) + HIST(getHistName(kPdgMother, HistTable)), mother.pdgCode());
    } else {
      mHistogramRegistry->fill(HIST(Prefix) + HIST(McDir) + HIST(getHistName(kPdgMother, HistTable)), 0);
    }
  }

  void initAnalysis(std::map<PhotonHist, std::vector<o2::framework::AxisSpec>> const& specs)
  {
    std::string analysisDir = std::string(Prefix) + std::string(AnalysisDir);
    mHistogramRegistry->add(analysisDir + getHistNameV2(kPt, HistTable), getHistDesc(kPt, HistTable), getHistType(kPt, HistTable), {specs.at(kPt)});
    mHistogramRegistry->add(analysisDir + getHistNameV2(kEta, HistTable), getHistDesc(kEta, HistTable), getHistType(kEta, HistTable), {specs.at(kEta)});
    mHistogramRegistry->add(analysisDir + getHistNameV2(kPhi, HistTable), getHistDesc(kPhi, HistTable), getHistType(kPhi, HistTable), {specs.at(kPhi)});
  }

  void initQa(std::map<PhotonHist, std::vector<o2::framework::AxisSpec>> const& specs)
  {
    std::string qaDir = std::string(Prefix) + std::string(QaDir);
    mHistogramRegistry->add(qaDir + getHistNameV2(kCosPa, HistTable), getHistDesc(kCosPa, HistTable), getHistType(kCosPa, HistTable), {specs.at(kCosPa)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kPa, HistTable), getHistDesc(kPa, HistTable), getHistType(kPa, HistTable), {specs.at(kPa)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kDcaToPvXY, HistTable), getHistDesc(kDcaToPvXY, HistTable), getHistType(kDcaToPvXY, HistTable), {specs.at(kDcaToPvXY)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kDcaToPvZ, HistTable), getHistDesc(kDcaToPvZ, HistTable), getHistType(kDcaToPvZ, HistTable), {specs.at(kDcaToPvZ)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kChi2Ndf, HistTable), getHistDesc(kChi2Ndf, HistTable), getHistType(kChi2Ndf, HistTable), {specs.at(kChi2Ndf)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kV0Radius, HistTable), getHistDesc(kV0Radius, HistTable), getHistType(kV0Radius, HistTable), {specs.at(kV0Radius)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kDecayVtxX, HistTable), getHistDesc(kDecayVtxX, HistTable), getHistType(kDecayVtxX, HistTable), {specs.at(kDecayVtxX)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kDecayVtxY, HistTable), getHistDesc(kDecayVtxY, HistTable), getHistType(kDecayVtxY, HistTable), {specs.at(kDecayVtxY)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kDecayVtxZ, HistTable), getHistDesc(kDecayVtxZ, HistTable), getHistType(kDecayVtxZ, HistTable), {specs.at(kDecayVtxZ)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kDecayVtx, HistTable), getHistDesc(kDecayVtx, HistTable), getHistType(kDecayVtx, HistTable), {specs.at(kDecayVtx)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kPosDauTpcNSigmaEl, HistTable), getHistDesc(kPosDauTpcNSigmaEl, HistTable), getHistType(kPosDauTpcNSigmaEl, HistTable), {specs.at(kPosDauTpcNSigmaEl)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kNegDauTpcNSigmaEl, HistTable), getHistDesc(kNegDauTpcNSigmaEl, HistTable), getHistType(kNegDauTpcNSigmaEl, HistTable), {specs.at(kNegDauTpcNSigmaEl)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kPosDauPt, HistTable), getHistDesc(kPosDauPt, HistTable), getHistType(kPosDauPt, HistTable), {specs.at(kPosDauPt)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kNegDauPt, HistTable), getHistDesc(kNegDauPt, HistTable), getHistType(kNegDauPt, HistTable), {specs.at(kNegDauPt)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kAlpha, HistTable), getHistDesc(kAlpha, HistTable), getHistType(kAlpha, HistTable), {specs.at(kAlpha)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kQtArm, HistTable), getHistDesc(kQtArm, HistTable), getHistType(kQtArm, HistTable), {specs.at(kQtArm)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kPca, HistTable), getHistDesc(kPca, HistTable), getHistType(kPca, HistTable), {specs.at(kPca)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kPosDauTpcCrossedRows, HistTable), getHistDesc(kPosDauTpcCrossedRows, HistTable), getHistType(kPosDauTpcCrossedRows, HistTable), {specs.at(kPosDauTpcCrossedRows)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kNegDauTpcCrossedRows, HistTable), getHistDesc(kNegDauTpcCrossedRows, HistTable), getHistType(kNegDauTpcCrossedRows, HistTable), {specs.at(kNegDauTpcCrossedRows)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kPosDauTpcNCls, HistTable), getHistDesc(kPosDauTpcNCls, HistTable), getHistType(kPosDauTpcNCls, HistTable), {specs.at(kPosDauTpcNCls)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kNegDauTpcNCls, HistTable), getHistDesc(kNegDauTpcNCls, HistTable), getHistType(kNegDauTpcNCls, HistTable), {specs.at(kNegDauTpcNCls)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kPosDauTpcChi2NCl, HistTable), getHistDesc(kPosDauTpcChi2NCl, HistTable), getHistType(kPosDauTpcChi2NCl, HistTable), {specs.at(kPosDauTpcChi2NCl)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kNegDauTpcChi2NCl, HistTable), getHistDesc(kNegDauTpcChi2NCl, HistTable), getHistType(kNegDauTpcChi2NCl, HistTable), {specs.at(kNegDauTpcChi2NCl)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kPosDauItsNCls, HistTable), getHistDesc(kPosDauItsNCls, HistTable), getHistType(kPosDauItsNCls, HistTable), {specs.at(kPosDauItsNCls)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kNegDauItsNCls, HistTable), getHistDesc(kNegDauItsNCls, HistTable), getHistType(kNegDauItsNCls, HistTable), {specs.at(kNegDauItsNCls)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kPosDauItsLayerHits, HistTable), getHistDesc(kPosDauItsLayerHits, HistTable), getHistType(kPosDauItsLayerHits, HistTable), {specs.at(kPosDauItsLayerHits)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kNegDauItsLayerHits, HistTable), getHistDesc(kNegDauItsLayerHits, HistTable), getHistType(kNegDauItsLayerHits, HistTable), {specs.at(kNegDauItsLayerHits)});

    if (mPlot2d) {
      mHistogramRegistry->add(qaDir + getHistNameV2(kPtVsEta, HistTable), getHistDesc(kPtVsEta, HistTable), getHistType(kPtVsEta, HistTable), {specs.at(kPtVsEta)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kPtVsPhi, HistTable), getHistDesc(kPtVsPhi, HistTable), getHistType(kPtVsPhi, HistTable), {specs.at(kPtVsPhi)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kPhiVsEta, HistTable), getHistDesc(kPhiVsEta, HistTable), getHistType(kPhiVsEta, HistTable), {specs.at(kPhiVsEta)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kPtVsCosPa, HistTable), getHistDesc(kPtVsCosPa, HistTable), getHistType(kPtVsCosPa, HistTable), {specs.at(kPtVsCosPa)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kPosDauVsNegDauTpcNSigmaEl, HistTable), getHistDesc(kPosDauVsNegDauTpcNSigmaEl, HistTable), getHistType(kPosDauVsNegDauTpcNSigmaEl, HistTable), {specs.at(kPosDauVsNegDauTpcNSigmaEl)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kPosDauTpcSignalVsP, HistTable), getHistDesc(kPosDauTpcSignalVsP, HistTable), getHistType(kPosDauTpcSignalVsP, HistTable), {specs.at(kPosDauTpcSignalVsP)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kNegDauTpcSignalVsP, HistTable), getHistDesc(kNegDauTpcSignalVsP, HistTable), getHistType(kNegDauTpcSignalVsP, HistTable), {specs.at(kNegDauTpcSignalVsP)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kArmenteros, HistTable), getHistDesc(kArmenteros, HistTable), getHistType(kArmenteros, HistTable), {specs.at(kArmenteros)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kV0RadiusVsDecayVtxZ, HistTable), getHistDesc(kV0RadiusVsDecayVtxZ, HistTable), getHistType(kV0RadiusVsDecayVtxZ, HistTable), {specs.at(kV0RadiusVsDecayVtxZ)});
    }
  }

  template <typename T>
  void fillAnalysis(T const& photon)
  {
    mHistogramRegistry->fill(HIST(Prefix) + HIST(AnalysisDir) + HIST(getHistName(kPt, HistTable)), photon.pt());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(AnalysisDir) + HIST(getHistName(kEta, HistTable)), photon.eta());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(AnalysisDir) + HIST(getHistName(kPhi, HistTable)), photon.phi());
  }

  template <typename T>
  void fillQa(T const& photon)
  {
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kCosPa, HistTable)), photon.cosPa());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kPa, HistTable)), photon.pa());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kDcaToPvXY, HistTable)), photon.dcaToPvXY());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kDcaToPvZ, HistTable)), photon.dcaToPvZ());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kChi2Ndf, HistTable)), photon.chi2Ndf());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kV0Radius, HistTable)), photon.v0Radius());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kDecayVtxX, HistTable)), photon.decayVtxX());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kDecayVtxY, HistTable)), photon.decayVtxY());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kDecayVtxZ, HistTable)), photon.decayVtxZ());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kDecayVtx, HistTable)), photon.decayVtx());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kPosDauTpcNSigmaEl, HistTable)), photon.posDauTpcNSigmaEl());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kNegDauTpcNSigmaEl, HistTable)), photon.negDauTpcNSigmaEl());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kPosDauPt, HistTable)), photon.posDauPt());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kNegDauPt, HistTable)), photon.negDauPt());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kAlpha, HistTable)), photon.alpha());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kQtArm, HistTable)), photon.qtArm());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kPca, HistTable)), photon.pca());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kPosDauTpcCrossedRows, HistTable)), photon.posDauTpcCrossedRows());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kNegDauTpcCrossedRows, HistTable)), photon.negDauTpcCrossedRows());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kPosDauTpcNCls, HistTable)), photon.posDauTpcNCls());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kNegDauTpcNCls, HistTable)), photon.negDauTpcNCls());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kPosDauTpcChi2NCl, HistTable)), photon.posDauTpcChi2NCl());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kNegDauTpcChi2NCl, HistTable)), photon.negDauTpcChi2NCl());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kPosDauItsNCls, HistTable)), photon.posDauItsNCls());
    mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kNegDauItsNCls, HistTable)), photon.negDauItsNCls());
    for (int layer = 0; layer < NItsLayers; layer++) {
      if ((photon.posDauItsClusterMap() & (1U << static_cast<unsigned>(layer))) != 0U) {
        mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kPosDauItsLayerHits, HistTable)), layer);
      }
      if ((photon.negDauItsClusterMap() & (1U << static_cast<unsigned>(layer))) != 0U) {
        mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kNegDauItsLayerHits, HistTable)), layer);
      }
    }

    if (mPlot2d) {
      mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kPtVsEta, HistTable)), photon.pt(), photon.eta());
      mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kPtVsPhi, HistTable)), photon.pt(), photon.phi());
      mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kPhiVsEta, HistTable)), photon.phi(), photon.eta());
      mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kPtVsCosPa, HistTable)), photon.pt(), photon.cosPa());
      mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kPosDauVsNegDauTpcNSigmaEl, HistTable)), photon.posDauTpcNSigmaEl(), photon.negDauTpcNSigmaEl());
      mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kPosDauTpcSignalVsP, HistTable)), photon.posDauTpcInnerParam(), photon.posDauTpcSignal());
      mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kNegDauTpcSignalVsP, HistTable)), photon.negDauTpcInnerParam(), photon.negDauTpcSignal());
      mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kArmenteros, HistTable)), photon.alpha(), photon.qtArm());
      mHistogramRegistry->fill(HIST(Prefix) + HIST(QaDir) + HIST(getHistName(kV0RadiusVsDecayVtxZ, HistTable)), photon.decayVtxZ(), photon.v0Radius());
    }
  }

  static constexpr int NItsLayers = 7;
  o2::framework::HistogramRegistry* mHistogramRegistry = nullptr;
  bool mPlot2d = false;
};
} // namespace o2::analysis::femto::photonhistmanager
#endif // PWGCF_FEMTO_CORE_PHOTONHISTMANAGER_H_
