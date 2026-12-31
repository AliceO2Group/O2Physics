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

/// \file twoPhotonResonanceHistManager.h
/// \brief histogram manager for resonances built from two photons (pi0, eta, ...)
/// \author Anton Riedel, TU München, anton.riedel@tum.de

#ifndef PWGCF_FEMTO_CORE_TWOPHOTONRESONANCEHISTMANAGER_H_
#define PWGCF_FEMTO_CORE_TWOPHOTONRESONANCEHISTMANAGER_H_

#include "PWGCF/Femto/Core/histManager.h"
#include "PWGCF/Femto/Core/modes.h"
#include "PWGCF/Femto/Core/photonHistManager.h"

#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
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

namespace o2::analysis::femto::twophotonresonancehistmanager
{
enum TwoPhotonResonanceHist {
  // analysis
  kPt,
  kEta,
  kPhi,
  kMass,
  kPtVsMass,
  // 2d qa
  kPtVsEta,
  kPtVsPhi,
  kPhiVsEta,
  // mc
  kOrigin,
  kPdg,
  kTruePtVsPt,
  kTrueEtaVsEta,
  kTruePhiVsPhi,
  kMassTrue,
  kPdgMother,
  kTwoPhotonResonanceHistLast
};

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define TWOPHOTONRESONANCE_DEFAULT_BINNING(defaultMassMin, defaultMassMax)                           \
  o2::framework::ConfigurableAxis pt{"pt", {{600, 0, 6}}, "Pt"};                                     \
  o2::framework::ConfigurableAxis eta{"eta", {{300, -1.5, 1.5}}, "Eta"};                             \
  o2::framework::ConfigurableAxis phi{"phi", {{720, 0, 1.f * o2::constants::math::TwoPI}}, "Phi"};   \
  o2::framework::ConfigurableAxis mass{"mass", {{200, (defaultMassMin), (defaultMassMax)}}, "Mass"}; \
  o2::framework::ConfigurableAxis pdgCodes{"pdgCodes", {{8001, -4000.5, 4000.5}}, "MC ONLY: PDG code of the common mother of the photons"};

struct ConfPi0Binning : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("Pi0Binning");
  TWOPHOTONRESONANCE_DEFAULT_BINNING(0.f, 0.3f)
};

struct ConfEtaBinning : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("EtaBinning");
  TWOPHOTONRESONANCE_DEFAULT_BINNING(0.2f, 0.9f)
};
#undef TWOPHOTONRESONANCE_DEFAULT_BINNING

constexpr std::array<histmanager::HistInfo<TwoPhotonResonanceHist>, kTwoPhotonResonanceHistLast> HistTable = {
  {{kPt, o2::framework::HistType::kTH1F, "hPt", "Transverse Momentum; p_{T} (GeV/#it{c}); Entries"},
   {kEta, o2::framework::HistType::kTH1F, "hEta", "Pseudorapdity; #eta; Entries"},
   {kPhi, o2::framework::HistType::kTH1F, "hPhi", "Azimuthal angle; #varphi; Entries"},
   {kMass, o2::framework::HistType::kTH1F, "hMass", "Invariant mass; m_{#gamma#gamma} (GeV/#it{c}^{2}); Entries"},
   {kPtVsMass, o2::framework::HistType::kTH2F, "hPtVsMass", "p_{T} vs invariant mass; p_{T} (GeV/#it{c}); m_{#gamma#gamma} (GeV/#it{c}^{2})"},
   {kPtVsEta, o2::framework::HistType::kTH2F, "hPtVsEta", "p_{T} vs #eta; p_{T} (GeV/#it{c}) ; #eta"},
   {kPtVsPhi, o2::framework::HistType::kTH2F, "hPtVsPhi", "p_{T} vs #varphi;p_{T} (GeV/#it{c});#varphi"},
   {kPhiVsEta, o2::framework::HistType::kTH2F, "hPhiVsEta", "#varphi vs #eta; #varphi ; #eta"},
   {kOrigin, o2::framework::HistType::kTH1F, "hOrigin", "Status Codes (=Origin); Status Code; Entries"},
   {kPdg, o2::framework::HistType::kTH1F, "hPdg", "PDG Codes of the common mother of the photons (0: none); PDG Code; Entries"},
   {kTruePtVsPt, o2::framework::HistType::kTH2F, "hTruePtVsPt", "True transverse momentum vs transverse momentum; p_{T,True} (GeV/#it{c}); p_{T} (GeV/#it{c})"},
   {kTrueEtaVsEta, o2::framework::HistType::kTH2F, "hTrueEtaVsEta", "True pseudorapidity vs pseudorapidity; #eta_{True}; #eta"},
   {kTruePhiVsPhi, o2::framework::HistType::kTH2F, "hTruePhiVsPhi", "True azimuthal angle vs azimuthal angle; #varphi_{True}; #varphi"},
   {kMassTrue, o2::framework::HistType::kTH1F, "hMassTrue", "Invariant mass of true candidates; m_{#gamma#gamma} (GeV/#it{c}^{2}); Entries"},
   {kPdgMother, o2::framework::HistType::kTH1F, "hPdgMother", "PDG Codes of the mother of true candidates (0: none); PDG Code; Entries"}},
};

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define TWOPHOTONRESONANCE_HIST_ANALYSIS_MAP(conf) \
  {kPt, {(conf).pt}},                              \
    {kEta, {(conf).eta}},                          \
    {kPhi, {(conf).phi}},                          \
    {kMass, {(conf).mass}},                        \
    {kPtVsMass, {(conf).pt, (conf).mass}},

// the mc histograms are only booked in mc processing (mode with kMc), so they are always part of the spec maps
// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define TWOPHOTONRESONANCE_HIST_MC_MAP(conf)   \
  {kPdg, {(conf).pdgCodes}},                   \
    {kTruePtVsPt, {(conf).pt, (conf).pt}},     \
    {kTrueEtaVsEta, {(conf).eta, (conf).eta}}, \
    {kTruePhiVsPhi, {(conf).phi, (conf).phi}}, \
    {kMassTrue, {(conf).mass}},                \
    {kPdgMother, {(conf).pdgCodes}},

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define TWOPHOTONRESONANCE_HIST_QA_MAP(conf) \
  {kPtVsEta, {(conf).pt, (conf).eta}},       \
    {kPtVsPhi, {(conf).pt, (conf).phi}},     \
    {kPhiVsEta, {(conf).phi, (conf).eta}},   \
    {kPtVsMass, {(conf).pt, (conf).mass}},

template <typename T>
std::map<TwoPhotonResonanceHist, std::vector<o2::framework::AxisSpec>> makeTwoPhotonResonanceHistSpecMap(const T& confBinningAnalysis)
{
  return std::map<TwoPhotonResonanceHist, std::vector<o2::framework::AxisSpec>>{
    TWOPHOTONRESONANCE_HIST_ANALYSIS_MAP(confBinningAnalysis)
      TWOPHOTONRESONANCE_HIST_MC_MAP(confBinningAnalysis)};
}

template <typename T>
auto makeTwoPhotonResonanceQaHistSpecMap(const T& confBinningAnalysis)
{
  return std::map<TwoPhotonResonanceHist, std::vector<o2::framework::AxisSpec>>{
    TWOPHOTONRESONANCE_HIST_ANALYSIS_MAP(confBinningAnalysis)
      TWOPHOTONRESONANCE_HIST_QA_MAP(confBinningAnalysis)
        TWOPHOTONRESONANCE_HIST_MC_MAP(confBinningAnalysis)};
}

#undef TWOPHOTONRESONANCE_HIST_ANALYSIS_MAP
#undef TWOPHOTONRESONANCE_HIST_QA_MAP
#undef TWOPHOTONRESONANCE_HIST_MC_MAP

// used only by the standalone QA task
inline constexpr char PrefixPi0[] = "Pi0/";
inline constexpr char PrefixEta[] = "Eta/";
// same-event sibling, used only by a pair builder's same-event resonance manager
inline constexpr char PrefixPi0Se[] = "Pi0/SE/";
inline constexpr char PrefixEtaSe[] = "Eta/SE/";
// mixed-event sibling, used only by a pair builder's mixed-event resonance manager
inline constexpr char PrefixPi0Me[] = "Pi0/ME/";
inline constexpr char PrefixEtaMe[] = "Eta/ME/";

constexpr std::string_view AnalysisDir = "Analysis/";
constexpr std::string_view QaDir = "QA/";
constexpr std::string_view McDir = "MC/";

/// \class TwoPhotonResonanceHistManager
/// \brief Histogram manager for resonances built from two PCM photons.
///        In mc processing the resonance has to be joined with its label table (FPi0Labels/FEtaLabels), which points to
///        the common mother of the photons in FMcParticles, and the photons with FPhotonLabels.
///        Both daughters share the same PhotonHistManager-based sub-manager treatment: there is no
///        pos/neg distinction, nor a PDG-dependent daughter lookup the way TwoTrackResonanceHistManager
///        needs (photon daughters are always massless, regardless of the mother species).
template <auto& resoPrefix,
          auto& dau1Prefix,
          auto& dau2Prefix,
          modes::TwoPhotonResonance reso>
class TwoPhotonResonanceHistManager
{
 public:
  TwoPhotonResonanceHistManager() = default;
  ~TwoPhotonResonanceHistManager() = default;

  template <modes::Mode mode, typename T1>
  void init(o2::framework::HistogramRegistry* registry,
            std::map<TwoPhotonResonanceHist, std::vector<o2::framework::AxisSpec>> const& ResoSpecs,
            std::map<photonhistmanager::PhotonHist, std::vector<o2::framework::AxisSpec>> const& DauSpecs,
            T1 const& ConfDauQaBinning)
  {
    mHistogramRegistry = registry;
    mDau1Manager.template init<mode>(registry, DauSpecs, ConfDauQaBinning);
    mDau2Manager.template init<mode>(registry, DauSpecs, ConfDauQaBinning);
    if constexpr (modes::isFlagSet(mode, modes::Mode::kReco)) {
      initAnalysis(ResoSpecs);
    }
    if constexpr (modes::isFlagSet(mode, modes::Mode::kQa)) {
      initQa(ResoSpecs);
    }
    if constexpr (modes::isFlagSet(mode, modes::Mode::kMc)) {
      initMc(ResoSpecs);
    }
  }

  template <modes::Mode mode, typename T1, typename T2>
  void fill(T1 const& resonance, T2 const& photons)
  {
    auto dau1 = photons.rawIteratorAt(resonance.dau1Id() - photons.offset());
    mDau1Manager.template fill<mode>(dau1);
    auto dau2 = photons.rawIteratorAt(resonance.dau2Id() - photons.offset());
    mDau2Manager.template fill<mode>(dau2);
    if constexpr (modes::isFlagSet(mode, modes::Mode::kReco)) {
      fillAnalysis(resonance);
    }
    if constexpr (modes::isFlagSet(mode, modes::Mode::kQa)) {
      fillQa(resonance);
    }
  }

  /// photons: joined with FPhotonLabels
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4>
  void fill(T1 const& resonance, T2 const& photons, T3 const& col, T4 const& mcParticles)
  {
    auto dau1 = photons.rawIteratorAt(resonance.dau1Id() - photons.offset());
    mDau1Manager.template fill<mode>(dau1, col, mcParticles);
    auto dau2 = photons.rawIteratorAt(resonance.dau2Id() - photons.offset());
    mDau2Manager.template fill<mode>(dau2, col, mcParticles);
    if constexpr (modes::isFlagSet(mode, modes::Mode::kReco)) {
      fillAnalysis(resonance);
    }
    if constexpr (modes::isFlagSet(mode, modes::Mode::kQa)) {
      fillQa(resonance);
    }
    if constexpr (modes::isFlagSet(mode, modes::Mode::kMc)) {
      fillMc<T4>(resonance, dau1, dau2, col);
    }
  }

 private:
  static constexpr int pdgCode()
  {
    if constexpr (modes::isEqual(reso, modes::TwoPhotonResonance::kEta)) {
      return o2::constants::physics::Pdg::kEta;
    }
    return PDG_t::kPi0;
  }

  void initMc(std::map<TwoPhotonResonanceHist, std::vector<o2::framework::AxisSpec>> const& ResoSpecs)
  {
    std::string mcDir = std::string(resoPrefix) + std::string(McDir);
    for (auto const& hist : {kPdg, kTruePtVsPt, kTrueEtaVsEta, kTruePhiVsPhi, kMassTrue, kPdgMother}) {
      mHistogramRegistry->add(mcDir + getHistNameV2(hist, HistTable), getHistDesc(hist, HistTable), getHistType(hist, HistTable), {ResoSpecs.at(hist)});
    }
    const o2::framework::AxisSpec axisOrigin = {static_cast<int>(modes::McOrigin::kMcOriginLast), -0.5, static_cast<double>(modes::McOrigin::kMcOriginLast) - 0.5};
    mHistogramRegistry->add(mcDir + getHistNameV2(kOrigin, HistTable), getHistDesc(kOrigin, HistTable), getHistType(kOrigin, HistTable), {axisOrigin});
    auto* axis = mHistogramRegistry->get<TH1>(HIST(resoPrefix) + HIST(McDir) + HIST(histmanager::getHistName(kOrigin, HistTable)))->GetXaxis();
    for (auto const& origin : {modes::McOrigin::kNoMcParticle, modes::McOrigin::kFromWrongCollision, modes::McOrigin::kPhysicalPrimary,
                               modes::McOrigin::kFromSecondaryDecay, modes::McOrigin::kFromMaterial, modes::McOrigin::kMissidentified,
                               modes::McOrigin::kPrompt, modes::McOrigin::kNonPrompt}) {
      axis->SetBinLabel(1 + static_cast<int>(origin), modes::mcOriginToString(origin));
    }
  }

  /// classification: a photon without mc particle (no common mother of its legs) -> no mc particle; photons from a
  /// wrong collision -> wrong collision; photons without common mother (label -1) or a common mother of another
  /// species -> misidentified; otherwise the origin of the true resonance (the mother the label points to)
  template <typename T1, typename T2, typename T3, typename T4, typename T5>
  void fillMc(T2 const& resonance, T3 const& dau1, T4 const& dau2, T5 const& col)
  {
    if (!dau1.has_fMcParticle() || !dau2.has_fMcParticle()) {
      mHistogramRegistry->fill(HIST(resoPrefix) + HIST(McDir) + HIST(getHistName(kPdg, HistTable)), 0);
      mHistogramRegistry->fill(HIST(resoPrefix) + HIST(McDir) + HIST(getHistName(kOrigin, HistTable)), static_cast<float>(modes::McOrigin::kNoMcParticle));
      return;
    }
    auto mcPhoton1 = dau1.template fMcParticle_as<T1>();
    auto mcPhoton2 = dau2.template fMcParticle_as<T1>();
    if (mcPhoton1.fMcColId() != col.fMcColId() || mcPhoton2.fMcColId() != col.fMcColId()) {
      mHistogramRegistry->fill(HIST(resoPrefix) + HIST(McDir) + HIST(getHistName(kPdg, HistTable)), 0);
      mHistogramRegistry->fill(HIST(resoPrefix) + HIST(McDir) + HIST(getHistName(kOrigin, HistTable)), static_cast<float>(modes::McOrigin::kFromWrongCollision));
      return;
    }
    if (!resonance.has_fMcParticle()) {
      mHistogramRegistry->fill(HIST(resoPrefix) + HIST(McDir) + HIST(getHistName(kPdg, HistTable)), 0);
      mHistogramRegistry->fill(HIST(resoPrefix) + HIST(McDir) + HIST(getHistName(kOrigin, HistTable)), static_cast<float>(modes::McOrigin::kMissidentified));
      return;
    }
    // the label of the resonance is the common mother of its daughters
    auto truth = resonance.template fMcParticle_as<T1>();
    mHistogramRegistry->fill(HIST(resoPrefix) + HIST(McDir) + HIST(getHistName(kPdg, HistTable)), truth.pdgCode());
    if (truth.pdgCode() != pdgCode()) {
      mHistogramRegistry->fill(HIST(resoPrefix) + HIST(McDir) + HIST(getHistName(kOrigin, HistTable)), static_cast<float>(modes::McOrigin::kMissidentified));
      return;
    }
    mHistogramRegistry->fill(HIST(resoPrefix) + HIST(McDir) + HIST(getHistName(kOrigin, HistTable)), truth.origin());
    mHistogramRegistry->fill(HIST(resoPrefix) + HIST(McDir) + HIST(getHistName(kTruePtVsPt, HistTable)), truth.pt(), resonance.pt());
    mHistogramRegistry->fill(HIST(resoPrefix) + HIST(McDir) + HIST(getHistName(kTrueEtaVsEta, HistTable)), truth.eta(), resonance.eta());
    mHistogramRegistry->fill(HIST(resoPrefix) + HIST(McDir) + HIST(getHistName(kTruePhiVsPhi, HistTable)), truth.phi(), resonance.phi());
    mHistogramRegistry->fill(HIST(resoPrefix) + HIST(McDir) + HIST(getHistName(kMassTrue, HistTable)), resonance.mass());
    // the mother of the resonance is stored with ancestryDepth >= 2
    mHistogramRegistry->fill(HIST(resoPrefix) + HIST(McDir) + HIST(getHistName(kPdgMother, HistTable)), truth.has_fMcMother() ? truth.template fMcMother_as<T1>().pdgCode() : 0);
  }

  void initAnalysis(std::map<TwoPhotonResonanceHist, std::vector<o2::framework::AxisSpec>> const& ResoSpecs)
  {
    std::string analysisDir = std::string(resoPrefix) + std::string(AnalysisDir);
    mHistogramRegistry->add(analysisDir + getHistNameV2(kPt, HistTable), getHistDesc(kPt, HistTable), getHistType(kPt, HistTable), {ResoSpecs.at(kPt)});
    mHistogramRegistry->add(analysisDir + getHistNameV2(kEta, HistTable), getHistDesc(kEta, HistTable), getHistType(kEta, HistTable), {ResoSpecs.at(kEta)});
    mHistogramRegistry->add(analysisDir + getHistNameV2(kPhi, HistTable), getHistDesc(kPhi, HistTable), getHistType(kPhi, HistTable), {ResoSpecs.at(kPhi)});
    mHistogramRegistry->add(analysisDir + getHistNameV2(kMass, HistTable), getHistDesc(kMass, HistTable), getHistType(kMass, HistTable), {ResoSpecs.at(kMass)});
    mHistogramRegistry->add(analysisDir + getHistNameV2(kPtVsMass, HistTable), getHistDesc(kPtVsMass, HistTable), getHistType(kPtVsMass, HistTable), {ResoSpecs.at(kPtVsMass)});
  }

  void initQa(std::map<TwoPhotonResonanceHist, std::vector<o2::framework::AxisSpec>> const& ResoSpecs)
  {
    std::string qaDir = std::string(resoPrefix) + std::string(QaDir);
    mHistogramRegistry->add(qaDir + getHistNameV2(kPtVsEta, HistTable), getHistDesc(kPtVsEta, HistTable), getHistType(kPtVsEta, HistTable), {ResoSpecs.at(kPtVsEta)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kPtVsPhi, HistTable), getHistDesc(kPtVsPhi, HistTable), getHistType(kPtVsPhi, HistTable), {ResoSpecs.at(kPtVsPhi)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kPhiVsEta, HistTable), getHistDesc(kPhiVsEta, HistTable), getHistType(kPhiVsEta, HistTable), {ResoSpecs.at(kPhiVsEta)});
  }

  template <typename T>
  void fillAnalysis(T const& resonance)
  {
    mHistogramRegistry->fill(HIST(resoPrefix) + HIST(AnalysisDir) + HIST(getHistName(kPt, HistTable)), resonance.pt());
    mHistogramRegistry->fill(HIST(resoPrefix) + HIST(AnalysisDir) + HIST(getHistName(kEta, HistTable)), resonance.eta());
    mHistogramRegistry->fill(HIST(resoPrefix) + HIST(AnalysisDir) + HIST(getHistName(kPhi, HistTable)), resonance.phi());
    mHistogramRegistry->fill(HIST(resoPrefix) + HIST(AnalysisDir) + HIST(getHistName(kMass, HistTable)), resonance.mass());
    mHistogramRegistry->fill(HIST(resoPrefix) + HIST(AnalysisDir) + HIST(getHistName(kPtVsMass, HistTable)), resonance.pt(), resonance.mass());
  }

  template <typename T>
  void fillQa(T const& resonance)
  {
    mHistogramRegistry->fill(HIST(resoPrefix) + HIST(QaDir) + HIST(getHistName(kPtVsEta, HistTable)), resonance.pt(), resonance.eta());
    mHistogramRegistry->fill(HIST(resoPrefix) + HIST(QaDir) + HIST(getHistName(kPtVsPhi, HistTable)), resonance.pt(), resonance.phi());
    mHistogramRegistry->fill(HIST(resoPrefix) + HIST(QaDir) + HIST(getHistName(kPhiVsEta, HistTable)), resonance.phi(), resonance.eta());
  }

  o2::framework::HistogramRegistry* mHistogramRegistry = nullptr;
  photonhistmanager::PhotonHistManager<dau1Prefix> mDau1Manager;
  photonhistmanager::PhotonHistManager<dau2Prefix> mDau2Manager;
};
} // namespace o2::analysis::femto::twophotonresonancehistmanager
#endif // PWGCF_FEMTO_CORE_TWOPHOTONRESONANCEHISTMANAGER_H_
