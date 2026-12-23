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

/// \file twoTrackResonanceHistManager.h
/// \brief histogram manager for two track resonances
/// \author Anton Riedel, TU München, anton.riedel@cern.ch

#ifndef PWGCF_FEMTO_CORE_TWOTRACKRESONANCEHISTMANAGER_H_
#define PWGCF_FEMTO_CORE_TWOTRACKRESONANCEHISTMANAGER_H_

#include "PWGCF/Femto/Core/histManager.h"
#include "PWGCF/Femto/Core/modes.h"
#include "PWGCF/Femto/Core/trackHistManager.h"

#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/Logger.h>

#include <TH1.h>
#include <TPDGCode.h>

#include <array>
#include <map>
#include <string>
#include <string_view>
#include <vector>

namespace o2::analysis::femto::twotrackresonancehistmanager
{
// enum for track histograms
enum TwoTrackResonanceHist {
  // analysis
  kPt,
  kEta,
  kPhi,
  kMass,
  kPtVsMass,
  kSign,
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
  kTwoTrackResonanceHistLast
};

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define TWOTRACKRESONANCE_DEFAULT_BINNING(defaultMassMin, defaultMassMax)                            \
  o2::framework::ConfigurableAxis pt{"pt", {{600, 0, 6}}, "Pt"};                                     \
  o2::framework::ConfigurableAxis eta{"eta", {{300, -1.5, 1.5}}, "Eta"};                             \
  o2::framework::ConfigurableAxis phi{"phi", {{720, 0, 1.f * o2::constants::math::TwoPI}}, "Phi"};   \
  o2::framework::ConfigurableAxis mass{"mass", {{200, (defaultMassMin), (defaultMassMax)}}, "Mass"}; \
  o2::framework::ConfigurableAxis sign{"sign", {{3, -1.5, 1.5}}, "Sign"};                            \
  o2::framework::ConfigurableAxis pdgCodes{"pdgCodes", {{8001, -4000.5, 4000.5}}, "MC ONLY: PDG code of the common mother of the daughters"};

struct ConfPhiBinning : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("PhiBinning");
  TWOTRACKRESONANCE_DEFAULT_BINNING(0.8f, 1.2f)
};

struct ConfRho0Binning : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("Rho0Binning");
  TWOTRACKRESONANCE_DEFAULT_BINNING(0.5f, 1.f)
};

struct ConfKstar0Binning : o2::framework::ConfigurableGroup {
  std::string prefix = std::string("Kstar0Binning");
  TWOTRACKRESONANCE_DEFAULT_BINNING(0.6f, 1.f)
};
#undef TWOTRACKRESONANCE_DEFAULT_BINNING

constexpr std::array<histmanager::HistInfo<TwoTrackResonanceHist>, kTwoTrackResonanceHistLast> HistTable = {
  {{kPt, o2::framework::HistType::kTH1F, "hPt", "Transverse Momentum; p_{T} (GeV/#it{c}); Entries"},
   {kEta, o2::framework::HistType::kTH1F, "hEta", "Pseudorapdity; #eta; Entries"},
   {kPhi, o2::framework::HistType::kTH1F, "hPhi", "Azimuthal angle; #varphi; Entries"},
   {kMass, o2::framework::HistType::kTH1F, "hMass", "Invariant mass; m (GeV/#it{c}^{2}); Entries"},
   {kSign, o2::framework::HistType::kTH1F, "hSign", "Sign (-1 -> antiparticle, 0 -> self conjugate, +1 -> particle); sign; Entries"},
   {kPtVsEta, o2::framework::HistType::kTH2F, "hPtVsEta", "p_{T} vs #eta; p_{T} (GeV/#it{c}) ; #eta"},
   {kPtVsPhi, o2::framework::HistType::kTH2F, "hPtVsPhi", "p_{T} vs #varphi;p_{T} (GeV/#it{c});#varphi"},
   {kPhiVsEta, o2::framework::HistType::kTH2F, "hPhiVsEta", "#varphi vs #eta; #varphi ; #eta"},
   {kPtVsMass, o2::framework::HistType::kTH2F, "hPtVsMass", "p_{T} vs invariant mass; p_{T} (GeV/#it{c}); m (GeV/#it{c}^{2})"},
   {kOrigin, o2::framework::HistType::kTH1F, "hOrigin", "Status Codes (=Origin); Status Code; Entries"},
   {kPdg, o2::framework::HistType::kTH1F, "hPdg", "PDG Codes of the common mother of the daughters (0: none); PDG Code; Entries"},
   {kTruePtVsPt, o2::framework::HistType::kTH2F, "hTruePtVsPt", "True transverse momentum vs transverse momentum; p_{T,True} (GeV/#it{c}); p_{T} (GeV/#it{c})"},
   {kTrueEtaVsEta, o2::framework::HistType::kTH2F, "hTrueEtaVsEta", "True pseudorapidity vs pseudorapidity; #eta_{True}; #eta"},
   {kTruePhiVsPhi, o2::framework::HistType::kTH2F, "hTruePhiVsPhi", "True azimuthal angle vs azimuthal angle; #varphi_{True}; #varphi"},
   {kMassTrue, o2::framework::HistType::kTH1F, "hMassTrue", "Invariant mass of true candidates; m (GeV/#it{c}^{2}); Entries"},
   {kPdgMother, o2::framework::HistType::kTH1F, "hPdgMother", "PDG Codes of the mother of true candidates (0: none); PDG Code; Entries"}}};

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define TWOTRACKRESONANCE_HIST_ANALYSIS_MAP(conf) \
  {kPt, {(conf).pt}},                             \
    {kEta, {(conf).eta}},                         \
    {kPhi, {(conf).phi}},                         \
    {kMass, {(conf).mass}},                       \
    {kSign, {(conf).sign}},                       \
    {kPtVsMass, {(conf).pt, (conf).mass}},

// the mc histograms are only booked in mc processing (mode with kMc), so they are always part of the spec maps
// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define TWOTRACKRESONANCE_HIST_MC_MAP(conf)    \
  {kPdg, {(conf).pdgCodes}},                   \
    {kTruePtVsPt, {(conf).pt, (conf).pt}},     \
    {kTrueEtaVsEta, {(conf).eta, (conf).eta}}, \
    {kTruePhiVsPhi, {(conf).phi, (conf).phi}}, \
    {kMassTrue, {(conf).mass}},                \
    {kPdgMother, {(conf).pdgCodes}},

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define TWOTRACKRESONANCE_HIST_QA_MAP(conf) \
  {kPtVsEta, {(conf).pt, (conf).eta}},      \
    {kPtVsPhi, {(conf).pt, (conf).phi}},    \
    {kPhiVsEta, {(conf).phi, (conf).eta}},  \
    {kPtVsMass, {(conf).pt, (conf).mass}},

template <typename T>
std::map<TwoTrackResonanceHist, std::vector<o2::framework::AxisSpec>> makeTwoTrackResonanceHistSpecMap(const T& confBinningAnalysis)
{
  return std::map<TwoTrackResonanceHist, std::vector<o2::framework::AxisSpec>>{
    TWOTRACKRESONANCE_HIST_ANALYSIS_MAP(confBinningAnalysis)
      TWOTRACKRESONANCE_HIST_MC_MAP(confBinningAnalysis)};
};

template <typename T>
auto makeTwoTrackResonanceQaHistSpecMap(const T& confBinningAnalysis)
{
  return std::map<TwoTrackResonanceHist, std::vector<o2::framework::AxisSpec>>{
    TWOTRACKRESONANCE_HIST_ANALYSIS_MAP(confBinningAnalysis)
      TWOTRACKRESONANCE_HIST_QA_MAP(confBinningAnalysis)
        TWOTRACKRESONANCE_HIST_MC_MAP(confBinningAnalysis)};
};

#undef TWOTRACKRESONANCE_HIST_ANALYSIS_MAP
#undef TWOTRACKRESONANCE_HIST_QA_MAP
#undef TWOTRACKRESONANCE_HIST_MC_MAP

// used only by the standalone QA task
inline constexpr char PrefixRho[] = "Rho0/";
inline constexpr char PrefixPhi[] = "Phi/";
inline constexpr char PrefixKstar[] = "Kstar0/";
// same-event siblings, used only by a pair builder's same-event resonance manager
inline constexpr char PrefixRhoSe[] = "Rho0/SE/";
inline constexpr char PrefixPhiSe[] = "Phi/SE/";
inline constexpr char PrefixKstarSe[] = "Kstar0/SE/";
// mixed-event siblings, used only by a pair builder's mixed-event resonance manager
inline constexpr char PrefixRhoMe[] = "Rho0/ME/";
inline constexpr char PrefixPhiMe[] = "Phi/ME/";
inline constexpr char PrefixKstarMe[] = "Kstar0/ME/";

constexpr std::string_view AnalysisDir = "Analysis/";
constexpr std::string_view QaDir = "QA/";
constexpr std::string_view McDir = "MC/";

template <auto& resoPrefix,
          auto& posDauPrefix,
          auto& negDauPrefix,
          modes::TwoTrackResonance reso>
class TwoTrackResonanceHistManager
{
 public:
  TwoTrackResonanceHistManager() = default;
  ~TwoTrackResonanceHistManager() = default;

  // init analysis and mc
  template <modes::Mode mode, typename T>
  void init(o2::framework::HistogramRegistry* registry,
            std::map<TwoTrackResonanceHist, std::vector<o2::framework::AxisSpec>> const& ResoSpecs,
            T const& ConfResoSelection,
            std::map<trackhistmanager::TrackHist, std::vector<o2::framework::AxisSpec>> const& PosDauSpecs,
            std::map<trackhistmanager::TrackHist, std::vector<o2::framework::AxisSpec>> const& NegDauSpecs)
  {
    mHistogramRegistry = registry;
    mPdgCode = std::abs(ConfResoSelection.pdgCodeAbs.value);

    int posDauPdgCodeAbs = 0;
    int negDauPdgCodeAbs = 0;
    const int absCharge = 1;
    const int signPlus = 1;
    const int signMinus = -1;

    if (mPdgCode == PDG_t::kRho770_0) {
      posDauPdgCodeAbs = std::abs(PDG_t::kPiPlus);
      negDauPdgCodeAbs = std::abs(PDG_t::kPiMinus);
    } else if (mPdgCode == o2::constants::physics::Pdg::kPhi) {
      posDauPdgCodeAbs = std::abs(PDG_t::kKPlus);
      negDauPdgCodeAbs = std::abs(PDG_t::kKMinus);
    } else if (mPdgCode == o2::constants::physics::Pdg::kK0Star892) {
      if (ConfResoSelection.sign.value > 0) {
        posDauPdgCodeAbs = std::abs(PDG_t::kKPlus);
        negDauPdgCodeAbs = std::abs(PDG_t::kPiMinus);
      } else {
        mPdgCode = -1 * mPdgCode;
        posDauPdgCodeAbs = std::abs(PDG_t::kPiPlus);
        negDauPdgCodeAbs = std::abs(PDG_t::kKMinus);
      }
    } else {
      LOG(fatal) << "PDG code for Resonance has to be either Phi, Rho or K*0";
    }

    mPosDauManager.template init<mode>(registry, PosDauSpecs, absCharge, signPlus, posDauPdgCodeAbs);
    mNegDauManager.template init<mode>(registry, NegDauSpecs, absCharge, signMinus, negDauPdgCodeAbs);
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

  // init analysis and qa and mc
  template <modes::Mode mode, typename T1, typename T2, typename T3>
  void init(o2::framework::HistogramRegistry* registry,
            std::map<TwoTrackResonanceHist, std::vector<o2::framework::AxisSpec>> const& ResoSpecs,
            T1 const& ConfResoSelection,
            std::map<trackhistmanager::TrackHist, std::vector<o2::framework::AxisSpec>> const& PosDauSpecs,
            T2 const& ConfPosDauBinningQa,
            std::map<trackhistmanager::TrackHist, std::vector<o2::framework::AxisSpec>> const& NegDauSpecs,
            T3 const& ConfNegDauBinningQa)
  {
    mHistogramRegistry = registry;
    mPdgCode = std::abs(ConfResoSelection.pdgCodeAbs.value);

    int posDauPdgCodeAbs = 0;
    int negDauPdgCodeAbs = 0;
    const int absCharge = 1;
    const int signPlus = 1;
    const int signMinus = -1;

    if (mPdgCode == PDG_t::kRho770_0) {
      posDauPdgCodeAbs = std::abs(PDG_t::kPiPlus);
      negDauPdgCodeAbs = std::abs(PDG_t::kPiMinus);
    } else if (mPdgCode == o2::constants::physics::Pdg::kPhi) {
      posDauPdgCodeAbs = std::abs(PDG_t::kKPlus);
      negDauPdgCodeAbs = std::abs(PDG_t::kKMinus);
    } else if (mPdgCode == o2::constants::physics::Pdg::kK0Star892) {
      if (ConfResoSelection.sign.value > 0) {
        posDauPdgCodeAbs = std::abs(PDG_t::kKPlus);
        negDauPdgCodeAbs = std::abs(PDG_t::kPiMinus);
      } else {
        mPdgCode = -1 * mPdgCode;
        posDauPdgCodeAbs = std::abs(PDG_t::kPiPlus);
        negDauPdgCodeAbs = std::abs(PDG_t::kKMinus);
      }
    } else {
      LOG(fatal) << "PDG code for TwoTrackResonance has to be either Rho, Phi or K^0*(892)";
    }

    mPosDauManager.template init<mode>(registry, PosDauSpecs, absCharge, signPlus, posDauPdgCodeAbs, ConfPosDauBinningQa);
    mNegDauManager.template init<mode>(registry, NegDauSpecs, absCharge, signMinus, negDauPdgCodeAbs, ConfNegDauBinningQa);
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
  void fill(T1 const& resonance, T2 const& tracks)
  {
    // this used to work, still under investigation
    // auto posDaughter = resonance.template posDau_as<T2>();
    // auto negDaughter = resonance.template negDau_as<T2>();
    auto posDaughter = tracks.rawIteratorAt(resonance.posDauId() - tracks.offset());
    mPosDauManager.template fill<mode>(posDaughter);
    auto negDaughter = tracks.rawIteratorAt(resonance.negDauId() - tracks.offset());
    mNegDauManager.template fill<mode>(negDaughter);
    if constexpr (modes::isFlagSet(mode, modes::Mode::kReco)) {
      fillAnalysis(resonance);
    }
    if constexpr (modes::isFlagSet(mode, modes::Mode::kQa)) {
      fillQa(resonance);
    }
  }

  /// mc: the resonance is joined with its label table (FRho0Labels/FPhiLabels/FKstar0Labels), which points to the
  /// common mother of the daughters in FMcParticles, the daughter tracks with FTrackLabels
  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4>
  void fill(T1 const& resonance, T2 const& tracks, T3 const& col, T4 const& mcParticles)
  {
    auto posDaughter = tracks.rawIteratorAt(resonance.posDauId() - tracks.offset());
    mPosDauManager.template fill<mode>(posDaughter, col, mcParticles);
    auto negDaughter = tracks.rawIteratorAt(resonance.negDauId() - tracks.offset());
    mNegDauManager.template fill<mode>(negDaughter, col, mcParticles);
    if constexpr (modes::isFlagSet(mode, modes::Mode::kReco)) {
      fillAnalysis(resonance);
    }
    if constexpr (modes::isFlagSet(mode, modes::Mode::kQa)) {
      fillQa(resonance);
    }
    if constexpr (modes::isFlagSet(mode, modes::Mode::kMc)) {
      fillMc<T4>(resonance, posDaughter, negDaughter, col);
    }
  }

 private:
  void initMc(std::map<TwoTrackResonanceHist, std::vector<o2::framework::AxisSpec>> const& ResoSpecs)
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

  /// classification: a daughter without mc particle -> no mc particle; daughters from a wrong collision -> wrong
  /// collision; daughters without common mother (label -1) or a common mother of another species -> misidentified;
  /// otherwise the origin of the true resonance (the mother the label points to)
  template <typename T1, typename T2, typename T3, typename T4, typename T5>
  void fillMc(T2 const& resonance, T3 const& posDaughter, T4 const& negDaughter, T5 const& col)
  {
    if (!posDaughter.has_fMcParticle() || !negDaughter.has_fMcParticle()) {
      mHistogramRegistry->fill(HIST(resoPrefix) + HIST(McDir) + HIST(getHistName(kPdg, HistTable)), 0);
      mHistogramRegistry->fill(HIST(resoPrefix) + HIST(McDir) + HIST(getHistName(kOrigin, HistTable)), static_cast<float>(modes::McOrigin::kNoMcParticle));
      return;
    }
    auto mcPosDaughter = posDaughter.template fMcParticle_as<T1>();
    auto mcNegDaughter = negDaughter.template fMcParticle_as<T1>();
    if (mcPosDaughter.fMcColId() != col.fMcColId() || mcNegDaughter.fMcColId() != col.fMcColId()) {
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
    if (truth.pdgCode() != mPdgCode) {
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

  void initAnalysis(std::map<TwoTrackResonanceHist, std::vector<o2::framework::AxisSpec>> const& ResoSpecs)
  {
    std::string analysisDir = std::string(resoPrefix) + std::string(AnalysisDir);
    mHistogramRegistry->add(analysisDir + getHistNameV2(kPt, HistTable), getHistDesc(kPt, HistTable), getHistType(kPt, HistTable), {ResoSpecs.at(kPt)});
    mHistogramRegistry->add(analysisDir + getHistNameV2(kEta, HistTable), getHistDesc(kEta, HistTable), getHistType(kEta, HistTable), {ResoSpecs.at(kEta)});
    mHistogramRegistry->add(analysisDir + getHistNameV2(kPhi, HistTable), getHistDesc(kPhi, HistTable), getHistType(kPhi, HistTable), {ResoSpecs.at(kPhi)});
    mHistogramRegistry->add(analysisDir + getHistNameV2(kMass, HistTable), getHistDesc(kMass, HistTable), getHistType(kMass, HistTable), {ResoSpecs.at(kMass)});
    mHistogramRegistry->add(analysisDir + getHistNameV2(kSign, HistTable), getHistDesc(kSign, HistTable), getHistType(kSign, HistTable), {ResoSpecs.at(kSign)});
    mHistogramRegistry->add(analysisDir + getHistNameV2(kPtVsMass, HistTable), getHistDesc(kPtVsMass, HistTable), getHistType(kPtVsMass, HistTable), {ResoSpecs.at(kPtVsMass)});
  }
  void initQa(std::map<TwoTrackResonanceHist, std::vector<o2::framework::AxisSpec>> const& ResoSpecs)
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
    if constexpr (modes::isEqual(reso, modes::TwoTrackResonance::kPhi) || modes::isEqual(reso, modes::TwoTrackResonance::kRho0)) {
      mHistogramRegistry->fill(HIST(resoPrefix) + HIST(AnalysisDir) + HIST(getHistName(kSign, HistTable)), 0);
    }
    if constexpr (modes::isEqual(reso, modes::TwoTrackResonance::kKstar0) || modes::isEqual(reso, modes::TwoTrackResonance::kKstar0Bar)) {
      mHistogramRegistry->fill(HIST(resoPrefix) + HIST(AnalysisDir) + HIST(getHistName(kSign, HistTable)), resonance.sign());
    }
  }

  template <typename T>
  void fillQa(T const& resonance)
  {
    mHistogramRegistry->fill(HIST(resoPrefix) + HIST(QaDir) + HIST(getHistName(kPtVsEta, HistTable)), resonance.pt(), resonance.eta());
    mHistogramRegistry->fill(HIST(resoPrefix) + HIST(QaDir) + HIST(getHistName(kPtVsPhi, HistTable)), resonance.pt(), resonance.phi());
    mHistogramRegistry->fill(HIST(resoPrefix) + HIST(QaDir) + HIST(getHistName(kPhiVsEta, HistTable)), resonance.phi(), resonance.eta());
  }

  o2::framework::HistogramRegistry* mHistogramRegistry = nullptr;
  trackhistmanager::TrackHistManager<posDauPrefix> mPosDauManager;
  trackhistmanager::TrackHistManager<negDauPrefix> mNegDauManager;
  int mPdgCode = 0;
};
}; // namespace o2::analysis::femto::twotrackresonancehistmanager
#endif // PWGCF_FEMTO_CORE_TWOTRACKRESONANCEHISTMANAGER_H_
