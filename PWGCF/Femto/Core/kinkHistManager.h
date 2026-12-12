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

/// \file kinkHistManager.h
/// \brief histogram manager for kink histograms
/// \author Anton Riedel, TU München, anton.riedel@cern.ch
/// \author Henrik Fribert, TU München, henrik.fribert@cern.ch

#ifndef PWGCF_FEMTO_CORE_KINKHISTMANAGER_H_
#define PWGCF_FEMTO_CORE_KINKHISTMANAGER_H_

#include "PWGCF/Femto/Core/daughterHistManager.h"
#include "PWGCF/Femto/Core/decayKinematics.h"
#include "PWGCF/Femto/Core/femtoUtils.h"
#include "PWGCF/Femto/Core/histManager.h"
#include "PWGCF/Femto/Core/modes.h"

#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/Logger.h>

#include <TH1.h>
#include <TPDGCode.h>

#include <array>
#include <cstddef>
#include <map>
#include <string>
#include <string_view>
#include <vector>

namespace o2::analysis::femto::kinkhistmanager
{
// enum for kink histograms
enum KinkHist {
  // analysis
  kPt,
  kEta,
  kPhi,
  kMass,
  kSign,
  // qa variables
  kKinkAngle,
  kDcaMothToPV,
  kDcaDaugToPV,
  kDecayVtxX,
  kDecayVtxY,
  kDecayVtxZ,
  kDecayVtx,
  kTransRadius,
  // 2d qa
  kPtVsEta,
  kPtVsPhi,
  kPhiVsEta,
  kPtVsKinkAngle,
  kPtVsDecayRadius,
  // mc
  kOrigin,
  kPdg,
  kPdgMother,
  kPdgPartonicMother,
  kTruePt,
  kTrueEta,
  kTruePhi,
  // histograms for fraction estimation of kinks
  kNoMcParticle,
  kPrimary,
  kFromWrongCollision,
  kFromMaterial,
  kMissidentified,
  kSecondary1,
  kSecondary2,
  kSecondary3,
  kSecondaryOther,

  kKinkHistLast
};

constexpr std::size_t MaxSecondary = 3;

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define KINK_DEFAULT_BINNING(defaultMassMin, defaultMassMax)                                         \
  o2::framework::ConfigurableAxis pt{"pt", {{600, 0, 6}}, "Pt"};                                     \
  o2::framework::ConfigurableAxis eta{"eta", {{300, -1.5, 1.5}}, "Eta"};                             \
  o2::framework::ConfigurableAxis phi{"phi", {{720, 0, 1.f * o2::constants::math::TwoPI}}, "Phi"};   \
  o2::framework::ConfigurableAxis mass{"mass", {{200, (defaultMassMin), (defaultMassMax)}}, "Mass"}; \
  o2::framework::ConfigurableAxis sign{"sign", {{3, -1.5, 1.5}}, "Sign"};                            \
  o2::framework::ConfigurableAxis pdgCodes{"pdgCodes", {{8001, -4000.5, 4000.5}}, "PDG codes of selected kinks"};

template <auto& Prefix>
struct ConfSigmaBinning : o2::framework::ConfigurableGroup {
  std::string prefix = Prefix;
  KINK_DEFAULT_BINNING(1.1, 1.3)
};
template <auto& Prefix>
struct ConfSigmaPlusBinning : o2::framework::ConfigurableGroup {
  std::string prefix = Prefix;
  KINK_DEFAULT_BINNING(1.1, 1.3)
};
template <auto& Prefix>
struct ConfSigmaPlusPcmBinning : o2::framework::ConfigurableGroup {
  std::string prefix = Prefix;
  KINK_DEFAULT_BINNING(1.1, 1.3)
};

#undef KINK_DEFAULT_BINNING

constexpr const char PrefixSigmaBinning1[] = "SigmaBinning1";
using ConfSigmaBinning1 = ConfSigmaBinning<PrefixSigmaBinning1>;

constexpr const char PrefixSigmaPlusBinning1[] = "SigmaPlusBinning1";
using ConfSigmaPlusBinning1 = ConfSigmaPlusBinning<PrefixSigmaPlusBinning1>;

constexpr const char PrefixSigmaPlusPcmBinning1[] = "SigmaPlusPcmBinning1";
using ConfSigmaPlusPcmBinning1 = ConfSigmaPlusPcmBinning<PrefixSigmaPlusPcmBinning1>;

template <auto& Prefix>
struct ConfKinkQaBinning : o2::framework::ConfigurableGroup {
  std::string prefix = Prefix;
  o2::framework::Configurable<bool> plot2d{"plot2d", true, "Enable 2d QA h histograms"};
  o2::framework::ConfigurableAxis kinkAngle{"kinkAngle", {{100, 0, 3.15}}, "Kink Angle (rad)"};
  o2::framework::ConfigurableAxis dcaMothToPV{"dcaMothToPV", {{150, 0, 1.5}}, "Mother DCA to PV (cm)"};
  o2::framework::ConfigurableAxis dcaDaugToPV{"dcaDaugToPV", {{1000, 0, 100}}, "Daughter DCA to PV (cm)"};
  o2::framework::ConfigurableAxis decayVertex{"decayVertex", {{100, 0, 100}}, "Decay vertex position (cm)"};
  o2::framework::ConfigurableAxis decayVertexXyz{"decayVertexXyz", {{200, -100, 100}}, "X/Y/Z coordinate of the decay vertex (cm)"};
  o2::framework::ConfigurableAxis transRadius{"transRadius", {{100, 0, 100}}, "Transverse radius (cm)"};
  o2::framework::Configurable<bool> plotOrigins{"plotOrigins", true, "MC ONLY: Plot pt vs cosPa for different particle origins"};
  o2::framework::Configurable<std::vector<int>> pdgCodesForMothersOfSecondary{"pdgCodesForMothersOfSecondary", {3312, 3334}, "MC ONLY: PDG codes of mothers of secondaries (Max 3 will be considered)"};
};

constexpr const char PrefixSigmaQaBinning1[] = "SigmaQaBinning1";
using ConfSigmaQaBinning1 = ConfKinkQaBinning<PrefixSigmaQaBinning1>;

constexpr const char PrefixSigmaPlusQaBinning1[] = "SigmaPlusQaBinning1";
using ConfSigmaPlusQaBinning1 = ConfKinkQaBinning<PrefixSigmaPlusQaBinning1>;

// must be in sync with enum KinkHist
// the enum gives the correct index in the array
constexpr std::array<histmanager::HistInfo<KinkHist>, kKinkHistLast> HistTable = {
  {{kPt, o2::framework::HistType::kTH1F, "hPt", "Transverse Momentum; p_{T} (GeV/#it{c}); Entries"},
   {kEta, o2::framework::HistType::kTH1F, "hEta", "Pseudorapidity; #eta; Entries"},
   {kPhi, o2::framework::HistType::kTH1F, "hPhi", "Azimuthal angle; #varphi; Entries"},
   {kMass, o2::framework::HistType::kTH1F, "hMass", "Invariant Mass; m_{Inv} (GeV/#it{c}^{2}); Entries"},
   {kSign, o2::framework::HistType::kTH1F, "hSign", "Sign; sign; Entries"},
   {kKinkAngle, o2::framework::HistType::kTH1F, "hKinkAngle", "Kink Angle; Angle (rad); Entries"},
   {kDcaMothToPV, o2::framework::HistType::kTH1F, "hDcaMothToPV", "Mother DCA to PV; DCA (cm); Entries"},
   {kDcaDaugToPV, o2::framework::HistType::kTH1F, "hDcaDaugToPV", "Daughter DCA to PV; DCA (cm); Entries"},
   {kDecayVtxX, o2::framework::HistType::kTH1F, "hDecayVtxX", "Decay Vertex X; x (cm); Entries"},
   {kDecayVtxY, o2::framework::HistType::kTH1F, "hDecayVtxY", "Decay Vertex Y; y (cm); Entries"},
   {kDecayVtxZ, o2::framework::HistType::kTH1F, "hDecayVtxZ", "Decay Vertex Z; z (cm); Entries"},
   {kDecayVtx, o2::framework::HistType::kTH1F, "hDecayVtx", "Decay Distance from PV; r (cm); Entries"},
   {kTransRadius, o2::framework::HistType::kTH1F, "hTransRadius", "Transverse Decay Radius; r_{xy} (cm); Entries"},
   {kPtVsEta, o2::framework::HistType::kTH2F, "hPtVsEta", "p_{T} vs #eta; p_{T} (GeV/#it{c}); #eta"},
   {kPtVsPhi, o2::framework::HistType::kTH2F, "hPtVsPhi", "p_{T} vs #varphi; p_{T} (GeV/#it{c}); #varphi"},
   {kPhiVsEta, o2::framework::HistType::kTH2F, "hPhiVsEta", "#varphi vs #eta; #varphi; #eta"},
   {kPtVsKinkAngle, o2::framework::HistType::kTH2F, "hPtVsKinkAngle", "p_{T} vs kink angle; p_{T} (GeV/#it{c}); kink angle (rad)"},
   {kPtVsDecayRadius, o2::framework::HistType::kTH2F, "hPtVsDecayRadius", "p_{T} vs transverse decay radius; p_{T} (GeV/#it{c}); r_{xy} (cm)"},
   {kOrigin, o2::framework::HistType::kTH1F, "hOrigin", "Status Codes (=Origin); Status Code; Entries"},
   {kPdg, o2::framework::HistType::kTH1F, "hPdg", "PDG Codes of reconstructed kinks; PDG Code; Entries"},
   {kPdgMother, o2::framework::HistType::kTH1F, "hPdgMother", "PDG Codes of mother of reconstructed kink; PDG Code; Entries"},
   {kPdgPartonicMother, o2::framework::HistType::kTH1F, "hPdgPartonicMother", "PDG Codes of partonic mother of reconstructed kink; PDG Code; Entries"},
   {kTruePt, o2::framework::HistType::kTH1F, "hTruePt", "True transverse momentum; p_{T} (GeV/#it{c}); Entries"},
   {kTrueEta, o2::framework::HistType::kTH1F, "hTrueEta", "True pseudorapdity; #eta; Entries"},
   {kTruePhi, o2::framework::HistType::kTH1F, "hTruePhi", "True azimuthal angle; #varphi; Entries"},
   {kNoMcParticle, o2::framework::HistType::kTH2F, "hNoMcParticle", "Wrongly reconstructed particles; p_{T} (GeV/#it{c}); cos(#alpha)"},
   {kPrimary, o2::framework::HistType::kTH2F, "hPrimary", "Primary particles; p_{T} (GeV/#it{c}); kink angle"},
   {kFromWrongCollision, o2::framework::HistType::kTH2F, "hFromWrongCollision", "Particles associated to wrong collision; p_{T} (GeV/#it{c}); kink angle"},
   {kFromMaterial, o2::framework::HistType::kTH2F, "hFromMaterial", "Particles from material; p_{T} (GeV/#it{c}); kink angle"},
   {kMissidentified, o2::framework::HistType::kTH2F, "hMissidentified", "Missidentified particles (fake/wrong PDG code); p_{T} (GeV/#it{c}); kink angle"},
   {kSecondary1, o2::framework::HistType::kTH2F, "hFromSecondary1", "Particles from secondary decay; p_{T} (GeV/#it{c}); kink angle"},
   {kSecondary2, o2::framework::HistType::kTH2F, "hFromSecondary2", "Particles from secondary decay; p_{T} (GeV/#it{c}); kink angle"},
   {kSecondary3, o2::framework::HistType::kTH2F, "hFromSecondary3", "Particles from secondary decay; p_{T} (GeV/#it{c}); kink angle"},
   {kSecondaryOther, o2::framework::HistType::kTH2F, "hFromSecondaryOther", "Particles from every other secondary decay; p_{T} (GeV/#it{c}); kink angle"}}};

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define KINK_HIST_ANALYSIS_MAP(conf) \
  {kPt, {(conf).pt}},                \
    {kEta, {(conf).eta}},            \
    {kPhi, {(conf).phi}},            \
    {kMass, {(conf).mass}},          \
    {kSign, {(conf).sign}},

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define KINK_HIST_MC_MAP(conf)       \
  {kTruePt, {(conf).pt}},            \
    {kTrueEta, {(conf).eta}},        \
    {kTruePhi, {(conf).phi}},        \
    {kPdg, {(conf).pdgCodes}},       \
    {kPdgMother, {(conf).pdgCodes}}, \
    {kPdgPartonicMother, {(conf).pdgCodes}},

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define KINK_HIST_QA_MAP(confAnalysis, confQa)                 \
  {kKinkAngle, {(confQa).kinkAngle}},                          \
    {kDcaMothToPV, {(confQa).dcaMothToPV}},                    \
    {kDcaDaugToPV, {(confQa).dcaDaugToPV}},                    \
    {kDecayVtxX, {(confQa).decayVertexXyz}},                   \
    {kDecayVtxY, {(confQa).decayVertexXyz}},                   \
    {kDecayVtxZ, {(confQa).decayVertexXyz}},                   \
    {kDecayVtx, {(confQa).decayVertex}},                       \
    {kTransRadius, {(confQa).transRadius}},                    \
    {kPtVsEta, {(confAnalysis).pt, (confAnalysis).eta}},       \
    {kPtVsPhi, {(confAnalysis).pt, (confAnalysis).phi}},       \
    {kPhiVsEta, {(confAnalysis).phi, (confAnalysis).eta}},     \
    {kPtVsKinkAngle, {(confAnalysis).pt, (confQa).kinkAngle}}, \
    {kPtVsDecayRadius, {(confAnalysis).pt, (confQa).transRadius}},

// NOLINTNEXTLINE(cppcoreguidelines-macro-usage)
#define KINK_HIST_MC_QA_MAP(confAnalysis, confQa)                   \
  {kNoMcParticle, {(confAnalysis).pt, (confQa).kinkAngle}},         \
    {kPrimary, {(confAnalysis).pt, (confQa).kinkAngle}},            \
    {kFromWrongCollision, {(confAnalysis).pt, (confQa).kinkAngle}}, \
    {kFromMaterial, {(confAnalysis).pt, (confQa).kinkAngle}},       \
    {kMissidentified, {(confAnalysis).pt, (confQa).kinkAngle}},     \
    {kSecondary1, {(confAnalysis).pt, (confQa).kinkAngle}},         \
    {kSecondary2, {(confAnalysis).pt, (confQa).kinkAngle}},         \
    {kSecondary3, {(confAnalysis).pt, (confQa).kinkAngle}},         \
    {kSecondaryOther, {(confAnalysis).pt, (confQa).kinkAngle}},

template <typename T>
auto makeKinkHistSpecMap(const T& confBinningAnalysis)
{
  return std::map<KinkHist, std::vector<o2::framework::AxisSpec>>{
    KINK_HIST_ANALYSIS_MAP(confBinningAnalysis)};
}

template <typename T>
auto makeKinkMcHistSpecMap(const T& confBinningAnalysis)
{
  return std::map<KinkHist, std::vector<o2::framework::AxisSpec>>{
    KINK_HIST_ANALYSIS_MAP(confBinningAnalysis)
      KINK_HIST_MC_MAP(confBinningAnalysis)};
}

template <typename T1, typename T2>
std::map<KinkHist, std::vector<o2::framework::AxisSpec>> makeKinkQaHistSpecMap(T1 const& confBinningAnalysis, T2 const& confBinningQa)
{
  return std::map<KinkHist, std::vector<o2::framework::AxisSpec>>{
    KINK_HIST_ANALYSIS_MAP(confBinningAnalysis)
      KINK_HIST_QA_MAP(confBinningAnalysis, confBinningQa)};
}

template <typename T1, typename T2>
std::map<KinkHist, std::vector<o2::framework::AxisSpec>> makeKinkMcQaHistSpecMap(T1 const& confBinningAnalysis, T2 const& confBinningQa)
{
  return std::map<KinkHist, std::vector<o2::framework::AxisSpec>>{
    KINK_HIST_ANALYSIS_MAP(confBinningAnalysis)
      KINK_HIST_QA_MAP(confBinningAnalysis, confBinningQa)
        KINK_HIST_MC_MAP(confBinningAnalysis)
          KINK_HIST_MC_QA_MAP(confBinningAnalysis, confBinningQa)};
}

#undef KINK_HIST_ANALYSIS_MAP
#undef KINK_HIST_QA_MAP
#undef KINK_HIST_MC_MAP
#undef KINK_HIST_MC_QA_MAP

constexpr char PrefixSigmaQa[] = "SigmaQA/";
constexpr char PrefixSigma1Se[] = "Sigma1/SE/";
constexpr char PrefixSigma1Me[] = "Sigma1/ME/";
constexpr char PrefixSigma2[] = "Sigma2/";
constexpr char PrefixSigmaPlusQa[] = "SigmaPlusQA/";
constexpr char PrefixSigmaPlus1Se[] = "SigmaPlus1/SE/";
constexpr char PrefixSigmaPlus1Me[] = "SigmaPlus1/ME/";
constexpr char PrefixSigmaPlus2[] = "SigmaPlus2/";
constexpr char PrefixSigmaPlusPcm1Se[] = "SigmaPlusPcm1/SE/";
constexpr char PrefixSigmaPlusPcm1Me[] = "SigmaPlusPcm1/ME/";

constexpr std::string_view AnalysisDir = "Analysis/";
constexpr std::string_view QaDir = "QA/";
constexpr std::string_view McDir = "MC/";

constexpr int AbsChargeDaughters = 1;

template <auto& kinkPrefix,
          auto& chaDauPrefix,
          modes::Kink kink>
class KinkHistManager
{
 public:
  KinkHistManager() = default;
  ~KinkHistManager() = default;

  // init for analysis and mc (no qa), e.g. for pair tasks
  // the charged daughter is taken from the decay tables (FSigmaDecays/FSigmaPlusDecays/FSigmaPlusPcmDecays + FDaughters)
  template <modes::Mode mode, typename T>
  void init(o2::framework::HistogramRegistry* registry,
            std::map<KinkHist, std::vector<o2::framework::AxisSpec>> const& KinkSpecs,
            T const& ConfKinkSelection,
            std::map<daughterhistmanager::DaughterHist, std::vector<o2::framework::AxisSpec>> const& ChaDauSpecs)
  {
    mHistogramRegistry = registry;
    this->setPdgCode(ConfKinkSelection);
    mChaDauManager.template init<mode>(registry, ChaDauSpecs);
    if constexpr (isFlagSet(mode, modes::Mode::kReco)) {
      this->initAnalysis(KinkSpecs);
    }
    if constexpr (isFlagSet(mode, modes::Mode::kQa)) {
      this->initQa(KinkSpecs);
    }
    if constexpr (isFlagSet(mode, modes::Mode::kMc)) {
      this->initMc(KinkSpecs);
    }
  }

  // init for analysis, qa and mc
  template <modes::Mode mode, typename T1, typename T2, typename T3>
  void init(o2::framework::HistogramRegistry* registry,
            std::map<KinkHist, std::vector<o2::framework::AxisSpec>> const& KinkSpecs,
            T1 const& ConfKinkSelection,
            T2 const& ConfKinkBinningQa,
            std::map<daughterhistmanager::DaughterHist, std::vector<o2::framework::AxisSpec>> const& ChaDauSpecs,
            T3 const& ConfChaDauBinning)
  {
    mHistogramRegistry = registry;
    this->setPdgCode(ConfKinkSelection);
    this->enableOptionalHistograms(ConfKinkBinningQa);
    mChaDauManager.template init<mode>(registry, ChaDauSpecs, ConfChaDauBinning);
    if constexpr (isFlagSet(mode, modes::Mode::kReco)) {
      this->initAnalysis(KinkSpecs);
    }
    if constexpr (isFlagSet(mode, modes::Mode::kQa)) {
      this->initQa(KinkSpecs);
    }
    if constexpr (isFlagSet(mode, modes::Mode::kMc)) {
      this->initMc(KinkSpecs);
    }
  }

  /// kinkCandidate: kink table joined with its decay table
  /// daughters: FDaughters (joined with FDaughterExtras and FDaughterPion/Kaon/ProtonPids for QA)
  template <modes::Mode mode, typename T1, typename T2>
  void fill(T1 const& kinkCandidate, T2 const& daughters)
  {
    this->template fillChargedDaughter<mode>(kinkCandidate, daughters);
    if constexpr (isFlagSet(mode, modes::Mode::kReco)) {
      this->fillAnalysis(kinkCandidate);
    }
    if constexpr (isFlagSet(mode, modes::Mode::kQa)) {
      this->fillQa(kinkCandidate);
    }
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5, typename T6>
  void fill(T1 const& kinkCandidate, T2 const& daughters, T3 const& col, T4 const& mcParticles, T5 const& mcMothers, T6 const& mcPartonicMothers)
  {
    this->template fillChargedDaughter<mode>(kinkCandidate, daughters, col, mcParticles, mcMothers);
    if constexpr (modes::isFlagSet(mode, modes::Mode::kReco)) {
      this->fillAnalysis(kinkCandidate);
    }
    if constexpr (modes::isFlagSet(mode, modes::Mode::kQa)) {
      this->fillQa(kinkCandidate);
    }
    if constexpr (modes::isFlagSet(mode, modes::Mode::kMc)) {
      this->template fillMc<mode>(kinkCandidate, col, mcParticles, mcMothers, mcPartonicMothers);
    }
  }

 private:
  template <typename T>
  void setPdgCode(T const& ConfKinkSelection)
  {
    mPdgCode = std::abs(ConfKinkSelection.pdgCodeAbs.value);
    if (mPdgCode == PDG_t::kSigmaMinus) {
      if (ConfKinkSelection.sign.value > 0) {
        mPdgCode = -1 * mPdgCode; // anti-Sigma- is positively charged and has negative pdg code
      }
    } else if (mPdgCode == PDG_t::kSigmaPlus) {
      if (ConfKinkSelection.sign.value < 0) {
        mPdgCode = -1 * mPdgCode; // anti-Sigma+ is negatively charged and has negative pdg code
      }
    } else {
      LOG(fatal) << "PDG code for Kink has to be either SigmaMinus or SigmaPlus";
    }
  }

  /// reconstruct the charged daughter at the decay vertex from the Sigma kinematics and the decay table
  template <modes::Mode mode, typename T1, typename T2, typename... Ts>
  void fillChargedDaughter(T1 const& kinkCandidate, T2 const& daughters, Ts const&... mc)
  {
    // the decay mass: the recalculated pt of the kinks fixes the invariant mass of charged and neutral daughter to the
    // PDG mass of the Sigma, the (flight-direction corrected) momentum of the PCM sigma plus needs the stored decay mass
    double massMother = 0.;
    double massCharged = 0.;
    double massNeutral = 0.;
    if constexpr (modes::isEqual(kink, modes::Kink::kSigma)) {
      massMother = o2::constants::physics::MassSigmaMinus;
      massCharged = o2::constants::physics::MassPionCharged;
      massNeutral = o2::constants::physics::MassNeutron;
    } else if constexpr (modes::isEqual(kink, modes::Kink::kSigmaPlus)) {
      massMother = o2::constants::physics::MassSigmaPlus;
      massCharged = o2::constants::physics::MassProton;
      massNeutral = o2::constants::physics::MassPionNeutral;
    } else {
      massMother = kinkCandidate.decayMass();
      massCharged = o2::constants::physics::MassProton;
      massNeutral = o2::constants::physics::MassPionNeutral;
    }
    // the kink tables store phi at the primary vertex, the charged daughter starts at the decay vertex
    const float phiAtDecayVertex = utils::phiAtDecayVertex(kinkCandidate.phi(), kinkCandidate.vtxX(), kinkCandidate.vtxY());
    const auto momenta = decaykinematics::reconstructDaughters(kinkCandidate.pt(), kinkCandidate.eta(), phiAtDecayVertex, massMother,
                                                               massCharged, massNeutral, kinkCandidate.thetaStar(), kinkCandidate.psiStar());
    const auto charged = decaykinematics::toPtEtaPhi(momenta.first);
    auto daughter = daughters.rawIteratorAt(kinkCandidate.chaDaughterId() - daughters.offset());
    if constexpr (sizeof...(Ts) == 0) {
      mChaDauManager.template fill<mode>(charged.pt, charged.eta, charged.phi, daughter);
    } else {
      // in mc processing (mc = col, mcParticles, mcMothers) the daughter is also compared to its expected pdg code:
      // Sigma- -> pi- n, the others decay into a proton with the charge of the kink
      int expectedPdgCode = kinkCandidate.sign() > 0 ? PDG_t::kProton : PDG_t::kProtonBar;
      if constexpr (modes::isEqual(kink, modes::Kink::kSigma)) {
        expectedPdgCode = kinkCandidate.sign() > 0 ? PDG_t::kPiPlus : PDG_t::kPiMinus;
      }
      mChaDauManager.template fill<mode>(charged.pt, charged.eta, charged.phi, daughter, expectedPdgCode, mc...);
    }
  }

  template <typename T1>
  void enableOptionalHistograms(T1 const& ConfKinkBinningQa)
  {
    mPlot2d = ConfKinkBinningQa.plot2d.value;

    mPlotOrigins = ConfKinkBinningQa.plotOrigins.value;
    mPlotNSecondaries = ConfKinkBinningQa.pdgCodesForMothersOfSecondary.value.size();

    for (std::size_t i = 0; i < MaxSecondary; i++) {
      if (i < ConfKinkBinningQa.pdgCodesForMothersOfSecondary.value.size()) {
        mPdgCodesSecondaryMother.at(i) = std::abs(ConfKinkBinningQa.pdgCodesForMothersOfSecondary.value.at(i));
      } else {
        mPdgCodesSecondaryMother.at(i) = 0;
      }
    }
  }

  void initAnalysis(std::map<KinkHist, std::vector<o2::framework::AxisSpec>> const& KinkSpecs)
  {
    std::string analysisDir = std::string(kinkPrefix) + std::string(AnalysisDir);
    mHistogramRegistry->add(analysisDir + getHistNameV2(kPt, HistTable), getHistDesc(kPt, HistTable), getHistType(kPt, HistTable), {KinkSpecs.at(kPt)});
    mHistogramRegistry->add(analysisDir + getHistNameV2(kEta, HistTable), getHistDesc(kEta, HistTable), getHistType(kEta, HistTable), {KinkSpecs.at(kEta)});
    mHistogramRegistry->add(analysisDir + getHistNameV2(kPhi, HistTable), getHistDesc(kPhi, HistTable), getHistType(kPhi, HistTable), {KinkSpecs.at(kPhi)});
    mHistogramRegistry->add(analysisDir + getHistNameV2(kMass, HistTable), getHistDesc(kMass, HistTable), getHistType(kMass, HistTable), {KinkSpecs.at(kMass)});
    mHistogramRegistry->add(analysisDir + getHistNameV2(kSign, HistTable), getHistDesc(kSign, HistTable), getHistType(kSign, HistTable), {KinkSpecs.at(kSign)});
  }

  void initQa(std::map<KinkHist, std::vector<o2::framework::AxisSpec>> const& KinkSpecs)
  {
    std::string qaDir = std::string(kinkPrefix) + std::string(QaDir);
    // Kink-specific QA histograms
    mHistogramRegistry->add(qaDir + getHistNameV2(kKinkAngle, HistTable), getHistDesc(kKinkAngle, HistTable), getHistType(kKinkAngle, HistTable), {KinkSpecs.at(kKinkAngle)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kDcaMothToPV, HistTable), getHistDesc(kDcaMothToPV, HistTable), getHistType(kDcaMothToPV, HistTable), {KinkSpecs.at(kDcaMothToPV)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kDcaDaugToPV, HistTable), getHistDesc(kDcaDaugToPV, HistTable), getHistType(kDcaDaugToPV, HistTable), {KinkSpecs.at(kDcaDaugToPV)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kDecayVtxX, HistTable), getHistDesc(kDecayVtxX, HistTable), getHistType(kDecayVtxX, HistTable), {KinkSpecs.at(kDecayVtxX)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kDecayVtxY, HistTable), getHistDesc(kDecayVtxY, HistTable), getHistType(kDecayVtxY, HistTable), {KinkSpecs.at(kDecayVtxY)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kDecayVtxZ, HistTable), getHistDesc(kDecayVtxZ, HistTable), getHistType(kDecayVtxZ, HistTable), {KinkSpecs.at(kDecayVtxZ)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kDecayVtx, HistTable), getHistDesc(kDecayVtx, HistTable), getHistType(kDecayVtx, HistTable), {KinkSpecs.at(kDecayVtx)});
    mHistogramRegistry->add(qaDir + getHistNameV2(kTransRadius, HistTable), getHistDesc(kTransRadius, HistTable), getHistType(kTransRadius, HistTable), {KinkSpecs.at(kTransRadius)});
    if (mPlot2d) {
      mHistogramRegistry->add(qaDir + getHistNameV2(kPtVsEta, HistTable), getHistDesc(kPtVsEta, HistTable), getHistType(kPtVsEta, HistTable), {KinkSpecs.at(kPtVsEta)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kPtVsPhi, HistTable), getHistDesc(kPtVsPhi, HistTable), getHistType(kPtVsPhi, HistTable), {KinkSpecs.at(kPtVsPhi)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kPhiVsEta, HistTable), getHistDesc(kPhiVsEta, HistTable), getHistType(kPhiVsEta, HistTable), {KinkSpecs.at(kPhiVsEta)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kPtVsKinkAngle, HistTable), getHistDesc(kPtVsKinkAngle, HistTable), getHistType(kPtVsKinkAngle, HistTable), {KinkSpecs.at(kPtVsKinkAngle)});
      mHistogramRegistry->add(qaDir + getHistNameV2(kPtVsDecayRadius, HistTable), getHistDesc(kPtVsDecayRadius, HistTable), getHistType(kPtVsDecayRadius, HistTable), {KinkSpecs.at(kPtVsDecayRadius)});
    }
  }

  void initMc(std::map<KinkHist, std::vector<o2::framework::AxisSpec>> const& KinkSpecs)
  {
    std::string mcDir = std::string(kinkPrefix) + std::string(McDir);
    mHistogramRegistry->add(mcDir + getHistNameV2(kTruePt, HistTable), getHistDesc(kTruePt, HistTable), getHistType(kTruePt, HistTable), {KinkSpecs.at(kTruePt)});
    mHistogramRegistry->add(mcDir + getHistNameV2(kTrueEta, HistTable), getHistDesc(kTrueEta, HistTable), getHistType(kTrueEta, HistTable), {KinkSpecs.at(kTrueEta)});
    mHistogramRegistry->add(mcDir + getHistNameV2(kTruePhi, HistTable), getHistDesc(kTruePhi, HistTable), getHistType(kTruePhi, HistTable), {KinkSpecs.at(kTruePhi)});

    // mc origin can be configured here
    const o2::framework::AxisSpec axisOrigin = {static_cast<int>(modes::McOrigin::kMcOriginLast), -0.5, static_cast<double>(modes::McOrigin::kMcOriginLast) - 0.5};
    mHistogramRegistry->add(mcDir + getHistNameV2(kOrigin, HistTable), getHistDesc(kOrigin, HistTable), getHistType(kOrigin, HistTable), {axisOrigin});
    mHistogramRegistry->get<TH1>(HIST(kinkPrefix) + HIST(McDir) + HIST(histmanager::getHistName(kOrigin, HistTable)))->GetXaxis()->SetBinLabel(1 + static_cast<int>(modes::McOrigin::kNoMcParticle), modes::mcOriginToString(modes::McOrigin::kNoMcParticle));
    mHistogramRegistry->get<TH1>(HIST(kinkPrefix) + HIST(McDir) + HIST(histmanager::getHistName(kOrigin, HistTable)))->GetXaxis()->SetBinLabel(1 + static_cast<int>(modes::McOrigin::kFromWrongCollision), modes::mcOriginToString(modes::McOrigin::kFromWrongCollision));
    mHistogramRegistry->get<TH1>(HIST(kinkPrefix) + HIST(McDir) + HIST(histmanager::getHistName(kOrigin, HistTable)))->GetXaxis()->SetBinLabel(1 + static_cast<int>(modes::McOrigin::kPhysicalPrimary), modes::mcOriginToString(modes::McOrigin::kPhysicalPrimary));
    mHistogramRegistry->get<TH1>(HIST(kinkPrefix) + HIST(McDir) + HIST(histmanager::getHistName(kOrigin, HistTable)))->GetXaxis()->SetBinLabel(1 + static_cast<int>(modes::McOrigin::kFromSecondaryDecay), modes::mcOriginToString(modes::McOrigin::kFromSecondaryDecay));
    mHistogramRegistry->get<TH1>(HIST(kinkPrefix) + HIST(McDir) + HIST(histmanager::getHistName(kOrigin, HistTable)))->GetXaxis()->SetBinLabel(1 + static_cast<int>(modes::McOrigin::kFromMaterial), modes::mcOriginToString(modes::McOrigin::kFromMaterial));
    mHistogramRegistry->get<TH1>(HIST(kinkPrefix) + HIST(McDir) + HIST(histmanager::getHistName(kOrigin, HistTable)))->GetXaxis()->SetBinLabel(1 + static_cast<int>(modes::McOrigin::kMissidentified), modes::mcOriginToString(modes::McOrigin::kMissidentified));

    mHistogramRegistry->add(mcDir + getHistNameV2(kPdg, HistTable), getHistDesc(kPdg, HistTable), getHistType(kPdg, HistTable), {KinkSpecs.at(kPdg)});
    mHistogramRegistry->add(mcDir + getHistNameV2(kPdgMother, HistTable), getHistDesc(kPdgMother, HistTable), getHistType(kPdgMother, HistTable), {KinkSpecs.at(kPdgMother)});
    mHistogramRegistry->add(mcDir + getHistNameV2(kPdgPartonicMother, HistTable), getHistDesc(kPdgPartonicMother, HistTable), getHistType(kPdgPartonicMother, HistTable), {KinkSpecs.at(kPdgPartonicMother)});

    if (mPlotOrigins) {
      mHistogramRegistry->add(mcDir + getHistNameV2(kNoMcParticle, HistTable), getHistDesc(kNoMcParticle, HistTable), getHistType(kNoMcParticle, HistTable), {KinkSpecs.at(kNoMcParticle)});
      mHistogramRegistry->add(mcDir + getHistNameV2(kPrimary, HistTable), getHistDesc(kPrimary, HistTable), getHistType(kPrimary, HistTable), {KinkSpecs.at(kPrimary)});
      mHistogramRegistry->add(mcDir + getHistNameV2(kFromWrongCollision, HistTable), getHistDesc(kFromWrongCollision, HistTable), getHistType(kFromWrongCollision, HistTable), {KinkSpecs.at(kFromWrongCollision)});
      mHistogramRegistry->add(mcDir + getHistNameV2(kFromMaterial, HistTable), getHistDesc(kFromMaterial, HistTable), getHistType(kFromMaterial, HistTable), {KinkSpecs.at(kFromMaterial)});
      mHistogramRegistry->add(mcDir + getHistNameV2(kMissidentified, HistTable), getHistDesc(kMissidentified, HistTable), getHistType(kMissidentified, HistTable), {KinkSpecs.at(kMissidentified)});

      if (mPlotNSecondaries >= histmanager::kSecondaryPlotLevel1) {
        mHistogramRegistry->add(mcDir + getHistNameV2(kSecondary1, HistTable), getHistDesc(kSecondary1, HistTable), getHistType(kSecondary1, HistTable), {KinkSpecs.at(kSecondary1)});
      }
      if (mPlotNSecondaries >= histmanager::kSecondaryPlotLevel2) {
        mHistogramRegistry->add(mcDir + getHistNameV2(kSecondary2, HistTable), getHistDesc(kSecondary2, HistTable), getHistType(kSecondary2, HistTable), {KinkSpecs.at(kSecondary2)});
      }
      if (mPlotNSecondaries >= histmanager::kSecondaryPlotLevel3) {
        mHistogramRegistry->add(mcDir + getHistNameV2(kSecondary3, HistTable), getHistDesc(kSecondary3, HistTable), getHistType(kSecondary3, HistTable), {KinkSpecs.at(kSecondary3)});
      }
      mHistogramRegistry->add(mcDir + getHistNameV2(kSecondaryOther, HistTable), getHistDesc(kSecondaryOther, HistTable), getHistType(kSecondaryOther, HistTable), {KinkSpecs.at(kSecondaryOther)});
    }
  }

  /// Fill histograms for kink candidates
  /// \param kinkcandidate Kink candidate to fill histograms for
  template <typename T>
  void fillAnalysis(T const& kinkcandidate)
  {
    mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(AnalysisDir) + HIST(getHistName(kPt, HistTable)), kinkcandidate.pt());
    mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(AnalysisDir) + HIST(getHistName(kEta, HistTable)), kinkcandidate.eta());
    mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(AnalysisDir) + HIST(getHistName(kPhi, HistTable)), kinkcandidate.phi());
    mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(AnalysisDir) + HIST(getHistName(kMass, HistTable)), kinkcandidate.mass());

    if constexpr (isEqual(kink, modes::Kink::kSigma) || isEqual(kink, modes::Kink::kSigmaPlus) || isEqual(kink, modes::Kink::kSigmaPlusPcm)) {
      mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(AnalysisDir) + HIST(getHistName(kSign, HistTable)), kinkcandidate.sign());
    }
  }

  template <typename T>
  void fillQa(T const& kinkcandidate)
  {
    // Kink-specific QA histograms
    mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(QaDir) + HIST(getHistName(kKinkAngle, HistTable)), kinkcandidate.kinkAngle());
    mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(QaDir) + HIST(getHistName(kDcaMothToPV, HistTable)), kinkcandidate.dcaMothToPV());
    mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(QaDir) + HIST(getHistName(kDcaDaugToPV, HistTable)), kinkcandidate.dcaDaugToPV());
    mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(QaDir) + HIST(getHistName(kDecayVtxX, HistTable)), kinkcandidate.decayVtxX());
    mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(QaDir) + HIST(getHistName(kDecayVtxY, HistTable)), kinkcandidate.decayVtxY());
    mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(QaDir) + HIST(getHistName(kDecayVtxZ, HistTable)), kinkcandidate.decayVtxZ());
    // Calculate decay distance from PV
    float decayDistance = std::hypot(kinkcandidate.decayVtxX(), kinkcandidate.decayVtxY(), kinkcandidate.decayVtxZ());
    mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(QaDir) + HIST(getHistName(kDecayVtx, HistTable)), decayDistance);
    mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(QaDir) + HIST(getHistName(kTransRadius, HistTable)), kinkcandidate.transRadius());
    if (mPlot2d) {
      mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(QaDir) + HIST(getHistName(kPtVsEta, HistTable)), kinkcandidate.pt(), kinkcandidate.eta());
      mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(QaDir) + HIST(getHistName(kPtVsPhi, HistTable)), kinkcandidate.pt(), kinkcandidate.phi());
      mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(QaDir) + HIST(getHistName(kPhiVsEta, HistTable)), kinkcandidate.phi(), kinkcandidate.eta());
      mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(QaDir) + HIST(getHistName(kPtVsKinkAngle, HistTable)), kinkcandidate.pt(), kinkcandidate.kinkAngle());
      mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(QaDir) + HIST(getHistName(kPtVsDecayRadius, HistTable)), kinkcandidate.pt(), kinkcandidate.transRadius());
    }
  }

  template <modes::Mode mode, typename T1, typename T2, typename T3, typename T4, typename T5>
  void fillMc(T1 const& kinkCandidate, T2 const& col, T3 const& /*mcParticles*/, T4 const& /*mcMothers*/, T5 const& /*mcPartonicMothers*/)
  {
    // No MC Particle
    if (!kinkCandidate.has_fMcParticle()) {
      mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(McDir) + HIST(getHistName(kPdg, HistTable)), 0);
      mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(McDir) + HIST(getHistName(kOrigin, HistTable)), static_cast<float>(modes::McOrigin::kNoMcParticle));
      if constexpr (modes::isFlagSet(mode, modes::Mode::kQa)) {
        if (mPlotOrigins) {
          mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(McDir) + HIST(getHistName(kNoMcParticle, HistTable)), kinkCandidate.pt(), kinkCandidate.kinkAngle());
        }
      }
      return;
    }

    // Retrieve MC particle
    auto mcParticle = kinkCandidate.template fMcParticle_as<T3>();

    // whether a particle is associated to a wrong collision or not cannot be known by the producer so we check it here
    bool fromWrongCollision = mcParticle.fMcColId() != col.fMcColId();

    // whether a particle is missidentfied or not cannot be known by the producer so we check it here
    bool isMissidentified = mcParticle.pdgCode() != mPdgCode;

    mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(McDir) + HIST(getHistName(kTruePt, HistTable)), mcParticle.pt());
    mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(McDir) + HIST(getHistName(kTrueEta, HistTable)), mcParticle.eta());
    mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(McDir) + HIST(getHistName(kTruePhi, HistTable)), mcParticle.phi());
    if (fromWrongCollision) {
      mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(McDir) + HIST(getHistName(kOrigin, HistTable)), static_cast<float>(modes::McOrigin::kFromWrongCollision));
    } else if (isMissidentified) {
      mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(McDir) + HIST(getHistName(kOrigin, HistTable)), static_cast<float>(modes::McOrigin::kMissidentified));
    } else {
      mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(McDir) + HIST(getHistName(kOrigin, HistTable)), mcParticle.origin());
    }
    mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(McDir) + HIST(getHistName(kPdg, HistTable)), mcParticle.pdgCode());

    // get mother
    if (mcParticle.has_fMcMother()) {
      auto mother = mcParticle.template fMcMother_as<T4>();
      mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(McDir) + HIST(getHistName(kPdgMother, HistTable)), mother.pdgCode());
    } else {
      mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(McDir) + HIST(getHistName(kPdgMother, HistTable)), 0);
    }

    // get partonic mother
    if (mcParticle.has_fMcPartMoth()) {
      auto partonicMother = mcParticle.template fMcPartMoth_as<T5>();
      mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(McDir) + HIST(getHistName(kPdgPartonicMother, HistTable)), partonicMother.pdgCode());
    } else {
      mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(McDir) + HIST(getHistName(kPdgPartonicMother, HistTable)), 0);
    }

    if constexpr (modes::isFlagSet(mode, modes::Mode::kQa)) {
      if (mPlotOrigins) {
        if (fromWrongCollision) {
          mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(McDir) + HIST(getHistName(kFromWrongCollision, HistTable)), kinkCandidate.pt(), kinkCandidate.kinkAngle());
        } else if (isMissidentified) {
          // if it is, we fill it as such
          mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(McDir) + HIST(getHistName(kMissidentified, HistTable)), kinkCandidate.pt(), kinkCandidate.kinkAngle());
        } else {
          // if not, we fill it acccoridng to its origin
          switch (static_cast<modes::McOrigin>(mcParticle.origin())) {
            case modes::McOrigin::kPhysicalPrimary:
              mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(McDir) + HIST(getHistName(kPrimary, HistTable)), kinkCandidate.pt(), kinkCandidate.kinkAngle());
              break;
            case modes::McOrigin::kFromMaterial:
              mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(McDir) + HIST(getHistName(kFromMaterial, HistTable)), kinkCandidate.pt(), kinkCandidate.kinkAngle());
              break;
            case modes::McOrigin::kFromSecondaryDecay:
              if (mcParticle.has_fMcMother()) {
                auto mother = mcParticle.template fMcMother_as<T4>();
                int motherPdgCode = std::abs(mother.pdgCode());
                // Switch on PDG of the mother
                if (mPlotNSecondaries >= histmanager::kSecondaryPlotLevel1 && motherPdgCode == mPdgCodesSecondaryMother[0]) {
                  mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(McDir) + HIST(getHistName(kSecondary1, HistTable)), kinkCandidate.pt(), kinkCandidate.kinkAngle());
                } else if (mPlotNSecondaries >= histmanager::kSecondaryPlotLevel2 && motherPdgCode == mPdgCodesSecondaryMother[1]) {
                  mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(McDir) + HIST(getHistName(kSecondary2, HistTable)), kinkCandidate.pt(), kinkCandidate.kinkAngle());
                } else if (mPlotNSecondaries >= histmanager::kSecondaryPlotLevel3 && motherPdgCode == mPdgCodesSecondaryMother[2]) {
                  mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(McDir) + HIST(getHistName(kSecondary3, HistTable)), kinkCandidate.pt(), kinkCandidate.kinkAngle());
                } else {
                  mHistogramRegistry->fill(HIST(kinkPrefix) + HIST(McDir) + HIST(getHistName(kSecondaryOther, HistTable)), kinkCandidate.pt(), kinkCandidate.kinkAngle());
                }
              }
              break;
            default:
              LOG(warn) << "Encountered particle with unknown origin!";
              break;
          }
        }
      }
    }
  }

  o2::framework::HistogramRegistry* mHistogramRegistry = nullptr;
  daughterhistmanager::DaughterHistManager<chaDauPrefix> mChaDauManager;
  int mPdgCode = 0;
  bool mPlot2d = true;
  bool mPlotOrigins = false;
  int mPlotNSecondaries = 0;
  std::array<int, MaxSecondary> mPdgCodesSecondaryMother = {0};
};
}; // namespace o2::analysis::femto::kinkhistmanager
#endif // PWGCF_FEMTO_CORE_KINKHISTMANAGER_H_
