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

/// \file particleCompositionCorrection.cxx
/// \brief Task to generate a table of dNdEta, pt and PID dependent weigths for MC particles to reflect the measured particle abundances
/// \author Mario Krüger <mario.kruger@cern.ch>

#include "PWGLF/DataModel/particleCompositionCorrectionTable.h"

// #include "Tools/ML/model.h"

#include <CCDB/CcdbApi.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/O2DatabasePDGPlugin.h>
#include <Framework/runDataProcessing.h>

#include <TH2.h>
#include <TList.h>
#include <TMCProcess.h>
#include <TPDGCode.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <map>
#include <string>
#include <tuple>
#include <vector>

// #include "Framework/Logger.h"

using namespace o2;
using namespace o2::framework;
// using namespace o2::ml;

namespace
{
/// translate abs PDG code to the PID variable of the particle fraction networks
/// 0: pion, 1: kaon, 2: proton, 3: sigma (also used for Lambda, Xi, Omega); -1: not handled
constexpr float getPID(int absPDGCode)
{
  constexpr int kXi0PDG = 3322;
  switch (absPDGCode) {
    case PDG_t::kPiPlus:
    case PDG_t::kPi0:
      return 0.f;
    case PDG_t::kKPlus:
    case PDG_t::kK0Short:
    case PDG_t::kK0Long:
      return 1.f;
    case PDG_t::kProton:
    case PDG_t::kNeutron:
      return 2.f;
    case PDG_t::kSigmaPlus:
    case PDG_t::kSigmaMinus:
    case PDG_t::kLambda0:
    case PDG_t::kSigma0:
    case PDG_t::kXiMinus:
    case kXi0PDG:
    case PDG_t::kOmegaMinus:
      return 3.f;
    // TODO: potentially extend by eta/omega/rho/phi/Delta...
    default:
      return -1.f;
  }
}
} // namespace

struct ParticleCompositionCorrection {
  // produces table of (dNdEta, pt, PID)-dependent weights for adjusting the particle composition in MC to better match the measured particle chemistry
  // applying these weights in the analysis allows mitigating on event-by-event basis the corresponding biases in efficiency and contamination of unidentified particles
  // weights are determined using measured pi,K,p,labda(as basis for sigma) spectra togehter with their counterpart from pythia simulations
  // they are interpolated in dNdEta and pt dimension using DNNs, which then provide particle fractions in data and MC and are stored as .onnx in the CCDB
  // weigths are assigned to the primary generated particle as well as its daughter particles (both from decay and material interactions)
  // weights are calculated only for particles within the configured kineamatic range and only for a distinct set of mother particles (see code)
  // assumes neutral particles require the same scaling as their charged counterparts (e.g. pi0 is scaled the same as pi+)
  // multi-strange baryons are assigned scaling factors of the sigma, which should be better than no scaling at all

  /*
   backlog:
   - support collision systems beyond pp
   - add QA task illustrating improved mc/data matching of DCA distributions after scaling of secondaries
   - extend PCC weight table by columns with systematic variations (up/down)
   */

  Service<o2::framework::O2DatabasePDG> pdg{};
  o2::ccdb::CcdbApi ccdbApi;

  Configurable<bool> skipAll{"skipAll", false, "run table producer in dummy mode, i.e. skip all computations and fill with 1"};
  Configurable<bool> skipSec{"skipSec", false, "dont calculate weights for secondaries"};
  Configurable<bool> skipNeutralSec{"skipNeutralSec", true, "dont calculate weights for neutral secondaries"};
  Configurable<bool> recoverSecWoWeights{"recoverSecWoWeights", true, "recalculate weights for secondaries with missing weights"};
  Configurable<bool> skipNonPhysicalPrim{"skipNonPhysicalPrim", true, "dont calculate weights for particles that are not (originating from) physical primaries; i.e. reject (decays of) pi0 etc."};
  Configurable<float> etaCut{"etaCut", 0.8f, "eta cut"};
  Configurable<float> ptMinCut{"ptMinCut", 0.15f, "pt min cut"};
  Configurable<float> ptMaxCut{"ptMaxCut", 10.f, "pt max cut"};
  Configurable<uint32_t> maxMult{"maxMult", 100, "max multiplicity"};

  Configurable<bool> enableQAHistos{"enableQAHistos", true, "enable qa histograms showing the effect of the PCC"};

  Configurable<std::string> ccdbBasePath{"ccdbBasePath", "/Users/m/mcalmonb/", "ccdb directory containing the DNN weight histograms"};
  Configurable<std::string> weightGridPath{"weightGridPath", "jointFTNets_log1pNch/pp/gridSum", "path to the TList containing the DNN weight histograms for the different mother particles (reference: sum of pi/K/p/Sigma)"};

  // weight grid: [PID 1..3][nominal, up, down] and the ratios for the QA [PID][data, mc] (may be missing)
  TList* weightGrid = nullptr;
  std::array<std::array<const TH2*, 3>, 4> hWeight{};

  // value of the bin that contains (nch, pt), clamped to the grid (edge value outside); 1 if missing or invalid (never 0)
  static float lookup(const TH2* h, float nch, float pt)
  {
    if (!h) {
      return 1.f;
    }
    const int ix = std::clamp(h->GetXaxis()->FindFixBin(nch), 1, h->GetNbinsX());
    const int iy = std::clamp(h->GetYaxis()->FindFixBin(pt), 1, h->GetNbinsY());
    const float w = h->GetBinContent(ix, iy);
    return (std::isfinite(w) && w > 0.f) ? w : 1.f;
  }

  Produces<o2::aod::ParticleCompositionCorrection> pccTable;
  void init(InitContext const& cfgc);
  void process(aod::McCollisions::iterator const& mcCollision, aod::McParticles const& particles);

  std::tuple<float, float, float> getWeights(aod::McParticles const& particles, aod::McParticles::iterator const& particle, std::map<int32_t, std::tuple<float, float, float>>& storedWeights, float dNdEta);

  HistogramRegistry histos;
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<ParticleCompositionCorrection>(cfgc)};
}

void ParticleCompositionCorrection::init(InitContext const&)
{
  if (skipAll) {
    return;
  }

  const std::string& path = weightGridPath.value;
  // ccdbApi.init("http://ccdb-test.cern.ch:8080");
  ccdbApi.init("http://alice-ccdb.cern.ch");
  static const int64_t dummyTimeStamp = 2;
  weightGrid = ccdbApi.retrieveFromTFileAny<TList>(ccdbBasePath.value + path, {}, dummyTimeStamp);
  if (!weightGrid) {
    LOGP(fatal, "Could not retrieve the PCC weight grid from {}", path);
  }
  const std::array<std::string, 4> names = {"pion", "kaon", "proton", "sigma"};
  const std::array<std::string, 3> suffix = {"", "_up", "_down"};
  for (int pid = 0; pid < 4; ++pid) {
    for (int v = 0; v < 3; ++v) {
      const std::string name = "weight_" + names[pid] + suffix[v];
      hWeight[pid][v] = dynamic_cast<const TH2*>(weightGrid->FindObject(name.c_str()));
      if (!hWeight[pid][v]) {
        if (pid == 0) { // grids made before weight_pion was added: pion weight 1 (as before)
          if (v == 0) {
            LOGP(warning, "Weight grid: no weight_pion, pions get weight 1");
          }
        } else {
          LOGP(fatal, "Weight grid: histogram {} missing", name);
        }
      }
    }
  }

  LOGP(info, "PCC weight grid loaded: Nch {}-{}, pT {}-{} GeV/c", hWeight[1][0]->GetXaxis()->GetXmin(),
       hWeight[1][0]->GetXaxis()->GetXmax(), hWeight[1][0]->GetYaxis()->GetXmin(), hWeight[1][0]->GetYaxis()->GetXmax());

  if (enableQAHistos) {
    std::vector<double> ptBinEdges = {0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75,
                                      0.8, 0.85, 0.9, 0.95, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9,
                                      2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.4, 3.6, 3.8, 4.0, 4.5, 5.0, 5.5,
                                      6.0, 6.5, 7.0, 8.0, 9.0, 10.0};
    const AxisSpec ptAxis{ptBinEdges, "#it{p}_{T} (GeV/#it{c})", "pt"};
    const AxisSpec ptAxisPrim{ptBinEdges, "primary #it{p}_{T} (GeV/#it{c})", "pt"};
    const AxisSpec ptAxisSec{ptBinEdges, "secondary #it{p}_{T} (GeV/#it{c})", "pt"};

    const int nBinsMult = maxMult + 1;
    const AxisSpec multAxis = {nBinsMult, -0.5, nBinsMult - 0.5, "#it{N}_{ch}", "mult"};
    const AxisSpec processAxis = {51, -0.5, 50.5, "process", "process"};

    histos.add("multDist_INELg0", "", kTH1D, {multAxis});
    histos.add("multDist_fid", "", kTH1D, {multAxis});
    histos.add("multDist_fidVsINELg0", "", kTH2D, {multAxis, multAxis});

    histos.add("secVsPrimMother/all", "", kTH2D, {ptAxisPrim, ptAxisSec});
    histos.add("secVsPrimMother/pion", "", kTH2D, {ptAxisPrim, ptAxisSec});
    histos.add("secVsPrimMother/kaon", "", kTH2D, {ptAxisPrim, ptAxisSec});
    histos.add("secVsPrimMother/proton", "", kTH2D, {ptAxisPrim, ptAxisSec});
    histos.add("secVsPrimMother/sigma", "", kTH2D, {ptAxisPrim, ptAxisSec});

    histos.add("weight/pion", "", kTProfile, {ptAxis});
    histos.add("weight/kaon", "", kTProfile, {ptAxis});
    histos.add("weight/proton", "", kTProfile, {ptAxis});
    histos.add("weight/sigma", "", kTProfile, {ptAxis});

    histos.add("weight/prim", "", kTProfile, {ptAxis});
    histos.add("weight/secDec", "", kTProfile, {ptAxis});
    histos.add("weight/secMat", "", kTProfile, {ptAxis});

    for (const auto& dir : {std::string("weightSysUp/"), std::string("weightSysDown/")}) {
      for (const auto& sp : {"pion", "kaon", "proton", "sigma", "prim", "secDec", "secMat"}) {
        histos.add((dir + sp).c_str(), "", kTProfile, {ptAxis});
      }
    }

    // weights vs (pt, Nch): x = pt, y = Nch (|eta| < 0.5, as used for the weights); Nch above maxMult -> overflow
    for (const auto& dir : {std::string("weightVsNch/"), std::string("weightSysUpVsNch/"), std::string("weightSysDownVsNch/")}) {
      for (const auto& sp : {"pion", "kaon", "proton", "sigma", "prim", "secDec", "secMat"}) {
        histos.add((dir + sp).c_str(), "", kTProfile2D, {ptAxis, multAxis});
      }
    }
  }
}

std::tuple<float, float, float> ParticleCompositionCorrection::getWeights(aod::McParticles const& particles, aod::McParticles::iterator const& particle, std::map<int32_t, std::tuple<float, float, float>>& storedWeights, float dNdEta)
{
  static const std::tuple<float, float, float> noWeights = {1.f, 1.f, 1.f};

  auto calculateDNNWeight = [this](int absPDGCode, float pt, float dNdEta)
    -> std::tuple<float, float, float, bool> {
    const float particleID = getPID(absPDGCode);
    if (particleID < 0.f) {
      return {1.f, 1.f, 1.f, false};
    }

    const int pid = static_cast<int>(particleID);
    return {lookup(hWeight[pid][0], dNdEta, pt), lookup(hWeight[pid][1], dNdEta, pt),
            lookup(hWeight[pid][2], dNdEta, pt), true};
  };

  if (skipAll || std::abs(particle.eta()) > etaCut || particle.pt() < ptMinCut || particle.pt() > ptMaxCut) {
    return noWeights;
  }

  if (!particle.has_mothers()) {
    return noWeights;
  }

  auto particleMother = particle.mothersIds()[0] - particles.offset();

  // if (particle.producedByGenerator()) {

  if (particleMother == 0. || particleMother == 1. ||
      (particle.isPhysicalPrimary() && skipNonPhysicalPrim)) {

    auto absPDGCode = std::abs(particle.pdgCode());

    if (skipNonPhysicalPrim && !particle.isPhysicalPrimary()) {
      return noWeights;
    }

    auto [weight, weightSysUp, weightSysDown, validPDG] =
      calculateDNNWeight(absPDGCode, particle.pt(), dNdEta);

    std::tuple<float, float, float> weights = {weight, weightSysUp, weightSysDown};

    if (!skipSec && particle.has_daughters()) {
      storedWeights[particle.index()] = weights;
    }

    if (enableQAHistos && particle.isPhysicalPrimary() && std::abs(particle.eta()) < etaCut) {

      if (absPDGCode == PDG_t::kPiPlus) {
        histos.fill(HIST("weight/pion"), particle.pt(), weight);
        histos.fill(HIST("weightSysUp/pion"), particle.pt(), weightSysUp);
        histos.fill(HIST("weightSysDown/pion"), particle.pt(), weightSysDown);
        histos.fill(HIST("weightVsNch/pion"), particle.pt(), dNdEta, weight);
        histos.fill(HIST("weightSysUpVsNch/pion"), particle.pt(), dNdEta, weightSysUp);
        histos.fill(HIST("weightSysDownVsNch/pion"), particle.pt(), dNdEta, weightSysDown);
      }

      if (absPDGCode == PDG_t::kKPlus) {
        histos.fill(HIST("weight/kaon"), particle.pt(), weight);
        histos.fill(HIST("weightSysUp/kaon"), particle.pt(), weightSysUp);
        histos.fill(HIST("weightSysDown/kaon"), particle.pt(), weightSysDown);
        histos.fill(HIST("weightVsNch/kaon"), particle.pt(), dNdEta, weight);
        histos.fill(HIST("weightSysUpVsNch/kaon"), particle.pt(), dNdEta, weightSysUp);
        histos.fill(HIST("weightSysDownVsNch/kaon"), particle.pt(), dNdEta, weightSysDown);

      } else if (absPDGCode == PDG_t::kProton) {
        histos.fill(HIST("weight/proton"), particle.pt(), weight);
        histos.fill(HIST("weightSysUp/proton"), particle.pt(), weightSysUp);
        histos.fill(HIST("weightSysDown/proton"), particle.pt(), weightSysDown);
        histos.fill(HIST("weightVsNch/proton"), particle.pt(), dNdEta, weight);
        histos.fill(HIST("weightSysUpVsNch/proton"), particle.pt(), dNdEta, weightSysUp);
        histos.fill(HIST("weightSysDownVsNch/proton"), particle.pt(), dNdEta, weightSysDown);

      } else if (absPDGCode == PDG_t::kSigmaPlus || absPDGCode == PDG_t::kSigmaMinus) {
        histos.fill(HIST("weight/sigma"), particle.pt(), weight);
        histos.fill(HIST("weightSysUp/sigma"), particle.pt(), weightSysUp);
        histos.fill(HIST("weightSysDown/sigma"), particle.pt(), weightSysDown);
        histos.fill(HIST("weightVsNch/sigma"), particle.pt(), dNdEta, weight);
        histos.fill(HIST("weightSysUpVsNch/sigma"), particle.pt(), dNdEta, weightSysUp);
        histos.fill(HIST("weightSysDownVsNch/sigma"), particle.pt(), dNdEta, weightSysDown);
      }

      histos.fill(HIST("weight/prim"), particle.pt(), weight);
      histos.fill(HIST("weightSysUp/prim"), particle.pt(), weightSysUp);
      histos.fill(HIST("weightSysDown/prim"), particle.pt(), weightSysDown);
      histos.fill(HIST("weightVsNch/prim"), particle.pt(), dNdEta, weight);
      histos.fill(HIST("weightSysUpVsNch/prim"), particle.pt(), dNdEta, weightSysUp);
      histos.fill(HIST("weightSysDownVsNch/prim"), particle.pt(), dNdEta, weightSysDown);
    }

    if (!validPDG) {
      return noWeights;
    }

    return weights;

  } else if (!skipSec) {

    auto refParticleID = particle.index();
    auto pdgParticle = pdg->GetParticle(particle.pdgCode());

    if (!pdgParticle) {
      // LOGP(info, "Unknown PDG code: {}", particle.pdgCode());
      // return noWeights;
    } else {

      if (skipNeutralSec && pdgParticle->Charge() == 0.) {
        return noWeights;
      }
    }

    while (particles.iteratorAt(refParticleID).has_mothers()) {

      auto motherID = particles.iteratorAt(refParticleID).mothersIds()[0] - particles.offset();

      auto mom = particles.iteratorAt(motherID);

      if (!mom.has_mothers()) {
        break;
      }

      refParticleID = motherID;

      if (mom.isPhysicalPrimary() && skipNonPhysicalPrim) {
        break;
      }
    }

    if (refParticleID == 0 || refParticleID == 1) {
      LOGF(error, "GLOBAL MOTHER IS INCIDING PROTON");
    }

    if (!storedWeights.contains(refParticleID)) {

      // Retrieve the reference mother.
      auto refParticle = particles.iteratorAt(refParticleID);

      if (recoverSecWoWeights && (!skipNonPhysicalPrim || refParticle.isPhysicalPrimary())) {

        // Calculate its DNN correction.
        auto [weight, weightSysUp, weightSysDown, validPDG] = calculateDNNWeight(
          std::abs(refParticle.pdgCode()),
          refParticle.pt(),
          dNdEta);

        if (!validPDG) {
          // LOGP(info, "Mom PDG not valid, no weight calculated");
          return noWeights;
        }
        // Store the newly calculated weight
        storedWeights[refParticleID] = {weight, weightSysUp, weightSysDown};

      } else {
        // No weight should be assigned to this reference mother.
        return noWeights;
      }
    }

    if (enableQAHistos) {

      const auto [weight, weightSysUp, weightSysDown] = storedWeights.at(refParticleID);

      if (pdgParticle && pdgParticle->Charge() != 0.) {
        if (particle.getProcess() == TMCProcess::kPDecay || particle.getProcess() == TMCProcess::kPPrimary) {
          histos.fill(HIST("weight/secDec"), particle.pt(), weight);
          histos.fill(HIST("weightSysUp/secDec"), particle.pt(), weightSysUp);
          histos.fill(HIST("weightSysDown/secDec"), particle.pt(), weightSysDown);
          histos.fill(HIST("weightVsNch/secDec"), particle.pt(), dNdEta, weight);
          histos.fill(HIST("weightSysUpVsNch/secDec"), particle.pt(), dNdEta, weightSysUp);
          histos.fill(HIST("weightSysDownVsNch/secDec"), particle.pt(), dNdEta, weightSysDown);

          auto refParticle = particles.iteratorAt(refParticleID);
          auto momCategory = getPID(std::abs(refParticle.pdgCode()));

          histos.fill(HIST("secVsPrimMother/all"), refParticle.pt(), particle.pt());
          if (momCategory == 0.f) {
            histos.fill(HIST("secVsPrimMother/pion"), refParticle.pt(), particle.pt());
          } else if (momCategory == 1.f) {
            histos.fill(HIST("secVsPrimMother/kaon"), refParticle.pt(), particle.pt());
          } else if (momCategory == 2.f) {
            histos.fill(HIST("secVsPrimMother/proton"), refParticle.pt(), particle.pt());
          } else if (momCategory == 3.f) {
            histos.fill(HIST("secVsPrimMother/sigma"), refParticle.pt(), particle.pt());
          }
          // } else if (particle.getProcess() == TMCProcess::kPHInhelastic || particle.getProcess() == TMCProcess::kPHadronic || particle.getProcess() == TMCProcess::kPHElastic) {
        } else {
          histos.fill(HIST("weight/secMat"), particle.pt(), weight);
          histos.fill(HIST("weightSysUp/secMat"), particle.pt(), weightSysUp);
          histos.fill(HIST("weightSysDown/secMat"), particle.pt(), weightSysDown);
          histos.fill(HIST("weightVsNch/secMat"), particle.pt(), dNdEta, weight);
          histos.fill(HIST("weightSysUpVsNch/secMat"), particle.pt(), dNdEta, weightSysUp);
          histos.fill(HIST("weightSysDownVsNch/secMat"), particle.pt(), dNdEta, weightSysDown);
        }
      }
    }

    return storedWeights.at(refParticleID);
  }
  return noWeights;
}

void ParticleCompositionCorrection::process(aod::McCollisions::iterator const&, aod::McParticles const& particles)
{
  // determine dNdEta of the collision
  float dNdEta = 0.f;
  float dNdEtafid = 0.f;

  for (const auto& particle : particles) {

    if (!particle.isPhysicalPrimary()) {
      continue;
    }
    auto pdgParticle = pdg->GetParticle(particle.pdgCode());
    if (!pdgParticle || pdgParticle->Charge() == 0.) {
      continue;
    }
    if (std::abs(particle.eta()) >= etaCut) {
      continue;
    }
    if (std::abs(particle.eta()) < 0.5) { // o2-linter: disable=magic-number (particle density at mid-rapidity)
      ++dNdEta;
    }
    ++dNdEtafid;
  }

  if (dNdEtafid > 0.f) {
    histos.fill(HIST("multDist_INELg0"), dNdEta);
    histos.fill(HIST("multDist_fid"), dNdEtafid);
    histos.fill(HIST("multDist_fidVsINELg0"), dNdEta, dNdEtafid);
  }

  // LOGP(info, "MCB: ------- New event with dNdeta = {} in |eta| < 0.8 -------", dNdEtafid);

  std::map<int32_t, std::tuple<float, float, float>> storedWeights;
  for (const auto& particle : particles) {
    auto [weight, weightSysUp, weightSysDown] = getWeights(particles, particle, storedWeights, dNdEta);
    pccTable(weight, weightSysUp, weightSysDown);
  }
}
