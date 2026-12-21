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

#include "Tools/ML/model.h"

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

#include <TMCProcess.h>
#include <TPDGCode.h>

#include <cstdint>
#include <cstdlib>
#include <map>
#include <string>
#include <tuple>
#include <vector>

// #include "Framework/Logger.h"

using namespace o2;
using namespace o2::framework;
using namespace o2::ml;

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

  Configurable<std::string> ccdbBasePath{"ccdbBasePath", "/Users/m/mcalmonb/", "ccdb directory contianing the particle fraction networks"};
  Configurable<std::string> modelPathData{"modelPathData", "PCC/data/pp", "Path to the .onnx file containing the particle fractions in data"};
  Configurable<std::string> modelPathMC{"modelPathMC", "PCC/pythia/pp", "Path to the .onnx file containing the particle fractions in MC"};

  OnnxModel particleFractionsData;
  OnnxModel particleFractionsMC;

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
  if (!ccdbBasePath.value.empty()) {
    // ccdbApi.init("http://ccdb-test.cern.ch:8080");
    ccdbApi.init("http://alice-ccdb.cern.ch");
    static const int64_t dummyTimeStamp = 2;
    if (!ccdbApi.retrieveBlob(ccdbBasePath.value + modelPathData.value, modelPathData.value, {}, dummyTimeStamp, false, "ParticleFractions_data.onnx") || !ccdbApi.retrieveBlob(ccdbBasePath.value + modelPathMC.value, modelPathMC.value, {}, dummyTimeStamp, false, "ParticleFractions_pythia.onnx")) {
      LOGP(fatal, "Could not download particle fraction networks!");
    }
  }

  particleFractionsData.initModel(modelPathData.value + "/ParticleFractions_data.onnx", true);
  particleFractionsMC.initModel(modelPathMC.value + "/ParticleFractions_pythia.onnx", true);

  if (enableQAHistos) {
    std::vector<double> ptBinEdges = {0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75,
                                      0.8, 0.85, 0.9, 0.95, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9,
                                      2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.4, 3.6, 3.8, 4.0, 4.5, 5.0, 5.5,
                                      6.0, 6.5, 7.0, 8.0, 9.0, 10.0};
    const AxisSpec ptAxis{ptBinEdges, "#it{p}_{T} (GeV/#it{c})", "pt"};

    const int nBinsMult = maxMult + 1;
    const AxisSpec multAxis = {nBinsMult, -0.5, nBinsMult - 0.5, "#it{N}_{ch}", "mult"};
    const AxisSpec processAxis = {51, -0.5, 50.5, "process", "process"};

    histos.add("multDist_INELg0", "", kTH1D, {multAxis});
    histos.add("multDist_fid", "", kTH1D, {multAxis});
    histos.add("multDist_fidVsINELg0", "", kTH2D, {multAxis, multAxis});

    histos.add("frac/data/kaon", "", kTProfile, {ptAxis});
    histos.add("frac/data/proton", "", kTProfile, {ptAxis});
    histos.add("frac/data/sigma", "", kTProfile, {ptAxis});

    histos.addClone("frac/data/", "frac/mc/");

    histos.add("weight/kaon", "", kTProfile, {ptAxis});
    histos.add("weight/proton", "", kTProfile, {ptAxis});
    histos.add("weight/sigma", "", kTProfile, {ptAxis});

    histos.add("weight/prim", "", kTProfile, {ptAxis});
    histos.add("weight/secDec", "", kTProfile, {ptAxis});
    histos.add("weight/secMat", "", kTProfile, {ptAxis});
  }
}

std::tuple<float, float, float> ParticleCompositionCorrection::getWeights(aod::McParticles const& particles, aod::McParticles::iterator const& particle, std::map<int32_t, std::tuple<float, float, float>>& storedWeights, float dNdEta)
{
  static const std::tuple<float, float, float> noWeights = {1.f, 1.f, 1.f};

  auto calculateDNNWeight = [this](int absPDGCode, float pt, float dNdEta)
    -> std::tuple<float, float, float, bool> {
    // int absPDGCode = std::abs(pdgCode);

    // translate abs PDG code to PID variable of neural networks (0: pion, 1: kaon, 2: proton, 3: sigma)

    static constexpr int kXi0PDG = 3322;

    static const std::map<int, float> mapPID = {
      {PDG_t::kPiPlus, 0.f},
      {PDG_t::kPi0, 0.f},
      {PDG_t::kKPlus, 1.f},
      {PDG_t::kK0Short, 1.f},
      {PDG_t::kK0Long, 1.f},
      {PDG_t::kProton, 2.f},
      {PDG_t::kNeutron, 2.f},
      {PDG_t::kSigmaPlus, 3.f},
      {PDG_t::kSigmaMinus, 3.f},
      {PDG_t::kLambda0, 3.f},
      {PDG_t::kSigma0, 3.f},
      {PDG_t::kXiMinus, 3.f},
      {kXi0PDG, 3.f}, // Xi0
      {PDG_t::kOmegaMinus, 3.f},
      // TODO: potentially extend by eta/omega/rho/phi/Delta...
      // pdg codes defined in AliceO2/Common/Constants/include/CommonConstants/PhysicsConstants.h
      // e.g. o2::constants::physics::Pdg::kEta
    };

    if (auto iterMapPID = mapPID.find(absPDGCode);
        iterMapPID != mapPID.end() && absPDGCode != PDG_t::kPiPlus && absPDGCode != PDG_t::kPi0) {

      float particleID = iterMapPID->second;

      std::vector<std::vector<float>> input = {
        {dNdEta}, {pt}, {particleID}};

      float fracData = particleFractionsData.evalModel(input)[0];
      float fracMC = particleFractionsMC.evalModel(input)[0];

      float weight = (fracMC != 0.f) ? fracData / fracMC : 1.f;

      return {weight, fracData, fracMC, true};
    }

    // PDG code not found
    return {1.f, 1.f, 1.f, false};
  };

  // static constexpr int kXi0PDG = 3322;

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

    /* if (absPDGCode == PDG_t::kPiPlus || absPDGCode == PDG_t::kPi0) {
      return noWeights;
    }*/

    if (skipNonPhysicalPrim && !particle.isPhysicalPrimary()) {
      return noWeights;
    }

    /* // translate abs PDG code to PID variable of neural networks (0: pion, 1: kaon, 2: proton, 3: sigma)

    static const std::map<int, float> mapPID = {
      {PDG_t::kPiPlus, 0.f},
      {PDG_t::kPi0, 0.f},
      {PDG_t::kKPlus, 1.f},
      {PDG_t::kK0Short, 1.f},
      {PDG_t::kK0Long, 1.f},
      {PDG_t::kProton, 2.f},
      {PDG_t::kNeutron, 2.f},
      {PDG_t::kSigmaPlus, 3.f},
      {PDG_t::kSigmaMinus, 3.f},
      {PDG_t::kLambda0, 3.f},
      {PDG_t::kSigma0, 3.f},
      {PDG_t::kXiMinus, 3.f},
      {kXi0PDG, 3.f}, // Xi0
      {PDG_t::kOmegaMinus, 3.f},
      // TODO: potentially extend by eta/omega/rho/phi/Delta...
      // pdg codes defined in AliceO2/Common/Constants/include/CommonConstants/PhysicsConstants.h
      // e.g. o2::constants::physics::Pdg::kEta
    };

    if (auto iterMapPID = mapPID.find(absPDGCode); iterMapPID != mapPID.end()) {

      // calculate particle fractions and corresponding weight for given reference particle
      std::vector<std::vector<float>> input = {{dNdEta}, {particle.pt()}, {iterMapPID->second}};

      float fracData = particleFractionsData.evalModel(input)[0];
      float fracMC = particleFractionsMC.evalModel(input)[0];

      float weight = (fracMC != 0.f) ? fracData / fracMC : 1.f;
      std::tuple<float, float, float> weights = {weight, weight, weight};
      if (!skipSec && particle.has_daughters()) {
        storedWeights[particle.index()] = weights;
      }
      if (enableQAHistos && particle.isPhysicalPrimary() && std::abs(particle.eta()) < etaCut) {
        if (iterMapPID->first == PDG_t::kKPlus) {
          histos.fill(HIST("frac/data/kaon"), particle.pt(), fracData);
          histos.fill(HIST("frac/mc/kaon"), particle.pt(), fracMC);
          histos.fill(HIST("weight/kaon"), particle.pt(), weight);
        }
        if (iterMapPID->first == PDG_t::kProton) {
          histos.fill(HIST("frac/data/proton"), particle.pt(), fracData);
          histos.fill(HIST("frac/mc/proton"), particle.pt(), fracMC);
          histos.fill(HIST("weight/proton"), particle.pt(), weight);
        }
        if (iterMapPID->first == PDG_t::kSigmaPlus || iterMapPID->first == PDG_t::kSigmaMinus) {
          histos.fill(HIST("frac/data/sigma"), particle.pt(), fracData);
          histos.fill(HIST("frac/mc/sigma"), particle.pt(), fracMC);
          histos.fill(HIST("weight/sigma"), particle.pt(), weight);
        }

        histos.fill(HIST("weight/prim"), particle.pt(), weight);
      }

      return weights;
    } */

    auto [weight, fracData, fracMC, validPDG] =
      calculateDNNWeight(absPDGCode, particle.pt(), dNdEta);

    std::tuple<float, float, float> weights = {weight, weight, weight};

    if (!skipSec && particle.has_daughters()) {
      storedWeights[particle.index()] = weights;
    }

    if (enableQAHistos && particle.isPhysicalPrimary() && std::abs(particle.eta()) < etaCut) {

      if (absPDGCode == PDG_t::kKPlus) {
        histos.fill(HIST("frac/data/kaon"), particle.pt(), fracData);
        histos.fill(HIST("frac/mc/kaon"), particle.pt(), fracMC);
        histos.fill(HIST("weight/kaon"), particle.pt(), weight);

      } else if (absPDGCode == PDG_t::kProton) {
        histos.fill(HIST("frac/data/proton"), particle.pt(), fracData);
        histos.fill(HIST("frac/mc/proton"), particle.pt(), fracMC);
        histos.fill(HIST("weight/proton"), particle.pt(), weight);

      } else if (absPDGCode == PDG_t::kSigmaPlus || particle.pdgCode() == PDG_t::kSigmaMinus) {
        histos.fill(HIST("frac/data/sigma"), particle.pt(), fracData);
        histos.fill(HIST("frac/mc/sigma"), particle.pt(), fracMC);
        histos.fill(HIST("weight/sigma"), particle.pt(), weight);
      }

      histos.fill(HIST("weight/prim"), particle.pt(), weight);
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
    // LOGP(info, "This secondary survived all cuts, PDG: ",particle.pdgCode());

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

    /* if (!storedWeights.contains(refParticleID)) {
      // LOGP(info, "MCB:   no ref stored for mom {}, PDG: {}!!", particles.iteratorAt(refParticleID).index(),particles.iteratorAt(refParticleID).pdgCode());
      return noWeights;
    } */

    if (!storedWeights.contains(refParticleID)) {

      // LOGP(info, "No weight stored for this secondary's mom");

      // Retrieve the reference mother.
      auto refParticle = particles.iteratorAt(refParticleID);

      if (recoverSecWoWeights && (!skipNonPhysicalPrim || refParticle.isPhysicalPrimary())) {

        // Calculate its DNN correction.
        auto result = calculateDNNWeight(
          std::abs(refParticle.pdgCode()),
          refParticle.pt(),
          dNdEta);

        float weight = std::get<0>(result);
        bool validPDG = std::get<3>(result);

        if (!validPDG) {
          // LOGP(info, "Mom PDG not valid, no weight calculated");
          return noWeights;
        }
        /* else {
            if (weight == 1.f) {
                LOGP(info, "Mom PDG valid, but weight is 1!");
            } else {
                LOGP(info, "We have saved the secondary! Weight = {}", weight);
            }
        } */

        // Store the newly calculated weight.
        storedWeights[refParticleID] = {weight, weight, weight};

      } else {
        // No weight should be assigned to this reference mother.
        return noWeights;
      }
    }

    if (enableQAHistos) {

      float weight = get<0>(storedWeights.at(refParticleID));

      if (pdgParticle && pdgParticle->Charge() != 0.) {
        if (particle.getProcess() == TMCProcess::kPDecay || particle.getProcess() == TMCProcess::kPPrimary) {
          histos.fill(HIST("weight/secDec"), particle.pt(), weight);
          // } else if (particle.getProcess() == TMCProcess::kPHInhelastic || particle.getProcess() == TMCProcess::kPHadronic || particle.getProcess() == TMCProcess::kPHElastic) {
        } else {
          histos.fill(HIST("weight/secMat"), particle.pt(), weight);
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
