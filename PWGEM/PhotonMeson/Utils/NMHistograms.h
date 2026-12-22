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

/// \file NMHistograms.h
/// \brief utility for mass vs pT histograms mainly
/// \author daiki.sekihata@cern.ch

#ifndef PWGEM_PHOTONMESON_UTILS_NMHISTOGRAMS_H_
#define PWGEM_PHOTONMESON_UTILS_NMHISTOGRAMS_H_

#include "PWGEM/PhotonMeson/Utils/MCUtilities.h"

#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/Concepts.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>

#include <TF1.h>
#include <TH2.h>
#include <TPDGCode.h>
#include <TString.h>

#include <array>
#include <vector>

namespace o2::aod::pwgem::photonmeson::utils::nmhistogram
{
/// \brief Add the pair histograms
/// \param isMC book the MC truth histograms (only mass and pT axes) instead of the same/mixed event histograms
/// \param pairname name of the pair used in the axis titles
/// \param sparseFullAxes data only: add EP, occupancy and z-vertex axes to the same/mixed event histograms
/// \param occBins data only: occupancy bin edges
/// \param epBins data only: event plane bin edges
/// \param vtxBins data only: z-vertex bin edges
inline void addNMHistograms(o2::framework::HistogramRegistry* fRegistry,
                            bool isMC,
                            const char* pairname = "#gamma#gamma",
                            bool sparseFullAxes = false,
                            std::vector<double> const& occBins = {0, 500, 1000, 2000, 3000, 5000, 10000},
                            std::vector<double> const& epBins = {-o2::constants::math::PIHalf, -o2::constants::math::PIQuarter, 0, o2::constants::math::PIQuarter, o2::constants::math::PIHalf},
                            std::vector<double> const& vtxBins = {-10, -8, -6, -4, -2, 0, 2, 4, 6, 8, 10},
                            const int nBinsMass = 400,
                            const std::array<double, 2> massBinRange = {0., 0.8},
                            const bool addEtaPrimeHistos = false)
{
  // !!Don't change pt,eta,y binning. These binnings have to be consistent with binned data at skimming.!!
  std::vector<double> ptbins;
  ptbins.reserve(72);
  for (int i = 0; i < 2; i++) {                // o2-linter: disable=magic-number (just numbers for binning)
    ptbins.emplace_back(0.05 * (i - 0) + 0.0); // from 0 to 0.05 GeV/c, every 0.05 GeV/c
  }
  for (int i = 2; i < 51; i++) {              // o2-linter: disable=magic-number (just numbers for binning)
    ptbins.emplace_back(0.1 * (i - 2) + 0.1); // from 0.1 to 4.9 GeV/c, every 0.1 GeV/c
  }
  for (int i = 51; i < 61; i++) {              // o2-linter: disable=magic-number (just numbers for binning)
    ptbins.emplace_back(0.5 * (i - 51) + 5.0); // from 5 to 9.5 GeV/c, every 0.5 GeV/c
  }
  for (int i = 61; i < 72; i++) {               // o2-linter: disable=magic-number (just numbers for binning)
    ptbins.emplace_back(1.0 * (i - 61) + 10.0); // from 10 to 20 GeV/c, every 1 GeV/c
  }
  const o2::framework::AxisSpec axis_pt{ptbins, Form("p_{T,%s} (GeV/c)", pairname)};
  const o2::framework::AxisSpec axis_mass{nBinsMass, massBinRange[0], massBinRange[1], Form("m_{%s} (GeV/c^{2})", pairname)};
  const o2::framework::AxisSpec axis_occ{occBins, "occupancy"};
  const o2::framework::AxisSpec axis_ep{epBins, "#Psi_{2} (rad)"};
  const o2::framework::AxisSpec axis_vtx{vtxBins, "Z_{vtx} (cm)"};

  if (isMC) {
    fRegistry->add("Pair/Pi0/hs_Primary", "rec. true pi0", o2::framework::HistType::kTHnSparseD, {axis_mass, axis_pt}, true);
    fRegistry->add("Pair/Pi0/hs_FromWD", "rec. true pi0 from weak decay", o2::framework::HistType::kTHnSparseD, {axis_mass, axis_pt}, true);
    fRegistry->add("Pair/Pi0/hs_FromHS", "rec. true pi0 from hadronic shower in material", o2::framework::HistType::kTHnSparseD, {axis_mass, axis_pt}, true);
    fRegistry->add("Pair/Pi0/hs_FromSameGamma", "Two clusters from same gamma that is a pi0 daughter (conversion)", o2::framework::HistType::kTHnSparseD, {axis_mass, axis_pt}, true);
    fRegistry->add("Pair/Eta/hs_Primary", "rec. true eta", o2::framework::HistType::kTHnSparseD, {axis_mass, axis_pt}, true);
    fRegistry->add("Pair/Eta/hs_FromWD", "rec. true eta from weak decay", o2::framework::HistType::kTHnSparseD, {axis_mass, axis_pt}, true);
    fRegistry->add("Pair/Eta/hs_FromHS", "rec. true eta from hadronic shower in material", o2::framework::HistType::kTHnSparseD, {axis_mass, axis_pt}, true);
    fRegistry->add("Pair/Eta/hs_FromSameGamma", "Two clusters from same gamma that is a eta daughter (conversion)", o2::framework::HistType::kTHnSparseD, {axis_mass, axis_pt}, true);

    const o2::framework::AxisSpec axis_rapidity{{0.0, +0.8, +0.9}, "rapidity |y|"};
    fRegistry->add("Generated/Pi0/hPt", "pT;p_{T} (GeV/c)", o2::framework::HistType::kTH1D, {axis_pt}, true);
    fRegistry->add("Generated/Pi0/hPtY", "Generated info", o2::framework::HistType::kTH2D, {axis_pt, axis_rapidity}, true);
    fRegistry->addClone("Generated/Pi0/", "Generated/Eta/");

    fRegistry->get<TH1>(HIST("Generated/Pi0/hPt"))->SetXTitle("p_{T} (GeV/c)");
    fRegistry->get<TH1>(HIST("Generated/Eta/hPt"))->SetXTitle("p_{T} (GeV/c)");
    fRegistry->get<TH2>(HIST("Generated/Pi0/hPtY"))->SetXTitle("p_{T} (GeV/c)");
    fRegistry->get<TH2>(HIST("Generated/Pi0/hPtY"))->SetYTitle("rapidity |y|");
    fRegistry->get<TH2>(HIST("Generated/Eta/hPtY"))->SetXTitle("p_{T} (GeV/c)");
    fRegistry->get<TH2>(HIST("Generated/Eta/hPtY"))->SetYTitle("rapidity |y|");

    if (addEtaPrimeHistos) {
      fRegistry->add("Pair/EtaPrime/hs_Primary", "rec. true eta prime", o2::framework::HistType::kTHnSparseD, {axis_mass, axis_pt}, true);
      fRegistry->add("Pair/EtaPrime/hs_FromWD", "rec. true eta prime from weak decay", o2::framework::HistType::kTHnSparseD, {axis_mass, axis_pt}, true);
      fRegistry->add("Pair/EtaPrime/hs_FromHS", "rec. true eta prime from hadronic shower in material", o2::framework::HistType::kTHnSparseD, {axis_mass, axis_pt}, true);
      fRegistry->add("Pair/EtaPrime/hs_FromSameGamma", "Two clusters from same gamma that is a eta prime daughter (conversion)", o2::framework::HistType::kTHnSparseD, {axis_mass, axis_pt}, true);
      fRegistry->addClone("Generated/Pi0/", "Generated/EtaPrime/");

      fRegistry->get<TH1>(HIST("Generated/EtaPrime/hPt"))->SetXTitle("p_{T} (GeV/c)");
      fRegistry->get<TH2>(HIST("Generated/EtaPrime/hPtY"))->SetXTitle("p_{T} (GeV/c)");
      fRegistry->get<TH2>(HIST("Generated/EtaPrime/hPtY"))->SetYTitle("rapidity |y|");
    }
  } else {
    if (sparseFullAxes) {
      fRegistry->add("Pair/same/hs", "diphoton",
                     o2::framework::HistType::kTHnSparseD,
                     {axis_mass, axis_pt, axis_ep, axis_occ, axis_vtx}, true);
    } else {
      fRegistry->add("Pair/same/hs", "diphoton",
                     o2::framework::HistType::kTHnSparseD,
                     {axis_mass, axis_pt}, true);
    }
    fRegistry->addClone("Pair/same/", "Pair/mix/");
  }
}

template <typename TDiphoton, o2::soa::is_iterator TMCParitlce, o2::soa::is_table TMCParticles, o2::soa::is_table TMCCollisions>
void fillTruePairInfo(o2::framework::HistogramRegistry* fRegistry, TDiphoton const& v12, TMCParitlce const& mcparticle, TMCParticles const& mcparticles, TMCCollisions const&, const TF1* f1fd_k0s_to_pi0 = nullptr, float eventWeight = 1.f)
{
  int pdg = std::abs(mcparticle.pdgCode());
  float weight = eventWeight;
  int motherid_strhad = o2::aod::pwgem::photonmeson::utils::mcutil::IsFromWD(mcparticle.template emmcevent_as<TMCCollisions>(), mcparticle, mcparticles);
  switch (pdg) {
    case PDG_t::kPi0: {
      if (mcparticle.isPhysicalPrimary() || mcparticle.producedByGenerator()) {
        fRegistry->fill(HIST("Pair/Pi0/hs_Primary"), v12.M(), v12.Pt(), weight);
      } else if (motherid_strhad > 0) {
        auto str_had = mcparticles.iteratorAt(motherid_strhad);
        if (std::abs(str_had.pdgCode()) == PDG_t::kK0Short && f1fd_k0s_to_pi0 != nullptr) {
          weight *= f1fd_k0s_to_pi0->Eval(str_had.pt());
        }
        fRegistry->fill(HIST("Pair/Pi0/hs_FromWD"), v12.M(), v12.Pt(), weight);
      } else {
        fRegistry->fill(HIST("Pair/Pi0/hs_FromHS"), v12.M(), v12.Pt(), weight);
      }
      break;
    }
    case constants::physics::kEta: {
      if (mcparticle.isPhysicalPrimary() || mcparticle.producedByGenerator()) {
        fRegistry->fill(HIST("Pair/Eta/hs_Primary"), v12.M(), v12.Pt(), weight);
      } else if (motherid_strhad > 0) {
        fRegistry->fill(HIST("Pair/Eta/hs_FromWD"), v12.M(), v12.Pt(), weight);
      } else {
        fRegistry->fill(HIST("Pair/Eta/hs_FromHS"), v12.M(), v12.Pt(), weight);
      }
      break;
    }
    case constants::physics::kEtaPrime: {
      if (mcparticle.isPhysicalPrimary() || mcparticle.producedByGenerator()) {
        fRegistry->fill(HIST("Pair/EtaPrime/hs_Primary"), v12.M(), v12.Pt(), weight);
      } else if (motherid_strhad > 0) {
        fRegistry->fill(HIST("Pair/EtaPrime/hs_FromWD"), v12.M(), v12.Pt(), weight);
      } else {
        fRegistry->fill(HIST("Pair/EtaPrime/hs_FromHS"), v12.M(), v12.Pt(), weight);
      }
      break;
    }
    default:
      break;
  }
}

} // namespace o2::aod::pwgem::photonmeson::utils::nmhistogram

#endif // PWGEM_PHOTONMESON_UTILS_NMHISTOGRAMS_H_
