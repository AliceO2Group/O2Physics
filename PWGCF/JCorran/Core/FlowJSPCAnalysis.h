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

// \brief   Calculation class for the SPC-related analyses.
// \author  Maxim Virta (maxim.virta@cern.fi), Cindy Mordasini (cindy.mordasini@cern.ch)

#ifndef PWGCF_JCORRAN_CORE_FLOWJSPCANALYSIS_H_
#define PWGCF_JCORRAN_CORE_FLOWJSPCANALYSIS_H_

#include "PWGCF/JCorran/Core/JQVectors.h"

#include <CommonConstants/MathConstants.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/Logger.h>

#include <TComplex.h>
#include <TString.h>

#include <sys/types.h>

#include <Rtypes.h>

#include <cstdint>
#include <cstring>
#include <string_view>
#include <vector>

class FlowJSPCAnalysis
{
 public:
  FlowJSPCAnalysis() = default;

  void setHistRegistry(o2::framework::HistogramRegistry* histReg) { mHistRegistry = histReg; }
  int getCentBin(float cValue);

  /// Gap-enabled Q-vectors: QvectorQC (full) + QvectorQCgap[2] (eta < 0 / eta > 0).
  using JQVectorsT = JQVectors<TComplex, 113, 15, true>;
  /// Fill-grid size for Q_{n,p}: (v8 * nPartDen)+1 harmonics, nPartDen+1 powers.
  static constexpr uint32_t Nh3p = 49; // 3-particle SPC, 6-particle denominator
  static constexpr uint32_t Nk3p = 7;
  static constexpr uint32_t Nh4p = 65; // 4-particle SPC, 8-particle denominator
  static constexpr uint32_t Nk4p = 9;
  static constexpr uint32_t NhFull = 113;
  static constexpr uint32_t NkFull = 15;
  void qVectorGrid(int whichSPC, uint32_t& nhUse, uint32_t& nkUse)
  {
    mWhichSPC = whichSPC;
    if (whichSPC == 0) {
      nhUse = Nh3p;
      nkUse = Nk3p;
    } else if (whichSPC == 1) {
      nhUse = Nh4p;
      nkUse = Nk4p;
    } else {
      nhUse = NhFull;
      nkUse = NkFull;
    }
  }
  inline void setQvectors(const JQVectorsT* _qvecs) { qvecs = _qvecs; }
  inline void setUseTwoSubevent(bool useTwoSub) { mUseTwoSubevent = useTwoSub; }
  inline bool useTwoSubevent() const { return mUseTwoSubevent; }

  void correlation(int c_nPart, int c_nHarmo, int* harmo, double* correlData);
  /// 2-sub: average unique harmonic bipartitions + wing swap; skip duplicate groupings.
  void correlationTwoSub(int c_nPart, const int* harmo, double* correlData);
  void calculateCorrelators(const int fCentBin);
  void fillHistograms(const int fCentBin, int ind, double cNum, double cDenom, double wNum, double wDenom);
  void fillQAHistograms(const int fCentBin, double phi, double phiWeight);
  TComplex recursion(int n, int* harmonic, int mult = 1, int skip = 0);
  TComplex recursionSub(int isub, int n, int* harmonic, int mult = 1, int skip = 0);
  TComplex q(const int harmN, const int p);
  TComplex qSub(const int isub, const int harmN, const int p) const;
  bool regionCorrelator(int isub, int nPart, const int* harmo, TComplex& corr, double& weight);

  void createHistos()
  {
    if (!mHistRegistry) {
      LOGF(error, "QA histogram registry missing. Quitting...");
      return;
    }
    mHistRegistry->add("FullCentrality", "FullCentrality", o2::framework::HistType::kTH1D, {{100, 0., 100.}}, true);
    // Filled only in 2-subevent mode after both eta wings pass cfgSubMultMin.
    mHistRegistry->add("FullCentralityTwoSub", "Events accepted for 2-subevent SPC", o2::framework::HistType::kTH1D, {{100, 0., 100.}}, true);
    // Stores <N^{-(m-1)}>_comb = 1/N_m^{m-1} (arXiv:2606.10258 Eq. IV.2).
    // Invert offline: N_m = content^{-1/(m-1)}. Weight is M_m.
    mHistRegistry->add("fN3", "1/N_{3}^{2};centrality class;1/N_{3}^{2}", {o2::framework::HistType::kTProfile, {{9, 0., 9.}}}, true);
    mHistRegistry->add("fN4", "1/N_{4}^{3};centrality class;1/N_{4}^{3}", {o2::framework::HistType::kTProfile, {{9, 0., 9.}}}, true);
    mHistRegistry->add("Centrality_0/fResults", "Numerators and denominators", {o2::framework::HistType::kTProfile, {{24, 0., 24.}}}, true);
    mHistRegistry->add("Centrality_0/fCovResults", "Covariance N*D", {o2::framework::HistType::kTProfile, {{48, 0., 48.}}}, true);
    mHistRegistry->add("Centrality_0/phiBefore", "Phi before", {o2::framework::HistType::kTH1D, {{100, 0., o2::constants::math::TwoPI}}}, true);
    mHistRegistry->add("Centrality_0/phiAfter", "Phi after", {o2::framework::HistType::kTH1D, {{100, 0., o2::constants::math::TwoPI}}}, true);

    for (uint i = 1; i < 9; i++) {
      mHistRegistry->addClone("Centrality_0/", Form("Centrality_%u/", i));
    }
  }

  void setCorrSet(int obsInd, int const harmo[8])
  {
    for (int i = 0; i < 8; i++) {
      fHarmosArray[obsInd][i] = harmo[i];
    }
  }
  void setFullCorrSet(int const harmo[12][8])
  {
    memcpy(fHarmosArray, harmo, sizeof(int) * 12 * 8);
  }

  static constexpr std::string_view MCentClasses[] = {
    "Centrality_0/",
    "Centrality_1/",
    "Centrality_2/",
    "Centrality_3/",
    "Centrality_4/",
    "Centrality_5/",
    "Centrality_6/",
    "Centrality_7/",
    "Centrality_8/"};

 private:
  const int mNqHarmos = 113; ///< Highest harmo for Q(n,p): (v8*14part)+1.
  const int mNqPowers = 15;  ///< Max power for Q(n,p): 14part+1.
  const JQVectorsT* qvecs = nullptr;
  bool mUseTwoSubevent = false;

  o2::framework::HistogramRegistry* mHistRegistry = nullptr;

  int fHarmosArray[12][8] = {{0}};

  double fCorrelDenoms[14] = {0};
  double fCorrelDenomsSub[2][14] = {{0}}; ///< 2-subevent D<k> cache per wing (isub, k-1).
  int mWhichSPC = 0;

  ClassDefNV(FlowJSPCAnalysis, 2);
};
#endif // PWGCF_JCORRAN_CORE_FLOWJSPCANALYSIS_H_
