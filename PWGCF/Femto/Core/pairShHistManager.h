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

/// \file pairShHistManager.h
/// \brief histogram manager for the spherical-harmonics decomposition (SHM) of the pair
///        momentum-difference vector
/// \author Anton Riedel, TU München, anton.riedel@tum.de
///
/// NOTE: this header relies on AnalysisDir declared earlier in pairHistManager.h; it is only
/// ever included from there (after that shared section), never on its own.

#ifndef PWGCF_FEMTO_CORE_PAIRSHHISTMANAGER_H_
#define PWGCF_FEMTO_CORE_PAIRSHHISTMANAGER_H_

#include "PWGCF/Femto/Core/femtoMath.h"
#include "PWGCF/Femto/Core/femtoSpherHarMath.h"

#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>

#include <TH1.h>
#include <TH3.h>

#include <complex>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

namespace o2::analysis::femto::pairhistmanager
{

/// Spherical-harmonics (SHM) decomposition of the pair momentum-difference vector: fills
/// Re/Im Y_l^m moments (and, optionally, their covariance and the raw 1D k*/qinv distribution)
/// binned in k*, mult/cent and k_T. Mirrors FemtoUniverse's SH correlation function technique.
template <auto& prefix>
class PairShHistManager
{
 public:
  PairShHistManager() = default;
  ~PairShHistManager() = default;

  // ConfPairBinning supplies the shared axis binnings (shKstar/shCentBins/shKtBins); ConfActivation
  // supplies this submanager's own activation flags and settings (plotSH/shUseCent/shLMax/
  // shFrame/shPlot1D).
  template <typename T1, typename T2>
  void init(o2::framework::HistogramRegistry* registry, T1 const& ConfPairBinning, T2 const& ConfActivation)
  {
    mHistogramRegistry = registry;

    mPlotSH = ConfActivation.plotSH.value;
    if (!mPlotSH) {
      return;
    }

    mShUseCent = ConfActivation.shUseCent.value;
    mShLMax = ConfActivation.shLMax.value;
    mShFrame = ConfActivation.shFrame.value;
    mShPlot1D = ConfActivation.shPlot1D.value;

    mShKstarSpec = {ConfPairBinning.shKstar, "k* (GeV/#it{c})"};
    mYlm.initializeYlms();
    // copy bin edges, stripping the leading VARIABLE_WIDTH (0) marker
    mShCentEdges.assign(ConfPairBinning.shCentBins.value.begin() + 1, ConfPairBinning.shCentBins.value.end());
    mShKtEdges.assign(ConfPairBinning.shKtBins.value.begin() + 1, ConfPairBinning.shKtBins.value.end());
    mShCentSpec = {ConfPairBinning.shCentBins, mShUseCent ? "centrality (%)" : "multiplicity"};
    mShKtSpec = {ConfPairBinning.shKtBins, "k_{T} (GeV/#it{c})"};

    const int nJM = (mShLMax + 1) * (mShLMax + 1);
    const int nCent = static_cast<int>(mShCentEdges.size()) - 1; // n edges -> n - 1 bins
    const int nKt = static_cast<int>(mShKtEdges.size()) - 1;
    mShYlmBuffer.assign(nJM, {});

    mShReal.resize(nJM);
    mShImag.resize(nJM);
    mShCov.resize(nCent);
    mSh1D.resize(nCent);
    mShBinCount.resize(nCent);

    const std::string dir = std::string(prefix) + std::string(AnalysisDir) + "SH/";
    int ihist = 0;
    for (int l = 0; l <= mShLMax; ++l) {
      for (int m = -l; m <= l; ++m) {
        std::string lm = std::to_string(l);
        lm += (m < 0) ? std::to_string(l - m) : std::to_string(m);
        std::string nameRe = dir;
        nameRe += "ReYlm";
        nameRe += lm;
        std::string nameIm = dir;
        nameIm += "ImYlm";
        nameIm += lm;
        // shared "Y_{l}^{m}" suffix for both titles
        std::string ylmLabel = "Y_{";
        ylmLabel += std::to_string(l);
        ylmLabel += "}^{";
        ylmLabel += std::to_string(m);
        ylmLabel += "}";
        std::string titleRe = "Re ";
        titleRe += ylmLabel;
        titleRe += "; k* (GeV/#it{c}); mult/cent; k_{T} (GeV/#it{c})";
        std::string titleIm = "Im ";
        titleIm += ylmLabel;
        titleIm += "; k* (GeV/#it{c}); mult/cent; k_{T} (GeV/#it{c})";
        mShReal[ihist] = mHistogramRegistry->add<TH3>(nameRe.c_str(), titleRe.c_str(), o2::framework::kTH3D, {mShKstarSpec, mShCentSpec, mShKtSpec});
        mShImag[ihist] = mHistogramRegistry->add<TH3>(nameIm.c_str(), titleIm.c_str(), o2::framework::kTH3D, {mShKstarSpec, mShCentSpec, mShKtSpec});
        mShReal[ihist]->Sumw2();
        mShImag[ihist]->Sumw2();
        ++ihist;
      }
    }

    const int nAxisLM = 2 * nJM;
    const o2::framework::AxisSpec covLmAxis{nAxisLM, -0.5, static_cast<double>(nAxisLM) - 0.5, "l,m #times (re,im)"};

    for (int iCent = 0; iCent < nCent; ++iCent) {
      mShCov[iCent].resize(nKt);
      mSh1D[iCent].resize(nKt);
      mShBinCount[iCent].resize(nKt);
      // name suffix: mult_{low}_{high}
      std::string centSuffix = "_mult_";
      centSuffix += std::to_string(static_cast<int>(mShCentEdges[iCent]));
      centSuffix += "_";
      centSuffix += std::to_string(static_cast<int>(mShCentEdges[iCent + 1]));
      for (int iKt = 0; iKt < nKt; ++iKt) {
        // name suffix: _mult_{low}_{high}_kT_{low*100}_{high*100}
        std::string cellSuffix = centSuffix;
        cellSuffix += "_kT_";
        cellSuffix += std::to_string(static_cast<int>(mShKtEdges[iKt] * 100.0));
        cellSuffix += "_";
        cellSuffix += std::to_string(static_cast<int>(mShKtEdges[iKt + 1] * 100.0));

        // SH covariance TH3D
        std::string nameCov = dir;
        nameCov += "Cov";
        nameCov += cellSuffix;
        mShCov[iCent][iKt] = mHistogramRegistry->add<TH3>(nameCov.c_str(), "SH covariance; k* (GeV/#it{c}); l,m; l,m", o2::framework::kTH3D, {mShKstarSpec, covLmAxis, covLmAxis});
        mShCov[iCent][iKt]->Sumw2();

        if (mShPlot1D) {
          std::string nameBinCount = dir;
          nameBinCount += "BinCount";
          nameBinCount += cellSuffix;
          mShBinCount[iCent][iKt] = mHistogramRegistry->add<TH1>(nameBinCount.c_str(), "SH bin occupancy; k* (GeV/#it{c}); Entries", o2::framework::kTH1D, {mShKstarSpec});

          std::string name1D = dir;
          name1D += "h1D";
          name1D += cellSuffix;
          mSh1D[iCent][iKt] = mHistogramRegistry->add<TH1>(name1D.c_str(), "1D distribution; k* (GeV/#it{c}); Entries", o2::framework::kTH1D, {mShKstarSpec});
          mSh1D[iCent][iKt]->Sumw2();
        }
      }
    }
  }

  /// whether the parent needs to compute the SH kinematics for this pair
  [[nodiscard]] bool plotSH() const { return mPlotSH; }
  /// reference frame/variable for the SH decomposition, needed by the parent to compute
  /// shKv/shOut/shSide/shLong via femtomath::computeShKinematics()
  [[nodiscard]] int shFrame() const { return mShFrame; }

  // kstar, kt, mult, cent: common pair-level scalars; shKv/shOut/shSide/shLong: SH kinematics,
  // computed by the parent PairHistManager (via femtomath::computeShKinematics(), using
  // shFrame()) -- only meaningful if plotSH() is true
  void fill(float kstar, float kt, float mult, float cent, float shKv, float shOut, float shSide, float shLong)
  {
    if (!mPlotSH) {
      return;
    }
    const float shCentValue = mShUseCent ? cent : mult;
    const int iCent = femtomath::findShBin(shCentValue, mShCentEdges);
    const int iKt = femtomath::findShBin(kt, mShKtEdges);
    if (iCent < 0 || iKt < 0) {
      return;
    }
    mYlm.doYlmUpToL(mShLMax, shOut, shSide, shLong, mShYlmBuffer.data());
    for (std::size_t i = 0; i < mShYlmBuffer.size(); ++i) {
      mShReal[i]->Fill(shKv, shCentValue, kt, std::real(mShYlmBuffer[i]));
      mShImag[i]->Fill(shKv, shCentValue, kt, -std::imag(mShYlmBuffer[i]));
    }
    // covariance: outer product of the (re, -im) Ylm vector packed on 2*nJM axes
    // (each Ylm contributes two consecutive axis bins: even = real, odd = -imag)
    static constexpr int ComponentsPerLM = 2;
    const int nAxisLM = ComponentsPerLM * static_cast<int>(mShYlmBuffer.size());
    for (int iz = 0; iz < nAxisLM; ++iz) {
      const double vz = (iz % ComponentsPerLM == 0) ? std::real(mShYlmBuffer[iz / ComponentsPerLM]) : -std::imag(mShYlmBuffer[iz / ComponentsPerLM]);
      for (int ip = 0; ip < nAxisLM; ++ip) {
        const double vp = (ip % ComponentsPerLM == 0) ? std::real(mShYlmBuffer[ip / ComponentsPerLM]) : -std::imag(mShYlmBuffer[ip / ComponentsPerLM]);
        mShCov[iCent][iKt]->Fill(shKv, static_cast<double>(iz), static_cast<double>(ip), vz * vp);
      }
    }

    if (mShPlot1D) {
      mShBinCount[iCent][iKt]->Fill(shKv, 1.0);
      // FemtoUniverse h1D = f3d[0]: qinv (=2k*) for identical-LCMS, else k*.
      const float sh1DValue = (mShFrame == femtomath::ShFrameLcmsIdentical) ? (2.0f * kstar) : kstar;
      mSh1D[iCent][iKt]->Fill(sh1DValue);
    }
  }

 private:
  o2::framework::HistogramRegistry* mHistogramRegistry = nullptr;

  bool mPlotSH = false;
  bool mShUseCent = false;
  int mShLMax = 1;
  int mShFrame = 0;

  o2::framework::AxisSpec mShKstarSpec{{60, 0.0f, 0.3f}, "k* (GeV/#it{c})"}; // set in init()
  o2::framework::AxisSpec mShCentSpec{{1, 0.0f, 200.0f}, "mult/cent"};
  o2::framework::AxisSpec mShKtSpec{{3, 0.1f, 0.4f}, "k_{T} (GeV/#it{c})"};

  // SH histograms per [ihist] (ihist = l*(l+1)+m); TH3: k* on X, mult/cent on Y, kT on Z
  std::vector<std::shared_ptr<TH3>> mShReal;
  std::vector<std::shared_ptr<TH3>> mShImag;
  // SH covariance matrix per [iCent][iKt]; TH3d: k* on X, 2*nJM (l,m x re/im)
  std::vector<std::vector<std::shared_ptr<TH3>>> mShCov;
  bool mShPlot1D = false;
  std::vector<std::vector<std::shared_ptr<TH1>>> mSh1D;
  std::vector<std::vector<std::shared_ptr<TH1>>> mShBinCount;
  std::vector<std::complex<double>> mShYlmBuffer; // reused, allocated once
  std::vector<double> mShCentEdges;
  std::vector<double> mShKtEdges;

  o2::analysis::femto::SpherHarMath mYlm{};
};

} // namespace o2::analysis::femto::pairhistmanager
#endif // PWGCF_FEMTO_CORE_PAIRSHHISTMANAGER_H_
