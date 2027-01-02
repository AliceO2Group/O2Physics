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

#include "PWGCF/JCorran/Core/FlowJSPCAnalysis.h"

#include <Framework/HistogramRegistry.h>
#include <Framework/Logger.h>

#include <TComplex.h>

#include <array>
#include <cmath>

using namespace o2;
using namespace o2::framework;
using namespace std;

TComplex FlowJSPCAnalysis::q(const int harmN, const int p)
{
  if (!qvecs) {
    return {0., 0.};
  }
  if (harmN >= 0) {
    return qvecs->QvectorQC[harmN][p];
  }
  return TComplex::Conjugate(qvecs->QvectorQC[-harmN][p]);
} // End of Q

TComplex FlowJSPCAnalysis::qSub(const int isub, const int harmN, const int p) const
{
  if (!qvecs || isub < 0 || isub > 1) {
    return {0., 0.};
  }
  if (harmN >= 0) {
    return qvecs->QvectorQCgap[isub][harmN][p];
  }
  return TComplex::Conjugate(qvecs->QvectorQCgap[isub][-harmN][p]);
}

/// \brief Calculate multi-particle correlators using recursion.
/// \param n Number of particles in the correlator.
/// \param harmonic Array of length n of harmonics.
/// \return Complex value of the multiparticle correlator.
/// \note Improved faster version) originally developed by Kristjan Gulbrandsen
/// (gulbrand@nbi.dk).
TComplex FlowJSPCAnalysis::recursion(int n, int* harmonic, int mult, int skip)
{
  int nm1 = n - 1;
  TComplex c(q(harmonic[nm1], mult));
  if (nm1 == 0) {
    return c;
  }
  c *= recursion(nm1, harmonic);
  if (nm1 == skip) {
    return c;
  }

  int multp1 = mult + 1;
  int nm2 = n - 2;
  int counter1 = 0;
  int hhold = harmonic[counter1];
  harmonic[counter1] = harmonic[nm2];
  harmonic[nm2] = hhold + harmonic[nm1];
  TComplex c2(recursion(nm1, harmonic, multp1, nm2));
  int counter2 = n - 3;

  while (counter2 >= skip) {
    harmonic[nm2] = harmonic[counter1];
    harmonic[counter1] = hhold;
    ++counter1;
    hhold = harmonic[counter1];
    harmonic[counter1] = harmonic[nm2];
    harmonic[nm2] = hhold + harmonic[nm1];
    c2 += recursion(nm1, harmonic, multp1, counter2);
    --counter2;
  }
  harmonic[nm2] = harmonic[counter1];
  harmonic[counter1] = hhold;

  if (mult == 1) {
    return c - c2;
  }
  return c - static_cast<double>(mult) * c2;
} // End of recursion

/// Same Gulbrandsen recursion, but using Q-vectors of one eta subevent (gap array).
TComplex FlowJSPCAnalysis::recursionSub(int isub, int n, int* harmonic, int mult, int skip)
{
  int nm1 = n - 1;
  TComplex c(qSub(isub, harmonic[nm1], mult));
  if (nm1 == 0) {
    return c;
  }
  c *= recursionSub(isub, nm1, harmonic);
  if (nm1 == skip) {
    return c;
  }

  int multp1 = mult + 1;
  int nm2 = n - 2;
  int counter1 = 0;
  int hhold = harmonic[counter1];
  harmonic[counter1] = harmonic[nm2];
  harmonic[nm2] = hhold + harmonic[nm1];
  TComplex c2(recursionSub(isub, nm1, harmonic, multp1, nm2));
  int counter2 = n - 3;

  while (counter2 >= skip) {
    harmonic[nm2] = harmonic[counter1];
    harmonic[counter1] = hhold;
    ++counter1;
    hhold = harmonic[counter1];
    harmonic[counter1] = harmonic[nm2];
    harmonic[nm2] = hhold + harmonic[nm1];
    c2 += recursionSub(isub, nm1, harmonic, multp1, counter2);
    --counter2;
  }
  harmonic[nm2] = harmonic[counter1];
  harmonic[counter1] = hhold;

  if (mult == 1) {
    return c - c2;
  }
  return c - static_cast<double>(mult) * c2;
}

bool FlowJSPCAnalysis::regionCorrelator(int isub, int nPart, const int* harmo, TComplex& corr, double& weight)
{
  if (nPart <= 0) {
    corr = {1., 0.};
    weight = 1.;
    return true;
  }
  if (isub < 0 || isub > 1 || nPart > 14) {
    corr = {0., 0.};
    weight = 0.;
    return false;
  }

  std::array<int, 14> harmCopy{};
  for (int i = 0; i < nPart; ++i) {
    harmCopy[i] = harmo[i];
  }

  // Cache D<k> per wing: same idea as fCorrelDenoms in full-event correlation,
  // but indexed by (isub, nPart) because each eta wing has its own multiplicity.
  double& denCached = fCorrelDenomsSub[isub][nPart - 1];
  if (denCached == 0.) {
    std::array<int, 14> harmZero{};
    denCached = recursionSub(isub, nPart, harmZero.data()).Re();
  }
  if (denCached == 0.) {
    corr = {0., 0.};
    weight = 0.;
    return false;
  }

  TComplex num = recursionSub(isub, nPart, harmCopy.data());
  corr = num / denCached;
  weight = denCached;
  return true;
}

namespace
{
constexpr int kNHarmMax = 14;
constexpr int kMaxSeen = 128;

/// Next k-subset of {0,...,n-1} in lexicographic order. c must start as 0,1,...,k-1.
bool nextCombination(int* c, int k, int n)
{
  int i = k - 1;
  while (i >= 0 && c[i] == n - k + i) {
    --i;
  }
  if (i < 0) {
    return false;
  }
  ++c[i];
  for (int j = i + 1; j < k; ++j) {
    c[j] = c[j - 1] + 1;
  }
  return true;
}

void sortHarmonicsInPlace(int* h, int n)
{
  for (int i = 1; i < n; ++i) {
    const int key = h[i];
    int j = i - 1;
    while (j >= 0 && h[j] > key) {
      h[j + 1] = h[j];
      --j;
    }
    h[j + 1] = key;
  }
}

/// Lexicographic compare of two fixed-length int arrays.
int compareHarmArrays(const int* a, const int* b, int n)
{
  for (int i = 0; i < n; ++i) {
    if (a[i] < b[i]) {
      return -1;
    }
    if (a[i] > b[i]) {
      return 1;
    }
  }
  return 0;
}

/// Canonical key for a bipartition: sorted A then sorted B.
/// For balanced splits (nA==nB), order groups so (A,B) <= (B,A) to avoid
/// double-counting complements before the wing-orientation loop.
void makePartitionKey(const int* harmA, int nA, const int* harmB, int nB, int* key)
{
  std::array<int, kNHarmMax> a{};
  std::array<int, kNHarmMax> b{};
  for (int i = 0; i < nA; ++i) {
    a[i] = harmA[i];
  }
  for (int i = 0; i < nB; ++i) {
    b[i] = harmB[i];
  }
  sortHarmonicsInPlace(a.data(), nA);
  sortHarmonicsInPlace(b.data(), nB);

  if (nA == nB && compareHarmArrays(a.data(), b.data(), nA) > 0) {
    for (int i = 0; i < nA; ++i) {
      const int tmp = a[i];
      a[i] = b[i];
      b[i] = tmp;
    }
  }

  for (int i = 0; i < nA; ++i) {
    key[i] = a[i];
  }
  for (int i = 0; i < nB; ++i) {
    key[nA + i] = b[i];
  }
}

bool partitionKeySeen(const int* key, int nKey, const std::array<std::array<int, kNHarmMax>, kMaxSeen>& seen, int nSeen)
{
  for (int s = 0; s < nSeen; ++s) {
    bool same = true;
    for (int i = 0; i < nKey; ++i) {
      if (seen[s][i] != key[i]) {
        same = false;
        break;
      }
    }
    if (same) {
      return true;
    }
  }
  return false;
}
} // namespace

/// Factorized 2-subevent correlator: recursion in each eta wing, then product.
/// Averages over unique harmonic bipartitions (nA|nB with nA=ceil(m/2)) and
/// both wing orientations (a|b, b|a). Repeated groupings from identical
/// harmonics are skipped before recursion to avoid wasted CPU and bias.
void FlowJSPCAnalysis::correlationTwoSub(int c_nPart, const int* harmo, double* correlData)
{
  correlData[0] = 0.;
  correlData[1] = 0.;
  correlData[2] = 0.;

  if (c_nPart < 2 || c_nPart > 14) {
    return;
  }

  const int nA = (c_nPart + 1) / 2;
  const int nB = c_nPart - nA;
  const int nKey = c_nPart;

  // At most C(m,nA) combinations; SPC uses small m. Fixed table for unique keys.
  std::array<std::array<int, kNHarmMax>, kMaxSeen> seenKeys{};
  int nSeen = 0;

  double sumRe = 0.;
  double sumIm = 0.;
  double sumW = 0.;
  int nOk = 0;

  std::array<int, kNHarmMax> choose{};
  for (int i = 0; i < nA; ++i) {
    choose[i] = i;
  }

  bool more = true;
  while (more) {
    std::array<int, kNHarmMax> harmLeft{};
    std::array<int, kNHarmMax> harmRight{};
    std::array<bool, kNHarmMax> inA{};
    for (int i = 0; i < nA; ++i) {
      inA[choose[i]] = true;
      harmLeft[i] = harmo[choose[i]];
    }
    int iR = 0;
    for (int i = 0; i < c_nPart; ++i) {
      if (!inA[i]) {
        harmRight[iR++] = harmo[i];
      }
    }

    std::array<int, kNHarmMax> key{};
    makePartitionKey(harmLeft.data(), nA, harmRight.data(), nB, key.data());
    if (!partitionKeySeen(key.data(), nKey, seenKeys, nSeen)) {
      if (nSeen < kMaxSeen) {
        for (int i = 0; i < nKey; ++i) {
          seenKeys[nSeen][i] = key[i];
        }
        ++nSeen;
      }

      for (int ori = 0; ori < 2; ++ori) {
        const int regLeft = ori;
        const int regRight = 1 - ori;

        TComplex cLeft{0., 0.};
        TComplex cRight{0., 0.};
        double wLeft = 0.;
        double wRight = 0.;
        if (!regionCorrelator(regLeft, nA, harmLeft.data(), cLeft, wLeft)) {
          continue;
        }
        if (!regionCorrelator(regRight, nB, harmRight.data(), cRight, wRight)) {
          continue;
        }

        const TComplex cProd = cLeft * cRight;
        const double wProd = wLeft * wRight;
        sumRe += cProd.Re();
        sumIm += cProd.Im();
        sumW += wProd;
        ++nOk;
      }
    }

    more = nextCombination(choose.data(), nA, c_nPart);
  }

  if (nOk == 0) {
    return;
  }
  correlData[0] = sumRe / static_cast<double>(nOk);
  correlData[1] = sumW / static_cast<double>(nOk);
  correlData[2] = sumIm / static_cast<double>(nOk);
}

void FlowJSPCAnalysis::calculateCorrelators(const int fCentBin)
{
  // Loop over the combinations of harmonics and calculate the corresponding SPC num and den.

  // Declare the arrays to later fill all the needed bins for the correlators
  // and the error terms.
  double* dataCorrelation = new double[3]; // cosine, weight, sine.
  double correlationNum = NAN;
  double weightCorrelationNum = NAN;
  double correlationDenom = NAN;
  double weightCorrelationDenom = NAN;

  for (int i = 0; i < 14; ++i) {
    fCorrelDenoms[i] = 0;
    fCorrelDenomsSub[0][i] = 0;
    fCorrelDenomsSub[1][i] = 0;
  }

  for (int j = 0; j < 12; j++) {
    if (fHarmosArray[j][0] == 0) {
      continue;
    } // Skip null correlator list.

    // Calculate the numerator.
    int hArrayNum[7] = {0};
    for (int iH = 0; iH < 7; iH++) {
      hArrayNum[iH] = fHarmosArray[j][iH + 1];
    }
    correlation(fHarmosArray[j][0], 7, hArrayNum, dataCorrelation);
    correlationNum = dataCorrelation[0];
    weightCorrelationNum = dataCorrelation[1];

    // Calculate the denominator.
    int nPartDen = 2 * fHarmosArray[j][0];
    int hArrayDen[14] = {0};
    for (int iH = 0; iH < 7; iH++) {
      hArrayDen[2 * iH] = hArrayNum[iH];
      hArrayDen[2 * iH + 1] = -1 * hArrayNum[iH];
    }

    correlation(nPartDen, 14, hArrayDen, dataCorrelation);
    correlationDenom = dataCorrelation[0];
    weightCorrelationDenom = dataCorrelation[1];

    // Check if the values are real numbers before filling.
    if (std::isnan(correlationNum) || std::isnan(correlationDenom) || std::isnan(weightCorrelationNum) || std::isnan(weightCorrelationDenom)) {
      continue;
    }

    // Histogram filling
    fillHistograms(fCentBin, j, correlationNum, correlationDenom, weightCorrelationNum, weightCorrelationDenom);
  }

  // Effective multiplicity N_m (arXiv:2606.10258 Eq. IV.2 / manuscript eq:Neff):
  // 1/N_m^{m-1} = sum_i M_m(N_i) N_i^{-(m-1)} / sum_i M_m(N_i),
  // with M_m = N(N-1)...(N-m+1) = fCorrelDenoms[m-1] and N = Re(Q_{0,1}).
  // TProfile stores <N^{-(m-1)}>_comb; invert offline as N_m = content^{-1/(m-1)}.
  // 3SPC → fN3 (m=3); 4SPC → fN4 (m=4).
  // Note: in 2-subevent mode fCorrelDenoms stays zero, so these fills are skipped.
  if (mHistRegistry && qvecs) {
    const double nSel = qvecs->QvectorQC[0][1].Re();
    const float centX = static_cast<float>(fCentBin) + 0.5f;
    if (nSel > 0.0 && std::isfinite(nSel)) {
      if (mWhichSPC == 0 && fCorrelDenoms[2] > 0.0) {
        const double invN3Pow = 1.0 / (nSel * nSel); // N^{-(3-1)}
        mHistRegistry->fill(HIST("fN3"), centX, invN3Pow, fCorrelDenoms[2]);
      } else if (mWhichSPC == 1 && fCorrelDenoms[3] > 0.0) {
        const double invN4Pow = 1.0 / (nSel * nSel * nSel); // N^{-(4-1)}
        mHistRegistry->fill(HIST("fN4"), centX, invN4Pow, fCorrelDenoms[3]);
      }
    }
  }
}

void FlowJSPCAnalysis::fillHistograms(const int fCentBin, int ind, double cNum, double cDenom, double wNum, double wDenom)
{
  switch (fCentBin) {
    case 0: {
      mHistRegistry->fill(HIST(MCentClasses[0]) + HIST("fResults"), 2. * static_cast<float>(ind) + 0.5, cNum, wNum);
      mHistRegistry->fill(HIST(MCentClasses[0]) + HIST("fResults"), 2. * static_cast<float>(ind) + 1.5, cDenom, wDenom);
      mHistRegistry->fill(HIST(MCentClasses[0]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 0.5, cNum * cDenom, wNum * wDenom);
      mHistRegistry->fill(HIST(MCentClasses[0]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 1.5, wNum * wDenom, 1.);
      mHistRegistry->fill(HIST(MCentClasses[0]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 2.5, wNum, 1.);
      mHistRegistry->fill(HIST(MCentClasses[0]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 3.5, wDenom, 1.);
    } break;
    case 1: {
      mHistRegistry->fill(HIST(MCentClasses[1]) + HIST("fResults"), 2. * static_cast<float>(ind) + 0.5, cNum, wNum);
      mHistRegistry->fill(HIST(MCentClasses[1]) + HIST("fResults"), 2. * static_cast<float>(ind) + 1.5, cDenom, wDenom);
      mHistRegistry->fill(HIST(MCentClasses[1]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 0.5, cNum * cDenom, wNum * wDenom);
      mHistRegistry->fill(HIST(MCentClasses[1]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 1.5, wNum * wDenom, 1.);
      mHistRegistry->fill(HIST(MCentClasses[1]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 2.5, wNum, 1.);
      mHistRegistry->fill(HIST(MCentClasses[1]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 3.5, wDenom, 1.);
    } break;
    case 2: {
      mHistRegistry->fill(HIST(MCentClasses[2]) + HIST("fResults"), 2. * static_cast<float>(ind) + 0.5, cNum, wNum);
      mHistRegistry->fill(HIST(MCentClasses[2]) + HIST("fResults"), 2. * static_cast<float>(ind) + 1.5, cDenom, wDenom);
      mHistRegistry->fill(HIST(MCentClasses[2]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 0.5, cNum * cDenom, wNum * wDenom);
      mHistRegistry->fill(HIST(MCentClasses[2]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 1.5, wNum * wDenom, 1.);
      mHistRegistry->fill(HIST(MCentClasses[2]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 2.5, wNum, 1.);
      mHistRegistry->fill(HIST(MCentClasses[2]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 3.5, wDenom, 1.);
    } break;
    case 3: {
      mHistRegistry->fill(HIST(MCentClasses[3]) + HIST("fResults"), 2. * static_cast<float>(ind) + 0.5, cNum, wNum);
      mHistRegistry->fill(HIST(MCentClasses[3]) + HIST("fResults"), 2. * static_cast<float>(ind) + 1.5, cDenom, wDenom);
      mHistRegistry->fill(HIST(MCentClasses[3]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 0.5, cNum * cDenom, wNum * wDenom);
      mHistRegistry->fill(HIST(MCentClasses[3]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 1.5, wNum * wDenom, 1.);
      mHistRegistry->fill(HIST(MCentClasses[3]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 2.5, wNum, 1.);
      mHistRegistry->fill(HIST(MCentClasses[3]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 3.5, wDenom, 1.);
    } break;
    case 4: {
      mHistRegistry->fill(HIST(MCentClasses[4]) + HIST("fResults"), 2. * static_cast<float>(ind) + 0.5, cNum, wNum);
      mHistRegistry->fill(HIST(MCentClasses[4]) + HIST("fResults"), 2. * static_cast<float>(ind) + 1.5, cDenom, wDenom);
      mHistRegistry->fill(HIST(MCentClasses[4]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 0.5, cNum * cDenom, wNum * wDenom);
      mHistRegistry->fill(HIST(MCentClasses[4]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 1.5, wNum * wDenom, 1.);
      mHistRegistry->fill(HIST(MCentClasses[4]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 2.5, wNum, 1.);
      mHistRegistry->fill(HIST(MCentClasses[4]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 3.5, wDenom, 1.);
    } break;
    case 5: {
      mHistRegistry->fill(HIST(MCentClasses[5]) + HIST("fResults"), 2. * static_cast<float>(ind) + 0.5, cNum, wNum);
      mHistRegistry->fill(HIST(MCentClasses[5]) + HIST("fResults"), 2. * static_cast<float>(ind) + 1.5, cDenom, wDenom);
      mHistRegistry->fill(HIST(MCentClasses[5]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 0.5, cNum * cDenom, wNum * wDenom);
      mHistRegistry->fill(HIST(MCentClasses[5]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 1.5, wNum * wDenom, 1.);
      mHistRegistry->fill(HIST(MCentClasses[5]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 2.5, wNum, 1.);
      mHistRegistry->fill(HIST(MCentClasses[5]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 3.5, wDenom, 1.);
    } break;
    case 6: {
      mHistRegistry->fill(HIST(MCentClasses[6]) + HIST("fResults"), 2. * static_cast<float>(ind) + 0.5, cNum, wNum);
      mHistRegistry->fill(HIST(MCentClasses[6]) + HIST("fResults"), 2. * static_cast<float>(ind) + 1.5, cDenom, wDenom);
      mHistRegistry->fill(HIST(MCentClasses[6]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 0.5, cNum * cDenom, wNum * wDenom);
      mHistRegistry->fill(HIST(MCentClasses[6]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 1.5, wNum * wDenom, 1.);
      mHistRegistry->fill(HIST(MCentClasses[6]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 2.5, wNum, 1.);
      mHistRegistry->fill(HIST(MCentClasses[6]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 3.5, wDenom, 1.);
    } break;
    case 7: {
      mHistRegistry->fill(HIST(MCentClasses[7]) + HIST("fResults"), 2. * static_cast<float>(ind) + 0.5, cNum, wNum);
      mHistRegistry->fill(HIST(MCentClasses[7]) + HIST("fResults"), 2. * static_cast<float>(ind) + 1.5, cDenom, wDenom);
      mHistRegistry->fill(HIST(MCentClasses[7]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 0.5, cNum * cDenom, wNum * wDenom);
      mHistRegistry->fill(HIST(MCentClasses[7]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 1.5, wNum * wDenom, 1.);
      mHistRegistry->fill(HIST(MCentClasses[7]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 2.5, wNum, 1.);
      mHistRegistry->fill(HIST(MCentClasses[7]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 3.5, wDenom, 1.);
    } break;
    case 8: {
      mHistRegistry->fill(HIST(MCentClasses[8]) + HIST("fResults"), 2. * static_cast<float>(ind) + 0.5, cNum, wNum);
      mHistRegistry->fill(HIST(MCentClasses[8]) + HIST("fResults"), 2. * static_cast<float>(ind) + 1.5, cDenom, wDenom);
      mHistRegistry->fill(HIST(MCentClasses[8]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 0.5, cNum * cDenom, wNum * wDenom);
      mHistRegistry->fill(HIST(MCentClasses[8]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 1.5, wNum * wDenom, 1.);
      mHistRegistry->fill(HIST(MCentClasses[8]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 2.5, wNum, 1.);
      mHistRegistry->fill(HIST(MCentClasses[8]) + HIST("fCovResults"), 4. * static_cast<float>(ind) + 3.5, wDenom, 1.);
    } break;
    default:
      return;
  }
}

void FlowJSPCAnalysis::fillQAHistograms(const int fCentBin, double phi, double phiWeight)
{
  switch (fCentBin) {
    case 0: {
      mHistRegistry->fill(HIST(MCentClasses[0]) + HIST("phiBefore"), phi);
      mHistRegistry->fill(HIST(MCentClasses[0]) + HIST("phiAfter"), phi, phiWeight);
    } break;
    case 1: {
      mHistRegistry->fill(HIST(MCentClasses[1]) + HIST("phiBefore"), phi);
      mHistRegistry->fill(HIST(MCentClasses[1]) + HIST("phiAfter"), phi, phiWeight);
    } break;
    case 2: {
      mHistRegistry->fill(HIST(MCentClasses[2]) + HIST("phiBefore"), phi);
      mHistRegistry->fill(HIST(MCentClasses[2]) + HIST("phiAfter"), phi, phiWeight);
    } break;
    case 3: {
      mHistRegistry->fill(HIST(MCentClasses[3]) + HIST("phiBefore"), phi);
      mHistRegistry->fill(HIST(MCentClasses[3]) + HIST("phiAfter"), phi, phiWeight);
    } break;
    case 4: {
      mHistRegistry->fill(HIST(MCentClasses[4]) + HIST("phiBefore"), phi);
      mHistRegistry->fill(HIST(MCentClasses[4]) + HIST("phiAfter"), phi, phiWeight);
    } break;
    case 5: {
      mHistRegistry->fill(HIST(MCentClasses[5]) + HIST("phiBefore"), phi);
      mHistRegistry->fill(HIST(MCentClasses[5]) + HIST("phiAfter"), phi, phiWeight);
    } break;
    case 6: {
      mHistRegistry->fill(HIST(MCentClasses[6]) + HIST("phiBefore"), phi);
      mHistRegistry->fill(HIST(MCentClasses[6]) + HIST("phiAfter"), phi, phiWeight);
    } break;
    case 7: {
      mHistRegistry->fill(HIST(MCentClasses[7]) + HIST("phiBefore"), phi);
      mHistRegistry->fill(HIST(MCentClasses[7]) + HIST("phiAfter"), phi, phiWeight);
    } break;
    case 8: {
      mHistRegistry->fill(HIST(MCentClasses[8]) + HIST("phiBefore"), phi);
      mHistRegistry->fill(HIST(MCentClasses[8]) + HIST("phiAfter"), phi, phiWeight);
    } break;
    default:
      return;
  }
}

void FlowJSPCAnalysis::correlation(int c_nPart, int c_nHarmo, int* harmo, double* correlData)
{
  // Calculate the correlators for the provided set of harmonics using Q-vectors.
  // Protection against anisotropic correlators.
  int sumHarmo = 0;
  for (int i = 0; i < c_nHarmo; i++) {
    sumHarmo += harmo[i];
  }
  if (sumHarmo != 0) {
    LOGF(error, "\nOups, this correlator is not isotropic(sum = %d). Bye\n", sumHarmo);
    return;
  }

  if (mUseTwoSubevent) {
    correlationTwoSub(c_nPart, harmo, correlData);
    return;
  }

  switch (c_nPart) {
    case 2: {
      int harmonicsTwoNum[2] = {harmo[0], harmo[1]};
      int harmonicsTwoDen[2] = {0, 0};

      if (fCorrelDenoms[1] == 0.) {
        fCorrelDenoms[1] = recursion(2, harmonicsTwoDen).Re();
      }

      TComplex twoRecursion = recursion(2, harmonicsTwoNum) / fCorrelDenoms[1];

      correlData[0] = twoRecursion.Re(); // <cos(h1*phi1+h2*phi2)>
      correlData[1] = fCorrelDenoms[1];  // weight
      correlData[2] = twoRecursion.Im(); // <sin(h1*phi1+h2*phi2)>
    } break;
    case 3: {
      int harmonicsThreeNum[3] = {harmo[0], harmo[1], harmo[2]};
      int harmonicsThreeDen[3] = {0, 0, 0};

      if (fCorrelDenoms[2] == 0.) {
        fCorrelDenoms[2] = recursion(3, harmonicsThreeDen).Re();
      }

      TComplex threeRecursion = recursion(3, harmonicsThreeNum) / fCorrelDenoms[2];

      correlData[0] = threeRecursion.Re(); // <cos(h1*phi1+h2*phi2+h3*phi3)>
      correlData[1] = fCorrelDenoms[2];    // weight
      correlData[2] = threeRecursion.Im(); // <sin(h1*phi1+h2*phi2+h3*phi3)>
    } break;
    case 4: {
      int harmonicsFourNum[4] = {harmo[0], harmo[1], harmo[2], harmo[3]};
      int harmonicsFourDen[4] = {0, 0, 0, 0};

      if (fCorrelDenoms[3] == 0.) {
        fCorrelDenoms[3] = recursion(4, harmonicsFourDen).Re();
      }

      TComplex fourRecursion = recursion(4, harmonicsFourNum) / fCorrelDenoms[3];

      correlData[0] = fourRecursion.Re(); // <cos(h1*phi1+h2*phi2+h3*phi3+h4*phi4)>
      correlData[1] = fCorrelDenoms[3];   // weight
      correlData[2] = fourRecursion.Im(); // <sin(h1*phi1+h2*phi2+h3*phi3+h4*phi4)>
    } break;
    case 5: {
      int harmonicsFiveNum[5] = {harmo[0], harmo[1], harmo[2], harmo[3], harmo[4]};
      int harmonicsFiveDen[5] = {0, 0, 0, 0, 0};

      if (fCorrelDenoms[4] == 0.) {
        fCorrelDenoms[4] = recursion(5, harmonicsFiveDen).Re();
      }

      TComplex fiveRecursion = recursion(5, harmonicsFiveNum) / fCorrelDenoms[4];

      correlData[0] = fiveRecursion.Re(); // <cos(h1*phi1+h2*phi2+h3*phi3+h4*phi4+h5*phi5)>
      correlData[1] = fCorrelDenoms[4];   // weight
      correlData[2] = fiveRecursion.Im(); // <sin(h1*phi1+h2*phi2+h3*phi3+h4*phi4+h5*phi5)>
    } break;
    case 6: {
      int harmonicsSixNum[6] = {harmo[0], harmo[1], harmo[2], harmo[3], harmo[4], harmo[5]};
      int harmonicsSixDen[6] = {0, 0, 0, 0, 0, 0};

      if (fCorrelDenoms[5] == 0.) {
        fCorrelDenoms[5] = recursion(6, harmonicsSixDen).Re();
      }

      TComplex sixRecursion = recursion(6, harmonicsSixNum) / fCorrelDenoms[5];

      correlData[0] = sixRecursion.Re(); // <cos(h1*phi1+h2*phi2+h3*phi3+h4*phi4+h5*phi5+h6*phi6)>
      correlData[1] = fCorrelDenoms[5];  // weight
      correlData[2] = sixRecursion.Im(); // <sin(h1*phi1+h2*phi2+h3*phi3+h4*phi4+h5*phi5+h6*phi6)>
    } break;
    case 7: {
      int harmonicsSevenNum[7] = {harmo[0], harmo[1], harmo[2], harmo[3], harmo[4], harmo[5], harmo[6]};
      int harmonicsSevenDen[7] = {0, 0, 0, 0, 0, 0, 0};

      if (fCorrelDenoms[6] == 0.) {
        fCorrelDenoms[6] = recursion(7, harmonicsSevenDen).Re();
      }

      TComplex sevenRecursion = recursion(7, harmonicsSevenNum) / fCorrelDenoms[6];

      correlData[0] = sevenRecursion.Re(); // <cos(h1*phi1+h2*phi2+h3*phi3+h4*phi4+h5*phi5+h6*phi6+h7*phi7)>
      correlData[1] = fCorrelDenoms[6];    // weight
      correlData[2] = sevenRecursion.Im(); // <sin(h1*phi1+h2*phi2+h3*phi3+h4*phi4+h5*phi5+h6*phi6+h7*phi7)>
    } break;
    case 8: {
      int harmonicsEightNum[8] = {harmo[0], harmo[1], harmo[2], harmo[3],
                                  harmo[4], harmo[5], harmo[6], harmo[7]};
      int harmonicsEightDen[8] = {0, 0, 0, 0, 0, 0, 0, 0};

      if (fCorrelDenoms[7] == 0.) {
        fCorrelDenoms[7] = recursion(8, harmonicsEightDen).Re();
      }

      TComplex eightRecursion = recursion(8, harmonicsEightNum) / fCorrelDenoms[7];

      correlData[0] = eightRecursion.Re(); // <cos(h1*phi1+h2*phi2+h3*phi3+h4*phi4+h5*phi5+h6*phi6+h7*phi7+h8*phi8)>
      correlData[1] = fCorrelDenoms[7];    // weight
      correlData[2] = eightRecursion.Im(); // <sin(h1*phi1+h2*phi2+h3*phi3+h4*phi4+h5*phi5+h6*phi6+h7*phi7+h8*phi8)>
    } break;
    case 9: {
      int harmonicsNineNum[9] = {harmo[0], harmo[1], harmo[2], harmo[3], harmo[4],
                                 harmo[5], harmo[6], harmo[7], harmo[8]};
      int harmonicsNineDen[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};

      if (fCorrelDenoms[8] == 0.) {
        fCorrelDenoms[8] = recursion(9, harmonicsNineDen).Re();
      }

      TComplex nineRecursion = recursion(9, harmonicsNineNum) / fCorrelDenoms[8];

      correlData[0] = nineRecursion.Re();
      correlData[1] = fCorrelDenoms[8];
      correlData[2] = nineRecursion.Im();
    } break;
    case 10: {
      int harmonicsTenNum[10] = {harmo[0], harmo[1], harmo[2], harmo[3], harmo[4],
                                 harmo[5], harmo[6], harmo[7], harmo[8], harmo[9]};
      int harmonicsTenDen[10] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0};

      if (fCorrelDenoms[9] == 0.) {
        fCorrelDenoms[9] = recursion(10, harmonicsTenDen).Re();
      }

      TComplex tenRecursion = recursion(10, harmonicsTenNum) / fCorrelDenoms[9];

      correlData[0] = tenRecursion.Re();
      correlData[1] = fCorrelDenoms[9];
      correlData[2] = tenRecursion.Im();
    } break;
    case 12: {
      int harmonicsTwelveNum[12] = {harmo[0], harmo[1], harmo[2], harmo[3], harmo[4], harmo[5],
                                    harmo[6], harmo[7], harmo[8], harmo[9], harmo[10], harmo[11]};
      int harmonicsTwelveDen[12] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};

      if (fCorrelDenoms[11] == 0.) {
        fCorrelDenoms[11] = recursion(12, harmonicsTwelveDen).Re();
      }

      TComplex twelveRecursion = recursion(12, harmonicsTwelveNum) / fCorrelDenoms[11];

      correlData[0] = twelveRecursion.Re();
      correlData[1] = fCorrelDenoms[11];
      correlData[2] = twelveRecursion.Im();
    } break;
    case 14: {
      int harmonicsFourteenNum[14] = {harmo[0], harmo[1], harmo[2], harmo[3], harmo[4], harmo[5], harmo[6],
                                      harmo[7], harmo[8], harmo[9], harmo[10], harmo[11], harmo[12], harmo[13]};
      int harmonicsFourteenDen[14] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};

      if (fCorrelDenoms[13] == 0.) {
        fCorrelDenoms[13] = recursion(14, harmonicsFourteenDen).Re();
      }

      TComplex fourteenRecursion = recursion(14, harmonicsFourteenNum) / fCorrelDenoms[13];

      correlData[0] = fourteenRecursion.Re();
      correlData[1] = fCorrelDenoms[13];
      correlData[2] = fourteenRecursion.Im();
    } break;
    default:
      break;
  }
}
int FlowJSPCAnalysis::getCentBin(float cValue)
{
  const float centClasses[] = {0., 1., 2., 5., 10., 20., 30., 40., 50., 60., 70.};
  for (int i = 0; i < 8; i++) {
    if (cValue >= centClasses[i]) {
      continue;
    }
    return i - 1;
  }

  // We went through all centrality edges without returning at all.
  // --> The measured percentile is larger than the final class we consider.
  return -1;
}
