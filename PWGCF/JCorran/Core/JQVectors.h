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
/// \author Dong Jo Kim (djkim@jyu.fi)
/// \author Jasper Parkkila (jparkkil@cern.ch)
/// \since Sep 2022

#ifndef PWGCF_JCORRAN_CORE_JQVECTORS_H_
#define PWGCF_JCORRAN_CORE_JQVECTORS_H_

#include <TMath.h>

#include <RtypesCore.h>

#include <algorithm>
#include <cstdint>
#include <experimental/type_traits>
#include <type_traits>

template <class Q, UInt_t nh, UInt_t nk>
class JQVectorsGapBase
{
 public:
  JQVectorsGapBase() = default;
  virtual ~JQVectorsGapBase() = default;
  Q QvectorQCgap[2][nh][nk];
};

class JQVectorsEmptyBase
{
 public:
  //
};

template <class Q, UInt_t nh, UInt_t nk, bool gap>
class JQVectors : public std::conditional_t<gap, JQVectorsGapBase<Q, nh, nk>, JQVectorsEmptyBase>
{
 public:
  JQVectors() = default;
  ~JQVectors() = default;

  template <class T>
  using hasWeightNUA = decltype(std::declval<T&>().weightNUA());
  template <class T>
  using hasWeightEff = decltype(std::declval<T&>().weightEff());
  template <class T>
  using hasInvMass = decltype(std::declval<T&>().invMass());

  template <class JInputClass>
  inline void Calculate(JInputClass& inputInst, float etamin, float etamax, float massMin = 0.0f, float massMax = 999.9f,
                        uint32_t nhUse = nh, uint32_t nkUse = nk)
  {
    // nhUse/nkUse limit the filled (harmonic, power) grid. Defaults keep the full template size.
    const uint32_t nH = std::min(nhUse, nh);
    const uint32_t nK = std::min(nkUse, nk);

    // calculate Q-vector for QC method ( no subgroup )
    for (UInt_t ih = 0; ih < nH; ++ih) {
      for (UInt_t ik = 0; ik < nK; ++ik) {
        QvectorQC[ih][ik] = Q(0, 0);
        if constexpr (gap) {
          for (UInt_t isub = 0; isub < 2; ++isub)
            this->QvectorQCgap[isub][ih][ik] = Q(0, 0);
        }
      }
    }
    for (auto const& track : inputInst) {
      if (track.eta() < -etamax || track.eta() > etamax)
        continue;
      using JInputClassIter = typename JInputClass::iterator;
      if constexpr (std::experimental::is_detected<hasInvMass, const JInputClassIter>::value) {
        if (track.invMass() < massMin || track.invMass() >= massMax)
          continue;
      }

      UInt_t isub = static_cast<UInt_t>(track.eta() > 0.0);
      const Double_t phi = track.phi();
      const Double_t c1 = TMath::Cos(phi);
      const Double_t s1 = TMath::Sin(phi);
      Double_t cn = 1.0; // cos(ih * phi), ih = 0
      Double_t sn = 0.0; // sin(ih * phi)
      for (UInt_t ih = 0; ih < nH; ++ih) {
        Double_t tf = 1.0;
        for (UInt_t ik = 0; ik < nK; ++ik) {
          Q q(tf * cn, tf * sn);
          QvectorQC[ih][ik] += q;

          if constexpr (gap) {
            if (TMath::Abs(track.eta()) > etamin)
              this->QvectorQCgap[isub][ih][ik] += q;
          }

          if constexpr (std::experimental::is_detected<hasWeightNUA, const JInputClassIter>::value)
            tf /= track.weightNUA();
          if constexpr (std::experimental::is_detected<hasWeightEff, const JInputClassIter>::value)
            tf *= track.weightEff();
        }
        const Double_t cnNext = cn * c1 - sn * s1;
        const Double_t snNext = cn * s1 + sn * c1;
        cn = cnNext;
        sn = snNext;
      }
    }
  }
  Q QvectorQC[nh][nk];
};

#endif // PWGCF_JCORRAN_CORE_JQVECTORS_H_
