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

/// \file HfHelper.h
/// \brief Class with helper functions for HF analyses
///
/// \author Vít Kučera <vit.kucera@cern.ch>, Inha University

#ifndef PWGHF_CORE_HFHELPER_H_
#define PWGHF_CORE_HFHELPER_H_

#include "PWGHF/Utils/utilsAnalysis.h"

#include "Common/Core/RecoDecay.h"
#include "Common/Core/TrackSelectorPID.h"

#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>

#include <Math/GenVector/Boost.h>
#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>

#include <array>
#include <cmath>
#include <vector>

template <typename T>
concept IsB0ToDstarPiChannel = requires(T candidate) {
  candidate.prongD0Id();
};

struct HfHelper {                  // test test
  HfHelper() = delete; // Prevent instances.

  // 2-prong

  // D0(bar) → π± K∓

  template <typename T>
  static auto ctD0(const T& candidate)
  {
    return candidate.ct(o2::constants::physics::MassD0);
  }

  template <typename T>
  static auto yD0(const T& candidate)
  {
    return candidate.y(o2::constants::physics::MassD0);
  }

  template <typename T>
  static auto eD0(const T& candidate)
  {
    return candidate.e(o2::constants::physics::MassD0);
  }

  template <typename T>
  static auto invMassD0ToPiK(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassPiPlus, o2::constants::physics::MassKPlus});
  }

  template <typename T>
  static auto invMassD0barToKPi(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassKPlus, o2::constants::physics::MassPiPlus});
  }

  template <typename T>
  static auto cosThetaStarD0(const T& candidate)
  {
    return candidate.cosThetaStar(std::array{o2::constants::physics::MassPiPlus, o2::constants::physics::MassKPlus}, o2::constants::physics::MassD0, 1);
  }

  template <typename T>
  static auto cosThetaStarD0bar(const T& candidate)
  {
    return candidate.cosThetaStar(std::array{o2::constants::physics::MassKPlus, o2::constants::physics::MassPiPlus}, o2::constants::physics::MassD0, 0);
  }

  // J/ψ

  template <typename T>
  static auto ctJpsi(const T& candidate)
  {
    return candidate.ct(o2::constants::physics::MassJPsi);
  }

  template <typename T>
  static auto yJpsi(const T& candidate)
  {
    return candidate.y(o2::constants::physics::MassJPsi);
  }

  template <typename T>
  static auto eJpsi(const T& candidate)
  {
    return candidate.e(o2::constants::physics::MassJPsi);
  }

  // J/ψ → e+ e−
  template <typename T>
  static auto invMassJpsiToEE(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassElectron, o2::constants::physics::MassElectron});
  }
  // J/ψ → μ+ μ−

  template <typename T>
  static auto invMassJpsiToMuMu(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassMuonPlus, o2::constants::physics::MassMuonMinus});
  }

  // hf_cand_casc

  template <typename T>
  static auto invMassLcToK0sP(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassProton, o2::constants::physics::MassK0Short}); // first daughter is bachelor
  }

  template <typename T>
  static auto invMassGammaToEE(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassElectron, o2::constants::physics::MassElectron});
  }

  template <typename T>
  static auto ctV0K0s(const T& candidate)
  {
    return candidate.ctV0(o2::constants::physics::MassK0Short);
  }

  template <typename T>
  static auto ctV0Lambda(const T& candidate)
  {
    return candidate.ctV0(o2::constants::physics::MassLambda0);
  }

  // B± → D0bar(D0) π±

  template <typename T>
  static auto ctBplus(const T& candidate)
  {
    return candidate.ct(o2::constants::physics::MassBPlus);
  }

  template <typename T>
  static auto yBplus(const T& candidate)
  {
    return candidate.y(o2::constants::physics::MassBPlus);
  }

  template <typename T>
  static auto eBplus(const T& candidate)
  {
    return candidate.e(o2::constants::physics::MassBPlus);
  }

  template <typename T>
  static auto invMassBplusToD0Pi(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassD0, o2::constants::physics::MassPiPlus});
  }

  template <typename T>
  static auto invMassBplusToJpsiK(const T& candidate, const bool useJpsiPdgMass)
  {
    auto const pVecMuPos = candidate.pVectorProng0();
    auto const pVecMuNeg = candidate.pVectorProng1();
    auto const pVecKa = candidate.pVectorProng2();
    if (useJpsiPdgMass) {
      return RecoDecay::m(std::array{RecoDecay::pVec(pVecMuPos, pVecMuNeg), pVecKa},
                          std::array{o2::constants::physics::MassJPsi, o2::constants::physics::MassKPlus});
    }
    // Do not use PDG mass for J/psi
    return RecoDecay::m(std::array{pVecMuPos, pVecMuNeg, pVecKa},
                        std::array{o2::constants::physics::MassMuon, o2::constants::physics::MassMuon, o2::constants::physics::MassKPlus});
  }

  template <typename T>
  static auto cosThetaStarBplus(const T& candidate)
  {
    return candidate.cosThetaStar(std::array{o2::constants::physics::MassD0, o2::constants::physics::MassPiPlus}, o2::constants::physics::MassBPlus, 1);
  }

  // 3-prong

  // D± → π± K∓ π±

  template <typename T>
  static auto ctDplus(const T& candidate)
  {
    return candidate.ct(o2::constants::physics::MassDPlus);
  }

  template <typename T>
  static auto yDplus(const T& candidate)
  {
    return candidate.y(o2::constants::physics::MassDPlus);
  }

  template <typename T>
  static auto eDplus(const T& candidate)
  {
    return candidate.e(o2::constants::physics::MassDPlus);
  }

  template <typename T>
  static auto invMassDplusToPiKPi(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassPiPlus, o2::constants::physics::MassKPlus, o2::constants::physics::MassPiPlus});
  }

  template <typename T>
  static auto invMassDplusToPiKPi(const T& pVec0, const T& pVec1, const T& pVec2)
  {
    return RecoDecay::m(std::array{pVec0, pVec1, pVec2},
                        std::array{o2::constants::physics::MassPiPlus, o2::constants::physics::MassKPlus, o2::constants::physics::MassPiPlus});
  }

  // Ds± → K± K∓ π±

  template <typename T>
  static auto ctDs(const T& candidate)
  {
    return candidate.ct(o2::constants::physics::MassDS);
  }

  template <typename T>
  static auto yDs(const T& candidate)
  {
    return candidate.y(o2::constants::physics::MassDS);
  }

  template <typename T>
  static auto eDs(const T& candidate)
  {
    return candidate.e(o2::constants::physics::MassDS);
  }

  template <typename T>
  static auto invMassDsToKKPi(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassKPlus, o2::constants::physics::MassKPlus, o2::constants::physics::MassPiPlus});
  }

  template <typename T>
  static auto invMassDsToPiKK(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassPiPlus, o2::constants::physics::MassKPlus, o2::constants::physics::MassKPlus});
  }

  template <typename T>
  static auto massKKPairDsToKKPi(const T& candidate)
  {
    return RecoDecay::m(std::array{candidate.pVectorProng0(), candidate.pVectorProng1()}, std::array{o2::constants::physics::MassKPlus, o2::constants::physics::MassKPlus});
  }

  template <typename T>
  static auto massKKPairDsToPiKK(const T& candidate)
  {
    return RecoDecay::m(std::array{candidate.pVectorProng1(), candidate.pVectorProng2()}, std::array{o2::constants::physics::MassKPlus, o2::constants::physics::MassKPlus});
  }

  template <typename T>
  static auto massKFirstPiPairDsToKKPi(const T& candidate)
  {
    return RecoDecay::m(std::array{candidate.pVectorProng0(), candidate.pVectorProng2()}, std::array{o2::constants::physics::MassKPlus, o2::constants::physics::MassPiPlus});
  }

  template <typename T>
  static auto massKFirstPiPairDsToPiKK(const T& candidate)
  {
    return RecoDecay::m(std::array{candidate.pVectorProng0(), candidate.pVectorProng2()}, std::array{o2::constants::physics::MassPiPlus, o2::constants::physics::MassKPlus});
  }

  template <typename T>
  static auto massKSecondPiPairDsToKKPi(const T& candidate)
  {
    return RecoDecay::m(std::array{candidate.pVectorProng1(), candidate.pVectorProng2()}, std::array{o2::constants::physics::MassKPlus, o2::constants::physics::MassPiPlus});
  }

  template <typename T>
  static auto massKSecondPiPairDsToPiKK(const T& candidate)
  {
    return RecoDecay::m(std::array{candidate.pVectorProng0(), candidate.pVectorProng1()}, std::array{o2::constants::physics::MassPiPlus, o2::constants::physics::MassKPlus});
  }

  template <typename T>
  static auto deltaMassPhiDsToKKPi(const T& candidate)
  {
    return std::abs(massKKPairDsToKKPi(candidate) - o2::constants::physics::MassPhi);
  }

  template <typename T>
  static auto deltaMassPhiDsToPiKK(const T& candidate)
  {
    return std::abs(massKKPairDsToPiKK(candidate) - o2::constants::physics::MassPhi);
  }

  /// Calculate the cosine of the angle between two particles in the rest frame of two particles
  /// \param candidate Candidate with three prongs
  /// \param massHypo mass array of the three prongs in the order of prong0, prong1, prong2
  /// \param prong0ForRestFrame index of the first prong to define the rest frame (0, 1, or 2)
  /// \param prong1ForRestFrame index of the second prong to define the rest frame (0, 1, or 2)
  /// \return cosine of the angle between the two particles in the rest frame of two particles
  template <typename T>
  static auto cosABInRestFrame(const T& candidate, std::array<double, 3> massHypo, int prong0ForRestFrame, int prong1ForRestFrame)
  {
    // Ported from AliAODRecoDecayHF3Prong::CosPiKPhiRFrame
    std::array<float, 3> momProng0{};
    std::array<float, 3> momProng1{};
    std::array<float, 3> momProng2{};

    momProng0 = candidate.pVectorProng0();
    momProng1 = candidate.pVectorProng1();
    momProng2 = candidate.pVectorProng2();

    auto prongForAngle = 3 - prong0ForRestFrame - prong1ForRestFrame;
    ROOT::Math::PxPyPzMVector const vecProng0(momProng0[0], momProng0[1], momProng0[2], massHypo[0]);
    ROOT::Math::PxPyPzMVector const vecProng1(momProng1[0], momProng1[1], momProng1[2], massHypo[1]);
    ROOT::Math::PxPyPzMVector const vecProng2(momProng2[0], momProng2[1], momProng2[2], massHypo[2]);
    std::array<ROOT::Math::PxPyPzMVector, 3> vecProngs{vecProng0, vecProng1, vecProng2};
    ROOT::Math::PxPyPzMVector const vecRestFrame = vecProngs[prong0ForRestFrame] + vecProngs[prong1ForRestFrame];

    ROOT::Math::Boost const boostToPhiRestFrame(vecRestFrame.BoostToCM());
    auto momProng0ForAngle = boostToPhiRestFrame(vecProngs[prongForAngle]).Vect();
    auto momProng1ForAngle = boostToPhiRestFrame(vecProngs[prong1ForRestFrame]).Vect();

    return momProng0ForAngle.Dot(momProng1ForAngle) / std::sqrt(momProng0ForAngle.Mag2() * momProng1ForAngle.Mag2());
  }

  template <typename T>
  static auto cos3PiKDsToKKPi(const T& candidate)
  {
    auto cosPiK = cosABInRestFrame(candidate, std::array{o2::constants::physics::MassKPlus, o2::constants::physics::MassKPlus, o2::constants::physics::MassPiPlus}, 0, 1);
    return cosPiK * cosPiK * cosPiK;
  }

  template <typename T>
  static auto absCos3PiKDsToKKPi(const T& candidate)
  {
    return std::abs(cos3PiKDsToKKPi(candidate));
  }

  template <typename T>
  static auto cos3PiKDsToPiKK(const T& candidate)
  {
    auto cosPiK = cosABInRestFrame(candidate, std::array{o2::constants::physics::MassPiPlus, o2::constants::physics::MassKPlus, o2::constants::physics::MassKPlus}, 1, 2);
    return cosPiK * cosPiK * cosPiK;
  }

  template <typename T>
  static auto absCos3PiKDsToPiKK(const T& candidate)
  {
    return std::abs(cos3PiKDsToPiKK(candidate));
  }

  template <typename T>
  static auto cos3MuKBpToMuMuK(const T& candidate)
  {
    auto cosMuK = cosABInRestFrame(candidate, std::array{o2::constants::physics::MassMuon, o2::constants::physics::MassMuon, o2::constants::physics::MassKPlus}, 0, 1);
    return cosMuK * cosMuK * cosMuK;
  }

  template <typename T>
  static auto absCos3MuKBpToMuMuK(const T& candidate)
  {
    return std::abs(cos3MuKBpToMuMuK(candidate));
  }

  template <typename T>
  static auto cos3MuKBpToKMuMu(const T& candidate)
  {
    auto cosMuK = cosABInRestFrame(candidate, std::array{o2::constants::physics::MassKPlus, o2::constants::physics::MassMuon, o2::constants::physics::MassMuon}, 1, 2);
    return cosMuK * cosMuK * cosMuK;
  }

  template <typename T>
  static auto absCos3MuKBpToKMuMu(const T& candidate)
  {
    return std::abs(cos3MuKBpToKMuMu(candidate));
  }

  // Λc± → p± K∓ π±

  template <typename T>
  static auto ctLc(const T& candidate)
  {
    return candidate.ct(o2::constants::physics::MassLambdaCPlus);
  }

  template <typename T>
  static auto yLc(const T& candidate)
  {
    return candidate.y(o2::constants::physics::MassLambdaCPlus);
  }

  template <typename T>
  static auto eLc(const T& candidate)
  {
    return candidate.e(o2::constants::physics::MassLambdaCPlus);
  }

  template <typename T>
  static auto invMassLcToPKPi(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassProton, o2::constants::physics::MassKPlus, o2::constants::physics::MassPiPlus});
  }

  template <typename T>
  static auto invMassLcToPiKP(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassPiPlus, o2::constants::physics::MassKPlus, o2::constants::physics::MassProton});
  }

  template <typename T>
  static auto invMassKPiPairLcToPKPi(const T& candidate)
  {
    return RecoDecay::m(std::array{candidate.pVectorProng1(), candidate.pVectorProng2()}, std::array{o2::constants::physics::MassKPlus, o2::constants::physics::MassPiPlus});
  }

  template <typename T>
  static auto invMassKPiPairLcToPiKP(const T& candidate)
  {
    return RecoDecay::m(std::array{candidate.pVectorProng1(), candidate.pVectorProng0()}, std::array{o2::constants::physics::MassKPlus, o2::constants::physics::MassPiPlus});
  }

  template <typename T>
  static auto invMassPKPairLcToPKPi(const T& candidate)
  {
    return RecoDecay::m(std::array{candidate.pVectorProng0(), candidate.pVectorProng1()}, std::array{o2::constants::physics::MassProton, o2::constants::physics::MassKPlus});
  }

  template <typename T>
  static auto invMassPKPairLcToPiKP(const T& candidate)
  {
    return RecoDecay::m(std::array{candidate.pVectorProng2(), candidate.pVectorProng1()}, std::array{o2::constants::physics::MassProton, o2::constants::physics::MassKPlus});
  }

  template <typename T>
  static auto invMassPPiPairLcToPKPi(const T& candidate)
  {
    return RecoDecay::m(std::array{candidate.pVectorProng0(), candidate.pVectorProng2()}, std::array{o2::constants::physics::MassProton, o2::constants::physics::MassPiPlus});
  }

  template <typename T>
  static auto invMassPPiPairLcToPiKP(const T& candidate)
  {
    return RecoDecay::m(std::array{candidate.pVectorProng2(), candidate.pVectorProng0()}, std::array{o2::constants::physics::MassProton, o2::constants::physics::MassPiPlus});
  }

  // Cd± → De± K∓ π±

  template <typename T>
  static auto invMassCdToDeKPi(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassDeuteron, o2::constants::physics::MassKPlus, o2::constants::physics::MassPiPlus});
  }

  template <typename T>
  static auto invMassCdToPiKDe(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassPiPlus, o2::constants::physics::MassKPlus, o2::constants::physics::MassDeuteron});
  }

  // Ξc± → p± K∓ π±

  template <typename T>
  static auto ctXic(const T& candidate)
  {
    return candidate.ct(o2::constants::physics::MassXiCPlus);
  }

  template <typename T>
  static auto yXic(const T& candidate)
  {
    return candidate.y(o2::constants::physics::MassXiCPlus);
  }

  template <typename T>
  static auto eXic(const T& candidate)
  {
    return candidate.e(o2::constants::physics::MassXiCPlus);
  }

  template <typename T>
  static auto invMassXicToPKPi(const T& candidate)
  {
    return invMassLcToPKPi(candidate);
  }

  template <typename T>
  static auto invMassXicToPiKP(const T& candidate)
  {
    return invMassLcToPiKP(candidate);
  }

  // hf_cand_casc_lf_2prong

  template <typename T>
  static auto invMassXiczeroToXiPi(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassXiMinus, o2::constants::physics::MassPiPlus});
  }

  template <typename T>
  static auto invMassOmegaczeroToXiPi(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassXiMinus, o2::constants::physics::MassPiPlus});
  }

  template <typename T>
  static auto invMassOmegaczeroToOmegaPi(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassOmegaMinus, o2::constants::physics::MassPiPlus});
  }

  template <typename T>
  static auto invMassOmegaczeroToOmegaK(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassOmegaMinus, o2::constants::physics::MassKPlus});
  }

  template <typename T>
  static auto yXiczero(const T& candidate)
  {
    return candidate.y(o2::constants::physics::MassXiC0);
  }

  template <typename T>
  static auto eXiczero(const T& candidate)
  {
    return candidate.e(o2::constants::physics::MassXiC0);
  }

  template <typename T>
  static auto ctXiczero(const T& candidate)
  {
    return candidate.ct(o2::constants::physics::MassXiC0);
  }

  template <typename T>
  static auto cosThetaStarXiczeroToXiPi(const T& candidate)
  {
    return candidate.cosThetaStar(std::array{o2::constants::physics::MassXiMinus, o2::constants::physics::MassPiPlus}, o2::constants::physics::MassXiC0, 1);
  }

  template <typename T>
  static auto yOmegaczero(const T& candidate)
  {
    return candidate.y(o2::constants::physics::MassOmegaC0);
  }

  template <typename T>
  static auto eOmegaczero(const T& candidate)
  {
    return candidate.e(o2::constants::physics::MassOmegaC0);
  }

  template <typename T>
  static auto ctOmegaczero(const T& candidate)
  {
    return candidate.ct(o2::constants::physics::MassOmegaC0);
  }

  template <typename T>
  static auto cosThetaStarOmegaczeroToXiPi(const T& candidate)
  {
    return candidate.cosThetaStar(std::array{o2::constants::physics::MassXiMinus, o2::constants::physics::MassPiPlus}, o2::constants::physics::MassOmegaC0, 1);
  }

  template <typename T>
  static auto cosThetaStarOmegaczeroToOmegaPi(const T& candidate)
  {
    return candidate.cosThetaStar(std::array{o2::constants::physics::MassOmegaMinus, o2::constants::physics::MassPiPlus}, o2::constants::physics::MassOmegaC0, 1);
  }

  template <typename T>
  static auto cosThetaStarOmegaczeroToOmegaK(const T& candidate)
  {
    return candidate.cosThetaStar(std::array{o2::constants::physics::MassOmegaMinus, o2::constants::physics::MassKPlus}, o2::constants::physics::MassOmegaC0, 1);
  }

  // hf_cand_casc_lf_3prong

  template <typename T>
  static auto invMassXicplusToXiPiPi(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassXiMinus, o2::constants::physics::MassPiPlus, o2::constants::physics::MassPiPlus});
  }

  // hf_cand_x

  // X → Jpsi π+ π-
  template <typename T>
  static auto ctX(const T& candidate)
  {
    return candidate.ct(o2::constants::physics::MassX3872);
  }

  template <typename T>
  static auto yX(const T& candidate)
  {
    return candidate.y(o2::constants::physics::MassX3872);
  }

  template <typename T>
  static auto eX(const T& candidate)
  {
    return candidate.e(o2::constants::physics::MassX3872);
  }

  template <typename T>
  static auto invMassXToJpsiPiPi(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassJPsi, o2::constants::physics::MassPiPlus, o2::constants::physics::MassPiPlus});
  }

  /// Difference between the X mass and the sum of the J/psi and di-pion masses
  template <typename T>
  static auto qX(const T& candidate)
  {
    auto piVec1 = std::array{candidate.pxProng1(), candidate.pyProng1(), candidate.pzProng1()};
    auto piVec2 = std::array{candidate.pxProng2(), candidate.pyProng2(), candidate.pzProng2()};

    auto arrayMomenta = std::array{piVec1, piVec2};
    double massPiPi = RecoDecay::m(arrayMomenta, std::array{o2::constants::physics::MassPiPlus, o2::constants::physics::MassPiPlus});

    double massJpsiPiPi = invMassXToJpsiPiPi(candidate);
    return std::abs(massJpsiPiPi - o2::constants::physics::MassJPsi - massPiPi);
  }

  /// Angular difference between the J/psi and the pion
  template <typename T>
  static auto dRX(const T& candidate, int numPi)
  {
    double etaJpsi = RecoDecay::eta(std::array{candidate.pxProng0(), candidate.pyProng0(), candidate.pzProng0()});
    double phiJpsi = RecoDecay::phi(candidate.pxProng0(), candidate.pyProng0());

    double etaPi{}, phiPi{};

    if (numPi <= 1) {
      etaPi = RecoDecay::eta(std::array{candidate.pxProng1(), candidate.pyProng1(), candidate.pzProng1()});
      phiPi = RecoDecay::phi(candidate.pxProng1(), candidate.pyProng1());
    } else {
      etaPi = RecoDecay::eta(std::array{candidate.pxProng2(), candidate.pyProng2(), candidate.pzProng2()});
      phiPi = RecoDecay::phi(candidate.pxProng2(), candidate.pyProng2());
    }

    double const deltaEta = etaJpsi - etaPi;
    double const deltaPhi = RecoDecay::constrainAngle(phiJpsi - phiPi, -o2::constants::math::PI);

    return RecoDecay::sqrtSumOfSquares(deltaEta, deltaPhi);
  }

  /// Difference in pT between the two pions
  template <typename T>
  static auto balancePtPionsX(const T& candidate)
  {
    double ptPi1 = RecoDecay::pt(candidate.pxProng1(), candidate.pyProng1());
    double ptPi2 = RecoDecay::pt(candidate.pxProng2(), candidate.pyProng2());
    return std::abs(ptPi1 - ptPi2) / (ptPi1 + ptPi2);
  }

  // Ξcc±± → p± K∓ π± π±

  template <typename T>
  static auto ctXicc(const T& candidate)
  {
    return candidate.ct(o2::constants::physics::MassXiCCPlusPlus);
  }

  template <typename T>
  static auto yXicc(const T& candidate)
  {
    return candidate.y(o2::constants::physics::MassXiCCPlusPlus);
  }

  template <typename T>
  static auto eXicc(const T& candidate)
  {
    return candidate.e(o2::constants::physics::MassXiCCPlusPlus);
  }

  template <typename T>
  static auto invMassXiccToXicPi(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassXiCPlus, o2::constants::physics::MassPiPlus});
  }

  // chic → Jpsi gamma

  template <typename T>
  static auto ctChic(const T& candidate)
  {
    return candidate.ct(o2::constants::physics::MassChiC1);
  }

  template <typename T>
  static auto yChic(const T& candidate)
  {
    return candidate.y(o2::constants::physics::MassChiC1);
  }

  template <typename T>
  static auto eChic(const T& candidate)
  {
    return candidate.e(o2::constants::physics::MassChiC1);
  }
  template <typename T>
  static auto invMassChicToJpsiGamma(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassJPsi, 0.});
  }

  // Λb → Λc+ π- → p K- π+ π-

  template <typename T>
  static auto ctLb(const T& candidate)
  {
    return candidate.ct(o2::constants::physics::MassLambdaB0);
  }

  template <typename T>
  static auto yLb(const T& candidate)
  {
    return candidate.y(o2::constants::physics::MassLambdaB0);
  }

  template <typename T>
  static auto eLb(const T& candidate)
  {
    return candidate.e(o2::constants::physics::MassLambdaB0);
  }
  template <typename T>
  static auto invMassLbToLcPi(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassLambdaCPlus, o2::constants::physics::MassPiPlus});
  }

  // B0(B0bar) → D∓ π±

  template <typename T>
  static auto ctB0(const T& candidate)
  {
    return candidate.ct(o2::constants::physics::MassB0);
  }

  template <typename T>
  static auto yB0(const T& candidate)
  {
    return candidate.y(o2::constants::physics::MassB0);
  }

  template <typename T>
  static auto eB0(const T& candidate)
  {
    return candidate.e(o2::constants::physics::MassB0);
  }

  template <typename T>
  static auto invMassB0ToDPi(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassDMinus, o2::constants::physics::MassPiPlus});
  }

  template <IsB0ToDstarPiChannel T>
  static auto invMassB0ToDPi(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassD0, o2::constants::physics::MassPiPlus, o2::constants::physics::MassPiPlus});
  }

  template <typename T>
  static auto invMassB0ToJpsiK0Star(const T& candidate, const bool useJpsiPdgMass, const bool useK0StarPdgMass, bool k0StarToKPi = true)
  {
    auto const pVecMuPos = candidate.pVectorProng0();
    auto const pVecMuNeg = candidate.pVectorProng1();
    auto const pVecLfTrack0 = candidate.pVectorProng2();
    auto const pVecLfTrack1 = candidate.pVectorProng3();
    if (useJpsiPdgMass && useK0StarPdgMass) {
      return RecoDecay::m(std::array{RecoDecay::pVec(pVecMuPos, pVecMuNeg), RecoDecay::pVec(pVecLfTrack0, pVecLfTrack1)},
                          std::array{o2::constants::physics::MassJPsi, o2::constants::physics::MassK0Star892});
    }
    if (useJpsiPdgMass && !useK0StarPdgMass) {
      if (k0StarToKPi) {
        return RecoDecay::m(std::array{RecoDecay::pVec(pVecMuPos, pVecMuNeg), pVecLfTrack0, pVecLfTrack1},
                            std::array{o2::constants::physics::MassJPsi, o2::constants::physics::MassKPlus, o2::constants::physics::MassPiPlus});
      }
      return RecoDecay::m(std::array{RecoDecay::pVec(pVecMuPos, pVecMuNeg), pVecLfTrack0, pVecLfTrack1},
                          std::array{o2::constants::physics::MassJPsi, o2::constants::physics::MassPiPlus, o2::constants::physics::MassKPlus});
    }
    if (!useJpsiPdgMass && useK0StarPdgMass) {
      return RecoDecay::m(std::array{pVecMuPos, pVecMuNeg, RecoDecay::pVec(pVecLfTrack0, pVecLfTrack1)},
                          std::array{o2::constants::physics::MassMuon, o2::constants::physics::MassMuon, o2::constants::physics::MassK0Star892});
    }
    // Do not use PDG mass for either J/psi or K*0
    if (k0StarToKPi) {
      return RecoDecay::m(std::array{pVecMuPos, pVecMuNeg, pVecLfTrack0, pVecLfTrack1},
                          std::array{o2::constants::physics::MassMuon, o2::constants::physics::MassMuon, o2::constants::physics::MassKPlus, o2::constants::physics::MassPiPlus});
    }
    return RecoDecay::m(std::array{pVecMuPos, pVecMuNeg, pVecLfTrack0, pVecLfTrack1},
                        std::array{o2::constants::physics::MassMuon, o2::constants::physics::MassMuon, o2::constants::physics::MassPiPlus, o2::constants::physics::MassKPlus});
  }

  template <typename T>
  static auto cosThetaStarB0(const T& candidate)
  {
    return candidate.cosThetaStar(std::array{o2::constants::physics::MassDMinus, o2::constants::physics::MassPiPlus}, o2::constants::physics::MassB0, 1);
  }

  // Bs(bar) → Ds∓ π±

  template <typename T>
  static auto ctBs(const T& candidate)
  {
    return candidate.ct(o2::constants::physics::MassBS);
  }

  template <typename T>
  static auto yBs(const T& candidate)
  {
    return candidate.y(o2::constants::physics::MassBS);
  }

  template <typename T>
  static auto eBs(const T& candidate)
  {
    return candidate.e(o2::constants::physics::MassBS);
  }

  template <typename T>
  static auto invMassBsToDsPi(const T& candidate)
  {
    return candidate.m(std::array{o2::constants::physics::MassDSBar, o2::constants::physics::MassPiPlus});
  }

  template <typename T>
  static auto invMassBsToJpsiPhi(const T& candidate, const bool useJpsiPdgMass, const bool usePhiPdgMass)
  {
    auto const pVecMuPos = candidate.pVectorProng0();
    auto const pVecMuNeg = candidate.pVectorProng1();
    auto const pVecKa0 = candidate.pVectorProng2();
    auto const pVecKa1 = candidate.pVectorProng3();
    if (useJpsiPdgMass && usePhiPdgMass) {
      return RecoDecay::m(std::array{RecoDecay::pVec(pVecMuPos, pVecMuNeg), RecoDecay::pVec(pVecKa0, pVecKa1)},
                          std::array{o2::constants::physics::MassJPsi, o2::constants::physics::MassPhi});
    }
    if (useJpsiPdgMass && !usePhiPdgMass) {
      return RecoDecay::m(std::array{RecoDecay::pVec(pVecMuPos, pVecMuNeg), pVecKa0, pVecKa1},
                          std::array{o2::constants::physics::MassJPsi, o2::constants::physics::MassKPlus, o2::constants::physics::MassKPlus});
    }
    if (!useJpsiPdgMass && usePhiPdgMass) {
      return RecoDecay::m(std::array{pVecMuPos, pVecMuNeg, RecoDecay::pVec(pVecKa0, pVecKa1)},
                          std::array{o2::constants::physics::MassMuon, o2::constants::physics::MassMuon, o2::constants::physics::MassPhi});
    }
    // Do not use PDG mass for either J/psi or phi
    return RecoDecay::m(std::array{pVecMuPos, pVecMuNeg, pVecKa0, pVecKa1},
                        std::array{o2::constants::physics::MassMuon, o2::constants::physics::MassMuon, o2::constants::physics::MassKPlus, o2::constants::physics::MassKPlus});
  }

  template <typename T>
  static auto cosThetaStarBs(const T& candidate)
  {
    return candidate.cosThetaStar(std::array{o2::constants::physics::MassDSBar, o2::constants::physics::MassPiPlus}, o2::constants::physics::MassBS, 1);
  }

  /// Σc0,++ → Λc+(→pK-π+) π-,+

  /// @brief Sc inv. mass using reco mass for Lc in pKpi and PDG mass for pion
  template <typename T, typename U>
  static auto invMassScRecoLcToPKPi(const T& candidateSc, const U& candidateLc)
  {
    return candidateSc.m(std::array{static_cast<double>(invMassLcToPKPi(candidateLc)), o2::constants::physics::MassPiPlus});
  }

  /// @brief Sc inv. mass using reco mass for Lc in piKp and PDG mass for pion
  template <typename T, typename U>
  static auto invMassScRecoLcToPiKP(const T& candidateSc, const U& candidateLc)
  {
    return candidateSc.m(std::array{static_cast<double>(invMassLcToPiKP(candidateLc)), o2::constants::physics::MassPiPlus});
  }

  template <typename T>
  static auto ySc0(const T& candidate)
  {
    return candidate.y(o2::constants::physics::MassSigmaC0);
  }

  template <typename T>
  static auto yScPlusPlus(const T& candidate)
  {
    return candidate.y(o2::constants::physics::MassSigmaCPlusPlus);
  }

  /// Σc0,++ → Λc+(→K0sP) π-,+
  /// @brief Sc inv. mass using reco mass for Lc in K0sP and PDG mass for pion
  template <typename T, typename U>
  static auto invMassScRecoLcToK0sP(const T& candidateSc, const U& candidateLc)
  {
    return candidateSc.m(std::array{static_cast<double>(invMassLcToK0sP(candidateLc)), o2::constants::physics::MassPiMinus});
  }

  /// Apply topological cuts as defined in SelectorCuts.h
  /// \param candB0 B0 candidate
  /// \param cuts B0 candidate selection per pT bin"
  /// \param binsPt pT bin limits
  /// \return true if candidate passes all selections
  template <typename T1, typename T2, typename T3>
  static bool selectionB0ToDPiTopol(const T1& candB0, const T2& cuts, const T3& binsPt)
  {
    auto ptCandB0 = candB0.pt();
    auto ptD = RecoDecay::pt(candB0.pxProng0(), candB0.pyProng0());
    auto ptPi = RecoDecay::pt(candB0.pxProng1(), candB0.pyProng1());

    int pTBin = o2::analysis::findBin(binsPt, ptCandB0);
    if (pTBin == -1) {
      // LOGF(info, "B0 topol selection failed at getpTBin");
      return false;
    }

    // // check that the candidate pT is within the analysis range
    // if (ptCandB0 < ptCandMin || ptCandB0 >= ptCandMax) {
    //   return false;
    // }

    // B0 mass cut
    if (std::abs(invMassB0ToDPi(candB0) - o2::constants::physics::MassB0) > cuts->get(pTBin, "m")) {
      // Printf("B0 topol selection failed at mass diff check");
      return false;
    }

    // pion pt
    if (ptPi < cuts->get(pTBin, "pT Pi")) {
      return false;
    }

    // D- pt
    if (ptD < cuts->get(pTBin, "pT D")) {
      return false;
    }

    /*
    // D mass cut | already applied in candidateSelectorDplusToPiKPi.cxx
    if (std::abs(invMassDplusToPiKPi(hfCandD) - o2::constants::physics::MassDMinus) > cuts->get(pTBin, "DeltaMD")) {
      return false;
    }
    */

    // B0 Decay length
    if (candB0.decayLength() < cuts->get(pTBin, "B0 decLen")) {
      return false;
    }

    // B0 Decay length XY
    if (candB0.decayLengthXY() < cuts->get(pTBin, "B0 decLenXY")) {
      return false;
    }

    // B0 chi2PCA cut
    if (candB0.chi2PCA() > cuts->get(pTBin, "Chi2PCA")) {
      return false;
    }

    // B0 CPA cut
    if (candB0.cpa() < cuts->get(pTBin, "CPA")) {
      return false;
    }

    // d0 of pi
    if (std::abs(candB0.impactParameter1()) < cuts->get(pTBin, "d0 Pi")) {
      return false;
    }

    // d0 of D
    if (std::abs(candB0.impactParameter0()) < cuts->get(pTBin, "d0 D")) {
      return false;
    }

    return true;
  }

  /// Apply PID selection
  /// \param pidTrackPi PID status of trackPi (prong1 of B0 candidate)
  /// \param acceptPIDNotApplicable switch to accept Status::NotApplicable
  /// \return true if prong1 of B0 candidate passes all selections
  static bool selectionB0ToDPiPid(const int pidTrackPi, const bool acceptPIDNotApplicable)
  {
    if (!acceptPIDNotApplicable && pidTrackPi != TrackSelectorPID::Accepted) {
      return false;
    }
    if (acceptPIDNotApplicable && pidTrackPi == TrackSelectorPID::Rejected) {
      return false;
    }

    return true;
  }

  // Apply topological cuts as defined in SelectorCuts.h
  /// \param candBp B+ candidate
  /// \param cuts B+ candidate selection per pT bin"
  /// \param binsPt pT bin limits
  /// \return true if candidate passes all selections
  template <typename T1, typename T2, typename T3>
  static bool selectionBplusToD0PiTopol(const T1& candBp, const T2& cuts, const T3& binsPt)
  {
    auto ptCandBp = candBp.pt();
    auto ptPi = RecoDecay::pt(candBp.pxProng1(), candBp.pyProng1());

    int pTBin = o2::analysis::findBin(binsPt, ptCandBp);
    if (pTBin == -1) {
      return false;
    }

    // B+ mass cut
    if (std::abs(invMassBplusToD0Pi(candBp) - o2::constants::physics::MassBPlus) > cuts->get(pTBin, "m")) {
      return false;
    }

    // pion pt
    if (ptPi < cuts->get(pTBin, "pT Pi")) {
      return false;
    }

    // d0(D0)xd0(pi)
    if (candBp.impactParameterProduct() > cuts->get(pTBin, "Imp. Par. Product")) {
      return false;
    }

    // B Decay length
    if (candBp.decayLength() < cuts->get(pTBin, "B decLen")) {
      return false;
    }

    // B Decay length XY
    if (candBp.decayLengthXY() < cuts->get(pTBin, "B decLenXY")) {
      return false;
    }

    // B+ CPA cut
    if (candBp.cpa() < cuts->get(pTBin, "CPA")) {
      return false;
    }

    // d0 of pi
    if (std::abs(candBp.impactParameter1()) < cuts->get(pTBin, "d0 Pi")) {
      return false;
    }

    // d0 of D
    if (std::abs(candBp.impactParameter0()) < cuts->get(pTBin, "d0 D0")) {
      return false;
    }

    return true;
  }

  // Apply topological cuts as defined in SelectorCuts.h
  /// \param candB0 B0 candidate
  /// \param cuts B0 candidate selection per pT bin
  /// \param binsPt pT bin limits
  /// \param useJpsiPdgMass Use PDG mass for J/psi when calculating B0 candidate mass
  /// \param useK0StarPdgMass Use PDG mass for K*0 when calculating B0 candidate mass
  /// \return true if candidate passes all selections
  template <typename JPsis, typename T1, typename T2, typename T3>
  static bool selectionB0ToJpsiK0StarTopol(const T1& candB0, const T2& cuts, const T3& binsPt, const bool useJpsiPdgMass, const bool useK0StarPdgMass, const bool k0StarToKPi = true)
  {
    auto ptCandB0 = candB0.pt();
    auto mCandB0 = invMassB0ToJpsiK0Star(candB0, useJpsiPdgMass, useK0StarPdgMass, k0StarToKPi);
    auto const pVecMu0 = candB0.pVectorProng0();
    auto const pVecMu1 = candB0.pVectorProng1();
    auto const pVecLfDau0 = candB0.pVectorProng2();
    auto const pVecLfDau1 = candB0.pVectorProng3();
    // K*0 invariant mass for the chosen daughter-mass hypothesis: K*0 → K+ π- or K*0bar → π+ K-
    auto mCandK0Star = k0StarToKPi
                         ? RecoDecay::m(std::array{pVecLfDau0, pVecLfDau1}, std::array{o2::constants::physics::MassKPlus, o2::constants::physics::MassPiPlus})
                         : RecoDecay::m(std::array{pVecLfDau0, pVecLfDau1}, std::array{o2::constants::physics::MassPiPlus, o2::constants::physics::MassKPlus});
    auto ptJpsi = RecoDecay::pt(pVecMu0, pVecMu1);
    auto ptK0Star = RecoDecay::pt(pVecLfDau0, pVecLfDau1);
    auto candJpsi = candB0.template jpsi_as<JPsis>();
    float pseudoPropDecLen = candB0.decayLengthXY() * mCandB0 / ptCandB0;

    int binPt = o2::analysis::findBin(binsPt, ptCandB0);
    if (binPt == -1) {
      return false;
    }

    // B0 mass cut
    if (std::abs(mCandB0 - o2::constants::physics::MassB0) > cuts->get(binPt, "m")) {
      return false;
    }

    // K*0 pt
    if (ptK0Star < cuts->get(binPt, "pT K*0")) {
      return false;
    }

    // J/Psi pt
    if (ptJpsi < cuts->get(binPt, "pT J/Psi")) {
      return false;
    }

    // K*0 mass
    if (std::abs(mCandK0Star - o2::constants::physics::MassK0Star892) > cuts->get(binPt, "DeltaM K*0")) {
      return false;
    }

    // J/Psi mass
    if (std::abs(candJpsi.m() - o2::constants::physics::MassJPsi) > cuts->get(binPt, "DeltaM J/Psi")) {
      return false;
    }

    // d0(J/Psi)xd0(K*0)
    if (candB0.impactParameterProduct() > cuts->get(binPt, "B Imp. Par. Product")) {
      return false;
    }

    // B0 Decay length
    if (candB0.decayLength() < cuts->get(binPt, "B decLen")) {
      return false;
    }

    // B0 Decay length XY
    if (candB0.decayLengthXY() < cuts->get(binPt, "B decLenXY")) {
      return false;
    }

    // B0 CPA cut
    if (candB0.cpa() < cuts->get(binPt, "CPA")) {
      return false;
    }

    // B0 CPAXY cut
    if (candB0.cpaXY() < cuts->get(binPt, "CPAXY")) {
      return false;
    }

    // d0 of K*0 daughters
    if (std::abs(candB0.impactParameter2()) < cuts->get(binPt, "d0 K*0 daughters") ||
        std::abs(candB0.impactParameter3()) < cuts->get(binPt, "d0 K*0 daughters")) {
      return false;
    }

    // d0 of J/Psi
    if (std::abs(candB0.impactParameter0()) < cuts->get(binPt, "d0 J/Psi daughters") ||
        std::abs(candB0.impactParameter1()) < cuts->get(binPt, "d0 J/Psi daughters")) {
      return false;
    }

    // B pseudoproper decay length
    if (pseudoPropDecLen < cuts->get(binPt, "B pseudoprop. decLen")) {
      return false;
    }

    return true;
  }

  /// Apply PID selection
  /// \param pidTrack PID status of track (prong of B0 candidate)
  /// \param acceptPIDNotApplicable switch to accept Status::NotApplicable
  /// \return true if prong of B0 candidate passes all selections
  static bool selectionB0ToJpsiK0StarPid(const int pidTrack, const bool acceptPIDNotApplicable)
  {
    if (!acceptPIDNotApplicable && pidTrack != TrackSelectorPID::Accepted) {
      return false;
    }
    if (acceptPIDNotApplicable && pidTrack == TrackSelectorPID::Rejected) {
      return false;
    }

    return true;
  }

  /// Apply PID selection
  /// \param pidTrackPi PID status of trackPi (prong1 of B+ candidate)
  /// \param acceptPIDNotApplicable switch to accept Status::NotApplicable
  /// \return true if prong1 of B+ candidate passes all selections
  static bool selectionBplusToD0PiPid(const int pidTrackPi, const bool acceptPIDNotApplicable)
  {
    if (!acceptPIDNotApplicable && pidTrackPi != TrackSelectorPID::Accepted) {
      return false;
    }
    if (acceptPIDNotApplicable && pidTrackPi == TrackSelectorPID::Rejected) {
      return false;
    }

    return true;
  }

  // Apply topological cuts as defined in SelectorCuts.h
  /// \param candBp B+ candidate
  /// \param cuts B+ candidate selection per pT bin
  /// \param binsPt pT bin limits
  /// \param useJpsiPdgMass Use PDG mass for J/psi when calculating B+ candidate mass
  /// \return true if candidate passes all selections
  template <typename JPsis, typename T1, typename T2, typename T3>
  static bool selectionBplusToJpsiKTopol(const T1& candBp, const T2& cuts, const T3& binsPt, const bool useJpsiPdgMass)
  {
    auto ptCandBp = candBp.pt();
    auto mCandBp = invMassBplusToJpsiK(candBp, useJpsiPdgMass);
    auto const pVecMu0 = candBp.pVectorProng0();
    auto const pVecMu1 = candBp.pVectorProng1();
    auto const pVecKa = candBp.pVectorProng2();
    auto ptJpsi = RecoDecay::pt(pVecMu0, pVecMu1);
    auto ptKa = RecoDecay::pt(pVecKa);
    auto candJpsi = candBp.template jpsi_as<JPsis>();
    float pseudoPropDecLen = candBp.decayLengthXY() * mCandBp / ptCandBp;

    int binPt = o2::analysis::findBin(binsPt, ptCandBp);
    if (binPt == -1) {
      return false;
    }

    // B+ mass cut
    if (std::abs(mCandBp - o2::constants::physics::MassBPlus) > cuts->get(binPt, "m")) {
      return false;
    }

    // kaon pt
    if (ptKa < cuts->get(binPt, "pT K")) {
      return false;
    }

    // J/Psi pt
    if (ptJpsi < cuts->get(binPt, "pT J/Psi")) {
      return false;
    }

    // J/Psi mass
    if (std::abs(candJpsi.m() - o2::constants::physics::MassJPsi) > cuts->get(binPt, "DeltaM J/Psi")) {
      return false;
    }

    // d0(J/Psi)xd0(K)
    if (candBp.impactParameterProduct() > cuts->get(binPt, "B Imp. Par. Product")) {
      return false;
    }

    // B+ Decay length
    if (candBp.decayLength() < cuts->get(binPt, "B decLen")) {
      return false;
    }

    // B+ Decay length XY
    if (candBp.decayLengthXY() < cuts->get(binPt, "B decLenXY")) {
      return false;
    }

    // B+ CPA cut
    if (candBp.cpa() < cuts->get(binPt, "CPA")) {
      return false;
    }

    // B+ CPAXY cut
    if (candBp.cpaXY() < cuts->get(binPt, "CPAXY")) {
      return false;
    }

    // d0 of K
    if (std::abs(candBp.impactParameter2()) < cuts->get(binPt, "d0 K")) {
      return false;
    }

    // d0 of J/Psi daughters
    if (std::abs(candBp.impactParameter0()) < cuts->get(binPt, "d0 J/Psi daughters") ||
        std::abs(candBp.impactParameter1()) < cuts->get(binPt, "d0 J/Psi daughters")) {
      return false;
    }

    // B pseudoproper decay length
    if (pseudoPropDecLen < cuts->get(binPt, "B pseudoprop. decLen")) {
      return false;
    }

    return true;
  }

  /// Apply PID selection
  /// \param pidTrackKa PID status of trackKa (prong1 of B+ candidate)
  /// \param acceptPIDNotApplicable switch to accept Status::NotApplicable
  /// \return true if prong1 of B+ candidate passes all selections
  static bool selectionBplusToJpsiKPid(const int pidTrackKa, const bool acceptPIDNotApplicable)
  {
    if (!acceptPIDNotApplicable && pidTrackKa != TrackSelectorPID::Accepted) {
      return false;
    }
    if (acceptPIDNotApplicable && pidTrackKa == TrackSelectorPID::Rejected) {
      return false;
    }

    return true;
  }

  /// Apply topological cuts as defined in SelectorCuts.h
  /// \param candBs Bs candidate
  /// \param cuts Bs candidate selections
  /// \param binsPt pT bin limits
  /// \return true if candidate passes all selections
  template <typename T1, typename T2, typename T3>
  static bool selectionBsToDsPiTopol(const T1& candBs, const T2& cuts, const T3& binsPt)
  {
    auto ptCandBs = candBs.pt();
    auto ptDs = RecoDecay::pt(candBs.pxProng0(), candBs.pyProng0());
    auto ptPi = RecoDecay::pt(candBs.pxProng1(), candBs.pyProng1());

    int pTBin = o2::analysis::findBin(binsPt, ptCandBs);
    if (pTBin == -1) {
      return false;
    }

    // Bs mass cut
    if (std::abs(invMassBsToDsPi(candBs) - o2::constants::physics::MassBS) > cuts->get(pTBin, "m")) {
      return false;
    }

    // pion pt
    if (ptPi < cuts->get(pTBin, "pT Pi")) {
      return false;
    }

    // Ds pt
    if (ptDs < cuts->get(pTBin, "pT Ds")) {
      return false;
    }

    // Bs Decay length
    if (candBs.decayLength() < cuts->get(pTBin, "Bs decLen")) {
      return false;
    }

    // Bs Decay length XY
    if (candBs.decayLengthXY() < cuts->get(pTBin, "Bs decLenXY")) {
      return false;
    }

    // Bs chi2PCA cut
    if (candBs.chi2PCA() > cuts->get(pTBin, "Chi2PCA")) {
      return false;
    }

    // Bs CPA cut
    if (candBs.cpa() < cuts->get(pTBin, "CPA")) {
      return false;
    }

    // d0 of pi
    if (std::abs(candBs.impactParameter1()) < cuts->get(pTBin, "d0 Pi")) {
      return false;
    }

    // d0 of Ds
    if (std::abs(candBs.impactParameter0()) < cuts->get(pTBin, "d0 Ds")) {
      return false;
    }

    // d0(Ds)xd0(pi)
    if (candBs.impactParameterProduct() > cuts->get(pTBin, "Imp. Par. Product")) {
      return false;
    }

    return true;
  }

  /// Apply PID selection
  /// \param pidTrackPi PID status of trackPi (prong1 of Bs candidate)
  /// \param acceptPIDNotApplicable switch to accept Status::NotApplicable
  /// \return true if prong1 of Bs candidate passes all selections
  static bool selectionBsToDsPiPid(const int pidTrackPi, const bool acceptPIDNotApplicable)
  {
    if (!acceptPIDNotApplicable && pidTrackPi != TrackSelectorPID::Accepted) {
      return false;
    }
    if (acceptPIDNotApplicable && pidTrackPi == TrackSelectorPID::Rejected) {
      return false;
    }

    return true;
  }

  // Apply topological cuts as defined in SelectorCuts.h
  /// \param candBs Bs candidate
  /// \param cuts Bs candidate selection per pT bin
  /// \param binsPt pT bin limits
  /// \param useJpsiPdgMass Use PDG mass for J/psi when calculating Bs candidate mass
  /// \param usePhiPdgMass Use PDG mass for phi when calculating Bs candidate mass
  /// \return true if candidate passes all selections
  template <typename JPsis, typename T1, typename T2, typename T3>
  static bool selectionBsToJpsiPhiTopol(const T1& candBs, const T2& cuts, const T3& binsPt, const bool useJpsiPdgMass, const bool usePhiPdgMass)
  {
    auto ptCandBs = candBs.pt();
    auto mCandBs = invMassBsToJpsiPhi(candBs, useJpsiPdgMass, usePhiPdgMass);
    auto const pVecMu0 = candBs.pVectorProng0();
    auto const pVecMu1 = candBs.pVectorProng1();
    auto const pVecKa0 = candBs.pVectorProng2();
    auto const pVecKa1 = candBs.pVectorProng3();
    auto mCandPhi = RecoDecay::m(std::array{pVecKa0, pVecKa1}, std::array{o2::constants::physics::MassKPlus, o2::constants::physics::MassKPlus});
    auto ptJpsi = RecoDecay::pt(pVecMu0, pVecMu1);
    auto ptPhi = RecoDecay::pt(pVecKa0, pVecKa1);
    auto candJpsi = candBs.template jpsi_as<JPsis>();
    float pseudoPropDecLen = candBs.decayLengthXY() * mCandBs / ptCandBs;

    int binPt = o2::analysis::findBin(binsPt, ptCandBs);
    if (binPt == -1) {
      return false;
    }

    // Bs mass cut
    if (std::abs(mCandBs - o2::constants::physics::MassBS) > cuts->get(binPt, "m")) {
      return false;
    }

    // phi pt
    if (ptPhi < cuts->get(binPt, "pT phi")) {
      return false;
    }

    // J/Psi pt
    if (ptJpsi < cuts->get(binPt, "pT J/Psi")) {
      return false;
    }

    // phi mass
    if (std::abs(mCandPhi - o2::constants::physics::MassPhi) > cuts->get(binPt, "DeltaM phi")) {
      return false;
    }

    // J/Psi mass
    if (std::abs(candJpsi.m() - o2::constants::physics::MassJPsi) > cuts->get(binPt, "DeltaM J/Psi")) {
      return false;
    }

    // d0(J/Psi)xd0(phi)
    if (candBs.impactParameterProduct() > cuts->get(binPt, "B Imp. Par. Product")) {
      return false;
    }

    // Bs Decay length
    if (candBs.decayLength() < cuts->get(binPt, "B decLen")) {
      return false;
    }

    // Bs Decay length XY
    if (candBs.decayLengthXY() < cuts->get(binPt, "B decLenXY")) {
      return false;
    }

    // Bs CPA cut
    if (candBs.cpa() < cuts->get(binPt, "CPA")) {
      return false;
    }

    // Bs CPAXY cut
    if (candBs.cpaXY() < cuts->get(binPt, "CPAXY")) {
      return false;
    }

    // d0 of phi
    if ((std::abs(candBs.impactParameter2()) < cuts->get(binPt, "d0 phi daughters")) ||
        (std::abs(candBs.impactParameter3()) < cuts->get(binPt, "d0 phi daughters"))) {
      return false;
    }

    // d0 of J/Psi
    if (std::abs(candBs.impactParameter0()) < cuts->get(binPt, "d0 J/Psi daughters") ||
        std::abs(candBs.impactParameter1()) < cuts->get(binPt, "d0 J/Psi daughters")) {
      return false;
    }

    // B pseudoproper decay length
    if (pseudoPropDecLen < cuts->get(binPt, "B pseudoprop. decLen")) {
      return false;
    }

    return true;
  }

  /// Apply PID selection
  /// \param pidTrack PID status of track (prong of Bs candidate)
  /// \param acceptPIDNotApplicable switch to accept Status::NotApplicable
  /// \return true if prong1 of Bs candidate passes all selections
  static bool selectionBsToJpsiPhiPid(const int pidTrack, const bool acceptPIDNotApplicable)
  {
    if (!acceptPIDNotApplicable && pidTrack != TrackSelectorPID::Accepted) {
      return false;
    }
    if (acceptPIDNotApplicable && pidTrack == TrackSelectorPID::Rejected) {
      return false;
    }

    return true;
  }

  /// Apply topological cuts as defined in SelectorCuts.h
  /// \param candLb Lb candidate
  /// \param cuts Lb candidate selection per pT bin"
  /// \param binsPt pT bin limits
  /// \return true if candidate passes all selections
  template <typename T1, typename T2, typename T3>
  static bool selectionLbToLcPiTopol(const T1& candLb, const T2& cuts, const T3& binsPt)
  {
    auto ptCandLb = candLb.pt();
    auto ptLc = candLb.ptProng0();
    auto ptPi = candLb.ptProng1();

    int pTBin = o2::analysis::findBin(binsPt, ptCandLb);
    if (pTBin == -1) {
      return false;
    }

    // Lb mass cut
    if (std::abs(invMassLbToLcPi(candLb) - o2::constants::physics::MassLambdaB0) > cuts->get(pTBin, "m")) {
      return false;
    }

    // pion pt
    if (ptPi < cuts->get(pTBin, "pT Pi")) {
      return false;
    }

    // Lc pt
    if (ptLc < cuts->get(pTBin, "pT Lc+")) {
      return false;
    }

    // Lb Decay length
    if (candLb.decayLength() < cuts->get(pTBin, "Lb decLen")) {
      return false;
    }

    // Lb Decay length XY
    if (candLb.decayLengthXY() < cuts->get(pTBin, "Lb decLenXY")) {
      return false;
    }

    // Lb chi2PCA cut
    if (candLb.chi2PCA() > cuts->get(pTBin, "Chi2PCA")) {
      return false;
    }

    // Lb CPA cut
    if (candLb.cpa() < cuts->get(pTBin, "CPA")) {
      return false;
    }

    // d0 of pi
    if (std::abs(candLb.impactParameter1()) < cuts->get(pTBin, "d0 Pi")) {
      return false;
    }

    // d0 of Lc
    if (std::abs(candLb.impactParameter0()) < cuts->get(pTBin, "d0 Lc+")) {
      return false;
    }

    return true;
  }

  /// \param pidTrackPi PID status of trackPi (prong1 of Lb candidate)
  /// \param acceptPIDNotApplicable switch to accept Status::NotApplicable
  /// \return true if prong1 of Lb candidate passes all selections
  static bool selectionLbToLcPiPid(const int pidTrackPi, const bool acceptPIDNotApplicable)
  {
    if (!acceptPIDNotApplicable && pidTrackPi != TrackSelectorPID::Accepted) {
      return false;
    }
    if (acceptPIDNotApplicable && pidTrackPi == TrackSelectorPID::Rejected) {
      return false;
    }

    return true;
  }

  /// Apply selection on ML scores for charm-hadron daughter in b-hadron decays (common for all the beauty channels)
  /// \param cuts ML score selection per bin of charm-hadron pT
  /// \param binsPtC pT bin limits of charm hadron
  /// \param mlScores vector with ml scores of charm hadron (position 0:bkg 1:prompt 2:nonprompt)
  /// \return true if b-hadron candidate passes all selections
  template <typename T1, typename T2>
  static bool applySelectionDmesMlScoresForB(const T1& cuts, const T2& binsPtC, float ptC, const std::vector<float>& mlScores)
  {
    int pTBin = o2::analysis::findBin(binsPtC, ptC);
    if (pTBin == -1) {
      return false;
    }

    if (mlScores[0] > cuts->get(pTBin, "ML score charm bkg")) {
      return false;
    }

    if (mlScores[1] > cuts->get(pTBin, "ML score charm prompt")) { // we want non-prompt for beauty
      return false;
    }

    if (mlScores[2] < cuts->get(pTBin, "ML score charm nonprompt")) { // we want non-prompt for beauty
      return false;
    }

    return true;
  }

  /// Apply selection on ML scores for charm-hadron daughter in b-hadron decays (could be common for all the beauty channels)
  /// \param candB b-hadron candidates
  /// \param cuts ML score selection per bin of charm-hadron pT
  /// \param binsPtC pT bin limits of charm hadron
  /// \return true if b-hadron candidate passes all selections
  template <typename T1, typename T2, typename T3>
  static bool selectionDmesMlScoresForB(const T1& candD, const T2& cuts, const T3& binsPtC, const std::vector<float>& mlScores)
  {
    return applySelectionDmesMlScoresForB(cuts, binsPtC, candD.pt(), mlScores);
  }

  /// Apply selection on ML scores for charm-hadron daughter in b-hadron decays in reduced format (common for all the beauty channels)
  /// \param candB b-hadron candidates
  /// \param cuts ML score selection per bin of charm-hadron pT
  /// \param binsPtC pT bin limits of charm hadron
  /// \return true if b-hadron candidate passes all selections
  template <typename T1, typename T2, typename T3>
  static bool selectionDmesMlScoresForBReduced(const T1& candB, const T2& cuts, const T3& binsPtC)
  {
    std::vector<float> mlScores;
    mlScores.push_back(candB.prong0MlScoreBkg());
    mlScores.push_back(candB.prong0MlScorePrompt());
    mlScores.push_back(candB.prong0MlScoreNonprompt()); // we want non-prompt for beauty
    return applySelectionDmesMlScoresForB(cuts, binsPtC, RecoDecay::pt(candB.pxProng0(), candB.pyProng0()), mlScores);
  }
};

#endif // PWGHF_CORE_HFHELPER_H_
