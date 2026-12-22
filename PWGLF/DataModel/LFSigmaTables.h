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

#ifndef PWGLF_DATAMODEL_LFSIGMATABLES_H_
#define PWGLF_DATAMODEL_LFSIGMATABLES_H_

#include "PWGLF/DataModel/LFStrangenessTables.h"

#include "Common/Core/RecoDecay.h"

#include <CommonConstants/PhysicsConstants.h>
#include <Framework/AnalysisDataModel.h>

#include <TPDGCode.h>
#include <TVector3.h>

#include <array>
#include <cmath>
#include <cstdint>

// Creating output TTree for sigma analysis
namespace o2::aod
{

// for real data
namespace sigma0Core
{
DECLARE_SOA_COLUMN(PhotonV0ID, photonV0ID, int);
DECLARE_SOA_COLUMN(LambdaV0ID, lambdaV0ID, int);
DECLARE_SOA_COLUMN(X, x, float);
DECLARE_SOA_COLUMN(Y, y, float);
DECLARE_SOA_COLUMN(Z, z, float);
DECLARE_SOA_COLUMN(DCADaughters, dcadaughters, float);

DECLARE_SOA_COLUMN(PhotonPx, photonPx, float);
DECLARE_SOA_COLUMN(PhotonPy, photonPy, float);
DECLARE_SOA_COLUMN(PhotonPz, photonPz, float);
DECLARE_SOA_COLUMN(PhotonMass, photonMass, float);

DECLARE_SOA_COLUMN(LambdaPx, lambdaPx, float);
DECLARE_SOA_COLUMN(LambdaPy, lambdaPy, float);
DECLARE_SOA_COLUMN(LambdaPz, lambdaPz, float);
DECLARE_SOA_COLUMN(LambdaMass, lambdaMass, float);
DECLARE_SOA_COLUMN(AntiLambdaMass, antilambdaMass, float);

//______________________________________________________
// DYNAMIC COLUMNS
// Sigma0
DECLARE_SOA_DYNAMIC_COLUMN(Px, px, //! Sigma0 px
                           [](float photonPx, float lambdaPx) -> float { return photonPx + lambdaPx; });
DECLARE_SOA_DYNAMIC_COLUMN(Py, py, //! Sigma0 py
                           [](float photonPy, float lambdaPy) -> float { return photonPy + lambdaPy; });
DECLARE_SOA_DYNAMIC_COLUMN(Pz, pz, //! Sigma0 pz
                           [](float photonPz, float lambdaPz) -> float { return photonPz + lambdaPz; });

DECLARE_SOA_DYNAMIC_COLUMN(Pt, pt,
                           [](float photonPx, float photonPy, float lambdaPx, float lambdaPy) -> float {
                             return RecoDecay::pt(std::array{photonPx + lambdaPx, photonPy + lambdaPy});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(P, p, //! Total momentum in GeV/c
                           [](float photonPx, float photonPy, float photonPz, float lambdaPx, float lambdaPy, float lambdaPz) -> float {
                             return RecoDecay::sqrtSumOfSquares(photonPx + lambdaPx, photonPy + lambdaPy, photonPz + lambdaPz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Sigma0Mass, sigma0Mass,
                           [](float photonPx, float photonPy, float photonPz, float lambdaPx, float lambdaPy, float lambdaPz) -> float {
                             std::array<float, 3> pVecPhotons{photonPx, photonPy, photonPz};
                             std::array<float, 3> pVecLambda{lambdaPx, lambdaPy, lambdaPz};
                             auto arrMom = std::array{pVecPhotons, pVecLambda};
                             return RecoDecay::m(arrMom, std::array{o2::constants::physics::MassPhoton, o2::constants::physics::MassLambda0});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Sigma0Y, sigma0Y,
                           [](float photonPx, float photonPy, float photonPz, float lambdaPx, float lambdaPy, float lambdaPz) -> float {
                             return RecoDecay::y(std::array{photonPx + lambdaPx, photonPy + lambdaPy, photonPz + lambdaPz}, o2::constants::physics::MassSigma0);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(LambdaStarY, lambdaStarY,
                           [](float photonPx, float photonPy, float photonPz, float lambdaPx, float lambdaPy, float lambdaPz) -> float {
                             return RecoDecay::y(std::array{photonPx + lambdaPx, photonPy + lambdaPy, photonPz + lambdaPz}, o2::constants::physics::MassLambda1520);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Phi, phi, //! Phi in the range [0, 2pi)
                           [](float photonPx, float photonPy, float lambdaPx, float lambdaPy) -> float { return RecoDecay::phi(photonPx + lambdaPx, photonPy + lambdaPy); });

DECLARE_SOA_DYNAMIC_COLUMN(Eta, eta, //! Pseudorapidity
                           [](float photonPx, float photonPy, float photonPz, float lambdaPx, float lambdaPy, float lambdaPz) -> float {
                             return RecoDecay::eta(std::array{photonPx + lambdaPx, photonPy + lambdaPy, photonPz + lambdaPz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Radius, radius, //! Sigma0 decay radius (2D, centered at zero)
                           [](float x, float y) -> float { return RecoDecay::sqrtSumOfSquares(x, y); });

DECLARE_SOA_DYNAMIC_COLUMN(OPAngle, opAngle,
                           [](float photonPx, float photonPy, float photonPz, float lambdaPx, float lambdaPy, float lambdaPz) {
                             TVector3 v1(photonPx, photonPy, photonPz);
                             TVector3 v2(lambdaPx, lambdaPy, lambdaPz);
                             return v1.Angle(v2);
                           });

// Armenteros-Podolanski variables (photon = positive daughter, lambda = negative daughter)
DECLARE_SOA_DYNAMIC_COLUMN(LStarAlpha, lStarAlpha, //! Armenteros Alpha
                           [](float photonPx, float photonPy, float photonPz, float lambdaPx, float lambdaPy, float lambdaPz) -> float {
                             float momTot = RecoDecay::p(photonPx + lambdaPx, photonPy + lambdaPy, photonPz + lambdaPz);
                             float lQlNeg = RecoDecay::dotProd(std::array{lambdaPx, lambdaPy, lambdaPz}, std::array{photonPx + lambdaPx, photonPy + lambdaPy, photonPz + lambdaPz}) / momTot;
                             float lQlPos = RecoDecay::dotProd(std::array{photonPx, photonPy, photonPz}, std::array{photonPx + lambdaPx, photonPy + lambdaPy, photonPz + lambdaPz}) / momTot;
                             return (lQlPos - lQlNeg) / (lQlPos + lQlNeg);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(LStarQtArm, lStarQtarm, //! Armenteros Qt
                           [](float photonPx, float photonPy, float photonPz, float lambdaPx, float lambdaPy, float lambdaPz) -> float {
                             float momTot = RecoDecay::p2(photonPx + lambdaPx, photonPy + lambdaPy, photonPz + lambdaPz);
                             float dp = RecoDecay::dotProd(std::array{lambdaPx, lambdaPy, lambdaPz}, std::array{photonPx + lambdaPx, photonPy + lambdaPy, photonPz + lambdaPz});
                             return std::sqrt(RecoDecay::p2(lambdaPx, lambdaPy, lambdaPz) - dp * dp / momTot); // qtarm
                           });

// Photon
DECLARE_SOA_DYNAMIC_COLUMN(PhotonPt, photonPt, //! Transverse momentum in GeV/c
                           [](float photonPx, float photonPy) -> float {
                             return RecoDecay::sqrtSumOfSquares(photonPx, photonPy);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(PhotonP, photonp, //! Total momentum in GeV/c
                           [](float photonPx, float photonPy, float photonPz) -> float {
                             return RecoDecay::sqrtSumOfSquares(photonPx, photonPy, photonPz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(PhotonEta, photonEta, //! Pseudorapidity, conditionally defined to avoid FPEs
                           [](float photonPx, float photonPy, float photonPz) -> float {
                             return RecoDecay::eta(std::array{photonPx, photonPy, photonPz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(PhotonY, photonY, //! Rapidity
                           [](float photonPx, float photonPy, float photonPz) -> float {
                             return RecoDecay::y(std::array{photonPx, photonPy, photonPz}, o2::constants::physics::MassGamma);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(PhotonPhi, photonPhi, //! Phi in the range [0, 2pi)
                           [](float photonPx, float photonPy) -> float { return RecoDecay::phi(photonPx, photonPy); });

// Lambda/ALambda
DECLARE_SOA_DYNAMIC_COLUMN(LambdaPt, lambdaPt, //! Transverse momentum in GeV/c
                           [](float lambdaPx, float lambdaPy) -> float {
                             return RecoDecay::sqrtSumOfSquares(lambdaPx, lambdaPy);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(LambdaP, lambdap, //! Total momentum in GeV/c
                           [](float lambdaPx, float lambdaPy, float lambdaPz) -> float {
                             return RecoDecay::sqrtSumOfSquares(lambdaPx, lambdaPy, lambdaPz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(LambdaEta, lambdaEta, //! Pseudorapidity, conditionally defined to avoid FPEs
                           [](float lambdaPx, float lambdaPy, float lambdaPz) -> float {
                             return RecoDecay::eta(std::array{lambdaPx, lambdaPy, lambdaPz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(LambdaY, lambdaY, //! Rapidity
                           [](float lambdaPx, float lambdaPy, float lambdaPz) -> float {
                             return RecoDecay::y(std::array{lambdaPx, lambdaPy, lambdaPz}, o2::constants::physics::MassLambda);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(LambdaPhi, lambdaPhi, //! Phi in the range [0, 2pi)
                           [](float lambdaPx, float lambdaPy) -> float { return RecoDecay::phi(lambdaPx, lambdaPy); });

} // namespace sigma0Core

DECLARE_SOA_TABLE(Sigma0Cores, "AOD", "SIGMA0CORES",
                  // Indices for debug
                  sigma0Core::PhotonV0ID, sigma0Core::LambdaV0ID,

                  // Basic properties
                  sigma0Core::X, sigma0Core::Y, sigma0Core::Z, sigma0Core::DCADaughters,
                  sigma0Core::PhotonPx, sigma0Core::PhotonPy, sigma0Core::PhotonPz, sigma0Core::PhotonMass,
                  sigma0Core::LambdaPx, sigma0Core::LambdaPy, sigma0Core::LambdaPz, sigma0Core::LambdaMass, sigma0Core::AntiLambdaMass,

                  // Dynamic columns
                  sigma0Core::Px<sigma0Core::PhotonPx, sigma0Core::LambdaPx>,
                  sigma0Core::Py<sigma0Core::PhotonPy, sigma0Core::LambdaPy>,
                  sigma0Core::Pz<sigma0Core::PhotonPz, sigma0Core::LambdaPz>,
                  sigma0Core::Pt<sigma0Core::PhotonPx, sigma0Core::PhotonPy, sigma0Core::LambdaPx, sigma0Core::LambdaPy>,
                  sigma0Core::P<sigma0Core::PhotonPx, sigma0Core::PhotonPy, sigma0Core::PhotonPz, sigma0Core::LambdaPx, sigma0Core::LambdaPy, sigma0Core::LambdaPz>,
                  sigma0Core::Sigma0Mass<sigma0Core::PhotonPx, sigma0Core::PhotonPy, sigma0Core::PhotonPz, sigma0Core::LambdaPx, sigma0Core::LambdaPy, sigma0Core::LambdaPz>,
                  sigma0Core::Sigma0Y<sigma0Core::PhotonPx, sigma0Core::PhotonPy, sigma0Core::PhotonPz, sigma0Core::LambdaPx, sigma0Core::LambdaPy, sigma0Core::LambdaPz>,
                  sigma0Core::LambdaStarY<sigma0Core::PhotonPx, sigma0Core::PhotonPy, sigma0Core::PhotonPz, sigma0Core::LambdaPx, sigma0Core::LambdaPy, sigma0Core::LambdaPz>,
                  sigma0Core::Phi<sigma0Core::PhotonPx, sigma0Core::PhotonPy, sigma0Core::LambdaPx, sigma0Core::LambdaPy>,
                  sigma0Core::Eta<sigma0Core::PhotonPx, sigma0Core::PhotonPy, sigma0Core::PhotonPz, sigma0Core::LambdaPx, sigma0Core::LambdaPy, sigma0Core::LambdaPz>,
                  sigma0Core::Radius<sigma0Core::X, sigma0Core::Y>,
                  sigma0Core::OPAngle<sigma0Core::PhotonPx, sigma0Core::PhotonPy, sigma0Core::PhotonPz, sigma0Core::LambdaPx, sigma0Core::LambdaPy, sigma0Core::LambdaPz>,
                  sigma0Core::LStarAlpha<sigma0Core::PhotonPx, sigma0Core::PhotonPy, sigma0Core::PhotonPz, sigma0Core::LambdaPx, sigma0Core::LambdaPy, sigma0Core::LambdaPz>,
                  sigma0Core::LStarQtArm<sigma0Core::PhotonPx, sigma0Core::PhotonPy, sigma0Core::PhotonPz, sigma0Core::LambdaPx, sigma0Core::LambdaPy, sigma0Core::LambdaPz>,

                  sigma0Core::PhotonPt<sigma0Core::PhotonPx, sigma0Core::PhotonPy>,
                  sigma0Core::PhotonP<sigma0Core::PhotonPx, sigma0Core::PhotonPy, sigma0Core::PhotonPz>,
                  sigma0Core::PhotonEta<sigma0Core::PhotonPx, sigma0Core::PhotonPy, sigma0Core::PhotonPz>,
                  sigma0Core::PhotonY<sigma0Core::PhotonPx, sigma0Core::PhotonPy, sigma0Core::PhotonPz>,
                  sigma0Core::PhotonPhi<sigma0Core::PhotonPx, sigma0Core::PhotonPy>,

                  sigma0Core::LambdaPt<sigma0Core::LambdaPx, sigma0Core::LambdaPy>,
                  sigma0Core::LambdaP<sigma0Core::LambdaPx, sigma0Core::LambdaPy, sigma0Core::LambdaPz>,
                  sigma0Core::LambdaEta<sigma0Core::LambdaPx, sigma0Core::LambdaPy, sigma0Core::LambdaPz>,
                  sigma0Core::LambdaY<sigma0Core::LambdaPx, sigma0Core::LambdaPy, sigma0Core::LambdaPz>,
                  sigma0Core::LambdaPhi<sigma0Core::LambdaPx, sigma0Core::LambdaPy>);

// KSTAR core info
namespace kstarCore
{
DECLARE_SOA_COLUMN(PhotonV0ID, photonV0ID, int);
DECLARE_SOA_COLUMN(KShortV0ID, kshortV0ID, int);

DECLARE_SOA_COLUMN(X, x, float);
DECLARE_SOA_COLUMN(Y, y, float);
DECLARE_SOA_COLUMN(Z, z, float);
DECLARE_SOA_COLUMN(DCADaughters, dcadaughters, float);

DECLARE_SOA_COLUMN(PhotonPx, photonPx, float);
DECLARE_SOA_COLUMN(PhotonPy, photonPy, float);
DECLARE_SOA_COLUMN(PhotonPz, photonPz, float);
DECLARE_SOA_COLUMN(PhotonMass, photonMass, float);

DECLARE_SOA_COLUMN(KShortPx, kshortPx, float);
DECLARE_SOA_COLUMN(KShortPy, kshortPy, float);
DECLARE_SOA_COLUMN(KShortPz, kshortPz, float);
DECLARE_SOA_COLUMN(KShortMass, kshortMass, float);

// Dynamic Columns

// KStar
DECLARE_SOA_DYNAMIC_COLUMN(Px, px, //! KStar px
                           [](float photonPx, float kshortPx) -> float { return photonPx + kshortPx; });
DECLARE_SOA_DYNAMIC_COLUMN(Py, py, //! KStar py
                           [](float photonPy, float kshortPy) -> float { return photonPy + kshortPy; });
DECLARE_SOA_DYNAMIC_COLUMN(Pz, pz, //! KStar pz
                           [](float photonPz, float kshortPz) -> float { return photonPz + kshortPz; });

DECLARE_SOA_DYNAMIC_COLUMN(Pt, pt,
                           [](float photonPx, float photonPy, float kshortPx, float kshortPy) -> float {
                             return RecoDecay::pt(std::array{photonPx + kshortPx, photonPy + kshortPy});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(P, p, //! Total momentum in GeV/c
                           [](float photonPx, float photonPy, float photonPz, float kshortPx, float kshortPy, float kshortPz) -> float {
                             return RecoDecay::sqrtSumOfSquares(photonPx + kshortPx, photonPy + kshortPy, photonPz + kshortPz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(KStarMass, kstarMass,
                           [](float photonPx, float photonPy, float photonPz, float kshortPx, float kshortPy, float kshortPz) -> float {
                             std::array<float, 3> pVecPhotons{photonPx, photonPy, photonPz};
                             std::array<float, 3> pVecKShort{kshortPx, kshortPy, kshortPz};
                             auto arrMom = std::array{pVecPhotons, pVecKShort};
                             return RecoDecay::m(arrMom, std::array{o2::constants::physics::MassPhoton, o2::constants::physics::MassKaonNeutral});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(KStarY, kstarY,
                           [](float photonPx, float photonPy, float photonPz, float kshortPx, float kshortPy, float kshortPz) -> float {
                             return RecoDecay::y(std::array{photonPx + kshortPx, photonPy + kshortPy, photonPz + kshortPz}, o2::constants::physics::MassK0Star892);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Phi, phi, //! Phi in the range [0, 2pi)
                           [](float photonPx, float photonPy, float kshortPx, float kshortPy) -> float { return RecoDecay::phi(photonPx + kshortPx, photonPy + kshortPy); });

DECLARE_SOA_DYNAMIC_COLUMN(Eta, eta, //! Pseudorapidity
                           [](float photonPx, float photonPy, float photonPz, float kshortPx, float kshortPy, float kshortPz) -> float {
                             return RecoDecay::eta(std::array{photonPx + kshortPx, photonPy + kshortPy, photonPz + kshortPz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Radius, radius, //! Sigma0 decay radius (2D, centered at zero)
                           [](float x, float y) -> float { return RecoDecay::sqrtSumOfSquares(x, y); });

DECLARE_SOA_DYNAMIC_COLUMN(OPAngle, opAngle,
                           [](float photonPx, float photonPy, float photonPz, float kshortPx, float kshortPy, float kshortPz) {
                             TVector3 v1(photonPx, photonPy, photonPz);
                             TVector3 v2(kshortPx, kshortPy, kshortPz);
                             return v1.Angle(v2);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(OPAngleKShortKStar, opAngleKShortKStar,
                           [](float photonPx, float photonPy, float photonPz, float kshortPx, float kshortPy, float kshortPz) {
                             TVector3 v1(photonPx + kshortPx, photonPy + kshortPy, photonPz + kshortPz);
                             TVector3 v2(kshortPx, kshortPy, kshortPz);
                             return v1.Angle(v2);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(OPAnglePhotonKStar, opAnglePhotonKStar,
                           [](float photonPx, float photonPy, float photonPz, float kshortPx, float kshortPy, float kshortPz) {
                             TVector3 v1(photonPx, photonPy, photonPz);
                             TVector3 v2(kshortPx + photonPx, kshortPy + photonPy, kshortPz + photonPz);
                             return v1.Angle(v2);
                           });

// Photon
DECLARE_SOA_DYNAMIC_COLUMN(PhotonPt, photonPt, //! Transverse momentum in GeV/c
                           [](float photonPx, float photonPy) -> float {
                             return RecoDecay::sqrtSumOfSquares(photonPx, photonPy);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(PhotonP, photonp, //! Total momentum in GeV/c
                           [](float photonPx, float photonPy, float photonPz) -> float {
                             return RecoDecay::sqrtSumOfSquares(photonPx, photonPy, photonPz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(PhotonEta, photonEta, //! Pseudorapidity, conditionally defined to avoid FPEs
                           [](float photonPx, float photonPy, float photonPz) -> float {
                             return RecoDecay::eta(std::array{photonPx, photonPy, photonPz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(PhotonY, photonY, //! Rapidity
                           [](float photonPx, float photonPy, float photonPz) -> float {
                             return RecoDecay::y(std::array{photonPx, photonPy, photonPz}, o2::constants::physics::MassGamma);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(PhotonPhi, photonPhi, //! Phi in the range [0, 2pi)
                           [](float photonPx, float photonPy) -> float { return RecoDecay::phi(photonPx, photonPy); });

// KShort
DECLARE_SOA_DYNAMIC_COLUMN(KShortPt, kshortPt, //! Transverse momentum in GeV/c
                           [](float kshortPx, float kshortPy) -> float {
                             return RecoDecay::sqrtSumOfSquares(kshortPx, kshortPy);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(KShortP, kshortp, //! Total momentum in GeV/c
                           [](float kshortPx, float kshortPy, float kshortPz) -> float {
                             return RecoDecay::sqrtSumOfSquares(kshortPx, kshortPy, kshortPz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(KShortEta, kshortEta, //! Pseudorapidity, conditionally defined to avoid FPEs
                           [](float kshortPx, float kshortPy, float kshortPz) -> float {
                             return RecoDecay::eta(std::array{kshortPx, kshortPy, kshortPz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(KShortY, kshortY, //! Rapidity
                           [](float kshortPx, float kshortPy, float kshortPz) -> float {
                             return RecoDecay::y(std::array{kshortPx, kshortPy, kshortPz}, o2::constants::physics::MassKaonNeutral);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(KShortPhi, kshortPhi, //! Phi in the range [0, 2pi)
                           [](float kshortPx, float kshortPy) -> float { return RecoDecay::phi(kshortPx, kshortPy); });

} // namespace kstarCore

DECLARE_SOA_TABLE(KStarCores, "AOD", "KSTARCORES",
                  kstarCore::PhotonV0ID, kstarCore::KShortV0ID,
                  kstarCore::X, kstarCore::Y, kstarCore::Z, kstarCore::DCADaughters,
                  kstarCore::PhotonPx, kstarCore::PhotonPy, kstarCore::PhotonPz, kstarCore::PhotonMass,
                  kstarCore::KShortPx, kstarCore::KShortPy, kstarCore::KShortPz, kstarCore::KShortMass,

                  // Dynamic columns
                  kstarCore::Px<kstarCore::PhotonPx, kstarCore::KShortPx>,
                  kstarCore::Py<kstarCore::PhotonPy, kstarCore::KShortPy>,
                  kstarCore::Pz<kstarCore::PhotonPz, kstarCore::KShortPz>,
                  kstarCore::Pt<kstarCore::PhotonPx, kstarCore::PhotonPy, kstarCore::KShortPx, kstarCore::KShortPy>,
                  kstarCore::P<kstarCore::PhotonPx, kstarCore::PhotonPy, kstarCore::PhotonPz, kstarCore::KShortPx, kstarCore::KShortPy, kstarCore::KShortPz>,
                  kstarCore::KStarMass<kstarCore::PhotonPx, kstarCore::PhotonPy, kstarCore::PhotonPz, kstarCore::KShortPx, kstarCore::KShortPy, kstarCore::KShortPz>,
                  kstarCore::KStarY<kstarCore::PhotonPx, kstarCore::PhotonPy, kstarCore::PhotonPz, kstarCore::KShortPx, kstarCore::KShortPy, kstarCore::KShortPz>,
                  kstarCore::Phi<kstarCore::PhotonPx, kstarCore::PhotonPy, kstarCore::KShortPx, kstarCore::KShortPy>,
                  kstarCore::Eta<kstarCore::PhotonPx, kstarCore::PhotonPy, kstarCore::PhotonPz, kstarCore::KShortPx, kstarCore::KShortPy, kstarCore::KShortPz>,
                  kstarCore::Radius<kstarCore::X, kstarCore::Y>,
                  kstarCore::OPAngle<kstarCore::PhotonPx, kstarCore::PhotonPy, kstarCore::PhotonPz, kstarCore::KShortPx, kstarCore::KShortPy, kstarCore::KShortPz>,
                  kstarCore::OPAngleKShortKStar<kstarCore::PhotonPx, kstarCore::PhotonPy, kstarCore::PhotonPz, kstarCore::KShortPx, kstarCore::KShortPy, kstarCore::KShortPz>,
                  kstarCore::OPAnglePhotonKStar<kstarCore::PhotonPx, kstarCore::PhotonPy, kstarCore::PhotonPz, kstarCore::KShortPx, kstarCore::KShortPy, kstarCore::KShortPz>,

                  kstarCore::PhotonPt<kstarCore::PhotonPx, kstarCore::PhotonPy>,
                  kstarCore::PhotonP<kstarCore::PhotonPx, kstarCore::PhotonPy, kstarCore::PhotonPz>,
                  kstarCore::PhotonEta<kstarCore::PhotonPx, kstarCore::PhotonPy, kstarCore::PhotonPz>,
                  kstarCore::PhotonY<kstarCore::PhotonPx, kstarCore::PhotonPy, kstarCore::PhotonPz>,
                  kstarCore::PhotonPhi<kstarCore::PhotonPx, kstarCore::PhotonPy>,

                  kstarCore::KShortPt<kstarCore::KShortPx, kstarCore::KShortPy>,
                  kstarCore::KShortP<kstarCore::KShortPx, kstarCore::KShortPy, kstarCore::KShortPz>,
                  kstarCore::KShortEta<kstarCore::KShortPx, kstarCore::KShortPy, kstarCore::KShortPz>,
                  kstarCore::KShortY<kstarCore::KShortPx, kstarCore::KShortPy, kstarCore::KShortPz>,
                  kstarCore::KShortPhi<kstarCore::KShortPx, kstarCore::KShortPy>);

// For KStar extra info
namespace kshortExtra
{
DECLARE_SOA_COLUMN(KShortQt, kshortQt, float);
DECLARE_SOA_COLUMN(KShortAlpha, kshortAlpha, float);
DECLARE_SOA_COLUMN(KShortLifeTime, kshortLifeTime, float);
DECLARE_SOA_COLUMN(KShortRadius, kshortRadius, float);
DECLARE_SOA_COLUMN(KShortCosPA, kshortCosPA, float);
DECLARE_SOA_COLUMN(KShortDCADau, kshortDCADau, float);
DECLARE_SOA_COLUMN(KShortDCANegPV, kshortDCANegPV, float);
DECLARE_SOA_COLUMN(KShortDCAPosPV, kshortDCAPosPV, float);
DECLARE_SOA_COLUMN(KShortPosPiTPCNSigma, kshortPosPiTPCNSigma, float);
DECLARE_SOA_COLUMN(KShortNegPiTPCNSigma, kshortNegPiTPCNSigma, float);
// // DECLARE_SOA_COLUMN(KShortPosPiTOFNSigma, kshortPosPiTOFNSigma, float);
// DECLARE_SOA_COLUMN(KShortNegPiTOFNSigma, kshortNegPiTOFNSigma, float);
DECLARE_SOA_COLUMN(KShortPiTOFNSigma, kshortPiTOFNSigma, float);
DECLARE_SOA_COLUMN(KShortPosTPCCrossedRows, kshortPosTPCCrossedRows, uint8_t);
DECLARE_SOA_COLUMN(KShortNegTPCCrossedRows, kshortNegTPCCrossedRows, uint8_t);
DECLARE_SOA_COLUMN(KShortPosEta, kshortPosEta, float);
DECLARE_SOA_COLUMN(KShortNegEta, kshortNegEta, float);
DECLARE_SOA_COLUMN(KShortPosITSCls, kshortPosITSCls, int);
DECLARE_SOA_COLUMN(KShortNegITSCls, kshortNegITSCls, int);
DECLARE_SOA_COLUMN(KShortPosITSChi2PerNcl, kshortPosChi2PerNcl, float);
DECLARE_SOA_COLUMN(KShortNegITSChi2PerNcl, kshortNegChi2PerNcl, float);
DECLARE_SOA_COLUMN(KShortPosTrackCode, kshortPosTrackCode, uint8_t);
DECLARE_SOA_COLUMN(KShortNegTrackCode, kshortNegTrackCode, uint8_t);
DECLARE_SOA_COLUMN(KShortV0Type, kshortV0Type, uint8_t);
} // namespace kshortExtra

DECLARE_SOA_TABLE(KShortExtras, "AOD", "KSHORT",
                  kshortExtra::KShortQt,
                  kshortExtra::KShortAlpha,
                  kshortExtra::KShortLifeTime,
                  kshortExtra::KShortRadius,
                  kshortExtra::KShortCosPA,
                  kshortExtra::KShortDCADau,
                  kshortExtra::KShortDCANegPV,
                  kshortExtra::KShortDCAPosPV,
                  kshortExtra::KShortPosPiTPCNSigma,
                  kshortExtra::KShortNegPiTPCNSigma,
                  // kshortExtra::KShortPosPiTOFNSigma,
                  // kshortExtra::KShortNegPiTOFNSigma,
                  kshortExtra::KShortPiTOFNSigma,
                  kshortExtra::KShortPosTPCCrossedRows,
                  kshortExtra::KShortNegTPCCrossedRows,
                  kshortExtra::KShortPosEta,
                  kshortExtra::KShortNegEta,
                  kshortExtra::KShortPosITSCls,
                  kshortExtra::KShortNegITSCls,
                  kshortExtra::KShortPosITSChi2PerNcl,
                  kshortExtra::KShortNegITSChi2PerNcl,
                  kshortExtra::KShortPosTrackCode,
                  kshortExtra::KShortNegTrackCode,
                  kshortExtra::KShortV0Type);

// For KStar extra info
namespace kstarPhotonExtra
{
DECLARE_SOA_COLUMN(PhotonQt, photonQt, float);
DECLARE_SOA_COLUMN(PhotonAlpha, photonAlpha, float);
DECLARE_SOA_COLUMN(PhotonCosPA, photonCosPA, float);
DECLARE_SOA_COLUMN(PhotonDCADau, photonDCADau, float);
DECLARE_SOA_COLUMN(PhotonDCANegPV, photonDCANegPV, float);
DECLARE_SOA_COLUMN(PhotonDCAPosPV, photonDCAPosPV, float);
DECLARE_SOA_COLUMN(PhotonRadius, photonRadius, float);
DECLARE_SOA_COLUMN(PhotonZconv, photonZconv, float);
DECLARE_SOA_COLUMN(PhotonPosTPCNSigmaEl, photonPosTPCNSigmaEl, float);
DECLARE_SOA_COLUMN(PhotonNegTPCNSigmaEl, photonNegTPCNSigmaEl, float);
DECLARE_SOA_COLUMN(PhotonPosTPCCrossedRows, photonPosTPCCrossedRows, uint8_t);
DECLARE_SOA_COLUMN(PhotonNegTPCCrossedRows, photonNegTPCCrossedRows, uint8_t);
DECLARE_SOA_COLUMN(PhotonPosEta, photonPosEta, float);
DECLARE_SOA_COLUMN(PhotonNegEta, photonNegEta, float);
DECLARE_SOA_COLUMN(PhotonPsiPair, photonPsiPair, float);
DECLARE_SOA_COLUMN(PhotonPosITSCls, photonPosITSCls, int);
DECLARE_SOA_COLUMN(PhotonNegITSCls, photonNegITSCls, int);
DECLARE_SOA_COLUMN(PhotonPosITSChi2PerNcl, photonPosITSChi2PerNcl, float);
DECLARE_SOA_COLUMN(PhotonNegITSChi2PerNcl, photonNegITSChi2PerNcl, float);
DECLARE_SOA_COLUMN(PhotonPosTrackCode, photonPosTrackCode, uint8_t);
DECLARE_SOA_COLUMN(PhotonNegTrackCode, photonNegTrackCode, uint8_t);
DECLARE_SOA_COLUMN(PhotonV0Type, photonV0Type, uint8_t);
} // namespace kstarPhotonExtra

DECLARE_SOA_TABLE(KStarPhotonExtras, "AOD", "KSTARPHOTON",
                  kstarPhotonExtra::PhotonQt,
                  kstarPhotonExtra::PhotonAlpha,
                  kstarPhotonExtra::PhotonCosPA,
                  kstarPhotonExtra::PhotonDCADau,
                  kstarPhotonExtra::PhotonDCANegPV,
                  kstarPhotonExtra::PhotonDCAPosPV,
                  kstarPhotonExtra::PhotonRadius,
                  kstarPhotonExtra::PhotonZconv,
                  kstarPhotonExtra::PhotonPosTPCNSigmaEl,
                  kstarPhotonExtra::PhotonNegTPCNSigmaEl,
                  kstarPhotonExtra::PhotonPosTPCCrossedRows,
                  kstarPhotonExtra::PhotonNegTPCCrossedRows,
                  kstarPhotonExtra::PhotonPosEta,
                  kstarPhotonExtra::PhotonNegEta,
                  kstarPhotonExtra::PhotonPsiPair,
                  kstarPhotonExtra::PhotonPosITSCls,
                  kstarPhotonExtra::PhotonNegITSCls,
                  kstarPhotonExtra::PhotonPosITSChi2PerNcl,
                  kstarPhotonExtra::PhotonNegITSChi2PerNcl,
                  kstarPhotonExtra::PhotonPosTrackCode,
                  kstarPhotonExtra::PhotonNegTrackCode,
                  kstarPhotonExtra::PhotonV0Type);

// For Photon extra info
namespace sigma0PhotonExtra
{
//______________________________________________________
// REGULAR COLUMNS FOR SIGMA0PHOTON
DECLARE_SOA_COLUMN(PhotonQt, photonQt, float);
DECLARE_SOA_COLUMN(PhotonAlpha, photonAlpha, float);
DECLARE_SOA_COLUMN(PhotonCosPA, photonCosPA, float);
DECLARE_SOA_COLUMN(PhotonDCADau, photonDCADau, float);
DECLARE_SOA_COLUMN(PhotonDCANegPV, photonDCANegPV, float);
DECLARE_SOA_COLUMN(PhotonDCAPosPV, photonDCAPosPV, float);
DECLARE_SOA_COLUMN(PhotonRadius, photonRadius, float);
DECLARE_SOA_COLUMN(PhotonZconv, photonZconv, float);
DECLARE_SOA_COLUMN(PhotonPosTPCNSigmaEl, photonPosTPCNSigmaEl, float);
DECLARE_SOA_COLUMN(PhotonNegTPCNSigmaEl, photonNegTPCNSigmaEl, float);
DECLARE_SOA_COLUMN(PhotonPosTPCCrossedRows, photonPosTPCCrossedRows, uint8_t);
DECLARE_SOA_COLUMN(PhotonNegTPCCrossedRows, photonNegTPCCrossedRows, uint8_t);
DECLARE_SOA_COLUMN(PhotonPosEta, photonPosEta, float);
DECLARE_SOA_COLUMN(PhotonNegEta, photonNegEta, float);
DECLARE_SOA_COLUMN(PhotonPsiPair, photonPsiPair, float);
DECLARE_SOA_COLUMN(PhotonPosITSCls, photonPosITSCls, int);
DECLARE_SOA_COLUMN(PhotonNegITSCls, photonNegITSCls, int);
DECLARE_SOA_COLUMN(PhotonPosITSChi2PerNcl, photonPosITSChi2PerNcl, float);
DECLARE_SOA_COLUMN(PhotonNegITSChi2PerNcl, photonNegITSChi2PerNcl, float);
DECLARE_SOA_COLUMN(PhotonPosTrackCode, photonPosTrackCode, uint8_t);
DECLARE_SOA_COLUMN(PhotonNegTrackCode, photonNegTrackCode, uint8_t);
DECLARE_SOA_COLUMN(PhotonV0Type, photonV0Type, uint8_t);

} // namespace sigma0PhotonExtra

DECLARE_SOA_TABLE(Sigma0PhotonExtras, "AOD", "SIGMA0PHOTON",
                  sigma0PhotonExtra::PhotonQt,
                  sigma0PhotonExtra::PhotonAlpha,
                  sigma0PhotonExtra::PhotonCosPA,
                  sigma0PhotonExtra::PhotonDCADau,
                  sigma0PhotonExtra::PhotonDCANegPV,
                  sigma0PhotonExtra::PhotonDCAPosPV,
                  sigma0PhotonExtra::PhotonRadius,
                  sigma0PhotonExtra::PhotonZconv,
                  sigma0PhotonExtra::PhotonPosTPCNSigmaEl,
                  sigma0PhotonExtra::PhotonNegTPCNSigmaEl,
                  sigma0PhotonExtra::PhotonPosTPCCrossedRows,
                  sigma0PhotonExtra::PhotonNegTPCCrossedRows,
                  sigma0PhotonExtra::PhotonPosEta,
                  sigma0PhotonExtra::PhotonNegEta,
                  sigma0PhotonExtra::PhotonPsiPair,
                  sigma0PhotonExtra::PhotonPosITSCls,
                  sigma0PhotonExtra::PhotonNegITSCls,
                  sigma0PhotonExtra::PhotonPosITSChi2PerNcl,
                  sigma0PhotonExtra::PhotonNegITSChi2PerNcl,
                  sigma0PhotonExtra::PhotonPosTrackCode,
                  sigma0PhotonExtra::PhotonNegTrackCode,
                  sigma0PhotonExtra::PhotonV0Type);

// For EMCal Photon extra info
namespace sigma0EMPhoton
{
//______________________________________________________
// REGULAR COLUMNS FOR SIGMA0EMPHOTON
DECLARE_SOA_COLUMN(PhotonID, photonID, int);
DECLARE_SOA_COLUMN(PhotonEnergy, photonEnergy, float);
DECLARE_SOA_COLUMN(PhotonEMCEta, photonEMCEta, float);
DECLARE_SOA_COLUMN(PhotonEMCPhi, photonEMCPhi, float);
DECLARE_SOA_COLUMN(PhotonM02, photonM02, float);
DECLARE_SOA_COLUMN(PhotonM20, photonM20, float);
DECLARE_SOA_COLUMN(PhotonNCells, photonNCells, int);
DECLARE_SOA_COLUMN(PhotonTime, photonTime, float);
DECLARE_SOA_COLUMN(PhotonIsExotic, photonIsExotic, bool);
DECLARE_SOA_COLUMN(PhotonDistToBad, photonDistToBad, float);
DECLARE_SOA_COLUMN(PhotonNLM, photonNLM, int);
DECLARE_SOA_COLUMN(PhotonDefinition, photonDefinition, int);
DECLARE_SOA_COLUMN(PhotonHasAssocTrk, photonHasAssocTrk, bool);

} // namespace sigma0EMPhoton

DECLARE_SOA_TABLE(Sigma0EMPhotons, "AOD", "SIGMA0EMPHOTON",
                  sigma0EMPhoton::PhotonID,
                  sigma0EMPhoton::PhotonEnergy,
                  sigma0EMPhoton::PhotonEMCEta,
                  sigma0EMPhoton::PhotonEMCPhi,
                  sigma0EMPhoton::PhotonM02,
                  sigma0EMPhoton::PhotonM20,
                  sigma0EMPhoton::PhotonNCells,
                  sigma0EMPhoton::PhotonTime,
                  sigma0EMPhoton::PhotonIsExotic,
                  sigma0EMPhoton::PhotonDistToBad,
                  sigma0EMPhoton::PhotonNLM,
                  sigma0EMPhoton::PhotonDefinition,
                  sigma0EMPhoton::PhotonHasAssocTrk);

// For Lambda extra info
namespace sigma0LambdaExtra
{
DECLARE_SOA_COLUMN(LambdaQt, lambdaQt, float);
DECLARE_SOA_COLUMN(LambdaAlpha, lambdaAlpha, float);
DECLARE_SOA_COLUMN(LambdaLifeTime, lambdaLifeTime, float);
DECLARE_SOA_COLUMN(LambdaRadius, lambdaRadius, float);
DECLARE_SOA_COLUMN(LambdaCosPA, lambdaCosPA, float);
DECLARE_SOA_COLUMN(LambdaDCADau, lambdaDCADau, float);
DECLARE_SOA_COLUMN(LambdaDCANegPV, lambdaDCANegPV, float);
DECLARE_SOA_COLUMN(LambdaDCAPosPV, lambdaDCAPosPV, float);
DECLARE_SOA_COLUMN(LambdaPosPrTPCNSigma, lambdaPosPrTPCNSigma, float);
DECLARE_SOA_COLUMN(LambdaPosPiTPCNSigma, lambdaPosPiTPCNSigma, float);
DECLARE_SOA_COLUMN(LambdaNegPrTPCNSigma, lambdaNegPrTPCNSigma, float);
DECLARE_SOA_COLUMN(LambdaNegPiTPCNSigma, lambdaNegPiTPCNSigma, float);
DECLARE_SOA_COLUMN(LambdaPrTOFNSigma, lambdaPrTOFNSigma, float);
DECLARE_SOA_COLUMN(LambdaPiTOFNSigma, lambdaPiTOFNSigma, float);
DECLARE_SOA_COLUMN(ALambdaPrTOFNSigma, aLambdaPrTOFNSigma, float);
DECLARE_SOA_COLUMN(ALambdaPiTOFNSigma, aLambdaPiTOFNSigma, float);
DECLARE_SOA_COLUMN(LambdaPosTPCCrossedRows, lambdaPosTPCCrossedRows, uint8_t);
DECLARE_SOA_COLUMN(LambdaNegTPCCrossedRows, lambdaNegTPCCrossedRows, uint8_t);
DECLARE_SOA_COLUMN(LambdaPosEta, lambdaPosEta, float);
DECLARE_SOA_COLUMN(LambdaNegEta, lambdaNegEta, float);
DECLARE_SOA_COLUMN(LambdaPosITSCls, lambdaPosITSCls, int);
DECLARE_SOA_COLUMN(LambdaNegITSCls, lambdaNegITSCls, int);
DECLARE_SOA_COLUMN(LambdaPosITSChi2PerNcl, lambdaPosChi2PerNcl, float);
DECLARE_SOA_COLUMN(LambdaNegITSChi2PerNcl, lambdaNegChi2PerNcl, float);
DECLARE_SOA_COLUMN(LambdaPosTrackCode, lambdaPosTrackCode, uint8_t);
DECLARE_SOA_COLUMN(LambdaNegTrackCode, lambdaNegTrackCode, uint8_t);
DECLARE_SOA_COLUMN(LambdaV0Type, lambdaV0Type, uint8_t);

} // namespace sigma0LambdaExtra

DECLARE_SOA_TABLE(Sigma0LambdaExtras, "AOD", "SIGMA0LAMBDA",
                  sigma0LambdaExtra::LambdaQt,
                  sigma0LambdaExtra::LambdaAlpha,
                  sigma0LambdaExtra::LambdaLifeTime,
                  sigma0LambdaExtra::LambdaRadius,
                  sigma0LambdaExtra::LambdaCosPA,
                  sigma0LambdaExtra::LambdaDCADau,
                  sigma0LambdaExtra::LambdaDCANegPV,
                  sigma0LambdaExtra::LambdaDCAPosPV,
                  sigma0LambdaExtra::LambdaPosPrTPCNSigma,
                  sigma0LambdaExtra::LambdaPosPiTPCNSigma,
                  sigma0LambdaExtra::LambdaNegPrTPCNSigma,
                  sigma0LambdaExtra::LambdaNegPiTPCNSigma,
                  sigma0LambdaExtra::LambdaPrTOFNSigma,
                  sigma0LambdaExtra::LambdaPiTOFNSigma,
                  sigma0LambdaExtra::ALambdaPrTOFNSigma,
                  sigma0LambdaExtra::ALambdaPiTOFNSigma,
                  sigma0LambdaExtra::LambdaPosTPCCrossedRows,
                  sigma0LambdaExtra::LambdaNegTPCCrossedRows,
                  sigma0LambdaExtra::LambdaPosEta,
                  sigma0LambdaExtra::LambdaNegEta,
                  sigma0LambdaExtra::LambdaPosITSCls,
                  sigma0LambdaExtra::LambdaNegITSCls,
                  sigma0LambdaExtra::LambdaPosITSChi2PerNcl,
                  sigma0LambdaExtra::LambdaNegITSChi2PerNcl,
                  sigma0LambdaExtra::LambdaPosTrackCode,
                  sigma0LambdaExtra::LambdaNegTrackCode,
                  sigma0LambdaExtra::LambdaV0Type);

// for MC
namespace sigma0MCCore
{
DECLARE_SOA_COLUMN(ParticleIdMC, particleIdMC, int); //! V0 Particle ID
DECLARE_SOA_COLUMN(MCradius, mcradius, float);
DECLARE_SOA_COLUMN(PDGCode, pdgCode, int);
DECLARE_SOA_COLUMN(PDGCodeMother, pdgCodeMother, int);
DECLARE_SOA_COLUMN(MCprocess, mcprocess, int);
DECLARE_SOA_COLUMN(IsProducedByGenerator, isProducedByGenerator, bool);

DECLARE_SOA_COLUMN(PhotonMCPx, photonmcpx, float);
DECLARE_SOA_COLUMN(PhotonMCPy, photonmcpy, float);
DECLARE_SOA_COLUMN(PhotonMCPz, photonmcpz, float);
DECLARE_SOA_COLUMN(PhotonAmplitudeA, photonAmplitudeA, float); // Energy fraction deposited by a particle inside this calo cell.
DECLARE_SOA_COLUMN(PhotonPDGCodePos, photonPDGCodePos, int);
DECLARE_SOA_COLUMN(PhotonPDGCodeNeg, photonPDGCodeNeg, int);
DECLARE_SOA_COLUMN(IsPhotonPrimary, isPhotonPrimary, bool);
DECLARE_SOA_COLUMN(PhotonPDGCode, photonPDGCode, int);
DECLARE_SOA_COLUMN(PhotonPDGCodeMother, photonPDGCodeMother, int);
DECLARE_SOA_COLUMN(PhotonIsCorrectlyAssoc, photonIsCorrectlyAssoc, bool);

DECLARE_SOA_COLUMN(LambdaMCPx, lambdamcpx, float);
DECLARE_SOA_COLUMN(LambdaMCPy, lambdamcpy, float);
DECLARE_SOA_COLUMN(LambdaMCPz, lambdamcpz, float);
DECLARE_SOA_COLUMN(IsLambdaPrimary, isLambdaPrimary, bool);
DECLARE_SOA_COLUMN(LambdaPDGCodePos, lambdaPDGCodePos, int);
DECLARE_SOA_COLUMN(LambdaPDGCodeNeg, lambdaPDGCodeNeg, int);
DECLARE_SOA_COLUMN(LambdaPDGCode, lambdaPDGCode, int);
DECLARE_SOA_COLUMN(LambdaPDGCodeMother, lambdaPDGCodeMother, int);
DECLARE_SOA_COLUMN(LambdaIsCorrectlyAssoc, lambdaIsCorrectlyAssoc, bool);

DECLARE_SOA_DYNAMIC_COLUMN(IsSigma0, isSigma0,                                             //! IsSigma0
                           [](int pdgCode) -> bool { return pdgCode == PDG_t::kSigma0; }); // 3212

DECLARE_SOA_DYNAMIC_COLUMN(IsAntiSigma0, isAntiSigma0,                                        //! IsASigma0
                           [](int pdgCode) -> bool { return pdgCode == PDG_t::kSigma0Bar; }); //-3212

DECLARE_SOA_DYNAMIC_COLUMN(IsLambdaStar, isLambdaStar,                           //! IsLambdaStar
                           [](int pdgCode) -> bool { return pdgCode == 3124; }); // PYTHIA8 code for Lambda(1520)

DECLARE_SOA_DYNAMIC_COLUMN(IsAntiLambdaStar, isAntiLambdaStar,                    //! IsAntiLambdaStar
                           [](int pdgCode) -> bool { return pdgCode == -3124; }); // PYTHIA8 code for AntiLambda(1520)

DECLARE_SOA_DYNAMIC_COLUMN(MCPx, mcpx, //! Sigma0 px
                           [](float photonMCPx, float lambdaMCPx) -> float { return photonMCPx + lambdaMCPx; });
DECLARE_SOA_DYNAMIC_COLUMN(MCPy, mcpy, //! Sigma0 py
                           [](float photonMCPy, float lambdaMCPy) -> float { return photonMCPy + lambdaMCPy; });
DECLARE_SOA_DYNAMIC_COLUMN(MCPz, mcpz, //! Sigma0 pz
                           [](float photonMCPz, float lambdaMCPz) -> float { return photonMCPz + lambdaMCPz; });

DECLARE_SOA_DYNAMIC_COLUMN(MCPt, mcpt,
                           [](float photonMCPx, float photonMCPy, float lambdaMCPx, float lambdaMCPy) -> float {
                             return RecoDecay::pt(std::array{photonMCPx + lambdaMCPx, photonMCPy + lambdaMCPy});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(MCP, mcp, //! Total momentum in GeV/c
                           [](float photonMCPx, float photonMCPy, float photonMCPz, float lambdaMCPx, float lambdaMCPy, float lambdaMCPz) -> float {
                             return RecoDecay::sqrtSumOfSquares(photonMCPx + lambdaMCPx, photonMCPy + lambdaMCPy, photonMCPz + lambdaMCPz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Sigma0MCMass, sigma0MCMass,
                           [](float photonMCPx, float photonMCPy, float photonMCPz, float lambdaMCPx, float lambdaMCPy, float lambdaMCPz) -> float {
                             std::array<float, 3> pVecPhotons{photonMCPx, photonMCPy, photonMCPz};
                             std::array<float, 3> pVecLambda{lambdaMCPx, lambdaMCPy, lambdaMCPz};
                             auto arrMom = std::array{pVecPhotons, pVecLambda};
                             return RecoDecay::m(arrMom, std::array{o2::constants::physics::MassPhoton, o2::constants::physics::MassLambda0});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Sigma0MCY, sigma0MCY,
                           [](float photonMCPx, float photonMCPy, float photonMCPz, float lambdaMCPx, float lambdaMCPy, float lambdaMCPz) -> float {
                             return RecoDecay::y(std::array{photonMCPx + lambdaMCPx, photonMCPy + lambdaMCPy, photonMCPz + lambdaMCPz}, o2::constants::physics::MassSigma0);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(LambdaStarMCY, lambdaStarMCY,
                           [](float photonMCPx, float photonMCPy, float photonMCPz, float lambdaMCPx, float lambdaMCPy, float lambdaMCPz) -> float {
                             return RecoDecay::y(std::array{photonMCPx + lambdaMCPx, photonMCPy + lambdaMCPy, photonMCPz + lambdaMCPz}, o2::constants::physics::MassLambda1520);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(MCPhi, mcphi, //! Phi in the range [0, 2pi)
                           [](float photonMCPx, float photonMCPy, float lambdaMCPx, float lambdaMCPy) -> float { return RecoDecay::phi(photonMCPx + lambdaMCPx, photonMCPy + lambdaMCPy); });

DECLARE_SOA_DYNAMIC_COLUMN(MCEta, mceta, //! Pseudorapidity
                           [](float photonMCPx, float photonMCPy, float photonMCPz, float lambdaMCPx, float lambdaMCPy, float lambdaMCPz) -> float {
                             return RecoDecay::eta(std::array{photonMCPx + lambdaMCPx, photonMCPy + lambdaMCPy, photonMCPz + lambdaMCPz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(MCOPAngle, mcopAngle,
                           [](float photonMCPx, float photonMCPy, float photonMCPz, float lambdaMCPx, float lambdaMCPy, float lambdaMCPz) {
                             TVector3 v1(photonMCPx, photonMCPy, photonMCPz);
                             TVector3 v2(lambdaMCPx, lambdaMCPy, lambdaMCPz);
                             return v1.Angle(v2);
                           });

// Photon
DECLARE_SOA_DYNAMIC_COLUMN(PhotonMCPt, photonmcpt, //! Transverse momentum in GeV/c
                           [](float photonMCPx, float photonMCPy) -> float {
                             return RecoDecay::sqrtSumOfSquares(photonMCPx, photonMCPy);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(PhotonMCP, photonmcp, //! Total momentum in GeV/c
                           [](float photonMCPx, float photonMCPy, float photonMCPz) -> float {
                             return RecoDecay::sqrtSumOfSquares(photonMCPx, photonMCPy, photonMCPz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(PhotonMCEta, photonMCEta, //! Pseudorapidity, conditionally defined to avoid FPEs
                           [](float photonMCPx, float photonMCPy, float photonMCPz) -> float {
                             return RecoDecay::eta(std::array{photonMCPx, photonMCPy, photonMCPz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(PhotonMCY, photonMCY, //! Rapidity
                           [](float photonMCPx, float photonMCPy, float photonMCPz) -> float {
                             return RecoDecay::y(std::array{photonMCPx, photonMCPy, photonMCPz}, o2::constants::physics::MassGamma);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(PhotonMCPhi, photonMCPhi, //! Phi in the range [0, 2pi)
                           [](float photonMCPx, float photonMCPy) -> float { return RecoDecay::phi(photonMCPx, photonMCPy); });

// Lambda/ALambda
DECLARE_SOA_DYNAMIC_COLUMN(LambdaMCPt, lambdamcpt, //! Transverse momentum in GeV/c
                           [](float lambdaMCPx, float lambdaMCPy) -> float {
                             return RecoDecay::sqrtSumOfSquares(lambdaMCPx, lambdaMCPy);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(LambdaMCP, lambdamcp, //! Total momentum in GeV/c
                           [](float lambdaMCPx, float lambdaMCPy, float lambdaMCPz) -> float {
                             return RecoDecay::sqrtSumOfSquares(lambdaMCPx, lambdaMCPy, lambdaMCPz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(LambdaMCEta, lambdaMCEta, //! Pseudorapidity, conditionally defined to avoid FPEs
                           [](float lambdaMCPx, float lambdaMCPy, float lambdaMCPz) -> float {
                             return RecoDecay::eta(std::array{lambdaMCPx, lambdaMCPy, lambdaMCPz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(LambdaMCY, lambdaMCY, //! Rapidity
                           [](float lambdaMCPx, float lambdaMCPy, float lambdaMCPz) -> float {
                             return RecoDecay::y(std::array{lambdaMCPx, lambdaMCPy, lambdaMCPz}, o2::constants::physics::MassLambda);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(LambdaMCPhi, lambdaMCPhi, //! Phi in the range [0, 2pi)
                           [](float lambdaMCPx, float lambdaMCPy) -> float { return RecoDecay::phi(lambdaMCPx, lambdaMCPy); });

} // namespace sigma0MCCore

DECLARE_SOA_TABLE(Sigma0MCCores, "AOD", "SIGMA0MCCORES",
                  // MC particle index for debug
                  sigma0MCCore::ParticleIdMC,

                  // Basic properties
                  sigma0MCCore::MCradius, sigma0MCCore::PDGCode, sigma0MCCore::PDGCodeMother, sigma0MCCore::MCprocess, sigma0MCCore::IsProducedByGenerator,

                  sigma0MCCore::PhotonMCPx, sigma0MCCore::PhotonMCPy, sigma0MCCore::PhotonMCPz, sigma0MCCore::PhotonAmplitudeA,
                  sigma0MCCore::PhotonPDGCodePos, sigma0MCCore::PhotonPDGCodeNeg, sigma0MCCore::IsPhotonPrimary, sigma0MCCore::PhotonPDGCode, sigma0MCCore::PhotonPDGCodeMother, sigma0MCCore::PhotonIsCorrectlyAssoc,

                  sigma0MCCore::LambdaMCPx, sigma0MCCore::LambdaMCPy, sigma0MCCore::LambdaMCPz,
                  sigma0MCCore::LambdaPDGCodePos, sigma0MCCore::LambdaPDGCodeNeg, sigma0MCCore::IsLambdaPrimary, sigma0MCCore::LambdaPDGCode, sigma0MCCore::LambdaPDGCodeMother, sigma0MCCore::LambdaIsCorrectlyAssoc,

                  // Dynamic columns
                  sigma0MCCore::IsSigma0<sigma0MCCore::PDGCode>,
                  sigma0MCCore::IsAntiSigma0<sigma0MCCore::PDGCode>,
                  sigma0MCCore::IsLambdaStar<sigma0MCCore::PDGCode>,
                  sigma0MCCore::IsAntiLambdaStar<sigma0MCCore::PDGCode>,

                  sigma0MCCore::MCPx<sigma0MCCore::PhotonMCPx, sigma0MCCore::LambdaMCPx>,
                  sigma0MCCore::MCPy<sigma0MCCore::PhotonMCPy, sigma0MCCore::LambdaMCPy>,
                  sigma0MCCore::MCPz<sigma0MCCore::PhotonMCPz, sigma0MCCore::LambdaMCPz>,
                  sigma0MCCore::MCPt<sigma0MCCore::PhotonMCPx, sigma0MCCore::PhotonMCPy, sigma0MCCore::LambdaMCPx, sigma0MCCore::LambdaMCPy>,
                  sigma0MCCore::MCP<sigma0MCCore::PhotonMCPx, sigma0MCCore::PhotonMCPy, sigma0MCCore::PhotonMCPz, sigma0MCCore::LambdaMCPx, sigma0MCCore::LambdaMCPy, sigma0MCCore::LambdaMCPz>,
                  sigma0MCCore::Sigma0MCMass<sigma0MCCore::PhotonMCPx, sigma0MCCore::PhotonMCPy, sigma0MCCore::PhotonMCPz, sigma0MCCore::LambdaMCPx, sigma0MCCore::LambdaMCPy, sigma0MCCore::LambdaMCPz>,
                  sigma0MCCore::Sigma0MCY<sigma0MCCore::PhotonMCPx, sigma0MCCore::PhotonMCPy, sigma0MCCore::PhotonMCPz, sigma0MCCore::LambdaMCPx, sigma0MCCore::LambdaMCPy, sigma0MCCore::LambdaMCPz>,
                  sigma0MCCore::LambdaStarMCY<sigma0MCCore::PhotonMCPx, sigma0MCCore::PhotonMCPy, sigma0MCCore::PhotonMCPz, sigma0MCCore::LambdaMCPx, sigma0MCCore::LambdaMCPy, sigma0MCCore::LambdaMCPz>,
                  sigma0MCCore::MCPhi<sigma0MCCore::PhotonMCPx, sigma0MCCore::PhotonMCPy, sigma0MCCore::LambdaMCPx, sigma0MCCore::LambdaMCPy>,
                  sigma0MCCore::MCEta<sigma0MCCore::PhotonMCPx, sigma0MCCore::PhotonMCPy, sigma0MCCore::PhotonMCPz, sigma0MCCore::LambdaMCPx, sigma0MCCore::LambdaMCPy, sigma0MCCore::LambdaMCPz>,
                  sigma0MCCore::MCOPAngle<sigma0MCCore::PhotonMCPx, sigma0MCCore::PhotonMCPy, sigma0MCCore::PhotonMCPz, sigma0MCCore::LambdaMCPx, sigma0MCCore::LambdaMCPy, sigma0MCCore::LambdaMCPz>,

                  sigma0MCCore::PhotonMCPt<sigma0MCCore::PhotonMCPx, sigma0MCCore::PhotonMCPy>,
                  sigma0MCCore::PhotonMCP<sigma0MCCore::PhotonMCPx, sigma0MCCore::PhotonMCPy, sigma0MCCore::PhotonMCPz>,
                  sigma0MCCore::PhotonMCEta<sigma0MCCore::PhotonMCPx, sigma0MCCore::PhotonMCPy, sigma0MCCore::PhotonMCPz>,
                  sigma0MCCore::PhotonMCY<sigma0MCCore::PhotonMCPx, sigma0MCCore::PhotonMCPy, sigma0MCCore::PhotonMCPz>,
                  sigma0MCCore::PhotonMCPhi<sigma0MCCore::PhotonMCPx, sigma0MCCore::PhotonMCPy>,

                  sigma0MCCore::LambdaMCPt<sigma0MCCore::LambdaMCPx, sigma0MCCore::LambdaMCPy>,
                  sigma0MCCore::LambdaMCP<sigma0MCCore::LambdaMCPx, sigma0MCCore::LambdaMCPy, sigma0MCCore::LambdaMCPz>,
                  sigma0MCCore::LambdaMCEta<sigma0MCCore::LambdaMCPx, sigma0MCCore::LambdaMCPy, sigma0MCCore::LambdaMCPz>,
                  sigma0MCCore::LambdaMCY<sigma0MCCore::LambdaMCPx, sigma0MCCore::LambdaMCPy, sigma0MCCore::LambdaMCPz>,
                  sigma0MCCore::LambdaMCPhi<sigma0MCCore::LambdaMCPx, sigma0MCCore::LambdaMCPy>);

// for MC
namespace kstarMCCore
{
DECLARE_SOA_COLUMN(MCradius, mcradius, float);
DECLARE_SOA_COLUMN(PDGCode, pdgCode, int);
DECLARE_SOA_COLUMN(PDGCodeMother, pdgCodeMother, int);
DECLARE_SOA_COLUMN(MCprocess, mcprocess, int);
DECLARE_SOA_COLUMN(IsProducedByGenerator, isProducedByGenerator, bool);

DECLARE_SOA_COLUMN(PhotonMCPx, photonmcpx, float);
DECLARE_SOA_COLUMN(PhotonMCPy, photonmcpy, float);
DECLARE_SOA_COLUMN(PhotonMCPz, photonmcpz, float);
DECLARE_SOA_COLUMN(IsPhotonPrimary, isPhotonPrimary, bool);
DECLARE_SOA_COLUMN(PhotonPDGCode, photonPDGCode, int);
DECLARE_SOA_COLUMN(PhotonPDGCodeMother, photonPDGCodeMother, int);
DECLARE_SOA_COLUMN(PhotonPDGCodeGrandMother, photonPDGCodeGrandMother, int);
DECLARE_SOA_COLUMN(PhotonGlobalIndexGrandMother, photonGlobalIndexGrandMother, int);
DECLARE_SOA_COLUMN(PhotonIsCorrectlyAssoc, photonIsCorrectlyAssoc, bool);

DECLARE_SOA_COLUMN(KShortMCPx, kshortmcpx, float);
DECLARE_SOA_COLUMN(KShortMCPy, kshortmcpy, float);
DECLARE_SOA_COLUMN(KShortMCPz, kshortmcpz, float);
DECLARE_SOA_COLUMN(IsKShortPrimary, isKShortPrimary, bool);
DECLARE_SOA_COLUMN(KShortPDGCode, kshortPDGCode, int);
DECLARE_SOA_COLUMN(KShortPDGCodeMother, kshortPDGCodeMother, int);
DECLARE_SOA_COLUMN(KShortPDGCodeGrandMother, kshortPDGCodeGrandMother, int);
DECLARE_SOA_COLUMN(KShortGlobalIndexGrandMother, kshortGlobalIndexGrandMother, int);
DECLARE_SOA_COLUMN(KShortIsCorrectlyAssoc, kshortIsCorrectlyAssoc, bool);

DECLARE_SOA_DYNAMIC_COLUMN(IsKStar, isKStar,                                                                                  //! IsSigma0
                           [](int pdgCode) -> bool { return std::abs(pdgCode) == o2::constants::physics::Pdg::kK0Star892; }); // 313

DECLARE_SOA_DYNAMIC_COLUMN(MCPx, mcpx, //! Sigma0 px
                           [](float photonMCPx, float kshortMCPx) -> float { return photonMCPx + kshortMCPx; });
DECLARE_SOA_DYNAMIC_COLUMN(MCPy, mcpy, //! Sigma0 py
                           [](float photonMCPy, float kshortMCPy) -> float { return photonMCPy + kshortMCPy; });
DECLARE_SOA_DYNAMIC_COLUMN(MCPz, mcpz, //! Sigma0 pz
                           [](float photonMCPz, float kshortMCPz) -> float { return photonMCPz + kshortMCPz; });

DECLARE_SOA_DYNAMIC_COLUMN(MCPt, mcpt,
                           [](float photonMCPx, float photonMCPy, float kshortMCPx, float kshortMCPy) -> float {
                             return RecoDecay::pt(std::array{photonMCPx + kshortMCPx, photonMCPy + kshortMCPy});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(MCP, mcp, //! Total momentum in GeV/c
                           [](float photonMCPx, float photonMCPy, float photonMCPz, float kshortMCPx, float kshortMCPy, float kshortMCPz) -> float {
                             return RecoDecay::sqrtSumOfSquares(photonMCPx + kshortMCPx, photonMCPy + kshortMCPy, photonMCPz + kshortMCPz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(KStarMCMass, kstarMCMass,
                           [](float photonMCPx, float photonMCPy, float photonMCPz, float kshortMCPx, float kshortMCPy, float kshortMCPz) -> float {
                             std::array<float, 3> pVecPhotons{photonMCPx, photonMCPy, photonMCPz};
                             std::array<float, 3> pVecKShort{kshortMCPx, kshortMCPy, kshortMCPz};
                             auto arrMom = std::array{pVecPhotons, pVecKShort};
                             return RecoDecay::m(arrMom, std::array{o2::constants::physics::MassPhoton, o2::constants::physics::MassKaonNeutral});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(KStarMCY, kstarMCY,
                           [](float photonMCPx, float photonMCPy, float photonMCPz, float kshortMCPx, float kshortMCPy, float kshortMCPz) -> float {
                             return RecoDecay::y(std::array{photonMCPx + kshortMCPx, photonMCPy + kshortMCPy, photonMCPz + kshortMCPz}, o2::constants::physics::MassK0Star892);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(MCPhi, mcphi, //! Phi in the range [0, 2pi)
                           [](float photonMCPx, float photonMCPy, float kshortMCPx, float kshortMCPy) -> float { return RecoDecay::phi(photonMCPx + kshortMCPx, photonMCPy + kshortMCPy); });

DECLARE_SOA_DYNAMIC_COLUMN(MCEta, mceta, //! Pseudorapidity
                           [](float photonMCPx, float photonMCPy, float photonMCPz, float kshortMCPx, float kshortMCPy, float kshortMCPz) -> float {
                             return RecoDecay::eta(std::array{photonMCPx + kshortMCPx, photonMCPy + kshortMCPy, photonMCPz + kshortMCPz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(MCOPAngle, mcopAngle,
                           [](float photonMCPx, float photonMCPy, float photonMCPz, float kshortMCPx, float kshortMCPy, float kshortMCPz) {
                             TVector3 v1(photonMCPx, photonMCPy, photonMCPz);
                             TVector3 v2(kshortMCPx, kshortMCPy, kshortMCPz);
                             return v1.Angle(v2);
                           });

// Photon
DECLARE_SOA_DYNAMIC_COLUMN(PhotonMCPt, photonmcpt, //! Transverse momentum in GeV/c
                           [](float photonMCPx, float photonMCPy) -> float {
                             return RecoDecay::sqrtSumOfSquares(photonMCPx, photonMCPy);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(PhotonMCP, photonmcp, //! Total momentum in GeV/c
                           [](float photonMCPx, float photonMCPy, float photonMCPz) -> float {
                             return RecoDecay::sqrtSumOfSquares(photonMCPx, photonMCPy, photonMCPz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(PhotonMCEta, photonMCEta, //! Pseudorapidity, conditionally defined to avoid FPEs
                           [](float photonMCPx, float photonMCPy, float photonMCPz) -> float {
                             return RecoDecay::eta(std::array{photonMCPx, photonMCPy, photonMCPz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(PhotonMCY, photonMCY, //! Rapidity
                           [](float photonMCPx, float photonMCPy, float photonMCPz) -> float {
                             return RecoDecay::y(std::array{photonMCPx, photonMCPy, photonMCPz}, o2::constants::physics::MassGamma);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(PhotonMCPhi, photonMCPhi, //! Phi in the range [0, 2pi)
                           [](float photonMCPx, float photonMCPy) -> float { return RecoDecay::phi(photonMCPx, photonMCPy); });

// KShort
DECLARE_SOA_DYNAMIC_COLUMN(KShortMCPt, kshortmcpt, //! Transverse momentum in GeV/c
                           [](float kshortMCPx, float kshortMCPy) -> float {
                             return RecoDecay::sqrtSumOfSquares(kshortMCPx, kshortMCPy);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(KShortMCP, kshortmcp, //! Total momentum in GeV/c
                           [](float kshortMCPx, float kshortMCPy, float kshortMCPz) -> float {
                             return RecoDecay::sqrtSumOfSquares(kshortMCPx, kshortMCPy, kshortMCPz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(KShortMCEta, kshortMCEta, //! Pseudorapidity, conditionally defined to avoid FPEs
                           [](float kshortMCPx, float kshortMCPy, float kshortMCPz) -> float {
                             return RecoDecay::eta(std::array{kshortMCPx, kshortMCPy, kshortMCPz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(KShortMCY, kshortMCY, //! Rapidity
                           [](float kshortMCPx, float kshortMCPy, float kshortMCPz) -> float {
                             return RecoDecay::y(std::array{kshortMCPx, kshortMCPy, kshortMCPz}, o2::constants::physics::MassKaonNeutral);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(KShortMCPhi, kshortMCPhi, //! Phi in the range [0, 2pi)
                           [](float kshortMCPx, float kshortMCPy) -> float { return RecoDecay::phi(kshortMCPx, kshortMCPy); });

} // namespace kstarMCCore

DECLARE_SOA_TABLE(KStarMCCores, "AOD", "KSTARMCCORES",
                  // Basic properties
                  kstarMCCore::MCradius, kstarMCCore::PDGCode, kstarMCCore::PDGCodeMother, kstarMCCore::MCprocess, kstarMCCore::IsProducedByGenerator,

                  kstarMCCore::PhotonMCPx, kstarMCCore::PhotonMCPy, kstarMCCore::PhotonMCPz,
                  kstarMCCore::IsPhotonPrimary, kstarMCCore::PhotonPDGCode, kstarMCCore::PhotonPDGCodeMother, kstarMCCore::PhotonPDGCodeGrandMother, kstarMCCore::PhotonGlobalIndexGrandMother, kstarMCCore::PhotonIsCorrectlyAssoc,

                  kstarMCCore::KShortMCPx, kstarMCCore::KShortMCPy, kstarMCCore::KShortMCPz,
                  kstarMCCore::IsKShortPrimary, kstarMCCore::KShortPDGCode, kstarMCCore::KShortPDGCodeMother, kstarMCCore::KShortPDGCodeGrandMother, kstarMCCore::KShortGlobalIndexGrandMother, kstarMCCore::KShortIsCorrectlyAssoc,

                  // Dynamic columns
                  kstarMCCore::IsKStar<kstarMCCore::PDGCode>,

                  kstarMCCore::MCPx<kstarMCCore::PhotonMCPx, kstarMCCore::KShortMCPx>,
                  kstarMCCore::MCPy<kstarMCCore::PhotonMCPy, kstarMCCore::KShortMCPy>,
                  kstarMCCore::MCPz<kstarMCCore::PhotonMCPz, kstarMCCore::KShortMCPz>,
                  kstarMCCore::MCPt<kstarMCCore::PhotonMCPx, kstarMCCore::PhotonMCPy, kstarMCCore::KShortMCPx, kstarMCCore::KShortMCPy>,
                  kstarMCCore::MCP<kstarMCCore::PhotonMCPx, kstarMCCore::PhotonMCPy, kstarMCCore::PhotonMCPz, kstarMCCore::KShortMCPx, kstarMCCore::KShortMCPy, kstarMCCore::KShortMCPz>,
                  kstarMCCore::KStarMCMass<kstarMCCore::PhotonMCPx, kstarMCCore::PhotonMCPy, kstarMCCore::PhotonMCPz, kstarMCCore::KShortMCPx, kstarMCCore::KShortMCPy, kstarMCCore::KShortMCPz>,
                  kstarMCCore::KStarMCY<kstarMCCore::PhotonMCPx, kstarMCCore::PhotonMCPy, kstarMCCore::PhotonMCPz, kstarMCCore::KShortMCPx, kstarMCCore::KShortMCPy, kstarMCCore::KShortMCPz>,
                  kstarMCCore::MCPhi<kstarMCCore::PhotonMCPx, kstarMCCore::PhotonMCPy, kstarMCCore::KShortMCPx, kstarMCCore::KShortMCPy>,
                  kstarMCCore::MCEta<kstarMCCore::PhotonMCPx, kstarMCCore::PhotonMCPy, kstarMCCore::PhotonMCPz, kstarMCCore::KShortMCPx, kstarMCCore::KShortMCPy, kstarMCCore::KShortMCPz>,
                  kstarMCCore::MCOPAngle<kstarMCCore::PhotonMCPx, kstarMCCore::PhotonMCPy, kstarMCCore::PhotonMCPz, kstarMCCore::KShortMCPx, kstarMCCore::KShortMCPy, kstarMCCore::KShortMCPz>,

                  kstarMCCore::PhotonMCPt<kstarMCCore::PhotonMCPx, kstarMCCore::PhotonMCPy>,
                  kstarMCCore::PhotonMCP<kstarMCCore::PhotonMCPx, kstarMCCore::PhotonMCPy, kstarMCCore::PhotonMCPz>,
                  kstarMCCore::PhotonMCEta<kstarMCCore::PhotonMCPx, kstarMCCore::PhotonMCPy, kstarMCCore::PhotonMCPz>,
                  kstarMCCore::PhotonMCY<kstarMCCore::PhotonMCPx, kstarMCCore::PhotonMCPy, kstarMCCore::PhotonMCPz>,
                  kstarMCCore::PhotonMCPhi<kstarMCCore::PhotonMCPx, kstarMCCore::PhotonMCPy>,

                  kstarMCCore::KShortMCPt<kstarMCCore::KShortMCPx, kstarMCCore::KShortMCPy>,
                  kstarMCCore::KShortMCP<kstarMCCore::KShortMCPx, kstarMCCore::KShortMCPy, kstarMCCore::KShortMCPz>,
                  kstarMCCore::KShortMCEta<kstarMCCore::KShortMCPx, kstarMCCore::KShortMCPy, kstarMCCore::KShortMCPz>,
                  kstarMCCore::KShortMCY<kstarMCCore::KShortMCPx, kstarMCCore::KShortMCPy, kstarMCCore::KShortMCPz>,
                  kstarMCCore::KShortMCPhi<kstarMCCore::KShortMCPx, kstarMCCore::KShortMCPy>);

namespace sigma0Gen
{
DECLARE_SOA_COLUMN(IsSigma0, isSigma0, bool); // true: sigma0, false: antisigma0
DECLARE_SOA_COLUMN(ProducedByGenerator, producedByGenerator, bool);
DECLARE_SOA_COLUMN(MCPt, mcpt, float); // MC pT
DECLARE_SOA_COLUMN(MCY, mcy, float);   // MC Y

} // namespace sigma0Gen

DECLARE_SOA_TABLE(Sigma0Gens, "AOD", "SIGMA0GENS",
                  sigma0Gen::IsSigma0,
                  sigma0Gen::ProducedByGenerator,
                  sigma0Gen::MCPt,
                  sigma0Gen::MCY);

namespace kstarGen
{
DECLARE_SOA_COLUMN(IsKStar, isKStar, bool); // true: sigma0, false: antisigma0
DECLARE_SOA_COLUMN(ProducedByGenerator, producedByGenerator, bool);
DECLARE_SOA_COLUMN(KStarMCPt, kstarMCPt, float); // MC pT

} // namespace kstarGen

DECLARE_SOA_TABLE(KStarGens, "AOD", "KSTARGENS",
                  kstarGen::IsKStar,
                  kstarGen::ProducedByGenerator,
                  kstarGen::KStarMCPt);

DECLARE_SOA_TABLE(SigmaCollRef, "AOD", "SIGMACOLLREF", //! optional table to refer back to a collision
                  o2::soa::Index<>, v0data::StraCollisionId);

DECLARE_SOA_TABLE(SigmaGenCollRef, "AOD", "SIGMAGENCOLLREF", //! optional table to refer back to a collision
                  o2::soa::Index<>, v0data::StraMCCollisionId);

DECLARE_SOA_TABLE(KStarCollRef, "AOD", "KSTARCOLLREF",
                  o2::soa::Index<>, v0data::StraCollisionId);

DECLARE_SOA_TABLE(KStarGenCollRef, "AOD", "KSTARGENCOLLREF",
                  o2::soa::Index<>, v0data::StraMCCollisionId);

// ___________________________________________________________________________
// pi0 QA
namespace Pi0Core
{

DECLARE_SOA_COLUMN(X, x, float);
DECLARE_SOA_COLUMN(Y, y, float);
DECLARE_SOA_COLUMN(Z, z, float);
DECLARE_SOA_COLUMN(DCADaughters, dcadaughters, float);
DECLARE_SOA_COLUMN(CosPA, cospa, float);

DECLARE_SOA_COLUMN(Photon1Px, photon1Px, float);
DECLARE_SOA_COLUMN(Photon1Py, photon1Py, float);
DECLARE_SOA_COLUMN(Photon1Pz, photon1Pz, float);
DECLARE_SOA_COLUMN(Photon1Mass, photon1Mass, float);
DECLARE_SOA_COLUMN(Photon1Qt, photon1Qt, float);
DECLARE_SOA_COLUMN(Photon1Alpha, photon1Alpha, float);
DECLARE_SOA_COLUMN(Photon1DCAPosPV, photon1DCAPosPV, float);
DECLARE_SOA_COLUMN(Photon1DCANegPV, photon1DCANegPV, float);
DECLARE_SOA_COLUMN(Photon1DCADau, photon1DCADau, float);
DECLARE_SOA_COLUMN(Photon1NegEta, photon1NegEta, float);
DECLARE_SOA_COLUMN(Photon1PosEta, photon1PosEta, float);
DECLARE_SOA_COLUMN(Photon1CosPA, photon1CosPA, float);
DECLARE_SOA_COLUMN(Photon1Radius, photon1Radius, float);
DECLARE_SOA_COLUMN(Photon1Zconv, photon1Zconv, float);
DECLARE_SOA_COLUMN(Photon1PosTPCCrossedRows, photon1PosTPCCrossedRows, uint8_t);
DECLARE_SOA_COLUMN(Photon1NegTPCCrossedRows, photon1NegTPCCrossedRows, uint8_t);
DECLARE_SOA_COLUMN(Photon1PosTPCNSigmaEl, photon1PosTPCNSigmaEl, float);
DECLARE_SOA_COLUMN(Photon1NegTPCNSigmaEl, photon1NegTPCNSigmaEl, float);
DECLARE_SOA_COLUMN(Photon1V0Type, photon1V0Type, uint8_t);

DECLARE_SOA_COLUMN(Photon2Px, photon2Px, float);
DECLARE_SOA_COLUMN(Photon2Py, photon2Py, float);
DECLARE_SOA_COLUMN(Photon2Pz, photon2Pz, float);
DECLARE_SOA_COLUMN(Photon2Mass, photon2Mass, float);
DECLARE_SOA_COLUMN(Photon2Qt, photon2Qt, float);
DECLARE_SOA_COLUMN(Photon2Alpha, photon2Alpha, float);
DECLARE_SOA_COLUMN(Photon2DCAPosPV, photon2DCAPosPV, float);
DECLARE_SOA_COLUMN(Photon2DCANegPV, photon2DCANegPV, float);
DECLARE_SOA_COLUMN(Photon2DCADau, photon2DCADau, float);
DECLARE_SOA_COLUMN(Photon2NegEta, photon2NegEta, float);
DECLARE_SOA_COLUMN(Photon2PosEta, photon2PosEta, float);
DECLARE_SOA_COLUMN(Photon2CosPA, photon2CosPA, float);
DECLARE_SOA_COLUMN(Photon2Radius, photon2Radius, float);
DECLARE_SOA_COLUMN(Photon2Zconv, photon2Zconv, float);
DECLARE_SOA_COLUMN(Photon2PosTPCCrossedRows, photon2PosTPCCrossedRows, uint8_t);
DECLARE_SOA_COLUMN(Photon2NegTPCCrossedRows, photon2NegTPCCrossedRows, uint8_t);
DECLARE_SOA_COLUMN(Photon2PosTPCNSigmaEl, photon2PosTPCNSigmaEl, float);
DECLARE_SOA_COLUMN(Photon2NegTPCNSigmaEl, photon2NegTPCNSigmaEl, float);
DECLARE_SOA_COLUMN(Photon2V0Type, photon2V0Type, uint8_t);

//______________________________________________________
// DYNAMIC COLUMNS
DECLARE_SOA_DYNAMIC_COLUMN(Px, px, //! Pi0 px
                           [](float photon1Px, float photon2Px) -> float { return photon1Px + photon2Px; });
DECLARE_SOA_DYNAMIC_COLUMN(Py, py, //! Pi0 py
                           [](float photon1Py, float photon2Py) -> float { return photon1Py + photon2Py; });
DECLARE_SOA_DYNAMIC_COLUMN(Pz, pz, //! Pi0 pz
                           [](float photon1Pz, float photon2Pz) -> float { return photon1Pz + photon2Pz; });

DECLARE_SOA_DYNAMIC_COLUMN(Pt, pt,
                           [](float photon1Px, float photon1Py, float photon2Px, float photon2Py) -> float {
                             return RecoDecay::pt(std::array{photon1Px + photon2Px, photon1Py + photon2Py});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(P, p, //! Total momentum in GeV/c
                           [](float photon1Px, float photon1Py, float photon1Pz, float photon2Px, float photon2Py, float photon2Pz) -> float {
                             return RecoDecay::sqrtSumOfSquares(photon1Px + photon2Px, photon1Py + photon2Py, photon1Pz + photon2Pz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Pi0Mass, pi0Mass,
                           [](float photon1Px, float photon1Py, float photon1Pz, float photon2Px, float photon2Py, float photon2Pz) -> float {
                             std::array<float, 3> pVecPhoton1{photon1Px, photon1Py, photon1Pz};
                             std::array<float, 3> pVecPhoton2{photon2Px, photon2Py, photon2Pz};
                             auto arrMom = std::array{pVecPhoton1, pVecPhoton2};
                             return RecoDecay::m(arrMom, std::array{o2::constants::physics::MassPhoton, o2::constants::physics::MassPhoton});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Pi0Y, pi0Y,
                           [](float photon1Px, float photon1Py, float photon1Pz, float photon2Px, float photon2Py, float photon2Pz) -> float {
                             return RecoDecay::y(std::array{photon1Px + photon2Px, photon1Py + photon2Py, photon1Pz + photon2Pz}, o2::constants::physics::MassPi0);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Phi, phi, //! Phi in the range [0, 2pi)
                           [](float photon1Px, float photon1Py, float photon2Px, float photon2Py) -> float { return RecoDecay::phi(photon1Px + photon2Px, photon1Py + photon2Py); });

DECLARE_SOA_DYNAMIC_COLUMN(Eta, eta, //! Pseudorapidity
                           [](float photon1Px, float photon1Py, float photon1Pz, float photon2Px, float photon2Py, float photon2Pz) -> float {
                             return RecoDecay::eta(std::array{photon1Px + photon2Px, photon1Py + photon2Py, photon1Pz + photon2Pz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Radius, radius, //! Pi0 decay radius (2D, centered at zero)
                           [](float x, float y) -> float { return RecoDecay::sqrtSumOfSquares(x, y); });

DECLARE_SOA_DYNAMIC_COLUMN(OPAngle, opAngle,
                           [](float photon1Px, float photon1Py, float photon1Pz, float photon2Px, float photon2Py, float photon2Pz) {
                             TVector3 v1(photon1Px, photon1Py, photon1Pz);
                             TVector3 v2(photon2Px, photon2Py, photon2Pz);
                             return v1.Angle(v2);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon1Pt, photon1Pt, //! Transverse momentum in GeV/c
                           [](float photon1Px, float photon1Py) -> float {
                             return RecoDecay::sqrtSumOfSquares(photon1Px, photon1Py);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon1P, photon1p, //! Total momentum in GeV/c
                           [](float photon1Px, float photon1Py, float photon1Pz) -> float {
                             return RecoDecay::sqrtSumOfSquares(photon1Px, photon1Py, photon1Pz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon1Eta, photon1Eta, //! Pseudorapidity, conditionally defined to avoid FPEs
                           [](float photon1Px, float photon1Py, float photon1Pz) -> float {
                             return RecoDecay::eta(std::array{photon1Px, photon1Py, photon1Pz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon1Y, photon1Y, //! Rapidity
                           [](float photon1Px, float photon1Py, float photon1Pz) -> float {
                             return RecoDecay::y(std::array{photon1Px, photon1Py, photon1Pz}, o2::constants::physics::MassGamma);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon1Phi, photon1Phi, //! Phi in the range [0, 2pi)
                           [](float photon1Px, float photon1Py) -> float { return RecoDecay::phi(photon1Px, photon1Py); });

DECLARE_SOA_DYNAMIC_COLUMN(Photon2Pt, photon2Pt, //! Transverse momentum in GeV/c
                           [](float photon2Px, float photon2Py) -> float {
                             return RecoDecay::sqrtSumOfSquares(photon2Px, photon2Py);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon2P, photon2p, //! Total momentum in GeV/c
                           [](float photon2Px, float photon2Py, float photon2Pz) -> float {
                             return RecoDecay::sqrtSumOfSquares(photon2Px, photon2Py, photon2Pz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon2Eta, photon2Eta, //! Pseudorapidity, conditionally defined to avoid FPEs
                           [](float photon2Px, float photon2Py, float photon2Pz) -> float {
                             return RecoDecay::eta(std::array{photon2Px, photon2Py, photon2Pz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon2Y, photon2Y, //! Rapidity
                           [](float photon2Px, float photon2Py, float photon2Pz) -> float {
                             return RecoDecay::y(std::array{photon2Px, photon2Py, photon2Pz}, o2::constants::physics::MassGamma);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon2Phi, photon2Phi, //! Phi in the range [0, 2pi)
                           [](float photon2Px, float photon2Py) -> float { return RecoDecay::phi(photon2Px, photon2Py); });

} // namespace Pi0Core

DECLARE_SOA_TABLE(Pi0Cores, "AOD", "PI0CORES",
                  Pi0Core::X, Pi0Core::Y, Pi0Core::Z, Pi0Core::DCADaughters, Pi0Core::CosPA,

                  // Photon 1 base properties
                  Pi0Core::Photon1Px, Pi0Core::Photon1Py, Pi0Core::Photon1Pz,
                  Pi0Core::Photon1Mass, Pi0Core::Photon1Qt, Pi0Core::Photon1Alpha, Pi0Core::Photon1DCAPosPV, Pi0Core::Photon1DCANegPV, Pi0Core::Photon1DCADau,
                  Pi0Core::Photon1NegEta, Pi0Core::Photon1PosEta, Pi0Core::Photon1CosPA, Pi0Core::Photon1Radius, Pi0Core::Photon1Zconv,
                  Pi0Core::Photon1PosTPCCrossedRows, Pi0Core::Photon1NegTPCCrossedRows, Pi0Core::Photon1PosTPCNSigmaEl, Pi0Core::Photon1NegTPCNSigmaEl, Pi0Core::Photon1V0Type,

                  // Photon 2 base properties
                  Pi0Core::Photon2Px, Pi0Core::Photon2Py, Pi0Core::Photon2Pz,
                  Pi0Core::Photon2Mass, Pi0Core::Photon2Qt, Pi0Core::Photon2Alpha, Pi0Core::Photon2DCAPosPV, Pi0Core::Photon2DCANegPV, Pi0Core::Photon2DCADau,
                  Pi0Core::Photon2NegEta, Pi0Core::Photon2PosEta, Pi0Core::Photon2CosPA, Pi0Core::Photon2Radius, Pi0Core::Photon2Zconv,
                  Pi0Core::Photon2PosTPCCrossedRows, Pi0Core::Photon2NegTPCCrossedRows, Pi0Core::Photon2PosTPCNSigmaEl, Pi0Core::Photon2NegTPCNSigmaEl, Pi0Core::Photon2V0Type,

                  // Dynamic columns
                  Pi0Core::Px<Pi0Core::Photon1Px, Pi0Core::Photon2Px>,
                  Pi0Core::Py<Pi0Core::Photon1Py, Pi0Core::Photon2Py>,
                  Pi0Core::Pz<Pi0Core::Photon1Pz, Pi0Core::Photon2Pz>,
                  Pi0Core::Pt<Pi0Core::Photon1Px, Pi0Core::Photon1Py, Pi0Core::Photon2Px, Pi0Core::Photon2Py>,
                  Pi0Core::P<Pi0Core::Photon1Px, Pi0Core::Photon1Py, Pi0Core::Photon1Pz, Pi0Core::Photon2Px, Pi0Core::Photon2Py, Pi0Core::Photon2Pz>,
                  Pi0Core::Pi0Mass<Pi0Core::Photon1Px, Pi0Core::Photon1Py, Pi0Core::Photon1Pz, Pi0Core::Photon2Px, Pi0Core::Photon2Py, Pi0Core::Photon2Pz>,
                  Pi0Core::Pi0Y<Pi0Core::Photon1Px, Pi0Core::Photon1Py, Pi0Core::Photon1Pz, Pi0Core::Photon2Px, Pi0Core::Photon2Py, Pi0Core::Photon2Pz>,
                  Pi0Core::Phi<Pi0Core::Photon1Px, Pi0Core::Photon1Py, Pi0Core::Photon2Px, Pi0Core::Photon2Py>,
                  Pi0Core::Eta<Pi0Core::Photon1Px, Pi0Core::Photon1Py, Pi0Core::Photon1Pz, Pi0Core::Photon2Px, Pi0Core::Photon2Py, Pi0Core::Photon2Pz>,
                  Pi0Core::Radius<Pi0Core::X, Pi0Core::Y>,
                  Pi0Core::OPAngle<Pi0Core::Photon1Px, Pi0Core::Photon1Py, Pi0Core::Photon1Pz, Pi0Core::Photon2Px, Pi0Core::Photon2Py, Pi0Core::Photon2Pz>,

                  Pi0Core::Photon1Pt<Pi0Core::Photon1Px, Pi0Core::Photon1Py>,
                  Pi0Core::Photon1P<Pi0Core::Photon1Px, Pi0Core::Photon1Py, Pi0Core::Photon1Pz>,
                  Pi0Core::Photon1Eta<Pi0Core::Photon1Px, Pi0Core::Photon1Py, Pi0Core::Photon1Pz>,
                  Pi0Core::Photon1Y<Pi0Core::Photon1Px, Pi0Core::Photon1Py, Pi0Core::Photon1Pz>,
                  Pi0Core::Photon1Phi<Pi0Core::Photon1Px, Pi0Core::Photon1Py>,

                  Pi0Core::Photon2Pt<Pi0Core::Photon2Px, Pi0Core::Photon2Py>,
                  Pi0Core::Photon2P<Pi0Core::Photon2Px, Pi0Core::Photon2Py, Pi0Core::Photon2Pz>,
                  Pi0Core::Photon2Eta<Pi0Core::Photon2Px, Pi0Core::Photon2Py, Pi0Core::Photon2Pz>,
                  Pi0Core::Photon2Y<Pi0Core::Photon2Px, Pi0Core::Photon2Py, Pi0Core::Photon2Pz>,
                  Pi0Core::Photon2Phi<Pi0Core::Photon2Px, Pi0Core::Photon2Py>);

// for MC
namespace Pi0CoreMC
{

DECLARE_SOA_COLUMN(MCradius, mcradius, float);
DECLARE_SOA_COLUMN(PDGCode, pdgCode, int);
DECLARE_SOA_COLUMN(PDGCodeMother, pdgCodeMother, int);
DECLARE_SOA_COLUMN(MCprocess, mcprocess, int);
DECLARE_SOA_COLUMN(IsProducedByGenerator, isProducedByGenerator, bool);

DECLARE_SOA_COLUMN(Photon1MCPx, photon1mcpx, float);
DECLARE_SOA_COLUMN(Photon1MCPy, photon1mcpy, float);
DECLARE_SOA_COLUMN(Photon1MCPz, photon1mcpz, float);
DECLARE_SOA_COLUMN(IsPhoton1Primary, isPhoton1Primary, bool);
DECLARE_SOA_COLUMN(Photon1PDGCode, photon1PDGCode, int);
DECLARE_SOA_COLUMN(Photon1PDGCodeMother, photon1PDGCodeMother, int);
DECLARE_SOA_COLUMN(Photon1IsCorrectlyAssoc, photon1IsCorrectlyAssoc, bool);

DECLARE_SOA_COLUMN(Photon2MCPx, photon2mcpx, float);
DECLARE_SOA_COLUMN(Photon2MCPy, photon2mcpy, float);
DECLARE_SOA_COLUMN(Photon2MCPz, photon2mcpz, float);
DECLARE_SOA_COLUMN(IsPhoton2Primary, isPhoton2Primary, bool);
DECLARE_SOA_COLUMN(Photon2PDGCode, photon2PDGCode, int);
DECLARE_SOA_COLUMN(Photon2PDGCodeMother, photon2PDGCodeMother, int);
DECLARE_SOA_COLUMN(Photon2IsCorrectlyAssoc, photon2IsCorrectlyAssoc, bool);

DECLARE_SOA_DYNAMIC_COLUMN(IsPi0, isPi0,                                                //! IsPi0
                           [](int pdgCode) -> bool { return pdgCode == PDG_t::kPi0; }); // 111

DECLARE_SOA_DYNAMIC_COLUMN(IsFromXi0, isFromXi0,                                                                          //! Pi0 from Xi0
                           [](int pdgCodeMother) -> bool { return pdgCodeMother == o2::constants::physics::Pdg::kXi0; }); // 3322

DECLARE_SOA_DYNAMIC_COLUMN(MCPx, mcpx, //! Pi0 MC px
                           [](float photon1MCPx, float photon2MCPx) -> float { return photon1MCPx + photon2MCPx; });
DECLARE_SOA_DYNAMIC_COLUMN(MCPy, mcpy, //! Pi0 MC py
                           [](float photon1MCPy, float photon2MCPy) -> float { return photon1MCPy + photon2MCPy; });
DECLARE_SOA_DYNAMIC_COLUMN(MCPz, mcpz, //! Pi0 MC pz
                           [](float photon1MCPz, float photon2MCPz) -> float { return photon1MCPz + photon2MCPz; });

DECLARE_SOA_DYNAMIC_COLUMN(MCPt, mcpt,
                           [](float photon1MCPx, float photon1MCPy, float photon2MCPx, float photon2MCPy) -> float {
                             return RecoDecay::pt(std::array{photon1MCPx + photon2MCPx, photon1MCPy + photon2MCPy});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(MCP, mcp, //! Total momentum in GeV/c
                           [](float photon1MCPx, float photon1MCPy, float photon1MCPz, float photon2MCPx, float photon2MCPy, float photon2MCPz) -> float {
                             return RecoDecay::sqrtSumOfSquares(photon1MCPx + photon2MCPx, photon1MCPy + photon2MCPy, photon1MCPz + photon2MCPz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Pi0MCMass, pi0MCMass,
                           [](float photon1MCPx, float photon1MCPy, float photon1MCPz, float photon2MCPx, float photon2MCPy, float photon2MCPz) -> float {
                             std::array<float, 3> pVecPhoton1{photon1MCPx, photon1MCPy, photon1MCPz};
                             std::array<float, 3> pVecPhoton2{photon2MCPx, photon2MCPy, photon2MCPz};
                             auto arrMom = std::array{pVecPhoton1, pVecPhoton2};
                             return RecoDecay::m(arrMom, std::array{o2::constants::physics::MassPhoton, o2::constants::physics::MassPhoton});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Pi0MCY, pi0MCY,
                           [](float photon1MCPx, float photon1MCPy, float photon1MCPz, float photon2MCPx, float photon2MCPy, float photon2MCPz) -> float {
                             return RecoDecay::y(std::array{photon1MCPx + photon2MCPx, photon1MCPy + photon2MCPy, photon1MCPz + photon2MCPz}, o2::constants::physics::MassPi0);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(MCPhi, mcphi, //! Phi in the range [0, 2pi)
                           [](float photon1MCPx, float photon1MCPy, float photon2MCPx, float photon2MCPy) -> float { return RecoDecay::phi(photon1MCPx + photon2MCPx, photon1MCPy + photon2MCPy); });

DECLARE_SOA_DYNAMIC_COLUMN(MCEta, mceta, //! Pseudorapidity
                           [](float photon1MCPx, float photon1MCPy, float photon1MCPz, float photon2MCPx, float photon2MCPy, float photon2MCPz) -> float {
                             return RecoDecay::eta(std::array{photon1MCPx + photon2MCPx, photon1MCPy + photon2MCPy, photon1MCPz + photon2MCPz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(MCOPAngle, mcopAngle,
                           [](float photon1MCPx, float photon1MCPy, float photon1MCPz, float photon2MCPx, float photon2MCPy, float photon2MCPz) {
                             TVector3 v1(photon1MCPx, photon1MCPy, photon1MCPz);
                             TVector3 v2(photon2MCPx, photon2MCPy, photon2MCPz);
                             return v1.Angle(v2);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon1MCPt, photon1MCPt, //! Transverse momentum in GeV/c
                           [](float photon1MCPx, float photon1MCPy) -> float {
                             return RecoDecay::sqrtSumOfSquares(photon1MCPx, photon1MCPy);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon1MCP, photon1MCp, //! Total momentum in GeV/c
                           [](float photon1MCPx, float photon1MCPy, float photon1MCPz) -> float {
                             return RecoDecay::sqrtSumOfSquares(photon1MCPx, photon1MCPy, photon1MCPz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon1MCEta, photon1MCEta, //! Pseudorapidity, conditionally defined to avoid FPEs
                           [](float photon1MCPx, float photon1MCPy, float photon1MCPz) -> float {
                             return RecoDecay::eta(std::array{photon1MCPx, photon1MCPy, photon1MCPz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon1MCY, photon1MCY, //! Rapidity
                           [](float photon1MCPx, float photon1MCPy, float photon1MCPz) -> float {
                             return RecoDecay::y(std::array{photon1MCPx, photon1MCPy, photon1MCPz}, o2::constants::physics::MassGamma);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon1MCPhi, photon1MCPhi, //! Phi in the range [0, 2pi)
                           [](float photon1MCPx, float photon1MCPy) -> float { return RecoDecay::phi(photon1MCPx, photon1MCPy); });

DECLARE_SOA_DYNAMIC_COLUMN(Photon2MCPt, photon2MCPt, //! Transverse momentum in GeV/c
                           [](float photon2MCPx, float photon2MCPy) -> float {
                             return RecoDecay::sqrtSumOfSquares(photon2MCPx, photon2MCPy);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon2MCP, photon2MCp, //! Total momentum in GeV/c
                           [](float photon2MCPx, float photon2MCPy, float photon2MCPz) -> float {
                             return RecoDecay::sqrtSumOfSquares(photon2MCPx, photon2MCPy, photon2MCPz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon2MCEta, photon2MCEta, //! Pseudorapidity, conditionally defined to avoid FPEs
                           [](float photon2MCPx, float photon2MCPy, float photon2MCPz) -> float {
                             return RecoDecay::eta(std::array{photon2MCPx, photon2MCPy, photon2MCPz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon2MCY, photon2MCY, //! Rapidity
                           [](float photon2MCPx, float photon2MCPy, float photon2MCPz) -> float {
                             return RecoDecay::y(std::array{photon2MCPx, photon2MCPy, photon2MCPz}, o2::constants::physics::MassGamma);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon2MCPhi, photon2MCPhi, //! Phi in the range [0, 2pi)
                           [](float photon2MCPx, float photon2MCPy) -> float { return RecoDecay::phi(photon2MCPx, photon2MCPy); });

} // namespace Pi0CoreMC

DECLARE_SOA_TABLE(Pi0CoresMC, "AOD", "PI0CORESMC",
                  // Basic properties
                  Pi0CoreMC::MCradius, Pi0CoreMC::PDGCode, Pi0CoreMC::PDGCodeMother, Pi0CoreMC::MCprocess, Pi0CoreMC::IsProducedByGenerator,

                  Pi0CoreMC::Photon1MCPx, Pi0CoreMC::Photon1MCPy, Pi0CoreMC::Photon1MCPz,
                  Pi0CoreMC::IsPhoton1Primary, Pi0CoreMC::Photon1PDGCode, Pi0CoreMC::Photon1PDGCodeMother, Pi0CoreMC::Photon1IsCorrectlyAssoc,

                  Pi0CoreMC::Photon2MCPx, Pi0CoreMC::Photon2MCPy, Pi0CoreMC::Photon2MCPz,
                  Pi0CoreMC::IsPhoton2Primary, Pi0CoreMC::Photon2PDGCode, Pi0CoreMC::Photon2PDGCodeMother, Pi0CoreMC::Photon2IsCorrectlyAssoc,

                  // Dynamic columns
                  Pi0CoreMC::IsPi0<Pi0CoreMC::PDGCode>,
                  Pi0CoreMC::IsFromXi0<Pi0CoreMC::PDGCodeMother>,

                  Pi0CoreMC::MCPx<Pi0CoreMC::Photon1MCPx, Pi0CoreMC::Photon2MCPx>,
                  Pi0CoreMC::MCPy<Pi0CoreMC::Photon1MCPy, Pi0CoreMC::Photon2MCPy>,
                  Pi0CoreMC::MCPz<Pi0CoreMC::Photon1MCPz, Pi0CoreMC::Photon2MCPz>,
                  Pi0CoreMC::MCPt<Pi0CoreMC::Photon1MCPx, Pi0CoreMC::Photon1MCPy, Pi0CoreMC::Photon2MCPx, Pi0CoreMC::Photon2MCPy>,
                  Pi0CoreMC::MCP<Pi0CoreMC::Photon1MCPx, Pi0CoreMC::Photon1MCPy, Pi0CoreMC::Photon1MCPz, Pi0CoreMC::Photon2MCPx, Pi0CoreMC::Photon2MCPy, Pi0CoreMC::Photon2MCPz>,
                  Pi0CoreMC::Pi0MCMass<Pi0CoreMC::Photon1MCPx, Pi0CoreMC::Photon1MCPy, Pi0CoreMC::Photon1MCPz, Pi0CoreMC::Photon2MCPx, Pi0CoreMC::Photon2MCPy, Pi0CoreMC::Photon2MCPz>,
                  Pi0CoreMC::Pi0MCY<Pi0CoreMC::Photon1MCPx, Pi0CoreMC::Photon1MCPy, Pi0CoreMC::Photon1MCPz, Pi0CoreMC::Photon2MCPx, Pi0CoreMC::Photon2MCPy, Pi0CoreMC::Photon2MCPz>,
                  Pi0CoreMC::MCPhi<Pi0CoreMC::Photon1MCPx, Pi0CoreMC::Photon1MCPy, Pi0CoreMC::Photon2MCPx, Pi0CoreMC::Photon2MCPy>,
                  Pi0CoreMC::MCEta<Pi0CoreMC::Photon1MCPx, Pi0CoreMC::Photon1MCPy, Pi0CoreMC::Photon1MCPz, Pi0CoreMC::Photon2MCPx, Pi0CoreMC::Photon2MCPy, Pi0CoreMC::Photon2MCPz>,
                  Pi0CoreMC::MCOPAngle<Pi0CoreMC::Photon1MCPx, Pi0CoreMC::Photon1MCPy, Pi0CoreMC::Photon1MCPz, Pi0CoreMC::Photon2MCPx, Pi0CoreMC::Photon2MCPy, Pi0CoreMC::Photon2MCPz>,

                  Pi0CoreMC::Photon1MCPt<Pi0CoreMC::Photon1MCPx, Pi0CoreMC::Photon1MCPy>,
                  Pi0CoreMC::Photon1MCP<Pi0CoreMC::Photon1MCPx, Pi0CoreMC::Photon1MCPy, Pi0CoreMC::Photon1MCPz>,
                  Pi0CoreMC::Photon1MCEta<Pi0CoreMC::Photon1MCPx, Pi0CoreMC::Photon1MCPy, Pi0CoreMC::Photon1MCPz>,
                  Pi0CoreMC::Photon1MCY<Pi0CoreMC::Photon1MCPx, Pi0CoreMC::Photon1MCPy, Pi0CoreMC::Photon1MCPz>,
                  Pi0CoreMC::Photon1MCPhi<Pi0CoreMC::Photon1MCPx, Pi0CoreMC::Photon1MCPy>,

                  Pi0CoreMC::Photon2MCPt<Pi0CoreMC::Photon2MCPx, Pi0CoreMC::Photon2MCPy>,
                  Pi0CoreMC::Photon2MCP<Pi0CoreMC::Photon2MCPx, Pi0CoreMC::Photon2MCPy, Pi0CoreMC::Photon2MCPz>,
                  Pi0CoreMC::Photon2MCEta<Pi0CoreMC::Photon2MCPx, Pi0CoreMC::Photon2MCPy, Pi0CoreMC::Photon2MCPz>,
                  Pi0CoreMC::Photon2MCY<Pi0CoreMC::Photon2MCPx, Pi0CoreMC::Photon2MCPy, Pi0CoreMC::Photon2MCPz>,
                  Pi0CoreMC::Photon2MCPhi<Pi0CoreMC::Photon2MCPx, Pi0CoreMC::Photon2MCPy>);

DECLARE_SOA_TABLE(Pi0CollRef, "AOD", "PI0COLLREF", //! optional table to refer back to a collision
                  o2::soa::Index<>, v0data::StraCollisionId);

namespace pi0Gen
{
DECLARE_SOA_COLUMN(ProducedByGenerator, producedByGenerator, bool);
DECLARE_SOA_COLUMN(MCPt, mcpt, float); // MC pT
DECLARE_SOA_COLUMN(MCY, mcy, float);   // MC Y
} // namespace pi0Gen

DECLARE_SOA_TABLE(Pi0Gens, "AOD", "PI0GENS",
                  pi0Gen::ProducedByGenerator,
                  pi0Gen::MCPt,
                  pi0Gen::MCY);

DECLARE_SOA_TABLE(Pi0GenCollRef, "AOD", "PI0GENCOLLREF", //! optional table to refer back to a collision
                  o2::soa::Index<>, v0data::StraMCCollisionId);

// ___________________________________________________________________________
// Xi0
namespace Xi0Core
{
DECLARE_SOA_COLUMN(Photon1Index, photon1Index, int);
DECLARE_SOA_COLUMN(Photon2Index, photon2Index, int);
DECLARE_SOA_COLUMN(LambdaIndex, lambdaIndex, int);
DECLARE_SOA_COLUMN(X, x, float);
DECLARE_SOA_COLUMN(Y, y, float);
DECLARE_SOA_COLUMN(Z, z, float);
DECLARE_SOA_COLUMN(XPi0, xPi0, float);
DECLARE_SOA_COLUMN(YPi0, yPi0, float);
DECLARE_SOA_COLUMN(ZPi0, zPi0, float);
DECLARE_SOA_COLUMN(XLambda, xLambda, float);
DECLARE_SOA_COLUMN(YLambda, yLambda, float);
DECLARE_SOA_COLUMN(ZLambda, zLambda, float);
DECLARE_SOA_COLUMN(DCADaughters, dcadaughters, float);
DECLARE_SOA_COLUMN(DCADaughtersPi0, dcadaughtersPi0, float);
DECLARE_SOA_COLUMN(DCAXYCascToPV, dcaXYCascToPV, float);
DECLARE_SOA_COLUMN(DCAZCascToPV, dcaZCascToPV, float);

DECLARE_SOA_COLUMN(Photon1Px, photon1Px, float);
DECLARE_SOA_COLUMN(Photon1Py, photon1Py, float);
DECLARE_SOA_COLUMN(Photon1Pz, photon1Pz, float);

DECLARE_SOA_COLUMN(Photon2Px, photon2Px, float);
DECLARE_SOA_COLUMN(Photon2Py, photon2Py, float);
DECLARE_SOA_COLUMN(Photon2Pz, photon2Pz, float);

DECLARE_SOA_COLUMN(LambdaPx, lambdaPx, float);
DECLARE_SOA_COLUMN(LambdaPy, lambdaPy, float);
DECLARE_SOA_COLUMN(LambdaPz, lambdaPz, float);

//______________________________________________________
// DYNAMIC COLUMNS
DECLARE_SOA_DYNAMIC_COLUMN(Px, px, //! Pi0 px
                           [](float photon1Px, float photon2Px, float lambdaPx) -> float { return photon1Px + photon2Px + lambdaPx; });
DECLARE_SOA_DYNAMIC_COLUMN(Py, py, //! Pi0 py
                           [](float photon1Py, float photon2Py, float lambdaPy) -> float { return photon1Py + photon2Py + lambdaPy; });
DECLARE_SOA_DYNAMIC_COLUMN(Pz, pz, //! Pi0 pz
                           [](float photon1Pz, float photon2Pz, float lambdaPz) -> float { return photon1Pz + photon2Pz + lambdaPz; });

DECLARE_SOA_DYNAMIC_COLUMN(Pt, pt,
                           [](float photon1Px, float photon1Py, float photon2Px, float photon2Py, float lambdaPx, float lambdaPy) -> float {
                             return RecoDecay::pt(std::array{photon1Px + photon2Px + lambdaPx, photon1Py + photon2Py + lambdaPy});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(P, p, //! Total momentum in GeV/c
                           [](float photon1Px, float photon1Py, float photon1Pz, float photon2Px, float photon2Py, float photon2Pz, float lambdaPx, float lambdaPy, float lambdaPz) -> float {
                             return RecoDecay::sqrtSumOfSquares(photon1Px + photon2Px + lambdaPx, photon1Py + photon2Py + lambdaPy, photon1Pz + photon2Pz + lambdaPz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Xi0Mass, xi0Mass,
                           [](float photon1Px, float photon1Py, float photon1Pz, float photon2Px, float photon2Py, float photon2Pz, float lambdaPx, float lambdaPy, float lambdaPz) -> float {
                             std::array<float, 3> pVecPi0{photon1Px + photon2Px, photon1Py + photon2Py, photon1Pz + photon2Pz};
                             std::array<float, 3> pVecLambda{lambdaPx, lambdaPy, lambdaPz};
                             auto arrMom = std::array{pVecPi0, pVecLambda};
                             return RecoDecay::m(arrMom, std::array{o2::constants::physics::MassPi0, o2::constants::physics::MassLambda0});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(PxPi0, pxPi0, //! Pi0 px
                           [](float photon1Px, float photon2Px) -> float { return photon1Px + photon2Px; });
DECLARE_SOA_DYNAMIC_COLUMN(PyPi0, pyPi0, //! Pi0 py
                           [](float photon1Py, float photon2Py) -> float { return photon1Py + photon2Py; });
DECLARE_SOA_DYNAMIC_COLUMN(PzPi0, pzPi0, //! Pi0 pz
                           [](float photon1Pz, float photon2Pz) -> float { return photon1Pz + photon2Pz; });

DECLARE_SOA_DYNAMIC_COLUMN(Pi0Mass, pi0Mass,
                           [](float photon1Px, float photon1Py, float photon1Pz, float photon2Px, float photon2Py, float photon2Pz) -> float {
                             std::array<float, 3> pVecPhoton1{photon1Px, photon1Py, photon1Pz};
                             std::array<float, 3> pVecPhoton2{photon2Px, photon2Py, photon2Pz};
                             auto arrMom = std::array{pVecPhoton1, pVecPhoton2};
                             return RecoDecay::m(arrMom, std::array{o2::constants::physics::MassPhoton, o2::constants::physics::MassPhoton});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Rapidity, rapidity,
                           [](float photon1Px, float photon1Py, float photon1Pz, float photon2Px, float photon2Py, float photon2Pz, float lambdaPx, float lambdaPy, float lambdaPz) -> float {
                             return RecoDecay::y(std::array{photon1Px + photon2Px + lambdaPx, photon1Py + photon2Py + lambdaPy, photon1Pz + photon2Pz + lambdaPz}, o2::constants::physics::MassXi0);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Phi, phi, //! Phi in the range [0, 2pi)
                           [](float photon1Px, float photon1Py, float photon2Px, float photon2Py, float lambdaPx, float lambdaPy) -> float { return RecoDecay::phi(photon1Px + photon2Px + lambdaPx, photon1Py + photon2Py + lambdaPy); });

DECLARE_SOA_DYNAMIC_COLUMN(Eta, eta, //! Pseudorapidity
                           [](float photon1Px, float photon1Py, float photon1Pz, float photon2Px, float photon2Py, float photon2Pz, float lambdaPx, float lambdaPy, float lambdaPz) -> float {
                             return RecoDecay::eta(std::array{photon1Px + photon2Px + lambdaPx, photon1Py + photon2Py + lambdaPy, photon1Pz + photon2Pz + lambdaPz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Radius, radius, //! Xi0 decay radius (2D, centered at zero)
                           [](float x, float y) -> float { return RecoDecay::sqrtSumOfSquares(x, y); });

DECLARE_SOA_DYNAMIC_COLUMN(RadiusPi0, radiusPi0, //! Pi0 decay radius (2D, centered at zero)
                           [](float x, float y) -> float { return RecoDecay::sqrtSumOfSquares(x, y); });

DECLARE_SOA_DYNAMIC_COLUMN(RadiusLambda, radiusLambda, //! Pi0 decay radius (2D, centered at zero)
                           [](float x, float y) -> float { return RecoDecay::sqrtSumOfSquares(x, y); });

// CosPAs
DECLARE_SOA_DYNAMIC_COLUMN(Pi0CosPA, pi0CosPA, //!
                           [](float xPi0, float yPi0, float zPi0, float pxGamma1, float pyGamma1, float pzGamma1, float pxGamma2, float pyGamma2, float pzGamma2, float pvX, float pvY, float pvZ) -> float {
                             return RecoDecay::cpa(std::array{pvX, pvY, pvZ}, std::array{xPi0, yPi0, zPi0}, std::array{pxGamma1 + pxGamma2, pyGamma1 + pyGamma2, pzGamma1 + pzGamma2});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(LambdaCosPA, lambdaCosPA, //!
                           [](float xLambda, float yLambda, float zLambda, float pxLambda, float pyLambda, float pzLambda, float pvX, float pvY, float pvZ) -> float {
                             return RecoDecay::cpa(std::array{pvX, pvY, pvZ}, std::array{xLambda, yLambda, zLambda}, std::array{pxLambda, pyLambda, pzLambda});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(CascCosPA, cascCosPA, //!
                           [](float X, float Y, float Z, float PxGamma1, float PxGamma2, float PxLambda, float PyGamma1, float PyGamma2, float PyLambda, float PzGamma1, float PzGamma2, float PzLambda, float pvX, float pvY, float pvZ) -> float { return RecoDecay::cpa(std::array{pvX, pvY, pvZ}, std::array{X, Y, Z}, std::array{PxGamma1 + PxGamma2 + PxLambda, PyGamma1 + PyGamma2 + PyLambda, PzGamma1 + PzGamma2 + PzLambda}); });

DECLARE_SOA_DYNAMIC_COLUMN(DCALambdaToPV, dcaLambdaToPV, //!
                           [](float X, float Y, float Z, float px, float py, float pz, float pvX, float pvY, float pvZ) -> float {
                             return std::sqrt((std::pow((pvY - Y) * pz - (pvZ - Z) * py, 2) + std::pow((pvX - X) * pz - (pvZ - Z) * px, 2) + std::pow((pvX - X) * py - (pvY - Y) * px, 2)) / (px * px + py * py + pz * pz));
                           });

DECLARE_SOA_DYNAMIC_COLUMN(DCAPi0ToPV, dcaPi0ToPV, //!
                           [](float X, float Y, float Z, float pxGamma1, float pyGamma1, float pzGamma1, float pxGamma2, float pyGamma2, float pzGamma2, float pvX, float pvY, float pvZ) -> float {
                             float px = pxGamma1 + pxGamma2;
                             float py = pyGamma1 + pyGamma2;
                             float pz = pzGamma1 + pzGamma2;
                             return std::sqrt((std::pow((pvY - Y) * pz - (pvZ - Z) * py, 2) + std::pow((pvX - X) * pz - (pvZ - Z) * px, 2) + std::pow((pvX - X) * py - (pvY - Y) * px, 2)) / (px * px + py * py + pz * pz));
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon1Pt, photon1Pt, //! Transverse momentum in GeV/c
                           [](float photon1Px, float photon1Py) -> float {
                             return RecoDecay::sqrtSumOfSquares(photon1Px, photon1Py);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon1P, photon1p, //! Total momentum in GeV/c
                           [](float photon1Px, float photon1Py, float photon1Pz) -> float {
                             return RecoDecay::sqrtSumOfSquares(photon1Px, photon1Py, photon1Pz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon1Eta, photon1Eta, //! Pseudorapidity, conditionally defined to avoid FPEs
                           [](float photon1Px, float photon1Py, float photon1Pz) -> float {
                             return RecoDecay::eta(std::array{photon1Px, photon1Py, photon1Pz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon1Y, photon1Y, //! Rapidity
                           [](float photon1Px, float photon1Py, float photon1Pz) -> float {
                             return RecoDecay::y(std::array{photon1Px, photon1Py, photon1Pz}, o2::constants::physics::MassGamma);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon1Phi, photon1Phi, //! Phi in the range [0, 2pi)
                           [](float photon1Px, float photon1Py) -> float { return RecoDecay::phi(photon1Px, photon1Py); });

DECLARE_SOA_DYNAMIC_COLUMN(Photon2Pt, photon2Pt, //! Transverse momentum in GeV/c
                           [](float photon2Px, float photon2Py) -> float {
                             return RecoDecay::sqrtSumOfSquares(photon2Px, photon2Py);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon2P, photon2p, //! Total momentum in GeV/c
                           [](float photon2Px, float photon2Py, float photon2Pz) -> float {
                             return RecoDecay::sqrtSumOfSquares(photon2Px, photon2Py, photon2Pz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon2Eta, photon2Eta, //! Pseudorapidity, conditionally defined to avoid FPEs
                           [](float photon2Px, float photon2Py, float photon2Pz) -> float {
                             return RecoDecay::eta(std::array{photon2Px, photon2Py, photon2Pz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon2Y, photon2Y, //! Rapidity
                           [](float photon2Px, float photon2Py, float photon2Pz) -> float {
                             return RecoDecay::y(std::array{photon2Px, photon2Py, photon2Pz}, o2::constants::physics::MassGamma);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon2Phi, photon2Phi, //! Phi in the range [0, 2pi)
                           [](float photon2Px, float photon2Py) -> float { return RecoDecay::phi(photon2Px, photon2Py); });

DECLARE_SOA_DYNAMIC_COLUMN(LambdaPt, lambdaPt, //! Transverse momentum in GeV/c
                           [](float lambdaPx, float lambdaPy) -> float {
                             return RecoDecay::sqrtSumOfSquares(lambdaPx, lambdaPy);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(LambdaP, lambdaP, //! Total momentum in GeV/c
                           [](float lambdaPx, float lambdaPy, float lambdaPz) -> float {
                             return RecoDecay::sqrtSumOfSquares(lambdaPx, lambdaPy, lambdaPz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(LambdaEta, lambdaEta, //! Pseudorapidity, conditionally defined to avoid FPEs
                           [](float lambdaPx, float lambdaPy, float lambdaPz) -> float {
                             return RecoDecay::eta(std::array{lambdaPx, lambdaPy, lambdaPz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(LambdaY, lambdaY, //! Rapidity
                           [](float lambdaPx, float lambdaPy, float lambdaPz) -> float {
                             return RecoDecay::y(std::array{lambdaPx, lambdaPy, lambdaPz}, o2::constants::physics::MassLambda);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(LambdaPhi, lambdaPhi, //! Phi in the range [0, 2pi)
                           [](float lambdaPx, float lambdaPy) -> float { return RecoDecay::phi(lambdaPx, lambdaPy); });

} // namespace Xi0Core

DECLARE_SOA_TABLE(Xi0Cores, "AOD", "XI0CORES",
                  Xi0Core::X, Xi0Core::Y, Xi0Core::Z,
                  Xi0Core::XPi0, Xi0Core::YPi0, Xi0Core::ZPi0,
                  Xi0Core::XLambda, Xi0Core::YLambda, Xi0Core::ZLambda,
                  Xi0Core::DCADaughters, Xi0Core::DCADaughtersPi0, Xi0Core::DCAXYCascToPV, Xi0Core::DCAZCascToPV,

                  // Xi0 daughter momenta
                  Xi0Core::Photon1Px, Xi0Core::Photon1Py, Xi0Core::Photon1Pz,
                  Xi0Core::Photon2Px, Xi0Core::Photon2Py, Xi0Core::Photon2Pz,
                  Xi0Core::LambdaPx, Xi0Core::LambdaPy, Xi0Core::LambdaPz,

                  // Dynamic columns
                  Xi0Core::Px<Xi0Core::Photon1Px, Xi0Core::Photon2Px, Xi0Core::LambdaPx>,
                  Xi0Core::Py<Xi0Core::Photon1Py, Xi0Core::Photon2Py, Xi0Core::LambdaPy>,
                  Xi0Core::Pz<Xi0Core::Photon1Pz, Xi0Core::Photon2Pz, Xi0Core::LambdaPz>,
                  Xi0Core::Pt<Xi0Core::Photon1Px, Xi0Core::Photon1Py, Xi0Core::Photon2Px, Xi0Core::Photon2Py, Xi0Core::LambdaPx, Xi0Core::LambdaPy>,
                  Xi0Core::P<Xi0Core::Photon1Px, Xi0Core::Photon1Py, Xi0Core::Photon1Pz, Xi0Core::Photon2Px, Xi0Core::Photon2Py, Xi0Core::Photon2Pz, Xi0Core::LambdaPx, Xi0Core::LambdaPy, Xi0Core::LambdaPz>,
                  Xi0Core::Xi0Mass<Xi0Core::Photon1Px, Xi0Core::Photon1Py, Xi0Core::Photon1Pz, Xi0Core::Photon2Px, Xi0Core::Photon2Py, Xi0Core::Photon2Pz, Xi0Core::LambdaPx, Xi0Core::LambdaPy, Xi0Core::LambdaPz>,
                  Xi0Core::Rapidity<Xi0Core::Photon1Px, Xi0Core::Photon1Py, Xi0Core::Photon1Pz, Xi0Core::Photon2Px, Xi0Core::Photon2Py, Xi0Core::Photon2Pz, Xi0Core::LambdaPx, Xi0Core::LambdaPy, Xi0Core::LambdaPz>,
                  Xi0Core::Phi<Xi0Core::Photon1Px, Xi0Core::Photon1Py, Xi0Core::Photon2Px, Xi0Core::Photon2Py, Xi0Core::LambdaPx, Xi0Core::LambdaPy>,
                  Xi0Core::Eta<Xi0Core::Photon1Px, Xi0Core::Photon1Py, Xi0Core::Photon1Pz, Xi0Core::Photon2Px, Xi0Core::Photon2Py, Xi0Core::Photon2Pz, Xi0Core::LambdaPx, Xi0Core::LambdaPy, Xi0Core::LambdaPz>,
                  Xi0Core::Radius<Xi0Core::X, Xi0Core::Y>,
                  Xi0Core::CascCosPA<Xi0Core::X, Xi0Core::Y, Xi0Core::Z, Xi0Core::Photon1Px, Xi0Core::Photon2Px, Xi0Core::LambdaPx, Xi0Core::Photon1Py, Xi0Core::Photon2Py, Xi0Core::LambdaPy, Xi0Core::Photon1Pz, Xi0Core::Photon2Pz, Xi0Core::LambdaPz>,

                  // Dynamic columns for pi0
                  Xi0Core::PxPi0<Xi0Core::Photon1Px, Xi0Core::Photon2Px>,
                  Xi0Core::PyPi0<Xi0Core::Photon1Py, Xi0Core::Photon2Py>,
                  Xi0Core::PzPi0<Xi0Core::Photon1Pz, Xi0Core::Photon2Pz>,
                  Xi0Core::Pi0Mass<Xi0Core::Photon1Px, Xi0Core::Photon1Py, Xi0Core::Photon1Pz, Xi0Core::Photon2Px, Xi0Core::Photon2Py, Xi0Core::Photon2Pz>,
                  Xi0Core::RadiusPi0<Xi0Core::XPi0, Xi0Core::YPi0>,
                  Xi0Core::Pi0CosPA<Xi0Core::XPi0, Xi0Core::YPi0, Xi0Core::ZPi0, Xi0Core::Photon1Px, Xi0Core::Photon1Py, Xi0Core::Photon1Pz, Xi0Core::Photon2Px, Xi0Core::Photon2Py, Xi0Core::Photon2Pz>,
                  Xi0Core::DCAPi0ToPV<Xi0Core::XPi0, Xi0Core::YPi0, Xi0Core::ZPi0, Xi0Core::Photon1Px, Xi0Core::Photon1Py, Xi0Core::Photon1Pz, Xi0Core::Photon2Px, Xi0Core::Photon2Py, Xi0Core::Photon2Pz>,

                  // Dynamic columns for Lambda
                  Xi0Core::RadiusLambda<Xi0Core::XLambda, Xi0Core::YLambda>,
                  Xi0Core::LambdaCosPA<Xi0Core::XLambda, Xi0Core::YLambda, Xi0Core::ZLambda, Xi0Core::LambdaPx, Xi0Core::LambdaPy, Xi0Core::LambdaPz>,
                  Xi0Core::DCALambdaToPV<Xi0Core::XLambda, Xi0Core::YLambda, Xi0Core::ZLambda, Xi0Core::LambdaPx, Xi0Core::LambdaPy, Xi0Core::LambdaPz>,
                  Xi0Core::LambdaPt<Xi0Core::LambdaPx, Xi0Core::LambdaPy>,
                  Xi0Core::LambdaP<Xi0Core::LambdaPx, Xi0Core::LambdaPy, Xi0Core::LambdaPz>,
                  Xi0Core::LambdaEta<Xi0Core::LambdaPx, Xi0Core::LambdaPy, Xi0Core::LambdaPz>,
                  Xi0Core::LambdaY<Xi0Core::LambdaPx, Xi0Core::LambdaPy, Xi0Core::LambdaPz>,
                  Xi0Core::LambdaPhi<Xi0Core::LambdaPx, Xi0Core::LambdaPy>,

                  // Dynamic columns for Photon1
                  Xi0Core::Photon1Pt<Xi0Core::Photon1Px, Xi0Core::Photon1Py>,
                  Xi0Core::Photon1P<Xi0Core::Photon1Px, Xi0Core::Photon1Py, Xi0Core::Photon1Pz>,
                  Xi0Core::Photon1Eta<Xi0Core::Photon1Px, Xi0Core::Photon1Py, Xi0Core::Photon1Pz>,
                  Xi0Core::Photon1Y<Xi0Core::Photon1Px, Xi0Core::Photon1Py, Xi0Core::Photon1Pz>,
                  Xi0Core::Photon1Phi<Xi0Core::Photon1Px, Xi0Core::Photon1Py>,

                  // Dynamic columns for Photon2
                  Xi0Core::Photon2Pt<Xi0Core::Photon2Px, Xi0Core::Photon2Py>,
                  Xi0Core::Photon2P<Xi0Core::Photon2Px, Xi0Core::Photon2Py, Xi0Core::Photon2Pz>,
                  Xi0Core::Photon2Eta<Xi0Core::Photon2Px, Xi0Core::Photon2Py, Xi0Core::Photon2Pz>,
                  Xi0Core::Photon2Y<Xi0Core::Photon2Px, Xi0Core::Photon2Py, Xi0Core::Photon2Pz>,
                  Xi0Core::Photon2Phi<Xi0Core::Photon2Px, Xi0Core::Photon2Py>);

DECLARE_SOA_TABLE(Xi0CollRefs, "AOD", "XI0COLLREFS", //! optional table to refer back to a collision
                  o2::soa::Index<>, v0data::StraCollisionId);

DECLARE_SOA_TABLE(Xi0Indices, "AOD", "XI0INDICES", //! optional table to refer back to V0Cores
                  o2::soa::Index<>, Xi0Core::Photon1Index, Xi0Core::Photon2Index, Xi0Core::LambdaIndex);

// for MC
namespace Xi0MCCore
{
DECLARE_SOA_COLUMN(Photon1Index, photon1Index, int);
DECLARE_SOA_COLUMN(Photon2Index, photon2Index, int);
DECLARE_SOA_COLUMN(LambdaIndex, lambdaIndex, int);

DECLARE_SOA_COLUMN(Photon1MCPx, photon1mcpx, float);
DECLARE_SOA_COLUMN(Photon1MCPy, photon1mcpy, float);
DECLARE_SOA_COLUMN(Photon1MCPz, photon1mcpz, float);
DECLARE_SOA_COLUMN(IsPhoton1Primary, isPhoton1Primary, bool);
DECLARE_SOA_COLUMN(Photon1PDGCodePositive, photon1PDGCodePositive, int);
DECLARE_SOA_COLUMN(Photon1PDGCodeNegative, photon1PDGCodeNegative, int);
DECLARE_SOA_COLUMN(Photon1PDGCode, photon1PDGCode, int);
DECLARE_SOA_COLUMN(Photon1PDGCodeMother, photon1PDGCodeMother, int);

DECLARE_SOA_COLUMN(Photon2MCPx, photon2mcpx, float);
DECLARE_SOA_COLUMN(Photon2MCPy, photon2mcpy, float);
DECLARE_SOA_COLUMN(Photon2MCPz, photon2mcpz, float);
DECLARE_SOA_COLUMN(IsPhoton2Primary, isPhoton2Primary, bool);
DECLARE_SOA_COLUMN(Photon2PDGCodePositive, photon2PDGCodePositive, int);
DECLARE_SOA_COLUMN(Photon2PDGCodeNegative, photon2PDGCodeNegative, int);
DECLARE_SOA_COLUMN(Photon2PDGCode, photon2PDGCode, int);
DECLARE_SOA_COLUMN(Photon2PDGCodeMother, photon2PDGCodeMother, int);

DECLARE_SOA_COLUMN(LambdaMCPx, lambdamcpx, float);
DECLARE_SOA_COLUMN(LambdaMCPy, lambdamcpy, float);
DECLARE_SOA_COLUMN(LambdaMCPz, lambdamcpz, float);
DECLARE_SOA_COLUMN(IsLambdaPrimary, isLambdaPrimary, bool);
DECLARE_SOA_COLUMN(LambdaPDGCodePositive, lambdaPDGCodePositive, int);
DECLARE_SOA_COLUMN(LambdaPDGCodeNegative, lambdaPDGCodeNegative, int);
DECLARE_SOA_COLUMN(LambdaPDGCode, lambdaPDGCode, int);
DECLARE_SOA_COLUMN(LambdaPDGCodeMother, lambdaPDGCodeMother, int);

DECLARE_SOA_COLUMN(Pi0MCx, pi0mcx, float);
DECLARE_SOA_COLUMN(Pi0MCy, pi0mcy, float);
DECLARE_SOA_COLUMN(Pi0MCz, pi0mcz, float);
DECLARE_SOA_COLUMN(IsPi0Primary, isPi0Primary, bool);
DECLARE_SOA_COLUMN(Pi0MCprocess, pi0mcprocess, int);
DECLARE_SOA_COLUMN(Pi0PDGCode, pi0PDGCode, int);

DECLARE_SOA_COLUMN(MCx, mcx, float);
DECLARE_SOA_COLUMN(MCy, mcy, float);
DECLARE_SOA_COLUMN(MCz, mcz, float);
DECLARE_SOA_COLUMN(IsPhysicalPrimary, isPhysicalPrimary, bool);
DECLARE_SOA_COLUMN(MCprocess, mcprocess, int);
DECLARE_SOA_COLUMN(PDGCode, pdgCode, int);

DECLARE_SOA_COLUMN(PDGCodeMother, pdgCodeMother, int);

DECLARE_SOA_DYNAMIC_COLUMN(MCPx, mcpx, //! Xi0 MC px
                           [](float photon1MCPx, float photon2MCPx, float lambdaMCPx) -> float { return photon1MCPx + photon2MCPx + lambdaMCPx; });
DECLARE_SOA_DYNAMIC_COLUMN(MCPy, mcpy, //! Xi0 MC py
                           [](float photon1MCPy, float photon2MCPy, float lambdaMCPy) -> float { return photon1MCPy + photon2MCPy + lambdaMCPy; });
DECLARE_SOA_DYNAMIC_COLUMN(MCPz, mcpz, //! Xi0 MC pz
                           [](float photon1MCPz, float photon2MCPz, float lambdaMCPz) -> float { return photon1MCPz + photon2MCPz + lambdaMCPz; });

DECLARE_SOA_DYNAMIC_COLUMN(MCPt, mcpt,
                           [](float photon1MCPx, float photon1MCPy, float photon2MCPx, float photon2MCPy, float lambdaMCPx, float lambdaMCPy) -> float {
                             return RecoDecay::pt(std::array{photon1MCPx + photon2MCPx + lambdaMCPx, photon1MCPy + photon2MCPy + lambdaMCPy});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(MCP, mcp, //! Total momentum in GeV/c
                           [](float photon1MCPx, float photon1MCPy, float photon1MCPz, float photon2MCPx, float photon2MCPy, float photon2MCPz, float lambdaMCPx, float lambdaMCPy, float lambdaMCPz) -> float {
                             return RecoDecay::sqrtSumOfSquares(photon1MCPx + photon2MCPx + lambdaMCPx, photon1MCPy + photon2MCPy + lambdaMCPy, photon1MCPz + photon2MCPz + lambdaMCPz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(RapidityMC, rapidityMC,
                           [](float photon1MCPx, float photon1MCPy, float photon1MCPz, float photon2MCPx, float photon2MCPy, float photon2MCPz, float lambdaMCPx, float lambdaMCPy, float lambdaMCPz) -> float {
                             return RecoDecay::y(std::array{photon1MCPx + photon2MCPx + lambdaMCPx, photon1MCPy + photon2MCPy + lambdaMCPy, photon1MCPz + photon2MCPz + lambdaMCPz}, o2::constants::physics::MassXi0);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(MCPhi, mcPhi, //! Phi in the range [0, 2pi)
                           [](float photon1MCPx, float photon1MCPy, float photon2MCPx, float photon2MCPy, float lambdaMCPx, float lambdaMCPy) -> float { return RecoDecay::phi(photon1MCPx + photon2MCPx + lambdaMCPx, photon1MCPy + photon2MCPy + lambdaMCPy); });

DECLARE_SOA_DYNAMIC_COLUMN(MCEta, mcEta, //! Pseudorapidity
                           [](float photon1MCPx, float photon1MCPy, float photon1MCPz, float photon2MCPx, float photon2MCPy, float photon2MCPz, float lambdaMCPx, float lambdaMCPy, float lambdaMCPz) -> float {
                             return RecoDecay::eta(std::array{photon1MCPx + photon2MCPx + lambdaMCPx, photon1MCPy + photon2MCPy + lambdaMCPy, photon1MCPz + photon2MCPz + lambdaMCPz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(MCRadius, mcRadius, //! Xi0 decay radius (2D, centered at zero)
                           [](float x, float y) -> float { return RecoDecay::sqrtSumOfSquares(x, y); });

DECLARE_SOA_DYNAMIC_COLUMN(MCRadiusPi0, mcRadiusPi0, //! Pi0 decay radius (2D, centered at zero)
                           [](float x, float y) -> float { return RecoDecay::sqrtSumOfSquares(x, y); });

DECLARE_SOA_DYNAMIC_COLUMN(Pi0MCPx, pi0mcpx, //! Pi0 MC px
                           [](float photon1MCPx, float photon2MCPx) -> float { return photon1MCPx + photon2MCPx; });
DECLARE_SOA_DYNAMIC_COLUMN(Pi0MCPy, pi0mcpy, //! Pi0 MC py
                           [](float photon1MCPy, float photon2MCPy) -> float { return photon1MCPy + photon2MCPy; });
DECLARE_SOA_DYNAMIC_COLUMN(Pi0MCPz, pi0mcpz, //! Pi0 MC pz
                           [](float photon1MCPz, float photon2MCPz) -> float { return photon1MCPz + photon2MCPz; });

DECLARE_SOA_DYNAMIC_COLUMN(Pi0MCPt, pi0mcpt,
                           [](float photon1MCPx, float photon1MCPy, float photon2MCPx, float photon2MCPy) -> float {
                             return RecoDecay::pt(std::array{photon1MCPx + photon2MCPx, photon1MCPy + photon2MCPy});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Pi0MCP, pi0mcp, //! Total momentum in GeV/c
                           [](float photon1MCPx, float photon1MCPy, float photon1MCPz, float photon2MCPx, float photon2MCPy, float photon2MCPz) -> float {
                             return RecoDecay::sqrtSumOfSquares(photon1MCPx + photon2MCPx, photon1MCPy + photon2MCPy, photon1MCPz + photon2MCPz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Pi0MCMass, pi0MCMass,
                           [](float photon1MCPx, float photon1MCPy, float photon1MCPz, float photon2MCPx, float photon2MCPy, float photon2MCPz) -> float {
                             std::array<float, 3> pVecPhoton1{photon1MCPx, photon1MCPy, photon1MCPz};
                             std::array<float, 3> pVecPhoton2{photon2MCPx, photon2MCPy, photon2MCPz};
                             auto arrMom = std::array{pVecPhoton1, pVecPhoton2};
                             return RecoDecay::m(arrMom, std::array{o2::constants::physics::MassPhoton, o2::constants::physics::MassPhoton});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Pi0RapidityMC, pi0RapidityMC,
                           [](float photon1MCPx, float photon1MCPy, float photon1MCPz, float photon2MCPx, float photon2MCPy, float photon2MCPz) -> float {
                             return RecoDecay::y(std::array{photon1MCPx + photon2MCPx, photon1MCPy + photon2MCPy, photon1MCPz + photon2MCPz}, o2::constants::physics::MassPi0);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Pi0MCPhi, pi0mcphi, //! Phi in the range [0, 2pi)
                           [](float photon1MCPx, float photon1MCPy, float photon2MCPx, float photon2MCPy) -> float { return RecoDecay::phi(photon1MCPx + photon2MCPx, photon1MCPy + photon2MCPy); });

DECLARE_SOA_DYNAMIC_COLUMN(Pi0MCEta, pi0mceta, //! Pseudorapidity
                           [](float photon1MCPx, float photon1MCPy, float photon1MCPz, float photon2MCPx, float photon2MCPy, float photon2MCPz) -> float {
                             return RecoDecay::eta(std::array{photon1MCPx + photon2MCPx, photon1MCPy + photon2MCPy, photon1MCPz + photon2MCPz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Pi0MCOPAngle, pi0mcopAngle,
                           [](float photon1MCPx, float photon1MCPy, float photon1MCPz, float photon2MCPx, float photon2MCPy, float photon2MCPz) {
                             TVector3 v1(photon1MCPx, photon1MCPy, photon1MCPz);
                             TVector3 v2(photon2MCPx, photon2MCPy, photon2MCPz);
                             return v1.Angle(v2);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon1MCPt, photon1MCPt, //! Transverse momentum in GeV/c
                           [](float photon1MCPx, float photon1MCPy) -> float {
                             return RecoDecay::sqrtSumOfSquares(photon1MCPx, photon1MCPy);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon1MCP, photon1MCp, //! Total momentum in GeV/c
                           [](float photon1MCPx, float photon1MCPy, float photon1MCPz) -> float {
                             return RecoDecay::sqrtSumOfSquares(photon1MCPx, photon1MCPy, photon1MCPz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon1MCEta, photon1MCEta, //! Pseudorapidity, conditionally defined to avoid FPEs
                           [](float photon1MCPx, float photon1MCPy, float photon1MCPz) -> float {
                             return RecoDecay::eta(std::array{photon1MCPx, photon1MCPy, photon1MCPz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon1MCY, photon1MCY, //! Rapidity
                           [](float photon1MCPx, float photon1MCPy, float photon1MCPz) -> float {
                             return RecoDecay::y(std::array{photon1MCPx, photon1MCPy, photon1MCPz}, o2::constants::physics::MassGamma);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon1MCPhi, photon1MCPhi, //! Phi in the range [0, 2pi)
                           [](float photon1MCPx, float photon1MCPy) -> float { return RecoDecay::phi(photon1MCPx, photon1MCPy); });

DECLARE_SOA_DYNAMIC_COLUMN(Photon2MCPt, photon2MCPt, //! Transverse momentum in GeV/c
                           [](float photon2MCPx, float photon2MCPy) -> float {
                             return RecoDecay::sqrtSumOfSquares(photon2MCPx, photon2MCPy);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon2MCP, photon2MCp, //! Total momentum in GeV/c
                           [](float photon2MCPx, float photon2MCPy, float photon2MCPz) -> float {
                             return RecoDecay::sqrtSumOfSquares(photon2MCPx, photon2MCPy, photon2MCPz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon2MCEta, photon2MCEta, //! Pseudorapidity, conditionally defined to avoid FPEs
                           [](float photon2MCPx, float photon2MCPy, float photon2MCPz) -> float {
                             return RecoDecay::eta(std::array{photon2MCPx, photon2MCPy, photon2MCPz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon2MCY, photon2MCY, //! Rapidity
                           [](float photon2MCPx, float photon2MCPy, float photon2MCPz) -> float {
                             return RecoDecay::y(std::array{photon2MCPx, photon2MCPy, photon2MCPz}, o2::constants::physics::MassGamma);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(Photon2MCPhi, photon2MCPhi, //! Phi in the range [0, 2pi)
                           [](float photon2MCPx, float photon2MCPy) -> float { return RecoDecay::phi(photon2MCPx, photon2MCPy); });

DECLARE_SOA_DYNAMIC_COLUMN(LambdaMCPt, lambdaMCPt, //! Transverse momentum in GeV/c
                           [](float lambdaMCPx, float lambdaMCPy) -> float {
                             return RecoDecay::sqrtSumOfSquares(lambdaMCPx, lambdaMCPy);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(LambdaMCP, lambdaMCp, //! Total momentum in GeV/c
                           [](float lambdaMCPx, float lambdaMCPy, float lambdaMCPz) -> float {
                             return RecoDecay::sqrtSumOfSquares(lambdaMCPx, lambdaMCPy, lambdaMCPz);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(LambdaMCEta, lambdaMCEta, //! Pseudorapidity, conditionally defined to avoid FPEs
                           [](float lambdaMCPx, float lambdaMCPy, float lambdaMCPz) -> float {
                             return RecoDecay::eta(std::array{lambdaMCPx, lambdaMCPy, lambdaMCPz});
                           });

DECLARE_SOA_DYNAMIC_COLUMN(LambdaMCY, lambdaMCY, //! Rapidity
                           [](float lambdaMCPx, float lambdaMCPy, float lambdaMCPz) -> float {
                             return RecoDecay::y(std::array{lambdaMCPx, lambdaMCPy, lambdaMCPz}, o2::constants::physics::MassLambda);
                           });

DECLARE_SOA_DYNAMIC_COLUMN(LambdaMCPhi, lambdaMCPhi, //! Phi in the range [0, 2pi)
                           [](float lambdaMCPx, float lambdaMCPy) -> float { return RecoDecay::phi(lambdaMCPx, lambdaMCPy); });

} // namespace Xi0MCCore

DECLARE_SOA_TABLE(Xi0MCCores, "AOD", "XI0MCCORES",
                  // Basic properties
                  Xi0MCCore::Photon1MCPx, Xi0MCCore::Photon1MCPy, Xi0MCCore::Photon1MCPz,
                  Xi0MCCore::IsPhoton1Primary, Xi0MCCore::Photon1PDGCodePositive, Xi0MCCore::Photon1PDGCodeNegative, Xi0MCCore::Photon1PDGCode, Xi0MCCore::Photon1PDGCodeMother,

                  Xi0MCCore::Photon2MCPx, Xi0MCCore::Photon2MCPy, Xi0MCCore::Photon2MCPz,
                  Xi0MCCore::IsPhoton2Primary, Xi0MCCore::Photon2PDGCodePositive, Xi0MCCore::Photon2PDGCodeNegative, Xi0MCCore::Photon2PDGCode, Xi0MCCore::Photon2PDGCodeMother,

                  Xi0MCCore::LambdaMCPx, Xi0MCCore::LambdaMCPy, Xi0MCCore::LambdaMCPz,
                  Xi0MCCore::IsLambdaPrimary, Xi0MCCore::LambdaPDGCodePositive, Xi0MCCore::LambdaPDGCodeNegative, Xi0MCCore::LambdaPDGCode, Xi0MCCore::LambdaPDGCodeMother,

                  Xi0MCCore::Pi0MCx, Xi0MCCore::Pi0MCy, Xi0MCCore::Pi0MCz,
                  Xi0MCCore::IsPi0Primary, Xi0MCCore::Pi0MCprocess, Xi0MCCore::Pi0PDGCode,

                  Xi0MCCore::MCx, Xi0MCCore::MCy, Xi0MCCore::MCz,
                  Xi0MCCore::IsPhysicalPrimary, Xi0MCCore::MCprocess, Xi0MCCore::PDGCode, Xi0MCCore::PDGCodeMother,

                  // Dynamic columns
                  Xi0MCCore::MCPx<Xi0MCCore::Photon1MCPx, Xi0MCCore::Photon2MCPx, Xi0MCCore::LambdaMCPx>,
                  Xi0MCCore::MCPy<Xi0MCCore::Photon1MCPy, Xi0MCCore::Photon2MCPy, Xi0MCCore::LambdaMCPy>,
                  Xi0MCCore::MCPz<Xi0MCCore::Photon1MCPz, Xi0MCCore::Photon2MCPz, Xi0MCCore::LambdaMCPz>,
                  Xi0MCCore::MCPt<Xi0MCCore::Photon1MCPx, Xi0MCCore::Photon1MCPy, Xi0MCCore::Photon2MCPx, Xi0MCCore::Photon2MCPy, Xi0MCCore::LambdaMCPx, Xi0MCCore::LambdaMCPy>,
                  Xi0MCCore::MCP<Xi0MCCore::Photon1MCPx, Xi0MCCore::Photon1MCPy, Xi0MCCore::Photon1MCPz, Xi0MCCore::Photon2MCPx, Xi0MCCore::Photon2MCPy, Xi0MCCore::Photon2MCPz, Xi0MCCore::LambdaMCPx, Xi0MCCore::LambdaMCPy, Xi0MCCore::LambdaMCPz>,
                  Xi0MCCore::RapidityMC<Xi0MCCore::Photon1MCPx, Xi0MCCore::Photon1MCPy, Xi0MCCore::Photon1MCPz, Xi0MCCore::Photon2MCPx, Xi0MCCore::Photon2MCPy, Xi0MCCore::Photon2MCPz, Xi0MCCore::LambdaMCPx, Xi0MCCore::LambdaMCPy, Xi0MCCore::LambdaMCPz>,
                  Xi0MCCore::MCPhi<Xi0MCCore::Photon1MCPx, Xi0MCCore::Photon1MCPy, Xi0MCCore::Photon2MCPx, Xi0MCCore::Photon2MCPy, Xi0MCCore::LambdaMCPx, Xi0MCCore::LambdaMCPy>,
                  Xi0MCCore::MCEta<Xi0MCCore::Photon1MCPx, Xi0MCCore::Photon1MCPy, Xi0MCCore::Photon1MCPz, Xi0MCCore::Photon2MCPx, Xi0MCCore::Photon2MCPy, Xi0MCCore::Photon2MCPz, Xi0MCCore::LambdaMCPx, Xi0MCCore::LambdaMCPy, Xi0MCCore::LambdaMCPz>,

                  Xi0MCCore::MCRadius<Xi0MCCore::MCx, Xi0MCCore::MCy>,
                  Xi0MCCore::MCRadiusPi0<Xi0MCCore::Pi0MCx, Xi0MCCore::Pi0MCy>,

                  Xi0MCCore::Pi0MCPx<Xi0MCCore::Photon1MCPx, Xi0MCCore::Photon2MCPx>,
                  Xi0MCCore::Pi0MCPy<Xi0MCCore::Photon1MCPy, Xi0MCCore::Photon2MCPy>,
                  Xi0MCCore::Pi0MCPz<Xi0MCCore::Photon1MCPz, Xi0MCCore::Photon2MCPz>,
                  Xi0MCCore::Pi0MCPt<Xi0MCCore::Photon1MCPx, Xi0MCCore::Photon1MCPy, Xi0MCCore::Photon2MCPx, Xi0MCCore::Photon2MCPy>,
                  Xi0MCCore::Pi0MCP<Xi0MCCore::Photon1MCPx, Xi0MCCore::Photon1MCPy, Xi0MCCore::Photon1MCPz, Xi0MCCore::Photon2MCPx, Xi0MCCore::Photon2MCPy, Xi0MCCore::Photon2MCPz>,
                  Xi0MCCore::Pi0MCMass<Xi0MCCore::Photon1MCPx, Xi0MCCore::Photon1MCPy, Xi0MCCore::Photon1MCPz, Xi0MCCore::Photon2MCPx, Xi0MCCore::Photon2MCPy, Xi0MCCore::Photon2MCPz>,
                  Xi0MCCore::Pi0RapidityMC<Xi0MCCore::Photon1MCPx, Xi0MCCore::Photon1MCPy, Xi0MCCore::Photon1MCPz, Xi0MCCore::Photon2MCPx, Xi0MCCore::Photon2MCPy, Xi0MCCore::Photon2MCPz>,
                  Xi0MCCore::Pi0MCPhi<Xi0MCCore::Photon1MCPx, Xi0MCCore::Photon1MCPy, Xi0MCCore::Photon2MCPx, Xi0MCCore::Photon2MCPy>,
                  Xi0MCCore::Pi0MCEta<Xi0MCCore::Photon1MCPx, Xi0MCCore::Photon1MCPy, Xi0MCCore::Photon1MCPz, Xi0MCCore::Photon2MCPx, Xi0MCCore::Photon2MCPy, Xi0MCCore::Photon2MCPz>,
                  Xi0MCCore::Pi0MCOPAngle<Xi0MCCore::Photon1MCPx, Xi0MCCore::Photon1MCPy, Xi0MCCore::Photon1MCPz, Xi0MCCore::Photon2MCPx, Xi0MCCore::Photon2MCPy, Xi0MCCore::Photon2MCPz>,

                  Xi0MCCore::Photon1MCPt<Xi0MCCore::Photon1MCPx, Xi0MCCore::Photon1MCPy>,
                  Xi0MCCore::Photon1MCP<Xi0MCCore::Photon1MCPx, Xi0MCCore::Photon1MCPy, Xi0MCCore::Photon1MCPz>,
                  Xi0MCCore::Photon1MCEta<Xi0MCCore::Photon1MCPx, Xi0MCCore::Photon1MCPy, Xi0MCCore::Photon1MCPz>,
                  Xi0MCCore::Photon1MCY<Xi0MCCore::Photon1MCPx, Xi0MCCore::Photon1MCPy, Xi0MCCore::Photon1MCPz>,
                  Xi0MCCore::Photon1MCPhi<Xi0MCCore::Photon1MCPx, Xi0MCCore::Photon1MCPy>,

                  Xi0MCCore::Photon2MCPt<Xi0MCCore::Photon2MCPx, Xi0MCCore::Photon2MCPy>,
                  Xi0MCCore::Photon2MCP<Xi0MCCore::Photon2MCPx, Xi0MCCore::Photon2MCPy, Xi0MCCore::Photon2MCPz>,
                  Xi0MCCore::Photon2MCEta<Xi0MCCore::Photon2MCPx, Xi0MCCore::Photon2MCPy, Xi0MCCore::Photon2MCPz>,
                  Xi0MCCore::Photon2MCY<Xi0MCCore::Photon2MCPx, Xi0MCCore::Photon2MCPy, Xi0MCCore::Photon2MCPz>,
                  Xi0MCCore::Photon2MCPhi<Xi0MCCore::Photon2MCPx, Xi0MCCore::Photon2MCPy>,

                  Xi0MCCore::LambdaMCPt<Xi0MCCore::LambdaMCPx, Xi0MCCore::LambdaMCPy>,
                  Xi0MCCore::LambdaMCP<Xi0MCCore::LambdaMCPx, Xi0MCCore::LambdaMCPy, Xi0MCCore::LambdaMCPz>,
                  Xi0MCCore::LambdaMCEta<Xi0MCCore::LambdaMCPx, Xi0MCCore::LambdaMCPy, Xi0MCCore::LambdaMCPz>,
                  Xi0MCCore::LambdaMCY<Xi0MCCore::LambdaMCPx, Xi0MCCore::LambdaMCPy, Xi0MCCore::LambdaMCPz>,
                  Xi0MCCore::LambdaMCPhi<Xi0MCCore::LambdaMCPx, Xi0MCCore::LambdaMCPy>);

DECLARE_SOA_TABLE(Xi0MCCollRefs, "AOD", "XI0MCCOLLREFS", //! optional table to refer back to a collision
                  o2::soa::Index<>, v0data::StraMCCollisionId);

DECLARE_SOA_TABLE(Xi0MCIndices, "AOD", "XI0MCINDICES", //! optional table to refer back to V0MCCores
                  o2::soa::Index<>, Xi0MCCore::Photon1Index, Xi0MCCore::Photon2Index, Xi0MCCore::LambdaIndex);

// Generated Xi0s (filled from McParticles by the sigma0builder):
// N.B.: Xi0s are not stored in CascMCCores, as the strangeness builder only
//       handles charged cascades (Xi-/Omega-)
namespace xi0Gen
{
DECLARE_SOA_COLUMN(IsXi0, isXi0, bool); // true: Xi0, false: anti-Xi0
DECLARE_SOA_COLUMN(IsPhysicalPrimary, isPhysicalPrimary, bool);
DECLARE_SOA_COLUMN(ProducedByGenerator, producedByGenerator, bool);
DECLARE_SOA_COLUMN(MCPt, mcpt, float); // MC pT
DECLARE_SOA_COLUMN(MCY, mcy, float);   // MC Y
} // namespace xi0Gen

DECLARE_SOA_TABLE(Xi0Gens, "AOD", "XI0GENS",
                  xi0Gen::IsXi0,
                  xi0Gen::IsPhysicalPrimary,
                  xi0Gen::ProducedByGenerator,
                  xi0Gen::MCPt,
                  xi0Gen::MCY);

DECLARE_SOA_TABLE(Xi0GenCollRefs, "AOD", "XI0GENCOLLREFS", //! optional table to refer back to a collision
                  o2::soa::Index<>, v0data::StraMCCollisionId);

} // namespace o2::aod

#endif // PWGLF_DATAMODEL_LFSIGMATABLES_H_
