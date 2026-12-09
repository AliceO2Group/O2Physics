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

/// \file treeCreatorToXiPiQa.cxx
/// \brief Writer of the omegac0 or xic0 to Xi Pi candidates in the form of flat tables to be stored in TTrees.
///        In this file are defined and filled the output tables
///
/// \author Jinhyun Park <jinhyun.park@cern.ch>, Pusan National University
/// \author Krista Smith <krista.lizbeth.smith@cern.ch>, Pusan National University

#include "PWGHF/Core/CentralityEstimation.h"
#include "PWGHF/Core/DecayChannels.h"
#include "PWGHF/Core/HfHelper.h"
#include "PWGHF/DataModel/AliasTables.h"
#include "PWGHF/DataModel/CandidateReconstructionTables.h"
#include "PWGHF/DataModel/CandidateSelectionTables.h"
#include "PWGLF/DataModel/mcCentrality.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/Core/RecoDecay.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/runDataProcessing.h>

#include <cmath>
#include <cstdint>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

// SV Reco method
enum {
  DCAFITTER = 0,
  KFPARTICLE
};

// Table size
enum {
  FULL = 0,
  LITE
};

namespace o2::aod
{
namespace full
{
// collision info
DECLARE_SOA_COLUMN(IsEventSel8, isEventSel8, bool);
DECLARE_SOA_COLUMN(IsEventSelZ, isEventSelZ, bool);
DECLARE_SOA_COLUMN(Centrality, centrality, float);
// selection info
DECLARE_SOA_COLUMN(IsSelToXiPi, isSelToXiPi, int);
// from creator
DECLARE_SOA_COLUMN(PvX, pvX, float);
DECLARE_SOA_COLUMN(PvY, pvY, float);
DECLARE_SOA_COLUMN(PvZ, pvZ, float);
DECLARE_SOA_COLUMN(CharmBaryonDecayVtxX, charmBaryonDecayVtxX, float);
DECLARE_SOA_COLUMN(CharmBaryonDecayVtxY, charmBaryonDecayVtxY, float);
DECLARE_SOA_COLUMN(CharmBaryonDecayVtxZ, charmBaryonDecayVtxZ, float);
DECLARE_SOA_COLUMN(CascadeDecayVtxX, cascadeDecayVtxX, float);
DECLARE_SOA_COLUMN(CascadeDecayVtxY, cascadeDecayVtxY, float);
DECLARE_SOA_COLUMN(CascadeDecayVtxZ, cascadeDecayVtxZ, float);
DECLARE_SOA_COLUMN(V0DecayVtxX, v0DecayVtxX, float);
DECLARE_SOA_COLUMN(V0DecayVtxY, v0DecayVtxY, float);
DECLARE_SOA_COLUMN(V0DecayVtxZ, v0DecayVtxZ, float);
DECLARE_SOA_COLUMN(CascBachSign, cascBachSign, int8_t); // sign of pi <- xi
DECLARE_SOA_COLUMN(CharmBaryonPx, charmBaryonPx, float);
DECLARE_SOA_COLUMN(CharmBaryonPy, charmBaryonPy, float);
DECLARE_SOA_COLUMN(CharmBaryonPz, charmBaryonPz, float);
DECLARE_SOA_COLUMN(CascadeFitPx, cascadeFitPx, float);
DECLARE_SOA_COLUMN(CascadeFitPy, cascadeFitPy, float);
DECLARE_SOA_COLUMN(CascadeFitPz, cascadeFitPz, float);
DECLARE_SOA_COLUMN(CharmBachFitPx, charmBachFitPx, float);
DECLARE_SOA_COLUMN(CharmBachFitPy, charmBachFitPy, float);
DECLARE_SOA_COLUMN(CharmBachFitPz, charmBachFitPz, float);
DECLARE_SOA_COLUMN(PxLambda, pxLambda, float);
DECLARE_SOA_COLUMN(PyLambda, pyLambda, float);
DECLARE_SOA_COLUMN(PzLambda, pzLambda, float);
DECLARE_SOA_COLUMN(CharmBaryonPt, charmBaryonPt, float);
DECLARE_SOA_COLUMN(CharmBaryonY, charmBaryonY, float);
DECLARE_SOA_COLUMN(CharmBachFitPt, charmBachFitPt, float);
DECLARE_SOA_COLUMN(CascBachPx, cascBachPx, float);
DECLARE_SOA_COLUMN(CascBachPy, cascBachPy, float);
DECLARE_SOA_COLUMN(CascBachPz, cascBachPz, float);
DECLARE_SOA_COLUMN(V0PosDauPx, v0PosDauPx, float);
DECLARE_SOA_COLUMN(V0PosDauPy, v0PosDauPy, float);
DECLARE_SOA_COLUMN(V0PosDauPz, v0PosDauPz, float);
DECLARE_SOA_COLUMN(V0NegDauPx, v0NegDauPx, float);
DECLARE_SOA_COLUMN(V0NegDauPy, v0NegDauPy, float);
DECLARE_SOA_COLUMN(V0NegDauPz, v0NegDauPz, float);
DECLARE_SOA_COLUMN(CascadeImpactParXY, cascadeImpactParXY, float);
DECLARE_SOA_COLUMN(CharmBachImpactParXY, charmBachImpactParXY, float);
DECLARE_SOA_COLUMN(CascadeImpactParZ, cascadeImpactParZ, float);
DECLARE_SOA_COLUMN(CharmBachImpactParZ, charmBachImpactParZ, float);
DECLARE_SOA_COLUMN(CascadeErrImpactParXY, cascadeErrImpactParXY, float);
DECLARE_SOA_COLUMN(CharmBachErrImpactParXY, charmBachErrImpactParXY, float);
DECLARE_SOA_COLUMN(V0InvMassLambda, v0InvMassLambda, float);
DECLARE_SOA_COLUMN(CascadeInvMass, cascadeInvMass, float);
DECLARE_SOA_COLUMN(CharmBaryonInvMass, charmBaryonInvMass, float);
DECLARE_SOA_COLUMN(V0CosPA, v0CosPA, float);
DECLARE_SOA_COLUMN(CharmBaryonCosPA, charmBaryonCosPA, float);
DECLARE_SOA_COLUMN(CascadeCosPA, cascadeCosPA, float);
DECLARE_SOA_COLUMN(V0CosPAXY, v0CosPAXY, float);
DECLARE_SOA_COLUMN(CharmBaryonCosPAXY, charmBaryonCosPAXY, float);
DECLARE_SOA_COLUMN(CascadeCosPAXY, cascadeCosPAXY, float);
DECLARE_SOA_COLUMN(CharmBaryonCTauXicHypothesis, charmBaryonCTauXicHypothesis, float);
DECLARE_SOA_COLUMN(CTauCascade, cTauCascade, float);
DECLARE_SOA_COLUMN(CTauV0, cTauV0, float);
DECLARE_SOA_COLUMN(CTauXic, cTauXic, float);
DECLARE_SOA_COLUMN(V0PosDauEta, v0PosDauEta, float);
DECLARE_SOA_COLUMN(V0NegDauEta, v0NegDauEta, float);
DECLARE_SOA_COLUMN(CascBachEta, cascBachEta, float);
DECLARE_SOA_COLUMN(CharmBachEta, charmBachEta, float);
DECLARE_SOA_COLUMN(CharmBaryonEta, charmBaryonEta, float);
DECLARE_SOA_COLUMN(CascadeEta, cascadeEta, float);
DECLARE_SOA_COLUMN(PhiCharmBaryon, phiCharmBaryon, float);
DECLARE_SOA_COLUMN(YCharmBaryon, yCharmBaryon, float);
DECLARE_SOA_COLUMN(V0Eta, v0Eta, float);
DECLARE_SOA_COLUMN(V0PosDauDcaXYToPv, v0PosDauDcaXYToPv, float);
DECLARE_SOA_COLUMN(V0NegDauDcaXYToPv, v0NegDauDcaXYToPv, float);
DECLARE_SOA_COLUMN(CascBachDcaXYToPv, cascBachDcaXYToPv, float);
DECLARE_SOA_COLUMN(V0PosDauDcaZToPv, v0PosDauDcaZToPv, float);
DECLARE_SOA_COLUMN(V0NegDauDcaZToPv, v0NegDauDcaZToPv, float);
DECLARE_SOA_COLUMN(CascBachDcaZToPv, cascBachDcaZToPv, float);
DECLARE_SOA_COLUMN(CascadeDcaDau, cascadeDcaDau, float);
DECLARE_SOA_COLUMN(V0DcaDau, v0DcaDau, float);
DECLARE_SOA_COLUMN(CharmBaryonDcaDau, charmBaryonDcaDau, float);
DECLARE_SOA_COLUMN(CharmBaryonDecayLength, charmBaryonDecayLength, float);
DECLARE_SOA_COLUMN(CascadeDecayLength, cascadeDecayLength, float);
DECLARE_SOA_COLUMN(V0DecayLength, v0DecayLength, float);
DECLARE_SOA_COLUMN(CharmBaryonErrorDecayLength, charmBaryonErrorDecayLength, float);
DECLARE_SOA_COLUMN(CharmBaryonErrorDecayLengthXY, charmBaryonErrorDecayLengthXY, float);
DECLARE_SOA_COLUMN(CascadeNormImpPar, cascadeNormImpPar, double);
DECLARE_SOA_COLUMN(CharmBachNormImpPar, charmBachNormImpPar, double);
DECLARE_SOA_COLUMN(CharmBaryonNormDecayLength, charmBaryonNormDecayLength, double);
DECLARE_SOA_COLUMN(CharmBachIsGlobalTrackWoDca, charmBachIsGlobalTrackWoDca, bool);
DECLARE_SOA_COLUMN(CharmBachItsNCls, charmBachItsNCls, uint8_t);
DECLARE_SOA_COLUMN(CharmBachTpcNClsCrossedRows, charmBachTpcNClsCrossedRows, int16_t);
DECLARE_SOA_COLUMN(CascBachTpcNClsCrossedRows, cascBachTpcNClsCrossedRows, int16_t);
DECLARE_SOA_COLUMN(V0PosDauTpcNClsCrossedRows, v0PosDauTpcNClsCrossedRows, int16_t);
DECLARE_SOA_COLUMN(V0NegDauTpcNClsCrossedRows, v0NegDauTpcNClsCrossedRows, int16_t);
// from creator - MC
DECLARE_SOA_COLUMN(FlagMcMatchRec, flagMcMatchRec, int8_t); // reconstruction level
DECLARE_SOA_COLUMN(OriginRec, originRec, int8_t);
DECLARE_SOA_COLUMN(FlagMcMatchGen, flagMcMatchGen, int8_t); // generated level
DECLARE_SOA_COLUMN(OriginGen, originGen, int8_t);
DECLARE_SOA_COLUMN(CharmBachTpcNSigma, charmBachTpcNSigma, float);
DECLARE_SOA_COLUMN(CascBachTpcNSigma, cascBachTpcNSigma, float);
DECLARE_SOA_COLUMN(LambdaPiTpcNSigma, lambdaPiTpcNSigma, float);
DECLARE_SOA_COLUMN(LambdaPrTpcNSigma, lambdaPrTpcNSigma, float);
DECLARE_SOA_COLUMN(CharmBachTofNSigma, charmBachTofNSigma, float);
DECLARE_SOA_COLUMN(CascBachTofNSigma, cascBachTofNSigma, float);
DECLARE_SOA_COLUMN(LambdaPiTofNSigma, lambdaPiTofNSigma, float);
DECLARE_SOA_COLUMN(LambdaPrTofNSigma, lambdaPrTofNSigma, float);
// Additional track information
DECLARE_SOA_COLUMN(CharmBachTpcNClsFound, charmBachTpcNClsFound, int16_t);
DECLARE_SOA_COLUMN(CharmBachTpcCrossedRowsOverFindableCls, charmBachTpcCrossedRowsOverFindableCls, float);
DECLARE_SOA_COLUMN(CharmBachTpcChi2NCl, charmBachTpcChi2NCl, float);
DECLARE_SOA_COLUMN(CharmBachHasTpc, charmBachHasTpc, bool);
DECLARE_SOA_COLUMN(CharmBachHasTof, charmBachHasTof, bool);
DECLARE_SOA_COLUMN(CascBachTpcNClsFound, cascBachTpcNClsFound, int16_t);
DECLARE_SOA_COLUMN(CascBachTpcCrossedRowsOverFindableCls, cascBachTpcCrossedRowsOverFindableCls, float);
DECLARE_SOA_COLUMN(CascBachTpcChi2NCl, cascBachTpcChi2NCl, float);
DECLARE_SOA_COLUMN(CascBachHasTpc, cascBachHasTpc, bool);
DECLARE_SOA_COLUMN(CascBachHasTof, cascBachHasTof, bool);
DECLARE_SOA_COLUMN(V0PosDauTpcNClsFound, v0PosDauTpcNClsFound, int16_t);
DECLARE_SOA_COLUMN(V0PosDauTpcCrossedRowsOverFindableCls, v0PosDauTpcCrossedRowsOverFindableCls, float);
DECLARE_SOA_COLUMN(V0PosDauTpcChi2NCl, v0PosDauTpcChi2NCl, float);
DECLARE_SOA_COLUMN(V0PosDauHasTpc, v0PosDauHasTpc, bool);
DECLARE_SOA_COLUMN(V0PosDauHasTof, v0PosDauHasTof, bool);
DECLARE_SOA_COLUMN(V0NegDauTpcNClsFound, v0NegDauTpcNClsFound, int16_t);
DECLARE_SOA_COLUMN(V0NegDauTpcCrossedRowsOverFindableCls, v0NegDauTpcCrossedRowsOverFindableCls, float);
DECLARE_SOA_COLUMN(V0NegDauTpcChi2NCl, v0NegDauTpcChi2NCl, float);
DECLARE_SOA_COLUMN(V0NegDauHasTpc, v0NegDauHasTpc, bool);
DECLARE_SOA_COLUMN(V0NegDauHasTof, v0NegDauHasTof, bool);
DECLARE_SOA_COLUMN(CharmBachItsChi2NCl, charmBachItsChi2NCl, float);
DECLARE_SOA_COLUMN(CharmBachItsNClsInnerBarrel, charmBachItsNClsInnerBarrel, uint8_t);
DECLARE_SOA_COLUMN(CharmBachTrackPt, charmBachTrackPt, float);
DECLARE_SOA_COLUMN(CascBachTrackPt, cascBachTrackPt, float);
DECLARE_SOA_COLUMN(V0PosDauHasItsOrTrd, v0PosDauHasItsOrTrd, bool);
DECLARE_SOA_COLUMN(V0NegDauHasItsOrTrd, v0NegDauHasItsOrTrd, bool);
DECLARE_SOA_COLUMN(CharmBachIsQualityTrackIts, charmBachIsQualityTrackIts, bool);
// from creator KF
DECLARE_SOA_COLUMN(KfDcaXYPiFromXic, kfDcaXYPiFromXic, float);
DECLARE_SOA_COLUMN(KfDcaXYCascToPv, kfDcaXYCascToPv, float);
DECLARE_SOA_COLUMN(Chi2GeoV0, chi2GeoV0, float);
DECLARE_SOA_COLUMN(Chi2GeoCasc, chi2GeoCasc, float);
DECLARE_SOA_COLUMN(Chi2GeoXic, chi2GeoXic, float);
DECLARE_SOA_COLUMN(Chi2MassV0, chi2MassV0, float);
DECLARE_SOA_COLUMN(Chi2MassCasc, chi2MassCasc, float);
DECLARE_SOA_COLUMN(V0ldl, v0ldl, float);
DECLARE_SOA_COLUMN(Cascldl, cascldl, float);
DECLARE_SOA_COLUMN(Xicldl, xicldl, float);
DECLARE_SOA_COLUMN(Chi2TopoV0ToPv, chi2TopoV0ToPv, float);
DECLARE_SOA_COLUMN(Chi2TopoCascToPv, chi2TopoCascToPv, float);
DECLARE_SOA_COLUMN(Chi2TopoPiFromXicToPv, chi2TopoPiFromXicToPv, float);
DECLARE_SOA_COLUMN(Chi2TopoXicToPv, chi2TopoXicToPv, float);
DECLARE_SOA_COLUMN(Chi2TopoV0ToCasc, chi2TopoV0ToCasc, float);
DECLARE_SOA_COLUMN(Chi2TopoCascToXic, chi2TopoCascToXic, float);
DECLARE_SOA_COLUMN(DecayLenXYLambda, decayLenXYLambda, float);
DECLARE_SOA_COLUMN(DecayLenXYCasc, decayLenXYCasc, float);
DECLARE_SOA_COLUMN(DecayLenXYXic, decayLenXYXic, float);
DECLARE_SOA_COLUMN(CosPaV0ToCasc, cosPaV0ToCasc, float);
DECLARE_SOA_COLUMN(CosPaV0ToPv, cosPaV0ToPv, float);
DECLARE_SOA_COLUMN(CosPaCascToXic, cosPaCascToXic, float);
DECLARE_SOA_COLUMN(CosPaCascToPv, cosPaCascToPv, float);
DECLARE_SOA_COLUMN(CosPaXicToPv, cosPaXicToPv, float);
DECLARE_SOA_COLUMN(KfRapXic, kfRapXic, float);
DECLARE_SOA_COLUMN(KfptPiFromXic, kfptPiFromXic, float);
DECLARE_SOA_COLUMN(KfptXic, kfptXic, float);
DECLARE_SOA_COLUMN(CosThetaStarPiFromXic, cosThetaStarPiFromXic, float);
DECLARE_SOA_COLUMN(CtXic, ctXic, float);
DECLARE_SOA_COLUMN(EtaXic, etaXic, float);
DECLARE_SOA_COLUMN(V0Ndf, v0Ndf, float);
DECLARE_SOA_COLUMN(CascNdf, cascNdf, float);
DECLARE_SOA_COLUMN(XicNdf, xicNdf, float);
DECLARE_SOA_COLUMN(MassV0Ndf, massV0Ndf, float);
DECLARE_SOA_COLUMN(MassCascNdf, massCascNdf, float);
DECLARE_SOA_COLUMN(V0Chi2OverNdf, v0Chi2OverNdf, float);
DECLARE_SOA_COLUMN(CascChi2OverNdf, cascChi2OverNdf, float);
DECLARE_SOA_COLUMN(XicChi2OverNdf, xicChi2OverNdf, float);
DECLARE_SOA_COLUMN(MassV0Chi2OverNdf, massV0Chi2OverNdf, float);
DECLARE_SOA_COLUMN(MassCascChi2OverNdf, massCascChi2OverNdf, float);
// MC
DECLARE_SOA_COLUMN(ParticlePdg, particlePdg, int);
DECLARE_SOA_COLUMN(PtGenB, ptGenB, float);
DECLARE_SOA_COLUMN(NContribMax, nContribMax, int);
DECLARE_SOA_COLUMN(NRecoColl, nRecoColl, int);
DECLARE_SOA_COLUMN(HasRecoCollTVX, hasRecoCollTVX, bool);
DECLARE_SOA_COLUMN(HasRecoCollSel8, hasRecoCollSel8, bool);
DECLARE_SOA_COLUMN(HasRecoCollSel8Zvtx, hasRecoCollSel8Zvtx, bool);
DECLARE_SOA_COLUMN(HasBcPassedTVX, hasBcPassedTVX, bool);
DECLARE_SOA_COLUMN(HasBcPassedTF, hasBcPassedTF, bool);
DECLARE_SOA_COLUMN(HasBcPassedITSROF, hasBcPassedITSROF, bool);

} // namespace full

DECLARE_SOA_TABLE(HfToXiPiEvs, "AOD", "HFTOXIPIEV",
                  full::IsEventSel8, full::IsEventSelZ);

DECLARE_SOA_TABLE(HfToXiPiFulls, "AOD", "HFTOXIPIFULL",
                  // Collision and primary vertex
                  full::PvX,
                  full::PvY,
                  full::PvZ,
                  full::Centrality,
                  collision::NumContrib,
                  collision::Chi2,
                  // Charm baryon
                  full::CharmBaryonDecayVtxX,
                  full::CharmBaryonDecayVtxY,
                  full::CharmBaryonDecayVtxZ,
                  full::CharmBaryonPt,
                  full::CharmBaryonPx,
                  full::CharmBaryonPy,
                  full::CharmBaryonPz,
                  full::CharmBaryonY,
                  full::CharmBaryonInvMass,
                  full::CharmBaryonCosPA,
                  full::CharmBaryonCosPAXY,
                  full::CharmBaryonCTauXicHypothesis,
                  full::CharmBaryonEta,
                  full::CharmBaryonDcaDau,
                  full::CharmBaryonDecayLength,
                  full::CharmBaryonErrorDecayLength,
                  full::CharmBaryonErrorDecayLengthXY,
                  full::CharmBaryonNormDecayLength,
                  // Cascade
                  full::CascadeDecayVtxX,
                  full::CascadeDecayVtxY,
                  full::CascadeDecayVtxZ,
                  full::CascadeFitPx,
                  full::CascadeFitPy,
                  full::CascadeFitPz,
                  full::CascadeImpactParXY,
                  full::CascadeImpactParZ,
                  full::CascadeErrImpactParXY,
                  full::CascadeInvMass,
                  full::CascadeCosPA,
                  full::CascadeCosPAXY,
                  full::CascadeEta,
                  full::CascadeDcaDau,
                  full::CascadeDecayLength,
                  full::CascadeNormImpPar,
                  // V0
                  full::V0DecayVtxX,
                  full::V0DecayVtxY,
                  full::V0DecayVtxZ,
                  full::V0InvMassLambda,
                  full::V0CosPA,
                  full::V0CosPAXY,
                  full::V0Eta,
                  full::V0DcaDau,
                  full::V0DecayLength,
                  // Charm bachelor
                  full::CharmBachFitPt,
                  full::CharmBachTrackPt,
                  full::CharmBachFitPx,
                  full::CharmBachFitPy,
                  full::CharmBachFitPz,
                  full::CharmBachImpactParXY,
                  full::CharmBachImpactParZ,
                  full::CharmBachErrImpactParXY,
                  full::CharmBachEta,
                  full::CharmBachNormImpPar,
                  full::CharmBachIsGlobalTrackWoDca,
                  full::CharmBachItsNCls,
                  full::CharmBachTpcNClsCrossedRows,
                  full::CharmBachTpcNSigma,
                  full::CharmBachTofNSigma,
                  full::CharmBachTpcNClsFound,
                  full::CharmBachTpcCrossedRowsOverFindableCls,
                  full::CharmBachTpcChi2NCl,
                  full::CharmBachHasTpc,
                  full::CharmBachHasTof,
                  full::CharmBachItsChi2NCl,
                  full::CharmBachItsNClsInnerBarrel,
                  full::CharmBachIsQualityTrackIts,
                  // Cascade bachelor
                  full::CascBachSign,
                  full::CascBachTrackPt,
                  full::CascBachPx,
                  full::CascBachPy,
                  full::CascBachPz,
                  full::CascBachEta,
                  full::CascBachDcaXYToPv,
                  full::CascBachDcaZToPv,
                  full::CascBachTpcNClsCrossedRows,
                  full::CascBachTpcNSigma,
                  full::CascBachTofNSigma,
                  full::CascBachTpcNClsFound,
                  full::CascBachTpcCrossedRowsOverFindableCls,
                  full::CascBachTpcChi2NCl,
                  full::CascBachHasTpc,
                  full::CascBachHasTof,
                  // Positive V0 daughter
                  full::V0PosDauPx,
                  full::V0PosDauPy,
                  full::V0PosDauPz,
                  full::V0PosDauEta,
                  full::V0PosDauDcaXYToPv,
                  full::V0PosDauDcaZToPv,
                  full::V0PosDauTpcNClsCrossedRows,
                  full::V0PosDauTpcNClsFound,
                  full::V0PosDauTpcCrossedRowsOverFindableCls,
                  full::V0PosDauTpcChi2NCl,
                  full::V0PosDauHasTpc,
                  full::V0PosDauHasTof,
                  full::V0PosDauHasItsOrTrd,
                  // Negative V0 daughter
                  full::V0NegDauPx,
                  full::V0NegDauPy,
                  full::V0NegDauPz,
                  full::V0NegDauEta,
                  full::V0NegDauDcaXYToPv,
                  full::V0NegDauDcaZToPv,
                  full::V0NegDauTpcNClsCrossedRows,
                  full::V0NegDauTpcNClsFound,
                  full::V0NegDauTpcCrossedRowsOverFindableCls,
                  full::V0NegDauTpcChi2NCl,
                  full::V0NegDauHasTpc,
                  full::V0NegDauHasTof,
                  full::V0NegDauHasItsOrTrd,
                  // Lambda pion PID
                  full::LambdaPiTpcNSigma,
                  full::LambdaPiTofNSigma,
                  // Lambda proton PID
                  full::LambdaPrTpcNSigma,
                  full::LambdaPrTofNSigma,
                  // Selection and MC matching
                  full::IsSelToXiPi,
                  full::FlagMcMatchRec,
                  full::OriginRec);

DECLARE_SOA_TABLE(HfToXiPiLites, "AOD", "HFTOXIPILITE",
                  full::PvX, full::PvY, full::PvZ, full::Centrality, collision::NumContrib, collision::Chi2,
                  full::CharmBaryonDecayVtxX, full::CharmBaryonDecayVtxY, full::CharmBaryonDecayVtxZ,
                  full::CascadeDecayVtxX, full::CascadeDecayVtxY, full::CascadeDecayVtxZ,
                  full::V0DecayVtxX, full::V0DecayVtxY, full::V0DecayVtxZ,
                  full::CascBachSign,
                  full::CharmBaryonPt, full::CharmBachFitPt,
                  full::CharmBaryonPx, full::CharmBaryonPy, full::CharmBaryonPz,
                  full::CharmBachFitPx, full::CharmBachFitPy, full::CharmBachFitPz,
                  full::CascBachPx, full::CascBachPy, full::CascBachPz,
                  full::V0PosDauPx, full::V0PosDauPy, full::V0PosDauPz,
                  full::V0NegDauPx, full::V0NegDauPy, full::V0NegDauPz,
                  full::CascadeImpactParXY, full::CharmBachImpactParXY,
                  full::CascadeErrImpactParXY, full::CharmBachErrImpactParXY,
                  full::V0InvMassLambda, full::CascadeInvMass, full::CharmBaryonInvMass,
                  full::V0CosPA, full::CharmBaryonCosPA, full::CascadeCosPA,
                  full::V0PosDauEta, full::V0NegDauEta, full::CascBachEta, full::CharmBachEta, full::CharmBaryonEta,
                  full::V0PosDauDcaXYToPv, full::V0NegDauDcaXYToPv, full::CascBachDcaXYToPv,
                  full::CascadeDcaDau, full::V0DcaDau, full::CharmBaryonDcaDau,
                  full::CharmBaryonErrorDecayLength, full::CascadeNormImpPar, full::CharmBachNormImpPar,
                  full::CharmBachIsGlobalTrackWoDca, full::CharmBachItsNCls,
                  full::CharmBachTpcNClsCrossedRows, full::CascBachTpcNClsCrossedRows, full::V0PosDauTpcNClsCrossedRows, full::V0NegDauTpcNClsCrossedRows,
                  full::CharmBachTpcNSigma, full::CascBachTpcNSigma, full::LambdaPiTpcNSigma, full::LambdaPrTpcNSigma,
                  full::CharmBachTofNSigma, full::CascBachTofNSigma, full::LambdaPiTofNSigma, full::LambdaPrTofNSigma,
                  full::IsSelToXiPi, full::FlagMcMatchRec, full::OriginRec);

DECLARE_SOA_TABLE(HfKfXicFulls, "AOD", "HFKFXICFULL",
                  full::Centrality,
                  full::CharmBachTpcNSigma, full::CharmBachTofNSigma, full::CascBachTpcNSigma, full::CascBachTofNSigma,
                  full::LambdaPiTpcNSigma, full::LambdaPiTofNSigma, full::LambdaPrTpcNSigma, full::LambdaPrTofNSigma,
                  full::KfDcaXYPiFromXic, full::CascadeDcaDau, full::V0DcaDau, full::CharmBaryonDcaDau, full::KfDcaXYCascToPv,
                  full::V0PosDauDcaXYToPv, full::V0NegDauDcaXYToPv, full::CascBachDcaXYToPv,
                  full::Chi2GeoV0, full::Chi2GeoCasc, full::Chi2GeoXic,
                  full::V0ldl, full::Cascldl,
                  full::Chi2TopoV0ToPv, full::Chi2TopoCascToPv, full::Chi2TopoXicToPv,
                  full::Chi2TopoV0ToCasc, full::Chi2TopoCascToXic,
                  full::DecayLenXYLambda, full::DecayLenXYCasc, full::DecayLenXYXic,
                  full::CosPaV0ToCasc, full::CosPaV0ToPv, full::CosPaCascToXic, full::CosPaCascToPv, // full::CosPaXicToPv,
                  full::V0InvMassLambda, full::CascadeInvMass, full::CharmBaryonInvMass,
                  full::KfRapXic, full::KfptPiFromXic, full::KfptXic,
                  full::CosThetaStarPiFromXic, full::CtXic, full::EtaXic,
                  full::V0Ndf, full::CascNdf, full::XicNdf,
                  full::V0Chi2OverNdf, full::CascChi2OverNdf, full::XicChi2OverNdf,
                  full::IsSelToXiPi, full::FlagMcMatchRec, full::OriginRec);

DECLARE_SOA_TABLE(HfCandToXiPiGen, "AOD", "HFCANDTOXIPIGEN",
                  full::CharmBaryonInvMass,
                  full::CharmBaryonPt,
                  full::CharmBaryonEta,
                  full::PhiCharmBaryon,
                  full::YCharmBaryon,
                  full::FlagMcMatchGen,
                  full::OriginGen,
                  full::ParticlePdg,
                  full::PtGenB,
                  full::NContribMax,
                  full::NRecoColl,
                  full::HasRecoCollTVX,
                  full::HasRecoCollSel8,
                  full::HasRecoCollSel8Zvtx,
                  full::HasBcPassedTVX,
                  full::HasBcPassedTF,
                  full::HasBcPassedITSROF);

} // namespace o2::aod

/// Writes the full information in an output TTree
struct HfTreeCreatorToXiPiQa {

  Produces<o2::aod::HfToXiPiFulls> rowCandidateFull;
  Produces<o2::aod::HfToXiPiLites> rowCandidateLite;
  Produces<o2::aod::HfKfXicFulls> rowKfCandidate;
  Produces<o2::aod::HfCandToXiPiGen> rowCandidateParticles;
  Produces<o2::aod::HfToXiPiEvs> rowEv;

  Configurable<int> selectionFlag{"selectionFlag", 7, "Selection threshold: 1 skims, 3 topology, 7 PID, 15 ML"};
  Configurable<float> zPvCut{"zPvCut", 10., "Cut on absolute value of primary vertex z coordinate"};
  Configurable<int> decayChannelSelection{"decayChannelSelection", hf_decay::hf_cand_casc_bach_qa::DecayChannelMain::Xic0ToXiPi, "Decay channel used to match particle information"};
  Configurable<bool> fillGenTable{"fillGenTable", true, "Fill generated MC information if requested"};

  using MyTrackTable = soa::Join<aod::TracksWExtra, aod::TrackSelection, aod::TracksPidPi, aod::TracksPidPr>;
  using MyTrackTableLf = soa::Join<aod::TracksIU, aod::TracksExtra, aod::TracksPidPi, aod::TracksPidPr>;
  using MyCandTableDca = soa::Filtered<soa::Join<aod::HfCandCascBachQa, aod::HfSelToXiPiQa>>;
  using MyCandTableKf = soa::Filtered<soa::Join<aod::HfCandCascBachQa, aod::HfCandCascBachKfQa, aod::HfSelToXiPiQa>>;
  using MyCandTableXic0McDca = soa::Filtered<soa::Join<aod::HfCandCascBachQa, aod::HfSelToXiPiQa, aod::HfCandCascBachMCRecQa>>;
  using MyCandTableXic0McKf = soa::Filtered<soa::Join<aod::HfCandCascBachQa, aod::HfCandCascBachKfQa, aod::HfSelToXiPiQa, aod::HfCandCascBachMCRecQa>>;
  using MyCandTableOmegac0McDca = MyCandTableXic0McDca;
  using MyEventTable = soa::Join<aod::Collisions, aod::EvSels>;
  using MyEventTableWithFT0C = soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Cs>;
  using MyEventTableWithFT0M = soa::Join<aod::Collisions, aod::EvSels, aod::CentFT0Ms>;
  using MyEventTableWithNTracksPV = soa::Join<aod::Collisions, aod::EvSels, aod::CentNTPVs>;
  using MyEventTableWithMcLabels = soa::Join<aod::Collisions, aod::EvSels, aod::McCollisionLabels>;
  using MyEventTableWithMcLabelsFT0C = soa::Join<aod::Collisions, aod::EvSels, aod::McCollisionLabels, aod::CentFT0Cs>;
  using MyEventTableWithMcLabelsFT0M = soa::Join<aod::Collisions, aod::EvSels, aod::McCollisionLabels, aod::CentFT0Ms>;
  using MyEventTableWithMcLabelsNTracksPV = soa::Join<aod::Collisions, aod::EvSels, aod::McCollisionLabels, aod::CentNTPVs>;

  using MatchedGenXiPi = soa::Filtered<soa::Join<aod::McParticles, aod::HfCandCascBachMCGenQa>>;

  using McCollisionsCentFT0Cs = soa::Join<aod::McCollisions, aod::McCentFT0Cs>;
  using McCollisionsCentFT0Ms = soa::Join<aod::McCollisions, aod::McCentFT0Ms>;

  using BcInfo = soa::Join<aod::BCs, aod::Timestamps, aod::BcSels>;

  Filter filterSelectCandidates = aod::hf_sel_candidate_to_xi_pi_qa::isSelToXiPi >= selectionFlag;
  Filter filterRecXiPi = nabs(aod::hf_cand_mc_flag::flagMcMatchRec) == decayChannelSelection;
  Filter filterGenXiPi = nabs(aod::hf_cand_mc_flag::flagMcMatchGen) == decayChannelSelection;

  PresliceUnsorted<MyEventTableWithMcLabels> colPerMcCollision = aod::mccollisionlabel::mcCollisionId;

  void init(InitContext const&)
  {
    if ((doprocessMcLiteXic0 && doprocessMcLiteOmegac0) || (doprocessMcFullXic0 && doprocessMcFullOmegac0)) {
      LOGF(fatal, "Both Xic0 and Omegac0 MC processes enabled, please choose ONLY one!");
    }
  }

  //////////////////////////////////////////////////////
  //                                                  //
  //       Fill functions to fill in the tables       //
  //                                                  //
  //////////////////////////////////////////////////////

  template <bool useCentrality, typename T>
  void fillEvent(const T& collision)
  {
    rowEv(collision.sel8(), std::abs(collision.posZ()) < zPvCut);
  }

  template <int svReco, int tableSize, bool useCentrality, typename MyEventTableType, typename T>
  void fillCandidate(const T& candidate, MyTrackTable const& tracks, MyTrackTableLf const& lfTracks, int8_t flagMc, int8_t originMc)
  {
    float centrality = -999.f;
    if constexpr (useCentrality) {
      const auto& collision = candidate.template collision_as<MyEventTableType>();
      centrality = o2::hf_centrality::getCentralityColl(collision);
    }

    auto trackV0PosDau = lfTracks.rawIteratorAt(candidate.posTrackId());
    auto trackV0NegDau = lfTracks.rawIteratorAt(candidate.negTrackId());
    auto trackPiFromCasc = lfTracks.rawIteratorAt(candidate.bachelorId());
    auto trackPiFromCharm = tracks.rawIteratorAt(candidate.prong1Id());

    auto trackPiFromLam = trackV0NegDau;
    auto trackPrFromLam = trackV0PosDau;
    if (trackPiFromCharm.sign() < 0) {
      trackPiFromLam = trackV0PosDau;
      trackPrFromLam = trackV0NegDau;
    }

    if constexpr (svReco == DCAFITTER) {
      if constexpr (tableSize == LITE) {
        rowCandidateLite(candidate.posX(),
                         candidate.posY(),
                         candidate.posZ(),
                         centrality,
                         candidate.template collision_as<MyEventTableType>().numContrib(),
                         candidate.template collision_as<MyEventTableType>().chi2(),
                         candidate.xSecondaryVertex(),
                         candidate.ySecondaryVertex(),
                         candidate.zSecondaryVertex(),
                         candidate.xCascadeVertex(),
                         candidate.yCascadeVertex(),
                         candidate.zCascadeVertex(),
                         candidate.xV0Vertex(),
                         candidate.yV0Vertex(),
                         candidate.zV0Vertex(),
                         trackPiFromCasc.sign(),
                         candidate.pt(),
                         RecoDecay::pt(candidate.pxProng1(), candidate.pyProng1()),
                         candidate.px(),
                         candidate.py(),
                         candidate.pz(),
                         candidate.pxProng1(),
                         candidate.pyProng1(),
                         candidate.pzProng1(),
                         trackPiFromCasc.px(),
                         trackPiFromCasc.py(),
                         trackPiFromCasc.pz(),
                         trackV0PosDau.px(),
                         trackV0PosDau.py(),
                         trackV0PosDau.pz(),
                         trackV0NegDau.px(),
                         trackV0NegDau.py(),
                         trackV0NegDau.pz(),
                         candidate.impactParameter0(),
                         candidate.impactParameter1(),
                         candidate.errorImpactParameter0(),
                         candidate.errorImpactParameter1(),
                         candidate.massLambda(),
                         candidate.massCascade(),
                         HfHelper::invMassXiczeroToXiPi(candidate),
                         candidate.cpaV0(),
                         candidate.cpa(),
                         candidate.cpaCascade(),
                         trackV0PosDau.eta(),
                         trackV0NegDau.eta(),
                         trackPiFromCasc.eta(),
                         trackPiFromCharm.eta(),
                         candidate.eta(),
                         candidate.impactParameterXYV0PosDau(),
                         candidate.impactParameterXYV0NegDau(),
                         candidate.impactParameterXYCascadeBach(),
                         candidate.dcaCascadeDaughters(),
                         candidate.dcaV0Daughters(),
                         candidate.dcaDaughters(),
                         candidate.errorDecayLength(),
                         candidate.impactParameterNormalised0(),
                         candidate.impactParameterNormalised1(),
                         trackPiFromCharm.isGlobalTrackWoDCA(),
                         trackPiFromCharm.itsNCls(),
                         trackPiFromCharm.tpcNClsCrossedRows(),
                         trackPiFromCasc.tpcNClsCrossedRows(),
                         trackV0PosDau.tpcNClsCrossedRows(),
                         trackV0NegDau.tpcNClsCrossedRows(),
                         trackPiFromCharm.tpcNSigmaPi(),
                         trackPiFromCasc.tpcNSigmaPi(),
                         trackPiFromLam.tpcNSigmaPi(),
                         trackPrFromLam.tpcNSigmaPr(),
                         trackPiFromCharm.tofNSigmaPi(),
                         trackPiFromCasc.tofNSigmaPi(),
                         trackPiFromLam.tofNSigmaPi(),
                         trackPrFromLam.tofNSigmaPr(),
                         candidate.isSelToXiPi(),
                         flagMc,
                         originMc);
      } else {
        rowCandidateFull(
          // Collision and primary vertex
          candidate.posX(),
          candidate.posY(),
          candidate.posZ(),
          centrality,
          candidate.template collision_as<MyEventTableType>().numContrib(),
          candidate.template collision_as<MyEventTableType>().chi2(),
          // Charm baryon
          candidate.xSecondaryVertex(),
          candidate.ySecondaryVertex(),
          candidate.zSecondaryVertex(),
          candidate.pt(),
          candidate.px(),
          candidate.py(),
          candidate.pz(),
          HfHelper::yXiczero(candidate),
          HfHelper::invMassXiczeroToXiPi(candidate),
          candidate.cpa(),
          candidate.cpaXY(),
          HfHelper::ctXiczero(candidate), // TODO: this gives incorrect value for Omegac0, need to use proper helper function for Omegac0->XiPi
          candidate.eta(),
          candidate.dcaDaughters(),
          candidate.decayLength(),
          candidate.errorDecayLength(),
          candidate.errorDecayLengthXY(),
          candidate.decayLengthNormalised(),
          // Cascade
          candidate.xCascadeVertex(),
          candidate.yCascadeVertex(),
          candidate.zCascadeVertex(),
          candidate.pxProng0(),
          candidate.pyProng0(),
          candidate.pzProng0(),
          candidate.impactParameter0(),
          candidate.impactParameterZ0(),
          candidate.errorImpactParameter0(),
          candidate.massCascade(),
          candidate.cpaCascade(),
          candidate.cpaXYCascade(),
          candidate.etaCascade(),
          candidate.dcaCascadeDaughters(),
          candidate.decayLengthCascade(),
          candidate.impactParameterNormalised0(),
          // V0
          candidate.xV0Vertex(),
          candidate.yV0Vertex(),
          candidate.zV0Vertex(),
          candidate.massLambda(),
          candidate.cpaV0(),
          candidate.cpaXYV0(),
          candidate.etaV0(),
          candidate.dcaV0Daughters(),
          candidate.decayLengthV0(),
          // Charm bachelor
          RecoDecay::pt(candidate.pxProng1(), candidate.pyProng1()),
          trackPiFromCharm.pt(),
          candidate.pxProng1(),
          candidate.pyProng1(),
          candidate.pzProng1(),
          candidate.impactParameter1(),
          candidate.impactParameterZ1(),
          candidate.errorImpactParameter1(),
          trackPiFromCharm.eta(),
          candidate.impactParameterNormalised1(),
          trackPiFromCharm.isGlobalTrackWoDCA(),
          trackPiFromCharm.itsNCls(),
          trackPiFromCharm.tpcNClsCrossedRows(),
          trackPiFromCharm.tpcNSigmaPi(),
          trackPiFromCharm.tofNSigmaPi(),
          trackPiFromCharm.tpcNClsFound(),
          trackPiFromCharm.tpcCrossedRowsOverFindableCls(),
          trackPiFromCharm.tpcChi2NCl(),
          trackPiFromCharm.hasTPC(),
          trackPiFromCharm.hasTOF(),
          trackPiFromCharm.itsChi2NCl(),
          trackPiFromCharm.itsNClsInnerBarrel(),
          trackPiFromCharm.isQualityTrackITS(),
          // Cascade bachelor
          trackPiFromCasc.sign(),
          trackPiFromCasc.pt(),
          trackPiFromCasc.px(),
          trackPiFromCasc.py(),
          trackPiFromCasc.pz(),
          trackPiFromCasc.eta(),
          candidate.impactParameterXYCascadeBach(),
          candidate.impactParameterZCascadeBach(),
          trackPiFromCasc.tpcNClsCrossedRows(),
          trackPiFromCasc.tpcNSigmaPi(),
          trackPiFromCasc.tofNSigmaPi(),
          trackPiFromCasc.tpcNClsFound(),
          trackPiFromCasc.tpcCrossedRowsOverFindableCls(),
          trackPiFromCasc.tpcChi2NCl(),
          trackPiFromCasc.hasTPC(),
          trackPiFromCasc.hasTOF(),
          // Positive V0 daughter
          trackV0PosDau.px(),
          trackV0PosDau.py(),
          trackV0PosDau.pz(),
          trackV0PosDau.eta(),
          candidate.impactParameterXYV0PosDau(),
          candidate.impactParameterZV0PosDau(),
          trackV0PosDau.tpcNClsCrossedRows(),
          trackV0PosDau.tpcNClsFound(),
          trackV0PosDau.tpcCrossedRowsOverFindableCls(),
          trackV0PosDau.tpcChi2NCl(),
          trackV0PosDau.hasTPC(),
          trackV0PosDau.hasTOF(),
          trackV0PosDau.hasITS() || trackV0PosDau.hasTRD(),
          // Negative V0 daughter
          trackV0NegDau.px(),
          trackV0NegDau.py(),
          trackV0NegDau.pz(),
          trackV0NegDau.eta(),
          candidate.impactParameterXYV0NegDau(),
          candidate.impactParameterZV0NegDau(),
          trackV0NegDau.tpcNClsCrossedRows(),
          trackV0NegDau.tpcNClsFound(),
          trackV0NegDau.tpcCrossedRowsOverFindableCls(),
          trackV0NegDau.tpcChi2NCl(),
          trackV0NegDau.hasTPC(),
          trackV0NegDau.hasTOF(),
          trackV0NegDau.hasITS() || trackV0NegDau.hasTRD(),
          // Lambda pion PID
          trackPiFromLam.tpcNSigmaPi(),
          trackPiFromLam.tofNSigmaPi(),
          // Lambda proton PID
          trackPrFromLam.tpcNSigmaPr(),
          trackPrFromLam.tofNSigmaPr(),
          // Selection and MC matching
          candidate.isSelToXiPi(),
          flagMc,
          originMc);
      }
    } else {
      if constexpr (tableSize == LITE) {
        // currently, no lite sized table for KFParticle
      } else {
        rowKfCandidate(centrality,
                       trackPiFromCharm.tpcNSigmaPi(),
                       trackPiFromCharm.tofNSigmaPi(),
                       trackPiFromCasc.tpcNSigmaPi(),
                       trackPiFromCasc.tofNSigmaPi(),
                       trackPiFromLam.tpcNSigmaPi(),
                       trackPiFromLam.tofNSigmaPi(),
                       trackPrFromLam.tpcNSigmaPr(),
                       trackPrFromLam.tofNSigmaPr(),
                       candidate.impactParameter1(),
                       candidate.dcaCascadeDaughters(),
                       candidate.dcaV0Daughters(),
                       candidate.dcaDaughters(),
                       candidate.impactParameter0(),
                       candidate.impactParameterXYV0PosDau(),
                       candidate.impactParameterXYV0NegDau(),
                       candidate.impactParameterXYCascadeBach(),
                       candidate.chi2GeoV0(),
                       candidate.chi2GeoCascade(),
                       candidate.chi2Geo(),
                       candidate.decayLengthNormKfV0(),
                       candidate.decayLengthNormKfCascade(),
                       candidate.chi2TopoOverNdfV0ToPv(),
                       candidate.chi2TopoOverNdfCascadeToPv(),
                       candidate.chi2TopoOverNdfToPv(),
                       candidate.chi2TopoOverNdfV0ToCascade(),
                       candidate.chi2TopoOverNdfCascadeToCharmHadron(),
                       candidate.decayLengthXYV0(),
                       candidate.decayLengthXYCascade(),
                       candidate.decayLengthXY(),
                       candidate.cpaV0ToCascade(),
                       candidate.cpaV0(),
                       candidate.cpaCascadeToCharmHadron(),
                       candidate.cpaCascade(),
                       candidate.massLambda(),
                       candidate.massCascade(),
                       HfHelper::invMassXiczeroToXiPi(candidate),
                       HfHelper::yXiczero(candidate), // TODO: this gives incorrect value for Omegac0, need to use proper helper function for Omegac0->XiPi
                       RecoDecay::sqrtSumOfSquares(candidate.pxProng1(), candidate.pyProng1()),
                       candidate.pt(),
                       HfHelper::cosThetaStarXiczeroToXiPi(candidate), // TODO: this gives incorrect value for Omegac0, need to use proper helper function for Omegac0->XiPi
                       HfHelper::ctXiczero(candidate),                 // TODO: this gives incorrect value for Omegac0, need to use proper helper function for Omegac0->XiPi
                       candidate.eta(),
                       candidate.ndfGeoV0(),
                       candidate.ndfGeoCascade(),
                       candidate.ndfGeo(),
                       candidate.chi2GeoOverNdfV0(),
                       candidate.chi2GeoOverNdfCascade(),
                       candidate.chi2GeoOverNdf(),
                       candidate.isSelToXiPi(),
                       flagMc,
                       originMc);
      }
    }
  }

  template <typename McCollType, typename CollType, typename CandType>
  void fillParticle(const CandType& mcParticles, const CollType& collisions, const BcInfo& bcInfo)
  {
    for (const auto& particle : mcParticles) {

      auto ptGen = particle.pt();
      auto yGen = particle.y();

      int nContribMax = 0;
      bool recoCollPassedTvx = false;
      bool recoCollPassedSel8 = false;
      bool recoCollPassedSel8Zvtx = false;

      auto mcCollision = particle.template mcCollision_as<McCollType>();

      const auto& recoCollsPerMcColl = collisions.sliceBy(colPerMcCollision, mcCollision.globalIndex());
      const auto& bc = mcCollision.template bc_as<BcInfo>();

      for (const auto& recoCol : recoCollsPerMcColl) {
        nContribMax = recoCol.numContrib() > nContribMax ? recoCol.numContrib() : nContribMax;
        if (recoCol.selection_bit(aod::evsel::kIsTriggerTVX)) {
          recoCollPassedTvx = true;
          if (recoCol.sel8()) {
            recoCollPassedSel8 = true;
            if (std::abs(recoCol.posZ()) < zPvCut) {
              recoCollPassedSel8Zvtx = true;
              break;
            }
          }
        }
      }


      float ptGenBhad = (particle.originMcGen() == RecoDecay::OriginType::NonPrompt) ? mcParticles.rawIteratorAt(particle.idxBhadMotherPart()).pt() : -999.f;

      rowCandidateParticles(RecoDecay::m(particle.pVector(), particle.e()),
                            ptGen,
                            particle.eta(),
                            particle.phi(),
                            yGen,
                            particle.flagMcMatchGen(),
                            particle.originMcGen(),
                            particle.pdgCode(),
                            ptGenBhad,
                            nContribMax,
                            recoCollsPerMcColl.size(),
                            recoCollPassedTvx,
                            recoCollPassedSel8,
                            recoCollPassedSel8Zvtx,
                            bc.selection_bit(aod::evsel::kIsTriggerTVX),
                            bc.selection_bit(aod::evsel::kNoTimeFrameBorder),
                            bc.selection_bit(aod::evsel::kNoITSROFrameBorder));
    }
  }

  ////////////////////////////////////
  //                                //
  //       Process functions        //
  //                                //
  ////////////////////////////////////

  //*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*//
  //*~~~~~~~Data with DCAFitter~~~~~~~~*//
  //*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*//

  void processDataFull(MyEventTable const& collisions,
                       MyTrackTable const& tracks,
                       MyTrackTableLf const& lfTracks,
                       MyCandTableDca const& candidates)
  {
    // Filling event properties
    rowEv.reserve(collisions.size());
    for (const auto& collision : collisions) {
      fillEvent<false>(collision);
    }

    // Filling candidate properties
    rowCandidateFull.reserve(candidates.size());
for (const auto& candidate : candidates) {
      fillCandidate<DCAFITTER, FULL, false, MyEventTable>(candidate, tracks, lfTracks, -7, RecoDecay::OriginType::None);
    }
  }

  void processDataLite(MyEventTable const& collisions,
                       MyTrackTable const& tracks,
                       MyTrackTableLf const& lfTracks,
                       MyCandTableDca const& candidates)
  {
    // Filling event properties
    rowEv.reserve(collisions.size());
    for (const auto& collision : collisions) {
      fillEvent<false>(collision);
    }

    // Filling candidate properties
    rowCandidateLite.reserve(candidates.size());
    for (const auto& candidate : candidates) {
      fillCandidate<DCAFITTER, LITE, false, MyEventTable>(candidate, tracks, lfTracks, -7, RecoDecay::OriginType::None);
    }
  }

  void processDataLiteWithFT0M(MyEventTableWithFT0M const& collisions,
                               MyTrackTable const& tracks,
                               MyTrackTableLf const& lfTracks,
                               MyCandTableDca const& candidates)
  {
    // Filling event properties
    rowEv.reserve(collisions.size());
    for (const auto& collision : collisions) {
      fillEvent<true>(collision);
    }

    // Filling candidate properties
    rowCandidateLite.reserve(candidates.size());
    for (const auto& candidate : candidates) {
      fillCandidate<DCAFITTER, LITE, true, MyEventTableWithFT0M>(candidate, tracks, lfTracks, -7, RecoDecay::OriginType::None);
    }
  }

  void processDataLiteWithFT0C(MyEventTableWithFT0C const& collisions,
                               MyTrackTable const& tracks,
                               MyTrackTableLf const& lfTracks,
                               MyCandTableDca const& candidates)
  {
    // Filling event properties
    rowEv.reserve(collisions.size());
    for (const auto& collision : collisions) {
      fillEvent<true>(collision);
    }

    // Filling candidate properties
    rowCandidateLite.reserve(candidates.size());
    for (const auto& candidate : candidates) {
      fillCandidate<DCAFITTER, LITE, true, MyEventTableWithFT0C>(candidate, tracks, lfTracks, -7, RecoDecay::OriginType::None);
    }
  }

  void processDataLiteWithNTracksPV(MyEventTableWithNTracksPV const& collisions,
                                    MyTrackTable const& tracks,
                                    MyTrackTableLf const& lfTracks,
                                    MyCandTableDca const& candidates)
  {
    // Filling event properties
    rowEv.reserve(collisions.size());
    for (const auto& collision : collisions) {
      fillEvent<true>(collision);
    }

    // Filling candidate properties
    rowCandidateLite.reserve(candidates.size());
    for (const auto& candidate : candidates) {
      fillCandidate<DCAFITTER, LITE, true, MyEventTableWithNTracksPV>(candidate, tracks, lfTracks, -7, RecoDecay::OriginType::None);
    }
  }

  PROCESS_SWITCH(HfTreeCreatorToXiPiQa, processDataFull, "Process data with full information w/o centrality", false);
  PROCESS_SWITCH(HfTreeCreatorToXiPiQa, processDataLite, "Process data and produce lite table version", true);
  PROCESS_SWITCH(HfTreeCreatorToXiPiQa, processDataLiteWithFT0M, "Process data and produce lite table version with FT0M", false);
  PROCESS_SWITCH(HfTreeCreatorToXiPiQa, processDataLiteWithFT0C, "Process data and produce lite table version with FT0C", false);
  PROCESS_SWITCH(HfTreeCreatorToXiPiQa, processDataLiteWithNTracksPV, "Process data and produce lite table version with NTracksPV", false);

  //*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*//
  //*~~~~~~~Data with KFParticle~~~~~~~~*//
  //*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*//
  void processKfData(MyEventTable const& collisions,
                     MyTrackTable const& tracks,
                     MyTrackTableLf const& lfTracks,
                     MyCandTableKf const& candidates)
  {
    // Filling event properties
    rowEv.reserve(collisions.size());
    for (const auto& collision : collisions) {
      fillEvent<false>(collision);
    }

    // Filling candidate properties
    rowKfCandidate.reserve(candidates.size());
    for (const auto& candidate : candidates) {
      fillCandidate<KFPARTICLE, FULL, false, MyEventTable>(candidate, tracks, lfTracks, -7, RecoDecay::OriginType::None);
    }
  }

  void processKfDataWithFT0M(MyEventTableWithFT0M const& collisions,
                             MyTrackTable const& tracks,
                             MyTrackTableLf const& lfTracks,
                             MyCandTableKf const& candidates)
  {
    // Filling event properties
    rowEv.reserve(collisions.size());
    for (const auto& collision : collisions) {
      fillEvent<true>(collision);
    }

    // Filling candidate properties
    rowKfCandidate.reserve(candidates.size());
    for (const auto& candidate : candidates) {
      fillCandidate<KFPARTICLE, FULL, true, MyEventTableWithFT0M>(candidate, tracks, lfTracks, -7, RecoDecay::OriginType::None);
    }
  }

  void processKfDataWithFT0C(MyEventTableWithFT0C const& collisions,
                             MyTrackTable const& tracks,
                             MyTrackTableLf const& lfTracks,
                             MyCandTableKf const& candidates)
  {
    // Filling event properties
    rowEv.reserve(collisions.size());
    for (const auto& collision : collisions) {
      fillEvent<true>(collision);
    }

    // Filling candidate properties
    rowKfCandidate.reserve(candidates.size());
    for (const auto& candidate : candidates) {
      fillCandidate<KFPARTICLE, FULL, true, MyEventTableWithFT0C>(candidate, tracks, lfTracks, -7, RecoDecay::OriginType::None);
    }
  }

  void processKfDataWithNTracksPV(MyEventTableWithNTracksPV const& collisions,
                                  MyTrackTable const& tracks,
                                  MyTrackTableLf const& lfTracks,
                                  MyCandTableKf const& candidates)
  {
    // Filling event properties
    rowEv.reserve(collisions.size());
    for (const auto& collision : collisions) {
      fillEvent<true>(collision);
    }

    // Filling candidate properties
    rowKfCandidate.reserve(candidates.size());
    for (const auto& candidate : candidates) {
      fillCandidate<KFPARTICLE, FULL, true, MyEventTableWithNTracksPV>(candidate, tracks, lfTracks, -7, RecoDecay::OriginType::None);
    }
  }

  PROCESS_SWITCH(HfTreeCreatorToXiPiQa, processKfData, "Process KF data, no cent", false);
  PROCESS_SWITCH(HfTreeCreatorToXiPiQa, processKfDataWithFT0M, "Process KF data, with FT0M", false);
  PROCESS_SWITCH(HfTreeCreatorToXiPiQa, processKfDataWithFT0C, "Process KF data, with FT0C", false);
  PROCESS_SWITCH(HfTreeCreatorToXiPiQa, processKfDataWithNTracksPV, "Process KF data, with NTracksPV", false);

  //*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*//
  //*~~~~~~~MC with DCAFitter~~~~~~~~*//
  //*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*//

  void processMcFullXic0(MyEventTableWithMcLabels const& collsWithMcLable,
                         aod::McCollisions const&,
                         BcInfo const& bcInfo,
                         MyTrackTable const& tracks,
                         MyTrackTableLf const& lfTracks,
                         MyCandTableXic0McDca const& candidates,
                         MatchedGenXiPi const& mcParticles)
  {
    // Filling event properties
    rowEv.reserve(collsWithMcLable.size());
    for (const auto& collision : collsWithMcLable) {
      fillEvent<false>(collision);
    }

    // Filling candidate properties
    rowCandidateFull.reserve(candidates.size());
    for (const auto& candidate : candidates) {
      fillCandidate<DCAFITTER, FULL, false, MyEventTableWithMcLabels>(candidate, tracks, lfTracks, candidate.flagMcMatchRec(), candidate.originMcRec());
    }

    // Filling particle properties if requested
    if (fillGenTable) {
      rowCandidateParticles.reserve(mcParticles.size());
      fillParticle<aod::McCollisions>(mcParticles, collsWithMcLable, bcInfo);
    }
  }

  void processMcFullOmegac0(MyEventTableWithMcLabels const& collsWithMcLable,
                            aod::McCollisions const&,
                            BcInfo const& bcInfo,
                            MyTrackTable const& tracks,
                            MyTrackTableLf const& lfTracks,
                            MyCandTableOmegac0McDca const& candidates,
                            MatchedGenXiPi const& mcParticles)
  {
    // Filling event properties
    rowEv.reserve(collsWithMcLable.size());
    for (const auto& collision : collsWithMcLable) {
      fillEvent<false>(collision);
    }

    // Filling candidate properties
    rowCandidateFull.reserve(candidates.size());
    for (const auto& candidate : candidates) {
      fillCandidate<DCAFITTER, FULL, false, MyEventTableWithMcLabels>(candidate, tracks, lfTracks, candidate.flagMcMatchRec(), candidate.originMcRec());
    }

    // Filling particle properties if requested
    if (fillGenTable) {
      rowCandidateParticles.reserve(mcParticles.size());
      fillParticle<aod::McCollisions>(mcParticles, collsWithMcLable, bcInfo);
    }
  }

  void processMcLiteXic0(MyEventTableWithMcLabels const& collsWithMcLable,
                         aod::McCollisions const&,
                         BcInfo const& bcInfo,
                         MyTrackTable const& tracks,
                         MyTrackTableLf const& lfTracks,
                         MyCandTableXic0McDca const& candidates,
                         MatchedGenXiPi const& mcParticles)
  {
    // Filling event properties
    rowEv.reserve(collsWithMcLable.size());
    for (const auto& collision : collsWithMcLable) {
      fillEvent<false>(collision);
    }

    // Filling candidate properties
    rowCandidateLite.reserve(candidates.size());
    for (const auto& candidate : candidates) {
      fillCandidate<DCAFITTER, LITE, false, MyEventTableWithMcLabels>(candidate, tracks, lfTracks, candidate.flagMcMatchRec(), candidate.originMcRec());
    }

    // Filling particle properties if requested
    if (fillGenTable) {
      rowCandidateParticles.reserve(mcParticles.size());
      fillParticle<aod::McCollisions>(mcParticles, collsWithMcLable, bcInfo);
    }
  }

  void processMcLiteXic0WithFT0C(MyEventTableWithMcLabelsFT0C const& collsWithMcLable,
                                 McCollisionsCentFT0Cs const&,
                                 BcInfo const& bcInfo,
                                 MyTrackTable const& tracks,
                                 MyTrackTableLf const& lfTracks,
                                 MyCandTableXic0McDca const& candidates,
                                 MatchedGenXiPi const& mcParticles)
  {
    // Filling event properties
    rowEv.reserve(collsWithMcLable.size());
    for (const auto& collision : collsWithMcLable) {
      fillEvent<true>(collision);
    }

    // Filling candidate properties
    rowCandidateLite.reserve(candidates.size());
    for (const auto& candidate : candidates) {
      fillCandidate<DCAFITTER, LITE, true, MyEventTableWithMcLabelsFT0C>(candidate, tracks, lfTracks, candidate.flagMcMatchRec(), candidate.originMcRec());
    }

    // Filling particle properties if requested
    if (fillGenTable) {
      rowCandidateParticles.reserve(mcParticles.size());
      fillParticle<McCollisionsCentFT0Cs>(mcParticles, collsWithMcLable, bcInfo);
    }
  }

  void processMcLiteXic0WithFT0M(MyEventTableWithMcLabelsFT0M const& collsWithMcLable,
                                 McCollisionsCentFT0Ms const&,
                                 BcInfo const& bcInfo,
                                 MyTrackTable const& tracks,
                                 MyTrackTableLf const& lfTracks,
                                 MyCandTableXic0McDca const& candidates,
                                 MatchedGenXiPi const& mcParticles)
  {
    // Filling event properties
    rowEv.reserve(collsWithMcLable.size());
    for (const auto& collision : collsWithMcLable) {
      fillEvent<true>(collision);
    }

    // Filling candidate properties
    rowCandidateLite.reserve(candidates.size());
    for (const auto& candidate : candidates) {
      fillCandidate<DCAFITTER, LITE, true, MyEventTableWithMcLabelsFT0M>(candidate, tracks, lfTracks, candidate.flagMcMatchRec(), candidate.originMcRec());
    }

    // Filling particle properties if requested
    if (fillGenTable) {
      rowCandidateParticles.reserve(mcParticles.size());
      fillParticle<McCollisionsCentFT0Ms>(mcParticles, collsWithMcLable, bcInfo);
    }
  }

  void processMcLiteXic0WithNTracksPV(MyEventTableWithMcLabelsNTracksPV const& collsWithMcLable,
                                      aod::McCollisions const&,
                                      BcInfo const& bcInfo,
                                      MyTrackTable const& tracks,
                                      MyTrackTableLf const& lfTracks,
                                      MyCandTableXic0McDca const& candidates,
                                      MatchedGenXiPi const& mcParticles)
  {
    // Filling event properties
    rowEv.reserve(collsWithMcLable.size());
    for (const auto& collision : collsWithMcLable) {
      fillEvent<true>(collision);
    }

    // Filling candidate properties
    rowCandidateLite.reserve(candidates.size());
    for (const auto& candidate : candidates) {
      fillCandidate<DCAFITTER, LITE, true, MyEventTableWithMcLabelsNTracksPV>(candidate, tracks, lfTracks, candidate.flagMcMatchRec(), candidate.originMcRec());
    }

    // Filling particle properties if requested
    if (fillGenTable) {
      rowCandidateParticles.reserve(mcParticles.size());
      fillParticle<aod::McCollisions>(mcParticles, collsWithMcLable, bcInfo);
    }
  }

  void processMcLiteOmegac0(MyEventTableWithMcLabels const& collsWithMcLable,
                            aod::McCollisions const&,
                            BcInfo const& bcInfo,
                            MyTrackTable const& tracks,
                            MyTrackTableLf const& lfTracks,
                            MyCandTableOmegac0McDca const& candidates,
                            MatchedGenXiPi const& mcParticles)
  {
    // Filling event properties
    rowEv.reserve(collsWithMcLable.size());
    for (const auto& collision : collsWithMcLable) {
      fillEvent<false>(collision);
    }

    // Filling candidate properties
    rowCandidateLite.reserve(candidates.size());
    for (const auto& candidate : candidates) {
      fillCandidate<DCAFITTER, LITE, false, MyEventTableWithMcLabels>(candidate, tracks, lfTracks, candidate.flagMcMatchRec(), candidate.originMcRec());
    }

    // Filling particle properties if requested
    if (fillGenTable) {
      rowCandidateParticles.reserve(mcParticles.size());
      fillParticle<aod::McCollisions>(mcParticles, collsWithMcLable, bcInfo);
    }
  }

  PROCESS_SWITCH(HfTreeCreatorToXiPiQa, processMcFullXic0, "Process MC with full information for xic0 w/o centrality", false);
  PROCESS_SWITCH(HfTreeCreatorToXiPiQa, processMcFullOmegac0, "Process MC with full information for omegac0", false);
  PROCESS_SWITCH(HfTreeCreatorToXiPiQa, processMcLiteXic0, "Process MC and produce lite table version for xic0", false);
  PROCESS_SWITCH(HfTreeCreatorToXiPiQa, processMcLiteXic0WithFT0C, "Process MC and produce lite table version for Xic0 with FT0C", false);
  PROCESS_SWITCH(HfTreeCreatorToXiPiQa, processMcLiteXic0WithFT0M, "Process MC and produce lite table version for Xic0 with FT0M", false);
  PROCESS_SWITCH(HfTreeCreatorToXiPiQa, processMcLiteXic0WithNTracksPV, "Process MC and produce lite table version for Xic0 with NTracksPV", false);
  PROCESS_SWITCH(HfTreeCreatorToXiPiQa, processMcLiteOmegac0, "Process MC and produce lite table version for omegac0", false);

  //*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*//
  //*~~~~~~~MC with KFParticle~~~~~~~~*//
  //*~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*//
  void processKfMcXic0(MyEventTableWithMcLabels const& collsWithMcLable,
                       aod::McCollisions const&,
                       BcInfo const& bcInfo,
                       MyTrackTable const& tracks,
                       MyTrackTableLf const& lfTracks,
                       MyCandTableXic0McKf const& candidates,
                       MatchedGenXiPi const& mcParticles)
  {
    // Filling event properties
    rowEv.reserve(collsWithMcLable.size());
    for (const auto& collision : collsWithMcLable) {
      fillEvent<false>(collision);
    }

    // Filling candidate properties
    rowKfCandidate.reserve(candidates.size());
    for (const auto& candidate : candidates) {
      fillCandidate<KFPARTICLE, FULL, false, MyEventTableWithMcLabels>(candidate, tracks, lfTracks, candidate.flagMcMatchRec(), candidate.originMcRec());
    }

    // Filling particle properties if requested
    if (fillGenTable) {
      rowCandidateParticles.reserve(mcParticles.size());
      fillParticle<aod::McCollisions>(mcParticles, collsWithMcLable, bcInfo);
    }
  }

  void processKfMcXic0WithFT0C(MyEventTableWithMcLabelsFT0C const& collsWithMcLable,
                               McCollisionsCentFT0Cs const&,
                               BcInfo const& bcInfo,
                               MyTrackTable const& tracks,
                               MyTrackTableLf const& lfTracks,
                               MyCandTableXic0McKf const& candidates,
                               MatchedGenXiPi const& mcParticles)
  {
    // Filling event properties
    rowEv.reserve(collsWithMcLable.size());
    for (const auto& collision : collsWithMcLable) {
      fillEvent<true>(collision);
    }

    // Filling candidate properties
    rowKfCandidate.reserve(candidates.size());
    for (const auto& candidate : candidates) {
      fillCandidate<KFPARTICLE, FULL, true, MyEventTableWithMcLabelsFT0C>(candidate, tracks, lfTracks, candidate.flagMcMatchRec(), candidate.originMcRec());
    }

    // Filling particle properties if requested
    if (fillGenTable) {
      rowCandidateParticles.reserve(mcParticles.size());
      fillParticle<McCollisionsCentFT0Cs>(mcParticles, collsWithMcLable, bcInfo);
    }
  }

  void processKfMcXic0WithFT0M(MyEventTableWithMcLabelsFT0M const& collsWithMcLable,
                               McCollisionsCentFT0Ms const&,
                               BcInfo const& bcInfo,
                               MyTrackTable const& tracks,
                               MyTrackTableLf const& lfTracks,
                               MyCandTableXic0McKf const& candidates,
                               MatchedGenXiPi const& mcParticles)
  {
    // Filling event properties
    rowEv.reserve(collsWithMcLable.size());
    for (const auto& collision : collsWithMcLable) {
      fillEvent<true>(collision);
    }

    // Filling candidate properties
    rowKfCandidate.reserve(candidates.size());
    for (const auto& candidate : candidates) {
      fillCandidate<KFPARTICLE, FULL, true, MyEventTableWithMcLabelsFT0M>(candidate, tracks, lfTracks, candidate.flagMcMatchRec(), candidate.originMcRec());
    }

    // Filling particle properties if requested
    if (fillGenTable) {
      rowCandidateParticles.reserve(mcParticles.size());
      fillParticle<McCollisionsCentFT0Ms>(mcParticles, collsWithMcLable, bcInfo);
    }
  }

  void processKfMcXic0WithNTracksPV(MyEventTableWithMcLabelsNTracksPV const& collsWithMcLable,
                                    aod::McCollisions const&,
                                    BcInfo const& bcInfo,
                                    MyTrackTable const& tracks,
                                    MyTrackTableLf const& lfTracks,
                                    MyCandTableXic0McKf const& candidates,
                                    MatchedGenXiPi const& mcParticles)
  {
    // Filling event properties
    rowEv.reserve(collsWithMcLable.size());
    for (const auto& collision : collsWithMcLable) {
      fillEvent<true>(collision);
    }

    // Filling candidate table
    rowKfCandidate.reserve(candidates.size());
    for (const auto& candidate : candidates) {
      fillCandidate<KFPARTICLE, FULL, true, MyEventTableWithMcLabelsNTracksPV>(candidate, tracks, lfTracks, candidate.flagMcMatchRec(), candidate.originMcRec());
    }

    // Filling particle properties if requested
    if (fillGenTable) {
      rowCandidateParticles.reserve(mcParticles.size());
      fillParticle<aod::McCollisions>(mcParticles, collsWithMcLable, bcInfo);
    }
  }

  PROCESS_SWITCH(HfTreeCreatorToXiPiQa, processKfMcXic0, "Process MC with information for xic0", false);
  PROCESS_SWITCH(HfTreeCreatorToXiPiQa, processKfMcXic0WithFT0C, "Process MC with information for xic0 at FT0C", false);
  PROCESS_SWITCH(HfTreeCreatorToXiPiQa, processKfMcXic0WithFT0M, "Process MC with information for xic0 at FT0M", false);
  PROCESS_SWITCH(HfTreeCreatorToXiPiQa, processKfMcXic0WithNTracksPV, "Process MC with information for xic0 at Ntrack", false);
}; // end of struct

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<HfTreeCreatorToXiPiQa>(cfgc)};
}
