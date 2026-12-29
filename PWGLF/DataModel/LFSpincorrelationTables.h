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

///
/// \author Sourav Kundu <sourav.kundu@cern.ch>

#ifndef PWGLF_DATAMODEL_LFSPINCORRELATIONTABLES_H_
#define PWGLF_DATAMODEL_LFSPINCORRELATIONTABLES_H_

#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>

#include <cmath>
#include <cstdint>

namespace o2::aod
{
namespace lambdaevent
{
DECLARE_SOA_COLUMN(Cent, cent, float);
DECLARE_SOA_COLUMN(Posz, posz, float);
} // namespace lambdaevent
DECLARE_SOA_TABLE(LambdaEvents, "AOD", "LAMBDAEVENT",
                  o2::soa::Index<>,
                  lambdaevent::Cent,
                  lambdaevent::Posz)
using LambdaEvent = LambdaEvents::iterator;

namespace lambdapair
{
DECLARE_SOA_INDEX_COLUMN(LambdaEvent, lambdaevent);
DECLARE_SOA_COLUMN(V0Status, v0Status, int);                       //! Lambda or Anti-Lambda status
DECLARE_SOA_COLUMN(DoubleStatus, doubleStatus, bool);              //! Double status
DECLARE_SOA_COLUMN(V0Cospa, v0Cospa, float);                       //! V0 Cospa
DECLARE_SOA_COLUMN(V0Radius, v0Radius, float);                     //! V0 Radius
DECLARE_SOA_COLUMN(DcaPositive, dcaPositive, float);               //! DCA Positive
DECLARE_SOA_COLUMN(DcaNegative, dcaNegative, float);               //! DCA Negative
DECLARE_SOA_COLUMN(DcaBetweenDaughter, dcaBetweenDaughter, float); //! DCA between daughters
DECLARE_SOA_COLUMN(LambdaPt, lambdaPt, float);                     //! Lambda Pt
DECLARE_SOA_COLUMN(LambdaEta, lambdaEta, float);                   //! Lambda Eta
DECLARE_SOA_COLUMN(LambdaPhi, lambdaPhi, float);                   //! Lambda Phi
DECLARE_SOA_COLUMN(LambdaMass, lambdaMass, float);                 //! Lambda Mass
DECLARE_SOA_COLUMN(ProtonPt, protonPt, float);                     //! Proton Pt
DECLARE_SOA_COLUMN(ProtonEta, protonEta, float);                   //! Proton Eta
DECLARE_SOA_COLUMN(ProtonPhi, protonPhi, float);                   //! Proton Phi
DECLARE_SOA_COLUMN(ProtonIndex, protonIndex, int);                 //! Proton index
DECLARE_SOA_COLUMN(PionIndex, pionIndex, int);                     //! Pion index
DECLARE_SOA_COLUMN(DcaV0ToPV, dcaV0ToPV, float);                   //! DCA of V0 to primary vertex
DECLARE_SOA_COLUMN(K0sCompetingMass, k0sCompetingMass, float);     //! Invariant mass under the pi+pi- hypothesis
DECLARE_SOA_COLUMN(ProtonTPCNSigma, protonTPCNSigma, float);
DECLARE_SOA_COLUMN(PionTPCNSigma, pionTPCNSigma, float);
DECLARE_SOA_COLUMN(TpcPosNClsCrossedRows, tpcPosNClsCrossedRows, int);
DECLARE_SOA_COLUMN(TpcNegNClsCrossedRows, tpcNegNClsCrossedRows, int);
DECLARE_SOA_COLUMN(Ctau, ctau, float);

} // namespace lambdapair
DECLARE_SOA_TABLE(LambdaPairs, "AOD", "LAMBDAPAIR",
                  o2::soa::Index<>,
                  lambdapair::LambdaEventId,
                  lambdapair::V0Status,
                  lambdapair::DoubleStatus,
                  lambdapair::V0Cospa,
                  lambdapair::V0Radius,
                  lambdapair::DcaPositive,
                  lambdapair::DcaNegative,
                  lambdapair::DcaBetweenDaughter,
                  lambdapair::LambdaPt,
                  lambdapair::LambdaEta,
                  lambdapair::LambdaPhi,
                  lambdapair::LambdaMass,
                  lambdapair::ProtonPt,
                  lambdapair::ProtonEta,
                  lambdapair::ProtonPhi,
                  lambdapair::ProtonIndex,
                  lambdapair::PionIndex,
                  lambdapair::DcaV0ToPV,
                  lambdapair::K0sCompetingMass,
                  lambdapair::ProtonTPCNSigma,
                  lambdapair::PionTPCNSigma,
                  lambdapair::TpcPosNClsCrossedRows,
                  lambdapair::TpcNegNClsCrossedRows,
                  lambdapair::Ctau);

using LambdaPair = LambdaPairs::iterator;

// V0 jets (PWGJE jet-finder-v0-data-charged) containing selected Lambda/AntiLambda candidates.
// One row per jet; the jet is linked to its event (LambdaEvents) and, through an array index
// column, to the rows of LambdaPairs that are constituents of the jet. All jet radii found by the
// jet finder are stored, so the jet selection (R, pT, eta) is done in the analysis task.
namespace lambdajet
{
DECLARE_SOA_INDEX_COLUMN(LambdaEvent, lambdaEvent);                                      //! Event to which the jet belongs
DECLARE_SOA_COLUMN(JetPt, jetPt, float);                                                 //! Jet pT
DECLARE_SOA_COLUMN(JetEta, jetEta, float);                                               //! Jet eta
DECLARE_SOA_COLUMN(JetPhi, jetPhi, float);                                               //! Jet phi
DECLARE_SOA_COLUMN(JetR, jetR, int);                                                     //! Jet resolution parameter x 100 (PWGJE convention)
DECLARE_SOA_COLUMN(JetArea, jetArea, float);                                             //! Jet area
DECLARE_SOA_COLUMN(JetRho, jetRho, float);                                               //! Underlying-event pT density rho of the event (PWGJE BkgChargedRhos)
DECLARE_SOA_COLUMN(JetNTracks, jetNTracks, int);                                         //! Number of charged-track constituents
DECLARE_SOA_COLUMN(JetNV0s, jetNV0s, int);                                               //! Number of V0 constituents (all V0 candidates clustered in the jet)
DECLARE_SOA_ARRAY_INDEX_COLUMN_FULL(LambdaPairs, lambdaPairs, int32_t, LambdaPairs, ""); //! Rows of LambdaPairs (selected Lambda/AntiLambda) that are constituents of the jet
DECLARE_SOA_DYNAMIC_COLUMN(JetPtSub, jetPtSub,                                           //! Background-subtracted jet pT = pT - rho * area
                           [](float pt, float rho, float area) -> float { return pt - rho * area; });
} // namespace lambdajet
DECLARE_SOA_TABLE(LambdaJets, "AOD", "LAMBDAJET",
                  o2::soa::Index<>,
                  lambdajet::LambdaEventId,
                  lambdajet::JetPt,
                  lambdajet::JetEta,
                  lambdajet::JetPhi,
                  lambdajet::JetR,
                  lambdajet::JetArea,
                  lambdajet::JetRho,
                  lambdajet::JetNTracks,
                  lambdajet::JetNV0s,
                  lambdajet::LambdaPairsIds,
                  lambdajet::JetPtSub<lambdajet::JetPt, lambdajet::JetRho, lambdajet::JetArea>);

using LambdaJet = LambdaJets::iterator;

namespace lambdaeventmc
{
DECLARE_SOA_COLUMN(Centmc, centmc, float);
DECLARE_SOA_COLUMN(Poszmc, poszmc, float);
} // namespace lambdaeventmc
DECLARE_SOA_TABLE(LambdaEventmcs, "AOD", "LAMBDAEVENTMC",
                  o2::soa::Index<>,
                  lambdaeventmc::Centmc,
                  lambdaeventmc::Poszmc)
using LambdaEventmc = LambdaEventmcs::iterator;

namespace lambdapairmc
{
DECLARE_SOA_INDEX_COLUMN(LambdaEventmc, lambdaeventmc);
DECLARE_SOA_COLUMN(V0Statusmc, v0Statusmc, int);                       //! Lambda or Anti-Lambda status in montecarlo
DECLARE_SOA_COLUMN(DoubleStatusmc, doubleStatusmc, bool);              //! Double status in montecarlo
DECLARE_SOA_COLUMN(V0Cospamc, v0Cospamc, float);                       //! V0 Cospa in montecarlo
DECLARE_SOA_COLUMN(V0Radiusmc, v0Radiusmc, float);                     //! V0 Radius in montecarlo
DECLARE_SOA_COLUMN(DcaPositivemc, dcaPositivemc, float);               //! DCA Positive in montecarlo
DECLARE_SOA_COLUMN(DcaNegativemc, dcaNegativemc, float);               //! DCA Negative in montecarlo
DECLARE_SOA_COLUMN(DcaBetweenDaughtermc, dcaBetweenDaughtermc, float); //! DCA between daughters in montecarlo
DECLARE_SOA_COLUMN(LambdaPtmc, lambdaPtmc, float);                     //! Lambda Pt in montecarlo
DECLARE_SOA_COLUMN(LambdaEtamc, lambdaEtamc, float);                   //! Lambda Eta in montecarlo
DECLARE_SOA_COLUMN(LambdaPhimc, lambdaPhimc, float);                   //! Lambda Phi in montecarlo
DECLARE_SOA_COLUMN(LambdaMassmc, lambdaMassmc, float);                 //! Lambda Mass in montecarlo
DECLARE_SOA_COLUMN(ProtonPtmc, protonPtmc, float);                     //! Proton Pt in montecarlo
DECLARE_SOA_COLUMN(ProtonEtamc, protonEtamc, float);                   //! Proton Eta in montecarlo
DECLARE_SOA_COLUMN(ProtonPhimc, protonPhimc, float);                   //! Proton Phi in montecarlo
DECLARE_SOA_COLUMN(ProtonIndexmc, protonIndexmc, int);                 //! Proton index in montecarlo
DECLARE_SOA_COLUMN(PionIndexmc, pionIndexmc, int);                     //! Pion index in montecarlo
DECLARE_SOA_COLUMN(DcaV0ToPVmc, dcaV0ToPVmc, float);                   //! DCA of V0 to primary vertex
} // namespace lambdapairmc
DECLARE_SOA_TABLE(LambdaPairmcs, "AOD", "LAMBDAPAIRMC",
                  o2::soa::Index<>,
                  lambdapairmc::LambdaEventmcId,
                  lambdapairmc::V0Statusmc,
                  lambdapairmc::DoubleStatusmc,
                  lambdapairmc::V0Cospamc,
                  lambdapairmc::V0Radiusmc,
                  lambdapairmc::DcaPositivemc,
                  lambdapairmc::DcaNegativemc,
                  lambdapairmc::DcaBetweenDaughtermc,
                  lambdapairmc::LambdaPtmc,
                  lambdapairmc::LambdaEtamc,
                  lambdapairmc::LambdaPhimc,
                  lambdapairmc::LambdaMassmc,
                  lambdapairmc::ProtonPtmc,
                  lambdapairmc::ProtonEtamc,
                  lambdapairmc::ProtonPhimc,
                  lambdapairmc::ProtonIndexmc,
                  lambdapairmc::PionIndexmc,
                  lambdapairmc::DcaV0ToPVmc);

using LambdaPairmc = LambdaPairmcs::iterator;

// Pair-efficiency auxiliaries. Existing data/MC tables are unchanged.
namespace lambdageneff
{
DECLARE_SOA_INDEX_COLUMN(LambdaEventmc, lambdaeventmc);
DECLARE_SOA_COLUMN(TruthMotherId, truthMotherId, int64_t);
DECLARE_SOA_COLUMN(TruthStatus, truthStatus, int);
DECLARE_SOA_COLUMN(TruthPt, truthPt, float);
DECLARE_SOA_COLUMN(TruthEta, truthEta, float);
DECLARE_SOA_COLUMN(TruthPhi, truthPhi, float);
DECLARE_SOA_COLUMN(TruthMass, truthMass, float);
} // namespace lambdageneff
DECLARE_SOA_TABLE(LambdaGenEffs, "AOD", "LAMGENEFF",
                  o2::soa::Index<>, lambdageneff::LambdaEventmcId,
                  lambdageneff::TruthMotherId, lambdageneff::TruthStatus,
                  lambdageneff::TruthPt, lambdageneff::TruthEta,
                  lambdageneff::TruthPhi, lambdageneff::TruthMass);
namespace lambdamatcheff
{
DECLARE_SOA_INDEX_COLUMN(LambdaPairmc, lambdapairmc);
DECLARE_SOA_COLUMN(MatchedMotherId, matchedMotherId, int64_t);
} // namespace lambdamatcheff
DECLARE_SOA_TABLE(LambdaMatchEffs, "AOD", "LAMMATCHEFF",
                  o2::soa::Index<>, lambdamatcheff::LambdaPairmcId,
                  lambdamatcheff::MatchedMotherId);

} // namespace o2::aod

#endif // PWGLF_DATAMODEL_LFSPINCORRELATIONTABLES_H_
