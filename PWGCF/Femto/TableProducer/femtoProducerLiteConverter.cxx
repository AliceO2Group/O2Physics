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

/// \file femtoProducerLiteConverter.cxx
/// \brief Task that converts FLite* tables (binned kinematics) back to their full-precision counterparts
/// \author Anton Riedel, TU München, anton.riedel@cern.ch

#include "PWGCF/Femto/DataModel/FemtoTables.h"

#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/InitContext.h>
#include <Framework/runDataProcessing.h>

using namespace o2::analysis::femto;

struct FemtoProducerLiteConverter {
  o2::framework::Produces<o2::aod::FCols> producedCols;
  o2::framework::Produces<o2::aod::FColShapes> producedColShapes;
  o2::framework::Produces<o2::aod::FTracks> producedTracks;
  o2::framework::Produces<o2::aod::FLambdas> producedLambdas;
  o2::framework::Produces<o2::aod::FK0shorts> producedK0shorts;
  o2::framework::Produces<o2::aod::FXis> producedXis;
  o2::framework::Produces<o2::aod::FOmegas> producedOmegas;
  o2::framework::Produces<o2::aod::FSigmas> producedSigmas;
  o2::framework::Produces<o2::aod::FSigmaPlus> producedSigmaPlus;
  o2::framework::Produces<o2::aod::FSigmaPlusPcm> producedSigmaPlusPcm;
  o2::framework::Produces<o2::aod::FPhotons> producedPhotons;
  o2::framework::Produces<o2::aod::FDaughters> producedDaughters;
  o2::framework::Produces<o2::aod::FLambdaDecays> producedLambdaDecays;
  o2::framework::Produces<o2::aod::FK0shortDecays> producedK0shortDecays;
  o2::framework::Produces<o2::aod::FXiDecays> producedXiDecays;
  o2::framework::Produces<o2::aod::FOmegaDecays> producedOmegaDecays;
  o2::framework::Produces<o2::aod::FSigmaDecays> producedSigmaDecays;
  o2::framework::Produces<o2::aod::FSigmaPlusDecays> producedSigmaPlusDecays;
  o2::framework::Produces<o2::aod::FSigmaPlusPcmDecays> producedSigmaPlusPcmDecays;

  void init(o2::framework::InitContext&)
  {
    if (!doprocessLiteCols) {
      LOG(fatal) << "At least processLiteCols needs to be enabled, otherwise the collision index points no where!";
    }
  }

  void processLiteCols(o2::aod::FLiteCols::iterator const& liteCol)
  {
    producedCols(liteCol.posZ(),
                 liteCol.mult(),
                 liteCol.cent(),
                 liteCol.magField());
  }
  PROCESS_SWITCH(FemtoProducerLiteConverter, processLiteCols, "Convert FLiteCols to FCols", true);

  void processLiteColShapes(o2::aod::FLiteColShapes::iterator const& liteColShape)
  {
    producedColShapes(liteColShape.qvec(),
                      liteColShape.eventPlaneAngle());
  }
  PROCESS_SWITCH(FemtoProducerLiteConverter, processLiteColShapes, "Convert FLiteColShapes to FColShapes", false);

  void processLiteTracks(o2::aod::FLiteTracks::iterator const& liteTrack)
  {
    producedTracks(liteTrack.fLiteColId(),
                   liteTrack.signedPt(),
                   liteTrack.eta(),
                   liteTrack.phi());
  }
  PROCESS_SWITCH(FemtoProducerLiteConverter, processLiteTracks, "Convert FLiteTracks to FTracks", true);

  void processLiteLambdas(o2::aod::FLiteLambdas::iterator const& liteLambda)
  {
    producedLambdas(liteLambda.fLiteColId(),
                    liteLambda.signedPt(),
                    liteLambda.eta(),
                    liteLambda.phi(),
                    liteLambda.lambdaMass());
  }
  PROCESS_SWITCH(FemtoProducerLiteConverter, processLiteLambdas, "Convert FLiteLambdas to FLambdas", false);

  void processLiteK0shorts(o2::aod::FLiteK0shorts::iterator const& liteK0short)
  {
    producedK0shorts(liteK0short.fLiteColId(),
                     liteK0short.pt(),
                     liteK0short.eta(),
                     liteK0short.phi(),
                     liteK0short.k0shortMass());
  }
  PROCESS_SWITCH(FemtoProducerLiteConverter, processLiteK0shorts, "Convert FLiteK0shorts to FK0shorts", false);

  void processLiteXis(o2::aod::FLiteXis::iterator const& liteXi)
  {
    producedXis(liteXi.fLiteColId(),
                liteXi.signedPt(),
                liteXi.eta(),
                liteXi.phi(),
                liteXi.xiMass());
  }
  PROCESS_SWITCH(FemtoProducerLiteConverter, processLiteXis, "Convert FLiteXis to FXis", false);

  void processLiteOmegas(o2::aod::FLiteOmegas::iterator const& liteOmega)
  {
    producedOmegas(liteOmega.fLiteColId(),
                   liteOmega.signedPt(),
                   liteOmega.eta(),
                   liteOmega.phi(),
                   liteOmega.omegaMass());
  }
  PROCESS_SWITCH(FemtoProducerLiteConverter, processLiteOmegas, "Convert FLiteOmegas to FOmegas", false);

  void processLiteSigmas(o2::aod::FLiteSigmas::iterator const& liteSigma)
  {
    producedSigmas(liteSigma.fLiteColId(),
                   liteSigma.signedPt(),
                   liteSigma.eta(),
                   liteSigma.phi(),
                   liteSigma.sigmaMass());
  }
  PROCESS_SWITCH(FemtoProducerLiteConverter, processLiteSigmas, "Convert FLiteSigmas to FSigmas", false);

  void processLiteSigmaPlus(o2::aod::FLiteSigmaPlus::iterator const& liteSigmaPlus)
  {
    producedSigmaPlus(liteSigmaPlus.fLiteColId(),
                      liteSigmaPlus.signedPt(),
                      liteSigmaPlus.eta(),
                      liteSigmaPlus.phi(),
                      liteSigmaPlus.sigmaMass());
  }
  PROCESS_SWITCH(FemtoProducerLiteConverter, processLiteSigmaPlus, "Convert FLiteSigmaPlus to FSigmaPlus", false);

  void processLiteSigmaPlusPcm(o2::aod::FLiteSigmaPlusPcm::iterator const& liteSigmaPlusPcm)
  {
    producedSigmaPlusPcm(liteSigmaPlusPcm.fLiteColId(),
                         liteSigmaPlusPcm.signedPt(),
                         liteSigmaPlusPcm.eta(),
                         liteSigmaPlusPcm.phi(),
                         liteSigmaPlusPcm.sigmaMass());
  }
  PROCESS_SWITCH(FemtoProducerLiteConverter, processLiteSigmaPlusPcm, "Convert FLiteSigmaPlusPcm to FSigmaPlusPcm", false);

  void processLitePhotons(o2::aod::FLitePhotons::iterator const& litePhoton)
  {
    producedPhotons(litePhoton.fLiteColId(),
                    litePhoton.pt(),
                    litePhoton.eta(),
                    litePhoton.phi());
  }
  PROCESS_SWITCH(FemtoProducerLiteConverter, processLitePhotons, "Convert FLitePhotons to FPhotons", false);

  // daughters and decay tables: FLiteDaughters maps 1:1 to FDaughters (and FLiteTracks to FTracks), so all indices are kept
  void processLiteDaughters(o2::aod::FLiteDaughters::iterator const& liteDaughter)
  {
    producedDaughters(liteDaughter.trackId());
  }
  PROCESS_SWITCH(FemtoProducerLiteConverter, processLiteDaughters, "Convert FLiteDaughters to FDaughters", false);

  void processLiteLambdaDecays(o2::aod::FLiteLambdaDecays::iterator const& liteDecay)
  {
    producedLambdaDecays(liteDecay.thetaStar(), liteDecay.psiStar(), liteDecay.vtxX(), liteDecay.vtxY(), liteDecay.vtxZ(), liteDecay.posDaughterId(), liteDecay.negDaughterId());
  }
  PROCESS_SWITCH(FemtoProducerLiteConverter, processLiteLambdaDecays, "Convert FLiteLambdaDecays to FLambdaDecays", false);

  void processLiteK0shortDecays(o2::aod::FLiteK0shortDecays::iterator const& liteDecay)
  {
    producedK0shortDecays(liteDecay.thetaStar(), liteDecay.psiStar(), liteDecay.vtxX(), liteDecay.vtxY(), liteDecay.vtxZ(), liteDecay.posDaughterId(), liteDecay.negDaughterId());
  }
  PROCESS_SWITCH(FemtoProducerLiteConverter, processLiteK0shortDecays, "Convert FLiteK0shortDecays to FK0shortDecays", false);

  void processLiteXiDecays(o2::aod::FLiteXiDecays::iterator const& liteDecay)
  {
    producedXiDecays(liteDecay.thetaStar(), liteDecay.psiStar(), liteDecay.vtxX(), liteDecay.vtxY(), liteDecay.vtxZ(),
                     liteDecay.v0Mass(), liteDecay.v0ThetaStar(), liteDecay.v0PsiStar(), liteDecay.v0VtxX(), liteDecay.v0VtxY(), liteDecay.v0VtxZ(),
                     liteDecay.bachelorDaughterId(), liteDecay.posDaughterId(), liteDecay.negDaughterId());
  }
  PROCESS_SWITCH(FemtoProducerLiteConverter, processLiteXiDecays, "Convert FLiteXiDecays to FXiDecays", false);

  void processLiteOmegaDecays(o2::aod::FLiteOmegaDecays::iterator const& liteDecay)
  {
    producedOmegaDecays(liteDecay.thetaStar(), liteDecay.psiStar(), liteDecay.vtxX(), liteDecay.vtxY(), liteDecay.vtxZ(),
                        liteDecay.v0Mass(), liteDecay.v0ThetaStar(), liteDecay.v0PsiStar(), liteDecay.v0VtxX(), liteDecay.v0VtxY(), liteDecay.v0VtxZ(),
                        liteDecay.bachelorDaughterId(), liteDecay.posDaughterId(), liteDecay.negDaughterId());
  }
  PROCESS_SWITCH(FemtoProducerLiteConverter, processLiteOmegaDecays, "Convert FLiteOmegaDecays to FOmegaDecays", false);

  void processLiteSigmaDecays(o2::aod::FLiteSigmaDecays::iterator const& liteDecay)
  {
    producedSigmaDecays(liteDecay.thetaStar(), liteDecay.psiStar(), liteDecay.vtxX(), liteDecay.vtxY(), liteDecay.vtxZ(), liteDecay.chaDaughterId());
  }
  PROCESS_SWITCH(FemtoProducerLiteConverter, processLiteSigmaDecays, "Convert FLiteSigmaDecays to FSigmaDecays", false);

  void processLiteSigmaPlusDecays(o2::aod::FLiteSigmaPlusDecays::iterator const& liteDecay)
  {
    producedSigmaPlusDecays(liteDecay.thetaStar(), liteDecay.psiStar(), liteDecay.vtxX(), liteDecay.vtxY(), liteDecay.vtxZ(), liteDecay.chaDaughterId());
  }
  PROCESS_SWITCH(FemtoProducerLiteConverter, processLiteSigmaPlusDecays, "Convert FLiteSigmaPlusDecays to FSigmaPlusDecays", false);

  void processLiteSigmaPlusPcmDecays(o2::aod::FLiteSigmaPlusPcmDecays::iterator const& liteDecay)
  {
    producedSigmaPlusPcmDecays(liteDecay.thetaStar(), liteDecay.psiStar(), liteDecay.decayMass(), liteDecay.vtxX(), liteDecay.vtxY(), liteDecay.vtxZ(), liteDecay.chaDaughterId());
  }
  PROCESS_SWITCH(FemtoProducerLiteConverter, processLiteSigmaPlusPcmDecays, "Convert FLiteSigmaPlusPcmDecays to FSigmaPlusPcmDecays", false);
};

o2::framework::WorkflowSpec defineDataProcessing(o2::framework::ConfigContext const& context)
{
  o2::framework::WorkflowSpec workflow{o2::framework::adaptAnalysisTask<FemtoProducerLiteConverter>(context)};
  return workflow;
}
