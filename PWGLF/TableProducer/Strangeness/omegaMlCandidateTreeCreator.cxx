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

/// \file omegaMlCandidateTreeCreator.cxx
/// \brief Write the Omega candidates of the strangeness derived data to a table, one row per candidate
/// \author Shunsuke Iwasawa, Hiroshima University
///
/// The table is meant for the training and application of a BDT and for femtoscopic studies (Omega-Omega
/// pairs): it holds the momentum vector, the primary vertex and the indices of the daughter tracks.
///
/// Events:     sel8 and |z vertex| < cfgCutVertex
/// Candidates: rapidity, daughter eta and TPC track quality, followed by a loose preselection (Xi rejection,
///             Lambda mass window, DCA between daughters, TPC PID, Omega mass range). Candidates that fail
///             are not written. The result of a tighter, rectangular selection is stored in the column
///             Selected and does not remove any candidate.

#include "PWGLF/DataModel/LFStrangenessPIDTables.h"
#include "PWGLF/DataModel/LFStrangenessTables.h"

#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/runDataProcessing.h>

#include <TH1.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <string>

using namespace o2;
using namespace o2::framework;

namespace o2::aod
{
namespace omegacandtree
{
// event
DECLARE_SOA_COLUMN(PvX, pvX, float);           //! primary vertex x (cm)
DECLARE_SOA_COLUMN(PvY, pvY, float);           //! primary vertex y (cm)
DECLARE_SOA_COLUMN(PvZ, pvZ, float);           //! primary vertex z (cm)
DECLARE_SOA_COLUMN(MultFT0C, multFT0C, float); //! FT0C multiplicity
DECLARE_SOA_COLUMN(CentFT0C, centFT0C, float); //! FT0C centrality (%)
// cascade
DECLARE_SOA_COLUMN(Sign, sign, int8_t);                  //! -1: Omega-, +1: Omega+
DECLARE_SOA_COLUMN(Pt, pt, float);                       //! pT (GeV/c)
DECLARE_SOA_COLUMN(Rapidity, rapidity, float);           //! rapidity with the Omega mass
DECLARE_SOA_COLUMN(Px, px, float);                       //! px (GeV/c)
DECLARE_SOA_COLUMN(Py, py, float);                       //! py (GeV/c)
DECLARE_SOA_COLUMN(Pz, pz, float);                       //! pz (GeV/c)
DECLARE_SOA_COLUMN(MOmega, mOmega, float);               //! mass, Lambda + K hypothesis (GeV/c^2)
DECLARE_SOA_COLUMN(MXi, mXi, float);                     //! mass, Lambda + pi hypothesis (GeV/c^2)
DECLARE_SOA_COLUMN(X, x, float);                         //! decay vertex x (cm)
DECLARE_SOA_COLUMN(Y, y, float);                         //! decay vertex y (cm)
DECLARE_SOA_COLUMN(Z, z, float);                         //! decay vertex z (cm)
DECLARE_SOA_COLUMN(L3D, l3D, float);                     //! decay length from the primary vertex (cm)
DECLARE_SOA_COLUMN(Lxy, lxy, float);                     //! transverse decay length from the primary vertex (cm)
DECLARE_SOA_COLUMN(Ct, ct, float);                       //! decay length * Omega mass / momentum (cm)
DECLARE_SOA_COLUMN(CascRadius, cascRadius, float);       //! transverse radius of the decay vertex (cm)
DECLARE_SOA_COLUMN(DcaCascDau, dcaCascDau, float);       //! DCA between the Lambda and the bachelor (cm)
DECLARE_SOA_COLUMN(CascCosPA, cascCosPA, float);         //! cosine of the pointing angle
DECLARE_SOA_COLUMN(DcaXYCascToPV, dcaXYCascToPV, float); //! DCA to the primary vertex, xy (cm)
DECLARE_SOA_COLUMN(DcaZCascToPV, dcaZCascToPV, float);   //! DCA to the primary vertex, z (cm)
DECLARE_SOA_COLUMN(Alpha, alpha, float);                 //! Armenteros alpha
DECLARE_SOA_COLUMN(QtArm, qtArm, float);                 //! Armenteros qT (GeV/c)
// Lambda of the cascade
DECLARE_SOA_COLUMN(MLambda, mLambda, float);     //! mass (GeV/c^2)
DECLARE_SOA_COLUMN(XLambda, xLambda, float);     //! decay vertex x (cm)
DECLARE_SOA_COLUMN(YLambda, yLambda, float);     //! decay vertex y (cm)
DECLARE_SOA_COLUMN(ZLambda, zLambda, float);     //! decay vertex z (cm)
DECLARE_SOA_COLUMN(DcaV0Dau, dcaV0Dau, float);   //! DCA between the daughters (cm)
DECLARE_SOA_COLUMN(V0CosPA, v0CosPA, float);     //! cosine of the pointing angle to the primary vertex
DECLARE_SOA_COLUMN(DcaV0ToPV, dcaV0ToPV, float); //! DCA to the primary vertex (cm)
DECLARE_SOA_COLUMN(V0Alpha, v0Alpha, float);     //! Armenteros alpha
DECLARE_SOA_COLUMN(V0QtArm, v0QtArm, float);     //! Armenteros qT (GeV/c)
// daughter tracks (positive and negative: from the Lambda, bachelor: kaon)
DECLARE_SOA_COLUMN(PosPt, posPt, float);               //! positive daughter pT (GeV/c)
DECLARE_SOA_COLUMN(NegPt, negPt, float);               //! negative daughter pT (GeV/c)
DECLARE_SOA_COLUMN(BachPt, bachPt, float);             //! bachelor pT (GeV/c)
DECLARE_SOA_COLUMN(DcaPosToPV, dcaPosToPV, float);     //! positive daughter DCA to the primary vertex (cm)
DECLARE_SOA_COLUMN(DcaNegToPV, dcaNegToPV, float);     //! negative daughter DCA to the primary vertex (cm)
DECLARE_SOA_COLUMN(DcaBachToPV, dcaBachToPV, float);   //! bachelor DCA to the primary vertex (cm)
DECLARE_SOA_COLUMN(PosNSigmaPr, posNSigmaPr, float);   //! positive daughter TPC n sigma, proton
DECLARE_SOA_COLUMN(PosNSigmaPi, posNSigmaPi, float);   //! positive daughter TPC n sigma, pion
DECLARE_SOA_COLUMN(NegNSigmaPr, negNSigmaPr, float);   //! negative daughter TPC n sigma, proton
DECLARE_SOA_COLUMN(NegNSigmaPi, negNSigmaPi, float);   //! negative daughter TPC n sigma, pion
DECLARE_SOA_COLUMN(BachNSigmaKa, bachNSigmaKa, float); //! bachelor TPC n sigma, kaon
// Rows of the daughters in DauTrackExtras, to reject pairs of candidates that share a track. They are plain
// integers and not index columns, because DauTrackExtras is not part of the output: compare them only
// between candidates of the same collision.
DECLARE_SOA_COLUMN(PosTrackId, posTrackId, int);   //! positive daughter
DECLARE_SOA_COLUMN(NegTrackId, negTrackId, int);   //! negative daughter
DECLARE_SOA_COLUMN(BachTrackId, bachTrackId, int); //! bachelor
// rectangular selection
DECLARE_SOA_COLUMN(Selected, selected, bool); //! passed the rectangular selection
} // namespace omegacandtree

DECLARE_SOA_TABLE(OmegaCandTable, "AOD", "OMCAND", //! Omega candidates after the loose preselection
                  omegacandtree::PvX, omegacandtree::PvY, omegacandtree::PvZ,
                  omegacandtree::MultFT0C, omegacandtree::CentFT0C,
                  omegacandtree::Sign, omegacandtree::Pt, omegacandtree::Rapidity,
                  omegacandtree::Px, omegacandtree::Py, omegacandtree::Pz,
                  omegacandtree::MOmega, omegacandtree::MXi,
                  omegacandtree::X, omegacandtree::Y, omegacandtree::Z,
                  omegacandtree::L3D, omegacandtree::Lxy, omegacandtree::Ct, omegacandtree::CascRadius,
                  omegacandtree::DcaCascDau, omegacandtree::CascCosPA,
                  omegacandtree::DcaXYCascToPV, omegacandtree::DcaZCascToPV,
                  omegacandtree::Alpha, omegacandtree::QtArm,
                  omegacandtree::MLambda, omegacandtree::XLambda, omegacandtree::YLambda, omegacandtree::ZLambda,
                  omegacandtree::DcaV0Dau, omegacandtree::V0CosPA, omegacandtree::DcaV0ToPV,
                  omegacandtree::V0Alpha, omegacandtree::V0QtArm,
                  omegacandtree::PosPt, omegacandtree::NegPt, omegacandtree::BachPt,
                  omegacandtree::DcaPosToPV, omegacandtree::DcaNegToPV, omegacandtree::DcaBachToPV,
                  omegacandtree::PosNSigmaPr, omegacandtree::PosNSigmaPi,
                  omegacandtree::NegNSigmaPr, omegacandtree::NegNSigmaPi, omegacandtree::BachNSigmaKa,
                  omegacandtree::PosTrackId, omegacandtree::NegTrackId, omegacandtree::BachTrackId,
                  omegacandtree::Selected);
} // namespace o2::aod

struct OmegaMlCandidateTreeCreator {
  Produces<aod::OmegaCandTable> omegaCandTable;
  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject};

  // event selection (in addition to sel8)
  Configurable<float> cfgCutVertex{"cfgCutVertex", 10.f, "Maximum |z vertex| (cm)"};

  // acceptance and TPC track quality of the daughters
  Configurable<float> cfgOmRap{"cfgOmRap", 0.5f, "Maximum |rapidity| of the Omega"};
  Configurable<float> cfgOmDauEtaMax{"cfgOmDauEtaMax", 0.8f, "Daughters: maximum |eta|"};
  Configurable<int> cfgOmDauMinTPCClusters{"cfgOmDauMinTPCClusters", 70, "Daughters: minimum number of TPC clusters"};
  Configurable<float> cfgOmDauMaxTPCChi2{"cfgOmDauMaxTPCChi2", 2.5f, "Daughters: maximum TPC chi2 per cluster"};
  Configurable<int> cfgOmDauMinCrossedRows{"cfgOmDauMinCrossedRows", 70, "Daughters: minimum number of TPC crossed rows"};
  Configurable<float> cfgOmDauMinCrossedRowsOverFindable{"cfgOmDauMinCrossedRowsOverFindable", 0.8f, "Daughters: minimum TPC crossed rows over findable clusters"};

  // loose preselection: candidates that fail are not written
  Configurable<float> cfgXiRejWindow{"cfgXiRejWindow", 0.005f, "Preselection: minimum distance to the Xi mass (GeV/c^2)"};
  Configurable<float> cfgOmV0MassWindow{"cfgOmV0MassWindow", 0.006f, "Preselection: maximum distance to the Lambda mass (GeV/c^2)"};
  Configurable<float> cfgPreCascDauDCAMax{"cfgPreCascDauDCAMax", 1.5f, "Preselection: maximum DCA between the cascade daughters (cm)"};
  Configurable<float> cfgPreV0DauDCAMax{"cfgPreV0DauDCAMax", 1.5f, "Preselection: maximum DCA between the Lambda daughters (cm)"};
  Configurable<float> cfgPreDauTPCNSigmaMax{"cfgPreDauTPCNSigmaMax", 5.f, "Preselection: maximum |TPC n sigma| of the daughters"};
  Configurable<float> cfgPreOmMassMin{"cfgPreOmMassMin", 1.63f, "Preselection: minimum Omega mass (GeV/c^2)"};
  Configurable<float> cfgPreOmMassMax{"cfgPreOmMassMax", 1.71f, "Preselection: maximum Omega mass (GeV/c^2)"};

  // rectangular selection: only sets the column Selected
  Configurable<float> cfgOmDauDCAMin{"cfgOmDauDCAMin", 0.05f, "Selected: minimum |DCA to PV| of the daughters (cm)"};
  Configurable<float> cfgOmDauDCAMax{"cfgOmDauDCAMax", 5.f, "Selected: maximum |DCA to PV| of the daughters (cm)"};
  Configurable<float> cfgOmDauTPCNSigmaMax{"cfgOmDauTPCNSigmaMax", 3.f, "Selected: maximum |TPC n sigma| of the daughters"};
  Configurable<float> cfgOmProtonPtMax{"cfgOmProtonPtMax", 3.f, "Selected: maximum proton pT (GeV/c)"};
  Configurable<float> cfgOmPionPtMax{"cfgOmPionPtMax", 1.5f, "Selected: maximum pion pT (GeV/c)"};
  Configurable<float> cfgOmKaonPtMax{"cfgOmKaonPtMax", 2.f, "Selected: maximum kaon pT (GeV/c)"};
  Configurable<float> cfgOmV0DauDCAMax{"cfgOmV0DauDCAMax", 1.5f, "Selected: maximum DCA between the Lambda daughters (cm)"};
  Configurable<float> cfgOmV0CosPAMin{"cfgOmV0CosPAMin", 0.97f, "Selected: minimum cosine of the pointing angle of the Lambda"};
  Configurable<float> cfgOmCascDauDCAMax{"cfgOmCascDauDCAMax", 0.4f, "Selected: maximum DCA between the cascade daughters (cm)"};
  Configurable<float> cfgOmCascCosPAMin{"cfgOmCascCosPAMin", 0.9993f, "Selected: minimum cosine of the pointing angle of the cascade"};

  using Events = soa::Join<aod::StraCollisions, aod::StraEvSels, aod::StraCents>;
  using Cascades = soa::Join<aod::CascCollRefs, aod::CascCores, aod::CascExtras>;
  using DauTracks = soa::Join<aod::DauTrackExtras, aod::DauTrackTPCPIDs>;

  // steps of the event and candidate cut flows, in the order in which the cuts are applied
  enum EventStep : int {
    kEventAll = 0,
    kEventSel8,
    kEventVertexZ,
    kNEventSteps
  };
  enum CandidateStep : int {
    kCandRapidity = 0,
    kCandDaughterEta,
    kCandTrackQuality,
    kCandXiRejection,
    kCandLambdaMass,
    kCandDcaDaughters,
    kCandTpcPid,
    kCandOmegaMass, // = rows of the table
    kCandSelected,
    kNCandidateSteps
  };

  void init(InitContext const&)
  {
    const std::array<std::string, kNEventSteps> eventLabels{"all", "sel8", "|z vertex|"};
    const std::array<std::string, kNCandidateSteps> candidateLabels{
      "|rapidity|", "daughter |#eta|", "TPC track quality", "#Xi rejection", "#Lambda mass",
      "DCA daughters", "TPC PID", "#Omega mass (written)", "selected"};

    auto hEvents = histos.add<TH1>("hEventCutFlow", "Events;;Events", kTH1D, {{kNEventSteps, -0.5, kNEventSteps - 0.5}});
    for (int step = 0; step < kNEventSteps; ++step) {
      hEvents->GetXaxis()->SetBinLabel(step + 1, eventLabels[step].c_str());
    }
    auto hCandidates = histos.add<TH1>("hOmegaCutFlow", "Omega candidates;;Candidates", kTH1D, {{kNCandidateSteps, -0.5, kNCandidateSteps - 0.5}});
    for (int step = 0; step < kNCandidateSteps; ++step) {
      hCandidates->GetXaxis()->SetBinLabel(step + 1, candidateLabels[step].c_str());
    }

    // accepted events
    histos.add("hEventPosZ", "Accepted events;#it{z}_{PV} (cm);Events", kTH1D, {{200, -20., 20.}});
    histos.add("hEventCentFT0C", "Accepted events;FT0C centrality (%);Events", kTH1D, {{100, 0., 100.}});
  }

  template <typename TTrack>
  bool isGoodTrack(TTrack const& track)
  {
    return track.tpcNClsFound() >= cfgOmDauMinTPCClusters &&
           track.tpcChi2NCl() <= cfgOmDauMaxTPCChi2 &&
           track.tpcNClsCrossedRows() >= cfgOmDauMinCrossedRows &&
           track.tpcCrossedRowsOverFindableCls() >= cfgOmDauMinCrossedRowsOverFindable;
  }

  bool isDauDcaToPvSelected(float dca)
  {
    return std::abs(dca) >= cfgOmDauDCAMin && std::abs(dca) <= cfgOmDauDCAMax;
  }

  void process(Events::iterator const& collision, Cascades const& cascades, DauTracks const&)
  {
    // ---- event selection ----
    histos.fill(HIST("hEventCutFlow"), kEventAll);
    if (!collision.sel8()) {
      return;
    }
    histos.fill(HIST("hEventCutFlow"), kEventSel8);
    if (std::abs(collision.posZ()) > cfgCutVertex) {
      return;
    }
    histos.fill(HIST("hEventCutFlow"), kEventVertexZ);

    const float pvX = collision.posX();
    const float pvY = collision.posY();
    const float pvZ = collision.posZ();
    histos.fill(HIST("hEventPosZ"), pvZ);
    histos.fill(HIST("hEventCentFT0C"), collision.centFT0C());

    for (const auto& casc : cascades) {
      // ---- acceptance and track quality ----
      if (std::abs(casc.yOmega()) > cfgOmRap) {
        continue;
      }
      histos.fill(HIST("hOmegaCutFlow"), kCandRapidity);

      if (std::abs(casc.positiveeta()) > cfgOmDauEtaMax ||
          std::abs(casc.negativeeta()) > cfgOmDauEtaMax ||
          std::abs(casc.bacheloreta()) > cfgOmDauEtaMax) {
        continue;
      }
      histos.fill(HIST("hOmegaCutFlow"), kCandDaughterEta);

      const auto posTrack = casc.posTrackExtra_as<DauTracks>();
      const auto negTrack = casc.negTrackExtra_as<DauTracks>();
      const auto bachTrack = casc.bachTrackExtra_as<DauTracks>();
      if (!isGoodTrack(posTrack) || !isGoodTrack(negTrack) || !isGoodTrack(bachTrack)) {
        continue;
      }
      histos.fill(HIST("hOmegaCutFlow"), kCandTrackQuality);

      // ---- loose preselection ----
      if (std::abs(casc.mXi() - o2::constants::physics::MassXiMinus) < cfgXiRejWindow) {
        continue;
      }
      histos.fill(HIST("hOmegaCutFlow"), kCandXiRejection);

      if (std::abs(casc.mLambda() - o2::constants::physics::MassLambda) > cfgOmV0MassWindow) {
        continue;
      }
      histos.fill(HIST("hOmegaCutFlow"), kCandLambdaMass);

      if (casc.dcacascdaughters() > cfgPreCascDauDCAMax || casc.dcaV0daughters() > cfgPreV0DauDCAMax) {
        continue;
      }
      histos.fill(HIST("hOmegaCutFlow"), kCandDcaDaughters);

      // Omega-: positive = proton, negative = pion; Omega+: positive = pion, negative = antiproton
      const bool isOmegaMinus = casc.sign() < 0;
      const float nSigmaPr = std::abs(isOmegaMinus ? posTrack.tpcNSigmaPr() : negTrack.tpcNSigmaPr());
      const float nSigmaPi = std::abs(isOmegaMinus ? negTrack.tpcNSigmaPi() : posTrack.tpcNSigmaPi());
      const float nSigmaKa = std::abs(bachTrack.tpcNSigmaKa());
      if (nSigmaPr > cfgPreDauTPCNSigmaMax || nSigmaPi > cfgPreDauTPCNSigmaMax || nSigmaKa > cfgPreDauTPCNSigmaMax) {
        continue;
      }
      histos.fill(HIST("hOmegaCutFlow"), kCandTpcPid);

      if (casc.mOmega() < cfgPreOmMassMin || casc.mOmega() > cfgPreOmMassMax) {
        continue;
      }
      histos.fill(HIST("hOmegaCutFlow"), kCandOmegaMass);

      // ---- rectangular selection (only a flag) ----
      const float cascCosPA = casc.casccosPA(pvX, pvY, pvZ);
      const float v0CosPA = casc.v0cosPA(pvX, pvY, pvZ);
      const float ptPr = isOmegaMinus ? casc.positivept() : casc.negativept();
      const float ptPi = isOmegaMinus ? casc.negativept() : casc.positivept();
      const bool isSelected = isDauDcaToPvSelected(casc.dcapostopv()) &&
                              isDauDcaToPvSelected(casc.dcanegtopv()) &&
                              isDauDcaToPvSelected(casc.dcabachtopv()) &&
                              nSigmaPr <= cfgOmDauTPCNSigmaMax &&
                              nSigmaPi <= cfgOmDauTPCNSigmaMax &&
                              nSigmaKa <= cfgOmDauTPCNSigmaMax &&
                              ptPr <= cfgOmProtonPtMax &&
                              ptPi <= cfgOmPionPtMax &&
                              casc.bachelorpt() <= cfgOmKaonPtMax &&
                              casc.dcaV0daughters() <= cfgOmV0DauDCAMax &&
                              v0CosPA >= cfgOmV0CosPAMin &&
                              casc.dcacascdaughters() <= cfgOmCascDauDCAMax &&
                              cascCosPA >= cfgOmCascCosPAMin;
      if (isSelected) {
        histos.fill(HIST("hOmegaCutFlow"), kCandSelected);
      }

      // ---- output ----
      const float dx = casc.x() - pvX;
      const float dy = casc.y() - pvY;
      const float dz = casc.z() - pvZ;
      const float lxy = std::hypot(dx, dy);
      const float l3D = std::sqrt(dx * dx + dy * dy + dz * dz);
      const float p = std::sqrt(casc.px() * casc.px() + casc.py() * casc.py() + casc.pz() * casc.pz());
      const float ct = p > 0.f ? static_cast<float>(l3D * o2::constants::physics::MassOmegaMinus / p) : -1.f;

      omegaCandTable(
        // event
        pvX, pvY, pvZ, collision.multFT0C(), collision.centFT0C(),
        // cascade
        static_cast<int8_t>(casc.sign()), casc.pt(), casc.yOmega(), casc.px(), casc.py(), casc.pz(),
        casc.mOmega(), casc.mXi(), casc.x(), casc.y(), casc.z(),
        l3D, lxy, ct, casc.cascradius(),
        casc.dcacascdaughters(), cascCosPA, casc.dcaXYCascToPV(), casc.dcaZCascToPV(),
        casc.alpha(), casc.qtarm(),
        // Lambda
        casc.mLambda(), casc.xlambda(), casc.ylambda(), casc.zlambda(),
        casc.dcaV0daughters(), v0CosPA, casc.dcav0topv(pvX, pvY, pvZ), casc.v0Alpha(), casc.v0Qtarm(),
        // daughter tracks
        casc.positivept(), casc.negativept(), casc.bachelorpt(),
        casc.dcapostopv(), casc.dcanegtopv(), casc.dcabachtopv(),
        posTrack.tpcNSigmaPr(), posTrack.tpcNSigmaPi(),
        negTrack.tpcNSigmaPr(), negTrack.tpcNSigmaPi(), bachTrack.tpcNSigmaKa(),
        casc.posTrackExtraId(), casc.negTrackExtraId(), casc.bachTrackExtraId(),
        // rectangular selection
        isSelected);
    }
  }
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<OmegaMlCandidateTreeCreator>(cfgc)};
}
