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

/// \file taskUpcCharmHadrons.cxx
/// \brief Analysis task for charm hadrons in ultra-peripheral collisions, producing candidate trees with gap information
/// \note Extended from taskUpcLc. One species (D0, D+, Ds or Lc) is analysed per task instance.
///
/// \author Jaeyoon Cho <jaeyoon.cho@cern.ch>, Inha University
/// \author Minjung Kim <minjung.kim@cern.ch>, CERN
/// \author Ran Tu <ran.tu@cern.ch>, Fudan University

#include "PWGHF/Core/CentralityEstimation.h"
#include "PWGHF/Core/HfHelper.h"
#include "PWGHF/DataModel/AliasTables.h"
#include "PWGHF/DataModel/CandidateReconstructionTables.h"
#include "PWGHF/DataModel/CandidateSelectionTables.h"
#include "PWGHF/DataModel/TrackIndexSkimmingTables.h"
#include "PWGHF/Utils/utilsEvSelHf.h"
#include "PWGHF/Utils/utilsUpcHf.h"
#include "PWGUD/Core/UPCHelpers.h"

#include "Common/CCDB/ctpRateFetcher.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"

#include <CCDB/BasicCCDBManager.h>
#include <CommonDataFormat/TimeStamp.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/runDataProcessing.h>
#include <ReconstructionDataFormats/Vertex.h>

#include <TH1.h>
#include <TH2.h>

#include <Rtypes.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <string>

using namespace o2;
using namespace o2::analysis;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::hf_centrality;
using namespace o2::hf_evsel;
using namespace o2::analysis::hf_upc;

namespace o2::aod
{
namespace hf_upc_charm
{
// candidate
DECLARE_SOA_COLUMN(M, m, float);                                       //! Invariant mass (GeV/c2)
DECLARE_SOA_COLUMN(Pt, pt, float);                                     //! Transverse momentum (GeV/c)
DECLARE_SOA_COLUMN(Y, y, float);                                       //! Rapidity
DECLARE_SOA_COLUMN(MassHypothesis, massHypothesis, int8_t);            //! 0: D0, D+, Ds->KKpi, Lc->pKpi; 1: D0bar, Ds->piKK, Lc->piKp
DECLARE_SOA_COLUMN(BkgScore, bkgScore, float);                         //! ML score for background
DECLARE_SOA_COLUMN(PromptScore, promptScore, float);                   //! ML score for prompt
DECLARE_SOA_COLUMN(NonPromptScore, nonPromptScore, float);             //! ML score for non-prompt
DECLARE_SOA_COLUMN(PtProng0, ptProng0, float);                         //! Transverse momentum of prong 0 (GeV/c)
DECLARE_SOA_COLUMN(PtProng1, ptProng1, float);                         //! Transverse momentum of prong 1 (GeV/c)
DECLARE_SOA_COLUMN(PtProng2, ptProng2, float);                         //! Transverse momentum of prong 2 (GeV/c)
DECLARE_SOA_COLUMN(ImpactParameter0, impactParameter0, float);         //! Impact parameter of prong 0 (cm)
DECLARE_SOA_COLUMN(ImpactParameter1, impactParameter1, float);         //! Impact parameter of prong 1 (cm)
DECLARE_SOA_COLUMN(ImpactParameter2, impactParameter2, float);         //! Impact parameter of prong 2 (cm)
DECLARE_SOA_COLUMN(Chi2PCA, chi2PCA, float);                           //! Sum of squared distances of the prongs to the secondary vertex
DECLARE_SOA_COLUMN(DecayLength, decayLength, float);                   //! Decay length (cm)
DECLARE_SOA_COLUMN(DecayLengthXY, decayLengthXY, float);               //! Transverse decay length (cm)
DECLARE_SOA_COLUMN(Cpa, cpa, float);                                   //! Cosine of pointing angle
DECLARE_SOA_COLUMN(CpaXY, cpaXY, float);                               //! Cosine of pointing angle in the transverse plane
DECLARE_SOA_COLUMN(MaxNormalisedDeltaIP, maxNormalisedDeltaIP, float); //! Maximum normalised difference between measured and expected prong impact parameter
DECLARE_SOA_COLUMN(CosThetaStar, cosThetaStar, float);                 //! Cosine of the decay angle in the D0 rest frame
DECLARE_SOA_COLUMN(DeltaMassPhi, deltaMassPhi, float);                 //! Absolute difference between the KK invariant mass and the phi mass (GeV/c2)
// PID of each prong for the daughter species expected in the mass hypothesis of the row
DECLARE_SOA_COLUMN(NSigTpcProng0, nSigTpcProng0, float);       //! TPC n sigma of prong 0
DECLARE_SOA_COLUMN(NSigTpcProng1, nSigTpcProng1, float);       //! TPC n sigma of prong 1
DECLARE_SOA_COLUMN(NSigTpcProng2, nSigTpcProng2, float);       //! TPC n sigma of prong 2
DECLARE_SOA_COLUMN(NSigTofProng0, nSigTofProng0, float);       //! TOF n sigma of prong 0
DECLARE_SOA_COLUMN(NSigTofProng1, nSigTofProng1, float);       //! TOF n sigma of prong 1
DECLARE_SOA_COLUMN(NSigTofProng2, nSigTofProng2, float);       //! TOF n sigma of prong 2
DECLARE_SOA_COLUMN(NSigTpcTofProng0, nSigTpcTofProng0, float); //! Combined TPC and TOF n sigma of prong 0
DECLARE_SOA_COLUMN(NSigTpcTofProng1, nSigTpcTofProng1, float); //! Combined TPC and TOF n sigma of prong 1
DECLARE_SOA_COLUMN(NSigTpcTofProng2, nSigTpcTofProng2, float); //! Combined TPC and TOF n sigma of prong 2
// collision
DECLARE_SOA_COLUMN(GapSide, gapSide, int);                   //! Gap side from FIT amplitudes and ZDC times: -1 rejected, 0 GapA, 1 GapC, 2 both FIT gaps
DECLARE_SOA_COLUMN(GapType, gapType, int);                   //! Gap type from SGSelector
DECLARE_SOA_COLUMN(AmpFT0A, ampFT0A, float);                 //! FT0-A amplitude (a.u.)
DECLARE_SOA_COLUMN(AmpFT0C, ampFT0C, float);                 //! FT0-C amplitude (a.u.)
DECLARE_SOA_COLUMN(AmpFV0A, ampFV0A, float);                 //! FV0-A amplitude (a.u.)
DECLARE_SOA_COLUMN(ZdcTimeZNA, zdcTimeZNA, float);           //! ZNA time (ns), -999 without ZDC
DECLARE_SOA_COLUMN(ZdcTimeZNC, zdcTimeZNC, float);           //! ZNC time (ns), -999 without ZDC
DECLARE_SOA_COLUMN(ZdcEnergyZNA, zdcEnergyZNA, float);       //! ZNA common energy (a.u.), -1 without ZDC
DECLARE_SOA_COLUMN(ZdcEnergyZNC, zdcEnergyZNC, float);       //! ZNC common energy (a.u.), -1 without ZDC
DECLARE_SOA_COLUMN(PvContributors, pvContributors, int);     //! Number of primary-vertex contributors
DECLARE_SOA_COLUMN(Multiplicity, multiplicity, int);         //! Number of primary-vertex tracks
DECLARE_SOA_COLUMN(Vtz, vtz, float);                         //! Primary-vertex z position (cm)
DECLARE_SOA_COLUMN(InteractionRate, interactionRate, float); //! Hadronic interaction rate (kHz), -1 if unavailable
DECLARE_SOA_COLUMN(RunNumber, runNumber, int);               //! Run number
DECLARE_SOA_COLUMN(HasCandidate, hasCandidate, bool);        //! At least one selected candidate within the task rapidity acceptance
} // namespace hf_upc_charm

DECLARE_SOA_TABLE(HfUpcChBdtInfos, "AOD", "HFUPCCHBDTINFOS", //! Candidates with ML scores (all species)
                  hf_upc_charm::M,
                  hf_upc_charm::Pt,
                  hf_upc_charm::Y,
                  hf_upc_charm::MassHypothesis,
                  hf_upc_charm::BkgScore,
                  hf_upc_charm::PromptScore,
                  hf_upc_charm::NonPromptScore,
                  hf_upc_charm::GapSide,
                  hf_upc_charm::GapType,
                  hf_upc_charm::AmpFT0A,
                  hf_upc_charm::AmpFT0C,
                  hf_upc_charm::AmpFV0A,
                  hf_upc_charm::ZdcTimeZNA,
                  hf_upc_charm::ZdcTimeZNC,
                  hf_upc_charm::ZdcEnergyZNA,
                  hf_upc_charm::ZdcEnergyZNC,
                  hf_upc_charm::PvContributors,
                  hf_upc_charm::Multiplicity,
                  hf_upc_charm::Vtz,
                  hf_upc_charm::InteractionRate,
                  hf_upc_charm::RunNumber);

DECLARE_SOA_TABLE(HfUpcCh2PInfos, "AOD", "HFUPCCH2PINFOS", //! 2-prong candidates with topological and PID variables
                  hf_upc_charm::M,
                  hf_upc_charm::Pt,
                  hf_upc_charm::Y,
                  hf_upc_charm::MassHypothesis,
                  hf_upc_charm::PtProng0,
                  hf_upc_charm::PtProng1,
                  hf_upc_charm::ImpactParameter0,
                  hf_upc_charm::ImpactParameter1,
                  hf_upc_charm::Chi2PCA,
                  hf_upc_charm::DecayLength,
                  hf_upc_charm::DecayLengthXY,
                  hf_upc_charm::Cpa,
                  hf_upc_charm::CpaXY,
                  hf_upc_charm::MaxNormalisedDeltaIP,
                  hf_upc_charm::CosThetaStar,
                  hf_upc_charm::NSigTpcProng0,
                  hf_upc_charm::NSigTpcProng1,
                  hf_upc_charm::NSigTofProng0,
                  hf_upc_charm::NSigTofProng1,
                  hf_upc_charm::NSigTpcTofProng0,
                  hf_upc_charm::NSigTpcTofProng1,
                  hf_upc_charm::GapSide,
                  hf_upc_charm::GapType,
                  hf_upc_charm::AmpFT0A,
                  hf_upc_charm::AmpFT0C,
                  hf_upc_charm::AmpFV0A,
                  hf_upc_charm::ZdcTimeZNA,
                  hf_upc_charm::ZdcTimeZNC,
                  hf_upc_charm::ZdcEnergyZNA,
                  hf_upc_charm::ZdcEnergyZNC,
                  hf_upc_charm::PvContributors,
                  hf_upc_charm::Multiplicity,
                  hf_upc_charm::Vtz,
                  hf_upc_charm::InteractionRate,
                  hf_upc_charm::RunNumber);

DECLARE_SOA_TABLE(HfUpcCh3PInfos, "AOD", "HFUPCCH3PINFOS", //! D+ and Lc candidates with topological and PID variables
                  hf_upc_charm::M,
                  hf_upc_charm::Pt,
                  hf_upc_charm::Y,
                  hf_upc_charm::MassHypothesis,
                  hf_upc_charm::PtProng0,
                  hf_upc_charm::PtProng1,
                  hf_upc_charm::PtProng2,
                  hf_upc_charm::ImpactParameter0,
                  hf_upc_charm::ImpactParameter1,
                  hf_upc_charm::ImpactParameter2,
                  hf_upc_charm::Chi2PCA,
                  hf_upc_charm::DecayLength,
                  hf_upc_charm::DecayLengthXY,
                  hf_upc_charm::Cpa,
                  hf_upc_charm::CpaXY,
                  hf_upc_charm::MaxNormalisedDeltaIP,
                  hf_upc_charm::NSigTpcProng0,
                  hf_upc_charm::NSigTpcProng1,
                  hf_upc_charm::NSigTpcProng2,
                  hf_upc_charm::NSigTofProng0,
                  hf_upc_charm::NSigTofProng1,
                  hf_upc_charm::NSigTofProng2,
                  hf_upc_charm::NSigTpcTofProng0,
                  hf_upc_charm::NSigTpcTofProng1,
                  hf_upc_charm::NSigTpcTofProng2,
                  hf_upc_charm::GapSide,
                  hf_upc_charm::GapType,
                  hf_upc_charm::AmpFT0A,
                  hf_upc_charm::AmpFT0C,
                  hf_upc_charm::AmpFV0A,
                  hf_upc_charm::ZdcTimeZNA,
                  hf_upc_charm::ZdcTimeZNC,
                  hf_upc_charm::ZdcEnergyZNA,
                  hf_upc_charm::ZdcEnergyZNC,
                  hf_upc_charm::PvContributors,
                  hf_upc_charm::Multiplicity,
                  hf_upc_charm::Vtz,
                  hf_upc_charm::InteractionRate,
                  hf_upc_charm::RunNumber);

DECLARE_SOA_TABLE(HfUpcChDsInfos, "AOD", "HFUPCCHDSINFOS", //! Ds candidates with topological and PID variables
                  hf_upc_charm::M,
                  hf_upc_charm::Pt,
                  hf_upc_charm::Y,
                  hf_upc_charm::MassHypothesis,
                  hf_upc_charm::PtProng0,
                  hf_upc_charm::PtProng1,
                  hf_upc_charm::PtProng2,
                  hf_upc_charm::ImpactParameter0,
                  hf_upc_charm::ImpactParameter1,
                  hf_upc_charm::ImpactParameter2,
                  hf_upc_charm::Chi2PCA,
                  hf_upc_charm::DecayLength,
                  hf_upc_charm::DecayLengthXY,
                  hf_upc_charm::Cpa,
                  hf_upc_charm::CpaXY,
                  hf_upc_charm::MaxNormalisedDeltaIP,
                  hf_upc_charm::DeltaMassPhi,
                  hf_upc_charm::NSigTpcProng0,
                  hf_upc_charm::NSigTpcProng1,
                  hf_upc_charm::NSigTpcProng2,
                  hf_upc_charm::NSigTofProng0,
                  hf_upc_charm::NSigTofProng1,
                  hf_upc_charm::NSigTofProng2,
                  hf_upc_charm::NSigTpcTofProng0,
                  hf_upc_charm::NSigTpcTofProng1,
                  hf_upc_charm::NSigTpcTofProng2,
                  hf_upc_charm::GapSide,
                  hf_upc_charm::GapType,
                  hf_upc_charm::AmpFT0A,
                  hf_upc_charm::AmpFT0C,
                  hf_upc_charm::AmpFV0A,
                  hf_upc_charm::ZdcTimeZNA,
                  hf_upc_charm::ZdcTimeZNC,
                  hf_upc_charm::ZdcEnergyZNA,
                  hf_upc_charm::ZdcEnergyZNC,
                  hf_upc_charm::PvContributors,
                  hf_upc_charm::Multiplicity,
                  hf_upc_charm::Vtz,
                  hf_upc_charm::InteractionRate,
                  hf_upc_charm::RunNumber);

DECLARE_SOA_TABLE(HfUpcChQa, "AOD", "HFUPCCHQA", //! One row per selected collision
                  hf_upc_charm::PvContributors,
                  hf_upc_charm::Multiplicity,
                  hf_upc_charm::Vtz,
                  hf_upc_charm::AmpFT0A,
                  hf_upc_charm::AmpFT0C,
                  hf_upc_charm::AmpFV0A,
                  hf_upc_charm::ZdcTimeZNA,
                  hf_upc_charm::ZdcTimeZNC,
                  hf_upc_charm::ZdcEnergyZNA,
                  hf_upc_charm::ZdcEnergyZNC,
                  hf_upc_charm::GapSide,
                  hf_upc_charm::GapType,
                  hf_upc_charm::HasCandidate,
                  hf_upc_charm::InteractionRate,
                  hf_upc_charm::RunNumber);
} // namespace o2::aod

/// Charm-hadron analysis task for ultra-peripheral collisions
struct HfTaskUpcCharmHadrons {
  Produces<o2::aod::HfUpcChBdtInfos> rowCandBdt;
  Produces<o2::aod::HfUpcCh2PInfos> rowCand2Prong;
  Produces<o2::aod::HfUpcCh3PInfos> rowCand3Prong;
  Produces<o2::aod::HfUpcChDsInfos> rowCandDs;
  Produces<o2::aod::HfUpcChQa> rowUpcQa;

  Configurable<int> selectionFlagD0{"selectionFlagD0", 1, "Selection Flag for D0 and D0bar"};
  Configurable<int> selectionFlagDplus{"selectionFlagDplus", 7, "Selection Flag for D+"};
  Configurable<int> selectionFlagDs{"selectionFlagDs", 7, "Selection Flag for Ds"};
  Configurable<int> selectionFlagLc{"selectionFlagLc", 1, "Selection Flag for Lc"};
  Configurable<double> yCandRecoMax{"yCandRecoMax", 0.8, "max. cand. rapidity"};
  Configurable<bool> fillTreeOnlySingleGap{"fillTreeOnlySingleGap", true, "Require GapA or GapC for candidate and event QA output; false for preselection QA"};
  Configurable<float> gapFt0aThreshold{"gapFt0aThreshold", 100.f, "GapA: FT0A amplitude strictly below this value; negative disables the cut"};
  Configurable<float> gapFv0aThreshold{"gapFv0aThreshold", 50.f, "GapA: FV0A amplitude strictly below this value; negative disables the cut"};
  Configurable<float> gapFt0cThreshold{"gapFt0cThreshold", 50.f, "GapC: FT0C amplitude strictly below this value; negative disables the cut"};
  Configurable<bool> fillTreeUpcQa{"fillTreeUpcQa", false, "Fill Tree for UPC QA"};
  Configurable<bool> fillHistQa{"fillHistQa", false, "Fill histograms for UPC detector QA"};
  Configurable<bool> verticesWithUpc{"verticesWithUpc", false, "Consider vertices with UPC settings"};
  Configurable<float> zdcTimeThreshold{"zdcTimeThreshold", 2., "Neutron-class time threshold in ns; negative disables the cut"};
  Configurable<std::string> irSource{"irSource", "ZNC hadronic", "Estimator of the interaction rate (pp: T0VTX, Pb-Pb: ZNC hadronic)"};
  // CCDB configuration
  Configurable<std::string> ccdbUrl{"ccdbUrl", "http://alice-ccdb.cern.ch", "url of the ccdb repository"};
  Configurable<std::string> ccdbPathGrp{"ccdbPathGrp", "GLO/GRP/GRP", "Path of the grp file (Run 2)"};
  Configurable<std::string> ccdbPathGrpMag{"ccdbPathGrpMag", "GLO/Config/GRPMagField", "CCDB path of the GRPMagField object (Run 3)"};

  HfEventSelection hfEvSel;         // event selection and monitoring
  HfUpcGapThresholds upcThresholds; // UPC gap determination thresholds
  ctpRateFetcher mRateFetcher;
  Service<o2::ccdb::BasicCCDBManager> ccdb{};

  using Collisions = soa::Join<aod::Collisions, aod::EvSels, aod::PVMults>;

  using D0Candidates = soa::Filtered<soa::Join<aod::HfCand2ProngWPid, aod::HfSelD0>>;
  using D0CandidatesMl = soa::Filtered<soa::Join<aod::HfCand2Prong, aod::HfSelD0, aod::HfMlD0>>;
  using DplusCandidates = soa::Filtered<soa::Join<aod::HfCand3ProngWPidPiKa, aod::HfSelDplusToPiKPi>>;
  using DplusCandidatesMl = soa::Filtered<soa::Join<aod::HfCand3Prong, aod::HfSelDplusToPiKPi, aod::HfMlDplusToPiKPi>>;
  using DsCandidates = soa::Filtered<soa::Join<aod::HfCand3ProngWPidPiKa, aod::HfSelDsToKKPi>>;
  using DsCandidatesMl = soa::Filtered<soa::Join<aod::HfCand3Prong, aod::HfSelDsToKKPi, aod::HfMlDsToKKPi>>;
  using LcCandidates = soa::Filtered<soa::Join<aod::HfCand3ProngWPidPiKaPr, aod::HfSelLc>>;
  using LcCandidatesMl = soa::Filtered<soa::Join<aod::HfCand3Prong, aod::HfSelLc, aod::HfMlLcToPKPi>>;

  Filter filterSelectD0Candidates = aod::hf_sel_candidate_d0::isSelD0 >= selectionFlagD0 || aod::hf_sel_candidate_d0::isSelD0bar >= selectionFlagD0;
  Filter filterSelectDplusCandidates = aod::hf_sel_candidate_dplus::isSelDplusToPiKPi >= selectionFlagDplus;
  Filter filterSelectDsCandidates = aod::hf_sel_candidate_ds::isSelDsToKKPi >= selectionFlagDs || aod::hf_sel_candidate_ds::isSelDsToPiKK >= selectionFlagDs;
  Filter filterSelectLcCandidates = aod::hf_sel_candidate_lc::isSelLcToPKPi >= selectionFlagLc || aod::hf_sel_candidate_lc::isSelLcToPiKP >= selectionFlagLc;

  Preslice<aod::HfCand2Prong> cand2ProngPerCollision = aod::hf_cand::collisionId;
  Preslice<aod::HfCand3Prong> cand3ProngPerCollision = aod::hf_cand::collisionId;

  ConfigurableAxis axisInteractionRate{"axisInteractionRate", {1000, 0., 100.}, "Interaction rate axis (kHz)"};

  HistogramRegistry registry{"registry", {}};

  enum class Species : uint8_t {
    D0 = 0,
    Dplus,
    Ds,
    Lc
  };

  enum MlClasses : int {
    MlClassBackground = 0,
    MlClassPrompt,
    MlClassNonPrompt,
    NumberOfMlClasses
  };

  enum GapSide : int {
    NoSelectedGap = -1,
    GapA = 0,
    GapC = 1,
    BothGaps = 2
  };

  // Steps of the collision and candidate counters
  enum CollisionStep : int {
    CollAll = 0,
    CollEventSelection,
    CollUpcVertex,
    CollZdc,
    CollGapSide,
    NCollisionSteps
  };

  enum CandidateStep : int {
    CandSelectionFlag = 0,
    CandEventSelection,
    CandUpcVertex,
    CandZdc,
    CandGapSide,
    CandDecayType,
    CandRapidity,
    CandMassHypothesis0,
    CandMassHypothesis1,
    CandTreeRows,
    NCandidateSteps
  };

  int selectGapSide(upchelpers::FITInfo const& fitInfo, bool hasZdc, float timeZNA, float timeZNC) const
  {
    const bool passGapA = (gapFt0aThreshold.value < 0.f || fitInfo.ampFT0A < gapFt0aThreshold.value) && (gapFv0aThreshold.value < 0.f || fitInfo.ampFV0A < gapFv0aThreshold.value);
    const bool passGapC = gapFt0cThreshold.value < 0.f || fitInfo.ampFT0C < gapFt0cThreshold.value;
    if (zdcTimeThreshold.value < 0.f) {
      return passGapA && passGapC ? BothGaps : (passGapA ? GapA : (passGapC ? GapC : NoSelectedGap));
    }
    if (!hasZdc) {
      return NoSelectedGap;
    }
    if (passGapA && std::abs(timeZNA) > zdcTimeThreshold.value && std::abs(timeZNC) < zdcTimeThreshold.value) {
      return GapA;
    }
    if (passGapC && std::abs(timeZNA) < zdcTimeThreshold.value && std::abs(timeZNC) > zdcTimeThreshold.value) {
      return GapC;
    }
    return NoSelectedGap;
  }

  void init(InitContext&)
  {
    const std::array<bool, 8> doprocess{doprocessD0Std, doprocessD0Ml, doprocessDplusStd, doprocessDplusMl, doprocessDsStd, doprocessDsMl, doprocessLcStd, doprocessLcMl};
    if ((std::accumulate(doprocess.begin(), doprocess.end(), 0)) != 1) {
      LOGP(fatal, "no or more than one process function enabled! Please check your configuration!");
    }
    if (fillHistQa) {
      auto hInteractionRateVsRun = registry.add<TH2>("Data/hInteractionRateVsRun", "Selected collisions;Run number;Hadronic interaction rate (kHz)", HistType::kTH2F, {{1, 0., 1.}, axisInteractionRate});
      hInteractionRateVsRun->SetCanExtend(TH1::kXaxis);
      hInteractionRateVsRun->GetXaxis()->LabelsOption("v");
    }
    registry.add("Data/fitInfo/ampFT0A_vs_ampFT0C", "FT0-A vs FT0-C amplitude;FT0-A amplitude (a.u.);FT0-C amplitude (a.u.)", {HistType::kTH2F, {{200, 0., 200}, {200, 0., 200}}});
    registry.add("Data/zdc/energyZNA_vs_energyZNC", "ZNA vs ZNC common energy;E_{ZNA}^{common} (a.u.);E_{ZNC}^{common} (a.u.)", {HistType::kTH2F, {{100, 0., 10}, {100, 0., 10}}});
    registry.add("Data/zdc/timeZNA_vs_timeZNC", "ZNA vs ZNC time;ZNA Time;ZNC time", {HistType::kTH2F, {{200, -10., 10}, {200, -10., 10}}});
    registry.add("Data/hUpcGapAfterSelection", "UPC gap type after selection;Gap side;Counts", {HistType::kTH1F, {{7, -1.5, 5.5}}});
    registry.add("Data/hSelectedGapSide", "Gap side before optional rejection;Class (-1 rejected, 0 A, 1 C, 2 both FIT gaps);Counts", {HistType::kTH1F, {{4, -1.5, 2.5}}});
    registry.add("Data/hUpcMulti", "Multiplicity of UPC events;Multiplicity;Counts", {HistType::kTH1F, {{200, -0.5, 199.5}}});
    registry.add("Data/hUpcVtz", "Vertex Z position of UPC events;Vz (cm);Counts", {HistType::kTH1F, {{200, -10., 10.}}});
    registry.add("Data/eta_vs_Multi_A", "Eta vs Multiplicity of Gap A Events;Eta;Multiplicity", {HistType::kTH2F, {{20, -1., 1.}, {200, -0.5, 199.5}}});
    registry.add("Data/eta_vs_Multi_C", "Eta vs Multiplicity of Gap C Events;Eta;Multiplicity", {HistType::kTH2F, {{20, -1., 1.}, {200, -0.5, 199.5}}});

    auto hCollisionCounter = registry.add<TH1>("Data/hCollisionCounter", "Collisions after each selection;;Collisions", HistType::kTH1D, {{NCollisionSteps, -0.5, static_cast<double>(NCollisionSteps) - 0.5}});
    const std::array<std::string, NCollisionSteps> labelsCollision{"All", "Event selection", "UPC vertex", "ZDC available", "Gap side"};
    for (int iStep = 0; iStep < NCollisionSteps; iStep++) {
      hCollisionCounter->GetXaxis()->SetBinLabel(iStep + 1, labelsCollision[iStep].c_str());
    }
    auto hCandidateCounter = registry.add<TH1>("Data/hCandidateCounter", "Candidates after each selection;;Candidates", HistType::kTH1D, {{NCandidateSteps, -0.5, static_cast<double>(NCandidateSteps) - 0.5}});
    const std::array<std::string, NCandidateSteps> labelsCandidate{"Selection flag", "Event selection", "UPC vertex", "ZDC available", "Gap side", "Decay type", "Rapidity", "Mass hypothesis 0", "Mass hypothesis 1", "Tree rows"};
    for (int iStep = 0; iStep < NCandidateSteps; iStep++) {
      hCandidateCounter->GetXaxis()->SetBinLabel(iStep + 1, labelsCandidate[iStep].c_str());
    }

    hfEvSel.addHistograms(registry);
    ccdb->setURL(ccdbUrl);
    ccdb->setCaching(true);
    ccdb->setLocalObjectValidityChecking();
  }

  /// Rapidity of the candidate for the mass of the analysed species
  template <Species Particle, typename CandType>
  static float getRapidity(CandType const& candidate)
  {
    if constexpr (Particle == Species::D0) {
      return HfHelper::yD0(candidate);
    } else if constexpr (Particle == Species::Dplus) {
      return HfHelper::yDplus(candidate);
    } else if constexpr (Particle == Species::Ds) {
      return HfHelper::yDs(candidate);
    } else {
      return HfHelper::yLc(candidate);
    }
  }

  /// Check of the decay-type flag assigned in the track-index skimming
  template <Species Particle, typename CandType>
  static bool hasDecayType(CandType const& candidate)
  {
    if constexpr (Particle == Species::D0) {
      return TESTBIT(candidate.hfflag(), aod::hf_cand_2prong::DecayType::D0ToPiK);
    } else if constexpr (Particle == Species::Dplus) {
      return TESTBIT(candidate.hfflag(), aod::hf_cand_3prong::DecayType::DplusToPiKPi);
    } else if constexpr (Particle == Species::Ds) {
      return TESTBIT(candidate.hfflag(), aod::hf_cand_3prong::DecayType::DsToKKPi);
    } else {
      return TESTBIT(candidate.hfflag(), aod::hf_cand_3prong::DecayType::LcToPKPi);
    }
  }

  /// Fill one row of the output tree for the given mass hypothesis
  /// \tparam IsHypothesis1 false: D0, D+, Ds->KKpi, Lc->pKpi; true: D0bar, Ds->piKK, Lc->piKp
  /// \param collColumns collision columns, in the order used in the candidate tables
  template <Species Particle, bool FillMl, bool IsHypothesis1, typename CandType, typename... CollColumns>
  void fillCandidate(CandType const& candidate, CollColumns const&... collColumns)
  {
    constexpr int8_t Hypothesis = IsHypothesis1 ? 1 : 0;
    const float y = getRapidity<Particle>(candidate);
    float mass{-1.f};
    if constexpr (Particle == Species::D0) {
      mass = IsHypothesis1 ? HfHelper::invMassD0barToKPi(candidate) : HfHelper::invMassD0ToPiK(candidate);
    } else if constexpr (Particle == Species::Dplus) {
      mass = HfHelper::invMassDplusToPiKPi(candidate);
    } else if constexpr (Particle == Species::Ds) {
      mass = IsHypothesis1 ? HfHelper::invMassDsToPiKK(candidate) : HfHelper::invMassDsToKKPi(candidate);
    } else {
      mass = IsHypothesis1 ? HfHelper::invMassLcToPiKP(candidate) : HfHelper::invMassLcToPKPi(candidate);
    }

    if constexpr (FillMl) {
      std::array<float, NumberOfMlClasses> scores{-1.f, -1.f, -1.f};
      auto copyScores = [&scores](auto const& mlProb) {
        if (mlProb.size() == NumberOfMlClasses) {
          for (int iClass = 0; iClass < NumberOfMlClasses; iClass++) {
            scores[iClass] = mlProb[iClass];
          }
        }
      };
      if constexpr (Particle == Species::D0) {
        if constexpr (IsHypothesis1) {
          copyScores(candidate.mlProbD0bar());
        } else {
          copyScores(candidate.mlProbD0());
        }
      } else if constexpr (Particle == Species::Dplus) {
        copyScores(candidate.mlProbDplusToPiKPi());
      } else if constexpr (Particle == Species::Ds) {
        if constexpr (IsHypothesis1) {
          copyScores(candidate.mlProbDsToPiKK());
        } else {
          copyScores(candidate.mlProbDsToKKPi());
        }
      } else {
        if constexpr (IsHypothesis1) {
          copyScores(candidate.mlProbLcToPiKP());
        } else {
          copyScores(candidate.mlProbLcToPKPi());
        }
      }
      rowCandBdt(mass, candidate.pt(), y, Hypothesis, scores[MlClassBackground], scores[MlClassPrompt], scores[MlClassNonPrompt], collColumns...);
    } else if constexpr (Particle == Species::D0) {
      auto fillRow = [&](float cosThetaStar, float nSigTpc0, float nSigTpc1, float nSigTof0, float nSigTof1, float nSigTpcTof0, float nSigTpcTof1) {
        rowCand2Prong(mass, candidate.pt(), y, Hypothesis,
                      candidate.ptProng0(), candidate.ptProng1(),
                      candidate.impactParameter0(), candidate.impactParameter1(),
                      candidate.chi2PCA(), candidate.decayLength(), candidate.decayLengthXY(),
                      candidate.cpa(), candidate.cpaXY(), candidate.maxNormalisedDeltaIP(), cosThetaStar,
                      nSigTpc0, nSigTpc1, nSigTof0, nSigTof1, nSigTpcTof0, nSigTpcTof1,
                      collColumns...);
      };
      if constexpr (IsHypothesis1) {
        fillRow(HfHelper::cosThetaStarD0bar(candidate),
                candidate.nSigTpcKa0(), candidate.nSigTpcPi1(),
                candidate.nSigTofKa0(), candidate.nSigTofPi1(),
                candidate.tpcTofNSigmaKa0(), candidate.tpcTofNSigmaPi1());
      } else {
        fillRow(HfHelper::cosThetaStarD0(candidate),
                candidate.nSigTpcPi0(), candidate.nSigTpcKa1(),
                candidate.nSigTofPi0(), candidate.nSigTofKa1(),
                candidate.tpcTofNSigmaPi0(), candidate.tpcTofNSigmaKa1());
      }
    } else {
      // The kaon is always prong 1
      auto fillRow = [&](float nSigTpc0, float nSigTpc2, float nSigTof0, float nSigTof2, float nSigTpcTof0, float nSigTpcTof2) {
        // cppcheck-suppress constParameterReference -- false positive: filling a table is non-const
        auto fillTable = [&](auto& table, auto const&... speciesColumns) {
          table(mass, candidate.pt(), y, Hypothesis,
                candidate.ptProng0(), candidate.ptProng1(), candidate.ptProng2(),
                candidate.impactParameter0(), candidate.impactParameter1(), candidate.impactParameter2(),
                candidate.chi2PCA(), candidate.decayLength(), candidate.decayLengthXY(),
                candidate.cpa(), candidate.cpaXY(), candidate.maxNormalisedDeltaIP(), speciesColumns...,
                nSigTpc0, candidate.nSigTpcKa1(), nSigTpc2,
                nSigTof0, candidate.nSigTofKa1(), nSigTof2,
                nSigTpcTof0, candidate.tpcTofNSigmaKa1(), nSigTpcTof2,
                collColumns...);
        };
        if constexpr (Particle == Species::Ds) {
          const float deltaMassPhi = IsHypothesis1 ? HfHelper::deltaMassPhiDsToPiKK(candidate) : HfHelper::deltaMassPhiDsToKKPi(candidate);
          fillTable(rowCandDs, deltaMassPhi);
        } else {
          fillTable(rowCand3Prong);
        }
      };
      if constexpr (Particle == Species::Dplus) {
        fillRow(candidate.nSigTpcPi0(), candidate.nSigTpcPi2(),
                candidate.nSigTofPi0(), candidate.nSigTofPi2(),
                candidate.tpcTofNSigmaPi0(), candidate.tpcTofNSigmaPi2());
      } else if constexpr (Particle == Species::Ds) {
        if constexpr (IsHypothesis1) {
          fillRow(candidate.nSigTpcPi0(), candidate.nSigTpcKa2(),
                  candidate.nSigTofPi0(), candidate.nSigTofKa2(),
                  candidate.tpcTofNSigmaPi0(), candidate.tpcTofNSigmaKa2());
        } else {
          fillRow(candidate.nSigTpcKa0(), candidate.nSigTpcPi2(),
                  candidate.nSigTofKa0(), candidate.nSigTofPi2(),
                  candidate.tpcTofNSigmaKa0(), candidate.tpcTofNSigmaPi2());
        }
      } else if constexpr (IsHypothesis1) {
        fillRow(candidate.nSigTpcPi0(), candidate.nSigTpcPr2(),
                candidate.nSigTofPi0(), candidate.nSigTofPr2(),
                candidate.tpcTofNSigmaPi0(), candidate.tpcTofNSigmaPr2());
      } else {
        fillRow(candidate.nSigTpcPr0(), candidate.nSigTpcPi2(),
                candidate.nSigTofPr0(), candidate.nSigTofPi2(),
                candidate.tpcTofNSigmaPr0(), candidate.tpcTofNSigmaPi2());
      }
    }
    registry.fill(HIST("Data/hCandidateCounter"), IsHypothesis1 ? CandMassHypothesis1 : CandMassHypothesis0);
    registry.fill(HIST("Data/hCandidateCounter"), CandTreeRows);
  }

  template <Species Particle, bool FillMl, typename CandType, typename BCsType>
  void runAnalysisPerCollision(Collisions const& collisions,
                               CandType const& candidates,
                               BCsType const& bcs,
                               aod::FT0s const& ft0s,
                               aod::FV0As const& fv0as,
                               aod::FDDs const& fdds)
  {
    registry.fill(HIST("Data/hCandidateCounter"), CandSelectionFlag, candidates.size());
    for (const auto& collision : collisions) {
      registry.fill(HIST("Data/hCollisionCounter"), CollAll);
      float centrality{-1.f};
      const auto rejectionMask = hfEvSel.getHfCollisionRejectionMaskWithUpc<true, CentralityEstimator::None, BCsType>(collision, centrality, ccdb, registry, bcs);
      if (rejectionMask != 0) {
        /// at least one event selection not satisfied --> reject the candidate
        continue;
      }
      const auto thisCollId = collision.globalIndex();
      const auto& groupedCandidates = [&]() {
        if constexpr (Particle == Species::D0) {
          return candidates.sliceBy(cand2ProngPerCollision, thisCollId);
        } else {
          return candidates.sliceBy(cand3ProngPerCollision, thisCollId);
        }
      }();
      const auto nCandidates = groupedCandidates.size();
      registry.fill(HIST("Data/hCollisionCounter"), CollEventSelection);
      registry.fill(HIST("Data/hCandidateCounter"), CandEventSelection, nCandidates);
      if (!fillTreeUpcQa && !fillHistQa && nCandidates == 0) {
        continue;
      }
      const auto numPvContributors = collision.numContrib();
      const auto& bc = collision.template bc_as<BCsType>();

      // Determine gap type using SGSelector with BC range checking
      const auto gapResult = hf_upc::determineGapType(collision, bcs, upcThresholds);
      const int gap = gapResult.value;
      const bool isUpcVertex = (collision.flags() & dataformats::Vertex<o2::dataformats::TimeStamp<int>>::Flags::UPCMode) != 0;

      // Use the BC with FIT activity if available from SGSelector
      auto bcForUPC = bc;
      if (gapResult.bc) {
        bcForUPC = *(gapResult.bc);
      }

      // Get FIT information from the UPC BC
      upchelpers::FITInfo fitInfo{};
      udhelpers::getFITinfo(fitInfo, bcForUPC, bcs, ft0s, fv0as, fdds);

      // Get ZDC energies if available (extract once and reuse)
      const bool hasZdc = bcForUPC.has_zdc();
      float zdcEnergyZNA = -1.f;
      float zdcEnergyZNC = -1.f;
      float zdcTimeZNA = -999.f;
      float zdcTimeZNC = -999.f;

      if (verticesWithUpc && !isUpcVertex) {
        continue;
      }
      registry.fill(HIST("Data/hCollisionCounter"), CollUpcVertex);
      registry.fill(HIST("Data/hCandidateCounter"), CandUpcVertex, nCandidates);

      if (hasZdc) {
        const auto zdc = bcForUPC.zdc();
        zdcEnergyZNA = zdc.energyCommonZNA();
        zdcEnergyZNC = zdc.energyCommonZNC();
        zdcTimeZNA = zdc.timeZNA();
        zdcTimeZNC = zdc.timeZNC();
        if (fillHistQa) {
          registry.fill(HIST("Data/fitInfo/ampFT0A_vs_ampFT0C"), fitInfo.ampFT0A, fitInfo.ampFT0C);
          registry.fill(HIST("Data/zdc/energyZNA_vs_energyZNC"), zdcEnergyZNA, zdcEnergyZNC);
          registry.fill(HIST("Data/zdc/timeZNA_vs_timeZNC"), zdcTimeZNA, zdcTimeZNC);
        }
      }
      if (!hasZdc && zdcTimeThreshold >= 0.f) {
        continue;
      }
      registry.fill(HIST("Data/hCollisionCounter"), CollZdc);
      registry.fill(HIST("Data/hCandidateCounter"), CandZdc, nCandidates);

      registry.fill(HIST("Data/hUpcGapAfterSelection"), gap);
      const int selectedGap = selectGapSide(fitInfo, hasZdc, zdcTimeZNA, zdcTimeZNC);
      registry.fill(HIST("Data/hSelectedGapSide"), selectedGap);
      const auto multNTracksPV = collision.multNTracksPV();
      const auto posZ = collision.posZ();
      if (fillTreeOnlySingleGap && selectedGap == NoSelectedGap) {
        continue;
      }
      registry.fill(HIST("Data/hCollisionCounter"), CollGapSide);
      registry.fill(HIST("Data/hCandidateCounter"), CandGapSide, nCandidates);
      registry.fill(HIST("Data/hUpcMulti"), multNTracksPV);
      registry.fill(HIST("Data/hUpcVtz"), posZ);

      const auto runNumber = bc.runNumber();
      float interactionRate = -1.f;
      const double rate = mRateFetcher.fetch(ccdb.service, bc.timestamp(), runNumber, irSource, true);
      if (rate >= 0.) {
        interactionRate = rate * 1.e-3; // Hz to kHz
        if (fillHistQa) {
          const auto runLabel = std::to_string(runNumber);
          registry.get<TH2>(HIST("Data/hInteractionRateVsRun"))->Fill(runLabel.c_str(), interactionRate, 1.);
        }
      }

      bool hasCandidate = false;
      for (const auto& candidate : groupedCandidates) {
        if (!hasDecayType<Particle>(candidate)) {
          continue;
        }
        registry.fill(HIST("Data/hCandidateCounter"), CandDecayType);
        if (yCandRecoMax >= 0. && std::abs(getRapidity<Particle>(candidate)) > yCandRecoMax) {
          continue;
        }
        registry.fill(HIST("Data/hCandidateCounter"), CandRapidity);
        hasCandidate = true;

        if (selectedGap == GapA || selectedGap == BothGaps) {
          registry.fill(HIST("Data/eta_vs_Multi_A"), candidate.eta(), multNTracksPV);
        }
        if (selectedGap == GapC || selectedGap == BothGaps) {
          registry.fill(HIST("Data/eta_vs_Multi_C"), candidate.eta(), multNTracksPV);
        }

        // One row per selected mass hypothesis
        bool isSelectedHypothesis0{false};
        bool isSelectedHypothesis1{false};
        if constexpr (Particle == Species::D0) {
          isSelectedHypothesis0 = candidate.isSelD0() >= selectionFlagD0;
          isSelectedHypothesis1 = candidate.isSelD0bar() >= selectionFlagD0;
        } else if constexpr (Particle == Species::Dplus) {
          isSelectedHypothesis0 = candidate.isSelDplusToPiKPi() >= selectionFlagDplus;
        } else if constexpr (Particle == Species::Ds) {
          isSelectedHypothesis0 = candidate.isSelDsToKKPi() >= selectionFlagDs;
          isSelectedHypothesis1 = candidate.isSelDsToPiKK() >= selectionFlagDs;
        } else {
          isSelectedHypothesis0 = candidate.isSelLcToPKPi() >= selectionFlagLc;
          isSelectedHypothesis1 = candidate.isSelLcToPiKP() >= selectionFlagLc;
        }
        auto fillHypothesis = [&]<bool IsHypothesis1>() {
          fillCandidate<Particle, FillMl, IsHypothesis1>(candidate, selectedGap, gap,
                                                         fitInfo.ampFT0A, fitInfo.ampFT0C, fitInfo.ampFV0A,
                                                         zdcTimeZNA, zdcTimeZNC, zdcEnergyZNA, zdcEnergyZNC,
                                                         numPvContributors, multNTracksPV, posZ, interactionRate, runNumber);
        }; // NOLINT(readability/braces) -- false positive: end of a lambda with template parameters
        if (isSelectedHypothesis0) {
          fillHypothesis.template operator()<false>();
        }
        if constexpr (Particle != Species::Dplus) {
          if (isSelectedHypothesis1) {
            fillHypothesis.template operator()<true>();
          }
        }
      }
      if (fillTreeUpcQa) {
        // One QA row per selected collision, including collisions without candidates.
        rowUpcQa(numPvContributors, multNTracksPV, posZ,
                 fitInfo.ampFT0A, fitInfo.ampFT0C, fitInfo.ampFV0A,
                 zdcTimeZNA, zdcTimeZNC, zdcEnergyZNA, zdcEnergyZNC,
                 selectedGap, gap, hasCandidate, interactionRate, runNumber);
      }
    }
  }

  void processD0Std(Collisions const& collisions,
                    aod::BcFullInfos const& bcs,
                    D0Candidates const& candidates,
                    aod::FT0s const& ft0s,
                    aod::FV0As const& fv0as,
                    aod::FDDs const& fdds,
                    aod::Zdcs const& /*zdcs*/)
  {
    runAnalysisPerCollision<Species::D0, false>(collisions, candidates, bcs, ft0s, fv0as, fdds);
  }
  PROCESS_SWITCH(HfTaskUpcCharmHadrons, processD0Std, "Process D0 candidates with the standard method", false);

  void processD0Ml(Collisions const& collisions,
                   aod::BcFullInfos const& bcs,
                   D0CandidatesMl const& candidates,
                   aod::FT0s const& ft0s,
                   aod::FV0As const& fv0as,
                   aod::FDDs const& fdds,
                   aod::Zdcs const& /*zdcs*/)
  {
    runAnalysisPerCollision<Species::D0, true>(collisions, candidates, bcs, ft0s, fv0as, fdds);
  }
  PROCESS_SWITCH(HfTaskUpcCharmHadrons, processD0Ml, "Process D0 candidates with the ML method", false);

  void processDplusStd(Collisions const& collisions,
                       aod::BcFullInfos const& bcs,
                       DplusCandidates const& candidates,
                       aod::FT0s const& ft0s,
                       aod::FV0As const& fv0as,
                       aod::FDDs const& fdds,
                       aod::Zdcs const& /*zdcs*/)
  {
    runAnalysisPerCollision<Species::Dplus, false>(collisions, candidates, bcs, ft0s, fv0as, fdds);
  }
  PROCESS_SWITCH(HfTaskUpcCharmHadrons, processDplusStd, "Process D+ candidates with the standard method", false);

  void processDplusMl(Collisions const& collisions,
                      aod::BcFullInfos const& bcs,
                      DplusCandidatesMl const& candidates,
                      aod::FT0s const& ft0s,
                      aod::FV0As const& fv0as,
                      aod::FDDs const& fdds,
                      aod::Zdcs const& /*zdcs*/)
  {
    runAnalysisPerCollision<Species::Dplus, true>(collisions, candidates, bcs, ft0s, fv0as, fdds);
  }
  PROCESS_SWITCH(HfTaskUpcCharmHadrons, processDplusMl, "Process D+ candidates with the ML method", false);

  void processDsStd(Collisions const& collisions,
                    aod::BcFullInfos const& bcs,
                    DsCandidates const& candidates,
                    aod::FT0s const& ft0s,
                    aod::FV0As const& fv0as,
                    aod::FDDs const& fdds,
                    aod::Zdcs const& /*zdcs*/)
  {
    runAnalysisPerCollision<Species::Ds, false>(collisions, candidates, bcs, ft0s, fv0as, fdds);
  }
  PROCESS_SWITCH(HfTaskUpcCharmHadrons, processDsStd, "Process Ds candidates with the standard method", false);

  void processDsMl(Collisions const& collisions,
                   aod::BcFullInfos const& bcs,
                   DsCandidatesMl const& candidates,
                   aod::FT0s const& ft0s,
                   aod::FV0As const& fv0as,
                   aod::FDDs const& fdds,
                   aod::Zdcs const& /*zdcs*/)
  {
    runAnalysisPerCollision<Species::Ds, true>(collisions, candidates, bcs, ft0s, fv0as, fdds);
  }
  PROCESS_SWITCH(HfTaskUpcCharmHadrons, processDsMl, "Process Ds candidates with the ML method", false);

  void processLcStd(Collisions const& collisions,
                    aod::BcFullInfos const& bcs,
                    LcCandidates const& candidates,
                    aod::FT0s const& ft0s,
                    aod::FV0As const& fv0as,
                    aod::FDDs const& fdds,
                    aod::Zdcs const& /*zdcs*/)
  {
    runAnalysisPerCollision<Species::Lc, false>(collisions, candidates, bcs, ft0s, fv0as, fdds);
  }
  PROCESS_SWITCH(HfTaskUpcCharmHadrons, processLcStd, "Process Lc candidates with the standard method", false);

  void processLcMl(Collisions const& collisions,
                   aod::BcFullInfos const& bcs,
                   LcCandidatesMl const& candidates,
                   aod::FT0s const& ft0s,
                   aod::FV0As const& fv0as,
                   aod::FDDs const& fdds,
                   aod::Zdcs const& /*zdcs*/)
  {
    runAnalysisPerCollision<Species::Lc, true>(collisions, candidates, bcs, ft0s, fv0as, fdds);
  }
  PROCESS_SWITCH(HfTaskUpcCharmHadrons, processLcMl, "Process Lc candidates with the ML method", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<HfTaskUpcCharmHadrons>(cfgc)};
}
