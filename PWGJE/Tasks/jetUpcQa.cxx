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

/// \file jetUpcQa.cxx
/// \brief Standalone QA task for UPC event tagging and charged-jet information.
/// \author Jaehyeok Ryu

#include "PWGUD/Core/SGCutParHolder.h"
#include "PWGUD/Core/SGSelector.h"

#include "Common/CCDB/EventSelectionParams.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/Multiplicity.h"
#include "Common/DataModel/TrackSelectionTables.h"

#include <CommonConstants/PhysicsConstants.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisHelpers.h>
#include <Framework/AnalysisTask.h>
#include <Framework/Configurable.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/runDataProcessing.h>

#include <TPDGCode.h>

#include <fastjet/AreaDefinition.hh>
#include <fastjet/ClusterSequenceArea.hh>
#include <fastjet/GhostedAreaSpec.hh>
#include <fastjet/JetDefinition.hh>
#include <fastjet/PseudoJet.hh>

#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;

namespace o2::aod
{

// ============================================================
// DATA tables
// ============================================================
namespace upcjetevent
{
DECLARE_SOA_COLUMN(GapSide, gapSide, int);
DECLARE_SOA_COLUMN(PosZ, posZ, float);
DECLARE_SOA_COLUMN(CentFT0M, centFT0M, float);
DECLARE_SOA_COLUMN(EnergyCommonZNA, energyCommonZNA, float);
DECLARE_SOA_COLUMN(EnergyCommonZNC, energyCommonZNC, float);
DECLARE_SOA_COLUMN(TimeZNA, timeZNA, float);
DECLARE_SOA_COLUMN(TimeZNC, timeZNC, float);
DECLARE_SOA_COLUMN(NeutronClass, neutronClass, int);
DECLARE_SOA_COLUMN(IsGapTagged, isGapTagged, bool);
DECLARE_SOA_COLUMN(IsZDCTagged, isZDCTagged, bool);
DECLARE_SOA_COLUMN(CollisionIndex, collisionIndex, int64_t);
} // namespace upcjetevent

DECLARE_SOA_TABLE(UpcJetEvents, "AOD", "UPCJETEVENT",
                  upcjetevent::GapSide,
                  upcjetevent::PosZ,
                  upcjetevent::CentFT0M,
                  upcjetevent::EnergyCommonZNA,
                  upcjetevent::EnergyCommonZNC,
                  upcjetevent::TimeZNA,
                  upcjetevent::TimeZNC,
                  upcjetevent::NeutronClass,
                  upcjetevent::IsGapTagged,
                  upcjetevent::IsZDCTagged,
                  upcjetevent::CollisionIndex);
using UpcJetEvent = UpcJetEvents::iterator;

// Optional provenance output. It records the existing selection decision and
// BC lookup without modifying event, neutron, or track selection.
namespace upczdcbcaudit
{
DECLARE_SOA_COLUMN(IsMC, isMC, bool);
DECLARE_SOA_COLUMN(OriginalGlobalBC, originalGlobalBC, int64_t);
DECLARE_SOA_COLUMN(FoundGlobalBC, foundGlobalBC, int64_t);
DECLARE_SOA_COLUMN(SelectedGlobalBC, selectedGlobalBC, int64_t);
DECLARE_SOA_COLUMN(HasSelectedBC, hasSelectedBC, bool);
DECLARE_SOA_COLUMN(HasZDCRecord, hasZDCRecord, bool);
DECLARE_SOA_COLUMN(EnergyPresentA, energyPresentA, bool);
DECLARE_SOA_COLUMN(EnergyPresentC, energyPresentC, bool);
DECLARE_SOA_COLUMN(TimePresentA, timePresentA, bool);
DECLARE_SOA_COLUMN(TimePresentC, timePresentC, bool);
DECLARE_SOA_COLUMN(IsAccepted, isAccepted, bool);
} // namespace upczdcbcaudit
DECLARE_SOA_TABLE(UpcZdcBCAudits, "AOD", "UPCZDCBCAUDIT",
                  upcjetevent::CollisionIndex, upczdcbcaudit::IsMC,
                  upczdcbcaudit::OriginalGlobalBC, upczdcbcaudit::FoundGlobalBC,
                  upczdcbcaudit::SelectedGlobalBC, upczdcbcaudit::HasSelectedBC,
                  upczdcbcaudit::HasZDCRecord, upczdcbcaudit::EnergyPresentA,
                  upczdcbcaudit::EnergyPresentC, upczdcbcaudit::TimePresentA,
                  upczdcbcaudit::TimePresentC, upcjetevent::GapSide,
                  upcjetevent::PosZ, upcjetevent::EnergyCommonZNA,
                  upcjetevent::EnergyCommonZNC, upcjetevent::TimeZNA,
                  upcjetevent::TimeZNC, upczdcbcaudit::IsAccepted);

namespace upcpvtofqa
{
DECLARE_SOA_COLUMN(NumPVContributors, numPVContributors, int);
DECLARE_SOA_COLUMN(NumPVTOF, numPVTOF, int);
DECLARE_SOA_COLUMN(CollisionTimeRes, collisionTimeRes, float);
DECLARE_SOA_COLUMN(VertexTOFMatched, vertexTOFMatched, bool);
} // namespace upcpvtofqa
DECLARE_SOA_TABLE(UpcPVTOFQAs, "AOD", "UPCPVTOFQA",
                  upcjetevent::CollisionIndex, upczdcbcaudit::IsMC,
                  upcpvtofqa::NumPVContributors, upcpvtofqa::NumPVTOF,
                  upcpvtofqa::CollisionTimeRes, upcpvtofqa::VertexTOFMatched,
                  upczdcbcaudit::IsAccepted);

namespace upcjet
{
DECLARE_SOA_INDEX_COLUMN(UpcJetEvent, upcJetEvent);
DECLARE_SOA_COLUMN(Pt, pt, float);
DECLARE_SOA_COLUMN(Eta, eta, float);
DECLARE_SOA_COLUMN(Phi, phi, float);
DECLARE_SOA_COLUMN(Area, area, float);
DECLARE_SOA_COLUMN(NConstituents, nConstituents, int);
} // namespace upcjet

DECLARE_SOA_TABLE(UpcJets, "AOD", "UPCJET",
                  upcjet::UpcJetEventId,
                  upcjet::Pt,
                  upcjet::Eta,
                  upcjet::Phi,
                  upcjet::Area,
                  upcjet::NConstituents);
using UpcJet = UpcJets::iterator;

namespace upctrack
{
DECLARE_SOA_INDEX_COLUMN_FULL(UpcJetEvent, upcJetEvent, int32_t, UpcJetEvents, "");
DECLARE_SOA_COLUMN(Pt, pt, float);
DECLARE_SOA_COLUMN(Eta, eta, float);
DECLARE_SOA_COLUMN(Phi, phi, float);
DECLARE_SOA_COLUMN(TrackCutFlag, trackCutFlag, uint16_t);
DECLARE_SOA_COLUMN(TrackCutFlagFb5, trackCutFlagFb5, bool);
DECLARE_SOA_COLUMN(DcaXY, dcaXY, float);
DECLARE_SOA_COLUMN(DcaZ, dcaZ, float);
DECLARE_SOA_COLUMN(PassesConfiguredSelection, passesConfiguredSelection, bool);
} // namespace upctrack

DECLARE_SOA_TABLE(UpcTracks, "AOD", "UPCTRACK",
                  upctrack::UpcJetEventId,
                  upctrack::Pt,
                  upctrack::Eta,
                  upctrack::Phi,
                  upctrack::TrackCutFlag,
                  upctrack::TrackCutFlagFb5,
                  upctrack::DcaXY,
                  upctrack::DcaZ,
                  upctrack::PassesConfiguredSelection);
using UpcTrack = UpcTracks::iterator;

namespace upcjettrack
{
DECLARE_SOA_INDEX_COLUMN_FULL(UpcJet, upcJet, int32_t, UpcJets, "");
DECLARE_SOA_INDEX_COLUMN_FULL(UpcJetEvent, upcJetEvent, int32_t, UpcJetEvents, "");
DECLARE_SOA_COLUMN(Pt, pt, float);
DECLARE_SOA_COLUMN(Eta, eta, float);
DECLARE_SOA_COLUMN(Phi, phi, float);
} // namespace upcjettrack

DECLARE_SOA_TABLE(UpcJetTracks, "AOD", "UPCJETTRACK",
                  upcjettrack::UpcJetId,
                  upcjettrack::UpcJetEventId,
                  upcjettrack::Pt,
                  upcjettrack::Eta,
                  upcjettrack::Phi);
using UpcJetTrack = UpcJetTracks::iterator;

// ============================================================
// MCD tables
// ============================================================
namespace upcjeteventmcd
{
DECLARE_SOA_COLUMN(GapSide, gapSide, int);
DECLARE_SOA_COLUMN(PosZ, posZ, float);
DECLARE_SOA_COLUMN(CentFT0M, centFT0M, float);
DECLARE_SOA_COLUMN(EnergyCommonZNA, energyCommonZNA, float);
DECLARE_SOA_COLUMN(EnergyCommonZNC, energyCommonZNC, float);
DECLARE_SOA_COLUMN(TimeZNA, timeZNA, float);
DECLARE_SOA_COLUMN(TimeZNC, timeZNC, float);
DECLARE_SOA_COLUMN(NeutronClass, neutronClass, int);
DECLARE_SOA_COLUMN(IsGapTagged, isGapTagged, bool);
DECLARE_SOA_COLUMN(IsZDCTagged, isZDCTagged, bool);
DECLARE_SOA_COLUMN(CollisionIndex, collisionIndex, int64_t);
} // namespace upcjeteventmcd

DECLARE_SOA_TABLE(UpcJetEventsMCD, "AOD", "UPCJETEVENTMCD",
                  upcjeteventmcd::GapSide,
                  upcjeteventmcd::PosZ,
                  upcjeteventmcd::CentFT0M,
                  upcjeteventmcd::EnergyCommonZNA,
                  upcjeteventmcd::EnergyCommonZNC,
                  upcjeteventmcd::TimeZNA,
                  upcjeteventmcd::TimeZNC,
                  upcjeteventmcd::NeutronClass,
                  upcjeteventmcd::IsGapTagged,
                  upcjeteventmcd::IsZDCTagged,
                  upcjeteventmcd::CollisionIndex);
using UpcJetEventMCD = UpcJetEventsMCD::iterator;

namespace upctrackmcd
{
DECLARE_SOA_INDEX_COLUMN_FULL(UpcJetEventMCD, upcJetEventMCD, int32_t, UpcJetEventsMCD, "");
DECLARE_SOA_COLUMN(Pt, pt, float);
DECLARE_SOA_COLUMN(Eta, eta, float);
DECLARE_SOA_COLUMN(Phi, phi, float);
DECLARE_SOA_COLUMN(TrackCutFlag, trackCutFlag, uint16_t);
DECLARE_SOA_COLUMN(TrackCutFlagFb5, trackCutFlagFb5, bool);
DECLARE_SOA_COLUMN(DcaXY, dcaXY, float);
DECLARE_SOA_COLUMN(DcaZ, dcaZ, float);
DECLARE_SOA_COLUMN(PassesConfiguredSelection, passesConfiguredSelection, bool);
} // namespace upctrackmcd

DECLARE_SOA_TABLE(UpcTracksMCD, "AOD", "UPCTRACKMCD",
                  upctrackmcd::UpcJetEventMCDId,
                  upctrackmcd::Pt,
                  upctrackmcd::Eta,
                  upctrackmcd::Phi,
                  upctrackmcd::TrackCutFlag,
                  upctrackmcd::TrackCutFlagFb5,
                  upctrackmcd::DcaXY,
                  upctrackmcd::DcaZ,
                  upctrackmcd::PassesConfiguredSelection);
using UpcTrackMCD = UpcTracksMCD::iterator;

namespace upcjetmcd
{
DECLARE_SOA_INDEX_COLUMN_FULL(UpcJetEventMCD, upcJetEventMCD, int32_t, UpcJetEventsMCD, "");
DECLARE_SOA_COLUMN(Pt, pt, float);
DECLARE_SOA_COLUMN(Eta, eta, float);
DECLARE_SOA_COLUMN(Phi, phi, float);
DECLARE_SOA_COLUMN(Area, area, float);
DECLARE_SOA_COLUMN(NConstituents, nConstituents, int);
} // namespace upcjetmcd

DECLARE_SOA_TABLE(UpcJetsMCD, "AOD", "UPCJETMCD",
                  upcjetmcd::UpcJetEventMCDId,
                  upcjetmcd::Pt,
                  upcjetmcd::Eta,
                  upcjetmcd::Phi,
                  upcjetmcd::Area,
                  upcjetmcd::NConstituents);
using UpcJetMCD = UpcJetsMCD::iterator;

namespace upcjettrackmcd
{
DECLARE_SOA_INDEX_COLUMN_FULL(UpcJetMCD, upcJetMCD, int32_t, UpcJetsMCD, "");
DECLARE_SOA_COLUMN(Pt, pt, float);
DECLARE_SOA_COLUMN(Eta, eta, float);
DECLARE_SOA_COLUMN(Phi, phi, float);
} // namespace upcjettrackmcd

DECLARE_SOA_TABLE(UpcJetTracksMCD, "AOD", "UPCJETTRACKMCD",
                  upcjettrackmcd::UpcJetMCDId,
                  upcjettrackmcd::Pt,
                  upcjettrackmcd::Eta,
                  upcjettrackmcd::Phi);
using UpcJetTrackMCD = UpcJetTracksMCD::iterator;

// ============================================================
// MCP tables
// ============================================================
namespace upcjeteventmcp
{
DECLARE_SOA_COLUMN(PosZ, posZ, float);
} // namespace upcjeteventmcp

DECLARE_SOA_TABLE(UpcJetEventsMCP, "AOD", "UPCJETEVENTMCP",
                  upcjeteventmcp::PosZ);
using UpcJetEventMCP = UpcJetEventsMCP::iterator;

namespace upctrackmcp
{
DECLARE_SOA_INDEX_COLUMN_FULL(UpcJetEventMCP, upcJetEventMCP, int32_t, UpcJetEventsMCP, "");
DECLARE_SOA_COLUMN(Pt, pt, float);
DECLARE_SOA_COLUMN(Eta, eta, float);
DECLARE_SOA_COLUMN(Phi, phi, float);
} // namespace upctrackmcp

DECLARE_SOA_TABLE(UpcTracksMCP, "AOD", "UPCTRACKMCP",
                  upctrackmcp::UpcJetEventMCPId,
                  upctrackmcp::Pt,
                  upctrackmcp::Eta,
                  upctrackmcp::Phi);
using UpcTrackMCP = UpcTracksMCP::iterator;

namespace upcjetmcp
{
DECLARE_SOA_INDEX_COLUMN_FULL(UpcJetEventMCP, upcJetEventMCP, int32_t, UpcJetEventsMCP, "");
DECLARE_SOA_COLUMN(Pt, pt, float);
DECLARE_SOA_COLUMN(Eta, eta, float);
DECLARE_SOA_COLUMN(Phi, phi, float);
DECLARE_SOA_COLUMN(Area, area, float);
DECLARE_SOA_COLUMN(NConstituents, nConstituents, int);
} // namespace upcjetmcp

DECLARE_SOA_TABLE(UpcJetsMCP, "AOD", "UPCJETMCP",
                  upcjetmcp::UpcJetEventMCPId,
                  upcjetmcp::Pt,
                  upcjetmcp::Eta,
                  upcjetmcp::Phi,
                  upcjetmcp::Area,
                  upcjetmcp::NConstituents);
using UpcJetMCP = UpcJetsMCP::iterator;

namespace upcjettrackmcp
{
DECLARE_SOA_INDEX_COLUMN_FULL(UpcJetMCP, upcJetMCP, int32_t, UpcJetsMCP, "");
DECLARE_SOA_COLUMN(Pt, pt, float);
DECLARE_SOA_COLUMN(Eta, eta, float);
DECLARE_SOA_COLUMN(Phi, phi, float);
} // namespace upcjettrackmcp

DECLARE_SOA_TABLE(UpcJetTracksMCP, "AOD", "UPCJETTRACKMCP",
                  upcjettrackmcp::UpcJetMCPId,
                  upcjettrackmcp::Pt,
                  upcjettrackmcp::Eta,
                  upcjettrackmcp::Phi);
using UpcJetTrackMCP = UpcJetTracksMCP::iterator;

} // namespace o2::aod

/// Stand-alone QA task for validating UPC event tagging for charged-jet studies.
/// The tagging and QA developed here are intended to guide a future integration
/// of the required UPC information into the PWGJE derived-data workflow.
struct JetUpcQa {
  static constexpr int RequiredSingleGapA = 1;
  static constexpr int RequiredSingleGapC = 2;
  static constexpr int RequiredDoubleGap = 3;

  // Output tables
  Produces<aod::UpcJetEvents> upcJetEventTable;
  Produces<aod::UpcJets> upcJetTable;
  Produces<aod::UpcJetTracks> upcJetTrackTable;

  Produces<aod::UpcJetEventsMCD> upcJetEventTableMCD;
  Produces<aod::UpcJetsMCD> upcJetTableMCD;
  Produces<aod::UpcJetTracksMCD> upcJetTrackTableMCD;

  Produces<aod::UpcJetEventsMCP> upcJetEventTableMCP;
  Produces<aod::UpcJetsMCP> upcJetTableMCP;
  Produces<aod::UpcJetTracksMCP> upcJetTrackTableMCP;

  Produces<aod::UpcTracks> upcTrackTable;
  Produces<aod::UpcTracksMCD> upcTrackTableMCD;
  Produces<aod::UpcTracksMCP> upcTrackTableMCP;
  Produces<aod::UpcZdcBCAudits> upcZdcBCAuditTable;
  Produces<aod::UpcPVTOFQAs> upcPVTOFQATable;

  // Type aliases
  using BCsWithSel = soa::Join<aod::BCsWithTimestamps, aod::BcSels, aod::Run3MatchedToBCSparse>;
  using CollisionsData = soa::Join<aod::Collisions, aod::EvSels,
                                   aod::CentFT0Ms, aod::FT0Mults, aod::FV0Mults>;
  using TracksData = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection>;
  using CollisionsMC = soa::Join<aod::Collisions, aod::EvSels,
                                 aod::CentFT0Ms, aod::FT0Mults, aod::FV0Mults>;
  using TracksMC = soa::Join<aod::Tracks, aod::TracksExtra, aod::TracksDCA, aod::TrackSelection>;

  // Preslices
  // Preslice<TracksData> tracksPerCollision = aod::track::collisionId;
  // Preslice<TracksMC> tracksPerCollisionMC = aod::track::collisionId;

  // SGSelector buffers
  std::vector<float> amplitudesFV0;
  std::vector<float> amplitudesFT0A;
  std::vector<float> amplitudesFT0C;
  std::vector<float> amplitudesFDDA;
  std::vector<float> amplitudesFDDC;

  // Configurables
  Configurable<float> cfgFT0AMax{"cfgFT0AMax", 100.f, "FT0A amplitude threshold"};
  Configurable<float> cfgFT0CMax{"cfgFT0CMax", 50.f, "FT0C amplitude threshold"};
  Configurable<float> cfgFV0AMax{"cfgFV0AMax", 100.f, "FV0A amplitude threshold"};
  Configurable<float> cfgFDDAMax{"cfgFDDAMax", -1.f, "FDDA amplitude (-1 = ignore)"};
  Configurable<float> cfgFDDCMax{"cfgFDDCMax", -1.f, "FDDC amplitude (-1 = ignore)"};
  Configurable<float> cfgFITTime{"cfgFITTime", 4.f, "FIT time window (ns)"};
  Configurable<int> cfgMinNBCs{"cfgMinNBCs", 7, "Minimum number of BCs"};
  Configurable<int> cfgNDtcoll{"cfgNDtcoll", 1, "Time resolution multiplier for compatible BCs"};
  Configurable<int> cfgMinNTracks{"cfgMinNTracks", 0, "Min tracks"};
  Configurable<int> cfgMaxNTracks{"cfgMaxNTracks", 100, "Max tracks"};

  Configurable<float> cfgTrackPtMin{"cfgTrackPtMin", 0.15f, "Min track pT (GeV/c)"};
  Configurable<float> cfgTrackPtMax{"cfgTrackPtMax", 100.f, "Max track pT (GeV/c), matching derived-data kinematics"};
  Configurable<float> cfgTrackEtaMax{"cfgTrackEtaMax", 0.9f, "Max track |eta|"};
  Configurable<std::string> cfgTrackSelection{"cfgTrackSelection", "derivedDataSelection", "Reconstructed-track selection: derivedDataSelection, derivedQualityTracksWDCA, kinematicsOnly, globalTracks, or udDefault"};
  Configurable<float> cfgDerivedTrackDCAZMax{"cfgDerivedTrackDCAZMax", 0.2f, "Maximum |DCAz| for the derived-data QualityTracksWDCA selection (cm)"};
  Configurable<float> cfgVertexZCut{"cfgVertexZCut", 10.f, "Maximum absolute collision vertex z (cm)"};
  Configurable<float> cfgTrackDCAZMax{"cfgTrackDCAZMax", 2.f, "Maximum |DCAz| for udDefault track selection (cm)"};
  Configurable<float> cfgTrackDCAXYMax{"cfgTrackDCAXYMax", 0.f, "Maximum |DCAxy| for udDefault (cm); 0 uses the pT-dependent UD cut"};
  Configurable<float> cfgTrackTPCChi2NClMax{"cfgTrackTPCChi2NClMax", 4.f, "Maximum TPC chi2 per cluster for udDefault"};
  Configurable<int> cfgTrackTPCNClsFindableMin{"cfgTrackTPCNClsFindableMin", 70, "Minimum findable TPC clusters for udDefault"};
  Configurable<float> cfgTrackITSChi2NClMax{"cfgTrackITSChi2NClMax", 36.f, "Maximum ITS chi2 per cluster for udDefault"};
  Configurable<float> cfgJetR{"cfgJetR", 0.4f, "Jet radius"};
  Configurable<float> cfgJetPtMin{"cfgJetPtMin", 5.0f, "Min jet pT (GeV/c)"};
  Configurable<float> cfgJetEtaMax{"cfgJetEtaMax", 0.5f, "Max jet |eta|"};
  Configurable<float> cfgZDCEnergyCut{"cfgZDCEnergyCut", 10.f, "ZDC common energy threshold for Xn tagging"};
  Configurable<float> cfgZDCTimeCut{"cfgZDCTimeCut", 2.f, "ZDC time window for Xn tagging (ns)"};
  Configurable<bool> cfgWriteZDCBCAudit{"cfgWriteZDCBCAudit", false, "Write existing selected-BC lookup and acceptance provenance"};
  Configurable<bool> cfgWritePVTOFQA{"cfgWritePVTOFQA", false, "Record timing and jet QA for both PV TOF match groups"};
  Configurable<bool> cfgUseGapTagging{"cfgUseGapTagging", true, "Require SGSelector gap tag for event selection"};
  Configurable<bool> cfgUseZDCTagging{"cfgUseZDCTagging", false, "Require ZDC neutron tag for event selection"};
  Configurable<bool> cfgRequireVertexTOFMatched{"cfgRequireVertexTOFMatched", false, "Require at least one PV contributor matched to TOF"};
  Configurable<int> cfgRequiredGapSide{"cfgRequiredGapSide", 0, "Required gap side when gap tagging is enabled (0 = any selected gap, 1 = SingleGapA, 2 = SingleGapC, 3 = DoubleGap)"};
  Configurable<int> cfgRequiredNeutronClass{"cfgRequiredNeutronClass", 0, "Required neutron class when ZDC tagging is enabled (0 = any valid class, 1 = XnXn, 2 = Xn0n, 3 = 0nXn, 4 = 0n0n)"};

  struct ZDCTagInfo {
    float energyCommonZNA = -999.f;
    float energyCommonZNC = -999.f;
    float timeZNA = -999.f;
    float timeZNC = -999.f;
    int neutronClass = 0;
    bool hasRecord = false;
    bool energyPresentA = false;
    bool energyPresentC = false;
    bool timePresentA = false;
    bool timePresentC = false;
  };

  struct GapSelectionInfo {
    int gapSide = o2::aod::sgselector::NoGap;
    ZDCTagInfo zdc;
    int64_t originalGlobalBC = -1;
    int64_t foundGlobalBC = -1;
    int64_t selectedGlobalBC = -1;
    bool hasSelectedBC = false;
  };

  SGSelector sgSelector;
  SGCutParHolder sgCuts;

  HistogramRegistry registry{"registry"};
  enum class TrackSelectionMode {
    DerivedDataSelection,
    DerivedQualityTracksWDCA,
    KinematicsOnly,
    GlobalTracks,
    UDDefault
  };
  TrackSelectionMode trackSelectionMode = TrackSelectionMode::DerivedDataSelection;

  // Init
  void init(InitContext&)
  {
    if (cfgTrackSelection.value == "derivedDataSelection") {
      trackSelectionMode = TrackSelectionMode::DerivedDataSelection;
    } else if (cfgTrackSelection.value == "derivedQualityTracksWDCA") {
      trackSelectionMode = TrackSelectionMode::DerivedQualityTracksWDCA;
    } else if (cfgTrackSelection.value == "kinematicsOnly") {
      trackSelectionMode = TrackSelectionMode::KinematicsOnly;
    } else if (cfgTrackSelection.value == "globalTracks") {
      trackSelectionMode = TrackSelectionMode::GlobalTracks;
    } else if (cfgTrackSelection.value == "udDefault") {
      trackSelectionMode = TrackSelectionMode::UDDefault;
    } else {
      LOGP(fatal, "Unknown cfgTrackSelection '{}'. Choose derivedDataSelection, derivedQualityTracksWDCA, kinematicsOnly, globalTracks, or udDefault.", cfgTrackSelection.value);
    }

    sgCuts.SetNDtcoll(cfgNDtcoll);
    sgCuts.SetMinNBCs(cfgMinNBCs);
    sgCuts.SetNTracks(cfgMinNTracks, cfgMaxNTracks);
    sgCuts.SetMaxFITtime(cfgFITTime);
    sgCuts.SetFITAmpLimits({cfgFV0AMax, cfgFT0AMax, cfgFT0CMax, cfgFDDAMax, cfgFDDCMax});

    // Event-level QA only
    registry.add("hGapSide", "Gap Side (Data);Gap Side;Counts", {HistType::kTH1F, {{6, -1.5, 4.5}}});
    registry.add("hGapSideMCD", "Gap Side (MCD);Gap Side;Counts", {HistType::kTH1F, {{6, -1.5, 4.5}}});

    registry.add("hPosZ", "Vertex Z (Data);z (cm);Counts", {HistType::kTH1F, {{100, -15., 15.}}});
    registry.add("hPosZMCD", "Vertex Z (MCD);z (cm);Counts", {HistType::kTH1F, {{100, -15., 15.}}});
    registry.add("hPosZMCP", "Vertex Z (MCP);z (cm);Counts", {HistType::kTH1F, {{100, -15., 15.}}});

    registry.add("hCentralityFT0M", "Centrality FT0M (Data);Cent;Counts", {HistType::kTH1F, {{100, 0., 100.}}});
    registry.add("hCentMCD", "Centrality FT0M (MCD);Cent;Counts", {HistType::kTH1F, {{100, 0., 100.}}});

    registry.add("hMCDFoundBC", "MCD has_foundBC;0=false 1=true;Counts", {HistType::kTH1F, {{2, -0.5, 1.5}}});
    registry.add("hMCPNCharged", "MCP N charged primaries;N;Counts", {HistType::kTH1F, {{200, -0.5, 199.5}}});

    registry.add("hZNAEnergy", "ZNA common energy (Data);E;Counts", {HistType::kTH1F, {{400, -10., 390.}}});
    registry.add("hZNCEnergy", "ZNC common energy (Data);E;Counts", {HistType::kTH1F, {{400, -10., 390.}}});
    registry.add("hZNATime", "ZNA time (Data);t (ns);Counts", {HistType::kTH1F, {{200, -20., 20.}}});
    registry.add("hZNCTime", "ZNC time (Data);t (ns);Counts", {HistType::kTH1F, {{200, -20., 20.}}});
    registry.add("hNeutronClass", "Neutron class (Data);class;Counts", {HistType::kTH1F, {{5, -0.5, 4.5}}});
    registry.add("hZNAEnergyMCD", "ZNA common energy (MCD);E;Counts", {HistType::kTH1F, {{400, -10., 390.}}});
    registry.add("hZNCEnergyMCD", "ZNC common energy (MCD);E;Counts", {HistType::kTH1F, {{400, -10., 390.}}});
    registry.add("hZNATimeMCD", "ZNA time (MCD);t (ns);Counts", {HistType::kTH1F, {{200, -20., 20.}}});
    registry.add("hZNCTimeMCD", "ZNC time (MCD);t (ns);Counts", {HistType::kTH1F, {{200, -20., 20.}}});
    registry.add("hNeutronClassMCD", "Neutron class (MCD);class;Counts", {HistType::kTH1F, {{5, -0.5, 4.5}}});
    registry.add("hSelectionBits", "Selection bits (Data);0 all 1 gap 2 zdc 3 accepted;Counts", {HistType::kTH1F, {{4, -0.5, 3.5}}});
    registry.add("hSelectionBitsMCD", "Selection bits (MCD);0 all 1 gap 2 zdc 3 accepted;Counts", {HistType::kTH1F, {{4, -0.5, 3.5}}});

    if (cfgWritePVTOFQA) {
      const AxisSpec tofGroups{2, -0.5, 1.5, "TOF-matched PV tracks (0: none, 1: at least one)"};
      const AxisSpec timeResolution{1000, 0., 1000., "Collision time resolution (ns)"};
      const AxisSpec jetPt{200, 0., 200., "Jet pT (GeV/c)"};
      registry.add("hCollisionTimeResByPVTOF", "Reconstructed collision time resolution (Data)", HistType::kTH2F, {timeResolution, tofGroups});
      registry.add("hCollisionTimeResByPVTOFMCD", "Reconstructed collision time resolution (MCD)", HistType::kTH2F, {timeResolution, tofGroups});
      registry.add("hAcceptedCollisionsByPVTOF", "Accepted collisions (Data)", HistType::kTH1F, {tofGroups});
      registry.add("hAcceptedCollisionsByPVTOFMCD", "Accepted collisions (MCD)", HistType::kTH1F, {tofGroups});
      registry.add("hJetPtByPVTOF", "Charged jets by collision PV TOF group (Data)", HistType::kTH2F, {jetPt, tofGroups});
      registry.add("hJetPtByPVTOFMCD", "Charged jets by collision PV TOF group (MCD)", HistType::kTH2F, {jetPt, tofGroups});
    }
  }

  template <typename TTrack>
  bool passesTrackKinematics(TTrack const& track) const
  {
    return std::abs(track.eta()) <= cfgTrackEtaMax.value &&
           track.pt() >= cfgTrackPtMin.value &&
           track.pt() <= cfgTrackPtMax.value;
  }

  template <typename TTrack>
  bool isSelectedTrack(TTrack const& track) const
  {
    if (!passesTrackKinematics(track)) {
      return false;
    }
    if (trackSelectionMode == TrackSelectionMode::DerivedQualityTracksWDCA) {
      // Mirror JetDerivedDataUtilities::setTrackSelectionBit(...): QualityTracksWDCA.
      return track.isQualityTrack() && std::abs(track.dcaZ()) < cfgDerivedTrackDCAZMax.value;
    }
    if (trackSelectionMode == TrackSelectionMode::DerivedDataSelection) {
      // Match the derived-data writer: retain tracks passing any stored selection bit
      // (global, quality, or hybrid). QualityTracksWDCA is a subset of QualityTracks.
      return track.isGlobalTrackWoPtEta() || track.isQualityTrack() || track.trackCutFlagFb5();
    }
    if (trackSelectionMode == TrackSelectionMode::KinematicsOnly) {
      return true;
    }
    if (trackSelectionMode == TrackSelectionMode::GlobalTracks) {
      return track.isGlobalTrack();
    }
    if (!track.isPVContributor()) {
      return false;
    }
    if (std::abs(track.dcaZ()) > cfgTrackDCAZMax.value) {
      return false;
    }
    float maxDCAxy = cfgTrackDCAXYMax.value;
    if (maxDCAxy <= 0.f) {
      maxDCAxy = 0.0105f + 0.035f / std::pow(track.pt(), 1.1f);
    }
    if (std::abs(track.dcaXY()) > maxDCAxy) {
      return false;
    }
    if (track.tpcChi2NCl() > cfgTrackTPCChi2NClMax.value || track.tpcNClsFindable() < cfgTrackTPCNClsFindableMin.value) {
      return false;
    }
    if (track.itsChi2NCl() > cfgTrackITSChi2NClMax.value) {
      return false;
    }
    return true;
  }

  // Helper: event tagging and selection
  bool isSelectedGap(int gapSide) const
  {
    if (cfgRequiredGapSide.value == RequiredSingleGapA) {
      return gapSide == o2::aod::sgselector::SingleGapA;
    }
    if (cfgRequiredGapSide.value == RequiredSingleGapC) {
      return gapSide == o2::aod::sgselector::SingleGapC;
    }
    if (cfgRequiredGapSide.value == RequiredDoubleGap) {
      return gapSide == o2::aod::sgselector::DoubleGap;
    }
    return gapSide == o2::aod::sgselector::SingleGapA ||
           gapSide == o2::aod::sgselector::SingleGapC ||
           gapSide == o2::aod::sgselector::DoubleGap;
  }

  int getNeutronClass(ZDCTagInfo const& zdc)
  {
    if (zdc.energyCommonZNA < 0.f || zdc.energyCommonZNC < 0.f) {
      return 0;
    }

    bool aXn = zdc.energyCommonZNA > cfgZDCEnergyCut && std::abs(zdc.timeZNA) < cfgZDCTimeCut;
    bool cXn = zdc.energyCommonZNC > cfgZDCEnergyCut && std::abs(zdc.timeZNC) < cfgZDCTimeCut;
    bool a0n = zdc.energyCommonZNA <= cfgZDCEnergyCut;
    bool c0n = zdc.energyCommonZNC <= cfgZDCEnergyCut;

    if (aXn && cXn) {
      return 1; // XnXn
    }
    if (aXn && c0n) {
      return 2; // Xn0n
    }
    if (a0n && cXn) {
      return 3; // 0nXn
    }
    if (a0n && c0n) {
      return 4; // 0n0n
    }
    return 0;
  }

  bool isSelectedZDC(ZDCTagInfo const& zdc) const
  {
    if (cfgRequiredNeutronClass.value > 0) {
      return zdc.neutronClass == cfgRequiredNeutronClass.value;
    }
    return zdc.neutronClass > 0;
  }

  template <typename TCollision>
  bool isAcceptedEvent(TCollision const& collision, bool isGapTagged, bool isZDCTagged) const
  {
    return std::abs(collision.posZ()) <= cfgVertexZCut.value &&
           (!cfgUseGapTagging.value || isGapTagged) &&
           (!cfgUseZDCTagging.value || isZDCTagged) &&
           (!cfgRequireVertexTOFMatched.value || collision.selection_bit(aod::evsel::kIsVertexTOFmatched));
  }

  void fillSelectionBits(bool isMCD, bool isGapTagged, bool isZDCTagged, bool isAccepted)
  {
    if (isMCD) {
      registry.fill(HIST("hSelectionBitsMCD"), 0);
      if (isGapTagged) {
        registry.fill(HIST("hSelectionBitsMCD"), 1);
      }
      if (isZDCTagged) {
        registry.fill(HIST("hSelectionBitsMCD"), 2);
      }
      if (isAccepted) {
        registry.fill(HIST("hSelectionBitsMCD"), 3);
      }
      return;
    }

    registry.fill(HIST("hSelectionBits"), 0);
    if (isGapTagged) {
      registry.fill(HIST("hSelectionBits"), 1);
    }
    if (isZDCTagged) {
      registry.fill(HIST("hSelectionBits"), 2);
    }
    if (isAccepted) {
      registry.fill(HIST("hSelectionBits"), 3);
    }
  }

  template <typename TBC>
  ZDCTagInfo getZDCTagInfo(TBC const& bc)
  {
    ZDCTagInfo zdcInfo;
    if (!bc.has_zdc()) {
      return zdcInfo;
    }

    auto const& zdc = bc.zdc();
    zdcInfo.energyCommonZNA = zdc.energyCommonZNA();
    zdcInfo.energyCommonZNC = zdc.energyCommonZNC();
    zdcInfo.timeZNA = zdc.timeZNA();
    zdcInfo.timeZNC = zdc.timeZNC();
    zdcInfo.hasRecord = true;
    zdcInfo.energyPresentA = std::isfinite(zdcInfo.energyCommonZNA);
    zdcInfo.energyPresentC = std::isfinite(zdcInfo.energyCommonZNC);
    zdcInfo.timePresentA = std::isfinite(zdcInfo.timeZNA);
    zdcInfo.timePresentC = std::isfinite(zdcInfo.timeZNC);
    zdcInfo.neutronClass = getNeutronClass(zdcInfo);
    return zdcInfo;
  }

  template <typename TCollision, typename TBCs>
  GapSelectionInfo getGapSide(TCollision const& collision, TBCs const& bcs)
  {
    amplitudesFV0.clear();
    amplitudesFT0A.clear();
    amplitudesFT0C.clear();
    amplitudesFDDA.clear();
    amplitudesFDDC.clear();

    GapSelectionInfo selection;

    if (cfgWriteZDCBCAudit && collision.bcId() >= 0) {
      selection.originalGlobalBC = collision.template bc_as<BCsWithSel>().globalBC();
    }

    if (!collision.has_foundBC()) {
      return selection;
    }

    auto const bc = collision.template foundBC_as<BCsWithSel>();
    if (cfgWriteZDCBCAudit) {
      selection.foundGlobalBC = bc.globalBC();
    }
    auto const bcRange = udhelpers::compatibleBCs(collision, sgCuts.NDtcoll(), bcs, sgCuts.minNBCs());

    auto const result = sgSelector.IsSelected(sgCuts, collision, bcRange, bc,
                                              &amplitudesFV0, &amplitudesFT0A, &amplitudesFT0C,
                                              &amplitudesFDDA, &amplitudesFDDC);

    selection.gapSide = result.value;
    if (result.bc) {
      selection.zdc = getZDCTagInfo(*result.bc);
      if (cfgWriteZDCBCAudit) {
        selection.selectedGlobalBC = result.bc->globalBC();
        selection.hasSelectedBC = true;
      }
    }

    if (!isSelectedGap(selection.gapSide)) {
      amplitudesFV0.clear();
      amplitudesFT0A.clear();
      amplitudesFT0C.clear();
      amplitudesFDDA.clear();
      amplitudesFDDC.clear();
    }

    return selection;
  }

  template <typename TCollision>
  void writeZDCBCAudit(TCollision const& collision, GapSelectionInfo const& selection, bool isMC, bool accepted)
  {
    if (!cfgWriteZDCBCAudit) {
      return;
    }
    auto const& zdc = selection.zdc;
    upcZdcBCAuditTable(collision.globalIndex(), isMC,
                       selection.originalGlobalBC, selection.foundGlobalBC,
                       selection.selectedGlobalBC, selection.hasSelectedBC,
                       zdc.hasRecord, zdc.energyPresentA, zdc.energyPresentC,
                       zdc.timePresentA, zdc.timePresentC, selection.gapSide,
                       collision.posZ(), zdc.energyCommonZNA, zdc.energyCommonZNC,
                       zdc.timeZNA, zdc.timeZNC, accepted);
  }

  template <bool IsMC, typename TCollision, typename TTracks>
  int fillPVTOFQA(TCollision const& collision, TTracks const& tracks, bool accepted)
  {
    if (!cfgWritePVTOFQA) {
      return 0;
    }

    int numPVTOF = 0;
    for (auto const& track : tracks) {
      if (track.collisionId() == collision.globalIndex() && track.isPVContributor() && track.hasTOF()) {
        ++numPVTOF;
      }
    }
    const int group = numPVTOF > 0;
    const auto timeRes = collision.collisionTimeRes();
    const bool vertexTOFMatched = collision.selection_bit(aod::evsel::kIsVertexTOFmatched);
    upcPVTOFQATable(collision.globalIndex(), IsMC, collision.numContrib(), numPVTOF,
                    timeRes, vertexTOFMatched, accepted);

    const bool hasValidTimeRes = std::isfinite(timeRes) && timeRes >= 0.f;
    if constexpr (IsMC) {
      if (hasValidTimeRes) {
        registry.fill(HIST("hCollisionTimeResByPVTOFMCD"), timeRes, group);
      }
      if (accepted) {
        registry.fill(HIST("hAcceptedCollisionsByPVTOFMCD"), group);
      }
    } else {
      if (hasValidTimeRes) {
        registry.fill(HIST("hCollisionTimeResByPVTOF"), timeRes, group);
      }
      if (accepted) {
        registry.fill(HIST("hAcceptedCollisionsByPVTOF"), group);
      }
    }
    return group;
  }

  // Helper: jet finding for detector-level tracks
  template <typename TTracks, typename TJetTable, typename TTrkTable>
  void runJetFindingDet(TTracks const& tracks,
                        int evtIdx,
                        TJetTable& jetTable,
                        TTrkTable& trkTable)
  {
    std::vector<fastjet::PseudoJet> fjInput;
    fjInput.reserve(tracks.size());

    for (auto const& t : tracks) {
      if (!isSelectedTrack(t)) {
        continue;
      }

      fastjet::PseudoJet p;
      p.reset_PtYPhiM(t.pt(), t.eta(), t.phi(), o2::constants::physics::MassPiPlus);
      fjInput.push_back(p);
    }

    if (fjInput.empty()) {
      return;
    }

    fastjet::JetDefinition jetDef(fastjet::antikt_algorithm, cfgJetR);
    fastjet::AreaDefinition areaDef(fastjet::active_area_explicit_ghosts,
                                    fastjet::GhostedAreaSpec(cfgTrackEtaMax + cfgJetR));
    fastjet::ClusterSequenceArea cs(fjInput, jetDef, areaDef);
    auto jets = fastjet::sorted_by_pt(cs.inclusive_jets(cfgJetPtMin));

    for (auto const& jet : jets) {
      if (std::abs(jet.eta()) > cfgJetEtaMax) {
        continue;
      }

      auto constituents = jet.constituents();
      jetTable(evtIdx, jet.pt(), jet.eta(), jet.phi_std(),
               jet.area(), static_cast<int>(constituents.size()));
      int jetIdx = jetTable.lastIndex();

      for (auto const& c : constituents) {
        trkTable(jetIdx, c.pt(), c.eta(), c.phi_std());
      }
    }
  }

  // Helper: jet finding for particle-level MC
  template <typename TJetTable, typename TTrkTable>
  void runJetFindingMCP(aod::McParticles const& particles,
                        int evtIdx,
                        TJetTable& jetTable,
                        TTrkTable& trkTable)
  {
    std::vector<fastjet::PseudoJet> fjInput;
    int nCharged = 0;

    for (auto const& p : particles) {
      if (!p.isPhysicalPrimary()) {
        continue;
      }
      if (std::abs(p.eta()) > cfgTrackEtaMax) {
        continue;
      }
      if (p.pt() < cfgTrackPtMin) {
        continue;
      }

      auto pdg = std::abs(p.pdgCode());
      bool charged = (pdg == kPiPlus || pdg == kKPlus || pdg == kProton || pdg == kElectron || pdg == kMuonMinus);
      if (!charged) {
        continue;
      }

      fastjet::PseudoJet fpp;
      fpp.reset_PtYPhiM(p.pt(), p.eta(), p.phi(), o2::constants::physics::MassPiPlus);
      fjInput.push_back(fpp);
      ++nCharged;
    }

    registry.fill(HIST("hMCPNCharged"), nCharged);

    if (fjInput.empty()) {
      return;
    }

    fastjet::JetDefinition jetDef(fastjet::antikt_algorithm, cfgJetR);
    fastjet::AreaDefinition areaDef(fastjet::active_area_explicit_ghosts,
                                    fastjet::GhostedAreaSpec(cfgTrackEtaMax + cfgJetR));
    fastjet::ClusterSequenceArea cs(fjInput, jetDef, areaDef);
    auto jets = fastjet::sorted_by_pt(cs.inclusive_jets(cfgJetPtMin));

    for (auto const& jet : jets) {
      if (std::abs(jet.eta()) > cfgJetEtaMax) {
        continue;
      }

      auto constituents = jet.constituents();
      jetTable(evtIdx, jet.pt(), jet.eta(), jet.phi_std(),
               jet.area(), static_cast<int>(constituents.size()));
      int jetIdx = jetTable.lastIndex();

      for (auto const& c : constituents) {
        trkTable(jetIdx, c.pt(), c.eta(), c.phi_std());
      }
    }
  }

  template <typename TTracks, typename TTrackTable>
  void fillEventTracksDet(TTracks const& tracks, int evtIdx, TTrackTable& trackTable)
  {
    int nAll = 0;
    int nFilled = 0;
    for (auto const& t : tracks) {
      ++nAll;
      if (!isSelectedTrack(t))
        continue;
      trackTable(evtIdx, t.pt(), t.eta(), t.phi());
      ++nFilled;
    }
    LOGP(info, "fillEventTracksDet: evtIdx={} nAll={} nFilled={}", evtIdx, nAll, nFilled);
  }

  template <typename TTrackTable>
  void fillEventTracksMCP(aod::McParticles const& particles, int evtIdx, TTrackTable& trackTable)
  {
    for (auto const& p : particles) {
      if (!p.isPhysicalPrimary())
        continue;
      if (std::abs(p.eta()) > cfgTrackEtaMax)
        continue;
      if (p.pt() < cfgTrackPtMin)
        continue;

      auto pdg = std::abs(p.pdgCode());
      bool charged = (pdg == kPiPlus || pdg == kKPlus || pdg == kProton ||
                      pdg == kElectron || pdg == kMuonMinus);
      if (!charged)
        continue;

      trackTable(evtIdx, p.pt(), p.eta(), p.phi());
    }
  }

  // Process: Data
  void processData(CollisionsData::iterator const& collision,
                   BCsWithSel const& bcs,
                   aod::Zdcs const&,
                   aod::FT0s const&, aod::FV0As const&, aod::FDDs const&,
                   TracksData const& tracks)
  {
    auto gapInfo = getGapSide(collision, bcs);
    int gapSide = gapInfo.gapSide;
    bool isGapTagged = isSelectedGap(gapSide);
    bool isZDCTagged = isSelectedZDC(gapInfo.zdc);
    bool isAccepted = isAcceptedEvent(collision, isGapTagged, isZDCTagged);
    writeZDCBCAudit(collision, gapInfo, false, isAccepted);
    const int pvTOFGroup = fillPVTOFQA<false>(collision, tracks, isAccepted);
    registry.fill(HIST("hGapSide"), gapSide);
    registry.fill(HIST("hZNAEnergy"), gapInfo.zdc.energyCommonZNA);
    registry.fill(HIST("hZNCEnergy"), gapInfo.zdc.energyCommonZNC);
    registry.fill(HIST("hZNATime"), gapInfo.zdc.timeZNA);
    registry.fill(HIST("hZNCTime"), gapInfo.zdc.timeZNC);
    registry.fill(HIST("hNeutronClass"), gapInfo.zdc.neutronClass);
    fillSelectionBits(false, isGapTagged, isZDCTagged, isAccepted);

    if (!isAccepted) {
      return;
    }

    registry.fill(HIST("hPosZ"), collision.posZ());
    registry.fill(HIST("hCentralityFT0M"), collision.centFT0M());

    upcJetEventTable(gapSide,
                     collision.posZ(),
                     collision.centFT0M(),
                     gapInfo.zdc.energyCommonZNA,
                     gapInfo.zdc.energyCommonZNC,
                     gapInfo.zdc.timeZNA,
                     gapInfo.zdc.timeZNC,
                     gapInfo.zdc.neutronClass,
                     isGapTagged,
                     isZDCTagged,
                     collision.globalIndex());
    // This is the row index in our output event table, not the input collision index.
    int evtIdx = upcJetEventTable.lastIndex();

    std::vector<fastjet::PseudoJet> fjInput;
    fjInput.reserve(256);

    for (auto const& t : tracks) {
      if (t.collisionId() != collision.globalIndex()) {
        continue;
      }
      if (!passesTrackKinematics(t)) {
        continue;
      }
      bool passesConfiguredSelection = isSelectedTrack(t);

      // Store all kinematically accepted candidates and the current decision so
      // alternate track selections can be reproduced from the output table.
      upcTrackTable(evtIdx, t.pt(), t.eta(), t.phi(), t.trackCutFlag(), t.trackCutFlagFb5(), t.dcaXY(), t.dcaZ(), passesConfiguredSelection);
      if (!passesConfiguredSelection) {
        continue;
      }

      // jet finding input
      fastjet::PseudoJet p;
      p.reset_PtYPhiM(t.pt(), t.eta(), t.phi(), o2::constants::physics::MassPiPlus);
      fjInput.push_back(p);
    }

    if (fjInput.empty()) {
      return;
    }

    fastjet::JetDefinition jetDef(fastjet::antikt_algorithm, cfgJetR);
    fastjet::AreaDefinition areaDef(
      fastjet::active_area_explicit_ghosts,
      fastjet::GhostedAreaSpec(cfgTrackEtaMax + cfgJetR));

    fastjet::ClusterSequenceArea cs(fjInput, jetDef, areaDef);
    auto jets = fastjet::sorted_by_pt(cs.inclusive_jets(cfgJetPtMin));

    for (auto const& jet : jets) {
      if (std::abs(jet.eta()) > cfgJetEtaMax) {
        continue;
      }

      auto constituents = jet.constituents();

      upcJetTable(evtIdx,
                  jet.pt(),
                  jet.eta(),
                  jet.phi_std(),
                  jet.area(),
                  static_cast<int>(constituents.size()));

      if (cfgWritePVTOFQA) {
        registry.fill(HIST("hJetPtByPVTOF"), jet.pt(), pvTOFGroup);
      }
      int jetIdx = upcJetTable.lastIndex();

      for (auto const& c : constituents) {
        upcJetTrackTable(jetIdx, evtIdx, c.pt(), c.eta(), c.phi_std());
      }
    }
  }
  PROCESS_SWITCH(JetUpcQa, processData, "Process real data", false);
  // Process: MCD
  void processMCD(CollisionsMC::iterator const& collision,
                  BCsWithSel const& bcs,
                  aod::Zdcs const&,
                  aod::FT0s const&, aod::FV0As const&, aod::FDDs const&,
                  TracksMC const& tracks)
  {
    registry.fill(HIST("hMCDFoundBC"), collision.has_foundBC() ? 1 : 0);

    auto gapInfo = getGapSide(collision, bcs);
    int gapSide = gapInfo.gapSide;
    bool isGapTagged = isSelectedGap(gapSide);
    bool isZDCTagged = isSelectedZDC(gapInfo.zdc);
    bool isAccepted = isAcceptedEvent(collision, isGapTagged, isZDCTagged);
    writeZDCBCAudit(collision, gapInfo, true, isAccepted);
    const int pvTOFGroup = fillPVTOFQA<true>(collision, tracks, isAccepted);
    registry.fill(HIST("hGapSideMCD"), gapSide);
    registry.fill(HIST("hZNAEnergyMCD"), gapInfo.zdc.energyCommonZNA);
    registry.fill(HIST("hZNCEnergyMCD"), gapInfo.zdc.energyCommonZNC);
    registry.fill(HIST("hZNATimeMCD"), gapInfo.zdc.timeZNA);
    registry.fill(HIST("hZNCTimeMCD"), gapInfo.zdc.timeZNC);
    registry.fill(HIST("hNeutronClassMCD"), gapInfo.zdc.neutronClass);
    fillSelectionBits(true, isGapTagged, isZDCTagged, isAccepted);

    if (!isAccepted) {
      return;
    }

    registry.fill(HIST("hPosZMCD"), collision.posZ());
    registry.fill(HIST("hCentMCD"), collision.centFT0M());

    upcJetEventTableMCD(gapSide,
                        collision.posZ(),
                        collision.centFT0M(),
                        gapInfo.zdc.energyCommonZNA,
                        gapInfo.zdc.energyCommonZNC,
                        gapInfo.zdc.timeZNA,
                        gapInfo.zdc.timeZNC,
                        gapInfo.zdc.neutronClass,
                        isGapTagged,
                        isZDCTagged,
                        collision.globalIndex());
    int evtIdx = upcJetEventTableMCD.lastIndex();

    std::vector<fastjet::PseudoJet> fjInput;
    fjInput.reserve(256);

    for (auto const& t : tracks) {
      if (t.collisionId() != collision.globalIndex()) {
        continue;
      }
      if (!passesTrackKinematics(t)) {
        continue;
      }
      bool passesConfiguredSelection = isSelectedTrack(t);

      upcTrackTableMCD(evtIdx, t.pt(), t.eta(), t.phi(), t.trackCutFlag(), t.trackCutFlagFb5(), t.dcaXY(), t.dcaZ(), passesConfiguredSelection);
      if (!passesConfiguredSelection) {
        continue;
      }

      fastjet::PseudoJet p;
      p.reset_PtYPhiM(t.pt(), t.eta(), t.phi(), o2::constants::physics::MassPiPlus);
      fjInput.push_back(p);
    }

    if (fjInput.empty()) {
      return;
    }

    fastjet::JetDefinition jetDef(fastjet::antikt_algorithm, cfgJetR);
    fastjet::AreaDefinition areaDef(
      fastjet::active_area_explicit_ghosts,
      fastjet::GhostedAreaSpec(cfgTrackEtaMax + cfgJetR));

    fastjet::ClusterSequenceArea cs(fjInput, jetDef, areaDef);
    auto jets = fastjet::sorted_by_pt(cs.inclusive_jets(cfgJetPtMin));

    for (auto const& jet : jets) {
      if (std::abs(jet.eta()) > cfgJetEtaMax) {
        continue;
      }

      auto constituents = jet.constituents();

      upcJetTableMCD(evtIdx,
                     jet.pt(),
                     jet.eta(),
                     jet.phi_std(),
                     jet.area(),
                     static_cast<int>(constituents.size()));

      if (cfgWritePVTOFQA) {
        registry.fill(HIST("hJetPtByPVTOFMCD"), jet.pt(), pvTOFGroup);
      }
      int jetIdx = upcJetTableMCD.lastIndex();

      for (auto const& c : constituents) {
        upcJetTrackTableMCD(jetIdx, c.pt(), c.eta(), c.phi_std());
      }
    }
  }
  PROCESS_SWITCH(JetUpcQa, processMCD, "Process MC detector level", true);

  // Process: MCP
  void processMCP(aod::McCollision const& mcCollision,
                  aod::McParticles const& particles)
  {
    registry.fill(HIST("hPosZMCP"), mcCollision.posZ());

    upcJetEventTableMCP(mcCollision.posZ());
    int evtIdx = upcJetEventTableMCP.lastIndex();
    fillEventTracksMCP(particles, evtIdx, upcTrackTableMCP);
    runJetFindingMCP(particles, evtIdx, upcJetTableMCP, upcJetTrackTableMCP);
  }
  PROCESS_SWITCH(JetUpcQa, processMCP, "Process MC particle level", true);
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<JetUpcQa>(cfgc)};
}
