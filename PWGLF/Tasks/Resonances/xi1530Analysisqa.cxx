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

/// \file xi1530Analysisqa.cxx
/// \brief Reconstruction of Xi* resonance.
///
/// \author Min-jae Kim <minjae.kim@cern.ch>, Bong-Hwi Lim <bong-hwi.lim@cern.ch>

#include "PWGLF/DataModel/LFResonanceTables.h"

#include "Common/Core/RecoDecay.h"

#include <CommonConstants/MathConstants.h>
#include <CommonConstants/PhysicsConstants.h>
#include <Framework/ASoA.h>
#include <Framework/AnalysisDataModel.h>
#include <Framework/AnalysisTask.h>
#include <Framework/BinningPolicy.h>
#include <Framework/Configurable.h>
#include <Framework/GroupedCombinations.h>
#include <Framework/HistogramRegistry.h>
#include <Framework/HistogramSpec.h>
#include <Framework/InitContext.h>
#include <Framework/Logger.h>
#include <Framework/OutputObjHeader.h>
#include <Framework/SliceCache.h>
#include <Framework/runDataProcessing.h>
#include <SimulationDataFormat/MCGenProperties.h>

#include <Math/GenVector/RotationZ.h>
#include <Math/Vector4D.h> // IWYU pragma: keep (do not replace with Math/Vector4Dfwd.h)
#include <Math/Vector4Dfwd.h>
#include <TH1.h>
#include <TPDGCode.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <map>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_set>
#include <utility>
#include <vector>

using namespace o2;
using namespace o2::framework;
using namespace o2::framework::expressions;
using namespace o2::soa;
using namespace o2::constants::physics;
using LorentzVectorPtEtaPhiMass = ROOT::Math::PtEtaPhiMVector;
using LorentzVectorSetXYZM = ROOT::Math::LorentzVector<ROOT::Math::PxPyPzM4D<float>>;

struct Xi1530Analysisqa {
  static constexpr int XiStar = 3324;

  // Module-initializer tables; full tracks and cascades retain their schema.
  using ResoCollisions = aod::ResoCollisions_001;
  // Read original IDs only; no track_as() or original AO2D is needed here.
  using ResoTracks = soa::Join<aod::ResoTracks, aod::ResoTrackTracks>;
  using ResoMicroTracks = aod::ResoMicroTracks_001;
  using ResoMCCols = soa::Join<ResoCollisions, aod::ResoMCCollisions_001>;
  using TaggedParents = soa::Join<aod::ResoMCParents_001, aod::ResoMCParentOrigins>;
  using MCCascades = soa::Join<aod::ResoCascades, aod::ResoMCCascades>;
  using MCCascadesWithFlags = soa::Join<aod::ResoCascades, aod::ResoMCCascades, aod::ResoMCCascadeFlags>;
  using MCTracks = soa::Join<aod::ResoTracks, aod::ResoTrackTracks, aod::ResoMCTracks>;
  using MCMicroTracks = soa::Join<ResoMicroTracks, aod::ResoMCMicroTracks_001>;

  struct MassResidualCandidate {
    int motherId;
    int motherPDG;
    double centrality;
    double pt;
    double mass;
  };
  std::vector<MassResidualCandidate> massResidualCandidates;
  std::vector<std::pair<float, ROOT::Math::RotationZ>> backgroundRotations;
  // Reduced collision, original MC particle and signed PDG. IDs are local to a dataframe.
  std::map<std::tuple<int64_t, int, int>, RecoDecay::OriginType> xic0Origins;
  bool rejectInjectedCollisionMismatch = false;

  // This native generator status is a production-specific injection tag.
  static constexpr auto IsInjectedParent = [](auto const& mcparent) {
    return o2::mcgenstatus::getGenStatusCode(mcparent.statusCode()) == aod::resomcorigin::InjectionTagStatus;
  };

  // Keep only event metadata and the selected pion kinematics across DFs.
  struct MixingCollision {
    float x, y, z, centrality, multiplicity;
    int64_t index;
    [[nodiscard]] float posX() const { return x; }
    [[nodiscard]] float posY() const { return y; }
    [[nodiscard]] float posZ() const { return z; }
    [[nodiscard]] int64_t globalIndex() const { return index; }
  };
  struct LambdaCandidate {
    ROOT::Math::PxPyPzMVector momentum;
    std::array<int, 2> daughters{};
    int sign = 0;
  };
  struct MixingPion {
    float pt, eta, phi;
    int charge;
  };
  struct MixingEvent {
    MixingCollision collision{};
    std::vector<MixingPion> pions;
    std::size_t rawCount = 0; // Mixed-event QA counts tracks before cuts.
  };
  std::map<int, std::deque<MixingEvent>> mixingPools;
  float mixingBField = 0.f;

  // Basic set-up //
  SliceCache cache;
  Preslice<aod::ResoTracks> perRCol = aod::resodaughter::resoCollisionId;
  Preslice<aod::Tracks> perCollision = aod::track::collisionId;
  Preslice<ResoMicroTracks> perResoCollision =
    aod::resodaughter::resoCollisionId;
  Preslice<aod::ResoCascades> perResoCollisionCasc =
    aod::resodaughter::resoCollisionId;
  HistogramRegistry histos{"histos", {}, OutputObjHandlingPolicy::AnalysisObject};

  // Associated with histograms
  struct : ConfigurableGroup {
    ConfigurableAxis binsPt{"binsPt", {VARIABLE_WIDTH, 0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.1, 2.2, 2.3, 2.4, 2.5, 2.6, 2.7, 2.8, 2.9, 3.0, 3.1, 3.2, 3.3, 3.4, 3.5, 3.6, 3.7, 3.8, 3.9, 4.0, 4.1, 4.2, 4.3, 4.4, 4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.1, 5.2, 5.3, 5.4, 5.5, 5.6, 5.7, 5.8, 5.9, 6.0, 6.1, 6.2, 6.3, 6.4, 6.5, 6.6, 6.7, 6.8, 6.9, 7.0, 7.1, 7.2, 7.3, 7.4, 7.5, 7.6, 7.7, 7.8, 7.9, 8.0, 8.1, 8.2, 8.3, 8.4, 8.5, 8.6, 8.7, 8.8, 8.9, 9.0, 9.1, 9.2, 9.3, 9.4, 9.5, 9.6, 9.7, 9.8, 9.9, 10.0, 10.1, 10.2, 10.3, 10.4, 10.5, 10.6, 10.7, 10.8, 10.9, 11.0, 11.1, 11.2, 11.3, 11.4, 11.5, 11.6, 11.7, 11.8, 11.9, 12.0, 12.1, 12.2, 12.3, 12.4, 12.5, 12.6, 12.7, 12.8, 12.9, 13.0, 13.1, 13.2, 13.3, 13.4, 13.5, 13.6, 13.7, 13.8, 13.9, 14.0, 14.1, 14.2, 14.3, 14.4, 14.5, 14.6, 14.7, 14.8, 14.9, 15.0}, "Binning of the pT axis"};
    ConfigurableAxis binsPtQA{"binsPtQA", {VARIABLE_WIDTH, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.4, 3.6, 3.8, 4.0, 4.2, 4.4, 4.6, 4.8, 5.0, 5.2, 5.4, 5.6, 5.8, 6.0, 6.2, 6.4, 6.6, 6.8, 7.0, 7.2, 7.4, 7.6, 7.8, 8.0, 8.2, 8.4, 8.6, 8.8, 9.0, 9.2, 9.4, 9.6, 9.8, 10.0}, "Binning of the pT axis"};
    ConfigurableAxis binsCent{"binsCent", {VARIABLE_WIDTH, 0.0, 1.0, 5.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 70.0, 100.0, 101.0, 110.0}, "Binning of the centrality axis"};
    ConfigurableAxis multNTracksAxis{"multNTracksAxis", {500, 0, 500}, "N_{tracks}"};
    ConfigurableAxis binsRapidity{"binsRapidity", {60, -1.5, 1.5}, "Rapidity binning"};
    ConfigurableAxis binsMCMassResidual{"binsMCMassResidual", {200, -0.05, 0.05}, "MC mass residual binning (GeV/c^2)"};
    Configurable<bool> massCorrelation2DOnly{"massCorrelation2DOnly", false, "Book integrated TH2D mass maps instead of THnSparseD (5-bin grouping)"};
    Configurable<bool> fillMassCorrelationME{"fillMassCorrelationME", true, "Fill mass correlations in processMassCorrelationMEDF; standard mixed-event spectra are always filled"};

    Configurable<float> cInvMassStart{"cInvMassStart", 1.4, "Invariant mass start"};
    Configurable<float> cInvMassEnd{"cInvMassEnd", 3.0, "Invariant mass end"};
    Configurable<int> cInvMassBins{"cInvMassBins", 800, "Invariant mass binning"};

    Configurable<bool> invMass1D{"invMass1D", true, "Invariant mass 1D"};
    Configurable<bool> pidPlots{"pidPlots", true, "Make TPC and TOF PID plots"};
    Configurable<bool> additionalQAplots{"additionalQAplots", true, "Additional QA plots"};
    Configurable<bool> truthQA{"truthQA", true, "Truth particle's QA plots"};
    Configurable<bool> multQA{"multQA", true, "Multiplicity QA after all cuts"};
    Configurable<bool> eventQA{"eventQA", true, "Event QA after all cuts"};
  } histoConfig;

  // Event Mixing
  struct : ConfigurableGroup {
    Configurable<int> nEvtMixing{"nEvtMixing", 10, "Number of events to mix"};
    ConfigurableAxis cfgVtxBins{"cfgVtxBins", {VARIABLE_WIDTH, -10.0f, -8.f, -6.f, -4.f, -2.f, 0.f, 2.f, 4.f, 6.f, 8.f, 10.f}, "Mixing bins - z-vertex"};
    ConfigurableAxis cfgMultBins{"cfgMultBins", {VARIABLE_WIDTH, 0.0f, 1.0f, 5.0f, 10.0f, 20.0f, 30.0f, 40.0f, 50.0f, 60.0f, 70.0f, 80.0f, 90.0f, 100.0f, 110.0f}, "Mixing bins - z-vertex"};

  } mixingConfig;

  //*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//

  // Track selections (Except DCA selelctions) //

  struct : ConfigurableGroup {
    // Primary track selections
    Configurable<float> cMinPtcut{"cMinPtcut", 0.00, "Track minium pt cut"};
    Configurable<float> cMaxetacut{"cMaxetacut", 999., "Track maximum eta cut"};

    Configurable<bool> cfgPrimaryTrack{"cfgPrimaryTrack", true, "Primary track selection"};
    Configurable<bool> cfgPVContributor{"cfgPVContributor", true, "PV contributor track selection"};

    Configurable<int> cfgTPCcluster{"cfgTPCcluster", 1, "Minimum Number of TPC cluster"}; // Minmimum

    Configurable<int> cfgTPCRows{"cfgTPCRows", 80, "Minimum Number of TPC Crossed Rows "};

    // Micro001 quality cuts use strict lower bounds; -1 preserves the previous selection.
    // Full ResoTracks has no ITS cluster map and retains cfgTPCcluster/cfgTPCRows.
    Configurable<int> cfgITSNCls{"cfgITSNCls", -1, "Require ITS NCls > cut; -1 disables the cut"};
    Configurable<int> cfgITSNClsInnerBarrel{"cfgITSNClsInnerBarrel", -1, "Require inner-barrel ITS NCls > cut; -1 disables the cut"};

    Configurable<float> cfgRapidityMinCut{"cfgRapidityMinCut", -0.5, "Minimum Xi(1530) rapidity for reco and truth selections"};
    Configurable<float> cfgRapidityMaxCut{"cfgRapidityMaxCut", 0.5, "Maximum Xi(1530) rapidity for reco and truth selections"};

    // Primary track DCAxy to PV
    ConfigurableAxis cDCAtoPVBins{"cDCAtoPVBins", {1500, 0, 0.3}, "Bins for track DCA to PV"};
    Configurable<bool> cfgUsePtDependentDCAxyFlag{"cfgUsePtDependentDCAxyFlag", false, "Use the stored MicroTrack001 pT-dependent DCAxy pass flag for the primary pion"};
    Configurable<bool> cfgUsePtDependentDCAzFlag{"cfgUsePtDependentDCAzFlag", false, "Use the stored MicroTrack001 pT-dependent DCAz pass flag for the primary pion"};

    Configurable<bool> cDCAxyToPVAsPt{"cDCAxyToPVAsPt", true, "Use the pT-dependent pion DCAxy cut; otherwise use cMaxDCAxyToPVCut"};
    Configurable<float> cMaxDCAxyToPVCut{"cMaxDCAxyToPVCut", 0.5f, "Constant maximum pion |DCAxy| (cm) when its pT-dependent cut is disabled"};
    Configurable<float> cDCAxytoPVByPtPiFirstP0{"cDCAxytoPVByPtPiFirstP0", 0.004, "Constant term of the pion pT-dependent DCAxy/z cut (cm)"};
    Configurable<float> cDCAxyToPVByPtPiFirstExp{"cDCAxyToPVByPtPiFirstExp", 0.013, "Coefficient in pion DCAxy/z cut = P0 + coefficient / pT^power (legacy key)"};
    Configurable<float> cDCAxyToPVByPtPiFirstPower{"cDCAxyToPVByPtPiFirstPower", 1.f, "Power in pion DCAxy/z cut = P0 + coefficient / pT^power"};

    Configurable<bool> cDCAxyToPVAsPtForCasc{"cDCAxyToPVAsPtForCasc", true, "Set DCAxy to PV selection as pt cut"};
    Configurable<float> cDCAxyToPVByPtCascP0{"cDCAxyToPVByPtCascP0", 999., "Coeff. for Track DCAxy cut to PV by pt for Cascade (p0)"};
    Configurable<float> cDCAxyToPVByPtCascExp{"cDCAxyToPVByPtCascExp", 1., "Coeff. Track DCAxy cut to PV by pt for Cascade (exp)"};

    // Primary track DCAz to PV
    Configurable<bool> cDCAzToPVAsPt{"cDCAzToPVAsPt", true, "Use the shared pion pT-dependent DCA cut for DCAz; otherwise use cMaxDCAzToPVCut"};
    Configurable<bool> cDCAzToPVAsPtForCasc{"cDCAzToPVAsPtForCasc", true, "Set DCA to PV selection as pt cut"};
    Configurable<float> cMaxDCAzToPVCut{"cMaxDCAzToPVCut", 0.5, "Track DCAz cut to PV Maximum"};
    Configurable<float> cMaxDCAzToPVCutCasc{"cMaxDCAzToPVCutCasc", 0.5, "Track DCAz cut to PV Maximum for casc"};

  } primarytrackConfig;

  //*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//

  // Cascade and V0 selections //

  struct : ConfigurableGroup {
    // Topological selections for V0s
    ConfigurableAxis cDCADaughtersBins{"cDCADaughtersBins", {1000, 0, 0.1}, "Bins for DCA to daughters"};
    ConfigurableAxis cTransRadiusBins{"cTransRadiusBins", {500, 0, 100}, "Bins for transverse radius"};
    Configurable<float> cDCALambdaDaugtherscut{"cDCALambdaDaugtherscut", 0.7, "Lambda dauthers DCA cut"};
    Configurable<float> cDCALambdaToPVcut{"cDCALambdaToPVcut", 0.02, "Lambda DCA cut to PV"};
    Configurable<float> cDCAPionToPVcut{"cDCAPionToPVcut", 0.06, "pion DCA cut to PV"};
    Configurable<float> cDCAProtonToPVcut{"cDCAProtonToPVcut", 0.07, "proton DCA cut to PV"};

    Configurable<float> cV0CosPACutPtDepP0{"cV0CosPACutPtDepP0", 0.25, "Coeff. for Cosine Pointing angle for V0 as pt (p0)"};
    Configurable<float> cV0CosPACutPtDepP1{"cV0CosPACutPtDepP1", 0.022, "Coeff. for Cosine Pointing angle for V0 as pt (p1)"};

    Configurable<float> cMaxV0radiuscut{"cMaxV0radiuscut", 200., "V0 radius cut Maximum"};
    Configurable<float> cMinV0radiuscut{"cMinV0radiuscut", 2.5, "V0 radius cut Minimum"};
    Configurable<float> cMasswindowV0cut{"cMasswindowV0cut", 0.005, "V0 Mass window cut"};

  } v0sConfig;

  struct : ConfigurableGroup {
    // Topological selections for Cascades
    ConfigurableAxis cDCASecondaryBins{"cDCASecondaryBins", {1000, 0, 0.1}, "Bins for DCA to Cascade secondary"};
    ConfigurableAxis cProperLifetimeBins{"cProperLifetimeBins", {300, 0, 30}, "Bins for proper lifetime"};
    ConfigurableAxis cDCABachelorToPVcutBins{"cDCABachelorToPVcutBins", {1000, 0, 0.1}, "Bins for DCA bachelor to PV cut"};
    Configurable<float> cDCABachlorToPVcut{"cDCABachlorToPVcut", 0.06, "Bachelor DCA cut to PV"};
    Configurable<float> cDCAXiDaugthersCutPtRangeLower{"cDCAXiDaugthersCutPtRangeLower", 1., "Xi- DCA cut to PV as pt range lower"};
    Configurable<float> cDCAXiDaugthersCutPtRangeUpper{"cDCAXiDaugthersCutPtRangeUpper", 4., "Xi- DCA cut to PV as pt range upper"};
    Configurable<float> cDCAXiDaugthersCutPtDepLower{"cDCAXiDaugthersCutPtDepLower", 0.8, "Xi- DCA cut to PV as pt Under 1 GeV/c"};
    Configurable<float> cDCAXiDaugthersCutPtDepMiddle{"cDCAXiDaugthersCutPtDepMiddle", 0.5, "Xi- DCA cut to PV as pt 1 - 4 GeV/c"};
    Configurable<float> cDCAXiDaugthersCutPtDepUpper{"cDCAXiDaugthersCutPtDepUpper", 0.2, "Xi- DCA cut to PV as pt Over 4 GeV/c"};

    ConfigurableAxis cCosPABins{"cCosPABins", {3000, 0, 0.06}, "Bins for Cosine Pointing Angle"};
    Configurable<float> cCosPACascCutPtDepP0{"cCosPACascCutPtDepP0", 0.2, "Coeff. for Cosine Pointing angle for Cascade as pt (p0)"};
    Configurable<float> cCosPACascCutPtDepP1{"cCosPACascCutPtDepP1", 0.022, "Coeff. for Cosine Pointing angle for Cascade as pt (p1)"};

    Configurable<float> cMaxCascradiuscut{"cMaxCascradiuscut", 200., "Cascade radius cut Maximum"};
    Configurable<float> cMinCascradiuscut{"cMinCascradiuscut", 1.1, "Cascade radius cut Minimum"};
    Configurable<float> cMasswindowCasccut{"cMasswindowCasccut", 0.008, "Cascade Mass window cut"};
    Configurable<float> cMassXiminus{"cMassXiminus", 1.32171, "Mass of Xi baryon"};

    Configurable<float> cMaxProperLifetimeCut{"cMaxProperLifetimeCut", 4.7, "Maximum proper lifetime cut for Xi- candidates"};
    Configurable<float> cMinNCrossedRowsTPCPos{"cMinNCrossedRowsTPCPos", 50, "Minimum number of crossed rows in TPC for positive track in cascade"};
    Configurable<float> cMinNCrossedRowsTPCNeg{"cMinNCrossedRowsTPCNeg", 50, "Minimum number of crossed rows in TPC for negative track in cascade"};
    Configurable<float> cMinNCrossedRowsTPCBach{"cMinNCrossedRowsTPCBach", 50, "Minimum number of crossed rows in TPC for bachelor track in cascade"};

  } cascadeConfig;

  //*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//

  // PID Selections//

  struct : ConfigurableGroup {

    // Genenral selections
    Configurable<float> cPIDBound{"cPIDBound", 6.349, "configurable for replacing to .has"};
    ConfigurableAxis cPIDnSigmaBins{"cPIDnSigmaBins", {131, -6.5, 6.5}, "Bins for nSigma PID"};

    Configurable<bool> tofAtHighPt{"tofAtHighPt", false, "Apply TOF PID only above cMinTOFpt (cascade pT for its daughters)"};
    Configurable<float> cMinTOFpt{"cMinTOFpt", 0.5, "Lower pT threshold for TOF PID when tofAtHighPt is enabled"};

    // PID Selections for Pion First
    Configurable<float> cMintpcnSigmaPionFirst{"cMintpcnSigmaPionFirst", -4.0, "Strict lower TPC (nSigma - mean) bound for Pion First"};
    Configurable<float> cMaxtpcnSigmaPionFirst{"cMaxtpcnSigmaPionFirst", 4.0, "Strict upper TPC (nSigma - mean) bound for Pion First"};
    Configurable<float> cMeantpcnSigmaPionFirst{"cMeantpcnSigmaPionFirst", 0.0, "TPC nSigma mean subtracted for Pion First PID"};
    Configurable<float> cMintofnSigmaPionFirst{"cMintofnSigmaPionFirst", -3.0, "Strict lower TOF (nSigma - mean) bound for Pion First"};
    Configurable<float> cMaxtofnSigmaPionFirst{"cMaxtofnSigmaPionFirst", 3.0, "Strict upper TOF (nSigma - mean) bound for Pion First"};
    Configurable<float> cMeantofnSigmaPionFirst{"cMeantofnSigmaPionFirst", 0.0, "TOF nSigma mean subtracted for Pion First PID"};

    Configurable<float> nsigmaCutCombinedPionFirst{"nsigmaCutCombinedPionFirst", -4.0, "Combined nSigma cut for Pion First"};

    Configurable<bool> cByPassTOFPionFirst{"cByPassTOFPionFirst", true, "By pass TOF Pion First PID selection"};
    Configurable<bool> cKaonVetoPionFirst{"cKaonVetoPionFirst", false, "Reject primary pion candidates compatible with a kaon in TPC and, if available, TOF"};
    Configurable<float> cKaonVetoNSigma{"cKaonVetoNSigma", 2.f, "Strict upper bound on |nSigmaKa| for each detector in the veto (Micro001: 2 to 3.5 in steps of 0.25)"};

    // PID Selections for Pion Bachelor
    Configurable<float> cMintpcnSigmaPionBachelor{"cMintpcnSigmaPionBachelor", -4.0, "Strict lower TPC (nSigma - mean) bound for Pion Bachelor"};
    Configurable<float> cMaxtpcnSigmaPionBachelor{"cMaxtpcnSigmaPionBachelor", 4.0, "Strict upper TPC (nSigma - mean) bound for Pion Bachelor"};
    Configurable<float> cMeantpcnSigmaPionBachelor{"cMeantpcnSigmaPionBachelor", 0.0, "TPC nSigma mean subtracted for Pion Bachelor PID"};
    Configurable<float> cMintofnSigmaPionBachelor{"cMintofnSigmaPionBachelor", -3.0, "Strict lower TOF (nSigma - mean) bound for Pion Bachelor"};
    Configurable<float> cMaxtofnSigmaPionBachelor{"cMaxtofnSigmaPionBachelor", 3.0, "Strict upper TOF (nSigma - mean) bound for Pion Bachelor"};
    Configurable<float> cMeantofnSigmaPionBachelor{"cMeantofnSigmaPionBachelor", 0.0, "TOF nSigma mean subtracted for Pion Bachelor PID"};

    Configurable<float> nsigmaCutCombinedPionBachelor{"nsigmaCutCombinedPionBachelor", -4.0, "Combined nSigma cut for Pion Bachelor"};

    Configurable<bool> cByPassTOFPionBachelor{"cByPassTOFPionBachelor", true, "By pass TOF Pion Bachelor PID selection"};

    // PID Selections for Pion
    Configurable<float> cMintpcnSigmaPion{"cMintpcnSigmaPion", -4.0, "Strict lower TPC (nSigma - mean) bound for Pion"};
    Configurable<float> cMaxtpcnSigmaPion{"cMaxtpcnSigmaPion", 4.0, "Strict upper TPC (nSigma - mean) bound for Pion"};
    Configurable<float> cMeantpcnSigmaPion{"cMeantpcnSigmaPion", 0.0, "TPC nSigma mean subtracted for Pion PID"};
    Configurable<float> cMintofnSigmaPion{"cMintofnSigmaPion", -3.0, "Strict lower TOF (nSigma - mean) bound for Pion"};
    Configurable<float> cMaxtofnSigmaPion{"cMaxtofnSigmaPion", 3.0, "Strict upper TOF (nSigma - mean) bound for Pion"};
    Configurable<float> cMeantofnSigmaPion{"cMeantofnSigmaPion", 0.0, "TOF nSigma mean subtracted for Pion PID"};

    Configurable<float> nsigmaCutCombinedPion{"nsigmaCutCombinedPion", -4.0, "Combined nSigma cut for Pion"};

    Configurable<bool> cByPassTOFPion{"cByPassTOFPion", true, "By pass TOF Pion PID selection"};

    // PID Selections for Proton
    Configurable<float> cMintpcnSigmaProton{"cMintpcnSigmaProton", -4.0, "Strict lower TPC (nSigma - mean) bound for Proton"};
    Configurable<float> cMaxtpcnSigmaProton{"cMaxtpcnSigmaProton", 4.0, "Strict upper TPC (nSigma - mean) bound for Proton"};
    Configurable<float> cMeantpcnSigmaProton{"cMeantpcnSigmaProton", 0.0, "TPC nSigma mean subtracted for Proton PID"};
    Configurable<float> cMintofnSigmaProton{"cMintofnSigmaProton", -3.0, "Strict lower TOF (nSigma - mean) bound for Proton"};
    Configurable<float> cMaxtofnSigmaProton{"cMaxtofnSigmaProton", 3.0, "Strict upper TOF (nSigma - mean) bound for Proton"};
    Configurable<float> cMeantofnSigmaProton{"cMeantofnSigmaProton", 0.0, "TOF nSigma mean subtracted for Proton PID"};

    Configurable<float> nsigmaCutCombinedProton{"nsigmaCutCombinedProton", -4.0, "Combined nSigma cut for Proton"};

    Configurable<bool> cByPassTOFProton{"cByPassTOFProton", true, "By pass TOF Proton PID selection"};

  } pidConfig;

  //*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//

  struct : ConfigurableGroup {

    // MC Event selection //
    Configurable<float> cZvertCutMC{"cZvertCutMC", 10.0, "MC Z-vertex cut"};
    // Cuts on mother particle and others

    Configurable<bool> cfgCutsOnMother{"cfgCutsOnMother", true, "Enamble additional cuts on mother"};
    Configurable<float> cMaxPtMotherCut{"cMaxPtMotherCut", 9.0, "Maximum pt of mother cut"};
    Configurable<float> cMaxMinvMotherCut{"cMaxMinvMotherCut", 3.0, "Maximum Minv of mother cut"};

    Configurable<bool> studyStableXi{"studyStableXi", false, "Study stable Xi"};

    Configurable<bool> cRecoINELgt0{"cRecoINELgt0", true, "check if INEL>0 for reco events"};
    Configurable<bool> cMCINELgt0{"cMCINELgt0", true, "Require generator INEL>0 in reconstructed MC and generated-parent processes"};
    Configurable<bool> cMCVtxIn10{"cMCVtxIn10", true, "Require generator |vertex z| < 10 cm using isVtxIn10 in reconstructed MC and generated-parent processes"};

    Configurable<bool> cUseFixedMassXi{"cUseFixedMassXi", false, "Use fixed mass for Xi-"};
    Configurable<bool> cUseTruthRapidity{"cUseTruthRapidity", true, "Fill truth-matched Xi(1530) histograms with generated rapidity"};

    Configurable<bool> cfgFillRotBkg{"cfgFillRotBkg", true, "Fill rotated background"};
    Configurable<float> cfgMinRot{"cfgMinRot", 5.0 * constants::math::PI / 6.0, "Minimum of rotation"};
    Configurable<float> cfgMaxRot{"cfgMaxRot", 7.0 * constants::math::PI / 6.0, "Maximum of rotation"};
    Configurable<bool> cfgRotPion{"cfgRotPion", true, "Rotate pion"};
    Configurable<int> cfgNrotBkg{"cfgNrotBkg", 4, "Number of rotated copies (background) per each original candidate"};

    Configurable<bool> cMCInjection{"cMCInjection", false, "Select generated MC parents with native status -11 (production-specific injection tag)"};
    Configurable<bool> cRejectInjectedCollisionMismatch{"cRejectInjectedCollisionMismatch", true, "Exclude injected signal from DS when its mother and reco PV have different MC collisions (requires cMCInjection and a WithMotherFlags process)"};
    Configurable<bool> cAcceptTrackDecay{"cAcceptTrackDecay", false, "Include external pion decays to muons in the MC numerator; always fill their dedicated QA"};
    Configurable<bool> cUseTruthpT{"cUseTruthpT", false, "Fill truth-matched Xi(1530) histograms with generated pT"};
  } additionalConfig;

  //*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//*//

  struct PidSelectionParam {
    float cMinTPCnSigma;
    float cMaxTPCnSigma;
    float cMeanTPCnSigma;
    float cMinTOFnSigma;
    float cMaxTOFnSigma;
    float cMeanTOFnSigma;
    bool cByPassTOF;
    float nsigmaCutCombined;
  };

  void init(o2::framework::InitContext&)
  {
    const int mixingProcesses = static_cast<int>(doprocessMEDF.value) + static_cast<int>(doprocessMEMicro.value) + static_cast<int>(doprocessMassCorrelationMEDF.value);
    if (mixingProcesses > 1) {
      LOGF(fatal, "Enable only one mixing process: processMEDF, processMEMicro or processMassCorrelationMEDF");
    }
    const bool withMotherFlags = doprocessMCWithMotherFlags || doprocessMCMicroWithMotherFlags;
    rejectInjectedCollisionMismatch = withMotherFlags && additionalConfig.cMCInjection && additionalConfig.cRejectInjectedCollisionMismatch;
    const bool processRecoMC = doprocessMC || doprocessMCMicro || withMotherFlags;
    if (doprocessMCPromptXic0 && !processRecoMC && !doprocessMCTrue) {
      LOGF(fatal, "processMCPromptXic0 requires a reconstructed MC process or processMCTrue");
    }
    if (doprocessMassCorrelation && (doprocessData || doprocessDataMicro || processRecoMC)) {
      LOGF(fatal, "processMassCorrelation already fills Micro001 same-event histograms; disable other same-event processes");
    }
    if (withMotherFlags && (doprocessMC || doprocessMCMicro || (doprocessMCWithMotherFlags && doprocessMCMicroWithMotherFlags))) {
      LOGF(fatal, "Select only one reconstructed MC process when using mother flags");
    }
    if (doprocessMCMassResidual && !processRecoMC) {
      LOGF(fatal, "processMCMassResidual requires a reconstructed MC process");
    }

    const int nRotations = additionalConfig.cfgNrotBkg;
    if (additionalConfig.cfgFillRotBkg && nRotations > 0) {
      const float minAngle = additionalConfig.cfgMinRot;
      const float maxAngle = additionalConfig.cfgMaxRot;
      backgroundRotations.reserve(nRotations);
      for (int i = 0; i < nRotations; ++i) {
        const float angle = nRotations == 1 ? 0.5f * (minAngle + maxAngle) : minAngle + i * ((maxAngle - minAngle) / (nRotations - 1));
        backgroundRotations.emplace_back(angle, ROOT::Math::RotationZ(angle));
      }
    }

    AxisSpec centAxis = {histoConfig.binsCent, "FT0M (%)"};
    AxisSpec dcaxyAxis = {primarytrackConfig.cDCAtoPVBins, "|DCA_{#it{xy}}| (cm)"};
    AxisSpec dcazAxis = {primarytrackConfig.cDCAtoPVBins, "|DCA_{#it{z}}| (cm)"};
    AxisSpec dcaSecondaryAxis = {cascadeConfig.cDCASecondaryBins, "DCA_{#it{Secondary}} (cm)"};
    AxisSpec dcaBachAxis = {cascadeConfig.cDCABachelorToPVcutBins, "DCA_{#it{Bach}} (cm)"};
    AxisSpec dcaDaugAxis = {v0sConfig.cDCADaughtersBins, "DCA_{#it{Daughter}} (cm)"};
    AxisSpec cosPAAxis = {cascadeConfig.cCosPABins, "1-cos(PA)"};
    AxisSpec properLifetimeAxis = {cascadeConfig.cProperLifetimeBins, "c#tau (cm)"};
    AxisSpec mcLabelAxis = {6, -1.5, 4.5, "MC Label"};
    AxisSpec ptAxis = {histoConfig.binsPt, "#it{p}_{T} (GeV/#it{c})"};
    AxisSpec ptAxisQA = {histoConfig.binsPtQA, "#it{p}_{T} (GeV/#it{c})"};
    auto massAxis = [this](const char* title, double shift = 0.) {
      return AxisSpec{histoConfig.cInvMassBins.value, histoConfig.cInvMassStart.value + shift, histoConfig.cInvMassEnd.value + shift, title};
    };
    const auto invMassAxis = massAxis("Invariant Mass (GeV/#it{c}^2)");
    AxisSpec invMassAxisCasc = {400, 1.121, 1.521, "Invariant Mass for Casc. (GeV/#it{c}^2)"};
    AxisSpec invMassAxisLambda = {400, 0.921, 1.321, "Invariant Mass for Lambda (GeV/#it{c}^2)"};
    AxisSpec transRadiusAxis = {v0sConfig.cTransRadiusBins, "Transverse radius (cm)"};
    AxisSpec pidQAAxis = {pidConfig.cPIDnSigmaBins, "nSigma PID"};
    AxisSpec rapidityAxis = {histoConfig.binsRapidity, "Rapidity"};

    if (histoConfig.multQA) {
      // multiplicity histograms
      histos.add("multQA/h2MultCent", "Same-event multiplicity vs centrality (one entry per event)", HistType::kTH2F, {centAxis, histoConfig.multNTracksAxis});
      if (mixingProcesses > 0) {
        histos.add("multQA/h2MultCentME", "Mixed-event anchor multiplicity vs centrality (one entry per event pair)", HistType::kTH2F, {centAxis, histoConfig.multNTracksAxis});
      }
      histos.add("multQA/h2MultCentMC", "Multiplicity vs Centrality MC", HistType::kTH2F, {centAxis, histoConfig.multNTracksAxis});
    }

    // event histograms
    if (doprocessData || doprocessDataMicro || doprocessMassCorrelation) {
      const auto lumi = histos.add<TH1>("QAevent/hLumiCollisions", "Data collisions before the analysis INEL cut;Reconstructed INEL>0;Collisions", kTH1D, {{2, -0.5, 1.5}});
      lumi->GetXaxis()->SetBinLabel(1, "INEL>0 failed");
      lumi->GetXaxis()->SetBinLabel(2, "INEL>0 passed");
    }
    if (histoConfig.eventQA) {
      histos.add("QAevent/hCollisionIndexSameE", "coll index sameE", HistType::kTH1F, {{500, 0.0f, 500.0f}});
      histos.add("QAevent/hCollisionIndexMixedE", "coll index mixedE", HistType::kTH1F, {{500, 0.0f, 500.0f}});

      histos.add("QAevent/hnTrksSameE", "n tracks per event SameE", HistType::kTH1F, {{1000, 0.0f, 1000.0f}});
      histos.add("QAevent/hnTrksMixedE", "n tracks per event MixedE", HistType::kTH1F, {{1000, 0.0f, 1000.0f}});

      histos.add("QAevent/hnCascsSameE", "n cascs per event SameE", HistType::kTH1F, {{1000, 0.0f, 1000.0f}});
      histos.add("QAevent/hnCascsMixedE", "n cascs per event MixedE", HistType::kTH1F, {{1000, 0.0f, 1000.0f}});

      histos.add("QAevent/hVertexZSameE", "Collision Vertex Z position", HistType::kTH1F, {{100, -15., 15.}});
      histos.add("QAevent/hMultiplicityPercentSameE", "Multiplicity percentile of collision", HistType::kTH1F, {centAxis});

      histos.add("QAevent/hVertexZMixedE", "Collision Vertex Z position", HistType::kTH1F, {{100, -15., 15.}});
      histos.add("QAevent/hMultiplicityPercentMixedE", "Multiplicity percentile of collision", HistType::kTH1F, {centAxis});

      histos.add("QAevent/hRotBkg", "Rotated angle of rotated background", HistType::kTH1F, {{360, 0.0, o2::constants::math::TwoPI}});
    }

    if (histoConfig.invMass1D) {
      histos.add("Xi1530invmassDS", "Invariant mass of Xi(1530)0 differnt sign", kTH1F, {invMassAxis});
      histos.add("Xi1530invmassLS", "Invariant mass of Xi(1530)0 like sign", kTH1F, {invMassAxis});

      histos.add("Xi1530invmassDSAnti", "Invariant mass of Anti-Xi(1530)0 differnt sign", kTH1F, {invMassAxis});
      histos.add("Xi1530invmassLSAnti", "Invariant mass of Anti-Xi(1530)0 like sign", kTH1F, {invMassAxis});
    }

    if (histoConfig.additionalQAplots) {
      // DCA QA to candidates for first pion and Xi-
      histos.add("QAbefore/trkDCAxy_pi", "DCAxy distribution of pion track candidates", HistType::kTH2F, {ptAxis, dcaxyAxis});
      histos.add("QAbefore/trkDCAxy_xi", "DCAxy distribution of Xi- track candidates", HistType::kTH2F, {ptAxis, dcaxyAxis});

      histos.add("QAbefore/trkDCAz_pi", "DCAz distribution of pion track candidates", HistType::kTH2F, {ptAxis, dcazAxis});
      histos.add("QAbefore/trkDCAz_xi", "DCAz distribution of Xi- track candidates", HistType::kTH2F, {ptAxis, dcazAxis});

      histos.add("QAafter/trkDCAxy_pi", "DCAxy distribution of pion track candidates", HistType::kTH2F, {ptAxis, dcaxyAxis});
      histos.add("QAafter/trkDCAxy_xi", "DCAxy distribution of Xi- track candidates", HistType::kTH2F, {ptAxis, dcaxyAxis});

      histos.add("QAafter/trkDCAz_pi", "DCAz distribution of pion track candidates", HistType::kTH2F, {ptAxis, dcazAxis});
      histos.add("QAafter/trkDCAz_xi", "DCAz distribution of Xi- track candidates", HistType::kTH2F, {ptAxis, dcazAxis});
    }

    if (histoConfig.pidPlots) {
      // Plots for QA before, Need to pt info. for the daugthers
      histos.add("QAbefore/TOF_TPC_Map_pi_first_all", "TOF + TPC Combined PID for Pion_{First};#sigma_{TOF}^{Pion};#sigma_{TPC}^{Pion}", {HistType::kTH2F, {pidQAAxis, pidQAAxis}});
      histos.add("QAbefore/TOF_Nsigma_pi_first_all", "TOF NSigma for Pion_{First};#it{p}_{T} (GeV/#it{c});#sigma_{TOF}^{Pion};", {HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis}});
      histos.add("QAbefore/TPC_Nsigma_pi_first_all", "TPC NSigma for Pion_{First};#it{p}_{T} (GeV/#it{c});#sigma_{TPC}^{Pion};", {HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis}});

      histos.add("QAbefore/TOF_TPC_Map_pi_bachelor_all", "TOF + TPC Combined PID for Pion_{Bachelor};#sigma_{TOF}^{Pion};#sigma_{TPC}^{Pion}", {HistType::kTH2F, {pidQAAxis, pidQAAxis}});
      histos.add("QAbefore/TPC_Nsigma_pi_bachelor_all", "TPC NSigma for Pion_{Bachelor};#it{p}_{T} (GeV/#it{c});#sigma_{TPC}^{Pion};", {HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis}});

      histos.add("QAbefore/TOF_TPC_Map_pr_all", "TOF + TPC Combined PID for Proton;#sigma_{TOF}^{Proton};#sigma_{TPC}^{Proton}", {HistType::kTH2F, {pidQAAxis, pidQAAxis}});
      histos.add("QAbefore/TOF_TPC_Map_antipr_all", "TOF + TPC Combined PID for Anti-Proton;#sigma_{TOF}^{Proton};#sigma_{TPC}^{Proton}", {HistType::kTH2F, {pidQAAxis, pidQAAxis}});

      histos.add("QAbefore/TPC_Nsigma_pr_all", "TPC NSigma for Proton;#it{p}_{T} (GeV/#it{c});#sigma_{TPC}^{Proton};", {HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis}});
      histos.add("QAbefore/TPC_Nsigma_antipr_all", "TPC NSigma for Anti-Proton;#it{p}_{T} (GeV/#it{c});#sigma_{TPC}^{Proton};", {HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis}});

      histos.add("QAbefore/TOF_TPC_Map_pi_all", "TOF + TPC Combined PID for Pion;#sigma_{TOF}^{Pion};#sigma_{TPC}^{Pion}", {HistType::kTH2F, {pidQAAxis, pidQAAxis}});
      histos.add("QAbefore/TOF_TPC_Map_piminus_all", "TOF + TPC Combined PID for Pion -;#sigma_{TOF}^{Pion};#sigma_{TPC}^{Pion}", {HistType::kTH2F, {pidQAAxis, pidQAAxis}});

      histos.add("QAbefore/TPC_Nsigma_pi_all", "TPC NSigma for Pion;#it{p}_{T} (GeV/#it{c});#sigma_{TPC}^{Pion};", {HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis}});
      histos.add("QAbefore/TPC_Nsigma_piminus_all", "TPC NSigma for Pion -;#it{p}_{T} (GeV/#it{c});#sigma_{TPC}^{Pion};", {HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis}});

      // Plots for QA after
      histos.add("QAafter/TOF_TPC_Map_pi_first_all", "TOF + TPC Combined PID for Pion_{First};#sigma_{TOF}^{Pion};#sigma_{TPC}^{Pion}", {HistType::kTH2F, {pidQAAxis, pidQAAxis}});
      histos.add("QAafter/TOF_Nsigma_pi_first_all", "TOF NSigma for Pion_{First};#it{p}_{T} (GeV/#it{c});#sigma_{TOF}^{Pion};", {HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis}});
      histos.add("QAafter/TPC_Nsigma_pi_first_all", "TPC NSigma for Pion_{First};#it{p}_{T} (GeV/#it{c});#sigma_{TPC}^{Pion};", {HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis}});

      histos.add("QAafter/TOF_TPC_Map_pi_bachelor_all", "TOF + TPC Combined PID for Pion_{Bachelor};#sigma_{TOF}^{Pion};#sigma_{TPC}^{Pion}", {HistType::kTH2F, {pidQAAxis, pidQAAxis}});
      histos.add("QAafter/TPC_Nsigma_pi_bachelor_all", "TPC NSigma for Pion_{Bachelor};#it{p}_{T} (GeV/#it{c});#sigma_{TPC}^{Pion};", {HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis}});

      histos.add("QAafter/TOF_TPC_Map_pr_all", "TOF + TPC Combined PID for Proton;#sigma_{TOF}^{Proton};#sigma_{TPC}^{Proton}", {HistType::kTH2F, {pidQAAxis, pidQAAxis}});
      histos.add("QAafter/TOF_TPC_Map_antipr_all", "TOF + TPC Combined PID for Anti-Proton;#sigma_{TOF}^{Proton};#sigma_{TPC}^{Proton}", {HistType::kTH2F, {pidQAAxis, pidQAAxis}});

      histos.add("QAafter/TPC_Nsigma_pr_all", "TPC NSigma for Proton;#it{p}_{T} (GeV/#it{c});#sigma_{TPC}^{Proton};", {HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis}});
      histos.add("QAafter/TPC_Nsigma_antipr_all", "TPC NSigma for Anti-Proton;#it{p}_{T} (GeV/#it{c});#sigma_{TPC}^{Proton};", {HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis}});

      histos.add("QAafter/TOF_TPC_Map_pi_all", "TOF + TPC Combined PID for Pion;#sigma_{TOF}^{Pion};#sigma_{TPC}^{Pion}", {HistType::kTH2F, {pidQAAxis, pidQAAxis}});
      histos.add("QAafter/TOF_TPC_Map_piminus_all", "TOF + TPC Combined PID for Pion -;#sigma_{TOF}^{Pion};#sigma_{TPC}^{Pion}", {HistType::kTH2F, {pidQAAxis, pidQAAxis}});

      histos.add("QAafter/TPC_Nsigma_pi_all", "TPC NSigma for Pion;#it{p}_{T} (GeV/#it{c});#sigma_{TPC}^{Pion};", {HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis}});
      histos.add("QAafter/TPC_Nsigma_piminus_all", "TPC NSigma for Pion -;#it{p}_{T} (GeV/#it{c});#sigma_{TPC}^{Pion};", {HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis}});
    }

    // Invariant mass in centrality, pT and rapidity bins.
    histos.add("h3Xi1530invmassDS", "Invariant mass of Xi(1530)0 different sign", kTHnSparseD, {centAxis, ptAxis, invMassAxis, rapidityAxis});
    histos.add("h3XiinvmassDS", "Invariant mass of Xi- differnt sign", kTHnSparseD, {centAxis, ptAxis, invMassAxisCasc, rapidityAxis});

    histos.add("h3Xi1530invmassLS", "Invariant mass of Xi(1530)0 same sign", kTHnSparseD, {centAxis, ptAxis, invMassAxis, rapidityAxis});
    histos.add("h3Xi1530invmassRotDS", "Invariant mass of Xi(1530)0 rotated DS", kTHnSparseD, {centAxis, ptAxis, invMassAxis, rapidityAxis});

    histos.add("h3Xi1530invmassDSAnti", "Invariant mass of Anti-Xi(1530)0 differnt sign", kTHnSparseD, {centAxis, ptAxis, invMassAxis, rapidityAxis});
    histos.add("h3XiinvmassDSAnti", "Invariant mass of Anti-Xi- differnt sign", kTHnSparseD, {centAxis, ptAxis, invMassAxisCasc, rapidityAxis});

    histos.add("h3Xi1530invmassLSAnti", "Invariant mass of Anti-Xi(1530)0 same sign", kTHnSparseD, {centAxis, ptAxis, invMassAxis, rapidityAxis});
    histos.add("h3Xi1530invmassRotDSAnti", "Invariant mass of Anti-Xi(1530)0 rotated DS", kTHnSparseD, {centAxis, ptAxis, invMassAxis, rapidityAxis});

    const bool withMixedCorrelations = doprocessMassCorrelationMEDF && histoConfig.fillMassCorrelationME;
    if (doprocessMassCorrelation || withMixedCorrelations) {
      const AxisSpec trackSign{2, -2., 2., "External track charge"};
      const AxisSpec lambdaSign{2, -2., 2., "V0 hypothesis (-1: #bar{#Lambda}, +1: #Lambda)"};
      // Shift only the axis by the change in the two-body threshold, not the measured mass.
      constexpr double KaonShift = MassKaonCharged - MassPionCharged;
      constexpr double LambdaShift = MassLambda - MassXiMinus;
      const auto xiKMass = massAxis("M(#XiK) (GeV/#it{c}^{2})", KaonShift);
      const auto lambdaKMass = massAxis("M(#LambdaK) (GeV/#it{c}^{2})", LambdaShift + KaonShift);
      const auto lambdaPiMass = massAxis("M(#Lambda#pi) (GeV/#it{c}^{2})", LambdaShift);
      // Group 2 MeV bins into 10 MeV bins by default; keep both axes aligned.
      auto mapAxis = [](AxisSpec axis) {
        constexpr int RebinFactor = 5;
        if (axis.nBins && *axis.nBins % RebinFactor == 0) {
          *axis.nBins /= RebinFactor;
        }
        return axis;
      };
      auto addCorrelations = [&](bool mixed) {
        const std::string folder = mixed ? "MassCorrelationME" : "MassCorrelation";
        auto add = [&](const char* name, const char* title, const AxisSpec& altMass, bool withLambda = true) {
          if (histoConfig.massCorrelation2DOnly) {
            auto xiPiMass = mapAxis(invMassAxis);
            xiPiMass.title = "M(#Xi#pi) (GeV/#it{c}^{2})";
            histos.add(folder + "2D/" + name, title, kTH2D, {xiPiMass, mapAxis(altMass)});
          } else if (withLambda) {
            histos.add(folder + "/" + name, title, kTHnSparseD, {centAxis, ptAxis, invMassAxis, altMass, trackSign, lambdaSign});
          } else {
            histos.add(folder + "/" + name, title, kTHnSparseD, {centAxis, ptAxis, invMassAxis, altMass, trackSign});
          }
        };
        add("hXiPiVsXiK", "Pair #Xi#pi vs #XiK", xiKMass, false);
        add("hXiPiVsInternalLambdaK", "Same V0 daughters: #Xi#pi vs #LambdaK", lambdaKMass);
        add("hXiPiVsInternalLambdaPi", "Same V0 daughters: #Xi#pi vs #Lambda#pi", lambdaPiMass);
      };
      if (doprocessMassCorrelation) {
        addCorrelations(false);
      }
      if (withMixedCorrelations) {
        addCorrelations(true);
      }
    }

    if (mixingProcesses > 0) {
      histos.add("h3Xi1530invmassME_DS", "Invariant mass of Xi(1530)0 mixed event DS", kTHnSparseD, {centAxis, ptAxis, invMassAxis, rapidityAxis});
      histos.add("h3Xi1530invmassME_DSAnti", "Invariant mass of Xi(1530)0 mixed event DSAnti", kTHnSparseD, {centAxis, ptAxis, invMassAxis, rapidityAxis});
    }

    if (processRecoMC) {
      histos.add("h2RecXi1530PiToMu", "Reconstructed #Xi(1530) and antiparticle with external #pi #rightarrow #mu", kTH2D, {ptAxis, invMassAxis});
      if (rejectInjectedCollisionMismatch) {
        histos.add("h3Xi1530invmassCollisionMismatch", "Injected #Xi(1530) with mismatched PV", kTHnSparseD, {centAxis, ptAxis, invMassAxis, rapidityAxis});
        histos.add("h3Xi1530invmassCollisionMismatchAnti", "Injected anti-#Xi(1530) with mismatched PV", kTHnSparseD, {centAxis, ptAxis, invMassAxis, rapidityAxis});
      }
      // MC QA
      histos.add("QAMCTrue/trkDCAxy_pi", "DCAxy distribution of pion track candidates", HistType::kTH2F, {ptAxis, dcaxyAxis});
      histos.add("QAMCTrue/trkDCAxy_xi", "DCAxy distribution of Xi- track candidates", HistType::kTH2F, {ptAxis, dcaxyAxis});

      histos.add("QAMCTrue/trkDCAz_pi", "DCAz distribution of pion track candidates", HistType::kTH2F, {ptAxis, dcazAxis});
      histos.add("QAMCTrue/trkDCAz_xi", "DCAz distribution of Xi- track candidates", HistType::kTH2F, {ptAxis, dcazAxis});

      if (histoConfig.pidPlots) {
        histos.add("QAMCTrue/TOF_TPC_Map_pi_first_all", "TOF + TPC Combined PID for Pion_{First};#sigma_{TOF}^{Pion};#sigma_{TPC}^{Pion}", {HistType::kTH2F, {pidQAAxis, pidQAAxis}});
        histos.add("QAMCTrue/TOF_Nsigma_pi_first_all", "TOF NSigma for Pion_{First};#it{p}_{T} (GeV/#it{c});#sigma_{TOF}^{Pion};", {HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis}});
        histos.add("QAMCTrue/TPC_Nsigma_pi_first_all", "TPC NSigma for Pion_{First};#it{p}_{T} (GeV/#it{c});#sigma_{TPC}^{Pion};", {HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis}});

        histos.add("QAMCTrue/TOF_TPC_Map_pi_bachelor_all", "TOF + TPC Combined PID for Pion_{Bachelor};#sigma_{TOF}^{Pion};#sigma_{TPC}^{Pion}", {HistType::kTH2F, {pidQAAxis, pidQAAxis}});
        histos.add("QAMCTrue/TPC_Nsigma_pi_bachelor_all", "TPC NSigma for Pion_{Bachelor};#it{p}_{T} (GeV/#it{c});#sigma_{TPC}^{Pion};", {HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis}});

        histos.add("QAMCTrue/TOF_TPC_Map_pr_all", "TOF + TPC Combined PID for Proton;#sigma_{TOF}^{Proton};#sigma_{TPC}^{Proton}", {HistType::kTH2F, {pidQAAxis, pidQAAxis}});
        histos.add("QAMCTrue/TOF_TPC_Map_antipr_all", "TOF + TPC Combined PID for Anti-Proton;#sigma_{TOF}^{Proton};#sigma_{TPC}^{Proton}", {HistType::kTH2F, {pidQAAxis, pidQAAxis}});

        histos.add("QAMCTrue/TPC_Nsigma_pr_all", "TPC NSigma for Proton;#it{p}_{T} (GeV/#it{c});#sigma_{TPC}^{Proton};", {HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis}});
        histos.add("QAMCTrue/TPC_Nsigma_antipr_all", "TPC NSigma for Anti-Proton;#it{p}_{T} (GeV/#it{c});#sigma_{TPC}^{Proton};", {HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis}});

        histos.add("QAMCTrue/TOF_TPC_Map_pi_all", "TOF + TPC Combined PID for Pion;#sigma_{TOF}^{Pion};#sigma_{TPC}^{Pion}", {HistType::kTH2F, {pidQAAxis, pidQAAxis}});
        histos.add("QAMCTrue/TOF_TPC_Map_piminus_all", "TOF + TPC Combined PID for Pion -;#sigma_{TOF}^{Pion};#sigma_{TPC}^{Pion}", {HistType::kTH2F, {pidQAAxis, pidQAAxis}});

        histos.add("QAMCTrue/TPC_Nsigma_pi_all", "TPC NSigma for Pion;#it{p}_{T} (GeV/#it{c});#sigma_{TPC}^{Pion};", {HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis}});
        histos.add("QAMCTrue/TPC_Nsigma_piminus_all", "TPC NSigma for Pion -;#it{p}_{T} (GeV/#it{c});#sigma_{TPC}^{Pion};", {HistType::kTH3F, {centAxis, ptAxisQA, pidQAAxis}});
      }

      AxisSpec matchedPtAxis = {histoConfig.binsPt, additionalConfig.cUseTruthpT ? "True #it{p}_{T} (GeV/#it{c})" : "Reconstructed #it{p}_{T} (GeV/#it{c})"};
      AxisSpec matchedRapidityAxis = {histoConfig.binsRapidity, additionalConfig.cUseTruthRapidity ? "True rapidity" : "Reconstructed rapidity"};
      histos.add("h3RecXi1530invmass", "Invariant mass of Reconstructed MC Xi(1530)0", kTHnSparseD, {centAxis, matchedPtAxis, invMassAxis, matchedRapidityAxis});
      histos.add("h3RecXi1530invmassBkg", "Bkg Invariant mass of Reconstructed MC Xi(1530)0", kTHnSparseD, {centAxis, ptAxis, invMassAxis, rapidityAxis});

      histos.add("h3RecXiinvmass", "Invariant mass of Reconstructed MC Xi-", kTHnSparseD, {centAxis, ptAxis, invMassAxisCasc, rapidityAxis});

      histos.add("h3RecXi1530invmassAnti", "Invariant mass of Reconstructed MC Anti-Xi(1530)0", kTHnSparseD, {centAxis, matchedPtAxis, invMassAxis, matchedRapidityAxis});
      histos.add("h3RecXi1530invmassAntiBkg", "Bkg Invariant mass of Reconstructed MC Anti-Xi(1530)0", kTHnSparseD, {centAxis, ptAxis, invMassAxis, rapidityAxis});

      histos.add("h3RecXiinvmassAnti", "Invariant mass of Reconstructed MC Anti-Xi-", kTHnSparseD, {centAxis, ptAxis, invMassAxisCasc, rapidityAxis});

      histos.add("Xi1530Rec", "pT distribution of Reconstructed MC Xi(1530)0", kTHnSparseD, {matchedPtAxis, centAxis, invMassAxis, matchedRapidityAxis});
      histos.add("Xi1530RecAnti", "pT distribution of Reconstructed MC Anti-Xi(1530)0", kTHnSparseD, {matchedPtAxis, centAxis, invMassAxis, matchedRapidityAxis});
      histos.add("Xi1530Recinvmass", "Inv mass distribution of Reconstructed MC Xi(1530)0", kTH1F, {invMassAxis});
      if (doprocessMCPromptXic0) {
        histos.add("PromptXic0/Rec", "Reconstructed prompt #Xi_{c}^{0} #rightarrow #Xi^{-}#pi^{+}", kTHnSparseD, {matchedPtAxis, centAxis, invMassAxis, matchedRapidityAxis});
        histos.add("PromptXic0/RecAnti", "Reconstructed prompt #bar{#Xi}_{c}^{0} #rightarrow #bar{#Xi}^{+}#pi^{-}", kTHnSparseD, {matchedPtAxis, centAxis, invMassAxis, matchedRapidityAxis});
        histos.add("NonPromptXic0/Rec", "Reconstructed non-prompt #Xi_{c}^{0} #rightarrow #Xi^{-}#pi^{+}", kTHnSparseD, {matchedPtAxis, centAxis, invMassAxis, matchedRapidityAxis});
        histos.add("NonPromptXic0/RecAnti", "Reconstructed non-prompt #bar{#Xi}_{c}^{0} #rightarrow #bar{#Xi}^{+}#pi^{-}", kTHnSparseD, {matchedPtAxis, centAxis, invMassAxis, matchedRapidityAxis});
      }
      if (doprocessMCMassResidual) {
        AxisSpec massResidualAxis = {histoConfig.binsMCMassResidual, "#it{M}_{rec}(#Xi#pi) - #it{M}_{gen}(#Xi#pi) (GeV/#it{c}^{2})"};
        histos.add("h4RecXi1530MassResidual", "Mass residual of reconstructed MC Xi(1530)0", kTHnSparseD, {centAxis, matchedPtAxis, invMassAxis, massResidualAxis});
        histos.add("h4RecXi1530MassResidualAnti", "Mass residual of reconstructed MC anti-Xi(1530)0", kTHnSparseD, {centAxis, matchedPtAxis, invMassAxis, massResidualAxis});
      }
    }
    if (processRecoMC || doprocessMCTrue) {
      histos.add("h3Xi1530Gen", "pT distribution of True MC Xi(1530)0", kTHnSparseD, {ptAxis, centAxis, histoConfig.multNTracksAxis, rapidityAxis});
      histos.add("h3Xi1530GenAnti", "pT distribution of True MC Anti-Xi(1530)0", kTHnSparseD, {ptAxis, centAxis, histoConfig.multNTracksAxis, rapidityAxis});
    }
    if (doprocessMCPromptXic0 && doprocessMCTrue) {
      histos.add("PromptXic0/Gen", "Generated prompt #Xi_{c}^{0} #rightarrow #Xi^{-}#pi^{+}", kTHnSparseD, {ptAxis, centAxis, histoConfig.multNTracksAxis, rapidityAxis});
      histos.add("PromptXic0/GenAnti", "Generated prompt #bar{#Xi}_{c}^{0} #rightarrow #bar{#Xi}^{+}#pi^{-}", kTHnSparseD, {ptAxis, centAxis, histoConfig.multNTracksAxis, rapidityAxis});
      histos.add("NonPromptXic0/Gen", "Generated non-prompt #Xi_{c}^{0} #rightarrow #Xi^{-}#pi^{+}", kTHnSparseD, {ptAxis, centAxis, histoConfig.multNTracksAxis, rapidityAxis});
      histos.add("NonPromptXic0/GenAnti", "Generated non-prompt #bar{#Xi}_{c}^{0} #rightarrow #bar{#Xi}^{+}#pi^{-}", kTHnSparseD, {ptAxis, centAxis, histoConfig.multNTracksAxis, rapidityAxis});
    }
    // QA for topological, kinematical cut for cascades
    if (histoConfig.additionalQAplots) {
      histos.add("QAbefore/V0DCATopPV", "V0s DCA to PV distribution as pt", HistType::kTH2F, {ptAxis, dcaxyAxis});
      histos.add("QAbefore/V0DCADoughter", "V0s DCA Doughter distribution as pt", HistType::kTH2F, {ptAxis, dcaDaugAxis});
      histos.add("QAbefore/CascDCADoughter", "Casc DCA Doughter distribution as pt", HistType::kTH2F, {ptAxis, dcaDaugAxis});
      histos.add("QAbefore/CascDCABachPV", "Casc DCA Bachlor to PV distribution as pt", HistType::kTH2F, {ptAxis, dcaBachAxis});
      histos.add("QAbefore/CascDCAPosPV", "Casc DCA Positive to PV distribution as pt", HistType::kTH2F, {ptAxis, dcaSecondaryAxis});
      histos.add("QAbefore/CascDCANegPV", "Casc DCA Negative to PV distribution as pt", HistType::kTH2F, {ptAxis, dcaSecondaryAxis});
      histos.add("QAbefore/V0Mass", "V0 mass distribution as pt", HistType::kTH2F, {ptAxis, invMassAxisLambda});
      histos.add("QAbefore/CascMass", "Casc mass distribution as pt", HistType::kTH2F, {ptAxis, invMassAxisCasc});
      histos.add("QAbefore/V0CosPA", "V0s CosPA distribution as pt", HistType::kTH2F, {ptAxis, cosPAAxis});
      histos.add("QAbefore/CascCosPA", "Casc CosPA distribution as pt", HistType::kTH2F, {ptAxis, cosPAAxis});
      histos.add("QAbefore/V0Radius", "V0 Radius distribution as pt", HistType::kTH2F, {ptAxis, transRadiusAxis});
      histos.add("QAbefore/CascRadius", "Casc Radius distribution as pt", HistType::kTH2F, {ptAxis, transRadiusAxis});
      histos.add("QAbefore/ProperLifetime", "Proper Lifetime distribution as pt", HistType::kTH2F, {ptAxis, properLifetimeAxis});
      histos.add("QAbefore/NCrossedRowsPos", "Number of crossed rows in TPC for positive daughter in V0s", HistType::kTH2F, {ptAxis, {200, 0, 200, "N crossed rows"}});
      histos.add("QAbefore/NCrossedRowsNeg", "Number of crossed rows in TPC for negative daughter in V0s", HistType::kTH2F, {ptAxis, {200, 0, 200, "N crossed rows"}});
      histos.add("QAbefore/NCrossedRowsBach", "Number of crossed rows in TPC for bachelor in Cascades", HistType::kTH2F, {ptAxis, {200, 0, 200, "N crossed rows"}});

      histos.add("QAafter/V0DCATopPV", "V0s DCA to PV distribution as pt", HistType::kTH2F, {ptAxis, dcaxyAxis});
      histos.add("QAafter/V0DCADoughter", "V0s DCA Doughter distribution as pt", HistType::kTH2F, {ptAxis, dcaDaugAxis});
      histos.add("QAafter/CascDCADoughter", "Casc DCA Doughter distribution as pt", HistType::kTH2F, {ptAxis, dcaDaugAxis});
      histos.add("QAafter/CascDCABachPV", "Casc DCA Bachlor to PV distribution as pt", HistType::kTH2F, {ptAxis, dcaBachAxis});
      histos.add("QAafter/CascDCAPosPV", "Casc DCA Positive to PV distribution as pt", HistType::kTH2F, {ptAxis, dcaSecondaryAxis});
      histos.add("QAafter/CascDCANegPV", "Casc DCA Negative to PV distribution as pt", HistType::kTH2F, {ptAxis, dcaSecondaryAxis});
      histos.add("QAafter/V0Mass", "V0 mass distribution as pt", HistType::kTH2F, {ptAxis, invMassAxisLambda});
      histos.add("QAafter/CascMass", "Casc mass distribution as pt", HistType::kTH2F, {ptAxis, invMassAxisCasc});
      histos.add("QAafter/V0CosPA", "V0s CosPA distribution as pt", HistType::kTH2F, {ptAxis, cosPAAxis});
      histos.add("QAafter/CascCosPA", "Casc CosPA distribution as pt", HistType::kTH2F, {ptAxis, cosPAAxis});
      histos.add("QAafter/V0Radius", "V0 Radius distribution as pt", HistType::kTH2F, {ptAxis, transRadiusAxis});
      histos.add("QAafter/CascRadius", "Casc Radius distribution as pt", HistType::kTH2F, {ptAxis, transRadiusAxis});
      histos.add("QAafter/ProperLifetime", "Proper Lifetime distribution as pt", HistType::kTH2F, {ptAxis, properLifetimeAxis});
      histos.add("QAafter/NCrossedRowsPos", "Number of crossed rows in TPC for positive daughter in V0s", HistType::kTH2F, {ptAxis, {200, 0, 200, "N crossed rows"}});
      histos.add("QAafter/NCrossedRowsNeg", "Number of crossed rows in TPC for negative daughter in V0s", HistType::kTH2F, {ptAxis, {200, 0, 200, "N crossed rows"}});
      histos.add("QAafter/NCrossedRowsBach", "Number of crossed rows in TPC for bachelor in Cascades", HistType::kTH2F, {ptAxis, {200, 0, 200, "N crossed rows"}});

      histos.add("QAMCTrue/V0DCATopPV", "V0s DCA to PV distribution as pt", HistType::kTH2F, {ptAxis, dcaxyAxis});
      histos.add("QAMCTrue/V0DCADoughter", "V0s DCA Doughter distribution as pt", HistType::kTH2F, {ptAxis, dcaDaugAxis});
      histos.add("QAMCTrue/CascDCADoughter", "Casc DCA Doughter distribution as pt", HistType::kTH2F, {ptAxis, dcaDaugAxis});
      histos.add("QAMCTrue/CascDCABachPV", "Casc DCA Bachlor to PV distribution as pt", HistType::kTH2F, {ptAxis, dcaBachAxis});
      histos.add("QAMCTrue/CascDCAPosPV", "Casc DCA Positive to PV distribution as pt", HistType::kTH2F, {ptAxis, dcaSecondaryAxis});
      histos.add("QAMCTrue/CascDCANegPV", "Casc DCA Negative to PV distribution as pt", HistType::kTH2F, {ptAxis, dcaSecondaryAxis});
      histos.add("QAMCTrue/V0Mass", "V0 mass distribution as pt", HistType::kTH2F, {ptAxis, invMassAxisLambda});
      histos.add("QAMCTrue/CascMass", "Casc mass distribution as pt", HistType::kTH2F, {ptAxis, invMassAxisCasc});
      histos.add("QAMCTrue/V0CosPA", "V0s CosPA distribution as pt", HistType::kTH2F, {ptAxis, cosPAAxis});
      histos.add("QAMCTrue/CascCosPA", "Casc CosPA distribution as pt", HistType::kTH2F, {ptAxis, cosPAAxis});
      histos.add("QAMCTrue/V0Radius", "V0 Radius distribution as pt", HistType::kTH2F, {ptAxis, transRadiusAxis});
      histos.add("QAMCTrue/CascRadius", "Casc Radius distribution as pt", HistType::kTH2F, {ptAxis, transRadiusAxis});
      histos.add("QAMCTrue/ProperLifetime", "Proper Lifetime distribution as pt", HistType::kTH2F, {ptAxis, properLifetimeAxis});
      histos.add("QAMCTrue/NCrossedRowsPos", "Number of crossed rows in TPC for positive daughter in V0s", HistType::kTH2F, {ptAxis, {200, 0, 200, "N crossed rows"}});
      histos.add("QAMCTrue/NCrossedRowsNeg", "Number of crossed rows in TPC for negative daughter in V0s", HistType::kTH2F, {ptAxis, {200, 0, 200, "N crossed rows"}});
      histos.add("QAMCTrue/NCrossedRowsBach", "Number of crossed rows in TPC for bachelor in Cascades", HistType::kTH2F, {ptAxis, {200, 0, 200, "N crossed rows"}});
    }
  }

  float massPi = MassPionCharged;

  // Primary track selection for the first pion //
  template <bool IsResoMicrotrack, typename TrackType>
  bool primaryTrackCut(const TrackType& track)
  {
    if (!std::isfinite(track.pt()) || !std::isfinite(track.eta()) ||
        !std::isfinite(track.dcaXY()) || !std::isfinite(track.dcaZ())) {
      return false;
    }
    if (std::abs(track.eta()) >= primarytrackConfig.cMaxetacut) {
      return false;
    }
    if (std::abs(track.pt()) <= primarytrackConfig.cMinPtcut) {
      return false;
    }
    const bool useDCAxyFlag = IsResoMicrotrack && primarytrackConfig.cfgUsePtDependentDCAxyFlag;
    const bool useDCAzFlag = IsResoMicrotrack && primarytrackConfig.cfgUsePtDependentDCAzFlag;
    const bool useDCAxyPtCut = !useDCAxyFlag && primarytrackConfig.cDCAxyToPVAsPt;
    const bool useDCAzPtCut = !useDCAzFlag && primarytrackConfig.cDCAzToPVAsPt;
    // Each stored bit uses the pre-quantization DCA and replaces the numerical cut on its axis.
    const double dcaPtCut = (useDCAxyPtCut || useDCAzPtCut)
                              ? primarytrackConfig.cDCAxytoPVByPtPiFirstP0.value + primarytrackConfig.cDCAxyToPVByPtPiFirstExp.value * std::pow(track.pt(), -static_cast<double>(primarytrackConfig.cDCAxyToPVByPtPiFirstPower.value))
                              : 0.;
    const double dcaXYCut = useDCAxyPtCut ? dcaPtCut : primarytrackConfig.cMaxDCAxyToPVCut.value;
    const double dcaZCut = useDCAzPtCut ? dcaPtCut : primarytrackConfig.cMaxDCAzToPVCut.value;
    if ((!useDCAxyFlag && std::abs(track.dcaXY()) >= dcaXYCut) ||
        (!useDCAzFlag && std::abs(track.dcaZ()) >= dcaZCut)) {
      return false;
    }
    if constexpr (IsResoMicrotrack) {
      if ((useDCAxyFlag && !track.passedPtDependentDCAxy()) ||
          (useDCAzFlag && !track.passedPtDependentDCAz())) {
        return false;
      }
      if (track.itsNCls() <= primarytrackConfig.cfgITSNCls ||
          track.itsNClsInnerBarrel() <= primarytrackConfig.cfgITSNClsInnerBarrel ||
          track.tpcNClsCrossedRows() <= primarytrackConfig.cfgTPCRows) {
        return false;
      }
    } else {
      if (track.tpcNClsFound() <= primarytrackConfig.cfgTPCcluster) {
        return false;
      }
      if (track.tpcNClsCrossedRows() <= primarytrackConfig.cfgTPCRows) {
        return false;
      }
    }
    if (primarytrackConfig.cfgPVContributor && !track.isPVContributor()) {
      return false;
    }
    if (primarytrackConfig.cfgPrimaryTrack && !track.isPrimaryTrack()) {
      return false;
    }
    return true;
  }

  bool hasSubsystemInfo(float Nsigma)
  {
    return std::abs(Nsigma) < pidConfig.cPIDBound;
  }

  // Primary track selection for cascades, Need to more informations for cascades //
  template <typename TracksTypeCasc>
  bool cascprimaryTrackCut(const TracksTypeCasc& track)
  {
    if (std::abs(track.pt()) <= primarytrackConfig.cMinPtcut) {
      return false;
    }
    if (track.nCrossedRowsPos() <= cascadeConfig.cMinNCrossedRowsTPCPos) {
      return false;
    }
    if (track.nCrossedRowsNeg() <= cascadeConfig.cMinNCrossedRowsTPCNeg) {
      return false;
    }
    if (track.nCrossedRowsBach() <= cascadeConfig.cMinNCrossedRowsTPCBach) {
      return false;
    }
    if (primarytrackConfig.cDCAxyToPVAsPtForCasc) {
      if (std::abs(track.dcaXYCascToPV()) >= (primarytrackConfig.cDCAxyToPVByPtCascP0 + primarytrackConfig.cDCAxyToPVByPtCascExp * track.pt())) {
        return false;
      }
    }
    if (primarytrackConfig.cDCAzToPVAsPtForCasc) {
      if (std::abs(track.dcaZCascToPV()) >= (primarytrackConfig.cDCAxyToPVByPtCascP0 + primarytrackConfig.cDCAxyToPVByPtCascExp * std::pow(track.pt(), -1.))) {
        return false;
      }
    } else if (std::abs(track.dcaZCascToPV()) >= primarytrackConfig.cMaxDCAzToPVCutCasc) {
      return false;
    }

    return true;
  }

  // Secondary track selection for cascades //

  // Topological cuts for cascades
  template <typename TracksTypeCasc>
  bool casctopCut(const TracksTypeCasc& track)
  {
    // Topological cuts for V0s
    if (std::abs(track.daughDCA()) >= v0sConfig.cDCALambdaDaugtherscut) {
      return false;
    }
    if (std::abs(track.dcav0topv()) <= v0sConfig.cDCALambdaToPVcut) {
      return false;
    }
    if (track.sign() < 0) {
      if (std::abs(track.dcanegtopv()) <= v0sConfig.cDCAPionToPVcut) {
        return false;
      }
      if (std::abs(track.dcapostopv()) <= v0sConfig.cDCAProtonToPVcut) {
        return false;
      }
    } else {
      if (std::abs(track.dcanegtopv()) <= v0sConfig.cDCAProtonToPVcut) {
        return false;
      }
      if (std::abs(track.dcapostopv()) <= v0sConfig.cDCAPionToPVcut) {
        return false;
      }
    }
    if (track.v0CosPA() <= std::cos(v0sConfig.cV0CosPACutPtDepP0 - v0sConfig.cV0CosPACutPtDepP1 * track.pt())) {
      return false;
    }
    if (track.transRadius() >= v0sConfig.cMaxV0radiuscut || track.transRadius() <= v0sConfig.cMinV0radiuscut) {
      return false;
    }
    if (std::abs(track.mLambda() - MassLambda) >= v0sConfig.cMasswindowV0cut) {
      return false;
    }

    // Topological Cuts for Cascades
    if (std::abs(track.dcabachtopv()) <= cascadeConfig.cDCABachlorToPVcut) {
      return false;
    }
    if (track.pt() <= cascadeConfig.cDCAXiDaugthersCutPtRangeLower) {
      if (track.cascDaughDCA() >= cascadeConfig.cDCAXiDaugthersCutPtDepLower) {
        return false;
      }
    }
    if (track.pt() >= cascadeConfig.cDCAXiDaugthersCutPtRangeLower && track.pt() <= cascadeConfig.cDCAXiDaugthersCutPtRangeUpper) {
      if (track.cascDaughDCA() >= cascadeConfig.cDCAXiDaugthersCutPtDepMiddle) {
        return false;
      }
    }
    if (track.pt() >= cascadeConfig.cDCAXiDaugthersCutPtRangeUpper) {
      if (track.cascDaughDCA() >= cascadeConfig.cDCAXiDaugthersCutPtDepUpper) {
        return false;
      }
    }
    if (track.cascCosPA() <= std::cos(cascadeConfig.cCosPACascCutPtDepP0 - cascadeConfig.cCosPACascCutPtDepP1 * track.pt())) {
      return false;
    }

    if (track.cascTransRadius() >= cascadeConfig.cMaxCascradiuscut || track.cascTransRadius() <= cascadeConfig.cMinCascradiuscut) {
      return false;
    }
    if (std::abs(track.mXi() - cascadeConfig.cMassXiminus) >= cascadeConfig.cMasswindowCasccut) {
      return false;
    }

    return true;
  }

  bool pidSelector(float TPCNsigma, float TOFNsigma, const PidSelectionParam& params, bool tofAtHighPt, float trackPt, bool hasTOF)
  {
    // Bounds are signed offsets from the detector-specific mean; exclude both edges.
    const float centeredTPC = TPCNsigma - params.cMeanTPCnSigma;
    const bool passesTPCWindow = params.cMinTPCnSigma < centeredTPC && centeredTPC < params.cMaxTPCnSigma;
    if (!passesTPCWindow) {
      return false;
    }
    // Missing or bypassed TOF never vetoes a track that passes the TPC window.
    if (params.cByPassTOF || (tofAtHighPt && trackPt <= pidConfig.cMinTOFpt) || !hasTOF) {
      return true;
    }
    // Retain TOF-window OR combined acceptance; center both detectors for the latter.
    // A present Micro001 TOF value at +/-infinity is overflow, not missing TOF.
    const float centeredTOF = TOFNsigma - params.cMeanTOFnSigma;
    return (params.cMinTOFnSigma < centeredTOF && centeredTOF < params.cMaxTOFnSigma) ||
           (params.nsigmaCutCombined > 0 &&
            centeredTPC * centeredTPC + centeredTOF * centeredTOF < params.nsigmaCutCombined * params.nsigmaCutCombined);
  }

  // PID selection for the First Pion //
  template <typename T>
  bool selectionPIDPionFirst(const T& candidate)
  {
    // Use TPC alone without TOF. The pion TOF bypass does not affect the kaon veto.
    if (pidConfig.cKaonVetoPionFirst &&
        std::abs(candidate.tpcNSigmaKa()) < pidConfig.cKaonVetoNSigma &&
        (!candidate.hasTOF() || std::abs(candidate.tofNSigmaKa()) < pidConfig.cKaonVetoNSigma)) {
      return false;
    }

    const float tpcNsigmaPionFirst = candidate.tpcNSigmaPi();
    const float tofNsigmaPionFirst = candidate.tofNSigmaPi();
    float trackPt = candidate.pt();

    PidSelectionParam pionFirstParams = {.cMinTPCnSigma = pidConfig.cMintpcnSigmaPionFirst, .cMaxTPCnSigma = pidConfig.cMaxtpcnSigmaPionFirst, .cMeanTPCnSigma = pidConfig.cMeantpcnSigmaPionFirst, .cMinTOFnSigma = pidConfig.cMintofnSigmaPionFirst, .cMaxTOFnSigma = pidConfig.cMaxtofnSigmaPionFirst, .cMeanTOFnSigma = pidConfig.cMeantofnSigmaPionFirst, .cByPassTOF = pidConfig.cByPassTOFPionFirst, .nsigmaCutCombined = pidConfig.nsigmaCutCombinedPionFirst};

    return pidSelector(tpcNsigmaPionFirst, tofNsigmaPionFirst, pionFirstParams, pidConfig.tofAtHighPt, trackPt, candidate.hasTOF());
  }

  template <typename Candidate>
  bool selectionPIDLambda(const Candidate& candidate, bool isLambda)
  {
    const auto tpcPion = isLambda ? candidate.daughterTPCNSigmaNegPi() : candidate.daughterTPCNSigmaPosPi();
    const auto tofPion = isLambda ? candidate.daughterTOFNSigmaNegPi() : candidate.daughterTOFNSigmaPosPi();
    const auto tpcProton = isLambda ? candidate.daughterTPCNSigmaPosPr() : candidate.daughterTPCNSigmaNegPr();
    const auto tofProton = isLambda ? candidate.daughterTOFNSigmaPosPr() : candidate.daughterTOFNSigmaNegPr();
    PidSelectionParam pionParams = {.cMinTPCnSigma = pidConfig.cMintpcnSigmaPion, .cMaxTPCnSigma = pidConfig.cMaxtpcnSigmaPion, .cMeanTPCnSigma = pidConfig.cMeantpcnSigmaPion, .cMinTOFnSigma = pidConfig.cMintofnSigmaPion, .cMaxTOFnSigma = pidConfig.cMaxtofnSigmaPion, .cMeanTOFnSigma = pidConfig.cMeantofnSigmaPion, .cByPassTOF = pidConfig.cByPassTOFPion, .nsigmaCutCombined = pidConfig.nsigmaCutCombinedPion};
    PidSelectionParam protonParams = {.cMinTPCnSigma = pidConfig.cMintpcnSigmaProton, .cMaxTPCnSigma = pidConfig.cMaxtpcnSigmaProton, .cMeanTPCnSigma = pidConfig.cMeantpcnSigmaProton, .cMinTOFnSigma = pidConfig.cMintofnSigmaProton, .cMaxTOFnSigma = pidConfig.cMaxtofnSigmaProton, .cMeanTOFnSigma = pidConfig.cMeantofnSigmaProton, .cByPassTOF = pidConfig.cByPassTOFProton, .nsigmaCutCombined = pidConfig.nsigmaCutCombinedProton};
    return pidSelector(tpcPion, tofPion, pionParams, pidConfig.tofAtHighPt, candidate.pt(), hasSubsystemInfo(tofPion)) &&
           pidSelector(tpcProton, tofProton, protonParams, pidConfig.tofAtHighPt, candidate.pt(), hasSubsystemInfo(tofProton));
  }

  template <typename TCascade>
  bool selectionPIDCascades(const TCascade& candidate)
  {
    PidSelectionParam bachelorParams = {.cMinTPCnSigma = pidConfig.cMintpcnSigmaPionBachelor, .cMaxTPCnSigma = pidConfig.cMaxtpcnSigmaPionBachelor, .cMeanTPCnSigma = pidConfig.cMeantpcnSigmaPionBachelor, .cMinTOFnSigma = pidConfig.cMintofnSigmaPionBachelor, .cMaxTOFnSigma = pidConfig.cMaxtofnSigmaPionBachelor, .cMeanTOFnSigma = pidConfig.cMeantofnSigmaPionBachelor, .cByPassTOF = pidConfig.cByPassTOFPionBachelor, .nsigmaCutCombined = pidConfig.nsigmaCutCombinedPionBachelor};
    const auto tofBachelor = candidate.daughterTOFNSigmaBachPi();
    return pidSelector(candidate.daughterTPCNSigmaBachPi(), tofBachelor, bachelorParams, pidConfig.tofAtHighPt, candidate.pt(), hasSubsystemInfo(tofBachelor)) &&
           selectionPIDLambda(candidate, candidate.sign() < 0);
  }

  template <typename CollisionType, typename TCascade>
  float properLifetime(const CollisionType& collision, const TCascade& candidate)
  {
    float kSmallMomentumDenominator = 1e-6f; // To avoid division by zero, if momentum is extremely small, we consider it as 1e-6 GeV/c
    float dx = candidate.decayVtxX() - collision.posX();
    float dy = candidate.decayVtxY() - collision.posY();
    float dz = candidate.decayVtxZ() - collision.posZ();
    float l = std::sqrt(dx * dx + dy * dy + dz * dz);
    float p = std::sqrt(candidate.px() * candidate.px() + candidate.py() * candidate.py() + candidate.pz() * candidate.pz());
    auto properLifetime = (l / (p + kSmallMomentumDenominator)) * candidate.mXi();
    return properLifetime;
  }

  bool passesRapidityCut(double rapidity) const
  {
    return rapidity > primarytrackConfig.cfgRapidityMinCut.value && rapidity < primarytrackConfig.cfgRapidityMaxCut.value;
  }

  static float generatedXiPiMass(int motherId, int motherPDG, aod::StoredMcParticles const& particles)
  {
    const int64_t index = motherId - static_cast<int64_t>(particles.offset());
    if (index < 0 || index >= particles.size()) {
      LOGF(fatal, "Xi(1530) parent ID outside the source MC dataframe");
    }
    const auto original = particles.rawIteratorAt(index);
    if (original.pdgCode() != motherPDG) {
      LOGF(fatal, "Xi(1530) reduced parent does not match the source MC dataframe");
    }
    if (!original.has_daughters()) {
      return -1.f;
    }
    const auto ids = original.daughtersIds();
    const int64_t first = ids[0] - static_cast<int64_t>(particles.offset());
    if (first < 0 || first + 1 >= particles.size() || static_cast<int64_t>(ids[1]) - ids[0] != 1) {
      return -1.f;
    }
    const auto d1 = particles.rawIteratorAt(first);
    const auto d2 = particles.rawIteratorAt(first + 1);
    const int sign = original.pdgCode() > 0 ? 1 : -1;
    const bool xiFirst = d1.pdgCode() == sign * kXiMinus && d2.pdgCode() == sign * kPiPlus;
    const bool xiSecond = d2.pdgCode() == sign * kXiMinus && d1.pdgCode() == sign * kPiPlus;
    if (!xiFirst && !xiSecond) {
      return -1.f;
    }
    const std::array<std::array<double, 3>, 2> momenta{{{d1.px(), d1.py(), d1.pz()}, {d2.px(), d2.py(), d2.pz()}}};
    const std::array<double, 2> masses{xiFirst ? MassXiMinus : MassPiPlus, xiFirst ? MassPiPlus : MassXiMinus};
    return RecoDecay::m(momenta, masses);
  }

  // Build once per selected collision, not once per reconstructed pair.
  std::unordered_set<int> getInjectedMotherIds(aod::ResoMCParents_001 const& parents)
  {
    std::unordered_set<int> motherIds;
    if (!additionalConfig.cMCInjection) {
      return motherIds;
    }
    for (auto const& parent : parents) {
      if (std::abs(parent.pdgCode()) == XiStar && IsInjectedParent(parent)) {
        motherIds.insert(parent.originalMcParticleId());
      }
    }
    return motherIds;
  }

  template <bool IsMicro, typename Track>
  bool acceptPion(const Track& track)
  {
    return selectionPIDPionFirst(track) && primaryTrackCut<IsMicro>(track);
  }

  template <typename Cascade>
  bool acceptCascade(const Cascade& cascade, float lifetime)
  {
    if (!selectionPIDCascades(cascade) || !cascprimaryTrackCut(cascade) || !casctopCut(cascade)) {
      return false;
    }
    return !(lifetime >= cascadeConfig.cMaxProperLifetimeCut);
  }

  template <typename Cascade>
  float xiMass(const Cascade& cascade) const
  {
    return additionalConfig.cUseFixedMassXi.value ? cascadeConfig.cMassXiminus.value : cascade.mXi();
  }

  bool acceptMother(double rapidity, double pt, double mass) const
  {
    if (!passesRapidityCut(rapidity)) {
      return false;
    }
    if (additionalConfig.cfgCutsOnMother.value &&
        (pt >= additionalConfig.cMaxPtMotherCut.value || mass >= additionalConfig.cMaxMinvMotherCut.value)) {
      return false;
    }
    return true;
  }

  template <typename Collision>
  void fillMixedEventQA(const Collision& collision, float cent, std::size_t tracks, std::size_t cascades)
  {
    histos.fill(HIST("QAevent/hVertexZMixedE"), collision.posZ());
    histos.fill(HIST("QAevent/hMultiplicityPercentMixedE"), cent);
    histos.fill(HIST("QAevent/hCollisionIndexMixedE"), collision.globalIndex());
    histos.fill(HIST("QAevent/hnTrksMixedE"), tracks);
    histos.fill(HIST("QAevent/hnCascsMixedE"), cascades);
  }

  void fillRotatedBackground(float cent, int pionCharge, const LorentzVectorPtEtaPhiMass& pion, const LorentzVectorPtEtaPhiMass& xi)
  {
    const bool rotatePion = additionalConfig.cfgRotPion;
    const auto& daughter = rotatePion ? pion : xi;
    for (const auto& [angle, rotation] : backgroundRotations) {
      if (histoConfig.eventQA) {
        histos.fill(HIST("QAevent/hRotBkg"), angle);
      }
      const auto p3 = rotation * daughter.Vect();
      const LorentzVectorPtEtaPhiMass rotated{LorentzVectorSetXYZM(p3.X(), p3.Y(), p3.Z(), daughter.M())};
      const auto pair = rotatePion ? rotated + xi : pion + rotated;
      if (additionalConfig.cfgCutsOnMother &&
          (pair.Pt() >= additionalConfig.cMaxPtMotherCut || pair.M() >= additionalConfig.cMaxMinvMotherCut)) {
        continue;
      }
      if (pionCharge > 0) {
        histos.fill(HIST("h3Xi1530invmassRotDS"), cent, pair.Pt(), pair.M(), pair.Rapidity());
      } else {
        histos.fill(HIST("h3Xi1530invmassRotDSAnti"), cent, pair.Pt(), pair.M(), pair.Rapidity());
      }
    }
  }

  void fillMixedMass(float cent, int charge, const LorentzVectorPtEtaPhiMass& pair)
  {
    if (charge > 0) {
      histos.fill(HIST("h3Xi1530invmassME_DS"), cent, pair.Pt(), pair.M(), pair.Rapidity());
    } else if (charge < 0) {
      histos.fill(HIST("h3Xi1530invmassME_DSAnti"), cent, pair.Pt(), pair.M(), pair.Rapidity());
    }
  }

  // Recover the internal Lambda from stored V0s. The cascade already passed
  // the displaced V0-to-PV requirement.
  std::vector<LambdaCandidate> selectLambdas(const aod::ResoV0s& v0s)
  {
    std::vector<LambdaCandidate> selected;
    for (const auto& v0 : v0s) {
      const auto& ids = v0.indices();
      if (ids[0] < 0 || ids[1] < 0 || ids[0] == ids[1]) {
        continue;
      }
      for (const auto& isLambda : {true, false}) {
        const auto mass = isLambda ? v0.mLambda() : v0.mAntiLambda();
        if (std::abs(mass - MassLambda) < v0sConfig.cMasswindowV0cut && selectionPIDLambda(v0, isLambda)) {
          selected.push_back({.momentum = {v0.px(), v0.py(), v0.pz(), mass}, .daughters = {ids[0], ids[1]}, .sign = isLambda ? 1 : -1});
        }
      }
    }
    return selected;
  }

  static const LambdaCandidate* findInternalLambda(const aod::ResoCascade& cascade, const std::vector<LambdaCandidate>& lambdas)
  {
    const auto& ids = cascade.cascadeIndices();
    for (const auto& lambda : lambdas) {
      const auto& [pos, neg] = lambda.daughters;
      if (pos == ids[0] && neg == ids[1] && lambda.sign == -cascade.sign()) {
        return &lambda;
      }
    }
    return nullptr;
  }

  // The Xi and its V0s always come from the same event, even in mixed pairs.
  template <bool IsMix>
  void fillMassCorrelations(float cent, const LorentzVectorPtEtaPhiMass& xiPi, const LorentzVectorPtEtaPhiMass& pion,
                            const LorentzVectorPtEtaPhiMass& xi, int charge, const LambdaCandidate* lambda)
  {
    constexpr std::string_view Folder = IsMix ? "MassCorrelationME" : "MassCorrelation";
    constexpr auto SparseFolder = HIST(Folder) + HIST("/");
    constexpr auto MapFolder = HIST(Folder) + HIST("2D/");
    // Only the mass hypothesis changes: no extra kaon PID or rapidity cut.
    const LorentzVectorPtEtaPhiMass kaon(pion.Pt(), pion.Eta(), pion.Phi(), MassKaonCharged);
    const auto xiPiMass = xiPi.M();
    if (histoConfig.massCorrelation2DOnly) {
      histos.fill(MapFolder + HIST("hXiPiVsXiK"), xiPiMass, (xi + kaon).M());
    } else {
      histos.fill(SparseFolder + HIST("hXiPiVsXiK"), cent, xiPi.Pt(), xiPiMass, (xi + kaon).M(), charge);
    }

    if (!lambda) {
      return;
    }
    const auto lambdaKMass = (lambda->momentum + kaon).M();
    const auto lambdaPiMass = (lambda->momentum + pion).M();
    if (histoConfig.massCorrelation2DOnly) {
      histos.fill(MapFolder + HIST("hXiPiVsInternalLambdaK"), xiPiMass, lambdaKMass);
      histos.fill(MapFolder + HIST("hXiPiVsInternalLambdaPi"), xiPiMass, lambdaPiMass);
    } else {
      histos.fill(SparseFolder + HIST("hXiPiVsInternalLambdaK"), cent, xiPi.Pt(), xiPiMass, lambdaKMass, charge, lambda->sign);
      histos.fill(SparseFolder + HIST("hXiPiVsInternalLambdaPi"), cent, xiPi.Pt(), xiPiMass, lambdaPiMass, charge, lambda->sign);
    }
  }

  template <bool IsResoMicrotrack, bool IsMC, bool IsMix, typename CollisionType, typename centType, typename TracksType, typename TracksTypeCasc>
  void fillHistograms(const CollisionType& collision, const centType& inCent, const TracksType& dTracks1, const TracksTypeCasc& dTracks2,
                      const MixingCollision* cascadeCollision = nullptr,
                      const std::unordered_set<int>& injectedMotherIds = {},
                      aod::ResoMCTrackOrigins const* trackOrigins = nullptr,
                      const std::vector<LambdaCandidate>* lambdas = nullptr)
  {
    auto cent = inCent;

    if (histoConfig.eventQA) {
      if constexpr (!IsMix) {
        histos.fill(HIST("QAevent/hVertexZSameE"), collision.posZ());
        histos.fill(HIST("QAevent/hMultiplicityPercentSameE"), cent);
        histos.fill(HIST("QAevent/hCollisionIndexSameE"), collision.globalIndex());
        histos.fill(HIST("QAevent/hnTrksSameE"), dTracks1.size());
        histos.fill(HIST("QAevent/hnCascsSameE"), dTracks2.size());
      } else {
        fillMixedEventQA(collision, cent, dTracks1.size(), dTracks2.size());
      }
    }

    LorentzVectorPtEtaPhiMass lDecayDaughter1, lDecayDaughter2, lResonance;
    std::vector<int64_t> pionCandateIndicies = {};
    std::vector<int64_t> xiCandateIndicies = {};
    pionCandateIndicies.reserve(dTracks1.size());
    xiCandateIndicies.reserve(dTracks2.size());

    for (const auto& trk1 : dTracks1) {
      auto trk1ptPi = trk1.pt();
      const float trk1DCAXY = trk1.dcaXY();
      const float trk1DCAZ = trk1.dcaZ();
      const float trk1NSigmaPiTPC = trk1.tpcNSigmaPi();
      const float trk1NSigmaPiTOF = trk1.tofNSigmaPi();

      // QA before
      if constexpr (!IsMix) {
        if (histoConfig.pidPlots) {
          histos.fill(HIST("QAbefore/TPC_Nsigma_pi_first_all"), cent, trk1ptPi, trk1NSigmaPiTPC);
          if (trk1.hasTOF() && !std::isnan(trk1NSigmaPiTOF)) {
            histos.fill(HIST("QAbefore/TOF_Nsigma_pi_first_all"), cent, trk1ptPi, trk1NSigmaPiTOF);
            histos.fill(HIST("QAbefore/TOF_TPC_Map_pi_first_all"), trk1NSigmaPiTOF, trk1NSigmaPiTPC);
          }
        }
        if (histoConfig.additionalQAplots) {
          histos.fill(HIST("QAbefore/trkDCAxy_pi"), trk1ptPi, std::abs(trk1DCAXY));
          histos.fill(HIST("QAbefore/trkDCAz_pi"), trk1ptPi, std::abs(trk1DCAZ));
        }
      }
      if (!acceptPion<IsResoMicrotrack>(trk1)) {
        continue;
      }

      if constexpr (!IsMix) {
        if (histoConfig.pidPlots) {
          histos.fill(HIST("QAafter/TPC_Nsigma_pi_first_all"), cent, trk1ptPi, trk1NSigmaPiTPC);

          if (trk1.hasTOF() && !std::isnan(trk1NSigmaPiTOF)) {
            histos.fill(HIST("QAafter/TOF_Nsigma_pi_first_all"), cent, trk1ptPi, trk1NSigmaPiTOF);
            histos.fill(HIST("QAafter/TOF_TPC_Map_pi_first_all"), trk1NSigmaPiTOF, trk1NSigmaPiTPC);
          }
        }
        if (histoConfig.additionalQAplots) {
          histos.fill(HIST("QAafter/trkDCAxy_pi"), trk1ptPi, std::abs(trk1DCAXY));
          histos.fill(HIST("QAafter/trkDCAz_pi"), trk1ptPi, std::abs(trk1DCAZ));
        }
      }

      pionCandateIndicies.push_back(trk1.index());
    }

    for (const auto& trk2 : dTracks2) {
      // Kinematic variables for cascades
      auto trk2ptXi = trk2.pt();
      auto massLambdaCand = trk2.mLambda();
      auto massXiCand = trk2.mXi();
      auto trk2ProperLifetime = cascadeCollision ? properLifetime(*cascadeCollision, trk2) : properLifetime(collision, trk2);

      // Topological variables for cascades
      auto trk2DCAV0TopPV = trk2.dcav0topv();
      auto trk2DCAXY = trk2.dcaXYCascToPV();
      auto trk2DCAZ = trk2.dcaZCascToPV();
      auto trk2DCAV0sDougthers = trk2.daughDCA(); // V0s daughter DCA
      auto trk2DCACascDougthers = trk2.cascDaughDCA();
      auto trk2DCABachPV = trk2.dcabachtopv();
      auto trk2DCAPosPV = trk2.dcapostopv();
      auto trk2DCANegPV = trk2.dcanegtopv();
      auto trk2V0CosPA = trk2.v0CosPA();
      auto trk2CascCosPA = trk2.cascCosPA();
      auto trk2V0Radius = trk2.transRadius();
      auto trk2CascRadius = trk2.cascTransRadius();
      auto trks2NCrossedRowsPos = trk2.nCrossedRowsPos();
      auto trks2NCrossedRowsNeg = trk2.nCrossedRowsNeg();
      auto trks2NCrossedRowsBach = trk2.nCrossedRowsBach();

      // QA before selections
      float trk2NSigmaPiBachelorTPC = trk2.daughterTPCNSigmaBachPi();
      float trk2NSigmaPiBachelorTOF = trk2.daughterTOFNSigmaBachPi();

      // auto trk2ptPr = trk2.pt();
      float trk2NSigmaPrPosTPC = trk2.daughterTPCNSigmaPosPr();
      float trk2NSigmaPrNegTPC = trk2.daughterTPCNSigmaNegPr();

      float trk2NSigmaPrPosTOF = trk2.daughterTOFNSigmaPosPr();
      float trk2NSigmaPrNegTOF = trk2.daughterTOFNSigmaNegPr();

      // auto trk2ptPi = trk2.pt();
      float trk2NSigmaPiPosTPC = trk2.daughterTPCNSigmaPosPi();
      float trk2NSigmaPiNegTPC = trk2.daughterTPCNSigmaNegPi();

      float trk2NSigmaPiPosTOF = trk2.daughterTOFNSigmaPosPi();
      float trk2NSigmaPiNegTOF = trk2.daughterTOFNSigmaNegPi();

      if constexpr (!IsMix) {
        //// QA plots before the selection //
        //  --- PID QA
        if (histoConfig.pidPlots) {
          histos.fill(HIST("QAbefore/TPC_Nsigma_pi_bachelor_all"), cent, 0, trk2NSigmaPiBachelorTPC); // can't take pt information for the cascade secondary
          if (hasSubsystemInfo(trk2NSigmaPiBachelorTOF)) {
            histos.fill(HIST("QAbefore/TOF_TPC_Map_pi_bachelor_all"), trk2NSigmaPiBachelorTOF, trk2NSigmaPiBachelorTPC);
          }

          histos.fill(HIST("QAbefore/TPC_Nsigma_pr_all"), cent, 0, trk2NSigmaPrPosTPC);
          if (hasSubsystemInfo(trk2NSigmaPrPosTOF)) {
            histos.fill(HIST("QAbefore/TOF_TPC_Map_pr_all"), trk2NSigmaPrPosTOF, trk2NSigmaPrPosTPC);
          }

          histos.fill(HIST("QAbefore/TPC_Nsigma_antipr_all"), cent, 0, trk2NSigmaPrNegTPC);
          if (hasSubsystemInfo(trk2NSigmaPrNegTOF)) {
            histos.fill(HIST("QAbefore/TOF_TPC_Map_antipr_all"), trk2NSigmaPrNegTOF, trk2NSigmaPrNegTPC);
          }

          histos.fill(HIST("QAbefore/TPC_Nsigma_pi_all"), cent, 0, trk2NSigmaPiPosTPC);
          if (hasSubsystemInfo(trk2NSigmaPiPosTOF)) {
            histos.fill(HIST("QAbefore/TOF_TPC_Map_pi_all"), trk2NSigmaPiPosTOF, trk2NSigmaPiPosTPC);
          }

          histos.fill(HIST("QAbefore/TPC_Nsigma_piminus_all"), cent, 0, trk2NSigmaPiNegTPC);
          if (hasSubsystemInfo(trk2NSigmaPiNegTOF)) {
            histos.fill(HIST("QAbefore/TOF_TPC_Map_piminus_all"), trk2NSigmaPiNegTOF, trk2NSigmaPiNegTPC);
          }
        }

        if (histoConfig.additionalQAplots) {
          histos.fill(HIST("QAbefore/V0DCATopPV"), trk2ptXi, trk2DCAV0TopPV);
          histos.fill(HIST("QAbefore/trkDCAxy_xi"), trk2ptXi, std::abs(trk2DCAXY));
          histos.fill(HIST("QAbefore/trkDCAz_xi"), trk2ptXi, std::abs(trk2DCAZ));
          histos.fill(HIST("QAbefore/V0DCADoughter"), trk2ptXi, trk2DCAV0sDougthers);
          histos.fill(HIST("QAbefore/CascDCADoughter"), trk2ptXi, trk2DCACascDougthers);
          histos.fill(HIST("QAbefore/CascDCABachPV"), trk2ptXi, trk2DCABachPV);
          histos.fill(HIST("QAbefore/CascDCAPosPV"), trk2ptXi, trk2DCAPosPV);
          histos.fill(HIST("QAbefore/CascDCANegPV"), trk2ptXi, trk2DCANegPV);
          histos.fill(HIST("QAbefore/V0CosPA"), trk2ptXi, 1. - trk2V0CosPA);
          histos.fill(HIST("QAbefore/CascCosPA"), trk2ptXi, 1. - trk2CascCosPA);
          histos.fill(HIST("QAbefore/V0Radius"), trk2ptXi, trk2V0Radius);
          histos.fill(HIST("QAbefore/CascRadius"), trk2ptXi, trk2CascRadius);
          histos.fill(HIST("QAbefore/V0Mass"), trk2ptXi, massLambdaCand);
          histos.fill(HIST("QAbefore/CascMass"), trk2ptXi, massXiCand);
          histos.fill(HIST("QAbefore/ProperLifetime"), trk2ptXi, trk2ProperLifetime);
          histos.fill(HIST("QAbefore/NCrossedRowsPos"), trk2ptXi, trks2NCrossedRowsPos);
          histos.fill(HIST("QAbefore/NCrossedRowsNeg"), trk2ptXi, trks2NCrossedRowsNeg);
          histos.fill(HIST("QAbefore/NCrossedRowsBach"), trk2ptXi, trks2NCrossedRowsBach);
        }
      }

      if (!acceptCascade(trk2, trk2ProperLifetime)) {
        continue;
      }

      // QA after selections
      if constexpr (!IsMix) {
        //// QA plots after the selection
        //  --- PID QA
        if (histoConfig.pidPlots) {

          if (trk2.sign() < 0) {
            histos.fill(HIST("QAafter/TPC_Nsigma_pi_bachelor_all"), cent, 0, trk2NSigmaPiBachelorTPC); // not exist pt information in resocascade yet.
            if (hasSubsystemInfo(trk2NSigmaPiBachelorTOF)) {
              histos.fill(HIST("QAafter/TOF_TPC_Map_pi_bachelor_all"), trk2NSigmaPiBachelorTOF, trk2NSigmaPiBachelorTPC);
            }

            histos.fill(HIST("QAafter/TPC_Nsigma_pr_all"), cent, 0, trk2NSigmaPrPosTPC);
            if (hasSubsystemInfo(trk2NSigmaPrPosTOF)) {
              histos.fill(HIST("QAafter/TOF_TPC_Map_pr_all"), trk2NSigmaPrPosTOF, trk2NSigmaPrPosTPC);
            }

            histos.fill(HIST("QAafter/TPC_Nsigma_piminus_all"), cent, 0, trk2NSigmaPiNegTPC);
            if (hasSubsystemInfo(trk2NSigmaPiNegTOF)) {
              histos.fill(HIST("QAafter/TOF_TPC_Map_piminus_all"), trk2NSigmaPiNegTOF, trk2NSigmaPiNegTPC);
            }

          } else {

            histos.fill(HIST("QAafter/TPC_Nsigma_pi_bachelor_all"), cent, 0, trk2NSigmaPiBachelorTPC); // not exist pt information in resocascade yet.
            if (hasSubsystemInfo(trk2NSigmaPiBachelorTOF)) {
              histos.fill(HIST("QAafter/TOF_TPC_Map_pi_bachelor_all"), trk2NSigmaPiBachelorTOF, trk2NSigmaPiBachelorTPC);
            }

            histos.fill(HIST("QAafter/TPC_Nsigma_antipr_all"), cent, 0, trk2NSigmaPrNegTPC);
            if (hasSubsystemInfo(trk2NSigmaPrNegTOF)) {
              histos.fill(HIST("QAafter/TOF_TPC_Map_antipr_all"), trk2NSigmaPrNegTOF, trk2NSigmaPrNegTPC);
            }

            histos.fill(HIST("QAafter/TPC_Nsigma_pi_all"), cent, 0, trk2NSigmaPiPosTPC);
            if (hasSubsystemInfo(trk2NSigmaPiPosTOF)) {
              histos.fill(HIST("QAafter/TOF_TPC_Map_pi_all"), trk2NSigmaPiPosTOF, trk2NSigmaPiPosTPC);
            }
          }
        }
        if (histoConfig.additionalQAplots) {
          histos.fill(HIST("QAafter/V0DCATopPV"), trk2ptXi, trk2DCAV0TopPV);
          histos.fill(HIST("QAafter/trkDCAxy_xi"), trk2ptXi, std::abs(trk2DCAXY));
          histos.fill(HIST("QAafter/trkDCAz_xi"), trk2ptXi, std::abs(trk2DCAZ));
          histos.fill(HIST("QAafter/V0DCADoughter"), trk2ptXi, trk2DCAV0sDougthers);
          histos.fill(HIST("QAafter/CascDCADoughter"), trk2ptXi, trk2DCACascDougthers);
          histos.fill(HIST("QAafter/CascDCABachPV"), trk2ptXi, trk2DCABachPV);
          histos.fill(HIST("QAafter/CascDCAPosPV"), trk2ptXi, trk2DCAPosPV);
          histos.fill(HIST("QAafter/CascDCANegPV"), trk2ptXi, trk2DCANegPV);
          histos.fill(HIST("QAafter/V0CosPA"), trk2ptXi, 1. - trk2V0CosPA);
          histos.fill(HIST("QAafter/CascCosPA"), trk2ptXi, 1. - trk2CascCosPA);
          histos.fill(HIST("QAafter/V0Radius"), trk2ptXi, trk2V0Radius);
          histos.fill(HIST("QAafter/CascRadius"), trk2ptXi, trk2CascRadius);
          histos.fill(HIST("QAafter/V0Mass"), trk2ptXi, massLambdaCand);
          histos.fill(HIST("QAafter/CascMass"), trk2ptXi, massXiCand);
          histos.fill(HIST("QAafter/ProperLifetime"), trk2ptXi, trk2ProperLifetime);
          histos.fill(HIST("QAafter/NCrossedRowsPos"), trk2ptXi, trks2NCrossedRowsPos);
          histos.fill(HIST("QAafter/NCrossedRowsNeg"), trk2ptXi, trks2NCrossedRowsNeg);
          histos.fill(HIST("QAafter/NCrossedRowsBach"), trk2ptXi, trks2NCrossedRowsBach);
        }

        if (additionalConfig.studyStableXi) {
          const auto xiRapidity = LorentzVectorSetXYZM(trk2.px(), trk2.py(), trk2.pz(), massXiCand).Rapidity();
          if (trk2.sign() < 0) {
            histos.fill(HIST("h3XiinvmassDS"), cent, trk2ptXi, massXiCand, xiRapidity);
          } else if (trk2.sign() > 0) {
            histos.fill(HIST("h3XiinvmassDSAnti"), cent, trk2ptXi, massXiCand, xiRapidity);
          }
          if constexpr (IsMC) {
            if (trk2.pdgCode() == kXiMinus) {
              histos.fill(HIST("h3RecXiinvmass"), cent, trk2ptXi, massXiCand, xiRapidity);
            } else if (trk2.pdgCode() == -kXiMinus) {
              histos.fill(HIST("h3RecXiinvmassAnti"), cent, trk2ptXi, massXiCand, xiRapidity);
            }
          }
        }
      }

      xiCandateIndicies.push_back(trk2.index());
    }

    // Keep single-particle QA even when no pair can be formed.
    if (pionCandateIndicies.empty() || xiCandateIndicies.empty()) {
      return;
    }

    for (const auto& trk1cand : pionCandateIndicies) {
      auto pionCand = dTracks1.iteratorAt(trk1cand);
      for (const auto& trk2cand : xiCandateIndicies) {
        auto xiCand = dTracks2.iteratorAt(trk2cand);
        if constexpr (!IsMix) {
          const auto trackId = pionCand.trackId();
          const auto& daughterIds = xiCand.cascadeIndices();
          if (trackId >= 0 && (trackId == daughterIds[0] || trackId == daughterIds[1] || trackId == daughterIds[2])) {
            continue;
          }
        }
        auto pionCandPt = pionCand.pt();
        auto xiCandPt = xiCand.pt();
        const float massXiCand = xiMass(xiCand);

        lDecayDaughter1 = LorentzVectorPtEtaPhiMass(pionCandPt, pionCand.eta(), pionCand.phi(), massPi);
        lDecayDaughter2 = LorentzVectorPtEtaPhiMass(xiCandPt, xiCand.eta(), xiCand.phi(), massXiCand);

        lResonance = lDecayDaughter1 + lDecayDaughter2;
        auto lResonanceMass = lResonance.M();
        auto lResonancePt = lResonance.Pt();
        const auto lResonanceRapidity = lResonance.Rapidity();

        if (!acceptMother(lResonanceRapidity, lResonancePt, lResonanceMass)) {
          continue;
        }

        if (pionCand.sign() * xiCand.sign() < 0) { // Signal candidates
          bool directMatch = false;
          bool pionDecay = false;
          bool rejectFromDS = false;
          if constexpr (IsMC) {
            const int motherPDG = xiCand.motherPDG();
            const int motherSign = motherPDG > 0 ? 1 : -1;
            const int motherId = xiCand.motherId();
            const auto xic0Origin = getXic0Origin(collision.globalIndex(), motherId, motherPDG);
            const bool isXic0 = xic0Origin != RecoDecay::OriginType::None;
            const bool xiFromResonance = motherId >= 0 && (std::abs(motherPDG) == XiStar || isXic0) && xiCand.pdgCode() == motherSign * kXiMinus;
            const bool matchedPion = xiFromResonance && pionCand.pdgCode() == motherSign * kPiPlus &&
                                     pionCand.motherPDG() == motherPDG && pionCand.motherId() == motherId;
            bool matchedDecay = false;
            // The muon's direct mother is the pion. The collision-local sparse
            // links identify the resonance without changing the track label.
            if (xiFromResonance && pionCand.pdgCode() == motherSign * kMuonPlus && pionCand.trackId() >= 0 && trackOrigins) {
              for (auto const& origin : *trackOrigins) {
                if (origin.trackId() == pionCand.trackId() && origin.parentId() == motherId &&
                    origin.decayDepth() == 1 && origin.daughterPDG() == motherSign * kPiPlus) {
                  matchedDecay = true;
                  break;
                }
              }
            }
            // Both Xi_c origins are still background for Xi(1530).
            if (isXic0) {
              if (matchedPion || (matchedDecay && additionalConfig.cAcceptTrackDecay)) {
                const auto pt = additionalConfig.cUseTruthpT ? xiCand.motherPt() : lResonancePt;
                const auto y = additionalConfig.cUseTruthRapidity ? xiCand.motherRap() : lResonanceRapidity;
                if (motherSign > 0) {
                  fillXic0(xic0Origin, HIST("Rec"), pt, cent, lResonanceMass, y);
                } else {
                  fillXic0(xic0Origin, HIST("RecAnti"), pt, cent, lResonanceMass, y);
                }
              }
            } else {
              directMatch = matchedPion;
              pionDecay = matchedDecay;
            }
            if constexpr (requires { xiCand.hasValidMotherOrigin(); }) {
              // Veto only a confirmed injected common mother from another MC
              // collision. Keep natural signals, random combinations and rotation.
              rejectFromDS = rejectInjectedCollisionMismatch && directMatch && xiCand.hasValidMotherOrigin() &&
                             xiCand.hasMotherInjectionTag() && !xiCand.isMotherFromSameCollision();
            }
          }
          if constexpr (IsResoMicrotrack && !IsMC) {
            if (lambdas) {
              fillMassCorrelations<IsMix>(cent, lResonance, lDecayDaughter1, lDecayDaughter2, pionCand.sign(), findInternalLambda(xiCand, *lambdas));
            }
          }
          if constexpr (!IsMix) {
            if (pionCand.sign() > 0) {
              if (rejectFromDS) {
                histos.fill(HIST("h3Xi1530invmassCollisionMismatch"), cent, lResonancePt, lResonanceMass, lResonanceRapidity);
              } else {
                if (histoConfig.invMass1D) {
                  histos.fill(HIST("Xi1530invmassDS"), lResonanceMass);
                }
                histos.fill(HIST("h3Xi1530invmassDS"), cent, lResonancePt, lResonanceMass, lResonanceRapidity);
              }
            } else if (pionCand.sign() < 0) {
              if (rejectFromDS) {
                histos.fill(HIST("h3Xi1530invmassCollisionMismatchAnti"), cent, lResonancePt, lResonanceMass, lResonanceRapidity);
              } else {
                if (histoConfig.invMass1D) {
                  histos.fill(HIST("Xi1530invmassDSAnti"), lResonanceMass);
                }
                histos.fill(HIST("h3Xi1530invmassDSAnti"), cent, lResonancePt, lResonanceMass, lResonanceRapidity);
              }
            }
            fillRotatedBackground(cent, pionCand.sign(), lDecayDaughter1, lDecayDaughter2);
          } else {
            fillMixedMass(cent, pionCand.sign(), lResonance);
          }

          if constexpr (IsMC) {
            const int motherPDG = xiCand.motherPDG();
            const int motherSign = motherPDG > 0 ? 1 : -1;
            const int motherId = xiCand.motherId();
            const bool passesMotherCuts = (directMatch || pionDecay) &&
                                          (!additionalConfig.cMCInjection || injectedMotherIds.contains(motherId)) &&
                                          passesRapidityCut(xiCand.motherRap());
            if (pionDecay && passesMotherCuts) {
              histos.fill(HIST("h2RecXi1530PiToMu"), lResonancePt, lResonanceMass);
            }
            const bool acceptDecay = pionDecay && passesMotherCuts && additionalConfig.cAcceptTrackDecay;
            if (!directMatch && !acceptDecay) {
              if (pionCand.sign() > 0) {
                histos.fill(HIST("h3RecXi1530invmassBkg"), cent, lResonancePt, lResonanceMass, lResonanceRapidity);
              } else {
                histos.fill(HIST("h3RecXi1530invmassAntiBkg"), cent, lResonancePt, lResonanceMass, lResonanceRapidity);
              }
              continue;
            }
            if (!passesMotherCuts) {
              continue;
            }
            const auto lResonancePtMC = xiCand.motherPt();
            const auto lResonanceRapidityMC = xiCand.motherRap();
            if (histoConfig.truthQA) {
              const float trk1DCAXY = pionCand.dcaXY();
              const float trk1DCAZ = pionCand.dcaZ();
              const float trk1NSigmaPiTPC = pionCand.tpcNSigmaPi();
              const float trk1NSigmaPiTOF = pionCand.tofNSigmaPi();

              auto trk2DCAXY = xiCand.dcaXYCascToPV();
              auto trk2DCAZ = xiCand.dcaZCascToPV();
              auto trk2ProperLifetime = properLifetime(collision, xiCand);
              auto massLambdaCand = xiCand.mLambda();

              auto trk2DCAV0TopPV = xiCand.dcav0topv();
              auto trk2DCAV0sDougthers = xiCand.daughDCA(); // V0s daughter DCA
              auto trk2DCACascDougthers = xiCand.cascDaughDCA();
              auto trk2DCABachPV = xiCand.dcabachtopv();
              auto trk2DCAPosPV = xiCand.dcapostopv();
              auto trk2DCANegPV = xiCand.dcanegtopv();
              auto trk2V0CosPA = xiCand.v0CosPA();
              auto trk2CascCosPA = xiCand.cascCosPA();
              auto trk2V0Radius = xiCand.transRadius();
              auto trk2CascRadius = xiCand.cascTransRadius();
              auto trks2NCrossedRowsPos = xiCand.nCrossedRowsPos();
              auto trks2NCrossedRowsNeg = xiCand.nCrossedRowsNeg();
              auto trks2NCrossedRowsBach = xiCand.nCrossedRowsBach();

              // auto trk2ptPiBachelor = xiCand.pt();
              float trk2NSigmaPiBachelorTPC = xiCand.daughterTPCNSigmaBachPi();
              float trk2NSigmaPiBachelorTOF = xiCand.daughterTOFNSigmaBachPi();
              // auto trk2ptPr = xiCand.pt();
              float trk2NSigmaPrPosTPC = xiCand.daughterTPCNSigmaPosPr();
              float trk2NSigmaPrNegTPC = xiCand.daughterTPCNSigmaNegPr();

              float trk2NSigmaPrPosTOF = xiCand.daughterTOFNSigmaPosPr();
              float trk2NSigmaPrNegTOF = xiCand.daughterTOFNSigmaNegPr();

              // auto trk2ptPi = xiCand.pt();
              float trk2NSigmaPiPosTPC = xiCand.daughterTPCNSigmaPosPi();
              float trk2NSigmaPiNegTPC = xiCand.daughterTPCNSigmaNegPi();

              float trk2NSigmaPiPosTOF = xiCand.daughterTOFNSigmaPosPi();
              float trk2NSigmaPiNegTOF = xiCand.daughterTOFNSigmaNegPi();

              if (histoConfig.additionalQAplots) {
                histos.fill(HIST("QAMCTrue/trkDCAxy_pi"), pionCandPt, std::abs(trk1DCAXY));
                histos.fill(HIST("QAMCTrue/trkDCAz_pi"), pionCandPt, std::abs(trk1DCAZ));
                histos.fill(HIST("QAMCTrue/V0DCATopPV"), xiCandPt, trk2DCAV0TopPV);
                histos.fill(HIST("QAMCTrue/trkDCAxy_xi"), xiCandPt, std::abs(trk2DCAXY));
                histos.fill(HIST("QAMCTrue/trkDCAz_xi"), xiCandPt, std::abs(trk2DCAZ));

                histos.fill(HIST("QAMCTrue/V0DCADoughter"), xiCandPt, trk2DCAV0sDougthers);
                histos.fill(HIST("QAMCTrue/CascDCADoughter"), xiCandPt, trk2DCACascDougthers);
                histos.fill(HIST("QAMCTrue/CascDCABachPV"), xiCandPt, trk2DCABachPV);
                histos.fill(HIST("QAMCTrue/CascDCAPosPV"), xiCandPt, trk2DCAPosPV);
                histos.fill(HIST("QAMCTrue/CascDCANegPV"), xiCandPt, trk2DCANegPV);
                histos.fill(HIST("QAMCTrue/V0CosPA"), xiCandPt, 1. - trk2V0CosPA);
                histos.fill(HIST("QAMCTrue/CascCosPA"), xiCandPt, 1. - trk2CascCosPA);
                histos.fill(HIST("QAMCTrue/V0Radius"), xiCandPt, trk2V0Radius);
                histos.fill(HIST("QAMCTrue/CascRadius"), xiCandPt, trk2CascRadius);
                histos.fill(HIST("QAMCTrue/V0Mass"), xiCandPt, massLambdaCand);
                histos.fill(HIST("QAMCTrue/CascMass"), xiCandPt, xiCand.mXi());
                histos.fill(HIST("QAMCTrue/ProperLifetime"), xiCandPt, trk2ProperLifetime);
                histos.fill(HIST("QAMCTrue/NCrossedRowsPos"), xiCandPt, trks2NCrossedRowsPos);
                histos.fill(HIST("QAMCTrue/NCrossedRowsNeg"), xiCandPt, trks2NCrossedRowsNeg);
                histos.fill(HIST("QAMCTrue/NCrossedRowsBach"), xiCandPt, trks2NCrossedRowsBach);
              }

              if (histoConfig.pidPlots) {
                histos.fill(HIST("QAMCTrue/TPC_Nsigma_pi_first_all"), cent, pionCandPt, trk1NSigmaPiTPC);
                if (pionCand.hasTOF() && !std::isnan(trk1NSigmaPiTOF)) {
                  histos.fill(HIST("QAMCTrue/TOF_Nsigma_pi_first_all"), cent, pionCandPt, trk1NSigmaPiTOF);
                  histos.fill(HIST("QAMCTrue/TOF_TPC_Map_pi_first_all"), trk1NSigmaPiTOF, trk1NSigmaPiTPC);
                }

                histos.fill(HIST("QAMCTrue/TPC_Nsigma_pi_bachelor_all"), cent, 0, trk2NSigmaPiBachelorTPC); // not exist pt information in resocascade yet.
                if (hasSubsystemInfo(trk2NSigmaPiBachelorTOF)) {
                  histos.fill(HIST("QAMCTrue/TOF_TPC_Map_pi_bachelor_all"), trk2NSigmaPiBachelorTOF, trk2NSigmaPiBachelorTPC);
                }

                if (xiCand.sign() < 0) {
                  histos.fill(HIST("QAMCTrue/TPC_Nsigma_pr_all"), cent, 0, trk2NSigmaPrPosTPC);
                  if (hasSubsystemInfo(trk2NSigmaPrPosTOF)) {
                    histos.fill(HIST("QAMCTrue/TOF_TPC_Map_pr_all"), trk2NSigmaPrPosTOF, trk2NSigmaPrPosTPC);
                  }
                  histos.fill(HIST("QAMCTrue/TPC_Nsigma_piminus_all"), cent, 0, trk2NSigmaPiNegTPC);
                  if (hasSubsystemInfo(trk2NSigmaPiNegTOF)) {
                    histos.fill(HIST("QAMCTrue/TOF_TPC_Map_piminus_all"), trk2NSigmaPiNegTOF, trk2NSigmaPiNegTPC);
                  }
                } else {
                  histos.fill(HIST("QAMCTrue/TPC_Nsigma_antipr_all"), cent, 0, trk2NSigmaPrNegTPC);
                  if (hasSubsystemInfo(trk2NSigmaPrNegTOF)) {
                    histos.fill(HIST("QAMCTrue/TOF_TPC_Map_antipr_all"), trk2NSigmaPrNegTOF, trk2NSigmaPrNegTPC);
                  }
                  histos.fill(HIST("QAMCTrue/TPC_Nsigma_pi_all"), cent, 0, trk2NSigmaPiPosTPC);
                  if (hasSubsystemInfo(trk2NSigmaPiPosTOF)) {
                    histos.fill(HIST("QAMCTrue/TOF_TPC_Map_pi_all"), trk2NSigmaPiPosTOF, trk2NSigmaPiPosTPC);
                  }
                }
              }

            } // truthQA

            const auto selectedPt = additionalConfig.cUseTruthpT ? lResonancePtMC : lResonancePt;
            const auto selectedRapidity = additionalConfig.cUseTruthRapidity ? lResonanceRapidityMC : lResonanceRapidity;
            histos.fill(HIST("Xi1530Recinvmass"), lResonanceMass);
            if (motherSign > 0) {
              histos.fill(HIST("Xi1530Rec"), selectedPt, cent, lResonanceMass, selectedRapidity);
              histos.fill(HIST("h3RecXi1530invmass"), cent, selectedPt, lResonanceMass, selectedRapidity);
            } else {
              histos.fill(HIST("Xi1530RecAnti"), selectedPt, cent, lResonanceMass, selectedRapidity);
              histos.fill(HIST("h3RecXi1530invmassAnti"), cent, selectedPt, lResonanceMass, selectedRapidity);
            }
            if (doprocessMCMassResidual) {
              massResidualCandidates.push_back({motherId, motherPDG, cent, selectedPt, lResonanceMass});
            }
          } // is MC
        } else { // Bkg candidates
          if constexpr (!IsMix) {
            if (pionCand.sign() < 0) {
              if (histoConfig.invMass1D) {
                histos.fill(HIST("Xi1530invmassLS"), lResonanceMass);
              }
              histos.fill(HIST("h3Xi1530invmassLS"), cent, lResonancePt, lResonanceMass, lResonanceRapidity);
            } else if (pionCand.sign() > 0) {
              if (histoConfig.invMass1D) {
                histos.fill(HIST("Xi1530invmassLSAnti"), lResonanceMass);
              }
              histos.fill(HIST("h3Xi1530invmassLSAnti"), cent, lResonancePt, lResonanceMass, lResonanceRapidity);
            }
          }
        } // -> End if signal or bkg
      } // -> End loop over xi candidates
    } // -> End loop over pion and xi candidates
  } // -> End fillHistograms

  void processData(ResoCollisions::iterator const& resoCollision,
                   ResoTracks const& resoTracks,
                   aod::ResoCascades const& cascTracks)
  {
    histos.fill(HIST("QAevent/hLumiCollisions"), static_cast<int>(resoCollision.isRecINELgt0()));
    auto inCent = resoCollision.cent();
    // Version 001 stores the estimator chosen by cfgMultiplicityEstimator in the producer.
    const auto multiplicity = resoCollision.multiplicity();

    if (additionalConfig.cRecoINELgt0 && !resoCollision.isRecINELgt0()) { // Check reco INELgt0 (at least one PV track in |eta| < 1) about the collision
      return;
    }
    if (histoConfig.multQA) {
      histos.fill(HIST("multQA/h2MultCent"), inCent, multiplicity);
    }
    fillHistograms<false, false, false>(resoCollision, inCent, resoTracks, cascTracks);
  }

  // Only this optional input needs the row-aligned charm-origin extension.
  void processMCPromptXic0(TaggedParents const& parents)
  {
    xic0Origins.clear();
    for (const auto& parent : parents) {
      if (std::abs(parent.pdgCode()) != Pdg::kXiC0 ||
          (parent.charmOrigin() != RecoDecay::OriginType::Prompt && parent.charmOrigin() != RecoDecay::OriginType::NonPrompt) ||
          (additionalConfig.cMCInjection && !IsInjectedParent(parent)) || !passesRapidityCut(parent.y())) {
        continue;
      }
      const int sign = parent.pdgCode() > 0 ? 1 : -1;
      const int first = parent.daughterPDG1();
      const int second = parent.daughterPDG2();
      if ((first == sign * kXiMinus && second == sign * kPiPlus) ||
          (second == sign * kXiMinus && first == sign * kPiPlus)) {
        const auto key = std::make_tuple(parent.resoCollisionId(), parent.originalMcParticleId(), parent.pdgCode());
        xic0Origins.emplace(key, static_cast<RecoDecay::OriginType>(parent.charmOrigin()));
      }
    }
  }

  [[nodiscard]] RecoDecay::OriginType getXic0Origin(int64_t collisionId, int motherId, int motherPDG) const
  {
    if (std::abs(motherPDG) != Pdg::kXiC0 || xic0Origins.empty()) {
      return RecoDecay::OriginType::None;
    }
    const auto it = xic0Origins.find({collisionId, motherId, motherPDG});
    return it == xic0Origins.end() ? RecoDecay::OriginType::None : it->second;
  }

  template <typename HistName, typename... Values>
  void fillXic0(RecoDecay::OriginType origin, HistName name, Values... values)
  {
    if (origin == RecoDecay::OriginType::Prompt) {
      histos.fill(HIST("PromptXic0/") + name, values...);
    } else if (origin == RecoDecay::OriginType::NonPrompt) {
      histos.fill(HIST("NonPromptXic0/") + name, values...);
    }
  }

  // Calculate numerator for the Acceptance x Efficiency
  template <bool IsMicro, typename Tracks, typename Cascades>
  void fillRecoMC(ResoMCCols::iterator const& resoCollision, Cascades const& cascTracks,
                  Tracks const& resoTracks, aod::ResoMCParents_001 const& resoParents, aod::ResoMCTrackOrigins const& origins)
  {
    auto inCent = resoCollision.cent();
    const auto multiplicity = resoCollision.multiplicity();
    if ((additionalConfig.cRecoINELgt0 && !resoCollision.isRecINELgt0()) ||
        (additionalConfig.cMCINELgt0 && !resoCollision.isINELgt0()) ||
        (additionalConfig.cMCVtxIn10 && !resoCollision.isVtxIn10())) {
      return;
    }
    // The modular producer writes only selected reconstructed collisions.
    if (histoConfig.multQA) {
      histos.fill(HIST("multQA/h2MultCent"), inCent, multiplicity);
    }
    fillHistograms<IsMicro, true, false>(resoCollision, inCent, resoTracks, cascTracks, nullptr, getInjectedMotherIds(resoParents), &origins);
  }

  void processMC(ResoMCCols::iterator const& collision, MCCascades const& cascades,
                 MCTracks const& tracks, aod::ResoMCParents_001 const& parents, aod::ResoMCTrackOrigins const& origins)
  {
    fillRecoMC<false>(collision, cascades, tracks, parents, origins);
  }

  void processMCMicro(ResoMCCols::iterator const& collision, MCCascades const& cascades,
                      MCMicroTracks const& tracks, aod::ResoMCParents_001 const& parents, aod::ResoMCTrackOrigins const& origins)
  {
    fillRecoMC<true>(collision, cascades, tracks, parents, origins);
  }

  // A common direct mother needs only one flag lookup. Use the smaller cascade
  // extension so neither Full nor Micro001 requires a track flag table here.
  void processMCWithMotherFlags(ResoMCCols::iterator const& collision, MCCascadesWithFlags const& cascades,
                                MCTracks const& tracks, aod::ResoMCParents_001 const& parents, aod::ResoMCTrackOrigins const& origins)
  {
    fillRecoMC<false>(collision, cascades, tracks, parents, origins);
  }

  void processMCMicroWithMotherFlags(ResoMCCols::iterator const& collision, MCCascadesWithFlags const& cascades,
                                     MCMicroTracks const& tracks, aod::ResoMCParents_001 const& parents, aod::ResoMCTrackOrigins const& origins)
  {
    fillRecoMC<true>(collision, cascades, tracks, parents, origins);
  }

  void processMCMassResidual(aod::StoredMcParticles const& particles)
  {
    for (const auto& candidate : massResidualCandidates) {
      const auto trueMass = generatedXiPiMass(candidate.motherId, candidate.motherPDG, particles);
      if (trueMass > 0.f) {
        const auto residual = candidate.mass - trueMass;
        if (candidate.motherPDG > 0) {
          histos.fill(HIST("h4RecXi1530MassResidual"), candidate.centrality, candidate.pt, candidate.mass, residual);
        } else {
          histos.fill(HIST("h4RecXi1530MassResidualAnti"), candidate.centrality, candidate.pt, candidate.mass, residual);
        }
      }
    }
    massResidualCandidates.clear();
  }

  // Calculate denominator for the Acceptance x Efficiency, actually it is not Trueth info...
  void processMCTrue(ResoMCCols::iterator const& resoCollision,
                     aod::ResoMCParents_001 const& resoParents)
  {
    auto multiplicity = resoCollision.mcMultiplicity();
    auto inCent = resoCollision.cent();
    if ((additionalConfig.cRecoINELgt0 && !resoCollision.isRecINELgt0()) ||
        (additionalConfig.cMCINELgt0 && !resoCollision.isINELgt0()) ||
        (additionalConfig.cMCVtxIn10 && !resoCollision.isVtxIn10())) {
      return;
    }
    if (histoConfig.multQA) {
      histos.fill(HIST("multQA/h2MultCentMC"), inCent, multiplicity);
    }

    for (const auto& part : resoParents) { // loop over all pre-filtered MC particles
      const auto origin = getXic0Origin(resoCollision.globalIndex(), part.originalMcParticleId(), part.pdgCode());
      if (origin != RecoDecay::OriginType::None) {
        if (part.pdgCode() > 0) {
          fillXic0(origin, HIST("Gen"), part.pt(), inCent, multiplicity, part.y());
        } else {
          fillXic0(origin, HIST("GenAnti"), part.pt(), inCent, multiplicity, part.y());
        }
      }
      if (std::abs(part.pdgCode()) != XiStar) {
        continue;
      }
      if (additionalConfig.cMCInjection && !IsInjectedParent(part)) {
        continue;
      }
      if (!passesRapidityCut(part.y())) {
        continue;
      }
      bool pass1 = std::abs(part.daughterPDG1()) == kPiPlus || std::abs(part.daughterPDG2()) == kPiPlus;
      bool pass2 = std::abs(part.daughterPDG1()) == kXiMinus || std::abs(part.daughterPDG2()) == kXiMinus;

      if (!pass1 || !pass2) {
        continue;
      }

      if (part.pdgCode() > 0) {
        histos.fill(HIST("h3Xi1530Gen"), part.pt(), inCent, multiplicity, part.y());
      } else {
        histos.fill(HIST("h3Xi1530GenAnti"), part.pt(), inCent, multiplicity, part.y());
      }
    }
  }

  void fillDataMicro(ResoCollisions::iterator const& resoCollision, ResoMicroTracks const& resomicrotracks,
                     aod::ResoCascades const& cascTracks, const aod::ResoV0s* v0s)
  {
    // Full owns the count when both same-event data paths are enabled.
    if (!doprocessData) {
      histos.fill(HIST("QAevent/hLumiCollisions"), static_cast<int>(resoCollision.isRecINELgt0()));
    }
    const auto multiplicity = resoCollision.multiplicity();
    auto inCent = resoCollision.cent();
    if (additionalConfig.cRecoINELgt0 && !resoCollision.isRecINELgt0()) { // Check reco INELgt0 (at least one PV track in |eta| < 1) about the collision
      return;
    }
    if (histoConfig.multQA) {
      histos.fill(HIST("multQA/h2MultCent"), inCent, multiplicity);
    }
    std::vector<LambdaCandidate> lambdas;
    if (v0s && resomicrotracks.size() > 0 && cascTracks.size() > 0) {
      lambdas = selectLambdas(*v0s);
    }
    fillHistograms<true, false, false>(resoCollision, inCent, resomicrotracks, cascTracks, nullptr, {}, nullptr, v0s ? &lambdas : nullptr);
  }

  void processDataMicro(ResoCollisions::iterator const& collision, ResoMicroTracks const& tracks, aod::ResoCascades const& cascades)
  {
    fillDataMicro(collision, tracks, cascades, nullptr);
  }

  void processMassCorrelation(ResoCollisions::iterator const& collision, ResoMicroTracks const& tracks,
                              aod::ResoCascades const& cascades, aod::ResoV0s const& v0s)
  {
    fillDataMicro(collision, tracks, cascades, &v0s);
  }

  using BinningTypeVtxZT0M = ColumnBinningPolicy<aod::collision::PosZ, aod::resocollision::Cent>;
  void processMEMicro(ResoCollisions const& resoCollisions,
                      ResoMicroTracks const& resomicrotracks,
                      aod::ResoCascades const& cascTracks)
  {
    if (mixingConfig.nEvtMixing <= 0) {
      return;
    }
    auto tracksTuple = std::make_tuple(resomicrotracks, cascTracks);

    BinningTypeVtxZT0M colBinning{{mixingConfig.cfgVtxBins, mixingConfig.cfgMultBins}};
    Pair<ResoCollisions, ResoMicroTracks, aod::ResoCascades, BinningTypeVtxZT0M> pairs{colBinning, mixingConfig.nEvtMixing, -1, resoCollisions, tracksTuple, &cache};

    for (const auto& [collision1, tracks1, collision2, tracks2] : pairs) {

      const auto multiplicity = collision1.multiplicity();
      auto inCent = collision1.cent();
      if (additionalConfig.cRecoINELgt0 && (!collision1.isRecINELgt0() || !collision2.isRecINELgt0())) {
        continue;
      }
      if (!std::isfinite(collision1.bMagField()) || collision1.bMagField() != collision2.bMagField()) {
        continue;
      }
      if (histoConfig.multQA) {
        histos.fill(HIST("multQA/h2MultCentME"), inCent, multiplicity);
      }
      const MixingCollision cascadeCollision{.x = collision2.posX(), .y = collision2.posY(), .z = collision2.posZ(), .centrality = collision2.cent(), .multiplicity = collision2.multiplicity(), .index = collision2.globalIndex()};
      fillHistograms<true, false, true>(collision1, inCent, tracks1, tracks2, &cascadeCollision);
    }
  }

  std::vector<MixingPion> prepareMixingPions(const ResoMicroTracks& tracks)
  {
    std::vector<MixingPion> pions;
    pions.reserve(tracks.size());
    for (const auto& track : tracks) {
      if (acceptPion<true>(track)) {
        pions.push_back({.pt = track.pt(), .eta = track.eta(), .phi = track.phi(), .charge = track.sign()});
      }
    }
    return pions;
  }

  // Local to this collision: the Lambda pointer never enters the mixing pool.
  struct MixingCascade {
    LorentzVectorPtEtaPhiMass momentum;
    int charge = 0;
    const LambdaCandidate* lambda = nullptr;
  };

  std::vector<MixingCascade> selectMixingCascades(const MixingCollision& current, const aod::ResoCascades& cascades,
                                                  const std::vector<LambdaCandidate>& lambdas)
  {
    std::vector<MixingCascade> selected;
    selected.reserve(cascades.size());
    for (const auto& cascade : cascades) {
      if (acceptCascade(cascade, properLifetime(current, cascade))) {
        const auto* lambda = lambdas.empty() ? nullptr : findInternalLambda(cascade, lambdas);
        selected.push_back({.momentum = {cascade.pt(), cascade.eta(), cascade.phi(), xiMass(cascade)}, .charge = cascade.sign(), .lambda = lambda});
      }
    }
    return selected;
  }

  void fillSelectedMixedPairs(const MixingEvent& previous, const std::vector<MixingCascade>& selected, bool withCorrelations)
  {
    const auto cent = previous.collision.centrality;
    for (const auto& track : previous.pions) {
      const LorentzVectorPtEtaPhiMass pion(track.pt, track.eta, track.phi, massPi);
      for (const auto& [xi, charge, lambda] : selected) {
        const auto pair = pion + xi;
        if (!acceptMother(pair.Rapidity(), pair.Pt(), pair.M()) || track.charge * charge >= 0) {
          continue;
        }
        if (withCorrelations) {
          fillMassCorrelations<true>(cent, pair, pion, xi, track.charge, lambda);
        }
        fillMixedMass(cent, track.charge, pair);
      }
    }
  }

  // Cross-DF mixing on module v001 input; no legacy Reso*DF merger is needed.
  // History is local to this task instance. Use inputs from one run/condition set.
  void mixAcrossDF(ResoCollisions::iterator const& collision, ResoMicroTracks const& tracks,
                   aod::ResoCascades const& cascades, aod::ResoV0s const* v0s)
  {
    if (mixingConfig.nEvtMixing <= 0 || !std::isfinite(collision.bMagField())) {
      return;
    }
    if (mixingBField != collision.bMagField()) {
      mixingPools.clear();
      mixingBField = collision.bMagField();
    }
    // Rejected collisions must not evict eligible partners from the FIFO.
    if (additionalConfig.cRecoINELgt0 && !collision.isRecINELgt0()) {
      return;
    }
    BinningTypeVtxZT0M binning{{mixingConfig.cfgVtxBins, mixingConfig.cfgMultBins}};
    const int bin = binning.getBin(std::make_tuple(collision.posZ(), collision.cent()));
    if (bin < 0) {
      return;
    }
    const MixingCollision current{.x = collision.posX(), .y = collision.posY(), .z = collision.posZ(), .centrality = collision.cent(), .multiplicity = collision.multiplicity(), .index = collision.globalIndex()};
    // Only the current cascade side needs V0s. Reuse them across mixing partners.
    std::vector<LambdaCandidate> lambdas;
    if (v0s && cascades.size() > 0) {
      lambdas = selectLambdas(*v0s);
    }
    // The Xi cuts and lifetime use only the current collision and its own PV.
    const auto selected = selectMixingCascades(current, cascades, lambdas);
    auto& pool = mixingPools[bin];
    for (const auto& previous : pool) {
      const auto& anchor = previous.collision;
      if (histoConfig.multQA) {
        histos.fill(HIST("multQA/h2MultCentME"), anchor.centrality, anchor.multiplicity);
      }
      if (histoConfig.eventQA) {
        fillMixedEventQA(anchor, anchor.centrality, previous.rawCount, cascades.size());
      }
      if (!selected.empty() && !previous.pions.empty()) {
        fillSelectedMixedPairs(previous, selected, v0s != nullptr);
      }
    }
    // Insert after mixing: DF-local row IDs may repeat, but no event mixes with itself.
    pool.push_back({.collision = current, .pions = prepareMixingPions(tracks), .rawCount = static_cast<std::size_t>(tracks.size())});
    while (pool.size() > static_cast<std::size_t>(mixingConfig.nEvtMixing.value)) {
      pool.pop_front();
    }
  }

  void processMEDF(ResoCollisions::iterator const& collision, ResoMicroTracks const& tracks, aod::ResoCascades const& cascades)
  {
    mixAcrossDF(collision, tracks, cascades, nullptr);
  }

  void processMassCorrelationMEDF(ResoCollisions::iterator const& collision, ResoMicroTracks const& tracks,
                                  aod::ResoCascades const& cascades, aod::ResoV0s const& v0s)
  {
    mixAcrossDF(collision, tracks, cascades, histoConfig.fillMassCorrelationME ? &v0s : nullptr);
  }

  PROCESS_SWITCH(Xi1530Analysisqa, processData, "Process Event for Data", false);
  // Keep the original switch name. Prepare both origin tags before the reco and generated callbacks.
  PROCESS_SWITCH(Xi1530Analysisqa, processMCPromptXic0, "Separate prompt and non-prompt Xi_c0 and anti-Xi_c0 -> Xi pi in the enabled MC processes (requires RESOMCPARORIGIN)", false);
  PROCESS_SWITCH(Xi1530Analysisqa, processMC, "Process Event for MC (Reconstructed)", false);
  PROCESS_SWITCH(Xi1530Analysisqa, processMCMicro, "Process Event for MC (Reconstructed MicroTrack 001)", false);
  PROCESS_SWITCH(Xi1530Analysisqa, processMCWithMotherFlags, "Full MC with cascade flags for optional rejection of injected collision mismatches", false);
  PROCESS_SWITCH(Xi1530Analysisqa, processMCMicroWithMotherFlags, "Micro001 MC with cascade flags for optional rejection of injected collision mismatches", false);
  // DPL runs switches in declaration order. Consume matched candidates after reco, within the same dataframe.
  PROCESS_SWITCH(Xi1530Analysisqa, processMCMassResidual, "Fill the daughter-pair mass residual using original MC particles", false);
  PROCESS_SWITCH(Xi1530Analysisqa, processMCTrue, "Process Event for MC (Generated)", false);
  PROCESS_SWITCH(Xi1530Analysisqa, processDataMicro, "Process Event for Data (MicroTrack)", false);
  PROCESS_SWITCH(Xi1530Analysisqa, processMassCorrelation, "Micro001 data with XiK and internal Lambda mass correlations instead of processDataMicro", false);
  PROCESS_SWITCH(Xi1530Analysisqa, processMEMicro, "Process EventMixing (MicroTrack) ", false);
  PROCESS_SWITCH(Xi1530Analysisqa, processMEDF, "Process cross-DF EventMixing (MicroTrack 001)", false);
  PROCESS_SWITCH(Xi1530Analysisqa, processMassCorrelationMEDF, "Cross-DF mixing with mass correlations instead of processMEDF (MicroTrack 001)", false);
};

WorkflowSpec defineDataProcessing(ConfigContext const& context)
{
  return WorkflowSpec{adaptAnalysisTask<Xi1530Analysisqa>(context)};
}
