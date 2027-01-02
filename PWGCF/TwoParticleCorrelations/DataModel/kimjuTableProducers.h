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

/// \file   kimjuTableProducers.h
/// \author Jungeol Kim jungeol.kim@cern.ch
/// \since  2026-08-18
/// \brief  Header for the Kimju Table Producers & QA/Efficiency Task

#ifndef KIMJU_TABLE_PRODUCERS_H_
#define KIMJU_TABLE_PRODUCERS_H_

#include <array>
#include <cstddef>
#include <cmath>
#include <cstdint>
#include <memory>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

// ROOT / TPDGCode
#include <TPDGCode.h>
#include <TMCProcess.h>
#include <TPDGCode.h>

// O2 Framework & DataModel includes
#include "Framework/AnalysisDataModel.h"
#include "Framework/AnalysisTask.h"
#include "Framework/HistogramRegistry.h"
#include "Framework/O2DatabasePDGPlugin.h"
#include "Framework/StaticFor.h"
#include "Framework/runDataProcessing.h"
#include "ReconstructionDataFormats/Track.h"

// Common Analysis DataModel & Tools
#include "Common/Core/TrackSelection.h"
#include "Common/Core/TrackSelectionDefaults.h"
#include "Common/CCDB/EventSelectionParams.h"
#include "Common/DataModel/Centrality.h"
#include "Common/DataModel/EventSelection.h"
#include "Common/DataModel/FT0Corrected.h"
#include "Common/DataModel/McCollisionExtra.h"
#include "Common/DataModel/Multiplicity.h"
//#include "Common/DataModel/PIDResponse.h" // Old method
#include "Common/DataModel/PIDResponseTOF.h"
#include "Common/DataModel/PIDResponseTPC.h"
#include "Common/DataModel/TrackSelectionTables.h"
#include "PWGLF/DataModel/LFParticleIdentification.h"
#include "PWGLF/DataModel/mcCentrality.h"
#include "PWGLF/Utils/inelGt.h"

// --------------------------------------------------------------------------------------------------------------------
// 0. CONSTANTS & HISTOGRAM NAME ARRAYS
// --------------------------------------------------------------------------------------------------------------------

static constexpr int NCharges = 2;
static constexpr o2::track::PID::ID Np = 9;
static constexpr o2::track::PID::ID NpCharge = Np * NCharges;

static constexpr const char* pT[Np] = {"e", "#mu", "#pi", "K", "p", "d", "t", "{}^{3}He", "#alpha"};
static constexpr const char* pN[Np] = {"el", "mu", "pi", "ka", "pr", "de", "tr", "he", "al"};
static constexpr const char* cN[NCharges] = {"pos", "neg"};

static constexpr const char* pTCharge[NpCharge] = {"e^{+}", "#mu^{+}", "#pi^{+}", "K^{+}", "p", "d", "t", "{}^{3}He", "#alpha",
                                                   "e^{-}", "#mu^{-}", "#pi^{-}", "K^{-}", "#bar{p}", "#bar{d}", "#bar{t}", "{}^{3}#bar{He}", "#bar{#alpha}"};

static constexpr const char* pNCharge[NpCharge] = {"pos/el", "pos/mu", "pos/pi", "pos/ka", "pos/pr", "pos/de", "pos/tr", "pos/he", "pos/al",
                                                   "neg/el", "neg/mu", "neg/pi", "neg/ka", "neg/pr", "neg/de", "neg/tr", "neg/he", "neg/al"};

// PDG Codes for positive & negative particles (Index 0..8: Pos, Index 9..17: Neg)
static constexpr int PDGs[NpCharge] = {
  -kElectron, -kMuonMinus, kPiPlus, kKPlus, kProton, 1000010020, 1000010030, 1000020030, 1000020040, // Pos: e+, mu+, pi+, K+, p, d, t, 3He, alpha
   kElectron,  kMuonMinus, -kPiPlus, -kKPlus, -kProton, -1000010020, -1000010030, -1000020030, -1000020040 // Neg: e-, mu-, pi-, K-, pbar, dbar, tbar, 3Hebar, alphabar
};

// DCA Separated Histogram Names (2D: pt vs dcaXY) - Validated against spectraTOF
static constexpr std::string_view hdcaxyprm[NpCharge] = {
  "dcaxyprm/pos/el", "dcaxyprm/pos/mu", "dcaxyprm/pos/pi",
  "dcaxyprm/pos/ka", "dcaxyprm/pos/pr", "dcaxyprm/pos/de",
  "dcaxyprm/pos/tr", "dcaxyprm/pos/he", "dcaxyprm/pos/al",
  "dcaxyprm/neg/el", "dcaxyprm/neg/mu", "dcaxyprm/neg/pi",
  "dcaxyprm/neg/ka", "dcaxyprm/neg/pr", "dcaxyprm/neg/de",
  "dcaxyprm/neg/tr", "dcaxyprm/neg/he", "dcaxyprm/neg/al"
};

static constexpr std::string_view hdcaxymat[NpCharge] = {
  "dcaxymat/pos/el", "dcaxymat/pos/mu", "dcaxymat/pos/pi",
  "dcaxymat/pos/ka", "dcaxymat/pos/pr", "dcaxymat/pos/de",
  "dcaxymat/pos/tr", "dcaxymat/pos/he", "dcaxymat/pos/al",
  "dcaxymat/neg/el", "dcaxymat/neg/mu", "dcaxymat/neg/pi",
  "dcaxymat/neg/ka", "dcaxymat/neg/pr", "dcaxymat/neg/de",
  "dcaxymat/neg/tr", "dcaxymat/neg/he", "dcaxymat/neg/al"
};

static constexpr std::string_view hdcaxystr[NpCharge] = {
  "dcaxystr/pos/el", "dcaxystr/pos/mu", "dcaxystr/pos/pi",
  "dcaxystr/pos/ka", "dcaxystr/pos/pr", "dcaxystr/pos/de",
  "dcaxystr/pos/tr", "dcaxystr/pos/he", "dcaxystr/pos/al",
  "dcaxystr/neg/el", "dcaxystr/neg/mu", "dcaxystr/neg/pi",
  "dcaxystr/neg/ka", "dcaxystr/neg/pr", "dcaxystr/neg/de",
  "dcaxystr/neg/tr", "dcaxystr/neg/he", "dcaxystr/neg/al"
};

// Tracking Efficiency Histograms (2D: pt vs mult) - spectraTOF Standard (num vs den vs dengoodev)
static constexpr std::string_view hpt_num_prm[NpCharge] = {
  "MC/el/pos/prm/pt/num", "MC/mu/pos/prm/pt/num", "MC/pi/pos/prm/pt/num",
  "MC/ka/pos/prm/pt/num", "MC/pr/pos/prm/pt/num", "MC/de/pos/prm/pt/num",
  "MC/tr/pos/prm/pt/num", "MC/he/pos/prm/pt/num", "MC/al/pos/prm/pt/num",
  "MC/el/neg/prm/pt/num", "MC/mu/neg/prm/pt/num", "MC/pi/neg/prm/pt/num",
  "MC/ka/neg/prm/pt/num", "MC/pr/neg/prm/pt/num", "MC/de/neg/prm/pt/num",
  "MC/tr/neg/prm/pt/num", "MC/he/neg/prm/pt/num", "MC/al/neg/prm/pt/num"
};

static constexpr std::string_view hpt_den_prm[NpCharge] = {
  "MC/el/pos/prm/pt/den", "MC/mu/pos/prm/pt/den", "MC/pi/pos/prm/pt/den",
  "MC/ka/pos/prm/pt/den", "MC/pr/pos/prm/pt/den", "MC/de/pos/prm/pt/den",
  "MC/tr/pos/prm/pt/den", "MC/he/pos/prm/pt/den", "MC/al/pos/prm/pt/den",
  "MC/el/neg/prm/pt/den", "MC/mu/neg/prm/pt/den", "MC/pi/neg/prm/pt/den",
  "MC/ka/neg/prm/pt/den", "MC/pr/neg/prm/pt/den", "MC/de/neg/prm/pt/den",
  "MC/tr/neg/prm/pt/den", "MC/he/neg/prm/pt/den", "MC/al/neg/prm/pt/den"
};

static constexpr std::string_view hpt_den_prm_goodev[NpCharge] = {
  "MC/el/pos/prm/pt/dengoodev", "MC/mu/pos/prm/pt/dengoodev", "MC/pi/pos/prm/pt/dengoodev",
  "MC/ka/pos/prm/pt/dengoodev", "MC/pr/pos/prm/pt/dengoodev", "MC/de/pos/prm/pt/dengoodev",
  "MC/tr/pos/prm/pt/dengoodev", "MC/he/pos/prm/pt/dengoodev", "MC/al/pos/prm/pt/dengoodev",
  "MC/el/neg/prm/pt/dengoodev", "MC/mu/neg/prm/pt/dengoodev", "MC/pi/neg/prm/pt/dengoodev",
  "MC/ka/neg/prm/pt/dengoodev", "MC/pr/neg/prm/pt/dengoodev", "MC/de/neg/prm/pt/dengoodev",
  "MC/tr/neg/prm/pt/dengoodev", "MC/he/neg/prm/pt/dengoodev", "MC/al/neg/prm/pt/dengoodev"
};

// Data Inclusive DCA Histograms (3D: pt vs dcaXY vs mult, 2D: pt vs dcaZ)
static constexpr std::string_view hdcaxy[NpCharge] = {
  "dcaxy/pos/el", "dcaxy/pos/mu", "dcaxy/pos/pi",
  "dcaxy/pos/ka", "dcaxy/pos/pr", "dcaxy/pos/de",
  "dcaxy/pos/tr", "dcaxy/pos/he", "dcaxy/pos/al",
  "dcaxy/neg/el", "dcaxy/neg/mu", "dcaxy/neg/pi",
  "dcaxy/neg/ka", "dcaxy/neg/pr", "dcaxy/neg/de",
  "dcaxy/neg/tr", "dcaxy/neg/he", "dcaxy/neg/al"
};

static constexpr std::string_view hdcaz[NpCharge] = {
  "dcaz/pos/el", "dcaz/pos/mu", "dcaz/pos/pi",
  "dcaz/pos/ka", "dcaz/pos/pr", "dcaz/pos/de",
  "dcaz/pos/tr", "dcaz/pos/he", "dcaz/pos/al",
  "dcaz/neg/el", "dcaz/neg/mu", "dcaz/neg/pi",
  "dcaz/neg/ka", "dcaz/neg/pr", "dcaz/neg/de",
  "dcaz/neg/tr", "dcaz/neg/he", "dcaz/neg/al"
};

static constexpr std::string_view hdcaxyphi[NpCharge] = {
  "dcaxyphi/pos/el", "dcaxyphi/pos/mu", "dcaxyphi/pos/pi",
  "dcaxyphi/pos/ka", "dcaxyphi/pos/pr", "dcaxyphi/pos/de",
  "dcaxyphi/pos/tr", "dcaxyphi/pos/he", "dcaxyphi/pos/al",
  "dcaxyphi/neg/el", "dcaxyphi/neg/mu", "dcaxyphi/neg/pi",
  "dcaxyphi/neg/ka", "dcaxyphi/neg/pr", "dcaxyphi/neg/de",
  "dcaxyphi/neg/tr", "dcaxyphi/neg/he", "dcaxyphi/neg/al"
};

// Data PID Histograms (TPC & TOF nSigma, Delta, TPC-TOF)
static constexpr std::string_view hnsigmatpc[NpCharge] = {
  "nsigmatpc/pos/el", "nsigmatpc/pos/mu", "nsigmatpc/pos/pi",
  "nsigmatpc/pos/ka", "nsigmatpc/pos/pr", "nsigmatpc/pos/de",
  "nsigmatpc/pos/tr", "nsigmatpc/pos/he", "nsigmatpc/pos/al",
  "nsigmatpc/neg/el", "nsigmatpc/neg/mu", "nsigmatpc/neg/pi",
  "nsigmatpc/neg/ka", "nsigmatpc/neg/pr", "nsigmatpc/neg/de",
  "nsigmatpc/neg/tr", "nsigmatpc/neg/he", "nsigmatpc/neg/al"
};

static constexpr std::string_view hnsigmatof[NpCharge] = {
  "nsigmatof/pos/el", "nsigmatof/pos/mu", "nsigmatof/pos/pi",
  "nsigmatof/pos/ka", "nsigmatof/pos/pr", "nsigmatof/pos/de",
  "nsigmatof/pos/tr", "nsigmatof/pos/he", "nsigmatof/pos/al",
  "nsigmatof/neg/el", "nsigmatof/neg/mu", "nsigmatof/neg/pi",
  "nsigmatof/neg/ka", "nsigmatof/neg/pr", "nsigmatof/neg/de",
  "nsigmatof/neg/tr", "nsigmatof/neg/he", "nsigmatof/neg/al"
};

static constexpr std::string_view hdeltatpc[NpCharge] = {
  "deltatpc/pos/el", "deltatpc/pos/mu", "deltatpc/pos/pi",
  "deltatpc/pos/ka", "deltatpc/pos/pr", "deltatpc/pos/de",
  "deltatpc/pos/tr", "deltatpc/pos/he", "deltatpc/pos/al",
  "deltatpc/neg/el", "deltatpc/neg/mu", "deltatpc/neg/pi",
  "deltatpc/neg/ka", "deltatpc/neg/pr", "deltatpc/neg/de",
  "deltatpc/neg/tr", "deltatpc/neg/he", "deltatpc/neg/al"
};

static constexpr std::string_view hdeltatof[NpCharge] = {
  "deltatof/pos/el", "deltatof/pos/mu", "deltatof/pos/pi",
  "deltatof/pos/ka", "deltatof/pos/pr", "deltatof/pos/de",
  "deltatof/pos/tr", "deltatof/pos/he", "deltatof/pos/al",
  "deltatof/neg/el", "deltatof/neg/mu", "deltatof/neg/pi",
  "deltatof/neg/ka", "deltatof/neg/pr", "deltatof/neg/de",
  "deltatof/neg/tr", "deltatof/neg/he", "deltatof/neg/al"
};

static constexpr std::string_view hnsigmatpctof[NpCharge] = {
  "nsigmatpctof/pos/el", "nsigmatpctof/pos/mu", "nsigmatpctof/pos/pi",
  "nsigmatpctof/pos/ka", "nsigmatpctof/pos/pr", "nsigmatpctof/pos/de",
  "nsigmatpctof/pos/tr", "nsigmatpctof/pos/he", "nsigmatpctof/pos/al",
  "nsigmatpctof/neg/el", "nsigmatpctof/neg/mu", "nsigmatpctof/neg/pi",
  "nsigmatpctof/neg/ka", "nsigmatpctof/neg/pr", "nsigmatpctof/neg/de",
  "nsigmatpctof/neg/tr", "nsigmatpctof/neg/he", "nsigmatpctof/neg/al"
};

namespace o2::aod
{
  namespace spectra
  {
    // --------------------------------------------------------------------------------------------------------------------
    // 1. DATA BINNING & PACKING UTILITIES
    // --------------------------------------------------------------------------------------------------------------------
    
    template <typename binningType>
    typename binningType::binned_t packInTable(const float& valueToBin)
    {
      if (valueToBin <= binningType::binned_min) {
        return (binningType::underflowBin);
      } else if (valueToBin >= binningType::binned_max) {
        return (binningType::overflowBin);
      } else if (valueToBin >= 0) {
        return (static_cast<typename binningType::binned_t>((valueToBin / binningType::bin_width) + 0.5f));
      } else {
        return (static_cast<typename binningType::binned_t>((valueToBin / binningType::bin_width) - 0.5f));
      }
    }

    template <typename binningType>
    float unPack(const typename binningType::binned_t& valueToUnpack)
    {
      return binningType::bin_width * static_cast<float>(valueToUnpack);
    }

    struct binningDCA {
     public:
      typedef int16_t binned_t;
      static constexpr int nbins = (1 << 8 * sizeof(binned_t)) - 2;
      static constexpr binned_t overflowBin = nbins >> 1;
      static constexpr binned_t underflowBin = -(nbins >> 1);
      static constexpr float binned_max = 6.0f;
      static constexpr float binned_min = -6.0f;
      static constexpr float bin_width = (binned_max - binned_min) / nbins;
    };

    struct binningNSigma {
     public:
      typedef int16_t binned_t;
      static constexpr int nbins = (1 << 8 * sizeof(binned_t)) - 2;
      static constexpr binned_t overflowBin = nbins >> 1;
      static constexpr binned_t underflowBin = -(nbins >> 1);
      static constexpr float binned_max = 10.0f;
      static constexpr float binned_min = -10.0f;
      static constexpr float bin_width = (binned_max - binned_min) / nbins;
    };

    // --------------------------------------------------------------------------------------------------------------------
    // 2. COLUMN DECLARATIONS
    // --------------------------------------------------------------------------------------------------------------------

    // Collision information
    DECLARE_SOA_COLUMN(ColGlobalIdx, colGlobalIdx, int64_t);
    DECLARE_SOA_COLUMN(RunNumber, runNumber, int);
    
    // Collision extra information
    DECLARE_SOA_COLUMN(CovZZ, covZZ, float);
    DECLARE_SOA_COLUMN(CentFT0M, centFT0M, float);
    DECLARE_SOA_COLUMN(CentFT0A, centFT0A, float);
    DECLARE_SOA_COLUMN(CentFT0C, centFT0C, float);
    DECLARE_SOA_COLUMN(CentFV0A, centFV0A, float);
    DECLARE_SOA_COLUMN(MultNTracksPV, multNTracksPV, int);
    DECLARE_SOA_COLUMN(MultTPC, multTPC, int);

    DECLARE_SOA_COLUMN(IsTriggerTVX, isTriggerTVX, bool);
    DECLARE_SOA_COLUMN(IsInelGt0, isInelGt0, bool);
    DECLARE_SOA_COLUMN(IsMcInelGt0, isMcInelGt0, bool);
    DECLARE_SOA_COLUMN(NoTimeFrameBorder, noTimeFrameBorder, bool);
    DECLARE_SOA_COLUMN(NoITSROFrameBorder, noITSROFrameBorder, bool);
    DECLARE_SOA_COLUMN(NoSameBunchPileup, noSameBunchPileup, bool);
    DECLARE_SOA_COLUMN(IsGoodZvtxFT0vsPV, isGoodZvtxFT0vsPV, bool);
    DECLARE_SOA_COLUMN(IsVertexITSTPC, isVertexITSTPC, bool);
    DECLARE_SOA_COLUMN(IsVertexTOFmatched, isVertexTOFmatched, bool);
    DECLARE_SOA_COLUMN(IsEventSelected, isEventSelected, bool);
    DECLARE_SOA_COLUMN(IsReconstructed, isReconstructed, bool);

    DECLARE_SOA_COLUMN(T0AC, t0AC, float);
    DECLARE_SOA_COLUMN(T0Resolution, t0Resolution, float);
    
    // MC Collision information
    DECLARE_SOA_COLUMN(MCCollGlobalIdx, mcCollGlobalIdx, int64_t);
    DECLARE_SOA_COLUMN(MCPosX, mcPosX, float);
    DECLARE_SOA_COLUMN(MCPosY, mcPosY, float);
    DECLARE_SOA_COLUMN(MCPosZ, mcPosZ, float);
    DECLARE_SOA_COLUMN(NGenParticles, nGenParticles, int);

    // Track kinematic & geometric information
    DECLARE_SOA_INDEX_COLUMN(Collision, collision);
    DECLARE_SOA_COLUMN(ParticleId, particleId, int);
    DECLARE_SOA_COLUMN(PtSigned, ptSigned, float);
    DECLARE_SOA_COLUMN(Eta, eta, float);
    DECLARE_SOA_COLUMN(Phi, phi, float);
    DECLARE_SOA_COLUMN(TPCNCrossedRows, tpcNCrossedRows, int);
    DECLARE_SOA_COLUMN(TPCChi2Ncl, tpcChi2Ncl, float);
    DECLARE_SOA_COLUMN(TPCNcls, tpcNcls, int);
    DECLARE_SOA_COLUMN(ITSChi2Ncl, itsChi2Ncl, float);
    DECLARE_SOA_COLUMN(ITSNcls, itsNcls, int);
    DECLARE_SOA_COLUMN(DCAXY, dcaXY, float);
    DECLARE_SOA_COLUMN(DCAZ, dcaZ, float);
    DECLARE_SOA_COLUMN(IsPassedDCAxyCut, isPassedDCAxyCut, bool);
    DECLARE_SOA_COLUMN(IsPassedDCAzCut, isPassedDCAzCut, bool);       //! Track satisfies DCAz window (cfgCutdcaZMin <= dcaZ <= cfgCutdcaZMax)
    DECLARE_SOA_COLUMN(IsTrackSelected, isTrackSelected, bool);       //! Track satisfies all composite criteria in isTrackSelected()
    DECLARE_SOA_COLUMN(IsGlobalTrack, isGlobalTrack, bool);           //! Track satisfies complete standard O2 Global Track cut (including DCA)
    DECLARE_SOA_COLUMN(IsGlobalTrackWoDCA, isGlobalTrackWoDCA, bool); //! Track satisfies standard Global Track cut without DCA (passesCutWoDCA)

    // Track Detector hits & PID matching flags
    DECLARE_SOA_COLUMN(HasITS, hasITS, bool);
    DECLARE_SOA_COLUMN(HasTPC, hasTPC, bool);
    DECLARE_SOA_COLUMN(HasTOF, hasTOF, bool);
    DECLARE_SOA_COLUMN(HasTRD, hasTRD, bool);

    DECLARE_SOA_COLUMN(IsTPCPi, isTPCPi, bool);
    DECLARE_SOA_COLUMN(IsTPCKa, isTPCKa, bool);
    DECLARE_SOA_COLUMN(IsTPCPr, isTPCPr, bool);
    DECLARE_SOA_COLUMN(IsTPCEl, isTPCEl, bool);

    DECLARE_SOA_COLUMN(IsTOFPi, isTOFPi, bool);
    DECLARE_SOA_COLUMN(IsTOFKa, isTOFKa, bool);
    DECLARE_SOA_COLUMN(IsTOFPr, isTOFPr, bool);
    DECLARE_SOA_COLUMN(IsTOFEl, isTOFEl, bool);

    DECLARE_SOA_COLUMN(DedxTPC, dedxTPC, float);
    DECLARE_SOA_COLUMN(DedxTOF, dedxTOF, float);
    DECLARE_SOA_COLUMN(BetaTOF, betaTOF, float);

    // Track Binned nSigmas
    DECLARE_SOA_COLUMN(TPCNSigmaStorePi, tpcNSigmaStorePi, binningNSigma::binned_t);
    DECLARE_SOA_COLUMN(TPCNSigmaStoreKa, tpcNSigmaStoreKa, binningNSigma::binned_t);
    DECLARE_SOA_COLUMN(TPCNSigmaStorePr, tpcNSigmaStorePr, binningNSigma::binned_t);
    DECLARE_SOA_COLUMN(TPCNSigmaStoreEl, tpcNSigmaStoreEl, binningNSigma::binned_t);

    DECLARE_SOA_COLUMN(TOFNSigmaStorePi, tofNSigmaStorePi, binningNSigma::binned_t);
    DECLARE_SOA_COLUMN(TOFNSigmaStoreKa, tofNSigmaStoreKa, binningNSigma::binned_t);
    DECLARE_SOA_COLUMN(TOFNSigmaStorePr, tofNSigmaStorePr, binningNSigma::binned_t);
    DECLARE_SOA_COLUMN(TOFNSigmaStoreEl, tofNSigmaStoreEl, binningNSigma::binned_t);
    
    // Track Quality, Covariance & Geometry Information +++
    DECLARE_SOA_COLUMN(IsPVContributor, isPVContributor, bool);
    DECLARE_SOA_COLUMN(TPCCrossedRowsOverFindable, tpcCrossedRowsOverFindable, float);
    DECLARE_SOA_COLUMN(ITSClusterMap, itsClusterMap, uint8_t);
    DECLARE_SOA_COLUMN(TRDPattern, trdPattern, uint8_t);
    DECLARE_SOA_COLUMN(SigmaDcaXY2, sigmaDcaXY2, float);
    DECLARE_SOA_COLUMN(SigmaDcaZ2, sigmaDcaZ2, float);

    // Track TOF Precise Timing & Kinematics Information +++
    DECLARE_SOA_COLUMN(TOFFlags, tofFlags, uint8_t);
    DECLARE_SOA_COLUMN(TOFExpMom, tofExpMom, float);
    DECLARE_SOA_COLUMN(TrackLength, trackLength, float);
    DECLARE_SOA_COLUMN(TOFEvTime, tofEvTime, float);
    DECLARE_SOA_COLUMN(TOFEvTimeErr, tofEvTimeErr, float);
    DECLARE_SOA_COLUMN(TOFChi2, tofChi2, float);
    DECLARE_SOA_COLUMN(TOFSignal, tofSignal, float);
    DECLARE_SOA_COLUMN(TOFNSigmaPi, tofNSigmaPi, float);
    DECLARE_SOA_COLUMN(TOFNSigmaKa, tofNSigmaKa, float);
    DECLARE_SOA_COLUMN(TOFNSigmaPr, tofNSigmaPr, float);

    // Two-Particle Correlation & Inclusive Hadron Analysis Variables (ANA-1318 / Taejun Kim Run 2 Note) +++
    DECLARE_SOA_COLUMN(TPCNSigmaEl, tpcNSigmaEl, float);
    DECLARE_SOA_COLUMN(TPCFractionSharedCls, tpcFractionSharedCls, float);
    DECLARE_SOA_COLUMN(IsTJBaselineTrack, isTJBaselineTrack, bool);
    DECLARE_SOA_COLUMN(MultNCh, multNCh, int);

    // Track MC Truth Extended Kinematics & Secondary Ancestry +++
    DECLARE_SOA_COLUMN(MCPt, mcPt, float);
    DECLARE_SOA_COLUMN(MCEta, mcEta, float);
    DECLARE_SOA_COLUMN(MCPhi, mcPhi, float);
    DECLARE_SOA_COLUMN(MCY, mcY, float);
    DECLARE_SOA_COLUMN(MCPID, mcPID, int);
    DECLARE_SOA_COLUMN(MCMotherPID, mcMotherPID, int);
    DECLARE_SOA_COLUMN(MCProdRadius, mcProdRadius, float);
    DECLARE_SOA_COLUMN(MCProcess, mcProcess, int);
    DECLARE_SOA_COLUMN(IsMCPrimary, isMCPrimary, bool);

  } // namespace spectra

  // --------------------------------------------------------------------------------------------------------------------
  // 3. TABLE DEFINITIONS
  // --------------------------------------------------------------------------------------------------------------------
  
  // 1. Reconstructed Collision Selection Table (Data & MC Reco)
  DECLARE_SOA_TABLE(SpRecoColSels, "AOD", "SPRECOCOLSELS",
                    o2::soa::Index<>,
                    spectra::ColGlobalIdx,
                    collision::BCId, spectra::RunNumber, collision::NumContrib,
                    spectra::CentFT0M, spectra::CentFT0A, spectra::CentFT0C, spectra::CentFV0A,
                    spectra::MultNTracksPV, spectra::MultTPC,
                    collision::PosX, collision::PosY, collision::PosZ, spectra::CovZZ,
                    spectra::IsTriggerTVX, spectra::IsInelGt0, spectra::NoTimeFrameBorder, spectra::NoITSROFrameBorder,
                    spectra::NoSameBunchPileup, spectra::IsGoodZvtxFT0vsPV, spectra::IsVertexITSTPC, spectra::IsVertexTOFmatched,
                    spectra::T0AC, spectra::T0Resolution);
  using SpRecoColSel = SpRecoColSels::iterator;

  // 2. MC Generated / Associated Collision Table (MC Truth + Reco Linking)
  DECLARE_SOA_TABLE(SpMCColSels, "AOD", "SPMCCOLSELS",
                    o2::soa::Index<>,
                    spectra::MCCollGlobalIdx, spectra::ColGlobalIdx,
                    spectra::IsReconstructed, spectra::IsEventSelected,
                    spectra::RunNumber,
                    spectra::MCPosX, spectra::MCPosY, spectra::MCPosZ,
                    collision::PosX, collision::PosY, collision::PosZ,
                    spectra::CentFT0M, spectra::NGenParticles,
                    spectra::IsInelGt0, spectra::IsMcInelGt0);
  using SpMCColSel = SpMCColSels::iterator;

  // 3. Real Data / Reco Track Table (Robustly Linked via spectra::CollisionId -> spectra::ColGlobalIdx)
  DECLARE_SOA_TABLE(SpTrackSels, "AOD", "SPTRKSELS",
                    o2::soa::Index<>,
                    spectra::CollisionId, 
                    spectra::RunNumber, spectra::PtSigned, spectra::Eta, spectra::Phi, spectra::BetaTOF,
                    spectra::TPCNCrossedRows, spectra::TPCCrossedRowsOverFindable, spectra::TPCChi2Ncl, spectra::TPCNcls,
                    spectra::ITSChi2Ncl, spectra::ITSNcls, spectra::ITSClusterMap,
                    spectra::DCAXY, spectra::DCAZ, spectra::SigmaDcaXY2, spectra::SigmaDcaZ2, 
                    spectra::IsPassedDCAxyCut, spectra::IsPassedDCAzCut, spectra::IsTrackSelected, spectra::IsGlobalTrack, spectra::IsGlobalTrackWoDCA,
                    spectra::IsPVContributor, spectra::HasITS, spectra::HasTPC, spectra::HasTOF, spectra::HasTRD, spectra::TRDPattern,
                    spectra::TOFFlags, spectra::TOFExpMom, spectra::TrackLength, spectra::TOFEvTime, spectra::TOFEvTimeErr,
                    spectra::IsTPCPi, spectra::IsTPCKa, spectra::IsTPCPr, spectra::IsTPCEl,
                    spectra::IsTOFPi, spectra::IsTOFKa, spectra::IsTOFPr, spectra::IsTOFEl,
                    spectra::TPCNSigmaStorePi, spectra::TPCNSigmaStoreKa, spectra::TPCNSigmaStorePr, spectra::TPCNSigmaStoreEl,
                    spectra::TOFNSigmaStorePi, spectra::TOFNSigmaStoreKa, spectra::TOFNSigmaStorePr, spectra::TOFNSigmaStoreEl,
                    spectra::DedxTPC, spectra::DedxTOF,
                    spectra::TOFChi2, spectra::TOFSignal,
                    spectra::TOFNSigmaPi, spectra::TOFNSigmaKa, spectra::TOFNSigmaPr,
                    spectra::TPCNSigmaEl, spectra::TPCFractionSharedCls, spectra::IsTJBaselineTrack, spectra::MultNCh);
  using SpTrackSel = SpTrackSels::iterator;

  // 4. MC Reconstructed Track Table (with 1:1 Linked MC Truth Parameters)
  DECLARE_SOA_TABLE(SpMCTrackSels, "AOD", "SPMCTRKSELS",
                    o2::soa::Index<>,
                    spectra::CollisionId, spectra::ParticleId, 
                    spectra::RunNumber, spectra::PtSigned, spectra::Eta, spectra::Phi, spectra::BetaTOF, 
                    spectra::MCPID, spectra::MCPt, spectra::MCEta, spectra::MCPhi, spectra::MCY, spectra::MCMotherPID, spectra::MCProdRadius,
                    spectra::TPCNCrossedRows, spectra::TPCCrossedRowsOverFindable, spectra::TPCChi2Ncl, spectra::TPCNcls,
                    spectra::ITSChi2Ncl, spectra::ITSNcls, spectra::ITSClusterMap,
                    spectra::DCAXY, spectra::DCAZ, spectra::SigmaDcaXY2, spectra::SigmaDcaZ2,
                    spectra::IsPassedDCAxyCut, spectra::IsPassedDCAzCut, spectra::IsTrackSelected, spectra::IsGlobalTrack, spectra::IsGlobalTrackWoDCA,
                    spectra::IsMCPrimary, spectra::MCProcess,
                    spectra::IsPVContributor, spectra::HasITS, spectra::HasTPC, spectra::HasTOF, spectra::HasTRD, spectra::TRDPattern,
                    spectra::TOFFlags, spectra::TOFExpMom, spectra::TrackLength, spectra::TOFEvTime, spectra::TOFEvTimeErr,
                    spectra::IsTPCPi, spectra::IsTPCKa, spectra::IsTPCPr, spectra::IsTPCEl,
                    spectra::IsTOFPi, spectra::IsTOFKa, spectra::IsTOFPr, spectra::IsTOFEl,
                    spectra::TPCNSigmaStorePi, spectra::TPCNSigmaStoreKa, spectra::TPCNSigmaStorePr, spectra::TPCNSigmaStoreEl,
                    spectra::TOFNSigmaStorePi, spectra::TOFNSigmaStoreKa, spectra::TOFNSigmaStorePr, spectra::TOFNSigmaStoreEl,
                    spectra::DedxTPC, spectra::DedxTOF,
                    spectra::TOFChi2, spectra::TOFSignal,
                    spectra::TOFNSigmaPi, spectra::TOFNSigmaKa, spectra::TOFNSigmaPr,
                    spectra::TPCNSigmaEl, spectra::TPCFractionSharedCls, spectra::IsTJBaselineTrack, spectra::MultNCh);
  using SpMCTrackSel = SpMCTrackSels::iterator;

  // 5. MC Generated Particle Table (Truth particles produced in MC collision)
  DECLARE_SOA_TABLE(SpMCGenTracks, "AOD", "SPMCGENTRKS",
                    o2::soa::Index<>,
                    spectra::MCCollGlobalIdx, spectra::ParticleId,
                    spectra::RunNumber, spectra::MCPID,
                    spectra::MCPt, spectra::MCEta, spectra::MCPhi, spectra::MCY,
                    spectra::IsMCPrimary);
  using SpMCGenTrack = SpMCGenTracks::iterator;
  
} // namespace o2::aod

#endif // KIMJU_TABLE_PRODUCERS_H_
