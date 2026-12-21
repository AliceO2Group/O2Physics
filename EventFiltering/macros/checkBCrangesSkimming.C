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

/// \file checkBCrangesSkimming.C
/// \brief Compare the BCs of the triggered events in original and skimmed data, trigger by trigger
/// \author Maximiliano Puccio <maximiliano.puccio@cern.ch>

#include <CommonDataFormat/IRFrame.h>
#include <CommonDataFormat/InteractionRecord.h>

#include <TFile.h>
#include <TGrid.h>
#include <TH1.h>
#include <TTree.h>

#include <Rtypes.h>
#include <RtypesCore.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <regex>
#include <string>
#include <vector>

using o2::InteractionRecord;
using o2::dataformats::IRFrame;

// Set the bit of trigger which need to be checked
constexpr ULong64_t BcDiffTolerance = 0;
constexpr int NBitsPerMask = 64;   // triggers 0-63 are in the first mask word, 64-127 in the second
constexpr int NTriggersDouble = 2; // a trigger with exactly one other trigger of the same type nearby
const char* const outputFileName = "output.root";

struct BcTuple {
  BcTuple(ULong64_t bcAO2D, ULong64_t bcEvSel) : bcAO2D(bcAO2D), bcEvSel(bcEvSel) {}
  ULong64_t bcAO2D{0ull};
  ULong64_t bcEvSel{0ull};
  bool operator==(const BcTuple& t) const
  {
    return (this->bcAO2D == t.bcAO2D && this->bcEvSel == t.bcEvSel);
  }
};

struct SelectedFrames : public IRFrame {
  SelectedFrames(ULong64_t bcAO2D, ULong64_t bcEvSel, const IRFrame& frame) : IRFrame(frame), triMask{0, 0}, selMask{0, 0}, bcAO2D(bcAO2D), bcEvSel(bcEvSel) {}
  SelectedFrames(ULong64_t bcAO2D, ULong64_t bcEvSel, std::array<ULong64_t, 2> const& triMask, std::array<ULong64_t, 2> const& selMask, const IRFrame& frame) : IRFrame(frame), triMask(triMask), selMask(selMask), bcAO2D(bcAO2D), bcEvSel(bcEvSel) {}
  std::array<ULong64_t, 2> triMask{}, selMask{};
  ULong64_t bcAO2D, bcEvSel;
  int numSameTriggerInNearbyBCs = 0; // related to BcDiffTolerance
  [[nodiscard]] bool isSingle() const { return numSameTriggerInNearbyBCs == 0; }
  void setNInNearbyBC(int n) { numSameTriggerInNearbyBCs = n; }
  [[nodiscard]] int getNInNearbyBC() const { return numSameTriggerInNearbyBCs; }
};

int doBCSubtraction(ULong64_t bc1, ULong64_t bc2)
{
  if (bc1 > bc2) {
    return bc1 - bc2;
  }
  ULong64_t bcsub = bc2 - bc1;
  return -static_cast<int>(bcsub);
}

int doBCSubtraction(const SelectedFrames& bc1, const SelectedFrames& bc2)
{
  if (bc1.getMin() > bc2.getMax()) {
    return doBCSubtraction(bc1.getMin().toLong(), bc2.getMax().toLong());
  }
  if (bc1.getMax() < bc2.getMin()) {
    return doBCSubtraction(bc1.getMax().toLong(), bc2.getMin().toLong());
  }
  return 0;
}

bool isClose(const SelectedFrames& a, const SelectedFrames& b, ULong64_t tolerance)
{
  return !(a.getMin() > b.getMax() + tolerance || a.getMax() + tolerance < b.getMin());
}

std::vector<std::vector<SelectedFrames>> getFrames(std::unique_ptr<TFile>& file, int trgIDStart, int N)
{
  ULong64_t bcAO2D{0ull}, bcEvSel{0ull};
  std::array<ULong64_t, 2> triMask{}, selMask{};
  std::vector<std::vector<SelectedFrames>> frames;
  frames.resize(N);
  for (const auto& key : *file->GetListOfKeys()) {
    auto dir = dynamic_cast<TDirectory*>(file->Get(key->GetName()));
    if (!dir) {
      continue;
    }
    auto tree = dynamic_cast<TTree*>(dir->Get("selectedBC"));
    if (!tree) {
      continue;
    }
    tree->SetBranchAddress("bcAO2D", &bcAO2D);
    tree->SetBranchAddress("bcEvSel", &bcEvSel);
    if (tree->GetBranch("triMask")) {
      tree->SetBranchAddress("triMask", triMask.data());
      tree->SetBranchAddress("selMask", selMask.data());
    } else {
      tree->SetBranchAddress("triMask0", triMask.data());
      tree->SetBranchAddress("triMask1", &triMask[1]);
      tree->SetBranchAddress("selMask0", selMask.data());
      tree->SetBranchAddress("selMask1", &selMask[1]);
    }

    for (int i = 0; i < tree->GetEntries(); i++) {
      tree->GetEntry(i);
      if ((selMask[0] == 0u) && (selMask[1] == 0u)) {
        continue;
      }
      for (int trgID = trgIDStart; trgID < trgIDStart + N; trgID++) {
        ULong64_t trigger0Bit = 0, trigger1Bit = 0;
        if (trgID < NBitsPerMask) {
          trigger0Bit = BIT(trgID);
        } else {
          trigger1Bit = BIT(trgID - NBitsPerMask);
        }
        if (((selMask[0] & trigger0Bit) != 0u) || ((selMask[1] & trigger1Bit) != 0u)) {
          InteractionRecord irstart, irend;
          irstart.setFromLong(std::min(bcAO2D, bcEvSel));
          irend.setFromLong(std::max(bcAO2D, bcEvSel));
          IRFrame frame(irstart, irend);
          int index = trgID - trgIDStart;
          frames[index].push_back({bcAO2D, bcEvSel, triMask, selMask, frame});
        }
      }
    }
  }

  return frames;
}

std::vector<SelectedFrames> getSelectedFrames(std::unique_ptr<TFile>& file, int trgID)
{
  auto frames = getFrames(file, trgID, 1);
  return frames[0];
}

// Check how many other triggers are in a compatible BC window with the current one
// Ideally, most of triggers are singles (num = 1)
// which means for most triggered events, none of others is in a nearby time window
void checkNearbyBCs(std::vector<SelectedFrames>& frames, ULong64_t tolerance)
{
  std::sort(frames.begin(), frames.end(), [](const SelectedFrames& a, const SelectedFrames& b) {
    if (a.getMin() != b.getMin()) {
      return a.getMin() < b.getMin();
    }
    return a.getMax() < b.getMax();
  });
  std::size_t firstTrg = 0;
  for (std::size_t iFrame = 0; iFrame < frames.size(); iFrame++) {
    auto& currentFrame = frames[iFrame]; // modified below, so no const reference
    int num = 0;
    bool shouldUpdate = true; // true if the maxBC of event in loop is smaller than the evaluating one ->  update firstTrg
    for (std::size_t i = firstTrg; i < frames.size(); i++) {
      auto& frame = frames[i];
      if (frame.getMin() > currentFrame.getMax() + tolerance) {
        break;
      }
      if (isClose(currentFrame, frame, tolerance)) {
        shouldUpdate = false;
        bool found = ((currentFrame.selMask[0] & frame.selMask[0]) != 0u) || ((currentFrame.selMask[1] & frame.selMask[1]) != 0u);
        if (found) {
          num++;
        }
      } else {
        if (shouldUpdate) {
          firstTrg = i;
        }
      }
    }
    currentFrame.setNInNearbyBC(num);
  }
}

// Get RunNumber
std::string getRunNumber(const std::string& fileName)
{
  std::string runNumber;
  std::regex re("/5[0-9]*");
  std::smatch match;
  if (std::regex_search(fileName, match, re)) {
    // Remove the leading '/'
    runNumber = match.str().substr(1);
  }
  return runNumber;
}

// Detailed checks for specific trigger, not enabled by default
void checkBCForSelectedTrg(std::vector<SelectedFrames>& originalFrames, std::vector<SelectedFrames>& skimmedFrames, const std::string& runNumber, const std::string& triggerLabel)
{

  TH1D hTriggerCounter("hTriggerCounter", (runNumber + " " + triggerLabel + ";;Total number of trigger").data(), 2, -0.5, 1.5);
  hTriggerCounter.GetXaxis()->SetBinLabel(1, "Original");
  hTriggerCounter.GetXaxis()->SetBinLabel(2, "Skimmed");
  TH1D hBCDiffAO2D("hBCDiffAO2D", (runNumber + " " + triggerLabel + ";;#DeltaBC_{AO2D} between paired singles").data(), 201, -100.5, 100.5);
  TH1D hBCDiffEvSel("hBCDiffEvSel", (runNumber + " " + triggerLabel + ";;#DeltaBC_{EvSel} between paired singles").data(), 201, -100.5, 100.5);

  TH1D hBCOriginal("hBCOriginal", (runNumber + " " + triggerLabel + " Original;;Trigger counts").data(), 4, -0.5, 3.5);
  hBCOriginal.GetXaxis()->SetBinLabel(1, "Total");
  hBCOriginal.GetXaxis()->SetBinLabel(2, "Same AO2D BC");
  hBCOriginal.GetXaxis()->SetBinLabel(3, "Same EvSel BC");
  hBCOriginal.GetXaxis()->SetBinLabel(4, "Same Both BC");
  TH1D hBCSkimmed("hBCSkimmed", (runNumber + " " + triggerLabel + " Skimmed;;Trigger counts").data(), 4, -0.5, 3.5);
  hBCSkimmed.GetXaxis()->SetBinLabel(1, "Total");
  hBCSkimmed.GetXaxis()->SetBinLabel(2, "Same AO2D BC");
  hBCSkimmed.GetXaxis()->SetBinLabel(3, "Same EvSel BC");
  hBCSkimmed.GetXaxis()->SetBinLabel(4, "Same Both BC");

  TH1D hMatchedNumCounter("hMatchedNumCounter", (runNumber + " " + triggerLabel + ";;Number of matched triggers in skimmed data").data(), 10, -0.5, 9.5);

  checkNearbyBCs(originalFrames, BcDiffTolerance);
  checkNearbyBCs(skimmedFrames, BcDiffTolerance);

  std::vector<BcTuple> bcSet;
  std::size_t firstTrg = 0;
  for (std::size_t i = 0; i < originalFrames.size(); i++) {
    auto& frame = originalFrames[i];
    hTriggerCounter.Fill(0);
    hBCOriginal.Fill(0);
    //------------------------------ Check if there are triggers which have same BC, time-consuming! -------------------------------------------------------
    auto p1 = std::find_if(bcSet.begin(), bcSet.end(), [&](const auto& val) { return val.bcAO2D == frame.bcAO2D; });
    if (p1 != bcSet.end()) {
      hBCOriginal.Fill(1);
    }
    auto p2 = std::find_if(bcSet.begin(), bcSet.end(), [&](const auto& val) { return val.bcEvSel == frame.bcEvSel; });
    if (p2 != bcSet.end()) {
      hBCOriginal.Fill(2);
    }
    BcTuple currentBC(frame.bcAO2D, frame.bcEvSel);
    auto p3 = std::find(bcSet.begin(), bcSet.end(), currentBC);
    if (p3 == bcSet.end()) {
      bcSet.push_back(currentBC);
    } else {
      hBCOriginal.Fill(3);
    }
    //-------------------------------------------------------------------------------------

    if (frame.getNInNearbyBC() != 1) {
      continue; // Only check singles
    }
    std::vector<BcTuple> skimmedbcs;
    int n = 0;
    bool shouldUpdate = true;
    for (std::size_t j = firstTrg; j < skimmedFrames.size(); j++) {
      auto& skimmedFrame = skimmedFrames[j];
      if (skimmedFrame.getMin() > frame.getMax()) {
        break;
      }
      if (skimmedFrame.getNInNearbyBC() != 1) {
        continue; // Only check singles
      }
      if (isClose(frame, skimmedFrame, BcDiffTolerance)) {
        shouldUpdate = false;
        bool found = ((frame.selMask[0] & skimmedFrame.selMask[0]) != 0u) || ((frame.selMask[1] & skimmedFrame.selMask[1]) != 0u);
        if (found) {
          // Additional check to avoid match of skimmed singles and original multiplies
          if (i != 0 && isClose(originalFrames[i - 1], skimmedFrame, BcDiffTolerance)) {
            continue;
          }
          if (i + 1 < originalFrames.size() && isClose(originalFrames[i + 1], skimmedFrame, BcDiffTolerance)) {
            continue;
          }
          skimmedbcs.push_back({skimmedFrame.bcAO2D, skimmedFrame.bcEvSel});
          n++;
        }
      } else {
        if (shouldUpdate) {
          firstTrg = j;
        }
      }
    }
    if (n == 0) {
      // std::cout << "Trigger not found!!!" << std::endl;
    } else if (n == 1) {
      hBCDiffAO2D.Fill(doBCSubtraction(frame.bcAO2D, skimmedbcs[0].bcAO2D));
      hBCDiffEvSel.Fill(doBCSubtraction(frame.bcEvSel, skimmedbcs[0].bcEvSel));
    }
    hMatchedNumCounter.Fill(n);
  }

  //------------------------------ Check if there are triggers which have same BC, time-consuming! -------------------------------------------------------
  bcSet.clear();
  for (const auto& skimmedFrame : skimmedFrames) {
    hTriggerCounter.Fill(1);
    hBCSkimmed.Fill(0);
    auto p1 = std::find_if(bcSet.begin(), bcSet.end(), [&](const auto& val) { return val.bcAO2D == skimmedFrame.bcAO2D; });
    if (p1 != bcSet.end()) {
      hBCSkimmed.Fill(1);
    }
    auto p2 = std::find_if(bcSet.begin(), bcSet.end(), [&](const auto& val) { return val.bcEvSel == skimmedFrame.bcEvSel; });
    if (p2 != bcSet.end()) {
      hBCSkimmed.Fill(2);
    }
    BcTuple currentBC(skimmedFrame.bcAO2D, skimmedFrame.bcEvSel);
    auto p3 = std::find(bcSet.begin(), bcSet.end(), currentBC);
    if (p3 == bcSet.end()) {
      bcSet.push_back(currentBC);
    } else {
      hBCSkimmed.Fill(3);
    }
  }
  //-------------------------------------------------------------------------------------

  TFile fout(outputFileName, "UPDATE");
  fout.cd();
  TDirectory* dir1 = fout.GetDirectory(runNumber.data());
  if (!dir1) {
    dir1 = fout.mkdir(runNumber.data());
  }
  dir1->cd();
  TDirectory* dir2 = dir1->GetDirectory(triggerLabel.data());
  if (!dir2) {
    dir2 = dir1->mkdir(triggerLabel.data());
  }
  dir2->cd();

  hTriggerCounter.Write();
  hBCOriginal.Write();
  hBCSkimmed.Write();
  hBCDiffAO2D.Write();
  hBCDiffEvSel.Write();
  hMatchedNumCounter.Write();
  fout.Close();
}

// Detailed checks for specific trigger
void checkBCForSelectedTrg(std::string anaFileName = "AnalysisResults.root", std::string originalFileName = "bcRanges_fullrun.root", std::string skimmedFileName = "bcRanges_fullrun_skimmed.root", int triggerID = 1, bool useAlien = true)
{

  std::string runNumber = getRunNumber(originalFileName);
  if (useAlien) {
    TGrid::Connect("alien://"); // NOLINT(clang-diagnostic-deprecated-declarations) TGrid is still required by the JAliEn plugin to open alien:// files
    anaFileName = "alien://" + anaFileName;
    originalFileName = "alien://" + originalFileName;
    skimmedFileName = "alien://" + skimmedFileName;
  }

  // Readin labels
  std::unique_ptr<TFile> anaFile{TFile::Open(anaFileName.c_str(), "READ")};
  TH1* hist0 = anaFile ? dynamic_cast<TH1*>(anaFile->Get("central-event-filter-task/scalers/mFiltered;1")) : nullptr;
  if (!hist0) {
    std::cerr << "Error: could not read central-event-filter-task/scalers/mFiltered from " << anaFileName << std::endl;
    return;
  }
  std::vector<std::string> labels;
  std::vector<int> binNum;
  for (int i = 1; i <= hist0->GetNbinsX(); i++) {
    std::string label = hist0->GetXaxis()->GetBinLabel(i);
    if (label != "Total number of events" && label != "Filtered events") {
      labels.push_back(label);
      binNum.push_back(i);
    }
  }
  anaFile->Close();
  if (triggerID < 0 || triggerID >= static_cast<int>(labels.size())) {
    std::cerr << "Error: trigger ID " << triggerID << " out of range, the menu has " << labels.size() << " triggers" << std::endl;
    return;
  }
  std::string triggerLabel = labels[triggerID];

  std::unique_ptr<TFile> originalFile{TFile::Open(originalFileName.c_str(), "READ")};
  std::unique_ptr<TFile> skimmedFile{TFile::Open(skimmedFileName.c_str(), "READ")};
  if (!originalFile || !skimmedFile) {
    std::cerr << "Error: could not open " << originalFileName << " or " << skimmedFileName << std::endl;
    return;
  }
  auto originalFrames = getSelectedFrames(originalFile, triggerID);
  auto skimmedFrames = getSelectedFrames(skimmedFile, triggerID);
  originalFile->Close();
  skimmedFile->Close();

  checkBCForSelectedTrg(originalFrames, skimmedFrames, runNumber, triggerLabel);
}

// Check the BCId compatibility of triggers on original and skimmmed data
void checkBCrangesSkimming(std::string anaFileName = "AnalysisResults.root", std::string originalFileName = "bcRanges_fullrun.root", std::string skimmedFileName = "bcRanges_fullrun_skimmed.root", bool useAlien = true)
{

  std::string runNumber = getRunNumber(originalFileName);
  if (useAlien) {
    TGrid::Connect("alien://"); // NOLINT(clang-diagnostic-deprecated-declarations) TGrid is still required by the JAliEn plugin to open alien:// files
    anaFileName = "alien://" + anaFileName;
    originalFileName = "alien://" + originalFileName;
    skimmedFileName = "alien://" + skimmedFileName;
  }

  // Readin labels
  std::unique_ptr<TFile> anaFile{TFile::Open(anaFileName.c_str(), "READ")};
  TH1* hist0 = anaFile ? dynamic_cast<TH1*>(anaFile->Get("central-event-filter-task/scalers/mFiltered;1")) : nullptr;
  if (!hist0) {
    std::cerr << "Error: could not read central-event-filter-task/scalers/mFiltered from " << anaFileName << std::endl;
    return;
  }
  std::vector<std::string> labels;
  std::vector<int> binNum;
  for (int i = 1; i <= hist0->GetNbinsX(); i++) {
    std::string label = hist0->GetXaxis()->GetBinLabel(i);
    if (label != "Total number of events" && label != "Filtered events") {
      labels.push_back(label);
      binNum.push_back(i);
      // std::cout << i - 2 << ": " << label << std::endl;
    }
  }
  anaFile->Close();

  // Due to potential selection on triggers, histograms should be created later
  // for example: skip triggers which have no enrties
  std::vector<std::string> selLabels;
  std::vector<int> numOriginal, numSkimmed, numOriginalSingle, numSkimmedSingle, numOriginalDouble, numSkimmedDouble, numOriginalMultiple, numSkimmedMultiple, numCloseSkimmed;
  std::vector<int> numpair, numpairedBCAO2D, numpairedBCEvSel;
  std::vector<double> avgDeltaBCAO2D, avgDeltaBCEvSel, avgDeltaBC, rmsDeltaBCAO2D, rmsDeltaBCEvSel, rmsDeltaBC;
  std::vector<double> avgNumPairedTrigger, rmsNumPairedTrigger;

  std::unique_ptr<TFile> originalFile{TFile::Open(originalFileName.c_str(), "READ")};
  std::unique_ptr<TFile> skimmedFile{TFile::Open(skimmedFileName.c_str(), "READ")};
  if (!originalFile || !skimmedFile) {
    std::cerr << "Error: could not open " << originalFileName << " or " << skimmedFileName << std::endl;
    return;
  }
  std::vector<std::vector<SelectedFrames>> originalAllFrames = getFrames(originalFile, 0, labels.size());
  std::vector<std::vector<SelectedFrames>> skimmedAllFrames = getFrames(skimmedFile, 0, labels.size());
  for (std::size_t trgID = 0; trgID < labels.size(); trgID++) {
    // Caculate singles, doubles, and multiples
    int noriginal{0}, nskimmed{0}, noriginalsingle{0}, nskimmedsingle{0}, noriginaldouble{0}, nskimmeddouble{0}, noriginalmultiple{0}, nskimmedmultiple{0};
    // Caculate mean and rms of diff BC
    TH1D hDiffBCAO2DCount("hDiffBCAO2DCount", "hDiffBCAO2DCount", 21, -10.5, 10.5);
    TH1D hDiffBCEvSelCount("hDiffBCEvSelCount", "hDiffBCEvSelCount", 21, -10.5, 10.5);
    TH1D hDiffBCCount("hDiffBCCount", "hDiffBCCount", 21, -10.5, 10.5);
    TH1D hNumPairedTriggerCount("hNumPairedTriggerCount", "hNumPairedTriggerCount", 10, -0.5, 9.5);
    // For Original dataset
    auto& originalFrames = originalAllFrames[trgID];
    checkNearbyBCs(originalFrames, BcDiffTolerance); // include sorting
    noriginal = originalFrames.size();
    for (const auto& originalFrame : originalFrames) {
      if (originalFrame.getNInNearbyBC() == 0) {
        std::cerr << "Unexpected trigger!!! " << std::endl;
      } else if (originalFrame.getNInNearbyBC() == 1) {
        noriginalsingle++;
      } else if (originalFrame.getNInNearbyBC() == NTriggersDouble) {
        noriginaldouble++;
      } else {
        noriginalmultiple++;
      }
    }
    // For skimmed dataset
    auto& skimmedFrames = skimmedAllFrames[trgID];
    checkNearbyBCs(skimmedFrames, BcDiffTolerance); // include sorting
    nskimmed = skimmedFrames.size();
    for (const auto& skimmedFrame : skimmedFrames) {
      if (skimmedFrame.getNInNearbyBC() == 0) {
        std::cerr << "Unexpected trigger!!! " << std::endl;
      } else if (skimmedFrame.getNInNearbyBC() == 1) {
        nskimmedsingle++;
      } else if (skimmedFrame.getNInNearbyBC() == NTriggersDouble) {
        nskimmeddouble++;
      } else {
        nskimmedmultiple++;
      }
    }

    // Check BC differences
    int npair{0}, npairedBCAO2D{0}, npairedBCEvSel{0}, ncloseskimmed{0}; //, maxdeltaBCAO2D{0}, maxdeltaBCEvSel{0}; // FIXME: unused
    std::size_t firstTrg = 0;
    for (std::size_t i = 0; i < originalFrames.size(); i++) {
      auto& frame = originalFrames[i];
      if (frame.getNInNearbyBC() != 1) {
        continue; // Only check singles
      }
      std::vector<SelectedFrames> skimmedbcs;
      int n = 0;
      bool shouldUpdate = true;
      for (std::size_t j = firstTrg; j < skimmedFrames.size(); j++) {
        auto& skimmedFrame = skimmedFrames[j];
        if (skimmedFrame.getMin() > frame.getMax()) {
          break;
        }
        if (skimmedFrame.getNInNearbyBC() != 1) {
          continue; // Only check singles
        }
        if (isClose(frame, skimmedFrame, BcDiffTolerance)) {
          shouldUpdate = false;
          bool found = ((frame.selMask[0] & skimmedFrame.selMask[0]) != 0u) || ((frame.selMask[1] & skimmedFrame.selMask[1]) != 0u);
          if (found) {
            // Additional check to avoid match of skimmed singles and original multiplies
            if (i != 0 && isClose(originalFrames[i - 1], skimmedFrame, BcDiffTolerance)) {
              continue;
            }
            if (i + 1 < originalFrames.size() && isClose(originalFrames[i + 1], skimmedFrame, BcDiffTolerance)) {
              continue;
            }

            InteractionRecord irstart, irend;
            irstart.setFromLong(std::min(skimmedFrame.bcAO2D, skimmedFrame.bcEvSel));
            irend.setFromLong(std::max(skimmedFrame.bcAO2D, skimmedFrame.bcEvSel));
            IRFrame skimmedIRFrame(irstart, irend);
            skimmedbcs.push_back({skimmedFrame.bcAO2D, skimmedFrame.bcEvSel, skimmedIRFrame});
            n++;
          }
        } else {
          if (shouldUpdate) {
            firstTrg = j;
          }
        }
      }
      if (n == 1) {
        npair++;
        int bcdiffAO2D = doBCSubtraction(frame.bcAO2D, skimmedbcs[0].bcAO2D);
        int bcdiffEvSel = doBCSubtraction(frame.bcEvSel, skimmedbcs[0].bcEvSel);
        hDiffBCAO2DCount.Fill(std::abs(bcdiffAO2D));
        hDiffBCEvSelCount.Fill(std::abs(bcdiffEvSel));
        hDiffBCCount.Fill(std::abs(doBCSubtraction(frame, skimmedbcs[0])));
        if (frame.bcAO2D == skimmedbcs[0].bcAO2D) {
          npairedBCAO2D++;
        }
        if (frame.bcEvSel == skimmedbcs[0].bcEvSel) {
          npairedBCEvSel++;
        }
      }
      ncloseskimmed += n;
      hNumPairedTriggerCount.Fill(n);
    }

    // if (static_cast<double>(ncloseskimmed) / noriginal > 0.95 || noriginal == 0)
    if (noriginal == 0) {
      // continue;
    }
    selLabels.push_back(labels[trgID]);
    numOriginal.push_back(noriginal);
    numOriginalSingle.push_back(noriginalsingle);
    numOriginalDouble.push_back(noriginaldouble);
    numOriginalMultiple.push_back(noriginalmultiple);
    numSkimmed.push_back(nskimmed);
    numSkimmedSingle.push_back(nskimmedsingle);
    numSkimmedDouble.push_back(nskimmeddouble);
    numSkimmedMultiple.push_back(nskimmedmultiple);

    numpair.push_back(npair);
    numpairedBCAO2D.push_back(npairedBCAO2D);
    numpairedBCEvSel.push_back(npairedBCEvSel);
    numCloseSkimmed.push_back(ncloseskimmed);
    avgDeltaBCAO2D.push_back(hDiffBCAO2DCount.GetMean());
    avgDeltaBCEvSel.push_back(hDiffBCEvSelCount.GetMean());
    avgDeltaBC.push_back(hDiffBCCount.GetMean());
    rmsDeltaBCAO2D.push_back(hDiffBCAO2DCount.GetRMS());
    rmsDeltaBCEvSel.push_back(hDiffBCEvSelCount.GetRMS());
    rmsDeltaBC.push_back(hDiffBCCount.GetRMS());
    avgNumPairedTrigger.push_back(hNumPairedTriggerCount.GetMean());
    rmsNumPairedTrigger.push_back(hNumPairedTriggerCount.GetRMS());
  }
  originalFile->Close();
  skimmedFile->Close();

  TH1D hOriginalTotal("hOriginalTotal", (runNumber + " Original;;Number of events").data(), selLabels.size(), 0, selLabels.size());
  TH1D hOriginalSingles("hOriginalSingles", (runNumber + " Original;;Number of singles").data(), selLabels.size(), 0, selLabels.size());
  TH1D hOriginalDoubles("hOriginalDoubles", (runNumber + " Original;;Number of doubles").data(), selLabels.size(), 0, selLabels.size());
  TH1D hOriginalMultiples("hOriginalMultiples", (runNumber + " Original;;Number of multiples").data(), selLabels.size(), 0, selLabels.size());

  TH1D hSkimmedTotal("hSkimmedTotal", (runNumber + " Skimmed;;Number of events").data(), selLabels.size(), 0, selLabels.size());
  TH1D hSkimmedSingles("hSkimmedSingles", (runNumber + " Skimmed;;Number of singles").data(), selLabels.size(), 0, selLabels.size());
  TH1D hSkimmedDoubles("hSkimmedDoubles", (runNumber + " Skimmed;;Number of doubles").data(), selLabels.size(), 0, selLabels.size());
  TH1D hSkimmedMultiples("hSkimmedMultiples", (runNumber + " Skimmed;;Number of multiples").data(), selLabels.size(), 0, selLabels.size());

  TH1D hTriggerMatchesRatio("hTriggerMatchesRatio", (runNumber + " Skimmed Efficiency;; Matched skimmed triggers / Original singles").data(), selLabels.size(), 0, selLabels.size());       // the ratio of triggers in skimmed dataset whose BC is compatible with original triggers to the number of original triggers, might be duplicate since we check it based on every trigger in unskimmed data
  TH1D hTriggerSingleMatchesRatio("hTriggerSingleMatchesRatio", (runNumber + " Skimmed Efficiency;; One-to-one matches / Original singles").data(), selLabels.size(), 0, selLabels.size()); // the ratio of 1-1 paired triggers to the number of original triggers
  TH1D hMatchesSameBCAO2DRatio("hMatchesSameBCAO2DRatio", (runNumber + " One-to-one matches;; Matchess with same BC_{AO2D} / Total").data(), selLabels.size(), 0, selLabels.size());        // In 1-1 matches, the ratio of matches who have same BCAO2D
  TH1D hMatchesSameBCEvSelRatio("hMatchesSameBCEvSelRatio", (runNumber + " One-to-one matches;; Matches with same BC_{EvSel} / Total").data(), selLabels.size(), 0, selLabels.size());      // In 1-1 matches, the ratio of matches who have same BCEvSel
  TH1D hDiffBCAO2D("hDiffBCAO2D", (runNumber + " One-to-one matches;;|#DeltaBC_{AO2D}|").data(), selLabels.size(), 0, selLabels.size());                                                    // difference in BCAO2D of 1-1 matches
  TH1D hDiffBCEvSel("hDiffBCEvSel", (runNumber + " One-to-one matches;;|#DeltaBC_{EvSel}|").data(), selLabels.size(), 0, selLabels.size());                                                 // difference in BCEvSel of 1-1 matches
  TH1D hDiffBC("hDiffBC", (runNumber + " One-to-one matches;;|#DeltaBC|").data(), selLabels.size(), 0, selLabels.size());                                                                   // difference between the BC tuple, expected to be 0 if BcDiffTolerance = 0
  TH1D hNumMatchesInSkimmed("hNumMatchesInSkimmed", (runNumber + " number of matched triggers in skimmed data;;Matched trigger count").data(), selLabels.size(), 0, selLabels.size());      // number of triggers in skimmed data which are compatible in the BC ranges of singles in original selection

  for (std::size_t i = 0; i < selLabels.size(); i++) {
    // Original data
    hOriginalTotal.GetXaxis()->SetBinLabel(i + 1, selLabels[i].c_str());
    hOriginalSingles.GetXaxis()->SetBinLabel(i + 1, selLabels[i].c_str());
    hOriginalDoubles.GetXaxis()->SetBinLabel(i + 1, selLabels[i].c_str());
    hOriginalMultiples.GetXaxis()->SetBinLabel(i + 1, selLabels[i].c_str());

    hOriginalTotal.SetBinContent(i + 1, numOriginal[i]);
    hOriginalTotal.SetBinError(i + 1, std::sqrt(numOriginal[i]));
    hOriginalSingles.SetBinContent(i + 1, numOriginalSingle[i]);
    hOriginalSingles.SetBinError(i + 1, std::sqrt(numOriginalSingle[i]));
    hOriginalDoubles.SetBinContent(i + 1, numOriginalDouble[i]);
    hOriginalDoubles.SetBinError(i + 1, std::sqrt(numOriginalDouble[i]));
    hOriginalMultiples.SetBinContent(i + 1, numOriginalMultiple[i]);
    hOriginalMultiples.SetBinError(i + 1, std::sqrt(numOriginalMultiple[i]));

    // Skimmed data
    hSkimmedTotal.GetXaxis()->SetBinLabel(i + 1, selLabels[i].c_str());
    hSkimmedSingles.GetXaxis()->SetBinLabel(i + 1, selLabels[i].c_str());
    hSkimmedDoubles.GetXaxis()->SetBinLabel(i + 1, selLabels[i].c_str());
    hSkimmedMultiples.GetXaxis()->SetBinLabel(i + 1, selLabels[i].c_str());

    hSkimmedTotal.SetBinContent(i + 1, numSkimmed[i]);
    hSkimmedTotal.SetBinError(i + 1, std::sqrt(numSkimmed[i]));
    hSkimmedSingles.SetBinContent(i + 1, numSkimmedSingle[i]);
    hSkimmedSingles.SetBinError(i + 1, std::sqrt(numSkimmedSingle[i]));
    hSkimmedDoubles.SetBinContent(i + 1, numSkimmedDouble[i]);
    hSkimmedDoubles.SetBinError(i + 1, std::sqrt(numSkimmedDouble[i]));
    hSkimmedMultiples.SetBinContent(i + 1, numSkimmedMultiple[i]);
    hSkimmedMultiples.SetBinError(i + 1, std::sqrt(numSkimmedMultiple[i]));

    // Matches QA
    hTriggerMatchesRatio.GetXaxis()->SetBinLabel(i + 1, selLabels[i].c_str());
    hTriggerSingleMatchesRatio.GetXaxis()->SetBinLabel(i + 1, selLabels[i].c_str());
    hMatchesSameBCAO2DRatio.GetXaxis()->SetBinLabel(i + 1, selLabels[i].c_str());
    hMatchesSameBCEvSelRatio.GetXaxis()->SetBinLabel(i + 1, selLabels[i].c_str());
    hDiffBCAO2D.GetXaxis()->SetBinLabel(i + 1, selLabels[i].c_str());
    hDiffBCEvSel.GetXaxis()->SetBinLabel(i + 1, selLabels[i].c_str());
    hDiffBC.GetXaxis()->SetBinLabel(i + 1, selLabels[i].c_str());
    hNumMatchesInSkimmed.GetXaxis()->SetBinLabel(i + 1, selLabels[i].c_str());

    if (numpair[i] > 0) {
      hMatchesSameBCAO2DRatio.SetBinContent(i + 1, static_cast<double>(numpairedBCAO2D[i]) / numpair[i]);
      hMatchesSameBCEvSelRatio.SetBinContent(i + 1, static_cast<double>(numpairedBCEvSel[i]) / numpair[i]);
    }
    hTriggerMatchesRatio.SetBinContent(i + 1, numCloseSkimmed[i]);
    hTriggerMatchesRatio.SetBinError(i + 1, std::sqrt(numCloseSkimmed[i]));
    hTriggerSingleMatchesRatio.SetBinContent(i + 1, numpair[i]);
    hTriggerSingleMatchesRatio.SetBinError(i + 1, std::sqrt(numpair[i]));
    hDiffBCAO2D.SetBinContent(i + 1, avgDeltaBCAO2D[i]);
    hDiffBCAO2D.SetBinError(i + 1, rmsDeltaBCAO2D[i]);
    hDiffBCEvSel.SetBinContent(i + 1, avgDeltaBCEvSel[i]);
    hDiffBCEvSel.SetBinError(i + 1, rmsDeltaBCEvSel[i]);
    hDiffBC.SetBinContent(i + 1, avgDeltaBC[i]);
    hDiffBC.SetBinError(i + 1, rmsDeltaBC[i]);
    hNumMatchesInSkimmed.SetBinContent(i + 1, avgNumPairedTrigger[i]);
    hNumMatchesInSkimmed.SetBinError(i + 1, rmsNumPairedTrigger[i]);
  }

  TH1D* hTriggerEff = nullptr; // Ratio of the total number of triggers in skimmed data to that in original data (not the real efficiency since the downscalings are removed in skimmed for this QA)
  TH1D *hOriginalSinglesRatio = nullptr, *hOriginalDoublesRatio = nullptr, *hOriginalMultiplesRatio = nullptr;
  TH1D *hSkimmedSinglesRatio = nullptr, *hSkimmedDoublesRatio = nullptr, *hSkimmedMultiplesRatio = nullptr;

  hTriggerEff = dynamic_cast<TH1D*>(hSkimmedTotal.Clone("hTriggerEff"));
  hTriggerEff->SetTitle((runNumber + " skimmed efficiency;; Skimmed / Original").data());
  hTriggerEff->Divide(&hOriginalTotal);
  hTriggerMatchesRatio.Divide(&hOriginalSingles);
  hTriggerSingleMatchesRatio.Divide(&hOriginalSingles);
  hOriginalSinglesRatio = dynamic_cast<TH1D*>(hOriginalSingles.Clone("hOriginalSinglesRatio"));
  hOriginalSinglesRatio->SetTitle((runNumber + " Original;;Singles / Total").data());
  hOriginalSinglesRatio->Divide(&hOriginalTotal);
  hOriginalDoublesRatio = dynamic_cast<TH1D*>(hOriginalDoubles.Clone("hOriginalDoublesRatio"));
  hOriginalDoublesRatio->SetTitle((runNumber + " Original;;Doubles / Total").data());
  hOriginalDoublesRatio->Divide(&hOriginalTotal);
  hOriginalMultiplesRatio = dynamic_cast<TH1D*>(hOriginalMultiples.Clone("hOriginalMultiplesRatio"));
  hOriginalMultiplesRatio->SetTitle((runNumber + " Original;;Multiples / Total").data());
  hOriginalMultiplesRatio->Divide(&hOriginalTotal);

  hSkimmedSinglesRatio = dynamic_cast<TH1D*>(hSkimmedSingles.Clone("hSkimmedSinglesRatio"));
  hSkimmedSinglesRatio->SetTitle((runNumber + " Skimmed;;Singles / Total").data());
  hSkimmedSinglesRatio->Divide(&hSkimmedTotal);
  hSkimmedDoublesRatio = dynamic_cast<TH1D*>(hSkimmedDoubles.Clone("hSkimmedDoublesRatio"));
  hSkimmedDoublesRatio->SetTitle((runNumber + " Skimmed;;Doubles / Total").data());
  hSkimmedDoublesRatio->Divide(&hSkimmedTotal);
  hSkimmedMultiplesRatio = dynamic_cast<TH1D*>(hSkimmedMultiples.Clone("hSkimmedMultiplesRatio"));
  hSkimmedMultiplesRatio->SetTitle((runNumber + " Skimmed;;Multiples / Total").data());
  hSkimmedMultiplesRatio->Divide(&hSkimmedTotal);

  TFile fout(outputFileName, "UPDATE");
  fout.cd();
  TDirectory* dir = fout.mkdir(runNumber.data(), "", true); // reuse the directory if output.root already contains this run
  dir->cd();
  hTriggerEff->Write();
  hTriggerMatchesRatio.Write();
  hTriggerSingleMatchesRatio.Write();
  hDiffBCAO2D.Write();
  hDiffBCEvSel.Write();
  hNumMatchesInSkimmed.Write();
  if (BcDiffTolerance > 0) {
    hDiffBC.Write();
  }
  TDirectory* dirextra = dir->mkdir("ExtraQA", "", true);
  dirextra->cd();
  hOriginalTotal.Write();
  hOriginalSingles.Write();
  hOriginalDoubles.Write();
  hOriginalMultiples.Write();
  hOriginalSinglesRatio->Write();
  hOriginalDoublesRatio->Write();
  hOriginalMultiplesRatio->Write();
  hSkimmedTotal.Write();
  hSkimmedSingles.Write();
  hSkimmedDoubles.Write();
  hSkimmedMultiples.Write();
  hSkimmedSinglesRatio->Write();
  hSkimmedDoublesRatio->Write();
  hSkimmedMultiplesRatio->Write();
  hMatchesSameBCAO2DRatio.Write();
  hMatchesSameBCEvSelRatio.Write();
  fout.Close();

  // Do checks for trigger
  for (std::size_t trgID = 0; trgID < labels.size(); trgID++) {
    // if (trgID == 77 || trgID == 78 || trgID == 79) {
    // checkBCForSelectedTrg(originalAllFrames[trgID], skimmedAllFrames[trgID], runNumber, labels[trgID]);
    //}
  }
}
