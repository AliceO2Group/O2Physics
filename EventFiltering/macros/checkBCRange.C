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

/// \file checkBCRange.C
/// \brief Check that all BCs selected by the CEFP are covered by the stored BC ranges
/// \author Maximiliano Puccio <maximiliano.puccio@cern.ch>

#include <CommonDataFormat/IRFrame.h>
#include <CommonDataFormat/InteractionRecord.h>

#include <TDirectory.h>
#include <TFile.h>
#include <TString.h>
#include <TTree.h>

#include <RtypesCore.h>

#include <array>
#include <cstdint>
#include <iostream>
#include <vector>

using o2::InteractionRecord;
using o2::dataformats::IRFrame;

// the CEFP decision is stored either in one 64-bit branch (older productions) or split into two (bits 0-63 and 64-127)
void setCefpBranches(TTree* tree, const char* name, std::array<ULong64_t, 2>& mask)
{
  mask = {0, 0};
  if (tree->GetBranch(name)) {
    tree->SetBranchAddress(name, mask.data());
  } else {
    tree->SetBranchAddress(Form("%s0", name), mask.data());
    tree->SetBranchAddress(Form("%s1", name), &mask[1]);
  }
}

void checkBCRange(const char* filename = "AO2D.root")
{

  // Open the ROOT file and get the trees
  TFile inputFile(filename, "READ");

  // Loop over the TDirectories in the input file
  int selectedEvs{0}, bcRanges{0}, totNotFound{0};
  for (const auto& directoryKey : *inputFile.GetListOfKeys()) {

    // std::cout << "Processing directory " << directoryKey->GetName() << std::endl;
    auto dirName = directoryKey->GetName();
    auto* treeRanges = dynamic_cast<TTree*>(inputFile.Get(Form("%s/O2bcranges", dirName)));
    auto* treeDecision = dynamic_cast<TTree*>(inputFile.Get(Form("%s/O2cefpdecision", dirName)));
    if (!treeRanges || !treeDecision) {
      std::cerr << "Error: could not find the required trees in directory " << dirName << std::endl;
      continue;
    }

    // Get the branches we need from the trees
    ULong64_t bcstart = 0, bcend = 0, globalBCId = 0, evSelBC = 0;
    std::array<ULong64_t, 2> cefpSelected{};
    treeRanges->SetBranchAddress("fBCstart", &bcstart);
    treeRanges->SetBranchAddress("fBCend", &bcend);
    treeDecision->SetBranchAddress("fGlobalBCId", &globalBCId);
    treeDecision->SetBranchAddress("fEvSelBC", &evSelBC);
    setCefpBranches(treeDecision, "fCefpSelected", cefpSelected);

    std::vector<InteractionRecord> bcids;
    // Loop over the entries in the decision tree and check if the BC range is valid
    int nEntriesDecision = treeDecision->GetEntries();
    for (int iEntryDecision = 0; iEntryDecision < nEntriesDecision; ++iEntryDecision) {
      treeDecision->GetEntry(iEntryDecision);
      if (cefpSelected[0] == 0 && cefpSelected[1] == 0) {
        continue;
      }
      selectedEvs++;
      InteractionRecord ir;
      ir.setFromLong(globalBCId);
      bcids.push_back(ir);
      if (globalBCId != evSelBC) {
        ir.setFromLong(evSelBC);
        bcids.push_back(ir);
      }
    }
    std::vector<bool> found(bcids.size(), false);

    // Loop over the entries in the ranges tree and check if the BC range is valid
    int nEntriesRanges = treeRanges->GetEntries();
    bcRanges += treeRanges->GetEntries();
    for (int iEntryRanges = 0; iEntryRanges < nEntriesRanges; ++iEntryRanges) {
      treeRanges->GetEntry(iEntryRanges);
      InteractionRecord irstart, irend;
      irstart.setFromLong(bcstart);
      irend.setFromLong(bcend);
      if (irstart > irend) {
        std::cerr << "Error: start BC " << irstart << " is larger than end BC " << irend << std::endl;
      }
      IRFrame frame(irstart, irend);
      for (uint32_t i = 0; i < bcids.size(); i++) {
        auto& bcid = bcids[i];
        if (frame.isOutside(bcid) == IRFrame::Inside) {
          found[i] = true;
        }
      }
    }
    int notFound = 0;
    for (uint32_t i = 0; i < bcids.size(); i++) {
      notFound += static_cast<int>(!found[i]);
    }
    totNotFound += notFound;
    std::cout << "Found " << notFound << " BCs not in ranges out of " << bcids.size() << std::endl;
  }
  std::cout << "Total selected events: " << selectedEvs << ", total number of ranges: " << bcRanges << std::endl;
  std::cout << totNotFound << " BCs not in ranges --> " << ((totNotFound == 0) ? "OK" : "NOT OK") << std::endl;
}

void checkBCRange(const char* filename, const char* rangeFileName)
{

  // Open the ROOT file and get the trees
  TFile inputFile(filename);
  TFile rangeFile(rangeFileName);

  std::vector<IRFrame> frames;
  for (const auto& key : *rangeFile.GetListOfKeys()) {
    auto dir = dynamic_cast<TDirectory*>(rangeFile.Get(key->GetName()));
    if (!dir) {
      continue;
    }
    auto tree = dynamic_cast<TTree*>(dir->Get("O2bcranges"));
    if (!tree) {
      continue;
    }
    ULong64_t bcstart = 0, bcend = 0;
    tree->SetBranchAddress("fBCstart", &bcstart);
    tree->SetBranchAddress("fBCend", &bcend);
    for (int i = 0; i < tree->GetEntries(); i++) {
      tree->GetEntry(i);
      InteractionRecord irstart, irend;
      irstart.setFromLong(bcstart);
      irend.setFromLong(bcend);
      frames.emplace_back(irstart, irend);
    }
  }

  // TList* directoryList = inputFile.GetListOfKeys(); // FIXME: unused
  std::vector<InteractionRecord> bcids;
  for (const auto& key : *inputFile.GetListOfKeys()) {
    auto* treeDecision = dynamic_cast<TTree*>(inputFile.Get(Form("%s/O2cefpdecision", key->GetName())));
    if (!treeDecision) {
      continue;
    }
    // Get the branches we need from the trees
    ULong64_t globalBCId = 0, evSelBC = 0;
    std::array<ULong64_t, 2> cefpSelected{};
    treeDecision->SetBranchAddress("fGlobalBCId", &globalBCId);
    treeDecision->SetBranchAddress("fEvSelBC", &evSelBC);
    setCefpBranches(treeDecision, "fCefpSelected", cefpSelected);

    // Loop over the entries in the decision tree and check if the BC range is valid
    int nEntriesDecision = treeDecision->GetEntries();
    for (int iEntryDecision = 0; iEntryDecision < nEntriesDecision; ++iEntryDecision) {
      treeDecision->GetEntry(iEntryDecision);
      if (cefpSelected[0] == 0 && cefpSelected[1] == 0) {
        continue;
      }
      InteractionRecord ir;
      ir.setFromLong(globalBCId);
      bcids.push_back(ir);
      if (globalBCId != evSelBC) {
        ir.setFromLong(evSelBC);
        bcids.push_back(ir);
      }
    }
  }

  std::vector<bool> found(bcids.size(), false);
  for (uint32_t i{0}; i < bcids.size(); i++) {
    for (const auto& frame : frames) {
      if (frame.isOutside(bcids[i]) == IRFrame::Inside) {
        found[i] = true;
        break;
      }
    }
  }
  int notFound = 0;
  for (uint32_t i = 0; i < bcids.size(); i++) {
    notFound += static_cast<int>(!found[i]);
  }
  std::cout << "Found " << notFound << " BCs not in ranges out of " << bcids.size() << std::endl;
  if (notFound == 0) {
    std::cout << "All BCs found in ranges --> OK" << std::endl;
  }
}

void checkBCRangeInAO2D(const char* filename, const char* rangeFileName)
{
  // Open the ROOT file and get the trees
  TFile inputFile(filename);
  TFile rangeFile(rangeFileName);

  std::vector<IRFrame> frames;
  std::vector<int> counts;
  for (const auto& key : *rangeFile.GetListOfKeys()) {
    auto dir = dynamic_cast<TDirectory*>(rangeFile.Get(key->GetName()));
    if (!dir) {
      continue;
    }
    auto tree = dynamic_cast<TTree*>(dir->Get("O2bcranges"));
    if (!tree) {
      continue;
    }
    ULong64_t bcstart = 0, bcend = 0;
    tree->SetBranchAddress("fBCstart", &bcstart);
    tree->SetBranchAddress("fBCend", &bcend);
    for (int i = 0; i < tree->GetEntries(); i++) {
      tree->GetEntry(i);
      InteractionRecord irstart, irend;
      irstart.setFromLong(bcstart);
      irend.setFromLong(bcend);
      frames.emplace_back(irstart, irend);
      counts.emplace_back(0);
    }
  }

  for (const auto& key : *inputFile.GetListOfKeys()) {
    auto dir = dynamic_cast<TDirectory*>(inputFile.Get(key->GetName()));
    if (!dir) {
      continue;
    }
    auto tree = dynamic_cast<TTree*>(dir->Get("O2bc"));
    if (!tree) {
      continue;
    }
    ULong64_t bcId = 0;
    tree->SetBranchAddress("fGlobalBC", &bcId);
    for (int i = 0; i < tree->GetEntries(); i++) {
      tree->GetEntry(i);
      InteractionRecord ir;
      ir.setFromLong(bcId);
      for (uint32_t j{0}; j < frames.size(); j++) {
        if (frames[j].isOutside(ir) == IRFrame::Inside) {
          counts[j]++;
          break;
        }
      }
    }
  }

  int missing = 0;
  for (uint32_t j{0}; j < frames.size(); j++) {
    if (counts[j] == 0) {
      std::cout << "BC range " << j << " has no events" << std::endl;
      missing++;
    }
  }
  std::cout << "Found " << missing << " BC ranges with no events out of " << frames.size() << std::endl;
}
