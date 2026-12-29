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

/// \file cefpOutputChecker.C
/// \brief Recompute the CEFP filter and scaler counters from the O2cefpdecision trees and compare them with the reference histograms
/// \author Maximiliano Puccio <maximiliano.puccio@cern.ch>

#include <TFile.h>
#include <TH1.h>
#include <TString.h>
#include <TTree.h>

#include <RtypesCore.h>

// the CEFP decision is stored either in one 64-bit branch (older productions) or split into two (bits 0-63 and 64-127)
constexpr ULong64_t NBitsPerWord = 64; // one 64-bit word per CEFP decision branch
constexpr ULong64_t NCefpBits = 2 * NBitsPerWord;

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

#include <array>
#include <iostream>
#include <string>

void cefpOutputChecker(const std::string& histoFile = "AnalysisResults.root", const std::string& treeFile = "AO2D.root")
{
  TFile referenceFile(histoFile.data());
  TH1* refScalers = dynamic_cast<TH1*>(referenceFile.Get("central-event-filter-task/scalers/mScalers"));
  TH1* refFilters = dynamic_cast<TH1*>(referenceFile.Get("central-event-filter-task/scalers/mFiltered"));
  if (!refScalers || !refFilters) {
    std::cerr << "Error: could not read the CEFP scalers from " << histoFile << std::endl;
    return;
  }

  TFile outputFile("cefpOutputChecker.root", "recreate");
  TH1* newFilters = dynamic_cast<TH1*>(refFilters->Clone("newFilters"));
  TH1* newScalers = dynamic_cast<TH1*>(refScalers->Clone("newScalers"));
  newFilters->Reset();
  newScalers->Reset();

  TFile inputFile(treeFile.data());
  for (const auto& key : *(inputFile.GetListOfKeys())) {
    auto* cefpTree = dynamic_cast<TTree*>(inputFile.Get(Form("%s/O2cefpdecision", key->GetName())));
    if (!cefpTree) {
      continue;
    }
    std::array<ULong64_t, 2> fCefpSelected{}, fCefpTriggered{};
    setCefpBranches(cefpTree, "fCefpSelected", fCefpSelected);
    setCefpBranches(cefpTree, "fCefpTriggered", fCefpTriggered);
    for (int i = 0; i < cefpTree->GetEntries(); i++) {
      cefpTree->GetEntry(i);
      newFilters->Fill(0);
      newScalers->Fill(0);
      for (ULong64_t j = 0; j < NCefpBits; j++) {
        if ((fCefpSelected[j / NBitsPerWord] & (1ull << (j % NBitsPerWord))) != 0u) {
          newFilters->Fill(j + 1);
        }
        if ((fCefpTriggered[j / NBitsPerWord] & (1ull << (j % NBitsPerWord))) != 0u) {
          newScalers->Fill(j + 1);
        }
      }
      if (fCefpSelected[0] != 0u || fCefpSelected[1] != 0u) {
        newFilters->Fill(newFilters->GetNbinsX() - 1);
      }
      if (fCefpTriggered[0] != 0u || fCefpTriggered[1] != 0u) {
        newScalers->Fill(newScalers->GetNbinsX() - 1);
      }
    }
  }

  outputFile.cd();
  newFilters->Write();
  newScalers->Write();
  newScalers->Divide(refScalers);
  newFilters->Divide(refFilters);
  newFilters->Write("ratioFilters");
  newScalers->Write("ratioScalers");
}
