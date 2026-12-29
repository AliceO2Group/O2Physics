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
//
/// \author Contact: iarsene@cern.ch, i.c.arsene@fys.uio.no
/// \file AnalysisCut.h
/// \brief Class for analysis cuts applied on the variables defined in the VarManager
//

#ifndef PWGDQ_CORE_ANALYSISCUT_H_
#define PWGDQ_CORE_ANALYSISCUT_H_

#include <TF1.h>
#include <TNamed.h>

#include <Rtypes.h>

#include <cmath>
#include <cstdint>
#include <memory>
#include <vector>

//_________________________________________________________________________
class AnalysisCut : public TNamed
{
 public:
  AnalysisCut() = default;
  AnalysisCut(const char* name, const char* title);
  AnalysisCut(const AnalysisCut& c);
  AnalysisCut& operator=(const AnalysisCut& c);
  ~AnalysisCut() override;

  // NOTE: Apply a selection on variable "var" to be in the range [cutLow,cutHigh] or outside this range if "exclude" is set to true
  // NOTE: If a dependent variable is specified, then the selection is applied only if the dependent variable is in the range [depCutLow,depCutHigh]
  // NOTE:       or outside if "depCutExclude" is true
  template <typename T1, typename T2>
  void addCut(int var, T1 cutLow, T2 cutHigh, bool exclude = false,
              int dependentVar = -1, float depCutLow = 0., float depCutHigh = 0., bool depCutExclude = false,
              int dependentVar2 = -1, float depCut2Low = 0., float depCut2High = 0., bool depCut2Exclude = false);

  virtual bool isSelected(float* values);

  static std::vector<int> fgUsedVars; //! vector of used variables

  void printCuts();

  struct CutContainer {
    int16_t fVar = -1;     // variable to be cut upon
    float fLow = 0.0f;     // lower limit for the var
    float fHigh = 0.0f;    // upper limit for the var
    bool fExclude = false; // if true, use the selection range for exclusion

    int16_t fDepVar = -1;     // first (optional) variable on which the cut depends
    float fDepLow = 0.0f;     // lower limit for the first dependent var
    float fDepHigh = 0.0f;    // upper limit for the first dependent var
    bool fDepExclude = false; // if true, then use the dependent variable range as exclusion

    int16_t fDepVar2 = -1;     // second (optional) variable on which the cut depends
    float fDep2Low = 0.0f;     // lower limit for the second dependent var
    float fDep2High = 0.0f;    // upper limit for the second dependent var
    bool fDep2Exclude = false; // if true, then use the dependent variable range as exclusion

    std::shared_ptr<TF1> fFuncLow;  // function for the lower limit cut
    std::shared_ptr<TF1> fFuncHigh; // function for the upper limit cut
  };

 protected:
  std::vector<CutContainer> fCuts;
};

//____________________________________________________________________________
template <typename T1, typename T2>
void AnalysisCut::addCut(int var, T1 cutLow, T2 cutHigh, bool exclude,
                         int dependentVar, float depCutLow, float depCutHigh, bool depCutExclude,
                         int dependentVar2, float depCut2Low, float depCut2High, bool depCut2Exclude)
{
  //
  // Add a cut
  //
  CutContainer cut = {};

  if constexpr (std::is_same_v<T1, std::shared_ptr<TF1>>) {
    if (dependentVar < 0) {
      return;
    }
    cut.fFuncLow = cutLow;
    cut.fLow = -9999.0;
  } else {
    cut.fFuncLow = nullptr;
    cut.fLow = cutLow;
  }
  if constexpr (std::is_same_v<T2, std::shared_ptr<TF1>>) {
    if (dependentVar < 0) {
      return;
    }
    cut.fFuncHigh = cutHigh;
    cut.fHigh = -9999.0;
  } else {
    cut.fFuncHigh = nullptr;
    cut.fHigh = cutHigh;
  }
  cut.fVar = var;
  cut.fExclude = exclude;
  fgUsedVars.push_back(var);

  cut.fDepVar = dependentVar;
  cut.fDepLow = depCutLow;
  cut.fDepHigh = depCutHigh;
  cut.fDepExclude = depCutExclude;
  if (dependentVar != -1) {
    fgUsedVars.push_back(dependentVar);
  }

  cut.fDepVar2 = dependentVar2;
  cut.fDep2Low = depCut2Low;
  cut.fDep2High = depCut2High;
  cut.fDep2Exclude = depCut2Exclude;
  if (dependentVar2 != -1) {
    fgUsedVars.push_back(dependentVar2);
  }

  fCuts.push_back(cut);
}

//____________________________________________________________________________
inline bool AnalysisCut::isSelected(float* values)
{
  //
  // apply the configured cuts
  //
  // iterate over cuts
  for (std::vector<CutContainer>::iterator it = fCuts.begin(); it != fCuts.end(); ++it) {
    // check whether a dependent variables were enabled and if they are in the requested range
    if ((*it).fDepVar != -1) {
      bool inRange = (values[(*it).fDepVar] > (*it).fDepLow && values[(*it).fDepVar] <= (*it).fDepHigh);
      if (!inRange && !((*it).fDepExclude)) {
        continue;
      }
      if (inRange && (*it).fDepExclude) {
        continue;
      }
    }
    if ((*it).fDepVar2 != -1) {
      bool inRange = (values[(*it).fDepVar2] > (*it).fDep2Low && values[(*it).fDepVar2] <= (*it).fDep2High);
      if (!inRange && !((*it).fDep2Exclude)) {
        continue;
      }
      if (inRange && (*it).fDep2Exclude) {
        continue;
      }
    }
    // obtain the low and high cut values (either directly as a value or from a function)
    float cutLow = NAN, cutHigh = NAN;
    if ((*it).fFuncLow) {
      cutLow = ((*it).fFuncLow)->Eval(values[(*it).fDepVar]);
    } else {
      cutLow = ((*it).fLow);
    }
    if ((*it).fFuncHigh) {
      cutHigh = ((*it).fFuncHigh)->Eval(values[(*it).fDepVar]);
    } else {
      cutHigh = ((*it).fHigh);
    }
    // apply the cut and return the decision
    bool inRange = (values[(*it).fVar] >= cutLow && values[(*it).fVar] <= cutHigh);
    if (!inRange && !((*it).fExclude)) {
      return false;
    }
    if (inRange && ((*it).fExclude)) {
      return false;
    }
  }

  return true;
}

#endif // PWGDQ_CORE_ANALYSISCUT_H_
