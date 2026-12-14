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

/// \author Luca Micheletti <luca.micheletti@cern.ch>, CERN

#ifndef PWGDQ_MACROS_FIT_LIBRARY_POL4EXPPDF_H_
#define PWGDQ_MACROS_FIT_LIBRARY_POL4EXPPDF_H_

#include <RooAbsPdf.h>
#include <RooAbsReal.h>
#include <RooRealProxy.h>
#include <TObject.h>
#include <TString.h>

#include <Rtypes.h>
#include <RtypesCore.h>

TString nameParameters[] = {"p0", "p1", "p2", "p3", "p4", "p5", "N_bkg", "N_sig", "mean", "width"};

class Pol4ExpPdf : public RooAbsPdf
{
 public:
  Pol4ExpPdf() = default;
  Pol4ExpPdf(const char* name, const char* title,
             RooAbsReal& _x,
             RooAbsReal& P0,
             RooAbsReal& P1,
             RooAbsReal& P2,
             RooAbsReal& P3,
             RooAbsReal& P4,
             RooAbsReal& P5);
  Pol4ExpPdf(const Pol4ExpPdf& other, const char* name = 0);
  virtual TObject* clone(const char* newname) const { return new Pol4ExpPdf(*this, newname); }
  inline virtual ~Pol4ExpPdf() = default;

 protected:
  RooRealProxy x;
  RooRealProxy P0;
  RooRealProxy P1;
  RooRealProxy P2;
  RooRealProxy P3;
  RooRealProxy P4;
  RooRealProxy P5;

  Double_t evaluate() const;

 private:
  ClassDef(Pol4ExpPdf, 1) // Your description goes here...
};

#endif // PWGDQ_MACROS_FIT_LIBRARY_POL4EXPPDF_H_
