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

#ifndef PWGDQ_MACROS_FIT_LIBRARY_VWGPDF_H_
#define PWGDQ_MACROS_FIT_LIBRARY_VWGPDF_H_

#include <RooAbsPdf.h>
#include <RooAbsReal.h>
#include <RooRealProxy.h>
#include <TObject.h>

#include <Rtypes.h>
#include <RtypesCore.h>

class VWGPdf : public RooAbsPdf
{
 public:
  VWGPdf() = default;
  VWGPdf(const char* name, const char* title,
         RooAbsReal& _x,
         RooAbsReal& A,
         RooAbsReal& B,
         RooAbsReal& C);
  VWGPdf(const VWGPdf& other, const char* name = 0);
  virtual TObject* clone(const char* newname) const { return new VWGPdf(*this, newname); }
  inline virtual ~VWGPdf() = default;

 protected:
  RooRealProxy x;
  RooRealProxy A;
  RooRealProxy B;
  RooRealProxy C;

  Double_t evaluate() const;

 private:
  ClassDef(VWGPdf, 1) // Your description goes here...
};

#endif // PWGDQ_MACROS_FIT_LIBRARY_VWGPDF_H_
