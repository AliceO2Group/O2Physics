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

#include "Pol4ExpPdf.h"

#include <RooAbsPdf.h>
#include <RooAbsReal.h>
#include <TMath.h>

#include <Rtypes.h>
#include <RtypesCore.h>

#include <math.h>

ClassImp(Pol4ExpPdf);

Pol4ExpPdf::Pol4ExpPdf(const char* name, const char* title,
                       RooAbsReal& _x,
                       RooAbsReal& P0,
                       RooAbsReal& P1,
                       RooAbsReal& P2,
                       RooAbsReal& P3,
                       RooAbsReal& P4,
                       RooAbsReal& P5) : RooAbsPdf(name, title),
                                         x("x", "x", this, _x),
                                         P0("P0", "P0", this, P0),
                                         P1("P1", "P1", this, P1),
                                         P2("P2", "P2", this, P2),
                                         P3("P3", "P3", this, P3),
                                         P4("P4", "P4", this, P4),
                                         P5("P5", "P5", this, P5)
{
}

Pol4ExpPdf::Pol4ExpPdf(const Pol4ExpPdf& other, const char* name) : RooAbsPdf(other, name),
                                                                    x("x", this, other.x),
                                                                    P0("P0", this, other.P0),
                                                                    P1("P1", this, other.P1),
                                                                    P2("P2", this, other.P2),
                                                                    P3("P3", this, other.P3),
                                                                    P4("P4", this, other.P4),
                                                                    P5("P5", this, other.P5)
{
}

Double_t Pol4ExpPdf::evaluate() const
{
  return (P0 + P1 * x + P2 * x * x + P3 * x * x * x + P4 * x * x * x * x) * TMath::Exp(-P5 * x);
}
