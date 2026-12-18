//# PBMath1DIPoly.cc: Implementation for PBMath1DIPoly
//# Copyright (C) 1996,1997,1998,1999,2003
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This library is free software; you can redistribute it and/or modify it
//# under the terms of the GNU Library General Public License as published by
//# the Free Software Foundation; either version 2 of the License, or (at your
//# option) any later version.
//#
//# This library is distributed in the hope that it will be useful, but WITHOUT
//# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Library General Public
//# License for more details.
//#
//# You should have received a copy of the GNU Library General Public License
//# along with this library; if not, write to the Free Software Foundation,
//# Inc., 675 Massachusetts Ave, Cambridge, MA 02139, USA.
//#
//# Correspondence concerning AIPS++ should be adressed as follows:
//#        Internet email: aips2-request@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//#
//# $Id$
 
#include <casacore/casa/aips.h>
#include <casacore/casa/BasicSL/Complex.h>
#include <casacore/casa/BasicMath/Math.h>
#include <synthesis/MeasurementComponents/PBMath1DIPoly.h>
#include <casacore/casa/Quanta.h>
#include <casacore/measures/Measures.h>



namespace casacore { //# NAMESPACE CASACORE - BEGIN

PBMath1DIPoly::PBMath1DIPoly(const Vector<double>& coeff, Quantity maxRad,
			     Quantity refFreq, 
			     bool isThisVP,
			     BeamSquint squint,
			     bool useSymmetricBeam) :
  PBMath1D(maxRad, refFreq, isThisVP, squint, useSymmetricBeam),
  coeff_p(coeff)
{
  fillPBArray();    

  if (useSymmetricBeam) {
    symmetrizeSquintedBeam();
  }
};



PBMath1DIPoly::~PBMath1DIPoly()
{
};


PBMath1DIPoly& PBMath1DIPoly::operator=(const PBMath1DIPoly& other)
{
  if (this == &other)
    return *this;

  PBMath1D::operator=(other);
  coeff_p = other.coeff_p;
  return *this;
};




void PBMath1DIPoly::fillPBArray()
{

  LogIO os(LogOrigin("PBMath1DIPoly", "fillPBArray"));
  unsigned int nSamples=10000;
  vp_p.resize(nSamples);

  inverseIncrementRadius_p=double(nSamples-1)/maximumRadius_p.getValue("'");
  double x2;   double y;
  double taper;
  for(unsigned int i=0;i<nSamples;i++) {
    taper = 0.0;
    x2 = square( (double(i)/inverseIncrementRadius_p) );
    y = 1;
    for (unsigned int j=0;j<coeff_p.nelements();j++) {
      taper += y * coeff_p(j);
      y *= x2;
    }
    if (taper == 0.0) {
      vp_p(i) = 0;
    } else {
      if (isThisVP_p) {
	vp_p(i) = 1.0/taper;
      } else {
	vp_p(i) = 1.0/sqrt(taper);
      }
    }
  }
};


// Bool PBMath1DIPoly::flushToTable(Table& beamSubTable, Int iRow)
// {};


void
PBMath1DIPoly::summary(int nValues)
{
  PBMath1D::summary(nValues);
   LogIO os(LogOrigin("PBMath1DIPoly", "summary"));
   os << "Even Powered Coefficients: " << coeff_p <<  LogIO::POST;
};

} //# NAMESPACE CASACORE - END

