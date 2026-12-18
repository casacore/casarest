//# WTerm.cc: implementation of WTerm
//# Copyright (C) 2007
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
#include <synthesis/MeasurementComponents/WTerm.h>
#include <numbers>


namespace casacore { //# NAMESPACE CASACORE - BEGIN
  
  void WTerm::applySky(Matrix<Complex>& screen, 
		       const int wPixel,
		       const Vector<double>& sampling,
		       const double wScale,
		       const int inner)
  {
    int convSize = screen.shape()(0);
    if(wPixel>0) 
      {
	screen=0.0;
	double twoPiW=2.0*std::numbers::pi*double(wPixel*wPixel)/wScale;
	for (int iy=-inner/2;iy<inner/2;iy++)
	  {
	    double m=sampling(1)*double(iy);
	    double msq=m*m;
	    for (int ix=-inner/2;ix<inner/2;ix++)
	      {
		double l=sampling(0)*double(ix);
		double rsq=l*l+msq;
		if(rsq<1.0) 
		  {
		    double phase=twoPiW*(sqrt(1.0-rsq)-1.0);
		    screen(ix+convSize/2,iy+convSize/2)=Complex(cos(phase),sin(phase));
		  }
	      }
	  }
      }
    else 
      screen=1.0;
  }
};
