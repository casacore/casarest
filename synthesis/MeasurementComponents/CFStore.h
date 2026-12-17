// -*- C++ -*-
//# CFStore.h: Definition of the CFStore class
//# Copyright (C) 1997,1998,1999,2000,2001,2002,2003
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
//# Correspondence concerning AIPS++ should be addressed as follows:
//#        Internet email: aips2-request@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//# $Id$
#ifndef SYNTHESIS_CFSTORE_H
#define SYNTHESIS_CFSTORE_H
#include <synthesis/MeasurementComponents/CFDefs.h>
#include <synthesis/MeasurementComponents/SynthesisError.h>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogSink.h>
#include <casacore/casa/Logging/LogOrigin.h>
#include <memory>
#include <casacore/images/Images/ImageInterface.h>
#include <msvis/MSVis/VisBuffer.h>
namespace casacore { //# NAMESPACE CASACORE - BEGIN
  using namespace CFDefs;
  class CFStore
  {
  public:
    CFStore():data(), rdata(), coordSys(), sampling(), 
	      xSupport(), ySupport(), 
	      maxXSupport(-1), maxYSupport(-1),
	      pa(), mosPointingPos(0) {};

    CFStore(CFType *dataPtr, CoordinateSystem& cs, Vector<Float>& samp,
	    Vector<Int>& xsup, Vector<Int>& ysup, Int maxXSup, Int maxYSup,
	    Quantity PA, Int mosPointing):
      data(),rdata(), coordSys(cs), sampling(samp),
      xSupport(xsup), ySupport(ysup), maxXSupport(maxXSup),
      maxYSupport(maxYSup), pa(PA), mosPointingPos(mosPointing)
    {data = std::make_shared<CFType>(*dataPtr);};

    ~CFStore() {};

    CFStore& operator=(const CFStore& other);
    void show(const char *Mesg=NULL,ostream &os=cerr);
    Bool null() {return data == nullptr;};
    void set(const CFStore& other)
    {
      coordSys = other.coordSys; sampling.assign(other.sampling); 
      xSupport.assign(other.xSupport); ySupport.assign(other.ySupport);
      maxXSupport=other.maxXSupport;  maxYSupport=other.maxYSupport; pa=other.pa;
      mosPointingPos = other.mosPointingPos;
    }
    void set(CFType *dataPtr, CoordinateSystem& cs, Vector<Float>& samp,
	     Vector<Int>& xsup, Vector<Int>& ysup, Int maxXSup, Int maxYSup,
	     Quantity PA, const Int mosPointing=0)
    {
      data.reset(dataPtr); coordSys=cs; sampling.assign(samp);
      xSupport.assign(xsup); ySupport.assign(ysup);
      maxXSupport=maxXSup;maxYSupport=maxYSup;
      pa=PA;
      mosPointingPos = mosPointing;
    }

    void resize(Int nw, Bool retainValues=False);
    void resize(IPosition imShape, Bool retainValues=False);


    std::shared_ptr<CFType> data;
    std::shared_ptr<CFTypeReal> rdata;
    CoordinateSystem coordSys;
    Vector<Float> sampling;
    Vector<Int> xSupport,ySupport;
    Int maxXSupport, maxYSupport;
    Quantity pa;
    Int mosPointingPos;
  };
} //# NAMESPACE CASACORE - END
#endif
