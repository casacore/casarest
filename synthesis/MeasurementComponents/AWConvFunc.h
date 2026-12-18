// -*- C++ -*-
//# AWConvFunc.h: Definition of the AWConvFunc class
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
//
#ifndef SYNTHESIS_AWCONVFUNC_H
#define SYNTHESIS_AWCONVFUNC_H

#include <synthesis/MeasurementComponents/ConvolutionFunction.h>
#include <memory>
#include <synthesis/MeasurementComponents/CFStore.h>
#include <synthesis/MeasurementComponents/ATerm.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogSink.h>
#include <casacore/casa/Logging/LogOrigin.h>
#include <casacore/casa/Arrays/ArrayFwd.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN
  template<class T> class ImageInterface;
  class VisBuffer;
  //
  //-------------------------------------------------------------------------------------------
  //
  class AWConvFunc : public ConvolutionFunction
  {
  public:
    AWConvFunc(const std::shared_ptr<ATerm> ATerm):
      ConvolutionFunction(),ATerm_p(ATerm)
    {};
    ~AWConvFunc() {};
    AWConvFunc& operator=(const AWConvFunc& other);
    virtual void makeConvFunction(const ImageInterface<Complex>& image,
				  const VisBuffer& vb,
				  const int wConvSize,
				  const float pa,
				  CFStore& cfs,
				  CFStore& cfwts);
    virtual bool makeAverageResponse(const VisBuffer& vb,
				     const ImageInterface<Complex>& image,
				     ImageInterface<float>& theavgPB,
				     bool reset=true);
    virtual bool makeAverageResponse(const VisBuffer& vb,
				     const ImageInterface<Complex>& image,
				     ImageInterface<Complex>& theavgPB,
				     bool reset=true);
    virtual int getVisParams(const VisBuffer& vb,const CoordinateSystem& skyCoord=CoordinateSystem())
    {return ATerm_p->getVisParams(vb,skyCoord);};
    virtual void setPolMap(const Vector<int>& polMap) {ATerm_p->setPolMap(polMap);};
    //    virtual void setFeedStokes(const Vector<Int>& feedStokes) {ATerm_p->setFeedStokes(feedStokes);};
    virtual bool findSupport(Array<Complex>& func, float& threshold,int& origin, int& R);
    virtual void prepareConvFunction(const VisBuffer& vb, CFStore& cfs);

  protected:
    void normalizeAvgPB(ImageInterface<Complex>& inImage,
			ImageInterface<float>& outImage);
    bool makeAverageResponse_org(const VisBuffer& vb,
				 const ImageInterface<Complex>& image,
				 ImageInterface<float>& theavgPB,
				 bool reset=true);
    void makePBSq(ImageInterface<Complex>& inImage);
  private:
    std::shared_ptr<ATerm> ATerm_p;
  };
  //
  //-------------------------------------------------------------------------------------------
  //
};
#endif
