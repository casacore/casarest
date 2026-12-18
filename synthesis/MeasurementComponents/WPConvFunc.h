//# WPConvFunc.h: Definition for PixelatedConvFunc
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

#ifndef SYNTHESIS_WPCONVFUNC_H
#define SYNTHESIS_WPCONVFUNC_H


#include <casacore/casa/Arrays/Vector.h>
#include <string>
#include <synthesis/MeasurementComponents/PixelatedConvFunc.h>
#include <casacore/casa/Containers/Block.h>
#include <memory>
#include <casacore/casa/Arrays/ArrayFwd.h>

namespace casacore{

  // <summary>  A class to support FTMachines get their convolution Function </summary>
  
  // <use visibility=export>
  // <prerequisite>
  //   <li> <linkto class=VisBuffer>VisBuffer</linkto> module
// </prerequisite>
  // <etymology>
  // WP for W-Projection 
  // ConvFunc => returns the convolution functions
  // </etymology>
  //
  // <synopsis> 
  // FTMachines like WProjection and MosaicFT need convolution functions to 
  // deal with directional dependent issues...
  // this class and related ones provide and cache  such functions for re-use 
  //</synopsis>
  template<class T> class ImageInterface;
  class VisBuffer;

  class WPConvFunc : public PixelatedConvFunc<Complex>
    {
    public:
      WPConvFunc();
      ~WPConvFunc();

      // Inputs are the image, visbuffer,  wConvsize
      // findconv return a cached convolution function appropriate for this 
      // visbuffer and number of w conv plane
      void findConvFunction(const ImageInterface<Complex>& iimage, 
			    const VisBuffer& vb,
			    const int& wConvSize,
			    const Vector<double>& uvScale,
			    const Vector<double>& uvOffset,
			    const float& padding,
			    int& convSampling,
			    Cube<Complex>& convFunc, 
			    int& convsize,
			    Vector<int>& convSupport,
			    double& wScale);

    bool findSupport(Array<Complex>& func, float& threshold,int& origin, int& R)
    {throw(AipsError("IlluminationConvFunc::findSupport() not implemented"));};
    virtual bool makeAverageResponse(const VisBuffer& vb,
				     const ImageInterface<Complex>& image,
				     //				     TempImage<Float>& theavgPB,
				     ImageInterface<float>& theavgPB,
				     bool reset=true)
    {throw(AipsError("WPConvFunc::makeAverageRes() called"));};

    private:
      bool checkCenterPix(const ImageInterface<Complex>& image);
      Block <std::shared_ptr<Cube<Complex> > > convFunctions_p;
      Block <std::shared_ptr<Vector<int> > > convSupportBlock_p;
      std::map<std::string, int> convFunctionMap_p;
      Vector<int> convSizes_p;

      int actualConvIndex_p;
      int convSize_p;
      Vector<int> convSupport_p;
      Cube<Complex> convFunc_p;
      double wScale_p;
      int convSampling_p;
      int nx_p, ny_p;


    };
};// end of namespace
#endif
