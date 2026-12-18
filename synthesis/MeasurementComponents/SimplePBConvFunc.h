//# SimplePBConvFunc.h: Definition for PixelatedConvFunc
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
#ifndef SYNTHESIS_SIMPLEPBCONVFUNC_H
#define SYNTHESIS_SIMPLEPBCONVFUNC_H

#include <casacore/casa/Arrays/Vector.h>
#include <string>
#include <synthesis/MeasurementComponents/PixelatedConvFunc.h>
#include <synthesis/MeasurementComponents/PBMathInterface.h>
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
  // "Simple" for cases that does not need parallactic angle and or frequency 
  // dependence ...hence one convolution function per pointing
  // "PB" for primary beam based convolution function
  // </etymology>
  //
  // <synopsis> 
  // FTMachines like WProjection and MosaicFT need convolution functions to 
  // deal with directional dependent issues...
  // this class and related ones provide and cache  such functions for re-use 
  //</synopsis>
  //Forward declarations
  template<class T> class ImageInterface;
  class VisBuffer;
  class SkyJones;
  class CoordinateSystem;
  class DirectionCoordinate;

  class SimplePBConvFunc : public PixelatedConvFunc<Complex>
    {
    public:
      SimplePBConvFunc();
      SimplePBConvFunc(const PBMathInterface::PBClass typeToUse);
      virtual ~SimplePBConvFunc();
      // Inputs are the image, visbuffer, convSampling and skyjones
      // findconv return a cached convvolution function appropriate for this 
      // visbuffer and skyjones ...this one should be superseded 
      // by the one below and call setSkyJones when necessary
      virtual void findConvFunction(const ImageInterface<Complex>& , 
			    const VisBuffer& ,const int& ,
			    SkyJones& ,
			    Matrix<Complex>& , 
			    Matrix<Complex>& , int& ,
				    int& ){};
      
      ////Returns the convfunctions in the Cubes...the Matrix rowChanMap maps 
      // the vb.row and channel 
      //to the plane of the convfunc appropriate 
      virtual void findConvFunction(const ImageInterface<Complex>& iimage, 
				    const VisBuffer& vb,
				    const int& convSampling,
				    Cube<Complex>& convFunc, 
				    Cube<Complex>& weightConvFunc, 
				    Vector<int>& convsize,
				    Vector<int>& convSupport,
				    Vector<int>& rowChanMap);
      virtual ImageInterface<float>&  getFluxScaleImage();
      // slice fluxscale image by npol 
      virtual void sliceFluxScale(int npol);
      //This is a function to just store the final weight image
      //as FT machines will share this object ...they can get share this too
      virtual void setWeightImage(std::shared_ptr<TempImage<float> >& wgtimage);

      virtual void setSkyJones(SkyJones* sj);

      bool findSupport(Array<Complex>& func, float& threshold,int& origin, int& R)
      {throw(AipsError("SimplePBConvFunc::findSupport() not implemented"));};
      virtual bool makeAverageResponse(const VisBuffer& vb,
				       const ImageInterface<Complex>& image,
				       //				       TempImage<Float>& theavgPB,
				       ImageInterface<float>& theavgPB,
				       bool reset=true)
      {throw(AipsError("SimplePBConvFunc::makeAverageRes() called"));};


    protected:
      SkyJones* sj_p;
      TempImage<float> fluxScale_p;
      int nx_p;
      int ny_p;
      int nchan_p;
      int npol_p;
      CoordinateSystem csys_p;
      DirectionCoordinate dc_p;
      MDirection::Convert pointToPix_p;
      MeasFrame pointFrame_p;
      MEpoch::Types timeMType_p;
      Unit timeUnit_p;
      int directionIndex_p;
      MDirection direction1_p;
      MDirection direction2_p;
      Vector<double> thePix_p;
      bool filledFluxScale_p;
      bool doneMainConv_p;
      virtual void storeImageParams(const ImageInterface<Complex>& iimage, const VisBuffer& vb);
      //return the direction pixel corresponding to a direction
      virtual void toPix(const VisBuffer& vb);
      std::shared_ptr<TempImage<float> > convWeightImage_p;
    private:
      bool checkPBOfField(const VisBuffer& vb);
      void addPBToFlux(const VisBuffer& vb);
      std::map<std::string, int> convFunctionMap_p;
      int actualConvIndex_p;
      PBMathInterface::PBClass pbClass_p;

      Matrix<Complex> convFunc_p;
      Matrix<Complex> weightConvFunc_p;
      Matrix<Complex> convSave_p;
      Matrix<Complex> weightSave_p;
      int convSize_p;
      int convSupport_p;
      //These are cubes for multiple PA
      //May need a per antenna one if each antenna has its own.
      Block <std::shared_ptr<Cube<Complex> > > convFunctions_p;
      Block <std::shared_ptr<Cube<Complex> > > convWeights_p;
      Block<std::shared_ptr<Vector<int> > > convSizes_p;
      Block <std::shared_ptr<Vector<int> > > convSupportBlock_p;

      
    };
};// end of namespace
#endif
