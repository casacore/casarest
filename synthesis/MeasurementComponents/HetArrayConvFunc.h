//# HetArrayConvFunc.h: Definition for HetArrayConvFunc
//# Copyright (C) 2008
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
#ifndef SYNTHESIS_HETARRAYCONVFUNC_H
#define SYNTHESIS_HETARRAYCONVFUNC_H

#include <cstdint>
#include <synthesis/MeasurementComponents/SimplePBConvFunc.h>
#include <memory>
#include <casacore/casa/Arrays/ArrayFwd.h>

namespace casacore{

  // <summary>  A class to support FTMachines get their convolution Function </summary>
  
  // <use visibility=export>
  // <prerequisite>
  //   <li> <linkto class=VisBuffer>VisBuffer</linkto> module
  // </prerequisite>
  // <etymology>
  // "HetArray" for Heterogeneous Array => different dish sizes
  // "ConvFunc" for Convolution Functions 
  //  appropriate convfunctions for each pair of antenna generated and cached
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
  class MosaicFT;
  class HetArrayConvFunc : public SimplePBConvFunc

  {
  public:
    HetArrayConvFunc();
    HetArrayConvFunc(const PBMathInterface::PBClass 
		     typeToUse);
    virtual ~HetArrayConvFunc();

    //Returns the convfunctions in the Cubes...the rowMap maps the vb.row 
    //to the  plane of the convfunc appropriate 

    virtual void findConvFunction(const ImageInterface<Complex>& iimage, 
				  const VisBuffer& vb,
				  const int& convSampling,
				  Cube<Complex>& convFunc, 
				  Cube<Complex>& weightConvFunc, 
				  Vector<int>& convsize,
				  Vector<int>& convSupport,
				  Vector<int>& rowMap);

    virtual ImageInterface<float>&  getFluxScaleImage();
    // slice flux scale images 
    virtual void sliceFluxScale(const int npol);
    
    //----------------------------------------------

    private:
      
      int factorial(int n);
      // the return value are -1 or False for not in cache yet but pointing direction 
      //seems to be inside image
      // 1 if value is cached
      // 2 pointing is off image ...thus valid but not useful
      int checkPBOfField(const VisBuffer& vb, Vector<int>& rowMap);
      void findAntennaSizes(const VisBuffer& vb);
      void supportAndNormalize(int plane, int convSampling);
      void init(const PBMathInterface::PBClass typeToUse);
      void makerowmap(const VisBuffer& vb, Vector<int>& rowMap);
      PBMathInterface::PBClass pbClass_p;
      //SimpleOrderedMap <String, Int> convFunctionMap_p;
      Vector<std::int64_t> convFunctionMap_p;
      std::int64_t nDefined_p;
      std::map <double, int> antDiam2IndexMap_p;
      Vector<int> antIndexToDiamIndex_p;
      Block<std::shared_ptr<PBMathInterface> > antMath_p;
      int msId_p;
      int actualConvIndex_p;
      Cube<Complex> convFunc_p;
      Cube<Complex> weightConvFunc_p;
      Cube<Complex> convSave_p;
      Cube<Complex> weightSave_p;
      int convSize_p;
      Vector<int> convSupport_p;
      Block <std::shared_ptr<Cube<Complex> > > convFunctions_p;
      Block <std::shared_ptr<Cube<Complex> > > convWeights_p;
      Block<std::shared_ptr<Vector<int> > > convSizes_p;
      Block <std::shared_ptr<Vector<int> > > convSupportBlock_p;

    };
}; // end of namespace casacore

#endif
