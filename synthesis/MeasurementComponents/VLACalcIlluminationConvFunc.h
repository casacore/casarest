//# VLAIlluminationConvFunc.h: Definition for VLAIlluminationConvFunc
//# Copyright (C) 1996,1997,1998,1999,2000,2002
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

#ifndef SYNTHESIS_VLACALCILLUMINATIONCONVFUNC_H
#define SYNTHESIS_VLACALCILLUMINATIONCONVFUNC_H

#include <synthesis/MeasurementComponents/IlluminationConvFunc.h>
#include <string>
#include <synthesis/MeasurementComponents/BeamCalcConstants.h>
#include <synthesis/MeasurementComponents/BeamCalc.h>
#include <synthesis/MeasurementComponents/BeamCalcAntenna.h>
#include <synthesis/MeasurementComponents/CExp.new3.h>
#include <synthesis/MeasurementComponents/ExpCache.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/casa/Exceptions.h>
#include <msvis/MSVis/VisBuffer.h>
#include <casacore/casa/sstream.h>
#include <synthesis/MeasurementComponents/Utils.h>
namespace casacore{

  int getVLABandID(double& freq,std::string&telescopeName);
  class VLACalcIlluminationConvFunc: public IlluminationConvFunc
  {
  public:

    VLACalcIlluminationConvFunc();
    VLACalcIlluminationConvFunc(int n):IlluminationConvFunc(n)    {pbRead_p=false;};
    ~VLACalcIlluminationConvFunc() {delete ap.aperture;};

    void setBandID(int bandID) {ap.band=(BeamCalcBandCode)bandID;}
    // void storeImg(String &fileName,ImageInterface<Complex>& img);
    // void storeImg(String &fileName,ImageInterface<Float>& img);
    // void store(String &fileName);
    void loadFromImage(std::string &fileName);
    void getIdealConvFunc(Array<Complex>& buf);
    void ftAperture(TempImage<Complex>& uvgrid);
    void ftAperture() {ftAperture(convFunc_p); pbRead_p=true;};
    void storePB(std::string& fileName);

    bool pbReady() {return pbRead_p;}

    CoordinateSystem makeUVCoords(CoordinateSystem& imageCoordSys,
				  IPosition& shape, double refFreq=-1.0);
    void regridAperture(CoordinateSystem& skyCS, 
			IPosition& skyShape, 
			TempImage<Complex>& uvGrid, 
			const VisBuffer& vb,
			bool doSquint=true,int bandID=-1);
    void regridAperture(CoordinateSystem& skyCS,
			IPosition& skyShape,
			TempImage<Complex>& uvGrid,
			const VisBuffer &vb,
			const Vector<float>& paList,
			bool doSquint, int bandID);
    void applyPB(ImageInterface<float>& pbImage, const VisBuffer& vb,
		 const Vector<float>& paList, int bandID, bool doSquint=false);
    void applyPB(ImageInterface<float>& pbImage, const VisBuffer& vb, int bandID=-1,
		 bool doSquint=false);
    void applyPB(ImageInterface<Complex>& pbImage, const VisBuffer& vb, int bandID=-1,
		 bool doSquint=true);
    void applyPBSq(ImageInterface<float>& pbImage, const VisBuffer& vb,
		   const Vector<float>& paList, int bandID, bool doSquint=false);
    void applyPBSq(ImageInterface<float>& pbImage, const VisBuffer& vb, int bandID=-1,
		   bool doSquint=false);
    void applyPBSq(ImageInterface<Complex>& pbImage, const VisBuffer& vb, int bandID=-1,
		   bool doSquint=true);
    void skyMuller(ImageInterface<Complex>& skyJones);
    bool findSupport(Array<Complex>& func, float& threshold,int& origin, int& R)
    {throw(AipsError("VLACalcIlluminationConvFunc::findSupport() not implemented"));};
    virtual bool makeAverageResponse(const VisBuffer& vb,
				     const ImageInterface<Complex>& image,
				     //				     TempImage<Float>& theavgPB,
				     ImageInterface<float>& theavgPB,
				     bool reset=true)
    {throw(AipsError("VLACalc::makeAverageRes() called"));};


  private:
    
    void fillPB(ImageInterface<Complex>& inImg, ImageInterface<float>& outImg, bool Square=false);
    void fillPB(ImageInterface<Complex>& inImg, ImageInterface<Complex>& outImg, bool Square=false);

    TempImage<Complex> convFunc_p;
    //    TempImage<Float> reAperture_p, imAperture_p;
    Vector<double> resolution;
    bool pbRead_p;
    float freq_p,lastPA;
    struct ApertureCalcParams ap;
  };

};
#endif
