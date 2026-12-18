//# ALMAIlluminationConvFunc.h: Definition for ALMAIlluminationConvFunc
//# Copyright (C) 1996,1997,1998,1999,2000,2002
//# Associated Universities, Inc. Washington DC, USA.
//# Copyright by ESO (in the framework of the ALMA collaboration)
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

#ifndef SYNTHESIS_ALMACALCILLUMINATIONCONVFUNC_H
#define SYNTHESIS_ALMACALCILLUMINATIONCONVFUNC_H

#include <synthesis/MeasurementComponents/IlluminationConvFunc.h>
#include <string>
#include <synthesis/MeasurementComponents/BeamCalcConstants.h>
#include <synthesis/MeasurementComponents/BeamCalc.h>
#include <synthesis/MeasurementComponents/ALMABeamCalc.h>
#include <synthesis/MeasurementComponents/BeamCalcAntenna.h>
#include <synthesis/MeasurementComponents/CExp.new3.h>
#include <synthesis/MeasurementComponents/ExpCache.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/casa/Exceptions.h>
#include <msvis/MSVis/VisBuffer.h>
#include <casacore/casa/sstream.h>
#include <synthesis/MeasurementComponents/Utils.h>
namespace casacore{

  class ALMACalcIlluminationConvFunc: public IlluminationConvFunc
  {
  public:

    ALMACalcIlluminationConvFunc();
    ALMACalcIlluminationConvFunc(int n):IlluminationConvFunc(n)
      {pbRead_p=false;};
    ~ALMACalcIlluminationConvFunc() 
      {delete ap.aperture;};

    void setBandID(int bandID) {ap.band=(ALMABeamCalcBandCode)bandID;}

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
    void applyPB(ImageInterface<float>& pbImage, const VisBuffer& vb, bool doSquint=false);
    void applyPB(ImageInterface<Complex>& pbImage, const VisBuffer& vb, bool doSquint=true);
    void skyMuller(ImageInterface<Complex>& skyJones);

    int getALMABandId(const double& freq);
    virtual void prepareConvFunction(const VisBuffer& vb, CFStore& cfs){};

  private:
    
    void fillPB(ImageInterface<Complex>& inImg, ImageInterface<float>& outImg, bool Square=false);
    void fillPB(ImageInterface<Complex>& inImg, ImageInterface<Complex>& outImg, bool Square=false);

    TempImage<Complex> convFunc_p;
    Vector<double> resolution;
    bool pbRead_p;
    float freq_p,lastPA;
    struct ALMAApertureCalcParams ap;

    bool haveCannedResponses;

  };

};
#endif
