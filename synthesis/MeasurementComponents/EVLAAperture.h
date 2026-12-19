// -*- C++ -*-
//# EVLAAperture.h: Definition of the EVLAAperture class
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
#ifndef SYNTHESIS_EVLAAPERTURE_H
#define SYNTHESIS_EVLAAPERTURE_H

#include <casacore/images/Images/ImageInterface.h>
#include <string>
//#include <synthesis/MeasurementComponents/ATerm.h>
#include <synthesis/MeasurementComponents/AzElAperture.h>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/casa/Arrays/ArrayFwd.h>
//
//---------------------------------------------------------------------
//---------------------------------------------------------------------
// TEMPS The following #defines should REALLLLAY GO!
//---------------------------------------------------------------------
//---------------------------------------------------------------------
//
#define CONVSIZE (1024*2)
#define CONVWTSIZEFACTOR sqrt(2.0)
#define OVERSAMPLING 10
#define THRESHOLD 1E-3

namespace casacore { //# NAMESPACE CASACORE - BEGIN
  template<class T> class ImageInterface;
  class VisBuffer;
  //  class EVLAAperture : public ATerm
  class EVLAAperture : public AzElAperture
  {
  public:
    //    EVLAAperture(): ATerm(), polMap_p(), feedStokes_p() {};
    EVLAAperture(): AzElAperture(), polMap_p(), feedStokes_p() {};
    ~EVLAAperture() {};
    EVLAAperture& operator=(const EVLAAperture& other);
    //
    // Overload these functions.  They are pure virtual in the base class (ATerm).
    //
    virtual std::string name() {return std::string("EVLA Aperture");};

    virtual void applySky(ImageInterface<float>& outputImages,
			  const VisBuffer& vb, 
			  const bool doSquint=true,
			  const int& cfKey=0);
    virtual void applySky(ImageInterface<Complex>& outputImages,
			  const VisBuffer& vb, 
			  const bool doSquint=true,
			  const int& cfKey=0);

    virtual Vector<int> vbRow2CFKeyMap(const VisBuffer& vb, int& nUnique)
    {Vector<int> tmp; tmp.resize(vb.nRow()); tmp=0; nUnique=1; return tmp;}

    virtual void getPolMap(Vector<int>& polMap) {polMap.resize(0);polMap=polMap_p;};
    virtual int getConvSize() {return CONVSIZE;};
    virtual int getOversampling() {return OVERSAMPLING;}
    virtual float getConvWeightSizeFactor() {return CONVWTSIZEFACTOR;};
    virtual float getSupportThreshold() {return THRESHOLD;};

  protected:
    int getVisParams(const VisBuffer& vb,const CoordinateSystem& skyCoord=CoordinateSystem());
    bool findSupport(Array<Complex>& func, float& threshold,int& origin, int& R);
    int getVLABandID(double& freq,std::string&telescopeName, const CoordinateSystem& skyCoord=CoordinateSystem());
    int makePBPolnCoords(const VisBuffer&vb,
			 const int& convSize,
			 const int& convSampling,
			 const CoordinateSystem& skyCoord,
			 const int& skyNx, const int& skyNy,
			 CoordinateSystem& feedCoord);

  private:
    float Diameter_p, Nant_p, HPBW, sigma;
    Vector<int> polMap_p;
    Vector<int> feedStokes_p;
  };
};
#endif
