//# IlluminationConvFunc.h: Definition for IlluminationConvFunc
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

#ifndef SYNTHESIS_ILLUMINATIONCONVFUNC_H
#define SYNTHESIS_ILLUMINATIONCONVFUNC_H

#include <casacore/casa/Exceptions.h>
#include <synthesis/MeasurementComponents/TabulatedConvFunc.h>
#include <synthesis/MeasurementComponents/ExpCache.h>
#include <synthesis/MeasurementComponents/CExp.new3.h>

namespace casacore{

  class IlluminationConvFunc: public TabulatedConvFunc
  {
  public:
    IlluminationConvFunc(): TabulatedConvFunc() 
    {expTableReady=cexpTableReady=sigmaReady=false;pa_p=1000.0;};
    IlluminationConvFunc(int n): TabulatedConvFunc(n)
    {expTableReady=cexpTableReady=sigmaReady=false;pa_p=1000.0;};
    ~IlluminationConvFunc() {};

    IlluminationConvFunc& operator=(const IlluminationConvFunc& other)
    {
      return *this;
    }
    IlluminationConvFunc& operator=(const ConvolutionFunction& other)
    {
      return *this;
    }
    void initExpTable(int n, CF_TYPE step)  {ExpTable.build(n,step);expTableReady=true;};
    void initCExpTable(int n)               {CExpTable.build(n);cexpTableReady=true;};
    void setSigma(double s)                 {sigma = s;sigmaReady=true;}

    bool isReady() {return (expTableReady & cexpTableReady & sigmaReady);}

    CF_TYPE area(Vector<int>& convSupport, Vector<double>& uvScale);
    Vector<int> supportSize(Vector<double>& uvScale);

    CF_TYPE getValue(Vector<CF_TYPE>& coord, Vector<CF_TYPE>& offset) 
    {
      throw(AipsError("This version of IlluminationConvFunc::getValue() is not useful."));
      return 0;
    };
    virtual CF_TYPE getValue(double *coord,
			     double *raoff1,  double *raoff2,
			     double *decoff1, double *decoff2,
			     double *area,
			     int *doGrad,
			     Complex& weight,
			     Complex& dweight1,
			     Complex& dweight2,
			     double& currentCFPA
			     //		  ,Double lsigma
			     );
    int getVisParams(const casacore::VisBuffer&, const CoordinateSystem& skyCoord=CoordinateSystem()) {return 0;};
    void makeConvFunction(const casacore::ImageInterface<std::complex<float> >&, 
			  const casacore::VisBuffer&, int, float,
			  casacore::CFStore&, casacore::CFStore&) {};
    void setPolMap(const casacore::Vector<int>&polMap) {(void)polMap;};
    void setFeedStokes(const casacore::Vector<int>&feedStokes) {(void)feedStokes;};
    void setParams(const casacore::Vector<int>& polMap, const casacore::Vector<int>& feedStokes)
    {(void)polMap;(void)feedStokes;};

    bool findSupport(Array<Complex>& func, float& threshold,int& origin, int& R)
    {throw(AipsError("IlluminationConvFunc::findSupport() not implemented"));};
    virtual bool makeAverageResponse(const VisBuffer& vb,
				     const ImageInterface<Complex>& image,
				     ImageInterface<float>& theavgPB,
				     bool reset=true)
      {throw(AipsError("IlluminationConvFunc::makeAverageRes() called"));};

    virtual bool makeAverageResponse(const VisBuffer& vb,
				     const ImageInterface<Complex>& image,
				     ImageInterface<Complex>& theavgPB,
				     bool reset=true)
      {throw(AipsError("IlluminationConvFunc::makeAverageRes() called"));};

		  
  private:
    ExpCache<CF_TYPE> ExpTable;
    CExp3<CF_TYPE> CExpTable;
    double sigma, pa_p;
    bool expTableReady,cexpTableReady,sigmaReady;
  };

};
#endif
