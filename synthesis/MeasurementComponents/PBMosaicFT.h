//# nPBWProjectFT.h: Definition for nPBWProjectFT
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

#ifndef SYNTHESIS_PBMOSAICFT_H
#define SYNTHESIS_PBMOSAICFT_H

// #include <synthesis/MeasurementComponents/FTMachine.h>
// #include <casacore/casa/Arrays/Matrix.h>
// #include <casacore/scimath/Mathematics/FFTServer.h>
// #include <msvis/MSVis/VisBuffer.h>
// #include <casacore/images/Images/ImageInterface.h>
// #include <casacore/images/Images/ImageInterface.h>
// #include <casacore/casa/Containers/Block.h>
// #include <casacore/casa/Arrays/Array.h>
// #include <casacore/casa/Arrays/Vector.h>
// #include <casacore/casa/Arrays/Matrix.h>
// #include <casacore/scimath/Mathematics/ConvolveGridder.h>
#include <synthesis/MeasurementComponents/nPBWProjectFT.h>
#include <string>

namespace casacore { //# NAMESPACE CASACORE - BEGIN
  
  class EPJones;
  //  class nPBWProjectFT;
  class PBMosaicFT : public nPBWProjectFT {

  public:
    // Constructor: cachesize is the size of the cache in words
    // (e.g. a few million is a good number), tilesize is the
    // size of the tile used in gridding (cannot be less than
    // 12, 16 works in most cases). 
    // <group>
    PBMosaicFT(MeasurementSet& ms, 
	       int nFacets, long cachesize, std::string& cfCacheDirName,
	       bool applyPointingOffset=true,
	       bool doPBCorr=true,
	       int tilesize=16,
	       float paSteps=5.0, float pbLimit=5e-2,
	       bool usezero=false);
    // </group>
    
    // Construct from a Record containing the PBMosaicFT state
    PBMosaicFT(const RecordInterface& stateRec);
    
    // Copy constructor
    //    PBMosaicFT(const PBMosaicFT &other);
    
    // Assignment operator
    PBMosaicFT &operator=(const PBMosaicFT &othher);
    
    ~PBMosaicFT() {};

    bool makeAveragePB0(const VisBuffer& vb,
			const ImageInterface<Complex>& image,
			int& polInUse,
			TempImage<float>& avgPB);
    int findPointingOffsets(const VisBuffer& vb,
			    Array<float> &l_off,
			    Array<float> &m_off,
			    bool Evaluate);
    void normalizeAvgPB();
    void normalizePB(ImageInterface<float> &pb,const float& nSamp=1);
    virtual ImageInterface<Complex>& getImage(Matrix<float>&, bool normalize=true);
    inline virtual float pbFunc(float& a) {return (a);};
    void setObservatoryLocation(const MPosition& mLocation) {mLocation_p=mLocation;};
    virtual void finalizeToSky();
    virtual void initializeToSky(ImageInterface<Complex>& image,  Matrix<float>& weight,
				 const VisBuffer& vb);
    virtual std::string name() {return "PBMosaicFT";};
    virtual bool verifyShapes(IPosition , IPosition )
    {return true;};

  private:
    Complex nApertures;
    Vector<int> fieldIds_p;
    TempImage<Complex> griddedWeights;
    float pbNorm;
    virtual void runFortranGet(Matrix<double>& uvw,Vector<double>& dphase,
		       Cube<Complex>& visdata,
		       IPosition& s,
		       //Cube<Complex>& gradVisAzData,
		       //Cube<Complex>& gradVisElData,
		       //IPosition& gradS,
		       int& Conj,
		       Cube<int>& flags,Vector<int>& rowFlags,
		       int& rownr,Vector<double>& actualOffset,
		       Array<Complex>* dataPtr,
		       int& aNx, int& aNy, int& npol, int& nchan,
		       VisBuffer& vb,int& Nant_p, int& scanNo,
		       double& sigma,
		       Array<float>& raoffsets,
		       Array<float>& decoffsets,
		       double area,
		       int& doGrad,int paIndex);
    virtual void runFortranPut(Matrix<double>& uvw,Vector<double>& dphase,
		       const Complex& visdata_p,
		       IPosition& s,
		       //Cube<Complex>& gradVisAzData,
		       //Cube<Complex>& gradVisElData,
		       //IPosition& gradS,
		       int& Conj,
		       Cube<int>& flags,Vector<int>& rowFlags,
		       const Matrix<float>& weight,
		       int& rownr,Vector<double>& actualOffset,
		       Array<Complex>& dataPtr,
		       int& aNx, int& aNy, int& npol, int& nchan,
		       const VisBuffer& vb,int& Nant_p, int& scanNo,
		       double& sigma,
		       Array<float>& raoffsets,
		       Array<float>& decoffsets,
		       Matrix<double>& sumWeight,
		       double& area,
		       int& doGrad,
		       int& doPSF,int paIndex);
    virtual void runFortranGetGrad(Matrix<double>& uvw,Vector<double>& dphase,
			 Cube<Complex>& visdata,
			 IPosition& s,
			 Cube<Complex>& gradVisAzData,
			 Cube<Complex>& gradVisElData,
			 //			 IPosition& gradS,
			 int& Conj,
			 Cube<int>& flags,Vector<int>& rowFlags,
			 int& rownr,Vector<double>& actualOffset,
			 Array<Complex>* dataPtr,
			 int& aNx, int& aNy, int& npol, int& nchan,
			 VisBuffer& vb,int& Nant_p, int& scanNo,
			 double& sigma,
			 Array<float>& l_off,
			 Array<float>& m_off,
			 double area,
			 int& doGrad,
			 int paIndex);

  };

} //# NAMESPACE CASACORE - END

#endif
