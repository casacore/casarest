//# AWProjectWBFT.h: Definition for AWProjectWBFT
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

#ifndef SYNTHESIS_AWPROJECTWBFT_H
#define SYNTHESIS_AWPROJECTWBFT_H
#define DELTAPA 1.0
#define MAGICPAVALUE -999.0

#include <synthesis/MeasurementComponents/AWProjectFT.h>
#include <casacore/casa/BasicSL/String.h>
#include <string>
#include <memory>

namespace casacore { //# NAMESPACE CASACORE - BEGIN
  
  class EPJones;

  class AWProjectWBFT : public AWProjectFT {

  public:
    //
    // Constructor: cachesize is the size of the cache in words
    // (e.g. a few million is a good number), tilesize is the size of
    // the tile used in gridding (cannot be less than 12, 16 works in
    // most cases).  
    // <group>
    //
    AWProjectWBFT(int nFacets, long cachesize,
		  std::shared_ptr<CFCache>& cfcache,
		  std::shared_ptr<ConvolutionFunction>& cf,
		  std::shared_ptr<VisibilityResamplerBase>& visResampler,
		  bool applyPointingOffset=true,
		  bool doPBCorr=true,
		  int tilesize=16,
		  float paSteps=5.0,
		  float pbLimit=5e-2,
		  bool usezero=false);
    // </group>
    
    // Construct from a Record containing the AWProjectWBFT state
    AWProjectWBFT(const RecordInterface& stateRec);
    
    // Copy constructor
    AWProjectWBFT(const AWProjectWBFT &other):AWProjectFT() {operator=(other);};

    // Assignment operator
    AWProjectWBFT &operator=(const AWProjectWBFT &other);
    
    ~AWProjectWBFT() {};

    virtual std::string name() {return "AWProjectWBFT";};


    int findPointingOffsets(const VisBuffer& vb, Array<float> &l_off, Array<float> &m_off,
			    bool Evaluate);
    void normalizeAvgPB();
    void normalizeAvgPB(ImageInterface<Complex>& inImage, ImageInterface<float>& outImage)
    {throw(AipsError("AWPWBFT::normalizeAvgPB(Complex,Float)"));}

    //
    // This method is called from AWProjectF to make the compute the
    // sensitivity image by accumulating in the image domain
    // (i.e. directly accumulate the Primay Beam functions).  This is
    // called from findConvFunction() so that sensitivity pattern is
    // also pre-computed along with the convolution functions.  This
    // in-turn calls the ATerm::makeAverageResponse().
    //
    // For AWProjectWBFT class of FTMachines, this just issues a log
    // message indicating that this is only setting up things for
    // accumulation of weight images in the first gridding cycle.  The
    // actual sensitivity patterns are computed by overloaded function
    // below.
    //
    virtual void makeSensitivityImage(const VisBuffer& vb, 
				      const ImageInterface<Complex>& imageTemplate,
				      ImageInterface<float>& sensitivityImage);
    //
    // In AWProjectWBFT and its derivatives, sensitivity image is
    // computed by accumulating weight functions (images) during the
    // first gridding cycle.  AWProjectFT::makeSensitivityImage() is
    // overloaded in AWProjectWBFT and only issues a log message.
    //
    // The following method is used to Fourier transform normalize the
    // accumulated weight images.  doFFTNorm when True, the FFT
    // normalization (by pixel volume) is also done.
    //
    virtual void makeSensitivityImage(Lattice<Complex>& wtImage,
				      ImageInterface<float>& sensitivityImage,
				      const Matrix<float>& sumWt=Matrix<float>(),
				      const bool& doFFTNorm=true);
    virtual void makeSensitivitySqImage(Lattice<Complex>& wtImage,
					ImageInterface<Complex>& sensitivitySqImage,
					const Matrix<float>& sumWt=Matrix<float>(),
					const bool& doFFTNorm=true);

    //
    // Method used to make normalized image from gridded visibilites.
    // This calls makeSensitivityImage() to make the sensitivity image
    // and AWProjectFT::getImage() to make the image from gridded
    // visibilites.  AWProjectFT::getImage() internally calls
    // normalizeImage() which uses the sensitivty image computed by
    // makeSensitivtyImage().
    //
    virtual ImageInterface<Complex>& getImage(Matrix<float>&, bool normalize=true);
    //
    // Method used to convert the pixel value of the PB image, passed
    // as pbPixValue, to a value used for PB-normalization.
    // Typically, this will depend on the units of the "PB image"
    // constured by the makeSensitivtyImage() methods. pbLimit is the
    // fractional pb-gain below which imaging is not required (this
    // value is typically the user-defined parameter in the private
    // member variable pbLimit_p).
    //
    inline virtual float pbFunc(const float& pbPixValue, const float& pbLimit)
    {float tt=sqrt(pbPixValue);return  (abs(tt) >= pbLimit)?tt:1.0;};

    virtual void finalizeToSky();
    virtual void initializeToSky(ImageInterface<Complex>& image,  Matrix<float>& weight,
				 const VisBuffer& vb);

    void setObservatoryLocation(const MPosition& mLocation) {mLocation_p=mLocation;};

    virtual bool verifyShapes(IPosition shape0, IPosition shape1)
    {(void)shape0; (void)shape1;return false;};

    //
    // Returns True if accumulation during gridding to compute the
    // average PB must be done.
    //
    virtual bool computeAvgPB(const double& actualPA, const double& lastPAUsedForWtImg)
    {return (avgPBReady_p==false);};

    // virtual void setMiscInfo(const Int qualifier)
    // {sensitivityPatternQualifier_p=qualifier;}
    //    {qualifier_p = qualifier;taylorQualifier_p = "_MFS_"+casacore::ValueToString(qualifier_p)+"_";};

    //  virtual void ComputeResiduals(VisBuffer&vb, Bool useCorrected) {};
  protected:
    void ftWeightImage(Lattice<Complex>& wtImage, 
		       const Matrix<float>& sumWt,
		       const bool& doFFTNorm);

    virtual void resampleDataToGrid(Array<Complex>& griddedData,VBStore& vbs, 
				    const VisBuffer& vb, bool& dopsf);
    //    virtual void resampleGridToData(VBStore& vbs, const VisBuffer& vb);

    bool avgPBReady_p,resetPBs_p, wtImageFTDone_p;

  private:
    Vector<int> fieldIds_p;
    TempImage<Complex> griddedWeights;
    float pbNorm;
    //
    // These ugly methods (ugly due to their flirtation with FORTRAN) should go!
    //
    virtual void runFortranGet(Matrix<double>& uvw,Vector<double>& dphase,
			       Cube<Complex>& visdata,
			       IPosition& s,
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
