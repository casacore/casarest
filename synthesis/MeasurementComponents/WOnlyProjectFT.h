//# WOnlyProjectFT.h: Definition for WOnlyProjectFT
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

#ifndef SYNTHESIS_WONLYPROJECTFT_H
#define SYNTHESIS_WONLYPROJECTFT_H

#include <synthesis/MeasurementComponents/VLACalcIlluminationConvFunc.h>
#include <string>
#include <memory>
#include <synthesis/MeasurementComponents/VLAIlluminationConvFunc.h>
//#include <synthesis/MeasurementComponents/ConvolutionFunction.h>
#include <synthesis/MeasurementComponents/EVLAConvFunc.h>
#include <synthesis/MeasurementComponents/SolvableVisCal.h>
#include <synthesis/MeasurementComponents/VPSkyJones.h>
#include <synthesis/MeasurementComponents/FTMachine.h>
//#include <synthesis/MeasurementComponents/CFCache.h>
#include <synthesis/MeasurementComponents/Utils.h>

#include <casacore/scimath/Mathematics/FFTServer.h>
#include <msvis/MSVis/VisBuffer.h>

#include <casacore/casa/Containers/Block.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/Matrix.h>

#include <casacore/scimath/Mathematics/ConvolveGridder.h>
#include <casacore/lattices/Lattices/LatticeCache.h>
#include <casacore/lattices/Lattices/ArrayLattice.h>
#include <casacore/ms/MeasurementSets/MSColumns.h>
#include <casacore/measures/Measures/Measure.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/Measures/MPosition.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN
  
  // <summary>  An FTMachine for Gridded Fourier transforms including effects of primary beam and pointing offsets and the w-term</summary>
  
  // <use visibility=export>
  
  // <reviewed reviewer="" date="" tests="" demos="">
  
  // <prerequisite>
  //   <li> <linkto class=FTMachine>FTMachine</linkto> module
  //   <li> <linkto class=SkyEquation>SkyEquation</linkto> module
  //   <li> <linkto class=VisBuffer>VisBuffer</linkto> module
  //   <li> <linto class=EPJones>EPJones</linkto> module
  // </prerequisite>
  //
  // <etymology> 
  // FTMachine is a Machine for Fourier Transforms. Like
  // WProjectFT, WOnlyProjectFT does Grid-based Fourier transforms but
  // also includes the effects of primary beam and antenna pointing
  // offsets. 
  // </etymology>
  //
  // <synopsis> 
  //
  // The <linkto class=SkyEquation>SkyEquation</linkto> needs to be
  // able to perform Fourier transforms on visibility
  // data. WOnlyProjectFT allows efficient handling of direction
  // dependent effects due to the primary beam and antenna pointing
  // offsets using a <linkto class=VisBuffer>VisBuffer</linkto> which
  // encapsulates a chunk of visibility (typically all baselines for
  // one time) together with all the information needed for processing
  // (e.g. UVW coordinates).
  //
  // Using this FTMachine, errors due antenna pointing offsets can be
  // corrected during deconvolution.  One form of antenna pointing
  // error which is known a-priori is the VLA polarization squint
  // (about 6% of the Primary beam width at any frequency).  For
  // Stokes imaging, using this FTMachine, the VLA polarization squint
  // and beam polarization can also be corrected.  Also since the
  // effects of antenna pointing errors is strongest in the range of
  // 1-2GHz band (where the sky is not quite empty while the beams are
  // not too large either), this FTMachine can also be setup to
  // correct for the w-term.
  //
  // Switches are provided in the get() method to compute the
  // derivatives with respect to the parameters of the primary beam
  // (only pointing offsets for now).  This is used in the pointing
  // offset solver.
  //
  // See the documentation of other FTMachines for details about the
  // design of the FTMachines in general.
  //
  // </synopsis> 
  //
  // <example>
  // See the example for <linkto class=SkyModel>SkyModel</linkto>.
  // </example>
  //
  // <motivation>
  //
  // Encapsulate the correction of direction dependent effects via
  // visibility plane convolutions with a potentially different
  // convolution function for each baseline.
  //
  // </motivation>
  //
  // <todo asof="2005/07/21">
  //
  // <ul> Include the antenna based complex gain term as well since
  // that can interfere with the effects of pointing offsets.  
  //
  // <ul> Factor out the actual convolution functions as a separate
  // class making FTMachines for various direction dependent effects
  // generic.
  //
  // </todo>
  
  //  class EPJones;
  class SolvableVisJones;
  class WOnlyProjectFT : public FTMachine {
  public:
    
    // Constructor: cachesize is the size of the cache in words
    // (e.g. a few million is a good number), tilesize is the
    // size of the tile used in gridding (cannot be less than
    // 12, 16 works in most cases). 
    // <group>
    WOnlyProjectFT(int nFacets, long cachesize,
		   std::shared_ptr<CFCache>& cfcache,
		   std::shared_ptr<ConvolutionFunction>& cf,
		   std::shared_ptr<VisibilityResampler>& reSampler,
		   int tilesize=16,
		   float pbLimit=5e-2,
		   bool usezero=false);
    // </group>
    
    // Construct from a Record containing the WOnlyProjectFT state
    WOnlyProjectFT(const RecordInterface& stateRec);
    
    // Copy constructor
    WOnlyProjectFT(const WOnlyProjectFT &other);
    
    // Assignment operator
    WOnlyProjectFT &operator=(const WOnlyProjectFT &other);
    
    ~WOnlyProjectFT();
    
    virtual void initializeToVis(ImageInterface<Complex>& image,
			 const VisBuffer& vb);
    // This version returns the gridded vis...should be used in conjunction 
    // with the version of 'get' that needs the gridded visdata 
    virtual void initializeToVis(ImageInterface<Complex>& image,
			 const VisBuffer& vb, Array<Complex>& griddedVis,
			 Vector<double>& uvscale);
    
    // Finalize transform to Visibility plane: flushes the image
    // cache and shows statistics if it is being used.
    virtual void finalizeToVis();
    
    // Initialize transform to Sky plane: initializes the image
    virtual void initializeToSky(ImageInterface<Complex>& image,  Matrix<float>& weight,
			 const VisBuffer& vb);
    
    // Finalize transform to Sky plane: flushes the image
    // cache and shows statistics if it is being used. DOES NOT
    // DO THE FINAL TRANSFORM!
    virtual void finalizeToSky();
    
    virtual void initVisBuffer(VisBuffer& vb, Type whichVBColumn);
    void initVisBuffer(VisBuffer& vb, Type whichVBColumn, int row);

    // Get actual coherence from grid by degridding
    void get(VisBuffer& vb, int row=-1);
    
    // Get the coherence from grid return it in the degrid 
    // is used especially when scratch columns are not 
    // present in ms.
    void get(VisBuffer& vb, Cube<Complex>& degrid, 
	     Array<Complex>& griddedVis, Vector<double>& scale,
	     int row=-1);
    
    
    
    // Put coherence to grid by gridding.
    void put(const VisBuffer&, TempImage<Complex>&, Vector<double>&, int,
	     UVWMachine*, bool)
    {
      //    throw(AipsError("WOnlyProjectFT::put is not implemented"));
    }
    void put(const VisBuffer& vb, int row=-1, bool dopsf=false,
	     FTMachine::Type type=FTMachine::OBSERVED);
    
    // Make the entire image
    void makeImage(FTMachine::Type type,
		   VisSet& vs,
		   ImageInterface<Complex>& image,
		   Matrix<float>& weight);
    
    // Get the final image: do the Fourier transform and
    // grid-correct, then optionally normalize by the summed weights
    virtual ImageInterface<Complex>& getImage(Matrix<float>&, bool normalize=true);

    // Save and restore the WOnlyProjectFT to and from a record
    bool toRecord(RecordInterface& outRec,  bool withImage=false);
    bool fromRecord(const RecordInterface& inRec);
    
    // Can this FTMachine be represented by Fourier convolutions?
    bool isFourier() {return true;}
    
    //
    // Make a sensitivity image (sensitivityImage), given the gridded
    // weights (wtImage).  These are related to each other by a
    // Fourier transform and normalization by the sum-of-weights
    // (sumWt) and normalization by the product of the 2D FFT size
    // along each axis.  If doFFTNorm=False, normalization by the FFT
    // size is not done.  If sumWt is not provided, normalization by
    // the sum of weights is also not done.
    //
    virtual void makeSensitivityImage(Lattice<Complex>& wtImage,
				      ImageInterface<float>& sensitivityImage,
				      const Matrix<float>& sumWt=Matrix<float>(),
				      const bool& doFFTNorm=true) {};
    virtual void makeSensitivityImage(const VisBuffer& vb, 
				      const ImageInterface<Complex>& imageTemplate,
				      ImageInterface<float>& sensitivityImage);
    //
    // Given the sky image (Fourier transform of the visibilities),
    // sum of weights and the sensitivity image, this method replaces
    // the skyImage with the normalized image of the sky.
    //
    virtual void normalizeImage(Lattice<Complex>& skyImage,
				const Matrix<double>& sumOfWts,
				Lattice<float>& sensitivityImage,
				bool fftNorm=true);
    virtual void normalizeImage(Lattice<Complex>& skyImage,
				const Matrix<double>& sumOfWts,
				Lattice<float>& sensitivityImage,
				Lattice<Complex>& sensitivitySqImage,
				bool fftNorm=true);
    
    virtual ImageInterface<float>& getSensitivityImage() {return *avgPB_p;}
    virtual Matrix<double>& getSumOfWeights() {return sumWeight;};

    Vector<int>& getPolMap() {return polMap;};
    virtual std::string name(){ return "WOnlyProjectFT";};
    virtual bool verifyShapes(IPosition shape0, IPosition shape1);
    virtual void setMiscInfo(const int qualifier){(void)qualifier;};

  protected:
    
    int nint(double val) {return int(floor(val+0.5));};
    // Locate convolution functions on the disk
    //    Int locateConvFunction(const Int Nw, const Float pa);
    //    void cacheConvFunction(Int which, Array<Complex>& cf, CoordinateSystem& coord);
    // Find the convolution function
    void findConvFunction(const ImageInterface<Complex>& image,
			  const VisBuffer& vb);
    
    // Get the appropriate data pointer
    Array<Complex>* getDataPointer(const IPosition&, bool);
    
    void ok();
    
    void init();
    //    virtual void initPolInfo(const VisBuffer& vb);
    // Is this record on Grid? check both ends. This assumes that the
    // ends bracket the middle
    bool recordOnGrid(const VisBuffer& vb, int rownr) const;
    
    // Padding in FFT
    float padding_p;
    
    int nWPlanes_p;
    // Image cache
    LatticeCache<Complex> * imageCache;
    
    // Sizes
    long cachesize;
    int tilesize;
    
    // Gridder
    ConvolveGridder<double, Complex>* gridder;
    
    // Is this tiled?
    bool isTiled;
    
    // Array lattice
    std::shared_ptr<Lattice<Complex> > arrayLattice;
    
    // Lattice. For non-tiled gridding, this will point to arrayLattice,
    //  whereas for tiled gridding, this points to the image
    std::shared_ptr<Lattice<Complex> > lattice;
    
    float maxAbsData;
    
    // Useful IPositions
    IPosition centerLoc, offsetLoc;
    
    // Image Scaling and offset
    Vector<double> uvScale, uvOffset;
    
    // Array for non-tiled gridding
    Array<Complex> griddedData;
    
    //    DirectionCoordinate directionCoord;
    MDirection::Convert* pointingToImage;
    
    // Grid/degrid zero spacing points?
    bool usezero_p;
    
    //    std::shared_ptr<ConvolutionFunction> telescopeConvFunc_p;
    //    CFStore cfs_p, cfwts_p;
    Array<Complex> convFunc_p, convWeights_p;
    std::shared_ptr<VisibilityResampler> reSampler_p;
    //
    // Vector to hold the support size info. for the convolution
    // functions pointed to by the elements of convFunctions_p.  The
    // co-ordinates of this array are (W-term, Poln, PA).
    //
    int convSize, convSampling, wConvSize, lastIndex_p;
    
    //
    // No. of vis. polarization planes used in making the user defined
    // Stokes images
    //
    int maxConvSupport;

    int Nant_p;
    bool makingPSF;
    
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
  void runFortranGetGrad(Matrix<double>& uvw,Vector<double>& dphase,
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
    // void makeAntiAliasingOp(Vector<Complex>& val, const Int len, const Double HPBW);
    // void makeAntiAliasingCorrection(Vector<Complex>& correction, 
    // 				    const Vector<Complex>& op, 
    // 				    const Int nx);
    // void applyAntiAliasingOp(ImageInterface<Complex>& cf, 
    // 			     Vector<IPosition>& offset,
    // 			     Double HPBW,
    // 			     Int op=0, 
    // 			     Bool Square=False);
    // void applyAntiAliasingOp(ImageInterface<Float>& cf, 
    // 			     Vector<IPosition>& offset,
    // 			     Double HPBW,
    // 			     Int op=0, 
    // 			     Bool Square=False);
    // void correctAntiAliasing(Lattice<Complex>& cf);

#endif
