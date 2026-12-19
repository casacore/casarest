//# FTMachine.h: Definition for FTMachine
//# Copyright (C) 1996,1997,1998,1999,2000,2001,2002,2003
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

#ifndef SYNTHESIS_FTMACHINE_H
#define SYNTHESIS_FTMACHINE_H

#include <casacore/measures/Measures/MDirection.h>
#include <string>
#include <memory>
#include <casacore/measures/Measures/MPosition.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogSink.h>
#include <casacore/casa/Logging/LogMessage.h>
#include <casacore/casa/Containers/RecordInterface.h>
#include <casacore/casa/Containers/Block.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/coordinates/Coordinates/SpectralCoordinate.h>
#include <casacore/scimath/Mathematics/InterpolateArray1D.h>
#include <synthesis/MeasurementComponents/CFCache.h>
#include <synthesis/MeasurementComponents/ConvolutionFunction.h>

#if __cplusplus > 199711L
#define CASAREST_NOEXCEPT noexcept
#else
#define CASAREST_NOEXCEPT
#endif

namespace casacore { //# NAMESPACE CASACORE - BEGIN

class VisSet;
class VisBuffer;
class ROVisibilityIterator;
class UVWMachine;

// <summary> defines interface for the Fourier Transform Machine </summary>

// <use visibility=export>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
//   <li> <linkto class=SkyModel>SkyModel</linkto> module
//   <li> <linkto class=SkyEquation>SkyEquation</linkto> module
//   <li> <linkto class=VisBuffer>VisBuffer</linkto> module
// </prerequisite>
//
// <etymology>
// FTMachine is a Machine for Fourier Transforms
// </etymology>
//
// <synopsis> 
// The <linkto class=SkyEquation>SkyEquation</linkto> needs to be able
// to perform Fourier transforms on visibility data. FTMachine
// allows efficient Fourier Transform processing using a 
// <linkto class=VisBuffer>VisBuffer</linkto> which encapsulates
// a chunk of visibility (typically all baselines for one time)
// together with all the information needed for processing
// (e.g. UVW coordinates).
// </synopsis> 
//
// <example>
// A simple example of a FTMachine is found in 
// <linkto class=GridFT>GridFT</linkto>.
// See the example for <linkto class=SkyModel>SkyModel</linkto>.
// </example>
//
// <motivation>
// Define an interface to allow efficient processing of chunks of 
// visibility data
//
// Note that the image must be Complex. It must contain the
// Complex Stokes values (e.g. RR,RL,LR,LL). FTMachine
// uses the image coordinate system to determine mappings
// between the polarization and frequency values in the
// PagedImage and in the VisBuffer.
//
// </motivation>
//
// <todo asof="97/10/01">
// </todo>

class FTMachine {
public:

  //# Enumerations
  // Types of known Images that may be made using the makeImage method 
  enum Type {
    OBSERVED=0,		// From OBSERVED visibility data (default)
    MODEL,		// From MODEL visibility data
    CORRECTED,		// From CORRECTED visibility data
    RESIDUAL,		// From RESIDUAL (OBSERVED-MODEL) visibility data
    PSF,		// POINT SPREAD FUNCTION
    COVERAGE,		// COVERAGE (SD only)
    N_types,		// Number of types
    DEFAULT=OBSERVED
  };

  FTMachine();

  FTMachine(std::shared_ptr<CFCache>& cfcache,std::shared_ptr<ConvolutionFunction>& cfctor);

  FTMachine(const FTMachine& other);

  FTMachine& operator=(const FTMachine& other);

  virtual ~FTMachine();

  // Clone the (derived) FTMachine.
  // For the time being the default implementation throws an exception.
  virtual FTMachine* clone() const;

  // Initialize transform to Visibility plane
  virtual void initializeToVis(ImageInterface<Complex>& image, const VisBuffer& vb) = 0;



  

  // Finalize transform to Visibility plane
  virtual void finalizeToVis() = 0;

  // Initialize transform to Sky plane
  virtual void initializeToSky(ImageInterface<Complex>& image,
			       Matrix<float>& weight, const VisBuffer& vb) = 0;
  
  // Finalize transform to Sky plane
  virtual void finalizeToSky() = 0;

  virtual void finalizeToSky(ImageInterface<Complex>& iimage){(void)iimage;};

  // Get actual coherence from grid
  virtual void get(VisBuffer& vb, int row=-1) = 0;


  // Put coherence to grid
  virtual void put(const VisBuffer& vb, int row=-1, bool dopsf=false,
		   FTMachine::Type type= FTMachine::OBSERVED)=0;

  // Non const vb version - so that weights can be modified in-place
  // Currently, used only by MultiTermFT
  virtual void put(VisBuffer& vb, int row=-1, bool dopsf=false,
  	           FTMachine::Type type= FTMachine::OBSERVED)
                    {put((const VisBuffer&)vb,row,dopsf,type);};

  // Get the final image
  virtual ImageInterface<Complex>& getImage(Matrix<float>&, bool normalize=true) = 0;
  virtual void normalizeImage(Lattice<Complex>& skyImage,
			      const Matrix<double>& sumOfWts,
			      Lattice<float>& sensitivityImage,
			      bool fftNorm) = 0;

  // Get the final weights image
  virtual void getWeightImage(ImageInterface<float>&, Matrix<float>&) = 0;

  // Get a flux (divide by this to get a flux density correct image) 
  // image if there is one
  virtual void getFluxImage(ImageInterface<float>& image){(void)image;};

  // Make the entire image
  virtual void makeImage(FTMachine::Type type,
			 VisSet& vs,
			 ImageInterface<Complex>& image,
			 Matrix<float>& weight);
  // Make the entire image using a ROVisIter
  virtual void makeImage(FTMachine::Type type,
			 ROVisibilityIterator& vi,
			 ImageInterface<Complex>& image,
			 Matrix<float>& weight);
  // Rotate the uvw from the observed phase center to the
  // desired phase center.
  void rotateUVW(Matrix<double>& uvw, Vector<double>& dphase,
		 const VisBuffer& vb);

  // Refocus on a finite distance
  void refocus(Matrix<double>& uvw, const Vector<int>& ant1,
	       const Vector<int>& ant2,
	       Vector<double>& dphase, const VisBuffer& vb);

  // Save and restore the FTMachine to and from a record
  virtual bool toRecord(std::string& error, RecordInterface& outRecord,
			bool withImage=false);
  virtual bool fromRecord(std::string& error, const RecordInterface& inRecord);

  // Has this operator changed since the last application?
  virtual bool changed(const VisBuffer& vb);

  // Can this FTMachine be represented by Fourier convolutions?
  virtual bool isFourier() {return false;}

  //set  spw for cube that will be used;
  bool setSpw(Vector<int>& spw, bool validFrame);

  //return whether the ftmachine is using a double precision grid
  virtual bool doublePrecGrid();

  // To make sure no padding is used in certain gridders
  virtual void setNoPadding(bool nopad){(void)nopad;};
  
  // Return the name of the machine

  virtual std::string name(){ return "None";};
 
  // set and get the location used for frame 
  void setLocation(const MPosition& loc);
  MPosition& getLocation();

  // set a moving source aka planets or comets =>  adjust phase center
  // on the fly for gridding 
  virtual void setMovingSource(const std::string& sourcename);
  virtual void setMovingSource(const MDirection& mdir);

  //reset stuff in an FTMachine
  virtual void reset(){};

  //set frequency interpolation type
  virtual void setFreqInterpolation(const std::string& method);

  //tell ftmachine which Pointing table column to use for Direction
  //Mosaic or Single dish ft use this for example
  virtual void setPointingDirColumn(const std::string& column="DIRECTION");

  virtual std::string getPointingDirColumnInUse();

  virtual void setSpwChanSelection(const Cube<int>& spwchansels);

  // set the order of the Taylor term for MFS this is to tell
  // A-Projection to qualify the accumulated avgPB for each Taylor
  // term in the CFCache.
  virtual void setMiscInfo(const int qualifier)=0;

  virtual void setCanComputeResiduals(bool& b) {canComputeResiduals_p=b;};
  virtual bool canComputeResiduals() {return canComputeResiduals_p;};
  //
  // Make the VB and VBStore interefaces for the interim re-factoring
  // work.  Finally removed the VB interface.
  virtual void ComputeResiduals(VisBuffer&vb, bool useCorrected) = 0;
  //virtual void ComputeResiduals(VBStore& vb)=0;
protected:

  LogIO logIO_p;

  LogIO& logIO();

  ImageInterface<Complex>* image;

  UVWMachine* uvwMachine_p;

  MeasFrame mFrame_p;

  // Direction of desired tangent plane
  bool tangentSpecified_p;
  MDirection mTangent_p;

  MDirection mImage_p;

  // moving source stuff
  MDirection movingDir_p;
  bool fixMovingSource_p;
  MDirection firstMovingDir_p;
    

  double distance_p;

  unsigned int nAntenna_p;

  int lastFieldId_p;
  int lastMSId_p;
  //Use douple precision grid in gridding process
  bool useDoubleGrid_p;

  void initMaps(const VisBuffer& vb);
  virtual void initPolInfo(const VisBuffer& vb);


  // Sum of weights per polarization and per chan
  Matrix<double> sumWeight, sumCFWeight;

  // Sizes
  int nx, ny, npol, nchan, nvischan, nvispol;

  // Maps of channels and polarization
  Vector<int> chanMap, polMap;

  // Is Stokes I only? iso XX,XY,YX,YY or LL,LR,RL,RR.
  bool isIOnly;

  // Default Position used for phase rotations
  MPosition mLocation_p;

  // Set if uvwrotation is necessary

  bool doUVWRotation_p;
  virtual void ok();

  // check if image is big enough for gridding
  
  virtual void gridOk (int gridsupport);

  // setup multiple spectral window for cubes
  Block <Vector <int> > multiChanMap_p;
  Vector<int> selectedSpw_p;
  Vector<int> nVisChan_p;
  bool matchChannel(const int& spw,
		    const VisBuffer& vb);

  //redo all spw chan match especially if ms has changed underneath 
  bool matchAllSpwChans(const VisBuffer& vb);

  //interpolate visibility data of vb to grid frequency definition
  //flag will be set the one as described in interpolateArray1D
  //return False if no interpolation is done...for e.g for nearest case
  virtual bool interpolateFrequencyTogrid(const VisBuffer& vb,
					  const Matrix<float>& wt,
					  Cube<Complex>& data, 
					  Cube<int>& flag,
					  Matrix<float>& weight,
					  FTMachine::Type type=FTMachine::OBSERVED ); 
  //degridded data interpolated back onto visibilities
  virtual bool interpolateFrequencyFromgrid(VisBuffer& vb,
					    Cube<Complex>& data,
					    FTMachine::Type type=FTMachine::MODEL );
  

  //Interpolate visibilities to be degridded upon
  virtual void getInterpolateArrays(const VisBuffer& vb,
				    Cube<Complex>& data, Cube<int>& flag);


  void setSpectralFlag(const VisBuffer& vb, Cube<bool>& modflagcube);

  // Private variables needed for spectral frame conversion 
  SpectralCoordinate spectralCoord_p;
  Vector<bool> doConversion_p;
  bool freqFrameValid_p;
  Vector<double> imageFreq_p;
  //Vector of float lsrfreq needed for regridding
  Vector<double> lsrFreq_p;
  Vector<double> interpVisFreq_p;
  InterpolateArray1D<double,Complex>::InterpolationMethod freqInterpMethod_p;
  std::string pointingDirCol_p;
  Cube<int> spwChanSelFlag_p;
  Vector<int> cfStokes_p;
  int polInUse_p;
  std::shared_ptr<CFCache> cfCache_p;
  CFStore cfs_p, cfwts_p;
  std::shared_ptr<ConvolutionFunction> convFuncCtor_p;
  bool canComputeResiduals_p;
 private:
  //Some temporary wasteful function for swapping axes because we don't 
  //Interpolation along the second axis...will need to implement 
  //interpolation on y axis of a cube. 
  
  void swapyz(Cube<Complex>& out, const Cube<Complex>& in);
  void swapyz(Cube<bool>& out, const Cube<bool>& in);


};

} //# NAMESPACE CASACORE - END

#endif



