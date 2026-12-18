//# rGridFT.h: Definition for rGridFT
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

#ifndef SYNTHESIS_RGRIDFT_H
#define SYNTHESIS_RGRIDFT_H

#include <synthesis/MeasurementComponents/FTMachine.h>
#include <string>
#include <memory>
#include <synthesis/MeasurementComponents/VisibilityResampler.h>
#include <synthesis/MeasurementComponents/MultiThreadedVisResampler.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/scimath/Mathematics/FFTServer.h>
#include <msvis/MSVis/VisBuffer.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/casa/Containers/Block.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/scimath/Mathematics/ConvolveGridder.h>
#include <casacore/lattices/Lattices/LatticeCache.h>
#include <casacore/lattices/Lattices/ArrayLattice.h>


namespace casacore { //# NAMESPACE CASACORE - BEGIN

class UVWMachine;
// <summary>  An FTMachine for Gridded Fourier transforms </summary>

// <use visibility=export>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
//   <li> <linkto class=FTMachine>FTMachine</linkto> module
//   <li> <linkto class=SkyEquation>SkyEquation</linkto> module
//   <li> <linkto class=VisBuffer>VisBuffer</linkto> module
// </prerequisite>
//
// <etymology>
// FTMachine is a Machine for Fourier Transforms. rGridFT does
// Grid-based Fourier transforms.
// </etymology>
//
// <synopsis> 
// The <linkto class=SkyEquation>SkyEquation</linkto> needs to be able
// to perform Fourier transforms on visibility data. rGridFT
// allows efficient Fourier Transform processing using a 
// <linkto class=VisBuffer>VisBuffer</linkto> which encapsulates
// a chunk of visibility (typically all baselines for one time)
// together with all the information needed for processing
// (e.g. UVW coordinates).
//
// Gridding and degridding in rGridFT are performed using a
// novel sort-less algorithm. In this approach, the gridded plane is
// divided into small patches, a cache of which is maintained in memory
// using a general-purpose <linkto class=LatticeCache>LatticeCache</linkto> class. As the (time-sorted)
// visibility data move around slowly in the Fourier plane, patches are
// swapped in and out as necessary. Thus, optimally, one would keep at
// least one patch per baseline.  
//
// A grid cache is defined on construction. If the gridded uv plane is smaller
// than this, it is kept entirely in memory and all gridding and
// degridding is done entirely in memory. Otherwise a cache of tiles is
// kept an paged in and out as necessary. Optimally the cache should be
// big enough to hold all polarizations and frequencies for all
// baselines. The paging rate will then be small. As the cache size is
// reduced below this critical value, paging increases. The algorithm will
// work for only one patch but it will be very slow!
//
// This scheme works well for arrays having a moderate number of
// antennas since the saving in space goes as the ratio of
// baselines to image size. For the ATCA, VLBA and WSRT, this ratio is
// quite favorable. For the VLA, one requires images of greater than
// about 200 pixels on a side to make it worthwhile.
//
// The FFT step is done plane by plane for images having less than
// 1024 * 1024 pixels on each plane, and line by line otherwise.
//
// The gridding and degridding steps are implemented in Fortran
// for speed. In gridding, the visibilities are added onto the
// grid points in the neighborhood using a weighting function.
// In degridding, the value is derived by a weight summ of the
// same points, using the same weighting function.
// </synopsis> 
//
// <example>
// See the example for <linkto class=SkyModel>SkyModel</linkto>.
// </example>
//
// <motivation>
// Define an interface to allow efficient processing of chunks of 
// visibility data
// </motivation>
//
// <todo asof="97/10/01">
// <ul> Deal with large VLA spectral line case 
// </todo>

class rGridFT : public FTMachine {
public:

  // Constructor: cachesize is the size of the cache in words
  // (e.g. a few million is a good number), tilesize is the
  // size of the tile used in gridding (cannot be less than
  // 12, 16 works in most cases), and convType is the type of
  // gridding used (SF is prolate spheriodal wavefunction,
  // and BOX is plain box-car summation). mLocation is
  // the position to be used in some phase rotations. If
  // mTangent is specified then the uvw rotation is done for
  // that location iso the image center.
  // <group>
  rGridFT(long cachesize, int tilesize, std::shared_ptr<VisibilityResamplerBase>& visResampler,
	  std::string convType="SF", float padding=1.0, bool usezero=true, bool useDoublePrec=false);
  rGridFT(long cachesize, int tilesize,  std::shared_ptr<VisibilityResamplerBase>& visResampler, std::string convType,
	 MPosition mLocation, float padding=1.0, bool usezero=true,
	 bool useDoublePrec=false);
  rGridFT(long cachesize, int tilesize,  std::shared_ptr<VisibilityResamplerBase>& visResampler,std::string convType,
	 MDirection mTangent, float padding=1.0, bool usezero=true,
	 bool useDoublePrec=false);
  rGridFT(long cachesize, int tilesize,  std::shared_ptr<VisibilityResamplerBase>& visResampler,std::string convType,
	 MPosition mLocation, MDirection mTangent, float passing=1.0,
	 bool usezero=true, bool useDoublePrec=false);
  // </group>

  // Construct from a Record containing the rGridFT state
  rGridFT(const RecordInterface& stateRec);

  // Copy constructor
  rGridFT(const rGridFT &other);

  // Assignment operator
  rGridFT &operator=(const rGridFT &other);

  // Clone
  rGridFT* clone();

  ~rGridFT();

  // Initialize transform to Visibility plane using the image
  // as a template. The image is loaded and Fourier transformed.
  void initializeToVis(ImageInterface<Complex>& image,
		       const VisBuffer& vb);
  
  // Finalize transform to Visibility plane: flushes the image
  // cache and shows statistics if it is being used.
  void finalizeToVis();

  // Initialize transform to Sky plane: initializes the image
  void initializeToSky(ImageInterface<Complex>& image,  Matrix<float>& weight,
		       const VisBuffer& vb);

  
  // Finalize transform to Sky plane: flushes the image
  // cache and shows statistics if it is being used. DOES NOT
  // DO THE FINAL TRANSFORM!
  void finalizeToSky();


  // Get actual coherence from grid by degridding
  void get(VisBuffer& vb, int row=-1);


  // Put coherence to grid by gridding.
  void put(const VisBuffer& vb, int row=-1, bool dopsf=false,
	   FTMachine::Type type=FTMachine::OBSERVED);

  
  // Make the entire image
  void makeImage(FTMachine::Type type,
		 VisSet& vs,
		 ImageInterface<Complex>& image,
		 Matrix<float>& weight);
  
  // Get the final image: do the Fourier transform and
  // grid-correct, then optionally normalize by the summed weights
  ImageInterface<Complex>& getImage(Matrix<float>&, bool normalize=true);
  virtual void normalizeImage(Lattice<Complex>& skyImage,
			      const Matrix<double>& sumOfWts,
			      Lattice<float>& sensitivityImage,
			      bool fftNorm)
    {throw(AipsError("rGridFT::normalizeImage() called"));}

  // Get the final weights image
  void getWeightImage(ImageInterface<float>&, Matrix<float>&);

  // Save and restore the rGridFT to and from a record
  virtual bool toRecord(std::string& error, RecordInterface& outRec,
			bool withImage=false);
  virtual bool fromRecord(std::string& error, const RecordInterface& inRec);

  // Can this FTMachine be represented by Fourier convolutions?
  virtual bool isFourier() {return true;}

  virtual void setNoPadding(bool nopad){noPadding_p=nopad;};

  virtual std::string name();
  virtual void setMiscInfo(const int qualifier){(void)qualifier;};
  virtual void ComputeResiduals(VisBuffer&vb, bool useCorrected);

protected:


  // Padding in FFT
  float padding_p;

  // Get the appropriate data pointer
  Array<Complex>* getDataPointer(const IPosition&, bool);

  void ok();

  void init();

  // Is this record on Grid? check both ends. This assumes that the
  // ends bracket the middle
  bool recordOnGrid(const VisBuffer& vb, int rownr) const;

  // Image cache
  LatticeCache<Complex> * imageCache;

  // Sizes
  long cachesize;
  int  tilesize;

  // Gridder
  ConvolveGridder<double, Complex>* gridder;

  // Is this tiled?
  bool isTiled;

  // Array lattice
  std::shared_ptr<Lattice<Complex> > arrayLattice;

  // Lattice. For non-tiled gridding, this will point to arrayLattice,
  //  whereas for tiled gridding, this points to the image
  std::shared_ptr<Lattice<Complex> > lattice;

  std::string convType;

  float maxAbsData;

  // Useful IPositions
  IPosition centerLoc, offsetLoc;

  // Image Scaling and offset
  Vector<double> uvScale, uvOffset;

  // Array for non-tiled gridding
  Array<Complex> griddedData;
  Array<DComplex> griddedData2;

  int priorCacheSize;

  // Grid/degrid zero spacing points?

  bool usezero_p;

  //force no padding
  bool noPadding_p;

  //Check if using put that avoids non-necessary reads
  bool usePut2_p;

  //machine name
  std::string machineName_p;

  // VisibilityResampler - a.k.a the "gridder" object
  //  VisibilityResampler visResampler_p;
  //  std::shared_ptr<MultiThreadedVisibilityResampler> visResampler_p;
  std::shared_ptr<VisibilityResamplerBase> visResampler_p;
};

} //# NAMESPACE CASACORE - END

#endif
