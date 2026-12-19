//# SDGrid.cc: Implementation of SDGrid class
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

#include <msvis/MSVis/VisibilityIterator.h>
#include <string>
#include <casacore/casa/Quanta/UnitMap.h>
#include <casacore/casa/Quanta/UnitVal.h>
#include <casacore/casa/Quanta/MVTime.h>
#include <casacore/casa/Quanta/MVAngle.h>
#include <casacore/measures/Measures/Stokes.h>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>
#include <casacore/coordinates/Coordinates/SpectralCoordinate.h>
#include <casacore/coordinates/Coordinates/StokesCoordinate.h>
#include <casacore/coordinates/Coordinates/Projection.h>
#include <casacore/ms/MeasurementSets/MSColumns.h>
#include <casacore/casa/BasicSL/Constants.h>
#include <synthesis/MeasurementComponents/SDGrid.h>
#include <synthesis/MeasurementComponents/SkyJones.h>
#include <synthesis/MeasurementComponents/SimpCompGridMachine.h>
#include <casacore/scimath/Mathematics/RigidVector.h>
#include <msvis/MSVis/StokesVector.h>
#include <synthesis/MeasurementEquations/StokesImageUtil.h>
#include <msvis/MSVis/VisBuffer.h>

#include <components/ComponentModels/Flux.h>
#include <components/ComponentModels/PointShape.h>
#include <components/ComponentModels/ConstantSpectrum.h>

#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/casa/Containers/Block.h>
#include <casacore/casa/Arrays/MaskedArray.h>
#include <casacore/casa/Arrays/ArrayLogical.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/Slice.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Cube.h>
#include <casacore/casa/Arrays/MatrixIter.h>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/lattices/Lattices/ArrayLattice.h>
#include <casacore/lattices/Lattices/LatticeCache.h>
#if defined(casacore)
#include <casacore/lattices/LEL/LatticeExpr.h>
#include <casacore/lattices/LRegions/LCBox.h>
#else
#include <casacore/lattices/LEL/LatticeExpr.h>
#include <casacore/lattices/LRegions/LCBox.h>
#endif
#include <casacore/lattices/Lattices/SubLattice.h>
#include <casacore/lattices/Lattices/LatticeIterator.h>
#include <casacore/lattices/Lattices/LatticeStepper.h>
#include <casacore/casa/OS/Timer.h>
#include <casacore/casa/sstream.h>

namespace casacore {

SDGrid::SDGrid(SkyJones& sj, int icachesize, int itilesize,
	       std::string iconvType, int userSupport)
  : FTMachine(), sj_p(&sj), imageCache(0), wImageCache(0),
  cachesize(icachesize), tilesize(itilesize),
  isTiled(false), wImage(0), arrayLattice(0),  wArrayLattice(0), lattice(0), wLattice(0), convType(iconvType),
    pointingToImage(0), userSetSupport_p(userSupport)
{
  lastIndex_p=0;
}

SDGrid::SDGrid(MPosition& mLocation, SkyJones& sj, int icachesize, int itilesize,
	       std::string iconvType, int userSupport)
  : FTMachine(),  sj_p(&sj), imageCache(0), wImageCache(0),
  cachesize(icachesize), tilesize(itilesize),
  isTiled(false), wImage(0), arrayLattice(0),  wArrayLattice(0), lattice(0), wLattice(0), convType(iconvType),
    pointingToImage(0), userSetSupport_p(userSupport)
{
  mLocation_p=mLocation;
  lastIndex_p=0;
}

SDGrid::SDGrid(int icachesize, int itilesize,
	       std::string iconvType, int userSupport)
  : FTMachine(), sj_p(0), imageCache(0), wImageCache(0),
  cachesize(icachesize), tilesize(itilesize),
  isTiled(false), wImage(0), arrayLattice(0),  wArrayLattice(0), lattice(0), wLattice(0), convType(iconvType),
    pointingToImage(0), userSetSupport_p(userSupport)
{
  lastIndex_p=0;
}

SDGrid::SDGrid(MPosition &mLocation, int icachesize, int itilesize,
	       std::string iconvType, int userSupport)
  : FTMachine(), sj_p(0), imageCache(0), wImageCache(0),
  cachesize(icachesize), tilesize(itilesize),
  isTiled(false), wImage(0), arrayLattice(0),  wArrayLattice(0), lattice(0), wLattice(0), convType(iconvType),
    pointingToImage(0), userSetSupport_p(userSupport)
{
  mLocation_p=mLocation;
  lastIndex_p=0;
}

//---------------------------------------------------------------------- 
SDGrid& SDGrid::operator=(const SDGrid& other)
{
  if(this!=&other) {
     //Do the base parameters
    FTMachine::operator=(other);
    sj_p=other.sj_p;
    imageCache=other.imageCache;
    wImage=other.wImage;
    wImageCache=other.wImageCache;
    cachesize=other.cachesize;
    tilesize=other.tilesize;
    isTiled=other.isTiled;
    lattice=other.lattice;
    arrayLattice=other.arrayLattice;
    wLattice=other.wLattice;
    wArrayLattice=other.wArrayLattice;
    convType=other.convType;
    pointingToImage=other.pointingToImage;
    userSetSupport_p=other.userSetSupport_p;
    xyPosMovingOrig_p=other.xyPosMovingOrig_p;
    pointingDirCol_p=other.pointingDirCol_p;

  };
  return *this;
};

//----------------------------------------------------------------------
// Odds are that it changed.....
bool SDGrid::changed(const VisBuffer& vb) {
  return false;
}

//----------------------------------------------------------------------
SDGrid::SDGrid(const SDGrid& other)
{
  operator=(other);
}

#define NEED_UNDERSCORES
#if defined(NEED_UNDERSCORES)
#define grdsf grdsf_
#endif

extern "C" { 
   void grdsf(double*, double*);
}

//----------------------------------------------------------------------
void SDGrid::init() {

  logIO() << LogOrigin("SDGrid", "init")  << LogIO::NORMAL;

  //pfile = fopen("ptdata.txt","w");

  ok();

  if((image->shape().product())>cachesize) {
    isTiled=true;
  }
  else {
    isTiled=false;
  }
  isTiled=false;
  nx    = image->shape()(0);
  ny    = image->shape()(1);
  npol  = image->shape()(2);
  nchan = image->shape()(3);

  sumWeight.resize(npol, nchan);

  // Set up image cache needed for gridding. For BOX-car convolution
  // we can use non-overlapped tiles. Otherwise we need to use
  // overlapped tiles and additive gridding so that only increments
  // to a tile are written.
  if(imageCache) delete imageCache; imageCache=0;

  convType=downcase(convType);
  logIO() << "Convolution function : " << convType << LogIO::DEBUG1;
  if(convType=="pb") {
  }
  else if(convType=="box") {
    convSupport=(userSetSupport_p >= 0) ? userSetSupport_p : 0;
    logIO() << "Support : " << convSupport << " pixels" << LogIO::POST;
    convSampling=100;
    convSize=convSampling*(2*convSupport+2);
    convFunc.resize(convSize);
    convFunc=0.0;
    for (int i=0;i<convSize/2;i++) {
      convFunc(i)=1.0;
    }
  }
  else if(convType=="sf") {
    // SF
    convSupport=(userSetSupport_p >= 0) ? userSetSupport_p : 3;
    logIO() << "Support : " << convSupport << " pixels" << LogIO::POST;
    convSampling=100;
    convSize=convSampling*(2*convSupport+2);
    convFunc.resize(convSize);
    convFunc=0.0;
    for (int i=0;i<convSampling*convSupport;i++) {
      double nu=double(i)/double(convSupport*convSampling);
      double val;
      grdsf(&nu, &val);
      convFunc(i)=(1.0-nu*nu)*val;
    }
  }
  else {
    logIO_p << "Unknown convolution function " << convType << LogIO::EXCEPTION;
  }

  if(wImage) delete wImage; wImage=0;
  wImage = new TempImage<float>(image->shape(), image->coordinates());

  if(isTiled) {
    float tileOverlap=0.5;
    if(convType=="box") {
      tileOverlap=0.0;
    }
    else {
      tileOverlap=0.5;
      tilesize=max(12,tilesize);
    }
    IPosition tileShape=IPosition(4,tilesize,tilesize,npol,nchan);
    Vector<float> tileOverlapVec(4);
    tileOverlapVec=0.0;
    tileOverlapVec(0)=tileOverlap;
    tileOverlapVec(1)=tileOverlap;
    imageCache=new LatticeCache <Complex> (*image, cachesize, tileShape, 
					   tileOverlapVec,
					   (tileOverlap>0.0));

    wImageCache=new LatticeCache <float> (*wImage, cachesize, tileShape,
					   tileOverlapVec,
					   (tileOverlap>0.0));

  }
}

// This is nasty, we should use CountedPointers here.
SDGrid::~SDGrid() {
  //fclose(pfile);
  if(imageCache) delete imageCache; imageCache=0;
  if(arrayLattice) delete arrayLattice; arrayLattice=0;
  if(wImage) delete wImage; wImage=0;
  if(wImageCache) delete wImageCache; wImageCache=0;
  if(wArrayLattice) delete wArrayLattice; wArrayLattice=0;
}

void SDGrid::findPBAsConvFunction(const ImageInterface<Complex>& image,
				  const VisBuffer& vb) {

  // Get the coordinate system and increase the sampling by 
  // a factor of ~ 100.
  CoordinateSystem coords(image.coordinates());

  // Set up the convolution function: make the buffer plenty
  // big so that we can trim it back
  convSupport=128;
  convSampling=100;
  convSize=convSampling*convSupport;
  
  // Make a one dimensional image to calculate the
  // primary beam. We oversample this by a factor of 
  // convSampling.
  int directionIndex=coords.findCoordinate(Coordinate::DIRECTION);
  AlwaysAssert(directionIndex>=0, AipsError);
  DirectionCoordinate dc=coords.directionCoordinate(directionIndex);
  Vector<double> sampling;
  sampling = dc.increment();
  sampling*=1.0/double(convSampling);
  dc.setIncrement(sampling);

  // Set the reference value to the first pointing in the coordinate
  // system used in the POINTING table.
  {
    unsigned int row=0;
    const ROMSPointingColumns& act_mspc = vb.msColumns().pointing();
    // uInt pointIndex=getIndex(*mspc, vb.time()(row), vb.timeInterval()(row));
    unsigned int pointIndex=getIndex(act_mspc, vb.time()(row),
			     vb.timeInterval()(row));
    if((pointIndex<0)||(pointIndex>=act_mspc.time().nrow())) {
      ostringstream o;
      o << "Failed to find pointing information for time " <<
	MVTime(vb.time()(row)/86400.0);
      logIO_p << o.str() << LogIO::EXCEPTION;
    }
    MEpoch epoch(Quantity(vb.time()(row), "s"));
    if(!pointingToImage) {
      mFrame_p=MeasFrame(epoch, FTMachine::mLocation_p);
      worldPosMeas=directionMeas(act_mspc, pointIndex);
      // Make a machine to convert from the worldPosMeas to the output
      // Direction Measure type for the relevant frame
      MDirection::Ref outRef(dc.directionType(), mFrame_p);
      pointingToImage = new MDirection::Convert(worldPosMeas, outRef);
      
      if(!pointingToImage) {
	logIO_p << "Cannot make direction conversion machine" << LogIO::EXCEPTION;
      }
    }
    else {
      mFrame_p.resetEpoch(epoch);
      mFrame_p.resetPosition(FTMachine::mLocation_p);
    }
    worldPosMeas=(*pointingToImage)(directionMeas(act_mspc,pointIndex));
    delete pointingToImage;
    pointingToImage=0;
  }
  directionCoord=coords.directionCoordinate(directionIndex);
  dc.setReferenceValue(worldPosMeas.getAngle().getValue());
  Vector<double> unitVec(2);
  unitVec=0.0;
  dc.setReferencePixel(unitVec);

  coords.replaceCoordinate(dc, directionIndex);

  IPosition pbShape(4, convSize, 2, 1, 1);
  IPosition start(4, 0, 0, 0, 0);

  TempImage<Complex> onedPB(pbShape, coords);

  onedPB.set(Complex(1.0, 0.0));

  AlwaysAssert(sj_p, AipsError);
  sj_p->apply(onedPB, onedPB, vb, 0);
  IPosition pbSlice(4, convSize, 1, 1, 1);
  Vector<float> tempConvFunc=real(onedPB.getSlice(start, pbSlice, true));
  // Find number of significant points
  unsigned int cfLen=0;
  for(unsigned int i=0;i<tempConvFunc.nelements();++i) {
    if(tempConvFunc(i)<1e-3) break;
    ++cfLen;
  }
  if(cfLen<1) {
    logIO() << LogIO::SEVERE
	    << "Possible problem in primary beam calculation: no points in gridding function"
	    << " - no points to be gridded on this image?" << LogIO::POST;
    cfLen=1;
  }
  Vector<float> trimConvFunc=tempConvFunc(Slice(0,cfLen-1,1));

  // Now fill in the convolution function vector
  convSupport=cfLen/convSampling;
  convSampling=100;
  convSize=convSampling*(2*convSupport+2);
  convFunc.resize(convSize);
  convFunc=0.0;
  convFunc(Slice(0,cfLen-1,1))=trimConvFunc(Slice(0,cfLen-1,1));

}

// Initialize for a transform from the Sky domain. This means that
// we grid-correct, and FFT the image
void SDGrid::initializeToVis(ImageInterface<Complex>& iimage,
			     const VisBuffer& vb)
{
  image=&iimage;

  ok();

  init();

  if(convType=="pb") {
    findPBAsConvFunction(*image, vb);
  }

  // Initialize the maps for polarization and channel. These maps
  // translate visibility indices into image indices
  initMaps(vb);

  // First get the CoordinateSystem for the image and then find
  // the DirectionCoordinate
  CoordinateSystem coords=image->coordinates();
  int directionIndex=coords.findCoordinate(Coordinate::DIRECTION);
  AlwaysAssert(directionIndex>=0, AipsError);
  directionCoord=coords.directionCoordinate(directionIndex);
  if((image->shape().product())>cachesize) {
    isTiled=true;
  }
  else {
    isTiled=false;
  }
  isTiled=false;
  nx    = image->shape()(0);
  ny    = image->shape()(1);
  npol  = image->shape()(2);
  nchan = image->shape()(3);

  // If we are memory-based then read the image in and create an
  // ArrayLattice otherwise just use the PagedImage
  if(isTiled) {
    lattice=image;
    wLattice=wImage;
  }
  else {
    // Make the grid the correct shape and turn it into an array lattice
    IPosition gridShape(4, nx, ny, npol, nchan);
    griddedData.resize(gridShape);
    griddedData = Complex(0.0);

    wGriddedData.resize(gridShape);
    wGriddedData = 0.0;

    if(arrayLattice) delete arrayLattice; arrayLattice=0;
    arrayLattice = new ArrayLattice<Complex>(griddedData);

    if(wArrayLattice) delete wArrayLattice; wArrayLattice=0;
    wArrayLattice = new ArrayLattice<float>(wGriddedData);
    wArrayLattice->set(0.0);
    wLattice=wArrayLattice;

    // Now find the SubLattice corresponding to the image
    IPosition blc(4, (nx-image->shape()(0)+(nx%2==0))/2, (ny-image->shape()(1)+(ny%2==0))/2, 0, 0);
    IPosition stride(4, 1);
    IPosition trc(blc+image->shape()-stride);
    LCBox gridBox(blc, trc, gridShape);
    SubLattice<Complex> gridSub(*arrayLattice, gridBox, true);

    // Do the copy
    gridSub.copyData(*image);

    lattice=arrayLattice;
  }

  AlwaysAssert(lattice, AipsError);
  AlwaysAssert(wLattice, AipsError);

}

void SDGrid::finalizeToVis()
{
  if(isTiled) {

    logIO() << LogOrigin("SDGrid", "finalizeToVis")  << LogIO::NORMAL;

    AlwaysAssert(imageCache, AipsError);
    AlwaysAssert(image, AipsError);
    ostringstream o;
    imageCache->flush();
    imageCache->showCacheStatistics(o);
    logIO() << o.str() << LogIO::POST;
  }
  if(pointingToImage) delete pointingToImage; pointingToImage=0;
}


// Initialize the FFT to the Sky. Here we have to setup and initialize the
// grid. 
void SDGrid::initializeToSky(ImageInterface<Complex>& iimage,
			     Matrix<float>& weight, const VisBuffer& vb)
{
  // image always points to the image
  image=&iimage;

  ok();

  init();

  if(convType=="pb") {
    findPBAsConvFunction(*image, vb);
  }

  // Initialize the maps for polarization and channel. These maps
  // translate visibility indices into image indices
  initMaps(vb);
  if((image->shape().product())>cachesize) {
    isTiled=true;
  }
  else {
    isTiled=false;
  }
  isTiled=false;
  nx    = image->shape()(0);
  ny    = image->shape()(1);
  npol  = image->shape()(2);
  nchan = image->shape()(3);

  sumWeight=0.0;
  weight.resize(sumWeight.shape());
  weight=0.0;

  // First get the CoordinateSystem for the image and then find
  // the DirectionCoordinate
  CoordinateSystem coords=image->coordinates();
  int directionIndex=coords.findCoordinate(Coordinate::DIRECTION);
  AlwaysAssert(directionIndex>=0, AipsError);
  directionCoord=coords.directionCoordinate(directionIndex);

  // Initialize for in memory or to disk gridding. lattice will
  // point to the appropriate Lattice, either the ArrayLattice for
  // in memory gridding or to the image for to disk gridding.
  if(isTiled) {
    imageCache->flush();
    image->set(Complex(0.0));
    lattice=image;
    wLattice=wImage;
  }
  else {
    IPosition gridShape(4, nx, ny, npol, nchan);
    griddedData.resize(gridShape);
    griddedData=Complex(0.0);
    if(arrayLattice) delete arrayLattice; arrayLattice=0;
    arrayLattice = new ArrayLattice<Complex>(griddedData);
    lattice=arrayLattice;
    wGriddedData.resize(gridShape);
    wGriddedData=0.0;
    if(wArrayLattice) delete wArrayLattice; wArrayLattice=0;
    wArrayLattice = new ArrayLattice<float>(wGriddedData);
    wLattice=wArrayLattice;
  }
  AlwaysAssert(lattice, AipsError);
  AlwaysAssert(wLattice, AipsError);
}

void SDGrid::finalizeToSky()
{

  // Now we flush the cache and report statistics
  // For memory based, we don't write anything out yet.
  if(isTiled) {
    logIO() << LogOrigin("SDGrid", "finalizeToSky")  << LogIO::NORMAL;

    AlwaysAssert(image, AipsError);
    AlwaysAssert(imageCache, AipsError);
    imageCache->flush();
    ostringstream o;
    imageCache->showCacheStatistics(o);
    logIO() << o.str() << LogIO::POST;
  }

  if(pointingToImage) delete pointingToImage; pointingToImage=0;
}

Array<Complex>* SDGrid::getDataPointer(const IPosition& centerLoc2D,
				       bool readonly) {
  Array<Complex>* result;
  // Is tiled: get tiles and set up offsets
  centerLoc(0)=centerLoc2D(0);
  centerLoc(1)=centerLoc2D(1);
  result=&imageCache->tile(offsetLoc, centerLoc, readonly);
  return result;
}
Array<float>* SDGrid::getWDataPointer(const IPosition& centerLoc2D,
				      bool readonly) {
  Array<float>* result;
  // Is tiled: get tiles and set up offsets
  centerLoc(0)=centerLoc2D(0);
  centerLoc(1)=centerLoc2D(1);
  result=&wImageCache->tile(offsetLoc, centerLoc, readonly);
  return result;
}

#define NEED_UNDERSCORES
#if defined(NEED_UNDERSCORES)
#define ggridsd ggridsd_
#define dgridsd dgridsd_
#endif

extern "C" { 
   void ggridsd(double*,
		const Complex*,
                int*,
                int*,
                int*,
		const int*,
		const int*,
		const float*,
		int*,
		int*,
		Complex*,
		float*,
                int*,
		int*,
		int *,
		int *,
                int*,
		int*,
		float*,
		int*,
		int*,
		double*);
   void dgridsd(double*,
		Complex*,
                int*,
                int*,
		const int*,
		const int*,
		int*,
		int*,
		const Complex*,
                int*,
		int*,
		int *,
		int *,
                int*,
		int*,
		float*,
		int*,
		int*);
}

void SDGrid::put(const VisBuffer& vb, int row, bool dopsf,
		 FTMachine::Type type)
{
  LogIO os(LogOrigin("SDGrid", "put"));
  
  gridOk(convSupport);

  //Check if ms has changed then cache new spw and chan selection
  if(vb.newMS()){
    matchAllSpwChans(vb);
    lastIndex_p=0;
  }
  //Here we redo the match or use previous match
  
  //Channel matching for the actual spectral window of buffer
  if(doConversion_p[vb.spectralWindow()]){
    matchChannel(vb.spectralWindow(), vb);
  }
  else{
    chanMap.resize();
    chanMap=multiChanMap_p[vb.spectralWindow()];
  }
  //No point in reading data if its not matching in frequency
  if(max(chanMap)==-1)
    return;

  const Matrix<float> *imagingweight;
  imagingweight=&(vb.imagingWeight());


  if(dopsf) type=FTMachine::PSF;

  Cube<Complex> data;
  //Fortran gridder need the flag as ints 
  Cube<int> flags;
  Matrix<float> elWeight;
  interpolateFrequencyTogrid(vb, *imagingweight,data, flags, elWeight, type);


  bool iswgtCopy;
  const float *wgtStorage;
  wgtStorage=elWeight.getStorage(iswgtCopy);

  bool isCopy;
  const Complex *datStorage=0;
  if(!dopsf)
    datStorage=data.getStorage(isCopy);

  // If row is -1 then we pass through all rows
  int startRow, endRow, nRow;
  if (row==-1) {
    nRow=vb.nRow();
    startRow=0;
    endRow=nRow-1;
  } else {
    nRow=1;
    startRow=row;
    endRow=row;
  }


  Vector<int> rowFlags(vb.flagRow().nelements());
  rowFlags=0;
  for (int rownr=startRow; rownr<=endRow; rownr++) {
    if(vb.flagRow()(rownr)) rowFlags(rownr)=1;
  }
  
  // Take care of translation of Bools to Integer
  int idopsf=0;
  if(dopsf) idopsf=1;

  if(isTiled) {
    for (int rownr=startRow; rownr<=endRow; rownr++) {
      
      if(getXYPos(vb, rownr)) {
	
	IPosition centerLoc2D(2, int(xyPos(0)), int(xyPos(1)));
	Array<Complex>* dataPtr=getDataPointer(centerLoc2D, false);
	Array<float>*  wDataPtr=getWDataPointer(centerLoc2D, false);
	int aNx=dataPtr->shape()(0);
	int aNy=dataPtr->shape()(1);
	Vector<double> actualPos(2);
	for (int i=0;i<2;i++) {
	  actualPos(i)=xyPos(i)-double(offsetLoc(i));
	}
	// Now use FORTRAN to do the gridding. Remember to 
	// ensure that the shape and offsets of the tile are 
	// accounted for.
	{
	  bool del;
	  //	  IPosition s(data.shape());
	  const IPosition& fs=data.shape();
	  std::vector<int> s(fs.begin(), fs.end());

	  ggridsd(actualPos.getStorage(del),
		  datStorage,
		  &s[0],
		  &s[1],
		  &idopsf,
		  flags.getStorage(del),
		  rowFlags.getStorage(del),
		  wgtStorage,
		  &s[2],
		  &rownr,
		  dataPtr->getStorage(del),
		  wDataPtr->getStorage(del),
		  &aNx,
		  &aNy,
		  &npol,
		  &nchan,
		  &convSupport,
		  &convSampling,
		  convFunc.getStorage(del),
		  chanMap.getStorage(del),
		  polMap.getStorage(del),
		  sumWeight.getStorage(del));
	}
      }
    }
  }
  else {
    Matrix<double> xyPositions(2, endRow-startRow+1);
    xyPositions=0.0;
    for (int rownr=startRow; rownr<=endRow; rownr++) {
      if(getXYPos(vb, rownr)) {
	xyPositions(0, rownr)=xyPos(0);
	xyPositions(1, rownr)=xyPos(1);
      }
    }
    {
      bool del;
      //      IPosition s(data.shape());
      const IPosition& fs=data.shape();
      std::vector<int> s(fs.begin(), fs.end());

      ggridsd(xyPositions.getStorage(del),
	      datStorage,
	      &s[0],
	      &s[1],
	      &idopsf,
	      flags.getStorage(del),
	      rowFlags.getStorage(del),
	      wgtStorage,
	      &s[2],
	      &row,
	      griddedData.getStorage(del),
	      wGriddedData.getStorage(del),
	      &nx,
	      &ny,
	      &npol,
	      &nchan,
	      &convSupport,
	      &convSampling,
	      convFunc.getStorage(del),
	      chanMap.getStorage(del),
	      polMap.getStorage(del),
	      sumWeight.getStorage(del));
    }
  }
  if(!dopsf)
    data.freeStorage(datStorage, isCopy);
  elWeight.freeStorage(wgtStorage,iswgtCopy);

}

void SDGrid::get(VisBuffer& vb, int row)
{
  LogIO os(LogOrigin("SDGrid", "get"));

  gridOk(convSupport);

  // If row is -1 then we pass through all rows
  int startRow, endRow, nRow;
  if (row==-1) {
    nRow=vb.nRow();
    startRow=0;
    endRow=nRow-1;
    vb.modelVisCube()=Complex(0.0,0.0);
  } else {
    nRow=1;
    startRow=row;
    endRow=row;
    vb.modelVisCube().xyPlane(row)=Complex(0.0,0.0);
  }


  //Check if ms has changed then cache new spw and chan selection
  if(vb.newMS()){
    matchAllSpwChans(vb);
    lastIndex_p=0;
  }

  //Here we redo the match or use previous match
  
  //Channel matching for the actual spectral window of buffer
  if(doConversion_p[vb.spectralWindow()]){
    matchChannel(vb.spectralWindow(), vb);
  }
  else{
    chanMap.resize();
    chanMap=multiChanMap_p[vb.spectralWindow()];
  }

  //No point in reading data if its not matching in frequency
  if(max(chanMap)==-1)
    return;
  Cube<Complex> data;
  Cube<int> flags;
  getInterpolateArrays(vb, data, flags);

  Complex *datStorage;
  bool isCopy;
  datStorage=data.getStorage(isCopy);
  // NOTE: with MS V2.0 the pointing could change per antenna and timeslot
  //
  Vector<int> rowFlags(vb.flagRow().nelements());
  rowFlags=0;
  for (int rownr=startRow; rownr<=endRow; rownr++) {
    if(vb.flagRow()(rownr)) rowFlags(rownr)=1;
  }

  if(isTiled) {
    
    for (int rownr=startRow; rownr<=endRow; rownr++) {
      
      if(getXYPos(vb, rownr)) {
	  
	  // Get the tile
	IPosition centerLoc2D(2, int(xyPos(0)), int(xyPos(1)));
	Array<Complex>* dataPtr=getDataPointer(centerLoc2D, true);
	int aNx=dataPtr->shape()(0);
	int aNy=dataPtr->shape()(1);
	
	// Now use FORTRAN to do the gridding. Remember to 
	// ensure that the shape and offsets of the tile are 
	// accounted for.
	bool del;
	Vector<double> actualPos(2);
	for (int i=0;i<2;i++) {
	  actualPos(i)=xyPos(i)-double(offsetLoc(i));
	}
	//	IPosition s(data.shape());
	const IPosition& fs=data.shape();
	std::vector<int> s(fs.begin(), fs.end());

	dgridsd(actualPos.getStorage(del),
		datStorage,
		&s[0],
		&s[1],
		flags.getStorage(del),
		rowFlags.getStorage(del),
		&s[2],
		&rownr,
		dataPtr->getStorage(del),
		&aNx,
		&aNy,
		&npol,
		&nchan,
		&convSupport,
		&convSampling,
		convFunc.getStorage(del),
		chanMap.getStorage(del),
		polMap.getStorage(del));
      }
    }
  }
  else {
    Matrix<double> xyPositions(2, endRow-startRow+1);
    xyPositions=0.0;
    for (int rownr=startRow; rownr<=endRow; rownr++) {
      if(getXYPos(vb, rownr)) {
	xyPositions(0, rownr)=xyPos(0);
	xyPositions(1, rownr)=xyPos(1);
      }
    }

    bool del;
    //    IPosition s(data.shape());
    const IPosition& fs=data.shape();
    std::vector<int> s(fs.begin(), fs.end());
    dgridsd(xyPositions.getStorage(del),
	    datStorage,
	    &s[0],
	    &s[1],
	    flags.getStorage(del),
	    rowFlags.getStorage(del),
	    &s[2],
	    &row,
	    griddedData.getStorage(del),
	    &nx,
	    &ny,
	    &npol,
	    &nchan,
	    &convSupport,
	    &convSampling,
	    convFunc.getStorage(del),
	    chanMap.getStorage(del),
	    polMap.getStorage(del));

    data.putStorage(datStorage, isCopy);
  }
  interpolateFrequencyFromgrid(vb, data, FTMachine::MODEL);
}

// Finalize : optionally normalize by weight image
ImageInterface<Complex>& SDGrid::getImage(Matrix<float>& weights,
					  bool normalize)
{
  AlwaysAssert(lattice, AipsError);
  AlwaysAssert(image, AipsError);

  logIO() << LogOrigin("SDGrid", "getImage") << LogIO::NORMAL;

  weights.resize(sumWeight.shape());

  convertArray(weights,sumWeight);

  // If the weights are all zero then we cannot normalize
  // otherwise we don't care.
  if(normalize) {
    if(max(weights)==0.0) {
      logIO() << LogIO::SEVERE << "No useful data in SDGrid: weights all zero"
	      << LogIO::POST;
    }
    lattice->copyData((LatticeExpr<Complex>)(iif((*wLattice<=0.0), 0.0,
						 (*lattice)/(*wLattice))));
  }
  
  if(!isTiled) {
    // Now find the SubLattice corresponding to the image
    IPosition gridShape(4, nx, ny, npol, nchan);
    IPosition blc(4, (nx-image->shape()(0)+(nx%2==0))/2,
		  (ny-image->shape()(1)+(ny%2==0))/2, 0, 0);
    IPosition stride(4, 1);
    IPosition trc(blc+image->shape()-stride);
    LCBox gridBox(blc, trc, gridShape);
    SubLattice<Complex> gridSub(*arrayLattice, gridBox); 
    
    // Do the copy
    image->copyData(gridSub);
  }
  return *image;
}

// Return weights image
void SDGrid::getWeightImage(ImageInterface<float>& weightImage, Matrix<float>& weights)
{
  AlwaysAssert(lattice, AipsError);
  AlwaysAssert(image, AipsError);

  logIO() << LogOrigin("SDGrid", "getWeightImage") << LogIO::NORMAL;

  weights.resize(sumWeight.shape());
  convertArray(weights,sumWeight);

  weightImage.copyData(*wArrayLattice);
}

void SDGrid::ok() {
  AlwaysAssert(image, AipsError);
}

// Get the index into the pointing table for this time. Note that the 
// in the pointing table, TIME specifies the beginning of the spanned
// time range, whereas for the main table, TIME is the centroid.
// Note that the behavior for multiple matches is not specified! i.e.
// if there are multiple matches, the index returned depends on the
// history of previous matches. It is deterministic but not obvious.
// One could cure this by searching but it would be considerably
// costlier.
int SDGrid::getIndex(const ROMSPointingColumns& mspc, const double& time,
		     const double& interval) {
  int start=lastIndex_p;
  // Search forwards
  int nrows=mspc.time().nrow();
  for (int i=start;i<nrows;i++) {
    double midpoint = mspc.time()(i); // time in POINTING table is midpoint
    // If the interval in the pointing table is negative, use the last
    // entry. Note that this may be invalid (-1) but in that case 
    // the calling routine will generate an error
    if(mspc.interval()(i)<0.0) {
      return lastIndex_p;
    }
    // Pointing table interval is specified so we have to do a match
    else {
      // Is the midpoint of this pointing table entry within the specified
      // tolerance of the main table entry?
      //if(abs(midpoint-time) < (mspc.interval()(i)/2.0)) {
      if(abs(midpoint-time) <= (mspc.interval()(i)/2.0)) {
      	lastIndex_p=i;
	return i;
      }
    }
  }
  // Search backwards
  for (int i=start;i>=0;i--) {
    double midpoint = mspc.time()(i); // time in POINTING table is midpoint
    if(mspc.interval()(i)<0.0) {
      return lastIndex_p;
    }
    // Pointing table interval is specified so we have to do a match
    else {
      // Is the midpoint of this pointing table entry within the specified
      // tolerance of the main table entry?
      //if(abs(midpoint-time) < (mspc.interval()(i)/2.0)) {
      if(abs(midpoint-time) <= (mspc.interval()(i)/2.0)) {
	lastIndex_p=i;
	return i;
      }
    }
  }
  // No match!
  return -1;
}

bool SDGrid::getXYPos(const VisBuffer& vb, int row) {

  bool dointerp;
  const ROMSPointingColumns& act_mspc=vb.msColumns().pointing();
  unsigned int pointIndex=getIndex(act_mspc, vb.time()(row), vb.timeInterval()(row));
  if((pointIndex<0)||(pointIndex>=act_mspc.time().nrow())) {
    ostringstream o;
    o << "Failed to find pointing information for time " <<
      MVTime(vb.time()(row)/86400.0) << ": Omitting this point";
    logIO_p << LogIO::DEBUGGING << o.str() << LogIO::POST;
    //    logIO_p << String(o) << LogIO::POST;
    return false;
  }

  dointerp = false;
  if (vb.timeInterval()(row)<act_mspc.interval()(pointIndex)) {
     dointerp=true;
  }
  MEpoch epoch(Quantity(vb.time()(row), "s"));
  if(!pointingToImage) {
    // Set the frame 
    MPosition nullPos;
    mFrame_p=MeasFrame(epoch, FTMachine::mLocation_p);
    if(dointerp) {
       worldPosMeas=directionMeas(act_mspc, pointIndex, vb.time()(row));
    }
    else {
       worldPosMeas=directionMeas(act_mspc, pointIndex);
    }

    //worldPosMeas=directionMeas(act_mspc, pointIndex);
    // Make a machine to convert from the worldPosMeas to the output
    // Direction Measure type for the relevant frame
    MDirection::Ref outRef(directionCoord.directionType(), mFrame_p);
    pointingToImage = new MDirection::Convert(worldPosMeas, outRef);
					      
    if(!pointingToImage) {
      logIO_p << "Cannot make direction conversion machine" << LogIO::EXCEPTION;
    }
  }
  else {
    mFrame_p.resetEpoch(epoch);
    mFrame_p.resetPosition(FTMachine::mLocation_p);
  }
  if(dointerp) {
    worldPosMeas=(*pointingToImage)(directionMeas(act_mspc, pointIndex, vb.time()(row)));
    MDirection newdir = directionMeas(act_mspc, pointIndex, vb.time()(row));
    Vector<double> newdirv = newdir.getAngle("rad").getValue();
    //cerr<<"dir0="<<newdirv(0)<<endl;
   
    //fprintf(pfile,"%.8f %.8f \n", newdirv(0), newdirv(1));
    //printf("%lf %lf \n", newdirv(0), newdirv(1));
  }
  else {
    worldPosMeas=(*pointingToImage)(directionMeas(act_mspc, pointIndex));
  }
  bool result=directionCoord.toPixel(xyPos, worldPosMeas);
  


  if(!result) {
    logIO_p << "Failed to find a pixel for pointing direction of " 
	    << MVTime(worldPosMeas.getValue().getLong("rad")).string(MVTime::TIME) << ", " << MVAngle(worldPosMeas.getValue().getLat("rad")).string(MVAngle::ANGLE) << LogIO::WARN << LogIO::POST;
    return false;
  }

  if((pointingDirCol_p=="SOURCE_OFFSET") ||
     (pointingDirCol_p=="POINTING_OFFSET")){
    //there is no sense to track in offset coordinates...hopefully the 
    //user set the image coords right  
    fixMovingSource_p=false;
  }
  if(fixMovingSource_p){
    if(xyPosMovingOrig_p.nelements() <2){
      directionCoord.toPixel(xyPosMovingOrig_p, firstMovingDir_p);
    }
    //via HADEC or AZEL for parallax of near sources
    MDirection::Ref outref1(MDirection::AZEL, mFrame_p);
    MDirection tmphadec=MDirection::Convert(movingDir_p, outref1)();
    MDirection actSourceDir=(*pointingToImage)(tmphadec);
    Vector<double> actPix;
    directionCoord.toPixel(actPix, actSourceDir);

    //cout << row << " scan " << vb.scan()(row) << "xyPos " << xyPos << " xyposmovorig " << xyPosMovingOrig_p << " actPix " << actPix << endl; 

    xyPos=xyPos+xyPosMovingOrig_p-actPix;

  }


  return result;

  // Convert to pixel coordinates
}

  MDirection SDGrid::directionMeas(const ROMSPointingColumns& mspc, const int& index){
    if(pointingDirCol_p=="TARGET")
      return mspc.targetMeas(index);
    else if(pointingDirCol_p=="POINTING_OFFSET"){
      if(!mspc.pointingOffsetMeasCol().isNull())
	return mspc.pointingOffsetMeas(index);
      cerr << "No PONTING_OFFSET column in POINTING table" << endl; 
    }
    else if(pointingDirCol_p=="SOURCE_OFFSET"){
      if(!mspc.sourceOffsetMeasCol().isNull())
	return mspc.sourceOffsetMeas(index);
      cerr << "No SOURCE_OFFSET column in POINTING table" << endl; 
    }
    else if(pointingDirCol_p=="ENCODER"){
      if(!mspc.encoderMeas().isNull())
	return mspc.encoderMeas()(index);
      cerr << "No ENCODER column in POINTING table" << endl; 
    }

    //default  return this
    return mspc.directionMeas(index);


  }

  // for the cases, interpolation of the pointing direction requires 
  // when data sampling rate higher than the pointing data recording 
  // (e.g. fast OTF)
  MDirection SDGrid::directionMeas(const ROMSPointingColumns& mspc, const int& index, const double& time){
    int index1, index2;
    if(time < mspc.time()(index)) {
      if(index > 0) {
         index1 = index-1;
         index2 = index;
      }
      else if(index==0){
         index1 = index;
         index2 = index+1;
      }
    }
    else {
      if(index < (mspc.nrow()-1)) {
        index1 = index;
        index2 = index+1;
      }
      else if(index == (mspc.nrow()-1) || (mspc.time()(index)-mspc.time()(index+1))>2*mspc.interval()(index)) {
        index1 = index-1;
        index2 = index;
      }
    }
    return interpolateDirectionMeas(mspc, time, index, index1, index2);
  }

  MDirection SDGrid::interpolateDirectionMeas(const ROMSPointingColumns& mspc, const double& time, const int& index, const int& indx1, const int& indx2){
    Vector<double> dir1,dir2;
    Vector<double> newdir(2),scanRate(2);
    double dLon, dLat;
    double ftime,ftime2,ftime1,dtime;
    MDirection newDirMeas;
    MDirection::Ref rf;
    bool isfirstRefPt;

    if (indx1 == index) {
      isfirstRefPt = true;
    }
    else {
      isfirstRefPt = false;
    }
    if(pointingDirCol_p=="TARGET"){
      dir1 = mspc.targetMeas(indx1).getAngle("rad").getValue();
      dir2 = mspc.targetMeas(indx2).getAngle("rad").getValue();
    }
    else if(pointingDirCol_p=="POINTING_OFFSET"){
      if(!mspc.pointingOffsetMeasCol().isNull()){
        dir1 = mspc.pointingOffsetMeas(indx1).getAngle("rad").getValue();
        dir2 = mspc.pointingOffsetMeas(indx2).getAngle("rad").getValue();
      }
      else { 
        cerr << "No PONTING_OFFSET column in POINTING table" << endl;
      }
    }
    else if(pointingDirCol_p=="SOURCE_OFFSET"){
      if(!mspc.sourceOffsetMeasCol().isNull()){
        dir1 = mspc.sourceOffsetMeas(indx1).getAngle("rad").getValue();
        dir2 = mspc.sourceOffsetMeas(indx2).getAngle("rad").getValue();
      }
      else {
        cerr << "No SOURCE_OFFSET column in POINTING table" << endl;
      }
    }
    else if(pointingDirCol_p=="ENCODER"){
      if(!mspc.encoderMeas().isNull()){
        dir1 = mspc.encoderMeas()(indx1).getAngle("rad").getValue();
        dir2 = mspc.encoderMeas()(indx2).getAngle("rad").getValue();
      }
      else {
        cerr << "No ENCODER column in POINTING table" << endl;
      }
    }
    else {
      dir1 = mspc.directionMeas(indx1).getAngle("rad").getValue();
      dir2 = mspc.directionMeas(indx2).getAngle("rad").getValue();
    }
    dLon=dir2(0)-dir1(0);
    dLat=dir2(1)-dir1(1);
    ftime=floor(mspc.time()(indx1));
    ftime2=mspc.time()(indx2)-ftime;
    ftime1=mspc.time()(indx1)-ftime;
    dtime=ftime2-ftime1;
    scanRate(0) = dLon/dtime;
    scanRate(1) = dLat/dtime;
    //scanRate(0) = dir2(0)/dtime-dir1(0)/dtime;
    //scanRate(1) = dir2(1)/dtime-dir1(1)/dtime;
    //Double delT = mspc.time()(index)-time;
    //cerr<<"index="<<index<<" dLat="<<dLat<<" dtime="<<dtime<<" delT="<< delT<<endl;
    //cerr<<"deldirlat="<<scanRate(1)*fabs(delT)<<endl;
    if (isfirstRefPt) {
      newdir(0) = dir1(0)+scanRate(0)*fabs(mspc.time()(index)-time);
      newdir(1) = dir1(1)+scanRate(1)*fabs(mspc.time()(index)-time);
      rf = mspc.directionMeas(indx1).getRef();
    }
    else {
      newdir(0) = dir2(0)-scanRate(0)*fabs(mspc.time()(index)-time);
      newdir(1) = dir2(1)-scanRate(1)*fabs(mspc.time()(index)-time);
      rf = mspc.directionMeas(indx2).getRef();
    }
    //default  return this
    Quantity rDirLon(newdir(0),"rad");
    Quantity rDirLat(newdir(1),"rad");
    newDirMeas = MDirection(rDirLon, rDirLat, rf);
    //cerr<<"newDirMeas rf="<<newDirMeas.getRefString()<<endl;
    //return mspc.directionMeas(index);
    return newDirMeas;
  }

} //#End casa namespace
