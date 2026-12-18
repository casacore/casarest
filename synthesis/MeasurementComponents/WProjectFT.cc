//# WProjectFT.cc: Implementation of WProjectFT class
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
#include <numbers>
#include <string>
#include <casacore/casa/Quanta/UnitMap.h>
#include <casacore/casa/Quanta/MVTime.h>
#include <casacore/casa/Quanta/UnitVal.h>
#include <memory>
#include <casacore/measures/Measures/Stokes.h>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>
#include <casacore/coordinates/Coordinates/SpectralCoordinate.h>
#include <casacore/coordinates/Coordinates/StokesCoordinate.h>
#include <casacore/coordinates/Coordinates/Projection.h>
#include <casacore/ms/MeasurementSets/MSColumns.h>
#include <casacore/casa/BasicSL/Constants.h>
#include <casacore/scimath/Mathematics/FFTServer.h>
#include <synthesis/MeasurementComponents/WProjectFT.h>
#include <synthesis/MeasurementComponents/WPConvFunc.h>
#include <casacore/scimath/Mathematics/RigidVector.h>
#include <msvis/MSVis/StokesVector.h>
#include <synthesis/MeasurementEquations/StokesImageUtil.h>
#include <msvis/MSVis/VisBuffer.h>
#include <msvis/MSVis/VisSet.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/casa/Containers/Block.h>
#include <casacore/casa/Containers/Record.h>
#include <casacore/casa/Arrays/ArrayLogical.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/MaskedArray.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/Slice.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Cube.h>
#include <casacore/casa/Arrays/MatrixIter.h>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/iostream.h>
#include <casacore/casa/iomanip.h>
#include <casacore/lattices/Lattices/ArrayLattice.h>
#include <casacore/lattices/Lattices/SubLattice.h>
#include <casacore/lattices/Lattices/LatticeCache.h>
#if defined(casacore)
#include <casacore/lattices/LRegions/LCBox.h>
#include <casacore/lattices/LEL/LatticeExpr.h>
#include <casacore/lattices/LatticeMath/LatticeFFT.h>
#else
#include <casacore/lattices/LRegions/LCBox.h>
#include <casacore/lattices/LEL/LatticeExpr.h>
#include <casacore/lattices/LatticeMath/LatticeFFT.h>
#endif
#include <casacore/lattices/Lattices/LatticeIterator.h>
#include <casacore/lattices/Lattices/LatticeStepper.h>
#include <casacore/casa/Utilities/CompositeNumber.h>
#include <casacore/casa/OS/Timer.h>
#include <casacore/casa/OS/HostInfo.h>
#include <casacore/casa/sstream.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

WProjectFT::WProjectFT( int nWPlanes, long icachesize, int itilesize,
			bool usezero, bool useDoublePrec)
  : FTMachine(), padding_p(1.0), nWPlanes_p(nWPlanes),
    imageCache(0), cachesize(icachesize), tilesize(itilesize),
    gridder(0), isTiled(false),
    maxAbsData(0.0), centerLoc(IPosition(4,0)), offsetLoc(IPosition(4,0)),
    pointingToImage(0), usezero_p(usezero), 
    machineName_p("WProjectFT")
{
  convSize=0;
  tangentSpecified_p=false;
  lastIndex_p=0;
  useDoubleGrid_p=useDoublePrec;
  wpConvFunc_p = std::make_shared<WPConvFunc>();

}
WProjectFT::WProjectFT(int nWPlanes,
		       MPosition mLocation, 
		       long icachesize, int itilesize,
		       bool usezero, float padding, bool useDoublePrec)
  : FTMachine(), padding_p(padding), nWPlanes_p(nWPlanes),
    imageCache(0), cachesize(icachesize), tilesize(itilesize),
    gridder(0), isTiled(false),
    maxAbsData(0.0), centerLoc(IPosition(4,0)), offsetLoc(IPosition(4,0)),
    pointingToImage(0), usezero_p(usezero),  
    machineName_p("WProjectFT")
{
  convSize=0;
  savedWScale_p=0.0;
  tangentSpecified_p=false;
  mLocation_p=mLocation;
  lastIndex_p=0;
  wpConvFunc_p = std::make_shared<WPConvFunc>();
  useDoubleGrid_p=useDoublePrec;
}
WProjectFT::WProjectFT(
		       int nWPlanes, MDirection mTangent,
		       MPosition mLocation, 
		       long icachesize, int itilesize,
		       bool usezero, float padding, bool useDoublePrec)
  : FTMachine(), padding_p(padding), nWPlanes_p(nWPlanes),
    imageCache(0), cachesize(icachesize), tilesize(itilesize),
    gridder(0), isTiled(false),
    maxAbsData(0.0), centerLoc(IPosition(4,0)), offsetLoc(IPosition(4,0)),
    pointingToImage(0), usezero_p(usezero), 
    machineName_p("WProjectFT")
{
  convSize=0;
  savedWScale_p=0.0;
  mTangent_p=mTangent;
  tangentSpecified_p=true;
  mLocation_p=mLocation;
  lastIndex_p=0;
  wpConvFunc_p = std::make_shared<WPConvFunc>();
  useDoubleGrid_p=useDoublePrec;
}

WProjectFT::WProjectFT(const RecordInterface& stateRec)
  : FTMachine(),machineName_p("WProjectFT")
{
  // Construct from the input state record
  std::string error;
  if (!fromRecord(error, stateRec)) {
    throw (AipsError("Failed to create WProjectFT: " + error));
  };
}
//---------------------------------------------------------------------- 
WProjectFT& WProjectFT::operator=(const WProjectFT& other)
{
  if(this!=&other) {
    //Do the base parameters
    FTMachine::operator=(other);
    
    
    padding_p=other.padding_p;
    nWPlanes_p=other.nWPlanes_p;
    imageCache=other.imageCache;
    cachesize=other.cachesize;
    tilesize=other.tilesize;
    if(other.gridder==0)
      gridder=0;
    else{
      uvScale.resize();
      uvOffset.resize();
      uvScale=other.uvScale;
      uvOffset=other.uvOffset;
      gridder = new ConvolveGridder<double, Complex>(IPosition(2, nx, ny),
						     uvScale, uvOffset,
						     "SF");
    }

    isTiled=other.isTiled;
    //lattice=other.lattice;
    //arrayLattice=other.arrayLattice;
    lattice=0;
    arrayLattice=0;

    maxAbsData=other.maxAbsData;
    centerLoc=other.centerLoc;
    offsetLoc=other.offsetLoc;
    pointingToImage=other.pointingToImage;
    usezero_p=other.usezero_p;
    machineName_p=other.machineName_p;
    wpConvFunc_p=other.wpConvFunc_p;
  };
  return *this;
};

//----------------------------------------------------------------------
WProjectFT::WProjectFT(const WProjectFT& other) :machineName_p("WProjectFT")
{
  operator=(other);
}

//----------------------------------------------------------------------
void WProjectFT::init() {
  if((padding_p*padding_p*image->shape().product())>cachesize) {
    isTiled=true;
    nx    = image->shape()(0);
    ny    = image->shape()(1);
    npol  = image->shape()(2);
    nchan = image->shape()(3);
  }
  else {
    // We are padding.
    isTiled=false;
    CompositeNumber cn(static_cast<unsigned int>(image->shape()(0)*2));
    nx    = cn.nextLargerEven(int(padding_p*float(image->shape()(0))-0.5));
    ny    = cn.nextLargerEven(int(padding_p*float(image->shape()(1))-0.5));
    npol  = image->shape()(2);
    nchan = image->shape()(3);
  }
  
  //  if(image->shape().product()>cachesize) {
  //   isTiled=True;
  // }
  // else {
  // isTiled=False;
  // }
  //The Tiled version need some fixing: sof or now
  isTiled=false;

 
  sumWeight.resize(npol, nchan);
  
  wConvSize=max(1, nWPlanes_p);
  convSupport.resize(wConvSize);
  convSupport=0;

  uvScale.resize(3);
  uvScale=0.0;
  uvScale(0)=float(nx)*image->coordinates().increment()(0);
  uvScale(1)=float(ny)*image->coordinates().increment()(1);
  if(savedWScale_p==0.0){
    uvScale(2)=float(wConvSize)*abs(image->coordinates().increment()(0));
  }
  else{
    uvScale(2)=savedWScale_p;
  }
  uvOffset.resize(3);
  uvOffset(0)=nx/2;
  uvOffset(1)=ny/2;
  uvOffset(2)=0;
  
  

  if(gridder) delete gridder; gridder=0;
  gridder = new ConvolveGridder<double, Complex>(IPosition(2, nx, ny),
						 uvScale, uvOffset,
						 "SF");

  // Set up image cache needed for gridding. 
  if(imageCache) delete imageCache; imageCache=0;
  
  // The tile size should be large enough that the
  // extended convolution function can fit easily
  if(isTiled) {
    float tileOverlap=0.5;
    tilesize=min(256,tilesize);
    IPosition tileShape=IPosition(4,tilesize,tilesize,npol,nchan);
    Vector<float> tileOverlapVec(4);
    tileOverlapVec=0.0;
    tileOverlapVec(0)=tileOverlap;
    tileOverlapVec(1)=tileOverlap;
    int tmpCacheVal=static_cast<int>(cachesize);
    imageCache=new LatticeCache <Complex> (*image, tmpCacheVal, tileShape, 
					   tileOverlapVec,
					   (tileOverlap>0.0));
    
  }
}

// This is nasty, we should use CountedPointers here.
WProjectFT::~WProjectFT() {
  if(imageCache) delete imageCache; imageCache=0;
  if(gridder) delete gridder; gridder=0;
  /*
  if(arrayLattice) delete arrayLattice; arrayLattice=0;
  
  Int numofmodels=convFunctions_p.nelements();
  for (Int k=0; k< numofmodels; ++k){
    delete convFunctions_p[k];
    delete convSupportBlock_p[k];

  }
  */
  // convFuctions_p.resize();
  //  convSupportBlock_p.resize();

}


void WProjectFT::setConvFunc(std::shared_ptr<WPConvFunc>& pbconvFunc){

  wpConvFunc_p=pbconvFunc;
}
std::shared_ptr<WPConvFunc>& WProjectFT::getConvFunc(){

  return wpConvFunc_p;
}

void WProjectFT::findConvFunction(const ImageInterface<Complex>& image,
				const VisBuffer& vb) {
  




  wpConvFunc_p->findConvFunction(image, vb, wConvSize, uvScale, uvOffset,
				 padding_p,
				 convSampling, 
				 convFunc, convSize, convSupport, 
				 savedWScale_p); 

  uvScale(2)=savedWScale_p;

  
  
}

void WProjectFT::initializeToVis(ImageInterface<Complex>& iimage,
			       const VisBuffer& vb)
{
  image=&iimage;
  
  ok();
  
  //   if(convSize==0) {
  init();
  // }
  findConvFunction(*image, vb);

  
  // Initialize the maps for polarization and channel. These maps
  // translate visibility indices into image indices
  initMaps(vb);
  
  //  nx    = image->shape()(0);
  //  ny    = image->shape()(1);
  //  npol  = image->shape()(2);
  //  nchan = image->shape()(3);

  if(image->shape().product()>cachesize) {
    isTiled=true;
  }
  else {
    isTiled=false;
  }

  isTiled=false;
  // If we are memory-based then read the image in and create an
  // ArrayLattice otherwise just use the PagedImage
  if(isTiled) {
    lattice=std::shared_ptr<Lattice<Complex> > (image, [](auto*) {});
  }
  else {
    IPosition gridShape(4, nx, ny, npol, nchan);
    griddedData.resize(gridShape);
    griddedData=Complex(0.0);
    
    IPosition stride(4, 1);
    IPosition blc(4, (nx-image->shape()(0)+(nx%2==0))/2,
		  (ny-image->shape()(1)+(ny%2==0))/2, 0, 0);
    IPosition trc(blc+image->shape()-stride);
    
    IPosition start(4, 0);
    griddedData(blc, trc) = image->getSlice(start, image->shape());
    
    //if(arrayLattice) delete arrayLattice; arrayLattice=0;
    arrayLattice = std::make_shared<ArrayLattice<Complex>>(griddedData);
    lattice=arrayLattice;
  }
  
  //AlwaysAssert(lattice, AipsError);
  
  logIO() << LogIO::DEBUGGING << "Starting FFT of image" << LogIO::POST;
  
  int npixCorr=max(nx,ny);
  Vector<float> sincConv(npixCorr);
  for (int ix=0;ix<npixCorr;ix++) {
    float x=std::numbers::pi*float(ix-npixCorr/2)/(float(npixCorr)*float(convSampling));
    if(ix==npixCorr/2) {
      sincConv(ix)=1.0;
    }
    else {
      sincConv(ix)=sin(x)/x;
    }
  }


  Vector<Complex> correction(nx);
  correction=Complex(1.0, 0.0);
  // Do the Grid-correction
  IPosition cursorShape(4, nx, 1, 1, 1);
  IPosition axisPath(4, 0, 1, 2, 3);
  LatticeStepper lsx(lattice->shape(), cursorShape, axisPath);
  LatticeIterator<Complex> lix(*lattice, lsx);
  for(lix.reset();!lix.atEnd();lix++) {
    int iy=lix.position()(1);
    gridder->correctX1D(correction,iy);
    for (int ix=0;ix<nx;ix++) {
      correction(ix)/=(sincConv(ix)*sincConv(iy));
    }
    lix.rwVectorCursor()/=correction;
  }

  // Now do the FFT2D in place
  LatticeFFT::cfft2d(*lattice);
  
  logIO() << LogIO::DEBUGGING << "Finished FFT" << LogIO::POST;
  
}



void WProjectFT::finalizeToVis()
{
  if(isTiled) {
    
    logIO() << LogOrigin("WProjectFT", "finalizeToVis")  << LogIO::NORMAL;
    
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
void WProjectFT::initializeToSky(ImageInterface<Complex>& iimage,
			       Matrix<float>& weight,
			       const VisBuffer& vb)
{
  // image always points to the image
  image=&iimage;
  
  //  if(convSize==0) {
  init();
  //  }
  findConvFunction(*image, vb);
  
  
  // Initialize the maps for polarization and channel. These maps
  // translate visibility indices into image indices
  initMaps(vb);
  
  //  nx    = image->shape()(0);
  //  ny    = image->shape()(1);
  //  npol  = image->shape()(2);
  //  nchan = image->shape()(3);

  //  if(image->shape().product()>cachesize) {
  //  isTiled=True;
  // }
  // else {
  //  isTiled=False;
  // }
  isTiled=false;
  sumWeight=0.0;
  weight.resize(sumWeight.shape());
  weight=0.0;
  
  // Initialize for in memory or to disk gridding. lattice will
  // point to the appropriate Lattice, either the ArrayLattice for
  // in memory gridding or to the image for to disk gridding.
  if(isTiled) {
    imageCache->flush();
    image->set(Complex(0.0));
    lattice=std::shared_ptr<Lattice<Complex> > (image, [](auto*) {});
  }
  else {
    IPosition gridShape(4, nx, ny, npol, nchan);
    griddedData.resize(gridShape);
    griddedData=Complex(0.0);
    if(useDoubleGrid_p){
      griddedData2.resize(gridShape);
      griddedData2=DComplex(0.0);
    }
    //if(arrayLattice) delete arrayLattice; arrayLattice=0;
    arrayLattice = std::make_shared<ArrayLattice<Complex>>(griddedData);
    lattice=arrayLattice;
  }
  //AlwaysAssert(lattice, AipsError);
  
}

void WProjectFT::finalizeToSky()
{
  
  // Now we flush the cache and report statistics
  // For memory based, we don't write anything out yet.
  if(isTiled) {
    logIO() << LogOrigin("WProjectFT", "finalizeToSky")  << LogIO::NORMAL;
    
    AlwaysAssert(image, AipsError);
    AlwaysAssert(imageCache, AipsError);
    imageCache->flush();
    ostringstream o;
    imageCache->showCacheStatistics(o);
    logIO() << o.str() << LogIO::POST;
  }
  if(pointingToImage) delete pointingToImage; pointingToImage=0;
}

Array<Complex>* WProjectFT::getDataPointer(const IPosition& centerLoc2D,
					 bool readonly) {
  Array<Complex>* result;
  // Is tiled: get tiles and set up offsets
  centerLoc(0)=centerLoc2D(0);
  centerLoc(1)=centerLoc2D(1);
  result=&imageCache->tile(offsetLoc, centerLoc, readonly);
  gridder->setOffset(IPosition(2, offsetLoc(0), offsetLoc(1)));
  return result;
}

#define NEED_UNDERSCORES
#if defined(NEED_UNDERSCORES)
#define gwgrid gwgrid_
#define gwproj gwproj_
#define dwproj dwproj_
#endif

extern "C" { 
  //Double precision gridding
  void gwgrid(const double*,
	      double*,
	      const Complex*,
	      int*,
	      int*,
	      int*,
	      const int*,
	      const int*,
	      const float*,
	      int*,
	      int*,
	      double*,
	      double*,
	      DComplex*,
	      int*,
	      int*,
	      int *,
	      int *,
	      const double*,
	      const double*,
	      int*,
	      int*,
	      int*,
	      int*,
	      const Complex*,
	      int*,
	      int*,
	      double*);
  //Single precision gridding
  void gwproj(const double*,
	      double*,
	      const Complex*,
	      int*,
	      int*,
	      int*,
	      const int*,
	      const int*,
	      const float*,
	      int*,
	      int*,
	      double*,
	      double*,
	      Complex*,
	      int*,
	      int*,
	      int *,
	      int *,
	      const double*,
	      const double*,
	      int*,
	      int*,
	      int*,
	      int*,
	      const Complex*,
	      int*,
	      int*,
	      double*);
  void dwproj(const double*,
	      double*,
	      Complex*,
	      int*,
	      int*,
	      const int*,
	      const int*,
	      int*,
	      int*,
	      double*,
	      double*,
	      const Complex*,
	      int*,
	      int*,
	      int *,
	      int *,
	      const double*,
	      const double*,
	      int*,
	      int*,
	      int*,
	      int*,
	      const Complex*,
	      int*,
	      int*);
}
void WProjectFT::put(const VisBuffer& vb, int row, bool dopsf,
		     FTMachine::Type type)
{
  

   //Check if ms has changed then cache new spw and chan selection
  if(vb.newMS())
    matchAllSpwChans(vb);
  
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
  
  // Get the uvws in a form that Fortran can use and do that
  // necessary phase rotation. On a Pentium Pro 200 MHz
  // when null, this step takes about 50us per uvw point. This
  // is just barely noticeable for Stokes I continuum and
  // irrelevant for other cases.
  Matrix<double> uvw(3, vb.uvw().nelements());
  uvw=0.0;
  Vector<double> dphase(vb.uvw().nelements());
  dphase=0.0;
  //NEGATING to correct for an image inversion problem
  for (int i=startRow;i<=endRow;i++) {
    for (int idim=0;idim<2;idim++) uvw(idim,i)=-vb.uvw()(i)(idim);
    uvw(2,i)=vb.uvw()(i)(2);
  }
  
  rotateUVW(uvw, dphase, vb);
  refocus(uvw, vb.antenna1(), vb.antenna2(), dphase, vb);

  // This is the convention for dphase ....hmmm why ?
  // dphase*=-1.0;

  
  // Take care of translation of Bools to Integer
  int idopsf=0;
  if(dopsf) idopsf=1;
  
  Vector<int> rowFlags(vb.nRow());
  rowFlags=0;
  rowFlags(vb.flagRow())=true;
  if(!usezero_p) {
    for (int rownr=startRow; rownr<=endRow; rownr++) {
      if(vb.antenna1()(rownr)==vb.antenna2()(rownr)) rowFlags(rownr)=1;
    }
  }
  
  
  bool del;
  bool uvwcopy;
  const double *uvwstor=uvw.getStorage(uvwcopy);
  bool gridcopy;
  bool convcopy;
  const Complex *convstor=convFunc.getStorage(convcopy);
  Vector<int> s(flags.shape().nelements());
  convertArray(s, flags.shape().asVector());
  if(!useDoubleGrid_p){
    Complex *gridstor=griddedData.getStorage(gridcopy);
    gwproj(uvwstor,
	   dphase.getStorage(del),
	   datStorage,
	   &s[0],
	   &s[1],
	   &idopsf,
	   flags.getStorage(del),
	   rowFlags.getStorage(del),
	   wgtStorage,
	   &s[2],
	   &row,
	   uvScale.getStorage(del),
	   uvOffset.getStorage(del),
	   gridstor,
	   &nx,
	   &ny,
	   &npol,
	   &nchan,
	   interpVisFreq_p.getStorage(del),
	   &C::c,
	   convSupport.getStorage(del),
	   &convSize,
	   &convSampling,
	   &wConvSize,
	   convstor,
	   chanMap.getStorage(del),
	   polMap.getStorage(del),
	   sumWeight.getStorage(del));
    
    griddedData.putStorage(gridstor, gridcopy);
    
  }
  else{
    DComplex *gridstor=griddedData2.getStorage(gridcopy);
    gwgrid(uvwstor,
	   dphase.getStorage(del),
	   datStorage,
	   &s(0),
	   &s(1),
	   &idopsf,
	   flags.getStorage(del),
	   rowFlags.getStorage(del),
	   wgtStorage,
	   &s(2),
	   &row,
	   uvScale.getStorage(del),
	   uvOffset.getStorage(del),
	   gridstor,
	   &nx,
	   &ny,
	   &npol,
	   &nchan,
	   interpVisFreq_p.getStorage(del),
	   &C::c,
	   convSupport.getStorage(del),
	   &convSize,
	   &convSampling,
	   &wConvSize,
	   convstor,
	   chanMap.getStorage(del),
	   polMap.getStorage(del),
	   sumWeight.getStorage(del));
    griddedData2.putStorage(gridstor, gridcopy);
  }
  uvw.freeStorage(uvwstor, uvwcopy);
  convFunc.freeStorage(convstor, convcopy);
  
  if(!dopsf)
    data.freeStorage(datStorage, isCopy);
  elWeight.freeStorage(wgtStorage,iswgtCopy);
}

void WProjectFT::get(VisBuffer& vb, int row)
{
  

  // If row is -1 then we pass through all rows
  int startRow, endRow, nRow;
  if (row==-1) {
    nRow=vb.nRow();
    startRow=0;
    endRow=nRow-1;
    //vb.modelVisCube()=Complex(0.0,0.0);
  } else {
    nRow=1;
    startRow=row;
    endRow=row;
    //vb.modelVisCube().xyPlane(row)=Complex(0.0,0.0);
  }
  
  // Get the uvws in a form that Fortran can use
  Matrix<double> uvw(3, vb.uvw().nelements());
  uvw=0.0;
  Vector<double> dphase(vb.uvw().nelements());
  dphase=0.0;
  //NEGATING to correct for an image inversion problem
  for (int i=startRow;i<=endRow;i++) {
    for (int idim=0;idim<2;idim++) uvw(idim,i)=-vb.uvw()(i)(idim);
    uvw(2,i)=vb.uvw()(i)(2);
  }
  
  rotateUVW(uvw, dphase, vb);
  refocus(uvw, vb.antenna1(), vb.antenna2(), dphase, vb);

  // This is the convention for dphase
  // dphase*=-1.0;
 
  
  //Check if ms has changed then cache new spw and chan selection
  if(vb.newMS())
    matchAllSpwChans(vb);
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

  Vector<int> rowFlags(vb.nRow());
  rowFlags=0;
  rowFlags(vb.flagRow())=true;
  if(!usezero_p) {
    for (int rownr=startRow; rownr<=endRow; rownr++) {
      if(vb.antenna1()(rownr)==vb.antenna2()(rownr)) rowFlags(rownr)=1;
    }
  }
  

  bool del;
  bool uvwcopy;
  const double *uvwstor=uvw.getStorage(uvwcopy);
  bool gridcopy;
  const Complex *gridstor=griddedData.getStorage(gridcopy);
  bool convcopy;
  const Complex *convstor=convFunc.getStorage(convcopy);
  Vector<int> s(data.shape().nelements());
  convertArray(s,data.shape().asVector());
  dwproj(uvwstor,
	 dphase.getStorage(del),
	 datStorage,
	 &s[0],
	 &s[1],
	 flags.getStorage(del),
	 rowFlags.getStorage(del),
	 &s[2],
	 &row,
	 uvScale.getStorage(del),
	 uvOffset.getStorage(del),
	 gridstor,
	 &nx,
	 &ny,
	 &npol,
	 &nchan,
	 interpVisFreq_p.getStorage(del),
	 &C::c,
	 convSupport.getStorage(del),
	 &convSize,
	 &convSampling,
	 &wConvSize,
	 convstor,
	 chanMap.getStorage(del),
	 polMap.getStorage(del));
  data.putStorage(datStorage, isCopy);
  uvw.freeStorage(uvwstor, uvwcopy);
  griddedData.freeStorage(gridstor, gridcopy);
  convFunc.freeStorage(convstor, convcopy);
  

  interpolateFrequencyFromgrid(vb, data, FTMachine::MODEL);
}



// Finalize the FFT to the Sky. Here we actually do the FFT and
// return the resulting image
ImageInterface<Complex>& WProjectFT::getImage(Matrix<float>& weights,
					      bool normalize)
{
  //AlwaysAssert(lattice, AipsError);
  AlwaysAssert(image, AipsError);
  
  logIO() << LogOrigin("WProjectFT", "getImage") << LogIO::NORMAL;
  
  weights.resize(sumWeight.shape());
  
  convertArray(weights, sumWeight);
  
  // If the weights are all zero then we cannot normalize
  // otherwise we don't care.
  if(max(weights)==0.0) {
    if(normalize) {
      logIO() << LogIO::SEVERE
	      << "No useful data in WProjectFT: weights all zero"
	      << LogIO::POST;
    }
    else {
      logIO() << LogIO::WARN
	      << "No useful data in WProjectFT: weights all zero"
	      << LogIO::POST;
    }
  }
  else {
    if(useDoubleGrid_p){
      convertArray(griddedData, griddedData2);
      griddedData2.resize();
    }
    const IPosition latticeShape = lattice->shape();
    
    logIO() << LogIO::DEBUGGING
	    << "Starting FFT and scaling of image" << LogIO::POST;
    
    // x and y transforms
    LatticeFFT::cfft2d(*lattice,false);
    
    {
      int inx = lattice->shape()(0);
      int iny = lattice->shape()(1);
      Vector<Complex> correction(inx);
      correction=Complex(1.0, 0.0);

      int npixCorr= max(nx,ny);
      Vector<float> sincConv(npixCorr);
      for (int ix=0;ix<npixCorr;ix++) {
	float x=std::numbers::pi*float(ix-npixCorr/2)/(float(npixCorr)*float(convSampling));
	if(ix==npixCorr/2) {
	  sincConv(ix)=1.0;
	}
	else {
	  sincConv(ix)=sin(x)/x;
	}
      }

      IPosition cursorShape(4, inx, 1, 1, 1);
      IPosition axisPath(4, 0, 1, 2, 3);
      LatticeStepper lsx(lattice->shape(), cursorShape, axisPath);
      LatticeIterator<Complex> lix(*lattice, lsx);
      for(lix.reset();!lix.atEnd();lix++) {
	int pol=lix.position()(2);
	int chan=lix.position()(3);
	if(weights(pol, chan)!=0.0) {
	  int iy=lix.position()(1);
	  gridder->correctX1D(correction,iy);
	  for (int ix=0;ix<nx;ix++) {
	    correction(ix)*=sincConv(ix)*sincConv(iy);
	  }
	  lix.rwVectorCursor()/=correction;
	  if(normalize) {
	    Complex rnorm(float(inx)*float(iny)/weights(pol,chan));
	    lix.rwCursor()*=rnorm;
	  }
	  else {
	    Complex rnorm(float(inx)*float(iny));
	    lix.rwCursor()*=rnorm;
	  }
	}
	else {
	  lix.woCursor()=0.0;
	}
      }
    }

    if(!isTiled) {
      // Check the section from the image BEFORE converting to a lattice 
      IPosition blc(4, (nx-image->shape()(0)+(nx%2==0))/2,
		    (ny-image->shape()(1)+(ny%2==0))/2, 0, 0);
      IPosition stride(4, 1);
      IPosition trc(blc+image->shape()-stride);
      
      // Do the copy
      image->put(griddedData(blc, trc));
      //if(arrayLattice) delete arrayLattice; arrayLattice=0;
      griddedData.resize(IPosition(1,0));
    }
  }
  
  return *image;
}

// Get weight image
void WProjectFT::getWeightImage(ImageInterface<float>& weightImage,
			      Matrix<float>& weights)
{
  
  logIO() << LogOrigin("WProjectFT", "getWeightImage") << LogIO::NORMAL;
  
  weights.resize(sumWeight.shape());
  convertArray(weights,sumWeight);
  
  const IPosition latticeShape = weightImage.shape();
  
  int inx=latticeShape(0);
  int iny=latticeShape(1);
  
  IPosition loc(2, 0);
  IPosition cursorShape(4, inx, iny, 1, 1);
  IPosition axisPath(4, 0, 1, 2, 3);
  LatticeStepper lsx(latticeShape, cursorShape, axisPath);
  LatticeIterator<float> lix(weightImage, lsx);
  for(lix.reset();!lix.atEnd();lix++) {
    int pol=lix.position()(2);
    int chan=lix.position()(3);
    lix.rwCursor()=weights(pol,chan);
  }
}

bool WProjectFT::toRecord(std::string& error, RecordInterface& outRec,
			bool withImage) {
  
  // Save the current WProjectFT object to an output state record
  bool retval = true;
  double cacheVal=(double) cachesize;
  outRec.define("cache", cacheVal);
  outRec.define("tile", tilesize);
  
  Vector<double> phaseValue(2);
  std::string phaseUnit;
  phaseValue=mTangent_p.getAngle().getValue();
  phaseUnit= mTangent_p.getAngle().getUnit();
  outRec.define("phasevalue", phaseValue);
  outRec.define("phaseunit", phaseUnit);
  
  Vector<double> dirValue(3);
  std::string dirUnit;
  dirValue=mLocation_p.get("m").getValue();
  dirUnit=mLocation_p.get("m").getUnit();
  outRec.define("dirvalue", dirValue);
  outRec.define("dirunit", dirUnit);
  
  outRec.define("padding", padding_p);
  outRec.define("maxdataval", maxAbsData);
  
  Vector<int> center_loc(4), offset_loc(4);
  for (int k=0; k<4 ; k++){
    center_loc(k)=centerLoc(k);
    offset_loc(k)=offsetLoc(k);
  }
  outRec.define("centerloc", center_loc);
  outRec.define("offsetloc", offset_loc);
  outRec.define("sumofweights", sumWeight);
  if(withImage && image){ 
    ImageInterface<Complex>& tempimage(*image);
    Record imageContainer;
    std::string error;
    retval = (retval || tempimage.toRecord(error, imageContainer));
    outRec.defineRecord("image", imageContainer);
  }
  return retval;
}

bool WProjectFT::fromRecord(std::string& error, const RecordInterface& inRec)
{
  bool retval = true;
  imageCache=0; lattice=0; arrayLattice=0;
  double cacheVal;
  inRec.get("cache", cacheVal);
  cachesize=(long) cacheVal;
  inRec.get("tile", tilesize);
  
  Vector<double> phaseValue(2);
  inRec.get("phasevalue",phaseValue);
  std::string phaseUnit;
  inRec.get("phaseunit",phaseUnit);
  Quantity val1(phaseValue(0), phaseUnit);
  Quantity val2(phaseValue(1), phaseUnit); 
  MDirection phasecenter(val1, val2);
  
  mTangent_p=phasecenter;
  // This should be passed down too but the tangent plane is 
  // expected to be specified in all meaningful cases.
  tangentSpecified_p=true;
  Vector<double> dirValue(3);
  std::string dirUnit;
  inRec.get("dirvalue", dirValue);
  inRec.get("dirunit", dirUnit);
  MVPosition dummyMVPos(dirValue(0), dirValue(1), dirValue(2));
  MPosition mLocation(dummyMVPos, MPosition::ITRF);
  mLocation_p=mLocation;
  
  inRec.get("padding", padding_p);
  inRec.get("maxdataval", maxAbsData);
  
  Vector<int> center_loc(4), offset_loc(4);
  inRec.get("centerloc", center_loc);
  inRec.get("offsetloc", offset_loc);
  unsigned int ndim4 = 4;
  centerLoc=IPosition(ndim4, center_loc(0), center_loc(1), center_loc(2), 
		      center_loc(3));
  offsetLoc=IPosition(ndim4, offset_loc(0), offset_loc(1), offset_loc(2), 
		      offset_loc(3));
  inRec.get("sumofweights", sumWeight);
  if(inRec.nfields() > 12 ){
    Record imageAsRec=inRec.asRecord("image");
    if(!image) { 
      image= new TempImage<Complex>(); 
    };
    std::string error;
    retval = (retval || image->fromRecord(error, imageAsRec));    
    
    // Might be changing the shape of sumWeight
    init(); 
    
    if(isTiled) {
      lattice=std::shared_ptr<Lattice<Complex> > (image, [](auto*) {});
    }
    else {
      // Make the grid the correct shape and turn it into an array lattice
      // Check the section from the image BEFORE converting to a lattice 
      IPosition gridShape(4, nx, ny, npol, nchan);
      griddedData.resize(gridShape);
      griddedData=Complex(0.0);
      IPosition blc(4, (nx-image->shape()(0)+(nx%2==0))/2,
		    (ny-image->shape()(1)+(ny%2==0))/2, 0, 0);
      IPosition start(4, 0);
      IPosition stride(4, 1);
      IPosition trc(blc+image->shape()-stride);
      griddedData(blc, trc) = image->getSlice(start, image->shape());
      
      //if(arrayLattice) delete arrayLattice; arrayLattice=0;
      arrayLattice = std::make_shared<ArrayLattice<Complex>>(griddedData);
      lattice=arrayLattice;
    }
    
    //AlwaysAssert(lattice, AipsError);
    AlwaysAssert(image, AipsError);
  };
  return retval;
}

void WProjectFT::ok() {
  AlwaysAssert(image, AipsError);
}

// Make a plain straightforward honest-to-God image. This returns
// a complex image, without conversion to Stokes. The representation
// is that required for the visibilities.
//----------------------------------------------------------------------
void WProjectFT::makeImage(FTMachine::Type type, 
			 VisSet& vs,
			 ImageInterface<Complex>& theImage,
			 Matrix<float>& weight) {
  
  
  logIO() << LogOrigin("WProjectFT", "makeImage") << LogIO::NORMAL;
  
  if(type==FTMachine::COVERAGE) {
    logIO() << "Type COVERAGE not defined for Fourier transforms"
	    << LogIO::EXCEPTION;
  }
  
  
  // Initialize the gradients
  ROVisIter& vi(vs.iter());
  
  // Loop over all visibilities and pixels
  VisBuffer vb(vi);
  
  // Initialize put (i.e. transform to Sky) for this model
  vi.origin();
  
  if(vb.polFrame()==MSIter::Linear) {
    StokesImageUtil::changeCStokesRep(theImage, SkyModel::LINEAR);
  }
  else {
    StokesImageUtil::changeCStokesRep(theImage, SkyModel::CIRCULAR);
  }
  
  initializeToSky(theImage,weight,vb);
  
  // Loop over the visibilities, putting VisBuffers
  for (vi.originChunks();vi.moreChunks();vi.nextChunk()) {
    for (vi.origin(); vi.more(); vi++) {
      
      switch(type) {
      case FTMachine::RESIDUAL:
	vb.visCube()=vb.correctedVisCube();
	vb.visCube()-=vb.modelVisCube();
        put(vb, -1, false);
        break;
      case FTMachine::MODEL:
	vb.visCube()=vb.modelVisCube();
        put(vb, -1, false);
        break;
      case FTMachine::CORRECTED:
	vb.visCube()=vb.correctedVisCube();
        put(vb, -1, false);
        break;
      case FTMachine::PSF:
	vb.visCube()=Complex(1.0,0.0);
        put(vb, -1, true);
        break;
      case FTMachine::OBSERVED:
      default:
        put(vb, -1, false);
        break;
      }
    }
  }
  finalizeToSky();
  // Normalize by dividing out weights, etc.
  getImage(weight, true);
}


std::string WProjectFT::name(){

  return machineName_p;

}



} //# NAMESPACE CASACORE - END

