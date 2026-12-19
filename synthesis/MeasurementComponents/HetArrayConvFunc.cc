//# HetArrayConvFunc.cc: Implementation for HetArrayConvFunc
//# Copyright (C) 2008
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

#include <casacore/casa/Arrays/ArrayMath.h>
#include <numbers>
#include <casacore/casa/BasicSL/String.h>
#include <string>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/MaskedArray.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/Slice.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Cube.h>
#include <casacore/scimath/Mathematics/MathFunc.h>
#include <casacore/scimath/Mathematics/ConvolveGridder.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/Utilities/CompositeNumber.h>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>

#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/images/Images/SubImage.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogSink.h>
#include <casacore/casa/Logging/LogMessage.h>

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

#include <casacore/ms/MeasurementSets/MSColumns.h>

#include <msvis/MSVis/VisBuffer.h>
#include <msvis/MSVis/VisibilityIterator.h>

#include <synthesis/MeasurementComponents/PBMath1DAiry.h>
#include <synthesis/MeasurementComponents/PBMath1DNumeric.h>
#include <synthesis/MeasurementComponents/HetArrayConvFunc.h>
namespace casacore { //# NAMESPACE CASACORE - BEGIN

  HetArrayConvFunc::HetArrayConvFunc() : convFunctionMap_p(0), nDefined_p(0), msId_p(-1), actualConvIndex_p(-1)
  {
    
    init(PBMathInterface::AIRY);
  }

  HetArrayConvFunc::HetArrayConvFunc(const PBMathInterface::PBClass typeToUse):
    convFunctionMap_p(0), nDefined_p(0), msId_p(-1), actualConvIndex_p(-1) 
  {
    
    init(typeToUse);

  }

  HetArrayConvFunc::~HetArrayConvFunc(){
    //
  }

  void HetArrayConvFunc::init(const PBMathInterface::PBClass typeTouse){
    doneMainConv_p=false;
    filledFluxScale_p=false;
    pbClass_p=typeTouse;
  }

  

  void HetArrayConvFunc::findAntennaSizes(const VisBuffer& vb){

    if(msId_p != vb.msId()){
      msId_p=vb.msId();
      const ROMSAntennaColumns& ac=vb.msColumns().antenna();
      //cerr << "K: Number of rows " << ac.nrow() << endl;
      antIndexToDiamIndex_p.resize(ac.nrow());
      antIndexToDiamIndex_p.set(-1);
      int diamIndex=antDiam2IndexMap_p.size();
      Vector<double> dishDiam=ac.dishDiameter().getColumn();
      for (unsigned int k=0; k < dishDiam.nelements(); ++k){
	if((diamIndex !=0) && (antDiam2IndexMap_p.find(dishDiam(k)) != antDiam2IndexMap_p.end())){
	  antIndexToDiamIndex_p(k)=antDiam2IndexMap_p.at(dishDiam(k));
	}
	else{
	  if(dishDiam[k] > 0.0){ //there may be stations with no dish on
	    antDiam2IndexMap_p.insert(std::make_pair(dishDiam(k), diamIndex));
	    antIndexToDiamIndex_p(k)=diamIndex;
	    antMath_p.resize(diamIndex+1);
	    if(pbClass_p== PBMathInterface::AIRY){
	      Quantity qdiam(dishDiam(k),"m");
	      
	      //VLA ratio of blockage to dish
	      Quantity blockDiam(dishDiam(k)/25.0*2.0, "m");	      
	      antMath_p[diamIndex] = std::make_shared<PBMath1DAiry>(qdiam, blockDiam,
						    Quantity(150,"arcsec"), 
						    Quantity(100.0,"GHz"));
	      
	      
	    }
	    else{

	      cout<< "Don't deal with non airy dishes yet " << endl;
	    }
	    ++diamIndex;
	  } 
	}

      }


    }
    
    
    


  }

  void HetArrayConvFunc::findConvFunction(const ImageInterface<Complex>& iimage, 
					  const VisBuffer& vb,
					  const int& convSampling,
					  Cube<Complex>& convFunc, 
					  Cube<Complex>& weightConvFunc, 
					  Vector<int>& convsize,
					  Vector<int>& convSupport,
					  Vector<int>& rowMap)
  {

    storeImageParams(iimage,vb);
    findAntennaSizes(vb);
    unsigned int ndish=antMath_p.nelements();
    if(ndish==0)
      throw(AipsError("Don't have dishsize"));
    int ndishpair;
    if(ndish==1)
      ndishpair=1;
    else
      ndishpair=factorial(ndish)/factorial(ndish-2)/2 + ndish;
    
    convFunc.resize();
    weightConvFunc.resize();
    rowMap.resize();
    convsize.resize();
    convSupport.resize();

    int isCached=checkPBOfField(vb, rowMap);
 
    //cout << "isCached " << isCached <<  endl;
    if(isCached==1 && (rowMap.shape()[0]==vb.nRow())){
      convFunc.reference(convFunc_p);
      weightConvFunc.reference(weightConvFunc_p);
      convsize=*convSizes_p[actualConvIndex_p];
      convSupport=convSupport_p;
      return;
    }
    else if(isCached ==2){
      convFunc.resize();
      weightConvFunc.resize();
      convsize.resize();
      convSupport.resize();
      rowMap.resize();
      return;
    }
    // Get the coordinate system
    CoordinateSystem coords(iimage.coordinates());
    int directionIndex=coords.findCoordinate(Coordinate::DIRECTION);
    AlwaysAssert(directionIndex>=0, AipsError);
    // Set up the convolution function.
    int nx=nx_p;
    int ny=ny_p;
    int support=0;
    if(!doneMainConv_p){
      for (unsigned int ii=0; ii < ndish; ++ii){
	support=max((antMath_p[ii])->support(coords), support);
      }
      support=min(int(max(nx_p, ny_p)*1.2), support);
      convSize_p=support*convSampling;
      CompositeNumber cn(convSize_p);
      convSize_p=cn.nearestEven(convSize_p);
    }
    
    
    DirectionCoordinate dc=dc_p;
    //where in the image in pixels is this pointing
    Vector<double> pixFieldDir(2);
    //no need to call toPix here as its been done already above in checkOFPB
    //thus the values are still current.
    pixFieldDir=thePix_p;
    //toPix(pixFieldDir, vb);
    MDirection fieldDir=direction1_p;
    //cout << "PixelFieldDir " << pixFieldDir << endl;
    //cout << "vb.nrow() "<< vb.nRow() << endl;
    //shift from center
    pixFieldDir(0)=pixFieldDir(0)- double(nx / 2);
    pixFieldDir(1)=pixFieldDir(1)- double(ny / 2);
    //phase gradient per pixel to apply
    pixFieldDir(0)=-pixFieldDir(0)*2.0*std::numbers::pi/double(nx)/double(convSampling);
    pixFieldDir(1)=-pixFieldDir(1)*2.0*std::numbers::pi/double(ny)/double(convSampling);

    


    if(!doneMainConv_p){
      Vector<double> sampling;
      sampling = dc.increment();
      sampling*=double(convSampling);
      sampling(0)*=double(nx)/double(convSize_p);
      sampling(1)*=double(ny)/double(convSize_p);
      dc.setIncrement(sampling);

      Vector<double> unitVec(2);
      unitVec=convSize_p/2;
      dc.setReferencePixel(unitVec);
      //make sure we are using the same units
      fieldDir.set(dc.worldAxisUnits()(0));
      dc.setReferenceValue(fieldDir.getAngle().getValue());
      coords.replaceCoordinate(dc, directionIndex);
    

      IPosition pbShape(4, convSize_p, convSize_p, 1, 1);
      TempImage<Complex> twoDPB(pbShape, coords);    
    
      convFunc_p.resize(convSize_p, convSize_p, ndishpair);
      convFunc_p=0.0;
      weightConvFunc_p.resize(convSize_p, convSize_p, ndishpair);
      weightConvFunc_p=0.0;
    
  
      TempImage<Complex> pBScreen(pbShape, coords);
      TempImage<Complex> pB2Screen(pbShape, coords);
      IPosition start(4, 0, 0, 0, 0);
      convSupport_p.resize(ndishpair);
      for (unsigned int k=0; k < ndish; ++k){
      
	for (unsigned int j =k ; j < ndish; ++j){
	
	  Matrix<Complex> screen(convSize_p, convSize_p);
	  screen=1.0;
	  pBScreen.putSlice(screen, start);
	  //one antenna 
	  (antMath_p[k])->applyVP(pBScreen, pBScreen, direction1_p);
	  //Then the other
	  (antMath_p[j])->applyVP(pBScreen, pBScreen, direction2_p);
	  /*****************
	  if(0){
	    ostringstream os1;
	    os1 << "PB_field_" << Int(thePix_p[0]) << "_" << Int(thePix_p[1]) << "_antpair_" << k <<"_"<<j ;
	    PagedImage<Float> thisScreen(pbShape, coords, String(os1));
	    LatticeExpr<Float> le(abs(pBScreen));
	    thisScreen.copyData(le);
	  
	  //	}
	  *****************/
	  Matrix<Complex> screenoo(convSize_p, convSize_p);
	  screenoo.set(1.0);
	  pB2Screen.putSlice(screenoo, start);
	//one antenna 
	  (antMath_p[k])->applyPB(pB2Screen, pB2Screen, direction1_p);
	  //Then the other
	  (antMath_p[j])->applyPB(pB2Screen, pB2Screen, direction2_p);
	  

	  pBScreen.copyData((LatticeExpr<Complex>) (iif(abs(pBScreen)> 5e-2, pBScreen, 0)));
	  pB2Screen.copyData((LatticeExpr<Complex>) (iif(abs(pB2Screen)> 25e-4, pB2Screen, 0)));

	  LatticeFFT::cfft2d(pBScreen);
	  LatticeFFT::cfft2d(pB2Screen);
	

	  int plane=0;
	  for (unsigned int jj=0; jj < k; ++jj)
	    plane=plane+ndish-jj-1;
	  plane=plane+j;

	  convFunc_p.xyPlane(plane)=pBScreen.get(true);
	  weightConvFunc_p.xyPlane(plane)=pB2Screen.get(true);
	  supportAndNormalize(plane, convSampling);
	  
	}
	
      }


      doneMainConv_p=true;
      convSave_p.resize();
      weightSave_p.resize();
      convSave_p=convFunc_p;
      weightSave_p=weightConvFunc_p;
      int newConvSize=2*(max(convSupport_p)+2)*convSampling;
      if(newConvSize < convSize_p){
	IPosition blc(3, (convSize_p/2)-(newConvSize/2),
		      (convSize_p/2)-(newConvSize/2),0);
	IPosition trc(3, (convSize_p/2)+(newConvSize/2-1),
		      (convSize_p/2)+(newConvSize/2-1), ndishpair-1);
	convSave_p.resize(newConvSize, newConvSize, ndishpair);
	convSave_p=convFunc_p(blc,trc);
	convSize_p=newConvSize;
	weightSave_p.resize(newConvSize, newConvSize, ndishpair);
	weightSave_p=weightConvFunc_p(blc,trc);
      }

    }
    /*
    rowMap.resize(vb.nRow());
    for (Int k=0; k < vb.nRow(); ++k){
      //plane of convfunc that match this pair of antennas
      rowMap(k)=antIndexToDiamIndex_p(vb.antenna1()(k))*ndish+
	antIndexToDiamIndex_p(vb.antenna2()(k));

    }
    */
    makerowmap(vb, rowMap);

    convFunctions_p.resize(actualConvIndex_p+1);
    convWeights_p.resize(actualConvIndex_p+1);
    convFunctions_p[actualConvIndex_p] = std::make_shared<Cube<Complex>>();
    convWeights_p[actualConvIndex_p] = std::make_shared<Cube<Complex>>();
    convSupportBlock_p.resize(actualConvIndex_p+1);
    convSizes_p.resize(actualConvIndex_p+1);
    convSupportBlock_p[actualConvIndex_p] = std::make_shared<Vector<int>>(ndishpair);
    (*convSupportBlock_p[actualConvIndex_p])=convSupport_p;
    convSizes_p[actualConvIndex_p] = std::make_shared<Vector<int>>(ndishpair);
    
    convFunctions_p[actualConvIndex_p]->resize(convSize_p, convSize_p, ndishpair);
    *(convFunctions_p[actualConvIndex_p])=convSave_p; 
    convWeights_p[actualConvIndex_p]->resize(convSize_p, convSize_p, ndishpair);
    *(convWeights_p[actualConvIndex_p])=weightSave_p;


    //Apply the shift phase gradient

    for (int iy=0;iy<convSize_p;iy++) {
      Complex phy(cos(double(iy-convSize_p/2)*pixFieldDir(1)),sin(double(iy-convSize_p/2)*pixFieldDir(1))) ;
      for (int ix=0;ix<convSize_p;ix++) {
	Complex phx(cos(double(ix-convSize_p/2)*pixFieldDir(0)),sin(double(ix-convSize_p/2)*pixFieldDir(0))) ;
	for(int iz=0; iz <ndishpair; ++iz){
	  (*(convFunctions_p[actualConvIndex_p]))(ix,iy,iz)= (*(convFunctions_p[actualConvIndex_p]))(ix,iy,iz)*phx*phy;
	  (*(convWeights_p[actualConvIndex_p]))(ix,iy,iz)= (*(convWeights_p[actualConvIndex_p]))(ix,iy,iz)*phx*phy;
	}
      }
    }
    
    //For now all have the same size convsize;
    convSizes_p[actualConvIndex_p]->set(convSize_p);
    
    //We have to get the references right now
    convFunc_p.resize();
    convFunc_p.reference(*convFunctions_p[actualConvIndex_p]);
    weightConvFunc_p.resize();
    weightConvFunc_p.reference(*convWeights_p[actualConvIndex_p]);

    convFunc.reference(convFunc_p);
    weightConvFunc.reference(weightConvFunc_p);
    convsize=*convSizes_p[actualConvIndex_p];
    convSupport=convSupport_p;


  }


  void HetArrayConvFunc::supportAndNormalize(int plane, int convSampling){

    LogIO os;
    os << LogOrigin("HetArrConvFunc", "suppAndNorm")  << LogIO::NORMAL;
    // Locate support
	int convSupport=-1;
	float maxAbsConvFunc=max(amplitude(convFunc_p.xyPlane(plane)));
    
	float minAbsConvFunc=min(amplitude(convFunc_p.xyPlane(plane)));
	bool found=false;
	int trial=0;
	for (trial=convSize_p/2-2;trial>0;trial--) {
	  //Searching down a diagonal
	  if(abs(convFunc_p.xyPlane(plane)(convSize_p/2-trial,convSize_p/2-trial)) >  (1.0e-2*maxAbsConvFunc)) {
	    found=true;
	    trial=int(sqrt(2.0*float(trial*trial)));
	    break;
	  }
	}
	if(!found){
	  if((maxAbsConvFunc-minAbsConvFunc) > (1.0e-2*maxAbsConvFunc)) 
	  found=true;
	  // if it drops by more than 2 magnitudes per pixel
	  trial=5;
	}
				 
	if(found) {
	  convSupport=int(0.5+float(trial)/float(convSampling))+1;
	  //support is really over the edge
	  if( (convSupport*convSampling) >= convSize_p/2){
	    convSupport=convSize_p/2/convSampling-1;
	  }
	}
	else {
	  /*
	  os << "Convolution function is misbehaved - support seems to be zero\n"
	     << "Reasons can be: \nThe image definition not covering one or more of the pointings selected \n"
         << "Or no unflagged data in a given pointing"
	     
	     << LogIO::EXCEPTION;
	  */
	  //OTF may have flagged stuff ...
	  convSupport=0;
	}
	convSupport_p(plane)=convSupport;
	double pbSum=0.0;
	/*
	Double pbSum1=0.0;
	
	for (Int iy=-convSupport;iy<=convSupport;iy++) {
	  for (Int ix=-convSupport;ix<=convSupport;ix++) {
	    Complex val=convFunc_p.xyPlane(plane)(ix*convSampling+convSize_p/2,
						  iy*convSampling+convSize_p/2);
	
	    pbSum1+=sqrt(real(val)*real(val)+ imag(val)*imag(val));
	  }
	}
    
	*/
	if(convSupport >0){
	  IPosition blc(2, -convSupport*convSampling+convSize_p/2, -convSupport*convSampling+convSize_p/2);
	  IPosition trc(2, convSupport*convSampling+convSize_p/2, convSupport*convSampling+convSize_p/2);
	  
	  pbSum=real(sum(convFunc_p.xyPlane(plane)(blc,trc)));
	  if(pbSum>0.0) {
	    (convFunc_p.xyPlane(plane))=convFunc_p.xyPlane(plane)*Complex(1.0/pbSum,0.0);
	    (weightConvFunc_p.xyPlane(plane)) =(weightConvFunc_p.xyPlane(plane))*Complex(1.0/pbSum,0.0);
	  }
	  else {
	    os << "Convolution function integral is not positive"
	       << LogIO::EXCEPTION;
	  }

	}
	else{
	  //no valid convolution for this pointing
	  convFunc_p.xyPlane(plane).set(0.0);
	  weightConvFunc_p.xyPlane(plane).set(0.0);
	}

  }

  int HetArrayConvFunc::factorial(int n){
    int fact=1;
    for (int k=1; k<=n; ++k)
      fact *=k;
    return fact;
  }


  int HetArrayConvFunc::checkPBOfField(const VisBuffer& vb,
					Vector<int>& rowMap){
    
    toPix(vb);
    Vector<int> pixdepoint(2);
    convertArray(pixdepoint, thePix_p);
    if((pixdepoint(0) < 0) ||  pixdepoint(0) >= nx_p || pixdepoint(1) < 0 || 
       pixdepoint(1) >=ny_p){
      //cout << "in pix de point off " << pixdepoint << endl;
      return 2;
    }
    std::string pointingid=casacore::ValueToString(pixdepoint(0))+"_"+casacore::ValueToString(pixdepoint(1));
    //Int fieldid=vb.fieldId();
    int msid=vb.msId();
    //If channel or pol length has changed underneath...then its time to 
    //restart the map
    /*
    if(convFunctionMap_p.ndefined() > 0){
      if ((fluxScale_p.shape()[3] != nchan_p) || (fluxScale_p.shape()[2] != npol_p)){
	convFunctionMap_p.clear();
      }
    }

    */
    if(convFunctionMap_p.nelements() > 0){
      if ((fluxScale_p.shape()[3] != nchan_p) || (fluxScale_p.shape()[2] != npol_p)){
	convFunctionMap_p.resize();
	nDefined_p=0;
      }
    }
    std::string mapid=casacore::ValueToString(msid)+std::string("_")+pointingid;
    /*
    if(convFunctionMap_p.ndefined() == 0){
      convFunctionMap_p.define(mapid, 0);    
      actualConvIndex_p=0;
      fluxScale_p=TempImage<Float>(IPosition(4,nx_p,ny_p,npol_p,nchan_p), csys_p);
      filledFluxScale_p=False;
      fluxScale_p.set(0.0);
      return -1;
    }
    */
    if(convFunctionMap_p.nelements() == 0){
      convFunctionMap_p.resize(nx_p*ny_p);
      convFunctionMap_p.set(-1);
      convFunctionMap_p[pixdepoint[1]*nx_p+pixdepoint[0]]=0;
      nDefined_p=1;
      actualConvIndex_p=0;
      fluxScale_p=TempImage<float>(IPosition(4,nx_p,ny_p,npol_p,nchan_p), csys_p);
      filledFluxScale_p=false;
      fluxScale_p.set(0.0);
      return -1;
    }
    
    // if(!convFunctionMap_p.isDefined(mapid)){
    //  actualConvIndex_p=convFunctionMap_p.ndefined();
    //  convFunctionMap_p.define(mapid, actualConvIndex_p);
    if(convFunctionMap_p[pixdepoint[1]*nx_p+pixdepoint[0]] <0){
      actualConvIndex_p=nDefined_p;
      convFunctionMap_p[pixdepoint[1]*nx_p+pixdepoint[0]]=nDefined_p;
      ++nDefined_p;
      return -1;
    }
    else{

      actualConvIndex_p=convFunctionMap_p[pixdepoint[1]*nx_p+pixdepoint[0]]; 
      convFunc_p.resize(); // break any reference
      weightConvFunc_p.resize(); 
      convSupport_p.resize();
      //Here we will need to use the right xyPlane for different PA range 
      //and frequency may be 
      convFunc_p.reference(*convFunctions_p[actualConvIndex_p]);
      weightConvFunc_p.reference(*convWeights_p[actualConvIndex_p]);
      //Again this for one time of antenna only later should be fixed for all 
      // antennas independently
      //these are not really needed right now
      convSupport_p=(*convSupportBlock_p[actualConvIndex_p]);
      convSize_p=(*convSizes_p[actualConvIndex_p])[0];
      makerowmap(vb, rowMap);
    }

    return 1;
  

  }

  void HetArrayConvFunc::makerowmap(const VisBuffer& vb, 
				    Vector<int>& rowMap){

    unsigned int ndish=antMath_p.nelements();
    rowMap.resize(vb.nRow());
    for (int k=0; k < vb.nRow(); ++k){
      int index1=antIndexToDiamIndex_p(vb.antenna1()(k));
      int index2=antIndexToDiamIndex_p(vb.antenna2()(k));
      if(index2 < index1){
	index1=index2;
	index2=antIndexToDiamIndex_p(vb.antenna1()(k));
      }
      int plane=0;
      for (int jj=0; jj < index1; ++jj)
	plane=plane+ndish-jj-1;
      plane=plane+index2;
      //plane of convfunc that match this pair of antennas
      rowMap(k)=plane;

    }

  }

  ImageInterface<float>&  HetArrayConvFunc::getFluxScaleImage(){
    if(!filledFluxScale_p){ 
      //The best flux image for a heterogenous array is the weighted coverage
      fluxScale_p.copyData(*(convWeightImage_p));
      IPosition blc(4,nx_p, ny_p, npol_p, nchan_p);
      IPosition trc(4, ny_p, ny_p, npol_p, nchan_p);
      blc(0)=0; blc(1)=0; trc(0)=nx_p-1; trc(1)=ny_p-1;
      
      for (int j=0; j < npol_p; ++j){
	for (int k=0; k < nchan_p ; ++k){
	  
	  blc(2)=j; trc(2)=j;
	  blc(3)=k; trc(3)=k;
	  Slicer sl(blc, trc, Slicer::endIsLast);
	  SubImage<float> fscalesub(fluxScale_p, sl, true);
	  float planeMax;
	  LatticeExprNode LEN = max( fscalesub );
	  planeMax =  LEN.getFloat();
	  if(planeMax !=0){
	    fscalesub.copyData( (LatticeExpr<float>) (fscalesub/planeMax));
	    
	  }
	}
      }
      filledFluxScale_p=true;
    }
    

    return fluxScale_p;

  }

void HetArrayConvFunc::sliceFluxScale(int npol) {
     IPosition fshp=fluxScale_p.shape();
     if (fshp(2)>npol){
       npol_p=npol;
       // use first npol planes...
       IPosition blc(4,0,0,0,0);
       IPosition trc(4,fluxScale_p.shape()(0)-1, fluxScale_p.shape()(1)-1,npol-1,fluxScale_p.shape()(3)-1);
       Slicer sl=Slicer(blc, trc, Slicer::endIsLast);
       //writeable if possible
       SubImage<float> fluxScaleSub = SubImage<float> (fluxScale_p, sl, true);
       SubImage<float> convWeightImageSub = SubImage<float> (*convWeightImage_p, sl, true);
       fluxScale_p = TempImage<float>(fluxScaleSub.shape(),fluxScaleSub.coordinates());
       TempImage<float>* convWeightImage_p = new TempImage<float> (convWeightImageSub.shape(),convWeightImageSub.coordinates());
       LatticeExpr<float> le(fluxScaleSub);
       fluxScale_p.copyData(le);
       LatticeExpr<float> le2(convWeightImageSub);
       convWeightImage_p->copyData(le2);
     }
  }

} //# NAMESPACE CASACORE - END

