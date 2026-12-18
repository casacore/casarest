//# SimplePBConvFunc.cc: implementation of SimplePBConvFunc
//# Copyright (C) 2007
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
#include <memory>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/MaskedArray.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/Slice.h>
#include <casacore/casa/Arrays/Slicer.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Cube.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/Quanta/MVTime.h>
#include <casacore/casa/Quanta/MVAngle.h>
#include <casacore/measures/Measures/MeasTable.h>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>

#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/images/Images/SubImage.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogSink.h>
#include <casacore/casa/Logging/LogMessage.h>

#include <casacore/ms/MeasurementSets/MSColumns.h>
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

#include <casacore/scimath/Mathematics/ConvolveGridder.h>

#include <msvis/MSVis/VisBuffer.h>
#include <msvis/MSVis/VisibilityIterator.h>

#include <synthesis/MeasurementComponents/SimplePBConvFunc.h>
#include <synthesis/MeasurementComponents/SkyJones.h>


namespace casacore { //# NAMESPACE CASACORE - BEGIN

  SimplePBConvFunc::SimplePBConvFunc(): PixelatedConvFunc<Complex>(),nchan_p(-1),
					npol_p(-1), pointToPix_p(), directionIndex_p(-1), thePix_p(0),
					filledFluxScale_p(false),doneMainConv_p(false),
					actualConvIndex_p(-1), convSize_p(0), 
					convSupport_p(0) {
    //

     pbClass_p=PBMathInterface::COMMONPB;
  }

  SimplePBConvFunc::SimplePBConvFunc(const PBMathInterface::PBClass typeToUse): 
    PixelatedConvFunc<Complex>(),nchan_p(-1),npol_p(-1),pointToPix_p(),
    directionIndex_p(-1), thePix_p(0), filledFluxScale_p(false),doneMainConv_p(false),
    actualConvIndex_p(-1), convSize_p(0), convSupport_p(0) {
    //
    pbClass_p=typeToUse;

  }

  SimplePBConvFunc::~SimplePBConvFunc(){
    //

  }

  void SimplePBConvFunc::storeImageParams(const ImageInterface<Complex>& iimage,
					  const VisBuffer& vb){
    //image signature changed...rather simplistic for now
    if((iimage.shape().product() != nx_p*ny_p*nchan_p*npol_p) || nchan_p < 1){
      csys_p=iimage.coordinates();
      int coordIndex=csys_p.findCoordinate(Coordinate::DIRECTION);
      AlwaysAssert(coordIndex>=0, AipsError);
      directionIndex_p=coordIndex;
      dc_p=csys_p.directionCoordinate(directionIndex_p);
      ObsInfo imInfo=csys_p.obsInfo();
      std::string tel= imInfo.telescope();
      MPosition pos;
      if (vb.msColumns().observation().nrow() > 0) {
	tel = vb.msColumns().observation().telescopeName()(vb.msColumns().observationId()(0));
      }
      if (tel.length() == 0 || 
	  !MeasTable::Observatory(pos,tel)) {
	// unknown observatory, use first antenna
	pos=vb.msColumns().antenna().positionMeas()(0);
      }
      //cout << "TELESCOPE " << tel << endl;
      //Store this to build epochs via the time access of visbuffer later
      timeMType_p=MEpoch::castType(vb.msColumns().timeMeas()(0).getRef().getType());
      timeUnit_p=Unit(vb.msColumns().timeMeas().measDesc().getUnits()(0).getName());
      // timeUnit_p=Unit("s");
      //cout << "UNIT " << timeUnit_p.getValue() << " name " << timeUnit_p.getName()  << endl;
      pointFrame_p=MeasFrame(imInfo.obsDate(), pos);
      MDirection::Ref elRef(dc_p.directionType(), pointFrame_p);
      //For now we set the conversion from this direction 
      pointToPix_p=MDirection::Convert( MDirection(), elRef);
      nx_p=iimage.shape()(coordIndex);
      ny_p=iimage.shape()(coordIndex+1);
      coordIndex=csys_p.findCoordinate(Coordinate::SPECTRAL);
      int pixAxis=csys_p.pixelAxes(coordIndex)[0];
      nchan_p=iimage.shape()(pixAxis);
      coordIndex=csys_p.findCoordinate(Coordinate::STOKES);
      pixAxis=csys_p.pixelAxes(coordIndex)[0];
      npol_p=iimage.shape()(pixAxis);
      
    }

  }

  void SimplePBConvFunc::toPix(const VisBuffer& vb){
    thePix_p.resize(2);

    if(dc_p.directionType() !=  MDirection::castType(vb.direction1()(0).getRef().getType())){
      //pointToPix_p.setModel(theDir);
      
      MEpoch timenow(Quantity(vb.time()(0), timeUnit_p), timeMType_p);
      //cout << "Ref " << vb.direction1()(0).getRefString() <<  " ep " << timenow.getRefString() << " time " << MVTime(timenow.getValue().getTime()).string(MVTime::YMD) << endl; 
      pointFrame_p.resetEpoch(timenow);
      ///////////////////////////
      //MDirection some=pointToPix_p(vb.direction1()(0));
      //MVAngle mvRa=some.getAngle().getValue()(0);
      //MVAngle mvDec=some.getAngle().getValue()(1);
      
      //cout  << mvRa(0.0).string(MVAngle::TIME,8) << "   ";
      // cout << mvDec.string(MVAngle::DIG2,8) << "   ";
      //cout << MDirection::showType(some.getRefPtr()->getType()) << endl;

      //////////////////////////
      //pointToPix holds pointFrame_p by reference...
      //thus good to go for conversion
      direction1_p=pointToPix_p(vb.direction1()(0));
      direction2_p=pointToPix_p(vb.direction2()(0));
      dc_p.toPixel(thePix_p, direction1_p);

    }
    else{
      direction1_p=vb.direction1()(0);
      direction2_p=vb.direction2()(0);
      dc_p.toPixel(thePix_p, vb.direction1()(0));
    }
  }

  void SimplePBConvFunc::setWeightImage(std::shared_ptr<TempImage<float> >& wgtimage){
    convWeightImage_p=wgtimage;

  }
 
  void SimplePBConvFunc::findConvFunction(const ImageInterface<Complex>& iimage, 
					  const VisBuffer& vb,
					  const int& convSampling,
					  Cube<Complex>& convFunc, 
					  Cube<Complex>& weightConvFunc, 
					  Vector<int>& convsize,
					  Vector<int>& convSupport,
					  Vector<int>& convFuncMap
					  ){


    storeImageParams(iimage, vb);
    //Only one plane in this version
    convFuncMap.resize();
    convFuncMap=Vector<int>(vb.nRow(),0);
    //break reference
    convFunc.resize();
    weightConvFunc.resize();
    if(checkPBOfField(vb)){
      convFunc.reference(*(convFunctions_p[actualConvIndex_p]));
      weightConvFunc.reference(*(convWeights_p[actualConvIndex_p]));
      convsize=Vector<int>(1,convSize_p);
      convSupport=Vector<int>(1,convSupport_p);
      return;
    }
    LogIO os;
    os << LogOrigin("SimplePBConv", "findConvFunction")  << LogIO::NORMAL;
  
    
    // Get the coordinate system
    CoordinateSystem coords(iimage.coordinates());
    
    
    
    // Make a two dimensional image to calculate the
    // primary beam. We want this on a fine grid in the
    // UV plane 
    int directionIndex=directionIndex_p;
    AlwaysAssert(directionIndex>=0, AipsError);

    // Set up the convolution function.
    int nx=nx_p;
    int ny=ny_p;
    //    convSize_p=max(nx,ny)*convSampling;

    //3 times the support size 
    if(!doneMainConv_p){
      convSize_p=4*(sj_p->support(vb, coords));
      convSize_p=min(int(max(nx_p, ny_p)*1.2), convSize_p)*convSampling;
    }
    
   

    addPBToFlux(vb);

    DirectionCoordinate dc=dc_p;

    //where in the image in pixels is this pointing
    Vector<double> pixFieldDir(2);
    toPix(vb);
    pixFieldDir=thePix_p;

    MDirection fieldDir=direction1_p;
    //shift from center
    pixFieldDir(0) = pixFieldDir(0) - double(nx / 2);
    pixFieldDir(1) = pixFieldDir(1) - double(ny / 2);

    //phase gradient per pixel to apply
    pixFieldDir(0) = -pixFieldDir(0)*2.0*std::numbers::pi/double(nx)/double(convSampling);
    pixFieldDir(1) = -pixFieldDir(1)*2.0*std::numbers::pi/double(ny)/double(convSampling);
    
    if(!doneMainConv_p){
      Vector<double> sampling;
      sampling = dc.increment();
      sampling*=double(convSampling);
      sampling(0)*=double(nx)/double(convSize_p);
      sampling(1)*=double(ny)/double(convSize_p);
      dc.setIncrement(sampling);
      
      
      Vector<double> unitVec(2);
      unitVec=convSize_p/2+1;
      dc.setReferencePixel(unitVec);
      
      /////now lets make a SF to tamper down the ripple
      unitVec=convSize_p/2;
      ConvolveGridder<double, Complex> gd(IPosition(2, convSize_p,
						    convSize_p), 
					  sampling*((double)(convSize_p)), unitVec);
      //cout << "Function " << gd.cFunction() << "    " << gd.cSupport() << endl;
      
      Vector<Complex> correct1D(convSize_p);
      
      ///
      
      //make sure we are using the same units
      fieldDir.set(dc.worldAxisUnits()(0));
      
      // Set the reference value to that of the pointing position of the
      // current buffer since that's what will be applied
      //####will need to use this when using a much smaller convsize than image.
      //  getXYPos(vb, 0);
      
      dc.setReferenceValue(fieldDir.getAngle().getValue());
      
      coords.replaceCoordinate(dc, directionIndex);
      //  coords.list(logIO(), MDoppler::RADIO, IPosition(), IPosition());
      
      IPosition pbShape(4, convSize_p, convSize_p, 1, 1);
      TempImage<Complex> twoDPB(pbShape, coords);
      
      convFunc_p.resize(convSize_p, convSize_p);
      convFunc_p=0.0;
      
      IPosition start(4, 0, 0, 0, 0);
      IPosition pbSlice(4, convSize_p, convSize_p, 1, 1);
      
      // Accumulate terms 
      Matrix<Complex> screen(convSize_p, convSize_p);
      screen=1.0;
      // Either the SkyJones
      twoDPB.putSlice(screen, start);
      sj_p->apply(twoDPB, twoDPB, vb, 0); 
      
      //*****Test
      TempImage<Complex> twoDPB2(pbShape, coords);
      //Old way
      
      {
	TempImage<float> screen2(pbShape, coords);
	Matrix<float> screenoo(convSize_p, convSize_p);
	screenoo.set(1.0);
	screen2.putSlice(screenoo,start);
	sj_p->applySquare(screen2, screen2, vb, 0);
	LatticeExpr<Complex> le(screen2);
	twoDPB2.copyData(le);
      }
      
      
      //new one
      /*
      twoDPB2.set(Complex(1.0,0.0));
      sj_p->apply(twoDPB2, twoDPB2, vb, 0); 
      */


      
      // getting rid of beam rise after first null
      /*
	Array<Complex> centerline;
	start=IPosition(4, convSize_p/2, convSize_p/2, 0,0);
	Slicer slic(start, IPosition(4, convSize_p/2, convSize_p-1, 0,0), Slicer::endIsLast);
	//  twoDPB.getSlice(centerline, start, IPosition(4,convSize_p/2-1,1,1,1), True);
	twoDPB.getSlice(centerline, slic, True);
	cout << "shape of centerline " << centerline.shape() << endl;
	Vector<Float> line=amplitude(centerline);
	cout << "line  " << line << endl;
	Int nullpos=convSize_p/2-1;
	for (Int k=4; k< convSize_p/2; ++k){
	//if(line(k) > line(k-1)){
	if(line(k) <  0.001*line(0)){
	nullpos=k-1;
	break;
	}
	}
	cout << "Null is at " << nullpos << endl;
	nullpos*=nullpos;
	Array<Complex> dat;
	Array<Complex> dat2;
	Bool isRef=twoDPB.get(dat);
	Bool isRef2=twoDPB2.get(dat2);
	Matrix<Complex> datMat;
	datMat.reference(dat.reform(IPosition(2,convSize_p, convSize_p)));
	Matrix<Complex> datMat2;
	datMat2.reference(dat2.reform(IPosition(2,convSize_p, convSize_p)));
	for (Int k = 0; k <convSize_p; ++k){
	for(Int j=0; j < convSize_p; ++j){
	if( nullpos < ((j-convSize_p/2)*(j-convSize_p/2)+(k-convSize_p/2)*(k-convSize_p/2))){
	datMat(j,k)=Complex(0);
	datMat2(j,k)=Complex(0);
	}
	}
	
	}
    if(!isRef)
    twoDPB.put(dat);
    if(!isRef2)
    twoDPB2.put(dat2);
      */
      /////
      
      
      ////Tampering by SF function
      /*   
      IPosition cursorShape(4, convSize_p, 1, 1, 1);
      IPosition axisPath(4, 0, 1, 2, 3);
      LatticeStepper lsx(pbShape, cursorShape, axisPath);
      LatticeIterator<Complex> pbix(twoDPB, lsx);
      LatticeIterator<Complex> pb2ix(twoDPB2, lsx);
	   
      for(pbix.reset(), pb2ix.reset(); !pbix.atEnd() ; pbix++, pb2ix++ ) {
	gd.correctX1D(correct1D, pbix.position()(1));
	pbix.rwVectorCursor()*=correct1D;
	correct1D*=correct1D;
	pb2ix.rwVectorCursor()*=correct1D;
      }
      */
      /*
	start=IPosition(4, 0, 0, 0,0);
	IPosition end(4, convSize_p-1, 0, 0,0);
	IPosition startvec(1,convSize_p/2);
	IPosition endvec(1,convSize_p*3/2-1);
	Array<Complex> beamdat=twoDPB.get();
	for(Int k=convSize_p/2; k<3*convSize_p/2; ++k){
	start(1)=k-convSize_p/2;
	end(1)=k-convSize_p/2;
	Vector<Complex> part(beamdat(start,end));
	gd.correctX1D(correct1D, k);
	part*=correct1D(startvec, endvec);
	}
	twoDPB.put(beamdat);
      */
      ///
      /*
	Vector<Double> sampling;
	sampling = dc.increment();
	sampling/=Double(convSampling);
	sampling(0)/=Double(nx)/Double(convSize_p);
	sampling(1)/=Double(ny)/Double(convSize_p);
	dc.setIncrement(sampling);
	coords.replaceCoordinate(dc, directionIndex);
	twoDPB2.setCoordinateInfo(coords);
	twoDPB.setCoordinateInfo(coords);
      */
      //****************
      
      //addBeamCoverage(twoDPB);
      
      if(0){
	ostringstream os1;
	os1 << "Screen_" << vb.fieldId() ;
	PagedImage<float> thisScreen(pbShape, coords, os1.str());
	LatticeExpr<float> le(real(twoDPB));
	thisScreen.copyData(le);
	

      }


      
      // Now FFT and get the result back
      LatticeFFT::cfft2d(twoDPB);
      LatticeFFT::cfft2d(twoDPB2);
      
      // Write out FT of screen as an image
      if(0) {
	CoordinateSystem ftCoords(coords);
	directionIndex=ftCoords.findCoordinate(Coordinate::DIRECTION);
	AlwaysAssert(directionIndex>=0, AipsError);
	dc=coords.directionCoordinate(directionIndex);
	Vector<bool> axes(2); axes(0)=true;axes(1)=true;
	Vector<int> shape(2); shape(0)=convSize_p;shape(1)=convSize_p;
	Coordinate* ftdc=dc.makeFourierCoordinate(axes,shape);
	ftCoords.replaceCoordinate(*ftdc, directionIndex);
	delete ftdc; ftdc=0;
	ostringstream os1;
	os1 << "FTScreen_" << vb.fieldId() ;
	PagedImage<float> thisScreen(pbShape, ftCoords, os1.str());
	LatticeExpr<float> le(abs(twoDPB));
	thisScreen.copyData(le);
      }
    
      convFunc_p=twoDPB.get(true);
      //convFunc/=max(abs(convFunc));
      float maxAbsConvFunc=max(amplitude(convFunc_p));
      
      float minAbsConvFunc=min(amplitude(convFunc_p));
      convSupport_p=-1;
      bool found=false;
      //Bool found2=True;
      //Int trial2=0;
      int trial=0;
      for (trial=convSize_p/2-2;trial>0;trial--) {
	//Searching down a diagonal
	if(abs(convFunc_p(convSize_p/2-trial,convSize_p/2-trial)) >  (1.0e-2*maxAbsConvFunc)) {
	  found=true;
	  trial=int(sqrt(2.0*float(trial*trial)));
	  break;
	}
      }
      /*
	for (trial2=convSize_p/2-2;trial2>0;trial2--) {
	//Searching from centre moving away
	if(abs(convFunc_p(trial2,trial2)) <  (5.0e-2*maxAbsConvFunc)) {
	found2=True;
	break;
	}
	}
	
	if(found2 && (trial2 < trial)){
	trial=trial2;
	found=True;
	}
      */
      if(!found){
	if((maxAbsConvFunc-minAbsConvFunc) > (1.0e-2*maxAbsConvFunc)) 
	  found=true;
	// if it drops by more than 2 magnitudes per pixel
	trial=5;
      }
      
      if(trial < 5) 
	trial=5;
      
      if(found) {
	convSupport_p=int(0.5+float(trial)/float(convSampling))+1;
      }
      else {
	os << "Convolution function is misbehaved - support seems to be zero\n"
	   << "Reasons can be: \nThe image definition not covering one or more of the pointings selected \n"
	   << "Or no unflagged data in a given pointing"
	   << LogIO::EXCEPTION;
      }
      
      // Normalize such that plane 0 sums to 1 (when jumping in
      // steps of convSampling)
      
      double pbSum=0.0;
      for (int iy=-convSupport_p;iy<=convSupport_p;iy++) {
	for (int ix=-convSupport_p;ix<=convSupport_p;ix++) {
	  Complex val=convFunc_p(ix*convSampling+convSize_p/2,
				 iy*convSampling+convSize_p/2);
	  pbSum+=real(val);
	  //pbSum+=sqrt(real(val)*real(val)+ imag(val)*imag(val));
	}
      }
      

      if(pbSum>0.0) {
	convFunc_p*=Complex(1.0/pbSum,0.0);
      }
      else {
	os << "Convolution function integral is not positive"
	   << LogIO::EXCEPTION;
      }
      
      //##########################################
      os << "Convolution support = " << convSupport_p
	 << " pixels in Fourier plane"
	 << LogIO::POST;
      
      convSupportBlock_p.resize(actualConvIndex_p+1);
      convSizes_p.resize(actualConvIndex_p+1);
      //Only one beam for now...but later this should be able to
      // take all the beams for the different antennas.
      convSupportBlock_p[actualConvIndex_p] = std::make_shared<Vector<int>>(1);
      convSizes_p[actualConvIndex_p] = std::make_shared<Vector<int>>(1);
      (*(convSupportBlock_p[actualConvIndex_p]))[0]=convSupport_p;
      convFunctions_p.resize(actualConvIndex_p+1);
      convWeights_p.resize(actualConvIndex_p+1);
      convFunctions_p[actualConvIndex_p] = std::make_shared<Cube<Complex>>();
      convWeights_p[actualConvIndex_p] = std::make_shared<Cube<Complex>>();
      int newConvSize=2*(convSupport_p+2)*convSampling;
      //NEED to chop this right ...and in the centre
      if(newConvSize < convSize_p){
	IPosition blc(2, (convSize_p/2)-(newConvSize/2),
		      (convSize_p/2)-(newConvSize/2));
	IPosition trc(2, (convSize_p/2)+(newConvSize/2-1),
		      (convSize_p/2)+(newConvSize/2-1));
	convFunctions_p[actualConvIndex_p]->resize(newConvSize, newConvSize, 1);
	convFunctions_p[actualConvIndex_p]->xyPlane(0)=convFunc_p(blc,trc);
	convSize_p=newConvSize;
	convWeights_p[actualConvIndex_p]->resize(newConvSize, newConvSize, 1);
	convWeights_p[actualConvIndex_p]->xyPlane(0)=twoDPB2.get(true)(blc,trc)*Complex(1.0/pbSum,0.0);
	
	convFunc_p.resize();//break any reference
	weightConvFunc_p.resize();
	convFunc_p.reference(convFunctions_p[actualConvIndex_p]->xyPlane(0));
	weightConvFunc_p.reference(convWeights_p[actualConvIndex_p]->xyPlane(0));
	(*convSizes_p[actualConvIndex_p])[0]=convSize_p;
      }
      else{
	convFunctions_p[actualConvIndex_p]->resize(convSize_p, convSize_p,1);
	convFunctions_p[actualConvIndex_p]->xyPlane(0)=convFunc_p;
      }
      
      doneMainConv_p=true;
      convSave_p.resize();
      weightSave_p.resize();
      convSave_p= convFunc_p;
      weightSave_p= weightConvFunc_p;
      
    }
    else{
      convSupportBlock_p.resize(actualConvIndex_p+1);
      convSizes_p.resize(actualConvIndex_p+1);
      convSupportBlock_p[actualConvIndex_p] = std::make_shared<Vector<int>>(1);
      convSizes_p[actualConvIndex_p] = std::make_shared<Vector<int>>(1);
      (*(convSupportBlock_p[actualConvIndex_p]))[0]=convSupport_p;
      (*convSizes_p[actualConvIndex_p])[0]=convSize_p;
      convFunctions_p.resize(actualConvIndex_p+1);
      convWeights_p.resize(actualConvIndex_p+1);
      convFunctions_p[actualConvIndex_p] = std::make_shared<Cube<Complex>>();
      convWeights_p[actualConvIndex_p] = std::make_shared<Cube<Complex>>();
      
      convFunctions_p[actualConvIndex_p]->resize(convSize_p, convSize_p,1);
      (convFunctions_p[actualConvIndex_p]->xyPlane(0))=convSave_p;
      convWeights_p[actualConvIndex_p]->resize(convSize_p, convSize_p, 1);
      (convWeights_p[actualConvIndex_p]->xyPlane(0))=weightSave_p;
    }
    //Apply the shift phase gradient

    for (int iy=0;iy<convSize_p;iy++) {
      Complex phy(cos(double(iy-convSize_p/2)*pixFieldDir(1)),sin(double(iy-convSize_p/2)*pixFieldDir(1))) ;
      for (int ix=0;ix<convSize_p;ix++) {
	Complex phx(cos(double(ix-convSize_p/2)*pixFieldDir(0)),sin(double(ix-convSize_p/2)*pixFieldDir(0))) ;
	(*(convFunctions_p[actualConvIndex_p]))(ix,iy,0)= (*(convFunctions_p[actualConvIndex_p]))(ix,iy,0)*phx*phy;
	(*(convWeights_p[actualConvIndex_p]))(ix,iy,0)= (*(convWeights_p[actualConvIndex_p]))(ix,iy,0)*phx*phy;

      }
    }
    convFunc.reference(*(convFunctions_p[actualConvIndex_p]));
    weightConvFunc.reference(*(convWeights_p[actualConvIndex_p]));
    convsize=Vector<int>(1,convSize_p);
    convSupport=Vector<int>(1,convSupport_p);
    
    
  }


  void SimplePBConvFunc::setSkyJones(SkyJones* sj){
    sj_p=sj;
  }

  bool SimplePBConvFunc::checkPBOfField(const VisBuffer& vb){
    int fieldid=vb.fieldId();
    int msid=vb.msId();
    if(convFunctionMap_p.size() > 0){
      if ((fluxScale_p.shape()[3] != nchan_p) || (fluxScale_p.shape()[2] != npol_p)){
	convFunctionMap_p.clear();
      }
    }
    std::string mapid=casacore::ValueToString(msid)+std::string("_")+casacore::ValueToString(fieldid);
    if(convFunctionMap_p.empty()){
      convFunctionMap_p.insert(std::make_pair(mapid, 0));    
      actualConvIndex_p=0;
      fluxScale_p=TempImage<float>(IPosition(4,nx_p,ny_p,npol_p,nchan_p), csys_p);
      filledFluxScale_p=false;
      fluxScale_p.set(0.0);
      return false;
    }
    
    if(convFunctionMap_p.find(mapid) == convFunctionMap_p.end()){
      actualConvIndex_p=convFunctionMap_p.size();
      convFunctionMap_p.insert(std::make_pair(mapid, actualConvIndex_p));
      return false;
    }
    else{
      actualConvIndex_p=convFunctionMap_p.at(mapid);
      convFunc_p.resize(); // break any reference
      weightConvFunc_p.resize(); 
      //Here we will need to use the right xyPlane for different PA range.
      convFunc_p.reference(convFunctions_p[actualConvIndex_p]->xyPlane(0));
      weightConvFunc_p.reference(convWeights_p[actualConvIndex_p]->xyPlane(0));
      //Again this for one time of antenna only later should be fixed for all 
      // antennas independently
      convSupport_p=(*convSupportBlock_p[actualConvIndex_p])[0];
      convSize_p=(*convSizes_p[actualConvIndex_p])[0];

  }
 
 return true;



  }

  ImageInterface<float>&  SimplePBConvFunc::getFluxScaleImage(){

    if(!filledFluxScale_p){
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
      /*
      if(0) {
	ostringstream os2;
	os2 << "ALL_" << "BEAMS" ;
	PagedImage<Float> thisScreen2(fluxScale_p.shape(), fluxScale_p.coordinates(), String(os2));
	thisScreen2.copyData(fluxScale_p);
      }
      */

      filledFluxScale_p=true;
    }
      

    return fluxScale_p;
  }

  void SimplePBConvFunc::addPBToFlux(const VisBuffer& vb){
    TempImage<float> thispb(fluxScale_p.shape(), fluxScale_p.coordinates());
    thispb.set(1.0);
    sj_p->applySquare(thispb, thispb, vb, 0);
    LatticeExpr<float> le(fluxScale_p+thispb);
    fluxScale_p.copyData(le);

    if(0) {
	ostringstream os1;
	os1 << "SINGLE_" << vb.fieldId() ;
	PagedImage<float> thisScreen(fluxScale_p.shape(), fluxScale_p.coordinates(), os1.str());
	thisScreen.copyData(thispb);
	ostringstream os2;
	os2 << "ALL_" << vb.fieldId() ;
	PagedImage<float> thisScreen2(fluxScale_p.shape(), fluxScale_p.coordinates(), os2.str());
	thisScreen2.copyData(fluxScale_p);
      }


  }

  void SimplePBConvFunc::sliceFluxScale(int npol) {
     IPosition fshp=fluxScale_p.shape();
     if (fshp(2)>npol){
       npol_p=npol;
       // use first npol planes...
       IPosition blc(4,0,0,0,0);
       IPosition trc(4,fluxScale_p.shape()(0)-1, fluxScale_p.shape()(1)-1,npol-1,fluxScale_p.shape()(3)-1);
       Slicer sl=Slicer(blc, trc, Slicer::endIsLast);
       //writeable if possible
       SubImage<float> fluxScaleSub = SubImage<float> (fluxScale_p, sl, true);
       fluxScale_p = TempImage<float>(fluxScaleSub.shape(),fluxScaleSub.coordinates());
       LatticeExpr<float> le(fluxScaleSub);
       fluxScale_p.copyData(le);
     }
  }

} //# NAMESPACE CASACORE - END







