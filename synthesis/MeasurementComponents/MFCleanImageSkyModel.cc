//# MFCleanImageSkyModel.cc: Implementation of MFCleanImageSkyModel class
//# Copyrighogt (C) 1996,1997,1998,1999,2000,2001,2002,2003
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

#include <casacore/casa/Arrays/ArrayMath.h>
#include <cfloat>
#include <string>
#include <casacore/casa/Arrays/ArrayLogical.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <synthesis/MeasurementComponents/MFCleanImageSkyModel.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/images/Images/SubImage.h>
#include <casacore/images/Regions/ImageRegion.h>
#include <casacore/images/Regions/WCBox.h>
#include <casacore/casa/OS/File.h>
#if defined(casacore)
#include <casacore/lattices/LEL/LatticeExpr.h>
#include <casacore/lattices/LEL/LatticeExprNode.h>
#include <casacore/lattices/LRegions/RegionType.h>
#include <casacore/lattices/LRegions/LCBox.h>
#else
#include <casacore/lattices/LEL/LatticeExpr.h>
#include <casacore/lattices/LEL/LatticeExprNode.h>
#include <casacore/lattices/LRegions/RegionType.h>
#include <casacore/lattices/LRegions/LCBox.h>
#endif
#include <casacore/lattices/Lattices/LatticeStepper.h>
#include <casacore/lattices/Lattices/LatticeIterator.h>
#include <casacore/lattices/Lattices/SubLattice.h>

#include <synthesis/MeasurementEquations/SkyEquation.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Utilities/Assert.h>
#include <memory>

#include <casacore/casa/sstream.h>

#include <casacore/casa/Logging/LogMessage.h>
#include <casacore/casa/Logging/LogSink.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/BasicSL/Constants.h>

#include <msvis/MSVis/StokesVector.h>
#include <synthesis/MeasurementEquations/ConvolutionEquation.h>
#include <synthesis/MeasurementEquations/ClarkCleanModel.h>



namespace casacore {

#define NEED_UNDERSCORES
#if defined(NEED_UNDERSCORES)
#define hclean hclean_
#define maximg maximg_
#endif
extern "C" {
  void hclean(float*, float*, float*, int*, float*, int*, int*, int*,
              int*, int*, int*, int*, int*, int*, int*, float*, float*,
              float*, void *, void *);
};
extern "C" {
  void maximg(float*, int*, float*, int*, int*, int*, float*, float*);
};

// This is defined in HogbomCleanImageSkyModel.cc
void HogbomCleanImageSkyModelstopnow (int *yes);

// This is defined in HogbomCleanImageSkyModel.cc
void HogbomCleanImageSkyModelmsgput(int* npol, int* pol, int* iter, int* px, int* py, float* fMaxVal);


int MFCleanImageSkyModel::add(ImageInterface<float>& image,
			      const int maxNumXfr)
{
  return CleanImageSkyModel::add(image, maxNumXfr);
};

bool MFCleanImageSkyModel::addMask(int image,
				   ImageInterface<float>& mask)
{
  return CleanImageSkyModel::addMask(image, mask);
};

bool MFCleanImageSkyModel::addResidual(int image,
				       ImageInterface<float>& residual)
{
  return ImageSkyModel::addResidual(image, residual);
};

// Clean solver
bool MFCleanImageSkyModel::solve(SkyEquation& se) {


  LogIO os(LogOrigin("MFCleanImageSkyModel","solve"));
  bool converged=true;
  //Make the PSFs, one per field
  /*back out for now
  if(modified_p){ 
      blankOverlappingModels();
      makeNewtonRaphsonStep(se, False);
  }
  if(numberIterations() < 1){
      // Why waste the time to set up
      return True;
  }
  */

  if(!donePSF_p) {
    makeApproxPSFs(se);
  }

  // Validate PSFs for each field
  Vector<float> psfmax(numberOfModels()); psfmax=0.0;
  Vector<float> psfmaxouter(numberOfModels()); psfmaxouter=0.0;
  Vector<float> psfmin(numberOfModels()); psfmin=1.0;
  Vector<float> resmax(numberOfModels());
  Vector<float> resmin(numberOfModels());
  int psfpatch=51;
  float maxSidelobe=0.0;
  int model;
  os << LogIO::NORMAL1;   // Loglevel INFO
  for (model=0;model<numberOfModels();model++) {
    if(isSolveable(model)) {
      
      IPosition blc(PSF(model).shape().nelements(), 0);
      IPosition trc(PSF(model).shape()-1);
      blc(2) = 0;  trc(2) = 0;
      blc(3) = 0;  trc(3) = 0;

      float maxMaxPSF=max(PSF(model)).getFloat();
      SubLattice<float> subPSF;
      int k =0;
      int numchan= PSF(model).shape()(3);
      //PSF of first non zero plane
      while(psfmax(model) < (0.8*maxMaxPSF) && k< numchan){
        blc(3)= k;
	trc(3)=k;
	LCBox onePlane(blc, trc, PSF(model).shape());
	subPSF=SubLattice<float> ( PSF(model), onePlane, true);
	{
	  LatticeExprNode node = max(subPSF);
	  psfmax(model) = node.getFloat();
	}
	++k;
      }
      {
	LatticeExprNode node = min(subPSF);
	psfmin(model) = node.getFloat();
      }
      // 4 pixels:  pretty arbitrary, but only look for sidelobes
      // outside the inner (2n+1) * (2n+1) square
      int ncent=4;
      {//locate peak size
	CoordinateSystem cs=PSF(model).coordinates();
	Vector<std::string> unitas=cs.worldAxisUnits();
	unitas(0)="arcsec";
	unitas(1)="arcsec";
	cs.setWorldAxisUnits(unitas);
	//Get the minimum increment in arcsec
	double incr=abs(min(cs.increment()(0), cs.increment()(1)));
	if(incr > 0.0){
	  ncent=max(ncent, int(ceil(beam(model)[0]/incr)));
	  ncent=max(ncent, int(ceil(beam(model)[1]/incr)));
	}
      }
      psfpatch=3*ncent+1;
   
      psfmaxouter(model) = maxOuter(subPSF, ncent);  
      os << "Model " << model << ": max, min, maxOuter PSF = "
	 << psfmax(model) << ", " << psfmin(model) << ", " <<
	psfmaxouter(model) << endl;
      if(abs(psfmin(model))>maxSidelobe) maxSidelobe=abs(psfmin(model));
      if(psfmaxouter(model) > maxSidelobe) maxSidelobe= psfmaxouter(model );
      //      os << "     : PSFPatch = " << psfpatch << LogIO::POST;
    }
  }
  os << LogIO::POST;
	
  float absmax=threshold();
  float oldabsmax=static_cast<double>(FLT_MAX);
  float cycleThreshold=0.0;
  Block< Vector<int> > iterations(numberOfModels());
  int maxIterations=0;
  int oldMaxIterations=0;
    
  // Loop over major cycles
  int cycle=0;
  bool stop=false;
  bool diverging=false;

  if (displayProgress_p) {
    progress_p = new ClarkCleanProgress( pgplotter_p );
  } else {
    progress_p = 0;
  }
  
  //Making the mask matrices
  int nmodels=numberOfModels();
  Block< Vector<int> > xbeg(nmodels), ybeg(nmodels), xend(nmodels),
                       yend(nmodels);
  Vector<bool> isCubeMask(nmodels);
  isCubeMask.set(false);
  int nx, ny;
  int npol=image(0).shape()(2);
  int nchan=image(0).shape()(3);
  int polloop=1;
  Vector<std::string> stokesID(npol, "");
  if (!doPolJoint_p) {
    polloop=npol;
    CoordinateSystem cs=image(0).coordinates();
    int stokesindex=cs.findCoordinate(Coordinate::STOKES);
    StokesCoordinate stcoord=cs.stokesCoordinate(stokesindex);
    for (int jj=0; jj < npol ; ++jj){
      stokesID(jj)=Stokes::name(Stokes::type(stcoord.stokes()(jj)));      
    }
  }

  //merge the overlapping part of the masks if any
  mergeOverlappingMasks();
  

  Block<Matrix<float> *>  lmaskCube(nmodels*nchan);

  for (model=0;model<numberOfModels();model++) {
    
    nx=image(model).shape()(0);
    ny=image(model).shape()(1);
    npol=image(model).shape()(2);
    nchan=image(model).shape()(3);
    xbeg[model].resize(nchan);
    xend[model].resize(nchan);
    ybeg[model].resize(nchan);
    yend[model].resize(nchan);
    for (int chan=0; chan < nchan; ++chan){
      xbeg[model][chan]=0;
      ybeg[model][chan]=0;
      xend[model][chan]=nx-1;
      yend[model][chan]=ny-1;
      lmaskCube[chan*nmodels+model]=0;
    }
    if(hasMask(model)){
      int mx=mask(model).shape()(0);
      int my=mask(model).shape()(1);
      int mpol=mask(model).shape()(2);
      if((mx != nx) || (my != ny) || (mpol != npol)){
	throw(AipsError("Mask image shape is not the same as dirty image"));
      }
      LatticeStepper mls(mask(model).shape(),
		       IPosition(4, nx, ny, 1, 1),
		       IPosition(4, 0, 1, 2, 3));
      RO_LatticeIterator<float>maskli(mask(model), mls);
      maskli.reset();
      if(nchan > 1){
	if(nchan==mask(model).shape()(3)){
	  isCubeMask[model]=true;
	  for (int chan=0; chan < nchan; ++chan){
	    if(lmaskCube[chan*nmodels+model]) 
	      delete lmaskCube[chan*nmodels+model];
	    lmaskCube[chan*nmodels+model]=0;
	    lmaskCube[chan*nmodels+model]=makeMaskMatrix(nx,ny, maskli, 
							   xbeg[model][chan],
							   xend[model][chan],
							   ybeg[model][chan],
							   yend[model][chan]);
	    maskli++;
	  }
	}
	else{
	  //Using first plane mask
	  if(lmaskCube[model]) 
	    delete lmaskCube[model];
	  lmaskCube[model]=0;
	  lmaskCube[model]=makeMaskMatrix(nx,ny, maskli, 
					  xbeg[model][0],
					  xend[model][0],
					  ybeg[model][0],
					  yend[model][0]);
	  for (int chan=1; chan < nchan; ++chan){
	    xbeg[model][chan]=xbeg[model][0];
	    ybeg[model][chan]=ybeg[model][0];
	    xend[model][chan]=xend[model][0];
	    yend[model][chan]=yend[model][0];
	  }

	}
      }
      else{
	if(lmaskCube[model]) 
	  delete lmaskCube[model];
	lmaskCube[model]=0;
	lmaskCube[model]=makeMaskMatrix(nx,ny, maskli, 
					xbeg[model][0],
					xend[model][0],
					ybeg[model][0],
					yend[model][0]);


      }
    }



  }

    
  float maxggS=0.0;
  bool lastCycleWriteModel=false;

  while(absmax>=threshold()&&maxIterations<numberIterations()&&!stop && !diverging) {
    os << LogIO::NORMAL
       << "*** Starting major cycle " << cycle
       << LogIO::POST; // Loglevel PROGRESS
    cycle++;

    // Make the residual images. We do an incremental update
    // for cycles after the first one. If we have only one
    // model then we use convolutions to speed the processing
    os << LogIO::NORMAL2 << "Making residual images for all fields" << LogIO::POST; // Loglevel PROGRESS
    if(modified_p){ 
      blankOverlappingModels();
      makeNewtonRaphsonStep(se, false);
      //makeNewtonRaphsonStep(se, (cycle>1));
    }

    if(numberIterations() < 1){
      // Why waste the time to set up
      return true;
    }
    

    if(0) {
      ostringstream name;
      name << "Residual" << cycle;
      PagedImage<float> thisCycleImage(residual(0).shape(),
				       residual(0).coordinates(),
				       name.str());
      thisCycleImage.copyData(residual(0));
    }

    if(cycle==1) {
      for (int model=0;model<numberOfModels();model++) {
	LatticeExprNode LEN = max(LatticeExpr<float>(ggS(model)));
	float thisMax = LEN.getFloat();
	if(thisMax>maxggS) maxggS=thisMax;
	if(0) {
	  ostringstream name;
	  name << "ggS";
	  PagedImage<float> thisImage(residual(0).shape(),
				      residual(0).coordinates(),
				      name.str());
	  thisImage.copyData(ggS(0));
	}
      }
      os << LogIO::NORMAL1 // Loglevel INFO
         << "Maximum sensitivity = " << 1.0/sqrt(maxggS)
	 << " Jy/beam" << LogIO::POST;
    }

    if(0) {
      ostringstream name;
      name << "ggSxResidual" << cycle;
      PagedImage<float> thisCycleImage(residual(0).shape(),
				       residual(0).coordinates(),
				       name.str());
      thisCycleImage.copyData(LatticeExpr<float>(sqrt(ggS(0)/maxggS)*residual(0)));
    }

    absmax=maxField(resmax, resmin);
    if(cycle >1){
      //check if its 5% above previous value 
      if(absmax < 1.000005*oldabsmax)
	oldabsmax=absmax;
      else{
	diverging=true;
	os << LogIO::WARN 
         << "Clean not converging   "  << LogIO::POST;
      }
    }

    os << LogIO::NORMAL1; // Loglevel INFO
    for (model=0;model<numberOfModels();model++) {
      os << "Model " << model << ": max, min (weighted) residuals = "
	 << resmax(model) << ", " << resmin(model) << endl;
    }
    os << LogIO::POST;

    // Can we stop?
    if(absmax<threshold()) {
      os << LogIO::NORMAL // Loglevel PROGRESS
         << "Reached stopping peak residual = " << absmax << LogIO::POST;
      stop=true;
      if(cycle >1)
	lastCycleWriteModel=true;
    }
    else if(!diverging) {
      
    
      // Calculate the threshold for this cycle. Add a safety factor

      // fractionOfPsf controls how deep the cleaning should go. 
      // There are two user-controls.
      //  cycleFactor_p : scale factor for the PSF sidelobe level. 
      //                         1 : clean down to the psf sidelobe level
      //                         <1 : go deeper
      //                         >1 : shallower : stop sooner.
      //                          Default : 1.5
      //  cycleMaxPsfFraction_p : scale factor as a fraction of the PSF peak
      //                                     must be 0.0 < xx < 1.0 (obviously)
      //                                     Default : 0.8
      float fractionOfPsf = min(cycleMaxPsfFraction_p, cycleFactor_p * maxSidelobe);
      if (fractionOfPsf > (float)0.8)
	{
	  //          os << LogIO::WARN << "PSF fraction for threshold computation is too high : " << fractionOfPsf << ".  Forcing to 0.8 to ensure that the threshold is smaller than the peak residual !" << LogIO::POST;
          os << LogIO::NORMAL << "Current values of max-PSF-fraction, cycle-factor and max PSF sidelobe level result in a stopping threshold more than 80% of the peak residual. Forcing the maximum threshold to 80% of the peak." << LogIO::POST;
          fractionOfPsf = 0.8;   // painfully slow!
	}

      os << LogIO::NORMAL << "The minor-cycle threshold is MAX[ 0.95 x " << threshold()  << "  ,   peak residual x " << fractionOfPsf  <<  " ] " << LogIO::POST;

      cycleThreshold=max(0.95*threshold(), fractionOfPsf * absmax);
      os << LogIO::NORMAL << "Maximum residual = " << absmax // Loglevel INFO
         << ", cleaning down to " << cycleThreshold << LogIO::POST;
      
      for (model=0;model<numberOfModels();model++) {
	
	nx=image(model).shape()(0);
	ny=image(model).shape()(1);
	npol=image(model).shape()(2);
	nchan=image(model).shape()(3);
	
	int npolcube=npol;
	if(!doPolJoint_p){
	  npolcube=1;
	}
	if(cycle==1) {
	  if(doPolJoint_p)
	    iterations[model].resize(nchan);
	  else
	    iterations[model].resize(nchan*npol);
	  iterations[model].resize(nchan*npol);
	  iterations[model]=0;
	}
	  
	// Initialize delta image
        deltaImage(model).set(0.0);

	// Only process solveable models
	if(isSolveable(model)) {
	  

          if((abs(resmax(model))>cycleThreshold)||
	     (abs(resmin(model))>cycleThreshold)) {

	    os << LogIO::NORMAL
               << "Processing model " << model
               << LogIO::POST; // Loglevel PROGRESS
	    
	    IPosition onePlane(4, nx, ny, 1, 1);
	    IPosition oneCube(4, nx, ny, npolcube, 1);
	    
	    //AlwaysAssert((npol==1)||(npol==2)||(npol==4), AipsError);
	    
	    // Loop over all channels. We only want the PSF for the first
	    // polarization so we iterate over polarization LAST

	    LatticeStepper psfls(PSF(model).shape(), onePlane,
				 IPosition(4,0,1,3,2));
	    RO_LatticeIterator<float> psfli(PSF(model),psfls);

	    LatticeStepper fsls(ggS(model).shape(), oneCube,
				IPosition(4,0,1,3,2));
	    RO_LatticeIterator<float> ggSli(ggS(model),fsls);

	    LatticeStepper ls(image(model).shape(), oneCube,
			      IPosition(4, 0, 1, 3, 2));
	    LatticeIterator<float> imageStepli(residual(model), ls);
	    LatticeIterator<float> imageli(image(model), ls);
	    LatticeIterator<float> deltaimageli(deltaImage(model), ls);
	    
	      // If we are using a mask: assign the first ones
	    Matrix<float> maskArray;
	    bool domask=false;
	    if(hasMask(model)) {
	      maskArray.resize();
	      //maskArray.resize(lmaskCube[model]->shape());
	      maskArray.reference(*(lmaskCube[model]));
	      domask=true;
	    }

	    // Now clean each channel
	    int chan=0;
	    int ipol=0;
	    for (imageStepli.reset(),imageli.reset(),psfli.reset(),
		   deltaimageli.reset(),ggSli.reset();
		 !imageStepli.atEnd();
		 imageStepli++,imageli++,psfli++,deltaimageli++,
		   ggSli++,chan++) {
	      if(!doPolJoint_p){
		if(chan==0){
		  os << LogIO::NORMAL // Loglevel PROGRESS
                     << "Doing stokes "<< stokesID(ipol) << " image" <<LogIO::POST;
		}
		if(chan==nchan){
		  chan=0;
		  psfli.reset();
		  ++ipol;
		  os << LogIO::NORMAL2 // Loglevel PROGRESS
                     << "Doing stokes "<< stokesID(ipol) << " image" <<LogIO::POST;
		}
	      }
	      if(hasMask(model) && isCubeMask[model] && chan >0) {
		maskArray.reference(*(lmaskCube[chan*nmodels+model])); 
	      }
	      
	      if(psfmax(model)>0.0) {

		if(nchan>1) {
		  os << LogIO::NORMAL // Loglevel PROGRESS
                     << "Processing channel "<<chan<<" of "<<nchan<<LogIO::POST;
		}

		// Renormalize by the weights 
		Matrix<float> wmask(nx, ny, 0.0);
		//Trouble..
		Array<float>  residu(imageStepli.cursor());
		Cube<float> resid(residu.nonDegenerate(3));
		Cube<float> weight(sqrt(ggSli.cursor().nonDegenerate(3)/maxggS));


		for (int iy=0;iy<ny;iy++) {
		  for (int ix=0;ix<nx;ix++) {
		    for (int pol=0;pol<npolcube;pol++) {
		      //resid(ix,iy,pol)*=weight(ix,iy,pol);
		      if(weight(ix,iy,pol)>0.01) {
			wmask(ix,iy)=1.0;
		      }
		    }
		  }
		}
		if (domask) {
		  wmask*=maskArray;
		}
		bool delete_its;
		float* limageStep_data=resid.getStorage(delete_its);

		if (itsSubAlgorithm == "hogbom") {
		  bool delete_itdi, delete_itp, delete_itm;
		  float *ldeltaimage_data;
		  ldeltaimage_data=deltaimageli.rwCursor().getStorage(delete_itdi);
		  const float *lpsf_data(0), *lmask_data(0);
		  lmask_data=wmask.getStorage(delete_itm);
		  lpsf_data=psfli.cursor().getStorage(delete_itp);
		  int niter=numberIterations();
		  int starting_iteration = iterations[model](chan*npolcube+ipol);
		  int ending_iteration;

		  float g=gain();
		  float thres=cycleThreshold;
		  int fxbeg=xbeg[model][chan]+1;
		  int fxend=xend[model][chan]+1;
		  int fybeg=ybeg[model][chan]+1;
		  int fyend=yend[model][chan]+1;

		  int domaskI=1;
		  hclean(ldeltaimage_data, limageStep_data, (float*)lpsf_data,
			 &domaskI, (float*)lmask_data,
			 &nx, &ny, &npolcube,
			 &fxbeg, &fxend, &fybeg, &fyend, &niter,
			 &starting_iteration, &ending_iteration,
			 &g, &thres, &cycleSpeedup_p,
			 (void*) &HogbomCleanImageSkyModelmsgput,
			 (void*) &HogbomCleanImageSkyModelstopnow);

		  os << LogIO::NORMAL // Loglevel PROGRESS
                     << "Finished Hogbom clean inner cycle " << LogIO::POST;
		  
		  imageStepli.rwCursor().putStorage (limageStep_data, delete_its);
		  deltaimageli.rwCursor().putStorage (ldeltaimage_data, delete_itdi);
		  
		  Cube<float> step(deltaimageli.rwCursor().nonDegenerate(3));
		  ///Need to go
		  /*
		  for (Int iy=0;iy<ny;iy++) {
		    for (Int ix=0;ix<nx;ix++) {
		      for (Int pol=0;pol<npol;pol++) {
			if(weight(ix,iy,pol)>0.0) {
			  step(ix,iy,pol)/=weight(ix,iy,pol);
			} 
		      }
		    }
		  }
		  deltaimageli.rwCursor()=step.addDegenerate(1);    
		  */ 	  
		  /////
		  //imageli.rwCursor()+=deltaimageli.cursor();
		  psfli.cursor().freeStorage (lpsf_data, delete_itp);
		  if (domask) {
		    maskArray.freeStorage (lmask_data, delete_itm);
		  }		  
		  iterations[model](chan*npolcube+ipol) = ending_iteration;
		  maxIterations=(iterations[model](chan*npolcube+ipol)>maxIterations) ?
		    iterations[model](chan*npolcube+ipol) : maxIterations;
		  modified_p=true;
		  
		} else {  // clark is the default for now
		  
		  // Now make a convolution equation for this
		  // residual image and psf and then clean it
		  ConvolutionEquation eqn(psfli.matrixCursor(),
					  residu);
		  deltaimageli.rwCursor().set(float(0.0));
		  ClarkCleanModel cleaner(deltaimageli.rwCursor());
		  cleaner.setMask(wmask);
		  cleaner.setGain(gain());
		  cleaner.setNumberIterations(numberIterations());
		  cleaner.setInitialNumberIterations(iterations[model](chan*npolcube+ipol));
		  cleaner.setThreshold(cycleThreshold);
		  cleaner.setPsfPatchSize(IPosition(2,psfpatch)); 
		  cleaner.setMaxNumberMajorCycles(10);
		  cleaner.setHistLength(1024);
		  cleaner.setMaxNumPix(32*1024);
		  cleaner.setChoose(false);
		  cleaner.setCycleSpeedup(cycleSpeedup_p);
		  cleaner.setSpeedup(0.0);
		  if ( displayProgress_p ) {
		    cleaner.setProgress( *progress_p );
		  }
		  cleaner.singleSolve(eqn, residu);
		  iterations[model](chan*npolcube+ipol)=cleaner.numberIterations();
		  maxIterations=(iterations[model](chan*npolcube+ipol)>maxIterations) ?
		    iterations[model](chan*npolcube+ipol) : maxIterations;
		  modified_p=true;
		  
		  cleaner.getModel(deltaimageli.rwCursor());
		  //imageli.rwCursor()+=deltaimageli.cursor();
		  //eqn.residual(imageStepli.rwCursor(), cleaner);
		  
		  os << LogIO::NORMAL // Loglevel PROGRESS
                     <<"Finished Clark clean inner cycle " << LogIO::POST;
		}
		if(maxIterations==0) {
		  stop=true;
		}
		else{
		  stop=false;
		}
                // Upped to NORMAL per CAS-2017.
		// cerr << model << " " << chan << " " << npolcube << " " << ipol 
		//      << " " << iterations.nelements() 
		//      << " " << iterations[0].shape()
		//      << endl;
		os << LogIO::NORMAL << "Clean used " // Loglevel PROGRESS
                   << iterations[model](chan*npolcube+ipol) << " iterations" 
		   << " to approach a threshhold of " << cycleThreshold
		   << LogIO::POST; 
	      }
	    }
	  }
	  else {
	    os << LogIO::NORMAL // Loglevel INFO
               << "No need to clean model " << model
               << ": peak residual below threshhold"
               << LogIO::POST;
	  }
	}
      }

      if(maxIterations != oldMaxIterations){
	oldMaxIterations=maxIterations;
	for(int model=0; model < numberOfModels(); ++model){
	  image(model).copyData( LatticeExpr<float>((image(model))+(deltaImage(model))));
	  os << LogIO::NORMAL << LatticeExprNode(sum(deltaImage(model))).getFloat()  // Loglevel INFO
	     << " Jy <- cleaned in this cycle for  model " 
	     << model << LogIO::POST;
	}

      }
      else {
	os << LogIO::NORMAL
           << "No more iterations left in this major cycle - stopping now"
           << LogIO::POST;
	stop=true;
	converged=true;
      }
    }
    if(0) {
      ostringstream name;
      name << "Delta" << cycle;
      PagedImage<float> thisCycleDeltaImage(residual(1).shape(),
					    residual(1).coordinates(),
					    name.str());
      thisCycleDeltaImage.copyData(deltaImage(1));
    }
  }
  if (progress_p) delete progress_p;
  
  for(model=0; model < nmodels; ++model){
    for(int chan=0; chan < nchan; ++chan){
      if(lmaskCube[chan*nmodels+model] !=0) 
	delete lmaskCube[chan*nmodels+model];
    }
  }
  
  if(modified_p || lastCycleWriteModel) {
    os << LogIO::NORMAL2 // Loglevel PROGRESS
       << "Finalizing residual images for all fields" << LogIO::POST;
    blankOverlappingModels();
    makeNewtonRaphsonStep(se, false, true); //committing model to MS
    restoreOverlappingModels();
    float finalabsmax=maxField(resmax, resmin);
    
    os << LogIO::NORMAL << "Final maximum residual = " << finalabsmax << LogIO::POST; // Loglevel INFO
    converged=(finalabsmax < 1.05 * threshold());
    os << LogIO::NORMAL; // Loglevel INFO
    for (model=0;model<numberOfModels();model++) {
      os << "Model " << model << ": max, min residuals = "
	 << resmax(model) << ", " << resmin(model) << " clean flux " << LatticeExprNode(sum(image(model))).getFloat() << endl;
    }
  }
  else {
    os << LogIO::NORMAL2 // Loglevel PROGRESS
       << "Residual images for all fields are up-to-date" << LogIO::POST;
  }

  os << LogIO::POST;
  if(stop)
    converged=true;

  return(converged);
};
  

void MFCleanImageSkyModel::blankOverlappingModels(){
  if(numberOfModels() == 1) 
    return;
  /////////////////////
  /*
   for (Int model=0;model<(numberOfModels()); ++model) {

    
      LatticeExprNode maxIm=max(deltaImage(model));
      cout << "MAX model " << model << "    " << maxIm.getFloat() << endl;
  }
  */
  //////////////
  for (int model=0;model<(numberOfModels()-1); ++model) {
    CoordinateSystem cs0=image(model).coordinates();
    IPosition iblc0(image(model).shape().nelements(),0);
      
      IPosition itrc0(image(model).shape());
      itrc0=itrc0-int(1);
      LCBox lbox0(iblc0, itrc0, image(model).shape());

      ImageRegion imagreg0(WCBox(lbox0, cs0));
    for (int nextmodel=model+1; nextmodel < numberOfModels(); ++nextmodel){
      CoordinateSystem cs=image(nextmodel).coordinates();
      IPosition iblc(image(nextmodel).shape().nelements(),0);
      
      IPosition itrc(image(nextmodel).shape());
      itrc=itrc-int(1);
      
      LCBox lbox(iblc, itrc, image(nextmodel).shape());

      ImageRegion imagreg(WCBox(lbox, cs));
      try{
	SubImage<float> partToMask(image(model), imagreg, true);
	LatticeRegion latReg=imagreg.toLatticeRegion(image(model).coordinates(), image(model).shape());
	ArrayLattice<bool> pixmask(latReg.get());
	LatticeExpr<float> myexpr(iif(pixmask, 0.0, partToMask) );
	partToMask.copyData(myexpr);

      }
      catch(...){
	//no overlap you think ?
	//cout << "Did i fail " << endl;
	continue;
      }
    
    
      }
    
    
    
  }
}

// test method - reversing blanking of overlapped regions
void MFCleanImageSkyModel::restoreOverlappingModels(){
  LogIO os(LogOrigin("MFCleanImageSkyModel","restoreOverlappingModels"));
  if(numberOfModels() == 1)
    return;
  for (int model=0;model<(numberOfModels()-1); ++model) {
    CoordinateSystem cs0=image(model).coordinates();
    IPosition iblc0(image(model).shape().nelements(),0);
    IPosition itrc0(image(model).shape());
    itrc0=itrc0-int(1);
    LCBox lbox0(iblc0, itrc0, image(model).shape());
    ImageRegion imagreg0(WCBox(lbox0, cs0));

    for (int nextmodel=model+1; nextmodel < numberOfModels(); ++nextmodel){
      CoordinateSystem cs=image(nextmodel).coordinates();
      IPosition iblc(image(nextmodel).shape().nelements(),0);

      IPosition itrc(image(nextmodel).shape());
      itrc=itrc-int(1);

      LCBox lbox(iblc, itrc, image(nextmodel).shape());

      ImageRegion imagreg(WCBox(lbox, cs));
      try{
        SubImage<float> partToMerge(image(nextmodel), imagreg0, true);
        SubImage<float> partToUnmask(image(model), imagreg, true);
        
        LatticeRegion latReg0=imagreg0.toLatticeRegion(image(nextmodel).coordinates(), image(nextmodel).shape());
        LatticeRegion latReg=imagreg.toLatticeRegion(image(model).coordinates(), image(model).shape());
        ArrayLattice<bool> pixmask(latReg.get());
        LatticeExpr<float> myexpr0(iif(pixmask,partToMerge,partToUnmask));
        partToUnmask.copyData(myexpr0);

      }
      catch(AipsError x){
	/*
           os << LogIO::WARN
              << "no overlap or failure of copying the clean components"
              << x.getMesg()
              << LogIO::POST;
	*/
        continue;
      }
    }
  }
}

void MFCleanImageSkyModel::mergeOverlappingMasks(){
  LogIO os(LogOrigin("MFCleanImageSkyModel","restoreOverlappingModels"));
  if(numberOfModels() == 1)
    return;
  for (int model=0;model<(numberOfModels()-1); ++model) {
    if(hasMask(model)){
	CoordinateSystem cs0=mask(model).coordinates();
	IPosition iblc0(mask(model).shape().nelements(),0);
	
	IPosition itrc0(mask(model).shape());
	itrc0=itrc0-int(1);
	LCBox lbox0(iblc0, itrc0, mask(model).shape());
	
	ImageRegion imagreg0(WCBox(lbox0, cs0));
	for (int nextmodel=model+1; nextmodel < numberOfModels(); ++nextmodel){
	  if(hasMask(nextmodel)){
	    CoordinateSystem cs=mask(nextmodel).coordinates();
	    IPosition iblc(mask(nextmodel).shape().nelements(),0);
	    
	    IPosition itrc(mask(nextmodel).shape());
	    itrc=itrc-int(1);
	    
	    LCBox lbox(iblc, itrc, image(nextmodel).shape());
	    
	    ImageRegion imagreg(WCBox(lbox, cs));
	    try{
	      SubImage<float> partToMerge(mask(nextmodel), imagreg0, true);
	      SubImage<float> partToMask(mask(model), imagreg, true);
	      LatticeExpr<float> myexpr0(max(partToMerge,partToMask));
	      partToMask.copyData(myexpr0);
	      partToMerge.copyData(myexpr0);

	    }
	    catch(AipsError x){
	      //most probably no overlap
	      /*
		os << LogIO::WARN
		<< "no overlap or failure of copying the clean components"
		<< x.getMesg()
		<< LogIO::POST;
	      */
	      continue;
	    }
	  }
	}
    }//hasmask(model)
  }
}

// Find maximum residual
float MFCleanImageSkyModel::maxField(Vector<float>& imagemax,
				     Vector<float>& imagemin) {

  LogIO os(LogOrigin("ImageSkyModel","maxField"));
  
  float absmax=0.0;
  imagemax=-1e20;
  imagemin=1e20;

  // Find maximum of ggS for scaling in maximg
  float maxggS=0.0;
  for (int model=0;model<numberOfModels();model++) {
    LatticeExprNode LEN = max(LatticeExpr<float>(ggS(model)));
    float thisMax = LEN.getFloat();
    if(thisMax>maxggS) maxggS=thisMax;
  }

  // Loop over all models
  for (int model=0;model<numberOfModels();model++) {

    // Remember that the residual image can be either as specified
    // or created specially.
    ImageInterface<float>* imagePtr=0;
    if(residual_p[model]) {
      imagePtr=residual_p[model];
    }
    else {
      imagePtr=(ImageInterface<float> *)residualImage_p[model];
    }
    AlwaysAssert(imagePtr, AipsError);
    AlwaysAssert(imagePtr->shape().nelements()==4, AipsError);
    int nx=imagePtr->shape()(0);
    int ny=imagePtr->shape()(1);
    int npol=imagePtr->shape()(2);
    int nchan=imagePtr->shape()(3);

    //    AlwaysAssert((npol==1)||(npol==2)||(npol==4), AipsError);
    
    // Loop over all channels
    IPosition oneSlab(4, nx, ny, npol, 1);
    LatticeStepper ls(imagePtr->shape(), oneSlab, IPosition(4, 0, 1, 2, 3));
    IPosition onePlane(4, nx, ny, 1, 1);
    LatticeStepper fsls(ggS(model).shape(), oneSlab,
			IPosition(4,0,1,2,3));
    RO_LatticeIterator<float> ggSli(ggS(model),fsls);
    LatticeIterator<float> imageli(*imagePtr, ls);
    
    // If we are using a mask then reset the region to be
    // cleaned
    Array<float> maskArray;
    RO_LatticeIterator<float> maskIter;
    bool cubeMask=false;
    
    int domask=0;
    if(hasMask(model)) {
      int mx=mask(model).shape()(0);
      int my=mask(model).shape()(1);
      int mpol=mask(model).shape()(2);
      int nMaskChan=0;
      if(mask(model).shape().nelements()==4){
	nMaskChan=mask(model).shape()(3);
      }
      if( (nchan >1) && nMaskChan==nchan)
	cubeMask=true;
      if((mx != nx) || (my != ny) || (mpol != npol)){
	throw(AipsError("Mask image shape is not the same as dirty image"));
      }
      LatticeStepper mls(mask(model).shape(), oneSlab,
			 IPosition(4, 0, 1, 2, 3));
      
      RO_LatticeIterator<float> maskli(mask(model), mls);
      maskli.reset();
      maskIter=maskli;
      if (maskli.cursor().shape().nelements() > 1) {
	domask=1;
	maskArray=maskli.cursor();
      }
    }
    
    int chan=0;
    float imax, imin;
    imax=-1E20; imagemax(model)=imax;
    imin=+1E20; imagemin(model)=imin;

    for (imageli.reset(),ggSli.reset();!imageli.atEnd();imageli++,ggSli++,chan++) {
      float fmax, fmin;
      bool delete_its;
      bool delete_its2;
      // Renormalize by the weights
      if(cubeMask){
	if(maskIter.cursor().shape().nelements() > 1){
	  domask=1;
	  maskArray=maskIter.cursor();
	}
	maskIter++;
	
      }
      
      Cube<float> weight(sqrt(ggSli.cursor().nonDegenerate(3)/maxggS));
      Cube<float>resid(imageli.cursor().nonDegenerate(3));
      for (int pol=0;pol<npol;pol++) {
	for (int iy=0;iy<ny;iy++) {
	  for (int ix=0;ix<nx;ix++) {
	    resid(ix,iy,pol)*=weight(ix,iy,pol);
	  }
	}
      }
      const float* limage_data=resid.getStorage(delete_its);
      const float* lmask_data=maskArray.getStorage(delete_its2);
      maximg((float*)limage_data, &domask, (float*)lmask_data,
	     &nx, &ny, &npol, &fmin, &fmax);

      
      resid.freeStorage(limage_data, delete_its);
      maskArray.freeStorage(lmask_data, delete_its2);
      if(fmax<0.99*imax) fmax=0.0;
      if(fmin>0.99*imin) fmin=0.0;
      if(abs(fmax)>absmax) absmax=abs(fmax);
      if(abs(fmin)>absmax) absmax=abs(fmin);
      if(fmin<imagemin(model)) imagemin(model)=fmin;
      if(fmax>imagemax(model)) imagemax(model)=fmax;
    }
  }
  return absmax;
};
    

float MFCleanImageSkyModel::maxOuter(Lattice<float> & lat, const unsigned int nCenter )
{
  float myMax=0.0;
  float myMin=0.0;

  /*
  TempLattice<Float>  mask(lat.shape());
  mask.set(1.0);

  IPosition pos(4,0,0,0,0 );
  uInt nxc = lat.shape()(0)/2;
  uInt nyc = lat.shape()(1)/2;
  for (uInt ix = -nCenter; ix < nCenter; ix++) {
    for (uInt iy = -nCenter; iy < nCenter; iy++) {
      pos(0) = nxc + ix;
      pos(1) = nyc + iy;
      mask.putAt( 0.0f, pos );       //   mask out the inner section
    }
  }
  {
    LatticeExpr<Float> exp = (lat * mask);
    LatticeExprNode LEN = max( exp );
    myMax = LEN.getFloat();
  }
  {
    LatticeExpr<Float> exp = (lat * mask);
    LatticeExprNode LEN = min( exp );
    myMin = LEN.getFloat();
  }

  */

  Array<float> arr = lat.get();
  IPosition pos( arr.shape() );
  unsigned int nx = lat.shape()(0);
  unsigned int ny = lat.shape()(1);
  unsigned int nxc = 0;
  unsigned int nyc = 0;
  float amax = 0.0;
  for (unsigned int ix = 0; ix < nx; ix++) {
    for (unsigned int iy = 0; iy < ny; iy++) {
      if (arr(IPosition(4, ix, iy, 0, 0)) > amax) {
	nxc = ix;
	nyc = iy;
	amax = arr(IPosition(4, ix, iy, 0, 0));
      }
    }
  }

  unsigned int nxL = nxc - nCenter;
  unsigned int nxH = nxc + nCenter;
  unsigned int nyL = nyc - nCenter;
  unsigned int nyH = nyc + nCenter;
    
  for (unsigned int ix = 0; ix < nx; ix++) {
    for (unsigned int iy = 0; iy < ny; iy++) {
      if ( !(ix >= nxL && ix <= nxH &&  iy >= nyL && iy <= nyH) ) {
	if (arr(IPosition(4, ix, iy, 0, 0)) > myMax) 
	  myMax = arr(IPosition(4, ix, iy, 0, 0));
	if (arr(IPosition(4, ix, iy, 0, 0)) < myMin)
	  myMin = arr(IPosition(4, ix, iy, 0, 0));
      }
    }
  }

  float absMax = max( abs(myMin), myMax );
  return absMax;
};

Matrix<float>* MFCleanImageSkyModel::makeMaskMatrix(const int& nx,
							const int& ny,
							RO_LatticeIterator<float>& maskIter,
							int& xbeg,
							int& xend,
							int& ybeg,
							int& yend) {

  LogIO os(LogOrigin("MFCleanImageSkyModel","makeMaskMatrix",WHERE)); 

    xbeg=0;
    ybeg=0;
    xend=nx-1;
    yend=ny-1;
  
  Matrix<float>* mask= new Matrix<float>(maskIter.matrixCursor().shape());
  (*mask)=maskIter.matrixCursor();
  // ignore mask if none exists

  if(max(*mask) < 0.5) {
    //If empty mask respect it for MF.... till we break WF from it
    return mask;
  }
  // Now read the mask and determine the bounding box
  xbeg=xend;
  ybeg=yend;
  yend=0;
  xend=0;
  
  for (int iy=0;iy<ny;iy++) {
    for (int ix=0;ix<nx;ix++) {
      if((*mask)(ix,iy)>0.5) {
	xbeg=min(xbeg,ix);
	ybeg=min(ybeg,iy);
	xend=max(xend,ix);
	yend=max(yend,iy);
      }
    }
  }

  return mask;
}

} //#End casa namespace
