//# MSCleanImageSkyModel.cc: Implementation of MSCleanImageSkyModel class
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
//# Correspondence concerning AIPS++ should be addressed as follows:
//#        Internet email: aips2-request@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//# $Id$


#include <casacore/casa/Arrays/ArrayMath.h>
#include <string>
#include <synthesis/MeasurementComponents/MSCleanImageSkyModel.h>
#include <casacore/casa/OS/File.h>
#include <synthesis/MeasurementEquations/ImageMSCleaner.h>
#include <casacore/images/Images/SubImage.h>
#include <synthesis/MeasurementEquations/SkyEquation.h>
#include <synthesis/MeasurementEquations/LatticeModel.h>
#include <synthesis/MeasurementEquations/LatConvEquation.h>
#if defined(casacore)
#include <casacore/lattices/LRegions/LCBox.h>
#include <casacore/lattices/LEL/LatticeExprNode.h>
#else
#include <casacore/lattices/LRegions/LCBox.h>
#include <casacore/lattices/LEL/LatticeExprNode.h>
#endif
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/lattices/Lattices/TempLattice.h>

#include <casacore/casa/sstream.h>

#include <casacore/casa/Logging/LogMessage.h>
#include <casacore/casa/Logging/LogSink.h>


namespace casacore { //# NAMESPACE CASACORE - BEGIN

MSCleanImageSkyModel::MSCleanImageSkyModel(const int nscales,  const int stoplargenegatives, const int stoppointmode, const float smallScaleBias)
  : method_p(NSCALES), nscales_p(nscales), userScaleSizes_p(0), stopLargeNegatives_p(stoplargenegatives), stopPointMode_p(stoppointmode), smallScaleBias_p(smallScaleBias)
{
  modified_p=true;
  donePSF_p=false;

};

  MSCleanImageSkyModel::MSCleanImageSkyModel(const Vector<float>& userScaleSizes, const int stoplarge, const int stoppoint, const float smallScaleBias)
    : method_p(USERVECTOR), nscales_p(0), userScaleSizes_p(userScaleSizes), 
  stopLargeNegatives_p(stoplarge), stopPointMode_p(stoppoint),
  smallScaleBias_p(smallScaleBias)
{
  modified_p=true;
  donePSF_p=false;

};

MSCleanImageSkyModel::~MSCleanImageSkyModel()
{
 
};

// Clean solver
bool MSCleanImageSkyModel::solve(SkyEquation& se) {


  LogIO os(LogOrigin("MSCleanImageSkyModel","solve"));
  
  if(numberOfModels()>1) {
    os << "Cannot process more than one field" << LogIO::EXCEPTION;
  }
  /*
  if (displayProgress_p) {
    progress_p = new LatticeCleanProgress( pgplotter_p );
  }
  */
  // Make the residual image
  if(modified_p)
    makeNewtonRaphsonStep(se);
  
  //Make the PSF
  if(!donePSF_p)
    makeApproxPSFs(se);


  if(numberIterations() <1){
    return true;
  }
  
  
  if(!isSolveable(0)) {
    os << "Model 1 is not solveable!" << LogIO::EXCEPTION;
  }
  

  Vector<float> scaleSizes(0);
  if (method_p == USERVECTOR) {
    if (userScaleSizes_p.nelements() <= 0) {
      os << LogIO::SEVERE 
	 << "Need at least one scale for method uservector"
	 << LogIO::POST;
    }
    os << "Creating scales from uservector method: " << LogIO::POST;
    for(unsigned int scale=0; scale < userScaleSizes_p.nelements(); scale++) {
      os << "scale " << scale << " = " << userScaleSizes_p(scale)
	 << " pixels" << LogIO::POST;
    }
  } else {
    if (nscales_p <= 0) nscales_p = 1;
    scaleSizes.resize(nscales_p);  
    os << "Creating " << nscales_p << 
      " scales from powerlaw nscales method" << LogIO::POST;
    scaleSizes(0) = 0.0;
    os << "scale 1 = 0.0 pixels " << LogIO::POST;
    float scaleInc = 2.0;
    for (int scale=1; scale<nscales_p;scale++) {
      scaleSizes(scale) =
	scaleInc * pow(10.0, (float(scale)-2.0)/2.0);
      os << "scale " << scale+1 << " = " << scaleSizes(scale)
	 << " pixels" << LogIO::POST;
    }  
  }

  int npol=image(0).shape()(2);
  int nchan=image(0).shape()(3);
  
  AlwaysAssert((npol==1)||(npol==2)||(npol==3)||(npol==4), AipsError);  
  IPosition blcDirty(image(0).shape().nelements(), 0);
  IPosition trcDirty(image(0).shape()-1);

  if(hasMask(0)) {
    int masknpol=mask(0).shape()(2);
    if(masknpol>1) {
      if(masknpol!=npol) {
	os << "Mask has more than one polarization but not the same as the image" << LogIO::EXCEPTION;
      }
      else {
	os << "Mask is a cube in polarization - will use appropriate plane for each polarization" << LogIO::POST;
      }
    }
    int masknchan=mask(0).shape()(3);
    if(masknchan>1) {
      if(masknchan!=nchan) {
	os << "Mask has more than one channel but not the same as the image" << LogIO::EXCEPTION;
      }
      else {
	os << "Mask is a spectral cube - will use appropriate plane for each channel" << LogIO::POST;
      }
    }
  }
  
  int converged=0;
  // Loop over all channels and polarizations
  for (int chan=0; chan<nchan; chan++) {

    if(nchan>1) {
     os<<"Processing channel "<<chan<<" of  0 to "<<nchan-1<<LogIO::POST;
    }
 
      // Load the PSF for this channel
      // Decide whether to clean this channel or not, based on PSF peak being non-zero.
      blcDirty(3) = chan; trcDirty(3) = chan;
      blcDirty(2) = 0; trcDirty(2) = 0;
      LCBox firstPolPlane(blcDirty, trcDirty, image(0).shape());
      SubImage<float> subPsf(PSF(0), firstPolPlane);
      float psfmax;
      {
         LatticeExprNode node = max(subPsf);
         psfmax = node.getFloat();
      }

      if(psfmax==0.0) { // PSF is not valid
         os << "No data for this channel: skipping" << LogIO::POST;
    } else { // PSF is valid.
     SubImage<float> subMask;
     for (int pol=0; pol<npol; pol++) { // Run MS-Clean on each polarization
 	 blcDirty(2) = pol; trcDirty(2) = pol;
	 if(npol>1) {
	    os<<"Processing polarization "<<pol+1<<" of "<<npol<<LogIO::POST;
         }


	LCBox onePlane(blcDirty, trcDirty, image(0).shape());
	SubImage<float> subDirty(residual(0), onePlane, true);
	ImageMSCleaner cleaner(subPsf, subDirty);
	

	bool doClean=true;
	std::string algorithm="msclean";
	if(hasMask(0)) {
	  IPosition blcMask(mask(0).shape().nelements(), 0);
	  IPosition trcMask(mask(0).shape()-1);

	  int masknpol=mask(0).shape()(2);
	  int masknchan=mask(0).shape()(3);
  
	  if(masknpol==npol) {
	    blcMask(2)=pol;
	    trcMask(2)=pol;
	  }
	  else {
	    blcMask(2)=0;
	    trcMask(2)=0;
	  }
	  if(masknchan==nchan) {
	    blcMask(3)=chan;
	    trcMask(3)=chan;
	  }
	  else {
	    blcMask(3)=0;
	    trcMask(3)=0;
	  }
	  LCBox maskPlane(blcMask, trcMask, mask(0).shape());
	  subMask=SubImage<float>( mask(0), maskPlane, false);
	  // Check for empty mask
	  LatticeExprNode sumMask = sum(subMask);
	  if(sumMask.getFloat()==0.0) {
	    os << LogIO::WARN << "Mask is specified but empty - no cleaning performed" << LogIO::POST;
	    doClean=false;
	  }
	  else {
	    cleaner.setMask(subMask);
	    //Using mask so the user knows best.
	    cleaner.ignoreCenterBox(true);
	    algorithm="fullmsclean";
	  }
	}

	

	if(doClean) {
	  SubImage<float> subImage(image(0), onePlane, true);
	  
	  if (method_p == USERVECTOR) {
	    cleaner.setscales(userScaleSizes_p);   
	  } else {
	    cleaner.setscales(scaleSizes);   
	  }
          cleaner.setSmallScaleBias(smallScaleBias_p);
	  cleaner.stopPointMode(stopPointMode_p);
	  //cleaner.setcontrol(CleanEnums::MULTISCALE, numberIterations(), gain(), 
	  //		     Quantity(threshold(), "Jy"), True);
	  if(stopLargeNegatives_p >0)
	    cleaner.stopAtLargeScaleNegative();
	  
	  converged=cleaner.clean(subImage, algorithm, numberIterations(),gain(),  Quantity(threshold(), "Jy"), Quantity(0.0, "%"), true);
	  int stoplarge=stopLargeNegatives_p;
	  while( (converged==-2) && stoplarge > 0){
	    --stoplarge;
	    converged=cleaner.clean(subImage, algorithm, numberIterations(),gain(),  
				    Quantity(threshold(), "Jy"), Quantity(0, "%"),true);
	  }
	  // calculate residuals 
	  
	  LatticeModel lm(subImage);
	  LatConvEquation eqn(subPsf, subDirty);
	  TempLattice<float> restl( subDirty.shape() );
	  eqn.residual(restl, lm);
	  subDirty.copyData(restl);
	}
     }// end of polarization loop
    }// end of if (valid psf)
  }// end of channel loop
  modified_p=true;

  return(converged);
};

} //# NAMESPACE CASACORE - END

