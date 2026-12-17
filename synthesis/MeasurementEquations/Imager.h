//# Imager.h: Imager functionality sits here; 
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
//#
//# $Id$

#ifndef SYNTHESIS_IMAGER_H
#define SYNTHESIS_IMAGER_H

#include <casacore/casa/aips.h>
#include <string>
#include <memory>
#include <casacore/casa/OS/Timer.h>
#include <casacore/casa/Containers/Record.h>
#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/casa/Arrays/IPosition.h>
#include <casacore/casa/Quanta/Quantum.h>
#include <components/ComponentModels/ConstantSpectrum.h>

#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/Measures/MPosition.h>
#include <casacore/measures/Measures/MRadialVelocity.h>

#include <synthesis/MeasurementComponents/CleanImageSkyModel.h>
#include <synthesis/MeasurementComponents/EVLAAperture.h>
#include <synthesis/MeasurementComponents/BeamSquint.h>
#include <synthesis/MeasurementComponents/WFCleanImageSkyModel.h>
#include <synthesis/MeasurementComponents/ClarkCleanImageSkyModel.h>
#include <synthesis/MeasurementEquations/SkyEquation.h>
#include <synthesis/MeasurementComponents/ATerm.h>


namespace casacore { //# NAMESPACE CASACORE - BEGIN

// Forward declarations
class VisSet;
class VisImagingWeight_p;
class MSHistoryHandler;
class PBMath;
class MeasurementSet;
class MFrequency;
class File;
class VPSkyJones;
class EPJones;
class ViewerProxy;
template<class T> class ImageInterface;

// <summary> Class that contains functions needed for imager </summary>


class Imager 
{
 public:
  // Default constructor

  Imager();

  Imager(MeasurementSet& ms, Bool compress=False, Bool useModel=False);

  // Copy constructor and assignment operator
  Imager(const Imager&);
  Imager& operator=(const Imager&);

  // Destructor
  virtual ~Imager();
  
  // open all the subtables as userNoReadLock
  virtual Bool openSubTables();


  // Lock the ms and its subtables
  virtual Bool lock();

  // Unlock the ms and its subtables
  virtual Bool unlock();


  // Utility function to do channel selection

  Bool selectDataChannel(Vector<Int>& spectralwindowids, 
				 std::string& dataMode,
				 Vector<Int>& dataNchan, 
				 Vector<Int>& dataStart, Vector<Int>& dataStep,
				 MRadialVelocity& mDataStart, 
				 MRadialVelocity& mDataStep);
  //Utility function to check coordinate match with existing image

  virtual Bool checkCoord(const CoordinateSystem& coordsys, 
			  const std::string& imageName);

  virtual void setImageParam(Int& nx, Int& ny, Int& npol, Int& nchan); 

  //VisSet and resort 
  virtual void makeVisSet(MeasurementSet& ms, 
			  Bool compress=False, Bool mosaicOrder=False);
  //Just to create the SORTED_TABLE if one can
  //virtual void makeVisSet(MeasurementSet& ms, 
  //			  Bool compress=False, Bool mosaicOrder=False);

  virtual void writeHistory(LogIO& os);

  virtual void writeCommand(LogIO& os);

  //make an empty image
  Bool makeEmptyImage(CoordinateSystem& imageCoord, std::string& name, Int fieldID=0);

  //Functions to make Primary beams 
  Bool makePBImage(ImageInterface<Float>& pbImage, 
		   Bool useSymmetricBeam=True);
  Bool makePBImage(const CoordinateSystem& imageCoord, 
		   const std::string& telescopeName, const std::string& diskPBName,
		   Bool useSymmetricBeam=True, Double dishdiam=-1.0);
  
  Bool makePBImage(const CoordinateSystem& imageCoord, 
		   const Table& vpTable, const std::string& diskPBName);
  
  Bool makePBImage(const Table& vpTable, ImageInterface<Float>& pbImage);
  
  Bool makePBImage(const CoordinateSystem& imageCoord, PBMath& pbMath, const std::string& diskPBName);
  
  Bool makePBImage(PBMath& pbMath, ImageInterface<Float>& pbImage);
  
  void setObsInfo(ObsInfo& obsinfo);
  ObsInfo& latestObsInfo();
// Close the current ms, and replace it with the supplied ms.
  // Optionally compress the attached calibration data
  // columns if they are created here.
  Bool open(MeasurementSet &thems, Bool compress=False, Bool useModel=False);
  
  // Flush the ms to disk and detach from the ms file. All function
  // calls after this will be a no-op.
  Bool close();
  
  // Return the name of the MeasurementSet
  std::string name() const;
  
  // The following setup methods define the state of the imager.
  // <group>
  // Set image construction parameters
  virtual Bool setimage(const Int nx, const Int ny,
		const Quantity& cellx, const Quantity& celly,
		const std::string& stokes,
                Bool doShift,
		const MDirection& phaseCenter, 
                const Quantity& shiftx, const Quantity& shifty,
		const std::string& mode, const Int nchan,
                const Int start, const Int step,
		const MRadialVelocity& mStart, const MRadialVelocity& mStep,
		const Vector<Int>& spectralwindowids, const Int fieldid,
		const Int facets, const Quantity& distance);

  virtual Bool defineImage(const Int nx, const Int ny,
			   const Quantity& cellx, const Quantity& celly,
			   const std::string& stokes,
			   const MDirection& phaseCenter, 
			   const Int fieldid,
			   const std::string& mode, const Int nchan,
			   const Int start, const Int step,
			   const MFrequency& mFreqStart,
			   const MRadialVelocity& mStart, 
			   const Quantity& qStep,
			   const Vector<Int>& spectralwindowids, 
			   const Int facets=1, 
			   const Quantity& restFreq=Quantity(0,"Hz"),
                           const MFrequency::Types& mFreqFrame=MFrequency::LSRK,
			   const Quantity& distance=Quantity(0,"m"),
			   const Bool trackSource=False, const MDirection& 
			   trackDir=MDirection(Quantity(0.0, "deg"), 
					       Quantity(90.0, "deg")));
  // Set the data selection parameters
 
  virtual  Bool setDataPerMS(const std::string& msname, const std::string& mode,
			     const Vector<Int>& nchan, 
			     const Vector<Int>& start,
			     const Vector<Int>& step,
			     const Vector<Int>& spectralwindowids,
			     const Vector<Int>& fieldid,
			     const std::string& msSelect="",
                             const std::string& timerng="",
			     const std::string& fieldnames="",
			     const Vector<Int>& antIndex=Vector<Int>(),
			     const std::string& antnames="",
			     const std::string& spwstring="",
			     const std::string& uvdist="",
                             const std::string& scan="",
                             const Bool useModelCol=False);

  // Select some data.
  // Sets nullSelect_p and returns !nullSelect_p.
  // be_calm: lowers the logging level of some messages if True.
  Bool setdata(const std::string& mode, const Vector<Int>& nchan,
	       const Vector<Int>& start,
	       const Vector<Int>& step, const MRadialVelocity& mStart,
	       const MRadialVelocity& mStep,
	       const Vector<Int>& spectralwindowids,
	       const Vector<Int>& fieldid,
	       const std::string& msSelect="",
	       const std::string& timerng="",
	       const std::string& fieldnames="",
	       const Vector<Int>& antIndex=Vector<Int>(),
	       const std::string& antnames="",
	       const std::string& spwstring="",
	       const std::string& uvdist="",
               const std::string& scan="",
               const Bool usemodelCol=False,
               const Bool be_calm=false);
  
  // Set the processing options
  Bool setoptions(const std::string& ftmachine, const Long cache, const Int tile,
		  const std::string& gridfunction, const MPosition& mLocation,
                  const Float padding,
		  const Int wprojplanes=1,
		  const std::string& epJTableName="",
		  const Bool applyPointingOffsets=True,
		  const Bool doPointingCorrection=True,
		  const std::string& cfCacheDirName="",
		  const Float& pastep=5.0,
		  const Float& pbLimit=5.0e-2,
		  const std::string& freqinterpmethod="linear",
		  const Int imageTileSizeInPix=0,
		  const Bool singleprecisiononly=False);

  // Set the single dish processing options
  Bool setsdoptions(const Float scale, const Float weight, 
		    const Int convsupport=-1, std::string pointingColToUse="DIRECTION");

  // Set the voltage pattern
  Bool setvp(const Bool dovp,
	     const Bool defaultVP,
	     const std::string& vpTable,
	     const Bool doSquint,
	     const Quantity &parAngleInc,
	     const Quantity &skyPosThreshold,
	     std::string defaultTel="",
             const Bool verbose=true);

  // Set the scales to be searched in Multi Scale clean
  Bool setscales(const std::string& scaleMethod,          // "nscales"  or  "uservector"
		 const Int inscales,
		 const Vector<Float>& userScaleSizes);
  // set bias
  Bool setSmallScaleBias(const Float inbias);

  // Set the number of taylor series terms in the expansion of the
  // image as a function of frequency.
  Bool settaylorterms(const Int intaylor, 
		      const Double inreffreq);

  // </group>
  
  // Advise on suitable values
  Bool advise(const Bool takeAdvice, const Float amplitudeloss,
              const Quantity& fieldOfView,
	      Quantity& cell, Int& npixels, Int& facets,
	      MDirection& phaseCenter);

  // Output a summary of the state of the object
  Bool summary();
  
  // Return the state of the object as a string
  std::string state();
  
  // Return the # of visibilities accessible to *rvi, optionally excluding
  // flagged ones (if unflagged_only is true) and/or ones without imaging
  // weights (if must_have_imwt is true).
  uInt count_visibilities(ROVisibilityIterator *rvi,
                          const Bool unflagged_only, const Bool must_have_imwt);

  // Return the image coordinates
  Bool imagecoordinates(CoordinateSystem& coordInfo, const Bool verbose=true);
  // new version
  Bool imagecoordinates2(CoordinateSystem& coordInfo, const Bool verbose=true);

  // Return the image shape
  IPosition imageshape() const;

  // Weight the MeasurementSet
  //For some time of weighting briggs/uniform ...one can do it on a per field basis to calculate 
  //weight density distribution. If that is what is wanted multiField should be set to True
  //multifield is inoperative for natural, radial weighting
  Bool weight(const std::string& algorithm, const std::string& rmode,
	      const Quantity& noise, const Double robust,
              const Quantity& fieldofview, const Int npixels, const Bool multiField=False);
  
  // Filter the MeasurementSet
  Bool filter(const std::string& type, const Quantity& bmaj, const Quantity& bmin,
	      const Quantity& bpa);
  
  // Apply a uvrange
  Bool uvrange(const Double& uvmin, const Double& uvmax);
  
  // Sensitivity
  Bool sensitivity(Quantity& pointsourcesens, Double& relativesens, Double& sumwt);
  
  // Make plain image + keep the complex image as well if complexImageName != "".
  Bool makeimage(const std::string& type, const std::string& imageName,
                 const std::string& complexImageName="", const Bool verbose=true);
  
  // Fill in a region of a mask
  Bool boxmask(const std::string& mask, const Vector<Int>& blc,
	       const Vector<Int>& trc,const Float value);

  //Make a region either from record or array of blc trc 
  //(Matrix(nboxes,4)) into a mask image
  //value is the value of the mask pixels
  //circular masks has form Matrix(ncircles,3)
  //where the 3 values on a row are radius, x, y pixel values 
  Bool regionmask(const std::string& maskimage, Record* imageRegRec,
		  Matrix<Quantity>& blctrcs, Matrix<Float>& circles, 
		  const Float& value=1.0);

  static Bool regionToImageMask(const std::string& maskimage, Record* imageRegRec,
				Matrix<Quantity>& blctrcs, 
				Matrix<Float>& circles, 
				const Float& value=1.0);
  // Clip on Stokes I
  Bool clipimage(const std::string& image, const Quantity& threshold);

  // Make a mask image
  static Bool mask(const std::string& mask, const std::string& imageName,
                   const Quantity& threshold);
  
  // Restore
  Bool restore(const Vector<std::string>& model, const std::string& complist,
	       const Vector<std::string>& image, const Vector<std::string>& residual);

  // similar to restore except this is to be called if you fiddle with the model and complist
  // outside of this object (say you clip stuff etc) ...keep the sm_p and se_p state but just calculate new residuals and 
  // restored images. Will throw an exception is se_p or sm_p is not valid (i.e you should have used clean, mem etc before hand).
  Bool updateresidual(const Vector<std::string>& model, const std::string& complist,
	       const Vector<std::string>& image, const Vector<std::string>& residual);

  // Setbeam
  Bool setbeam(const Quantity& bmaj, const Quantity& bmin, const Quantity& bpa);

  // Residual
  Bool residual(const Vector<std::string>& model, const std::string& complist,
	       const Vector<std::string>& image);

  // Approximate PSF
  Bool approximatepsf(const std::string& psf);

  // Smooth
  Bool smooth(const Vector<std::string>& model,
	      const Vector<std::string>& image, Bool usefit,
	      Quantity& bmaj, Quantity& bmin, Quantity& bpa,
	      Bool normalizeVolume);

  // Clean algorithm
  Bool clean(const std::string& algorithm,
	     const Int niter, 
	     const Float gain, 
	     const Quantity& threshold, 
	     const Bool displayProgress, 
	     const Vector<std::string>& model, const Vector<Bool>& fixed,
	     const std::string& complist,
	     const Vector<std::string>& mask,
	     const Vector<std::string>& restored,
	     const Vector<std::string>& residual,
	     const Vector<std::string>& psf=Vector<std::string>(0),
             const Bool firstrun=true);

  Bool iClean(const std::string& algorithm,
	      const Int niter, 
	      const Double gain,
	      //const String& threshold, 
	      const Quantity& threshold,
	      const Bool displayprogress,
	      const Vector<std::string>& model,
	      const Vector<Bool>& keepfixed, const std::string& complist,
	      const Vector<std::string>& mask,
	      const Vector<std::string>& image,
	      const Vector<std::string>& residual,
	      const Vector<std::string>& psfnames,
	      const Bool interactive, const Int npercycle,
	      const std::string& masktemplate);
  
  // MEM algorithm
  Bool mem(const std::string& algorithm,
	   const Int niter, const Quantity& sigma, 
	   const Quantity& targetflux,
	   const Bool constrainflux,
	   const Bool displayProgress, 
	   const Vector<std::string>& model, const Vector<Bool>& fixed,
	   const std::string& complist,
	   const Vector<std::string>& prior,
	   const Vector<std::string>& mask,
	   const Vector<std::string>& restored,
	   const Vector<std::string>& residual);
  
  // pixon algorithm
  Bool pixon(const std::string& algorithm,
	     const Quantity& sigma, 
	     const std::string& model);
  
  // NNLS algorithm
  Bool nnls(const std::string& algorithm, const Int niter, const Float tolerance,
	    const Vector<std::string>& model, const Vector<Bool>& fixed,
	    const std::string& complist,
	    const Vector<std::string>& fluxMask, const Vector<std::string>& dataMask,
	    const Vector<std::string>& restored,
	    const Vector<std::string>& residual);

  // Multi-field control parameters
  //flat noise is the parameter that control the search of clean components
  //in a flat noise image or an optimum beam^2 image
  Bool setmfcontrol(const Float cyclefactor,
		    const Float cyclespeedup,
		    const Float cyclemaxpsffraction,
		    const Int stoplargenegatives, 
		    const Int stoppointmode,
		    const std::string& scaleType,
		    const Float  minPB,
		    const Float constPB,
		    const Vector<std::string>& fluxscale,
		    const Bool flatnoise=True);
  
  // Feathering algorithm
  Bool feather(const std::string& image,
	       const std::string& highres,
	       const std::string& lowres,
	       const std::string& lowpsf);
  
  // Apply or correct for Primary Beam or Voltage Pattern
  Bool pb(const std::string& inimage,
	  const std::string& outimage,
	  const std::string& incomps,
	  const std::string& outcomps,
	  const std::string& operation,
	  const MDirection& pointngCenter,
	  const Quantity& pa,
	  const std::string& pborvp);

  // Make a linear mosaic of several images
  Bool linearmosaic(const std::string& mosaic,
		    const std::string& fluxscale,
		    const std::string& sensitivity,
		    const Vector<std::string>& images,
		    const Vector<Int>& fieldids);
  
  // Fourier transform the model and componentlist
  Bool ft(const Vector<std::string>& model, const std::string& complist,
	  Bool incremental=False);

  // Compute the model visibility using specified source flux densities
  Bool setjy(const Int fieldid, const Int spectralwindowid,
	     const Vector<Double>& fluxDensity, const std::string& standard);
  Bool setjy(const Vector<Int>& fieldid, const Vector<Int>& spectralwindowid, 
	     const std::string& fieldnames, const std::string& spwstring,
	     const Vector<Double>& fluxDensity, const std::string& standard);

  
  //Setjy with model image. If chanDep=True then the scaling is calulated on a 
  //per channel basis for the model image...otherwise the whole spw get the same scaling
  Bool setjy(const Vector<Int>& fieldid, 
	     const Vector<Int>& spectralwindowid, 
	     const std::string& fieldnames, const std::string& spwstring,
	     const std::string& model,
	     const Vector<Double>& fluxDensity, const std::string& standard,
	     const Bool chanDep=False);

  // Make an empty image
  Bool make(const std::string& model);

  // make a model from a SD image. 
  // This model then can be used as initial clean model to include the 
  // shorter spacing.
  Bool makemodelfromsd(const std::string& sdImage, const std::string& modelimage,
		       const std::string& lowPSF,
		       std::string& maskImage);

  // Clone an image
  static Bool clone(const std::string& imageName, const std::string& newImageName);
  
  // Fit the psf
  Bool fitpsf(const std::string& psf, Quantity& mbmaj, Quantity& mbmin,
	      Quantity& mbpa);

  // Correct the visibility data (OBSERVED->CORRECTED)
  Bool correct(const Bool doparallactic, const Quantity& t);

  // Plot the uv plane
  Bool plotuv(const Bool rotate);

  // Plot the visibilities
  Bool plotvis(const std::string& type, const Int increment);

  // Plot the weights
  Bool plotweights(const Bool gridded, const Int increment);

  // Plot a summary
  Bool plotsummary();

  // Clip visibilities
  Bool clipvis(const Quantity& threshold);


  //Check if can proceed with this object
  Bool valid() const;


  //Interactive mask drawing
  //forceReload..forces the viewer to dump previous image that is being displayed
  Int interactivemask(const std::string& imagename, const std::string& maskname,
		      Int& niter, Int& ncycles, std::string& threshold, const Bool forceReload=False);


  //helper function to copy a mask from one image to another

  Bool copyMask(ImageInterface<Float>& out, const ImageInterface<Float>& in, std::string maskname="mask0", Bool setdefault=True);


  // Supports the "[] or -1 => everything" convention using the rule:
  // If v is empty or only has 1 element, and it is < 0, 
  //     replace v with 0, 1, ..., nelem - 1.
  // Returns whether or not it modified v.
  //   If so, v is modified in place.
  static Bool expand_blank_sel(Vector<Int>& v, const uInt nelem);  

  //spectral gridding calculation for output images (use SubMS::calcChanFreqs)
  Bool calcImFreqs(Vector<Double>& imfreqs, Vector<Double>& imfreqres,
                   const MFrequency::Types& oldRefFrame,
                   const MEpoch& obsEpoch, const MPosition& obsPosition,
                   const Double& restFreq);

  std::string dQuantitytoString(const Quantity& dq);

protected:

  std::shared_ptr<MeasurementSet> ms_p;
  std::shared_ptr<MSHistoryHandler> hist_p;
  Table antab_p;
  Table datadesctab_p;
  Table feedtab_p;
  Table fieldtab_p;
  Table obstab_p;
  Table pointingtab_p;
  Table poltab_p;
  Table proctab_p;
  Table spwtab_p;
  Table statetab_p;
  Table dopplertab_p;
  Table flagcmdtab_p;
  Table freqoffsettab_p;
  Table historytab_p;
  Table sourcetab_p;
  Table syscaltab_p;
  Table weathertab_p;
  Int lockCounter_p;
  Int nx_p, ny_p, npol_p, nchan_p;
  ObsInfo latestObsInfo_p;
  //What should be the tile volume on disk
  Int imageTileVol_p;



  std::string msname_p;
  std::shared_ptr<MeasurementSet> mssel_p;
  VisSet *vs_p;
  ROVisibilityIterator* rvi_p;
  VisibilityIterator* wvi_p;
  FTMachine *ft_p;
  ComponentFTMachine *cft_p;
  SkyEquation* se_p;
  CleanImageSkyModel* sm_p;
  VPSkyJones* vp_p;
  VPSkyJones* gvp_p;

  Bool setimaged_p, nullSelect_p;
  Bool redoSkyModel_p;   // if clean is run multiply ..use this to check
                         // if setimage was changed hence redo the skyModel.
  Float paStep_p, pbLimit_p;
  Int facets_p;
  Int wprojPlanes_p;
  Quantity mcellx_p, mcelly_p;
  std::string stokes_p;
  std::string dataMode_p;
  std::string imageMode_p;           // channel, (optical)velocity, mfs, or frequency
  Vector<Int> dataNchan_p;
  Int imageNchan_p;
  Vector<Int> dataStart_p, dataStep_p;
  Int imageStart_p, imageStep_p;
  MRadialVelocity mDataStart_p, mImageStart_p;
  MRadialVelocity mDataStep_p,  mImageStep_p;
  MFrequency mfImageStart_p, mfImageStep_p;
  MFrequency::Types freqFrame_p;
  MDirection phaseCenter_p;
  Quantity restFreq_p;
  Quantity distance_p;
  Bool doShift_p;
  Quantity shiftx_p;
  Quantity shifty_p;
  std::string ftmachine_p, gridfunction_p;
  Bool wfGridding_p;
  Long cache_p;
  Int  tile_p;
  MPosition mLocation_p;
  Bool doVP_p;
  Quantity bmaj_p, bmin_p, bpa_p;
  Bool beamValid_p;
  Float padding_p;
  Float sdScale_p;
  Float sdWeight_p;
  Int sdConvSupport_p;
  // special mf control parms, etc
  Float cyclefactor_p;
  Float cyclespeedup_p;
  Float cyclemaxpsffraction_p;
  Int stoplargenegatives_p;
  Int stoppointmode_p;
  Vector<std::string> fluxscale_p;
  std::string scaleType_p;		// type of image-plane scaling: NONE, SAULT
  Float minPB_p;		// minimum value of generalized-PB pattern
  Float constPB_p;		// above this level, constant flux-scale

  Vector<Int> spectralwindowids_p;
  Int fieldid_p;

  Vector<Int> dataspectralwindowids_p;
  Vector<Int> datadescids_p;
  Vector<Int> datafieldids_p;
  //TT
  Cube<Int> spwchansels_p;

  std::string telescope_p;
  std::string vpTableStr_p;         // description of voltage patterns for various telescopes
                               //  in the MS
  Quantity parAngleInc_p;
  Quantity skyPosThreshold_p;
  BeamSquint::SquintType  squintType_p;
  Bool doDefaultVP_p;          // make default VPs, rather than reading in a vpTable


  Bool  doMultiFields_p;      // Do multiple fields?
  Bool  multiFields_p; 	      // multiple fields have been specified in setdata

  Bool doWideBand_p;          // Do Multi Frequency Synthesis Imaging
  std::string freqInterpMethod_p; //frequency interpolation mode

  Bool flatnoise_p;

  // Set the defaults
  void defaults();

  // check if it is  dettahced from ms.
  Bool detached() const;

  // Create the FTMachines when necessary or when the control parameters
  // have changed. 
  virtual Bool createFTMachine();

  Bool removeTable(const std::string& tablename);
  Bool updateSkyModel(const Vector<std::string>& model,
		      const std::string complist);
  Bool createSkyEquation(const std::string complist="");
  Bool createSkyEquation(const Vector<std::string>& image,
			 const Vector<Bool>& fixed,
			 const std::string complist="");
  Bool createSkyEquation(const Vector<std::string>& image,
			 const std::string complist="");
  Bool createSkyEquation(const Vector<std::string>& image,
			 const Vector<Bool>& fixed,
			 const Vector<std::string>& mask,
			 const std::string complist="");
  Bool createSkyEquation(const Vector<std::string>& image,
			 const Vector<Bool>& fixed,
			 const Vector<std::string>& mask,
			 const Vector<std::string>& fluxMask,
			 const std::string complist="");
  ATerm* createTelescopeATerm(MeasurementSet& ms);
  void destroySkyEquation();

  //add residual to the private vars or create residual images
  Bool addResiduals(const Vector<std::string>& residual);
  // Add the residuals to the SkyEquation
  Bool addResidualsToSkyEquation(const Vector<std::string>& residual);

  // Add or replace the masks
  Bool addMasksToSkyEquation(const Vector<std::string>& mask, const Vector<Bool>& fixed=Vector<Bool>(0));

  // Get the rest frequency ..returns 1 element in restfreq 
  // if user specified or try to get the info from the SOURCE table 
  Bool getRestFreq(Vector<Double>& restFreq, const Int& spw);

  Bool restoreImages(const Vector<std::string>& restored);

  // names of flux scale images
  Bool writeFluxScales(const Vector<std::string>& fluxScaleNames);

  std::string imageName();

  Bool pbguts(ImageInterface<Float>& in,  
	      ImageInterface<Float>& out, 
	      const MDirection&,
	      const Quantity&);

  // Helper func for printing clean's restoring beam to the logger.  May find
  // the restoring beam as a side effect, so sm_p can't be const.
  void printbeam(CleanImageSkyModel *sm_p, LogIO &os, const Bool firstrun=true);

  // Helper func for createFTMachine().  Returns phaseCenter_p as a String,
  // *assuming* it is set.  It does not check!
  std::string tangentPoint();
  

  Bool assertDefinedImageParameters() const;
 // Virtual methods to set the ImageSkyModel and SkyEquation.
  // This allows derived class pimager to set parallelized
  // specializations.
  //
  virtual void setWFCleanImageSkyModel() 
    {sm_p = new WFCleanImageSkyModel(facets_p, wfGridding_p); return;}; 
    
  virtual void setClarkCleanImageSkyModel()
    {sm_p = new ClarkCleanImageSkyModel(); return;};
  virtual void setSkyEquation();
    
  virtual void savePSF(const Vector<std::string>& psf);

  std::string frmtTime(const Double time);

  //copy imageregion to pixels on image as value given
  static Bool regionToMask(ImageInterface<Float>& maskImage, ImageRegion& imagreg, const Float& value=1.0);

  //set the mosaic ft machine and right convolution function
  virtual void setMosaicFTMachine(Bool useDoublePrec=False); 

  // Makes a component list on disk containing cmp (with fluxval and cspectrum)
  // named msname_p.fieldName.spw<spwid>.tempcl and returns the name.
  std::string makeComponentList(const std::string& fieldName, const Int spwid,
                           const Flux<Double>& fluxval,
                           const ComponentShape& cmp,
                           const ConstantSpectrum& cspectrum) const;

  Vector<Int> decideNPolPlanes(Bool checkwithMS);
 
  ComponentList* componentList_p;

  std::string scaleMethod_p;   // "nscales"   or  "uservector"
  Int nscales_p;
  Int ntaylor_p;
  Double reffreq_p;
  Vector<Float> userScaleSizes_p;
  Bool scaleInfoValid_p;  // This means that we have set the information, not the scale beams
  Float smallScaleBias_p; //ms-clean
  Int nmodels_p;
  // Everything here must be a real class since we make, handle and
  // destroy these.
  Block<std::shared_ptr<PagedImage<Float> > > images_p;
  Block<std::shared_ptr<PagedImage<Float> > > masks_p;
  Block<std::shared_ptr<PagedImage<Float> > > fluxMasks_p;
  Block<std::shared_ptr<PagedImage<Float> > > residuals_p;
  
  // Freq frame is good and valid conversions can be done (or not)
  Bool freqFrameValid_p;

  // Preferred complex polarization representation
  SkyModel::PolRep polRep_p;

  //Whether to use model column or use it in memory on the fly
  Bool useModelCol_p;

  //Force single precision always
  Bool singlePrec_p;
  //sink used to store history mainly
  LogSink logSink_p;


  //
  // Objects required for pointing correction (ftmachine=PBWProject)
  //
  EPJones *epJ;
  std::string epJTableName_p, cfCacheDirName_p;
  Bool doPointing, doPBCorr;
  //SimplePlotterPtr plotter_p;
  Record interactiveState_p;

  //Track moving source stuff
  Bool doTrackSource_p;
  MDirection trackDir_p;
  std::string pointingDirCol_p;
  VisImagingWeight imwgt_p;

  // viewer connection
  ViewerProxy *viewer_p;
  int clean_panel_p;
  int image_id_p;
  int mask_id_p;
  int prev_image_id_p;
  int prev_mask_id_p;
};


} //# NAMESPACE CASACORE - END

#endif
