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

  Imager(MeasurementSet& ms, bool compress=false, bool useModel=false);

  // Copy constructor and assignment operator
  Imager(const Imager&);
  Imager& operator=(const Imager&);

  // Destructor
  virtual ~Imager();
  
  // open all the subtables as userNoReadLock
  virtual bool openSubTables();


  // Lock the ms and its subtables
  virtual bool lock();

  // Unlock the ms and its subtables
  virtual bool unlock();


  // Utility function to do channel selection

  bool selectDataChannel(Vector<int>& spectralwindowids,
				 std::string& dataMode,
				 Vector<int>& dataNchan,
				 Vector<int>& dataStart, Vector<int>& dataStep,
				 MRadialVelocity& mDataStart, 
				 MRadialVelocity& mDataStep);
  //Utility function to check coordinate match with existing image

  virtual bool checkCoord(const CoordinateSystem& coordsys,
			  const std::string& imageName);

  virtual void setImageParam(int& nx, int& ny, int& npol, int& nchan);

  //VisSet and resort 
  virtual void makeVisSet(MeasurementSet& ms, 
			  bool compress=false, bool mosaicOrder=false);
  //Just to create the SORTED_TABLE if one can
  //virtual void makeVisSet(MeasurementSet& ms, 
  //			  Bool compress=False, Bool mosaicOrder=False);

  virtual void writeHistory(LogIO& os);

  virtual void writeCommand(LogIO& os);

  //make an empty image
  bool makeEmptyImage(CoordinateSystem& imageCoord, std::string& name, int fieldID=0);

  //Functions to make Primary beams 
  bool makePBImage(ImageInterface<float>& pbImage,
		   bool useSymmetricBeam=true);
  bool makePBImage(const CoordinateSystem& imageCoord,
		   const std::string& telescopeName, const std::string& diskPBName,
		   bool useSymmetricBeam=true, double dishdiam=-1.0);
  
  bool makePBImage(const CoordinateSystem& imageCoord,
		   const Table& vpTable, const std::string& diskPBName);
  
  bool makePBImage(const Table& vpTable, ImageInterface<float>& pbImage);
  
  bool makePBImage(const CoordinateSystem& imageCoord, PBMath& pbMath, const std::string& diskPBName);
  
  bool makePBImage(PBMath& pbMath, ImageInterface<float>& pbImage);
  
  void setObsInfo(ObsInfo& obsinfo);
  ObsInfo& latestObsInfo();
// Close the current ms, and replace it with the supplied ms.
  // Optionally compress the attached calibration data
  // columns if they are created here.
  bool open(MeasurementSet &thems, bool compress=false, bool useModel=false);
  
  // Flush the ms to disk and detach from the ms file. All function
  // calls after this will be a no-op.
  bool close();
  
  // Return the name of the MeasurementSet
  std::string name() const;
  
  // The following setup methods define the state of the imager.
  // <group>
  // Set image construction parameters
  virtual bool setimage(const int nx, const int ny,
		const Quantity& cellx, const Quantity& celly,
		const std::string& stokes,
                bool doShift,
		const MDirection& phaseCenter, 
                const Quantity& shiftx, const Quantity& shifty,
		const std::string& mode, const int nchan,
                const int start, const int step,
		const MRadialVelocity& mStart, const MRadialVelocity& mStep,
		const Vector<int>& spectralwindowids, const int fieldid,
		const int facets, const Quantity& distance);

  virtual bool defineImage(const int nx, const int ny,
			   const Quantity& cellx, const Quantity& celly,
			   const std::string& stokes,
			   const MDirection& phaseCenter, 
			   const int fieldid,
			   const std::string& mode, const int nchan,
			   const int start, const int step,
			   const MFrequency& mFreqStart,
			   const MRadialVelocity& mStart, 
			   const Quantity& qStep,
			   const Vector<int>& spectralwindowids,
			   const int facets=1,
			   const Quantity& restFreq=Quantity(0,"Hz"),
                           const MFrequency::Types& mFreqFrame=MFrequency::LSRK,
			   const Quantity& distance=Quantity(0,"m"),
			   const bool trackSource=false, const MDirection&
			   trackDir=MDirection(Quantity(0.0, "deg"), 
					       Quantity(90.0, "deg")));
  // Set the data selection parameters
 
  virtual  bool setDataPerMS(const std::string& msname, const std::string& mode,
			     const Vector<int>& nchan,
			     const Vector<int>& start,
			     const Vector<int>& step,
			     const Vector<int>& spectralwindowids,
			     const Vector<int>& fieldid,
			     const std::string& msSelect="",
                             const std::string& timerng="",
			     const std::string& fieldnames="",
			     const Vector<int>& antIndex=Vector<int>(),
			     const std::string& antnames="",
			     const std::string& spwstring="",
			     const std::string& uvdist="",
                             const std::string& scan="",
                             const bool useModelCol=false);

  // Select some data.
  // Sets nullSelect_p and returns !nullSelect_p.
  // be_calm: lowers the logging level of some messages if True.
  bool setdata(const std::string& mode, const Vector<int>& nchan,
	       const Vector<int>& start,
	       const Vector<int>& step, const MRadialVelocity& mStart,
	       const MRadialVelocity& mStep,
	       const Vector<int>& spectralwindowids,
	       const Vector<int>& fieldid,
	       const std::string& msSelect="",
	       const std::string& timerng="",
	       const std::string& fieldnames="",
	       const Vector<int>& antIndex=Vector<int>(),
	       const std::string& antnames="",
	       const std::string& spwstring="",
	       const std::string& uvdist="",
               const std::string& scan="",
               const bool usemodelCol=false,
               const bool be_calm=false);
  
  // Set the processing options
  bool setoptions(const std::string& ftmachine, const long cache, const int tile,
		  const std::string& gridfunction, const MPosition& mLocation,
                  const float padding,
		  const int wprojplanes=1,
		  const std::string& epJTableName="",
		  const bool applyPointingOffsets=true,
		  const bool doPointingCorrection=true,
		  const std::string& cfCacheDirName="",
		  const float& pastep=5.0,
		  const float& pbLimit=5.0e-2,
		  const std::string& freqinterpmethod="linear",
		  const int imageTileSizeInPix=0,
		  const bool singleprecisiononly=false);

  // Set the single dish processing options
  bool setsdoptions(const float scale, const float weight,
		    const int convsupport=-1, std::string pointingColToUse="DIRECTION");

  // Set the voltage pattern
  bool setvp(const bool dovp,
	     const bool defaultVP,
	     const std::string& vpTable,
	     const bool doSquint,
	     const Quantity &parAngleInc,
	     const Quantity &skyPosThreshold,
	     std::string defaultTel="",
             const bool verbose=true);

  // Set the scales to be searched in Multi Scale clean
  bool setscales(const std::string& scaleMethod,          // "nscales"  or  "uservector"
		 const int inscales,
		 const Vector<float>& userScaleSizes);
  // set bias
  bool setSmallScaleBias(const float inbias);

  // Set the number of taylor series terms in the expansion of the
  // image as a function of frequency.
  bool settaylorterms(const int intaylor,
		      const double inreffreq);

  // </group>
  
  // Advise on suitable values
  bool advise(const bool takeAdvice, const float amplitudeloss,
              const Quantity& fieldOfView,
	      Quantity& cell, int& npixels, int& facets,
	      MDirection& phaseCenter);

  // Output a summary of the state of the object
  bool summary();
  
  // Return the state of the object as a string
  std::string state();
  
  // Return the # of visibilities accessible to *rvi, optionally excluding
  // flagged ones (if unflagged_only is true) and/or ones without imaging
  // weights (if must_have_imwt is true).
  unsigned int count_visibilities(ROVisibilityIterator *rvi,
                          const bool unflagged_only, const bool must_have_imwt);

  // Return the image coordinates
  bool imagecoordinates(CoordinateSystem& coordInfo, const bool verbose=true);
  // new version
  bool imagecoordinates2(CoordinateSystem& coordInfo, const bool verbose=true);

  // Return the image shape
  IPosition imageshape() const;

  // Weight the MeasurementSet
  //For some time of weighting briggs/uniform ...one can do it on a per field basis to calculate 
  //weight density distribution. If that is what is wanted multiField should be set to True
  //multifield is inoperative for natural, radial weighting
  bool weight(const std::string& algorithm, const std::string& rmode,
	      const Quantity& noise, const double robust,
              const Quantity& fieldofview, const int npixels, const bool multiField=false);
  
  // Filter the MeasurementSet
  bool filter(const std::string& type, const Quantity& bmaj, const Quantity& bmin,
	      const Quantity& bpa);
  
  // Apply a uvrange
  bool uvrange(const double& uvmin, const double& uvmax);
  
  // Sensitivity
  bool sensitivity(Quantity& pointsourcesens, double& relativesens, double& sumwt);
  
  // Make plain image + keep the complex image as well if complexImageName != "".
  bool makeimage(const std::string& type, const std::string& imageName,
                 const std::string& complexImageName="", const bool verbose=true);
  
  // Fill in a region of a mask
  bool boxmask(const std::string& mask, const Vector<int>& blc,
	       const Vector<int>& trc,const float value);

  //Make a region either from record or array of blc trc 
  //(Matrix(nboxes,4)) into a mask image
  //value is the value of the mask pixels
  //circular masks has form Matrix(ncircles,3)
  //where the 3 values on a row are radius, x, y pixel values 
  bool regionmask(const std::string& maskimage, Record* imageRegRec,
		  Matrix<Quantity>& blctrcs, Matrix<float>& circles,
		  const float& value=1.0);

  static bool regionToImageMask(const std::string& maskimage, Record* imageRegRec,
				Matrix<Quantity>& blctrcs, 
				Matrix<float>& circles,
				const float& value=1.0);
  // Clip on Stokes I
  bool clipimage(const std::string& image, const Quantity& threshold);

  // Make a mask image
  static bool mask(const std::string& mask, const std::string& imageName,
                   const Quantity& threshold);
  
  // Restore
  bool restore(const Vector<std::string>& model, const std::string& complist,
	       const Vector<std::string>& image, const Vector<std::string>& residual);

  // similar to restore except this is to be called if you fiddle with the model and complist
  // outside of this object (say you clip stuff etc) ...keep the sm_p and se_p state but just calculate new residuals and 
  // restored images. Will throw an exception is se_p or sm_p is not valid (i.e you should have used clean, mem etc before hand).
  bool updateresidual(const Vector<std::string>& model, const std::string& complist,
	       const Vector<std::string>& image, const Vector<std::string>& residual);

  // Setbeam
  bool setbeam(const Quantity& bmaj, const Quantity& bmin, const Quantity& bpa);

  // Residual
  bool residual(const Vector<std::string>& model, const std::string& complist,
	       const Vector<std::string>& image);

  // Approximate PSF
  bool approximatepsf(const std::string& psf);

  // Smooth
  bool smooth(const Vector<std::string>& model,
	      const Vector<std::string>& image, bool usefit,
	      Quantity& bmaj, Quantity& bmin, Quantity& bpa,
	      bool normalizeVolume);

  // Clean algorithm
  bool clean(const std::string& algorithm,
	     const int niter,
	     const float gain,
	     const Quantity& threshold, 
	     const bool displayProgress,
	     const Vector<std::string>& model, const Vector<bool>& fixed,
	     const std::string& complist,
	     const Vector<std::string>& mask,
	     const Vector<std::string>& restored,
	     const Vector<std::string>& residual,
	     const Vector<std::string>& psf=Vector<std::string>(0),
             const bool firstrun=true);

  bool iClean(const std::string& algorithm,
	      const int niter,
	      const double gain,
	      //const String& threshold, 
	      const Quantity& threshold,
	      const bool displayprogress,
	      const Vector<std::string>& model,
	      const Vector<bool>& keepfixed, const std::string& complist,
	      const Vector<std::string>& mask,
	      const Vector<std::string>& image,
	      const Vector<std::string>& residual,
	      const Vector<std::string>& psfnames,
	      const bool interactive, const int npercycle,
	      const std::string& masktemplate);
  
  // MEM algorithm
  bool mem(const std::string& algorithm,
	   const int niter, const Quantity& sigma,
	   const Quantity& targetflux,
	   const bool constrainflux,
	   const bool displayProgress,
	   const Vector<std::string>& model, const Vector<bool>& fixed,
	   const std::string& complist,
	   const Vector<std::string>& prior,
	   const Vector<std::string>& mask,
	   const Vector<std::string>& restored,
	   const Vector<std::string>& residual);
  
  // pixon algorithm
  bool pixon(const std::string& algorithm,
	     const Quantity& sigma, 
	     const std::string& model);
  
  // NNLS algorithm
  bool nnls(const std::string& algorithm, const int niter, const float tolerance,
	    const Vector<std::string>& model, const Vector<bool>& fixed,
	    const std::string& complist,
	    const Vector<std::string>& fluxMask, const Vector<std::string>& dataMask,
	    const Vector<std::string>& restored,
	    const Vector<std::string>& residual);

  // Multi-field control parameters
  //flat noise is the parameter that control the search of clean components
  //in a flat noise image or an optimum beam^2 image
  bool setmfcontrol(const float cyclefactor,
		    const float cyclespeedup,
		    const float cyclemaxpsffraction,
		    const int stoplargenegatives,
		    const int stoppointmode,
		    const std::string& scaleType,
		    const float  minPB,
		    const float constPB,
		    const Vector<std::string>& fluxscale,
		    const bool flatnoise=true);
  
  // Feathering algorithm
  bool feather(const std::string& image,
	       const std::string& highres,
	       const std::string& lowres,
	       const std::string& lowpsf);
  
  // Apply or correct for Primary Beam or Voltage Pattern
  bool pb(const std::string& inimage,
	  const std::string& outimage,
	  const std::string& incomps,
	  const std::string& outcomps,
	  const std::string& operation,
	  const MDirection& pointngCenter,
	  const Quantity& pa,
	  const std::string& pborvp);

  // Make a linear mosaic of several images
  bool linearmosaic(const std::string& mosaic,
		    const std::string& fluxscale,
		    const std::string& sensitivity,
		    const Vector<std::string>& images,
		    const Vector<int>& fieldids);
  
  // Fourier transform the model and componentlist
  bool ft(const Vector<std::string>& model, const std::string& complist,
	  bool incremental=false);

  // Compute the model visibility using specified source flux densities
  bool setjy(const int fieldid, const int spectralwindowid,
	     const Vector<double>& fluxDensity, const std::string& standard);
  bool setjy(const Vector<int>& fieldid, const Vector<int>& spectralwindowid,
	     const std::string& fieldnames, const std::string& spwstring,
	     const Vector<double>& fluxDensity, const std::string& standard);

  
  //Setjy with model image. If chanDep=True then the scaling is calulated on a 
  //per channel basis for the model image...otherwise the whole spw get the same scaling
  bool setjy(const Vector<int>& fieldid,
	     const Vector<int>& spectralwindowid,
	     const std::string& fieldnames, const std::string& spwstring,
	     const std::string& model,
	     const Vector<double>& fluxDensity, const std::string& standard,
	     const bool chanDep=false);

  // Make an empty image
  bool make(const std::string& model);

  // make a model from a SD image. 
  // This model then can be used as initial clean model to include the 
  // shorter spacing.
  bool makemodelfromsd(const std::string& sdImage, const std::string& modelimage,
		       const std::string& lowPSF,
		       std::string& maskImage);

  // Clone an image
  static bool clone(const std::string& imageName, const std::string& newImageName);
  
  // Fit the psf
  bool fitpsf(const std::string& psf, Quantity& mbmaj, Quantity& mbmin,
	      Quantity& mbpa);

  // Correct the visibility data (OBSERVED->CORRECTED)
  bool correct(const bool doparallactic, const Quantity& t);

  // Plot the uv plane
  bool plotuv(const bool rotate);

  // Plot the visibilities
  bool plotvis(const std::string& type, const int increment);

  // Plot the weights
  bool plotweights(const bool gridded, const int increment);

  // Plot a summary
  bool plotsummary();

  // Clip visibilities
  bool clipvis(const Quantity& threshold);


  //Check if can proceed with this object
  bool valid() const;


  //Interactive mask drawing
  //forceReload..forces the viewer to dump previous image that is being displayed
  int interactivemask(const std::string& imagename, const std::string& maskname,
		      int& niter, int& ncycles, std::string& threshold, const bool forceReload=false);


  //helper function to copy a mask from one image to another

  bool copyMask(ImageInterface<float>& out, const ImageInterface<float>& in, std::string maskname="mask0", bool setdefault=true);


  // Supports the "[] or -1 => everything" convention using the rule:
  // If v is empty or only has 1 element, and it is < 0, 
  //     replace v with 0, 1, ..., nelem - 1.
  // Returns whether or not it modified v.
  //   If so, v is modified in place.
  static bool expand_blank_sel(Vector<int>& v, const unsigned int nelem);

  //spectral gridding calculation for output images (use SubMS::calcChanFreqs)
  bool calcImFreqs(Vector<double>& imfreqs, Vector<double>& imfreqres,
                   const MFrequency::Types& oldRefFrame,
                   const MEpoch& obsEpoch, const MPosition& obsPosition,
                   const double& restFreq);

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
  int lockCounter_p;
  int nx_p, ny_p, npol_p, nchan_p;
  ObsInfo latestObsInfo_p;
  //What should be the tile volume on disk
  int imageTileVol_p;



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

  bool setimaged_p, nullSelect_p;
  bool redoSkyModel_p;   // if clean is run multiply ..use this to check
                         // if setimage was changed hence redo the skyModel.
  float paStep_p, pbLimit_p;
  int facets_p;
  int wprojPlanes_p;
  Quantity mcellx_p, mcelly_p;
  std::string stokes_p;
  std::string dataMode_p;
  std::string imageMode_p;           // channel, (optical)velocity, mfs, or frequency
  Vector<int> dataNchan_p;
  int imageNchan_p;
  Vector<int> dataStart_p, dataStep_p;
  int imageStart_p, imageStep_p;
  MRadialVelocity mDataStart_p, mImageStart_p;
  MRadialVelocity mDataStep_p,  mImageStep_p;
  MFrequency mfImageStart_p, mfImageStep_p;
  MFrequency::Types freqFrame_p;
  MDirection phaseCenter_p;
  Quantity restFreq_p;
  Quantity distance_p;
  bool doShift_p;
  Quantity shiftx_p;
  Quantity shifty_p;
  std::string ftmachine_p, gridfunction_p;
  bool wfGridding_p;
  long cache_p;
  int  tile_p;
  MPosition mLocation_p;
  bool doVP_p;
  Quantity bmaj_p, bmin_p, bpa_p;
  bool beamValid_p;
  float padding_p;
  float sdScale_p;
  float sdWeight_p;
  int sdConvSupport_p;
  // special mf control parms, etc
  float cyclefactor_p;
  float cyclespeedup_p;
  float cyclemaxpsffraction_p;
  int stoplargenegatives_p;
  int stoppointmode_p;
  Vector<std::string> fluxscale_p;
  std::string scaleType_p;		// type of image-plane scaling: NONE, SAULT
  float minPB_p;		// minimum value of generalized-PB pattern
  float constPB_p;		// above this level, constant flux-scale

  Vector<int> spectralwindowids_p;
  int fieldid_p;

  Vector<int> dataspectralwindowids_p;
  Vector<int> datadescids_p;
  Vector<int> datafieldids_p;
  //TT
  Cube<int> spwchansels_p;

  std::string telescope_p;
  std::string vpTableStr_p;         // description of voltage patterns for various telescopes
                               //  in the MS
  Quantity parAngleInc_p;
  Quantity skyPosThreshold_p;
  BeamSquint::SquintType  squintType_p;
  bool doDefaultVP_p;          // make default VPs, rather than reading in a vpTable


  bool  doMultiFields_p;      // Do multiple fields?
  bool  multiFields_p; 	      // multiple fields have been specified in setdata

  bool doWideBand_p;          // Do Multi Frequency Synthesis Imaging
  std::string freqInterpMethod_p; //frequency interpolation mode

  bool flatnoise_p;

  // Set the defaults
  void defaults();

  // check if it is  dettahced from ms.
  bool detached() const;

  // Create the FTMachines when necessary or when the control parameters
  // have changed. 
  virtual bool createFTMachine();

  bool removeTable(const std::string& tablename);
  bool updateSkyModel(const Vector<std::string>& model,
		      const std::string complist);
  bool createSkyEquation(const std::string complist="");
  bool createSkyEquation(const Vector<std::string>& image,
			 const Vector<bool>& fixed,
			 const std::string complist="");
  bool createSkyEquation(const Vector<std::string>& image,
			 const std::string complist="");
  bool createSkyEquation(const Vector<std::string>& image,
			 const Vector<bool>& fixed,
			 const Vector<std::string>& mask,
			 const std::string complist="");
  bool createSkyEquation(const Vector<std::string>& image,
			 const Vector<bool>& fixed,
			 const Vector<std::string>& mask,
			 const Vector<std::string>& fluxMask,
			 const std::string complist="");
  ATerm* createTelescopeATerm(MeasurementSet& ms);
  void destroySkyEquation();

  //add residual to the private vars or create residual images
  bool addResiduals(const Vector<std::string>& residual);
  // Add the residuals to the SkyEquation
  bool addResidualsToSkyEquation(const Vector<std::string>& residual);

  // Add or replace the masks
  bool addMasksToSkyEquation(const Vector<std::string>& mask, const Vector<bool>& fixed=Vector<bool>(0));

  // Get the rest frequency ..returns 1 element in restfreq 
  // if user specified or try to get the info from the SOURCE table 
  bool getRestFreq(Vector<double>& restFreq, const int& spw);

  bool restoreImages(const Vector<std::string>& restored);

  // names of flux scale images
  bool writeFluxScales(const Vector<std::string>& fluxScaleNames);

  std::string imageName();

  bool pbguts(ImageInterface<float>& in,
	      ImageInterface<float>& out,
	      const MDirection&,
	      const Quantity&);

  // Helper func for printing clean's restoring beam to the logger.  May find
  // the restoring beam as a side effect, so sm_p can't be const.
  void printbeam(CleanImageSkyModel *sm_p, LogIO &os, const bool firstrun=true);

  // Helper func for createFTMachine().  Returns phaseCenter_p as a String,
  // *assuming* it is set.  It does not check!
  std::string tangentPoint();
  

  bool assertDefinedImageParameters() const;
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

  std::string frmtTime(const double time);

  //copy imageregion to pixels on image as value given
  static bool regionToMask(ImageInterface<float>& maskImage, ImageRegion& imagreg, const float& value=1.0);

  //set the mosaic ft machine and right convolution function
  virtual void setMosaicFTMachine(bool useDoublePrec=false);

  // Makes a component list on disk containing cmp (with fluxval and cspectrum)
  // named msname_p.fieldName.spw<spwid>.tempcl and returns the name.
  std::string makeComponentList(const std::string& fieldName, const int spwid,
                           const Flux<double>& fluxval,
                           const ComponentShape& cmp,
                           const ConstantSpectrum& cspectrum) const;

  Vector<int> decideNPolPlanes(bool checkwithMS);
 
  ComponentList* componentList_p;

  std::string scaleMethod_p;   // "nscales"   or  "uservector"
  int nscales_p;
  int ntaylor_p;
  double reffreq_p;
  Vector<float> userScaleSizes_p;
  bool scaleInfoValid_p;  // This means that we have set the information, not the scale beams
  float smallScaleBias_p; //ms-clean
  int nmodels_p;
  // Everything here must be a real class since we make, handle and
  // destroy these.
  Block<std::shared_ptr<PagedImage<float> > > images_p;
  Block<std::shared_ptr<PagedImage<float> > > masks_p;
  Block<std::shared_ptr<PagedImage<float> > > fluxMasks_p;
  Block<std::shared_ptr<PagedImage<float> > > residuals_p;
  
  // Freq frame is good and valid conversions can be done (or not)
  bool freqFrameValid_p;

  // Preferred complex polarization representation
  SkyModel::PolRep polRep_p;

  //Whether to use model column or use it in memory on the fly
  bool useModelCol_p;

  //Force single precision always
  bool singlePrec_p;
  //sink used to store history mainly
  LogSink logSink_p;


  //
  // Objects required for pointing correction (ftmachine=PBWProject)
  //
  EPJones *epJ;
  std::string epJTableName_p, cfCacheDirName_p;
  bool doPointing, doPBCorr;
  //SimplePlotterPtr plotter_p;
  Record interactiveState_p;

  //Track moving source stuff
  bool doTrackSource_p;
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
