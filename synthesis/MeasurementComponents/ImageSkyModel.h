//# ImageSkyModel.h: Definition for ImageSkyModel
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

#ifndef SYNTHESIS_IMAGESKYMODEL_H
#define SYNTHESIS_IMAGESKYMODEL_H

#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <string>
#include <synthesis/MeasurementComponents/SkyModel.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/casa/Logging/LogMessage.h>
#include <casacore/casa/Logging/LogSink.h>
#include <casacore/casa/System/PGPlotter.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

// <summary> 
// Image Sky Model: Image-based Model for the Sky Brightness
// </summary>

// <use visibility=export>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
//   <li> <linkto class=SkyModel>SkyModel</linkto> class
//   <li> <linkto class=SkyEquation>SkyEquation</linkto> class
//   <li> <linkto class=ImageInterface>ImageInterface</linkto> class
//   <li> <linkto class=PagedImage>PagedImage</linkto> class
//   <li> <linkto module=MeasurementComponents>MeasurementComponents</linkto> module
//   <li> <linkto class=VisSet>VisSet</linkto> class
// </prerequisite>
//
// <etymology>
// ImageSkyModel describes an interface for Models to be used in
// the SkyEquation. It is derived from <linkto class=SkyModel>SkyModel</linkto>.
// </etymology>
//
// <synopsis> 
// A ImageSkyModel contains a number of separate models. The interface to
// SkyEquation is via an image per model. <linkto class=SkyEquation>SkyEquation</linkto> uses this image to
// calculate Fourier transforms, etc. Some (most) SkyModels are
// solvable: the SkyEquation can be used by the SkyModel to return
// gradients with respect to itself (via the image interface). Thus
// for a SkyModel to solve for itself, it calls the SkyEquation
// methods to get gradients of chi-squared with respect to the
// image pixel values (thus returning an image: basically a residual
// image). The SkyModel then uses these gradients as appropriate to
// update itself.
// </synopsis> 
//
// <example>
// See the example for <linkto class=SkyModel>SkyModel</linkto>.
// </example>
//
// <motivation>
// The properties of a model of the sky must be described
// for the <linkto class=SkyEquation>SkyEquation</linkto>.
// </motivation>
//
// <todo asof="97/10/01">
// <li> Multiple images in SkyModel
// <li> ComponentModel
// </todo>

class ImageSkyModel : public SkyModel {
public:

  // Empty constructor
  ImageSkyModel(const int maxNumModels=1);

  void setMaxNumberModels(const int maxNumModels);

  // Copy constructor
  ImageSkyModel(const ImageSkyModel& sm);

  // Add a componentlist
  virtual bool add(ComponentList& compList);
  //update componentlist
  virtual bool updatemodel(ComponentList& compList);


  // Add an image. maxNumXfr is the maximum Number of transfer functions
  // that we might want to associate with this image.
  virtual int add(ImageInterface<float>& image, const int maxNumXfr=100);
  //update model image...you have to have added it before...nmodels_p held has to be bigger that image here
  //its left to the caller to make sure the image is conformant...otherwise you are in trouble.
  virtual bool  updatemodel(const int thismodel, ImageInterface<float>& image);
  // Add a residual image
  virtual bool addResidual(int image, ImageInterface<float>& residual);

  // Destructor
  virtual ~ImageSkyModel();

  // Assignment operator
  ImageSkyModel& operator=(const ImageSkyModel& other);

  // Number of models contained
  virtual int numberOfModels() {return nmodels_p;};

  // MFS : Number of taylor terms per model
  virtual int numberOfTaylorTerms() {return 1;};

  // MFS : Reference Frequency
  virtual double getReferenceFrequency(){return 0.0;}

  // MFS : Index of Taylor term in array of nmodels x ntaylorterms
  //virtual Int getTaylorIndex(Int index){return 0;}
  virtual int getTaylorIndex(int index){return (int)(index/nfields_p);}

  // Is this model solveable?
  bool isSolveable(int model=0);

  // Free and fix the model (returns previous status). Free means that
  // it will be solved for in any solution.
  bool free(int model=0);
  bool  fix(int model=0);

  // Initialize for gradient search
  virtual void initializeGradients();

  // Finalize for gradient search
  virtual void finalizeGradients() {};

  // Does this have a component list?
  bool hasComponentList();

  bool isEmpty(int model=0);

  // Return the component list
  virtual ComponentList& componentList();

  // Return actual images to be used by SkyEquation. 
  // <group>
  ImageInterface<float>& image(int model=0);
  ImageInterface<Complex>& cImage(int model=0);
  ImageInterface<Complex>& XFR(int model=0, int numXFR=0);
  ImageInterface<float>& PSF(int model=0);
  ImageInterface<float>& gS(int model=0);
  ImageInterface<float>& residual(int model=0);
  ImageInterface<float>& ggS(int model=0);
  // if (doFluxScale(mod))  image(mod) *  fluxScale(mod)  
  // gives actual brightness distribution
  ImageInterface<float>& fluxScale(int model=0);
  ImageInterface<float>& work(int model=0);
  ImageInterface<float>& deltaImage(int model=0);
  // </group>

  // tells if this model needs to be multiplied by a flux scale image
  bool doFluxScale(int model=0);
  // require use of flux scale image
  void mandateFluxScale(int model=0);

  bool hasXFR(int model=0);

  // Add to Sum weights, Chi-Squared
  void addStatistics(float sumwt, float chisq) {sumwt_p+=sumwt;chisq_p+=chisq;}

  // Weight per model (channels, polarizations)
  Matrix<float>& weight(int model=0);

  // Solve for this SkyModel: This replaces the image with
  // the residual image
  virtual bool solve (SkyEquation& me);

  // Solve explicitly for the residuals: same as solve for
  // this class
  // modelToMs determines if predicted vis is put in the MODEL_DATA column
  bool solveResiduals (SkyEquation& me, bool modelToMS=false);

  // Make the approximate PSFs needed for each model
  virtual void makeApproxPSFs(SkyEquation& se);

  // Get current residual image: this is either that image specified via
  // addResidual, or a scratch image.
  // For example in WFImageSkyModel it might return the whole main image
  //rather than facets 
  virtual ImageInterface<float>& getResidual (int model=0);

  // Return the fitted beam for each model
  Vector<float>& beam(int model=0);

  // Set PGPlotter to be used
  void setPGPlotter(PGPlotter& pgp) { pgplotter_p = &pgp; }

  // This is the factor by which you multiply the worst outer
  // sidelobe by to get the threshold for the current cycle
  void setCycleFactor(float x) { cycleFactor_p = x; }

  // Cycle threshold will double in this number of iterations
  // (ie, use a large number if you don't want cycle threshold
  // to inch up)
  void setCycleSpeedup(float x) { cycleSpeedup_p = x; }

  // Yet another control for the minor cycle threshold.
  // This is in response to CAS-2673
  // This allows control similar to 'cyclefactor' - used in MFClarkCleanSkyModel
  void setCycleMaxPsfFraction(float x) { cycleMaxPsfFraction_p = x; }

  // Set the variable that switches on the progress display
  void setDisplayProgress (const bool display ) {displayProgress_p = display; };

  // Set a variable to indicate the polarization frame in the data (circular or linear).
  // This is used along with the user's choice of output Stokes parameter
  // to decide the stokesCoordinate of the temporary images "cImage".
  void setDataPolFrame(SkyModel::PolRep datapolrep) {dataPolRep_p = datapolrep;};

  // Tries to return a pointer to a TempImage (allocated with new, so remember
  // to use delete) with the given shape and CoordinateSystem.
  //
  // @param imgShp
  // @param imgCoords
  // @param nMouthsToFeed: If > 1 it is taken as a hint that it should leave
  //                       room for nMouthsToFeed - 1 more TempImages. 
  //
  // <throws>
  // AipsError on memory allocation error.
  // </throws>
  template<class M>
  static TempImage<M>* getTempImage(const TiledShape& imgShp,
                                    const CoordinateSystem& imgCoords,
                                    const unsigned int nMouthsToFeed=1);

protected:

  // Make Newton Raphson step internally. This is really an implementation
  // detail: it is useful for derived classes.
  // The modelToMS parameter is for committing to MODEL_DATA column of the MS
  // the predicted visibilities.

  bool makeNewtonRaphsonStep(SkyEquation& se,
			     bool incremental=false, bool modelToMS=false);


  // Get PGPlotter to be used
  PGPlotter* getPGPlotter() { return pgplotter_p; }

  int maxnmodels_p;
  int nmodels_p;
  //MFS
  int nfields_p;

  int maxNumXFR_p;

  float sumwt_p;
  float chisq_p;

  // ComponentList
  ComponentList* componentList_p;

  // Images
  Vector<std::string> imageNames_p;
  // Everything here can be just interface
  Block<ImageInterface<float> * > image_p;
  Block<ImageInterface<float> * > residual_p;

  // We actually create these
  Block<TempImage<Complex> * > cimage_p;
  Block<TempImage<Complex> * > cxfr_p;
  Block<TempImage<float> * > residualImage_p;
  Block<TempImage<float> * > gS_p;
  Block<TempImage<float> * > psf_p;
  Block<TempImage<float> * > ggS_p;
  // if (doFluxScale_p), image_p * fluxScale_p gives the true brightness
  Block<TempImage<float> * > fluxScale_p;
  Block<TempImage<float> * > work_p;
  Block<TempImage<float> * > deltaimage_p;
  Block<bool> solve_p;
  Block<bool> doFluxScale_p;

  Block<Matrix<float> * > weight_p;

  Block<Vector<float> * > beam_p;

  LogSink logSink_p;
  LogSink& logSink() {return logSink_p;};

  PGPlotter *pgplotter_p;
  bool displayProgress_p;
  // This is the factor by which you multiply the worst outer
  // sidelobe by to get the threshold for the current cycle
  float cycleFactor_p;
  // Cycle threshold will double in this number of iterations
  // (ie, use a large number if you don't want cycle threshold
  // to inch up)
  float cycleSpeedup_p;
  // Cycle threshold = maxResidual x min(Max-Psf-Fraction , cyclefactor x maxpsfsidelobe)
  float cycleMaxPsfFraction_p;
  // If PSF is done..should not redo it.
  bool donePSF_p;
  // check if model has been modified especially for continuing
  // a deconvolution
  bool modified_p;
  // Parameter to indicate the polaraization type of the data (circular or linear)
  // Required by cImage() to decide shapes.
  SkyModel::PolRep dataPolRep_p;
};



} //# NAMESPACE CASACORE - END


#ifndef AIPS_NO_TEMPLATE_SRC
#include <synthesis/MeasurementComponents/ImageSkyModel.tcc>
#endif //# AIPS_NO_TEMPLATE_SRC

#endif


