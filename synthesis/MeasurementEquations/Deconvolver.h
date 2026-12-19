//# Deconvolver: defines classes for deconvolver.
//# Copyright (C) 1996-2007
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
//#
//# $Id$

#ifndef SYNTHESIS_DECONVOLVER_H
#define SYNTHESIS_DECONVOLVER_H

#include <casacore/casa/aips.h>
#include <string>
#include <memory>
#include <casacore/casa/Arrays/IPosition.h>
#include <casacore/casa/Quanta/Quantum.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/Measures/MPosition.h>
#include <casacore/measures/Measures/MRadialVelocity.h>
#if defined(casacore)
#include <casacore/lattices/LatticeMath/LatticeCleaner.h>
#else
#include <casacore/lattices/LatticeMath/LatticeCleaner.h>
#endif

#include <casacore/casa/namespace.h>
namespace casacore { //# NAMESPACE CASACORE - BEGIN
template<class T> class Lattice;
template<class T> class PagedImage;
template<class T> class TempImage;
template<class T> class ImageInterface;
template<class T> class LatticeConvolver;
template<class T> class ResidualEquation;
template<class T> class SubImage;


class File;
class CEMemModel;
class ClarkCleanLatModel;
class LatConvEquation;
class ImageMSCleaner;

// <summary> A simple deconvolver operating on images (no SkyEquation) </summary>

// <use visibility=export>

// <reviewed reviewer="" date="yyyy/mm/dd" tests="" demos="">
// </reviewed>

// <prerequisite>
//   <li> <linkto class="SkyEquation">SkyEquation</linkto>
//   <li> <linkto class="SkyModel">SkyModel</linkto>
// </prerequisite>
//
// <etymology>
// Undo convolution or at least try to do it !
// </etymology>
//
// <synopsis>
// This class is a container that allows many SkyComponents to be grouped
// together and manipulated as a group. In this respect this class is identical
// to the <linkto class="ComponentList">ComponentList</linkto> class. The user
// is encouraged to read the synopsis of that class for a general description
// of the capabilities of this class.
//
// This class is differs from the ComponentList class in the following ways:
// <ul>
// <li> All components are indexed starting at one. This means the first
//      component in this class is obtained by <src>component(1)</src> rather
//      than <src>component(0)</src> in the ComponentList class.
// <li> Copies of the components, rather than references, are returned to the
//      user. This means that this class needs a replace function whereas
//      ComponentList does not.
// <li> Components that have been removed from the list are stored in a
//      temporary place. In the ComponentList class once they are deleted they
//      are gone.
// <li> This class is derived from ApplicationObject and follows the AIPS++
//      conventions for "distributed objects". Hence the fuunctions in this
//      class can be made accessible from glish. 
// <li> This class can generate simulated components and add them to the list.
// </ul>
//
// There is a one-to-one correspondence between the functions in the glish
// componentlist object (see the AIPS++ User Reference manual) and functions in
// this class. This is make simplify the porting from glish to C++ of a glish
// script using the componentlist distributed object.
// </synopsis>
//
// <example>
// These examples are coded in the tDOcomponentlist.h file.
// <h4>Example 1:</h4>
// In this example a ComponentList object is created and used to calculate the
// ...
// <srcblock>
// </srcblock>
// </example>
//
// <motivation> 
// This class was written to make the componentlist classes usable from glish
// </motivation>
//
// <thrown>
// <li> AipsError - If an internal inconsistancy is detected, when compiled in 
// debug mode only.
// </thrown>
//
// <todo asof="1998/05/22">
//   <li> Nothing I hope. But I expect users will disagree.
// </todo>

class Deconvolver 
{
public:
  // "deconvolver" ctor
  Deconvolver();
  
  Deconvolver(const std::string& dirty, const std::string& psf);
  
  Deconvolver(const Deconvolver &other);
  Deconvolver &operator=(const Deconvolver &other);
  ~Deconvolver();

  // Open the given dirty image and psf
  // If warn is true,  print warnings about there being
  // no psf if one is not supplied.
  bool open(const std::string& dirty, const std::string& psf, bool warn=true);

  // After some cleaning, the dirty image is replaced with the
  // residual image in the deconvolver tool.  reopen reinstates
  // that dirty image; cannot be invoked before open has been
  // invoked
  bool reopen();
  
  // Flush the ms to disk and detach from the ms file. All function
  // calls after this will be a no-op.
  bool close();
  
  std::string dirtyname() const;
  std::string psfname() const;

  // Output a summary of the state of the object
  bool summary() const;
  
  // Return the state of the object as a string
  std::string state() const;
  
  // Return the image shape
  IPosition imageshape() const;

  // Restore
  bool restore(const std::string& model,
	       const std::string& image,
	       Quantity& bmaj, Quantity& bmin, Quantity& bpa);

  // Residual
  bool residual(const std::string& model,
	       const std::string& image);

  // Smooth
  bool smooth(const std::string& model,
	      const std::string& image,
	      Quantity& bmaj, Quantity& bmin, Quantity& bpa,
	      bool normalizeVolume);

  // Clean algorithm
  bool clean(const std::string& algorithm,
	     const int niter, const float gain, const Quantity& threshold,
	     const bool displayProgress,
             const std::string& model, const std::string& mask);

  //Clark Clean but image, psf, mask has to be 4-axes in the canonical casa order.
  //Useful for cleaning dirty images made in CASA
  //if mask is larger than a quarter of the image it will do a full image clean ...unlike the one below
  bool clarkclean(const int niter,
		  const float gain, const Quantity& threshold,
		  const std::string& model, const std::string& maskName,
		  float cycleFactor=1.5);

  // Clark Clean algorithm
  bool clarkclean(const int niter,
		  const float gain, const Quantity& threshold,
		  const bool displayProgress,
		  const std::string& model, const std::string& mask,
		  const int histBins,
		  const Vector<int>& psfPatchSize, const float maxExtPsf,
		  const float speedUp, int maxNumPix,
		  const int maxNumMajorCycles,
		  const int maxNumMinorIterations);
  
  
  // MEM algorithm    add other inputs as required
  bool mem(const std::string& algorithm,
	   const int niter, const Quantity& sigma,
	   const Quantity& targetFlux, 
	   bool constrainTargetFlux,
	   bool displayprogress,
	   const std::string& model,
	   const std::string& prior = "",
	   const std::string& mask = "",
	   const bool imagePlane = false);
  
  // make a prior image
  bool makeprior(const std::string& prior,
		 const std::string& templateImage,
		 const Quantity& lowClipfrom, 
		 const Quantity& lowClipto, 
		 const Quantity& highClipfrom, 
		 const Quantity& highClipto, 
		 const Vector<int>& blc,
		 const Vector<int>& trc);
  
  // Set up scales: based on scaleMethod = "nscales" or "uservector",
  // we will create the scale sizes in pixels via a power law or
  // use the user specified scale sizes.
  bool setscales(const std::string& scaleMethod, const int nscales,
		 const Vector<float>& userScaleSizes);
  
  // NNLS algorithm
  bool nnls(const std::string& algorithm, const int niter, const float tolerance,
	    const std::string& model,
	    const std::string& fluxMask, const std::string& dataMask);

  // Fourier transform the model and componentlist
  bool ft(const std::string& model, const std::string& transform);

  // Make an empty image
  bool make(const std::string& model);

  // Make an empty image with just one Stokes pixel (ie, for a mask)
  bool make1(const std::string& imagename);

  // Make an empty image modeled after templateImage
  bool make(const std::string& model, ImageInterface<float>& templateImage);

  // Make a Box Mask
  bool boxmask(const std::string& boxmask,
	       const Vector<int> blc,
	       const Vector<int> trc,
	       const Quantity& fillValue=1.0,
	       const Quantity& externalValue=0.0);

  //make a mask image from regions
  bool regionmask(const std::string& maskimage, Record* imageRegRec,
		  Matrix<Quantity>& blctrcs, const float& value=1.0);

  // Clip an image below some Stokes I threshold
  bool clipimage(const std::string& clippedImage, const std::string& inputImage,
		 const Quantity& threshold);

  // Fit the psf
  bool fitpsf(const std::string& psf, Quantity& mbmaj, Quantity& mbmin,
	      Quantity& mbpa);

  // Convolve one image with another
  bool convolve(const std::string& convolvedmodel,
		const std::string& model);

  // Make a Gaussian -- you might want to use it for convolution, etc
  bool makegaussian(const std::string& gaussianimage, Quantity& mbmaj, Quantity& mbmin,
	      Quantity& mbpa, bool normalizeVolume);

  

private:
  
  // Cut the inner quarter out of an image
  SubImage<float>* innerQuarter(PagedImage<float>& in);

  // Return full image as a SubImage
  SubImage<float>* allQuarters(PagedImage<float>& in);

  // Clone an image
  bool clone(const std::string& imageName, const std::string& newImageName);
  

  //find which axes are the spectral and pol one
  void findAxes();

  //check mask

  void checkMask(ImageInterface<float>& maskimage, int& xbeg, int& xend,
		 int& ybeg, int& yend);


  // setup lattice cleaner
  bool setupLatCleaner(const std::string& algorithm,
		       const int niter, const float gain, const Quantity& threshold,
		       const bool displayProgress);

  PagedImage<float>* dirty_p;
  PagedImage<float>* psf_p;

  LatticeConvolver<float>* convolver_p;
  ResidualEquation<Lattice<float> >* residEqn_p;
  LatConvEquation* latConvEqn_p;
  std::shared_ptr<ImageMSCleaner> cleaner_p;

  bool scalesValid_p;

  int nx_p, ny_p, npol_p, nchan_p;
  int chanAxis_p, polAxis_p;
  std::string mode_p;
  Quantity bmaj_p, bmin_p, bpa_p;
  bool beamValid_p;
  std::string dirtyName_p;
  std::string psfName_p;
  bool fullPlane_p;

  Vector<float> itsTotalFluxScale;
  float itsTotalFlux;
  Vector<float> scaleSizes_p;



  // Set the defaults
  void defaults();

  bool removeTable(const std::string& tablename);
  
  // Prints an error message if the deconvolver DO is detached and returns True.
  bool detached() const;

  std::string imageName() const;

  bool valid() const;

};

} //# NAMESPACE CASACORE - END

#endif
