//# ImagePolarimetry.cc: polarimetric analysis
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
//# $Id: ImagePolarimetry.cc 20652 2009-07-06 05:04:32Z Malte.Marquarding $

#include <casacore/casa/OS/Timer.h>
#include <numbers>
#include <casacore/casa/BasicSL/String.h>
#include <string>

#include <synthesis/Images/ImagePolarimetry.h>

#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/MaskedArray.h>
#include <casacore/casa/Arrays/MaskArrMath.h>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/coordinates/Coordinates/StokesCoordinate.h>
#include <casacore/coordinates/Coordinates/LinearCoordinate.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/scimath/Functionals/Polynomial.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/SubImage.h>
#include <casacore/images/Images/ImageExpr.h>
#include <synthesis/Images/ImageFFT.h>
#include <casacore/images/Regions/ImageRegion.h>
#include <casacore/images/Images/ImageSummary.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/lattices/Lattices/Lattice.h>
#if defined(casacore)
#include <casacore/lattices/LRegions/LCSlicer.h>
#include <casacore/lattices/LEL/LatticeExprNode.h>
#include <casacore/lattices/LEL/LatticeExpr.h>
#include <casacore/lattices/LRegions/LCPagedMask.h>
#else
#include <casacore/lattices/LRegions/LCSlicer.h>
#include <casacore/lattices/LEL/LatticeExprNode.h>
#include <casacore/lattices/LEL/LatticeExpr.h>
#include <casacore/lattices/LRegions/LCPagedMask.h>
#endif
#include <casacore/lattices/Lattices/TiledLineStepper.h>
#include <casacore/lattices/Lattices/LatticeStepper.h>
#include <casacore/lattices/Lattices/LatticeIterator.h>
#include <casacore/lattices/Lattices/MaskedLatticeIterator.h>
#if defined(casacore)
#include <casacore/lattices/LatticeMath/LatticeStatistics.h>
#else
#include <casacore/lattices/LatticeMath/LatticeStatistics.h>
#endif
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogOrigin.h>
#include <casacore/casa/BasicMath/Math.h>
#include <casacore/casa/BasicSL/Constants.h>
#include <casacore/scimath/Mathematics/NumericTraits.h>
#include <casacore/casa/System/PGPlotter.h>
#include <casacore/casa/System/ProgressMeter.h>
#include <casacore/casa/Quanta/QC.h>
#include <casacore/casa/Quanta/MVAngle.h>
#include <casacore/casa/Utilities/GenSort.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/BasicSL/String.h>

#include <casacore/casa/sstream.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

// Public functions

ImagePolarimetry::ImagePolarimetry (const ImageInterface<float>& image)
: itsFitterPtr(0),
  itsOldClip(0.0)
{
   itsInImagePtr = image.cloneII();
//
   itsStokesPtr.resize(4);
   itsStokesStatsPtr.resize(4);
   itsStokesPtr.set(0);
   itsStokesStatsPtr.set(0);
   findStokes();
}


ImagePolarimetry::ImagePolarimetry(const ImagePolarimetry &other) 
{
   operator=(other);
}


ImagePolarimetry &ImagePolarimetry::operator=(const ImagePolarimetry &other)
{
   if (this != &other) {
      if (itsInImagePtr!= 0) delete itsInImagePtr;
      itsInImagePtr = other.itsInImagePtr->cloneII();
//
      const unsigned int n = itsStokesPtr.nelements();
      for (unsigned int i=0; i<n; i++) {
         if (itsStokesPtr[i]!=0) {
            delete itsStokesPtr[i];
            itsStokesPtr[i] = 0;
         }
         if (other.itsStokesPtr[i]!=0) {
            itsStokesPtr[i] = other.itsStokesPtr[i]->cloneII();
         }
      }

// Just delete fitter. It will make a new one when needed.

      if (itsFitterPtr!= 0) {
         delete itsFitterPtr;
         itsFitterPtr = 0;
      }

// Remake Statistics objects as needed

      itsOldClip = 0.0;
      for (unsigned int i=0; i<n; i++) {
         if (itsStokesStatsPtr[i]!=0) {
            delete itsStokesStatsPtr[i];
            itsStokesStatsPtr[i] = 0;
         }
      }
   }
   return *this;
}


ImagePolarimetry::~ImagePolarimetry()
{
   cleanup();
}


// Public methods

ImageExpr<Complex> ImagePolarimetry::complexLinearPolarization()
{
   hasQU();
   LatticeExprNode node(formComplex(*itsStokesPtr[ImagePolarimetry::Q], 
                        *itsStokesPtr[ImagePolarimetry::U]));
   LatticeExpr<Complex> le(node);
   ImageExpr<Complex> ie(le, std::string("ComplexLinearPolarization"));
   fiddleStokesCoordinate(ie, Stokes::Plinear);    // Need a Complex Linear Polarization type
//
   ie.setUnits(itsInImagePtr->units());
   ie.setImageInfo(itsInImagePtr->imageInfo());
//
   return ie;
}

ImageExpr<Complex> ImagePolarimetry::complexFractionalLinearPolarization()
{
   LogIO os(LogOrigin("ImagePolarimetry", "complexFractionalLinearPolarization(...)", WHERE));
   hasQU();
   if (itsStokesPtr[ImagePolarimetry::I]==0) {
      os << "This image does not have Stokes I so cannot provide fractional linear polarization" << LogIO::EXCEPTION;
   }
//
   LatticeExprNode nodeQU(formComplex(*itsStokesPtr[ImagePolarimetry::Q], 
                          *itsStokesPtr[ImagePolarimetry::U]));
   LatticeExprNode nodeI(*itsStokesPtr[ImagePolarimetry::I]);
   LatticeExpr<Complex> le(nodeQU/nodeI);
   ImageExpr<Complex> ie(le, std::string("ComplexFractionalLinearPolarization"));
   fiddleStokesCoordinate(ie, Stokes::PFlinear);    // Need a Complex Linear Polarization type
//
   ie.setUnits(Unit(""));
   ImageInfo ii = itsInImagePtr->imageInfo();
//   ii.removeRestoringBeam();
   ie.setImageInfo(ii);
//
   return ie;
}

ImageExpr<float> ImagePolarimetry::fracLinPol(bool debias, float clip, float sigma)
{
   LogIO os(LogOrigin("ImagePolarimetry", "fracLinPol(...)", WHERE));
   hasQU();
   if (itsStokesPtr[ImagePolarimetry::I]==0) {
      os << "This image does not have Stokes I so cannot provide fractional linear polarization" << LogIO::EXCEPTION;
   }

// Make nodes

   LatticeExprNode nodePol = makePolIntNode(os, debias, clip, sigma, true, false);
   LatticeExprNode nodeI(*itsStokesPtr[ImagePolarimetry::I]);

// Make expression

   LatticeExpr<float> le(nodePol/nodeI);
   ImageExpr<float> ie(le, std::string("FractionalLinearPolarization"));
//
   ie.setUnits(Unit(""));
   ImageInfo ii = itsInImagePtr->imageInfo();
   ii.removeRestoringBeam();
   ie.setImageInfo(ii);

// Fiddle Stokes coordinate in ImageExpr

   fiddleStokesCoordinate(ie, Stokes::PFlinear);
//
   return ie;
}


ImageExpr<float> ImagePolarimetry::sigmaFracLinPol(float clip, float sigma)
//
// sigma_m = m * sqrt( (sigmaP/p)**2 + (sigmaI/I)**2) )
// sigmaP = sigmaQU
// sigmaI = sigmaI
//
{
   LogIO os(LogOrigin("ImagePolarimetry", "sigmaFracLinPol(...)", WHERE));
   hasQU();
   if (itsStokesPtr[ImagePolarimetry::I]==0) {
      os << "This image does not have Stokes I so cannot provide fractional linear polarization" << LogIO::EXCEPTION;
   }

// Make nodes.  Don't bother debiasing.

   bool debias = false;
   LatticeExprNode nodePol = makePolIntNode(os, debias, clip, sigma, true, false);
   LatticeExprNode nodeI(*itsStokesPtr[ImagePolarimetry::I]);

// Make expression.  We assume sigmaI = sigmaQU which is true with
// no dynamic range limititation.  Perhaps we should work out
// sigmaI as well.

   float sigma2 = sigmaLinPolInt(clip, sigma);
   LatticeExprNode n0(nodePol / nodeI);
   LatticeExprNode n1(pow(sigma2/nodePol,2));
   LatticeExprNode n2(pow(sigma2/nodeI,2));
   LatticeExpr<float> le(n0 * sqrt(n1 + n2));
   ImageExpr<float> ie(le, std::string("FractionalLinearPolarizationError"));
//
   ie.setUnits(Unit(""));
   ImageInfo ii = itsInImagePtr->imageInfo();
   ii.removeRestoringBeam();
   ie.setImageInfo(ii);

// Fiddle Stokes coordinate in ImageExpr

   fiddleStokesCoordinate(ie, Stokes::PFlinear);
//
   return ie;
}


ImageExpr<float> ImagePolarimetry::fracTotPol(bool debias, float clip, float sigma)
{
   LogIO os(LogOrigin("ImagePolarimetry", "fracTotPol(...)", WHERE));
//
   bool doLin = (itsStokesPtr[ImagePolarimetry::Q]!=0 &&
                 itsStokesPtr[ImagePolarimetry::U]!=0);
   bool doCirc = (itsStokesPtr[ImagePolarimetry::V]!=0);
   AlwaysAssert((doLin||doCirc), AipsError);    // Should never happen
   if (itsStokesPtr[ImagePolarimetry::I]==0) {
      os << "This image does not have Stokes I so cannot provide fractional linear polarization" 
         << LogIO::EXCEPTION;
   }

// Make nodes

   LatticeExprNode nodePol = makePolIntNode(os, debias, clip, sigma, doLin, doCirc);
   LatticeExprNode nodeI(*itsStokesPtr[ImagePolarimetry::I]);

// Make expression

   LatticeExpr<float> le(nodePol/nodeI);
   ImageExpr<float> ie(le, std::string("FractionalTotalPolarization"));
//
   ie.setUnits(Unit(""));
   ImageInfo ii = itsInImagePtr->imageInfo();
   ii.removeRestoringBeam();
   ie.setImageInfo(ii);

// Fiddle Stokes coordinate in ImageExpr

   fiddleStokesCoordinate(ie, Stokes::PFtotal);
//
   return ie;
}

ImageExpr<float> ImagePolarimetry::sigmaFracTotPol(float clip, float sigma)
//
// sigma_m = m * sqrt( (sigmaP/P)**2 + (sigmaI/I)**2) )
// sigmaP = sigmaQU
// sigmaI = sigmaI
//
{
   LogIO os(LogOrigin("ImagePolarimetry", "sigmaFracTotPol(...)", WHERE));
   bool doLin = (itsStokesPtr[ImagePolarimetry::Q]!=0 &&
                 itsStokesPtr[ImagePolarimetry::U]!=0);
   bool doCirc = (itsStokesPtr[ImagePolarimetry::V]!=0);
   AlwaysAssert((doLin||doCirc), AipsError);    // Should never happen
   if (itsStokesPtr[ImagePolarimetry::I]==0) {
      os << "This image does not have Stokes I so cannot provide fractional linear polarization" 
         << LogIO::EXCEPTION;
   }

// Make nodes.  Don't bother debiasing.

   bool debias = false;
   LatticeExprNode nodePol = makePolIntNode(os, debias, clip, sigma, doLin, doCirc);
   LatticeExprNode nodeI(*itsStokesPtr[ImagePolarimetry::I]);

// Make expression.  We assume sigmaI = sigmaQU which is true with
// no dynamic range limitation.  Perhaps we should work out
// sigmaI as well.

   float sigma2 = sigmaTotPolInt(clip, sigma);
   LatticeExprNode n0(nodePol / nodeI);
   LatticeExprNode n1(pow(sigma2/nodePol,2));
   LatticeExprNode n2(pow(sigma2/nodeI,2));
   LatticeExpr<float> le(n0 * sqrt(n1 + n2));
   ImageExpr<float> ie(le, std::string("FractionalLinearPolarizationError"));
//
   ie.setUnits(Unit(""));
   ImageInfo ii = itsInImagePtr->imageInfo();
   ii.removeRestoringBeam();
   ie.setImageInfo(ii);

// Fiddle Stokes coordinate in ImageExpr

   fiddleStokesCoordinate(ie, Stokes::PFlinear);
//
   return ie;
}



void ImagePolarimetry::fourierRotationMeasure(ImageInterface<Complex>& cpol,
                                              bool zeroZeroLag)
{
   LogIO os(LogOrigin("ImagePolarimetry", "fourierRotationMeasure(...)", WHERE));
   hasQU();

// Check image shape

   CoordinateSystem dCS;
   Stokes::StokesTypes dType = Stokes::Plinear;
   IPosition shape = singleStokesShape(dCS, dType);
   if (!cpol.shape().isEqual(shape)) {
      os << "The provided  image has the wrong shape " << cpol.shape() << endl;
      os << "It should be of shape " << shape  << LogIO::EXCEPTION;
   }

// Find spectral coordinate.  

   const CoordinateSystem& cSys = itsInImagePtr->coordinates();
   int spectralCoord, fAxis;
   findFrequencyAxis (spectralCoord, fAxis, cSys, -1);

// Make Complex (Q,U) image

   LatticeExprNode node;
   if (zeroZeroLag) {
      TempImage<float> tQ(itsStokesPtr[ImagePolarimetry::Q]->shape(),
                          itsStokesPtr[ImagePolarimetry::Q]->coordinates());
      if (itsStokesPtr[ImagePolarimetry::Q]->isMasked()) {
        tQ.makeMask(std::string("mask0"), true, true, false, false);
      }
      copyDataAndMask (tQ, *itsStokesPtr[ImagePolarimetry::Q]);
      subtractProfileMean (tQ, fAxis);
//
      TempImage<float> tU(itsStokesPtr[ImagePolarimetry::U]->shape(),
                          itsStokesPtr[ImagePolarimetry::U]->coordinates());
      if (itsStokesPtr[ImagePolarimetry::U]->isMasked()) {
        tU.makeMask(std::string("mask0"), true, true, false, false);
      }
      copyDataAndMask (tU, *itsStokesPtr[ImagePolarimetry::U]);
      subtractProfileMean (tU, fAxis);

// The TempImages will be cloned be LatticeExprNode so it's ok
// that they go out of scope

      node = LatticeExprNode(formComplex(tQ, tU));
   } else {
      node = LatticeExprNode(formComplex(*itsStokesPtr[ImagePolarimetry::Q], 
					 *itsStokesPtr[ImagePolarimetry::U]));
   }
   LatticeExpr<Complex> le(node);
   ImageExpr<Complex> ie(le, std::string("ComplexLinearPolarization"));

// Do FFT of spectral coordinate

   Vector<bool> axes(ie.ndim(),false);
   axes(fAxis) = true;
   ImageFFT fftserver;
   fftserver.fft(ie, axes);

// Recover Complex result. Coordinates are updated to include Fourier coordinate,
// miscellaneous things (MiscInfo, ImageInfo, units, history) and mask
// (if output has one) are copied to cpol

   fftserver.getComplex(cpol);

// Fiddle time coordinate to be a RotationMeasure coordinate

   Quantum<double> f = findCentralFrequency(cSys.coordinate(spectralCoord), ie.shape()(fAxis));
   fiddleTimeCoordinate(cpol, f, spectralCoord);

// Set Stokes coordinate to be correct type

   fiddleStokesCoordinate(cpol, Stokes::Plinear);

// Set units and ImageInfo

   cpol.setUnits(itsInImagePtr->units());
   cpol.setImageInfo(itsInImagePtr->imageInfo());
}


ImageExpr<float> ImagePolarimetry::linPolInt(bool debias, float clip, float sigma)
{
   LogIO os(LogOrigin("ImagePolarimetry", "linPolInt(...)", WHERE));
   if (itsStokesPtr[ImagePolarimetry::Q]==0 && itsStokesPtr[ImagePolarimetry::U]==0) {
      os << "This image does not have Stokes Q and U so cannot provide linear polarization" << LogIO::EXCEPTION;
   }

// Make node.  

   LatticeExprNode node = makePolIntNode(os, debias, clip, sigma, true, false);

// Make expression

   LatticeExpr<float> le(node);
   ImageExpr<float> ie(le, std::string("LinearlyPolarizedIntensity"));
//
   ie.setUnits(itsInImagePtr->units());
   ImageInfo ii = itsInImagePtr->imageInfo();
//   ii.removeRestoringBeam();
   ie.setImageInfo(ii);

// Fiddle Stokes coordinate in ImageExpr

   fiddleStokesCoordinate(ie, Stokes::Plinear);
//
   return ie;
}


float ImagePolarimetry::sigmaLinPolInt(float clip, float sigma)
//
// sigma_P = sigma_QU
//
{
   LogIO os(LogOrigin("ImagePolarimetry", "sigmaLinPolInt(...)", WHERE));
   if (itsStokesPtr[ImagePolarimetry::Q]==0 && itsStokesPtr[ImagePolarimetry::U]==0) {
      os << "This image does not have Stokes Q and U so cannot provide linear polarization" << LogIO::EXCEPTION;
   }

// Get value

   float sigma2 = 0.0;
   if (sigma > 0) {
      sigma2 = sigma;
   } else {
      sigma2 = ImagePolarimetry::sigma(clip);
   }
   return sigma2;
}



ImageExpr<float> ImagePolarimetry::linPolPosAng(bool radians) const
{
   LogIO os(LogOrigin("ImagePolarimetry", "linPolPosAng(...)", WHERE));
   if (itsStokesPtr[ImagePolarimetry::Q]==0 && itsStokesPtr[ImagePolarimetry::U]==0) {
      os << "This image does not have Stokes Q and U so cannot provide linear polarization" << LogIO::EXCEPTION;
   }

// Make expression. LEL function "pa" returns degrees

   float fac = 1.0;
   if (radians) fac = std::numbers::pi / 180.0;
   LatticeExprNode node(fac*pa(*itsStokesPtr[ImagePolarimetry::U], 
                               *itsStokesPtr[ImagePolarimetry::Q])); 
   LatticeExpr<float> le(node);
   ImageExpr<float> ie(le, std::string("LinearlyPolarizedPositionAngle"));
//
   if (radians) {
      ie.setUnits(Unit("rad"));
   } else {
      ie.setUnits(Unit("deg"));
   }
   ImageInfo ii = itsInImagePtr->imageInfo();
   ii.removeRestoringBeam();
   ie.setImageInfo(ii);

// Fiddle Stokes coordinate

   fiddleStokesCoordinate(ie, Stokes::Pangle);
//
   return ie;
}


ImageExpr<float> ImagePolarimetry::sigmaLinPolPosAng(bool radians, float clip, float sigma)
//
// sigma_PA = sigmaQU / 2P 
//
{
   LogIO os(LogOrigin("ImagePolarimetry", "sigmaLinPolPosAng(...)", WHERE));
   if (itsStokesPtr[ImagePolarimetry::Q]==0 && itsStokesPtr[ImagePolarimetry::U]==0) {
      os << "This image does not have Stokes Q and U so cannot provide linear polarization" << LogIO::EXCEPTION;
   }

// Make expression 

   float sigma2 = 0.0;
   if (sigma > 0) {
      sigma2 = sigma;
   } else {
      sigma2 = ImagePolarimetry::sigma(clip);
   }
   float fac = 0.5 * sigma2;
   if (!radians) fac *= 180 / std::numbers::pi;
   LatticeExprNode node(fac / 
      amp(*itsStokesPtr[ImagePolarimetry::U], *itsStokesPtr[ImagePolarimetry::Q])); 
   LatticeExpr<float> le(node);
   ImageExpr<float> ie(le, std::string("LinearlyPolarizedPositionAngleError"));
//
   if (radians) {
      ie.setUnits(Unit("rad"));
   } else {
      ie.setUnits(Unit("deg"));
   }
   ImageInfo ii = itsInImagePtr->imageInfo();
   ii.removeRestoringBeam();
   ie.setImageInfo(ii);

// Fiddle Stokes coordinate

   fiddleStokesCoordinate(ie, Stokes::Pangle);
//
   return ie;
}

float ImagePolarimetry::sigma(float clip)
{
   LogIO os(LogOrigin("ImagePolarimetry", "noise(...)", WHERE));
   float sigma2 = 0.0;
   if (itsStokesPtr[ImagePolarimetry::V]!=0) {
      os << LogIO::NORMAL << "Determined noise from V image to be ";
      sigma2 = ImagePolarimetry::sigma(ImagePolarimetry::V, clip);
   } else if (itsStokesPtr[ImagePolarimetry::Q]!=0 &&
              itsStokesPtr[ImagePolarimetry::U]!=0) {
      os << LogIO::NORMAL << "Determined noise from Q&U images to be ";
      float sq = ImagePolarimetry::sigma(ImagePolarimetry::Q, clip);
      float su = ImagePolarimetry::sigma(ImagePolarimetry::U, clip);
      sigma2 = (sq+su)/2.0;
   } else if (itsStokesPtr[ImagePolarimetry::Q]!=0) {
      os << LogIO::NORMAL << "Determined noise from Q image to be " << LogIO::POST;
      sigma2 = ImagePolarimetry::sigma(ImagePolarimetry::Q, clip);
   } else if (itsStokesPtr[ImagePolarimetry::U]!=0) {
      os << LogIO::NORMAL << "Determined noise from U image to be " << LogIO::POST;
      sigma2 = ImagePolarimetry::sigma(ImagePolarimetry::U, clip);
   } else if (itsStokesPtr[ImagePolarimetry::I]!=0) {
      os << LogIO::NORMAL << "Determined noise from I image to be " << LogIO::POST;
      sigma2 = ImagePolarimetry::sigma(ImagePolarimetry::I, clip);
   }
   os << sigma2 << LogIO::POST;
   return sigma2;
}



void ImagePolarimetry::rotationMeasure(ImageInterface<float>*& rmOutPtr,
                                       ImageInterface<float>*& rmOutErrorPtr,
                                       ImageInterface<float>*& pa0OutPtr,
                                       ImageInterface<float>*& pa0OutErrorPtr,
                                       ImageInterface<float>*& nTurnsOutPtr,
                                       ImageInterface<float>*& chiSqOutPtr,
                                       PGPlotter& plotter,
                                       int axis,  float rmMax, float maxPaErr,
                                       float sigma, float rmFg, bool showProgress)
{
   LogIO os(LogOrigin("ImagePolarimetry", "rotationMeasure(...)", WHERE));
   hasQU();

// Do we have anything to do ?

   if (!rmOutPtr && !rmOutErrorPtr && !pa0OutPtr && !pa0OutErrorPtr) {
      os << "No output images specified" << LogIO::EXCEPTION;
   }

// Find expected shape of output RM images (Stokes and spectral axes gone)

   CoordinateSystem cSysRM;
   int fAxis, sAxis;
   IPosition shapeRM = rotationMeasureShape(cSysRM, fAxis, sAxis, os, axis);
   IPosition shapeNTurns = shapeRM;
   IPosition shapeChiSq = shapeRM;

// Check RM image shapes

   if (rmOutPtr && !rmOutPtr->shape().isEqual(shapeRM)) {
      os << "The provided Rotation Measure image has the wrong shape " << rmOutPtr->shape() << endl;
      os << "It should be of shape " << shapeRM << LogIO::EXCEPTION;
   }
   if (rmOutErrorPtr && !rmOutErrorPtr->shape().isEqual(shapeRM)) {
      os << "The provided Rotation Measure error image has the wrong shape " << rmOutErrorPtr->shape() << endl;
      os << "It should be of shape " << shapeRM << LogIO::EXCEPTION;
   }

// Check position angle image shapes

   CoordinateSystem cSysPA;
   IPosition shapePA = positionAngleShape(cSysPA, fAxis, sAxis, os, axis);
   if (pa0OutPtr && !pa0OutPtr->shape().isEqual(shapePA)) {
      os << "The provided position angle at zero wavelength image has the wrong shape " << pa0OutPtr->shape() << endl;
      os << "It should be of shape " << shapePA << LogIO::EXCEPTION;
   }
   if (pa0OutErrorPtr && !pa0OutErrorPtr->shape().isEqual(shapePA)) {
      os << "The provided position angle at zero wavelength image has the wrong shape " << pa0OutErrorPtr->shape() << endl;
      os << "It should be of shape " << shapePA << LogIO::EXCEPTION;
   }

// nTurns and chi sq

   if (nTurnsOutPtr && !nTurnsOutPtr->shape().isEqual(shapeNTurns)) {
      os << "The provided nTurns image has the wrong shape " << nTurnsOutPtr->shape() << endl;
      os << "It should be of shape " << shapeNTurns << LogIO::EXCEPTION;
   }
   if (chiSqOutPtr && !chiSqOutPtr->shape().isEqual(shapeChiSq)) {
      os << "The provided chi squared image has the wrong shape " << chiSqOutPtr->shape() << endl;
      os << "It should be of shape " << shapeChiSq << LogIO::EXCEPTION;
   }

// Generate linear polarization position angle image expressions
// and error in radians

   bool radians = true;
   float clip = 10.0;
   ImageExpr<float> pa = linPolPosAng(radians);
   ImageExpr<float> paerr = sigmaLinPolPosAng(radians, clip, sigma);
   CoordinateSystem cSys0 = pa.coordinates();

// Set frequency axis units to Hz

   int fAxisWorld = cSys0.pixelAxisToWorldAxis(fAxis);
   if (fAxisWorld <0) {
      os << "World axis has been removed for the frequency pixel axis" << LogIO::EXCEPTION;
   }
//
   Vector<std::string> axisUnits = cSys0.worldAxisUnits();
   axisUnits(fAxisWorld) = std::string("Hz");
   if (!cSys0.setWorldAxisUnits(axisUnits)) {
      os << "Failed to set frequency axis units to Hz because " 
         << cSys0.errorMessage() << LogIO::EXCEPTION;
   }

// Do we have enough frequency pixels ?

   const unsigned int nFreq = pa.shape()(fAxis);
   if (nFreq < 3) {
      os << "This image only has " << nFreq << "frequencies, this is not enough"
         << LogIO::EXCEPTION;
   }

// Copy units only over.  The output images don't have a beam 
// so unset beam.   MiscInfo and history require writable II.  
// We leave this to the caller  who knows what sort of II these are.

   ImageInfo ii = itsInImagePtr->imageInfo();
   ii.removeRestoringBeam();   
   if (rmOutPtr) {
      rmOutPtr->setImageInfo(ii);
      rmOutPtr->setUnits(Unit("rad/m/m"));
   }
   if (rmOutErrorPtr) {
      rmOutErrorPtr->setImageInfo(ii);
      rmOutErrorPtr->setUnits(Unit("rad/m/m"));
   }      
   if (pa0OutPtr) {
      pa0OutPtr->setImageInfo(ii);
      pa0OutPtr->setUnits(Unit("deg"));
   }
   if (pa0OutErrorPtr) {
      pa0OutErrorPtr->setImageInfo(ii);
      pa0OutErrorPtr->setUnits(Unit("deg"));
   }   
   if (nTurnsOutPtr) {
      nTurnsOutPtr->setImageInfo(ii);
      nTurnsOutPtr->setUnits(Unit(""));
   }      
   if (chiSqOutPtr) {
      chiSqOutPtr->setImageInfo(ii);
      chiSqOutPtr->setUnits(Unit(""));
   }      

// Get lambda squared in m**2

   Vector<double> freqs(nFreq);
   Vector<float> wsq(nFreq);
   Vector<double> world;
   Vector<double> pixel(cSys0.referencePixel().copy());
   double c = QC::c().getValue(Unit("m/s"));
   double csq = c*c;
   for (unsigned int i=0; i<nFreq; i++) {
      pixel(fAxis) = i;
      if (!cSys0.toWorld(world, pixel)) {
         os << "Failed to convert pixel to world because " 
         << cSys0.errorMessage() << LogIO::EXCEPTION;
      }
      freqs(i) = world(fAxisWorld);
      wsq(i) = csq / freqs(i) / freqs(i);     // m**2
   }

// Sort into increasing wavelength 

   Vector<unsigned int> sortidx;
   GenSortIndirect<float>::sort (sortidx, wsq, Sort::Ascending, Sort::QuickSort|Sort::NoDuplicates);
   Vector<float> wsqsort(sortidx.nelements());
   for (unsigned int i=0; i<wsqsort.nelements(); i++) wsqsort(i) = wsq(sortidx(i));

// Make fitter

   if (itsFitterPtr==0) {
      itsFitterPtr = new LinearFitSVD<float>;

// Create and set the polynomial functional
// p = c(0) + c(1)*x where x = lambda**2
// PA = PA0 + RM*Lambda**2

      Polynomial<AutoDiff<float> > poly1(1);

// Makes a copy of poly1

      itsFitterPtr->setFunction(poly1);
   }

// Deal with masks.  The outputs are all given a mask if possible as we
// don't know at this point whether output points will be masked or not

   IPosition whereRM;
   bool isMaskedRM = false;
   Lattice<bool>* outRMMaskPtr = 0;
   if (rmOutPtr) {
      isMaskedRM = dealWithMask (outRMMaskPtr, rmOutPtr, os, std::string("RM"));
      whereRM.resize(rmOutPtr->ndim());
      whereRM = 0;
   }
//
   bool isMaskedRMErr = false;
   Lattice<bool>* outRMErrMaskPtr = 0;
   if (rmOutErrorPtr) {
      isMaskedRMErr = dealWithMask (outRMErrMaskPtr, rmOutErrorPtr, os, std::string("RM error"));
      whereRM.resize(rmOutErrorPtr->ndim());
      whereRM = 0;
   }
//
   IPosition wherePA;
   bool isMaskedPa0 = false;
   Lattice<bool>* outPa0MaskPtr = 0;
   if (pa0OutPtr) {
      isMaskedPa0 = dealWithMask (outPa0MaskPtr, pa0OutPtr, os, std::string("Position Angle"));
      wherePA.resize(pa0OutPtr->ndim());
      wherePA = 0;
   }
//
   bool isMaskedPa0Err = false;
   Lattice<bool>* outPa0ErrMaskPtr = 0;
   if (pa0OutErrorPtr) {
      isMaskedPa0Err = dealWithMask (outPa0ErrMaskPtr, pa0OutErrorPtr, os, std::string("Position Angle error"));
      wherePA.resize(pa0OutErrorPtr->ndim());
      wherePA = 0;
   }
//
   IPosition whereNTurns;
   bool isMaskedNTurns = false;
   Lattice<bool>* outNTurnsMaskPtr = 0;
   if (nTurnsOutPtr) {
      isMaskedNTurns = dealWithMask (outNTurnsMaskPtr, nTurnsOutPtr, os, std::string("nTurns"));
      whereNTurns.resize(nTurnsOutPtr->ndim());
      whereNTurns = 0;
   }
//
   IPosition whereChiSq;
   bool isMaskedChiSq = false;
   Lattice<bool>* outChiSqMaskPtr = 0;
   if (chiSqOutPtr) {
      isMaskedChiSq = dealWithMask (outChiSqMaskPtr, chiSqOutPtr, os, std::string("chi sqared"));
      whereChiSq.resize(nTurnsOutPtr->ndim());
      whereChiSq = 0;
   }
//
   Array<bool> tmpMaskRM(IPosition(shapeRM.nelements(), 1), true);
   Array<float> tmpValueRM(IPosition(shapeRM.nelements(), 1), 0.0f);
   Array<bool> tmpMaskPA(IPosition(shapePA.nelements(), 1), true);
   Array<float> tmpValuePA(IPosition(shapePA.nelements(), 1), 0.0f);
   Array<float> tmpValueNTurns(IPosition(shapeNTurns.nelements(), 1), 0.0f);
   Array<bool> tmpMaskNTurns(IPosition(shapeNTurns.nelements(), 1), true);
   Array<float> tmpValueChiSq(IPosition(shapeChiSq.nelements(), 1), 0.0f);
   Array<bool> tmpMaskChiSq(IPosition(shapeChiSq.nelements(), 1), true);

// Iterate

   const IPosition tileShape = pa.niceCursorShape();
   TiledLineStepper ts(pa.shape(), tileShape, fAxis);
   RO_MaskedLatticeIterator<float> it(pa, ts);
//
   float rm, rmErr, pa0, pa0Err, rChiSq, nTurns;
   unsigned int j, k, l, m;
//
   maxPaErr *= std::numbers::pi / 180.0;
   maxPaErr = abs(maxPaErr);
   bool doRM = whereRM.nelements() > 0;
   bool doPA = wherePA.nelements() > 0;
   bool doNTurns = whereNTurns.nelements() > 0;
   bool doChiSq = whereChiSq.nelements() > 0;
//
   ProgressMeter* pProgressMeter = 0;   
   if (showProgress) {
     double nMin = 0.0;
     double nMax = 1.0;
     for (int i=0; i<int(pa.ndim()); i++) {
        if (i!=fAxis) nMax *= pa.shape()(i);
     }
     pProgressMeter = new ProgressMeter(nMin, nMax, std::string("Profiles fitted"),
                                        std::string("Fitting"),
                                        std::string(""), std::string(""),
                                        true, max(1,int(nMax/100)));
   }

// As a (temporary?) workaround the cache of the main image is set up in
// such a way that it can hold the full frequency and stokes axes.
// The stokes axis is important, otherwise the cache is set up
// (by the TiledStMan) such that it can hold only 1 stokes
// with the result that iterating is tremendously slow.
// We also need to cast the const away from itsInImagePtr.

   const IPosition mainShape = itsInImagePtr->shape();
   unsigned int nrtiles = (1 + (mainShape(fAxis)-1) / tileShape(fAxis)) *
                  (1 + (mainShape(sAxis)-1) / tileShape(sAxis));
   ImageInterface<float>* mainImagePtr =
                          const_cast<ImageInterface<float>*>(itsInImagePtr);
   mainImagePtr->setCacheSizeInTiles (nrtiles);
//
   std::string posString;
   bool ok = false;
   IPosition shp;
   for (it.reset(); !it.atEnd(); it++) {

// Find rotation measure for this line

      if (plotter.isAttached()) {
         ostringstream oss;
         oss << it.position() + 1;
         posString = oss.str();
      }
      ok = findRotationMeasure (rm, rmErr, pa0, pa0Err, rChiSq, nTurns,
                                sortidx, wsqsort, it.vectorCursor(),
                                it.getMask(false),
                                paerr.getSlice(it.position(),it.cursorShape()),
                                rmFg, rmMax, maxPaErr, plotter, posString);

// Plonk values into output  image.  This is slow and clunky, but should be relatively fast
// c.f. the fitting.  Could be reimplemented with LatticeApply if need be.  Buffering 
// is hard because the navigator doesn't take a regular path.  If I used a LatticeStepper
// instead, the path would be regular and then I could buffer, but then the iteration 
// would be less efficient !!!

      j = k = l = m = 0;
      for (int i=0; i<int(it.position().nelements()); i++) {
         if (doRM && i!=fAxis && i!=sAxis) {
            whereRM(j) = it.position()(i);
            j++;
         }
         if (doPA && i!=fAxis) {
            wherePA(k) = it.position()(i);
            k++;
         }
         if (doNTurns && i!=fAxis && i!=sAxis) {
            whereNTurns(l) = it.position()(i);
            l++;
         }
         if (doChiSq && i!=fAxis && i!=sAxis) {
            whereChiSq(m) = it.position()(i);
            m++;
         }
      }
//
      if (isMaskedRM) {
         tmpMaskRM.set(ok);
         outRMMaskPtr->putSlice (tmpMaskRM, whereRM);
      }
      if (isMaskedRMErr) {
         tmpMaskRM.set(ok);
         outRMErrMaskPtr->putSlice (tmpMaskRM, whereRM);
      }
      if (isMaskedPa0) {
         tmpMaskPA.set(ok);
         outPa0MaskPtr->putSlice (tmpMaskPA, wherePA);
      }
      if (isMaskedPa0Err) {
         tmpMaskPA.set(ok);
         outPa0ErrMaskPtr->putSlice (tmpMaskPA, wherePA);
      }
      if (isMaskedNTurns) {
         tmpMaskNTurns.set(ok);
         outNTurnsMaskPtr->putSlice (tmpMaskNTurns, whereNTurns);
      }
      if (isMaskedChiSq) {
         tmpMaskChiSq.set(ok);
         outChiSqMaskPtr->putSlice (tmpMaskChiSq, whereChiSq);
      }

// If the output value is masked, the value itself is 0

      if (rmOutPtr) {
         tmpValueRM.set(rm);
         rmOutPtr->putSlice(tmpValueRM, whereRM);
      }
      if (rmOutErrorPtr) {
         tmpValueRM.set(rmErr);
         rmOutErrorPtr->putSlice(tmpValueRM, whereRM);
      }

// Position angles in degrees

      if (pa0OutPtr) {
         tmpValuePA.set(pa0*180/std::numbers::pi);
         pa0OutPtr->putSlice(tmpValuePA, wherePA);
      }
//
      if (pa0OutErrorPtr) {
         tmpValuePA.set(pa0Err*180/std::numbers::pi);
         pa0OutErrorPtr->putSlice(tmpValuePA, wherePA);
      }

// Number of turns and chi sq

      if (nTurnsOutPtr) {
         tmpValueNTurns.set(nTurns);
         nTurnsOutPtr->putSlice(tmpValueNTurns, whereNTurns);
      }
      if (chiSqOutPtr) {
         tmpValueChiSq.set(rChiSq);
         chiSqOutPtr->putSlice(tmpValueChiSq, whereChiSq);
      }
//
      if (showProgress) pProgressMeter->update(double(it.nsteps()));
   }
   if (showProgress) delete pProgressMeter;


// Clear the cache of the main image again.
   mainImagePtr->clearCache();
}

IPosition ImagePolarimetry::rotationMeasureShape(CoordinateSystem& cSys, int& fAxis,
                                                 int& sAxis, LogIO&, int spectralAxis) const
{

// Construction image CS

   CoordinateSystem cSys0 = coordinates();

// Find frequency axis

   int spectralCoord;
   findFrequencyAxis (spectralCoord, fAxis, cSys0, spectralAxis);

// Find Stokes axis (we know it has one)

   int afterCoord = -1;
   int stokesCoord = cSys0.findCoordinate(Coordinate::STOKES, afterCoord);
   Vector<int> pixelAxes = cSys0.pixelAxes(stokesCoord);
   sAxis = pixelAxes(0);

// What shape should the image be ?  Frequency and stokes axes should be gone.

   IPosition shape0 = ImagePolarimetry::shape();
   IPosition shape(shape0.nelements()-2);
//
   int j = 0;
   for (int i=0; i<int(shape0.nelements()); i++) {
      if (i!=fAxis && i!=sAxis) {
        shape(j) = shape0(i);
        j++;
      }
   }

// Create output coordinate system

   CoordinateSystem tmp;
   cSys = tmp;
   for (int i=0;i<int(cSys0.nCoordinates()); i++) {
      if (i!=spectralCoord && i!=stokesCoord) {
         cSys.addCoordinate(cSys0.coordinate(i));
      }
   }
//
   return shape;
}


IPosition ImagePolarimetry::positionAngleShape(CoordinateSystem& cSys, 
                                               int& fAxis, int& sAxis, LogIO&, int spectralAxis) const
{

// Construction image CS

   CoordinateSystem cSys0 = coordinates();

// Find frequency axis

   int spectralCoord = -1;
   findFrequencyAxis (spectralCoord, fAxis, cSys0, spectralAxis);

// Find Stokes axis (we know it has one)

   int afterCoord = -1;
   int stokesCoord = cSys0.findCoordinate(Coordinate::STOKES, afterCoord);
   Vector<int> pixelAxes = cSys0.pixelAxes(stokesCoord);
   sAxis = pixelAxes(0);

// Fiddle StokesCoordinate

   fiddleStokesCoordinate(cSys0, Stokes::Pangle);

// Create output coordinate system

   CoordinateSystem tmp;
   cSys = tmp;
   for (int i=0;i<int(cSys0.nCoordinates()); i++) {
      if (i!=spectralCoord) {
         cSys.addCoordinate(cSys0.coordinate(i));
      }
   }

// What shape should the image be ?  Frequency axis should be gone.
// and Stokes length 1

   IPosition shape0 = ImagePolarimetry::shape();
   IPosition shape(shape0.nelements()-1);
//
   int j = 0;
   for (int i=0; i<int(shape0.nelements()); i++) {
      if (i==sAxis) {
         shape(j) = 1;
         j++;
      } else {         
        if (i!=fAxis) {
           shape(j) = shape0(i);
           j++;
        }
      }
   }
//
   return shape;
}


ImageExpr<float> ImagePolarimetry::stokesI() const
{
   return makeStokesExpr(itsStokesPtr[ImagePolarimetry::I], Stokes::I, std::string("StokesI"));
}

float ImagePolarimetry::sigmaStokesI(float clip)
{
   return ImagePolarimetry::sigma(ImagePolarimetry::I, clip);
}

ImageExpr<float> ImagePolarimetry::stokesQ() const
{
   return makeStokesExpr(itsStokesPtr[ImagePolarimetry::Q], Stokes::Q, std::string("StokesQ"));
}

float ImagePolarimetry::sigmaStokesQ(float clip)
{
   return ImagePolarimetry::sigma(ImagePolarimetry::Q, clip);
}

ImageExpr<float> ImagePolarimetry::stokesU() const
{
   return makeStokesExpr(itsStokesPtr[ImagePolarimetry::U], Stokes::U, std::string("StokesU"));
}

float ImagePolarimetry::sigmaStokesU(float clip)
{
   return ImagePolarimetry::sigma(ImagePolarimetry::U, clip);
}

ImageExpr<float> ImagePolarimetry::stokesV() const
{
   return makeStokesExpr(itsStokesPtr[ImagePolarimetry::V], Stokes::V, std::string("StokesV"));
}

float ImagePolarimetry::sigmaStokesV(float clip)
{
   return ImagePolarimetry::sigma(ImagePolarimetry::V, clip);
}

ImageExpr<float> ImagePolarimetry::stokes(ImagePolarimetry::StokesTypes stokes) const
{
   Stokes::StokesTypes type = stokesType(stokes);
   return makeStokesExpr(itsStokesPtr[stokes], type, stokesName(stokes));
}

float ImagePolarimetry::sigmaStokes(ImagePolarimetry::StokesTypes stokes, float clip)
{
   return ImagePolarimetry::sigma(stokes, clip);
}

void ImagePolarimetry::summary(LogIO& os) const
{
   ImageSummary<float> s(*itsInImagePtr);
   s.list(os);
}



ImageExpr<float> ImagePolarimetry::totPolInt(bool debias, float clip, float sigma)
{
   LogIO os(LogOrigin("ImagePolarimetry", "totPolInt(...)", WHERE));
//
   bool doLin = (itsStokesPtr[ImagePolarimetry::Q]!=0 &&
                 itsStokesPtr[ImagePolarimetry::U]!=0);
   bool doCirc = (itsStokesPtr[ImagePolarimetry::V]!=0);
   AlwaysAssert((doLin||doCirc), AipsError);    // Should never happen

// Make node.  

   LatticeExprNode node = makePolIntNode(os, debias, clip, sigma, doLin, doCirc);

// Make expression

   LatticeExpr<float> le(node);
   ImageExpr<float> ie(le, std::string("totalPolarizedIntensity"));
   ie.setUnits(itsInImagePtr->units());     // Dodgy. The beam is now rectified
   ie.setImageInfo(itsInImagePtr->imageInfo());

// Fiddle Stokes coordinate in ImageExpr

   fiddleStokesCoordinate(ie, Stokes::Ptotal);
//
   return ie;
}


float ImagePolarimetry::sigmaTotPolInt(float clip, float sigma)
//
// sigma_P = sigma_QUV
//
{
   LogIO os(LogOrigin("ImagePolarimetry", "sigmaTotPolInt(...)", WHERE));
   bool doLin = (itsStokesPtr[ImagePolarimetry::Q]!=0 &&
                 itsStokesPtr[ImagePolarimetry::U]!=0);
   bool doCirc = (itsStokesPtr[ImagePolarimetry::V]!=0);
   AlwaysAssert((doLin||doCirc), AipsError);    // Should never happen

//
// Make expression 

   float sigma2 = 0.0;
   if (sigma > 0) {
      sigma2 = sigma;
   } else {
      sigma2 = ImagePolarimetry::sigma(clip);
   }
//
   return sigma2;
}


IPosition ImagePolarimetry::singleStokesShape(CoordinateSystem& cSys, Stokes::StokesTypes type) const
{
// We know the image has a Stokes coordinate or it
// would have failed at construction

   CoordinateSystem cSys0 = itsInImagePtr->coordinates();
   fiddleStokesCoordinate(cSys0, type);   
   cSys = cSys0;
//
   int afterCoord = -1;
   int iStokes = cSys0.findCoordinate(Coordinate::STOKES, afterCoord);
   Vector<int> pixelAxes = cSys0.pixelAxes(iStokes);
   IPosition shape = itsInImagePtr->shape();
   shape(pixelAxes(0)) = 1;
//
   return shape;
}


ImageExpr<float> ImagePolarimetry::depolarizationRatio (const ImageInterface<float>& im1,
                                                        const ImageInterface<float>& im2,
                                                        bool debias, float clip, float sigma)
{
   ImagePolarimetry p1 = ImagePolarimetry(im1);
   ImagePolarimetry p2 = ImagePolarimetry(im2);
//
   ImageExpr<float> m1(p1.fracLinPol(debias, clip, sigma));
   ImageExpr<float> m2(p2.fracLinPol(debias, clip, sigma));
   LatticeExprNode n1(m1/m2);
   LatticeExpr<float> le(n1);
   ImageExpr<float> depol(le, std::string("DepolarizationRatio"));
   return depol;
}

ImageExpr<float> ImagePolarimetry::sigmaDepolarizationRatio (const ImageInterface<float>& im1,
                                                             const ImageInterface<float>& im2,
                                                             bool debias, float clip, float sigma)
 {
   ImagePolarimetry p1 = ImagePolarimetry(im1);
   ImagePolarimetry p2 = ImagePolarimetry(im2);
//
   ImageExpr<float> m1 = p1.fracLinPol(debias, clip, sigma);
   ImageExpr<float> sm1 = p1.sigmaFracLinPol (clip, sigma);
//
   ImageExpr<float> m2 = p2.fracLinPol(debias, clip, sigma);
   ImageExpr<float> sm2 = p2.sigmaFracLinPol (clip, sigma);
//
   LatticeExprNode n0(m1/m2);
   LatticeExprNode n1(sm1*sm1/m1/m1);   
   LatticeExprNode n2(sm2*sm2/m2/m2);
   LatticeExprNode n3(n0 * sqrt(n1+n2));
   LatticeExpr<float> le(n3);
   ImageExpr<float> sigmaDepol(le, std::string("DepolarizationRatioError"));
   return sigmaDepol;
}



// Private functions


void ImagePolarimetry::cleanup()
{
   delete itsInImagePtr;   
   itsInImagePtr = 0;   
//
   for (unsigned int i=0; i<4; i++) {
      delete itsStokesPtr[i];
      itsStokesPtr[i] = 0;
//
      delete itsStokesStatsPtr[i];
      itsStokesStatsPtr[i] = 0;
   }
//
   if (itsFitterPtr!= 0) {
     delete itsFitterPtr;
     itsFitterPtr = 0;
   }
}


void ImagePolarimetry::copyDataAndMask(ImageInterface<float>& out,
                                       ImageInterface<float>& in) const
//
// Copy the data and mask from input to output. If the input is 
// masked, the output must already be masked and ready
//
{
// Do we need to stuff about with masks ?
   
   bool doMask = in.isMasked() && out.hasPixelMask();
   Lattice<bool>* pMaskOut = 0;
   if (doMask) {
      pMaskOut = &out.pixelMask();
      if (!pMaskOut->isWritable()) {
         doMask = false;
      }
   }

// Use the same stepper for input and output.
   
   IPosition cursorShape = out.niceCursorShape();
   LatticeStepper stepper (out.shape(), cursorShape, LatticeStepper::RESIZE);
   
// Create an iterator for the output to setup the cache.
// It is not used, because using putSlice directly is faster and as easy.

   LatticeIterator<float> dummyIter(out);
   RO_MaskedLatticeIterator<float> iter(in, stepper);
   for (iter.reset(); !iter.atEnd(); iter++) {
      out.putSlice (iter.cursor(), iter.position());
      if (doMask) {
         pMaskOut->putSlice(iter.getMask(false), iter.position());
      }
   }
}


void ImagePolarimetry::findFrequencyAxis (int& spectralCoord, int& fAxis,
                                          const CoordinateSystem& cSys, int spectralAxis) const
{
   LogIO os(LogOrigin("ImagePolarimetry", "findFrequencyAxis(...)", WHERE));
   spectralCoord = -1;
   fAxis = -1;
   if (spectralAxis >=0) {
      if (spectralAxis < int(cSys.nPixelAxes())) {
         fAxis = spectralAxis;
         int axisInCoordinate;
         cSys.findPixelAxis(spectralCoord, axisInCoordinate, fAxis);

// Check coordinate type is one of expected types

         bool ok = cSys.type(spectralCoord)==Coordinate::TABULAR ||
                   cSys.type(spectralCoord)==Coordinate::LINEAR ||  
                   cSys.type(spectralCoord)==Coordinate::SPECTRAL;
         if (!ok) {
            os << "The specified axis of type " << cSys.showType(spectralCoord) 
               << " cannot be a frequency axis" << LogIO::EXCEPTION;
         }
      } else {
         os << "Illegal spectral axis " << spectralAxis+1 << " given" << LogIO::EXCEPTION;
      }
   } else {   
      spectralCoord = findSpectralCoordinate(cSys, os, false);
      if (spectralCoord < 0) {
         for (unsigned int i=0; i<cSys.nCoordinates(); i++) {
            if (cSys.type(i)==Coordinate::TABULAR ||
                cSys.type(i)==Coordinate::LINEAR) {
               Vector<std::string> axisNames = cSys.coordinate(i).worldAxisNames();
               std::string tmp = axisNames(0);
               casacore::ToUpperCaseInPlace(tmp);
               if ((tmp.find(std::string("FREQ")) != std::string::npos)) {
                  spectralCoord = i;
                  break;
               }
            }
         }
      }
      if (spectralCoord < 0) {
         os << "Cannot find SpectralCoordinate in this image" << LogIO::EXCEPTION;
      } else {
         Vector<int> pixelAxes = cSys.pixelAxes(spectralCoord);
         fAxis = pixelAxes(0);
      }
   }
}


void ImagePolarimetry::findStokes()
{
   LogIO os(LogOrigin("ImagePolarimetry", "findStokes(...)", WHERE));

// Do we have any Stokes ?

   const CoordinateSystem& cSys = itsInImagePtr->coordinates();
   int afterCoord = -1;
   int iStokes = cSys.findCoordinate(Coordinate::STOKES, afterCoord);
   if (iStokes<0) {
      cleanup();
      os << "There is no Stokes Coordinate in this image" << LogIO::EXCEPTION;
   }
   if (afterCoord>0) {
      os << LogIO::WARN 
         << "There is more than one Stokes coordinate in this image. Only first considered" << LogIO::POST;
   }

// Find the pixel axis of the image which is Stokes

   Vector<int> pixelAxes = cSys.pixelAxes(iStokes);

// Make the regions

   const StokesCoordinate& stokes = cSys.stokesCoordinate(iStokes);
   const unsigned int ndim = itsInImagePtr->ndim();
   IPosition shape = itsInImagePtr->shape();
   IPosition blc(ndim,0);
   IPosition trc(shape-1);
//
   int pix;
   if (stokes.toPixel(pix, Stokes::I)) {
      itsStokesPtr[ImagePolarimetry::I] = makeSubImage(blc, trc, pixelAxes(0), pix);
   }
   if (stokes.toPixel(pix, Stokes::Q)) {
      itsStokesPtr[ImagePolarimetry::Q] = makeSubImage(blc, trc, pixelAxes(0), pix);
   }
   if (stokes.toPixel(pix, Stokes::U)) {
      itsStokesPtr[ImagePolarimetry::U] = makeSubImage(blc, trc, pixelAxes(0), pix);
   }
   if (stokes.toPixel(pix, Stokes::V)) { 
      itsStokesPtr[ImagePolarimetry::V] = makeSubImage(blc, trc, pixelAxes(0), pix);
   }
//
   if ( (itsStokesPtr[ImagePolarimetry::Q]!=0 && itsStokesPtr[ImagePolarimetry::U]==0) ||
        (itsStokesPtr[ImagePolarimetry::Q]==0 && itsStokesPtr[ImagePolarimetry::U]!=0)) {
      cleanup();
      os << "This Stokes coordinate has only one of Q and U. This is not useful" << LogIO::EXCEPTION;
   }
   if (itsStokesPtr[ImagePolarimetry::Q]==0 && 
       itsStokesPtr[ImagePolarimetry::U]==0 && 
       itsStokesPtr[ImagePolarimetry::V]==0) {
      cleanup();
      os << "This image has no Stokes Q, U, or V.  This is not useful" << LogIO::EXCEPTION;
   }
}


void ImagePolarimetry::fiddleStokesCoordinate(ImageInterface<float>& im, Stokes::StokesTypes type) const
{
   CoordinateSystem cSys = im.coordinates();
   fiddleStokesCoordinate(cSys, type);
   im.setCoordinateInfo(cSys);
}

void ImagePolarimetry::fiddleStokesCoordinate(CoordinateSystem& cSys, Stokes::StokesTypes type) const
{   
   int afterCoord = -1;
   int iStokes = cSys.findCoordinate(Coordinate::STOKES, afterCoord);
//
   Vector<int> which(1);
   which(0) = int(type);
   StokesCoordinate stokes(which);
   cSys.replaceCoordinate(stokes, iStokes);   
}

void ImagePolarimetry::fiddleStokesCoordinate(ImageInterface<Complex>& ie, Stokes::StokesTypes type) const
{   
   CoordinateSystem cSys = ie.coordinates();
//
   int afterCoord = -1;
   int iStokes = cSys.findCoordinate(Coordinate::STOKES, afterCoord);
//
   Vector<int> which(1);
   which(0) = int(type);
   StokesCoordinate stokes(which);
   cSys.replaceCoordinate(stokes, iStokes);   
   ie.setCoordinateInfo(cSys);
}

void ImagePolarimetry::fiddleTimeCoordinate(ImageInterface<Complex>& ie, const Quantum<double>& f,
                                            int coord) const
{   
   LogIO os(LogOrigin("ImagePolarimetry", "fiddleTimeCoordinate(...)", WHERE));
//
   CoordinateSystem cSys = ie.coordinates();
   Coordinate* pC = cSys.coordinate(coord).clone();
   AlwaysAssert(pC->nPixelAxes()==1,AipsError);
   AlwaysAssert(pC->type()==Coordinate::LINEAR,AipsError);
//
   Vector<std::string> axisUnits = pC->worldAxisUnits();
   axisUnits = std::string("s");
   if (!pC->setWorldAxisUnits(axisUnits)) {
      os << "Failed to set TimeCoordinate units to seconds because " << pC->errorMessage() << LogIO::EXCEPTION;
   }

// Find factor to convert from time (s) to rad/m/m

   Vector<double> inc = pC->increment();
   double ff = f.getValue(Unit("Hz"));
   double lambda = QC::c().getValue(Unit("m/s")) / ff;
   double fac = -std::numbers::pi * ff / 2.0 / lambda / lambda;
   inc *= fac;
//
   Vector<std::string> axisNames(1);
   axisNames = std::string("RotationMeasure");
   axisUnits = std::string("rad/m/m");
   Vector<double> refVal(1,0.0);
//
   LinearCoordinate lC(axisNames, axisUnits, refVal, inc, 
                       pC->linearTransform().copy(), pC->referencePixel().copy());
//
   cSys.replaceCoordinate(lC, coord);   
   ie.setCoordinateInfo(cSys);
   delete pC;
}


Quantum<double> ImagePolarimetry::findCentralFrequency(const Coordinate& coord, int shape) const
{
   AlwaysAssert(coord.nPixelAxes()==1,AipsError);
//
   Vector<double> pixel(1);
   Vector<double> world;
   pixel(0) = double(shape - 1) / 2.0;
   if (!coord.toWorld(world, pixel)) {
      LogIO os(LogOrigin("ImagePolarimetry", "findCentralFrequency(...)", WHERE));
      os << "Failed to convert pixel to world for SpectralCoordinate because " 
         << coord.errorMessage() << LogIO::EXCEPTION;
  }
  Vector<std::string> units = coord.worldAxisUnits();
  return Quantum<double>(world(0), units(0));
}


int ImagePolarimetry::findSpectralCoordinate(const CoordinateSystem& cSys, LogIO& os,
                                             bool fail) const
{
   int afterCoord = -1;
   int coord = cSys.findCoordinate(Coordinate::SPECTRAL, afterCoord);
   if (coord<0) {
      if (fail) os << "No spectral coordinate in this image" << LogIO::EXCEPTION;
   }
   if (afterCoord>0) {
      os << LogIO::WARN << "This image has more than one spectral coordinate; only first used"
         << LogIO::POST;
   }
   return coord;
}

bool ImagePolarimetry::findRotationMeasure (float& rmFitted, float& rmErrFitted,
                                            float& pa0Fitted, float& pa0ErrFitted,
                                            float& rChiSqFitted, float& nTurns,
                                            const Vector<unsigned int>& sortidx,
                                            const Vector<float>& wsq2, const Vector<float>& pa2,
                                            const Array<bool>& paMask2,
                                            const Array<float>& paerr2,
                                            float rmFg, float rmMax, float maxPaErr,
                                            PGPlotter& plotter, const std::string& posString)
//
// wsq is lambda squared in m**2 in increasing wavelength order
// pa is position angle in radians
// paerr is pa error in radians
// maxPaErr is maximum tolerated error in position angle
// rmfg is a user specified foreground RM rad/m/m
// rmmax is a user specified maximum RM
//
{ 
   static Vector<float> paerr;
   static Vector<float> pa;
   static Vector<float> wsq;

// Abandon if less than 2 points

   unsigned int n = sortidx.nelements();
   rmFitted = rmErrFitted = pa0Fitted = pa0ErrFitted = rChiSqFitted = 0.0;
   if (n<2) return false;

// Sort into decreasing frequency order and correct for foreground rotation
// Remember wsq already sorted.  Discard points that are too noisy or masked

   const Vector<float>& paerr1(paerr2.nonDegenerate(0));
   const Vector<bool>& paMask1(paMask2.nonDegenerate(0));
   paerr.resize(n);
   pa.resize(n);
   wsq.resize(n);
//
   unsigned int j = 0;
   for (unsigned int i=0; i<n; i++) {
      if (abs(paerr1(sortidx(i)))<maxPaErr && paMask1(sortidx(i))) {
         pa(j) = pa2(sortidx(i)) - rmFg*wsq2(i);
         paerr(j) = paerr1(sortidx(i));
         wsq(j) = wsq2(i);
         j++;
      }
   }
   n = j;
   if (n<=1) return false;
//
   pa.resize(n,true);
   paerr.resize(n,true);
   wsq.resize(n, true);

// Treat supplementary and primary points separately

   bool ok = false;
   if (n==2) {
      ok = rmSupplementaryFit(nTurns, rmFitted, rmErrFitted, pa0Fitted, pa0ErrFitted, 
                              rChiSqFitted, wsq, pa, paerr);
   } else {
      ok = rmPrimaryFit(nTurns, rmFitted, rmErrFitted, pa0Fitted, pa0ErrFitted, 
                        rChiSqFitted, wsq, pa, paerr, rmMax, plotter, posString);
   }

// Put position angle into the range 0->pi

   static MVAngle tmpMVA1;
   if (ok) {
      MVAngle tmpMVA0(pa0Fitted);
      tmpMVA1 = tmpMVA0.binorm(0.0);
      pa0Fitted = tmpMVA1.radian();

// Add foreground back on

      rmFitted += rmFg;
   }
   return ok;
}

void ImagePolarimetry::hasQU () const
{
   bool has = itsStokesPtr[ImagePolarimetry::Q]!=0 &&
              itsStokesPtr[ImagePolarimetry::U]!=0;
   if (!has) {
      LogIO os(LogOrigin("ImagePolarimetry", "hasQU(...)", WHERE));
      os << "This image does not have Stokes Q and U which are required for this function" << LogIO::EXCEPTION;
   }
}


ImageExpr<float> ImagePolarimetry::makeStokesExpr(ImageInterface<float>* imPtr,
                                                 Stokes::StokesTypes type, const std::string& name) const
{
   LogIO os(LogOrigin("ImagePolarimetry", "makeStokesExpr(...)", WHERE));
   if (imPtr==0) {
      os << "This image does not have Stokes " << Stokes::name(type) << LogIO::EXCEPTION;
   }

// Make node.  

   LatticeExprNode node(*imPtr);

// Make expression

   LatticeExpr<float> le(node);
   ImageExpr<float> ie(le, name);
   ie.setUnits(itsInImagePtr->units());
   fiddleStokesCoordinate(ie, type);
//
   return ie;
}



ImageInterface<float>* ImagePolarimetry::makeSubImage (IPosition& blc,
                                                       IPosition& trc, 
                                                       int axis, int pix) const
{
    blc(axis) = pix;
    trc(axis) = pix;
    LCSlicer slicer(blc, trc, RegionType::Abs);
    ImageRegion region(slicer);
    return new SubImage<float>(*itsInImagePtr, region);
}


LatticeExprNode ImagePolarimetry::makePolIntNode(LogIO& os, bool debias, float clip, float sigma,
                                                 bool doLin, bool doCirc)
{ 
   LatticeExprNode linNode, circNode, node;
//
   float sigma2 = 0.0;
   if (doLin) {
      if (debias) {
         if (sigma > 0.0) {
            sigma2 = sigma;
         } else {
            sigma2 = ImagePolarimetry::sigma(clip);
         }
      }
      linNode = LatticeExprNode(pow(*itsStokesPtr[ImagePolarimetry::U],2) + 
                                pow(*itsStokesPtr[ImagePolarimetry::Q],2));
   }
//
   if (doCirc) {
      if (debias) {
         if (sigma > 0.0) {
            sigma2 = sigma;
         } else {
            sigma2 = ImagePolarimetry::sigma(clip);
         }
      }
      circNode = LatticeExprNode(pow(*itsStokesPtr[ImagePolarimetry::V],2));
   }
//
   float sigmasq = sigma2 * sigma2;
   if (doLin && doCirc) {
      if (debias) {
         node = linNode + circNode - LatticeExprNode(sigmasq);
         os << LogIO::NORMAL << "Debiasing with sigma = " << sqrt(sigmasq) << LogIO::POST;
      } else {
         node = linNode + circNode;         
      }
   } else if (doLin) {
      if (debias) {
         node = linNode - LatticeExprNode(sigmasq);
         os << LogIO::NORMAL << "Debiasing with sigma  = " << sqrt(sigmasq) << LogIO::POST;
      } else {
         node = linNode;
      }
   } else if (doCirc) {  
      if (debias) {
         node = circNode - LatticeExprNode(sigmasq);
         os << LogIO::NORMAL << "Debiasing with sigma = " << sqrt(sigmasq) << LogIO::POST;
      } else {
         node = circNode;
      }
   }
//
   return LatticeExprNode(sqrt(node));
}


bool ImagePolarimetry::rmPrimaryFit(float& nTurns, float& rmFitted, float& rmErrFitted,
                                    float& pa0Fitted, float& pa0ErrFitted,
                                    float& rChiSqFitted, const Vector<float>& wsq,
                                    const Vector<float>& pa, const Vector<float>& paerr,
                                    float rmMax, PGPlotter& plotter, const std::string& posString)
{
   static Vector<float> plotPA;
   static Vector<float> plotPAErr;
   static Vector<float> plotPAErrY1;
   static Vector<float> plotPAErrY2;
   static Vector<float> plotPAFit;

// Assign position angle to longest wavelength consistent with
// RM < RMMax

   const unsigned int n = wsq.nelements();
   double dwsq = wsq(n-1) - wsq(0);
//
   float ppa = abs(rmMax)*dwsq + pa(0);
   float diff = ppa - pa(n-1);
   float t = 0.5;
   if (diff < 0) t = -0.5;
   int maxnpi = int(diff/std::numbers::pi + t);
//
   ppa = -abs(rmMax)*dwsq + pa(0);
   diff = ppa - pa(n-1);
   t = 0.5;
   if (diff < 0) t = -0.5;
   int minnpi = int(diff/std::numbers::pi + t);
// cout << "primary:: minnpi, maxnpi=" << minnpi << ", " << maxnpi << endl;

// Resize plotting vectors

   if (plotter.isAttached()) {
      plotPA.resize(n);
      plotPAErr.resize(n);
      plotPAErrY1.resize(n);
      plotPAErrY2.resize(n);
      plotPAFit.resize(n);
   }

// Loop over range of n*pi ambiguity

   Vector<float> fitpa(n);
   Vector<float> pars;
   float chiSq = 1e30;
   for (int h=minnpi; h<=maxnpi; h++) {
     fitpa(n-1) = pa(n-1) + std::numbers::pi*h;
     float rm0 = (fitpa(n-1) - pa(0))/ dwsq;

// Assign position angles to remaining wavelengths

     for (unsigned int k=1; k<n-1; k++) {
       ppa = pa(0) + rm0*(wsq(k)-wsq(0));
       diff = ppa - pa(k);
//
       t = 0.5;
       if (diff < 0) t = -0.5;
       int npi = int(diff/std::numbers::pi + t);
       fitpa(k) = pa(k) + npi*std::numbers::pi;
     }
     fitpa(0) = pa(0);

// Do least squares fit

     if (!rmLsqFit (pars, wsq, fitpa, paerr)) return false;

//
     if (pars(4) < chiSq) {
        chiSq = pars(4);
//
        nTurns = h;                   // Number of turns
        rmFitted = pars(0);           // Fitted RM
        rmErrFitted = pars(1);        // Error in RM
        pa0Fitted = pars(2);          // Fitted intrinsic angle
        pa0ErrFitted = pars(3);       // Error in angle
        rChiSqFitted = pars(4);       // Recued chi squared
        if (n > 2) rChiSqFitted /= float(n - 2);
//
        if (plotter.isAttached()) {
           plotPA = fitpa;
           plotPAErr = paerr;
//
           for (unsigned int k=0; k<n; k++) {
              plotPAFit(k) = pars(2) + pars(0)*wsq(k);
           }
        }
     }
   }

// Make plot

   if (plotter.isAttached()) {
     plotPA *= float(180.0) / float(std::numbers::pi);
     plotPAErr *= float(180.0) / float(std::numbers::pi);
     plotPAFit *= float(180.0) / float(std::numbers::pi);
     plotPAErrY1 = plotPA - plotPAErr;
     plotPAErrY2 = plotPA + plotPAErr;
//
     float yMinVal, yMaxVal;
     minMax(yMinVal, yMaxVal, plotPA);
     float dy = 0.05 * (yMaxVal - yMinVal);
//
     ostringstream oss;
     oss << "  nT = " << nTurns << ", ChiSq = " << rChiSqFitted;
//
     plotter.page();
     float dx = 0.05 * (wsq(n-1) - wsq(0));
     plotter.vstd();
     plotter.swin(wsq(0)-dx, wsq(n-1)+dx, yMinVal-dy, yMaxVal+dy);
     plotter.box("BCNST", 0.0, 0, "BCNST", 0.0, 0);
//
     plotter.lab("\\gl\\u2\\d (m\\u2\\d)", 
                 "Position Angle (degrees)", 
                 std::string("Pos=") + posString + oss.str());
//     
     plotter.pt(wsq, plotPA, 17);
     plotter.erry (wsq, plotPAErrY1, plotPAErrY2, 1.0);
     plotter.line(wsq, plotPAFit);

   }
//
   return true;
}



bool ImagePolarimetry::rmSupplementaryFit(float& nTurns, float& rmFitted, float& rmErrFitted,
                                          float& pa0Fitted, float& pa0ErrFitted,
                                          float& rChiSqFitted,  const Vector<float>& wsq,
                                          const Vector<float>& pa, const Vector<float>& paerr)
{

// For supplementary points find lowest residual RM

   const unsigned int n = wsq.nelements();
//
   float absRM = 1e30;
   Vector<float> fitpa(pa.copy());
   Vector<float> pars;
   for (int i=-2; i<3; i++) {
     fitpa(n-1) = pa(n-1) + std::numbers::pi*i;

// Do least squares fit

     if (!rmLsqFit (pars, wsq, fitpa, paerr)) return false;

// Save solution  with lowest absolute RM

     if (abs(pars(0)) < absRM) {
        absRM = abs(pars(0));
//
        nTurns = i;                        // nTurns
        rmFitted = pars(0);                // Fitted RM
        rmErrFitted = pars(1);             // Error in RM
        pa0Fitted = pars(2);               // Fitted intrinsic angle
        pa0ErrFitted = pars(3);            // Error in angle
        rChiSqFitted = pars(4);            // Reduced chi squared
        if (n > 2) rChiSqFitted /= float(n - 2);
     }

   }
//
  return true;
}




bool ImagePolarimetry::rmLsqFit (Vector<float>& pars, const Vector<float>& wsq,
                                 const Vector<float> pa, const Vector<float>& paerr) const
{

// Perform fit on unmasked data

   static Vector<float> solution;
   try {
     solution = itsFitterPtr->fit(wsq, pa, paerr);
   } catch (AipsError x) {
     return false;
   } 
//
   const Vector<double>& cv = itsFitterPtr->compuCovariance().diagonal();
   pars.resize(5);
   pars(0) = solution(1);
   pars(1) = sqrt(cv(1));
   pars(2) = solution(0);
   pars(3) = sqrt(cv(0));
   pars(4) = itsFitterPtr->chiSquare();
// 
   return true;
}


std::string ImagePolarimetry::stokesName (ImagePolarimetry::StokesTypes index) const
{
   if (index==ImagePolarimetry::I) {
      return std::string("I");
   } else if (index==ImagePolarimetry::Q) {
      return std::string("Q");
   } else if (index==ImagePolarimetry::U) {
      return std::string("U");
   } else if (index==ImagePolarimetry::V) {
      return std::string("V");
   } else {
      return std::string("??");
   }
}


Stokes::StokesTypes ImagePolarimetry::stokesType (ImagePolarimetry::StokesTypes index) const
{
   if (index==ImagePolarimetry::I) {
      return Stokes::I;
   } else if (index==ImagePolarimetry::Q) {
      return Stokes::Q;
   } else if (index==ImagePolarimetry::U) {
      return Stokes::U;
   } else if (index==ImagePolarimetry::V) {
      return Stokes::V;
   } else {
      return Stokes::Undefined;
   }
}


float ImagePolarimetry::sigma (ImagePolarimetry::StokesTypes index, float clip)
{
   float clip2 = abs(clip);
   if (clip2==0.0) clip2 = 10.0;
//
   if (clip2 != itsOldClip && itsStokesStatsPtr[index]!=0) {
      delete itsStokesStatsPtr[index];
      itsStokesStatsPtr[index] = 0;
   }
   if (itsStokesStatsPtr[index]==0) {

// Find sigma for all points inside +/- clip-sigma of the mean
// More joys of LEL

      const ImageInterface<float>* p = itsStokesPtr[index];
      LatticeExprNode n1 (*p);
      LatticeExprNode n2 (n1[abs(n1-mean(n1)) < clip2*stddev(n1)]);
      LatticeExpr<float> le(n2);
//
      itsStokesStatsPtr[index] = new LatticeStatistics<float>(le, false, false);
   }
//
   Array<float> sigmaA;
   itsStokesStatsPtr[index]->getConvertedStatistic(sigmaA, LatticeStatsBase::SIGMA);
   if (sigmaA.nelements()==0) {
      LogIO os(LogOrigin("ImagePolarimetry", "sigma(...)", WHERE));
      os << "No good points in clipped determination of the noise " 
         << "for the Stokes " << stokesName(index) << " image" << LogIO::EXCEPTION;
   }
//
   itsOldClip = clip2;
   return sigmaA(IPosition(1,0));
}


void ImagePolarimetry::subtractProfileMean (ImageInterface<float>& im, unsigned int axis) const
{
   const IPosition tileShape = im.niceCursorShape();
   TiledLineStepper ts(im.shape(), tileShape, axis);
   LatticeIterator<float> it(im, ts);
//
   float dMean;
   if (im.isMasked()) {
      const Lattice<bool>& mask = im.pixelMask();
      for (it.reset(); !it.atEnd(); it++) {
         const Array<float>& p = it.cursor();
         const Array<bool>& m = mask.getSlice(it.position(), it.cursorShape());
         const MaskedArray<float> ma(p, m, true);
         dMean = mean(ma);
//
         it.rwVectorCursor() -= dMean;
      }

   } else {
      for (it.reset(); !it.atEnd(); it++) {
         dMean = mean(it.vectorCursor());
         it.rwVectorCursor() -= dMean;
      }
   }
}


bool ImagePolarimetry::dealWithMask (Lattice<bool>*& pMask, ImageInterface<float>*& pIm,
                                     LogIO& os, const std::string& type) const
{
   bool isMasked = false;
   if (!pIm->isMasked()) {
      if (pIm->canDefineRegion()) {
         pIm->makeMask("mask0", true, true, true, true);
         isMasked = true;
      } else {
         os << LogIO::WARN << "Could not create a mask for the output " << type << " image" << LogIO::POST;
      }
   } else {
      isMasked = true;
   }
//
   if (isMasked) {
      pMask = &(pIm->pixelMask());
      if (!pMask->isWritable()) {
         isMasked = false;
         os << LogIO::WARN << "The output " << type << " image has a mask but it's not writable" << LogIO::POST;
      }
   }
   return isMasked;
}

} //# NAMESPACE CASACORE - END

