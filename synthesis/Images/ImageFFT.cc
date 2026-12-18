//# ImageFFT.cc: FFT an image
//# Copyright (C) 1995,1997,1998,1999,2000,2001,2002,2003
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
//# $Id: ImageFFT.cc 19940 2007-02-27 05:35:22Z Malte.Marquarding $


#include <synthesis/Images/ImageFFT.h>
#include <string>


#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/IO/ArrayIO.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Quanta/Unit.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/iostream.h>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>
#include <casacore/coordinates/Coordinates/LinearCoordinate.h>
#include <casacore/coordinates/Coordinates/SpectralCoordinate.h>
#include <casacore/coordinates/Coordinates/CoordinateUtil.h>
#if defined(casacore)
#include <casacore/lattices/LRegions/LCBox.h>
#include <casacore/lattices/LatticeMath/LatticeFFT.h>
#include <casacore/lattices/LEL/LatticeExpr.h>
#else
#include <casacore/lattices/LRegions/LCBox.h>
#include <casacore/lattices/LatticeMath/LatticeFFT.h>
#include <casacore/lattices/LEL/LatticeExpr.h>
#endif
#include <casacore/lattices/Lattices/SubLattice.h>
#include <casacore/lattices/Lattices/LatticeStepper.h>
#include <casacore/lattices/Lattices/MaskedLatticeIterator.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/TempImage.h>



namespace casacore { //# NAMESPACE CASACORE - BEGIN

ImageFFT::ImageFFT()
: itsTempImagePtr(0),
  itsInImagePtrFloat(0),
  itsInImagePtrComplex(0),
  itsDone(false)
{
}


ImageFFT::~ImageFFT()
{
   delete itsTempImagePtr;
   itsTempImagePtr = 0;
//
   delete itsInImagePtrFloat;
   itsInImagePtrFloat = 0;
//
   delete itsInImagePtrComplex;
   itsInImagePtrComplex = 0;
}

ImageFFT::ImageFFT(const ImageFFT& other)
: itsTempImagePtr(0),
  itsInImagePtrFloat(0),
  itsInImagePtrComplex(0),
  itsDone(false)
{
  if (this != &other) {
     if (other.itsTempImagePtr!=0) {
        itsTempImagePtr = other.itsTempImagePtr->cloneII();
     }
//
     if (other.itsInImagePtrFloat!=0) {
        itsInImagePtrFloat = other.itsInImagePtrFloat->cloneII();
     }
//
     if (other.itsInImagePtrComplex!=0) {
        itsInImagePtrComplex = other.itsInImagePtrComplex->cloneII();
     }
//
     itsDone = other.itsDone;
   }
}

ImageFFT& ImageFFT::operator=(const ImageFFT& other)
{
  if (this != &other) {
     delete itsTempImagePtr;
     itsTempImagePtr = 0;
     if (other.itsTempImagePtr!=0) {
        itsTempImagePtr = other.itsTempImagePtr->cloneII();
     }
//
     delete itsInImagePtrFloat;
     itsInImagePtrFloat = 0;
     if (other.itsInImagePtrFloat!=0) {
        itsInImagePtrFloat = other.itsInImagePtrFloat->cloneII();
     }
//
     delete itsInImagePtrComplex;
     itsInImagePtrComplex = 0;
     if (other.itsInImagePtrComplex!=0) {
        itsInImagePtrComplex = other.itsInImagePtrComplex->cloneII();
     }
//
     itsDone = other.itsDone;
   }
   return *this;
}



void ImageFFT::fftsky(const ImageInterface<float>& in)
{
   LogIO os(LogOrigin("ImageFFT", "fftsky()", WHERE));

// Try and find the sky first.   Exception if not there

   int dC;
   Vector<int> pixelAxes, worldAxes;
   findSky(os, dC, pixelAxes, worldAxes, in.coordinates(), true);

// Set pointer for the input image

   delete itsInImagePtrFloat;
   delete itsInImagePtrComplex;
   itsInImagePtrFloat = 0;
   itsInImagePtrComplex = 0;
//
   itsInImagePtrFloat = in.cloneII();

// Create TempImage

   delete itsTempImagePtr;
   itsTempImagePtr = 0;
   itsTempImagePtr = new TempImage<Complex>(in.shape(), in.coordinates());   

// Set new coordinate system in TempImage

   unsigned int dC2 = dC;
   setSkyCoordinates (os, *itsTempImagePtr, *itsInImagePtrFloat, dC2);

// Do complex FFT
  
   fftsky2(*itsTempImagePtr, *itsInImagePtrFloat, pixelAxes);
//
   itsDone = true;
}


void ImageFFT::fft(const ImageInterface<float>& in,
                   const Vector<bool>& axes)
{
   LogIO os(LogOrigin("ImageFFT", "fft(,,)", WHERE));

// Check axes are ok 

   checkAxes (in.coordinates(), in.ndim(), axes);

// Set pointer for the input image

   delete itsInImagePtrFloat;
   delete itsInImagePtrComplex;
   itsInImagePtrFloat = 0;
   itsInImagePtrComplex = 0;
   itsInImagePtrFloat = in.cloneII();

// Create TempImage

   delete itsTempImagePtr;
   itsTempImagePtr = 0;
   itsTempImagePtr = new TempImage<Complex>(in.shape(), in.coordinates());   

// Set new coordinate system in TempImage

   setCoordinates (os, *itsTempImagePtr, itsInImagePtrFloat->coordinates(), 
                   axes, in.shape());

// Do complex FFT
  
   fft2(*itsTempImagePtr, *itsInImagePtrFloat, axes);
// 
   itsDone = true;
}



void ImageFFT::fft(const ImageInterface<Complex>& in,
                   const Vector<bool>& axes)
{
   LogIO os(LogOrigin("ImageFFT", "fft(,,)", WHERE));

// Check axes are ok 

   checkAxes (in.coordinates(), in.ndim(), axes);

// Set pointer for the input image

   delete itsInImagePtrFloat;
   delete itsInImagePtrComplex;
   itsInImagePtrFloat = 0;
   itsInImagePtrComplex = 0;
   itsInImagePtrComplex = in.cloneII();

// Create TempImage

   delete itsTempImagePtr;
   itsTempImagePtr = 0;
   itsTempImagePtr = new TempImage<Complex>(in.shape(), in.coordinates());   

// Set new coordinate system in TempImage

   setCoordinates (os, *itsTempImagePtr, itsInImagePtrComplex->coordinates(), 
                   axes, in.shape());

// Do complex FFT
  
   fft3(*itsTempImagePtr, *itsInImagePtrComplex, axes);
// 
   itsDone = true;
}



void ImageFFT::getComplex(ImageInterface<Complex>& out)  const
{
   LogIO os(LogOrigin("ImageFFT", "getComplex()", WHERE));
   if (!itsDone) {
      os << "You must call function fft first" << LogIO::EXCEPTION;
   }
   if (!out.shape().isEqual(itsTempImagePtr->shape())) {
      os << "Input and output images have inconsistent shapes" << LogIO::EXCEPTION;
   }
//
   out.copyData(*itsTempImagePtr);
   copyMask(out);
   if (!out.setCoordinateInfo(itsTempImagePtr->coordinates())) {
      os << "Could not replace CoordinateSystem in output real image" << LogIO::EXCEPTION;
   }
//
   copyMiscellaneous(out);
}


void ImageFFT::getReal(ImageInterface<float>& out)  const
{
   LogIO os(LogOrigin("ImageFFT", "getReal()", WHERE));
   if (!itsDone) {
      os << "You must call function fft first" << LogIO::EXCEPTION;
   }
   if (!out.shape().isEqual(itsTempImagePtr->shape())) {
      os << "Input and output images have inconsistent shapes" << LogIO::EXCEPTION;
   }
//
   out.copyData(LatticeExpr<float>(real(*itsTempImagePtr)));
   copyMask(out);
//
   if (!out.setCoordinateInfo(itsTempImagePtr->coordinates())) {
      os << "Could not replace CoordinateSystem in output real image" << LogIO::EXCEPTION;
   }
//
   copyMiscellaneous(out);
}


void ImageFFT::getImaginary(ImageInterface<float>& out) const
{
   LogIO os(LogOrigin("ImageFFT", "getImaginary(,,)", WHERE));
   if (!itsDone) {
      os << "You must call function fft first" << LogIO::EXCEPTION;
   }
   if (!out.shape().isEqual(itsTempImagePtr->shape())) {
      os << "Input and output images have inconsistent shapes" << LogIO::EXCEPTION;
   }
//
   out.copyData(LatticeExpr<float>(imag(*itsTempImagePtr)));
   copyMask(out);
//
   if (!out.setCoordinateInfo(itsTempImagePtr->coordinates())) {
      os << "Could not replace CoordinateSystem in output imaginary image" << LogIO::EXCEPTION;
   }
//
   copyMiscellaneous(out);
}


void ImageFFT::getAmplitude(ImageInterface<float>& out) const
{
   LogIO os(LogOrigin("ImageFFT", "getAmplitude(,,)", WHERE));
   if (!itsDone) {
      os << "You must call function fft first" << LogIO::EXCEPTION;
   }
   if (!out.shape().isEqual(itsTempImagePtr->shape())) {
      os << "Input and output images have inconsistent shapes" << LogIO::EXCEPTION;
   }
//
   out.copyData(LatticeExpr<float>(abs(*itsTempImagePtr)));
   copyMask(out);
//
   if (!out.setCoordinateInfo(itsTempImagePtr->coordinates())) {
      os << "Could not replace CoordinateSystem in output amplitude image" << LogIO::EXCEPTION;
   }
//
   copyMiscellaneous(out);
}


void ImageFFT::getPhase(ImageInterface<float>& out) const
{
   LogIO os(LogOrigin("ImageFFT", "getPhase(,,)", WHERE));
   if (!itsDone) {
      os << "You must call function fft first" << LogIO::EXCEPTION;
   }
   if (!out.shape().isEqual(itsTempImagePtr->shape())) {
      os << "Input and output images have inconsistent shapes" << LogIO::EXCEPTION;
   }
//
   out.copyData(LatticeExpr<float>(arg(*itsTempImagePtr)));
   copyMask(out, *itsInImagePtrFloat);
//
   if (!out.setCoordinateInfo(itsTempImagePtr->coordinates())) {
      os << "Could not replace CoordinateSystem in output phase image" << LogIO::EXCEPTION;
   }
//
   copyMiscellaneous(out);
   out.setUnits(Unit("deg"));
}


// Private functions

void ImageFFT::checkAxes(const CoordinateSystem& cSys, unsigned int ndim, const Vector<bool>& axes)
{
   LogIO os(LogOrigin("ImageFFT", "checkAxes(,)", WHERE));
//
   if (axes.nelements() != ndim) {
      os << "The length of the axes vector must be the number of image dimensions" << LogIO::EXCEPTION;
   }

// See if we have the sky.  If the user wishes to FFT the sky, they
// must have both sky axes in their list

   int dC;
   Vector<int> pixelAxes, worldAxes;
   bool haveSky = findSky(os, dC, pixelAxes, worldAxes, cSys, false);
   if (haveSky) {
      if (axes(pixelAxes(0)) || axes(pixelAxes(1))) {
         if (! (axes(pixelAxes(0)) && axes(pixelAxes(1)))) {
            os << "You must specify both the DirectionCoordinate (sky) axes to FFT" << LogIO::EXCEPTION;
         }
      }
   }  
//

}

void ImageFFT::copyMask (ImageInterface<float>& out) const
{
   if (itsInImagePtrFloat!=0) {
      copyMask(out, *itsInImagePtrFloat);
   } else {
      copyMask(out, *itsInImagePtrComplex);
   }
}

void ImageFFT::copyMask (ImageInterface<Complex>& out) const
{
   if (itsInImagePtrFloat!=0) {
      copyMask(out, *itsInImagePtrFloat);
   } else {
      copyMask(out, *itsInImagePtrComplex);
   }
}


void ImageFFT::copyMask (ImageInterface<float>& out,
                         const ImageInterface<float>& in) const
{
   if (in.isMasked()) {
      if (out.isMasked() && out.hasPixelMask()) {
         if (!out.pixelMask().isWritable()) {
            LogIO os(LogOrigin("ImageFFT", "copyMask(...)", WHERE));
            os << LogIO::WARN << "The input image is masked but the output image does "<< endl;
            os << "not have a writable mask.  Therefore no mask will be transferred" << LogIO::POST;
            return;
         }
      } else {
         return;
      }
   } else {
      return;
   }


// Use the same stepper for input and output.

   IPosition cursorShape = out.niceCursorShape();
   LatticeStepper stepper (out.shape(), cursorShape, LatticeStepper::RESIZE);
  
// Create an iterator for the output to setup the cache.
// It is not used, because using putSlice directly is faster and as easy.
      
   LatticeIterator<float> dummyIter(out);
   RO_MaskedLatticeIterator<float> iter(in, stepper);
   Lattice<bool>& outMask = out.pixelMask();
   for (iter.reset(); !iter.atEnd(); iter++) {
      outMask.putSlice(iter.getMask(false), iter.position());
   }
}

void ImageFFT::copyMask (ImageInterface<float>& out,
                         const ImageInterface<Complex>& in) const
{
   if (in.isMasked()) {
      if (out.isMasked() && out.hasPixelMask()) {
         if (!out.pixelMask().isWritable()) {
            LogIO os(LogOrigin("ImageFFT", "copyMask(...)", WHERE));
            os << LogIO::WARN << "The input image is masked but the output image does "<< endl;
            os << "not have a writable mask.  Therefore no mask will be transferred" << LogIO::POST;
            return;
         } 
      } else {
         return;
      }
   } else {
      return;
   }
   

// Use the same stepper for input and output.
      
   IPosition cursorShape = out.niceCursorShape();   
   LatticeStepper stepper (out.shape(), cursorShape, LatticeStepper::RESIZE);   

// Create an iterator for the output to setup the cache.
// It is not used, because using putSlice directly is faster and as easy.
      
   LatticeIterator<float> dummyIter(out);
   RO_MaskedLatticeIterator<Complex> iter(in, stepper);   
   Lattice<bool>& outMask = out.pixelMask();
   for (iter.reset(); !iter.atEnd(); iter++) {
      outMask.putSlice(iter.getMask(false), iter.position());
   }
}

void ImageFFT::copyMask (ImageInterface<Complex>& out,
                         const ImageInterface<float>& in) const
{
   if (in.isMasked()) {
      if (out.isMasked() && out.hasPixelMask()) {
         if (!out.pixelMask().isWritable()) {
            LogIO os(LogOrigin("ImageFFT", "copyMask(...)", WHERE));
            os << LogIO::WARN << "The input image is masked but the output image does "<< endl;
            os << "not have a writable mask.  Therefore no mask will be transferred" << LogIO::POST;
            return;
         } 
      } else {
         return;
      }
   } else {
      return;
   }
   

// Use the same stepper for input and output.
      
   IPosition cursorShape = out.niceCursorShape();   
   LatticeStepper stepper (out.shape(), cursorShape, LatticeStepper::RESIZE);   

// Create an iterator for the output to setup the cache.
// It is not used, because using putSlice directly is faster and as easy.
      
   LatticeIterator<Complex> dummyIter(out);   
   RO_MaskedLatticeIterator<float> iter(in, stepper);
   Lattice<bool>& outMask = out.pixelMask();
   for (iter.reset(); !iter.atEnd(); iter++) {
      outMask.putSlice(iter.getMask(false), iter.position());
   }
}

void ImageFFT::copyMask (ImageInterface<Complex>& out,
                         const ImageInterface<Complex>& in) const
{
   if (in.isMasked()) {
      if (out.isMasked() && out.hasPixelMask()) {
         if (!out.pixelMask().isWritable()) {
            LogIO os(LogOrigin("ImageFFT", "copyMask(...)", WHERE));
            os << LogIO::WARN << "The input image is masked but the output image does "<< endl;
            os << "not have a writable mask.  Therefore no mask will be transferred" << LogIO::POST;
            return;
         } 
      } else {
         return;
      }
   } else {
      return;
   }
   

// Use the same stepper for input and output.
      
   IPosition cursorShape = out.niceCursorShape();   
   LatticeStepper stepper (out.shape(), cursorShape, LatticeStepper::RESIZE);   

// Create an iterator for the output to setup the cache.
// It is not used, because using putSlice directly is faster and as easy.
      
   LatticeIterator<Complex> dummyIter(out);   
   RO_MaskedLatticeIterator<Complex> iter(in, stepper);   
   Lattice<bool>& outMask = out.pixelMask();
   for (iter.reset(); !iter.atEnd(); iter++) {
      outMask.putSlice(iter.getMask(false), iter.position());
   }
}



void ImageFFT::copyMiscellaneous (ImageInterface<float>& out) const
{
   if (itsInImagePtrFloat!=0) {
      out.setMiscInfo(itsInImagePtrFloat->miscInfo());
      out.setImageInfo(itsInImagePtrFloat->imageInfo());
      out.setUnits(itsInImagePtrFloat->units());
      out.appendLog(itsInImagePtrFloat->logger());
   } else {
      out.setMiscInfo(itsInImagePtrComplex->miscInfo());
      out.setImageInfo(itsInImagePtrComplex->imageInfo());
      out.setUnits(itsInImagePtrComplex->units());
      out.appendLog(itsInImagePtrComplex->logger());
   }
}


void ImageFFT::copyMiscellaneous (ImageInterface<Complex>& out) const
{
   if (itsInImagePtrFloat!=0) {
      out.setMiscInfo(itsInImagePtrFloat->miscInfo());
      out.setImageInfo(itsInImagePtrFloat->imageInfo());
      out.setUnits(itsInImagePtrFloat->units());
      out.appendLog(itsInImagePtrFloat->logger());
   } else {
      out.setMiscInfo(itsInImagePtrComplex->miscInfo());
      out.setImageInfo(itsInImagePtrComplex->imageInfo());
      out.setUnits(itsInImagePtrComplex->units());
      out.appendLog(itsInImagePtrComplex->logger());
   }
}


void ImageFFT::fftsky2(ImageInterface<Complex>& out, 
                       const ImageInterface<float>& in,
                       const Vector<int>& pixelAxes)
{

// Do the FFT.  Use in place complex because it does
// all the unscrambling for me.  Replace masked values
// by zero and then convert to Complex.  LEL is a marvel.

   if (in.isMasked()) {
      float zero = 0.0;
      LatticeExpr<Complex> expr(toComplex(replace(in,zero)));
      out.copyData(expr);
   } else {
      LatticeExpr<Complex> expr(toComplex(in));
      out.copyData(expr);
   }    
//
   Vector<bool> whichAxes(in.ndim(), false);
   whichAxes(pixelAxes(0)) = true;
   whichAxes(pixelAxes(1)) = true;
   LatticeFFT::cfft(out, whichAxes, true);
}


void ImageFFT::fft2(ImageInterface<Complex>& out, 
                    const ImageInterface<float>& in,
                    const Vector<bool>& axes)
{

// Do the FFT.  Use in place complex because it does
// all the unscrambling for me.  Replace masked values
// by zero and then convert to Complex.  LEL is a marvel.

   float zero = 0.0;
   LatticeExpr<Complex> expr(toComplex(replace(in,zero)));
   out.copyData(expr);
//
   LatticeFFT::cfft(out, axes, true);
}

void ImageFFT::fft3(ImageInterface<Complex>& out, 
                    const ImageInterface<Complex>& in,
                    const Vector<bool>& axes)
{

// Do the FFT.  Use in place complex because it does
// all the unscrambling for me.  Replace masked values
// by zero.  LEL is a marvel.

   Complex zero(0.0,0.0);
   LatticeExpr<Complex> expr(replace(in,zero));
   out.copyData(expr);
//
   LatticeFFT::cfft(out, axes, true);
}


void ImageFFT::setSkyCoordinates (LogIO& os,
                                  ImageInterface<Complex>& out,
                                  const ImageInterface<float>& in,
                                  unsigned int dC)
//
// dC is the DC coordinate number
//
{
// Find the input CoordinateSystem

   CoordinateSystem cSys = in.coordinates();
   Vector<int> pixelAxes = cSys.pixelAxes(dC);
   AlwaysAssert(pixelAxes.nelements()==2,AipsError);

// Set the DirectionCoordinate axes to True

   Vector<bool> axes(cSys.nPixelAxes(), false);
   axes(pixelAxes(0)) = true;
   axes(pixelAxes(1)) = true;

// FT the CS

   Coordinate* pC = cSys.makeFourierCoordinate(axes, in.shape().asVector());

// Replace TempImage CS with the new one

   CoordinateSystem* pC2 = (CoordinateSystem*)(pC);
   if (!out.setCoordinateInfo(*pC2)) {
      os << "Could not replace Coordinate System in internal complex image" << LogIO::EXCEPTION;
   }
//
   delete pC; pC = 0;
   pC2 = 0;
}

void ImageFFT::setCoordinates (LogIO& os,
                               ImageInterface<Complex>& out,
                               const CoordinateSystem& cSys,
                               const Vector<bool>& axes,
                               const IPosition& shape)
{
// FT CS

   Coordinate* pC = cSys.makeFourierCoordinate(axes, shape.asVector());

// Replace TempImage CS with the fiddled one

   CoordinateSystem* pCS = (CoordinateSystem*)(pC);
   if (!out.setCoordinateInfo(*pCS)) {
      os << "Could not replace Coordinate System in internal complex image" << LogIO::EXCEPTION;
   }

//
   delete pC;
   pC = 0;
   pCS = 0;
}


bool ImageFFT::findSky(LogIO& os, int& dC, Vector<int>& pixelAxes,
                       Vector<int>& worldAxes, const CoordinateSystem& cSys,
                       bool throwIt)
{
   std::string error;
   bool ok = CoordinateUtil::findSky(error, dC, pixelAxes, worldAxes, cSys);
   if (!ok) {
      if (throwIt) {
         os << error << LogIO::EXCEPTION;
      } else {
         return false;
      }
   }
   return ok;
}

} //# NAMESPACE CASACORE - END

