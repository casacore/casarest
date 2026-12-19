//# StokesImageUtil.h: Definitions for Stokes Image utilities
//# Copyright (C) 1996,1997,1998,1999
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

#ifndef SYNTHESIS_STOKESIMAGEUTIL_H
#define SYNTHESIS_STOKESIMAGEUTIL_H

#include <casacore/casa/aips.h>
#include <casacore/casa/BasicSL/Complex.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/casa/Quanta/Quantum.h>
#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <synthesis/MeasurementComponents/ImageSkyModel.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

// <summary> 
// </summary>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
// </prerequisite>
//
// <etymology>
// </etymology>
//
// <synopsis> 
// </synopsis> 
//
// <example>
// <srcblock>
// </srcblock>
// </example>
//
// <motivation>
// </motivation>
//
// <todo asof="">
// </todo>


class StokesImageUtil {
  
public:

  // Make a Gaussian PSF
  //<group>
  static void MakeGaussianPSF(ImageInterface<float>& psf, Vector<float>& beam,
			      bool norm=false);
  static void MakeGaussianPSF(ImageInterface<float>& psf,
			      Quantity& bmaj, Quantity& bmin, Quantity& bpa,
			      bool norm=false);
  //</group>
  
  // Fit a Gaussian PSF
  //<group>
  static bool FitGaussianPSF(ImageInterface<float>& psf, Vector<float>& beam);
  static bool FitGaussianPSF(ImageInterface<float>& psf,
			     Quantity& bmaj, Quantity& bmin, Quantity& bpa);
  //</group>
  // Locat peak of PSF return pos, peak and first plane that satisfies 
  // peak >0.9
  
  static void locatePeakPSF(ImageInterface<float>& psf, int& xpos, int& ypos,
			    float& amp, Matrix<float>& psfplane);

  // Convolve a Stokes Image in place
  //<group>
  static void Convolve(ImageInterface<float>& image,
		       ImageInterface<float>& psf);
  static void Convolve(ImageInterface<float>& image, float bmaj,
		       float bmin, float bpa, bool normalizeVolume=false);
  static void Convolve(ImageInterface<float>& image,
		       Quantity& bmaj, Quantity& bmin, Quantity& bpa,
		       bool normalizeVolume=false);
  //</group>
  
  
  // Zero selected planes of a Stokes image
  static void Zero(ImageInterface<float>& image, Vector<bool>& mask);

  // Mask mask iif(image > threshhold), where threshhold is in image's units.
  static void MaskFrom(ImageInterface<float>& mask,
		       ImageInterface<float>& image,
		       const double threshhold);

  // This version uses threshold.get("Jy").getValue().
  static void MaskFrom(ImageInterface<float>& mask,
		       ImageInterface<float>& image,
		       const Quantity& threshold);
  

  // Zero pixels where Stokes I < some value
  static void MaskOnStokesI(ImageInterface<float>& image, const Quantity& threshold);

  // Make a box mask
  static void BoxMask(ImageInterface<float>& mask, const IPosition& blc,
		      const IPosition& trc, const float value);

  // Constrain a Stokes Image
  static void Constrain(ImageInterface<float>& image);
  
  // Convert to Stokes Image
  static void From(ImageInterface<Complex>& out,
		   ImageInterface<float>& in);
  
  // Convert to Stokes Image
  static void To(ImageInterface<float>& out, ImageInterface<Complex>& in);

  // Direct copy from Float to Complex with 
  static void directCFromR(ImageInterface<Complex>& out,
		   ImageInterface<float>& in);
  
  // Direct copy To Float...
  static void directCToR(ImageInterface<float>& out, ImageInterface<Complex>& in);

  
  // Convert to Stokes PSF
  static void ToStokesPSF(ImageInterface<float>& out, ImageInterface<Complex>& in);
  
  // Find the mapping from pixel on the Stokes Axis to I,Q,U,V
  static int StokesPolMap(Vector<int>& map, const CoordinateSystem& coord);
  
  // Find the mapping from pixel on the Stokes Axis to either XX,XY,YX,YY
  // of LL, LR, RL, RR. Return type as well: Linear:1, Circular 0
  static int CStokesPolMap(Vector<int>& map, SkyModel::PolRep& polframe,
			   const CoordinateSystem& coord);
  
  // Find all mappings from coordinate to axis number
  static bool StokesMap(Vector<int>& map, const CoordinateSystem& coord);
  
  //Create a CoordinateSystem from a MeasurementSet and other info
  static CoordinateSystem StokesCoordFromMS(const IPosition& shape,
					    Vector<double>& deltas,
					    MeasurementSet& ms);
  
  // Create a CoordinateSystem from a MeasurementSet and other info
  static CoordinateSystem StokesCoordFromMS(const IPosition& shape,
					    Vector<double>& deltas,
					    MeasurementSet& ms,
					    Vector<int>& whichStokes,
					    bool doCStokes=false,
					    int fieldID=0, int SPWID=0,
					    int feedID=0);
  
  // Create a CoordinateSystem 
  static CoordinateSystem CStokesCoord(//const IPosition& shape,
				       const CoordinateSystem& coord, 
				       Vector<int>& whichStokes,
				       SkyModel::PolRep  polRep=SkyModel::CIRCULAR);
  /*
  static CoordinateSystem
  CStokesCoordFromImage(const ImageInterface<Complex>& image,
			Vector<Int>& whichStokes,
			SkyModel::PolRep polRep);
  */
  // Change the stokes representation (but not the data!)
  static void changeCStokesRep(ImageInterface<Complex>& image,
			       SkyModel::PolRep polRep);

  static void changeLabelsStokesToCorrStokes(StokesCoordinate &stokesCoord, 
					                             SkyModel::PolRep polRep,
                                                                     Vector<int>&whichStokes);

  // check to see if Image coordinates have the standard order:
  // Direction, Stokes, Spectral.  Returns false if this is not
  // the order, or if any are missing
  // <group>
  static bool standardImageCoordinates(const CoordinateSystem& coords);
  static bool standardImageCoordinates(const ImageInterface<Complex>& image);
  static bool standardImageCoordinates(const ImageInterface<float>& image);
  // </group>

};

} //# NAMESPACE CASACORE - END

#endif


