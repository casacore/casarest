//# VLAIlluminationConvFunc.h: Definition for VLAIlluminationConvFunc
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

#ifndef SYNTHESIS_BEAMCALC_H
#define SYNTHESIS_BEAMCALC_H

//#include <casacore/casa/complex.h>
#include <casacore/images/Images/TempImage.h>
#include <casacore/casa/Exceptions.h>

namespace casacore
{
  enum BeamCalcBandCode
    {
      BeamCalc_VLA_L = 0,
      BeamCalc_VLA_C,
      BeamCalc_VLA_X,
      BeamCalc_VLA_U,
      BeamCalc_VLA_K,
      BeamCalc_VLA_Q,
      BeamCalc_VLA_4,

      BeamCalc_EVLA_L,
      BeamCalc_EVLA_S,
      BeamCalc_EVLA_C,
      BeamCalc_EVLA_X,
      BeamCalc_EVLA_U,
      BeamCalc_EVLA_K,
      BeamCalc_EVLA_A,
      BeamCalc_EVLA_Q,
      BeamCalc_EVLA_4,
      
      BeamCalc_NumBandCodes	/* this line last */
    };
  
  struct BeamCalcGeometry	/* all dimensions in meters, GHz */
  {
    char name[16];	/* name of antenna, e.g., VLA */
    double sub_h;	/* subreflector vertex height above primary vertex */
    double feedpos[3];	/* position of feed */
    double subangle;	/* angle subtended by the subreflector */
    double legwidth;	/* strut width */
    double legfoot;		/* distance from optic axis of leg foot */
    double legapex;		/* hight of leg intersection */
    double Rhole;		/* radius of central hole */
    double Rant;		/* antenna radius */
    double reffreq;		/* a reference frequency */
    double taperpoly[5];	/* polynomial expanded about reffreq */
    int ntaperpoly;		/* number of terms in polynomial */
    
    /* to be added later
       Double focus;
       Double dfeedpos[3];
       Double dsub_z;
    */
  };
  
  struct ApertureCalcParams
  {
    int oversamp;			/* average this many points per cell */
    TempImage<Complex> *aperture;	/* Jones planes [Nx,Ny,NStokes,NFreq]*/
    double x0, y0;			/* center of cell 0, 0, meters */
    double dx, dy;			/* increment in meters */
    int nx, ny;			/* calculation plane size in cells */
    /* last cell is at coordinates:
       X = x0 + (nx-1)*dx
       Y = y0 + (ny-1)*dy
    */
    double pa;			/* Parallactic angle, radians */
    double freq;			/* GHz */
    enum BeamCalcBandCode band;
  };
  
  extern struct BeamCalcGeometry BeamCalcGeometryDefaults[BeamCalc_NumBandCodes];
  
  int calculateAperture(struct ApertureCalcParams *ap);
};

#endif
