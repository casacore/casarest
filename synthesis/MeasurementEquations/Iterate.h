//# Iterate.h:
//# Copyright (C) 1996,2000,2001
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

#ifndef SYNTHESIS_ITERATE_H
#define SYNTHESIS_ITERATE_H

#include <casacore/casa/aips.h>
#include <string>
#include <casacore/casa/BasicSL/String.h>


namespace casacore { //# NAMESPACE CASACORE - BEGIN

// Base class for Iteration
class Iterate {
public:
  // Constructor
  Iterate() : numberIterations_(100), gain_(1.0),
       tolerance_(0.000001), threshold_(0.0), free_(false), mode_("") {};

  virtual ~Iterate() {};

  // Is this a free variable?
  void setFree()
    {free_=true;};
  void setNotFree()
    {free_=false;};
  bool free()
    {return(free_);};

  void setNumberIterations(const int n) {numberIterations_=n;};
  void setGain(const float g) {gain_=g;};
  void setTolerance(const float t) {tolerance_=t;};
  void setThreshold(const float t) {threshold_=t;};
  void setMode(const std::string m) {mode_=m;};

  int numberIterations() {return numberIterations_;};
  const float gain() {return gain_;};
  const float tolerance() {return tolerance_;};
  virtual const float threshold() {return threshold_;};
  const std::string mode() {return mode_;};

private:    
  int numberIterations_;
  double gain_;
  double tolerance_;
  double threshold_;
  bool free_;
  std::string mode_;
};


} //# NAMESPACE CASACORE - END

#endif
