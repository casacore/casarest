//# VisTimeAverager.h: class to average VisBuffers in time
//# Copyright (C) 2000,2002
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

#ifndef MSVIS_VISTIMEAVERAGER_H
#define MSVIS_VISTIMEAVERAGER_H

#include <casacore/casa/aips.h>
#include <msvis/MSVis/VisBuffer.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

// <summary>
// A class to average VisBuffers in time
// </summary>
//
// <use visibility=export>
//
// <reviewed reviewer="" date="yyyy/mm/dd" tests="" demos="">
// </reviewed>

// <prerequisite>
//   <li> VisBuffer
// </prerequisite>
//
// <etymology>
// From "visibility", "time" and "averaging".
// </etymology>
//
// <synopsis>
// This class averages VisBuffers in time.
// </synopsis>
//
// <example>
// </example>
//
// <motivation>
// Collect all time averaging capabilities for VisBuffer averaging.
// </motivation>
//
// <thrown>
//    <li>
//    <li>
// </thrown>
//
// <todo asof="2000/09/01">
//   <li> averaging over other indices.
// </todo>

class VisTimeAverager
{
public:
  // Construct from the number of antennas, the averaging interval and
  // the pre-normalization flag
  VisTimeAverager (const int& nAnt, const double& interval,
		   const bool& prenorm);

  // Null destructor
  ~VisTimeAverager();

  // Reset the averager
  void reset();

  // Accumulate a VisBuffer
  void accumulate (const VisBuffer& vb);

  // Finalize averaging, and return the result
  void finalizeAverage (VisBuffer& avBuf);

private:
  // Prohibit null constructor, copy constructor and assignment for now
  VisTimeAverager();
  VisTimeAverager& operator= (const VisTimeAverager&);
  VisTimeAverager (const VisTimeAverager&);

  // Initialize the next accumulation interval
  void initialize();

  // Normalize the current accumulation
  void normalize();

  // Hash function to return the row offset for an interferometer (ant1, ant2)
  int hashFunction (const int& ant1, const int& ant2);

  // Number of antennas and channels
  int nAnt_p, nChan_p;

  // Averaging interval
  double interval_p;

  // Pre-normalization flag
  bool prenorm_p;

  // Start time and row of current accumulation
  double tStart_p;
  int avrow_p;

  // Flag to mark the first accumulation interval
  bool firstInterval_p;

  // Averaging buffer
  VisBuffer avBuf_p;
};


} //# NAMESPACE CASACORE - END

#endif


