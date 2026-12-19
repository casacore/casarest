//# VisBuffGroupAcc.h: class to group separately averaged VisBuffers
//# Copyright (C) 2008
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

#ifndef MSVIS_VISBUFFGROUPACC_H
#define MSVIS_VISBUFFGROUPACC_H

#include <casacore/casa/aips.h>
#include <string>
#include <msvis/MSVis/VisBuffAccumulator.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

// <summary>
// A class to group separately averaged VisBuffers 
// </summary>
//
// <use visibility=export>
//
// <reviewed reviewer="" date="yyyy/mm/dd" tests="" demos="">
// </reviewed>

// <prerequisite>
//   <li> VisBufferAccumulator
// </prerequisite>
//
// <etymology>
// 
// </etymology>
//
// <synopsis>
// This class groups separately averaged VisBuffers
// </synopsis>
//
// <example>
// </example>
//
// <motivation>
// To encapsulate in a single object multiple (averaged) VisBuffers
// for the solver.
//
// Used by calibration to generate multiple accumulations, e.g., per spw, when
// using combine='spw' and the data cannot be averaged over spw.
// </motivation>
//
// <thrown>
//    <li>
//    <li>
// </thrown>
//
// <todo asof="2008/08/04">
//   <li> ??
// </todo>

class VisBuffGroupAcc
{
public:
  // Construct from the number of antennas, spws, fields, the averaging interval and the pre-normalization flag
  VisBuffGroupAcc (const int& nAnt,
		   const int& nSpw,
		   const int& nFld,
		   const double& subinterval);

  // Null destructor
  ~VisBuffGroupAcc();

  // Accumulate a VisBuffer
  void accumulate (const VisBuffer& vb);

  // Finalize averaging, and return the result
  void finalizeAverage();

  // Make data amp- or phase-only
  void enforceAPonData(const std::string& apmode);

  // Optionally set cross-hands weights to zero, so they are 
  //   not used (e.g., for solving) subsequently, but remain
  //   present in case a general calibration (like P for linears)
  //   is applied that will mix them with the parallel hands
  void enforceSolveCorrWeights(const bool phandonly=false);

  // How many separate VisBuffers are contained herein?
  int nBuf() const {return nBuf_p;}

  int nAnt() const {return nAnt_p;}
  int nSpw() const {return nSpw_p;}
  int nFld() const {return nFld_p;}

  // The global timestamp
  double& globalTimeStamp() { return globalTimeStamp_p; };

  // Return reference to the indexed VisBuffer
  CalVisBuffer& operator()(const int& buf);
  CalVisBuffer& operator()(const int& spw, const int& fld);

  // Return a map from row numbers in the VisBuffer returned by the above
  // operator()s to row numbers in the corresponding input VisBuffer.  Only
  // useful if there is exactly one corresponding input VisBuffer or you are
  // sure that the last corresponding input VisBuffer will meet your
  // needs (i.e. all the corresponding input VisBuffers had same set of
  // antennas and the metadata you want also matches).  hurl controls whether
  // an exception will be thrown if the number of VisBuffers that went into the
  // output of operator() != 1.  Unfilled rows point to -1.
  const Vector<int>& outToInRow(const int buf, const bool hurl=true) const;
  const Vector<int>& outToInRow(const int spw, const int fld,
                                const bool hurl=true) const;
private:

  // Prohibit in-public null constructor, copy constructor and assignment
  VisBuffGroupAcc();
  VisBuffGroupAcc& operator= (const VisBuffGroupAcc&);
  VisBuffGroupAcc (const VisBuffGroupAcc&);

  // Number of antennas, spw, fld, buffers
  int nAnt_p, nSpw_p, nFld_p, nBuf_p;

  // Averaging interval
  double subinterval_p;

  // Pre-normalization flag
  bool prenorm_p;

  // Per-interval timestamp averaging
  double globalTimeStamp_p;

  // Averaging buffer  (length = nSpw_p x nFld_p)
  Block<VisBuffAccumulator*> VBA_p;
  
  // Map spw,fld to the buffer id
  Matrix<int> spwfldids_p;

};


} //# NAMESPACE CASACORE - END

#endif


