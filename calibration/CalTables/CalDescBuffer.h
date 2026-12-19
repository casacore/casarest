//# CalDescBuffer.h: Calibration table cal_desc buffer
//# Copyright (C) 1996,1997,1998,2001,2002,2003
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

#ifndef CALIBRATION_CALDESCBUFFER_H
#define CALIBRATION_CALDESCBUFFER_H

#include <casacore/casa/Arrays/Matrix.h>
#include <string>
#include <calibration/CalTables/CalIterBase.h>
#include <calibration/CalTables/CalTable.h>
#include <calibration/CalTables/CalDescColumns.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

// <summary> 
// CalDescBuffer: Calibration table cal_desc buffer
// </summary>

// <use visibility=export>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
//   <li> <linkto class="CalTable">CalTable</linkto> module
//   <li> <linkto class="CalIterBase">CalIterBase</linkto> module
// </prerequisite>
//
// <etymology>
// From "calibration description table" and "buffer"
// </etymology>
//
// <synopsis>
// The CalDescBuffer class holds a buffer, optionally connected to a 
// calibration table cal_desc iterator (of base type CalIterBase). 
// </synopsis>
//
// <example>
// <srcblock>
// </srcblock>
// </example>
//
// <motivation>
// Encapsulate calibration table cal_desc data buffers.
// </motivation>
//
// <todo asof="01/08/01">
// (i) Deal with non-standard columns.
// </todo>

class CalDescBuffer 
{
 public:
  // Default constructor. No connection to an underlying
  // calibration table iterator in this case.
  CalDescBuffer();

  // Construct from a calibration table iterator. The calibration
  // buffer will remain synchronized with the iterator.
  CalDescBuffer (CalIterBase& calIter);

  // Default destructor
  virtual ~CalDescBuffer();

  // Invalidate the current calibration table cal_desc buffer. 
  // This signals that a re-read is required as the iterator has advanced.
  virtual void invalidate();

  // Write the current buffer at the end of a specified calibration
  // table cal_desc subtable(NYI)
  virtual void append (CalTable& calTable) {};

  // Data field accessors
  Vector<int>& numSpw();
  Vector<int>& numChan();
  Vector<int>& numReceptors();
  Vector<int>& nJones();
  Matrix<int>& spwId();
  Array<MFrequency>& chanFreqMeas();
  Vector<int>& measFreqRef();
  Array<Quantity>& chanWidthQuant();
  Array<int>& chanRange();
  Matrix<std::string>& polznType();
  Vector<std::string>& jonesType();
  Vector<std::string>& msName();

 protected:
  // Factory method to create a columns accessor object of the appropriate type
  virtual CalDescColumns* newCalDescCol (CalTable& calTable)
    {return new CalDescColumns (calTable);};

  // Access to the columns accessor object
  virtual CalDescColumns* calDescCol() {return calDescCol_p;};

  // Is the buffer connected to an underlying iterator ?
  bool connectedToIter() {return connectedToIter_p;};

 private:
  // True if connected to underlying iterator
  bool connectedToIter_p;

  // Ptr to cal main columns accessor
  CalDescColumns* calDescCol_p;

  // Buffer fields
  Vector<int> numSpw_p;
  Vector<int> numChan_p;
  Vector<int> numReceptors_p;
  Vector<int> nJones_p;
  Matrix<int> spwId_p;
  Array<MFrequency> chanFreqMeas_p;
  Vector<int> measFreqRef_p;
  Array<Quantity> chanWidthQuant_p;
  Array<int> chanRange_p;
  Matrix<std::string> polznType_p;
  Vector<std::string> jonesType_p;
  Vector<std::string> msName_p;

  // Buffer field status flags
  bool numSpwOK_p;
  bool numChanOK_p;
  bool numReceptorsOK_p;
  bool nJonesOK_p;
  bool spwIdOK_p;
  bool chanFreqMeasOK_p;
  bool measFreqRefOK_p;
  bool chanWidthQuantOK_p;
  bool chanRangeOK_p;
  bool polznTypeOK_p;
  bool jonesTypeOK_p;
  bool msNameOK_p;
};


} //# NAMESPACE CASACORE - END

#endif
