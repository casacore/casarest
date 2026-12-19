//# CalMainBuffer.h: Calibration main table buffer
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

#ifndef CALIBRATION_CALMAINBUFFER_H
#define CALIBRATION_CALMAINBUFFER_H

#include <calibration/CalTables/CalDescBuffer.h>
#include <string>
#include <calibration/CalTables/CalHistoryBuffer.h>
#include <calibration/CalTables/CalTable.h>
#include <calibration/CalTables/CalMainColumns.h>
#include <msvis/MSVis/MSCalEnums.h>
#include <msvis/MSVis/VisBuffer.h>
#include <calibration/CalTables/CalIterBase.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

// <summary> 
// CalMainBuffer: Calibration main table buffer
// </summary>

// <use visibility=export>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
//   <li> <linkto class="CalTable">CalTable</linkto> module
//   <li> <linkto class="CalIterBase">CalIterBase</linkto> module
// </prerequisite>
//
// <etymology>
// From "calibration main table" and "buffer"
// </etymology>
//
// <synopsis>
// The CalMainBuffer class holds a buffer, optionally connected to a 
// calibration main table iterator (of base type CalIterBase). 
// Specializations for baseline-based, time-variable and solvable 
// VisJones calibration table formats are provided through 
// inheritance.
// </synopsis>
//
// <example>
// <srcblock>
// </srcblock>
// </example>
//
// <motivation>
// Encapsulate calibration main table data buffers.
// </motivation>
//
// <todo asof="01/08/01">
// (i) Deal with non-standard columns.
// </todo>

class CalMainBuffer 
{
 public:
  // Default constructor. No connection to an underlying
  // calibration table iterator in this case.
  CalMainBuffer();

  // Construct from a set of calibration buffer indices and
  // their specified values. Non-index columns will be set 
  // to default values. There is no connection to an underlying 
  // calibration table iterator in this case.
  CalMainBuffer (const Vector<int>& calIndices,
		 const Block<Vector<int> >& indexValues);

  // Construct from a calibration table iterator. The calibration
  // buffer will remain synchronized with the iterator.
  CalMainBuffer (CalIterBase& calIter);

  // Default destructor
  virtual ~CalMainBuffer();

  // Synchronize the buffer (if attached to an iterator)
  virtual void synchronize();

  // Force an explicit read to cache for all columns 
  // (if attached to an iterator)
  virtual void fillCache();

  // Write the current buffer at the end of a specified cal table;
  // returns the number of rows appended.
  virtual int append (CalTable& calTable);

  // Maximum number of rows in the calibration buffer
  virtual int nRow();

  // Accessors for the contained cal_desc and cal_history buffers
  virtual CalDescBuffer& calDescBuffer() {return *calDescBuf_p;};
  virtual CalHistoryBuffer& calHistoryBuffer() {return *calHistBuf_p;};

  // Data field accessors
  virtual Vector<MEpoch>& timeMeas();
  virtual Vector<Quantity>& timeEPQuant();
  virtual Vector<Quantity>& intervalQuant();
  virtual Vector<int>& antenna1();
  virtual Vector<int>& feed1();
  virtual Vector<int>& fieldId();
  virtual Vector<int>& arrayId();
  virtual Vector<int>& obsId();
  virtual Vector<int>& scanNo();
  virtual Vector<int>& processorId();
  virtual Vector<int>& stateId();
  virtual Vector<int>& phaseId();
  virtual Vector<int>& pulsarBin();
  virtual Vector<int>& pulsarGateId();
  virtual Vector<int>& freqGrp();
  virtual Vector<std::string>& freqGrpName();
  virtual Vector<std::string>& fieldName();
  virtual Vector<std::string>& fieldCode();
  virtual Vector<std::string>& sourceName();
  virtual Vector<std::string>& sourceCode();
  virtual Vector<int>& calGrp();
  virtual Array<Complex>& gain();
  virtual Array<int>& refAnt();
  virtual Array<int>& refFeed();
  virtual Array<int>& refReceptor();
  virtual Array<MFrequency>& refFreqMeas();
  virtual Vector<int>& measFreqRef();
  virtual Array<MDirection>& refDirMeas();
  virtual Vector<int>& measDirRef();
  virtual Vector<int>& calDescId();
  virtual Vector<int>& calHistoryId();

  // Generic access to integer columns by MSCalEnums enumeration. Throws
  // an exception if the column is not recognized or is not an integer column.
  virtual Vector<int>& asVecInt (const MSCalEnums::colDef& calEnum);

  // Generic access to string columns by MSCalEnums enumeration. Throws
  // an exception if the column is not recognized or is not a string column.
  virtual Vector<std::string>& asVecString (const MSCalEnums::colDef& calEnum);

  // Find the matching rows for a given antenna1 id.
  virtual Vector<int> matchAntenna1 (const int& antennaId);

  // Find the matching rows for a given antenna1 id. and field id. pair
  virtual Vector<int> matchAntenna1AndFieldId (const int& antennaId,
					       const int& fldId);

  // Find the matching rows for a given antenna1 id. and freq. group name
  virtual Vector<int> matchAntenna1AndFreqGrp (const int& antennaId,
					       const std::string& frqGrpName);

 protected:
  // Factory method to create a columns accessor object of the appropriate type
  virtual CalMainColumns* newCalMainCol (CalTable& calTable)
    {return new CalMainColumns (calTable);};

  // Access to the columns accessor object
  virtual CalMainColumns* calMainCol() {return calMainCol_p;};

  // Is the buffer connected to an underlying iterator ?
  bool connectedToIter() {return connectedToIter_p;};

  // Invalidate the current cache. 
  virtual void invalidate();

  // <group>
  // Span an empty cal buffer by taking all permutations of the
  // values of a specified set of cal indices, specified as
  // enums from class MSCalEnums:
  //
  // Use a visibility buffer to define the index values 
  virtual void fillIndices (const Vector<int>& calIndices,
			    const VisBuffer& vb);

  // Define the index values directly
  virtual void fillIndices (const Vector<int>& calIndices,
			    const Block<Vector<int> >& indexValues);
  // </group>

  // <group>
  // Fill the cal buffer attribute columns in an empty cal buffer,
  // after the cal indices have been set using fillIndices(). The 
  // cal indices, specified as enums from class MSCalEnums, are excluded
  // as non-attribute columns.
  //
  // Use a visibility buffer to define the attribute values
  virtual void fillAttributes(const Vector<int>& calIndices,
			      const VisBuffer& vb);

  // Set default attribute values
  virtual void fillAttributes(const Vector<int>& calIndices);

  // </group>

  // Utility function to test for membership in a list of calibration enums
  bool excluded(const MSCalEnums::colDef& calEnum,
		const Vector<int>& excludeIndices);

 private:
  // True if connected to underlying iterator
  bool connectedToIter_p;

  // Ptr to calibration table iterator
  CalIterBase* calIter_p;

  // Ptr to cal main columns accessor
  CalMainColumns* calMainCol_p;

  // Contained sub-table cal_desc and cal_history buffers
  CalDescBuffer* calDescBuf_p;
  CalHistoryBuffer* calHistBuf_p;

  // Buffer fields
  Vector<MEpoch> timeMeas_p;
  Vector<Quantity> timeEPQuant_p;
  Vector<Quantity> intervalQuant_p;
  Vector<int> antenna1_p;
  Vector<int> feed1_p;
  Vector<int> fieldId_p;
  Vector<int> arrayId_p;
  Vector<int> obsId_p;
  Vector<int> scanNo_p;
  Vector<int> processorId_p;
  Vector<int> stateId_p;
  Vector<int> phaseId_p;
  Vector<int> pulsarBin_p;
  Vector<int> pulsarGateId_p;
  Vector<int> freqGrp_p;
  Vector<std::string> freqGrpName_p;
  Vector<std::string> fieldName_p;
  Vector<std::string> fieldCode_p;
  Vector<std::string> sourceName_p;
  Vector<std::string> sourceCode_p;
  Vector<int> calGrp_p;
  Array<Complex> gain_p;
  Array<int> refAnt_p;
  Array<int> refFeed_p;
  Array<int> refReceptor_p;
  Array<MFrequency> refFreqMeas_p;
  Vector<int> measFreqRef_p;
  Array<MDirection> refDirMeas_p;
  Vector<int> measDirRef_p;
  Vector<int> calDescId_p;
  Vector<int> calHistoryId_p;

  // Buffer field status flags
  bool timeMeasOK_p;
  bool timeEPQuantOK_p;
  bool intervalQuantOK_p;
  bool antenna1OK_p;
  bool feed1OK_p;
  bool fieldIdOK_p;
  bool arrayIdOK_p;
  bool obsIdOK_p;
  bool scanNoOK_p;
  bool processorIdOK_p;
  bool stateIdOK_p;
  bool phaseIdOK_p;
  bool pulsarBinOK_p;
  bool pulsarGateIdOK_p;
  bool freqGrpOK_p;
  bool freqGrpNameOK_p;
  bool fieldNameOK_p;
  bool fieldCodeOK_p;
  bool sourceNameOK_p;
  bool sourceCodeOK_p;
  bool calGrpOK_p;
  bool gainOK_p;
  bool refAntOK_p;
  bool refFeedOK_p;
  bool refReceptorOK_p;
  bool refFreqMeasOK_p;
  bool measFreqRefOK_p;
  bool refDirMeasOK_p;
  bool measDirRefOK_p;
  bool calDescIdOK_p;
  bool calHistoryIdOK_p;
};


} //# NAMESPACE CASACORE - END

#endif
   
  



