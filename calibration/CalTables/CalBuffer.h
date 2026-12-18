//# CalBuffer.h: Calibration table buffer
//# Copyright (C) 1996,1997,1998,2001,2003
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

#ifndef CALIBRATION_CALBUFFER_H
#define CALIBRATION_CALBUFFER_H

#include <calibration/CalTables/CalIterBase.h>
#include <string>
#include <calibration/CalTables/CalTable.h>
#include <calibration/CalTables/CalMainColumns.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

// <summary> 
// CalBuffer: Calibration table buffer
// </summary>

// <use visibility=export>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
//   <li> <linkto class="CalTable">CalTable</linkto> module
//   <li> <linkto class="CalIterBase">CalIterBase</linkto> module
// </prerequisite>
//
// <etymology>
// From "calibration table" and "buffer"
// </etymology>
//
// <synopsis>
// The CalBuffer class holds a buffer, optinally connected to a 
// calibration table iterator (as derived from CalIterBase). 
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
// Encapsulate calibration table data buffers.
// </motivation>
//
// <todo asof="01/08/01">
// (i) Deal with non-standard columns.
// </todo>

class CalBuffer 
{
 public:
  // Default constructor. No connection to an underlying
  // calibration table iterator in this case.
  CalBuffer();

  // Construct from a calibration table iterator. The calibration
  // buffer will remain synchronized with the iterator.
  CalBuffer (CalIterBase& calIter);

  // Default destructor
  virtual ~CalBuffer();

  // Invalidate the current calibration buffer. This signals
  // that a re-read is required as the iterator has advanced.
  virtual void invalidate();

  // Write the current buffer at the end of a specified cal table (NYI)
  virtual void append (CalTable& calTable) {};

  // Data field accessors
  Vector<double>& time();
  //  Vector<MEpoch>& timeMeas();
  Vector<double>& timeEP();
  Vector<double>& interval();
  Vector<int>& antenna1();
  Vector<int>& feed1();
  Vector<int>& fieldId();
  Vector<int>& arrayId();
  Vector<int>& obsId();
  Vector<int>& scanNo();
  Vector<int>& processorId();
  Vector<int>& stateId();
  Vector<int>& phaseId();
  Vector<int>& pulsarBin();
  Vector<int>& pulsarGateId();
  Vector<int>& freqGrp();
  Vector<std::string>& freqGrpName();
  Vector<std::string>& fieldName();
  Vector<std::string>& fieldCode();
  Vector<std::string>& sourceName();
  Vector<std::string>& sourceCode();
  Vector<int>& calGrp();
  Array<Complex>& gain();
  Array<int>& refAnt();
  Array<int>& refFeed();
  Array<int>& refReceptor();
  Array<double>& refFreq();
  Vector<int>& measFreqRef();
  Array<double>& refDir();
  Vector<int>& measDirRef();
  Vector<int>& calDescId();
  Vector<int>& calHistoryId();

 protected:

 private:
  // True if connected to underlying iterator
  bool connectedToIter_p;

  // Ptr to cal main columns accessor
  CalMainColumns* calMainCol_p;

  // Buffer fields
  Vector<double> time_p;
  Vector<MEpoch> timeMeas_p;
  Vector<double> timeEP_p;
  Vector<double> interval_p;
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
  Array<double> refFreq_p;
  Vector<int> measFreqRef_p;
  Array<double> refDir_p;
  Vector<int> measDirRef_p;
  Vector<int> calDescId_p;
  Vector<int> calHistoryId_p;

  // Buffer field status flags
  bool timeOK_p;
  bool timeMeasOK_p;
  bool timeEPOK_p;
  bool intervalOK_p;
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
  bool refFreqOK_p;
  bool measFreqRefOK_p;
  bool refDirOK_p;
  bool measDirRefOK_p;
  bool calDescIdOK_p;
  bool calHistoryIdOK_p;
};


} //# NAMESPACE CASACORE - END

#endif
   
  



