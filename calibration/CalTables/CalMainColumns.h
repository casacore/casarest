//# CalMainColumns.h: Calibration table cal_main column access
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

#ifndef CALIBRATION_CALMAINCOLUMNS_H
#define CALIBRATION_CALMAINCOLUMNS_H

#include <casacore/casa/aips.h>
#include <string>
#include <casacore/measures/Measures/MEpoch.h>
#include <casacore/measures/Measures/MFrequency.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/tables/Tables/TableColumn.h>
#include <casacore/tables/Tables/ScalarColumn.h>
#include <casacore/tables/Tables/ArrayColumn.h>
#include <casacore/measures/TableMeasures/TableMeasColumn.h>
#include <casacore/measures/TableMeasures/ScalarMeasColumn.h>
#include <casacore/measures/TableMeasures/ArrayMeasColumn.h>
#include <casacore/measures/TableMeasures/ScalarQuantColumn.h>
#include <calibration/CalTables/CalTable.h>
#include <msvis/MSVis/MSCalEnums.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

// <summary> 
// ROCalMainColumns: Read-only cal_main calibration table column access
// </summary>

// <use visibility=export>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
//   <li> <linkto class="CalTable">CalTable</linkto> module
// </prerequisite>
//
// <etymology>
// From "read-only", "calibration main table" and "columns".
// </etymology>
//
// <synopsis>
// The ROCalMainColumns class allows read-only access to columns
// in the main calibration table. Specializations for baseline-based,
// time-variable and solvable VisJones calibration table record types
// are provided through inheritance.
// </etymology>
//
// <example>
// <srcblock>
// </srcblock>
// </example>
//
// <motivation>
// Encapsulate access to calibration table columns.
// </motivation>
//
// <todo asof="01/07/01">
// (i) Deal with non-standard columns.
// </todo>

class ROCalMainColumns 
{
 public:
  // Construct from a calibration table
  ROCalMainColumns (const CalTable& calTable);

  // Default destructor
  virtual ~ROCalMainColumns() {};

  // Read-only column accessors
  const ScalarColumn<double>& time() const {return time_p;};
  const ScalarMeasColumn<MEpoch>& timeMeas() const {return timeMeas_p;};
  const ScalarColumn<double>& timeEP() const {return timeEP_p;};
  const ScalarQuantColumn<double>& timeEPQuant() const
    {return timeEPQuant_p;};
  const ScalarColumn<double>& interval() const {return interval_p;};
  const ScalarQuantColumn<double>& intervalQuant() const
    {return intervalQuant_p;};
  const ScalarColumn<int>& antenna1() const {return antenna1_p;};
  const ScalarColumn<int>& feed1() const {return feed1_p;};
  const ScalarColumn<int>& fieldId() const {return fieldId_p;};
  const ScalarColumn<int>& arrayId() const {return arrayId_p;};
  const ScalarColumn<int>& obsId() const {return obsId_p;};
  const ScalarColumn<int>& scanNo() const {return scanNo_p;};
  const ScalarColumn<int>& processorId() const {return processorId_p;};
  const ScalarColumn<int>& stateId() const {return stateId_p;};
  const ScalarColumn<int>& phaseId() const {return phaseId_p;};
  const ScalarColumn<int>& pulsarBin() const {return pulsarBin_p;};
  const ScalarColumn<int>& pulsarGateId() const {return pulsarGateId_p;};
  const ScalarColumn<int>& freqGrp() const {return freqGrp_p;};
  const ScalarColumn<std::string>& freqGrpName() const {return freqGrpName_p;};
  const ScalarColumn<std::string>& fieldName() const {return fieldName_p;};
  const ScalarColumn<std::string>& fieldCode() const {return fieldCode_p;};
  const ScalarColumn<std::string>& sourceName() const {return sourceName_p;};
  const ScalarColumn<std::string>& sourceCode() const {return sourceCode_p;};
  const ScalarColumn<int>& calGrp() const {return calGrp_p;};
  const ArrayColumn<Complex>& gain() const {return gain_p;};
  const ArrayColumn<int>& refAnt() const {return refAnt_p;};
  const ArrayColumn<int>& refFeed() const {return refFeed_p;};
  const ArrayColumn<int>& refReceptor() const {return refReceptor_p;};
  const ArrayColumn<double>& refFreq() const {return refFreq_p;};
  const ArrayMeasColumn<MFrequency>& refFreqMeas() const 
    {return refFreqMeas_p;};
  const ScalarColumn<int>& measFreqRef() const {return measFreqRef_p;};
  const ArrayColumn<double>& refDir() const {return refDir_p;};
  const ArrayMeasColumn<MDirection>& refDirMeas() const 
    {return refDirMeas_p;};
  const ScalarColumn<int>& measDirRef() const {return measDirRef_p;};
  const ScalarColumn<int>& calDescId() const {return calDescId_p;};
  const ScalarColumn<int>& calHistoryId() const {return calHistoryId_p;};

 protected:
  // Prohibit public use of the null constructor, which
  // does not produce a usable object.
  ROCalMainColumns() {};

  // Return a CalTable as a Table reference. Utilizes friendship
  // relationship with class CalTable.
  const Table& asTable(const CalTable& calTable) 
    {return calTable.calMainAsTable();}

  // Attach a table column accessor
  void attach (const CalTable& calTable, TableColumn& tabCol, 
	       MSCalEnums::colDef colEnum, const bool& optional = false);
  void attach (const CalTable& calTable, 
	       ArrayMeasColumn<MEpoch>& tabCol, 
	       MSCalEnums::colDef colEnum, const bool& optional = false);
  void attach (const CalTable& calTable, 
	       ArrayMeasColumn<MFrequency>& tabCol, 
	       MSCalEnums::colDef colEnum, const bool& optional = false);
  void attach (const CalTable& calTable, 
	       ArrayMeasColumn<MDirection>& tabCol, 
	       MSCalEnums::colDef colEnum, const bool& optional = false);
  void attach (const CalTable& calTable, ScalarMeasColumn<MEpoch>& tabCol, 
	       MSCalEnums::colDef colEnum, const bool& optional = false);
  void attach (const CalTable& calTable, ScalarQuantColumn<double>& tabCol,
	       MSCalEnums::colDef colEnum, const bool& optional = false);

 private:
  // Prohibit copy constructor and assignment operator 
  ROCalMainColumns (const ROCalMainColumns&);
  ROCalMainColumns& operator= (const ROCalMainColumns&);

  // Private column accessors
  ScalarColumn<double> time_p;
  ScalarMeasColumn<MEpoch> timeMeas_p;
  ScalarColumn<double> timeEP_p;
  ScalarQuantColumn<double> timeEPQuant_p;
  ScalarColumn<double> interval_p;
  ScalarQuantColumn<double> intervalQuant_p;
  ScalarColumn<int> antenna1_p;
  ScalarColumn<int> feed1_p;
  ScalarColumn<int> fieldId_p;
  ScalarColumn<int> arrayId_p;
  ScalarColumn<int> obsId_p;
  ScalarColumn<int> scanNo_p;
  ScalarColumn<int> processorId_p;
  ScalarColumn<int> stateId_p;
  ScalarColumn<int> phaseId_p;
  ScalarColumn<int> pulsarBin_p;
  ScalarColumn<int> pulsarGateId_p;
  ScalarColumn<int> freqGrp_p;
  ScalarColumn<std::string> freqGrpName_p;
  ScalarColumn<std::string> fieldName_p;
  ScalarColumn<std::string> fieldCode_p;
  ScalarColumn<std::string> sourceName_p;
  ScalarColumn<std::string> sourceCode_p;
  ScalarColumn<int> calGrp_p;
  ArrayColumn<Complex> gain_p;
  ArrayColumn<int> refAnt_p;
  ArrayColumn<int> refFeed_p;
  ArrayColumn<int> refReceptor_p;
  ArrayColumn<double> refFreq_p;
  ArrayMeasColumn<MFrequency> refFreqMeas_p;
  ScalarColumn<int> measFreqRef_p;
  ArrayColumn<double> refDir_p;
  ArrayMeasColumn<MDirection> refDirMeas_p;
  ScalarColumn<int> measDirRef_p;
  ScalarColumn<int> calDescId_p;
  ScalarColumn<int> calHistoryId_p;
};

// <summary> 
// CalMainColumns: Read-write cal_main calibration table column access
// </summary>

// <use visibility=export>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
//   <li> <linkto class="CalTable">CalTable</linkto> module
// </prerequisite>
//
// <etymology>
// From "calibration main table" and "columns".
// </etymology>
//
// <synopsis>
// The CalMainColumns class allows read-write access to columns
// in the main calibration table. Specializations for baseline-based,
// time-variable and solvable VisJones calibration table record types
// are provided through inheritance.
// </etymology>
//
// <example>
// <srcblock>
// </srcblock>
// </example>
//
// <motivation>
// Encapsulate access to calibration table columns.
// </motivation>
//
// <todo asof="01/07/01">
// (i) Deal with non-standard columns.
// </todo>

class CalMainColumns 
{
 public:
  // Construct from a calibration table
  CalMainColumns (CalTable& calTable);

  // Default destructor
  virtual ~CalMainColumns() {};

  // Read-write column accessors
  ScalarColumn<double>& time() {return time_p;};
  ScalarMeasColumn<MEpoch>& timeMeas() {return timeMeas_p;};
  ScalarColumn<double>& timeEP() {return timeEP_p;};
  ScalarQuantColumn<double>& timeEPQuant() {return timeEPQuant_p;};
  ScalarColumn<double>& interval() {return interval_p;};
  ScalarQuantColumn<double>& intervalQuant() {return intervalQuant_p;};
  ScalarColumn<int>& antenna1() {return antenna1_p;};
  ScalarColumn<int>& feed1() {return feed1_p;};
  ScalarColumn<int>& fieldId() {return fieldId_p;};
  ScalarColumn<int>& arrayId() {return arrayId_p;};
  ScalarColumn<int>& obsId() {return obsId_p;};
  ScalarColumn<int>& scanNo() {return scanNo_p;};
  ScalarColumn<int>& processorId() {return processorId_p;};
  ScalarColumn<int>& stateId() {return stateId_p;};
  ScalarColumn<int>& phaseId() {return phaseId_p;};
  ScalarColumn<int>& pulsarBin() {return pulsarBin_p;};
  ScalarColumn<int>& pulsarGateId() {return pulsarGateId_p;};
  ScalarColumn<int>& freqGrp() {return freqGrp_p;};
  ScalarColumn<std::string>& freqGrpName() {return freqGrpName_p;};
  ScalarColumn<std::string>& fieldName() {return fieldName_p;};
  ScalarColumn<std::string>& fieldCode() {return fieldCode_p;};
  ScalarColumn<std::string>& sourceName() {return sourceName_p;};
  ScalarColumn<std::string>& sourceCode() {return sourceCode_p;};
  ScalarColumn<int>& calGrp() {return calGrp_p;};
  ArrayColumn<Complex>& gain() {return gain_p;};
  ArrayColumn<int>& refAnt() {return refAnt_p;};
  ArrayColumn<int>& refFeed() {return refFeed_p;};
  ArrayColumn<int>& refReceptor() {return refReceptor_p;};
  ArrayColumn<double>& refFreq() {return refFreq_p;};
  ArrayMeasColumn<MFrequency>& refFreqMeas() {return refFreqMeas_p;};
  ScalarColumn<int>& measFreqRef() {return measFreqRef_p;};
  ArrayColumn<double>& refDir() {return refDir_p;};
  ArrayMeasColumn<MDirection>& refDirMeas() {return refDirMeas_p;};
  ScalarColumn<int>& measDirRef() {return measDirRef_p;};
  ScalarColumn<int>& calDescId() {return calDescId_p;};
  ScalarColumn<int>& calHistoryId() {return calHistoryId_p;};
  
 protected:
  // Prohibit public use of the null constructor, which
  // does not produce a usable object.
  CalMainColumns() {};

  // Return a CalTable as a Table reference. Utilizes friendship
  // relationship with class CalTable.
  Table& asTable(CalTable& calTable) {return calTable.calMainAsTable();}

  // Attach a table column accessor
  void attach (CalTable& calTable, TableColumn& tabCol, 
	       MSCalEnums::colDef colEnum, const bool& optional = false);
  void attach (CalTable& calTable, ArrayMeasColumn<MEpoch>& tabCol, 
	       MSCalEnums::colDef colEnum, const bool& optional = false);
  void attach (CalTable& calTable, ArrayMeasColumn<MFrequency>& tabCol, 
	       MSCalEnums::colDef colEnum, const bool& optional = false);
  void attach (CalTable& calTable, ArrayMeasColumn<MDirection>& tabCol, 
	       MSCalEnums::colDef colEnum, const bool& optional = false);
  void attach (CalTable& calTable, ScalarMeasColumn<MEpoch>& tabCol, 
	       MSCalEnums::colDef colEnum, const bool& optional = false);
  void attach (CalTable& calTable, ScalarQuantColumn<double>& tabCol,
	       MSCalEnums::colDef colEnum, const bool& optional = false);

 private:
  // Prohibit copy constructor and assignment operator 
  CalMainColumns (const CalMainColumns&);
  CalMainColumns& operator= (const CalMainColumns&);

  // Private column accessors
  ScalarColumn<double> time_p;
  ScalarMeasColumn<MEpoch> timeMeas_p;
  ScalarColumn<double> timeEP_p;
  ScalarQuantColumn<double> timeEPQuant_p;
  ScalarColumn<double> interval_p;
  ScalarQuantColumn<double> intervalQuant_p;
  ScalarColumn<int> antenna1_p;
  ScalarColumn<int> feed1_p;
  ScalarColumn<int> fieldId_p;
  ScalarColumn<int> arrayId_p;
  ScalarColumn<int> obsId_p;
  ScalarColumn<int> scanNo_p;
  ScalarColumn<int> processorId_p;
  ScalarColumn<int> stateId_p;
  ScalarColumn<int> phaseId_p;
  ScalarColumn<int> pulsarBin_p;
  ScalarColumn<int> pulsarGateId_p;
  ScalarColumn<int> freqGrp_p;
  ScalarColumn<std::string> freqGrpName_p;
  ScalarColumn<std::string> fieldName_p;
  ScalarColumn<std::string> fieldCode_p;
  ScalarColumn<std::string> sourceName_p;
  ScalarColumn<std::string> sourceCode_p;
  ScalarColumn<int> calGrp_p;
  ArrayColumn<Complex> gain_p;
  ArrayColumn<int> refAnt_p;
  ArrayColumn<int> refFeed_p;
  ArrayColumn<int> refReceptor_p;
  ArrayColumn<double> refFreq_p;
  ArrayMeasColumn<MFrequency> refFreqMeas_p;
  ScalarColumn<int> measFreqRef_p;
  ArrayColumn<double> refDir_p;
  ArrayMeasColumn<MDirection> refDirMeas_p;
  ScalarColumn<int> measDirRef_p;
  ScalarColumn<int> calDescId_p;
  ScalarColumn<int> calHistoryId_p;
};


} //# NAMESPACE CASACORE - END

#endif
   
  



