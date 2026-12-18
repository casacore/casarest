//# CalDescColumns.h: Calibration table cal_desc column access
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

#ifndef CALIBRATION_CALDESCCOLUMNS2_H
#define CALIBRATION_CALDESCCOLUMNS2_H

#include <casacore/casa/aips.h>
#include <string>
#include <casacore/measures/Measures/MFrequency.h>
#include <casacore/tables/Tables/TableColumn.h>
#include <casacore/tables/Tables/ScalarColumn.h>
#include <casacore/tables/Tables/ArrayColumn.h>
#include <casacore/measures/TableMeasures/TableMeasColumn.h>
#include <casacore/measures/TableMeasures/ScalarMeasColumn.h>
#include <casacore/measures/TableMeasures/ArrayMeasColumn.h>
#include <casacore/measures/TableMeasures/ArrayQuantColumn.h>
#include <calibration/CalTables/CalTable2.h>
#include <msvis/MSVis/MSCalEnums.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

// <summary> 
// ROCalDescColumns: Read-only cal_desc calibration table column access
// </summary>

// <use visibility=export>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
//   <li> <linkto class="CalTable">CalTable</linkto> module
// </prerequisite>
//
// <etymology>
// From "read-only", "calibration descriptor table" and "columns".
// </etymology>
//
// <synopsis>
// The ROCalDescColumns class allows read-only access to columns
// in the cal_desc calibration sub-table. 
// </etymology>
//
// <example>
// <srcblock>
// </srcblock>
// </example>
//
// <motivation>
// Encapsulate read-only access to cal_desc calibration sub-table columns.
// </motivation>
//
// <todo asof="11/01/01">
// (i) Deal with non-standard columns.
// </todo>

class ROCalDescColumns2 
{
 public:
  // Construct from a cal_desc calibration sub-table
  ROCalDescColumns2 (const CalTable2& calTable);

  // Default destructor
  virtual ~ROCalDescColumns2() {};

  // Read-only column accessors
  const ScalarColumn<int>& numSpw() const {return numSpw_p;};
  const ArrayColumn<int>& numChan() const {return numChan_p;};
  const ScalarColumn<int>& numReceptors() const {return numReceptors_p;};
  const ScalarColumn<int>& nJones() const {return nJones_p;};
  const ArrayColumn<int>& spwId() const {return spwId_p;};
  const ArrayColumn<double>& chanFreq() const {return chanFreq_p;};
  const ArrayMeasColumn<MFrequency>& chanFreqMeas() const 
    {return chanFreqMeas_p;};
  const ScalarColumn<int>& measFreqRef() const {return measFreqRef_p;};
  const ArrayColumn<double>& chanWidth() const {return chanWidth_p;}
  const ArrayQuantColumn<double>& chanWidthQuant() const {
    return chanWidthQuant_p;}
  const ArrayColumn<int>& chanRange() const {return chanRange_p;}
  const ArrayColumn<std::string>& polznType() const {return polznType_p;}
  const ScalarColumn<std::string>& jonesType() const {return jonesType_p;};
  const ScalarColumn<std::string>& msName() const {return msName_p;};

 protected:
  // Prohibit public use of the null constructor, which
  // does not produce a usable object.
  ROCalDescColumns2() {};

  // Return a CalTable cal_desc subtable as a Table reference. 
  // Utilizes friendship relationship with class CalTable.
  const Table& calDescAsTable(const CalTable2& calTable) 
    {return calTable.calDescAsTable();}

  // Attach a table column accessor
  void attach (const CalTable2& calTable, TableColumn& tabCol, 
	       MSCalEnums::colDef colEnum, const bool& optional = false);
  void attach (const CalTable2& calTable, TableMeasColumn& tabCol, 
	       MSCalEnums::colDef colEnum, const bool& optional = false);
  void attach (const CalTable2& calTable, ArrayQuantColumn<double>& tabCol,
	       MSCalEnums::colDef colEnum, const bool& optional = false);

 private:
  // Prohibit copy constructor and assignment operator 
  ROCalDescColumns2 (const ROCalDescColumns2&);
  ROCalDescColumns2& operator= (const ROCalDescColumns2&);

  // Private column accessors
  ScalarColumn<int> numSpw_p;
  ArrayColumn<int> numChan_p;
  ScalarColumn<int> numReceptors_p;
  ScalarColumn<int> nJones_p;
  ArrayColumn<int> spwId_p;
  ArrayColumn<double> chanFreq_p;
  ArrayMeasColumn<MFrequency> chanFreqMeas_p;
  ScalarColumn<int> measFreqRef_p;
  ArrayColumn<double> chanWidth_p;
  ArrayQuantColumn<double> chanWidthQuant_p;
  ArrayColumn<int> chanRange_p;
  ArrayColumn<std::string> polznType_p;
  ScalarColumn<std::string> jonesType_p;
  ScalarColumn<std::string> msName_p;
};

// <summary> 
// CalDescColumns2: Read-write cal_desc calibration table column access
// </summary>

// <use visibility=export>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
//   <li> <linkto class="CalTable">CalTable</linkto> module
// </prerequisite>
//
// <etymology>
// From "calibration descriptor table" and "columns".
// </etymology>
//
// <synopsis>
// The CalDescColumns2 class allows read-write access to columns
// in the cal_desc calibration sub-table. 
// </etymology>
//
// <example>
// <srcblock>
// </srcblock>
// </example>
//
// <motivation>
// Encapsulate access to cal_desc calibration sub-table columns.
// </motivation>
//
// <todo asof="01/07/01">
// (i) Deal with non-standard columns.
// </todo>

class CalDescColumns2 
{
 public:
  // Construct from a calibration table
  CalDescColumns2 (CalTable2& calTable);

  // Default destructor
  virtual ~CalDescColumns2() {};

  // Read-write column accessors
  ScalarColumn<int>& numSpw() {return numSpw_p;};
  ArrayColumn<int>& numChan() {return numChan_p;};
  ScalarColumn<int>& numReceptors() {return numReceptors_p;};
  ScalarColumn<int>& nJones() {return nJones_p;};
  ArrayColumn<int>& spwId() {return spwId_p;};
  ArrayColumn<double>& chanFreq() {return chanFreq_p;};
  ArrayMeasColumn<MFrequency>& chanFreqMeas() {return chanFreqMeas_p;};
  ScalarColumn<int>& measFreqRef() {return measFreqRef_p;};
  ArrayColumn<double>& chanWidth() {return chanWidth_p;}
  ArrayQuantColumn<double>& chanWidthQuant() {return chanWidthQuant_p;}
  ArrayColumn<int>& chanRange() {return chanRange_p;}
  ArrayColumn<std::string>& polznType() {return polznType_p;}
  ScalarColumn<std::string>& jonesType() {return jonesType_p;};
  ScalarColumn<std::string>& msName() {return msName_p;};

 protected:
  // Prohibit public use of the null constructor, which
  // does not produce a usable object.
  CalDescColumns2() {};

  // Return a CalTable cal_desc subtable as a Table reference. 
  // Utilizes friendship relationship with class CalTable.
  Table& calDescAsTable(CalTable2& calTable) {return calTable.calDescAsTable();}

  // Attach a table column accessor
  void attach (CalTable2& calTable, TableColumn& tabCol, 
	       MSCalEnums::colDef colEnum, const bool& optional = false);
  void attach (CalTable2& calTable, TableMeasColumn& tabCol, 
	       MSCalEnums::colDef colEnum, const bool& optional = false);
  void attach (CalTable2& calTable, ArrayQuantColumn<double>& tabCol,
	       MSCalEnums::colDef colEnum, const bool& optional = false);

 private:
  // Prohibit copy constructor and assignment operator 
  CalDescColumns2 (const CalDescColumns2&);
  CalDescColumns2& operator= (const CalDescColumns2&);

  // Private column accessors
  ScalarColumn<int> numSpw_p;
  ArrayColumn<int> numChan_p;
  ScalarColumn<int> numReceptors_p;
  ScalarColumn<int> nJones_p;
  ArrayColumn<int> spwId_p;
  ArrayColumn<double> chanFreq_p;
  ArrayMeasColumn<MFrequency> chanFreqMeas_p;
  ScalarColumn<int> measFreqRef_p;
  ArrayColumn<double> chanWidth_p;
  ArrayQuantColumn<double> chanWidthQuant_p;
  ArrayColumn<int> chanRange_p;
  ArrayColumn<std::string> polznType_p;
  ScalarColumn<std::string> jonesType_p;
  ScalarColumn<std::string> msName_p;
};


} //# NAMESPACE CASACORE - END

#endif
   
  



