//# CalMainRecord.h: Calibration table record access and creation
//# Copyright (C) 1996,1997,1998,2001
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
//# $Id: 

#ifndef CALIBRATION_CALMAINRECORD_H
#define CALIBRATION_CALMAINRECORD_H

#include <casacore/casa/aips.h>
#include <string>
#include <casacore/measures/Measures/MEpoch.h>
#include <casacore/casa/Containers/Record.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

// <summary> 
// CalMainRecord: Calibration table record access and creation
// </summary>

// <use visibility=export>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
//   <li> <linkto class="Record">Record</linkto> module
// </prerequisite>
//
// <etymology>
// From "calibration main table" and "record".
// </etymology>
//
// <synopsis>
// The CalMainRecord classes allow access to, and creation of, records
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
// Encapsulate access to calibration table records.
// </motivation>
//
// <todo asof="98/01/01">
// (i) Deal with non-standard columns.
// </todo>

class CalMainRecord
{
 public:
   // Default null constructor, and destructor
   CalMainRecord();
   ~CalMainRecord() {};

   // Construct from an existing record
   CalMainRecord (const Record& inpRec);

   // Return as record
   const Record& record();

   // Field accessors
   // a) define
   void defineTime (const double& time);
   void defineTime (const MEpoch& time);
   void defineTimeEP (const double& timeEP);
   void defineInterval (const double& interval);
   void defineAntenna1 (const int& antenna1);
   void defineFeed1 (const int& feed1);
   void defineFieldId (const int& fieldId);
   void defineArrayId (const int& arrayId);
   void defineObsId (const int& obsId);
   void defineScanNo (const int& scanNo);
   void defineProcessorId (const int& processorId);
   void defineStateId (const int& stateId);
   void definePhaseId (const int& phaseId);
   void definePulsarBin (const int& pulsarBin);
   void definePulsarGateId (const int& pulsarGateId);
   void defineFreqGrp (const int& freqGrp);
   void defineFreqGrpName (const std::string& freqGrpName);
   void defineFieldName (const std::string& fieldName);
   void defineFieldCode (const std::string& fieldCode);
   void defineSourceName (const std::string& sourceName);
   void defineSourceCode (const std::string& sourceCode);
   void defineCalGrp (const int& calGrp);
   void defineGain (const Array<Complex>& gain);
   void defineRefAnt (const Array<int>& refAnt);
   void defineRefFeed (const Array<int>& refFeed);
   void defineRefReceptor (const Array<int>& refReceptor);
   void defineRefFreq (const Array<double>& refFreq);
   void defineMeasFreqRef (const int& measFreqRef);
   void defineRefDir (const Array<double>& refDir);
   void defineMeasDirRef (const int& measDirRef);
   void defineCalDescId (const int& calDescId);
   void defineCalHistoryId (const int& calHistoryId);

   // b) get
   void getTime (double& time);
   void getTimeEP (double& timeEP);
   void getInterval (double& interval);
   void getAntenna1 (int& antenna1);
   void getFeed1 (int& feed1);
   void getFieldId (int& fieldId);
   void getArrayId (int& arrayId);
   void getObsId (int& obsId);
   void getScanNo (int& scanNo);
   void getProcessorId (int& processorId);
   void getStateId (int& stateId);
   void getPhaseId (int& phaseId);
   void getPulsarBin (int& pulsarBin);
   void getPulsarGateId (int& pulsarGateId);
   void getFreqGrp (int& freqGrp);
   void getFreqGrpName (std::string& freqGrpName);
   void getFieldName (std::string& fieldName);
   void getFieldCode (std::string& fieldCode);
   void getSourceName (std::string& sourceName);
   void getSourceCode (std::string& sourceCode);
   void getCalGrp (int& calGrp);
   void getGain (Array<Complex>& gain);
   void getRefAnt (Array<int>& refAnt);
   void getRefFeed (Array<int>& refFeed);
   void getRefReceptor (Array<int>& refReceptor);
   void getRefFreq (Array<double>& refFreq);
   void getMeasFreqRef (int& measFreqRef);
   void getRefDir (Array<double>& refDir);
   void getMeasDirRef (int& measDirRef);
   void getCalDescId (int& calDescId);
   void getCalHistoryId (int& calHistoryId);

 protected:
   // Add to itsRecord
   void addRec (const Record& newRec);

   // Field accessors for fit parameters.
   // Used in separate parts of the inheritance tree.
   // a) define
   void dTotalSolnOk (const bool& totalSolnOk);
   void dTotalFit (const float& totalFit);
   void dTotalFitWgt (const float& totalFitWgt);
   void dSolnOk (const Array <bool>& solnOk);
   void dFit (const Array <float>& fit);
   void dFitWgt (const Array <float>& fitWgt);
   void dFlag (const Array <bool>& flag);
   void dSnr (const Array <float>& snr);

   // b) get
   void gTotalSolnOk (bool& totalSolnOk);
   void gTotalFit (float& totalFit);
   void gTotalFitWgt (float& totalFitWgt);
   void gSolnOk (Array <bool>& solnOk);
   void gFit (Array <float>& fit);
   void gFitWgt (Array <float>& fitWgt);
   void gFlag (Array <bool>& flag);
   void gSnr (Array <float>& snr);

 private:
   Record itsRecord;

 };


} //# NAMESPACE CASACORE - END

#endif
   
  



