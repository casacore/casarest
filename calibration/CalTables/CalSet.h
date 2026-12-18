//# CalSet.h: Definition for Calibration parameter cache
//# Copyright (C) 1996,1997,1998,1999,2000,2001,2002,2003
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

#ifndef CALTABLES_CALSET_H
#define CALTABLES_CALSET_H
#include <casacore/casa/aips.h>
#include <string>
#include <casacore/casa/BasicSL/Constants.h>
#include <casacore/casa/BasicSL/Complex.h>
#include <casacore/casa/Arrays.h>
#include <casacore/casa/OS/File.h>
#include <casacore/casa/Logging/LogMessage.h>
#include <casacore/casa/Logging/LogSink.h>
#include <calibration/CalTables/CalTableDesc2.h>
#include <calibration/CalTables/CalTable2.h>
#include <calibration/CalTables/SolvableCalSetMCol.h>
#include <calibration/CalTables/VisCalEnum.h>
//#include <calibration/CalTables/BaseCalSet.h>

// #include <synthesis/MeasurementComponents/VisJones.h>
// #include <synthesis/MeasurementEquations/VisEquation.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN


template<class T>
class CalSet 
{
public:

  // Null ctor does nothing
  CalSet() {};

  // Minimal, knows only how many potential spws
  //   (solve context)
  CalSet(const int& nSpw);

  // From full shape
  CalSet(const int& nSpw,
	 const int& nPar,
	 const Vector<int>& nChan,
	 const int& nElem,
	 const Vector<int>& nTime);


  // From existing CalTable
  //   (apply context)
  //   (for now, we will verify that filled solutions match nPar,nElem,nSpw)
  CalSet(const std::string& calTableName,
	 const std::string& select,
	 const int& nSpw,
	 const int& nPar,
	 const int& nElem);

  // Copy
  CalSet(const CalSet& other);

  // Assignment
  //  virtual CalSet& operator=(const CalSet& other);

  // Destructor
  virtual ~CalSet();

  // Resize caches
  void resize(const int& nPar,
	      const Vector<int>& nChan,
	      const int& nElem,
	      const Vector<int>& nTime);

  // Access to shape info:
  int& nSpw() { return nSpw_; };
  int& nPar() { return nPar_; };
  Vector<int>& nChan()  { return nChan_; };
  int& nChan(const int& spw)  { return nChan_(spw); };
  int& nElem()  { return nElem_; };
  Vector<int>& nTime()  { return nTime_; };
  int& nTime(const int& spw) { return nTime_(spw); };

  //  IPosition& shape(const Int& spw) { return IPosition(4,nPar(),nChan(spw),nElem(),nTime(spw)); };
  IPosition shape(const int& spw) { return IPosition(4,nPar_,nChan_(spw),nElem_,nTime_(spw)); };

  // Set up spwOK according to solution availability
  inline void setSpwOK() { spwOK_ = (nTime()!=0); };

  // Report if solutions available for specified spw
  Vector<bool> spwOK() { return spwOK_; };

  // Freq list per spw
  Vector<double>& frequencies(const int& spw) { return *freq_[spw]; };

  // Temporary method to support current conventions in SVJ
  void setStartChan(const Vector<int>& startChan) {startChan_ = startChan;};
  Vector<int>& startChan() {return startChan_;};

  // Access to whole solution caches 
  Vector<double>& startTime(const int& spw)    { return *MJDStart_[spw]; };
  Vector<double>& stopTime(const int& spw)     { return *MJDStop_[spw]; };
  Vector<double>& time(const int& spw)         { return *MJDTimeStamp_[spw]; };
  Vector<int>&    fieldId(const int& spw)      { return *fieldId_[spw]; };
  Vector<std::string>& fieldName(const int& spw)    { return *fieldName_[spw]; };
  Vector<std::string>& sourceName(const int& spw)   { return *sourceName_[spw]; };
  Array<T>&       par(const int& spw)          { return *par_[spw]; };
  Array<bool>&    parOK(const int& spw)        { return *parOK_[spw]; };
  Array<float>&   parErr(const int& spw)       { return *parErr_[spw]; };
  Array<float>&   parSNR(const int& spw)       { return *parSNR_[spw]; };

  // Statistics
  //  Matrix<Bool>&   iSolutionOK(const Int& spw)  { return *iSolutionOK_[spw]; };
  Matrix<float>&  iFit(const int& spw)         { return *iFit_[spw]; };
  Matrix<float>&  iFitwt(const int& spw)       { return *iFitwt_[spw]; };
  Vector<bool>&   solutionOK(const int& spw)   { return *solutionOK_[spw]; };
  Vector<float>&  fit(const int& spw)          { return *fit_[spw]; };
  Vector<float>&  fitwt(const int& spw)        { return *fitwt_[spw]; };

  // Store/Retrieve solutions to/from a table.
  //  (will evolve to use table iteration)
  virtual void initCalTableDesc(const std::string& type, const int& parType);
  virtual void attach();
  virtual void store(const std::string& file, const std::string& type, const bool& append,
		     const std::string& msname="");
//   virtual void store(const String& file, const String& type, 
// 		     const String& msname, const Bool& append);
  virtual void load(const std::string& file, const std::string& select);

protected:


private:

  // new/delete of cache
  void inflate();
  void deflate();


  // Table name
  std::string calTableName_;

  // Number of Spectral windows
  int nSpw_;

  // Number of parameters describing this calibration component
  int nPar_;

  // Number of channels
  Vector<int> nChan_;          // (nSpw_) number of _soln_ channels per spw

  // Number of elements (ants or baselines)
  int nElem_;

  // Number of time slots
  Vector<int> nTime_;         // (nSpw_) number of slots per spw

  // Spw OK?
  Vector<bool> spwOK_;

  // Channel frequencies, etc.
  Vector<int> startChan_;            // (nSpw_) start data channel per spw
  Block<Vector<double>*> freq_;   // [nSpw_](nChan_)

  // Per spw, per slot Meta information
  Block<Vector<double>*> MJDStart_;       // (nSpw_)(numberSlots_)
  Block<Vector<double>*> MJDStop_;        // (nSpw_)(numberSlots_)
  Block<Vector<double>*> MJDTimeStamp_;   // (nSpw_)(numberSlots_)
  Block<Vector<int>*>    fieldId_;        // (nSpw_)(numberSlots_)
  Block<Vector<std::string>*> fieldName_;      // (nSpw_)(numberSlots_)
  Block<Vector<std::string>*> sourceName_;     // (nSpw_)(numberSlots_)

  // Per spw, per channel, per element, per slot solution generic PARAMETER storage  
  Block<Array<T>*>      par_;    // (nSpw_)(nPar_,nSolnChan_,nElem_,numberSlots_)
  Block<Array<bool>*>   parOK_;  // (nSpw_)(nPar_,nSolnChan_,nElem_,numberSlots_)
  Block<Array<float>*>  parErr_; // (nSpw_)(nPar_,nSolnChan_,nElem_,numberSlots_)
  Block<Array<float>*>  parSNR_; // (nSpw_)(nPar_,nSolnChan_,nElem_,numberSlots_)

  // Statistics
  //  PtrBlock<Matrix<Bool>*> iSolutionOK_;  // [nSpw_](nElem_,nSlots_)
  Block<Matrix<float>*> iFit_;        // [nSpw_](nElem_,nSlots_)
  Block<Matrix<float>*> iFitwt_;      // [nSpw_](nElem_,nSlots_)

  Block<Vector<bool>*> solutionOK_;   // [nSpw_](numberSlots_)
  Block<Vector<float>*> fit_;         // [nSpw_](numberSlots_)
  Block<Vector<float>*> fitwt_;       // [nSpw_](numberSlots_)

  LogSink logSink_p;
  LogSink& logSink() {return logSink_p;};

  CalTableDesc2 *calTabDesc_;
  CalTable2 *calTab_;
  SolvableCalSetMCol<T> *svjmcol_;

};

// Globals

// Smooth the solutions in a CalSet
  void smooth(CalSet<Complex>& cs,
	      const std::string& smtype,
	      const double& smtime,
	      Vector<int> selfields);

} //# NAMESPACE CASACORE - END

#ifndef AIPS_NO_TEMPLATE_SRC
#include <calibration/CalTables/CalSet.tcc>
#endif

#endif
