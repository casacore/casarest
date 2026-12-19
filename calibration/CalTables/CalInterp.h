//# CalInterp.h: Definition for Calibration parameter Interpolation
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

#ifndef CALTABLES_CALINTERP_H
#define CALTABLES_CALINTERP_H
#include <casacore/casa/aips.h>
#include <string>
#include <casacore/casa/BasicSL/Constants.h>
#include <calibration/CalTables/CalSet.h>
#include <casacore/casa/OS/File.h>
#include <casacore/casa/Logging/LogMessage.h>
#include <casacore/casa/Logging/LogSink.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN


class CalInterp
{
public:

  // Null ctor does nothing
  CalInterp() {};

  // From CalSet 
  CalInterp(CalSet<Complex>& cs,
	    const std::string& timetype,
	    const std::string& freqtype);

  // Destructor
  virtual ~CalInterp();


  // Set non-trivial spw mapping
  void setSpwMap(const Vector<int>& spwmap) {spwMap_ = spwmap; setSpwOK();};

  // Interpolate, given timestamp, spw, freq list; returns T if new result
  bool interpolate(const double& time,
		   const int& spw,
		   const Vector<double>& freq=Vector<double>());

  // Do time-dep interpolation (called by interpolate)
  bool interpTime(const double& time);

  // Do freq-dep interpolation (called by interpolate)
  void interpFreq(const Vector<double>& freq);

  // Timestamp of current Slot
  double slotTime() { return csTimes()(currSlot()); };

  // Access to result (by reference)
  inline Cube<Complex>& result() { return r; };
  inline Cube<bool>& resultOK() { return ok; };

  // Spwmap-sensitive spwOK()
  inline Vector<bool> spwOK() { return spwOK_; };

  // Set spwOK_ according to spwmap  RI made public 200910
  void setSpwOK();

protected:

  // Find the reference timeslot for requested time
  bool findSlot(const double& time);

  void updTimeCoeff();

  void interpTimeCalc(const double& time);

  void initFreqInterp(const Vector<double> freq);

  void calcAPC();

  void updFreqCoeff();

  void interpFreqCalc();

  void finalize();

  void inflTimeC();
  void inflFreqC();
  void deflTimeC();
  void deflFreqC();
  void deflFreqA();

  // Access to private shape data (reflecting CalSet)
  inline int& nSpw()  { return cs_->nSpw();  };
  inline int& nPar()  { return cs_->nPar();  };
  inline int& nElem() { return cs_->nElem(); };

  // Access to imutable private data
  inline std::string& timeType()  { return timeType_; };
  inline bool   nearestT() { return (timeType()=="nearest"); };
  inline bool   linearT()  { return (timeType()=="linear"); };
  inline bool   aipslinT() { return (timeType()=="aipslin"); };
  inline std::string& freqType()  { return freqType_; };
  inline bool   nearestF() { return (freqType()=="nearest"); };
  inline bool   linearF()  { return (freqType()=="linear"); };
  inline bool   aipslinF() { return (freqType()=="aipslin"); };

  inline Vector<int>& spwMap()  { return spwMap_; };
  inline int spwMap(const int& spw) { return ((spwMap_(spw)>-1) ? spwMap_(spw) : spw); };

  // Access to info relevant to currSpw
  inline int& currSpw()     { return currSpw_; };
  inline int currSpwMap()  { return spwMap(currSpw()); };
  inline int& currSlot()    { return currSlot_(currSpw()); };
  inline int& nFreq()       { return nFreq_(currSpw()); };
  inline Vector<double>& datFreq() { return (*datFreq_[currSpw()]); };
  inline bool& finit()      { return finit_(currSpw()); };
  inline double& lastTime() { return lastTime_(currSpw_); };
  inline bool& exactTime()  { return exactTime_; };

  // Access to in-focus portion of CalSet (spwmap'd)
  inline int& nTime()              { return cs_->nTime(currSpwMap()); };
  inline int& nChan()              { return cs_->nChan(currSpwMap()); }
  inline Vector<double>& csTimes() { return cs_->time(currSpwMap()); };
  inline Vector<double>& csFreq()  { return cs_->frequencies(currSpwMap()); };
  inline Array<Complex>& csPar()   { return cs_->par(currSpwMap()); };
  inline Array<bool>&    csParOK() { return cs_->parOK(currSpwMap()); };

  // Access to IPositions
  inline IPosition&  ip4d() { return (*ip4d_[currSpw_]); };
  inline IPosition&  ip3d() { return (*ip3d_[currSpw_]); };
  inline IPosition&  ip2d() { return (*ip2d_[currSpw_]); };

  // Access to in-focus interpolation abscissa data
  inline double&         t0()  {return t0_(currSpw_);};
  inline double&         tS()  {return tS_(currSpw_);};
  inline int&        lastlo()  {return lastlo_(currSpw_); };

  inline Vector<int>&    ch0() {return (*ch0_[currSpw_]); };
  inline Vector<bool>&   ef()  {return (*ef_[currSpw_]); };
  inline Vector<double>& df()  {return (*df_[currSpw_]); };
  inline Vector<double>& fdf() {return (*df_[currSpw_]); };

  // In-focus Time Interpolation coefficients 
  inline Array<float>&   tAC() {return (*tAC_[currSpw()]); };
  inline Array<float>&   tPC() {return (*tPC_[currSpw()]); };
  inline Array<Complex>& tCC() {return (*tCC_[currSpw()]); };
  inline Cube<bool>&     tOk() {return (*tOk_[currSpw()]); };

  // In-focus Freq Interpolation coefficients
  inline Array<float>&   fAC() {return (*fAC_[currSpw()]); };
  inline Array<float>&   fPC() {return (*fPC_[currSpw()]); };
  inline Array<Complex>& fCC() {return (*fCC_[currSpw()]); };
  inline Cube<bool>&     fOk() {return (*fOk_[currSpw()]); };

  inline void rPart(Array<Complex>& c,Array<float>& rp) { return part(c,0,rp); };
  inline void iPart(Array<Complex>& c,Array<float>& ip) { return part(c,1,ip); };

  void asFloatArr(const Array<Complex>& in, Array<float>& out);

  void part(const Array<Complex>& c, const int& which, Array<float>& f);

private:

  // The CalSet from which we interpolate
  CalSet<Complex>* cs_;

  // Interpolation modes
  std::string timeType_, freqType_;

  // Spw map
  Vector<int> spwMap_;

  // SpwOK
  Vector<bool> spwOK_;

  // Prior interp time, per spw
  Vector<double> lastTime_;

  // Frequency initialization flag (True if init complete)
  Vector<bool> finit_;

  // Number of channels
  Vector<int> nFreq_;          // (nSpw_) number of _data_ channels per spw

  // Freq lists
  Block<Vector<double>*> solFreq_;   // [nSpw](nChan)
  Block<Vector<double>*> datFreq_;   // [nSpw](nFreq)

  int currSpw_;
  Vector<int> currSlot_;

  // Exact time match flag
  bool exactTime_;

  Cube<float> a,p;    // For referencing interp results
  Cube<Complex> c;
  Cube<bool> ok;

  Cube<Complex> r, r_;

  // Array shapes
  Block<IPosition*> ip4d_;     // [nSpw]
  Block<IPosition*> ip3d_;     // [nSpw]
  Block<IPosition*> ip2d_;     // [nSpw]

  // Time Interpolation ordinate info (per spw)
  Vector<double>            t0_;         // (nSpw)
  Vector<double>            tS_;         // (nSpw)
  Vector<int>               lastlo_;     // (nSpw)

  // Time Interpolation coefficients (per spw)
  Block<Array<float>*>   tAC_, tPC_;  // [nSpw](2,nPar,nChan,nElem)
  Block<Array<Complex>*> tCC_;        // [nSpw](2,nPar,nChan,nElem)
  Block<Cube<bool>*>     tOk_;        // [nSpw](nPar,nChan,nElem)

  // Time Interpolation results (currSpw)
  Cube<float>    tA_, tP_;    // (nPar,nChan,nElem)
  Cube<Complex>  tC_;         // (nPar,nChan,nElem)

  // Freq Interpolation ordinate info (per spw)
  Block<Vector<int>*>    ch0_;        // [nSpw](nFreq)
  Block<Vector<bool>*>   ef_;         // [nSpw](nFreq)
  Block<Vector<double>*> df_;         // [nSpw](nFreq)
  Block<Vector<double>*> fdf_;        // [nSpw](nFreq)

  // Freq Interpolation coefficients (per spw)
  Block<Array<float>*>   fAC_, fPC_;  // [nSpw](2,nPar,nFreq,nElem)
  Block<Array<Complex>*> fCC_;        // [nSpw](2,nPar,nFreq,nElem)
  Block<Cube<bool>*>     fOk_;        // [nSpw](nPar,nFreq,nElem)

  // Freq Interpolation results (currSspw)
  Cube<float>    fA_, fP_;               // (nPar,nFreq,nElem)
  Cube<Complex>  fC_;                    // (nPar,nFreq,nElem)

  LogSink logSink_p;
  LogSink& logSink() {return logSink_p;};

  bool verbose_;

};


} //# NAMESPACE CASACORE - END

#endif
