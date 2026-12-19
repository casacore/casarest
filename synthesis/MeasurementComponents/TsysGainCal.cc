//# TsysGainCal.cc: Implementation of Tsys/Gain scalings types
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
//# Correspondence concerning AIPS++ should be addressed as follows:
//#        Internet email: aips2-request@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#

#include <synthesis/MeasurementComponents/TsysGainCal.h>
#include <string>
// not yet: #include <synthesis/MeasurementComponents/CalCorruptor.h>

#include <casacore/ms/MeasurementSets/MSColumns.h>
#include <casacore/casa/BasicMath/Math.h>
#include <casacore/tables/Tables/Table.h>
#include <casacore/tables/Tables/TableIter.h>

#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/Utilities/GenSort.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/System/Aipsrc.h>

#include <casacore/casa/sstream.h>

#include <casacore/casa/Logging/LogMessage.h>
#include <casacore/casa/Logging/LogSink.h>
// math.h ?

namespace casacore { //# NAMESPACE CASACORE - BEGIN


// **********************************************************
//  StandardTsys Implementations
//

StandardTsys::StandardTsys(VisSet& vs) :
  VisCal(vs),             // virtual base
  VisMueller(vs),         // virtual base
  BJones(vs),              // immediate parent
  sysCalTabName_(vs.msName()+"/SYSCAL")
{
  if (prtlev()>2) cout << "StandardTsys::StandardTsys(vs)" << endl;

  nChanParList()=vs.numberChan();
  startChanList()=vs.startChan();
  
}

StandardTsys::StandardTsys(const int& nAnt) :
  VisCal(nAnt), 
  VisMueller(nAnt),
  BJones(nAnt)
{
  if (prtlev()>2) cout << "StandardTsys::StandardTsys(nAnt)" << endl;
}

StandardTsys::~StandardTsys() {
  if (prtlev()>2) cout << "StandardTsys::~StandardTsys()" << endl;
}

void StandardTsys::setSpecify(const Record& specify) {

  LogMessage message(LogOrigin("StandardTsys","setSpecify"));

  // Escape if SYSCAL table absent
  if (!Table::isReadable(sysCalTabName_))
    throw(AipsError("The SYSCAL subtable is not present in the specified MS."));

  // Not actually applying or solving
  setSolved(false);
  setApplied(false);

  // Collect Cal table parameters
  if (specify.isDefined("caltable")) {
    calTableName()=specify.asString("caltable");

    if (Table::isReadable(calTableName()))
      logSink() << "FYI: We are going to overwrite an existing CalTable: "
		<< calTableName()
		<< LogIO::POST;
  }

  // we are creating a table from scratch
  logSink() << "Creating " << typeName()
	    << " table from MS SYSCAL subtable."
	    << LogIO::POST;
  

  Vector<int> nSlot(nSpw(),0);

  // Count slots per spw, and set nChan  
  Block<std::string> columns(2);
  columns[0] = "TIME";
  columns[1] = "SPECTRAL_WINDOW_ID";
  Table sysCalTab(sysCalTabName_,Table::Old);
  TableIterator sysCalIter(sysCalTab,columns);

  // Verify required columns in SYSCAL
  {
    MSSysCal mssc(sysCalTab);
    MSSysCalColumns sscol(mssc);
    if ( (sscol.spectralWindowId().isNull() || 
	  !sscol.spectralWindowId().isDefined(0)) ||
	 (sscol.time().isNull() || 
	  !sscol.time().isDefined(0)) ||
	 (sscol.interval().isNull() || 
	  !sscol.interval().isDefined(0)) ||
	 (sscol.antennaId().isNull() || 
	  !sscol.antennaId().isDefined(0)) ||
	 (sscol.tsysSpectrum().isNull() || 
	  !sscol.tsysSpectrum().isDefined(0)) )
      throw(AipsError("SYSCAL table is incomplete. Cannot proceed."));
  }

  // Iterate
  int iter=0;
  while (!sysCalIter.pastEnd()) {
    MSSysCal mssc(sysCalIter.table());
    MSSysCalColumns sccol(mssc);

    int ispw=sccol.spectralWindowId()(0);
    nSlot(ispw)++;

    sysCalIter.next();
    ++iter;
  }

  // Create a pristine CalSet
  cs_ = new CalSet<Complex>(nSpw());
  cs().initCalTableDesc(typeName(),parType_);
  
  inflate(nChanParList(),startChanList(),nSlot);

  // Set parOK,etc. to true
  for (int ispw=0;ispw<nSpw();ispw++) {
    if (cs().nTime(ispw)>0) {
      cs().par(ispw).set(0.0);
      cs().parOK(ispw)=true;
      cs().solutionOK(ispw)=true;
    }
  }

}

void StandardTsys::specify(const Record& specify) {

  // Escape if SYSCAL table absent
  if (!Table::isReadable(sysCalTabName_))
    throw(AipsError("The SYSCAL subtable is not present in the specified MS. Tsys unavailable."));
  // Keep a count of the number of Tsys found per spw/ant
  Matrix<int> tsyscount(nSpw(),nElem(),0);

  Block<std::string> columns(2);
  columns[0] = "TIME";
  columns[1] = "SPECTRAL_WINDOW_ID";
  Table sysCalTab(sysCalTabName_,Table::Old);
  TableIterator sysCalIter(sysCalTab,columns);

  // Iterate
  int iter(0);
  Vector<int> islot(nSpw(),0);
  while (!sysCalIter.pastEnd()) {
    MSSysCal mssc(sysCalIter.table());
    MSSysCalColumns sccol(mssc);

    int ispw=sccol.spectralWindowId()(0);
    double timestamp=sccol.time()(0);
    double interval=sccol.interval()(0);

    Vector<int> ants;
    sccol.antennaId().getColumn(ants);

    Cube<float> tsys;
    sccol.tsysSpectrum().getColumn(tsys);
    IPosition tsysshape(tsys.shape());

    // Ensure [pol,chan] shapes match
    //  TBD: relax this, and interpolate?
    if (!tsysshape.getFirst(2).isEqual(cs().par(ispw).shape().getFirst(2)))
      throw(AipsError("SYSCAL Tsys Spectrum shape doesn't match data! Cannot proceed."));

  /*
    cout << iter << " "
	 << MVTime(timestamp/C::day).string(MVTime::YMD,7)
	 << " spw=" << ispw 
	 << " nrow = " << mssc.nrow() 
	 << " shape = " << tsys.shape() 
	 << endl;
  */

    int slot=islot(ispw);

    cs().fieldId(ispw)(slot)=-1;
    cs().time(ispw)(slot)=timestamp;

    // Only stop-start diff matters
    //  TBD: change CalSet to use only the interval
    //  TBD: change VisBuffAcc to calculate exposure properly
    cs().startTime(ispw)(slot)=0.0;
    cs().stopTime(ispw)(slot)=interval;

    // For now, just make these non-zero:
    cs().iFit(ispw).column(slot)=1.0;
    cs().iFitwt(ispw).column(slot)=1.0;
    cs().fit(ispw)(slot)=1.0;
    cs().fitwt(ispw)(slot)=1.0;

    for (unsigned int iant=0;iant<ants.nelements();++iant) {

      Array<float> currtsys(tsys.xyPlane(iant));
      int thisant=ants(iant);

      IPosition blc4(4,0,             0,             thisant,slot);
      IPosition trc4(4,tsysshape(0)-1,tsysshape(1)-1,thisant,slot);
      Array<Complex> currpar(cs().par(ispw)(blc4,trc4).nonDegenerate(2));
      convertArray(currpar,currtsys);
      cs().parOK(ispw)(blc4,trc4).nonDegenerate(2)= true;
      cs().parErr(ispw)(blc4,trc4).nonDegenerate(2)= 0.0;
      cs().parSNR(ispw)(blc4,trc4).nonDegenerate(2)= 1.0;

      // Increment counter
      ++tsyscount(ispw,thisant);

    }
    cs().solutionOK(ispw)(slot) = true;

    // increment spw-dep slot counter
    ++islot(ispw);

    sysCalIter.next();
    ++iter;
  }

  logSink() << "Tsys counts per spw for antenna Ids 0-"<<nElem()-1<<":" << LogIO::POST;
  for (int ispw=0;ispw<nSpw();++ispw) {
    Vector<int> tsyscountspw(tsyscount.row(ispw));
    if (sum(tsyscountspw)>0)
      logSink() << "Spw " << ispw << ": " << tsyscountspw 
		<< " (" << sum(tsyscountspw) << ")" 
		<< LogIO::POST;
    else
      logSink() << "Spw " << ispw << ": NONE." << LogIO::POST;
  }



}


void StandardTsys::calcAllJones() {

  // Antenna-based factors are the sqrt(Tsys)
  currJElem()=sqrt(currCPar());
  currJElemOK()=currParOK();

}





// **********************************************************
//  EVLAGainTsys Implementations
//

EVLAGainTsys::EVLAGainTsys(VisSet& vs) :
  VisCal(vs),             // virtual base
  VisMueller(vs),         // virtual base
  GJones(vs),              // immediate parent
  sysPowTabName_(vs.msName()+"/SYSPOWER"),
  calDevTabName_(vs.msName()+"/CALDEVICE")
{
  if (prtlev()>2) cout << "EVLAGainTsys::EVLAGainTsys(vs)" << endl;

  nChanParList().set(1);
  startChanList().set(0);
  
}

EVLAGainTsys::EVLAGainTsys(const int& nAnt) :
  VisCal(nAnt), 
  VisMueller(nAnt),
  GJones(nAnt)
{
  if (prtlev()>2) cout << "EVLAGainTsys::EVLAGainTsys(nAnt)" << endl;
}

EVLAGainTsys::~EVLAGainTsys() {
  if (prtlev()>2) cout << "EVLAGainTsys::~EVLAGainTsys()" << endl;
}

void EVLAGainTsys::setSpecify(const Record& specify) {

  LogMessage message(LogOrigin("EVLAGainTsys","setSpecify"));

  // Escape if SYSPOWER or CALDEVICE tables absent
  if (!Table::isReadable(sysPowTabName_))
    throw(AipsError("The SYSPOWER subtable is not present in the specified MS."));
  if (!Table::isReadable(calDevTabName_))
    throw(AipsError("The CALDEVICE subtable is not present in the specified MS."));

  // Not actually applying or solving
  setSolved(false);
  setApplied(false);

  // Collect Cal table parameters
  if (specify.isDefined("caltable")) {
    calTableName()=specify.asString("caltable");

    if (Table::isReadable(calTableName()))
      logSink() << "FYI: We are going to overwrite an existing CalTable: "
		<< calTableName()
		<< LogIO::POST;
  }

  // we are creating a table from scratch
  logSink() << "Creating " << typeName()
    //	    << " table from CANNED VALUES."
    	    << " table from MS SYSPOWER/CALDEVICE subtables."
	    << LogIO::POST;
  
  Vector<int> nSlot(nSpw(),0);

  // Count slots per spw, and set nChan  
  Block<std::string> columns(2);
  columns[0] = "TIME";
  columns[1] = "SPECTRAL_WINDOW_ID";
  Table sysPowTab(sysPowTabName_,Table::Old);
  TableIterator sysPowIter(sysPowTab,columns);

  // Iterate
  int iter=0;
  while (!sysPowIter.pastEnd()) {
    Table itab(sysPowIter.table());

    ScalarColumn<int> spwCol(itab,"SPECTRAL_WINDOW_ID");

    int ispw=spwCol(0);
    nSlot(ispw)++;

    sysPowIter.next();
    ++iter;
  }

  cout << "nSlot = " << nSlot << endl;

  // Create a pristine CalSet
  cs_ = new CalSet<Complex>(nSpw());
  cs().initCalTableDesc(typeName(),parType_);
  
  inflate(nChanParList(),startChanList(),nSlot);

}

void EVLAGainTsys::specify(const Record& specify) {

  // Escape if SYSPOWER or CALDEVICE tables absent
  if (!Table::isReadable(sysPowTabName_))
    throw(AipsError("The SYSPOWER subtable is not present in the specified MS."));
  if (!Table::isReadable(calDevTabName_))
    throw(AipsError("The CALDEVICE subtable is not present in the specified MS."));
 

  // Fill the Tcals first
  fillTcals();

  // Keep a count of the number of Tsys found per spw/ant
  Matrix<int> goodcount(nSpw(),nElem(),0), badcount(nSpw(),nElem(),0);

  Block<std::string> columns(2);
  columns[0] = "TIME";
  columns[1] = "SPECTRAL_WINDOW_ID";
  Table sysPowTab(sysPowTabName_,Table::Old);
  TableIterator sysPowIter(sysPowTab,columns);

  // Iterate
  int iter(0);
  Vector<int> islot(nSpw(),0);
  while (!sysPowIter.pastEnd()) {

    Table itab(sysPowIter.table());

    ScalarColumn<int> spwCol(itab,"SPECTRAL_WINDOW_ID");
    ScalarColumn<double> timeCol(itab,"TIME");
    ScalarColumn<double> intervalCol(itab,"INTERVAL");
    ScalarColumn<int> antCol(itab,"ANTENNA_ID");
    ArrayColumn<float> swsumCol(itab,"SWITCHED_SUM");
    ArrayColumn<float> swdiffCol(itab,"SWITCHED_DIFF");

    int ispw=spwCol(0);
    double timestamp=timeCol(0);
    double interval=intervalCol(0);

    Vector<int> ants;
    antCol.getColumn(ants);

    Matrix<float> psum,pdif;
    swsumCol.getColumn(psum);
    swdiffCol.getColumn(pdif);
    IPosition psumshape(psum.shape());
    IPosition pdifshape(pdif.shape());

    AlwaysAssert(psumshape.isEqual(pdifshape),AipsError);

    // the number of receptors
    int nrec=psumshape(0);

    int slot=islot(ispw);

    cs().fieldId(ispw)(slot)=-1;
    cs().time(ispw)(slot)=timestamp;

    // Only stop-start diff matters
    //  TBD: change CalSet to use only the interval
    //  TBD: change VisBuffAcc to calculate exposure properly
    cs().startTime(ispw)(slot)=0.0;
    cs().stopTime(ispw)(slot)=interval;

    // For now, just make these non-zero:
    cs().iFit(ispw).column(slot)=1.0;
    cs().iFitwt(ispw).column(slot)=1.0;
    cs().fit(ispw)(slot)=1.0;
    cs().fitwt(ispw)(slot)=1.0;
  
    bool anyantgood(false);
    for (unsigned int iant=0;iant<ants.nelements();++iant) {
      int thisant=ants(iant);
      Vector<float> currpsum(psum.column(iant));
      Vector<float> currpdif(pdif.column(iant));
      Vector<float> currtcal(tcals_.xyPlane(ispw).column(thisant));

      // If any of the required values are goofy, we'll skip this antenna
      bool good=(allGT(currtcal,FLT_MIN) &&
		 allGT(currpdif,FLT_MIN) &&
		 allGT(currpsum,FLT_MIN));

      if (!good) 
	// Increment bad counter
	++badcount(ispw,thisant);
      else {

	anyantgood=true;
	IPosition blc4(4,0,0,thisant,slot);
	//	IPosition trc4(4,1,0,thisant,slot);
	//	IPosition stp4(4,1,1,1,1);
	IPosition trc4(4,2*nrec-1,0,thisant,slot);
	IPosition stp4(4,nrec,1,1,1);
	Vector<Complex> currgain(cs().par(ispw)(blc4,trc4,stp4).nonDegenerate(1));
	convertArray(currgain,sqrt(currpdif/currtcal));
	cs().parOK(ispw)(blc4,trc4,stp4).nonDegenerate(2)= true;
	cs().parErr(ispw)(blc4,trc4,stp4).nonDegenerate(2)= 0.0;
	cs().parSNR(ispw)(blc4,trc4,stp4).nonDegenerate(2)= 1.0;
	
	blc4(0)=1;
	Vector<Complex> currtsys(cs().par(ispw)(blc4,trc4,stp4).nonDegenerate(1));
	convertArray(currtsys,currtcal*currpsum/currpdif/2.0);
	cs().parOK(ispw)(blc4,trc4,stp4).nonDegenerate(2)= true;
	cs().parErr(ispw)(blc4,trc4,stp4).nonDegenerate(2)= 0.0;
	cs().parSNR(ispw)(blc4,trc4,stp4).nonDegenerate(2)= 1.0;

	// Increment good counter
	++goodcount(ispw,thisant);

      }

    }
    cs().solutionOK(ispw)(slot) = anyantgood;

    // increment spw-dep slot counter
    ++islot(ispw);
    sysPowIter.next();
    ++iter;
  }

  logSink() << "GOOD gain counts per spw for antenna Ids 0-"<<nElem()-1<<":" << LogIO::POST;
  for (int ispw=0;ispw<nSpw();++ispw) {
    Vector<int> goodcountspw(goodcount.row(ispw));
    if (sum(goodcountspw)>0)
      logSink() << "  Spw " << ispw << ": " << goodcountspw 
		<< " (" << sum(goodcountspw) << ")" 
		<< LogIO::POST;
    else
      logSink() << "Spw " << ispw << ": NONE." << LogIO::POST;
  }

  logSink() << "BAD gain counts per spw for antenna Ids 0-"<<nElem()-1<<":" << LogIO::POST;
  for (int ispw=0;ispw<nSpw();++ispw) {
    Vector<int> badcountspw(badcount.row(ispw));
    if (sum(badcountspw)>0)
      logSink() << "  Spw " << ispw << ": " << badcountspw 
		<< " (" << sum(badcountspw) << ")" 
		<< LogIO::POST;
  }

  logSink() << "BAD gain count FRACTION per spw for antenna Ids 0-"<<nElem()-1<<":" << LogIO::POST;
  for (int ispw=0;ispw<nSpw();++ispw) {
    Vector<float> badcountspw(badcount.row(ispw).shape());
    Vector<float> goodcountspw(goodcount.row(ispw).shape());
    convertArray(badcountspw,badcount.row(ispw));
    convertArray(goodcountspw,goodcount.row(ispw));
    if (sum(badcountspw)>0.0f || sum(goodcountspw)>0.0f) {
      Vector<float> fracbad=badcountspw/(badcountspw+goodcountspw);
      fracbad=floor(1000.0f*fracbad)/1000.0f;
      float fracbadsum=sum(badcountspw)/(sum(badcountspw)+sum(goodcountspw));
      fracbadsum=floor(1000.0f*fracbadsum)/1000.0f;
      logSink() << "  Spw " << ispw << ": " << fracbad
		<< " (" << fracbadsum << ")" 
		<< LogIO::POST;
    }
  }


}


void EVLAGainTsys::fillTcals() {

  logSink() << "Filling Tcals from the CALDEVICE table." << LogIO::POST;

  Block<std::string> columns(2);
  columns[0] = "SPECTRAL_WINDOW_ID";
  columns[1] = "ANTENNA_ID";
  Table calDevTab(calDevTabName_,Table::Old);
  TableIterator calDevIter(calDevTab,columns);

  tcals_.resize(2,nElem(),nSpw());
  tcals_.set(-1.0f);

  // Iterate over CALDEVICE table
  int iter(0);
  Vector<int> islot(nSpw(),0);
  while (!calDevIter.pastEnd()) {

    Table itab(calDevIter.table());

    ScalarColumn<int> spwCol(itab,"SPECTRAL_WINDOW_ID");
    ScalarColumn<double> timeCol(itab,"TIME");
    ScalarColumn<double> intervalCol(itab,"INTERVAL");
    ScalarColumn<int> antCol(itab,"ANTENNA_ID");
    ScalarColumn<int> numLoadCol(itab,"NUM_CAL_LOAD");

    ArrayColumn<float> noiseCalCol(itab,"NOISE_CAL");

    int ispw=spwCol(0);
    int iant=antCol(0);
    int nTcal=noiseCalCol(0).nelements();
    
    Vector<float> thisTcal=noiseCalCol(0);

    if (nTcal==1) {
      AlwaysAssert(thisTcal.nelements()==1,AipsError);
      tcals_.xyPlane(ispw).column(iant)=thisTcal(0);
    }
    else {
      AlwaysAssert(thisTcal.nelements()==2,AipsError);
      tcals_.xyPlane(ispw).column(iant)=thisTcal;
    }

    // Increment the iterator
    ++iter;
    calDevIter.next();
  }

}

void EVLAGainTsys::calcAllJones() {

  // 0th and 2nd pars are the gains
  currJElem()=currCPar()(Slice(0,2,2),Slice(),Slice());
  currJElemOK()=currParOK()(Slice(0,2,2),Slice(),Slice());

}

void EVLAGainTsys::syncWtScale() {

  int nPolWt=currCPar().shape()(0)/2;

  currWtScale().resize(nPolWt,nAnt());

  Matrix<Complex> cCP(currCPar().nonDegenerate(0));
  Matrix<float> Tsys(nPolWt,nAnt());
  Tsys=real(cCP(Slice(1,2,2),Slice()));
  Tsys(Tsys<FLT_MIN)=1.0;

  currWtScale() = 1.0f/Tsys;

}

} //# NAMESPACE CASACORE - END
