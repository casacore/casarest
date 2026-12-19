//# Calibrater.cc: Implementation of Calibrater.h
//# Copyright (C) 1996,1997,1998,1999,2000,2001,2002,2003
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This program is free software; you can redistribute it and/or modify it
//# under the terms of the GNU General Public License as published by the Free
//# Software Foundation; either version 2 of the License, or (at your option)
//# any later version.
//#
//# This program is distributed in the hope that it will be useful, but WITHOUT
//# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for
//# more details.
//#
//# You should have received a copy of the GNU General Public License along
//# with this program; if not, write to the Free Software Foundation, Inc.,
//# 675 Massachusetts Ave, Cambridge, MA 02139, USA.
//#
//# Correspondence concerning AIPS++ should be addressed as follows:
//#        Internet email: aips2-request@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//# $Id: Calibrater.cc,v 19.37 2006/03/16 01:28:09 gmoellen Exp $

#include <casacore/tables/Tables/Table.h>
#include <casacore/casa/BasicSL/String.h>
#include <string>
#include <casacore/tables/Tables/TableUtil.h>
#include <casacore/tables/Tables/TableRecord.h>
#include <casacore/tables/Tables/TableDesc.h>
#include <casacore/tables/Tables/TableLock.h>
#include <casacore/tables/TaQL/TableParse.h>

#include <casacore/casa/Arrays/ArrayUtil.h>
#include <casacore/casa/Arrays/ArrayLogical.h>
//#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/ms/MeasurementSets/MSColumns.h>
#if defined(casacore)
#include <casacore/ms/MSSel/MSFieldIndex.h>
#include <casacore/ms/MSSel/MSSelection.h>
#include <casacore/ms/MSSel/MSSelectionTools.h>
#else
#include <casacore/ms/MSSel/MSFieldIndex.h>
#include <casacore/ms/MSSel/MSSelection.h>
#include <casacore/ms/MSSel/MSSelectionTools.h>
#endif
#include <casacore/casa/BasicSL/Constants.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/iostream.h>
#include <casacore/casa/sstream.h>
#include <synthesis/MeasurementComponents/Calibrater.h>
#include <synthesis/MeasurementComponents/VisCalSolver.h>
#include <synthesis/MeasurementComponents/UVMod.h>
#include <msvis/MSVis/VisSetUtil.h>
#include <msvis/MSVis/VisBuffAccumulator.h>
#include <casacore/casa/Quanta/MVTime.h>

#include <casacore/casa/Logging/LogMessage.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Utilities/Assert.h>

#include <casacore/tables/Tables/SetupNewTab.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

Calibrater::Calibrater(): 
  ms_p(0), 
  mssel_p(0), 
  vs_p(0), 
  ve_p(0),
  scrOk_p(false),
  vc_p(),
  svc_p(0),
  histLockCounter_p(), 
  hist_p(0)
{
}

Calibrater::Calibrater(const Calibrater & other)
{
  operator=(other);
}

Calibrater &Calibrater::operator=(const Calibrater & other)
{
  ms_p=other.ms_p;
  mssel_p=other.mssel_p;
  vs_p=other.vs_p;
  ve_p=other.ve_p;
  scrOk_p=other.scrOk_p;
  histLockCounter_p=other.histLockCounter_p;
  hist_p=other.hist_p;
  historytab_p=other.historytab_p;
  
  return *this;
}

Calibrater::~Calibrater()
{
  cleanup();
  if (ms_p)   delete ms_p;   ms_p=0;
  if (hist_p) delete hist_p; hist_p=0;

}

LogIO& Calibrater::logSink() {return sink_p;};

std::string Calibrater::timerString() {
  ostringstream o;
  o <<" [user:   " << timer_p.user () << 
    "  system: " << timer_p.system () <<
    "  real:   " << timer_p.real () << "]"; 
  timer_p.mark();
  return o.str();
};

bool Calibrater::initialize(MeasurementSet& inputMS,
			    bool compress,
			    bool addScratch)  {
  
  logSink() << LogOrigin("Calibrater","") << LogIO::NORMAL3;
  
  try {
    timer_p.mark();

    // Set pointer ms_p from input MeasurementSet
    if (ms_p) {
      *ms_p=inputMS;
    } else {
      ms_p = new MeasurementSet(inputMS);
      AlwaysAssert(ms_p,AipsError);
    };

    // Setup to write LogIO to HISTORY Table in MS
    if(!(Table::isReadable(ms_p->historyTableName()))){
      // create a new HISTORY table if its not there
      TableRecord &kws = ms_p->rwKeywordSet();
      SetupNewTable historySetup(ms_p->historyTableName(),
				 MSHistory::requiredTableDesc(),Table::New);
      kws.defineTable(MS::keywordName(MS::HISTORY), Table(historySetup));
      MSHistoryHandler::addMessage(*ms_p, "HISTORY Table added by Calibrater",
				   "Calibrater","","Calibrater::initialize()");
    }
    historytab_p=Table(ms_p->historyTableName(),
		       TableLock(TableLock::UserNoReadLocking), Table::Update);
    hist_p= new MSHistoryHandler(*ms_p, "calibrater");


    // // Recognize if we'll need to initialize the imaging weights
    // //  TBD: should Calibrater care?  (Imager doesn't know how to verify)
    // Bool hadScratch=(ms_p->tableDesc().isColumn("CORRECTED_DATA"));

    msname_p=ms_p->tableName();

    // Set the selected MeasurementSet to be the same initially
    // as the input MeasurementSet
    if (mssel_p) delete mssel_p;
    mssel_p=new MeasurementSet(*ms_p);
    
    logSink() << LogIO::NORMAL
	      << "Initializing nominal selection to the whole MS."
	      << LogIO::POST;

    // Create a VisSet with no selection 
    if (vs_p) {
      delete vs_p;
      vs_p=0;
    };
    Block<int> nosort(0);
    Matrix<int> noselection;
    double timeInterval=0;
    vs_p=new VisSet(*ms_p,nosort,noselection,addScratch,timeInterval,compress);

    // Size-up the chanmask PB
    initChanMask();

    // Create the associated VisEquation
    //  TBD: move to ctor and make it non-pointer
    if (ve_p) {
      delete ve_p;
      ve_p=0;
    };
    ve_p=new VisEquation();

    // Reset the apply/solve VisCals
    reset(true,true);

    // Do we have the scratch columns (either previously, or created here)?
    scrOk_p = addScratch || ms_p->tableDesc().isColumn("CORRECTED_DATA");

    return true;

  } catch (AipsError x) {
    logSink() << LogOrigin("Calibrater","initialize",WHERE) 
	      << LogIO::SEVERE << "Caught exception: " << x.getMesg() 
	      << LogIO::POST;
    cleanup();
    if (ms_p) delete ms_p; ms_p=NULL;
    if (hist_p) delete hist_p; hist_p=NULL;

    throw(AipsError("Error in Calibrater::initialize()"));
    return false;
  } 
  return false;
}


bool Calibrater::initCalSet(const int& calSet)
{

  //  logSink() << LogOrigin("Calibrater","initCalSet") << LogIO::NORMAL3;

  if (vs_p) {

    Block<int> columns;
    // include scan iteration, for more optimal iteration
    columns.resize(5);
    columns[0]=MS::ARRAY_ID;
    columns[1]=MS::SCAN_NUMBER;
    columns[2]=MS::FIELD_ID;
    columns[3]=MS::DATA_DESC_ID;
    columns[4]=MS::TIME;
    vs_p->resetVisIter(columns,0.0);

    vs_p->initCalSet(calSet);
    return true;
  }
  else {
    throw(AipsError("Calibrater cannot initCalSet"));
    return false;
  }
}


// Select data (using MSSelection syntax)
void Calibrater::selectvis(const std::string& time,
			   const std::string& spw,
			   const std::string& scan,
			   const std::string& field,
			   const std::string& intent,
			   const std::string& baseline,
			   const std::string& uvrange,
			   const std::string& chanmode,
			   const int& nchan,
			   const int& start,
			   const int& step,
			   const MRadialVelocity& mStart,
			   const MRadialVelocity& mStep,
			   const std::string& msSelect)
{
// Define primary measurement set selection criteria
// Inputs:
//    time
//    spw
//    scan
//    field
//    intent
//    baseline
//    uvrange
//    chanmode     const String&            Frequency/velocity selection mode
//                                          ("channel", "velocity" or 
//                                           "opticalvelocity")
//    nchan        const Int&               No of channels to select
//    start        const Int&               Start channel to select
//    step         const Int&               Channel increment
//    mStart       const MRadialVelocity&   Start radial vel. to select
//    mStep        const MRadialVelocity&   Radial velocity increment
//    msSelect     const String&            MS selection string (TAQL)
// Output to private data:
//
  logSink() << LogOrigin("Calibrater","selectvis") << LogIO::NORMAL3;
  
  try {

 /*   
    cout << "time     = " << time << " " << time.length() <<endl;
    cout << "spw      = " << spw << " " << spw.length() <<endl;
    cout << "scan     = " << scan << " " << scan.length() <<endl;
    cout << "field    = " << field << " " << field.length() <<endl;
    cout << "baseline = " << baseline << " " << baseline.length() << endl;
    cout << "uvrange  = " << uvrange << " " << uvrange.length() << endl;
 */

    logSink() << "Selecting data" << LogIO::POST;
    
    // Apply selection to the original MeasurementSet
    logSink() << "Performing selection on MeasurementSet" << endl;
    
    // Delete VisSet and selected MS
    if (vs_p) {
      delete vs_p;
      vs_p=0;
    };
    if (mssel_p) {
      delete mssel_p;
      mssel_p=0;
    };
    
    // Force a re-sort of the MS
    if (ms_p->keywordSet().isDefined("SORTED_TABLE")) {
      ms_p->rwKeywordSet().removeField("SORTED_TABLE");
    };
    if (ms_p->keywordSet().isDefined("SORT_COLUMNS")) {
      ms_p->rwKeywordSet().removeField("SORT_COLUMNS");
    };
    
    // Re-make the sorted table as necessary
    if (!ms_p->keywordSet().isDefined("SORTED_TABLE")) {
      Block<int> sort(0);
      Matrix<int> noselection;
      VisSet vs(*ms_p,sort,noselection);
    }
    Table sorted=ms_p->keywordSet().asTable("SORTED_TABLE");
    
    // Report non-trivial user selections
    if (time!="")
      logSink() << " Selecting on time: '" << time << "'" << endl;
    if (spw!="")
      logSink() << " Selecting on spw: '" << spw << "'" << endl;
    if (scan!="")
      logSink() << " Selecting on scan: '" << scan << "'" << endl;
    if (field!="")
      logSink() << " Selecting on field: '" << field << "'" << endl;
    if (intent!="")
      logSink() << " Selecting on intent: '" << intent << "'" << endl;
    if (baseline!="")
      logSink() << " Selecting on antenna/baseline: '" << baseline << "'" << endl;
    if (uvrange!="")
      logSink() << " Selecting on uvrange: '" << uvrange << "'" << endl;
    if (msSelect!="")
      logSink() << " Selecting with TaQL: '" << msSelect << "'" << endl;
    logSink() << LogIO::POST;


    // Assume no selection, for starters
    mssel_p = new MeasurementSet(sorted);

    // Apply user-supplied selection
    bool nontrivsel=false;
    nontrivsel= mssSetData(MeasurementSet(sorted),
			   *mssel_p,"",
			   time,baseline,
			   field,spw,
			   uvrange,msSelect,
			   "",scan,"",intent);

    // If non-trivial MSSelection invoked and nrow reduced:
    if(nontrivsel && mssel_p->nrow()<ms_p->nrow()) {

      // Escape if no rows selected
      if (mssel_p->nrow()==0) 
	throw(AipsError("Specified selection selects zero rows!"));

      // ...otherwise report how many rows are selected
      logSink() << "By selection " << ms_p->nrow() 
		<< " rows are reduced to " << mssel_p->nrow() 
		<< LogIO::POST;
    }
    else {
      // Selection did nothing:
      logSink() << "Selection did not drop any rows" << LogIO::POST;
    }

    // Now, re-create the associated VisSet
    if(vs_p) delete vs_p; vs_p=0;
    Block<int> sort(0);
    Matrix<int> noselection;
    vs_p = new VisSet(*mssel_p,sort,noselection);
    AlwaysAssert(vs_p, AipsError);

    // Attempt to use MSSelection for channel selection
    //  if user not using the old way
    if (chanmode=="none") {
      selectChannel(spw);
    }
    else {
      // Reluctantly use the old-fashioned way
      logSink() << LogIO::WARN 
		<< "You have used the old-fashioned mode parameter" << endl
		<< "for channel selection.  It still works, for now," << endl
		<< "but this will be eliminated in the near future." << endl
		<< "Please begin using the new channel selection" << endl
		<< "syntax in the spw parameter." << LogIO::POST;
      selectChannel(chanmode,nchan,start,step,mStart,mStep);
    }

  }
  catch (MSSelectionError& x) {
    // Re-initialize with the existing MS
    logSink() << LogOrigin("Calibrater","selectvis",WHERE) 
	      << LogIO::SEVERE << "Caught exception: " << x.getMesg()
	      << LogIO::POST;
    initialize(*ms_p,false);
    throw(AipsError("Error in data selection specification."));
  } 
  catch (AipsError x) {
    // Re-initialize with the existing MS
    logSink() << LogOrigin("Calibrater","selectvis",WHERE) 
	      << LogIO::SEVERE << "Caught exception: " << x.getMesg()
	      << LogIO::POST;
    initialize(*ms_p,false);
    throw(AipsError("Error in Calibrater::selectvis()"));
  } 
};




bool Calibrater::setapply(const std::string& type,
			  const double& t,
			  const std::string& table,
			  const std::string& interp,
			  const std::string& select,
			  const bool& calwt,
			  const Vector<int>& spwmap,
			  const float& opacity)
{
  //                           const Vector<Int>& rawspw)

  logSink() << LogOrigin("Calibrater",
                         "setapply(type, t, table, interp, select, calwt, spwmap, opacity)")
            << LogIO::NORMAL;
 
  // Set record format for calibration table application information
  RecordDesc applyparDesc;
  applyparDesc.addField ("t", TpDouble);
  applyparDesc.addField ("table", TpString);
  applyparDesc.addField ("interp", TpString);
  applyparDesc.addField ("select", TpString);
  applyparDesc.addField ("calwt",TpBool);
  applyparDesc.addField ("spwmap",TpArrayInt);
  applyparDesc.addField ("opacity",TpFloat);
  
  // Create record with the requisite field values
  Record applypar(applyparDesc);
  applypar.define ("t", t);
  applypar.define ("table", table);
  applypar.define ("interp", interp);
  applypar.define ("select", select);
  applypar.define ("calwt",calwt);
  applypar.define ("spwmap",spwmap);
  applypar.define ("opacity", opacity);
  
  std::string upType=type;
  casacore::ToUpperCaseInPlace(upType);
  if (upType=="")
    // Get type from table
    upType = calTableType(table);

  return setapply(upType,applypar);

}

bool Calibrater::setapply(const std::string& type,
			  const double& t,
			  const std::string& table,
			  const std::string& spw,
			  const std::string& field,
			  const std::string& interp,
			  const bool& calwt,
			  const Vector<int>& spwmap,
			  const float& opacity)
{
  //                           const Vector<Int>& rawspw)

  logSink() << LogOrigin("Calibrater",
                         "setapply(type, t, table, spw, field, interp, calwt, spwmap, opacity)")
            << LogIO::NORMAL;
 
  // Set record format for calibration table application information
  RecordDesc applyparDesc;
  applyparDesc.addField ("t", TpDouble);
  applyparDesc.addField ("table", TpString);
  applyparDesc.addField ("interp", TpString);
  applyparDesc.addField ("spw", TpArrayInt);
  applyparDesc.addField ("field", TpArrayInt);
  applyparDesc.addField ("calwt",TpBool);
  applyparDesc.addField ("spwmap",TpArrayInt);
  applyparDesc.addField ("opacity",TpFloat);
  
  

  // Create record with the requisite field values
  Record applypar(applyparDesc);
  applypar.define ("t", t);
  applypar.define ("table", table);
  applypar.define ("interp", interp);
  applypar.define ("spw",getSpwIdx(spw));
  applypar.define ("field",getFieldIdx(field));
  applypar.define ("calwt",calwt);
  applypar.define ("spwmap",spwmap);
  applypar.define ("opacity", opacity);
  
  std::string upType=type;
  casacore::ToUpperCaseInPlace(upType);
  if (upType=="")
    // Get type from table
    upType = calTableType(table);

  return setapply(upType,applypar);

}

bool Calibrater::setapply (const std::string& type,
			   const Record& applypar)
{
  logSink() << LogOrigin("Calibrater", "setapply(type, applypar)");

  // First try to create the requested VisCal object
  VisCal *vc(NULL);

  try {

    if(!ok()) 
      throw(AipsError("Calibrater not prepared for setapply."));

    std::string upType=type;
    casacore::ToUpperCaseInPlace(upType);

    logSink() << LogIO::NORMAL 
	      << "Arranging to APPLY:"
	      << LogIO::POST;

    // Add a new VisCal to the apply list
    vc = createVisCal(upType,*vs_p);  

    vc->setApply(applypar);       

    logSink() << LogIO::NORMAL << ".   "
	      << vc->applyinfo()
	      << LogIO::POST;

  } catch (AipsError x) {
    logSink() << LogIO::SEVERE << x.getMesg() 
	      << " Check inputs and try again."
	      << LogIO::POST;
    if (vc) delete vc;
    throw(AipsError("Error in Calibrater::setapply."));
    return false;
  }

  // Creation apparently successful, so add to the apply list
  // TBD: consolidate with above?
  try {

    unsigned int napp=vc_p.nelements();
    vc_p.resize(napp+1,false,true);
    vc_p[napp] = vc;
    vc=NULL;
   
    // Maintain sort of apply list
    ve_p->setapply(vc_p);
    
    return true;

  } catch (AipsError x) {
    logSink() << LogIO::SEVERE << "Caught exception: " << x.getMesg() 
	      << LogIO::POST;
    if (vc) delete vc;
    throw(AipsError("Error in Calibrater::setapply."));
    return false;
  } 
  return false;
}

bool Calibrater::setmodel(const std::string& modelImage)
{
  if (!svc_p)
    throw(AipsError("Calibrater::setmodel() called before Calibrater::setsolve()"));
  svc_p->setModel(modelImage);
  return true;
}

bool Calibrater::setModel(const Vector<double>& stokes) {

  if (ve_p) {
    Vector<float> fstokes(stokes.shape());
    convertArray(fstokes,stokes);
    ve_p->setModel(fstokes);
  }
  else
    throw(AipsError("Error in Calibrater::setModel: no VisEquation."));

  return true;

}


bool Calibrater::setsolve (const std::string& type,
			   const double& t,
                           const double& preavg,
			   const bool& phaseonly,
                           const int& refant,
			   const std::string& table,
                           const bool& append,
			   const std::string& cfCache,
			   const float& paInc)
{
  
  logSink() << LogOrigin("Calibrater","setsolve") << LogIO::NORMAL;
  
  // Create a record description containing the solver parameters
  RecordDesc solveparDesc;
  double dPAInc = paInc;
  solveparDesc.addField ("t", TpDouble);
  solveparDesc.addField ("preavg", TpDouble);
  solveparDesc.addField ("phaseonly", TpBool);
  solveparDesc.addField ("refant", TpInt);
  solveparDesc.addField ("table", TpString);
  solveparDesc.addField ("append", TpBool);
  solveparDesc.addField ("cfcache", TpString);
  solveparDesc.addField ("painc", TpDouble);
  
  // Create a solver record with the requisite field values
  Record solvepar(solveparDesc);
  solvepar.define ("t", t);
  solvepar.define ("preavg", preavg);
  solvepar.define ("phaseonly", phaseonly);
  solvepar.define ("refant", refant);
  solvepar.define ("table", table);
  solvepar.define ("append", append);
  solvepar.define ("cfcache", cfCache);
  solvepar.define ("painc", dPAInc);

  return setsolve(type,solvepar);

}

bool Calibrater::setsolve (const std::string& type,
			   const std::string& solint,
			   const std::string& table,
                           const bool append,
                           const double preavg,
			   const std::string& apmode,
			   const int minblperant,
                           const std::string& refant,
			   const bool solnorm,
			   const float minsnr,
			   const std::string& combine,
			   const int fillgaps,
			   const std::string& cfcache,
			   const double painc,
                           const int fitorder)
{
  
  logSink() << LogOrigin("Calibrater","setsolve") << LogIO::NORMAL3;
  
  // Create a record description containing the solver parameters
  RecordDesc solveparDesc;
  solveparDesc.addField ("solint", TpString);
  solveparDesc.addField ("preavg", TpDouble);
  solveparDesc.addField ("apmode", TpString);
  solveparDesc.addField ("refant", TpInt);
  solveparDesc.addField ("minblperant", TpInt);
  solveparDesc.addField ("table", TpString);
  solveparDesc.addField ("append", TpBool);
  solveparDesc.addField ("solnorm", TpBool);
  solveparDesc.addField ("minsnr", TpFloat);
  solveparDesc.addField ("type", TpString);
  solveparDesc.addField ("combine", TpString);
  solveparDesc.addField ("maxgap", TpInt);
  solveparDesc.addField ("cfcache", TpString);
  solveparDesc.addField ("painc", TpDouble);
  solveparDesc.addField ("fitorder", TpInt);
  
  // Create a solver record with the requisite field values
  Record solvepar(solveparDesc);
  solvepar.define ("solint", solint);
  solvepar.define ("preavg", preavg);
  std::string upmode=apmode;
  casacore::ToUpperCaseInPlace(upmode);
  solvepar.define ("apmode", upmode);
  solvepar.define ("refant", getRefantIdx(refant));
  solvepar.define ("minblperant", minblperant);
  solvepar.define ("table", table);
  solvepar.define ("append", append);
  solvepar.define ("solnorm", solnorm);
  solvepar.define ("minsnr", minsnr);
  std::string uptype=type;
  casacore::ToUpperCaseInPlace(uptype);
  solvepar.define ("type", uptype);
  
  std::string upcomb=combine;
  casacore::ToUpperCaseInPlace(upcomb);
  solvepar.define("combine",upcomb);
  solvepar.define("maxgap",fillgaps);
  solvepar.define ("cfcache", cfcache);
  solvepar.define ("painc", painc);
  solvepar.define("fitorder", fitorder);

  return setsolve(type,solvepar);
}

bool Calibrater::setsolvebandpoly(const std::string& table,
				  const bool& append,
				  const Vector<int>& degree,
				  const bool& visnorm,
				  const bool& bpnorm,
				  const int& maskcenter,
				  const float& maskedge,
				  const int& refant) {

  logSink() << LogOrigin("Calibrater","setsolvebandpoly") << LogIO::NORMAL3;

  // TBD: support solution interval!

    // Create a record description containing the solver parameters
    RecordDesc solveparDesc;
    solveparDesc.addField ("table", TpString);
    solveparDesc.addField ("append", TpBool);
    solveparDesc.addField ("t", TpDouble);
    solveparDesc.addField ("degree", TpArrayInt);
    solveparDesc.addField ("visnorm", TpBool);
    solveparDesc.addField ("solnorm", TpBool);
    solveparDesc.addField ("maskcenter", TpInt);
    solveparDesc.addField ("maskedge", TpFloat);
    solveparDesc.addField ("refant", TpInt);

    //    solveparDesc.addField ("preavg", TpDouble);
    //    solveparDesc.addField ("phaseonly", TpBool);
    
    // Create a solver record with the requisite field values
    Record solvepar(solveparDesc);
    solvepar.define ("table", table);
    solvepar.define ("append", append);
    solvepar.define ("t",DBL_MAX);        // no time-dep, for the moment
    solvepar.define ("degree", degree);
    solvepar.define ("visnorm", visnorm);
    solvepar.define ("solnorm", bpnorm);
    solvepar.define ("maskcenter", maskcenter);
    solvepar.define ("maskedge", maskedge);
    solvepar.define ("refant", refant);


    //    solvepar.define ("t", t);
    //    solvepar.define ("preavg", preavg);
    //    solvepar.define ("phaseonly", phaseonly);


    return setsolve("BPOLY",solvepar);

}

bool Calibrater::setsolvebandpoly(const std::string& table,
				  const bool& append,
				  const std::string& solint,
				  const std::string& combine,
				  const Vector<int>& degree,
				  const bool& visnorm,
				  const bool& solnorm,
				  const int& maskcenter,
				  const float& maskedge,
				  const std::string& refant) {

  logSink() << LogOrigin("Calibrater","setsolvebandpoly") << LogIO::NORMAL3;

  // TBD: support solution interval!

    // Create a record description containing the solver parameters
    RecordDesc solveparDesc;
    solveparDesc.addField ("table", TpString);
    solveparDesc.addField ("append", TpBool);
    solveparDesc.addField ("solint", TpString);
    solveparDesc.addField ("combine", TpString);
    solveparDesc.addField ("degree", TpArrayInt);
    solveparDesc.addField ("visnorm", TpBool);
    solveparDesc.addField ("solnorm", TpBool);
    solveparDesc.addField ("maskcenter", TpInt);
    solveparDesc.addField ("maskedge", TpFloat);
    solveparDesc.addField ("refant", TpInt);

    //    solveparDesc.addField ("preavg", TpDouble);
    //    solveparDesc.addField ("phaseonly", TpBool);
    
    // Create a solver record with the requisite field values
    Record solvepar(solveparDesc);
    solvepar.define ("table", table);
    solvepar.define ("append", append);
    solvepar.define ("solint",solint);
    std::string upcomb=combine;
    casacore::ToUpperCaseInPlace(upcomb);
    solvepar.define ("combine",combine);
    solvepar.define ("degree", degree);
    solvepar.define ("visnorm", visnorm);
    solvepar.define ("solnorm", solnorm);
    solvepar.define ("maskcenter", maskcenter);
    solvepar.define ("maskedge", maskedge);
    solvepar.define ("refant", getRefantIdx(refant));


    //    solvepar.define ("t", t);
    //    solvepar.define ("preavg", preavg);
    //    solvepar.define ("phaseonly", phaseonly);


    return setsolve("BPOLY",solvepar);

}

bool Calibrater::setsolvegainspline(const std::string& table,
				    const bool& append,
				    const std::string& mode,
				    const double& splinetime,
				    const double& preavg,
				    const int& refant,
				    const int& numpoint,
				    const double& phasewrap) {
  
  logSink() << LogOrigin("Calibrater","setsolvegainspline") << LogIO::NORMAL3;

  // Create a record description containing the solver parameters
  RecordDesc solveparDesc;
  solveparDesc.addField ("table", TpString);
  solveparDesc.addField ("append", TpBool);
  solveparDesc.addField ("mode", TpString);
  solveparDesc.addField ("splinetime", TpDouble);
  solveparDesc.addField ("preavg", TpDouble);
  solveparDesc.addField ("refant", TpInt);
  solveparDesc.addField ("numpoint", TpInt);
  solveparDesc.addField ("phasewrap", TpDouble);
  
  // Create a solver record with the requisite field values
  Record solvepar(solveparDesc);
  solvepar.define ("table", table);
  solvepar.define ("append", append);
  std::string upMode=mode;
  casacore::ToUpperCaseInPlace(upMode);
  solvepar.define ("mode", upMode);
  solvepar.define ("splinetime",splinetime);
  solvepar.define ("preavg", preavg);
  solvepar.define ("refant", refant);
  solvepar.define ("numpoint",numpoint);
  solvepar.define ("phasewrap",phasewrap);
  
  return setsolve("GSPLINE",solvepar);
  
}

bool Calibrater::setsolvegainspline(const std::string& table,
				    const bool&   append,
				    const std::string& apmode,
				    const double& splinetime,
				    const double& preavg,
				    const int&    numpoint,
				    const double& phasewrap,
				    const std::string& refant) {
  
  logSink() << LogOrigin("Calibrater","setsolvegainspline") << LogIO::NORMAL3;

  // Create a record description containing the solver parameters
  RecordDesc solveparDesc;
  solveparDesc.addField ("table", TpString);
  solveparDesc.addField ("append", TpBool);
  solveparDesc.addField ("apmode", TpString);
  solveparDesc.addField ("splinetime", TpDouble);
  solveparDesc.addField ("preavg", TpDouble);
  solveparDesc.addField ("refant", TpInt);
  solveparDesc.addField ("numpoint", TpInt);
  solveparDesc.addField ("phasewrap", TpDouble);
  
  // Create a solver record with the requisite field values
  Record solvepar(solveparDesc);
  solvepar.define ("table", table);
  solvepar.define ("append", append);
  std::string upMode=apmode;
  casacore::ToUpperCaseInPlace(upMode);
  solvepar.define ("apmode", upMode);
  solvepar.define ("splinetime",splinetime);
  solvepar.define ("preavg", preavg);
  solvepar.define ("refant", getRefantIdx(refant));
  solvepar.define ("numpoint",numpoint);
  solvepar.define ("phasewrap",phasewrap);
  
  return setsolve("GSPLINE",solvepar);
  
}

bool Calibrater::setsolve (const std::string& type,
			   const Record& solvepar) {

  // Attempt to create the solvable object
  SolvableVisCal *svc(NULL);
  try {

    if(!ok()) 
      throw(AipsError("Calibrater not prepared for setsolve."));

    std::string upType = type;
    casacore::ToUpperCaseInPlace(upType);

    // Clean out any old solve that was lying around
    unsetsolve();

    logSink() << LogIO::NORMAL 
	      << "Arranging to SOLVE:"
	      << LogIO::POST;

    // Create the new SolvableVisCal
    svc = createSolvableVisCal(upType,*vs_p);
    svc->setSolve(solvepar);
    
    logSink() << LogIO::NORMAL << ".   "
	      << svc->solveinfo()
	      << LogIO::POST;

    // Creation apparently successful, keep it
    svc_p=svc;
    svc=NULL;

    return true;

  } catch (AipsError x) {
    logSink() << LogIO::SEVERE << "Caught exception: " << x.getMesg() 
	      << LogIO::POST;
    unsetsolve();
    if (svc) delete svc;
    throw(AipsError("Error in Calibrater::setsolve."));
    return false;
  } 
  return false;
}

bool Calibrater::state() {

  logSink() << LogOrigin("Calibrater","state") << LogIO::NORMAL3;

  applystate();
  solvestate();

  return true;

}

bool Calibrater::applystate() {


  //  logSink() << LogOrigin("Calibrater","applystate") << LogIO::NORMAL;

  logSink() << LogIO::NORMAL 
	    << "The following calibration terms are arranged for apply:"
	    << LogIO::POST;

  int napp(vc_p.nelements());
  if (napp>0)
    for (int iapp=0;iapp<napp;++iapp)
      logSink() << LogIO::NORMAL << ".   "
		<< vc_p[iapp]->applyinfo()
		<< LogIO::POST;
  else
    logSink() << LogIO::NORMAL << ".   "
	      << "(None)"
	      << LogIO::POST;

  return true;

}


bool Calibrater::solvestate() {

  //  logSink() << LogOrigin("Calibrater","solvestate") << LogIO::NORMAL;

  logSink() << LogIO::NORMAL 
	    << "The following calibration term is arranged for solve:"
	    << LogIO::POST;

  if (svc_p)
    logSink() << LogIO::NORMAL << ".   "
	      << svc_p->solveinfo()
	      << LogIO::POST;
  else
    logSink()  << LogIO::NORMAL << ".   "
	      << "(None)"
	      << LogIO::POST;

  return true;
}


bool Calibrater::cleanup() {

  //  logSink() << LogOrigin("Calibrater","cleanup") << LogIO::NORMAL;

  // Delete the VisCals
  reset();

  // Delete chanmask
  initChanMask();

  // Delete derived dataset stuff
  if(vs_p) delete vs_p; vs_p=0;
  if(mssel_p) delete mssel_p; mssel_p=0;

  // Delete the current VisEquation
  if(ve_p) delete ve_p; ve_p=0;

  return true;

}

bool Calibrater::reset(const bool& apply, const bool& solve) {

  //  logSink() << LogOrigin("Calibrater","reset") << LogIO::NORMAL;

  // Delete the VisCal apply list
  if (apply && vs_p) 
    unsetapply();

  // Delete the VisCal solve object
  if (solve)
    unsetsolve();
        
  return true;
}

// Delete all (default) or one VisCal in apply list
bool Calibrater::unsetapply(const int& which) {

  //  logSink() << LogOrigin("Calibrater","unsetapply") << LogIO::NORMAL;
  
  try {
    if (which<0) {
      for (unsigned int i=0;i<vc_p.nelements();i++)
	if (vc_p[i]) delete vc_p[i];
      vc_p.resize(0,true);
    } else {
      if (vc_p[which]) delete vc_p[which];
      vc_p.remove(which);
    }
    
    // Maintain size/sort of apply list
    if(ve_p) ve_p->setapply(vc_p);

    return true;
  } catch (AipsError x) {
    logSink() << LogIO::SEVERE << "Caught exception: " << x.getMesg() 
	      << LogIO::POST;
    throw(AipsError("Error in Calibrater::unsetapply."));

    return false;
  }
  return false;
}

  // Delete solve VisCal
bool Calibrater::unsetsolve() {

  //  logSink() << LogOrigin("Calibrater","unsetsolve") << LogIO::NORMAL;

  try {
    if (svc_p) delete svc_p;
    svc_p=NULL;
    
    if(ve_p) ve_p->setsolve(*svc_p);

    return true;

  } catch (AipsError x) {
    logSink() << LogIO::SEVERE << "Caught exception: " << x.getMesg() 
	      << LogIO::POST;
    throw(AipsError("Error in Calibrater::unsetsolve."));
    return false;
  }
  return false;
}


bool Calibrater::correct() {
  
  logSink() << LogOrigin("Calibrater","correct") << LogIO::NORMAL;
  
  bool retval = true;

  try {

    if (!ok())
      throw(AipsError("Calibrater not prepared for correct!"));

    // Nominally, we write out to the CORRECTED_DATA, unless absent
    VisibilityIterator::DataColumn whichOutCol(VisibilityIterator::Corrected);
    if (!scrOk_p)
      // read from and write to DATA column (no going back!)
      whichOutCol = VisibilityIterator::Observed;

    // Ensure apply list non-zero and properly sorted
    ve_p->setapply(vc_p);

    // Report the types that will be applied
    applystate();

    // Arrange for iteration over data
    Block<int> columns;
    // include scan iteration
    columns.resize(5);
    columns[0]=MS::ARRAY_ID;
    columns[1]=MS::SCAN_NUMBER;
    columns[2]=MS::FIELD_ID;
    columns[3]=MS::DATA_DESC_ID;
    columns[4]=MS::TIME;
    vs_p->resetVisIter(columns,0.0);
    VisIter& vi(vs_p->iter());
    VisBuffer vb(vi);
    
    // Pass each timestamp (VisBuffer) to VisEquation for correction
    bool calwt(calWt());
    Vector<bool> uncalspw(vi.numberSpw());	// Used to accumulate error messages
    uncalspw.set(false);		        // instead of bombing the user
						// in a loop.
    for (vi.originChunks(); vi.moreChunks(); vi.nextChunk()) {
      unsigned int spw = vi.spectralWindow();
      //      Vector<Int> scans;
      //      vi.scan(scans);
      //      cout << " scan = " << scans(0)
      //	   << " spw = " << vi.spectralWindow() 
      //	   << " fld = " << vi.fieldId() 
      //	   << endl;

      // Only proceed if spw can be calibrated
      if (ve_p->spwOK(spw)) {
	for (vi.origin(); vi.more(); vi++) {
	  
	  // If we are going to update the weights, reset them first
	  // TBD: move this to VisEquation::correct?
	  if (calwt) vb.resetWeightMat();
	  
	  ve_p->correct(vb);    // throws exception if nothing to apply
	  vi.setVis(vb.visCube(),whichOutCol);
	  vi.setFlag(vb.flag());
	  
	  // Write out weight col, if it has changed
	  if (calwt) vi.setWeightMat(vb.weightMat()); 
	}
      }
      else
	uncalspw[spw] = true;      
    }
    // Flush to disk
    vs_p->flush();

    // Now that we're out of the loop, summarize any errors.
    retval = summarize_uncalspws(uncalspw, "correct");
  }
  catch (AipsError x) {
    logSink() << LogIO::SEVERE << "Caught exception: " << x.getMesg() 
	      << LogIO::POST;

    logSink() << "Resetting all calibration application settings." << LogIO::POST;
    unsetapply();

    throw(AipsError("Error in Calibrater::correct."));
    retval = false;         // Not that it ever gets here...
  } 
  return retval;
}

bool Calibrater::corrupt() {
  
  logSink() << LogOrigin("Calibrater","corrupt") << LogIO::NORMAL;
  bool retval = true;

  try {

    if (!ok())
      throw(AipsError("Calibrater not prepared for corrupt!"));

    // Nominally, we write out to the MODEL_DATA, unless absent
    VisibilityIterator::DataColumn whichOutCol(VisibilityIterator::Model);
    if (!scrOk_p)
      // write to DATA column (no going back!)
      // NB: this depends on overide by AMueller::corrupt below!!
      whichOutCol = VisibilityIterator::Observed;

    // Ensure apply list non-zero and properly sorted
    ve_p->setapply(vc_p);

    // Report the types that will be applied
    applystate();

    // Arrange for iteration over data
    Block<int> columns;
    // include scan iteration
    columns.resize(5);
    columns[0]=MS::ARRAY_ID;
    columns[1]=MS::SCAN_NUMBER;
    columns[2]=MS::FIELD_ID;
    columns[3]=MS::DATA_DESC_ID;
    columns[4]=MS::TIME;
    vs_p->resetVisIter(columns,0.0);
    VisIter& vi(vs_p->iter());
    VisBuffer vb(vi);
    
    // Pass each timestamp (VisBuffer) to VisEquation for corruption.
    Vector<bool> uncalspw(vi.numberSpw());	// Used to accumulate error messages
    uncalspw.set(false);		        // instead of bombing the user
						// in a loop.
    for (vi.originChunks(); vi.moreChunks(); vi.nextChunk()) {
      int spw = vi.spectralWindow();

      // Only proceed if spw can be calibrated
      if (ve_p->spwOK(spw)) {

	for (vi.origin(); vi.more(); vi++) {
	  
	  // Corrupt the MODEL_DATA
	  //  (note we are not treating weights and flags)
	  ve_p->corrupt(vb);    // throws exception if nothing to apply
	  vi.setVis(vb.modelVisCube(),whichOutCol);

	}
      }
      else 
	uncalspw[spw] = true;
    }
    // Flush to disk
    vs_p->flush();

    // Now that we're out of the loop, summarize any errors.
    retval = summarize_uncalspws(uncalspw, "corrupt");
  }
  catch (AipsError x) {
    logSink() << LogIO::SEVERE << "Caught exception: " << x.getMesg() 
	      << LogIO::POST;

    logSink() << "Resetting all calibration application settings." << LogIO::POST;
    unsetapply();

    throw(AipsError("Error in Calibrater::corrupt."));
    retval = false;  // Not that it ever gets here...
  } 
  return retval;
}

bool Calibrater::summarize_uncalspws(const Vector<bool>& uncalspw,
				     const std::string& origin)
{
  bool hadprob = false;
  unsigned int totNspw = uncalspw.nelements();

  for(unsigned int i = 0; i < totNspw; ++i){
    if(uncalspw[i]){
      hadprob = true;
      break;
    }
  }
  if(hadprob){
    logSink() << LogIO::WARN
	      << "Spectral window(s) ";
    for(unsigned int i = 0; i < totNspw; ++i){
      if(uncalspw[i]){
	logSink() << i << ", ";
      }
    }
    logSink() << "\n  are not calibrated and could not be " << origin << "ed!"
	      << LogIO::POST;
  }
  return !hadprob;
}

bool Calibrater::solve() {

  logSink() << LogOrigin("Calibrater","solve") << LogIO::NORMAL3;

  try {

    if (!ok()) 
      throw(AipsError("Calibrater not prepared for solve."));

    // Handle nothing-to-solve-for case
    if (!svc_p)
      throw(AipsError("Please run setsolve before attempting to solve."));

    // Handle specified caltable
    if (false && svc_p) {
      
      /*      
      cout << "name: " << svc_p->calTableName() << endl;
      cout << boolalpha;
      cout << "append?   " << svc_p->append() << endl;
      cout << "opened?   " << Table::isOpened(svc_p->calTableName()) << endl;
      cout << "readable? " << Table::isReadable(svc_p->calTableName()) << endl;
      cout << "writable? " << Table::isWritable(svc_p->calTableName()) << endl;
      cout << "canDelete? " << Table::canDeleteTable(svc_p->calTableName(),True) << endl;
      */


      // If we are not appending, and the cal table exists,
      //   then it better be deletable
      if (!svc_p->append() &&
	  Table::isReadable(svc_p->calTableName()) &&
	  !TableUtil::canDeleteTable(svc_p->calTableName()) ) {
	//cout << "Table CAN'T be deleted!!!!!" << endl;
	
	throw(AipsError("Specified caltable ("+svc_p->calTableName()+") exists and\n cannot be replaced because it appears to be open somewhere."));
      }
    }

    // Arrange VisEquation for solve
    ve_p->setsolve(*svc_p);

    // Ensure apply list properly sorted w.r.t. solvable term
    ve_p->setapply(vc_p);

    // Report what is being applied and solved-for
    applystate();
    solvestate();


    // Report correct/corrupt apply order
    //    ve_p->state();

    // Set the channel mask
    svc_p->setChanMask(chanmask_);

    // Generally use standard solver
    if (svc_p->useGenericGatherForSolve())
      genericGatherAndSolve();   // using VisBuffGroupAcc
    else {
      //cout << "Fully self-directed data gather and solve" << endl;
      // Fully self-directed data gather and solve
      svc_p->selfGatherAndSolve(*vs_p,*ve_p);
    }

    svc_p->clearChanMask();

  } catch (AipsError x) {
    logSink() << LogIO::SEVERE << "Caught exception: " << x.getMesg() << LogIO::POST;

    logSink() << "Reseting entire solve/apply state." << LogIO::POST;
    reset();

    throw(AipsError("Error in Calibrater::solve."));
    return false;
  } 

  return true;

}

bool Calibrater::genericGatherAndSolve() {

  //cout << "Generic gather and solve." << endl;

  // Create the solver
  VisCalSolver vcs;
  
   // Inform logger/history
  logSink() << "Solving for " << svc_p->typeName()
	    << LogIO::POST;
  
  // Initialize the svc according to current VisSet
  //  (this counts intervals, sizes CalSet)
  Vector<int> nChunkPerSol;
  int nSol = svc_p->sizeUpSolve(*vs_p,nChunkPerSol);

  // The iterator, VisBuffer
  VisIter& vi(vs_p->iter());
  VisBuffer vb(vi);
  
  Vector<int> slotidx(vs_p->numberSpw(),-1);

  int nGood(0);
  vi.originChunks();
  for (int isol=0;isol<nSol && vi.moreChunks();++isol) {

    // Arrange to accumulate 
    //    VisBuffAccumulator vba(vs_p->numberAnt(),svc_p->preavg(),False); 
    VisBuffGroupAcc vbga(vs_p->numberAnt(),vs_p->numberSpw(),vs_p->numberFld(),svc_p->preavg()); 
    
    for (int ichunk=0;ichunk<nChunkPerSol(isol);++ichunk) {
    
      // Current _chunk_'s spw
      int spw(vi.spectralWindow());
    
      // Abort if we encounter a spw for which a priori cal not available
      if (!ve_p->spwOK(spw)) 
	throw(AipsError("Pre-applied calibration not available for at least 1 spw. Check spw selection carefully."));

      // Collapse each timestamp in this chunk according to VisEq
      //  with calibration and averaging
      for (vi.origin(); vi.more(); vi++) {
	
	// Force read of the field Id
	vb.fieldId();

	// Apply the channel mask (~no-op, if unnecessary)
	svc_p->applyChanMask(vb);


	// This forces the data/model/wt I/O, and applies
	//   any prior calibrations
	ve_p->collapse(vb);
	
	// If permitted/required by solvable component, normalize
	if (svc_p->normalizable()) 
	  vb.normalize();

	// If this solve not freqdep, and channels not averaged yet, do so
	if (!svc_p->freqDepMat() && vb.nChannel()>1)
	  vb.freqAveCubes();
	







	// Accumulate collapsed vb in a time average
	//  (only if the vb contains any unflagged data)
	if (nfalse(vb.flag())>0)
	  vbga.accumulate(vb);

      }
      // Advance the VisIter, if possible
      if (vi.moreChunks()) vi.nextChunk();

    }
    
    // Finalize the averged VisBuffer
    vbga.finalizeAverage();

    // Establish meta-data for this interval
    //  (some of this may be used _during_ solve)
    //  (this sets currSpw() in the SVC)
    bool vbOk=(vbga.nBuf()>0 && svc_p->syncSolveMeta(vbga));


    if (vbOk) {


      // Use spw of first VB in vbga
      // TBD: (currSpw==thisSpw) here??  (I.e., use svc_p->currSpw()?  currSpw is prot!)
      int thisSpw=svc_p->spwMap()(vbga(0).spectralWindow());
      slotidx(thisSpw)++;
      
      // Make data amp- or phase-only, if needed
      vbga.enforceAPonData(svc_p->apmode());
      
      // Select on correlation via weights, according to the svc
      vbga.enforceSolveCorrWeights(svc_p->phandonly());

      if (svc_p->useGenericSolveOne()) {
	// generic individual solve

	//cout << "Generic individual solve: isol=" << isol << endl;

	// First guess
	svc_p->guessPar(vbga(0));
	
	// Solve for each parameter channel (in curr Spw)
	
	// (NB: force const version of nChanPar()  [why?])
	//	for (Int ich=0;ich<((const SolvableVisCal*)svc_p)->nChanPar();++ich) {
	bool totalGoodSol(false);
	for (int ich=((const SolvableVisCal*)svc_p)->nChanPar()-1;ich>-1;--ich) {
	  // for (Int ich=0;ich<((const SolvableVisCal*)svc_p)->nChanPar();++ich) {
	  
	  // If pars chan-dep, SVC mechanisms for only one channel at a time
	  svc_p->markTimer();
	  svc_p->focusChan()=ich;
	  
	  // Pass VE, SVC, VB to solver
	  bool goodSoln=vcs.solve(*ve_p,*svc_p,vbga);
	  
	  // If good... 
	  if (goodSoln) {
	    totalGoodSol=true;
	    
	    svc_p->formSolveSNR();
	    svc_p->applySNRThreshold();
	    
	    // ..and file this solution in the correct slot
	    svc_p->keep(slotidx(thisSpw));
	    int n=svc_p->nSlots(thisSpw);
	    svc_p->printActivity(n,slotidx(thisSpw),vi.fieldId(),thisSpw,nGood);	      
	    
	  }
	  else 
	    // report where this failure occured
	    svc_p->currMetaNote();
	  
	} // parameter channels
	
	// Count good solutions.
	if (totalGoodSol)	nGood++;
	
      }
      else {
	//cout << "Self-directed individual solve: isol=" << isol << endl;
	// self-directed individual solve
	// TBD: selfSolveOne should return T/F for "good"
	svc_p->selfSolveOne(vbga);

	// File this solution in the correct slot of the CalSet
	svc_p->keep(slotidx(thisSpw));

	nGood++;
      } 

    } // vbOK

  } // isol

  logSink() << "  Found good " 
	    << svc_p->typeName() << " solutions in "
	    << nGood << " slots."
	    << LogIO::POST;
  
  // Store whole of result in a caltable
  if (nGood==0) {
    logSink() << "No output calibration table written."
	      << LogIO::POST;
  }
  else {

    // TBD: Remove BPOLY specificity here
    if (svc_p->typeName()!="BPOLY") {
      // Do global post-solve tinkering (e.g., phase-only, normalization, etc.)
      svc_p->globalPostSolveTinker();
      
      // write the table
      svc_p->store();
    }
  }

  return true;

}
bool Calibrater::standardSolve2() {

  // Create the solver
  VisCalSolver vcs;
  
  // Inform logger/history
  logSink() << "Solving for " << svc_p->typeName()
	    << LogIO::POST;
  
  // Initialize the svc according to current VisSet
  //  (this counts intervals, sizes CalSet)
  Vector<int> nChunkPerSol;
  int nSol = svc_p->sizeUpSolve(*vs_p,nChunkPerSol);

  // The iterator, VisBuffer
  VisIter& vi(vs_p->iter());
  VisBuffer vb(vi);
  
  Vector<int> slotidx(vs_p->numberSpw(),-1);

  int nGood(0);
  vi.originChunks();
  for (int isol=0;isol<nSol && vi.moreChunks();++isol) {

    // Arrange to accumulate 
    VisBuffAccumulator vba(vs_p->numberAnt(),svc_p->preavg(),false);

    for (int ichunk=0;ichunk<nChunkPerSol(isol);++ichunk) {
    
      // Current _chunk_'s spw
      int spw(vi.spectralWindow());
    
      // Abort if we encounter a spw for which a priori cal not available
      if (!ve_p->spwOK(spw)) 
	throw(AipsError("Pre-applied calibration not available for at least 1 spw. Check spw selection carefully."));

      // Collapse each timestamp in this chunk according to VisEq
      //  with calibration and averaging
      for (vi.origin(); vi.more(); vi++) {
	
	// Force read of the field Id
	vb.fieldId();

	// This forces the data/model/wt I/O, and applies
	//   any prior calibrations
	ve_p->collapse(vb);
	
	// If permitted/required by solvable component, normalize
	if (svc_p->normalizable()) 
	  vb.normalize();
	
	// If this solve not freqdep, and channels not averaged yet, do so
	if (!svc_p->freqDepMat() && vb.nChannel()>1)
	  vb.freqAveCubes();

	// Accumulate collapsed vb in a time average
	vba.accumulate(vb);

      }
      // Advance the VisIter, if possible
      if (vi.moreChunks()) vi.nextChunk();

    }
    
    // Finalize the averged VisBuffer
    vba.finalizeAverage();

    // The VisBuffer to solve with
    VisBuffer& svb(vba.aveVisBuff()); 

    svc_p->enforceAPonData(svb);

    // Establish meta-data for this interval
    //  (some of this may be used _during_ solve)
    //  (this sets currSpw() in the SVC)
    bool vbOk=svc_p->syncSolveMeta(svb,-1);

    int thisSpw=svc_p->spwMap()(svb.spectralWindow());
    slotidx(thisSpw)++;

    if (vbOk) {

      svc_p->guessPar(svb);
      //      cout << "Guess = 0.3" << endl;
      //      svc_p->solveCPar()=Complex(0.3);
      //      svc_p->solveParOK()=True;
      
      // Solve for each parameter channel (in curr Spw)
      
      // (NB: force const version of nChanPar()  [why?])
      //	for (Int ich=0;ich<((const SolvableVisCal*)svc_p)->nChanPar();++ich) {
      bool totalGoodSol(false);
      for (int ich=((const SolvableVisCal*)svc_p)->nChanPar()-1;ich>-1;--ich) {

	// If pars chan-dep, SVC mechanisms for only one channel at a time
	svc_p->focusChan()=ich;

	// Pass VE, SVC, VB to solver
	bool goodSoln=vcs.solve(*ve_p,*svc_p,svb);

	// If good... 
	if (goodSoln) {
	  totalGoodSol=true;

	  svc_p->formSolveSNR();
	  svc_p->applySNRThreshold();

	  // ..and file this solution in the correct slot
	  svc_p->keep(slotidx(thisSpw));
	  
	}
	else 
	  // report where this failure occured
	  svc_p->currMetaNote();
	
      } // parameter channels

      // Cound good solutions.
      if (totalGoodSol)	nGood++;
      
    } // vbOK
    
  } // isol

  logSink() << "  Found good " 
	    << svc_p->typeName() << " solutions in "
	    << nGood << " slots."
	    << LogIO::POST;
  
  // Store whole of result in a caltable
  if (nGood==0)
    logSink() << "No output calibration table written."
	      << LogIO::POST;
  else {
    
    // Do global post-solve tinkering (e.g., phase-only, normalization, etc.)
    svc_p->globalPostSolveTinker();

    // write the table
    svc_p->store();
  }

  return true;

}

bool Calibrater::standardSolve() {
  
  // Create the solver
  VisCalSolver vcs;
  
  // Inform logger/history
  logSink() << "Solving for " << svc_p->typeName()
	    << LogIO::POST;
  
  // Arrange for iteration over data
  Block<int> columns;
  if (svc_p->interval()==0.0) {
    // include scan iteration
    columns.resize(5);
    columns[0]=MS::ARRAY_ID;
    columns[1]=MS::SCAN_NUMBER;
    columns[2]=MS::FIELD_ID;
    columns[3]=MS::DATA_DESC_ID;
    columns[4]=MS::TIME;
  } else {
    // avoid scan iteration
    columns.resize(4);
    columns[0]=MS::ARRAY_ID;
    columns[1]=MS::FIELD_ID;
    columns[2]=MS::DATA_DESC_ID;
    columns[3]=MS::TIME;
  }
  vs_p->resetVisIter(columns,svc_p->interval());
  VisIter& vi(vs_p->iter());
  VisBuffer vb(vi);

  // Initialize the svc according to current VisSet
  //  (this counts intervals, sizes CalSet)
  svc_p->initSolve(*vs_p);
  
  // Solve each solution interval (chunk)
  Vector<int> islot(vs_p->numberSpw(),0);
  int nGood(0);
  for (vi.originChunks(); vi.moreChunks(); vi.nextChunk()) {
    
    int spw(vi.spectralWindow());
    
    // Abort if we encounter a spw for which a priori cal not available
    if (!ve_p->spwOK(spw)) 
      throw(AipsError("Pre-applied calibration not available for at least 1 spw. Check spw selection carefully."));

    // Arrange to accumulate 
    VisBuffAccumulator vba(vs_p->numberAnt(),svc_p->preavg(),false);
    
    // Collapse each timestamp in this chunk according to VisEq
    //  with calibration and averaging
    for (vi.origin(); vi.more(); vi++) {

      // This forces the data/model/wt I/O, and applies
      //   any prior calibrations
      ve_p->collapse(vb);
      
      // If permitted/required by solvable component, normalize
      if (svc_p->normalizable()) 
	vb.normalize();

      // If this solve not freqdep, and channels not averaged yet, do so
      if (!svc_p->freqDepMat() && vb.nChannel()>1)
	vb.freqAveCubes();
      
      // Accumulate collapsed vb in a time average
      vba.accumulate(vb);
    }
    vba.finalizeAverage();
    
    // The VisBuffer to solve with
    VisBuffer& svb(vba.aveVisBuff()); 

    svc_p->enforceAPonData(svb);

    // Establish meta-data for this interval
    //  (some of this may be used _during_ solve)
    //  (this sets currSpw() in the SVC)
    //  (TBD: handle fieldId better)
    bool vbOk=svc_p->syncSolveMeta(svb,vi.fieldId());
    
    if (vbOk) {

      svc_p->guessPar(svb);
      //      cout << "Guess = 0.3" << endl;
      //      svc_p->solveCPar()=Complex(0.3);
      //      svc_p->solveParOK()=True;

      if (false) {
	for (int irow=0;irow<svb.nRow();++irow) {
	  if (!svb.flagRow()(irow)) {
	    cout << irow << " "
		 << svb.antenna1()(irow) << "-"
		 << svb.antenna2()(irow) << "  "
		 << amplitude(svb.visCube()(IPosition(3,0,0,irow),
					    IPosition(3,3,0,irow)).reform(IPosition(1,4))) << " "
		 << amplitude(svb.modelVisCube()(IPosition(3,0,0,irow),
						 IPosition(3,3,0,irow)).reform(IPosition(1,4))) << " "
		 << svb.weightMat()(IPosition(2,0,irow),
				    IPosition(2,3,irow)).reform(IPosition(1,4)) << " "
	      
	      
		 << endl;
	  }
	}
      }
    
      // Solve for each parameter channel (in curr Spw)
      
      // (NB: force const version of nChanPar()  [why?])
      //	for (Int ich=0;ich<((const SolvableVisCal*)svc_p)->nChanPar();++ich) {
      bool totalGoodSol(false);
      for (int ich=((const SolvableVisCal*)svc_p)->nChanPar()-1;ich>-1;--ich) {

	// If pars chan-dep, SVC mechanisms for only one channel at a time
	svc_p->focusChan()=ich;

	// Pass VE, SVC, VB to solver
	bool goodSoln=vcs.solve(*ve_p,*svc_p,svb);

	// If good... 
	if (goodSoln) {
	  totalGoodSol=true;
	  // ...consider referencing to refant...
	  //	  if (svc_p->refant()>-1)
	  //	    svc_p->reReference();

	  svc_p->formSolveSNR();
	  svc_p->applySNRThreshold();

	  // ..and file this solution in the correct slot
	  svc_p->keep(islot(spw));
	  
	}
	else 
	  // report where this failure occured
	  svc_p->currMetaNote();
	
      } // parameter channels

      // Cound good solutions.
      if (totalGoodSol)	nGood++;
      
    } // vbOK
    
    islot(spw)++;
    
  } // chunks


  logSink() << "  Found good " 
	    << svc_p->typeName() << " solutions in "
	    << nGood << " slots."
	    << LogIO::POST;
  
  // Store whole of result in a caltable
  if (nGood==0)
    logSink() << "No output calibration table written."
	      << LogIO::POST;
  else {
    
    // Do global post-solve tinkering (e.g., phase-only, normalization, etc.)
    svc_p->globalPostSolveTinker();

    // write the table
    svc_p->store();
  }

  return true;

}




Vector<double> Calibrater::modelfit(const int& niter,
				    const std::string& stype,
				    const Vector<double>& par,
				    const Vector<bool>& vary,
			            const std::string& file) {

 /*
  cout << "Calibrater::modelfit" << endl;
  cout << " niter = " << niter << endl;
  cout << " stype = " << stype << endl;
  cout << " par   = " << par << endl;
  cout << " vary  = " << vary << endl;
  cout << " file  = " << file << endl;
 */
  //  logSink() << LogOrigin("Calibrater","modelfit") << LogIO::NORMAL;
  
  try {
    if(!ok()) throw(AipsError("Calibrater not ok()"));

    // Construct UVMod with the VisSet
    UVMod uvmod(*vs_p);

    if (stype=="P")
      uvmod.setModel(ComponentType::POINT, par, vary);
    else if (stype=="G")
      uvmod.setModel(ComponentType::GAUSSIAN, par, vary);
    else if (stype=="D")
      uvmod.setModel(ComponentType::DISK, par, vary);
    else
      throw(AipsError("Unrecognized component type in Calibrater::modelfit."));
    
    // Run the fit
    uvmod.modelfit(niter,file);

    // Return the parameter vector
    return uvmod.par();

  } catch (AipsError x) {
    logSink() << LogIO::SEVERE << "Caught exception: " << x.getMesg() << LogIO::POST;
    throw(AipsError("Error in Calibrater::modelfit."));
    
    return Vector<double>();
  } 

}

void Calibrater::fluxscale(const std::string& infile,
			   const std::string& outfile,
			   const Vector<std::string>& refFields,
			   const Vector<int>& refSpwMap,
			   const Vector<std::string>& tranFields,
			   const bool& append,
			   Matrix<double>& fluxScaleFactor) {

  // TBD:  Permit more flexible matching on specified field names
  //  (Currently, exact matches are required.)

  logSink() << LogOrigin("Calibrater","fluxscale") << LogIO::NORMAL3;

  // Convert refFields/transFields to index lists
  Vector<int> refidx(0);
  Vector<int> tranidx(0);

  // Field name->index matcher
  MSFieldIndex msfldidx(ms_p->field());

  int nf;
  { 
    nf=refFields.nelements();
    if (nf>0) {
      refidx.resize(nf);
      for (int i=0;i<nf;++i) {
	Vector<int> idx=msfldidx.matchFieldName(refFields(i));
	if (idx.nelements()>0)
	  refidx(i)=idx(0);
	else
	  throw(AipsError("Reference field name matching error"));
      }
    }
  }

  { 
    nf=tranFields.nelements();
    if (nf>0) {
      tranidx.resize(nf);
      for (int i=0;i<nf;++i) {
	Vector<int> idx=msfldidx.matchFieldName(tranFields(i));
	if (idx.nelements()>0)
	  tranidx(i)=idx(0);
	else
	  throw(AipsError("Transfer field name matching error"));
      }
      
    }
  }

  // Call Vector<Int> version:
  fluxscale(infile,outfile,refidx,refSpwMap,tranidx,append,fluxScaleFactor);

}

void Calibrater::fluxscale(const std::string& infile,
			   const std::string& outfile,
			   const std::string& refFields,
			   const Vector<int>& refSpwMap,
			   const std::string& tranFields,
			   const bool& append,
			   Matrix<double>& fluxScaleFactor) {

  // TBD:  Permit more flexible matching on specified field names
  //  (Currently, exact matches are required.)

  logSink() << LogOrigin("Calibrater","fluxscale") << LogIO::NORMAL3;

  // Convert refFields/transFields to index lists
  Vector<int> refidx(0);
  Vector<int> tranidx(0);

  if (refFields.length()>0)
    refidx=getFieldIdx(refFields);
  else
    throw(AipsError("A reference field must be specified!"));

  if (tranFields.length()>0)
    tranidx=getFieldIdx(tranFields);

  // Call Vector<Int> version:
  fluxscale(infile,outfile,refidx,refSpwMap,tranidx,append,fluxScaleFactor);

}

void Calibrater::fluxscale(const std::string& infile,
			   const std::string& outfile,
			   const Vector<int>& refField,
			   const Vector<int>& refSpwMap,
			   const Vector<int>& tranField,
			   const bool& append,
			   Matrix<double>& fluxScaleFactor) {

  //  throw(AipsError("Method 'fluxscale' is temporarily disabled."));

  // TBD: write inputs to MSHistory
  logSink() << LogOrigin("Calibrater","fluxscale") << LogIO::NORMAL3;

  try {
    // If infile is Calibration table
    if (Table::isReadable(infile) && 
	TableUtil::tableInfo(infile).type()=="Calibration") {

      // get calibration type
      std::string caltype;
      caltype = TableUtil::tableInfo(infile).subType();
      logSink() << "Table " << infile 
		<< " is of type: "<< caltype 
		<< LogIO::POST;
      std::string message="Table "+infile+" is of type: "+caltype;
      MSHistoryHandler::addMessage(*ms_p, message, "calibrater", "", "calibrater::fluxscale()");
      
      // form selection
      std::string select="";
      // Selection is empty for case of no tran specification
      if (tranField.nelements()>0) {
	
	// All selected fields
	Vector<int> allflds = concatenateArray(refField,tranField);
	
	// Assemble TaQL
	ostringstream selectstr;
	selectstr << "FIELD_ID IN [";
	for (int iFld=0; iFld<allflds.shape(); iFld++) {
	  if (iFld>0) selectstr << ", ";
	  selectstr << allflds(iFld);
	}
	selectstr << "]";
	select=selectstr.str();
      }

      // Construct proper SVC object
      SolvableVisCal *fsvj_;
      if (caltype == "G Jones") {
	fsvj_ = createSolvableVisCal("G",*vs_p);
      } else if (caltype == "T Jones") {
	fsvj_ = createSolvableVisCal("T",*vs_p);
      } else {
	// Can't process other than G and T (add B?)
	ostringstream typeErr;
	typeErr << "Type " << caltype 
	       << " not supported in fluxscale.";

	throw(AipsError(typeErr.str()));
      }

      // fill table with selection
      RecordDesc applyparDesc;
      applyparDesc.addField ("table", TpString);
      applyparDesc.addField ("select", TpString);
      Record applypar(applyparDesc);
      applypar.define ("table", infile);
      applypar.define ("select", select);
      fsvj_->setApply(applypar);

      // Make fluxscale calculation
      Vector<std::string> fldnames(ROMSFieldColumns(ms_p->field()).name().getColumn());
      fsvj_->fluxscale(refField,tranField,refSpwMap,fldnames,fluxScaleFactor);
     
      // If no outfile specified, use infile (overwrite!)
      std::string out(outfile);
      if (out.length()==0)
	out = infile;

      // Store result
      if (append) {
	logSink() << "Appending result to " << out << LogIO::POST;
	std::string message="Appending result to "+out;
	MSHistoryHandler::addMessage(*ms_p, message, "calibrater", "", "calibrater::fluxscale()");
      } else {
	logSink() << "Storing result in " << out << LogIO::POST;
	std::string message="Storing result in "+out;
	MSHistoryHandler::addMessage(*ms_p, message, "calibrater", "", "calibrater::fluxscale()");
      }
      fsvj_->store(out,append);
      
      // Clean up
      delete fsvj_;

    } else {
      // Table not found/unreadable, or not Calibration
      ostringstream tabErr;
      tabErr << "File " << infile
	     << " does not exist or is not a Calibration Table.";

      throw(AipsError(tabErr.str()));

    }
  } catch (AipsError x) {

    logSink() << LogIO::SEVERE
	      << "Caught Exception: "
	      << x.getMesg()
	      << LogIO::POST;
    
    // Write to MS History table
    //    String message="Caught Exception: "+x.getMesg();
    //    MSHistoryHandler::addMessage(*ms_p, message, "calibrater", "", "calibrater::fluxscale()");

    throw(AipsError("Error in Calibrater::fluxscale."));

    return;

  }
  return;


}

void Calibrater::accumulate(const std::string& intab,
			    const std::string& incrtab,
			    const std::string& outtab,
			    const Vector<std::string>& fields,
			    const Vector<std::string>& calFields,
			    const std::string& interp,
			    const double& t,
			    const Vector<int>& spwmap) {

  logSink() << LogOrigin("Calibrater","accumulate") << LogIO::NORMAL3;

  // Convert refFields/transFields to index lists
  Vector<int> fldidx(0);
  Vector<int> cfldidx(0);

  // Field name->index matcher
  MSFieldIndex msfldidx(ms_p->field());

  int nfld;
  { 
    nfld=fields.nelements();
    if (nfld>0) {
      fldidx.resize(nfld);
      for (int i=0;i<nfld;++i) {
	Vector<int> idx=msfldidx.matchFieldName(fields(i));
	if (idx.nelements()>0)
	  fldidx(i)=idx(0);
	else
	  throw(AipsError("field name matching error"));
      }
    }
  }
  { 
    nfld=calFields.nelements();
    if (nfld>0) {
      cfldidx.resize(nfld);
      for (int i=0;i<nfld;++i) {
	Vector<int> idx=msfldidx.matchFieldName(calFields(i));
	if (idx.nelements()>0)
	  cfldidx(i)=idx(0);
	else
	  throw(AipsError("calfield name matching error"));
      }
      
    }
  }

  // Call Vector<Int> version
  accumulate(intab,incrtab,outtab,fldidx,cfldidx,interp,t,spwmap);

}

void Calibrater::accumulate(const std::string& intab,
			    const std::string& incrtab,
			    const std::string& outtab,
			    const std::string& fields,
			    const std::string& calFields,
			    const std::string& interp,
			    const double& t,
			    const Vector<int>& spwmap) {

  logSink() << LogOrigin("Calibrater","accumulate") << LogIO::NORMAL;

  // Convert refFields/transFields to index lists
  // These are empty vectors by default
  Vector<int> fldidx(0);
  Vector<int> cfldidx(0);

  if (fields.length()>0)
    fldidx=getFieldIdx(fields);

  if (calFields.length()>0)
    cfldidx=getFieldIdx(calFields);

  // Call Vector<Int> version
  accumulate(intab,incrtab,outtab,fldidx,cfldidx,interp,t,spwmap);

}

void Calibrater::accumulate(const std::string& intab,
			    const std::string& incrtab,
			    const std::string& outtab,
			    const Vector<int>& fields,
			    const Vector<int>& calFields,
			    const std::string& interp,
			    const double& t,
			    const Vector<int>& spwmap) {

  //  throw(AipsError("Method 'accumulate' is temporarily disabled."));
  
  //  logSink() << LogOrigin("Calibrater","accumulate") << LogIO::NORMAL;

  logSink() << "Beginning accumulate." << LogIO::POST;

  // SVJ objects:
  SolvableVisCal *incal_(NULL), *incrcal_(NULL);

  try {
    
  /*
    cout << "intab     = " << intab << endl;
    cout << "incrtab   = " << incrtab << endl;
    cout << "outtab    = " << outtab << endl;
    cout << "fields    = " << fields << endl;
    cout << "calFields = " << calFields << endl;
    cout << "interp    = " << interp << endl;
    cout << "t         = " << t << endl;
  */

    // Incremental table's type sets the type we are dealing with
    std::string caltype=calTableType(incrtab);

    // If no input cumulative timescale specified, then
    //   a valid input cumulative table must be specified
    if (t < 0.0) {

      std::string intype=calTableType(intab);

      if (intype!=caltype) {
      
	ostringstream typeErr;
	typeErr << "Table " << intab
		<< " is not the same type as "
		<< incrtab << " (" << caltype << ")";
	throw(AipsError(typeErr.str()));
      }
    }

    // At this point all is ok; we will:
    //  o fill from intab and accumulate to it (t<0), OR
    //  o create a new cumulative table from scratch (t>0)

    // If creating a new cumulative table, it must span the whole dataset,
    //   so reset data selection to whole MS, and setup iterator
    if (t>0.0) {
      selectvis();
      Block<int> columns;
      columns.resize(4);
      columns[0]=MS::ARRAY_ID;
      columns[1]=MS::TIME;
      columns[2]=MS::FIELD_ID;
      columns[3]=MS::DATA_DESC_ID;
      vs_p->resetVisIter(columns,t);
    }

    //	logSink() << "Table " << infile 
    //		  << " is of type: "<< caltype 
    //		  << LogIO::POST;

    incal_ = createSolvableVisCal(caltype,*vs_p);
    incrcal_ = createSolvableVisCal(caltype,*vs_p);
    
    // TBD: move to svj.setAccumulate?
    if ( !(incal_->accumulatable()) ) {
      ostringstream typeErr;
      typeErr << "Type " << caltype 
	      << " not yet supported in accumulate.";
      throw(AipsError(typeErr.str()));
    }

    // At this point, accumulation apparently supported,
    //   so continue...
    
    // initialize the cumulative solutions
    incal_->setAccumulate(*vs_p,intab,"",t,-1);
    
    // form selection on incr table
    std::string incrSel="";
    if (calFields.shape()>0) {
      
      // Assemble TaQL
      ostringstream selectstr;
      selectstr << "FIELD_ID IN [";
      for (int iFld=0; iFld<calFields.shape(); iFld++) {
	if (iFld>0) selectstr << ", ";
	selectstr << calFields(iFld);
      }
      selectstr << "]";
      incrSel=selectstr.str();
    }
    
    // fill incr table with selection
    logSink() << "Preparing to accumulate calibration from table: "
	      << incrtab
	      << LogIO::POST;

    // Set record format for calibration table application information
    RecordDesc applyparDesc;
    applyparDesc.addField ("t", TpDouble);
    applyparDesc.addField ("table", TpString);
    applyparDesc.addField ("select", TpString);
    applyparDesc.addField ("interp", TpString);
    applyparDesc.addField ("spwmap",TpArrayInt);
    
    // Create record with the requisite field values
    Record applypar(applyparDesc);
    applypar.define ("t", t);
    applypar.define ("table", incrtab);
    applypar.define ("select", incrSel);
    applypar.define ("interp", interp);
    applypar.define ("spwmap",spwmap);

    incrcal_->setApply(applypar);

    // All ready, now do the accumulation
    incal_->accumulate(incrcal_,fields);
    
    // ...and store the result
    logSink() << "Storing accumulated calibration in table: " 
	      << outtab
	      << LogIO::POST;

    if (outtab != "") 
      incal_->calTableName()=outtab;

    incal_->store();
    
    delete incal_;
    delete incrcal_;

    logSink() << "Finished accumulation." 
	      << LogIO::POST;

  } catch (AipsError x) {
    logSink() << LogIO::SEVERE
	      << "Caught Exception: "
	      << x.getMesg()
	      << LogIO::POST;

    if (incal_) delete incal_;
    if (incrcal_) delete incrcal_;
    
    throw(AipsError("Error in Calibrater::accumulate."));
    return;
  }
  return;

}

void Calibrater::specifycal(const std::string& type,
			    const std::string& caltable,
			    const std::string& time,
			    const std::string& spw,
			    const std::string& antenna,
			    const std::string& pol,
			    const Vector<double>& parameter) {

  logSink() << LogOrigin("Calibrater","specifycal") << LogIO::NORMAL;

  // SVJ objects:
  SolvableVisCal *cal_(NULL);

  try {
 			    
    // Set record format for calibration table application information
    RecordDesc specifyDesc;
    specifyDesc.addField ("caltable", TpString);
    specifyDesc.addField ("time", TpString);
    specifyDesc.addField ("spw", TpArrayInt);
    specifyDesc.addField ("antenna", TpArrayInt);
    specifyDesc.addField ("pol", TpString);
    specifyDesc.addField ("parameter", TpArrayDouble);
    specifyDesc.addField ("caltype",TpString);

    // Create record with the requisite field values
    Record specify(specifyDesc);
    specify.define ("caltable", caltable);
    specify.define ("time", time);
    if (spw=="*")
      specify.define ("spw",Vector<int>(1,-1));
    else
      specify.define ("spw",getSpwIdx(spw));
    if (antenna=="*")
      specify.define ("antenna",Vector<int>(1,-1) );
    else
      specify.define ("antenna",getAntIdx(antenna));
    specify.define ("pol",pol);
    specify.define ("parameter",parameter);
    specify.define ("caltype",type);

    // Now do it
    std::string utype=upcase(type);
    if (utype=="G" || (utype.find("AMP") != std::string::npos) || (utype.find("PH") != std::string::npos))
      cal_ = createSolvableVisCal("G",*vs_p);
    else if (utype=="K" || (utype.find("SBD") != std::string::npos) || (utype.find("DELAY") != std::string::npos))
      cal_ = createSolvableVisCal("K",*vs_p);
    else if ((utype.find("MBD") != std::string::npos))
      cal_ = createSolvableVisCal("KMBD",*vs_p);
    else if ((utype.find("ANTPOS") != std::string::npos))
      cal_ = createSolvableVisCal("KANTPOS",*vs_p);
    else if ((utype.find("TSYS") != std::string::npos))
      cal_ = createSolvableVisCal("TSYS",*vs_p);
    else if ((utype.find("EVLAGAIN") != std::string::npos))
      cal_ = createSolvableVisCal("EVLAGAIN",*vs_p);
    else
      throw(AipsError("Unrecognized caltype."));

    // set up for specification (set up the CalSet)
    cal_->setSpecify(specify);

    // fill with specified values
    cal_->specify(specify);

    // Store result
    cal_->store();

    delete cal_;

  } catch (AipsError x) {
    logSink() << LogIO::SEVERE
	      << "Caught Exception: "
	      << x.getMesg()
	      << LogIO::POST;

    if (cal_) delete cal_;
    
    throw(AipsError("Error in Calibrater::specifycal."));
    return;
  }
  return;

}


bool Calibrater::smooth(const std::string& infile,
			std::string& outfile,  // const Bool& append,
                        const std::string& smoothtype,
			const double& smoothtime,
                        const Vector<std::string>& fields)
{

  //  throw(AipsError("Method 'smooth' is temporarily disabled."));
  
  // TBD: support append?
  // TBD: spw selection?

  logSink() << LogOrigin("Calibrater","smooth") << LogIO::NORMAL;

  logSink() << "Beginning smoothing/interpolating method." << LogIO::POST;


  // A pointer to an SVC
  SolvableVisCal *svc(NULL);

  try {
    
    // Handle no in file 
    if (infile=="")
      throw(AipsError("Please specify an input calibration table."));

    // Handle bad smoothtype
    if (smoothtype!="mean" && smoothtype!="median")
      throw(AipsError("Unrecognized smooth type!"));

    // Handle bad smoothtime
    if (smoothtime<=0)
      throw(AipsError("Please specify a strictly positive smoothtime."));

    // Handle no outfile
    if (outfile=="") {
      outfile=infile;
      logSink() << "Will overwrite input file with smoothing result." 
		<< LogIO::POST;
    }


    svc = createSolvableVisCal(calTableType(infile),*vs_p);
    
    if (svc->smoothable()) {
      
      // Fill calibration table using setApply
      RecordDesc applyparDesc;
      applyparDesc.addField ("table", TpString);
      Record applypar(applyparDesc);
      applypar.define ("table", infile);
      svc->setApply(applypar);

      // Convert refFields/transFields to index lists
      Vector<int> fldidx(0);

      // Field name->index matcher
      MSFieldIndex msfldidx(ms_p->field());
      
      int nfld;
      { 
	nfld=fields.nelements();
	if (nfld>0) {
	  fldidx.resize(nfld);
	  for (int i=0;i<nfld;++i) {
	    Vector<int> idx=msfldidx.matchFieldName(fields(i));
	    if (idx.nelements()>0)
	      fldidx(i)=idx(0);
	    else
	      throw(AipsError("field name matching error"));
	  }
	}
      }

      // Delegate to SVC
      svc->smooth(fldidx,smoothtype,smoothtime);
      
      // Store the result on disk
      //    if (append) logSink() << "Appending result to " << outfile << LogIO::POST;
      //else 
      logSink() << "Storing result in " << outfile << LogIO::POST;
      
      
      if (outfile != "") 
	svc->calTableName()=outfile;
      svc->store();

      //TBD:      svc->store(outfile,append);
      
      // Clean up
      if (svc) delete svc; svc=NULL;
      
      // Apparently, it worked
      return true;

    }
    else
      throw(AipsError("This type does not support smoothing."));

  } catch (AipsError x) {
   
    logSink() << LogIO::SEVERE
	      << "Caught Exception: "
	      << x.getMesg()
	      << LogIO::POST;
    // Clean up
    if (svc) delete svc; svc=NULL;

    throw(AipsError("Error in Calibrater::smooth."));

    return false;
  }
  return false;
}

bool Calibrater::smooth(const std::string& infile,
			std::string& outfile,  // const Bool& append,
                        const std::string& smoothtype,
			const double& smoothtime,
                        const std::string& fields)
{

  //  throw(AipsError("Method 'smooth' is temporarily disabled."));
  
  // TBD: support append?
  // TBD: spw selection?

  logSink() << LogOrigin("Calibrater","smooth") << LogIO::NORMAL;

  logSink() << "Beginning smoothing/interpolating method." << LogIO::POST;


  // A pointer to an SVC
  SolvableVisCal *svc(NULL);

  try {
    
    // Handle no in file 
    if (infile=="")
      throw(AipsError("Please specify an input calibration table."));

    // Handle bad smoothtype
    if (smoothtype!="mean" && smoothtype!="median")
      throw(AipsError("Unrecognized smooth type!"));

    // Handle bad smoothtime
    if (smoothtime<=0)
      throw(AipsError("Please specify a strictly positive smoothtime."));

    // Handle no outfile
    if (outfile=="") {
      outfile=infile;
      logSink() << "Will overwrite input file with smoothing result." 
		<< LogIO::POST;
    }


    svc = createSolvableVisCal(calTableType(infile),*vs_p);
    
    if (svc->smoothable()) {
      
      // Fill calibration table using setApply
      RecordDesc applyparDesc;
      applyparDesc.addField ("table", TpString);
      Record applypar(applyparDesc);
      applypar.define ("table", infile);
      svc->setApply(applypar);

      // Convert refFields/transFields to index lists
      Vector<int> fldidx(0);
      if (fields.length()>0)
	fldidx=getFieldIdx(fields);

      // Delegate to SVC
      svc->smooth(fldidx,smoothtype,smoothtime);
      
      // Store the result on disk
      //    if (append) logSink() << "Appending result to " << outfile << LogIO::POST;
      //else 
      logSink() << "Storing result in " << outfile << LogIO::POST;
      
      
      if (outfile != "") 
	svc->calTableName()=outfile;
      svc->store();

      //TBD:      svc->store(outfile,append);
      
      // Clean up
      if (svc) delete svc; svc=NULL;
      
      // Apparently, it worked
      return true;

    }
    else
      throw(AipsError("This type does not support smoothing."));

  } catch (AipsError x) {
   
    logSink() << LogIO::SEVERE
	      << "Caught Exception: "
	      << x.getMesg()
	      << LogIO::POST;
    // Clean up
    if (svc) delete svc; svc=NULL;

    throw(AipsError("Error in Calibrater::smooth."));

    return false;
  }
  return false;
}


  // List a calibration table
bool Calibrater::listCal(const std::string& infile,
			 const std::string& field,
			 const std::string& antenna,
			 const std::string& spw,
			 const std::string& listfile,
             const int& pagerows) {
    
    SolvableVisCal *svc(NULL);
    logSink() << LogOrigin("Calibrater","listCal");
    
    try {
        
        // Trap (currently) unsupported types
        if (upcase(calTableType(infile))=="GSPLINE" ||
            upcase(calTableType(infile))=="BPOLY")
            throw(AipsError("GSPLINE and BPOLY tables cannot currently be listed."));
        
        // Get user's selected fields, ants
        Vector<int> ufldids=getFieldIdx(field);
        Vector<int> uantids=getAntIdx(antenna);
        
        std::string newSpw = spw;
        bool defaultSelect = false;
        if (spw.empty()) { // list all channels (default)
            defaultSelect = true;
            newSpw = "*"; 
            logSink() << LogIO::NORMAL1 << "Spws selected: ALL" << endl
                      << "Channels selected: ALL" << LogIO::POST;
        }
        // Get user's selected spw and channels
        Vector<int> uspwids=getSpwIdx(newSpw);
        Matrix<int> uchanids=getChanIdx(newSpw);
        if (!defaultSelect) {
            logSink() << LogIO::NORMAL1 << "Spw and Channel selection matrix: "
                      << endl << "Each rows shows: [ Spw , Start Chan , Stop Chan , Chan Step ]"
                      << endl << uchanids << LogIO::POST;
        }
        logSink() << LogIO::DEBUG2 
                  << "uspwids = "  << uspwids  << endl
                  << "uchanids = " << uchanids << LogIO::POST;
        
        // By default, do first spw, first chan
        if (uspwids.nelements()==0) {
            uchanids.resize(1,4);
            uchanids=0;
        } 
        
        // Set record format for calibration table application information
        RecordDesc applyparDesc;
        applyparDesc.addField ("table", TpString);
        
        // Create record with the requisite field values
        Record applypar(applyparDesc);
        applypar.define ("table", infile);
        
        // Generate the VisCal to be listed
        svc = createSolvableVisCal(calTableType(infile),*vs_p);  
        svc->setApply(applypar);       
        
        // list it
        svc->listCal(ufldids,uantids,uchanids,  //uchanids(0,0),uchanids(0,1),
                     listfile,pagerows);
        
        if (svc) delete svc; svc=NULL;
        
        return true;
        
    } catch (AipsError x) {
        
        logSink() << LogIO::SEVERE
                  << "Caught Exception: "
                  << x.getMesg()
                  << LogIO::POST;
        // Clean up
        if (svc) delete svc; svc=NULL;
        
        throw(AipsError("Error in Calibrater::listCal."));
        
        return false;
    }
    return false;
    
}

void Calibrater::selectChannel(const std::string& spw) {

  // Initialize the chanmask_
  initChanMask();

  Matrix<int> chansel = getChanIdx(spw);
  unsigned int nselspw=chansel.nrow();

  if (nselspw==0)
    logSink() << "Frequency selection: Selecting all channels in all spws." 
	      << LogIO::POST;
  else {

    logSink() << "Frequency selection: " << LogIO::POST;

    // Trap non-unit step (for now)
    if (ntrue(chansel.column(3)==1)!=nselspw) {
      logSink() << LogIO::WARN
		<< "Calibration does not support non-unit channel stepping; "
		<< "using step=1."
		<< LogIO::POST;
      chansel.column(3)=1;
    }

    int nspw=vs_p->numberSpw();
    Vector<int> nChan0;
    nChan0 = vs_p->numberChan();

    Vector<int> uspw(chansel.column(0));
    Vector<int> ustart(chansel.column(1));
    Vector<int> uend(chansel.column(2));

    Vector<int> start(nspw,INT_MAX);
    Vector<int> end(nspw,-INT_MAX);
    logSink() << LogIO::NORMAL;
    for (unsigned int i=0;i<nselspw;++i) {
      
      int& spw=uspw(i);

      // Initialize this spw mask, if necessary (def = masked)
      if (!chanmask_[spw])
        chanmask_[spw]=new Vector<bool>(nChan0(spw),true);

      // revise net start/end/nchan
      start(spw)=min(start(spw),ustart(i));
      end(spw)=max(end(spw),uend(i));
      int nchan=end(spw)-start(spw)+1;  // net inclusive nchan

      // User's 
      int step=chansel(i,3);
      int unchan=uend(i)-ustart(i)+1;
      
      // Update the mask (False = valid)
      (*chanmask_[spw])(Slice(ustart(i),unchan))=false;


      logSink() << ".  Spw " << spw << ":"
		<< ustart(i) << "~" << uend(i) 
		<< " (" << uend(i)-ustart(i)+1 << " channels,"
		<< " step by " << step << ")"
		<< endl;

  /*
      cout << i << " " << spw << " {" 
	   << start(spw) << " [" << ustart(i) << " " 
	   << uend(i) << "] " << end(spw) << "}" << endl;
      cout << "chanmask = ";
      for (Int j=0;j<nChan0(spw);++j) cout << (*chanmask_[spw])(j);
      cout << endl << endl;
  */
	
      // Call via VisSet (avoid call to VisIter::origin)
      vs_p->selectChannel(1,start(spw),nchan,step,spw,false);
	
    } // i
    logSink() << LogIO::POST;

  } // non-triv spw selection

  // For testing:
  if (false) {

    VisIter& vi(vs_p->iter());
    VisBuffer vb(vi);
    
    // Pass each timestamp (VisBuffer) to VisEquation for correction
    for (vi.originChunks(); vi.moreChunks(); vi.nextChunk()) {
      vi.origin();
      //      for (vi.origin(); vi.more(); vi++)
	cout << vb.spectralWindow() << " "
	     << vb.nChannel() << " "
	     << vb.channel() << " "
	     << vb.visCube().shape()
	     << endl;
    }
  }

}

void Calibrater::initChanMask() {

  for (unsigned int i=0;i<chanmask_.nelements();++i)
    if (chanmask_[i])
      delete chanmask_[i];
  if (vs_p) {
    chanmask_.resize(vs_p->numberSpw(),true);
    chanmask_=NULL;
  }
  else {
    //    throw(AipsError("Trouble sizing chanmask!"));
    // just don't support channel masking:
    chanmask_.resize(0,true);
  }

}

// Select on channel in the VisSet
void Calibrater::selectChannel(const std::string& mode,
			       const int& nchan,
			       const int& start, const int& step,
			       const MRadialVelocity& mStart,
			       const MRadialVelocity& mStep) {
  
  // Set data selection variables
  dataMode_p=mode;
  dataNchan_p=nchan;
  if (dataNchan_p<0) dataNchan_p=0; 
  dataStart_p=start;
  if (dataStart_p<0) dataNchan_p=0; 
  dataStep_p=step;
  if (dataStep_p<1) dataNchan_p=1; 
  
  mDataStart_p=mStart;
  mDataStep_p=mStep;
  
  // Select on frequency channel
  if(dataMode_p=="channel") {
    // *** this bit here is temporary till we unifomize data selection
    //Getting the selected SPWs
    ROMSMainColumns msc(*mssel_p);
    Vector<int> dataDescID = msc.dataDescId().getColumn();
    bool dum;
    Sort sort( dataDescID.getStorage(dum),sizeof(int) );
    sort.sortKey((unsigned int)0,TpInt);
    Vector<unsigned int> index,uniq;
    sort.sort(index,dataDescID.nelements());
    unsigned int nSpw = sort.unique(uniq,index);
    
    Vector<int> selectedSpw(nSpw);
    Vector<int> nChan(nSpw);
    for (unsigned int k=0; k < nSpw; ++k) {
      selectedSpw[k]=dataDescID[index[uniq[k]]];
      nChan[k]=vs_p->numberChan()(selectedSpw[k]);
      
    }
    if(dataNchan_p==0) dataNchan_p=vs_p->numberChan()(selectedSpw[0]);
    if(dataStart_p<0) {
      logSink() << LogIO::SEVERE << "Illegal start pixel = " 
		<< dataStart_p << LogIO::POST;
    }
    int end = int(dataStart_p) + int(dataNchan_p) * int(dataStep_p);
    for (unsigned int k=0; k < selectedSpw.nelements() ; ++k){
      if(end < 1 || end > nChan[k]) {
	logSink() << LogIO::SEVERE << "Illegal step pixel = " << dataStep_p
		  << " in Spw " << selectedSpw[k]
		  << LogIO::POST;
      }
      logSink() << "Selecting "<< dataNchan_p
		<< " channels, starting at visibility channel "
		<< dataStart_p  << " stepped by "
		<< dataStep_p << " in Spw " << selectedSpw[k] << LogIO::POST;
      
      // Set frequency channel selection for all spectral window id's
      int nch;
      //Vector<Int> nChan=vs_p->numberChan();
      //Int nSpw=vs_p->numberSpw();
      if (dataNchan_p==0) {
	nch=nChan(k);
      }else {
	nch=dataNchan_p;
      };
      vs_p->selectChannel(1,dataStart_p,nch,dataStep_p,selectedSpw[k]);
      
    }
  }
  // Select on velocity
  else if (dataMode_p=="velocity") {
    MVRadialVelocity mvStart(mDataStart_p.get("m/s"));
    MVRadialVelocity mvStep(mDataStep_p.get("m/s"));
    MRadialVelocity::Types
      vType((MRadialVelocity::Types)mDataStart_p.getRefPtr()->getType());
    logSink() << "Selecting "<< dataNchan_p
	      << " channels, starting at radio velocity " << mvStart
	      << " stepped by " << mvStep << ", reference frame is "
	      << MRadialVelocity::showType(vType) << LogIO::POST;
    vs_p->iter().selectVelocity(int(dataNchan_p), mvStart, mvStep,
				vType, MDoppler::RADIO);
  }
  
  // Select on optical velocity
  else if (dataMode_p=="opticalvelocity") {
    MVRadialVelocity mvStart(mDataStart_p.get("m/s"));
    MVRadialVelocity mvStep(mDataStep_p.get("m/s"));
    MRadialVelocity::Types
      vType((MRadialVelocity::Types)mDataStart_p.getRefPtr()->getType());
    logSink() << "Selecting "<< dataNchan_p
	      << " channels, starting at optical velocity " << mvStart
	      << " stepped by " << mvStep << ", reference frame is "
	      << MRadialVelocity::showType(vType) << LogIO::POST;
    vs_p->iter().selectVelocity(int(dataNchan_p), mvStart, mvStep,
				vType, MDoppler::OPTICAL);
  }
  
  
}


// Interpret refant *index*
int Calibrater::getRefantIdx(const std::string& refant) {
  int irefant(-1);
  if (refant.length()!=0) {
    MSSelection msselect;
    msselect.setAntennaExpr(refant);
    Vector<int> ant1list=msselect.getAntenna1List(mssel_p);
    irefant= max(ant1list);  // is this right?
  }
  return irefant;
}

// Interpret refant *index*
Vector<int> Calibrater::getAntIdx(const std::string& antenna) {

    MSSelection msselect;
    msselect.setAntennaExpr(antenna);
    return msselect.getAntenna1List(mssel_p);

}

// Interpret field indices (MSSelection)
Vector<int> Calibrater::getFieldIdx(const std::string& fields) {

  MSSelection mssel;
  mssel.setFieldExpr(fields);
  return mssel.getFieldList(mssel_p);

}

// Interpret spw indices (MSSelection)
Vector<int> Calibrater::getSpwIdx(const std::string& spws) {

  MSSelection mssel;
  mssel.setSpwExpr(spws);
  return mssel.getSpwList(mssel_p);

}

Matrix<int> Calibrater::getChanIdx(const std::string& spw) {

  MSSelection mssel;
  mssel.setSpwExpr(spw);

  return mssel.getChanList(mssel_p);

}


// Query apply types if we are calibrating the weights
bool Calibrater::calWt() {

  int napp(vc_p.nelements());
  // Return True as soon as we find a type which is cal'ing wts
  for (int iapp=0;iapp<napp;++iapp)
    if (vc_p[iapp] && vc_p[iapp]->calWt())
      return true;

  // None cal'd weights, so return False
  return false;

}

bool Calibrater::ok() {

  if(vs_p && ms_p && mssel_p && ve_p) {
    return true;
  }
  else {
    logSink() << "Calibrater is not yet initialized" << LogIO::POST;
    return false;
  }
}

void Calibrater::writeHistory(LogIO& os, bool cliCommand)
{
  if (!historytab_p.isNull()) {
    if (histLockCounter_p == 0) {
      historytab_p.lock(false);
    }
    ++histLockCounter_p;

    os.postLocally();
    if (cliCommand) {
      hist_p->cliCommand(os);
    } else {
      hist_p->addMessage(os);
    }

    if (histLockCounter_p == 1) {
      historytab_p.unlock();
    }
    if (histLockCounter_p > 0) {
      --histLockCounter_p;
    }
  } else {
    os << LogIO::SEVERE << "calibrater is not yet initialized" << LogIO::POST;
  }
}

} //# NAMESPACE CASACORE - END
