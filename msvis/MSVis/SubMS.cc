//# SubMS.cc 
//# Copyright (C) 1996-2007
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This library is free software; you can redistribute it and/or modify
//# it under the terms of the GNU General Public License as published by
//# the Free Software Foundation; either version 2 of the License, or
//# (at your option) any later version.
//#
//# This library is distributed in the hope that it will be useful,
//# but WITHOUT ANY WARRANTY; without even the implied warranty of
//# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//# GNU General Public License for more details.
//# 
//# You should have received a copy of the GNU General Public License
//# along with this library; if not, write to the Free Software
//# Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.
//#
//# Correspondence concerning AIPS++ should be addressed as follows:
//#        Internet email: aips2-request@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//# $Id$

// To make Timer reports in the inner loop of the simple copy,
// uncomment the following line:
//#define COPYTIMER

#include <msvis/MSVis/SubMS.h>
#include <casacore/casa/BasicSL/String.h>
#include <string>
#if defined(casacore)
#include <casacore/ms/MSSel/MSSelection.h>
#else
#include <casacore/ms/MSSel/MSSelection.h>
#endif
//#include <casacore/ms/MSSel/MSTimeGram.h>
//#include <casacore/tables/TaQL/ExprNode.h>
#include <casacore/tables/Tables/RefRows.h>
#include <casacore/ms/MeasurementSets/MSColumns.h>
#include <casacore/coordinates/Coordinates/CoordinateUtil.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Cube.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/ArrayOpsDiffShapes.h>
#include <casacore/casa/Arrays/ArrayLogical.h>
#include <casacore/casa/Arrays/ArrayUtil.h>
#include <casacore/casa/Arrays/IPosition.h>
#include <casacore/casa/Arrays/Slice.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/OS/File.h>
#include <casacore/casa/OS/HostInfo.h>

//#ifdef COPYTIMER
#include <casacore/casa/OS/Timer.h>
//#endif

#include <casacore/casa/Containers/Record.h>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/Utilities/GenSort.h>
#include <casacore/casa/System/AppInfo.h>
#include <casacore/casa/System/ProgressMeter.h>
#include <casacore/casa/Quanta/QuantumHolder.h>
#include <msvis/MSVis/VisSet.h>
#include <msvis/MSVis/VisBuffer.h>
#include <msvis/MSVis/VisChunkAverager.h>
#include <msvis/MSVis/VisIterator.h>
//#include <msvis/MSVis/VisibilityIterator.h>
#include <casacore/tables/DataMan/IncrementalStMan.h>
#include <casacore/tables/Tables/ScalarColumn.h>
#include <casacore/tables/Tables/ScaColDesc.h>
#include <casacore/tables/Tables/SetupNewTab.h>
#include <casacore/tables/DataMan/StandardStMan.h>
#include <casacore/tables/Tables/Table.h>
#include <casacore/tables/Tables/TableDesc.h>
#include <casacore/tables/Tables/TableInfo.h>
#include <casacore/tables/Tables/TableLock.h>
#include <casacore/tables/Tables/TableRecord.h>
#include <casacore/tables/Tables/TableCopy.h>
#include <casacore/tables/Tables/TableRow.h>
#include <casacore/tables/DataMan/TiledColumnStMan.h>
#include <casacore/tables/DataMan/TiledShapeStMan.h>
#include <casacore/tables/DataMan/TiledDataStMan.h>
#include <casacore/tables/DataMan/TiledStManAccessor.h>
#include <casacore/ms/MeasurementSets/MSTileLayout.h>
#include <casacore/scimath/Mathematics/InterpolateArray1D.h>
#include <casacore/scimath/Mathematics/FFTServer.h>
#include <casacore/casa/sstream.h>
#include <casacore/casa/iomanip.h>
#include <functional>
#include <map>
#include <set>
#include <casacore/measures/Measures/MeasTable.h>
#include <casacore/scimath/Mathematics/Smooth.h>
#include <casacore/casa/Quanta/MVTime.h>

namespace casacore {

//typedef ROVisibilityIterator ROVisIter;
//typedef VisibilityIterator VisIter;
  
  SubMS::SubMS(std::string& theMS, Table::TableOption option) :
    ms_p(MeasurementSet(theMS, option)),
    mssel_p(ms_p),
    msc_p(NULL),
    mscIn_p(NULL),
    keepShape_p(true),
    //    sameShape_p(True),
    antennaSel_p(false),
    timeBin_p(-1.0),
    scanString_p(""),
    uvrangeString_p(""),
    taqlString_p(""),
    timeRange_p(""),
    arrayExpr_p(""),
    combine_p("")
  {
  }
  
  SubMS::SubMS(MeasurementSet& ms) :
    ms_p(ms),
    mssel_p(ms_p),
    msc_p(NULL),
    mscIn_p(NULL),
    keepShape_p(true),
    //sameShape_p(True),
    antennaSel_p(false),
    timeBin_p(-1.0),
    scanString_p(""),
    uvrangeString_p(""),
    taqlString_p(""),
    timeRange_p(""),
    arrayExpr_p(""),
    combine_p("")
  {
  }
  
  SubMS::~SubMS()
  {
    if(!msOut_p.isNull())
      msOut_p.flush();

    delete msc_p;
    msc_p = NULL;
    
    delete mscIn_p;
    mscIn_p = NULL;

    msOut_p=MeasurementSet();

    // parseColumnNames unavoidably has a static String and Vector<MS::PredefinedColumns>.
    // Collapse them down to free most of that memory.
    parseColumnNames("None");

  }
  
  // This is the version used by split.
  bool SubMS::selectSpw(const std::string& spwstr, const Vector<int>& steps)
  {
    LogIO os(LogOrigin("SubMS", "selectSpw()"));

    MSSelection mssel;
    std::string myspwstr(spwstr == "" ? "*" : spwstr);

    mssel.setSpwExpr(myspwstr);

    widths_p = steps.copy();
    if(widths_p.nelements() < 1){
      widths_p.resize(1);
      widths_p[0] = 1;
    }
    else{
      for(unsigned int k = 0; k < widths_p.nelements(); ++k){
        if(widths_p[k] == 0){
          os << LogIO::WARN
             << "0 cannot be used for channel width...using 1 instead."
             << LogIO::POST;
          widths_p[k] = 1;
        }
      }
    }

    // Each row should have spw, start, stop, step
    // A single width is a default, but multiple widths should be used
    // literally.
    Matrix<int> chansel = mssel.getChanList(&ms_p, 1);

    if(chansel.nrow() > 0) {         // Use myspwstr if it selected anything...
      spw_p       = chansel.column(0);
      chanStart_p = chansel.column(1);
      nchan_p     = chansel.column(2);
      chanStep_p  = chansel.column(3);

      // A single width is a default, but multiple widths should be used
      // literally.
      if(widths_p.nelements() > 1 && widths_p.nelements() != spw_p.nelements()){
        os << LogIO::SEVERE
           << "Mismatch between the # of widths specified by width and the # of spws."
           << LogIO::POST;
        return false;
      }

      // Copy the default width to all spws.
      if(widths_p.nelements() < spw_p.nelements()){
        widths_p.resize(spw_p.nelements(), true);
        for(unsigned int k = 1; k < spw_p.nelements(); ++k)
          widths_p[k] = widths_p[0];
      }

      // SubMS uses a different meaning for nchan_p from MSSelection.  For
      // SubMS it is the # of output channels for each output spw.  For
      // MSSelection it is end input chan for each output spw.
      for(unsigned int k = 0; k < nchan_p.nelements(); ++k){
	if(chanStep_p[k] == 0)	// CAS-2224, triggered by spw='0:2'
	  chanStep_p[k] = 1;	// (as opposed to '0:2~2').
	
        if((nchan_p[k] + 1) % (chanStep_p[k] * widths_p[k]) != 0)
          os << LogIO::WARN
             << "The number of selected channels, " << nchan_p[k]
             << ", for spw " << spw_p[k] << " is not a multiple of the increment, "
             << chanStep_p[k] * widths_p[k] << ".\n"
             << "The reported width and frequency of the final channel may be"
             << "\noff by a fraction of a channel width.\n"
             << "(This is being worked on.)"
             << LogIO::POST;

        nchan_p[k] = 1 + (nchan_p[k] - chanStart_p[k]) / (chanStep_p[k] * widths_p[k]);
        if(nchan_p[k] < 1)
          nchan_p[k] = 1;
      }
    }
    else{                            // select everything and rely on widths.
      ROMSSpWindowColumns mySpwTab(ms_p.spectralWindow());
      unsigned int nspw = mySpwTab.nrow();
      
      spw_p.resize(nspw);
      indgen(spw_p);
      
      chanStart_p.resize(nspw);
      chanStep_p.resize(nspw);
      for(unsigned int k = 0; k < nspw; ++k){
        chanStart_p[k] = 0;
        chanStep_p[k]  = 1;
      }

      if(widths_p.nelements() != spw_p.nelements()){
        if(widths_p.nelements() == 1){
          widths_p.resize(spw_p.nelements(), true);
          for(unsigned int k = 1; k < spw_p.nelements(); ++k)
            widths_p[k] = widths_p[0];
	}
        else{
          os << LogIO::SEVERE
             << "Mismatch between the # of widths specified by width and the # of spws."
             << LogIO::POST;
          return false;
        }
      }

      nchan_p = mySpwTab.numChan().getColumn();
      for(unsigned int k = 0; k < nspw; ++k){
        if((nchan_p[k] + 1) % (chanStep_p[k] * widths_p[k]) != 0)
          os << LogIO::WARN
             << "The number of selected channels, " << nchan_p[k]
             << ", for spw " << spw_p[k] << " is not a multiple of the increment, "
             << chanStep_p[k] * widths_p[k] << ".\n"
             << "The reported width and frequency of the final channel may be"
             << "\noff by a fraction of a channel width.\n"
             << "(This is being worked on.)"
             << LogIO::POST;

        nchan_p[k] = 1 + (nchan_p[k] - 1) / widths_p[k];
      }
    }
    
    // Check for and filter out selected spws that aren't included in
    // DATA_DESCRIPTION.  (See CAS-1673 for an example.)
    ScalarColumn<int> spws_in_dd(ms_p.dataDescription(),
	     MSDataDescription::columnName(MSDataDescription::SPECTRAL_WINDOW_ID));
    std::set<int> uniqSpwsInDD;
    unsigned int nspwsInDD = spws_in_dd.nrow();
    for(unsigned int ddrow = 0; ddrow < nspwsInDD; ++ddrow)
      uniqSpwsInDD.insert(spws_in_dd(ddrow));
    std::set<int>::iterator ddend = uniqSpwsInDD.end();
    std::set<int> badSelSpwSlots;
    unsigned int nSelSpw = spw_p.nelements();
    for(unsigned int k = 0; k < nSelSpw; ++k){
      if(uniqSpwsInDD.find(spw_p[k]) == ddend){
        badSelSpwSlots.insert(k);
      }
    }
    unsigned int nbadSelSpwSlots = badSelSpwSlots.size();
    if(nbadSelSpwSlots > 0){
      os << LogIO::WARN << "Selected input spw(s)\n";
      for(std::set<int>::iterator bbit = badSelSpwSlots.begin();
          bbit != badSelSpwSlots.end(); ++bbit)
        os << spw_p[*bbit] << " ";
      os << "\nwere not found in DATA_DESCRIPTION and are being excluded."
         << LogIO::POST;

      unsigned int ngoodSelSpwSlots = nSelSpw - nbadSelSpwSlots;
      Vector<int> spwc(ngoodSelSpwSlots);
      Vector<int> chanStartc(ngoodSelSpwSlots);
      Vector<int> nchanc(ngoodSelSpwSlots);
      Vector<int> chanStepc(ngoodSelSpwSlots);
      std::set<int>::iterator bsend = badSelSpwSlots.end();
      
      unsigned int j = 0;
      for(unsigned int k = 0; k < nSelSpw; ++k){
        if(badSelSpwSlots.find(k) == bsend){
          spwc[j]       = spw_p[k];
          chanStartc[j] = chanStart_p[k];
          nchanc[j]     = nchan_p[k];
          chanStepc[j]  = chanStep_p[k];
          ++j;
        }
      }
      spw_p.resize(ngoodSelSpwSlots);
      spw_p = spwc;
      chanStart_p.resize(ngoodSelSpwSlots);
      chanStart_p = chanStartc;
      nchan_p.resize(ngoodSelSpwSlots);
      nchan_p = nchanc;
      chanStep_p.resize(ngoodSelSpwSlots);
      chanStep_p = chanStepc;
    }
    
    mssel.getChanSlices(chanSlices_p, &ms_p, 1);
    return true;
  }
  
  // This older version is used elsewhere.
  void SubMS::selectSpw(Vector<int> spw, Vector<int> nchan, Vector<int> start,
			Vector<int> step)
  {
    spw_p.resize();
    spw_p = spw;
    
    //check for default
    if(spw_p.nelements() == 1 && spw_p[0] < 0){
      spw_p.resize(ms_p.spectralWindow().nrow());
      indgen(spw_p);

      //no may be we have to redo the chan selection
      
      if (nchan.nelements() != spw_p.nelements()){
	nchan.resize(spw_p.nelements(), true);
	for(unsigned int k = 1; k < spw_p.nelements(); ++k){
	  nchan[k] = nchan[0];
	}
      }
      if (start.nelements() != spw_p.nelements()){
	start.resize(spw_p.nelements(), true);
	for(unsigned int k = 1; k < spw_p.nelements(); ++k){
	  start[k] = start[0];
	}
      }
      if (step.nelements() != spw_p.nelements()){
	step.resize(spw_p.nelements(), true);
	for(unsigned int k = 1; k < spw_p.nelements(); ++k){
	  step[k] = step[0];
	}
      }
    }
        
    nchan_p.resize();
    nchan_p = nchan;
    chanStart_p.resize();
    chanStart_p = start;
    chanStep_p.resize();
    chanStep_p = step;
    // check for defaults
    if(nchan_p[0]<=0 || (nchan_p.nelements() != spw_p.nelements())){
      nchan_p.resize(spw_p.nelements());
      ROMSSpWindowColumns mySpwTab(ms_p.spectralWindow());
      for (unsigned int k =0; k < spw_p.nelements(); ++k){
	if(nchan[0]<=0)
	  nchan_p[k]=mySpwTab.numChan()(spw_p[k]);
	else
	  nchan_p[k]=nchan[0];
      }
      chanStart_p.resize(spw_p.nelements());
      chanStep_p.resize(spw_p.nelements());
      if(chanStart_p.nelements() == start.nelements()){
	chanStart_p=start;
      }
      else{
	chanStart_p.set(start[0]);
      }
      if(chanStep_p.nelements() == step.nelements()){
	chanStep_p=step;
      }
      else{
	chanStep_p.set(step[0]);
      } 
    }    
  }

  // selectSpw must be called first because this uses spwRelabel_p!
  bool SubMS::selectCorrelations(const std::string& corrstr)
  {
    LogIO os(LogOrigin("SubMS", "selectCorrelations()"));
    MSSelection mssel;
    const bool areSelecting = corrstr != "" && corrstr != "*";

    if(areSelecting)
      mssel.setPolnExpr(corrstr);
    corrString_p = corrstr;
    mssel.getCorrSlices(corrSlices_p, &ms_p);
    return getCorrMaps(mssel, ms_p, inPolOutCorrToInCorrMap_p, areSelecting);
  }

bool SubMS::getCorrMaps(MSSelection& mssel, const MeasurementSet& ms,
			Vector<Vector<int> >& outToIn, const bool areSelecting)
{
  bool cando = true;

  unsigned int npol = ms.polarization().nrow();  // The total number of polids
    
  // Nominally empty selection for all polids
  outToIn.resize(npol);
  outToIn.set(Vector<int>());
    
  if(areSelecting){
    // Get the corr indices as an ordered map
    std::map<int, Vector<Vector<int> > > corrmap(mssel.getCorrMap(&ms));

    // Iterate over the ordered map to fill the vector maps
    for(const auto& cm : corrmap) {
      outToIn[cm.first] = cm.second[0];
    }
  }
  else{	// Make outToIn an identity map.
    ScalarColumn<int> numCorr(ms.polarization(),
				MSPolarization::columnName(MSPolarization::NUM_CORR));
    
    for(unsigned int polid = 0; polid < npol; ++polid){
      unsigned int ncorr = numCorr(polid);
      
      outToIn[polid].resize(ncorr);
      for(unsigned int cid = 0; cid < ncorr; ++cid)
	outToIn[polid][cid] = cid;
    }
  }
  return cando;
}

  // This is the one used by split.
  bool SubMS::setmsselect(const std::string& spw, const std::string& field,
                          const std::string& baseline, const std::string& scan,
                          const std::string& uvrange, const std::string& taql,
                          const Vector<int>& step, const std::string& subarray,
                          const std::string& correlation)
  {
    LogIO os(LogOrigin("SubMS", "setmsselect()"));
    bool  ok;
    
    std::string myspwstr(spw == "" ? "*" : spw);
    Record selrec = ms_p.msseltoindex(myspwstr, field);

    ok = selectSource(selrec.asArrayInt("field"));

    // All of the requested selection functions will be tried, even if an
    // earlier one has indicated its failure.  This allows all of the selection
    // strings to be tested, yielding more complete feedback for the user
    // (fewer retries).  This is a matter of taste, though.  If the selections
    // turn out to be slow, this function should return on the first false.

    if(!selectSpw(myspwstr, step)){
      os << LogIO::SEVERE << "No channels selected." << LogIO::POST;
      ok = false;
    }
    
    if(baseline != ""){
      Vector<int> antid(0);
      Vector<std::string> antstr(1,baseline);
      selectAntenna(antid, antstr);
    }
    scanString_p    = scan;
    uvrangeString_p = uvrange;
    taqlString_p    = taql;

    if(subarray != "")
      selectArray(subarray);

    if(!selectCorrelations(correlation)){
      os << LogIO::SEVERE << "No correlations selected." << LogIO::POST;
      ok = false;
    }

    return ok;
  }

  // This is the older version, used elsewhere.
  void SubMS::setmsselect(const std::string& spw, const std::string& field,
                          const std::string& baseline,
                          const std::string& scan, const std::string& uvrange,
                          const std::string& taql, const Vector<int>& nchan,
                          const Vector<int>& start, const Vector<int>& step,
                          const std::string& subarray)
  {
    Vector<int> inchan(1, -1);
    Vector<int> istart(1, 0);
    Vector<int> istep(1, 1);
    Record      selrec = ms_p.msseltoindex(spw, field);
    Vector<int> spwids = selrec.asArrayInt("spw");

    selectSource(selrec.asArrayInt("field"));
    if(spwids.nelements() < 1)
      spwids=Vector<int>(1, -1);

    //use nchan if defined else use caret-column syntax of  msselection 
    if((nchan.nelements()>0) && nchan[0] > 0){
      inchan.resize(); inchan=nchan;
      if((step.nelements() >0 ) && (step.nelements() != nchan.nelements()) && (nchan.nelements() >1)){
	istep[0]=step[0];
      }
      if(step.nelements() != nchan.nelements()){
	istep.resize(nchan.nelements(), true);
	istep.set(istep[0]);
      }
      else{
	istep.resize(); istep=step;
      }
      if((start.nelements() >0 ) && (start.nelements() != nchan.nelements()) && (nchan.nelements() >1)){
	istart[0]=start[0];
      }
      if(start.nelements() != nchan.nelements()){
	istart.resize(nchan.nelements(), true);
	istart.set(istart[0]);
      }
      else{
	istart.resize(); istart=start;
      }
    }
    else{
      Matrix<int> chansel=selrec.asArrayInt("channel");
      if(chansel.nelements() != 0){
        inchan.resize(chansel.nrow());
        istep.resize(chansel.nrow());
        istart.resize(chansel.nrow());
        // if the vector step is used ..for averaging ..let's use it
        bool stepused=false;
        if( (step.nelements() >= 1) && (max(step) > 1))
          stepused=true;
        for (unsigned int k =0 ; k < chansel.nrow(); ++k){
          if(stepused){
            if(step.nelements() == 1)
              istep[k] = step[0];
            else if(step.nelements() == istep.nelements())
              istep[k] = step[k];
            else //confused at this stage
              istep[k] = 1;
          }
          else{
            istep[k] = chansel.row(k)(3);
            if(istep[k] < 1)
              istep[k] = 1;
          }
          istart[k] = chansel.row(k)(1);
          inchan[k] = (chansel.row(k)(2) - istart[k] + 1) / istep[k];
          if(inchan[k] < 1)
            inchan[k] = 1;
        }
      } 
    }
    selectSpw(spwids, inchan, istart, istep);
    
    if(baseline != ""){
      Vector<int> antid(0);
      Vector<std::string> antstr(1,baseline);
      selectAntenna(antid, antstr);
    }
    scanString_p    = scan;
    uvrangeString_p = uvrange;
    taqlString_p    = taql;

    if(subarray != "")
      selectArray(subarray);
  }  

  
  bool SubMS::selectSource(const Vector<int>& fieldid)
  {
    LogIO os(LogOrigin("SubMS", "selectSource()"));
    bool cando = true;

    if(fieldid.nelements() < 1){
      fieldid_p = Vector<int>(1, -1);
    }
    else if(fieldid.nelements() > ms_p.field().nrow()){
      os << LogIO::SEVERE
         << "More fields were requested than are in the input MS.\n"
         << LogIO::POST;
      cando = false;
    }
    else if(max(fieldid) >= static_cast<int>(ms_p.field().nrow())){
      // Arriving here is very unlikely since if fieldid came from MSSelection
      // bad fields were presumably already quietly dropped.
      os << LogIO::SEVERE
         << "At least 1 field was requested that is not in the input MS.\n"
         << LogIO::POST;      
      cando = false;
    }
    else{
      fieldid_p = fieldid;
    }

    if(fieldid_p.nelements() == 1 && fieldid_p[0] < 0){
      fieldid_p.resize(ms_p.field().nrow());
      indgen(fieldid_p);
    }
    return cando;
  }
  
  
  void SubMS::selectAntenna(Vector<int>& antennaids, Vector<std::string>& antennaSel){
    if((antennaids.nelements()==1) && (antennaids[0]=-1) && antennaSel[0]==""){
      antennaSel_p=false;
      return;
    }
    
    antennaSel_p=true;
    if((antennaids.nelements()==1) && (antennaids[0]=-1))
      antennaId_p.resize();
    else
      antennaId_p=antennaids;
    antennaSelStr_p=antennaSel; 
  }
  
  void SubMS::selectArray(const std::string& subarray)
  {
    arrayExpr_p = subarray;
    if(arrayExpr_p == ""){      // Zap any old ones.
      arrayId_p.resize();
      arrayRemapper_p.clear();
    }
    // else arrayId_p will get set in makeSelection().

  }
  
  void SubMS::selectTime(double timeBin, std::string timerng)
  {  
    timeBin_p   = timeBin;
    timeRange_p = timerng;
  }
  
  
  bool SubMS::makeSubMS(std::string& msname, std::string& colname,
                        const Vector<int>& tileShape, const std::string& combine)
  {
    LogIO os(LogOrigin("SubMS", "makeSubMS()"));
    try{
      if((spw_p.nelements()>0) && (max(spw_p) >= int(ms_p.spectralWindow().nrow()))){
        os << LogIO::SEVERE 
           << "SpectralWindow selection contains elements that do not exist in "
           << "this MS"
           << LogIO::POST;
        ms_p=MeasurementSet();
        return false;
      }
      
      // Watch out!  This throws an AipsError if ms_p doesn't have the
      // requested columns.
      const Vector<MS::PredefinedColumns> colNamesTok = parseColumnNames(colname, ms_p);

      if(!makeSelection()){
        os << LogIO::SEVERE 
           << "Failed on selection: the combination of spw, field, antenna, correlation, "
           << "and timerange may be invalid." 
           << LogIO::POST;
        ms_p=MeasurementSet();
        return false;
      }
      mscIn_p=new ROMSColumns(mssel_p);
      // Note again the parseColumnNames() a few lines back that stops setupMS()
      // from being called if the MS doesn't have the requested columns.
      MeasurementSet* outpointer=0;

      if(tileShape.nelements() == 3){
        outpointer = setupMS(msname, nchan_p[0], ncorr_p[0],  
                             colNamesTok, tileShape);
      }

      // the following calls MSTileLayout...  disabled for now because it
      // forces tiles to be the full spw bandwidth in width (gmoellen, 2010/11/07)
  /*
      else if((tileShape.nelements()==1) && (tileShape[0]==0 || tileShape[0]==1)){
        outpointer = setupMS(msname, nchan_p[0], ncorr_p[0],
                             mscIn_p->observation().telescopeName()(0),
                             colNamesTok, tileShape[0]);
      }
  */
      else{
	// Derive tile shape based on input dataset's tiles, borrowed
	//  from VisSet's scr col tile shape derivation
	//  (this may need some tweaking for averaging cases)
        TableDesc td = mssel_p.actualTableDesc();

        // If a non-DATA column, i.e. CORRECTED_DATA, is being written to DATA,
        // datacolname must be set to DATA because the tile management in
        // setupMS() will look for "TiledDATA", not "TiledCorrectedData".
        std::string datacolname = MS::columnName(MS::DATA);
        // But if DATA is not present in the input MS, using it would cause a
        // segfault.
        if(!td.isColumn(datacolname))
          // This is could be any other kind of *DATA column, including
          // FLOAT_DATA or LAG_DATA, but it is guaranteed to be something.
          datacolname = MS::columnName(colNamesTok[0]);

        const ColumnDesc& cdesc = td[datacolname];

        std::string dataManType = cdesc.dataManagerType();
        std::string dataManGroup = cdesc.dataManagerGroup();

        bool tiled = ((dataManType.find("Tiled") != std::string::npos));

        if (tiled) {
            ROTiledStManAccessor tsm(mssel_p, dataManGroup);
            unsigned int nHyper = tsm.nhypercubes();

            // Test clause
            if(1){
              os << LogIO::DEBUG1
                 << datacolname << "'s max cache size: "
                 << tsm.maximumCacheSize() << " bytes.\n"
                 << "\tnhypercubes: " << nHyper << ".\n"
                 << "\ttshp of row 0: " << tsm.tileShape(0)
                 << "\n\thypercube shape of row 0: " << tsm.hypercubeShape(0)
                 << LogIO::POST;
            }
    

            // Find smallest tile shape
            int highestProduct=-INT_MAX;
            int highestId=0;
            for (unsigned int id=0; id < nHyper; id++) {
              IPosition tshp(tsm.getTileShape(id));
              int product = tshp.product();

              os << LogIO::DEBUG2
                 << "\thypercube " << id << ":\n"
		 << "\t\ttshp: " << tshp << "\n"
		 << "\t\thypercube shape: " << tsm.getHypercubeShape(id)
		 << ".\n\t\tcache size: " << tsm.getCacheSize(id)
		 << " buckets.\n\t\tBucket size: " << tsm.getBucketSize(id)
		 << " bytes."
		 << LogIO::POST;

              if (product > 0 && (product > highestProduct)) {
                highestProduct = product;
                highestId = id;
              }
            }
	    Vector<int> dataTileShape = tsm.getTileShape(highestId).asVector();

	    outpointer = setupMS(msname, nchan_p[0], ncorr_p[0],  
				 colNamesTok, dataTileShape);

        }
	else
	  //Sweep all other cases of bad tileshape to a default one.
	  //  (this probably never happens)
	  outpointer = setupMS(msname, nchan_p[0], ncorr_p[0],
			       mscIn_p->observation().telescopeName()(0),  
			       colNamesTok, 0);
	
      }
      
      combine_p = combine;

      msOut_p= *outpointer;
      msc_p=new MSColumns(msOut_p);
      
      if(!fillAllTables(colNamesTok)){
        delete outpointer;
        os << LogIO::WARN << msname << " left unfinished." << LogIO::POST;
        ms_p=MeasurementSet();
        return false;
      }
      
      //  msOut_p.relinquishAutoLocks (True);
      //  msOut_p.unlock();
      //Detaching the selected part
      ms_p=MeasurementSet();
      
      delete outpointer;
      return true;
    }
    catch(AipsError x){
      ms_p=MeasurementSet();
      throw(x);
    }
    catch(...){
      ms_p=MeasurementSet();
      throw(AipsError("Unknown exception caught"));
    }
  }
  
  MeasurementSet* SubMS::makeScratchSubMS(const std::string& colname,
                                          const bool forceInMemory)
  {
    return makeScratchSubMS(parseColumnNames(colname, ms_p), forceInMemory);
  }
  
  MeasurementSet* SubMS::makeScratchSubMS(const Vector<MS::PredefinedColumns>& whichDataCols,
                                          const bool forceInMemory)
  {
    LogIO os(LogOrigin("SubMS", "makeScratchSubMS()"));
    
    if(max(fieldid_p) >= int(ms_p.field().nrow())){
      os << LogIO::SEVERE 
         << "Field selection contains elements that do not exist in "
         << "this MS"
         << LogIO::POST;
      ms_p=MeasurementSet();
      return 0;  
    }
    if(max(spw_p) >= int(ms_p.spectralWindow().nrow())){
      os << LogIO::SEVERE 
         << "SpectralWindow selection contains elements that do not exist in "
         << "this MS"
         << LogIO::POST;
      ms_p=MeasurementSet();
      return 0;
    }
    
    if(!makeSelection()){
      os << LogIO::SEVERE 
         << "Failed on selection: combination of spw and/or field and/or time "
         << "chosen may be invalid."
         << LogIO::POST;
      ms_p=MeasurementSet();
      return 0;
    }
    mscIn_p=new ROMSColumns(mssel_p);
    double sizeInMB= 1.5 * n_bytes() / (1024.0 * 1024.0);
    std::string msname=AppInfo::workFileName(static_cast<unsigned int>(sizeInMB), "TempSubMS");
    
    MeasurementSet* outpointer=setupMS(msname, nchan_p[0], ncorr_p[0],  
                                       mscIn_p->observation().telescopeName()(0),
                                       whichDataCols);
    
    outpointer->markForDelete();
    //Hmmmmmm....memory...... 
    if(sizeInMB <  (double)(HostInfo::memoryTotal())/(2048.0)
       || forceInMemory){
      MeasurementSet* a = outpointer;
      outpointer= new MeasurementSet(a->copyToMemoryTable("TmpMemoryMS"));
      outpointer->initRefs();
      delete a;
    }
    
    msOut_p = *outpointer;
    msc_p = new MSColumns(msOut_p);
    
    if(!fillAllTables(whichDataCols)){
      delete outpointer;
      outpointer = 0;
      ms_p = MeasurementSet();
      return 0;
    }
    //Detaching the selected part
    ms_p=MeasurementSet();
    return outpointer;
  }

  
bool SubMS::fillAllTables(const Vector<MS::PredefinedColumns>& datacols)
{

  LogIO os(LogOrigin("SubMS", "fillAllTables()"));
  bool success = true;
    
  // Should take care of Measures frames for all the time type columns below.
  // It should be safe to avoid the empty table check (with false) since this
  // is explicitly a case of a column full of numbers that should be in the
  // right reference frame, but the column could have, or end up with, the
  // wrong reference code if nothing is done.  However, the table is still
  // empty if the reference codes are set up here.
  msc_p->setEpochRef(MEpoch::castType(mscIn_p->timeMeas().getMeasRef().getType()));

  // UVW is the only other Measures column in the main table.
  msc_p->uvwMeas().setDescRefCode(Muvw::castType(mscIn_p->uvwMeas().getMeasRef().getType()));

  // fill or update
  Timer timer;
  timer.mark();
  if(!fillDDTables())
    return false;
  os << LogIO::DEBUG1
     << "fillDDTables took " << timer.real() << "s."
     << LogIO::POST;

  // SourceIDs need to be remapped around here.  It could not be done in
  // selectSource() because mssel_p was not setup yet.
  timer.mark();
  relabelSources();
  os << LogIO::DEBUG1
     << "relabelSources took " << timer.real() << "s."
     << LogIO::POST;

  success &= fillFieldTable();
  success &= copySource();

  success &= copyAntenna();
  if(!copyFeed())         // Feed table writing has to be after antenna 
    return false;

  success &= copyFlag_Cmd();

  success &= copyHistory();

  success &= copyObservation();
  timer.mark();
  success &= copyPointing();
  os << LogIO::DEBUG1
     << "copyPointing took " << timer.real() << "s."
     << LogIO::POST;

  success &= copyProcessor();
  success &= copyState();
  timer.mark();
  success &= copySyscal();
  os << LogIO::DEBUG1
     << "copySyscal took " << timer.real() << "s."
     << LogIO::POST;
  timer.mark();
  success &= copyWeather();
  os << LogIO::DEBUG1
     << "copyWeather took " << timer.real() << "s."
     << LogIO::POST;
  
  // Run this after running the other copy*()s.  Maybe there should be an
  // option to *not* run it.
  success &= copyGenericSubtables();

  //sameShape_p = areDataShapesConstant();

  if(timeBin_p <= 0.0)
    success &= fillMainTable(datacols);
  else
    success &= fillAverMainTable(datacols);
  return success;
}
  
  
  bool SubMS::makeSelection(){
    
    LogIO os(LogOrigin("SubMS", "makeSelection()"));
    
    //VisSet/MSIter will check if the SORTED exists
    //and resort if necessary
    {
      // Matrix<Int> noselection;
      // VisSet vs(ms_p, noselection);
      Block<int> sort;
      ROVisibilityIterator(ms_p, sort);
    }
    
   
    const MeasurementSet *elms;
    elms=&ms_p;
    MeasurementSet sorted;
    if (ms_p.keywordSet().isDefined("SORTED_TABLE")) {
      sorted=ms_p.keywordSet().asTable("SORTED_TABLE");
      //If ms is not writable and sort is a subselection...use original ms
      if( ms_p.nrow() == sorted.nrow())
        elms=&sorted;
    }
 
    MSSelection thisSelection;
    if(fieldid_p.nelements() > 0)
      thisSelection.setFieldExpr(MSSelection::indexExprStr(fieldid_p));
    if(spw_p.nelements() > 0)
      thisSelection.setSpwExpr(MSSelection::indexExprStr(spw_p));
    if(antennaSel_p){
      if(antennaId_p.nelements() > 0){
        thisSelection.setAntennaExpr(MSSelection::indexExprStr( antennaId_p ));
      }
      if(antennaSelStr_p[0] != "")
        thisSelection.setAntennaExpr(MSSelection::nameExprStr( antennaSelStr_p));
    }
    if(timeRange_p != "")
      thisSelection.setTimeExpr(timeRange_p);
    
    thisSelection.setUvDistExpr(uvrangeString_p);
    thisSelection.setScanExpr(scanString_p);
    if(arrayExpr_p != "")
      thisSelection.setArrayExpr(arrayExpr_p);
    if(corrString_p != "")
      thisSelection.setPolnExpr(corrString_p);
    thisSelection.setTaQLExpr(taqlString_p);
    
    TableExprNode exprNode=thisSelection.toTableExprNode(elms);
    selTimeRanges_p = thisSelection.getTimeList();

    {      
      const MSDataDescription ddtable = elms->dataDescription();
      ScalarColumn<int> polId(ddtable,
                                MSDataDescription::columnName(MSDataDescription::POLARIZATION_ID));
      const MSPolarization poltable = elms->polarization();
      ArrayColumn<int> pols(poltable,
                              MSPolarization::columnName(MSPolarization::CORR_TYPE));
      
      ScalarColumn<int> spwId(ddtable,
                                MSDataDescription::columnName(MSDataDescription::SPECTRAL_WINDOW_ID));

      unsigned int nddids = polId.nrow();
      unsigned int nSpws = spw_p.nelements();

      Vector<unsigned int> npols_per_spw;  // # of pol setups per spw, !#pols.
      int highestSpw = max(spw_p);
      if(highestSpw < 0)
        highestSpw = 0;
      spw2ddid_p.resize(highestSpw + 1);
      npols_per_spw.resize(highestSpw + 1);
      spw2ddid_p.set(0);                 // This is a row #, so must be >= 0.
      npols_per_spw.set(0);
      for(unsigned int j = 0; j < nddids; ++j){
        int spw = spwId(j);
        for(unsigned int k = 0; k < nSpws; ++k){
          if(spw == spw_p[k]){
            ++npols_per_spw[spw];
            spw2ddid_p[spw] = j;
          }
        }
      }

      bool ddidprob = false;
      for(unsigned int k = 0; k < nSpws; ++k){
        if(npols_per_spw[spw_p[k]] != 1){
          ddidprob = true;
          os << LogIO::SEVERE
             << "Selected input spw " << spw_p[k] << " matches "
             << npols_per_spw[spw_p[k]] << " POLARIZATION_IDs." << LogIO::POST;
        }
      }
      if(ddidprob){
          os << LogIO::SEVERE
             << "split currently requires one POLARIZATION_ID per selected "
             << "\nSPECTRAL_WINDOW_ID in the DATA_DESCRIPTION table."
             << LogIO::POST;
          return false;
      }

      Vector<int> ddids;
      ddids.resize(nSpws);

      inNumCorr_p.resize(nSpws);
      ncorr_p.resize(nSpws);
      for(unsigned int k = 0; k < nSpws; ++k){
	int ddid = spw2ddid_p[spw_p[k]];
	
        inNumCorr_p[k] = pols(polId(ddid)).nelements();
	ncorr_p[k] = inPolOutCorrToInCorrMap_p[polId(ddid)].nelements();
	if(ncorr_p[k] == 0){
          os << LogIO::SEVERE
             << "None of the selected correlations are in spectral window "
	     << spw_p[k]
             << LogIO::POST;
          return false;
	}
      }
    }
    
    // Now remake the selected ms
    if(!(exprNode.isNull())){
      mssel_p = MeasurementSet((*elms)(exprNode));
    }
    else{
      // Null take all the ms ...setdata() blank means that
      mssel_p = MeasurementSet((*elms));
    }
    //mssel_p.rename(ms_p.tableName()+"/SELECTED_TABLE", Table::Scratch);
    if(mssel_p.nrow() == 0)
      return false;

    if(mssel_p.nrow() < ms_p.nrow()){
      os << LogIO::NORMAL
         << mssel_p.nrow() << " out of " << ms_p.nrow() << " rows are going to be" 
         << " considered due to the selection criteria." 
         << LogIO::POST;
    }
    return true;
  }

  MeasurementSet* SubMS::setupMS(const std::string& MSFileName, const int nchan,
                                 const int nCorr, const std::string& telescop,
                                 const Vector<MS::PredefinedColumns>& colNames,
                                 const int obstype)
  {
    //Choose an appropriate tileshape
    IPosition dataShape(2, nCorr, nchan);
    IPosition tileShape = MSTileLayout::tileShape(dataShape, obstype, telescop);
    return setupMS(MSFileName, nchan, nCorr, colNames, tileShape.asVector());
  }
  MeasurementSet* SubMS::setupMS(const std::string& MSFileName, const int nchan,
                                 const int nCorr,
                                 const Vector<MS::PredefinedColumns>& colNamesTok,
                                 const Vector<int>& tshape)
  {
    if(tshape.nelements() != 3)
      throw(AipsError("TileShape has to have 3 elements ") );

    // This is more to shush a compiler warning than to warn users.
    LogIO os(LogOrigin("SubMS", "setupMS()"));
    if(tshape[0] != nCorr)
      os << LogIO::DEBUG1
	 << "Warning: using " << tshape[0] << " from the tileshape instead of "
	 << nCorr << " for the number of correlations."
	 << LogIO::POST;
    if(tshape[1] != nchan)
      os << LogIO::DEBUG1
	 << "Warning: using " << tshape[1] << " from the tileshape instead of "
	 << nchan << " for the number of channels."
	 << LogIO::POST;

    // Choose an appropriate tileshape
    //IPosition dataShape(2,nCorr,nchan);
    //IPosition tileShape = MSTileLayout::tileShape(dataShape,obsType, telescop);
    //////////////////
    
    IPosition tileShape(tshape);

    // Make the MS table
    TableDesc td = MS::requiredTableDesc();
    
    Vector<std::string> tiledDataNames;

    // Even though we know the data is going to be the same shape throughout I'll
    // still create a column that has a variable shape as this will permit MS's
    // with other shapes to be appended.
    unsigned int ncols = colNamesTok.nelements();
    const bool mustWriteOnlyToData = mustConvertToData(ncols, colNamesTok);
    
    if (mustWriteOnlyToData)
      {
        MS::addColumnToDesc(td, MS::DATA, 2);
        std::string hcolName=std::string("Tiled")+std::string("DATA");
        td.defineHypercolumn(hcolName, 3,
                             stringToVector("DATA"));
        tiledDataNames.resize(1);
        tiledDataNames[0] = hcolName;
      }
    else{
      tiledDataNames.resize(ncols);
      for(unsigned int i = 0; i < ncols; ++i){
        // Unfortunately MS::PredefinedColumns aren't ordered so that I can just check if
        // colNamesTok[i] is in the "data range".
        if(colNamesTok[i] == MS::DATA ||
           colNamesTok[i] == MS::MODEL_DATA ||
           colNamesTok[i] == MS::CORRECTED_DATA ||
           colNamesTok[i] == MS::FLOAT_DATA ||
           colNamesTok[i] == MS::LAG_DATA)
          MS::addColumnToDesc(td, colNamesTok[i], 2);
        else
          throw(AipsError(MS::columnName(colNamesTok[i]) +
                          " is not a recognized data column "));

        std::string hcolName = std::string("Tiled") + MS::columnName(colNamesTok[i]);
        td.defineHypercolumn(hcolName, 3,
                             stringToVector(MS::columnName(colNamesTok[i])));
        tiledDataNames[i] = hcolName;
      }
    }
    
    // add this optional column because random group fits has a
    // weight per visibility
    MS::addColumnToDesc(td, MS::WEIGHT_SPECTRUM, 2);
    
    //     td.defineHypercolumn("TiledDATA",3,
    //                           stringToVector(MS::columnName(MS::DATA)));
    td.defineHypercolumn("TiledFlag",3,
                         stringToVector(MS::columnName(MS::FLAG)));
    td.defineHypercolumn("TiledFlagCategory",4,
                         stringToVector(MS::columnName(MS::FLAG_CATEGORY)));
    td.defineHypercolumn("TiledWgtSpectrum",3,
                         stringToVector(MS::columnName(MS::WEIGHT_SPECTRUM)));
    td.defineHypercolumn("TiledUVW",2,
                         stringToVector(MS::columnName(MS::UVW)));
    td.defineHypercolumn("TiledWgt",2,
                         stringToVector(MS::columnName(MS::WEIGHT)));
    td.defineHypercolumn("TiledSigma", 2,
                         stringToVector(MS::columnName(MS::SIGMA)));
   

    SetupNewTable newtab(MSFileName, td, Table::New);
    
    unsigned int cache_val=32768;
    // Set the default Storage Manager to be the Incr one
    IncrementalStMan incrStMan ("ISMData",cache_val);
    newtab.bindAll(incrStMan, true);
    //Override the binding for specific columns
    
    IncrementalStMan incrStMan0("Array_ID",cache_val);
    newtab.bindColumn(MS::columnName(MS::ARRAY_ID), incrStMan0);
    IncrementalStMan incrStMan1("EXPOSURE",cache_val);
    newtab.bindColumn(MS::columnName(MS::EXPOSURE), incrStMan1);
    IncrementalStMan incrStMan2("FEED1",cache_val);
    newtab.bindColumn(MS::columnName(MS::FEED1), incrStMan2);
    IncrementalStMan incrStMan3("FEED2",cache_val);
    newtab.bindColumn(MS::columnName(MS::FEED2), incrStMan3);
    IncrementalStMan incrStMan4("FIELD_ID",cache_val);
    newtab.bindColumn(MS::columnName(MS::FIELD_ID), incrStMan4);
    IncrementalStMan incrStMan5("FLAG_ROW",cache_val/4);
    newtab.bindColumn(MS::columnName(MS::FLAG_ROW), incrStMan5);
    IncrementalStMan incrStMan6("INTERVAL",cache_val);
    newtab.bindColumn(MS::columnName(MS::INTERVAL), incrStMan6);
    IncrementalStMan incrStMan7("OBSERVATION_ID",cache_val);
    newtab.bindColumn(MS::columnName(MS::OBSERVATION_ID), incrStMan7);
    IncrementalStMan incrStMan8("PROCESSOR_ID",cache_val);
    newtab.bindColumn(MS::columnName(MS::PROCESSOR_ID), incrStMan8);
    IncrementalStMan incrStMan9("SCAN_NUMBER",cache_val);
    newtab.bindColumn(MS::columnName(MS::SCAN_NUMBER), incrStMan9);
    IncrementalStMan incrStMan10("STATE_ID",cache_val);
    newtab.bindColumn(MS::columnName(MS::STATE_ID), incrStMan10);
    IncrementalStMan incrStMan11("TIME",cache_val);
    newtab.bindColumn(MS::columnName(MS::TIME), incrStMan11);
    IncrementalStMan incrStMan12("TIME_CENTROID",cache_val);
    newtab.bindColumn(MS::columnName(MS::TIME_CENTROID), incrStMan12);
    
    // Bind ANTENNA1, ANTENNA2 and DATA_DESC_ID to the standardStMan 
    // as they may change sufficiently frequently to make the
    // incremental storage manager inefficient for these columns.
    
      
    StandardStMan aipsStMan0("ANTENNA1", cache_val);
    newtab.bindColumn(MS::columnName(MS::ANTENNA1), aipsStMan0);
    StandardStMan aipsStMan1("ANTENNA2", cache_val);
    newtab.bindColumn(MS::columnName(MS::ANTENNA2), aipsStMan1);
    StandardStMan aipsStMan2("DATA_DESC_ID", cache_val);
    newtab.bindColumn(MS::columnName(MS::DATA_DESC_ID), aipsStMan2);
    
     
    //    itsLog << LogOrigin("MSFitsInput", "setupMeasurementSet");
    //itsLog << LogIO::NORMAL << "Using tile shape "<<tileShape <<" for "<<
    //  array_p<<" with obstype="<< obsType<<LogIO::POST;
    
    //    TiledShapeStMan tiledStMan1("TiledData",tileShape);
    TiledShapeStMan tiledStMan1f("TiledFlag",tileShape);
    TiledShapeStMan tiledStMan1fc("TiledFlagCategory",
                                  IPosition(4,tileShape(0),tileShape(1),1,
                                            tileShape(2)));
    TiledShapeStMan tiledStMan2("TiledWgtSpectrum",tileShape);
    TiledColumnStMan tiledStMan3("TiledUVW",IPosition(2, 3, (tileShape(0) * tileShape(1) * tileShape(2)) / 3));
    TiledShapeStMan tiledStMan4("TiledWgt", 
                                IPosition(2,tileShape(0), tileShape(1) * tileShape(2)));
    TiledShapeStMan tiledStMan5("TiledSigma", 
                                IPosition(2,tileShape(0), tileShape(1) * tileShape(2)));
    
    // Bind the DATA, FLAG & WEIGHT_SPECTRUM columns to the tiled stman
    
    if (mustWriteOnlyToData){
      TiledShapeStMan tiledStMan1Data("TiledDATA",tileShape);
      
      newtab.bindColumn(MS::columnName(MS::DATA), tiledStMan1Data);
    }
    else{
      for(unsigned int i = 0; i < ncols; ++i){
        TiledShapeStMan tiledStMan1Data(tiledDataNames[i], tileShape);
        
        newtab.bindColumn(MS::columnName(colNamesTok[i]), tiledStMan1Data);
      }
    }    
    newtab.bindColumn(MS::columnName(MS::FLAG),tiledStMan1f);
    newtab.bindColumn(MS::columnName(MS::FLAG_CATEGORY),tiledStMan1fc);
    newtab.bindColumn(MS::columnName(MS::WEIGHT_SPECTRUM),tiledStMan2);
    
    newtab.bindColumn(MS::columnName(MS::UVW),tiledStMan3);
    newtab.bindColumn(MS::columnName(MS::WEIGHT),tiledStMan4);
    newtab.bindColumn(MS::columnName(MS::SIGMA),tiledStMan5);

    // avoid lock overheads by locking the table permanently
    TableLock lock(TableLock::AutoLocking);
    MeasurementSet *ms = new MeasurementSet (newtab,lock);
    
    // Set up the subtables for the UVFITS MS
    // we make new tables with 0 rows
    Table::TableOption option=Table::New;
    ms->createDefaultSubtables(option); 
    // add the optional Source sub table to allow for 
    // specification of the rest frequency
    TableDesc sourceTD=MSSource::requiredTableDesc();
    SetupNewTable sourceSetup(ms->sourceTableName(),sourceTD,option);
    ms->rwKeywordSet().defineTable(MS::keywordName(MS::SOURCE),
                                   Table(sourceSetup,0));
    // update the references to the subtable keywords
    ms->initRefs();
    
    { // Set the TableInfo
      TableInfo& info(ms->tableInfo());
      info.setType(TableInfo::type(TableInfo::MEASUREMENTSET));
      info.setSubType(std::string("UVFITS"));
      info.readmeAddLine
        ("This is a measurement set Table holding astronomical observations");
    }
    return ms;
  }
  
  
  bool SubMS::fillDDTables(){
    
    LogIO os(LogOrigin("SubMS", "fillDDTables()"));
    
    MSSpWindowColumns& msSpW(msc_p->spectralWindow());
    MSDataDescColumns& msDD(msc_p->dataDescription());
    MSPolarizationColumns& msPol(msc_p->polarization());
    
    //DD table
    const MSDataDescription ddtable= mssel_p.dataDescription();
    ScalarColumn<int> polId(ddtable,
			      MSDataDescription::columnName(MSDataDescription::POLARIZATION_ID));
    
    //Fill in matching spw to datadesc in old ms 
    {
      ROMSDataDescColumns msOldDD(ddtable);
      oldDDSpwMatch_p=msOldDD.spectralWindowId().getColumn();
    }
    //POLARIZATION table 
    
    
    const MSPolarization poltable= mssel_p.polarization();
    ScalarColumn<int> numCorr (poltable,
				 MSPolarization::columnName(MSPolarization::NUM_CORR));
    ArrayColumn<int> corrType(poltable,
				MSPolarization::columnName(MSPolarization::CORR_TYPE));
    ArrayColumn<int> corrProd(poltable, MSPolarization::columnName(MSPolarization::CORR_PRODUCT));
    ScalarColumn<bool> polFlagRow(poltable, MSPolarization::columnName(MSPolarization::FLAG_ROW));
    
    //SPECTRAL_WINDOW table
    const MSSpectralWindow spwtable(mssel_p.spectralWindow());
    spwRelabel_p.resize(mscIn_p->spectralWindow().nrow());
    spwRelabel_p.set(-1);
    
    ArrayColumn<double> chanFreq(spwtable, MSSpectralWindow::columnName(MSSpectralWindow::CHAN_FREQ));
    ArrayColumn<double> chanWidth(spwtable, MSSpectralWindow::columnName(MSSpectralWindow::CHAN_WIDTH));
    ArrayColumn<double> effBW(spwtable, MSSpectralWindow::columnName(MSSpectralWindow::EFFECTIVE_BW));
    ScalarColumn<bool> spwFlagRow(spwtable, MSSpectralWindow::columnName(MSSpectralWindow::FLAG_ROW));
    ScalarColumn<int> freqGroup(spwtable, MSSpectralWindow::columnName(MSSpectralWindow::FREQ_GROUP));
    ScalarColumn<std::string> freqGroupName(spwtable, MSSpectralWindow::columnName(MSSpectralWindow::FREQ_GROUP_NAME));
    ScalarColumn<int> ifConvChain(spwtable, MSSpectralWindow::columnName(MSSpectralWindow::IF_CONV_CHAIN));
    ScalarColumn<int> measFreqRef(spwtable, MSSpectralWindow::columnName(MSSpectralWindow::MEAS_FREQ_REF));
    ScalarColumn<std::string> spwName(spwtable, MSSpectralWindow::columnName(MSSpectralWindow::NAME));
    ScalarColumn<int> netSideband(spwtable, MSSpectralWindow::columnName(MSSpectralWindow::NET_SIDEBAND));
    ScalarColumn<int> numChan(spwtable, MSSpectralWindow::columnName(MSSpectralWindow::NUM_CHAN));
    ScalarColumn<double> refFreq(spwtable, MSSpectralWindow::columnName(MSSpectralWindow::REF_FREQUENCY));
    ArrayColumn<double> spwResol(spwtable, MSSpectralWindow::columnName(MSSpectralWindow::RESOLUTION));
    ScalarColumn<double> totBW(spwtable, MSSpectralWindow::columnName(MSSpectralWindow::TOTAL_BANDWIDTH));
    inNumChan_p.resize(spw_p.nelements()); 
    
    polID_p = polId.getColumn();
    bool dum;
    Sort sort( polID_p.getStorage(dum),sizeof(int) );
    sort.sortKey((unsigned int)0,TpInt);
    Vector<unsigned int> index,uniq;
    sort.sort(index,polID_p.nelements());
    unsigned int nPol = sort.unique(uniq,index);
    Vector<int> selectedPolId(nPol); 	// Map from output polID to input polID.
    for(unsigned int k = 0; k < nPol; ++k)
      selectedPolId[k] = polID_p[index[uniq[k]]];
    
    // Make map from input to output spws.
    Sort sortSpws(spw_p.getStorage(dum), sizeof(int));
    sortSpws.sortKey((unsigned int)0, TpInt);
    Vector<unsigned int> spwsortindex, spwuniqinds;
    sortSpws.sort(spwsortindex, spw_p.nelements());
    unsigned int nuniqSpws = sortSpws.unique(spwuniqinds, spwsortindex);
    spw_uniq_p.resize(nuniqSpws);
    for(unsigned int k = 0; k < nuniqSpws; ++k){
      spw_uniq_p[k] = spw_p[spwuniqinds[k]];
      spwRelabel_p[spw_uniq_p[k]] = k;
    }
    if(nuniqSpws < spw_p.nelements()){
      os << LogIO::WARN
         << "Multiple channel ranges within an spw may not work.  SOME DATA MAY BE OMITTED!"
         << "\nConsider splitting them individually and optionally combining the output MSes with concat."
         << "\nEven then, expect problems if exporting to uvfits."
         << LogIO::POST;
    }

    Vector<int> newPolId(nuniqSpws);
    for(unsigned int k = 0; k < nuniqSpws; ++k){
      bool found = false;
      
      for(unsigned int j = 0; j < nPol; ++j){
	if(selectedPolId[j] == polID_p[spw2ddid_p[spw_uniq_p[k]]]){
	  newPolId[k] = j;
	  found = true;
	  break;
	}
      }
      if(!found){
	os << LogIO::SEVERE
	   << "No polarization ID found for output polarization setup " << k
	   << LogIO::POST;
	return false;
      }
    }
    corrSlice_p.resize(nPol);
    for(unsigned int outpid = 0; outpid < nPol; ++outpid){
      unsigned int inpid = selectedPolId[outpid];
      unsigned int ncorr = inPolOutCorrToInCorrMap_p[inpid].nelements();
      const Vector<int> inCT(corrType(inpid));
      
      // ncorr will be 0 if none of the selected spws have this pid. 
      if(ncorr > 0 && ncorr < inCT.nelements()){
	keepShape_p = false;

	// Check whether the requested correlations can be accessed by slicing.
	// That means there must be a constant stride.  The most likely (only?)
	// way to violate that is to ask for 3 out of 4 correlations.
	if(ncorr > 2){
	  os << LogIO::SEVERE
	     << "Sorry, the requested correlation selection is not unsupported.\n"
	     << "Try selecting fewer or all of the correlations."
	     << LogIO::POST;
	  return false;
	}

	corrSlice_p[outpid] = Slice(inPolOutCorrToInCorrMap_p[inpid][0],
			       ncorr,
			       ncorr > 1 ? inPolOutCorrToInCorrMap_p[inpid][1] -
			                   inPolOutCorrToInCorrMap_p[inpid][0] :
			       1);
      }
      else
	corrSlice_p[outpid] = Slice(0, ncorr);
      
      msOut_p.polarization().addRow();
      msPol.numCorr().put(outpid, ncorr);
      msPol.flagRow().put(outpid, polFlagRow(inpid));

      Vector<int> outCT;
      const Matrix<int> inCP(corrProd(inpid));
      Matrix<int> outCP;
      outCT.resize(ncorr);
      outCP.resize(2, ncorr);
      for(unsigned int k = 0; k < ncorr; ++k){
	int inCorrInd = inPolOutCorrToInCorrMap_p[inpid][k];
	
	outCT[k] = inCT[inCorrInd];
	for(unsigned int feedind = 0; feedind < 2; ++feedind)
	  outCP(feedind, k) = inCP(feedind, inCorrInd);
      }
      msPol.corrType().put(outpid, outCT);
      msPol.corrProduct().put(outpid, outCP);
    }

    for(unsigned int k = 0; k < spw_p.nelements(); ++k)
      inNumChan_p[k] = numChan(spw_p[k]);
    
    Vector<Vector<int> > spwinds_of_uniq_spws(nuniqSpws);

    totnchan_p.resize(nuniqSpws);
    for(unsigned int k = 0; k < nuniqSpws; ++k){
      int maxchan = 0;
      unsigned int j = 0;

      msOut_p.spectralWindow().addRow();
      msOut_p.dataDescription().addRow();

      totnchan_p[k] = 0;
      spwinds_of_uniq_spws[k].resize();
      for(unsigned int spwind = 0; spwind < spw_p.nelements(); ++spwind){
        if(spw_p[spwind] == spw_uniq_p[k]){
          int highchan = nchan_p[spwind] * chanStep_p[spwind]
            + chanStart_p[spwind];

          if(highchan > maxchan)
            maxchan = highchan;

          totnchan_p[k] += nchan_p[spwind];

          // The true is necessary to avoid scrambling previously assigned
          // values.
          spwinds_of_uniq_spws[k].resize(j + 1, true);

          // Warning!  spwinds_of_uniq_spws[k][j] will compile without warning,
          // but dump core at runtime.
          (spwinds_of_uniq_spws[k])[j] = spwind;
          ++j;
        }
      }
      if(maxchan > numChan(spw_uniq_p[k])){
        os << LogIO::SEVERE
           << " Channel settings wrong; exceeding number of channels in spw "
           << spw_uniq_p[k] << LogIO::POST;
        return false;
      }
    }

    // min_k is an index for getting an spw index via spw_uniq_p[min_k].
    // k is an index for getting an spw index via spw_p[k].
    for(unsigned int min_k = 0; min_k < nuniqSpws; ++min_k){
      unsigned int k = spwinds_of_uniq_spws[min_k][0];

      if(spwinds_of_uniq_spws[min_k].nelements() > 1 ||
         nchan_p[k] != numChan(spw_p[k])){
	int nOutChan = totnchan_p[min_k];
        Vector<double> chanFreqOut(nOutChan);
        Vector<double> chanFreqIn = chanFreq(spw_uniq_p[min_k]);
        Vector<double> chanWidthOut(nOutChan);
        Vector<double> chanWidthIn = chanWidth(spw_uniq_p[min_k]);
        Vector<double> spwResolOut(nOutChan);
        Vector<double> spwResolIn = spwResol(spw_uniq_p[min_k]);
        Vector<double> effBWOut(nOutChan);
        Vector<double> effBWIn = effBW(spw_uniq_p[min_k]);
        int outChan = 0;

        keepShape_p = false;

        effBWOut.set(0.0);
        for(unsigned int rangeNum = 0;
            rangeNum < spwinds_of_uniq_spws[min_k].nelements(); ++rangeNum){
          k = spwinds_of_uniq_spws[min_k][rangeNum];

          for(int j = 0; j < nchan_p[k]; ++j){
            int inpChan = chanStart_p[k] + j * chanStep_p[k];
            int span = widths_p[k] * chanStep_p[k];

            if(span > 1){
              chanFreqOut[outChan] = (chanFreqIn[inpChan] +
                                      chanFreqIn[inpChan + span - 1]) / 2;
              spwResolOut[outChan] = spwResolIn[inpChan] * span;
              chanWidthOut[outChan] = chanWidthIn[inpChan] * widths_p[k];

              for(int avgChan = inpChan; avgChan < inpChan + span;
                  avgChan += chanStep_p[k])
                effBWOut[outChan] += effBWIn[avgChan];
            }
            else{
              chanFreqOut[outChan] = chanFreqIn[inpChan];
              spwResolOut[outChan] = spwResolIn[inpChan];
              chanWidthOut[outChan] = chanWidthIn[inpChan];
              effBWOut[outChan]    = effBWIn[inpChan];
            }
            ++outChan;
          }
        }
        --outChan;
        
        double totalBW = chanFreqOut[outChan] - chanFreqOut[0] +
          0.5 * (spwResolOut[outChan] + spwResolOut[0]);

        msSpW.chanFreq().put(min_k, chanFreqOut);
        msSpW.resolution().put(min_k, spwResolOut);
        msSpW.numChan().put(min_k, nOutChan);
        msSpW.chanWidth().put(min_k, chanWidthOut);
        msSpW.effectiveBW().put(min_k, spwResolOut);
        msSpW.refFrequency().put(min_k, chanFreqOut[0]);
        msSpW.totalBandwidth().put(min_k, totalBW);
      }
      else{
	msSpW.chanFreq().put(min_k, chanFreq(spw_p[k]));
	msSpW.resolution().put(min_k, spwResol(spw_p[k]));
	msSpW.numChan().put(min_k, numChan(spw_p[k]));    
	msSpW.chanWidth().put(min_k, chanWidth(spw_p[k]));
	msSpW.effectiveBW().put(min_k, effBW(spw_p[k]));
	msSpW.refFrequency().put(min_k, refFreq(spw_p[k]));
	msSpW.totalBandwidth().put(min_k, totBW(spw_p[k]));
      }
      
      msSpW.flagRow().put(min_k, spwFlagRow(spw_p[k]));
      msSpW.freqGroup().put(min_k, freqGroup(spw_p[k]));
      msSpW.freqGroupName().put(min_k, freqGroupName(spw_p[k]));
      msSpW.ifConvChain().put(min_k, ifConvChain(spw_p[k]));
      msSpW.measFreqRef().put(min_k, measFreqRef(spw_p[k]));
      msSpW.name().put(min_k, spwName(spw_p[k]));
      msSpW.netSideband().put(min_k, netSideband(spw_p[k])); 
      
      msDD.flagRow().put(min_k, false);
      msDD.polarizationId().put(min_k, newPolId[min_k]);
      msDD.spectralWindowId().put(min_k, min_k);
    }
    return true;
  }
  
  
  bool SubMS::fillFieldTable()
  {  
    LogIO os(LogOrigin("SubMS", "fillFieldTable()"));
    MSFieldColumns& msField(msc_p->field());
    
    //MSField fieldtable= mssel_p.field();
    // optionalCols[0] = "EPHEMERIS_ID";
    unsigned int nAddedCols = addOptionalColumns(mssel_p.field(), msOut_p.field(),
                                         true);

    const ROMSFieldColumns& fieldIn = mscIn_p->field(); 
    ScalarColumn<std::string> code(fieldIn.code());
    ArrayColumn<double>  delayDir(fieldIn.delayDir());
    ScalarColumn<bool>   flagRow(fieldIn.flagRow());
    ScalarColumn<std::string> name(fieldIn.name());
    ScalarColumn<int>    numPoly(fieldIn.numPoly());
    ArrayColumn<double>  phaseDir(fieldIn.phaseDir());
    ArrayColumn<double>  refDir(fieldIn.referenceDir());
    ScalarColumn<int>    sourceId(fieldIn.sourceId());
    ScalarColumn<double> time(fieldIn.time());
    
    std::string refstr;
    std::string nameVarRefColDelayDir, nameVarRefColPhaseDir, nameVarRefColRefDir;

    // Need to correctly define the direction measures.
    // DelayDir
    if(delayDir.keywordSet().asRecord("MEASINFO").isDefined("Ref")){
      delayDir.keywordSet().asRecord("MEASINFO").get("Ref", refstr);
      //  MDirection::getType(dir1, refstr);
      msField.delayDir().rwKeywordSet().asrwRecord("MEASINFO").define("Ref",refstr);
    }
    if(delayDir.keywordSet().asRecord("MEASINFO").isDefined("VarRefCol")){ // it's a variable ref. column
      delayDir.keywordSet().asRecord("MEASINFO").get("VarRefCol", refstr);
      msField.delayDir().rwKeywordSet().asrwRecord("MEASINFO").define("VarRefCol",refstr);
      nameVarRefColDelayDir = refstr;
      Vector<std::string> refTypeV;
      delayDir.keywordSet().asRecord("MEASINFO").get("TabRefTypes", refTypeV);
      msField.delayDir().rwKeywordSet().asrwRecord("MEASINFO").define("TabRefTypes",refTypeV);      
      Vector<unsigned int> refCodeV;
      delayDir.keywordSet().asRecord("MEASINFO").get("TabRefCodes", refCodeV);
      msField.delayDir().rwKeywordSet().asrwRecord("MEASINFO").define("TabRefCodes",refCodeV);      
      int refid=msField.delayDir().keywordSet().asRecord("MEASINFO").fieldNumber("Ref");
      if(refid>=0){ // erase the redundant Ref keyword
	msField.delayDir().rwKeywordSet().asrwRecord("MEASINFO").removeField(RecordFieldId(refid));
      }
    }
    // PhaseDir
    if(phaseDir.keywordSet().asRecord("MEASINFO").isDefined("Ref")){
      phaseDir.keywordSet().asRecord("MEASINFO").get("Ref", refstr);
      msField.phaseDir().rwKeywordSet().asrwRecord("MEASINFO").define("Ref", refstr);
    }
    if(phaseDir.keywordSet().asRecord("MEASINFO").isDefined("VarRefCol")){ // it's a variable ref. column
      phaseDir.keywordSet().asRecord("MEASINFO").get("VarRefCol", refstr);
      msField.phaseDir().rwKeywordSet().asrwRecord("MEASINFO").define("VarRefCol",refstr);
      nameVarRefColPhaseDir = refstr;
      Vector<std::string> refTypeV;
      phaseDir.keywordSet().asRecord("MEASINFO").get("TabRefTypes", refTypeV);
      msField.phaseDir().rwKeywordSet().asrwRecord("MEASINFO").define("TabRefTypes",refTypeV);      
      Vector<unsigned int> refCodeV;
      phaseDir.keywordSet().asRecord("MEASINFO").get("TabRefCodes", refCodeV);
      msField.phaseDir().rwKeywordSet().asrwRecord("MEASINFO").define("TabRefCodes",refCodeV);      
      int refid=msField.phaseDir().keywordSet().asRecord("MEASINFO").fieldNumber("Ref");
      if(refid>=0){
	msField.phaseDir().rwKeywordSet().asrwRecord("MEASINFO").removeField(RecordFieldId(refid));
      }
    }
    // ReferenceDir
    if(refDir.keywordSet().asRecord("MEASINFO").isDefined("Ref")){
      refDir.keywordSet().asRecord("MEASINFO").get("Ref", refstr);
      msField.referenceDir().rwKeywordSet().asrwRecord("MEASINFO").define("Ref",refstr);
    }
    if(refDir.keywordSet().asRecord("MEASINFO").isDefined("VarRefCol")){ // it's a variable ref. column
      refDir.keywordSet().asRecord("MEASINFO").get("VarRefCol", refstr);
      msField.referenceDir().rwKeywordSet().asrwRecord("MEASINFO").define("VarRefCol",refstr);
      nameVarRefColRefDir = refstr;
      Vector<std::string> refTypeV;
      refDir.keywordSet().asRecord("MEASINFO").get("TabRefTypes", refTypeV);
      msField.referenceDir().rwKeywordSet().asrwRecord("MEASINFO").define("TabRefTypes",refTypeV);      
      Vector<unsigned int> refCodeV;
      refDir.keywordSet().asRecord("MEASINFO").get("TabRefCodes", refCodeV);
      msField.referenceDir().rwKeywordSet().asrwRecord("MEASINFO").define("TabRefCodes",refCodeV);
      int refid=msField.referenceDir().keywordSet().asRecord("MEASINFO").fieldNumber("Ref");
      if(refid>=0){
	msField.referenceDir().rwKeywordSet().asrwRecord("MEASINFO").removeField(RecordFieldId(refid));
      }
    }

    // ...and the time measure...
    time.keywordSet().asRecord("MEASINFO").get("Ref", refstr);
    msField.time().rwKeywordSet().asrwRecord("MEASINFO").define("Ref", refstr);

    fieldRelabel_p.resize(mscIn_p->field().nrow());
    fieldRelabel_p.set(-1);

    os << LogIO::DEBUG1
       << fieldid_p.nelements() << " fields selected out of "
       << mscIn_p->field().nrow()
       << LogIO::POST;

    try{
      msOut_p.field().addRow(fieldid_p.nelements());
      for(unsigned int k = 0; k < fieldid_p.nelements(); ++k){
        fieldRelabel_p[fieldid_p[k]] = k;
      
        msField.code().put(k, code(fieldid_p[k]));
        msField.delayDir().put(k, delayDir(fieldid_p[k]));
        msField.flagRow().put(k, flagRow(fieldid_p[k]));
        msField.name().put(k, name(fieldid_p[k]));
        msField.numPoly().put(k, numPoly(fieldid_p[k]));
        msField.phaseDir().put(k, phaseDir(fieldid_p[k]));
        msField.referenceDir().put(k, refDir(fieldid_p[k]));
        msField.time().put(k, time(fieldid_p[k]));

        int inSrcID = sourceId(fieldid_p[k]);
        if(inSrcID < 0)
          msField.sourceId().put(k, -1);
        else
          msField.sourceId().put(k, sourceRelabel_p[inSrcID]);
      }

      if(nAddedCols > 0){

        ScalarColumn<int> eID(fieldIn.ephemerisId());
	if(!eID.isNull()){
	  for(unsigned int k = 0; k < fieldid_p.nelements(); ++k)
	    msField.ephemerisId().put(k, eID(fieldid_p[k]));
	}

	if(!nameVarRefColDelayDir.empty()){ // need to copy the reference column
	  ScalarColumn<int>  dM(mssel_p.field(), nameVarRefColDelayDir);
	  ScalarColumn<int> cdMDirRef(msOut_p.field(), nameVarRefColDelayDir);
	  for(unsigned int k = 0; k < fieldid_p.nelements(); ++k){
	    cdMDirRef.put(k, dM(fieldid_p[k]));
	  }
	}
	if(!nameVarRefColPhaseDir.empty()){ // need to copy the reference column
	  ScalarColumn<int>  dM(mssel_p.field(), nameVarRefColPhaseDir);
	  ScalarColumn<int> cdMDirRef(msOut_p.field(), nameVarRefColPhaseDir);
	  for(unsigned int k = 0; k < fieldid_p.nelements(); ++k){
	    cdMDirRef.put(k, dM(fieldid_p[k]));
	  }
	}
	if(!nameVarRefColRefDir.empty()){ // need to copy the reference column
	  ScalarColumn<int>  dM(mssel_p.field(), nameVarRefColRefDir);
	  ScalarColumn<int> cdMDirRef(msOut_p.field(), nameVarRefColRefDir);
	  for(unsigned int k = 0; k < fieldid_p.nelements(); ++k){
	    cdMDirRef.put(k, dM(fieldid_p[k]));
	  }
	}
      }

    }
    catch(AipsError x){
      os << LogIO::EXCEPTION
         << "Error " << x.getMesg() << " setting up the output FIELD table."
         << LogIO::POST;
    }
    catch(...){
      throw(AipsError("Unknown exception caught and released in fillFieldTable()"));
    }
    
    return true;
  }

  // Sets up sourceRelabel_p for mapping input SourceIDs (if any) to output
  // ones.  Must be called after fieldid_p is set and before calling
  // fillFieldTable() or copySource().
  void SubMS::relabelSources()
  {
    LogIO os(LogOrigin("SubMS", "relabelSources()"));

    //Source is an optional table, so it may not exist
    if(Table::isReadable(mssel_p.sourceTableName())){
      // Note that mscIn_p->field().sourceId() has ALL of the sourceIDs in
      // the input MS, not just the selected ones.
      const Vector<int>& inSrcIDs = mscIn_p->field().sourceId().getColumn();

      int highestInpSrc = max(inSrcIDs);
    
      if(highestInpSrc < 0)                   // Ensure space for -1.
        highestInpSrc = 0;
      sourceRelabel_p.resize(highestInpSrc + 1);
      sourceRelabel_p.set(-1);   	          // Default to "any".

      // Enable sourceIDs that are actually referred to by selected fields, and
      // remap them using j.
      unsigned int j = 0;
      for(unsigned int k = 0; k < fieldid_p.nelements(); ++k){
        int fldInSrcID = inSrcIDs[fieldid_p[k]];
        
        if(fldInSrcID > -1){
          if(sourceRelabel_p[fldInSrcID] == -1){ // Multiple fields can use the same
            sourceRelabel_p[fldInSrcID] = j;     // source in a mosaic.
            ++j;
          }
        }
      }
    }
    else{
      os << LogIO::NORMAL
         << "The input MS does not have the optional SOURCE table.\n"
         << "-1 will be used as a generic source ID."
         << LogIO::POST;
      sourceRelabel_p.resize(1);
      sourceRelabel_p.set(-1);   	          // Default to "any".      
    }
  }

  // This method is currently not called in SubMS.  It should really be called
  // in setupMS, but that has been made into a static method and it cannot be
  // called there.  The ms argument is unused, but it is there to preserve the
  // signature, even though it causes a compiler warning.
  //
  void SubMS::verifyColumns(const MeasurementSet& ms,
                            const Vector<MS::PredefinedColumns>& colNames)
  {
    LogIO os(LogOrigin("SubMS", "verifyColumns()"));
    for(unsigned int i=0;i<colNames.nelements();i++)
      if (!ms_p.tableDesc().isColumn(MS::columnName(colNames[i])))
	{
	  ostringstream ostr;
	  ostr << "Desired column (" << MS::columnName(colNames[i])
               << ") not found in the input MS (" << ms_p.tableName() << ").";
	  throw(AipsError(ostr.str()));
	}
  }

  int SubMS::regridSpw(std::string& regridMessage,
		       const std::string& outframe,
		       const std::string& regridQuant,
		       const double regridVeloRestfrq,
		       const std::string& regridInterpMeth,
		       const double regridCenter,
		       const double regridBandwidth,
		       const double regridChanWidth,
		       const bool doHanningSmooth,
		       const int phaseCenterFieldId,
		       MDirection phaseCenter,
		       const bool centerIsStart,
		       const bool startIsEnd,
		       const int nchan,
		       const int width,
		       const int start
		  ){
    
    LogIO os(LogOrigin("SubMS", "regridSpw()"));

    int rval = -1; // return values: -1 = MS not modified, 1 = MS modified and OK,
                   // 0 = MS modified but not OK 

    // get the original table description of the MS 
    TableDesc origMSTD(ms_p.actualTableDesc());
    if(!origMSTD.isColumn("CORRECTED_DATA") &&  !origMSTD.isColumn("DATA") 
       && !origMSTD.isColumn("FLOAT_DATA") && !origMSTD.isColumn("MODEL_DATA")){ 
      os << LogIO::WARN << "MS has no DATA columns. Nothing to regrid." << LogIO::POST;
    }	  

    // Set up a little database to keep track of which pairs (FieldId, SPWId) have already
    // been dealt with and what parameters were used

    vector<int> oldSpwId;
    vector<int> oldFieldId;
    vector<int> newDataDescId;
    vector<bool> regrid;
    vector<bool> transform;
    vector<MDirection> theFieldDirV;
    vector<MPosition> mObsPosV;
    vector<MFrequency::Types> fromFrameTypeV; // original ref frame of the SPW
    vector<MFrequency::Ref> outFrameV; // new ref frame
    vector< Vector<double> > xold; // the frequencies of the original SPW in the old ref frame
    vector< Vector<double> > xout; // the frequencies of the new SPW in the new ref frame
    vector< Vector<double> > xin;  // the frequencies of the old SPW in the new ref frame
    vector< int > method; // interpolation method cast to Int
    

    bool msModified = false;

    // Loop 1: Verify the input parameters, no modification of the MS
    if(!setRegridParameters(oldSpwId,
			    oldFieldId,
			    newDataDescId,
			    regrid,
			    transform,
			    theFieldDirV,
			    mObsPosV,
			    fromFrameTypeV,
			    outFrameV,
			    xold,
			    xout, 
			    xin, 
			    method,
			    msModified,
			    outframe,
			    regridQuant,
			    regridVeloRestfrq,
			    regridInterpMeth,
			    regridCenter,
			    regridBandwidth, 
			    regridChanWidth,
			    phaseCenterFieldId,
			    phaseCenter,
			    false, // <-----
			    os,
			    regridMessage,
			    centerIsStart,
			    startIsEnd,
			    nchan,
			    width,
			    start
			    )){ // an error occured
      return -1;
    }

    // Loop 2: Write modified DD, SPW, and SOURCE tables

    if(!setRegridParameters(oldSpwId,
			    oldFieldId,
			    newDataDescId,
			    regrid,
			    transform,
			    theFieldDirV,
			    mObsPosV,
			    fromFrameTypeV,
			    outFrameV,
			    xold,
			    xout, 
			    xin, 
			    method,
			    msModified,
			    outframe,
			    regridQuant,
			    regridVeloRestfrq,
			    regridInterpMeth,
			    regridCenter,
			    regridBandwidth, 
			    regridChanWidth,
			    phaseCenterFieldId,
			    phaseCenter,
			    true, // <-----
			    os,
			    regridMessage,
			    centerIsStart,
			    startIsEnd,
			    nchan,
			    width,
			    start
			    )){ // an error occured
      if(msModified){
	return 0;
      }
      else{
	return -1;
      }
    }
    
    if(!msModified){ // nothing to be done in terms of regridding
      if(doHanningSmooth){ // but we still need to Hanning smooth
	os << LogIO::NORMAL << "Hanning smoothing not applied in regridding step since no regridding was necessary." <<  LogIO::POST;
      }
      return -1;
    }
    
    // now we need to modify the main table ...

    bool needRegridding = false;
    for(unsigned int i=0; i<regrid.size(); i++){
      if(regrid[i]){
	needRegridding = true;
      }
    }

    if(needRegridding){

      os << LogIO::NORMAL << "Main table data array columns will be rewritten." <<  LogIO::POST;	    

      // create the "partner" columns, i.e. rename the old array columns to old...
      // and create new empty columns with the original names to hold the regridded values

      ROMSMainColumns mCols(ms_p);
      int nCorr = mCols.data().shape(0)(0); // the first dimension of DATA
      IPosition dataShape(2, nCorr, xout[0].size());
      int obstype = 0; // default
      ROMSObservationColumns obsCols(ms_p.observation());
      std::string telescop = obsCols.telescopeName()(mCols.observationId()(0));
      IPosition tileShape = MSTileLayout::tileShape(dataShape, obstype, telescop);

      createPartnerColumn(origMSTD, "CORRECTED_DATA", "oldCORRECTED_DATA", 3, tileShape);
      createPartnerColumn(origMSTD, "DATA", "oldDATA", 3, tileShape);
      createPartnerColumn(origMSTD, "FLOAT_DATA", "oldFLOAT_DATA", 3, tileShape);
      createPartnerColumn(origMSTD, "LAG_DATA", "oldLAG_DATA", 3, tileShape);
      createPartnerColumn(origMSTD, "MODEL_DATA", "oldMODEL_DATA", 3, tileShape);
      createPartnerColumn(origMSTD, "SIGMA_SPECTRUM", "oldSIGMA_SPECTRUM", 3, tileShape);
      createPartnerColumn(origMSTD, "WEIGHT_SPECTRUM", "oldWEIGHT_SPECTRUM", 3, tileShape);
      createPartnerColumn(origMSTD, "FLAG", "oldFLAG", 3, tileShape);

      createPartnerColumn(origMSTD, "FLAG_CATEGORY", "oldFLAG_CATEGORY", 4,
			  IPosition(4,tileShape(0),tileShape(1),1, tileShape(2)));
    }

    MSMainColumns mainCols(ms_p);

    // columns which depend on the number of frequency channels and may need to be regridded:
    // DATA, FLOAT_DATA, CORRECTED_DATA, MODEL_DATA, LAG_DATA, SIGMA_SPECTRUM,
    // WEIGHT_SPECTRUM, FLAG, and FLAG_CATEGORY    
    ArrayColumn<Complex> CORRECTED_DATACol =  mainCols.correctedData();
    ArrayColumn<Complex>* oldCORRECTED_DATAColP  = 0;
    ArrayColumn<Complex>  DATACol =  mainCols.data();
    ArrayColumn<Complex>* oldDATAColP = 0;
    ArrayColumn<float> FLOAT_DATACol =  mainCols.floatData();
    ArrayColumn<float>* oldFLOAT_DATAColP = 0;
    ArrayColumn<Complex> LAG_DATACol =  mainCols.lagData();
    ArrayColumn<Complex>* oldLAG_DATAColP = 0;
    ArrayColumn<Complex> MODEL_DATACol =  mainCols.modelData();
    ArrayColumn<Complex>* oldMODEL_DATAColP = 0;
    ArrayColumn<float> SIGMA_SPECTRUMCol =  mainCols.sigmaSpectrum();
    ArrayColumn<float>* oldSIGMA_SPECTRUMColP = 0;
    ArrayColumn<float> WEIGHT_SPECTRUMCol =  mainCols.weightSpectrum();
    ArrayColumn<float>* oldWEIGHT_SPECTRUMColP = 0;
    ArrayColumn<bool> FLAGCol =  mainCols.flag();
    ArrayColumn<bool>* oldFLAGColP = 0;
    ArrayColumn<bool> FLAG_CATEGORYCol =  mainCols.flagCategory();
    ArrayColumn<bool>* oldFLAG_CATEGORYColP = 0;

    if(needRegridding){

      if(doHanningSmooth){
	os << LogIO::NORMAL << "The following columns will be Hanning-smoothed before regridding: " <<  LogIO::POST;
	if(!DATACol.isNull()){
	  os << LogIO::NORMAL << " DATA ";
	}
	if(!CORRECTED_DATACol.isNull()){
	  os << LogIO::NORMAL << " CORRECTED_DATA " <<  LogIO::POST;
	}
	if(!LAG_DATACol.isNull()){
	  os << LogIO::NORMAL << " LAG_DATA ";
	}
	if(!FLOAT_DATACol.isNull()){
	  os << LogIO::NORMAL << " FLOAT_DATA ";
	}
	os << LogIO::POST;
      }

      // (create column objects for all "partners" of the array columns to be modified)
      if(!CORRECTED_DATACol.isNull()){
	oldCORRECTED_DATAColP = new ArrayColumn<Complex>(ms_p, "oldCORRECTED_DATA");
      }
      if(!DATACol.isNull()){
	oldDATAColP = new ArrayColumn<Complex>(ms_p, "oldDATA");
      }
      if(!FLOAT_DATACol.isNull()){
	oldFLOAT_DATAColP = new ArrayColumn<float>(ms_p, "oldFLOAT_DATA");
      }
      if(!LAG_DATACol.isNull()){
	oldLAG_DATAColP = new ArrayColumn<Complex>(ms_p, "oldLAG_DATA");
      }
      if(!MODEL_DATACol.isNull()){
	oldMODEL_DATAColP = new ArrayColumn<Complex>(ms_p, "oldMODEL_DATA");
      }
      if(!SIGMA_SPECTRUMCol.isNull()){
	oldSIGMA_SPECTRUMColP = new ArrayColumn<float>(ms_p, "oldSIGMA_SPECTRUM");
      }
      if(!WEIGHT_SPECTRUMCol.isNull()){
	oldWEIGHT_SPECTRUMColP = new ArrayColumn<float>(ms_p, "oldWEIGHT_SPECTRUM");
      }
      if(!FLAGCol.isNull()){
	oldFLAGColP = new ArrayColumn<bool>(ms_p, "oldFLAG");
      }
      if(!FLAG_CATEGORYCol.isNull()){
	oldFLAG_CATEGORYColP = new ArrayColumn<bool>(ms_p, "oldFLAG_CATEGORY");
      }
    } // end if needRegridding

    // administrational columns needed from the main table
    ScalarColumn<int> fieldIdCol = mainCols.fieldId();
    ScalarColumn<int> DDIdCol = mainCols.dataDescId();
    ScalarMeasColumn<MEpoch> mainTimeMeasCol = mainCols.timeMeas();
   
    // columns needed from subtables
    MSDataDescription ddtable=ms_p.dataDescription();
    MSDataDescColumns DDCols(ddtable);
    ScalarColumn<int> SPWIdCol = DDCols.spectralWindowId();

    // Loop 3: Apply to MAIN table rows
    
    //    cout << "Modifying main table ..." << endl;

    unsigned int nMainTabRows = ms_p.nrow();

    // create time-sorted index for main table access
    Vector<unsigned int> sortedI(nMainTabRows);
    {
      Vector<double> mainTimesV = mainCols.time().getColumn();
      GenSortIndirect<double>::sort(sortedI,mainTimesV);
    }

    // prepare progress meter
    float progress = 0.4;
    float progressStep = 0.4;
    if(ms_p.nrow()>1000000){
      progress = 0.2;
      progressStep = 0.2;
    }

    // prepare some regridding prerequisites
    FFTServer<float, Complex> fFFTServer; // for fftshift, if needed
 
    // start loop over main table
    for(unsigned int mainTabRowI=0; mainTabRowI<nMainTabRows; mainTabRowI++){
      
      unsigned int mainTabRow = sortedI(mainTabRowI); // i.e. mainTabRow is sorted in time

      //if(mainTabRow!=mainTabRowI){
      //  cout << "processing row " << mainTabRow << ", index " << mainTabRowI << endl;
      //}

      // For each MAIN table row, the FIELD_ID cell and the DATA_DESC_ID cell are read 
      int theFieldId = fieldIdCol(sortedI(mainTabRow));
      int theDataDescId = DDIdCol(sortedI(mainTabRow));
      // and the SPW_ID extracted from the corresponding row in the DATA_DESCRIPTION table.
      int theSPWId = SPWIdCol(theDataDescId);

      MEpoch theObsTime = mainTimeMeasCol(mainTabRow);
      
      //  The pair (theFieldId, theSPWId) is looked up in the "done table". 
      int iDone = -1;
      for (unsigned int i=0; i<oldSpwId.size(); i++){
	if(oldSpwId[i]==theSPWId && (oldFieldId[i]==theFieldId || phaseCenterFieldId>=-1)){
	  // if common phase center is given, treat all fields the same
	  iDone = i;
	  break;
	}
      }
      if(iDone<0){ // should not occur
	os << LogIO::SEVERE << "Internal error: Did not find regrid parameters for field ==" 
	   << theFieldId << " spw ==" <<  theSPWId << LogIO::POST;
	return 0;
      }
      
      
      if (DDIdCol(mainTabRow)!=newDataDescId[iDone]){
	// If the data description actually changed, then DATA_DESC_ID 
	//	of this main table row is set to the new value given in the "done" table
	DDIdCol.put(mainTabRow, newDataDescId[iDone]);
	
      }
      
      //Furthermore, if regrid[iDone] is true, the visibilities and all 
      // channel-number-dependent arrays need to be regridded.
      if(regrid[iDone]){

	bool doExtrapolate = false;

	// regrid the complex columns
	Array<Complex> yout;
	Array<bool> youtFlags;
	bool youtFlagsWritten(false);
	Array<Complex> yin;
	Array<bool> yinFlags((*oldFLAGColP)(mainTabRow));
	Array<bool> yinFlagsUnsmoothed;
	Array<Complex> yinIntermediate;
	Array<bool> yinFlagsIntermediate;
	if(doHanningSmooth){
	  yinFlagsUnsmoothed.assign(yinFlags);
	}

	Vector<double> xindd(xold[iDone].size());
	double theShift = 0.;

	if(transform[iDone]){

	  // create frequency machine for this time stamp
	  MFrequency::Ref fromFrame = MFrequency::Ref(fromFrameTypeV[iDone], MeasFrame(theFieldDirV[iDone], mObsPosV[iDone], theObsTime));
	  Unit unit(std::string("Hz"));
	  MFrequency::Convert freqTrans2(unit, fromFrame, outFrameV[iDone]);
	
	  if(method[iDone]==(int)useFFTShift || method[iDone]==(int)useLinIntThenFFTShift){
	    unsigned int centerChan = xold[iDone].size()/2;
	    theShift = freqTrans2(xold[iDone][centerChan]).get(unit).getValue() - xin[iDone][centerChan];
	    //cout << "the shift " << theShift << endl;
	    for(unsigned int i=0; i<xin[iDone].size(); i++){ // cannot use assign due to different data type
	      xindd[i] = xin[iDone][i];
	    }
	  }
	  else{
	    // transform from this timestamp to the one of the output SPW
	    for(unsigned int i=0; i<xindd.size(); i++){
	      xindd[i] = freqTrans2(xold[iDone][i]).get(unit).getValue();
	    }
	    // 	  if(mainTabRow==0){ // debug output
	    // 	    Int i = 25;
	    // 	    cout << "i " << i << " xin " << setprecision(9) << xin[iDone][i] << " xindd " << setprecision(9) << xindd[i] 
	    // 		 << " xout " << setprecision(9) << xout[iDone][i] << endl;
	    // 	    cout << "i " << i << " vradxin " << setprecision(9) << vrad(xin[iDone][i], regridVeloRestfrq) 
	    // 		 << " vradxindd " << setprecision(9) << vrad(xindd[i], regridVeloRestfrq)  
	    // 		 << " xout " << setprecision(9) << vrad(xout[iDone][i], regridVeloRestfrq) << endl;
	    // 	  }
	  }
	}
	else{ // no additional transformation of input grid
	  for(unsigned int i=0; i<xin[iDone].size(); i++){ // cannot use assign due to different data type
	    xindd[i] = xin[iDone][i];
	  }
	}


	double relShift = 0.;
	InterpolateArray1D<double,Complex>::InterpolationMethod  methodC = InterpolateArray1D<double,Complex>::linear; // the default
	InterpolateArray1D<double,float>::InterpolationMethod  methodF = InterpolateArray1D<double,float>::linear;

	if(fabs(theShift)>0. && 
	   (method[iDone]==(int)useFFTShift || method[iDone]==(int)useLinIntThenFFTShift)
	   ){
	  int endChan = xout[iDone].size()-1;
	  if(endChan<=0){
	    os << LogIO::SEVERE << "Internal error: Cannot regrid a single-channel SPW using FFTshift" << LogIO::POST;
	    return 0;
	  }
	  double chanWidth = xout[iDone][1] - xout[iDone][0];
	  relShift = -theShift/(xout[iDone][endChan] - xout[iDone][0] + chanWidth);
	  //cout << "the relshift " << relShift << endl;
	}
	else{
	  methodC = (InterpolateArray1D<double,Complex>::InterpolationMethod) method[iDone];
	  methodF = (InterpolateArray1D<double,float>::InterpolationMethod) method[iDone];
	}

	if(!CORRECTED_DATACol.isNull()){
	  yin.assign((*oldCORRECTED_DATAColP)(mainTabRow));

	  // hanning smooth if requested
	  if(doHanningSmooth){

	    // copy yin to yinUnsmoothed 
	    Array<Complex> yinUnsmoothed;
	    yinUnsmoothed.assign(yin);

	    Smooth<Complex>::hanning(yin, // the output
				     yinFlags, // the output flags
				     yinUnsmoothed, // the input
				     yinFlagsUnsmoothed, // the input flags
				     false);  // for flagging: good is not true
	  }
	  
	  if(method[iDone]==(int)useLinIntThenFFTShift){
	    // first interpolate to equidistant grid at initial timestamp
	    InterpolateArray1D<double,Complex>::interpolate(yinIntermediate, // the new visibilities
							    yinFlagsIntermediate, // the new flags
							    xout[iDone], // the new channel centers (for the output SPW timestamp)
							    xindd, // the old channel centers 
							    yin, // the old visibilities 
							    yinFlags,// the old flags
							    methodC, // the interpol method
							    false, // for flagging: good is not true
							    doExtrapolate // do not extrapolate
							    );	    
	    // shift from this timestamp to the output SPW timestamp
	    fFFTServer.fftshift(yout, youtFlags, yinIntermediate, yinFlagsIntermediate, 
				1, // axis 1 of the array is the polarisation axis 
				relShift, 
				false, // for flagging: good is not true
				false);

	  }
	  else if(method[iDone]==(int)useFFTShift){
	    // shift from this timestamp to the output SPW timestamp
	    fFFTServer.fftshift(yout, youtFlags, yin, yinFlags, 
				1, // axis 1 of the array is the polarisation axis 
				relShift, 
				false, // for flagging: good is not true
				false);
	  }
	  else{
	    InterpolateArray1D<double,Complex>::interpolate(yout, // the new visibilities
							    youtFlags, // the new flags
							    xout[iDone], // the new channel centers
							    xindd, // the old channel centers
							    yin, // the old visibilities 
							    yinFlags,// the old flags
							    methodC, // the interpol method
							    false, // for flagging: good is not true
							    doExtrapolate // do not extrapolate
							    );
	  }

	  CORRECTED_DATACol.put(mainTabRow, yout);
	  if(!youtFlagsWritten){ 
	    FLAGCol.put(mainTabRow, youtFlags);
	    youtFlagsWritten = true;
	  }
	}
	if(!DATACol.isNull()){
	  yin.assign((*oldDATAColP)(mainTabRow));
	  if(doHanningSmooth){
	    Array<Complex> yinUnsmoothed;
	    yinUnsmoothed.assign(yin);

	    Smooth<Complex>::hanning(yin, yinFlags, yinUnsmoothed, yinFlagsUnsmoothed, false);
	  }

	  if(method[iDone]==(int)useLinIntThenFFTShift){
	    InterpolateArray1D<double,Complex>::interpolate(yinIntermediate, yinFlagsIntermediate, xout[iDone],
							    xindd, yin, yinFlags,
							    methodC, false, doExtrapolate);
	    fFFTServer.fftshift(yout, youtFlags, yinIntermediate, yinFlagsIntermediate, 
				1, relShift, false, false);

	  }
	  else if(method[iDone]==(int)useFFTShift){
	    fFFTServer.fftshift(yout, youtFlags, yin, yinFlags, 
				1, relShift, false, false);
	  }
	  else{
	    InterpolateArray1D<double,Complex>::interpolate(yout, youtFlags, xout[iDone],
							    xindd, yin, yinFlags,
							    methodC, false, doExtrapolate);
	  }

	  DATACol.put(mainTabRow, yout);
	  if(!youtFlagsWritten){ 
	    FLAGCol.put(mainTabRow, youtFlags);
	    youtFlagsWritten = true;
	  }	  
	}
	if(!LAG_DATACol.isNull()){
	  yin.assign((*oldLAG_DATAColP)(mainTabRow));
	  if(doHanningSmooth){ 
	    Array<Complex> yinUnsmoothed;
	    yinUnsmoothed.assign(yin);

	    Smooth<Complex>::hanning(yin, yinFlags, yinUnsmoothed, yinFlagsUnsmoothed, false);
	  }
	  if(method[iDone]==(int)useLinIntThenFFTShift){
	    InterpolateArray1D<double,Complex>::interpolate(yinIntermediate, yinFlagsIntermediate, xout[iDone],
							    xindd, yin, yinFlags,
							    methodC, false, doExtrapolate);
	    fFFTServer.fftshift(yout, youtFlags, yinIntermediate, yinFlagsIntermediate, 
				1, relShift, false, false);

	  }
	  else if(method[iDone]==(int)useFFTShift){
	    fFFTServer.fftshift(yout, youtFlags, yin, yinFlags, 
				1, relShift, false, false);
	  }
	  else{
	    InterpolateArray1D<double,Complex>::interpolate(yout, youtFlags, xout[iDone],
							    xindd, yin, yinFlags,
							    methodC, false, doExtrapolate);
	  }

	  LAG_DATACol.put(mainTabRow, yout);
	}
	if(!MODEL_DATACol.isNull()){
	  yin.assign((*oldMODEL_DATAColP)(mainTabRow));

	  if(method[iDone]==(int)useLinIntThenFFTShift){
	    InterpolateArray1D<double,Complex>::interpolate(yinIntermediate, yinFlagsIntermediate, xout[iDone],
							    xindd, yin, yinFlags,
							    methodC, false, doExtrapolate);
	    fFFTServer.fftshift(yout, youtFlags, yinIntermediate, yinFlagsIntermediate, 
				1, relShift, false, false);

	  }
	  else if(method[iDone]==(int)useFFTShift){
	    fFFTServer.fftshift(yout, youtFlags, yin, yinFlags, 
				1, relShift, false, false);
	  }
	  else{
	    InterpolateArray1D<double,Complex>::interpolate(yout, youtFlags, xout[iDone],
							    xindd, yin, yinFlags,
							    methodC, false, doExtrapolate);
	  }

	  MODEL_DATACol.put(mainTabRow, yout);
	  if(!youtFlagsWritten){ 
	    FLAGCol.put(mainTabRow, youtFlags);
	    youtFlagsWritten = true;
	  }
	}
	
	// regrid the Float columns
	Array<float> yinf;
	Array<float> youtf;
	Array<float> fYinIntermediate;
	if(!FLOAT_DATACol.isNull()){
	  yinf.assign((*oldFLOAT_DATAColP)(mainTabRow));
	  if(doHanningSmooth){
	    Array<float> yinfUnsmoothed;
	    yinfUnsmoothed.assign(yinf);

	    Smooth<float>::hanning(yinf, yinFlags, yinfUnsmoothed, yinFlagsUnsmoothed, false);
	  }

	  if(method[iDone]==(int)useLinIntThenFFTShift){
	    InterpolateArray1D<double,float>::interpolate(fYinIntermediate, yinFlagsIntermediate, xout[iDone],
							  xindd, yinf, yinFlags,
							  methodF, false, doExtrapolate);
	    fFFTServer.fftshift(youtf, youtFlags, fYinIntermediate, yinFlagsIntermediate, 
				1, relShift, false);

	  }
	  else if(method[iDone]==(int)useFFTShift){
	    fFFTServer.fftshift(youtf, youtFlags, yinf, yinFlags, 
				1, relShift, false);
	  }
	  else{
	    InterpolateArray1D<double, float>::interpolate(youtf, youtFlags, xout[iDone], xindd,
							   yinf, yinFlags, methodF, false, doExtrapolate);
	  }

	  FLOAT_DATACol.put(mainTabRow, youtf);
	  if(!youtFlagsWritten){ 
	    FLAGCol.put(mainTabRow, youtFlags);
	    youtFlagsWritten = true;
	  }
	}

	if(!SIGMA_SPECTRUMCol.isNull()){
	  yinf.assign((*oldSIGMA_SPECTRUMColP)(mainTabRow));
	  InterpolateArray1D<double, float>::interpolate(youtf, youtFlags, xout[iDone], xindd,
							 yinf, yinFlags, methodF, false, doExtrapolate);
	  SIGMA_SPECTRUMCol.put(mainTabRow, youtf);
	}
	if(!WEIGHT_SPECTRUMCol.isNull() && oldWEIGHT_SPECTRUMColP->isDefined(mainTabRow)){ // required column, but can be empty
	  yinf.assign((*oldWEIGHT_SPECTRUMColP)(mainTabRow));
	  InterpolateArray1D<double, float>::interpolate(youtf, youtFlags, xout[iDone],
                                                         xindd, yinf, yinFlags,
                                                         methodF, false, doExtrapolate);
	  WEIGHT_SPECTRUMCol.put(mainTabRow, youtf);
	}
	
	// deal with FLAG_CATEGORY
	// note: FLAG_CATEGORY is a required column, but it can be undefined (empty)
	
	if(FLAG_CATEGORYCol.isDefined(mainTabRow)){
	  Array<bool> flagCat((*oldFLAG_CATEGORYColP)(mainTabRow));
	  IPosition flagCatShape = (*oldFLAG_CATEGORYColP).shape(mainTabRow);
	  int nCorrelations = flagCatShape(0); // get the dimension of the first axis
	  int nChannels = flagCatShape(1); // get the dimension of the second axis
	  int nCat = flagCatShape(2); // the dimension of the third axis ==
                                      // number of categories
	  int nOutChannels = xout[iDone].size();
	  
	  Vector<float> dummyYin(nChannels);
	  Vector<float> dummyYout(nOutChannels);
	  Array<bool> flagCatOut(IPosition(3, nCorrelations, nOutChannels, nCat));
	  
	  for(int i=0; i<nCat; i++){
	    IPosition start(0,0,i), length (nCorrelations,nChannels,i), stride (1,1,0);
	    Slicer slicer (start, length, stride, Slicer::endIsLast);
	    yinFlags.assign(flagCat(slicer));
	    InterpolateArray1D<double, float>::interpolate(dummyYout, youtFlags,
                                                           xout[iDone], xindd, 
							   dummyYin, yinFlags,
                                                           methodF, false, false);
	    // write the slice to the array flagCatOut
	    for(int j=0; j<nCorrelations; j++){
	      for(int k=0; k<nOutChannels; k++){
		flagCatOut(IPosition(3, j, k, i)) = youtFlags(IPosition(2,j,k));
	      }
	    }
	  }
	  
	  FLAG_CATEGORYCol.put(mainTabRow, flagCatOut);
	  
	}
	
	msModified = true;
	
      } // end if regridding necessary

      if(mainTabRow>nMainTabRows*progress){
	cout << "regridSpw progress: " << progress*100 << "% processed ... " << endl;
	progress += progressStep;
      }
      
    } // end loop over main table rows
    cout << "regridSpw progress: 100% processed." << endl;

    if(msModified){
      if(needRegridding){

	// remove the "partner" columns
	if(!CORRECTED_DATACol.isNull()){
	  ms_p.removeColumn("oldCORRECTED_DATA");
	}
	if(!DATACol.isNull()){
	  ms_p.removeColumn("oldDATA");
	}
	if(!FLOAT_DATACol.isNull()){
	  ms_p.removeColumn("oldFLOAT_DATA");
	}
	if(!LAG_DATACol.isNull()){
	  ms_p.removeColumn("oldLAG_DATA");
	}
	if(!MODEL_DATACol.isNull()){
	  ms_p.removeColumn("oldMODEL_DATA");
	}
	if(!SIGMA_SPECTRUMCol.isNull()){
	  ms_p.removeColumn("oldSIGMA_SPECTRUM");
	}
	if(!WEIGHT_SPECTRUMCol.isNull()){
	  ms_p.removeColumn("oldWEIGHT_SPECTRUM");
	}
	if(!FLAGCol.isNull()){
	  ms_p.removeColumn("oldFLAG");
	} 
	if(!FLAG_CATEGORYCol.isNull()){
	  ms_p.removeColumn("oldFLAG_CATEGORY");
	}
      }
      
      //
      // If all scratch columns are in the new MS, set the CHANNEL_SELECTION
      // keyword for the MODEL_DATA column.  This is apparently used
      // in at least imager to decide if MODEL_DATA and CORRECTED_DATA
      // columns should be initialized or not.
      //
      if (!CORRECTED_DATACol.isNull() && !MODEL_DATACol.isNull()){
	MSSpWindowColumns msSpW(ms_p.spectralWindow());
	int nSpw=ms_p.spectralWindow().nrow();
	if(nSpw==0) nSpw=1;
	Matrix<int> selection(2,nSpw);
	selection.row(0)=0; //start
	selection.row(1)=msSpW.numChan().getColumn();
	ArrayColumn<Complex> mcd(ms_p,MS::columnName(MS::MODEL_DATA));
	mcd.rwKeywordSet().define("CHANNEL_SELECTION",selection);
      }

      ms_p.flush();
      rval = 1; // successful modification
    }
    return rval;

  }


  bool SubMS::createPartnerColumn(TableDesc& modMSTD,
				  const std::string& oldName,
				  const std::string& newName,
				  const int& hypercolumnDim,
				  const IPosition& tileShape
				  ){
    bool rval = false;
    if(modMSTD.isColumn(oldName)){
      // get the old column desc
      ColumnDesc myColDesc(modMSTD.columnDesc(oldName));
      // move the column away
      ms_p.renameColumn(newName, oldName);
      // rename the hypercolumn
      std::string hcName(myColDesc.dataManagerGroup());
      std::string oldHcName = hcName;
      std::string newHcName = hcName + "B";
      if(!oldHcName.empty() && ms_p.actualTableDesc().isHypercolumn(oldHcName)){
	ms_p.renameHypercolumn(newHcName, oldHcName);
      }
      // rename the datamanager
      DataManager* myDM = ms_p.findDataManager(oldHcName);
      ((TiledStMan*) myDM)->setDataManagerName(newHcName);
      // create new hypercolumn and a new column with new data manager
      TiledShapeStMan*  tiledStMan = new TiledShapeStMan(oldHcName, tileShape);
      ms_p.addColumn(myColDesc, *tiledStMan);
      modMSTD.defineHypercolumn(oldHcName, hypercolumnDim, stringToVector(oldName));

      rval = true;
    }
    return rval;
  }


  bool SubMS::regridChanBounds(Vector<double>& newChanLoBound,
			       Vector<double>& newChanHiBound,
			       const double regridCenterC,
			       const double regridBandwidth,
			       const double regridChanWidthC,
			       const double regridVeloRestfrq,
			       const std::string regridQuant,
			       const Vector<double>& transNewXinC,
			       const Vector<double>& transCHAN_WIDTHC,
			       std::string& message,
			       const bool centerIsStartC,
			       const bool startIsEndC,
			       const int nchanC,
			       const int width,
			       const int startC
			       ){
    ostringstream oss;

//     cout << "regridCenterC " <<  regridCenterC << " regridBandwidth " << regridBandwidth 
//  	 << " regridChanWidthC " << regridChanWidthC << endl;
//     cout << " nchanC " << nchanC << " width " << width << " startC " << startC << endl;
//     cout << " regridQuant " << regridQuant << " centerIsStartC " <<  centerIsStartC << " startIsEndC " << startIsEndC << endl;
    

    Vector<double> transNewXin(transNewXinC);
    Vector<double> transCHAN_WIDTH(transCHAN_WIDTHC);
    bool centerIsStart = centerIsStartC;
    bool startIsEnd = startIsEndC;
    double regridChanWidth = regridChanWidthC;
    double regridCenter = regridCenterC;
    int nchan = nchanC;
    int start = startC;

    int oldNUM_CHAN = transNewXin.size();


    // detect spectral windows defined with descending frequency
    bool isDescending=false;
    for(unsigned int i=1; i<transNewXin.size(); i++){
      if(transNewXin(i)<transNewXin(i-1)){
	isDescending = true;
      }
      else if(isDescending){ // i.e. descending was detected but now we encounter ascending
	oss << "Channel frequencies are neither in ascending nor in descending order. Cannot process.";
	message = oss.str();
	return false;
      }	
    }

    if(isDescending){ // need to reverse the order for processing and later reverse the result
      //cout << "SPW has descending order ..." << endl;
      unsigned int n = transNewXin.size();
      Vector<double> tempF, tempW;
      tempF.assign(transNewXin);
      tempW.assign(transCHAN_WIDTH);
      for(unsigned int i=0; i<n; i++){
	transNewXin(i) = tempF(n-1-i);
	transCHAN_WIDTH(i) = tempW(n-1-i);
	//cout << "i f w " << i << " " << transNewXin(i) << " " << transCHAN_WIDTH(i) << endl;
      }
      // also need to adjust the start values 
      if(startC>=0){
	start = n-1-startC;
	if(centerIsStartC){
	  startIsEnd = !startIsEnd;
	}
      }
      //}
    }

    // verify regridCenter, regridBandwidth, and regridChanWidth 
    // Note: these are in the units corresponding to regridQuant!
    
    if(regridQuant=="chan"){ ////////////////////////
      // channel numbers ...
      int regridCenterChan = -1;
      int regridBandwidthChan = -1;
      int regridChanWidthChan = -1;

      if(regridCenter<-1E30){ // not set
	// find channel center closest to center of bandwidth
	long double BWCenterF = (transNewXin[0]+transNewXin[oldNUM_CHAN-1])/2.;
	for(int i=0; i<oldNUM_CHAN; i++){
	  if(transNewXin[i] >= BWCenterF){
	    regridCenterChan = i;
	    break;
	  }
	}
	centerIsStart = false;
      }
      else if(0. <= regridCenter && regridCenter < double(oldNUM_CHAN)){ // valid input
	regridCenterChan = (int) floor(regridCenter);
      }
      else { // invalid
	if(centerIsStart){
	  oss << "SPW start ";
	}
	else{
	  oss << "SPW center ";
	}
	oss << regridCenter << " outside valid range which is "
	    << 0 << " - " << oldNUM_CHAN-1 <<".";
	message = oss.str();
	return false;
      }  
      
      if(regridBandwidth<=0.|| nchan>0){ // not set or nchan set
	if(nchan>0){
	  regridBandwidthChan = nchan;
	}
	else{
	  regridBandwidthChan = oldNUM_CHAN;
	}
      }
      else{
	regridBandwidthChan = (int) floor(regridBandwidth);
      }

      if(centerIsStart){
	if(startIsEnd){
	  regridCenterChan = regridCenterChan - regridBandwidthChan/2;
	}
	else{
	  regridCenterChan = regridCenterChan + regridBandwidthChan/2;
	}
	centerIsStart = false;
      }

      if(regridCenterChan-regridBandwidthChan/2 < 0) { // center too close to lower edge
	regridBandwidthChan = 2 * regridCenterChan + 1;
	oss << " *** Requested output SPW width too large." << endl;
      }
      if( oldNUM_CHAN < regridCenterChan+regridBandwidthChan/2){  // center too close to upper edge
	regridBandwidthChan = 2*(oldNUM_CHAN - regridCenterChan);
	oss << " *** Requested output SPW width too large." << endl;
      } 
      
      if(regridChanWidth < 1.){
	regridChanWidthChan = 1;
      }
      else if(regridChanWidth > double(regridBandwidthChan)){
	regridChanWidthChan = regridBandwidthChan; // i.e. SPW = a single channel
	oss << " *** Requested output channel width too large. Adjusted to maximum possible value." << endl;
      }
      else { // valid input
	regridChanWidthChan = (int) floor(regridChanWidth);
	if(nchan>0){
	  regridBandwidthChan = nchan * regridChanWidthChan;
	}
      }
      
      if(regridBandwidthChan != floor(regridBandwidth)){
	oss << " *** Output SPW width set to " << regridBandwidthChan << " original channels" << endl;
	oss << "     in an attempt to keep center of output SPW close to center of requested SPW." << endl;
      } 
      
      // calculate newChanLoBound and newChanHiBound from regridCenterChan, regridBandwidthChan, and regridChanWidthChan
      int bwLowerEndChan = regridCenterChan - regridBandwidthChan/2;
      int bwUpperEndChan = bwLowerEndChan + regridBandwidthChan - 1;
      int numNewChanDown = 0;
      int numNewChanUp = 0;
      
      if(regridChanWidthChan == regridBandwidthChan){ // only one new channel
	newChanLoBound.resize(1);
	newChanHiBound.resize(1);
	newChanLoBound[0] = transNewXin[bwLowerEndChan]-transCHAN_WIDTH[bwLowerEndChan]/2.;
	newChanHiBound[0] = transNewXin[bwUpperEndChan]+transCHAN_WIDTH[bwUpperEndChan]/2.;
	numNewChanUp = 1;
      }
      else { // have more than one new channel
	// Need to accomodate the possibility that the original channels are
	// not contiguous!

        // the numbers of the Channels from which the lower bounds will be taken for the new channels 
	vector<int> loNCBup;
	// starting from the central channel going up
	vector<int> hiNCBup; // the numbers of the Channels from which the high
                             // bounds will be taken for the new channels
	// starting from the central channel going up
	vector<int> loNCBdown; // the numbers of the Channels from which the
                               // lower bounds will be taken for the new
                               // channels
	// starting from the central channel going down
	vector<int> hiNCBdown; // the numbers of the Channels from which the
                               // high bounds will be taken for the new
                               // channels
	// starting from the central channel going down
	//    Want to keep the center of the center channel at the center of
	//    the new center channel if the bandwidth is an odd multiple of the
        //    new channel width 
	//    otherwise the center channel is the lower edge of the new center channel
	int startChan;
	long double tnumChan = regridBandwidthChan/regridChanWidthChan;
	if((int)tnumChan % 2 != 0 ){
          // odd multiple 
	  startChan = regridCenterChan-regridChanWidthChan/2;
	}
	else{
	  startChan = regridCenterChan;
	}
	for(int i=startChan; i<=bwUpperEndChan; i+=regridChanWidthChan){ // upper half
	  loNCBup.push_back(i);
	  if(i+regridChanWidthChan-1<=bwUpperEndChan){
            // can go one more normal step up
	    hiNCBup.push_back(i+regridChanWidthChan-1);
	  }
	  else{
            // create narrower channels at the edges if necessary
	    oss << " *** Last channel at upper edge of new SPW made only " << bwUpperEndChan-i+1 
		<< " original channels wide to fit given total bandwidth." << endl;
	    hiNCBup.push_back(bwUpperEndChan);
	  }
	}

        // lower half
	for(int i=startChan - 1; i>=bwLowerEndChan; i-=regridChanWidthChan){
	  hiNCBdown.push_back(i);
	  if(i-regridChanWidthChan+1>=bwLowerEndChan){
            // can go one more normal step down
	    loNCBdown.push_back(i-regridChanWidthChan+1);
	  }
	  else{
            // create narrower channels at the edges if necessary
	    oss << " *** First channel at lower edge of new SPW made only " << i-bwLowerEndChan+1 
		<< " original channels wide to fit given total bandwidth." << endl;
	    loNCBdown.push_back(bwLowerEndChan);
	  }
	}

        // the number of channels below the central one
	numNewChanDown = loNCBdown.size();

        // the number of channels above and including the central one
	numNewChanUp = loNCBup.size();

	newChanLoBound.resize(numNewChanDown+numNewChanUp);
	newChanHiBound.resize(numNewChanDown+numNewChanUp);
	for(int i=0; i<numNewChanDown; i++){
	  int k = numNewChanDown-i-1; // need to assign in reverse
	  newChanLoBound[i] = transNewXin[loNCBdown[k]] -
            transCHAN_WIDTH[loNCBdown[k]]/2.; 
	  newChanHiBound[i] = transNewXin[hiNCBdown[k]] +
            transCHAN_WIDTH[hiNCBdown[k]]/2.;
	}
	for(int i=0; i<numNewChanUp; i++){
	  newChanLoBound[i+numNewChanDown] = transNewXin[loNCBup[i]] -
            transCHAN_WIDTH[loNCBup[i]]/2.;
	  newChanHiBound[i+numNewChanDown] = transNewXin[hiNCBup[i]] +
            transCHAN_WIDTH[hiNCBup[i]]/2.;
	}
      } // end if 

      oss << " New channels defined based on original channels" << endl
	  << " Central channel contains original channel " <<  regridCenterChan << endl 
	  << " Channel width = " << regridChanWidthChan
          << " original channels" << endl
	  << " Total width of SPW = " <<  regridBandwidthChan << " original channels == " 
	  << numNewChanDown + numNewChanUp << " new channels" << endl;

      unsigned int nc = newChanLoBound.size();
      oss << " Total width of SPW (in output frame) = " << newChanHiBound[nc-1] - newChanLoBound[0] 
	  << " Hz" << endl;
      oss << " Lower edge = " << newChanLoBound[0] << " Hz,"
	  << " upper edge = " << newChanHiBound[nc-1] << " Hz" << endl;

      if(isDescending){ 
	Vector<double> tempL, tempU;
	tempL.assign(newChanLoBound);
	tempU.assign(newChanHiBound);
	for(unsigned int i=0; i<nc; i++){
	  newChanLoBound(i) = tempL(nc-1-i);
	  newChanHiBound(i) = tempU(nc-1-i);
	}
      }

      message = oss.str();

      return true;
    }
    else { // we operate on real numbers /////////////////
      // first transform them to frequencies
      long double regridCenterF = -1.; // initialize as "not set"
      long double regridBandwidthF = -1.;
      long double regridChanWidthF = -1.;

      if(regridQuant=="vrad"){ ///////////////
	// radio velocity ...
	// need restfrq
	if(regridVeloRestfrq<-1E30){ // means "not set"
	  oss << "Parameter \"restfreq\" needs to be set if regrid_quantity==vrad. Cannot proceed with regridSpw ..."; 
	  message = oss.str();
	  return false;
	}
	else if(regridVeloRestfrq < 0. || regridVeloRestfrq > 1E30){
	  oss << "Parameter \"restfreq\" value " << regridVeloRestfrq << " is invalid.";
	  message = oss.str();
	  return false;
	}	  
	long double regridCenterVel;
	if(regridCenter>-C::c){
          // (we deal with invalid values later)
	  if(centerIsStart){
	    double tcWidth;
	    if(regridChanWidth > 0.){
	      tcWidth = regridChanWidth;
	    }
	    else{
	      tcWidth = vrad(transNewXin[0]-transCHAN_WIDTH[0]/2.,regridVeloRestfrq)
		- vrad(transNewXin[0]+transCHAN_WIDTH[0]/2.,regridVeloRestfrq);
	    }
	    if(startIsEnd){ // start is the center of the last channel (in freq)
	      regridCenter -= tcWidth/2.;
	    }
	    else{ // start is the center of the first channel (in freq)
	      regridCenter += tcWidth/2.;
	    }
	  }

	  regridCenterF = freq_from_vrad(regridCenter,regridVeloRestfrq);

	  regridCenterVel = regridCenter;
	}
	else{ // center was not specified
	  regridCenterF = (transNewXin[0]+transNewXin[oldNUM_CHAN-1])/2.;
	  regridCenterVel = vrad(regridCenterF,regridVeloRestfrq);
	  centerIsStart = false;
	}
	if(nchan>0){
	  if(regridChanWidth > 0.){
	    long double chanUpperEdgeF = freq_from_vrad(regridCenterVel - regridChanWidth/2.,
						   regridVeloRestfrq);
	    regridChanWidthF = 2.* (chanUpperEdgeF - regridCenterF); 
	  }
	  else{ // take channel width from first channel
	    regridChanWidthF = transCHAN_WIDTH[0];
	  }
	  regridBandwidthF = nchan*regridChanWidthF;
	  // can convert start to center
	  if(centerIsStart){
	    if(startIsEnd){
	      regridCenterF = regridCenterF - regridBandwidthF/2.;
	    }
	    else{
	      regridCenterF = regridCenterF + regridBandwidthF/2.;
	    }
	    centerIsStart = false;
	  }
	}
	else if(regridBandwidth > 0.){
	  // can convert start to center
	  if(centerIsStart){
	    if(startIsEnd){
	      regridCenterVel = regridCenter + regridBandwidth/2.;
	    }
	    else{
	      regridCenterVel = regridCenter - regridBandwidth/2.;
	    }
	    regridCenterF = freq_from_vrad(regridCenterVel,regridVeloRestfrq);
	    centerIsStart = false;
	  }
	  long double bwUpperEndF = freq_from_vrad(regridCenterVel - regridBandwidth/2.,
                                              regridVeloRestfrq);
	  regridBandwidthF = 2.* (bwUpperEndF - regridCenterF); 
	}
	if(regridChanWidth > 0. && regridChanWidthF<0.){
	  long double chanUpperEdgeF = freq_from_vrad(regridCenterVel - regridChanWidth/2.,
						  regridVeloRestfrq);
	  regridChanWidthF = 2.* (chanUpperEdgeF - freq_from_vrad(regridCenterVel, regridVeloRestfrq));
	}
      }
      else if(regridQuant=="vopt"){ ///////////
	// optical velocity ...
	// need restfrq
	if(regridVeloRestfrq < -1E30){ // means "not set"
	  oss << "Parameter \"restfreq\" needs to be set if regrid_quantity==vopt. Cannot proceed with regridSpw ...";
	  message = oss.str();
	  return false;
	}
	else if(regridVeloRestfrq <= 0. || regridVeloRestfrq > 1E30){
	  oss << "Parameter \"restfreq\" value " << regridVeloRestfrq
              << " is invalid."; 
	  message = oss.str();
	  return false;
	}
	long double regridCenterVel;
	if(regridCenter > -C::c){
	  if(centerIsStart){
	    double tcWidth;
	    if(regridChanWidth > 0.){
	      tcWidth = regridChanWidth;
	    }
	    else{
	      tcWidth = vopt(transNewXin[0]-transCHAN_WIDTH[0]/2.,regridVeloRestfrq)
		- vopt(transNewXin[0]+transCHAN_WIDTH[0]/2.,regridVeloRestfrq);
	    }
	    if(startIsEnd){ // start is the center of the last channel (in freq)
	      regridCenter -= tcWidth/2.;
	    }
	    else{ // start is the center of the first channel (in freq)
	      regridCenter += tcWidth/2.;
	    }
	  }
          // (we deal with invalid values later)
	  regridCenterF = freq_from_vopt(regridCenter,regridVeloRestfrq);
	  regridCenterVel = regridCenter;
	}
	else{ // center was not specified
	  regridCenterF = (transNewXin[0]-transCHAN_WIDTH[0]+transNewXin[oldNUM_CHAN-1]+transCHAN_WIDTH[oldNUM_CHAN-1])/2.;
	  regridCenterVel = vopt(regridCenterF,regridVeloRestfrq);
	  centerIsStart = false;
	}
	if(nchan>0){
	  long double cw;
	  long double divbytwo = 0.5;
	  if(centerIsStart){
	    divbytwo = 1.;
	  }
	  if(regridChanWidth > 0.){
	    cw = regridChanWidth;
	  }
	  else{ // determine channel width from first channel
	    long double upEdge = vopt(transNewXin[0]-transCHAN_WIDTH[0],regridVeloRestfrq);
	    long double loEdge = vopt(transNewXin[0]+transCHAN_WIDTH[0],regridVeloRestfrq);
	    cw = abs(upEdge-loEdge); 
	  }
	  long double bwUpperEndF = 0.;
	  if(centerIsStart && !startIsEnd){ // start is end in velocity
	    bwUpperEndF = freq_from_vopt(regridCenterVel - (long double)nchan*cw*divbytwo,
					 regridVeloRestfrq);
	  }
	  else{
	    bwUpperEndF = freq_from_vopt(regridCenterVel + (long double)nchan*cw*divbytwo,
					 regridVeloRestfrq);
	  }
	  regridBandwidthF = abs(bwUpperEndF-regridCenterF)/divbytwo; 
	  // can convert start to center
	  if(centerIsStart){
	    if(startIsEnd){
	      regridCenterVel = regridCenterVel + (long double)nchan*cw/2.;
	    }
	    else{
	      regridCenterVel = regridCenterVel - (long double)nchan*cw/2.;
	    }
	    regridCenterF = freq_from_vopt(regridCenterVel,regridVeloRestfrq);
	    centerIsStart = false;
	  }
	  nchan=0; // indicate that nchan should not be used in the following
	}
	else if(regridBandwidth > 0.){
	  // can convert start to center
	  if(centerIsStart){
	    if(startIsEnd){
	      regridCenterVel = regridCenter + regridBandwidth/2.;
	    }
	    else{
	      regridCenterVel = regridCenter - regridBandwidth/2.;
	    }
	    regridCenterF = freq_from_vopt(regridCenterVel,regridVeloRestfrq);
	    centerIsStart = false;
	  }
	  long double bwUpperEndF =  freq_from_vopt(regridCenterVel - regridBandwidth/2.,
                                               regridVeloRestfrq);
	  regridBandwidthF = 2.* (bwUpperEndF- regridCenterF); 
	}
	if(regridChanWidth > 0. && regridChanWidthF<0.){
	  long double chanUpperEdgeF = freq_from_vopt(regridCenterVel - regridChanWidth/2.,
                                                 regridVeloRestfrq);
	  regridChanWidthF = 2.* (chanUpperEdgeF - freq_from_vopt(regridCenterVel,regridVeloRestfrq)); 
	}
      } 
      else if(regridQuant=="freq"){ ////////////////////////
	if(width>0){ // width parameter overrides regridChanWidth
	  regridChanWidth = width*transCHAN_WIDTH[0];
	}
	if(start>=0){
	  int firstChan = start;
	  if(start >= (int)transNewXin.size()){
	    oss << " *** Parameter start exceeds total number of channels which is "
		<< transNewXin.size() << ". Set to 0." << endl;
	    firstChan = 0;
	    startIsEnd = false;
	  }
	  if(startIsEnd){
	    regridCenter = transNewXin[firstChan]+transCHAN_WIDTH[firstChan]/2.;
	  }
	  else{
	    regridCenter = transNewXin[firstChan]-transCHAN_WIDTH[firstChan]/2.;
	  }
	  centerIsStart = true;
	}
	else{
	  if(centerIsStart){ // start is the center of the first channel
	    double tcWidth;
	    if(regridChanWidth > 0.){ 
	      tcWidth = regridChanWidth;
	    }
	    else{
	      tcWidth = transCHAN_WIDTH[0];
	    }
	    if(startIsEnd){
	      regridCenter += tcWidth/2.;
	    }
	    else{
	      regridCenter -= tcWidth/2.;
	    }
	  }
	}
	regridCenterF = regridCenter;
	regridBandwidthF = regridBandwidth;
	regridChanWidthF = regridChanWidth;
      }
      else if(regridQuant=="wave"){ ///////////////////////
	// wavelength ...
	long double regridCenterWav;
	if(regridCenter > 0.){
	  if(centerIsStart){
	    double tcWidth;
	    if(regridChanWidth > 0.){
	      tcWidth = regridChanWidth;
	    }
	    else{
	      tcWidth = lambda(transNewXin[0]-transCHAN_WIDTH[0]/2.)
		- lambda(transNewXin[0]+transCHAN_WIDTH[0]/2.);
	    }
	    if(startIsEnd){ // start is the center of the last channel (in freq)
	      regridCenter -= tcWidth/2.;
	    }
	    else{ // start is the center of the first channel (in freq)
	      regridCenter += tcWidth/2.;
	    }
	  }
	  regridCenterF = freq_from_lambda(regridCenter); 
	  regridCenterWav = regridCenter;
	}
	else{ // center was not specified
	  regridCenterF = (transNewXin[0] + transNewXin[oldNUM_CHAN-1])/2.;
	  regridCenterWav = lambda(regridCenterF);
	  centerIsStart = false;
	}
	if(nchan>0){
	  long double cw;
	  long double divbytwo = 0.5;
	  if(centerIsStart){
	    divbytwo = 1.;
	  }
	  if(regridChanWidth > 0.){
	    cw = regridChanWidth;
	  }
	  else{ // determine channel width from first channel
	    long double upEdge = lambda(transNewXin[0]-transCHAN_WIDTH[0]);
	    long double loEdge = lambda(transNewXin[0]+transCHAN_WIDTH[0]);
	    cw = abs(upEdge-loEdge); 
	  }
	  long double bwUpperEndF = 0.;
	  if(centerIsStart && !startIsEnd){
	    bwUpperEndF = freq_from_lambda(regridCenterWav - (long double)nchan*cw*divbytwo);
	  }
	  else{
	    bwUpperEndF = freq_from_lambda(regridCenterWav + (long double)nchan*cw*divbytwo);
	  }
	  regridBandwidthF = (bwUpperEndF-regridCenterF)/divbytwo; 
	  // can convert start to center
	  if(centerIsStart){
	    if(startIsEnd){
	      regridCenterWav = regridCenterWav + (long double)nchan*cw/2.;
	    }
	    else{
	      regridCenterWav = regridCenterWav - (long double)nchan*cw/2.;
	    }
	    regridCenterF = freq_from_lambda(regridCenterWav);
	    centerIsStart = false;
	  }
	  nchan=0; // indicate that nchan should not be used in the following
	}
	else if(regridBandwidth > 0. && regridBandwidth/2. < regridCenterWav){
	  // can convert start to center
	  if(centerIsStart){
	    if(startIsEnd){
	      regridCenterWav = regridCenter + regridBandwidth/2.;
	    }
	    else{
	      regridCenterWav = regridCenter - regridBandwidth/2.;
	    }
	    regridCenterF = freq_from_lambda(regridCenterWav);
	    centerIsStart = false;
	  }
	  long double bwUpperEndF =  lambda(regridCenterWav - regridBandwidth/2.);
	  regridBandwidthF = 2.* (bwUpperEndF - regridCenterF); 
	}
	if(regridChanWidth>0. && regridChanWidth/2.< regridCenterWav){
	  long double chanUpperEdgeF =  lambda(regridCenterWav - regridChanWidth/2.);
	  regridChanWidthF = 2.* (chanUpperEdgeF - regridCenterF); 
	}
      }
      else{
	oss << "Invalid value " << regridQuant << " for parameter \"mode\".";
	message = oss.str();
	return false;
      }
      // (transformation of regrid parameters to frequencies completed)
      
      // then determine the actually possible parameters
      long double theRegridCenterF;
      long double theRegridBWF;
      long double theCentralChanWidthF;
      
      // for vrad and vopt also need to keep this adjusted value
      long double theChanWidthX = -1.;

      if(regridCenterF < 0.){ //  means "not set"
	// keep regrid center as it is in the data
	theRegridCenterF = (transNewXin[0] - transCHAN_WIDTH[0]/2. 
			    + transNewXin[oldNUM_CHAN-1]+transCHAN_WIDTH[oldNUM_CHAN-1]/2.)/2.;
	centerIsStart = false;
      }
      else { // regridCenterF was set
	// keep center in limits
	theRegridCenterF = regridCenterF;
	if( (theRegridCenterF - (transNewXin[oldNUM_CHAN-1]+transCHAN_WIDTH[oldNUM_CHAN-1]/2.)) > 1. ){ // 1 Hz tolerance
	  oss << "*** Requested center of SPW " << theRegridCenterF << " Hz is too large by "
	      << theRegridCenterF - transNewXin[oldNUM_CHAN-1]+transCHAN_WIDTH[oldNUM_CHAN-1]/2. << " Hz\n";
	  theRegridCenterF = transNewXin[oldNUM_CHAN-1]+transCHAN_WIDTH[oldNUM_CHAN-1]/2.;
	  oss << "*** Reset to maximum possible value " <<  theRegridCenterF  << " Hz";
	}
	else if( theRegridCenterF < (transNewXin[0]-transCHAN_WIDTH[0]/2.)  ){ 
	  double diff = (transNewXin[0]-transCHAN_WIDTH[0]/2.) - theRegridCenterF;
	  // cope with numerical accuracy problems
	  if(diff>1.){
	    oss << "*** Requested center of SPW " << theRegridCenterF << " Hz is smaller than minimum possible value";
	    oss << " by " << diff << " Hz";
	  }  
	  theRegridCenterF = transNewXin[0]-transCHAN_WIDTH[0]/2.;
	  if(diff>1.){
	    oss << "\n*** Reset to minimum possible value " <<  theRegridCenterF  << " Hz";
	  }
	}
      }
      if(regridBandwidthF<=0.|| nchan!=0){ // "not set" or use nchan instead
	// keep bandwidth as is
	theRegridBWF = transNewXin[oldNUM_CHAN-1] - transNewXin[0] 
	  + transCHAN_WIDTH[0]/2. + transCHAN_WIDTH[oldNUM_CHAN-1]/2.;
	if(nchan!=0){ // use nchan parameter if available
	  if(nchan<0){
	    if(regridQuant=="freq" || regridQuant=="vrad"){ // i.e. equidistant in freq
	      // define via width of first channel to avoid numerical problems
	      if(regridChanWidthF <= 0.){ // channel width not set
		theRegridBWF = transCHAN_WIDTH[0]*floor((theRegridBWF+transCHAN_WIDTH[0]*0.01)/transCHAN_WIDTH[0]);
	      }
	      else{
		theRegridBWF = regridChanWidthF*floor((theRegridBWF+regridChanWidthF*0.01)/regridChanWidthF);
	      }
	    }
	  }
	  else if(regridChanWidthF <= 0.){ // channel width not set
	    theRegridBWF = transCHAN_WIDTH[0]*nchan;
	  }
	  else{ 
	    theRegridBWF = regridChanWidthF*nchan;
	  }

	  if(regridCenterF <= 0.|| regridCenter <-C::c ){ // center was not set by user but calculated
	    // need to update
	    theRegridCenterF = transNewXin[0] - transCHAN_WIDTH[0]/2. + theRegridBWF/2.;
	    centerIsStart = false;
	  }
	  else if(nchan<0){ // center but not nchan was set by user
	    // verify that the bandwidth is correct
	    if(centerIsStart){
	      if(startIsEnd){
		theRegridBWF = theRegridCenterF - transNewXin[0] + transCHAN_WIDTH[0]/2.;
	      }
	      else{ // start is start
		theRegridBWF = transNewXin[oldNUM_CHAN-1] + transCHAN_WIDTH[oldNUM_CHAN-1]/2. - theRegridCenterF;
	      }
	      if(regridQuant=="freq" || regridQuant=="vrad"){ // i.e. equidistant in freq
		// define via width of first channel to avoid numerical problems
		if(regridChanWidthF <= 0.){ // channel width not set
		  theRegridBWF = transCHAN_WIDTH[0]*floor((theRegridBWF+transCHAN_WIDTH[0]*0.01)/transCHAN_WIDTH[0]);
		}
		else{
		  theRegridBWF = regridChanWidthF*floor((theRegridBWF+regridChanWidthF*0.01)/regridChanWidthF);
		}
	      }
	    }
	    else{ // center is center
	      theRegridBWF = 2. * min((double)(theRegridCenterF - transNewXin[0] - transCHAN_WIDTH[0]),
				      (double)(transNewXin[oldNUM_CHAN-1] + transCHAN_WIDTH[oldNUM_CHAN-1]
					       - theRegridCenterF));
	    }
	  }
	}
	// now can convert start to center
	if(centerIsStart){
	  if(startIsEnd){
	    theRegridCenterF = theRegridCenterF - theRegridBWF/2.;
	  }
	  else{
	    theRegridCenterF = theRegridCenterF + theRegridBWF/2.;
	  }
	  centerIsStart = false;
	}
      }
      else { // regridBandwidthF was set
	// determine actually possible bandwidth:
	// width will be truncated to the maximum width possible symmetrically
	// around the value given by "regrid_center"
	theRegridBWF = regridBandwidthF;
	// now can convert start to center
	if(centerIsStart){
	  if(startIsEnd){
	    theRegridCenterF = theRegridCenterF - theRegridBWF/2.;
	  }
	  else{
	    theRegridCenterF = theRegridCenterF + theRegridBWF/2.;
	  }
	  centerIsStart = false;
	}
	{
	  double rangeTol = 1.; // Hz
	  if((regridQuant=="vopt" || regridQuant=="wave")){ // i.e. if the center is the center w.r.t. wavelength
	    rangeTol = transCHAN_WIDTH[0];
	  }
	  if((theRegridCenterF + theRegridBWF / 2.) -  (transNewXin[oldNUM_CHAN-1] + transCHAN_WIDTH[oldNUM_CHAN-1]/2.) > rangeTol ){
	    oss << " *** Input spectral window exceeds upper end of original window. Adjusting to max. possible value." << endl;	  
	    theRegridBWF = min((double)fabs(transNewXin[oldNUM_CHAN-1] + transCHAN_WIDTH[oldNUM_CHAN-1]/2. - theRegridCenterF),
			       (double)fabs(theRegridCenterF - transNewXin[0] + transCHAN_WIDTH[0]/2.)) * 2.;
	    if(theRegridBWF<transCHAN_WIDTH[0]){
	      theRegridCenterF = (transNewXin[0]+transCHAN_WIDTH[oldNUM_CHAN-1]+transCHAN_WIDTH[oldNUM_CHAN-1]/2.-transCHAN_WIDTH[0]/2.)/2.;
	      theRegridBWF = transCHAN_WIDTH[oldNUM_CHAN-1]-transNewXin[0]
		+transCHAN_WIDTH[oldNUM_CHAN-1]/2. + transCHAN_WIDTH[0]/2.;
	    }
	  }
	  if((theRegridCenterF - theRegridBWF/2.) - (transNewXin[0] - transCHAN_WIDTH[0]/2.) < -rangeTol ){
	    oss << " *** Input spectral window exceeds lower end of original window. Adjusting to max. possible value." << endl;
	    theRegridBWF = min((double)fabs(transNewXin[oldNUM_CHAN-1] + transCHAN_WIDTH[oldNUM_CHAN-1]/2. - theRegridCenterF),
			       (double)fabs(theRegridCenterF - transNewXin[0] + transCHAN_WIDTH[0]/2.)) * 2.;
	    if(theRegridBWF<transCHAN_WIDTH[0]){
	      theRegridCenterF = (transNewXin[0]+transCHAN_WIDTH[oldNUM_CHAN-1]+transCHAN_WIDTH[oldNUM_CHAN-1]/2.-transCHAN_WIDTH[0]/2.)/2.;
	      theRegridBWF = transCHAN_WIDTH[oldNUM_CHAN-1]-transNewXin[0]
		+transCHAN_WIDTH[oldNUM_CHAN-1]/2. + transCHAN_WIDTH[0]/2.;
	    }
	  }
	}
      }
      if(regridChanWidthF <= 0.){ // "not set"
	if(nchan!=0 || centerIsStartC){ // use first channel
	  theCentralChanWidthF = transCHAN_WIDTH[0];
	}
	else{
	  // keep channel width similar to the old one 
	  theCentralChanWidthF = transCHAN_WIDTH[oldNUM_CHAN/2]; // use channel width from
	                                                         // near central channel
	}
      }
      else { // regridChanWidthF was set
	// keep in limits
	theCentralChanWidthF = regridChanWidthF;
	if(theCentralChanWidthF>theRegridBWF){ // too large => make a single channel
	  theCentralChanWidthF = theRegridBWF;
	  oss << " *** Requested new channel width exceeds defined SPW width." << endl
	      << "     Creating a single channel with the defined SPW width." << endl;
	}
	else if(theCentralChanWidthF<transCHAN_WIDTH[0]){ // check if too small
	  // determine smallest channel width
	  long double smallestChanWidth = 1E30;
	  int ii = 0;
	  for(int i=0; i<oldNUM_CHAN; i++){
	    if(transCHAN_WIDTH[i] < smallestChanWidth){ 
	      smallestChanWidth = transCHAN_WIDTH[i];
	      ii = i;
	    }
	  }
	  if(theCentralChanWidthF < smallestChanWidth - 1.){ // 1 Hz tolerance to cope with numerical accuracy problems
	    oss << " *** Requested new channel width is smaller than smallest original channel width" << endl;
	    oss << "     which is " << smallestChanWidth << " Hz" << endl;
	    if(regridQuant == "vrad"){
	      oss << "     or " << (vrad(transNewXin[ii],regridVeloRestfrq) 
				    - vrad(transNewXin[ii]+transCHAN_WIDTH[ii]/2.,regridVeloRestfrq)) * 2. << " m/s";
	    }
	    if(regridQuant == "vopt"){
	      oss << "     or " << (vopt(transNewXin[ii],regridVeloRestfrq) 
				    - vopt(transNewXin[ii]+transCHAN_WIDTH[ii]/2.,regridVeloRestfrq)) * 2. << " m/s";
	    }
	    message = oss.str();
	    return false;
	  }
	  else { // input channel width was OK, memorize
	    theChanWidthX = regridChanWidth;
	  }
	}   	    
      }

      oss << " Channels equidistant in " << regridQuant << endl
	  << " Central frequency (in output frame) = " << theRegridCenterF
          << " Hz";
      if(regridQuant == "vrad"){
	oss << " == " << vrad(theRegridCenterF, regridVeloRestfrq) << " m/s radio velocity";
      }
      else if(regridQuant == "vopt"){
	oss << " == " << vopt(theRegridCenterF, regridVeloRestfrq) << " m/s optical velocity";
      }      
      else if(regridQuant == "wave"){
	oss << " == " << lambda(theRegridCenterF) << " m wavelength";
      }
      oss << endl;

      if(isDescending){
	oss << " Channel central frequency is decreasing with increasing channel number." << endl;
      }

      oss << " Width of central channel (in output frame) = "
          << theCentralChanWidthF << " Hz";
      if(regridQuant == "vrad"){
	oss << " == " << vrad(theRegridCenterF - theCentralChanWidthF, regridVeloRestfrq) 
	  -  vrad(theRegridCenterF, regridVeloRestfrq) << " m/s radio velocity";
      }
      else if(regridQuant == "vopt"){
	oss << " == " << vopt(theRegridCenterF - theCentralChanWidthF, regridVeloRestfrq) 
	  - vopt(theRegridCenterF, regridVeloRestfrq) << " m/s optical velocity";
      }      
      else if(regridQuant == "wave"){
	oss << " == " << lambda(theRegridCenterF - theCentralChanWidthF) - lambda(theRegridCenterF) << " m wavelength";
      }
      oss << endl;
       
      // now calculate newChanLoBound, and newChanHiBound from
      // theRegridCenterF, theRegridBWF, theCentralChanWidthF
      vector<long double> loFBup; // the lower bounds for the new channels
                             // starting from the central channel going up
      vector<long double> hiFBup; // the lower bounds for the new channels
	                     // starting from the central channel going up
      vector<long double> loFBdown; // the lower bounds for the new channels
                               // starting from the central channel going down
      vector<long double> hiFBdown; // the lower bounds for the new channels
                               // starting from the central channel going down
      
      long double edgeTolerance = theCentralChanWidthF*0.01; // needed to avoid numerical accuracy problems

      if(regridQuant=="vrad"){
	// regridding in radio velocity ...
	
	// create freq boundaries equidistant and contiguous in radio velocity
	long double upperEndF = theRegridCenterF + theRegridBWF/2.;
	long double lowerEndF = theRegridCenterF - theRegridBWF/2.;
	long double upperEndV = vrad(upperEndF,regridVeloRestfrq);
	long double lowerEndV = vrad(lowerEndF,regridVeloRestfrq);
	long double velLo;
	long double velHi;


	//    Want to keep the center of the center channel at the center of
	//    the new center channel if the bandwidth is an odd multiple of the
        //    new channel width,
	//    otherwise the center channel is the lower edge of the new center channel
	long double tnumChan = floor((theRegridBWF+edgeTolerance)/theCentralChanWidthF);
	if((int)tnumChan % 2 != 0 ){
          // odd multiple 
	  loFBup.push_back(theRegridCenterF-theCentralChanWidthF/2.);
	  hiFBup.push_back(theRegridCenterF+theCentralChanWidthF/2.);
	  loFBdown.push_back(theRegridCenterF-theCentralChanWidthF/2.);
	  hiFBdown.push_back(theRegridCenterF+theCentralChanWidthF/2.);
	}
	else{
	  loFBup.push_back(theRegridCenterF);
	  hiFBup.push_back(theRegridCenterF+theCentralChanWidthF);
	  loFBdown.push_back(theRegridCenterF);
	  hiFBdown.push_back(theRegridCenterF+theCentralChanWidthF);
	}

	if(theChanWidthX<0){ // cannot use original channel width in velocity units
	  // need to calculate back from central channel width in Hz
	  theChanWidthX = vrad(loFBup[0],
                               regridVeloRestfrq) - vrad(hiFBup[0],
                                                         regridVeloRestfrq);
	}
	// calc velocity corresponding to the upper end (in freq) of the last
	// added channel which is the lower end of the next channel
	velLo = vrad(hiFBup[0],regridVeloRestfrq);
	// calc velocity corresponding to the upper end (in freq) of the next channel
	velHi = velLo - theChanWidthX; // vrad goes down as freq goes up!
	while(upperEndV - theChanWidthX/10. < velHi){ // (preventing accuracy problems)
	  // calc frequency of the upper end (in freq) of the next channel
	  long double freqHi = freq_from_vrad(velHi,regridVeloRestfrq);
	  if(freqHi<=upperEndF+edgeTolerance){ // end of bandwidth not yet reached
	    loFBup.push_back(hiFBup.back());
	    hiFBup.push_back(freqHi);
	  }
	  else if(freqHi<upperEndF+edgeTolerance){ 
	    loFBup.push_back(hiFBup.back());
	    hiFBup.push_back(upperEndF);
	    break;
	  }
	  else{
	    break;
	  }
	  // calc velocity corresponding to the upper end (in freq) of the added channel
	  velLo = vrad(hiFBup.back(),regridVeloRestfrq);
	  // calc velocity corresponding to the upper end (in freq) of the next channel
	  velHi = velLo - theChanWidthX; // vrad goes down as freq goes up
	}

	// calc velocity corresponding to the lower end (in freq) of the last
	// added channel which is the upper end of the next channel
	velHi = vrad(loFBdown[0],regridVeloRestfrq);
	// calc velocity corresponding to the lower end (in freq) of the next channel
	velLo = velHi + theChanWidthX; // vrad goes up as freq goes down!
	while(velLo < lowerEndV + theChanWidthX/10.){ // (preventing accuracy problems)  
	  // calc frequency of the lower end (in freq) of the next channel
	  long double freqLo = freq_from_vrad(velLo,regridVeloRestfrq);
	  if(freqLo>=lowerEndF-edgeTolerance){ // end of bandwidth not yet reached
	    hiFBdown.push_back(loFBdown.back());
	    loFBdown.push_back(freqLo);
	  }
	  else if(freqLo>lowerEndF-edgeTolerance){ 
	    hiFBdown.push_back(loFBdown.back());
	    loFBdown.push_back(lowerEndF);
	    break;
	  }
	  else {
	    break;
	  }
	  // calc velocity corresponding to the upper end of the next channel
	  velHi = vrad(loFBdown.back(),regridVeloRestfrq);
	  // calc velocity corresponding to the lower end (in freq) of the next channel
	  velLo = velHi + theChanWidthX; // vrad goes up as freq goes down
	}	  
      }
      else if(regridQuant=="vopt"){
	// regridding in optical velocity ...
	
	// create freq boundaries equidistant and contiguous in optical velocity
	long double upperEndF = theRegridCenterF + theRegridBWF/2.;
	long double lowerEndF = theRegridCenterF - theRegridBWF/2.;
	long double upperEndV = vopt(upperEndF,regridVeloRestfrq);
	long double lowerEndV = vopt(lowerEndF,regridVeloRestfrq);
	long double velLo;
	long double velHi;

	//    Want to keep the center of the center channel at the center of
	//    the new center channel if the bandwidth is an odd multiple of the
	//    new channel width,
	//    otherwise the center channel is the lower edge of the new center
	//    channel

	// enlarged edge tolerance since channels non-equidistant in freq
	long double tnumChan = floor((theRegridBWF+edgeTolerance)/theCentralChanWidthF);
	if((int)tnumChan % 2 != 0 ){
          // odd multiple 
	  loFBup.push_back(theRegridCenterF-theCentralChanWidthF/2.);
	  hiFBup.push_back(theRegridCenterF+theCentralChanWidthF/2.);
	  loFBdown.push_back(theRegridCenterF-theCentralChanWidthF/2.);
	  hiFBdown.push_back(theRegridCenterF+theCentralChanWidthF/2.);
	}
	else{
	  loFBup.push_back(theRegridCenterF);
	  hiFBup.push_back(theRegridCenterF+theCentralChanWidthF);
	  loFBdown.push_back(theRegridCenterF);
	  hiFBdown.push_back(theRegridCenterF+theCentralChanWidthF);
	}

	if(theChanWidthX<0){ // cannot use original channel width in velocity units
	  // need to calculate back from central channel width in Hz
	  theChanWidthX = vopt(loFBup[0],
                               regridVeloRestfrq) - vopt(hiFBup[0],regridVeloRestfrq);
	}
	// calc velocity corresponding to the upper end (in freq) of the last
	// added channel which is the lower end of the next channel
	velLo = vopt(hiFBup[0],regridVeloRestfrq);
	// calc velocity corresponding to the upper end (in freq) of the next channel
	velHi = velLo - theChanWidthX; // vopt goes down as freq goes up!
	while(upperEndV - velHi < theChanWidthX/10.){ // (preventing accuracy problems)
	  // calc frequency of the upper end (in freq) of the next channel
	  long double freqHi = freq_from_vopt(velHi,regridVeloRestfrq);
	  if(freqHi<=upperEndF+edgeTolerance){ // end of bandwidth not yet reached
	    loFBup.push_back(hiFBup.back());
	    hiFBup.push_back(freqHi);
	  }
	  else if(freqHi<upperEndF+edgeTolerance){ 
	    loFBup.push_back(hiFBup.back());
	    hiFBup.push_back(upperEndF);
	    break;
	  }
	  else{
	    break;
	  }
	  // calc velocity corresponding to the upper end (in freq) of the added channel
	  velLo = vopt(hiFBup.back(),regridVeloRestfrq);
	  // calc velocity corresponding to the upper end (in freq) of the next channel
	  velHi = velLo - theChanWidthX; // vopt goes down as freq goes up
	}

	// calc velocity corresponding to the lower end (in freq) of the last
	// added channel which is the upper end of the next channel
	velHi = vopt(loFBdown[0],regridVeloRestfrq);
	// calc velocity corresponding to the lower end (in freq) of the next channel
	velLo = velHi + theChanWidthX; // vopt goes up as freq goes down!
	while(velLo - lowerEndV < theChanWidthX/10.){ // (preventing accuracy problems)  
	  // calc frequency of the lower end (in freq) of the next channel
	  long double freqLo = freq_from_vopt(velLo,regridVeloRestfrq);
	  if(freqLo>=lowerEndF-edgeTolerance){ // end of bandwidth not yet reached
	    hiFBdown.push_back(loFBdown.back());
	    loFBdown.push_back(freqLo);
	  }
	  else if(freqLo>lowerEndF-edgeTolerance){ 
	    hiFBdown.push_back(loFBdown.back());
	    loFBdown.push_back(lowerEndF);
	    break;
	  }
	  else {
	    break;
	  }
	  // calc velocity corresponding to the upper end of the next channel
	  velHi = vopt(loFBdown.back(),regridVeloRestfrq);
	  // calc velocity corresponding to the lower end (in freq) of the next channel
	  velLo = velHi + theChanWidthX; // vopt goes up as freq goes down
	}	  
      }
      else if(regridQuant=="freq"){
	// regridding in frequency  ...
	
	// create freq boundaries equidistant and contiguous in frequency
	long double upperEndF = theRegridCenterF + theRegridBWF/2.;
	long double lowerEndF = theRegridCenterF - theRegridBWF/2.;

	//    Want to keep the center of the center channel at the center of
	//    the new center channel if the bandwidth is an odd multiple of the
        //    new channel width, 
	//    otherwise the center channel is the lower edge of the new center channel
	long double tnumChan = floor((theRegridBWF+edgeTolerance)/theCentralChanWidthF);

	//cout << "theRegridBWF " << theRegridBWF << " upperEndF " << upperEndF << " lowerEndF " << lowerEndF << " tnumChan " << tnumChan << endl;

	if((int) tnumChan % 2 != 0){
          // odd multiple 
	  loFBup.push_back(theRegridCenterF-theCentralChanWidthF/2.);
	  hiFBup.push_back(theRegridCenterF+theCentralChanWidthF/2.);
	  loFBdown.push_back(theRegridCenterF-theCentralChanWidthF/2.);
	  hiFBdown.push_back(theRegridCenterF+theCentralChanWidthF/2.);
	}
	else{
	  loFBup.push_back(theRegridCenterF);
	  hiFBup.push_back(theRegridCenterF+theCentralChanWidthF);
	  loFBdown.push_back(theRegridCenterF);
	  hiFBdown.push_back(theRegridCenterF+theCentralChanWidthF);
	}

	while(hiFBup.back()< upperEndF+edgeTolerance){
	  // calc frequency of the upper end of the next channel
	  long double freqHi = hiFBup.back() + theCentralChanWidthF;
	  if(freqHi<=upperEndF+edgeTolerance){ // end of bandwidth not yet reached
	    loFBup.push_back(hiFBup.back());
	    hiFBup.push_back(freqHi);
	  }
	  else{
	    break;
	  }
	}

	while(loFBdown.back() > lowerEndF-edgeTolerance){
	  // calc frequency of the lower end of the next channel
	  long double freqLo = loFBdown.back() - theCentralChanWidthF;
	  if(freqLo>=lowerEndF-edgeTolerance){ // end of bandwidth not yet reached
	    hiFBdown.push_back(loFBdown.back());
	    loFBdown.push_back(freqLo);
	  }
	  else {
	    break;
	  }
	}	  
      }
      else if(regridQuant=="wave"){
	// regridding in wavelength  ...
	
	// create freq boundaries equidistant and contiguous in wavelength
	long double upperEndF = theRegridCenterF + theRegridBWF/2.;
	long double lowerEndF = theRegridCenterF - theRegridBWF/2.;
	long double upperEndL = lambda(upperEndF);
	long double lowerEndL = lambda(lowerEndF);
	long double lambdaLo;
	long double lambdaHi;

	//    Want to keep the center of the center channel at the center of
	//    the new center channel if the bandwidth is an odd multiple of the
	//    new channel width, 
	//    otherwise the center channel is the lower edge of the new center
	//    channel
	long double tnumChan = floor((theRegridBWF+edgeTolerance)/theCentralChanWidthF);
	if((int)tnumChan % 2 != 0){
          // odd multiple 
	  loFBup.push_back(theRegridCenterF-theCentralChanWidthF/2.);
	  hiFBup.push_back(theRegridCenterF+theCentralChanWidthF/2.);
	  loFBdown.push_back(theRegridCenterF-theCentralChanWidthF/2.);
	  hiFBdown.push_back(theRegridCenterF+theCentralChanWidthF/2.);
	}
	else{
	  loFBup.push_back(theRegridCenterF);
	  hiFBup.push_back(theRegridCenterF+theCentralChanWidthF);
	  loFBdown.push_back(theRegridCenterF);
	  hiFBdown.push_back(theRegridCenterF+theCentralChanWidthF);
	}

	if(theChanWidthX<0){ // cannot use original channel width in wavelength units
	  // need to calculate back from central channel width in Hz
	  theChanWidthX = lambda(loFBup[0]) - lambda(hiFBup[0]);
	}
	// calc wavelength corresponding to the upper end (in freq) of the last
	// added channel which is the lower end of the next channel
	lambdaLo = lambda(hiFBup[0]);
	// calc wavelength corresponding to the upper end (in freq) of the next channel
	lambdaHi = lambdaLo - theChanWidthX; // lambda goes down as freq goes up!
	while(upperEndL - lambdaHi < theChanWidthX/10.){ // (preventing accuracy problems)
	  // calc frequency of the upper end (in freq) of the next channel
	  long double freqHi = freq_from_lambda(lambdaHi);
	  if(freqHi<=upperEndF+edgeTolerance){ // end of bandwidth not yet reached
	    loFBup.push_back(hiFBup.back());
	    hiFBup.push_back(freqHi);
	  }
	  else if(freqHi<upperEndF+edgeTolerance){ 
	    loFBup.push_back(hiFBup.back());
	    hiFBup.push_back(upperEndF);
	    break;
	  }
	  else{
	    break;
	  }
	  // calc wavelength corresponding to the upper end (in freq) of the
	  // added channel
	  lambdaLo = lambda(hiFBup.back());
	  // calc wavelength corresponding to the upper end (in freq) of the next channel
	  lambdaHi = lambdaLo - theChanWidthX; // lambda goes down as freq goes up
	}

	// calc wavelength corresponding to the lower end (in freq) of the last
	// added channel which is the upper end of the next channel
	lambdaHi = lambda(loFBdown[0]);
	// calc wavelength corresponding to the lower end (in freq) of the next channel
	lambdaLo = lambdaHi + theChanWidthX; // lambda goes up as freq goes down!
	while(lambdaLo - lowerEndL < theChanWidthX/10.){  // (preventing accuracy problems) 
	  // calc frequency of the lower end (in freq) of the next channel
	  long double freqLo = freq_from_lambda(lambdaLo);
	  if(freqLo>=lowerEndF-edgeTolerance){ // end of bandwidth not yet reached
	    hiFBdown.push_back(loFBdown.back());
	    loFBdown.push_back(freqLo);
	  }
	  else if(freqLo>lowerEndF-edgeTolerance){ 
	    hiFBdown.push_back(loFBdown.back());
	    loFBdown.push_back(lowerEndF);
	    break;
	  }
	  else {
	    break;
	  }
	  // calc wavelength corresponding to the upper end of the next channel
	  lambdaHi = lambda(loFBdown.back());
	  // calc wavelength corresponding to the lower end (in freq) of the next channel
	  lambdaLo = lambdaHi + theChanWidthX; // wavelength goes up as freq goes down
	}	  

      }
      else{ // should not get here
	oss << "Invalid value " << regridQuant << " for parameter \"mode\".";
	message = oss.str();
	return false;
      }

      int numNewChanDown = loFBdown.size();
      int numNewChanUp = loFBup.size();

      // central channel contained in both vectors
      newChanLoBound.resize(numNewChanDown+numNewChanUp - 1);

      newChanHiBound.resize(numNewChanDown+numNewChanUp - 1);
      for(int i=0; i<numNewChanDown; i++){
	int k = numNewChanDown-i-1; // need to assign in reverse
	newChanLoBound[i] = loFBdown[k];
	newChanHiBound[i] = hiFBdown[k];
      }
      for(int i=1; i<numNewChanUp; i++){ // start at 1 to omit the central channel here
	newChanLoBound[i+numNewChanDown-1] = loFBup[i];
	newChanHiBound[i+numNewChanDown-1] = hiFBup[i];
      }
      
      unsigned int nc = newChanLoBound.size();
      oss << " Number of channels = " << nc << endl;
      oss << " Total width of SPW (in output frame) = " << newChanHiBound[nc-1] - newChanLoBound[0] 
	  << " Hz" << endl;
      oss << " Lower edge = " << newChanLoBound[0] << " Hz,"
	  << " upper edge = " << newChanHiBound[nc-1] << " Hz" << endl;

      if(isDescending){ // original SPW was in reverse order; need to restore that
	Vector<double> tempL, tempU;
	tempL.assign(newChanLoBound);
	tempU.assign(newChanHiBound);
	for(unsigned int i=0; i<nc; i++){
	  newChanLoBound(i) = tempL(nc-1-i);
	  newChanHiBound(i) = tempU(nc-1-i);
	}
      }

      message = oss.str();

      return true;
      
    } // end if (regridQuant== ...

  }

  bool SubMS::convertGridPars(LogIO& os,
			      const std::string& mode,
			      const int nchan, 
			      const std::string& start,
			      const std::string& width,
			      const std::string& interp,
			      const std::string& restfreq,
			      const std::string& outframe,
			      const std::string& veltype,
			      std::string& t_mode,
			      std::string& t_outframe,
			      std::string& t_regridQuantity,
			      double& t_restfreq,
			      std::string& t_regridInterpMeth,
			      double& t_cstart,
			      double& t_bandwidth,
			      double& t_cwidth,
			      bool& t_centerIsStart,
			      bool& t_startIsEnd,
			      int& t_nchan,
			      int& t_width,
			      int& t_start
			      ){
    bool rstat(false);
    
    try {
      
      os << LogOrigin("SubMS", "convertGridPars");
      
      casacore::QuantumHolder qh;
      std::string error;

      t_mode = mode;
      t_restfreq = 0.; 
      if(!restfreq.empty() && !(restfreq=="[]")){
	if(qh.fromString(error, restfreq)){
	  t_restfreq = qh.asQuantity().getValue("Hz");
	}
	else{
	  os << LogIO::SEVERE  << "restfreq: " << error << LogIO::POST; 	  
	  return false;
	}
      }
      
      // Determine grid
      t_cstart = -9e99; // default value indicating that the original start of the SPW should be used
      t_bandwidth = -1.; // default value indicating that the original width of the SPW should be used
      t_cwidth = -1.; // default value indicating that the original channel width of the SPW should be used
      t_nchan = -1; 
      t_width = 0;
      t_start = -1;
      t_startIsEnd = false; // False means that start specifies the lower end in frequency (default)
      // True means that start specifies the upper end in frequency

      if(!start.empty() && !(start=="[]")){ // start was set
	if(t_mode == "channel"){
	  t_start = atoi(start.c_str());
	}
	if(t_mode == "channel_b"){
	  t_cstart = double(atoi(start.c_str()));
	}
	else if(t_mode == "frequency"){
	  if(qh.fromString(error, start)){
	    t_cstart = qh.asQuantity().getValue("Hz");
	  }
	  else{
	    os << LogIO::SEVERE  << "start: " << error << LogIO::POST; 	  
	    return false;
	  }	
	}
	else if(t_mode == "velocity"){
	  if(qh.fromString(error, start)){
	    t_cstart = qh.asQuantity().getValue("m/s");
	  }
	  else{
	    os << LogIO::SEVERE << "start: " << error << LogIO::POST; 	  
	    return false;
	  }	
	}
      }
      if(!width.empty() && !(width=="[]")){ // channel width was set
	if(t_mode == "channel"){
	  int w = atoi(width.c_str());
	  t_width = abs(w);
	  if(w<0){
	    t_startIsEnd = true;
	  }
	}
	else if(t_mode == "channel_b"){
	  double w = atoi(width.c_str());
	  t_cwidth = abs(w);
	  if(w<0){
	    t_startIsEnd = true;
	  }	
	}
	else if(t_mode == "frequency"){
	  if(qh.fromString(error, width)){
	    double w = qh.asQuantity().getValue("Hz");
	    t_cwidth = abs(w);
	    if(w<0){
	      t_startIsEnd = true;
	    }	
	  }
	  else{
	    os << LogIO::SEVERE << "width: " << error << LogIO::POST; 	  
	    return false;
	  }	
	}
	else if(t_mode == "velocity"){
	  if(qh.fromString(error, width)){
	    double w = qh.asQuantity().getValue("m/s");
	    t_cwidth = abs(w);
	    if(w>=0){
	      t_startIsEnd = true;
	    }		
	  }
	  else{
	    os << LogIO::SEVERE << "width: " << error << LogIO::POST; 	  
	    return false;
	  }
	}
      }
      if(nchan > 0){ // number of output channels was set
	if(t_mode == "channel_b"){
	  if(t_cwidth>0){
	    t_bandwidth = double(nchan*t_cwidth);
	  }
	  else{
	    t_bandwidth = double(nchan);
	  }
	}
	else{
	  t_nchan = nchan;
	}
      }
      
      if(t_mode == "channel"){
	t_regridQuantity = "freq";
      }
      else if(t_mode == "channel_b"){
	t_regridQuantity = "chan";
      }
      else if(t_mode == "frequency"){
	t_regridQuantity = "freq";
      }
      else if(t_mode == "velocity"){
	if(t_restfreq == 0.){
	  os << LogIO::SEVERE << "Need to set restfreq in velocity mode." << LogIO::POST; 
	  return false;
	}	
	t_regridQuantity = "vrad";
	if(veltype == "optical"){
	  t_regridQuantity = "vopt";
	}
	else if(veltype != "radio"){
	  os << LogIO::WARN << "Invalid velocity type "<< veltype 
	     << ", setting type to \"radio\"" << LogIO::POST; 
	}
      }   
      else{
	os << LogIO::WARN << "Invalid mode " << t_mode << LogIO::POST;
	return false;
      }
      
      t_outframe=outframe;
      t_regridInterpMeth=interp;
      t_centerIsStart = true;
            
      // end prepare regridding parameters
      
      rstat = true;

    } catch (AipsError x) {
      os << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
      rstat = false;
    }
    return rstat;
  }


  bool SubMS::calcChanFreqs(LogIO& os,
			    Vector<double>& newCHAN_FREQ,
			    Vector<double>& newCHAN_WIDTH,
			    const Vector<double>& oldCHAN_FREQ,
			    const Vector<double>& oldCHAN_WIDTH,
			    const MDirection  phaseCenter,
			    const MFrequency::Types theOldRefFrame,
			    const MEpoch theObsTime,
			    const MPosition mObsPos,
			    const std::string& mode,
			    const int nchan, 
			    const std::string& start,
			    const std::string& width,
			    const std::string& restfreq,
			    const std::string& outframe,
			    const std::string& veltype,
			    bool verbose
			    ){

    Vector<double> newChanLoBound;
    Vector<double> newChanHiBound;
    std::string t_phasec;

    std::string t_mode;
    std::string t_outframe;
    std::string t_regridQuantity;
    double t_restfreq;
    std::string t_regridInterpMeth;
    double t_cstart;
    double t_bandwidth;
    double t_cwidth;
    bool t_centerIsStart;
    bool t_startIsEnd;
    int t_nchan;
    int t_width;
    int t_start;

    if(!convertGridPars(os,
			mode, 
			nchan, 
			start, 
			width,
			"linear", // a dummy value in this context
			restfreq, 
			outframe,
			veltype,
			////// output ////
			t_mode,
			t_outframe,
			t_regridQuantity,
			t_restfreq,
			t_regridInterpMeth,
			t_cstart, 
			t_bandwidth,
			t_cwidth,
			t_centerIsStart, 
			t_startIsEnd,			      
			t_nchan,
			t_width,
			t_start
			)
       ){
      // an error occured
      return false;
    }

    // reference frame transformation
    bool needTransform = true;
    MFrequency::Types theFrame;
    if(outframe==""){ // no ref frame given 
      // keep the reference frame as is
      theFrame = theOldRefFrame;
      needTransform = false;
    }
    else if(!MFrequency::getType(theFrame, outframe)){
      os << LogIO::SEVERE
	 << "Parameter \"outframe\" value " << outframe << " is invalid." 
	 << LogIO::POST;
      return false;
    }
    else if (theFrame == theOldRefFrame){
      needTransform = false;
    }

    unsigned int oldNUM_CHAN = oldCHAN_FREQ.size();
    if(oldNUM_CHAN == 0){
      newCHAN_FREQ.resize(0);
      newCHAN_WIDTH.resize(0);
      return true;
    }

    if(oldNUM_CHAN != oldCHAN_WIDTH.size()){
      os << LogIO::SEVERE
	 << "Internal error: inconsistent dimensions of input channel freq and width arrays." 
	 << LogIO::POST;
      return false;
    }      

    Vector<double> absOldCHAN_WIDTH;
    absOldCHAN_WIDTH.assign(oldCHAN_WIDTH);
    {
      bool negativeWidths = false;
      for(unsigned int i=0; i<oldCHAN_WIDTH.size(); i++){
	if(oldCHAN_WIDTH(i) < 0.){
	  negativeWidths = true;
	  absOldCHAN_WIDTH(i) = -oldCHAN_WIDTH(i);
	}
      }
      if(negativeWidths && verbose){
	os << LogIO::NORMAL
	   << " *** Encountered negative channel widths in input spectral window."
	   << LogIO::POST;
      }
    }

    Vector<double> transNewXin;
    Vector<double> transCHAN_WIDTH(oldNUM_CHAN);

    if(needTransform){
      transNewXin.resize(oldNUM_CHAN);
      // set up conversion
      Unit unit(std::string("Hz"));
      MFrequency::Ref fromFrame = MFrequency::Ref(theOldRefFrame, MeasFrame(phaseCenter, mObsPos, theObsTime));
      MFrequency::Ref toFrame = MFrequency::Ref(theFrame, MeasFrame(phaseCenter, mObsPos, theObsTime));
      MFrequency::Convert freqTrans(unit, fromFrame, toFrame);
      
      for(unsigned int i=0; i<oldNUM_CHAN; i++){
	transNewXin[i] = freqTrans(oldCHAN_FREQ[i]).get(unit).getValue();
	transCHAN_WIDTH[i] = freqTrans(oldCHAN_FREQ[i] +
				       absOldCHAN_WIDTH[i]/2.).get(unit).getValue()
	  - freqTrans(oldCHAN_FREQ[i] -
		      absOldCHAN_WIDTH[i]/2.).get(unit).getValue(); // eliminate possible offsets
      }
    }
    else {
      // just copy
      transNewXin.assign(oldCHAN_FREQ);
      transCHAN_WIDTH.assign(absOldCHAN_WIDTH);
    }

    // calculate new grid

    std::string message;

    if(!regridChanBounds(newChanLoBound, 
			 newChanHiBound,
			 t_cstart,  
			 t_bandwidth, 
			 t_cwidth, 
			 t_restfreq,
			 t_regridQuantity,
			 transNewXin, 
			 transCHAN_WIDTH,
			 message,
			 t_centerIsStart,
			 t_startIsEnd,
			 t_nchan,
			 t_width,
			 t_start
			 )
       ){ // there was an error
      os << LogIO::WARN << message << LogIO::POST;
      return false;
    }
    
    if(verbose){
      os << LogIO::NORMAL << message << LogIO::POST;
    }

    // we have a useful set of channel boundaries
    unsigned int newNUM_CHAN = newChanLoBound.size();
    
    // complete the calculation of the new channel centers and widths
    // from newNUM_CHAN, newChanLoBound, and newChanHiBound 
    newCHAN_FREQ.resize(newNUM_CHAN);
    newCHAN_WIDTH.resize(newNUM_CHAN);
    for(unsigned int i=0; i<newNUM_CHAN; i++){
      newCHAN_FREQ[i] = (newChanLoBound[i]+newChanHiBound[i])/2.;
      newCHAN_WIDTH[i] = newChanHiBound[i]-newChanLoBound[i];
      //cout << "new lo hi freq width " << newChanLoBound[i] << " " << newChanHiBound[i] << " " << newCHAN_FREQ[i] << " " << newCHAN_WIDTH[i] << endl;
    }
    
    return true;

  }
  

  bool SubMS::setRegridParameters(vector<int>& oldSpwId,
				  vector<int>& oldFieldId,
				  vector<int>& newDataDescId,
				  vector<bool>& regrid,
				  vector<bool>& transform,
				  vector<MDirection>& theFieldDirV,
				  vector<MPosition>& mObsPosV,
				  vector<MFrequency::Types>& fromFrameTypeV,
				  vector<MFrequency::Ref>& outFrameV,
				  vector< Vector<double> >& xold,
				  vector< Vector<double> >& xout,
				  vector< Vector<double> >& xin,
				  vector<int>& method,
				  bool& msModified,
				  const std::string& outframe,
				  const std::string& regridQuant,
				  const double regridVeloRestfrq,
				  const std::string& regridInterpMeth,
				  const double regridCenter,
				  const double regridBandwidth,
				  const double regridChanWidth,
				  const int regridPhaseCenterFieldId,
				  const MDirection regridPhaseCenter,
				  const bool writeTables,
				  LogIO& os,
				  std::string& regridMessage,
				  const bool centerIsStart,
				  const bool startIsEnd,
				  const int nchan,
				  const int width,
				  const int start
				  )
  {
    bool rval = true;

    // reset the "done" table.
    newDataDescId.resize(0);
    oldSpwId.resize(0);
    oldFieldId.resize(0);
    xold.resize(0);
    xin.resize(0);
    xout.resize(0);
    theFieldDirV.resize(0);
    mObsPosV.resize(0);
    fromFrameTypeV.resize(0);
    outFrameV.resize(0);
    MFrequency::Ref outFrame;
    method.resize(0);
    regrid.resize(0);	
    transform.resize(0);	
    
    // Determine the highest data_desc_id from the DATA_DESCRIPTION table
    MSDataDescription ddtable = ms_p.dataDescription();
    int origNumDataDescs = ddtable.nrow();
    int nextDataDescId = origNumDataDescs - 1;
    int numNewDataDesc = 0;

    // Determine the highest spw_id in the SPW table
    MSSpectralWindow spwtable = ms_p.spectralWindow();
    int origNumSPWs = spwtable.nrow();
    int nextSPWId = origNumSPWs - 1;
    int numNewSPWIds = 0;

    // Determine the highest row number in the SOURCE table
    int origNumSourceRows = 0;
    int nextSourceRow = -1;
    int numNewSourceRows = 0;
    MSSource* p_sourcetable = NULL;
    MSSourceColumns* p_sourceCol = NULL;
    if(Table::isReadable(ms_p.sourceTableName())){
      p_sourcetable = &(ms_p.source());
      p_sourceCol = new MSSourceColumns(*p_sourcetable);
      origNumSourceRows = p_sourcetable->nrow();
      nextSourceRow = origNumSourceRows - 1;
    }
    else if(!writeTables) { // there is no source table
      os << LogIO::NORMAL << "Note: MS contains no SOURCE table ..." << LogIO::POST;
      nextSourceRow = -1;
    }

    MSMainColumns mainCols(ms_p);
    ScalarColumn<int> fieldIdCol = mainCols.fieldId();
    ScalarColumn<int> DDIdCol = mainCols.dataDescId();
    ScalarMeasColumn<MEpoch> mainTimeMeasCol = mainCols.timeMeas();
    // other administrational tables

    MSDataDescColumns DDCols(ddtable);
    ScalarColumn<int> SPWIdCol = DDCols.spectralWindowId();

    MSSpWindowColumns SPWCols(spwtable);
    ScalarColumn<int> numChanCol = SPWCols.numChan();
    ArrayColumn<double> chanFreqCol = SPWCols.chanFreq();
    ArrayMeasColumn<MFrequency> chanFreqMeasCol = SPWCols.chanFreqMeas();
    ScalarColumn<int> measFreqRefCol = SPWCols.measFreqRef();
    ArrayColumn<double> chanWidthCol = SPWCols.chanWidth();
    ArrayColumn<double> effectiveBWCol = SPWCols.effectiveBW();
    ScalarColumn<double> refFrequencyCol = SPWCols.refFrequency();
    ScalarMeasColumn<MFrequency> refFrequencyMeasCol = SPWCols.refFrequencyMeas(); 
    ArrayColumn<double> resolutionCol = SPWCols.resolution();
    ScalarColumn<double> totalBandwidthCol = SPWCols.totalBandwidth();

    MSField fieldtable = ms_p.field();
    MSFieldColumns FIELDCols(fieldtable);
    //ArrayMeasColumn<MDirection> referenceDirMeasCol = FIELDCols.referenceDirMeasCol(); 
    //ScalarMeasColumn<MEpoch>& timeMeasCol = FIELDCols.timeMeas();
    ScalarColumn<int> FIELDsourceIdCol = FIELDCols.sourceId();

    // calculate mean antenna position for TOPO transformation
    MSAntenna anttable = ms_p.antenna();
    ROMSAntennaColumns ANTCols(anttable);
    ScalarMeasColumn<MPosition> ANTPositionMeasCol = ANTCols.positionMeas(); 
    ScalarColumn<bool> ANTflagRowCol = ANTCols.flagRow();
    int nAnt = 0;
    Vector<double> pos(3); pos=0;
    for (unsigned int i=0; i<anttable.nrow(); i++) {
      if(!ANTflagRowCol(i)){
	pos+=ANTPositionMeasCol(i).getValue().get();
	nAnt++;
      }
    }
    if(nAnt>0){
      pos /= double(nAnt);
    }
    else {
      os << LogIO::WARN << "No unflagged antennas in this MS. Cannot proceed with regridSpw ..." 
	 << LogIO::POST;
      return rval; 
    }

    MPosition mObsPos = ANTPositionMeasCol(0); // transfer reference frame
    mObsPos.set(MVPosition(pos)); // set coordinates

    // but use a tabulated version if available (as in clean)
    {
      MPosition Xpos;
      std::string Xobservatory;
      ROMSObservationColumns XObsCols(ms_p.observation());
      if (ms_p.observation().nrow() > 0) {
	Xobservatory = XObsCols.telescopeName()(mainCols.observationId()(0));
      }
      if (Xobservatory.length() == 0 || 
	  !MeasTable::Observatory(Xpos,Xobservatory)) {
	// unknown observatory, use the above calculated centroid position
	if(!writeTables){
	  os << LogIO::WARN << "Unknown observatory: \"" << Xobservatory 
	     << "\". Determining observatory position from antenna 0." << LogIO::POST;
	}
	Xpos=MPosition::Convert(ANTPositionMeasCol(0), MPosition::ITRF)();
      }
      else{
	if(!writeTables){
	  os << LogIO::NORMAL << "Using tabulated observatory position for " << Xobservatory << ":"
	     << LogIO::POST;
	  Xpos=MPosition::Convert(Xpos, MPosition::ITRF)();
	}
      }
      mObsPos = Xpos;
      if(!writeTables){
	ostringstream oss;
	oss <<  "   " << mObsPos << " (ITRF)";
	os << LogIO::NORMAL << oss.str() << LogIO::POST;
      }
    }
    
    // create time-sorted index for main table access
    unsigned int nMainTabRows = ms_p.nrow();
    Vector<unsigned int> sortedI(nMainTabRows);
    {
      Vector<double> mainTimesV = mainCols.time().getColumn();
      GenSortIndirect<double>::sort(sortedI,mainTimesV);
    }
    
    for(unsigned int mainTabRowI=0; mainTabRowI<nMainTabRows; mainTabRowI++){
    
      unsigned int mainTabRow = sortedI(mainTabRowI); // i.e. mainTabRow is sorted in Time

      // For each MAIN table row, the FIELD_ID cell and the DATA_DESC_ID cell are read 
      int theFieldId = fieldIdCol(mainTabRow);
      int theDataDescId = DDIdCol(mainTabRow);
      // and the SPW_ID extracted from the corresponding row in the
      // DATA_DESCRIPTION table.
      int theSPWId = -2;
      if (theDataDescId < origNumDataDescs){
	theSPWId = SPWIdCol(theDataDescId);
      }
      else {
	os << LogIO::SEVERE
           << "Incoherent MS: Found at main table row " << mainTabRow
	   << " reference to non-existing DATA_DESCRIPTION table entry "
           << theDataDescId
	   << LogIO::POST;
	rval = false;
	return rval;
      }

      // variables saying what has to be done for this row
      bool needTransform = false;
      bool doRegrid = false;
      int equivalentSpwFieldPair = -1;

      std::string message;

      //  The pair (theFieldId, theSPWId) is looked up in the "done table". 
      int iDone = -1;
      for (unsigned int i=0; i<oldSpwId.size(); i++){
	if(oldSpwId[i]==theSPWId && (oldFieldId[i]==theFieldId || regridPhaseCenterFieldId>=-1)){ 
	  // if common phase center is given, treat all fields the same
	  iDone = i;
	  break;
	}
      }

      if(iDone<0){ // this (theFieldId, theSPWId) pair was not yet encountered 

	// Determine information for new row in "done" table
	//   The information necessary for the transformation is extracted:  
	//   1) center frequency of each channel (taken from the CHAN_FREQ cell
	//      corresponding to theSPWId in the SPW table)
	Vector<double> newXin;
	newXin.assign(chanFreqCol(theSPWId));
	//      -> store in  xin (further below)
	//   2) reference frame for these frequencies (taken from the
	//      MEAS_FREQ_REF cell corresponding to theSPWId in the SPW table)
	MFrequency::Types theOldRefFrame = MFrequency::castType(measFreqRefCol(theSPWId));
	//      -> store in oldRefFrame[numNewDataDesc] (further below)
	//   3) in case either the original or the destination reference frame
	//      is TOPO or GEO, we need the observation time
	//      (taken from the time of the first integration for this (theFieldId, theSPWId) pair)
	//      -> store in obsTime[numNewDataDesc] (further below)
       	MEpoch theObsTime = mainTimeMeasCol(mainTabRow);
	  ////      (taken uniformly for the whole MS from the first row of the MS
	  ////      which is also the earliest row because it is time-sorted)
       	  //MEpoch theObsTime = mainTimeMeasCol(0);
	//   4) direction of the field, i.e. the phase center
	MDirection theFieldDir;
	if(regridPhaseCenterFieldId<-1){ // take it from the PHASE_DIR cell
	                                 // corresponding to theFieldId in the FIELD table)
	  theFieldDir = FIELDCols.phaseDirMeasCol()(theFieldId)(IPosition(1,0));
	}
	else if(regridPhaseCenterFieldId==-1){ // use the given direction
	  theFieldDir = regridPhaseCenter;
	}
	else if((unsigned int)regridPhaseCenterFieldId < fieldtable.nrow()){ // use this valid field ID
	  theFieldDir = FIELDCols.phaseDirMeasCol()(regridPhaseCenterFieldId)(IPosition(1,0));
	}
	else{
	  os << LogIO::SEVERE << "Field to be used as phase center, id " 
	     << regridPhaseCenterFieldId 
	     << ", does not exist." << LogIO::POST;
	  return false;
	}
	//	cout << "theFieldId = " << theFieldId << ", theObsTime = " << theObsTime
	//	     << ", theFieldDir = " << theFieldDir.getAngle() << endl;

	//      -> store in fieldDir[numNewDataDesc] (further below)
	//   5) in case either the original or the destination reference frame
	//      (but not both) are TOPO, we need the observatory position
	//      (from the mean antenna position calculated above) 
	//      -> store in obsPos[numNewDataDesc] (further below)

	// Determine if a reference frame transformation is necessary
	// Bool 	getType (MFrequency::Types &tp, const String &in)
	needTransform = true;
	MFrequency::Types theFrame;
	if(outframe==""){ // no ref frame given 
	  // keep the reference frame as is
	  theFrame = theOldRefFrame;
	  needTransform = false;
	}
	else if(!MFrequency::getType(theFrame, outframe)){
	  os << LogIO::SEVERE
             << "Parameter \"outframe\" value " << outframe << " is invalid." 
	     << LogIO::POST;
	  return false;
	}
	else if (theFrame == theOldRefFrame){
	  needTransform = false;
	}

	// Perform the pure frequency transformation (no regridding yet)
	Vector<double> transNewXin;
	// also take care of the other parameters of the spectral window
	int oldNUM_CHAN = numChanCol(theSPWId);
	Vector<double> oldCHAN_WIDTH = chanWidthCol(theSPWId);
	{
	  bool negativeWidths = false;
	  for(unsigned int i=0; i<oldCHAN_WIDTH.nelements(); i++){
	    if(oldCHAN_WIDTH(i) < 0.){
	      negativeWidths = true;
	      oldCHAN_WIDTH(i) = -oldCHAN_WIDTH(i);
	    }
	  }
	  if(negativeWidths){
	    os << LogIO::NORMAL
	       << " *** Encountered negative channel widths in SPECTRAL_WINDOW table."
	       << LogIO::POST;
	  }
	}
	MFrequency oldREF_FREQUENCY = refFrequencyMeasCol(theSPWId);
	double oldTOTAL_BANDWIDTH = totalBandwidthCol(theSPWId);
	Vector<double> oldEFFECTIVE_BW = effectiveBWCol(theSPWId);
	Vector<double> oldRESOLUTION = resolutionCol(theSPWId);

	// storage for values with pure freq trafo applied
	Vector<double> transCHAN_WIDTH(oldNUM_CHAN);
	MFrequency transREF_FREQUENCY;
	double transTOTAL_BANDWIDTH;
	Vector<double> transRESOLUTION(oldNUM_CHAN);;

	if(needTransform){

	  transNewXin.resize(oldNUM_CHAN);
	  // set up conversion
	  Unit unit(std::string("Hz"));
	  MFrequency::Ref fromFrame = MFrequency::Ref(theOldRefFrame, MeasFrame(theFieldDir, mObsPos, theObsTime));
	  MFrequency::Ref toFrame = MFrequency::Ref(theFrame, MeasFrame(theFieldDir, mObsPos, theObsTime));
	  MFrequency::Convert freqTrans(unit, fromFrame, toFrame);
	  
	  // also create the reference for storage in the "Done" table
	  outFrame = MFrequency::Ref(theFrame, MeasFrame(theFieldDir, mObsPos, theObsTime));

	  for(int i=0; i<oldNUM_CHAN; i++){
	    transNewXin[i] = freqTrans(newXin[i]).get(unit).getValue();
	    transCHAN_WIDTH[i] = freqTrans(newXin[i] +
					   oldCHAN_WIDTH[i]/2.).get(unit).getValue()
	      - freqTrans(newXin[i] -
                          oldCHAN_WIDTH[i]/2.).get(unit).getValue(); // eliminate possible offsets
	    transRESOLUTION[i] = freqTrans(newXin[i] +
                                           oldRESOLUTION[i]/2.).get(unit).getValue() 
	      - freqTrans(newXin[i]
                          - oldRESOLUTION[i] / 2.0).get(unit).getValue(); // eliminate possible offsets
	  }
	  transREF_FREQUENCY = freqTrans(oldREF_FREQUENCY);
	  transTOTAL_BANDWIDTH = transNewXin[oldNUM_CHAN-1] +
            transCHAN_WIDTH[oldNUM_CHAN-1]/2. - transNewXin[0] + transCHAN_WIDTH[0]/2.;
	}
	else {
	  // just copy
	  transNewXin.assign(newXin);
	  transCHAN_WIDTH.assign(oldCHAN_WIDTH);
	  transRESOLUTION.assign(oldRESOLUTION);
	  transREF_FREQUENCY = oldREF_FREQUENCY;
	  transTOTAL_BANDWIDTH = oldTOTAL_BANDWIDTH;
	}

	// (reference frame transformation completed)


	// storage for values with complete freq trafo + regridding applied
	// (set to default values for the case of no regridding)
	Vector<double> newXout;
	newXout.assign(transNewXin);
	int newNUM_CHAN = oldNUM_CHAN;
	Vector<double> newCHAN_WIDTH;
	newCHAN_WIDTH.assign(transCHAN_WIDTH);
	MFrequency newREF_FREQUENCY = transREF_FREQUENCY;
	Vector<double> newRESOLUTION;
	newRESOLUTION.assign(transRESOLUTION);
	double newTOTAL_BANDWIDTH = transTOTAL_BANDWIDTH;
	Vector<double> newEFFECTIVE_BW;
	newEFFECTIVE_BW.assign(oldEFFECTIVE_BW);
	int theMethod;

	// check if theSPWId was already handled
	int iDone2 = -1;
	for (unsigned int i=0; i<oldSpwId.size(); i++){
	  if(oldSpwId[i]==theSPWId){
	    iDone2 = i;
	    break;
	  }
	}
	equivalentSpwFieldPair = iDone2;

	if(equivalentSpwFieldPair>=0 && !needTransform){ 
          // a transformation was not needed, 
          // i.e. the operation on this SPW is independent of the FIELD
	  // and (since equivalentSpwFieldPair>=0) this SPW was already processed
	  // so we can reuse a previous SpwFieldPair

	  // get the parameters from the "done table"
	  theSPWId = oldSpwId[equivalentSpwFieldPair];
	  // don't get the field id!
	  theDataDescId = newDataDescId[equivalentSpwFieldPair] + origNumDataDescs; 
	  transNewXin.assign(xin[equivalentSpwFieldPair]);
	  newXout.assign(xout[equivalentSpwFieldPair]);
	  theMethod = method[equivalentSpwFieldPair];
	  doRegrid = regrid[equivalentSpwFieldPair];

	}
	else {
	  // Determine if regridding is necessary and set the parameters (at
	  // the same time, determine if the transformation is non-linear. If
	  // so set trafoNonlin (further below).)
	  
	  std::string methodName;
	  
	  if(regridQuant=="" ||
	     (regridCenter<-1E30 &&  regridBandwidth <= 0. && regridChanWidth <= 1. 
	      && regridQuant=="chan")
	     ){
	    // No regridding will take place.
	    // Set the interpol methods to some dummy value
	    theMethod = (int) InterpolateArray1D<double,Complex>::linear;
	    methodName = "linear";
	    message = " output frame = " + MFrequency::showType(theFrame) + " (pure transformation of the channel definition)";
	    // cout <<  regridQuant << " " << regridCenter << " " << regridBandwidth << " " << regridChanWidth << endl;
	  }
	  else { // a regrid quantity was chosen
	    // determine interpolation method (this is common for all possible
	    // values of regridQuant)
	    std::string meth=regridInterpMeth;
	    casacore::ToLowerCaseInPlace(meth);
	    if((meth.find("nearest") != std::string::npos)){
	      theMethod = (int) InterpolateArray1D<double,Complex>::nearestNeighbour;
	      methodName = "nearestNeighbour";
	    }
	    else if((meth.find("splin") != std::string::npos)){
	      theMethod = (int) InterpolateArray1D<double,Complex>::spline;
	      methodName = "spline";
	    }	    
	    else if((meth.find("cub") != std::string::npos)){
	      theMethod = (int) InterpolateArray1D<double,Complex>::cubic;
	      methodName = "cubic spline";
	    }
	    else if((meth.find("fft") != std::string::npos)){
	      // check if input grid is equidistant in frequency
	      bool isEquidistant = true;
	      double sep = fabs(transCHAN_WIDTH(0));
	      for(unsigned int i=1; i<transCHAN_WIDTH.size(); i++){
		if((fabs(transCHAN_WIDTH(i)-transCHAN_WIDTH(i-1))>0.1)
		   || fabs(fabs(transNewXin(i)-transNewXin(i-1))-sep)>0.1 ){
		  isEquidistant = false;
		  break;
		}
		sep = fabs(transNewXin(i)-transNewXin(i-1));
	      }

	      if(isEquidistant){
		theMethod = (int) useFFTShift;
		methodName = "fftshift";
	      }
	      else{
		theMethod = (int) useLinIntThenFFTShift;
		methodName = "fftshift (preceeded by a linear transform to make grid equidistant)";
	      }
	      // for this method to work, the output grid needs to be equidistant in frequency
	      if(!(regridQuant=="freq" || regridQuant=="vrad" 
		   || (regridQuant=="chan" && isEquidistant) // (chan equidistance depends on input grid) 
		   )){
		os << LogIO::SEVERE
		   << "Parameter \"interpolation\" value \"" << meth << "\" requires an output grid equidistant in frequency."
		   << endl << "Cannot proceed." 
		   << LogIO::POST;
		return false;
	      }
	    }
	    else {
	      if(!(meth.find("linear") != std::string::npos) && meth!=""){
		os << LogIO::WARN
                   << "Parameter \"interpolation\" value \"" << meth << "\" is invalid." 
		   << LogIO::POST;
		return false;
	      }
	      theMethod = (int) InterpolateArray1D<double,Complex>::linear;
	      methodName = "linear";
	    }
	    
	    Vector<double> newChanLoBound;
	    Vector<double> newChanHiBound;
	    
	    if(!regridChanBounds(newChanLoBound, 
				 newChanHiBound,
				 regridCenter,  
				 regridBandwidth, 
				 regridChanWidth, 
				 regridVeloRestfrq,
				 regridQuant,
				 transNewXin, 
				 transCHAN_WIDTH,
				 message,
				 centerIsStart,
				 startIsEnd,
				 nchan,
				 width,
				 start
				 )
	       ){ // there was an error
	      os << LogIO::SEVERE << message << LogIO::POST;
	      throw(AipsError("Regridding failed."));
	      //return False;
	    }
	    
	    // we have a useful set of channel boundaries
	    newNUM_CHAN = newChanLoBound.size();
	    
	    if(theMethod==(int) useFFTShift
	       && newNUM_CHAN != oldNUM_CHAN){ // need to precede by lin. interpol. after all
	      theMethod = (int) useLinIntThenFFTShift;
	    }

	    message = "input frame = " + MFrequency::showType(theOldRefFrame) 
	      + ", output frame = " + MFrequency::showType(theFrame)
              + "\n" + message + " Interpolation Method = " + methodName;
	    
	    // complete the calculation of the new spectral window parameters
	    // from newNUM_CHAN, newChanLoBound, and newChanHiBound 
	    newXout.resize(newNUM_CHAN);
	    newCHAN_WIDTH.resize(newNUM_CHAN);
	    newRESOLUTION.resize(newNUM_CHAN);
 	    newEFFECTIVE_BW.resize(newNUM_CHAN);
	    for(int i=0; i<newNUM_CHAN; i++){
	      newXout[i] = (newChanLoBound[i]+newChanHiBound[i])/2.;
	      newCHAN_WIDTH[i] = newChanHiBound[i]-newChanLoBound[i];
	      newRESOLUTION[i] = newCHAN_WIDTH[i]; // to be revisited
	      newEFFECTIVE_BW[i] = newCHAN_WIDTH[i]; // to be revisited
	    }
	    // set the reference frequency to the central frequency of the first channel,
	    // keeping the already changed frame
	    MVFrequency mvf(newXout[0]);
	    newREF_FREQUENCY.set(mvf);
	    
	    // trivial definition of the bandwidth
	    newTOTAL_BANDWIDTH = newChanHiBound[newNUM_CHAN-1]-newChanLoBound[0];

// 	    // effective bandwidth needs to be interpolated in quadrature
// 	    Vector<Double> newEffBWSquared(newNUM_CHAN);
// 	    Vector<Double> oldEffBWSquared(oldEFFECTIVE_BW);
// 	    for(Int i=0; i<oldNUM_CHAN; i++){
// 	      oldEffBWSquared[i] *= oldEffBWSquared[i];
// 	    }
// 	    InterpolateArray1D<Double, Double>::interpolate(newEffBWSquared, newXout,
//                                                             transNewXin,
//                                                             oldEffBWSquared,
//                                                             InterpolateArray1D<Double,Double>::linear);
// 	    for(uInt i=0; i<newNUM_CHAN; i++){
// 	      newEFFECTIVE_BW[i] = sqrt(newEffBWSquared[i]);
// 	    }

	    if(!allEQ(newXout, transNewXin)){ // grids are different
	      doRegrid = true;
	    }
	    
	  } // end if (regridQuant=="" ... 
	  
	  if(writeTables && (needTransform || doRegrid)){
            // new SPW amd DD table rows may need to be created
	    
	    // Create new row in the SPW table (with ID nextSPWId) by copying
	    // all information from row theSPWId
	    if(!spwtable.canAddRow()){
	      os << LogIO::WARN
                 << "Unable to add new row to SPECTRAL_WINDOW table. Cannot proceed with regridSpw ..." 
		 << LogIO::POST;
	      return false;
	    }
	    
	    numNewSPWIds++;
	    nextSPWId++;
	    
	    // prepare parameter string for later entry into MS history and report to logger
	    {    
	      ostringstream param;
	      param << "Regridded spectral window "
		    << nextSPWId - origNumSPWs << " will be created for field " 
		    << theFieldId << " with parameters " << endl
                    << message << endl;
	      regridMessage += param.str(); // append
	      os << LogIO::NORMAL << param.str() << LogIO::POST;
	    }
	    
	    spwtable.addRow();
	    TableRow SPWRow(spwtable);
	    TableRecord spwRecord = SPWRow.get(theSPWId);
	    // TODO        Warn if the original channels are not contiguous or overlap!
	    SPWRow.putMatchingFields(nextSPWId, spwRecord);
	    
	    // and replacing the following columns with updated information:
	    // Store xout as new value of CHAN_FREQ.
	    chanFreqCol.put(nextSPWId, newXout);
	    numChanCol.put(nextSPWId, newNUM_CHAN);
	    chanWidthCol.put(nextSPWId,  newCHAN_WIDTH);
	    refFrequencyCol.put(nextSPWId, newREF_FREQUENCY.getValue());
	    measFreqRefCol.put(nextSPWId, (int)theFrame);
	    totalBandwidthCol.put(nextSPWId, newTOTAL_BANDWIDTH);
	    effectiveBWCol.put(nextSPWId, newEFFECTIVE_BW);
	    resolutionCol.put(nextSPWId, newRESOLUTION);
	    
	    msModified = true;
	    //   Create a new row in the DATA_DESCRIPTION table and enter
	    //   nextSPWId in the SPW_ID column, copy the polarization id and
	    //   the flag_row content from the old DATA_DESCRIPTION row.
	    if(!ddtable.canAddRow()){
	      os << LogIO::WARN
                 << "Unable to add new row to DATA_DESCRIPTION table.  Cannot proceed with regridSpw ..." 
		 << LogIO::POST;
	      return false;
	    }
	    numNewDataDesc++;
	    nextDataDescId++;
	    ddtable.addRow();
	    TableRow DDRow(ddtable);
	    TableRecord DDRecord = DDRow.get(theDataDescId);
	    DDRow.putMatchingFields(nextDataDescId, DDRecord);

            // anticipate the deletion of the original SPW table rows
	    SPWIdCol.put(nextDataDescId, nextSPWId - origNumSPWs); 
	    
	    // writing the value of nextDataDescId into the DATA_DESC_ID cell
	    // of the present MAIN table row.  will be done in the main regridSpw
	    // method
	    theDataDescId = nextDataDescId;
	  
	  } // end if(writeTables && (needTransform || doRegrid)

	} // end if there is a reusable SPW row

	if(writeTables && (needTransform || doRegrid)){
          // a new SOURCE table row has to be created

          // Add a row to the SOURCE table by copying the contents from the row
          // identified by the SOURCE_ID cell in the row theFieldId from the
          // FIELD table. Set the value of the cell SPECTRAL_WINDOW_ID in this
          // new row to the value nextSPWId column.
	  if(nextSourceRow>=0){ // there is a source table
	    if(!p_sourcetable->canAddRow()){
	      os << LogIO::WARN
                 << "Unable to add new row to SOURCE table. Cannot proceed with regridSpw ..." 
		 << LogIO::POST;
	      return false;
	    }
	    numNewSourceRows++;
	    nextSourceRow++;
	    // find the row in the SOURCE table which has
	    // SOURCE_ID==theSOURCEId and SPW_ID==theSPWId
	    int theSOURCEId = FIELDsourceIdCol(theFieldId);
	    ScalarColumn<int> SOURCEsourceIdCol = p_sourceCol->sourceId();
	    ScalarColumn<int> SOURCESPWIdCol = p_sourceCol->spectralWindowId();
	    int foundRow = -1;
	    for(int i=0; i<nextSourceRow; i++){
	      if(SOURCEsourceIdCol(i) == theSOURCEId && (SOURCESPWIdCol(i)==theSPWId || SOURCESPWIdCol(i)==-1)){
		foundRow = i;
		break;
	      }
	    }
	    if(foundRow<0){ 
	      os << LogIO::SEVERE << "Incoherent MS: Did not find SOURCE table entry with SOURCE_ID == " 
		 << theSOURCEId << " and  SPECTRAL_WINDOW_ID == " << theSPWId << endl
		 <<" even though the FIELD and the DATA_DESCRIPTION table entries for main table row " 
		 << mainTabRow << " refer to it." 
		 << LogIO::POST;
	      return false;
	    }
	    else { // found matching row
	      p_sourcetable->addRow();
	      TableRow SOURCERow(*p_sourcetable);
	      TableRecord SOURCERecord = SOURCERow.get(foundRow);
	      SOURCERow.putMatchingFields(nextSourceRow, SOURCERecord);

              // anticipate the deletion of the original SPW rows
	      SOURCESPWIdCol.put(nextSourceRow, nextSPWId - origNumSPWs);
	    }
	      
	  } // end if there is a source table
	}

	//Put a new row into the "done" table.
	// (do all the push_backs in one place)
	oldSpwId.push_back(theSPWId);
	oldFieldId.push_back(theFieldId);

        // anticipate the deletion of the original DD rows
	newDataDescId.push_back(theDataDescId - origNumDataDescs);

	xold.push_back(newXin);
	xin.push_back(transNewXin);
	xout.push_back(newXout);
	method.push_back(theMethod);
	regrid.push_back(doRegrid);
	transform.push_back(needTransform);
	theFieldDirV.push_back(theFieldDir);
	mObsPosV.push_back(mObsPos);
	fromFrameTypeV.push_back(theOldRefFrame);
	outFrameV.push_back(outFrame);

      } // end if(!alreadyDone)
      // reference frame transformation and regridding of channel definition completed
      ////////////////////

    } // end loop over main table

    if(writeTables && msModified){
      // delete the original rows in DD, SPW, and SOURCE if necessary
      if(numNewDataDesc>0){
	for(int i=0; i<origNumDataDescs; i++){
	  ddtable.removeRow(0);
	}
      }
      if(numNewSPWIds>0){
	for(int i=0; i<origNumSPWs; i++){
	  spwtable.removeRow(0);
	}
      }
      if(numNewSourceRows>0){
	for(int i=0; i<origNumSourceRows; i++){
	  p_sourcetable->removeRow(0);
	}
      }

      // prepare parameter string for later entry into MS history
      ostringstream param;
      param << "Added " << numNewDataDesc
            << " new rows to the DATA_DESCRIPTION table and deleted "
            << origNumDataDescs << " old ones." << endl
            << "Added " << numNewSPWIds
            << " rows to the SPECTRAL_WINDOW table and deleted " << origNumSPWs 
            << " old ones." << endl
            << "Added " << numNewSourceRows
            << " rows to the SOURCE table and deleted " << origNumSourceRows
            << " old ones.";
      regridMessage += param.str() + "\n"; // append

      os << LogIO::NORMAL << param.str() <<  LogIO::POST;
    }

    delete p_sourceCol;

    return rval;
  }

  bool SubMS::combineSpws(const Vector<int>& spwids,
			  const bool noModify,
			  Vector<double>& newCHAN_FREQ,
			  Vector<double>& newCHAN_WIDTH,
			  bool verbose){
    
    LogIO os(LogOrigin("SubMS", "combineSpws()"));
      
    // Analyse spwids

    if(spwids.nelements()==0){
      os << LogIO::WARN << "No SPWs selected for combination ..." <<  LogIO::POST;
      return true;
    }

    std::string tempNewName = ms_p.tableName()+".spwCombined"; // temporary name for the MS to store the result

    bool allScratchColsPresent = false;

    { // begin scope for MS related objects

      // find all existing spws, 
      MSSpectralWindow spwtable = ms_p.spectralWindow();
      int origNumSPWs = spwtable.nrow();
      int newSPWId = origNumSPWs;

      vector<int> spwsToCombine;
      Vector<bool> includeIt(origNumSPWs, false);

      if(spwids(0) == -1){
	for(int i=0; i<origNumSPWs; i++){
	  spwsToCombine.push_back(i);
	  includeIt(i) = true;
	}
      }
      else {
	for(unsigned int i=0; i<spwids.nelements(); i++){
	  if(spwids(i)<origNumSPWs && spwids(i)>=0){
	    spwsToCombine.push_back(spwids(i));
	    includeIt(spwids(i)) = true;
	  }
	  else{
	    os << LogIO::SEVERE << "Invalid SPW ID selected for combination " << spwids(i) 
	       << "valid range is 0 - " << origNumSPWs-1 << ")" << LogIO::POST;
	    return false;
	  }
	}
      }
      if(spwsToCombine.size()<=1){
	if(verbose){
	  os << LogIO::NORMAL << "Less than two SPWs selected. No combination necessary."
	     << LogIO::POST;
	}
	return true;
      }
      
      // sort the spwids
      std::sort(spwsToCombine.begin(), spwsToCombine.end());

      unsigned int nSpwsToCombine = spwsToCombine.size();

      // prepare access to the SPW table
      ROMSSpWindowColumns SPWColrs(spwtable);
      ScalarColumn<int> numChanColr = SPWColrs.numChan();
      ArrayColumn<double> chanFreqColr = SPWColrs.chanFreq();
      ArrayColumn<double> chanWidthColr = SPWColrs.chanWidth();
      //    ArrayMeasColumn<MFrequency> chanFreqMeasColr = SPWColrs.chanFreqMeas();
      ScalarColumn<int> measFreqRefColr = SPWColrs.measFreqRef();
      ArrayColumn<double> effectiveBWColr = SPWColrs.effectiveBW();
      ScalarColumn<double> refFrequencyColr = SPWColrs.refFrequency();
      //    ScalarMeasColumn<MFrequency> refFrequencyMeasColr = SPWColrs.refFrequencyMeas(); 
      ArrayColumn<double> resolutionColr = SPWColrs.resolution();
      ScalarColumn<double> totalBandwidthColr = SPWColrs.totalBandwidth();

      // create a list of the spw ids sorted by first (lowest) channel frequency
      vector<int> spwsSorted(nSpwsToCombine);
      Vector<bool> isDescending(origNumSPWs, false);
      bool negChanWidthWarned = false;
      {
	double* firstFreq = new double[nSpwsToCombine];
	unsigned int count = 0;
	for(unsigned int i=0; (int)i<origNumSPWs; i++){
	  if(includeIt(i)){
	    Vector<double> CHAN_FREQ(chanFreqColr(i));
	    // if frequencies are ascending, take the first channel, otherwise the last
	    unsigned int nCh = CHAN_FREQ.nelements();
	    if(CHAN_FREQ(0)<=CHAN_FREQ(nCh-1)){
	      firstFreq[count] = CHAN_FREQ(0);
	    }
	    else{
	      firstFreq[count] = CHAN_FREQ(nCh-1);
	      isDescending(i) = true;
	    }	   
	    count++;
	  }
	}
	Sort sort;
	sort.sortKey (firstFreq, TpDouble); // define sort key
	Vector<unsigned int> inx(nSpwsToCombine);
	sort.sort(inx, nSpwsToCombine);
	for (unsigned int i=0; i<nSpwsToCombine; i++) {
	  spwsSorted[i] = spwsToCombine[inx(i)];
	}
	delete[] firstFreq;
      }

      int id0 = spwsSorted[0];

      unsigned int newNUM_CHAN = numChanColr(id0);
      newCHAN_FREQ.assign(chanFreqColr(id0));
      newCHAN_WIDTH.assign(chanWidthColr(id0));
      bool newIsDescending = isDescending(id0);
      {
	bool negativeWidths = false;
	for(unsigned int i=0; i<newNUM_CHAN; i++){
	  if(newCHAN_WIDTH(i) < 0.){
	    negativeWidths = true;
	    newCHAN_WIDTH(i) = -newCHAN_WIDTH(i);
	  }
	}
	if(negativeWidths && verbose){
	  os << LogIO::NORMAL
	     << " *** Encountered negative channel widths in SPECTRAL_WINDOW table."
	     << LogIO::POST;
	  negChanWidthWarned = true;
	}
      }

      if(newIsDescending){ // need to reverse the order for processing 
	Vector<double> tempF, tempW;
	tempF.assign(newCHAN_FREQ);
	tempW.assign(newCHAN_WIDTH);
	for(unsigned int i=0; i<newNUM_CHAN; i++){
	  newCHAN_FREQ(i) = tempF(newNUM_CHAN-1-i);
	  newCHAN_WIDTH(i) = tempW(newNUM_CHAN-1-i);
	}
      }

      Vector<double> newEFFECTIVE_BW(effectiveBWColr(id0));
      double newREF_FREQUENCY(refFrequencyColr(id0));
      //MFrequency newREF_FREQUENCY = refFrequencyMeasColr(id0);
      int newMEAS_FREQ_REF = measFreqRefColr(id0);
      Vector<double> newRESOLUTION(resolutionColr(id0));
      double newTOTAL_BANDWIDTH = totalBandwidthColr(id0);

      vector<int> averageN; // for each new channel store the number of old channels to average over
      vector<vector<int> > averageWhichSPW; // for each new channel store the
      // (old) SPWs to average over  
      vector<vector<int> > averageWhichChan; // for each new channel store the
      // channel numbers to av. over
      vector<vector<double> > averageChanFrac; // for each new channel store the
      // channel fraction for each old channel
      // initialise the averaging vectors
      for(unsigned int i=0; i<newNUM_CHAN; i++){
	averageN.push_back(1);
	vector<int> tv; // just a temporary auxiliary vector
	tv.push_back(id0);
	averageWhichSPW.push_back(tv);
	if(newIsDescending){
	  tv[0] = newNUM_CHAN-1-i;
	}
	else{
	  tv[0] = i;
	}
	averageWhichChan.push_back(tv);
	vector<double> tvd; // another one
	tvd.push_back(1.);
	averageChanFrac.push_back(tvd);
      }

      if(verbose){
	os << LogIO::NORMAL << "Original SPWs sorted by first (lowest) channel frequency:" << LogIO::POST;

	ostringstream oss; // needed for iomanip functions
	oss << "   SPW " << std::setw(3) << id0 << ": " << std::setw(5) << newNUM_CHAN 
	    << " channels, first channel = " << std::setprecision(9) << std::setw(14) << std::scientific << newCHAN_FREQ(0) << " Hz";
	if(newNUM_CHAN>1){
	  oss << ", last channel = " << std::setprecision(9) << std::setw(14) << std::scientific << newCHAN_FREQ(newNUM_CHAN-1) << " Hz";
	}
	os << LogIO::NORMAL << oss.str() << LogIO::POST;
      }

      // loop over remaining given spws
      for(unsigned int i=1; i<nSpwsToCombine; i++){
	int idi = spwsSorted[i];
      
	unsigned int newNUM_CHANi = numChanColr(idi);
	Vector<double> newCHAN_FREQi(chanFreqColr(idi));
	Vector<double> newCHAN_WIDTHi(chanWidthColr(idi));
	bool newIsDescendingI = isDescending(idi);
	{
	  bool negativeWidths = false;
	  for(unsigned int ii=0; ii<newNUM_CHANi; ii++){
	    if(newCHAN_WIDTHi(ii) < 0.){
	      negativeWidths = true;
	      newCHAN_WIDTHi(ii) = -newCHAN_WIDTHi(ii);
	    }
	  }
	  if(negativeWidths && !negChanWidthWarned && verbose){
	    os << LogIO::NORMAL
	       << " *** Encountered negative channel widths in SPECTRAL_WINDOW table."
	       << LogIO::POST;
	    negChanWidthWarned = true;
	  }
	}
	if(newIsDescendingI){ // need to reverse the order for processing 
	  Vector<double> tempF, tempW;
	  tempF.assign(newCHAN_FREQi);
	  tempW.assign(newCHAN_WIDTHi);
	  for(unsigned int ii=0; ii<newNUM_CHANi; ii++){
	    newCHAN_FREQi(ii) = tempF(newNUM_CHANi-1-ii);
	    newCHAN_WIDTHi(ii) = tempW(newNUM_CHANi-1-ii);
	  }
	}

	Vector<double> newEFFECTIVE_BWi(effectiveBWColr(idi));
	//Double newREF_FREQUENCYi(refFrequencyColr(idi));
	//MFrequency newREF_FREQUENCYi = refFrequencyMeasColr(idi);
	int newMEAS_FREQ_REFi = measFreqRefColr(idi);
	Vector<double> newRESOLUTIONi(resolutionColr(idi));
	//Double newTOTAL_BANDWIDTHi = totalBandwidthColr(idi);

	if(verbose){
	  ostringstream oss; // needed for iomanip functions
	  oss << "   SPW " << std::setw(3) << idi << ": " << std::setw(5) << newNUM_CHANi 
	      << " channels, first channel = " << std::setprecision(9) << std::setw(14) << std::scientific << newCHAN_FREQi(0) << " Hz";
	  if(newNUM_CHANi>1){
	    oss << ", last channel = " << std::setprecision(9) << std::setw(14) << std::scientific << newCHAN_FREQi(newNUM_CHANi-1) << " Hz";
	  }
	  os << LogIO::NORMAL << oss.str() << LogIO::POST;
	}

	vector<double> mergedChanFreq;
	vector<double> mergedChanWidth;
	vector<double> mergedEffBW;
	vector<double> mergedRes;
	vector<int> mergedAverageN;
	vector<vector<int> > mergedAverageWhichSPW;
	vector<vector<int> > mergedAverageWhichChan;
	vector<vector<double> > mergedAverageChanFrac;

	// check for compatibility
	if(newMEAS_FREQ_REFi != newMEAS_FREQ_REF){
	  os << LogIO::WARN
	     << "SPW " << idi << " cannot be combined with SPW " << id0 << ". Non-matching ref. frame."
	     << LogIO::POST;
	  return false;
	}

	// append or prepend spw to new spw
	// overlap at all?
	if(newCHAN_FREQ(newNUM_CHAN-1) + newCHAN_WIDTH(newNUM_CHAN-1)/2. 
	   < newCHAN_FREQi(0) - newCHAN_WIDTHi(0)/2.) {
	  // no overlap, and need to append
	  for(unsigned int j=0; j<newNUM_CHAN; j++){
	    mergedChanFreq.push_back(newCHAN_FREQ(j));
	    mergedChanWidth.push_back(newCHAN_WIDTH(j));
	    mergedEffBW.push_back(newEFFECTIVE_BW(j));
	    mergedRes.push_back(newRESOLUTION(j));
	    mergedAverageN.push_back(averageN[j]);
	    mergedAverageWhichSPW.push_back(averageWhichSPW[j]);
	    mergedAverageWhichChan.push_back(averageWhichChan[j]);
	    mergedAverageChanFrac.push_back(averageChanFrac[j]);
	  }
	  vector<int> tv;
	  tv.push_back(idi); // origin is spw idi
	  vector<int> tv2;
	  tv2.push_back(0);
	  vector<double> tvd;
	  tvd.push_back(1.); // fraction is 1.
	  for(unsigned int j=0; j<newNUM_CHANi; j++){
	    mergedChanFreq.push_back(newCHAN_FREQi(j));
	    mergedChanWidth.push_back(newCHAN_WIDTHi(j));
	    mergedEffBW.push_back(newEFFECTIVE_BWi(j));
	    mergedRes.push_back(newRESOLUTIONi(j));
	    mergedAverageN.push_back(1); // so far only one channel
	    mergedAverageWhichSPW.push_back(tv);
	    if(newIsDescendingI){
	      tv2[0] = newNUM_CHANi-1-j;
	    }
	    else{
	      tv2[0] = j;
	    }
	    mergedAverageWhichChan.push_back(tv2); // channel number is j
	    mergedAverageChanFrac.push_back(tvd);
	  }
	}
	else if( newCHAN_FREQ(0) - newCHAN_WIDTH(0)/2. 
		 > newCHAN_FREQi(newNUM_CHANi-1) + newCHAN_WIDTHi(newNUM_CHANi-1)/2.){ 
	  // no overlap, need to prepend
	  vector<int> tv;
	  tv.push_back(idi); // origin is spw idi
	  vector<int> tv2;
	  tv2.push_back(0);
	  vector<double> tvd;
	  tvd.push_back(1.); // fraction is 1.
	  for(unsigned int j=0; j<newNUM_CHANi; j++){
	    mergedChanFreq.push_back(newCHAN_FREQi(j));
	    mergedChanWidth.push_back(newCHAN_WIDTHi(j));
	    mergedEffBW.push_back(newEFFECTIVE_BWi(j));
	    mergedRes.push_back(newRESOLUTIONi(j));
	    mergedAverageN.push_back(1); // so far only one channel
	    mergedAverageWhichSPW.push_back(tv);
	    if(newIsDescendingI){
	      tv2[0] = newNUM_CHANi-1-j;
	    }
	    else{
	      tv2[0] = j;
	    }
	    mergedAverageWhichChan.push_back(tv2); // channel number is j
	    mergedAverageChanFrac.push_back(tvd);
	  }
	  for(unsigned int j=0; j<newNUM_CHAN; j++){
	    mergedChanFreq.push_back(newCHAN_FREQ(j));
	    mergedChanWidth.push_back(newCHAN_WIDTH(j));
	    mergedEffBW.push_back(newEFFECTIVE_BW(j));
	    mergedRes.push_back(newRESOLUTION(j));
	    mergedAverageN.push_back(averageN[j]);
	    mergedAverageWhichSPW.push_back(averageWhichSPW[j]);
	    mergedAverageWhichChan.push_back(averageWhichChan[j]);
	    mergedAverageChanFrac.push_back(averageChanFrac[j]);
	  }
	}
	else{ // there is overlap
	  int id0StartChan = 0;
	  if(newCHAN_FREQi(0) - newCHAN_WIDTHi(0)/2. < 
	     newCHAN_FREQ(newNUM_CHAN-1) - newCHAN_WIDTH(newNUM_CHAN-1)/2.){
	    // spw idi starts before spw id0

	    // some utilities for the averaging info
	    vector<int> tv; // temporary vector
	    tv.push_back(idi); // origin is spw idi
	    vector<int> tv2;
	    tv2.push_back(0);
	    vector<double> tvd;
	    tvd.push_back(1.); // fraction is 1.

	    // find the first overlapping channel and prepend non-overlapping channels
	    double ubound0 = newCHAN_FREQ(0) + newCHAN_WIDTH(0)/2.;
	    double lbound0 = newCHAN_FREQ(0) - newCHAN_WIDTH(0)/2.;
	    double uboundk = 0.;
	    double lboundk = 0.;
	    unsigned int k;
	    for(k=0; k<newNUM_CHANi; k++){
	      uboundk = newCHAN_FREQi(k) + newCHAN_WIDTHi(k)/2.;
	      lboundk = newCHAN_FREQi(k) - newCHAN_WIDTHi(k)/2.;	      
	      if(lbound0 < uboundk){
		break;
	      }
	      mergedChanFreq.push_back(newCHAN_FREQi(k));
	      mergedChanWidth.push_back(newCHAN_WIDTHi(k));
	      mergedEffBW.push_back(newEFFECTIVE_BWi(k));
	      mergedRes.push_back(newRESOLUTIONi(k));
	      mergedAverageN.push_back(1); // so far only one channel
	      mergedAverageWhichSPW.push_back(tv);
	      if(newIsDescendingI){
		tv2[0] = newNUM_CHANi-1-k;
	      }
	      else{
		tv2[0] = k;
	      }
	      mergedAverageWhichChan.push_back(tv2); // channel number is k
	      mergedAverageChanFrac.push_back(tvd);	    
	    }
	    // k's the one
	    if(lbound0 < uboundk && lboundk < lbound0){ // actual overlap, need to merge channel k with channel 0
	      double newWidth = ubound0 - lboundk;
	      double newCenter = lboundk + newWidth/2.;
	      mergedChanFreq.push_back(newCenter);
	      mergedChanWidth.push_back(newWidth);
	      mergedEffBW.push_back(newWidth); 
	      mergedRes.push_back(newWidth); 
	      mergedAverageN.push_back(averageN[0]+1); // one more channel contributes
	      tv2[0] = k; // channel k from spw idi
	      for(int j=0; j<averageN[0]; j++){
		tv.push_back(averageWhichSPW[0][j]); // additional contributors
		tv2.push_back(averageWhichChan[0][j]); // channel 0 from spw id0
		tvd.push_back(averageChanFrac[0][j]);
	      }
	      mergedAverageWhichSPW.push_back(tv);
	      mergedAverageWhichChan.push_back(tv2); 
	      mergedAverageChanFrac.push_back(tvd);
	      id0StartChan = 1;
	    }
	  }
	  // now move along SPW id0 and merge until end of id0 is reached, then just copy
	  for(unsigned int j=id0StartChan; j<newNUM_CHAN; j++){
	    mergedChanFreq.push_back(newCHAN_FREQ(j));
	    mergedChanWidth.push_back(newCHAN_WIDTH(j));
	    mergedEffBW.push_back(newEFFECTIVE_BW(j));
	    mergedRes.push_back(newRESOLUTION(j));
	    for(unsigned int k=0; k<newNUM_CHANi; k++){
	      double overlap_frac = 0.;
	      // does channel j in spw id0 overlap with channel k in spw idi?
	      double uboundj = newCHAN_FREQ(j) + newCHAN_WIDTH(j)/2.;
	      double uboundk = newCHAN_FREQi(k) + newCHAN_WIDTHi(k)/2.;
	      double lboundj = newCHAN_FREQ(j) - newCHAN_WIDTH(j)/2.;
	      double lboundk = newCHAN_FREQi(k) - newCHAN_WIDTHi(k)/2.;
	      // determine fraction 
	      if(lboundj <= lboundk && uboundk <= uboundj){ // chan k is completely covered by chan j
		overlap_frac = 1.;
		//cout << "j " << j << " k " << k << " case 1" << endl;
		//cout << "overlap " << overlap_frac << endl;
	      }
	      else if(lboundk <= lboundj && uboundj <= uboundk){ // chan j is completely covered by chan k 
		overlap_frac = newCHAN_WIDTH(j)/newCHAN_WIDTHi(k);
		//cout << "j " << j << " k " << k << " case 2" << endl;
		//cout << "overlap " << overlap_frac << endl;
	      }
	      else if(lboundj < lboundk && lboundk < uboundj && uboundj < uboundk){ // lower end of k is overlapping with j
		overlap_frac = (uboundj - lboundk)/newCHAN_WIDTHi(k);
		//cout << "j " << j << " k " << k << " case 3" << endl;
		//cout << "overlap " << overlap_frac << endl;
	      }
	      else if(lboundk < lboundj && lboundj < uboundk && lboundj < uboundk){ // upper end of k is overlapping with j 
		overlap_frac = (uboundk - lboundj)/newCHAN_WIDTHi(k);
		//cout << "j " << j << " k " << k << " case 4" << endl;
		//cout << "overlap " << overlap_frac << endl;
	      }
	      if(overlap_frac > 0.){ // update averaging info
		averageN[j] += 1;
		averageWhichSPW[j].push_back(idi);
		averageWhichChan[j].push_back(k);
		averageChanFrac[j].push_back(overlap_frac);
	      }
	    } // end loop over spw idi
	    // append this channel with updated averaging info
	    mergedAverageN.push_back(averageN[j]);
	    mergedAverageWhichSPW.push_back(averageWhichSPW[j]);
	    mergedAverageWhichChan.push_back(averageWhichChan[j]);
	    mergedAverageChanFrac.push_back(averageChanFrac[j]);  
	  } // end loop over spw id0
	  if(newCHAN_FREQ(newNUM_CHAN-1) + newCHAN_WIDTH(newNUM_CHAN-1)/2.
	     < newCHAN_FREQi(newNUM_CHANi-1) + newCHAN_WIDTHi(newNUM_CHANi-1)/2.){// spw idi still continues!
	    // find the last overlapping channel
	    int j = newNUM_CHAN-1;
	    double uboundj = newCHAN_FREQ(j) + newCHAN_WIDTH(j)/2.;
	    double lboundj = newCHAN_FREQ(j) - newCHAN_WIDTH(j)/2.;
	    double uboundk = 0;
	    double lboundk = 0;
	    int k;
	    for(k=newNUM_CHANi-1; k>=0; k--){
	      uboundk = newCHAN_FREQi(k) + newCHAN_WIDTHi(k)/2.;
	      lboundk = newCHAN_FREQi(k) - newCHAN_WIDTHi(k)/2.;	      
	      if(lboundk <= uboundj){
		break;
	      }
	    }
	    // k's the one 
 	    if(lboundk < uboundj && uboundj < uboundk ){ // actual overlap
	      double overlap_frac = (uboundj - lboundk)/newCHAN_WIDTHi(k);
	      if(overlap_frac>0.5){ // merge channel k completely with channel j 
		double newWidth = uboundk - lboundj;
		double newCenter = (lboundj+uboundk)/2.;
		mergedChanFreq[j] =  newCenter;
		mergedChanWidth[j] = newWidth;
		mergedEffBW[j] = newWidth; 
		mergedRes[j] = newWidth; 
		mergedAverageChanFrac[j][mergedAverageN[j]-1] = 1.; 
	      }
	      else{ // create separate, more narrow channel
		double newWidth = uboundk - uboundj;
		double newCenter = (uboundj+uboundk)/2.;
		vector<int> tv;
		tv.push_back(idi); // origin is spw idi
		vector<int> tv2;
		tv2.push_back(0);
		vector<double> tvd;
		tvd.push_back(1.); // fraction is 1.
		mergedChanFreq.push_back(newCenter);
		mergedChanWidth.push_back(newWidth);
		mergedEffBW.push_back(newWidth);
		mergedRes.push_back(newWidth);
		mergedAverageN.push_back(1); // so far only one channel
		mergedAverageWhichSPW.push_back(tv);
		if(newIsDescendingI){
		  tv2[0] = newNUM_CHANi-1-k;
		}
		else{
		  tv2[0] = k;
		}
		mergedAverageWhichChan.push_back(tv2); // channel number is k
		mergedAverageChanFrac.push_back(tvd);
	      }
	      k++; // start appending remaining channels after k
 	    }
	    // append the remaining channels
	    vector<int> tv;
	    tv.push_back(idi); // origin is spw idi
	    vector<int> tv2;
	    tv2.push_back(0);
	    vector<double> tvd;
	    tvd.push_back(1.); // fraction is 1.
	    for(unsigned int m=k; m<newNUM_CHANi; m++){
	      mergedChanFreq.push_back(newCHAN_FREQi(m));
	      mergedChanWidth.push_back(newCHAN_WIDTHi(m));
	      mergedEffBW.push_back(newEFFECTIVE_BWi(m));
	      mergedRes.push_back(newRESOLUTIONi(m));
	      mergedAverageN.push_back(1); // so far only one channel
	      mergedAverageWhichSPW.push_back(tv);
		if(newIsDescendingI){
		  tv2[0] = newNUM_CHANi-1-m;
		}
		else{
		  tv2[0] = m;
		}
	      mergedAverageWhichChan.push_back(tv2); // channel number is m
	      mergedAverageChanFrac.push_back(tvd);
	    }
	  } // end if spw idi still continues
	} // end if there is overlap    


	newNUM_CHAN = mergedChanFreq.size();
	newCHAN_FREQ.assign(Vector<double>(mergedChanFreq));
	newCHAN_WIDTH.assign(Vector<double>(mergedChanWidth));
	newEFFECTIVE_BW.assign(Vector<double>(mergedEffBW));
	newREF_FREQUENCY = newCHAN_FREQ(0); 
	newTOTAL_BANDWIDTH = newCHAN_FREQ(newNUM_CHAN-1) + newCHAN_WIDTH(newNUM_CHAN-1)/2.
	  - newCHAN_FREQ(0) + newCHAN_WIDTH(0)/2.;
	newRESOLUTION.assign(Vector<double>(mergedRes));
	averageN = mergedAverageN;
	averageWhichSPW = mergedAverageWhichSPW;
	averageWhichChan = mergedAverageWhichChan;
	averageChanFrac = mergedAverageChanFrac;

      } // end loop over SPWs

//       // print channel fractions for debugging
//       for(uInt i=0; i<newNUM_CHAN; i++){
//  	   cout << "i freq width " << i << " " << newCHAN_FREQ(i) << " " << newCHAN_WIDTH(i) << endl;
// 	   for(Int j=0; j<averageN[i]; j++){
// 	     cout << " i, j " << i << ", " << j << " averageWhichChan[i][j] " << averageWhichChan[i][j]
// 	          << " averageWhichSPW[i][j] " << averageWhichSPW[i][j] << endl;
// 	     cout << " averageChanFrac[i][j] " << averageChanFrac[i][j] << endl;
// 	   }
//       }	
      
      if(noModify){ // newCHAN_FREQ and newCHAN_WIDTH have been determined now
	return true;
      }

      // now need write access
      MSSpWindowColumns SPWCols(spwtable);
      ScalarColumn<int> numChanCol = SPWCols.numChan();
      ArrayColumn<double> chanFreqCol = SPWCols.chanFreq();
      ArrayColumn<double> chanWidthCol = SPWCols.chanWidth();
      //    ArrayMeasColumn<MFrequency> chanFreqMeasCol = SPWCols.chanFreqMeas();
      ScalarColumn<int> measFreqRefCol = SPWCols.measFreqRef();
      ArrayColumn<double> effectiveBWCol = SPWCols.effectiveBW();
      ScalarColumn<double> refFrequencyCol = SPWCols.refFrequency();
      //    ScalarMeasColumn<MFrequency> refFrequencyMeasCol = SPWCols.refFrequencyMeas(); 
      ArrayColumn<double> resolutionCol = SPWCols.resolution();
      ScalarColumn<double> totalBandwidthCol = SPWCols.totalBandwidth();

      if(verbose){
	os << LogIO::NORMAL << "Combined SPW will have " << newNUM_CHAN 
	   << " channels. May change in later regridding." << LogIO::POST;
      }

      // Create new row in the SPW table (with ID nextSPWId) by copying
      // all information from row theSPWId
      if(!spwtable.canAddRow()){
	os << LogIO::WARN
	   << "Unable to add new row to SPECTRAL_WINDOW table. Cannot proceed with spwCombine ..." 
	   << LogIO::POST;
	return false;
      }

      TableRow SPWRow(spwtable);
      TableRecord spwRecord = SPWRow.get(id0);

      // write new spw to spw table (ID =  newSpwId)
      spwtable.addRow();
      SPWRow.putMatchingFields(newSPWId, spwRecord);

      chanFreqCol.put(newSPWId, newCHAN_FREQ);
      numChanCol.put(newSPWId, newNUM_CHAN);
      chanWidthCol.put(newSPWId,  newCHAN_WIDTH);
      refFrequencyCol.put(newSPWId, newREF_FREQUENCY);
      totalBandwidthCol.put(newSPWId, newTOTAL_BANDWIDTH);
      effectiveBWCol.put(newSPWId, newEFFECTIVE_BW);
      resolutionCol.put(newSPWId, newRESOLUTION);

      // delete unwanted spws and memorize the new ID of the new merged one.
      // (remember the IDs were sorted above)
      for(int i=nSpwsToCombine-1; i>=0; i--){ // remove highest row numbers first
	spwtable.removeRow(spwsToCombine[i]);
      }
      newSPWId -= nSpwsToCombine; 

      // other tables to correct: MAIN, FREQ_OFFSET, SYSCAL, FEED, DATA_DESCRIPTION, SOURCE

      // 1) SOURCE (an optional table)
      unsigned int numSourceRows = 0;
      MSSource* p_sourcetable = NULL;
      MSSourceColumns* p_sourceCol = NULL;
      if(Table::isReadable(ms_p.sourceTableName())){
	p_sourcetable = &(ms_p.source());
	p_sourceCol = new MSSourceColumns(*p_sourcetable);
	numSourceRows = p_sourcetable->nrow();
	ScalarColumn<int> SOURCESPWIdCol = p_sourceCol->spectralWindowId();
	// loop over source table rows
	for(unsigned int i=0; i<numSourceRows; i++){
	  for(unsigned int j=0; j<nSpwsToCombine; j++){
	    // if spw id affected, replace by newSpwId
	    if(SOURCESPWIdCol(i) == spwsToCombine[j]){ // source row i is affected
	      SOURCESPWIdCol.put(i, newSPWId);
	    }
	  } // end for j
	}// end for i
      }
      else if(verbose){ // there is no source table
	os << LogIO::NORMAL << "Note: MS contains no SOURCE table ..." << LogIO::POST;
      }

      // 2) DATA_DESCRIPTION
      MSDataDescription ddtable = ms_p.dataDescription();
      unsigned int numDataDescs = ddtable.nrow();
      MSDataDescColumns DDCols(ddtable);
      ScalarColumn<int> SPWIdCol = DDCols.spectralWindowId();
      ScalarColumn<int> PolIdCol = DDCols.polarizationId();
      vector<unsigned int> affDDIds;
      vector<bool> DDRowsToDelete(numDataDescs, false);
      std::map<int, int> tempDDIndex; // store relation between old and new DD Ids
      std::map<int, int> DDtoSPWIndex; // store relation between old DD Ids and old SPW Ids
      //  (only for affected SPW IDs)
      // loop over DD table rows
      for(unsigned int i=0; i<numDataDescs; i++){
	// if spw id affected, replace by newSpwId
	for(unsigned int j=0; j<nSpwsToCombine; j++){
	  // if spw id affected, replace by newSpwId
	  if(SPWIdCol(i) == spwsToCombine[j]){ // DD row i is affected
	    // correct the SPW Id in the DD table
	    SPWIdCol.put(i, newSPWId);
	    // memorize affected DD IDs in affDDIds
	    affDDIds.push_back(i);
	    // store relation between old DD Id and old SPW ID for later use in the modification of the MAIN table
	    DDtoSPWIndex.insert(std::make_pair(i, spwsToCombine[j])); // note: this relation can be many-to-one  
	  }     
	}
      }
      // Find redundant DD IDs
      // loop over DD table rows
      for(unsigned int i=0; i<numDataDescs; i++){
	bool affected = false;
	for(unsigned int j=0; j<affDDIds.size(); j++){
	  if(i == affDDIds[j] && !DDRowsToDelete[i]){
	    affected = true;
	    break;
	  }
	}
	if(!affected){
	  continue;
	}
	else { // i is an affected row
	  int PolIDi = PolIdCol(i);
	  int SpwIDi = SPWIdCol(i);
	  // loop over following DD table rows
	  for(unsigned int j=i+1; j<numDataDescs; j++){
	    // if row i and row j redundant?
	    if(PolIDi == PolIdCol(j) && SpwIDi == SPWIdCol(j)){
	      // mark for deletion
	      DDRowsToDelete[j] = true;
	      // fill map for DDrenumbering
	      tempDDIndex.insert(std::make_pair(j, i));
	    }
	  }    
	} // end if affected 
      }
      // delete redundant DD rows
      int removed = 0;
      for(unsigned int i=0; i<numDataDescs; i++){
	if(DDRowsToDelete[i]){
	  ddtable.removeRow(i-removed);
	  removed++;
	}
	else{ // this row is not deleted but changes its number by <removed> due to removal of others
	  tempDDIndex.insert(std::make_pair(i, i-removed));
	}
      }

      // 3) FEED  
      MSFeed feedtable = ms_p.feed();
      unsigned int numFeedRows = feedtable.nrow();
      MSFeedColumns feedCols(feedtable);
      ScalarColumn<int> feedSPWIdCol = feedCols.spectralWindowId();
 
      // loop over FEED table rows
      for(unsigned int i=0; i<numFeedRows; i++){
	// if spw id affected, replace by newSpwId
	for(uint j=0; j<nSpwsToCombine; j++){
	  // if spw id affected, replace by newSpwId
	  if(feedSPWIdCol(i) == spwsToCombine[j]){ // feed row i is affected
	    feedSPWIdCol.put(i, newSPWId);
	  }     
	}
      }

      // TODO: (possibly, not clear if necessary) remove redundant FEED rows and propagate

      // 4) SYSCAL

      // note: syscal is optional

      if(!ms_p.sysCal().isNull()){
	MSSysCal sysCaltable = ms_p.sysCal();
	unsigned int numSysCalRows = sysCaltable.nrow();
	MSSysCalColumns sysCalCols(sysCaltable);
	ScalarColumn<int> sysCalSPWIdCol = sysCalCols.spectralWindowId();
      
	// loop over SYSCAL table rows
	for(unsigned int i=0; i<numSysCalRows; i++){
	  // if spw id affected, replace by newSpwId
	  for(unsigned int j=0; j<nSpwsToCombine; j++){
	    // if spw id affected, replace by newSpwId
	    if(sysCalSPWIdCol(i) == spwsToCombine[j]){ // SysCal row i is affected
	      sysCalSPWIdCol.put(i, newSPWId);
	    }     
	  }
	}
      }

      // 5) FREQ_OFFSET

      // note: freq_offset is optional

      if(!ms_p.freqOffset().isNull()){
	MSFreqOffset freqOffsettable = ms_p.freqOffset();
	unsigned int numFreqOffsetRows = freqOffsettable.nrow();
	MSFreqOffsetColumns freqOffsetCols(freqOffsettable);
	ScalarColumn<int> freqOffsetSPWIdCol = freqOffsetCols.spectralWindowId();
      
	// loop over FREQ_OFFSET table rows
	for(unsigned int i=0; i<numFreqOffsetRows; i++){
	  // if spw id affected, replace by newSpwId
	  for(unsigned int j=0; j<nSpwsToCombine; j++){
	    // if spw id affected, replace by newSpwId
	    if(freqOffsetSPWIdCol(i) == spwsToCombine[j]){ // FreqOffset row i is affected
	      freqOffsetSPWIdCol.put(i, newSPWId);
	    }     
	  }
	}
      }

      // 6) MAIN

      ms_p.flush(true); // with fsync

      Table newMain(TableCopy::makeEmptyTable( tempNewName,
					       Record(),
					       (Table) ms_p,
					       Table::New,
					       Table::AipsrcEndian,
					       true, // replaceTSM
					       true // noRows
					       )
		    );
      
      TableCopy::copySubTables(newMain, ms_p, false);
      
      MSMainColumns mainCols((MeasurementSet&)newMain);
      MSMainColumns oldMainCols(ms_p);
      
      unsigned int nMainTabRows = ms_p.nrow();
      
      // columns which depend on the number of frequency channels and may need to be combined:
      // DATA, FLOAT_DATA, CORRECTED_DATA, MODEL_DATA, LAG_DATA, SIGMA_SPECTRUM,
      // WEIGHT_SPECTRUM, FLAG, and FLAG_CATEGORY    
      ArrayColumn<Complex> CORRECTED_DATACol =  mainCols.correctedData();
      ArrayColumn<Complex> oldCORRECTED_DATACol = oldMainCols.correctedData();
      ArrayColumn<Complex>  DATACol =  mainCols.data();
      ArrayColumn<Complex>  oldDATACol = oldMainCols.data();
      ArrayColumn<float> FLOAT_DATACol =  mainCols.floatData();
      ArrayColumn<float> oldFLOAT_DATACol = oldMainCols.floatData();
      ArrayColumn<Complex> LAG_DATACol =  mainCols.lagData();
      ArrayColumn<Complex> oldLAG_DATACol = oldMainCols.lagData();
      ArrayColumn<Complex> MODEL_DATACol =  mainCols.modelData();
      ArrayColumn<Complex> oldMODEL_DATACol = oldMainCols.modelData();
      ArrayColumn<float> SIGMA_SPECTRUMCol =  mainCols.sigmaSpectrum();
      ArrayColumn<float> oldSIGMA_SPECTRUMCol = oldMainCols.sigmaSpectrum();
      ArrayColumn<float> WEIGHT_SPECTRUMCol =  mainCols.weightSpectrum();
      ArrayColumn<float> oldWEIGHT_SPECTRUMCol = oldMainCols.weightSpectrum();
      ArrayColumn<bool> FLAGCol =  mainCols.flag();
      ArrayColumn<bool> oldFLAGCol = oldMainCols.flag();
      ArrayColumn<bool> FLAG_CATEGORYCol =  mainCols.flagCategory();
      ArrayColumn<bool> oldFLAG_CATEGORYCol = oldMainCols.flagCategory();
      
      // columns which may be different for otherwise matching main table rows
      //  and need to be combined
      ScalarColumn<bool> flagRowCol = oldMainCols.flagRow();

      // administrational columns needed from the main table
      ArrayColumn<float> SIGMACol =  oldMainCols.sigma();
      ScalarColumn<int> fieldCol = oldMainCols.fieldId();
      ScalarColumn<int> DDIdCol = oldMainCols.dataDescId();
      ScalarColumn<int> antenna1Col = oldMainCols.antenna1();
      ScalarColumn<int> antenna2Col = oldMainCols.antenna2();
      ScalarColumn<double> timeCol = oldMainCols.time();
      ScalarColumn<double> intervalCol = oldMainCols.interval();
      ScalarColumn<double> exposureCol = oldMainCols.exposure();
      ScalarMeasColumn<MEpoch> mainTimeMeasCol = oldMainCols.timeMeas();

      // arrays for composing the combined columns 
      // model them on the first affected row of the main table
      
      Matrix<Complex> newCorrectedData; 
      Matrix<Complex> newData;
      Matrix<float> newFloatData;
      Matrix<Complex> newLagData;
      Matrix<Complex> newModelData;
      Matrix<float> newSigmaSpectrum;
      Matrix<float> newWeightSpectrum;
      Matrix<bool> newFlag;
      Array<bool> newFlagCategory; // has three dimensions
      bool newFlagRow;

      // create time-sorted index for main table access
      Vector<unsigned int> sortedI(nMainTabRows);
      {
	Vector<double> mainTimesV = oldMainCols.time().getColumn();
	GenSortIndirect<double>::sort(sortedI,mainTimesV);
      }

      // find the first row affected by the spw combination
      int firstAffRow = 0;
      for(unsigned int mRow=0; mRow<nMainTabRows; mRow++){
	unsigned int sortedMRow = sortedI(mRow);
	if(DDtoSPWIndex.find(DDIdCol(sortedMRow)) != DDtoSPWIndex.end()){
	  firstAffRow = sortedMRow;
	  break;
	}
      }
      
      // get the number of correlations from the
      // dimension of the first axis of the sigma column
      unsigned int nCorrelations = SIGMACol(firstAffRow).shape()(0);
      
      IPosition newShape = IPosition(2, nCorrelations, newNUM_CHAN);
      
      bool CORRECTED_DATAColIsOK = !CORRECTED_DATACol.isNull();
      bool DATAColIsOK = !DATACol.isNull();
      bool FLOAT_DATAColIsOK = !FLOAT_DATACol.isNull();
      bool LAG_DATAColIsOK = !LAG_DATACol.isNull();
      bool MODEL_DATAColIsOK = !MODEL_DATACol.isNull();
      bool SIGMA_SPECTRUMColIsOK = !SIGMA_SPECTRUMCol.isNull();
      bool WEIGHT_SPECTRUMColIsOK = !WEIGHT_SPECTRUMCol.isNull(); // rechecked further below
      bool FLAGColIsOK = !FLAGCol.isNull();
      bool FLAG_CATEGORYColIsOK = false; // to be set to the correct value further below
      
      allScratchColsPresent = CORRECTED_DATAColIsOK && MODEL_DATAColIsOK;

      // initialize arrays to store combined column data
      if(CORRECTED_DATAColIsOK){
	newCorrectedData.resize(newShape);
      }
      if(DATAColIsOK){
	newData.resize(newShape);
      }
      if(FLOAT_DATAColIsOK){
	newFloatData.resize(newShape);
      }
      if(LAG_DATAColIsOK){
	newLagData.resize(newShape); 
      }
      if(MODEL_DATAColIsOK){
	newModelData.resize(newShape);
      }
      if(SIGMA_SPECTRUMColIsOK){
	newSigmaSpectrum.resize(newShape);
      }
      if(WEIGHT_SPECTRUMColIsOK){
	if(oldWEIGHT_SPECTRUMCol.isDefined(firstAffRow)){ // required column but may be empty
	  newWeightSpectrum.resize(newShape);
	}
	else{
	  WEIGHT_SPECTRUMColIsOK = false;
	}
      }
      if(FLAGColIsOK){ // required but one never knows (there may be bugs elsewhere)
	newFlag.resize(newShape);
      }
      IPosition flagCatShape;
      unsigned int nCat  = 0;
      if(!FLAG_CATEGORYCol.isNull()){ 
	if(oldFLAG_CATEGORYCol.isDefined(firstAffRow)){ // required column but may be empty
	  FLAG_CATEGORYColIsOK = true;
	  flagCatShape = oldFLAG_CATEGORYCol.shape(firstAffRow);
	  nCat = flagCatShape(2); // the dimension of the third axis ==
	  // number of categories
	  newFlagCategory.resize(IPosition(3, nCorrelations, newNUM_CHAN, nCat));
	} 
      }
      
      /////////////////////////////////////////
 
      // Loop over main table rows
      unsigned int mainTabRowI = 0;
      unsigned int mainTabRow = sortedI(mainTabRowI);
      unsigned int newMainTabRow = 0;
      unsigned int nIncompleteCoverage = 0; // number of rows with incomplete SPW coverage
      // prepare progress meter
      float progress = 0.4;
      float progressStep = 0.4;
      if(nMainTabRows>1000000){
	progress = 0.2;
	progressStep = 0.2;
      }

      while(mainTabRowI<nMainTabRows &&
	    (mainTabRow = sortedI(mainTabRowI)) < nMainTabRows
	    ){
	
	// should row be combined with others, i.e. has SPW changed?
	// no -> just renumber DD ID (because of shrunk DD ID table)
	
	// yes-> find rows from the spws tobe combined with same timestamp, antennas and field
	//       merge these rows
	//       write merged row over first one, correcting DD ID at the same time
	//       set TIME to 0 in other merged rows
	//       reduce nMainTabRows accordingly
	
	// continue
	//
	// when finished, delete all rows with TIME = 0
	
	double theTime = timeCol(mainTabRow);
	
	// row was already combined with a previous row?
	if(theTime == 0){
	  //	  cout << "skipping row with zero time " << mainTabRow << endl;
	  mainTabRowI++;
	  continue;
	}
	
	int theDataDescId = DDIdCol(mainTabRow);
	
	// row affected by the spw combination? (uses the old DD numbering)
	if(DDtoSPWIndex.find(theDataDescId) != DDtoSPWIndex.end()){
	  // find matching affected rows with same time stamp, antennas and field
	  int theAntenna1 = antenna1Col(mainTabRow);
	  int theAntenna2 = antenna2Col(mainTabRow);
	  int theField = fieldCol(mainTabRow);
	  double theInterval = intervalCol(mainTabRow);
	  double toleratedTimeDiff = theInterval/10.;
	  double theExposure = exposureCol(mainTabRow);
	  vector<int> matchingRows;
	  matchingRows.push_back(mainTabRow);
	  vector<int> matchingRowSPWIds;
	  matchingRowSPWIds.push_back(DDtoSPWIndex.at(theDataDescId));
          std::map<int, int> SPWtoRowIndex;
	  SPWtoRowIndex.insert(std::make_pair(matchingRowSPWIds[0], mainTabRow));

	  //	  cout << "theRow = " << mainTabRow << ", time = " << theTime << " DDID " << theDataDescId << endl;
	  
	  unsigned int nextRowI = mainTabRowI+1;
	  unsigned int nextRow;
	  //	  cout << "nextRow = " << nextRow << ", time diff  = " << timeCol(nextRow) - theTime << " DDID " << DDIdCol(nextRow) << endl;
	  while(nextRowI<nMainTabRows && 
		(nextRow = sortedI(nextRowI))<nMainTabRows && // assignment!
		(timeCol(nextRow) - theTime)< toleratedTimeDiff &&
		matchingRows.size() < nSpwsToCombine // there should be one matching row per SPW
		){

	    if(DDtoSPWIndex.find(DDIdCol(nextRow)) == DDtoSPWIndex.end() ||
	       antenna1Col(nextRow) != theAntenna1 ||
	       antenna2Col(nextRow) != theAntenna2 ||
	       fieldCol(nextRow) != theField ){ // not a matching row
	      nextRowI++;
	      continue;
	    }
	    // check that the intervals are the same
	    if(fabs(intervalCol(nextRow)-theInterval) > 1E-5){
	      os << LogIO::SEVERE << "Error: for time " <<  MVTime(theTime/C::day).string(MVTime::DMY,7) << ", baseline (" << theAntenna1 << ", "
		 << theAntenna2 << "), field "<< theField << ", DataDescID " << DDIdCol(mainTabRow)
		 << " found matching row with DataDescID " << DDIdCol(nextRow) << endl
		 << " but the two rows have different intervals: " << theInterval
		 << " vs. " << intervalCol(nextRow)
		 << LogIO::POST;
	      return false;
	    }
	    // check that the exposures are the same
	    if(fabs(exposureCol(nextRow)-theExposure) > 1E-5){
	      os << LogIO::SEVERE << "Error: for time " <<  MVTime(theTime/C::day).string(MVTime::DMY,7) << ", baseline (" << theAntenna1 << ", "
		 << theAntenna2 << "), field "<< theField << ", DataDescID " << DDIdCol(mainTabRow)
		 << " found matching row with DataDescID " << DDIdCol(nextRow) << endl
		 << " but the two rows have different exposures: " << theExposure
		 << " vs. " << exposureCol(nextRow)
		 << LogIO::POST;
	      return false;
	    }
	    // found a matching row
	    int theSPWId = DDtoSPWIndex.at(DDIdCol(nextRow));
	    if(SPWtoRowIndex.find(theSPWId) != SPWtoRowIndex.end()){ // there should be a one-to-one relation: SPW <-> matching row
	      os << LogIO::SEVERE << "Error: for time " << MVTime(theTime/C::day).string(MVTime::DMY,7) << ", baseline (" << theAntenna1 << ","
		 << theAntenna2 << "), field "<< theField << " found more than one row for SPW "
		 << theSPWId << LogIO::POST;
	      return false;
	    }
	    else{ // this SPW not yet covered, memorize SPWId, row number, and relation
	      matchingRowSPWIds.push_back(theSPWId);
	      matchingRows.push_back(nextRow);
	      SPWtoRowIndex.insert(std::make_pair(theSPWId, nextRow));
	      // cout << "matching nextRow = " << nextRow << ", time = " << timeCol(nextRow) << " DDID " << DDIdCol(nextRow) << endl;
	    }
	    nextRowI++;
	  } // end while nextRowI ...
	  
	  // now we have a set of matching rows
	  unsigned int nMatchingRows = matchingRows.size();
	  
	  if(nMatchingRows < nSpwsToCombine){
	    if(nIncompleteCoverage==0){
	      os << LogIO::WARN << "Incomplete coverage of combined SPW starting at timestamp " 
		 <<  MVTime(timeCol(mainTabRow)/C::day).string(MVTime::DMY,7)
		 << ", baseline ( " << theAntenna1 << ", " << theAntenna2 << " )" << endl
		 << "In this and further affected rows, the data arrays will be padded with zeros and corresponding channels flagged." <<  LogIO::POST;
	    }
	    nIncompleteCoverage++;
	  }

	  // reset arrays and prepare input data matrices
	  
	  if(CORRECTED_DATAColIsOK){
	    newCorrectedData.set(0);
	  }
	  if(DATAColIsOK){
	    newData.set(0);
	  }
	  if(FLOAT_DATAColIsOK){
	    newFloatData.set(0);
	  }
	  if(LAG_DATAColIsOK){
	    newLagData.set(0);
	  }
	  if(MODEL_DATAColIsOK){
	    newModelData.set(0);
	  }
	  if(SIGMA_SPECTRUMColIsOK){
	    newSigmaSpectrum.set(0);
	  }
	  if(WEIGHT_SPECTRUMColIsOK){
	    newWeightSpectrum.set(0);
	  }
	  if(FLAGColIsOK){
	    newFlag.set(0);
	  }
	  if(FLAG_CATEGORYColIsOK){
	    newFlagCategory.set(0);
	  }

	  vector<Matrix<Complex> > newCorrectedDataI(nSpwsToCombine); 
	  vector<Matrix<Complex> > newDataI(nSpwsToCombine);
	  vector<Matrix<float> > newFloatDataI(nSpwsToCombine);
	  vector<Matrix<Complex> > newLagDataI(nSpwsToCombine);
	  vector<Matrix<Complex> > newModelDataI(nSpwsToCombine);
	  vector<Matrix<float> > newSigmaSpectrumI(nSpwsToCombine);
	  vector<Matrix<float> > newWeightSpectrumI(nSpwsToCombine);
	  vector<Matrix<bool> > newFlagI(nSpwsToCombine);
	  vector<Array<bool> > newFlagCategoryI(nSpwsToCombine); // has three dimensions
	  vector<bool> newFlagRowI(nSpwsToCombine);

	  for(unsigned int i=0; i<nSpwsToCombine; i++){
	    int theRowSPWId = spwsToCombine[i];
	    if(SPWtoRowIndex.find(theRowSPWId) != SPWtoRowIndex.end()){ // there actually is a matching row for this SPW
	      int theRow = SPWtoRowIndex.at(theRowSPWId);
	      if(CORRECTED_DATAColIsOK){
		newCorrectedDataI[theRowSPWId].reference(oldCORRECTED_DATACol(theRow));
	      }
	      if(DATAColIsOK){
		newDataI[theRowSPWId].reference(oldDATACol(theRow));
	      }
	      if(FLOAT_DATAColIsOK){
		newFloatDataI[theRowSPWId].reference(oldFLOAT_DATACol(theRow));
	      }
	      if(LAG_DATAColIsOK){
		newLagDataI[theRowSPWId].reference(oldLAG_DATACol(theRow));
	      }
	      if(MODEL_DATAColIsOK){
		newModelDataI[theRowSPWId].reference(oldMODEL_DATACol(theRow));
	      }
	      if(SIGMA_SPECTRUMColIsOK){
		newSigmaSpectrumI[theRowSPWId].reference(oldSIGMA_SPECTRUMCol(theRow));
	      }
	      if(WEIGHT_SPECTRUMColIsOK){
		newWeightSpectrumI[theRowSPWId].reference(oldWEIGHT_SPECTRUMCol(theRow));
	      }
	      if(FLAGColIsOK){
		newFlagI[theRowSPWId].reference(oldFLAGCol(theRow));
	      }
	      if(FLAG_CATEGORYColIsOK){
		newFlagCategoryI[theRowSPWId].reference(oldFLAG_CATEGORYCol(theRow));
	      }
	      newFlagRowI[theRowSPWId] = flagRowCol(theRow);
	    } // end if
	  } // end for i
	  
	  // merge data columns from all rows found using the averaging info from above
	  // averageN[], averageWhichSPW[], averageWhichChan[], averageChanFrac[]
	  
	  // loop over new channels
	  for(unsigned int i=0; i<newNUM_CHAN; i++){
	    // initialise special treatment for Bool columns
	    if(FLAGColIsOK){
	      for(unsigned int k=0; k<nCorrelations; k++){
		newFlag(k,i) =  true; // overwritten with False below if there is a SPW where this channel is not flagged for this correlator
	      }
	    }
	    if(FLAG_CATEGORYColIsOK){
	      for(unsigned int k=0; k<nCorrelations; k++){
		for(unsigned int m=0; m<nCat; m++){
		  newFlagCategory(IPosition(3,k,i,m)) = false;
		}
	      }
	    }

	    bool haveCoverage = false;
	    Vector<double> numNominal(nCorrelations, 0.);
	    Vector<double> modNorm(nCorrelations, 0.); // normalization for the averaging of the contributions from the SPWs
	    for(int j=0; j<averageN[i]; j++){
	      if(SPWtoRowIndex.find(averageWhichSPW[i][j]) != SPWtoRowIndex.end()){
		for(unsigned int k=0; k<nCorrelations; k++){
		  if(!newFlagI[ averageWhichSPW[i][j] ]( k, averageWhichChan[i][j] )){
		    haveCoverage = true;
		    if(averageChanFrac[i][j]==1.){ // count number of channels right on this frequency
		      numNominal(k) += 1.;
		    }
		    modNorm(k) += averageChanFrac[i][j];
		    if(FLAGColIsOK){
		      newFlag(k,i) = false; // there is valid data for this channel => don't flag in output
		    }
		  }
		}
		for(unsigned int k=0; k<nCorrelations; k++){
		  if(numNominal(k)>0. && numNominal(k)<averageN[i]-1){ // there are channels right on this frequency
		    // and there are at least two more not on this frequency.
		    // In order to make cvel's output agree with the interpolation done in clean,
		    //  need to reduce the weight of the channels right on the frequency. 
		    if(averageChanFrac[i][j]==1.){ // this is one of them
		      averageChanFrac[i][j] = 0.1;
		      modNorm(k) -= 0.9; // correct norm
		    }
		  }
		}
	      }
	    }

	    if(haveCoverage){ // there is unflagged data for this channel
	      // loop over SPWs
	      for(int j=0; j<averageN[i]; j++){
		// new channel value i 
		//   = SUM{j=0 to averageN[i]}( channelValue(SPW = averageWhichSPW[i][j], CHANNEL = averageWhichChan[i][j]) * averageChanFrac[i][j])
		if(SPWtoRowIndex.find(averageWhichSPW[i][j]) != SPWtoRowIndex.end()){

		  double weight = 0.;

		  // loop over first dimension (number of correlations)
		  for(unsigned int k=0; k<nCorrelations; k++){
		    if(!newFlagI[ averageWhichSPW[i][j] ]( k, averageWhichChan[i][j] )){ // this channel is not flagged for the given SPW and correlator

                      // renormalize for the case of missing SPW coverage
		      weight = averageChanFrac[i][j] / modNorm(k);

		      if(CORRECTED_DATAColIsOK){
			newCorrectedData(k,i) += newCorrectedDataI[ averageWhichSPW[i][j] ]( k, averageWhichChan[i][j] ) * weight;
// 			cout << "row " << SPWtoRowIndex.at(averageWhichSPW[i][j]) << "averageWhichSPW[i][j] " 
// 			     << averageWhichSPW[i][j] << "  averageWhichChan[i][j] " << averageWhichChan[i][j]
// 			     << " i, j, k " << i << ", " << j << ", " << k << " averageChanFrac[i][j] " << averageChanFrac[i][j] 
// 			     << " modNorm(k) " << modNorm(k) << " newCorrectedDataI[ averageWhichSPW[i][j] ]( k, averageWhichChan[i][j] ) "
// 			     << newCorrectedDataI[ averageWhichSPW[i][j] ]( k, averageWhichChan[i][j] ) 
// 			     << " newCorrectedData(k,i) " << newCorrectedData(k,i) 
// 			     << " weight " << weight << endl; 
		      }
		      if(DATAColIsOK){
			newData(k,i) += newDataI[ averageWhichSPW[i][j] ]( k, averageWhichChan[i][j] ) * weight;
		      }
		      if(FLOAT_DATAColIsOK){
			newFloatData(k,i) += newFloatDataI[ averageWhichSPW[i][j] ]( k, averageWhichChan[i][j] ) * weight;
		      }
		      if(LAG_DATAColIsOK){
			newLagData(k,i) += newLagDataI[ averageWhichSPW[i][j] ]( k, averageWhichChan[i][j] ) * weight;
		      }
		      if(MODEL_DATAColIsOK){
			newModelData(k,i) += newModelDataI[ averageWhichSPW[i][j] ]( k, averageWhichChan[i][j] ) * weight;
		      }
		      if(SIGMA_SPECTRUMColIsOK){
			newSigmaSpectrum(k,i) += newSigmaSpectrumI[ averageWhichSPW[i][j] ]( k, averageWhichChan[i][j] ) * weight;
		      }
		      if(WEIGHT_SPECTRUMColIsOK){
			newWeightSpectrum(k,i) += newWeightSpectrumI[ averageWhichSPW[i][j] ]( k, averageWhichChan[i][j] ) * weight;
		      }

		    } // end if flagged
		  } // end for k = 0
		
		  // special treatment for flag cat
		  if(FLAG_CATEGORYColIsOK){
		    for(unsigned int k=0; k<nCorrelations; k++){ // logical OR of all input spws
		      for(unsigned int m=0; m<nCat; m++){
			newFlagCategory(IPosition(3,k,i,m)) = 
			  newFlagCategory(IPosition(3,k,i,m)) || newFlagCategoryI[ averageWhichSPW[i][j] ](IPosition(3,k,averageWhichChan[i][j],m));
		      }
		    }
		  }

		} // end if there is a row for this SPW	      
	      } // end for j=0, loop over SPWs
	    } // if there is coverage for this channel 
	  } // end for i=0, loop over new channels

	  // calculate FLAG_ROW as logical OR of all input rows
	  newFlagRow = newFlagRowI[0];
	  for(unsigned int i=1; i<nMatchingRows; i++){
	    newFlagRow = newFlagRow || newFlagRowI[i];
	  }

	  // write data into the new main table
	  newMain.addRow(1,false);

	  //	  cout << "writing new row " << newMainTabRow << endl;
	  
	  if(CORRECTED_DATAColIsOK){
	    CORRECTED_DATACol.put(newMainTabRow, newCorrectedData);
	  }
	  if(DATAColIsOK){
// 	    cout << "old " << oldDATACol(mainTabRow).shape() << endl;
// 	    cout << "new " << newData.shape() << endl;
	    DATACol.put(newMainTabRow, newData);
	  }
	  if(FLOAT_DATAColIsOK){
	    FLOAT_DATACol.put(newMainTabRow, newFloatData);
	  }
	  if(LAG_DATAColIsOK){
	    LAG_DATACol.put(newMainTabRow, newLagData);
	  }
	  if(MODEL_DATAColIsOK){
	    MODEL_DATACol.put(newMainTabRow, newModelData);
	  }
	  if(SIGMA_SPECTRUMColIsOK){
	    SIGMA_SPECTRUMCol.put(newMainTabRow, newSigmaSpectrum);
	  }
	  if(WEIGHT_SPECTRUMColIsOK){
	    WEIGHT_SPECTRUMCol.put(newMainTabRow, newWeightSpectrum);
	  }
	  if(FLAGColIsOK){
	    FLAGCol.put(newMainTabRow, newFlag);
	  }
	  if(FLAG_CATEGORYColIsOK){
	    FLAG_CATEGORYCol.put(newMainTabRow, newFlagCategory);
	  }

	  mainCols.flagRow().put(newMainTabRow, newFlagRow);
	  
	  if(tempDDIndex.find(theDataDescId) != tempDDIndex.end()){
	    // do DD ID renumbering (due to shrunk DD table and spw combination )
	    mainCols.dataDescId().put(newMainTabRow, tempDDIndex.at(theDataDescId)); 
	  }
	  else{
	    mainCols.dataDescId().put(newMainTabRow,  DDIdCol(mainTabRow)); 
	  }	  
	  // copy the rest of the row contents from mainTabRow
	  mainCols.sigma().put(newMainTabRow, SIGMACol(mainTabRow));
	  mainCols.fieldId().put(newMainTabRow, fieldCol(mainTabRow));
	  mainCols.antenna1().put(newMainTabRow, antenna1Col(mainTabRow));
	  mainCols.antenna2().put(newMainTabRow, antenna2Col(mainTabRow));
	  mainCols.time().put(newMainTabRow, timeCol(mainTabRow));
	  mainCols.exposure().put(newMainTabRow, exposureCol(mainTabRow));
	  mainCols.interval().put(newMainTabRow, intervalCol(mainTabRow));

	  mainCols.uvw().put(newMainTabRow, oldMainCols.uvw()(mainTabRow));
	  mainCols.weight().put(newMainTabRow, oldMainCols.weight()(mainTabRow));
	  mainCols.arrayId().put(newMainTabRow, oldMainCols.arrayId()(mainTabRow));
	  mainCols.feed1().put(newMainTabRow, oldMainCols.feed1()(mainTabRow));
	  mainCols.feed2().put(newMainTabRow, oldMainCols.feed2()(mainTabRow));
	  mainCols.observationId().put(newMainTabRow, oldMainCols.observationId()(mainTabRow));
	  mainCols.processorId().put(newMainTabRow, oldMainCols.processorId()(mainTabRow));
	  mainCols.scanNumber().put(newMainTabRow, oldMainCols.scanNumber()(mainTabRow));
	  mainCols.stateId().put(newMainTabRow, oldMainCols.stateId()(mainTabRow));
	  mainCols.timeCentroid().put(newMainTabRow, oldMainCols.timeCentroid()(mainTabRow));

	  //	  cout << "Wrote new row " << newMainTabRow << endl;
	  newMainTabRow++;	  
	  // mark other found rows to be ignored, i.e. set their time to zero
	  for(unsigned int i=1; i<nMatchingRows; i++){ // don't mark the first
	    //	    cout << "setting time to zero in row " << matchingRows[i] << endl;
	    timeCol.put(matchingRows[i], 0);
	  }
	  
	} // end if row is affected
	
	mainTabRowI++;
	if(mainTabRowI>nMainTabRows*progress){
	  cout << "combineSpws progress: " << progress*100 << "% processed ... " << endl;
	  progress += progressStep;
	}
      
      } // end loop over main table rows
      cout << "combineSpws progress: 100% processed." << endl;
      ////////////////////////////////////////////

      if(verbose){
	os << LogIO::NORMAL << "Processed " << mainTabRowI << " original rows, wrote "
	   << newMainTabRow << " new ones." << LogIO::POST;

	if(nIncompleteCoverage>0){
	  os << LogIO::WARN << "Incomplete coverage of combined SPW in " << nIncompleteCoverage
	     << " of " <<  newMainTabRow << " output rows." <<  LogIO::POST;
	}
      }

      newMain.flush(true);

    } // end scope for MS related objects
 
    std::string oldName(ms_p.tableName());

    // detach old MS
    ms_p.flush(true);
    ms_p = MeasurementSet();
    mssel_p = MeasurementSet();

    // rename the result MS overwriting the old MS
    {
      Table tab(tempNewName, Table::Update);
      tab.rename(oldName, Table::New);
    }

    // attach new MS
    ms_p = MeasurementSet(oldName, Table::Update);
    mssel_p = ms_p;

    //
    // If all scratch columns are in the new MS, set the CHANNEL_SELECTION
    // keyword for the MODEL_DATA column.  This is apparently used
    // in at least imager to decide if MODEL_DATA and CORRECTED_DATA
    // columns should be initialized or not.
    //
    if(allScratchColsPresent){
      MSSpWindowColumns msSpW(ms_p.spectralWindow());
      int nSpw=ms_p.spectralWindow().nrow();
      if(nSpw==0) nSpw=1;
      Matrix<int> selection(2,nSpw);
      selection.row(0)=0; //start
      selection.row(1)=msSpW.numChan().getColumn();
      ArrayColumn<Complex> mcd(ms_p, MS::columnName(MS::MODEL_DATA));
      mcd.rwKeywordSet().define("CHANNEL_SELECTION",selection);
    }

    if(verbose){
      os << LogIO::NORMAL << "Spectral window combination complete." << LogIO::POST;
    }

    return true;

  }

  const Vector<MS::PredefinedColumns>& SubMS::parseColumnNames(std::string col)
  {
    // Memoize both for efficiency and so that the info message at the bottom
    // isn't unnecessarily repeated.
    static std::string my_colNameStr = "";
    static Vector<MS::PredefinedColumns> my_colNameVect;

    casacore::ToUpperCaseInPlace(col);
    if(col == my_colNameStr && col != ""){
      return my_colNameVect;
    }    
    else if(col == "None"){
      my_colNameStr = "";
      my_colNameVect.resize(0);
      return my_colNameVect;
    }
 
    LogIO os(LogOrigin("SubMS", "parseColumnNames()"));
    
    unsigned int nNames;
    
    if((col.find("ALL") != std::string::npos)){
      nNames = 3;
      my_colNameVect.resize(nNames);
      my_colNameVect[0] = MS::DATA;
      my_colNameVect[1] = MS::MODEL_DATA;
      my_colNameVect[2] = MS::CORRECTED_DATA;
    }
    else{
      nNames = dataColStrToEnums(col, my_colNameVect);
    }

    // Whether or not the MS has the columns is checked by verifyColumns().
    // Unfortunately it cannot be done here because this is a static method.

    if(col != "NONE"){  // "NONE" is used by ~SubMS().
      os << LogIO::NORMAL
         << "Using ";     // Don't say "Splitting"; this is used elsewhere.
      for(unsigned int i = 0; i < nNames; ++i)
        os << MS::columnName(my_colNameVect[i]) << " ";
      os << " column" << (my_colNameVect.nelements() > 1 ? "s." : ".")
         << LogIO::POST;
    }
    
    my_colNameStr = col;
    return my_colNameVect;
  }

// This version uses the MeasurementSet to check what columns are present,
// i.e. it makes col=="all" smarter, and it is not necessary to call
// verifyColumns() after calling this.  Unlike the other version, it knows
// about FLOAT_DATA and LAG_DATA.  It throws an exception if a
// _specifically_ requested column is absent.
const Vector<MS::PredefinedColumns>& SubMS::parseColumnNames(std::string col,
                                                  const MeasurementSet& msref)
{
  // Memoize both for efficiency and so that the info message at the bottom
  // isn't unnecessarily repeated.
  static std::string my_colNameStr = "";
  static Vector<MS::PredefinedColumns> my_colNameVect;

  Vector<MS::PredefinedColumns> wanted;       // Data columns to pick up if present.
  
  casacore::ToUpperCaseInPlace(col);
  if(col == my_colNameStr && col != ""){
    return my_colNameVect;
  }    
  else if(col == "None"){
    my_colNameStr = "";
    my_colNameVect.resize(0);
    return my_colNameVect;
  }
 
  LogIO os(LogOrigin("SubMS", "parseColumnNames()"));
    
  // Are we choosy?
  const bool doAny = (col.find("ALL") != std::string::npos) || (col.find("ANY") != std::string::npos);
  
  unsigned int nPoss;
  if(doAny){
    nPoss = 5;
    wanted.resize(nPoss);
    wanted[0] = MS::DATA;
    wanted[1] = MS::MODEL_DATA;
    wanted[2] = MS::CORRECTED_DATA;
    wanted[3] = MS::FLOAT_DATA;
    wanted[4] = MS::LAG_DATA;
  }
  else{ // split name string into individual names
    nPoss = dataColStrToEnums(col, wanted);
  } 

  unsigned int nFound = 0;
  my_colNameVect.resize(0);
  for(unsigned int i = 0; i < nPoss; ++i){
    if(msref.tableDesc().isColumn(MS::columnName(wanted[i]))){
      ++nFound;
      my_colNameVect.resize(nFound, true);
      my_colNameVect[nFound - 1] = wanted[i];
    }
    else if(!doAny){
      ostringstream ostr;
      ostr << "Desired column (" << MS::columnName(wanted[i])
           << ") not found in the input MS (" << msref.tableName() << ").";
      throw(AipsError(ostr.str()));
    }
  }
  if(nFound == 0)
    throw(AipsError("Did not find and select any data columns."));
  
  os << LogIO::NORMAL
     << "Using ";     // Don't say "Splitting"; this is used elsewhere.
  for(unsigned int i = 0; i < nFound; ++i)
    os << MS::columnName(my_colNameVect[i]) << " ";
  os << "column" << (nFound > 1 ? "s." : ".") << LogIO::POST;
    
  my_colNameStr = col;
  return my_colNameVect;
}

unsigned int SubMS::dataColStrToEnums(const std::string& col, Vector<MS::PredefinedColumns>& colvec)
{
  LogIO os(LogOrigin("SubMS", "dataColStrToEnums()"));
  std::string tmpNames(col);
  Vector<std::string> tokens;
  casacore::ToUpperCaseInPlace(tmpNames);
    
  // split name string into individual names
  char * pch;
  int i = 0;
  pch = strtok((char*)tmpNames.c_str(), " ,");
  while (pch != NULL){
    tokens.resize(i + 1, true);
    tokens[i] = std::string(pch);
    ++i;
    pch = strtok(NULL, " ,");
  }

  unsigned int nNames = tokens.nelements();

  unsigned int nFound = 0;
  for(unsigned int i = 0; i < nNames; ++i){
    colvec.resize(nFound + 1, true);
    colvec[nFound] = MS::UNDEFINED_COLUMN;
	    
    if (tokens[i] == "OBSERVED" || 
        tokens[i] == "DATA" || 
        tokens[i] == MS::columnName(MS::DATA)){
      colvec[nFound++] = MS::DATA;
    }
    else if(tokens[i] == "FLOAT" || 
            tokens[i] == "FLOAT_DATA" || 
            tokens[i] == MS::columnName(MS::FLOAT_DATA)){
      colvec[nFound++] = MS::FLOAT_DATA;
    } 
    else if(tokens[i] == "LAG" || 
            tokens[i] == "LAG_DATA" || 
            tokens[i] == MS::columnName(MS::LAG_DATA)){
      colvec[nFound++] = MS::LAG_DATA;
    } 
    else if(tokens[i] == "MODEL" || 
            tokens[i] == "MODEL_DATA" || 
            tokens[i] == MS::columnName(MS::MODEL_DATA)){
      colvec[nFound++] = MS::MODEL_DATA;
    } 
    else if(tokens[i] == "CORRECTED" || 
            tokens[i] == "CORRECTED_DATA" || 
            tokens[i] == MS::columnName(MS::CORRECTED_DATA)){
      colvec[nFound++] = MS::CORRECTED_DATA;
    }
    else if(tmpNames != "NONE"){  // "NONE" is used by ~SubMS().
      os << LogIO::SEVERE;
      if(nFound == 0){
        colvec[0] = MS::DATA;
        os << "Unrecognized data column " << tokens[i] << "...trying DATA.";
      }
      else
        os << "Skipping unrecognized data column " << tokens[i];
      os << LogIO::POST;
    }
  }
  return nFound;
}


bool SubMS::fillAccessoryMainCols(){
  LogIO os(LogOrigin("SubMS", "fillAccessoryMainCols()"));
  unsigned int nrows = mssel_p.nrow();

  msOut_p.addRow(nrows, true);
  
  //#ifdef COPYTIMER
  Timer timer;
  timer.mark();
  //#endif
  if(!antennaSel_p){
    msc_p->antenna1().putColumn(mscIn_p->antenna1().getColumn());
    msc_p->antenna2().putColumn(mscIn_p->antenna2().getColumn());
    os << LogIO::DEBUG1
       << "Straight copying ANTENNA* took " << timer.real() << "s."
       << LogIO::POST;
  }
  else{
    Vector<int> ant1(mscIn_p->antenna1().getColumn());
    Vector<int> ant2(mscIn_p->antenna2().getColumn());
    
    for(unsigned int k = 0; k < nrows; ++k){
      ant1[k] = antNewIndex_p[ant1[k]];
      ant2[k] = antNewIndex_p[ant2[k]];
    }
    msc_p->antenna1().putColumn(ant1);
    msc_p->antenna2().putColumn(ant2);
    os << LogIO::DEBUG1
       << "Selectively copying ANTENNA* took " << timer.real() << "s."
       << LogIO::POST;
  }
  
  timer.mark();
  msc_p->feed1().putColumn(mscIn_p->feed1().getColumn());
  msc_p->feed2().putColumn(mscIn_p->feed2().getColumn());
  os << LogIO::DEBUG1
     << "Copying FEED* took " << timer.real() << "s."
     << LogIO::POST;
  
  timer.mark();
  msc_p->exposure().putColumn(mscIn_p->exposure().getColumn());
  os << LogIO::DEBUG1
     << "Copying EXPOSURE took " << timer.real() << "s."
     << LogIO::POST;

  timer.mark();
  msc_p->flagRow().putColumn(mscIn_p->flagRow().getColumn());
  os << LogIO::DEBUG1
     << "Copying flagRow took " << timer.real() << "s."
     << LogIO::POST;

  timer.mark();
  msc_p->interval().putColumn(mscIn_p->interval().getColumn());
  os << LogIO::DEBUG1
     << "Copying INTERVAL took " << timer.real() << "s."
     << LogIO::POST;

  timer.mark();
  msc_p->scanNumber().putColumn(mscIn_p->scanNumber().getColumn());
  os << LogIO::DEBUG1
     << "Copying scanNumber took " << timer.real() << "s."
     << LogIO::POST;

  timer.mark();
  msc_p->time().putColumn(mscIn_p->time().getColumn());
  os << LogIO::DEBUG1
     << "Copying TIME took " << timer.real() << "s."
     << LogIO::POST;

  timer.mark();
  msc_p->timeCentroid().putColumn(mscIn_p->timeCentroid().getColumn());
  os << LogIO::DEBUG1
     << "Copying timeCentroid took " << timer.real() << "s."
     << LogIO::POST;
  
  // ScalarMeasColumn doesn't have a putColumn() for some reason.
  //msc_p->uvwMeas().putColumn(mscIn_p->uvwMeas());
  timer.mark();
  //msc_p->uvw().putColumn(mscIn_p->uvw());      // 98s for 4.7e6 rows

  // 3.06s for 4.7e6 rows
  //RefRows refrows(0,  nrows - 1);
  //msc_p->uvw().putColumnCells(refrows, mscIn_p->uvw().getColumn());

  msc_p->uvw().putColumn(mscIn_p->uvw().getColumn());   // 2.74s for 4.7e6 rows
  os << LogIO::DEBUG1
     << "Copying uvw took " << timer.real() << "s."
     << LogIO::POST;
  
  timer.mark();
  relabelIDs();
  os << LogIO::DEBUG1
     << "relabelIDs took " << timer.real() << "s."
     << LogIO::POST;

  return true;
}

  bool SubMS::fillMainTable(const Vector<MS::PredefinedColumns>& colNames)
  {  
    LogIO os(LogOrigin("SubMS", "fillMainTable()"));
    bool success = true;
    Timer timer;

    fillAccessoryMainCols();

    //Deal with data
    if(keepShape_p){
      ArrayColumn<Complex> data;
      Vector<MS::PredefinedColumns> complexCols;
      const bool doFloat = sepFloat(colNames, complexCols);
      const unsigned int nDataCols = complexCols.nelements();
      const bool writeToDataCol = mustConvertToData(nDataCols, complexCols);

      // timer.mark();
      // msc_p->weight().putColumn(mscIn_p->weight());
      // os << LogIO::DEBUG1
      //    << "Copying weight took " << timer.real() << "s."
      //    << LogIO::POST;
      // timer.mark();
      // msc_p->sigma().putColumn(mscIn_p->sigma());
      // os << LogIO::DEBUG1
      //    << "Copying SIGMA took " << timer.real() << "s."
      //    << LogIO::POST;

      // timer.mark();      
      // msc_p->flag().putColumn(mscIn_p->flag());
      // os << LogIO::DEBUG1
      //    << "Copying FLAG took " << timer.real() << "s."
      //    << LogIO::POST;

      os << LogIO::DEBUG1;
      bool didFC = false;
      timer.mark();      
      if(!mscIn_p->flagCategory().isNull() &&
         mscIn_p->flagCategory().isDefined(0)){
        IPosition fcshape(mscIn_p->flagCategory().shape(0));
        IPosition fshape(mscIn_p->flag().shape(0));

        // I don't know or care how many flag categories there are.
        if(fcshape(0) == fshape(0) && fcshape(1) == fshape(1)){
          msc_p->flagCategory().putColumn(mscIn_p->flagCategory());
          os << "Copying FLAG_CATEGORY took " << timer.real() << "s.";
          didFC = true;
        }
      }
      if(!didFC)
        os << "Deciding not to copy FLAG_CATEGORY took " << timer.real() << "s.";
      os << LogIO::POST;
          
      timer.mark();
      copyDataFlagsWtSp(complexCols, writeToDataCol);
      if(doFloat)
        msc_p->floatData().putColumn(mscIn_p->floatData());
    }
    else{
      timer.mark();
      doChannelMods(colNames);
    }
    os << LogIO::DEBUG1
       << "Total data read/write time = " << timer.real()
       << LogIO::POST;
    
    return success;
  }
  
  bool SubMS::getDataColumn(ArrayColumn<Complex>& data,
                            const MS::PredefinedColumns colName)
  {
    if(colName == MS::DATA)
      data.reference(mscIn_p->data());
    else if(colName == MS::MODEL_DATA)
      data.reference(mscIn_p->modelData());
    else if(colName == MS::LAG_DATA)
      data.reference(mscIn_p->lagData());
    else                                // The honored-by-time-if-nothing-else
      data.reference(mscIn_p->correctedData()); // default.
    return true;
  }

  bool SubMS::getDataColumn(ArrayColumn<float>& data,
                            const MS::PredefinedColumns colName)
  {
    LogIO os(LogOrigin("SubMS", "getDataColumn()"));

    if(colName != MS::FLOAT_DATA)
      os << LogIO::WARN
	 << "Using FLOAT_DATA (because it has type Float) instead of the requested "
	 << colName
	 << LogIO::POST;
    
    data.reference(mscIn_p->floatData());
    return true;
  }

  bool SubMS::putDataColumn(MSColumns& msc, ArrayColumn<Complex>& data,
                            const MS::PredefinedColumns colName,
                            const bool writeToDataCol)
  {
    if(writeToDataCol || colName == MS::DATA) 
      msc.data().putColumn(data);
    else if (colName ==  MS::MODEL_DATA)
      msc.modelData().putColumn(data);
    else if (colName == MS::CORRECTED_DATA)
      msc.correctedData().putColumn(data);
    //else if(colName == MS::FLOAT_DATA)              // promotion from Float
    //  msc.floatData().putColumn(data);              // to Complex is pvt?
    else if(colName == MS::LAG_DATA)
      msc.lagData().putColumn(data);
    else
      return false;
    return true;
  }

bool SubMS::copyDataFlagsWtSp(const Vector<MS::PredefinedColumns>& colNames,
                              const bool writeToDataCol)
  {

    Block<int> columns;
    // include scan and state iteration, for more optimal iteration
    columns.resize(6);
    columns[0]=MS::ARRAY_ID;
    columns[1]=MS::SCAN_NUMBER;
    columns[2]=MS::STATE_ID;
    columns[3]=MS::FIELD_ID;
    columns[4]=MS::DATA_DESC_ID;
    columns[5]=MS::TIME;

#ifdef COPYTIMER
    Timer timer;
    timer.mark();

    Vector<int> inscan, outscan;
#endif

    ROVisIter viIn(mssel_p,columns,0.0);
    VisIter viOut(msOut_p,columns,0.0);
    viIn.setRowBlocking(1000);
    viOut.setRowBlocking(1000);
    int iChunk(0), iChunklet(0);
    Cube<Complex> data;
    Cube<bool> flag;

    Matrix<float> wtmat;
    viIn.originChunks();                                // Makes me feel better.
    const bool doWtSp(viIn.existsWeightSpectrum());
    Cube<float> wtsp;

    unsigned int ninrows = mssel_p.nrow();
    ProgressMeter meter(0.0, ninrows * 1.0, "split", "rows copied", "", "",
                        true, 1);
    unsigned int inrowsdone = 0;  // only for the meter.

    for (iChunk=0,viOut.originChunks(),viIn.originChunks();
	 viOut.moreChunks(),viIn.moreChunks();
	 viOut.nextChunk(),viIn.nextChunk(),++iChunk) {
      inrowsdone += viIn.nRowChunk();

      // The following can help evaluable in/out index alignment
      /*
      cout << "****iChunk=" << iChunk 
	   << " scn: " << viIn.scan(inscan)(0) << "/" << viOut.scan(outscan)(0) << "   "
	   << "fld: " << viIn.fieldId() << "/"  << viOut.fieldId() << "   "
	   << "ddi: " << viIn.dataDescriptionId() << "/" << viOut.dataDescriptionId() << "   "
	   << "spw: " << viIn.spectralWindow() << "/"  << viOut.spectralWindow() << "   "
	   << endl;
      */
      for (iChunklet=0,viIn.origin(),viOut.origin();
	   viIn.more(),viOut.more();
	   viIn++,viOut++,++iChunklet) { //  

	//	cout << "nRows = " << viIn.nRow() << "/" << viOut.nRow() << endl;

#ifdef COPYTIMER
	timer.mark();
#endif
        viIn.flag(flag);
        viOut.setFlag(flag);
        viIn.weightMat(wtmat);
        viOut.setWeightMat(wtmat);
        viIn.sigmaMat(wtmat);           // Yes, I'm reusing wtmat.
        viOut.setSigmaMat(wtmat);
        if(doWtSp){
          viIn.weightSpectrum(wtsp);
          viOut.setWeightSpectrum(wtsp);
        }

        for(int colnum = colNames.nelements(); colnum--;){
          if(writeToDataCol || colNames[colnum] == MS::DATA) {
            // write DATA, MODEL_DATA, or CORRECTED_DATA to DATA
            switch (colNames[colnum]) {
            case MS::DATA:
              viIn.visibility(data,VisibilityIterator::Observed);
              break;
            case MS::MODEL_DATA:
              viIn.visibility(data,VisibilityIterator::Model);
              break;
            case MS::CORRECTED_DATA:
              viIn.visibility(data,VisibilityIterator::Corrected);
              break;
            default:
              throw(AipsError("Unrecognized input column!"));
              break;
            }
            viOut.setVis(data,VisibilityIterator::Observed);
          }
          else if (colNames[colnum] ==  MS::MODEL_DATA) {
            // write MODEL_DATA to MODEL_DATA
            viIn.visibility(data,VisibilityIterator::Model);
            viOut.setVis(data,VisibilityIterator::Model);
          }
          else if (colNames[colnum] == MS::CORRECTED_DATA) {
            // write CORRECTED_DATA to CORRECTED_DATA
            viIn.visibility(data,VisibilityIterator::Corrected);
            viOut.setVis(data,VisibilityIterator::Corrected);
          }
          //else if(colNames[colnum] == MS::FLOAT_DATA)              // TBD
          //	else if(colNames[colnum] == MS::LAG_DATA)      // TBD
          else
            return false;
        }

#ifdef COPYTIMER	
	double t=timer.real();
	cout << "Chunk: " << iChunk << " " << iChunklet 
	     << " scn: " << viIn.scan(inscan)(0) << "/" << viOut.scan(outscan)(0) 
             << "   "
	     << " spw: " << viIn.spectralWindow() << "/"  << viOut.spectralWindow() 
             << " : "
	     << data.nelements() << " cells = " 
	     << data.nelements()*8.e-6 << " MB in " 
	     << t << " sec, for " << data.nelements()*8.e-6/t << " MB/s" 
	     << endl;
#endif
	
      }
      meter.update(inrowsdone);
    }
    msOut_p.flush();
    return true;
  }

  bool SubMS::putDataColumn(MSColumns& msc, ArrayColumn<float>& data,
                            const MS::PredefinedColumns colName,
                            const bool writeToDataCol)
  {
    LogIO os(LogOrigin("SubMS", "putDataColumn()"));

    if(writeToDataCol)
      os << LogIO::NORMAL
	 << "Writing to FLOAT_DATA instead of DATA."
	 << LogIO::POST;

    if(colName == MS::FLOAT_DATA){
      msc.floatData().putColumn(data);
    }
    else{
      os << LogIO::SEVERE
	 << "Float data cannot be written to "
	 << MS::columnName(colName)
	 << LogIO::POST;
      return false;
    }
    return true;
  }

  // Sets outcol to row numbers in the corresponding subtable of its ms that
  // correspond to the values of incol.
  //
  // Can only be used when incol and outcol have the same # of rows!
  //
  void SubMS::remapColumn(const ScalarColumn<int>& incol,
                          ScalarColumn<int>& outcol)
  {
    unsigned int nrows = incol.nrow();
    
    if(nrows != outcol.nrow()){
      ostringstream ostr;

      ostr << "SubMS::remapColumn(): the # of input rows, " << nrows
	   << ", != the # of output rows, " << outcol.nrow();
      throw(AipsError(ostr.str()));
    }
    
    std::map<int, int> mapper;
    
    make_map(incol, mapper);
    if(mapper.size() == 1){
      outcol.fillColumn(0);        // Just a little optimization.
    }
    else{
      for(unsigned int k = 0; k < nrows; ++k)
	outcol.put(k, mapper[incol(k)]);
    }
  }
  
// Realigns some _ID vectors so that the output looks like a whole dataset
// instead of part of one.  (i.e. we don't want references to unselected spws,
// etc.)
void SubMS::relabelIDs()
{
  const ScalarColumn<int> inDDID(mscIn_p->dataDescId());
  const ScalarColumn<int> fieldId(mscIn_p->fieldId());
  
  for(int k = inDDID.nrow(); k--;){
    msc_p->dataDescId().put(k, spwRelabel_p[oldDDSpwMatch_p[inDDID(k)]]);
    msc_p->fieldId().put(k, fieldRelabel_p[fieldId(k)]);
  }

  remapColumn(mscIn_p->arrayId(), msc_p->arrayId());
  remapColumn(mscIn_p->stateId(), msc_p->stateId());
  remapColumn(mscIn_p->processorId(), msc_p->processorId());
  remapColumn(mscIn_p->observationId(), msc_p->observationId());
}

bool SubMS::fillAverMainTable(const Vector<MS::PredefinedColumns>& colNames)
{    
  LogIO os(LogOrigin("SubMS", "fillAverMainTable()"));
    
  // fill time and timecentroid and antennas
  if(fillAntIndexer(mscIn_p, antIndexer_p) < 1)
    return false;

  //things to be taken care in doTimeAver()...
  // flagRow		ScanNumber	uvw		weight		
  // sigma		ant1		ant2		time
  // timeCentroid	feed1 		feed2		exposure
  // stateId		processorId	observationId	arrayId
  return (corrString_p != "") ? doTimeAverVisIterator(colNames)
                              : doTimeAver(colNames);
}
  
  bool SubMS::copyAntenna(){
    const MSAntenna& oldAnt = mssel_p.antenna();
    MSAntenna& newAnt = msOut_p.antenna();
    const ROMSAntennaColumns incols(oldAnt);
    MSAntennaColumns         outcols(newAnt);
    bool 		     retval = false;
    
    outcols.setOffsetRef(MPosition::castType(incols.offsetMeas().getMeasRef().getType()));
    outcols.setPositionRef(MPosition::castType(incols.positionMeas().getMeasRef().getType()));

    if(!antennaSel_p){
      TableCopy::copyRows(newAnt, oldAnt);
      retval = true;
    }
    else{
      //Now we try to re-index the antenna list;
      Vector<int> ant1 = mscIn_p->antenna1().getColumn();
      int nAnt1=GenSort<int>::sort(ant1,Sort::Ascending, Sort::NoDuplicates);
      ant1.resize(nAnt1, true);
      Vector<int> ant2 = mscIn_p->antenna2().getColumn();
      int nAnt2=GenSort<int>::sort(ant2,Sort::Ascending, Sort::NoDuplicates);
      ant2.resize(nAnt2, true);
      ant1.resize(nAnt2+nAnt1, true);
      ant1(Slice(nAnt1,nAnt2))=ant2;
      nAnt1 = GenSort<int>::sort(ant1,Sort::Ascending, Sort::NoDuplicates);
      ant1.resize(nAnt1, true);
      antNewIndex_p.resize(oldAnt.nrow());
      antNewIndex_p.set(-1); //So if you see -1 in the main, feed, or pointing
			     //tables, fix it
      for (int k=0; k < nAnt1; ++k){
	antNewIndex_p[ant1[k]]=k;
	TableCopy::copyRows(newAnt, oldAnt, k, ant1[k], 1, false);
      }
      newAnt.flush();
      retval = true;
    }
    return retval;    
  }


  bool SubMS::copyFeed()
  {
    const MSFeed& oldFeed = mssel_p.feed();

    // if(oldFeed.nrow() < 1)     Useless, because it ignores spw selection
    
    MSFeed& newFeed = msOut_p.feed();
    const ROMSFeedColumns incols(oldFeed);
    MSFeedColumns         outcols(newFeed);
    
    outcols.setDirectionRef(MDirection::castType(incols.beamOffsetMeas().getMeasRef().getType()));
    outcols.setEpochRef(MEpoch::castType(incols.timeMeas().getMeasRef().getType()));
    outcols.setPositionRef(MPosition::castType(incols.positionMeas().getMeasRef().getType()));

    if(!antennaSel_p && allEQ(spwRelabel_p, spw_p)){
      TableCopy::copyRows(newFeed, oldFeed);
    }
    else{
      if(!antennaSel_p){        // Prep antNewIndex_p.
        antNewIndex_p.resize(mssel_p.antenna().nrow());
        indgen(antNewIndex_p);
      }
      
      const Vector<int>& antIds = incols.antennaId().getColumn();
      const Vector<int>& spwIds = incols.spectralWindowId().getColumn();

      // Copy selected rows.
      unsigned int totNFeeds = antIds.nelements();
      unsigned int totalSelFeeds = 0;
      for (unsigned int k = 0; k < totNFeeds; ++k){
        // antenna must be selected, and spwId must be -1 (any) or selected.
	if(antNewIndex_p[antIds[k]] > -1 &&
           (spwIds[k] < 0 || spwRelabel_p[spwIds[k]] > -1)){
          //                  outtab   intab    outrow       inrow nrows
	  TableCopy::copyRows(newFeed, oldFeed, totalSelFeeds, k, 1, false);
          ++totalSelFeeds;
	}
      }
      newFeed.flush();

      // Remap antenna and spw #s.
      ScalarColumn<int>& antCol = outcols.antennaId();
      ScalarColumn<int>& spwCol = outcols.spectralWindowId();

      for(unsigned int k = 0; k < totalSelFeeds; ++k){
	antCol.put(k, antNewIndex_p[antCol(k)]);
        if(spwCol(k) > -1)
          spwCol.put(k, spwRelabel_p[spwCol(k)]);
      }
    }

    if(newFeed.nrow() < 1){
      LogIO os(LogOrigin("SubMS", "copyFeed()"));
      os << LogIO::SEVERE << "No feeds were selected." << LogIO::POST;
      return false;
    }
    return true;
  }
  
  bool SubMS::copyFlag_Cmd(){
    // Like POINTING, FLAG_CMD is supposed to exist but is allowed not to.
    if(Table::isReadable(mssel_p.flagCmdTableName())){
      // An attempt to select from FLAG_CMD by timerange.  Fails because the
      // TEN refers to the main table, not FLAG_CMD.
      // TableExprNode condition;

      // if(timeRange_p != "" &&
      // 	 msTimeGramParseCommand(&ms_p, timeRange_p, condition) == 0){
      // 	const TableExprNode *timeNode = 0x0;
	  
      // 	timeNode = msTimeGramParseNode();
      // 	if(timeNode && !timeNode->isNull())
      // 	  condition = *timeNode;
      // }

      const MSFlagCmd& oldFlag_Cmd = mssel_p.flagCmd();

      if(oldFlag_Cmd.nrow() > 0){
	// Could be declared as Table&
        MSFlagCmd& newFlag_Cmd = msOut_p.flagCmd();

        LogIO os(LogOrigin("SubMS", "copyFlag_Cmd()"));

        // Add optional columns if present in oldFlag_Cmd.
        unsigned int nAddedCols = addOptionalColumns(oldFlag_Cmd, newFlag_Cmd, true);
        os << LogIO::DEBUG1 << "FLAG_CMD has " << nAddedCols
           << " optional columns." << LogIO::POST;
	
        const ROMSFlagCmdColumns oldFCs(oldFlag_Cmd);
        MSFlagCmdColumns newFCs(newFlag_Cmd);
        newFCs.setEpochRef(MEpoch::castType(oldFCs.timeMeas().getMeasRef().getType()));
	
        //if(!antennaSel_p && timeRange_p == ""){
          TableCopy::copyRows(newFlag_Cmd, oldFlag_Cmd);
        // }
        // else{
        //   const ScalarColumn<Double>& time = oldFCs.time();

	//   uInt nTRanges = selTimeRanges_p.ncolumn();

	//   uInt outRow = 0;
        //   for (uInt inRow = 0; inRow < antIds.nrow(); ++inRow){
        //     Int newAntInd = antIds(inRow);
	//     if(antennaSel_p)
	//       newAntInd = antNewIndex_p[newAntInd];
	//     Double t = time(inRow);
	    
        //     if(newAntInd > -1){
	//       Bool matchT = false;
	//       for(uInt tr = 0; tr < nTRanges; ++tr){
	// 	if(t >= selTimeRanges_p(0, tr) && t <= selTimeRanges_p(1, tr)){
	// 	  matchT = true;
	// 	  break;
	// 	}
	//       }
	      
	//       if(matchT){
	// 	TableCopy::copyRows(newFlag_Cmd, oldFlag_Cmd, outRow, inRow, 1, false);
	// 	outants.put(outRow, newAntInd);
	// 	++outRow;
	//       }
        //     }
        //   }
	//   newFlag_Cmd.flush();
      }
    }
    return true;
  }
  
  bool SubMS::copyHistory(){
    const MSHistory& oldHistory = mssel_p.history();

    // Could be declared as Table&
    MSHistory& newHistory = msOut_p.history();

    LogIO os(LogOrigin("SubMS", "copyHistory()"));

    // Add optional columns if present in oldHistory.
    unsigned int nAddedCols = addOptionalColumns(oldHistory, newHistory, true);
    os << LogIO::DEBUG1 << "HISTORY has " << nAddedCols
       << " optional columns." << LogIO::POST;
	
    const ROMSHistoryColumns oldHCs(oldHistory);
    MSHistoryColumns newHCs(newHistory);
    newHCs.setEpochRef(MEpoch::castType(oldHCs.timeMeas().getMeasRef().getType()));
	
    TableCopy::copyRows(newHistory, oldHistory);
    return true;
  }
  
  bool SubMS::copySource(){
    //Source is an optional table, so it may not exist
    if(Table::isReadable(mssel_p.sourceTableName())){
      LogIO os(LogOrigin("SubMS", "copySource()"));

      const MSSource& oldSource = mssel_p.source();
      MSSource& newSource = msOut_p.source();
      
      // Add optional columns if present in oldSource.
      unsigned int nAddedCols = addOptionalColumns(oldSource, newSource, true);
      os << LogIO::DEBUG1 << "SOURCE has " << nAddedCols
         << " optional columns." << LogIO::POST;
      
      const ROMSSourceColumns incols(oldSource);
      MSSourceColumns         outcols(newSource);

      // Copy the Measures frame info.  This has to be done before filling the
      // rows.
      outcols.setEpochRef(MEpoch::castType(incols.timeMeas().getMeasRef().getType()));
      outcols.setDirectionRef(MDirection::castType(incols.directionMeas().getMeasRef().getType()));
      outcols.setPositionRef(MPosition::castType(incols.positionMeas().getMeasRef().getType()));
      outcols.setFrequencyRef(MFrequency::castType(incols.restFrequencyMeas().getMeasRef().getType()));
      outcols.setRadialVelocityRef(MRadialVelocity::castType(incols.sysvelMeas().getMeasRef().getType()));

      const ScalarColumn<int>& inSId   = incols.sourceId();
      ScalarColumn<int>& 	 outSId  = outcols.sourceId();
      const ScalarColumn<int>& inSPW   = incols.spectralWindowId();
      ScalarColumn<int>& 	 outSPW  = outcols.spectralWindowId();

      // 2009-06-09: It is hard to say whether to remap pulsarID when the
      // PULSAR table is not described in the MS v2.0 def'n.
//       const ScalarColumn<Int>& inPId   = incols.pulsarId();
//       ScalarColumn<Int>& 	 outPId  = outcols.pulsarId();

      unsigned int outrn = 0; 		   	   		// row number in output.
      unsigned int nInputRows = inSId.nrow();
      int maxSId = sourceRelabel_p.nelements();  // inSidVal is Int.
      for(unsigned int inrn = 0; inrn < nInputRows; ++inrn){
	int inSidVal = inSId(inrn);
	int inSPWVal = inSPW(inrn);  // -1 means the source is valid for any SPW.
	
	if(inSidVal > -1 && inSidVal < maxSId &&
           sourceRelabel_p[inSidVal] > -1
           && (inSPWVal == -1 || spwRelabel_p[inSPWVal] > -1)){
	  // Copy inrn to outrn.
	  TableCopy::copyRows(newSource, oldSource, outrn, inrn, 1);
	  outSId.put(outrn, sourceRelabel_p[inSidVal]);
	  outSPW.put(outrn, inSPWVal > -1 ? spwRelabel_p[inSPWVal] : -1);
	  
	  ++outrn;
	}
      }

      return true;
    }
  
    return false;
  }
  
bool SubMS::copyGenericSubtables(){
  LogIO os(LogOrigin("SubMS", "copyGenericSubtables()"));

  // Already handled subtables will be removed from this, so a modifiable copy
  // is needed.
  TableRecord inkws(mssel_p.keywordSet());

  // Some of the standard subtables need special handling,
  // e.g. DATA_DESCRIPTION, SPECTRAL_WINDOW, and ANTENNA, so they are already
  // defined in msOut_p.  Several more (e.g. FLAG_CMD) were also already
  // created by MS::createDefaultSubtables().  Don't try to write over them - a
  // locking error will result.
  const TableRecord& outkws = msOut_p.keywordSet();
  for(unsigned int i = 0; i < outkws.nfields(); ++i){
    // os << LogIO::DEBUG1
    //    << "outkws.name(" << i << "): " << outkws.name(i)
    //    << LogIO::POST;
    if(outkws.type(i) == TpTable && inkws.isDefined(outkws.name(i)))
      inkws.removeField(outkws.name(i));
  }

  // Includes a flush. 
  //msOut_p.unlock();

  // msOut_p.rwKeywordSet() (pass a reference, not a copy) will put a lock on
  // msOut_p.
  TableCopy::copySubTables(msOut_p.rwKeywordSet(), inkws, msOut_p.tableName(),
			   msOut_p.tableType(), mssel_p);
  // TableCopy::copySubTables(Table, Table, Bool) includes this other code,
  // which seems to be copying subtables at one level deeper, but not
  // recursively? 
  const TableDesc& inDesc = mssel_p.tableDesc();
  const TableDesc& outDesc = msOut_p.tableDesc();
  for(unsigned int i = 0; i < outDesc.ncolumn(); ++i){
    // Only writable cols can have keywords (and thus subtables) defined.
    if(msOut_p.isColumnWritable(i)){
      const std::string& name = outDesc[i].name();

      if(inDesc.isColumn(name)){
	TableColumn outCol(msOut_p, name);
	TableColumn inCol(mssel_p, name);
	
	TableCopy::copySubTables(outCol.rwKeywordSet(), inCol.keywordSet(),
				 msOut_p.tableName(), msOut_p.tableType(),
				 mssel_p);
      }
    }
  }
  msOut_p.flush();

  return true;
}

  bool SubMS::copyObservation()
  {  
    const MSObservation& oldObs = mssel_p.observation();
    MSObservation& newObs = msOut_p.observation();
    const ROMSObservationColumns oldObsCols(oldObs);
    MSObservationColumns newObsCols(newObs);
    newObsCols.setEpochRef(MEpoch::castType(oldObsCols.releaseDateMeas().getMeasRef().getType()));

    TableCopy::copyRows(newObs, oldObs);
    //W TableCopy::deepCopy(newObs, oldObs, false);
    
    return true;
  }
  
  bool SubMS::copyProcessor()
  {  
    const MSProcessor& oldProc = mssel_p.processor();
    MSProcessor& newProc = msOut_p.processor();

    TableCopy::copyRows(newProc, oldProc);
    //W TableCopy::deepCopy(newProc, oldProc, false);
    
    return true;
  }

bool SubMS::copyState()
{  
  // STATE is allowed to not exist, even though it is not optional in the MS
  // def'n.  For one thing, split dropped it for quite a while.
  if(Table::isReadable(mssel_p.stateTableName())){
    LogIO os(LogOrigin("SubMS", "copyState()"));
    const MSState& oldState = mssel_p.state();

    if(oldState.nrow() > 0){
      MSState& newState = msOut_p.state();
      const ROMSStateColumns oldStateCols(oldState);
      MSStateColumns newStateCols(newState);

      // Initialize stateRemapper_p if necessary.
      if(stateRemapper_p.size() < 1)
	make_map(mscIn_p->stateId(), stateRemapper_p);

      unsigned int nStates = stateRemapper_p.size();
      
      // stateRemapper_p goes from input to output, as is wanted in most
      // places.  Here we need a map going the other way, so make one.
      Vector<int> outStateToInState(nStates);
      std::map<int, int>::iterator mit;
      
      for(mit = stateRemapper_p.begin(); mit != stateRemapper_p.end(); ++mit)
	outStateToInState[(*mit).second] = (*mit).first;
      
      for(unsigned int outrn = 0; outrn < nStates; ++outrn)
	TableCopy::copyRows(newState, oldState, outrn,
			    outStateToInState[outrn], 1);
    }
  }
  return true;
}
  
  bool SubMS::copyPointing(){
    //Pointing is allowed to not exist
    if(Table::isReadable(mssel_p.pointingTableName())){
      // An attempt to select from POINTING by timerange.  Fails because the
      // TEN refers to the main table, not POINTING.
      // TableExprNode condition;

      // if(timeRange_p != "" &&
      // 	 msTimeGramParseCommand(&ms_p, timeRange_p, condition) == 0){
      // 	const TableExprNode *timeNode = 0x0;
	  
      // 	timeNode = msTimeGramParseNode();
      // 	if(timeNode && !timeNode->isNull())
      // 	  condition = *timeNode;
      // }

      //Wconst Table oldPoint(mssel_p.pointingTableName(), Table::Old);
      const MSPointing& oldPoint = mssel_p.pointing();

      if(oldPoint.nrow() > 0){
	// Could be declared as Table&
        MSPointing& newPoint = msOut_p.pointing();

        LogIO os(LogOrigin("SubMS", "copyPointing()"));

        // Add optional columns if present in oldPoint.
        unsigned int nAddedCols = addOptionalColumns(oldPoint, newPoint, true);
        os << LogIO::DEBUG1 << "POINTING has " << nAddedCols
           << " optional columns." << LogIO::POST;
	
        // W = Works, DW = Doesn't Work
        //DW  	msOut_p.pointing() = mssel_p.pointing();	
        //DW  	//TableCopy::copyInfo(newPoint, oldPoint);
        //W  	TableColumn newTC(newPoint, "DIRECTION");
        //W  	const ScalarColumn<MDirection> oldTC(oldPoint, "DIRECTION");
        //W  	const TableColumn oldTC(oldPoint, "DIRECTION");
        //W  	newTC.rwKeywordSet() = oldTC.keywordSet();

        const ROMSPointingColumns oldPCs(oldPoint);
        MSPointingColumns newPCs(newPoint);
        newPCs.setEpochRef(MEpoch::castType(oldPCs.timeMeas().getMeasRef().getType()));
        newPCs.setDirectionRef(MDirection::castType(oldPCs.directionMeasCol().getMeasRef().getType()));
        newPCs.setEncoderDirectionRef(MDirection::castType(oldPCs.encoderMeas().getMeasRef().getType()));

	
        if(!antennaSel_p && timeRange_p == ""){
          TableCopy::copyRows(newPoint, oldPoint);
        }
        else{
          const ScalarColumn<int>& antIds  = oldPCs.antennaId();
          const ScalarColumn<double>& time = oldPCs.time();
          ScalarColumn<int>& 	     outants = newPCs.antennaId();

	  unsigned int nTRanges = selTimeRanges_p.ncolumn();

	  unsigned int outRow = 0;
          for (unsigned int inRow = 0; inRow < antIds.nrow(); ++inRow){
            int newAntInd = antIds(inRow);
	    if(antennaSel_p)
	      newAntInd = antNewIndex_p[newAntInd];
	    double t = time(inRow);
	    
            if(newAntInd > -1){
	      bool matchT = false;
	      for(unsigned int tr = 0; tr < nTRanges; ++tr){
		if(t >= selTimeRanges_p(0, tr) && t <= selTimeRanges_p(1, tr)){
		  matchT = true;
		  break;
		}
	      }
	      
	      if(matchT){
		TableCopy::copyRows(newPoint, oldPoint, outRow, inRow, 1, false);
		outants.put(outRow, newAntInd);
		++outRow;
	      }
            }
          }
	  newPoint.flush();
        }
        //DW 	//	TableCopy::copySubTables(newPoint, oldPoint);
        //DW	oldPoint.deepCopy(msOut_p.pointingTableName(), Table::NewNoReplace);
      }
    }
    return true;
  }
  
  bool SubMS::copyWeather(){
    // Weather is allowed to not exist.
    if(Table::isReadable(mssel_p.weatherTableName())){
      const MSWeather& oldWeath = mssel_p.weather();

      if(oldWeath.nrow() > 0){
        // Add a WEATHER subtable to msOut_p with 0 rows for now.
        Table::TableOption option = Table::New;
        TableDesc weatherTD = MSWeather::requiredTableDesc();
        SetupNewTable weatherSetup(msOut_p.weatherTableName(), weatherTD,
                                   option);
        msOut_p.rwKeywordSet().defineTable(MS::keywordName(MS::WEATHER),
                                           Table(weatherSetup,0));
        // update the references to the subtable keywords
        msOut_p.initRefs();

	MSWeather& newWeath = msOut_p.weather();  // Could be declared as
                                                  // Table&

	LogIO os(LogOrigin("SubMS", "copyWeather()"));

	unsigned int nAddedCols = addOptionalColumns(oldWeath, newWeath, true);
	os << LogIO::DEBUG1 << "WEATHER has " << nAddedCols
	   << " optional columns." << LogIO::POST;
	
  	const ROMSWeatherColumns oldWCs(oldWeath);
	MSWeatherColumns newWCs(newWeath);
	newWCs.setEpochRef(MEpoch::castType(oldWCs.timeMeas().getMeasRef().getType()));
	
	if(!antennaSel_p){
	  TableCopy::copyRows(newWeath, oldWeath);
	}
	else{
	  const ScalarColumn<int>& antIds  = oldWCs.antennaId();
	  ScalarColumn<int>& 	     outants = newWCs.antennaId();

	  unsigned int selRow = 0;
	  for(unsigned int k = 0; k < antIds.nrow(); ++k){
            if(antIds(k) > -1){         // Weather station is on antenna?
              int newAntInd = antNewIndex_p[antIds(k)]; // remap ant num
              
              if(newAntInd > -1){                       // Ant selected?
                TableCopy::copyRows(newWeath, oldWeath, selRow, k, 1);
                outants.put(selRow, newAntInd);
                ++selRow;
              }
            }
            else{
              TableCopy::copyRows(newWeath, oldWeath, selRow, k, 1);
              outants.put(selRow, -1);  // means valid for all antennas.
              ++selRow;
            }
	  }
	}
      }
    }
    return true;
  }

bool SubMS::copySyscal()
{
  // SYSCAL is allowed to not exist.
  if(Table::isReadable(mssel_p.sysCalTableName())){
    const MSSysCal& oldSysc = mssel_p.sysCal();

    if(oldSysc.nrow() > 0){
      // Add a SYSCAL subtable to msOut_p with 0 rows for now.
      Table::TableOption option = Table::New;
      TableDesc sysCalTD = MSSysCal::requiredTableDesc();
      SetupNewTable sysCalSetup(msOut_p.sysCalTableName(), sysCalTD,
                                option);
      msOut_p.rwKeywordSet().defineTable(MS::keywordName(MS::SYSCAL),
                                         Table(sysCalSetup, 0));
      // update the references to the subtable keywords
      msOut_p.initRefs();

      // Could be declared as Table&.
      MSSysCal& newSysc = msOut_p.sysCal();

      LogIO os(LogOrigin("SubMS", "copySysCal()"));

      unsigned int nAddedCols = addOptionalColumns(oldSysc, newSysc, true);
      os << LogIO::DEBUG1 << "SYSCAL has " << nAddedCols
         << " optional columns." << LogIO::POST;
	
      const ROMSSysCalColumns incols(oldSysc);
      MSSysCalColumns outcols(newSysc);
      outcols.setEpochRef(MEpoch::castType(incols.timeMeas().getMeasRef().getType()));
	
      if(!antennaSel_p && allEQ(spwRelabel_p, spw_p)){
        TableCopy::copyRows(newSysc, oldSysc);
      }
      else{
        if(!antennaSel_p){        // Prep antNewIndex_p.
          antNewIndex_p.resize(mssel_p.antenna().nrow());
          indgen(antNewIndex_p);
        }
      
        const Vector<int>& antIds = incols.antennaId().getColumn();
        const Vector<int>& spwIds = incols.spectralWindowId().getColumn();

        // Copy selected rows.
        unsigned int totNSyscals = antIds.nelements();
        unsigned int totalSelSyscals = 0;
        for(unsigned int k = 0; k < totNSyscals; ++k){
          // antenna must be selected, and spwId must be -1 (any) or selected.
          if(antNewIndex_p[antIds[k]] > -1 &&
             (spwIds[k] < 0 || spwRelabel_p[spwIds[k]] > -1)){
            //                  outtab   intab    outrow       inrow nrows
            TableCopy::copyRows(newSysc, oldSysc, totalSelSyscals, k, 1, false);
            ++totalSelSyscals;
          }
        }
        newSysc.flush();

        // Remap antenna and spw #s.
        ScalarColumn<int>& antCol = outcols.antennaId();
        ScalarColumn<int>& spwCol = outcols.spectralWindowId();

        for(unsigned int k = 0; k < totalSelSyscals; ++k){
          antCol.put(k, antNewIndex_p[antCol(k)]);
          if(spwCol(k) > -1)
            spwCol.put(k, spwRelabel_p[spwCol(k)]);
        }
      }
    }
  }
  return true;
}

// writeDiffSpwShape() was the VisIter-using channel averager, which sounds
// great, but:
// 0. If VisIter's sort order is different from the one in the MS, then if you
//    write _any_ columns using VisIter-fetched data, then you must write _all_ of
//    them.  This is crucially important for channel averaging in split: normally
//    only *DATA, FLAG*, WEIGHT, and SIGMA would have to be updated, but if using
//    VisIter, the ANTENNA*, FEED*, STATE_ID, etc. have to be updated too because
//    they could be rearranged.
//
//    There does not appear to be an easy way of getting the MS's starting sort
//    order, i.e. AFAIK it is not written into a header.
//
// 1. If FLOAT_DATA is present, VisIter will ignore DATA.  (G. Moellenbrock,
//    =casa-staff, 1/15/2010)
  
  // Bool SubMS::writeDiffSpwShape(const Vector<MS::PredefinedColumns>& datacols)
  // {
  //   LogIO os(LogOrigin("SubMS", "writeDiffSpwShape()"));
    
  //   Vector<MS::PredefinedColumns> complexDataCols;
  //   const Bool doFloat = sepFloat(datacols, complexDataCols);
  //   if(doFloat){
  //     os << LogIO::SEVERE
  //        << "Channel averaging of FLOAT_DATA with differently shaped spws is not yet supported."
  //        << LogIO::POST;
  //     return false;
  //   }
  //   const uInt ntok = complexDataCols.nelements();

  //   Bool doSpWeight = !(mscIn_p->weightSpectrum().isNull()) &&
  //                     mscIn_p->weightSpectrum().isDefined(0);
    
  //   Int rowsdone=0;
  //   Int rowsnow=0;
  //   Block<Int> sort(0);
  //   //sort[0] = MS::DATA_DESC_ID; // Necessary to limit chunks to 1 DDID at a time.
    
  //   Matrix<Int> noselection;
  //   Bool idelete;
    
  //   // Bool needScratch = false;
  //   // for(uInt ni = ntok - 1; ni >= 0; --ni){
  //   //   if(complexDataCols[ni] == MS::MODEL_DATA ||
  //   //      complexDataCols[ni] == MS::CORRECTED_DATA){
  //   //     needScratch = true;
  //   //     break;
  //   //   }
  //   // }
        
  //   // VisSet vs(mssel_p, sort, noselection, needScratch);

  //   //ROVisIter& vi(vs.iter());
  //   // WARNING: VisIter has a default sort which may not be the same as the raw
  //   // order used outside VisIter, i.e. as already written for the auxiliary
  //   // main columns, like DDID.  Worse, the sort is necessary to make VisIter
  //   // break chunks at DDID boundaries, and to make the chunks reasonably large.
  //   ROVisIter vi(mssel_p, sort);
    
  //   VisBuffer vb(vi);
  //   Vector<Int> spwindex(max(spw_p)+1);
  //   spwindex.set(-1);
  //   for(uInt k = 0; k < spw_p.nelements(); ++k)
  //     spwindex[spw_p[k]] = k;
    
  //   Cube<Complex> vis;
  //   Cube<Bool> inFlag;
  //   Cube<Float> inSpWeight;
  //   Matrix<Bool> chanFlag;

  //   Cube<Float> spWeight;
    
  //   Cube<Bool> locflag;
  //   Vector<Int> ddIds;

  //   Int oldSpw = -1;
    
  //   for (vi.originChunks();vi.moreChunks();vi.nextChunk()) 
  //     {
  // 	for (vi.origin(); vi.more(); vi++) 
  // 	  {
  // 	    Int spw=spwindex[vb.spectralWindow()];
  // 	    rowsnow=vb.nRow();
  // 	    RefRows rowstoadd(rowsdone, rowsdone+rowsnow-1);
  // 	    //	    Cube<Bool> locflag(ncorr_p[spw], nchan_p[spw], rowsnow);

  //           Cube<Complex> averdata(ncorr_p[spw], nchan_p[spw], rowsnow);
		
  //           locflag.resize(ncorr_p[spw], nchan_p[spw], rowsnow);
  //           //ddIds.resize(rowsnow);
  //           //ddIds.fill(spw);

  //           if(doSpWeight)
  //             spWeight.resize(ncorr_p[spw], nchan_p[spw], rowsnow);              
  // 	    for(uInt ni=0;ni<ntok;ni++)
  // 	      {
  // 		if(complexDataCols[ni]== MS::DATA)
  // 		  vis.reference(vb.visCube());
  // 		else if(complexDataCols[ni] == MS::MODEL_DATA)
  // 		  vis.reference(vb.modelVisCube());
  // 		else
  // 		  vis.reference(vb.correctedVisCube());
		
  //               if(spw != oldSpw){
  //                 os << LogIO::DEBUG1
  //                    << "spw: " << spw << "\n"
  //                    << "vis.shape(): " << vis.shape() << "\n"
  //                    << "ncorr_p[spw]: " << ncorr_p[spw] << "\n"
  //                    << "inNumChan_p[spw]: " << inNumChan_p[spw] << "\n"
  //                    << "nchan_p[spw]: " << nchan_p[spw] << "\n"
  //                    << "chanStep_p[spw]: " << chanStep_p[spw] << "\n"
  //                    << "rowsdone: " << rowsdone << LogIO::POST;
  //                 oldSpw = spw;
  //               }

  //               Int npol_cube  = vis.shape()[0];
  //               Int nchan_cube = vis.shape()[1];
                
  //               if(npol_cube != ncorr_p[spw] ||
  //                  nchan_cube != inNumChan_p[spw]){
  //                 // Should not happen, but can.
  //                 os << LogIO::SEVERE
  //                    << "The data in the current chunk does not have the expected shape!\n"
  //                    << "spw: " << spw << "\n"
  //                    << "vis.shape(): " << vis.shape() << "\n"
  //                    << "ncorr_p[spw]: " << ncorr_p[spw] << "\n"
  //                    << "inNumChan_p[spw]: " << inNumChan_p[spw] << "\n"
  //                    << "nchan_p[spw]: " << nchan_p[spw] << "\n"
  //                    << "chanStep_p[spw]: " << chanStep_p[spw] << "\n"
  //                    << "rowsdone: " << rowsdone << LogIO::EXCEPTION;
  //               }
  //               else if(chanStep_p[spw] > nchan_cube){
  //                 // Should not happen, but can.
  //                 os << LogIO::SEVERE
  //                    << "chanStep is too wide for the current chunk!\n"
  //                    << "spw: " << spw << "\n"
  //                    << "vis.shape(): " << vis.shape() << "\n"
  //                    << "ncorr_p[spw]: " << ncorr_p[spw] << "\n"
  //                    << "inNumChan_p[spw]: " << inNumChan_p[spw] << "\n"
  //                    << "nchan_p[spw]: " << nchan_p[spw] << "\n"
  //                    << "chanStep_p[spw]: " << chanStep_p[spw] << "\n"
  //                    << "rowsdone: " << rowsdone << LogIO::EXCEPTION;
  //               }                 

  // 		chanFlag.reference(vb.flag());
  // 		inFlag.reference(vb.flagCube());
  // 		averdata.set(Complex(0.0, 0.0));
		
  // 		Float* iweight = NULL;
  //               Float* oSpWt = NULL;
  // 		if (doSpWeight){
  //                 inSpWeight.reference(vb.weightSpectrum());
  //                 iweight = inSpWeight.getStorage(idelete);

  //                 spWeight.set(0.0);
  //                 oSpWt = spWeight.getStorage(idelete);
  //               }
		
  //               locflag.set(false);
  // 		const Bool* iflag=inFlag.getStorage(idelete);
  // 		const Complex* idata=vis.getStorage(idelete);
  // 		Complex* odata=averdata.getStorage(idelete);
  // 		Bool* oflag=locflag.getStorage(idelete);
		
  // 		for(Int r = 0; r < rowsnow; ++r)
  // 		  {
  //                   uInt roffset = r * nchan_cube;
                    
  // 		    for(Int c = 0; c < nchan_p[spw]; ++c)
  // 		      {
  //                       uInt coffset = c * chanStep_p[spw];
                    
  // 			for (Int pol = 0; pol < npol_cube; ++pol)
  // 			  {
  // 			    Int outoffset = (r * nchan_p[spw] + c) * npol_cube
  //                                           + pol;
  // 			    if(!averageChannel_p)
  // 			      {
  // 				Int whichChan = chanStart_p[spw] +
  //                                               c * chanStep_p[spw];
  // 				averdata.xyPlane(r).column(c) = vis.xyPlane(r).column(whichChan); 
  // 				locflag.xyPlane(r).column(c)  = inFlag.xyPlane(r).column(whichChan);
  //                               if(doSpWeight)
  //                                 spWeight.xyPlane(r).column(c) = inSpWeight.xyPlane(r).column(whichChan);
  // 			      }
  // 			    else{
  //                             if(doSpWeight){
  //                               for(Int m = 0; m < chanStep_p[spw]; ++m){
  //                                 Int inoffset = (roffset +
  //                                                 (coffset + m)) * 
  //                                                npol_cube + pol;
				    
  //                                 if(!iflag[inoffset]){
  //                                   odata[outoffset] += iweight[inoffset] *
  //                                                       idata[inoffset];
  //                                   oSpWt[outoffset] += iweight[inoffset];
  //                                 }
  //                               }
  //                               if(oSpWt[outoffset] != 0.0)
  //                                 odata[outoffset] /= oSpWt[outoffset];
  //                               else
  //                                 oflag[outoffset] = True;
  //                             }
  //                             else{
  //                               uInt counter = 0;
                                
  //                               for(Int m = 0; m < chanStep_p[spw]; ++m){
  //                                 Int inoffset = (roffset +
  //                                                 (coffset + m)) *
  //                                                npol_cube + pol;
				    
  //                                 if(!iflag[inoffset]){
  //                                   odata[outoffset] += idata[inoffset];
  //                                   ++counter;
  //                                 }
  //                               }
  //                               if(counter > 0)
  // 				  odata[outoffset] /= counter;
  //                               else
  // 				  oflag[outoffset] = True;
  // 				  // odata[outoffset]=0; // It's 0 anyway.
  //                             }
  //                           }
  //                         }
  // 		      }
  // 		  }  
		
  // 		if (ntok==1)
  // 		  msc_p->data().putColumnCells(rowstoadd, averdata);
  // 		else
  // 		  {
  // 		    if(complexDataCols[ni] == MS::DATA)
  // 		      msc_p->data().putColumnCells(rowstoadd, averdata);
  // 		    else if(complexDataCols[ni] == MS::MODEL_DATA)
  // 		      msc_p->modelData().putColumnCells(rowstoadd, averdata);
  // 		    else
  // 		      msc_p->correctedData().putColumnCells(rowstoadd, averdata);
  // 		  }
  // 	      } // End ntok loop
	    
  // 	    msc_p->flag().putColumnCells(rowstoadd, locflag);
  //           if(doSpWeight)
  //             msc_p->weightSpectrum().putColumnCells(rowstoadd, spWeight);
  // 	    rowsdone += rowsnow;
  // 	  }
  //     }
    
  //   return True;
  // }

bool SubMS::doChannelMods(const Vector<MS::PredefinedColumns>& datacols)
{
  LogIO os(LogOrigin("SubMS", "doChannelMods()"));

  Vector<MS::PredefinedColumns> cmplxColLabels;
  const bool doFloat = sepFloat(datacols, cmplxColLabels);
  const unsigned int nCmplx = cmplxColLabels.nelements();
  if(doFloat && nCmplx > 0)           // 2010-12-14
    os << LogIO::WARN
       << "Using VisIter to average both FLOAT_DATA and another DATA column is extremely experimental."
       << LogIO::POST;

  //ArrayColumn<Complex> outCmplxCols[nCmplx];
  //outDataColMap(outCmplxCols, nCmplx, cmplxColLabels);
  const bool writeToData = mustConvertToData(nCmplx, cmplxColLabels);
  
  Vector<int> spwindex(max(spw_p) + 1);
  spwindex.set(-1);
  for(unsigned int k = 0; k < spw_p.nelements(); ++k)
    spwindex[spw_p[k]] = k;

  Block<int> columns;
  // include scan and state iteration, for more optimal iteration
  columns.resize(6);
  columns[0]=MS::ARRAY_ID;
  columns[1]=MS::SCAN_NUMBER;
  columns[2]=MS::STATE_ID;
  columns[3]=MS::FIELD_ID;
  columns[4]=MS::DATA_DESC_ID;
  columns[5]=MS::TIME;

#ifdef COPYTIMER
  Timer timer;
  timer.mark();

  Vector<int> inscan, outscan;
#endif  

  ROVisIterator viIn(mssel_p, columns, 0.0);
  //ROVisibilityIterator viIn(mssel_p, columns, 0.0);
  VisIter viOut(msOut_p,columns,0.0);

  viIn.setRowBlocking(1000);
  viOut.setRowBlocking(1000);
  //viIn.slurp();
  //cerr << "Finished slurping." << endl;

  // Translate chanSlices_p into the form vb.channelAve() wants.
  Vector<Matrix<int> > chanAveBounds;
  viIn.slicesToMatrices(chanAveBounds, chanSlices_p, widths_p);

  // // If we don't want to skip every (width - 1) out of width channels,
  // // the increments in chanSlices_p must be set to 1.
  // if(averageChannel_p){
  //   for(uInt spwind = 0; spwind < chanSlices_p.nelements(); ++spwind){
  //     Vector<Slice>& spwsls = chanSlices_p[spwind];

  //     for(uInt slnum = 0; slnum < spwsls.nelements(); ++slnum){
  //       Slice& sl = spwsls[slnum];

  //       spwsls[slnum] = Slice(sl.start(), sl.length());
  //     }
  //   }
  // }

  // Apply selection
  // for(uInt spwind = 0; spwind < spw_p.nelements(); ++spwind)
  //   viOut.selectChannel(1, chanStart_p[spwind], nchan_p[spwind],
  //                       chanStep_p[spwind], spw_p[spwind]);
  viIn.selectChannel(chanSlices_p);     // ROVisIterator
  viIn.selectCorrelation(corrSlices_p);
  
  viIn.originChunks();                                // Makes me feel better.

  const bool doSpWeight = viIn.existsWeightSpectrum();
  unsigned int rowsdone = 0;
  ProgressMeter meter(0.0, mssel_p.nrow() * 1.0, "split", "rows averaged", "", "",
		      true, 1);
  Cube<Complex> vis;
  Cube<float> floatvis;
  VisBuffer vb(viIn);

  for(viOut.originChunks(), viIn.originChunks();
      viOut.moreChunks(), viIn.moreChunks();
      viOut.nextChunk(), viIn.nextChunk()){
    for(viIn.origin(),viOut.origin(); viIn.more(),viOut.more();
        ++viIn, ++viOut){
      unsigned int rowsnow = vb.nRow();

      if(rowsnow > 0){
        //RefRows rr(rowsdone, rowsdone + rowsnow - 1);

        // Preload the things that need to be channel averaged.
        for(unsigned int colind = 0; colind < nCmplx; ++colind){
          if(cmplxColLabels[colind] == MS::DATA)
            vb.visCube();
          else if(cmplxColLabels[colind] == MS::MODEL_DATA)
            vb.modelVisCube();
          else if(cmplxColLabels[colind] == MS::CORRECTED_DATA)
            vb.correctedVisCube();
        }
        if(doFloat)
          vb.floatDataCube();

        // The flags and weights are already loaded by this point, UNLESS the
        // row flag was True for all the rows.  Make sure they're loaded, or
        // they could end up with the wrong shape.
        vb.flagCube();
        // if(viIn.existsWeightSpectrum())
        //   vb.weightSpectrum();
        // vb.weightMat();
      
        vb.channelAve(chanAveBounds[viIn.spectralWindow()]);

        if(nCmplx > 0){
          if(vb.flagCube().shape() !=
             vb.dataCube(cmplxColLabels[0]).shape())
            throw(AipsError("Shape error after channel averaging!"));
        }
        else if(doFloat){
          if(vb.flagCube().shape() != vb.floatDataCube().shape())
            throw(AipsError("Shape error after channel averaging!"));
        }
        // else  we aren't doing anything, it seems.

        // Write the output.
        for(unsigned int colind = 0; colind < nCmplx; ++colind){
          if(cmplxColLabels[colind] == MS::DATA)
            viOut.setVis(vb.visCube(), VisibilityIterator::Observed);
          else if(cmplxColLabels[colind] == MS::MODEL_DATA)
            viOut.setVis(vb.modelVisCube(),
                         writeToData ? VisibilityIterator::Observed :
                                       VisibilityIterator::Model);
          else if(cmplxColLabels[colind] == MS::CORRECTED_DATA)
            viOut.setVis(vb.correctedVisCube(),
                         writeToData ? VisibilityIterator::Observed :
                                       VisibilityIterator::Corrected);
        }
        //if(doFloat)
        //  viOut.setFloatData(vb.floatDataCube());    TBD!
        viOut.setFlag(vb.flagCube());
        viOut.setWeightMat(vb.weightMat());
        viOut.setSigmaMat(vb.sigmaMat());
        if(doSpWeight)
          viOut.setWeightSpectrum(vb.weightSpectrum());
      
        rowsdone += rowsnow;
      }
    }
    meter.update(rowsdone);
  }   // End of for(viIn.originChunks(); viIn.moreChunks(); viIn.nextChunk())
  os << LogIO::NORMAL << "Data binned." << LogIO::POST;

  //const ColumnDescSet& cds = mssel_p.tableDesc().columnDescSet();
  //const ColumnDesc& cdesc = cds[MS::columnName(MS::DATA)];
  //ROTiledStManAccessor tacc(mssel_p, cdesc.dataManagerGroup());
  //tacc.showCacheStatistics(cerr);  // A 99.x% hit rate is good.  0% is bad.

  return true;
}

// Sets mapper to the distinct values of mscol, in increasing order.
// A static method that is used by SubMS, but doesn't necessarily have to go
// with it.  It may belong in something more MSColumnsish.
void SubMS::make_map(const Vector<int>& mscol, Vector<int>& mapper)
{
  std::set<int> valSet;
  
  for(int i = mscol.nelements(); i--;)  // Strange, but slightly more
    valSet.insert(mscol[i]);            // efficient than going forward.
  mapper.resize(valSet.size());

  unsigned int remaval = 0;
  for(std::set<int>::const_iterator vs_iter = valSet.begin();
      vs_iter != valSet.end(); ++vs_iter){
    mapper[remaval] = *vs_iter;
    ++remaval;
  }
}

// Sets mapper to to a map from the distinct values of mscol, in increasing
// order, to 0, 1, 2, ..., mapper.size() - 1.
// A static method that is used by SubMS, but doesn't necessarily have to go
// with it.  It may belong in something more MSColumnsish.
void SubMS::make_map(const ScalarColumn<int>& mscol,
		     std::map<int, int>& mapper)
{
  std::set<int> valSet;
  
  for(int i = mscol.nrow(); i--;)  // Strange, but slightly more
    valSet.insert(mscol(i));       // efficient than going forward.

  unsigned int remaval = 0;
  for(std::set<int>::const_iterator vs_iter = valSet.begin();
      vs_iter != valSet.end(); ++vs_iter){
    mapper[*vs_iter] = remaval;
    ++remaval;
  }
}

void SubMS::remap(Vector<int>& col, const Vector<int>& mapper)
{
  for(int row = col.nelements(); row--;)
    col[row] = mapper[col[row]];
}

void SubMS::remap(Vector<int>& col, const std::map<int, int>& mapper)
{
  for(int row = col.nelements(); row--;)
    col[row] = mapper.find(col[row])->second;
}

// Returns rv s.t. mapper[rv] == ov, assuming that mapper[i + 1] >= mapper[i]
// for 0 <= i < mapper.nelements() - 1.
// i can be supplied as the first guess.
unsigned int SubMS::remapped(const int ov, const Vector<int>& mapper, unsigned int i=0)
{
  unsigned int nvals = mapper.nelements();
  unsigned int nvalsm1 = nvals - 1;

  if(i >= nvals)	// Second guess the guess.
    i = nvals >> 1;
  
  // Do a widening search for the brackets, since i is probably close to the
  // answer.
  if(mapper[i] == ov)
    return i;
  
  unsigned int inc = 1;
  unsigned int lb = i;
  unsigned int ub;
  if(ov > mapper[lb]){	// Hunt up.
    if(lb == nvalsm1)
      return lb;
    ub = lb + 1;
    while(ov >= mapper[ub]){
      lb = ub;
      inc += inc;
      ub = lb + inc;
      if(ub > nvalsm1){
	ub = nvals;
	break;
      }
    }
  }
  else{			// Hunt down.
    ub = lb;
    --lb;
    while(ov < mapper[lb]){
      ub = lb;
      inc += inc;
      if(inc >= ub){
	lb = 0;
	break;
      }
      else
	lb = ub - inc;
    }
  }
        
  i = lb + ((ub - lb) >> 1);			// (lb + ub) / 2 might overflow. 
  while(mapper[i] != ov && ub - lb > 1){
    if(mapper[i] < ov)
      lb = i;
    else
      ub = i;
    i = lb + ((ub - lb) >> 1);
  }
  return i;  
}

unsigned int SubMS::fillAntIndexer(const ROMSColumns *msc, Vector<int>& antIndexer)
{
  const Vector<int>& ant1 = msc->antenna1().getColumn();
  const Vector<int>& ant2 = msc->antenna2().getColumn();

  std::set<int> ants;
  for(int i = ant1.nelements(); i--;){   // Strange, but slightly more
    ants.insert(ant1[i]);	         // efficient than going forward.
    ants.insert(ant2[i]);
  }
  unsigned int nant = ants.size();
  
  Vector<int> selAnt(nant);
  int remaval = 0;
  for(std::set<int>::const_iterator ant_iter = ants.begin();
      ant_iter != ants.end(); ++ant_iter){
    selAnt[remaval] = *ant_iter;
    ++remaval;
  }
    
  antIndexer.resize(max(selAnt) + 1);
  antIndexer = -1;
  for(unsigned int j = 0; j < nant; ++j)
    antIndexer[selAnt[j]] = static_cast<int>(j);
  return nant;
}

const ArrayColumn<Complex>& SubMS::right_column(const ROMSColumns *msclala,
                                                const MS::PredefinedColumns col)
{
  if(col == MS::DATA)
    return msclala->data();
  else if(col == MS::MODEL_DATA)
    return msclala->modelData();
  //  else if(col == MS::FLOAT_DATA) // Not complex.
  //  return msclala->floatData();
  else if(col == MS::LAG_DATA)
    return msclala->lagData();
  else                                // The honored-by-time-if-nothing-else
    return msclala->correctedData();  // default.
}

ArrayColumn<Complex>& SubMS::right_column(MSColumns *msclala,
					  const MS::PredefinedColumns col,
					  const bool writeToDataCol)
{
  if(writeToDataCol || col == MS::DATA)
    return msclala->data();
  else if(col == MS::MODEL_DATA)
    return msclala->modelData();
  //  else if(col == MS::FLOAT_DATA) // Not complex.
  //  return msclala->floatData();
  else if(col == MS::LAG_DATA)
    return msclala->lagData();
  else                                // The honored-by-time-if-nothing-else
    return msclala->correctedData();  // default.
}

bool SubMS::sepFloat(const Vector<MS::PredefinedColumns>& anyDataCols,
                     Vector<MS::PredefinedColumns>& complexDataCols)
{
  // Determine whether FLOAT_DATA is in anyDataCols[], and fill
  // complexDataCols[] with the Complex members of anyDataCols[].
  bool doFloat = false;
  unsigned int ntok = anyDataCols.nelements();

  complexDataCols.resize(ntok);
  unsigned int j = 0;
  for(unsigned int i = 0; i < ntok; ++i){
    if(anyDataCols[i] != MS::FLOAT_DATA){
      complexDataCols[j] = anyDataCols[i];
      ++j;
    }
    else
      doFloat = true;
  }
  if(doFloat)
    complexDataCols.resize(j, true);
  return doFloat;
}

bool SubMS::doTimeAver(const Vector<MS::PredefinedColumns>& dataColNames)
{
  LogIO os(LogOrigin("SubMS", "doTimeAver()"));

  //No channel averaging with time averaging ... it's better this way, but
  //maybe that should be revisited with VisibilityIterator.
  if(chanStep_p[0] > 1){
    throw(AipsError("Simultaneous time and channel averaging is not handled."));
    return false;
  }

  if(stateRemapper_p.size() < 1)
    make_map(mscIn_p->stateId(), stateRemapper_p);

  Vector<MS::PredefinedColumns> cmplxColLabels;
  const bool doFloat = sepFloat(dataColNames, cmplxColLabels);
  const unsigned int nCmplx = cmplxColLabels.nelements();
  if(doFloat && cmplxColLabels.nelements() > 0)           // 2010-12-14
    os << LogIO::WARN
       << "Using VisibilityIterator to average both FLOAT_DATA and another DATA column is extremely experimental."
       << LogIO::POST;

  vector<ArrayColumn<Complex> > outCmplxColsVec(nCmplx);
  ArrayColumn<Complex>* outCmplxCols = &(outCmplxColsVec[0]);
  getDataColMap(outCmplxCols, nCmplx, cmplxColLabels);

  // We may need to watch for chunks (timebins) that should be split because of
  // changes in scan, etc. (CAS-2401).  The old split way would have
  // temporarily shortened timeBin, but vi.setInterval() does not work without
  // calling vi.originChunks(), so that approach does not work with
  // VisibilityIterator.  Instead, get VisibilityIterator's sort (which also
  // controls how the chunks are split) to do the work.

  // Already separated by the chunking.
  //const Bool watch_array(!(combine_p.find("arr") != std::string::npos)); // Pirate talk for "array".

  const bool watch_scan(!(combine_p.find("scan") != std::string::npos));
  const bool watch_state(!(combine_p.find("state") != std::string::npos));
  const bool watch_obs(!(combine_p.find("obs") != std::string::npos));
  unsigned int n_cols_to_watch = 4;     // At least.

  if(watch_scan)
    ++n_cols_to_watch;
  if(watch_state)
    ++n_cols_to_watch;
  if(watch_obs)
    ++n_cols_to_watch;

  Block<int> sort(n_cols_to_watch);
  unsigned int colnum = 1;

  sort[0] = MS::ARRAY_ID;
  if(watch_scan){
    sort[colnum] = MS::SCAN_NUMBER;
    ++colnum;
  }
  if(watch_state){
    sort[colnum] = MS::STATE_ID;
    ++colnum;
  }
  sort[colnum] = MS::FIELD_ID;
  ++colnum;
  sort[colnum] = MS::DATA_DESC_ID;
  ++colnum;
  sort[colnum] = MS::TIME;
  ++colnum;
  if(watch_obs)
    sort[colnum] = MS::OBSERVATION_ID;

  // MSIter tends to produce output INTERVALs that are longer than the
  // requested interval length, by ~0.5 input integrations for a random
  // timeBin_p.  Giving it timeBin_p - 0.5 * interval[0] removes the bias and
  // brings it almost in line with binTimes() (which uses -0.5 *
  // interval[bin_start]).
  ROVisibilityIterator vi(mssel_p, sort, timeBin_p - 0.5 * mscIn_p->interval()(0));
  //vi.slurp();
  //cerr << "Finished slurping." << endl;

  // Apply selection
  for(unsigned int spwind = 0; spwind < spw_p.nelements(); ++spwind)
    vi.selectChannel(1, chanStart_p[spwind], nchan_p[spwind],
                     chanStep_p[spwind], spw_p[spwind]);
  //vi.selectChannel(chanSlices_p);     // ROVisIterator
  //vi.selectCorrelation(corrSlices_p);

  const bool doSpWeight = vi.existsWeightSpectrum();

  Vector<int> spwindex(max(spw_p) + 1);
  spwindex.set(-1);
  for(unsigned int k = 0; k < spw_p.nelements(); ++k)
    spwindex[spw_p[k]] = k;
    
  std::map<int, int> procMapper;
  make_map(mscIn_p->processorId(), procMapper); // Chunkize?

  // Vector<Int> inObs;            // mscIn_p->observationId()
  std::map<int, int> obsMapper;
  make_map(mscIn_p->observationId(), obsMapper); // Chunkize?

  //os << LogIO::NORMAL2 << "outNrow = " << msOut_p.nrow() << LogIO::POST;

  // All of this ddid/spw confusion really needs cleaning up.
  // a map from input to output
  // DATA_DESC_ID.  (ddidmap[input_ddid] = output_ddid.  Setting ddidmap to -1
  // for unselected ddids will help make it obvious if unexpected ddids sneak
  // through.)  Vector<Int> ddidmap(oldDDSpwMatch_p.nelements());
  // ddidmap.set(-1);
  // for(uInt i = 0; i < ddidmap.nelements(); ++i){
  //   Int oldspwid = oldDDSpwMatch_p[i];

  //   if(oldspwid > -1 && oldspwid < spwRelabel_p.nelements())
  //     ddidmap[i] = spwRelabel_p[oldspwid];
  // }

  unsigned int rowsdone = 0;    // Output rows, used for the RefRows.

  unsigned int ninrows = mssel_p.nrow();
  ProgressMeter meter(0.0, ninrows * 1.0, "split", "rows averaged", "", "",
		      true, 1);
  unsigned int inrowsdone = 0;  // only for the meter.

  VisChunkAverager vca(dataColNames, doSpWeight);

  // Iterate through the chunks.  A timebin will have multiple chunks if it has
  // > 1 arrays, fields, or ddids.
  for(vi.originChunks(); vi.moreChunks(); vi.nextChunk()){
    vca.reset();        // Should be done at the start of each chunk.

    inrowsdone += vi.nRowChunk();

    // Fill and time average vi's current chunk.
    VisBuffer& avb(vca.average(vi));
    unsigned int rowsnow = avb.nRow();

    if(rowsnow > 0){
      RefRows rowstoadd(rowsdone, rowsdone + rowsnow - 1);

      // msOut_p.addRow(rowsnow, True);
      msOut_p.addRow(rowsnow);            // Try it without initialization.
        
      //    relabelIDs();

      // avb.freqAveCubes();  // Watch out, weight must currently be handled separately.

      // // Fill in the nonaveraging values from slotv0.
      // // In general, _IDs which are row numbers in a subtable must be
      // // remapped, and those which are not probably shouldn't be.
      if(antennaSel_p){
        remap(avb.antenna1(), antIndexer_p);
        remap(avb.antenna2(), antIndexer_p);
      }
      msc_p->antenna1().putColumnCells(rowstoadd, avb.antenna1());
      msc_p->antenna2().putColumnCells(rowstoadd, avb.antenna2());

      Vector<int> arrID(rowsnow);
      arrID.set(avb.arrayId());                              // Don't remap!
      msc_p->arrayId().putColumnCells(rowstoadd, arrID);

      // outCmplxCols determines whether the input column is output to DATA or not.
      for(unsigned int datacol = 0; datacol < nCmplx; ++datacol){
        if(dataColNames[datacol] == MS::DATA)
          outCmplxCols[datacol].putColumnCells(rowstoadd, avb.visCube());
        else if(dataColNames[datacol] == MS::MODEL_DATA)
          outCmplxCols[datacol].putColumnCells(rowstoadd, avb.modelVisCube());
        else if(dataColNames[datacol] == MS::CORRECTED_DATA)
          outCmplxCols[datacol].putColumnCells(rowstoadd, avb.correctedVisCube());
      }
      if(doFloat)
        msc_p->floatData().putColumnCells(rowstoadd, avb.floatDataCube());

      // remap() with a constant value.
      Vector<int> ddID(rowsnow);
      ddID.set(spwRelabel_p[oldDDSpwMatch_p[avb.dataDescriptionId()]]);
      msc_p->dataDescId().putColumnCells(rowstoadd, ddID);

      msc_p->exposure().putColumnCells(rowstoadd, avb.exposure());
      msc_p->feed1().putColumnCells(rowstoadd, avb.feed1());
      msc_p->feed2().putColumnCells(rowstoadd, avb.feed2());

      Vector<int> fieldID(rowsnow);
      fieldID.set(fieldRelabel_p[avb.fieldId()]);
      msc_p->fieldId().putColumnCells(rowstoadd, fieldID);

      msc_p->flagRow().putColumnCells(rowstoadd, avb.flagRow()); 
      msc_p->flag().putColumnCells(rowstoadd, avb.flagCube());
      msc_p->interval().putColumnCells(rowstoadd, avb.timeInterval());

      remap(avb.observationId(), obsMapper);
      msc_p->observationId().putColumnCells(rowstoadd, avb.observationId());

      remap(avb.processorId(), procMapper);
      msc_p->processorId().putColumnCells(rowstoadd, avb.processorId());

      msc_p->scanNumber().putColumnCells(rowstoadd, avb.scan());	// Don't remap!
      msc_p->sigma().putColumnCells(rowstoadd, avb.sigmaMat());

      remap(avb.stateId(), stateRemapper_p);
      msc_p->stateId().putColumnCells(rowstoadd, avb.stateId());

      msc_p->time().putColumnCells(rowstoadd, avb.time());
      msc_p->timeCentroid().putColumnCells(rowstoadd, avb.timeCentroid());
      msc_p->uvw().putColumnCells(rowstoadd, avb.uvwMat());
      msc_p->weight().putColumnCells(rowstoadd, avb.weightMat());
      if(doSpWeight)
        msc_p->weightSpectrum().putColumnCells(rowstoadd, avb.weightSpectrum());
      
      rowsdone += rowsnow;
    }
    meter.update(inrowsdone);
  }   // End of for(vi.originChunks(); vi.moreChunks(); vi.nextChunk())
  os << LogIO::NORMAL << "Data binned." << LogIO::POST;

  //const ColumnDescSet& cds = mssel_p.tableDesc().columnDescSet();
  //const ColumnDesc& cdesc = cds[MS::columnName(MS::DATA)];
  //ROTiledStManAccessor tacc(mssel_p, cdesc.dataManagerGroup());
  //tacc.showCacheStatistics(cerr);  // A 99.x% hit rate is good.  0% is bad.

  if(rowsdone < 1){
    os << LogIO::WARN
       << "No rows were written.  Is all the selected input flagged?"
       << LogIO::POST;
    return false;
  }
  return true;
}

// This should become the default soon (with a name change).
bool SubMS::doTimeAverVisIterator(const Vector<MS::PredefinedColumns>& dataColNames)
{
  LogIO os(LogOrigin("SubMS", "doTimeAverVisIterator()"));

  //No channel averaging with time averaging ... it's better this way, but
  //maybe that should be revisited with VisibilityIterator.
  if(chanStep_p[0] > 1){
    throw(AipsError("Simultaneous time and channel averaging is not handled."));
    return false;
  }

  if(stateRemapper_p.size() < 1)
    make_map(mscIn_p->stateId(), stateRemapper_p);

  Vector<MS::PredefinedColumns> cmplxColLabels;
  const bool doFloat = sepFloat(dataColNames, cmplxColLabels);
  const unsigned int nCmplx = cmplxColLabels.nelements();
  if(doFloat && nCmplx > 0)                             // 2010-12-14
    os << LogIO::WARN
       << "Using VisIterator to average both FLOAT_DATA and another DATA column is extremely experimental."
       << LogIO::POST;

  vector<ArrayColumn<Complex> > outCmplxColsVec(nCmplx);
  ArrayColumn<Complex>* outCmplxCols = &(outCmplxColsVec[0]);
  getDataColMap(outCmplxCols, nCmplx, cmplxColLabels);

  // We may need to watch for chunks (timebins) that should be split because of
  // changes in scan, etc. (CAS-2401).  The old split way would have
  // temporarily shortened timeBin, but vi.setInterval() does not work without
  // calling vi.originChunks(), so that approach does not work with VisIterator.
  // Instead, get VisIterator's sort (which also controls how the chunks are split)
  // to do the work.

  // Already separated by the chunking.
  //const Bool watch_array(!(combine_p.find("arr") != std::string::npos)); // Pirate talk for "array".

  const bool watch_scan(!(combine_p.find("scan") != std::string::npos));
  const bool watch_state(!(combine_p.find("state") != std::string::npos));
  const bool watch_obs(!(combine_p.find("obs") != std::string::npos));
  unsigned int n_cols_to_watch = 4;     // At least.

  if(watch_scan)
    ++n_cols_to_watch;
  if(watch_state)
    ++n_cols_to_watch;
  if(watch_obs)
    ++n_cols_to_watch;

  Block<int> sort(n_cols_to_watch);
  unsigned int colnum = 1;

  sort[0] = MS::ARRAY_ID;
  if(watch_scan){
    sort[colnum] = MS::SCAN_NUMBER;
    ++colnum;
  }
  if(watch_state){
    sort[colnum] = MS::STATE_ID;
    ++colnum;
  }
  sort[colnum] = MS::FIELD_ID;
  ++colnum;
  sort[colnum] = MS::DATA_DESC_ID;
  ++colnum;
  sort[colnum] = MS::TIME;
  ++colnum;  
  if(watch_obs)
    sort[colnum] = MS::OBSERVATION_ID;

  // MSIter tends to produce output INTERVALs that are longer than the
  // requested interval length, by ~0.5 input integrations for a random
  // timeBin_p.  Giving it timeBin_p - 0.5 * interval[0] removes the bias and
  // brings it almost in line with binTimes() (which uses -0.5 *
  // interval[bin_start]).
  ROVisIterator vi(mssel_p, sort, timeBin_p - 0.5 * mscIn_p->interval()(0));
  
  // Apply selection
  vi.selectChannel(chanSlices_p);     // ROVisIterator
  vi.selectCorrelation(corrSlices_p);

  const bool doSpWeight = vi.existsWeightSpectrum();

  Vector<int> spwindex(max(spw_p) + 1);
  spwindex.set(-1);
  for(unsigned int k = 0; k < spw_p.nelements(); ++k)
    spwindex[spw_p[k]] = k;
    
  std::map<int, int> procMapper;
  make_map(mscIn_p->processorId(), procMapper); // Chunkize?

  // Vector<Int> inObs;            // mscIn_p->observationId()
  std::map<int, int> obsMapper;
  make_map(mscIn_p->observationId(), obsMapper); // Chunkize?

  //os << LogIO::NORMAL2 << "outNrow = " << msOut_p.nrow() << LogIO::POST;

  // All of this ddid/spw confusion really needs cleaning up.
  // a map from input to output
  // DATA_DESC_ID.  (ddidmap[input_ddid] = output_ddid.  Setting ddidmap to -1
  // for unselected ddids will help make it obvious if unexpected ddids sneak
  // through.)  Vector<Int> ddidmap(oldDDSpwMatch_p.nelements());
  // ddidmap.set(-1);
  // for(uInt i = 0; i < ddidmap.nelements(); ++i){
  //   Int oldspwid = oldDDSpwMatch_p[i];

  //   if(oldspwid > -1 && oldspwid < spwRelabel_p.nelements())
  //     ddidmap[i] = spwRelabel_p[oldspwid];
  // }

  unsigned int rowsdone = 0;    // Output rows, used for the RefRows.

  unsigned int ninrows = mssel_p.nrow();
  ProgressMeter meter(0.0, ninrows * 1.0, "split", "rows averaged", "", "",
		      true, 1);
  unsigned int inrowsdone = 0;  // only for the meter.

  VisChunkAverager vca(dataColNames, doSpWeight);

  // Iterate through the chunks.  A timebin will have multiple chunks if it has
  // > 1 arrays, fields, or ddids.
  for(vi.originChunks(); vi.moreChunks(); vi.nextChunk()){
    vca.reset();        // Should be done at the start of each chunk.

    inrowsdone += vi.nRowChunk();

    // Fill and time average vi's current chunk.
    VisBuffer& avb(vca.average(vi));
    unsigned int rowsnow = avb.nRow();

    if(rowsnow > 0){
      RefRows rowstoadd(rowsdone, rowsdone + rowsnow - 1);

      // msOut_p.addRow(rowsnow, True);
      msOut_p.addRow(rowsnow);            // Try it without initialization.
        
      //    relabelIDs();

      // avb.freqAveCubes();  // Watch out, weight must currently be handled separately.

      // // Fill in the nonaveraging values from slotv0.
      // // In general, _IDs which are row numbers in a subtable must be
      // // remapped, and those which are not probably shouldn't be.
      if(antennaSel_p){
        remap(avb.antenna1(), antIndexer_p);
        remap(avb.antenna2(), antIndexer_p);
      }
      msc_p->antenna1().putColumnCells(rowstoadd, avb.antenna1());
      msc_p->antenna2().putColumnCells(rowstoadd, avb.antenna2());

      Vector<int> arrID(rowsnow);
      arrID.set(avb.arrayId());                              // Don't remap!
      msc_p->arrayId().putColumnCells(rowstoadd, arrID);

      // outCmplxCols determines whether the input column is output to DATA or not.
      for(unsigned int datacol = 0; datacol < nCmplx; ++datacol){
        if(dataColNames[datacol] == MS::DATA)
          outCmplxCols[datacol].putColumnCells(rowstoadd, avb.visCube());
        else if(dataColNames[datacol] == MS::MODEL_DATA)
          outCmplxCols[datacol].putColumnCells(rowstoadd, avb.modelVisCube());
        else if(dataColNames[datacol] == MS::CORRECTED_DATA)
          outCmplxCols[datacol].putColumnCells(rowstoadd, avb.correctedVisCube());
      }
      if(doFloat)
        msc_p->floatData().putColumnCells(rowstoadd, avb.floatDataCube());

      // remap() with a constant value.
      Vector<int> ddID(rowsnow);
      ddID.set(spwRelabel_p[oldDDSpwMatch_p[avb.dataDescriptionId()]]);
      msc_p->dataDescId().putColumnCells(rowstoadd, ddID);

      msc_p->exposure().putColumnCells(rowstoadd, avb.exposure());
      msc_p->feed1().putColumnCells(rowstoadd, avb.feed1());
      msc_p->feed2().putColumnCells(rowstoadd, avb.feed2());

      Vector<int> fieldID(rowsnow);
      fieldID.set(fieldRelabel_p[avb.fieldId()]);
      msc_p->fieldId().putColumnCells(rowstoadd, fieldID);

      msc_p->flagRow().putColumnCells(rowstoadd, avb.flagRow()); 
      msc_p->flag().putColumnCells(rowstoadd, avb.flagCube());
      msc_p->interval().putColumnCells(rowstoadd, avb.timeInterval());

      remap(avb.observationId(), obsMapper);
      msc_p->observationId().putColumnCells(rowstoadd, avb.observationId());

      remap(avb.processorId(), procMapper);
      msc_p->processorId().putColumnCells(rowstoadd, avb.processorId());

      msc_p->scanNumber().putColumnCells(rowstoadd, avb.scan());	// Don't remap!
      msc_p->sigma().putColumnCells(rowstoadd, avb.sigmaMat());

      remap(avb.stateId(), stateRemapper_p);
      msc_p->stateId().putColumnCells(rowstoadd, avb.stateId());

      msc_p->time().putColumnCells(rowstoadd, avb.time());
      msc_p->timeCentroid().putColumnCells(rowstoadd, avb.timeCentroid());
      msc_p->uvw().putColumnCells(rowstoadd, avb.uvwMat());
      msc_p->weight().putColumnCells(rowstoadd, avb.weightMat());
      if(doSpWeight)
        msc_p->weightSpectrum().putColumnCells(rowstoadd, avb.weightSpectrum());
      
      rowsdone += rowsnow;
    }
    meter.update(inrowsdone);
  }   // End of for(vi.originChunks(); vi.moreChunks(); vi.nextChunk())
  os << LogIO::NORMAL << "Data binned." << LogIO::POST;

  if(rowsdone < 1){
    os << LogIO::WARN
       << "No rows were written.  Is all the selected input flagged?"
       << LogIO::POST;
    return false;
  }
  return true;
}

void SubMS::getDataColMap(ArrayColumn<Complex>* mapper, unsigned int ntok,
                          const Vector<MS::PredefinedColumns>& colEnums)
{
  // Set up a map from dataColumn indices to ArrayColumns in the output.
  // mapper has to be a pointer (gasp!), not a Vector, because
  // Vector<ArrayColumn<Complex> > mapper(ntok) would implicitly call
  // .resize(), which uses =, which is banned for ArrayColumn.

  if(mustConvertToData(ntok, colEnums)){
    mapper[0].reference(msc_p->data());
  }
  else{
    for(unsigned int i = 0; i < ntok; ++i){
      if(colEnums[i] == MS::CORRECTED_DATA)
        mapper[i].reference(msc_p->correctedData());
      else if(colEnums[i] == MS::MODEL_DATA)
        mapper[i].reference(msc_p->modelData());
      else if(colEnums[i] == MS::LAG_DATA)
        mapper[i].reference(msc_p->lagData());
      else                                  // The output default !=
        mapper[i].reference(msc_p->data()); // the input default.
    }
  }
}

inline bool SubMS::areDataShapesConstant()
{
  return allSame(inNumChan_p) && allSame(nchan_p) && allSame(inNumCorr_p) && allSame(ncorr_p);
}

  bool isAllColumns(const Vector<MS::PredefinedColumns>& colNames)
  {
    bool dCol=false, mCol=false, cCol=false;
    for(unsigned int i=0;i<colNames.nelements();i++)
      {
	if (colNames[i] == MS::DATA)                dCol=true;
	else if (colNames[i] == MS::MODEL_DATA)     mCol=true;
	else if (colNames[i] == MS::CORRECTED_DATA) cCol=true;
        // else turn off all?
      }
    return (dCol && mCol && cCol);
  }

} //#End casa namespace
