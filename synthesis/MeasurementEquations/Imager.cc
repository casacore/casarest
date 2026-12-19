//# Imager.cc: Implementation of Imager.h
//# Copyright (C) 1997-2008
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
//# $Id$

#include <casacore/casa/Exceptions/Error.h>
#include <numbers>
#include <casacore/casa/BasicSL/String.h>
#include <string>
#include <casacore/casa/iostream.h>
#include <synthesis/MeasurementEquations/Imager.h>
#include <synthesis/MeasurementComponents/EPJones.h>

#include <casacore/ms/MeasurementSets/MSHistoryHandler.h>

#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/ArrayLogical.h>

#include <casacore/casa/Logging.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogMessage.h>

#include <casacore/casa/OS/DirectoryIterator.h>
#include <casacore/casa/OS/File.h>
#include <casacore/casa/OS/Path.h>

#include <casacore/casa/OS/HostInfo.h>
#include <casacore/tables/Tables/RefRows.h>
#include <casacore/tables/Tables/Table.h>
#include <casacore/tables/Tables/TableUtil.h>
#include <casacore/tables/Tables/SetupNewTab.h>
#include <casacore/tables/TaQL/TableParse.h>
#include <casacore/tables/Tables/TableRecord.h>
#include <casacore/tables/Tables/TableDesc.h>
#include <casacore/tables/Tables/TableLock.h>
#include <casacore/tables/TaQL/ExprNode.h>

#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/Utilities/CompositeNumber.h>

#include <casacore/casa/BasicSL/Constants.h>

#include <casacore/casa/Logging/LogSink.h>
#include <casacore/casa/Logging/LogMessage.h>

#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/Slice.h>
//#include <casacore/images/Images/ImageAnalysis.h>
#include <casacore/images/Images/ImageExpr.h>
#include <synthesis/Images/ImagePolarimetry.h>
#include <synthesis/MeasurementEquations/ClarkCleanProgress.h>
#if defined(casacore)
#include <casacore/lattices/LatticeMath/LatticeCleanProgress.h>
#else
#include <casacore/lattices/LatticeMath/LatticeCleanProgress.h>
#endif
#include <msvis/MSVis/VisSet.h>
#include <msvis/MSVis/VisSetUtil.h>
#include <msvis/MSVis/VisImagingWeight.h>
#include <msvis/MSVis/VisibilityIteratorAsync.h>
#include <msvis/MSVis/VisBufferAsync.h>

// Disabling Imager::correct() (gmoellen 06Nov20)
//#include <synthesis/MeasurementComponents/TimeVarVisJones.h>

#include <casacore/measures/Measures/Stokes.h>
#include <casacore/casa/Quanta/UnitMap.h>
#include <casacore/casa/Quanta/UnitVal.h>
#include <casacore/casa/Quanta/MVAngle.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/Measures/MPosition.h>
#include <casacore/casa/Quanta/MVEpoch.h>
#include <casacore/casa/Quanta/MVTime.h>
#include <casacore/measures/Measures/MEpoch.h>
#include <casacore/measures/Measures/MeasTable.h>

#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/ms/MeasurementSets/MSColumns.h>
#if defined(casacore)
#include <casacore/ms/MSSel/MSSelection.h>
#include <casacore/ms/MSSel/MSDataDescIndex.h>
#include <casacore/ms/MSSel/MSSourceIndex.h>
#include <casacore/ms/MSOper/MSSummary.h>
#else
#include <casacore/ms/MSSel/MSSelection.h>
#include <casacore/ms/MSSel/MSDataDescIndex.h>
#include <casacore/ms/MSSel/MSSourceIndex.h>
#include <casacore/ms/MSOper/MSSummary.h>
#endif
#include <casacore/ms/MeasurementSets/MSDopplerUtil.h>
#include <synthesis/MeasurementEquations/CubeSkyEquation.h>
// Disabling Imager::correct() (gmoellen 06Nov20)
//#include <synthesis/MeasurementEquations/VisEquation.h>
#include <synthesis/MeasurementComponents/ImageSkyModel.h>
#include <synthesis/MeasurementComponents/CEMemImageSkyModel.h>
#include <synthesis/MeasurementComponents/MFCEMemImageSkyModel.h>
#include <synthesis/MeasurementComponents/MFCleanImageSkyModel.h>
#include <synthesis/MeasurementComponents/CSCleanImageSkyModel.h>
#include <synthesis/MeasurementComponents/MFMSCleanImageSkyModel.h>
#include <synthesis/MeasurementComponents/HogbomCleanImageSkyModel.h>
#include <synthesis/MeasurementComponents/MSCleanImageSkyModel.h>
#include <synthesis/MeasurementComponents/NNLSImageSkyModel.h>
#include <synthesis/MeasurementComponents/WBCleanImageSkyModel.h>
#include <synthesis/MeasurementComponents/GridBoth.h>
#include <synthesis/MeasurementComponents/MosaicFT.h>
#include <synthesis/MeasurementComponents/WProjectFT.h>
#include <synthesis/MeasurementComponents/nPBWProjectFT.h>
#include <synthesis/MeasurementComponents/PBMosaicFT.h>
#include <synthesis/MeasurementComponents/PBMath.h>
#include <synthesis/MeasurementComponents/SimpleComponentFTMachine.h>
#include <synthesis/MeasurementComponents/SimpCompGridMachine.h>
#include <synthesis/MeasurementComponents/VPSkyJones.h>
#include <synthesis/MeasurementComponents/SynthesisError.h>
#include <synthesis/MeasurementComponents/HetArrayConvFunc.h>

#include <synthesis/DataSampling/SynDataSampling.h>
#include <synthesis/DataSampling/SDDataSampling.h>
#include <synthesis/DataSampling/ImageDataSampling.h>
#include <synthesis/DataSampling/PixonProcessor.h>

#include <synthesis/MeasurementEquations/StokesImageUtil.h>
#include <casacore/lattices/Lattices/TiledLineStepper.h> 
#include <casacore/lattices/Lattices/LatticeIterator.h> 
#if defined(casacore)
#include <casacore/lattices/LEL/LatticeExpr.h> 
#include <casacore/lattices/LatticeMath/LatticeFFT.h>
#include <casacore/lattices/LRegions/LattRegionHolder.h>
#include <casacore/lattices/LRegions/LCEllipsoid.h>
#include <casacore/lattices/LRegions/LCRegion.h>
#include <casacore/lattices/LRegions/LCBox.h>
#include <casacore/lattices/LRegions/LCIntersection.h>
#include <casacore/lattices/LRegions/LCUnion.h>
#include <casacore/lattices/LRegions/LCExtension.h>
#else
#include <casacore/lattices/LEL/LatticeExpr.h> 
#include <casacore/lattices/LatticeMath/LatticeFFT.h>
#include <casacore/lattices/LRegions/LattRegionHolder.h>
#include <casacore/lattices/LRegions/LCEllipsoid.h>
#include <casacore/lattices/LRegions/LCRegion.h>
#include <casacore/lattices/LRegions/LCBox.h>
#include <casacore/lattices/LRegions/LCIntersection.h>
#include <casacore/lattices/LRegions/LCUnion.h>
#include <casacore/lattices/LRegions/LCExtension.h>
#endif

#include <casacore/images/Images/ImageRegrid.h>
#include <casacore/images/Regions/ImageRegion.h>
#include <casacore/images/Regions/RegionManager.h>
#include <casacore/images/Regions/WCBox.h>
#include <casacore/images/Regions/WCUnion.h>
#include <casacore/images/Regions/WCIntersection.h>
#include <synthesis/MeasurementComponents/PBMath.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/images/Images/ImageInfo.h>
#include <casacore/images/Images/SubImage.h>
///#include <casacore/images/Images/ImageMetaData.h>
#include <casacore/images/Images/ImageUtilities.h>
#include <casacore/coordinates/Coordinates/CoordinateSystem.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>
#include <casacore/coordinates/Coordinates/SpectralCoordinate.h>
#include <casacore/coordinates/Coordinates/StokesCoordinate.h>
#include <casacore/coordinates/Coordinates/Projection.h>
#include <casacore/coordinates/Coordinates/ObsInfo.h>

#include <components/ComponentModels/ComponentList.h>
#include <components/ComponentModels/ConstantSpectrum.h>
#include <components/ComponentModels/TabularSpectrum.h>
#include <components/ComponentModels/Flux.h>
#include <components/ComponentModels/FluxStandard.h>
#include <components/ComponentModels/PointShape.h>
#include <components/ComponentModels/DiskShape.h>

#ifndef CASA_STANDALONE
# include <casadbus/viewer/ViewerProxy.h>
# include <casadbus/plotserver/PlotServerProxy.h>
# include <casadbus/utilities/BusAccess.h>
# include <casadbus/session/DBusSession.h>
#endif

#include <casacore/casa/OS/HostInfo.h>

#include <components/ComponentModels/ComponentList.h>

#include <casacore/measures/Measures/UVWMachine.h>

#include <casacore/casa/sstream.h>

#include <sys/types.h>
#include <unistd.h>
#include <memory>

using namespace std;


#ifdef PABLO_IO
#include "PabloTrace.h"
#endif


namespace casacore { //# NAMESPACE CASACORE - BEGIN

Imager::Imager() 
  :  msname_p(""), vs_p(0), rvi_p(0), wvi_p(0), ft_p(0), 
     cft_p(0), se_p(0),
     sm_p(0), vp_p(0), gvp_p(0), setimaged_p(false), nullSelect_p(false),
     viewer_p(0), clean_panel_p(0), image_id_p(0), mask_id_p(0), prev_image_id_p(0), prev_mask_id_p(0)
{
  lockCounter_p=0;
  defaults();
};


void Imager::defaults() 
{

#ifdef PABLO_IO
traceEvent(1,"Entering imager::defaults",25);
#endif

  setimaged_p=false;
  nullSelect_p=false;
  nx_p=128; ny_p=128; facets_p=1;
  wprojPlanes_p=1;
  mcellx_p=Quantity(1, "arcsec"); mcelly_p=Quantity(1, "arcsec");
  shiftx_p=Quantity(0.0, "arcsec"); shifty_p=Quantity(0.0, "arcsec");
  distance_p=Quantity(0.0, "m");
  stokes_p="I"; npol_p=1;
  nscales_p=5;
  ntaylor_p=1;
  reffreq_p=0.0;
  scaleMethod_p="nscales";  
  scaleInfoValid_p=false;
  dataMode_p="none";
  imageMode_p="MFS";
  dataNchan_p=0;
  imageNchan_p=0;
  doVP_p=false;
  doDefaultVP_p = true;
  squintType_p = BeamSquint::NONE;
  parAngleInc_p=Quantity(360.,"deg");
  skyPosThreshold_p=Quantity(180.,"deg");
  telescope_p="";
  gridfunction_p="SF";
  doMultiFields_p=false;
  doWideBand_p=false;
  multiFields_p=false;
  // Use half the machine memory as cache. The user can override
  // this via the setoptions function().
  cache_p=(HostInfo::memoryTotal(true)/8)*1024;
  //On 32 bit machines with more than 2G of mem this can become negative
  // overriding it to 2 Gb.
  if(cache_p <=0 )
    cache_p=2000000000/8;
  tile_p=16;
  ftmachine_p="ft";
  wfGridding_p=false;
  padding_p=1.2;
  sdScale_p=1.0;
  sdWeight_p=1.0;
  sdConvSupport_p=-1;

  doShift_p=false;
  spectralwindowids_p.resize(1); 
  spectralwindowids_p=0;
  fieldid_p=0;
  dataspectralwindowids_p.resize(0); 
  datadescids_p.resize(0);
  datafieldids_p.resize(0);
  mImageStart_p=MRadialVelocity(Quantity(0.0, "km/s"), MRadialVelocity::LSRK);
  mImageStep_p=MRadialVelocity(Quantity(0.0, "km/s"), MRadialVelocity::LSRK);
  mDataStart_p=MRadialVelocity(Quantity(0.0, "km/s"), MRadialVelocity::LSRK);
  mDataStep_p=MRadialVelocity(Quantity(0.0, "km/s"), MRadialVelocity::LSRK);
  beamValid_p=false;
  bmaj_p=Quantity(0, "arcsec");
  bmin_p=Quantity(0, "arcsec");
  bpa_p=Quantity(0, "deg");
  images_p.resize(0);
  masks_p.resize(0);
  fluxMasks_p.resize(0);
  residuals_p.resize(0);
  componentList_p=0;

  cyclefactor_p = 1.5;
  cyclespeedup_p =  -1;
  cyclemaxpsffraction_p = 0.8;
  stoplargenegatives_p = 2;
  stoppointmode_p = -1;
  fluxscale_p.resize(0);
  scaleType_p = "NONE";
  minPB_p = 0.1;
  constPB_p = 0.4;
  redoSkyModel_p=true;
  nmodels_p=0;
  useModelCol_p=false;
  freqFrameValid_p=false;
  doTrackSource_p=false;
  freqInterpMethod_p="nearest";
  pointingDirCol_p="DIRECTION";
  logSink_p=LogSink(LogMessage::NORMAL, false);
  imwgt_p=VisImagingWeight();
  smallScaleBias_p=0.6;
  freqFrame_p=MFrequency::LSRK;
  imageTileVol_p=0;
  singlePrec_p=false;
  spwchansels_p.resize();
  flatnoise_p=true;
#ifdef PABLO_IO
  traceEvent(1,"Exiting imager::defaults",24);
#endif

}


Imager::Imager(MeasurementSet& theMS,  bool compress, bool useModel)
  : msname_p(""), vs_p(0), rvi_p(0), wvi_p(0), 
    ft_p(0), cft_p(0), se_p(0),
    sm_p(0), vp_p(0), gvp_p(0), setimaged_p(false), nullSelect_p(false),
    viewer_p(0), clean_panel_p(0), image_id_p(0), mask_id_p(0), prev_image_id_p(0), prev_mask_id_p(0)
{

  lockCounter_p=0;
  LogIO os(LogOrigin("Imager", "Imager(MeasurementSet &theMS)", WHERE));
  defaults();
  if(!open(theMS, compress, useModel)) {
    os << LogIO::SEVERE << "Open of MeasurementSet failed" << LogIO::EXCEPTION;
  };
  latestObsInfo_p=ObsInfo();
}


Imager::Imager(const Imager & other)
  : msname_p(""), vs_p(0), rvi_p(0), wvi_p(0), 
    ft_p(0), cft_p(0), se_p(0),
    sm_p(0), vp_p(0), gvp_p(0), setimaged_p(false),
    nullSelect_p(false), viewer_p(0),
    clean_panel_p(0), image_id_p(0), mask_id_p(0),
    prev_image_id_p(0), prev_mask_id_p(0)
{
  operator=(other);
}

Imager &Imager::operator=(const Imager & other)
{
  if (ms_p != nullptr && this != &other) {
    *ms_p = *(other.ms_p);
  }
  if(this != &other){
    //Equating the table and ms parameters
    antab_p=other.antab_p;
    datadesctab_p=other.datadesctab_p;
    feedtab_p=other.feedtab_p;
    fieldtab_p=other.fieldtab_p;
    obstab_p=other.obstab_p;
    pointingtab_p=other.pointingtab_p;
    poltab_p=other.poltab_p;
    proctab_p=other.proctab_p;
    spwtab_p=other.spwtab_p;
    statetab_p=other.statetab_p;
    latestObsInfo_p=other.latestObsInfo_p;
    parAngleInc_p=other.parAngleInc_p;
    skyPosThreshold_p=other.skyPosThreshold_p;
    doTrackSource_p=other.doTrackSource_p;
    trackDir_p=other.trackDir_p;
    smallScaleBias_p=other.smallScaleBias_p;
    if (mssel_p != nullptr && this != &other) {
      *mssel_p = *(other.mssel_p);
    }
    if (vs_p && this != &other) {
      *vs_p = *(other.vs_p);
    }
    if (wvi_p && this != &other) {
      *wvi_p = *(other.wvi_p);
      rvi_p=wvi_p;
    }
    else if(rvi_p && this != &other){
      *rvi_p = *(other.rvi_p);
      wvi_p=NULL;
    }
    if (ft_p && this != &other) {
      *ft_p = *(other.ft_p);
    }
    if (cft_p && this != &other) {
      *cft_p = *(other.cft_p);
    }
    if (se_p && this != &other) {
      *se_p = *(other.se_p);
    }
    if (sm_p && this != &other) {
      *sm_p = *(other.sm_p);
    }
    if (vp_p && this != &other) {
      *vp_p = *(other.vp_p);
    }
    if (gvp_p && this != &other) {
      *gvp_p = *(other.gvp_p);
    }
    imageTileVol_p=other.imageTileVol_p;
    flatnoise_p=other.flatnoise_p;
  }
  return *this;
}

Imager::~Imager()
{
  try{
    destroySkyEquation();
    this->unlock(); //unlock things if they are in a locked state
    
    //if (mssel_p) {
    //  delete mssel_p;
    // }
    //if (ms_p) {
    //  delete ms_p;
    //}

    if (vs_p) {
      delete vs_p;
    }
    if(rvi_p)
      delete rvi_p;
    rvi_p=wvi_p=0;

    vs_p = 0;
    if (ft_p) {
      delete ft_p;
    }
    
    
    ft_p = 0;
    if (cft_p) {
      delete cft_p;
    }
    cft_p = 0;

#ifndef CASA_STANDALONE
    if ( viewer_p ) {
      // viewer_p->close( clean_panel_p );
      viewer_p->done();
      delete viewer_p;
    }
#endif

  }
  catch (AipsError x){
    std::string mess=x.getMesg();
    //This is a bug for wproject and facet together...
    //somebody is erasing a TempLattice before desturctor.
    //will keep this in place till i figure it out...its benign
    if((mess.find("does not exist") != std::string::npos) && (mess.find("TempLattice") != std::string::npos)){
      const auto latticeStart = mess.find("TempLattice");
      const auto pathStart = mess.find('/');
      const std::string rootpath = pathStart < latticeStart
        ? mess.substr(pathStart, latticeStart - pathStart) : "/";
      const auto pidStart = latticeStart + sizeof("TempLattice") - 1;
      const auto pidEnd = mess.find('_', pidStart);
      const std::string pid = mess.substr(pidStart, pidEnd - pidStart);
      DirectoryIterator dir(rootpath, Regex(Regex::fromPattern("TempLattice"+pid+"*")));
      while(!dir.pastEnd()){
	  Directory ledir(rootpath+"/"+dir.name());
	  ledir.removeRecursive();
	  dir++;
      }
    }
    else{
      // Can't throw exception (in destructor), so just output to cmdline
      std::cout << "Error in Imager destructor: " << x.what() << '\n';
    }
  }


}


bool Imager::open(MeasurementSet& theMs, bool /*compress*/, bool useModelCol)
{

#ifdef PABLO_IO
  traceEvent(1,"Entering Imager::open",21);
#endif

  LogIO os(LogOrigin("Imager", "open()", WHERE));
  
  if (ms_p != nullptr) {
    *ms_p = theMs;
  } else {
    ms_p = std::make_shared<MeasurementSet>(theMs);
    AlwaysAssert(ms_p != nullptr, AipsError);
  }
  

  try {
    this->openSubTables();
    this->lock();
    msname_p = ms_p->tableName();
    
    os << "Opening MeasurementSet " << msname_p << LogIO::POST;

    // Check for DATA or FLOAT_DATA column
    if(!ms_p->tableDesc().isColumn("DATA") && 
       !ms_p->tableDesc().isColumn("FLOAT_DATA")) {
      ms_p->unlock();
      //delete ms_p; 
      ms_p=0;
      os << LogIO::SEVERE
	 << "Missing DATA or FLOAT_DATA column: imager cannot be run"
	 << LogIO::EXCEPTION;
      return false;
    }
    
    (!ms_p->tableDesc().isColumn("CORRECTED_DATA")); // if no side effect then delete this statement?
    
    /*if(vs_p) {
      delete vs_p; vs_p=0;
    }
    */
    if(rvi_p){
      delete rvi_p;
      rvi_p=0;
      wvi_p=0;
    }
    
    // Now open the selected MeasurementSet to be initially the
    // same as the original MeasurementSet

    mssel_p = std::make_shared<MeasurementSet>(*ms_p);
    useModelCol_p=useModelCol;
    
    // Now create the VisSet
    this->makeVisSet(*mssel_p);
    AlwaysAssert(rvi_p, AipsError);
    
    // Polarization
    ROMSColumns msc(*mssel_p);
    Vector<std::string> polType=msc.feed().polarizationType()(0);
    if (polType(0)!="X" && polType(0)!="Y" &&
	polType(0)!="R" && polType(0)!="L") {
      this->unlock();
      os << LogIO::SEVERE << "Warning: Unknown stokes types in feed table: "
	 << polType(0) << endl
	 << "Results open to question!" << LogIO::POST;
    }

    this->unlock();

#ifdef PABLO_IO
    traceEvent(1,"Exiting Imager::open",21);
#endif

    return true;
  } catch (AipsError x) {
    this->unlock();
    os << LogIO::SEVERE << "Caught Exception: "<< x.getMesg() << LogIO::EXCEPTION;

#ifdef PABLO_IO
    traceEvent(1,"Exiting Imager::open",21);
#endif

    return false;
  } 

#ifdef PABLO_IO
  traceEvent(1,"Exiting Imager::open",21);
#endif

  return true;
}

bool Imager::close()
{
  if(!valid()) return false;
  if (detached()) return true;
  LogIO os(LogOrigin("imager", "close()", WHERE));
  os << LogIO::NORMAL // Loglevel PROGRESS
     << "Closing MeasurementSet and detaching from imager"
     << LogIO::POST;
  this->unlock();
  if(ft_p) delete ft_p; ft_p = 0;
  if(cft_p) delete cft_p; cft_p = 0;
  if(vs_p) delete vs_p; vs_p = 0;
  if(rvi_p) delete rvi_p; 
  rvi_p=0;
  wvi_p=0;
  //if(mssel_p) delete mssel_p; 
  mssel_p = 0;
  //if(ms_p) delete ms_p; 
  ms_p = 0;

  if(se_p) delete se_p; se_p = 0;

  if(vp_p) delete vp_p; vp_p = 0;
  if(gvp_p) delete gvp_p; gvp_p = 0;

  destroySkyEquation();

  return true;
}

std::string Imager::name() const
{
  if (detached()) {
    return "none";
  }
  return msname_p;
}




IPosition Imager::imageshape() const
{
  return IPosition(4, nx_p, ny_p, npol_p, imageNchan_p);
}

bool Imager::summary()
{
  if(!valid()) return false;
  LogOrigin OR("imager", "Imager::summary()", WHERE);
  
  LogIO los(OR);
  
  los << "Logging summary" << LogIO::POST;
  try {
    
    this->lock();
    MSSummary mss(*ms_p);
    mss.list(los, true);
    
    los << endl << state() << LogIO::POST;
    this->unlock();
    return true;
  } catch (AipsError x) {
    this->unlock();
    los << LogIO::SEVERE << "Caught Exception: " << x.getMesg()
	<< LogIO::EXCEPTION;
    return false;
  } 
  
  return true;
}


bool Imager::setimage(const int nx, const int ny,
		      const Quantity& cellx, const Quantity& celly,
		      const std::string& stokes,
		      bool doShift,
		      const MDirection& phaseCenter, 
		      const Quantity& shiftx, const Quantity& shifty,
		      const std::string& mode, const int nchan,
		      const int start, const int step,
		      const MRadialVelocity& mStart, const MRadialVelocity& mStep,
		      const Vector<int>& spectralwindowids,
		      const int fieldid,
		      const int facets,
		      const Quantity& distance)
{



#ifdef PABLO_IO
  traceEvent(1,"Entering Imager::setimage",26);
#endif

  if(!valid())
    {

#ifdef PABLO_IO
      traceEvent(1,"Exiting Imager::setimage",25);
#endif

      return false;
    }

  //Clear the sink 
  logSink_p.clearLocally();
  LogIO os(LogOrigin("imager", "setimage()"), logSink_p);

  os << "nx=" << nx << " ny=" << ny
     << " cellx='" << cellx.getValue() << cellx.getUnit()
     << "' celly='" << celly.getValue() << celly.getUnit()
     << "' stokes=" << stokes << " doShift=" << doShift
     << " shiftx='" << shiftx.getValue() << shiftx.getUnit()
     << "' shifty='" << shifty.getValue() << shifty.getUnit()
     << "' mode=" << mode << " nchan=" << nchan
     << " start=" << start << " step=" << step
     << " spwids=" << spectralwindowids
     << " fieldid=" <<   fieldid << " facets=" << facets
     << " distance='" << distance.getValue() << distance.getUnit() <<"'";
  ostringstream clicom;
  clicom << " phaseCenter='" << phaseCenter;
  clicom << "' mStart='" << mStart << "' mStep='" << mStep << "'";
  os << clicom.str();
  
  try {
    
    this->lock();
    this->writeCommand(os);

    os << LogIO::NORMAL << "Defining image properties" << LogIO::POST; // Loglevel INFO
  
    /**** this check is not really needed here especially for SD imaging
    if(2*Int(nx/2)!=nx) {
      this->unlock();
      os << LogIO::SEVERE << "nx must be even" << LogIO::POST;
      return False;
    }
    if(2*Int(ny/2)!=ny) {
      this->unlock();
      os << LogIO::SEVERE << "ny must be even" << LogIO::POST;
      return False;
    }

    */
    {
      CompositeNumber cn(nx);
      if (! cn.isComposite(nx)) {
	int nxc = (int)cn.nextLargerEven(nx);
	int nnxc = (int)cn.nearestEven(nx);
	if (nxc == nnxc) {
	  os << LogIO::WARN << "nx = " << nx << " is not composite; nx = " 
	     << nxc << " will be more efficient" << LogIO::POST;
	} else {
	  os <<  LogIO::WARN << "nx = " << nx << " is not composite; nx = " 
	     << nxc <<  " or " << nnxc << " will be more efficient for FFTs" << LogIO::POST;
	}
      }
      if (! cn.isComposite(ny)) {
	int nyc = (int)cn.nextLargerEven(ny);
	int nnyc = (int)cn.nearestEven(ny);
	if (nyc == nnyc) {
	  os <<  LogIO::WARN << "ny = " << ny << " is not composite; ny = " 
	     << nyc << " will be more efficient" << LogIO::POST;
	} else {
	  os <<  LogIO::WARN << "ny = " << ny << " is not composite ; ny = " << nyc << 
	      " or " << nnyc << " will be more efficient for FFTs" << LogIO::POST;
	}
	os << LogIO::WARN 
	   << "You may safely ignore this message for single dish imaging" 
	   << LogIO::POST;

      }
      
    }

  
    nx_p=nx;
    ny_p=ny;
    mcellx_p=cellx;
    mcelly_p=celly;
    distance_p=distance;
    stokes_p=stokes;
    imageMode_p=mode;
    casacore::ToUpperCaseInPlace(imageMode_p);
    imageNchan_p=nchan;
    imageStart_p=start;
    imageStep_p=step;
    mImageStart_p=mStart;
    mImageStep_p=mStep;
    spectralwindowids_p.resize(spectralwindowids.nelements());
    spectralwindowids_p=spectralwindowids;
    fieldid_p=fieldid;
    facets_p=facets;
    redoSkyModel_p=true;
    destroySkyEquation();    

     Vector<int> whichStokes = decideNPolPlanes(false);
     if( whichStokes.nelements()==1 && whichStokes[0]==0 )
      {
      this->unlock();
#ifdef PABLO_IO
      traceEvent(1,"Exiting Imager::setimage",25);
#endif
      os << LogIO::SEVERE << "Stokes selection " << stokes_p << " is currently not supported." << LogIO::EXCEPTION;
      return false;
      }

    

    //THIS NEEDS TO GO
    ////this->setImageParam(nx_p, ny_p, npol_p, imageNchan_p);
    nchan_p = imageNchan_p; // check if this is needed.... it's the only non-redundant thing in setImageParam.

    // Now do the shifts
    //    MSColumns msc(*ms_p);

    doShift_p=doShift;
    if(doShift_p) {
      phaseCenter_p=phaseCenter;
    }
    else {

      ROMSFieldColumns msfield(ms_p->field());
      phaseCenter_p=msfield.phaseDirMeas(fieldid_p);
      //    phaseCenter_p=msc.field().phaseDirMeas(fieldid_p);
    }
    
    // Now add the optional shifts
    shiftx_p=shiftx;
    shifty_p=shifty;
    if(shiftx_p.get().getValue()!=0.0||shifty_p.get().getValue()!=0.0) {
      Vector<double> vPhaseCenter(phaseCenter_p.getAngle().getValue());
      if(cos(vPhaseCenter(1))!=0.0) {
	vPhaseCenter(0)+=shiftx_p.get().getValue()/cos(vPhaseCenter(1));
      }
      vPhaseCenter(1)+=shifty_p.get().getValue();
      phaseCenter_p.set(MVDirection(vPhaseCenter));
    }
    
    // Now we have set the image parameters
    setimaged_p=true;
    beamValid_p=false;
    
    this->unlock();

#ifdef PABLO_IO
    traceEvent(1,"Exiting Imager::setimage",25);
#endif

    return true;
  } catch (AipsError x) {
    
    this->unlock();

#ifdef PABLO_IO
    traceEvent(1,"Exiting Imager::setimage",25);
#endif
    os << LogIO::SEVERE << "Caught exception: " << x.getMesg()
       << LogIO::EXCEPTION;
    return false;
  } 

#ifdef PABLO_IO
  traceEvent(1,"Exiting Imager::setimage",25);
#endif

  return true;
}


bool Imager::defineImage(const int nx, const int ny,
			 const Quantity& cellx, const Quantity& celly,
			 const std::string& stokes,
			 const MDirection& phaseCenter, const int fieldid,
			 const std::string& mode, const int nchan,
			 const int start, const int step,
			 const MFrequency& mFreqStart,
			 const MRadialVelocity& mStart, 
			 const Quantity& qStep,
			 const Vector<int>& spectralwindowids,
			 const int facets,
			 const Quantity& restFreq,
                         const MFrequency::Types& mFreqFrame,
			 const Quantity& distance, const bool dotrackDir,
			 const MDirection& trackDir)
{




  //Clear the sink 
  logSink_p.clearLocally();
  LogIO os(LogOrigin("imager", "defineimage()"), logSink_p);


  os << LogIO::NORMAL << "Defining image properties:"; // Loglevel INFO
  os << "nx=" << nx << " ny=" << ny
     << " cellx='" << cellx.getValue() << cellx.getUnit()
     << "' celly='" << celly.getValue() << celly.getUnit()
     << "' stokes=" << stokes 
     << "' mode=" << mode << " nchan=" << nchan
     << " start=" << start << " step=" << step
     << " spwids=" << spectralwindowids
     << " fieldid=" <<   fieldid << " facets=" << facets
     << " frame=" << mFreqFrame 
     << " distance='" << distance.getValue() << distance.getUnit() <<"'";
  os << LogIO::POST;
  ostringstream clicom;
  clicom << " phaseCenter='"  ;
  if(fieldid < 0){
    MVAngle mvRA=phaseCenter.getAngle().getValue()(0);
    MVAngle mvDEC=phaseCenter.getAngle().getValue()(1);
    clicom << mvRA(0.0).string(MVAngle::TIME,8) << ", ";
    clicom << mvDEC(0.0).string(MVAngle::ANGLE_CLEAN,8) << ", ";
  }
  else{
    clicom << "field-" << fieldid<< " "; 
  }
  clicom << "' mStart='" << mStart << "' qStep='" << qStep << "'";
  clicom << "' mFreqStart='" << mFreqStart;
  os << clicom.str();
  os << LogIO::POST;
  
  try {
    
    this->lock();
    this->writeCommand(os);
  
    doTrackSource_p=dotrackDir;
    trackDir_p=trackDir;


    /**** this check is not really needed here especially for SD imaging
    if(2*Int(nx/2)!=nx) {
      this->unlock();
      os << LogIO::SEVERE << "nx must be even" << LogIO::POST;
      return False;
    }
    if(2*Int(ny/2)!=ny) {
      this->unlock();
      os << LogIO::SEVERE << "ny must be even" << LogIO::POST;
      return False;
    }

    */
    {
      CompositeNumber cn(nx);
      if (! cn.isComposite(nx)) {
	int nxc = (int)cn.nextLargerEven(nx);
	int nnxc = (int)cn.nearestEven(nx);
	if (nxc == nnxc) {
	  os << LogIO::POST << "nx = " << nx << " is not composite; nx = " 
	     << nxc << " will be more efficient" << LogIO::POST;
	} else {
	  os <<  LogIO::POST << "nx = " << nx << " is not composite; nx = " 
	     << nxc <<  " or " << nnxc << " will be more efficient" << LogIO::POST;
	}
      }
      if (! cn.isComposite(ny)) {
	int nyc = (int)cn.nextLargerEven(ny);
	int nnyc = (int)cn.nearestEven(ny);
	if (nyc == nnyc) {
	  os <<  LogIO::POST << "ny = " << ny << " is not composite; ny = " 
	     << nyc << " will be more efficient" << LogIO::POST;
	} else {
	  os <<  LogIO::POST << "ny = " << ny << " is not composite; ny = " << nyc << 
	      " or " << nnyc << " will be more efficient" << LogIO::POST;
	}
	os << LogIO::POST
	   << "You may safely ignore this message for single dish imaging" 
	   << LogIO::POST;

      }
      
    }


    if((abs(double(nx)*cellx.getValue("rad")) > std::numbers::pi) || (abs(double(ny)*celly.getValue("rad")) > std::numbers::pi))
      throw(AipsError("Cannot image the extent requested for this image;  more that PI ialong one or both of the axes " ));
    


    nx_p=nx;
    ny_p=ny;
    mcellx_p=cellx;
    mcelly_p=celly;
    distance_p=distance;
    stokes_p=stokes;
    imageMode_p=mode;
    casacore::ToUpperCaseInPlace(imageMode_p);
    imageNchan_p=nchan;
    imageStart_p=start;
    imageStep_p=step;
    if((mode.find("VEL") != std::string::npos)){
      mImageStart_p=mStart;
      mImageStep_p=MRadialVelocity(qStep);
    }
    if((mode.find("FREQ") != std::string::npos)){
      mfImageStart_p=mFreqStart;
      mfImageStep_p=MFrequency(qStep);
    }
    restFreq_p=restFreq;
    freqFrame_p=mFreqFrame;
    spectralwindowids_p.resize(spectralwindowids.nelements());
    spectralwindowids_p=spectralwindowids;
    fieldid_p=fieldid;
    facets_p=facets;
    redoSkyModel_p=true;
    destroySkyEquation();    

    // Now make the derived quantities 
    Vector<int> whichStokes = decideNPolPlanes(false);
    if( whichStokes.nelements()==1 && whichStokes[0]==0 )
      {
      this->unlock();
#ifdef PABLO_IO
      traceEvent(1,"Exiting Imager::defineimage",25);
#endif
      os << LogIO::SEVERE << "Stokes selection " << stokes_p << " is currently not supported." << LogIO::EXCEPTION;
      return false;
      }

    // nchan we need to get rid of one of these variables 
    nchan_p=imageNchan_p;
    
    if(fieldid < 0){      
      doShift_p=true;
      phaseCenter_p=phaseCenter;
    }
    else {
      ROMSFieldColumns msfield(ms_p->field());
      phaseCenter_p=msfield.phaseDirMeas(fieldid_p);
    }
    
    
    // Now we have set the image parameters
    setimaged_p=true;
    beamValid_p=false;
    
    this->unlock();


    return true;
  } catch (AipsError x) {
    this->unlock();
    os << LogIO::SEVERE << "Caught exception: " << x.getMesg()
       << LogIO::EXCEPTION;
    return false;
  } 
  return true;
}


bool Imager::advise(const bool takeAdvice, const float amplitudeLoss,
		    const Quantity& fieldOfView, Quantity& cell,
		    int& pixels, int& facets, MDirection& phaseCenter)
{
  if(!valid()) return false;
  
  LogIO os(LogOrigin("imager", "advise()", WHERE));
  
  try {
    
    os << "Advising image properties" << LogIO::POST;
    
    float maxAbsUV=0.0;
    float maxWtAbsUV=0.0;
    // To determine the number of facets, we need to fit w to
    // a.u + b.v. The misfit from this (i.e. the dispersion 
    // will determine the error beam due to the non-coplanar
    // baselines. We'll do both cases: where the position
    // errors are important and where they are not. We'll use
    // the latter.
    double sumWt = 0.0;

    double sumUU=0.0;
    double sumUV=0.0;
    double sumUW=0.0;
    double sumVV=0.0;
    double sumVW=0.0;
    double sumWW=0.0;

    double sumWtUU=0.0;
    double sumWtUV=0.0;
    double sumWtUW=0.0;
    double sumWtVV=0.0;
    double sumWtVW=0.0;
    double sumWtWW=0.0;

    double sum = 0.0;

    this->lock();
    ROVisIter& vi(*rvi_p);
    VisBuffer vb(vi);
    
    for (vi.originChunks();vi.moreChunks();vi.nextChunk()) {
      for (vi.origin();vi.more();vi++) {
	int nRow=vb.nRow();
	int nChan=vb.nChannel();
	for (int row=0; row<nRow; ++row) {
	  for (int chn=0; chn<nChan; ++chn) {
	    if(!vb.flag()(chn,row)) {
	      float f=vb.frequency()(chn)/C::c;
	      float u=vb.uvw()(row)(0)*f;
	      float v=vb.uvw()(row)(1)*f;
	      float w=vb.uvw()(row)(2)*f;
              double wt=vb.imagingWeight()(chn,row);
	      if(wt>0.0) {
		if(abs(u)>maxWtAbsUV) maxWtAbsUV=abs(u);
		if(abs(v)>maxWtAbsUV) maxWtAbsUV=abs(v);
		sumWt += wt;
                sumWtUU += wt * u * u;
                sumWtUV += wt * u * v;
                sumWtUW += wt * u * w;
                sumWtVV += wt * v * v;
                sumWtVW += wt * v * w;
                sumWtWW += wt * w * w;
	      }
	      sum += 1;
	      if(abs(u)>maxAbsUV) maxAbsUV=abs(u);
	      if(abs(v)>maxAbsUV) maxAbsUV=abs(v);
	      sumUU += u * u;
	      sumUV += u * v;
	      sumUW += u * w;
	      sumVV += v * v;
	      sumVW += v * w;
	      sumWW += w * w;
	    }
	  }
	}
      }
    }
    
    if(sumWt==0.0) {
      os << LogIO::WARN << "Visibility data are not yet weighted: using unweighted values" << LogIO::POST;
      sumWt = sum;
    }
    else {
      sumUU = sumWtUU;
      sumUV = sumWtUV;
      sumUW = sumWtUW;
      sumVV = sumWtVV;
      sumVW = sumWtVW;
      sumWW = sumWtWW;
      maxAbsUV = maxWtAbsUV;
    }

    // First find the cell size
    if(maxAbsUV==0.0) {
      this->unlock();
      os << LogIO::SEVERE << "Maximum uv distance is zero" << LogIO::POST;
      return false;
    }
    else {
      cell=Quantity(0.5/maxAbsUV, "rad").get("arcsec");
      os << "Maximum uv distance = " << maxAbsUV << " wavelengths" << endl;
      os << "Recommended cell size < " << cell.get("arcsec").getValue()
	 << " arcsec" << LogIO::POST;
    }

    // Now we can find the number of pixels for the specified field of view
    pixels = 2*int((fieldOfView.get("rad").getValue()/cell.get("rad").getValue())/2.0);
    {
      CompositeNumber cn(pixels);
      pixels = (int) (cn.nextLargerEven(pixels));
    }
    if(pixels < 64) pixels = 64;
    os << "Recommended number of pixels = " << pixels << endl;

      // Rough rule for number of facets:
      // For the specified facet size, the loss in amplitude
      // due to the peeling of facets from the sphere should 
      // be equal to the amplitude error.
      int worstCaseFacets=1;
      if(sumWt<=0.0||sumUU<=0.0||(sumUU+sumVV)<=0.0) {
	this->unlock();
	os << LogIO::SEVERE << "Sum of imaging weights is zero" << LogIO::POST;
	return false;
      }
      else {
	double rmsUV  = sqrt((sumUU + sumVV)/sumWt);
	double rmsW = sqrt(sumWW/sumWt);
	os << "Dispersion in uv, w distance = " << rmsUV << ", "<< rmsW
	   << " wavelengths" << endl;
	if(rmsW>0.0&&rmsUV>0.0&&amplitudeLoss>0.0) {
	  worstCaseFacets =
	    int (pixels * (abs(cell.get("rad").getValue())*
				  sqrt(std::numbers::pi*rmsW/(sqrt(32.0*amplitudeLoss)))));
	}
	else {
	  os << LogIO::WARN << "Cannot calculate number of facets: using 1"
	     << LogIO::POST;
	  worstCaseFacets = 1;
	}
	// Solve for the parameters:
	double Determinant = sumUU * sumVV - square(sumUV);
	double rmsFittedW = rmsW;
	if(Determinant > 0.0) {
	  double a = ( sumVV * sumUW - sumUV * sumVW)/Determinant;
	  double b = (-sumUV * sumUW + sumUU * sumVW)/Determinant;
	  os << "Best fitting plane is w = " << a << " * u + "
	     << b << " * v" << endl;
	  double FittedWW =
	    sumWW  + square(a) * sumUU + square(b) * sumVV +
	    + 2.0 * a * b * sumUV - 2.0 * (a * sumUW + b * sumVW);
	  rmsFittedW  = sqrt(FittedWW/sumWt);
	  os << "Dispersion in fitted w = " << rmsFittedW
	     << " wavelengths" << endl;
	  facets = int (pixels * (abs(cell.get("rad").getValue())*
				  sqrt(std::numbers::pi*rmsFittedW/(sqrt(32.0*amplitudeLoss)))));
          if (facets<1) facets = 1;
	}
	else {
	  os << "Error in fitting plane to uvw data" << LogIO::POST;
	}
	if(worstCaseFacets<1) worstCaseFacets=1;
	if(worstCaseFacets>1) {
	  os << "imager recommends that you use the wide field clean" << endl
	     << "For accurate positions, use " << worstCaseFacets
	     << " facets on each axis" << endl
	     << "For accurate removal of sources, you only need "
	     << facets << " facets on each axis" << LogIO::POST;
	}
	else {
	  os << "Wide field cleaning is not necessary"
	     << LogIO::POST;
	}
      }

    ROMSColumns msc(*mssel_p);
    if(datafieldids_p.shape()!=0){
      //If setdata has been used prior to this
    phaseCenter=msc.field().phaseDirMeas(datafieldids_p(0));
    }
    else{
    phaseCenter=msc.field().phaseDirMeas(fieldid_p);   
    }

    
    // Now we have set the image parameters
    if(takeAdvice) {
      os << "Using advised image properties" << LogIO::POST;
      mcellx_p=cell;
      mcelly_p=cell;
      phaseCenter_p=phaseCenter;
      setimaged_p=true;
      beamValid_p=false;
      facets_p=facets;
      nx_p=ny_p=pixels;
    }
    
    this->unlock();
    return true;
  } catch (AipsError x) {
    this->unlock();
    os << LogIO::SEVERE << "Caught exception: " << x.getMesg()
       << LogIO::EXCEPTION;
    return false;
  } 
  
  return true;
}



bool Imager::setDataPerMS(const std::string& msname, const std::string& mode,
			  const Vector<int>& nchan,
			  const Vector<int>& start,
			  const Vector<int>& step,
			  const Vector<int>& spectralwindowids,
			  const Vector<int>& fieldids,
			  const std::string& msSelect, const std::string& timerng,
			  const std::string& fieldnames,
			  const Vector<int>& antIndex,
			  const std::string& antnames,
			  const std::string& spwstring,
                          const std::string& uvdist, const std::string& scan, const bool useModelCol)
{
  LogIO os(LogOrigin("imager", "setdata()"), logSink_p);
  if(msname != ""){

    LogIO os(LogOrigin("imager", "setdata()"), logSink_p);
    os << LogIO::WARN
       << "Ignoring that ms" << msname << "specified here"
       << LogIO::POST;
    os << LogIO::WARN
       << "Imager was constructed with an ms "
       << LogIO::POST;
    os << LogIO::WARN
       << "if multi-ms are to be used please construct imager without parameters and use setdata to specify the ms's and selection"
       << LogIO::POST;

  }
  MRadialVelocity dummy;
  //Calling the old setdata
  return   setdata(mode, nchan, start, step, dummy, dummy, spectralwindowids, 
		   fieldids, msSelect, timerng, fieldnames, antIndex, 
                   antnames, spwstring, uvdist, scan, useModelCol);

}


bool Imager::setdata(const std::string& mode, const Vector<int>& nchan,
		     const Vector<int>& start, const Vector<int>& step,
		     const MRadialVelocity& mStart,
		     const MRadialVelocity& mStep,
		     const Vector<int>& spectralwindowids,
		     const Vector<int>& fieldids,
		     const std::string& msSelect, const std::string& timerng,
		     const std::string& fieldnames, const Vector<int>& antIndex,
		     const std::string& antnames, const std::string& spwstring,
                     const std::string& uvdist, const std::string& scan,
                     const bool /*useModelCol*/,
                     const bool be_calm)
{
  logSink_p.clearLocally();
  LogIO os(LogOrigin("imager", "data selection"), logSink_p);

  if(ms_p == nullptr) {
    os << LogIO::SEVERE << "Program logic error: MeasurementSet pointer ms_p not yet set"
       << LogIO::EXCEPTION;
    nullSelect_p=true;
    return false;
  }

  os << "mode=" << mode << " nchan=" << nchan 
     <<  " start=" << start << " step=" << step;
  ostringstream clicom;
  clicom <<  " mstart='" << mStart << "' mstep='" << mStep;
  os << clicom.str() ;
  os <<  "' spectralwindowids=" << spectralwindowids
     << " fieldids=" << fieldids << " msselect=" << msSelect;

  nullSelect_p=false;

  try {
    
    this->lock();
    this->writeCommand(os);

    os << LogIO::NORMAL << "Selecting data" << LogIO::POST; // Loglevel PROGRESS
    //Some MSSelection 
    MSSelection thisSelection;

    // check that sorted table exists (it should), if not, make it now.
    //this->makeVisSet(*ms_p);
    
    //MeasurementSet sorted=ms_p->keywordSet().asTable("SORTED_TABLE");
    //MSSelection thisSelection (sorted, MSSelection::PARSE_NOW,timerng,antnames,
    //			       fieldnames, spwstring,uvdist, msSelect,"",
    //			       scan); 

    datafieldids_p.resize(fieldids.nelements());
    datafieldids_p = fieldids;
    if(datafieldids_p.nelements() > 0){
      thisSelection.setFieldExpr(MSSelection::indexExprStr(datafieldids_p));
      os << LogIO::DEBUG1 << "Selecting on field ids" << LogIO::POST;
    }
    if(fieldnames != ""){
      thisSelection.setFieldExpr(fieldnames);
      os << LogIO::DEBUG1
		 << "Selecting on field names " << fieldnames << LogIO::POST;
    }
    
    dataspectralwindowids_p.resize(spectralwindowids.nelements());
    dataspectralwindowids_p = spectralwindowids;
    if(dataspectralwindowids_p.nelements() > 0){
      thisSelection.setSpwExpr(MSSelection::indexExprStr(dataspectralwindowids_p));
      os << LogIO::DEBUG1 << "Selecting on spectral windows" << LogIO::POST;
    }
    else if(spwstring != ""){
      os << LogIO::DEBUG1
		 << "Selecting on spectral windows expression " << spwstring
		 << LogIO::POST;
      thisSelection.setSpwExpr(spwstring);
    }
    
    if(antIndex.nelements() >0){
      thisSelection.setAntennaExpr( MSSelection::indexExprStr(antIndex));
      os << LogIO::DEBUG1 << "Selecting on antenna ids" << LogIO::POST;	
    }
    if(antnames != ""){
      Vector<std::string>antNames(1, antnames);
      //       thisSelection.setAntennaExpr(MSSelection::nameExprStr(antNames));
      thisSelection.setAntennaExpr(antnames);
      os << LogIO::DEBUG1 << "Selecting on antenna names" << LogIO::POST; 
    } 
               
    if(timerng != ""){
      //	Vector<String>timerange(1, timerng);
	thisSelection.setTimeExpr(timerng);
	os << LogIO::DEBUG1 << "Selecting on time range" << LogIO::POST;	
    }
    
    if(uvdist != ""){
	thisSelection.setUvDistExpr(uvdist);
	os << LogIO::DEBUG1 << "Selecting on UV distance expression \""
	   << uvdist << "\"" << LogIO::POST;
    }
    
    if(scan != ""){
      thisSelection.setScanExpr(scan);
    }
    if(msSelect != ""){
      thisSelection.setTaQLExpr(msSelect);
    }
    
    //***************
    TableExprNode exprNode;
    try{
      exprNode = thisSelection.toTableExprNode(&(*ms_p));
    }
    catch(...){
      nullSelect_p = true;
      // A "bad selection" warning message could be sent to the logger here,
      // but it should be left to the calling function to do that.  For
      // example, this function is called by setjy, and it would be a mistake
      // to print a logger message for every spw that was not observed for the
      // given field.
      return false;
    }
    //TableExprNode exprNode=thisSelection.getTEN();
    //if(exprNode.isNull()){
      //      throw(AipsError("Selection failed...review ms and selection parameters"));
    //}

    // Need to delete the ft machine as the channel flag may change
    if(ft_p)
      delete ft_p;
    ft_p=0;
    dataMode_p=mode;
    dataNchan_p.resize();
    dataStart_p.resize();
    dataStep_p.resize();
    dataNchan_p=nchan;
    dataStart_p=start;
    dataStep_p=step;
    mDataStart_p=mStart;
    mDataStep_p=mStep;
    //    useModelCol_p=useModelCol;
    
    if(rvi_p)
      delete rvi_p; 
    rvi_p=0;
    wvi_p=0;
    // if(mssel_p) delete mssel_p; 
    mssel_p=0;
    
    datafieldids_p.resize();
    datafieldids_p=thisSelection.getFieldList();
    if(datafieldids_p.nelements()==0){
      int nf=ms_p->field().nrow();
      datafieldids_p.resize(nf);
      indgen(datafieldids_p);
    }
    //Now lets see what was selected as spw and match it with datadesc
    //
    // getSpwList could return duplicated spw ids
    // when multiple channel ranges are specified.
    //dataspectralwindowids_p.resize();
    //dataspectralwindowids_p=thisSelection.getSpwList();
    //get channel selection in spw
    // TT: Added sorting option in getChanList call 
    //     to accomodate changes related CAS-2521
    Matrix<int> chansels=thisSelection.getChanList(NULL, 1, true);
    //cout<<"chansels="<<chansels<<endl;
    //convert the selection into flag
    unsigned int nms = 1;
    unsigned int nrow = chansels.nrow();
    dataspectralwindowids_p.resize();
    const ROMSSpWindowColumns spwc(ms_p->spectralWindow());
    unsigned int nspw = spwc.nrow();
    const ScalarColumn<int> spwNchans(spwc.numChan());
    Vector<int> nchanvec = spwNchans.getColumn();
    int maxnchan = 0;
    for (unsigned int i=0;i<nchanvec.nelements();i++) {
      maxnchan=max(nchanvec[i],maxnchan);
    }	  
    
    spwchansels_p.resize(nms,nspw,maxnchan);
    spwchansels_p.set(0);
    unsigned int nselspw=0;
    if (nrow==0) {
      //no channel selection, select all channels
      spwchansels_p=1;
      dataspectralwindowids_p=thisSelection.getSpwList();
    }
    else {
      spwchansels_p=0; //deselect
      int prvspwid=-1;
      Vector<int> selspw;
      for (unsigned int i=0;i<nrow;i++) {
	Vector<int> sel = chansels.row(i);
	int spwid = sel[0];
	if (spwid != prvspwid){
	  nselspw++;
	  selspw.resize(nselspw,true);
	  selspw[nselspw-1]=spwid;
	}
	unsigned int minc= sel[1];
	unsigned int maxc = sel[2];
	unsigned int step = sel[3];
	// step as the same context as in im.selectvis
	// select channels 
	for (unsigned int k=minc;k<(maxc+1);k+=step) {
	  spwchansels_p(0,spwid,k)=1;
	}
	prvspwid=spwid;
      }
      dataspectralwindowids_p=selspw;
    }
    
    // Map the selected spectral window ids to data description ids
    if(dataspectralwindowids_p.nelements()==0){
      int nspwinms=ms_p->spectralWindow().nrow();
      dataspectralwindowids_p.resize(nspwinms);
      indgen(dataspectralwindowids_p);
    }
    MSDataDescIndex msDatIndex(ms_p->dataDescription());
    datadescids_p.resize(0);
    datadescids_p=msDatIndex.matchSpwId(dataspectralwindowids_p);
    
    if (datafieldids_p.nelements() > 1) {
      os << LogIO::NORMAL4<< "Multiple fields specified" << LogIO::POST;
      multiFields_p = true;
    }
    
    
    if(mode=="none"){
      // Now channel selection from spw already stored in chansel,
      // no need for this- TT
      //check if we can find channel selection in the spw string
      //Matrix<Int> chanselmat=thisSelection.getChanList();
      //
      // This not correct for multiple channel ranges TT
      //if(chanselmat.nrow()==dataspectralwindowids_p.nelements()){
      if(nselspw==dataspectralwindowids_p.nelements()){
	
	dataMode_p="channel";
	dataStep_p.resize(dataspectralwindowids_p.nelements());
	dataStart_p.resize(dataspectralwindowids_p.nelements());
	dataNchan_p.resize(dataspectralwindowids_p.nelements());
	Cube<int> spwchansels_tmp=spwchansels_p;
	
	for (unsigned int k =0 ; k < dataspectralwindowids_p.nelements(); ++k){
	  unsigned int curspwid=dataspectralwindowids_p[k];
	  //dataStep_p[k]=1;
	  if (nrow > 0) {
	    dataStep_p[k]=chansels.row(k)(3);
	  }
	  else {
	    dataStep_p[k]=1;
	  }
	  //dataStart_p[k]=chanselmat.row(k)(1);
	  dataStart_p[k]=0;
	  dataNchan_p[k]=nchanvec(curspwid);
	  //find start
	  bool first =true;
	  unsigned int nchn = 0;
	  unsigned int lastchan = 0;
	  for (unsigned int j=0 ; j < static_cast<unsigned int>(nchanvec(curspwid)); j++) {
	    if (spwchansels_p(0,curspwid,j)==1) {
	      if (first) {
		dataStart_p[k]=j;
		first = false;
	      }
	      lastchan=j;
	      nchn++;
	    }	
	  }
	  dataNchan_p[k]=int(ceil(double(lastchan-dataStart_p[k])/double(dataStep_p[k])))+1;
	  //dataNchan_p[k]=Int(ceil(Double(chanselmat.row(k)(2)-dataStart_p[k])/Double(dataStep_p[k])))+1;
	  
	  //if(dataNchan_p[k]<1)
	  //  dataNchan_p[k]=1;	  
	  
	  //cout<<"modified start="<<dataStart_p[k]<<endl;
	  //cout<<"modified nchan="<<dataNchan_p[k]<<endl;
	  //
	  //Since msselet will be applied to the data before flags from spwchansels_p
	  //are applied to the data in FTMachine, shift spwchansels_p by dataStart_p
	  //for (uInt j=0  ; j < nchanvec(k)-dataStart_p[k]; j++){
	  for (unsigned int j=0  ; j < static_cast<unsigned int>(nchanvec(curspwid)); j++){
	    if ( int(j) < nchanvec(curspwid)-dataStart_p[k]) {
	      spwchansels_tmp(0,curspwid,j) = spwchansels_p(0,curspwid,j+dataStart_p[k]);
	    }
	    else {
	      spwchansels_tmp(0,curspwid,j) = 0;
	    }
	  }
	}
	spwchansels_p = spwchansels_tmp;
      }
    }
    if(!(exprNode.isNull())){
      mssel_p = std::make_shared<MeasurementSet>((*ms_p)(exprNode));
    }
    else{
      // Null take all the ms ...setdata() blank means that
      mssel_p = std::make_shared<MeasurementSet>(*ms_p);
    }
    AlwaysAssert(mssel_p != nullptr, AipsError);
    if(mssel_p->nrow()==0) {
      //delete mssel_p; 
      mssel_p=0;
      os << (be_calm ? LogIO::NORMAL4 : LogIO::WARN)
         << "Selection is empty: reverting to sorted MeasurementSet"
	 << LogIO::POST;
      mssel_p = std::make_shared<MeasurementSet>(*ms_p);
      nullSelect_p=true;
    }
    else {
      mssel_p->flush();
      nullSelect_p=false;
    }
    if (nullSelect_p) {
      Table mytab(msname_p+"/FIELD", Table::Old);
      if (mytab.nrow() > 1) {
	os << LogIO::NORMAL4 << "Multiple fields selected" << LogIO::POST;
	multiFields_p = true;
      } else {
	os << LogIO::NORMAL4 << "Single field selected" << LogIO::POST;
	multiFields_p = false;
      }
    }
    
    unsigned int nvis_all = ms_p->nrow();
    
    // Now create the VisSet
    this->makeVisSet(*mssel_p); 
    AlwaysAssert(rvi_p, AipsError);
    unsigned int nvis_sel = mssel_p->nrow();
    
    if(nvis_sel != nvis_all) {
      os << LogIO::NORMAL // Loglevel INFO
         << "Selected " << nvis_sel << " out of "
         << nvis_all << " visibilities."
	 << LogIO::POST;
    }
    else {
      os << (be_calm ? LogIO::NORMAL4 : LogIO::NORMAL)
         << "Selected all " << nvis_sel << " visibilities" << LogIO::POST; // Loglevel INFO
    }
    //    }
    
    // Now we do a selection to cut down the amount of information
    // passed around.
    
    this->selectDataChannel(dataspectralwindowids_p, dataMode_p,
			    dataNchan_p, dataStart_p, dataStep_p,
                            mDataStart_p, mDataStep_p);
    ///Tell iterator to use on the fly imaging weights if scratch columns is
    ///not in use
    imwgt_p=VisImagingWeight("natural");
    rvi_p->useImagingWeight(imwgt_p);
    
    // Guess that the beam is no longer valid
    beamValid_p=false;
    destroySkyEquation();
    if(!valid()){ 
      this->unlock();
      os << LogIO::SEVERE << "Check your data selection or Measurement set "
         << LogIO::EXCEPTION;
      return false;
    }
    this->unlock();
    return !nullSelect_p;
  } catch (AipsError x) {
    this->unlock();
    throw(x);
   
    return false;
  } 
  return !nullSelect_p;
}


bool Imager::setmfcontrol(const float cyclefactor,
			  const float cyclespeedup,
                          const float cyclemaxpsffraction,
			  const int stoplargenegatives,
			  const int stoppointmode,
			  const std::string& scaleType,
			  const float minPB,
			  const float constPB,
			  const Vector<std::string>& fluxscale,
			  const bool flatnoise)
{  
  cyclefactor_p = cyclefactor;
  cyclespeedup_p =  cyclespeedup;
  cyclemaxpsffraction_p = cyclemaxpsffraction;
  stoplargenegatives_p = stoplargenegatives;
  stoppointmode_p = stoppointmode;
  fluxscale_p.resize( fluxscale.nelements() );
  fluxscale_p = fluxscale;
  scaleType_p = scaleType;
  minPB_p = minPB;
  flatnoise_p=flatnoise;

  constPB_p = constPB;
  return true;
}  


bool Imager::setvp(const bool dovp,
		   const bool doDefaultVPs,
		   const std::string& vpTable,
		   const bool doSquint,
		   const Quantity &parAngleInc,
		   const Quantity &skyPosThreshold,
		   std::string defaultTel,
                   const bool verbose)
{

#ifdef PABLO_IO
  traceEvent(1,"Entering Imager::setvp",23);
#endif

  //  if(!valid())
  //    {

  //#ifdef PABLO_IO
  //      traceEvent(1,"Exiting Imager::setvp",22);
  //#endif

  //     return False;
  //    }
  LogIO os(LogOrigin("Imager", "setvp()", WHERE));
  
  os << LogIO::NORMAL << "Setting voltage pattern parameters" << LogIO::POST; // Loglevel PROGRESS
  
  if(!dovp && !vp_p)
    delete vp_p;
  vp_p=0;
  doVP_p=dovp;
  doDefaultVP_p = doDefaultVPs;
  vpTableStr_p = vpTable;
  telescope_p= defaultTel;
  if (doSquint) {
    squintType_p = BeamSquint::GOFIGURE;
  } else {
    squintType_p = BeamSquint::NONE;
  }

  parAngleInc_p = parAngleInc;

  skyPosThreshold_p = skyPosThreshold;
  os << (verbose ? LogIO::NORMAL : LogIO::NORMAL3) // Loglevel INFO
     <<"Sky position tolerance is "<<skyPosThreshold_p.getValue("deg")
     << " degrees" << LogIO::POST;

  if (doDefaultVP_p) {
    os << (verbose ? LogIO::NORMAL : LogIO::NORMAL3) // Loglevel INFO
       << "Using system default voltage patterns for each telescope" << LogIO::POST;
  } else {
    os << (verbose ? LogIO::NORMAL : LogIO::NORMAL3) // Loglevel INFO
       << "Using user defined voltage patterns in Table "
       <<  vpTableStr_p << LogIO::POST;
  }
  if (doSquint) {
    os << (verbose ? LogIO::NORMAL : LogIO::NORMAL3) // Loglevel INFO
       << "Beam Squint will be included in the VP model" <<  LogIO::POST;
    os << (verbose ? LogIO::NORMAL : LogIO::NORMAL3)
       << "and the Parallactic Angle increment is "  // Loglevel INFO
       << parAngleInc_p.getValue("deg") << " degrees"  << LogIO::POST;
  }

#ifdef PABLO_IO
  traceEvent(1,"Exiting Imager::setvp",22);
#endif

  // muddled with the state of SkyEquation..so redo it
  destroySkyEquation();
  return true;
}

bool Imager::setoptions(const std::string& ftmachine, const long cache, const int tile,
			const std::string& gridfunction, const MPosition& mLocation,
                        const float padding,
			const int wprojplanes,
			const std::string& epJTableName,
			const bool applyPointingOffsets,
			const bool doPointingCorrection,
			const std::string& cfCacheDirName,const float& paStep,
			const float& pbLimit, const std::string& interpMeth, const int imageTileVol,
			const bool singprec)
{

#ifdef PABLO_IO
  traceEvent(1,"Entering Imager::setoptions",28);
#endif

  if(!valid()) 
    {

#ifdef PABLO_IO
      traceEvent(1,"Exiting Imager::setoptions",27);
#endif

      return false;
    }
  if(!assertDefinedImageParameters())
    {

#ifdef PABLO_IO
      traceEvent(1,"Exiting Imager::setoptions",27);
#endif

      return false;
    }
  LogIO os(LogOrigin("imager", "setoptions()", WHERE));
  
  os << LogIO::NORMAL << "Setting processing options" << LogIO::POST; // Loglevel PROGRESS

  ftmachine_p=downcase(ftmachine);
  if(ftmachine_p=="gridft") {
    os << LogIO::WARN
       << "FT machine gridft is now called ft - please use the new name in future"
       << LogIO::POST;
    ftmachine_p="ft";
  }

  if(ftmachine_p=="wfmemoryft"){
    wfGridding_p=true;
    ftmachine_p="ft";
  }

  wprojPlanes_p=wprojplanes;
  epJTableName_p = epJTableName;
  cfCacheDirName_p = cfCacheDirName;
  paStep_p = paStep;
  pbLimit_p = pbLimit;
  freqInterpMethod_p=interpMeth;
  imageTileVol_p=imageTileVol;
  singlePrec_p=singprec;

  if(cache>0) cache_p=cache;
  if(tile>0) tile_p=tile;
  gridfunction_p=downcase(gridfunction);
  mLocation_p=mLocation;
  if(padding>=1.0) {
    padding_p=padding;
  }
  // Destroy the FTMachine
  if(ft_p) {delete ft_p; ft_p=0;}
  if(gvp_p) {delete gvp_p; gvp_p=0;}
  if(cft_p) {delete cft_p; cft_p=0;}

#ifdef PABLO_IO
  traceEvent(1,"Exiting Imager::setoptions",27);
#endif

  doPointing = applyPointingOffsets;
  doPBCorr = doPointingCorrection;

  return true;
}

bool Imager::setsdoptions(const float scale, const float weight,
			  const int convsupport, std::string pointCol)
{

#ifdef PABLO_IO
  traceEvent(1,"Entering Imager::setsdoptions",28);
#endif

  if(!valid()) 
    {

#ifdef PABLO_IO
      traceEvent(1,"Exiting Imager::setsdoptions",27);
#endif

      return false;
    }

  LogIO os(LogOrigin("imager", "setsdoptions()", WHERE));
  
  os << LogIO::NORMAL << "Setting single dish processing options" << LogIO::POST; // Loglevel PROGRESS
  
  sdScale_p=scale;
  sdWeight_p=weight;
  sdConvSupport_p=convsupport;
  pointingDirCol_p=pointCol;
  casacore::ToUpperCaseInPlace(pointingDirCol_p);
  if( (pointingDirCol_p != "DIRECTION") &&(pointingDirCol_p != "TARGET") && (pointingDirCol_p != "ENCODER") && (pointingDirCol_p != "POINTING_OFFSET") && (pointingDirCol_p != "SOURCE_OFFSET")){
    os << LogIO::SEVERE
       << "No such direction column as "<< pointingDirCol_p
       << " in pointing table "<< LogIO::EXCEPTION;
  }
  // Destroy the FTMachine
  if(ft_p) {delete ft_p; ft_p=0;}
  if(gvp_p) {delete gvp_p; gvp_p=0;}
  if(cft_p) {delete cft_p; cft_p=0;}

#ifdef PABLO_IO
  traceEvent(1,"Exiting Imager::setsdoptions",27);
#endif

  return true;
}

bool Imager::mask(const std::string& mask, const std::string& image,
		  const Quantity& threshold) 
{
  //if(!valid()) return False;
  LogIO os(LogOrigin("imager", "mask()", WHERE));
  //if(!assertDefinedImageParameters()) return False;
  
  try {
    //this->lock();
    if(image=="") {
      //this->unlock();
      os << LogIO::SEVERE << "Need name for template image" << LogIO::EXCEPTION;
      return false;
    }
    std::string maskName(mask);
    if(maskName=="") {
      maskName=image+".mask";
    }
    if(!clone(image, maskName)) return false;
    PagedImage<float> maskImage(maskName);
    maskImage.table().markForDelete();
    PagedImage<float> imageImage(image);

    if(threshold.check(UnitVal(1.0, "Jy"))){
      os << LogIO::NORMAL // Loglevel INFO
         << "Making mask image " << maskName << ", applying threshold "
         << threshold.get("Jy").getValue() << "Jy, " << endl
         << "to template image " << image << LogIO::POST;
    
      StokesImageUtil::MaskFrom(maskImage, imageImage, threshold);
    }
    else{
      os << LogIO::NORMAL // Loglevel INFO
         << "Making mask image " << maskName << ", applying threshold "
         << threshold.getValue() << " " << threshold.getUnit() << endl
         << "to template image " << image << LogIO::POST;
    
      StokesImageUtil::MaskFrom(maskImage, imageImage, threshold.getValue());
    }
    maskImage.table().unmarkForDelete();

    //this->lock();
    return true;
  } catch (AipsError x) {
    //this->unlock();
    os << LogIO::SEVERE << "Caught exception: " << x.getMesg()
       << LogIO::EXCEPTION;
    return false;
  } 
  //this->unlock();
  return true;
}

bool Imager::boxmask(const std::string& mask, const Vector<int>& blc,
		  const Vector<int>& trc, const float value)
{
  if(!valid()) return false;
  
  LogIO os(LogOrigin("imager", "boxmask()", WHERE));
  
  try {
    
    if(!assertDefinedImageParameters()) return false;
    
    if(mask=="") {
      os << LogIO::SEVERE << "Need name for mask image" << LogIO::EXCEPTION;
      return false;
    }
    if(!Table::isWritable(mask)) {
      make(mask);
      this->lock();
    }
    PagedImage<float> maskImage(mask);
    maskImage.table().markForDelete();
    

    IPosition iblc(blc);
    IPosition itrc(trc);
    IPosition iinc(iblc.nelements(), 1);
    LCBox::verify(iblc, itrc, iinc, maskImage.shape());
    
    os << LogIO::DEBUG1
       << "Setting '" << mask << "' blc=" << iblc
       << " trc=" << itrc << " to " << value << LogIO::POST;
    
    StokesImageUtil::BoxMask(maskImage, iblc, itrc, value);
    
    maskImage.table().unmarkForDelete();

    this->unlock();
    return true;
  } catch (AipsError x) {
    this->unlock();
    os << LogIO::SEVERE << "Caught exception: " << x.getMesg()
       << LogIO::EXCEPTION;
    return false;
  } 
  return true;
}

  bool Imager::regionmask(const std::string& maskimage, Record* imageRegRec,
			  Matrix<Quantity>& blctrcs, Matrix<float>& circles,
			  const float& value){

  //This function does not modify ms(s) so no need of lock 
  LogIO os(LogOrigin("imager", "regionmask()", WHERE));
  if(!Table::isWritable(maskimage)) {
    make(maskimage);
  }
  return Imager::regionToImageMask(maskimage, imageRegRec, blctrcs, circles, value);

}

  bool Imager::regionToImageMask(const std::string& maskimage, Record* imageRegRec, Matrix<Quantity>& blctrcs, Matrix<float>& circles, const float& value){
  PagedImage<float> maskImage(maskimage);
  CoordinateSystem cSys=maskImage.coordinates();
  maskImage.table().markForDelete();
  ImageRegion *boxregions=0;
  ImageRegion *circleregions=0;
  RegionManager regMan;
  regMan.setcoordsys(cSys);
  Vector<Quantum<double> > blc(2);
  Vector<Quantum<double> > trc(2);
  if(blctrcs.nelements() !=0){
    if(blctrcs.shape()(1) != 4)
      throw(AipsError("Need a list of 4 elements to define a box"));
    int nrow=blctrcs.shape()(0);
    Vector<int> absRel(2, RegionType::Abs);
    Block<const WCRegion *> lesbox(nrow);
    for (int k=0; k < nrow; ++k){
      blc(0) = blctrcs(k,0);
      blc(1) = blctrcs(k,1);
      trc(0) = blctrcs(k,2);
      trc(1) = blctrcs(k,3); 
      lesbox[k]= new WCBox (blc, trc, cSys, absRel);
    }
    boxregions=regMan.doUnion(lesbox);
    for (int k=0; k < nrow; ++k){
      delete lesbox[k];
    }
  }
  if((circles.nelements()) > 0){
    if(circles.shape()(1) != 3)
      throw(AipsError("Need a list of 3 elements to define a circle"));
    int nrow=circles.shape()(0);
    Vector<float> cent(2);
    cent(0)=circles(0,1); cent(1)=circles(0,2);
    float radius=circles(0,0);
    IPosition xyshape(2,maskImage.shape()(0),maskImage.shape()(1));
    LCEllipsoid *circ= new LCEllipsoid(cent, radius, xyshape);
    //Tell LCUnion to delete the pointers
    LCUnion *elunion= new LCUnion(true, circ);
    //now lets do the remainder
    for (int k=1; k < nrow; ++k){
      cent(0)=circles(k,1); cent(1)=circles(k,2);
      radius=circles(k,0);
      circ= new LCEllipsoid(cent, radius, xyshape); 
      elunion=new LCUnion(true, elunion, circ);
    }
    //now lets extend that to the whole image
    IPosition trc(2);
    trc(0)=maskImage.shape()(2)-1;
    trc(1)=maskImage.shape()(3)-1;
    LCBox lbox(IPosition(2,0,0), trc, 
	       IPosition(2,maskImage.shape()(2),maskImage.shape()(3)) );
    LCExtension linter(*elunion, IPosition(2,2,3),lbox);
    circleregions=new ImageRegion(linter);
    delete elunion;
  }


  ImageRegion* recordRegion=0;
  if(imageRegRec !=0){
    TableRecord rec1;
    rec1.assign(*imageRegRec);
    recordRegion=ImageRegion::fromRecord(rec1,"");    
  }
  ImageRegion *unionReg=0;
  if(boxregions!=0 && recordRegion!=0){
    unionReg=regMan.doUnion(*boxregions, *recordRegion);
    delete boxregions; boxregions=0;
    delete recordRegion; recordRegion=0;
  }
  else if(boxregions !=0){
    unionReg=boxregions;
  }
  else if(recordRegion !=0){
    unionReg=recordRegion;
  }
      

 
  
  if(unionReg !=0){
    regionToMask(maskImage, *unionReg, value);
    delete unionReg; unionReg=0;
  }
  //As i can't unionize LCRegions and WCRegions;  do circles seperately
  if(circleregions !=0){
    regionToMask(maskImage, *circleregions, value);
    delete circleregions;
    circleregions=0;
  }
  maskImage.table().unmarkForDelete();
  return true;

}


bool Imager::regionToMask(ImageInterface<float>& maskImage, ImageRegion& imagreg, const float& value){

  
  SubImage<float> partToMask(maskImage, imagreg, true);
  LatticeRegion latReg=imagreg.toLatticeRegion(maskImage.coordinates(), maskImage.shape());
  ArrayLattice<bool> pixmask(latReg.get());
  LatticeExpr<float> myexpr(iif(pixmask, value, partToMask) );
  partToMask.copyData(myexpr);

  return true;
}


bool Imager::clipimage(const std::string& image, const Quantity& threshold)
{
  if(!valid()) return false;
  
  LogIO os(LogOrigin("imager", "clipimage()", WHERE));
  
  this->lock();
  try {
    
    if(!assertDefinedImageParameters()) return false;
    
    if(image=="") {
      this->unlock();
      os << LogIO::SEVERE << "Need name for image" << LogIO::EXCEPTION;
      return false;
    }
    PagedImage<float> imageImage(image);
    os << LogIO::NORMAL // Loglevel PROGRESS
       << "Zeroing " << image << ", for all pixels where Stokes I < threshold "
       << threshold.get("Jy").getValue() << "Jy " << LogIO::POST;
    
    StokesImageUtil::MaskOnStokesI(imageImage, threshold);
    this->unlock();
    return true;
  } catch (AipsError x) {
    this->unlock();
    os << LogIO::SEVERE << "Caught exception: " << x.getMesg()
       << LogIO::EXCEPTION;
    return false;
  } 
  
  return true;
}

// Add together low and high resolution images in the Fourier plane
bool Imager::feather(const std::string& image, const std::string& highRes,
		     const std::string& lowRes, const std::string& lowPSF)
{
  // if(!valid()) return False;
  
  LoggerHolder lh (false);
  LogIO os = lh.logio();
  os << LogOrigin("imager", "feather()");
  
  try {
    bool noStokes=false;
    std::string outLowRes=lowRes;
    std::string outHighRes=highRes;
    {
      if ( ! doVP_p ) {
	this->unlock();
	os << LogIO::SEVERE << 
	  "Must invoke setvp() first in order to apply the primary beam" 
	   << LogIO::EXCEPTION;
	return false;
      }
      
      os << LogIO::NORMAL // Loglevel PROGRESS
         << "\nFeathering together high and low resolution images.\n" << LogIO::POST;
      
     
      // Get initial images
      { //Drat lets deal with images that don't have stokes.
	PagedImage<float> hightemp(highRes);
	PagedImage<float> lowtemp(lowRes);
	if(hightemp.shape().nelements() != lowtemp.shape().nelements()){
	  this->unlock();
	  os << LogIO::SEVERE << 
	    "High res. image and low res. image donot have same number of axes" 
	     << LogIO::EXCEPTION;
	  return false;
	  
	}
	if ( (hightemp.coordinates().findCoordinate(Coordinate::STOKES) < 0) &&
	     (lowtemp.coordinates().findCoordinate(Coordinate::STOKES) < 0)){
	  noStokes=true;
	  os << LogIO::NORMAL // Loglevel PROGRESS
             << "Making some temporary images as the inputs have no Stokes axis.\n" 
             << LogIO::POST;
	  std::unique_ptr<ImageInterface<float> > outImage1;
	  outHighRes= highRes+"_stokes";
	  ImageUtilities::addDegenerateAxes (os, outImage1, hightemp, outHighRes,
					     false, false,
					     "I", false, false,
					     false);

	  std::unique_ptr<ImageInterface<float> > outImage2;
	  outLowRes= lowRes+"_stokes";
	  ImageUtilities::addDegenerateAxes (os, outImage2, lowtemp, outLowRes,
					     false, false,
					     "I", false, false,
					     false);
	  
	}
      }
      PagedImage<float> high(outHighRes);
      PagedImage<float> low0(outLowRes);
      
      Vector<Quantum<double> > hBeam, lBeam;
      ImageInfo highInfo=high.imageInfo();
      ///hBeam=highInfo.restoringBeam();
      ImageInfo lowInfo=low0.imageInfo();
      ///lBeam=lowInfo.restoringBeam();
      if((hBeam.nelements()<3)||!((hBeam(0).get("arcsec").getValue()>0.0)
				  &&(hBeam(1).get("arcsec").getValue()>0.0))) {
	os << LogIO::WARN 
	   << "High resolution image does not have any resolution information - will be unable to scale correctly.\n" 
	   << LogIO::POST;
      }
      
      PBMath * myPBp = 0;
      if(lowPSF=="" &&((lBeam.nelements()==0) || 
	   (lBeam.nelements()>0)&&(lBeam(0).get("arcsec").getValue()==0.0)) ) {
	// create the low res's PBMath object, needed to apply PB 
	// to make high res Fourier weight image
	if (doDefaultVP_p) {
	  // look up the telescope in ObsInfo
	  ObsInfo oi = low0.coordinates().obsInfo();
	  std::string myTelescope = oi.telescope();
	  if (myTelescope == "") {
	    this->unlock();
	    os << LogIO::SEVERE << "No telescope imbedded in low res image" 
	       << LogIO::POST;
	    os << LogIO::SEVERE << "Create a PB description with the vpmanager"
	       << LogIO::EXCEPTION;
	    return false;
	  }
	  Quantity qFreq;
	  {
	    int spectralIndex=low0.coordinates().findCoordinate(Coordinate::SPECTRAL);
	    AlwaysAssert(spectralIndex>=0, AipsError);
	    SpectralCoordinate
	      spectralCoord=
	      low0.coordinates().spectralCoordinate(spectralIndex);
	    Vector<std::string> units(1); units = "Hz";
	    spectralCoord.setWorldAxisUnits(units);	
	    Vector<double> spectralWorld(1);
	    Vector<double> spectralPixel(1);
	    spectralPixel(0) = 0;
	    spectralCoord.toWorld(spectralWorld, spectralPixel);  
	    double freq  = spectralWorld(0);
	    qFreq = Quantity( freq, "Hz" );
	  }
	  std::string band;
	  PBMath::CommonPB whichPB;
	  std::string pbName;
	  // get freq from coordinates
	  PBMath::whichCommonPBtoUse (myTelescope, qFreq, band, whichPB, 
				      pbName);
	  if (whichPB  == PBMath::UNKNOWN) {
	    this->unlock();
	    os << LogIO::SEVERE << "Unknown telescope for PB type: " 
	       << myTelescope << LogIO::EXCEPTION;
	    return false;
	  }
	  myPBp = new PBMath(whichPB);
	} else {
	  // get the PB from the vpTable
	  Table vpTable( vpTableStr_p );
	  ScalarColumn<TableRecord> recCol(vpTable, (std::string)"pbdescription");
	  myPBp = new PBMath(recCol(0));
	}
	AlwaysAssert((myPBp != 0), AipsError);
      }

      // regrid the single dish image
      TempImage<float> low(high.shape(), high.coordinates());
      {
	IPosition axes(2,0,1);
	if(high.shape().nelements() >2){
	  int spectralAxisIndex=high.coordinates().
	    findCoordinate(Coordinate::SPECTRAL);
	  if(spectralAxisIndex > -1){
	    axes.resize(3);
	    axes(0)=0;
	    axes(1)=1;
	    axes(2)=spectralAxisIndex+1;
	  }
	}
	ImageRegrid<float> ir;
	ir.regrid(low, Interpolate2D::LINEAR, axes, low0);
      }
    
      // get image center direction (needed for SD PB, which is needed for
      // the high res Fourier weight image
      MDirection wcenter;  
      {
	int directionIndex=
	  high.coordinates().findCoordinate(Coordinate::DIRECTION);
	AlwaysAssert(directionIndex>=0, AipsError);
	DirectionCoordinate
	  directionCoord=high.coordinates().directionCoordinate(directionIndex);
	Vector<double> pcenter(2);
	pcenter(0) = high.shape()(0)/2;
	pcenter(1) = high.shape()(1)/2;    
	directionCoord.toWorld( wcenter, pcenter );
      }
      
      // make the weight image for high res Fourier plane:  1 - normalized(FT(sd_PB))
      IPosition myshap(high.shape());
      for( unsigned int k=2; k< myshap.nelements(); ++k){
	myshap(k)=1;
      }
      
      TempImage<Complex> cweight(myshap, high.coordinates());
      if(lowPSF=="") {
	os << LogIO::NORMAL // Loglevel INFO
           << "Using primary beam to determine weighting.\n" << LogIO::POST;
	if((lBeam.nelements()==0) || 
	   (lBeam.nelements()>0)&&(lBeam(0).get("arcsec").getValue()==0.0)) {
	  cweight.set(1.0);
	  if (myPBp != 0) {
	    myPBp->applyPB(cweight, cweight, wcenter, Quantity(0.0, "deg"), 
			   BeamSquint::NONE);
	  
	    TempImage<float> lowpsf0(cweight.shape(), cweight.coordinates());
	    
	    os << LogIO::NORMAL // Loglevel INFO
               << "Determining scaling from SD Primary Beam.\n"
	       << LogIO::POST;
	    lBeam.resize(3);
	    StokesImageUtil::To(lowpsf0, cweight);
	    StokesImageUtil::FitGaussianPSF(lowpsf0, 
					    lBeam(0), lBeam(1), lBeam(2)); 
	  }
	  delete myPBp;
	}
	else{
	  os << LogIO::NORMAL // Loglevel INFO
             << "Determining scaling from SD restoring beam.\n"
	     << LogIO::POST;
	  TempImage<float> lowpsf0(cweight.shape(), cweight.coordinates());
	  lowpsf0.set(0.0);
	  IPosition center(4, int((cweight.shape()(0)/4)*2),
			   int((cweight.shape()(1)/4)*2),0,0);
	  lowpsf0.putAt(1.0, center);
	  StokesImageUtil::Convolve(lowpsf0, lBeam(0), lBeam(1),
				    lBeam(2), false);
	  StokesImageUtil::From(cweight, lowpsf0);

	}
      }
      else {
	os << LogIO::NORMAL // Loglevel INFO
           << "Using specified low resolution PSF to determine weighting.\n" 
	   << LogIO::POST;
	// regrid the single dish psf
	PagedImage<float> lowpsfDisk(lowPSF);
	IPosition lshape(lowpsfDisk.shape());
	lshape.resize(4);
	lshape(2)=1; lshape(3)=1;
	TempImage<float>lowpsf0(lshape,lowpsfDisk.coordinates());
	IPosition blc(lowpsfDisk.shape());
	IPosition trc(lowpsfDisk.shape());
	blc(0)=0; blc(1)=0;
	trc(0)=lowpsfDisk.shape()(0)-1;
	trc(1)=lowpsfDisk.shape()(1)-1;
	for( unsigned int k=2; k < lowpsfDisk.shape().nelements(); ++k){
	  blc(k)=0; trc(k)=0;	  	  
	}// taking first plane
	Slicer sl(blc, trc, Slicer::endIsLast);
	lowpsf0.copyData(SubImage<float>(lowpsfDisk, sl, false));
	TempImage<float> lowpsf(myshap, high.coordinates());
	{
	  ImageRegrid<float> ir;
	  IPosition axes(2,0,1);   // if its a cube, regrid the spectral too
	  ir.regrid(lowpsf, Interpolate2D::LINEAR, axes, lowpsf0);
	}
	if((lBeam.nelements()==0) || 
	   (lBeam.nelements()>0)&&(lBeam(0).get("arcsec").getValue()==0.0)) {
	  os << LogIO::NORMAL // Loglevel INFO
             << "Determining scaling from low resolution PSF.\n" << LogIO::POST;
	  lBeam.resize(3);
	  StokesImageUtil::FitGaussianPSF(lowpsf0, lBeam(0), lBeam(1), lBeam(2));
	}
	StokesImageUtil::From(cweight, lowpsf);
      }
      LatticeFFT::cfft2d( cweight );
      LatticeExprNode node = max( cweight );
      float fmax = abs(node.getComplex());
      cweight.copyData(  (LatticeExpr<Complex>)( 1.0f - cweight/fmax ) );
      
      // FT high res image
      TempImage<Complex> cimagehigh(high.shape(), high.coordinates() );
      StokesImageUtil::From(cimagehigh, high);
      LatticeFFT::cfft2d( cimagehigh );
      
      // FT low res image
      TempImage<Complex> cimagelow(high.shape(), high.coordinates() );
      StokesImageUtil::From(cimagelow, low);
      LatticeFFT::cfft2d( cimagelow );


      // This factor comes from the beam volumes
      if(sdScale_p!=1.0)
        os << LogIO::NORMAL // Loglevel INFO
           << "Multiplying single dish data by user specified factor"
           << sdScale_p << ".\n" << LogIO::POST;
      float sdScaling  = sdScale_p;
      if((hBeam(0).get("arcsec").getValue()>0.0)
	 &&(hBeam(1).get("arcsec").getValue()>0.0)&&
       (lBeam(0).get("arcsec").getValue()>0.0)&&
	 (lBeam(1).get("arcsec").getValue()>0.0)) {
	float beamFactor=
	  hBeam(0).get("arcsec").getValue()*hBeam(1).get("arcsec").getValue()/
	  (lBeam(0).get("arcsec").getValue()*lBeam(1).get("arcsec").getValue());
	os << LogIO::NORMAL // Loglevel INFO
           << "Applying additional scaling for ratio of the volumes of the high to the low resolution images : "
	   <<  beamFactor << ".\n" << LogIO::POST;
	sdScaling*=beamFactor;
      }
      else {
	os << LogIO::WARN << "Insufficient information to scale correctly.\n" 
	   << LogIO::POST;
      }

      // combine high and low res, appropriately normalized, in Fourier
      // plane. The vital point to remember is that cimagelow is already
      // multiplied by 1-cweight so we only need adjust for the ratio of beam
      // volumes
      Vector<int> extraAxes(cimagehigh.shape().nelements()-2);
      if(extraAxes.nelements() > 0){
	
	if(extraAxes.nelements() ==2){
	  int n3=cimagehigh.shape()(2);
	  int n4=cimagehigh.shape()(3);
	  IPosition blc(cimagehigh.shape());
	  IPosition trc(cimagehigh.shape());
	  blc(0)=0; blc(1)=0;
	  trc(0)=cimagehigh.shape()(0)-1;
	  trc(1)=cimagehigh.shape()(1)-1;
	  for (int j=0; j < n3; ++j){
	    for (int k=0; k < n4 ; ++k){
	      blc(2)=j; trc(2)=j;
	      blc(3)=k; trc(3)=k;
	      Slicer sl(blc, trc, Slicer::endIsLast);
	      SubImage<Complex> cimagehighSub(cimagehigh, sl, true);
	      SubImage<Complex> cimagelowSub(cimagelow, sl, true);
	      cimagehighSub.copyData(  (LatticeExpr<Complex>)((cimagehighSub * cweight + cimagelowSub * sdScaling)));
	    }
	  }
	}
      }
      else{
	cimagehigh.copyData(  
			    (LatticeExpr<Complex>)((cimagehigh * cweight 
						    + cimagelow * sdScaling)));
      }
      // FT back to image plane
      LatticeFFT::cfft2d( cimagehigh, false);
    
      // write to output image
      PagedImage<float> featherImage(high.shape(), high.coordinates(), image );
      StokesImageUtil::To(featherImage, cimagehigh);
      ImageUtilities::copyMiscellaneous(featherImage, high);

      try{
      { // write data processing history into image logtable
	LoggerHolder imagelog (false);
	LogSink& sink = imagelog.sink();
	LogOrigin lor(std::string("imager"), std::string("feather()"));
	LogMessage msg(lor);
	if (ms_p != nullptr) {
	  std::string info = "MeasurementSet is " + ms_p->tableName() + "\n";
	  sink.postLocally(msg.message(info));
	  ROMSHistoryColumns msHis(ms_p->history());
	  if (msHis.nrow()>0) {
	    ostringstream oos;
	    unsigned int nmessages = msHis.time().nrow();
	    for (unsigned int i=0; i < nmessages; ++i) {
	      oos << frmtTime((msHis.time())(i))
		  << "  HISTORY " << (msHis.origin())(i);
	      oos << (msHis.message())(i)
		  << endl;
	    }
	    std::string historyline = oos.str();
	    sink.postLocally(msg.message(historyline));
	  }
	}
	ostringstream oos;
	oos << endl << "Imager::feather() input paramaters:" << endl
	    << "Feathered image =      '" << image   << "'" << endl
	    << "High resolution image ='" << highRes << "'" << endl
	    << "Low resolution image = '" << lowRes  << "'" << endl
	    << "Low resolution PSF =   '" << lowPSF  << "'" << endl << endl;
	std::string inputs = oos.str();
	sink.postLocally(msg.message(inputs));
	imagelog.flush();

	LoggerHolder& log = featherImage.logger();
	log.append(imagelog);
	lh.flush();
	log.append(lh);
	log.flush();
      }
      }catch(exception& x){

	os << LogIO::WARN << "Caught exception: " << x.what()
       << LogIO::POST;
	//os << LogIO::SEVERE << "Can it be that your MS/HISTORY table has gotten corrupted ? \n you may consider deleting all the rows from this table"
	// <<LogIO::POST; 
	//continue and wrap up

      }
      catch(...){
	os << LogIO::SEVERE << "your MS/HISTORY table may be corrupted;  you may consider deleting all the rows from this table" << LogIO::POST;

      }
    }
  
    if(noStokes){
      TableUtil::deleteTable(outHighRes);
      TableUtil::deleteTable(outLowRes);
    }
    return true;
  } catch (AipsError x) {
    os << LogIO::SEVERE << "Caught exception: " << x.getMesg()
       << LogIO::EXCEPTION;
    return false;
  } 
  
  return true;
}



bool Imager::linearmosaic(const std::string& mosaic,
			  const std::string& fluxscale,
			  const std::string& sensitivity,
			  const Vector<std::string>& images,
			  const Vector<int>& fieldids)

{
  if(!valid()) return false;
  LogIO os(LogOrigin("imager", "linearmosaic()", WHERE));
  try{
    if(mosaic=="") {
      os << LogIO::SEVERE << "Need name for mosaic image" << LogIO::POST;
      return false;
    }
    if(!Table::isWritable( mosaic )) {
      make( mosaic );
    }
    if (images.nelements() == 0) {
      os << LogIO::SEVERE << "Need names of images to mosaic" << LogIO::POST;
      return false;
    }
    if (images.nelements() != fieldids.nelements()) {
      os << LogIO::SEVERE << "number of fieldids doesn\'t match the" 
	 << " number of images" << LogIO::POST;
      return false;
    }
    
    double meminMB=double(HostInfo::memoryTotal(true))/1024.0;
    PagedImage<float> mosaicImage( mosaic );
    CoordinateSystem cs=mosaicImage.coordinates();
    std::string err;
    //for some reason subimages below  fail if they are in some frames like BARY
    if(CoordinateUtil::setSpectralConversion(err, cs, "LSRK")){
      mosaicImage.setCoordinateInfo(cs);
    }
    mosaicImage.set(0.0);
    TempImage<float>  numerator( TiledShape(mosaicImage.shape(), mosaicImage.niceCursorShape()), mosaicImage.coordinates(), meminMB/2.0);
    numerator.set(0.0);
    TempImage<float>  denominator( TiledShape(mosaicImage.shape(), mosaicImage.niceCursorShape()), mosaicImage.coordinates(), meminMB/2.0);
    denominator.set(0.0);
    ImageRegrid<float> regridder;
    
    ROMSColumns msc(*ms_p);
    for (unsigned int i=0; i < images.nelements(); ++i) {
      if(!Table::isReadable(images(i))) {   
	os << LogIO::SEVERE << "Image " << images(i) << 
	  " is not readable" << LogIO::POST;
	return false;
      }
      
      PagedImage<float> smallImagedisk( images(i) );
      cs=smallImagedisk.coordinates();
      //for some reason subimages below  fail if they are in some frames like BARY
      if(!CoordinateUtil::setSpectralConversion(err, cs, "LSRK")){
	cs=smallImagedisk.coordinates();
      }
      
      TempImage<float> smallImage(smallImagedisk.shape(), cs, meminMB/8.0);
      smallImage.copyData(smallImagedisk);
      IPosition iblc(smallImage.shape().nelements(),0);
      IPosition itrc(smallImage.shape());
      itrc=itrc-int(1);
      
      LCBox lbox(iblc, itrc, smallImage.shape());
      ImageRegion imagreg(WCBox(lbox, cs) );
      try{
	// accumulate the images
	SubImage<float> subNum;
	SubImage<float> subDen;
	try{
	  subNum=SubImage<float>(numerator, imagreg, true);
	  subDen=SubImage<float>(denominator, imagreg, true);
	}
	catch(...){
	  //Failed to make a subimage let us use the full image
	  subNum=SubImage<float>(numerator, true);
	  subDen=SubImage<float>(denominator, true);
	  
	}
	
	
	
	TempImage<float> fullImage(subNum.shape(), subNum.coordinates(), meminMB/8.0);
	
	os  << "Processing Image " << images(i)  << LogIO::POST;
	
	regridder.regrid( fullImage, Interpolate2D::LINEAR,
			  IPosition(2,0,1), smallImage );
	
	TempImage<float>  PB( subNum.shape(), subNum.coordinates(), meminMB/8.0);
	PB.set(1.0);
	
	MDirection pointingDirection = msc.field().phaseDirMeas( fieldids(i) );
	
	Quantity pa(0.0, "deg");
	pbguts ( PB, PB, pointingDirection, pa);
	
	fullImage.copyData( (LatticeExpr<float>) (fullImage *  PB ) );
	subNum.copyData( (LatticeExpr<float>) (subNum + fullImage) );
	subDen.copyData( (LatticeExpr<float>) (subDen + (PB*PB)) );
	
      }
      catch (AipsError x) {
	os << LogIO::WARN<< "Caught exception while processing  " << images(i) 
	   << "\n"<< x.getMesg()
	   << LogIO::POST;
	continue;
      } 
      catch(...){
	os << LogIO::WARN << "Unknown error processing " << images(i) << LogIO::POST; 
	continue;
      }
    }
    
    LatticeExprNode LEN = max( denominator );
    float dMax =  LEN.getFloat();
    
    
    if (scaleType_p == "SAULT") {
      
      // truncate denominator at ggSMin1
      denominator.copyData( (LatticeExpr<float>)
			    (iif(denominator < (dMax * constPB_p), dMax, 
				 denominator) ) );
      
      if (fluxscale != "") {
	clone( mosaic, fluxscale );
	
	PagedImage<float> fluxscaleImage( fluxscale );
	fluxscaleImage.copyData( (LatticeExpr<float>)
				 (iif(denominator < (dMax*minPB_p), 0.0,
				      (dMax*minPB_p)/(denominator) )) );
	fluxscaleImage.copyData( (LatticeExpr<float>)
				 (iif(denominator > (dMax*constPB_p), 1.0,
				      (fluxscaleImage) )) );
	mosaicImage.copyData( (LatticeExpr<float>)(iif(denominator > (dMax*minPB_p),
						       (numerator/denominator), 0)) );
      }
    } else {
      mosaicImage.copyData( (LatticeExpr<float>)(iif(denominator > (dMax*minPB_p),
						     (numerator/denominator), 0)) );
      if (fluxscale != "") {
	clone(mosaic, fluxscale );
	PagedImage<float> fluxscaleImage( fluxscale );
	fluxscaleImage.copyData( (LatticeExpr<float>)( 1.0 ) );
      }
    }
    if (sensitivity != "") {
      clone(mosaic, sensitivity);
      PagedImage<float> sensitivityImage( sensitivity );
      sensitivityImage.copyData( (LatticeExpr<float>)( denominator/dMax ));
    }
  }
  catch (AipsError x) {
    os << LogIO::SEVERE << "Caught exception: " << x.getMesg()
       << LogIO::POST;
    return false;
  } 
  return true;
}

// Weight the MeasurementSet
bool Imager::weight(const std::string& type, const std::string& rmode,
                 const Quantity& noise, const double robust,
                 const Quantity& fieldofview,
		    const int npixels, const bool multiField)
{
  if(!valid()) return false;
  logSink_p.clearLocally();
  LogIO os(LogOrigin("imager", "weight()"),logSink_p);
  
  this->lock();
  try {
    
    os << LogIO::NORMAL // Loglevel INFO
       << "Weighting MS: Imaging weights will be changed" << LogIO::POST;
    
    if (type=="natural") {
      os << LogIO::NORMAL // Loglevel INFO
         << "Natural weighting" << LogIO::POST;
      imwgt_p=VisImagingWeight("natural");
    }
    else if(type=="superuniform"){
      if(!assertDefinedImageParameters()) return false;
      int actualNpix=npixels;
      if(actualNpix <=0)
	actualNpix=3;
      os << LogIO::NORMAL // Loglevel INFO
         << "SuperUniform weighting over a square cell spanning [" 
	 << -actualNpix 
	 << ", " << actualNpix << "] in the uv plane" << LogIO::POST;
      imwgt_p=VisImagingWeight(*rvi_p, rmode, noise, robust, nx_p, 
                               ny_p, mcellx_p, mcelly_p, actualNpix, 
                               actualNpix, multiField);
    }
    else if ((type=="robust")||(type=="uniform")||(type=="briggs")) {
      if(!assertDefinedImageParameters()) return false;
      Quantity actualFieldOfView(fieldofview);
      int actualNPixels(npixels);
      std::string wtype;
      if(type=="briggs") {
        wtype = "Briggs";
      }
      else {
        wtype = "Uniform";
      }
      if(actualFieldOfView.get().getValue()==0.0&&actualNPixels==0) {
        actualNPixels=nx_p;
        actualFieldOfView=Quantity(actualNPixels*mcellx_p.get("rad").getValue(),
								   "rad");
        os << LogIO::NORMAL // Loglevel INFO
           << wtype
           << " weighting: sidelobes will be suppressed over full image"
           << LogIO::POST;
      }
      else if(actualFieldOfView.get().getValue()>0.0&&actualNPixels==0) {
        actualNPixels=nx_p;
        os << LogIO::NORMAL // Loglevel INFO
           << wtype
           << " weighting: sidelobes will be suppressed over specified field of view: "
           << actualFieldOfView.get("arcsec").getValue() << " arcsec" << LogIO::POST;
      }
      else if(actualFieldOfView.get().getValue()==0.0&&actualNPixels>0) {
        actualFieldOfView=Quantity(actualNPixels*mcellx_p.get("rad").getValue(),
								   "rad");
        os << LogIO::NORMAL // Loglevel INFO
           << wtype
           << " weighting: sidelobes will be suppressed over full image field of view: "
           << actualFieldOfView.get("arcsec").getValue() << " arcsec" << LogIO::POST;
      }
      else {
        os << LogIO::NORMAL // Loglevel INFO
           << wtype
           << " weighting: sidelobes will be suppressed over specified field of view: "
           << actualFieldOfView.get("arcsec").getValue() << " arcsec" << LogIO::POST;
      }
      os << LogIO::DEBUG1
         << "Weighting used " << actualNPixels << " uv pixels."
         << LogIO::POST;
      Quantity actualCellSize(actualFieldOfView.get("rad").getValue()/actualNPixels, "rad");

      imwgt_p=VisImagingWeight(*rvi_p, rmode, noise, robust, 
                               actualNPixels, actualNPixels, actualCellSize, 
                               actualCellSize, 0, 0, multiField);
      
    }
    else if (type=="radial") {
      os << "Radial weighting" << LogIO::POST;
      imwgt_p=VisImagingWeight("radial");
    }
    else {
      this->unlock();
      os << LogIO::SEVERE << "Unknown weighting " << type
         << LogIO::EXCEPTION;    
      return false;
    }
    
      rvi_p->useImagingWeight(imwgt_p);
    
    // Beam is no longer valid
    beamValid_p=false;
    destroySkyEquation();
    this->writeHistory(os);
    this->unlock();
    return true;
  } catch (AipsError x) {
    this->unlock();
    os << LogIO::SEVERE << "Caught exception: " << x.getMesg()
       << LogIO::EXCEPTION;
    return false;
  } 
  
  return true;
}



// Filter the MeasurementSet
bool Imager::filter(const std::string& type, const Quantity& bmaj,
		 const Quantity& bmin, const Quantity& bpa)
{
  if(!valid()) return false;
  logSink_p.clearLocally();
  LogIO os(LogOrigin("imager", "filter()"),logSink_p);
  
  this->lock();
  try {
      
    os << LogIO::NORMAL // Loglevel INFO
       << "Imaging weights will be tapered" << LogIO::POST;
    imwgt_p.setFilter(type, bmaj, bmin, bpa);
    rvi_p->useImagingWeight(imwgt_p);
      
    // Beam is no longer valid
    beamValid_p=false;
    destroySkyEquation();
    this->writeHistory(os);
    this->unlock();
    return true;
  } catch (AipsError x) {
    this->unlock();
    throw(x);
    return false;
  } 
  
  return true;
}


// Implement a uv range
bool Imager::uvrange(const double& uvmin, const double& uvmax)
{
  if(!valid()) return false;
  logSink_p.clearLocally();
  LogIO os(LogOrigin("imager", "uvrange()"),logSink_p);
  
  try {
    os << LogIO::NORMAL // Loglevel INFO
       << "Selecting data according to  uvrange: setdata will reset this selection"
       << LogIO::POST;

    double auvmin(uvmin);
    double auvmax(uvmax);

    if(auvmax<=0.0) auvmax=1e10;
    if(auvmax>auvmin&&(auvmin>=0.0)) {
      os << LogIO::NORMAL // Loglevel INFO
         << "Allowed uv range: " << auvmin << " to " << auvmax
	 << " wavelengths" << LogIO::POST;
    }
    else {
      os << LogIO::SEVERE << "Invalid uvmin and uvmax: "
	 << auvmin << ", " << auvmax
	 << LogIO::EXCEPTION;
      return false;
    }
    Vector<double> freq;
    ostringstream strUVmax, strUVmin, ostrInvLambda;

    this->lock();
      
    if(mssel_p == nullptr){ os << "Please setdata first before using uvrange " << LogIO::POST; return false; }


     // use the average wavelength for the selected windows to convert
     // uv-distance from lambda to meters
     ostringstream spwsel;
     spwsel << "select from $1 where ROWID() IN [";
     for(unsigned int i=0; i < dataspectralwindowids_p.nelements(); ++i) {
	 if (i > 0) spwsel << ", ";
	 spwsel << dataspectralwindowids_p(i);
     }
     spwsel << "]";

     MSSpectralWindow msspw(tableCommand(spwsel.str(), 
					 mssel_p->spectralWindow()).table());
     ROMSSpWindowColumns spwc(msspw);

     // This averaging scheme will work even if the spectral windows are
     // of different sizes.  Note, however, that using an average wavelength
     // may not be a good choice when the total range in frequency is 
     // large (e.g. mfs across double sidebands).
     unsigned int nrows = msspw.nrow();
     double ftot = 0.0;
     int nchan = 0;
     for(unsigned int i=0; i < nrows; ++i) {
	 nchan += (spwc.numChan())(i);
	 ftot += sum((spwc.chanFreq())(i));
     }
     double invLambda=ftot/(nchan*C::c);

     // This is message may not be helpful as mfs is set with setimage()
     // which may sometimes get called after uvrange()
     if (nrows > 1 && imageMode_p=="MFS") {
 	 os << LogIO::WARN 
 	    << "When using mfs over a broad range of frequencies, It is more "
 	    << "accurate to " << endl 
 	    << "constrain uv-ranges using setdata(); try: " << endl 
 	    << "  msselect='(SQUARE(UVW[1]) + SQUARE(UVW[2])) > uvmin && "
 	    << "(SQUARE(UVW[1]) + SQUARE(UVW[2])) < uvmax'" << endl
 	    << "where [uvmin, uvmax] is the range given in meters." 
 	    << LogIO::POST;
     }

     invLambda=invLambda*invLambda;
     auvmax=auvmax*auvmax;
     auvmin=auvmin*auvmin;
     strUVmax << auvmax; 
     strUVmin << auvmin;
     ostrInvLambda << invLambda; 
     std::string strInvLambda=ostrInvLambda.str();
     MeasurementSet* mssel_p2;

     // Apply the TAQL selection string, to remake the selected MS
     std::string parseString="select from $1 where (SQUARE(UVW[1]) + SQUARE(UVW[2]))*" + strInvLambda + " > " + strUVmin.str() + " &&  (SQUARE(UVW[1]) + SQUARE(UVW[2]))*" + strInvLambda + " < " + strUVmax.str() ;

     mssel_p2=new MeasurementSet(tableCommand(parseString,*mssel_p).table());
     AlwaysAssert(mssel_p2, AipsError);
     // Rename the selected MS as */SELECTED_UVRANGE
     //mssel_p2->rename(msname_p+"/SELECTED_UVRANGE", Table::Scratch);
      
     if (mssel_p2->nrow()==0) {
	 os << LogIO::WARN
	    << "Selection string results in empty MS: "
	    << "reverting to sorted MeasurementSet"
	    << LogIO::POST;
	 delete mssel_p2;
     } else {
       if (mssel_p != nullptr) {
	     os << LogIO::NORMAL // Loglevel INFO
                << "By UVRANGE selection previously selected number of rows "
                << mssel_p->nrow() << "  are now reduced to "
                << mssel_p2->nrow() << LogIO::POST; 
	     //delete mssel_p; 
	     mssel_p.reset(mssel_p2);
	     mssel_p->flush();
	 }
     }
      
     
     this->makeVisSet(*mssel_p);
     AlwaysAssert(rvi_p, AipsError);

     // NOW WE HAVE TO REDO THE VELOCITY INFO FOR visiter AS IN SETDATA

     this->selectDataChannel(dataspectralwindowids_p, dataMode_p,
                             dataNchan_p, dataStart_p, dataStep_p,
                             mDataStart_p, mDataStep_p);

     this->writeHistory(os);
     this->unlock();
     
     // Beam is no longer valid
     beamValid_p=false;
     return true;
  } catch (AipsError x) {
    this->unlock();
    throw(x);
    return false;
  } 
  return true;
}

// Find the sensitivity
bool Imager::sensitivity(Quantity& pointsourcesens, double& relativesens,
		      double& sumwt)
{
  if(!valid()) return false;
  LogIO os(LogOrigin("imager", "sensitivity()", WHERE));
  
  try {
    
    os << LogIO::NORMAL // Loglevel INFO
       << "Calculating sensitivity from imaging weights and from SIGMA column"
       << LogIO::POST;
    os << LogIO::NORMAL // Loglevel INFO
       << "(assuming that SIGMA column is correct, otherwise scale appropriately)"
       << LogIO::POST;
    
    this->lock();
    VisSetUtil::Sensitivity(*rvi_p, pointsourcesens, relativesens, sumwt);
    os << LogIO::NORMAL << "RMS Point source sensitivity  : " // Loglevel INFO
       << pointsourcesens.get("Jy").getValue() << " Jy/beam"
       << LogIO::POST;
    os << LogIO::NORMAL // Loglevel INFO
       << "Relative to natural weighting : " << relativesens << LogIO::POST;
    os << LogIO::NORMAL // Loglevel INFO
       << "Sum of weights                : " << sumwt << LogIO::POST;
    this->unlock();
    return true;
  } catch (AipsError x) {
    this->unlock();
    throw(x);
    return false;
  } 
  return true;
}

// Calculate various sorts of image. Only one image
// can be calculated at a time. The complex Image make
// be retained if a name is given. This does not use
// the SkyEquation.
bool Imager::makeimage(const std::string& type, const std::string& image,
                       const std::string& compleximage, const bool verbose)
{
#ifdef PABLO_IO
  traceEvent(1,"Entering Imager::makeimage",23);
#endif
  
  if(!valid()) 
    {

#ifdef PABLO_IO
      traceEvent(1,"Exiting Imager::makeimage",22);
#endif

      return false;
    }
  LogIO os(LogOrigin("imager", "makeimage()", WHERE));
  
  this->lock();
  try {
    if(!assertDefinedImageParameters())
      {

#ifdef PABLO_IO
	traceEvent(1,"Exiting Imager::makeimage",22);
#endif

	return false;
      }
    
    os << LogIO::NORMAL // Loglevel INFO
       << "Calculating image (without full skyequation)" << LogIO::POST;
    
    FTMachine::Type seType(FTMachine::OBSERVED);
    bool doSD(false);

    if(type=="observed") {
      seType=FTMachine::OBSERVED;
      os << LogIO::NORMAL // Loglevel INFO
         << "Making dirty image from " << type << " data "
	 << LogIO::POST;
    }
    else if (type=="model") {
      if(rvi_p->msColumns().modelData().isNull())
	os << LogIO::SEVERE
           << "Cannot make model image without scratch model-data column "
	   << LogIO::EXCEPTION;
      seType=FTMachine::MODEL;
      os << LogIO::NORMAL // Loglevel INFO
         << "Making dirty image from " << type << " data "
	 << LogIO::POST;
    }
    else if (type=="corrected") {
      seType=FTMachine::CORRECTED;
      os << LogIO::NORMAL // Loglevel INFO
         << "Making dirty image from " << type << " data "
	 << LogIO::POST;
    }
    else if (type=="psf") {
      seType=FTMachine::PSF;
      if(rvi_p->msColumns().modelData().isNull())
	os << "Cannot make psf image without scratch model-data column for now"
	   << LogIO::EXCEPTION;
      os << "Making point spread function "
	 << LogIO::POST;
    }
    else if (type=="residual") {
      if(rvi_p->msColumns().modelData().isNull())
	os << LogIO::SEVERE
           << "Cannot make residual image without scratch model-data column "
	   << LogIO::EXCEPTION;
      seType=FTMachine::RESIDUAL;
      os << LogIO::NORMAL // Loglevel INFO
         << "Making dirty image from " << type << " data "
	 << LogIO::POST;
    }
    else if (type=="singledish-observed") {
      doSD = true;
      seType=FTMachine::OBSERVED;
      os << LogIO::NORMAL // Loglevel INFO
         << "Making single dish image from observed data" << LogIO::POST;
    }
    else if (type=="singledish") {
      doSD = true;
      seType=FTMachine::CORRECTED;
      os << LogIO::NORMAL // Loglevel INFO
         << "Making single dish image from corrected data" << LogIO::POST;
    }
    else if (type=="coverage") {
      doSD = true;
      seType=FTMachine::COVERAGE;
      os << LogIO::NORMAL // Loglevel PROGRESS
         << "Making single dish coverage function "
	 << LogIO::POST;
    }
    else if (type=="holography") {
      doSD = true;
      seType=FTMachine::CORRECTED;
      os << LogIO::NORMAL // Loglevel INFO
         << "Making complex holographic image from corrected data "
	 << LogIO::POST;
    }
    else if (type=="holography-observed") {
      doSD = true;
      seType=FTMachine::OBSERVED;
      os << LogIO::NORMAL // Loglevel INFO
         << "Making complex holographic image from observed data "
	 << LogIO::POST;
    }
    else if (type=="pb"){
      if ( ! doVP_p ) {
        if( ftmachine_p == "pbwproject" ){
	   os << LogIO::WARN << "Using pb from ft-machines" << LogIO::POST;
	}
	else{
	  this->unlock();
	  os << LogIO::SEVERE << 
	    "Must invoke setvp() first in order to make its image" 
	     << LogIO::EXCEPTION;
	  return false;
	}
      }
      CoordinateSystem coordsys;
      //imagecoordinates(coordsys, verbose);
      imagecoordinates2(coordsys, verbose);
      if (doDefaultVP_p) {
	if(telescope_p!=""){
	  ObsInfo myobsinfo=this->latestObsInfo();
	  myobsinfo.setTelescope(telescope_p);
	  coordsys.setObsInfo(myobsinfo);
	  
	}
	else{
	  telescope_p=coordsys.obsInfo().telescope();
	}
	this->unlock();
	ROMSAntennaColumns ac(ms_p->antenna());
	double dishDiam=ac.dishDiameter()(0);
        return this->makePBImage(coordsys, telescope_p, image, false, dishDiam);
      }
      else{
	Table vpTable(vpTableStr_p);
	this->unlock();
        return this->makePBImage(coordsys, vpTable, image);	
      }

    }
    else {
      this->unlock();
      os << LogIO::SEVERE << "Unknown image type " << type << LogIO::EXCEPTION;

#ifdef PABLO_IO
      traceEvent(1,"Exiting Imager::makeimage",22);
#endif  

      return false;
    }

    if(doSD && (ftmachine_p == "ft")){
      os << LogIO::SEVERE
         << "To make single dish images, ftmachine in setoptions must be set to either sd or both"
	 << LogIO::EXCEPTION;
    }
    
    // Now make the images. If we didn't specify the names then
    // delete on exit.
    std::string imageName(image);
    if(image=="") {
      imageName=Imager::imageName()+".image";
    }
    os << LogIO::NORMAL << "Image is : " << imageName << LogIO::POST; // Loglevel INFO
    bool keepImage=(image!="");
    bool keepComplexImage=(compleximage!="")||(type=="holography")||(type=="holography-observed");
    std::string cImageName(compleximage);

    if(compleximage=="") {
      cImageName=imageName+".compleximage";
    }

    if(keepComplexImage) {
      os << "Retaining complex image: " << compleximage << LogIO::POST;
    }

    CoordinateSystem imagecoords;
    //if(!imagecoordinates(imagecoords, false))
    if(!imagecoordinates2(imagecoords, false))
      {

#ifdef PABLO_IO
	traceEvent(1,"Exiting Imager::makeimage",22);
#endif  

	return false;
      }
    make(imageName);
    PagedImage<float> imageImage(imageName);
    imageImage.set(0.0);
    imageImage.table().markForDelete();
    
    // Now set up the tile size, here we guess only
    IPosition cimageShape(imageshape());
    int tilex=32;
    if(imageTileVol_p >0){
      tilex=static_cast<int>(ceil(sqrt(imageTileVol_p/min(4,
                                                          cimageShape(2))/min(32,
                                                                              cimageShape(3)))));
      if(tilex >0){
	if(tilex > min(int(cimageShape(0)), int(cimageShape(1))))
	  tilex=min(int(cimageShape(0)), int(cimageShape(1)));
	else
	  tilex=cimageShape(0)/int(cimageShape(0)/tilex);
      }
      //Not too small in x-y tile
      if(tilex < 10)
	tilex=10;
   
    }
    IPosition tileShape(4, min(tilex, cimageShape(0)), min(tilex, cimageShape(1)),
			min(4, cimageShape(2)), min(32, cimageShape(3)));
    CoordinateSystem cimagecoords;
    //if(!imagecoordinates(cimagecoords, false))
    if(!imagecoordinates2(cimagecoords, false))
      {

#ifdef PABLO_IO
	traceEvent(1,"Exiting Imager::makeimage",22);
#endif

	return false;
      }
    PagedImage<Complex> cImageImage(TiledShape(cimageShape, tileShape),
				    cimagecoords,
				    cImageName);
    cImageImage.set(Complex(0.0));
    cImageImage.setMaximumCacheSize(cache_p/2);
    cImageImage.table().markForDelete();
    //
    // Add the distance to the object: this is not nice. We should define the
    // coordinates properly.
    //
    Record info(imageImage.miscInfo());
    info.define("distance", distance_p.get("m").getValue());
    cImageImage.setMiscInfo(info);

    
    std::string ftmachine(ftmachine_p);
    if (!ft_p)
      createFTMachine();
    
    // Now make the required image
    Matrix<float> weight;
    ft_p->makeImage(seType, *rvi_p, cImageImage, weight);
    StokesImageUtil::To(imageImage, cImageImage);
    imageImage.setUnits(Unit("Jy/beam"));
    cImageImage.setUnits(Unit("Jy/beam"));
    
    if(keepImage) {
      imageImage.table().unmarkForDelete();
    }
    if(keepComplexImage) {
      cImageImage.table().unmarkForDelete();
    }
    this->unlock();

#ifdef PABLO_IO
    traceEvent(1,"Exiting Imager::makeimage",22);
#endif

    return true;
  } catch (AipsError x) {
    this->unlock();
   
#ifdef PABLO_IO
    traceEvent(1,"Exiting Imager::makeimage",22);
#endif
    throw(x);
    return false;
  }
  catch(...){
    //Unknown exception...
    throw(AipsError("Unknown exception caught ...imager/casa may need to be exited"));
  }
  this->unlock();

#ifdef PABLO_IO
  traceEvent(1,"Exiting Imager::makeimage",22);
#endif

  return true;
}  

// Restore: at least one model must be supplied
bool Imager::restore(const Vector<std::string>& model,
		     const std::string& complist,
		     const Vector<std::string>& image,
		     const Vector<std::string>& residual)
{
  
  if(!valid()) return false;
  LogIO os(LogOrigin("imager", "restore()", WHERE));
  
  this->lock();
  try {
    if(!assertDefinedImageParameters()) return false;
    
    if(image.nelements()>model.nelements()) {
      this->unlock();
      os << LogIO::SEVERE << "Cannot specify more output images than models"
	 << LogIO::EXCEPTION;
      return false;
    }
    else {
      os << LogIO::NORMAL // Loglevel PROGRESS
         << "Restoring " << model.nelements() << " models" << LogIO::POST;
    }

    ///if the skymodel is already set...no need to get rid of the psf and ftmachine state
    //as long as the images match
    if(!redoSkyModel_p){
      bool coordMatch=true;
      for (int thismodel=0;thismodel<int(model.nelements());++thismodel) {
	CoordinateSystem cs=(sm_p->image(thismodel)).coordinates();
	coordMatch= coordMatch || checkCoord(cs, model(thismodel));
      }
      if(!coordMatch)
	destroySkyEquation();
    }
    
    if(redoSkyModel_p){
      Vector<std::string> imageNames(image);
      if(image.nelements()<model.nelements()) {
	imageNames.resize(model.nelements());
	for(int i=0;i<int(model.nelements()); ++i) {
	  imageNames(i)="";
	}
      }
      
      for (int thismodel=0;thismodel<int(model.nelements());++thismodel) {
	if(imageNames(thismodel)=="") {
	  imageNames(thismodel)=model(thismodel)+".restored";
	}
	removeTable(imageNames(thismodel));
	if(imageNames(thismodel)=="") {
	  this->unlock();
	  os << LogIO::SEVERE << "Illegal name for output image "
	     << imageNames(thismodel) << LogIO::EXCEPTION;
	  return false;
	}
	if(!clone(model(thismodel), imageNames(thismodel))) return false;
      }
      
      Vector<std::string> residualNames(residual);
      if(residual.nelements()<model.nelements()) {
	residualNames.resize(model.nelements());
	for(int i=0;i<int(model.nelements());++i) {
	  residualNames(i)="";
	}
      }

      for (int thismodel=0;thismodel<int(model.nelements()); ++thismodel) {
	if(residualNames(thismodel)=="")
	  residualNames(thismodel)=model(thismodel)+".residual";
	removeTable(residualNames(thismodel));
	if(residualNames(thismodel)=="") {
	  this->unlock();
	  os << LogIO::SEVERE << "Illegal name for output residual "
	     << residualNames(thismodel) << LogIO::EXCEPTION;
	  return false;
	}
	if(!clone(model(thismodel), residualNames(thismodel))) return false;
      }
    
      if(beamValid_p) {
	os << LogIO::NORMAL << "Using previous beam fit" << LogIO::POST; // Loglevel INFO
      }
      else {
	os << LogIO::NORMAL // Loglevel INFO
           << "Calculating PSF using current parameters" << LogIO::POST;
	std::string psf;
	psf=imageNames(0)+".psf";
	if(!clone(imageNames(0), psf)) return false;
	Imager::makeimage("psf", psf);
	fitpsf(psf, bmaj_p, bmin_p, bpa_p);
	beamValid_p=true;
      }

      //      if (!se_p)
      if(!createSkyEquation(model, complist)) return false;
      
      addResiduals(residualNames);
    }
    sm_p->solveResiduals(*se_p);
    for (unsigned int k=0 ; k < residuals_p.nelements(); ++k){
      residuals_p[k]->copyData(sm_p->getResidual(k));
    }
    restoreImages(image);
    
    this->unlock();
    return true;
  } catch (AipsError x) {
    this->unlock();
    throw(x);
    return false;
  } 
  this->unlock();
  return true;
}

bool Imager::updateresidual(const Vector<std::string>& model,
		     const std::string& complist,
		     const Vector<std::string>& image,
		     const Vector<std::string>& residual)
{
  
  if(!valid()) return false;
  LogIO os(LogOrigin("imager", "updateresidual()", WHERE));
  
  this->lock();
  try {
    if(!assertDefinedImageParameters()) return false;
    
    if(image.nelements()>model.nelements()) {
      this->unlock();
      os << LogIO::SEVERE << "Cannot specify more output images than models"
	 << LogIO::EXCEPTION;
      return false;
    }
    else {
      os << LogIO::NORMAL // Loglevel PROGRESS
         << "updating and restoring " << model.nelements() << " models" << LogIO::POST;
    }

    if(redoSkyModel_p)
      throw(AipsError("use restore instead of updateresidual"));
    if(!updateSkyModel(model, complist))
	throw(AipsError("Could not do an updateresidual please use restore"));      
    addResiduals(residual);
    for (int thismodel=0;thismodel<int(residuals_p.nelements());++thismodel) {
      if(residuals_p[thismodel] != nullptr)
	sm_p->addResidual(thismodel, *residuals_p[thismodel]);   
    }
    sm_p->solveResiduals(*se_p);
    /*for (uInt k=0 ; k < residuals_p.nelements(); ++k){
      residuals_p[k]->copyData(sm_p->getResidual(k));
    }
    */
    restoreImages(image);
    

    this->unlock();
    return true;
  } catch (AipsError x) {
    this->unlock();
    throw(x);
    return false;
  } 
  this->unlock();
  return true;
}

// Residual
bool Imager::residual(const Vector<std::string>& model,
		      const std::string& complist,
		      const Vector<std::string>& image)
{
  
  if(!valid()) return false;
  LogIO os(LogOrigin("imager", "residual()", WHERE));
  
  this->lock();
  try {
    if(!assertDefinedImageParameters()) return false;
    os << LogIO::NORMAL // Loglevel INFO
       << "Calculating residual image using full sky equation" << LogIO::POST;
    Vector<std::string> theModels=model;

    bool deleteModel=false;

    if(model.nelements()==1 && model[0]=="" && complist != "" 
       && image.nelements()==1){

      //      A component list with no model passed...
      theModels.resize(1);
      theModels[0]="Imager_Scratch_model";
      make(theModels[0]);
      deleteModel=true;
    }

    if(image.nelements()>theModels.nelements()) {
      this->unlock();
      os << LogIO::SEVERE << "Cannot specify more output images than models"
	 << LogIO::EXCEPTION;
      return false;
    }
    else {
      os << LogIO::NORMAL << "Finding residuals for " << theModels.nelements() // Loglevel INFO
	 << " models" << LogIO::POST;
    }
    
    Vector<std::string> imageNames(image);
    if(image.nelements()<theModels.nelements()) {
      imageNames.resize(model.nelements());
      for(int i=int(image.nelements());i<int(theModels.nelements());++i) {
	imageNames(i)="";
      }
    }

    for (int thismodel=0;thismodel<int(theModels.nelements()); ++thismodel) {
      if(imageNames(thismodel)=="")
	imageNames(thismodel)=model(thismodel)+".residual";
      removeTable(imageNames(thismodel));
      if(imageNames(thismodel)=="") {
	this->unlock();
	os << LogIO::SEVERE << "Illegal name for output image "
	   << imageNames(thismodel) << LogIO::EXCEPTION;
	return false;
      }
      if(!clone(theModels(thismodel), imageNames(thismodel))) return false;
    }
    destroySkyEquation();
    if(!createSkyEquation(theModels, complist)) return false;
    
    addResidualsToSkyEquation(imageNames);
    
    sm_p->solveResiduals(*se_p);
    destroySkyEquation();
    if(deleteModel) 
      removeTable(theModels[0]);
    this->unlock();
    return true;
  } catch (AipsError x) {
    this->unlock();
    throw(x);
    return false;
  } 
  this->unlock();
  return true;
}

// Residual
bool Imager::approximatepsf(const std::string& psf)
{
  
  if(!valid()) return false;
  LogIO os(LogOrigin("imager", "approximatepsfs()", WHERE));
  
  this->lock();
  try {
    if(!assertDefinedImageParameters()) return false;
    os << LogIO::NORMAL // Loglevel INFO
       << "Calculating approximate PSFs using full sky equation" << LogIO::POST;
    
 
    if(psf==""){
      this->unlock();
      os << LogIO::SEVERE << "Illegal name for output psf "
	 << psf << LogIO::EXCEPTION;
      return false;
    } 
    removeTable(psf);
    make(psf);
    
    Vector<std::string>onepsf(1,psf);
    // Previous SkyEquation if they exist is not useful
    destroySkyEquation();
    //    if (!se_p)
    // As we are not going to make any use of a useful model and to economize 
    // temporary image...using the psf itself as model...
    // need to change this if you donot destroy the skyequation after you're done.
    if(!createSkyEquation(onepsf)) return false;
    
    sm_p->makeApproxPSFs(*se_p);
    

    PagedImage<float> elpsf(psf);
    elpsf.copyData(sm_p->PSF(0));
    Quantity mbmaj, mbmin, mbpa;
    StokesImageUtil::FitGaussianPSF(elpsf, mbmaj, mbmin, mbpa);
    LatticeExprNode sumPSF = sum(elpsf);
    float volume=sumPSF.getFloat();
    os << LogIO::NORMAL << "Approximate PSF  "  << ": size " // Loglevel INFO
       << mbmaj.get("arcsec").getValue() << " by "
       << mbmin.get("arcsec").getValue() << " (arcsec) at pa " 
       << mbpa.get("deg").getValue() << " (deg)" << endl
       << "and volume = " << volume << " pixels " << LogIO::POST;
    
    
    destroySkyEquation();
    if(ft_p)
      delete ft_p;
    ft_p=0;

    this->unlock();
    return true;
  } catch (AipsError x) {
    this->unlock();
    throw(x);
    return false;
  } 
  this->unlock();
  return true;
}

bool Imager::smooth(const Vector<std::string>& model,
		    const Vector<std::string>& image, bool usefit,
		    Quantity& mbmaj, Quantity& mbmin, Quantity& mbpa,
		    bool normalizeVolume)
{
  if(!valid()) return false;
  LogIO os(LogOrigin("imager", "smooth()", WHERE));
  
  this->lock();
  try {
    if(!assertDefinedImageParameters()) return false;
    
    os << LogIO::NORMAL << "Smoothing image" << LogIO::POST; // Loglevel PROGRESS
    
    if(model.nelements()>0) {
      for ( unsigned int thismodel=0;thismodel<model.nelements(); ++thismodel) {
	if(model(thismodel)=="") {
	  this->unlock();
	  os << LogIO::SEVERE << "Need a name for model " << thismodel << LogIO::POST;
	  return false;
	}
      }
    }
    
    if(image.nelements()>model.nelements()) {
      this->unlock();
      os << LogIO::SEVERE << "Cannot specify more output images than models" << LogIO::POST;
      return false;
    }
    
    if(usefit) {
      if(beamValid_p) {
	os << LogIO::NORMAL << "Using previous beam" << LogIO::POST; // Loglevel INFO
	mbmaj=bmaj_p;
	mbmin=bmin_p;
	mbpa=bpa_p;
      }
      else {
	os << LogIO::NORMAL // Loglevel INFO
           << "Calculating PSF using current parameters" << LogIO::POST;
	std::string psf;
	psf=model(0)+".psf";
	if(!clone(model(0), psf)) return false;
	Imager::makeimage("psf", psf);
	fitpsf(psf, mbmaj, mbmin, mbpa);
	bmaj_p=mbmaj;
	bmin_p=mbmin;
	bpa_p=mbpa;
	beamValid_p=true;
      }
    }
    
    // Smooth all the images
    Vector<std::string> imageNames(image);
    for (int thismodel=0;thismodel<int(image.nelements()); ++thismodel) {
      if(imageNames(thismodel)=="") {
        imageNames(thismodel)=model(thismodel)+".smoothed";
      }
      PagedImage<float> modelImage(model(thismodel));
      PagedImage<float> imageImage(TiledShape(modelImage.shape(),
					      modelImage.niceCursorShape()),
				   modelImage.coordinates(),
				   imageNames(thismodel));
      imageImage.table().markForDelete();
      imageImage.copyData(modelImage);
      StokesImageUtil::Convolve(imageImage, mbmaj, mbmin, mbpa,
				normalizeVolume);
      
      ImageInfo ii = imageImage.imageInfo();
      ii.setRestoringBeam(mbmaj, mbmin, mbpa); 
      imageImage.setImageInfo(ii);
      imageImage.setUnits(Unit("Jy/beam"));
      imageImage.table().unmarkForDelete();
    }
    
    this->unlock();
    return true;
  } catch (AipsError x) {
    this->unlock();
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
    return false;
  } 
  this->unlock();
  return true;
}

// Clean algorithm
bool Imager::clean(const std::string& algorithm,
		   const int niter,
		   const float gain,
		   const Quantity& threshold, 
		   const bool /*displayProgress*/,
		   const Vector<std::string>& model, const Vector<bool>& fixed,
		   const std::string& complist,
		   const Vector<std::string>& mask,
		   const Vector<std::string>& image,
		   const Vector<std::string>& residual,
		   const Vector<std::string>& psfnames,
                   const bool firstrun)
{
#ifdef PABLO_IO
  traceEvent(1,"Entering Imager::clean",22);
#endif
  bool converged=true;



  ROVisibilityIterator::AsyncEnabler enabler (rvi_p);

  if(!valid())
    {

#ifdef PABLO_IO
      traceEvent(1,"Exiting Imager::clean",21);
#endif

      return false;
    }
  logSink_p.clearLocally();
  LogIO os(LogOrigin("imager", "clean()"),logSink_p);
  
  this->lock();
  try {
    if(!assertDefinedImageParameters()) 
      {

#ifdef PABLO_IO
	traceEvent(1,"Exiting Imager::clean",21);
#endif

	return false;
      }
    
    int nmodels=model.nelements();
    os << LogIO::DEBUG1
       << "Found " << nmodels << " specified model images" << LogIO::POST;
    
    if(model.nelements()>0) {
      for (unsigned int thismodel=0;thismodel<model.nelements(); ++thismodel) {
	if(model(thismodel)=="") {
	  this->unlock();
	  os << LogIO::SEVERE << "Need a name for model "
	     << thismodel << LogIO::POST;

#ifdef PABLO_IO
	  traceEvent(1,"Exiting Imager::clean",21);
#endif

	  return false;
	}
      }
    }
    
    Vector<std::string> modelNames=model;
    // Make first image with the required shape and coordinates only if
    // it doesn't exist yet. Otherwise we'll throw an exception later
    if(modelNames(0)=="") modelNames(0)=imageName()+".clean";
    if(!Table::isWritable(modelNames(0))) {
      make(modelNames(0));
    }
    else{
      bool coordMatch=false;
      CoordinateSystem coordsys;
      //imagecoordinates(coordsys, firstrun);
      imagecoordinates2(coordsys, firstrun);
      for (unsigned int modelNum=0; modelNum < modelNames.nelements(); ++modelNum){
	if(Table::isWritable(modelNames(modelNum))){
	  coordMatch= coordMatch || 
	    (this->checkCoord(coordsys, modelNames(modelNum)));
				     
	}
	  
      } 
      if(!coordMatch){
	os << LogIO::WARN << "The model(s) image exists on disk " 
	   << LogIO::POST;
	os << LogIO::WARN 
	   << "The coordinates or shape were found not to match the one "
	   << "defined by setimage " 
	   << LogIO::POST;

	os << LogIO::WARN 
	   << "Cleaning process is going to ignore setimage parameters and "
	   << "continue cleaning from from model on disk " 
	   << LogIO::POST;
      }
    }
    Vector<std::string> maskNames(nmodels);
    if(int(mask.nelements())==nmodels) {
      maskNames=mask;
    }
    else {
      /* For msmfs, the one input mask must be replicated for all Taylor-planes */
      if(algorithm=="msmfs" && int(mask.nelements())>0){
       for(int tay=0;tay<nmodels;tay++)
          maskNames[tay] = mask[0];
      }
      else {
	 /* No mask */
	 maskNames="";
      }
    }

    if(sm_p){
      if( sm_p->getAlgorithm() != "clean") destroySkyEquation();
      if(images_p.nelements() != static_cast<unsigned int>(nmodels)){
	destroySkyEquation();
      }
      else{
	for (int k=0; k < nmodels ; ++k){
	  if(!((images_p[k]->name().find(modelNames[k]) != std::string::npos))) destroySkyEquation();
	}
      }
    }

    // Always fill in the residual images
    Vector<std::string> residualNames(nmodels);
    if(int(residual.nelements())==nmodels) {
	residualNames=residual;
    }
    else {
      residualNames="";	
    }
    for (int thismodel=0;thismodel<int(model.nelements());++thismodel) {
      if(residualNames[thismodel]=="")
	residualNames(thismodel)=modelNames(thismodel)+".residual";
    }
    if(redoSkyModel_p){
      for (int thismodel=0;thismodel<int(model.nelements());++thismodel) {
	removeTable(residualNames(thismodel));
	if(!clone(model(thismodel), residualNames(thismodel)))
	  {
	    
#ifdef PABLO_IO
	    traceEvent(1,"Exiting Imager::clean",21);
#endif

	    return false;
	  }
      }
    }

    
    // Make an ImageSkyModel with the specified polarization representation
    // (i.e. circular or linear)

    if( redoSkyModel_p || !sm_p){
      if(sm_p) delete sm_p;
      if(algorithm.substr(0,5)=="clark") {
	// Support serial and parallel specializations
	setClarkCleanImageSkyModel();
	if((algorithm.find("stokes") != std::string::npos))
          sm_p->setJointStokesClean(false);
	os << LogIO::NORMAL // Loglevel INFO.        Stating the algo is more for
           << "Using Clark clean" << LogIO::POST; // the logfile than the window.
      }
      else if (algorithm=="hogbom") {
	sm_p = new HogbomCleanImageSkyModel();
	os << LogIO::NORMAL // Loglevel INFO.         Stating the algo is more for
           << "Using Hogbom clean" << LogIO::POST; // the logfile than the window.
      }
      else if (algorithm=="wfhogbom") {
	setWFCleanImageSkyModel();
	sm_p->setSubAlgorithm("hogbom");
	doMultiFields_p = true;
	doMultiFields_p = false;
	os << LogIO::NORMAL // Loglevel INFO
           << "Using wide-field algorithm with Hogbom clean" << LogIO::POST;
      }
      else if (algorithm=="multiscale") {
	if (!scaleInfoValid_p) {
	  this->unlock();
	  os << LogIO::SEVERE << "Scales not yet set" << LogIO::POST;
	  return false;
	}
	if (scaleMethod_p=="uservector") {	
	  sm_p = new MSCleanImageSkyModel(userScaleSizes_p, stoplargenegatives_p, 
					    stoppointmode_p, smallScaleBias_p);
	} else {
	  sm_p = new MSCleanImageSkyModel(nscales_p, stoplargenegatives_p, 
					    stoppointmode_p, smallScaleBias_p);
	}
	if(ftmachine_p=="mosaic" ||ftmachine_p=="wproject" )
	  sm_p->setSubAlgorithm("full");
	os << LogIO::NORMAL // Loglevel INFO.             Stating the algo is more for
           << "Using multiscale clean" << LogIO::POST; // the logfile than the window.
      }
      else if (algorithm.substr(0,7)=="mfclark" || algorithm=="mf") {
	sm_p = new MFCleanImageSkyModel();
	sm_p->setSubAlgorithm("clark");
	if((algorithm.find("stokes") != std::string::npos))
          sm_p->setJointStokesClean(false);

	doMultiFields_p = true;
	os << LogIO::NORMAL << "Using multifield Clark clean" << LogIO::POST; // Loglevel INFO
      }
      else if (algorithm=="csclean" || algorithm=="cs") {
	sm_p = new CSCleanImageSkyModel();
	doMultiFields_p = true;
	os << LogIO::NORMAL << "Using Cotton-Schwab Clean" << LogIO::POST; // Loglevel INFO
      }
      else if (algorithm=="csfast" || algorithm=="csf") {
	sm_p = new CSCleanImageSkyModel();
	sm_p->setSubAlgorithm("fast");
	doMultiFields_p = true;
	os << LogIO::NORMAL // Loglevel INFO
           << "Using Cotton-Schwab Clean (optimized)" << LogIO::POST;
      }
      else if (algorithm=="mfhogbom") {
	sm_p = new MFCleanImageSkyModel();
	sm_p->setSubAlgorithm("hogbom");
	doMultiFields_p = true;
	os << LogIO::NORMAL << "Using multifield Hogbom clean" << LogIO::POST; // Loglevel INFO
      }
      else if (algorithm=="mfmultiscale") {
	if (!scaleInfoValid_p) {
	  this->unlock();
	  os << LogIO::SEVERE << "Scales not yet set" << LogIO::POST;
	  return false;
	}
	if (scaleMethod_p=="uservector") {
	  sm_p = new MFMSCleanImageSkyModel(userScaleSizes_p, 
					    stoplargenegatives_p, 
					    stoppointmode_p,
                                            smallScaleBias_p);
	} else {
	  sm_p = new MFMSCleanImageSkyModel(nscales_p, 
					    stoplargenegatives_p, 
					    stoppointmode_p,
                                            smallScaleBias_p);
	}
	//	if(ftmachine_p=="mosaic"|| ftmachine_p=="wproject")
	// For some reason  this does not seem to work without full
	sm_p->setSubAlgorithm("full");

	doMultiFields_p = true;
	os << LogIO::NORMAL << "Using multifield multi-scale clean"  // Loglevel INFO
	   << LogIO::POST;
      } 
      else if (algorithm=="wfclark" || algorithm=="wf") {
	// Support serial and parallel specializations
	setWFCleanImageSkyModel();
	sm_p->setSubAlgorithm("clark");
	doMultiFields_p = false;
	os << LogIO::NORMAL // Loglevel INFO
           << "Using wide-field algorithm with Clark clean" << LogIO::POST;
      }
      else if (algorithm=="wfhogbom") {
	// Support serial and parallel specializations
	setWFCleanImageSkyModel();
	sm_p->setSubAlgorithm("hogbom");
	doMultiFields_p = false;
	os << LogIO::NORMAL // Loglevel INFO
           << "Using wide-field algorithm with Hogbom clean" << LogIO::POST;
      }
      else if (algorithm=="msmfs") {
	doMultiFields_p = false;
	doWideBand_p = true;

        // check for wrong ftmachine specs.
	if ( (ftmachine_p != "ft") && (ftmachine_p != "wproject") && 
             (ftmachine_p != "wbawp") && (ftmachine_p != "nift") ) {
	  os << LogIO::SEVERE
             << "Multi-scale Multi-frequency Clean currently works only with ft and wproject (and wbawp,nift)"
             << LogIO::POST;
	  return false;
	}

	if (!scaleInfoValid_p) {
          this->unlock();
          os << LogIO::WARN << "Scales not yet set, using power law" << LogIO::POST;
          sm_p = new WBCleanImageSkyModel(ntaylor_p, 1 ,reffreq_p);
	}
	if (scaleMethod_p=="uservector") {	
          sm_p = new WBCleanImageSkyModel(ntaylor_p,userScaleSizes_p,reffreq_p);
	} else {
          sm_p = new WBCleanImageSkyModel(ntaylor_p,nscales_p,reffreq_p);
	}
	os << LogIO::NORMAL // Loglevel INFO
           << "Using multi frequency synthesis algorithm" << LogIO::POST;
	((WBCleanImageSkyModel*)sm_p)->imageNames = Vector<std::string>(image);
	/* Check masks. Should be only one per field. Duplicate the name ntaylor_p times 
	   Note : To store taylor-coefficients, msmfs uses the same data structure as for
	          multi-field imaging. In the case of multifield and msmfs, the list of 
		  images is nested and follows a field-major ordering.
		  All taylor-coeffs for a single field should have the same mask (for now).
	   For now, since only single-field is allowed for msmfs, we have the following.*/
      }
      else {
	this->unlock();
	os << LogIO::SEVERE << "Unknown algorithm: " << algorithm 
	   << LogIO::POST;

#ifdef PABLO_IO
	traceEvent(1,"Exiting Imager::clean",21);
#endif
	
	return false;
      }
   
      AlwaysAssert(sm_p, AipsError);
      sm_p->setAlgorithm("clean");

      //    if (!se_p)
      if(!createSkyEquation(modelNames, fixed, maskNames, complist)) 
        {
	
#ifdef PABLO_IO
          traceEvent(1,"Exiting Imager::clean",21);
#endif
	
          return false;
        }
      os << LogIO::NORMAL3 << "Created Sky Equation" << LogIO::POST;
    }
    else{
      //adding or modifying mask associated with skyModel
      addMasksToSkyEquation(maskNames,fixed);
    }
    //No need to add residuals will let sm_p use tmpimage ones and we'll copy them in restore 
    if(!addResiduals(residualNames))
       throw(AipsError("Problem in attaching to residual images")); 
    // The old plot that showed how much flux was being incorporated in each
    // scale.   No longer available, slated for removal.
    // if (displayProgress) {
    //   sm_p->setDisplayProgress(True);
    //   sm_p->setPGPlotter( getPGPlotter() );
    // }



    sm_p->setGain(gain);
    sm_p->setNumberIterations(niter);
    sm_p->setThreshold(threshold.get("Jy").getValue());
    sm_p->setCycleFactor(cyclefactor_p);
    sm_p->setCycleSpeedup(cyclespeedup_p);
    sm_p->setCycleMaxPsfFraction(cyclemaxpsffraction_p);
    {
      ostringstream oos;
      oos << "Clean gain = " <<gain<<", Niter = "<<niter<<", Threshold = "
	  << threshold;
      os << LogIO::NORMAL << oos.str() << LogIO::POST; // More for the
                                                         // logfile than the
                                                         // log window.
    }

#ifdef PABLO_IO
    traceEvent(1,"Starting Deconvolution",23);
#endif

    os << LogIO::NORMAL << (firstrun ? "Start" : "Continu")
       << "ing deconvolution" << LogIO::POST; // Loglevel PROGRESS
    if(se_p->solveSkyModel()) {
      os << LogIO::NORMAL
         << (niter == 0 ? "Image OK" : "Successfully deconvolved image")
         << LogIO::POST; // Loglevel PROGRESS
    }
    else {
      converged=false;
      os << LogIO::NORMAL << "Threshhold not reached yet." << LogIO::POST; // Loglevel PROGRESS
    }

#ifdef PABLO_IO
    traceEvent(1,"Exiting Deconvolution",21);
#endif

    printbeam(sm_p, os, firstrun);
    
    if(((algorithm.substr(0,5)=="clark") || algorithm=="hogbom" ||
        algorithm=="multiscale") && (niter != 0))
      //write the model visibility to ms for now 
      sm_p->solveResiduals(*se_p, true);
    
    for (unsigned int k=0 ; k < residuals_p.nelements(); ++k){
      (residuals_p[k])->copyData(sm_p->getResidual(k));
    }
    
    savePSF(psfnames);
    redoSkyModel_p=false;
    restoreImages(image);
    writeFluxScales(fluxscale_p);
    this->writeHistory(os);
    try{
     // write data processing history into image logtable
      LoggerHolder imagelog (false);
      LogSink& sink = imagelog.sink();
      LogOrigin lor( std::string("imager"), std::string("clean()") );
      LogMessage msg(lor);
      sink.postLocally(msg);
      
      ROMSHistoryColumns msHis(ms_p->history());
      const ScalarColumn<double> &time_col = msHis.time();
      const ScalarColumn<std::string> &origin_col = msHis.origin();
      const ArrayColumn<std::string> &cli_col = msHis.cliCommand();
      const ScalarColumn<std::string> &message_col = msHis.message();
      if (msHis.nrow()>0) {
	ostringstream oos;
	unsigned int nmessages = time_col.nrow();
	for (unsigned int i=0; i < nmessages; i++) {
	  std::string tmp=frmtTime(time_col(i));
	  oos << tmp
	      << "  HISTORY " << origin_col(i);
	  oos << " " << cli_col(i) << " ";
	  oos << message_col(i)
	      << endl;
	}
	// String historyline(oos);
	sink.postLocally(msg.message(oos.str()));
      }
      for (int thismodel=0;thismodel<int(model.nelements());++thismodel) {
	if(Table::isWritable(image(thismodel))){
	  PagedImage<float> restoredImage(image(thismodel),
					  TableLock(TableLock::AutoNoReadLocking));
	  LoggerHolder& log = restoredImage.logger();
	  log.append(imagelog);
	  log.flush();
	  restoredImage.table().relinquishAutoLocks(true);
	}
      }
    }
    catch(exception& x){
      
      this->unlock();
      os << LogIO::WARN << "Caught exception: " << x.what()
	 << LogIO::POST;
      os << LogIO::SEVERE << "This means your MS/HISTORY table may be corrupted;  you may consider deleting all the rows from this table"
	 <<LogIO::POST; 
      //continue and wrap up this function
      
    }
    catch(...){
      this->unlock();
      os << LogIO::WARN << "Caught unknown exception" <<  LogIO::POST;
      os << LogIO::SEVERE << "The MS/HISTORY table may be corrupted;  you may consider deleting all the rows from this table"
	 <<LogIO::POST;

    }
    
    this->unlock();

#ifdef PABLO_IO
    traceEvent(1,"Exiting Imager::clean",21);
#endif

    return converged;
  }
  catch (PSFZero&  x)
    {
      //os << LogIO::WARN << x.what() << LogIO::POST;
      savePSF(psfnames);
      this->unlock();
      throw(AipsError(std::string("PSFZero  ")+ x.getMesg() + std::string(" : Please check that the required data exists and is not flagged.")));
      return true;
    }  
  catch (exception &x) { 
    this->unlock();
    throw(AipsError(x.what()));

#ifdef PABLO_IO
    traceEvent(1,"Exiting Imager::clean",21);
#endif

    return false;
  } 

  catch(...){
    this->unlock();
    //Unknown exception...
    throw(AipsError("Unknown exception caught ...imager/casa may need to be exited"));
  }
  this->unlock();

#ifdef PABLO_IO
  traceEvent(1,"Exiting Imager::clean",21);
#endif  

  os << LogIO::NORMAL << "Exiting Imager::clean" << LogIO::POST; // Loglevel PROGRESS
  return converged;
}

// Mem algorithm
bool Imager::mem(const std::string& algorithm,
		 const int niter,
		 const Quantity& sigma, 
		 const Quantity& targetFlux,
		 const bool constrainFlux,
		 const bool displayProgress,
		 const Vector<std::string>& model,
		 const Vector<bool>& fixed,
		 const std::string& complist,
		 const Vector<std::string>& prior,
		 const Vector<std::string>& mask,
		 const Vector<std::string>& image,
		 const Vector<std::string>& residual)
{
   if(!valid())
    {
      return false;
    }
   logSink_p.clearLocally();
   LogIO os(LogOrigin("imager", "mem()"), logSink_p);
  
  this->lock();
  try {
    if(!assertDefinedImageParameters()) 
      {
	return false;
      }
    os << LogIO::NORMAL << "Deconvolving images with MEM" << LogIO::POST; // Loglevel PROGRESS
    
    int nmodels=model.nelements();
    os << LogIO::NORMAL  // Loglevel INFO
       << "Found " << nmodels << " specified model images" << LogIO::POST;
    
    if(model.nelements()>0) {
      for (unsigned int thismodel=0;thismodel<model.nelements();++thismodel) {
	if(model(thismodel)=="") {
	  this->unlock();
	  os << LogIO::SEVERE << "Need a name for model "
	     << thismodel << LogIO::POST;
	  return false;
	}
      }
    }
    
    Vector<std::string> modelNames=model;
    // Make first image with the required shape and coordinates only if
    // it doesn't exist yet. Otherwise we'll throw an exception later
    if(modelNames(0)=="") modelNames(0)=imageName()+".mem";
    if(!Table::isWritable(modelNames(0))) {
      make(modelNames(0));
    }
    
    Vector<std::string> maskNames(nmodels);
    if(int(mask.nelements())==nmodels) {
      maskNames=mask;
      for(int k=0; k < nmodels; ++k){
	if(mask(k)!=""&& !Table::isReadable(mask(k))) {
	  os << LogIO::WARN 
	     << "Mask" << mask(k) 
	     << " is unreadable; ignoring masks altogether " 
	     << LogIO::POST;
	  maskNames.resize(1);
	  maskNames(0)="";
	}
      }
    }
    else {
      maskNames.resize(1);
      maskNames(0)="";
    }
    
    // Always fill in the residual images
    Vector<std::string> residualNames(nmodels);
    if(int(residual.nelements())==nmodels) {
      residualNames=residual;
    }
    else {
      residualNames="";
    }
    for (int thismodel=0;thismodel<int(model.nelements());++thismodel) {
      if(residualNames(thismodel)=="") {
	residualNames(thismodel)=modelNames(thismodel)+".residual";
      }
      removeTable(residualNames(thismodel));
      if(!clone(model(thismodel), residualNames(thismodel)))
	{
	  return false;
	}
    }
    
    // Make an ImageSkyModel with the specified polarization representation
    // (i.e. circular or linear)
    if(algorithm=="entropy") {
      sm_p = new CEMemImageSkyModel(sigma.get("Jy").getValue(),
				    targetFlux.get("Jy").getValue(),
				    constrainFlux,
				    prior,
				    algorithm);
      os << LogIO::NORMAL // Loglevel INFO
         << "Using single-field algorithm with Maximum Entropy" << LogIO::POST;
      if(ftmachine_p=="mosaic" ||ftmachine_p=="wproject" )
	sm_p->setSubAlgorithm("full");
    }
    else if (algorithm=="emptiness") {
      sm_p = new CEMemImageSkyModel(sigma.get("Jy").getValue(),
				    targetFlux.get("Jy").getValue(),
				    constrainFlux,
				    prior,
				    algorithm);
      os << LogIO::NORMAL // Loglevel INFO
         << "Using single-field algorithm with Maximum Emptiness" << LogIO::POST;
      if(ftmachine_p=="mosaic" ||ftmachine_p=="wproject" )
	sm_p->setSubAlgorithm("full");
    }
    else if (algorithm=="mfentropy") {
      sm_p = new MFCEMemImageSkyModel(sigma.get("Jy").getValue(),
				      targetFlux.get("Jy").getValue(),
				      constrainFlux,
				      prior,
				      algorithm);
      doMultiFields_p = true;
      os << LogIO::NORMAL << "Using Maximum Entropy" << LogIO::POST; // Loglevel INFO
      //   if(ftmachine_p=="mosaic" ||ftmachine_p=="wproject" )
      sm_p->setSubAlgorithm("full");
    } else if (algorithm=="mfemptiness") {
      sm_p = new MFCEMemImageSkyModel(sigma.get("Jy").getValue(),
				      targetFlux.get("Jy").getValue(),
				      constrainFlux,
				      prior,
				      algorithm);
      doMultiFields_p = true;
      os << LogIO::NORMAL << "Using Maximum Emptiness" << LogIO::POST; // Loglevel INFO
      // if(ftmachine_p=="mosaic" ||ftmachine_p=="wproject" )
      sm_p->setSubAlgorithm("full");
    } else {
      this->unlock();
      os << LogIO::SEVERE << "Unknown algorithm: " << algorithm << LogIO::POST;
      return false;
    }
    AlwaysAssert(sm_p, AipsError);
    sm_p->setAlgorithm("mem");
    if (displayProgress) {
      sm_p->setDisplayProgress(true);
    }
    sm_p->setNumberIterations(niter);
    sm_p->setCycleFactor(cyclefactor_p);   // used by mf algs
    sm_p->setCycleSpeedup(cyclespeedup_p); // used by mf algs
    sm_p->setCycleMaxPsfFraction(cyclemaxpsffraction_p); // used by mf algs

    {
      ostringstream oos;
      oos << "MEM algorithm = " <<algorithm<<", Niter = "<<niter<<", Sigma = "
	  <<sigma << ", Target Flux = " << targetFlux;
      os << LogIO::DEBUG1 << oos.str() << LogIO::POST;
    }
 
    //    if (!se_p)
    if(!createSkyEquation(modelNames, fixed, maskNames, complist)) 
      {
	return false;
      }
    os << LogIO::NORMAL3 << "Created Sky Equation" << LogIO::POST;
    
    addResidualsToSkyEquation(residualNames);

    os << LogIO::NORMAL << "Starting deconvolution" << LogIO::POST; // Loglevel PROGRESS
    if(se_p->solveSkyModel()) {
      os << LogIO::NORMAL << "Successfully deconvolved image" << LogIO::POST; // Loglevel INFO
    }
    else {
      os << LogIO::NORMAL << "Nominally failed deconvolution" << LogIO::POST; // Loglevel INFO
    }

    // Get the PSF fit while we are here
    if(!beamValid_p){
      Vector<float> beam(3);
      beam=sm_p->beam(0);
      if(beam[0] > 0){
	bmaj_p=Quantity(abs(beam(0)), "arcsec"); 
	bmin_p=Quantity(abs(beam(1)), "arcsec");
	bpa_p=Quantity(beam(2), "deg");
	beamValid_p=true;
      }
    }
    if(algorithm=="entropy" || algorithm=="emptiness" )
      sm_p->solveResiduals(*se_p, true);
    restoreImages(image);
    writeFluxScales(fluxscale_p);
    destroySkyEquation();  
    this->writeHistory(os);
    try{
      { // write data processing history into image logtable
	LoggerHolder imagelog (false);
	LogSink& sink = imagelog.sink();
	LogOrigin lor( std::string("imager"), std::string("mem()") );
	LogMessage msg(lor);
	sink.postLocally(msg);
	
	ROMSHistoryColumns msHis(ms_p->history());
	if (msHis.nrow()>0) {
	  ostringstream oos;
	  unsigned int nmessages = msHis.time().nrow();
	  for (unsigned int i=0; i < nmessages; ++i) {
	    oos << frmtTime((msHis.time())(i))
		<< "  HISTORY " << (msHis.origin())(i);
	    oos << " " << (msHis.cliCommand())(i) << " ";
	    oos << (msHis.message())(i)
		<< endl;
	  }
	  std::string historyline = oos.str();
	  sink.postLocally(msg.message(historyline));
	}
	
	for (int thismodel=0;thismodel<int(model.nelements());++thismodel) {
	  PagedImage<float> restoredImage(image(thismodel),
					  TableLock(TableLock::UserLocking));
	  LoggerHolder& log = restoredImage.logger();
	  log.append(imagelog);
	  log.flush();
	}
      }
    }
    catch(exception& x){
      
      os << LogIO::WARN << "Caught exception: " << x.what()
	 << LogIO::POST;
      os << LogIO::SEVERE << "This means your MS/HISTORY table may be corrupted; you may consider deleting all the rows from this table"
	 <<LogIO::POST; 
      //continue and wrap up this function as normal
      
    }
    catch(...){
      //Unknown exception...
      throw(AipsError("Unknown exception caught ...imager/casa may need to be exited"));
    }
    
    this->unlock();

    return true;
  } catch (exception& x) {
    this->unlock();
    throw(AipsError(x.what()));

    return false;
  } 
  this->unlock();
  return true;

}

    
// NNLS algorithm
bool Imager::nnls(const std::string&,  const int niter, const float tolerance,
		  const Vector<std::string>& model, const Vector<bool>& fixed,
		  const std::string& complist,
		  const Vector<std::string>& fluxMask,
		  const Vector<std::string>& dataMask,
		  const Vector<std::string>& residual,
		  const Vector<std::string>& image)
{
  if(!valid()) return false;
  LogIO os(LogOrigin("imager", "nnls()", WHERE));
  
  this->lock();
  try {
    if(!assertDefinedImageParameters()) return false;
    
    os << LogIO::NORMAL << "Performing NNLS deconvolution" << LogIO::POST; // Loglevel PROGRESS
    
    if(niter<0) {
      this->unlock();
      os << LogIO::SEVERE << "Number of iterations must be positive" << LogIO::POST;
      return false;
    }
    if(tolerance<0.0) {
      this->unlock();
      os << LogIO::SEVERE << LogIO::SEVERE << "Tolerance must be positive" << LogIO::POST;
      return false;
    }
    
    // Add the images to the ImageSkyModel
    int nmodels=model.nelements();
    if(nmodels>1) os<< "Can only process one model" << LogIO::POST;
    
    if(model(0)=="") {
      this->unlock();
      os << LogIO::SEVERE << "Need a name for model " << LogIO::POST;
      return false;
    }
    
    if(!Table::isWritable(model(0))) {
      make(model(0));
      this->lock();
    }
    
    // Always fill in the residual images
    Vector<std::string> residualNames(nmodels);
    if(int(residual.nelements())==nmodels) {
      residualNames=residual;
    }
    else {
      residualNames="";
    }
    for (int thismodel=0;thismodel<int(model.nelements());++thismodel) {
      if(residualNames(thismodel)=="") {
	residualNames(thismodel)=model(thismodel)+".residual";
      }
      removeTable(residualNames(thismodel));
      if(!clone(model(thismodel), residualNames(thismodel))) return false;
    }
    
    // Now make the NNLS ImageSkyModel
    sm_p= new NNLSImageSkyModel();
    sm_p->setNumberIterations(niter);
    sm_p->setTolerance(tolerance);
    sm_p->setAlgorithm("nnls");
    os << LogIO::DEBUG1
       << "NNLS Niter = " << niter << ", Tolerance = " << tolerance << LogIO::POST;

    //    if (!se_p)
    if(!createSkyEquation(model, fixed, dataMask, fluxMask, complist)) return false;

    addResidualsToSkyEquation(residualNames);
    
    os << LogIO::NORMAL << "Starting deconvolution" << LogIO::POST; // Loglevel PROGRESS

    if(se_p->solveSkyModel()) {
      os << LogIO::NORMAL << "Successfully deconvolved image" << LogIO::POST; // Loglevel INFO
    }
    else {
      os << LogIO::NORMAL << "Nominally failed deconvolution" << LogIO::POST; // Loglevel INFO
    }
    
    // Get the PSF fit while we are here
    StokesImageUtil::FitGaussianPSF(sm_p->PSF(0), bmaj_p, bmin_p, bpa_p);
    beamValid_p=true;
   
    
    // Restore the image
    restoreImages(image);

    destroySkyEquation();
    this->unlock();
    return true;
  } catch (AipsError x) {
    this->unlock();
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
    return false;
  } 
  this->unlock();
  return true;
}

// Fourier transform the model and componentlist
bool Imager::ft(const Vector<std::string>& model, const std::string& complist,
		const bool incremental)
{
  if(!valid()) return false;
  
  LogIO os(LogOrigin("imager", "ft()", WHERE));

  if (useModelCol_p == false)
    os << LogIO::WARN << "Please start the imager tool with \"usescratch=true\" when using Imager::ft" << LogIO::EXCEPTION;
  
  this->lock();
  try {
    
    if(!redoSkyModel_p){
      //let us try to update the sm_p then
      //so as to keep the state and psf's etc if they have been calculated
      //useful when cleaning, modify/clip model then predict, selfcal and clean again
      if(!updateSkyModel(model, complist))
	destroySkyEquation();
    }

    if(incremental) {
      os << LogIO::NORMAL // Loglevel INFO
         << "Fourier transforming: adding to MODEL_DATA column" << LogIO::POST;
    }
    else {
      os << LogIO::NORMAL // Loglevel INFO
         << "Fourier transforming: replacing MODEL_DATA column" << LogIO::POST;
    }

    if (redoSkyModel_p){
      if(!createSkyEquation(model, complist)) return false;
    }
    if(incremental){
      for (int mod=0; mod < (sm_p->numberOfModels()); ++mod){
	(sm_p->deltaImage(mod)).copyData(sm_p->image(mod));
      }
    }
    
    se_p->predict(incremental);
    
    // destroySkyEquation();
    
    this->unlock();
    return true;
  } catch (AipsError x) {
    this->unlock();
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
    return false;
  } 
  this->unlock();
  return true;
}

bool Imager::setjy(const int fieldid,
		   const int spectralwindowid,
		   const Vector<double>& fluxDensity, const std::string& standard)
{
  // the old interface to new interface
  std::string fieldnames="";
  std::string spwstring="";
  Vector<int>fldids(1,fieldid);
  Vector<int>spwids(1,spectralwindowid);
  return setjy(fldids, spwids, fieldnames, spwstring, fluxDensity, standard);

}

bool Imager::setjy(const Vector<int>& /*fieldid*/,
		   const Vector<int>& /*spectralwindowid*/,
		   const std::string& fieldnames, const std::string& spwstring,
		   const Vector<double>& fluxDensity, const std::string& standard)
{
  if(!valid()) return false;
  logSink_p.clearLocally();
  LogIO os(LogOrigin("imager", "setjy()"), logSink_p);
  this->lock();

  std::string tempCL;
  try {
    bool precompute=(fluxDensity(0) <= 0);

    // Figure out which fields/spws to treat
    Record selrec=ms_p->msseltoindex(spwstring, fieldnames);
    Vector<int> fldids(selrec.asArrayInt("field"));
    Vector<int> spwids(selrec.asArrayInt("spw"));

    expand_blank_sel(spwids, ms_p->spectralWindow().nrow());
    expand_blank_sel(fldids, ms_p->field().nrow());

    // Loop over field id. and spectral window id.
    Vector<double> fluxUsed(4);
    std::string fluxScaleName;
    bool matchedScale=false;
    int spwid, fldid;
    ROMSColumns msc(*ms_p);
    ConstantSpectrum cspectrum;

    for (unsigned int kk=0; kk<fldids.nelements(); ++kk) {
      fldid=fldids[kk];
      // Extract field name and field center position 
      MDirection position=msc.field().phaseDirMeas(fldid);
      std::string fieldName=msc.field().name()(fldid);

      for (unsigned int jj=0; jj< spwids.nelements(); ++jj) {
	spwid=spwids[jj];

	// Determine spectral window center frequency
	IPosition ipos(1,0);
	MFrequency mfreq=msc.spectralWindow().chanFreqMeas()(spwid)(ipos);
	Array<double> freqArray;
	msc.spectralWindow().chanFreq().get(spwid, freqArray, true);
	double medianFreq=median(freqArray);
	mfreq.set(MVFrequency(medianFreq));

	fluxUsed=fluxDensity;
	fluxScaleName="user-specified";
	if (precompute) {
	  // Pre-compute flux density for standard sources if not specified
	  // using the specified flux scale standard or catalog.


	  FluxStandard::FluxScale fluxScaleEnum;
	  matchedScale=FluxStandard::matchStandard(standard, fluxScaleEnum, 
						   fluxScaleName);
	  FluxStandard fluxStd(fluxScaleEnum);
	  Flux<double> returnFlux, returnFluxErr;

	  if (fluxStd.compute(fieldName, mfreq, returnFlux, returnFluxErr)) {
	    // Standard reference source identified
	    returnFlux.value(fluxUsed);
	  } 

	  // dgoscha, NCSA, 02 May, 2002
	  // this else condtion is to handle the case where the user
	  // specifies standard='SOURCE' in the setjy argument.  This will
	  // then look into the SOURCE_MODEL column of the SOURCE subtable
	  // for a table-record entry that points to a component list with the
	  // model information in it.


	  else if (standard==std::string("SOURCE")) {
		// Look in the SOURCE_MODEL column of the SOURCE subtable for 
		// the name of the CL which contains the model.

		// First test to make sure the SOURCE_MODEL column exists.
		if (ms_p->source().tableDesc().isColumn("SOURCE_MODEL")) {
			TableRecord modelRecord;
			msc.source().sourceModel().get(0, modelRecord);
	
			// Get the name of the model component list from the table record
			Table modelRecordTable = 
				modelRecord.asTable(modelRecord.fieldNumber(std::string ("model")));
			std::string modelCLName = modelRecordTable.tableName();
			modelRecord.closeTable(modelRecord.fieldNumber(std::string ("model")));

			// Now grab the flux from the model component list and use.
			ComponentList modelCL = ComponentList(Path(modelCLName), true);
			SkyComponent fluxComponent = modelCL.component(fldid);

			fluxUsed = 0;
			fluxUsed = real(fluxComponent.flux().value());
			fluxScaleName = modelCLName;
		}
		else {
			os << LogIO::SEVERE << "Missing SOURCE_MODEL column."
			   << LogIO::SEVERE << "Using default, I=1.0"
			   << LogIO::POST;
			fluxUsed = 0;
			fluxUsed(0) = 1.0;
		}
	  }

	  else {
	    // Source not found; use Stokes I=1.0 Jy for now
	    fluxUsed=0;
	    fluxUsed(0)=1.0;
	    fluxScaleName="default";
	  };
	}

	// Set the component flux density
	Flux<double> fluxval;
	fluxval.setValue(fluxUsed);

	// Create a point component at the field center
	// with the specified flux density
	PointShape point(position);
	SkyComponent skycomp(fluxval, point, cspectrum);

	// Create a component list containing this entry
	std::string baseString=msname_p + "." + fieldName + ".spw" +
	  casacore::ValueToString(spwid);
	tempCL=baseString + ".tempcl";

	// Force a call to the ComponentList destructor
	// using scoping rules.
	{ 
	  ComponentList cl;
	  cl.add(skycomp);
	  cl.rename(tempCL, Table::New);
	}

	// Select the uv-data for this field and spw. id.;
	// all frequency channels selected.
	Vector<int> selectSpw(1), selectField(1);
	selectSpw(0)=spwid;
	selectField(0)=fldid;
	std::string msSelectString = "";
	Vector<int> numDeChan(1);
	numDeChan[0]=0;
	Vector<int> begin(1);
	begin[0]=0;
	Vector<int> stepsize(1);
	stepsize[0]=1;
	setdata("channel", numDeChan, begin, stepsize, MRadialVelocity(), 
		MRadialVelocity(),
		selectSpw, selectField, msSelectString, "", "", Vector<int>(),
		"", "", "", "", true);

	if (!nullSelect_p) {

	  // Transform the component model table
	  Vector<std::string> model;
	  ft(model, tempCL, false);

	  // Log flux density used for this field and spectral window
	  os.output().width(12);
	  os << fieldName << "  spwid=";
	  os.output().width(3);
	  os << (spwid) << "  ";
	  os.output().width(0);
	  os.output().precision(4);
	  os << LogIO::NORMAL << "[I=" << fluxUsed(0) << ", "; // Loglevel INFO
	  os << "Q=" << fluxUsed(1) << ", ";
	  os << "U=" << fluxUsed(2) << ", ";
	  os << "V=" << fluxUsed(3) << "] Jy, ";
	  os << ("(" + fluxScaleName + ")") << LogIO::POST;
	};
	  
	// Delete the temporary component list and image tables
	TableUtil::deleteTable(tempCL);

      }
    }
    this->writeHistory(os);
    this->unlock();
    return true;

  } catch (AipsError x) {
    this->unlock();
    if(TableUtil::canDeleteTable(tempCL)) TableUtil::deleteTable(tempCL);
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
    return false;
  } 
  return true;
}


// This is the one used by im.setjy() (because it has a model arg).
bool Imager::setjy(const Vector<int>& /*fieldid*/,
                   const Vector<int>& /*spectralwindowid*/,
                   const std::string& fieldnames, const std::string& spwstring,
                   const std::string& model,
                   const Vector<double>& fluxDensity,
                   const std::string& standard, const bool chanDep)
{

  if(!valid()) return false;
  logSink_p.clearLocally();
  LogIO os(LogOrigin("imager", "setjy()"), logSink_p);
  this->lock();

  Vector<double> fluxdens=fluxDensity;
  if (fluxDensity.nelements()<4) {
    fluxdens.resize(4,true);
    for (int i=fluxDensity.nelements();i<4;++i)
      fluxdens(i)=0.0;
  }

  Vector<std::string> tempCLs;
  TempImage<float> *tmodimage(NULL);

  try {
    bool precompute = fluxdens[0] < 0.0;

    // Figure out which fields/spws to treat
    Record selrec=ms_p->msseltoindex(spwstring, fieldnames);
    Vector<int> fldids(selrec.asArrayInt("field"));
    // MSSelection select;
    // select.setFieldExpr(fieldnames);
    // select.setSpwExpr(spwstring);
    
    Vector<int> selToRawSpwIds(selrec.asArrayInt("spw"));

    expand_blank_sel(selToRawSpwIds, ms_p->spectralWindow().nrow());
    expand_blank_sel(fldids, ms_p->field().nrow());

    // Warn against multiple fields in some circumstances.
    if (fldids.nelements() > 1 && (model != "" || !precompute)) {
      std::string errmsg("setjy is applying a single ");

      if(model != ""){
	errmsg += "modimage";
        if(!precompute)
          errmsg += " or ";
      }

      if(!precompute)
        errmsg += "fluxdensity";

      errmsg += " to multiple fields!\n";
      os << LogIO::WARN
         << errmsg
         << "This could be a user error, but sometimes a single name will\n"
         << "resolve to > 1 field index.\n"
         << LogIO::POST;
      //throw(AipsError(errmsg));
    }

    os << LogIO::NORMAL;
    if(precompute)
      os << "Using " << (chanDep ? "channel" : "spw") << " dependent flux densities";
    else
      os << "The applied flux density does not depend on frequency.";
    os << LogIO::POST;

    // Ignore user-polarization if using an image:
    if (model!="") {
      if (fluxdens(1)!=0.0 ||
	  fluxdens(2)!=0.0 ||
	  fluxdens(3)!=0.0 )
	os << LogIO::WARN
	   << "Using model image, so zeroing user QUV flux densities."
	   << LogIO::POST;
      fluxdens(1)=fluxdens(2)=fluxdens(3)=0.0;
    }

    // Loop over field id. and spectral window id.
    Vector<double> fluxUsed(4);
    Matrix<double> fluxUsedPerChan; // 4 rows nchan col ...will resize when needed
    std::string fluxScaleName("user-specified");
    FluxStandard::FluxScale fluxScaleEnum;
    if(!FluxStandard::matchStandard(standard, fluxScaleEnum, fluxScaleName))
      throw(AipsError(standard + " is not a recognized flux density scale"));

    FluxStandard fluxStd(fluxScaleEnum);
    int fldid;
    ROMSColumns msc(*ms_p);

    // Setup the frequency, Flux, and ComponentList arrays.
    unsigned int nspws = selToRawSpwIds.nelements();
    Vector<Vector<Flux<double> > > returnFluxes(nspws), returnFluxErrs(nspws);
    Vector<Vector<MFrequency> > mfreqs(nspws);
    Array<double> freqArray;
    tempCLs.resize(nspws);
      
    // .getUnits() is a little confusing - it seems to return a Vector which is
    // a list of all the units, not the unit for each row.
    const Unit freqUnit(msc.spectralWindow().chanFreqQuant().getUnits()[0]);
    
    IPosition ipos(1,0);

    for(unsigned int selspw = 0; selspw < nspws; ++selspw){
      int rawspwid = selToRawSpwIds[selspw];

      if(chanDep){
        mfreqs[selspw] = msc.spectralWindow().chanFreqMeas()(rawspwid);
        unsigned int nchan = mfreqs[selspw].nelements();
        returnFluxes[selspw].resize(nchan);
        returnFluxErrs[selspw].resize(nchan);
      }
      else{
        mfreqs[selspw].resize(1);
        returnFluxes[selspw].resize(1);
        returnFluxErrs[selspw].resize(1);

	// Determine spectral window center frequency
	double medianFreq=median(msc.spectralWindow().chanFreq()(rawspwid));
	mfreqs[selspw] = msc.spectralWindow().chanFreqMeas()(rawspwid)(ipos);
	mfreqs[selspw].set(MVFrequency(Quantum<double>(medianFreq,
                                                       freqUnit)));
      }
    }

    for(int fldInd = fldids.nelements(); fldInd--;){
      fldid = fldids[fldInd];
      // Extract field name and field center position 
      MDirection fieldDir=msc.field().phaseDirMeas(fldid);
      std::string fieldName=msc.field().name()(fldid);
      bool foundSrc = false;
     
      fluxUsed=fluxdens;
      if(precompute){
        // Pre-compute flux density for standard sources if not specified
        // using the specified flux scale standard or catalog.

        if(model != ""){
          // Just get the fluxes and their uncertainties for scaling the image.
          foundSrc = fluxStd.compute(fieldName, mfreqs, returnFluxes,
                                     returnFluxErrs);
        }
        else{
          // Go ahead and get FluxStandard to make the ComponentList, since
          // it knows what type of component to use. 

          // This is _a_ time.  It would be more accurate and safer, but
          // slower, to use the weighted average of the times at which this
          // source was observed, and to use the range of times in the
          // estimate of the error introduced by using a single time.
          //
          // Obviously that would be overkill if the source does not vary.
          //
          MEpoch mtime = msc.field().timeMeas()(fldid);
            
          foundSrc = fluxStd.computeCL(fieldName, mfreqs, mtime, fieldDir,
                                       returnFluxes, returnFluxErrs,
                                       tempCLs, ".setjy_");
        }

        if(!foundSrc){
          if (standard==std::string("SOURCE")) {
            // dgoscha, NCSA, 02 May, 2002
            // this else condtion is to handle the case where the user
            // specifies standard='SOURCE' in the setjy argument.  This will
            // then look into the SOURCE_MODEL column of the SOURCE subtable
            // for a table-record entry that points to a component list with the
            // model information in it.

            // Look in the SOURCE_MODEL column of the SOURCE subtable for 
            // the name of the CL which contains the model.

            // First test to make sure the SOURCE_MODEL column exists.
            if (ms_p->source().tableDesc().isColumn("SOURCE_MODEL")) {
              TableRecord modelRecord;
              msc.source().sourceModel().get(0, modelRecord);
	
              // Get the name of the model component list from the table record
              Table modelRecordTable = 
                modelRecord.asTable(modelRecord.fieldNumber(std::string ("model")));
              std::string modelCLName = modelRecordTable.tableName();
              modelRecord.closeTable(modelRecord.fieldNumber(std::string ("model")));

              // Now grab the flux from the model component list and use.
              ComponentList modelCL = ComponentList(Path(modelCLName), true);
              SkyComponent fluxComponent = modelCL.component(fldid);

              fluxUsed = 0;
              fluxUsed = real(fluxComponent.flux().value());
              fluxScaleName = modelCLName;
            }
            else {
              os << LogIO::SEVERE << "Missing SOURCE_MODEL column."
                 << LogIO::SEVERE << "Continuing with the default, I = 1.0 Jy"
                 << LogIO::POST;
              fluxUsed = 0;
              fluxUsed(0) = 1.0;
            }
	  }
	  else {
	    // Source not found; use Stokes I=1.0 Jy for now
            // (The flux standard already issued a complaint like this...)
            // os << LogIO::WARN
            //    << fieldName << " was not recognized by " << standard
            //    << ".\nContinuing with the default, I = 1.0 Jy"
            //    << LogIO::POST;
	    fluxUsed=0;
	    fluxUsed(0)=1.0;
	    fluxScaleName="default";
	  };

          // Currently, if !foundSrc, then the flux density is the same for all
          // spws.
          // Log the flux density found for this field.
          os.output().width(12);
          os << fieldName << "  ";
          os.output().width(0);
          os.output().precision(4);
          os << LogIO::NORMAL << "[I=" << fluxUsed(0) << ", "; // Loglevel INFO
          os << "Q=" << fluxUsed(1) << ", ";
          os << "U=" << fluxUsed(2) << ", ";
          os << "V=" << fluxUsed(3) << "] Jy, ";
          os << ("(" + fluxScaleName + ")") << LogIO::POST;
	}  // End of if(!foundSrc).
      }   // End of if(precompute).
      
      for(unsigned int selspw = 0; selspw < nspws; ++selspw){
        int rawspwid = selToRawSpwIds[selspw];

        if(foundSrc){
          // Read this as fluxUsed = returnFluxes[selspw][0].value().
          returnFluxes[selspw][0].value(fluxUsed);
            
          // Log flux density found for this field and spectral window
          os.output().width(12);
          os << fieldName << "  rawspwid=";
          os.output().width(3);
          os << rawspwid << "  ";
          os.output().width(0);
          os.output().precision(4);
          os << LogIO::NORMAL << "[I=" << fluxUsed(0) << ", "; // Loglevel INFO
          os << "Q=" << fluxUsed(1) << ", ";
          os << "U=" << fluxUsed(2) << ", ";
          os << "V=" << fluxUsed(3) << "] Jy, ";
          os << ("(" + fluxScaleName + ")") << LogIO::POST;
        }
          
        // If a model image has been specified, 
        //  rescale it according to the I f.d. determined above

        bool useimage(false);
        if (model!="") {
	  
	  Vector<double> freqArray=msc.spectralWindow().chanFreq()(rawspwid);
	  Vector<double> freqInc=msc.spectralWindow().chanWidth()(rawspwid);
	  double medianFreq=median(freqArray);
	  double freqWidth=(max(freqArray)-min(freqArray)) + 2*max(freqInc); // 2 channel extra
	  if(chanDep){
	    IPosition whichChan(1,0);
	    Flux<double> returnFlux;
	    Flux<double> returnFluxErr;
	    fluxUsedPerChan.resize(4, freqArray.nelements());
	    for (unsigned int k =0 ; k < freqArray.nelements(); ++k){
	      whichChan[0]=k;
	      fluxStd.compute(fieldName, msc.spectralWindow().chanFreqMeas()(rawspwid)(whichChan), returnFlux, returnFluxErr);
	      returnFlux.value(fluxUsed);
	      fluxUsedPerChan.column(k)=fluxUsed;
	    }
	  }

          useimage=true;

          PagedImage<float> modimage(model);
          modimage.table().unmarkForDelete();
	  IPosition imshape=modimage.shape();
	  CoordinateSystem csys(modimage.coordinates());
	  int freqAxis=CoordinateUtil::findSpectralAxis(csys);
	  Vector<Stokes::StokesTypes> whichPols;
	  int polAxis=CoordinateUtil::findStokesAxis(whichPols, csys);
	  int icoord(csys.findCoordinate(Coordinate::SPECTRAL));
	  SpectralCoordinate spcsys=csys.spectralCoordinate(icoord);
	  spcsys.setReferenceValue(Vector<double>(1,medianFreq));
	  spcsys.setReferencePixel(Vector<double>(1,0.0));
	  spcsys.setWorldAxisUnits(Vector<std::string>(1,mfreqs[selspw][0].getUnit().getName()));
	  spcsys.setIncrement(Vector<double>(1,freqWidth));
	  // make a cube model
	  if(chanDep && (fluxUsedPerChan.ncolumn() > 1)){
	    spcsys=SpectralCoordinate(MFrequency::castType(mfreqs[selspw][0].getRef().getType()), freqArray, spcsys.restFrequency());
	    if(freqAxis < 2 || polAxis < 2)
	      throw(AipsError("Cannot setjy with a model that has spectral or stokes axis before direction axes.\n Please reorder the axes of the image"));
	    if(freqAxis ==2) {//pol and freq are swapped
	      imshape(3)=freqArray.nelements();
	      Vector<int> trans(4);
	      trans[0]=0; trans[1]=1; trans[2]=3; trans[3]=2;
	      csys.transpose(trans, trans);
	    }
	    else{
	      imshape(freqAxis)=freqArray.nelements();
	    }
	  } 

	  csys.replaceCoordinate(spcsys,icoord);
	  tmodimage = new TempImage<float>(imshape, csys);
	  tmodimage->set(0.0f);
	  

          os << LogIO::DEBUG1
             << "freqUnit.getName() = " << freqUnit.getName()
             << LogIO::POST;
          os << LogIO::DEBUG1
             << "mfreqs[selspw].get(freqUnit).getValue() = "
             << mfreqs[selspw][0].get(freqUnit).getValue()
             << LogIO::POST;
          
        	  

          // Check direction consistency (reported in log message below)
	  std::string err;
	  if(!CoordinateUtil::setDirectionConversion(err, csys, fieldDir.getRefString())){
	    os << "LogIO::WARN " 
	       << "Could not set direction conversion between flux image and " 
	       << fieldDir.getRefString() << LogIO::POST;
	  }
          int dircoord(csys.findCoordinate(Coordinate::DIRECTION));
          DirectionCoordinate dircsys=csys.directionCoordinate(dircoord);
          MVDirection mvd;
          dircsys.toWorld(mvd,dircsys.referencePixel());
          double sep=fieldDir.getValue().separation(mvd,"\"").getValue();
	  
          if(fluxdens[0] != 0.0){

            float sumI=1.0;
	    if(whichPols.nelements() >1)
	      sumI=sum(ImagePolarimetry(modimage).stokesI()).getFloat();
	    else
	      sumI=sum(modimage).getFloat();

            if(selspw == 0)
              os << LogIO::NORMAL
                 << "Using model image " << modimage.name() // Loglevel INFO
                 << LogIO::POST;
	    // scale the image
	    if(imshape(3)>1){
	      if(modimage.shape()(freqAxis) ==1){
		IPosition blc(imshape.nelements(), 0);
		IPosition trc=imshape-1;
		os << LogIO::NORMAL << "Scaling channels model image to I= " 
		   << fluxUsedPerChan.row(0) 
		   << " Jy for visibility prediction."
		   << LogIO::POST;
		for (unsigned int k =0; k < fluxUsedPerChan.ncolumn() ; ++k){
		  float scale=fluxUsedPerChan.column(k)(0)/sumI;
		  blc[3]=k;
		  trc[3]=k;
		  Slicer sl(blc, trc, Slicer::endIsLast);
		  SubImage<float> subim(*tmodimage, sl, true);
		  subim.copyData((LatticeExpr<float>)(modimage*scale));
		}
	      }
	      else{// model image is a cube...just regrid it then
		if(freqAxis != 3)
		  throw(AipsError("Cannot setjy with a cube model that does not have the spectral axis as the last one.\n Please reorder the axes of the image"));
		ImageRegrid<float> ir;
		IPosition axes(1,freqAxis);   // regrid the spectral only
		ir.regrid(*tmodimage, Interpolate2D::LINEAR, axes, modimage);
	      }
	    }
	    else{
	      // Scale factor
		float scale=fluxUsed(0)/sumI;
		tmodimage->copyData( (LatticeExpr<float>)(modimage*scale) );
		os << LogIO::NORMAL << "Scaling model image to I=" << fluxUsed(0) // Loglevel INFO
		   << " Jy for visibility prediction."
		   << LogIO::POST;
	    }
	  
	  }
          else{
            os << LogIO::NORMAL                                  // Loglevel INFO
               << "Using the model image's original unscaled flux density for visibility prediction."
               << LogIO::POST;
            tmodimage->copyData( (LatticeExpr<float>)(modimage) );
          }
            

          if(selspw == 0)
            os << LogIO::NORMAL // Loglevel INFO
               << "The model image's reference pixel is " << sep 
               << " arcsec from " << fieldName << "'s phase center."
               << LogIO::POST;
        }
        else{
          useimage=false;

          if(!precompute){
            // fluxUsed was supplied by the user instead of FluxStandard, so
            // make a component list for it now, for use in ft.

            // Set the component flux density
            Flux<double> fluxval;
            Flux<double> fluxerr;
            fluxval.setValue(fluxUsed);
	            
            // Create a point component at the field center
            // with the specified flux density
            PointShape point(fieldDir);
            ConstantSpectrum cspectrum;

            // No worries about varying fluxes or sizes here, so any time will do.
            MEpoch mtime = msc.field().timeMeas()(fldid);

            tempCLs[selspw] = FluxStandard::makeComponentList(fieldName,
                                                              mfreqs[selspw][0],
                                                              mtime, fluxval, point,
                                                              cspectrum, ".setjy_");
          }
        }

        // Select the uv-data for this field and spw. id.;
        // all frequency channels selected.
        Vector<int> selectSpw(1), selectField(1);
        selectSpw(0)=rawspwid;
        selectField(0)=fldid;
        std::string msSelectString = "";
        Vector<int> numDeChan(1);
        numDeChan[0]=0;
        Vector<int> begin(1);
        begin[0]=0;
        Vector<int> stepsize(1);
        stepsize[0]=1;
        if(useimage || tempCLs[selspw] != "")
          setdata("channel", numDeChan, begin, stepsize, MRadialVelocity(), 
                  MRadialVelocity(),
                  selectSpw, selectField, msSelectString, "", "",
                  Vector<int>(), "", "", "", "", true, true);

        if (!nullSelect_p) {

          // Use ft to form visibilities
          Vector<std::string> modelv;
          if (useimage) {
	    if(sm_p) destroySkyEquation();
	    if(!ft_p) createFTMachine();
	    sm_p = new CleanImageSkyModel();
	    sm_p->add(*tmodimage,1);
	    useModelCol_p=true;
	     ft_p->setFreqInterpolation("linear");
	    setSkyEquation();
	    se_p->predict(false);
	    destroySkyEquation();
          }
          else if(tempCLs[selspw] != "")
            ft(modelv, tempCLs[selspw], false);
          else
            os << LogIO::NORMAL
               << "Skipping an empty component list for spw " << rawspwid
               << LogIO::POST;
        };
	
        if (tmodimage) delete tmodimage;
        tmodimage=NULL;
        //	if (TableUtil::canDeleteTable("temp.setjy.image")) TableUtil::deleteTable("temp.setjy.image");
      }

      // Delete the temporary component lists.  Do it after ft() has been run
      // for all the spws because some spws with the same center frequency may
      // be sharing component lists.
      for(unsigned int selspw = 0; selspw < nspws; ++selspw)
	if(tempCLs[selspw] != "" && TableUtil::canDeleteTable(tempCLs[selspw]))
	  TableUtil::deleteTable(tempCLs[selspw]);
    }
    this->writeHistory(os);
    this->unlock();
    return true;

  } catch (AipsError x) {
    this->unlock();
    for(int i = tempCLs.nelements(); i--;){
      if(tempCLs[i] != "")
        TableUtil::deleteTable(tempCLs[i]);
    }
    if (tmodimage) delete tmodimage; tmodimage=NULL;
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
    return false;
  } 
  return true;
}

bool Imager::clone(const std::string& imageName, const std::string& newImageName)
{
  //if(!valid()) return False;
  // This is not needed if(!assertDefinedImageParameters()) return False;
  LogIO os(LogOrigin("imager", "clone()", WHERE));
  try {
    PagedImage<float> oldImage(imageName);
    PagedImage<float> newImage(TiledShape(oldImage.shape(),
					  oldImage.niceCursorShape()), oldImage.coordinates(),
			       newImageName);
    newImage.set(0.0);
    newImage.table().flush(true, true);
  } catch (AipsError x) {
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
    return false;
  } 
  return true;
}

// Make an empty image
bool Imager::make(const std::string& model)
{

#ifdef PABLO_IO
  traceEvent(1,"Entering Imager::make",21);
#endif

  if(!valid())
    {

#ifdef PABLO_IO
      traceEvent(1,"Exiting Imager::make",20);
#endif

      return false;
    }
  LogIO os(LogOrigin("imager", "make()", WHERE));
  
  this->lock();
  try {
    if(!assertDefinedImageParameters())
      {

#ifdef PABLO_IO
	traceEvent(1,"Exiting Imager::make",20);
#endif

	return false;
      }
    
    // Make an image with the required shape and coordinates
    std::string modelName(model);
    if(modelName=="") modelName=imageName()+".model";
    os << LogIO::DEBUG1
       << "Making empty image: " << modelName << LogIO::POST;
    
    removeTable(modelName);
    CoordinateSystem coords;
    //if(!imagecoordinates(coords, false)) 
    if(!imagecoordinates2(coords, false)) 
      {

#ifdef PABLO_IO
	traceEvent(1,"Exiting Imager::make",20);
#endif
	this->unlock();
	return false;
      }
    this->makeEmptyImage(coords, modelName, fieldid_p);
    this->unlock();
    
#ifdef PABLO_IO
    traceEvent(1,"Exiting Imager::make",20);
#endif

    return true;
  } catch (AipsError x) {
    this->unlock();
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;

#ifdef PABLO_IO
    traceEvent(1,"Exiting Imager::make",20);
#endif

    return false;

  } 
  this->unlock();

#ifdef PABLO_IO
  traceEvent(1,"Exiting Imager::make",20);
#endif

  return true;
}

// Fit the psf. If psf is blank then make the psf first.
bool Imager::fitpsf(const std::string& psf, Quantity& mbmaj, Quantity& mbmin,
		    Quantity& mbpa)
{

#ifdef PABLO_IO
  traceEvent(1,"Entering Imager::fitpsf",23);
#endif

  if(!valid()) 
    {

#ifdef PABLO_IO
      traceEvent(1,"Exiting Imager::fitps",22);
#endif

      return false;
    }
  LogIO os(LogOrigin("imager", "fitpsf()", WHERE));
  
  this->lock();
  try {
    if(!assertDefinedImageParameters()) 
      {

#ifdef PABLO_IO
	traceEvent(1,"Exiting Imager::fitps",22);
#endif
	this->unlock();
	return false;
      }
    
    os << LogIO::NORMAL << "Fitting to psf" << LogIO::POST; // Loglevel PROGRESS
    
    std::string lpsf; lpsf=psf;
    if(lpsf=="") {
      lpsf=imageName()+".psf";
      makeimage("psf", lpsf);
    }

    if(!Table::isReadable(lpsf)) {
      this->unlock();
      os << LogIO::SEVERE << "PSF image " << lpsf << " does not exist"
	 << LogIO::POST;

#ifdef PABLO_IO
     traceEvent(1,"Exiting Imager::fitpsf",22);
#endif

      return false;
    }

    PagedImage<float> psfImage(lpsf);
    StokesImageUtil::FitGaussianPSF(psfImage, mbmaj, mbmin, mbpa);
    bmaj_p=mbmaj;
    bmin_p=mbmin;
    bpa_p=mbpa;
    beamValid_p=true;
    
    os << LogIO::NORMAL // Loglevel INFO
       << "  Beam fit: " << bmaj_p.get("arcsec").getValue() << " by "
       << bmin_p.get("arcsec").getValue() << " (arcsec) at pa " 
       << bpa_p.get("deg").getValue() << " (deg) " << endl;

    this->unlock();
    
#ifdef PABLO_IO
     traceEvent(1,"Exiting Imager::fitps",22);
#endif

return true;
  } catch (AipsError x) {
    this->unlock();
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;

#ifdef PABLO_IO
     traceEvent(1,"Exiting Imager::fitps",22);
#endif

     return false;
  } 
  this->unlock();

#ifdef PABLO_IO
  traceEvent(1,"Exiting Imager::fitps",22);
#endif

  return true;
}


bool Imager::setscales(const std::string& scaleMethod,
			    const int inscales,
			    const Vector<float>& userScaleSizes)
{
  scaleMethod_p = scaleMethod;
  userScaleSizes_p.resize(userScaleSizes.nelements());
  userScaleSizes_p = userScaleSizes;
  if (scaleMethod_p == "uservector") {
    nscales_p =  userScaleSizes.nelements();
  } else {
    nscales_p = inscales;
  }
  //Force the creation of a new sm_p with the new scales
  destroySkyEquation();
  scaleInfoValid_p = true;
  return true;
};

bool Imager::setSmallScaleBias(const float inbias)
{ 
  smallScaleBias_p = inbias;
  return true;
}

// Added for wb algo.
bool Imager::settaylorterms(const int intaylor,const double inreffreq)
{
  ntaylor_p = intaylor;
  reffreq_p = inreffreq;
  return true;
};

// Set the beam
bool Imager::setbeam(const Quantity& mbmaj, const Quantity& mbmin,
		     const Quantity& mbpa)
{
  if(!valid()) return false;
  
  LogIO os(LogOrigin("imager", "setbeam()", WHERE));
  
  bmaj_p=mbmaj;
  bmin_p=mbmin;
  bpa_p=mbpa;
  beamValid_p=true;
    
  return true;
}

// Plot the uv plane
bool Imager::plotuv(const bool rotate)
{
#ifndef CASA_STANDALONE

  if(!valid()) return false;
  
  LogIO os(LogOrigin("imager", "plotuv()", WHERE));
  
  this->lock();
  try {
    os << LogIO::NORMAL // Loglevel PROGRESS
       << "Plotting uv coverage for currently selected data" << LogIO::POST;
    
    ROVisIter& vi(*rvi_p);
    VisBuffer vb(vi);
    
    unsigned int nVis = count_visibilities(rvi_p, true, true);
    
    if(nVis==0) {
      this->unlock();
      os << LogIO::SEVERE << "No unflagged visibilities" << LogIO::POST;
      return false;
    }
    
    if(rotate) {
      os << LogIO::NORMAL // Loglevel INFO
         << "UVW will be rotated to specified phase center" << LogIO::POST;    
    }
    
    
    Vector<float> u(nVis); u=0.0;
    Vector<float> v(nVis); v=0.0;
    Vector<float> uRotated(nVis); uRotated=0.0;
    Vector<float> vRotated(nVis); vRotated=0.0;
    float maxAbsUV=0.0;
    
    int iVis=0;
    for (vi.originChunks();vi.moreChunks();vi.nextChunk()) {
      for (vi.origin();vi.more();vi++) {
	int nRow=vb.nRow();
	int nChan=vb.nChannel();
	Vector<double> uvwRotated(3);
	MeasFrame mFrame((MEpoch(Quantity(vb.time()(0), "s"))), mLocation_p);
	UVWMachine uvwMachine(phaseCenter_p, vb.phaseCenter(), mFrame);
	for (int row=0; row<nRow; ++row) {
	  if(rotate) {
	    for (int dim=0;dim<3;++dim) {
	      uvwRotated(dim)=vb.uvw()(row)(dim);
	    }
	    uvwMachine.convertUVW(uvwRotated);
	  }
	  
	  for (int chn=0; chn<nChan; ++chn) {
	    if(!vb.flag()(chn,row)&&vb.imagingWeight()(chn,row)>0.0) {
	      float f=vb.frequency()(chn)/C::c;
	      u(iVis)=vb.uvw()(row)(0)*f;
	      v(iVis)=vb.uvw()(row)(1)*f;
	      if(abs(u(iVis))>maxAbsUV) maxAbsUV=abs(u(iVis));
	      if(abs(v(iVis))>maxAbsUV) maxAbsUV=abs(v(iVis));
	      if(rotate) {
		uRotated(iVis)=uvwRotated(0)*f;
		vRotated(iVis)=uvwRotated(1)*f;
		if(abs(uRotated(iVis))>maxAbsUV) maxAbsUV=abs(uRotated(iVis));
		if(abs(vRotated(iVis))>maxAbsUV) maxAbsUV=abs(vRotated(iVis));
	      }
	      ++iVis;
	    }
	  }
	}
      }
    }
    
    if(maxAbsUV==0.0) {
      this->unlock();
      os << LogIO::SEVERE << "Maximum uv distance is zero" << LogIO::POST;
      return false;
    }
    else {
      Quantity cell(0.5/maxAbsUV, "rad");
      os << LogIO::NORMAL // Loglevel INFO
         << "Maximum uv distance = " << maxAbsUV << " wavelengths" << endl;
      os << LogIO::NORMAL // Loglevel INFO
         << "Recommended cell size < " << cell.get("arcsec").getValue()
	 << " arcsec" << LogIO::POST;
    }
    
   
    if(rotate) {
    
      PlotServerProxy *plotter = dbus::launch<PlotServerProxy>( );
      dbus::variant panel_id = plotter->panel( "UV-Coverage for "+imageName(), "U (wavelengths)", "V (wavelengths)", "UV-Plot", "right");

      if ( panel_id.type( ) != dbus::variant::INT ) {
	os << LogIO::SEVERE << "failed to start plotter" << LogIO::POST;
	return false;
      }

      plotter->release( panel_id.getInt( ) );
      plotter->scatter(dbus::af(u),dbus::af(v),"blue","unrotated","hexagon",6,-1,panel_id.getInt( ));
      plotter->scatter(dbus::af(uRotated),dbus::af(vRotated),"red","rotated","ellipse",6,-1,panel_id.getInt( ));

    }
    else {
       PlotServerProxy *plotter = dbus::launch<PlotServerProxy>( );
      dbus::variant panel_id = plotter->panel( "UV-Coverage for "+imageName(), "U (wavelengths)", "V (wavelengths)", "UV-Plot" ,"right");

      if ( panel_id.type( ) != dbus::variant::INT ) {
	os << LogIO::SEVERE << "failed to start plotter" << LogIO::POST;
	return false;
      }

      plotter->release( panel_id.getInt( ) );
      plotter->scatter(dbus::af(u),dbus::af(v),"blue","uv in data","rect",6,-1,panel_id.getInt( ));
      u=u*float(-1.0);
      v=v*float(-1.0);
      plotter->scatter(dbus::af(u),dbus::af(v),"red","conjugate","ellipse",6,-1,panel_id.getInt( ));

    }
    
    this->unlock();

  } 
  catch (AipsError x) {
    this->unlock();
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
    return false;
    
  } 
  catch (...) {
    this->unlock();  
  } 
  this->unlock();
  
#endif  

  return true;
}

// Plot the visibilities
bool Imager::plotvis(const std::string& type, const int increment)
{
#ifndef CASA_STANDALONE

  if(!valid()) return false;
  LogIO os(LogOrigin("imager", "plotvis()", WHERE));
  
  this->lock();
  try {
    
    os << LogIO::NORMAL // Loglevel PROGRESS
       << "Plotting Stokes I visibility for currently selected data"
       << LogIO::POST;
    
    
    ROMSColumns msc(*mssel_p);
    bool hasCorrected=!(msc.correctedData().isNull());
    bool hasModel= !(msc.modelData().isNull());

    bool twoPol=true;
    Vector<std::string> polType=msc.feed().polarizationType()(0);
    if (polType(0)!="X" && polType(0)!="Y" &&
	polType(0)!="R" && polType(0)!="L") {
      twoPol=false;
    }
    
    ROVisIter& vi(*rvi_p);
    VisBuffer vb(vi);
    
    int nVis=0;
    int counter=0;
    float maxWeight=0;
    for (vi.originChunks();vi.moreChunks();vi.nextChunk()) {
      for (vi.origin();vi.more();vi++) {
	int nRow=vb.nRow();
	int nChan=vb.nChannel();
	maxWeight=max(maxWeight, max(vb.imagingWeight()));
	for (int row=0; row<nRow; ++row) {
	  for (int chn=0; chn<nChan; ++chn) {
	    if(!vb.flag()(chn,row)&&vb.imagingWeight()(chn,row)>0.0) {
	      ++counter;
	      if(counter==increment) {
		counter=0;
		++nVis;
	      }
	    }
	  }
	}
      }
    }
    
    if(nVis==0) {
      os << LogIO::SEVERE << "No unflagged visibilities" << LogIO::POST;
      if(maxWeight <=0){
	os << LogIO::SEVERE << "Max of imaging-weight is " << maxWeight 
	   << LogIO::POST;
	os << LogIO::SEVERE << "Try setting it with the function weight"  
	   << LogIO::POST;
      }
      this->unlock();
      return false;
    }
    
    if(increment>1) {
      os << LogIO::NORMAL << "For increment = " << increment << ", found " << nVis // Loglevel INFO
	 << " points for plotting" << endl;
    }
    else {
      os << LogIO::NORMAL << "Found " << nVis << " points for plotting" << endl; // Loglevel INFO
    }
    Vector<float> amp(nVis); amp=0.0;
    Vector<float> correctedAmp(nVis); correctedAmp=0.0;
    Vector<float> modelAmp(nVis); modelAmp=0.0;
    Vector<float> residualAmp(nVis); residualAmp=0.0;
    Vector<float> uvDistance(nVis); uvDistance=0.0;
   
    if(!hasModel)
      modelAmp.resize();
    if(!hasCorrected)
      correctedAmp.resize();
    if(!hasCorrected || !hasModel)
      residualAmp.resize();
    
    float maxuvDistance=0.0;
    float maxAmp=0.0;
    float maxCorrectedAmp=0.0;
    float maxModelAmp=0.0;
    float maxResidualAmp=0.0;
    int iVis=0;
    counter=0;
    vi.originChunks();
     vi.origin();
     unsigned int numCorrPol=vb.modelVisCube().shape()(0)-1;
    for (vi.originChunks();vi.moreChunks();vi.nextChunk()) {
      for (vi.origin();vi.more();vi++) {
	int nRow=vb.nRow();
	int nChan=vb.nChannel();
	for (int row=0; row<nRow; ++row) {
	  for (int chn=0; chn<nChan; ++chn) {
	    if(!vb.flag()(chn,row)&&vb.imagingWeight()(chn,row)>0.0) {
	      ++counter;
	      if(counter==increment) {
		counter=0;
		float f=vb.frequency()(chn)/C::c;
		float u=vb.uvw()(row)(0)*f;
		float v=vb.uvw()(row)(1)*f;
		uvDistance(iVis)=sqrt(square(u)+square(v));
		if(twoPol) {
		  amp(iVis)=sqrt((square(abs(vb.visCube()(0,chn,row)))+
				  square(abs(vb.visCube()(numCorrPol,chn,row))))/2.0);
		  if(hasCorrected)
		    correctedAmp(iVis)=
		      sqrt((square(abs(vb.correctedVisCube()(0,chn,row)))+
			    square(abs(vb.correctedVisCube()(numCorrPol,chn,row))))/2.0);
		  if(hasModel)
		    modelAmp(iVis)=
		      sqrt((square(abs(vb.modelVisCube()(0,chn,row)))+
			    square(abs(vb.modelVisCube()(numCorrPol,chn,row))))/2.0);
		  if(hasCorrected && hasModel)
		    residualAmp(iVis)=
		      sqrt((square(abs(vb.modelVisCube()(0,chn,row)-
				       vb.correctedVisCube()(0,chn,row)))+
			    square(abs(vb.modelVisCube()(numCorrPol,chn,row)-
				       vb.correctedVisCube()(numCorrPol,chn,row))))/2.0);
		}
		else {
		  amp(iVis)=abs(vb.visCube()(0,chn,row));
		  if(hasCorrected)
		    correctedAmp(iVis)=abs(vb.correctedVisCube()(0,chn,row));
		   if(hasModel)
		     modelAmp(iVis)=abs(vb.modelVisCube()(0,chn,row));
		  if(hasCorrected && hasModel) 
		    residualAmp(iVis)=
		      abs(vb.modelVisCube()(0,chn,row)-
			  vb.correctedVisCube()(0,chn,row));
		}
		if(uvDistance(iVis)>maxuvDistance) {
		  maxuvDistance=uvDistance(iVis);
		}
		if(amp(iVis)>maxAmp) {
		  maxAmp=amp(iVis);
		}
		if(hasCorrected && (correctedAmp(iVis)>maxCorrectedAmp)) {
		  maxCorrectedAmp=correctedAmp(iVis);
		}
		if(hasModel && (modelAmp(iVis)>maxModelAmp)) {
		  maxModelAmp=modelAmp(iVis);
		}
		if((hasModel&&hasCorrected) && (residualAmp(iVis)>maxResidualAmp)) {
		  maxResidualAmp=residualAmp(iVis);
		}
		++iVis;
	      }
	    }
	  }
	}
      }
    }
    
    if(maxuvDistance==0.0) {
      os << LogIO::SEVERE << "Maximum uv distance is zero" << LogIO::POST;
      this->unlock();
      return false;
    }
    


    

    float Ymax(0.0);

    if ((type.find("corrected") != std::string::npos) && hasCorrected)
      if(maxCorrectedAmp>Ymax) Ymax = maxCorrectedAmp;

    if ((type.find("model") != std::string::npos) && hasModel)
      if(maxModelAmp>Ymax)     Ymax = maxModelAmp;

    if ((type.find("residual") != std::string::npos) && (hasModel && hasCorrected))
      if(maxResidualAmp>Ymax)  Ymax = maxResidualAmp;

    if ((type.find("observed") != std::string::npos))
      if(maxAmp>Ymax)          Ymax = maxAmp;

    if ((type=="all") || (type == ""))
      {
	if (maxAmp > Ymax)       Ymax = maxAmp;
	if(hasCorrected && (maxCorrectedAmp>Ymax)) Ymax = maxCorrectedAmp;
	if(hasModel && (maxModelAmp>Ymax))     Ymax = maxModelAmp;
	if((hasModel && hasCorrected) && maxResidualAmp>Ymax)  Ymax = maxResidualAmp;
      }
    PlotServerProxy *plotter = dbus::launch<PlotServerProxy>( );
    dbus::variant panel_id = plotter->panel( "Stokes I Visibility for "+imageName(),"UVDistance (wavelengths)" , "Amplitude", "Vis-Plot", "right");
    
    if ( panel_id.type( ) != dbus::variant::INT ) {
      os << LogIO::SEVERE << "failed to start plotter" << LogIO::POST;
      return false;
    }

    plotter->release( panel_id.getInt( ) );

    if(type=="all"||type==""||(type.find("observed") != std::string::npos)) {
      plotter->scatter(dbus::af(uvDistance),dbus::af(amp),"blue","observed","hexagon",6,-1,panel_id.getInt( ));
      
    }
    if((type=="all"||type==""||(type.find("corrected") != std::string::npos)) && hasCorrected) {
      plotter->scatter(dbus::af(uvDistance),dbus::af(correctedAmp),"red","corrected","ellipse",6,-1,panel_id.getInt( ));
    }
    if((type=="all"||type==""||(type.find("model") != std::string::npos)) && hasModel) {
      plotter->scatter(dbus::af(uvDistance),dbus::af(modelAmp),"green","model","rect",6,-1,panel_id.getInt( ));
    }
    if((type=="all"||type==""||(type.find("residual") != std::string::npos)) && (hasCorrected && hasModel)) {
      plotter->scatter(dbus::af(uvDistance),dbus::af(residualAmp),"yellow","residual","cross",6,-1,panel_id.getInt( ));
    }

   


    
    this->unlock();
    return true;
  } catch (AipsError x) {
    this->unlock();
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
    return false;
  } 
  this->unlock();

#endif

  return true;
}

// Plot the weights
bool Imager::plotweights(const bool gridded, const int increment)
{
#ifndef CASA_STANDALONE

  if(!valid()) return false;
  LogIO os(LogOrigin("imager", "plotweights()", WHERE));
  
  this->lock();
  try {
    
    
    os << LogIO::NORMAL // Loglevel PROGRESS
       << "Plotting imaging weights for currently selected data"
       << LogIO::POST;
    
    ROVisIter& vi(*rvi_p);
    VisBuffer vb(vi);
    
    if(gridded) {
      if(!assertDefinedImageParameters()) {this->unlock(); return false;}
      // First find the gridded weights
      float uscale, vscale;
      int uorigin, vorigin;
      uscale=(nx_p*mcellx_p.get("rad").getValue())/2.0;
      vscale=(ny_p*mcelly_p.get("rad").getValue())/2.0;
      uorigin=nx_p/2;
      vorigin=ny_p/2;
      
      // Simply declare a big matrix 
      float maxWeight=0.0;
      Matrix<float> gwt(nx_p,ny_p);
      gwt=0.0;
      
      float u, v;
      float sumwt=0.0;
      for (vi.originChunks();vi.moreChunks();vi.nextChunk()) {
	for (vi.origin();vi.more();vi++) {
	  int nRow=vb.nRow();
	  int nChan=vb.nChannel();
	  for (int row=0; row<nRow; ++row) {
	    for (int chn=0; chn<nChan; ++chn) {
	      if(!vb.flag()(chn,row)&&vb.imagingWeight()(chn,row)>0.0) {
		float f=vb.frequency()(chn)/C::c;
		u=vb.uvw()(row)(0)*f; 
		v=vb.uvw()(row)(1)*f;
		int ucell=int(uscale*u+uorigin);
		int vcell=int(vscale*v+vorigin);
		if((ucell>0)&&(ucell<nx_p)&&(vcell>0)&&(vcell<ny_p)) {
		  gwt(ucell,vcell)+=vb.imagingWeight()(chn,row);
		  sumwt+=vb.imagingWeight()(chn,row);
		  if(vb.imagingWeight()(chn,row)>maxWeight) {
		    maxWeight=vb.imagingWeight()(chn,row);
		  }
		}
		ucell=int(-uscale*u+uorigin);
		vcell=int(-vscale*v+vorigin);
		if((ucell>0)&&(ucell<nx_p)&&(vcell>0)&&(vcell<ny_p)) {
		  gwt(ucell,vcell)+=vb.imagingWeight()(chn,row);
		}
	      }
	    }
	  }
	}
      }
      
      if(sumwt>0.0) {
	os << LogIO::NORMAL << "Sum of weights = " << sumwt << endl; // Loglevel INFO
      }
      else {
	this->unlock();
	os << LogIO::SEVERE << "Sum of weights is zero: perhaps you need to weight the data"
	   << LogIO::POST;
	  return false;
      }
     
      
      //Float umax=Float(nx_p/2)/uscale;
      //Float vmax=Float(ny_p/2)/vscale;


      PlotServerProxy *plotter = dbus::launch<PlotServerProxy>( );
      dbus::variant panel_id = plotter->panel( "Gridded weights for "+imageName(), "U (wavelengths)", "V (wavelengths)", "ImagingWeight-plot" );
      if ( panel_id.type() != dbus::variant::INT ) {
	  os << "failed to create plot panel" << LogIO::WARN << LogIO::POST;
	  return false;
      }

      plotter->release( panel_id.getInt( ) );

      gwt=float(0xFFFFFF)-gwt*(float(0xFFFFFF)/maxWeight);
      IPosition shape = gwt.shape( );
      //bool deleteit = false;
      std::vector<double> data(shape[0] * shape[1]);
      int off = 0;
      for ( int column=0; column < shape[1]; ++column ) {
	for ( int row=0; row < shape[0]; ++row ) {
	  data[off++] = gwt(row,column);
	}
      }

      plotter->raster( data, (int) shape[1], (int) shape[0] );


    }
    else {
      
      // Now do the points plot
      int nVis=0;
      int counter=0;
      float maxWeight=0.0;
      for (vi.originChunks();vi.moreChunks();vi.nextChunk()) {
	for (vi.origin();vi.more();vi++) {
	  int nRow=vb.nRow();
	  int nChan=vb.nChannel();
	  for (int row=0; row<nRow; ++row) {
	    for (int chn=0; chn<nChan; ++chn) {
	      if(!vb.flag()(chn,row)&&vb.imagingWeight()(chn,row)>0.0) {
		++counter;
		if(counter==increment) {
		  counter=0;
		  ++nVis;
		}
	      }
	    }
	  }
	}
      }
      
      if(increment>1) {
	os << LogIO::NORMAL // Loglevel INFO
           << "For increment = " << increment << ", found " << nVis
	   << " points for plotting" << endl;
      }
      else {
	os << LogIO::NORMAL // Loglevel INFO
           << "Found " << nVis << " points for plotting" << endl;
      }
      
      float maxuvDistance=0.0;
      Vector<float> weights(nVis);
      Vector<float> uvDistance(nVis);
      weights=0.0;
      uvDistance=0.0;
      
      int iVis=0;
      for (vi.originChunks();vi.moreChunks();vi.nextChunk()) {
	for (vi.origin();vi.more();vi++) {
	  int nRow=vb.nRow();
	  int nChan=vb.nChannel();
	  for (int row=0; row<nRow; ++row) {
	    for (int chn=0; chn<nChan; ++chn) {
	      if(!vb.flag()(chn,row)&&vb.imagingWeight()(chn,row)>0.0) {
		++counter;
		if(counter==increment) {
		  float f=vb.frequency()(chn)/C::c;
		  float u=vb.uvw()(row)(0)*f;
		  float v=vb.uvw()(row)(1)*f;
		  uvDistance(iVis)=sqrt(square(u)+square(v));
		  weights(iVis)=vb.imagingWeight()(chn,row);
		  if(vb.imagingWeight()(chn,row)>maxWeight) {
		    maxWeight=vb.imagingWeight()(chn,row);
		  }
		  if(uvDistance(iVis)>maxuvDistance) {
		    maxuvDistance=uvDistance(iVis);
		  }
		  counter=0;
		  ++iVis;
		}
	      }
	    }
	  }
	}
      }
      
      if(maxuvDistance==0.0) {
	this->unlock();
	os << LogIO::SEVERE << "Maximum uv distance is zero" << LogIO::POST;
	return false;
      }


      PlotServerProxy *plotter = dbus::launch<PlotServerProxy>( );
      dbus::variant panel_id = plotter->panel( "Weights for "+imageName(), "UVDistance (wavelengths)", "Weights", "ImagingWeight-plot" );

      if ( panel_id.type( ) != dbus::variant::INT ) {
	os << LogIO::SEVERE << "failed to start plotter" << LogIO::POST;
	return false;
      }

      plotter->release( panel_id.getInt( ) );
      plotter->scatter(dbus::af(uvDistance),dbus::af(weights),"blue","","hexagon",4,-1,panel_id.getInt( ));

    }
    

    
    this->unlock();
    return true;
  } catch (AipsError x) {
    this->unlock();
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
    return false;
  } 
  this->unlock();

#endif

  return true;
}

bool Imager::clipvis(const Quantity& threshold)
{

  if(!valid()) return false;
  
  LogIO os(LogOrigin("imager", "clipvis()", WHERE));
  
  this->lock();
  try {
    
    float thres=threshold.get("Jy").getValue();
    
    os << LogIO::NORMAL // Loglevel PROGRESS
       << "Clipping visibilities where residual visibility > "
       << thres << " Jy" << LogIO::POST;
    if(!wvi_p){
      os << LogIO::WARN
         << "Cannot clip visibilities in read only mode of ms" 
	 << LogIO::POST;
      return false;
    }
    VisIter& vi(*wvi_p);
    VisBuffer vb(vi);
    

    vi.originChunks();
    vi.origin();
// Making sure picking LL for [RR RL LR LL] correlations or [RR LL] 
    unsigned int numCorrPol=vb.modelVisCube().shape()(0) - 1 ;
    int nBad=0;
    for (vi.originChunks();vi.moreChunks();vi.nextChunk()) {
      for (vi.origin();vi.more();vi++) {
	int nRow=vb.nRow();
	int nChan=vb.nChannel();
	for (int row=0; row<nRow; ++row) {
	  for (int chn=0; chn<nChan; ++chn) {
	    if(!vb.flag()(chn,row)) {
	      float residualAmp=
		sqrt((square(abs(vb.modelVisCube()(0,chn,row)-
				 vb.correctedVisCube()(0,chn,row)))+
		      square(abs(vb.modelVisCube()(numCorrPol,chn,row)-
				 vb.correctedVisCube()(numCorrPol,chn,row))))/2.0);
	      if(residualAmp>thres) {
		vb.flag()(chn,row)=true;
		++nBad;
	      }
	    }
	  }
	}
	vi.setFlag(vb.flag());
      }
    }
    
    os << LogIO::NORMAL << "Flagged " << nBad << " points" << LogIO::POST; // Loglevel INFO
    
    this->unlock();
    return true;
  } catch (AipsError x) {
    this->unlock();
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
  } 
  this->unlock();

  return true;
}

// Plot various ids
bool Imager::plotsummary()
{
  
  if(!valid()) return false;
  
  LogIO os(LogOrigin("imager", "plotsummary()", WHERE));
  
  os << LogIO::WARN << "NOT implemented " << LogIO::POST;
  return false;

  this->lock();
  try {
    /*
    os << "Plotting field and spectral window ids for currently selected data" << LogIO::POST;
    
    ROVisIter& vi(*rvi_p);
    VisBuffer vb(vi);
    
    Int nVis=0;
    for (vi.originChunks();vi.moreChunks();vi.nextChunk()) {
      for (vi.origin();vi.more();vi++) {
	Int nRow=vb.nRow();
	for (Int row=0; row<nRow; ++row) {
	  ++nVis;
	}
      }
    }
    
    os << "Found " << nVis << " selected records" << LogIO::POST;
    
    Vector<Float> fieldId(nVis);
    Vector<Float> spectralWindowId(nVis);
    Vector<Double> t(nVis);
    
    Int maxFieldId=0;
    Int maxSpectralWindowId=0;
    Int iVis=0;
    for (vi.originChunks();vi.moreChunks();vi.nextChunk()) {
      for (vi.origin();vi.more();vi++) {
	Int nRow=vb.nRow();
	for (Int row=0; row<nRow; ++row) {
	  t(iVis)=vb.time()(row);
	  fieldId(iVis)=vb.fieldId()+1.0;
	  spectralWindowId(iVis)=vb.spectralWindow()+1.003;
	  if(Int(fieldId(iVis))>maxFieldId) maxFieldId=Int(fieldId(iVis));
	  if(Int(spectralWindowId(iVis))>maxSpectralWindowId)
	    maxSpectralWindowId=Int(spectralWindowId(iVis));
	  ++iVis;
	}
      }
    }
    
    Double tStart=t(0);
    Vector<Float> timeFloat(nVis);
    for(Int i=0;i<nVis;++i) {
      timeFloat(i)=Float(t(i)-tStart);
    }
    
    ROMSColumns msc(*ms_p);
    PGPlotter plotter=getPGPlotter();
    plotter.subp(1, 2);
    plotter.page();
    plotter.swin(timeFloat(0), timeFloat(nVis-1)*1.20, 0, Float(maxFieldId)*1.1);
    plotter.tbox("BCSNTZHFO", 0.0, 0, "ABCNTS", 0.0, 0);
    String xLabel="Time (offset from " + MVTime(tStart/86400.0).string() + ")";
    plotter.lab(xLabel, "ID", "Field IDs for " +imageName());
    plotter.sci(1);
    for (Int fid=0;fid<maxFieldId;++fid) {
      String fieldName=msc.field().name()(fid);
      plotter.text(1.02*timeFloat(nVis-1), Float(fid+1), fieldName);
    }
    plotter.pt(timeFloat,fieldId,-1);
    plotter.page();
    plotter.swin(timeFloat(0), timeFloat(nVis-1)*1.20, 0,
		 Float(maxSpectralWindowId)*1.1);
    plotter.tbox("BCSNTZHFO", 0.0, 0, "ABCNTS", 0.0, 0);
    xLabel="Time (offset from " + MVTime(tStart/86400.0).string() + ")";
    plotter.lab(xLabel, "ID", "Spectral Window IDs for " +imageName());
    plotter.sci(1);
    for(Int spwId=0;spwId<maxSpectralWindowId;++spwId) {
      Vector<Double> chanFreq=msc.spectralWindow().chanFreq()(spwId); 
      ostringstream spwString;
      spwString<<chanFreq(0)/1.0e9<<" GHz";
      plotter.text(1.02*timeFloat(nVis-1), Float(spwId+1),
		   spwString);
    }
    plotter.pt(timeFloat,spectralWindowId,-1);
    plotter.iden();
    this->unlock();
    return True;
    */
  } catch (AipsError x) {
    this->unlock();
    os << LogIO::SEVERE << "Exception: " << x.getMesg() << LogIO::POST;
    return false;
  } 
    
  this->unlock();

  return true;
}


bool Imager::detached() const
{
  if (ms_p == nullptr) {
    LogIO os(LogOrigin("imager", "detached()", WHERE));
    os << LogIO::SEVERE << 
      "imager is detached - cannot perform operation." << endl <<
      "Call imager.open('filename') to reattach." << LogIO::POST;
    return true;
  }
  return false;
}

bool Imager::makemodelfromsd(const std::string& sdImage, const std::string& modelImage,
			     const std::string& lowPSF, std::string& maskImage)
{

 if(!valid()) return false;
  
  LogIO os(LogOrigin("imager", "makemodelfromsd()", WHERE));
  
  try {
    
    if(!Table::isReadable(sdImage)){
      os << LogIO::SEVERE  << "Single Dish " << sdImage 
	 << "  image is not readable" << LogIO::EXCEPTION;
      
      return false;
    }

    os << LogIO::NORMAL << "Creating an initial model image " << modelImage  // Loglevel INFO
       << " from single dish image " << sdImage << LogIO::POST;
    
    CoordinateSystem coordsys;
    //imagecoordinates(coordsys);
    imagecoordinates2(coordsys);
    std::string modelName=modelImage;
    this->makeEmptyImage(coordsys, modelName, fieldid_p);
    
    PagedImage<float> model(modelImage);
    PagedImage<float> low0(sdImage);
    std::string sdObs=low0.coordinates().obsInfo().telescope();

    Vector<Quantum<double> > lBeam;
    ImageInfo lowInfo=low0.imageInfo();
    ///lBeam=lowInfo.restoringBeam();      // not in nrao-nov12 anymore
  
    float beamFactor=-1.0;

    
    // regrid the single dish image
    {
      ImageRegrid<float> ir;
      IPosition axes(3,0,1,3);   // if its a cube, regrid the spectral too
      ir.regrid(model, Interpolate2D::LINEAR, axes, low0);
    }
    
  

    // Will need to make a complex image to apply the beam
    TempImage<Complex> ctemp(model.shape(), model.coordinates());
    if(lowPSF=="") {
      os << LogIO::NORMAL // Loglevel INFO
         << "Using primary beam of single dish to determine flux scale"
         << LogIO::POST;

      TempImage<float> beamTemp(model.shape(), model.coordinates());
      //Make the PB accordingly
      if((lBeam.nelements()==0) || 
	 (lBeam.nelements()>0)&&(lBeam(0).get("arcsec").getValue()==0.0)) {
      
	if (doDefaultVP_p) { 
	  if(telescope_p!=""){
	    ObsInfo myobsinfo=this->latestObsInfo();
	    myobsinfo.setTelescope(telescope_p);
	    coordsys.setObsInfo(myobsinfo);
	    
	  }
	  else{
	    if(sdObs != ""){
	      telescope_p=sdObs;
	      ObsInfo myobsinfo=this->latestObsInfo();
	      myobsinfo.setTelescope(telescope_p);
	      coordsys.setObsInfo(myobsinfo);
	    }
	    else{
	      telescope_p=coordsys.obsInfo().telescope();
	    }
	  }
	  beamTemp.setCoordinateInfo(coordsys);
	  this->makePBImage(beamTemp);
	 
	}
	else{
	  Table vpTable(vpTableStr_p);
	  this->makePBImage(vpTable, beamTemp);	
	}
	lBeam.resize(3);
	StokesImageUtil::FitGaussianPSF(beamTemp, lBeam(0), lBeam(1), lBeam(2));
	LatticeExprNode sumImage = sum(beamTemp);
	beamFactor=sumImage.getFloat();
	
      }
      
      
    }
    else {
      os << LogIO::NORMAL // Loglevel INFO
         << "Using specified low resolution PSF to determine sd flux scale"
         << LogIO::POST;
      // regrid the single dish psf
      PagedImage<float> lowpsf0(lowPSF);
      TempImage<float> lowpsf(model.shape(), model.coordinates());
      {
	ImageRegrid<float> ir;
	IPosition axes(2,0,1);   //
	ir.regrid(lowpsf, Interpolate2D::LINEAR, axes, lowpsf0);
      }
      LatticeExprNode sumImage = sum(lowpsf);
      beamFactor=sumImage.getFloat();
      if((lBeam.nelements()>0)&&(lBeam(0).get("arcsec").getValue()==0.0)) {
	os << LogIO::NORMAL << "Finding SD beam from given PSF" << LogIO::POST; // Loglevel PROGRESS
	lBeam.resize(3);
	StokesImageUtil::FitGaussianPSF(lowpsf0, lBeam(0), lBeam(1), lBeam(2));
      }
    }
    

    // This factor comes from the beam volumes
    if(sdScale_p!=1.0)
      os << LogIO::DEBUG1
         << "Multiplying single dish data by user specified factor "
         << sdScale_p << LogIO::POST;
    float sdScaling  = sdScale_p;
    if((lBeam(0).get("arcsec").getValue()>0.0)&&
       (lBeam(1).get("arcsec").getValue()>0.0)) {
      int directionIndex=model.coordinates().findCoordinate(Coordinate::DIRECTION);
      DirectionCoordinate
	directionCoord=model.coordinates().directionCoordinate(directionIndex);
      Vector<std::string> units(2); units.set("arcsec");
      directionCoord.setWorldAxisUnits(units); 
      Vector<double> incr= directionCoord.increment();
      if(beamFactor >0.0) {
	beamFactor=1.0/beamFactor;
      }
      else{
	//	beamFactor=
	//	  abs(incr(0)*incr(1))/(lBeam(0).get("arcsec").getValue()*lBeam(1).get("arcsec").getValue()*1.162);
	//Brute Force for now.
	IPosition imshape(4, nx_p, ny_p, 1, 1);
	TempImage<float> lowpsf(imshape, coordsys);
	lowpsf.set(0.0);
	IPosition center(4, int((nx_p/4)*2), int((ny_p/4)*2),0,0);
        lowpsf.putAt(1.0, center);
	StokesImageUtil::Convolve(lowpsf, lBeam(0), lBeam(1),lBeam(2), false);
	LatticeExprNode sumImage = sum(lowpsf);
	beamFactor=1.0/sumImage.getFloat();

	
      }
      os << LogIO::NORMAL << "Beam volume factor  " // Loglevel INFO
	 <<  beamFactor << LogIO::POST;
      sdScaling*=beamFactor;
    }
    else {
      os << LogIO::WARN << "Insufficient information to scale correctly" << LogIO::POST;
    }
 
    //Convert to Jy/pixel
    model.copyData(  (LatticeExpr<float>)((model * sdScaling)));
    model.setUnits(Unit("Jy/pixel"));
    
    //make a mask image
    this->makeEmptyImage(coordsys, maskImage, fieldid_p);
    PagedImage<float> mask(maskImage);
    mask.set(1.0);
    ArrayLattice<bool> sdMask(model.getMask());
    mask.copyData( LatticeExpr<float> (mask* ntrue(sdMask)*model));
    StokesImageUtil::MaskFrom(mask, mask, Quantity(0.0, "Jy"));
    model.copyData( LatticeExpr<float> (mask*model));
    return true;
  } catch (AipsError x) {
    os << LogIO::SEVERE << "Caught exception: " << x.getMesg()
       << LogIO::POST;
    return false;
  } 
  
  return true;


}


#ifndef CASA_STANDALONE
class interactive_clean_callback {
    public:
	interactive_clean_callback( ) { }
	casacore::dbus::variant result( ) { return casacore::dbus::toVariant(result_); }
	bool callback( const DBus::Message & msg );
    private:
	DBus::Variant result_;
};

bool interactive_clean_callback::callback( const DBus::Message &msg ) {
    if (msg.is_signal("edu.nrao.casa.viewer","interact")) {
	DBus::MessageIter ri = msg.reader( );
	::operator >>(ri,result_);
	casacore::DBusSession::instance( ).dispatcher( ).leave( );
    }
    return true;
}
#endif

int Imager::interactivemask(const std::string& image, const std::string& mask,
			    int& niter, int& ncycles, std::string& thresh, const bool forceReload){

#ifndef CASA_STANDALONE

  LogIO os(LogOrigin("Imager", "interactivemask()", WHERE));
   if(Table::isReadable(mask)) {
    if (! Table::isWritable(mask)) {
      os << LogIO::WARN << "Mask image is not modifiable " << LogIO::POST;
      return false;
    }
    //we should regrid here if image and mask do not match
   }
   else{
     clone(image, mask);
   }

   if ( viewer_p == 0 ) {
     viewer_p = dbus::launch<ViewerProxy>( );
     if ( viewer_p == 0 ) {
       os << LogIO::WARN << "failed to launch viewer gui" << LogIO::POST;
       return false;
     }
   }
   if ( clean_panel_p == 0) {
     dbus::variant panel_id = viewer_p->panel( "clean" );
     if ( panel_id.type() != dbus::variant::INT ) {
       os << LogIO::WARN << "failed to create clean panel" << LogIO::POST;
       return false;
     }
     clean_panel_p = panel_id.getInt( );
   }

   if ( image_id_p == 0 || mask_id_p == 0 || forceReload ) {
     //Make sure image left after a "no more" is pressed is cleared
     if(forceReload && image_id_p !=0)
       prev_image_id_p=image_id_p;
     if(forceReload && mask_id_p !=0)
       prev_mask_id_p=mask_id_p;
     if(prev_image_id_p){
       viewer_p->unload( prev_image_id_p );
     }
     if(prev_mask_id_p)
       viewer_p->unload( prev_mask_id_p );
     prev_image_id_p=0;
     prev_mask_id_p=0;
     dbus::variant image_id = viewer_p->load(image, "raster", clean_panel_p);
     if ( image_id.type() != dbus::variant::INT ) {
       os << LogIO::WARN << "failed to load image" << LogIO::POST;
       return false;
     }
     image_id_p = image_id.getInt( );
     
     dbus::variant mask_id = viewer_p->load(mask, "contour", clean_panel_p);
      if ( mask_id.type() != dbus::variant::INT ) {
	os << "failed to load mask" << LogIO::WARN << LogIO::POST;
	return false;
      }
      mask_id_p = mask_id.getInt( );
   } else {
     //viewer_p->reload( clean_panel_p );
     viewer_p->reload(image_id_p);
     viewer_p->reload(mask_id_p);
   }

   
   casacore::dbus::record options;
   options.insert("niter", niter);
   options.insert("ncycle", ncycles);
   options.insert("threshold", thresh);  
   viewer_p->setoptions(options, clean_panel_p);
   
    interactive_clean_callback *mycb = new interactive_clean_callback( );
    DBus::MessageSlot filter;
    filter = new DBus::Callback<interactive_clean_callback,bool,const DBus::Message &>( mycb, &interactive_clean_callback::callback );
    casacore::DBusSession::instance( ).connection( ).add_filter( filter );
    casacore::dbus::variant res = viewer_p->start_interact( dbus::variant(), clean_panel_p);
    casacore::DBusSession::instance( ).dispatcher( ).enter( );
    casacore::DBusSession::instance( ).connection( ).remove_filter( filter );
    casacore::dbus::variant interact_result = mycb->result( );
    delete mycb;


    int result = 0;
    if ( interact_result.type() == dbus::variant::RECORD ) {
      const dbus::record  &rec = interact_result.getRecord( );
      for ( dbus::record::const_iterator iter = rec.begin(); iter != rec.end(); ++iter ) {
	if ( iter->first == "action" ) {
	  if ( iter->second.type( ) != dbus::variant::STRING ) {
	    os << "ill-formed action result" << LogIO::WARN << LogIO::POST;
	    return false;
	  } else {
	    const std::string &action = iter->second.getString( );
	    if ( action == "stop" )
	      result = 2;
	    else if ( action == "no more" )
	      result = 1;
	    else if ( action == "continue" )
	      result = 0;
	    else {
	      os << "ill-formed action result" << LogIO::WARN << LogIO::POST;
	      return false;
	    }
	  }
	} else if ( iter->first == "ncycle" ) {
	  if ( iter->second.type( ) != dbus::variant::INT ) {
	    os << "ill-formed ncycle result" << LogIO::WARN << LogIO::POST;
	    return false;
	  } else {
	    ncycles = iter->second.getInt( );
	  }
	} else if ( iter->first == "niter" ) {
	  if ( iter->second.type( ) != dbus::variant::INT ) {
	    os << "ill-formed niter result" << LogIO::WARN << LogIO::POST;
	    return false;
	  } else {
	    niter = iter->second.getInt( );
	  }
	} else if ( iter->first == "threshold" ) {
	  if ( iter->second.type( ) != dbus::variant::STRING ) {
	    os << "ill-formed threshold result" << LogIO::WARN << LogIO::POST;
	    return false;
	  } else {
	    thresh = iter->second.getString( );
	  }
	}
      }
    } else {
      os << "failed to get a vaild result for viewer" << LogIO::WARN << LogIO::POST;
      return false;
    }
    prev_image_id_p=image_id_p;
    prev_mask_id_p=mask_id_p;

    if(result==1){
      //Keep the image up but clear the next time called
      image_id_p=0;
      mask_id_p=0;
    }
    if(result==2){
      //clean up
      //viewer_p->close(clean_panel_p);
      //viewer_p->done();
      //delete viewer_p;
      //viewer_p=0;
      //viewer_p->unload(image_id_p);
      //viewer_p->unload(mask_id_p);
      //Setting clean_panel_p to 0 seems to do the trick...the above stuff 
      // like done causes a crash after a call again...have to understand that
      viewer_p->close(clean_panel_p);
      clean_panel_p=0;
      image_id_p=0;
      mask_id_p=0;
    }

    // return 0 if "continue"
    // return 1 if "no more interaction"
    // return 2 if "stop"
    return result;
#else
    return 2;
#endif
}

  bool Imager::iClean(const std::string& algorithm, const int niter, const double gain,
		      const Quantity& threshold,
		      const bool displayprogress,
		      const Vector<std::string>& model,
		      const Vector<bool>& keepfixed, const std::string& complist,
		      const Vector<std::string>& mask,
		      const Vector<std::string>& image,
		      const Vector<std::string>& residual,
		      const Vector<std::string>& psfnames,
		      const bool interactive, const int npercycle,
		      const std::string& masktemplate)
  {
    bool rstat(false);
      
    logSink_p.clearLocally();
    LogIO os(LogOrigin("imager", "iClean()"), logSink_p);

    if(ms_p != nullptr) {
      //try
       {
       
	Vector<std::string> amodel(model);
	Vector<bool>   fixed(keepfixed);
	Vector<std::string> amask(mask);
	Vector<std::string> aimage(image);
	Vector<std::string> aresidual(residual);
	Vector<std::string> apsf(psfnames);
	
	if(std::string(algorithm) != "msmfs") ntaylor_p=1; /* masks increment by ntaylor_p only for msmfs */

	if( (apsf.nelements()==1) && apsf[0]==std::string(""))
	  apsf.resize();
	if(!interactive){
	  rstat = clean(std::string(algorithm), niter, gain,
			threshold, displayprogress, 
			amodel, fixed, std::string(complist), amask,
			aimage, aresidual, apsf);
	}
	else{
	  if((amask.nelements()==0) || (amask[0]==std::string(""))){
	    amask.resize(amodel.nelements());
	    for (unsigned int k=0; k < amask.nelements(); ++k){
	      amask[k]=amodel[k]+std::string(".mask");
	    }
	  }
	  Vector<bool> nointerac(amodel.nelements());
	  nointerac.set(false);
	  if(fixed.nelements() != amodel.nelements()){
	    fixed.resize(amodel.nelements());
	    fixed.set(false);
	  }
	  bool forceReload=true;
	  int nloop=0;
	  if(npercycle != 0)
	    nloop=niter/npercycle;
	  int continter=0;
	  int elniter=npercycle;
	  ostringstream oos;
	  threshold.print(oos);
	  std::string thresh=oos.str();
	  if(std::string(masktemplate) != std::string("")){
	    continter=interactivemask(masktemplate, amask[0], 
						 elniter, nloop, thresh);
	  }
	  else {
	    // do a zero component clean to get started
	    clean(std::string(algorithm), 0, gain,
		  threshold, displayprogress,
		  amodel, fixed, std::string(complist), amask,
		  aimage, aresidual, Vector<std::string>(0), false);
	    for (unsigned int nIm=0; nIm < aresidual.nelements(); nIm+=ntaylor_p){
	      if(Table::isReadable(aimage[nIm]) && Table::isWritable(aresidual[nIm]) ){
		PagedImage<float> rest(aimage[nIm]);
		PagedImage<float> resi(aresidual[nIm]);
		copyMask(resi, rest, "mask0");
	      }
	      forceReload=forceReload || (aresidual.nelements() >1);
	      continter=interactivemask(aresidual[nIm], amask[nIm], 
						   elniter, nloop,thresh, forceReload);
	      forceReload=false;
	      if(continter>=1)
	        nointerac(nIm)=true;
	      if(continter==2)
	        fixed(nIm)=true;
	      
	    }
	    if(allEQ(nointerac, true)){
	      elniter=niter;
	      //make it do one more loop/clean but with all niter 
	      nloop=1;
	    }
	  }
	  for (int k=0; k < nloop; ++k){
	    
	    casacore::Quantity thrsh;
	    if(!casacore::Quantity::read(thrsh, thresh)){
	      os << LogIO::WARN << "Error interpreting threshold" 
		      << LogIO::POST;
	      thrsh=casacore::Quantity(0, "Jy");
	      thresh="0.0Jy";
	    }
	    Vector<std::string> elpsf(0);
	    //Need to save psfs in interactive only once and lets do it the 
	    //first time
	    if(k==0)
	      elpsf=apsf;
	    if(anyEQ(fixed, false)){
	      rstat = clean(std::string(algorithm), elniter, gain,
			    thrsh, 
			    displayprogress,
			    amodel, fixed, std::string(complist),
			    amask,  
			    aimage, aresidual, elpsf, k == 0);
	      //if clean converged... equivalent to stop
	      if(rstat){
		continter=2;
		fixed.set(true);
	      }
	      if(anyEQ(fixed, false) && anyEQ(nointerac,false)){
		int remainloop=nloop-k-1;
		for (unsigned int nIm=0; nIm < aresidual.nelements(); nIm+=ntaylor_p){
		  if(!nointerac(nIm)){
		    continter=interactivemask(aresidual[nIm], amask[nIm],
					      
					      elniter, remainloop, 
					      thresh, (aresidual.nelements() >1));
		    if(continter>=1)
		      nointerac(nIm)=true;
		    if(continter==2)
		      fixed(nIm)=true;
		  }
		}
		k=nloop-remainloop-1;
		if(allEQ(nointerac,true)){
		  elniter=niter-(k+1)*npercycle;
		  //make it do one more loop/clean but with remaining niter 
		  k=nloop-2;
		}
	      } 
	    }
	  }
	  //Unset the mask in the residual 
	  // Cause as requested in CAS-1768...
	  for (unsigned int nIm=0; nIm < aresidual.nelements(); ++nIm){
	    if(Table::isWritable(aresidual[nIm]) ){
	      PagedImage<float> resi(aresidual[nIm]);
	      if(resi.hasRegion("mask0", RegionHandler::Masks)){
		resi.setDefaultMask("");
	      }
	    }
	  }
	  ///guess we are done with the viewer
#ifndef CASA_STANDALONE
	  if((viewer_p !=0) && (clean_panel_p != 0)){
	    if(image_id_p !=0)
	      viewer_p->unload(image_id_p);
	    if(mask_id_p !=0)
	      viewer_p->unload(mask_id_p);
	    viewer_p->close(clean_panel_p);
	    clean_panel_p=0;
	    image_id_p=0;
	    mask_id_p=0;
	  }
#endif
	  
	}
       } //catch  (AipsError x) {
       //os << LogIO::SEVERE << "Exception Reported: " << x.getMesg() << LogIO::POST;
       //	RETHROW(x);
       //  }
    } else {
      os << LogIO::SEVERE << "No MeasurementSet has been assigned, please run open." << LogIO::POST;
    }
    return rstat;
  }

} //# NAMESPACE CASACORE - END

