//# SubMS.h: this defines SubMS which creates a subset of an MS with some
//# transformation
//# Copyright (C) 1997,1998,1999,2000,2001,2003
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
//#
//# $Id$
#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <string>
#include <casacore/ms/MeasurementSets/MSColumns.h>
#include <casacore/ms/MeasurementSets/MSMainEnums.h>
//#include <msvis/MSVis/VisIterator.h>
#include <casacore/casa/aips.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/Vector.h>
//#include <casacore/casa/Utilities/CountedPtr.h>
#include <map>
#include <vector>
#include <casacore/scimath/Mathematics/InterpolateArray1D.h>


#ifndef MSVIS_SUBMS_H
namespace casacore { //# NAMESPACE CASACORE - BEGIN

#define MSVIS_SUBMS_H

// <summary>
// SubMS provides functionalities to make a subset of an existing MS
// </summary>

// <visibility=export>

// <reviewed reviewer="" date="yyyy/mm/dd" tests="" demos="">
// </reviewed>

// <prerequisite>
//   <li> MeasurementSet
// </prerequisite>
//
// <etymology>
// SubMS ...from the SUBset of an MS
// </etymology>
//
// <synopsis>
// The order of operations (as in ms::split()) is:
//      ctor
//      setmsselect
//      selectTime
//      makeSubMS
// </synopsis>

// These forward declarations are so the corresponding .h files don't have to
// be included in this .h file, but it's only worth it if a lot of other files
// include this file.
class MSSelection; // #include <casacore/ms/MSSel/MSSelection.h>

  // These typedefs are necessary because a<b::c> doesn't work.
  typedef std::vector<unsigned int> uivector;
  struct uIntCmp 
  {
    bool operator()(const unsigned int i1, const unsigned int i2) const
    {
      return i1 < i2;
    }
  };
  typedef std::map<const unsigned int, uivector, uIntCmp> ui2vmap;

template<class T> class ArrayColumn;
  bool isAllColumns(const Vector<MS::PredefinedColumns>& colNames);

class SubMS
{

 public:

  enum RegriddingAlternatives {
    useFFTShift = -100,   // needs input and output grid to have the same number of channels and be equidistant in freq.
    useLinIntThenFFTShift // for the case the input grid is not equidistant in frequency but the output grid is
  };

  SubMS(std::string& theMS, Table::TableOption option = Table::Old);
  
  // construct from an MS
  SubMS(MeasurementSet& ms);

  

  virtual ~SubMS();
  
  // Change or Set the MS this MSSelector refers to.
  void setMS(MeasurementSet& ms);

  // Select spw and channels for each spw.
  // This is the version used by split.  It returns true on success and false
  // on failure.
  bool selectSpw(const std::string& spwstr, const Vector<int>& steps);

  // This older version is used by the older version of setmsselect().
  void selectSpw(Vector<int> spw, Vector<int> nchan, Vector<int> start,
                 Vector<int> step);
  
  // Setup polarization selection (for now, only from available correlations -
  // no Stokes transformations.)
  bool selectCorrelations(const std::string& corrstr);

  //select Time and time averaging or regridding
  //void selectTime();

  //select stuff using msselection syntax ...time is left out
  // call it separately with timebin
  // This version returns a success value, and does not need nchan, start, and
  // step.  It is used by split.
  bool setmsselect(const std::string& spw="", const std::string& field="",
		   const std::string& baseline="", const std::string& scan="",
                   const std::string& uvrange="", const std::string& taql="",
		   const Vector<int>& step=Vector<int> (1,1),
		   const std::string& subarray="", const std::string& correlation="");

  // This older version does not return a success value, and does need nchan,
  // start, and step.  It is used elsewhere (i.e. ImagerMultiMS).
  void setmsselect(const std::string& spw,        const std::string& field,
                   const std::string& baseline,   const std::string& scan,
                   const std::string& uvrange,    const std::string& taql,
                   const Vector<int>& nchan, const Vector<int>& start,
                   const Vector<int>& step,  const std::string& subarray);

  // Select source or field
  bool selectSource(const Vector<int>& fieldid);
  
  // Select Antennas to split out  
  void selectAntenna(Vector<int>& antennaids, Vector<std::string>& antennaSel);

  // Select array IDs to use.
  void selectArray(const std::string& subarray);

  //select time parameters
  void selectTime(double timeBin=-1.0, std::string timerng="");

  //void selectSource(Vector<String> sourceid);

  //Method to set if a phase Center rotation is needed
  //void setPhaseCenter(Int fieldid, MDirection& newPhaseCenter);


  //Method to make the subMS
  //
  //TileShape of size 1 can have 2 values [0], and [1] ...these are used in to
  //determine the tileshape by using MSTileLayout. Otherwise it has to be a
  //vector size 3 e.g [4, 15, 351] => a tile shape of 4 stokes, 15 channels 351
  //rows.
  //
  // combine sets combine_p.  (Columns to ignore while time averaging.)
  //
  bool makeSubMS(std::string& submsname, std::string& whichDataCol,
                 const Vector<int>& tileShape=Vector<int>(1, 0),
                 const std::string& combine="");

  //Method to make a scratch subMS and even in memory if posssible
  //Useful if temporary subselection/averaging is necessary
  // It'll be in memory if the basic output ms is less than half of 
  // memory reported by HostInfo unless forced to by user...
  virtual MeasurementSet* makeScratchSubMS(const Vector<MS::PredefinedColumns>& whichDataCols, 
				   const bool forceInMemory=false);
  // In this form whichDataCol gets passed to parseColumnNames().
  virtual MeasurementSet* makeScratchSubMS(const std::string& whichDataCol,
				   const bool forceInMemory=false);

  // This sets up a default new ms
  // Declared static as it can be (and is) called directly outside of SubMS.
  // Therefore it is not dependent on any member variable.
  static MeasurementSet* setupMS(const std::string& msname, const int nchan,
                                 const int npol, const std::string& telescop,
                                 const Vector<MS::PredefinedColumns>& colNamesTok,
				 const int obstype=0);

  // Same as above except allowing manual tileshapes
  static MeasurementSet* setupMS(const std::string& msname, const int nchan,
                                 const int npol,
                                 const Vector<MS::PredefinedColumns>& colNamesTok,
				 const Vector<int>& tileShape=Vector<int>(1,0));

  
  // Add optional columns to outTab if present in inTab and possColNames.
  // M must be derived from a Table.
  // beLazy should only be true if outTab is in its default state.
  // Returns the number of added columns.
  template<class M>
  static unsigned int addOptionalColumns(const M& inTab, M& outTab,
                                 const bool beLazy=false);

  // Declared static because it's used in setupMS().  Therefore it can't use
  // any member variables.  It is also used in MSFixvis.cc.
  // colNameList is internally upcased, so it is not const or passed by reference.
  static const Vector<MS::PredefinedColumns>& parseColumnNames(std::string colNameList);
  // This version uses the MeasurementSet to check what columns are present,
  // i.e. it makes col=="all" smarter, and it is not necessary to call
  // verifyColumns() after calling this.  Unlike the other version, it knows
  // about FLOAT_DATA and LAG_DATA.  It throws an exception if a
  // _specifically_ requested column is absent.
  static const Vector<MS::PredefinedColumns>& parseColumnNames(std::string colNameList,
                                                    const MeasurementSet& ms);

  void verifyColumns(const MeasurementSet& ms, const Vector<MS::PredefinedColumns>& colNames);

  // The output MS must have (at least?) 1 of DATA, FLOAT_DATA, or LAG_DATA.
  // MODEL_DATA or CORRECTED_DATA will be converted to DATA if necessary.
  static bool mustConvertToData(const unsigned int nTok,
                                const Vector<MS::PredefinedColumns>& datacols)
  {
    return (nTok == 1) && (datacols[0] != MS::FLOAT_DATA) &&
      (datacols[0] != MS::LAG_DATA);
  }

  static bool sepFloat(const Vector<MS::PredefinedColumns>& anyDataCols,
                       Vector<MS::PredefinedColumns>& complexDataCols);

  // Fills outToIn[pol] with a map from output correlation index to input
  // correlation index, for each input polID pol.
  // It does not yet check the appropriateness of the correlation selection
  // string, so ignore the return value for now.  outToIn[pol] defaults to
  // an empty Vector if no correlations are selected for pol.
  // That is not the same as the default "select everything in ms".
  static bool getCorrMaps(MSSelection& mssel, const MeasurementSet& ms,
			  Vector<Vector<int> >& outToIn,
			  const bool areSelecting=false);
  
  // Replaces col[i] with mapper[col[i]] for each element of col.
  // Does NOT check whether mapper[col[i]] is defined.
  static void remap(Vector<int>& col, const Vector<int>& mapper);
  static void remap(Vector<int>& col, const std::map<int, int>& mapper);

  // Transform spectral data to different reference frame,
  // optionally regrid the frequency channels 
  // return values: -1 = MS not modified, 1 = MS modified and OK, 
  // 0 = MS modified but not OK (i.e. MS is probably damaged) 
  int regridSpw(std::string& message, // returns the MS history entry
		const std::string& outframe="", // default = "keep the same"
		const std::string& regridQuant="chan",
		const double regridVeloRestfrq=-3E30, // default = "not set"
		const std::string& regridInterpMeth="LINEAR",
		const double regridCenter=-3E30, // default = "not set"
		const double regridBandwidth=-1., // default = "not set"
		const double regridChanWidth=-1., // default = "not set"
		const bool doHanningSmooth=false,
		const int phaseCenterFieldId=-2, // -2 = use pahse center from field table
		MDirection phaseCenter=MDirection(), // this direction is used if phaseCenterFieldId==-1
		const bool centerIsStart=false, // if true, the parameter regridCenter specifies the start
		const bool startIsEnd=false, // if true, and centerIsStart is true, regridCenter specifies the upper end in frequency
		const int nchan=0, // if >0: used instead of regridBandwidth, ==
		const int width=0, // if >0 and regridQuant=="freq": used instead of regridChanWidth
		const int start=-1 // if >=0 and regridQuant=="freq": used instead of regridCenter
		);

  // the following inline convenience methods for regridSpw bypass the whole CASA measure system
  // because when they are used, they can assume that the frame stays the same and the units are OK
  static long double vrad(const long double freq, const long double rest){ return (C::c * (1. - freq/rest)); };
  static long double vopt(const long double freq, const long double rest){ return (C::c *(rest/freq - 1.)); };
  static long double lambda(const long double freq){ return (C::c/freq); };
  static long double freq_from_vrad(const long double vrad, const long double rest){ return (rest * (1. - vrad/C::c)); };
  static long double freq_from_vopt(const long double vopt, const long double rest){ return (rest / (1. + vopt/C::c)); };
  static long double freq_from_lambda(const long double lambda){ return (C::c/lambda); };
  
  // Support method for regridSpw():
  // results in the column oldName being renamed to newName, and a new column
  // which is an empty copy of oldName being created together with a
  // TileShapeStMan data manager and hypercolumn (name copied from the old
  // hypercolumn) with given dimension, the old hypercolumn of name
  // hypercolumnName is renamed to name+"B"
  bool createPartnerColumn(TableDesc& modMSTD, const std::string& oldName,
                           const std::string& newName, const int& hypercolumnDim,
                           const IPosition& tileShape);

  // Support method for regridSpw():
  // calculate the final new channel boundaries from the regridding parameters
  // and the old channel boundaries (already transformed to the desired
  // reference frame); returns False if input paramters were invalid and no
  // useful boundaries could be created
  static bool regridChanBounds(Vector<double>& newChanLoBound,
			       Vector<double>& newChanHiBound,
			       const double regridCenter,
			       const double regridBandwidth,
			       const double regridChanWidth,
			       const double regridVeloRestfrq,
			       const std::string regridQuant,
			       const Vector<double>& transNewXin,
			       const Vector<double>& transCHAN_WIDTH,
			       std::string& message, // message to the user, epsecially in case of error
			       const bool centerIsStart=false, // if true, the parameter regridCenter specifies the start
			       const bool startIsEnd=false, // if true, and centerIsStart is true, regridCenter specifies the upper end in frequency
			       const int nchan=0, // if != 0 : used instead of regridBandwidth, -1 means use all channels
			       const int width=0, // if >0 and regridQuant=="freq": used instead of regridChanWidth
			       const int start=-1 // if >=0 and regridQuant=="freq": used instead of regridCenter
			       );

  // a helper function for handling the gridding parameter user input
  static bool convertGridPars(LogIO& os,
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
			      int& t_start);

  // A wrapper for SubMS::regridChanBounds() which takes the user interface type gridding parameters
  // The ready-made grid is returned in newCHAN_FREQ and newCHAN_WIDTH
  static bool calcChanFreqs(LogIO& os,
			    // output
			    Vector<double>& newCHAN_FREQ,
			    Vector<double>& newCHAN_WIDTH,
			    // input
			    const Vector<double>& oldCHAN_FREQ, // the original grid
			    const Vector<double>& oldCHAN_WIDTH,
			    // the gridding parameters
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
			    bool verbose=false);

  // Support method for regridSpw():
  // if writeTables is False, the (const) input parameters are only verified, nothing is written;
  // return value is True if the parameters are OK.
  // if writeTables is True, the vectors are filled and the SPW, DD, and SOURCE tables are modified;
  // the return value in this case is True only if a successful modification (or none) took place
  bool setRegridParameters(vector<int>& oldSpwId,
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
			   vector< int >& method, // interpolation method cast to Int
			   bool& msMod,
			   const std::string& outframe,
			   const std::string& regridQuant,
			   const double regridVeloRestfrq,
			   const std::string& regridInterpMeth,
			   const double regridCenter,
			   const double regridBandwidth,
			   const double regridChanWidth,
			   const int regridPhaseCenterFieldId, // -2 = take from field table, -1 = use
			   const MDirection regridPhaseCenter, //    <- this value, >-1 = take from this field
			   const bool writeTables,
			   LogIO& os,
			   std::string& regridMessage,
			   const bool centerIsStart=false, // if true, the parameter regridCenter specifies the start
			   const bool startIsEnd=false, // if true, and centerIsStart is true, regridCenter specifies the upper end in frequency
			   const int nchan=0, // if >0: used instead of regridBandwidth
			   const int width=0, // if >0 and regridQuant=="freq": used instead of regridChanWidth
			   const int start=-1 // if >=0 and regridQuant=="freq": used instead of regridCenter
			   );

  // combineSpws():
  // make one spectral window from all spws given by the spwids vector
  bool combineSpws(const Vector<int>& spwids,  // Vector<Int>(1,-1) means: use all SPWs
		   const bool noModify,   // if True, the MS will not be modified
		   Vector<double>& newCHAN_FREQ, // will return the grid of the resulting SPW
		   Vector<double>& newCHAN_WIDTH,
		   bool verbose=false
		   );

  bool combineSpws(const Vector<int>& spwids = Vector<int>(1,-1)){  // Vector<Int>(1,-1) means: use all SPWs
    Vector<double> temp1;
    Vector<double> temp2;
    return combineSpws(spwids, false, temp1, temp2, true);
  }

 protected:

  //method that returns the selected ms (?! - but it's Boolean - RR)
  bool makeSelection();

  // (Sub)table fillers.
  bool fillAllTables(const Vector<MS::PredefinedColumns>& colNames);
  bool fillDDTables();		// Includes spw and pol.
  bool fillFieldTable();
  bool fillMainTable(const Vector<MS::PredefinedColumns>& colNames);
  bool fillAverMainTable(const Vector<MS::PredefinedColumns>& colNames);
  bool copyAntenna();
  bool copyFeed();
  bool copyFlag_Cmd();
  bool copyHistory();
  bool copyObservation();
  bool copyPointing();
  bool copyProcessor();
  bool copySource();
  bool copyState();
  bool copySyscal();
  bool copyWeather();
  bool copyGenericSubtables();

  //  Bool writeDiffSpwShape(const Vector<MS::PredefinedColumns>& colNames);
  bool fillAccessoryMainCols();

  // *** Private member functions ***
  bool getDataColumn(ArrayColumn<Complex>& data,
                     const MS::PredefinedColumns colName);
  bool getDataColumn(ArrayColumn<float>& data,
                     const MS::PredefinedColumns colName);
  bool putDataColumn(MSColumns& msc, ArrayColumn<Complex>& data,
                     const MS::PredefinedColumns datacol,
                     const bool writeToDataCol=false);
  bool putDataColumn(MSColumns& msc, ArrayColumn<float>& data,
                     const MS::PredefinedColumns datacol,
                     const bool writeToDataCol=false);

  // This method uses VisIter for efficient copy mode data transfer
  bool copyDataFlagsWtSp(const Vector<MS::PredefinedColumns>& colNames,
                         const bool writeToDataCol);

  // Helper function for parseColumnNames().  Converts col to a list of
  // MS::PredefinedColumnss, and returns the # of recognized data columns.
  // static because parseColumnNames() is static.
  static unsigned int dataColStrToEnums(const std::string& col,
                                Vector<MS::PredefinedColumns>& colvec);
    
  bool doChannelMods(const Vector<MS::PredefinedColumns>& colNames);

  // return the number of unique antennas selected
  //Int numOfBaselines(Vector<Int>& ant1, Vector<Int>& ant2,
  //                   Bool includeAutoCorr=False);

  // Used in a couple of places to estimate how much memory to grab.
  double n_bytes() {return mssel_p.nrow() * nchan_p[0] * ncorr_p[0] *
                           sizeof(Complex);}

  // Picks a reference to DATA, MODEL_DATA, CORRECTED_DATA, or LAG_DATA out
  // of ms_p.  FLOAT_DATA is not included because it is not natively complex. 
  const ArrayColumn<Complex>& right_column(const ROMSColumns *ms_p,
                                             const MS::PredefinedColumns datacol);

  // The writable version of the above.
  ArrayColumn<Complex>& right_column(MSColumns *msclala,
				     const MS::PredefinedColumns col,
				     const bool writeToDataCol);

  // Figures out the number, maximum, and index of the selected antennas.
  unsigned int fillAntIndexer(const ROMSColumns *msc, Vector<int>& antIndexer);

  // Read the input, time average it to timeBin_p, and write the output.
  // The first version uses VisibilityIterator (much faster), but the second
  // supports correlation selection using VisIterator.  VisIterator should be
  // sped up soon!
  bool doTimeAver(const Vector<MS::PredefinedColumns>& dataColNames);
  bool doTimeAverVisIterator(const Vector<MS::PredefinedColumns>& dataColNames);

  // Fills mapper[ntok] with a map from dataColumn indices to ArrayColumns in
  // the output.  mapper must have ntok slots!
  void getDataColMap(ArrayColumn<Complex>* mapper, unsigned int ntok,
                     const Vector<MS::PredefinedColumns>& colEnums); 

  // Returns whether or not the numbers of correlations and channels
  // are independent of DATA_DESCRIPTION_ID, for both the input and output
  // MSes.
  bool areDataShapesConstant();

  // Sets up sourceRelabel_p for mapping input SourceIDs (if any) to output
  // ones.  Must be called after fieldid_p is set and before calling
  // fillFieldTable() or copySource().
  void relabelSources();

  void relabelIDs();
  void remapColumn(const ScalarColumn<int>& incol, ScalarColumn<int>& outcol);
  static void make_map(const Vector<int>& mscol, Vector<int>& mapper);
  static void make_map(const ScalarColumn<int>& mscol,
		       std::map<int, int>& mapper);
  unsigned int remapped(const int ov, const Vector<int>& mapper, unsigned int i);

  // *** Member variables ***

  // Initialized* by ctors.  (Maintain order both here and in ctors.)
  //  * not necessarily to anything useful.
  MeasurementSet ms_p, mssel_p;
  MSColumns * msc_p;		// columns of msOut_p
  ROMSColumns * mscIn_p;
  bool keepShape_p,      	// Iff true, each output array has the
				// same shape as the corresponding input one.
       // sameShape_p,             // Iff true, the shapes of the arrays do not
       //  			// vary with row number.
       antennaSel_p;		// Selecting by antenna?
  double timeBin_p;
  std::string scanString_p, uvrangeString_p, taqlString_p;
  std::string timeRange_p, arrayExpr_p, corrString_p;
  std::string combine_p;          // Should time averaging not split bins by
                             // scan #, observation, and/or state ID?
                             // Must be lowercase at all times.

  // Uninitialized by ctors.
  MeasurementSet msOut_p;
  Vector<int> spw_p,      // The input spw corresponding to each output spw.
              spw_uniq_p, // Uniquified version of spw_p.
              spwind_to_min_spwind_p,
              nchan_p,    // The # of output channels for each range.
              totnchan_p, // The # of output channels for each output spw.
              chanStart_p,
              chanStep_p, // Increment between input chans, i.e. if 3, only every third
                          // input channel will be used. 
              widths_p,   // # of input chans per output chan for each range.
              ncorr_p,    // The # of output correlations for each DDID.
              inNumChan_p,    // The # of input channels for each spw.
              inNumCorr_p;    // The # of input correlations for each DDID.
  Vector<int> fieldid_p;
  Vector<int> spwRelabel_p, fieldRelabel_p, sourceRelabel_p;
  Vector<int> oldDDSpwMatch_p;
  Vector<std::string> antennaSelStr_p;
  Vector<int> antennaId_p;
  Vector<int> antIndexer_p;
  Vector<int> antNewIndex_p;

  Vector<int> arrayId_p;
  Vector<int> polID_p;	       // Map from input DDID to input polID, filled in fillDDTables().
  Vector<unsigned int> spw2ddid_p;

  // inCorrInd = outPolCorrToInCorrMap_p[polID_p[ddID]][outCorrInd]
  Vector<Vector<int> > inPolOutCorrToInCorrMap_p;

  std::map<int, int> arrayRemapper_p, stateRemapper_p;

  Vector<Vector<Slice> > chanSlices_p;  // Used by VisIterator::selectChannel()
  Vector<Slice> corrSlice_p;
  Vector<Vector<Slice> > corrSlices_p;  // Used by VisIterator::selectCorrelation()
  Matrix<double> selTimeRanges_p;
};

} //# NAMESPACE CASACORE - END

#ifndef AIPS_NO_TEMPLATE_SRC
#include <msvis/MSVis/SubMS.tcc>
#endif //# AIPS_NO_TEMPLATE_SRC

#endif

