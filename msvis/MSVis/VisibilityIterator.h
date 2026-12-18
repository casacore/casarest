//# VisibilityIterator.h: Step through the MeasurementEquation by visibility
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
//# $Id$

#ifndef MSVIS_VISIBILITYITERATOR_H
#define MSVIS_VISIBILITYITERATOR_H

#include <casacore/casa/aips.h>
#include <string>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Cube.h>
#include <casacore/casa/Arrays/Slicer.h>
#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/measures/Measures/Stokes.h>
#include <casacore/measures/Measures/MeasConvert.h>
#include <casacore/casa/Quanta/MVDoppler.h>
#include <casacore/measures/Measures/MCDoppler.h>
#include <casacore/measures/Measures/MDoppler.h>
#include <casacore/tables/Tables/ArrayColumn.h>
#include <casacore/tables/Tables/ScalarColumn.h>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/scimath/Mathematics/SquareMatrix.h>
#include <casacore/scimath/Mathematics/RigidVector.h>
#include <stack>

#if defined(casacore)
#include <casacore/ms/MSOper/MSDerivedValues.h>
#else
#include <casacore/ms/MSOper/MSDerivedValues.h>
#endif
#include <msvis/MSVis/RowNr.h>
#include <msvis/MSVis/StokesVector.h>
#include <msvis/MSVis/VisImagingWeight.h>
#include <casacore/ms/MeasurementSets/MSIter.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

//# forward decl
class VisBuffer;

// <summary>
// ROVisibilityIterator iterates through one or more readonly MeasurementSets
// </summary>

// <use visibility=export>

// <reviewed reviewer="" date="yyyy/mm/dd" tests="" demos="">
// </reviewed>

// <prerequisite>
//   <li> <linkto class="MSIter">MSIter</linkto>
//   <li> <linkto class="MeasurementSet">MeasurementSet</linkto>
//   <li> <linkto class="VisSet">VisSet</linkto>
// </prerequisite>
//
// <etymology>
// The ROVisibilityIterator is a readonly iterator returning visibilities
// </etymology>
//
// <synopsis>
// ROVisibilityIterator provides iteration with various sort orders
// for one or more MSs. It has member functions to retrieve the fields
// commonly needed in synthesis calibration and imaging.
//
// One should use <linkto class="VisBuffer">VisBuffer</linkto>
// to access chunks of data.
// </synopsis>
//
// <example>
// <code>
// //
// </code>
// </example>
//
// <motivation>
// For imaging and calibration you need to access an MS in some consistent
// order (by field, spectralwindow, time interval etc.). This class provides
// that access.
// </motivation>
//
// <thrown>
//    <li>
//    <li>
// </thrown>
//
// <todo asof="1997/05/30">
//   <li> cleanup the currently dual interface for visibilities and flags
//   <li> sort out what to do with weights when interpolating
// </todo>

class ROVisibilityIterator
{

    friend class AsyncEnabler;
    friend class ROVisibilityIteratorAsync;
    friend class VLAT; // allow VI lookahead thread class to access protected functions
                       // VLAT should not access private parts, especially variables

public:

  //# the following is a copy of the enum in MSIter
  //# can't think of a way to get one that known to the outside world from here
  enum PolFrame {
    // Circular polarization
    Circular=0,
    // Linear polarization
    Linear=1
  };

  enum DataColumn {
    // Observed data
    Observed=0,
    // Model data
    Model,
    // Corrected data
    Corrected
  };

  class AsyncEnabler {
  public:
      AsyncEnabler (ROVisibilityIterator &);
      AsyncEnabler (ROVisibilityIterator *);
      ~AsyncEnabler ();

      void release ();

  private:

      bool oldEnabledState_p;
      ROVisibilityIterator * roVisibilityIterator_p;
  };

  // Default constructor - useful only to assign another iterator later
  ROVisibilityIterator();

  // Construct from an MS and a Block of MS column enums specifying the 
  // iteration order.  If no order is specified, it uses the default sort
  // order of MSIter, which is not necessarily the raw order of ms!
  // The default ordering is ARRAY_ID, FIELD_ID, DATA_DESC_ID,
  // and TIME, but check MSIter.h to be sure.
  // These columns will be added first if they are not specified.
  //
  // An optional timeInterval (in seconds) can be given to iterate through
  // chunks of time.  The default interval of 0 groups all times together.
  // Every 'chunk' of data contains all data within a certain time interval and
  // with identical values of the other iteration columns (e.g.  DATA_DESC_ID
  // and FIELD_ID).  Using selectChannel(), a number of groups of channels can
  // be requested.  At present the channel group iteration will always occur
  // before the interval iteration.
  ROVisibilityIterator(const MeasurementSet& ms, 
		       const Block<int>& sortColumns,
		       double timeInterval=0);

  // Same as above, but with the option of using the raw order of ms
  // (addDefaultSortCols=false).
  ROVisibilityIterator(const MeasurementSet& ms, 
		       const Block<int>& sortColumns, const bool addDefaultSortCols,
		       double timeInterval=0);
 
  // Same as previous constructors, but with multiple MSs to iterate over.
  ROVisibilityIterator(const Block<MeasurementSet>& mss,
		       const Block<int>& sortColumns,
		       double timeInterval=0);
  ROVisibilityIterator(const Block<MeasurementSet>& mss,
                       const Block<int>& sortColumns, const bool addDefaultSortCols,
                       double timeInterval=0);


  // Copy construct. This calls the assigment operator.
  ROVisibilityIterator(const ROVisibilityIterator & other);

  // Assigment. Any attached VisBuffers are lost in the assign.
  ROVisibilityIterator & operator=(const ROVisibilityIterator &other);

  // Destructor
  virtual ~ROVisibilityIterator();
  
  // Members
  
  bool isAsyncEnabled () const;

  virtual bool isWritable () const { return false;}

  // Reset iterator to origin/start of data (of current chunk)
  virtual void origin();
  // Reset iterator to true start of data (first chunk)
  virtual void originChunks();
 
  // Set or reset the time interval (in seconds) to use for iteration.
  // You should call originChunks() to reset the iteration after 
  // calling this.
  virtual void setInterval(double timeInterval)
  { msIter_p.setInterval(timeInterval);}

  // Set the 'blocking' size for returning data.
  // With the default (0) only a single integration is returned at a time, this
  // is what is currently required for the calibration software. With blocking
  // set, up to nRows can be returned in one go. The chunk 
  // size determines the actual maximum.
  virtual void setRowBlocking(int nRows=0);

  // Return False if no more data (in current chunk)
  virtual bool more() const;

  // Advance iterator through data
  virtual ROVisibilityIterator & operator++(int);
  virtual ROVisibilityIterator & operator++();

  // Return False if no more 'Chunks' of data left
  virtual bool moreChunks() const
  { return msIter_p.more();}

  // Check if ms has change since last iteration
  virtual bool newMS() const
    { return msIter_p.newMS();}

  virtual int msId() const
    { return msIter_p.msId();}

  virtual VisBuffer * getVisBuffer ();

  //reference to actual ms in interator 
  virtual const MeasurementSet& ms() const {
    return msIter_p.ms();
  }
 // Advance to the next Chunk of data
  virtual ROVisibilityIterator& nextChunk();

  // Return antenna1
  virtual Vector<int>& antenna1(Vector<int>& ant1) const;

  // Return antenna2
  virtual Vector<int>& antenna2(Vector<int>& ant2) const;

  // Return feed1
  virtual Vector<int>& feed1(Vector<int>& fd1) const;

  // Return feed2
  virtual Vector<int>& feed2(Vector<int>& fd2) const;

  // Return channel numbers in selected VisSet spectrum
  // (i.e. disregarding possible selection on the iterator, but
  //  including the selection set when creating the VisSet)
  virtual Vector<int>& channel(Vector<int>& chan) const;

  // Return feed configuration matrix for specified antenna
  virtual Vector<SquareMatrix<Complex,2> >& 
  CJones(Vector<SquareMatrix<Complex,2> >& cjones) const;

  // Return receptor angles for all antennae and feeds
  // First axis of the cube is a receptor number,
  // 2nd is antennaId, 3rd is feedId
  // Note: the method is intended to provide an access to MSIter::receptorAngles
  // for VisBuffer in the multi-feed case. It may be worth to change the
  // interface of feed_pa to return the information for all feeds.
  virtual const Cube<double>& receptorAngles() const;

  // return a string mount identifier for each antenna
  virtual const Vector<std::string>& antennaMounts() const;

  // Return a cube containing pairs of coordinate offsets for each
  // receptor of each feed (values are in radians, coordinate system is fixed
  // with antenna and is the same one as used to define the BEAM_OFFSET 
  // parameter in the feed table). The cube axes are receptor, antenna, feed.
  virtual const Cube<RigidVector<double, 2> >& getBeamOffsets() const;

  // True if all elements of the cube returned by getBeamOffsets are zero
  virtual bool allBeamOffsetsZero() const;

  // Return feed parallactic angles Vector(nant) (1 feed/ant)
  virtual Vector<float> feed_pa(double time) const;
  static Vector<float> feed_paCalculate(double time, MSDerivedValues & msd,
                                                                            int nAntennas, const MEpoch & mEpoch0,
									    const Vector<float> & receptor0Angle);

  // Return nominal parallactic angle at specified time
  // (does not include feed position angle offset--see feed_pa)
  // A global value for all antennas (e.g., small array)
  virtual const float& parang0(double time) const;
  static float parang0Calculate (double time, MSDerivedValues & msd, const MEpoch & epoch0);

  // Per antenna:
  virtual Vector<float> parang(double time) const;
  static Vector<float> parangCalculate (double time, MSDerivedValues & msd,
		                                int nAntennas, const MEpoch mEpoch0);

  // Return the antenna AZ/EL Vector(nant) 
  virtual MDirection azel0(double time) const;
  static void azel0Calculate (double time, MSDerivedValues & msd,
		                      MDirection & azel0, const MEpoch & mEpoch0);

  virtual Vector<MDirection> azel(double time) const;
  static void azelCalculate (double time, MSDerivedValues & msd, Vector<MDirection> & azel,
		                     int nAnt, const MEpoch & mEpoch0);


  // Return the hour angle for the specified time
  virtual double hourang(double time) const;
  static double hourangCalculate (double time, MSDerivedValues & msd, const MEpoch & mEpoch0);

  // Return the current FieldId
  virtual int fieldId() const
    { return msIter_p.fieldId(); }

  // Return the current ArrayId
  virtual int arrayId() const
    { return msIter_p.arrayId(); }

  // Return the current Field Name
  virtual std::string fieldName() const
    { return msIter_p.fieldName(); }

  // Return the current Source Name
  virtual std::string sourceName() const
    { return msIter_p.sourceName(); }

  // Return flag for each polarization, channel and row
  virtual Cube<bool>& flag(Cube<bool>& flags) const;

  // Return flag for each channel & row
  virtual Matrix<bool>& flag(Matrix<bool>& flags) const;

  // Return flags for each polarization, channel, category, and row.
  Array<bool>& flagCategory(Array<bool>& flagCategories) const;

  // Return row flag
  virtual Vector<bool>& flagRow(Vector<bool>& rowflags) const;

  // Return scan number
  virtual Vector<int>& scan(Vector<int>& scans) const;

  // Return the OBSERVATION_IDs
  Vector<int>& observationId(Vector<int>& obsids) const;

  // Return the PROCESSOR_IDs
  Vector<int>& processorId(Vector<int>& procids) const;

  // Return the STATE_IDs
  Vector<int>& stateId(Vector<int>& stateids) const;

  // Return current frequencies (in Hz, acc. to the MS def'n v.2)
  virtual Vector<double>& frequency(Vector<double>& freq) const;

  // Return frequencies  (in Hz, acc. to the MS def'n v.2) in selected velocity frame,
  // returns the same as frequency() if there is no vel selection active.
  virtual Vector<double>& lsrFrequency(Vector<double>& freq) const;

  // Return the current phase center as an MDirection
  virtual const MDirection& phaseCenter() const
  {return msIter_p.phaseCenter(); }

  // Return frame for polarization (returns PolFrame enum)
  virtual int polFrame() const
  { return msIter_p.polFrame(); }

  // Return the correlation type (returns Stokes enums)
  virtual Vector<int>& corrType(Vector<int>& corrTypes) const;

  // Return sigma
  virtual Vector<float>& sigma(Vector<float>& sig) const;

  // Return sigma matrix (pol-dep)
  virtual Matrix<float>& sigmaMat(Matrix<float>& sigmat) const;

  // Return current SpectralWindow
  virtual int spectralWindow() const
  { return msIter_p.spectralWindowId(); }

  // Return current Polarization Id
  virtual int polarizationId() const
  { return msIter_p.polarizationId(); }

  // Return current DataDescription Id
  virtual int dataDescriptionId() const
  { return msIter_p.dataDescriptionId(); }

  // Return MJD midpoint of interval.
  virtual Vector<double>& time(Vector<double>& t) const;

  // Return MJD centroid of interval.
  Vector<double>& timeCentroid(Vector<double>& t) const;

  // Return nominal time interval
  virtual Vector<double>& timeInterval(Vector<double>& ti) const;

  // Return actual time interval
  virtual Vector<double>& exposure(Vector<double>& expo) const;

  // Return the visibilities as found in the MS, Cube(npol,nchan,nrow).
  virtual Cube<Complex>& visibility(Cube<Complex>& vis,
				    DataColumn whichOne) const;

  // Return FLOAT_DATA as a Cube(npol, nchan, nrow) if found in the MS.
  virtual Cube<float>& floatData(Cube<float>& fcube) const;

  // Return the visibility 4-vector of polarizations for each channel.
  // If the MS doesn't contain all polarizations, it is assumed it
  // contains one or two parallel hand polarizations.
  virtual Matrix<CStokesVector>& visibility(Matrix<CStokesVector>& vis, 
				    DataColumn whichOne) const;

  // Return the shape of the visibility Cube
  virtual IPosition visibilityShape() const;

  // Return u,v and w (in meters)
  virtual Vector<RigidVector<double,3> >& uvw(Vector<RigidVector<double,3> >& uvwvec) const;
  virtual Matrix<double>& uvwMat(Matrix<double>& uvwmat) const;

  // Return weight
  virtual Vector<float>& weight(Vector<float>& wt) const;

  // Returns the nPol_p x curNumRow_p weight matrix
  virtual Matrix<float>& weightMat(Matrix<float>& wtmat) const;

  // Determine whether WEIGHT_SPECTRUM exists.
  bool existsWeightSpectrum();

  // Return weightspectrum (a weight for each channel)
  virtual Cube<float>& weightSpectrum(Cube<float>& wtsp) const;

  // Return imaging weight (a weight for each channel)
  virtual Matrix<float>& imagingWeight(Matrix<float>& wt) const;

  // Return True if FieldId/Source has changed since last iteration
  virtual bool newFieldId() const
  { return (curStartRow_p==0 && msIter_p.newField()); }

  // Return True if arrayID has changed since last iteration
  virtual bool newArrayId() const
  { return (curStartRow_p==0 && msIter_p.newArray()); }

  // Return True if SpectralWindow has changed since last iteration
  virtual bool newSpectralWindow() const
  { return (curStartRow_p==0 && msIter_p.newSpectralWindow()); }

  // Return the index of the first channel of the current channel group 
  // in the total (selected) spectrum.
  virtual int channelIndex() const;

  // Return the width of the current group of channels, i.e.,
  // the number of channels returned by visibility() and frequency().
  virtual int channelGroupSize() const;
  
  // Return the number of correlations in the current iteration
  virtual int nCorr() const {return nPol_p; };

  // Return the number of rows in the current iteration
  virtual int nRow() const;

  // Return the row ids as from the original root table. This is useful 
  // to find correspondance between a given row in this iteration to the 
  // original ms row
  virtual Vector<rownr_t>& rowIds(Vector<rownr_t>& rowids) const; 

  // Return the numbers of rows in the current chunk
  virtual int nRowChunk() const;

  // Return the number of sub-intervals in the current chunk
  virtual int nSubInterval() const;

  // Call to use the slurp i/o method for all scalar columns. This
  // will set the BucketCache cache size to the full column length
  // and cause the full column to be cached in memory, if
  // any value of the column is used. In case of out-of-memory,
  // it will automatically fall-back on the smaller cache size.
  // Slurping the column is to be considered as a work-around for the
  // Table i/o code, which uses BucketCache and performs extremely bad
  // for random access. Slurping is useful when iterating non-sequentially
  // an MS or parts of an MS, it is not tested with multiple MSs.
  virtual void slurp() const;

  // Velocity selection - specify the output channels in velocity:
  // nChan - number of output channels, vStart - start velocity,
  // vInc - velocity increment. So channel i will have velocity 
  // vStart + i*vInc (i=0,nChan-1).
  // Specify velocities as in e.g., MVRadialVelocity(Quantity(2001.,"km/s")).
  // The reference type and velocity definition are specified separately.
  // Note that no averaging is performed, the visibilities will be interpolated
  // and sampled at the specified velocities, it's up to you to choose a vInc
  // appropriate to the channel width.
  // The REST_FREQUENCY column in the SPECTRAL_WINDOW subtable is used to
  // determine the velocity-frequency conversion.
  // By default calculations are done for a single velocity with offsets 
  // applied for the others (ok for non-rel velocities with RADIO defn), 
  // set precise to True to do a full conversion for each output channel.(NYI)
  virtual ROVisibilityIterator& 
  selectVelocity(int nChan,
		 const MVRadialVelocity& vStart, const MVRadialVelocity& vInc,
		 MRadialVelocity::Types rvType = MRadialVelocity::LSR,
		 MDoppler::Types dType = MDoppler::RADIO, bool precise=false);

  // Select the velocity interpolation scheme.
  // At present the choice is limited to : nearest and linear, linear
  // is the default. 
  // TODO: add cubic, spline and possibly FFT
  virtual ROVisibilityIterator& velInterpolation(const std::string& type);

  // Channel selection - only the selected channels will be returned by the
  // access functions. The default spectralWindow is the current one (or 0)
  // This allows selection of the input channels, producing
  // nGroup groups of width output channels. Default is to return all channels
  // in a single group.
  virtual ROVisibilityIterator& selectChannel(int nGroup=1, int start=0, int width=0,
				      int increment=1, int spectralWindow=-1);

  //Same as above except when multiple ms's are to be accessed

  virtual ROVisibilityIterator& selectChannel(Block< Vector<int> >& blockNGroup,
				      Block< Vector<int> >& blockStart,
				      Block< Vector<int> >& blockWidth,
				      Block< Vector<int> >& blockIncr,
				      Block< Vector<int> >& blockSpw);


  //get the channel selection ...the block over the number of ms's associated
  // with this iterator
  virtual void getChannelSelection(Block< Vector<int> >& blockNGroup,
			   Block< Vector<int> >& blockStart,
			   Block< Vector<int> >& blockWidth,
			   Block< Vector<int> >& blockIncr,
			   Block< Vector<int> >& blockSpw);

  // Get the spw, start  and nchan for all the ms's is this Visiter that 
  // match the frequecy "freqstart-freqStep" and "freqEnd+freqStep" range
  // Can help in doing channel selection above..

  virtual void getSpwInFreqRange(Block<Vector<int> >& spw,
			 Block<Vector<int> >& start,
			 Block<Vector<int> >& nchan,
			 double freqStart, double freqEnd,
			 double freqStep);

  // Attach a VisBuffer object.
  // Note that while more than one VisBuffer may be attached, only the
  // last one is actively updated. A Stack is kept internally, so after 
  // a detach, the previous VisBuffer becomes active again.
  virtual void attachVisBuffer(VisBuffer& vb);

  // Detach a VisBuffer object.
  // If the object detached is not the last one attached an exception
  // is thrown.
  virtual void detachVisBuffer(VisBuffer& vb);

  // Access the current MSColumns object in MSIter
  virtual const MSColumns& msColumns() const
    { return msIter_p.msColumns();}

  // get back the selected spectral windows and spectral channels for
  // current ms 

  virtual void allSelectedSpectralWindows(Vector<int>& spws, Vector<int>& nvischan);

  // Convert the frequency from the observe frame to lsr frame.
  // Returns True in convert if given spw was not observed 
  // in the LSRK frame
  virtual void lsrFrequency(const int& spw, Vector<double>& freq, bool& convert);
  //assign a VisImagingWeight object to this iterator
  virtual void useImagingWeight(const VisImagingWeight& imWgt);
  //return number  of Ant 
  virtual int numberAnt();
  //Return number of rows in all selected ms's
  virtual int numberCoh();

  // Return number of spws, polids, ddids
  virtual int numberSpw();
  virtual int numberPol();
  virtual int numberDDId();

  ArrayColumn <double> & getChannelFrequency () const;
  Block<int> getChannelGroupNumber () const;
  Block<int> getChannelIncrement () const;
  Block<int> getChannelStart () const;
  Block<int> getChannelWidth () const;
  int getDataDescriptionId () const;
  const MeasurementSet & getMeasurementSet() const;;
  int getMeasurementSetId() const;
  int getNAntennas () const;
  MEpoch getMEpoch () const;
  MFrequency::Types getObservatoryFrequencyType () const; //???
  MPosition getObservatoryPosition () const;
  MDirection getPhaseCenter () const;
  Vector<float> getReceptor0Angle ();
  Vector<rownr_t> getRowIds () const;

  static void lsrFrequency (const int& spw,
                            Vector<double>& freq,
                            bool & convert,
                            const Block<int> & chanStart,
                            const Block<int> & chanWidth,
                            const Block<int> & chanInc,
                            const Block<int> & numChanGroup,
                            const ArrayColumn <double> & chanFreqs,
                            const ScalarColumn<int> & obsMFreqTypes,
                            const MEpoch & ep,
                            const MPosition & obsPos,
                            const MDirection & dir);



protected:
  // advance the iteration
  virtual void advance();
  // set the currently selected table
  virtual void setSelTable();
  // set the iteration state
  virtual void setState();
  // get the TOPO frequencies from the selected velocities and the obs. vel.
  virtual void getTopoFreqs();
  virtual void getTopoFreqs(Vector<double> & lsrFreq, Vector<double> & selFreq); // for async i/o

  virtual void getLsrInfo (Block<int> & channelStart,
                           Block<int> & channelWidth,
                           Block<int> & channelIncrement,
                           Block<int> & channelGroupNumber,
                           const ArrayColumn <double> * & chanFreqs,
                           const ScalarColumn<int> * & obsMFreqTypes,
                           MPosition & observatoryPositon,
                           MDirection & phaseCenter,
                           bool & velocitySelecton) const;

  vector<const MeasurementSet *> getMeasurementSets () const;

  const MSDerivedValues & getMSD () const; // for use by Async I/O *ONLY*

  // update the DATA slicer
  virtual void updateSlicer();
  // attach the column objects to the currently selected table
  virtual void attachColumns(const Table &t);
  // returns the table, to which columns are attached, 
  // can be overridden in derived classes
  virtual const Table attachTable() const;
  // get the (velocity selected) interpolated visibilities, flags and weights
  virtual void getInterpolatedVisFlagWeight(DataColumn whichOne) const;

  // get the (velocity selected) interpolated FLOAT_DATA (as real Floats),
  // flags and weights.
  void getInterpolatedFloatDataFlagWeight() const;

  // get the visibility data (observed, corrected or model);
  // deals with Float and Complex observed data (DATA or FLOAT_DATA)
  virtual void getDataColumn(DataColumn whichOne, const Slicer& slicer, 
			     Cube<Complex>& data) const;
  virtual void getDataColumn(DataColumn whichOne, Cube<Complex>& data) const;

  // get FLOAT_DATA as real Floats.
  virtual void getFloatDataColumn(const Slicer& slicer, Cube<float>& data) const;
  virtual void getFloatDataColumn(Cube<float>& data) const;

  //constructor helpers
  virtual void initsinglems(const MeasurementSet & mss);
  virtual void initmultims(const Block<MeasurementSet>& mss);

  virtual void originChunks(bool forceRewind);

  //Re-Do the channel selection in multi ms case 
  virtual void doChannelSelection();
  //Set the tile cache size....when using slice access if tile cache size is 
  // not set memory usage can go wild.  Specifically, the caching scheme is
  // ephemeral and lives for that instance of setting the caching scheme.
  // 
  // If you don't set any then the defaults come into play and caches a few
  // tiles along every axis at the tile you requested...which is a waste when
  // say you know you want to proceed along the row axis for example...and in
  // fact now VisIter just reads one tile (thus the commenting in setTileCache)
  // and lets the OS do the caching rather than than having the table system
  // cache extra tiles.
  virtual void setTileCache();
  //Check if spw is in selected SPW for actual ms
  virtual bool isInSelectedSPW(const int& spw);

  // Updates, if necessary, rowIds_p member for the current chunk
  virtual void update_rowIds() const;

  void setAsyncEnabled (bool enable);

  template<class T>
    void getColScalar(const ScalarColumn<T> &column, Vector<T> &array, bool resize) const;

  template<class T>
    void getColArray(const ArrayColumn<T> &column, Array<T> &array, bool resize) const;

  // column access functions, can be overridden in derived classes
  virtual void getCol(const ScalarColumn<bool> &column, Vector<bool> &array, bool resize = false) const;
  virtual void getCol(const ScalarColumn<int> &column, Vector<int> &array, bool resize = false) const;
  virtual void getCol(const ScalarColumn<double> &column, Vector<double> &array, bool resize = false) const;

  virtual void getCol(const ArrayColumn<bool> &column, Array<bool> &array, bool resize = false) const;
  virtual void getCol(const ArrayColumn<float> &column, Array<float> &array, bool resize = false) const;
  virtual void getCol(const ArrayColumn<double> &column, Array<double> &array, bool resize = false) const;
  virtual void getCol(const ArrayColumn<Complex> &column, Array<Complex> &array, bool resize = false) const;

  virtual void getCol(const ArrayColumn<bool> &column, const Slicer &slicer, Array<bool> &array, bool resize = false) const;
  virtual void getCol(const ArrayColumn<float> &column, const Slicer &slicer, Array<float> &array, bool resize = false) const;
  virtual void getCol(const ArrayColumn<Complex> &column, const Slicer &slicer, Array<Complex> &array, bool resize = false) const;

  //  virtual void getCol(const String &colName, Array<Double> &array,
  //                      Array<Double> &all, Bool resize = False) const;
  //  virtual void getCol(const String &colName, Vector<Bool> &array,
  //                      Vector<Bool> &all, Bool resize = False) const;
  //  virtual void getCol(const String &colName, Vector<Int> &array,
  //                      Vector<Int> &all, Bool resize = False) const;
  //  virtual void getCol(const String &colName, Vector<Double> &array,
  //                      Vector<Double> &all, Bool resize = False) const;

  template<class T>
  void swapyz(Cube<T>& out, const Cube<T>& in) const;

  ROVisibilityIterator* This;
  MSIter msIter_p;
  RefRows selRows_p; // currently selected rows from msIter_p.table()
  int curChanGroup_p, curNumChanGroup_p, channelGroupSize_p,
      curTableNumRow_p, curStartRow_p, curEndRow_p,
      nChan_p, nPol_p, nRowBlocking_p;
  unsigned int curNumRow_p;
  bool more_p, newChanGroup_p, initialized_p, msIterAtOrigin_p, stateOk_p;

  // channel selection
  Block<int> numChanGroup_p, chanStart_p, chanWidth_p, chanInc_p,
    preselectedChanStart_p,preselectednChan_p;
  
  bool isMultiMS_p;
  Block< Vector<int> >blockNumChanGroup_p, blockChanStart_p;
  Block< Vector<int> > blockChanWidth_p, blockChanInc_p;
  Block<Vector<int> > blockSpw_p;
  int msCounter_p;
  // Stack of VisBuffer objects
  std::stack<VisBuffer *> vbStack_p;
  vector<const MeasurementSet *> measurementSets_p; // [use]

  //cache for access functions
  Slicer slicer_p;
  Slicer weightSlicer_p;
  bool useSlicer_p;
  Vector<double> time_p;
  Vector<double> timeInterval_p;
  Vector<double> frequency_p;
  bool freqCacheOK_p, flagOK_p, weightSpOK_p;
  Block<bool> visOK_p;
  bool floatDataCubeOK_p;
  Cube<bool> flagCube_p;
  Cube<Complex> visCube_p;
  Cube<float> floatDataCube_p;
  mutable Matrix<double> uvwMat_p;
  Matrix<float> imagingWeight_p;
  Vector<float> feedpa_p;

  float parang0_p;
  Vector<float> parang_p;
  MDirection azel0_p;
  Vector<MDirection> azel_p;
  double hourang_p;

  bool floatDataFound_p;

  // Does the current MS have a valid WEIGHT_SPECTRUM?
  bool msHasWtSp_p;     // make mutable so existsWeightSpectrum() can be const?

  // for PA/AZEL calculations
  MSDerivedValues msd_p;
  double lastfeedpaUT_p, lastazelUT_p;
  int nAnt_p;

  // for velocity selection and conversion
  bool velSelection_p, vPrecise_p;
  int nVelChan_p;
  MVRadialVelocity vStart_p;
  MVRadialVelocity vInc_p;
  MDoppler::Convert cFromBETA_p;
  MDoppler::Types vDef_p;
  Vector<double> selFreq_p;
  Vector<double> lsrFreq_p;
  std::string vInterpolation_p;

  mutable Vector<rownr_t> rowIds_p;

  ScalarColumn<int> colAntenna1, colAntenna2;
  ScalarColumn<int> colFeed1, colFeed2;
  ScalarColumn<double> colTime;
  ScalarColumn<double> colTimeCentroid;
  ScalarColumn<double> colTimeInterval;
  ScalarColumn<double> colExposure;
  ArrayColumn<float> colWeight;
  ArrayColumn<float> colWeightSpectrum;
  ArrayColumn<Complex> colVis;
  ArrayColumn<float> colFloatVis;
  ArrayColumn<Complex> colModelVis;
  ArrayColumn<Complex> colCorrVis;
  ArrayColumn<float> colSigma;
  ArrayColumn<bool> colFlag;
  ArrayColumn<bool> colFlagCategory;
  ScalarColumn<bool> colFlagRow;
  ScalarColumn<int> colObservation;
  ScalarColumn<int> colProcessor;
  ScalarColumn<int> colScan;
  ScalarColumn<int> colState;
  ArrayColumn<double> colUVW;

  //object to calculate imaging weight
  VisImagingWeight imwgt_p;

  bool asyncEnabled_p; // Allows lower-level code to make an async "copy" of this VI.
};

inline bool ROVisibilityIterator::more() const { return more_p;}

inline Vector<SquareMatrix<Complex,2> >& 
ROVisibilityIterator::CJones(Vector<SquareMatrix<Complex,2> >& cjones) const 
{cjones.resize(msIter_p.CJones().nelements());return cjones=msIter_p.CJones();}

inline const Cube<double>& ROVisibilityIterator::receptorAngles() const
{return msIter_p.receptorAngles();}

inline const Vector<std::string>& ROVisibilityIterator::antennaMounts() const
{return msIter_p.antennaMounts();}

inline const Cube<RigidVector<double, 2> >&
       ROVisibilityIterator::getBeamOffsets() const
{return msIter_p.getBeamOffsets();}

inline bool ROVisibilityIterator::allBeamOffsetsZero() const
{return msIter_p.allBeamOffsetsZero();}

inline int ROVisibilityIterator::channelGroupSize() const
{ return velSelection_p ? nVelChan_p : chanWidth_p[msIter_p.spectralWindowId()]; }
inline int ROVisibilityIterator::channelIndex() const
{ return chanInc_p[msIter_p.spectralWindowId()]*curChanGroup_p; }
inline int ROVisibilityIterator::nRow() const
{ return curNumRow_p;}
inline int ROVisibilityIterator::nRowChunk() const
{ return msIter_p.table().nrow();}                                            
inline ROVisibilityIterator& 
ROVisibilityIterator::velInterpolation(const std::string& type)
{ vInterpolation_p=type; return *this;}
inline IPosition ROVisibilityIterator::visibilityShape() const
{return IPosition(3,nPol_p,channelGroupSize(),curNumRow_p);}

// <summary>
// VisibilityIterator iterates through one or more writable MeasurementSets
// </summary>

// <use visibility=export>

// <reviewed reviewer="" date="yyyy/mm/dd" tests="" demos="">
// </reviewed>

// <prerequisite>
//   <li> <linkto class="ROVisibilityIterator">ROVisibilityIterator</linkto>
// </prerequisite>
//
// <etymology>
// The VisibilityIterator is a read/write iterator returning visibilities
// </etymology>
//
// <synopsis>
// VisibilityIterator provides iteration with various sort orders
// for one or more MSs. It has member functions to retrieve the fields
// commonly needed in synthesis calibration and imaging. It is 
// derived from the read-only iterator
// <linkto class="ROVisibilityIterator">ROVisibilityIterator</linkto>.
//
// One should use <linkto class="VisBuffer">VisBuffer</linkto>
// to access chunks of data.
// </synopsis>
//
// <example>
// <code>
// //
// </code>
// </example>
//
// <motivation>
// For imaging and calibration you need to access an MS in some consistent
// order (by field, spectralwindow, time interval etc.). This class provides
// that access.
// </motivation>
//
// #<thrown>
//
// #</thrown>
//
// <todo asof="1997/05/30">
//   <li> cleanup the currently dual interface for visibilities and flags
//   <li> sort out what to do with weights when interpolating
// </todo>

class VisibilityIterator : public ROVisibilityIterator
{
public:

  // Constructors.
  // Note: The VisibilityIterator is not initialized correctly by default, you
  // need to call origin() before using it to iterate.
  VisibilityIterator();
  VisibilityIterator(MeasurementSet & ms, const Block<int>& sortColumns,
       double timeInterval=0);
  VisibilityIterator(MeasurementSet & ms, const Block<int>& sortColumns,
		     const bool addDefaultSortCols,
		     double timeInterval=0);
  // Same as previous constructor, but with multiple MSs to iterate over.
  VisibilityIterator(Block<MeasurementSet>& mss,
		       const Block<int>& sortColumns,
		       double timeInterval=0);
  VisibilityIterator(Block<MeasurementSet>& mss,
		     const Block<int>& sortColumns, const bool addDefaultSortCols,
		       double timeInterval=0);

  VisibilityIterator(const VisibilityIterator & MSI);

  VisibilityIterator & operator=(const VisibilityIterator &MSI);

  // Destructor

  virtual ~VisibilityIterator();
  
  // Members
  
  virtual bool isWritable () const { return true;}

  // Advance iterator through data
  VisibilityIterator & operator++(int);
  VisibilityIterator & operator++();

  // Set/modify the flags in the data.
  // This will flag all channels in the original data that contributed to
  // the output channel in the case of channel averaging.
  // All polarizations have the same flag value.
  void setFlag(const Matrix<bool>& flag);

  // Set/modify the flags in the data.
  // This sets the flags as found in the MS, Cube(npol,nchan,nrow),
  // where nrow is the number of rows in the current iteration (given by
  // nRow()).
  void setFlag(const Cube<bool>& flag);

  // Set/modify the flag row column; dimension Vector(nrow)
  void setFlagRow(const Vector<bool>& rowflags);

  // Set/modify the visibilities.
  // This is possibly only for a 'reference' MS which has a new DATA column.
  // The first axis of the matrix should equal the selected number of channels
  // in the original MS.
  // If the MS does not contain all polarizations, only the parallel
  // hand polarizations are used.
  void setVis(const Matrix<CStokesVector>& vis, DataColumn whichOne);

  // Set/modify the visibilities
  // This sets the data as found in the MS, Cube(npol,nchan,nrow).
  void setVis(const Cube<Complex>& vis, DataColumn whichOne);

  // Set the visibility and flags, and interpolate from velocities if needed
  void setVisAndFlag(const Cube<Complex>& vis, const Cube<bool>& flag,
		     DataColumn whichOne);

  // Set/modify the weights
  void setWeight(const Vector<float>& wt);

  // Set/modify the weightMat
  void setWeightMat(const Matrix<float>& wtmat);

  // Set/modify the weightSpectrum
  void setWeightSpectrum(const Cube<float>& wtsp);

  // Set/modify the Sigma
  void setSigma(const Vector<float>& sig);

  // Set/modify the ncorr x nrow SigmaMat.
  void setSigmaMat(const Matrix<float>& sigmat);
protected:
  virtual void attachColumns(const Table &t);
  void setInterpolatedVisFlag(const Cube<Complex>& vis, 
			      const Cube<bool>& flag);
  void setInterpolatedWeight(const Matrix<float>& wt);
  // Write the data column (observed, model or corrected);
  // deals with Float or Complex observed data (DATA and FLOAT_DATA).
  void putDataColumn(DataColumn whichOne, const Slicer& slicer, 
		     const Cube<Complex>& data);
  void putDataColumn(DataColumn whichOne, const Cube<Complex>& data);

  // column access functions, can be overridden in derived classes
  virtual void putCol(ScalarColumn<bool> &column, const Vector<bool> &array);
  virtual void putCol(ArrayColumn<bool> &column, const Array<bool> &array);
  virtual void putCol(ArrayColumn<float> &column, const Array<float> &array);
  virtual void putCol(ArrayColumn<Complex> &column, const Array<Complex> &array);

  virtual void putCol(ArrayColumn<bool> &column, const Slicer &slicer, const Array<bool> &array);
  virtual void putCol(ArrayColumn<float> &column, const Slicer &slicer, const Array<float> &array);
  virtual void putCol(ArrayColumn<Complex> &column, const Slicer &slicer, const Array<Complex> &array);

  // non-virtual, no reason to template this function because Bool is the only type needed
  void putColScalar(ScalarColumn<bool> &column, const Vector<bool> &array);

  ArrayColumn<Complex> RWcolVis;
  ArrayColumn<float> RWcolFloatVis;
  ArrayColumn<Complex> RWcolModelVis;
  ArrayColumn<Complex> RWcolCorrVis;
  ArrayColumn<float> RWcolWeight;
  ArrayColumn<float> RWcolWeightSpectrum;
  ArrayColumn<float> RWcolSigma;
  ArrayColumn<bool> RWcolFlag;
  ScalarColumn<bool> RWcolFlagRow;

};


} //# NAMESPACE CASACORE - END

#ifndef AIPS_NO_TEMPLATE_SRC
#include <msvis/MSVis/VisibilityIterator.tcc>
#endif //# AIPS_NO_TEMPLATE_SRC

#endif

