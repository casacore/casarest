//# VisBuffer.h: buffer for iterating through MS in large blocks
//# Copyright (C) 1996,1997,1998,1999,2000,2002,2003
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

#ifndef VISBUFFER_ASYNC_WRAPPER_H
#define VISBUFFER_ASYNC_WRAPPER_H

#include <casacore/casa/aips.h>
#include <casacore/casa/Arrays/Cube.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/BasicSL/Complex.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/Measures/MEpoch.h>
#include <msvis/MSVis/StokesVector.h>
#include <msvis/MSVis/VisBuffer.h>
#include <msvis/MSVis/VisBufferAsync.h>
#include <msvis/MSVis/VisibilityIterator.h>
#include <msvis/MSVis/MSCalEnums.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

//#forward

//<summary>VisBuffers encapulsate one chunk of visibility data for processing.</summary>
//
// <use visibility=export>
//
// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
//   <li> <linkto class="VisSet">VisSet</linkto>
//   <li> <linkto class="VisibilityIterator">VisibilityIterator</linkto>
// </prerequisite>
//
// <etymology>
// VisBuffer is a buffer for visibility data
// </etymology>
//
//<synopsis>
// This class contains 'one iteration' of the
// <linkto class="VisibilityIterator">VisibilityIterator</linkto>
// It is a modifiable
// buffer of values to which calibration and averaging can be applied.
// This allows processing of the data in larger blocks, avoiding some
// overheads for processing per visibility point or spectrum.
//
// See <linkto module="MeasurementEquations">MeasurementEquations</linkto>
// for more details on how the VisBuffer is to be used.
//</synopsis>

//<todo>
// <li> reconcile vis/visCube usage: visCube, flagCube and weightMatrix
// are currently only correct when this VisBuffer got them from a
// VisIter, operations like -=, freqAverage() are only done for
// visibility() and flag().
//</todo>
class VisBufferAsyncWrapper : public VisBufferAsync {

    friend class ROVisibilityIteratorAsync;

public:
    // Create empty VisBuffer you can assign to or attach.
    VisBufferAsyncWrapper();
//    // Construct VisBuffer for a particular VisibilityIterator
//    // The buffer will remain synchronized with the iterator.
    VisBufferAsyncWrapper (ROVisibilityIteratorAsync & iter);
//
//    // Copy construct, looses synchronization with iterator: only use buffer for
//    // current iteration (or reattach).
    VisBufferAsyncWrapper (const VisBufferAsync & vb);

    // Destructor (detaches from VisIter)
    virtual ~VisBufferAsyncWrapper();

    // Assignment, loses synchronization with iterator: only use buffer for
    // current iteration (or reattach)

    virtual VisBufferAsyncWrapper & operator=(const VisBufferAsyncWrapper & vb);

    // Assignment, optionally without copying the data across; with copy=True
    // this is identical to normal assignment operator

    virtual VisBufferAsyncWrapper & assign(const VisBuffer & vb, bool copy = true);

    // subtraction: return the difference of the visibilities, flags of
    // this and other are or-ed. An exception is thrown if the number of
    // rows or channels differs, but no further checks are done.
    VisBufferAsyncWrapper & operator-=(const VisBuffer & vb);

    // Attach to a VisIter. Detaches itself first if already attached
    // to a VisIter. Will remain synchronized with iterator.
    virtual void attachToVisIter(ROVisibilityIterator & iter);
    void attachToVisIterAsync (ROVisibilityIteratorAsync & iter);
    virtual void detachFromVisIter ();

    // Invalidate the cache
    virtual void invalidate();

    // <group>
    // Access functions
    //
    virtual int & nCorr();
    int nCorr() const;

    int & nChannel();
    int nChannel() const;

    Vector<int>& channel();
    const Vector<int>& channel() const;

    int & nRow();
    int nRow() const;

    Vector<int>& antenna1();
    const Vector<int>& antenna1() const;

    Vector<int>& antenna2();
    const Vector<int>& antenna2() const;

    Vector<int>& feed1();
    const Vector<int>& feed1() const;

    Vector<int>& feed2();
    const Vector<int>& feed2() const;

    // feed1_pa() and feed2_pa() return an array of parallactic angles
    // (each corresponds to the first receptor of the feed) one for each
    // row in the current buffer. In contrast, feed_pa() calculates
    // the angles for each antenna. These methods are implemented for
    // VisBuffer only to benefit from caching of the feed and antenna IDs.
    Vector<float>& feed1_pa();
    const Vector<float>& feed1_pa() const;

    Vector<float>& feed2_pa();
    const Vector<float>& feed2_pa() const;

    Vector<SquareMatrix<Complex, 2> >& CJones();
    const Vector<SquareMatrix<Complex, 2> >& CJones() const;

    // Note that feed_pa is a function instead of a cached value
    virtual Vector<float> feed_pa(double time) const;

    // direction1() and direction2() return arrays of directions where
    // the first and the second antenna/feed are pointed to. One value for
    // each row in the current buffer.
    Vector<MDirection>& direction1();
    const Vector<MDirection>& direction1()  const;

    Vector<MDirection>& direction2();
    const Vector<MDirection>& direction2()  const;


    // NOMINAL parallactic angle (feed p.a. offset NOT included)
    virtual float parang0(double time) const;
    virtual Vector<float> parang(double time) const;

    // Note that azel is a function instead of a cached value
    virtual MDirection azel0(double time) const;
    Vector<double>& azel0Vec(double time, Vector<double>& azelVec) const;
    virtual Vector<MDirection> azel(double time) const;
    Matrix<double>& azelMat(double time, Matrix<double>& azelMat) const;

    // Hour angle for specified time
    virtual double hourang(double time) const;

    int fieldId() const;

    int arrayId() const;

    // Return flag for each channel & row
    Matrix<bool>& flag();
    const Matrix<bool>& flag() const;

    // Return flag for each polarization, channel and row
    Cube<bool>& flagCube();
    const Cube<bool>& flagCube() const;

    Vector<bool>& flagRow();
    const Vector<bool>& flagRow() const;

    // Return flags for each polarization, channel, category, and row.
    Array<bool>& flagCategory();
    const Array<bool>& flagCategory() const;

    Vector<int>& scan();
    const Vector<int>& scan() const;

    // scalar version for convenience, when scan known constant for
    // entire iteration/buffer.
    int scan0();

    Vector<int>& processorId();
    const Vector<int>& processorId() const;

    Vector<int>& observationId();
    const Vector<int>& observationId() const;

    Vector<int>& stateId();
    const Vector<int>& stateId() const;

    // Gets SPECTRAL_WINDOW/CHAN_FREQ (in Hz, acc. to the MS def'n v.2).
    Vector<double>& frequency();
    const Vector<double>& frequency() const;

    Vector<double>& lsrFrequency();
    const Vector<double>& lsrFrequency() const;


    //the following method is to convert the observed frequencies
    // This conversion may not be accurate for some frame
    // conversion like topo to lsr except if the spw is in the actual buffer

    virtual void lsrFrequency(const int & spw, Vector<double>& freq, bool & convert) const;

    virtual int numberCoh () const;

    MDirection & phaseCenter();
    const MDirection & phaseCenter() const;

    int polFrame() const;

    Vector<int>& corrType();
    const Vector<int>& corrType() const;

    Vector<float>& sigma();
    const Vector<float>& sigma() const;

    Matrix<float>& sigmaMat();
    const Matrix<float>& sigmaMat() const;

    int & spectralWindow();
    int spectralWindow() const;
    virtual int dataDescriptionId() const;
    Vector<double>& time();
    const Vector<double>& time() const;

    Vector<double>& timeCentroid();
    const Vector<double>& timeCentroid() const;

    Vector<double>& timeInterval();
    const Vector<double>& timeInterval() const;

    Vector<double>& exposure();
    const Vector<double>& exposure() const;

    Vector<RigidVector<double, 3> >& uvw();
    const Vector<RigidVector<double, 3> >& uvw() const;

    Matrix<double>& uvwMat();
    const Matrix<double>& uvwMat() const;

    Matrix<CStokesVector>& visibility();
    const Matrix<CStokesVector>& visibility() const;

    Matrix<CStokesVector>& modelVisibility();
    const Matrix<CStokesVector>& modelVisibility() const;

    Matrix<CStokesVector>& correctedVisibility();
    const Matrix<CStokesVector>& correctedVisibility() const;

    Cube<Complex>& visCube();
    const Cube<Complex>& visCube() const;

    Cube<Complex>& modelVisCube();

    Cube<Complex>& modelVisCube(const bool & matchVisCubeShape);

    const Cube<Complex>& modelVisCube() const;

    Cube<Complex>& correctedVisCube();
    const Cube<Complex>& correctedVisCube() const;

    // Return visCube(), modelVisCube(), or correctedVisCube(),
    // according to whichcol.  They throw an exception if whichcol is
    // unsupported, but note the encouraged default.
    // TODO: Optionally return DATA if whichcol is unavailable.
    Cube<Complex>& dataCube(const MS::PredefinedColumns whichcol=MS::DATA);
    const Cube<Complex>& dataCube(const MS::PredefinedColumns
                                  whichcol=MS::DATA) const;

    Cube<float>& floatDataCube();
    const Cube<float>& floatDataCube() const;

    // Returns the weights for each row averaged over the parallel hand correlations.
    Vector<float>& weight();
    const Vector<float>& weight() const;

    // Returns the nPol_p x curNumRow_p weight matrix.
    Matrix<float>& weightMat();
    const Matrix<float>& weightMat() const;

    // Is a valid WEIGHT_SPECTRUM available?
    bool existsWeightSpectrum() const;

    Cube<float>& weightSpectrum();
    const Cube<float>& weightSpectrum() const;

    Matrix<float>& imagingWeight();
    const Matrix<float>& imagingWeight() const;

    Cube<float>& weightCube();
    //</group>

    //<group>
    // Utility functions to provide coordinate or column ranges of the
    // data in the VisBuffer. Flagging is applied before computing the ranges.
    //
    // Generic accessor to column ranges of integer type, as specified by
    // enumerations defined in class MSCalEnums. Throws an exception
    // if the enum is not for a recognized integer column.
    Vector<int> vecIntRange(const MSCalEnums::colDef & calEnum) const;

    // Antenna id. range (includes both ANTENNA1 and ANTENNA2 columns)
    Vector<int> antIdRange() const;

    // Time range
    bool timeRange(MEpoch & rTime, MVEpoch & rTimeEP, MVEpoch & rInterval) const;

    // Return the row Ids from the original ms. If the ms used is a subset of
    // another ms then rowIds() return the row ids of the original ms.
    virtual Vector<rownr_t>& rowIds();

    virtual const Vector<rownr_t>& rowIds() const;

    //</group>

    // Frequency average the buffer (visibility() column only)
    void freqAverage();

    // Frequency average the buffer (visCube and [if present] modelVisCube)
    void freqAveCubes();

    // Average channel axis according to chanavebounds, for whichever of DATA,
    // MODEL_DATA, CORRECTED_DATA, FLOAT_DATA, FLAG, and WEIGHT_SPECTRUM are
    // present.  It will only treat the first 5 as present if they have already
    // been loaded into the buffer!
    void channelAve(const Matrix<int>& chanavebounds);

    // Average channel axis by factor.
    template<class T> void chanAveVisCube(Cube<T>& data, int nChanOut);

    // Accumulate channel axis by factor, without applying WEIGHT_SPECTRUM even
    // if it is present.
    // It is primarily intended for averaging WEIGHT_SPECTRUM itself.
    template<class T> void chanAccCube(Cube<T>& data, int nChanOut);

    // This defaults to no conceptual side effects, but usually it is more
    // efficient to let it leave weightSpectrum() in a channel averaged state.
    // restoreWeightSpectrum has no effect if !existsWeightSpectrum().
    void chanAveFlagCube(Cube<bool>& flagcube, const int nChanOut,
                         const bool restoreWeightSpectrum = true);

    // Form Stokes parameters from correlations
    //  (these are preliminary versions)
    void formStokes();
    void formStokesWeightandFlag();
    void formStokes(Cube<Complex>& vis);
    void formStokes(Cube<float>& fcube);    // Will throw up if asked to do all 4.

    // Sort/unsort the correlations, if necessary
    //  (Rudimentary handling of non-canonically sorted correlations--use with care!)
    void sortCorr();
    void unSortCorr();

    // Normalize the visCube by the modelVisCube
    //   (and optionally also divide visCube_p by its normalized amp)
    void normalize(const bool & phaseOnly = false);

    // Fill weightMat according to sigma column
    void resetWeightMat();

    // Rotate visibility phase for phase center offsets
    void phaseCenterShift(double dx, double dy);

    // Update coordinate info - useful for copied VisBuffers that need
    // to retain some state for later reference.
    // Presently this fills antenna, array, field and spectralWindow ids, time,
    // frequency and number of rows. Add more as needed.
    virtual void updateCoordInfo(const VisBuffer * vb = NULL);

    // Set the visibility to a constant, note that this only changes the buffer,
    // no values are written back to tables from here.
    virtual void setVisCube(Complex c);
    virtual void setModelVisCube(Complex c);
    virtual void setCorrectedVisCube(Complex c);

    // Set the visibility, note that this only changes the buffer,
    // no values are written back to tables from here.
    void setVisCube(const Cube<Complex>& vis);
    void setModelVisCube(const Cube<Complex>& vis);
    void setCorrectedVisCube(const Cube<Complex>& vis);

    // Like the above, but for FLOAT_DATA, keeping it as real floats.
    void setFloatDataCube(const Cube<float>& fcube);

    // Set model according to a Stokes vector
    void setModelVisCube(const Vector<float>& stokes);

    // Reference external model visibilities
    void refModelVis(const Matrix<CStokesVector>& mvis);

    // Remove scratch cols data from vb
    void removeScratchCols();

    // Access the current MSColumns object via VisIter
    virtual const MSColumns & msColumns() const;

    virtual  int numberAnt () const;



    // Get all selected spectral windows not just the one in the actual buffer
    virtual void allSelectedSpectralWindows(Vector<int>& spws, Vector<int>& nvischan);

    void allSelectedSpectralWindows(Vector<int>& spws, Vector<int>& nvischan) const;

    // Return the actual msid, useful if using multiple ms to monitor which
    // ms in the  list is being dealt with
    virtual int msId() const;

    //checked if the ms has changed since the last chunk processed
    virtual bool newMS() const;

    void wrap (VisBufferAsync * vba);

protected:

    virtual bool checkMSId();
    virtual void checkVisIter (const char * func, const char * file, int line) const;
    void copyCache (const VisBuffer & other);
    VisBufferAsync * releaseVba ();

private:

    VisBufferAsync * wrappedVba_p;
    ROVisibilityIteratorAsync * wrappedVisIterAsync_p;

    // validate the cache
    void validate();

    void setAllCacheStatuses (bool status);


    bool nonCanonCorr(); // Are correlations in non-canonical order?

    // Filter index arrays for unique elements
    Vector<int> unique(const Vector<int>& indices) const;

    // +-------------------------------------------------+
    // | Cache Declarations (fillers, statuses and data) |
    // +-------------------------------------------------+
    //
    // Preferred naming convention:
    //
    // T thing () --- returns the value of thing (public method)
    // T fillThing () --- fills thing cache variable and sets thingOK_p to true (private)
    // Bool thingOK_p --- true if the value of thing is currently cached  (private)
    // T thing_p --- holds cached value of thing (if thingOK_p is true)  (private)
    //
    // Example: Vector<Int>& feed1(); Vector<Int>& fillFeed1();
    //          Bool feed1OK_P; Vector<Int> feed1_p;

    // Cache filling routines in alphabetical order
    //
    // The first line in a fill routine should be the macro CheckVisIter.  This
    // will cause an AipsError to be throw when there is no visibilty iterator
    // associated with the VisBuffer.  This is especially important because the
    // fillers may be called on a VisBufferAsync in two contexts: filling
    // where there will be a VI attached and in normal use where there is no VI
    // attached.  The filler must also set the cache status variable to True during
    // its execution.

    Vector<int>& fillAnt1();
    Vector<int>& fillAnt2();
    int & fillArrayId();
    //Matrix<Int>& fillChanAveBounds();
    Vector<int>& fillChannel();
    Vector<SquareMatrix<Complex, 2> >& fillCjones();
    Vector<int>& fillCorrType();
    virtual Vector<MDirection>& fillDirection1();
    virtual Vector<MDirection>& fillDirection2();
    Vector<double>& fillExposure();
    Vector<int>& fillFeed1();
    Vector<float>& fillFeed1_pa();
    Vector<int>& fillFeed2();
    Vector<float>& fillFeed2_pa();
    int & fillFieldId();
    Matrix<bool>& fillFlag();
    Array<bool>& fillFlagCategory();
    Cube<bool>& fillFlagCube();
    Vector<bool> & fillFlagRow();
    Cube<float>& fillFloatDataCube();
    Vector<double>& fillFreq();         // Puts SPECTRAL_WINDOW/CHAN_FREQ in frequency_p.
    Matrix<float>& fillImagingWeight();
    Vector<double>& fillLSRFreq();
    int & fillnChannel();
    int & fillnCorr();
    int & fillnRow();
    Vector<int> & fillObservationId();
    virtual MDirection & fillPhaseCenter();
    int & fillPolFrame();
    Vector<int> & fillProcessorId();
    Vector<int> & fillScan();
    Vector<float>& fillSigma();
    Matrix<float>& fillSigmaMat();
    int & fillSpW();
    Vector<int> & fillStateId();
    Vector<double>& fillTime();
    Vector<double>& fillTimeCentroid();
    Vector<double>& fillTimeInterval();
    Vector<RigidVector<double, 3> >& filluvw();
    Matrix<double>& filluvwMat();
    Matrix<CStokesVector>& fillVis(VisibilityIterator::DataColumn whichOne);
    Cube<Complex>& fillVisCube(VisibilityIterator::DataColumn whichOne);
    Vector<float>& fillWeight();
    Matrix<float>& fillWeightMat();
    Cube<float>& fillWeightSpectrum();

};

} //# NAMESPACE CASACORE - END

#endif
