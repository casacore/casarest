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

#ifndef MSVIS_VISBUFFER_H
#define MSVIS_VISBUFFER_H

#include <casacore/casa/aips.h>
#include <casacore/casa/Arrays/Cube.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/BasicSL/Complex.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/Measures/MEpoch.h>
#include <msvis/MSVis/StokesVector.h>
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
class VisBuffer {

    friend class VLAT; // for async i/o
    friend class VisBufferAsync; // for async i/o
    friend class VisBufferAsyncWrapper; // for async i/o

public:
    // Create empty VisBuffer you can assign to or attach.
    VisBuffer();
    // Construct VisBuffer for a particular VisibilityIterator
    // The buffer will remain synchronized with the iterator.
    VisBuffer(ROVisibilityIterator & iter);

    // Copy construct, looses synchronization with iterator: only use buffer for
    // current iteration (or reattach).
    VisBuffer(const VisBuffer & vb);

    // Destructor (detaches from VisIter)
    virtual ~VisBuffer();

    // Assignment, loses synchronization with iterator: only use buffer for
    // current iteration (or reattach)

    virtual VisBuffer & operator=(const VisBuffer & vb);

    // Assignment, optionally without copying the data across; with copy=True
    // this is identical to normal assignment operator

    virtual VisBuffer & assign(const VisBuffer & vb, bool copy = true);

    // subtraction: return the difference of the visibilities, flags of
    // this and other are or-ed. An exception is thrown if the number of
    // rows or channels differs, but no further checks are done.
    VisBuffer & operator-=(const VisBuffer & vb);

    // Attach to a VisIter. Detaches itself first if already attached
    // to a VisIter. Will remain synchronized with iterator.
    virtual void attachToVisIter(ROVisibilityIterator & iter);
    virtual void detachFromVisIter ();

    // Invalidate the cache
    virtual void invalidate();

    // <group>
    // Access functions
    //
    virtual int & nCorr() {
        return nCorrOK_p ? nCorr_p : fillnCorr();
    }
    virtual int nCorr() const {
        return This->nCorr();
    }

    virtual int & nChannel() {
        return nChannelOK_p ? nChannel_p : fillnChannel();
    }
    virtual int nChannel() const {
        return This->nChannel();
    }

    virtual Vector<int>& channel() {
        return channelOK_p ? channel_p : fillChannel();
    }
    virtual const Vector<int>& channel() const {
        return This->channel();
    }

    virtual int & nRow() {
        return nRowOK_p ? nRow_p : fillnRow();
    }
    virtual int nRow() const {
        return This->nRow();
    }

    virtual Vector<int>& antenna1() {
        return antenna1OK_p ? antenna1_p : fillAnt1();
    }
    virtual const Vector<int>& antenna1() const {
        return This->antenna1();
    }

    virtual Vector<int>& antenna2() {
        return antenna2OK_p ? antenna2_p : fillAnt2();
    }
    virtual const Vector<int>& antenna2() const {
        return This->antenna2();
    }

    virtual Vector<int>& feed1() {
        return feed1OK_p ? feed1_p : fillFeed1();
    }
    virtual const Vector<int>& feed1() const {
        return This->feed1();
    }

    virtual Vector<int>& feed2() {
        return feed2OK_p ? feed2_p : fillFeed2();
    }
    virtual const Vector<int>& feed2() const {
        return This->feed2();
    }

    // feed1_pa() and feed2_pa() return an array of parallactic angles
    // (each corresponds to the first receptor of the feed) one for each
    // row in the current buffer. In contrast, feed_pa() calculates
    // the angles for each antenna. These methods are implemented for
    // VisBuffer only to benefit from caching of the feed and antenna IDs.
    virtual Vector<float>& feed1_pa() {
        return feed1_paOK_p ? feed1_pa_p : fillFeed1_pa();
    }
    virtual const Vector<float>& feed1_pa() const {
        return This->feed1_pa();
    }

    virtual Vector<float>& feed2_pa() {
        return feed2_paOK_p ? feed2_pa_p : fillFeed2_pa();
    }
    virtual const Vector<float>& feed2_pa() const {
        return This->feed2_pa();
    }

    virtual Vector<SquareMatrix<Complex, 2> >& CJones() {
        return cjonesOK_p ? cjones_p : fillCjones();
    }
    virtual const Vector<SquareMatrix<Complex, 2> >& CJones() const {
        return This->CJones();
    }

    // Note that feed_pa is a function instead of a cached value
    virtual Vector<float> feed_pa(double time) const;

    // direction1() and direction2() return arrays of directions where
    // the first and the second antenna/feed are pointed to. One value for
    // each row in the current buffer.
    virtual Vector<MDirection>& direction1() {
        return direction1OK_p ? direction1_p
               : fillDirection1();
    }
    virtual const Vector<MDirection>& direction1()  const {
        return This->direction1();
    }

    virtual Vector<MDirection>& direction2() {
        return direction2OK_p ? direction2_p :
               fillDirection2();
    }
    virtual const Vector<MDirection>& direction2()  const {
        return This->direction2();
    }


    // NOMINAL parallactic angle (feed p.a. offset NOT included)
    virtual float parang0(double time) const;
    virtual Vector<float> parang(double time) const;

    // Note that azel is a function instead of a cached value
    virtual MDirection azel0(double time) const;
    virtual Vector<double>& azel0Vec(double time, Vector<double>& azelVec) const;
    virtual Vector<MDirection> azel(double time) const;
    virtual Matrix<double>& azelMat(double time, Matrix<double>& azelMat) const;

    // Hour angle for specified time
    virtual double hourang(double time) const;

    virtual int fieldId() const {
        return fieldIdOK_p ? fieldId_p : This->fillFieldId();
    }

    virtual int arrayId() const {
        return arrayIdOK_p ? arrayId_p : This->fillArrayId();
    }

    // Return flag for each channel & row
    virtual Matrix<bool>& flag() {
        return flagOK_p ? flag_p : fillFlag();
    }
    virtual const Matrix<bool>& flag() const {
        return This->flag();
    }

    // Return flag for each polarization, channel and row
    virtual Cube<bool>& flagCube() {
        return flagCubeOK_p ? flagCube_p : fillFlagCube();
    }
    virtual const Cube<bool>& flagCube() const {
        return This->flagCube();
    }

    virtual Vector<bool>& flagRow() {
        return flagRowOK_p ? flagRow_p : fillFlagRow();
    }
    virtual const Vector<bool>& flagRow() const {
        return This->flagRow();
    }

    // Return flags for each polarization, channel, category, and row.
    virtual Array<bool>& flagCategory() {
        return flagCategoryOK_p ? flagCategory_p : fillFlagCategory();
    }
    virtual const Array<bool>& flagCategory() const {
        return This->flagCategory();
    }

    virtual Vector<int>& scan() {
        return scanOK_p ? scan_p : fillScan();
    }
    virtual const Vector<int>& scan() const {
        return This->scan();
    }

    // scalar version for convenience, when scan known constant for
    // entire iteration/buffer.
    virtual int scan0() {
        return scan()(0);
    }

    virtual Vector<int>& processorId() {
        return processorIdOK_p ? processorId_p : fillProcessorId();
    }
    virtual const Vector<int>& processorId() const {
        return This->processorId();
    }

    virtual Vector<int>& observationId() {
        return observationIdOK_p ? observationId_p : fillObservationId();
    }
    virtual const Vector<int>& observationId() const {
        return This->observationId();
    }

    virtual Vector<int>& stateId() {
        return stateIdOK_p ? stateId_p : fillStateId();
    }
    virtual const Vector<int>& stateId() const {
        return This->stateId();
    }

    // Gets SPECTRAL_WINDOW/CHAN_FREQ (in Hz, acc. to the MS def'n v.2).
    virtual Vector<double>& frequency() {
        return frequencyOK_p ? frequency_p : fillFreq();
    }
    virtual const Vector<double>& frequency() const {
        return This->frequency();
    }

    virtual Vector<double>& lsrFrequency() {
        return lsrFrequencyOK_p ? lsrFrequency_p : fillLSRFreq();
    }
    virtual const Vector<double>& lsrFrequency() const {
        return This->lsrFrequency();
    }


    //the following method is to convert the observed frequencies
    // This conversion may not be accurate for some frame
    // conversion like topo to lsr except if the spw is in the actual buffer

    virtual void lsrFrequency(const int & spw, Vector<double>& freq, bool & convert) const;

    virtual int numberCoh () const;

    virtual MDirection & phaseCenter() {
        return phaseCenterOK_p ? phaseCenter_p : fillPhaseCenter();
    }
    virtual const MDirection & phaseCenter() const {
        return This->phaseCenter();
    }

    virtual int polFrame() const {
        return polFrameOK_p ? polFrame_p : This->fillPolFrame();
    }

    virtual Vector<int>& corrType() {
        return corrTypeOK_p ? corrType_p : fillCorrType();
    }
    virtual const Vector<int>& corrType() const {
        return This->corrType();
    }

    virtual Vector<float>& sigma() {
        return sigmaOK_p ? sigma_p : fillSigma();
    }
    virtual const Vector<float>& sigma() const {
        return This->sigma();
    }

    virtual Matrix<float>& sigmaMat() {
        return sigmaMatOK_p ? sigmaMat_p : fillSigmaMat();
    }
    virtual const Matrix<float>& sigmaMat() const {
        return This->sigmaMat();
    }

    virtual int & spectralWindow() {
        return spectralWindowOK_p ? spectralWindow_p : This->fillSpW();
    }
    virtual int spectralWindow() const {
        return spectralWindowOK_p ? spectralWindow_p : This->fillSpW();
    }
    virtual int dataDescriptionId() const {
        return visIter_p->dataDescriptionId();
    }
    virtual Vector<double>& time() {
        return timeOK_p ? time_p : fillTime();
    }
    virtual const Vector<double>& time() const {
        return This->time();
    }

    virtual Vector<double>& timeCentroid() {
        return timeCentroidOK_p ? timeCentroid_p : fillTimeCentroid();
    }
    virtual const Vector<double>& timeCentroid() const {
        return This->timeCentroid();
    }

    virtual Vector<double>& timeInterval() {
        return timeIntervalOK_p ? timeInterval_p : fillTimeInterval();
    }
    virtual const Vector<double>& timeInterval() const {
        return This->timeInterval();
    }

    virtual Vector<double>& exposure() {
        return exposureOK_p ? exposure_p : fillExposure();
    }
    virtual const Vector<double>& exposure() const {
        return This->exposure();
    }

    virtual Vector<RigidVector<double, 3> >& uvw() {
        return uvwOK_p ? uvw_p : filluvw();
    }
    virtual const Vector<RigidVector<double, 3> >& uvw() const {
        return This->uvw();
    }

    virtual Matrix<double>& uvwMat() {
        return uvwMatOK_p ? uvwMat_p : filluvwMat();
    }
    virtual const Matrix<double>& uvwMat() const {
        return This->uvwMat();
    }

    virtual Matrix<CStokesVector>& visibility() {
        return visibilityOK_p ? visibility_p : fillVis(VisibilityIterator::Observed);
    }
    virtual const Matrix<CStokesVector>& visibility() const {
        return This->visibility();
    }

    virtual Matrix<CStokesVector>& modelVisibility() {
        return modelVisibilityOK_p ? modelVisibility_p :
               fillVis(VisibilityIterator::Model);
    }
    virtual const Matrix<CStokesVector>& modelVisibility() const {
        return This->modelVisibility();
    }

    virtual Matrix<CStokesVector>& correctedVisibility() {
        return correctedVisibilityOK_p ? correctedVisibility_p :
               fillVis(VisibilityIterator::Corrected);
    }
    virtual const Matrix<CStokesVector>& correctedVisibility() const {
        return This->correctedVisibility();
    }

    virtual Cube<Complex>& visCube() {
        return visCubeOK_p ? visCube_p : fillVisCube(VisibilityIterator::Observed);
    }
    virtual const Cube<Complex>& visCube() const {
        return This->visCube();
    }

    virtual Cube<Complex>& modelVisCube() {
        return modelVisCubeOK_p ? modelVisCube_p :
               fillVisCube(VisibilityIterator::Model);
    }

    virtual Cube<Complex>& modelVisCube(const bool & matchVisCubeShape) {
        // Avoids call to fillVisCube(VisIter::Model)
        modelVisCubeOK_p = true;
        if (matchVisCubeShape) {
            // shape it in memory like data
            modelVisCube_p.resize(visCube().shape());
            modelVisCube_p = Complex(0.0);
        }
        // ... and return it in the usual way
        return modelVisCube();
    }

    virtual const Cube<Complex>& modelVisCube() const {
        return This->modelVisCube();
    }

    virtual Cube<Complex>& correctedVisCube() {
        return correctedVisCubeOK_p ? correctedVisCube_p :
               fillVisCube(VisibilityIterator::Corrected);
    }
    virtual const Cube<Complex>& correctedVisCube() const {
        return This->correctedVisCube();
    }

    // Return visCube(), modelVisCube(), or correctedVisCube(),
    // according to whichcol.  They throw an exception if whichcol is
    // unsupported, but note the encouraged default.
    // TODO: Optionally return DATA if whichcol is unavailable.
    Cube<Complex>& dataCube(const MS::PredefinedColumns whichcol=MS::DATA);
    const Cube<Complex>& dataCube(const MS::PredefinedColumns
                                  whichcol=MS::DATA) const;

    virtual Cube<float>& floatDataCube() {
        return floatDataCubeOK_p ? floatDataCube_p : fillFloatDataCube();
    }
    virtual const Cube<float>& floatDataCube() const {
        return This->floatDataCube();
    }

    // Returns the weights for each row averaged over the parallel hand correlations.
    virtual Vector<float>& weight() {
        return weightOK_p ? weight_p : fillWeight();
    }
    virtual const Vector<float>& weight() const {
        return This->weight();
    }

    // Returns the nPol_p x curNumRow_p weight matrix.
    virtual Matrix<float>& weightMat() {
        return weightMatOK_p ? weightMat_p : fillWeightMat();
    }
    virtual const Matrix<float>& weightMat() const {
        return This->weightMat();
    }

    // Is a valid WEIGHT_SPECTRUM available?
    virtual bool existsWeightSpectrum() const {
      return visIter_p ? visIter_p->existsWeightSpectrum() : false;
    }

    virtual Cube<float>& weightSpectrum() {
        return weightSpectrumOK_p ? weightSpectrum_p : fillWeightSpectrum();
    }
    virtual const Cube<float>& weightSpectrum() const {
        return This->weightSpectrum();
    }

    virtual Matrix<float>& imagingWeight() {
        return imagingWeightOK_p ? imagingWeight_p : fillImagingWeight();
    }
    virtual const Matrix<float>& imagingWeight() const {
        return This->imagingWeight();
    }

    virtual Cube<float>& weightCube() {
        return weightCube_p;
    }
    //</group>

    //<group>
    // Utility functions to provide coordinate or column ranges of the
    // data in the VisBuffer. Flagging is applied before computing the ranges.
    //
    // Generic accessor to column ranges of integer type, as specified by
    // enumerations defined in class MSCalEnums. Throws an exception
    // if the enum is not for a recognized integer column.
    virtual Vector<int> vecIntRange(const MSCalEnums::colDef & calEnum) const;

    // Antenna id. range (includes both ANTENNA1 and ANTENNA2 columns)
    virtual Vector<int> antIdRange() const;

    // Time range
    virtual bool timeRange(MEpoch & rTime, MVEpoch & rTimeEP, MVEpoch & rInterval) const;

    // Return the row Ids from the original ms. If the ms used is a subset of
    // another ms then rowIds() return the row ids of the original ms.
    virtual Vector<rownr_t>& rowIds();

    virtual const Vector<rownr_t>& rowIds() const {
        return This->rowIds();
    };

    //</group>

    // Frequency average the buffer (visibility() column only)
    virtual void freqAverage();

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
    virtual void chanAveFlagCube(Cube<bool>& flagcube, const int nChanOut,
                         const bool restoreWeightSpectrum = true);

    // Form Stokes parameters from correlations
    //  (these are preliminary versions)
    virtual void formStokes();
    virtual void formStokesWeightandFlag();
    virtual void formStokes(Cube<Complex>& vis);
    virtual void formStokes(Cube<float>& fcube);    // Will throw up if asked to do all 4.

    // Sort/unsort the correlations, if necessary
    //  (Rudimentary handling of non-canonically sorted correlations--use with care!)
    virtual void sortCorr();
    virtual void unSortCorr();

    // Normalize the visCube by the modelVisCube
    //   (and optionally also divide visCube_p by its normalized amp)
    virtual void normalize(const bool & phaseOnly = false);

    // Fill weightMat according to sigma column
    virtual void resetWeightMat();

    // Rotate visibility phase for phase center offsets
    virtual void phaseCenterShift(double dx, double dy);

    // Update coordinate info - useful for copied VisBuffers that need
    // to retain some state for later reference.
    // Presently this fills antenna, array, field and spectralWindow ids, time,
    // frequency and number of rows. 
    // if dirDependent is set to False the expensive direction dependent calculation of parallactic or direction of
    // antenna from pointing table is avoided
    //Add more as needed.
    virtual void updateCoordInfo(const VisBuffer * vb = NULL, const bool dirDependent=true);

    // Set the visibility to a constant, note that this only changes the buffer,
    // no values are written back to tables from here.
    virtual void setVisCube(Complex c);
    virtual void setModelVisCube(Complex c);
    virtual void setCorrectedVisCube(Complex c);

    // Set the visibility, note that this only changes the buffer,
    // no values are written back to tables from here.
    virtual void setVisCube(const Cube<Complex>& vis);
    virtual void setModelVisCube(const Cube<Complex>& vis);
    virtual void setCorrectedVisCube(const Cube<Complex>& vis);

    // Like the above, but for FLOAT_DATA, keeping it as real floats.
    virtual void setFloatDataCube(const Cube<float>& fcube);

    // Set model according to a Stokes vector
    virtual void setModelVisCube(const Vector<float>& stokes);

    // Reference external model visibilities
    virtual void refModelVis(const Matrix<CStokesVector>& mvis);

    // Remove scratch cols data from vb
    virtual void removeScratchCols();

    // Access the current MSColumns object via VisIter
    virtual const MSColumns & msColumns() const {
        return visIter_p->msColumns();
    }

    virtual  int numberAnt () const;



    // Get all selected spectral windows not just the one in the actual buffer
    virtual void allSelectedSpectralWindows(Vector<int>& spws, Vector<int>& nvischan) {
        visIter_p->allSelectedSpectralWindows(spws, nvischan);
    }

    virtual void allSelectedSpectralWindows(Vector<int>& spws, Vector<int>& nvischan) const {
        This->allSelectedSpectralWindows(spws, nvischan);
    }

    // Return the actual msid, useful if using multiple ms to monitor which
    // ms in the  list is being dealt with
    virtual int msId() const {
        This->checkMSId();
        return oldMSId_p;
    }

    //checked if the ms has changed since the last chunk processed
    virtual bool newMS() const {
        This->checkMSId();
        return newMS_p;
    }

    //

protected:

    virtual bool checkMSId();
    virtual void checkVisIter (const char * func, const char * file, int line) const;
    virtual void copyCache (const VisBuffer & other);

private:

    // validate the cache
    virtual void validate();

    template<typename T>
    static void cacheCopyArray (bool & newStatus, bool oldStatus, T & newCache,
                                const T & oldCache) {
        // For copying Array<T> derived objects since the assign operator
        // doesn't work for these.

        newStatus = oldStatus;
        if (newStatus) {
            newCache.assign (oldCache);
        }
    }

    template<typename T>
    static void cacheCopyNormal (bool & newStatus, bool oldStatus, T & newCache, const T & oldCache) {
        // For copying "normal" cache status and values.  Normal means
        // the assign operator works (which it doesn't for classes based on Array<T>)
        newStatus = oldStatus;
        if (newStatus) {
            newCache = oldCache;
        }
    }

    virtual void setAllCacheStatuses (bool status);


    virtual bool nonCanonCorr(); // Are correlations in non-canonical order?

    // Filter index arrays for unique elements
    virtual Vector<int> unique(const Vector<int>& indices) const;

    bool corrSorted_p; // Have correlations been sorted by sortCorr?
    int lastPointTableRow_p;
    int oldMSId_p;
    VisBuffer * This;
    bool twoWayConnection_p;
    ROVisibilityIterator * visIter_p;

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

    virtual Vector<int>& fillAnt1();
    virtual Vector<int>& fillAnt2();
    virtual int & fillArrayId();
    //virtual Matrix<Int>& fillChanAveBounds();
    virtual Vector<int>& fillChannel();
    virtual Vector<SquareMatrix<Complex, 2> >& fillCjones();
    virtual Vector<int>& fillCorrType();
    virtual Vector<MDirection>& fillDirection1();
    virtual Vector<MDirection>& fillDirection2();
    virtual Vector<double>& fillExposure();
    virtual Vector<int>& fillFeed1();
    virtual Vector<float>& fillFeed1_pa();
    virtual Vector<int>& fillFeed2();
    virtual Vector<float>& fillFeed2_pa();
    virtual int & fillFieldId();
    virtual Matrix<bool>& fillFlag();
    virtual Array<bool>& fillFlagCategory();
    virtual Cube<bool>& fillFlagCube();
    virtual Vector<bool> & fillFlagRow();
    virtual Cube<float>& fillFloatDataCube();
    virtual Vector<double>& fillFreq();         // Puts SPECTRAL_WINDOW/CHAN_FREQ in frequency_p.
    virtual Matrix<float>& fillImagingWeight();
    virtual Vector<double>& fillLSRFreq();
    virtual int & fillnChannel();
    virtual int & fillnCorr();
    virtual int & fillnRow();
    virtual Vector<int> & fillObservationId();
    virtual MDirection & fillPhaseCenter();
    virtual int & fillPolFrame();
    virtual Vector<int> & fillProcessorId();
    virtual Vector<int> & fillScan();
    virtual Vector<float>& fillSigma();
    virtual Matrix<float>& fillSigmaMat();
    virtual int & fillSpW();
    virtual Vector<int> & fillStateId();
    virtual Vector<double>& fillTime();
    virtual Vector<double>& fillTimeCentroid();
    virtual Vector<double>& fillTimeInterval();
    virtual Vector<RigidVector<double, 3> >& filluvw();
    virtual Matrix<double>& filluvwMat();
    virtual Matrix<CStokesVector>& fillVis(VisibilityIterator::DataColumn whichOne);
    virtual Cube<Complex>& fillVisCube(VisibilityIterator::DataColumn whichOne);
    virtual Vector<float>& fillWeight();
    virtual Matrix<float>& fillWeightMat();
    virtual Cube<float>& fillWeightSpectrum();

    // Variables to track validity of cache (alphabetical order)

    bool antenna1OK_p;
    bool antenna2OK_p;
    bool arrayIdOK_p;
    bool channelOK_p;
    bool cjonesOK_p;
    bool correctedVisCubeOK_p;
    bool correctedVisibilityOK_p;
    bool corrTypeOK_p;
    bool direction1OK_p;
    bool direction2OK_p;
    bool exposureOK_p;
    bool feed1_paOK_p;
    bool feed1OK_p;
    bool feed2_paOK_p;
    bool feed2OK_p;
    bool fieldIdOK_p;
    bool flagCategoryOK_p;
    bool flagCubeOK_p;
    bool flagOK_p;
    bool flagRowOK_p;
    bool floatDataCubeOK_p;
    bool frequencyOK_p;
    bool imagingWeightOK_p;
    bool lsrFrequencyOK_p;
    bool modelVisCubeOK_p;
    bool modelVisibilityOK_p;
    bool msOK_p;
    bool nChannelOK_p;
    bool nCorrOK_p;
    bool newMS_p;
    bool nRowOK_p;
    bool observationIdOK_p;
    bool phaseCenterOK_p;
    bool polFrameOK_p;
    bool processorIdOK_p;
    bool rowIdsOK_p;
    bool scanOK_p;
    bool sigmaMatOK_p;
    bool sigmaOK_p;
    bool spectralWindowOK_p;
    bool stateIdOK_p;
    bool timeCentroidOK_p;
    bool timeIntervalOK_p;
    bool timeOK_p;
    bool uvwMatOK_p;
    bool uvwOK_p;
    bool visCubeOK_p;
    bool visibilityOK_p;
    bool weightMatOK_p;
    bool weightOK_p;
    bool weightSpectrumOK_p;

    // Cached values (alphabetical order)

    Vector<int> antenna1_p;
    Vector<int> antenna2_p;
    int arrayId_p;
    Matrix<int> chanAveBounds_p;
    Vector<int> channel_p;
    Vector<SquareMatrix<Complex, 2> > cjones_p;
    Cube<Complex> correctedVisCube_p;
    Matrix<CStokesVector> correctedVisibility_p;
    Vector<int> corrType_p;
    Vector<MDirection> direction1_p; //where the first antenna/feed is pointed to
    Vector<MDirection> direction2_p; //where the second antenna/feed is pointed to
    Vector<double> exposure_p;
    Vector<int> feed1_p;
    Vector<float> feed1_pa_p;
    Vector<int> feed2_p;
    Vector<float> feed2_pa_p;
    int fieldId_p;
    Matrix<bool> flag_p;
    Array<bool> flagCategory_p;
    Cube<bool> flagCube_p;
    Vector<bool> flagRow_p;
    Cube<float> floatDataCube_p;
    Vector<double> frequency_p;
    Matrix<float> imagingWeight_p;
    Vector<double> lsrFrequency_p;
    Cube<Complex> modelVisCube_p;
    Matrix<CStokesVector> modelVisibility_p;
    int nChannel_p;
    int nCorr_p;
    int nRow_p;
    Vector<int> observationId_p;
    MDirection phaseCenter_p;
    int polFrame_p;
    Vector<int> processorId_p;
    Vector<rownr_t> rowIds_p;
    Vector<int> scan_p;
    Vector<float> sigma_p;
    Matrix<float> sigmaMat_p;
    int spectralWindow_p;
    Vector<int> stateId_p;
    Vector<double> time_p;
    Vector<double> timeCentroid_p;
    Vector<double> timeInterval_p;
    Vector<RigidVector<double, 3> > uvw_p;
    Matrix<double> uvwMat_p;
    Cube<Complex> visCube_p;
    Matrix<CStokesVector> visibility_p;
    Vector<float> weight_p;
    Cube<float> weightCube_p;
    Matrix<float> weightMat_p;
    Cube<float> weightSpectrum_p;
};


} //# NAMESPACE CASACORE - END

#ifndef AIPS_NO_TEMPLATE_SRC
#include <msvis/MSVis/VisBuffer.tcc>
#endif //# AIPS_NO_TEMPLATE_SRC

#endif

