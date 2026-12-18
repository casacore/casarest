/*
 * VisibilityBufferAsync.h
 *
 *  Created on: Nov 3, 2010
 *      Author: jjacobs
 */

#ifndef VISIBILITYBUFFERASYNC_H_
#define VISIBILITYBUFFERASYNC_H_

#include <msvis/MSVis/VisBuffer.h>

namespace casacore {

class ROVisibilityIteratorAsync;

class VisBufferAsync : public VisBuffer {

    friend class ROVisibilityIteratorAsync;
    friend class VisBufferAsyncWrapper;
    friend class VisBufferAutoPtr;
    friend class VLAT;
    friend class VlaDatum;

public:

    //VisBufferAsync (const VisBuffer& vb);

    ~VisBufferAsync ();

    VisBufferAsync & operator= (const VisBufferAsync & other);

    virtual void allSelectedSpectralWindows(Vector<int>& spws, Vector<int>& nvischan);
    virtual VisBufferAsync & assign (const VisBuffer & vb, bool copy);
    virtual Vector<MDirection> azel(double time) const;
    virtual MDirection azel0(double time) const;
    virtual int dataDescriptionId() const;
    virtual void detachFromVisIter ();
    virtual Vector<float> feed_pa(double time) const;
    virtual double hourang(double time) const;
    virtual void invalidate (); // This one is booby-trapped right now
    virtual void invalidateAsync (); // Use this one in async code
    virtual Vector<double> & lsrFrequency ();
    virtual const Vector<double> & lsrFrequency () const;
    virtual void lsrFrequency(const int& spw, Vector<double>& freq, bool& convert) const;
    virtual const MSColumns& msColumns() const;
    int msId () const;
    bool newMS() const;
    int numberAnt () const;
    int numberCoh () const;
    virtual Vector<float> parang(double time) const;
    virtual float parang0(double time) const;
    virtual Vector<rownr_t>& rowIds(){throw(AipsError("rowIds() not implemented for VBA."));}
    virtual const Vector<rownr_t>& rowIds() const {throw(AipsError("rowIds() const not implemented for VBA."));}
    virtual void setCorrectedVisCube(Complex c);
    virtual void setCorrectedVisCube (const Cube<Complex> & vis);
    virtual void setModelVisCube(Complex c);
    virtual void setModelVisCube (const Cube<Complex> & vis);
    virtual void setModelVisCube (const Vector<float> & stokes);
    virtual void setVisCube(Complex c);
    virtual void setVisCube (const Cube<Complex>& vis);

    //static VisBuffer * create (const VisBuffer & other);
//    static VisBuffer * create (ROVisibilityIterator & iter);
//    static VisBuffer * create (ROVisibilityIterator * iter);

protected:

    // The constructors are not public because creation should be performed
    // by a factory object (e.g., VisBufferAutoPtr).  The use of a factory
    // makes it possible to fine tune at run time whether a VisBuffer or a
    // VisBufferAsync is created.

    VisBufferAsync ();
    VisBufferAsync (const VisBufferAsync & other);
    VisBufferAsync (ROVisibilityIteratorAsync & iter);

    void attachToVisIter(ROVisibilityIterator & iter);
    void checkVisIter (const char * func, const char * file, int line) const;
    void clear ();
    void construct ();
    virtual void copyAsyncValues (const VisBufferAsync & other);
    virtual void copyCache (const VisBuffer & other);
    template<typename T> void copyVector (const Vector<T> & from, Vector<T> & to);
    void fillFrom (const VisBufferAsync & other);
    Vector<MDirection>& fillDirection1();
    Vector<MDirection>& fillDirection2();
    MDirection & fillPhaseCenter();
    void setDataDescriptionId (int id);
    void setFilling (bool isFilling);
    void setLsrInfo (const Block<int> & channelStart,
                     const Block<int> & channelWidth,
                     const Block<int> & channelIncrement,
                     const Block<int> & channelGroupNumber,
                     const ArrayColumn <double> * chanFreqs,
                     const ScalarColumn<int> * obsMFreqTypes,
                     const MPosition & observatoryPositon,
                     const MDirection & phaseCenter,
                     bool velocitySelection);
    void setMeasurementSet (const MeasurementSet & ms);
    void setMeasurementSetId (int id, bool isNew);
    void setMEpoch (const MEpoch & mEpoch);
    void setMSD (const MSDerivedValues & msd);
    void setNAntennas (int);
    void setNCoh (int);
    void setReceptor0Angle (const Vector<float> & receptor0Angle);
    void setRowIds (const Vector<rownr_t> & rowIds);
    void setSelectedNVisibilityChannels (const Vector<int> & nVisibilityChannels);
    void setSelectedSpectralWindows (const Vector<int> & spectralWindows);
    void setTopoFreqs (const Vector<double> & lsrFreq, const Vector<double> & selFreq_p);
    void setVisibilityShape (const IPosition & pvisibilityShape);
    void updateCoordInfo (const VisBuffer *, const bool dirDependent=true);

    static MDirection unsharedCopyDirection (const MDirection & direction);
    static void unsharedCopyDirectionVector (Vector<MDirection> & direction);
    static MEpoch unsharedCopyEpoch (const MEpoch & mEpoch);
    static MPosition unsharedCopyPosition (const MPosition & position);

private:

    const ArrayColumn <double> *   chanFreqs_p;  // [use]
    Block<int>                     channelGroupNumber_p;
    Block<int>                     channelIncrement_p;
    Block<int>                     channelStart_p;
    Block<int>                     channelWidth_p;
    int                            dataDescriptionId_p;
    bool                           isFilling_p;
    MEpoch                         mEpoch_p;
    const MeasurementSet *         measurementSet_p;  // [use]
    mutable MSColumns *            msColumns_p; // [own]
    MSDerivedValues *              msd_p; // [own]
    int                            msID_p;
    int                            nAntennas_p;
    int                            nCoh_p;
    const ScalarColumn<int> *      obsMFreqTypes_p; // [use]
    MPosition                      observatoryPosition_p;
    Vector<float>                  receptor0Angle_p;
    Vector<double>                 selFreq_p;
    Vector<int>                    selectedNVisibilityChannels_p;
    Vector<int>                    selectedSpectralWindows_p;
    bool                           velSelection_p;
    IPosition                      visibilityShape_p;
};

class VisBufferAutoPtr {

public:

    VisBufferAutoPtr ();
    VisBufferAutoPtr (VisBufferAutoPtr & other);
    explicit VisBufferAutoPtr (VisBuffer &);
    explicit VisBufferAutoPtr (VisBuffer *);
    explicit VisBufferAutoPtr (ROVisibilityIterator * rovi);
    explicit VisBufferAutoPtr (ROVisibilityIterator & rovi);
    ~VisBufferAutoPtr ();

    VisBufferAutoPtr & operator= (VisBufferAutoPtr & other);
    VisBuffer & operator* () const;
    VisBuffer * operator-> () const;

    VisBuffer * get () const;
    VisBuffer * release ();
    void set (VisBuffer &);
    void set (VisBuffer *);
    void set (ROVisibilityIterator * rovi);
    void set (ROVisibilityIterator & rovi);

protected:

    void construct (ROVisibilityIterator * rovi, bool attachVi);
    void constructVb (VisBuffer * rovi);

private:

    VisBuffer * visBuffer_p;

};

template<typename T>
void VisBufferAsync::copyVector (const Vector<T> & from, Vector<T> & to)
{
    // Make an independent copy of the vector.
    // N.B.: the independence is only at the top Vector level
    //       so any deep dependence is not undone

    Vector<T> tmp = from;
    to = tmp.copy();
}


} // end namespace casa


#endif /* VISIBILITYBUFFERASYNC_H_ */
