/*
 * VisibilityIteratorAsync.h
 *
 *  Created on: Nov 1, 2010
 *      Author: jjacobs
 */

#if ! defined (VisibilityIteratorAsync_H_)
#define VisibilityIteratorAsync_H_

#include <set>
#include <string>
using std::set;

#include "VisibilityIterator.h"
#include "UtilJ.h"


#define NotImplementedROVIA throw utilj::AipsErrorTrace (std::string ("Method not legal in ROVIA: ") + __PRETTY_FUNCTION__, __FILE__, __LINE__)

namespace casacore {


class VisBufferAsync;
class VisBufferAsyncWrapper;
class ROVisibilityIteratorAsyncImpl;
class VlaDatum;

namespace asyncio {


typedef enum   {Ant1,
                Ant2,
                ArrayId,
                Channel,
                Cjones,
                CorrType,
                Corrected,
                CorrectedCube,
                Direction1,
                Direction2,
                Exposure,
                Feed1,
                Feed1_pa,
                Feed2,
                Feed2_pa,
                FieldId,
                Flag,
                FlagCategory,
                FlagCube,
                FlagRow,
                Freq,
                ImagingWeight,
                LSRFreq,
                Model,
                ModelCube,
                NChannel,
                NCorr,
                NRow,
                ObservationId,
                Observed,
                ObservedCube,
                PhaseCenter,
                PolFrame,
                ProcessorId,
                Scan,
                Sigma,
                SigmaMat,
                SpW,
                StateId,
                Time,
                TimeCentroid,
                TimeInterval,
                Weight,
                WeightMat,
                WeightSpectrum,
                Uvw,
                UvwMat,
                N_PrefetchColumnIds // must be last
            } PrefetchColumnIds;

class PrefetchColumns : public std::set<PrefetchColumnIds>  {};


} // end namespace asyncio


class ROVisibilityIteratorAsync : public ROVisibilityIterator {
    // This needs to be changed back to ROVisibilityIterator at some point
    // after feasibility testing

public:



    typedef casacore::asyncio::PrefetchColumns PrefetchColumns;

    // ROVisibilityIteratorAsync ();

    static ROVisibilityIterator *
    create (const MeasurementSet & ms,
            const PrefetchColumns & prefetchColumns,
            const Block<int> & sortColumns,
            double timeInterval=0,
            int nReadAheadBuffers = -1);

    static ROVisibilityIterator *
    create (const MeasurementSet & ms,
            const PrefetchColumns & prefetchColumns,
            const Block<int> & sortColumns,
            const bool addDefaultSortCols,
            double timeInterval=0,
            int nReadAheadBuffers = -1);

    static ROVisibilityIterator *
    create (const Block<MeasurementSet> & mss,
            const PrefetchColumns & prefetchColumns,
            const Block<int> & sortColumns,
            double timeInterval=0,
            int nReadAheadBuffers = -1);

    static ROVisibilityIterator *
    create (const Block<MeasurementSet> & mss,
            const PrefetchColumns & prefetchColumns,
            const Block<int> & sortColumns,
            const bool addDefaultSortCols,
            double timeInterval=0,
            int nReadAheadBuffers = -1);

    static ROVisibilityIterator *
    create (const ROVisibilityIterator &,
            const PrefetchColumns & prefetchColumns,
            int nReadAheadBuffers = -1);

    ~ROVisibilityIteratorAsync ();

    ROVisibilityIteratorAsync & operator++ ();
    ROVisibilityIteratorAsync & operator++ (int);

    void attachVisBuffer (VisBuffer & vb);
    void detachVisBuffer (VisBuffer & vb);
    void getChannelSelection(Block< Vector<int> >& ,
                             Block< Vector<int> >& ,
                             Block< Vector<int> >& ,
                             Block< Vector<int> >& ,
                             Block< Vector<int> >& );
    PrefetchColumns getPrefetchColumns () const;
    VisBuffer * getVisBuffer ();


//    Int getDataDescriptionId () const;
//    const MeasurementSet & getMeasurementSet();
//    const Int getMeasurementSetId ();
//    Int getNAntennas () const;
//    MEpoch getMEpoch () const;
//    Vector<Float> getReceptor0Angle ();

    void linkWithRovi (ROVisibilityIterator * rovi);
    bool more () const;
    bool moreChunks () const;
    ROVisibilityIteratorAsync & nextChunk ();
    void origin ();
    void originChunks ();

    void setPrefetchColumns (const PrefetchColumns & prefetchColumns);

    ROVisibilityIterator& selectChannel(int nGroup=1,
                                        int start=0,
                                        int width=0,
                                        int increment=1,
                                        int spectralWindow=-1);

    ROVisibilityIterator& selectChannel(Block< Vector<int> >& blockNGroup,
                                        Block< Vector<int> >& blockStart,
                                        Block< Vector<int> >& blockWidth,
                                        Block< Vector<int> >& blockIncr,
                                        Block< Vector<int> >& blockSpw);


    ROVisibilityIterator&
    selectVelocity(int ,
                   const MVRadialVelocity& ,
                   const MVRadialVelocity& ,
                   MRadialVelocity::Types ,
                   MDoppler::Types , bool );
    void setInterval(double timeInterval);
    void setRowBlocking(int nRow);


    //

    // These functions generate a list of the IDs (from PrefetchColumnIDs enum)
    // of the columns to prefetch.  For the variable arg calls, terminate with a
    // -1.

    static int getDefaultNBuffers ();
    static std::string getAipsRcBase();
    static bool isAsynchronousIoEnabled ();
    static PrefetchColumns prefetchColumnsAll ();
    static PrefetchColumns prefetchAllColumnsExcept (int firstColumnId, ...);
    static PrefetchColumns prefetchColumns (int firstColumnId, ...);

    // The functions below make no sense (at first glance) for asynchronous operation and are implemented
    // to throw an AipsError if called.  ROVIA is designed to have all the data accessed through the
    // associated VisBufferAsync.  Any method which tries to access data through the ROVIA makes no
    // sense.  Also anything that tries to change the characteristics of underlying ROVI is not currently
    // permitted.  During integration some methods may be found to be more important to the use of ROVIA
    // and a way may be found to implement them in ROVIA.

    bool allBeamOffsetsZero() const { NotImplementedROVIA; }
    void allSelectedSpectralWindows(Vector<int>& , Vector<int>& ) { NotImplementedROVIA; }
    Vector<int>& antenna1(Vector<int>& ) const { NotImplementedROVIA; }
    Vector<int>& antenna2(Vector<int>& ) const { NotImplementedROVIA; }
    const Vector<std::string>& antennaMounts() const { NotImplementedROVIA; }
    Vector<MDirection> azel(double ) const { NotImplementedROVIA; }
    MDirection azel0(double ) const { NotImplementedROVIA; }
    Vector<int>& channel(Vector<int>& ) const { NotImplementedROVIA; }
    int channelGroupSize() const { NotImplementedROVIA; }
    int channelIndex() const { NotImplementedROVIA; }
    Vector<SquareMatrix<Complex,2> >& CJones(Vector<SquareMatrix<Complex,2> >& ) const { NotImplementedROVIA; }
    Vector<int>& corrType(Vector<int>& ) const { NotImplementedROVIA; }
    int dataDescriptionId() const { NotImplementedROVIA; }
    bool existsWeightSpectrum() const { NotImplementedROVIA; }
    Vector<double>& exposure(Vector<double>& /*expo*/) const { NotImplementedROVIA; }
    Vector<int>& feed1(Vector<int>& ) const { NotImplementedROVIA; }
    Vector<int>& feed2(Vector<int>& ) const { NotImplementedROVIA; }
    Vector<float> feed_pa(double ) const { NotImplementedROVIA; }
    int fieldId() const { NotImplementedROVIA; }
    Array<bool>& flagCategory(Array<bool>& /*flagCategories*/) const { NotImplementedROVIA; }
    Cube<float>& floatData(Cube<float>& /*fcube*/) const { NotImplementedROVIA; }
    void getFloatDataColumn (Cube<float>& /*data*/) const { NotImplementedROVIA; }
    void getFloatDataColumn(const Slicer& /*slicer*/, Cube<float>& /*data*/) const { NotImplementedROVIA; }
    void getInterpolatedFloatDataFlagWeight() const { NotImplementedROVIA; }
    void getInterpolatedVisFlagWeight(DataColumn /*whichOne*/) const { NotImplementedROVIA; }
    int arrayId() const { NotImplementedROVIA; }
    std::string fieldName() const { NotImplementedROVIA; }
    std::string sourceName() const { NotImplementedROVIA; }
    Cube<bool>& flag(Cube<bool>& ) const { NotImplementedROVIA; }
    Matrix<bool>& flag(Matrix<bool>& ) const { NotImplementedROVIA; }
    Vector<bool>& flagRow(Vector<bool>& ) const { NotImplementedROVIA; }
    Vector<double>& frequency(Vector<double>& ) const { NotImplementedROVIA; }
    const Cube<RigidVector<double, 2> >& getBeamOffsets() const { NotImplementedROVIA; }
    int getDataDescriptionId () const { NotImplementedROVIA; }
    MEpoch getMEpoch () const { NotImplementedROVIA; }
    const MeasurementSet & getMeasurementSet() const { NotImplementedROVIA; }
    int getMeasurementSetId() const { NotImplementedROVIA; }
    int getNAntennas () const { NotImplementedROVIA; }
    Vector<float> getReceptor0Angle () { NotImplementedROVIA; }
    Vector<unsigned int> getRowIds () const { NotImplementedROVIA; }
    double hourang(double ) const { NotImplementedROVIA; }
    Vector<double>& lsrFrequency(Vector<double>& ) const { NotImplementedROVIA; }
    void lsrFrequency(const int& , Vector<double>& , bool& ) { NotImplementedROVIA; }
    const MeasurementSet& ms() const  { NotImplementedROVIA; }
    const MSColumns& msColumns() const { NotImplementedROVIA; }
    int msId() const  { NotImplementedROVIA; }
    int nCorr() const { NotImplementedROVIA; }
    int nRow() const { NotImplementedROVIA; }
    int nRowChunk() const { NotImplementedROVIA; }
    int nSubInterval() const { NotImplementedROVIA; }
    bool newArrayId() const { NotImplementedROVIA; }
    bool newFieldId() const { NotImplementedROVIA; }
    bool newMS() const   { return msIter_p.more();}
    bool newSpectralWindow() const { NotImplementedROVIA; }
    int numberCoh() { NotImplementedROVIA; }
    int numberDDId() { NotImplementedROVIA; }
    int numberPol() { NotImplementedROVIA; }
    int numberSpw() { NotImplementedROVIA; }
    Vector<int>& observationId(Vector<int>& /*obsIDs*/) const { NotImplementedROVIA; }
    Vector<float> parang(double ) const { NotImplementedROVIA; }
    const float& parang0(double ) const { NotImplementedROVIA; }
    const MDirection& phaseCenter() const { NotImplementedROVIA; }
    int polFrame() const  { NotImplementedROVIA; }
    Vector<int>& processorId(Vector<int>& /*procIDs*/) const { NotImplementedROVIA; }
    int polarizationId() const { NotImplementedROVIA; }
    const Cube<double>& receptorAngles() const { NotImplementedROVIA; }
    Vector<unsigned int>& rowIds(Vector<unsigned int>& ) const { NotImplementedROVIA; }
    Vector<int>& scan(Vector<int>& ) const { NotImplementedROVIA; }
    Vector<float>& sigma(Vector<float>& ) const { NotImplementedROVIA; }
    Matrix<float>& sigmaMat(Matrix<float>& ) const { NotImplementedROVIA; }
    void slurp() const { NotImplementedROVIA; }
    int spectralWindow() const { NotImplementedROVIA; }
    Vector<int>& stateId(Vector<int>& /*stateIds*/) const { NotImplementedROVIA; }
    Vector<double>& time(Vector<double>& ) const { NotImplementedROVIA; }
    Vector<double>& timeCentroid(Vector<double>& /*t*/) const { NotImplementedROVIA; }
    Vector<double>& timeInterval(Vector<double>& ) const { NotImplementedROVIA; }
    Vector<RigidVector<double,3> >& uvw(Vector<RigidVector<double,3> >& ) const { NotImplementedROVIA; }
    Matrix<double>& uvwMat(Matrix<double>& ) const { NotImplementedROVIA; }
    ROVisibilityIterator& velInterpolation(const std::string& ) { NotImplementedROVIA; }
    Cube<Complex>& visibility(Cube<Complex>& , DataColumn ) const { NotImplementedROVIA; }
    Matrix<CStokesVector>& visibility(Matrix<CStokesVector>& , DataColumn ) const { NotImplementedROVIA; }
    IPosition visibilityShape() const { NotImplementedROVIA; }
    Vector<float>& weight(Vector<float>& ) const { NotImplementedROVIA; }
    Matrix<float>& weightMat(Matrix<float>& ) const { NotImplementedROVIA; }
    Cube<float>& weightSpectrum(Cube<float>& ) const { NotImplementedROVIA; }

    static std::string prefetchColumnName (int id); // for debug only

protected:

    // Use the factory method "create" instead of calling the constructor
    // directly.  This allows disabling the feature.

    ROVisibilityIteratorAsync (const MeasurementSet & ms,
                               const PrefetchColumns & prefetchColumns,
                               const Block<int> & sortColumns,
                               double timeInterval=0,
                               int nReadAheadBuffers = 2);
    ROVisibilityIteratorAsync (const MeasurementSet & ms,
                               const PrefetchColumns & prefetchColumns,
                               const Block<int> & sortColumns,
                               const bool addDefaultSortCols,
                               double timeInterval=0,
                               int nReadAheadBuffers = 2);

    // Same as previous constructor, but with multiple MSs to iterate over.

    ROVisibilityIteratorAsync (const Block<MeasurementSet> & mss,
                               const PrefetchColumns & prefetchColumns,
                               const Block<int> & sortColumns,
                               double timeInterval=0,
                               int nReadAheadBuffers = 2);
    ROVisibilityIteratorAsync (const Block<MeasurementSet> & mss,
                               const PrefetchColumns & prefetchColumns,
                               const Block<int> & sortColumns,
                               const bool addDefaultSortCols,
                               double timeInterval=0,
                               int nReadAheadBuffers = 2);

    ROVisibilityIteratorAsync (const ROVisibilityIterator & rovi,
                               const PrefetchColumns & prefetchColumns,
                               int nReadAheadBuffers = -1);

    void advance ();
    void construct (const PrefetchColumns & prefetchColumns, int nReadAheadBuffers);
    void fillVisBuffer();
    void readComplete ();
    void saveMss (const Block<MeasurementSet> & mss);
    void saveMss (const MeasurementSet & ms);
    void startVlat ();

private:

    int chunkNumber_p;
    ROVisibilityIteratorAsyncImpl * impl_p;
    ROVisibilityIterator * linkedVisibilityIterator_p; // [use]
    PrefetchColumns prefetchColumns_p;
    int subChunkNumber_p;
    VisBufferAsync * visBufferAsync_p;
    std::stack<VisBufferAsyncWrapper *> vbaWrapperStack_p;

    void dumpPrefetchColumns () const;

    ROVisibilityIteratorAsync (const ROVisibilityIteratorAsync & MSI);
    ROVisibilityIteratorAsync & operator=(const ROVisibilityIteratorAsync &MSI);

};

namespace asyncio {

class ChannelSelection {

public:

    ChannelSelection () {}

    ChannelSelection (const Block< Vector<int> > & blockNGroup,
                      const Block< Vector<int> > & blockStart,
                      const Block< Vector<int> > & blockWidth,
                      const Block< Vector<int> > & blockIncr,
                      const Block< Vector<int> > & blockSpw);

    ChannelSelection (const ChannelSelection & other);
    ChannelSelection & operator= (const ChannelSelection & other);


    void
    get (Block< Vector<int> > & blockNGroup,
         Block< Vector<int> > & blockStart,
         Block< Vector<int> > & blockWidth,
         Block< Vector<int> > & blockIncr,
         Block< Vector<int> > & blockSpw) const;

private:

    Block< Vector<int> > blockNGroup_p;
    Block< Vector<int> > blockStart_p;
    Block< Vector<int> > blockWidth_p;
    Block< Vector<int> > blockIncr_p;
    Block< Vector<int> > blockSpw_p;
};


class RoviaModifier {
public:

    friend std::ostream & operator<< (std::ostream & o, const RoviaModifier & m);

    virtual ~RoviaModifier () {}
    virtual void apply (ROVisibilityIterator *) const = 0;

private:

    virtual void print (std::ostream & o) const = 0;

};

class SelectChannelModifier : public RoviaModifier {

public:

    SelectChannelModifier (int nGroup, int start, int width, int increment, int spectralWindow);
    SelectChannelModifier (const Block< Vector<int> > & blockNGroup,
                           const Block< Vector<int> > & blockStart,
                           const Block< Vector<int> > & blockWidth,
                           const Block< Vector<int> > & blockIncr,
                           const Block< Vector<int> > & blockSpw);

    void apply (ROVisibilityIterator *) const;

private:

    bool channelBlocks_p;
    ChannelSelection channelSelection_p;
    int increment_p;
    int nGroup_p;
    int spectralWindow_p;
    int start_p;
    int width_p;

    void print (std::ostream & o) const;
    std::string toCsv (const Block< Vector<int> > & bv) const;
    std::string toCsv (const Vector<int> & v) const;

};

class SetIntervalModifier : public RoviaModifier {

public:

    SetIntervalModifier  (double timeInterval);
    void apply (ROVisibilityIterator *) const;

private:

    double timeInterval_p;

    void print (std::ostream & o) const;
};


class SetRowBlockingModifier : public RoviaModifier {

public:

    SetRowBlockingModifier (int nRows);
    void apply (ROVisibilityIterator *) const;

private:

    int nRows_p;
    int nGroup_p;
    int spectralWindow_p;
    int start_p;
    int width_p;

    void print (std::ostream & o) const;
};

class RoviaModifiers {

public:

    ~RoviaModifiers ();

    void add (RoviaModifier *);
    void apply (ROVisibilityIterator *);
    void clear ();
    void transfer (RoviaModifiers & other);

private:

    typedef vector<RoviaModifier *> Data;
    Data data_p;

};

class SelectVelocityModifier : public RoviaModifier {

public:

    SelectVelocityModifier (int nChan, const MVRadialVelocity& vStart, const MVRadialVelocity& vInc,
                            MRadialVelocity::Types rvType, MDoppler::Types dType, bool precise);
    void apply (ROVisibilityIterator *) const;

private:

    MDoppler::Types dType_p;
    int nChan_p;
    bool precise_p;
    MRadialVelocity::Types rvType_p;
    MVRadialVelocity vInc_p;
    MVRadialVelocity vStart_p;

    virtual void print (std::ostream & o) const;

};

} // end namespace asyncio

typedef ROVisibilityIteratorAsync ROVIA;

} // end namespace casa

#endif // ROVisibilityIteratorAsync
