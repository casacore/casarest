#include "VisBufferAsyncWrapper.h"

#include "AsynchronousTools.h"
using namespace casacore::async;

#include "UtilJ.h"
using namespace casacore::utilj;
#include "VisibilityIteratorAsync.h"
#include "VLAT.h"

#define CheckWrap() \
        if (wrappedVba_p == NULL){\
            Throw ("VisBufferAsyncWrapper: No attached VBA");\
        }

#define Log(level, ...) \
    {if (VlaData::loggingInitialized_p && level <= VlaData::logLevel_p) \
         Logger::get()->log (__VA_ARGS__);};

namespace casacore { //# NAMESPACE CASACORE - BEGIN

VisBufferAsyncWrapper::VisBufferAsyncWrapper ()
 : wrappedVba_p (NULL),
   wrappedVisIterAsync_p (NULL)
{}

VisBufferAsyncWrapper::VisBufferAsyncWrapper (ROVisibilityIteratorAsync & iter)
 : wrappedVba_p (NULL)
{
    attachToVisIterAsync (iter);
}

VisBufferAsyncWrapper::VisBufferAsyncWrapper (const VisBufferAsync & other)
 : wrappedVba_p (NULL),
   wrappedVisIterAsync_p (NULL)
{
    wrappedVba_p = new VisBufferAsync (other);
}

VisBufferAsyncWrapper::~VisBufferAsyncWrapper ()
{
    if (wrappedVisIterAsync_p != NULL){
        detachFromVisIter();
    }

    delete wrappedVba_p;
}

VisBufferAsyncWrapper &
VisBufferAsyncWrapper::operator= (const VisBufferAsyncWrapper & other)
{
    if (this != & other){

        assign (other, true);
    }

    return * this;
}

VisBufferAsyncWrapper &
VisBufferAsyncWrapper::assign (const VisBuffer & vb, bool copy)
{
    // existing?

    if (wrappedVisIterAsync_p != NULL){
        detachFromVisIter ();
    }

    if (wrappedVba_p == NULL){
        wrappedVba_p = new VisBufferAsync ();
    }

    wrappedVba_p->assign (vb, copy);

    return * this;
}

VisBufferAsyncWrapper &
VisBufferAsyncWrapper::operator-= (const VisBuffer & vb)
{
    CheckWrap ();
    wrappedVba_p->operator-= (vb);

    return * this;
}

void
VisBufferAsyncWrapper::allSelectedSpectralWindows (Vector<int>& spws, Vector<int>& nvischan)
{
  CheckWrap ();
  wrappedVba_p->allSelectedSpectralWindows (spws, nvischan);
}

void
VisBufferAsyncWrapper::allSelectedSpectralWindows (Vector<int>& spws, Vector<int>& nvischan) const
{
  CheckWrap ();
  wrappedVba_p->allSelectedSpectralWindows (spws, nvischan);
}

Vector<int>
VisBufferAsyncWrapper::antIdRange () const
{
  CheckWrap ();
  return wrappedVba_p->antIdRange ();
}

Vector<int>&
VisBufferAsyncWrapper::antenna1 ()
{
  CheckWrap ();
  return wrappedVba_p->antenna1 ();
}

const Vector<int>&
VisBufferAsyncWrapper::antenna1 () const
{
  CheckWrap ();
  return wrappedVba_p->antenna1 ();
}

Vector<int>&
VisBufferAsyncWrapper::antenna2 ()
{
  CheckWrap ();
  return wrappedVba_p->antenna2 ();
}

const Vector<int>&
VisBufferAsyncWrapper::antenna2 () const
{
  CheckWrap ();
  return wrappedVba_p->antenna2 ();
}

int
VisBufferAsyncWrapper::arrayId () const
{
  CheckWrap ();
  return wrappedVba_p->arrayId ();
}

void
VisBufferAsyncWrapper::attachToVisIter (ROVisibilityIterator & iter)
{
    ROVisibilityIteratorAsync * rovia = dynamic_cast<ROVisibilityIteratorAsync *> (& iter);

    ThrowIf (rovia == NULL, "Attempt to attach VisBufferAsyncWraper to synchronous ROVisibilityIterator");

    attachToVisIterAsync (* rovia);
}

void
VisBufferAsyncWrapper::attachToVisIterAsync (ROVisibilityIteratorAsync & iter)
{
    Log (2, "VBAW::attachToVisIterAsync this=%08x, iter=%08x\n", this, & iter);

    iter.attachVisBuffer (*this);
    wrappedVisIterAsync_p = & iter;
}


Vector<MDirection>
VisBufferAsyncWrapper::azel (double time) const
{
  CheckWrap ();
  return wrappedVba_p->azel (time);
}

MDirection
VisBufferAsyncWrapper::azel0 (double time) const
{
  CheckWrap ();
  return wrappedVba_p->azel0 (time);
}

Vector<double>&
VisBufferAsyncWrapper::azel0Vec (double time, Vector<double>& azelVec) const
{
  CheckWrap ();
  return wrappedVba_p->azel0Vec (time, azelVec);
}

Matrix<double>&
VisBufferAsyncWrapper::azelMat (double time, Matrix<double>& azelMat) const
{
  CheckWrap ();
  return wrappedVba_p->azelMat (time, azelMat);
}

template<class T> void
VisBufferAsyncWrapper::chanAccCube (Cube<T>& data, int nChanOut)
{
  CheckWrap ();
  return wrappedVba_p->chanAccCube (data, nChanOut);
}

void
VisBufferAsyncWrapper::chanAveFlagCube (Cube<bool>& flagcube, const int nChanOut,
                                        const bool restoreWeightSpectrum)
{
  CheckWrap ();
  wrappedVba_p->chanAveFlagCube (flagcube, nChanOut, restoreWeightSpectrum);
}

//template<class T>
//void chanAveVisCube (Cube<T>& data, Int nChanOut)
//{
//  CheckWrap ();
//  wrappedVba_p->chanAveVisCube (Cube<T>& data, Int nChanOut);
//}

Vector<int>&
VisBufferAsyncWrapper::channel ()
{
  CheckWrap ();
  return wrappedVba_p->channel ();
}

const Vector<int>&
VisBufferAsyncWrapper::channel () const
{
  CheckWrap ();
  return wrappedVba_p->channel ();
}

void
VisBufferAsyncWrapper::channelAve (const Matrix<int>& chanavebounds)
{
  CheckWrap ();
  wrappedVba_p->channelAve (chanavebounds);
}

bool
VisBufferAsyncWrapper::checkMSId ()
{
  CheckWrap ();
  return wrappedVba_p->checkMSId ();
}

void
VisBufferAsyncWrapper::checkVisIter (const char * func, const char * file, int line) const
{
  CheckWrap ();
  wrappedVba_p->checkVisIter (func, file, line);
}

Vector<SquareMatrix<Complex, 2> >&
VisBufferAsyncWrapper::CJones ()
{
  CheckWrap ();
  return wrappedVba_p->CJones ();
}

const Vector<SquareMatrix<Complex, 2> >&
VisBufferAsyncWrapper::CJones () const
{
  CheckWrap ();
  return wrappedVba_p->CJones ();
}

void
VisBufferAsyncWrapper::copyCache (const VisBuffer & other)
{
  CheckWrap ();
  wrappedVba_p->copyCache (other);
}

Vector<int>&
VisBufferAsyncWrapper::corrType ()
{
  CheckWrap ();
  return wrappedVba_p->corrType ();
}

const Vector<int>&
VisBufferAsyncWrapper::corrType () const
{
  CheckWrap ();
  return wrappedVba_p->corrType ();
}

Cube<Complex>&
VisBufferAsyncWrapper::correctedVisCube ()
{
  CheckWrap ();
  return wrappedVba_p->correctedVisCube ();
}

const Cube<Complex>&
VisBufferAsyncWrapper::correctedVisCube () const
{
  CheckWrap ();
  return wrappedVba_p->correctedVisCube ();
}

Matrix<CStokesVector>&
VisBufferAsyncWrapper::correctedVisibility ()
{
  CheckWrap ();
  return wrappedVba_p->correctedVisibility ();
}

const Matrix<CStokesVector>&
VisBufferAsyncWrapper::correctedVisibility () const
{
  CheckWrap ();
  return wrappedVba_p->correctedVisibility ();
}

Cube<Complex>&
VisBufferAsyncWrapper::dataCube (const MS::PredefinedColumns whichcol)
{
  CheckWrap ();
  return wrappedVba_p->dataCube (whichcol);
}

const Cube<Complex>&
VisBufferAsyncWrapper::dataCube (const MS::PredefinedColumns whichcol) const
{
    CheckWrap ();
    return wrappedVba_p->dataCube (whichcol);
}

int
VisBufferAsyncWrapper::dataDescriptionId () const
{
  CheckWrap ();
  return wrappedVba_p->dataDescriptionId ();
}

void
VisBufferAsyncWrapper::detachFromVisIter ()
{
    Log (2, "VBAW::detachFromVisIterAsync this=%08x, iter=%08x\n", this, wrappedVisIterAsync_p);

	if (wrappedVisIterAsync_p != NULL){

	    Log (2, "VisBufferAsyncWrapper::detachFromVisIter this=%08x\n", this);

        wrappedVisIterAsync_p->detachVisBuffer(* this);

        wrappedVisIterAsync_p = NULL;
	}
}

Vector<MDirection>&
VisBufferAsyncWrapper::direction1 ()
{
  CheckWrap ();
  return wrappedVba_p->direction1 ();
}

const Vector<MDirection>&
VisBufferAsyncWrapper::direction1 ()  const
{
  CheckWrap ();
  return wrappedVba_p->direction1 ();
}

Vector<MDirection>&
VisBufferAsyncWrapper::direction2 ()
{
  CheckWrap ();
  return wrappedVba_p->direction2 ();
}

const Vector<MDirection>&
VisBufferAsyncWrapper::direction2 ()  const
{
  CheckWrap ();
  return wrappedVba_p->direction2 ();
}

bool
VisBufferAsyncWrapper::existsWeightSpectrum () const
{
  CheckWrap ();
  return wrappedVba_p->existsWeightSpectrum ();
}

Vector<double>&
VisBufferAsyncWrapper::exposure ()
{
  CheckWrap ();
  return wrappedVba_p->exposure ();
}

const Vector<double>&
VisBufferAsyncWrapper::exposure () const
{
  CheckWrap ();
  return wrappedVba_p->exposure ();
}

Vector<int>&
VisBufferAsyncWrapper::feed1 ()
{
  CheckWrap ();
  return wrappedVba_p->feed1 ();
}

const Vector<int>&
VisBufferAsyncWrapper::feed1 () const
{
  CheckWrap ();
  return wrappedVba_p->feed1 ();
}

Vector<float>&
VisBufferAsyncWrapper::feed1_pa ()
{
  CheckWrap ();
  return wrappedVba_p->feed1_pa ();
}

const Vector<float>&
VisBufferAsyncWrapper::feed1_pa () const
{
  CheckWrap ();
  return wrappedVba_p->feed1_pa ();
}

Vector<int>&
VisBufferAsyncWrapper::feed2 ()
{
  CheckWrap ();
  return wrappedVba_p->feed2 ();
}

const Vector<int>&
VisBufferAsyncWrapper::feed2 () const
{
  CheckWrap ();
  return wrappedVba_p->feed2 ();
}

Vector<float>&
VisBufferAsyncWrapper::feed2_pa ()
{
  CheckWrap ();
  return wrappedVba_p->feed2_pa ();
}

const Vector<float>&
VisBufferAsyncWrapper::feed2_pa () const
{
  CheckWrap ();
  return wrappedVba_p->feed2_pa ();
}

Vector<float>
VisBufferAsyncWrapper::feed_pa (double time) const
{
  CheckWrap ();
  return wrappedVba_p->feed_pa (time);
}

int
VisBufferAsyncWrapper::fieldId () const
{
  CheckWrap ();
  return wrappedVba_p->fieldId ();
}


// Fill Routines

Vector<int>&
VisBufferAsyncWrapper::fillAnt1 ()
{
  CheckWrap ();
  return wrappedVba_p->fillAnt1 ();
}

Vector<int>&
VisBufferAsyncWrapper::fillAnt2 ()
{
  CheckWrap ();
  return wrappedVba_p->fillAnt2 ();
}

int &
VisBufferAsyncWrapper::fillArrayId ()
{
  CheckWrap ();
  return wrappedVba_p->fillArrayId ();
}

//Matrix<Int>&
//VisBufferAsyncWrapper::fillChanAveBounds ()
//{
//  CheckWrap ();
//  return wrappedVba_p->fillChanAveBounds ();
//}

Vector<int>&
VisBufferAsyncWrapper::fillChannel ()
{
  CheckWrap ();
  return wrappedVba_p->fillChannel ();
}

Vector<SquareMatrix<Complex, 2> >&
VisBufferAsyncWrapper::fillCjones ()
{
  CheckWrap ();
  return wrappedVba_p->fillCjones ();
}

Vector<int>&
VisBufferAsyncWrapper::fillCorrType ()
{
  CheckWrap ();
  return wrappedVba_p->fillCorrType ();
}

Vector<MDirection>&
VisBufferAsyncWrapper::fillDirection1 ()
{
  CheckWrap ();
  return wrappedVba_p->fillDirection1 ();
}

Vector<MDirection>&
VisBufferAsyncWrapper::fillDirection2 ()
{
  CheckWrap ();
  return wrappedVba_p->fillDirection2 ();
}

Vector<double>&
VisBufferAsyncWrapper::fillExposure ()
{
  CheckWrap ();
  return wrappedVba_p->fillExposure ();
}

Vector<int>&
VisBufferAsyncWrapper::fillFeed1 ()
{
  CheckWrap ();
  return wrappedVba_p->fillFeed1 ();
}

Vector<float>&
VisBufferAsyncWrapper::fillFeed1_pa ()
{
  CheckWrap ();
  return wrappedVba_p->fillFeed1_pa ();
}

Vector<int>&
VisBufferAsyncWrapper::fillFeed2 ()
{
  CheckWrap ();
  return wrappedVba_p->fillFeed2 ();
}

Vector<float>&
VisBufferAsyncWrapper::fillFeed2_pa ()
{
  CheckWrap ();
  return wrappedVba_p->fillFeed2_pa ();
}

int &
VisBufferAsyncWrapper::fillFieldId ()
{
  CheckWrap ();
  return wrappedVba_p->fillFieldId ();
}

Matrix<bool>&
VisBufferAsyncWrapper::fillFlag ()
{
  CheckWrap ();
  return wrappedVba_p->fillFlag ();
}

Array<bool>&
VisBufferAsyncWrapper::fillFlagCategory ()
{
  CheckWrap ();
  return wrappedVba_p->fillFlagCategory ();
}

Cube<bool>&
VisBufferAsyncWrapper::fillFlagCube ()
{
  CheckWrap ();
  return wrappedVba_p->fillFlagCube ();
}

Vector<bool> &
VisBufferAsyncWrapper::fillFlagRow ()
{
  CheckWrap ();
  return wrappedVba_p->fillFlagRow ();
}

Cube<float>&
VisBufferAsyncWrapper::fillFloatDataCube ()
{
  CheckWrap ();
  return wrappedVba_p->fillFloatDataCube ();
}

Vector<double>&
VisBufferAsyncWrapper::fillFreq ()
{
  CheckWrap ();
  return wrappedVba_p->fillFreq ();
}

Matrix<float>&
VisBufferAsyncWrapper::fillImagingWeight ()
{
  CheckWrap ();
  return wrappedVba_p->fillImagingWeight ();
}

Vector<double>&
VisBufferAsyncWrapper::fillLSRFreq ()
{
  CheckWrap ();
  return wrappedVba_p->fillLSRFreq ();
}

int &
VisBufferAsyncWrapper::fillnChannel ()
{
  CheckWrap ();
  return wrappedVba_p->fillnChannel ();
}

int &
VisBufferAsyncWrapper::fillnCorr ()
{
  CheckWrap ();
  return wrappedVba_p->fillnCorr ();
}

int &
VisBufferAsyncWrapper::fillnRow ()
{
  CheckWrap ();
  return wrappedVba_p->fillnRow ();
}

Vector<int> &
VisBufferAsyncWrapper::fillObservationId ()
{
  CheckWrap ();
  return wrappedVba_p->fillObservationId ();
}

MDirection &
VisBufferAsyncWrapper::fillPhaseCenter ()
{
  CheckWrap ();
  return wrappedVba_p->fillPhaseCenter ();
}

int &
VisBufferAsyncWrapper::fillPolFrame ()
{
  CheckWrap ();
  return wrappedVba_p->fillPolFrame ();
}

Vector<int> &
VisBufferAsyncWrapper::fillProcessorId ()
{
  CheckWrap ();
  return wrappedVba_p->fillProcessorId ();
}

Vector<int> &
VisBufferAsyncWrapper::fillScan ()
{
  CheckWrap ();
  return wrappedVba_p->fillScan ();
}

Vector<float>&
VisBufferAsyncWrapper::fillSigma ()
{
  CheckWrap ();
  return wrappedVba_p->fillSigma ();
}

Matrix<float>&
VisBufferAsyncWrapper::fillSigmaMat ()
{
  CheckWrap ();
  return wrappedVba_p->fillSigmaMat ();
}

int &
VisBufferAsyncWrapper::fillSpW ()
{
  CheckWrap ();
  return wrappedVba_p->fillSpW ();
}

Vector<int> &
VisBufferAsyncWrapper::fillStateId ()
{
  CheckWrap ();
  return wrappedVba_p->fillStateId ();
}

Vector<double>&
VisBufferAsyncWrapper::fillTime ()
{
  CheckWrap ();
  return wrappedVba_p->fillTime ();
}

Vector<double>&
VisBufferAsyncWrapper::fillTimeCentroid ()
{
  CheckWrap ();
  return wrappedVba_p->fillTimeCentroid ();
}

Vector<double>&
VisBufferAsyncWrapper::fillTimeInterval ()
{
  CheckWrap ();
  return wrappedVba_p->fillTimeInterval ();
}

Vector<RigidVector<double, 3> >&
VisBufferAsyncWrapper::filluvw ()
{
  CheckWrap ();
  return wrappedVba_p->filluvw ();
}

Matrix<double>&
VisBufferAsyncWrapper::filluvwMat ()
{
  CheckWrap ();
  return wrappedVba_p->filluvwMat ();
}

Matrix<CStokesVector>&
VisBufferAsyncWrapper::fillVis (VisibilityIterator::DataColumn whichOne)
{
  CheckWrap ();
  return wrappedVba_p->fillVis (whichOne);
}

Cube<Complex>&
VisBufferAsyncWrapper::fillVisCube (VisibilityIterator::DataColumn whichOne)
{
  CheckWrap ();
  return wrappedVba_p->fillVisCube (whichOne);
}

Vector<float>&
VisBufferAsyncWrapper::fillWeight ()
{
  CheckWrap ();
  return wrappedVba_p->fillWeight ();
}

Matrix<float>&
VisBufferAsyncWrapper::fillWeightMat ()
{
  CheckWrap ();
  return wrappedVba_p->fillWeightMat ();
}

Cube<float>&
VisBufferAsyncWrapper::fillWeightSpectrum ()
{
  CheckWrap ();
  return wrappedVba_p->fillWeightSpectrum ();
}


Matrix<bool>&
VisBufferAsyncWrapper::flag ()
{
  CheckWrap ();
  return wrappedVba_p->flag ();
}

const Matrix<bool>&
VisBufferAsyncWrapper::flag () const
{
  CheckWrap ();
  return wrappedVba_p->flag ();
}

Array<bool>&
VisBufferAsyncWrapper::flagCategory ()
{
  CheckWrap ();
  return wrappedVba_p->flagCategory ();
}

const Array<bool>&
VisBufferAsyncWrapper::flagCategory () const
{
  CheckWrap ();
  return wrappedVba_p->flagCategory ();
}

Cube<bool>&
VisBufferAsyncWrapper::flagCube ()
{
  CheckWrap ();
  return wrappedVba_p->flagCube ();
}

const Cube<bool>&
VisBufferAsyncWrapper::flagCube () const
{
  CheckWrap ();
  return wrappedVba_p->flagCube ();
}

Vector<bool>&
VisBufferAsyncWrapper::flagRow ()
{
  CheckWrap ();
  return wrappedVba_p->flagRow ();
}

const Vector<bool>&
VisBufferAsyncWrapper::flagRow () const
{
  CheckWrap ();
  return wrappedVba_p->flagRow ();
}

Cube<float>&
VisBufferAsyncWrapper::floatDataCube ()
{
  CheckWrap ();
  return wrappedVba_p->floatDataCube ();
}

const Cube<float>&
VisBufferAsyncWrapper::floatDataCube () const
{
  CheckWrap ();
  return wrappedVba_p->floatDataCube ();
}

void
VisBufferAsyncWrapper::formStokes ()
{
  CheckWrap ();
  wrappedVba_p->formStokes ();
}

void
VisBufferAsyncWrapper::formStokes (Cube<Complex>& vis)
{
  CheckWrap ();
  wrappedVba_p->formStokes (vis);
}

void
VisBufferAsyncWrapper::formStokes (Cube<float>& fcube)
{
  CheckWrap ();
  wrappedVba_p->formStokes (fcube);
}

void
VisBufferAsyncWrapper::formStokesWeightandFlag ()
{
  CheckWrap ();
  wrappedVba_p->formStokesWeightandFlag ();
}

void
VisBufferAsyncWrapper::freqAveCubes ()
{
  CheckWrap ();
  wrappedVba_p->freqAveCubes ();
}

void
VisBufferAsyncWrapper::freqAverage ()
{
  CheckWrap ();
  wrappedVba_p->freqAverage ();
}

Vector<double>&
VisBufferAsyncWrapper::frequency ()
{
  CheckWrap ();
  return wrappedVba_p->frequency ();
}

const Vector<double>&
VisBufferAsyncWrapper::frequency () const
{
  CheckWrap ();
  return wrappedVba_p->frequency ();
}

double
VisBufferAsyncWrapper::hourang (double time) const
{
  CheckWrap ();
  return wrappedVba_p->hourang (time);
}

Matrix<float>&
VisBufferAsyncWrapper::imagingWeight ()
{
  CheckWrap ();
  return wrappedVba_p->imagingWeight ();
}

const Matrix<float>&
VisBufferAsyncWrapper::imagingWeight () const
{
  CheckWrap ();
  return wrappedVba_p->imagingWeight ();
}

void
VisBufferAsyncWrapper::invalidate ()
{
  CheckWrap ();
  wrappedVba_p->invalidate ();
}

Vector<double>&
VisBufferAsyncWrapper::lsrFrequency ()
{
  CheckWrap ();
  return wrappedVba_p->lsrFrequency ();
}

const Vector<double>&
VisBufferAsyncWrapper::lsrFrequency () const
{
  CheckWrap ();
  return wrappedVba_p->lsrFrequency ();
}

void
VisBufferAsyncWrapper::lsrFrequency (const int & spw, Vector<double>& freq, bool & convert) const
{
  CheckWrap ();
  wrappedVba_p->lsrFrequency (spw, freq, convert);
}

Cube<Complex>&
VisBufferAsyncWrapper::modelVisCube ()
{
  CheckWrap ();
  return wrappedVba_p->modelVisCube ();
}

Cube<Complex>&
VisBufferAsyncWrapper::modelVisCube (const bool & matchVisCubeShape)
{
  CheckWrap ();
  return wrappedVba_p->modelVisCube (matchVisCubeShape);
}

const Cube<Complex>&
VisBufferAsyncWrapper::modelVisCube () const
{
  CheckWrap ();
  return wrappedVba_p->modelVisCube ();
}

Matrix<CStokesVector>&
VisBufferAsyncWrapper::modelVisibility ()
{
  CheckWrap ();
  return wrappedVba_p->modelVisibility ();
}

const Matrix<CStokesVector>&
VisBufferAsyncWrapper::modelVisibility () const
{
  CheckWrap ();
  return wrappedVba_p->modelVisibility ();
}

const MSColumns &
VisBufferAsyncWrapper::msColumns () const
{
  CheckWrap ();
  return wrappedVba_p->msColumns ();
}

int
VisBufferAsyncWrapper::msId () const
{
  CheckWrap ();
  return wrappedVba_p->msId ();
}

int &
VisBufferAsyncWrapper::nChannel ()
{
  CheckWrap ();
  return wrappedVba_p->nChannel ();
}

int
VisBufferAsyncWrapper::nChannel () const
{
  CheckWrap ();
  return wrappedVba_p->nChannel ();
}

int &
VisBufferAsyncWrapper::nCorr ()
{
  CheckWrap ();
  return wrappedVba_p->nCorr ();
}

int
VisBufferAsyncWrapper::nCorr () const
{
  CheckWrap ();
  return wrappedVba_p->nCorr ();
}

int &
VisBufferAsyncWrapper::nRow ()
{
  CheckWrap ();
  return wrappedVba_p->nRow ();
}

int
VisBufferAsyncWrapper::nRow () const
{
  CheckWrap ();
  return wrappedVba_p->nRow ();
}

bool
VisBufferAsyncWrapper::newMS () const
{
  CheckWrap ();
  return wrappedVba_p->newMS ();
}

bool
VisBufferAsyncWrapper::nonCanonCorr ()
{
  CheckWrap ();
  return wrappedVba_p->nonCanonCorr ();
}

void
VisBufferAsyncWrapper::normalize (const bool & phaseOnly)
{
  CheckWrap ();
  wrappedVba_p->normalize (phaseOnly);
}

int
VisBufferAsyncWrapper::numberAnt () const
{
  CheckWrap ();
  return wrappedVba_p->numberAnt ();
}

int
VisBufferAsyncWrapper::numberCoh () const
{
  CheckWrap ();
  return wrappedVba_p->numberCoh ();
}

Vector<int>&
VisBufferAsyncWrapper::observationId ()
{
  CheckWrap ();
  return wrappedVba_p->observationId ();
}

const Vector<int>&
VisBufferAsyncWrapper::observationId () const
{
  CheckWrap ();
  return wrappedVba_p->observationId ();
}

Vector<float>
VisBufferAsyncWrapper::parang (double time) const
{
  CheckWrap ();
  return wrappedVba_p->parang (time);
}

float
VisBufferAsyncWrapper::parang0 (double time) const
{
  CheckWrap ();
  return wrappedVba_p->parang0 (time);
}

MDirection &
VisBufferAsyncWrapper::phaseCenter ()
{
  CheckWrap ();
  return wrappedVba_p->phaseCenter ();
}

const MDirection &
VisBufferAsyncWrapper::phaseCenter () const
{
  CheckWrap ();
  return wrappedVba_p->phaseCenter ();
}

void
VisBufferAsyncWrapper::phaseCenterShift (double dx, double dy)
{
  CheckWrap ();
  wrappedVba_p->phaseCenterShift (dx, dy);
}

int
VisBufferAsyncWrapper::polFrame () const
{
  CheckWrap ();
  return wrappedVba_p->polFrame ();
}

Vector<int>&
VisBufferAsyncWrapper::processorId ()
{
  CheckWrap ();
  return wrappedVba_p->processorId ();
}

const Vector<int>&
VisBufferAsyncWrapper::processorId () const
{
  CheckWrap ();
  return wrappedVba_p->processorId ();
}

void
VisBufferAsyncWrapper::refModelVis (const Matrix<CStokesVector>& mvis)
{
  CheckWrap ();
  wrappedVba_p->refModelVis (mvis);
}

VisBufferAsync *
VisBufferAsyncWrapper::releaseVba ()
{
    VisBufferAsync * vba = wrappedVba_p;
    wrappedVba_p = NULL;
    return vba;
}


void
VisBufferAsyncWrapper::removeScratchCols ()
{
  CheckWrap ();
  wrappedVba_p->removeScratchCols ();
}

void
VisBufferAsyncWrapper::resetWeightMat ()
{
  CheckWrap ();
  wrappedVba_p->resetWeightMat ();
}

Vector<rownr_t>&
VisBufferAsyncWrapper::rowIds ()
{
  CheckWrap ();
  return wrappedVba_p->rowIds ();
}

const Vector<rownr_t>&
VisBufferAsyncWrapper::rowIds () const
{
  CheckWrap ();
  return wrappedVba_p->rowIds ();
}

Vector<int>&
VisBufferAsyncWrapper::scan ()
{
  CheckWrap ();
  return wrappedVba_p->scan ();
}

const Vector<int>&
VisBufferAsyncWrapper::scan () const
{
  CheckWrap ();
  return wrappedVba_p->scan ();
}

int
VisBufferAsyncWrapper::scan0 ()
{
  CheckWrap ();
  return wrappedVba_p->scan0 ();
}

void
VisBufferAsyncWrapper::setAllCacheStatuses (bool status)
{
  CheckWrap ();
  wrappedVba_p->setAllCacheStatuses (status);
}

void
VisBufferAsyncWrapper::setCorrectedVisCube (Complex c)
{
  CheckWrap ();
  wrappedVba_p->setCorrectedVisCube (c);
}

void
VisBufferAsyncWrapper::setCorrectedVisCube (const Cube<Complex> & vis)
{
  CheckWrap ();
  wrappedVba_p->setCorrectedVisCube (vis);
}

void
VisBufferAsyncWrapper::setFloatDataCube (const Cube<float> & fcube)
{
  CheckWrap ();
  wrappedVba_p->setFloatDataCube (fcube);
}

void
VisBufferAsyncWrapper::setModelVisCube (Complex c)
{
  CheckWrap ();
  wrappedVba_p->setModelVisCube (c);
}

void
VisBufferAsyncWrapper::setModelVisCube (const Cube<Complex> & vis)
{
  CheckWrap ();
  wrappedVba_p->setModelVisCube (vis);
}

void
VisBufferAsyncWrapper::setModelVisCube (const Vector<float> & stokes)
{
  CheckWrap ();
  wrappedVba_p->setModelVisCube (stokes);
}

void
VisBufferAsyncWrapper::setVisCube (Complex c)
{
  CheckWrap ();
  wrappedVba_p->setVisCube (c);
}

void
VisBufferAsyncWrapper::setVisCube (const Cube<Complex>& vis)
{
  CheckWrap ();
  wrappedVba_p->setVisCube (vis);
}

Vector<float>&
VisBufferAsyncWrapper::sigma ()
{
  CheckWrap ();
  return wrappedVba_p->sigma ();
}

const Vector<float>&
VisBufferAsyncWrapper::sigma () const
{
  CheckWrap ();
  return wrappedVba_p->sigma ();
}

Matrix<float>&
VisBufferAsyncWrapper::sigmaMat ()
{
  CheckWrap ();
  return wrappedVba_p->sigmaMat ();
}

const Matrix<float>&
VisBufferAsyncWrapper::sigmaMat () const
{
  CheckWrap ();
  return wrappedVba_p->sigmaMat ();
}

void
VisBufferAsyncWrapper::sortCorr ()
{
  CheckWrap ();
  wrappedVba_p->sortCorr ();
}

int &
VisBufferAsyncWrapper::spectralWindow ()
{
  CheckWrap ();
  return wrappedVba_p->spectralWindow ();
}

int
VisBufferAsyncWrapper::spectralWindow () const
{
  CheckWrap ();
  return wrappedVba_p->spectralWindow ();
}

Vector<int>&
VisBufferAsyncWrapper::stateId ()
{
  CheckWrap ();
  return wrappedVba_p->stateId ();
}

const Vector<int>&
VisBufferAsyncWrapper::stateId () const
{
  CheckWrap ();
  return wrappedVba_p->stateId ();
}

Vector<double>&
VisBufferAsyncWrapper::time ()
{
  CheckWrap ();
  return wrappedVba_p->time ();
}

const Vector<double>&
VisBufferAsyncWrapper::time () const
{
  CheckWrap ();
  return wrappedVba_p->time ();
}

Vector<double>&
VisBufferAsyncWrapper::timeCentroid ()
{
  CheckWrap ();
  return wrappedVba_p->timeCentroid ();
}

const Vector<double>&
VisBufferAsyncWrapper::timeCentroid () const
{
  CheckWrap ();
  return wrappedVba_p->timeCentroid ();
}

Vector<double>&
VisBufferAsyncWrapper::timeInterval ()
{
  CheckWrap ();
  return wrappedVba_p->timeInterval ();
}

const Vector<double>&
VisBufferAsyncWrapper::timeInterval () const
{
  CheckWrap ();
  return wrappedVba_p->timeInterval ();
}

bool
VisBufferAsyncWrapper::timeRange (MEpoch & rTime, MVEpoch & rTimeEP, MVEpoch & rInterval) const
{
  CheckWrap ();
  return wrappedVba_p->timeRange (rTime, rTimeEP, rInterval);
}

void
VisBufferAsyncWrapper::unSortCorr ()
{
  CheckWrap ();
  wrappedVba_p->unSortCorr ();
}

Vector<int>
VisBufferAsyncWrapper::unique (const Vector<int>& indices) const
{
  CheckWrap ();
  return wrappedVba_p->unique (indices);
}

void
VisBufferAsyncWrapper::updateCoordInfo (const VisBuffer * vb)
{
  CheckWrap ();
  wrappedVba_p->updateCoordInfo (vb);
}

Vector<RigidVector<double, 3> >&
VisBufferAsyncWrapper::uvw ()
{
  CheckWrap ();
  return wrappedVba_p->uvw ();
}

const Vector<RigidVector<double, 3> >&
VisBufferAsyncWrapper::uvw () const
{
  CheckWrap ();
  return wrappedVba_p->uvw ();
}

Matrix<double>&
VisBufferAsyncWrapper::uvwMat ()
{
  CheckWrap ();
  return wrappedVba_p->uvwMat ();
}

const Matrix<double>&
VisBufferAsyncWrapper::uvwMat () const
{
  CheckWrap ();
  return wrappedVba_p->uvwMat ();
}

void
VisBufferAsyncWrapper::validate ()
{
  CheckWrap ();
  wrappedVba_p->validate ();
}

Vector<int>
VisBufferAsyncWrapper::vecIntRange (const MSCalEnums::colDef & calEnum) const
{
  CheckWrap ();
  return wrappedVba_p->vecIntRange (calEnum);
}

Cube<Complex>&
VisBufferAsyncWrapper::visCube ()
{
  CheckWrap ();
  return wrappedVba_p->visCube ();
}

const Cube<Complex>&
VisBufferAsyncWrapper::visCube () const
{
  CheckWrap ();
  return wrappedVba_p->visCube ();
}

Matrix<CStokesVector>&
VisBufferAsyncWrapper::visibility ()
{
  CheckWrap ();
  return wrappedVba_p->visibility ();
}

const Matrix<CStokesVector>&
VisBufferAsyncWrapper::visibility () const
{
  CheckWrap ();
  return wrappedVba_p->visibility ();
}

Vector<float>&
VisBufferAsyncWrapper::weight ()
{
  CheckWrap ();
  return wrappedVba_p->weight ();
}

const Vector<float>&
VisBufferAsyncWrapper::weight () const
{
  CheckWrap ();
  return wrappedVba_p->weight ();
}

Cube<float>&
VisBufferAsyncWrapper::weightCube ()
{
  CheckWrap ();
  return wrappedVba_p->weightCube ();
}

Matrix<float>&
VisBufferAsyncWrapper::weightMat ()
{
  CheckWrap ();
  return wrappedVba_p->weightMat ();
}

const Matrix<float>&
VisBufferAsyncWrapper::weightMat () const
{
  CheckWrap ();
  return wrappedVba_p->weightMat ();
}

Cube<float>&
VisBufferAsyncWrapper::weightSpectrum ()
{
  CheckWrap ();
  return wrappedVba_p->weightSpectrum ();
}

const Cube<float>&
VisBufferAsyncWrapper::weightSpectrum () const
{
  CheckWrap ();
  return wrappedVba_p->weightSpectrum ();
}

void
VisBufferAsyncWrapper::wrap (VisBufferAsync * vba)
{
    assert (vba != wrappedVba_p);

    if (wrappedVba_p != NULL){
        delete wrappedVba_p;
        wrappedVba_p = NULL;
    }

    wrappedVba_p = vba;
}

} // end namespace casa

