//# IncCEMemModel.cc:  this implements IncCEMemModel
//# Copyright (C) 1996,1997,1998,1999,2000,2001,2003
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

#include <synthesis/MeasurementEquations/IncCEMemModel.h>
#include <string>
#include <synthesis/MeasurementEquations/CEMemProgress.h>
#include <synthesis/MeasurementEquations/LatConvEquation.h>
#include <casacore/casa/Arrays/IPosition.h>
#if defined(casacore)
#include <casacore/lattices/LEL/LatticeExpr.h>
#include <casacore/lattices/LEL/LatticeExprNode.h>
#else
#include <casacore/lattices/LEL/LatticeExpr.h>
#include <casacore/lattices/LEL/LatticeExprNode.h>
#endif
#include <casacore/lattices/Lattices/TiledLineStepper.h>
#include <casacore/lattices/Lattices/TempLattice.h>
#include <casacore/lattices/Lattices/LatticeIterator.h>
#include <casacore/casa/Arrays/Slice.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/ArrayError.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/VectorIter.h>
#include <casacore/casa/Logging/LogOrigin.h>
#include <casacore/casa/BasicMath/Math.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/System/PGPlotter.h>
#include <casacore/coordinates/Coordinates.h>
#include <casacore/casa/iostream.h> 
#include <casacore/casa/sstream.h>


namespace casacore { //# NAMESPACE CASACORE - BEGIN

//----------------------------------------------------------------------
IncCEMemModel::IncCEMemModel(IncEntropy &ent, 
			     Lattice<float> & model,
			     Lattice<float> & deltaModel,
			     unsigned int nIntegrations,
			     float sigma,
			     float targetFlux,
			     bool useFluxConstraint,
			     bool initializeModel,
			     bool doImageplane) :
  itsEntropy_ptr(&ent),
  itsResidualEquation_ptr(0),
  itsModel_ptr(&model),
  itsDeltaModel_ptr(&deltaModel),
  itsPrior_ptr(0),
  itsMask_ptr(0),
  itsStep_ptr(0),
  itsResidual_ptr(0),
  itsInitializeModel(initializeModel),
  itsNumberIterations(nIntegrations),
  itsSigma(sigma),
  itsTargetFlux(targetFlux),
  itsQ(10.0),
  itsUseFluxConstraint(useFluxConstraint),
  itsDoImagePlane(doImageplane),
  itsThreshold0(0.0),
  itsThresholdSpeedup(0.0),
  itsAlpha(0.0),
  itsBeta(0.0),
  itsFlux(0.0),
  itsModelFlux(0.0),
  itsDeltaFlux(0.0),
  itsFirstIteration(0),
  itsChoose(false),
  itsLog(LogOrigin("IncCEMemModel", 
		   "IncCEMemModel(const Lattice<Float> & model)")),
  itsProgressPtr(0)
{
  initStuff();
};

//----------------------------------------------------------------------
IncCEMemModel::IncCEMemModel(IncEntropy &ent, 
			     Lattice<float> & model,
			     Lattice<float> & deltaModel,
			     Lattice<float> & prior,
			     unsigned int nIntegrations,
			     float sigma,
			     float targetFlux,
			     bool useFluxConstraint,
			     bool initializeModel,
			     bool doImageplane) :
  itsEntropy_ptr(&ent),
  itsResidualEquation_ptr(0),
  itsModel_ptr(&model),
  itsDeltaModel_ptr(&deltaModel),
  itsPrior_ptr(&prior),
  itsMask_ptr(0),
  itsStep_ptr(0),
  itsResidual_ptr(0),
  itsInitializeModel(initializeModel),
  itsNumberIterations(nIntegrations),
  itsSigma(sigma),
  itsTargetFlux(targetFlux),
  itsQ(10.0),
  itsUseFluxConstraint(useFluxConstraint),
  itsDoImagePlane(doImageplane),
  itsThreshold0(0.0),
  itsThresholdSpeedup(0.0),
  itsAlpha(0.0),
  itsBeta(0.0),
  itsFlux(0.0),
  itsModelFlux(0.0),
  itsDeltaFlux(0.0),
  itsFirstIteration(0),
  itsChoose(false),
  itsLog(LogOrigin("IncCEMemModel", 
		   "IncCEMemModel(const Lattice<Float> & model)")),
   itsProgressPtr(0)
{
  initStuff();
};

//----------------------------------------------------------------------
IncCEMemModel::IncCEMemModel(IncEntropy &ent, 
		       Lattice<float> & model,
		       Lattice<float> & deltaModel,
		       Lattice<float> & prior,
		       Lattice<float> & mask,
		       unsigned int nIntegrations,
		       float sigma,
		       float targetFlux,
		       bool useFluxConstraint,
		       bool initializeModel,
		       bool doImageplane)
  :
  itsEntropy_ptr(&ent),
  itsResidualEquation_ptr(0),
  itsModel_ptr(&model),
  itsDeltaModel_ptr(&deltaModel),
  itsPrior_ptr(&prior),
  itsMask_ptr(&mask),
  itsStep_ptr(0),
  itsResidual_ptr(0),
  itsInitializeModel(initializeModel),
  itsNumberIterations(nIntegrations),
  itsSigma(sigma),
  itsTargetFlux(targetFlux),
  itsQ(10.0),
  itsUseFluxConstraint(useFluxConstraint),
  itsDoImagePlane(doImageplane),
  itsThreshold0(0.0),
  itsThresholdSpeedup(0.0),
  itsAlpha(0.0),
  itsBeta(0.0),
  itsFlux(0.0),
  itsModelFlux(0.0),
  itsDeltaFlux(0.0),
  itsFirstIteration(0),
  itsChoose(false),
  itsLog(LogOrigin("IncCEMemModel", 
		   "IncCEMemModel(const Lattice<Float> & model)")),
  itsProgressPtr(0)

{
  initStuff();
};

//----------------------------------------------------------------------
IncCEMemModel::IncCEMemModel(IncEntropy &ent, 
		       Lattice<float> & model,
		       Lattice<float> & deltaModel,
		       unsigned int nIntegrations,
		       Lattice<float> & mask,
		       float sigma,
		       float targetFlux,
		       bool useFluxConstraint,
		       bool initializeModel,
		       bool doImageplane)
  :
  itsEntropy_ptr(&ent),
  itsResidualEquation_ptr(0),
  itsModel_ptr(&model),
  itsDeltaModel_ptr(&deltaModel),
  itsPrior_ptr(0),
  itsMask_ptr(&mask),
  itsStep_ptr(0),
  itsResidual_ptr(0),
  itsInitializeModel(initializeModel),
  itsNumberIterations(nIntegrations),
  itsSigma(sigma),
  itsTargetFlux(targetFlux),
  itsQ(10.0),
  itsUseFluxConstraint(useFluxConstraint),
  itsDoImagePlane(doImageplane),
  itsThreshold0(0.0),
  itsThresholdSpeedup(0.0),
  itsAlpha(0.0),
  itsBeta(0.0),
  itsFlux(0.0),
  itsModelFlux(0.0),
  itsDeltaFlux(0.0),
  itsFirstIteration(0),
  itsChoose(false),
  itsLog(LogOrigin("IncCEMemModel", 
		   "IncCEMemModel(const Lattice<Float> & model)")),
  itsProgressPtr(0)

{
  initStuff();
};


//----------------------------------------------------------------------
IncCEMemModel::~IncCEMemModel()
{
  delete itsStep_ptr; itsStep_ptr=0;
  delete itsResidual_ptr; itsResidual_ptr=0;
};



//----------------------------------------------------------------------
void IncCEMemModel::setPrior(Lattice<float> & prior)
{
  checkImages(itsModel_ptr, &prior); 
  itsPrior_ptr = &prior; 
  initStuff();
}

//----------------------------------------------------------------------
float IncCEMemModel::getThreshold()
{
  if (itsThresholdSpeedup<= 0.0) {
    return itsThreshold0;
  } else {
    float factor = pow(2.0, (float)(itsIteration - itsFirstIteration)
		       / ((float)(itsThresholdSpeedup)) );
    return (itsThreshold0 * factor);
  }
};


//----------------------------------------------------------------------
bool IncCEMemModel::initStuff()
{
  checkImage(itsModel_ptr);
  checkImage(itsDeltaModel_ptr);
  checkImages(itsModel_ptr, itsDeltaModel_ptr);

  // initialize various parameters

  if (itsMask_ptr) {
    LatticeExprNode LEN = sum(*itsMask_ptr);
    itsNumberPixels = LEN.getFloat();
  } else {
    itsNumberPixels = itsModel_ptr->nelements();
  }

  formFlux();

  std::string entType;
  itsEntropy_ptr->entropyName(entType);

  float clipVal = 1.0e-7;
  if (itsPrior_ptr != 0) {
    itsDefaultLevel = 0.0;
    if (entType == "ENTROPY") {
      Lattice<float> &prior = *itsPrior_ptr;
      prior.copyData(  (LatticeExpr<float>) (iif(prior < clipVal, clipVal, prior)) );
    }
  } else {
    itsDefaultLevel = abs(itsTargetFlux) / itsNumberPixels;
  }

  Lattice<float> &model = *itsModel_ptr;
  Lattice<float> &delta = *itsDeltaModel_ptr;
  if (itsInitializeModel) {    
    if (itsFirstIteration == 0) {
      delta.set(itsDefaultLevel);
      if (entType == "ENTROPY") {
	delta.copyData( (LatticeExpr<float>) (iif( (model+delta)<clipVal, (clipVal-model), delta)) );
      }
    } else {
      delta.set(0.0);
    }
  } else {
     if (entType == "ENTROPY") {
       // use the model passed in, but clip it to avoid negativity
       delta.copyData( (LatticeExpr<float>) (iif((model+delta)<clipVal, (clipVal-model), delta)) );
     }
  }

  applyMask( model );  // zero out masked pixels in model
   
  itsTolerance = 0.05;
  itsGain = 0.3;
  itsMaxNormGrad = 100.0;

  itsDoInit = true;
  bool isOK = true;

  //Create temporary images

  if(itsStep_ptr) delete itsStep_ptr; itsStep_ptr=0;
  itsStep_ptr = new TempLattice<float> (itsModel_ptr->shape(), 2);
  if(itsResidual_ptr) delete itsResidual_ptr; itsResidual_ptr=0;
  itsResidual_ptr = new TempLattice<float> (itsModel_ptr->shape(), 2);

  if (itsStep_ptr &&  itsResidual_ptr) {
    itsStep_ptr->set(0.0);
    itsResidual_ptr->set(0.0);
  } else {
    isOK = false;
  }

  // We have been given an Entropy object, now we have to
  // tell it about US
  itsEntropy_ptr->setMemModel( *this );

  return isOK;
};

//----------------------------------------------------------------------
void IncCEMemModel::initializeAlphaBeta()
{
  // Note: in practice, this routine seems to never get called;
  // included for consistency with SDE MEM routine
  if (! itsUseFluxConstraint) {
    itsAlpha = max(0.0,  itsGDG(H,C)/ itsGDG(C,C) );
    itsBeta = 0.0;
  } else {
    double det = itsGDG(C,C)*itsGDG(F,F) - itsGDG(C,F)*itsGDG(C,F);
    itsAlpha = (itsGDG(F,F)*itsGDG(H,C) - itsGDG(C,F)*itsGDG(H,F) )/det;
    itsBeta =  (itsGDG(C,C)*itsGDG(H,F) - itsGDG(C,F)*itsGDG(H,C) )/det;
  }
};

//----------------------------------------------------------------------
void IncCEMemModel::updateAlphaBeta()
{

  // code stolen from SDE's mem.f
  double a = itsGDG(C,J)/itsGDG(C,C);
  double b = square(a) - (itsGDG(J, J) - itsGain*itsLength)/ itsGDG(C, C);

  double dAMax;
  double dAMin;
  double dBMax;
  double dBMin;

  if (b > 0.0) {
    b = sqrt(b);
    dAMax = a + b;
    dAMin = a - b;
  } else {
    dAMax = 0.0;
    dAMin = 0.0;
  }

  double dChisq;
  double dAlpha;
  double dBeta;
  double dFlux;

  if ( ! itsUseFluxConstraint ) {
    dChisq =  itsChisq -  itsTargetChisq + itsGDG (C, J);
    dAlpha = dChisq/itsGDG(C, C);

    dAlpha = max(dAMin, min(dAMax, dAlpha));
    itsAlpha = max(0.0, itsAlpha + dAlpha);
  } else {
    a = itsGDG(F,J)/itsGDG(F,F);
    b = square(a) - (itsGDG(J, J) - itsGain*itsLength)/itsGDG(F,F);
    if ( b > 0.0) {
      b = sqrt((double)b);
      dBMax = a + b;
      dBMin = a - b;
    } else {
      dBMax = 0.0;
      dBMin = 0.0;
    }
    
    dChisq = itsChisq - itsTargetChisq + itsGDG(C, J);
    dFlux = itsFlux - itsTargetFlux +  itsGDG(F, J);
    double det = itsGDG(C, C)*itsGDG(F, F) - square(itsGDG(F, C));
    dAlpha = (itsGDG(F, F)*dChisq - itsGDG(C, F)*dFlux)/det;
    dBeta =  (itsGDG(C, C)*dFlux  - itsGDG(C, F)*dChisq)/det;
    
    dAlpha = max(dAMin, min(dAMax, dAlpha));
    itsAlpha = max(0.0, itsAlpha + dAlpha);
    dBeta    = max(dBMin, min(dBMax, dBeta));
    itsBeta  = itsBeta + dBeta;
  }

};



//----------------------------------------------------------------------
void IncCEMemModel::changeAlphaBeta()
{
  formGDG();
  itsLength = itsGDG(H,H) + square(itsAlpha) * itsGDG(C,C) 
    + square(itsBeta) * itsGDG(F,F);
  if (itsAlpha == 0.0 && itsBeta == 0.0) {
    itsLength = itsGDG(F,F);
  }
  itsNormGrad = itsGDG(J,J) / itsLength;
  if (itsAlpha == 0.0) 
    itsNormGrad = 0.0;
  if (itsNormGrad < itsGain) {
    updateAlphaBeta();
  } else {
    initializeAlphaBeta();
  }
};



//----------------------------------------------------------------------
bool IncCEMemModel::checkImage(const Lattice<float> *im)
{
  // I guess we don't have anything to do
  return true;
};



//----------------------------------------------------------------------
bool IncCEMemModel::checkImages(const Lattice<float> *one, const Lattice<float> *other)
{
  bool isOK = true;

  for (unsigned int i = 0; i < one->ndim(); i++) {
    AlwaysAssert(one->shape()(i) == other->shape()(i), AipsError);
  }
  return isOK;
};


//----------------------------------------------------------------------
bool IncCEMemModel::ok()
{
  bool isOK = true;
  if (!itsModel_ptr) {
    isOK = false;
  } else if (!itsDeltaModel_ptr) {
    isOK = false;
  } else {
    isOK = (checkImage(itsModel_ptr) && checkImage(itsDeltaModel_ptr));
    checkImages(itsModel_ptr, itsDeltaModel_ptr);
    if (itsPrior_ptr) {
      checkImages(itsModel_ptr, itsPrior_ptr);
    }
    if (itsMask_ptr) {
      checkImages(itsModel_ptr, itsMask_ptr);
    }
    if (itsStep_ptr) {
      checkImages(itsModel_ptr, itsStep_ptr);
    }
    if (itsResidual_ptr) {
      checkImages(itsModel_ptr, itsResidual_ptr);
    }
    if (! itsEntropy_ptr) {
      isOK = false;
    }

    // Also need to check state variables in the future!
  }
  return isOK;
};

void IncCEMemModel::setMask(Lattice<float> & mask)
{ 
  checkImages(itsModel_ptr, &mask); 
  itsMask_ptr = &mask;
  initStuff();
}


void IncCEMemModel::state()
{
   if (itsPrior_ptr == 0) {
    itsLog << "Using blank prior image" << LogIO::POST;
  } else {
    itsLog << "Using prior image "  << LogIO::POST;
  }
  if (itsMask_ptr != 0) {
    itsLog << "Using mask to restrict emission" << LogIO::POST;
  }
}

//----------------------------------------------------------------------
bool IncCEMemModel::solve(ResidualEquation<Lattice<float> >  & eqn)
{

  itsResidualEquation_ptr = &eqn;
  bool converged = false;
  bool endNow = false;
  state();

  itsEntropy_ptr->infoBanner();

  for (itsIteration = itsFirstIteration;
       ( (itsIteration < itsNumberIterations) && !endNow);
       itsIteration++) {
    if (itsDoImagePlane) {
      itsTargetChisq = square(itsSigma) * itsNumberPixels;
    } else {
      itsTargetChisq = square(itsSigma) * itsNumberPixels / itsQ;
    }

    oneIteration();

    itsFit = sqrt((double)( itsChisq / itsTargetChisq) );
    itsAFit = max(itsFit, 1.0f) * 
      sqrt((double)( itsTargetChisq / itsNumberPixels) );
    itsEntropy_ptr->infoPerIteration(itsIteration);

    converged = itsEntropy_ptr->testConvergence();
    if (! converged && getThreshold() > 0.0) {
      converged = testConvergenceThreshold();
    }

    if (itsNormGrad > itsMaxNormGrad) {
      endNow = true;
      itsLog << " Excessive gradient: stopping now" << LogIO::EXCEPTION;
    }

    if (converged) {
      endNow = true;;
      itsLog << "Converged at iteration " << itsIteration+1 << LogIO::POST;
    }
  }
  if (!converged) {
    itsLog << "MEM failed to converge after " <<  itsNumberIterations+1 
	   << " iterations" << LogIO::POST;
  }    

  formFlux();
  return converged;
};

bool IncCEMemModel::testConvergenceThreshold()
{ 
  bool less = false;
  if (getThreshold() > 0.0) {
   if (itsCurrentPeakResidual < getThreshold() ) {
     less = true;
   }
  }
  return less;
};

bool IncCEMemModel::applyMask( Lattice<float> & lat ) {
  if (itsMask_ptr) {
    LatticeExpr<float> exp = ( (*itsMask_ptr) * (lat) );
    lat.copyData( exp );
    return true;
  } else {
    return false;
  }
};


void  IncCEMemModel::oneIteration()
{
  ok();

  if (itsDoInit) {
    itsDoInit = false;
    // passing *this reverts to the LinearModel from which we are derived
    if (itsMask_ptr) {
      itsResidualEquation_ptr->residual( *itsResidual_ptr, 
					 itsChisq,
					 *itsMask_ptr,
					 *this);
    } else {
      itsResidualEquation_ptr->residual( *itsResidual_ptr, 
					 itsChisq,
					 *this);
    }
    if (!itsDoImagePlane) itsChisq /= itsQ;  

    if (itsAlpha == 0.0 )
      changeAlphaBeta();
  }

  calculateStep();
  relaxMin();
  
  // limit the step to less than the gain
  float scale = 1.0;
  float scalem = 1.0;
  if (itsNormGrad > 0.0)
    scalem = itsGain/itsNormGrad;
  scale = min(1.0f, scalem);

  takeStep(1.0, scale);

  // passing *this reverts to the LinearModel from which we are derived
  if (itsMask_ptr) {
    itsResidualEquation_ptr->residual( *itsResidual_ptr, 
				       itsChisq,
				       *itsMask_ptr,
				       *this);
  } else {
      itsResidualEquation_ptr->residual( *itsResidual_ptr, 
					 itsChisq,
					 *this);
  }
  if (!itsDoImagePlane) itsChisq /= itsQ;  

  if (itsThreshold0 > 0.0) {
    LatticeExprNode LEN = max(*itsResidual_ptr);
    float rmax = LEN.getFloat();
    LEN = min(*itsResidual_ptr);
    float rmin = LEN.getFloat();
    itsCurrentPeakResidual =  max (abs(rmax), abs(rmin));
  }

  // form Gradient dot Step
  formGDS();
  

  // determine optimal step
  double eps = 1.0;
  if (itsGradDotStep0 != itsGradDotStep1) 
    eps = itsGradDotStep0/(itsGradDotStep0-itsGradDotStep1);
  if (scale != 0.0f) eps = min(eps, (double)(scalem/scale) );
  if (eps <= 0.0) {
    eps = 1.0;
    itsLog << LogIO::WARN << "Step is zero" << LogIO::POST;
  }
  
  // Step to optimum point
  
  if (abs(eps-1.0) > itsGain) {
    takeStep(1.0, scale*(eps-1.0));

    // passing *this reverts to the LinearModel from which we are derived
    if (itsMask_ptr) {
      itsResidualEquation_ptr->residual( *itsResidual_ptr, 
					 itsChisq,
					 *itsMask_ptr,
					 *this);				       
    } else {
      itsResidualEquation_ptr->residual( *itsResidual_ptr, 
					 itsChisq,
					 *this);				       
    }

    if (!itsDoImagePlane) itsChisq /= itsQ;  

    if (itsThreshold0 > 0.0) {
      LatticeExprNode LEN = max(*itsResidual_ptr);
      float rmax = LEN.getFloat();
      LEN = min(*itsResidual_ptr);
      float rmin = LEN.getFloat();
      itsCurrentPeakResidual =  max (abs(rmax), abs(rmin));
    }    
  }

  formEntropy();
  formFlux();

  // readjust beam volume
  itsQ = itsQ*(1.0/max(0.5, min(2.0,eps))+1.0)/2.0;

  changeAlphaBeta();
};



//----------------------------------------------------------------------
void IncCEMemModel::calculateStep()
{
  
  formGDGStep();

  formFlux();
  itsGradDotStep0 = itsGDG(J,J);
  itsLength = itsGDG(H,H) + square(itsAlpha) * itsGDG(C,C) 
    + square(itsBeta) * itsGDG(F,F);
  if (itsLength <= 0.0) {
    itsLength = itsGDG(F,F);
  }
  itsNormGrad = itsGDG(J,J) / itsLength;
};


//----------------------------------------------------------------------
void IncCEMemModel::takeStep(float wt1, float wt2)
{
  Lattice<float> &model = *itsModel_ptr;
  Lattice<float> &delta = *itsDeltaModel_ptr;
  Lattice<float> &step  = *itsStep_ptr;
  LatticeExprNode  node;
  std::string entType;
  itsEntropy_ptr->entropyName(entType);
  if (entType == "ENTROPY") {

    itsRequiredModelMin = max (itsRequiredModelMin, 1.0e-7);
    
    node = iif( (model + wt1*delta  + wt2*step) > itsRequiredModelMin,
		(wt1*delta  + wt2*step),
		itsRequiredModelMin - model);
    delta.copyData( (LatticeExpr<float>)node);
  } else if (entType == "EMPTINESS") {

    delta.copyData( (LatticeExpr<float>)( wt1*delta  + wt2*step ) );

  } else {
    cout << "UNKNOWN ENTROPY TYPE" << endl;
    AlwaysAssert( ((entType == "ENTROPY") || (entType == "EMPTINESS")),
		  AipsError);
  }

  applyMask( delta );
};



//----------------------------------------------------------------------
float IncCEMemModel::formFlux()
{
  itsFlux = 0.0;
  itsModelFlux = 0.0;
  itsDeltaFlux = 0.0;
  itsModelMin =  1e+20;
  itsModelMax = -1e+20;

  Lattice<float> &model = *itsModel_ptr;
  Lattice<float> &delta = *itsDeltaModel_ptr;
  TiledLineStepper mtls(model.shape(), model.niceCursorShape(), 0);
  RO_LatticeIterator<float> mod( model, mtls);
  RO_LatticeIterator<float> del( delta, mtls);
  float pixsum = 0.0;

  for (mod.reset(), del.reset(); !mod.atEnd(); mod++, del++) {
    for (unsigned int i=0;i<mod.vectorCursor().nelements();i++) {
      itsModelFlux +=  mod.vectorCursor()(i);
      itsDeltaFlux +=  del.vectorCursor()(i);
      pixsum = mod.vectorCursor()(i) + del.vectorCursor()(i);      
      if (pixsum > itsModelMax)
	itsModelMax = pixsum;
      if (pixsum < itsModelMin)
	itsModelMin = pixsum;
    }
  }
  itsFlux = itsDeltaFlux + itsModelFlux;

  return itsFlux;
};



} //# NAMESPACE CASACORE - END

