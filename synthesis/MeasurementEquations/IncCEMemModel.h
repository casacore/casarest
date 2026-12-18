//# IncCEMemModel.h: this defines IncCEMemModel
//# Copyright (C) 1996,1997,1998,1999,2000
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

#ifndef SYNTHESIS_INCCEMEMMODEL_H
#define SYNTHESIS_INCCEMEMMODEL_H


#include <casacore/casa/aips.h>
#include <string>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/lattices/Lattices/Lattice.h>
#include <casacore/images/Images/PagedImage.h>
#include <synthesis/MeasurementEquations/IncEntropy.h>
#include <synthesis/MeasurementEquations/LinearEquation.h>
#include <synthesis/MeasurementEquations/LinearModel.h>
#include <casacore/casa/Logging/LogIO.h>


namespace casacore { //# NAMESPACE CASACORE - BEGIN

// Forward declaration
class LatConvEquation;
class CEMemProgress;


// <summary> performs MEM algorithm incrementally </summary>

// <use visibility=export>

// <reviewed reviewer="" date="yyyy/mm/dd" tests="" demos="">
// </reviewed>

// <prerequisite> 
// <li> ResidualEquation/ConvolutionEquation 
// <li> LinearModel/LinearEquation Paradigm 
// </prerequisite>
//
// <etymology>
// This class is called CEMemModel because it uses the Cornwell and
// Evans MEM algorithm to deconvolve the model.  The "Inc" is from Incremental,
// as the gradient is calculated from an incremental dirty image, but the
// entropy is calculated from the previous model plus the deltaModel
// </etymology>
//
// <synopsis>
// This class is used to perform the  Cornwell and Evans MEM Algorithm on an
// Array. Only the deconvolved model of the sky are directly stored by this
// class. The point spread function (psf) and convolved (dirty) image are
// stored in a companion class which is must be derived from
// ResidualEquation. 
// 
// The deconvolution works like this. The user constructs a CEMemModel by
// specifying an initial model of the sky. This can by be
// one,two,three... dimensional depending on the dimension of the psf (see
// below). The user then constructs a class which implements the forward
// equation between the model and the dirty image. Typically this will be
// the ConvolutionEquation class, although any class which has a
// ResidualEquation interface will work (but perhaps very slowly, as the
// ConvolutionEquation class has member functions optimised for CLEAN and MEM)
//
// The user then calls the solve() function (with the appropriate equation
// class as an arguement), and this class will perform the MEM deconvolution.
// The various MEM parameters are set (prior to calling solve) using the
// functions derived from the Iterate class, in particular
// setNumberIterations().
// 
// The solve() function does not return either the deconvolved model or the
// residuals. The solved model can be obtained using the getModel() function
// (derived from ArrayModel()) and the residual can be obtained using the
// residual() member function of the Convolution/Residual Equation Class.
// 
// The size and shape of the model used in this class MUST be the same as
// the convolved data (Dirty Image), stored in the companion
// ResidualEquation Class. However the model (and convolved data) can have
// more dimensions than the psf, as well as a different size (either larger
// or smaller). When the dimensionality is different the deconvolution is done
// independendtly in each "plane" of the model. (Note this has not
// been implemented yet but is relatively simple to do if necessary). 
//
// StokesVectors are not yet implemented.
//
// A companion class to this one is MaskedCEMemModel. This provides
// the same functionality but is used with MaskedArrays which indicate which
// regions of the NewtonRaphson (residual) image to apply when forming the
// step image (MaskedCEMemModel is not yet implemented).
//
// </synopsis>
//
// <example>
// <srcblock>
// Matrix<Float> psf(12,12), dirty(10,10), initialModel(10,10);
// ...put appropriate values into psf, dirty, & initialModel....
// CEMemModel<Float> deconvolvedModel(initialModel); 
// ConvolutionEquation convEqn(psf, dirty);
// deconvolvedModel.setSigma(0.001); 
// deconvolvedModel.setTargetFlux(-2.500); 
// deconvolvedModel.setNumberIterations(30);
// Bool convWorked = deconvolvedModel.solve(convEqn);
// Array<Float> finalModel, residuals;
// if (convWorked){
//   finalModel = deconvolvedModel.getModel();
//   ConvEqn.residual(deconvolvedModel, finalResidual);
// }
// </srcblock> 
// </example>
//
// <motivation>
// This class is needed to deconvolve extended images.  
// In time, the MEM algorithm will be a principle player in the 
// mosaicing stuff.
// </motivation>
//
// <templating arg=T>
//    For testing:
//    <li> Float: lets try it first
//    <li> StokesVector: will require lots more work
// </templating>
//
// <todo asof="1998/12/02">
//   <li> We need to implement soft Masking
// </todo>

class IncCEMemModel: public LinearModel< Lattice<float> >
{

  // Any new entropies derived from Entropy must sign the friend list:
friend class IncEntropy;
friend class IncEntropyI;
friend class IncEntropyEmptiness;


public:

  // Construct the CEMemModel object and initialise the model.
  IncCEMemModel(IncEntropy &ent, 
		Lattice<float> & model,      // previous model, logically const
		Lattice<float> & deltaModel, // this one changes
		unsigned int nIntegrations = 10,
		float sigma = 0.001,
		float targetFlux = 1.0,
		bool useFluxConstraint = false,
		bool initializeModel = true,
		bool imagePlane = false);

  // Construct the CEMemModel object, initialise the model and Prior images.
  IncCEMemModel(IncEntropy &ent, 
		Lattice<float> & model,
		Lattice<float> & deltaModel,
		Lattice<float> & prior,
		unsigned int nIntegrations = 10,
		float sigma = 0.001,
		float targetFlux = 1.0,
		bool useFluxConstraint = false,
		bool initializeModel = true,
		bool imagePlane = false);
  
  // Construct the CEMemModel object, initialise the model and 
  // and mask images.
  IncCEMemModel(IncEntropy &ent, 
		Lattice<float> & model,
		Lattice<float> & deltaModel,
		unsigned int nIntegrations,
		Lattice<float> & mask,
		float sigma = 0.001,
		float targetFlux = 1.0,
		bool useFluxConstraint = false,
		bool initializeModel = true,
		bool imagePlane = false);

  // Construct the CEMemModel object, initialise the model, Prior,
  // and mask images.
  IncCEMemModel(IncEntropy &ent, 
		Lattice<float> & model,
		Lattice<float> & deltaModel,
		Lattice<float> & prior,
		Lattice<float> & mask,
		unsigned int nIntegrations = 10,
		float sigma = 0.001,
		float targetFlux = 1.0,
		bool useFluxConstraint = false,
		bool initializeModel = true,
		bool imagePlane = false);


  // destructor
  virtual ~IncCEMemModel();

  
  // solve the convolution equation
  // returns True if converged

  // Gives information about the state of the CEMem
  // (ie, using mask image, using prior image; more work here!)
  void state();


  //  This needs to be "ResidualEquation", using LatConvEquation as
  //  polymorphism is broken
  bool solve(ResidualEquation<Lattice<float> >  & eqn);

  // Set and get various state images and classes
  // <group>
  // set or get the Entropy class
  void setEntropy(IncEntropy &myEntropy ) {itsEntropy_ptr = &myEntropy;}
  void getEntropy(IncEntropy &myEntropy ) {myEntropy = *itsEntropy_ptr;}

  // set or get the Model image
  Lattice<float>& getModel() const
    { return (*(itsDeltaModel_ptr)); }
  void setModel(const Lattice<float> & model)
    { itsDeltaModel_ptr = model.clone(); }

  // set or get the Prior image
  Lattice<float>& getPrior() const
    { return (*(itsPrior_ptr->clone())); }
  void setPrior(Lattice<float> & prior);

  // set or get the Mask image
  Lattice<float>& getMask() const
    { return (*(itsMask_ptr->clone())); }
  void setMask(Lattice<float> & mask);
  // </group>


  // set and get alpha, beta, and Q
  // <group>
  float getAlpha() const { return itsAlpha; }
  float getBeta() const { return itsBeta; }
  void setAlpha(float alpha) {itsAlpha = alpha; }
  void setBeta(float beta) {itsBeta = beta; }
  // </group>

  // Set various controlling parameters
  // (The most popular controlling parameters are 
  // set in the constructor)
  // <group>
  float getTolerance() {return itsTolerance; }
  void  setTolerance(float x) { itsTolerance = x; }
  float getQ() {return itsQ; }
  void  setQ(float x) { itsQ= x; }
  float getGain() {return itsGain; }
  void  setGain(float x) { itsGain = x; }
  float getMaxNormGrad() {return itsMaxNormGrad; }
  void  setMaxNormGrad(float x) { itsMaxNormGrad = x; }
  int getInitialNumberIterations() {return itsFirstIteration; }
  void  setInitialNumberIterations(int x) { itsFirstIteration = x; }
  // </group>

  // The convergence can also be in terms of the maximum residual
  // (ie, for use in stopping in a major cycle).
  void setThreshold (const float x ) { itsThreshold0 = x; }
  // Thresh doubles in iter iterations
  void setThresholdSpeedup (const float iter) {itsThresholdSpeedup = iter; }
  float getThreshold();

  // Set/get the progress display 
  // <group>
  virtual void setProgress(CEMemProgress& ccp) { itsProgressPtr = &ccp; }
  virtual CEMemProgress& getProgress() { return *itsProgressPtr; }
  // </group>

  // return the number of iterations completed
  int numberIterations () { return itsIteration; }

protected:


  // Perform One Iteration
  void oneIteration();

  // apply mask to a lattice; returns True if mask is available, 
  // False if not
  bool applyMask( Lattice<float> & lat );

  // Helper functions that interface with Entropy routines
  // Access to the entropy should be through this interface; the
  // points at which the Entropy is mentioned is then limited to
  // these lines right here, and to the constructors which set the
  // Entropy.  The entropy should not ever change the private
  // 
  // <group>
  void formEntropy() { itsEntropy = itsEntropy_ptr->formEntropy(); }

  void  formGDG() { itsEntropy_ptr->formGDG( itsGDG ); }

  void  formGDGStep() { itsEntropy_ptr->formGDGStep( itsGDG ); }

  void formGDS() { itsGradDotStep1=itsEntropy_ptr->formGDS(); }

  void entropyType(std::string &str) { itsEntropy_ptr->entropyType(str); }

  void relaxMin() { itsRequiredModelMin = itsEntropy_ptr->relaxMin(); }

  bool testConvergence() { return itsEntropy_ptr->testConvergence(); }

  // </group>


  // protected generic constrcutor: DON'T USE IT!
  IncCEMemModel();

  // Set entropy pointer to zero: called by Entropy's destructor
  void letEntropyDie() { itsEntropy_ptr = 0; }

  // initialize itsStep and itsResidual and other stuff
  bool initStuff();


  // controls how to change Alpha and Beta
  // <group>
  void changeAlphaBeta ();
  // initialize Alpha-Beta (called by changeAlphaBeta)
  void initializeAlphaBeta();
  // update Alpha-Beta (called by changeAlphaBeta)
  void updateAlphaBeta();
  // </group>




  // Generic utility functions
  // <group>
  // check that a single image is onf plausible shape
  bool checkImage(const Lattice<float> *);
  // check that the lattices and the underlying tile sizes are consistent
  bool checkImages(const Lattice<float> *one, const Lattice<float> *other);
  // check that all is well in Denmark:
  //     ensure all images are the same size,
  //     ensure we have an entropy,
  //     ensure state variables have reasonable values
  bool ok();
  // </group>
  



  // Helper functions for oneIteration:
  // <group>
  // calculate size of step
  void calculateStep();

  // take one step: clipped addition of
  // wt1*itsModel + wt2*itsStep
  void takeStep(float wt1, float wt2);

  // Calculate the flux, itsModMin, and itsModMax
  float formFlux();
  // </group>

  // Determine if the peak residual is less than the getThreshold()
  bool testConvergenceThreshold();

  // ------------Private Member Data---------------------
  // functional form of the entropy
  IncEntropy  *itsEntropy_ptr;   

  // form of the Residual method
  ResidualEquation< Lattice<float> > * itsResidualEquation_ptr;

  // Images:
  Lattice<float> * itsModel_ptr;
  Lattice<float> * itsDeltaModel_ptr;
  Lattice<float> * itsPrior_ptr;
  Lattice<float> * itsMask_ptr;
  // Our OWN internal temp images; delete these upon destruction
  Lattice<float> * itsStep_ptr;
  Lattice<float> * itsResidual_ptr;


  // Controlling parameters
  // <group>
  bool itsInitializeModel;
  unsigned int itsNumberIterations;
  bool  itsDoInit;
  float itsSigma;
  float itsTargetFlux;
  float itsDefaultLevel;
  float itsTargetChisq;
  // tolerance for convergence
  float itsTolerance;
  // N points per beam
  float itsQ;
  // gain for adding step image
  float itsGain;
  float itsMaxNormGrad;
  // constrain flux or not?
  bool  itsUseFluxConstraint;
  // is this an image plane problem (like Single Dish or Optical?)
  bool  itsDoImagePlane;
  float itsThreshold0;
  float itsThresholdSpeedup;
  // </group>

  // State variables
  // <group>  
  float itsAlpha;
  float itsBeta;
  float itsNormGrad;
  // note that            itsModelFlux + itsDeltaFlux = itsFlux
  float itsFlux;       // this is the total Flux
  float itsModelFlux;  // this is the flux of image itsModel_ptr
  float itsDeltaFlux;  // this is the flux of image itsDeltaModel_ptr
  float itsChisq;
  // sqrt( chi^2/target_chi^2 )
  float itsFit;
  // sqrt( chi^2/ Npixels )
  float itsAFit;
  // numerical value of entropy
  float itsEntropy;
  // Model is constrained to be >= itsNewMin
  float itsRequiredModelMin;
  // maximum pixel value in model
  float itsModelMax;
  // minimum pixel value n model
  float itsModelMin;
  float itsLength;
  double itsGradDotStep0;
  double itsGradDotStep1;
  unsigned int   itsIteration;
  unsigned int   itsFirstIteration;
  // matrix of gradient dot products
  Matrix<double> itsGDG;
  float itsCurrentPeakResidual;
  // </group>
  float itsNumberPixels;


  // Accesories
  // <group>  
  bool itsChoose;
  LogIO itsLog;
  // </group>  

  // Enumerate the different Gradient subscript types
  enum GradientType {
    // Entropy
    H=0,
    // Chi_sq
    C=1,
    // Flux
    F=2,
    // Objective function J
    J=3
  };

  CEMemProgress* itsProgressPtr;
 

};



} //# NAMESPACE CASACORE - END

#endif

