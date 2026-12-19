#include <synthesis/MeasurementComponents/GlobalFTMachineCallbacks.h>
#include <synthesis/MeasurementComponents/IlluminationConvFunc.h>

using namespace casacore;

extern "C" 
{
  //
  // The Gridding Convolution Function (GCF) used by the underlying
  // gridder written in FORTRAN.
  //
  // The arguments must all be pointers and the value of the GCF at
  // the given (u,v) point is returned in the weight variable.  Making
  // this a function which returns a complex value (namely the weight)
  // has problems when called in FORTRAN - I (SB) don't understand
  // why.
  //
  //---------------------------------------------------------------
  //
  IlluminationConvFunc casacore::gwEij;
  void gcppeij(double *griduvw, double *area,
	       double *raoff1, double *decoff1,
	       double *raoff2, double *decoff2,
	       int *doGrad,
	       Complex *weight,
	       Complex *dweight1,
	       Complex *dweight2,
	       double *currentCFPA)
  {
    Complex w,d1,d2;
    gwEij.getValue(griduvw, raoff1, raoff2, decoff1, decoff2,
		   area,doGrad,w,d1,d2,*currentCFPA);
    *weight   = w;
    *dweight1 = d1;
    *dweight2 = d2;
  }
};
