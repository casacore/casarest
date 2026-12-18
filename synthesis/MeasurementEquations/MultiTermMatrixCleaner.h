//# MultiTermMatrixCleaner.h: Minor Cycle for MSMFS deconvolution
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
//# $Id: MultiTermMatrixCleaner Urvashi R.V.  2010-12-04 <rurvashi@aoc.nrao.edu$

#ifndef SYNTHESIS_MULTITERMLATTICECLEANER_H
#define SYNTHESIS_MULTITERMLATTICECLEANER_H

#include <casacore/scimath/Mathematics/FFTServer.h>
#include <string>
#include <synthesis/MeasurementEquations/MatrixCleaner.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

class MultiTermMatrixCleaner : public MatrixCleaner
{
public:
  // Create a cleaner 
  MultiTermMatrixCleaner();

  // The copy constructor uses reference semantics
  //  MultiTermMatrixCleaner(const MultiTermMatrixCleaner & other);

  // The assignment operator also uses reference semantics
  //  MultiTermMatrixCleaner & operator=(const MultiTermMatrixCleaner & other); 

  // The destructor resizes arrays to empty before destruction.
  ~MultiTermMatrixCleaner();

  // Input : number of Taylor terms
  //         Reshapes PtrBlocks to hold the correct number of PSFs and Residual images
  bool setntaylorterms(const int & nterms);
  
  // Input : scales
  bool setscales(const Vector<float> & scales);

  // Initialize all the memory being used.
  bool initialise(int nx,int ny);

  // Input : psfs and dirty images
  bool setpsf(int order, Matrix<float> & psf);
  
  // Input : psfs and dirty images
  bool setresidual(int order, Matrix<float> & dirty);
 
  // Input : model images
  bool setmodel(int order, Matrix<float> & model);

  // Input : mask
  bool setmask(Matrix<float> & mask);
 
  // Run the minor cycle
  int mtclean(int maxniter, float stopfraction, float inputgain, float userthreshold);

  // Output : Model images
  bool getmodel(int order, Matrix<float> & model);
  
  // Ouput : psfs and dirty images
  //  Bool getresidual(int order, Matrix<Float> & residual);
 
  // Output : Hessian matrix
  bool getinvhessian(Matrix<double> & invhessian);

private:
  LogIO os;

  using MatrixCleaner::itsCleanType;
  using MatrixCleaner::itsMaxNiter;
  using MatrixCleaner::itsGain;
  using MatrixCleaner::itsThreshold;
  using MatrixCleaner::itsMask;
  using MatrixCleaner::itsPositionPeakPsf;
  //  using MatrixCleaner::itsScaleMasks;
  //  using MatrixCleaner::itsScaleXfrs;
  //  using MatrixCleaner::itsNscales;
  //  using MatrixCleaner::itsScalesValid;
  using MatrixCleaner::itsMaskThreshold;

  using MatrixCleaner::findMaxAbs;
  using MatrixCleaner::findMaxAbsMask;
  using MatrixCleaner::makeScale;
  //  using MatrixCleaner::addTo;
  using MatrixCleaner::makeBoxesSameSize;
  using MatrixCleaner::validatePsf;
  //using MatrixCleaner::makeScaleMasks;

  int ntaylor_p; // Number of terms in the Taylor expansion to use.
  int psfntaylor_p; // Number of terms in the Taylor expansion for PSF.
  int nscales_p; // Number of scales to use for the multiscale part.
  int nx_p;
  int ny_p;
  int totalIters_p; // Total number of minor-cycle iterations
  float globalmaxval_p;
  int maxscaleindex_p;
  IPosition globalmaxpos_p;
  int itercount_p; // Number of minor cycle iterations
  int maxniter_p;
  float stopfraction_p;
  float inputgain_p;
  float userthreshold_p;
  float prev_max_p;
  float min_max_p;

  Vector<float> scaleSizes_p; // Vector of scale sizes in pixels.
  Vector<float> scaleBias_p; // Vector of scale biases !!
  Vector<float> totalScaleFlux_p; // Vector of total scale fluxes.
  Vector<float> totalTaylorFlux_p; // Vector of total flux in each taylor term.
  Vector<float> maxScaleVal_p; // Vector for peaks at each scale size
  Vector<IPosition> maxScalePos_p; // Vector of peak positions at each scale size.

  IPosition gip;
  int nx,ny;
  bool donePSF_p,donePSP_p,doneCONV_p;
 
  Matrix<Complex> dirtyFT_p;
  Block<Matrix<float> > vecScaleMasks_p;
  
  Matrix<Complex> cWork_p;
  Block<Matrix<float> > vecWork_p;
  
  // h(s) [nx,ny,nscales]
  Block<Matrix<float> > vecScales_p;
  Block<Matrix<Complex> > vecScalesFT_p; 
  
  // B_k  [nx,ny,ntaylor]
  // Block<Matrix<Float> > vecPsf_p; 
  Block<Matrix<Complex> > vecPsfFT_p; 
  
  // I_D : Residual/Dirty Images [nx,ny,ntaylor]
  Block<Matrix<float> > vecDirty_p;
 
  // I_M : Model Images [nx,ny,ntaylor]
  Block<Matrix<float> > vecModel_p;
  //  Block <Matrix<Float> > vecScaleModel_p;
 
  // A_{smn} = B_{sm} * B{sn} [nx,ny,ntaylor,ntaylor,nscales,nscales]
  // A_{s1s2mn} = B_{s1m} * B{s2n} [nx,ny,ntaylor,ntaylor,nscales,nscales]
  Block<Matrix<float> > cubeA_p;

  // R_{sk} = I_D * B_{sk} [nx,ny,ntaylor,nscales]
  Block<Matrix<float> > matR_p;
  
  // a_{sk} = Solution vectors. [nx,ny,ntaylor,nscales]
  Block<Matrix<float> > matCoeffs_p;

  // Memory to be allocated per Matrix
  double memoryMB_p;
  
  // Solve [A][Coeffs] = [I_D * B]
  // Shape of A : [ntaylor,ntaylor]
  Block<Matrix<double> > matA_p;    // 2D matrix to be inverted.
  Block<Matrix<double> > invMatA_p; // Inverse of matA_p;

  // FFTserver
  FFTServer<float,Complex> fftcomplex;

  // Initial setup functions  
  void verifyScaleSizes();
  int allocateMemory();
  int setupScaleFunctions();
  int computeHessianPeak();

  // Setup per major cycle
  int setupUserMask();
  int computeFluxLimit(float &fluxlimit, float threshold);
  int computeRHS();

  // Solver functions : minor-cycle iterations. Need to be efficient.
  int solveMatrixEqn(int ntaylor,int scale);
  int chooseComponent(int ntaylor,int scale, int criterion);
  int updateModelAndRHS(float loopgain);
  void updateRHS(int ntaylor, int scale, float loopgain,Vector<float> coeffs, IPosition blc, IPosition trc, IPosition blcPsf, IPosition trcPsf);
  int checkConvergence(int updatetype, float &fluxlimit, float &loopgain);

  // Helper functions
  void writeMatrixToDisk(std::string imagename, Matrix<float> &themat);
  int IND2(int taylor,int scale);
  int IND4(int taylor1, int taylor2, int scale1, int scale2);
  
  bool adbg;
};

} //# NAMESPACE CASACORE - END

#endif

