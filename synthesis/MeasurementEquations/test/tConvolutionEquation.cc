//# tConvolutionEquation.cc:  this defines tConvolutionEquation
//# Copyright (C) 1996,1997,1999,2000,2001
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

#include <casacore/casa/aips.h>
#include <casacore/casa/Arrays/IPosition.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/ArrayLogical.h>
#include <casacore/casa/BasicMath/Math.h>
#include <casacore/casa/BasicMath/Random.h>
#include <synthesis/MeasurementEquations/ConvolutionEquation.h>
#include <synthesis/MeasurementEquations/ArrayModel.h>
#include <casacore/scimath/Mathematics/Convolver.h>
#include <casacore/casa/OS/Time.h>

#include <casacore/casa/iostream.h>

#include <casacore/casa/namespace.h>
int main()
{
  bool anyFailures = false;
  {
    bool failed = false;
    const unsigned int moddims = 1, modSize = 6;
    const unsigned int dirtydims = moddims, dirtySize = modSize;
    const unsigned int psfdims = 1, psfSize = 4;
    // Create a psf 
    Array<float> psf(IPosition(psfdims, psfSize));
    psf = 0.01;
    IPosition psfOrigin(psfdims,psfSize/2);
    psf(psfOrigin) = 1;
    for (unsigned int i = 0; i < psfdims; i++){
      psfOrigin(i)++; 
      psf(psfOrigin) = 0.5; 
      psfOrigin(i)--; psfOrigin(i)--; 
      psf(psfOrigin) = 0.4;
      psfOrigin(i)++; 
    }
    // cout << "Psf:" << psf << endl; 
    // Create a model Image (using randomly place point sources)
    Array<float> model(IPosition(moddims, modSize));
    model = 0;
    {
      Time now;
      MLCG gen(now.seconds(), now.seconds()); 
      DiscreteUniform rnd(&gen, 0, modSize-1);
      IPosition pos(moddims, 0); 
      for (int j = 0; j < pow((int) modSize, (int) moddims)/5; j++){
	for (unsigned int k = 0; k < moddims; k++) {
	  pos(k) = rnd.asInt();
	}
	model(pos) = rnd();
      }
    }
    // cout << "Model:" << model << endl; 
    // Create the dirty image (by convolving the psf with the model)
    Array<float> dirty(IPosition(dirtydims, dirtySize));
    {
      Convolver<float> conv(psf, model.shape());
      conv.linearConv(dirty, model);
    }
    // cout << "Dirty:" << dirty << endl;
    // Create a convolution equation
    ConvolutionEquation ConvEqn(psf, dirty);
    // Now create an array model using the already existing model
    ArrayModel<float> myModel(model);
    // let it do some evaluating
    Array<float> result;
    ConvEqn.evaluate(result, myModel);
    // cout << "Evaluate:" << result << endl;
    if (allNearAbs(result, dirty, double(1E-5)) == false){
      cout << "Failed";
      failed = true;
    }
    else
      cout << "Passed";
    cout << " the 1D test (evaluate)" << endl;
    // lets it calculate the residual (it should be exactly zero)
    if (!failed){
      Array<float> residual;
      ConvEqn.residual(residual, myModel);
      //      cout << "Residual:" << residual << endl;
      Array<float> zero(residual.shape());
      zero = 0;
      if (allNearAbs(residual, zero, double(1E-5)) == false){
	cout << "Failed";
	failed = true;
      }
      else
	cout << "Passed";
      cout << " the 1D test (residual)" << endl;
    }
    // test out residual with chisq
    if (!failed){
      float chisq;
      Array<float> residual;
      ConvEqn.residual(residual, chisq, myModel);
      //      cout << "Residual:" << residual << endl;
      Array<float> zero(residual.shape());
      zero = 0;
      if (abs(chisq) > 1e-5){
	cout << "Failed on residual chisq";
	failed = true;
      }
      if (allNearAbs(residual, zero, double(1E-5)) == false){
	cout << "Failed";
	failed = true;
      }
      if (!failed) {
	cout << "Passed";
	cout << " the 1D test (residual with chis2)" << endl;
      }
    }
    if (failed) anyFailures = true;
  }
  if (anyFailures == false) {
    bool failed = false;
    const unsigned int moddims = 2, modSize = 6;
    const unsigned int dirtydims = moddims, dirtySize = modSize;
    const unsigned int psfdims = 1, psfSize = 12;
    // Create a psf 
    Array<float> psf(IPosition(psfdims, psfSize));
    psf = 0.01;
    IPosition psfOrigin(psfdims,psfSize/2);
    psf(psfOrigin) = 1;
    for (unsigned int i = 0; i < psfdims; i++){
      psfOrigin(i)++; 
      psf(psfOrigin) = 0.5; 
      psfOrigin(i)--; psfOrigin(i)--; 
      psf(psfOrigin) = 0.4;
      psfOrigin(i)++; 
    }
    // cout << "Psf:" << psf << endl; 
    // Create a model Image (using randomly place point sources)
    Array<float> model(IPosition(moddims, modSize));
    model = 0;
    {
      Time now;
      MLCG gen(now.seconds(), now.seconds()); 
      DiscreteUniform rnd(&gen, 0, modSize-1);
      IPosition pos(moddims, 0);
      for (int j = 0; j < pow((int) modSize, (int) moddims)/5; j++){
	for (unsigned int k = 0; k < moddims; k++){
	  pos(k) = rnd.asInt();
	}
	model(pos) = rnd();
      }
    }
    //    cout << "Model:" << model << endl; 
    // Create the dirty image (by convolving the psf with the model)
    Array<float> dirty(IPosition(dirtydims, dirtySize));
    {
      Convolver<float> conv(psf, model.shape());
      conv.linearConv(dirty, model);
    }
    //    cout << "Dirty:" << dirty << endl;
    // Create a convolution equation
    ConvolutionEquation ConvEqn(psf, dirty);
    // Now create an array model using the already existing model
    ArrayModel<float> myModel(model);
    // let it do some evaluating
    Array<float> result;
    ConvEqn.evaluate(result, myModel);
    //    cout << "Evaluate:" << result << endl;
    if (allNearAbs(result, dirty, double(1E-5)) == false){
      cout << "Failed";
      failed = true;
    }
    else
      cout << "Passed";
    cout <<  " the multiple 1D test (evaluate)" << endl;
    // lets it calculate the residual (it should be exactly zero)
    if (!failed){
      Array<float> residual;
      ConvEqn.residual(residual, myModel);
      //      cout << "Residual:" << residual << endl;
      Array<float> zero(residual.shape());
      zero = 0;
      if (allNearAbs(residual, zero, double(1E-5)) == false){
	cout << "Failed";
	failed = true;
      }
      else
	cout << "Passed";
      cout << " the multiple 1D test (residual)" << endl;
    }
    if (failed) anyFailures = true;
  }
  if (anyFailures == false) {
    bool failed = false;
    const unsigned int moddims = 2, modSize = 6;
    const unsigned int dirtydims = moddims, dirtySize = modSize;
    const unsigned int psfdims = 2, psfSize = 6;
    // Create a psf 
    Array<float> psf(IPosition(psfdims, psfSize));
    psf = 0.01;
    IPosition psfOrigin(psfdims,psfSize/2);
    psf(psfOrigin) = 1;
    for (unsigned int i = 0; i < psfdims; i++){
      psfOrigin(i)++; 
      psf(psfOrigin) = 0.5; 
      psfOrigin(i)--; psfOrigin(i)--; 
      psf(psfOrigin) = 0.4;
      psfOrigin(i)++; 
    }
    //    cout << "Psf:" << psf << endl; 
    // Create a model Image (using randomly place point sources)
    Array<float> model(IPosition(moddims, modSize));
    model = 0;
    {
      Time now;
      MLCG gen(now.seconds(), now.seconds()); 
      DiscreteUniform rnd(&gen, 0, modSize-1);
      IPosition pos(moddims, 0);
      for (int j = 0; j < pow((int) modSize, (int) moddims)/5; j++){
	for (unsigned int k = 0; k < moddims; k++){
	  pos(k) = rnd.asInt();
	}
	model(pos) = rnd();
      }
    }
    //    cout << "Model:" << model << endl; 
    // Create the dirty image (by convolving the psf with the model)
    Array<float> dirty(IPosition(dirtydims, dirtySize));
    {
      Convolver<float> conv(psf, model.shape());
      conv.linearConv(dirty, model);
    }
    //    cout << "Dirty:" << dirty << endl;
    // Create a convolution equation
    ConvolutionEquation ConvEqn(psf, dirty);
    // Now create an array model using the already existing model
    ArrayModel<float> myModel(model);
    // let it do some evaluating
    Array<float> result;
    ConvEqn.evaluate( result, myModel);
    //    cout << "Evaluate:" << result << endl;
    if (allNearAbs(result, dirty, double(1E-5)) == false){
      cout << "Failed";
      failed = true;
    }
    else
      cout << "Passed";
    cout << " the 2D test (evaluate)" << endl;
    // lets it calculate the residual (it should be exactly zero)
    if (!failed){
      Array<float> residual;
      ConvEqn.residual(residual, myModel);
      //      cout << "Residual:" << residual << endl;
      Array<float> zero(residual.shape());
      zero = 0;
      if (allNearAbs(residual, zero, double(1E-5)) == false){
	cout << "Failed";
	failed = true;
      }
      else
	cout << "Passed";
      cout << " the 2D test (residual)" << endl;
    }
    if (failed) anyFailures = true;
  }
  if (anyFailures) 
    return 1;
  else
    return 0;
}
