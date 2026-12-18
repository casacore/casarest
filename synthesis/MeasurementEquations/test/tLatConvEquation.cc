//# tLatConvEquation.cc:  this defines tLatConvEquation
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
#include <string>
#include <casacore/casa/Arrays/IPosition.h>
#include <casacore/lattices/Lattices/TempLattice.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/ArrayLogical.h>
#include <casacore/casa/BasicMath/Math.h>
#include <casacore/casa/BasicMath/Random.h>
#include <synthesis/MeasurementEquations/LatConvEquation.h>
#include <synthesis/MeasurementEquations/LatticeModel.h>
#include <casacore/lattices/LatticeMath/LatticeConvolver.h>
#include <casacore/lattices/Lattices/PagedArray.h>
#include <casacore/casa/OS/Time.h>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/iostream.h>
#include <casacore/casa/iomanip.h>

#include <casacore/casa/namespace.h>
void plotLattice(Lattice<float>* latp, const std::string& title);

int main()
{
  bool anyFailures = false;
  {
    bool failed = false;
    const unsigned int moddims = 1, modSize = 6;
    const unsigned int dirtydims = moddims, dirtySize = modSize;
    const unsigned int psfdims = 1, psfSize = 4;
    // Create a psf 
    TempLattice<float> psf(IPosition(psfdims, psfSize));
    psf.set(0.01f);
    IPosition psfOrigin(psfdims,psfSize/2);
    psf.putAt(1.0f, psfOrigin);
    for (unsigned int i = 0; i < psfdims; i++){
      psfOrigin(i)++; 
      psf.putAt(0.5f, psfOrigin); 
      psfOrigin(i)--; psfOrigin(i)--; 
      psf.putAt(0.4f, psfOrigin);
      psfOrigin(i)++; 
    }
    // cout << "Psf:" << psf << endl; 
    // Create a model Image (using randomly place point sources)
    TempLattice<float> model(IPosition(moddims, modSize));
    model.set(0.0f);
    {
      Time now;
      MLCG gen(now.seconds(), now.seconds()); 
      DiscreteUniform rnd(&gen, 0, modSize-1);
      IPosition pos(moddims, 0);
      for (unsigned int j = 0; j < (unsigned int)(pow((int) modSize, (int) moddims)/5); j++){
	for (unsigned int k = 0; k < moddims; k++){
	  pos(k) = rnd.asInt();
	}
	float flux = rnd();
	model.putAt(flux, pos);
      }
    }
    // cout << "Model:" << model << endl; 
    // Create the dirty image (by convolving the psf with the model)
    TempLattice<float> dirty(IPosition(dirtydims, dirtySize));
    {
      LatticeConvolver<float> conv(psf, model.shape());
      conv.linear(dirty, model);
    }
    // cout << "Dirty:" << dirty << endl;
    // Create a convolution equation
    LatConvEquation ConvEqn(psf, dirty);
    // Now create a Lattice model using the already existing model
    LatticeModel  myModel(model);
    // let it do some evaluating
    TempLattice<float> result(IPosition(dirtydims, dirtySize));

    cout << " result shape = " << result.shape() << endl;
    cout << " model shape = " << model.shape() << endl;
    const Lattice<float> & modelLattice = myModel.getModel();
    cout << " myModel shape = " << modelLattice.shape() << endl;

    ConvEqn.evaluate(result, myModel);
    // cout << "Evaluate:" << result << endl;
    if (allNearAbs(result.get(), dirty.get(), double(1E-5)) == false){
      cout << "Failed";
      failed = true;
    }
    else
      cout << "Passed";
    cout << " the 1D test (evaluate)" << endl;
    // lets it calculate the residual (it should be exactly zero)
    if (!failed){
      TempLattice<float> residual(model.shape());
      ConvEqn.residual(residual, myModel);
      //      cout << "Residual:" << residual << endl;
      TempLattice<float> zero(residual.shape());
      zero.set(0.0f);
      if (allNearAbs(residual.get(), zero.get(), double(1E-5)) == false){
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
      TempLattice<float> residual(model.shape());
      ConvEqn.residual(residual, chisq, myModel);
      //      cout << "Residual:" << residual << endl;
      TempLattice<float> zero(residual.shape());
      zero.set(0.0f);
      if (abs(chisq) > 1e-5){
	cout << "Failed on residual chisq";
	failed = true;
      }
      if (allNearAbs(residual.get(), zero.get(), double(1E-5)) == false){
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
    const unsigned int moddims = 2, modSize = 12;
    const unsigned int dirtydims = moddims, dirtySize = modSize;
    const unsigned int psfdims = 2, psfSize = 12;
    // Create a psf 
    TempLattice<float> psf(IPosition(psfdims, psfSize));
    psf.set(0.01f);
    IPosition psfOrigin(psfdims,psfSize/2);
    psf.putAt(1.0, psfOrigin);
    for (unsigned int i = 0; i < psfdims; i++){
      psfOrigin(i)++; 
      psf.putAt(0.5, psfOrigin); 
      psfOrigin(i)--; psfOrigin(i)--; 
      psf.putAt(0.4, psfOrigin); 
      psfOrigin(i)++; 
    }
    // cout << "Psf:" << psf << endl; 
    // Create a model Image (using randomly place point sources)
    TempLattice<float> model(IPosition(moddims, modSize));
    model.set(0.0f);
    {
      Time now;
      MLCG gen(now.seconds(), now.seconds()); 
      DiscreteUniform rnd(& gen, 0, modSize-1);
      IPosition pos(moddims, 0);
      for (unsigned int j = 0; j < static_cast<unsigned int>(pow((int) modSize, (int) moddims)/5); j++){
	for (unsigned int k = 0; k < moddims; k++){
	  pos(k) = rnd.asInt();
	}
	float flux = rnd();
	model.putAt(flux, pos);
      }
    }
    //    cout << "Model:" << model << endl; 
    // Create the dirty image (by convolving the psf with the model)
    TempLattice<float> dirty(IPosition(dirtydims, dirtySize));
    {
      cout << "psf shape: " << psf.shape() << endl;
      cout << "model shape: " << model.shape () << endl;
      LatticeConvolver<float> conv(psf, model.shape());
      conv.linear(dirty, model);
    }
    //    cout << "Dirty:" << dirty << endl;
    // Create a convolution equation
    LatConvEquation ConvEqn(psf, dirty);
    // Now create an lattice model using the already existing model
    LatticeModel myModel(model);
    // let it do some evaluating
    TempLattice<float> result(model.shape());
    ConvEqn.evaluate(result, myModel);
    //    cout << "Evaluate:" << result << endl;
    if (allNearAbs(result.get(), dirty.get(), double(1E-5)) == false){
      cout << "Failed";
      failed = true;
    }
    else
      cout << "Passed";
    cout <<  " the multiple 1D test (evaluate)" << endl;
    // lets it calculate the residual (it should be exactly zero)
    if (!failed){
      TempLattice<float> residual(model.shape());
      ConvEqn.residual(residual, myModel);
      //      cout << "Residual:" << residual << endl;
      TempLattice<float> zero(residual.shape());
      zero.set(0.0);
      if (allNearAbs(residual.get(), zero.get(), double(1E-5)) == false){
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
    const unsigned int moddims = 2, modSize = 12;
    const unsigned int dirtydims = moddims, dirtySize = modSize;
    const unsigned int psfdims = 2, psfSize = 12;
    // Create a psf 
    TempLattice<float> psf(IPosition(psfdims, psfSize));
    psf.set(0.01f);
    IPosition psfOrigin(psfdims,psfSize/2);
    psf.putAt(1.0, psfOrigin);
    for (unsigned int i = 0; i < psfdims; i++){
      psfOrigin(i)++; 
      psf.putAt(0.5f, psfOrigin);
      psfOrigin(i)--; psfOrigin(i)--; 
      psf.putAt(0.4f, psfOrigin);
      psfOrigin(i)++; 
    }
    //    cout << "Psf:" << psf << endl; 
    // Create a model Image (using randomly place point sources)
    TempLattice<float> model(IPosition(moddims, modSize));
    model.set(0.0f);
    {
      Time now;
      MLCG gen(now.seconds(), now.seconds()); 
      DiscreteUniform rnd(&gen, 0, modSize-1);
      IPosition pos(moddims, 0);
      for (unsigned int j = 0; j < (unsigned int)(pow((int) modSize, (int) moddims)/5); j++){
	for (unsigned int k = 0; k < moddims; k++){
	  pos(k) = rnd.asInt();
	}
	float flux = rnd();
	model.putAt(flux, pos);
      }
    }
    //    cout << "Model:" << model << endl; 
    // Create the dirty image (by convolving the psf with the model)
    TempLattice<float> dirty(IPosition(dirtydims, dirtySize));
    {
      LatticeConvolver<float> conv(psf, model.shape());
      conv.linear(dirty, model);
    }
    //    cout << "Dirty:" << dirty << endl;
    // Create a convolution equation
    LatConvEquation ConvEqn(psf, dirty);
    // Now create an lattice model using the already existing model
    LatticeModel  myModel(model);
    // let it do some evaluating
    TempLattice<float> result(model.shape());
    ConvEqn.evaluate( result, myModel);
    //    cout << "Evaluate:" << result << endl;
    if (allNearAbs(result.get(), dirty.get(), double(1E-5)) == false){
      cout << "Failed";
      failed = true;
    }
    else
      cout << "Passed";
    cout << " the 2D test (evaluate)" << endl;
    // lets it calculate the residual (it should be exactly zero)
    if (!failed){
      TempLattice<float> residual(model.shape());
      ConvEqn.residual(residual, myModel);
      //      cout << "Residual:" << residual << endl;
      TempLattice<float> zero(residual.shape());
      zero.set(0.0);
      if (allNearAbs(residual.get(), zero.get(), double(1E-5)) == false){
	cout << "Failed";
	failed = true;
      }
      else
	cout << "Passed";
      cout << " the 2D test (residual)" << endl;
    }
    if (failed) anyFailures = true;


    // Verify shift evaluate with Lattices
    Lattice<float> * newpsf = ConvEqn.evaluate(psf.shape()/4, float(1.0), psf.shape()/2);
    plotLattice(newpsf, "Center one");
    delete newpsf;
    newpsf = ConvEqn.evaluate(psf.shape()/2, float(2.0), psf.shape()/2);
    plotLattice(newpsf, "Center one scaled");
    delete newpsf;


    // Verify evaluate with Larger Lattices
    newpsf = ConvEqn.evaluate(psf.shape(), float(1.0), 2*psf.shape());
    plotLattice(newpsf, "Center one, padded");
    delete newpsf;
    // Verify shift evaluate with Larger Lattices
    newpsf = ConvEqn.evaluate(psf.shape()/2, float(1.0), 2*psf.shape());
    plotLattice(newpsf, "shifted and padded");
    delete newpsf;
    newpsf = ConvEqn.evaluate(psf.shape()/2, float(2.0), 2*psf.shape());
    plotLattice(newpsf, "shifted and padded and scaled");
    delete newpsf;


    // Verify shift evaluate with Arrays
    Array<float> psfPatch;
    ConvEqn.evaluate(psfPatch, psf.shape()/2, float(1.0), psf.shape()/2);
    ConvEqn.evaluate(psfPatch, psf.shape()/2, float(2.0), psf.shape()/2);

    if (failed) anyFailures = true;

  }
  if (anyFailures) 
    return 1;
  else
    return 0;
}


void plotLattice(Lattice<float>* latp, const std::string & title) {
  cout << title << endl;
  unsigned int i;
  unsigned int j;
  IPosition sh = latp->shape();
  unsigned int ni = sh(0);
  unsigned int nj = sh(1);
  cout << setprecision(2);
  for (j=0;j<nj;j++) {
    for(i=0;i<ni;i++) {
      sh(0) = i;
      sh(1) = j;
      cout << " " << latp->getAt(sh);
    }
    cout << endl;
  }
}
