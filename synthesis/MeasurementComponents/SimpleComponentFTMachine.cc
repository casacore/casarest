//# SimpleComponentFTMachine.cc: Implementation of SimpleComponentFTMachine class
//# Copyright (C) 1997,1998,1999,2000,2001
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

#include <synthesis/MeasurementComponents/SimpleComponentFTMachine.h>
#include <numbers>
#include <casacore/scimath/Mathematics/RigidVector.h>
#include <components/ComponentModels/ComponentShape.h>
#include <components/ComponentModels/ComponentList.h>
#include <components/ComponentModels/ComponentType.h>
#include <components/ComponentModels/Flux.h>
#include <components/ComponentModels/SkyComponent.h>
#include <components/ComponentModels/SpectralModel.h>
#include <msvis/MSVis/VisBuffer.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/Cube.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/IPosition.h>
#include <casacore/casa/BasicSL/Complex.h>
#include <casacore/casa/BasicSL/Constants.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

void SimpleComponentFTMachine::get(VisBuffer& vb, SkyComponent& component,
				   int row)
{
  // If row is -1 then we pass through all rows
  unsigned int startRow, endRow;
  if (row < 0) {
    startRow = 0;
    endRow = vb.nRow() - 1;
  } else {
    startRow = endRow = row;
  }
  const unsigned int nRow = endRow - startRow + 1;
   
  component.flux().convertUnit(Unit("Jy"));
   // Rotate the uvw
  Matrix<double> uvw(3, nRow);
  Vector<double> dphase(nRow);
  {
    const Vector<RigidVector<double,3> >& uvwBuff = vb.uvw();
    for (unsigned int i = startRow, n = 0; i <= endRow; i++, n++) {
      const RigidVector<double,3>& uvwValue = uvwBuff(i);
      //NEGATING THE UV to be consitent with the GridFT::get
      for (int idim = 0; idim < 2; idim++) {
	uvw(idim, n) = -uvwValue(idim);
      }
      uvw(2, n) = uvwValue(2);
    }
    rotateUVW(uvw, dphase, vb, component.shape().refDirection());
    dphase *= -(2.0 * std::numbers::pi);
  }
  const unsigned int npol=vb.visCube().shape()(0);
  const unsigned int nChan=vb.visCube().shape()(1);
  Cube<Complex> modelData;
  modelData.reference(vb.modelVisCube());
  Vector<Complex> visibility(4);
  double phase;
  double phaseMult;
  const Vector<double>& frequency = vb.frequency();
  const Vector<double> invLambda = frequency/C::c;
   
  // Find the offsets in polarization. 
  Vector<int> corrType = vb.corrType().copy();
  {
    int startPol = corrType(0);
    if((startPol > 4) && (startPol < 9)) {
      component.flux().convertPol(ComponentType::CIRCULAR);
      corrType -= 5;
    }
    else if((startPol > 8) && (startPol < 13)) {
      component.flux().convertPol(ComponentType::LINEAR);
      corrType -= 9;
    }
    else {
      component.flux().convertPol(ComponentType::STOKES);
      corrType -= startPol;
    }
  }

  Cube<DComplex> dVis(4, nChan, nRow);
  component.visibility(dVis, uvw, frequency);

  // Loop over all rows
  for (unsigned int r = 0; r < nRow; r++) {
    phaseMult = dphase(r);
    for (unsigned int chn = 0; chn < nChan; chn++) {
      phase = phaseMult * invLambda(chn);
      Complex phasor(cos(phase), sin(phase));
      for (unsigned int pol=0; pol < npol; pol++) {
	const DComplex& val = dVis(corrType(pol), chn, r);
	modelData(pol, chn, r) = Complex(val.real(), val.imag()) * conj(phasor);
      }
    }
  }
}



void SimpleComponentFTMachine::get(VisBuffer& vb, const ComponentList& compList,
				   int row)
{
  // If row is -1 then we pass through all rows
  unsigned int startRow, endRow;
  if (row < 0) {
    startRow = 0;
    endRow = vb.nRow() - 1;
  } else {
    startRow = endRow = row;
  }
  const unsigned int nRow = endRow - startRow + 1;
   
   // Rotate the uvw
  Matrix<double> uvw0(3, nRow);
  Matrix<double> uvw(3, nRow);
  Vector<double> dphase(nRow);

  const Vector<RigidVector<double,3> >& uvwBuff = vb.uvw();
  for (unsigned int i = startRow, n = 0; i <= endRow; i++, n++) {
    const RigidVector<double,3>& uvwValue = uvwBuff(i);
    //NEGATING the UV to be consitent with GridFT::get
    for (int idim = 0; idim < 2; idim++) {
      uvw(idim, n) = -uvwValue(idim);
    }
    uvw(2, n) = uvwValue(2);
  }

  unsigned int ncomponents=compList.nelements();
  const unsigned int npol=vb.visCube().shape()(0);
  const unsigned int nChan=vb.visCube().shape()(1);
  Cube<Complex> modelData;
  modelData.reference(vb.modelVisCube());
  modelData=0.0;

  Vector<Complex> visibility(4);
  double phase;
  double phaseMult;
  const Vector<double>& frequency = vb.frequency();
  const Vector<double> invLambda = frequency/C::c;
  // Find the offsets in polarization. 
  Vector<int> corrTypeL = vb.corrType().copy();
  Vector<int> corrTypeC = vb.corrType().copy();
  Vector<int> corrType = vb.corrType().copy();
  corrTypeL -= 9;
  corrTypeC -= 5;
  Cube<DComplex> dVis(4, nChan, nRow);
  
  for (unsigned int icomp=0;icomp<ncomponents;icomp++) {
    SkyComponent component=compList.component(icomp).copy();
    component.flux().convertUnit(Unit("Jy"));
    if(vb.polFrame()==MSIter::Linear) {
      component.flux().convertPol(ComponentType::LINEAR);
      corrType = corrTypeL;
    } else {
      component.flux().convertPol(ComponentType::CIRCULAR);
      corrType = corrTypeC;
    }
    
    uvw = uvw0.copy();
    rotateUVW(uvw, dphase, vb, component.shape().refDirection());
    dphase *= -(2.0 * std::numbers::pi);

    component.visibility(dVis, uvw, frequency);
  
    // Loop over all rows
    for (unsigned int r = 0; r < nRow; r++) {
      phaseMult = dphase(r);
      for (unsigned int chn = 0; chn < nChan; chn++) {
	phase = phaseMult * invLambda(chn);	
	Complex phasor(cos(phase), sin(phase));
	for (unsigned int pol=0; pol < npol; pol++) {
	  const DComplex& val = dVis(corrType(pol), chn, r);
	  modelData(pol, chn, r) += Complex(val.real(), val.imag()) * conj(phasor);
	}
      }
    }
  }
}



} //# NAMESPACE CASACORE - END

