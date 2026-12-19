//# UVMod.h: Definitions of interface for UV-modelling in calibrater
//# Copyright (C) 1996,1997,2000,2001,2002,2003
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
//# Correspondence concerning AIPS++ should be adressed as follows:
//#        Internet email: aips2-request@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//#

#ifndef SYNTHESIS_UVMOD_H
#define SYNTHESIS_UVMOD_H

#include <casacore/casa/aips.h>
#include <string>
#include <casacore/casa/Containers/Record.h>
#include <casacore/casa/BasicSL/Complex.h>
#include <casacore/casa/BasicSL/Constants.h>
#include <synthesis/MeasurementEquations/Iterate.h>
#include <msvis/MSVis/VisSet.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/Measures/MPosition.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <components/ComponentModels/ComponentType.h>
#include <components/ComponentModels/ComponentList.h>
#include <components/ComponentModels/SkyComponent.h>


namespace casacore { //# NAMESPACE CASACORE - BEGIN

// <summary> 
// VisCal: Model multiplicative errors for the <linkto class="VisEquation">VisEquation</linkto>
// </summary>

// <use visibility=export>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
//   <li> <linkto class="MeasurementComponents">MeasurementComponents</linkto> module
//   <li> <linkto class="VisSet">VisSet</linkto> module
//   <li> <linkto class="VisEquation">VisEquation</linkto> module
// </prerequisite>
//
// <etymology>
// VisCal describes an interface for multiplicative errors to be used in
// the <linkto class="VisEquation">VisEquation</linkto>. It is an Abstract Base Class: most methods
// must be defined in derived classes.
// </etymology>
//
// <synopsis> 
//
// See <linkto class="VisEquation">VisEquation</linkto> for definition of the
// Visibility Measurement Equation.
//
// The following examples illustrate how an VisCal can be
// used:
// <ul>
// <li> Simulation: random multiplicative gains of a certain scaling
// can be applied: <linkto class="SimVisCal">SimVisCal</linkto>
// <li> Time variable multiplicative errors: <linkto class="TimeVarVisCal">TimeVarVisCal</linkto>
// <li> Solvable time variable multiplicatiove errors: <linkto class="SolvableVisCal">SolvableVisCal</linkto>
// </ul>
// </synopsis> 
//
// <example>
// <srcblock>
//      // Read the VisSet from disk
//      VisSet vs("3c84.MS");
//
//      VisEquation ve(vs);
//
//      // Make an VisCal
//      PhaseScreenVisCal coac(vs);
//
//      // Correct the visset
//      ve.correct();
// </srcblock>
// </example>
//
// <motivation>
// The properties of an multiplicative component must be described
// for the <linkto class="VisEquation">VisEquation</linkto>.
// </motivation>
//
// <todo asof="97/10/01">
// </todo>

// **********************************************************
//  VisCal
//

class UVMod {
public:

  UVMod(VisSet& vs);
  
  virtual ~UVMod();

  inline int& nPar() { return nPar_; };

  void setModel(const ComponentType::Shape type, 
		const Vector<double> inpar,
		const Vector<bool> invary);
  
  bool modelfit(const int& maxiter, const std::string file);

  inline Vector<double>& par()  { return par_; };

protected:

  // Initial solving data
  void initSolve();

  // Calculate residuals (incl. diff'd) and chi2 
  virtual void residual();
  void chiSquare();

  // Internal solving methods
  void accGradHess();
  void solveGradHess(const bool& doCovar=false);
  bool updPar();
  bool setCompPar();
  void printPar(const int& iter);

  // Access to VisSet
  inline VisSet& vs() { return *vs_; };

  // Access to ComponentList
  inline ComponentList& cl() { return *cl_; };

  // Access to SkyComponents by id
  inline SkyComponent& skycomp(const unsigned int id) { return cl_->component(id); };

  // Access to current VisBuffer
  inline VisBuffer& svb() { return *svb_; };

  // Access to fieldId we are fitting for
  inline int& fitfld() { return fitfld_; };
  inline MDirection& pc() { return pc_; };

  // Accessors to current svb's (differentiated) Residuals
  inline Cube<DComplex>&    R()  { return R_; };
  inline Array<DComplex>&   dR() { return dR_; };

  // Access to chi2
  inline double& chiSq()     { return chiSq_; };
  inline double& lastChiSq() { return lastChiSq_; };
  inline double& sumWt()     { return sumWt_; };
  inline int&    nWt()       { return nWt_; };
  inline Vector<bool>& polWt()  { return polWt_; };

  // Access to parameters, & grad,hess,dp
  inline double&         lamb() { return lamb_; };
  inline Vector<double>& lastPar()  { return lastPar_; };
  inline Vector<double>& grad() { return grad_; };
  inline Vector<double>& lastGrad() { return lastGrad_; };
  inline Matrix<double>& hess() { return hess_; };
  inline Matrix<double>& lastHess() { return lastHess_; };
  inline Vector<double>& dpar() { return dpar_; };
  inline Vector<bool>&   vary() { return vary_; };
  inline int&            nVary() { return nVary_; };


private:
  
  // Associated VisSet (LOCAL)
  VisSet* vs_;

  // ComponentList  (LOCAL)
  ComponentList* cl_;

  // VisBuffer (from outside)
  VisBuffer* svb_;

  // FieldId in fit
  int fitfld_;

  // Phase center w.r.t. which modelfitting is done
  MDirection pc_;

  // Total Number of parameters
  int nPar_;

  // Residual/Differentiation caches
  Cube<DComplex>  R_;
  Array<DComplex> dR_;

  // Chi2, sum wts
  double chiSq_;
  double lastChiSq_;
  double sumWt_;
  int    nWt_;

  Vector<bool> polWt_;

  // Parameter storage
  Vector<double> par_;
  Vector<double> lastPar_;

  // Gradient, Hessian, par update
  double         lamb_;
  Vector<double> grad_;
  Vector<double> lastGrad_;
  Matrix<double> hess_;
  Matrix<double> lastHess_;
  Vector<double> dpar_;
  Vector<bool>   vary_;
  int            nVary_;

};

}
#endif
