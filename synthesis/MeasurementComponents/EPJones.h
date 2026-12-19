//# EPJones.h: Declaration of EPJones (Solvable)VisCal type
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

#ifndef SYNTHESIS_EPJONES_H
#define SYNTHESIS_EPJONES_H

#include <casacore/casa/aips.h>
#include <string>
#include <casacore/casa/Containers/Record.h>
#include <casacore/casa/BasicSL/Complex.h>
#include <synthesis/MeasurementComponents/SolvableVisCal.h>
#include <synthesis/MeasurementComponents/nPBWProjectFT.h>
#include <synthesis/MeasurementComponents/PBMosaicFT.h>
#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/ImageInfo.h>
#include <synthesis/MeasurementEquations/StokesImageUtil.h>
#include <msvis/MSVis/VisSet.h>
#include <casacore/casa/OS/Timer.h>
namespace casacore { //# NAMESPACE CASACORE - BEGIN

// Forward declaration
  class VisEquation;
  class nPBWProjectFT;
  class PBMosaicFT;

// **********************************************************
//  EPJones (pointing errors)
//

class EPJones : public SolvableVisJones {
public:

  // Constructor
  EPJones(VisSet& vs);
	 //  {throw(AipsError("Use the constructor EPJones(VisSet&, MeasurementSet&) instead"));};
  EPJones(VisSet& vs, MeasurementSet& ms);
  //   EPJones(const Int& nAnt);  // NYI

  virtual ~EPJones();

  // Return the type enum
  virtual Type type() { return VisCal::E; };

  // Return type name as string
  virtual std::string typeName()     { return "EP Jones"; };
  virtual std::string longTypeName() { return "EP Jones (pointing errors)"; };

  // Type of Jones matrix according to nPar()
  Jones::JonesType jonesType() { return Jones::Diagonal; };
  
  virtual VisCalEnum::VCParType parType() { return setParType(VisCalEnum::REAL);};

  // Specialized access to pointing parameters (no chan axis)
  Cube<float>& loadPar();

  virtual void setModel(const std::string& modelImage);
  // Set the solving parameters
  virtual void setSolve();
  virtual void setSolve(const Record& solve);
  virtual void setNiter(const int& niter) {niter_p=niter;}
  virtual void setTolerance(const float& tol) {tolerance_p = tol;}
  virtual void setGain(const float& gain) {gain_p = gain;}

  // Arrange to apply (corrupt only)
  using SolvableVisCal::setApply;
  virtual void setApply(const Record& applypar);

  // Apply calibration to a VisBuffer 
  virtual void applyCal(VisBuffer& vb, 
			Cube<Complex>& Mout);

  // Differentiate a VisBuffer w.r.t. pointng parameters
  //
  // These effectively compute residuals and derivatives for
  // a time-averaged VisBuffer
  //
  virtual void differentiate(VisBuffer& vb,
			     Cube<Complex>& Mout,
			     Array<Complex>& dMout,
			     Matrix<bool>& Mflg);
  // Differentiate a VisBuffer w.r.t. pointng parameters
  virtual void differentiate(VisBuffer& vb,
			     VisBuffer& dvb0,
			     VisBuffer& dvb1,
			     Matrix<bool>& Mflg);
  //
  // This one averages the residuals and the derivatives in time.
  //
  virtual void diffResiduals(VisIter& vi, VisEquation& ve,
			    VisBuffer& residuals, 
			    VisBuffer& dVr1, 
			    VisBuffer& dVr2, 
			    Matrix<bool>& flags);
  // Guess (throws error because we don't yet solve for this)
  virtual void guessPar(VisBuffer& vb);
  virtual void guessPar() {pointPar_=0;}
  
  virtual Cube<float>& solveRPar() {return pointPar_;}
  virtual void setRPar(Cube<float>& val) {pointPar_.resize(val.shape());pointPar_=val;}
  virtual void setRPar(double val) {pointPar_=val;}
  
  //  virtual void keep(const Int& slot);

  virtual bool normalizable() { return false; };

  //  virtual BaseCalSet& cs() {return *rcs_;};
  virtual void keep(const int& slot);
  
  inline virtual CalSet<float>& rcs() {return *rcs_;};

  virtual void inflate(const Vector<int>& nChan,
		       const Vector<int>& startChan,
		       const Vector<int>& nSlot);
  void initSolve(VisSet& vs);
  void initSolvePar();
  void store();
  void store(const std::string& table,const bool& append);
  bool verifyForSolve(VisBuffer& vb);
  virtual void postSolveMassage(const VisBuffer&);
  virtual void selfGatherAndSolve(VisSet& vs,VisEquation& ve);
  virtual bool useGenericGatherForSolve() { return false; };
  virtual float printFraction(const int& ) {return 0.1;};
  Array<float> getOffsets(const int& spw) {return rcs().par(spw);}
  Array<double> getTime(const int& spw) {return rcs().time(spw);}
  void nearest(const double time, Array<float>& vals);
  void printRPar();  

protected:

  // EP has a pair of real parameters per feed
  virtual int nPar() { return 4; };

  // Jones matrix elements are NOT trivial
  virtual bool trivialJonesElem() { return false; };

  // Fill-in a complex grid with the image values in prepration for 
  // computing it's FT
  virtual void makeComplexGrid(TempImage<Complex>& Grid, 
					PagedImage<float>& ModelImage,
					VisBuffer& vb);
  void printActivity(const int slotNo, const int fieldId, const int spw, const int nSolutions);
  //  inline virtual CalSet<Float> rcs() {return *cs_;}

private:

  // Local Matrix for referencing pointing pars in a convenient way
  Cube<float>  pointPar_;
  nPBWProjectFT *pbwp_p;
  //  PBMosaicFT *pbwp_p;
  MeasurementSet *ms_p;
  VisSet *vs_p;
  //  Array<Float> azOff, elOff;
  TempImage<Complex> targetVisModel_;
  CalSet<float> *rcs_;
  double maxTimePerSolution, minTimePerSolution, avgTimePerSolution;
  Timer timer;
  Vector<int> polMap_p;
  float tolerance_p, gain_p;
  int niter_p;
};





} //# NAMESPACE CASACORE - END

#endif

