//# KJones.h: Declaration of delay-like (geometry) calibration types
//# Copyright (C) 1996,1997,2000,2001,2002,2003,2011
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

#ifndef SYNTHESIS_KJONES_H
#define SYNTHESIS_KJONES_H

#include <casacore/casa/aips.h>
#include <string>
#include <synthesis/MeasurementComponents/StandardVisCal.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

// Forward declarations

// K Jones provides support for SBD delays
class KJones : public GJones {
public:

  // Constructor
  KJones(VisSet& vs);
  KJones(const int& nAnt);

  virtual ~KJones();

  // Local setApply to enforce calWt=F for delays
  virtual void setApply(const Record& apply);
  using GJones::setApply;

  // Local setSolve (traps lack of refant)
  virtual void setSolve(const Record& solve);
  using GJones::setSolve;

  // Return the type enum
  virtual Type type() { return VisCal::K; };

  // Return type name as string
  virtual std::string typeName()     { return "K Jones"; };
  virtual std::string longTypeName() { return "K Jones (single-band delay)"; };

  // Type of Jones matrix according to nPar()
  virtual Jones::JonesType jonesType() { return Jones::Diagonal; };

  // Freq dependence (delays)
  virtual bool freqDepPar() { return false; };
  virtual bool freqDepMat() { return true; };

  // Default parameter value
  virtual Complex defaultPar() { return Complex(0.0); };

  // Type-specific specify
  virtual void specify(const Record& specify);

  // This type is not yet accumulatable
  virtual bool accumulatable() { return false; };

  // This type is not yet smoothable
  virtual bool smoothable() { return false; };

  // Calculate phase(chan) from delay
  virtual void calcAllJones();

  // Delay to phase calculator
  //  virtual void calcOneJones(Vector<Complex>& mat, Vector<Bool>& mOk, 
  //                            const Vector<Complex>& par, const Vector<Bool>& pOk );


  // Hazard a guess at parameters
  virtual void guessPar(VisBuffer& vb) {};

  // K now uses generic gather, but solves for itself per solution
  virtual bool useGenericGatherForSolve() { return true; };
  virtual bool useGenericSolveOne() { return false; }

  // This is the old self-directed gather/solve
  virtual void selfGatherAndSolve(VisSet& vs, VisEquation& ve);

  // Override G here; nothing to do for K, for now
  virtual void globalPostSolveTinker() {};


protected:

  // K has two "real" parameters
  virtual int nPar() { return 2; };

  // Jones matrix elements are trivial
  virtual bool trivialJonesElem() { return false; };

  // dG/dp are trivial
  virtual bool trivialDJ() { return false; };

  // Initialize trivial dJs
  virtual void initTrivDJ() {};

  // Local implementation of selfSolveOne (generalized signature)
  virtual void selfSolveOne(VisBuffGroupAcc& vbga);

  // FFT solver for on VB
  virtual void solveOneVB(const VisBuffer& vb);

  // Reference frequencies
  Vector<double> KrefFreqs_;

private:

  
};

// (sbd) K for cross-hand solve
class KcrossJones : public KJones {
public:

  // Constructor
  KcrossJones(VisSet& vs);
  KcrossJones(const int& nAnt);

  virtual ~KcrossJones();

  // Return type name as string
  virtual std::string typeName()     { return "Kcross Jones"; };
  virtual std::string longTypeName() { return "Kcross Jones (single-band cross delay)"; };

  // By definition, we consider cross-hands
  virtual bool phandonly() { return false; };

protected:

  // FFT solver for on VB, that collapses baselines and cross-hands first
  virtual void solveOneVB(const VisBuffer& vb);

};


// KMBD Jones provides support for multi-band delays
class KMBDJones : public KJones {
public:

  // Constructor
  KMBDJones(VisSet& vs);
  KMBDJones(const int& nAnt);

  virtual ~KMBDJones();

  // Return the type enum
  virtual Type type() { return VisCal::K; };

  // Return type name as string
  virtual std::string typeName()     { return "KMBD Jones"; };
  virtual std::string longTypeName() { return "KMBD Jones (multi-band delay)"; };

 
};



class KAntPosJones : public KJones {
public:

  // Constructor
  KAntPosJones(VisSet& vs);
  KAntPosJones(const int& nAnt);

  virtual ~KAntPosJones();

  // Return the type enum
  virtual Type type() { return VisCal::KAntPos; };

  // Return type name as string
  virtual std::string typeName()     { return "KAntPos Jones"; };
  virtual std::string longTypeName() { return "KAntPos Jones (antenna position errors)"; };

  // This is a scalar Jones matrix
  virtual Jones::JonesType jonesType() { return Jones::Scalar; };

  virtual bool timeDepMat() { return true; };

  // Local setApply to enforce spwmap=0 for all spw
  virtual void setApply(const Record& apply);
  using KJones::setApply;

  // Type-specific specify
  virtual void specify(const Record& specify);

  // Calculate phase(chan) from delay
  virtual void calcAllJones();

protected:

  // AntPos has three "real" parameters (dBx, dBy, dBz)
  virtual int nPar() { return 3; };

  // Jones matrix elements are not trivial
  virtual bool trivialJonesElem() { return false; };

  // dG/dp are not trivial
  virtual bool trivialDJ() { return false; };

  // Initialize trivial dJs
  virtual void initTrivDJ() {};

private:
  
  // Some info from the MS we need for Measures work
  ArrayMeasColumn<MDirection> dirmeas_p;
  std::string epochref_p;

};

} //# NAMESPACE CASACORE - END

#endif
