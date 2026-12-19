//# VisCal.h: Definitions of interface for VisCal 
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
//# $Id: VisCal.h,v 1.10 2006/02/06 19:23:11 gmoellen Exp $

#ifndef SYNTHESIS_VISCAL_H
#define SYNTHESIS_VISCAL_H

#include <casacore/casa/aips.h>
#include <string>
#include <casacore/casa/Containers/Record.h>
#include <casacore/casa/BasicSL/Complex.h>
#include <casacore/casa/BasicSL/Constants.h>
#include <synthesis/MeasurementComponents/Mueller.h>
#include <synthesis/MeasurementComponents/Jones.h>
#include <calibration/CalTables/VisCalEnum.h>
#include <synthesis/MeasurementComponents/VisVector.h>
#include <msvis/MSVis/VisSet.h>

#include <msvis/MSVis/VisBuffGroupAcc.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN


// **********************************************************
//  VisCal
//

class VisCal {

  friend class SolvableVisJones;

public:

  // Allowed types of VisCal matrices - 'correct' order
  //  enum Type{UVMOD,Mf,M,K,B,G,D,C,E,P,T,EP,F};
  enum Type{Test=0,ANoise,M,KAntPos,K,B,G,J,D,X,C,P,E,T,F,A,ALL};

  // Enumeration of parameter types (Complex, Real, or Both)
  enum ParType{Co,Re,CoRe};

  static std::string nameOfType(Type type) {
    switch (type) {
    case ANoise: return "ANoise";
    case M: return "M";
    case K: return "K";
    case B: return "B";
    case J: return "J";
    case D: return "D";
    case X: return "X";
    case C: return "C";
    case P: return "P";
    case E: return "E";
    case T: return "T";
    case F: return "F";
    case A: return "A";
    default: return "0";
    }
  }

  VisCal(VisSet& vs);
  
  VisCal(const int& nAnt);
  
  virtual ~VisCal();

  // Return the type of this calibration matrix (actual type of derived class).
  //    (Must be implemented in specializations!)
  virtual Type type()=0;

  // Return type name as string
  virtual std::string typeName()     { return "Unknown VisCal"; };
  virtual std::string longTypeName() { return "Unknown VisCal"; };

  // Return the parameter type (nominally complex)
  virtual VisCalEnum::VCParType parType() { return VisCalEnum::COMPLEX; };

  // Number of pars per ant/bln
  //    (Must be implemented in specializations!)
  virtual int nPar()=0;

  // Report calibration availability per spw
  //  (always True for non-tabular?)
  virtual Vector<bool> spwOK() { return Vector<bool>(nSpw(),true); };

  // Frequency-dependent Parameters?  Nominally not.
  virtual bool freqDepPar() { return false; };

  // Number of par channels in current spw
  inline const int& nChanPar() const { return nChanPar_[currSpw_]; };
  
  // Frequency-dependent Matrices?  Nominally same as freqDepPar.
  virtual bool freqDepMat() { return freqDepPar(); };

  // Matrices time-dependent per parameter set (nominally no)
  virtual bool timeDepMat() { return false; };

  // Is this calibration matrix to be applied?
  inline bool isApplied() {return applied_;};

  // Is this solveable? (never via this interface)
  virtual bool isSolvable() {return false;};

  // Return the time interval over which this calibration is constant
  inline virtual double& interval() {return interval_;}

  // Set the application parameters
  virtual void setApply();
  virtual void setApply(const Record& apply);

  // Apply info/params, suitable for logging
  virtual std::string applyinfo();

  // simulation params - for a VC, sim is apply; for a SVC this will get 
  // overriden
  inline virtual std::string siminfo() { return applyinfo(); };

  // Trigger calibration of weights
  inline bool& calWt() { return calWt_; };

  // Apply calibration to data in VisBuffer (correct Data or corrupt Model)
  //  (in-place versions)
  virtual void correct(VisBuffer& vb,bool avoidACs=true);
  virtual void corrupt(VisBuffer& vb);
  // Apply calibration to data in VisBuffer; 
  //  (alternate output versions)
  virtual void correct(VisBuffer& vb, Cube<Complex>& Vout,bool avoidACs=true);
  virtual void corrupt(VisBuffer& vb, Cube<Complex>& Mout);

  // Report the state
  virtual void state();

  virtual void currMetaNote();

  // Set the print level
  inline void setPrtlev(const int& prtlev) { prtlev_=prtlev; };

  // Baseline index from antenna indices: (assumes a1<=a2 !!)
  inline int blnidx(const int& a1,
		    const int& a2) { return  a1*nAnt() - a1*(a1+1)/2 + a2; };

  inline std::string& extraTag() { return extratag_; };
 
protected:

  // Set applied state flag
  inline void setApplied(const bool& flag) {applied_=flag;};

  inline std::string& msName() { return msName_; };

  // General Shape Info 
  inline int& nSpw() { return nSpw_; };
  inline int& nAnt() { return nAnt_; };
  inline int& nBln() { return nBln_; };

  // The number of sets of parameters under consideration
  virtual int& nElem()=0;

  // Number of Calibration matrices on ant/bln axis
  virtual int nCalMat()=0;

  // Access to current vb
  inline const VisBuffer& vb() { return *vb_; };

  // Current in-focus spw
  inline int& currSpw() { return currSpw_; };

  // Current coords
  inline double& lastTime()                { return lastTime_(currSpw()); };
  inline double& currTime()                { return currTime_(currSpw()); };
  inline int&    currField()               { return currField_(currSpw()); };
  inline Vector<double>& currFreq()        { return currFreq_; };

  inline double& refTime()                 { return refTime_; };
  inline double& refFreq()                 { return refFreq_; };

  // Current spectral shapes
  inline int& nChanPar()              { return nChanPar_[currSpw_]; };
  inline int& nChanMat()              { return nChanMat_[currSpw_]; };
  inline int& startChan()             { return startChan_[currSpw_];};
  inline Vector<int>& nChanParList()  { return nChanPar_; };
  inline Vector<int>& nChanMatList()  { return nChanMat_; };
  inline Vector<int>& startChanList() { return startChan_;};

  // Access to matrix renderings of Visibilities
  inline VisVector& V() { return (*V_[currSpw()]); };

  // Access to current solution parameters and matrices
  inline virtual Cube<Complex>& currCPar()  {return (*currCPar_[currSpw()]);};
  inline virtual Cube<float>&   currRPar()  {return (*currRPar_[currSpw()]);};
  inline virtual Cube<bool>&    currParOK() {return (*currParOK_[currSpw()]);};

  // Validation of calibration parameters
  inline void invalidateP() {PValid_(currSpw())=false;};
  inline void validateP()   {PValid_(currSpw())=true;};
  inline bool PValid()      {return PValid_(currSpw());};

  // Invalidate cal matrices generically 
  virtual void invalidateCalMat()=0;

  // Access to weight-scaling factors
  inline Matrix<float>& currWtScale() { return (*currWtScale_[currSpw()]); };

  // Row-by-row apply to a Cube<Complex> (generic)
  virtual void applyCal(VisBuffer& vb, Cube<Complex>& Vout,
			bool avoidACs=true)=0;

  // Synchronize "gains" with a VisBuffer or another VisCal
  virtual void syncCal(const VisBuffer& vb,
		       const bool& doInv=false);
  virtual void syncCal(VisCal& vc);

  // Set internal meta data from a VisBuffer or another VisCal
  void syncMeta(const VisBuffer& vb);
  void syncMeta(VisCal& vc);

  void syncMeta(const int& spw,
		const double& time,
		const int& field,
		const Vector<double>& freq,
		const int& nchan);

  // Set the calibration matrix channelization
  void setCalChannelization(const int& nChanDat);

  // Test for need of new calibration
  void checkCurrCal();

  // Synchronize "gains" with current meta-data
  virtual void syncCal(const bool& doInv=false);

  // Sync parameters for current meta data
  virtual void syncPar();

  // Calculate Mueller parameters by some means 
  virtual void calcPar();

  // Sync matrices generically for current meta data 
  virtual void syncCalMat(const bool& doInv=false)=0;

  // Return print (cout) level
  inline int& prtlev() { return prtlev_; };


private:

  // Defalt ctor is private
  VisCal();

  // Initialize pointers, etc.
  void initVisCal();

  // Delete pointers
  void deleteVisCal();

  // Associated MS name
  std::string msName_;
  
  // Number of Spectral windows
  int nSpw_;

  // Number of antennas
  int nAnt_;

  // Number of baselines
  int nBln_;

  // Pointer to the current vb
  const VisBuffer* vb_;

  // Current synchronized spw
  int currSpw_;

  // Current indices
  Vector<double> currTime_;
  Vector<int> currField_;
  Vector<double> currFreq_;
  Vector<double> lastTime_;
  double refTime_;
  double refFreq_;

  // Channel counts
  Vector<int> nChanPar_, nChanMat_;
  Vector<int> startChan_;

  // Solution timescale (context-dependent)
  double interval_;

  // Application flag
  bool applied_;

  // In-focus channel for single-chan solves on multi-chan data
  int focusChan_;

  // VisVector wrapper (per Spw)
  Block<VisVector*> V_;

  // Current parameters
  Block<Cube<Complex>*>  currCPar_;   // [nSpw](nPar,nChanPar,nElm)
  Block<Cube<float>*>    currRPar_;   // [nSpw](nPar,nChanPar,nElm)
  Block<Cube<bool>*>     currParOK_;  // [nSpw](nPar,nChanPar,nElm)

  // Paremeter validity
  Vector<bool> PValid_;

  // Trigger calibration of weights
  bool calWt_;

  // Weight scale factors
  Block<Matrix<float>*> currWtScale_;  // [nSpw](nPar,nElm)

  // Print level
  int prtlev_;

  std::string extratag_;  // e.g. to tag as noise scale


};


// **********************************************************
//  VisMueller
//

class VisMueller : virtual public VisCal {

public:

  // Constructor
  VisMueller(VisSet& vs);

  VisMueller(const int& nAnt);

  virtual ~VisMueller();

  // Mueller matrix type (must be implemented in Mueller specializations!)
  virtual Mueller::MuellerType muellerType()=0;  

  // Report the state
  virtual void state();

protected:

  // Total number of parameter sets required
  virtual int& nElem() { return nBln(); };

  // Number of Cal Matrices to form on baseline axis
  //  (Mueller, apply context: nBln())
  virtual int nCalMat() { return nBln(); };

  // Are the parameters the matrix elements? 
  //   (or is a non-trivial calculation required?)
  //    (Must be implemented in specializations!)
  virtual bool trivialMuellerElem()=0;

  // Are we applying via Mueller multiplication?
  //   (necessarily True for native Muellers)
  virtual bool applyByMueller() { return true; };

  // Access to matrix renderings of Muellers
  inline Mueller& M()   { return (*M_[currSpw()]); };

  // Access to current matrices
  inline Cube<Complex>& currMElem()   {return (*currMElem_[currSpw()]);};
  inline Cube<bool>&    currMElemOK() {return (*currMElemOK_[currSpw()]);};

  // Invalidate cal matrices generically (at this level, just Mueller)
  inline virtual void invalidateCalMat() { invalidateM(); };

  // Validation of Mueller matrices (for currSpw)
  inline void invalidateM() {MValid_(currSpw())=false;};
  inline void validateM()   {MValid_(currSpw())=true;};
  inline bool MValid()      {return MValid_(currSpw());};

  // Row-by-row apply to a Cube<Complex> (applyByMueller override)
  virtual void applyCal(VisBuffer& vb, Cube<Complex>& Vout,
			bool avoidACs=true);

  // Sync matrices for current meta data (Mueller override)
  virtual void syncCalMat(const bool& doInv=false);

  // Sync Mueller matrix elements for current parameters
  virtual void syncMueller(const bool& doInv=false);

  // Calculate an ensemble of Mueller matrices (all baselines, channels)
  virtual void calcAllMueller();

  // Calculate a single Mueller matrix by some means
  virtual void calcOneMueller(Vector<Complex>& mat, Vector<bool>& mOk,
			      const Vector<Complex>& par, const Vector<bool>& pOk);

  // Invert Mueller matrices
  virtual void invMueller();

  // Create Mueller matrix algebra interface
  void createMueller();
 
  // Synchronize weight scale factors
  virtual void syncWtScale();

  // Update the wt vector for a baseline
  virtual void updateWt(Vector<float>& wt,const int& a1,const int& a2);


private:

  // Default ctor is private
  VisMueller();

  // Init VisMueller pointers, etc.
  void initVisMueller();

  // Delete the this* caches
  void deleteVisMueller();

  // Mueller algebra wrapper (per Spw)
  Block<Mueller*> M_;

  // Current Mueller matrix elements
  Block<Cube<Complex>*> currMElem_;    // [nSpw]([1,2,4,16],nChanMat,nBln)
  Block<Cube<bool>*>    currMElemOK_;  // [nSpw]([1,2,4,16],nChanMat,nBln)

  // Mueller validity
  Vector<bool> MValid_;

};


// **********************************************************
//  VisJones
//

class VisJones : virtual public VisMueller {

  friend class SolvableVisJones;

public:

  // Constructor
  VisJones(VisSet& vs);

  VisJones(const int& nAnt);

  virtual ~VisJones();

  // What kind of Mueller matrices should we use?  
  //   (A function of the jonesType and target data shape)
  virtual Mueller::MuellerType muellerType();

  // What kind of Jones matrix are we?  
  //    (Must be implemented in specializations!)
  virtual Jones::JonesType jonesType()=0; 

  // Report the state
  virtual void state();

protected:

  // Number of parameter sets is number of antennas
  inline virtual int& nElem() { return nAnt(); };

  // Number of Cal Matrices to form on antenna axis
  //  (Jones, apply context: nAnt())
  virtual int nCalMat() { return nAnt(); };

  // Jones matrices can never be trivial Muellers!
  virtual bool trivialMuellerElem() { return false; };

  // Are the parameters the Jones matrix elements?
  //   (or is a non-trivial calculation required?)
  //    (Must be implemented in specializations!)
  virtual bool trivialJonesElem()=0;

  // Are we applying via Mueller or Jones multiplication?
  //   (probably by Jones for native Jones?)
  virtual bool applyByMueller() { return false; };
  virtual bool applyByJones()   { return true; };

  // Access to matrix renderings of Jones matrices
  inline Jones& J1() { return *J1_[currSpw()]; };
  inline Jones& J2() { return *J2_[currSpw()]; };

  // Access to Jones matrix element array
  inline Cube<Complex>& currJElem() {return (*currJElem_[currSpw()]);};
  inline Cube<bool>& currJElemOK()  {return (*currJElemOK_[currSpw()]);};

  // Invalidate cal matrices generically (at this level, both Mueller and Jones)
  inline virtual void invalidateCalMat() { invalidateM(); invalidateJ(); };

  // Validation of Jones matrices
  inline void invalidateJ() {JValid_(currSpw())=false;};
  inline void validateJ()   {JValid_(currSpw())=true;};
  inline bool JValid()      {return JValid_(currSpw());};

  // Row-by-row apply to a Cube<Complex> (applyByJones override)
  virtual void applyCal(VisBuffer& vb, Cube<Complex>& Vout,
			bool avoidACs=true);

  // Sync matrices for current meta data (VisJones override)
  virtual void syncCalMat(const bool& doInv=false);

  // Calculate an ensemble of Mueller matrices (all baselines, channels)
  //  (only meaningful if applyByMueller()=T)
  virtual void calcAllMueller();

  // Synchronize current Jones matrices
  virtual void syncJones(const bool& doInv=false);

  // Calculate an ensemble of Jones matrices (all antennas, channels)
  virtual void calcAllJones();

  // Calculate a single Jones matrix by some means from parameters
  virtual void calcOneJones(Vector<Complex>& mat, Vector<bool>& mOk,
			    const Vector<Complex>& par, const Vector<bool>& pOk );

  // Invert Jones matrices
  virtual void invJones();

  // Create Jones interface
  void createJones();

  // Synchronize weight scale factors
  virtual void syncWtScale();

  // Update the wt vector for a baseline
  virtual void updateWt(Vector<float>& wt,const int& a1,const int& a2);

private:

  // Default ctor is private
  VisJones();

  // Init VisJones pointers
  void initVisJones();

  // Delete the this* caches
  void deleteVisJones();

  // Jones algebra wrapper (per Spw)
  Block<Jones*> J1_;
  Block<Jones*> J2_;

  // Current Jones matrix-element arrays
  Block<Cube<Complex>*> currJElem_;    // [nSpw](nJElem,nChanMat,nAnt)
  Block<Cube<bool>*>    currJElemOK_;  // [nSpw](nJElem,nChanMat,nAnt)

  // Jones validity, per spw
  Vector<bool> JValid_;


};

} //# NAMESPACE CASACORE - END

#endif
