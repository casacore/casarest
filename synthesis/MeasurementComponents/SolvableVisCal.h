//# SolvableVisCal.h: Definitions of interface for SolvableVisCal 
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

#ifndef SYNTHESIS_SOLVABLEVISCAL_H
#define SYNTHESIS_SOLVABLEVISCAL_H

#include <casacore/casa/aips.h>
#include <string>
#include <casacore/casa/Containers/Record.h>
#include <casacore/casa/BasicSL/Complex.h>
#include <casacore/casa/BasicSL/Constants.h>
#include <synthesis/MeasurementComponents/VisCal.h>
#include <synthesis/MeasurementComponents/CalCorruptor.h>
#include <synthesis/MeasurementComponents/Mueller.h>
#include <synthesis/MeasurementComponents/Jones.h>
#include <synthesis/MeasurementComponents/VisVector.h>
#include <synthesis/MeasurementComponents/SynthesisError.h>
#include <calibration/CalTables/CalSet.h>
#include <calibration/CalTables/CalSetMetaInfo.h>
#include <calibration/CalTables/CalInterp.h>
#include <calibration/CalTables/VisCalEnum.h>
#include <msvis/MSVis/VisSet.h>
#include <msvis/MSVis/CalVisBuffer.h>
#include <msvis/MSVis/VisBuffGroupAcc.h>

#include <casacore/casa/Logging/LogMessage.h>
#include <casacore/casa/Logging/LogSink.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/OS/Timer.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN


// **********************************************************
//  SolvableVisCal
//

// Forward
class VisEquation;

class SolvableVisCal : virtual public VisCal {
public:

  SolvableVisCal(VisSet& vs);
  
  SolvableVisCal(const int& nAnt);

  virtual ~SolvableVisCal();

  // Access to user-supplied parameters
  inline std::string&      calTableName()   { return calTableName_; };
  inline std::string&      calTableSelect() { return calTableSelect_; };
  inline bool&        append()         { return append_; };
  inline std::string&      tInterpType()    { return tInterpType_; };
  inline std::string&      fInterpType()    { return fInterpType_; };
  inline Vector<int>& spwMap()         { return spwMap_; };
  inline int&         refant()         { return refant_; };
  inline int&         minblperant()    { return minblperant_; };
  inline std::string&      apmode()         { return apmode_; };
  inline std::string&      solint()         { return solint_; };
  inline double&      preavg()         { return preavg_; };
  inline bool&        solnorm()        { return solnorm_;};
  inline float&       minSNR()         { return minSNR_; };

  inline std::string&      combine()        { return combine_; };
  inline bool         combspw()        { return (upcase(combine_).find("SPW") != std::string::npos); };
  inline bool         combfld()        { return (upcase(combine_).find("FIELD") != std::string::npos); };
  inline bool         combscan()       { return (upcase(combine_).find("SCAN") != std::string::npos); };

  // Total number of (complex) parameters per solve
  //  (specialize to jive with ant- or bln-basedness, etc.)
  virtual int nTotalPar()=0;

  // Report if calibration available for specified spw
  //  (if no CalInterp available, assume True)
  virtual Vector<bool> spwOK() {
    return cint_ ? ci().spwOK() : Vector<bool>(nSpw(),true); };

  void setSpwOK() {
    if (cs_) cs().setSpwOK();
    if (cint_) ci().setSpwOK(); }

  // Use generic data gathering mechanism for solve
  virtual bool useGenericGatherForSolve() { return true; };

  // Use generic solution engine for a single solve
  //  (usually inside the generic gathering mechanism)
  virtual bool useGenericSolveOne() { return useGenericGatherForSolve(); };

  // Solve for point-source X or Q,U?
  //  nominally no (0)
  virtual int solvePol() { return 0; };

  // Does normalization by MODEL_DATA commute with this VisCal?
  //   (if so, permits pre-solve time-averaging)
  virtual bool normalizable()=0;

  // Is this type capable of accumulation?  (nominally no)
  virtual bool accumulatable() { return false; };

  // Is this type capable of smoothing?  (nominally no)
  virtual bool smoothable() { return false; };

  // Should only parallel-hands be used in solving?
  //  (generally no (default=False), but GJones and related
  //   will override, and eventually this will be a user-set-able
  //   parameter)
  virtual bool phandonly() { return false; }

  // Access to focus channel
  inline int&         focusChan()      { return focusChan_; };

  // Is this ready to solve?
  inline bool isSolved() {return solved_;};

  // Is this solveable? (via this interface, nominally yes)
  virtual bool isSolvable() {return true;};

  // Set the application parameters 
  virtual void setApply();
  virtual void setApply(const Record& apply);
  virtual void setModel(const std::string& )
  {throw(SynthesisError("Internal error: setModel() not yet supported for non EPJones type."));};

  // Report apply info/params, e.g. for logging
  virtual std::string applyinfo();

  // Set the solving parameters
  virtual void setSolve();
  virtual void setSolve(const Record& solve);

  // Report solve info/params, e.g., for logging
  virtual std::string solveinfo();

  // Arrange for accumulation
  virtual void setAccumulate(VisSet& vs,
			     const std::string& table,
			     const std::string& select,
			     const double& t,
			     const int& refAnt=-1);

  // Default value for parameters
  virtual Complex defaultPar() { return Complex(1.0); };

  // Arrange to build a cal table from specified values
  virtual void setSpecify(const Record& specify);

  // Fill a caltable with specified values
  virtual void specify(const Record& specify);

  // Size up the solving arrays, etc.  (supports combine)
  virtual int sizeUpSolve(VisSet& vs, Vector<int>& nChunkPerSol);

  // Initialize internal shapes for solving
  void initSolve(VisSet& vs);

  // Inflate the pristine CalSet (from VisSet info)
  void inflate(VisSet& vs, const bool& fillMeta=false);

  // Inflate the pristine CalSet (generically)
  void inflate(const Vector<int>& nChanDat,
	       const Vector<int>& startChanDat,
	       const Vector<int>& nSlot);

  // Hazard a guess at the parameters (solveCPar) given the data
  virtual void guessPar(VisBuffer& vb)=0;

  // Access to current solution parameters and matrices
  inline virtual Cube<Complex>& solveCPar()   {return (*solveCPar_[currSpw()]);};
  inline virtual Cube<float>&   solveRPar()   {return (*solveRPar_[currSpw()]);};
  inline virtual Cube<bool>&    solveParOK()  {return (*solveParOK_[currSpw()]);};
  inline virtual Cube<float> &  solveParErr() {return (*solveParErr_[currSpw()]);};
  inline virtual Cube<float> &  solveParSNR() {return (*solveParSNR_[currSpw()]);};

  // Access to source pol parameters
  inline Vector<Complex>& srcPolPar() { return srcPolPar_; };

  // Synchronize the meta data with a solvable VisBuffer
  //   (returns False if VisBuffer has no valid data)
  bool syncSolveMeta(VisBuffer& vb, const int& fieldId);
  bool syncSolveMeta(VisBuffGroupAcc& vbga);

  // If apmode() is "A", convert vb's visibilities to amp + 0i.
  // If it is "P", convert them to phase + 0i.
  // Otherwise (i.e. "AP"), leave them alone.
  virtual void enforceAPonData(VisBuffer& vb);

  // Verify VisBuffer data sufficient for solving (wts, etc.)
  virtual bool verifyConstraints(VisBuffGroupAcc& vbag);
  virtual bool verifyForSolve(VisBuffer& vb);
  
  // Self- gather and/or solve prototypes
  //  (triggered by useGenericGatherForSolve=F or useGenericSolveOne=F; 
  //   must be overridden in derived specializations)
  virtual void selfGatherAndSolve(VisSet& vs, VisEquation& ve);
  virtual void selfSolveOne(VisBuffGroupAcc& vs);

  // Set up data and model for pol solve
  void setUpForPolSolve(VisBuffer& vb);

  // Differentiate VB model w.r.t. Cal  parameters (no 2nd derivative yet)
  virtual void differentiate(CalVisBuffer& cvb)=0;
  virtual void differentiate(VisBuffer& vb,        
			     Cube<Complex>& V,     
			     Array<Complex>& dV,
			     Matrix<bool>& Vflg)=0;
  virtual void differentiate(VisBuffer& ,          // vb.visCube() has the obs. data.  vb.modelVisCube() will receive the residuals
                             VisBuffer&   ,       // 1st. Derivative w.r.t. first parameter
                             VisBuffer& ,         // 1st. Derivative w.r.t. second parameter
                             Matrix<bool>& ){ throw(AipsError("Invalid use of differentiate(vb,dV0,dv1)")); };


  // Differentiate VB model w.r.t. Source parameters
  virtual void diffSrc(VisBuffer& vb,        
		       Array<Complex>& dV)=0;

  // Update solve parameters incrementally (additive)
  virtual void updatePar(const Vector<Complex> dCalPar,const Vector<Complex> dSrcPar);

  // Form solution SNR
  virtual void formSolveSNR();

  // Apply SNR threshold
  virtual void applySNRThreshold();

  // Apply refant (implemented in SVJ)
  virtual void reReference()=0;

  // Accumulate another VisCal onto this one
  virtual void accumulate(SolvableVisCal* incr,
			  const Vector<int>& fields)=0;

  virtual void smooth(Vector<int>& fields,
		      const std::string& smtype,
		      const double& smtime);

  // Report solved-for QU
  virtual void reportSolvedQU();

  // File the current solved solution into a slot in the CalSet
  virtual void keep(const int& slot);

  // Post solve tinkering (generic version)
  virtual void globalPostSolveTinker();

  // Divide all solutions by their amplitudes
  virtual void enforceAPonSoln();

  // Normalize a solution (generic implementation)
  virtual void normalize();

  // Determine and apply flux density scaling
  virtual void fluxscale(const Vector<int>& refFieldIn,
			 const Vector<int>& tranFieldIn,
			 const Vector<int>& inRefSpwMap,
			 const Vector<std::string>& fldNames,
			 Matrix<double>& fluxScaleFactor)=0;

  // Tell the CalSet to write a CalTable
  virtual void store();
  void store(const std::string& tableName,const bool& append);

  // Report state:
  inline virtual void state() { stateSVC(true); };
  inline virtual int nSlots(int spw)
  {
    int nslots=0;
    if (parType() == VisCalEnum::COMPLEX) nslots=cs().nTime(spw);
    else if (parType() == VisCalEnum::REAL) nslots=rcs().nTime(spw);
    return nslots;
  };
  virtual VisCalEnum::VCParType setParType(VisCalEnum::VCParType type) 
  {parType_ = type;return (VisCalEnum::VCParType)parType_;};
  virtual void currMetaNote();

  virtual void listCal(const Vector<int> ufldids, const Vector<int> uantids,
		       const Matrix<int> uchanids,  //const Int& spw, const Int& chan,
		       const std::string& listfile="",const int& pagerows=50)=0;

  // Handle external channel mask
  inline void setChanMask(Block<Vector<bool>*>& chanmask) { chanmask_=&chanmask; };
  inline void clearChanMask() { chanmask_=NULL; };
  void applyChanMask(VisBuffer& vb);
  // Log periodic solver activity
  virtual void printActivity(const int nSlots, const int slotNo,
			     const int fieldId, const int spw,
			     const int nSolutions);
  virtual void markTimer() {timer_p.mark();};


  // -------------
  // Set the simulation parameters
  virtual void setSimulate(VisSet& vs, Record& simpar, Vector<double>& solTimes);

  // make a corruptor in a VC-specific way
  virtual void createCorruptor(const VisIter& vi,const Record& simpar, const int nSim);

  // access to simulation variables that are general to all VisCals
  inline std::string& simint() { return simint_; };

  // Simulation info/params, suitable for logging
  virtual std::string siminfo();

  // Is this calibration simulated?
  inline bool isSimulated() {return simulated_;};

  // object that can simulate the corruption terms
  CalCorruptor *corruptor_p;

  // calculate # required slots to simulate this SVC
  int sizeUpSim(VisSet& vs, Vector<int>& nChunkPerSol, Vector<double>& solTimes);

protected:

  // Set to-be-solved-for flag
  inline void setSolved(const bool& flag) {solved_=flag;};

  // Access to CalSet/CalInterp
  inline virtual CalSet<Complex>& cs() { return *cs_; };
  inline virtual CalSet<float>& rcs() { return *rcs_; };
  inline virtual CalInterp& ci() { return *cint_; };

  // Initialize solve parameters (shape)
  virtual void initSolvePar()=0;

  // Invalidate diff cal matrices generically 
  inline virtual void invalidateDiffCalMat()=0;

  // Explicitly synchronize pars with a CalSet slot
  using VisCal::syncPar;
  void syncPar(const int& spw, const int& slot);

  // Set matrix channelization according to a VisSet
  virtual void setSolveChannelization(VisSet& vs);

  // Fill CalSet meta-data according to a VisSet
  void fillMetaData(VisSet& vs);

  // Synchronize calibration for solve context
  void syncSolveCal();

  // Synchronize parameters for solve context
  void syncSolvePar();

  // Calculate parameters by some means (e.g., interpolation from a CalSet)
  virtual void calcPar();

  // Synchronize the differentiated calibration 
  virtual void syncDiffMat()=0;

  // Report the SVC-specific state, w/ option for VC::state()
  virtual void stateSVC(const bool& doVC);

  // Normalize a (complex) solution array (generic)
  void normSolnArray(Array<Complex>& sol,
		     const Array<bool>& solOK,
		     const bool doPhase=false);

  // Logger
  LogIO& logSink() { return logsink_p; };

  void makeCalSet();
  void makeCalSet(bool newtable);

  // Check if a cal table is appropriate
  void verifyCalTable(const std::string& caltablename);

  void sortVisSet(VisSet& vs, const bool verbose=false);

  int parType_;
  // Solution/Interpolation 
  CalSet<Complex> *cs_;
  CalSet<float> *rcs_;
  CalInterp *cint_;
  CalSetMetaInfo csmi;

  double maxTimePerSolution_p, minTimePerSolution_p, avgTimePerSolution_p;
  float userPrintActivityInterval_p, userPrintActivityFraction_p;
  unsigned int caiRC_p, cafRC_p;
  Timer timer_p;

  // Set state flag to simulate cal terms
  inline void setSimulated(const bool& flag) {simulated_=flag;};

  // RI todo implement calcOneJones like calcAllMueller
  // calculate terms during apply, or up front during setSim?
  inline bool& simOnTheFly() {
    //    cout << "simOTF=" << onthefly_ << endl;
    return onthefly_; };



private:

  // Default ctor is private
  SolvableVisCal();

  // Initialize pointers, etc.
  void initSVC();

  // Delete pointers
  void deleteSVC();


  // Cal table name
  std::string calTableName_;
  std::string calTableSelect_;
  bool append_;

  // Interpolation types
  std::string tInterpType_;
  std::string fInterpType_;

  // Spw mapping
  Vector<int> spwMap_;

  // Refant
  int refant_;

  // Min baselines per ant for solve
  int minblperant_;

  // Solved-for flag
  bool solved_;

  // Solving mode
  std::string apmode_;

  // User-specified solint (string)
  std::string solint_;

  // Preavering interval
  double preavg_;

  // Do solution normalization after a solve
  bool solnorm_;

  // SNR threshold
  float minSNR_;

  // axes to combine for solve
  std::string combine_;

  // In-focus channel for single-chan solves on multi-chan data
  int focusChan_;

  // Solving meta-data
  double dataInterval_;
  double fitWt_;
  double fit_;


  // Current parameters
  Block<Cube<Complex>*> solveCPar_;  // [nSpw](nPar,1,{1|nElem})
  Block<Cube<float>*>   solveRPar_;  // [nSpw](nPar,1,{1|nElem})
  Block<Cube<bool>*>    solveParOK_; // [nSpw](nPar,1,{1|nElm})
  Block<Cube<float>*>   solveParErr_; // [nSpw](nPar,1,{1|nElm})
  Block<Cube<float>*>   solveParSNR_; // [nSpw](nPar,1,{1|nElm})

  Vector<Complex> srcPolPar_;

  // A _pointer_ to the external channel mask
  Block<Vector<bool>*> *chanmask_;

  // LogIO
  LogIO logsink_p;

  // Simulation flag
  bool simulated_;

  // simulation interval
  std::string simint_;

  bool onthefly_;

};



// **********************************************************
//  SolvableVisMueller
//

class SolvableVisMueller : public SolvableVisCal, virtual public VisMueller
{

public:

  SolvableVisMueller(VisSet& vs);

  SolvableVisMueller(const int& nAnt);

  virtual ~SolvableVisMueller();

  // Total number of (complex) parameters per solve
  //  Mueller version:  just return number of per-Bln parameters
  virtual int nTotalPar() { return nPar(); };

  // Does normalization by MODEL_DATA commute with this VisCal?
  virtual bool normalizable() { return (this->muellerType() < Mueller::General); };

  // Hazard a guess at the parameters (solvePar) given the data
  virtual void guessPar(VisBuffer& ) { throw(AipsError("NYI")); };

  // Differentiate VB model w.r.t. Mueller parameters (no 2nd derivative yet)
  virtual void differentiate(CalVisBuffer& ) {throw(AipsError("NYI")); };
  virtual void differentiate(VisBuffer& ,          // input data
			     Cube<Complex>& ,       // trial apply (nCorr,nChan,nRow)
			     Array<Complex>& ,     // 1st deriv   (nCorr,nPar,nChan,nRow)
			     Matrix<bool>& ) { throw(AipsError("NYI")); };
  using SolvableVisCal::differentiate;

  // Differentiate VB model w.r.t. Source parameters
  virtual void diffSrc(VisBuffer& ,
		       Array<Complex>& ) {throw(AipsError("NYI")); };

  // Apply refant (no-op for Muellers)
  virtual void reReference() {};

  // Accumulate another VisCal onto this one
  virtual void accumulate(SolvableVisCal* ,
			  const Vector<int>& ) { throw(AipsError("NYI")); };

  // Scale solutions
  virtual void fluxscale(const Vector<int>& ,
			 const Vector<int>& ,
			 const Vector<int>& ,
			 const Vector<std::string>& ,
			 Matrix<double>& ) { throw(AipsError("NYI")); };

  // Report state:
  inline virtual void state() { stateSVM(true); };

  // List calibration solutions in tabular form.
  virtual void listCal(const Vector<int> ,
                       const Vector<int> ,
                       const Matrix<int> ,
                               const std::string& ,
                       const int& )
  { throw(AipsError(std::string("Calibration listing not supported for "+typeName()))); };

protected:

  // Number of Cal Matrices to form on baseline axis
  //  (Mueller, solve context: 1)
  virtual int nCalMat() { return isSolved() ? 1 : nBln(); };

  // Are differentiated M matrices constant in chan & bln?
  virtual bool trivialDM() { return false; };

  // Initialize solve parameter shape
  //  Mueller version:  (nPar(),1,1)   (one chan, one baseline)
  virtual void initSolvePar();

  // Access to matrix rendering of dM (per par)
  inline Mueller& dM() { return *dM_; };

  // Access to differentiated Mueller elements
  inline Array<Complex>& diffMElem() {return diffMElem_;};

  // Invalidate diff cal matrices generically (at this level, just M, dM)
  inline virtual void invalidateDiffCalMat() { invalidateM(); invalidateDM(); };

  // Validation of diffMueller matrices
  inline void invalidateDM() {DMValid_=false;};
  inline void validateDM()   {DMValid_=true;};
  inline bool DMValid()      {return DMValid_;};

  // Synchronize the differentiated calibration (specialization for Mueller);
  virtual void syncDiffMat();

  // Synchronize the Muellers AND diffMuellers
  virtual void syncDiffMueller();

  // Calculate the ensemble of diff'd Mueller Elements
  virtual void calcAllDiffMueller();

  // Calculate one diffMElem 
  virtual void calcOneDiffMueller(Matrix<Complex>& mat, const Vector<Complex>& par);

  // Create matrix renderers for dMs
  void createDiffMueller();

  // Initialize trivial diff'd Muellers
  virtual void initTrivDM();

  // SVM-specific state
  virtual void stateSVM(const bool& doVC);


private:

  // Default ctor is private
  SolvableVisMueller();

  // Mueller wrapper for diffMElem_;
  Mueller *dM_;

  // Differentiated Mueller matrix elements
  Array<Complex> diffMElem_;    // (nDMEl,nPar,nChanMat,nBln)

  // diffMueller validation
  bool DMValid_;


};

// **********************************************************
//  SolvableVisJones
//

class SolvableVisJones : public SolvableVisMueller, public VisJones {

public:

  SolvableVisJones(VisSet& vs);

  SolvableVisJones(const int& nAnt);

  virtual ~SolvableVisJones();

  // Total number of (complex) parameters per solve
  //  Jones version:  nPar()*nAnt()
  virtual int nTotalPar() { return nPar()*nAnt(); };

  // Does normalization by MODEL_DATA commute with this VisCal?
  virtual bool normalizable() { return (this->jonesType() < Jones::GenLinear); };

  // Differentiate VB model w.r.t. Jones parameters
  virtual void differentiate(CalVisBuffer& cvb);
  virtual void differentiate(VisBuffer& vb,          // input data
			     Cube<Complex>& V,       // trial apply (nCorr,nChan,nRow)
			     Array<Complex>& dV,     // 1st deriv   (nCorr,nPar,nChan,nRow,2)
			     Matrix<bool>& Vflg);
  using SolvableVisMueller::differentiate;

  // Differentiate VB model w.r.t. Source parameters
  virtual void diffSrc(VisBuffer& vb,        
		       Array<Complex>& dV);

  // Apply refant
  virtual void reReference();

  // Accumulate another VisCal onto this one
  virtual void accumulate(SolvableVisCal* incr,
			  const Vector<int>& fields);

  // Post solve tinkering (Jones version: includes refant application)
  virtual void globalPostSolveTinker();

  // Apply reference antenna (generic Jones version)
  virtual void applyRefAnt();

  // Fluxscale is implemented here
  void fluxscale(const Vector<int>& refFieldIn,
		 const Vector<int>& tranFieldIn,
		 const Vector<int>& inRefSpwMap,
		 const Vector<std::string>& fldNames,
		 Matrix<double>& fluxScaleFactor);
			     
  // Report state:
  inline virtual void state() { stateSVJ(true); };

  // Write calibration solutions to the terminal
  virtual void listCal(const Vector<int> ufldids, const Vector<int> uantids,
                       const Matrix<int> uchanids,
                       const std::string& listfile="",const int& pagerows=50);

  // Write header for listCal output
  int writeHeader(const unsigned int numAntCols,
                  const unsigned int numAnts,
                  const unsigned int iElem);

  virtual void nearest(const double , Array<float>& ) {};
  virtual void nearest(const double , Array<Complex>& ) {};
protected:
 
  // Number of Cal Matrices to form on baseline axis
  //  (Jones, all contexts: nAnt())
  virtual int nCalMat() { return nAnt(); };

  // DM never trivial for SVJ
  virtual bool trivialDM() { return false; };

  // Are differentiated J matrices constant in chan & ant?
  inline virtual bool trivialDJ() { return false; };

  // Initialize solve parameter shape
  //  Jones version:  (nPar(),1,nAnt())   (one chan, all antennas)
  virtual void initSolvePar();

  // Access to matrix rendering of dJ1, dJ2
  inline Jones& dJ1() { return *dJ1_; };
  inline Jones& dJ2() { return *dJ2_; };

  // Access to differentiated Joness
  Array<Complex>& diffJElem() { return diffJElem_; };

  // Invalidate diff cal matrices generically (at this level, M, dM, J, dJ)
  inline virtual void invalidateDiffCalMat() { 
    SolvableVisMueller::invalidateDiffCalMat(); invalidateJ(); invalidateDJ(); };

  // Validation of Jones matrix derivatives
  inline void invalidateDJ() {DJValid_=false;};
  inline void validateDJ()   {DJValid_=true;};
  inline bool DJValid()      {return DJValid_;};

  // Synchronize the differentiated calibration (specialization for Jones)
  virtual void syncDiffMat();

  // Synchronize the Jones AND diffJones matrices
  virtual void syncDiffJones();

  // Calculate the ensemble of diff'd Jones Elements
  virtual void calcAllDiffJones();

  // Calculate one ant/chan's diffJElem w.r.t. each par
  virtual void calcOneDiffJones(Matrix<Complex>& mat, const Vector<Complex>& par);

  // Create matrix renderers for dJs
  void createDiffJones();

  // Initialize trivial diff'd Jones
  virtual void initTrivDJ();

  virtual void stateSVJ(const bool& doVC);
private:

  // Default ctor is private
  SolvableVisJones();

  // Jones wrappers for diffJElem_;
  Jones *dJ1_;
  Jones *dJ2_;

  // Differentiated Jones matrix elements
  Array<Complex> diffJElem_;    // (nJME,nPar,nChanMat,nAnt,2)

  // Validity of Jones matrix derivatives
  bool DJValid_;

  // Column widths for listing
  unsigned int wTime_p,  wField_p, wChan_p, wAmp_p,
       wPhase_p, wFlag_p,  wPol_p,  wAntCol_p, 
       wTotal_p, wPreAnt_p;
          
};

// Global methods

// Discern cal table type from the table itself
std::string calTableType(const std::string& tablename);





} //# NAMESPACE CASACORE - END

#endif
