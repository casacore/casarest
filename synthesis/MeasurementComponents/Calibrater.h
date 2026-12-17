//# Calibrater.h: High-level calibrator object; controls calibration overall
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
//#
//# $Id: Calibrater.h,v 19.16 2006/02/14 19:46:23 gmoellen Exp $

#ifndef SYNTHESIS_CALIBRATER_H
#define SYNTHESIS_CALIBRATER_H

#include <casacore/casa/aips.h>
#include <string>
#include <casacore/casa/OS/Timer.h>
#include <casacore/casa/Containers/Record.h>
#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/measures/Measures/MRadialVelocity.h>
#include <synthesis/MeasurementEquations/VisEquation.h>
#include <synthesis/MeasurementComponents/VisCal.h>
#include <synthesis/MeasurementComponents/SolvableVisCal.h>
#include <synthesis/MeasurementComponents/VisCalGlobals.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogSink.h>
#include <casacore/ms/MeasurementSets/MSHistoryHandler.h>


namespace casacore { //# NAMESPACE CASACORE - BEGIN

// <summary>Controls the solution of calibration components (Jones Matrices)</summary>


class Calibrater 
{
 public:
  // Default constructor
  Calibrater();

  // Copy constructor and assignment operator
  Calibrater(const Calibrater&);
  Calibrater& operator=(const Calibrater&);

  // Destructor
  ~Calibrater();
  

  // Set uv-data selection via MSSelection
  void selectvis(const std::string& time="",
		 const std::string& spw="",
		 const std::string& scan="",
		 const std::string& field="",
		 const std::string& intent="",
		 const std::string& baseline="",
		 const std::string& uvrange="",
		 const std::string& chanmode="none",
		 const Int& nchan=1,
		 const Int& start=0, 
		 const Int& step=1,
		 const MRadialVelocity& mStart=MRadialVelocity(),
		 const MRadialVelocity& mStep=MRadialVelocity(),
		 const std::string& msSelect="");

  // Initialize calibration components to be apply or solved for
  //  Bool setapply(const String& type, const Record& applypar);
  Bool setapply (const std::string& type,
		 const Double& t,
		 const std::string& table,
		 const std::string& interp,
		 const std::string& select,
		 const Bool& calwt,
		 const Vector<Int>& spwmap,
		 const Float& opacity);

  // Set up to apply calibration (using MSSelection syntax)
  Bool setapply (const std::string& type,
		 const Double& t,
		 const std::string& table,
		 const std::string& spw,
		 const std::string& field,
		 const std::string& interp,
		 const Bool& calwt,
		 const Vector<Int>& spwmap,
		 const Float& opacity);

  Bool setapply (const std::string& type,
		 const Record& applypar);

  Bool setmodel(const std::string& modelImage);
  Bool setModel(const Vector<Double>& stokes);

  //  Arrange to solve
  Bool setsolve (const std::string& type,
		 const Double& t,
		 const Double& preavg, 
		 const Bool& phaseonly,
		 const Int& refant, 
		 const std::string& table,
		 const Bool& append,
		 const std::string& cfCache="",
		 const Float& paInc=360.0f);

  // Arrange to solve (using MSSelection syntax)
  Bool setsolve (const std::string& type,
		 const std::string& solint,
		 const std::string& table,
		 const Bool append,
		 const Double preavg, 
		 const std::string& apmode="AP",
		 const Int minblperant=4,
		 const std::string& refant="",
		 const Bool solnorm=False,
		 const Float minsnr=0.0f,
		 const std::string& combine="",
		 const Int fillgaps=0,
		 const std::string& cfcache="",
		 const Double painc=360.0,
                 const Int fitorder=0);

  // Arrange to solve for BPOLY
  Bool setsolvebandpoly(const std::string& table,
			const Bool& append,
			const Vector<Int>& degree,
			const Bool& visnorm,
			const Bool& bpnorm,
			const Int& maskcenter,
			const Float& maskedge,
			const Int& refant);

  // Arrange to solve for BPOLY (using MSSelection syntax)
  Bool setsolvebandpoly(const std::string& table,
			const Bool& append,
			const std::string& solint,
			const std::string& combine,
			const Vector<Int>& degree,
			const Bool& visnorm,
			const Bool& solnorm,
			const Int& maskcenter,
			const Float& maskedge,
			const std::string& refant);

  // Arrange to solve for GSPLINE 
  Bool setsolvegainspline(const std::string& table,
			  const Bool& append,
			  const std::string& mode,
			  const Double& splinetime,
			  const Double& preavg,
			  const Int& refant,
			  const Int& numpoint,
			  const Double& phasewrap);

  // Arrange to solve for GSPLINE (using MSSelection syntax)
  Bool setsolvegainspline(const std::string& table,
			  const Bool& append,
			  const std::string& mode,
			  const Double& splinetime,
			  const Double& preavg,
			  const Int& numpoint,
			  const Double& phasewrap,
			  const std::string& refant);

  Bool setsolve (const std::string& type,
		 const Record& solvepar);

  // Unset all (default) or one apply calibration component
  Bool unsetapply(const Int& which=-1);
  // TBD:   Bool unsetapply(const String& type);  // by type?

  // Unset the solved-for calibration component
  Bool unsetsolve();

  // Reset the calibrator object
  Bool reset(const Bool& apply=True, 
	     const Bool& solve=True);

  // Apply all setapply'd calibration components to DATA and
  //  deposit in the CORRECTED_DATA column
  Bool correct();

  // Apply all setapply'd calibration components to MODEL_DATA and
  //  deposit in the MODEL_DATA column
  Bool corrupt();

  // Solve for a given calibration component
  Bool solve();

  // Modelfit
  Vector<Double> modelfit(const Int& iter,
			  const std::string& stype,
			  const Vector<Double>& par,
			  const Vector<Bool>& vary,
			  const std::string& file);

  // Fluxscale
  void fluxscale(const std::string& infile,
		 const std::string& outfile,
		 const Vector<std::string>& refFields,
		 const Vector<Int>& refSpwMap,
		 const Vector<std::string>& tranFields,
		 const Bool& append,
		 Matrix<Double>& fluxScaleFactor);

  // Fluxscale (using MSSelection syntax for fields)
  void fluxscale(const std::string& infile,
		 const std::string& outfile,
		 const std::string& refFields,
		 const Vector<Int>& refSpwMap,
		 const std::string& tranFields,
		 const Bool& append,
		 Matrix<Double>& fluxScaleFactor);

  // Fluxscale (via field indices)
  void fluxscale(const std::string& infile,
		 const std::string& outfile,
		 const Vector<Int>& refField, 
		 const Vector<Int>& refSpwMap,
		 const Vector<Int>& tranField,
		 const Bool& append,
		 Matrix<Double>& fluxScaleFactor);

  // Accumulate (incremental)
  void accumulate(const std::string& intab,
		  const std::string& incrtab,
		  const std::string& outtab,
		  const Vector<std::string>& fields,
		  const Vector<std::string>& calFields,
		  const std::string& interp="linear",
		  const Double& t=-1.0,
		  const Vector<Int>& spwmap=Vector<Int>(1,-1));

  // Accumulate (using MSSelection syntax)
  void accumulate(const std::string& intab,
		  const std::string& incrtab,
		  const std::string& outtab,
		  const std::string& fields,
		  const std::string& calFields,
		  const std::string& interp="linear",
		  const Double& t=-1.0,
		  const Vector<Int>& spwmap=Vector<Int>(1,-1));

  // Accumululate (via field indices)
  void accumulate(const std::string& intab,
		  const std::string& incrtab,
		  const std::string& outtab,
		  const Vector<Int>& fields,
		  const Vector<Int>& calFields,
		  const std::string& interp="linear",
		  const Double& t=-1.0,
		  const Vector<Int>& spwmap=Vector<Int>(1,-1));
  
  // Generate cal table from specified values
  void specifycal(const std::string& type,
		  const std::string& caltable,
		  const std::string& time,
		  const std::string& spw,
		  const std::string& antenna,
		  const std::string& pol,
		  const Vector<Double>& parameter);

  // Smooth  calibration
  Bool smooth(const std::string& infile,
              std::string& outfile,
	      const std::string& smoothtype,
	      const Double& smoothtime,
	      const Vector<std::string>& fields);

  // Smooth  calibration (using MSSelection syntax
  Bool smooth(const std::string& infile,
              std::string& outfile,
	      const std::string& smoothtype,
	      const Double& smoothtime,
	      const std::string& fields);


  // List a calibration table
  Bool listCal(const std::string& infile,
	       const std::string& field,
	       const std::string& antenna,
	       const std::string& spw,
	       const std::string& listfile="",
	       const Int& pagerows=50);

  // Initialize the calibrator object from an input MeasurementSet.
  // Optional compression of the calibration columns (MODEL_DATA,
  // and CORRECTED_DATA) is supported.
  Bool initialize(MeasurementSet& inputMS, 
		  Bool compress=True,
		  Bool addScratch=True);

  // Re-initialize the calibration scratch columns
  Bool initCalSet(const Int& calSet);

  // Report apply/solve state
  Bool state();
  Bool applystate();
  Bool solvestate();

  Bool cleanup();

  // Method to update MS HISTORY Table
  void writeHistory(LogIO& os, 
		    Bool cliCommand=False);

  
 private:
  // Log functions and variables
  LogIO sink_p;
  LogIO& logSink();

  // Time functions and variables
  std::string timerString();
  Timer timer_p;

  // Select on channel using MSSelection
  void selectChannel(const std::string& spw);

  // Channel mask services
  void initChanMask();

  // Select on channel in the VisSet
  void selectChannel(const std::string& mode,
		     const Int& nchan, const Int& start, const Int& step,
		     const MRadialVelocity& mStart,
		     const MRadialVelocity& mStep);
  
  // Interpret refant index
  Int getRefantIdx(const std::string& refant);
  
  Vector<Int> getAntIdx(const std::string& antenna);

  // Interpret field indices (MSSelection)
  Vector<Int> getFieldIdx(const std::string& fields);

  // Interpret spw indices (MSSelection)
  Vector<Int> getSpwIdx(const std::string& spws);

  // Interpret spw indices (MSSelection)
  Matrix<Int> getChanIdx(const std::string& spws);
  
  // Query apply types to see if we need to calibrate the weights
  Bool calWt();

  // Returns True if calibrator object is in a valid state
  Bool ok();

  // Given a (supplied) list of uncalibrated spws, determines and returns if there were
  // any, and if so sends them as a warning message to the logger.
  Bool summarize_uncalspws(const Vector<Bool>& uncalspw, const std::string& origin);

  // Create a VisSet for raw phase transfer if needed
  void getRawPhaseVisSet(Vector<Int>& spwid); 

  // The standard solving mechanism
  Bool standardSolve();
  Bool standardSolve2();
  Bool genericGatherAndSolve();

  // Input MeasurementSet and derived selected MeasurementSet
  std::string msname_p;
  MeasurementSet* ms_p;
  MeasurementSet* mssel_p;
  MeasurementSet* msselRaw_p;

  // VisSet and VisEquation derived from the input MeasurementSet
  VisSet* vs_p;
  VisSet* rawvs_p;
  VisEquation* ve_p;

  // Do we have scr cols to work with?
  Bool scrOk_p;

  // VisCals for applying and solving:
  PtrBlock<VisCal*> vc_p;
  SolvableVisCal* svc_p;

  // MeasurementSet selection parameters
  std::string dataMode_p;
  Int dataNchan_p, dataStart_p, dataStep_p;
  MRadialVelocity mDataStart_p, mDataStep_p;

  //Spline phase wrapping helper params
  Double phasewrap_p;
  Int splinepoint_p;

  //Used to update the MS HISTORY Table
  Int histLockCounter_p;
  MSHistoryHandler *hist_p;
  Table historytab_p;

  // channel masking 
  PtrBlock<Vector<Bool>*> chanmask_;

};


} //# NAMESPACE CASACORE - END

#endif
