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
		 const int& nchan=1,
		 const int& start=0,
		 const int& step=1,
		 const MRadialVelocity& mStart=MRadialVelocity(),
		 const MRadialVelocity& mStep=MRadialVelocity(),
		 const std::string& msSelect="");

  // Initialize calibration components to be apply or solved for
  //  Bool setapply(const String& type, const Record& applypar);
  bool setapply (const std::string& type,
		 const double& t,
		 const std::string& table,
		 const std::string& interp,
		 const std::string& select,
		 const bool& calwt,
		 const Vector<int>& spwmap,
		 const float& opacity);

  // Set up to apply calibration (using MSSelection syntax)
  bool setapply (const std::string& type,
		 const double& t,
		 const std::string& table,
		 const std::string& spw,
		 const std::string& field,
		 const std::string& interp,
		 const bool& calwt,
		 const Vector<int>& spwmap,
		 const float& opacity);

  bool setapply (const std::string& type,
		 const Record& applypar);

  bool setmodel(const std::string& modelImage);
  bool setModel(const Vector<double>& stokes);

  //  Arrange to solve
  bool setsolve (const std::string& type,
		 const double& t,
		 const double& preavg,
		 const bool& phaseonly,
		 const int& refant,
		 const std::string& table,
		 const bool& append,
		 const std::string& cfCache="",
		 const float& paInc=360.0f);

  // Arrange to solve (using MSSelection syntax)
  bool setsolve (const std::string& type,
		 const std::string& solint,
		 const std::string& table,
		 const bool append,
		 const double preavg,
		 const std::string& apmode="AP",
		 const int minblperant=4,
		 const std::string& refant="",
		 const bool solnorm=false,
		 const float minsnr=0.0f,
		 const std::string& combine="",
		 const int fillgaps=0,
		 const std::string& cfcache="",
		 const double painc=360.0,
                 const int fitorder=0);

  // Arrange to solve for BPOLY
  bool setsolvebandpoly(const std::string& table,
			const bool& append,
			const Vector<int>& degree,
			const bool& visnorm,
			const bool& bpnorm,
			const int& maskcenter,
			const float& maskedge,
			const int& refant);

  // Arrange to solve for BPOLY (using MSSelection syntax)
  bool setsolvebandpoly(const std::string& table,
			const bool& append,
			const std::string& solint,
			const std::string& combine,
			const Vector<int>& degree,
			const bool& visnorm,
			const bool& solnorm,
			const int& maskcenter,
			const float& maskedge,
			const std::string& refant);

  // Arrange to solve for GSPLINE 
  bool setsolvegainspline(const std::string& table,
			  const bool& append,
			  const std::string& mode,
			  const double& splinetime,
			  const double& preavg,
			  const int& refant,
			  const int& numpoint,
			  const double& phasewrap);

  // Arrange to solve for GSPLINE (using MSSelection syntax)
  bool setsolvegainspline(const std::string& table,
			  const bool& append,
			  const std::string& mode,
			  const double& splinetime,
			  const double& preavg,
			  const int& numpoint,
			  const double& phasewrap,
			  const std::string& refant);

  bool setsolve (const std::string& type,
		 const Record& solvepar);

  // Unset all (default) or one apply calibration component
  bool unsetapply(const int& which=-1);
  // TBD:   Bool unsetapply(const String& type);  // by type?

  // Unset the solved-for calibration component
  bool unsetsolve();

  // Reset the calibrator object
  bool reset(const bool& apply=true,
	     const bool& solve=true);

  // Apply all setapply'd calibration components to DATA and
  //  deposit in the CORRECTED_DATA column
  bool correct();

  // Apply all setapply'd calibration components to MODEL_DATA and
  //  deposit in the MODEL_DATA column
  bool corrupt();

  // Solve for a given calibration component
  bool solve();

  // Modelfit
  Vector<double> modelfit(const int& iter,
			  const std::string& stype,
			  const Vector<double>& par,
			  const Vector<bool>& vary,
			  const std::string& file);

  // Fluxscale
  void fluxscale(const std::string& infile,
		 const std::string& outfile,
		 const Vector<std::string>& refFields,
		 const Vector<int>& refSpwMap,
		 const Vector<std::string>& tranFields,
		 const bool& append,
		 Matrix<double>& fluxScaleFactor);

  // Fluxscale (using MSSelection syntax for fields)
  void fluxscale(const std::string& infile,
		 const std::string& outfile,
		 const std::string& refFields,
		 const Vector<int>& refSpwMap,
		 const std::string& tranFields,
		 const bool& append,
		 Matrix<double>& fluxScaleFactor);

  // Fluxscale (via field indices)
  void fluxscale(const std::string& infile,
		 const std::string& outfile,
		 const Vector<int>& refField,
		 const Vector<int>& refSpwMap,
		 const Vector<int>& tranField,
		 const bool& append,
		 Matrix<double>& fluxScaleFactor);

  // Accumulate (incremental)
  void accumulate(const std::string& intab,
		  const std::string& incrtab,
		  const std::string& outtab,
		  const Vector<std::string>& fields,
		  const Vector<std::string>& calFields,
		  const std::string& interp="linear",
		  const double& t=-1.0,
		  const Vector<int>& spwmap=Vector<int>(1,-1));

  // Accumulate (using MSSelection syntax)
  void accumulate(const std::string& intab,
		  const std::string& incrtab,
		  const std::string& outtab,
		  const std::string& fields,
		  const std::string& calFields,
		  const std::string& interp="linear",
		  const double& t=-1.0,
		  const Vector<int>& spwmap=Vector<int>(1,-1));

  // Accumululate (via field indices)
  void accumulate(const std::string& intab,
		  const std::string& incrtab,
		  const std::string& outtab,
		  const Vector<int>& fields,
		  const Vector<int>& calFields,
		  const std::string& interp="linear",
		  const double& t=-1.0,
		  const Vector<int>& spwmap=Vector<int>(1,-1));
  
  // Generate cal table from specified values
  void specifycal(const std::string& type,
		  const std::string& caltable,
		  const std::string& time,
		  const std::string& spw,
		  const std::string& antenna,
		  const std::string& pol,
		  const Vector<double>& parameter);

  // Smooth  calibration
  bool smooth(const std::string& infile,
              std::string& outfile,
	      const std::string& smoothtype,
	      const double& smoothtime,
	      const Vector<std::string>& fields);

  // Smooth  calibration (using MSSelection syntax
  bool smooth(const std::string& infile,
              std::string& outfile,
	      const std::string& smoothtype,
	      const double& smoothtime,
	      const std::string& fields);


  // List a calibration table
  bool listCal(const std::string& infile,
	       const std::string& field,
	       const std::string& antenna,
	       const std::string& spw,
	       const std::string& listfile="",
	       const int& pagerows=50);

  // Initialize the calibrator object from an input MeasurementSet.
  // Optional compression of the calibration columns (MODEL_DATA,
  // and CORRECTED_DATA) is supported.
  bool initialize(MeasurementSet& inputMS,
		  bool compress=true,
		  bool addScratch=true);

  // Re-initialize the calibration scratch columns
  bool initCalSet(const int& calSet);

  // Report apply/solve state
  bool state();
  bool applystate();
  bool solvestate();

  bool cleanup();

  // Method to update MS HISTORY Table
  void writeHistory(LogIO& os, 
		    bool cliCommand=false);

  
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
		     const int& nchan, const int& start, const int& step,
		     const MRadialVelocity& mStart,
		     const MRadialVelocity& mStep);
  
  // Interpret refant index
  int getRefantIdx(const std::string& refant);
  
  Vector<int> getAntIdx(const std::string& antenna);

  // Interpret field indices (MSSelection)
  Vector<int> getFieldIdx(const std::string& fields);

  // Interpret spw indices (MSSelection)
  Vector<int> getSpwIdx(const std::string& spws);

  // Interpret spw indices (MSSelection)
  Matrix<int> getChanIdx(const std::string& spws);
  
  // Query apply types to see if we need to calibrate the weights
  bool calWt();

  // Returns True if calibrator object is in a valid state
  bool ok();

  // Given a (supplied) list of uncalibrated spws, determines and returns if there were
  // any, and if so sends them as a warning message to the logger.
  bool summarize_uncalspws(const Vector<bool>& uncalspw, const std::string& origin);

  // Create a VisSet for raw phase transfer if needed
  void getRawPhaseVisSet(Vector<int>& spwid);

  // The standard solving mechanism
  bool standardSolve();
  bool standardSolve2();
  bool genericGatherAndSolve();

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
  bool scrOk_p;

  // VisCals for applying and solving:
  Block<VisCal*> vc_p;
  SolvableVisCal* svc_p;

  // MeasurementSet selection parameters
  std::string dataMode_p;
  int dataNchan_p, dataStart_p, dataStep_p;
  MRadialVelocity mDataStart_p, mDataStep_p;

  //Spline phase wrapping helper params
  double phasewrap_p;
  int splinepoint_p;

  //Used to update the MS HISTORY Table
  int histLockCounter_p;
  MSHistoryHandler *hist_p;
  Table historytab_p;

  // channel masking 
  Block<Vector<bool>*> chanmask_;

};


} //# NAMESPACE CASACORE - END

#endif
