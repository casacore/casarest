//# DOnewsimulator: defines classes for simulator DO.
//# Copyright (C) 1996,1997,1998,1999,2000,2001,2002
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
//#
//# $Id$

#ifndef SYNTHESIS_SIMULATOR_H
#define SYNTHESIS_SIMULATOR_H

#include <casacore/casa/aips.h>
#include <string>
#include <casacore/casa/Quanta/Quantum.h>
#include <casacore/measures/Measures/MPosition.h>
#include <synthesis/MeasurementComponents/BeamSquint.h>
#include <synthesis/MeasurementComponents/VPSkyJones.h>
#include <synthesis/MeasurementEquations/VisEquation.h>
//#include <synthesis/MeasurementComponents/EPJones.h>

#include <casacore/casa/namespace.h>
namespace casacore { //# NAMESPACE CASACORE - BEGIN
class MeasurementSet;
class VisSet;
class VisCal;
class ACoh;
class SkyEquation;
class ComponentList;
class CleanImageSkyModel;
class FTMachine;
class ComponentFTMachine;
class MEpoch;
class NewMSSimulator;


template<class T> class PagedImage;



// <summary>Simulates MeasurementSets from SkyModel and SkyEquation</summary>


// <use visibility=export>

// <reviewed reviewer="" date="yyyy/mm/dd" tests="" demos="">
// </reviewed>

// <prerequisite>
//   <li> <linkto class="MeasurementSet">MeasurementSet</linkto>
//   <li> <linkto class="SkyEquation">SkyEquation</linkto>
//   <li> <linkto class="SkyModel">SkyModel</linkto>
// </prerequisite>
//
// <etymology>
// The name MUST have the 'DO' prefix as this class is derived from
// ApplicationObject, and hence is classified as a distributed object. For the
// same reason the rest of its name must be in lower case. This class 
// simulates visibility data, so it is called DOnewsimulator.
// </etymology>
//
// <synopsis>
// </synopsis>
//
// <motivation> 
// This class was written to make the simulation capability useful from glish
// </motivation>
//
// <thrown>
// <li> AipsError - if an error occurs
// </thrown>
//
// <todo asof="1999/07/22">
//   <li> everything
// </todo>

class Simulator 
{

public:
 
  Simulator();
  // Construct from string
  Simulator(std::string& msname);

  // "newsimulator" ctor
  Simulator(MeasurementSet &thems);
  
  // Return the name of the MeasurementSet
  std::string name() const;
  
  Simulator(const Simulator &other);

  Simulator &operator=(const Simulator &other);
 
  ~Simulator();
  
  bool close();


  // Select the data to be predicted or corrupted
  bool setdata(const Vector<int>& spectralwindowids,
	       const Vector<int>& fieldids,
	       const std::string& msSelect);
  
  bool settimes(const Quantity& integrationTime,
		const bool      useHourAngle,
		const MEpoch&   refTime);

  // set the configuration; NOTE: the telname used
  // here will determine the Voltage Pattern to be used in the
  // simulation
  bool setconfig(const std::string& telname,
		 const Vector<double>& x,
		 const Vector<double>& y,
		 const Vector<double>& z,
		 const Vector<double>& dishDiameter,
		 const Vector<double>& offset,
		 const Vector<std::string>& mount,
		 const Vector<std::string>& antName,
		 const Vector<std::string>& padName,
		 const std::string& coordsystem,
		 const MPosition& referenceLocation);
  // get info back from e.g. loaded ms in newmssimulator
  bool getconfig();

  // set the observed fields for the simulation
  bool setfield(const std::string& sourceName,
		const MDirection& sourceDirection,  
		const std::string& calCode,
		const Quantity& distance);


  // set automatic fields for a mosaic
  bool setmosaicfield(const std::string& sourcename, const std::string& calcode,
		      const MDirection& fieldcenter, 
		      const int xmosp, const int ymosp,
		      const Quantity& mosspacing, const Quantity& distance);


  // set one or more spectral windows and their characteristics
  bool setspwindow(const std::string& spwName,
		   const Quantity& freq,
		   const Quantity& deltafreq,
		   const Quantity& freqresolution,
		   const int nchannels,
		   const std::string& stokes);

  // Set the simulated feed characteristics
  bool setfeed(const std::string& mode,
	       const Vector<double>& x,
	       const Vector<double>& y,
	       const Vector<std::string>& pol);

  // Set the voltage pattern
  bool setvp(const bool dovp,
             const bool defaultVP,
             const std::string& vpTable,
             const bool doSquint,
             const Quantity &parAngleInc,
	     const Quantity &skyPosThreshold,
	     const float &pbLimit);

  // Set the random number generator seed for the addition of errors
  bool setseed(const int seed);

  // Arrange to corrupt with existing calibration
  //   (cf Calibrater setapply)
  bool setapply (const std::string& type,
                 const double& t,
                 const std::string& table,
                 const std::string& spw,
                 const std::string& field,
                 const std::string& interp,
                 const bool& calwt,
                 const Vector<int>& spwmap,
                 const float& opacity);

  // Apply antenna-based gain errors
  bool setgain(const std::string& mode,
	       const std::string& table,
	       const Quantity& interval,
	       const Vector<double>& amplitude);

  bool settrop(const std::string& mode,
	       const std::string& table,
	       const float pwv,
	       const float deltapwv,
	       const float beta,
	       const float windspeed);

  // Apply antenna pointing and squint errors
  bool setpointingerror(const std::string& epJTableName,
			const bool applyPointingOffsets,
			const bool doPBCorrection);

  // Apply polarization leakage errors
  bool setleakage(const std::string& mode, const std::string& table,
		  //const Quantity& interval, 
		  const Vector<double>& amplitude,
		  const Vector<double>& offset);

  // Apply bandpass errors
  bool setbandpass(const std::string& mode, const std::string& table,
		   const Quantity& interval, const Vector<double>& amplitude);

  // Simulate the parallactic angle phase effect
  bool setpa(const std::string& mode, const std::string& table,
	     const Quantity& interval);

  // Simulate quasi-realistic thermal noise, which can depend upon
  // elevation, bandwidth, antenna diameter, as expected
  bool oldsetnoise(const std::string& mode,
		   const std::string& table,
		   const Quantity& simplenoise,
		   const float antefficiency,
		   const float correfficiency,
		   const float spillefficiency,
		   const float tau,
		   const float trx,
		   const float tatmos,
		   const float tcmb);

  bool setnoise(const std::string& mode,
		const std::string& caltable,
		const Quantity& simplenoise,
		// if blank, not stored
		// or ATM calculation
		const Quantity& pground,
		const float relhum,
		const Quantity& altitude,
		const Quantity& waterheight,
		const Quantity& pwv,
		// user-specified tau and tatmos 
		const float tatmos,
		const float tau,
		//
		const float antefficiency,
		const float spillefficiency,
		const float correfficiency,
		const float trx,
		const float tground,
		const float tcmb,
		const bool OTF);

  // apply errors to the data in our MS
  bool corrupt();

  // Set limits
  bool setlimits(const double shadowFraction,
		 const Quantity& elevationLimit);

  // Set autocorrelation weight
  bool setauto(const double autocorrwt);


  // add new visibilities as described by the set methods to an existing
  // or just created measurement set
  bool observe(const std::string& sourcename, const std::string& spwname,
	       const Quantity& startTime, 
	       const Quantity& stopTime,
	       const bool add_observation,
	       const bool state_sig,
	       const bool state_ref,
	       const double& state_cal,
	       const double& state_load,
	       const unsigned int state_sub_scan,
	       const std::string& state_obs_mode,
	       const std::string& observername,
	       const std::string& projectname);


  bool observemany(const Vector<std::string>& sourcenames, const std::string& spwname,
		   const Vector<Quantity>& startTimes, 
		   const Vector<Quantity>& stopTimes,
		   const Vector<MDirection>& directions,
		   const bool add_observation,
		   const bool state_sig,
		   const bool state_ref,
		   const double& state_cal,
		   const double& state_load,
		   const unsigned int state_sub_scan,
		   const std::string& state_obs_mode,
		   const std::string& observername,
		   const std::string& projectname);
    

  // Given a model image, predict the visibilities onto the (u,v) coordinates
  // of our MS
  bool predict(const Vector<std::string>& modelImage,
	       const std::string& compList,
	       const bool incremental);

  std::string state();

  bool summary();

  bool resetviscal();
  bool resetimcal();
  bool reset();

  // Set the processing options
  bool setoptions(const std::string& ftmachine, const int cache, const int tile,
		  const std::string& gridfunction, const MPosition& mLocation,
		  const float padding, const int facets,
		  const double maxData,const int wprojPlanes);

 
  // Set the print level
  inline void setPrtlev(const int& prtlev) { prtlev_=prtlev; };
  // Return print (cout) level
  inline int& prtlev() { return prtlev_; };

  
private:

  
  // Arrange to corrupt with simulated calibration
  //   (cf Calibrater setapply)
  bool create_corrupt(Record& simpar);

  // Prints an error message if the newsimulator DO is detached and returns True.
  bool detached() const;

  // set up some defaults
  void defaults();

  // Make a VisSet if needed
  void makeVisSet();

  // print out some help about create()
  // Format direction nicely
  std::string formatDirection(const MDirection& direction);

  // Format time nicely
  std::string formatTime(const double time);
  
  // individual summary() functions
  // <group>
  bool createSummary(LogIO& os);
  bool configSummary(LogIO& os);
  bool fieldSummary(LogIO& os);
  bool spWindowSummary(LogIO& os);
  bool feedSummary(LogIO& os);
  bool timeSummary(LogIO& os);

  bool predictSummary(LogIO& os);
  bool vpSummary(LogIO& os);
  bool optionsSummary(LogIO& os);

  bool corruptSummary(LogIO& os);
  bool noiseSummary(LogIO& os);
  // </group>


  // SkyEquation management
  // <group>
  bool createSkyEquation( const Vector<std::string>& image, const std::string complist);
  void destroySkyEquation();
  // </group>

  std::string msname_p;
  MeasurementSet* ms_p;
  MeasurementSet* mssel_p;
  VisSet* vs_p;

  int seed_p;

  ACoh     *ac_p;

  SkyEquation* se_p;
  CleanImageSkyModel* sm_p;
  FTMachine *ft_p;
  ComponentFTMachine *cft_p;

  int nmodels_p;
  Block<PagedImage<float>* > images_p;
  ComponentList *componentList_p;

  std::string ftmachine_p, gridfunction_p;
  int cache_p, tile_p;
  MPosition mLocation_p;
  float padding_p;
  bool MSMayBeOK;
  int facets_p;
  int wprojPlanes_p;
  long maxData_p;


  // info for coordinates and station locations
  // <group>
  bool           areStationCoordsSet_p;
  std::string         telescope_p;
  Vector<double> x_p;
  Vector<double> y_p;
  Vector<double> z_p;
  Vector<double>  diam_p;
  Vector<double>  offset_p;
  Vector<std::string> mount_p;
  Vector<std::string> antName_p;
  Vector<std::string> padName_p;
  std::string         coordsystem_p;
  MPosition      mRefLocation_p;
  // </group>

  // info for observed field parameters
  // <group>

  int nField;
  Vector<std::string> 	sourceName_p;
  Vector<std::string>        calCode_p;
  Vector<MDirection>	sourceDirection_p;
  Vector<Quantity>      distance_p;

  // </group>
  // VisEquation handles corruption by visibility calibration effects
  VisEquation ve_p;
  // Generic container for any number of calibration effects to corrupt with
  Block<VisCal*> vc_p;

  // info for spectral window parameters
  // <group>

  // spectral windows data
  // <group>
  // RI 20091107 durn. whoever build this didn't enable multiple spw.
  // we'll at least get some functionality here, but there are probably
  // combinations of pols etc that won't properly report here. 
  // better than now, when it doesn't even report more than one spw.
  int nSpw;
  Vector<std::string> 	spWindowName_p;
  Vector<int>		nChan_p;
  Vector<Quantity>     	startFreq_p;
  Vector<Quantity>     	freqInc_p;
  Vector<Quantity>     	freqRes_p;
  Vector<std::string>     	stokesString_p;
  // </group>
  // </group>


  // Feed information (there will be much more coming,
  // but we are brain dead at this moment).
  std::string feedMode_p;
  int nFeeds_p;
  bool feedsHaveBeenSet;
  bool feedsInitialized;

  // Some times which are required for settimes
  // <group>
  Quantity integrationTime_p;
  bool     useHourAngle_p;
  MEpoch   refTime_p;
  bool timesHaveBeenSet_p;
  // </group>

  // Some parameters for voltage pattern (vp):
  // <group>
  bool doVP_p;			// Do we apply VP or not?
  bool doDefaultVP_p;		// Do we use the default VP for this telescope?
  std::string vpTableStr_p;		// Otherwise, use the VP specified in this Table
  Quantity  parAngleInc_p;	// Parallactic Angle increment
  Quantity  skyPosThreshold_p;  // a tolerance in the pointing center position
  float pbLimit_p;              // The PB level (in percentage) after which the PB is assumed to be zero
  BeamSquint::SquintType  squintType_p;	// Control of squint to use
  VPSkyJones* vp_p;		// pointer to VPSkyJones for the sky equation
  VPSkyJones* gvp_p;		// pointer to VPSkyJones for the sky equation
  // </group>

  // Saving some information about the various corrupting terms
  // <group>
  std::string noisemode_p;
  // </group>

  // Cache the newsimulator
  NewMSSimulator* sim_p;

  // The Jones matrix to hold the antenna pointing offsets and the
  // associated table name.  if applyPointingOffsets is False, only
  // VLA polarization squint will be included in EPJones.  If
  // doPBCorrection is True, the model image will be divided by the
  // primary beam before being used to predict the visibilities.
  // <group>
  //  EPJones *epJ_p;
  std::string epJTableName_p;
  bool applyPointingOffsets_p;
  bool doPBCorrection_p;
  // </group>
  
  int prtlev_;

};

} //# NAMESPACE CASACORE - END

#endif
