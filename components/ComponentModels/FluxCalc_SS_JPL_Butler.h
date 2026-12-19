//# FluxCalc_SS_JPL_Butler.h: class for getting the fluxes and angular
//# diameters of various Solar System objects.
//# Copyright (C) 2010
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

#ifndef COMPONENTS_FLUXCALC_SS_JPL_BUTLER_H
#define COMPONENTS_FLUXCALC_SS_JPL_BUTLER_H

//# include directives
#include <casacore/casa/aips.h>
#include <string>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/measures/Measures/MEpoch.h>
//#include <casacore/measures/Measures/MFrequency.h>
#include <casacore/measures/Measures/MDirection.h>
#include <components/ComponentModels/Flux.h>
#include <casacore/tables/Tables/ScalarColumn.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

class MFrequency;
//class ScalarColumn<Double>;  There doesn't seem to be a way to forward
//declare a template.

// <summary> 
// FluxCalc_SS_JPL_Butler: Compute flux densities and get angular diameters 
// for standard Solar System reference sources.
// </summary>

// <use visibility=export>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
// <li><linkto class="FluxStandard">FluxStandard</linkto> module
// </prerequisite>
//
// <etymology>
// From "flux density",
//      "Solar System",
//      "JPL" (ephemeris provides position and angular diameter),
//      and (Bryan) "Butler" (provides model to convert the above to a flux density).
// </etymology>
//
// <synopsis>
// This class organizes a set of functions to compute expected flux densities
// and angular diameters for several Solar System sources commonly used for
// flux calibration in (sub)mm astronomy.
// </synopsis>
//
// <example>
// <srcblock>
// </srcblock>
// </example>
//
// <motivation>
// Make available and encapsulate the Butler Solar System flux density models.
// </motivation>
//
// <todo asof="10/07/07">
// <li> Support more complicated (image) models.
// <li> Support a choice of models for a given object.
// <li> Refine the error estimate by looking at the extremes of the time and
//      frequency intervals.
// </todo>

class FluxCalc_SS_JPL_Butler
{
 public:
  // Default constructor; provided mainly so an array of these can be made more
  // easily.  (Not that there appears to be an immediate need for that.)
  FluxCalc_SS_JPL_Butler();

  // The more useful constructor.
  FluxCalc_SS_JPL_Butler(const std::string& objname, const MEpoch& time);
  
  ~FluxCalc_SS_JPL_Butler();

  // Chooses an object, and returns whether was successful.  It ignores the
  // case of objname.
  bool setObj(const std::string& objname);
  
  void setTime(const MEpoch& time);
  //void setFreq(const MFrequency& freq);

  // These return whether or not the item has been set, and if has, copy their
  // item to the arg.
  bool getName(std::string& output) const;
  bool getTime(MEpoch& output) const;
  //Bool getFreq(MFrequency& output) const;

  // Returns the default direction (N. Pole) on failure.
  MDirection getDirection();

  // Sets angdiam to the source's angular diameter in radians and returns the
  // object's component type (i.e. DISK), or UNKNOWN_SHAPE on failure.
  ComponentType::Shape getShape(double& angdiam);

  // Returns the distance from the object to the Sun in AU, or -1 if unknown.
  double getHeliocentricDist();

  // returns the number of objects supported by this class.
  unsigned int n_known() const;
  
  // Compute the flux densities, their uncertainties, and the angular diameter
  // of the calibration source for a set of frequencies.  It will try to read
  // the right table in data/ephemerides/JPL-Horizons/.
  //
  // Return value:
  //    the model's shape, or UNKNOWN_SHAPE on failure.
  // Inputs:
  //    must be already set, or it returns UNKNOWN_SHAPE.
  //    report: If False, suppress logger messages like e.g. references for the
  //            temperature.  Intended for use in a loop, i.e. print the
  //            messages for the 1st spw but do not repeat them for the others.
  // Output args:
  //    value: the calculated flux.
  //    error: the estimated uncertainty of value.
  //    angdiam: angular diameter in radians
  ComponentType::Shape compute(Vector<Flux<double> >& values,
                               Vector<Flux<double> >& errors, double& angdiam,
                               const Vector<MFrequency>& mfreqs,
			       const bool report=true);

  // Same as the above, but for a set of sets of frequencies, i.e.
  // mfreqs[spw] is a set of frequencies for channels in spectral window spw.
  ComponentType::Shape compute(Vector<Vector<Flux<double> > >& values,
                               Vector<Vector<Flux<double> > >& errors,
                               double& angdiam,
                               const Vector<Vector<MFrequency> >& mfreqs);
 private:
  enum KnownObjects {
    Mercury = 0,
    Venus,
    // Earth, // Too highly resolved
    Mars,
    Jupiter,
    Io,
    Ganymede,
    Europa,
    Callisto,
    // Saturn, // Modeling the rings is too complicated.
    Titan,
    Uranus,
    Neptune,
    Triton,
    Pluto,
    Ceres,
    Pallas,
    Vesta,
    Juno,
    Victoria,
    Davida,
    N_KNOWN
  };

  // Tries to set objnum_p to the KnownObject matching name_p.
  // Returns whether or not it found a match.
  bool setObjNum();

  // Reads a JPL-Horizons ephemeris table to get temperature_p,
  // r_p (heliocentric distance), delta_p (geocentric distance),
  // and phang_p (phase angle).
  // Returns whether or not it was able to get the info.
  bool readEphem();
  
  // Compute the flux densities assuming a uniform disk blackbody,
  // and their uncertainties.
  // It does not check whether everything is setup, since it assumes
  // compute() already took care of it!
  void compute_BB(Vector<Flux<double> >& values,
                  Vector<Flux<double> >& errors, const double angdiam,
                  const Vector<MFrequency>& mfreqs);

  // Like compute_BB(), except it uses a graybody model where each frequency
  // has a corresponding temperature.
  void compute_GB(Vector<Flux<double> >& values,
                  Vector<Flux<double> >& errors, const double angdiam,
                  const Vector<MFrequency>& mfreqs,
                  const Vector<double>& temps);

  void compute_venus(Vector<Flux<double> >& values,
		     Vector<Flux<double> >& errors, const double angdiam,
		     const Vector<MFrequency>& mfreqs);
  void compute_jupiter(Vector<Flux<double> >& values,
                       Vector<Flux<double> >& errors, const double angdiam,
                       const Vector<MFrequency>& mfreqs);
  void compute_uranus(Vector<Flux<double> >& values,
                      Vector<Flux<double> >& errors, const double angdiam,
                      const Vector<MFrequency>& mfreqs);
  void compute_neptune(Vector<Flux<double> >& values,
                       Vector<Flux<double> >& errors, const double angdiam,
                       const Vector<MFrequency>& mfreqs);
  void compute_pluto(Vector<Flux<double> >& values,
                     Vector<Flux<double> >& errors, const double angdiam,
                     const Vector<MFrequency>& mfreqs);

  // Uses objnum_p to look up a mean temperature, and uses that.
  // report: If False, suppress logger messages like references for the
  // temperature.  Intended for use in a loop, i.e. print the
  // messages for the 1st spw but do not repeat them for the others.
  // Returns whether or not it was successful.
  bool compute_constant_temperature(Vector<Flux<double> >& values,
				    Vector<Flux<double> >& errors,
				    const double angdiam,
				    const Vector<MFrequency>& mfreqs,
				    const bool report=true);

  // Find the row in mjd closest to time_p, and the rows just before and after
  // it, taking boundaries into account.
  bool get_row_numbers(unsigned int& rowbef, unsigned int& rowclosest, unsigned int& rowaft,
		       const ScalarColumn<double>& mjd);

  // Put a quadratic, linear, or nearest neighbor interpolation of colname into
  // val.  Returns whether or not it did it.
  // verbose: Send a message to the logger if nearest neighbor is used.
  static bool get_interpolated_value(double& val, const std::string& colname,
                                     const Table& tab, const unsigned int rowbef,
                                     const unsigned int rowclosest, const unsigned int rowaft,
                                     const double f, const double dt,
                                     const double tp1mt0, const double t0mtm1,
                                     const bool verbose=true);

  // Data members which are initialized in the c'tor's initialization list:
  std::string     name_p;
  bool       hasName_p;
  MEpoch     time_p;
  bool       hasTime_p;
  // MFrequency freq_p;
  // Bool       hasFreq_p;
  bool       hasEphemInfo_p;
  Unit       hertz_p;           // make it static and/or const?
  bool       has_ra_p;
  bool       has_dec_p;
  bool       has_illu_p;

  // These are also initialized by the c'tor, but not in the initialization
  // list:
  FluxCalc_SS_JPL_Butler::KnownObjects objnum_p;
  bool                                 hasObjNum_p;

  // Data members that are not initialized by the c'tor:
  double temperature_p; // in K
  double mean_rad_p;    // in AU (really!)
  double r_p;           // heliocentric distance in AU
  double delta_p;       // geocentric distance in AU
  double phang_p;       // Phase angle in radians.
  bool   has_r_p;
  double illu_p;        // Illumination, as a fraction.
  double ra_p;          // RA, in deg.
  double dec_p;         // Declination, in deg.
};


} //# NAMESPACE CASACORE - END

#endif
