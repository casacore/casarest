//# FluxStandard.h: Compute flux densities for standard reference sources
//# Copyright (C) 1996,1997,1999,2001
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
//# $Id: FluxStandard.h 21451 2014-06-10 07:48:08Z gervandiepen $

#ifndef COMPONENTS_FLUXSTANDARD_H
#define COMPONENTS_FLUXSTANDARD_H

#include <casacore/casa/aips.h>
#include <string>
#include <components/ComponentModels/Flux.h>
#include <casacore/measures/Measures/MDirection.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

// Forward declarations

class MEpoch;        //#include <casacore/measures/Measures/MEpoch.h>
class MFrequency;    //#include <casacore/measures/Measures/MFrequency.h>
class SpectralModel; //#include <components/ComponentModels/SpectralModel.h>

// <summary> 
// FluxStandard: Compute flux densities for standard reference sources
// </summary>

// <use visibility=export>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
// <li><linkto class="Flux">Flux</linkto> module
// </prerequisite>
//
// <etymology>
// From "flux density" and "standard".
// </etymology>
//
// <synopsis>
// The FluxStandard class provides a means to compute total flux
// densities for specified sources on a standard
// flux density scale, such as that established by Baars or
// Perley and Taylor.
// </synopsis>
//
// <example>
// <srcblock>
// </srcblock>
// </example>
//
// <motivation>
// Encapsulate information on standard flux density computation in one class.
// </motivation>
//
// <todo asof="99/06/01">
// <li> closer integration into component models.
// </todo>

class FluxStandard
{
 public:
  // Flux scale types.
  // Standards which do not include resolution info must come before
  // HAS_RESOLUTION_INFO, and those with it must come after.
  enum FluxScale {
    // Perley (1990); plus Reynolds (1934-638; 7/94); Baars (3C138)
    PERLEY_90 = 0,

    // Perley and Taylor (1995.2); plus Reynolds (1934-638; 7/94)
    PERLEY_TAYLOR_95,

    // Perley and Taylor (1999.2); plus Reynolds (1934-638; 7/94)
    PERLEY_TAYLOR_99,

    // Baars scale
    // Baars J. W. M., Genzel R., Pauliny-Toth I. I. K., et al., 1977,
    // A&A, 61, 99
    // http://cdsads.u-strasbg.fr/abs/1977A%26A....61...99B
    BAARS,

    // Perley-Butler 2010 Scale (using VLA [not EVLA!] data)
    PERLEY_BUTLER_2010,

    // Perley-Butler 2013 (include time variable sources)
    PERLEY_BUTLER_2013,

    // Scaife & Heald 2012MNRAS.423L..30S
    // broadband low-frequency flux scale for frequencies <~500 MHz
    SCAIFE_HEALD_2012,

    HAS_RESOLUTION_INFO,

    // Estimate the flux density for a Solar System object using a JPL Horizons
    // ephemeris/data page and model provided by Bryan Butler.
    SS_JPL_BUTLER = HAS_RESOLUTION_INFO,

    // The number of standards in this enumerator.
    NUMBER_STANDARDS
  };

  // Default constructor, and destructor
  FluxStandard(const FluxStandard::FluxScale scale =
               FluxStandard::PERLEY_TAYLOR_99);
  ~FluxStandard();

  // Compute the flux density for a specified source at a specified frequency
  bool compute (const std::string& sourceName, const MDirection& sourceDir, const MFrequency& mfreq, const MEpoch& mtime,
		Flux<double>& value, Flux<double>& error);

  // Compute the flux density for a specified source at a specified frequency
  //#/// Added to build casarest with nrao-nov12
  bool compute (const std::string& sourceName, const MFrequency& mfreq,
		Flux<double>& value, Flux<double>& error);
  bool compute(const std::string& sourceName,
               const Vector<MFrequency>& mfreqs,
	       Vector<Flux<double> >& values,
               Vector<Flux<double> >& errors);
  bool compute(const std::string& sourceName,
               const Vector<Vector<MFrequency> >& mfreqs,
               Vector<Vector<Flux<double> > >& values,
               Vector<Vector<Flux<double> > >& errors);

  // Compute the flux densities and their uncertainties for a specified source
  // at a set of specified frequencies.
  bool compute(const std::string& sourceName,
               const MDirection& sourceDir,
               const Vector<MFrequency>& mfreqs,
               const MEpoch& mtime,
	       Vector<Flux<double> >& values,
               Vector<Flux<double> >& errors,
               const bool verbose=true);

  // Compute the flux densities and their uncertainties for a specified source
  // for a set of sets of specified frequencies, i.e. mfreqs[spw] is a set of
  // frequencies for channels in spectral window spw, and values and errors are
  // arranged the same way.
  bool compute(const std::string& sourceName,
               const MDirection& sourceDir,
               const Vector<Vector<MFrequency> >& mfreqs,
               const MEpoch& mtime,
               Vector<Vector<Flux<double> > >& values,
               Vector<Vector<Flux<double> > >& errors);

  // Like compute, but it also saves a set of ComponentLists for the source to
  // disk and puts the paths (sourceName_mfreq_mtime.cl) in clnames, making it
  // suitable for resolved sources.
  // mtime is ignored for nonvariable objects.
  // Solar System objects are typically resolved and variable!
  // The ComponentList names are formed from prefix, sourceName, the
  // frequencies, and times.
  bool computeCL(const std::string& sourceName, const Vector<Vector<MFrequency> >& mfreqs,
                 const MEpoch& mtime, const MDirection& position,
                 Vector<Vector<Flux<double> > >& values,
                 Vector<Vector<Flux<double> > >& errors,
                 Vector<std::string>& clnames, const std::string& prefix="");

  // set interpolation method for a time-variable source
  void setInterpMethod(const std::string& interpmethod);
  

  // Take a component cmp and save it to a ComponentList on disk, returning the
  // pathname.  ("" if unsuccessful, sourceName_mfreqGHzDateTime.cl otherwise)
  //
  // This is also used outside of FluxStandard, but it is declared here instead
  // of in ComponentList because it is somewhat specialized, mainly in setting
  // up the pathname.  The ComponentList name is formed from prefix, sourceName,
  // mfreq, and mtime.
  //
  static std::string makeComponentList(const std::string& sourceName, const MFrequency& mfreq,
                                  const MEpoch& mtime, const Flux<double>& fluxval,
                                  const ComponentShape& cmp,
                                  const SpectralModel& spectrum,
				  const std::string& prefix="");

  // Variation of the above that will fill a TabularSpectrum with mfreqs and
  // values if appropriate.
  static std::string makeComponentList(const std::string& sourceName,
                                  const Vector<MFrequency>& mfreqs,
                                  const MEpoch& mtime,
                                  const Vector<Flux<double> >& values,
                                  const ComponentShape& cmp,
                                  const std::string& prefix="");

  // Decode a string representation of the standard or catalog name
  static bool matchStandard(const std::string& name,
			    FluxStandard::FluxScale& stdEnum,
			    std::string& stdName);

  // Return a standard string description for each scale or catalog
  static std::string standardName(const FluxStandard::FluxScale& stdEnum);

 private:
  // Flux scale in use
  FluxStandard::FluxScale itsFluxScale;

  bool has_direction_p;

  MDirection direction_p;

  std::string interpmethod_p;
};

} //# NAMESPACE CASACORE - END

#endif
