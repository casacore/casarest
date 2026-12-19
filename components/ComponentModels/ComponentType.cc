//# ComponentType.cc:  this defines ComponentType.cc
//# Copyright (C) 1997,1998,1999,2001,2002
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
//# $Id: ComponentType.cc 21451 2014-06-10 07:48:08Z gervandiepen $

#include <components/ComponentModels/ComponentType.h>
#include <casacore/casa/BasicSL/String.h>
#include <string>
#include <casacore/casa/BasicSL/String.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

std::string ComponentType::name(ComponentType::Shape shapeEnum) {
  switch (shapeEnum) {
  case ComponentType::POINT: 
    return "Point";
  case ComponentType::GAUSSIAN:
    return "Gaussian";
  case ComponentType::DISK:
    return "Disk";
  case ComponentType::LDISK:
    return "Limbdarkeneddisk";
  default:
    return "Unknown";
  };
}

ComponentType::Shape ComponentType::shape(const std::string & shapeName) {
  std::string canonicalCase(shapeName);
  canonicalCase = casacore::capitalize(canonicalCase);
  ComponentType::Shape s;
  std::string s2;
  for (unsigned int i = 0; i < NUMBER_SHAPES; i++) {
    s = static_cast<ComponentType::Shape>(i);
    s2 = ComponentType::name(s);
    if ((s2.find(canonicalCase) != std::string::npos)) {
      return s;
    }
  }
  return ComponentType::UNKNOWN_SHAPE;
}

std::string ComponentType::name(ComponentType::Polarisation fluxEnum) {
  switch (fluxEnum) {
  case ComponentType::STOKES: 
    return "Stokes";
  case ComponentType::LINEAR:
    return "Linear";
  case ComponentType::CIRCULAR:
    return "Circular";
  default:
    return "Unknown";
  };
}

ComponentType::Polarisation ComponentType::polarisation(const std::string &
     						        polarisationName) {
  std::string canonicalCase(polarisationName);
  canonicalCase = casacore::capitalize(canonicalCase);
  ComponentType::Polarisation s;
  std::string s2;
  for (unsigned int i = 0; i < NUMBER_POLARISATIONS; i++) {
    s = static_cast<ComponentType::Polarisation>(i);
    s2 = ComponentType::name(s);
    if ((s2 == canonicalCase)) {
      return s;
    }
  }
  return ComponentType::UNKNOWN_POLARISATION;
}

std::string ComponentType::name(ComponentType::SpectralShape spectralEnum) {
  switch (spectralEnum) {
  case ComponentType::CONSTANT_SPECTRUM:
    return "Constant";
  case ComponentType::SPECTRAL_INDEX:
    return "Spectral Index";
  case ComponentType::TABULAR_SPECTRUM:
    return "Tabular Spectrum";
  default:
    return "Unknown";
  };
}

ComponentType::SpectralShape ComponentType::spectralShape(const std::string &
							  spectralName) {
  std::string canonicalCase(spectralName);
  canonicalCase = casacore::capitalize(canonicalCase);
  ComponentType::SpectralShape s;
  std::string s2;
  for (unsigned int i = 0; i < NUMBER_SPECTRAL_SHAPES; i++) {
    s = static_cast<ComponentType::SpectralShape>(i);
    s2 = ComponentType::name(s);
    if ((s2 == canonicalCase)) {
      return s;
    }
  }
  return ComponentType::UNKNOWN_SPECTRAL_SHAPE;
}
// Local Variables: 
// compile-command: "gmake OPTLIB=1 ComponentType"
// End: 

} //# NAMESPACE CASACORE - END

