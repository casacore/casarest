//# GaussianShape.cc:
//# Copyright (C) 1998,1999,2000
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
//# $Id: GaussianShape.cc 21451 2014-06-10 07:48:08Z gervandiepen $

#include <components/ComponentModels/GaussianShape.h>
#include <cfloat>
#include <numbers>
#include <string>
#include <components/ComponentModels/Flux.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogOrigin.h>
#include <casacore/casa/BasicSL/Constants.h>
#include <casacore/casa/BasicMath/Math.h>
#include <casacore/measures/Measures/MCDirection.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/Measures/MeasConvert.h>
#include <casacore/measures/Measures/MeasRef.h>
#include <casacore/casa/Quanta/MVAngle.h>
#include <casacore/casa/Quanta/MVDirection.h>
#include <casacore/casa/Quanta/Quantum.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/BasicSL/String.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

GaussianShape::GaussianShape()
  :TwoSidedShape(),
   itsShape(1.0, 0.0, 0.0, Quantity(1,"'").getValue("rad"), 1.0, 0.0),
   itsFT(itsShape)
{
  itsShape.setFlux(1.0);
  updateFT();
  DebugAssert(ok(), AipsError);
}

GaussianShape::GaussianShape(const MDirection& direction, 
			     const Quantum<double>& majorAxis,
			     const Quantum<double>& minorAxis,
			     const Quantum<double>& positionAngle)
  :TwoSidedShape(direction, majorAxis.getFullUnit(),
		 minorAxis.getFullUnit(), positionAngle.getFullUnit()),
   itsShape(1.0, 0.0, 0.0, majorAxis.getValue("rad"),
	    minorAxis.getValue("rad")/majorAxis.getValue("rad"),
	    positionAngle.getValue("rad")),
   itsFT(itsShape)
{
  // Adjust the flux of the Gaussian now that the width is correctly set
  itsShape.setFlux(1.0);
  updateFT();
  DebugAssert(ok(), AipsError);
}

GaussianShape::GaussianShape(const MDirection& direction,
			     const Quantum<double>& width,
			     const double axialRatio,
			     const Quantum<double>& positionAngle)
  :TwoSidedShape(direction, width.getFullUnit(),
		 width.getFullUnit(), positionAngle.getFullUnit()),
   itsShape(1.0, 0.0, 0.0, width.getValue("rad"), axialRatio,
	    positionAngle.getValue("rad")),
   itsFT(itsShape)
{
  // Adjust the flux of the Gaussian now that the width is correctly set
  itsShape.setFlux(1.0);
  updateFT();
  DebugAssert(ok(), AipsError);
}

GaussianShape::GaussianShape(const GaussianShape& other) 
  :TwoSidedShape(other),
   itsShape(other.itsShape),
   itsFT(other.itsFT)
{
  DebugAssert(ok(), AipsError);
}

GaussianShape::~GaussianShape() {
  DebugAssert(ok(), AipsError);
}

GaussianShape& GaussianShape::operator=(const GaussianShape& other) {
  if (this != &other) {
    TwoSidedShape::operator=(other);
    itsShape = other.itsShape;
    itsFT = other.itsFT;
  }
  DebugAssert(ok(), AipsError);
  return *this;
}

ComponentType::Shape GaussianShape::type() const {
  DebugAssert(ok(), AipsError);
  return ComponentType::GAUSSIAN;
}

void GaussianShape::setWidthInRad(const double majorAxis,
				  const double minorAxis,
				  const double positionAngle) {
  Vector<double> angle(2);
  angle(0) = majorAxis;
  angle(1) = minorAxis;
  itsShape.setWidth(angle);
  itsShape.setPA(positionAngle);
  // Adjusting the width normally keeps the height constant and modifies the
  // flux. Modify this behaviour by restoring the flux
  itsShape.setFlux(1.0);
  updateFT();
  DebugAssert(ok(), AipsError);
}

double GaussianShape::majorAxisInRad() const {
  DebugAssert(ok(), AipsError);
  return itsShape.majorAxis();
}

double GaussianShape::minorAxisInRad() const {
  DebugAssert(ok(), AipsError);
  return itsShape.minorAxis();
}

double GaussianShape::axialRatio() const {
  DebugAssert(ok(), AipsError);
  return itsShape.axialRatio();
}

double GaussianShape::positionAngleInRad() const {
  DebugAssert(ok(), AipsError);
  return itsShape.PA();
}

double GaussianShape::sample(const MDirection& direction,
			     const MVAngle& pixelLatSize,
			     const MVAngle& pixelLongSize) const {
  DebugAssert(ok(), AipsError);
  const MDirection& compDir(refDirection());
  const MDirection::Ref& compDirFrame(compDir.getRef());
  const MDirection::MVType* compDirValue = &(compDir.getValue());
  bool deleteValue = false;
  // Convert direction to the same frame as the reference direction
  if (ComponentShape::differentRefs(direction.getRef(), compDirFrame)) {
    compDirValue = new MDirection::MVType
      (MDirection::Convert(compDir, direction.getRef())().getValue());
    deleteValue = true;
  }
  const MDirection::MVType& dirValue = direction.getValue();
  const double separation = compDirValue->separation(dirValue);
  double retVal = 0.0;
  if (separation < 4 * itsShape.majorAxis()) {
    const double pa = - compDirValue->positionAngle(dirValue);
    retVal = pixelLatSize.radian() * pixelLongSize.radian() * 
      itsShape(separation*sin(pa), separation*cos(pa));
  }
  if (deleteValue) delete compDirValue;
  return retVal;
}

void GaussianShape::sample(Vector<double>& scale,
			   const Vector<MDirection::MVType>& directions, 
			   const MDirection::Ref& refFrame,
			   const MVAngle& pixelLatSize,
			   const MVAngle& pixelLongSize) const {
  DebugAssert(ok(), AipsError);
  const unsigned int nSamples = directions.nelements();
  DebugAssert(scale.nelements() == nSamples, AipsError);

  const MDirection& compDir(refDirection());
  const MDirection::Ref& compDirFrame(compDir.getRef());
  const MDirection::MVType* compDirValue = &(compDir.getValue());
  bool deleteValue = false;
  // Convert direction to the same frame as the reference direction
  if (refFrame != compDirFrame) {
    compDirValue = new MDirection::MVType
      (MDirection::Convert(compDir, refFrame)().getValue());
    deleteValue = true;
  }
  const double pixArea = pixelLatSize.radian() * pixelLongSize.radian();
  const double maxSep = 4.0 * itsShape.majorAxis();
  double separation, pa;
  for (unsigned int i = 0; i < nSamples; i++) {
    const MDirection::MVType& dirVal = directions(i);
    separation = compDirValue->separation(dirVal);
    if (separation > maxSep) {
      scale(i) = 0.0;
    } else {
      pa = - compDirValue->positionAngle(dirVal);
      scale(i) = pixArea * itsShape(separation*sin(pa), separation*cos(pa));
    }
  }
  if (deleteValue) delete compDirValue;
}

DComplex GaussianShape::visibility(const Vector<double>& uvw,
				   const double& frequency) const {
  DebugAssert(uvw.nelements() == 3, AipsError);
  DebugAssert(frequency > 0, AipsError);
  DebugAssert(ok(), AipsError);
  const double wavenumber = frequency/C::c;
  return DComplex(itsFT(-uvw(0)*wavenumber, uvw(1)*wavenumber), 0.0);
}

void GaussianShape::visibility(Vector<DComplex>& scale,
			       const Matrix<double>& uvw,
			       const double& frequency) const {
  ComponentShape::visibility(scale, uvw, frequency);
}

void GaussianShape::visibility(Matrix<DComplex>& scale,
			       const Matrix<double>& uvw,
			       const Vector<double>& frequency) const {
  ComponentShape::visibility(scale, uvw, frequency);
}

ComponentShape* GaussianShape::clone() const {
  DebugAssert(ok(), AipsError);
  ComponentShape* tmpPtr = new GaussianShape(*this);
  AlwaysAssert(tmpPtr != 0, AipsError);
  return tmpPtr;
}

bool GaussianShape::ok() const {
  // The LogIO class is only constructed if an error is detected for
  // performance reasons. Both function static and file static variables
  // where considered and rejected for this purpose.
  if (!TwoSidedShape::ok()) return false;
  if (!near(itsShape.flux(), double(1.0), 10*DBL_EPSILON)) {
    LogIO logErr(LogOrigin("GaussianCompRep", "ok()"));
    logErr << LogIO::SEVERE << "The internal Gaussian shape does not have"
	   << " unit area"
           << " unit area: " << itsShape.flux() << " difference from 1: "<< itsShape.flux()-1.0
           << LogIO::POST;
    return false;
  }
  if (!near(itsFT.height(), 1.0, 10*DBL_EPSILON)) {
    LogIO logErr(LogOrigin("GaussianCompRep", "ok()"));
    logErr << LogIO::SEVERE << "The cached Fourier Transform of"
	   << " the internal Gaussian shape does not have"
	   << " unit height"
           << LogIO::POST;
    return false;
  }
  return true;
}

const ComponentShape* GaussianShape::getPtr() const {
    return this;
}

Quantity GaussianShape::getArea() const {
	double majorAxis = itsShape.majorAxis();
	double minorAxis = itsShape.minorAxis();

	Quantity area(std::numbers::pi/(4*std::numbers::ln2) * majorAxis * minorAxis, "sr");
	return area;
}

void GaussianShape::updateFT() {
  const double factor = 4.0*std::numbers::ln2/std::numbers::pi;
  Vector<double> width(2);
  width(0) = factor/itsShape.minorAxis();
  width(1) = factor/itsShape.majorAxis();
  itsFT.setWidth(width);
  itsFT.setPA(itsShape.PA() + (std::numbers::pi / 2.0));
}

std::string GaussianShape::sizeToString() const {
	return TwoSidedShape::sizeToString(
		Quantity(itsShape.majorAxis(), "rad"),
		Quantity(itsShape.minorAxis(), "rad"),
		Quantity(itsShape.PA(), "rad"), true,
		majorAxisError(), minorAxisError(),
		positionAngleError()
	);
}





// Local Variables: 
// compile-command: "gmake GaussianShape"
// End: 

} //# NAMESPACE CASACORE - END

