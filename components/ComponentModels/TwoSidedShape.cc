//# TwoSidedShape.cc:
//# Copyright (C) 1999,2000,2001,2002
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
//# $Id: TwoSidedShape.cc 21465 2014-06-19 05:56:56Z gervandiepen $

#include <components/ComponentModels/TwoSidedShape.h>
#include <cfloat>
#include <numbers>
#include <string>
#include <casacore/casa/iomanip.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/ArrayLogical.h>
#include <casacore/casa/Containers/Record.h>
#include <casacore/casa/Containers/RecordFieldId.h>
#include <casacore/casa/Containers/RecordInterface.h>
#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogOrigin.h>
#include <casacore/casa/BasicSL/Constants.h>
#include <casacore/casa/BasicMath/Math.h>
#include <casacore/casa/Quanta/Quantum.h>
#include <casacore/casa/Quanta/QuantumHolder.h>
#include <casacore/casa/Quanta/MVAngle.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/Utilities/Precision.h>
#include <casacore/casa/BasicSL/String.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

TwoSidedShape::~TwoSidedShape() {
  DebugAssert(ok(), AipsError);
}

TwoSidedShape& TwoSidedShape::operator=(const TwoSidedShape& other) {
  if (this != &other) {
    ComponentShape::operator=(other);
    itsMajUnit = other.itsMajUnit;
    itsMinUnit = other.itsMinUnit;
    itsPaUnit = other.itsPaUnit;
    itsMajErr = other.itsMajErr;
    itsMinErr = other.itsMinErr;
    itsPaErr = other.itsPaErr;
  }
  DebugAssert(ok(), AipsError);
  return *this;
}

void TwoSidedShape::setWidth(const Quantity& majorAxis,
			     const Quantity& minorAxis,
			     const Quantity& positionAngle) {
  itsMajUnit = majorAxis.getFullUnit();
  itsMinUnit = minorAxis.getFullUnit();
  itsPaUnit = positionAngle.getFullUnit();
  const Unit rad("rad");
  setWidthInRad(majorAxis.getValue(rad), minorAxis.getValue(rad), 
		positionAngle.getValue(rad));
  DebugAssert(ok(), AipsError);
}

void TwoSidedShape::setWidth(const Quantum<double>& majorAxis,
			     const double axialRatio,
			     const Quantum<double>& positionAngle) {
  itsMinUnit = itsMajUnit = majorAxis.getFullUnit();
  itsPaUnit = positionAngle.getFullUnit();
  const Unit rad("rad");
  const double majWidth = majorAxis.getValue(rad);
  setWidthInRad(majWidth, majWidth*axialRatio, positionAngle.getValue(rad));
  DebugAssert(ok(), AipsError);
}

Quantum<double> TwoSidedShape::majorAxis() const {
  Quantum<double> retVal(majorAxisInRad(), Unit("rad"));
  retVal.convert(itsMajUnit);
  return retVal;
}

Quantum<double> TwoSidedShape::minorAxis() const {
  Quantum<double> retVal(minorAxisInRad(), Unit("rad"));
  retVal.convert(itsMinUnit);
  return retVal;
}

Quantum<double> TwoSidedShape::positionAngle() const {
  Quantum<double> retVal(positionAngleInRad(), Unit("rad"));
  retVal.convert(itsPaUnit);
  return retVal;
}

double TwoSidedShape::axialRatio() const {
  return minorAxisInRad()/majorAxisInRad();
}

void TwoSidedShape::setErrors(const Quantum<double>& majorAxisError,
			      const Quantum<double>& minorAxisError,
			      const Quantum<double>& positionAngleError) {
  if (ComponentShape::badError(majorAxisError) || 
      ComponentShape::badError(minorAxisError) || 
      ComponentShape::badError(positionAngleError)) {
    LogIO logErr(LogOrigin("TwoSidedShape", "setErrors(...)"));
    logErr << "The errors must be non-negative angular quantities."
	   << LogIO::EXCEPTION;
  }
  itsMajErr = majorAxisError;
  itsMinErr = minorAxisError;
  itsPaErr = positionAngleError;
}

const Quantum<double>& TwoSidedShape::majorAxisError() const {
  return itsMajErr;
}

const Quantum<double>& TwoSidedShape::minorAxisError() const {
  return itsMinErr;
}

const Quantum<double>& TwoSidedShape::positionAngleError() const {
  return itsPaErr;
}

double TwoSidedShape::axialRatioError() const {
  const Unit rad("rad");
  const double relErr = itsMajErr.getValue(rad)/majorAxisInRad() +
    itsMinErr.getValue(rad)/minorAxisInRad();
  return axialRatio() * relErr;
}

void TwoSidedShape::sample(Vector<double>& scale,
			   const Vector<MDirection::MVType>& directions, 
			   const MDirection::Ref& refFrame,
			   const MVAngle& pixelLatSize,
			   const MVAngle& pixelLongSize) const {
  ComponentShape::sample(scale, directions, refFrame, pixelLatSize,
			 pixelLongSize);
}

void TwoSidedShape::visibility(Vector<DComplex>& scale,
			       const Matrix<double>& uvw,
			       const double& frequency) const {
  ComponentShape::visibility(scale, uvw, frequency);
}

void TwoSidedShape::visibility(Matrix<DComplex>& scale,
			       const Matrix<double>& uvw,
			       const Vector<double>& frequency) const {
  ComponentShape::visibility(scale, uvw, frequency);
}

bool TwoSidedShape::isSymmetric() const {
  DebugAssert(ok(), AipsError);
  return true;
}

unsigned int TwoSidedShape::nParameters() const {
  DebugAssert(ok(), AipsError);
  return 3;
}

void TwoSidedShape::setParameters(const Vector<double>& newParms) {
  DebugAssert(newParms.nelements() == nParameters(), AipsError);
  DebugAssert(newParms(0) >= newParms(1), AipsError);
  DebugAssert(abs(newParms(2)) <= (2.0 * std::numbers::pi), AipsError);
  setWidthInRad(newParms(0), newParms(1), newParms(2));
  DebugAssert(ok(), AipsError);
}

Vector<double> TwoSidedShape::parameters() const {
  DebugAssert(ok(), AipsError);
  Vector<double> compParms(3);
  compParms(0) = majorAxisInRad();
  compParms(1) = minorAxisInRad();
  compParms(2) = positionAngleInRad();
  return compParms;
}

void TwoSidedShape::setErrors(const Vector<double>& newErrors) {
  DebugAssert(newErrors.nelements() == nParameters(), AipsError);
  DebugAssert(allGE(newErrors, 0.0), AipsError);
  const Unit rad("rad");
  itsMajErr.setValue(newErrors(0));
  itsMajErr.setUnit(rad);
  itsMinErr.setValue(newErrors(1));
  itsMinErr.setUnit(rad);
  itsPaErr.setValue(newErrors(2));
  itsPaErr.setUnit(rad);
  DebugAssert(ok(), AipsError);
}

Vector<double> TwoSidedShape::errors() const {
  DebugAssert(ok(), AipsError);
  Vector<double> compErrors(3);
  compErrors(0) = itsMajErr.getBaseValue();
  compErrors(1) = itsMinErr.getBaseValue();
  compErrors(2) = itsPaErr.getBaseValue();
  return compErrors;
}

Vector<double> TwoSidedShape::optParameters() const {
  DebugAssert(ok(), AipsError);
  return Vector<double>(0);
}

void TwoSidedShape::setOptParameters(const Vector<double>& newOptParms){
  DebugAssert(ok(), AipsError);
  if (&newOptParms == 0) {};
}

bool TwoSidedShape::fromRecord(std::string& errorMessage,
			       const RecordInterface& record) {
  if (!ComponentShape::fromRecord(errorMessage, record)) return false;
  Quantum<double> majorAxis, minorAxis, pa;
  if (!fromAngQRecord(majorAxis, errorMessage, "majoraxis", record) ||
      !fromAngQRecord(minorAxis, errorMessage, "minoraxis", record) ||
      !fromAngQRecord(pa, errorMessage, "positionangle", record)) {
    errorMessage += "Shape not changed\n";
    return false;
  }
  const Unit rad("rad");
  const double majorAxisInRad = majorAxis.getValue(rad);
  const double minorAxisInRad = minorAxis.getValue(rad);
//   // The near function is necessary for Intel processors (and doesn't hurt for
//   // other architectures) because of the extra precision that floating point
//   // variables have when returned in floating point registers. See
//   // http://aips2.nrao.edu/mail/aips2-lib/1101 for a discussion of this. The
//   // near function was added here and in the setMinorAxis function to fix
//   // defect AOCso00071
  if (majorAxisInRad < minorAxisInRad && 
      !near(minorAxisInRad, minorAxisInRad, 10*DBL_EPSILON)) {
    errorMessage += "The major axis cannot be smaller than the minor axis\n";
    return false;
  }
  setWidth(majorAxis, minorAxis, pa);
  if (!fromAngQRecord(majorAxis, errorMessage, "majoraxiserror", record) ||
      !fromAngQRecord(minorAxis, errorMessage, "minoraxiserror", record) ||
      !fromAngQRecord(pa, errorMessage, "positionangleerror", record)) {
    errorMessage += "Shape errors not changed\n";
    return false;
  }
  setErrors(majorAxis, minorAxis, pa);
  DebugAssert(ok(), AipsError);
  return true;
}

bool TwoSidedShape::toRecord(std::string& errorMessage,
			     RecordInterface& record) const {
  DebugAssert(ok(), AipsError);
  if (!ComponentShape::toRecord(errorMessage, record)) return false;
  {
    const QuantumHolder qHolder(majorAxis());
    Record qRecord;
    if (!qHolder.toRecord(errorMessage, qRecord)) {
      errorMessage += "Cannot convert the major axis to a record\n";
      return false;
    }
    record.defineRecord(RecordFieldId("majoraxis"), qRecord);
  }
  {
    const QuantumHolder qHolder(minorAxis());
    Record qRecord;
    if (!qHolder.toRecord(errorMessage, qRecord)) {
      errorMessage += "Cannot convert the minor axis to a record\n";
      return false;
    }
    record.defineRecord(RecordFieldId("minoraxis"), qRecord);
  }
  {
    const QuantumHolder qHolder(positionAngle());
    Record qRecord;
    if (!qHolder.toRecord(errorMessage, qRecord)) {
      errorMessage += "Cannot convert the position angle to a record\n";
      return false;
    }
    record.defineRecord(RecordFieldId("positionangle"), qRecord);
  }
  {
    const QuantumHolder qHolder(majorAxisError());
    Record qRecord;
    if (!qHolder.toRecord(errorMessage, qRecord)) {
      errorMessage += "Cannot convert the major axis error to a record\n";
      return false;
    }
    record.defineRecord(RecordFieldId("majoraxiserror"), qRecord);
  }
  {
    const QuantumHolder qHolder(minorAxisError());
    Record qRecord;
    if (!qHolder.toRecord(errorMessage, qRecord)) {
      errorMessage += "Cannot convert the minor axis error to a record\n";
      return false;
    }
    record.defineRecord(RecordFieldId("minoraxiserror"), qRecord);
  }
  {
    const QuantumHolder qHolder(positionAngleError());
    Record qRecord;
    if (!qHolder.toRecord(errorMessage, qRecord)) {
      errorMessage += "Cannot convert the position angle error to a record\n";
      return false;
    }
    record.defineRecord(RecordFieldId("positionangleerror"), qRecord);
  }
  return true;
}

bool TwoSidedShape::convertUnit(std::string& errorMessage,
 				const RecordInterface& record) {
  const Unit deg("deg");
  {
    const std::string fieldString("majoraxis");
    if (!record.isDefined(fieldString)) {
      errorMessage += "The 'majoraxis' field does not exist\n";
      return false;
    }
    const RecordFieldId field(fieldString);
    if (!((record.dataType(field) == TpString) && 
	  (record.shape(field) == IPosition(1,1)))) {
      errorMessage += "The 'majoraxis' field must be a string\n";
      errorMessage += "(but not a vector of strings)\n";
      return false;
    }
    const Unit unit = Unit(record.asString(field));
    if (unit != deg) {
      errorMessage += 
	"Cannot convert the major axis width to a non angular unit";
      return false;
    }
    itsMajUnit = unit;
  }
  {
    const std::string fieldString("minoraxis");
    if (!record.isDefined(fieldString)) {
      errorMessage += "The 'minoraxis' field does not exist\n";
      return false;
    }
    const RecordFieldId field(fieldString);
    if (!((record.dataType(field) == TpString) && 
	  (record.shape(field) == IPosition(1,1)))) {
      errorMessage += "The 'minoraxis' field must be a string\n";
      errorMessage += "(but not a vector of strings)\n";
      return false;
    }
    const Unit unit = Unit(record.asString(field));
    if (unit != deg) {
      errorMessage += 
	"Cannot convert the minor axis width to a non angular unit";
      return false;
    }
    itsMinUnit = unit;
  }
  {
    const std::string fieldString("positionangle");
    if (!record.isDefined(fieldString)) {
      errorMessage += "The 'positionangle' field does not exist\n";
      return false;
    }
    const RecordFieldId field(fieldString);
    if (!((record.dataType(field) == TpString) && 
	  (record.shape(field) == IPosition(1,1)))) {
      errorMessage += "The 'positionangle' field must be a string\n";
      errorMessage += "(but not a vector of strings)\n";
      return false;
    }
    const Unit unit = Unit(record.asString(field));
    if (unit != deg) {
      errorMessage += 
	"Cannot convert the position angle to a non angular unit";
      return false;
    }
    itsPaUnit = unit;
  }
  DebugAssert(ok(), AipsError);
  return true;
}

bool TwoSidedShape::ok() const {
  // The LogIO class is only constructed if an error is detected for
  // performance reasons. Both function static and file static variables
  // where considered and rejected for this purpose.
  if (!ComponentShape::ok()) return false;
  const Unit deg("deg");
  if (itsMajUnit != deg) {
    LogIO logErr(LogOrigin("TwoSidedCompRep", "ok()"));
    logErr << LogIO::SEVERE << "The major axis does not have angular units."
           << LogIO::POST;
    return false;
  }
  if (itsMinUnit != deg) {
    LogIO logErr(LogOrigin("TwoSidedCompRep", "ok()"));
    logErr << LogIO::SEVERE << "The minor axis does not have angular units."
           << LogIO::POST;
    return false;
  }
  if (itsPaUnit != deg) {
    LogIO logErr(LogOrigin("TwoSidedCompRep", "ok()"));
    logErr << LogIO::SEVERE <<"The position angle does not have angular units."
           << LogIO::POST;
    return false;
  }
  return true;
}

TwoSidedShape::TwoSidedShape()
  :ComponentShape(),
   itsMajUnit("arcmin"),
   itsMinUnit("arcmin"),
   itsPaUnit("deg"),
   itsMajErr(0, "arcmin"),
   itsMinErr(0, "arcmin"),
   itsPaErr(0, "deg")
{
  DebugAssert(ok(), AipsError);
}

TwoSidedShape::TwoSidedShape(const MDirection& direction, 
			     const Unit& majorAxisUnit,
			     const Unit& minorAxisUnit, 
			     const Unit& paUnit) 
  :ComponentShape(direction),
   itsMajUnit(majorAxisUnit),
   itsMinUnit(minorAxisUnit),
   itsPaUnit(paUnit),
   itsMajErr(0, "arcmin"),
   itsMinErr(0, "arcmin"),
   itsPaErr(0, "deg")
{
}

TwoSidedShape::TwoSidedShape(const TwoSidedShape& other) 
  :ComponentShape(other),
   itsMajUnit(other.itsMajUnit),
   itsMinUnit(other.itsMinUnit),
   itsPaUnit(other.itsPaUnit),
   itsMajErr(other.itsMajErr),
   itsMinErr(other.itsMinErr),
   itsPaErr(other.itsPaErr)
{
  DebugAssert(ok(), AipsError);
}


Vector<double> TwoSidedShape::toPixel (const DirectionCoordinate& dirCoord)  const
//
// pars(0) = long cen   abs pix
// pars(1) = lat  cen   abs pix
// pars(2) = major   pix
// pars(3) = minor   pix
// pars(4) = pa radians;  pos +x (long) -> +y (lat)
//
{
   LogIO os(LogOrigin("TwoSidedShape", "toPixel"));
   Vector<double> parameters(5);

// Do locations

   Vector<double> pixelCen = ComponentShape::toPixel (dirCoord);
   parameters(0) = pixelCen(0);
   parameters(1) = pixelCen(1);

// Now convert the tip of the major axis to x/y pixel coordinates

   const MDirection dirRef = refDirection();
   Quantum<double> majorWorld = majorAxis();
   Quantum<double> paMajor = positionAngle();
   majorWorld.scale(0.5);
   Vector<double> majorCart = widthToCartesian (majorWorld, paMajor, dirRef, dirCoord, pixelCen);

// Position angle of major axis.  
// atan2 gives pos +x (long) -> +y (lat).   put in range +/- pi
                                        
   MVAngle pa(atan2(majorCart(1), majorCart(0)));
   pa();

// I cannot just add 90deg to the world position angle. It is 90deg in the
// pixel coordinate frame, not the world frame.    So I have to work
// my way along the minor axis in pixel coordinates and locate
// the tip of the minor axis iteratively.  The algorithm
// below could be much smarter/faster with a binary search.

   Quantum<double> minorWorld = minorAxis();
   Quantum<double> paMinor = paMajor + Quantum<double>(std::numbers::pi/2.0, Unit("rad"));
   minorWorld.scale(0.5);
//
   double dX = sin(pa.radian());
   double dY = cos(pa.radian());
//
   Vector<double> posPix = pixelCen.copy();
   MDirection posWorld;
   MVDirection mvdRef = dirRef.getValue();
   Vector<double> prevPosPix(2);
//
   double minorWorldRad = minorWorld.getValue(Unit("rad"));
   double sep = 0.0;
   double prevSep = 0.0;
   bool more = true;
   while (more) {
      dirCoord.toWorld(posWorld, posPix);
      MVDirection mvd = posWorld.getValue();
      sep = mvdRef.separation(mvd);
      if (sep > minorWorldRad) break;
//  
      prevPosPix = posPix;
      prevSep = sep;
//
      posPix(0) += dX;
      posPix(1) += dY;
   }
   double frac = (minorWorldRad - prevSep) / (sep - prevSep);
   double fracX = dX * frac;
   double fracY = dY * frac;
//
   Vector<double> minorCart(2);
   minorCart(0) = prevPosPix(0) + fracX - pixelCen(0);
   minorCart(1) = prevPosPix(1) + fracY - pixelCen(1);
//
   double tmp1 =  2.0 * hypot(majorCart(0), majorCart(1));
   double tmp2 =  2.0 * hypot(minorCart(0), minorCart(1));
//
   parameters(2) = max(tmp1,tmp2);
   parameters(3) = min(tmp1,tmp2);
   parameters(4) = pa.radian();
//
   return parameters;
}
 
bool TwoSidedShape::fromPixel (const Vector<double>& parameters,
                               const DirectionCoordinate& dirCoord)
//
// pars(0) = long cen   abs pix
// pars(1) = lat  cen   abs pix
// pars(2) = major   pix
// pars(3) = minor   pix
// pars(4) = pa radians; pos +x (long) -> +y (lat)
//
{
// Direction first

   Vector<double> pixelCen(2);
   pixelCen(0) = parameters(0);
   pixelCen(1) = parameters(1);
   ComponentShape::fromPixel (pixelCen, dirCoord);
// Shape.  First put x/y p.a. into +y -> -x system

   double pa0 = parameters(4) - (std::numbers::pi / 2.0);
   MDirection tipMajor = directionFromCartesian (parameters(2), pa0, dirCoord, pixelCen);
//
   pa0 += (std::numbers::pi / 2.0);                      // minor axis position angle
   MDirection tipMinor = directionFromCartesian (parameters(3), pa0, dirCoord, pixelCen);

// Find tip directions
   const MDirection& directionRef = refDirection();       
   MVDirection mvdRef = directionRef.getValue();
   MVDirection mvdMajor = tipMajor.getValue();
   MVDirection mvdMinor = tipMinor.getValue();

// Separations

   double tmp1 = 2 * mvdRef.separation(mvdMajor) * 3600 * 180.0 / std::numbers::pi;
   double tmp2 = 2 * mvdRef.separation(mvdMinor) * 3600 * 180.0 / std::numbers::pi;

   Quantity majorAxis(max(tmp1,tmp2), Unit("arcsec"));
   Quantity minorAxis(min(tmp1,tmp2), Unit("arcsec"));
   bool flipped = tmp2 > tmp1;
   Quantity pa;
   if (!flipped) {
      pa = mvdRef.positionAngle(mvdMajor, Unit("deg"));
   } else {
      pa = mvdRef.positionAngle(mvdMinor, Unit("deg"));
   }
   setWidth (majorAxis, minorAxis, pa);
   return flipped;
}

Vector<double> TwoSidedShape::widthToCartesian (const Quantum<double>& width,
                                                const Quantum<double>& pa,
                                                const MDirection& dirRef,
                                                const DirectionCoordinate& dirCoord,
                                                const Vector<double>& pixelCen) const
{

// Find MDirection of tip of axis
  
   MDirection dirTip = dirRef;
   dirTip.shiftAngle(width, pa);

// Convert to pixel 

   Vector<double> pixelTip(2);
   if (!dirCoord.toPixel(pixelTip, dirTip)) {
      LogIO os(LogOrigin("TwoSidedShape", "widthToCartesian"));
      os << "DirectionCoordinate conversion to pixel failed because "
         << dirCoord.errorMessage() << LogIO::EXCEPTION;
   }

// Find offset cartesian components
   
   Vector<double> cart(2);
   cart(0) = pixelTip(0) - pixelCen(0);
   cart(1) = pixelTip(1) - pixelCen(1);
   return cart;
}

MDirection TwoSidedShape::directionFromCartesian (double width, double pa,
                                                  const DirectionCoordinate& dirCoord,
                                                  const Vector<double>& pixelCen) const
{

// Now find tips of major and minor axes in pixel coordinates
// and convert to world

   double z = width / 2.0;
   double x = -z * sin(pa);
   double y =  z * cos(pa);
   MDirection dir;
   Vector<double> pixelTip(2);
   pixelTip(0) = pixelCen(0) + x;
   pixelTip(1) = pixelCen(1) + y;
   ThrowIf(
		   ! dirCoord.toWorld(dir, pixelTip),
      "DirectionCoordinate conversion failed because "
	 + dirCoord.errorMessage()
   );
   return dir;
}

std::string TwoSidedShape::sizeToString(
		Quantity major, Quantity minor, Quantity posangle,
		bool includeUncertainties, Quantity majorErr,
		Quantity minorErr, Quantity posanErr
) {
	// Inputs all as angle quanta
	Vector<std::string> angUnits(5);
	angUnits[0] = "deg";
	angUnits[1] = "arcmin";
	angUnits[2] = "arcsec";
	angUnits[3] = "marcsec";
	angUnits[4] = "uarcsec";
	// First force position angle to be between 0 and 180 deg
	if(posangle.getValue() < 0) {
		posangle += Quantity(180, "deg");
	}

	std::string prefUnits;
	Quantity vmax(max(fabs(major.getValue("arcsec")), fabs(minor.getValue("arcsec"))), "arcsec");

	for (unsigned int i=0; i<angUnits.size(); i++) {
		prefUnits = angUnits[i];
		if(vmax.getValue(prefUnits) > 1) {
			break;
		}
	}
	major.convert(prefUnits);
	minor.convert(prefUnits);
	majorErr.convert(prefUnits);
	minorErr.convert(prefUnits);

	double vmaj = major.getValue();
	double vmin = minor.getValue();

	// Formatting as "value +/- err" for symmetric errors

	double dmaj = majorErr.getValue();
	double dmin = minorErr.getValue();
	// position angle is always in degrees cuz users like that
	double pa  = posangle.getValue("deg");
	double dpa = posanErr.getValue("deg");

	Vector<double> majVec(2), minVec(2), paVec(2);
	majVec[0] = vmaj;
	majVec[1] = dmaj;
	minVec[0] = vmin;
	minVec[1] = dmin;
	paVec[0] = pa;
	paVec[1] = dpa;
	unsigned int precision1 = precisionForValueErrorPairs(majVec, minVec);
	unsigned int precision2 = precisionForValueErrorPairs(paVec, Vector<double>(0));

	ostringstream summary;
	summary << std::fixed << setprecision(precision1);
	summary << "       --- major axis FWHM:     " << major.getValue();
	if (includeUncertainties) {
		if (majorErr.getValue() == 0) {
			summary << " " << prefUnits << " (fixed)" << endl;
		}
		else {
			summary << " +/- " << majorErr.getValue()
				<< " " << prefUnits << endl;
		}
	}
	else {
		summary << " " << prefUnits << endl;
	}
	summary << "       --- minor axis FWHM:     " << minor.getValue();
	if (includeUncertainties) {
		if (minorErr.getValue() == 0) {
			summary << " " << prefUnits << " (fixed)" << endl;
		}
		else {
			summary << " +/- " << minorErr.getValue()
				<< " " << prefUnits << endl;
		}
	}
	else {
		summary << " " << prefUnits << endl;
	}
	summary << setprecision(precision2);
	summary << "       --- position angle: " << pa;
	if (includeUncertainties) {
		if (dpa == 0) {
			summary << "deg (fixed)" << endl;
		}
		else {
			summary << " +/- " << dpa << " deg" << endl;
		}
	}
	else {
		summary << " deg" << endl;
	}
	return summary.str();
}


// Local Variables: 
// compile-command: "gmake OPTLIB=1 TwoSidedShape"
// End: 


} //# NAMESPACE CASACORE - END

