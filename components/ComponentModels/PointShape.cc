//# PointShape.cc:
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
//# $Id: PointShape.cc 21451 2014-06-10 07:48:08Z gervandiepen $

#include <components/ComponentModels/PointShape.h>
#include <string>
#include <components/ComponentModels/Flux.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Containers/RecordFieldId.h>
#include <casacore/casa/Containers/RecordInterface.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/BasicSL/Complex.h>
#include <casacore/casa/BasicMath/Math.h>
#include <casacore/measures/Measures/MCDirection.h>
#include <casacore/measures/Measures/MeasConvert.h>
#include <casacore/casa/Quanta/MVAngle.h>
#include <casacore/casa/Quanta/QMath.h>
#include <casacore/casa/Quanta/Quantum.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/BasicSL/String.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

PointShape::PointShape() 
  :ComponentShape()
{
  DebugAssert(ok(), AipsError);
}

PointShape::PointShape(const MDirection& direction)
  :ComponentShape(direction)
{
  DebugAssert(ok(), AipsError);
}

PointShape::PointShape(const PointShape& other)
  :ComponentShape(other)
{
  DebugAssert(ok(), AipsError);
}

PointShape::~PointShape() {
  DebugAssert(ok(), AipsError);
}

PointShape& PointShape::operator=(const PointShape& other) {
  ComponentShape::operator=(other);
  DebugAssert(ok(), AipsError);
  return *this;
}

ComponentType::Shape PointShape::type() const {
  DebugAssert(ok(), AipsError);
  return ComponentType::POINT;
}

double PointShape::sample(const MDirection& direction,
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
//
  const double latSize = abs(pixelLatSize.radian());
  const double longSize = abs(pixelLongSize.radian());
  const double nearSize = max(latSize, longSize);
//
  const MDirection::MVType& dirValue = direction.getValue();
//
  double retVal = dirIsInPixel (longSize, latSize, nearSize, dirValue, compDirValue);
//
  if (deleteValue) delete compDirValue;
  return retVal;
}


void PointShape::sample(Vector<double>& scale,
			const Vector<MDirection::MVType>& directions, 
			const MDirection::Ref& refFrame, 
			const MVAngle& pixelLatSize,
			const MVAngle& pixelLongSize) const 
{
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
//
  const double longSize = abs(pixelLongSize.radian());
  const double latSize = abs(pixelLatSize.radian());
  const double nearSize = max(latSize, longSize);
  scale = 0.0;
//
  for (unsigned int i = 0; i < nSamples; i++) {
    const MDirection::MVType& dirValue = directions(i);
    scale(i) = dirIsInPixel (longSize, latSize, nearSize, dirValue, compDirValue);
  }
  if (deleteValue) delete compDirValue;
}

DComplex PointShape::visibility(const Vector<double>&,
				const double&) const {
  DebugAssert(ok(), AipsError);
  return DComplex(1.0, 0.0);
}

void PointShape::visibility(Vector<DComplex>& scale, 
			    const Matrix<double>&,
			    const double&) const {
  DebugAssert(ok(), AipsError);
  scale = DComplex(1.0, 0.0);
}

void PointShape::visibility(Matrix<DComplex>& scale, const Matrix<double>& uvw,
			    const Vector<double> & freq) const {
  DebugAssert(ok(), AipsError);
  scale.resize(uvw.ncolumn(), freq.nelements());
  scale = DComplex(1.0, 0.0);
}

bool PointShape::isSymmetric() const {
  DebugAssert(ok(), AipsError);
  return true;
}

ComponentShape* PointShape::clone() const {
  DebugAssert(ok(), AipsError);
  ComponentShape* tmpPtr = new PointShape(*this);
  AlwaysAssert(tmpPtr != 0, AipsError);
  return tmpPtr;
}

unsigned int PointShape::nParameters() const {
  DebugAssert(ok(), AipsError);
  return 0;
}

void PointShape::setParameters(const Vector<double>& newParms) {
  DebugAssert(newParms.nelements() == nParameters(), AipsError);
  DebugAssert(ok(), AipsError);
  // Suppress compiler warning about unused variable
  if (&newParms == 0) {}; 
}

Vector<double> PointShape::parameters() const {
  DebugAssert(ok(), AipsError);
  return Vector<double>(0);
}

void PointShape::setErrors(const Vector<double>& newErrors) {
  DebugAssert(newErrors.nelements() == nParameters(), AipsError);
  DebugAssert(ok(), AipsError);
  // Suppress compiler warning about unused variable
  if (&newErrors == 0) {}; 
}

Vector<double> PointShape::errors() const {
  DebugAssert(ok(), AipsError);
  return Vector<double>(0);
}

Vector<double> PointShape::optParameters() const {
  DebugAssert(ok(), AipsError);
  return Vector<double>(0);
}

void PointShape::setOptParameters(const Vector<double>& newOptParms) {
  DebugAssert(ok(), AipsError);
  if (&newOptParms == 0 ) {};
}

bool PointShape::fromRecord(std::string& errorMessage,
			    const RecordInterface& record) {
  DebugAssert(ok(), AipsError);
  return ComponentShape::fromRecord(errorMessage, record);
}

bool PointShape::toRecord(std::string& errorMessage,
			  RecordInterface& record) const {
  DebugAssert(ok(), AipsError);
  return ComponentShape::toRecord(errorMessage, record);
}

bool PointShape::convertUnit(std::string&, const RecordInterface&) {
  DebugAssert(ok(), AipsError);
  return true;
}

bool PointShape::ok() const {
  return ComponentShape::ok();
}

const ComponentShape* PointShape::getPtr() const {
    return this;
}


double PointShape::dirIsInPixel (double longSize, double latSize, double nearSize,
                                 const MDirection::MVType& dirValue,
                                 const MDirection::MVType* compDirValue) const
{                                 
  double retVal = 0.0;
//
  const double separation = abs(compDirValue->separation(dirValue));
  if (separation <= nearSize) {
     const double pa = compDirValue->positionAngle(dirValue);
//
     if (abs(separation*sin(pa)) <= longSize/2.0 &&
         abs(separation*cos(pa)) <= latSize/2.0) {
       retVal = 1.0;
     }
  }
  return retVal;
}

std::string PointShape::sizeToString() const {
	return "Point";
}



// Local Variables: 
// compile-command: "gmake PointShape"
// End: 

} //# NAMESPACE CASACORE - END

