//# SpectralElement.cc: Describes (a set of related) spectral lines
//# Copyright (C) 2001,2004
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
//# $Id: SpectralElement.cc 21451 2014-06-10 07:48:08Z gervandiepen $

#include <components/SpectralComponents/SpectralElement.h>
#include <string>
#include <memory>

#include <casacore/casa/BasicSL/Constants.h>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Arrays/ArrayLogical.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Utilities/MUString.h>
#include <casacore/scimath/Mathematics/AutoDiffMath.h>
#include <casacore/scimath/Functionals/Function.h>

//debug only
#include <casacore/scimath/Functionals/CompiledFunction.h>
#include <casacore/casa/IO/ArrayIO.h>

#include <casacore/casa/iostream.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

SpectralElement::SpectralElement(SpectralElement::Types type, const Vector<double>& parms)
	: _type(type), _params(parms), _errors(parms.size(), 0),
	  _fixed(parms.size(), false) {}


SpectralElement::SpectralElement(const SpectralElement &other)
: _type(other._type), _params(other._params.copy()), _errors(other._errors.copy()),
  _fixed(other._fixed.copy()),
  _function(
		std::shared_ptr<Function<double, double> >(
			other._function->clone()
		)
	) {}

SpectralElement::~SpectralElement() {}

SpectralElement &SpectralElement::operator=(
	const SpectralElement &other
) {
	if (this != &other) {
		_type = other._type;
		unsigned int n = other._params.size();
		_params.resize(n);
		_params = other._params.copy();
		_errors.resize(n);
		_errors = other._errors.copy();
		_fixed.resize(n);
		_fixed = other._fixed.copy();
		_function = std::shared_ptr<Function<double, double> >(
			other._function->clone()
		);
	}
	return *this;
}

double SpectralElement::operator[](const unsigned int n) const {
	if (n >= _params.size()) {
		throw(AipsError("SpectralElement: Illegal index for parameter"));
	}
	return _params[n];
}

bool SpectralElement::operator==(
	const SpectralElement& other
) const {
	if (this == &other) {
		return true;
	}
	return (
		_type == other._type && allNear(_params, other._params, 1e-8)
		&& allNear(_errors, other._errors, 1e-8)
		&& allTrue(_fixed == other._fixed)
	);
}

const std::string* SpectralElement::allTypes(
	int &nall, const SpectralElement::Types *&typ
) {
	static const std::string tname[SpectralElement::N_Types] = {
		std::string("GAUSSIAN"),
		std::string("POLYNOMIAL"),
		std::string("COMPILED"),
		std::string("GAUSSIAN MULTIPLET"),
		std::string("LORENTZIAN"),
		std::string("POWER LOGARITHMIC POLYNOMIAL"),
		std::string("LOGARITHMIC TRANSFORMED POLYNOMIAL")

	};

	static const SpectralElement::Types oname[SpectralElement::N_Types] = {
		SpectralElement::GAUSSIAN,
		SpectralElement::POLYNOMIAL,
		SpectralElement::COMPILED,
		SpectralElement::GMULTIPLET,
		SpectralElement::LORENTZIAN,
		SpectralElement::POWERLOGPOLY,
		SpectralElement::LOGTRANSPOLY

	};

	nall = SpectralElement::N_Types;
	typ    = oname;
	return tname;
}

void SpectralElement::_set(const Vector<double>& params) {
	_params = params.copy();
	for (unsigned int i=0; i<params.size(); i++) {
		(*_function)[i] = params[i];
	}
}

void SpectralElement::_setType(const SpectralElement::Types type) {
	_type = type;
}

const std::string &SpectralElement::fromType(SpectralElement::Types tp) {
	int nall;
	const SpectralElement::Types *typ;
	const std::string *const tname = SpectralElement::allTypes(nall, typ);
	return tname[tp];
}

bool SpectralElement::toType(
	SpectralElement::Types &tp, const std::string &typname
) {
	int nall;
	const SpectralElement::Types *typ;
	const std::string *const tname = SpectralElement::allTypes(nall, typ);

	// Make sure a value returned
	tp = typ[0];
	int i = MUString::minimaxNC(typname, SpectralElement::N_Types, tname);
	if (i >= nall) {
		return false;
	}
	tp = typ[i];
	return true;
}

void SpectralElement::_setFunction(
	const std::shared_ptr<Function<double, double> >& f
) {
	_function = f;
}

double SpectralElement::operator()(const double x) const {
	return (*_function)(x);
}

void SpectralElement::get(Vector<double> &param) const {
	param = _params.copy();
}

Vector<double> SpectralElement::get() const {
	return _params.copy();
}

void SpectralElement::getError(Vector<double> &err) const {
	err = _errors.copy();
}

Vector<double> SpectralElement::getError() const {
	return _errors.copy();
}

void SpectralElement::setError(const Vector<double> &err) {
	if (err.nelements() != _params.nelements()) {
		throw(
			AipsError(
				"SpectralElement: setting incorrect "
				"number of errors in the element"
			)
		);
	}
	_errors = err.copy();
}

void SpectralElement::fix(const Vector<bool> &fix) {
	if (fix.nelements() != _params.nelements()) {
		throw(
			AipsError(
				"SpectralElement: setting incorrect number of fixed "
				"in the element"
			)
		);
	}
	_fixed = fix.copy();
	for (unsigned int i=0; i<_fixed.size(); i++) {
		_function->mask(i) = fix[i];
	}
}

const Vector<bool>& SpectralElement::fixed() const {
	return _fixed;
}

bool SpectralElement::toRecord(RecordInterface &out) const {
	out.define(RecordFieldId("type"), fromType(_type));
	Vector<double> ptmp(_params);
	Vector<double> etmp(_params);
	out.define(RecordFieldId("parameters"), _params);
	out.define(RecordFieldId("errors"), _errors);
	out.define(RecordFieldId("fixed"), _fixed);
	return true;
}

void SpectralElement::set(const Vector<double>& params) {
	if (params.size() != get().size()) {
		throw AipsError(
			"Input number of parameters does not match "
			"the current number of parameters"
		);
	}
	_set(params);
}

} //# NAMESPACE CASACORE - END


