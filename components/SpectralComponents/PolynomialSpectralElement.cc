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
//# $Id: PolynomialSpectralElement.cc 21451 2014-06-10 07:48:08Z gervandiepen $

//# Includes
#include <components/SpectralComponents/PolynomialSpectralElement.h>
#include <memory>

#include <casacore/scimath/Functionals/Polynomial.h>

#include <casacore/casa/iostream.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

PolynomialSpectralElement::PolynomialSpectralElement()
: SpectralElement(SpectralElement::POLYNOMIAL, Vector<double>(0)) {
	_setFunction(
		std::shared_ptr<Polynomial<double> >(
			new Polynomial<double>()
		)
	);
}

PolynomialSpectralElement::PolynomialSpectralElement(const unsigned int n)
  : SpectralElement(SpectralElement::POLYNOMIAL, Vector<double>(n+1, 0.)) {
	_setFunction(
		std::shared_ptr<Polynomial<double> >(
			new Polynomial<double>(n)
		)
	);
}

PolynomialSpectralElement::PolynomialSpectralElement(const Vector<double>& param)
: SpectralElement(SpectralElement::POLYNOMIAL, param) {
	_setFunction(
		std::shared_ptr<Polynomial<double> >(
			new Polynomial<double>(param.size())
		)
	);
	_set(param);
	fix(Vector<bool>(param.size(), false));
}

PolynomialSpectralElement::PolynomialSpectralElement(
	const PolynomialSpectralElement &other
) : SpectralElement(other) {}

PolynomialSpectralElement::~PolynomialSpectralElement() {}

SpectralElement* PolynomialSpectralElement::clone() const {
	return new PolynomialSpectralElement(*this);
}

/*
Double PolynomialSpectralElement::operator()(const Double x) const {
	Double s = 0;
	Vector<Double> p = get();
    for (uInt i=0; i<p.size(); i++) {
    	Double prod = 1;
    	for (uInt j=0; j<i; j++) {
    		prod *= x;
    	}
    	s += p[i]*prod;
    }
    return s;
}
*/

unsigned int PolynomialSpectralElement::getDegree() const {
	return get().size() - 1;
}

ostream &operator<<(ostream &os, const PolynomialSpectralElement &elem) {
	os << SpectralElement::fromType((elem.getType())) << " element: " << endl;
	unsigned int degree = elem.getDegree();
    os << "  Degree:    " << degree << endl;
    os << "  Function: c0 ";
    std::ostringstream ss;
    Vector<double> c = elem.get();
    ss << "c0: " << c[0] << endl;
    for (unsigned int i=1; i<=degree; i++) {
    	os << " + c" << i << "*x";
    	if (i > 1) {
    		os << "**" << i;
    	}
    	ss << "c" << i << ": " << c[i] << endl;
    }
    os << endl;
    os << ss.str();


    return os;
}

} //# NAMESPACE CASACORE - END

