//# SpectralList.cc: A set of SpectralElements
//# Copyright (C) 2001,2002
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
//# $Id: SpectralList.cc 21465 2014-06-19 05:56:56Z gervandiepen $

//# Includes
#include <components/SpectralComponents/SpectralList.h>
#include <string>

#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Containers/RecordInterface.h>
#include <casacore/casa/Containers/Record.h>
#include <components/SpectralComponents/GaussianSpectralElement.h>
#include <components/SpectralComponents/SpectralElementFactory.h>

#include <casacore/casa/iostream.h>

#include <memory>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

//# Constructors
SpectralList::SpectralList() :
  nmax_p(0), list_p(0) {}

SpectralList::SpectralList(unsigned int nmax) :
  nmax_p(nmax), list_p(0) {
}

SpectralList::SpectralList(const SpectralElement &in) :
  nmax_p(0), list_p(1) {
  list_p[0] = in.clone();
}

SpectralList::SpectralList(const SpectralList &other) :
  nmax_p(other.nmax_p), list_p(other.list_p.nelements()) {
  for (unsigned int i=0; i<list_p.nelements(); i++) {
    list_p[i] = other.list_p[i]->clone();
  }
}

SpectralList::~SpectralList() {
  clear();
}

SpectralList &SpectralList::operator=(const SpectralList &other) {
  if (this != &other) {
    clear();
    nmax_p = other.nmax_p;
    list_p.resize(other.list_p.nelements());
    for (unsigned int i=0; i<list_p.nelements(); i++) {
      list_p[i] = other.list_p[i]->clone();
    }
  }
  return *this;
}

double SpectralList::operator()(const double x) const {
  double s(0);
  for (unsigned int i=0; i<list_p.nelements(); i++) s += (*list_p[i])(x);
  return s;
}

const SpectralElement* SpectralList::operator[](const unsigned int n) const {
  if (n >= list_p.nelements()) {
      throw(AipsError("SpectralList: Illegal index for element"));
  }
  return list_p[n];
}

SpectralElement* SpectralList::operator[](const unsigned int n) {
  if (n >= list_p.nelements()) {
      throw(AipsError("SpectralList: Illegal index for element"));
  }
  return list_p[n];
}

bool SpectralList::add(const SpectralElement &in) {
  unsigned int i = list_p.nelements();
  if (nmax_p != 0 && i >= nmax_p) return false;
  list_p.resize(i+1);
  list_p[i] = in.clone();
  return true;
}

bool SpectralList::add(const SpectralList &in) {
  for (unsigned int i=0; i<in.nelements(); i++) {
	  if (! add(*in[i])) {
		  return false;
	  }
  }
  return true;
}

void SpectralList::insert(const SpectralElement &in) {
	unsigned int n = list_p.nelements();
	unsigned int i;
	for (i=0; i<n; i++) {
		if (compar(in, *list_p[i]) > 0) {
			break;
		}
	}
	if (i == n) add(in);
	else {
		if (nmax_p != 0 && n >= nmax_p) {
			delete list_p[n-1]; list_p[n-1] = 0;
		} else {
			list_p.resize(n+1);
			list_p[n++] = 0;
		}
		for (unsigned int j=n-1; j>i; j--) list_p[j] = list_p[j-1];
		if (in.getType() == SpectralElement::GAUSSIAN) {
			const GaussianSpectralElement *gIn = dynamic_cast<const GaussianSpectralElement *>(&in);
			list_p[i] = new GaussianSpectralElement(*gIn);
		}
		else {
			// FIXME for other subclasses
			list_p[i] = in.clone();
		}
	}
}

void SpectralList::insert(const SpectralList &in) {
	for (unsigned int i=0; i<in.nelements(); i++) {
		insert(*in[i]);
	}
}

bool SpectralList::set(const SpectralElement &in, const unsigned int which) {
  unsigned int i = list_p.nelements();
  if (nmax_p != 0 && which >= nmax_p) return false;
  if (which > i) return false;
  if (which == i) add(in);
  delete list_p[which]; list_p[which] = 0;
  list_p[which] = in.clone();
  return true;
}

void SpectralList::clear() {
  for (unsigned int i=0; i<list_p.nelements(); i++) {
    delete list_p[i]; list_p[i] = 0;
  }
  list_p.resize(0, true);
}

void SpectralList::set(const unsigned int nmax) {
  if (nmax != 0 && nmax < list_p.nelements()) {
    for (unsigned int i=nmax; i<list_p.nelements(); i++) {
      delete list_p[i]; list_p[i] = 0;
    }
    list_p.resize(nmax, true);
  }
  nmax_p = nmax;
}

bool SpectralList::fromRecord (std::string& errMsg, const RecordInterface& container)
{
   clear();
   for (unsigned int i=0; i<container.nfields(); i++) {
      if (container.dataType(i)==TpRecord) {
         const RecordInterface& rec = container.asRecord(i);
         std::unique_ptr<SpectralElement> specEl(SpectralElementFactory::fromRecord(rec));
         add(*specEl);
      } else {
         errMsg = std::string("Illegal record structure");
         return false;
      }
   }
   return true;
}

bool SpectralList::toRecord(RecordInterface& container) const {
   std::string errMsg;
   for (unsigned int i=0; i<list_p.nelements(); i++) {
      Record elRec;
      list_p[i]->toRecord(elRec);
      container.defineRecord(i, elRec);
   }
   return true;
}
  

void SpectralList::sort() {
  unsigned int n = list_p.nelements();
  if (n < 2) return;
  SpectralElement *x;
  for (unsigned int i=0; i<n-1; i++) {
    for (unsigned int j=n-1; j>i; j--) {
      if (compar(*list_p[j-1], *list_p[j]) < 0) {
	x = list_p[j-1];
	list_p[j-1] = list_p[j];
	list_p[j] = x;
      }
    }
  }
}

int SpectralList::compar(
	const SpectralElement &p1,
	const SpectralElement &p2
) const {
	SpectralElement::Types p1Type = p1.getType();
	SpectralElement::Types p2Type = p2.getType();
	double p1Amp = 0;
	double p2Amp = 0;
	if (p1Type == SpectralElement::GAUSSIAN) {
		const GaussianSpectralElement *g1 = dynamic_cast<const GaussianSpectralElement *>(&p1);
		p1Amp = g1->getAmpl();
	}
	if (p2Type == SpectralElement::GAUSSIAN) {
		const GaussianSpectralElement *g2 = dynamic_cast<const GaussianSpectralElement *>(&p2);
		p2Amp = g2->getAmpl();
	}
	if (p1Amp > p2Amp) {
		return 1;
	}
	else if (p1Amp < p2Amp) {
		return -1;
	}
	else {
		return 0;
	}
}

ostream &operator<<(ostream &os, const SpectralList &lst) {
  os << lst.nelements() << " in SpectralList:" << endl;
  for (unsigned int i=0; i<lst.nelements(); i++) os << *lst[i];

  return os;
}

} //# NAMESPACE CASACORE - END


//# Cater for Double and Float
#ifdef AIPS_NO_TEMPLATE_SRC
#include <components/SpectralComponents/SpectralList2.tcc>

namespace casacore { //# NAMESPACE CASACORE - BEGIN
template void SpectralList::residual<double>(Vector<double> &) const;
template void SpectralList::residual<float>(Vector<float> &) const;
template void SpectralList::evaluate<double>(Vector<double> &) const;
template void SpectralList::evaluate<float>(Vector<float> &) const;
template void SpectralList::residual<double>(Vector<double> &,
				     Vector<double> const &) const;
template void SpectralList::residual<float>(Vector<float> &,
				     Vector<float> const &) const;
template void SpectralList::evaluate<double>(Vector<double> &,
				     Vector<double> const &) const;
template void SpectralList::evaluate<float>(Vector<float> &,
				     Vector<float> const &) const;
} //# NAMESPACE CASACORE - END
#endif
