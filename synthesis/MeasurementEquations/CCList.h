//# CCList.h:
//# Copyright (C) 1998,1999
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

#ifndef SYNTHESIS_CCLIST_H
#define SYNTHESIS_CCLIST_H


#include <casacore/casa/aips.h>
#include <casacore/casa/Containers/Block.h>
#include <casacore/casa/Arrays/IPosition.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/Utilities/GenSort.h>
namespace casacore { //# NAMESPACE CASACORE - BEGIN

// <summary>
// </summary>

// <use visibility=local>   or   <use visibility=export>

// <reviewed reviewer="" date="yyyy/mm/dd" tests="" demos="">
// </reviewed>

// <prerequisite>
//   <li> SomeClass
//   <li> SomeOtherClass
//   <li> some concept
// </prerequisite>
//
// <etymology>
// </etymology>
//
// <synopsis>
// </synopsis>
//
// <example>
// </example>
//
// <motivation>
// </motivation>
//
// <templating arg=T>
//    <li>
//    <li>
// </templating>
//
// <thrown>
//    <li>
//    <li>
// </thrown>
//
// <todo asof="yyyy/mm/dd">
//   <li> add this feature
//   <li> fix this bug
//   <li> start discussion of this possible extension
// </todo>

class CCList
{
public:

  // vanilla constructor (npol=1, nComp=0)
  CCList();

  // more controlling constructor:
  // How many Stokes per flux Block?
  // How many spatial dimensions per position?
  // How many total components to allocate for?
  CCList(const unsigned int nPol, const unsigned int nDim=2, const unsigned int nComp=0);

  // copy constructor
  CCList(const CCList & other);

  // destructor
  ~CCList();

  // operator=
  CCList & operator=(const CCList & other);

  // get pointer to the Block<Int> which holds the CC's positions in pixel 
  // coordinates.  Block[nDim()*i] holds ith x, Block[nDim()*i+1] holds ith y
  // <group>
  int * positionPtr();
  const int * positionPtr() const;
  // </group>

  // get pointer to the whichCC'th component's position
  int * pixelPosition(const unsigned int whichCC);

  // Get a pointer into the Position Block for the next free
  // clean component.
  // <group>
  int * freePositionPtr();
  const int * freePositionPtr() const;
  // </group>

  // get pointer to the Block<Float> which holds the CC's Flux.
  // The flux itself is a Block, as it may be 1, 2, or 4 Stokes.
  // Block[nPol()*i + iPol] holds the ith component's iPol Stokes.
  // <group>
  float * fluxPtr();
  const float * fluxPtr() const;
  // </group>

  // get pointer to the whichCC'th component's flux
  float * pixelFlux(const unsigned int whichCC);

  // Get a pointer into the Flux Block for the next free
  // clean component.
  // <group>
  float * freeFluxPtr();
  const float * freeFluxPtr() const;
  // </group>

  // How many polarizations?
  unsigned int nPol() const;

  // How many dimentions?
  unsigned int nDim() const;

  // How many components have been filled into the list?
  // <group>
  unsigned int nComp() const;
  unsigned int & nComp();
  // </group>

  // How many components have been allocated for this list?
  unsigned int maxComp() const;

  // We have free space for how many more components?
  unsigned int freeComp() const;

  // Make the list bigger or smaller
  void resize(const unsigned int nComp);

  // add a Component; if not enough space, resize the storage blocks
  // to 2*maxComp()+1
  void addComp(const Block<float> & flux, const Block<int> & position);

  // Sort components to be organized by tile number.
  // If the position and Flux blocks have free space at the end, it gets cut off.
  void tiledSort(const IPosition & tileShape);

  // ok() is called to check for an internally consistent state
  // by most everything, often behind the scenes;  sometimes, 
  // the internal state is in flux
  // after a partial operation, and ok() fails; to turn off ok() checking,
  // set  itsSuspendOKCheck = True and remember to reset it to False
  // when the state-changing operation is complete.
  bool ok() const;
private:

  // turn OFF error checking via "ok()"
  void suspendOKCheck();

  // turn ON error checking vua "ok()"
  void reactivateOKCheck();

  unsigned int itsPol;
  unsigned int itsDim;
  unsigned int itsComp;
  Block<float> itsFlux;
  Block<int> itsPos;
  bool itsSuspendOKCheck;
};


inline unsigned int CCList::nPol() const {
  DebugAssert(ok(), AipsError);
  return itsPol;
};

inline unsigned int CCList::nDim() const {
  DebugAssert(ok(), AipsError);
  return itsDim;
};

inline unsigned int CCList::nComp() const {
  DebugAssert(ok(), AipsError);
  return itsComp;
};

inline unsigned int & CCList::nComp() {
  DebugAssert(ok(), AipsError);
  return itsComp;
};



} //# NAMESPACE CASACORE - END

#endif


