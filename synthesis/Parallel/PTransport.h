//# PTransport.h: Base class for parallel data transport models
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
//#
//# $Id$

#ifndef SYNTHESIS_PTRANSPORT_H
#define SYNTHESIS_PTRANSPORT_H

//# Includes
#include <casacore/casa/aips.h>
#include <string>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/BasicSL/Complex.h>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Containers/Block.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

//# Forward Declarations
class Algorithm;
class Record;

// <summary>
// Base class for parallel data transport models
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
//
//# <todo asof="yyyy/mm/dd">
//#   <li> add this feature
//#   <li> fix this bug
//#   <li> start discussion of this possible extension
//# </todo>


class PTransport {
 public:
  // Default constructor and destructor
  PTransport() : numprocs(0), myCpu(0), aWorker(0), aTag(0) {};
  virtual ~PTransport() {}

  // Return the number of processes
  int numThreads() {return numprocs;};

  // Return the current process rank
  int cpu() {return myCpu;}

  // Set the properties of the current connection including
  // source/destination and message tag.
  int connect(int i) {aWorker=i; return i;}
  void connectAnySource() {aWorker=anySource(); return;};
  void connectToController() {aWorker=controllerRank(); return;};
  void setTag(int tag) {aTag=tag; return;};
  void setAnyTag() {aTag=anyTag(); return;};
  
  // Status functions for worker/controller designation
  bool isController() {return (cpu()==controllerRank());};
  bool isWorker() {return (cpu()!=controllerRank());};
  
  // Default source and message tag values
  virtual int anyTag() = 0;
  virtual int anySource() = 0;
  
  // Define the rank of the controller process
  virtual int controllerRank() = 0;
  
  // Get and put functions on the parallel data transport layer
  virtual int put(const Array<float> &) = 0;
  virtual int put(const Array<double> &) = 0;
  virtual int put(const Array<Complex> &) = 0;
  virtual int put(const Array<DComplex> &) = 0;
  virtual int put(const Array<int> &) = 0;
  virtual int put(const float &) = 0;
  virtual int put(const double &) = 0;
  virtual int put(const Complex &) = 0;
  virtual int put(const DComplex &) = 0;
  virtual int put(const int &) = 0;
  virtual int put(const std::string &) = 0;
  virtual int put(const bool &) = 0;
  virtual int put(const Record &) = 0;

  virtual int get(Array<float> &) = 0;
  virtual int get(Array<double> &) = 0;
  virtual int get(Array<Complex> &) = 0;
  virtual int get(Array<DComplex> &) = 0;
  virtual int get(Array<int> &) = 0;
  virtual int get(float &) = 0;
  virtual int get(double &) = 0;
  virtual int get(Complex &) = 0;
  virtual int get(DComplex &) = 0;
  virtual int get(int &) = 0;
  virtual int get(std::string &) = 0;
  virtual int get(bool &) = 0;
  virtual int get(Record &) = 0;
  
 protected: 
  // Number of processes
  int numprocs;
  
  // Rank of current process
  int myCpu;
   
  // Current source or destination process
  int aWorker;

  // Current message tag
  int aTag;
};

// Putting in the MPI Transport stuff only makes sense if we have MPI

#ifdef HasMPI
// <summary>
// MPI data transport models
// </summary>

// <use visibility=local>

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
//
//# <todo asof="yyyy/mm/dd">
//#   <li> add this feature
//#   <li> fix this bug
//#   <li> start discussion of this possible extension
//# </todo>

class MPITransport : public PTransport {
 public:
  // Default constructor and destructor
  MPITransport();
  virtual ~MPITransport();

  // Construct from argv
  MPITransport(int, char *argv[]);

  // Default source and message tag values
  virtual int anyTag();
  virtual int anySource();
  
  // Define the rank of the controller process
  virtual int controllerRank() {return 0;};
  
  // Get and put functions on the parallel data transport layer
  virtual int put(const Array<float> &);
  virtual int put(const Array<double> &);
  virtual int put(const Array<Complex> &);
  virtual int put(const Array<DComplex> &);
  virtual int put(const Array<int> &);
  virtual int put(const float &);
  virtual int put(const double &);
  virtual int put(const Complex &);
  virtual int put(const DComplex &);
  virtual int put(const int &);
  virtual int put(const std::string &);
  virtual int put(const bool &);
  virtual int put(const Record &);

  virtual int get(Array<float> &);
  virtual int get(Array<double> &);
  virtual int get(Array<Complex> &);
  virtual int get(Array<DComplex> &);
  virtual int get(Array<int> &);
  virtual int get(float &);
  virtual int get(double &);
  virtual int get(Complex &);
  virtual int get(DComplex &);
  virtual int get(int &);
  virtual int get(std::string &);
  virtual int get(bool &);
  virtual int get(Record &);

 private:
  // Local work variables
  int sendTo, myOp, getFrom;

  // Utility functions to set default source/destination and tag values
  void setSourceAndTag (int &source, int &tag);
  void setDestAndTag (int &dest, int &tag);
};
#endif

// <summary>
// Serial Data Transport Model
// </summary>

// <use visibility=local>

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
//
//# <todo asof="yyyy/mm/dd">
//#   <li> add this feature
//#   <li> fix this bug
//#   <li> start discussion of this possible extension
//# </todo>

// SerialTransport is your basic no-op.  We're just passing the pointers
// to avoid unnecessary data copying.

class SerialTransport : public PTransport {
 public:
  // Default constructor and destructor
  SerialTransport() : PTransport(), inQue(0), outQue(0), lastInQue(0)
    {_data.resize(20);}
  virtual ~SerialTransport(){}

  // Default source and message tag values
  virtual int anyTag() {return -1;};
  virtual int anySource() {return -1;};
  
  // Define the rank of the controller process
  virtual int controllerRank() {return 0;};

  // Get and put functions on the data transport layer
  virtual int put(const Array<float> &);
  virtual int put(const Array<double> &);
  virtual int put(const Array<Complex> &);
  virtual int put(const Array<DComplex> &);
  virtual int put(const Array<int> &);
  virtual int put(const float &);
  virtual int put(const double &);
  virtual int put(const Complex &);
  virtual int put(const DComplex &);
  virtual int put(const int &);
  virtual int put(const std::string &);
  virtual int put(const bool &);
  virtual int put(const Record &);

  virtual int get(Array<float> &);
  virtual int get(Array<double> &);
  virtual int get(Array<Complex> &);
  virtual int get(Array<DComplex> &);
  virtual int get(Array<int> &);
  virtual int get(float &);
  virtual int get(double &);
  virtual int get(Complex &);
  virtual int get(DComplex &);
  virtual int get(int &);
  virtual int get(std::string &);
  virtual int get(bool &);
  virtual int get(Record &);

 private:
  unsigned int inQue;
  unsigned int outQue;
  unsigned int lastInQue;
  Block<void *> _data;
  
  int add2Queue(void *);
  void *getFromQueue();
};


} //# NAMESPACE CASACORE - END

#endif


