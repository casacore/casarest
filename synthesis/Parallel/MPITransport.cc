//# MPITransport.cc: class which define an MPI parallel transport layer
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
//# $Id$

#ifdef HasMPI

//# Includes
#include <synthesis/Parallel/PTransport.h>
#include <string>
#include <synthesis/Parallel/MPIError.h>
#include <synthesis/Parallel/Algorithm.h>
#include <casacore/casa/Containers/Record.h>
#include <casacore/casa/IO/AipsIO.h>
#include <casacore/casa/IO/MemoryIO.h>
#include <mpi.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

MPITransport::MPITransport() : PTransport()
{
// Default constructor
//
  // Set default tag and source/destination
  setAnyTag();
  connectAnySource();
};

MPITransport::MPITransport(int argc, char *argv[]) : PTransport()
{
// Construct from argc, argv
//
   if(MPI_Init(&argc, &argv) == MPI_SUCCESS){
      MPI_Comm_rank(MPI_COMM_WORLD, &myCpu);
      MPI_Comm_size(MPI_COMM_WORLD, &numprocs);
      // Set default tag and source/destination
      setAnyTag();
      connectAnySource();
   } else {
      throw MPIError("MPI Init failed!");
   }
}

MPITransport::~MPITransport(){
   MPI_Finalize();
}

int MPITransport::anyTag()
{
// Return the value which indicates an unset tag
//
   return MPI_ANY_TAG;
};

int MPITransport::anySource()
{
// Return the value which indicates an unset source
//
   return MPI_ANY_SOURCE;
};

int MPITransport::put(const Array<float> &af){
   int ndim(af.ndim());
   setDestAndTag(sendTo, myOp);
   IPosition ipos = af.shape();
      // Send the number of dimensions
   MPI_Send((void *)&ndim, 1, MPI_UNSIGNED, sendTo, myOp, MPI_COMM_WORLD);
      // Send the shape vector
   MPI_Send((void *)ipos.storage(), ndim,  MPI_INT, sendTo, myOp,
            MPI_COMM_WORLD);
      // Send the data
   bool deleteit;
   MPI_Send((void *)af.getStorage(deleteit), af.nelements(),  MPI_FLOAT,
             sendTo, myOp, MPI_COMM_WORLD);
   return(0);
}

int MPITransport::put(const Array<double> &af){
   int ndim(af.ndim());
   IPosition ipos = af.shape();
   setDestAndTag(sendTo, myOp);
   MPI_Send((void *)&ndim, 1, MPI_UNSIGNED, sendTo, myOp, MPI_COMM_WORLD);
      // Send the shape vector
   MPI_Send((void *)ipos.storage(), ndim,  MPI_INT, sendTo, myOp,
            MPI_COMM_WORLD);
      // Send the data
   bool deleteit;
   MPI_Send((void *)af.getStorage(deleteit), af.nelements(),  MPI_DOUBLE,
             sendTo, myOp, MPI_COMM_WORLD);
   return(0);
}

int MPITransport::put(const Array<int> &af){
   int ndim(af.ndim());
   IPosition ipos = af.shape();
   setDestAndTag(sendTo, myOp);
   MPI_Send((void *)&ndim, 1, MPI_UNSIGNED, sendTo, myOp, MPI_COMM_WORLD);
      // Send the shape vector
   MPI_Send((void *)ipos.storage(), ndim,  MPI_INT, sendTo, myOp,
            MPI_COMM_WORLD);
      // Send the data
   bool deleteit;
   MPI_Send((void *)af.getStorage(deleteit), af.nelements(),  MPI_INT,
             sendTo, myOp, MPI_COMM_WORLD);
   return(0);
}

int MPITransport::put(const Array<Complex> &af){
   int ndim(af.ndim());
   setDestAndTag(sendTo, myOp);
   IPosition ipos = af.shape();
      // Send the number of dimensions
   MPI_Send((void *)&ndim, 1, MPI_UNSIGNED, sendTo, myOp, MPI_COMM_WORLD);
      // Send the shape vector
   MPI_Send((void *)ipos.storage(), ndim,  MPI_INT, sendTo, myOp,
            MPI_COMM_WORLD);
      // Send the data
   bool deleteit;
   MPI_Send((void *)af.getStorage(deleteit), 2*af.nelements(),  MPI_FLOAT,
             sendTo, myOp, MPI_COMM_WORLD);
   return(0);
}

int MPITransport::put(const Array<DComplex> &af){
   int ndim(af.ndim());
   setDestAndTag(sendTo, myOp);
   IPosition ipos = af.shape();
      // Send the number of dimensions
   MPI_Send((void *)&ndim, 1, MPI_UNSIGNED, sendTo, myOp, MPI_COMM_WORLD);
      // Send the shape vector
   MPI_Send((void *)ipos.storage(), ndim,  MPI_INT, sendTo, myOp,
            MPI_COMM_WORLD);
      // Send the data
   bool deleteit;
   MPI_Send((void *)af.getStorage(deleteit), 2*af.nelements(),  MPI_DOUBLE,
             sendTo, myOp, MPI_COMM_WORLD);
   return(0);
}

int MPITransport::put(const float &f){
   setDestAndTag(sendTo, myOp);
   MPI_Send((void *)&f, 1, MPI_FLOAT, sendTo, myOp, MPI_COMM_WORLD);
   return(0);
}
int MPITransport::put(const Complex &f){
   setDestAndTag(sendTo, myOp);
   MPI_Send((void *)&f, 2, MPI_FLOAT, sendTo, myOp, MPI_COMM_WORLD);
   return(0);
}
int MPITransport::put(const DComplex &f){
   setDestAndTag(sendTo, myOp);
   MPI_Send((void *)&f, 2, MPI_DOUBLE, sendTo, myOp, MPI_COMM_WORLD);
   return(0);
}

int MPITransport::put(const double &d){
   setDestAndTag(sendTo, myOp);
   MPI_Send((void *)&d, 1, MPI_DOUBLE, sendTo, myOp, MPI_COMM_WORLD);
   return(0);
}
int MPITransport::put(const int &i){
   setDestAndTag(sendTo, myOp);
   int sstat = MPI_Send((void *)&i, 1, MPI_INT, sendTo, myOp, MPI_COMM_WORLD);
   return(0);
}
int MPITransport::put(const bool &b){
   setDestAndTag(sendTo, myOp);
   int i(b);
   int sstat = MPI_Send((void *)&i, 1, MPI_INT, sendTo, myOp, MPI_COMM_WORLD);
   return(0);
}

int MPITransport::put(const Record &r){
   setDestAndTag(sendTo, myOp);
   MemoryIO buffer;
   AipsIO rBuf(&buffer);
   rBuf.putstart("MPIRecord",1);
   rBuf << r;
   rBuf.putend();
    unsigned int bytes2send=rBuf.getpos();
   int sstat = MPI_Send((void *)&bytes2send, 1, MPI_UNSIGNED, sendTo, myOp, MPI_COMM_WORLD);
   sstat = MPI_Send((void *)buffer.getBuffer(), bytes2send, MPI_UNSIGNED_CHAR, sendTo, myOp,
                    MPI_COMM_WORLD);
   return(0);
}

int MPITransport::put(const std::string &s){
   unsigned int ndim(s.length());
   setDestAndTag(sendTo, myOp);
      // Send the length of the string
   MPI_Send((void *)&ndim, 1, MPI_UNSIGNED, sendTo, myOp, MPI_COMM_WORLD);
      // Send the characters
   MPI_Send((void *)s.c_str(), ndim,  MPI_CHAR, sendTo, myOp,
            MPI_COMM_WORLD);
   return(0);
}

int MPITransport::get(Array<float> &af){
      // Get the number of dimensions
   setSourceAndTag(getFrom, myOp);
   MPI_Status status;
   int ndim;
   MPI_Recv(&ndim, 1, MPI_INT, getFrom, myOp, MPI_COMM_WORLD, &status);
      // Get the shape vector
   aTag = myOp = status.MPI_TAG;
   aWorker = getFrom = status.MPI_SOURCE;
   int *ashape = new int[ndim];
   MPI_Recv(ashape, ndim, MPI_INT, getFrom, myOp, MPI_COMM_WORLD, &status);
      // Get the data
   int nelements(1);
   {
   for(int i=0;i<ndim;i++){
      nelements *= ashape[i];
   }
   }
   float *data = new float[nelements];
   MPI_Recv(data, nelements, MPI_FLOAT, getFrom, myOp, MPI_COMM_WORLD,
            &status);
   IPosition ipos(ndim, ndim);
   for(int i=0;i<ndim;i++)
      ipos(i) = ashape[i];
   af.takeStorage(ipos, data, TAKE_OVER);
   delete ashape;
   return(status.MPI_SOURCE);
}

int MPITransport::get(Array<double> &af){
      // Get the number of dimensions
   MPI_Status status;
   setSourceAndTag(getFrom, myOp);
   int ndim;
   MPI_Recv(&ndim, 1, MPI_INT, getFrom, myOp, MPI_COMM_WORLD, &status);
      // Get the shape vector
   aTag = myOp = status.MPI_TAG;
   aWorker = getFrom = status.MPI_SOURCE;
   int *ashape = new int[ndim];
   MPI_Recv(ashape, ndim, MPI_INT, getFrom, myOp, MPI_COMM_WORLD, &status);
      // Get the data
   int nelements(1);
   {
   for(int i=0;i<ndim;i++){
      nelements *= ashape[i];
   }
   }
   double *data = new double[nelements];
   MPI_Recv(data, nelements, MPI_DOUBLE, getFrom, myOp, MPI_COMM_WORLD,
            &status);
   IPosition ipos(ndim, ndim);
   for(int i=0;i<ndim;i++)
      ipos(i) = ashape[i];
   af.takeStorage(ipos, data, TAKE_OVER);
   delete ashape;
   return(status.MPI_SOURCE);
}

int MPITransport::get(Array<Complex> &af){
      // Get the number of dimensions
   MPI_Status status;
   setSourceAndTag(getFrom, myOp);
   int ndim;
   MPI_Recv(&ndim, 1, MPI_INT, getFrom, myOp, MPI_COMM_WORLD, &status);
      // Get the shape vector
   aTag = myOp = status.MPI_TAG;
   aWorker = getFrom = status.MPI_SOURCE;
   int *ashape = new int[ndim];
   MPI_Recv(ashape, ndim, MPI_INT, getFrom, myOp, MPI_COMM_WORLD, &status);
      // Get the data
   int nelements(1);
   {
   for(int i=0;i<ndim;i++){
      nelements *= ashape[i];
   }
   }
   Complex *data = new Complex[nelements];
   MPI_Recv(data, 2*nelements, MPI_FLOAT, getFrom, myOp, MPI_COMM_WORLD,
            &status);
   IPosition ipos(ndim, ndim);
   for(int i=0;i<ndim;i++)
      ipos(i) = ashape[i];
   af.takeStorage(ipos, data, TAKE_OVER);
   delete ashape;
   return(status.MPI_SOURCE);
}

int MPITransport::get(Array<DComplex> &af){
      // Get the number of dimensions
   MPI_Status status;
   int ndim;
   setSourceAndTag(getFrom, myOp);
   MPI_Recv(&ndim, 1, MPI_INT, getFrom, myOp, MPI_COMM_WORLD, &status);
      // Get the shape vector
   aTag = myOp = status.MPI_TAG;
   aWorker = getFrom = status.MPI_SOURCE;
   int *ashape = new int[ndim];
   MPI_Recv(ashape, ndim, MPI_INT, getFrom, myOp, MPI_COMM_WORLD, &status);
      // Get the data
   int nelements(1);
   {
   for(int i=0;i<ndim;i++){
      nelements *= ashape[i];
   }
   }
   DComplex *data = new DComplex[nelements];
   MPI_Recv(data, 2*nelements, MPI_DOUBLE, getFrom, myOp, MPI_COMM_WORLD,
            &status);
   IPosition ipos(ndim, ndim);
   for(int i=0;i<ndim;i++)
      ipos(i) = ashape[i];
   af.takeStorage(ipos, data, TAKE_OVER);
   delete ashape;
   return(status.MPI_SOURCE);
}

int MPITransport::get(Array<int> &af){
      // Get the number of dimensions
   MPI_Status status;
   int ndim;
   setSourceAndTag(getFrom, myOp);
   MPI_Recv(&ndim, 1, MPI_INT, getFrom, myOp, MPI_COMM_WORLD, &status);
      // Get the shape vector
   aTag = myOp = status.MPI_TAG;
   aWorker = getFrom = status.MPI_SOURCE;
   int *ashape = new int[ndim];
   MPI_Recv(ashape, ndim, MPI_INT, getFrom, myOp, MPI_COMM_WORLD, &status);
      // Get the data
   int nelements(1);
   {
   for(int i=0;i<ndim;i++){
      nelements *= ashape[i];
   }
   }
   int *data = new int[nelements];
   MPI_Recv(data, nelements, MPI_INT, getFrom, myOp, MPI_COMM_WORLD,
            &status);
   IPosition ipos(ndim, ndim);
   for(int i=0;i<ndim;i++)
      ipos(i) = ashape[i];
   af.takeStorage(ipos, data, TAKE_OVER);
   delete ashape;
   return(status.MPI_SOURCE);
}

int MPITransport::get(float &f){
   MPI_Status status;
   setSourceAndTag(getFrom, myOp);
   MPI_Recv(&f, 1, MPI_FLOAT, getFrom, myOp, MPI_COMM_WORLD, &status);
   return(status.MPI_SOURCE);
}

int MPITransport::get(double &d){
   MPI_Status status;
   setSourceAndTag(getFrom, myOp);
   MPI_Recv(&d, 1, MPI_DOUBLE, getFrom, myOp, MPI_COMM_WORLD, &status);
   return(status.MPI_SOURCE);
}

int MPITransport::get(Complex &f){
   MPI_Status status;
   setSourceAndTag(getFrom, myOp);
   MPI_Recv(&f, 2, MPI_FLOAT, getFrom, myOp, MPI_COMM_WORLD, &status);
   return(status.MPI_SOURCE);
}

int MPITransport::get(DComplex &d){
   MPI_Status status;
   setSourceAndTag(getFrom, myOp);
   MPI_Recv(&d, 2, MPI_DOUBLE, getFrom, myOp, MPI_COMM_WORLD, &status);
   return(status.MPI_SOURCE);
}

int MPITransport::get(int &i){
   int r_status(1);
   MPI_Status status;
   setSourceAndTag(getFrom, myOp);
   MPI_Recv(&i, 1, MPI_INT, getFrom, myOp, MPI_COMM_WORLD, &status);
   return(status.MPI_SOURCE);
}

int MPITransport::get(bool &b){
   int r_status(1);
   MPI_Status status;
   setSourceAndTag(getFrom, myOp);
   int i;
   MPI_Recv(&i, 1, MPI_INT, getFrom, myOp, MPI_COMM_WORLD, &status);
   if(i == 0)
      b = false;
   else
      b = true;
   return(status.MPI_SOURCE);
}

int MPITransport::get(Record &r){
   MPI_Status status;
   setSourceAndTag(getFrom, myOp);
      // Get the size of the record in bytes
   unsigned int bytesSent;
   MPI_Recv(&bytesSent, 1, MPI_UNSIGNED, getFrom, myOp, MPI_COMM_WORLD, &status);
      // Now fill the buffer full of bytes from the record
   unsigned char *buffer = new unsigned char[bytesSent];
   MPI_Recv(buffer, bytesSent, MPI_UNSIGNED_CHAR, getFrom, myOp, MPI_COMM_WORLD, &status);
   MemoryIO nBuf(buffer, bytesSent);
   AipsIO rBuf(&nBuf);
   unsigned int version=rBuf.getstart("MPIRecord");
   rBuf >> r;
   rBuf.getend();
   return(0);
}

int MPITransport::get(std::string &s){
   MPI_Status status;
   setSourceAndTag(getFrom, myOp);
      // Get the length of the string
   unsigned int i;
   MPI_Recv(&i, 1, MPI_UNSIGNED, getFrom, myOp, MPI_COMM_WORLD, &status);
      // Send the characters
   char *theChars = new char[i+1];
   MPI_Recv(theChars, i, MPI_CHAR, getFrom, myOp, MPI_COMM_WORLD, &status);

   *(theChars+i) = NULL;
   s = theChars;
   delete theChars;
   return(status.MPI_SOURCE);
}

void MPITransport::setSourceAndTag(int &source, int &tag)
{
// Set source and tag for MPI_Recv commands
//
  // Message tag
  tag = aTag;

  // Source
  if (isController()) {
    source = aWorker;
  } else {
    source = controllerRank();
  };
  return;
};

void MPITransport::setDestAndTag(int &dest, int &tag)
{
// Set destination and tag for MPI_Send commands
//
  // Message tag
  if (aTag == anyTag()) {
    throw(AipsError("No tag set for MPI send command"));
  } else {
    tag = aTag;
  };

  // Destination
  if (isController()) {
    if (aWorker != anySource()) {
      dest = aWorker;
    } else {
      throw(AipsError("Invalid destination for MPI send command"));
    };
  } else {
    dest = controllerRank();
  };
  return;
};


} //# NAMESPACE CASACORE - END

#endif

