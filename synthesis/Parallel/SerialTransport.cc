//# ClassFileName.cc:  this defines ClassName, which ...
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

//# Includes

#include <synthesis/Parallel/PTransport.h>
#include <string>
#include <casacore/casa/Containers/Record.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

  // OK this is all pretty straight forward.  Just assign the pointers.  
  // On the gets check it's nonzero first.  Probably should throw an 
  // exception.


int SerialTransport::add2Queue(void *item){
   _data[inQue++] = item;
   outQue = 0;
   if(inQue >= _data.nelements())
      _data.resize(inQue*2, false, true);
   lastInQue = inQue;
   return(0);
}
void *SerialTransport::getFromQueue(){
   inQue = 0;
   void *ptr2data(0);
   if(outQue < lastInQue)
      ptr2data = _data[outQue++];
   return(ptr2data);
}

int SerialTransport::put(const Array<int> &af){
   return add2Queue((void *)&af);
}
int SerialTransport::put(const Array<float> &af){
   return add2Queue((void *)&af);
}
int SerialTransport::put(const Array<double> &af){
   return add2Queue((void *)&af);
}

int SerialTransport::put(const Array<Complex> &af){
   return add2Queue((void *)&af);
}

int SerialTransport::put(const Array<DComplex> &af){
   return add2Queue((void *)&af);
}


int SerialTransport::put(const float &f){
   return add2Queue((void *)&f);
}
int SerialTransport::put(const DComplex &f){
   return add2Queue((void *)&f);
}
int SerialTransport::put(const Complex &f){
   return add2Queue((void *)&f);
}

int SerialTransport::put(const double &d){
   return add2Queue((void *)&d);
}
int SerialTransport::put(const int &i){
   return add2Queue((void *)&i);
}
int SerialTransport::put(const std::string &s){
   return add2Queue((void *)&s);
}
int SerialTransport::put(const bool &b){
   return add2Queue((void *)&b);
}
int SerialTransport::put(const Record &r){
   return add2Queue((void *)&r);
}


int SerialTransport::get(Array<float> &af){
   int r_status(1);
   af = *((Array<float> *)getFromQueue());
   return(r_status);
}

int SerialTransport::get(Array<double> &af){
   int r_status(1);
   af = *((Array<double> *)getFromQueue());
   return(r_status);
}

int SerialTransport::get(Array<Complex> &af){
   int r_status(1);
   af = *((Array<Complex> *)getFromQueue());
   return(r_status);
}

int SerialTransport::get(Array<DComplex> &af){
   int r_status(1);
   af = *((Array<DComplex> *)getFromQueue());
   return(r_status);
}

int SerialTransport::get(Array<int> &af){
   int r_status(1);
   af = *((Array<int> *)getFromQueue());
   return(r_status);
}

int SerialTransport::get(Complex &f){
   int r_status(1);
   f = *((Complex *)getFromQueue());
   return(r_status);
}

int SerialTransport::get(DComplex &f){
   int r_status(1);
   f = *((DComplex *)getFromQueue());
   return(r_status);
}

int SerialTransport::get(float &f){
   int r_status(1);
   f = *((float *)getFromQueue());
   return(r_status);
}
int SerialTransport::get(double &d){
   int r_status(1);
   d = *((double *)getFromQueue());
   return(r_status);
}

int SerialTransport::get(int &i){
   int r_status(1);
   i = *((int *)getFromQueue());
   return(r_status);
}

int SerialTransport::get(std::string &s){
   int r_status(1);
   s = *((std::string *)getFromQueue());
   return(r_status);
}

int SerialTransport::get(Record &r){
   int r_status(1);
   r = *((Record *)getFromQueue());
   return(r_status);
}

int SerialTransport::get(bool &b){
   int r_status(1);
   b = *((bool *)getFromQueue());
   return(r_status);
}

} //# NAMESPACE CASACORE - END

