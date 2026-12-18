//# VisTimeAverager.cc: Implementation of VisTimeAverager.h
//# Copyright (C) 1996,1997,1998,1999,2000,2002,2003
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
//----------------------------------------------------------------------------

#include <msvis/MSVis/VisTimeAverager.h>
#include <casacore/casa/Exceptions/Error.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

//----------------------------------------------------------------------------

VisTimeAverager::VisTimeAverager(const int& nAnt, const double& interval,
				 const bool& prenorm)
  : nAnt_p(nAnt), interval_p(interval), prenorm_p(prenorm)
{
// Construct from the number of antennas and the averaging interval
// Input:
//    nAnt                 const Int&       No. of antennas
//    interval             const Double&    Time interval (in seconds).
//    prenorm              const Bool&      Pre-normalization flag
// Output to private data:
//    nAnt_p               Int              No. of antennas
//    interval_p           Double           Time interval (in seconds).
//    prenorm_p            Bool             Pre-normalization flag
//
  // Reset the averager
  reset();
};

//----------------------------------------------------------------------------

VisTimeAverager::~VisTimeAverager()
{
// Null default destructor
//
};

//----------------------------------------------------------------------------

void VisTimeAverager::reset()
{
// Reset the averager
// Output to private data:
//    tStart_p         Double        Start time of current accumulation
//    firstInterval_p  Bool          Is this the first interval ?
//    nChan_p          Int           No. of channels in the averaging buffer
//    avrow_p          Int           Starting row of current accumulation
//    avBuf_p          VisBuffer     Averaging buffer
//
  tStart_p = 0.0;
  firstInterval_p = true;
  nChan_p = 0;
  avrow_p = 0;
};

//----------------------------------------------------------------------------

void VisTimeAverager::accumulate (const VisBuffer& vb)
{
// Accumulate a VisBuffer
// Input:
//    vb               const VisBuffer&     VisBuffer to accumulate
// Output to private data:
//    tStart_p         Double               Start time of current accumulation
//    nChan_p          Int                  No. of channels in the avg. buffer
//    avrow_p          Int                  Start row of current accumulation
//    avBuf_p          VisBuffer            Averaging buffer
//
  // Check if avBuf_p initialization required; if so,
  // assign to vb to establish a two-way connection to
  // the underlying VisIter. 
  if (firstInterval_p) {
    // Initialize the averaging buffer
    avBuf_p = vb;
    avBuf_p.nRow();
    avBuf_p.nRow() = 0;
  };

  // Iterate through the current VisBuffer
  int row = 0;
  while (row < vb.nRow()) {
    // Find the next unflagged time
    while (row < vb.nRow() && vb.flagRow()(row)) {
      row++;
    };
    if (row < vb.nRow()) {
      double thisTime = vb.time()(row);
      // Round down to the start of an accumulation interval
      //      if (interval_p > 0) {
      //	thisTime = Int (thisTime / interval_p) * interval_p;
      //      };

      // Check for the first accumulation interval
      if (firstInterval_p) {
	tStart_p = thisTime;
	firstInterval_p = false;
	nChan_p = vb.nChannel();
	// Initialize the first accumulation interval
	initialize();
      };

      // Check for end of the current accumulation interval
      if ((vb.time()(row) - tStart_p) > interval_p) {
	// Normalize
	normalize();
	// Advance indices to the next accumulation interval
	tStart_p = thisTime;
	avrow_p += hashFunction(nAnt_p-1, nAnt_p-1) + 1;
	// Initialize the next accumulation interval
	initialize();
      };

      // Add the VisBuffer row to the current accumulation
      // 
      // Only accumulate VisBuffers with the same number of channels
      if (vb.nChannel() != nChan_p) {
	throw(AipsError("VisTimeAverager: frequency channels do not conform"));
      };

      int ant1 = vb.antenna1()(row);
      int ant2 = vb.antenna2()(row);
      // Calculate row from antenna numbers with the hash function.
      int outrow = avrow_p + hashFunction (ant1, ant2);
      float wt = vb.weight()(row);
      avBuf_p.flagRow()(outrow) = false;
      // Subtract offset to avoid roundoff problems with float weights
      avBuf_p.time()(outrow) += (vb.time()(row)-tStart_p) * wt;
      avBuf_p.weight()(outrow) += wt;
      // UVW (vector average, is this right?)
      // gcc-3.2 needs the multiplication on a separate line; gcc-3.4 can do
      // it as: avBuf_p.uvw()(outrow) += vb.uvw()(row) * Double(wt);
      RigidVector<double,3> wtuvw = vb.uvw()(row) * double(wt);
      avBuf_p.uvw()(outrow) += wtuvw;


      // Compute the pre-normalization (if requested)
      CStokesVector preNormFact = Complex(0,0);
      int nPreNorm = 0;
      if (prenorm_p) {
	for (int chn=0; chn<vb.nChannel(); chn++) {
	  if (!vb.flag()(chn,row)) {
	    preNormFact += vb.visibility()(chn,row);
	    nPreNorm++;
	  };
	};
	for (unsigned int k=0; k < 4; k++) {
	  preNormFact(k) = static_cast<float>(nPreNorm) / preNormFact(k);
	};
      };

      CStokesVector tmp;
      for (int chn=0; chn<vb.nChannel(); chn++) {
	if (!vb.flag()(chn,row)) {
	  avBuf_p.flag()(chn,outrow) = false;
	  tmp = vb.visibility()(chn,row);
	  if (prenorm_p) tmp *= preNormFact;
	  tmp *= wt;
	  avBuf_p.visibility()(chn,outrow) += tmp;
	}
      };

      // Increment the row number
      row++;
    }; // if (row < vb.nRow())
  }; // while (row < vb.nRow())
};

//----------------------------------------------------------------------------

void VisTimeAverager::finalizeAverage (VisBuffer& avBuf)
{
// Finalize the average, and return the result
// Output:
//    avBuf         VisBuffer&       Averaged buffer
//
  // Normalize the current accumulation interval
  normalize();

  // Return the averaged buffer
  avBuf = avBuf_p;
};

//----------------------------------------------------------------------------

void VisTimeAverager::initialize()
{
// Initialize the next accumulation interval
// Output to private data:
//    avBuf_p          VisBuffer       Averaging buffer
//    
  int nRowAdd = hashFunction (nAnt_p-1, nAnt_p-1) + 1;
  avBuf_p.nRow() += nRowAdd;
  avBuf_p.nChannel() = nChan_p;

  // Resize and initialize the VisBuffer columns used here
  int nRow = avBuf_p.nRow();
  avBuf_p.antenna1().resize(nRow, true);
  avBuf_p.antenna2().resize(nRow, true);
  // Fill in the antenna numbers for all rows
  int row = avrow_p;
  for (int ant1=0; ant1 < nAnt_p; ant1++) {
    for (int ant2 = ant1; ant2 < nAnt_p; ant2++) {
      avBuf_p.antenna1()(row) = ant1;
      avBuf_p.antenna2()(row) = ant2;
      row++;
    }
  }

  avBuf_p.time().resize(nRow, true);
  avBuf_p.uvw().resize(nRow, true);
  Matrix<CStokesVector> tmpVis = avBuf_p.visibility();
  avBuf_p.visibility().resize(nChan_p, nRow);
  int chn;
  for (row = 0; row < nRow-nRowAdd; row++) {
    for (chn = 0; chn < nChan_p; chn++) {
      avBuf_p.visibility()(chn,row) = tmpVis(chn,row);
    };
  };
  avBuf_p.weight().resize(nRow, true);
  avBuf_p.flagRow().resize(nRow, true);
  Matrix<bool> tmpFlag = avBuf_p.flag();
  avBuf_p.flag().resize(nChan_p, nRow);
  for (row = 0; row < nRow-nRowAdd; row++) {
    for (chn = 0; chn < nChan_p; chn++) {
      avBuf_p.flag()(chn,row) = tmpFlag(chn,row);
    };
  };

  for (row = avrow_p; row < nRow; row++) {
    avBuf_p.time()(row) = 0.0;
    avBuf_p.uvw()(row) = 0.0;
    for (int chn = 0; chn < nChan_p; chn++) {
      avBuf_p.visibility()(chn,row) = CStokesVector();
      avBuf_p.flag()(chn,row) = true;
    };
    avBuf_p.weight()(row) = 0.0f;
    avBuf_p.flagRow()(row) = true;
  };
};

//----------------------------------------------------------------------------

void VisTimeAverager::normalize()
{
// Normalize the current accumulation interval
// Output to private data:
//    avBuf_p         VisBuffer&       Averaged buffer
//  
  for (int row=avrow_p; row<avBuf_p.nRow(); row++) {
    float wt=avBuf_p.weight()(row);
    if (wt==0.0f) avBuf_p.flagRow()(row)=true;
    if (!avBuf_p.flagRow()(row)) {
      avBuf_p.time()(row)/=wt;
      avBuf_p.time()(row)+=tStart_p;
      avBuf_p.uvw()(row)*=1.0f/wt;
      for (int chn=0; chn<avBuf_p.nChannel(); chn++) {
	if (!avBuf_p.flag()(chn,row)) {
	  avBuf_p.visibility()(chn,row)*=1.0f/wt;
	}
      }
    }
  }
};

//----------------------------------------------------------------------------

int VisTimeAverager::hashFunction (const int& ant1, const int& ant2)
{
// Compute row index in an accumulation interval for an
// interferometer index (ant1, ant2).
// Input:
//    ant1            const Int&      Antenna 1
//    ant2            const Int&      Antenna 2
// Output:
//    hashFunction    Int             Row offset in current accumulation
//
  int index;
  index = nAnt_p * ant1 - (ant1 * (ant1 - 1)) / 2 + ant2 - ant1;
  return index;
};

//----------------------------------------------------------------------------

  



} //# NAMESPACE CASACORE - END

