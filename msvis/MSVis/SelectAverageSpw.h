//# SelecteAverageSpwChan.h: 
//# Copyright (C) 2003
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
//#
//# -------------------------------------------------------------------------


#if !defined SAS_H
#define SAS_H


#include <casacore/casa/aips.h>
#include <string>

#include <casacore/tables/Tables/SetupNewTab.h>
//#include <casacore/tables/Tables/Table.h>
#include <casacore/tables/Tables/MemoryTable.h>
#include <casacore/tables/Tables/TableDesc.h>
#include <casacore/tables/DataMan/StManAipsIO.h>

#include <casacore/ms/MeasurementSets/MSColumns.h>
#include <casacore/ms/MeasurementSets/MeasurementSet.h>

#include <msvis/MSVis/VisBuffer.h>
#include <msvis/MSVis/VisibilityIterator.h>
#include <msvis/MSVis/VisSet.h>

//#include <tableplot/TablePlot/SLog.h>


///////////////////////////////////////////////////////////////////////////////
//# Start of documentation.    
//
// <summary>
// A class to select/average spectral windows and associated channels
// </summary>
//
// <use visibility=export>
//
// <reviewed reviewer="Me" date="2008/07/07" tests="" demos="">
// </reviewed>

// <prerequisite>
//   <li> MeasurementSet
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
// <thrown>
//    <li>
//    <li>
// </thrown>
//
// <todo asof="2008/07/06">
//   <li> everything, and
//   <li> everything else
// </todo>

//# End of documentation.    
///////////////////////////////////////////////////////////////////////////////

namespace casacore {

class SelectAverageSpw;

typedef SelectAverageSpw SAS;

class SelectAverageSpw
{
public:
   int spwid;
   int desc;
   double rFreq;
   int measFreqRef;

   //selected channels
   Vector<int> chans;

   //averaged channels
   Vector<double> aveFreqs;
   Vector<int> aveChans;
   Vector<int> sxsChans;
   Vector<std::string> aveChanNames;
   Matrix<int> aveChanMaps;

   //velocity depends on both freq and field and
   //can not be a member of this


   static int nextSelected(int spw, int currId, Matrix<int>& cList);
   static int selectAverageChan(MS*, const Matrix<int>& chanList,
                                Vector<SAS>& sp, const int& aveChan = 1);
   static void averageVelocity(bool &sorry,
                               MS*, Vector<SAS>& sp, Vector<double>& velo,
                               const int& spwidx, const int& filed = 0,
                               const std::string& restfreq = "",
                               const std::string& frame = "",
                               const std::string& doppler = "");
   static void showSASC(const Vector<SAS>& sp);
   static void chanMap(Matrix<int>& cmap, const Vector<SAS>& sp);
   static void showSASC();
   static int descBySpw(const int& spid, const Vector<SAS>& sp);
   static int spwByDesc(const int& desc, const Vector<SAS>& sp);
   static int spwIndexByDesc(const int& desc, const Vector<SAS>& sp);
   static int spwIndexBySpw(const int& spid, const Vector<SAS>& sp);

   static const int maxChan;

  
};


} 
#endif


