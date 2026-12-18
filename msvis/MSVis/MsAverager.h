//# MsAverager.h: Measurement Sets (Visiablity Averager)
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

#if !defined MSAVERAGER_H
#define MSAVERAGER_H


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
//#include <msvis/MSVis/SubMS.h>
#include <msvis/MSVis/SelectAverageSpw.h>

//#include <tableplot/TablePlot/SLog.h>
#include <list>

///////////////////////////////////////////////////////////////////////////////
//# Start of documentation.    
//
// <summary>
// A class to average a visibilty data set in time and/or channel
// </summary>
//
// <use visibility=export>
//
// <reviewed reviewer="Me" date="2007/12/25" tests="" demos="">
// </reviewed>

// <prerequisite>
//   <li> VisBuffer
//   <li> MeasurementSet
// </prerequisite>
//
// <etymology>
// From "visibility", "time", "channel", "polarization" and "averaging".
// </etymology>
//
// <synopsis>
// This class averages VisBuffers in time, channel.
// </synopsis>
//
// <example>
//   MS ms("ngc5921.ms" Table::Update);
//   MsAverager msa(ms);
//   //chanlist is matrix of int its rows [spwid, start, end, step] 
//   msa.setAverager(chanlist, 90, 32, "data", "SCALAR");
//   if (msa.ok()) { 
//      MS avems;
//      msa.getMS(avems);   
//   }
//   
// </example>
//
// <motivation>
// Provide time/channel averaging capabilities for plotxy. 
// </motivation>
//
// <thrown>
//    <li>
//    <li>
// </thrown>
//
// <todo asof="2007/12/25">
//   <li> everything, and
//   <li> everything else
// </todo>

//# End of documentation.    
///////////////////////////////////////////////////////////////////////////////

namespace casacore {


class MsAverager
{

public:
   enum OutputMode {
     TableMS = 1,   
     ListBuffer
   };

   MsAverager(MS*, OutputMode = MsAverager::TableMS);
   ~MsAverager();

   void reset(MS*, OutputMode = MsAverager::TableMS);
   void getMS(MS& ms);
   void getXY(Vector<double>& x, Vector<double>& y,
              Vector<int>& f, int pol);
   void getMap(Matrix<int>& rowMap, Matrix<int>& chanMap);
    
   //average engine and its status 
   void setAverager(
              const Matrix<int>& chanList,
              const Matrix<int>& baselines,
              double aveTime, int aveChan,
              const std::string& column = "DATA",
              const std::string& aveMode = "VECTOR",
              const bool& aveFlag = false,
              const bool& aveScan = false,
              const bool& aveBline = false,
              const bool& aveArray = false,
              const bool& aveVelo = false,
              const std::string& restfreq = "",
              const std::string& frame = "",
              const std::string& doppler = "");
   bool ok() {return aveOK;}
   int outputFormat() {return outputMode;}

   void showColumnNames();
   bool isDataColumn(const std::string& colNmae);
   bool hasColumn(const std::string& colName);
   static int baselineRow(const int& nAnt, const int& a, const int& b);
   int baselineRow(const int& a = -1, const int& b = -1);

   void putAveBuffer(double bufTime, int bufField, int bufScan,
                     int bufArray, VisBuffer& p, int nTime);
   void initAveBuffer(double bufTime, VisBuffer& p, int nAnt, int nChan);
   void putAveTable(double bufTime, int bufField, int bufScan,
                    int bufArray, int bufSpw, VisBuffer& p, int nTime,
                    double timeShift);
   void showVisRow(Cube<Complex>& vc, int row);
   void showMsRow(MSMainColumns* msc, int row);
   void showAveMap(Matrix<int>& rmap, Matrix<int>& cmap);

   const static std::string DataColumn[4];
   int npol() {return nAvePol;}
   int nchan() {return nAveChan;}
   int nAnt() {return nAntenna;}

private:
   //to be averaged
   void cleanup();
   MS* pMS;
   VisSet* vs;
   std::string msName;
   //MSDerivedValues *msdv;

   //averaged, store as MS
   MS aMS;
   int msRow;
   MSMainColumns *msc;
   //MSColumns *msc;
   
   //averaged, store as VBs 
   VisBuffer* pAveBuff;
   std::list<VisBuffer*> aveList;

   //averaging inputs, ideally, calculate only needed column
   std::string column;

   //selected channels for each piece for spw expression
   //each row contains [spwid, start, end, stride]
   //may contains multiple rows of same spwid
   Matrix<int> chanList;

   Vector<SAS> spw;

   //map between averaged and original 
   Matrix<int> aveChanMap;
   //Matrix<Double> aveTimeMap;
   Matrix<int> aveRowMap;

   //averaging requirements
   std::string aveMode;
   double aveTime;
   int aveChan;
   bool aveFlag;
   bool crossScans;
   bool crossBlines;
   bool crossArrays;
   bool crossSpws;
   bool aveVel;
   bool sorryVel;
   Matrix<int> baselines;

   //size of the averaged
   int nAveChan;
   int nAveTime;
   int nAveRow;
   int nAvePol;
   int nAntenna;

   std::string restfreq;
   std::string frame;
   std::string doppler;

   bool aveOK;

   //utility
   static const std::string clname;
   //SLog *log;

   int outputMode;

  
};


} 
#endif


