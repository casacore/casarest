//# SelectAverageSpw.cc: Implementation of SelectAverageSpw.h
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


#include <msvis/MSVis/SelectAverageSpw.h>
#include <casacore/casa/BasicSL/String.h>
#include <string>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/Slice.h>
#include <casacore/measures/Measures/MeasTable.h>
//#include <casacore/casa/OS/Timer.h>

#include <stdio.h>
#include <stdlib.h>
#include <errno.h>
#include <iostream>
#include <iomanip>
#include <cmath>

#define LOG2 0

namespace casacore { 

const int SelectAverageSpw::maxChan = 100000;

int SelectAverageSpw::nextSelected(int sp, int currId, Matrix<int>& chanList) {
   //cout << "spw=" << sp << " currId=" << currId << endl;
   int pick = SelectAverageSpw::maxChan;
   int nWin = chanList.shape()(0);
   for (int i = 0; i < nWin; i++) {
      if (chanList(i, 0) == sp) {
         int tic = -1;
         for (int j = chanList(i, 1); j <= chanList(i, 2);
              j += chanList(i, 3)) {
            if (j > currId) {
               tic = j;
               break;
            }
         }
         //cout << "tic=" << tic << " pick=" << pick << endl;
         if (tic > -1 && tic < pick)
            pick = tic;
      }
   }
   if (pick == maxChan)
      return -1;
   else
      return pick;
}

int SelectAverageSpw::selectAverageChan(MS* pMS, const Matrix<int>& cList,
                               Vector<SAS>& spw, const int& aveChan) {

   unsigned int nAveChan = 0;

   Matrix<int> chanList;
   chanList.resize(0, 0);
   chanList = cList;

   int nWin = chanList.nrow();
   //cout << "number of selected spw:chan =" << nWin << endl;

   ROMSSpWindowColumns spwColumn(pMS->spectralWindow());
   ROMSDataDescColumns descColumn(pMS->dataDescription());

   //when spw='', the chanList is empty, nWin=0, 
   //so make up chanList here
   if (nWin < 1) {
       Vector<int> spwNumChan = spwColumn.numChan().getColumn();
       int spwNum = spwNumChan.shape()(0);
       chanList.resize(spwNum, 4);
       for (int w = 0; w < spwNum; w++) {
          chanList(w, 0) = w;
          chanList(w, 1) = 0;
          chanList(w, 2) = spwNumChan(w) - 1;
          chanList(w, 3) = 1;
       }
       nWin = spwNum;
   }
   //cout << "number of actual spw:chan =" << nWin << endl;

   //MSSelection produced chanList behaves as following:
   //the stride for spw='0:50' is 0
   //the stride for spw='0:50~50' is 1
   //so force the stride=chanList(i, 3)=1
   for (int i = 0; i < nWin; i++) {
      if (chanList(i, 2) < chanList(i, 1)) {
         chanList(i, 2) = chanList(i, 1);
         chanList(i, 3) = 1;
      }
      if (chanList(i, 3) < 1)
         chanList(i, 3) = 1;
   }
   //cout << "validated chanList=" << chanList;

   //from spw:chan list extract non-repeat spw ids
   Vector<int> spwids(nWin);
   spwids(0) = chanList(0, 0);
   int sCnt = 1;
   for (int w = 0; w < nWin; w++) {
      bool listed = false;
      for (int i = 0; i < sCnt; i++) {
         if (spwids(i) == chanList(w, 0)) {
            listed = true;
            break;
         } 
      }
      if (!listed) {
         spwids(sCnt++) = chanList(w, 0);
      }
   }
   spwids.resize(sCnt, true);
   //cout << "actual spws=" << spwids << endl;

   Vector<int> spwDesc = descColumn.spectralWindowId().getColumn();

   //fill attributes for each of the selected spws
   spw.resize(sCnt);
   for (int s = 0; s < sCnt; s++) {
      
      spw(s).spwid = spwids(s);

      for (unsigned int t = 0; t < spwDesc.nelements(); t++) {
         if (spwDesc(t) == spw(s).spwid) {
            spw(s).desc = t;
            break;
         }
      }

      spw(s).measFreqRef = spwColumn.measFreqRef()(spw(s).spwid);
      double rfreq = spwColumn.refFrequency()(spw(s).spwid);
      spw(s).rFreq = rfreq / 1000.; 

      Vector<int> chids(SelectAverageSpw::maxChan);
      int cCnt = 0;
      int ch = -1;
      while(
        (ch = SelectAverageSpw::nextSelected(spw(s).spwid, ch, chanList)) > -1 
            && cCnt < SelectAverageSpw::maxChan){
         chids(cCnt++) = ch;
      }
      chids.resize(cCnt, true);
      //cout << "chids=" << chids << endl;
      spw(s).chans.resize(cCnt);
      spw(s).chans.assign(chids);

   }

   //fill in the averaged attributes
   //cout << "aveChan=" << aveChan << endl;
   int ssChan = 0;
   for (int s = 0; s < sCnt; s++) {
      
      int cCnt = int(ceil(float(spw(s).chans.size()) / aveChan));
      //cout << "cCnt=" << cCnt << endl;

      spw(s).sxsChans.resize(cCnt);
      spw(s).aveChans.resize(cCnt);
      spw(s).aveFreqs.resize(cCnt);
      spw(s).aveChanNames.resize(cCnt);

      int aCnt = spw(s).chans.size();
      for (int i = 0; i < cCnt; i++) {
         int sumChan = 0;
         int j;
         for (j = 0; j < aveChan && (i * aveChan + j) < aCnt; j++) {
            sumChan += spw(s).chans(i * aveChan + j);
         }
         spw(s).sxsChans(i) = ssChan++;
         spw(s).aveChans(i) = sumChan / j;
      }

      Vector<double> chanFrequencies =
              spwColumn.chanFreq()(spw(s).spwid);
      //cout << "chanfreq=" << chanFrequencies << endl; 

      for (int i = 0; i < cCnt; i++) {
         double freq = 0.;
         int j;
         for (j = 0; j < aveChan && (i * aveChan + j) < aCnt; j++) {
             freq += chanFrequencies(spw(s).chans(i * aveChan + j));
         }
         spw(s).aveFreqs(i) = freq / j / 1.e9;
      }

      for (int i = 0; i < cCnt; i++) {
         std::string nm("");
         int j;
         int start = spw(s).chans(i * aveChan);
         int end = start;
         int step = 1;
         int k = 1;
         for (j = 1; j < aveChan && (i * aveChan + j) < aCnt; j++) {
            if (k++ == 1) {
               end = spw(s).chans(i * aveChan + j);
               step = end - start;
            }
            else {
               int del = spw(s).chans(i * aveChan + j);
               if (del - end == step) {
                  end = del;
               }
               else {
                  nm += std::string("[") + casacore::ValueToString(start) +
                        std::string(":") + casacore::ValueToString(end) +
                        std::string(":") + casacore::ValueToString(step) + std::string("]");
                  start = del;
                  end = start;
                  step = 1;
                  k = 1;
               }
            }
         }
         if (k > 0) {
            nm += std::string("[") + casacore::ValueToString(start) +
                  std::string(":") + casacore::ValueToString(end) +
                  std::string(":") + casacore::ValueToString(step) + std::string("]");
         }
         spw(s).aveChanNames(i) = nm;
      }

      Matrix<int> maps(aCnt, 5);
      int rCnt = 0;
      for (int i = 0; i < cCnt; i++) {
         //cout << "++++maps=" << maps;
         int j;
         int start = spw(s).chans(i * aveChan);
         int end = start;
         int step = 1;
         int k = 1;
         for (j = 1; j < aveChan && (i * aveChan + j) < aCnt; j++) {
            if (k++ == 1) {
               end = spw(s).chans(i * aveChan + j);
               step = end - start;
            }
            else {
               int del = spw(s).chans(i * aveChan + j);
               if (del - end == step) {
                  end = del;
               }
               else {
                  //cout << "rCnt=" << rCnt << " start=" << start 
                  //      << " end=" << end << " step=" << step << endl;
                  maps(rCnt, 0) = start;
                  maps(rCnt, 1) = end;
                  maps(rCnt, 2) = step;
                  maps(rCnt, 3) = i;
                  maps(rCnt, 4) = spw(s).spwid;
                  //cout << "----maps=" << maps;
                  start = del;
                  end = start;
                  step = 1;
                  k = 1;
                  rCnt++;
               }
            }
         }
         if (k > 0) {
            //cout << "rCnt=" << rCnt << " start=" << start 
            //     << " end=" << end << " step=" << step << endl;
            maps(rCnt, 0) = start;
            maps(rCnt, 1) = end;
            maps(rCnt, 2) = step;
            maps(rCnt, 3) = i;
            maps(rCnt, 4) = spw(s).spwid;
            //cout << "----maps=" << maps;
            rCnt++;
         }
      }
      spw(s).aveChanMaps.resize(0, 0);
      spw(s).aveChanMaps = maps(Slice(0, rCnt), Slice(0, 5));

      if (spw(s).aveChans.size() > nAveChan) {
         nAveChan = spw(s).aveChans.size();
      }

   }
   return nAveChan;

}

void SelectAverageSpw::chanMap(Matrix<int>& cmap, const Vector<SAS>& spw) {

   int sCnt = spw.size();
   int cCnt = 0;
   for (int s = 0; s < sCnt; s++) {
      cCnt += spw(s).aveChanMaps.nrow(); 
   }

   cmap.resize(cCnt, 5);
   int k = 0;
   for (int s = 0; s < sCnt; s++) {
      for (unsigned int t = 0; t < spw(s).aveChanMaps.nrow(); t++) {
         cmap(k, 0) = spw(s).aveChanMaps(t, 0); 
         cmap(k, 1) = spw(s).aveChanMaps(t, 1); 
         cmap(k, 2) = spw(s).aveChanMaps(t, 2); 
         cmap(k, 3) = spw(s).aveChanMaps(t, 3); 
         cmap(k, 4) = spw(s).aveChanMaps(t, 4); 
         k++; 
      }
   }
   return;
}

void SelectAverageSpw::averageVelocity(bool &sorryVel,
            MS* pMS, Vector<SAS>& spw, 
            Vector<double>& velo, const int& spwidx, const int& field,
            const std::string& restfreq, const std::string& frame,
            const std::string& doppler) {

   MSDerivedValues msdv;
   msdv.setMeasurementSet(*pMS);
   msdv.setVelocityReference(MDoppler::RADIO);
   //msdv.setFrequencyReference(MFrequency::LSRK);

   //fill in the averaged velocities
   //cout << "field=" << field << endl;

   int sCnt = spw.size();
   if (sCnt < 1)
      return;

   double cspeed = (QC::c()).getValue() / 1000.;

   std::string itsRestFreq = restfreq;
   std::string itsFrame = frame;
   std::string itsDoppler = doppler;

   //cout << "itsRestFreq=" << itsRestFreq
   //      << " itsFrame=" << itsFrame
   //      << " itsDoppler=" << itsDoppler << endl;

   MFrequency::Types freqtp = MFrequency::LSRK;
   MDoppler::Types doptp = MDoppler::RADIO;
   MFrequency trans;
   Quantity qt;

   if (restfreq != "") {
      if (!MFrequency::getType(freqtp, itsFrame))
         freqtp = MFrequency::LSRK;
      if (!MDoppler::getType(doptp, itsDoppler))
         doptp = MDoppler::RADIO;
        
      msdv.setVelocityReference(doptp);
      msdv.setFrequencyReference(freqtp);

      if (MeasTable::Line(trans, itsRestFreq)) {
         qt = trans.get("GHz");
         msdv.setRestFrequency(qt);
	     // LogIO os(LogOrigin("SelectAverageSpw","averageVelocity"));
	     // os << LogIO::NORMAL << "setRestFrequency: "+ casacore::ValueToString(qt.getValue()) + " " + qt.getUnit()
		     // << LogIO::POST;
         // SLog::slog()->out("setRestFrequency: " + casacore::ValueToString(qt.getValue()) +
                   //" " + qt.getUnit(),
                    //"", "SAS", LogMessage::NORMAL5);
      }
      else {
    
          double fr = 1;
          std::string unit = "";
          std::string dc = downcase(itsRestFreq);
          if ((dc.find("ghz") != std::string::npos)) {
             dc = dc.substr(0, dc.find("ghz"));
             fr = atof(dc.c_str());
             unit = "GHz";
          }
          else if ((dc.find("mhz") != std::string::npos)) {
             dc = dc.substr(0, dc.find("mhz"));
             fr = atof(dc.c_str());
             unit = "MHz";
          }
          //else if ((dc.find("khz") != std::string::npos)) {
          //   dc = dc.substr(0, dc.find("khz"));
          //   fr = atof(dc.c_str());
          //   unit = "KHz";
          //}
          else if ((dc.find("hz") != std::string::npos)) {
             dc = dc.substr(0, dc.find("hz"));
             fr = atof(dc.c_str());
             unit = "Hz";
          }

          //cout << "itsRestFreq=" << fr << " " << unit << endl;
          qt =  Quantity(fr, unit);
          msdv.setRestFrequency(qt);
          //SLog::slog()->out("setRestFrequency: " + casacore::ValueToString(qt.getValue()) +
           //          " " + qt.getUnit(),
            //        "", "SAS", LogMessage::NORMAL5);
       }

       msdv.setFieldCenter(field);

       ROMSSpWindowColumns spwColumn(pMS->spectralWindow());
       //Int freqRef = spwColumn.measFreqRef()(spw(spwidx).spwid);
       int cCnt = spw(spwidx).aveFreqs.size();
       for (int k = 0; k < cCnt; k++) {
          double tmp = msdv.toVelocity(
             Quantity(spw(spwidx).aveFreqs(k), "GHz")).get("km/s").getValue();
          velo(k) = (tmp < 0) ? max(tmp, -cspeed) : min(tmp, cspeed);
       }
   }
   else {
    
       msdv.setFieldCenter(field);
       bool hasRestFreq = false;
       int cCnt = spw(spwidx).aveFreqs.size();
       //cout << "spwidx=" << spwidx << " cCnt=" << cCnt << endl;
       velo = 0.;
    
       ROMSSpWindowColumns spwColumn(pMS->spectralWindow());
       int freqRef = spwColumn.measFreqRef()(spw(spwidx).spwid);
    
       hasRestFreq = msdv.setRestFrequency(field, spw(spwidx).spwid);
       if (hasRestFreq) {
          msdv.setFrequencyReference(MFrequency::castType((unsigned int)freqRef));
       }
       else {
          //cout << "sorryVel=" << sorryVel << endl;
          msdv.setFrequencyReference(MFrequency::LSRK );
          msdv.setRestFrequency(Quantity(1.420, "GHz"));
          if (sorryVel) { 
	     LogIO os(LogOrigin("SelectAverageSpw","averageVelocity"));
	     os << LogIO::NORMAL << "No rest frequency found in the MS, can't caluclate velocity properly."
		     << LogIO::POST;
             //SLog::slog()->out(String("No rest frequency found in the MS,")
                     //+ String(" use LSRK 1.420 Ghz for velocity calculation"),
                     //+ String(" Can't calculate velocity properly."),
                      //"", "SAS", LogMessage::NORMAL, False);
             sorryVel = false;
          }
       }
    
       for (int k = 0; k < cCnt; k++) {
          //velo(k) = 
          //   msdv.toVelocity(
          //   Quantity(spw(spwidx).aveFreqs(k), "GHz")
          // ).get("km/s").getValue();
          //cout << " k=" << k << " field=" << field
          //  << " reffreq=" << freqRef
          //  << " freq=" << spw(spwidx).aveFreqs(k)
          //  << endl;
          double tmp = msdv.toVelocity(
             Quantity(spw(spwidx).aveFreqs(k), "GHz")).get("km/s").getValue();
          velo(k) = (tmp < 0) ? max(tmp, -cspeed) : min(tmp, cspeed);
       }
   }
   return;
}

void SelectAverageSpw::showSASC(const Vector<SAS>& spw) {
   int sCnt = spw.size();
   for (int i = 0; i < sCnt; i++) {
       cout << "spwid=" << spw(i).spwid 
            << " desc=" << spw(i).desc
            << " rFreq=" << std::setprecision(16) << spw(i).rFreq
            << " measFreqRef=" << spw(i).measFreqRef
            << " chans=" << spw(i).chans 
            << " aveChans" << spw(i).aveChans
            << " sxsChans" << spw(i).sxsChans
            << " aveFreqs" << spw(i).aveFreqs
            << " aveChanNames" << spw(i).aveChanNames
            << " aveChanMaps" << spw(i).aveChanMaps
            << endl;
   }
   return;
} 

int SelectAverageSpw::descBySpw(const int& spid, const Vector<SAS>& spw) {
    int descid = -1;
    for (unsigned int i = 0; i < spw.size(); i++) {
       if (spw(i).spwid == spid) {
          descid = spw(i).desc; 
          break;
       }
    }
    return descid;
}

int SelectAverageSpw::spwByDesc(const int& desc, const Vector<SAS>& spw) {
    int spid = -1;
    for (unsigned int i = 0; i < spw.size(); i++) {
       if (spw(i).desc == desc) {
          spid = spw(i).spwid; 
          break;
       }
    }
    return spid;
}

int SelectAverageSpw::spwIndexByDesc(
        const int& desc, const Vector<SAS>& spw) {
    int idx = -1;
    for (unsigned int i = 0; i < spw.size(); i++) {
       if (spw(i).desc == desc) {
          idx = i; 
          break;
       }
    }
    return idx;
}

int SelectAverageSpw::spwIndexBySpw(
        const int& spid, const Vector<SAS>& spw) {
    int idx = -1;
    for (unsigned int i = 0; i < spw.size(); i++) {
       if (spw(i).spwid == spid) {
          idx = i; 
          break;
       }
    }
    return idx;
}


}

