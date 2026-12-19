//# ImagerMultiMS.h: Imager functionality sits here; 
//# Copyright (C) 1996,1997,1998,1999,2000,2001,2002,2003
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
//#
//# $Id$


#ifndef SYNTHESIS_IMAGERMULTIMS_H
#define SYNTHESIS_IMAGERMULTIMS_H

#include <synthesis/MeasurementEquations/Imager.h>
#include <string>

namespace casacore {

  class ImagerMultiMS : public Imager
    {

    public: 
      // Default constructor with no ms                                        

      ImagerMultiMS();
      //Copy the sub ms to memory useful when imaging only 
      //a few channels 
      virtual bool setDataToMemory(const std::string& msname, const std::string& mode,
				   const Vector<int>& nchan,
				   const Vector<int>& start,
				   const Vector<int>& step,
				   const Vector<int>& spectralwindowids,
				   const Vector<int>& fieldids,
				   const std::string& msSelect,
				   const std::string& timerng,
				   const std::string& fieldnames,
				   const Vector<int>& antIndex,
				   const std::string& antnames,
				   const std::string& spwstring,
				   const std::string& uvdist,
				   const std::string& scan);
      // Set the data selection on for each ms seperately
      virtual  bool setDataPerMS(const std::string& msname, const std::string& mode,
				 const Vector<int>& nchan,
				 const Vector<int>& start,
				 const Vector<int>& step,
				 const Vector<int>& spectralwindowids,
				 const Vector<int>& fieldids,
				 const std::string& msSelect="",
				 const std::string& timerng="",
				 const std::string& fieldnames="",
				 const Vector<int>& antIndex=Vector<int>(),
				 const std::string& antnames="",
				 const std::string& spwstring="",
				 const std::string& uvdist="",
                                 const std::string& scan="",
                                 const bool useModel=false);


       // Set image construction parameters
      virtual bool setimage(const int nx, const int ny,
		const Quantity& cellx, const Quantity& celly,
		const std::string& stokes,
                bool doShift,
		const MDirection& phaseCenter, 
                const Quantity& shiftx, const Quantity& shifty,
		const std::string& mode, const int nchan,
                const int start, const int step,
		const MRadialVelocity& mStart, const MRadialVelocity& mStep,
		const Vector<int>& spectralwindowids, const int fieldid,
		const int facets, const Quantity& distance);
  

      bool selectDataChannel();
      
      // Lock the ms and its subtables
      virtual bool lock();
      
      // Unlock the ms and its subtables
      virtual bool unlock();

      //open sub tables
      virtual bool openSubTables();
      
    protected:
      
      Block<Vector<int> > blockNChan_p;
      Block<Vector<int> > blockStart_p;
      Block<Vector<int> > blockStep_p;
      Block<Vector<int> > blockSpw_p;
      Block<MeasurementSet> blockMSSel_p;
      bool setDataOnThisMS(MeasurementSet& ms, const std::string& mode="none",
			   const Vector<int>& nchan=Vector<int>(0),
			   const Vector<int>& start=Vector<int>(1,0),
			   const Vector<int>& step=Vector<int>(1,1),
			   const Vector<int>& spectralwindowids=Vector<int>(0),
			   const Vector<int>& fieldids=Vector<int>(0),
			   const std::string& msSelect="",
			   const std::string& timerng="",
			   const std::string& fieldnames="",
			   const Vector<int>& antIndex=Vector<int>(),
			   const std::string& antnames="",
			   const std::string& spwstring="",
			   const std::string& uvdist="",
			   const std::string& scan="");
      int numMS_p;
      bool dataSet_p;

      
    };
  
} //# NAMESPACE CASACORE - END


#endif


