// -*- C++ -*-
//# MultiThreadedVisResampler.h: Definition of the MultiThreadedVisibilityResampler class
//# Copyright (C) 1997,1998,1999,2000,2001,2002,2003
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

#ifndef SYNTHESIS_MULTITHREADEDVISIBILITYRESAMPLER_H
#define SYNTHESIS_MULTITHREADEDVISIBILITYRESAMPLER_H

#include <synthesis/MeasurementComponents/VisibilityResamplerBase.h>
#include <memory>
#include <synthesis/MeasurementComponents/ResamplerWorklet.h>
#include <synthesis/MeasurementComponents/CFStore.h>
#include <synthesis/MeasurementComponents/VBStore.h>
#include <synthesis/MeasurementComponents/MThWorkIDEnum.h>
//#include <msvis/MSVis/UtilJ.h>
#include <msvis/MSVis/VisBuffer.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/Vector.h>

#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogSink.h>
#include <casacore/casa/Logging/LogMessage.h>
#define DEFAULTNOOFCORES -1
#define FTMachineNumThreadsEnvVar "ftmachine_num_threads"
namespace casacore { //# NAMESPACE CASACORE - BEGIN
  class MultiThreadedVisibilityResampler: public VisibilityResamplerBase
  {
  public: 
    //    enum VBLoader {NOONE=-1, DATATOGRID=0, GRIDTODATA, RESIDUALCALC};
     MultiThreadedVisibilityResampler():
      resamplers_p(), doubleGriddedData_p(), singleGriddedData_p(), 
      sumwt_p(), gridderWorklets_p(), vbsVec_p(), visResamplerCtor_p(), 
      whoLoadedVB_p(MThWorkID::NOONE), currentVBS_p(0)
    {
      nelements_p = SynthesisUtils::getenv(FTMachineNumThreadsEnvVar, 1);
      if (nelements_p < 0) nelements_p = 1;
      //      nelements_p=DEFAULTNOOFCORES;
    };

    MultiThreadedVisibilityResampler(const bool& doublePrecision,
				     const int& n=DEFAULTNOOFCORES);

    MultiThreadedVisibilityResampler(const bool& doublePrecision,
				     std::shared_ptr<VisibilityResamplerBase>& visResampler,
				     const int& n=DEFAULTNOOFCORES);
    virtual ~MultiThreadedVisibilityResampler()
    {
      cleanup();
      nelements_p=0;
      currentVBS_p=0;
    }

    MultiThreadedVisibilityResampler(const MultiThreadedVisibilityResampler& other){copy(other);};

    // This version will make a clone with shared data buffers (the
    // complex grids and the sum-of-weights arrays).
    MultiThreadedVisibilityResampler* clone()
    {
      //Allocate a new instance, and copy the internals.
      MultiThreadedVisibilityResampler *clonedCopy;
      clonedCopy = new MultiThreadedVisibilityResampler(*this);
      // Now reset the data buffers with independent buffers (arrays of size 0)
      clonedCopy->allocateDataBuffers();
      return clonedCopy;
    };

    MultiThreadedVisibilityResampler& operator=(const MultiThreadedVisibilityResampler& other);

    void cleanup();

    void copy(const MultiThreadedVisibilityResampler& other);

    virtual int nelements() {return nelements_p;};
    virtual void setParams(const Vector<double>& uvwScale, const Vector<double>& offset,
			   const Vector<double>& dphase);

    virtual void setMaps(const Vector<int>& chanMap, const Vector<int>& polMap);
    virtual void setCFMaps(const Vector<int>& cfMap, const Vector<int>& conjCFMap);

    virtual void setConvFunc(const CFStore& cfs);
    void init(const bool& doublePrecision);
    //
    //------------------------------------------------------------------------------
    //
    // Re-sample the griddedData on the VisBuffer (a.k.a gridding).
    //
    // In this class, these just call the private templated version.
    // The first variant grids onto a double precision grid while the
    // second one does it on a single precision grid.
    //
    virtual void DataToGrid(Array<DComplex>& griddedData,  
			    VBStore& vbs, 
			    Matrix<double>& sumwt,
			    const bool& dopsf)
    {DataToGridImpl_p(griddedData, vbs, sumwt,dopsf);}

    virtual void DataToGrid(Array<Complex>& griddedData, 
			    VBStore& vbs, 
                            Matrix<double>& sumwt,
			    const bool& dopsf)
    {
      DataToGridImpl_p(griddedData, vbs, sumwt,dopsf);
    }

    //
    // This is the gather operation on griddedData for nelements > 1
    //
    void GatherGrids(Array<DComplex>& griddedData, Matrix<double>& sumwt);
    void GatherGrids(Array<Complex>& griddedData, Matrix<double>& sumwt);
    void initializePutBuffers(const Array<DComplex>& griddedData,
			      const Matrix<double>& sumwt);
    void initializePutBuffers(const Array<Complex>& griddedData,
			      const Matrix<double>& sumwt);

    //
    //------------------------------------------------------------------------------
    //
    // Re-sample VisBuffer to a regular grid (griddedData) (a.k.a. de-gridding)
    //
    virtual void GridToData(VBStore& vbs, const Array<Complex>& griddedData); 
    //    virtual void GridToData(VBStore& vbs, Array<Complex>& griddedData); 

    virtual void ComputeResiduals(VBStore& vbs);
    //
    //------------------------------------------------------------------------------
    //----------------------------Private parts-------------------------------------
    //------------------------------------------------------------------------------
    //
  private:
    template <class T>
    void DataToGridImpl_p(Array<T>& griddedData, VBStore& vb,  
			  Matrix<double>& sumwt,const bool& dopsf);
    // template <class T>
    // void GatherGrids_p(const Array<T>& griddedData, 
    // 		       const Matrix<Double>& sumwt);

    // template <class T>
    // void initializeBuffers(const Array<T>& griddedData,
    // 			   const Matrix<Double>& sumwt);

    void allocateBuffers(bool newDataBuffers=true);
    void makeInfrastructureContainers();
    double allocateDataBuffers();
    void startThreads();
    void scatter(Matrix<VBStore>& vbsStores,const VBStore& vbs);

    int nelements_p;
    bool doublePrecision_p;
    Vector<std::shared_ptr<VisibilityResamplerBase> > resamplers_p;
    Vector<std::shared_ptr<Array<DComplex> > > doubleGriddedData_p;
    Vector<std::shared_ptr<Array<Complex> > > singleGriddedData_p;
    Vector<std::shared_ptr<Matrix<double> > > sumwt_p;
    Vector<std::shared_ptr<ResamplerWorklet> > gridderWorklets_p;
    //    Vector<VBStore> vbsVec_p;
    Matrix<VBStore> vbsVec_p;

    std::shared_ptr<ThreadCoordinator<int> > threadClerk_p;
    bool threadStarted_p;
     // DT tSetupG, tSendDataG, tWaitForWorkG, tOutsideG;
     // DT tSetupDG, tSendDataDG, tWaitForWorkDG, tOutsideDG;
     // Timers t4G_p,t4DG_p;
    //    async::Mutex *mutexForResamplers_p;
    std::shared_ptr<VisibilityResamplerBase> visResamplerCtor_p;
    int whoLoadedVB_p;
    int currentVBS_p;
 };
}; //# NAMESPACE CASACORE - END

#endif // 
