//# MultiTermFT.cc: Implementation of MultiTermFT class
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

#include <msvis/MSVis/VisBuffer.h>
#include <string>
#include <msvis/MSVis/VisSet.h>
#include <casacore/images/Images/ImageInterface.h>
#include <casacore/images/Images/PagedImage.h>
#include <casacore/casa/Containers/Block.h>
#include <casacore/casa/Containers/Record.h>
#include <casacore/casa/Arrays/ArrayLogical.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/Array.h>
#include <casacore/casa/Arrays/MaskedArray.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Cube.h>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/Exceptions/Error.h>
//#include <casacore/lattices/Lattices/ArrayLattice.h>
//#include <casacore/measures/Measures/UVWMachine.h>
//#include <casacore/lattices/Lattices/SubLattice.h>
//#include <casacore/lattices/LRegions/LCBox.h>
//#include <casacore/lattices/Lattices/LatticeCache.h>
//#include <casacore/lattices/LatticeMath/LatticeFFT.h>
//#include <casacore/lattices/Lattices/LatticeIterator.h>
//#include <casacore/lattices/Lattices/LatticeStepper.h>
//#include <casacore/scimath/Mathematics/ConvolveGridder.h>
//#include <casacore/casa/Utilities/CompositeNumber.h>
#include <casacore/casa/OS/Timer.h>
#include <casacore/casa/sstream.h>

#include <synthesis/MeasurementComponents/MultiTermFT.h>

// This is the list of FTMachine types supported by MultiTermFT
#include <synthesis/MeasurementComponents/GridFT.h>
#include <synthesis/MeasurementComponents/WProjectFT.h>
#include <synthesis/MeasurementComponents/AWProjectWBFT.h>
#include <synthesis/MeasurementComponents/rGridFT.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN
//---------------------------------------------------------------------- 
//-------------------- constructors and descructors ---------------------- 
//---------------------------------------------------------------------- 
  MultiTermFT::MultiTermFT(FTMachine *subftm, std::string subFTMname, int nterms, double reffreq)
    :FTMachine(), subftm_p(subftm), subFTMname_p(subFTMname), nterms_p(nterms), 
     thisterm_p(0), reffreq_p(reffreq), machineName_p("MultiTermFT")
  {
    dbg_p=false;
    dotime_p=false;

    canComputeResiduals_p = subftm_p->canComputeResiduals();
    if(dbg_p) cerr << "MTFT :: constructor" << endl;
    if(dbg_p) cerr << "can compute residuals : " << canComputeResiduals_p << endl;

    time_get=0.0;
    time_put=0.0;
    time_res=0.0;
  }

//---------------------------------------------------------------------- 
// Construct from the input state record
MultiTermFT::MultiTermFT(const RecordInterface& stateRec)
: FTMachine()
{
  std::string error;
  if (!fromRecord(error, stateRec)) {
    throw (AipsError("Failed to create gridder: " + error));
  };
}

//----------------------------------------------------------------------
// Copy constructor
MultiTermFT::MultiTermFT(const MultiTermFT& other) : machineName_p("MultiTermFT")
{
     operator=(other);

     if(dbg_p) cerr << "In MTFT copy constructor for " << other.subftm_p->name() << endl;

    // The operator= would have copied only the pointer, and not made a new instance of subftm_p
    // Make the new instance of subftm_p here. 
    // Ideally, this should call "clone" of that ftm, so that the if/else stuff can all go away.
    if(other.subFTMname_p=="ft") 
      { subftm_p = std::make_shared<GridFT>(static_cast<const GridFT&>(*other.subftm_p)); }
     else if(other.subFTMname_p=="wproject") 
      { subftm_p = std::make_shared<WProjectFT>(static_cast<const WProjectFT&>(*other.subftm_p)); }
     else if(other.subFTMname_p=="wbawp") 
      { subftm_p = std::make_shared<AWProjectWBFT>(static_cast<const AWProjectWBFT&>(*other.subftm_p)); }
     else if(other.subFTMname_p=="nift") 
      { 
        subftm_p.reset(static_cast<rGridFT&>(*other.subftm_p).clone());
	//cout << "MTFT : copy constructor : newft->visresampler_p : " << &(*(subftm_p->visResampler_p)) << endl;
      }
    else 
      {throw(AipsError("FTMachine "+other.subFTMname_p+" is not supported with MS-MFS")); }

    // Check if the sub ftm can calculate its own residuals....
    canComputeResiduals_p = subftm_p->canComputeResiduals();

}

//----------------------------------------------------------------------
MultiTermFT::~MultiTermFT()
{
  //  if(dbg_p) cerr << "MTFT :: destructor for term " << thisterm_p << " - deletes subftm explicitly " << endl;
 if(dbg_p) cerr << "MTFT :: destructor for term " << thisterm_p << " - assumes automatic deletion of subftm " << endl;
 //if(subftm_p) { delete subftm_p; subftm_p=0; }
}


//---------------------------------------------------------------------------------------------------
//------------ Multi-Term Specific Functions --------------------------------------------------------
//---------------------------------------------------------------------------------------------------

 // Multiply the imaging weights by Taylor functions - in place
 // This function MUST be called in ascending Taylor-term order
 // NOTE : Add checks to ensure this.
bool MultiTermFT::modifyVisWeights(VisBuffer& vb)
{
   if( thisterm_p > 0 )
   {
        float freq=0.0,mulfactor=1.0;
        Vector<double> selfreqlist(vb.frequency());

        for (int row=0; row<vb.nRow(); row++)
            for (int chn=0; chn<vb.nChannel(); chn++)
            {
                freq = selfreqlist(IPosition(1,chn));
                mulfactor = ((freq-reffreq_p)/reffreq_p);
		(vb.imagingWeight())(chn,row) *= mulfactor;
            }
    }
    return true;
}

// Multiply the model visibilities by the Taylor functions - in place.
bool MultiTermFT::modifyModelVis(VisBuffer& vb)
{
    if( thisterm_p > 0 )
    {
        float freq=0.0,mulfactor=1.0;
        Vector<double> selfreqlist(vb.frequency());

        for (unsigned int pol=0; pol< static_cast<unsigned int>((vb.modelVisCube()).shape()[0]); pol++)
            for (unsigned int chn=0; chn< static_cast<unsigned int>(vb.nChannel()); chn++)
                for (unsigned int row=0; row< static_cast<unsigned int>(vb.nRow()); row++)
                {
                    freq = selfreqlist(IPosition(1,chn));
                    mulfactor = ((freq-reffreq_p)/reffreq_p);
                    (vb.modelVisCube())(pol,chn,row) *= pow(mulfactor,thisterm_p);
                }
    }

    return true;
}


//---------------------------------------------------------------------------------------------------
//----------------------  Prediction and De-gridding -----------------------------------
//---------------------------------------------------------------------------------------------------
void MultiTermFT::initializeToVis(ImageInterface<Complex>& iimage,
			     const VisBuffer& vb)
{
  if(dbg_p) cerr << "MTFT::initializeToVis for term " << thisterm_p << endl;
  subftm_p->initializeToVis(iimage,vb);
  time_get=0.0;
}

void MultiTermFT::get(VisBuffer& vb, int row)
{
  if(dotime_p) tmr_p.mark();

  subftm_p->get(vb,row);
  modifyModelVis(vb);

  if(dotime_p) time_get += tmr_p.real();
}

void MultiTermFT::finalizeToVis()
{
  if(dbg_p) cerr << "MTFT::finalizeToVis for term " << thisterm_p <<endl;
  subftm_p->finalizeToVis();
  if(dotime_p) cout << " taylor " << thisterm_p << "***************   get time : " << time_get << endl;
}


//---------------------------------------------------------------------------------------------------
//----------------------  Calculate Residual Visibilities -------------------------------
//---------------------------------------------------------------------------------------------------
  void MultiTermFT::ComputeResiduals(VisBuffer &vb, bool useCorrected)
{
  if(dotime_p) tmr_p.mark();

  if(subftm_p->canComputeResiduals()) subftm_p->ComputeResiduals(vb,useCorrected);
  else throw(AipsError("MultiTerm::ComputeResiduals : subftm of MultiTermFT cannot compute its own residuals !"));
  
  if(dotime_p) time_res += tmr_p.real();
}

//---------------------------------------------------------------------------------------------------
//----------------------  Gridding --------------------------------------------------------------
//---------------------------------------------------------------------------------------------------
void MultiTermFT::initializeToSky(ImageInterface<Complex>& iimage,
			     Matrix<float>& weight, const VisBuffer& vb)
{
  if(dbg_p) cerr << "MTFT::initializeToSky for term " << thisterm_p << endl;

  subftm_p->initializeToSky(iimage,weight,vb);

  if(dotime_p) {time_put=0.0; time_res=0.0;}
}

void MultiTermFT::put(VisBuffer& vb, int row, bool dopsf,
		      FTMachine::Type type) //, const Matrix<Float>& imwght) // Last parameter is ignored.
{
  if(dotime_p) tmr_p.mark();

  modifyVisWeights(vb);
  subftm_p->put(vb,row,dopsf,type); 

  if(dotime_p) time_put += tmr_p.real();
}

void MultiTermFT::finalizeToSky()
{  
  if(dbg_p) cerr << "MTFT::finalizeToSky for term " << thisterm_p << endl;

  subftm_p->finalizeToSky();

  if(dotime_p) cout << " taylor " << thisterm_p << "*************** can compute residual " << canComputeResiduals_p << " res time : " << time_res << "   put time  :" << time_put << endl;
}

//---------------------------------------------------------------------------------------------------
//----------------------------- Obtain Images -----------------------------------------------------
//---------------------------------------------------------------------------------------------------
ImageInterface<Complex>& MultiTermFT::getImage(Matrix<float>& weights, bool normalize)
{
  if(dbg_p) cerr << "MTFT :: getImage for term " << thisterm_p << endl;
  return subftm_p->getImage(weights,normalize);
}

//----------------------------------------------------------------------
void MultiTermFT::getWeightImage(ImageInterface<float>& weightImage, Matrix<float>& weights)
{
  if(dbg_p) cerr << "MTFT :: getWeightImage for term " << thisterm_p << endl;
  subftm_p->getWeightImage(weightImage, weights);
}

//----------------------------------------------------------------------
void MultiTermFT::makeImage(FTMachine::Type type, VisSet& vs,
		       ImageInterface<Complex>& theImage,  Matrix<float>& weight)
{
  if(dbg_p) cerr << "MTFT :: makeImage for term " << thisterm_p << endl;
  subftm_p->makeImage(type, vs, theImage, weight);
}

//---------------------------------------------------------------------------------------------------
//------------------------ To / From Records ---------------------------------------------------------
//---------------------------------------------------------------------------------------------------
bool MultiTermFT::toRecord(std::string& error, RecordInterface& outRec, bool withImage)
{
   if(dbg_p) cerr << "MTFT :: toRecord for term " << thisterm_p << endl;
 bool retval = true;

  Record subFTContainer;
  subftm_p->toRecord(error, subFTContainer,withImage);
 
  outRec.defineRecord("subftm",subFTContainer);

  outRec.define("subftname", subFTMname_p);
  outRec.define("nterms",nterms_p);
  outRec.define("thisterm",thisterm_p);
  outRec.define("reffreq",reffreq_p);

return retval;
}

//---------------------------------------------------------------------------------------------------
bool MultiTermFT::fromRecord(std::string& error, const RecordInterface& inRec)
{
  if(dbg_p) cerr << "MTFT :: fromRecord for term " << thisterm_p << endl;
  bool retval = true;

  Record subFTMRec=inRec.asRecord("subftm");
  retval = (retval || subftm_p->fromRecord(error, subFTMRec));    

  inRec.get("subftname",subFTMname_p);
  inRec.get("nterms",nterms_p);
  inRec.get("thisterm",thisterm_p);
  inRec.get("reffreq",reffreq_p);

  return retval;
}
//---------------------------------------------------------------------------------------------------

} //# NAMESPACE CASACORE - END

