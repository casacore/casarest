//# FluxCalcVQS.cc: Implementation of FluxCalcVQS.h
//# Copyright (C) 2013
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
#include <components/ComponentModels/FluxCalcVQS.h>
#include <string>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/BasicSL/String.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Quanta/MVTime.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/Measures/MFrequency.h>
#include <casacore/measures/Measures/MEpoch.h>
#include <casacore/tables/Tables/ScalarColumn.h>
#include <casacore/tables/Tables/ArrayColumn.h>

// Handy for passing anonymous arrays to functions.
#include <casacore/scimath/Mathematics/RigidVector.h>
#include <casacore/scimath/Functionals/ScalarSampledFunctional.h>

#include <components/ComponentModels/FluxCalcLogFreqPolynomial.h>

#include <map>


namespace casacore { //# NAMESPACE CASACORE - BEGIN
FluxCalcVQS::FluxCalcVQS() :
  srcEnum_p(FluxStdSrcs::UNKNOWN_SOURCE),
  istimevar_p(false)
{ }

// Defined even though it's pure virtual; see http://www.gotw.ca/gotw/031.htm
FluxCalcVQS::~FluxCalcVQS() { }
bool FluxCalcVQS::operator()(Vector<Flux<double> >& values,
                            Vector<Flux<double> >& errors,
                            const Vector<MFrequency>& mfreqs)
{
  unsigned int nfreqs = mfreqs.nelements();
  
  values.resize(nfreqs);
  errors.resize(nfreqs);
  
  if (coeffsmat_p.nelements()) {
      // coeffs have been read from a table.
      unsigned int nep=0; // should be a single epoch (single row)
      setSourceCoeffsfromVec(nep);    
  }

  bool success = true;
  for(unsigned int f = 0; f < nfreqs; ++f)
    success &= (*this)(values[f], errors[f], mfreqs[f], false);

  return success;
}

//with interpolation over epochs
bool FluxCalcVQS::operator()(Vector<Flux<double> >& values,
                            Vector<Flux<double> >& errors,
                            const Vector<MFrequency>& mfreqs,
                            const MEpoch& mtime,
                            const std::string& interpmethod)

{
  unsigned int nfreqs = mfreqs.nelements();

  values.resize(nfreqs);
  errors.resize(nfreqs);

  // for those considered to be variable, for each set of coefficients
  // at each epoch, call the follwoing to get values (fluxes)
  // and accumate in vector of vector to do interpolation.
  // istimevar_p to determine if the source is variable. If not
  // no interpolation is done, use first row of the coeffs table. 
  
  bool success = true;

  int nep = 1;
  if (istimevar_p) nep=epochvec_p.nelements();

  Flux<double> tmpfluxes;
  Flux<double> tmperrors;
  Vector<double> tmpfluxvec;
  Vector<double> tmperrvec;
  
  fluxes_p.resize(nep);
  for(unsigned int f = 0; f < nfreqs; ++f){
    for(unsigned int iep=0; iep < (unsigned int)nep; ++iep) {
      setSourceCoeffsfromVec(iep);    
      success &= (*this)(tmpfluxes,tmperrors,mfreqs[f],true);
      tmpfluxes.value(tmpfluxvec);
      tmperrors.value(tmperrvec);
      // currently only I flux is returned...
      //cerr<<"tmpfluxvec[0]="<<tmpfluxvec[0]<<endl;
      //cerr<<"epochvec_p[iep]="<<epochvec_p[iep]<<endl;
      fluxes_p[iep]=tmpfluxvec[0];
    }   
    if (istimevar_p) {
      //setup interpolator 
      ScalarSampledFunctional<double> dts(epochvec_p);
      ScalarSampledFunctional<float> flxs(fluxes_p);
      Interpolate1D<double, float> interpolateFlux(dts,flxs);
      interpolateFlux.setMethod(getInterpMethod_p(interpmethod));

      values[f].setValue(interpolateFlux(mtime.get("d").getValue()));
    }
    else { // no interpolation for non-var source, use first row data
      values[f].setValue(fluxes_p[0]);  
    }
  }

//      success &= (*this)(values[f], errors[f], mfreqs[f]);
    
  return success;
}

bool FluxCalcVQS::setSource(const std::string& sourceName, const MDirection& sourceDir)
{
  srcEnum_p = srcNameToEnum(sourceName,sourceDir);
  //return srcEnum_p != FCQS::UNKNOWN_SOURCE;
  return srcEnum_p != FSS::UNKNOWN_SOURCE;
}

FluxCalcVQS::Source FluxCalcVQS::getSrcEnum()
{
  return srcEnum_p;
}

void FluxCalcVQS::readQSCoeffsTable(const Path& fileName)
{
  //table containing the coefficents has
  //epoch, vector of coefficients
  const std::string& fullName = fileName.absoluteName();
  LogIO os(LogOrigin("FluxCalcVQS", "readQSCoeffsTable", WHERE));
   os << LogIO::NORMAL1
      << "Reading the coefficient data from a table, "<<  fullName
      << LogIO::POST;
  
  AlwaysAssert(Table::isReadable(fullName), AipsError);
  Table_p = Table(fullName, Table::Old);
  //String srcName(names_p[srcEnum_p](0));
  std::string srcName(EnumToSrcName(srcEnum_p));
  std::string srcCoeffColName=srcName+"_coeffs";
  std::string srcCoeffErrorColName=srcName+"_coefferrs";

  //check the source data exist in the table
  const ColumnDescSet& cds=Table_p.tableDesc().columnDescSet();
  if (!cds.isDefined(srcCoeffColName)) 
    throw(AipsError(srcName+" does not appears to be in "+fullName));
  const ScalarColumn<double> epochCol(Table_p, "Epoch");
  const ArrayColumn<float> CoeffCol(Table_p, srcCoeffColName);
  const ArrayColumn<float> CoeffErrorCol(Table_p, srcCoeffErrorColName);
  Vector<double> tempEpochs;
  epochCol.getColumn(tempEpochs,true);
  CoeffCol.getColumn(coeffsmat_p,true);
  CoeffErrorCol.getColumn(coefferrsmat_p,true);
  //convert the epoch (year + fraction) to mjd
  convertYearFracToMjd(tempEpochs,epochvec_p);
  os << LogIO::DEBUG1
     << "nepoch="<<epochvec_p.nelements()
     << "coeff_0 for the first epoch (coeffsmat_p(0,0))="<<coeffsmat_p(0,0) 
     << LogIO::POST;
}

void FluxCalcVQS::interpolate(const std::string& interpmethod)
{
  ScalarSampledFunctional<double> dts(epochvec_p);
  ScalarSampledFunctional<float> flxs(fluxes_p);
  Interpolate1D<double, float> interpolateFlux(dts,flxs);
  interpolateFlux.setMethod(getInterpMethod_p(interpmethod));
}

Interpolate1D<double,float>::Method FluxCalcVQS::getInterpMethod_p(const std::string& interpmethod)
{
  if ((interpmethod.find("nearest") != std::string::npos))
    return Interpolate1D<double,float>::nearestNeighbour;
  if ((interpmethod.find("linear") != std::string::npos))
    return Interpolate1D<double,float>::linear;
  if ((interpmethod.find("cubic") != std::string::npos))
    return Interpolate1D<double,float>::cubic;
  if ((interpmethod.find("spline") != std::string::npos))
    return Interpolate1D<double,float>::spline;
  throw(AipsError("Unknown interpolation method: "+interpmethod));
}

void FluxCalcVQS::convertYearFracToMjd(const Vector<double>& yearfrac, Vector<double>& mjds)
{
  unsigned int daysintheyr=365;
  unsigned int n = yearfrac.nelements();
  mjds.resize(n);
  for (unsigned int i=0; i < n; i++) {
    if (Time::isLeapYear(static_cast<unsigned int>(yearfrac(i)))) daysintheyr=366;
    double fintyr, fyrfrac;
    fyrfrac = modf((double)yearfrac(i),&fintyr);
    float days=fyrfrac*daysintheyr;
    Time time0(int(yearfrac(i)),1,1);
    double mjdtime0 = time0.modifiedJulianDay();

    mjds[i] = mjdtime0 + days;
  }
}
    
void FluxCalcVQS::setSourceCoeffsfromVec(unsigned int& i)
{
  //cerr<<"i="<<i<<endl;
  //Vector<Float> err(4,0.0);
  tvcoeffs_p(0)=coeffsmat_p.column(i); 
  //cerr<<"coeffsmat_p.column.nelements()="<<coeffsmat_p.column(i).nelements()<<endl;
  //cerr<<"err.elements()="<<err.nelements()<<endl;
  tvcoeffs_p(1)=coefferrsmat_p.column(i); 
}

void FluxCalcVQS::isTimeVar(bool istimevar)
{
  istimevar_p=istimevar;
}

} //# NAMESPACE CASACORE - END
