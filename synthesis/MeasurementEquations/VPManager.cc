//# VPManager.cc: Implementation of VPManager.h
//# Copyright (C) 1996-2007
//# Associated Universities, Inc. Washington DC, USA.
//#
//# This program is free software; you can redistribute it and/or modify it
//# under the terms of the GNU General Public License as published by the Free
//# Software Foundation; either version 2 of the License, or (at your option)
//# any later version.
//#
//# This program is distributed in the hope that it will be useful, but WITHOUT
//# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for
//# more details.
//#
//# You should have received a copy of the GNU General Public License along
//# with this program; if not, write to the Free Software Foundation, Inc.,
//# 675 Massachusetts Ave, Cambridge, MA 02139, USA.
//#
//# Correspondence concerning AIPS++ should be addressed as follows:
//#        Internet email: aips2-request@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//# $Id$


#include <casacore/casa/Containers/Record.h>
#include <string>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/iostream.h>
#include <casacore/tables/Tables/ScalarColumn.h>
#include <casacore/tables/Tables/ScaColDesc.h>
#include <casacore/tables/Tables/ScaRecordColDesc.h>
#include <casacore/tables/Tables/Table.h>
#include <casacore/tables/Tables/SetupNewTab.h>
#include <casacore/tables/TaQL/TableParse.h>
#include <casacore/tables/Tables/TableDesc.h>
#include <casacore/casa/Quanta/QuantumHolder.h>
#include <casacore/casa/Quanta/Quantum.h>
#include <casacore/measures/Measures/MDirection.h>
#include <casacore/measures/Measures/MeasureHolder.h>
#include <synthesis/MeasurementEquations/VPManager.h>
#include <synthesis/MeasurementComponents/PBMathInterface.h>
#include <synthesis/MeasurementComponents/PBMath.h>
#include <casacore/casa/Logging.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/Logging/LogSink.h>
#include <casacore/casa/Logging/LogMessage.h>


namespace casacore { //# NAMESPACE CASACORE - BEGIN
  VPManager::VPManager() {

    vplist_p=Record();

  }
  VPManager::~VPManager(){

    vplist_p=Record();
  }

  bool VPManager::saveastable(const std::string& tablename){
    
    if (vplist_p.nfields() == 0)
      return false;
    TableDesc td("vptable", "1", TableDesc::New);
    td.addColumn(ScalarColumnDesc<std::string>("telescope"));
    td.addColumn(ScalarColumnDesc<int>("antenna"));
    td.addColumn(ScalarRecordColumnDesc("pbdescription"));
    SetupNewTable aTab(tablename, td, Table::New);

    Table tb(aTab, Table::Plain, vplist_p.nfields());
    ScalarColumn<std::string> telcol(tb, "telescope");
    ScalarColumn<int> antcol(tb, "antenna");
    ScalarColumn<TableRecord> pbcol(tb, "pbdescription");
    for (unsigned int k=0; k < vplist_p.nfields(); ++k){
      TableRecord antRec(vplist_p.asRecord(k));
      std::string tel=antRec.asString("telescope");
      telcol.put(k, tel);
      antcol.put(k,k);
      pbcol.put(k,antRec);      
	 
    }
    tb.flush();
    return true;
  }

  bool VPManager::summarizevps(const bool verbose) {

    LogIO os(LogOrigin("vpmanager", "summarizevps"));

    os << LogIO::NORMAL << "Voltage patterns in the main CASA repository:"
       << LogIO::POST;
    std::string telName;
    for(int pbtype = static_cast<int>(PBMath::DEFAULT) + 1;
        pbtype < static_cast<int>(PBMath::NONE); ++pbtype){
      PBMath::nameCommonPB(static_cast<PBMath::CommonPB>(pbtype), telName);
      os << LogIO::NORMAL << telName << LogIO::POST;
    }
    
    os << LogIO::NORMAL << "\nUser defined voltage patterns:" << LogIO::POST;
    if (vplist_p.nfields() > 0) {
      os << "VP#  Tel    VP Type" << LogIO::POST;
      for (unsigned int i=0; i < vplist_p.nfields(); ++i){
	TableRecord antRec(vplist_p.asRecord(i));
        os << i << "    " + antRec.asString("telescope")
	  + "    " + antRec.asString("name") << LogIO::POST;
        if (verbose) {
	  ostringstream oss;
	  antRec.print(oss);
	  os << oss.str() << LogIO::POST;
        }
      }
    } else {
      os << "\tNone" << LogIO::POST;
    }

    return true;
  }

  bool VPManager::setcannedpb(const std::string& tel,
			      const std::string& other,
			      const bool dopb,
			      const std::string& commonpb,
			      const bool dosquint,
			      const Quantity& paincrement, 
			      const bool usesymmetricbeam,
			      Record& rec){
    rec = Record();
    rec.define("name", "COMMONPB");
    rec.define("isVP", PBMathInterface::COMMONPB);
    if (tel=="OTHER") {
      rec.define("telescope", other);
    } else {
      rec.define("telescope", tel);
    }
    rec.define("dopb", dopb);
    rec.define("commonpb", commonpb);
    rec.define("dosquint", dosquint);
    std::string error;
    Record tempholder;
    QuantumHolder(paincrement).toRecord(error, tempholder);
    rec.defineRecord("paincrement", tempholder);
    rec.define("usesymmetricbeam", usesymmetricbeam);
    vplist_p.defineRecord(vplist_p.nfields(), rec);

    return true;
  }

  bool VPManager::setpbairy(const std::string& tel,
			    const std::string& other,
			    const bool dopb, const Quantity& dishdiam,
			    const Quantity& blockagediam, 
			    const Quantity& maxrad, 
			    const Quantity& reffreq, 
			    MDirection& squintdir, 
			    const Quantity& squintreffreq,const bool dosquint,
			    const Quantity& paincrement, 
			    const bool usesymmetricbeam,
			    Record& rec){

    rec=Record();
    rec.define("name", "AIRY");
    rec.define("isVP", PBMathInterface::AIRY);
    if(tel=="OTHER"){
      rec.define("telescope", other);
    }
    else{
      rec.define("telescope", tel);
    }
    rec.define("dopb", dopb);
    std::string error;
    Record tempholder; 
    QuantumHolder(dishdiam).toRecord(error, tempholder);
    rec.defineRecord("dishdiam", tempholder);
    QuantumHolder(blockagediam).toRecord(error, tempholder);
    rec.defineRecord("blockagediam", tempholder);
    QuantumHolder(maxrad).toRecord(error, tempholder);
    rec.defineRecord("maxrad", tempholder);
    QuantumHolder(reffreq).toRecord(error, tempholder);
    rec.defineRecord("reffreq", tempholder);
    MeasureHolder(squintdir).toRecord(error, tempholder);
    rec.defineRecord("squintdir", tempholder);
    QuantumHolder(squintreffreq).toRecord(error, tempholder);
    rec.defineRecord("squintreffreq", tempholder);
    rec.define("dosquint", dosquint);
    QuantumHolder(paincrement).toRecord(error, tempholder);
    rec.defineRecord("paincrement", tempholder);
    rec.define("usesymmetricbeam", usesymmetricbeam);
    vplist_p.defineRecord(vplist_p.nfields(), rec); 

    return true;

  }

  bool VPManager::setpbcospoly(const std::string& telescope,
			       const std::string& othertelescope,
			       const bool dopb, const Vector<double>& coeff,
			       const Vector<double>& scale,
			       const Quantity& maxrad,
			       const Quantity& reffreq,
			       const std::string& isthispb,
			       MDirection& squintdir,
			       const Quantity& squintreffreq,
			       const bool dosquint,
			       const Quantity& paincrement,
			       const bool usesymmetricbeam,
			       Record& rec) {

    rec=Record();
    rec.define("name", "COSPOLY");
    rec.define("isVP", PBMathInterface::COSPOLY);
    if(telescope=="OTHER"){
      rec.define("telescope", othertelescope);
    }
    else{
      rec.define("telescope", telescope);
    }
    rec.define("dopb", dopb);
    rec.define("coeff", coeff);
    rec.define("scale", scale);
    std::string error;
    Record tempholder; 
    QuantumHolder(maxrad).toRecord(error, tempholder);
    rec.defineRecord("maxrad", tempholder);
    QuantumHolder(reffreq).toRecord(error, tempholder);
    rec.defineRecord("reffreq", tempholder);
    if(isthispb=="PB" || isthispb=="pb"){
      rec.define("isthisvp", false);
    }
    else{
      rec.define("isthisvp", true);
    }
    MeasureHolder(squintdir).toRecord(error, tempholder);
    rec.defineRecord("squintdir", tempholder);
    QuantumHolder(squintreffreq).toRecord(error, tempholder);
    rec.defineRecord("squintreffreq", tempholder);
    rec.define("dosquint", dosquint);
    QuantumHolder(paincrement).toRecord(error, tempholder);
    rec.defineRecord("paincrement", tempholder);
    rec.define("usesymmetricbeam", usesymmetricbeam);
    vplist_p.defineRecord(vplist_p.nfields(), rec); 

    return true;

  }

  bool VPManager::setpbgauss(const std::string& tel, const std::string& other,
			     const bool dopb,
			     const Quantity& halfwidth, const Quantity maxrad, 
			     const Quantity& reffreq, 
			     const std::string& isthispb,
			     MDirection& squintdir, 
			     const Quantity& squintreffreq,
			     const bool dosquint,
			     const Quantity& paincrement, 
			     const bool usesymmetricbeam,
			     Record& rec){
    rec=Record();
    rec.define("name", "GAUSS");
    rec.define("isVP", PBMathInterface::GAUSS);
    if(tel=="OTHER"){
      rec.define("telescope", other);
    }
    else{
      rec.define("telescope", tel);
    }
    rec.define("dopb", dopb);
    Quantity hpw=halfwidth;
    if(isthispb=="PB" || isthispb=="pb"){
      hpw.setValue(hpw.getValue()/2.0);
    }
    std::string error;
    Record tempholder; 
    QuantumHolder(hpw).toRecord(error, tempholder);
    rec.defineRecord("halfwidth", tempholder);
    
    QuantumHolder(maxrad).toRecord(error, tempholder);
    rec.defineRecord("maxrad", tempholder);
    QuantumHolder(reffreq).toRecord(error, tempholder);
    rec.defineRecord("reffreq", tempholder);
    if(isthispb=="PB" || isthispb=="pb"){
      rec.define("isthisvp", false);
    }
    else{
      rec.define("isthisvp", true);
    }
    MeasureHolder(squintdir).toRecord(error, tempholder);
    rec.defineRecord("squintdir", tempholder);
    QuantumHolder(squintreffreq).toRecord(error, tempholder);
    rec.defineRecord("squintreffreq", tempholder);
    rec.define("dosquint", dosquint);
    QuantumHolder(paincrement).toRecord(error, tempholder);
    rec.defineRecord("paincrement", tempholder);
    rec.define("usesymmetricbeam", usesymmetricbeam);
    vplist_p.defineRecord(vplist_p.nfields(), rec); 

    return true;

  }

  bool VPManager::setpbinvpoly(const std::string& telescope,
			       const std::string& othertelescope,
			       const bool dopb, const Vector<double>& coeff,
			       const Quantity& maxrad,
			       const Quantity& reffreq,
			       const std::string& isthispb,
			       MDirection& squintdir,
			       const Quantity& squintreffreq,
			       const bool dosquint,
			       const Quantity& paincrement,
			       const bool usesymmetricbeam,
			       Record& rec) {

    rec=Record();
    rec.define("name", "IPOLY");
    rec.define("isVP", PBMathInterface::IPOLY);
    if(telescope=="OTHER"){
      rec.define("telescope", othertelescope);
    }
    else{
      rec.define("telescope", telescope);
    }
    rec.define("dopb", dopb);
    rec.define("coeff", coeff);
    std::string error;
    Record tempholder; 
    QuantumHolder(maxrad).toRecord(error, tempholder);
    rec.defineRecord("maxrad", tempholder);
    QuantumHolder(reffreq).toRecord(error, tempholder);
    rec.defineRecord("reffreq", tempholder);
    if(isthispb=="PB" || isthispb=="pb"){
      rec.define("isthisvp", false);
    }
    else{
      rec.define("isthisvp", true);
    }
    MeasureHolder(squintdir).toRecord(error, tempholder);
    rec.defineRecord("squintdir", tempholder);
    QuantumHolder(squintreffreq).toRecord(error, tempholder);
    rec.defineRecord("squintreffreq", tempholder);
    rec.define("dosquint", dosquint);
    QuantumHolder(paincrement).toRecord(error, tempholder);
    rec.defineRecord("paincrement", tempholder);
    rec.define("usesymmetricbeam", usesymmetricbeam);
    vplist_p.defineRecord(vplist_p.nfields(), rec); 

    return true;


  }

  bool VPManager::setpbnumeric(const std::string& telescope,
			       const std::string& othertelescope,
			       const bool dopb, const Vector<double>& vect,
			       const Quantity& maxrad,
			       const Quantity& reffreq,
			       const std::string& isthispb,
			       MDirection& squintdir,
			       const Quantity& squintreffreq,
			       const bool dosquint,
			       const Quantity& paincrement,
			       const bool usesymmetricbeam,
			       Record &rec) {

    rec=Record();
    rec.define("name", "NUMERIC");
    rec.define("isVP", PBMathInterface::NUMERIC);
    if(telescope=="OTHER"){
      rec.define("telescope", othertelescope);
    }
    else{
      rec.define("telescope", telescope);
    }
    rec.define("dopb", dopb);
    rec.define("vect", vect);
    std::string error;
    Record tempholder; 
    QuantumHolder(maxrad).toRecord(error, tempholder);
    rec.defineRecord("maxrad", tempholder);
    QuantumHolder(reffreq).toRecord(error, tempholder);
    rec.defineRecord("reffreq", tempholder);
    if(isthispb=="PB" || isthispb=="pb"){
      rec.define("isthisvp", false);
    }
    else{
      rec.define("isthisvp", true);
    }
    MeasureHolder(squintdir).toRecord(error, tempholder);
    rec.defineRecord("squintdir", tempholder);
    QuantumHolder(squintreffreq).toRecord(error, tempholder);
    rec.defineRecord("squintreffreq", tempholder);
    rec.define("dosquint", dosquint);
    QuantumHolder(paincrement).toRecord(error, tempholder);
    rec.defineRecord("paincrement", tempholder);
    rec.define("usesymmetricbeam", usesymmetricbeam);
    vplist_p.defineRecord(vplist_p.nfields(), rec); 

    return true;

  }

  bool VPManager::setpbimage(const std::string& tel,
			     const std::string& other,
			     const bool dopb, const std::string& realimage,
			     const std::string& imagimage,
			     Record& rec){
    rec=Record();
    rec.define("name", "IMAGE");
    rec.define("isVP", PBMathInterface::IMAGE);
    if(tel=="OTHER"){
      rec.define("telescope", other);
    }
    else{
      rec.define("telescope", tel);
    }
    rec.define("dopb", dopb);
    rec.define("realimage", realimage);
    rec.define("imagimage", imagimage);

    vplist_p.defineRecord(vplist_p.nfields(), rec); 
    
    return true;
    
  }

  bool VPManager::setpbpoly(const std::string& telescope,
			    const std::string& othertelescope,
			    const bool dopb, const Vector<double>& coeff,
			    const Quantity& maxrad,
			    const Quantity& reffreq,
			    const std::string& isthispb,
			    MDirection& squintdir,
			    const Quantity& squintreffreq, const bool dosquint,
			    const Quantity& paincrement,
			    const bool usesymmetricbeam,
			    Record &rec) {

    rec=Record();
    rec.define("name", "POLY");
    rec.define("isVP", PBMathInterface::POLY);
    if(telescope=="OTHER"){
      rec.define("telescope", othertelescope);
    }
    else{
      rec.define("telescope", telescope);
    }
    rec.define("dopb", dopb);
    rec.define("coeff", coeff);
    std::string error;
    Record tempholder; 
    QuantumHolder(maxrad).toRecord(error, tempholder);
    rec.defineRecord("maxrad", tempholder);
    QuantumHolder(reffreq).toRecord(error, tempholder);
    rec.defineRecord("reffreq", tempholder);
    if(isthispb=="PB" || isthispb=="pb"){
      rec.define("isthisvp", false);
    }
    else{
      rec.define("isthisvp", true);
    }
    MeasureHolder(squintdir).toRecord(error, tempholder);
    rec.defineRecord("squintdir", tempholder);
    QuantumHolder(squintreffreq).toRecord(error, tempholder);
    rec.defineRecord("squintreffreq", tempholder);
    rec.define("dosquint", dosquint);
    QuantumHolder(paincrement).toRecord(error, tempholder);
    rec.defineRecord("paincrement", tempholder);
    rec.define("usesymmetricbeam", usesymmetricbeam);
    vplist_p.defineRecord(vplist_p.nfields(), rec); 

    return true;


  }

} //# NAMESPACE CASACORE - END
