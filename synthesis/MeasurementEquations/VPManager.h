//# VPManager functionality sits here; 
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

#ifndef SYNTHESIS_VPMANAGER_H
#define SYNTHESIS_VPMANAGER_H

namespace casacore {
  //Forward declarations
  class Record;

  class VPManager
    {
      
    public: 
      // no need of enums here use the one from PBMathInterface
      //      enum Type{NONE, COMMONPB, AIRY, GAUSS, POLY, IPOLY, COSPOLY,
      //		NUMERIC, IMAGE, ZERNIKE, MAX=ZERNIKE};

      // Default constructor                                        
      
      VPManager();

      // Destructor
      virtual ~VPManager();
      
      bool saveastable(const std::string& tablename);

      bool summarizevps(const bool verbose);


      bool setcannedpb(const std::string& tel,
		       const std::string& other,
		       const bool dopb,
		       const std::string& commonpb,
		       const bool dosquint,
		       const Quantity& paincrement, 
		       const bool usesymmetricbeam,
		       Record& rec);

      bool setpbairy(const std::string& telescope, const std::string& othertelescope,
		     const bool dopb, const Quantity& dishdiam,
		     const Quantity& blockagediam, 
		     const Quantity& maxrad, 
		     const Quantity& reffreq, 
		     MDirection& squintdir, 
		     const Quantity& squintreffreq, const bool dosquint,
		     const Quantity& paincrement, 
		     const bool usesymmetricbeam,
		     Record& rec);

      bool setpbcospoly(const std::string& telescope, const std::string& othertelescope,
			const bool dopb, const Vector<double>& coeff,
			const Vector<double>& scale,
			const Quantity& maxrad,
			const Quantity& reffreq,
			const std::string& isthispb,
			MDirection& squintdir,
			const Quantity& squintreffreq, const bool dosquint,
			const Quantity& paincrement,
			const bool usesymmetricbeam,
			Record& rec);

      bool setpbgauss(const std::string& tel, const std::string& other, const bool dopb,
		      const Quantity& halfwidth, const Quantity maxrad, 
		      const Quantity& reffreq, const std::string& isthispb,
		      MDirection& squintdir, const Quantity& squintreffreq,
		      const bool dosquint, const Quantity& paincrement,
		      const bool usesymmetricbeam, Record& rec);

      bool setpbinvpoly(const std::string& telescope, const std::string& othertelescope,
			const bool dopb, const Vector<double>& coeff,
			const Quantity& maxrad,
			const Quantity& reffreq,
			const std::string& isthispb,
			MDirection& squintdir,
			const Quantity& squintreffreq, const bool dosquint,
			const Quantity& paincrement,
			const bool usesymmetricbeam,
			Record& rec);

      bool setpbnumeric(const std::string& telescope, const std::string& othertelescope,
			const bool dopb, const Vector<double>& vect,
			const Quantity& maxrad,
			const Quantity& reffreq,
			const std::string& isthispb,
			MDirection& squintdir,
			const Quantity& squintreffreq, const bool dosquint,
			const Quantity& paincrement,
			const bool usesymmetricbeam,
			Record &rec);

      bool setpbimage(const std::string& telescope, const std::string& othertelescope,
		      const bool dopb, const std::string& realimage,
		      const std::string& imagimage, Record& rec);

      bool setpbpoly(const std::string& telescope, const std::string& othertelescope,
		     const bool dopb, const Vector<double>& coeff,
		     const Quantity& maxrad,
		     const Quantity& reffreq,
		     const std::string& isthispb,
		     MDirection& squintdir,
		     const Quantity& squintreffreq, const bool dosquint,
		     const Quantity& paincrement,
		     const bool usesymmetricbeam,
		     Record &rec);

    private:
      Record vplist_p;


    };

} //# NAMESPACE CASACORE - END
#endif
