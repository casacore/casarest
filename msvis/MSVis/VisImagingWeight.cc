//# VisImagingWeight.cc: imaging weight calculation for a give buffer
//# Copyright (C) 2009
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
//# Correspondence concerning AIPS++ should be adressed as follows:
//#        Internet email: aips2-request@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//#
//# $Id$
#include <msvis/MSVis/VisibilityIterator.h>
#include <casacore/casa/BasicSL/String.h>
#include <string>
#include <msvis/MSVis/VisBuffer.h>
#include <msvis/MSVis/VisImagingWeight.h>
#include <casacore/casa/Quanta/MVAngle.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Arrays/Matrix.h>
#include <casacore/casa/Arrays/Vector.h>



namespace casacore { //# NAMESPACE CASACORE - BEGIN
  VisImagingWeight::VisImagingWeight() : wgtType_p("none"), doFilter_p(false) {

    }

  VisImagingWeight::VisImagingWeight(const std::string& type) : doFilter_p(false) {

        wgtType_p=type;
        casacore::ToLowerCaseInPlace(wgtType_p);
        if (wgtType_p != "natural" && wgtType_p != "radial"){

            throw(AipsError("Programmer error...wrong constructor used"));
        }
  
    }


    VisImagingWeight::VisImagingWeight(ROVisibilityIterator& vi, const std::string& rmode, const Quantity& noise,
                                       const double robust, const int nx, const int ny,
                                       const Quantity& cellx, const Quantity& celly,
                                       const int uBox, const int vBox, const bool multiField) : doFilter_p(false) {
  
        LogIO os(LogOrigin("VisSetUtil", "VisImagingWeight()", WHERE));
  
        

        const VisBuffer vb(vi);
        wgtType_p="uniform";
        // Float uscale, vscale;
        //Int uorigin, vorigin;
        Vector<double> deltas;
        uscale_p=(nx*cellx.get("rad").getValue());
        vscale_p=(ny*celly.get("rad").getValue());
        uorigin_p=nx/2;
        vorigin_p=ny/2;
        nx_p=nx;
        ny_p=ny;
        // Simply declare a big matrix
        //Matrix<Float> gwt(nx,ny);
	gwt_p.resize(1);
	multiFieldMap_p.clear();
	vi.originChunks();
	vi.origin();
	std::string mapid=casacore::ValueToString(vi.msId())+std::string("_")+casacore::ValueToString(vi.fieldId());
	multiFieldMap_p.insert(std::make_pair(mapid, 0));
        gwt_p[0].resize(nx, ny);
        gwt_p[0].set(0.0);
	
	int fields=0;
	for (vi.originChunks();vi.moreChunks();vi.nextChunk()) {
            for (vi.origin();vi.more();vi++) {
	      if(vi.newFieldId()){
		 mapid=casacore::ValueToString(vi.msId())+std::string("_")+casacore::ValueToString(vi.fieldId());
		if(multiField){
		  if(multiFieldMap_p.find(mapid) == multiFieldMap_p.end()){
		    fields+=1;
		    gwt_p.resize(fields+1);
		    gwt_p[fields].resize(nx,ny);
		    gwt_p[fields].set(0.0);
		  }
		}
		if(multiFieldMap_p.find(mapid) == multiFieldMap_p.end())
		  multiFieldMap_p.insert(std::make_pair(mapid, fields));
	      }
	    }
	}
	
        float u, v;
        Vector<double> sumwt(fields+1,0.0);
	f2_p.resize(fields+1);
	d2_p.resize(fields+1);
	int fid=0;
        for (vi.originChunks();vi.moreChunks();vi.nextChunk()) {
            for (vi.origin();vi.more();vi++) {
	      if(vi.newFieldId())
		mapid=casacore::ValueToString(vi.msId())+std::string("_")+casacore::ValueToString(vi.fieldId());
	      fid=multiFieldMap_p.at(mapid);
              int nRow=vb.nRow();
              int nChan=vb.nChannel();
              for (int row=0; row<nRow; row++) {
                for (int chn=0; chn<nChan; chn++) {
                  if(!vb.flag()(chn,row)) {
                    float f=vb.frequency()(chn)/C::c;
                    u=vb.uvw()(row)(0)*f;
                    v=vb.uvw()(row)(1)*f;
                    int ucell=int(uscale_p*u+uorigin_p);
                    int vcell=int(vscale_p*v+vorigin_p);
                    if(((ucell-uBox)>0)&&((ucell+uBox)<nx)&&((vcell-vBox)>0)&&((vcell+vBox)<ny)) {
                      for (int iv=-vBox;iv<=vBox;iv++) {
                        for (int iu=-uBox;iu<=uBox;iu++) {
                          gwt_p[fid](ucell+iu,vcell+iv)+=vb.weight()(row);
                          sumwt[fid]+=vb.weight()(row);
                        }
                      }
                    }
                    ucell=int(-uscale_p*u+uorigin_p);
                    vcell=int(-vscale_p*v+vorigin_p);
                    if(((ucell-uBox)>0)&&((ucell+uBox)<nx)&&((vcell-vBox)>0)&&((vcell+vBox)<ny)) {
                      for (int iv=-vBox;iv<=vBox;iv++) {
                        for (int iu=-uBox;iu<=uBox;iu++) {
                          gwt_p[fid](ucell+iu,vcell+iv)+=vb.weight()(row);
                          sumwt[fid]+=vb.weight()(row);
                        }
                      }
                    }
                  }
                }
              }
            }
        }
  
        // We use the approximation that all statistical weights are equal to
        // calculate the average summed weights (over visibilities, not bins!)
        // This is simply to try an ensure that the normalization of the robustness
        // parameter is similar to that of the ungridded case, but it doesn't have
        // to be exact, since any given case will require some experimentation.
  
        //Float f2, d2;
	for(fid=0; fid < int(gwt_p.nelements()); ++fid){
	  if (rmode=="norm") {
            os << "Normal robustness, robust = " << robust << LogIO::POST;
	    double sumlocwt = 0.;
	    for(int vgrid=0;vgrid<ny;vgrid++) {
	      for(int ugrid=0;ugrid<nx;ugrid++) {
		if(gwt_p[fid](ugrid, vgrid)>0.0) sumlocwt+=square(gwt_p[fid](ugrid,vgrid));
	      }
	    }
	    f2_p[fid] = square(5.0*pow(10.0,double(-robust))) / (sumlocwt / sumwt[fid]);
	    d2_p[fid] = 1.0;
	    
	  }
	  else if (rmode=="abs") {
            os << "Absolute robustness, robust = " << robust << ", noise = "
	       << noise.get("Jy").getValue() << "Jy" << LogIO::POST;
	    f2_p[fid] = square(robust);
	    d2_p[fid] = 2.0 * square(noise.get("Jy").getValue());
	    
	  }
	  else {
            f2_p[fid] = 1.0;
            d2_p[fid] = 0.0;
	  }
	}
    }

    VisImagingWeight::~VisImagingWeight(){
      for (unsigned int fid=0; fid < gwt_p.nelements(); ++fid){
	gwt_p[fid].resize();
      }
    }


  void VisImagingWeight::setFilter(const std::string& type, const Quantity& bmaj,
				   const Quantity& bmin, const Quantity& bpa)
  {

     LogIO os(LogOrigin("VisImagingWeight", "setFilter()", WHERE));

    if (type=="gaussian") {
      
      bool lambdafilt=false;
      
      if( (bmaj.getUnit().find("lambda") != std::string::npos))
	lambdafilt=true;
      if(lambdafilt){
	os << "Filtering for Gaussian of shape: " 
	   << bmaj.get("klambda").getValue() << " by " 
	   << bmin.get("klambda").getValue() << " (klambda) at p.a. "
	   << bpa.get("deg").getValue() << " (degrees)" << LogIO::POST;
	rbmaj_p=log(2.0)/square(bmaj.get("lambda").getValue());
	rbmin_p=log(2.0)/square(bmin.get("lambda").getValue());
      }
      else{
	os << "Filtering for Gaussian of shape: " 
	   << bmaj.get("arcsec").getValue() << " by " 
	   << bmin.get("arcsec").getValue() << " (arcsec) at p.a. "
	   << bpa.get("deg").getValue() << " (degrees)" << LogIO::POST;
	
	// Convert to values that we can use
	double fact = 4.0*log(2.0);
	rbmaj_p = fact*square(bmaj.get("rad").getValue());
	rbmin_p = fact*square(bmin.get("rad").getValue());
      }
      double rbpa  = MVAngle(bpa).get("rad").getValue();
      cospa_p = sin(rbpa);
      sinpa_p = cos(rbpa);
      doFilter_p=true;

    }
    else {
      os << "Unknown filtering " << type << LogIO::EXCEPTION;    
    }
  


  
  }


  bool VisImagingWeight::doFilter() const{

    return doFilter_p;
  }


  void VisImagingWeight::filter(Matrix<float>& imWeight, const Matrix<bool>& flag,
				const Matrix<double>& uvw,
				const Vector<double>& frequency, const Vector<float>& weight) const{


    int nRow=imWeight.shape()(1);
    int nChan=imWeight.shape()(0);
    for (int row=0; row<nRow; row++) {
      for (int chn=0; chn<nChan; chn++) {
	double invLambdaC=frequency(chn)/C::c;
	double u = uvw(0,row);
	double v = uvw(1,row);
	if(!flag(chn,row) && (weight(row)>0.0) ) {
	  double ru = invLambdaC*(  cospa_p * u + sinpa_p * v);
	  double rv = invLambdaC*(- sinpa_p * u + cospa_p * v);
	  double filter = exp(-rbmaj_p*square(ru) - rbmin_p*square(rv));
	  imWeight(chn,row)*=filter;
	}
	else {
	  imWeight(chn,row)=0.0;
	}
      }
    }


  }


    void VisImagingWeight::weightUniform(Matrix<float>& imWeight, const Matrix<bool>& flag, const Matrix<double>& uvw,
                                         const Vector<double>& frequency,
                                         const Vector<float>& weight, const int msId, const int fieldId) const{




      // cout << " WEIG " << nx_p << "  " << ny_p << "   " << gwt_p.shape() << endl;
      // cout << "f2 " << f2_p << " d2 " << d2_p << " uscale " << uscale_p << " vscal " << vscale_p << endl;
      // cout << "min max gwt " << min(gwt_p) << "    " << max(gwt_p) << endl; 
      std::string mapid=casacore::ValueToString(msId)+std::string("_")+casacore::ValueToString(fieldId);
      
      if(multiFieldMap_p.find(mapid) == multiFieldMap_p.end())
	throw(AipsError("Imaging weight calculation is requested for a data that was not selected"));
      
      int fid=multiFieldMap_p.at(mapid);
      int ndrop=0;
      double sumwt=0.0;
      int nRow=imWeight.shape()(1);
      int nChannel=imWeight.shape()(0);

      float u, v;
      for (int row=0; row<nRow; row++) {
	for (int chn=0; chn<nChannel; chn++) {
	  if (!flag(chn,row)) {
	    float f=frequency(chn)/C::c;
	    u=uvw(0, row)*f;
	    v=uvw(1, row)*f;
	    int ucell=int(uscale_p*u+uorigin_p);
	    int vcell=int(vscale_p*v+vorigin_p);
	    imWeight(chn,row)=weight(row);
	    if((ucell>0)&&(ucell<nx_p)&&(vcell>0)&&(vcell<ny_p)) {
	      if(gwt_p[fid](ucell,vcell)>0.0) {
		imWeight(chn,row)/=gwt_p[fid](ucell,vcell)*f2_p[fid]+d2_p[fid];
		sumwt+=imWeight(chn,row);
	      }
	    }
	    else {
	      imWeight(chn,row)=0.0;
	      ndrop++;
	    }
	  }
	  else{
	    imWeight(chn,row)=0.0;
	  }
	}
      }



    }


    void VisImagingWeight::weightNatural(Matrix<float>& imagingWeight, const Matrix<bool>& flag,
                                         const Vector<float>& weight) const{

        double sumwt=0.0;

        int nRow=imagingWeight.shape()(1);
        int nChan=imagingWeight.shape()(0);
        for (int row=0; row<nRow; row++) {
            for (int chn=0; chn<nChan; chn++) {
                if( !flag(chn,row) ) {
                    imagingWeight(chn,row)=weight(row);
                    sumwt+=imagingWeight(chn,row);
                }
                else {
                    imagingWeight(chn,row)=0.0;
                }
            }
        }


    }


    void VisImagingWeight::weightRadial(Matrix<float>& imagingWeight,
                                        const Matrix<bool>& flag,
                                        const Matrix<double>& uvw,
                                        const Vector<double>& frequency,
                                        const Vector<float>& weight) const{

        double sumwt=0.0;
        int nRow=imagingWeight.shape()(1);
        int nChan=imagingWeight.shape()(0);

        for (int row=0; row<nRow; row++) {
            for (int chn=0; chn< nChan; chn++) {
                float f=frequency(chn)/C::c;
                if( !flag(chn,row) ) {
                    imagingWeight(chn,row)=
		      f*sqrt(square(uvw(0, row))+square(uvw(1, row)))
                            *weight(row);
                    sumwt+=imagingWeight(chn,row);
                }
                else {
                    imagingWeight(chn,row)=0.0;
                }
            }
        }


    }

    VisImagingWeight& VisImagingWeight::operator=(const VisImagingWeight& other){
        if(this != &other){
            gwt_p=other.gwt_p;
            wgtType_p=other.wgtType_p;
            uscale_p=other.uscale_p;
            vscale_p=other.vscale_p;
	    f2_p.resize();
	    d2_p.resize();
            f2_p=other.f2_p;
            d2_p=other.d2_p;
            uorigin_p=other.uorigin_p;
            vorigin_p=other.vorigin_p;
            nx_p=other.nx_p;
            ny_p=other.ny_p;
	    doFilter_p=other.doFilter_p;
	    cospa_p=other.cospa_p;
	    sinpa_p=other.sinpa_p;
	    rbmaj_p=other.rbmaj_p;
	    rbmin_p=other.rbmin_p;
	    multiFieldMap_p=other.multiFieldMap_p;
        }
        return *this;
    }

    std::string VisImagingWeight::getType() const{

        return wgtType_p;

    }


}//# NAMESPACE CASACORE - END
