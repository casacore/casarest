//# ImageMetaData.cc: Meta information for Images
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
//# Correspondence concerning AIPS++ should be addressed as follows:
//#        Internet email: aips2-request@nrao.edu.
//#        Postal address: AIPS++ Project Office
//#                        National Radio Astronomy Observatory
//#                        520 Edgemont Road
//#                        Charlottesville, VA 22903-2475 USA
//#
//# $Id: ImageMetaData.cc 21130 2011-10-18 07:39:05Z gervandiepen $


#include <casacore/coordinates/Coordinates/DirectionCoordinate.h>
#include <casacore/casa/BasicSL/String.h>
#include <string>
#include <casacore/casa/aips.h>


#include <casacore/images/Images/ImageMetaData.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

    Int ImageMetaData::spectralCoordinateNumber() const {
        // don't do a hasSpectralAxis() check or you will go down an infinite recursion path
        return itsCoordinates.findCoordinate(Coordinate::SPECTRAL);
    }

    Bool ImageMetaData::hasSpectralAxis() const {
    	return itsCoordinates.hasSpectralAxis();
    } 

    Int ImageMetaData::spectralAxisNumber() const {
    	return itsCoordinates.spectralAxisNumber();
    }    

    uInt ImageMetaData::nChannels() const {
        if (! hasSpectralAxis()) {
            return 0;
        }
        return itsShape[spectralAxisNumber()];
    }

    Bool ImageMetaData::isChannelNumberValid(const uInt chan) const {
        if (! hasSpectralAxis()) {
            return False;
        }
        return (chan < nChannels());
    }

    Int ImageMetaData::polarizationCoordinateNumber() const {
        return itsCoordinates.polarizationCoordinateNumber();
    }

    Bool ImageMetaData::hasPolarizationAxis() const {
    	return itsCoordinates.hasPolarizationAxis();
    } 

    Int ImageMetaData::polarizationAxisNumber() const {
    	return itsCoordinates.polarizationAxisNumber();
    }       

    uInt ImageMetaData::nStokes() const {
        if (! hasPolarizationAxis()) {
            return 0;
        }
        return itsShape[polarizationAxisNumber()];
    }

    Int ImageMetaData::stokesPixelNumber(const std::string& stokesString) const {
    	Int pixNum = itsCoordinates.stokesPixelNumber(stokesString);
    	if (pixNum >= (Int)nStokes()) {
    		pixNum = -1;
    	}
    	return pixNum;
    }

    std::string ImageMetaData::stokesAtPixel(const uInt pixel) const {
        if (! hasPolarizationAxis() || pixel >= nStokes()) {
             return "";
        }
        return itsCoordinates.stokesAtPixel(pixel);
    }

    Bool ImageMetaData::isStokesValid(const std::string& stokesString) const {
        if (! hasPolarizationAxis()) {
            return False;
        }
        Int stokesPixNum = stokesPixelNumber(stokesString);
        return stokesPixNum >= 0 && stokesPixNum < (Int)nStokes(); 
    }

    Int ImageMetaData::directionCoordinateNumber() const {
        return itsCoordinates.directionCoordinateNumber();
    }

    Bool ImageMetaData::hasDirectionCoordinate() const {
    	return itsCoordinates.hasDirectionCoordinate();
    } 

    Vector<Int> ImageMetaData::directionAxesNumbers() const {
    	return itsCoordinates.directionAxesNumbers();
    }    

    Vector<Int> ImageMetaData::directionShape() const {
        Vector<Int> dirAxesNums = directionAxesNumbers();
        if (dirAxesNums.nelements() == 0) {
            return Vector<Int>();
        }
        Vector<Int> dirShape(2);
        dirShape[0] = itsShape[dirAxesNums[0]];
        dirShape[1] = itsShape[dirAxesNums[1]];
        return dirShape;
    }

    Bool ImageMetaData::areChannelAndStokesValid(
        std::string& message, const uInt chan, const std::string& stokesString
    ) const {
        ostringstream os;
        Bool areValid = True;
        if (! isChannelNumberValid(chan)) {
            os << "Zero-based channel number " << chan << " is too large. There are only "
                << nChannels() << " spectral channels in this image.";
            areValid = False;
        }    
        if (! isStokesValid(stokesString)) {
            if (! areValid) {
                os << " and ";
            }
            os << "Stokes parameter " << stokesString << " is not in image";
            areValid = False;
        }
        if (! areValid) {
            message = os.str();
        }    
        return areValid;
    }

    // This method was copied from ImageStatistics and modified.
    Bool ImageMetaData::getBeamArea (Quantity& beamArea) const {
    	beamArea = -1.0;
    	if (! hasDirectionCoordinate() ) {
    		return False;
    	}
    	//TODO merge ImageInfo into ImageMetaData
    	Vector<Quantum<Double> > beam = itsInfo.restoringBeam();
        std::string imageUnits = itsUnits.getName();
        casacore::ToUpperCaseInPlace(imageUnits);

        if (beam.nelements()==3 && (imageUnits.find("/BEAM") != std::string::npos)) {
            beam[0].convert("rad");
    		beam[1].convert("rad");
    		beamArea = (C::pi/(4*log(2.0))) * beam[0].getValue() * beam[1].getValue();
            beamArea.setUnit("sr");
    		return True;
    	} else {
    		return False;
    	}
    }

    Bool ImageMetaData::getDirectionPixelArea(Quantity& pixelArea) const {
    	pixelArea = -1.0;
    	if (!hasDirectionCoordinate()) {
    		return False;
    	}
    	DirectionCoordinate dCoord = itsCoordinates.directionCoordinate(directionCoordinateNumber());
    	Vector<Double> increment = dCoord.increment();
        pixelArea  = Quantity(fabs(increment[0]*increment[1]), std::string("sr"));
    	return True;
    }


} //# NAMESPACE CASACORE - END

