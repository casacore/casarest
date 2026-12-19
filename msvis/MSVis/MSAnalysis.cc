//# MSAnalysis.cc: MS analysis and handling tool
//# Copyright (C) 2007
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

// include
#include <msvis/MSVis/MSAnalysis.h>
#include <casacore/casa/BasicSL/String.h>
#include <string>
#include <msvis/MSVis/MSMoments.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/ms/MeasurementSets/MeasurementSet.h>
#include <casacore/ms/MSSel/MSSelection.h>
#include <casacore/ms/MeasurementSets/MSIter.h>
#include <casacore/ms/MeasurementSets/MSColumns.h>
#include <casacore/ms/MSOper/MSConcat.h>
#include <casacore/casa/Logging/LogIO.h>
#include <casacore/casa/OS/Time.h>
#include <casacore/casa/OS/File.h>
#include <casacore/casa/Containers/Block.h>
#include <casacore/tables/Tables/Table.h>
#include <casacore/tables/Tables/RefRows.h>

namespace casacore { // namespace casa begins

MSAnalysis::MSAnalysis( const MeasurementSet *inMS )
  : ms_p( 0 ),
    tableName_( "" ),
    tableIn_( "" ) 
{
  itsLog = new LogIO() ;
  init( inMS ) ;
}

MSAnalysis::~MSAnalysis() 
{
  cleanup() ;
}

//init
void MSAnalysis::init( const MeasurementSet *inMS ) 
{
  if ( tableIn_ != "" || inMS->tableName() == tableIn_ ) {
    return ;
  }

  tableIn_ = inMS->tableName() ;
  tableName_ = tableIn_ ;

  ms_p = new MeasurementSet( tableName_ ) ;
  
  if ( !(ms_p->isColumn( MSMainEnums::FLOAT_DATA )) ) {
    delete ms_p ;
    ms_p = 0 ;
    *itsLog << LogIO::SEVERE 
            << "MSAnalysis only accepts MS with FLOAT_DATA" 
            << LogIO::EXCEPTION ;
    return ;
  }
} 

// setMS
void MSAnalysis::setMS( MeasurementSet *inMS ) 
{
  if ( tableIn_ == "" ) {
    init( inMS ) ;
  }
  else if ( inMS->tableName() == tableName_ ) {
    return ;
  }
  else {
    //setMS( inMS->tableName() ) ;
    cleanup() ;
    tableName_ = inMS->tableName() ;
    ms_p = inMS ;
  }
}

void MSAnalysis::setMS( const std::string name )
{
  if ( name == tableName_ ) {
    return ;
  }

  cleanup() ;
  tableName_ = name ;
  ms_p = new MeasurementSet( tableName_, Table::Update ) ;
}

// release memory & remove temporary file
void MSAnalysis::cleanup() 
{
  if ( ms_p != 0 ) {
    delete ms_p ;
    ms_p = 0 ;
  }
  if ( tableName_ != "" && tableName_ != tableIn_ ) {
    File tableDir( tableName_ ) ;
    if ( tableDir.exists() && Table::canDeleteTable( tableName_, true ) ) {
      Table::deleteTable( tableName_, true ) ;
    }
  }
}

// moment calculation
MeasurementSet* MSAnalysis::moments( const Vector<int> &whichmoments,
                                     //const String &mask,
                                     const std::string &antenna,
                                     const std::string &field,
                                     const std::string &spw,
                                     const Vector<std::string> &method,
                                     const Vector<int> &smoothAxes,
                                     const Vector<std::string> &kernels,
                                     const Vector<Quantity> &kernelWidths,
                                     const Vector<float> &includepix,
                                     const Vector<float> &excludepix,
                                     const double peaksnr,
                                     const double stddev,
                                     const std::string &velocityType,
                                     const std::string &out,
                                     const std::string &smoothOut,
                                     //const String &pgdevice,
                                     //const Int nx,
                                     //const Int ny,
                                     //const Bool yind,
                                     const bool overwrite
                                     ) 
{
  *itsLog << LogOrigin( "MSMoments", "moments" ) ;
  unsigned int numMoments = whichmoments.nelements() ;
  Block<MeasurementSet *> moments ;
  moments.resize( numMoments ) ;
  for ( unsigned int i = 0 ; i < numMoments ; i++ )
    moments[i] = 0 ;
  Block<MeasurementSet *> msMoments ;

  try {
    // check if ms_p is not empty
    if ( ms_p == 0 ) {
      *itsLog << "No MS data set" << LogIO::EXCEPTION ;
    }

    // data selection
    selectMS( antenna, field, spw ) ;
    
    // smoothing is not implemented yet
    bool doSmooth = false ;
    if ( !smoothOut.empty() or ( smoothAxes.nelements() != 0 ) 
         or ( kernels.nelements() != 0 ) or ( kernelWidths.nelements() != 0 ) ) {
      *itsLog << LogIO::WARN << "Smoothing is not implemented yet. Disabled." << LogIO::POST ;
    }

//     if ( !pgdevice.empty() ) {
//       *itsLog << LogIO::WARN << "Making plots is not implemented yet. Disabled." << LogIO::POST ;
//     }

    // check that we can write to smoothout if specified
    if (!smoothOut.empty() and !overwrite) {
      NewFile validfile;
      std::string errmsg;
      if (!validfile.valueOK(smoothOut, errmsg)) {
        *itsLog << errmsg << LogIO::EXCEPTION;
      }
    }

    // doTemp
    bool doTemp = true ;

    //
    // loop on FIELD_ID, DATA_DESC_ID, ANTENNA1
    //
//     Block<Int> sortCol( 3 ) ;
//     sortCol[0] = MeasurementSet::ANTENNA1 ;
//     sortCol[1] = MeasurementSet::DATA_DESC_ID ;
//     sortCol[2] = MeasurementSet::FIELD_ID ;
    Block<int> sortCol( 1 ) ;
    sortCol[0] = MeasurementSet::DATA_DESC_ID ;
    MSIter iter( *ms_p, sortCol, 0.0, false ) ;
    vector<std::string> selList ;
//     *itsLog << LogIO::NORMAL 
//             << "Split MS by FIELD_ID, DATA_DESC_ID, and ANTENNA1"  
//             << LogIO::POST ;
    bool done = false ;
    unsigned int numIter = 0 ;
    for ( iter.origin() ; iter.more() ; iter++ ) {
      Block<MeasurementSet *> tmpMoments ;
      MeasurementSet tmpMS( iter.table() ) ;

      // if NUM_CHAN is 1, skip
      ArrayColumn<float> floatDataCol( tmpMS, "FLOAT_DATA" ) ;
      if ( (floatDataCol.shape( 0 ))[1] == 1 ) {
        *itsLog << "NUM_CHAN is 1. Nothing to do." << LogIO::POST ;
        continue ;
      }

      // if all FLAG_ROW is True, skip
      ScalarColumn<bool> rowFlagCol( tmpMS, "FLAG_ROW" ) ;
      if ( allEQ( rowFlagCol.getColumn(), true ) ) {
        *itsLog << "All rows are flagged. Skip." << LogIO::POST ;
        continue ;
      }
      
      // create MSMoments object 
      MSMoments<float> *momentMaker = new MSMoments<float>( tmpMS, *itsLog, true, false ) ;

      // Set which moments to output
      if (!momentMaker->setMoments(whichmoments + 1)) {
        *itsLog << momentMaker->errorMessage() << LogIO::EXCEPTION;
      }
      
      // Set moment axis
      // fixed to SpectralCoordinate axis
      const CoordinateSystem cSys = momentMaker->coordinates() ;
      int spectralAxis = CoordinateUtil::findSpectralAxis( cSys ) ;
      if ( !momentMaker->setMomentAxis( spectralAxis ) ) {
        *itsLog << momentMaker->errorMessage() << LogIO::EXCEPTION;
      }
      
      // Set moment methods
      if (method.nelements() > 0 && method(0) != "") {
        std::string tmp;
        for (unsigned int i = 0; i < method.nelements(); i++) {
          tmp += method(i) + " ";
        }
        Vector<int> intmethods = MomentsBase<float>::toMethodTypes(tmp);
        if (!momentMaker->setWinFitMethod(intmethods)) {
          *itsLog << momentMaker->errorMessage() << LogIO::EXCEPTION;
        }
      }
      
      // Set smoothing
      if (kernels.nelements() >= 1 && kernels(0) != "" && smoothAxes.size() >= 1
          && kernelWidths.nelements() >= 1 && doSmooth ) {
        std::string tmp;
        for (unsigned int i = 0; i < kernels.nelements(); i++) {
          tmp += kernels(i) + " ";
        }
        Vector<int> intkernels = VectorKernel::toKernelTypes(kernels);
        Vector<int> intaxes(smoothAxes);
        if (!momentMaker->setSmoothMethod(intaxes, intkernels, kernelWidths)) {
          *itsLog << momentMaker->errorMessage() << LogIO::EXCEPTION;
        }
      }
      
      // Set pixel include/exclude range
//       if (!momentMaker->setInExCludeRange(includepix, excludepix)) {
//         *itsLog << momentMaker->errorMessage() << LogIO::EXCEPTION;
//       }
      
      // Set SNR cutoff
      if (!momentMaker->setSnr(peaksnr, stddev)) {
        *itsLog << momentMaker->errorMessage() << LogIO::EXCEPTION;
      }
      
      // Set velocity type
      if (!velocityType.empty()) {
        MDoppler::Types velType;
        if (!MDoppler::getType(velType, velocityType)) {
          *itsLog << LogIO::WARN << "Illegal velocity type, using RADIO"
                  << LogIO::POST;
          velType = MDoppler::RADIO;
        }
        momentMaker->setVelocityType(velType);
      }
      
      // Create moments
      if (!momentMaker->createMoments(tmpMoments, doTemp, "")) {
        *itsLog << momentMaker->errorMessage() << LogIO::EXCEPTION;
      }
      delete momentMaker ;
      momentMaker = 0 ;
      unsigned int oldSize = msMoments.size() ;
      msMoments.resize( oldSize+tmpMoments.size() ) ;
      for ( unsigned int j = 0 ; j < tmpMoments.size() ; j++ ) {
        msMoments[oldSize+j] = tmpMoments[j] ;
        tmpMoments[j] = 0 ;
      }
      numIter++ ;
    } 
    // end of the MSIter loop

    if ( msMoments.nelements() == 0 ) {
      *itsLog << LogIO::WARN << "Moments not generated." << LogIO::POST ;
      return 0 ;
    }
    else if ( msMoments.size() > numMoments ) {
      *itsLog << LogIO::NORMAL << "Concatenate output MS" << LogIO::POST ;
      for ( unsigned int i = 0 ; i < numMoments ; i++ ) {
        //MSConcat msconcat( *(msMoments[i]) ) ;
        MSConcat *msconcat = 0 ;
        int idx = -1 ;
        for ( unsigned int j = 0 ; j < numIter ; j++ ) {
          if ( msMoments[i+j*numMoments] == 0 ) {
            continue ;
          }
          else if ( msconcat == 0 ) {
            msconcat = new MSConcat( *(msMoments[i]) ) ;
            idx = i + j * numMoments ;
          }
          else {
            msconcat->concatenate( *(msMoments[i+j*numMoments]) ) ;
          }
        }
        delete msconcat ;
        msconcat = 0 ;
        // output MS
        if ( idx == -1 ) {
          //*itsLog << LogIO::SEVERE << "Failed to generate moments." << LogIO::EXCEPTION ;
          throw AipsError( "Failed to generate moments." ) ;
          return 0 ;
        }
        std::string msName = msMoments[idx]->tableName() ;
        std::string suffix = msName.substr( msName.rfind( '.', msName.size()-1 ), msName.size()-1 ) ;
        std::string outTable = "" ;
        if ( out == "" ) {
          outTable = tableIn_ + suffix ;
        }
        else {
          if ( numMoments == 1 )
            outTable = out ;
          else 
            outTable = out + suffix ;
        }
        if ( !overwrite ) {
          File fOut( outTable ) ;
          if ( fOut.exists() ) {
            //*itsLog << LogIO::SEVERE << outTable << " exists." << LogIO::EXCEPTION ;
            throw AipsError( outTable + " exists." ) ;
          }
        }          
        msMoments[i]->deepCopy( outTable, Table::New, true ) ;
        addHistory( outTable, suffix.substr(1,suffix.size()-1) ) ;
        if ( i == 0 )
          moments[i] = new MeasurementSet( outTable ) ;
        *itsLog << "Created " << outTable << LogIO::POST ;
      }
    }
    else {
      for ( unsigned int i = 0 ; i < numMoments ; i++ ) {
        if ( msMoments[i] == 0 ) {
          //*itsLog << LogIO::SEVERE << "Failed to generate moments." << LogIO::EXCEPTION ;
          throw AipsError( "Failed to generate moments." ) ;
          return 0 ;
        }
        // output MS
        std::string msName = msMoments[i]->tableName() ;
        std::string suffix = msName.substr(  msName.rfind( '.', msName.size()-1 ), msName.size()-1 ) ;
        std::string outTable = "" ;
        if ( out == "" ) {
          outTable = tableIn_ + suffix ;
        }
        else {
          if ( numMoments == 1 ) 
            outTable = out ;
          else 
            outTable = out + suffix ;
        }
        if ( !overwrite ) {
          File fOut( outTable ) ;
          if ( fOut.exists() ) {
            //*itsLog << LogIO::SEVERE << outTable << " exists." << LogIO::EXCEPTION ;
            throw AipsError( outTable + " exists." ) ;
          }
        }          
        msMoments[i]->deepCopy( outTable, Table::New, true ) ;
        addHistory( outTable, suffix.substr(1,suffix.size()-1) ) ;
        if ( i == 0 ) 
          moments[i] = new MeasurementSet( outTable ) ;
        *itsLog << "Created " << outTable << LogIO::POST ;
      }
    }
  }
  catch ( AipsError e ) {
    for ( unsigned int i = 0 ; i < msMoments.size() ; i++ ) {
      if ( msMoments[i] != 0 ) {
        File f( msMoments[i]->tableName() ) ;
        if ( f.exists() && Table::canDeleteTable( msMoments[i]->tableName() ) ) 
          Table::deleteTable( msMoments[i]->tableName(), true ) ;
      }
    }
    cleanup() ;
    RETHROW( e ) ;
  }

  // clean up
  for ( unsigned int i = 0 ; i < msMoments.size() ; i++ ) {
    if ( msMoments[i] != 0 ) {
      std::string tabName = msMoments[i]->tableName() ;
      delete msMoments[i] ;
      msMoments[i] = 0 ;
      if ( Table::canDeleteTable( tabName ) ) {
        Table::deleteTable( tabName, true ) ;
      }
    }
  }
  
  return moments[0] ;
}
  
void MSAnalysis::selectMS( const std::string antenna, const std::string field, const std::string spw )
{
  // Parse antenna, field, spw
  MSSelection sel ;
  bool doAntenna = false ;
  bool doField = false ;
  bool doSpw = false ;
//   *itsLog << "antenna = " << antenna << "(" << antenna.size() 
//           << "), field = " << field << "(" << field.size() 
//           << "), spw = " << spw << "(" << spw.size() << ")" << LogIO::POST ; 
  if ( antenna.size() != 0 ) {
    doAntenna = true ;
    sel.setAntennaExpr( antenna ) ;
  }
  if ( field.size() != 0 ) {
    doField = true ;
    sel.setFieldExpr( field ) ;
  }
  if ( spw.size() != 0 ) {
    doSpw = true ;
    sel.setSpwExpr( spw ) ;
  }

  // no selection
  if ( !doAntenna && !doField && !doSpw ) 
    return ;

  // selected MS name
  ostringstream sstr ;
  sstr << tableIn_ 
       << ".select" ;
  std::string tableSel( sstr ) ;

  try {
    TableExprNode node = sel.toTableExprNode( ms_p ) ;
    //*itsLog << "ms_p->nrow() = " << ms_p->nrow() << LogIO::POST ;
    //*itsLog << "node.nrow() = " << node.nrow() << LogIO::POST ;
    Table subtable = (*ms_p)( node, node.nrow() ) ;
    //*itsLog << "subtable.nrow() = " << subtable.nrow() << LogIO::POST ; 
    subtable.deepCopy( tableSel, Table::New, true ) ;
    
    // replace ms_p and tableName
    setMS( tableSel ) ;
  }
  catch ( AipsError e ) {
    cleanup() ;
    RETHROW( e ) ;
  }
}

void MSAnalysis::addHistory( std::string tableName, std::string suffix )
{
  casacore::ToUpperCaseInPlace(suffix) ;
  Table hisTable( tableName+"/HISTORY", Table::Update ) ;
  //MSHistory history = ms.history() ;
  hisTable.addRow( 1, true ) ;
  ScalarColumn<std::string> commentCol( hisTable, "MESSAGE" ) ;
  std::string message = "FLOAT_DATA contains moment of type " + suffix ;
  commentCol.put( commentCol.nrow()-1, message ) ;
  hisTable.unlock() ;
}

}
