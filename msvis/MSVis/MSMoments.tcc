//# MSMoments.cc: generate moments from MS
//# Copyright (C) 1997,1999,2000,2001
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
//#
//# $Id$

#include <msvis/MSVis/MSMoments.h>
#include <string>
#include <casacore/ms/MSSel/MSSelection.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Utilities/Assert.h>
#include <casacore/casa/Utilities/LinearSearch.h>

#include <casacore/tables/Tables/ScalarColumn.h>
#include <casacore/tables/Tables/ArrayColumn.h>

#include <casacore/scimath/Mathematics/VectorKernel.h>
#include <casacore/coordinates/Coordinates/CoordinateUtil.h>

#include <casacore/lattices/Lattices/ArrayLattice.h>
#include <casacore/lattices/LatticeMath/LatticeApply.h>
#include <casacore/lattices/Lattices/MaskedLattice.h>
#include <casacore/lattices/Lattices/SubLattice.h>

namespace casacore { //# NAMESPACE CASACORE - BEGIN

template<class T> 
MSMoments<T>::MSMoments(MeasurementSet& ms,
                        LogIO &os,
                        bool overwriteOutput,
                        bool showProgressU)
  : MomentsBase<T>(os, overwriteOutput, showProgressU),
    ms_p(0),
    msSel_p(0),
    spwId_(-1)
{
  // set MS
  if ( setNewMS(ms) ) {
    goodParameterStatus_p = true;
  } 
  else {
    goodParameterStatus_p = false;
  }

  // CoordinateSystem
  cSys_ = CoordinateSystem() ;

  // showProgress is not implemented yet
  if ( showProgress_p ) {
    os_p << LogIO::WARN 
         << "showProgress is not implemented yet. Disabled." << LogIO::POST ;
    showProgress_p = false ;
  }
}

template<class T> 
MSMoments<T>::MSMoments(const MSMoments<T>& other)
{
  operator=(other); 
}

template<class T> 
MSMoments<T>::~MSMoments()
{
  delete ms_p ;
  if ( msSel_p != 0 ) {
    std::string name = msSel_p->tableName() ;
    delete msSel_p ;
    msSel_p = 0 ;
    Table::deleteTable( name, true ) ;
  }
}

template<class T> 
MSMoments<T>  &MSMoments<T>::operator=(const MSMoments<T> &other)
{
  if ( this != &other) {

    if ( ms_p != 0 ) 
      delete ms_p ;
    ms_p = new MeasurementSet( other.ms_p ) ;
    
    os_p = other.os_p ;
    showProgress_p = other.showProgress_p ;
    momentAxisDefault_p = other.momentAxisDefault_p ;
    kernelTypes_p = other.kernelTypes_p.copy() ;
    kernelWidths_p = other.kernelWidths_p.copy() ;
    moments_p = other.moments_p.copy() ;
    selectRange_p = other.selectRange_p.copy() ;
    peakSNR_p = other.peakSNR_p ;
    stdDeviation_p = other.stdDeviation_p ;
    yMin_p = other.yMin_p ;
    yMax_p = other.yMax_p ;
    smoothOut_p = other.smoothOut_p ;
    goodParameterStatus_p = other.goodParameterStatus_p ;
    doWindow_p = other.doWindow_p ;
    doFit_p = other.doFit_p ;
    doAuto_p = other.doAuto_p ;
    doSmooth_p = other.doSmooth_p ;
    noInclude_p = other.noInclude_p ;
    noExclude_p = other.noExclude_p ;
    fixedYLimits_p = other.fixedYLimits_p ;
    overWriteOutput_p = other.overWriteOutput_p ;
    convertToVelocity_p = other.convertToVelocity_p ;
    error_p = other.error_p ;
  }

  return *this;
}

template<class T> 
bool MSMoments<T>::setNewMS(MeasurementSet& ms)
{
  if ( !goodParameterStatus_p ) {
    os_p << LogIO::SEVERE << "Internal class status is bad" << LogIO::POST ;
    return false ;
  }

  // MSMoments class accepts FLOAT or DOUBLE data
  T *dummy = 0 ;
  DataType msType = whatType(dummy) ;
  if ( msType != TpFloat && msType != TpDouble ) {
    ostringstream oss ;
    oss << "Moments can only be evaluated from MS of type : " 
        << TpFloat << " and " << TpDouble << endl ;
    std::string tmp( oss ) ;
    os_p << LogIO::SEVERE << tmp << LogIO::POST ;
    goodParameterStatus_p = false ;
    return false ;
  }

  // check if FLOAT_DATA exists
  if ( !ms.isColumn( MSMainEnums::FLOAT_DATA ) ) {
    os_p << LogIO::SEVERE
         << "MSMoments only accepts MS with FLOAT_DATA column" << endl 
         << "Please set appropriate MS using setNewMS()" << LogIO::POST ;
    goodParameterStatus_p = false ;
    return false ;
  }

  // At least, DATA_DESC_ID must be unique 
  ScalarColumn<int> ddIdCol( ms, "DATA_DESC_ID" ) ;
  Vector<int> ddIds = ddIdCol.getColumn() ;
  if ( !allEQ( ddIds, ddIds[0] ) ) {
    os_p << LogIO::SEVERE
         << "DATA_DESC_ID must be unique in input MS." << LogIO::POST ;
    goodParameterStatus_p = false ;
    return false ;
  }

  // Select out rows with FLAG_ROW = True
  MSSelection sel ;
  sel.setTaQLExpr( "FLAG_ROW == FALSE" ) ;
  TableExprNode node = sel.toTableExprNode( &ms ) ;
  Table subtable = ms( node, node.nrow() ) ;
  if ( subtable.nrow() == 0 ) {
    os_p << LogIO::WARN << "Selected Table has no row." << LogIO::POST ;
    return false ;
  }
  if ( ms_p != 0 ) 
    delete ms_p ;
  ms_p = new MeasurementSet( subtable ) ;

  // spectral window ID
  ddIdCol.attach( *ms_p, "DATA_DESC_ID" ) ;
  dataDescId_ = ddIdCol( 0 ) ;
  ScalarColumn<int> dSpwIdCol( ms_p->dataDescription(), "SPECTRAL_WINDOW_ID" ) ;
  spwId_ = dSpwIdCol( dataDescId_ ) ;

  // Check if number of channel is not 1
  ScalarColumn<int> *numChanCol = new ROScalarColumn<int>( ms_p->spectralWindow(), "NUM_CHAN" ) ;
  if ( (*numChanCol)(spwId_) == 1 ) {
    os_p << "NUM_CHAN is 1. Nothing to do." << LogIO::POST ;
    delete numChanCol ;
    goodParameterStatus_p = false ;
    return false ;
  } 
  delete numChanCol ;
  numChanCol = 0 ;

  return true;
}

template<class T>   
bool MSMoments<T>::setSmoothMethod(const Vector<int> &smoothAxesU,
                                   const Vector<int>& kernelTypesU,
                                   const Vector< Quantum<double> > &kernelWidthsU)
{
  if ( !goodParameterStatus_p ) {
    error_p = "Internal class status is bad" ;
    return false ;
  }

  int i ;
  if ( smoothAxesU.nelements() > 0 ) {
    smoothAxes_p = smoothAxesU ;
    for ( i = 0 ; i < int(smoothAxes_p.nelements()) ; i++ ) {
      // TODO: should check max number of dimension for MS data: 
      //       3 (spec,stokes,time) or 2 (spec,stokes) or 1 (spec)
      if ( smoothAxes_p( i ) < 0 || smoothAxes_p( i ) > 3 ) { 
        error_p = "Illegal smoothing axis given" ;
        goodParameterStatus_p = false ;
        return false ;
      }
    }
    doSmooth_p = true ;
  }
  else {
    doSmooth_p = false ;
    return true ;
  }


  if ( kernelTypesU.nelements() > 0 ) {
    kernelTypes_p = kernelTypesU ;
    for ( i = 0 ; i < int(kernelTypes_p.nelements()) ; i++ ) {
      if ( kernelTypes_p( i ) < 0 || kernelTypes_p( i ) > VectorKernel::NKERNELS - 1 ) {
        error_p = "Illegal smoothing kernel types given" ;
        goodParameterStatus_p = false ;
        return false ;
      }
    }
  }
  else {
    error_p = "Smoothing kernel types were not given" ;
    goodParameterStatus_p = false ;
    return false ;
  }

  if ( smoothAxesU.nelements() != kernelTypes_p.nelements() ) {
    error_p = "Different number of smoothing axes to kernel types" ;
    goodParameterStatus_p = false ;
    return false ;
  }

  kernelWidths_p.resize( kernelTypes_p.nelements() ) ;
  int nK = kernelWidthsU.nelements() ;
  for ( i = 0 ; i < int(kernelWidths_p.nelements()) ; i++ ) {
    if ( kernelTypes_p( i ) == VectorKernel::HANNING ) {
      Quantum<double> tmp( 3.0, std::string("pix") ) ;
      kernelWidths_p( i ) = tmp ;
    }
    else if ( kernelTypes_p( i ) == VectorKernel::BOXCAR ) {
      if ( i > nK - 1 ) {
        error_p = "Not enough smoothing widths given" ;
        goodParameterStatus_p = false ;
        return false ;
      }
      else {
        kernelWidths_p( i ) = kernelWidthsU( i ) ;
      }
    }
    else if ( kernelTypes_p( i ) == VectorKernel::GAUSSIAN ) {
      if ( i > nK - 1 ) {
        error_p = "Not enough smoothing widths given" ;
        goodParameterStatus_p = false ;
        return false ;
      }
      else {
        kernelWidths_p( i ) = kernelWidthsU( i ) ;
      }
    }
    else {
      error_p = "Internal logic error" ;
      goodParameterStatus_p = false ;
      return false ;
    }
  }

  return true;
}

template<class T>
bool MSMoments<T>::createMoments(Block< MeasurementSet* >& outPt,
                                 bool doTemp,
                                 const std::string& outName )
{
  // Resize the vector of pointers for output data
  outPt.resize( moments_p.nelements() ) ;
  for ( unsigned int i = 0 ; i < outPt.nelements() ; i++ )
    outPt[i] = 0 ;

  // smoothing is not implemented yet
  if ( doSmooth_p ) {
    os_p << LogIO::WARN 
         << "Smoothing is not implemented yet. Disabled." << LogIO::POST ;
  }
    
  if ( !goodParameterStatus_p ) {
    error_p = "Internal status of class is bad. You have ignored errors" ;
    return false ;
  }

  // Find spectral axis
  const CoordinateSystem cSys = coordinates() ;
  int spectralAxis = CoordinateUtil::findSpectralAxis( cSys ) ;

  if ( momentAxis_p == momentAxisDefault_p ) {
    if ( spectralAxis == -1 ) {
      error_p = "There is no spectral axis in this data -- specify the moment axis" ;
      return false ;
    }
    momentAxis_p = spectralAxis ;

    if ( getShape()( momentAxis_p ) <= 1 ) {
      error_p = "Illegal moment axis: it has only 1 pixel" ;
      goodParameterStatus_p = false ;
      return false ;
    }

    worldMomentAxis_p = cSys.pixelAxisToWorldAxis( momentAxis_p ) ;
  }
  std::string momentAxisUnits = cSys.worldAxisUnits()( worldMomentAxis_p ) ;
  os_p << LogIO::NORMAL << "Moment axis type is " << cSys.worldAxisNames()( worldMomentAxis_p ) 
       << LogIO::POST ;

  // If the moment axis is a spectral axis, indicate we want to convert to velocity
  convertToVelocity_p = false ;
  if ( momentAxis_p == spectralAxis ) 
    convertToVelocity_p = true ;

  // Check the user's requests are allowed
  if ( !checkMethod() )
    return false ;

  // Check that input and output MS names aren't the same.
  // if there is only one output MS
  if ( moments_p.nelements() == 1 ) {
    if ( !outName.empty() && ( outName == ms_p->tableName() ) ) {
      error_p = "Input MS and output MS have same name" ;
      return false ;
    }
  }

  // Try and set some useful Booleans
  bool smoothClipMethod = false ;
  bool windowMethod = false ;
  bool fitMethod = false ;
  bool clipMethod = false ;
  bool doPlot = plotter_p.isAttached() ;

  if ( doSmooth_p && !doWindow_p ) {
    smoothClipMethod = true ;
  }
  else if ( doWindow_p ) {
    windowMethod = true ;
  }
  else if ( doFit_p ) {
    fitMethod = true ;
  }
  else {
    clipMethod = true ;
  }

  // Only smooth the image if smooth/clip method or interactive window method is 
  // selected.
  PtrHolder<MeasurementSet> pSmoothedDataHolder ;
  MeasurementSet *pSmoothedData = 0 ;
  std::string smoothName ;
  if ( doSmooth_p ) {
    if ( !smoothData( pSmoothedDataHolder, smoothName ) )
      return false ;
    pSmoothedData = pSmoothedDataHolder.ptr() ;
  }

  Vector<std::string> outFiles( moments_p.nelements(), "" ) ;

  bool goodUnits ;
  bool giveMessage = true ;

  // Prepare output files
  ArrayColumn<float> floatDataCol( *ms_p, "FLOAT_DATA" ) ;
  ColumnDesc desc = floatDataCol.columnDesc() ;
  TableRecord rec = desc.rwKeywordSet() ;
  std::string inUnit ;
  if ( rec.nfields() != 0 ) {
    if ( rec.isDefined("UNIT") )
      rec.get( rec.fieldNumber( "UNIT" ), inUnit ) ;
    else if ( rec.isDefined("QuantumUnit") )
      rec.get( rec.fieldNumber( "QuantumUnit" ), inUnit ) ;
    else
      inUnit = "K" ;
  }
  else {
    inUnit = "K" ;
  }
  Unit dataUnits = Unit( inUnit ) ;
  for ( unsigned int i = 0 ; i < moments_p.nelements() ; i++ ) {
    // Loop over desired output moments
    std::string suffix ;
    Unit momentUnits ;

    // Set moment data units and assign pointer to output moments array
    // Value of goodUnits is the same for each output moment
    goodUnits = this->setOutThings( suffix, momentUnits, dataUnits, 
                                    momentAxisUnits, moments_p( i ),
                                    convertToVelocity_p ) ;
    // create output MSs
    const std::string in = ms_p->tableName() ;
    std::string outFileName ;
    if ( outName.empty() ) {
      outFileName = in + suffix ;
    }
    else {
      if ( moments_p.nelements() == 1 )
        outFileName = outName ;
      else 
        outFileName = outName + suffix ;
    }
    if ( !overWriteOutput_p ) {
      NewFile x ;
      std::string error ;
      if ( !x.valueOK( outFileName, error ) ) {
        os_p << LogIO::NORMAL << error << LogIO::POST ;
        return false ;
      }
    }
    
    ms_p->deepCopy( outFileName, Table::New, true ) ;
    
    //os_p << LogIO::NORMAL << "Created " << outFileName << LogIO::POST ;

    // TODO: Setup output MS
    //          - SpectralWindow setting
    //          - FLOAT_DATA column description
    // update SPECTRAL_WINDOW table
    Table *tab = new Table( outFileName + "/SPECTRAL_WINDOW", Table::Update ) ;
    IPosition newShape( 1, 1 ) ;
    ArrayColumn<double> *chanFreqCol = new ArrayColumn<double>( *tab, "CHAN_FREQ" ) ;
    ArrayColumn<double> *chanWidthCol = new ArrayColumn<double>( *tab, "CHAN_WIDTH" ) ;
    ArrayColumn<double> *effBWCol = new ArrayColumn<double>( *tab, "EFFECTIVE_BW" ) ;
    ArrayColumn<double> *resCol = new ArrayColumn<double>( *tab, "RESOLUTION" ) ;
    ScalarColumn<double> *totBWCol = new ROScalarColumn<double>( *tab, "TOTAL_BANDWIDTH" ) ;
    ScalarColumn<int> *numChanCol = new ScalarColumn<int>( *tab, "NUM_CHAN" ) ;
    for ( unsigned int j = 0 ; j < tab->nrow() ; j++ ) {
      // test if row is empty
      IPosition cellShape ;
      try {
        cellShape = chanFreqCol->shape( j ) ;
      }
      catch ( AipsError x ) {
        cellShape = IPosition() ;
      }
      numChanCol->put( j, 1 ) ;
      if ( !(cellShape.empty()) ) {
        double medFreq = median( (*chanFreqCol)( j ) ) ;
        Vector<double> chanFreq( 1, medFreq ) ;
        chanFreqCol->setShape( j, newShape ) ;
        chanFreqCol->put( j, chanFreq ) ;
        Vector<double> chanWidth( 1, (*totBWCol)( j ) ) ;
        chanWidthCol->setShape( j, newShape ) ;
        chanWidthCol->put( j, chanWidth ) ;
        Vector<double> effBW( 1, (*totBWCol)( j ) ) ;
        effBWCol->setShape( j, newShape ) ;
        effBWCol->put( j, effBW ) ;
        Vector<double> resol( 1, (*totBWCol)( j ) ) ;
        resCol->setShape( j, newShape ) ;
        resCol->put( j, resol ) ;
      }
      else {
        chanFreqCol->setShape( j, newShape ) ;
        chanWidthCol->setShape( j, newShape ) ;
        effBWCol->setShape( j, newShape ) ;
        resCol->setShape( j, newShape ) ;
        Vector<double> dummy( 1, (double)j ) ;
        chanFreqCol->put( j, dummy ) ;
        chanWidthCol->put( j, dummy ) ;
        effBWCol->put( j, dummy ) ;
        resCol->put( j, dummy ) ;
      }
    }
    tab->flush() ;
    delete chanFreqCol ;
    delete chanWidthCol ;
    delete effBWCol ;
    delete totBWCol ;
    delete resCol ;
    delete numChanCol ;
    delete tab ;
    tab = 0 ;

    // update MAIN table
    tab = new Table( outFileName, Table::Update ) ;
    // replace FLOAT_DATA column
    tab->removeColumn( "FLOAT_DATA" ) ;
    ArrayColumn<float> floatDataCol( *ms_p, "FLOAT_DATA" ) ;
    ColumnDesc colDesc( floatDataCol.columnDesc() ) ;
    IPosition updateShape = floatDataCol.shape( 0 ) ;
    updateShape( 1 ) = 1 ;
    colDesc.setShape( updateShape ) ;
    colDesc.setName( "FLOAT_DATA" ) ;
    if ( goodUnits ) {
      // TODO: Set unit for MS?
      //colDesc.rwKeywordSet().define( colDesc.rwKeywordSet().fieldNumber( "UNIT" ), momentUnits.getName() ) ;
      if ( colDesc.rwKeywordSet().isDefined( "UNIT" ) )
        colDesc.rwKeywordSet().define( "UNIT", momentUnits.getName() ) ;
      else
        colDesc.rwKeywordSet().define( "QuantumUnits", momentUnits.getName() ) ;
    }
    else {
      if ( giveMessage ) {
        os_p << LogIO::NORMAL
             << "Could not determine the units of the moments MS(s) so the units " << endl ;
        os_p << "will be the same as those of the input MS. This may not be very useful." << LogIO::POST ;
        giveMessage = false ;
      }
    }
    tab->addColumn( colDesc ) ;
    tab->flush() ;
    delete tab ;
    tab = 0 ;

    outFiles[i] = outFileName ;
  }
                   
  // If the user is using the automatic, non-fitting window method, they need a 
  // good assesment of the noise, The use can input that value, but if they don't, 
  // we work it out here.
  T noise ;
  if ( stdDeviation_p <= T(0) && ( (doWindow_p && doAuto_p) || (doFit_p && !doWindow_p && doAuto_p) ) ) {
    if ( pSmoothedData ) {
      os_p << LogIO::NORMAL << "Evaluating noise level from smoothed data" << LogIO::POST ;
      if ( !whatIsTheNoise( noise, *pSmoothedData ) )
        return false ;
    }
    else {
      os_p << LogIO::NORMAL << "Evaluating noise level from input image" << LogIO::POST ;
      if ( !whatIsTheNoise( noise, *ms_p ) )
        return false ;
    }
    stdDeviation_p = noise ;
  }

  // Create Lattice from input or smoothed MS
  if ( pSmoothedData ) {
    floatDataCol.attach( *pSmoothedData, "FLOAT_DATA" ) ;
  }
  else {
    floatDataCol.attach( *ms_p, "FLOAT_DATA" ) ;
  }
  ArrayLattice<T> arrLatIn( floatDataCol.getColumn().nonDegenerate( IPosition( 2, 0, 1 ) ) ) ;
  ArrayColumn<bool> flagCol( *ms_p, "FLAG" ) ;
  Array<bool> flagArr = flagCol.getColumn() ;
  ScalarColumn<bool> flagRowCol( *ms_p, "FLAG_ROW" ) ;
  for ( unsigned int irow = 0 ; irow < flagRowCol.nrow() ; irow++ ) {
    if ( flagRowCol( irow ) ) {
      flagArr[irow].set( false ) ;
    }
    else {
      flagArr[irow].assign( !flagArr[irow] ) ;
    }
  }
  const ArrayLattice<bool> mskLatIn( flagArr.nonDegenerate( IPosition( 2, 0, 1 ) ) ) ;
  MaskedLattice<T> *mskArrIn = new SubLattice<T>( arrLatIn, false) ;
  ((SubLattice<T> *)mskArrIn)->setPixelMask( mskLatIn, false ) ;
  Block< MaskedLattice<T>* > arrLatOutPts( moments_p.nelements() ) ;
  IPosition outDataShape ;
  CoordinateSystem cSysOut = this->makeOutputCoordinates( outDataShape, 
                                                          cSys, 
                                                          mskArrIn->shape(), 
                                                          momentAxis_p, 
                                                          false ) ;
  for ( unsigned int i = 0 ; i < moments_p.nelements() ; i++ ) {
    ArrayLattice<T> tmpLattice( outDataShape ) ;
    tmpLattice.set( (T)0 ) ;
    arrLatOutPts[i] = new SubLattice<T>( tmpLattice, true ) ;
  }
  
  // Create appropriate MomentCalculator object
  //os_p << LogIO::NORMAL << "Begin computation of moments" << LogIO::POST ;
  PtrHolder< MomentCalcBase<T> > pMomentCalculatorHolder ;
  try {
    if ( clipMethod || smoothClipMethod ) {
      //os_p << "create MomentClip" << LogIO::POST ;
      pMomentCalculatorHolder.set( new MomentClip<T>( mskArrIn, *this, os_p, moments_p.nelements() ),
                                   false, false ) ;
    }
    else if ( windowMethod ) {
      //os_p << "create MomentWindow" << LogIO::POST ;
      pMomentCalculatorHolder.set( new MomentWindow<T>( mskArrIn, *this, os_p, moments_p.nelements() ),
                                   false, false ) ;
    }
    else if ( fitMethod ) {
      //os_p << "create MomentFit" << LogIO::POST ;
      pMomentCalculatorHolder.set( new MomentFit<T>( *this, os_p, moments_p.nelements() ),
                                   false, false ) ;
    }
  }
  catch ( AipsError x ) {
    delete mskArrIn ;
    mskArrIn = 0 ;
    for ( unsigned int i = 0 ; i < arrLatOutPts.nelements() ; i++ ) {
      delete arrLatOutPts[i] ;
      arrLatOutPts[i] = 0 ;
    }
    if ( msSel_p != 0 ) {
      std::string name = msSel_p->tableName() ;
      delete msSel_p ;
      msSel_p = 0 ;
      Table::deleteTable( name, true ) ;
    }
    RETHROW( x ) ;
  }

  // Iterate optimally through the data, compute the moments, fill the output MSs
  MomentCalcBase<T> *pMomentCalculator = pMomentCalculatorHolder.ptr() ;
  try {
    LatticeApply<T>::lineMultiApply( arrLatOutPts, *mskArrIn, *pMomentCalculator, momentAxis_p, NULL ) ;
  }
  catch ( AipsError x ) {
    delete mskArrIn ;
    mskArrIn = 0 ;
    for ( unsigned int i = 0 ; i < arrLatOutPts.nelements() ; i++ ) {
      delete arrLatOutPts[i] ;
      arrLatOutPts[i] = 0 ;
    }
    if ( msSel_p != 0 ) {
      std::string name = msSel_p->tableName() ;
      delete msSel_p ;
      msSel_p = 0 ;
      Table::deleteTable( name, true ) ;
    }
    RETHROW( x ) ;
  }

  // Put moment results in output MS
  try {
    ostringstream oss ;
    for ( unsigned int i = 0 ; i < arrLatOutPts.nelements() ; i++ ) {
      outPt[i] = new MeasurementSet( outFiles[i], Table::Update ) ;
      Array<T> tmpData = arrLatOutPts[i]->get() ;
      ArrayColumn<T> outDataCol( *outPt[i], "FLOAT_DATA" ) ;
      if ( ms_p->nrow() == 1 )
        outDataCol.put( 0, tmpData ) ;
      else 
        outDataCol.putColumn( tmpData ) ;
      outPt[i]->flush() ;
      delete arrLatOutPts[i] ;
      arrLatOutPts[i] = 0 ;
    }
  }
  catch ( AipsError x ) {
    delete mskArrIn ;
    mskArrIn = 0 ;
    for ( unsigned int i = 0 ; i < arrLatOutPts.nelements() ; i++ ) {
      delete arrLatOutPts[i] ;
      arrLatOutPts[i] = 0 ;
    }
    for ( unsigned int i = 0 ; i < outPt.nelements() ; i++ ) {
      if ( outPt[i] ) {
        std::string tmpname = outPt[i]->tableName() ;
        delete outPt[i] ;
        outPt[i] = 0 ;
        Table::deleteTable( tmpname, true ) ;
      }
    }
    if ( msSel_p != 0 ) {
      std::string name = msSel_p->tableName() ;
      delete msSel_p ;
      msSel_p = 0 ;
      Table::deleteTable( name, true ) ;
    }
    RETHROW( x ) ;
  }

  // Clean up
  delete mskArrIn ;
  mskArrIn = 0 ;
  if ( windowMethod || fitMethod ) {
    if ( pMomentCalculator->nFailedFits() != 0 ) {
      os_p << LogIO::NORMAL << "There were " << pMomentCalculator->nFailedFits() << " failed fits" << LogIO::POST ;
    }
  }

  if ( pSmoothedData ) {
    pSmoothedDataHolder.clear( true ) ;
    if ( smoothOut_p.empty() ) {
      Directory dir( smoothName ) ;
      dir.removeRecursive() ;
    }
  }

  return true;
}

template<class T>
CoordinateSystem MSMoments<T>::coordinates()
{
  if ( cSys_.nCoordinates() == 0 ) {
    CoordinateSystem cSys = CoordinateSystem() ;
    
    //
    // Set StokesCoordinate
    //
    // create and set Stokes coordinate
    ArrayColumn<int> corrTypeCol( ms_p->polarization(), "CORR_TYPE" ) ;
    ScalarColumn<int> polIdCol( ms_p->dataDescription(), "POLARIZATION_ID" ) ;
    int polId = polIdCol( dataDescId_ ) ;
    Vector<int> polType = corrTypeCol( polId ) ;
    StokesCoordinate polSys = StokesCoordinate( polType ) ;
    cSys.addCoordinate( polSys ) ;

    //
    // Set SpectralCoordinate
    //
    // get CHAN_FREQ and MEAS_FREQ_REF from SPECTRAL_WINDOW table
    ArrayColumn<double> chanFreqCol( ms_p->spectralWindow(), "CHAN_FREQ" ) ;
    ScalarColumn<int> measFreqRefCol( ms_p->spectralWindow(), "MEAS_FREQ_REF" ) ;
    Vector<double> chanFreq ;
    int measFreqRef ;
    chanFreqCol.get( spwId_, chanFreq, true ) ;
    measFreqRefCol.get( spwId_, measFreqRef ) ;
    
    // get REST_FREQUENCY from SOURCE table
    ScalarColumn<int> spwIdCol( ms_p->source(), "SPECTRAL_WINDOW_ID" ) ;
    ArrayColumn<double> restFreqCol( ms_p->source(), "REST_FREQUENCY" ) ;
    Vector<int> spwIds = spwIdCol.getColumn() ;
    double restFreq ;
    bool noCorrRow = true ;
    for ( unsigned int i = 0 ; i < spwIds.nelements() ; i++ ) {
      if ( spwIds( i ) == spwId_ ) {
        bool isNull = false ;
        Vector<double> rfs ;
        try {
          restFreqCol.get( i, rfs, true ) ;
        }
        catch ( AipsError e ) {
          if ( e.getMesg().find( "no array" ) != std::string::npos ) {
            isNull = true ;
          }
          else {
            RETHROW( e ) ;
          }
        }
        if ( isNull ) {
          os_p << LogIO::WARN
               << "No rest frequency is given in SOURCE table" << endl 
               << "Rest frequency set to REF_FREQUENCY" << LogIO::POST ;
          ScalarColumn<double> refFreqCol( ms_p->spectralWindow(), "REF_FREQUENCY" ) ;
          restFreq = refFreqCol( spwId_ ) ;
        }
        else {
          restFreq = rfs( i ) ;
        }
        noCorrRow = false ;
        break ;
      }
    }
    if ( noCorrRow ) {
      os_p << LogIO::WARN
           << "No corresponding row in SOURCE table for spwid " << spwId_ << endl 
           << "Rest frequency set to REF_FREQUENCY" << LogIO::POST ;
      ScalarColumn<double> refFreqCol( ms_p->spectralWindow(), "REF_FREQUENCY" ) ;
      restFreq = refFreqCol( spwId_ ) ;
    }
    
    // create and set SpectralCoordinate
    SpectralCoordinate spSys = SpectralCoordinate( MFrequency::Types(measFreqRef), 
                                                   chanFreq, restFreq ) ;
    cSys.addCoordinate( spSys ) ;

    //
    // Set time coordinate as TabularCoordinate
    //
//     ScalarColumn<Double> timeCentCol( *ms_p, "TIME_CENTROID" ) ;
//     Vector<Double> timeCentroid = timeCentCol.getColumn() ;
//     Vector<Double> tPixel( timeCentroid.nelements() ) ;
//     indgen( tPixel ) ;
//     TabularCoordinate tSys( tPixel, timeCentroid, "day", "TIME" ) ;
    //
    
    //
    // Set dummy coordinate as TabularCoordinate
    //
    if ( ms_p->nrow() != 1 ) {
      Vector<double> tPixel( ms_p->nrow() ) ;
      indgen( tPixel ) ;
      TabularCoordinate tSys( tPixel, tPixel, "sec", "DUMMY" ) ;
      cSys.addCoordinate( tSys ) ;
    }
    //
    cSys_ = cSys ;
  }

  return cSys_ ;
}

template<class T>
IPosition MSMoments<T>::getShape()
{
//   // TODO: implement method to get shape of MS
  ArrayColumn<float> dataCol( *ms_p, "FLOAT_DATA" ) ;
  unsigned int nrow = dataCol.nrow() ;
  IPosition cellShape = dataCol.shape( 0 ) ;
  IPosition colShape( 1, nrow ) ;
  cellShape.append( colShape ) ;
  return cellShape ;
}

template<class T>
bool MSMoments<T>::smoothData (PtrHolder<MeasurementSet> &pSmoothedMS,
                               std::string& smoothName)
{
  int axMax = max( smoothAxes_p ) + 1 ;
  if ( axMax > int( getShape().size() ) ) {
    error_p = "You have specified an illegal smoothing axis" ;
    return false ;
  }

  if ( smoothOut_p.empty() ) {
    File inputMSName( ms_p->tableName() ) ;
    const std::string path = inputMSName.path().dirName() + "/" ;
    Path fileName = File::newUniqueName( path, std::string("MSMoments_Smooth_") ) ;
    smoothName = fileName.absoluteName() ;
  }
  else {
    smoothName = smoothOut_p ;
  }

  // TODO: implement MS convolution



  return true;
}

template<class T>
bool MSMoments<T>::whatIsTheNoise (T& noise,
                                   MeasurementSet &ms)
{
  return true ;
}

template<class T>
bool MSMoments<T>::setMomentAxis (const int& momentAxisU)
{
   if (!goodParameterStatus_p) {
      error_p = "Internal class status is bad";
      return false;
   }

   CoordinateSystem cSys = coordinates() ;

   momentAxis_p = momentAxisU;
   if (momentAxis_p == momentAxisDefault_p) {
     momentAxis_p = CoordinateUtil::findSpectralAxis(cSys);
     if (momentAxis_p == -1) {
       error_p = "There is no spectral axis in this MS -- specify the axis";
       goodParameterStatus_p = false;
       return false;
     }
   } else {
      if (momentAxis_p < 0 || momentAxis_p > int(cSys.nCoordinates()-1)) {
         error_p = "Illegal moment axis; out of range";
         goodParameterStatus_p = false;
         return false;
      }
      if (getShape()(momentAxis_p) <= 0) {
         error_p = "Illegal moment axis; it has no pixels";
         goodParameterStatus_p = false;
         return false;
      }
      // Moment axis should be spectral axis right now
      if ( cSys.type( momentAxis_p ) != Coordinate::SPECTRAL ) {
        error_p = "Moment axis should be spectral axis." ;
        goodParameterStatus_p = false ;
        return false ;
      }
   }
   worldMomentAxis_p = cSys.pixelAxisToWorldAxis(momentAxis_p);

   return true;
}


} //# NAMESPACE CASACORE - END

