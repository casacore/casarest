//# PlotCal.h Class to plot calibration tables
//# Copyright (C) 1996-2007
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

#include <casacore/casa/aips.h>
#include <string>
#include <tableplot/TablePlot/TablePlot.h>


#ifndef CALIBRATION_PLOTCAL_H
#define CALIBRATION_PLOTCAL_H


namespace casacore { //# NAMESPACE CASACORE - BEGIN

// forward declarations:
template <class T> class Block;
class Record;
class PlotOptions;
class TPConvertTimeX;

class PlotCal
  {

// <summary> 
// PlotCal: Class to plot calibration tables.
// </summary>
// <use visibility=export>

// <reviewed reviewer="" date="" tests="" demos="">

// <prerequisite>
//   <li> <linkto class="TablePlot">TablePlot</linkto> module
// </prerequisite>
//
// <etymology>
// From "Plot" and "Calibration Table"
// </etymology>
//
// <synopsis>
// To plot calibration tables ...encapsulates knowledge of 
// different cal tables 
// </synopsis>

// <todo asof="2005/12/31">
// (i) make use of cal-iterators
// </todo>

  public:
    //Default constructor
    PlotCal();

    //Destructor 
    virtual ~PlotCal();

    //open a calibration table
    bool open(std::string tabName);

    //close...detach from tables but keep tablePlot alive
    void close();

    //Clear the plot or panel
    bool clearPlot(int panel=0);

    // Setting the plot look and feel
    bool setPlotParam(int subplot=111,
		      const bool overplot=false,
		      const std::string& iteration="",
		      const Vector<double>& plotrange=Vector<double>(0),
		      const bool& showflags=false,
		      const std::string& plotsymbol="ro",
		      const std::string& plotcolor="green",
		      const double& markersize=5.0,
		      const double& fontsize=10.0);
    
    // Select on caltable using MSSelection helpers
    bool selectCal(const std::string& antenna="",
		   const std::string& field="",
		   const std::string& spw="",
		   const std::string& time="",
		   const std::string& poln="");

    //Plot the selection and table
    bool oldplot(std::string plottype=std::string("PHASE"),
		 std::string poltype=std::string(""));

    bool plot(std::string xaxis="",std::string yaxis="");

    // Save the plot to an image file.
    bool saveFigure( const std::string& filename,
		     const int dpi,
		     const std::string& orientation,
		     const std::string& papertype,
		     const std::string& facecolor,
		     const std::string& edgecolor );
    
    // Trigger next iteration
    bool iterPlotNext();

    // stop iterations
    bool iterPlotStop( bool rmplotter );


    // mark a region
    bool markRegion(int nrows, int ncols, int panel, Vector<double>& region);

    // flag the data
    bool flagData(bool direction);

    // Print Location of data
    bool  locateData();
      
  private:

    void createCalTab(std::string& tabName);

    void getAxisTaQL(const std::string& axis,
		     std::string& taql,
		     std::string& label);
    bool doPlot();

    int multiTables(const Table& tablein,
		    Vector<Table>& tablesout,
		    Vector<std::string>& tablesoutnames,
		    Vector<int>& cdlist,
		    Block<std::string> colNames);

    void subplotToPanel(const int& subplot, int& nrows, int& ncols,
			int& panel);
    //One more function which is very matplotlib specific
    void setPlotSymbols(const std::string& plotsymbol);

    //Fill the option record into plotoption 
    void fillPlotOptions();

    // Get MS Meta data for labels and locating
    void getMetaRecord();

    Vector<int> getAntIdx(const std::string& antenna);
    Vector<int> getFieldIdx(const std::string& field);
    Vector<int> getSpwIdx(const std::string& spw,Matrix<int>& chanId);
    Vector<int> getCalDescIds(const Vector<int> selspws);
    Matrix<double> getTimeRange(const std::string& time);

    // get channel freq info for frequency labelling
    void getFreqInfo();

    // Handle BPOLY
    void virtualBPoly( Table& tabG, int& nchan);
    double getChebVal(const Vector<double>& coeff,
		      const double& xinit, const double& xfinal,
		      const double& x);

    // Handle GSPLINE
    void virtualGSpline( Table& tabG );
    double getSplineVal (double x,
			 Vector<double>& knots,
			 Vector<double>& coeff);
    // Handle K 
    bool timePlotK();
    void virtualKTab( Table& tabB, int& nAnt,
			       Vector<int>& ant1hash, Vector<int>& ant2hash );


    // Private data
    TablePlot *tp_p;

    std::string tabName_p;
    std::string msName_p;

    Table tab_p;
    Table tabSel_p;

    std::string calType_p;


    int nxPanels_p, nyPanels_p;
    bool multiPlot_p;
    bool overPlot_p;
    
    bool antSel_p, fldSel_p,spwSel_p;

    Record plotopts_p;
    PlotOptions itsPlotOptions;

    std::string plotType_p, polType_p;
    std::string xAxis_p,yAxis_p;

    // This is the one that will have a flag column
    Table virtualTab_p;
    Block<Table *> overlayTabs_p;
    Vector<std::string> plotTaQL_p;
    Vector<std::string> label_p;

    Vector<std::string> iterAxes_p;
    bool iterating_p;

    std::string title_p;
    std::string titleMain_p, titlePoln_p, titleSpw_p, titleFld_p, titleAnt_p;
    // whichPol_p determines which pol to plot
    // 0 = "R" or "X"
    // 1 = "L" or "Y"
    // 2 = "diff of phase " or "ratio of amplitude" between R and L or X and Y
    // 3 = "mean" of  "R" and "L" or "X" and "Y"  
    int whichPol_p;

    int nCalDesc_p;
    Matrix<int> tabSpws_p,chanId_p;
    Vector<double> startFreq_p;
    Vector<double> stepFreq_p;
    Vector<int> nchan_p;

    // The ResetCallBack
    casacore::TPResetCallBack *resetCallBack_p;

    // A record containing meta info for callbacks
    Record metaRec_p;

    Vector< Vector<int> > fldlist_p;

    bool noMS_p;

    Vector<int> MSstartChan_p;

  };


} //# NAMESPACE CASACORE - END

#endif
   
