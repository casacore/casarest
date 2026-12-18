//# tSpectralFit.cc -- test SpectralElement; SpectralEstimate and SpectralFit
//# Copyright (C) 2001,2002,2004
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
//# $Id: tSpectralFit.cc 21451 2014-06-10 07:48:08Z gervandiepen $

//# Includes
#include <casacore/casa/aips.h>
#include <string>
#include <casacore/casa/Arrays/MaskArrLogi.h>
#include <casacore/casa/Arrays/ArrayMath.h>
#include <casacore/casa/IO/ArrayIO.h>
#include <casacore/casa/Arrays/Vector.h>
#include <casacore/casa/BasicMath/Random.h>
#include <casacore/casa/Containers/Record.h>
#include <casacore/casa/Exceptions/Error.h>
#include <casacore/casa/Utilities/Assert.h>
#include <components/SpectralComponents/SpectralEstimate.h>
#include <components/SpectralComponents/SpectralFit.h>
#include <components/SpectralComponents/SpectralList.h>
#include <casacore/casa/iostream.h>

#include <casacore/casa/namespace.h>

int main() {
	// RecordInterface
	{
		cout << "Test RecordInterface" << endl;
		cout << "---------------------------------------------------" << endl;
		SpectralList list;
		GaussianSpectralElement gEl(1.0, 10.0, 2.0);
		PolynomialSpectralElement pEl(1);
		list.add (gEl);
		list.add(pEl);

		cout << "toRecord" << endl;
		Record rec;
		list.toRecord(rec);
		cout << "fromRecord" << endl;
		SpectralList list2;
		std::string errMsg;
		if (!list2.fromRecord(errMsg, rec)) {
			throw(AipsError(errMsg));
		}
		double tol(1.0e-6);
		AlwaysAssert(list.nelements()==list.nelements(),AipsError);
		for (unsigned int i=0; i<list.nelements(); i++) {
			AlwaysAssert (list[i]->getType()==list2[i]->getType(), AipsError);
			Vector<double> p1,p2;
			list[i]->get(p1);
			list2[i]->get(p2);
			AlwaysAssert(allNear(p1,p2,tol),AipsError);
		}
		cout << endl;
	}

	// get estimates
	{
		cout << "Test SpectralEstimate" << endl;
		cout << "---------------------------------------------------" << endl;
		const int NPAR = 9;
		const int NPTS = 100;
		unsigned int q = 2;
		int r;
		int n = NPTS;
		int np = NPAR;
		double rms = 0.5;
		double cutoff= 1.0;
		double minsig = 0.5;
		double par[NPAR];
		Vector<float> y(NPTS);
		Vector<float> xy(NPTS);

		par[0] = 5.0; par[1] = 45.0; par[2] = 1.1;
		par[3] = 4.0; par[4] = 50.0; par[5] = 1.1;
		par[6] = 6.0; par[7] = 55.0; par[8] = 1.1;
		for (int i = 0; i<n; i++) {
			y(i) = 0.0;
			xy(i) = i;
			for (int j = 0; j < np; j += 3) {
				if (par[j] != 0.0) {
					double a = par[j];
					double c = (par[j+1] - double(i));
					double s = par[j+2];
					y(i) += a * exp( -0.5 * c / s * c / s );
				};
			};
		};
		cout << "Made spectrum with components: " << endl;
		for (unsigned int i=0; i<3; i++) {
			cout << GaussianSpectralElement(
					par[3*i+0], par[3*i+1], par[3*i+2]) << endl;
		};
		{
			SpectralEstimate est(rms, cutoff, minsig);
			cout << "*** n " << n << endl;
			Vector<float> deriv(n);
			const SpectralList &slist = est.estimate(y, &deriv);
			cout << "*** y " << y << endl;
			r = slist.nelements();
			cout << "Found (using rms, cutoff, minsig, q): (" <<
					rms << ", " << cutoff << ", " << minsig << ", " << q << ") " <<
					r << " estimates" << endl;
			for (int i=0; i<r; i++) {
				cout << "Estimate " << i << ": " << *slist[i] << endl;
			};
			Vector<float> res(NPTS);
			res = y;
			cout << "*** res " << res << endl;
			slist.residual(res);
			cout << "Minimum, Maximum residuals: " << min(res) << ", " <<
					max(res) << endl;
			for (int j=0; j<r; j++) {
				for (int i = 0; i<n; i++) {
					res(i) = slist[j]->operator()(i);
				}
			}
		}
		{
			SpectralEstimate est(rms, cutoff, minsig);
			est.setWindowing(true);
			const SpectralList &slist = est.estimate(xy, y);
			r = slist.nelements();
			cout << "Window (using rms, cutoff, minsig, q): (" <<
					rms << ", " << cutoff << ", " << minsig << ", " << q << ") " <<
					r << " estimates" << endl;
			for (int i=0; i<r; i++) {
				cout << "Estimate " << i << ": " << *slist[i] << endl;
			};
		}
		{
			q = 1;
			SpectralEstimate est(rms, cutoff, minsig);
			est.setQ(q);
			const SpectralList &slist = est.estimate(xy, y);
			r = slist.nelements();
			cout << "Found (using rms, cutoff, minsig, q): (" <<
					rms << ", " << cutoff << ", " << minsig << ", " << q << ") " <<
					r << " estimates" << endl;
			for (int i=0; i<r; i++) {
				cout << "Estimate " << i << ": " << *slist[i] << endl;
			};
		}
		{
			q = 1;
			rms = cutoff = minsig = 0.0;
			SpectralEstimate est(rms, cutoff, minsig);
			est.setQ(q);
			const SpectralList &slist = est.estimate(xy, y);
			r = slist.nelements();
			cout << "Found (using rms, cutoff, minsig, q): (" <<
					rms << ", " << cutoff << ", " << minsig << ", " << q << ") " <<
					r << " estimates" << endl;
			for (int i=0; i<r; i++) {
				cout << "Estimate " << i << ": " << *slist[i] << endl;
			};
		}
		{
			q = 2;
			rms = cutoff = minsig = 0.0;
			SpectralEstimate est(rms, cutoff, minsig);
			est.setQ(q);
			const SpectralList &slist = est.estimate(xy, y);
			r = slist.nelements();
			cout << "Found (using rms, cutoff, minsig, q): (" <<
					rms << ", " << cutoff << ", " << minsig << ", " << q << ") " <<
					r << " estimates" << endl;
			for (int i=0; i<r; i++) {
				cout << "Estimate " << i << ": " << *slist[i] << endl;
			};
		}
	}

	// test fitter
	{
		// Number of components
		const unsigned int ncomp = 4;
		// Component data
		double ampl[ncomp] = { 1, 2.5, 0.5, 5 };
		double center[ncomp] = { 0.25, 0.5, 0.75, 0.3 };
		double sigma[ncomp] = { 2, 4, 8, 3 };
		MLCG genit;
		Normal noise(&genit, 0.0, 0.1);
		Vector<double> freq(1024);
		Vector<float> ffreq(1024);
		for (unsigned int i=0; i<1024; i++) {
			freq(i) = 1400 + i*10.0/1024.0;
			ffreq(i) = freq(i);
		};

		try {
			cout << "Test SpectralFit" << endl;
			cout << "---------------------------------------------------" << endl;

			GaussianSpectralElement el[ncomp] = {
					GaussianSpectralElement(ampl[0],
							center[0]*10.+1400., sigma[0]*10./1024.),
							GaussianSpectralElement(ampl[1],
									center[1]*10.+1400., sigma[1]*10./1024.),
									GaussianSpectralElement(ampl[2],
											center[2]*10.+1400., sigma[2]*10./1024.),
											GaussianSpectralElement(ampl[3],
													center[3]*10.+1400., sigma[3]*10./1024.) };

			cout << "Spectral elements: " << endl;
			for (unsigned int j=0; j<ncomp; j++) cout << el[j] << endl;
			cout << "---------------------------------------------------" << endl;

			Vector<double> dat(1024);
			Vector<float> fdat(1024);
			for (unsigned int i=0; i<1024; i++) {
				dat(i) = 0;
				for (unsigned int j=0; j<ncomp; j++) {
					dat(i) += el[j].getAmpl()*exp(-(freq(i)-el[j].getCenter())*
							(freq(i)-el[j].getCenter())*log(16.0)/
							el[j].getSigma()/
							el[j].getSigma());
				};
				dat(i) += noise();
				fdat(i) = dat(i);
			};
			cout << "Data for frequencies " << freq(300) << " - " << freq(315) <<
					endl;
			for (unsigned int i=300; i<316; i++) cout << freq(i) << ": " << dat(i) << endl;
			cout << "---------------------------------------------------" << endl;

			cout << "Specify fitter on the 4 gaussians:" << endl;
			SpectralFit fitter;
			for (unsigned int i=0; i<ncomp; i++) fitter.addFitElement(el[i]);
			for (unsigned int i=0; i<fitter.list().nelements(); i++) {
				cout << *fitter.list()[i] << endl;
			};

			cout << "---------------------------------------------------" << endl;
			cout << "Execute the fitter, can do (1:Y): " <<
					fitter.fit(dat,freq) << endl;
			cout << "The results: " << endl;
			Vector<double> tmp;
			for (unsigned int i=0; i<fitter.list().nelements(); i++) {
				cout << *fitter.list()[i];
				fitter.list()[i]->get(tmp);
				cout << "Parameters: " << tmp << endl;
				fitter.list()[i]->getError(tmp);
				cout << "Errors:     " << tmp << endl << endl;
			};
			cout << ">>>" << endl;
			cout << "Number of iterations: " << fitter.nIterations() << endl;
			cout << "<<<" << endl;
			cout << "---------------------------------------------------" << endl;

			{
				el[3].fixAmpl();
				SpectralFit fitter;
				for (unsigned int i=0; i<ncomp; i++) fitter.addFitElement(el[i]);
				for (unsigned int i=0; i<fitter.list().nelements(); i++) {
					cout << *fitter.list()[i] << endl;
				};

				cout << "---------------------------------------------------" << endl;
				cout << "Execute the fitter again with a fixed ampl, can do (1:Y): " <<
						fitter.fit(dat,freq) << endl;
				cout << "The results: " << endl;
				Vector<double> tmp;
				for (unsigned int i=0; i<fitter.list().nelements(); i++) {
					cout << *fitter.list()[i];
					fitter.list()[i]->get(tmp);
					cout << "Parameters: " << tmp << endl;
					fitter.list()[i]->getError(tmp);
					cout << "Errors:     " << tmp << endl << endl;
				};
				cout << ">>>" << endl;
				cout << "Number of iterations: " << fitter.nIterations() << endl;
				cout << "<<<" << endl;
				el[3].fixAmpl(false);
			}
			cout << "---------------------------------------------------" << endl;

			cout << "Different start values: " << endl;
			for (unsigned int i=0; i<ncomp; i++) {
				el[i].setAmpl(0.9*el[i].getAmpl());
				el[i].setSigma(0.95*el[i].getSigma());
				fitter.setFitElement(i, el[i]);
			};
			for (unsigned int i=0; i<fitter.list().nelements(); i++) {
				cout << *fitter.list()[i] << endl;
			};
			cout << "Execute the fitter, can do (1:Y): " <<
					fitter.fit(dat, freq) << endl;
			cout << "The results: " << endl;
			for (unsigned int i=0; i<fitter.list().nelements(); i++) {
				cout << *fitter.list()[i] << endl;
			};
			cout << ">>>" << endl;
			cout << "Number of iterations: " << fitter.nIterations() << endl;
			cout << "<<<" << endl;

			cout << "---------------------------------------------------" << endl;
			cout << "Differences: " << endl;
			Vector<double> xdat(1024);
			Vector<float> fxdat(1024);
			double mx(-1e6);
			double mn(1e6);
			double avg(0);
			double sg(0);
			xdat = dat;
			fitter.list().residual(xdat, freq);
			convertArray(fxdat, xdat);
			mx = max(xdat);
			mn = min(xdat);
			avg = sum(xdat);
			sg = sum(xdat*xdat);
			avg /= 1024.;
			sg = sqrt(sg/1024./1023.);
			cout << "Min difference: " << mn <<
					", max: " << mx << ", average: " << avg <<
					", sigma: " << sg << endl;
			cout << "---------------------------------------------------" << endl;

			cout << "---------------------------------------------------" << endl;
			cout << "Estimates: " << endl;
			SpectralEstimate mest(0.1, 0.5);
			mest.setQ(5);
			const SpectralList &slist = mest.estimate(fdat);
			int mr = slist.nelements();
			cout << "Found " << mr << " estimates" << endl;
			for (int i=0; i<mr; i++) {
				cout << "Estimate " << i << ": " << *slist[i] << endl;
			};
			fxdat= fdat;
			slist.residual(fxdat);
			for (int j=0; j<mr; j++) {
				slist.evaluate(fxdat);
			};

			cout << "---------------------------------------------------" << endl;
			cout << "Limited number of estimates: " << endl;
			{
				SpectralEstimate mest(0.1, 0.5, 0.0, 4);
				mest.setQ(5);
				const SpectralList &slist = mest.estimate(fdat);
				int mr = slist.nelements();
				cout << "Found " << mr << " estimates" << endl;
				for (int i=0; i<mr; i++) {
					cout << "Estimate " << i << ": " << *slist[i] << endl;
				};
				fxdat= fdat;
				slist.residual(fxdat);
				for (int j=0; j<mr; j++) {
					slist.evaluate(fxdat);
				};
			}
			cout << "---------------------------------------------------" << endl;

		} catch (AipsError x) {
			cout << x.getMesg() << endl;
			return 1;
		};
	}

	return 0;
}
