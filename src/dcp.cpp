/**************************************************************************

	DCP.CPP - Analysis of dynamic cone penetrometer tests.

	The contents of this file are subject to the Academic Development
	and Distribution License Version 1.0 (the "License"); you may not
	use this file except in compliance with the License.  You should
	have received a copy of the License with this file.  If you did not
	then please contact whoever distributed this file too you, since
	they may be in violation of the License, and this may affect your
	rights under the License.

	Software distributed under the License is distributed on an "AS IS"
	basis, WITHOUT WARRANTY OF ANY KIND, either express or implied. See
	the License for the specific language governing rights and
	limitations under the License.

	The Initial Developer of the Original Software is Jeremy Lea.

	Portions Copyright (C) 2006-2022 OpenPave.org.

	Contributor(s): Jeremy Lea <reg@openpave.org>.

	Purpose:
		This file contains various classes to analyse dynamic cone
		penetrometer tests.

	History:
		1997/11/12 - Created by Jeremy Lea <reg@openpave.org>
		2001/09/26 - Changed to work with the EasyDCP.xls.
			Coding improvements, so it's less likely to crash.
			Changes to algorithms to make them more correct rather
			  than just like DCP v3.0.
		 2003/07/25 - Changes and corrections from Morris de Beer.
		2026/12/07 - Removed the Windows code and gnuplot, and write
			the plots as SVG instead.
			Use the meta-analysis relationships for CBR, UCS and
			  elastic modulus.
			Made into a class in the library, without a program.

**************************************************************************/

#include "dcp.h"
#include "dcpsvg.h"
#include "list.h"
#include <cfloat>
#include <cmath>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>

namespace OP {

using namespace std;

/*
 * Elastic modulus from penetration rate.
 */
double EMod(double DN) {
	if (DN > 0) {
		return (pow(10, DCP_EMOD_A + DCP_EMOD_B*log10(DN)));
	}
	else {
		return (1E5);
	}
};

/*
 * In-situ CBR from penetration rate.
 */
double CBR(double DN) {
	return (pow(10, (log10(EMod(DN)) - DCP_CBR_A)/DCP_CBR_B));
};

/*
 * UCS from penetration rate.
 */
double UCS(double DN) {
	if (DN > 0) {
		return (pow(10, (log10(DN) - DCP_UCS_A)/DCP_UCS_B));
	}
	else {
		return (1E5);
	}
};

/*
 * The equation for the standard pavement balance curves.
 */
double SPBC(double B, double depth) {
	double D = (100*depth)/DCP_DEPTH;
	return (D*(400*B + pow(100-B,2))/(4*B*D + pow(100-B,2)));
};

/*
 * A test is drawn as two plots, which are SVG images, and these are also
 * used in a report on the test, which is an HTML page.  Nearly all of
 * each is the same for every test, so that is in templates which are
 * made by dcpsvg.py when we are built, and what follows are some helpers
 * to make the parts which change.
 */

/*
 * Format a number with a fixed number of decimal places.  This is done
 * by hand so that it does not depend on the locale, or need the whole
 * of the streams library.
 */
static string numstr(double v, int p) {
	string s;
	int i;

	if (!(fabs(v) < 1e15)) {
		return ("-");
	}
	v = round(v*pow(10.0,p));
	if (v < 0) {
		v = -v;
		s = "-";
	}
	// The digits come out backwards.
	string digits;
	for (i = 0; i < p || v > 0 || i == p; i++) {
		if (i == p && p > 0) {
			digits += '.';
		}
		digits += static_cast<char>('0' + static_cast<int>(fmod(v,10.0)));
		v = floor(v/10);
	}
	s.append(digits.rbegin(),digits.rend());
	return (s);
};

/*
 * Escape a string so that it can be used as XML text.
 */
static string xmlstr(const char * s) {
	string out;

	for (size_t i = 0; s != 0 && s[i] != '\0'; i++) {
		switch (s[i]) {
			case '&':
				out += "&amp;";
				break;
			case '<':
				out += "&lt;";
				break;
			case '>':
				out += "&gt;";
				break;
			default:
				out += s[i];
		}
	}
	return (out);
};

/*
 * Fill in one of the templates.  Each name in double braces is replaced
 * by the value of the field with that name.
 */
struct SVGField {
	const char * name;
	string value;
};

static string svgfill(const char * const * pieces, size_t np,
		const SVGField * fields, size_t n) {
	string out;
	size_t i, j, len;

	out.reserve(16384);
	for (j = 0; j < np; j++) {
		const char * s = pieces[j], * b, * e;
		while ((b = strstr(s,"{{")) != 0) {
			out.append(s,b);
			b += 2;
			if ((e = strstr(b,"}}")) == 0) {
				throw logic_error("The DCP report template is broken!");
			}
			len = static_cast<size_t>(e-b);
			for (i = 0; i < n; i++) {
				if (strlen(fields[i].name) == len
				 && strncmp(fields[i].name,b,len) == 0) {
					break;
				}
			}
			if (i == n) {
				throw logic_error("Unknown field in the DCP report template!");
			}
			out += fields[i].value;
			s = e+2;
		}
		out += s;
	}
	return (out);
};

template<size_t NP, size_t N>
static string svgfill(const char * const (& pieces)[NP],
		const SVGField (& fields)[N]) {
	return (svgfill(pieces,NP,fields,N));
};

/*
 * The path data for a line on one of the plots.  In the templates each
 * plot is DCP_SVG_PLOT square with the origin at the top left, and
 * anything outside of it is clipped.  Across the plot is either 0 to
 * 100, or three decades of DN from 0.1 mm/blow on a log scale.
 */
struct SVGPath {
	string d;
	bool log;									// Is this on the log scale?
	bool pen;									// Is the pen down?

	double px(double v) const {
		if (!log) {
			return (DCP_SVG_PLOT*v/100);
		}
		// Keep the wild values within sight of the plot.
		if (!(v > 1e-4)) {
			return (-DCP_SVG_PLOT);
		}
		if (v > 1e5) {
			return (2*DCP_SVG_PLOT);
		}
		return (DCP_SVG_PLOT*(log10(v)+1)/3);
	};
	double py(double depth) const {
		return (DCP_SVG_PLOT*depth/DCP_DEPTH);
	};
	// Draw a straight line to this point.
	void Point(double v, double depth) {
		d += (pen ? 'L' : 'M');
		d += numstr(px(v),1);
		d += ',';
		d += numstr(py(depth),1);
		pen = true;
	};
	// Step across to this value, and then down to this depth.
	void Step(double v, double depth) {
		if (!pen) {
			Point(v,depth);
		}
		else {
			d += 'H';
			d += numstr(px(v),1);
			d += 'V';
			d += numstr(py(depth),1);
		}
	};
	// Lift the pen.
	void Break() {
		pen = false;
	};

	explicit SVGPath(bool l)
	  : log(l), pen(false) {
	};
};

// Quick forward declare...
struct dcp_point;
struct dcp_layer;
struct dcp_layerlist;
struct dcp_test;

/*
 * A structure to hold a linked list of DCP measurements.  A DCP
 * measurement is defined as a single reading of the penetration
 * after some number of blows.  These are members of a doublely
 * linked list, which is owned by a dcp_test.
 */
struct dcp_point : public listelement_o<dcp_test,dcp_point> {
	// List management stuff.
	using listelement_o<dcp_test,dcp_point>::owner;
	using listelement_o<dcp_test,dcp_point>::prev;
	using listelement_o<dcp_test,dcp_point>::next;

	// Raw data.
	double blows;								// The number of blows.
	double depth;								// The penetration depth.
	enum type {measured, faked, extrapolated} source;
													// How was the data measured.

	// How much effot did we put in?
	// XXX: Should check for two blows the same?
	double effort() {
		return (prev == 0 ? 0.0 : blows - prev->blows);
	};
	// Penetration during the last effort.
	double penetration() {
		return (prev == 0 ? 0.0 : depth - prev->depth);
	};
	// DN is the penetration rate since the last measurement.
	double DN() {
		return (prev == 0 ? 0.0 : penetration()/effort());
	};
	// DSN is the percentage of DSN800.
	double DSN();								// Only after declaring DSN800.
	// The normalised DSN.
	double nDSN();								// Only after declaring B.


	// Construct a point in the list after p.
	dcp_point(dcp_test * o, dcp_point * p, double b, double d, type s);
};

/*
 * A structure to hold a pavement layer, as interpreted by the DCP.
 * Each layer is part of a doublely linked list of pavement layers
 * which extend  down to DCP_DEPTH.
 */
struct dcp_layer : public listelement_o<dcp_layerlist,dcp_layer> {
	// List management stuff.
	using listelement_o<dcp_layerlist,dcp_layer>::owner;
	using listelement_o<dcp_layerlist,dcp_layer>::prev;
	using listelement_o<dcp_layerlist,dcp_layer>::next;

	// Raw data.
	double bottom;								// The depth at the bottom of the layer.
	enum type {model, standard, redefined, faked, stopped} source;
													// How did we come by this layer.

	// Calculated values.
	double lamba;								// The mean log10 penetration rate.
	double zeta;								// The standard deviation of log10(DN).
	int points;									// Number of spanning measurements.

	// The top of the layer.
	double top() {
		return (prev == 0 ? 0.0 : prev->bottom);
	};
	// The thickness of the layer.
	double thickness() {
		return (bottom - top());
	};
	// The mean of DN.  The moments are those of a log-normal distribution
	// in natural logs, so the variance of log10(DN) is scaled by ln(10).
	double mean() {
		return (pow(10,lamba+M_LN10*zeta*zeta/2));
	};
	// The stdddev of DN.
	double stddev() {
		return (mean()*sqrt(pow(10,M_LN10*zeta*zeta)-1));
	};
	// A deviation from DN.
	double range(double r) {
		return pow(10,lamba+r*zeta);
	};
	// Normalised deviation of a point from this layer.
	double z(double DN) {
		// XXX: this only works because we always make
		// two calls with the same DN.
		if (DN <= 0.0) {
			return (fabs(DN-mean()));
		}
		else {
			/*return (fabs((log10(DN)-lamba)/zeta));*/
			return (fabs(log10(DN)-lamba));
		}
	};
	// The student-t statistic between this layer and the prev.
	double t() {
		double N1 = prev->points;
		double N2 = points;
		double s1 = pow(prev->zeta,2);
		double s2 = pow(zeta,2);
		double d = fabs(prev->lamba - lamba);
		double n = (N1+N2-2)*N1*N2;
		double v = (N1+N2)*(N1*s1+N2*s2);
		// Layers with the same DN, or without enough points to tell
		// them apart, are as close as can be.
		if (d == 0.0 || n <= 0.0) {
			return (0.0);
		}
		// Layers with no variation and different DNs are as far apart
		// as can be, but are still closer than an infinite limit.
		if (v <= 0.0) {
			return (DBL_MAX);
		}
		return (d*sqrt(n/v));
	};
	// Nudge the layer bottom to better match the data.
	void Nudge();
	
	void Calculate(); 					  	// Do the deed.
	// A row for the table.
	string HTMLRow(char category);

	// Construct a layer in the list after p.
	dcp_layer(dcp_layerlist * o, dcp_layer * p, double b, type s);
};

/*
 * A container for pavement layers.  This does most of the work for
 * the dcp_layer.
 */
struct dcp_layerlist : public list_owned<dcp_layerlist,dcp_layer> {
	// List management stuff.
	using list_owned<dcp_layerlist,dcp_layer>::first;
	dcp_test * test;							// The test which we are for.

	// Count the number of layers
	int Layers();
	// Make up some redefined layers.
	void LoadRedefined();
	// Inserts a pavement layer.
	dcp_layer * AddLayer(double b, dcp_layer::type s);
	// Removes a pavement layer.
	dcp_layer * RemoveLayer(double b);
	// Find the closest (statistically speaking) layers.
	dcp_layer * Closest(double t_lim);

	void Calculate();                   // Hot digity.
	void Consolidate();                 // Get rid of thin layers.
	// The rows of a table of the layers.
	string HTMLRows(char category);
	// AvgDN vs depth for plotting.
	string SVGDN();

	dcp_layerlist(dcp_test * o);
};

/*
 * A container for a list of DCP measurements.  Most of the analysis
 * is based around this list.
 */
struct dcp_test : public list_owned<dcp_test,dcp_point> {
	// List management stuff.
	using list_owned<dcp_test,dcp_point>::first;
	dcp_point * data;							// Normally refers to the last item.

	// Raw Data.
	double zero;								// The reading at the surface.
	double step;								// The blows per measurement.
	dcp_layerlist * standard;				// The standard layers.
	dcp_layerlist * redefined;				// The redefined layers.
	dcp_layerlist * design;					// The layers of the catalogue.

	// Calculated data.
	double DSN800;                      // The No. of blows to DCP_DEPTH
	double B, A, sA;							// The SPBC parameters.

	// Adds a reading to the end of the list.
	void Reading(double blows, double reading);
	// Makes sure that the readings get to DCP_DEPTH.
	void Finish();
	// Adds a set of faked measurements, pretending to be a layer.
	void InsertLayer(double strength);
	// Extrapolates blows for a given depth.
	double ExtrapolatePoint(double depth);
	// Inserts the extrapolated blows as a faked measurement.
	double InsertExtrapolatedPoint(double depth);
	// Calculations for the standard pavement balance curve (B).
	void CalcSPBC();
	void FitSPBC();

	void Calculate();							// Does the calculations
	// The lines on the plots, as SVG path data.
	string SVGDN();
	string SVGBlows();
	string SVGDSN();
	string SVGSPBC();
	// The plots, which have their own style unless they are for the
	// report.
	string SVGBalance(bool style);
	string SVGStrength(const DCPreport & info, bool style);
	// The report on the test.
	string HTML(const DCPreport & info);

	dcp_test();
	~dcp_test();
};

/*
 *  Constructor for a measurement, insterted in the list after p.
 */
dcp_point::dcp_point(dcp_test * o, dcp_point * p, double b, double d, type s)
  : listelement_o<dcp_test,dcp_point>(o,p) {
	blows = b, depth = d;
	source = s;
};

/*
 * DSN is the percentage of the total number of blows to 800 mm.
 */
double inline dcp_point::DSN() {
	return (owner->DSN800 <= 0.0 ? 0.0 : 100*blows/owner->DSN800);
};

/*
 * The normalised DSN is the deviation from the SPBC.
 */
double inline dcp_point::nDSN() {
	return (DSN() - SPBC(owner->B,depth));
};

/*
 * Simple constructor for a layer.
 */
dcp_layer::dcp_layer(dcp_layerlist * o, dcp_layer * p, double b, dcp_layer::type s)
  : listelement_o<dcp_layerlist,dcp_layer>(o,p) {
	bottom = b;
	lamba = zeta = 0.0;
	points = 0;
	source = s;
};

/*
 * Nudge the bottom of the layer up or down, depending on the point
 * which defines the interface.
 */
void dcp_layer::Nudge() {
	dcp_point * point;
	double z1, z2;

	if (next != 0) {
		owner->test->ExtrapolatePoint(bottom);
		point = owner->test->data;
		while (point->prev != 0 && point->source == dcp_point::extrapolated) {
			point = point->prev;
		}
		z1 = fabs(z(point->DN())), z2 = fabs(next->z(point->DN()));
		if (z2 < z1 && point->prev != 0 && point->prev->depth > top()) {
			// Nudging up.
			while (z2 < z1 && point->prev != 0 && point->prev->depth > top()) {
				point = point->prev;
				bottom = point->depth;
				Calculate();
				next->Calculate();
				z1 = fabs(z(point->DN())), z2 = fabs(next->z(point->DN()));
			}
		}	
		else if (point->next != 0 && point->next->depth < next->bottom) {
			// Try to go down.
			point = point->next;
			z1 = fabs(z(point->DN())), z2 = fabs(next->z(point->DN()));
			if (z2 > z1 && point->next != 0 && point->next->depth < next->bottom) {
				// Nudging down.
				point = point->next;
				while (z2 > z1 && point->next != 0 && point->next->depth < next->bottom) {
					bottom = point->prev->depth;
					Calculate();
					next->Calculate();
					z1 = fabs(z(point->DN())), z2 = fabs(next->z(point->DN()));
					point = point->next;
				}
			}	
		}
	}
};

/*
 * Perform all of the calculations for a layer.
 */
void dcp_layer::Calculate() {
	dcp_point * point;
	double SumwDN, SqrwDN;

	// We should never call calculate for one of the global layer lists.
	if (owner->test == 0 || owner->test->first == 0) {
		throw runtime_error("Attempting to calculate a layer not attached to a DCP test");
	}
	// Figure out how many points we have.
	SumwDN = 0.0;
	points = 0;
	// A simple way to get a good starting data pointer.
	owner->test->ExtrapolatePoint(top());
	point = owner->test->data;
	while (point != 0 && point->depth <= top()) {
		point = point->next;
	}
	while (point != 0 && point->depth < bottom) {
		// Clean up a bit.  These are leftover points,
		// which we don't need.
		if (point->source == dcp_point::extrapolated) {
			point = point->prev;
			delete point->next;
		}
		else {
			if (point->penetration() > 0.0) {
				SumwDN += point->penetration()*log10(point->DN());
			}
			points++;
		}
		point = point->next;
	}
	// We should never run off the bottom.
	if (point == 0) {
		throw runtime_error("Attempting to calculate a layer not spanned by measurements");
	}
	// If the depth is greater than the bottom, extrapolate.
	if (point->depth > bottom) {
		owner->test->InsertExtrapolatedPoint(bottom);
		point = point->prev;
	}
	if (point->penetration() > 0.0) {
		SumwDN += point->penetration()*log10(point->DN());
	}
	points++;
	lamba = SumwDN/thickness();
	// Set the test's temp pointer to a nice value for the next layer.
	owner->test->data = point;

	// Now that we have avgDN, do the squared calcs.
	// XXX: Work out if we can do this in one loop.
	SqrwDN = 0.0;
	while (point->prev != 0 && point->depth > top()) {
		if (point->penetration() > 0.0) {
			SqrwDN += point->penetration()*pow(log10(point->DN()) - lamba,2);
		}
		point = point->prev;
	}
	zeta = sqrt(SqrwDN/thickness());
};

/*
 * A cell in a layer table.
 */
static string htmlcell(const string & s) {
	return ("<td>" + s + "</td>");
};

/*
 * A range of values for the layer table, where we give up above some
 * limit.
 */
static string rangestr(double lower, double upper, double limit, const char * over) {
	string s = numstr(lower,0) + "&#8211;";

	if (upper >= limit) {
		s += over;
	}
	else {
		s += numstr(upper,0);
	}
	return (s);
};

/*
 * A row of the layer table.
 */
string dcp_layer::HTMLRow(char category) {
	double upper, lower;

	// Work out the normal values for 5%, 10% or 20%.
	// These look backwards since upper for all the
	// strengths, is lowest DN.
	switch (category) {
		case 'A':
			upper = range(-1.6449);
			lower = range(+1.6449);
			break;
		case 'B':
			upper = range(-1.2816);
			lower = range(+1.2816);
			break;
		case 'C':
			upper = range(-0.8416);
			lower = range(+0.8416);
			break;
		default:
			upper = lower = 0.0;
	}
	return ("<tr>"
		+ htmlcell(numstr(top(),0) + "&#8211;" + numstr(bottom,0))
		+ htmlcell(numstr(mean(),2))
		+ htmlcell(numstr(stddev(),2))
		+ htmlcell(numstr(CBR(mean()),0))
		+ htmlcell(rangestr(CBR(lower),CBR(upper),999.5,"&gt;1000"))
		+ htmlcell(numstr(UCS(mean()),0))
		+ htmlcell(rangestr(UCS(lower),UCS(upper),99999.5,"&gt;1E5"))
		+ htmlcell(numstr(EMod(mean()),0))
		+ htmlcell(rangestr(EMod(lower),EMod(upper),99999.5,"&gt;1E5"))
		+ "</tr>\n");
};

/*
 * Simple constructor.
 */
dcp_layerlist::dcp_layerlist(dcp_test * o) {
	test = o;
};

/*
 * Count the number of layers.
 */
int dcp_layerlist::Layers() {
	int layers;
	dcp_layer * temp;

	layers = 0;
	for (temp = first; temp != 0; temp = temp->next) {
		layers++;
	}
	return (layers);
};

/*
 * Make a first cut at finding redefined layers.  These are massaged
 * later into a real layer list.
 */
void dcp_layerlist::LoadRedefined() {
#if defined(CLASSIC_DCP)
	dcp_point * point;
	double tD1, tA1, tA2, td1, dS1, tD, tA, td, dS, I;

	// The following tries to find layers by looking for changes in
	// slope in the normalised curve.  It is adapted from the algorithm
	// used in DCP v3.0, which only looked at 8 mm increments.
	//
	// It works by calculating the slope of the normalised curve.
	// Whenever the sign of the slope changes then we add a layer.
	//
	// Special processing for faked layers has to be done, since
	// these shouldn't be included in normal layers.
	//
	// Set up the slope variables.
	point = test->first->next;
	tD1 = (point->depth + point->prev->depth)/2;
	td1 = point->penetration();
	tA1 = point->prev->nDSN();
	tA2 = point->nDSN();
	if (td1 > 0) {
		dS1 = (tA2-tA1)/td1;
	}
	else {
		dS1 = 0.0;
	}
	for (point = point->next; point->depth < DCP_DEPTH; point = point->next) {
		if (point->source == dcp_point::faked) {
			// work back to the last measured point.
			while (point->prev->source != dcp_point::measured) {
				point = point->prev;
			}
			// we stopped at this depth to drill through a layer.
			AddLayer(point->prev->depth, dcp_layer::stopped);
			while (point->depth < DCP_DEPTH && point->source != dcp_point::measured) {
				point = point->next;
			}
			// Make sure we aren't the last point.
			if (point->depth == DCP_DEPTH)  {
				point = point->prev;
			}
			else {
				// Work back to the last fake point.
				while (point->prev->source != dcp_point::faked) {
					point = point->prev;
				}
				// We started measuring again at this depth.
				// Reset our slope varaibles.
				AddLayer(point->prev->depth, dcp_layer::faked);
				tD1 = (point->depth + point->prev->depth)/2;
				td1 = point->penetration();
				tA1 = point->prev->nDSN();
				tA2 = point->nDSN();
				if (td1 > 0) {
					dS1 = (tA2-tA1)/td1;
				}
			}
		}
		else {
			tD = (point->depth + point->prev->depth)/2;
			td = point->penetration();
			tA = point->nDSN();
			dS = dS1;
			if (td1 > 0.0 && td > 0.0) {
				dS = (tA-tA2)/td;
				I =(tD*dS1 - tD1*dS)/(dS1-dS);
				if (I > tD1 && I < tD) {
					// We changed slope, so add a layer.
					AddLayer(I, dcp_layer::redefined);
				}
			}
			tA1 = tA2, tA2 = tA, dS1 = dS, tD1=tD, td1 = td;
		}
	}
	// Add the last layer.  Use the previous point, since the
	// one at 800 mm is normally extrapolated.
	if (point->prev->source == dcp_point::faked) {
		AddLayer(DCP_DEPTH, dcp_layer::faked);
	}
	else {
		AddLayer(DCP_DEPTH, dcp_layer::stopped);
	}
#else
	dcp_point * point;
	int points;
	double top;

	// This a quick and dirty version, which just blocks things into
	// 20 mm chunks, and lets the rest of the code sort them out.
	// However, our special processing for faked layers still has to
	// be done, since these shouldn't be included in normal layers.
	points = 0;
	point = test->first;
	top = point->depth;
	for (point = point->next; point->depth < DCP_DEPTH; point = point->next) {
		if (point->source == dcp_point::extrapolated) {
			point = point->prev;
			delete point->next;
		}
		else if (point->source == dcp_point::faked) {
			// we stopped at this depth to drill through a layer.
			AddLayer(point->prev->depth, dcp_layer::stopped);
			while (point->next != 0 && point->next->source == dcp_point::faked) {
				point = point->next;
			}
			if (point->next == 0 || point->next->depth >= DCP_DEPTH) {
				break;
			}
			AddLayer(point->depth, dcp_layer::faked);
			points = 0;
			top = point->depth;
		}
		else {
			points++;
			if (points > 4 && (point->depth-top) > 20.0) {
				AddLayer(point->depth, dcp_layer::redefined);
				points = 0;
				top = point->depth;
			}
		}
	}
	// Add the last layer.
	if (point->prev->source == dcp_point::faked) {
		AddLayer(DCP_DEPTH, dcp_layer::faked);
	}
	else {
		AddLayer(DCP_DEPTH, dcp_layer::stopped);
	}
#endif
};

/*
 * Convienience function to add a new layer into the list.
 */
dcp_layer * dcp_layerlist::AddLayer(double b, dcp_layer::type s) {
	dcp_layer * temp;

	if (first == 0) {
		temp = new dcp_layer(this, 0, b, s);
	}
	else {
		temp = first;
		while (temp->next != 0 && b > temp->bottom) {
			temp = temp->next;
		}
		if (b != temp->bottom) {
			temp = new dcp_layer(this, temp, b, s);
		}
		else {
			temp->source = s;
		}
	}
	return (temp);
};

/*
 * Convienience function to remove a layer from the list.
 */
dcp_layer * dcp_layerlist::RemoveLayer(double b) {
	dcp_layer * temp;

	if (first == 0) {
		throw runtime_error("Attempt to remove layer from empty list");
	}
	temp = first;
	while (temp != 0 && b > temp->bottom) {
		temp = temp->next;
	}
	if (temp == 0 || temp->next == 0 || temp->bottom >= DCP_DEPTH) {
		throw runtime_error("Attempting to remove last layer");
	}
	// Try to make the source type good.
	if (temp->source != dcp_layer::faked && temp->next->source == dcp_layer::faked) {
		temp->next->source = dcp_layer::redefined;
	}
	dcp_layer * below = temp->next;
	delete temp;
	temp = below;
	temp->Calculate();
	return (temp);
};

/*
 * Use the equations for a student-t distribution to find which
 * two layers in the set have the closest slope.  Return a pointer
 * to the second, but top() should be used when removing layers.
 */
dcp_layer * dcp_layerlist::Closest(double t_lim) {
	double t, tt;
	dcp_layer * temp, * close;

	t = t_lim;
	close = 0;
	for (temp = first->next; temp != 0; temp = temp->next) {
		tt = temp->t();
		if (temp->prev->source == dcp_layer::faked ||
								temp->source == dcp_layer::faked) {
			// Penalize matching of fake layers.
			if (tt < (t/2)) {
				close = temp, t = tt;
			}
		}
		else {
			if (tt < t) {
				close = temp, t = tt;
			}
		}
	}
	return (close);
};

/*
 * Rip through the layers, calculating them.
 */
void dcp_layerlist::Calculate() {
	dcp_layer * temp;

	for (temp = first; temp != 0; temp = temp->next) {
		temp->Calculate();
	}
};

/*
 * A simple function to remove all layers less than 15 mm
 * in thickness or with less than three points.
 */
void dcp_layerlist::Consolidate() {
	dcp_layer * temp;

	temp = first;
	while (temp != 0 && temp->next != 0) {
		// Merge faked layers.  This deletes temp and gives us the layer
		// below, which we look at again in case the next is also faked.
		if (temp->source == dcp_layer::faked &&
							temp->next->source == dcp_layer::faked) {
			temp = RemoveLayer(temp->bottom);
			continue;
		}
		temp->Nudge();
		if (temp->thickness() < 15.0 || temp->points < 3) {
			// decide which side to merge with.
			if (temp->prev == 0) {
				temp = RemoveLayer(temp->bottom);
			}
			else if (temp->next->source == dcp_layer::faked) {
				temp = RemoveLayer(temp->top());
			}
			else if (temp->prev->source == dcp_layer::faked) {
				temp = RemoveLayer(temp->bottom);
			}
			else {
				if (temp->prev->z(temp->mean()) < temp->next->z(temp->mean())) {
					temp = RemoveLayer(temp->top());
				}
				else {
					temp = RemoveLayer(temp->bottom);
				}
			}
		}
		temp = temp->next;
	}
};

/*
 * The rows of a table of layer properties.
 */
string dcp_layerlist::HTMLRows(char category) {
	dcp_layer * temp;
	string s;

	for (temp = first; temp != 0; temp = temp->next) {
		s += temp->HTMLRow(category);
	}
	return (s);
};

/*
 * Draw the avgDN vs depth, as steps.
 */
string dcp_layerlist::SVGDN() {
	dcp_layer * temp;
	SVGPath path(true);

	for (temp = first; temp != 0; temp = temp->next) {
		path.Step(temp->mean(),temp->top());
		path.Step(temp->mean(),temp->bottom);
	}
	return (path.d);
};

/*
 * Basic constructor for a list of measurements.
 */
dcp_test::dcp_test() {
	data = 0;

	zero = 0.0;
	step = 5.0;									// Until we are told otherwise.
	standard = redefined = design = 0;
	standard = new dcp_layerlist(this);
	redefined = new dcp_layerlist(this);
	design = new dcp_layerlist(this);

	DSN800 = 0.0;
	B = -101;									// -101 is a magic value, since 0 is valid.
	A = 0.0;
	sA = 0.0;
};

/*
 * Basic destructor for a list of measurements.
 */
dcp_test::~dcp_test() {
	data = 0;
	if (standard != 0) {
		delete standard;
	}
	if (redefined != 0) {
		delete redefined;
	}
	if (design != 0) {
		delete design;
	}
};

/*
 * Add a reading to the end of the list.  The first reading is the zero
 * for the rest.  A negative number of blows implies that the DCP had to
 * be restarted at this reading, so we add points to fake a layer of the
 * given strength down to it.
 */
void dcp_test::Reading(double blows, double reading) {
	if (!isfinite(blows) || !isfinite(reading)) {
		throw invalid_argument("The DCP readings must be numbers!");
	}
	if (first == 0) {
		zero = reading;
		data = new dcp_point(this, 0, 0.0, 0.0, dcp_point::faked);
		return;
	}
	reading -= zero;
	if (reading < data->depth) {
		throw invalid_argument("Let's not have the DCP go upwards!");
	}
	if (blows > 0.0) {
		step = blows;
		data = new dcp_point(this, data,
				data->blows+blows, reading, dcp_point::measured);
	}
	else if (blows < 0.0) {
		data = new dcp_point(this, data,
				data->blows+step, reading, dcp_point::faked);
		InsertLayer(-blows);
	}
	else {
		throw invalid_argument("We need to know how many times you hit it!");
	}
};

/*
 * Extrapolate until we reach DCP_DEPTH, using the last penetration rate.
 */
void dcp_test::Finish() {
	double fake;

	if (first == 0 || first->next == 0) {
		throw invalid_argument("There are no DCP readings!");
	}
	while (data->next != 0) {
		data = data->next;
	}
	if (data->depth < DCP_DEPTH) {
		fake = data->DN();
		if (fake <= 0.0) {
			throw invalid_argument("We can't extrapolate to infinity!");
		}
		data = new dcp_point(this, data,
				data->blows+step, DCP_DEPTH, dcp_point::faked);
		InsertLayer(fake);
	}
};

/*
 * Inserts a layer of strength before the last item in the list.
 */
void dcp_test::InsertLayer(double strength) {
	double depth;

	if (first == 0) {
		throw runtime_error("Something went wrong trying to insert a layer");
	}
	if (data == 0) {
		data = first;
	}
	while (data->next != 0) {
		data = data->next;
	}
	if (data->source != dcp_point::faked) {
		throw runtime_error("Something went wrong trying to insert a layer");
	}

	// Calculate the faked blow count.
	data->blows = data->prev->blows + data->penetration()/strength;
	// Loop through adding faked measurements.
	depth = data->depth;
	while ((depth -= strength*step) > data->prev->depth) {
		data = new dcp_point(this, data->prev,
					data->blows-step, depth, dcp_point::faked);
	}
	// Restore our data pointer back to the last reading.
	while (data->next != 0) {
		data = data->next;
	}
};

/*
 * Extrapolates the number of blows to the given depth, and convenietly
 * leaves data pointing to the measurement at or before that depth.
 */
double dcp_test::ExtrapolatePoint(double depth) {
	if (first == 0 || first->next == 0) {
		throw runtime_error("Something went wrong trying to extrapolate a point");
	}
	// A simple optimization to get a good starting data pointer.
	if (data == 0) {
		data = first;
	}
	if (data->depth >= depth && data->prev != 0) {
		data = data->prev;
	}
	if (data->depth >= depth) {
		data = first;
	}
	while (data->next != 0 && data->depth < depth) {
		data = data->next;
	}

	if (data->depth == depth) {
		return (data->blows);
	}
	else {
		data = data->prev;
		return (data->blows + (depth - data->depth)/data->next->DN());
	}
};

/*
 * Insert an extrapolated data point at a certain depth.
 */
double dcp_test::InsertExtrapolatedPoint(double depth) {
	double blows;

	// Conviently leaves data pointing where we want it...
	blows = ExtrapolatePoint(depth);

	// We need to extrapolate this point...
	if (data->depth != depth) {
		data = new dcp_point(this, data, blows, depth, dcp_point::extrapolated);
	}
	return (blows);
};

/*
 * Calculates sA, the deviation from the standard pavement balance
 * curve for some B value.  The procedure uses trapeziodal integration
 * to calculate the area under the SPBC and the mesurement.
 *
 * At the same time it calculates A, the absolute deviation from the SPBC.
 *
 * The trapeziodal integration is done over approximately 1 mm
 * increments, although the increment width is adjusted slightly for
 * segments which aren't multiples of 1 mm.
 */
void dcp_test::CalcSPBC() {
	double dA, dD, dd;
	int i, n;
	dcp_point * point;

	if (first == 0) {
		throw runtime_error("CalcSPBC called for an empty measurement list");
	}
	if (DSN800 == 0.0) {
		DSN800 = InsertExtrapolatedPoint(DCP_DEPTH);
	}
	point = first;
	A = 0.0;
	sA = 0.0;
	// XXX: We actually rely on having a point at DCP_DEPTH otherwise
	// the number is wrong...
	while (point->next != 0  && point->depth < DCP_DEPTH) {
		// The penetration after this measurement.
		dD = point->next->penetration();
		if (dD > 0) {
			// Divide the penetration into approximately 1 mm increments, but so
			// that we have an integer number of increments in dD.
			n = (dD >= 1.0 ? static_cast<int>(floor(dD)) : 1);
			dd = dD/n;
			// The area under the measured data.  Needs DSN and therefore DSN800.
			dA = dD*(point->DSN() + point->next->DSN())/2.0;
			// The area under the SPBC.
			dA += dd*(SPBC(B,point->depth) + SPBC(B,point->next->depth))/2.0;
			// Count the increments, since adding dd to a depth can
			// step past the last one.
			for (i = 0; i <= n; i++) {
				dA -= dd*SPBC(B,point->depth+i*dd);
			}
			A += fabs(dA);
			sA += dA;
		}
		point = point->next;
	}
};

/*
 * Use a simple Newton-Rapson algorithm to minimise A.
 */
void dcp_test::FitSPBC() {
	double pB, pA, tB;

	// If B is uninitialised, start from the 0 and 45.
	if (B == -101.0) {
		pB = B = 0;
		CalcSPBC();
		pA = sA;
		//BN100 = 100*ExtrapolatePoint(100)/DSN800;
		//B = 100-(2/(BN100-12.5))*(sqrt(1094*BN100*(100-BN100))-12.5*(100-BN100));
		B = 45;
	}
	else {
		// Pick some junk defaults...
		pB = 0, pA = A;
	}
	CalcSPBC();
	// This will always converge, so we don't have a timeout.
	while (fabs(sA) > 10) {
		tB = (pB - pA*(B-pB)/(sA-pA));
		pB = B, pA = sA, B = tB;
		CalcSPBC();
	}
};

/*
 * Perform the calculations for the entire list of measuremets.
 */
void dcp_test::Calculate() {
	dcp_layer * close;
	double t;

	if (first == 0 || first->next == 0) {
		throw runtime_error("Calculate() called without any data!");
	}

	// Since we now know that it is valid now.
	DSN800 = InsertExtrapolatedPoint(DCP_DEPTH);

	// This calculates B, sA and A for us.
	FitSPBC();

	// Do the standard layers first, since they're not going to change.
	standard->Calculate();
	if (standard->Layers() > 6) {
		throw runtime_error("More than 6 standard layers?  Come on, get real");
	}

	// Make a stab at finding redefined layers.
	redefined->LoadRedefined();

	// Get rid of thin layers.
	redefined->Calculate();
#if !defined(CLASSIC_DCP)
	redefined->Consolidate();

	// Now we do things right.  We keep reducing the number of layers
	// statistically, by joining the layers with the closest student-t
	// values.

	/*#define T_LIM 0.6745*/
#define T_LIM 3.0;

	t = T_LIM;
	close = redefined->Closest(t);
	int MaxLayers = standard->Layers();
	if (MaxLayers > 7)
		MaxLayers = 7;
	while (redefined->Layers() > MaxLayers || close != 0) {
		// Still no joy.  Lower our standards.
		while (close == 0) {
			// Any two layers are closer than an infinite limit, so
			// this must find something to join.
			if (std::isinf(t)) {
				throw runtime_error("Unable to reduce the number of DCP layers");
			}
			t *= 2;
			close = redefined->Closest(t);
		}
		redefined->RemoveLayer(close->top());
		redefined->Consolidate();
		t = T_LIM;
		close = redefined->Closest(t);
	}
	redefined->Consolidate();
	redefined->Calculate();
#endif

	// These are last so that they cannot change anything else.
	design->Calculate();
};

/*
 * Draw the DN vs depth, as steps.
 */
string dcp_test::SVGDN() {
	dcp_point * temp;
	SVGPath path(true);

	for (temp = first; temp != 0 && temp->depth <= DCP_DEPTH; temp = temp->next) {
		// The first point, and any which didn't move, have no DN.
		if (temp->DN() > 0.0) {
			if (!path.pen) {
				path.Point(temp->DN(),temp->prev->depth);
			}
			path.Step(temp->DN(),temp->depth);
		}
	}
	return (path.d);
};

/*
 * Draw the blows vs depth.  The line is broken every time the blows
 * goes past a multiple of 100 to create the wrap around graphing effect.
 */
string dcp_test::SVGBlows() {
	dcp_point * temp;
	double b, p;
	SVGPath path(false);

	for (temp = first; temp != 0 && temp->depth <= DCP_DEPTH; temp = temp->next) {
		b = fmod(temp->blows,100.0);
		if (temp->prev != 0) {
			p = fmod(temp->prev->blows,100.0);
			if (b < p) {
				path.Point(100+b,temp->depth);
				path.Break();
				path.Point(p-100,temp->prev->depth);
			}
		}
		path.Point(b,temp->depth);
	}
	return (path.d);
};

/*
 * Draw the DSN vs depth.
 */
string dcp_test::SVGDSN() {
	dcp_point * temp;
	SVGPath path(false);

	for (temp = first; temp != 0 && temp->depth <= DCP_DEPTH; temp = temp->next) {
		path.Point(temp->DSN(),temp->depth);
	}
	return (path.d);
};

/*
 * Draw the standard pavement balance curve which was fitted to the test.
 */
string dcp_test::SVGSPBC() {
	SVGPath path(false);

	for (int depth = 0; depth <= DCP_DEPTH; depth += 25) {
		path.Point(SPBC(B,depth),depth);
	}
	return (path.d);
};

/*
 * The style for a plot which is on its own.
 */
static string svgstyle(bool style) {
	return (style ? svgfill(DCP_SVG_STYLE,
			sizeof(DCP_SVG_STYLE)/sizeof(DCP_SVG_STYLE[0]),0,0) : string());
};

/*
 * Make an SVG image of the balance curve, with the standard pavement
 * balance curve which was fitted to it, and what that says about the
 * pavement.
 */
string dcp_test::SVGBalance(bool style) {
	const char * balance;

	if (B >= 40) {
		if (A <= 1200) {
			balance = "Category I: Well-balanced shallow structure (WBS)";
		}
		else if (A <= 3000) {
			balance = "Category II: Averagely balanced shallow structure (ABS)";
		}
		else {
			balance = "Category III: Poorly balanced shallow structure (PBS)";
		}
	}
	else if (B >= 0) {
		if (A <= 1200) {
			balance = "Category IV: Well-balanced deep structure (WBD)";
		}
		else if (A <= 3000){
			balance = "Category V: Averagely balanced deep structure (ABD)";
		}
		else {
			balance = "Category VI: Poorly balanced deep structure (PBD)";
		}
	}
	else {
		if (A <= 1200) {
			balance = "Category VII: Well-balanced inverted structure (WBI)";
		}
		else if (A <= 3000) {
			balance = "Category VIII: Averagely balanced inverted structure (ABI)";
		}
		else {
			balance = "Category IX: Poorly balanced inverted structure (PBI)";
		}
	}

	const SVGField fields[] = {
		{"style", svgstyle(style)},
		{"spbc", SVGSPBC()},
		{"blows", SVGBlows()},
		{"dsn", SVGDSN()},
		{"b", numstr(B,0)},
		{"a", numstr(A,0)},
		{"balance", balance},
	};
	return (svgfill(DCP_SVG_BALANCE,fields));
};

/*
 * Make an SVG image of the layer strength diagram.  This has the
 * measurements, the user defined layers, the layers redefined from the
 * measurements, and the expected pavement (if there is one) or what the
 * design catalogue needs (if there is some design traffic).
 */
string dcp_test::SVGStrength(const DCPreport & info, bool style) {
	SVGPath expected(true);
	bool model = (info.nm > 0 && info.md != 0 && info.mDN != 0);
	bool check = (info.traffic != 0.0);
	double top = 0.0;
	unsigned i;

	if (check) {
		const DCPdesign & cat = DCPdesign::find(info.traffic);
		for (i = 0; i < DCPdesign::layers; i++) {
			expected.Step(cat.DN[i],top);
			expected.Step(cat.DN[i],DCPdesign::bottom(i));
			top = DCPdesign::bottom(i);
		}
	}
	else if (model) {
		for (i = 0; i < info.nm; i++) {
			expected.Step(info.mDN[i],top);
			expected.Step(info.mDN[i],info.md[i]);
			top = info.md[i];
		}
	}

	const SVGField fields[] = {
		{"style", svgstyle(style)},
		{"dn", SVGDN()},
		{"def", standard->SVGDN()},
		{"redef", redefined->SVGDN()},
		{"expected", expected.d},
		{"expname", (check ? "Required" : "Expected")},
		{"noexp", (check || model ? "" : " display='none'")},
	};
	return (svgfill(DCP_SVG_STRENGTH,fields));
};

/*
 * Make an HTML page, with a summary of the test, the layer tables,
 * the check against the design catalogue (if there is some design
 * traffic) and the two plots.
 */
string dcp_test::HTML(const DCPreport & info) {
	const char * moist, * base, * range;
	double Cm, structcap;
	string title, check;

	switch (info.condition) {
		case DCPreport::moisture::wet:
			moist = "Wet";
			Cm = 6.5;
			break;
		case DCPreport::moisture::moist:
			moist = "Moist";
			Cm = 14;
			break;
		case DCPreport::moisture::optimum:
			moist = "Optimum";
			Cm = 30;
			break;
		case DCPreport::moisture::dry:
			moist = "Dry";
			Cm = 64;
			break;
		default:
			moist = "";
			Cm = 0;
	}
	switch (info.basetype) {
		case DCPreport::base::granular:
			base = "Granular";
			break;
		case DCPreport::base::cemented:
			base = "Cemented";
			break;
		default:
			base = "";
	}
	switch (info.category) {
		case 'A':
			range = "5%&#8211;95%";
			break;
		case 'B':
			range = "10%&#8211;90%";
			break;
		case 'C':
			range = "20%&#8211;80%";
			break;
		default:
			range = "";
	}
	// XXX: The original code set Cm = 14 for a cemented base, but then
	// always replaced it with the value for the moisture condition.
	structcap = Cm*1e-9*pow(DSN800,3.5);
	if (info.traffic != 0.0) {
		// Check each layer against the design catalogue.
		static const char * const ok = "<td>OK</td>";
		static const char * const weak = "<td class='b'>Too weak</td>";
		const DCPdesign & cat = DCPdesign::find(info.traffic);
		dcp_layer * temp = design->first;

		title = string("DCP-DN design check for ") + cat.name + " (up to "
			+ numstr(cat.traffic,2) + " million SAs)";
		for (unsigned i = 0; temp != 0 && i < DCPdesign::layers; i++) {
			check += "<tr>"
				+ htmlcell(numstr(temp->top(),0) + "&#8211;"
					+ numstr(temp->bottom,0))
				+ htmlcell(numstr(temp->mean(),2))
				+ htmlcell("&#8804; " + numstr(cat.DN[i],1))
				+ (temp->mean() <= cat.DN[i] ? ok : weak)
				+ "</tr>\n";
			temp = temp->next;
		}
		check += "<tr>"
			+ htmlcell("DSN<sub>800</sub>")
			+ htmlcell(numstr(DSN800,0) + " blows")
			+ htmlcell("&#8805; " + numstr(cat.DSN800,0) + " blows")
			+ (DSN800 >= cat.DSN800 ? ok : weak)
			+ "</tr>\n";
	}

	const SVGField fields[] = {
		{"area", xmlstr(info.area)},
		{"road", xmlstr(info.road)},
		{"distance", numstr(info.distance,2)},
		{"position", xmlstr(info.position)},
		{"date", xmlstr(info.date)},
		{"moisture", moist},
		{"category", string(1,info.category)},
		{"base", base},
		{"dsn800", numstr(DSN800,0)},
		{"capacity", (structcap > 10 ? string("&gt;10") : numstr(structcap,3))},
		{"range", range},
		{"defined", standard->HTMLRows(info.category)},
		{"redefined", redefined->HTMLRows(info.category)},
		{"designtitle", title},
		{"design", check},
		{"nodesign", (info.traffic != 0.0 ? "" : " hidden")},
		{"balanceplot", SVGBalance(false)},
		{"strengthplot", SVGStrength(info,false)},
	};
	return (svgfill(DCP_HTML_REPORT,fields));
};

/*
 * Copy a layer out of one of our lists.
 */
static DCPlayer getlayer(const dcp_layerlist * list, unsigned i) {
	dcp_layer * temp = list->first;

	while (temp != 0 && i > 0) {
		temp = temp->next, i--;
	}
	if (temp == 0) {
		throw out_of_range("DCP layer out of range!");
	}
	DCPlayer l;
	l.top = temp->top();
	l.bottom = temp->bottom;
	l.lambda = temp->lamba;
	l.zeta = temp->zeta;
	l.points = static_cast<unsigned>(temp->points);
	return (l);
};

/*
 * The design catalogue.
 */
static const double DESIGN_DEPTH[DCPdesign::layers] = {150, 300, 450, 600, 800};
static const DCPdesign DESIGN[] = {
	{"TLC 0.01", 0.01, {8.0, 19.0, 33.0, 40.0, 50.0},  39},
	{"TLC 0.03", 0.03, {5.9, 14.0, 25.0, 33.0, 40.0},  52},
	{"TLC 0.1",  0.1,  {4.0,  9.0, 19.0, 25.0, 39.0},  73},
	{"TLC 0.3",  0.3,  {3.2,  6.0, 12.0, 19.0, 25.0}, 100},
	{"TLC 0.7",  0.7,  {2.6,  4.6,  8.0, 14.0, 24.0}, 128},
	{"TLC 1.0",  1.0,  {2.5,  4.0,  6.0, 13.0, 23.0}, 143},
};

double DCPdesign::bottom(unsigned i) {
	if (i >= layers) {
		throw out_of_range("DCP design layer out of range!");
	}
	return (DESIGN_DEPTH[i]);
}

const DCPdesign & DCPdesign::find(double traffic) {
	if (!(traffic > 0.0)) {
		throw invalid_argument("The design traffic must be more than zero!");
	}
	for (const DCPdesign & d : DESIGN) {
		if (traffic <= d.traffic) {
			return (d);
		}
	}
	throw invalid_argument("The DCP-DN design catalogue stops at"
			" 1 million standard axles!");
}

/*
 * Everything is done in the constructor, so that a test which exists
 * is always complete.
 */
DCPtest::DCPtest(unsigned np, const double * blows, const double * depth,
		unsigned nl, const double * layers)
  : test(nullptr) {
	unsigned i;

	if (np < 2 || blows == nullptr || depth == nullptr) {
		throw invalid_argument("There are no DCP readings!");
	}
	if (nl < 1 || layers == nullptr) {
		throw invalid_argument("The list of layer depths cannot be empty!");
	}
	if (nl > 6) {
		throw invalid_argument("More than 6 layers?  Come on, get real!");
	}
	for (i = 0; i < nl; i++) {
		if (!(layers[i] > (i == 0 ? 0.0 : layers[i-1]))) {
			throw invalid_argument("Let's not have negative layer thicknesses!");
		}
	}
	if (layers[nl-1] != DCP_DEPTH) {
		throw invalid_argument("The layers must go all the way down to 800 mm!");
	}

	unique_ptr<dcp_test> t(new dcp_test());
	for (i = 0; i < nl; i++) {
		t->standard->AddLayer(layers[i],dcp_layer::standard);
	}
	for (i = 0; i < DCPdesign::layers; i++) {
		t->design->AddLayer(DESIGN_DEPTH[i],dcp_layer::standard);
	}
	for (i = 0; i < np; i++) {
		t->Reading(blows[i],depth[i]);
	}
	t->Finish();
	t->Calculate();
	test = t.release();
}

DCPtest::~DCPtest() {
	delete test;
}

double DCPtest::DSN800() const noexcept {
	return (test->DSN800);
}

double DCPtest::B() const noexcept {
	return (test->B);
}

double DCPtest::A() const noexcept {
	return (test->A);
}

unsigned DCPtest::layers(bool redefined) const noexcept {
	return (static_cast<unsigned>((redefined
			? test->redefined : test->standard)->Layers()));
}

DCPlayer DCPtest::layer(bool redefined, unsigned i) const {
	return (getlayer((redefined ? test->redefined : test->standard),i));
}

DCPlayer DCPtest::design(unsigned i) const {
	return (getlayer(test->design,i));
}

std::string DCPtest::SVG(DCPplot plot, const DCPreport & info) const {
	switch (plot) {
		case DCPplot::balance:
			return (test->SVGBalance(true));
		case DCPplot::strength:
			return (test->SVGStrength(info,true));
	}
	throw invalid_argument("There is no such DCP plot!");
}

std::string DCPtest::HTML(const DCPreport & info) const {
	if (info.category != 'A' && info.category != 'B' && info.category != 'C') {
		throw invalid_argument("The road category must be A, B or C!");
	}
	return (test->HTML(info));
}

} // namespace OP
