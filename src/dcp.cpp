/**************************************************************************

	DCP.CPP - Implementation for the DCP class.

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

**************************************************************************/

#include <cstdlib>
#include <cmath>
#include <iostream>
#include <fstream>
#include <strstream>
#if defined(XP_PC)
#include <windows.h>
#else
#define _EVENT_IMP
#endif

namespace OP {

using namespace std;

/*
 * A quick helper routine which copies a C++ stream into a string,
 * cleaning it of all undesirable characters as it goes.  The user must
 * delete the string once it has been processed.
 */
char * copystream(istream & in) {
	ostrstream out;
	char c, l = '\0';

	in >> ws;
	while (!in.eof() && (c = (char)in.get()) != '\n') {
		// Change all undesirable characters to spaces
		if (isalnum(c) == 0 && ispunct(c) == 0) {
			c = ' ';
		}
		if (c != ' ') {
			if (l == ' ') {
				// If the last character was a space, and the current is not
				// then output a space.
				out.put(l);
			}
			// Output the current character.
			out.put(c);
		}
		l = c;
	}
	out.put('\0');

	return (out.str());
};

/*
 * A small helper function for outputing numbers to a stream.
 */
ostream & outnum(ostream & out, int w, int p, double v) {
	out.width(w);
	out.precision(p);
	out << v;
	return (out);
};

/*
 * A global error stream, so that we have somewhere to complain
 * about things.
 */
ofstream err("easydcp.err", ios::trunc);

/*
 * Some DCP maths...
 * By default DCP readings and analysis are performed over 800 mm.
 * By convention, DN is the penetration rate per blow and DSN800
 * is the number of blows to 800 mm.
 */
#define STD_DEPTH 800

/*
 * Regression equations for CBR from penetration rate.
 */
double CBR(double DN) {
	if (DN > 2.0) {
	  return (410.0*(pow(DN,-1.27)));
	}
	else {
	  return (66.66*DN*DN - 330.0*DN + 563.33);
	}
};

/*
 * Regression equations for UCS from CBR.
 */
double UCS(double DN) {
	return (15*pow(CBR(DN),0.88));
};

/*
 * Regression equations for elastic modulus from penetration rate.
 */
double EMod(double DN) {
	if (DN > 0) {
		return (pow(10, 3.04758 - 1.06166*log10(DN)));
	}
	else {
		return (1E5);
	}
};

/*
 * The equation for the standard pavement balance curves.
 */
double SPBC(double B, double depth) {
	double D = (100*depth)/STD_DEPTH;
	return (D*(400*B + pow(100-B,2))/(4*B*D + pow(100-B,2)));
};

// Quick forward declare...
struct DCPPoint;
struct DCPLayer;
struct DCPLayerList;
struct DCPTest;
struct DCPSet;

/*
 * A structure to hold a linked list of DCP measurements.  A DCP
 * measurement is defined as a single reading of the penetration
 * after some number of blows.  These are members of a doublely
 * linked list, which is owned by a DCPTest.
 */
struct DCPPoint {
	// List management stuff.
	DCPTest * owner;
	DCPPoint * prev;
	DCPPoint * next;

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

	void Dump(ostream & out);				// Debugging dump.
	void GNUPlotBlows(ostream & out);	// Blows vs depth for plotting.
	void GNUPlotDN(ostream & out);		// DN vs depth for plotting.
	void GNUPlotDSN(ostream & out);		// DSN vs depth for plotting.

	// Construct a point in the list after p.
	DCPPoint(DCPTest * o, DCPPoint * p, double b, double d, type s);
	// Delete this measurement
	~DCPPoint();
};

/*
 * A structure to hold a pavement layer, as interpreted by the DCP.
 * Each layer is part of a doublely linked list of pavement layers
 * which extend  down to STD_DEPTH.
 */
struct DCPLayer {
	// List management stuff.
	DCPTest * owner;
	DCPLayer * prev;
	DCPLayer * next;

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
	// The mean of DN.
	double mean() {
		return (pow(10,lamba+zeta*zeta/2));
	};
	// The stdddev of DN.
	double stddev() {
		return sqrt(pow(mean(),2)*(pow(10,zeta*zeta)-1));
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
		return fabs(prev->lamba - lamba)*sqrt((N1+N2-2)*N1*N2/((N1+N2)*(N1*s1+N2*s2)));

	};
	// Nudge the layer bottom to better match the data.
	void Nudge();
	
	void Calculate(); 					  	// Do the deed.
	void Dump(ostream & out);           // Debugging Dump.
	void GNUPlotTable(ostream & out);	// Make a table of values.
	void GNUPlotDN(ostream & out);      // AvgDN vs depth for plotting.

	// Construct a point in the list after p.
	DCPLayer(DCPTest * o, DCPLayer * p, double b, type s);
	// Delete this layer.
	~DCPLayer();
};

/*
 * A container for pavement layers.  This does most of the work for
 * the DCPLayer.
 */
struct DCPLayerList {
	// List management stuff.
	DCPTest * owner;
	DCPLayer * head;							// The head of the linked list.

	// Count the number of layers
	int Layers();
	// Retrives the global standard pavement layer thicknesses.
	void LoadStandard();
	// Make up some redefined layers.
	void LoadRedefined();
	// Inserts a pavement layer.
	DCPLayer * AddLayer(double b, DCPLayer::type s);
	// Removes a pavement layer.
	DCPLayer * RemoveLayer(double b);
	// Find the closest (statistically speaking) layers.
	DCPLayer * Closest(double t_lim);

	void ReadFile(istream & in);			// Read the thicknesses from a istream.
	void ReadModel(istream & in);       // Read strengths from a istream.
	void Calculate();                   // Hot digity.
	void Consolidate();                 // Get rid of thin layers.
	void Dump(ostream & out);           // Debugging dump of the list.
	void GNUPlotTable(ostream & out, double pos);
	void GNUPlotDN(ostream & out);      // DN vs depth for plotting.

	// Constructor for calculated layers.
	DCPLayerList(DCPTest * o);
	// Constructor for layers which are just storage.
	DCPLayerList(DCPSet *);
	~DCPLayerList();
};

/*
 * A container for a list of DCP measurements.  Most of the analysis
 * is based around this list.  This is also a member of a doublely
 * linked list, managed by DCPSet.
 */
struct DCPTest {
	// List management stuff.
	DCPSet * owner;
	DCPTest * prev;
	DCPTest * next;
	DCPPoint * head;							// The beginning of the linked list.
	DCPPoint * data;							// Normally refers to the last item.

	// Raw Data.
	double distance;							// The kilometer post.
	char * position;                    // The lateral position.
	char * date;                        // The date of the test.
	int blows;                          // The blows per measurement.
	DCPLayerList * standard;				// The standard layers.
	DCPLayerList * redefined;				// The redefined layers.

	// Calculated data.
	double DSN800;                      // The No. of blows to STD_DEPTH
	double B, A, sA;							// The SPBC parameters.


	// Adds a set of faked measurements, pretending to be a layer.
	void InsertLayer(double strength);
	// Extrapolates blows for a given depth.
	double ExtrapolatePoint(double depth);
	// Inserts the extrapolated blows as a faked measurement.
	double InsertExtrapolatedPoint(double depth);
	// Calculations for the standard pavement balance curve (B).
	void CalcSPBC();
	void FitSPBC();

	void ReadFile(istream & in);			// Reads in line from a head file
	void Calculate();							// Does the calculations
	void Dump(ostream & out);				// Debugging dump.
	// Plotting routines.
	void GNUPlotNormalized(ostream & out);
	void GNUPlotDN(ostream & out);
	void GNUPlotBlows(ostream & out);
	void GNUPlotDSN(ostream & out);
	void GNUPlot(const char * output, int plotno);
	void Summary(ostream & out);			// Output a summary of the test.

	// Constructor which inserts after p.
	DCPTest(DCPSet * o, DCPTest * p);
	// Delete this point.
	~DCPTest();
};

/*
 * A linked list of DCP points, along with the header data which
 * applies to the entire set.
 */
struct DCPSet {
	DCPTest * head;							// The head of the list of DCP tests.

	char * area;                        // The area where the road is found.
	char * road;                        // The road number.
	enum {A, B, C} category;            // The type of road (A, B or C).
	enum {granular, cemented} basetype; // The base type.
	enum {wet, moist, optimum, dry } moisture;
													// The moisture condition.
	DCPLayerList * model;					// The model pavement, just ploted.
	DCPLayerList * standard;            // The standard pavement depths.

	void ReadFile(istream & in);        // Read in an entire data file.
	void Calculate();                   // Do all the calculations.
	void Dump(ostream & out);           // Debugging dump.
	void GNUPlot(const char * output);  // Plot all the data.
	void Summary(const char * output);  // Output a summary.

	DCPSet();
	~DCPSet();
};

/*
 *  Constructor for a measurement, insterted in the list after p.
 */
DCPPoint::DCPPoint(DCPTest * o, DCPPoint * p, double b, double d, type s) {
	owner = o;
	prev = p, next = 0;
	blows = b, depth = d;
	source = s;
	if (prev != 0) {
		if (prev->next != 0) {
			next = prev->next;
			next->prev = this;
		}
		prev->next = this;
	}
};

/*
 * Remove this element from the list.
 */
DCPPoint::~DCPPoint() {
	if (prev != 0) {
		prev->next = next;
	}
	if (next != 0) {
		next->prev = prev;
	}
};

/*
 * DSN is the percentage of the total number of blows to 800 mm.
 */
double inline DCPPoint::DSN() {
	return (owner->DSN800 <= 0.0 ? 0.0 : 100*blows/owner->DSN800);
};

/*
 * The normalised DSN is the deviation from the SPBC.
 */
double inline DCPPoint::nDSN() {
	return (DSN() - SPBC(owner->B,depth));
};

/*
 * Dump the raw structure to some output stream for debugging.
 */
void DCPPoint::Dump(ostream & out) {
	outnum(out,8,3,blows) << ' ';
	outnum(out,8,3,depth) << ' ';
	switch (source) {
		case measured:
			out << "M ";
			break;
		case faked:
			out << "F ";
			break;
		case extrapolated:
			out << "E ";
			break;
	}
	outnum(out,8,3,DN()) << ' ';
	outnum(out,8,3,DSN()) << endl;
};

/*
 * Write DN vs depth for plotting.
 */
void DCPPoint::GNUPlotDN(ostream & out) {
	outnum(out,8,3,DN()) << '\t';
	outnum(out,8,1,depth) << endl;
};

/*
 * Write the blows vs depth for plotting.
 * An extra line is inserted every time the blows goes past a
 * multiple of 100 to create the wrap around graphing effect.
 */
void DCPPoint::GNUPlotBlows(ostream & out) {
	int b, p;

	b = (int)(blows)%100;
	if (prev != 0) {
		p = (int)(prev->blows)%100;
		if (b < p) {
			outnum(out,8,0,100+b) << '\t';
			outnum(out,8,1,depth) << endl << endl;
			outnum(out,8,0,p-100) << '\t';
			outnum(out,8,1,prev->depth) << endl;
		}
	}
	outnum(out,8,0,b) << '\t';
	outnum(out,8,1,depth) << endl;
};

/*
 * Write the DSN vs depth for plotting.
 */
void DCPPoint::GNUPlotDSN(ostream & out) {
	outnum(out,8,3,DSN()) << '\t';
	outnum(out,8,1,depth) << endl;
};

/*
 * Simple constructor for a layer.
 */
DCPLayer::DCPLayer(DCPTest * o, DCPLayer * p, double b, DCPLayer::type s) {
	owner = o;
	prev = p, next = 0;
	bottom = b;
	lamba = zeta = 0.0;
	points = 0;
	source = s;
	if (prev != 0) {
		if (prev->next != 0) {
			next = prev->next;
			next->prev = this;
		}
		prev->next = this;
	}
};

/*
 * Simple destructor for a layer.
 */
DCPLayer::~DCPLayer() {
	if (prev != 0) {
		prev->next = next;
	}
	if (next != 0) {
		next->prev = prev;
	}
};

/*
 * Nudge the bottom of the layer up or down, depending on the point
 * which defines the interface.
 */
void DCPLayer::Nudge() {
	DCPPoint * point;
	double z1, z2;

	if (next != 0) {
		owner->ExtrapolatePoint(bottom);
		point = owner->data;
		while (point->prev != 0 && point->source == DCPPoint::extrapolated) {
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
void DCPLayer::Calculate() {
	DCPPoint * point;
	double SumwDN, SqrwDN;

	// We should never call calculate for one of the global layer lists.
	if (owner == 0 || owner->head == 0) {
		err << "Attempting to calculate a layer not attached to a DCP test... " << endl;
		exit(EXIT_FAILURE);
	}
	// Figure out how many points we have.
	SumwDN = 0.0;
	points = 0;
	// A simple way to get a good starting data pointer.
	owner->ExtrapolatePoint(top());
	point = owner->data;
	while (point != 0 && point->depth <= top()) {
		point = point->next;
	}
	while (point != 0 && point->depth < bottom) {
		// Clean up a bit.  These are leftover points,
		// which we don't need.
		if (point->source == DCPPoint::extrapolated) {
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
		err << "Attempting to calculate a layer not spanned by measurements... "
			 << owner->owner->road << " " << owner->distance << endl;
		exit(EXIT_FAILURE);
	}
	// If the depth is greater than the bottom, extrapolate.
	if (point->depth > bottom) {
		owner->InsertExtrapolatedPoint(bottom);
		point = point->prev;
	}
	if (point->penetration() > 0.0) {
		SumwDN += point->penetration()*log10(point->DN());
	}
	points++;
	lamba = SumwDN/thickness();
	// Set the owner's temp pointer to a nice value for the next layer.
	owner->data = point;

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
 * Dump a layer for debugging.
 */
void DCPLayer::Dump(ostream & out) {
	outnum(out,8,3,top()) << ' ';
	outnum(out,8,3,bottom) << ' ';
	switch (source) {
		case model:
			out << "M ";
			break;
		case standard:
			out << "S ";
			break;
		case redefined:
			out << "R ";
			break;
		case faked:
			out << "F ";
			break;
		case stopped:
			out << "B ";
			break;
	}
	outnum(out,8,3,lamba) << ' ';
	outnum(out,8,3,zeta) << ' ';
	outnum(out,8,3,mean()) << ' ';
	outnum(out,8,3,stddev()) << ' ';
	outnum(out,8,0,points) << endl;
};

/*
 * Output a GNUPlot fragment for a table line.
 */
void DCPLayer::GNUPlotTable(ostream & out) {
	double upper, lower;

	// Work out the normal values for 5%, 10% or 20%.
	// These look backwards since upper for all the
	// strengths, is lowest DN.
	switch (owner->owner->category) {
		case DCPSet::A:
			upper = range(-1.6449);
			lower = range(+1.6449);
			break;
		case DCPSet::B:
			upper = range(-1.2816);
			lower = range(+1.2816);
			break;
		case DCPSet::C:
			upper = range(-0.8416);
			lower = range(+0.8416);
			break;
		default:
			upper = lower = 0.0;
	}
	outnum(out,3,0,top()) << "-";
	outnum(out,3,0,bottom) << "  ";
	outnum(out,7,2,mean()) << "    ";
	outnum(out,7,2,stddev()) << "    ";
	outnum(out,4,0,CBR(mean())) << "   ";
	outnum(out,4,0,CBR(lower)) << "-";
	if (CBR(upper) >= 999.5) {
		out << ">1000 ";
	}
	else {
		outnum(out,4,0,CBR(upper)) << "  ";
	}
	outnum(out,5,0,UCS(mean())) << "  ";
	outnum(out,5,0,UCS(lower)) << "-";
	if (UCS(upper) >= 99999.5) {
		out << " >1E5 ";
	}
	else {
		outnum(out,5,0,UCS(upper)) << " ";
	}
	outnum(out,5,0,EMod(mean())) << " ";
	outnum(out,5,0,EMod(lower)) << "-";
	if (EMod(upper) >= 99999.5) {
		out << " >1E5 ";
	}
	else {
		outnum(out,5,0,EMod(upper)) << " ";
	}
};

/*
 * Output avgDN vs depth for plotting.  Do it twice to make a step.
 */
void DCPLayer::GNUPlotDN(ostream & out) {
	outnum(out,7,2,mean()) << '\t';
	outnum(out,3,0,top()) << endl;
	outnum(out,7,2,mean()) << '\t';
	outnum(out,3,0,bottom) << endl;
};

/*
 * Simple constructor.
 */
DCPLayerList::DCPLayerList(DCPTest * o) {
	owner = o;
	head = 0;
};

/*
 * Special constructor for the global standard and model layers.
 * The DCPSet pointer is used to ensure that a no default
 * constructor exists.
 */
DCPLayerList::DCPLayerList(DCPSet *) {
	owner = 0;
	head = 0;
};

/*
 * Delete the entire list.
 */
DCPLayerList::~DCPLayerList() {
	if (head != 0) {
		while (head->next != 0) {
			delete head->next;
		}
		delete head;
	}
	head = 0;
};

/*
 * Count the number of layers.
 */
int DCPLayerList::Layers() {
	int layers;
	DCPLayer * temp;

	layers = 0;
	for (temp = head; temp != 0; temp = temp->next) {
		layers++;
	}
	return (layers);
};

/*
 * Load standard layer depths from owner's DCPSet.
 */
void DCPLayerList::LoadStandard() {
	DCPLayer * temp, * stand;

	if (owner == 0 || owner->owner == 0 || owner->owner->standard->head == 0) {
		err << "Somehow the standard depths didn't load... " << endl;
		exit(EXIT_FAILURE);
	}
	if (head != 0) {
		while (head->next != 0) {
			delete head->next;
		}
		delete head;
	}
	head = 0;
	temp = 0;
	for (stand = owner->owner->standard->head; stand != 0; stand = stand->next) {
		temp = AddLayer(stand->bottom, DCPLayer::standard);
	}
	if (temp == 0 || temp->bottom < STD_DEPTH) {
		err << "The layers must go all the way down to " << STD_DEPTH << endl;
		exit(EXIT_FAILURE);
	}
};

/*
 * Make a first cut at finding redefined layers.  These are massaged
 * later into a real layer list.
 */
void DCPLayerList::LoadRedefined() {
#if defined(CLASSIC_DCP)
	DCPPoint * point;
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
	point = owner->head->next;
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
	for (point = point->next; point->depth < STD_DEPTH; point = point->next) {
		if (point->source == DCPPoint::faked) {
			// work back to the last measured point.
			while (point->prev->source != DCPPoint::measured) {
				point = point->prev;
			}
			// we stopped at this depth to drill through a layer.
			AddLayer(point->prev->depth, DCPLayer::stopped);
			while (point->depth < STD_DEPTH && point->source != DCPPoint::measured) {
				point = point->next;
			}
			// Make sure we aren't the last point.
			if (point->depth == STD_DEPTH)  {
				point = point->prev;
			}
			else {
				// Work back to the last fake point.
				while (point->prev->source != DCPPoint::faked) {
					point = point->prev;
				}
				// We started measuring again at this depth.
				// Reset our slope varaibles.
				AddLayer(point->prev->depth, DCPLayer::faked);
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
					AddLayer(I, DCPLayer::redefined);
				}
			}
			tA1 = tA2, tA2 = tA, dS1 = dS, tD1=tD, td1 = td;
		}
	}
	// Add the last layer.  Use the previous point, since the
	// one at 800 mm is normally extrapolated.
	if (point->prev->source == DCPPoint::faked) {
		AddLayer(STD_DEPTH, DCPLayer::faked);
	}
	else {
		AddLayer(STD_DEPTH, DCPLayer::stopped);
	}
#else
	DCPPoint * point;
	int points;
	double top;

	// This a quick and dirty version, which just blocks things into
	// 20 mm chunks, and lets the rest of the code sort them out.
	// However, our special processing for faked layers still has to
	// be done, since these shouldn't be included in normal layers.
	points = 0;
	point = owner->head;
	top = point->depth;
	for (point = point->next; point->depth < STD_DEPTH; point = point->next) {
		if (point->source == DCPPoint::extrapolated) {
			point = point->prev;
			delete point->next;
		}
		else if (point->source == DCPPoint::faked) {
			// we stopped at this depth to drill through a layer.
			AddLayer(point->prev->depth, DCPLayer::stopped);
			while (point->next != 0 && point->next->source == DCPPoint::faked) {
				point = point->next;
			}
			if (point->next == 0 || point->next->depth >= STD_DEPTH) {
				break;
			}
			AddLayer(point->depth, DCPLayer::faked);
			points = 0;
			top = point->depth;
		}
		else {
			points++;
			if (points > 4 && (point->depth-top) > 20.0) {
				AddLayer(point->depth, DCPLayer::redefined);
				points = 0;
				top = point->depth;
			}
		}
	}
	// Add the last layer.
	if (point->prev->source == DCPPoint::faked) {
		AddLayer(STD_DEPTH, DCPLayer::faked);
	}
	else {
		AddLayer(STD_DEPTH, DCPLayer::stopped);
	}
#endif
};

/*
 * Convienience function to add a new layer into the list.
 */
DCPLayer * DCPLayerList::AddLayer(double b, DCPLayer::type s) {
	DCPLayer * temp;

	if (head == 0) {
		head = new DCPLayer(owner, 0, b, s);
		temp = head;
	}
	else {
		temp = head;
		while (temp->next != 0 && b > temp->bottom) {
			temp = temp->next;
		}
		if (b != temp->bottom) {
			temp = new DCPLayer(owner, temp, b, s);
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
DCPLayer * DCPLayerList::RemoveLayer(double b) {
	DCPLayer * temp;

	if (head == 0) {
		err << "Attempt to remove layer from empty list... " << endl;
		exit(EXIT_FAILURE);
	}
	temp = head;
	while (temp != 0 && b > temp->bottom) {
		temp = temp->next;
	}
	if (temp == 0 || temp->next == 0 || temp->bottom >= STD_DEPTH) {
		err << "Attempting to remove last layer... " << endl;
		exit(EXIT_FAILURE);
	}
	// Try to make the source type good.
	if (temp->source != DCPLayer::faked && temp->next->source == DCPLayer::faked) {
		temp->next->source = DCPLayer::redefined;
	}
	if (temp == head) {
		head = temp->next;
		delete temp;
		temp = head;
	}
	else {
		temp = temp->prev;
		delete temp->next;
		temp = temp->next;
	}
	temp->Calculate();
	return (temp);
};

/*
 * Use the equations for a student-t distribution to find which
 * two layers in the set have the closest slope.  Return a pointer
 * to the second, but top() should be used when removing layers.
 */
DCPLayer * DCPLayerList::Closest(double t_lim) {
	double t, tt;
	DCPLayer * temp, * close;

	t = t_lim;
	close = 0;
	for (temp = head->next; temp != 0; temp = temp->next) {
		tt = temp->t();
		if (temp->prev->source == DCPLayer::faked ||
								temp->source == DCPLayer::faked) {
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
 * Read a list of layer depths from the stream and create a list of layers.
 */
void DCPLayerList::ReadFile(istream & in) {
	char * buf, * p;
	double bottom;
	DCPLayer * temp;

	// Copy the next input line into a string we can parse.
	buf = copystream(in);
	if (strlen(buf) == 0) {
		err << "The list of layer depths cannot be empty... " << endl;
		exit(EXIT_FAILURE);
	}
	if (head != 0) {
		while (head->next != 0) {
			delete head->next;
		}
		delete head;
	}
	head = 0;
	p = buf;
	p = strtok(p, " ");
	temp = 0;
	while (p != NULL) {
		bottom = atof(p);
		if (bottom <= 0) {
			err << "The layer cannot but be below the surface... "
				 << bottom << endl;
			exit(EXIT_FAILURE);
		}
		if (temp != 0 && bottom <= temp->bottom)
		{	err << "Let's not have negative layer thicknesses... "
				 << temp->bottom << " " << bottom << endl;
			exit(EXIT_FAILURE);
		}
		temp = AddLayer(bottom, DCPLayer::standard);
		p = strtok(NULL, " ");
	}
	if (temp == 0) {
		err << "The list of layer depths cannot be empty... " << endl;
		exit(EXIT_FAILURE);
	}
	if (temp->bottom != STD_DEPTH) {
		err << "The layers must go all the way down to " << STD_DEPTH << " mm "
			 << temp->bottom << endl;
		exit(EXIT_FAILURE);
	}

	delete [] buf;
};

/*
 * Read the layer strengths from the stream and add to the list.
 */
void DCPLayerList::ReadModel(istream & in) {
	char * buf, * p;
	double DN;
	DCPLayer * temp;

	// Copy the next input line into a string we can parse.
	buf = copystream(in);
	if (strlen(buf) == 0) {
		err << "The list of layer strengths cannot be empty..." << endl;
		exit(EXIT_FAILURE);
	}
	temp = head;
	p = buf;
	p = strtok(p, " ");
	while (temp != 0 && p != NULL) {
		DN = atof(p);
		if (DN <= 0) {
			err << "Pavement layers are generally stronger than nothing... "
				 << temp->bottom << " " << DN << endl;
			exit(EXIT_FAILURE);
		}
		temp->lamba = log10(DN);
		temp->zeta = 0.0;
		temp->source = DCPLayer::model;
		temp = temp->next;
		p = strtok(NULL, " ");
	}
	if (temp != 0 || p != NULL) {
		err << "The number of strengths does not match the number of layers..." << endl;
		exit(EXIT_FAILURE);
	}

	delete [] buf;
};

/*
 * Rip through the layers, calculating them.
 */
void DCPLayerList::Calculate() {
	DCPLayer * temp;

	for (temp = head; temp != 0; temp = temp->next) {
		temp->Calculate();
	}
};

/*
 * A simple function to remove all layers less than 15 mm
 * in thickness or with less than three points.
 */
void DCPLayerList::Consolidate() {
	DCPLayer * temp;

	for (temp = head; temp != 0 && temp->next != 0; temp = temp->next) {
		// Merge faked layers.
		if (temp->source == DCPLayer::faked &&
							temp->next->source == DCPLayer::faked) {
			RemoveLayer(temp->bottom);
			continue;
		}
		temp->Nudge();
		if (temp->thickness() < 15.0 || temp->points < 3) {
			// decide which side to merge with.
			if (temp->prev == 0) {
				temp = RemoveLayer(temp->bottom);
			}
			else if (temp->next->source == DCPLayer::faked) {
				temp = RemoveLayer(temp->top());
			}
			else if (temp->prev->source == DCPLayer::faked) {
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
	}
};

/*
 * Dump the layer structures for debugging.
 */
void DCPLayerList::Dump(ostream & out) {
	DCPLayer * temp;

	out << "Layer List:" << endl;
	if (head == 0) {
		out << "Null head" << endl;
	}
	else {
		for (temp = head; temp != 0; temp = temp->next) {
			temp->Dump(out);
		}
	}
};

/*
 * A small helper function which outputs a GNUPlot fragment which
 * locates a label.  XXX: pos is managed by this function, which
 * decreases it so that lines move down the plot.
 */
ostream & outpos(ostream & out, double & pos) {
	 out << " at screen 0.5*width,";
	 outnum(out,4,2,pos) << "*height center ";
	 pos -= 0.01;
	 return (out);
};

/*
 * Write a GNUPlot fragment which produces a table of layer properties.
 */
void DCPLayerList::GNUPlotTable(ostream & out, double pos) {
	const char * range;
	DCPLayer * temp;

	switch (owner->owner->category) {
		case DCPSet::A:
			range = " 5% - 95%";
			break;
		case DCPSet::B:
			range = "10% - 90%";
			break;
		case DCPSet::C:
			range = "20% - 80%";
			break;
		default:
			range = "         ";
	}
	out << "set label 'From-To    Avg.DN    Std.Dev.   CBR     Range     UCS      Range    E-Mod     Range'";
	outpos(out,pos) << "font 'Courier-Bold,16'" << endl;
	out << "set label ' (mm)    (mm/blow)  (mm/blow)   (%)   " << range << "  (kPa)   " << range << "  (MPa)  " << range << "'";
	outpos(out,pos) << "font 'Courier-Bold,16'" << endl;

	for (temp = head; temp != 0; temp = temp->next) {
		out << "set label '";
		temp->GNUPlotTable(out);
		out << "'";
		outpos(out,pos) << "font 'Courier,16'" << endl;
	}
	out << endl;
};

/*
 * Write the avgDN vs depth for plotting.
 */
void DCPLayerList::GNUPlotDN(ostream & out) {
	DCPLayer * temp;

	for (temp = head; temp != 0; temp = temp->next) {
		temp->GNUPlotDN(out);
	}
	out << "e" << endl;
};

/*
 * Basic constructor for a list of measurements.
 */
DCPTest::DCPTest(DCPSet * o, DCPTest *p) {
	owner = o;
	prev = p, next = 0;
	if (prev != 0) {
		if (prev->next != 0) {
			next = prev->next;
			next->prev = this;
		}
		prev->next = this;
	}
	head = data = 0;

	distance = 0.0;
	position = 0;
	date = 0;
	blows = 0;
	standard = redefined = 0;
	standard = new DCPLayerList(this);
	redefined = new DCPLayerList(this);

	DSN800 = 0.0;
	B = -101;									// -101 is a magic value, since 0 is valid.
	A = 0.0;
	sA = 0.0;

	standard->LoadStandard();
};

/*
 * Basic destructor for a list of measurements.
 */
DCPTest::~DCPTest() {
	if (prev != 0) {
		prev->next = next;
	}
	if (next != 0) {
		next->prev = prev;
	}
	if (head != 0) {
		while (head->next != 0) {
			delete head->next;
		}
		delete head;
	}
	head = 0;
	data = 0;
	if (position != 0) {
		delete [] position;
	}
	if (date != 0) {
		delete [] date;
	}
	if (standard != 0) {
		delete standard;
	}
	if (redefined != 0) {
		delete redefined;
	}
};

/*
 * Inserts a layer of strength before the last item in the list.
 */
void DCPTest::InsertLayer(double strength) {
	double depth;

	if (head == 0) {
		err << "Something went wrong trying to insert a layer... "
			 << owner->road << " " << distance << endl;
		exit(EXIT_FAILURE);
	}
	if (data == 0) {
		data = head;
	}
	while (data->next != 0) {
		data = data->next;
	}
	if (data->source != DCPPoint::faked) {
		err << "Something went wrong trying to insert a layer... "
			 << owner->road << " " << distance << endl;
		exit(EXIT_FAILURE);
	}

	// Calculate the faked blow count.
	data->blows = data->prev->blows + data->penetration()/strength;
	// Loop through adding faked measurements.
	depth = data->depth;
	while ((depth -= strength*blows) > data->prev->depth) {
		data = new DCPPoint(this, data->prev,
					data->blows-blows, depth, DCPPoint::faked);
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
double DCPTest::ExtrapolatePoint(double depth) {
	if (head == 0 || head->next == 0) {
		err << "Something went wrong trying to extrapolate a point..." << endl;
		exit(EXIT_FAILURE);
	}
	// A simple optimization to get a good starting data pointer.
	if (data == 0) {
		data = head;
	}
	if (data->depth >= depth && data->prev != 0) {
		data = data->prev;
	}
	if (data->depth >= depth) {
		data = head;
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
double DCPTest::InsertExtrapolatedPoint(double depth) {
	double blows;

	// Conviently leaves data pointing where we want it...
	blows = ExtrapolatePoint(depth);

	// We need to extrapolate this point...
	if (data->depth != depth) {
		data = new DCPPoint(this, data, blows, depth, DCPPoint::extrapolated);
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
void DCPTest::CalcSPBC() {
	double d, dA, dD, dd;
	DCPPoint * point;

	if (head == 0) {
		err << "CalcSPBC called for an empty measurement list..." << endl;
		exit(EXIT_FAILURE);
	}
	if (DSN800 == 0.0) {
		DSN800 = InsertExtrapolatedPoint(STD_DEPTH);
	}
	point = head;
	A = 0.0;
	sA = 0.0;
	// XXX: We actually rely on having a point at STD_DEPTH otherwise
	// the number is wrong...
	while (point->next != 0  && point->depth < STD_DEPTH) {
		// The penetration after this measurement.
		dD = point->next->penetration();
		if (dD > 0) {
			// Divide the penetration into approximately 1 mm increments, but so
			// that we have an integer number of increments in dD.
			dd = (floor(dD) > 0 ? dD/floor(dD) : dD);
			// The area under the measured data.  Needs DSN and therefore DSN800.
			dA = dD*(point->DSN() + point->next->DSN())/2.0;
			// The area under the SPBC.
			dA += dd*(SPBC(B,point->depth) + SPBC(B,point->next->depth))/2.0;
			for(d = point->depth; d <= point->next->depth; d += dd) {
				dA -= dd*SPBC(B,d);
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
void DCPTest::FitSPBC() {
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
 * Read a set of DCP measurements from a line in the data file.
 */
void DCPTest::ReadFile(istream & in) {
	char * buf, * p;
	double reading, zero, fake;

	buf = copystream(in);
	if (strlen(buf) == 0) {
		err << "There is no DCP record to read... "
			 << owner->road << endl;
		exit(EXIT_FAILURE);
	}
	else {
		distance = atof(strtok(buf," "));
	}
	if ((p = strtok(NULL, " ")) == NULL) {
		err << "We're short of a lateral position... "
			 << owner->road << " " << distance << endl;
		exit(EXIT_FAILURE);
	}
	else {
		position = new char[strlen(p) + 1];
		strcpy(position, p);
	}
	if ((p = strtok(NULL, " ")) == NULL) {
		err << "We're short a date... "
			 << owner->road << " " << distance << endl;
		exit(EXIT_FAILURE);
	}
	else {
		date = new char[strlen(p) + 1];
		strcpy(date, p);
	}
	if ((p = strtok(NULL, " ")) == NULL) {
		err << "We need to know how many times you hit it... "
			 << owner->road << " " << distance << endl;
		exit(EXIT_FAILURE);
	}
	else {
		blows = atoi(p);
	}
	if ((p = strtok(NULL, " ")) == NULL) {
		err << "We need to know where you started... "
			 << owner->road << " " << distance << endl;
		exit(EXIT_FAILURE);
	}
	else {
		zero = atof(p);
	}

	fake = 0.0;
	reading = 0.0;
	if (head != 0) {
		while (head->next != 0) {
			delete head->next;
		}
		delete head;
	}
	head = new DCPPoint(this, 0, 0.0, 0.0, DCPPoint::faked);
	data = head;
	while ((p = strtok(NULL, " ")) != NULL) {
		reading = atof(p);
		if (reading < 0) {
			// A negative value implies that the DCP had to be
			// restarted.  We save this value and later add a points
			// to fake a layer of the given strengh.
			fake = -reading;
		}
		else {
			reading = reading - zero;
			if (reading < data->depth) {
				err << "Let's not have the DCP go upwards... "
					 << owner->road << " " << distance << " "
					 << position << " " << (reading+zero) << endl;
				exit(EXIT_FAILURE);
			}
			else {
				data = new DCPPoint(this, data,
						data->blows+blows, reading, DCPPoint::measured);
				// Insert the faked layer.
				if (fake > 0.0) {
					data->source = DCPPoint::faked;
					InsertLayer(fake);
					fake = 0.0;
				}
			}
		}
	}
	// Extrapolate until we reach STD_DEPTH, unless a fake layer
	// was supplied.
	if (data->depth < STD_DEPTH) {
		if (fake == 0.0) {
			fake = data->DN();
		}
		if (fake == 0.0) {
			err << "We can't extrapolate to infinity... "
				 << owner->road << " " << distance << " "
				 << position << " " << (reading+zero) << endl;
			exit(EXIT_FAILURE);
		}
		data = new DCPPoint(this, data,
					data->blows+blows, STD_DEPTH, DCPPoint::faked);
		InsertLayer(fake);
	}

	delete [] buf;
};

/*
 * Perform the calculations for the entire list of measuremets.
 */
void DCPTest::Calculate() {
	DCPLayer * close;
	double t;

	if (head == 0 || head->next == 0) {
		err << "Calculate() called without any data!" << endl;
		exit(EXIT_FAILURE);
	}

	// Since we now know that it is valid now.
	DSN800 = InsertExtrapolatedPoint(STD_DEPTH);

	// This calculates B, sA and A for us.
	FitSPBC();

	// Do the standard layers first, since they're not going to change.
	standard->Calculate();
	if (standard->Layers() > 6) {
		err << "More than 6 standard layers?  Come on, get real... " << endl;
		exit(EXIT_FAILURE);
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
};

/*
 * Dump a list of measurements for debugging.
 */
void DCPTest::Dump(ostream & out) {
	out << "DCPTest:" << endl;
	outnum(out,8,3,distance) << '\t';
	out << position << '\t' << date << '\t';
	outnum(out,8,0,blows) << '\t';
	outnum(out,8,3,DSN800) << '\t';
	outnum(out,8,3,B) << '\t';
	outnum(out,8,3,sA) << '\t';
	outnum(out,8,3,A) << endl;

	out << "DCP Test data:" << endl;
	if (head == 0) {
		out << "Null head" << endl;
	}
	else {
		for (data = head; data != 0; data = data->next) {
			data->Dump(out);
		}
	}
	standard->Dump(out);
	redefined->Dump(out);
};

/*
 * Write the normailsed DSN vs depth for plotting.
 */
void DCPTest::GNUPlotNormalized(ostream & out) {
	DCPPoint * temp;
	double d, dD, dd;

	temp = head;
	while (temp->next != 0 && temp->depth < STD_DEPTH) {
		outnum(out,8,3,temp->nDSN()) << '\t';
		outnum(out,8,0,temp->depth) << endl;
		dD = temp->next->penetration();
		if (dD > 0) {
			// Divide the penetration into approximately 1 mm increments, but so
			// that we have an integer number of increments in dD.
			dd = dD;
			if (floor(dD) > 0) {
				dd = dD/floor(dD);
			}
			for(d = temp->depth; d <= temp->next->depth; d += dd) {
				outnum(out,8,3,100*ExtrapolatePoint(d)/DSN800 - SPBC(B,d)) << '\t';
				outnum(out,8,0,d) << endl;
			}
		}
		temp = temp->next;
	}
	out << "e" << endl;
};

/*
 * Write the DN vs depth values for plotting.
 */
void DCPTest::GNUPlotDN(ostream & out) {
	for (data = head; data != 0 && data->depth <= STD_DEPTH; data = data->next) {
		data->GNUPlotDN(out);
	}
	out << "e" << endl;
};

/*
 * Write the blows vs depth values for plotting.
 */
void DCPTest::GNUPlotBlows(ostream & out) {
	for (data = head; data != 0 && data->depth <= STD_DEPTH; data = data->next) {
		data->GNUPlotBlows(out);
	}
	out << "e" << endl;
};

/*
 * Write the DSN vs depth values for plotting.
 */
void DCPTest::GNUPlotDSN(ostream & out) {
	for (data = head; data != 0 && data->depth <= STD_DEPTH; data = data->next) {
		data->GNUPlotDSN(out);
	}
	out << "e" << endl;
};

/*
 * Write a GNUPlot file, which we then run through a stripped
 * down version of GNUPlot, to make an encapsulated postscript
 * file.  This file can be sent directly to a posscript printer,
 * or viewed in GSView.
 *
 * See http://www.gnuplot.org/ for details on GNUPlot.
 */
void DCPTest::GNUPlot(const char * output, int plotno) {
	int i, j;
	long oldflags;
	char filename[200];
	double Cm, structcap;

	ostrstream & temp = * new ostrstream(filename, 200);
	temp << output << "-" << plotno << ".plt";
	temp.put('\0');
	ofstream & out = * new ofstream(filename, ios::trunc);

	out.flags(ios::fixed);
	out << "reset" << endl
		 << endl;

	out << "set output '" << output << "-" << plotno << ".eps'" << endl;
	out << "set term post eps enh \"Arial\" 12 " << endl
		 << endl;

	out << "SPBC(B,d) = (d/8)*(400*B + (100-B)**2)/(4*B*(d/8) + (100-B)**2)" << endl
		 << endl;

	// GNUPlot uses 5" by 3.5" as the default plot.
	// For Letter: width:(8.5"-1.4")/5" height:(11"-1.4")/3.5"
	out << "width=(8.5-1.4)/5" << endl;
	out << "height=(11-1)/3.5" << endl;
	// For A4: width: (210-50)/(5*25.4)mm height: (297-32)/(3.5*25.4)mm
	//out << "width=(210-50)/(5*25.4)" << endl;
	//out << "height=(297-32)/(3.5*25.4)" << endl;
	out << "set size width+0.01,height+0.01" << endl;
	out << "set origin 0,0" << endl
		 << endl;

	out << "set arrow from screen 0,0 to screen 0,height nohead" << endl;
	out << "set arrow from screen 0,0 to screen width,0 nohead" << endl;
	out << "set arrow from screen width,0 to screen width,height nohead" << endl;
	out << "set arrow from screen 0,height to screen width,height nohead" << endl
		 << endl;

	out << "set label 'DCP summary' at screen 0.5*width,0.99*height center font 'Arial-Bold,16'" << endl
		 << endl;

	out << "set label 'Area' at screen 0.05*width,0.97*height left font 'Arial,16'" << endl;
	out << "set label ': " << owner->area
		 << "' at screen 0.1*width,0.97*height left font 'Courier,16'" << endl
		 << endl;

	out << "set label 'Moisture' at screen 0.45*width,0.97*height left font 'Arial,16'" << endl;
	out << "set label ': ";
	switch (owner->moisture) {
		case DCPSet::wet:
			out << "Wet";
			break;
		case DCPSet::moist:
			out << "Moist";
			break;
		case DCPSet::optimum:
			out << "Optimum";
			break;
		case DCPSet::dry:
			out << "Dry";
			break;
	}
	out << "' at screen 0.55*width,0.97*height left font 'Courier,16'" << endl
		 << endl;

	out << "set label 'Category' at screen 0.7*width,0.97*height left font 'Arial,16'" << endl;
	out << "set label ': "; 
	switch (owner->category) {
		case DCPSet::A:
			out << "A";
			break;
		case DCPSet::B:
			out << "B";
			break;
		case DCPSet::C:
			out << "C";
			break;
	}
	out	<< "' at screen 0.85*width,0.97*height left font 'Courier,16'" << endl
		 << endl;

	out << "set label 'Road' at screen 0.05*width,0.96*height left font 'Arial,16'" << endl;
	out << "set label ': " << owner->road
		 << "' at screen 0.1*width,0.96*height left font 'Courier,16'" << endl
		 << endl;

	out << "set label 'Distance' at screen 0.23*width,0.96*height left font 'Arial,16'" << endl;
	out << "set label ': ";
	outnum(out,3,2,distance)
		 << " km' at screen 0.3*width,0.96*height left font 'Courier,16'" << endl
		 << endl;

	out << "set label 'Position' at screen 0.45*width,0.96*height left font 'Arial,16'" << endl;
	out << "set label ': " << position
		 << "' at screen 0.55*width,0.96*height left font 'Courier,16'" << endl
		 << endl;

	out << "set label 'Test Date' at screen 0.7*width,0.96*height left font 'Arial,16'" << endl;
	out << "set label ': " << date
		 << "' at screen 0.85*width,0.96*height left font 'Courier,16'" << endl
		 << endl;

	out << "set label 'Structure Number (DSN_{800})' at screen 0.05*width,0.95*height left font 'Arial,16'" << endl;
	out << "set label ': ";
	outnum(out,3,0,DSN800)
		 << "' at screen 0.3*width,0.95*height left font 'Courier,16'" << endl
		 << endl;

	out << "set label 'Base Type' at screen 0.45*width,0.95*height left font 'Arial,16'" << endl;
	out << "set label ': ";
	switch (owner->basetype) {
		case DCPSet::granular:
			out << "Granular";
			break;
		case DCPSet::cemented:
			out << "Cemented";
			Cm = 14;
			break;
	}
	out << "' at screen 0.55*width,0.95*height left font 'Courier,16'" << endl
		 << endl;

	switch (owner->moisture) {
		case DCPSet::wet:
			Cm = 6.5;
			break;
		case DCPSet::moist:
			Cm = 14;
			break;
		case DCPSet::optimum:
			Cm = 30;
			break;
		case DCPSet::dry:
			Cm = 64;
			break;
		default:
			Cm = 0;
	}
	structcap = Cm*1e-9*pow(DSN800,3.5);
	out << "set label 'Struct. Cap. (SAs)' at screen 0.7*width,0.95*height left font 'Arial,16'" << endl;
	out << "set label ': ";
	if (structcap > 10) {
		out << "  >10";
	}
	else {
		outnum(out,5,3,structcap);
	}
	out << "x10^6' at screen 0.85*width,0.95*height left font 'Courier,16'" << endl
		 << endl;

	out << "set label 'B = ' at screen 0.05*width,0.94*height left font 'Arial,16'" << endl;
	out << "set label '";
	outnum(out,3,0,B)
		 << "' at screen 0.08*width,0.94*height left font 'Courier,16'" << endl
		 << endl;

	out << "set label 'A = ' at screen 0.20*width,0.94*height right font 'Arial,16'" << endl;
	out << "set label '";
	outnum(out,4,0,A)
		 << "' at screen 0.20*width,0.94*height left font 'Courier,16'" << endl
		 << endl;

	out << "set label '";
	if (B >= 40) {
		if (A <= 1200) {
			out << "Category I: Well-balanced shallow structure (WBS)";
		}
		else if (A <= 3000) {
			out << "Category II: Averagely balanced shallow structure (ABS)";
		}
		else {
			out << "Category III: Poorly balanced shallow structure (PBS)";
		}
	}
	else if (B >= 0) {
		if (A <= 1200) {
			out << "Category IV: Well-balanced deep structure (WBD)";
		}
		else if (A <= 3000){
			out << "Category V: Averagely balanced deep structure (ABD)";
		}
		else {
			out << "Category VI: Poorly balanced deep structure (PBD)";
		}
	}
	else {
		if (A <= 1200) {
			out << "Category VII: Well-balanced inverted structure (WBI)";
		}
		else if (A <= 3000) {
			out << "Category VIII: Averagely balanced inverted structure (ABI)";
		}
		else {
			out << "Category IX: Poorly balanced inverted structure (PBI)";
		}
	}
	out << "' at screen 0.97*width,0.94*height right font 'Courier,16'" << endl
		 << endl;

	out << "set arrow from screen 0,0.93*height to screen width,0.93*height nohead" << endl
		 << endl;

	out << "set label 'User defined layer summary' at screen 0.5*width,0.92*height center font 'Arial-Bold,16'" << endl
		 << endl;

	standard->GNUPlotTable(out,0.90);

	out << "set arrow from screen 0,0.82*height to screen width,0.82*height nohead" << endl
		 << endl;

	out << "set label 'Redefined layer summary' at screen 0.5*width,0.81*height center font 'Arial-Bold,16'" << endl
		 << endl;

	redefined->GNUPlotTable(out,0.79);

	out << "set arrow from screen 0,0.7*height to screen width,0.7*height nohead" << endl;
	out << "set arrow from screen 0,0.35*height to screen width,0.35*height nohead" << endl;
	out << "set arrow from screen 0.5*width,0 to screen 0.5*width,0.7*height nohead" << endl
		 << endl;

	out << "set multiplot" << endl
		 << endl;

	out << "set nokey" << endl;
	out << "set rmargin 3" << endl;
	out << "set ylabel 'Pavement depth (mm)'" << endl;
	out << "set yrange [ 0 : 800 ] reverse" << endl
		 << endl;

	out << "set size 0.5*width,0.35*height; set origin 0.5*width,0.35*height" << endl;
	out << "set grid xtics ytics" << endl;
	out << "set title 'Normalized curve' font 'Arial-Bold,16'" << endl;
	out << "set x2tics" << endl;
	out << "set xlabel 'Deviation from SPBC (%.mm)'" << endl;
	out << "set x2label ' '" << endl;
	out << "set xrange [ -12.5 : 12.5 ] noreverse" << endl;
	out << "set x2range [ -12.5 : 12.5 ] noreverse" << endl;
	out << "plot '-' with lines lt 1 lw 3" << endl;
	GNUPlotNormalized(out);
	out << endl;

	out << "set nox2tics" << endl
		 << endl;

	out << "set title 'Layer strength diagram' font 'Arial-Bold,16'" << endl;
	out << "set size 0.5*width,0.35*height-0.15" << endl;
	out << "set origin 0,0.15" << endl;
	out << "set grid xtics ytics mxtics" << endl;
	out << "set logscale x 10" << endl;
	out << "set bmargin 2" << endl;
	out << "set xlabel 'DN (mm/blow)' 0,1.5" << endl;
	out << "set xrange [ 0.1 : 100 ] noreverse" << endl;
	out << "set x2label" << endl;
	out << "plot '-' with steps lt 2 lw 3, \\" << endl
		 << "     '-' with steps lt 1 lw 3, \\" << endl
		 << "     '-' with steps lt 1 lw 1" << endl;
	owner->model->GNUPlotDN(out);
	standard->GNUPlotDN(out);
	GNUPlotDN(out);
	out << endl;

	out << "set origin 0.5*width,0.15" << endl;
	out << "set title 'Redefined layer strength diagram' font 'Arial-Bold,16'" << endl;
	out << "plot '-' with steps lt 2 lw 3, \\" << endl
		 << "     '-' with steps lt 1 lw 3, \\" << endl
		 << "     '-' with steps lt 1 lw 1" << endl;
	owner->model->GNUPlotDN(out);
	redefined->GNUPlotDN(out);
	GNUPlotDN(out);
	out << endl;

	out << "set yrange [0:800] noreverse" << endl;
	out << "set noborder" << endl;
	out << "set noytics" << endl;
	out << "set nogrid" << endl;
	out << "set ylabel" << endl;
	out << "set title" << endl;
	out << "set x2label" << endl;
	out << "set bmargin 0" << endl
		 << endl;

	out << "set size 0.5*width-0.077,0.35*height-0.3" << endl;
	out << "set origin 0.077,0.05" << endl;
	out << "set xlabel \"E-Mod\\n(MPa)\" -(15+36*width/height),1" << endl;
	out << "set xtics axis nomirror ('10000' 0.127, '3000' 0.394, '1000' 1.109, '300' 3.446, '100' 9.699, '30' 30.147, '10' 84.851)" << endl;
	out << "plot 0*x" << endl;
	out << "set origin 0.5*width+0.077,0.05" << endl;
	out << "plot 0*x" << endl
		 << endl;

	out << "set origin 0.077,0.1" << endl;
	out << "set xlabel \"UCS\\n(kPa)\"" << endl;
	out << "set xtics axis nomirror ('3500' 0.231, '3000' 0.512, '1500' 1.777, '750' 3.444, '250' 9.205, '100' 20.898, '25' 72.245)" << endl;
	out << "plot 0*x" << endl;
	out << "set origin 0.5*width+0.077,0.1" << endl;
	out << "plot 0*x" << endl
		 << endl;

	out << "set origin 0.077,0.15" << endl;
	out << "set xlabel \"CBR\\n(%)\"" << endl;
	out << "set xtics axis nomirror ('500' 0.200, '400' 0.558, '200' 1.653, '80' 3.621, '45' 5.696, '25' 9.048, '15' 13.529, '7' 24.654, '3' 48.042)" << endl;
	out << "plot 0*x" << endl;
	out << "set origin 0.5*width+0.077,0.15" << endl;
	out << "plot 0*x" << endl
		 << endl;

	out << "set size 0.5*width,0.35*height" << endl;
	out << "set origin 0,0.35*height" << endl;
	out << "set nokey" << endl;
	out << "set bmargin -1" << endl;
	out << "set rmargin 3" << endl;
	out << "set title 'Balance curve' font 'Arial-Bold,16'" << endl;
	out << "set ylabel 'Pavement depth (mm)'" << endl;
	out << "set yrange [ 0 : 800 ] reverse" << endl;
	out << "set ytics mirror" << endl;
	out << "set xtics border" << endl;
	out << "set x2tics border" << endl;
	out << "set border" << endl;
	out << "set grid xtics ytics" << endl;
	out << "set nologscale" << endl;
	out << "set xlabel '% of DSN_{800}' 0,0" << endl;
	out << "set xrange [ 0 : 100 ] noreverse" << endl;
	out << "set x2label 'No of Blows' 0,-0.3" << endl;
	out << "set x2range [ 0 : 100 ] noreverse" << endl;
	out << "set parametric" << endl
		 << endl;

	oldflags=out.flags();
	out.flags(oldflags | ios::showpos);
	for (i = -90, j = 760; i < 100; i += 10, j -= 40) {
	  out << "set label '" << i << "' at SPBC("
			 << i << ',' << j << ")," << (j-10) << endl;
	}
	out.flags(oldflags);

	out << "plot [t=0:800] \\" << endl;
	for (i = -90; i < 100; i += 10) {
	  out << "		 SPBC(" << i << ",t),(t) with lines lt 2 lw 1, \\" << endl;
	}
	out << "     '-' with lines lt 1 lw 1, \\" << endl
		 << "     '-' with lines lt 1 lw 3" << endl;
	GNUPlotBlows(out);
	GNUPlotDSN(out);
	out << endl;

	out << "set noparametric" << endl;
	out << "set nomultiplot" << endl
		 << endl;

	out << "set output" << endl;
	out << "reset" << endl;

	delete &out;
	delete &temp;
}

/*
 * The intent is to output a summary of all of the data...
 * Quite hard, because DCP data is hard to summarise.
 */
void DCPTest::Summary(ostream & out) {
	DCPLayer * temp;

	out.flags(ios::fixed);
	outnum(out,5,1,distance) << '\t';
	out << position << '\t';
	outnum(out,6,1,DSN800) << '\t';
	outnum(out,6,1,B) << '\t';
	outnum(out,6,1,A) << '\t';
	for (temp = standard->head; temp != 0; temp = temp->next) {
		outnum(out,6,1,temp->bottom) << '\t';
		outnum(out,6,1,temp->mean()) << '\t';
	}
	for (temp = redefined->head; temp != 0; temp = temp->next) {
		outnum(out,6,1,temp->bottom) << '\t';
		outnum(out,6,1,temp->mean()) << '\t';
	}
	out << endl;
}

/*
 * A simple constructor.
 */
DCPSet::DCPSet() {
	head = 0;
	area = road = 0;
	category = A;
	basetype = granular;
	moisture = dry;
	model = standard = 0;
	model = new DCPLayerList(this);
	standard = new DCPLayerList(this);
};

/*
 * A simple destructor.
 */
DCPSet::~DCPSet() {
	if (head != 0) {
		while (head->next != 0) {
			delete head->next;
		}
		delete head;
	}
	head = 0;
	if (area != 0) {
		delete [] area;
	}
	if (road != 0) {
		delete [] road;
	}
	if (model != 0) {
		delete model;
	}
	if (standard != 0) {
		delete standard;
	}
};

/*
 * Read in the entire data file.
 */
void DCPSet::ReadFile(istream & in) {
	char * buf, * p;
	DCPTest * temp;

	buf = copystream(in);
	if (strlen(buf) == 0) {
		err << "We seem to be missing the area..." << endl;
		exit(EXIT_FAILURE);
	}
	else {
		area = new char[strlen(buf) + 1];
		strcpy(area, buf);
	}
	delete [] buf;
	buf = copystream(in);
	if (strlen(buf) == 0) {
		err << "We seem to be missing the road number..." << endl;
		exit(EXIT_FAILURE);
	}
	else {
		road = new char[strlen(buf) + 1];
		strcpy(road, buf);
	}
	delete [] buf;

	buf = copystream(in);
	p = strtok(buf, " ");
	switch (toupper(p[0])) {
		case 'A':
			category = DCPSet::A;
			break;
		case 'B':
			category = DCPSet::B;
			break;
		case 'C':
			category = DCPSet::C;
			break;
		default:
			err << "Invalid category in input file..." << endl;
	}
	p = strtok(NULL, " ");
	switch (toupper(p[0])) {
		case 'G':
			basetype = DCPSet::granular;
			break;
		case 'C':
			basetype = DCPSet::cemented;
			break;
		default:
			err << "Invalid base type in input file..." << endl;
	}
	p = strtok(NULL, " ");
	switch (toupper(p[0])) {
		case 'W':
			moisture = DCPSet::wet;
			break;
		case 'M':
			moisture = DCPSet::moist;
			break;
		case 'O':
			moisture = DCPSet::optimum;
			break;
		case 'D':
			moisture = DCPSet::dry;
			break;
		default:
			err << "Invalid moisture condition in input file..." << endl;
	}
	delete [] buf;

	model->ReadFile(in);
	model->ReadModel(in);
	standard->ReadFile(in);

	if (head != 0) {
		while (head->next != 0) {
			delete head->next;
		}
		delete head;
	}
	head = 0;
	temp = head;
	in >> ws;
	while (!in.eof()) {
		temp = new DCPTest(this,temp);
		if (head == 0) {
			head = temp;
		}
		temp->ReadFile(in);
		in >> ws;
	}
};

/*
 * Calculate all of the DCP tests in this set.
 */
void DCPSet::Calculate() {
	DCPTest * temp;

	for (temp = head; temp != 0; temp = temp->next) {
		temp->Calculate();
	}
};

/*
 * Dump all of the data for debugging.
 */
void DCPSet::Dump(ostream & out) {
	DCPTest * temp;

	out << area << endl
		 << road << endl;
	switch (category) {
		case DCPSet::A:
			out << "A";
			break;
		case DCPSet::B:
			out << "B";
			break;
		case DCPSet::C:
			out << "C";
			break;
	}
	out << '\t';
	switch (basetype) {
		case DCPSet::granular:
			out << "Granular";
			break;
		case DCPSet::cemented:
			out << "Cemented";
			break;
	}
	out << '\t';
	switch (moisture) {
		case DCPSet::wet:
			out << "Wet";
			break;
		case DCPSet::moist:
			out << "Moist";
			break;
		case DCPSet::optimum:
			out << "Optimum";
			break;
		case DCPSet::dry:
			out << "Dry";
			break;
	}
	out << endl;

	model->Dump(out);
	standard->Dump(out);

	if (head == 0) {
		out << "Null head" << endl;
	}
	else {
		for (temp = head; temp != 0; temp = temp->next) {
			temp->Dump(out);
		}
	}
};

/*
 * Send this whole mess to GNUPlot, test by test.
 */
void DCPSet::GNUPlot(const char * output) {
	DCPTest * temp;
	int plotno = 0;

	for (temp = head; temp != 0; temp = temp->next) {
		temp->GNUPlot(output, ++plotno);
	}
};

/*
 * Try to make a summary file...
 */
void DCPSet::Summary(const char * output) {
	DCPTest * temp;
	DCPLayer * layer;
	char filename[200];

	ostrstream & fname = * new ostrstream(filename, 200);
	fname << output << ".sum";
	fname.put('\0');
	ofstream & out = * new ofstream(filename, ios::trunc);

	out << "Dist." << '\t';
	out << "Pos." << '\t';
	out << "DSN800" << '\t';
	out << "  B   " << '\t';
	out << "  A   " << '\t';
	layer = standard->head;
	while (layer != 0) {
		outnum(out,6,1,layer->bottom) << '\t';
		layer = layer->next;
	}
	out << endl;

	for (temp = head; temp != 0; temp = temp->next) {
		temp->Summary(out);
	}

	delete &out;
	delete &fname;
}

/*
 * The main routine...
 */
int PASCAL WinMain(HINSTANCE, HINSTANCE , LPSTR lpCmdLine, int) {
	char * output, * temp, * input;
	ifstream in;
	DCPSet * set;

	input = new char[strlen(lpCmdLine)+1];
	input = strcpy(input, lpCmdLine);
	temp = input;
	while (*temp != '\0') {
		temp++;
	}
	temp++[0]='\0';
	if (strlen(input) == 0) {
		err << "Try typing the name of an input file after the program name..." << endl;
		exit(EXIT_FAILURE);
	}
	output = new char[strlen(input)+1];
	strcpy(output, input);
	temp = output;
	while (*temp != '\0' && *temp != '.') {
		temp++;
	}
	temp[0]='\0';

	in.open(input); /*ios::nocreate*/
	in.peek();
	if (in.eof()) {
		err << "The file does not exist or is empty..." << endl;
		exit(EXIT_FAILURE);
	}

	SetCursor(LoadCursor((HINSTANCE)NULL, IDC_WAIT));

	set = new DCPSet();
	set->ReadFile(in);
	set->Calculate();
#if defined(_DEBUG)
	err.flags(ios::fixed);
	set->Dump(err);
#endif
	set->GNUPlot(output);
	set->Summary(output);
	delete set;

	SetCursor(LoadCursor((HINSTANCE)NULL, IDC_ARROW));

	delete [] output;
	in.close();
	return (0);
}

} // namespace OP
