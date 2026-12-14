/**************************************************************************

	DCP.H - Analysis of dynamic cone penetrometer tests.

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

	Portions Copyright (C) 2006-2026 OpenPave.org.

	Contributor(s): Jeremy Lea <reg@openpave.org>.

	Purpose:
		This file contains the classes to analyse a dynamic cone
		penetrometer (DCP) test.  The analysis is over the top 800 mm
		of the pavement, and finds the number of blows to reach that
		depth (DSN800), the balance of the pavement (B and A), the
		penetration rate of a set of user defined layers, and a set of
		layers redefined from the measurements statistically.

	History:
		2026/12/07 - Created by Jeremy Lea <reg@openpave.org>, from
			the EasyDCP program.

**************************************************************************/

#pragma once
#ifndef __DCP_H
#define __DCP_H

#include "mathplus.h"
#include <string>

/*
 * By default DCP readings and analysis are performed over 800 mm.
 * By convention, DN is the penetration rate per blow and DSN800
 * is the number of blows to 800 mm.
 */
#define DCP_DEPTH 800

/*
 * The relationships between the penetration rate and other properties.
 * These are from the meta-analysis of published models in Lea, J.D.,
 * Wu, R. and Harvey, J.T. (2022), "Meta-Analysis of Soil Property
 * Relationships and Construction Platform Design", Transportation
 * Research Record, https://doi.org/10.1177/03611981221122785.
 *
 * The elastic modulus (MPa) is the reference property, so everything
 * else is converted via that:
 *     log10(E)  = EMOD_A + EMOD_B*log10(DN)
 *     log10(E)  = CBR_A + CBR_B*log10(CBR)      (in-situ CBR, %)
 *     log10(DN) = UCS_A + UCS_B*log10(UCS)      (UCS in kPa)
 *
 * These are also read by dcpsvg.py to make the scales on the report, so
 * keep each of them as a plain number.
 */
#define DCP_EMOD_A  2.64594644
#define DCP_EMOD_B -0.59529914
#define DCP_CBR_A   1.21055556
#define DCP_CBR_B   0.66525202
#define DCP_UCS_A   3.62281141
#define DCP_UCS_B  -1.00626091

namespace OP {

/*
 * A layer in the pavement, as seen by the DCP.  The penetration rate
 * (DN, in mm/blow) within a layer is taken to be log-normal.
 */
struct DCPlayer
{
	double top;					// Depth of the top of the layer (mm)
	double bottom;				// Depth of the bottom of the layer (mm)
	double lambda;				// Mean of log10(DN)
	double zeta;				// Standard deviation of log10(DN)
	unsigned points;			// Number of measurements in the layer

	// The mean DN.  The moments are those of a log-normal distribution
	// in natural logs, so the variance of log10(DN) is scaled by ln(10).
	double mean() const noexcept {
		return pow(10,lambda+M_LN10*zeta*zeta/2);
	}
	// The standard deviation of DN.
	double stddev() const noexcept {
		return mean()*sqrt(pow(10,M_LN10*zeta*zeta)-1);
	}
	// The DN which is z standard deviations from the median.
	double range(double z) const noexcept {
		return pow(10,lambda+z*zeta);
	}
};

/*
 * The DCP-DN design catalogue for low volume roads.  For each traffic
 * load class this has the highest DN which is allowed in each of five
 * layers (which end at 150, 300, 450, 600 and 800 mm), and the lowest
 * DSN800.  These are for the moisture which the pavement is expected to
 * have in service, so a test must be done in, or adjusted to, that
 * condition before it is compared with them.
 *
 * The catalogue is from Ministry of Transport and Public Works, Malawi
 * (2019), as given in Table 5-12 of Rolt, J. et al. (2020), "Rural Road
 * Note 01: A Guide on the Application of Pavement Design Methods for Low
 * Volume Rural Roads", ReCAP.
 */
struct DCPdesign
{
	static const unsigned layers = 5;

	const char * name;			// The traffic load class
	double traffic;				// The most traffic for it (million SAs)
	double DN[layers];			// The highest DN in each layer (mm/blow)
	double DSN800;				// The lowest DSN800 (blows)

	// The depth of the bottom of a layer of the catalogue (mm).
	static double bottom(unsigned i);
	// The class for the design traffic (million standard axles).
	static const DCPdesign & find(double traffic);
};

/*
 * The extra information which is only used for the plots and the report.
 */
struct DCPreport
{
	enum class base { granular, cemented };
	enum class moisture { wet, moist, optimum, dry };

	const char * area = nullptr;		// Where the road is
	const char * road = nullptr;		// The road name or number
	double distance = 0.0;				// Distance along the road (km)
	const char * position = nullptr;	// Position across the road
	const char * date = nullptr;		// When it was tested
	char category = 'A';				// Road category (A, B or C)
	base basetype = base::granular;
	moisture condition = moisture::dry;
	// The expected pavement, as the depth to the bottom of each layer
	// (mm) and the DN expected in it.
	unsigned nm = 0;
	const double * md = nullptr;
	const double * mDN = nullptr;
	// The design traffic (million standard axles).  If this is not zero
	// then the test is checked against the design catalogue, which is
	// drawn in place of the expected pavement.
	double traffic = 0.0;
};

/*
 * The plots of a test: the balance curve (blows and percentage of DSN800
 * with depth), and the layer strength diagram (DN with depth).
 */
enum class DCPplot { balance, strength };

struct dcp_test;

/*
 * A single DCP test.
 */
class DCPtest
{
public:
	DCPtest() = delete;
	// The test is np readings of the penetration (mm), with the number
	// of blows before each.  The first is the reading before any
	// blows, so its number of blows is ignored.  A negative number of
	// blows means that the DCP was stopped and the material down to
	// this reading was removed, and gives the DN to assume for it.  If
	// the test stops before 800 mm then the last DN is extended.
	//
	// The user defined layers are given by the depth of the bottom of each
	// layer (mm).  There can be up to six, and the last must be 800.
	DCPtest(unsigned np, const double * blows, const double * depth,
			unsigned nl, const double * layers);
	DCPtest(const DCPtest & ) = delete;
	DCPtest(DCPtest && ) = delete;
	DCPtest & operator = (const DCPtest & ) = delete;
	DCPtest & operator = (DCPtest && ) = delete;
	~DCPtest();

	// The number of blows to reach 800 mm.
	double DSN800() const noexcept;
	// The balance number, from the standard pavement balance curve
	// which best fits the test.
	double B() const noexcept;
	// The area between the test and that curve (%.mm).
	double A() const noexcept;
	// The user defined layers, or those redefined from the test.
	unsigned layers(bool redefined) const noexcept;
	DCPlayer layer(bool redefined, unsigned i) const;
	// The test within a layer of the design catalogue.
	DCPlayer design(unsigned i) const;
	// One of the plots of the test, as an SVG image.  The layer
	// strength diagram uses the expected pavement and design traffic
	// from the report information, and the rest of that is ignored.
	std::string SVG(DCPplot plot, const DCPreport & info = DCPreport()) const;
	// A report on the test, as an HTML page with both of the plots.
	std::string HTML(const DCPreport & info) const;

private:
	dcp_test * test;
};

} // namespace OP

#endif // DCP_H
