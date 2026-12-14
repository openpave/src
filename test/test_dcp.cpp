/**************************************************************************

	TEST_DCP.CPP - A test harness for dcp.h.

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
		This analyses one DCP test, and checks the results against
		those from the original EasyDCP program.  If a file name is
		given then the report for the test is written to it, with the
		two plots beside it.

**************************************************************************/

#include "dcp.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <string>

using namespace OP;

static int failed = 0;

static void
check(const char * name, double got, double want)
{
	// The results are only checked to one decimal place.
	bool ok = (fabs(got-want) <= 0.05001);

	printf("%-22s %10.4f %8.1f %s\n",name,got,want,(ok ? "" : "FAILED"));
	if (!ok)
		failed++;
}

int
main(int argc, char * argv[])
{
	// Readings at every five blows, starting from 35 mm.
	const double depth[] = {35, 91, 143, 185, 218, 234, 251, 263, 276, 292,
		305, 317, 330, 341, 354, 370, 388, 410, 451, 496, 536, 582, 630,
		685, 750, 812};
	const unsigned np = sizeof(depth)/sizeof(depth[0]);
	double blows[np];
	const double layers[] = {25, 125, 800};
	const double expected[] = {1, 10, 50};
	// The depths and mean DN for the layers.
	const double defined[][2] = {{25, 11.2}, {125, 10.3}, {800, 8.3}};
	const double redefined[][2] = {{183, 9.5}, {375, 3.1}, {800, 10.5}};
	const double design[][2] = {{150, 10.1}, {300, 3.6}, {450, 6.1},
		{600, 9.1}, {800, 12.2}};
	unsigned i;

	for (i = 0; i < np; i++)
		blows[i] = 5;
	DCPtest test(np,blows,depth,3,layers);

	check("DSN800",test.DSN800(),126.9);
	check("B",test.B(),10.4);
	check("A",test.A(),5209.0);
	check("user defined layers",test.layers(false),3);
	for (i = 0; i < test.layers(false) && i < 3; i++) {
		check("  bottom",test.layer(false,i).bottom,defined[i][0]);
		check("  mean DN",test.layer(false,i).mean(),defined[i][1]);
	}
	check("redefined layers",test.layers(true),3);
	for (i = 0; i < test.layers(true) && i < 3; i++) {
		check("  bottom",test.layer(true,i).bottom,redefined[i][0]);
		check("  mean DN",test.layer(true,i).mean(),redefined[i][1]);
	}

	// The same test in the layers of the design catalogue.
	for (i = 0; i < DCPdesign::layers; i++) {
		check("  bottom",test.design(i).bottom,design[i][0]);
		check("  bottom",DCPdesign::bottom(i),design[i][0]);
		check("  mean DN",test.design(i).mean(),design[i][1]);
	}
	// The traffic classes are found by their upper limits.
	check("DSN800 for 0.001",DCPdesign::find(0.001).DSN800,39);
	check("DSN800 for 0.1",DCPdesign::find(0.1).DSN800,73);
	check("DSN800 for 0.11",DCPdesign::find(0.11).DSN800,100);
	check("base DN for 1.0",DCPdesign::find(1.0).DN[0],2.5);
	try {
		DCPdesign::find(1.5);
		printf("Too much design traffic was not rejected! FAILED\n");
		failed++;
	} catch (std::invalid_argument &) {
	}

	// A test which stops dead before 800 mm cannot be extended.
	try {
		const double stuck[] = {0, 100, 200, 200};
		DCPtest bad(4,blows,stuck,3,layers);
		printf("A stuck DCP was not rejected! FAILED\n");
		failed++;
	} catch (std::invalid_argument &) {
	}
	// Nor can the DCP come back up.
	try {
		const double up[] = {0, 100, 90, 900};
		DCPtest bad(4,blows,up,3,layers);
		printf("A rising DCP was not rejected! FAILED\n");
		failed++;
	} catch (std::invalid_argument &) {
	}

	// The moments of DN are those of a log-normal distribution.
	{
		DCPlayer l;
		l.top = 0, l.bottom = 800, l.lambda = 1, l.zeta = 0.5, l.points = 10;
		check("log-normal mean",l.mean(),19.4);
		check("log-normal deviation",l.stddev(),32.3);
	}
	// A uniform material has no variation to tell layers apart with, and
	// a straight balance curve.
	{
		double steady[161], hits[161];
		const double one[] = {800};
		for (i = 0; i < 161; i++)
			steady[i] = 5*i, hits[i] = 5;
		DCPtest flat(161,hits,steady,1,one);
		check("uniform DSN800",flat.DSN800(),800);
		check("uniform B",flat.B(),0);
		check("uniform A",flat.A(),0);
		check("uniform layers",flat.layers(true),1);
		check("  mean DN",flat.layer(true,0).mean(),1);
		check("  deviation",flat.layer(true,0).stddev(),0);
	}
	// Two uniform materials are still two layers, but can be joined.
	{
		double two[121], hits[121];
		const double one[] = {800}, both[] = {400, 800};
		for (i = 0; i < 121; i++)
			two[i] = (i <= 80 ? 5*i : 400+10*(i-80)), hits[i] = 5;
		DCPtest split(121,hits,two,2,both);
		check("two uniform layers",split.layers(true),2);
		check("  bottom",split.layer(true,0).bottom,400);
		check("  mean DN",split.layer(true,0).mean(),1);
		check("  mean DN",split.layer(true,1).mean(),2);
		DCPtest joined(121,hits,two,1,one);
		check("joined uniform layers",joined.layers(true),1);
	}
	// Readings which are not whole millimetres apart.
	{
		double part[20], hits[20];
		for (i = 0; i < 20; i++)
			part[i] = 42.5*i, hits[i] = 5;
		DCPtest frac(20,hits,part,3,layers);
		check("fractional B",frac.B(),0);
		check("fractional A",frac.A(),0);
	}

	if (argc > 1) {
		DCPreport info;
		info.area = "Lab";
		info.road = "ECI179";
		info.distance = 2;
		info.position = "Bainer";
		info.date = "2007-10-27";
		info.category = 'C';
		info.condition = DCPreport::moisture::wet;
		info.nm = 3;
		info.md = layers;
		info.mDN = expected;
		// The design traffic can be given to get the design check.
		if (argc > 2)
			info.traffic = atof(argv[2]);
		const std::string name(argv[1]);
		std::ofstream out(name);
		out << test.HTML(info);
		std::ofstream bal(name + "-balance.svg");
		bal << test.SVG(DCPplot::balance);
		std::ofstream str(name + "-strength.svg");
		str << test.SVG(DCPplot::strength,info);
		if (!out || !bal || !str) {
			printf("Unable to write %s! FAILED\n",argv[1]);
			failed++;
		}
	}

	return (failed ? 1 : 0);
}
