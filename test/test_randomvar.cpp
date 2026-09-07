/**************************************************************************

	TEST_RANDOMVAR.CPP - A test harness for randomvar.h.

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

	History:
		2026/09/07 - Created by Jeremy Lea <reg@openpave.org>

**************************************************************************/

#include "randomvar.h"
#include <cmath>
#include <cstdio>

using namespace OP;

static void
check(bool ok, const char * what)
{
	if (!ok)
		printf("Failed! (%s)\n",what);
}

static void
test_randomvar1()
{
	house<int> h;
	randomvar<int> a = h.make_rv(distribution::normal,10.0f,2.0f);
	check(a.get_random() == &h && a.get_rv().mean() == 10.0f,"make_rv");
	// copies share the variable
	randomvar<int> b(a);
	check(&b.get_rv() == &a.get_rv() && b.get_random() == &h,"rv copy");
	randomvar<int> & ra = a;
	a = ra;
	check(&a.get_rv() == &b.get_rv() && a.get_rv().mean() == 10.0f,
		"rv self assign");
	randomvar<int> c = h.make_rv(distribution::dirac,3.0f,0.0f);
	c = a;
	check(&c.get_rv() == &a.get_rv() && c.get_random() == &h,"rv assign");
	randomvar<int> d(std::move(b));
	check(&d.get_rv() == &a.get_rv(),"rv move");
	b = std::move(d);
	check(&b.get_rv() == &a.get_rv(),"rv move assign");
}

static void
test_randomvar2()
{
	house<int> h;
	randomvar<int> a = h.make_rv(distribution::normal,10.0f,2.0f);
	randomvar<int> u = h.make_rv(distribution::uniform,0.0f,1.0f);
	realization<int> r = a.realize();
	check(float(r) == 10.0f,"realize starts at the mean");
	// empty handles can be copied and assigned
	realization<int> e;
	realization<int> e2(e);
	e2 = e;
	e2 = r;
	check(float(e2) == 10.0f,"assign over empty");
	realization<int> & rr = r;
	r = rr;
	check(float(r) == 10.0f,"self assign");
	realization<int> s(r);
	s = a.realize();
	check(float(s) == 10.0f && float(r) == 10.0f,"assign over shared");
	realization<int> ur = u.realize();
	// roll the dice and everything gets a value
	h.rolldice();
	check(std::isfinite(float(r)) && std::isfinite(float(ur))
	   && float(ur) >= 0.0f && float(ur) <= 1.0f,"rolldice");
	const float sv = float(s);
	realization<int> m(std::move(s));
	check(float(m) == sv,"move");
	e = std::move(m);
	check(float(e) == sv,"move assign");
}

static void
test_randomvar3()
{
	// a realization can outlive its house
	realization<int> keep;
	{
		house<int> h;
		randomvar<int> a = h.make_rv(distribution::normal,5.0f,1.0f);
		keep = a.realize();
		realization<int> gone = a.realize();
		h.rolldice();
	}
	check(std::isfinite(float(keep)),"outlives house");
}

int
main()
{
	printf("Test 1:\n");
	test_randomvar1();
	printf("Test 2:\n");
	test_randomvar2();
	printf("Test 3:\n");
	test_randomvar3();
	return 0;
}
