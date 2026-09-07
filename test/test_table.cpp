/**************************************************************************

	TEST_TABLE.CPP - A test harness for axis.h and table.h.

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

	Portions Copyright (C) 2016-2022 OpenPave.org.

	Contributor(s): Jeremy Lea <reg@openpave.org>.

	History:
		2016/03/05 - Created by Jeremy Lea <reg@openpave.org>

**************************************************************************/

#include <cstdio>
#include "mathplus.h"
#include "axis.h"
#include "table.h"

using namespace OP;

struct keyA {
	int i;
	keyA() noexcept : i(0) {}
	explicit keyA(int s) noexcept : i(s) {}
	int compare (const keyA & k) const noexcept { printf("."); return (i==k.i ? 0 : SGN(i-k.i)); }
	bool operator == (const keyA & k) const noexcept { return (i==k.i); }
	bool operator < (const keyA & k) const noexcept { return (i< k.i); }
	bool operator <= (const keyA & k) const noexcept { return (i<=k.i); }
	bool operator > (const keyA & k) const noexcept { return (i> k.i); }
	bool operator >= (const keyA & k) const noexcept { return (i>=k.i); }
};

static void
test_axis1()
{
	const int d1[12] = {1,2,3,4,5,6,7,8,9,10,11,12};
	const int d2[4] = {1,2,3,4};

	axis<keyA> ax;
	axis<keyA,keyA> ax2(ax);
	for (unsigned i = 0; i < 12; i++)
		ax.add(keyA(d1[i]));
	for (unsigned i = 0; i < 4; i++)
		ax2.add(keyA(d2[i]),keyA(1));
	ax2.add(keyA(1),keyA(12));
	keyA a, b;
	a = ax[1];
	std::tie(b,a) = ax2[1];
}

static void
test_axis2()
{
	const int d[4] = {1,2,3,4};

	axis<int> ax;
	axis<int,int> ax2(ax);
	axis<int,int,int> ax3(ax2);
	for (unsigned i = 0; i < 4; i++)
		ax.add(d[i]);
	for (unsigned i = 0; i < 4; i++)
		ax2.add(d[i],1);
	ax2.add(1,4);
	ax3.add(1,1,1);
	int a, b, c;
	a = ax[1];
	std::tie(b,a) = ax2[1];
	std::tie(c,b,a) = ax3[0];
}

static void
test_table1()
{
	const int d1[4] = {1,2,4,5};

	axis<keyA> ax;
	for (unsigned i = 0; i < 4; i++)
		ax.add(keyA(d1[i]));
	table<double,axis<keyA>> tbl(ax);
	ax.add(keyA(3));
	for (unsigned i = 0; i < 5; i++)
		tbl[i] = double(i);
	axis<unsigned,keyA> ax2(ax);
	for (unsigned i = 0; i < 4; i++)
		ax2.add(i,keyA(2));
	table<double,axis<keyA>,axis<unsigned,keyA>> tbl2(ax,ax2);
	(void)tbl2(1,1);
	(void)tbl2(keyA(2),ax2[2]);
}

static void
check(bool ok, const char * what)
{
	if (!ok)
		printf("Failed! (%s)\n",what);
}

// A value that points at itself, so the table cannot memmove() it.
struct val {
	double d;
	val * me;
	val(double v = 0.0) noexcept : d(v), me(this) {}
	val(const val & v) noexcept : d(v.d), me(this) {}
	val & operator = (const val & v) noexcept { d = v.d; return *this; }
	bool ok() const noexcept { return (me == this); }
};
static_assert(!is_relocatable<val>::value,"val must not be relocatable");

template<class T>
static bool
allok(const T & t)
{
	for (unsigned i = 0; i < t.length(); i++) {
		if (!t[i].ok())
			return false;
	}
	return true;
}

static void
test_table2()
{
	// One axis, with the keys added out of order so that the sort order
	// is not the insertion order.
	const int d[5] = {3,1,4,0,2};
	axis<int> ax;
	for (unsigned i = 0; i < 5; i++)
		ax.add(d[i]);
	table<val,axis<int>> t1(ax);
	check(t1.length() == 5 && allok(t1),"1d constructed");
	for (int k = 0; k < 5; k++)
		t1(k) = val(double(k));
	ax.remove(2);
	check(t1.length() == 4 && t1(0).d == 0.0 && t1(1).d == 1.0
	   && t1(3).d == 3.0 && t1(4).d == 4.0 && allok(t1),"1d remove middle");
	ax.remove(4);
	check(t1.length() == 3 && t1(3).d == 3.0 && allok(t1),"1d remove last");
	ax.remove(0);
	check(t1.length() == 2 && t1(1).d == 1.0 && t1(3).d == 3.0 && allok(t1),
		"1d remove first");
	ax.add(2);
	check(t1.length() == 3 && t1(1).d == 1.0 && t1(3).d == 3.0 && allok(t1),
		"1d add after remove");

	// Two independent axes: rows 0..2 and columns 0..3.
	axis<int> ar, ac;
	for (int i = 0; i < 3; i++)
		ar.add(i);
	for (int j = 0; j < 4; j++)
		ac.add(j);
	table<val,axis<int>,axis<int>> t2(ar,ac);
	check(t2.length() == 12 && allok(t2),"2d constructed");
	for (int i = 0; i < 3; i++)
		for (int j = 0; j < 4; j++)
			t2(i,j) = val(double(10*i+j));
	bool good = true;
	ac.remove(1);
	for (int i = 0; i < 3; i++)
		for (int j = 0; j < 4; j++)
			if (j != 1 && t2(i,j).d != double(10*i+j))
				good = false;
	check(good && t2.length() == 9 && allok(t2),"2d remove column");
	ar.remove(0);
	for (int i = 1; i < 3; i++)
		for (int j = 0; j < 4; j++)
			if (j != 1 && t2(i,j).d != double(10*i+j))
				good = false;
	check(good && t2.length() == 6 && allok(t2),"2d remove row");
	ac.remove(3);
	for (int i = 1; i < 3; i++)
		for (int j = 0; j < 3; j++)
			if (j != 1 && t2(i,j).d != double(10*i+j))
				good = false;
	check(good && t2.length() == 4 && allok(t2),"2d remove last column");
	ar.remove(2);
	check(good && t2.length() == 2 && t2(1,0).d == 10.0 && t2(1,2).d == 12.0
	   && allok(t2),"2d remove last row");
	// Emptying one axis empties the table, but the other axis keeps its
	// keys, so the table must come back at the right size.
	ac.empty();
	check(t2.length() == 0,"2d empty");
	ac.add(5);
	check(t2.length() == 1 && t2(1,5).d == 0.0 && allok(t2),"2d refill");
	ar.add(7);
	check(t2.length() == 2 && t2(7,5).d == 0.0 && allok(t2),"2d regrow");
}


int
main()
{
	std::printf("Test Axis 1:\n");
	test_axis1();
	std::printf("Test Axis 2:\n");
	test_axis2();
	std::printf("Test Table 1:\n");
	test_table1();
	std::printf("Test Table 2:\n");
	test_table2();
	return 0;
}
