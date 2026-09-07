/**************************************************************************

	TEST_SET.CPP - A test harness for set.h.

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
		2002/11/05 - Created by Jeremy Lea <reg@openpave.org>

**************************************************************************/

#define TEST_TREES
#include "list.h"
#include "mathplus.h"
#include "set.h"
#include "tree.h"
#include <stdio.h>

using namespace OP;

#define N 10

struct key {
	int i;
	key() : i(0) {}
	key(int s) : i(s) {}
	int compare (const key & k) const { return (i==k.i ? 0 : SGN(i-k.i)); }
	bool operator == (const key & k) const { return (i==k.i); }
	bool operator < (const key & k) const { return (i< k.i); }
	bool operator <= (const key & k) const { return (i<=k.i); }
	bool operator > (const key & k) const { return (i> k.i); }
	bool operator >= (const key & k) const { return (i>=k.i); }
};
struct pair : public key {
	double d;
	pair() : key(), d(0.0) {}
	pair(int s, double v) : key(s), d(v) {}
};
struct value {
	double d;
	value() : d(0.0) {}
	value(double v) : d(v) {}
};

template<class T>
void fset_print(const fset<T> & t) {
	printf("t = {");
	for (unsigned i = 0; i < t.length(); i++)
		printf("%i%s",t[i],(i == t.length()-1 ? "" : ","));
	printf("}\n");
}

static void
test_set1a()
{
	const int d1[14] = {1,2,2,3,4,4,5,6,7,8,9,10,11,12};
	const int d2[4] = {1,1,1,1};
	cset<int> t(14,d1,10);
	fset_print(t);
	t.empty();
	t.resize(10);
	t.add(d1,14);
	t.add(d2,4);
	fset_print(t);
	t.sort();
	fset_print(t);
	t.empty();
	t.add(d2,4);
	fset_print(t);
	t.sort();
	fset_print(t);
	t.add(2);
	t.add(2);
	t.add(3);
	fset_print(t);
	t.sort();
	t.remove();
	t.remove(0);
	fset_print(t);
	t.add(0,d1,7);
	fset_print(t);
	t.remove();
	t.remove(0);
	t.sort();
	fset_print(t);
}

template<class K, class V>
void kfset_print(const kfset<K,V> & t) {
	printf("k = {");
	for (unsigned i = 0; i < t.length(); i++) {
		K & k = t[i];
		printf("%i:%4.2f%s",k.i,t[k].d,(i == t.length()-1 ? "" : ","));
	}
	printf("}\n");
}

static void
test_set1b()
{
	koset<key,pair> k(7);
	kfset_print(k);
	k.add(pair(2,1.5));
	k.add(pair(1,0.5));
	kfset_print(k);
	k.sort();
	kfset_print(k);
	k.add(pair(1,1.5));
	kfset_print(k);
	k.sort();
	kfset_print(k);
}

template<class K, class V>
void kiset_print(const kiset<K,V> & t) {
	printf("i = {");
	for (unsigned i = 0; i < t.length(); i++) {
		const K & k = t.getindex(i);
		printf("%i:%i %4.2f%s",i,k.i,t[k].d,(i == t.length()-1 ? "" : ","));
	}
	printf("}\n");
}

static void
test_set1c()
{
	kiset<key,pair> i(7);
	kiset_print(i);
	i.add(pair(2,1.5));
	i.add(pair(1,0.5));
	kiset_print(i);
	i.add(pair(1,1.5));
	kiset_print(i);
}

template<class K, class V>
void afset_print(const afset<K,V> & t) noexcept {
	printf("a = {");
	for (unsigned i = 0; i < t.length(); i++) {
		K & k = t.getkey(i);
		printf("%i:%4.2f%s",k.i,t[k].d,(i == t.length()-1 ? "" : ","));
	}
	printf("}\n");
}

static void
test_set1d()
{
	aoset<key,value> a(7);
	afset_print(a);
	a.add(key(2),value(1.5));
	a.add(key(1),value(0.5));
	afset_print(a);
	a.sort();
	afset_print(a);
	a.add(key(1),value(1.5));
	afset_print(a);
	a.sort();
	afset_print(a);
}

static void
test_set2()
{
	unsigned i, j, l = 10;
	oset<double> t(0,N);
	while (l-- > 0) {
		t.empty();
		for (i = 0; i < N; i++)
			t.add(RAND(-N,N));
		//for (j = 0; j < N; j++)
		//	printf("%4.2f\n",t[j]);
		t.sort();
		printf(".");
		fflush(NULL);
		for (i = 1; i < N; i++) {
			if (t[i-1] > t[i]) {
				printf("Failed! (%i)\n",i);
				for (j = (i<2?0:i-2); j < MIN(i+3,N); j++)
					printf("%4.2f\n",t[j]);
			}
		}
	}
}

static void
test_set3()
{
	unsigned i, j, l = 10;
	iset<double> t(0,N);

	while (l-- > 0) {
		t.empty();
		for (i = 0; i < N; i++)
			t.add(RAND(-N,N));
		//for (j = 0; j < N; j++)
		//  printf("%4.2f\n",t[j]);
		printf(".");
		fflush(NULL);
		for (i = 1; i < N; i++) {
			if (t.getindex(i-1) > t.getindex(i)) {
				printf("Failed! (%i)\n",i);
				for (j = (i<2?0:i-2); j < MIN(i+3,N); j++)
					printf("%4.2f\n",t[j]);
			}
		}
	}
}

static void
test_set4()
{
	unsigned i, l = 100;
	kiset<key,pair> t(0,N);

	while (l-- > 0) {
		t.empty();
		for (i = 0; i < N; i++) {
			int s = int(floor(RAND(0,N)));
			double v = double(i);
			//printf("Add %i:%i %4.2f\n",i,s,v);
			t.add(pair(s,v));
			//kiset_print(t);
		}
		//for (j = 0; j < N; j++)
		//  printf("%4.2f\n",t[j]);
		printf(".");
		fflush(NULL);
		for (i = 1; i < t.length(); i++) {
			if (t.getindex(i-1).i > t.getindex(i).i) {
				printf("Failed! (%i)\n",i);
				kiset_print(t);
			}
		}
	}
}

static void
test_set6a()
{
	ktree_llrb<key,pair> bst;

	unsigned i, l = 1;
	while (l-- > 0) {
		fflush(NULL);
		for (i = 0; i < N; i++) {
			int s = int(floor(RAND(0,10*N)));
			double v = double(i);
			printf("Inserting %d: %f\n",s,v);
			bst.add(pair(s,v));
			printf("Dumping: %u\n",bst.length());
			bst.print();
			printf("\n");
		}
		for (i = 0; i < bst.length(); i++) {
			key k = bst[i];
			if (bst.getposition(k) != i)
				printf("ooops\n");
		}
		for (i = 0; i < bst.length(); i++) {
			key k = bst.getatorder(i);
			if (bst.getorderof(k) != i)
				printf("ooops\n");
		}
		for (i = 0; bst.length() > 0 && i < N; i++) {
			bst.remove(key(bst[0]));
			printf("Dumping: %u\n",bst.length());
			bst.print();
			printf("\n");
		}
	}
	printf("\n");
}

static void
test_set6b()
{
	ktree_avl<key,pair> bst;

	unsigned i, l = 1;
	while (l-- > 0) {
		fflush(NULL);
		for (i = 0; i < N; i++) {
			int s = int(floor(RAND(0,10*N)));
			double v = double(i);
			printf("Inserting %d: %f\n",s,v);
			bst.add(pair(s,v));
			printf("Dumping: %u\n",bst.length());
			bst.print();
			printf("\n");
		}
		for (i = 0; i < bst.length(); i++) {
			key k = bst[i];
			if (bst.getposition(k) != i)
				printf("ooops\n");
		}
		for (i = 0; i < bst.length(); i++) {
			key k = bst.getatorder(i);
			if (bst.getorderof(k) != i)
				printf("ooops\n");
		}
		for (i = 0; bst.length() > 0 && i < N; i++) {
			bst.remove(key(bst[0]));
			printf("Dumping: %u\n",bst.length());
			bst.print();
			printf("\n");
		}
	}
	printf("\n");
}

static int live = 0;

static void
check(bool ok, const char * what)
{
	if (!ok)
		printf("Failed! (%s)\n",what);
}

struct selem : public listelement_s<selem> {
	int i;
	selem(int s, selem * n = nullptr)
	  : listelement_s<selem>(n), i(s) { live++; }
	~selem() { live--; }
	selem * getnext() const { return next; }
};
struct slist : public list_single<selem> {
	using list_single<selem>::insert;
	using list_single<selem>::remove;
	using list_single<selem>::pop;
	using list_single<selem>::isempty;
	using list_single<selem>::length;
	selem * head() const { return next; }
};

struct delem : public listelement_d<delem> {
	int i;
	delem(delem * p, delem * n, int s)
	  : listelement_d<delem>(p,n), i(s) { live++; }
	~delem() { live--; }
	delem * getprev() const { return prev; }
	delem * getnext() const { return next; }
};
struct dlist : public list_double<delem> {
	using list_double<delem>::insert;
	using list_double<delem>::remove;
	using list_double<delem>::pop;
	using list_double<delem>::length;
	using list_double<delem>::empty;
	delem * head() const { return first; }
	delem * tail() const { return last; }
};

struct olist;
struct oelem : public listelement_o<olist,oelem> {
	int i;
	oelem(olist * o, oelem * p, oelem * n, int s)
	  : listelement_o<olist,oelem>(o,p,n), i(s) { live++; }
	~oelem() { live--; }
	using listelement_o<olist,oelem>::position;
	olist * getowner() const { return owner; }
};
struct olist : public list_owned<olist,oelem> {
	using list_owned<olist,oelem>::insert;
	using list_owned<olist,oelem>::remove;
	using list_owned<olist,oelem>::pop;
	using list_owned<olist,oelem>::length;
	oelem * head() const { return first; }
	oelem * tail() const { return last; }
	friend class listelement_o<olist,oelem>;
};

static void
test_list1()
{
	slist a;
	a.insert(new selem(1));
	a.insert(new selem(2));
	a.insert(new selem(3));
	check(a.length() == 3,"insert");
	selem * t = a.remove();
	check(t != nullptr && t->i == 3 && a.length() == 2,"remove tail");
	delete t;
	selem * m = a.head()->getnext();
	check(a.remove(m) == m && a.length() == 1 && a.head()->i == 1,
		"remove middle");
	delete m;
	selem * h = new selem(0,a.head());
	check(a.insert(h) == h && a.head() == h && a.length() == 2,
		"insert head");
	check(a.pop() == h,"pop");
	delete h;
	slist b;
	b.insert(new selem(9));
	b = std::move(a);
	check(b.length() == 1 && b.head()->i == 1 && a.length() == 0,
		"move assign");
	slist & r = b;
	b = std::move(r);
	check(b.length() == 1,"self assign");
	while (!b.isempty())
		delete b.pop();
	check(b.pop() == nullptr && b.remove() == nullptr,"empty pop");
	t = new selem(7);
	try {
		b.remove(t);
		check(false,"remove missing");
	} catch (const std::runtime_error &) {
	}
	delete t;
	check(live == 0,"leak");
}

static void
test_list2()
{
	{
		dlist a;
		delem * d1 = a.insert(new delem(nullptr,nullptr,1));
		delem * d2 = a.insert(new delem(d1,nullptr,2));
		delem * d3 = a.insert(new delem(d2,nullptr,3));
		check(a.length() == 3 && a.head() == d1 && a.tail() == d3,"insert");
		check(a.remove(d2) == d2 && a.length() == 2
		   && d1->getnext() == d3 && d3->getprev() == d1,"remove middle");
		delete d2;
		check(a.pop() == d1 && a.length() == 1
		   && a.head() == d3 && a.tail() == d3,"pop");
		delete d1;
		dlist b;
		b.insert(new delem(nullptr,nullptr,9));
		b = std::move(a);
		check(b.length() == 1 && b.head() == d3 && a.length() == 0,
			"move assign");
		dlist & r = b;
		b = std::move(r);
		check(b.length() == 1,"self assign");
		b.empty();
		check(b.length() == 0 && b.tail() == nullptr,"empty");
	}
	check(live == 0,"leak");
}

static void
test_list3()
{
	{
		olist a;
		oelem * e1 = new oelem(&a,nullptr,nullptr,1);
		oelem * e2 = new oelem(&a,e1,nullptr,2);
		check(a.length() == 2 && e2->position() == 1,"construct");
		olist b(std::move(a));
		check(a.length() == 0 && b.length() == 2
		   && b.head()->getowner() == &b && b.tail()->getowner() == &b,
			"move");
		olist c;
		new oelem(&c,nullptr,nullptr,9);
		c = std::move(b);
		check(live == 2 && c.length() == 2 && b.length() == 0
		   && c.head()->getowner() == &c && c.tail()->getowner() == &c,
			"move assign");
		olist & r = c;
		c = std::move(r);
		check(c.length() == 2,"self assign");
		delete c.head();
		check(c.length() == 1 && c.head() == e2 && c.tail() == e2,
			"delete linked");
		oelem * e = c.remove();
		check(e == e2 && e->getowner() == nullptr && c.length() == 0,
			"remove");
		oelem * e3 = new oelem(&c,nullptr,nullptr,3);
		delete e;
		check(c.length() == 1 && c.head() == e3 && c.tail() == e3,
			"delete detached");
		check(c.pop() == e3 && e3->getowner() == nullptr && c.length() == 0,
			"pop");
		c.insert(e3);
		check(e3->getowner() == &c && c.length() == 1 && c.tail() == e3
		   && e3->position() == 0,"insert");
	}
	check(live == 0,"leak");
}


template<class T>
static T
make_tree()
{
	T t;
	t.add(pair(2,2.0));
	t.add(pair(1,1.0));
	t.add(pair(3,3.0));
	return t;
}

template<class T>
static void
test_tree1()
{
	T a = make_tree<T>();
	check(a.length() == 3 && a.getorderof(key(1)) == 0
	   && a.getorderof(key(3)) == 2,"return by value");
	T b(a);
	check(b.length() == 3 && b.haskey(key(2)) && a.length() == 3,"copy");
	T c;
	c.add(pair(9,9.0));
	c = a;
	check(c.length() == 3 && !c.haskey(key(9)) && c.haskey(key(2)),
		"copy assign");
	T & r = c;
	c = r;
	check(c.length() == 3 && c.haskey(key(2)),"self assign");
	T d(std::move(a));
	check(d.length() == 3 && a.length() == 0,"move");
	b.remove(key(1));
	b = std::move(d);
	check(b.length() == 3 && b.haskey(key(1)),"move assign");
	T & s = b;
	b = std::move(s);
	check(b.length() == 3,"self move");
	b.remove(key(2));
	check(b.length() == 2 && !b.haskey(key(2)) && b.getatorder(1).i == 3,
		"remove");
	b.remove(key(7));
	check(b.length() == 2,"remove missing");
	for (int i = 0; i < 4*N; i++)
		b.add(pair(int(floor(RAND(0,10*N))),double(i)));
	while (b.length() > 0)
		b.remove(key(b.getatorder(b.length()/2)));
	check(b.length() == 0,"empty");
}


int
main()
{
	printf("Test 1a:\n");
	test_set1a();
	printf("\nTest 1b:\n");
	test_set1b();
	printf("\nTest 1c:\n");
	test_set1c();
	printf("\nTest 1d:\n");
	test_set1d();
	printf("\nTest 2:\n");
	test_set2();
	printf("\nTest 3:\n");
	test_set3();
	printf("\nTest 4:\n");
	test_set4();
	printf("\n");
	printf("\nTest 6a:\n");
	test_set6a();
	printf("\nTest 6b:\n");
	test_set6b();
	printf("\nTest 7a:\n");
	test_list1();
	printf("\nTest 7b:\n");
	test_list2();
	printf("\nTest 7c:\n");
	test_list3();
	printf("\nTest 8a:\n");
	test_tree1<ktree_avl<key,pair>>();
	printf("\nTest 8b:\n");
	test_tree1<ktree_llrb<key,pair>>();
	return 0;
}
