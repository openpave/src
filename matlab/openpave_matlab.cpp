/*************************************************************************

	OPENPAVE_MATLAB.CPP - MATLAB (MEX) wrapper for the libop C API.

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

	Purpose:
		This is a thin wrapper around the functions in libop.h, as the
		MEX file "openpave_mex".  It is called with the name of the
		function and then its arguments, which is what the methods of
		the openpave class in openpave.m do:
		    res = openpave_mex('OP_LE_Calc',flags,h,E,...);
		Each function has the same arguments in the same order as in
		libop.h, except that:
		  - array lengths are taken from the arrays, so the count
		    arguments (nl, na, np, nd, nn, nt) are left out;
		  - arrays can be real numeric arrays of any class and shape;
		  - output arrays are returned, rather than being passed in
		    (OP_LE_BackCalc returns the moduli and whether it
		    converged); and
		  - errors are raised as MATLAB errors, rather than returned.
		Results with 27 values per point are returned as a matrix with
		27 rows, in the order given in libop.h, and a column for each
		point.  Layer, load, group and result numbers count from zero,
		as they do in libop.h.

		libop.cpp is compiled into the MEX file (with LIBOP_STATIC), so
		that errors come here rather than going to a message box or
		to stderr.

		Only the original C MEX API is used, so this also builds as a
		MEX file for GNU Octave.

*************************************************************************/

#include <mex.h>
#include <cstdarg>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <exception>
#include <new>
#include <set>
#include <string>
#include <vector>
#include "event.h"
#include "libop.h"

namespace {

// The last error reported by the library.
thread_local std::string last_error;

// The tokens which have been handed out and not yet given back.  The MEX
// file is locked once for each of them, so that "clear mex" cannot unload
// it, which would lose the models and start the tokens again from one
// while MATLAB still held the old ones.
std::set<long> le_live, ht_live;

// Thrown for anything that should become a MATLAB error.  That cannot
// be raised directly, since mexErrMsgIdAndTxt() does not return, and
// would skip the destructors of everything in use at the time.
struct mex_error
{
	std::string id;
	std::string msg;
};

} // namespace

/*
 * Event handler.  Errors and warnings are kept so that they can be
 * raised, and anything else goes to stderr.
 */
void
OP::event_msg(int level, const char * fmt, ...) noexcept
{
	va_list args;

	if (fmt == nullptr || level >= EVENT_DEBUG)
		return;
	va_start(args,fmt);
	if (level <= EVENT_WARN) {
		char buf[1024];
		vsnprintf(buf,sizeof(buf),fmt,args);
		try {
			last_error = buf;
		} catch (...) {
		}
	} else {
		vfprintf(stderr,fmt,args);
		fprintf(stderr,"\n");
	}
	va_end(args);
}

namespace {

template<typename T>
void
convert(const mxArray * m, std::vector<double> & v)
{
	const T * p = static_cast<const T *>(mxGetData(m));
	for (size_t i = 0; i < v.size(); i++)
		v[i] = double(p[i]);
}

/*
 * Helpers for getting arguments and returning values.  These all raise
 * an error if the argument is not suitable.
 */
struct args
{
	const int nlhs;
	mxArray ** const plhs;
	const int nrhs;
	const mxArray ** const prhs;
	const char * const func;
	int next = 0;

	args(int nl, mxArray ** pl, int nr, const mxArray ** pr, const char * f)
	  : nlhs(nl), plhs(pl), nrhs(nr), prhs(pr), func(f) {
		last_error.clear();
	}
	[[noreturn]] void raise(const char * id, const std::string & msg) const {
		throw mex_error{std::string("openpave:") + id,
			std::string(func) + ": " + msg};
	}
	[[noreturn]] void fail(const char * what,
			const char * id = "badArgument") const {
		raise(id,"argument " + std::to_string(next) + " " + what);
	}
	// The next argument.  The number of arguments has already been
	// checked.
	const mxArray * arg() {
		return prhs[next++];
	}
	// The values in a real numeric array, of any class and shape.
	std::vector<double> values(const mxArray * m, const char * what) const {
		if (m == nullptr || !(mxIsNumeric(m) || mxIsLogical(m))
		 || mxIsComplex(m) || mxIsSparse(m))
			fail(what);
		std::vector<double> rv(mxGetNumberOfElements(m));
		if (rv.empty())
			return rv;
		switch (mxGetClassID(m)) {
		case mxDOUBLE_CLASS:  convert<double>(m,rv);    break;
		case mxSINGLE_CLASS:  convert<float>(m,rv);     break;
		case mxINT8_CLASS:    convert<int8_t>(m,rv);    break;
		case mxUINT8_CLASS:   convert<uint8_t>(m,rv);   break;
		case mxINT16_CLASS:   convert<int16_t>(m,rv);   break;
		case mxUINT16_CLASS:  convert<uint16_t>(m,rv);  break;
		case mxINT32_CLASS:   convert<int32_t>(m,rv);   break;
		case mxUINT32_CLASS:  convert<uint32_t>(m,rv);  break;
		case mxINT64_CLASS:   convert<int64_t>(m,rv);   break;
		case mxUINT64_CLASS:  convert<uint64_t>(m,rv);  break;
		case mxLOGICAL_CLASS: convert<mxLogical>(m,rv); break;
		default:
			fail(what);
		}
		return rv;
	}
	double num() {
		const char * const what = "must be a number";
		const std::vector<double> v = values(arg(),what);
		if (v.size() != 1)
			fail(what);
		return v[0];
	}
	unsigned uint() {
		const double d = num();
		if (!(d >= 0.0 && d <= 4294967295.0) || d != double(unsigned(d)))
			fail("must be a non-negative integer","badValue");
		return unsigned(d);
	}
	long token() {
		const double d = num();
		if (!(d >= 0.0 && d <= 2147483647.0) || d != double(long(d)))
			fail("must be a token","badValue");
		return long(d);
	}
	// An array of numbers with n values, or with any number if n is
	// SIZE_MAX.
	std::vector<double> doubles(size_t n = SIZE_MAX) {
		std::vector<double> rv = values(arg(),"must be an array of numbers");
		if (n != SIZE_MAX && rv.size() != n) {
			const std::string msg = "must have " + std::to_string(n)
				+ " values";
			fail(msg.c_str(),"badValue");
		}
		return rv;
	}
	std::vector<unsigned> uints(size_t n = SIZE_MAX) {
		const std::vector<double> d = doubles(n);
		std::vector<unsigned> rv(d.size());
		for (size_t i = 0; i < d.size(); i++) {
			if (!(d[i] >= 0.0 && d[i] <= 4294967295.0)
			 || d[i] != double(unsigned(d[i])))
				fail("must be an array of non-negative integers",
					"badValue");
			rv[i] = unsigned(d[i]);
		}
		return rv;
	}
	// Raise the last error from the library.
	[[noreturn]] void error() const {
		raise("failed",last_error.empty() ? "failed" : last_error);
	}
	// Check the return value of a library function.
	void check(int rv) const {
		if (rv)
			error();
	}
	// Return the first r*c values of v as output i, as an r by c matrix
	// (which MATLAB stores a column at a time).
	void matrix(size_t r, size_t c, const std::vector<double> & v,
			int i = 0) const {
		mxArray * m = mxCreateDoubleMatrix(r,c,mxREAL);
		if (m == nullptr)
			throw std::bad_alloc();
		if (r*c > 0)
			memcpy(mxGetData(m),v.data(),r*c*sizeof(double));
		plhs[i] = m;
	}
	// Return v as output i, with the same shape as the argument m, which
	// can have any number of dimensions.
	void shaped(const mxArray * m, const std::vector<double> & v,
			int i = 0) const {
		mxArray * o = mxCreateNumericArray(mxGetNumberOfDimensions(m),
			mxGetDimensions(m),mxDOUBLE_CLASS,mxREAL);
		if (o == nullptr)
			throw std::bad_alloc();
		const size_t n = mxGetNumberOfElements(o);
		if (n > 0)
			memcpy(mxGetData(o),v.data(),n*sizeof(double));
		plhs[i] = o;
	}
	void scalar(double d, int i = 0) const {
		matrix(1,1,std::vector<double>(1,d),i);
	}
	// The number of results for a token, which must have some.
	unsigned results(long t) const {
		const int n = OP_LE_NumResults(t);
		if (n < 0)
			error();
		if (n == 0)
			raise("failed","No results available!");
		return unsigned(n);
	}
	// Check a (zero based) group number for a token.
	void group(long t, unsigned g) const {
		const int n = OP_LE_NumGroups(t);
		if (n < 0)
			error();
		if (g >= unsigned(n))
			raise("badIndex","Bad group number!");
	}
};

// Never hand the library a null pointer for an empty array.
template<typename T>
const T *
ptr(const std::vector<T> & v)
{
	static const T none = T();
	return (v.empty() ? &none : v.data());
}

void
LE_Calc(args & a)
{
	const unsigned flags = a.uint();
	const auto h = a.doubles(), E = a.doubles(h.size()),
		v = a.doubles(h.size()), f = a.doubles(h.size());
	const auto ax = a.doubles(), ay = a.doubles(ax.size()),
		al = a.doubles(ax.size()), ap = a.doubles(ax.size()),
		ar = a.doubles(ax.size());
	const auto px = a.doubles(), py = a.doubles(px.size()),
		pz = a.doubles(px.size());
	const auto pl = a.uints(px.size());
	std::vector<double> res(27*px.size()+27);
	a.check(OP_LE_Calc(flags,unsigned(h.size()),ptr(h),ptr(E),
		ptr(v),ptr(f),unsigned(ax.size()),ptr(ax),ptr(ay),ptr(al),ptr(ap),
		ptr(ar),unsigned(px.size()),ptr(px),ptr(py),ptr(pz),ptr(pl),
		reinterpret_cast<double (*)[27]>(res.data())));
	a.matrix(27,px.size(),res);
}

void
LE_Calc_CalME(args & a)
{
	const unsigned flags = a.uint();
	const auto h = a.doubles(), E = a.doubles(h.size()),
		v = a.doubles(h.size()), f = a.doubles(h.size());
	const auto ax = a.doubles(), ay = a.doubles(ax.size()),
		ap = a.doubles(ax.size()), ar = a.doubles(ax.size());
	const auto px = a.doubles();
	if (px.size() > 150)
		a.fail("must have no more than 150 values","badValue");
	const auto py = a.doubles(px.size()), pz = a.doubles(px.size());
	const auto pl = a.uints(px.size());
	// The results are in 18 columns of 150 points.
	std::vector<double> res(18*150);
	a.check(OP_LE_Calc_CalME(flags,unsigned(h.size()),ptr(h),
		ptr(E),ptr(v),ptr(f),unsigned(ax.size()),ptr(ax),ptr(ay),ptr(ap),
		ptr(ar),unsigned(px.size()),ptr(px),ptr(py),ptr(pz),ptr(pl),
		res.data()));
	a.matrix(150,18,res);
}

/*
 * Keep track of a new token, and lock the MEX file for it.  If that
 * fails the token is given straight back.
 */
void
hold(std::set<long> & live, long t)
{
	try {
		live.insert(t);
	} catch (...) {
		if (&live == &le_live)
			OP_LE_Reset(t);
		else
			OP_HT_Reset(t);
		throw;
	}
	mexLock();
}

// Forget a token which has been given back.
void
drop(std::set<long> & live, long t)
{
	if (live.erase(t) > 0)
		mexUnlock();
}

/*
 * Give back every token, which leaves the MEX file unlocked.
 */
void
release() noexcept
{
	while (!le_live.empty()) {
		OP_LE_Reset(*le_live.begin());
		drop(le_live,*le_live.begin());
	}
	while (!ht_live.empty()) {
		OP_HT_Reset(*ht_live.begin());
		drop(ht_live,*ht_live.begin());
	}
}

void
LE_Create(args & a)
{
	const long t = OP_LE_Create();
	if (t == 0)
		a.error();
	hold(le_live,t);
	a.scalar(double(t));
}

void
LE_AddLayer(args & a)
{
	const long t = a.token();
	const double h = a.num(), E = a.num(), v = a.num(), f = a.num();
	a.check(OP_LE_AddLayer(t,h,E,v,f));
}

void
LE_InsertLayer(args & a)
{
	const long t = a.token();
	const unsigned p = a.uint();
	const double h = a.num(), E = a.num(), v = a.num(), f = a.num();
	a.check(OP_LE_InsertLayer(t,p,h,E,v,f));
}

void
LE_RemoveLayer(args & a)
{
	const long t = a.token();
	const unsigned p = a.uint();
	a.check(OP_LE_RemoveLayer(t,p));
}

void
LE_RemoveLayers(args & a)
{
	a.check(OP_LE_RemoveLayers(a.token()));
}

void
LE_AddLoad(args & a)
{
	const long t = a.token();
	const double ax = a.num(), ay = a.num(), al = a.num(), ap = a.num(),
		ar = a.num();
	a.check(OP_LE_AddLoad(t,ax,ay,al,ap,ar));
}

void
LE_RemoveLoad(args & a)
{
	const long t = a.token();
	const unsigned l = a.uint();
	a.check(OP_LE_RemoveLoad(t,l));
}

void
LE_RemoveLoads(args & a)
{
	a.check(OP_LE_RemoveLoads(a.token()));
}

void
LE_AddGroupLoad(args & a)
{
	const long t = a.token();
	const unsigned g = a.uint();
	const double ax = a.num(), ay = a.num(), al = a.num(), ap = a.num(),
		ar = a.num();
	a.check(OP_LE_AddGroupLoad(t,g,ax,ay,al,ap,ar));
}

void
LE_RemoveGroupLoad(args & a)
{
	const long t = a.token();
	const unsigned g = a.uint(), l = a.uint();
	a.check(OP_LE_RemoveGroupLoad(t,g,l));
}

void
LE_RemoveGroup(args & a)
{
	const long t = a.token();
	const unsigned g = a.uint();
	a.check(OP_LE_RemoveGroup(t,g));
}

void
LE_RemoveAllLoadGroups(args & a)
{
	a.check(OP_LE_RemoveAllLoadGroups(a.token()));
}

void
LE_AddPoint(args & a)
{
	const long t = a.token();
	const double px = a.num(), py = a.num(), pz = a.num();
	const unsigned pl = a.uint();
	a.check(OP_LE_AddPoint(t,px,py,pz,pl));
}

void
LE_RemovePoint(args & a)
{
	const long t = a.token();
	const double px = a.num(), py = a.num(), pz = a.num();
	const unsigned pl = a.uint();
	a.check(OP_LE_RemovePoint(t,px,py,pz,pl));
}

void
LE_RemovePoints(args & a)
{
	a.check(OP_LE_RemovePoints(a.token()));
}

void
LE_Calculate(args & a)
{
	const long t = a.token();
	const unsigned flags = a.uint();
	a.check(OP_LE_Calculate(t,flags));
}

void
LE_NumGroups(args & a)
{
	const int n = OP_LE_NumGroups(a.token());
	if (n < 0)
		a.error();
	a.scalar(n);
}

void
LE_NumResults(args & a)
{
	const int n = OP_LE_NumResults(a.token());
	if (n < 0)
		a.error();
	a.scalar(n);
}

void
LE_Result(args & a)
{
	const long t = a.token();
	const unsigned i = a.uint();
	if (i >= a.results(t))
		a.fail("is not a result number","badIndex");
	std::vector<double> res(27);
	a.check(OP_LE_Result(t,i,res.data()));
	a.matrix(27,1,res);
}

void
LE_Results(args & a)
{
	const long t = a.token();
	const unsigned n = a.results(t);
	std::vector<double> res(27*size_t(n));
	a.check(OP_LE_Results(t,reinterpret_cast<double (*)[27]>(res.data())));
	a.matrix(27,n,res);
}

void
LE_GroupResult(args & a)
{
	const long t = a.token();
	const unsigned g = a.uint(), i = a.uint();
	a.group(t,g);
	if (i >= a.results(t))
		a.fail("is not a result number","badIndex");
	std::vector<double> res(27);
	a.check(OP_LE_GroupResult(t,g,i,res.data()));
	a.matrix(27,1,res);
}

void
LE_GroupResults(args & a)
{
	const long t = a.token();
	const unsigned g = a.uint();
	a.group(t,g);
	const unsigned n = a.results(t);
	std::vector<double> res(27*size_t(n));
	a.check(OP_LE_GroupResults(t,g,
		reinterpret_cast<double (*)[27]>(res.data())));
	a.matrix(27,n,res);
}

void
LE_Reset(args & a)
{
	const long t = a.token();
	a.check(OP_LE_Reset(t));
	drop(le_live,t);
}

/*
 * [E, converged] = OP_LE_BackCalc(p, n, t, m, h, E, v, f, ax, ay, al, ap,
 *     ar, px, py, dz)
 *
 * The number of drops is the number of deflections divided by the number
 * of points.  With more than one drop there must be one load location,
 * and the drops differ in either their pressure or their force: if al is
 * zero then ap has a value for each drop, and otherwise al does, and the
 * other has one value (or the same value for every drop).  This returns
 * the backcalculated moduli, and whether the backcalculation converged.
 */
void
LE_BackCalc(args & a)
{
	const double p = a.num(), n = a.num(), t = a.num();
	const unsigned m = a.uint();
	const auto h = a.doubles();
	const mxArray * const Em = a.prhs[a.next];
	auto E = a.doubles(h.size());
	const auto v = a.doubles(h.size()), f = a.doubles(h.size());
	const auto ax = a.doubles(), ay = a.doubles(ax.size());
	auto al = a.doubles(), ap = a.doubles();
	const auto ar = a.doubles(ax.size());
	const auto px = a.doubles(), py = a.doubles(px.size());
	const auto dz = a.doubles();
	if (ax.empty() || px.empty() || dz.empty() || dz.size()%px.size() != 0)
		a.fail("must have a deflection for every point in every drop",
			"badValue");
	const size_t nd = dz.size()/px.size();
	if (nd > 1) {
		if (ax.size() != 1)
			a.raise("badValue",
				"Can only have one load location with multiple drops!");
		// The library reads al or ap for every drop, depending on al[0].
		if ((al.size() != 1 && al.size() != nd)
		 || (ap.size() != 1 && ap.size() != nd))
			a.raise("badValue",
				"al and ap must have one value, or one for each drop");
		al.resize(nd,al[0]);
		ap.resize(nd,ap[0]);
		// It ignores the rest of the other one, so that must not have
		// anything different in it.
		for (size_t i = 1; i < nd; i++) {
			if (al[0] == 0.0 && al[i] != 0.0)
				a.raise("badValue","al must be zero for every drop, "
					"or not zero for any of them");
			if (al[0] != 0.0 && ap[i] != ap[0])
				a.raise("badValue","ap must be the same for every drop "
					"when al is given");
		}
	} else if (al.size() != ax.size() || ap.size() != ax.size()) {
		a.raise("badValue","al and ap must have a value for each load");
	}
	// Unlike the other functions, this returns true if it converged,
	// and also true if there was an error, so use the error message to
	// tell those apart.
	const int rv = OP_LE_BackCalc(p,n,t,m,unsigned(h.size()),ptr(h),E.data(),
		ptr(v),ptr(f),unsigned(ax.size()),ptr(ax),ptr(ay),ptr(al),ptr(ap),
		ptr(ar),unsigned(px.size()),unsigned(nd),ptr(px),ptr(py),ptr(dz));
	if (!last_error.empty())
		a.error();
	a.shaped(Em,E);
	if (a.nlhs > 1) {
		mxArray * c = mxCreateLogicalScalar(rv != 0);
		if (c == nullptr)
			throw std::bad_alloc();
		a.plhs[1] = c;
	}
}

/*
 * token = OP_HT_Init(h, D, nd, nt, nw, dt)
 */
void
HT_Init(args & a)
{
	const auto h = a.doubles();
	if (h.empty())
		a.fail("must have at least one layer","badValue");
	const auto D = a.doubles(h.size());
	const auto nd = a.doubles(), nt = a.doubles(nd.size());
	const unsigned nw = a.uint();
	const double dt = a.num();
	const long t = OP_HT_Init(unsigned(h.size()),ptr(h),ptr(D),
		unsigned(nd.size()),ptr(nd),ptr(nt),nw,dt);
	if (t == 0)
		a.error();
	hold(ht_live,t);
	a.scalar(double(t));
}

void
HT_Step(args & a)
{
	const long t = a.token();
	const auto tt = a.doubles();
	const double tb = a.num();
	a.check(OP_HT_Step(t,unsigned(tt.size()),ptr(tt),tb));
}

void
HT_Interpolate(args & a)
{
	const long t = a.token();
	const mxArray * const pdm = a.prhs[a.next];
	const auto pd = a.doubles();
	std::vector<double> pt(pd.size()+1);
	a.check(OP_HT_Interpolate(t,unsigned(pd.size()),ptr(pd),pt.data()));
	a.shaped(pdm,pt);
}

void
HT_Reset(args & a)
{
	const long t = a.token();
	a.check(OP_HT_Reset(t));
	drop(ht_live,t);
}

/*
 * The functions, with the number of arguments and of values returned.
 */
const struct function
{
	const char * name;
	int nin;
	int nout;
	void (*f)(args &);
} functions[] = {
#define OP_FUNCTION(n,in,out) {"OP_" #n,in,out,n}
	OP_FUNCTION(LE_Calc,14,1),
	OP_FUNCTION(LE_Calc_CalME,13,1),
	OP_FUNCTION(LE_Create,0,1),
	OP_FUNCTION(LE_AddLayer,5,0),
	OP_FUNCTION(LE_InsertLayer,6,0),
	OP_FUNCTION(LE_RemoveLayer,2,0),
	OP_FUNCTION(LE_RemoveLayers,1,0),
	OP_FUNCTION(LE_AddLoad,6,0),
	OP_FUNCTION(LE_RemoveLoad,2,0),
	OP_FUNCTION(LE_RemoveLoads,1,0),
	OP_FUNCTION(LE_AddGroupLoad,7,0),
	OP_FUNCTION(LE_RemoveGroupLoad,3,0),
	OP_FUNCTION(LE_RemoveGroup,2,0),
	OP_FUNCTION(LE_RemoveAllLoadGroups,1,0),
	OP_FUNCTION(LE_AddPoint,5,0),
	OP_FUNCTION(LE_RemovePoint,5,0),
	OP_FUNCTION(LE_RemovePoints,1,0),
	OP_FUNCTION(LE_Calculate,2,0),
	OP_FUNCTION(LE_NumGroups,1,1),
	OP_FUNCTION(LE_NumResults,1,1),
	OP_FUNCTION(LE_Result,2,1),
	OP_FUNCTION(LE_Results,1,1),
	OP_FUNCTION(LE_GroupResult,3,1),
	OP_FUNCTION(LE_GroupResults,2,1),
	OP_FUNCTION(LE_Reset,1,0),
	OP_FUNCTION(LE_BackCalc,16,2),
	OP_FUNCTION(HT_Init,6,1),
	OP_FUNCTION(HT_Step,3,0),
	OP_FUNCTION(HT_Interpolate,2,1),
	OP_FUNCTION(HT_Reset,1,0),
#undef OP_FUNCTION
};

/*
 * Find the function that was asked for and call it, turning any C++
 * exception into an error identifier and message.  Returns false if
 * there was an error.
 */
bool
call(int nlhs, mxArray ** plhs, int nrhs, const mxArray ** prhs,
	std::string & id, std::string & msg) noexcept
{
	try {
		char name[64];
		if (nrhs < 1 || !mxIsChar(prhs[0])
		 || mxGetString(prhs[0],name,sizeof(name)) != 0)
			throw mex_error{"openpave:badFunction",
				"openpave_mex: the first argument must be the name "
				"of a function in libop.h"};
		if (strcmp(name,"version") == 0) {
			plhs[0] = mxCreateString(OP_VERSION_STRING);
			return true;
		}
		if (strcmp(name,"release") == 0) {
			release();
			return true;
		}
		for (const function & fn : functions) {
			if (strcmp(name,fn.name) != 0)
				continue;
			args a(nlhs,plhs,nrhs-1,prhs+1,fn.name);
			if (a.nrhs != fn.nin)
				a.raise("badArgument","takes " + std::to_string(fn.nin)
					+ " arguments (" + std::to_string(a.nrhs) + " given)");
			if (nlhs > fn.nout)
				a.raise("badArgument","returns " + std::to_string(fn.nout)
					+ " values (" + std::to_string(nlhs) + " asked for)");
			fn.f(a);
			return true;
		}
		throw mex_error{"openpave:badFunction",
			std::string("openpave_mex: there is no function called ")
				+ name};
	} catch (const mex_error & e) {
		try {
			id = e.id;
			msg = e.msg;
		} catch (...) {
		}
	} catch (const std::bad_alloc &) {
	} catch (const std::exception & e) {
		try {
			id = "openpave:failed";
			msg = e.what();
		} catch (...) {
		}
	} catch (...) {
	}
	return false;
}

} // namespace

void
mexFunction(int nlhs, mxArray * plhs[], int nrhs, const mxArray * prhs[])
{
	// These are static because mexErrMsgIdAndTxt() does not return, so
	// nothing here can rely on its destructor being run.
	static char id[128], msg[1280];
	{
		std::string i, m;
		if (call(nlhs,plhs,nrhs,prhs,i,m))
			return;
		snprintf(id,sizeof(id),"%s",
			(i.empty() ? "openpave:failed" : i.c_str()));
		snprintf(msg,sizeof(msg),"%s",
			(m.empty() ? "openpave_mex: out of memory" : m.c_str()));
	}
	mexErrMsgIdAndTxt(id,"%s",msg);
}
