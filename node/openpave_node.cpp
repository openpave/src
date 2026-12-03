/*************************************************************************

	OPENPAVE_NODE.CPP - Node.js wrapper for the libop C API.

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
		This is a thin wrapper around the functions in libop.h.  Each
		function has the same name and the same arguments in the same
		order, except that:
		  - array lengths are taken from the arrays, so the count
		    arguments (nl, na, np, nd, nn, nt) are left out;
		  - arrays can be plain arrays or typed arrays of numbers;
		  - output arrays are returned as a Float64Array, rather than
		    being passed in (OP_LE_BackCalc returns an object); and
		  - errors are thrown as exceptions, rather than returned.
		Results with 27 values per point are returned as one array of
		27*n values, in the order given in libop.h.

		libop.cpp is compiled into the addon (with LIBOP_STATIC), so
		that errors come here rather than going to a message box or
		to stderr.

*************************************************************************/

#include <cstdarg>
#include <cstdio>
#include <string>
#include <vector>
#include <napi.h>
#include "event.h"
#include "libop.h"

namespace {

// The last error reported by the library.
thread_local std::string last_error;

} // namespace

/*
 * Event handler.  Errors and warnings are kept so that they can be
 * thrown, and anything else goes to stderr.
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

/*
 * Helpers for getting arguments.  These all throw a TypeError or
 * RangeError if the argument is not suitable.
 */
struct args
{
	const Napi::CallbackInfo & info;
	const char * func;
	size_t next = 0;

	args(const Napi::CallbackInfo & i, const char * f)
	  : info(i), func(f) {
		last_error.clear();
	}
	[[noreturn]] void fail(const char * what, bool range = false) const {
		const std::string msg = std::string(func) + ": argument "
			+ std::to_string(next) + " " + what;
		if (range)
			throw Napi::RangeError::New(info.Env(),msg);
		throw Napi::TypeError::New(info.Env(),msg);
	}
	double num() {
		const Napi::Value v = info[next++];
		if (!v.IsNumber())
			fail("must be a number");
		return v.As<Napi::Number>().DoubleValue();
	}
	unsigned uint() {
		const double d = num();
		if (!(d >= 0.0 && d <= 4294967295.0) || d != double(unsigned(d)))
			fail("must be a non-negative integer",true);
		return unsigned(d);
	}
	long token() {
		const double d = num();
		if (!(d >= 0.0 && d <= 2147483647.0) || d != double(long(d)))
			fail("must be a token",true);
		return long(d);
	}
	// An array of numbers of length n, or of any length if n is
	// SIZE_MAX.
	std::vector<double> doubles(size_t n = SIZE_MAX) {
		const Napi::Value v = info[next++];
		std::vector<double> rv;
		if (v.IsTypedArray()) {
			const Napi::TypedArray t = v.As<Napi::TypedArray>();
			if (t.TypedArrayType() == napi_float64_array) {
				const Napi::Float64Array a = t.As<Napi::Float64Array>();
				rv.assign(a.Data(),a.Data()+a.ElementLength());
			} else {
				const Napi::Object o = v.As<Napi::Object>();
				rv.resize(t.ElementLength());
				for (uint32_t i = 0; i < rv.size(); i++)
					rv[i] = o.Get(i).ToNumber().DoubleValue();
			}
		} else if (v.IsArray()) {
			const Napi::Array a = v.As<Napi::Array>();
			rv.resize(a.Length());
			for (uint32_t i = 0; i < rv.size(); i++) {
				const Napi::Value e = a.Get(i);
				if (!e.IsNumber())
					fail("must be an array of numbers");
				rv[i] = e.As<Napi::Number>().DoubleValue();
			}
		} else
			fail("must be an array of numbers");
		if (n != SIZE_MAX && rv.size() != n) {
			const std::string what = "must have " + std::to_string(n)
				+ " values";
			fail(what.c_str(),true);
		}
		return rv;
	}
	std::vector<unsigned> uints(size_t n = SIZE_MAX) {
		const std::vector<double> d = doubles(n);
		std::vector<unsigned> rv(d.size());
		for (size_t i = 0; i < d.size(); i++) {
			if (!(d[i] >= 0.0 && d[i] <= 4294967295.0)
			 || d[i] != double(unsigned(d[i])))
				fail("must be an array of non-negative integers",true);
			rv[i] = unsigned(d[i]);
		}
		return rv;
	}
	// Throw the last error from the library.
	[[noreturn]] void error() const {
		throw Napi::Error::New(info.Env(),std::string(func) + ": "
			+ (last_error.empty() ? "failed" : last_error));
	}
	// Check the return value of a library function.
	Napi::Value check(int rv) const {
		if (rv)
			error();
		return info.Env().Undefined();
	}
	Napi::Value array(const std::vector<double> & v) const {
		Napi::Float64Array rv = Napi::Float64Array::New(info.Env(),v.size());
		std::copy(v.begin(),v.end(),rv.Data());
		return rv;
	}
	// The number of results for a token, which must have some.
	unsigned results(long t) const {
		const int n = OP_LE_NumResults(t);
		if (n < 0)
			error();
		if (n == 0)
			throw Napi::Error::New(info.Env(),std::string(func)
				+ ": No results available!");
		return unsigned(n);
	}
	// Check a (zero based) group number for a token.
	void group(long t, unsigned g) const {
		const int n = OP_LE_NumGroups(t);
		if (n < 0)
			error();
		if (g >= unsigned(n))
			throw Napi::RangeError::New(info.Env(),std::string(func)
				+ ": Bad group number!");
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

Napi::Value
LE_Calc(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_Calc");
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
	a.check(OP_LE_Calc(flags,unsigned(h.size()),ptr(h),ptr(E),ptr(v),ptr(f),
		unsigned(ax.size()),ptr(ax),ptr(ay),ptr(al),ptr(ap),ptr(ar),
		unsigned(px.size()),ptr(px),ptr(py),ptr(pz),ptr(pl),
		reinterpret_cast<double (*)[27]>(res.data())));
	res.resize(27*px.size());
	return a.array(res);
}

Napi::Value
LE_Calc_CalME(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_Calc_CalME");
	const unsigned flags = a.uint();
	const auto h = a.doubles(), E = a.doubles(h.size()),
		v = a.doubles(h.size()), f = a.doubles(h.size());
	const auto ax = a.doubles(), ay = a.doubles(ax.size()),
		ap = a.doubles(ax.size()), ar = a.doubles(ax.size());
	const auto px = a.doubles();
	if (px.size() > 150)
		a.fail("must have no more than 150 values",true);
	const auto py = a.doubles(px.size()), pz = a.doubles(px.size());
	const auto pl = a.uints(px.size());
	// The results are in 18 columns of 150 points.
	std::vector<double> res(18*150);
	a.check(OP_LE_Calc_CalME(flags,unsigned(h.size()),ptr(h),ptr(E),ptr(v),
		ptr(f),unsigned(ax.size()),ptr(ax),ptr(ay),ptr(ap),ptr(ar),
		unsigned(px.size()),ptr(px),ptr(py),ptr(pz),ptr(pl),res.data()));
	return a.array(res);
}

Napi::Value
LE_Create(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_Create");
	const long t = OP_LE_Create();
	if (t == 0)
		a.error();
	return Napi::Number::New(info.Env(),double(t));
}

Napi::Value
LE_AddLayer(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_AddLayer");
	const long t = a.token();
	const double h = a.num(), E = a.num(), v = a.num(), f = a.num();
	return a.check(OP_LE_AddLayer(t,h,E,v,f));
}

Napi::Value
LE_InsertLayer(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_InsertLayer");
	const long t = a.token();
	const unsigned p = a.uint();
	const double h = a.num(), E = a.num(), v = a.num(), f = a.num();
	return a.check(OP_LE_InsertLayer(t,p,h,E,v,f));
}

Napi::Value
LE_RemoveLayer(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_RemoveLayer");
	const long t = a.token();
	const unsigned p = a.uint();
	return a.check(OP_LE_RemoveLayer(t,p));
}

Napi::Value
LE_RemoveLayers(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_RemoveLayers");
	return a.check(OP_LE_RemoveLayers(a.token()));
}

Napi::Value
LE_AddLoad(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_AddLoad");
	const long t = a.token();
	const double ax = a.num(), ay = a.num(), al = a.num(), ap = a.num(),
		ar = a.num();
	return a.check(OP_LE_AddLoad(t,ax,ay,al,ap,ar));
}

Napi::Value
LE_RemoveLoad(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_RemoveLoad");
	const long t = a.token();
	const unsigned l = a.uint();
	return a.check(OP_LE_RemoveLoad(t,l));
}

Napi::Value
LE_RemoveLoads(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_RemoveLoads");
	return a.check(OP_LE_RemoveLoads(a.token()));
}

Napi::Value
LE_AddGroupLoad(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_AddGroupLoad");
	const long t = a.token();
	const unsigned g = a.uint();
	const double ax = a.num(), ay = a.num(), al = a.num(), ap = a.num(),
		ar = a.num();
	return a.check(OP_LE_AddGroupLoad(t,g,ax,ay,al,ap,ar));
}

Napi::Value
LE_RemoveGroupLoad(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_RemoveGroupLoad");
	const long t = a.token();
	const unsigned g = a.uint(), l = a.uint();
	return a.check(OP_LE_RemoveGroupLoad(t,g,l));
}

Napi::Value
LE_RemoveGroup(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_RemoveGroup");
	const long t = a.token();
	const unsigned g = a.uint();
	return a.check(OP_LE_RemoveGroup(t,g));
}

Napi::Value
LE_RemoveAllLoadGroups(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_RemoveAllLoadGroups");
	return a.check(OP_LE_RemoveAllLoadGroups(a.token()));
}

Napi::Value
LE_AddPoint(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_AddPoint");
	const long t = a.token();
	const double px = a.num(), py = a.num(), pz = a.num();
	const unsigned pl = a.uint();
	return a.check(OP_LE_AddPoint(t,px,py,pz,pl));
}

Napi::Value
LE_RemovePoint(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_RemovePoint");
	const long t = a.token();
	const double px = a.num(), py = a.num(), pz = a.num();
	const unsigned pl = a.uint();
	return a.check(OP_LE_RemovePoint(t,px,py,pz,pl));
}

Napi::Value
LE_RemovePoints(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_RemovePoints");
	return a.check(OP_LE_RemovePoints(a.token()));
}

Napi::Value
LE_Calculate(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_Calculate");
	const long t = a.token();
	const unsigned flags = a.uint();
	return a.check(OP_LE_Calculate(t,flags));
}

Napi::Value
LE_NumGroups(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_NumGroups");
	const int n = OP_LE_NumGroups(a.token());
	if (n < 0)
		a.error();
	return Napi::Number::New(info.Env(),n);
}

Napi::Value
LE_NumResults(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_NumResults");
	const int n = OP_LE_NumResults(a.token());
	if (n < 0)
		a.error();
	return Napi::Number::New(info.Env(),n);
}

Napi::Value
LE_Result(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_Result");
	const long t = a.token();
	const unsigned i = a.uint();
	if (i >= a.results(t))
		a.fail("is not a result number",true);
	std::vector<double> res(27);
	a.check(OP_LE_Result(t,i,res.data()));
	return a.array(res);
}

Napi::Value
LE_Results(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_Results");
	const long t = a.token();
	std::vector<double> res(27*a.results(t));
	a.check(OP_LE_Results(t,reinterpret_cast<double (*)[27]>(res.data())));
	return a.array(res);
}

Napi::Value
LE_GroupResult(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_GroupResult");
	const long t = a.token();
	const unsigned g = a.uint(), i = a.uint();
	a.group(t,g);
	if (i >= a.results(t))
		a.fail("is not a result number",true);
	std::vector<double> res(27);
	a.check(OP_LE_GroupResult(t,g,i,res.data()));
	return a.array(res);
}

Napi::Value
LE_GroupResults(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_GroupResults");
	const long t = a.token();
	const unsigned g = a.uint();
	a.group(t,g);
	std::vector<double> res(27*a.results(t));
	a.check(OP_LE_GroupResults(t,g,
		reinterpret_cast<double (*)[27]>(res.data())));
	return a.array(res);
}

Napi::Value
LE_Reset(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_Reset");
	return a.check(OP_LE_Reset(a.token()));
}

/*
 * OP_LE_BackCalc(p, n, t, m, h, E, v, f, ax, ay, al, ap, ar, px, py, dz)
 *
 * The number of drops is the number of deflections divided by the number
 * of points.  With more than one drop there must be one load location,
 * and al and ap can have either one value or one for each drop.  This
 * returns an object, with the backcalculated moduli as E and whether the
 * backcalculation converged as converged.
 */
Napi::Value
LE_BackCalc(const Napi::CallbackInfo & info)
{
	args a(info,"OP_LE_BackCalc");
	const double p = a.num(), n = a.num(), t = a.num();
	const unsigned m = a.uint();
	const auto h = a.doubles();
	auto E = a.doubles(h.size());
	const auto v = a.doubles(h.size()), f = a.doubles(h.size());
	const auto ax = a.doubles(), ay = a.doubles(ax.size());
	auto al = a.doubles(), ap = a.doubles();
	const auto ar = a.doubles(ax.size());
	const auto px = a.doubles(), py = a.doubles(px.size());
	const auto dz = a.doubles();
	if (ax.empty() || px.empty() || dz.empty() || dz.size()%px.size() != 0)
		a.fail("must have a deflection for every point in every drop",true);
	const size_t nd = dz.size()/px.size();
	if (nd > 1) {
		if (ax.size() != 1)
			throw Napi::RangeError::New(info.Env(),"OP_LE_BackCalc: "
				"Can only have one load location with multiple drops!");
		// The library reads al or ap for every drop, depending on al[0].
		if ((al.size() != 1 && al.size() != nd)
		 || (ap.size() != 1 && ap.size() != nd))
			throw Napi::RangeError::New(info.Env(),"OP_LE_BackCalc: "
				"al and ap must have one value, or one for each drop");
		al.resize(nd,al[0]);
		ap.resize(nd,ap[0]);
	} else if (al.size() != ax.size() || ap.size() != ax.size()) {
		throw Napi::RangeError::New(info.Env(),"OP_LE_BackCalc: "
			"al and ap must have a value for each load");
	}
	// Unlike the other functions, this returns true if it converged,
	// and also true if there was an error, so use the error message to
	// tell those apart.
	const int rv = OP_LE_BackCalc(p,n,t,m,unsigned(h.size()),ptr(h),E.data(),
		ptr(v),ptr(f),unsigned(ax.size()),ptr(ax),ptr(ay),ptr(al),ptr(ap),
		ptr(ar),unsigned(px.size()),unsigned(nd),ptr(px),ptr(py),ptr(dz));
	if (!last_error.empty())
		a.error();
	Napi::Object res = Napi::Object::New(info.Env());
	res.Set("E",a.array(E));
	res.Set("converged",Napi::Boolean::New(info.Env(),rv != 0));
	return res;
}

/*
 * OP_HT_Init(h, D, nd, nt, nw, dt)
 */
Napi::Value
HT_Init(const Napi::CallbackInfo & info)
{
	args a(info,"OP_HT_Init");
	const auto h = a.doubles();
	if (h.empty())
		a.fail("must have at least one layer",true);
	const auto D = a.doubles(h.size());
	const auto nd = a.doubles(), nt = a.doubles(nd.size());
	const unsigned nw = a.uint();
	const double dt = a.num();
	const long t = OP_HT_Init(unsigned(h.size()),ptr(h),ptr(D),
		unsigned(nd.size()),ptr(nd),ptr(nt),nw,dt);
	// Zero is both the failure value and a possible token, so use the
	// error message to tell.
	if (!last_error.empty())
		a.error();
	return Napi::Number::New(info.Env(),double(t));
}

Napi::Value
HT_Step(const Napi::CallbackInfo & info)
{
	args a(info,"OP_HT_Step");
	const long t = a.token();
	const auto tt = a.doubles();
	const double tb = a.num();
	return a.check(OP_HT_Step(t,unsigned(tt.size()),ptr(tt),tb));
}

Napi::Value
HT_Interpolate(const Napi::CallbackInfo & info)
{
	args a(info,"OP_HT_Interpolate");
	const long t = a.token();
	const auto pd = a.doubles();
	std::vector<double> pt(pd.size()+1);
	a.check(OP_HT_Interpolate(t,unsigned(pd.size()),ptr(pd),pt.data()));
	pt.resize(pd.size());
	return a.array(pt);
}

Napi::Value
HT_Reset(const Napi::CallbackInfo & info)
{
	args a(info,"OP_HT_Reset");
	return a.check(OP_HT_Reset(a.token()));
}

Napi::Object
init(Napi::Env env, Napi::Object exports)
{
#define OP_FUNCTION(n) \
	exports.Set("OP_" #n,Napi::Function::New(env,n,"OP_" #n))
	OP_FUNCTION(LE_Calc);
	OP_FUNCTION(LE_Calc_CalME);
	OP_FUNCTION(LE_Create);
	OP_FUNCTION(LE_AddLayer);
	OP_FUNCTION(LE_InsertLayer);
	OP_FUNCTION(LE_RemoveLayer);
	OP_FUNCTION(LE_RemoveLayers);
	OP_FUNCTION(LE_AddLoad);
	OP_FUNCTION(LE_RemoveLoad);
	OP_FUNCTION(LE_RemoveLoads);
	OP_FUNCTION(LE_AddGroupLoad);
	OP_FUNCTION(LE_RemoveGroupLoad);
	OP_FUNCTION(LE_RemoveGroup);
	OP_FUNCTION(LE_RemoveAllLoadGroups);
	OP_FUNCTION(LE_AddPoint);
	OP_FUNCTION(LE_RemovePoint);
	OP_FUNCTION(LE_RemovePoints);
	OP_FUNCTION(LE_Calculate);
	OP_FUNCTION(LE_NumGroups);
	OP_FUNCTION(LE_NumResults);
	OP_FUNCTION(LE_Result);
	OP_FUNCTION(LE_Results);
	OP_FUNCTION(LE_GroupResult);
	OP_FUNCTION(LE_GroupResults);
	OP_FUNCTION(LE_Reset);
	OP_FUNCTION(LE_BackCalc);
	OP_FUNCTION(HT_Init);
	OP_FUNCTION(HT_Step);
	OP_FUNCTION(HT_Interpolate);
	OP_FUNCTION(HT_Reset);
#undef OP_FUNCTION
	exports.Set("version",Napi::String::New(env,OP_VERSION_STRING));
	return exports;
}

} // namespace

NODE_API_MODULE(openpave,init)
