/*************************************************************************

	OPENPAVE_PYTHON.CPP - Python wrapper for the libop C API.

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
		Python extension module "_openpave".  The module that people
		import is openpave.py, which passes these functions on and adds
		some classes.  Each function has the same name and the same
		arguments in the same order, except that:
		  - array lengths are taken from the arrays, so the count
		    arguments (nl, na, np, nd, nn, nt) are left out;
		  - arrays can be any sequence of numbers (lists, tuples,
		    array.array, numpy arrays);
		  - output arrays are returned as an array.array('d'), rather
		    than being passed in (OP_LE_BackCalc returns a dict); and
		  - errors are raised as exceptions, rather than returned.
		Results with 27 values per point are returned as one array of
		27*n values, in the order given in libop.h.  With numpy use
		numpy.asarray(res).reshape(-1,27), which does not copy.

		libop.cpp is compiled into the module (with LIBOP_STATIC), so
		that errors come here rather than going to a message box or
		to stderr.

		Only the limited API is used, so the module does not depend on
		the version of Python that it was built with.

*************************************************************************/

#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <cstdarg>
#include <cstdio>
#include <exception>
#include <new>
#include <string>
#include <vector>
#include "event.h"
#include "libop.h"

namespace {

// The last error reported by the library.
thread_local std::string last_error;

// The array.array type, for returning results.
PyObject * array_type = nullptr;

// Thrown once a Python exception has been set.
struct py_error
{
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

/*
 * Helpers for getting arguments.  These all raise a TypeError or
 * ValueError if the argument is not suitable.
 */
struct args
{
	PyObject * const tuple;
	const char * const func;
	Py_ssize_t next = 0;

	args(PyObject * t, const char * f)
	  : tuple(t), func(f) {
		last_error.clear();
	}
	[[noreturn]] void raise(PyObject * type, const std::string & msg) const {
		PyErr_SetString(type,(std::string(func) + ": " + msg).c_str());
		throw py_error();
	}
	[[noreturn]] void fail(const char * what,
			PyObject * type = PyExc_TypeError) const {
		raise(type,"argument " + std::to_string(next) + " " + what);
	}
	// The next argument (a borrowed reference).  The number of
	// arguments has already been checked.
	PyObject * arg() {
		PyObject * o = PyTuple_GetItem(tuple,next++);
		if (o == nullptr)
			throw py_error();
		return o;
	}
	double num(PyObject * o, const char * what) const {
		const double d = PyFloat_AsDouble(o);
		if (d == -1.0 && PyErr_Occurred()) {
			PyErr_Clear();
			fail(what);
		}
		return d;
	}
	double num() {
		return num(arg(),"must be a number");
	}
	unsigned uint() {
		const double d = num();
		if (!(d >= 0.0 && d <= 4294967295.0) || d != double(unsigned(d)))
			fail("must be a non-negative integer",PyExc_ValueError);
		return unsigned(d);
	}
	long token() {
		const double d = num();
		if (!(d >= 0.0 && d <= 2147483647.0) || d != double(long(d)))
			fail("must be a token",PyExc_ValueError);
		return long(d);
	}
	// A sequence of numbers of length n, or of any length if n is
	// SIZE_MAX.
	std::vector<double> doubles(size_t n = SIZE_MAX) {
		const char * const what = "must be a sequence of numbers";
		PyObject * o = arg();
		if (!PySequence_Check(o) || PyUnicode_Check(o) || PyBytes_Check(o))
			fail(what);
		const Py_ssize_t len = PySequence_Size(o);
		if (len < 0) {
			PyErr_Clear();
			fail(what);
		}
		std::vector<double> rv(size_t(len),0.0);
		for (Py_ssize_t i = 0; i < len; i++) {
			PyObject * e = PySequence_GetItem(o,i);
			if (e == nullptr) {
				PyErr_Clear();
				fail(what);
			}
			const double d = PyFloat_AsDouble(e);
			Py_DECREF(e);
			if (d == -1.0 && PyErr_Occurred()) {
				PyErr_Clear();
				fail(what);
			}
			rv[size_t(i)] = d;
		}
		if (n != SIZE_MAX && rv.size() != n) {
			const std::string msg = "must have " + std::to_string(n)
				+ " values";
			fail(msg.c_str(),PyExc_ValueError);
		}
		return rv;
	}
	std::vector<unsigned> uints(size_t n = SIZE_MAX) {
		const std::vector<double> d = doubles(n);
		std::vector<unsigned> rv(d.size());
		for (size_t i = 0; i < d.size(); i++) {
			if (!(d[i] >= 0.0 && d[i] <= 4294967295.0)
			 || d[i] != double(unsigned(d[i])))
				fail("must be a sequence of non-negative integers",
					PyExc_ValueError);
			rv[i] = unsigned(d[i]);
		}
		return rv;
	}
	// Raise the last error from the library.
	[[noreturn]] void error() const {
		raise(PyExc_RuntimeError,last_error.empty() ? "failed" : last_error);
	}
	// Check the return value of a library function.
	PyObject * check(int rv) const {
		if (rv)
			error();
		Py_RETURN_NONE;
	}
	PyObject * integer(long n) const {
		PyObject * rv = PyLong_FromLong(n);
		if (rv == nullptr)
			throw py_error();
		return rv;
	}
	PyObject * array(const std::vector<double> & v) const {
		// A null pointer here would be taken to mean None.
		PyObject * rv = PyObject_CallFunction(array_type,"sy#","d",
			(v.empty() ? "" : reinterpret_cast<const char *>(v.data())),
			Py_ssize_t(v.size()*sizeof(double)));
		if (rv == nullptr)
			throw py_error();
		return rv;
	}
	// The number of results for a token, which must have some.
	unsigned results(long t) const {
		const int n = OP_LE_NumResults(t);
		if (n < 0)
			error();
		if (n == 0)
			raise(PyExc_RuntimeError,"No results available!");
		return unsigned(n);
	}
	// Check a (zero based) group number for a token.
	void group(long t, unsigned g) const {
		const int n = OP_LE_NumGroups(t);
		if (n < 0)
			error();
		if (g >= unsigned(n))
			raise(PyExc_IndexError,"Bad group number!");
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

PyObject *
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
	Py_DECREF(a.check(OP_LE_Calc(flags,unsigned(h.size()),ptr(h),ptr(E),
		ptr(v),ptr(f),unsigned(ax.size()),ptr(ax),ptr(ay),ptr(al),ptr(ap),
		ptr(ar),unsigned(px.size()),ptr(px),ptr(py),ptr(pz),ptr(pl),
		reinterpret_cast<double (*)[27]>(res.data()))));
	res.resize(27*px.size());
	return a.array(res);
}

PyObject *
LE_Calc_CalME(args & a)
{
	const unsigned flags = a.uint();
	const auto h = a.doubles(), E = a.doubles(h.size()),
		v = a.doubles(h.size()), f = a.doubles(h.size());
	const auto ax = a.doubles(), ay = a.doubles(ax.size()),
		ap = a.doubles(ax.size()), ar = a.doubles(ax.size());
	const auto px = a.doubles();
	if (px.size() > 150)
		a.fail("must have no more than 150 values",PyExc_ValueError);
	const auto py = a.doubles(px.size()), pz = a.doubles(px.size());
	const auto pl = a.uints(px.size());
	// The results are in 18 columns of 150 points.
	std::vector<double> res(18*150);
	Py_DECREF(a.check(OP_LE_Calc_CalME(flags,unsigned(h.size()),ptr(h),
		ptr(E),ptr(v),ptr(f),unsigned(ax.size()),ptr(ax),ptr(ay),ptr(ap),
		ptr(ar),unsigned(px.size()),ptr(px),ptr(py),ptr(pz),ptr(pl),
		res.data())));
	return a.array(res);
}

PyObject *
LE_Create(args & a)
{
	const long t = OP_LE_Create();
	if (t == 0)
		a.error();
	return a.integer(t);
}

PyObject *
LE_AddLayer(args & a)
{
	const long t = a.token();
	const double h = a.num(), E = a.num(), v = a.num(), f = a.num();
	return a.check(OP_LE_AddLayer(t,h,E,v,f));
}

PyObject *
LE_InsertLayer(args & a)
{
	const long t = a.token();
	const unsigned p = a.uint();
	const double h = a.num(), E = a.num(), v = a.num(), f = a.num();
	return a.check(OP_LE_InsertLayer(t,p,h,E,v,f));
}

PyObject *
LE_RemoveLayer(args & a)
{
	const long t = a.token();
	const unsigned p = a.uint();
	return a.check(OP_LE_RemoveLayer(t,p));
}

PyObject *
LE_RemoveLayers(args & a)
{
	return a.check(OP_LE_RemoveLayers(a.token()));
}

PyObject *
LE_AddLoad(args & a)
{
	const long t = a.token();
	const double ax = a.num(), ay = a.num(), al = a.num(), ap = a.num(),
		ar = a.num();
	return a.check(OP_LE_AddLoad(t,ax,ay,al,ap,ar));
}

PyObject *
LE_RemoveLoad(args & a)
{
	const long t = a.token();
	const unsigned l = a.uint();
	return a.check(OP_LE_RemoveLoad(t,l));
}

PyObject *
LE_RemoveLoads(args & a)
{
	return a.check(OP_LE_RemoveLoads(a.token()));
}

PyObject *
LE_AddGroupLoad(args & a)
{
	const long t = a.token();
	const unsigned g = a.uint();
	const double ax = a.num(), ay = a.num(), al = a.num(), ap = a.num(),
		ar = a.num();
	return a.check(OP_LE_AddGroupLoad(t,g,ax,ay,al,ap,ar));
}

PyObject *
LE_RemoveGroupLoad(args & a)
{
	const long t = a.token();
	const unsigned g = a.uint(), l = a.uint();
	return a.check(OP_LE_RemoveGroupLoad(t,g,l));
}

PyObject *
LE_RemoveGroup(args & a)
{
	const long t = a.token();
	const unsigned g = a.uint();
	return a.check(OP_LE_RemoveGroup(t,g));
}

PyObject *
LE_RemoveAllLoadGroups(args & a)
{
	return a.check(OP_LE_RemoveAllLoadGroups(a.token()));
}

PyObject *
LE_AddPoint(args & a)
{
	const long t = a.token();
	const double px = a.num(), py = a.num(), pz = a.num();
	const unsigned pl = a.uint();
	return a.check(OP_LE_AddPoint(t,px,py,pz,pl));
}

PyObject *
LE_RemovePoint(args & a)
{
	const long t = a.token();
	const double px = a.num(), py = a.num(), pz = a.num();
	const unsigned pl = a.uint();
	return a.check(OP_LE_RemovePoint(t,px,py,pz,pl));
}

PyObject *
LE_RemovePoints(args & a)
{
	return a.check(OP_LE_RemovePoints(a.token()));
}

PyObject *
LE_Calculate(args & a)
{
	const long t = a.token();
	const unsigned flags = a.uint();
	return a.check(OP_LE_Calculate(t,flags));
}

PyObject *
LE_NumGroups(args & a)
{
	const int n = OP_LE_NumGroups(a.token());
	if (n < 0)
		a.error();
	return a.integer(n);
}

PyObject *
LE_NumResults(args & a)
{
	const int n = OP_LE_NumResults(a.token());
	if (n < 0)
		a.error();
	return a.integer(n);
}

PyObject *
LE_Result(args & a)
{
	const long t = a.token();
	const unsigned i = a.uint();
	if (i >= a.results(t))
		a.fail("is not a result number",PyExc_IndexError);
	std::vector<double> res(27);
	Py_DECREF(a.check(OP_LE_Result(t,i,res.data())));
	return a.array(res);
}

PyObject *
LE_Results(args & a)
{
	const long t = a.token();
	std::vector<double> res(27*a.results(t));
	Py_DECREF(a.check(OP_LE_Results(t,
		reinterpret_cast<double (*)[27]>(res.data()))));
	return a.array(res);
}

PyObject *
LE_GroupResult(args & a)
{
	const long t = a.token();
	const unsigned g = a.uint(), i = a.uint();
	a.group(t,g);
	if (i >= a.results(t))
		a.fail("is not a result number",PyExc_IndexError);
	std::vector<double> res(27);
	Py_DECREF(a.check(OP_LE_GroupResult(t,g,i,res.data())));
	return a.array(res);
}

PyObject *
LE_GroupResults(args & a)
{
	const long t = a.token();
	const unsigned g = a.uint();
	a.group(t,g);
	std::vector<double> res(27*a.results(t));
	Py_DECREF(a.check(OP_LE_GroupResults(t,g,
		reinterpret_cast<double (*)[27]>(res.data()))));
	return a.array(res);
}

PyObject *
LE_Reset(args & a)
{
	return a.check(OP_LE_Reset(a.token()));
}

/*
 * OP_LE_BackCalc(p, n, t, m, h, E, v, f, ax, ay, al, ap, ar, px, py, dz)
 *
 * The number of drops is the number of deflections divided by the number
 * of points.  With more than one drop there must be one load location,
 * and al and ap can have either one value or one for each drop.  This
 * returns a dict, with the backcalculated moduli as "E" and whether the
 * backcalculation converged as "converged".
 */
PyObject *
LE_BackCalc(args & a)
{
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
		a.fail("must have a deflection for every point in every drop",
			PyExc_ValueError);
	const size_t nd = dz.size()/px.size();
	if (nd > 1) {
		if (ax.size() != 1)
			a.raise(PyExc_ValueError,
				"Can only have one load location with multiple drops!");
		// The library reads al or ap for every drop, depending on al[0].
		if ((al.size() != 1 && al.size() != nd)
		 || (ap.size() != 1 && ap.size() != nd))
			a.raise(PyExc_ValueError,
				"al and ap must have one value, or one for each drop");
		al.resize(nd,al[0]);
		ap.resize(nd,ap[0]);
	} else if (al.size() != ax.size() || ap.size() != ax.size()) {
		a.raise(PyExc_ValueError,
			"al and ap must have a value for each load");
	}
	// Unlike the other functions, this returns 1 if it converged, 0 if it
	// did not, and -1 if there was an error, which also leaves a message.
	const int rv = OP_LE_BackCalc(p,n,t,m,unsigned(h.size()),ptr(h),E.data(),
		ptr(v),ptr(f),unsigned(ax.size()),ptr(ax),ptr(ay),ptr(al),ptr(ap),
		ptr(ar),unsigned(px.size()),unsigned(nd),ptr(px),ptr(py),ptr(dz));
	if (!last_error.empty())
		a.error();
	PyObject * res = Py_BuildValue("{s:N,s:O}","E",a.array(E),
		"converged",(rv != 0 ? Py_True : Py_False));
	if (res == nullptr)
		throw py_error();
	return res;
}

/*
 * OP_HT_Init(h, D, nd, nt, nw, dt)
 */
PyObject *
HT_Init(args & a)
{
	const auto h = a.doubles();
	if (h.empty())
		a.fail("must have at least one layer",PyExc_ValueError);
	const auto D = a.doubles(h.size());
	const auto nd = a.doubles(), nt = a.doubles(nd.size());
	const unsigned nw = a.uint();
	const double dt = a.num();
	const long t = OP_HT_Init(unsigned(h.size()),ptr(h),ptr(D),
		unsigned(nd.size()),ptr(nd),ptr(nt),nw,dt);
	if (t == 0)
		a.error();
	return a.integer(t);
}

PyObject *
HT_Step(args & a)
{
	const long t = a.token();
	const auto tt = a.doubles();
	const double tb = a.num();
	return a.check(OP_HT_Step(t,unsigned(tt.size()),ptr(tt),tb));
}

PyObject *
HT_Interpolate(args & a)
{
	const long t = a.token();
	const auto pd = a.doubles();
	std::vector<double> pt(pd.size()+1);
	Py_DECREF(a.check(OP_HT_Interpolate(t,unsigned(pd.size()),ptr(pd),
		pt.data())));
	pt.resize(pd.size());
	return a.array(pt);
}

PyObject *
HT_Reset(args & a)
{
	return a.check(OP_HT_Reset(a.token()));
}

/*
 * Call one of the functions above with n arguments, turning any C++
 * exception into a Python one.
 */
PyObject *
call(PyObject * (*f)(args &), const char * name, Py_ssize_t n,
	PyObject * tuple) noexcept
{
	try {
		const Py_ssize_t given = PyTuple_Size(tuple);
		if (given != n) {
			PyErr_Format(PyExc_TypeError,"%s() takes %zd arguments "
				"(%zd given)",name,n,given);
			return nullptr;
		}
		args a(tuple,name);
		return f(a);
	} catch (const py_error &) {
	} catch (const std::bad_alloc &) {
		PyErr_NoMemory();
	} catch (const std::exception & e) {
		PyErr_SetString(PyExc_RuntimeError,e.what());
	} catch (...) {
		PyErr_SetString(PyExc_RuntimeError,"unknown error");
	}
	return nullptr;
}

/*
 * The functions in the module, with the number of arguments and the
 * arguments themselves (which become the help text).
 */
#define OP_FUNCTIONS(F) \
	F(LE_Calc,14,"flags, h, E, v, f, ax, ay, al, ap, ar, px, py, pz, pl") \
	F(LE_Calc_CalME,13,"flags, h, E, v, f, ax, ay, ap, ar, px, py, pz, pl") \
	F(LE_Create,0,"") \
	F(LE_AddLayer,5,"token, h, E, v, f") \
	F(LE_InsertLayer,6,"token, p, h, E, v, f") \
	F(LE_RemoveLayer,2,"token, p") \
	F(LE_RemoveLayers,1,"token") \
	F(LE_AddLoad,6,"token, ax, ay, al, ap, ar") \
	F(LE_RemoveLoad,2,"token, l") \
	F(LE_RemoveLoads,1,"token") \
	F(LE_AddGroupLoad,7,"token, g, ax, ay, al, ap, ar") \
	F(LE_RemoveGroupLoad,3,"token, g, l") \
	F(LE_RemoveGroup,2,"token, g") \
	F(LE_RemoveAllLoadGroups,1,"token") \
	F(LE_AddPoint,5,"token, px, py, pz, pl") \
	F(LE_RemovePoint,5,"token, px, py, pz, pl") \
	F(LE_RemovePoints,1,"token") \
	F(LE_Calculate,2,"token, flags") \
	F(LE_NumGroups,1,"token") \
	F(LE_NumResults,1,"token") \
	F(LE_Result,2,"token, i") \
	F(LE_Results,1,"token") \
	F(LE_GroupResult,3,"token, g, i") \
	F(LE_GroupResults,2,"token, g") \
	F(LE_Reset,1,"token") \
	F(LE_BackCalc,16, \
		"p, n, t, m, h, E, v, f, ax, ay, al, ap, ar, px, py, dz") \
	F(HT_Init,6,"h, D, nd, nt, nw, dt") \
	F(HT_Step,3,"token, tt, tb") \
	F(HT_Interpolate,2,"token, pd") \
	F(HT_Reset,1,"token")

#define OP_FUNCTION(n,c,d) \
PyObject * \
py_##n(PyObject *, PyObject * tuple) \
{ \
	return call(n,"OP_" #n,c,tuple); \
}
OP_FUNCTIONS(OP_FUNCTION)
#undef OP_FUNCTION

PyMethodDef methods[] = {
#define OP_FUNCTION(n,c,d) \
	{"OP_" #n,py_##n,METH_VARARGS,"OP_" #n "(" d ")\n--\n\n" \
		"See libop.h for what the arguments are."},
	OP_FUNCTIONS(OP_FUNCTION)
#undef OP_FUNCTION
	{nullptr,nullptr,0,nullptr}
};

PyModuleDef module = {
	PyModuleDef_HEAD_INIT,
	"_openpave",
	"OpenPave.org pavement engineering calculations (the libop C API).",
	-1,
	methods,
	nullptr,
	nullptr,
	nullptr,
	nullptr
};

} // namespace

PyMODINIT_FUNC
PyInit__openpave()
{
	PyObject * m = PyImport_ImportModule("array");
	if (m == nullptr)
		return nullptr;
	array_type = PyObject_GetAttrString(m,"array");
	Py_DECREF(m);
	if (array_type == nullptr)
		return nullptr;
	m = PyModule_Create(&module);
	if (m == nullptr)
		return nullptr;
	if (PyModule_AddStringConstant(m,"version",OP_VERSION_STRING) != 0
	 || PyModule_AddStringConstant(m,"__version__",OP_VERSION_STRING) != 0) {
		Py_DECREF(m);
		return nullptr;
	}
	return m;
}
