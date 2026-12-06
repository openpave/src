/*************************************************************************

	OPENPAVE_CSHARP.CPP - Native half of the C# classes.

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
		The C# classes in OpenPave.cs are modelled on the C++ ones
		(LEsystem, LEbackcalc, FEMthermal and so on), and each of them
		holds one of the real C++ objects.  This is the shared library
		which they call to get at it.  C# can only call C functions, so
		there is one function here for each thing that can be done to
		an object, which takes the object as its first argument.

		Every function returns zero if it worked.  Otherwise it returns
		one of the OPCS_ values below, to say what kind of exception
		to throw, and opcs_message() has the reason.  Anything else
		comes back through pointers.  No C++ exception leaves this
		file.

*************************************************************************/

#include <climits>
#include <cstdarg>
#include <cstdio>
#include <exception>
#include <new>
#include <stdexcept>
#include <string>
#define _PROGRESS_IMP
#include "event.h"
#include "pavement.h"
#include "thermal.h"

using namespace OP;

#if defined(_WIN32)
#define OPCS_API extern "C" __declspec(dllexport)
#else
#define OPCS_API extern "C" __attribute__ ((visibility("default")))
#endif

// What went wrong, as the kind of exception to throw in C#.
#define OPCS_FAILED     1       // anything else
#define OPCS_RANGE      2       // an index or a number is out of range
#define OPCS_ARGUMENT   3       // an argument is not valid
#define OPCS_MEMORY     4       // out of memory

namespace {

// The last error or warning from the library on this thread.
thread_local std::string last_message;

/*
 * An LEsystem, which might be an LEbackcalc.  The two are kept apart
 * because LEsystem does not have a virtual destructor.
 */
struct le_handle
{
	LEsystem * le;
	LEbackcalc * bc;
};

int
fail(int code, const char * msg) noexcept
{
	try {
		last_message = msg;
	} catch (...) {
	}
	return code;
}

/*
 * Run f, and turn any exception into a return value.
 */
template<typename F>
int
guard(F && f) noexcept
{
	try {
		f();
		return 0;
	} catch (const std::out_of_range & e) {
		return fail(OPCS_RANGE,e.what());
	} catch (const std::invalid_argument & e) {
		return fail(OPCS_ARGUMENT,e.what());
	} catch (const std::bad_alloc &) {
		return fail(OPCS_MEMORY,"Out of memory!");
	} catch (const std::exception & e) {
		return fail(OPCS_FAILED,e.what());
	} catch (...) {
		return fail(OPCS_FAILED,"Unknown error!");
	}
}

LEbackcalc &
backcalc(le_handle * s)
{
	if (s->bc == nullptr)
		throw std::invalid_argument("Not a back-calculation!");
	return *s->bc;
}

/*
 * The group to use: UINT_MAX stands for the default group.
 */
unsigned
group(const le_handle * s, unsigned g) noexcept
{
	return (g == UINT_MAX ? s->le->defaultgroup() : g);
}

} // namespace

/*
 * Event handler.  Errors and warnings are kept for opcs_message(), and
 * anything else goes to stderr.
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
			last_message = buf;
		} catch (...) {
		}
	} else {
		vfprintf(stderr,fmt,args);
		fprintf(stderr,"\n");
	}
	va_end(args);
}

/*
 * The library as a whole.
 */
OPCS_API const char *
opcs_version() noexcept
{
	return OP_VERSION_STRING;
}

// The last error or warning on this thread.  The pointer is only good
// until the next call on the thread.
OPCS_API const char *
opcs_message() noexcept
{
	return last_message.c_str();
}

/*
 * LEsystem and LEbackcalc.
 */
OPCS_API int
opcs_le_new(int isbackcalc, le_handle ** s) noexcept
{
	return guard([&] {
		*s = nullptr;
		le_handle * n = new le_handle{nullptr,nullptr};
		try {
			if (isbackcalc)
				n->le = n->bc = new LEbackcalc();
			else
				n->le = new LEsystem();
		} catch (...) {
			delete n;
			throw;
		}
		*s = n;
	});
}

OPCS_API void
opcs_le_delete(le_handle * s) noexcept
{
	if (s == nullptr)
		return;
	if (s->bc != nullptr)
		delete s->bc;
	else
		delete s->le;
	delete s;
}

// p is the layer to go in front of, or UINT_MAX to go last, and l is set
// to the number that the new layer ends up with.
OPCS_API int
opcs_le_addlayer(le_handle * s, double h, double e, double v, double f,
	unsigned p, unsigned * l) noexcept
{
	return guard([&] {
		const unsigned n = s->le->layers();
		s->le->addlayer(h,e,v,f,p);
		*l = (p == UINT_MAX || n == 0 ? n : (p < n ? p : n-1));
	});
}

OPCS_API int
opcs_le_removelayer(le_handle * s, unsigned l) noexcept
{
	return guard([&] {
		if (l >= s->le->layers())
			throw std::out_of_range("Layer out of range!");
		s->le->removelayer(l);
	});
}

OPCS_API int
opcs_le_removelayers(le_handle * s) noexcept
{
	return guard([&] {
		s->le->removelayers();
	});
}

OPCS_API int
opcs_le_layers(const le_handle * s, unsigned * n) noexcept
{
	return guard([&] {
		*n = s->le->layers();
	});
}

// Gets the thickness, modulus, Poisson's ratio, slip, top and bottom.
OPCS_API int
opcs_le_getlayer(const le_handle * s, unsigned l, double out[6]) noexcept
{
	return guard([&] {
		if (l >= s->le->layers())
			throw std::out_of_range("Layer out of range!");
		const LElayer & pl = s->le->layer(l);
		out[0] = pl.thickness();
		out[1] = pl.emod();
		out[2] = pl.poissons();
		out[3] = pl.slip();
		out[4] = pl.top();
		out[5] = pl.bottom();
	});
}

// Sets one of the first four of those.
OPCS_API int
opcs_le_setlayer(le_handle * s, unsigned l, unsigned what, double value) noexcept
{
	return guard([&] {
		if (l >= s->le->layers())
			throw std::out_of_range("Layer out of range!");
		LElayer & pl = s->le->layer(l);
		switch (what) {
		case 0:
			pl.thickness(value);
			break;
		case 1:
			pl.emod(value);
			break;
		case 2:
			pl.poissons(value);
			break;
		case 3:
			pl.slip(value);
			break;
		default:
			throw std::invalid_argument("Not a layer property!");
		}
	});
}

OPCS_API int
opcs_le_getdefaultgroup(const le_handle * s, unsigned * g) noexcept
{
	return guard([&] {
		*g = s->le->defaultgroup();
	});
}

OPCS_API int
opcs_le_setdefaultgroup(le_handle * s, unsigned g) noexcept
{
	return guard([&] {
		s->le->defaultgroup(g);
	});
}

OPCS_API int
opcs_le_groups(const le_handle * s, unsigned * n) noexcept
{
	return guard([&] {
		*n = s->le->groups();
	});
}

OPCS_API int
opcs_le_addload(le_handle * s, unsigned g, double x, double y, double f,
	double p, double r) noexcept
{
	return guard([&] {
		s->le->addload(group(s,g),point2d(x,y),f,p,r);
	});
}

OPCS_API int
opcs_le_removeload(le_handle * s, unsigned g, unsigned i) noexcept
{
	return guard([&] {
		s->le->removeload(group(s,g),i);
	});
}

OPCS_API int
opcs_le_removeloads(le_handle * s, unsigned g) noexcept
{
	return guard([&] {
		s->le->removeloads(group(s,g));
	});
}

OPCS_API int
opcs_le_loads(const le_handle * s, unsigned g, unsigned * n) noexcept
{
	return guard([&] {
		if (g == UINT_MAX)
			*n = s->le->loads();
		else
			*n = s->le->loads(g);
	});
}

// Gets the position (x and y), force and radius.
OPCS_API int
opcs_le_getload(const le_handle * s, unsigned g, unsigned i,
	double out[4]) noexcept
{
	return guard([&] {
		g = group(s,g);
		if (i >= s->le->loads(g))
			throw std::out_of_range("Load out of range!");
		const paveload & l = s->le->getload(g,i);
		out[0] = l.x;
		out[1] = l.y;
		out[2] = l.force();
		out[3] = l.radius();
	});
}

OPCS_API int
opcs_le_addpoint(le_handle * s, double x, double y, double z,
	unsigned l) noexcept
{
	return guard([&] {
		s->le->addpoint(point3d(x,y,z),l);
	});
}

OPCS_API int
opcs_le_addgrid(le_handle * s, unsigned nx, const double * xp, unsigned ny,
	const double * yp, unsigned nz, const double * zp) noexcept
{
	return guard([&] {
		s->le->addgrid(nx,xp,ny,yp,nz,zp);
	});
}

OPCS_API int
opcs_le_removepoint(le_handle * s, double x, double y, double z,
	unsigned l) noexcept
{
	return guard([&] {
		s->le->removepoint(point3d(x,y,z),l);
	});
}

OPCS_API int
opcs_le_removepoints(le_handle * s) noexcept
{
	return guard([&] {
		s->le->removepoints();
	});
}

OPCS_API int
opcs_le_results(const le_handle * s, unsigned * n) noexcept
{
	return guard([&] {
		*n = s->le->results();
	});
}

// The number of the result at a point, or UINT_MAX if there is none.
OPCS_API int
opcs_le_resultpoint(const le_handle * s, double x, double y, double z,
	unsigned l, unsigned * i) noexcept
{
	return guard([&] {
		*i = s->le->resultpoint(point3d(x,y,z),l);
	});
}

// Gets the point (x, y and z), its layer and the 9 by 3 table of results.
OPCS_API int
opcs_le_result(const le_handle * s, unsigned g, unsigned i, double point[3],
	unsigned * il, double data[27]) noexcept
{
	return guard([&] {
		g = group(s,g);
		// Check for results first, since the groups only exist with them.
		if (s->le->results() == 0)
			throw std::runtime_error("No results available!");
		if (g >= s->le->groups())
			throw std::out_of_range("Load group out of range!");
		if (i >= s->le->results())
			throw std::out_of_range("Result out of range!");
		const pavedata & d = s->le->result(g,i);
		point[0] = d.x;
		point[1] = d.y;
		point[2] = d.z;
		*il = d.il;
		for (unsigned j = 0; j < 9; j++) {
			for (unsigned k = 0; k < 3; k++)
				data[j*3+k] = d.data[j][k];
		}
	});
}

// which is 0 for calculate(), which takes the result type, and 1, 2 and
// 3 for calc_accurate(), calc_odemark() and calc_fastnum().  A result
// type which names one of those three methods is sent to it, since
// calculate() itself would quietly use its normal method instead.
OPCS_API int
opcs_le_calculate(le_handle * s, unsigned which, unsigned type,
	int * ok) noexcept
{
	return guard([&] {
		*ok = 0;
		if (which == 0) {
			switch (type & LEsystem::mask) {
			case LEsystem::accurate: which = 1; break;
			case LEsystem::odemark:  which = 2; break;
			case LEsystem::fastnum:  which = 3; break;
			}
		}
		switch (which) {
		case 0:
			*ok = s->le->calculate(static_cast<LEsystem::resulttype>(type));
			break;
		case 1:
			*ok = s->le->calc_accurate();
			break;
		case 2:
			*ok = s->le->calc_odemark();
			break;
		case 3:
			*ok = s->le->calc_fastnum();
			break;
		default:
			throw std::invalid_argument("Not a calculation!");
		}
	});
}

OPCS_API int
opcs_bc_adddefl(le_handle * s, unsigned g, double x, double y, double z,
	double d) noexcept
{
	return guard([&] {
		backcalc(s).adddefl(group(s,g),point3d(x,y,z),d);
	});
}

OPCS_API int
opcs_bc_deflections(le_handle * s, unsigned * n) noexcept
{
	return guard([&] {
		*n = backcalc(s).deflections();
	});
}

// Gets the point (x, y and z), and the measured and calculated
// deflections, and the load group.
OPCS_API int
opcs_bc_getdefl(le_handle * s, unsigned i, double out[5], unsigned * g) noexcept
{
	return guard([&] {
		LEbackcalc & bc = backcalc(s);
		if (i >= bc.deflections())
			throw std::out_of_range("Deflection out of range!");
		const defldata & d = bc.getdefl(i);
		out[0] = d.x;
		out[1] = d.y;
		out[2] = d.z;
		out[3] = d.measured;
		out[4] = d.calculated;
		*g = d.lg;
	});
}

OPCS_API int
opcs_bc_removedeflections(le_handle * s) noexcept
{
	return guard([&] {
		backcalc(s).removedeflections();
	});
}

OPCS_API int
opcs_bc_setup(le_handle * s, double p, double n, double t, unsigned m) noexcept
{
	return guard([&] {
		backcalc(s).setup(p,n,t,m);
	});
}

OPCS_API int
opcs_bc_backcalc(le_handle * s, int * ok) noexcept
{
	return guard([&] {
		*ok = 0;
		*ok = backcalc(s).backcalc();
	});
}

/*
 * FEMthermal.
 */
OPCS_API int
opcs_ht_new(unsigned nl, const double * lh, const double * ld, unsigned n,
	const double * nd, const double * nt, double dt, unsigned w,
	FEMthermal ** t) noexcept
{
	return guard([&] {
		*t = nullptr;
		// The class takes these on trust.
		if (!(w == 1 || w == 2 || w == 4))
			throw std::invalid_argument("Invalid bandwidth!");
		if (n < w+1 || (n-1)%w != 0)
			throw std::invalid_argument(
				"Bad temperature mesh! Nodes must match bandwidth!");
		if (nl == 0)
			throw std::invalid_argument("No layers!");
		for (unsigned i = 0; i < nl-1; i++) {
			if (lh[i] <= 0.0)
				throw std::invalid_argument("Invalid Layer thickness!");
		}
		*t = new FEMthermal(nl,lh,ld,n,nd,nt,dt,w);
	});
}

OPCS_API void
opcs_ht_delete(FEMthermal * t) noexcept
{
	delete t;
}

OPCS_API int
opcs_ht_step(FEMthermal * t, double tt, double tb) noexcept
{
	return guard([&] {
		t->step(tt,tb);
	});
}

OPCS_API int
opcs_ht_interpolate(FEMthermal * t, unsigned np, const double * pd,
	double * pt) noexcept
{
	return guard([&] {
		t->interpolate(np,pd,pt);
	});
}
