/*************************************************************************

	OPENPAVE_JAVA.CPP - Native half of the Java classes.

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
		The Java classes in org/openpave are modelled on the C++ ones
		(LEsystem, LEbackcalc, FEMthermal and so on), and each of them
		holds one of the real C++ objects.  This is the shared library
		which they call to get at it, through the Java Native Interface.
		There is one function here for each native method of the class
		org.openpave.Native, which takes the object as a long.

		A C++ exception becomes a Java one, which is thrown when the
		function returns.  No C++ exception leaves this file.

*************************************************************************/

#include <jni.h>
#include <climits>
#include <cstdarg>
#include <cstdio>
#include <exception>
#include <new>
#include <stdexcept>
#include <string>
#include <vector>
#define _PROGRESS_IMP
#include "event.h"
#include "pavement.h"
#include "thermal.h"

using namespace OP;

// The name of the function for a native method of org.openpave.Native.
#define NATIVE(type,name) \
	extern "C" JNIEXPORT type JNICALL Java_org_openpave_Native_##name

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

// Thrown for an object which has been closed.
struct closed
{
};

// Thrown once there is a Java exception waiting.
struct pending
{
};

void
raise(JNIEnv * env, const char * cls, const char * msg) noexcept
{
	if (env->ExceptionCheck())
		return;
	jclass c = env->FindClass(cls);
	if (c != nullptr)
		env->ThrowNew(c,msg);
}

/*
 * Run f and return its value.  Any exception becomes a Java one, which
 * is thrown once we are back in Java, and the value is then nothing.
 */
template<typename F>
auto
guard(JNIEnv * env, F && f) noexcept -> decltype(f())
{
	try {
		return f();
	} catch (const pending &) {
	} catch (const closed &) {
		raise(env,"java/lang/IllegalStateException",
			"The object has been closed!");
	} catch (const std::out_of_range & e) {
		raise(env,"java/lang/IndexOutOfBoundsException",e.what());
	} catch (const std::invalid_argument & e) {
		raise(env,"java/lang/IllegalArgumentException",e.what());
	} catch (const std::bad_alloc &) {
		raise(env,"java/lang/OutOfMemoryError","Out of memory!");
	} catch (const std::exception & e) {
		raise(env,"org/openpave/OpenPaveException",e.what());
	} catch (...) {
		raise(env,"org/openpave/OpenPaveException","Unknown error!");
	}
	return decltype(f())();
}

le_handle *
handle(jlong h)
{
	if (h == 0)
		throw closed();
	return reinterpret_cast<le_handle *>(h);
}

LEsystem &
sys(jlong h)
{
	return *handle(h)->le;
}

LEbackcalc &
backcalc(jlong h)
{
	le_handle * s = handle(h);
	if (s->bc == nullptr)
		throw std::invalid_argument("Not a back-calculation!");
	return *s->bc;
}

FEMthermal &
thermal(jlong h)
{
	if (h == 0)
		throw closed();
	return *reinterpret_cast<FEMthermal *>(h);
}

/*
 * A number from Java as an index.  A negative one is never found.
 */
unsigned
index(jint i) noexcept
{
	return (i < 0 ? UINT_MAX-1 : unsigned(i));
}

/*
 * A layer number, where -1 is for the library to choose.
 */
unsigned
layer(jint l)
{
	if (l < -1)
		throw std::out_of_range("Layer out of range!");
	return (l < 0 ? UINT_MAX : unsigned(l));
}

/*
 * The group to use, where -1 stands for the default group.
 */
unsigned
group(LEsystem & s, jint g)
{
	if (g < -1)
		throw std::out_of_range("Load group out of range!");
	return (g < 0 ? s.defaultgroup() : unsigned(g));
}

/*
 * The numbers in a Java array.
 */
std::vector<double>
doubles(JNIEnv * env, jdoubleArray a)
{
	if (a == nullptr)
		throw std::invalid_argument("An array is missing!");
	const jsize n = env->GetArrayLength(a);
	std::vector<double> rv(size_t(n),0.0);
	if (n > 0)
		env->GetDoubleArrayRegion(a,0,n,rv.data());
	if (env->ExceptionCheck())
		throw pending();
	return rv;
}

/*
 * A new Java array of numbers.
 */
jdoubleArray
array(JNIEnv * env, const double * d, size_t n)
{
	jdoubleArray a = env->NewDoubleArray(jsize(n));
	if (a == nullptr)
		throw pending();
	if (n > 0)
		env->SetDoubleArrayRegion(a,0,jsize(n),d);
	return a;
}

// Never hand the library a null pointer for an empty array.
const double *
ptr(const std::vector<double> & v) noexcept
{
	static const double none = 0.0;
	return (v.empty() ? &none : v.data());
}

} // namespace

/*
 * Event handler.  Errors and warnings are kept for message(), and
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
NATIVE(jstring,version)(JNIEnv * env, jclass)
{
	return env->NewStringUTF(OP_VERSION_STRING);
}

// The last error or warning on this thread.
NATIVE(jstring,message)(JNIEnv * env, jclass)
{
	return env->NewStringUTF(last_message.c_str());
}

/*
 * LEsystem and LEbackcalc.
 */
NATIVE(jlong,leNew)(JNIEnv * env, jclass, jboolean isbackcalc)
{
	return guard(env,[&] {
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
		return reinterpret_cast<jlong>(n);
	});
}

NATIVE(void,leDelete)(JNIEnv *, jclass, jlong h)
{
	le_handle * s = reinterpret_cast<le_handle *>(h);
	if (s == nullptr)
		return;
	if (s->bc != nullptr)
		delete s->bc;
	else
		delete s->le;
	delete s;
}

// p is the layer to go in front of, or -1 to go last.  Returns the number
// that the new layer ends up with.
NATIVE(jint,leAddLayer)(JNIEnv * env, jclass, jlong h, jdouble t, jdouble e,
	jdouble v, jdouble f, jint p)
{
	return guard(env,[&] {
		LEsystem & s = sys(h);
		const unsigned n = s.layers(), at = layer(p);
		s.addlayer(t,e,v,f,at);
		return jint(at == UINT_MAX || n == 0 ? n : (at < n ? at : n-1));
	});
}

NATIVE(void,leRemoveLayer)(JNIEnv * env, jclass, jlong h, jint l)
{
	guard(env,[&] {
		LEsystem & s = sys(h);
		if (index(l) >= s.layers())
			throw std::out_of_range("Layer out of range!");
		s.removelayer(index(l));
	});
}

NATIVE(void,leRemoveLayers)(JNIEnv * env, jclass, jlong h)
{
	guard(env,[&] {
		sys(h).removelayers();
	});
}

NATIVE(jint,leLayers)(JNIEnv * env, jclass, jlong h)
{
	return guard(env,[&] {
		return jint(sys(h).layers());
	});
}

// Gets the thickness, modulus, Poisson's ratio, slip, top and bottom.
NATIVE(jdoubleArray,leGetLayer)(JNIEnv * env, jclass, jlong h, jint l)
{
	return guard(env,[&] {
		LEsystem & s = sys(h);
		if (index(l) >= s.layers())
			throw std::out_of_range("Layer out of range!");
		const LElayer & pl = s.layer(index(l));
		const double out[6] = {pl.thickness(), pl.emod(), pl.poissons(),
			pl.slip(), pl.top(), pl.bottom()};
		return array(env,out,6);
	});
}

// Sets one of the first four of those.
NATIVE(void,leSetLayer)(JNIEnv * env, jclass, jlong h, jint l, jint what,
	jdouble value)
{
	guard(env,[&] {
		LEsystem & s = sys(h);
		if (index(l) >= s.layers())
			throw std::out_of_range("Layer out of range!");
		LElayer & pl = s.layer(index(l));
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

NATIVE(jint,leGetDefaultGroup)(JNIEnv * env, jclass, jlong h)
{
	return guard(env,[&] {
		return jint(sys(h).defaultgroup());
	});
}

NATIVE(void,leSetDefaultGroup)(JNIEnv * env, jclass, jlong h, jint g)
{
	guard(env,[&] {
		if (g < 0)
			throw std::out_of_range("Load group out of range!");
		sys(h).defaultgroup(unsigned(g));
	});
}

NATIVE(jint,leGroups)(JNIEnv * env, jclass, jlong h)
{
	return guard(env,[&] {
		return jint(sys(h).groups());
	});
}

NATIVE(void,leAddLoad)(JNIEnv * env, jclass, jlong h, jint g, jdouble x,
	jdouble y, jdouble f, jdouble p, jdouble r)
{
	guard(env,[&] {
		LEsystem & s = sys(h);
		s.addload(group(s,g),point2d(x,y),f,p,r);
	});
}

NATIVE(void,leRemoveLoad)(JNIEnv * env, jclass, jlong h, jint g, jint i)
{
	guard(env,[&] {
		LEsystem & s = sys(h);
		s.removeload(group(s,g),index(i));
	});
}

NATIVE(void,leRemoveLoads)(JNIEnv * env, jclass, jlong h, jint g)
{
	guard(env,[&] {
		LEsystem & s = sys(h);
		s.removeloads(group(s,g));
	});
}

NATIVE(jint,leLoads)(JNIEnv * env, jclass, jlong h, jint g)
{
	return guard(env,[&] {
		LEsystem & s = sys(h);
		if (g == -1)
			return jint(s.loads());
		return jint(s.loads(group(s,g)));
	});
}

// Gets the position (x and y), force and radius.
NATIVE(jdoubleArray,leGetLoad)(JNIEnv * env, jclass, jlong h, jint g, jint i)
{
	return guard(env,[&] {
		LEsystem & s = sys(h);
		const unsigned lg = group(s,g);
		if (index(i) >= s.loads(lg))
			throw std::out_of_range("Load out of range!");
		const paveload & l = s.getload(lg,index(i));
		const double out[4] = {l.x, l.y, l.force(), l.radius()};
		return array(env,out,4);
	});
}

NATIVE(void,leAddPoint)(JNIEnv * env, jclass, jlong h, jdouble x, jdouble y,
	jdouble z, jint l)
{
	guard(env,[&] {
		sys(h).addpoint(point3d(x,y,z),layer(l));
	});
}

NATIVE(void,leAddGrid)(JNIEnv * env, jclass, jlong h, jdoubleArray xp,
	jdoubleArray yp, jdoubleArray zp)
{
	guard(env,[&] {
		LEsystem & s = sys(h);
		const std::vector<double> x = doubles(env,xp), y = doubles(env,yp),
			z = doubles(env,zp);
		s.addgrid(unsigned(x.size()),ptr(x),unsigned(y.size()),ptr(y),
			unsigned(z.size()),ptr(z));
	});
}

NATIVE(void,leRemovePoint)(JNIEnv * env, jclass, jlong h, jdouble x,
	jdouble y, jdouble z, jint l)
{
	guard(env,[&] {
		sys(h).removepoint(point3d(x,y,z),layer(l));
	});
}

NATIVE(void,leRemovePoints)(JNIEnv * env, jclass, jlong h)
{
	guard(env,[&] {
		sys(h).removepoints();
	});
}

NATIVE(jint,leResults)(JNIEnv * env, jclass, jlong h)
{
	return guard(env,[&] {
		return jint(sys(h).results());
	});
}

// The number of the result at a point, or -1 if there is none.
NATIVE(jint,leResultPoint)(JNIEnv * env, jclass, jlong h, jdouble x,
	jdouble y, jdouble z, jint l)
{
	return guard(env,[&] {
		const unsigned i = sys(h).resultpoint(point3d(x,y,z),layer(l));
		return (i == UINT_MAX ? jint(-1) : jint(i));
	});
}

// Gets the point (x, y and z), its layer and then the 9 by 3 table of
// results.
NATIVE(jdoubleArray,leResult)(JNIEnv * env, jclass, jlong h, jint g, jint i)
{
	return guard(env,[&] {
		LEsystem & s = sys(h);
		const unsigned lg = group(s,g);
		// Check for results first, since the groups only exist with them.
		if (s.results() == 0)
			throw std::runtime_error("No results available!");
		if (lg >= s.groups())
			throw std::out_of_range("Load group out of range!");
		if (index(i) >= s.results())
			throw std::out_of_range("Result out of range!");
		const pavedata & d = s.result(lg,index(i));
		double out[4+27] = {d.x, d.y, d.z, double(d.il)};
		for (unsigned j = 0; j < 9; j++) {
			for (unsigned k = 0; k < 3; k++)
				out[4+j*3+k] = d.data[j][k];
		}
		return array(env,out,4+27);
	});
}

// which is 0 for calculate(), which takes the result type, and 1, 2 and
// 3 for calc_accurate(), calc_odemark() and calc_fastnum().  A result
// type which names one of those three methods is sent to it, since
// calculate() itself would quietly use its normal method instead.
NATIVE(jboolean,leCalculate)(JNIEnv * env, jclass, jlong h, jint which,
	jint type)
{
	return guard(env,[&] {
		LEsystem & s = sys(h);
		bool ok = false;
		if (which == 0) {
			switch (unsigned(type) & LEsystem::mask) {
			case LEsystem::accurate: which = 1; break;
			case LEsystem::odemark:  which = 2; break;
			case LEsystem::fastnum:  which = 3; break;
			}
		}
		switch (which) {
		case 0:
			ok = s.calculate(static_cast<LEsystem::resulttype>(type));
			break;
		case 1:
			ok = s.calc_accurate();
			break;
		case 2:
			ok = s.calc_odemark();
			break;
		case 3:
			ok = s.calc_fastnum();
			break;
		default:
			throw std::invalid_argument("Not a calculation!");
		}
		return jboolean(ok ? JNI_TRUE : JNI_FALSE);
	});
}

NATIVE(void,bcAddDefl)(JNIEnv * env, jclass, jlong h, jint g, jdouble x,
	jdouble y, jdouble z, jdouble d)
{
	guard(env,[&] {
		LEbackcalc & bc = backcalc(h);
		bc.adddefl(group(bc,g),point3d(x,y,z),d);
	});
}

NATIVE(jint,bcDeflections)(JNIEnv * env, jclass, jlong h)
{
	return guard(env,[&] {
		return jint(backcalc(h).deflections());
	});
}

// Gets the point (x, y and z), the measured and calculated deflections,
// and the load group.
NATIVE(jdoubleArray,bcGetDefl)(JNIEnv * env, jclass, jlong h, jint i)
{
	return guard(env,[&] {
		LEbackcalc & bc = backcalc(h);
		if (index(i) >= bc.deflections())
			throw std::out_of_range("Deflection out of range!");
		const defldata & d = bc.getdefl(index(i));
		const double out[6] = {d.x, d.y, d.z, d.measured, d.calculated,
			double(d.lg)};
		return array(env,out,6);
	});
}

NATIVE(void,bcRemoveDeflections)(JNIEnv * env, jclass, jlong h)
{
	guard(env,[&] {
		backcalc(h).removedeflections();
	});
}

NATIVE(void,bcSetup)(JNIEnv * env, jclass, jlong h, jdouble p, jdouble n,
	jdouble t, jint m)
{
	guard(env,[&] {
		if (m < 0)
			throw std::out_of_range("Maximum steps out of range!");
		backcalc(h).setup(p,n,t,unsigned(m));
	});
}

NATIVE(jboolean,bcBackcalc)(JNIEnv * env, jclass, jlong h)
{
	return guard(env,[&] {
		return jboolean(backcalc(h).backcalc() ? JNI_TRUE : JNI_FALSE);
	});
}

/*
 * FEMthermal.
 */
NATIVE(jlong,htNew)(JNIEnv * env, jclass, jdoubleArray lhp, jdoubleArray ldp,
	jdoubleArray ndp, jdoubleArray ntp, jdouble dt, jint bands)
{
	return guard(env,[&] {
		const std::vector<double> lh = doubles(env,lhp), ld = doubles(env,ldp),
			nd = doubles(env,ndp), nt = doubles(env,ntp);
		const unsigned nl = unsigned(lh.size()), n = unsigned(nd.size());
		// The class takes these on trust.
		if (ld.size() != lh.size())
			throw std::invalid_argument(
				"There must be a diffusivity for each layer.");
		if (nt.size() != nd.size())
			throw std::invalid_argument(
				"There must be a temperature for each node.");
		if (!(bands == 1 || bands == 2 || bands == 4))
			throw std::invalid_argument("Invalid bandwidth!");
		const unsigned w = unsigned(bands);
		if (n < w+1 || (n-1)%w != 0)
			throw std::invalid_argument(
				"Bad temperature mesh! Nodes must match bandwidth!");
		if (nl == 0)
			throw std::invalid_argument("No layers!");
		for (unsigned i = 0; i < nl-1; i++) {
			if (lh[i] <= 0.0)
				throw std::invalid_argument("Invalid Layer thickness!");
		}
		return reinterpret_cast<jlong>(new FEMthermal(nl,lh.data(),
			ld.data(),n,nd.data(),nt.data(),dt,w));
	});
}

NATIVE(void,htDelete)(JNIEnv *, jclass, jlong h)
{
	delete reinterpret_cast<FEMthermal *>(h);
}

NATIVE(void,htStep)(JNIEnv * env, jclass, jlong h, jdouble tt, jdouble tb)
{
	guard(env,[&] {
		thermal(h).step(tt,tb);
	});
}

NATIVE(jdoubleArray,htInterpolate)(JNIEnv * env, jclass, jlong h,
	jdoubleArray pdp)
{
	return guard(env,[&] {
		FEMthermal & t = thermal(h);
		const std::vector<double> pd = doubles(env,pdp);
		std::vector<double> pt(pd.size()+1,0.0);
		t.interpolate(unsigned(pd.size()),ptr(pd),pt.data());
		return array(env,pt.data(),pd.size());
	});
}
