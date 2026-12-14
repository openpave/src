/*************************************************************************

	WASM.CPP - WASM wrapper for OpenPave classes.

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

	Portions Copyright (C) 2006-2008 OpenPave.org.

	Contributor(s): Jeremy Lea <reg@openpave.org>.

	History:
		2022/07/20 - Created by Jeremy Lea <reg@openpave.org>

*************************************************************************/

#include <cstdarg>
#include <memory>
#define _EVENT_IMP
#include "event.h"
#include "tree.h"
#include "pavement.h"
#include "thermal.h"
#include "dcp.h"
#include "emscripten/emscripten.h"
#include "emscripten/bind.h"
#include <stdexcept>
#include <string>
#include <vector>

using namespace OP;
using namespace emscripten;

/*
 * A DCP test is made from three arrays: the blows before each reading,
 * the readings and the depths of the user defined layers.
 */
static DCPtest *
dcptest_make(val blows, val depth, val layers)
{
	const std::vector<double> b = convertJSArrayToNumberVector<double>(blows);
	const std::vector<double> d = convertJSArrayToNumberVector<double>(depth);
	const std::vector<double> l = convertJSArrayToNumberVector<double>(layers);

	if (b.size() != d.size())
		throw std::invalid_argument(
			"There must be a number of blows for each reading!");
	return new DCPtest(static_cast<unsigned>(d.size()),b.data(),d.data(),
		static_cast<unsigned>(l.size()),l.data());
}

static double
dcptest_DSN800(const DCPtest & t)
{
	return t.DSN800();
}

static double
dcptest_B(const DCPtest & t)
{
	return t.B();
}

static double
dcptest_A(const DCPtest & t)
{
	return t.A();
}

/*
 * A layer is returned as a plain object, so that there is nothing for
 * the caller to delete.
 */
static val
dcptest_layer(const DCPtest & t, bool redefined, unsigned i)
{
	const DCPlayer l = t.layer(redefined,i);
	val o = val::object();

	o.set("top",l.top);
	o.set("bottom",l.bottom);
	o.set("mean",l.mean());
	o.set("stddev",l.stddev());
	o.set("lambda",l.lambda);
	o.set("zeta",l.zeta);
	o.set("points",l.points);
	return o;
}

/*
 * Get a member of an object, if it has one.
 */
static bool
dcptest_get(const val & o, const char * key, val & v)
{
	if (o.isUndefined() || o.isNull())
		return false;
	v = o[key];
	return !(v.isUndefined() || v.isNull());
}

/*
 * The report takes an object with any of: area, road, distance,
 * position, date, category ('A', 'B' or 'C'), base ('granular' or
 * 'cemented'), moisture ('wet', 'moist', 'optimum' or 'dry'), and
 * expectedDepth and expectedDN (arrays, for the expected pavement), and
 * traffic (the design traffic, for the check against the catalogue).
 */
struct dcptest_info {
	DCPreport info;
	std::string area, road, position, date;
	std::vector<double> md, mDN;

	explicit dcptest_info(const val & o);
};

dcptest_info::dcptest_info(const val & o)
{
	std::string s;
	val v = val::undefined();

	if (dcptest_get(o,"area",v)) {
		area = v.as<std::string>();
		info.area = area.c_str();
	}
	if (dcptest_get(o,"road",v)) {
		road = v.as<std::string>();
		info.road = road.c_str();
	}
	if (dcptest_get(o,"distance",v))
		info.distance = v.as<double>();
	if (dcptest_get(o,"position",v)) {
		position = v.as<std::string>();
		info.position = position.c_str();
	}
	if (dcptest_get(o,"date",v)) {
		date = v.as<std::string>();
		info.date = date.c_str();
	}
	if (dcptest_get(o,"category",v)) {
		s = v.as<std::string>();
		info.category = (s.empty() ? '?' : s[0]);
	}
	if (dcptest_get(o,"base",v)) {
		s = v.as<std::string>();
		switch (s.empty() ? '?' : s[0]) {
		case 'g': case 'G':
			info.basetype = DCPreport::base::granular;
			break;
		case 'c': case 'C':
			info.basetype = DCPreport::base::cemented;
			break;
		default:
			throw std::invalid_argument(
				"The base type must be granular or cemented!");
		}
	}
	if (dcptest_get(o,"moisture",v)) {
		s = v.as<std::string>();
		switch (s.empty() ? '?' : s[0]) {
		case 'w': case 'W':
			info.condition = DCPreport::moisture::wet;
			break;
		case 'm': case 'M':
			info.condition = DCPreport::moisture::moist;
			break;
		case 'o': case 'O':
			info.condition = DCPreport::moisture::optimum;
			break;
		case 'd': case 'D':
			info.condition = DCPreport::moisture::dry;
			break;
		default:
			throw std::invalid_argument(
				"The moisture must be wet, moist, optimum or dry!");
		}
	}
	if (dcptest_get(o,"expectedDepth",v)) {
		md = convertJSArrayToNumberVector<double>(v);
		if (!dcptest_get(o,"expectedDN",v))
			throw std::invalid_argument(
				"The expected pavement needs a DN for each layer!");
		mDN = convertJSArrayToNumberVector<double>(v);
		if (md.size() != mDN.size())
			throw std::invalid_argument(
				"The expected pavement needs a DN for each layer!");
		info.nm = static_cast<unsigned>(md.size());
		info.md = md.data();
		info.mDN = mDN.data();
	}
	if (dcptest_get(o,"traffic",v))
		info.traffic = v.as<double>();
}

static std::string
dcptest_html(const DCPtest & t, val o)
{
	return t.HTML(dcptest_info(o).info);
}

/*
 * The plots are 'balance' (the balance curve) and 'strength' (the layer
 * strength diagram), and take the same object as the report.
 */
static std::string
dcptest_svg(const DCPtest & t, std::string plot, val o)
{
	if (plot == "balance")
		return t.SVG(DCPplot::balance,dcptest_info(o).info);
	if (plot == "strength")
		return t.SVG(DCPplot::strength,dcptest_info(o).info);
	throw std::invalid_argument("The plot must be balance or strength!");
}

/*
 * The check against the design catalogue, as a plain object.
 */
static val
dcptest_design(const DCPtest & t, double traffic)
{
	const DCPdesign & cat = DCPdesign::find(traffic);
	val o = val::object(), a = val::array();
	bool ok = (t.DSN800() >= cat.DSN800);

	for (unsigned i = 0; i < DCPdesign::layers; i++) {
		const DCPlayer l = t.design(i);
		val r = val::object();
		r.set("top",l.top);
		r.set("bottom",l.bottom);
		r.set("mean",l.mean());
		r.set("required",cat.DN[i]);
		r.set("ok",l.mean() <= cat.DN[i]);
		ok = ok && (l.mean() <= cat.DN[i]);
		a.call<void>("push",r);
	}
	o.set("name",std::string(cat.name));
	o.set("traffic",cat.traffic);
	o.set("DSN800",cat.DSN800);
	o.set("layers",a);
	o.set("ok",ok);
	return o;
}

EMSCRIPTEN_BINDINGS(openpave) {
	class_<point2d>("point2d")
	.constructor<double,double>()
	.constructor<const point2d &>()
	.property("x",&point2d::x)
	.property("y",&point2d::y)
	;
	class_<paveload,emscripten::base<point2d>>("paveload")
	.constructor<const point2d &,double,double,double>()
	.constructor<const paveload &>()
	.property("force",&paveload::force)
	.property("pressure",&paveload::pressure)
	.property("radius",&paveload::radius)
	.property("area",&paveload::area)
	;
	class_<point3d,emscripten::base<point2d>>("point3d")
	.constructor<double,double,double>()
	.constructor<const point3d &>()
	.property("z",&point3d::z)
	;
	class_<pavepoint,emscripten::base<point3d>>("pavepoint")
	.constructor<double,double,double>()
	.constructor<double,double,double,unsigned>()
	.property("il",&pavepoint::il)
	;
	enum_<pavedata::type>("pavedata.type")
	.value("deflct",pavedata::deflct)
	.value("stress",pavedata::stress)
	.value("strain",pavedata::strain)
	;
	enum_<pavedata::direction>("pavedata.direction")
	.value("xx",pavedata::xx)
	.value("yy",pavedata::yy)
	.value("zz",pavedata::zz)
	.value("xy",pavedata::xy)
	.value("xz",pavedata::xz)
	.value("yz",pavedata::yz)
	.value("p1",pavedata::p1)
	.value("p2",pavedata::p2)
	.value("p3",pavedata::p3)
	.value("s1",pavedata::s1)
	.value("s2",pavedata::s2)
	.value("s3",pavedata::s3)
	;
	class_<pavedata,emscripten::base<pavepoint>>("pavedata")
	.function("result",&pavedata::result)
	;
	class_<LElayer>("LElayer")
	.property("bottom",&LElayer::bottom)
	.property("top",&LElayer::top)
	.property("thickness",
		select_overload<double() const>(&LElayer::thickness),
		select_overload<double(double)>(&LElayer::thickness))
	.property("emod",
		select_overload<double() const>(&LElayer::emod),
		select_overload<double(double)>(&LElayer::emod))
	.property("poissons",
		select_overload<double() const>(&LElayer::poissons),
		select_overload<double(double)>(&LElayer::poissons))
	.property("slip",
		select_overload<double() const>(&LElayer::slip),
		select_overload<double(double)>(&LElayer::slip))
	;
	enum_<LEsystem::resulttype>("LEsystem.resulttype")
	.value("all"      ,LEsystem::all)
	.value("fast"     ,LEsystem::fast)
	.value("dirty"    ,LEsystem::dirty)
	.value("odemark"  ,LEsystem::odemark)
	.value("fastnum"  ,LEsystem::fastnum)
	.value("accurate" ,LEsystem::accurate)
	.value("mask"     ,LEsystem::mask)
	.value("disp"     ,LEsystem::disp)
	.value("grad"     ,LEsystem::grad)
	.value("dispgrad" ,LEsystem::dispgrad)
	.value("fastdisp" ,LEsystem::fastdisp)
	.value("dirtydisp",LEsystem::dirtydisp)
	.value("fastgrad" ,LEsystem::fastgrad)
	.value("failure"  ,LEsystem::failure)
	;
	class_<LEsystem>("LEsystem")
	.constructor<>()
	.function("addlayer",optional_override(
			[](LEsystem& this_, double h, double e, double v, double s,
					unsigned p) -> LElayer * {
				return &(this_.addlayer(h,e,v,s,p));
			}
		),allow_raw_pointers())
	.function("addlayer",optional_override(
			[](LEsystem& this_, double h, double e, double v, double s)
					-> LElayer * {
				return &(this_.addlayer(h,e,v,s));
			}
		),allow_raw_pointers())
	.function("addlayer",optional_override(
			[](LEsystem& this_, double h, double e, double v) -> LElayer * {
				return &(this_.addlayer(h,e,v));
			}
		),allow_raw_pointers())
	.function("removelayer",&LEsystem::removelayer)
	.function("removelayers",&LEsystem::removelayers)
	.property("layers",&LEsystem::layers)
	.function("layer",optional_override(
			[](LEsystem& this_, unsigned i)
					-> LElayer * {
				return &(this_.layer(i));
			}
		),allow_raw_pointers())
	.property("defaultgroup",
		select_overload<unsigned() const>(&LEsystem::defaultgroup),
		select_overload<unsigned(unsigned)>(&LEsystem::defaultgroup))
	.property("groups",&LEsystem::groups)
	.function("addload",
		select_overload<void(const point2d &,double,double,double)>(
			&LEsystem::addload))
	.function("addload",
		select_overload<void(const paveload &)>(&LEsystem::addload))
	.function("addload",
		select_overload<void(unsigned,const point2d &,double,double,double)>(
			&LEsystem::addload))
	.function("addload",
		select_overload<void(unsigned,const paveload &)>(&LEsystem::addload))
	.function("removeload",
		select_overload<void(const unsigned)>(&LEsystem::removeload))
	.function("removeload",
		select_overload<void(const unsigned,const unsigned)>(
			&LEsystem::removeload))
	.function("removeloads",
		select_overload<void()>(&LEsystem::removeloads))
	.function("removeloads",
		select_overload<void(const unsigned)>(
			&LEsystem::removeloads))
	.function("loads",
		select_overload<unsigned() const>(&LEsystem::loads))
	.function("loads",
		select_overload<unsigned(const unsigned) const>(
			&LEsystem::loads))
	.function("addpoint",optional_override(
			[](LEsystem& this_, const point3d & z) -> void {
				this_.addpoint(z);
			}
		))
	.function("addpoint",&LEsystem::addpoint)
	.function("removepoint",optional_override(
			[](LEsystem& this_, const point3d & z) -> void {
				this_.removepoint(z);
			}
		))
	.function("removepoint",&LEsystem::removepoint)
	.function("removepoints",&LEsystem::removepoints)
	.function("results",&LEsystem::results)
	.function("result",optional_override(
			[](const LEsystem& this_, const point3d & p)
					-> const pavedata * {
				return &(this_.result(p));
			}
		),allow_raw_pointers())
	.function("result",optional_override(
			[](const LEsystem& this_, const point3d & p, const unsigned l)
					-> const pavedata * {
				return &(this_.result(p,l));
			}
		),allow_raw_pointers())
	.function("result",optional_override(
			[](const LEsystem& this_, const unsigned g, const point3d & p,
				const unsigned l) -> const pavedata * {
				return &(this_.result(g,p,l));
			}
		),allow_raw_pointers())
	.function("calc_accurate",&LEsystem::calc_accurate)
	.function("calculate",optional_override(
			[](LEsystem& this_, LEsystem::resulttype r) -> bool {
				return this_.calculate(r);
			}
		))
	.function("calculate",optional_override(
			[](LEsystem& this_) -> bool {
				return this_.calculate();
			}
		))
	.function("calc_odemark",&LEsystem::calc_odemark)
	.function("calc_fastnum",&LEsystem::calc_fastnum)
	;
	class_<defldata,emscripten::base<point3d>>("defldata")
	.constructor<const unsigned,const point3d &,const double>()
	.property("lg",&defldata::lg)
	.property("measured",&defldata::measured)
	.property("calculated",&defldata::calculated)
	;
	class_<LEbackcalc,emscripten::base<LEsystem>>("LEbackcalc")
	.constructor<>()
	.function("adddefl",
		select_overload<void(const point3d &,double)>(
			&LEbackcalc::adddefl))
	.function("adddefl",
		select_overload<void(const unsigned,const point3d &,const double)>(
			&LEbackcalc::adddefl))
	.function("adddefl",
		select_overload<void(const defldata &)>(
			&LEbackcalc::adddefl))
	.property("deflections",&LEbackcalc::deflections)
	.function("deflection",optional_override(
			[](LEbackcalc& this_, unsigned i)
					-> const defldata * {
				return &(this_.getdefl(i));
			}
		),allow_raw_pointers())
	.function("removedeflections",&LEbackcalc::removedeflections)
	.function("setup",&LEbackcalc::setup)
	.function("backcalc",&LEbackcalc::backcalc)
	;
	class_<DCPtest>("DCPtest")
	.constructor(&dcptest_make,allow_raw_pointers())
	.property("DSN800",&dcptest_DSN800)
	.property("B",&dcptest_B)
	.property("A",&dcptest_A)
	.function("layers",&DCPtest::layers)
	.function("layer",&dcptest_layer)
	.function("design",&dcptest_design)
	.function("svg",&dcptest_svg)
	.function("html",&dcptest_html)
	;
	EM_ASM(
		Module['pavedata']['type'] = Module['pavedata.type'];
		delete Module['pavedata.type'];
		Module['pavedata']['direction'] = Module['pavedata.direction'];
		delete Module['pavedata.direction'];
		Module['LEsystem']['resulttype'] = Module['LEsystem.resulttype'];
		delete Module['LEsystem.resulttype'];
	);
}
