/*************************************************************************

	LIBOP.H - DLL wrapper for OpenPave classes.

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

	Purpose:
		LIBOP consists of various thin C wrappers around the OpenPave
		classes, which allow them to be used in from C, C++ or Visual
		Basic, or any other language for that matter.

	History:
		2007/06/07 - Created by Jeremy Lea <reg@openpave.org>

*************************************************************************/

#ifndef __LIBOP_H
#define __LIBOP_H

BEGIN_C_DECLS

/*
 * OP_LE_Calc - Layered elastic calculation with circular loads.
 *
 * Res will hold 27 values on return
 *   1- 6: sxx, syy, szz, sxy, sxz, syz
 *   7-12: sp1, sp2, sp3, ss1, ss2, ss3
 *  13-15: dxx, dyy, dzz
 *  16-21: exx, eyy, ezz, exy, exz, eyz
 *  22-27: ep1, ep2, ep3, es1, es2, es3
 *
 * For Visual Basic (in 64 bit Office) use:
Declare PtrSafe Function OP_LE_Calc Lib "libop.dll" (ByVal flags As Long, _
	ByVal nl As Long, h As Double, E As Double, v As Double, f As Double, _
	ByVal na As Long, Ax As Double, Ay As Double, Al As Double, Ap As Double, Ar As Double, _
	ByVal np As Long, Px As Double, Py As Double, Pz As Double, Pl As Long, Res As Double) _
  As Long
 * and pass the first element of each array.  In 32 bit Office the name
 * needs Alias "_OP_LE_Calc@72".  See excel/Module1.bas for a working
 * example.
 *
 * Note: VB uses Fortan array storage (cols first) so the results are Res(1,i).
 */
int OP_EXPORT
OP_LE_Calc(
	const unsigned flags,           // Flags to choose method
	const unsigned nl,              // Number of layers
	const double * h,               // Layer thickness (0 for semi-inf)
	const double * E,               // Elastic modulus
	const double * v,               // Poisson's ratio
	const double * f,               // Friction (0.0 to 1.0)
	const unsigned na,              // Number of loads
	const double * ax,              // Center X location
	const double * ay,              // Center Y location
	const double * al,              // Load (0 for auto)
	const double * ap,              // Pressure (0 for auto)
	const double * ar,              // Radius (0 for auto)
	const unsigned np,              // Number of evaluation points
	const double * px,              // Point X
	const double * py,              // Point Y
	const double * pz,              // Point Z
	const unsigned * pl,            // Point layer (0 for auto)
	double (* res)[27]              // Results
) noexcept;

int OP_EXPORT
OP_LE_Calc_CalME(
	const unsigned flags,           // Flags to choose method
	const unsigned nl,              // Number of layers
	const double * h,               // Layer thickness (0 for semi-inf)
	const double * E,               // Elastic modulus
	const double * v,               // Poisson's ratio
	const double * f,               // Friction (0.0 to 1.0)
	const unsigned na,              // Number of loads
	const double * ax,              // Center X location
	const double * ay,              // Center Y location
	const double * ap,              // Pressure
	const double * ar,              // Radius
	const unsigned np,              // Number of evaluation points
	const double * px,              // Point X
	const double * py,              // Point Y
	const double * pz,              // Point Z
	const unsigned * pl,            // Point layer (0 for auto)
	double * res                    // Results
) noexcept;

long OP_EXPORT
OP_LE_Create() noexcept;

int OP_EXPORT
OP_LE_AddLayer(const long token, const double h, const double E,
	const double v, const double f) noexcept;

int OP_EXPORT
OP_LE_InsertLayer(const long token, const unsigned p, const double h,
	const double E, const double v, const double f) noexcept;

int OP_EXPORT
OP_LE_RemoveLayer(const long token, const unsigned p) noexcept;

int OP_EXPORT
OP_LE_RemoveLayers(const long token) noexcept;

int OP_EXPORT
OP_LE_AddLoad(const long token, const double ax, const double ay,
	const double al, const double ap, const double ar) noexcept;

int OP_EXPORT
OP_LE_RemoveLoad(const long token, const unsigned l) noexcept;

int OP_EXPORT
OP_LE_RemoveLoads(const long token) noexcept;

int OP_EXPORT
OP_LE_AddGroupLoad(const long token, const unsigned g, const double ax,
	const double ay, const double al, const double ap, const double ar) noexcept;

int OP_EXPORT
OP_LE_RemoveGroupLoad(const long token, const unsigned g, const unsigned l) noexcept;

int OP_EXPORT
OP_LE_RemoveGroup(const long token, const unsigned g) noexcept;

int OP_EXPORT
OP_LE_RemoveAllLoadGroups(const long token) noexcept;

int OP_EXPORT
OP_LE_AddPoint(const long token, const double px, const double py,
	const double pz, const unsigned pl) noexcept;

int OP_EXPORT
OP_LE_RemovePoint(const long token, const double px, const double py,
	const double pz, const unsigned pl) noexcept;

int OP_EXPORT
OP_LE_RemovePoints(const long token) noexcept;

int OP_EXPORT
OP_LE_Calculate(const long token, const unsigned flags) noexcept;

/*
 * The number of load groups, and the number of result points available
 * after a calculation (the size needed for OP_LE_Results).  These return
 * -1 for a bad token.
 */
int OP_EXPORT
OP_LE_NumGroups(const long token) noexcept;

int OP_EXPORT
OP_LE_NumResults(const long token) noexcept;

int OP_EXPORT
OP_LE_Result(const long token, const unsigned i, double res[27]) noexcept;

int OP_EXPORT
OP_LE_Results(const long token, double (*res)[27]) noexcept;

int OP_EXPORT
OP_LE_GroupResult(const long token, const unsigned g, const unsigned i,
	double res[27]) noexcept;

int OP_EXPORT
OP_LE_GroupResults(const long token, const unsigned g, double (* res)[27]) noexcept;

int OP_EXPORT
OP_LE_Reset(const long token) noexcept;

/*
 * Unlike the other functions, this returns 1 if the backcalculation
 * converged and 0 if it did not (E has the best moduli that were found
 * either way), or -1 if it failed, which leaves E alone.
 */
int OP_EXPORT
OP_LE_BackCalc(
	const double p,                 // Precision (typically 1e-4 mm)
	const double n,                 // Noise (typically 5e-4 mm)
	const double t,                 // Tolerance (typically < 1e-12)
	const unsigned m,               // Maximum iterations (typically 12)
	const unsigned nl,              // Number of layers
	const double * h,               // Layer thickness (0 for semi-inf)
	double * E,                     // Elastic modulus
	const double * v,               // Poisson's ratio
	const double * f,               // Friction (0.0 to 1.0)
	const unsigned na,              // Number of loads
	const double * ax,              // Center X location
	const double * ay,              // Center Y location
	const double * al,              // Load (0 for auto)
	const double * ap,              // Pressure (0 for auto)
	const double * ar,              // Radius (0 for auto)
	const unsigned np,              // Number of evaluation points
	const unsigned nd,              // Number of drops
	const double * px,              // Point X
	const double * py,              // Point Y
	const double * dz               // Deflections
) noexcept;

/*
 * Returns a token for the new system (which is never zero), or zero if
 * it failed.
 */
long OP_EXPORT
OP_HT_Init(const unsigned nl, const double * h, const double * D,
	       const unsigned nn, const double * nd, const double * nt,
	       const unsigned nw, const double dt) noexcept;

int OP_EXPORT
OP_HT_Step(const long token, const unsigned nt,
	       const double * tt, const double tb) noexcept;

int OP_EXPORT
OP_HT_Interpolate(const long token, const unsigned np, const double * pd,
	              double * pt) noexcept;

int OP_EXPORT
OP_HT_Reset(const long token) noexcept;

/*
 * OP_DCP_Calc - Analyse a dynamic cone penetrometer test.
 *
 * The test is np readings of the penetration (mm), with the number of
 * blows before each.  The first is the reading before any blows, so its
 * number of blows is ignored.  A negative number of blows means that the
 * DCP was stopped and the material down to that reading was removed, and
 * gives the penetration rate (DN, in mm/blow) to assume for it.  If the
 * test stops before 800 mm then the last DN is extended.
 *
 * The user defined layers are given by the depth of the bottom of each layer
 * (mm).  There can be up to six, and the last must be 800.
 *
 * Res will hold 3 values on return: DSN800 (the number of blows to reach
 * 800 mm), the balance number B and the area A between the test and the
 * standard pavement balance curve for B.
 *
 * Def and redef must both have room for nl layers, each with 6 values:
 *   1-2: depth of the top and bottom of the layer (mm)
 *   3-4: mean and standard deviation of DN
 *   5-6: mean and standard deviation of log10(DN)
 * Def has the user defined layers, and redef the layers redefined from the
 * test statistically, which will be nl layers or fewer.
 *
 * Unlike the other functions, this returns the number of redefined
 * layers, or -1 if it failed.
 *
 * For Visual Basic (in 64 bit Office) use:
Declare PtrSafe Function OP_DCP_Calc Lib "libop.dll" (ByVal np As Long, _
	Blows As Double, Depth As Double, ByVal nl As Long, Layers As Double, _
	Res As Double, Def As Double, Redef As Double) As Long
 * and pass the first element of each array.  In 32 bit Office the name
 * needs Alias "_OP_DCP_Calc@32".
 */
int OP_EXPORT
OP_DCP_Calc(
	const unsigned np,              // Number of readings
	const double * blows,           // Blows before each reading
	const double * depth,           // Readings (mm)
	const unsigned nl,              // Number of user defined layers
	const double * layers,          // Depth of the bottom of each layer
	double res[3],                  // DSN800, B and A
	double (* def)[6],              // The user defined layers
	double (* redef)[6]             // The redefined layers
) noexcept;

/*
 * OP_DCP_Design - Check a dynamic cone penetrometer test against the
 * DCP-DN design catalogue for low volume roads.
 *
 * The test is the same as for OP_DCP_Calc, and should be for the moisture
 * which is expected in service.  The traffic is the design traffic in
 * millions of standard axles, which can be up to 1.
 *
 * Res will hold 2 values on return: DSN800 for the test, and the lowest
 * which the catalogue allows.
 *
 * Lay must have room for the 5 layers of the catalogue, each with 4
 * values:
 *   1-2: depth of the top and bottom of the layer (mm)
 *     3: mean DN of the test in the layer
 *     4: the highest DN which the catalogue allows
 *
 * Unlike the other functions, this returns the number of these checks
 * which the test does not meet (so 0 means that the pavement is strong
 * enough), or -1 if it failed.
 *
 * For Visual Basic (in 64 bit Office) use:
Declare PtrSafe Function OP_DCP_Design Lib "libop.dll" (ByVal np As Long, _
	Blows As Double, Depth As Double, ByVal Traffic As Double, _
	Res As Double, Lay As Double) As Long
 * and pass the first element of each array.  In 32 bit Office the name
 * needs Alias "_OP_DCP_Design@28".
 */
int OP_EXPORT
OP_DCP_Design(
	const unsigned np,              // Number of readings
	const double * blows,           // Blows before each reading
	const double * depth,           // Readings (mm)
	const double traffic,           // Design traffic (million SAs)
	double res[2],                  // DSN800, and what is needed
	double (* lay)[4]               // The layers of the catalogue
) noexcept;

/*
 * OP_DCP_SVG - Draw one of the plots of a dynamic cone penetrometer test,
 * as an SVG image.
 *
 * The test and the user defined layers are the same as for OP_DCP_Calc.
 * The plots are the balance curve (blows and percentage of DSN800 with
 * depth) and the layer strength diagram (DN with depth).  The expected
 * pavement is drawn on the layer strength diagram, unless nm is zero.
 * If the design traffic is not zero then what the design catalogue needs
 * is drawn in place of that.
 *
 * This returns the length of the image (not counting the terminating
 * null), or -1 if it failed.  At most len characters, including the
 * null, are written to buf, so call it with len as zero to find the
 * size that is needed.
 */
int OP_EXPORT
OP_DCP_SVG(
	const unsigned np,              // Number of readings
	const double * blows,           // Blows before each reading
	const double * depth,           // Readings (mm)
	const unsigned nl,              // Number of user defined layers
	const double * layers,          // Depth of the bottom of each layer
	const unsigned plot,            // 0 = balance curve, 1 = layer strength
	const unsigned nm,              // Number of expected layers
	const double * md,              // Depth of the bottom of each
	const double * mDN,             // Expected DN in each
	const double traffic,           // Design traffic (million SAs), or 0
	char * buf,                     // Where to put the image
	const unsigned len              // The size of buf
) noexcept;

/*
 * OP_DCP_HTML - Write a report on a dynamic cone penetrometer test, as an
 * HTML page.
 *
 * This has a summary of the test, tables of the user defined and
 * redefined layers, and both of the plots.  The test and the user defined
 * layers are the same as for OP_DCP_Calc, and the expected pavement and
 * design traffic are the same as for OP_DCP_SVG.  If the design traffic
 * is not zero then the check against the design catalogue is added.  The
 * rest is only used to label the report, except that the category sets
 * the range shown in the layer tables.  The strings can be NULL.
 *
 * This returns the length of the page in the same way as OP_DCP_SVG.
 */
int OP_EXPORT
OP_DCP_HTML(
	const unsigned np,              // Number of readings
	const double * blows,           // Blows before each reading
	const double * depth,           // Readings (mm)
	const unsigned nl,              // Number of user defined layers
	const double * layers,          // Depth of the bottom of each layer
	const char * area,              // Where the road is
	const char * road,              // The road name or number
	const double distance,          // Distance along the road (km)
	const char * position,          // Position across the road
	const char * date,              // When it was tested
	const unsigned category,        // Road category (0 = A, 1 = B, 2 = C)
	const unsigned base,            // 0 = granular, 1 = cemented
	const unsigned moisture,        // 0 = wet, 1 = moist, 2 = optimum, 3 = dry
	const unsigned nm,              // Number of expected layers
	const double * md,              // Depth of the bottom of each
	const double * mDN,             // Expected DN in each
	const double traffic,           // Design traffic (million SAs), or 0
	char * buf,                     // Where to put the page
	const unsigned len              // The size of buf
) noexcept;

END_C_DECLS

#endif // LIBOP_H
