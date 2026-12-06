/*************************************************************************

	OPENPAVE.CS - The OpenPave.org classes for C#.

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
		These classes are modelled on the C++ ones in pavement.h and
		thermal.h, but named and shaped in the way that is usual for
		C#: LESystem is LEsystem, AddLayer() is addlayer(), and the
		layers, loads, results and deflections are lists.  LESystem,
		LEBackcalc and FemThermal each hold one of the real C++
		objects, in the openpave_csharp shared library, and must be
		disposed of.  The rest are plain data.

		Layers, loads, groups and results are numbered from zero.  A
		failure in the library is thrown as an exception.

*************************************************************************/

using System;
using System.Collections;
using System.Collections.Generic;
using System.Runtime.InteropServices;
using Microsoft.Win32.SafeHandles;

namespace OpenPave
{
	/// <summary>An error from the OpenPave library.</summary>
	public class OpenPaveException : Exception
	{
		public OpenPaveException(string message) : base(message) { }
	}

	/// <summary>The library as a whole.</summary>
	public static class Library
	{
		/// <summary>The version of the library.</summary>
		public static string Version
		{
			get { return Marshal.PtrToStringAnsi(Native.opcs_version()); }
		}

		/// <summary>
		/// The last error or warning from the library on this thread.  A
		/// calculation which returns false leaves its reason here.
		/// </summary>
		public static string Message
		{
			get { return Marshal.PtrToStringAnsi(Native.opcs_message()); }
		}
	}

	/// <summary>A simple point in 2D space.</summary>
	public class Point2D
	{
		public double X { get; set; }
		public double Y { get; set; }

		public Point2D() { }
		public Point2D(double x, double y) { X = x; Y = y; }
		public Point2D(Point2D p) { X = p.X; Y = p.Y; }
		/// <summary>The distance from the origin.</summary>
		public double R { get { return Math.Sqrt(X * X + Y * Y); } }
		/// <summary>The angle from the X axis.</summary>
		public double Theta { get { return Math.Atan2(Y, X); } }
		public double Distance(Point2D p)
		{
			return Math.Sqrt((X - p.X) * (X - p.X) + (Y - p.Y) * (Y - p.Y));
		}
	}

	/// <summary>A simple point in 3D space.</summary>
	public class Point3D : Point2D
	{
		public double Z { get; set; }

		public Point3D() { }
		public Point3D(double x, double y, double z) : base(x, y) { Z = z; }
		public Point3D(Point3D p) : base(p) { Z = p.Z; }
	}

	/// <summary>A load on the pavement structure.</summary>
	public class PaveLoad : Point2D
	{
		private readonly double force;
		private readonly double radius;

		public PaveLoad() { }
		/// <summary>
		/// A circular load at a point, from any two of its force, pressure
		/// and radius, with the other as zero.
		/// </summary>
		public PaveLoad(Point2D location, double force, double pressure,
			double radius = 0.0) : base(location)
		{
			this.force = force;
			this.radius = radius;
			if (force == 0.0)
				this.force = Math.PI * radius * radius * pressure;
			else if (radius == 0.0)
				this.radius = Math.Sqrt(force / (pressure * Math.PI));
		}
		public PaveLoad(PaveLoad l) : base(l) { force = l.force; radius = l.radius; }
		public double Force { get { return force; } }
		public double Pressure
		{
			get { return radius == 0.0 ? 0.0 : force / (Math.PI * radius * radius); }
		}
		public double Radius { get { return radius; } }
		public double Area { get { return Math.PI * radius * radius; } }
	}

	/// <summary>A point in a pavement (3D and layer).</summary>
	public class PavePoint : Point3D
	{
		/// <summary>The number of the layer, or -1 for the layer at
		/// this depth.</summary>
		public int Layer { get; set; }

		public PavePoint() { Layer = -1; }
		public PavePoint(double x, double y, double z, int layer = -1)
			: base(x, y, z) { Layer = layer; }
		public PavePoint(Point3D p, int layer = -1) : base(p) { Layer = layer; }
		public PavePoint(PavePoint p) : base(p) { Layer = p.Layer; }
	}

	/// <summary>What a result is of.</summary>
	public enum Quantity { Deflection, Stress, Strain }

	/// <summary>
	/// The direction of a result: a normal or shear component, or one of
	/// the three principal values (P1 to P3) or principal shear values
	/// (S1 to S3).
	/// </summary>
	public enum Direction { XX, YY, ZZ, XY, XZ, YZ, P1, P2, P3, S1, S2, S3 }

	/// <summary>The results at an evaluation point in the pavement.</summary>
	public class PaveData : PavePoint
	{
		// The 9 by 3 table from the C++ class: the stresses (normal,
		// shear, principal and principal shear), the deflections and
		// then the strains in the same four sets.
		internal readonly double[] data = new double[27];

		internal PaveData() { }

		/// <summary>One of the results.  Deflections only have the
		/// first three directions, and are zero in the others.</summary>
		public double Result(Quantity quantity, Direction direction)
		{
			int k = (int)direction;
			if (k < 0 || k >= 12)
				throw new ArgumentOutOfRangeException("direction");
			switch (quantity) {
			case Quantity.Stress:
				return data[k];
			case Quantity.Deflection:
				return k < 3 ? data[12 + k] : 0.0;
			case Quantity.Strain:
				return data[15 + k];
			default:
				throw new ArgumentOutOfRangeException("quantity");
			}
		}
		public double Stress(Direction direction)
		{
			return Result(Quantity.Stress, direction);
		}
		public double Strain(Direction direction)
		{
			return Result(Quantity.Strain, direction);
		}
		public double Deflection(Direction direction)
		{
			return Result(Quantity.Deflection, direction);
		}
	}

	/// <summary>A measured deflection on the pavement, and what was
	/// calculated for it.</summary>
	public class DeflData : Point3D
	{
		/// <summary>The load group which it was measured under.</summary>
		public int Group { get; set; }
		public double Measured { get; set; }
		public double Calculated { get; set; }

		public DeflData() { }
		public DeflData(int group, Point3D p, double measured) : base(p)
		{
			Group = group;
			Measured = measured;
		}
		public DeflData(DeflData d) : base(d)
		{
			Group = d.Group;
			Measured = d.Measured;
			Calculated = d.Calculated;
		}
	}

	/// <summary>
	/// A linear elastic pavement layer.  This is the layer in the system
	/// which it came from, by number, so changing it changes the system,
	/// and it is a different layer once layers are added or removed above
	/// it.
	/// </summary>
	public class LELayer
	{
		private readonly LESystem owner;
		private readonly uint index;

		internal LELayer(LESystem o, uint i) { owner = o; index = i; }

		private double Get(int what)
		{
			double[] v = new double[6];
			Native.check(Native.opcs_le_getlayer(owner.handle, index, v));
			return v[what];
		}
		private void Set(uint what, double value)
		{
			Native.check(Native.opcs_le_setlayer(owner.handle, index, what, value));
		}
		/// <summary>Zero for a layer without a bottom.</summary>
		public double Thickness { get { return Get(0); } set { Set(0, value); } }
		public double Modulus { get { return Get(1); } set { Set(1, value); } }
		public double PoissonsRatio { get { return Get(2); } set { Set(2, value); } }
		/// <summary>The slip on the bottom boundary (1 is fully bonded).</summary>
		public double Slip { get { return Get(3); } set { Set(3, value); } }
		/// <summary>The depth of the top of the layer.</summary>
		public double Top { get { return Get(4); } }
		/// <summary>The depth of the bottom of the layer, or zero for
		/// a layer without one.</summary>
		public double Bottom { get { return Get(5); } }
	}

	/// <summary>How an LESystem is to be calculated.</summary>
	public enum ResultType
	{
		All       = 0x0000,
		Fast      = 0x0001,
		Dirty     = 0x0002,
		Odemark   = 0x0003,
		FastNum   = 0x0004,
		Accurate  = 0x00FF,
		Mask      = 0x00FF,
		Disp      = 0x0100,
		Grad      = 0x0200,
		DispGrad  = 0x0300,
		FastDisp  = 0x0101,
		DirtyDisp = 0x0102,
		FastGrad  = 0x0301,
		Failure   = 0xFFFF
	}

	/// <summary>A layered elastic system: layers, loads and points.</summary>
	public class LESystem : IDisposable
	{
		internal readonly Native.SystemHandle handle;

		public LESystem() : this(false) { }
		internal LESystem(bool isbackcalc)
		{
			Native.check(Native.opcs_le_new(isbackcalc ? 1 : 0, out handle));
		}
		public void Dispose()
		{
			handle.Dispose();
			GC.SuppressFinalize(this);
		}

		// A group number for the library.
		internal static uint Group(int group)
		{
			if (group < 0)
				throw new ArgumentOutOfRangeException("group", "Load group out of range!");
			return (uint)group;
		}
		// An index for the library, which will not find a negative one.
		private static uint Index(int index)
		{
			return index < 0 ? uint.MaxValue - 1 : (uint)index;
		}
		// Stands for the default load group in the library.
		private const uint dflt = uint.MaxValue;

		/// <summary>
		/// Add a layer, in front of the layer numbered position or at the
		/// bottom.  A thickness of zero is a layer without a bottom.
		/// </summary>
		public LELayer AddLayer(double thickness, double modulus,
			double poissonsRatio, double slip = 1.0, int position = -1)
		{
			uint l;
			if (position < -1)
				throw new ArgumentOutOfRangeException("position");
			Native.check(Native.opcs_le_addlayer(handle, thickness, modulus,
				poissonsRatio, slip, unchecked((uint)position), out l));
			return new LELayer(this, l);
		}
		public void RemoveLayer(int layer)
		{
			Native.check(Native.opcs_le_removelayer(handle, Index(layer)));
		}
		public void RemoveLayers()
		{
			Native.check(Native.opcs_le_removelayers(handle));
		}
		/// <summary>The layers, from the top down.</summary>
		public IReadOnlyList<LELayer> Layers
		{
			get
			{
				return new View<LELayer>(() => {
					uint n;
					Native.check(Native.opcs_le_layers(handle, out n));
					return (int)n;
				}, i => new LELayer(this, (uint)i));
			}
		}

		/// <summary>The load group used when none is given.</summary>
		public int DefaultGroup
		{
			get
			{
				uint g;
				Native.check(Native.opcs_le_getdefaultgroup(handle, out g));
				return (int)g;
			}
			set { Native.check(Native.opcs_le_setdefaultgroup(handle, Group(value))); }
		}
		/// <summary>The number of load groups.</summary>
		public int GroupCount
		{
			get
			{
				uint n;
				Native.check(Native.opcs_le_groups(handle, out n));
				return (int)n;
			}
		}
		/// <summary>Add a circular load, from any two of its force,
		/// pressure and radius, with the other as zero.</summary>
		public void AddLoad(Point2D location, double force, double pressure,
			double radius = 0)
		{
			Native.check(Native.opcs_le_addload(handle, dflt, location.X,
				location.Y, force, pressure, radius));
		}
		public void AddLoad(PaveLoad load)
		{
			Native.check(Native.opcs_le_addload(handle, dflt, load.X, load.Y,
				load.Force, 0.0, load.Radius));
		}
		public void AddLoad(int group, Point2D location, double force,
			double pressure, double radius = 0)
		{
			Native.check(Native.opcs_le_addload(handle, Group(group), location.X,
				location.Y, force, pressure, radius));
		}
		public void AddLoad(int group, PaveLoad load)
		{
			Native.check(Native.opcs_le_addload(handle, Group(group), load.X,
				load.Y, load.Force, 0.0, load.Radius));
		}
		public void RemoveLoad(int index)
		{
			Native.check(Native.opcs_le_removeload(handle, dflt, Index(index)));
		}
		public void RemoveLoad(int group, int index)
		{
			Native.check(Native.opcs_le_removeload(handle, Group(group),
				Index(index)));
		}
		/// <summary>Remove all of the loads in the default group.</summary>
		public void RemoveLoads()
		{
			Native.check(Native.opcs_le_removeloads(handle, dflt));
		}
		public void RemoveLoads(int group)
		{
			Native.check(Native.opcs_le_removeloads(handle, Group(group)));
		}
		private IReadOnlyList<PaveLoad> LoadView(uint g)
		{
			return new View<PaveLoad>(() => {
				uint n;
				Native.check(Native.opcs_le_loads(handle, g, out n));
				return (int)n;
			}, i => {
				double[] v = new double[4];
				Native.check(Native.opcs_le_getload(handle, g, (uint)i, v));
				return new PaveLoad(new Point2D(v[0], v[1]), v[2], 0.0, v[3]);
			});
		}
		/// <summary>The loads in the default group.</summary>
		public IReadOnlyList<PaveLoad> Loads { get { return LoadView(dflt); } }
		/// <summary>The loads in a group.</summary>
		public IReadOnlyList<PaveLoad> GetLoads(int group)
		{
			uint n;
			// Find out now if there is no such group.
			Native.check(Native.opcs_le_loads(handle, Group(group), out n));
			return LoadView((uint)group);
		}

		/// <summary>Add a point to get results at, in the given layer
		/// or in the layer at its depth.</summary>
		public void AddPoint(Point3D p, int layer = -1)
		{
			Native.check(Native.opcs_le_addpoint(handle, p.X, p.Y, p.Z, Layer(layer)));
		}
		public void AddPoint(PavePoint p)
		{
			AddPoint(p, p.Layer);
		}
		/// <summary>Add a point at every combination of these.</summary>
		public void AddGrid(double[] x, double[] y, double[] z)
		{
			Native.check(Native.opcs_le_addgrid(handle, (uint)x.Length, x,
				(uint)y.Length, y, (uint)z.Length, z));
		}
		public void RemovePoint(Point3D p, int layer = -1)
		{
			Native.check(Native.opcs_le_removepoint(handle, p.X, p.Y, p.Z, Layer(layer)));
		}
		public void RemovePoint(PavePoint p)
		{
			RemovePoint(p, p.Layer);
		}
		public void RemovePoints()
		{
			Native.check(Native.opcs_le_removepoints(handle));
		}
		// A layer number for the library, where UINT_MAX is automatic.
		private static uint Layer(int layer)
		{
			if (layer < -1)
				throw new ArgumentOutOfRangeException("layer");
			return unchecked((uint)layer);
		}

		private PaveData ResultAt(uint g, int i)
		{
			PaveData d = new PaveData();
			double[] p = new double[3];
			uint il;
			Native.check(Native.opcs_le_result(handle, g, (uint)i, p, out il,
				d.data));
			d.X = p[0];
			d.Y = p[1];
			d.Z = p[2];
			d.Layer = unchecked((int)il);
			return d;
		}
		private IReadOnlyList<PaveData> ResultView(uint g)
		{
			return new View<PaveData>(() => {
				uint n;
				Native.check(Native.opcs_le_results(handle, out n));
				return (int)n;
			}, i => ResultAt(g, i));
		}
		/// <summary>
		/// The results for the default group, one for each point.  There
		/// are none until there has been a calculation, or once anything
		/// has changed since.  The results are copies.
		/// </summary>
		public IReadOnlyList<PaveData> Results { get { return ResultView(dflt); } }
		/// <summary>The results for a load group.</summary>
		public IReadOnlyList<PaveData> GetResults(int group)
		{
			if (group >= GroupCount)
				throw new ArgumentOutOfRangeException("group", "Load group out of range!");
			return ResultView(Group(group));
		}
		/// <summary>The number of the result at a point, or -1 if it
		/// is not one of the points.</summary>
		public int ResultIndex(Point3D p, int layer = -1)
		{
			uint i;
			Native.check(Native.opcs_le_resultpoint(handle, p.X, p.Y, p.Z,
				Layer(layer), out i));
			return unchecked((int)i);
		}
		public int ResultIndex(PavePoint p)
		{
			return ResultIndex(p, p.Layer);
		}
		/// <summary>The result at a point, for the default group.</summary>
		public PaveData Result(Point3D p, int layer = -1)
		{
			int i = ResultIndex(p, layer);
			if (i < 0)
				throw new ArgumentException("Invalid result point!", "p");
			return ResultAt(dflt, i);
		}
		public PaveData Result(PavePoint p)
		{
			return Result(p, p.Layer);
		}
		/// <summary>The result at a point, for a load group.</summary>
		public PaveData Result(int group, Point3D p, int layer = -1)
		{
			uint g = Group(group);
			int i = ResultIndex(p, layer);
			if (i < 0)
				throw new ArgumentException("Invalid result point!", "p");
			return ResultAt(g, i);
		}
		public PaveData Result(int group, PavePoint p)
		{
			return Result(group, p, p.Layer);
		}

		private bool Calc(uint which, ResultType type)
		{
			int ok;
			Native.check(Native.opcs_le_calculate(handle, which, (uint)type, out ok));
			return ok != 0;
		}
		/// <summary>Calculate the results at all of the points.  If
		/// this returns false then Library.Message has the reason.
		/// Accurate, Odemark and FastNum are the same as the three
		/// functions below.</summary>
		public bool Calculate(ResultType type = ResultType.All)
		{
			return Calc(0, type);
		}
		/// <summary>Calculate with the slow but accurate method.</summary>
		public bool CalculateAccurate() { return Calc(1, ResultType.Accurate); }
		/// <summary>Calculate with Odemark's method of equivalent
		/// thicknesses.</summary>
		public bool CalculateOdemark() { return Calc(2, ResultType.Odemark); }
		/// <summary>Calculate with the fast numerical method.</summary>
		public bool CalculateFastNumeric() { return Calc(3, ResultType.FastNum); }
	}

	/// <summary>A layered elastic backcalculation.</summary>
	public class LEBackcalc : LESystem
	{
		public LEBackcalc() : base(true) { }

		/// <summary>Add a measured deflection, under the default load
		/// group.</summary>
		public void AddDeflection(Point3D p, double measured)
		{
			Native.check(Native.opcs_bc_adddefl(handle, uint.MaxValue, p.X, p.Y,
				p.Z, measured));
		}
		public void AddDeflection(int group, Point3D p, double measured)
		{
			Native.check(Native.opcs_bc_adddefl(handle, Group(group), p.X, p.Y,
				p.Z, measured));
		}
		public void AddDeflection(DeflData d)
		{
			AddDeflection(d.Group, d, d.Measured);
		}
		/// <summary>The measured deflections, with what was calculated
		/// for them by the last back-calculation.  These are copies.</summary>
		public IReadOnlyList<DeflData> Deflections
		{
			get
			{
				return new View<DeflData>(() => {
					uint n;
					Native.check(Native.opcs_bc_deflections(handle, out n));
					return (int)n;
				}, i => {
					double[] v = new double[5];
					uint g;
					Native.check(Native.opcs_bc_getdefl(handle, (uint)i, v, out g));
					DeflData d = new DeflData((int)g, new Point3D(v[0], v[1], v[2]), v[3]);
					d.Calculated = v[4];
					return d;
				});
			}
		}
		public void RemoveDeflections()
		{
			Native.check(Native.opcs_bc_removedeflections(handle));
		}
		/// <summary>Set the precision and noise of the deflections,
		/// the tolerance to converge to, and the most steps to take.</summary>
		public void Setup(double precision, double noise, double tolerance,
			int maxSteps)
		{
			if (maxSteps < 0)
				throw new ArgumentOutOfRangeException("maxSteps");
			Native.check(Native.opcs_bc_setup(handle, precision, noise, tolerance,
				(uint)maxSteps));
		}
		/// <summary>
		/// Find the layer moduli which best match the deflections,
		/// starting from the moduli which the layers have.  Returns true
		/// if it converged; the layers have the best moduli that were
		/// found either way.
		/// </summary>
		public bool Backcalculate()
		{
			int ok;
			Native.check(Native.opcs_bc_backcalc(handle, out ok));
			return ok != 0;
		}
	}

	/// <summary>A one dimensional finite element model of heat flow
	/// down through the layers.</summary>
	public class FemThermal : IDisposable
	{
		private readonly Native.ThermalHandle handle;

		/// <summary>
		/// The thickness and diffusivity of each layer, the depth and
		/// starting temperature of each node, the time step, and the
		/// number of bands (1, 2 or 4, which is the size of the elements).
		/// </summary>
		public FemThermal(double[] thickness, double[] diffusivity,
			double[] nodeDepth, double[] nodeTemperature, double timeStep = 1,
			int bands = 1)
		{
			if (diffusivity.Length != thickness.Length)
				throw new ArgumentException(
					"There must be a diffusivity for each layer.", "diffusivity");
			if (nodeTemperature.Length != nodeDepth.Length)
				throw new ArgumentException(
					"There must be a temperature for each node.", "nodeTemperature");
			Native.check(Native.opcs_ht_new((uint)thickness.Length, thickness,
				diffusivity, (uint)nodeDepth.Length, nodeDepth, nodeTemperature,
				timeStep, unchecked((uint)bands), out handle));
		}
		public void Dispose()
		{
			handle.Dispose();
			GC.SuppressFinalize(this);
		}
		/// <summary>Move on one time step, to the given temperatures
		/// at the top and bottom.</summary>
		public void Step(double top, double bottom)
		{
			Native.check(Native.opcs_ht_step(handle, top, bottom));
		}
		/// <summary>The temperatures at these depths.</summary>
		public double[] Interpolate(double[] depths)
		{
			double[] temperatures = new double[depths.Length];
			Native.check(Native.opcs_ht_interpolate(handle, (uint)depths.Length,
				depths, temperatures));
			return temperatures;
		}
	}

	/// <summary>A list of things which are kept in a C++ object.</summary>
	internal sealed class View<T> : IReadOnlyList<T>
	{
		private readonly Func<int> count;
		private readonly Func<int, T> item;

		internal View(Func<int> c, Func<int, T> i) { count = c; item = i; }
		public int Count { get { return count(); } }
		public T this[int index]
		{
			get
			{
				if (index < 0 || index >= count())
					throw new ArgumentOutOfRangeException("index");
				return item(index);
			}
		}
		public IEnumerator<T> GetEnumerator()
		{
			int n = count();
			for (int i = 0; i < n; i++)
				yield return item(i);
		}
		IEnumerator IEnumerable.GetEnumerator() { return GetEnumerator(); }
	}

	/// <summary>The functions in the openpave_csharp shared library.</summary>
	internal static class Native
	{
		private const string lib = "openpave_csharp";
		private const CallingConvention cc = CallingConvention.Cdecl;

		internal sealed class SystemHandle : SafeHandleZeroOrMinusOneIsInvalid
		{
			private SystemHandle() : base(true) { }
			protected override bool ReleaseHandle()
			{
				opcs_le_delete(handle);
				return true;
			}
		}
		internal sealed class ThermalHandle : SafeHandleZeroOrMinusOneIsInvalid
		{
			private ThermalHandle() : base(true) { }
			protected override bool ReleaseHandle()
			{
				opcs_ht_delete(handle);
				return true;
			}
		}

		// Throw the exception for a return value.
		internal static void check(int rv)
		{
			if (rv == 0)
				return;
			string msg = Marshal.PtrToStringAnsi(opcs_message());
			switch (rv) {
			case 2:
				throw new ArgumentOutOfRangeException(null, msg);
			case 3:
				throw new ArgumentException(msg);
			case 4:
				throw new OutOfMemoryException(msg);
			default:
				throw new OpenPaveException(msg);
			}
		}

		[DllImport(lib, CallingConvention = cc)]
		internal static extern IntPtr opcs_version();
		[DllImport(lib, CallingConvention = cc)]
		internal static extern IntPtr opcs_message();

		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_le_new(int isbackcalc, out SystemHandle s);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern void opcs_le_delete(IntPtr s);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_le_addlayer(SystemHandle s, double h,
			double e, double v, double f, uint p, out uint l);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_le_removelayer(SystemHandle s, uint l);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_le_removelayers(SystemHandle s);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_le_layers(SystemHandle s, out uint n);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_le_getlayer(SystemHandle s, uint l,
			[Out] double[] v);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_le_setlayer(SystemHandle s, uint l,
			uint what, double value);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_le_getdefaultgroup(SystemHandle s, out uint g);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_le_setdefaultgroup(SystemHandle s, uint g);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_le_groups(SystemHandle s, out uint n);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_le_addload(SystemHandle s, uint g,
			double x, double y, double f, double p, double r);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_le_removeload(SystemHandle s, uint g, uint i);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_le_removeloads(SystemHandle s, uint g);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_le_loads(SystemHandle s, uint g, out uint n);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_le_getload(SystemHandle s, uint g, uint i,
			[Out] double[] v);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_le_addpoint(SystemHandle s, double x,
			double y, double z, uint l);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_le_addgrid(SystemHandle s, uint nx,
			double[] xp, uint ny, double[] yp, uint nz, double[] zp);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_le_removepoint(SystemHandle s, double x,
			double y, double z, uint l);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_le_removepoints(SystemHandle s);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_le_results(SystemHandle s, out uint n);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_le_resultpoint(SystemHandle s, double x,
			double y, double z, uint l, out uint i);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_le_result(SystemHandle s, uint g, uint i,
			[Out] double[] point, out uint il, [Out] double[] data);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_le_calculate(SystemHandle s, uint which,
			uint type, out int ok);

		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_bc_adddefl(SystemHandle s, uint g,
			double x, double y, double z, double d);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_bc_deflections(SystemHandle s, out uint n);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_bc_getdefl(SystemHandle s, uint i,
			[Out] double[] v, out uint g);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_bc_removedeflections(SystemHandle s);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_bc_setup(SystemHandle s, double p,
			double n, double t, uint m);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_bc_backcalc(SystemHandle s, out int ok);

		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_ht_new(uint nl, double[] lh, double[] ld,
			uint n, double[] nd, double[] nt, double dt, uint w,
			out ThermalHandle t);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern void opcs_ht_delete(IntPtr t);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_ht_step(ThermalHandle t, double tt, double tb);
		[DllImport(lib, CallingConvention = cc)]
		internal static extern int opcs_ht_interpolate(ThermalHandle t, uint np,
			double[] pd, [Out] double[] pt);
	}
}
