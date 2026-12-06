// Test for the C# classes.  Run by "meson test", or by hand once it and
// OpenPave.cs have been compiled, with the openpave_csharp library beside
// the program.
using System;
using System.Linq;
using System.Threading;
using OpenPave;

static class Test
{
	static void check(bool ok, string what)
	{
		if (!ok)
			throw new Exception("failed: " + what);
	}
	static void close(double a, double b, double tol, string what)
	{
		check(Math.Abs(a - b) <= tol * Math.Max(1, Math.Abs(b)),
			what + ": " + a + " should be " + b);
	}
	static void raises<E>(string match, Action f, string what) where E : Exception
	{
		try {
			f();
		} catch (E e) {
			check(e.Message.Contains(match),
				what + ": \"" + e.Message + "\" lacks \"" + match + "\"");
			return;
		}
		throw new Exception("failed: " + what + " did not throw");
	}

	// A three layer system with one load.
	static readonly double[] h = { 100, 200, 0 };
	static readonly double[] E = { 3000, 300, 100 };
	static readonly double[] v = { 0.35, 0.35, 0.35 };

	static void build(LESystem s)
	{
		for (int i = 0; i < h.Length; i++)
			s.AddLayer(h[i], E[i], v[i]);
		s.AddLoad(new Point2D(0, 0), 40e3, 0.7);
	}

	static void layered()
	{
		double[] pz = { 0, 100, 300 };
		const Direction zz = Direction.ZZ;

		using (LESystem s = new LESystem()) {
			check(s.Layers.Count == 0 && s.GroupCount == 0 && s.Loads.Count == 0,
				"empty system");
			build(s);
			check(s.Layers.Count == 3 && s.GroupCount == 1 && s.Loads.Count == 1,
				"counts");

			// Layers are the ones in the system.
			LELayer top = s.Layers[0];
			check(top.Thickness == 100 && top.Modulus == 3000
				&& top.PoissonsRatio == 0.35 && top.Slip == 1, "layer properties");
			check(top.Top == 0 && top.Bottom == 100, "layer depths");
			check(s.Layers[1].Top == 100 && s.Layers[1].Bottom == 300, "second layer");
			check(s.Layers[2].Bottom == 0, "the last layer has no bottom");
			check(s.Layers.Sum(l => l.Thickness) == 300, "layers as a list");
			raises<ArgumentOutOfRangeException>("",
				() => { LELayer l = s.Layers[3]; }, "Layers[3]");
			raises<ArgumentOutOfRangeException>("",
				() => { LELayer l = s.Layers[-1]; }, "Layers[-1]");

			// The load works out its radius.
			PaveLoad load = s.Loads[0];
			close(load.Force, 40e3, 1e-12, "load force");
			close(load.Pressure, 0.7, 1e-12, "load pressure");
			close(load.Radius, Math.Sqrt(40e3 / (0.7 * Math.PI)), 1e-12, "load radius");
			close(load.Area, 40e3 / 0.7, 1e-12, "load area");
			raises<ArgumentOutOfRangeException>("",
				() => { PaveLoad l = s.Loads[1]; }, "Loads[1]");

			foreach (double z in pz)
				s.AddPoint(new Point3D(0, 0, z));
			check(s.Results.Count == 0, "no results yet");
			raises<OpenPaveException>("No results",
				() => s.Result(new Point3D(0, 0, 0)), "result before calculating");
			check(s.Calculate(), "calculate");
			check(s.Results.Count == 3, "three results");

			// The vertical stress at the surface under the load is the
			// pressure (compression is negative), and the surface moves down.
			PaveData d0 = s.Result(new Point3D(0, 0, 0));
			close(d0.Stress(zz), -0.7, 1e-6, "surface vertical stress");
			check(d0.Deflection(zz) > 0, "surface deflection");
			check(d0.X == 0 && d0.Y == 0 && d0.Z == 0 && d0.Layer == 0, "result point");
			check(d0.Deflection(Direction.P1) == 0, "no principal deflections");
			check(d0.Result(Quantity.Stress, zz) == d0.Stress(zz)
				&& d0.Result(Quantity.Strain, zz) == d0.Strain(zz)
				&& d0.Result(Quantity.Deflection, zz) == d0.Deflection(zz),
				"results by quantity");
			// Stress and deflection die away with depth.
			PaveData d2 = s.Result(new Point3D(0, 0, 300));
			check(Math.Abs(d2.Stress(zz)) < Math.Abs(d0.Stress(zz)), "stress dies away");
			check(d2.Deflection(zz) < d0.Deflection(zz), "deflection dies away");
			check(d2.Layer == 1 || d2.Layer == 2, "layer of the deep point");
			foreach (Quantity q in Enum.GetValues(typeof(Quantity))) {
				foreach (Direction d in Enum.GetValues(typeof(Direction))) {
					double x = d2.Result(q, d);
					check(!double.IsNaN(x) && !double.IsInfinity(x), "finite results");
				}
			}
			// Results by number and by point are the same.
			int i = s.ResultIndex(new Point3D(0, 0, 100));
			check(i >= 0 && i < 3, "ResultIndex");
			check(s.Results[i].Stress(zz)
				== s.Result(new Point3D(0, 0, 100)).Stress(zz), "by number");
			check(s.ResultIndex(new Point3D(1, 2, 3)) == -1, "no such point");
			raises<ArgumentException>("Invalid result point",
				() => s.Result(new Point3D(1, 2, 3)), "result at a missing point");
			raises<ArgumentOutOfRangeException>("",
				() => { PaveData d = s.Results[3]; }, "Results[3]");
			check(s.Results.Count(d => d.Deflection(zz) > 0) == 3, "results as a list");

			// The principal stresses are in order, and for a point on the
			// axis of the load the vertical stress is one of them.
			double p1 = d2.Stress(Direction.P1);
			double p3 = d2.Stress(Direction.P3);
			check(p1 <= d2.Stress(Direction.P2) && d2.Stress(Direction.P2) <= p3,
				"principal order");
			close(p1, d2.Stress(zz), 1e-9, "principal stress on the axis");

			// The other ways to calculate give much the same answer.
			double dz = d0.Deflection(zz);
			check(s.CalculateAccurate(), "CalculateAccurate");
			close(s.Results[0].Deflection(zz), dz, 1e-3, "accurate deflection");
			check(s.Calculate(ResultType.FastDisp), "fast deflections");
			close(s.Results[0].Deflection(zz), dz, 1e-2, "fast deflection");

			// Asking for one of those by its type is the same as its function.
			check(s.CalculateOdemark(), "CalculateOdemark");
			double odemark = s.Results[0].Deflection(zz);
			check(odemark != dz, "the Odemark method is different");
			check(s.Calculate() && s.Results[0].Deflection(zz) == dz, "back to normal");
			check(s.Calculate(ResultType.Odemark)
				&& s.Results[0].Deflection(zz) == odemark, "Odemark by type");
			check(s.CalculateFastNumeric(), "CalculateFastNumeric");
			double fastnum = s.Results[0].Deflection(zz);
			check(s.Calculate() && s.Calculate(ResultType.FastNum)
				&& s.Results[0].Deflection(zz) == fastnum, "fast numeric by type");
			check(s.CalculateAccurate(), "CalculateAccurate again");
			double accurate = s.Results[0].Deflection(zz);
			check(s.Calculate() && s.Calculate(ResultType.Accurate)
				&& s.Results[0].Deflection(zz) == accurate, "accurate by type");

			// Changing a layer changes the system.
			top.Modulus = 6000;
			check(s.Layers[0].Modulus == 6000, "set modulus");
			check(s.Results.Count == 0, "results are thrown away");
			check(s.Calculate(), "calculate again");
			check(s.Result(new Point3D(0, 0, 0)).Deflection(zz) < dz,
				"stiffer layer deflects less");

			// Layers can go in anywhere, and come out again.
			LELayer mid = s.AddLayer(50, 1000, 0.3, 0.5, 1);
			check(s.Layers.Count == 4 && mid.Thickness == 50 && mid.Slip == 0.5
				&& mid.Top == 100, "inserted layer");
			check(s.Layers[2].Thickness == 200, "layers move down");
			s.RemoveLayer(1);
			check(s.Layers.Count == 3 && s.Layers[1].Thickness == 200, "removed layer");
			raises<ArgumentOutOfRangeException>("Layer out of range",
				() => s.RemoveLayer(3), "RemoveLayer(3)");
			raises<ArgumentOutOfRangeException>("Layer out of range",
				() => s.RemoveLayer(-1), "RemoveLayer(-1)");

			s.RemovePoint(new Point3D(0, 0, 100));
			check(s.Calculate() && s.Results.Count == 2, "removed point");
			s.RemovePoints();
			s.AddGrid(new double[] { 0, 100 }, new double[] { 0 }, new double[] { 0, 50, 150 });
			check(s.Calculate() && s.Results.Count == 6, "grid of points");
			// A point can be put in a layer, at its boundary.
			s.RemovePoints();
			s.AddPoint(new PavePoint(0, 0, 100, 0));
			s.AddPoint(new Point3D(0, 0, 100), 1);
			check(s.Calculate() && s.Results.Count == 2, "points in layers");
			check(s.Result(new Point3D(0, 0, 100), 0).Layer == 0
				&& s.Result(new Point3D(0, 0, 100), 1).Layer == 1, "result layers");
			// A point with a layer is the one in that layer.
			PavePoint lower = new PavePoint(0, 0, 100, 1);
			check(s.Result(lower).Layer == 1 && s.ResultIndex(lower) == 1,
				"result for a point with a layer");
			s.RemovePoint(lower);
			check(s.Calculate() && s.Results.Count == 1 && s.Results[0].Layer == 0,
				"removed the point in the lower layer");
			s.RemoveLoads();
			check(s.Loads.Count == 0 && s.GroupCount == 0, "removed loads");
			s.RemoveLayers();
			check(s.Layers.Count == 0, "removed layers");
			check(!s.Calculate(), "nothing to calculate");
			check(Library.Message.Length > 0, "a reason is given");
		}
	}

	static void groups()
	{
		const Direction zz = Direction.ZZ;
		Point3D p = new Point3D(0, 0, 0);

		// Two groups with different loads at the same place.
		using (LESystem s = new LESystem())
		using (LESystem one = new LESystem()) {
			for (int i = 0; i < h.Length; i++)
				s.AddLayer(h[i], E[i], v[i]);
			s.AddLoad(0, new Point2D(0, 0), 40e3, 0.7);
			s.AddLoad(1, new PaveLoad(new Point2D(0, 0), 80e3, 0.7));
			s.AddPoint(p);
			check(s.GroupCount == 2 && s.GetLoads(0).Count == 1
				&& s.GetLoads(1).Count == 1, "two groups");
			close(s.GetLoads(1)[0].Force, 80e3, 1e-12, "group load");
			check(s.Calculate(), "calculate groups");
			build(one);
			one.AddPoint(p);
			check(one.Calculate(), "calculate one");
			close(s.Result(0, p).Deflection(zz), one.Result(p).Deflection(zz),
				1e-9, "group 0 deflection");
			check(s.Result(1, p).Deflection(zz) > s.Result(0, p).Deflection(zz),
				"bigger load deflects more");
			check(s.GetResults(1)[0].Deflection(zz) == s.Result(1, p).Deflection(zz),
				"group result by number");
			s.DefaultGroup = 1;
			check(s.DefaultGroup == 1, "default group");
			check(s.Result(p).Deflection(zz) == s.Result(1, p).Deflection(zz),
				"default group result");
			check(s.Results[0].Deflection(zz) == s.Result(1, p).Deflection(zz),
				"default group results");
			raises<ArgumentOutOfRangeException>("group out of range",
				() => s.Result(2, p), "result in group 2");
			raises<ArgumentOutOfRangeException>("group out of range",
				() => s.GetResults(2), "results in group 2");
			raises<ArgumentOutOfRangeException>("group out of range",
				() => s.GetLoads(2), "loads in group 2");
			raises<ArgumentOutOfRangeException>("group out of range",
				() => s.GetLoads(-1), "loads in group -1");
			s.RemoveLoad(1, 0);
			check(s.GroupCount == 1, "an empty group goes");
		}
	}

	static void backcalc()
	{
		double[] px = { 0, 200, 300, 450, 600, 900, 1200, 1500, 1800 };
		double[] dz = new double[px.Length];

		// Make deflections from known moduli, then recover them.
		using (LESystem s = new LESystem()) {
			for (int i = 0; i < h.Length; i++)
				s.AddLayer(h[i], E[i], v[i]);
			s.AddLoad(new Point2D(0, 0), 40, 0, 150);
			foreach (double x in px)
				s.AddPoint(new Point3D(x, 0, 0));
			check(s.Calculate(), "calculate the bowl");
			for (int i = 0; i < px.Length; i++)
				dz[i] = s.Result(new Point3D(px[i], 0, 0)).Deflection(Direction.ZZ);
		}
		using (LEBackcalc b = new LEBackcalc()) {
			double[] start = { 2000, 200, 150 };
			for (int i = 0; i < h.Length; i++)
				b.AddLayer(h[i], start[i], v[i]);
			b.AddLoad(new Point2D(0, 0), 40, 0, 150);
			for (int i = 0; i < px.Length; i++)
				b.AddDeflection(new Point3D(px[i], 0, 0), dz[i]);
			check(b.Deflections.Count == px.Length, "deflections");
			b.Setup(1e-4, 0, 1e-12, 12);
			check(b.Backcalculate(), "converged");
			for (int i = 0; i < 3; i++)
				close(b.Layers[i].Modulus, E[i], 0.02, "backcalculated modulus " + (i + 1));
			foreach (DeflData d in b.Deflections) {
				check(d.Z == 0 && d.Group == 0, "deflection point");
				close(d.Calculated, d.Measured, 1e-3, "fitted deflection at " + d.X);
			}
			raises<ArgumentOutOfRangeException>("",
				() => { DeflData d = b.Deflections[px.Length]; }, "deflection past the end");
			// It is still an LESystem.
			LESystem s = b;
			s.AddPoint(new Point3D(0, 0, 0));
			check(s.Calculate() && s.Results.Count >= 1, "calculate a back-calculation");
			b.RemoveDeflections();
			check(b.Deflections.Count == 0, "removed deflections");
			check(!b.Backcalculate(), "nothing to fit");
			check(Library.Message.Contains("without deflections"), "reason for failing");
		}
	}

	static void thermal()
	{
		// A uniform temperature with a matching surface stays put.
		double[] nd = { 0, 50, 100, 200, 300 };
		double[] nt = { 20, 20, 20, 20, 20 };
		using (FemThermal t = new FemThermal(new double[] { 100, 200 },
				new double[] { 0.5, 0.5 }, nd, nt)) {
			for (int i = 0; i < 3; i++)
				t.Step(20, 20);
			double[] temps = t.Interpolate(new double[] { 25, 150, 250 });
			check(temps.Length == 3, "three temperatures");
			foreach (double x in temps)
				close(x, 20, 1e-6, "temperature");
		}
		raises<ArgumentException>("bandwidth", () => new FemThermal(
			new double[] { 100, 200 }, new double[] { 0.5, 0.5 }, nd, nt, 1, 3),
			"three bands");
		raises<ArgumentException>("temperature for each node", () => new FemThermal(
			new double[] { 100, 200 }, new double[] { 0.5, 0.5 }, nd, new double[] { 20 }),
			"too few temperatures");
		raises<ArgumentException>("Time step", () => new FemThermal(
			new double[] { 100, 200 }, new double[] { 0.5, 0.5 }, nd, nt, 0),
			"no time step");
		// The depths to interpolate at can be in any order.
		nd = new double[] { 0, 100, 200, 300 };
		using (FemThermal t = new FemThermal(new double[] { 300 }, new double[] { 0.5 },
				nd, new double[] { 0, 10, 40, 90 })) {
			double[] temps = t.Interpolate(new double[] { 250, 50, 300, 100, 150, 0 });
			double[] expect = { 65, 5, 90, 10, 25, 0 };
			for (int i = 0; i < expect.Length; i++)
				close(temps[i], expect[i], 1e-9, "unsorted temperature");
		}
		// A mesh that goes below the last layer is an error.
		raises<OpenPaveException>("below the layers", () => new FemThermal(
			new double[] { 100, 100 }, new double[] { 0.5, 0.5 }, nd,
			new double[] { 20, 20, 20, 20 }), "mesh below the layers");
	}

	// One system, calculated in each of the ways.
	static double[] several(int n)
	{
		double[] rv = new double[4 * 3];
		using (LESystem s = new LESystem()) {
			for (int i = 0; i < h.Length; i++)
				s.AddLayer(h[i], E[i] * (1 + 0.1 * n), v[i]);
			s.AddLoad(new Point2D(0, 0), 40e3 + 1e3 * n, 0.7);
			s.AddLoad(new Point2D(300 + 10 * n, 0), 40e3, 0.7);
			s.AddGrid(new double[] { 0, 70 + n, 150 }, new double[] { 0 },
				new double[] { 0 });
			for (int k = 0; k < 4; k++) {
				bool ok = k == 0 ? s.Calculate() : k == 1 ? s.CalculateFastNumeric()
					: k == 2 ? s.CalculateAccurate() : s.Calculate(ResultType.Fast);
				check(ok && s.Results.Count == 3, "calculation in a thread");
				for (int i = 0; i < 3; i++)
					rv[3 * k + i] = s.Results[i].Deflection(Direction.ZZ);
			}
		}
		return rv;
	}

	// Different systems can be used from different threads at once.
	static void threads()
	{
		const int n = 8;
		double[][] alone = new double[n][], together = new double[n][];
		Exception[] failed = new Exception[n];
		Thread[] t = new Thread[n];

		for (int i = 0; i < n; i++)
			alone[i] = several(i);
		for (int i = 0; i < n; i++) {
			int k = i;
			t[i] = new Thread(() => {
				try {
					for (int j = 0; j < 5; j++)
						together[k] = several(k);
				} catch (Exception e) {
					failed[k] = e;
				}
			});
		}
		foreach (Thread x in t)
			x.Start();
		foreach (Thread x in t)
			x.Join();
		for (int i = 0; i < n; i++) {
			check(failed[i] == null, "thread " + i + ": "
				+ (failed[i] == null ? "" : failed[i].Message));
			check(alone[i].SequenceEqual(together[i]), "same answers in thread " + i);
		}
	}

	static int Main()
	{
		check(Library.Version.Split('.').Length == 3, "version");
		layered();
		groups();
		backcalc();
		thermal();
		threads();
		// An object cannot be used once it has been disposed of.
		LESystem gone = new LESystem();
		gone.Dispose();
		raises<ObjectDisposedException>("", () => gone.AddLayer(100, 3000, 0.35),
			"use after Dispose");
		Console.WriteLine("C# classes: all tests passed");
		return 0;
	}
}
