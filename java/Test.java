// Test for the Java classes.  Run by "meson test", or by hand once it and
// the classes have been compiled, with -Djava.library.path set to the
// directory which has the openpave_java library.
import java.util.Arrays;
import java.util.List;
import org.openpave.*;

public class Test {
	static void check(boolean ok, String what) {
		if (!ok)
			throw new RuntimeException("failed: " + what);
	}

	static void close(double a, double b, double tol, String what) {
		check(Math.abs(a - b) <= tol * Math.max(1, Math.abs(b)),
			what + ": " + a + " should be " + b);
	}

	static void raises(Class<? extends Throwable> type, String match,
			Runnable f, String what) {
		try {
			f.run();
		} catch (Throwable e) {
			check(type.isInstance(e), what + " threw " + e);
			check(String.valueOf(e.getMessage()).contains(match),
				what + ": \"" + e.getMessage() + "\" lacks \"" + match + "\"");
			return;
		}
		throw new RuntimeException("failed: " + what + " did not throw");
	}

	// A three layer system with one load.
	static final double[] h = { 100, 200, 0 };
	static final double[] E = { 3000, 300, 100 };
	static final double[] v = { 0.35, 0.35, 0.35 };
	static final Direction zz = Direction.ZZ;
	static final Class<IndexOutOfBoundsException> RANGE =
		IndexOutOfBoundsException.class;

	static void build(LESystem s) {
		for (int i = 0; i < h.length; i++)
			s.addLayer(h[i], E[i], v[i]);
		s.addLoad(new Point2D(0, 0), 40e3, 0.7);
	}

	static void layered() {
		double[] pz = { 0, 100, 300 };

		try (LESystem s = new LESystem()) {
			check(s.getLayers().isEmpty() && s.getGroupCount() == 0
				&& s.getLoads().isEmpty(), "empty system");
			build(s);
			check(s.getLayers().size() == 3 && s.getGroupCount() == 1
				&& s.getLoads().size() == 1, "counts");

			// Layers are the ones in the system.
			LELayer top = s.getLayers().get(0);
			check(top.getThickness() == 100 && top.getModulus() == 3000
				&& top.getPoissonsRatio() == 0.35 && top.getSlip() == 1,
				"layer properties");
			check(top.getTop() == 0 && top.getBottom() == 100, "layer depths");
			check(s.getLayers().get(1).getTop() == 100
				&& s.getLayers().get(1).getBottom() == 300, "second layer");
			check(s.getLayers().get(2).getBottom() == 0,
				"the last layer has no bottom");
			double sum = 0;
			for (LELayer l : s.getLayers())
				sum += l.getThickness();
			check(sum == 300, "layers as a list");
			raises(RANGE, "", () -> s.getLayers().get(3), "layer 3");
			raises(RANGE, "", () -> s.getLayers().get(-1), "layer -1");
			raises(UnsupportedOperationException.class, "",
				() -> s.getLayers().remove(0), "the list cannot be changed");

			// The load works out its radius.
			PaveLoad load = s.getLoads().get(0);
			close(load.getForce(), 40e3, 1e-12, "load force");
			close(load.getPressure(), 0.7, 1e-12, "load pressure");
			close(load.getRadius(), Math.sqrt(40e3 / (0.7 * Math.PI)), 1e-12,
				"load radius");
			close(load.getArea(), 40e3 / 0.7, 1e-12, "load area");
			raises(RANGE, "", () -> s.getLoads().get(1), "load 1");

			for (double z : pz)
				s.addPoint(new Point3D(0, 0, z));
			check(s.getResults().isEmpty(), "no results yet");
			raises(OpenPaveException.class, "No results",
				() -> s.getResult(new Point3D(0, 0, 0)),
				"result before calculating");
			check(s.calculate(), "calculate");
			check(s.getResults().size() == 3, "three results");

			// The vertical stress at the surface under the load is the
			// pressure (compression is negative), and the surface moves down.
			PaveData d0 = s.getResult(new Point3D(0, 0, 0));
			close(d0.getStress(zz), -0.7, 1e-6, "surface vertical stress");
			check(d0.getDeflection(zz) > 0, "surface deflection");
			check(d0.getX() == 0 && d0.getY() == 0 && d0.getZ() == 0
				&& d0.getLayer() == 0, "result point");
			check(d0.getDeflection(Direction.P1) == 0,
				"no principal deflections");
			check(d0.getResult(Quantity.STRESS, zz) == d0.getStress(zz)
				&& d0.getResult(Quantity.STRAIN, zz) == d0.getStrain(zz)
				&& d0.getResult(Quantity.DEFLECTION, zz) == d0.getDeflection(zz),
				"results by quantity");
			// Stress and deflection die away with depth.
			PaveData d2 = s.getResult(new Point3D(0, 0, 300));
			check(Math.abs(d2.getStress(zz)) < Math.abs(d0.getStress(zz)),
				"stress dies away");
			check(d2.getDeflection(zz) < d0.getDeflection(zz),
				"deflection dies away");
			check(d2.getLayer() == 1 || d2.getLayer() == 2,
				"layer of the deep point");
			for (Quantity q : Quantity.values()) {
				for (Direction d : Direction.values()) {
					double x = d2.getResult(q, d);
					check(!Double.isNaN(x) && !Double.isInfinite(x),
						"finite results");
				}
			}
			// Results by number and by point are the same.
			int i = s.resultIndex(new Point3D(0, 0, 100));
			check(i >= 0 && i < 3, "resultIndex");
			check(s.getResults().get(i).getStress(zz)
				== s.getResult(new Point3D(0, 0, 100)).getStress(zz),
				"by number");
			check(s.resultIndex(new Point3D(1, 2, 3)) == -1, "no such point");
			raises(IllegalArgumentException.class, "Invalid result point",
				() -> s.getResult(new Point3D(1, 2, 3)),
				"result at a missing point");
			raises(RANGE, "", () -> s.getResults().get(3), "result 3");
			int n = 0;
			for (PaveData d : s.getResults())
				n += (d.getDeflection(zz) > 0 ? 1 : 0);
			check(n == 3, "results as a list");

			// The principal stresses are in order, and for a point on the
			// axis of the load the vertical stress is one of them.
			double p1 = d2.getStress(Direction.P1);
			double p3 = d2.getStress(Direction.P3);
			check(p1 <= d2.getStress(Direction.P2)
				&& d2.getStress(Direction.P2) <= p3, "principal order");
			close(p1, d2.getStress(zz), 1e-9, "principal stress on the axis");

			// The other ways to calculate give much the same answer.
			double dz = d0.getDeflection(zz);
			check(s.calculateAccurate(), "calculateAccurate");
			close(s.getResults().get(0).getDeflection(zz), dz, 1e-3,
				"accurate deflection");
			check(s.calculate(ResultType.FAST_DISP), "fast deflections");
			close(s.getResults().get(0).getDeflection(zz), dz, 1e-2,
				"fast deflection");
			// Asking for one of those by its type is the same as its function.
			check(s.calculateOdemark(), "calculateOdemark");
			double odemark = s.getResults().get(0).getDeflection(zz);
			check(odemark != dz, "the Odemark method is different");
			check(s.calculate()
				&& s.getResults().get(0).getDeflection(zz) == dz,
				"back to normal");
			check(s.calculate(ResultType.ODEMARK)
				&& s.getResults().get(0).getDeflection(zz) == odemark,
				"Odemark by type");
			check(s.calculateAccurate(), "calculateAccurate again");
			double accurate = s.getResults().get(0).getDeflection(zz);
			check(s.calculate() && s.calculate(ResultType.ACCURATE)
				&& s.getResults().get(0).getDeflection(zz) == accurate,
				"accurate by type");

			// Changing a layer changes the system.
			top.setModulus(6000);
			check(s.getLayers().get(0).getModulus() == 6000, "set modulus");
			check(s.getResults().isEmpty(), "results are thrown away");
			check(s.calculate(), "calculate again");
			check(s.getResult(new Point3D(0, 0, 0)).getDeflection(zz) < dz,
				"stiffer layer deflects less");

			// Layers can go in anywhere, and come out again.
			LELayer mid = s.addLayer(50, 1000, 0.3, 0.5, 1);
			check(s.getLayers().size() == 4 && mid.getThickness() == 50
				&& mid.getSlip() == 0.5 && mid.getTop() == 100,
				"inserted layer");
			check(s.getLayers().get(2).getThickness() == 200,
				"layers move down");
			s.removeLayer(1);
			check(s.getLayers().size() == 3
				&& s.getLayers().get(1).getThickness() == 200, "removed layer");
			raises(RANGE, "Layer out of range", () -> s.removeLayer(3),
				"removeLayer(3)");
			raises(RANGE, "Layer out of range", () -> s.removeLayer(-1),
				"removeLayer(-1)");

			s.removePoint(new Point3D(0, 0, 100));
			check(s.calculate() && s.getResults().size() == 2, "removed point");
			s.removePoints();
			s.addGrid(new double[] { 0, 100 }, new double[] { 0 },
				new double[] { 0, 50, 150 });
			check(s.calculate() && s.getResults().size() == 6,
				"grid of points");
			raises(IllegalArgumentException.class, "",
				() -> s.addGrid(null, new double[] { 0 }, new double[] { 0 }),
				"a missing array");
			// A point can be put in a layer, at its boundary.
			s.removePoints();
			s.addPoint(new PavePoint(0, 0, 100, 0));
			s.addPoint(new Point3D(0, 0, 100), 1);
			check(s.calculate() && s.getResults().size() == 2,
				"points in layers");
			check(s.getResult(new Point3D(0, 0, 100), 0).getLayer() == 0
				&& s.getResult(new Point3D(0, 0, 100), 1).getLayer() == 1,
				"result layers");
			// A point with a layer is the one in that layer.
			PavePoint lower = new PavePoint(0, 0, 100, 1);
			check(s.getResult(lower).getLayer() == 1
				&& s.resultIndex(lower) == 1,
				"result for a point with a layer");
			s.removePoint(lower);
			check(s.calculate() && s.getResults().size() == 1
				&& s.getResults().get(0).getLayer() == 0,
				"removed the point in the lower layer");
			s.removeLoads();
			check(s.getLoads().isEmpty() && s.getGroupCount() == 0,
				"removed loads");
			s.removeLayers();
			check(s.getLayers().isEmpty(), "removed layers");
			check(!s.calculate(), "nothing to calculate");
			check(OpenPave.message().length() > 0, "a reason is given");
		}
	}

	static void groups() {
		Point3D p = new Point3D(0, 0, 0);

		// Two groups with different loads at the same place.
		try (LESystem s = new LESystem(); LESystem one = new LESystem()) {
			for (int i = 0; i < h.length; i++)
				s.addLayer(h[i], E[i], v[i]);
			s.addLoad(0, new Point2D(0, 0), 40e3, 0.7);
			s.addLoad(1, new PaveLoad(new Point2D(0, 0), 80e3, 0.7));
			s.addPoint(p);
			check(s.getGroupCount() == 2 && s.getLoads(0).size() == 1
				&& s.getLoads(1).size() == 1, "two groups");
			close(s.getLoads(1).get(0).getForce(), 80e3, 1e-12, "group load");
			check(s.calculate(), "calculate groups");
			build(one);
			one.addPoint(p);
			check(one.calculate(), "calculate one");
			close(s.getResult(0, p).getDeflection(zz),
				one.getResult(p).getDeflection(zz), 1e-9,
				"group 0 deflection");
			check(s.getResult(1, p).getDeflection(zz)
				> s.getResult(0, p).getDeflection(zz),
				"bigger load deflects more");
			check(s.getResults(1).get(0).getDeflection(zz)
				== s.getResult(1, p).getDeflection(zz),
				"group result by number");
			s.setDefaultGroup(1);
			check(s.getDefaultGroup() == 1, "default group");
			check(s.getResult(p).getDeflection(zz)
				== s.getResult(1, p).getDeflection(zz), "default group result");
			check(s.getResults().get(0).getDeflection(zz)
				== s.getResult(1, p).getDeflection(zz),
				"default group results");
			raises(RANGE, "group out of range", () -> s.getResult(2, p),
				"result in group 2");
			raises(RANGE, "group out of range", () -> s.getResults(2),
				"results in group 2");
			raises(RANGE, "group out of range", () -> s.getLoads(2),
				"loads in group 2");
			raises(RANGE, "group out of range", () -> s.getLoads(-1),
				"loads in group -1");
			s.removeLoad(1, 0);
			check(s.getGroupCount() == 1, "an empty group goes");
		}
	}

	static void backcalc() {
		double[] px = { 0, 200, 300, 450, 600, 900, 1200, 1500, 1800 };
		double[] dz = new double[px.length];

		// Make deflections from known moduli, then recover them.
		try (LESystem s = new LESystem()) {
			for (int i = 0; i < h.length; i++)
				s.addLayer(h[i], E[i], v[i]);
			s.addLoad(new Point2D(0, 0), 40, 0, 150);
			for (double x : px)
				s.addPoint(new Point3D(x, 0, 0));
			check(s.calculate(), "calculate the bowl");
			for (int i = 0; i < px.length; i++)
				dz[i] = s.getResult(new Point3D(px[i], 0, 0)).getDeflection(zz);
		}
		try (LEBackcalc b = new LEBackcalc()) {
			double[] start = { 2000, 200, 150 };
			for (int i = 0; i < h.length; i++)
				b.addLayer(h[i], start[i], v[i]);
			b.addLoad(new Point2D(0, 0), 40, 0, 150);
			for (int i = 0; i < px.length; i++)
				b.addDeflection(new Point3D(px[i], 0, 0), dz[i]);
			check(b.getDeflections().size() == px.length, "deflections");
			b.setup(1e-4, 0, 1e-12, 12);
			check(b.backcalculate(), "converged");
			for (int i = 0; i < 3; i++)
				close(b.getLayers().get(i).getModulus(), E[i], 0.02,
					"backcalculated modulus " + (i + 1));
			for (DeflData d : b.getDeflections()) {
				check(d.getZ() == 0 && d.getGroup() == 0, "deflection point");
				close(d.getCalculated(), d.getMeasured(), 1e-3,
					"fitted deflection at " + d.getX());
			}
			raises(RANGE, "", () -> b.getDeflections().get(px.length),
				"deflection past the end");
			raises(RANGE, "", () -> b.setup(1e-4, 0, 1e-12, -1),
				"a negative number of steps");
			// It is still an LESystem.
			LESystem s = b;
			s.addPoint(new Point3D(0, 0, 0));
			check(s.calculate() && s.getResults().size() >= 1,
				"calculate a back-calculation");
			b.removeDeflections();
			check(b.getDeflections().isEmpty(), "removed deflections");
			check(!b.backcalculate(), "nothing to fit");
			check(OpenPave.message().contains("without deflections"),
				"reason for failing");
		}
	}

	static void thermal() {
		// A uniform temperature with a matching surface stays put.
		final double[] nd = { 0, 50, 100, 200, 300 };
		final double[] nt = { 20, 20, 20, 20, 20 };
		final double[] two = { 100, 200 }, half = { 0.5, 0.5 };
		try (FemThermal t = new FemThermal(two, half, nd, nt)) {
			for (int i = 0; i < 3; i++)
				t.step(20, 20);
			double[] temps = t.interpolate(new double[] { 25, 150, 250 });
			check(temps.length == 3, "three temperatures");
			for (double x : temps)
				close(x, 20, 1e-6, "temperature");
			check(t.interpolate(new double[0]).length == 0, "no depths");
		}
		raises(IllegalArgumentException.class, "bandwidth",
			() -> new FemThermal(two, half, nd, nt, 1, 3), "three bands");
		raises(IllegalArgumentException.class, "temperature for each node",
			() -> new FemThermal(two, half, nd, new double[] { 20 }),
			"too few temperatures");
		raises(IllegalArgumentException.class, "Time step",
			() -> new FemThermal(two, half, nd, nt, 0), "no time step");
		raises(IllegalArgumentException.class, "Time step",
			() -> new FemThermal(two, half, nd, nt, Double.NaN),
			"a time step which is not a number");
		// The depths to interpolate at can be in any order.
		final double[] nd4 = { 0, 100, 200, 300 };
		try (FemThermal t = new FemThermal(new double[] { 300 },
				new double[] { 0.5 }, nd4, new double[] { 0, 10, 40, 90 })) {
			double[] temps = t.interpolate(
				new double[] { 250, 50, 300, 100, 150, 0 });
			double[] expect = { 65, 5, 90, 10, 25, 0 };
			for (int i = 0; i < expect.length; i++)
				close(temps[i], expect[i], 1e-9, "unsorted temperature");
		}
		// A mesh that goes below the last layer is an error.
		raises(OpenPaveException.class, "below the layers",
			() -> new FemThermal(new double[] { 100, 100 }, half, nd4,
				new double[] { 20, 20, 20, 20 }), "mesh below the layers");
	}

	// One system, calculated in each of the ways.
	static double[] several(int n) {
		double[] rv = new double[4 * 3];
		try (LESystem s = new LESystem()) {
			for (int i = 0; i < h.length; i++)
				s.addLayer(h[i], E[i] * (1 + 0.1 * n), v[i]);
			s.addLoad(new Point2D(0, 0), 40e3 + 1e3 * n, 0.7);
			s.addLoad(new Point2D(300 + 10 * n, 0), 40e3, 0.7);
			s.addGrid(new double[] { 0, 70 + n, 150 }, new double[] { 0 },
				new double[] { 0 });
			for (int k = 0; k < 4; k++) {
				boolean ok = k == 0 ? s.calculate()
					: k == 1 ? s.calculateFastNumeric()
					: k == 2 ? s.calculateAccurate()
					: s.calculate(ResultType.FAST);
				List<PaveData> r = s.getResults();
				check(ok && r.size() == 3, "calculation in a thread");
				for (int i = 0; i < 3; i++)
					rv[3 * k + i] = r.get(i).getDeflection(zz);
			}
		}
		return rv;
	}

	// Different systems can be used from different threads at once.
	static void threads() throws InterruptedException {
		final int n = 8;
		final double[][] alone = new double[n][], together = new double[n][];
		final Throwable[] failed = new Throwable[n];
		Thread[] t = new Thread[n];

		for (int i = 0; i < n; i++)
			alone[i] = several(i);
		for (int i = 0; i < n; i++) {
			final int k = i;
			t[i] = new Thread(() -> {
				try {
					for (int j = 0; j < 5; j++)
						together[k] = several(k);
				} catch (Throwable e) {
					failed[k] = e;
				}
			});
		}
		for (Thread x : t)
			x.start();
		for (Thread x : t)
			x.join();
		for (int i = 0; i < n; i++) {
			check(failed[i] == null, "thread " + i + ": " + failed[i]);
			check(Arrays.equals(alone[i], together[i]),
				"same answers in thread " + i);
		}
	}

	public static void main(String[] args) throws InterruptedException {
		check(OpenPave.version().split("\\.").length == 3, "version");
		layered();
		groups();
		backcalc();
		thermal();
		threads();
		// An object cannot be used once it has been closed, and closing
		// it again does nothing.
		LESystem gone = new LESystem();
		gone.close();
		gone.close();
		raises(IllegalStateException.class, "closed",
			() -> gone.addLayer(100, 3000, 0.35), "use after close");
		FemThermal cold = new FemThermal(new double[] { 300 },
			new double[] { 0.5 }, new double[] { 0, 300 },
			new double[] { 0, 10 });
		cold.close();
		raises(IllegalStateException.class, "closed", () -> cold.step(0, 0),
			"step after close");
		System.out.println("Java classes: all tests passed");
	}
}
