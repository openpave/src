/*
 * Part of the OpenPave.org classes for Java, which are subject to the
 * Academic Development and Distribution License Version 1.0.  See the
 * LICENSE file which came with them.
 */
package org.openpave;

import java.util.AbstractList;
import java.util.List;

/**
 * A layered elastic system: layers, loads and points.  It holds a C++
 * object, so it must be closed.
 */
public class LESystem implements AutoCloseable {
	// The C++ object, or zero once it has been closed.
	long handle;

	// Stands for the default load group in the library.
	private static final int DEFAULT = -1;

	public LESystem() {
		this(false);
	}

	LESystem(boolean isBackcalc) {
		handle = Native.leNew(isBackcalc);
	}

	@Override
	public void close() {
		long h = handle;
		handle = 0;
		Native.leDelete(h);
	}

	// A group number for the library.
	static int group(int group) {
		if (group < 0)
			throw new IndexOutOfBoundsException("Load group out of range!");
		return group;
	}

	/** Add a layer at the bottom.  A thickness of zero has no bottom. */
	public LELayer addLayer(double thickness, double modulus,
			double poissonsRatio) {
		return addLayer(thickness, modulus, poissonsRatio, 1.0, -1);
	}

	/** Add a layer at the bottom, with slip on its bottom boundary. */
	public LELayer addLayer(double thickness, double modulus,
			double poissonsRatio, double slip) {
		return addLayer(thickness, modulus, poissonsRatio, slip, -1);
	}

	/** Add a layer in front of the layer numbered position. */
	public LELayer addLayer(double thickness, double modulus,
			double poissonsRatio, double slip, int position) {
		return new LELayer(this, Native.leAddLayer(handle, thickness, modulus,
			poissonsRatio, slip, position));
	}

	public void removeLayer(int layer) {
		Native.leRemoveLayer(handle, layer);
	}

	public void removeLayers() {
		Native.leRemoveLayers(handle);
	}

	/** The layers, from the top down. */
	public List<LELayer> getLayers() {
		return new AbstractList<LELayer>() {
			@Override
			public int size() {
				return Native.leLayers(handle);
			}

			@Override
			public LELayer get(int index) {
				if (index < 0 || index >= size())
					throw new IndexOutOfBoundsException("Layer out of range!");
				return new LELayer(LESystem.this, index);
			}
		};
	}

	/** The load group used when none is given. */
	public int getDefaultGroup() {
		return Native.leGetDefaultGroup(handle);
	}

	public void setDefaultGroup(int group) {
		Native.leSetDefaultGroup(handle, group(group));
	}

	/** The number of load groups. */
	public int getGroupCount() {
		return Native.leGroups(handle);
	}

	/** Add a circular load, from its force and pressure. */
	public void addLoad(Point2D location, double force, double pressure) {
		addLoad(location, force, pressure, 0.0);
	}

	/**
	 * Add a circular load, from any two of its force, pressure and radius,
	 * with the other as zero.
	 */
	public void addLoad(Point2D location, double force, double pressure,
			double radius) {
		Native.leAddLoad(handle, DEFAULT, location.getX(), location.getY(),
			force, pressure, radius);
	}

	public void addLoad(PaveLoad load) {
		Native.leAddLoad(handle, DEFAULT, load.getX(), load.getY(),
			load.getForce(), 0.0, load.getRadius());
	}

	public void addLoad(int group, Point2D location, double force,
			double pressure) {
		addLoad(group, location, force, pressure, 0.0);
	}

	public void addLoad(int group, Point2D location, double force,
			double pressure, double radius) {
		Native.leAddLoad(handle, group(group), location.getX(),
			location.getY(), force, pressure, radius);
	}

	public void addLoad(int group, PaveLoad load) {
		Native.leAddLoad(handle, group(group), load.getX(), load.getY(),
			load.getForce(), 0.0, load.getRadius());
	}

	public void removeLoad(int index) {
		Native.leRemoveLoad(handle, DEFAULT, index);
	}

	public void removeLoad(int group, int index) {
		Native.leRemoveLoad(handle, group(group), index);
	}

	/** Remove all of the loads in the default group. */
	public void removeLoads() {
		Native.leRemoveLoads(handle, DEFAULT);
	}

	public void removeLoads(int group) {
		Native.leRemoveLoads(handle, group(group));
	}

	private List<PaveLoad> loadView(final int g) {
		return new AbstractList<PaveLoad>() {
			@Override
			public int size() {
				return Native.leLoads(handle, g);
			}

			@Override
			public PaveLoad get(int index) {
				if (index < 0 || index >= size())
					throw new IndexOutOfBoundsException("Load out of range!");
				double[] v = Native.leGetLoad(handle, g, index);
				return new PaveLoad(new Point2D(v[0], v[1]), v[2], 0.0, v[3]);
			}
		};
	}

	/** The loads in the default group. */
	public List<PaveLoad> getLoads() {
		return loadView(DEFAULT);
	}

	/** The loads in a group. */
	public List<PaveLoad> getLoads(int group) {
		// Find out now if there is no such group.
		Native.leLoads(handle, group(group));
		return loadView(group);
	}

	/** Add a point to get results at, in the layer at its depth. */
	public void addPoint(Point3D p) {
		addPoint(p, PavePoint.AUTOMATIC);
	}

	/** Add a point to get results at, in its layer. */
	public void addPoint(PavePoint p) {
		addPoint(p, p.getLayer());
	}

	/** Add a point to get results at, in the given layer. */
	public void addPoint(Point3D p, int layer) {
		Native.leAddPoint(handle, p.getX(), p.getY(), p.getZ(), layer);
	}

	/** Add a point at every combination of these. */
	public void addGrid(double[] x, double[] y, double[] z) {
		Native.leAddGrid(handle, x, y, z);
	}

	public void removePoint(Point3D p) {
		removePoint(p, PavePoint.AUTOMATIC);
	}

	public void removePoint(PavePoint p) {
		removePoint(p, p.getLayer());
	}

	public void removePoint(Point3D p, int layer) {
		Native.leRemovePoint(handle, p.getX(), p.getY(), p.getZ(), layer);
	}

	public void removePoints() {
		Native.leRemovePoints(handle);
	}

	private List<PaveData> resultView(final int g) {
		return new AbstractList<PaveData>() {
			@Override
			public int size() {
				return Native.leResults(handle);
			}

			@Override
			public PaveData get(int index) {
				if (index < 0 || index >= size())
					throw new IndexOutOfBoundsException("Result out of range!");
				return new PaveData(Native.leResult(handle, g, index));
			}
		};
	}

	/**
	 * The results for the default group, one for each point.  There are
	 * none until there has been a calculation, or once anything has
	 * changed since.  The results are copies.
	 */
	public List<PaveData> getResults() {
		return resultView(DEFAULT);
	}

	/** The results for a load group. */
	public List<PaveData> getResults(int group) {
		if (group(group) >= getGroupCount())
			throw new IndexOutOfBoundsException("Load group out of range!");
		return resultView(group);
	}

	/**
	 * The number of the result at a point, or -1 if it is not one of the
	 * points.
	 */
	public int resultIndex(Point3D p) {
		return resultIndex(p, PavePoint.AUTOMATIC);
	}

	public int resultIndex(PavePoint p) {
		return resultIndex(p, p.getLayer());
	}

	public int resultIndex(Point3D p, int layer) {
		return Native.leResultPoint(handle, p.getX(), p.getY(), p.getZ(),
			layer);
	}

	private PaveData resultAt(int g, Point3D p, int layer) {
		int i = resultIndex(p, layer);
		if (i < 0)
			throw new IllegalArgumentException("Invalid result point!");
		return new PaveData(Native.leResult(handle, g, i));
	}

	/** The result at a point, for the default group. */
	public PaveData getResult(Point3D p) {
		return resultAt(DEFAULT, p, PavePoint.AUTOMATIC);
	}

	public PaveData getResult(PavePoint p) {
		return resultAt(DEFAULT, p, p.getLayer());
	}

	public PaveData getResult(Point3D p, int layer) {
		return resultAt(DEFAULT, p, layer);
	}

	/** The result at a point, for a load group. */
	public PaveData getResult(int group, Point3D p) {
		return resultAt(group(group), p, PavePoint.AUTOMATIC);
	}

	public PaveData getResult(int group, PavePoint p) {
		return resultAt(group(group), p, p.getLayer());
	}

	public PaveData getResult(int group, Point3D p, int layer) {
		return resultAt(group(group), p, layer);
	}

	/**
	 * Calculate the results at all of the points.  If this returns false
	 * then OpenPave.message() has the reason.
	 */
	public boolean calculate() {
		return Native.leCalculate(handle, 0, ResultType.ALL.value);
	}

	/**
	 * Calculate in a particular way.  ACCURATE, ODEMARK and FAST_NUM are
	 * the same as the three functions below.
	 */
	public boolean calculate(ResultType type) {
		return Native.leCalculate(handle, 0, type.value);
	}

	/** Calculate with the slow but accurate method. */
	public boolean calculateAccurate() {
		return Native.leCalculate(handle, 1, ResultType.ACCURATE.value);
	}

	/** Calculate with Odemark's method of equivalent thicknesses. */
	public boolean calculateOdemark() {
		return Native.leCalculate(handle, 2, ResultType.ODEMARK.value);
	}

	/** Calculate with the fast numerical method. */
	public boolean calculateFastNumeric() {
		return Native.leCalculate(handle, 3, ResultType.FAST_NUM.value);
	}
}
