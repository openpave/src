/*
 * Part of the OpenPave.org classes for Java, which are subject to the
 * Academic Development and Distribution License Version 1.0.  See the
 * LICENSE file which came with them.
 */
package org.openpave;

import java.util.AbstractList;
import java.util.List;

/** A layered elastic backcalculation. */
public class LEBackcalc extends LESystem {
	public LEBackcalc() {
		super(true);
	}

	/** Add a measured deflection, under the default load group. */
	public void addDeflection(Point3D p, double measured) {
		Native.bcAddDefl(handle, -1, p.getX(), p.getY(), p.getZ(), measured);
	}

	public void addDeflection(int group, Point3D p, double measured) {
		Native.bcAddDefl(handle, group(group), p.getX(), p.getY(), p.getZ(),
			measured);
	}

	public void addDeflection(DeflData d) {
		addDeflection(d.getGroup(), d, d.getMeasured());
	}

	/**
	 * The measured deflections, with what was calculated for them by the
	 * last back-calculation.  These are copies.
	 */
	public List<DeflData> getDeflections() {
		return new AbstractList<DeflData>() {
			@Override
			public int size() {
				return Native.bcDeflections(handle);
			}

			@Override
			public DeflData get(int index) {
				if (index < 0 || index >= size())
					throw new IndexOutOfBoundsException(
						"Deflection out of range!");
				double[] v = Native.bcGetDefl(handle, index);
				return new DeflData((int)v[5], new Point3D(v[0], v[1], v[2]),
					v[3], v[4]);
			}
		};
	}

	public void removeDeflections() {
		Native.bcRemoveDeflections(handle);
	}

	/**
	 * Set the precision and noise of the deflections, the tolerance to
	 * converge to, and the most steps to take.
	 */
	public void setup(double precision, double noise, double tolerance,
			int maxSteps) {
		Native.bcSetup(handle, precision, noise, tolerance, maxSteps);
	}

	/**
	 * Find the layer moduli which best match the deflections, starting
	 * from the moduli which the layers have.  Returns true if it
	 * converged; the layers have the best moduli that were found either
	 * way.
	 */
	public boolean backcalculate() {
		return Native.bcBackcalc(handle);
	}
}
