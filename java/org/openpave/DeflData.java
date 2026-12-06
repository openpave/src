/*
 * Part of the OpenPave.org classes for Java, which are subject to the
 * Academic Development and Distribution License Version 1.0.  See the
 * LICENSE file which came with them.
 */
package org.openpave;

/**
 * A measured deflection on the pavement, and what was calculated for it.
 */
public class DeflData extends Point3D {
	private final int group;
	private final double measured;
	private final double calculated;

	public DeflData(int group, Point3D p, double measured) {
		this(group, p, measured, 0.0);
	}

	DeflData(int group, Point3D p, double measured, double calculated) {
		super(p.getX(), p.getY(), p.getZ());
		this.group = group;
		this.measured = measured;
		this.calculated = calculated;
	}

	/** The load group which it was measured under. */
	public int getGroup() {
		return group;
	}

	public double getMeasured() {
		return measured;
	}

	/** What the last back-calculation worked it out as. */
	public double getCalculated() {
		return calculated;
	}
}
