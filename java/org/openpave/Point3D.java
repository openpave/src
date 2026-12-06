/*
 * Part of the OpenPave.org classes for Java, which are subject to the
 * Academic Development and Distribution License Version 1.0.  See the
 * LICENSE file which came with them.
 */
package org.openpave;

/** A simple point in 3D space.  It cannot be changed. */
public class Point3D extends Point2D {
	private final double z;

	public Point3D(double x, double y, double z) {
		super(x, y);
		this.z = z;
	}

	public double getZ() {
		return z;
	}

	@Override
	public String toString() {
		return "(" + getX() + ", " + getY() + ", " + z + ")";
	}
}
