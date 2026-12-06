/*
 * Part of the OpenPave.org classes for Java, which are subject to the
 * Academic Development and Distribution License Version 1.0.  See the
 * LICENSE file which came with them.
 */
package org.openpave;

/** A simple point in 2D space.  It cannot be changed. */
public class Point2D {
	private final double x;
	private final double y;

	public Point2D(double x, double y) {
		this.x = x;
		this.y = y;
	}

	public double getX() {
		return x;
	}

	public double getY() {
		return y;
	}

	/** The distance from the origin. */
	public double getR() {
		return Math.hypot(x, y);
	}

	/** The angle from the X axis. */
	public double getTheta() {
		return Math.atan2(y, x);
	}

	public double distance(Point2D p) {
		return Math.hypot(x - p.x, y - p.y);
	}

	@Override
	public String toString() {
		return "(" + x + ", " + y + ")";
	}
}
