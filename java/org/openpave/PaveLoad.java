/*
 * Part of the OpenPave.org classes for Java, which are subject to the
 * Academic Development and Distribution License Version 1.0.  See the
 * LICENSE file which came with them.
 */
package org.openpave;

/** A circular load on the pavement structure. */
public class PaveLoad extends Point2D {
	private final double force;
	private final double radius;

	/**
	 * A load at a point, from any two of its force, pressure and radius,
	 * with the other as zero.
	 */
	public PaveLoad(Point2D location, double force, double pressure,
			double radius) {
		super(location.getX(), location.getY());
		if (force == 0.0)
			force = Math.PI * radius * radius * pressure;
		else if (radius == 0.0)
			radius = Math.sqrt(force / (pressure * Math.PI));
		this.force = force;
		this.radius = radius;
	}

	/** A load at a point, from its force and pressure. */
	public PaveLoad(Point2D location, double force, double pressure) {
		this(location, force, pressure, 0.0);
	}

	public double getForce() {
		return force;
	}

	public double getPressure() {
		return radius == 0.0 ? 0.0 : force / (Math.PI * radius * radius);
	}

	public double getRadius() {
		return radius;
	}

	public double getArea() {
		return Math.PI * radius * radius;
	}
}
