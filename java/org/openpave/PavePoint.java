/*
 * Part of the OpenPave.org classes for Java, which are subject to the
 * Academic Development and Distribution License Version 1.0.  See the
 * LICENSE file which came with them.
 */
package org.openpave;

/** A point in a pavement (3D and layer). */
public class PavePoint extends Point3D {
	/** The layer of a point which is in whichever layer is at its depth. */
	public static final int AUTOMATIC = -1;

	private final int layer;

	public PavePoint(double x, double y, double z) {
		this(x, y, z, AUTOMATIC);
	}

	public PavePoint(double x, double y, double z, int layer) {
		super(x, y, z);
		this.layer = layer;
	}

	public PavePoint(Point3D p, int layer) {
		this(p.getX(), p.getY(), p.getZ(), layer);
	}

	/** The number of the layer, or AUTOMATIC. */
	public int getLayer() {
		return layer;
	}
}
