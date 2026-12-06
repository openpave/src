/*
 * Part of the OpenPave.org classes for Java, which are subject to the
 * Academic Development and Distribution License Version 1.0.  See the
 * LICENSE file which came with them.
 */
package org.openpave;

/**
 * A linear elastic pavement layer.  This is the layer in the system which
 * it came from, by number, so changing it changes the system, and it is a
 * different layer once layers are added or removed above it.
 */
public class LELayer {
	private final LESystem owner;
	private final int index;

	LELayer(LESystem owner, int index) {
		this.owner = owner;
		this.index = index;
	}

	private double get(int what) {
		return Native.leGetLayer(owner.handle, index)[what];
	}

	private void set(int what, double value) {
		Native.leSetLayer(owner.handle, index, what, value);
	}

	/** Zero for a layer without a bottom. */
	public double getThickness() {
		return get(0);
	}

	public void setThickness(double thickness) {
		set(0, thickness);
	}

	public double getModulus() {
		return get(1);
	}

	public void setModulus(double modulus) {
		set(1, modulus);
	}

	public double getPoissonsRatio() {
		return get(2);
	}

	public void setPoissonsRatio(double poissonsRatio) {
		set(2, poissonsRatio);
	}

	/** The slip on the bottom boundary (1 is fully bonded). */
	public double getSlip() {
		return get(3);
	}

	public void setSlip(double slip) {
		set(3, slip);
	}

	/** The depth of the top of the layer. */
	public double getTop() {
		return get(4);
	}

	/** The depth of the bottom of the layer, or zero if it has none. */
	public double getBottom() {
		return get(5);
	}
}
