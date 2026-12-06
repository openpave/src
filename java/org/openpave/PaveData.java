/*
 * Part of the OpenPave.org classes for Java, which are subject to the
 * Academic Development and Distribution License Version 1.0.  See the
 * LICENSE file which came with them.
 */
package org.openpave;

/** The results at an evaluation point in the pavement. */
public class PaveData extends PavePoint {
	// The point and its layer, then the 9 by 3 table from the C++ class:
	// the stresses (normal, shear, principal and principal shear), the
	// deflections and then the strains in the same four sets.
	private final double[] data;

	PaveData(double[] d) {
		super(d[0], d[1], d[2], (int)d[3]);
		data = d;
	}

	/**
	 * One of the results.  Deflections only have the first three
	 * directions, and are zero in the others.
	 */
	public double getResult(Quantity quantity, Direction direction) {
		int k = direction.ordinal();
		switch (quantity) {
		case STRESS:
			return data[4 + k];
		case DEFLECTION:
			return k < 3 ? data[4 + 12 + k] : 0.0;
		default:
			return data[4 + 15 + k];
		}
	}

	public double getStress(Direction direction) {
		return getResult(Quantity.STRESS, direction);
	}

	public double getStrain(Direction direction) {
		return getResult(Quantity.STRAIN, direction);
	}

	public double getDeflection(Direction direction) {
		return getResult(Quantity.DEFLECTION, direction);
	}
}
