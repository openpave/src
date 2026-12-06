/*
 * Part of the OpenPave.org classes for Java, which are subject to the
 * Academic Development and Distribution License Version 1.0.  See the
 * LICENSE file which came with them.
 */
package org.openpave;

/**
 * A one dimensional finite element model of heat flow down through the
 * layers.  It holds a C++ object, so it must be closed.
 */
public class FemThermal implements AutoCloseable {
	// The C++ object, or zero once it has been closed.
	private long handle;

	/**
	 * The thickness and diffusivity of each layer, and the depth and
	 * starting temperature of each node, for a time step of one and the
	 * simplest elements.
	 */
	public FemThermal(double[] thickness, double[] diffusivity,
			double[] nodeDepth, double[] nodeTemperature) {
		this(thickness, diffusivity, nodeDepth, nodeTemperature, 1.0, 1);
	}

	public FemThermal(double[] thickness, double[] diffusivity,
			double[] nodeDepth, double[] nodeTemperature, double timeStep) {
		this(thickness, diffusivity, nodeDepth, nodeTemperature, timeStep, 1);
	}

	/**
	 * As above, with the time step and the number of bands (1, 2 or 4,
	 * which is the size of the elements).
	 */
	public FemThermal(double[] thickness, double[] diffusivity,
			double[] nodeDepth, double[] nodeTemperature, double timeStep,
			int bands) {
		handle = Native.htNew(thickness, diffusivity, nodeDepth,
			nodeTemperature, timeStep, bands);
	}

	@Override
	public void close() {
		long h = handle;
		handle = 0;
		Native.htDelete(h);
	}

	/**
	 * Move on one time step, to the given temperatures at the top and
	 * bottom.
	 */
	public void step(double top, double bottom) {
		Native.htStep(handle, top, bottom);
	}

	/** The temperatures at these depths. */
	public double[] interpolate(double[] depths) {
		return Native.htInterpolate(handle, depths);
	}
}
