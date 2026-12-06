/*
 * Part of the OpenPave.org classes for Java, which are subject to the
 * Academic Development and Distribution License Version 1.0.  See the
 * LICENSE file which came with them.
 */
package org.openpave;

/**
 * The functions in the openpave_java shared library (openpave_java.cpp).
 * An object is a long, which is zero once it has been closed, and a group
 * or layer of -1 is the default one.
 */
final class Native {
	static {
		System.loadLibrary("openpave_java");
	}

	private Native() {
	}

	static native String version();
	static native String message();

	static native long leNew(boolean isBackcalc);
	static native void leDelete(long h);
	static native int leAddLayer(long h, double thickness, double modulus,
		double poissonsRatio, double slip, int position);
	static native void leRemoveLayer(long h, int layer);
	static native void leRemoveLayers(long h);
	static native int leLayers(long h);
	static native double[] leGetLayer(long h, int layer);
	static native void leSetLayer(long h, int layer, int what, double value);
	static native int leGetDefaultGroup(long h);
	static native void leSetDefaultGroup(long h, int group);
	static native int leGroups(long h);
	static native void leAddLoad(long h, int group, double x, double y,
		double force, double pressure, double radius);
	static native void leRemoveLoad(long h, int group, int index);
	static native void leRemoveLoads(long h, int group);
	static native int leLoads(long h, int group);
	static native double[] leGetLoad(long h, int group, int index);
	static native void leAddPoint(long h, double x, double y, double z,
		int layer);
	static native void leAddGrid(long h, double[] x, double[] y, double[] z);
	static native void leRemovePoint(long h, double x, double y, double z,
		int layer);
	static native void leRemovePoints(long h);
	static native int leResults(long h);
	static native int leResultPoint(long h, double x, double y, double z,
		int layer);
	static native double[] leResult(long h, int group, int index);
	static native boolean leCalculate(long h, int which, int type);

	static native void bcAddDefl(long h, int group, double x, double y,
		double z, double measured);
	static native int bcDeflections(long h);
	static native double[] bcGetDefl(long h, int index);
	static native void bcRemoveDeflections(long h);
	static native void bcSetup(long h, double precision, double noise,
		double tolerance, int maxSteps);
	static native boolean bcBackcalc(long h);

	static native long htNew(double[] thickness, double[] diffusivity,
		double[] nodeDepth, double[] nodeTemperature, double timeStep,
		int bands);
	static native void htDelete(long h);
	static native void htStep(long h, double top, double bottom);
	static native double[] htInterpolate(long h, double[] depths);
}
