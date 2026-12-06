/*
 * Part of the OpenPave.org classes for Java, which are subject to the
 * Academic Development and Distribution License Version 1.0.  See the
 * LICENSE file which came with them.
 */
package org.openpave;

/** The library as a whole. */
public final class OpenPave {
	private OpenPave() {
	}

	/** The version of the library. */
	public static String version() {
		return Native.version();
	}

	/**
	 * The last error or warning from the library on this thread.  A
	 * calculation which returns false leaves its reason here.
	 */
	public static String message() {
		return Native.message();
	}
}
