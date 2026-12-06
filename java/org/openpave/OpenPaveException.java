/*
 * Part of the OpenPave.org classes for Java, which are subject to the
 * Academic Development and Distribution License Version 1.0.  See the
 * LICENSE file which came with them.
 */
package org.openpave;

/** An error from the OpenPave library. */
public class OpenPaveException extends RuntimeException {
	private static final long serialVersionUID = 1L;

	public OpenPaveException(String message) {
		super(message);
	}
}
