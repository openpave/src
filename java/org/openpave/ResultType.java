/*
 * Part of the OpenPave.org classes for Java, which are subject to the
 * Academic Development and Distribution License Version 1.0.  See the
 * LICENSE file which came with them.
 */
package org.openpave;

/** How an LESystem is to be calculated. */
public enum ResultType {
	ALL(0x0000),
	FAST(0x0001),
	DIRTY(0x0002),
	ODEMARK(0x0003),
	FAST_NUM(0x0004),
	ACCURATE(0x00FF),
	DISP(0x0100),
	GRAD(0x0200),
	DISP_GRAD(0x0300),
	FAST_DISP(0x0101),
	DIRTY_DISP(0x0102),
	FAST_GRAD(0x0301);

	final int value;

	ResultType(int value) {
		this.value = value;
	}
}
