/**************************************************************************

	FFT.H - Templated Fast Fourier Transform functions

	The contents of this file are subject to the Academic Development
	and Distribution License Version 1.0 (the "License"); you may not
	use this file except in compliance with the License.  You should
	have received a copy of the License with this file.  If you did not
	then please contact whoever distributed this file too you, since
	they may be in violation of the License, and this may affect your
	rights under the License.

	Software distributed under the License is distributed on an "AS IS"
	basis, WITHOUT WARRANTY OF ANY KIND, either express or implied. See
	the License for the specific language governing rights and
	limitations under the License.

	The Initial Developer of the Original Software is Jeremy Lea.

	Portions Copyright (C) 2006-2026 OpenPave.org.

	Contributor(s): Jeremy Lea <reg@openpave.org>.

	Purpose:
		This header file implements some basic templated FFT functions,
		which allow one to perform forward and inverse FFTs, and
		convolutions.  They are templated to use a fixed size, so one must
		know the size of FFT you are planning on doing at compile time.

	Design:
		These are based on DJBFFT, which is in the public domain.  The code
		has been converted to use templates, so it is more generic, while
		still being about as fast.

	History:
		2008/09/12 - Initial check-in.
		2026/09/30 - Compile time twiddle tables replace the sin/cos recurrence.

**************************************************************************/

#ifndef __FFT_H
#define __FFT_H

#include <mathplus.h>

namespace OP {

typedef struct {
	double re;
	double im;
} complex;

/*
 * Compile time twiddle factors.  Each stage of size N needs cos and sin of
 * 2*pi*i/N for i in [0,N/8], so the argument never exceeds pi/4 and a
 * short Taylor series in Horner form converges to full double precision
 * (the truncation error at pi/4 is below 1e-24).
 * The angle is formed as a double-double (pi is split so that the high
 * part times i is exact) and the low part is folded in with a first order
 * correction, so the twiddles are not polluted by argument rounding.
 * Building them at compile time avoids the error growth of the sin/cos
 * recurrence that was used before, which grew like sqrt(N).
 *
 * The tables are evaluated as constant expressions, so they are subject to
 * the compiler's constexpr step limit.  With the defaults, MSVC and clang
 * manage N up to 65536; larger sizes need /constexpr:steps (MSVC) or
 * -fconstexpr-steps (clang).  GCC's default limit is much higher.
 */
constexpr double
fft_sin(double x) noexcept
{
	const double x2 = x*x;
	double s = 1.0;
	for (unsigned m = 22; m >= 2; m -= 2)
		s = 1.0 - x2/(m*(m+1))*s;
	return x*s;
}
constexpr double
fft_cos(double x) noexcept
{
	const double x2 = x*x;
	double s = 1.0;
	for (unsigned m = 22; m >= 2; m -= 2)
		s = 1.0 - x2/(m*(m-1))*s;
	return s;
}
constexpr double FFT_PI_HI = 0x1.921FB54p+1;   // pi to 29 bits
constexpr double FFT_PI_LO = (M_PI - FFT_PI_HI) + 1.2246467991473531772e-16;

template<unsigned N>
struct fft_twiddles {
	complex w[N/8+1];
	constexpr fft_twiddles() noexcept : w() {
		for (unsigned i = 0; i <= N/8; i++) {
			const double f = 2.0*i/N;             // exact
			const double xh = FFT_PI_HI*f;        // exact for i < 2^24
			const double xl = FFT_PI_LO*f;
			const double s = fft_sin(xh), c = fft_cos(xh);
			w[i].re = c - xl*s;
			w[i].im = s + xl*c;
		}
	}
};
template<unsigned N>
inline constexpr fft_twiddles<N> fft_twiddle{};

/*
 * Output ordering.  The split radix recursion leaves the complex transform
 * in a permuted order: the first half of the array holds the even bins (as
 * a transform of size N/2, recursively), the third quarter holds the bins
 * 4k+3 (shifted down by one, so sub-bin k holds bin 4k-1 mod N, because
 * the twiddle applied is exp(+2 pi i n/N) rather than exp(-6 pi i n/N))
 * and the last quarter holds the bins 4k+1.  fft_index<N>.bin[p] gives the
 * frequency bin stored at position p and fft_index<N>.pos[k] gives the
 * position of bin k, so that transfer functions can be applied in the
 * frequency domain.  Bins run from 0 to N-1, with bins above N/2 being the
 * negative frequencies; fft_freq<N>(p) returns the signed frequency.
 * The real transforms use a packed layout which is not covered here.
 */
template<unsigned N>
struct fft_indices {
	unsigned bin[N];
	unsigned pos[N];
	static constexpr void fill(unsigned * b, unsigned n, unsigned base,
			unsigned step) noexcept {
		if (n == 1) {
			b[0] = base % N;
		} else if (n == 2) {
			b[0] = base % N;
			b[1] = (base + step) % N;
		} else {
			fill(b,       n/2, base,          2*step);
			fill(b+n/2,   n/4, base + N - step, 4*step);
			fill(b+3*n/4, n/4, base +   step, 4*step);
		}
	}
	constexpr fft_indices() noexcept : bin(), pos() {
		fill(bin, N, 0, 1);
		for (unsigned p = 0; p < N; p++)
			pos[bin[p]] = p;
	}
};
template<unsigned N>
inline constexpr fft_indices<N> fft_index{};

template<unsigned N>
constexpr int
fft_freq(unsigned p) noexcept
{
	const unsigned k = fft_index<N>.bin[p];
	return (k < N/2 ? int(k) : int(k) - int(N));
}

inline void
TRANSFORM(complex & a0, complex & a1, complex & a2, complex & a3,
		const double & wr,const double & wi) noexcept
{
	double t1, t2, t3, t4, t5, t6, t7, t8;
	t1 = a0.re - a2.re;
	t2 = a0.im - a2.im;
	t3 = a1.re - a3.re;
	t4 = a1.im - a3.im;
	a0.re += a2.re;
	a0.im += a2.im;
	a1.re += a3.re;
	a1.im += a3.im;
	t5 = t1 - t4;
	t6 = t2 + t3;
	t7 = t1 + t4;
	t8 = t2 - t3;
	a2.re = t5 * wr - t6 * wi;
	a2.im = t6 * wr + t5 * wi;
	a3.re = t7 * wr + t8 * wi;
	a3.im = t8 * wr - t7 * wi;
}

template<unsigned N>
inline void
fftc(complex * a) noexcept
{
	constexpr unsigned n = N/8;
	TRANSFORM(a[0],a[2*n],a[4*n],a[6*n],1.0,0.0);
	TRANSFORM(a[n],a[3*n],a[5*n],a[7*n],M_SQRT1_2,M_SQRT1_2);
	const complex * w = fft_twiddle<N>.w;
	for (unsigned i = 1; i < n; i++) {
		TRANSFORM(a[    i],a[2*n+i],a[4*n+i],a[6*n+i],w[i].re,w[i].im);
		TRANSFORM(a[2*n-i],a[4*n-i],a[6*n-i],a[8*n-i],w[i].im,w[i].re);
	}
	fftc<N/2>(a);
	fftc<N/4>(a+  N/2);
	fftc<N/4>(a+3*N/4);
}
template<>
inline void
fftc<2>(complex * a) noexcept
{
	const double t0 = a[0].re - a[1].re, t1 = a[0].im - a[1].im;
	a[0].re += a[1].re; a[0].im += a[1].im;
	a[1].re  = t0;      a[1].im  = t1;
}
template<>
inline void
fftc<4>(complex * a) noexcept
{
	TRANSFORM(a[0],a[1],a[2],a[3],1.0,0.0);
	fftc<2>(a);
}

inline void
R(double & a0, double & a1, double & b0, double & b1,
		const double & wr, const double & wi) noexcept
{
	double t1, t2, t3, t4;
	t1 = a0 - a1;
	t2 = b0 - b1;
	t3 = a0 + a1;
	t4 = b0 + b1;
	b0 = t1 * wr - t2 * wi;
	b1 = t2 * wr + t1 * wi;
	a0 = t3;
	a1 = t4;
}

template<unsigned N>
inline void
fftr(double * a) noexcept
{
	constexpr unsigned n = N/8;
	R(a[  0],a[    1],a[4*n],a[4*n+1],1.0,0.0);
	R(a[2*n],a[2*n+1],a[6*n],a[6*n+1],M_SQRT1_2,M_SQRT1_2);
	const complex * w = fft_twiddle<N>.w;
	for (unsigned i = 1; i < n; i++) {
		R(a[    2*i],a[    1+2*i],a[4*n+2*i],a[4*n+1+2*i],w[i].re,w[i].im);
		R(a[4*n-2*i],a[4*n+1-2*i],a[8*n-2*i],a[8*n+1-2*i],w[i].im,w[i].re);
	}
	fftr<N/2>(a);
	fftc<N/4>(reinterpret_cast<complex *>(a+N/2));
}
template<>
inline void
fftr<2>(double * a) noexcept
{
	const double t1 = a[0] + a[1], t2 = a[0] - a[1];
	a[0] = t1; a[1] = t2;
}
template<>
inline void
fftr<4>(double * a) noexcept
{
	R(a[0],a[1],a[2],a[3],1.0,0.0);
	fftr<2>(a);
}

inline void
UNTRANSFORM(complex & a0, complex & a1, complex & a2, complex & a3,
		const double & wr, const double & wi) noexcept
{
	double t1, t2, t3, t4, t5, t6, t7, t8;
	t5 = a2.re * wr + a2.im * wi;
	t6 = a2.im * wr - a2.re * wi;
	t7 = a3.re * wr - a3.im * wi;
	t8 = a3.im * wr + a3.re * wi;
	t1 = t5 + t7;
	t2 = t6 + t8;
	t3 = t6 - t8;
	t4 = t7 - t5;
	a2.re = a0.re - t1;
	a2.im = a0.im - t2;
	a3.re = a1.re - t3;
	a3.im = a1.im - t4;
	a0.re += t1;
	a0.im += t2;
	a1.re += t3;
	a1.im += t4;
}

template<unsigned N>
inline void
fftc_un(complex * a) noexcept
{
	fftc_un<N/2>(a);
	fftc_un<N/4>(a+  N/2);
	fftc_un<N/4>(a+3*N/4);
	constexpr unsigned n = N/8;
	UNTRANSFORM(a[0],a[2*n],a[4*n],a[6*n],1.0,0.0);
	UNTRANSFORM(a[n],a[3*n],a[5*n],a[7*n],M_SQRT1_2,M_SQRT1_2);
	const complex * w = fft_twiddle<N>.w;
	for (unsigned i = 1; i < n; i++) {
		UNTRANSFORM(a[    i],a[2*n+i],a[4*n+i],a[6*n+i],w[i].re,w[i].im);
		UNTRANSFORM(a[2*n-i],a[4*n-i],a[6*n-i],a[8*n-i],w[i].im,w[i].re);
	}
}
template<>
inline void
fftc_un<2>(complex * a) noexcept
{
	const double t0 = a[0].re - a[1].re, t1 = a[0].im - a[1].im;
	a[0].re += a[1].re; a[0].im += a[1].im;
	a[1].re  = t0;      a[1].im  = t1;
}
template<>
inline void
fftc_un<4>(complex *a) noexcept
{
	fftc_un<2>(a);
	UNTRANSFORM(a[0],a[1],a[2],a[3],1.0,0.0);
}

inline void
V(double & a0, double & a1, double & b0, double & b1,
		const double & wr, const double & wi) noexcept
{
	double t1, t2, t3, t4, t5, t6;
	t5 = b0 * wr + b1 * wi;
	t6 = b1 * wr - b0 * wi;
	t1 = a0 + t5;
	t2 = a0 - t5;
	t3 = a1 + t6;
	t4 = a1 - t6;
	a0 = t1;
	a1 = t2;
	b0 = t3;
	b1 = t4;
}

template<unsigned N>
inline void
fftr_un(double * a) noexcept
{
	fftc_un<N/4>(reinterpret_cast<complex *>(a + N/2));
	fftr_un<N/2>(a);
	constexpr unsigned n = N/8;
	V(a[  0],a[    1],a[4*n],a[4*n+1],1.0,0.0);
	V(a[2*n],a[2*n+1],a[6*n],a[6*n+1],M_SQRT1_2,M_SQRT1_2);
	const complex * w = fft_twiddle<N>.w;
	for (unsigned i = 1; i < n; i++) {
		V(a[    2*i],a[    1+2*i],a[4*n+2*i],a[4*n+1+2*i],w[i].re,w[i].im);
		V(a[4*n-2*i],a[4*n+1-2*i],a[8*n-2*i],a[8*n+1-2*i],w[i].im,w[i].re);
	}
}
template<>
inline void
fftr_un<2>(double * a) noexcept
{
	const double t1 = a[0] + a[1], t2 = a[0] - a[1];
	a[0] = t1; a[1] = t2;
}
template<>
inline void
fftr_un<4>(double * a) noexcept
{
	fftr_un<2>(a);
	V(a[0],a[1],a[2],a[3],1.0,0.0);
}

template<unsigned N>
inline void
fftc_scale(complex * a) noexcept
{
	const double n = 1.0/N;
	for (unsigned i = 0; i < N; i++)
		a[i].re *= n, a[i].im *= n;
}

/* n even, n >= 2 */
template<unsigned N>
inline void
fftr_scale(double * a) noexcept
{
	a[0] /= N; a[1] /= N;
	const double n = 2.0/N;
	for (unsigned i = 2; i < N; i++)
		a[i] *= n;
}

template<unsigned N>
inline void
fftc_mul(complex * a, const complex * b) noexcept
{
	for (unsigned i = 0; i < N; i++) {
		const double t1 = a[i].re, t2 = a[i].im;
		a[i].re = t1 * b[i].re - t2 * b[i].im;
		a[i].im = t1 * b[i].im + t2 * b[i].re;
	}
}

template<unsigned N>
inline void
fftr_mul(double * a, const double * b) noexcept
{
	double t0 = a[0]*b[0], t1 = a[1]*b[1];
	fftc_mul<N/2>(reinterpret_cast<complex *>(a),
	              reinterpret_cast<const complex *>(b));
	a[0] = t0; a[1] = t1;
}
template<>
inline void
fftr_mul<2>(double * a, const double * b) noexcept
{
	a[0] *= b[0];
	a[1] *= b[1];
}

/*
 * Two dimensional complex transforms of an R by C array stored row major,
 * so element (r,c) is a[r*C+c].  The rows are transformed in place and
 * then each column is gathered into a buffer on the stack, transformed and
 * scattered back.  The output is permuted in both directions, so position
 * (pr,pc) holds bins (fft_index<R>.bin[pr],fft_index<C>.bin[pc]).  Since
 * the permutation is separable, pointwise products and scaling are just the
 * one dimensional versions applied to all R*C elements.
 */
template<unsigned R, unsigned C>
inline void
fftc2(complex * a) noexcept
{
	for (unsigned r = 0; r < R; r++)
		fftc<C>(a + r*C);
	complex t[R];
	for (unsigned c = 0; c < C; c++) {
		for (unsigned r = 0; r < R; r++)
			t[r] = a[r*C+c];
		fftc<R>(t);
		for (unsigned r = 0; r < R; r++)
			a[r*C+c] = t[r];
	}
}

template<unsigned R, unsigned C>
inline void
fftc2_un(complex * a) noexcept
{
	complex t[R];
	for (unsigned c = 0; c < C; c++) {
		for (unsigned r = 0; r < R; r++)
			t[r] = a[r*C+c];
		fftc_un<R>(t);
		for (unsigned r = 0; r < R; r++)
			a[r*C+c] = t[r];
	}
	for (unsigned r = 0; r < R; r++)
		fftc_un<C>(a + r*C);
}

template<unsigned R, unsigned C>
inline void
fftc2_scale(complex * a) noexcept
{
	fftc_scale<R*C>(a);
}

template<unsigned R, unsigned C>
inline void
fftc2_mul(complex * a, const complex * b) noexcept
{
	fftc_mul<R*C>(a,b);
}

} // namespace OP

#endif // FFT_H
