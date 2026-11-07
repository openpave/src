/**************************************************************************

	TEST_FFT.CPP - A test harness for fft.h.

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

	History:
		2008/09/12 - Created by Jeremy Lea <reg@openpave.org>
		2026/09/30 - Zero mean inputs, compensated reference, relative error.

**************************************************************************/

#define _EVENT_IMP
#define _PROGRESS_IMP
#include "event.h"
#include <stdio.h>
#include <math.h>
#include <time.h>
#include "fft.h"

using namespace OP;

static double
myrand()
{
	static int pos = 0;
	static unsigned in[4] = {0,0,0,0};
	static unsigned t[16];
	unsigned x, y, sum;
	int rounds;

	if (!pos) {
		x = 0;
		sum = 0;
		rounds = 3;
		t[1] =t[2] =t[3] =0; t[0] =in[0];
		t[5] =t[6] =t[7] =0; t[4] =in[1];
		t[9] =t[10]=t[11]=0; t[8] =in[2];
		t[13]=t[14]=t[15]=0; t[12]=in[3];
		do {
			sum += 0x9e3779b9; y=x; y+=sum;
			x = (((x) << (5)) | ((x) >> (32 - (5)))); x^=y; y=t[0]; x+=y; y=sum; t[0] =x; y+=x;
			x = (((x) << (7)) | ((x) >> (32 - (7)))); x^=y; y=t[1]; x+=y; y=sum; t[1] =x; y+=x;
			x = (((x) << (9)) | ((x) >> (32 - (9)))); x^=y; y=t[2]; x+=y; y=sum; t[2] =x; y+=x;
			x = (((x) << (13)) | ((x) >> (32 - (13)))); x^=y; y=t[3]; x+=y; y=sum; t[3] =x; y+=x;
			x = (((x) << (5)) | ((x) >> (32 - (5)))); x^=y; y=t[4]; x+=y; y=sum; t[4] =x; y+=x;
			x = (((x) << (7)) | ((x) >> (32 - (7)))); x^=y; y=t[5]; x+=y; y=sum; t[5] =x; y+=x;
			x = (((x) << (9)) | ((x) >> (32 - (9)))); x^=y; y=t[6]; x+=y; y=sum; t[6] =x; y+=x;
			x = (((x) << (13)) | ((x) >> (32 - (13)))); x^=y; y=t[7]; x+=y; y=sum; t[7] =x; y+=x;
			x = (((x) << (5)) | ((x) >> (32 - (5)))); x^=y; y=t[8]; x+=y; y=sum; t[8] =x; y+=x;
			x = (((x) << (7)) | ((x) >> (32 - (7)))); x^=y; y=t[9]; x+=y; y=sum; t[9] =x; y+=x;
			x = (((x) << (9)) | ((x) >> (32 - (9)))); x^=y; y=t[10]; x+=y; y=sum; t[10]=x; y+=x;
			x = (((x) << (13)) | ((x) >> (32 - (13)))); x^=y; y=t[11]; x+=y; y=sum; t[11]=x; y+=x;
			x = (((x) << (5)) | ((x) >> (32 - (5)))); x^=y; y=t[12]; x+=y; y=sum; t[12]=x; y+=x;
			x = (((x) << (7)) | ((x) >> (32 - (7)))); x^=y; y=t[13]; x+=y; y=sum; t[13]=x; y+=x;
			x = (((x) << (9)) | ((x) >> (32 - (9)))); x^=y; y=t[14]; x+=y; y=sum; t[14]=x; y+=x;
			x = (((x) << (13)) | ((x) >> (32 - (13)))); x^=y; y=t[15]; x+=y;
			t[15] = x;
		} while (--rounds);
		if (!++in[0]) if (!++in[1]) if (!++in[2]) ++in[3];
		pos = 16;
	}
	return 0.0000000004656612873077392578125 * double(t[--pos] & 0x7fffffffL);
}

/*
 * Compensated (Neumaier) accumulation for the reference convolutions, so
 * that the reference is accurate to a few ulps rather than sqrt(N) ulps,
 * otherwise its rounding error hides that of the FFT.
 */
static inline void
acc(double & s, double & c, double p)
{
	const double t = s + p;
	c += (fabs(s) >= fabs(p)) ? (s - t) + p : (p - t) + s;
	s = t;
}

template<unsigned N>
void
doitr8()
{
	timeme();

	double x8[N];
	double y8[N];
	double z8[N];
	double c8[N];

	for (unsigned i = 0; i < N; i++) x8[i] = myrand() - 0.5;
	for (unsigned i = 0; i < N; i++) y8[i] = myrand() - 0.5;
	for (unsigned i = 0; i < N; i++) z8[i] = c8[i] = 0;
	for (unsigned i = 0; i < N; i += 2) {
		for (unsigned j = 0; j < N; j += 2) {
			if ((i+j) < N) {
				acc(z8[i+j  ], c8[i+j  ], x8[i  ] * y8[j  ]);
				acc(z8[i+j+1], c8[i+j+1], x8[i  ] * y8[j+1]);
				acc(z8[i+j+1], c8[i+j+1], x8[i+1] * y8[j  ]);
				acc(z8[i+j  ], c8[i+j  ], x8[i+1] * y8[j+1]);
			} else {
				acc(z8[i+j-N+1], c8[i+j-N+1], x8[i  ] * y8[j  ]);
				acc(z8[i+j-N  ], c8[i+j-N  ], x8[i  ] * y8[j+1]);
				acc(z8[i+j-N  ], c8[i+j-N  ], x8[i+1] * y8[j  ]);
				acc(z8[i+j-N+1], c8[i+j-N+1], x8[i+1] * y8[j+1]);
			}
		}
	}
	for (unsigned i = 0; i < N; i++) z8[i] += c8[i];
	fftr<N>(y8);
	fftr_scale<N>(y8);
	fftr<N>(x8);
	fftr_mul<N>(x8,y8);
	fftr_un<N>(x8);

	double diff, error = 0, norm = 0;
	for (unsigned i = 0; i < N; i++) {
		diff = x8[i] - z8[i]; error += diff * diff; norm += z8[i] * z8[i];
	}
	printf("%6d r8 %.3e ",N,sqrt(error/norm));
	timeme("\n");
}

template<unsigned N>
void
doitc8()
{
	timeme();

	complex x8[N];
	complex y8[N];
	complex z8[N];
	complex c8[N];

	for (unsigned i = 0; i < N; i++) x8[i].re = myrand() - 0.5;
	for (unsigned i = 0; i < N; i++) x8[i].im = myrand() - 0.5;
	for (unsigned i = 0; i < N; i++) y8[i].re = myrand() - 0.5;
	for (unsigned i = 0; i < N; i++) y8[i].im = myrand() - 0.5;
	for (unsigned i = 0; i < N; i++) z8[i].re = c8[i].re = 0;
	for (unsigned i = 0; i < N; i++) z8[i].im = c8[i].im = 0;
	for (unsigned i = 0; i < N; i++) {
		for (unsigned j = 0; j < N; j++) {
			acc(z8[(i + j) & (N - 1)].re, c8[(i + j) & (N - 1)].re, x8[i].re * y8[j].re);
			acc(z8[(i + j) & (N - 1)].im, c8[(i + j) & (N - 1)].im, x8[i].re * y8[j].im);
			acc(z8[(i + j) & (N - 1)].im, c8[(i + j) & (N - 1)].im, x8[i].im * y8[j].re);
			acc(z8[(i + j) & (N - 1)].re, c8[(i + j) & (N - 1)].re, -(x8[i].im * y8[j].im));
		}
	}
	for (unsigned i = 0; i < N; i++) z8[i].re += c8[i].re, z8[i].im += c8[i].im;
	fftc<N>(y8);
	fftc_scale<N>(y8);
	fftc<N>(x8);
	fftc_mul<N>(x8,y8);
	fftc_un<N>(x8);

	double diff, error = 0, norm = 0;
	for (unsigned i = 0; i < N; i++) {
		diff = x8[i].re - z8[i].re; error += diff * diff;
		diff = x8[i].im - z8[i].im; error += diff * diff;
		norm += z8[i].re * z8[i].re + z8[i].im * z8[i].im;
	}
	printf("%6d c8 %.3e ",N,sqrt(error/norm));
	timeme("\n");
}

/*
 * Check the index tables: a complex exponential at bin k must land at
 * position fft_index<N>.pos[k] with magnitude N and nothing elsewhere.
 */
template<unsigned N>
void
checkidx()
{
	timeme();

	complex x8[N];
	double worst = 0;

	for (unsigned k = 0; k < N; k += (N > 1024 ? N/1024 : 1)) {
		for (unsigned n = 0; n < N; n++) {
			const double t = 2*M_PI*double((k*n) % N)/N;
			x8[n].re = cos(t); x8[n].im = sin(t);
		}
		fftc<N>(x8);
		const unsigned p = fft_index<N>.pos[k];
		if (fft_index<N>.bin[p] != k)
			printf("bin/pos mismatch at %u! ",k);
		x8[p].re -= N;
		for (unsigned n = 0; n < N; n++)
			worst = std::max(worst,fabs(x8[n].re) + fabs(x8[n].im));
	}
	printf("%6d idx %.3e ",N,worst/N);
	timeme("\n");
}

template<unsigned R, unsigned C>
void
doitc2()
{
	timeme();

	constexpr unsigned N = R*C;
	complex x8[N];
	complex y8[N];
	complex z8[N];
	complex c8[N];

	for (unsigned i = 0; i < N; i++) x8[i].re = myrand() - 0.5;
	for (unsigned i = 0; i < N; i++) x8[i].im = myrand() - 0.5;
	for (unsigned i = 0; i < N; i++) y8[i].re = myrand() - 0.5;
	for (unsigned i = 0; i < N; i++) y8[i].im = myrand() - 0.5;
	for (unsigned i = 0; i < N; i++) z8[i].re = c8[i].re = 0;
	for (unsigned i = 0; i < N; i++) z8[i].im = c8[i].im = 0;
	for (unsigned i = 0; i < N; i++) {
		const unsigned ir = i / C, ic = i % C;
		for (unsigned j = 0; j < N; j++) {
			const unsigned jr = j / C, jc = j % C;
			const unsigned k = ((ir + jr) % R)*C + (ic + jc) % C;
			acc(z8[k].re, c8[k].re, x8[i].re * y8[j].re);
			acc(z8[k].im, c8[k].im, x8[i].re * y8[j].im);
			acc(z8[k].im, c8[k].im, x8[i].im * y8[j].re);
			acc(z8[k].re, c8[k].re, -(x8[i].im * y8[j].im));
		}
	}
	for (unsigned i = 0; i < N; i++) z8[i].re += c8[i].re, z8[i].im += c8[i].im;
	fftc2<R,C>(y8);
	fftc2_scale<R,C>(y8);
	fftc2<R,C>(x8);
	fftc2_mul<R,C>(x8,y8);
	fftc2_un<R,C>(x8);

	double diff, error = 0, norm = 0;
	for (unsigned i = 0; i < N; i++) {
		diff = x8[i].re - z8[i].re; error += diff * diff;
		diff = x8[i].im - z8[i].im; error += diff * diff;
		norm += z8[i].re * z8[i].re + z8[i].im * z8[i].im;
	}
	printf("%3dx%-3d c2 %.3e ",R,C,sqrt(error/norm));
	timeme("\n");
}

int
main()
{
	checkidx<2>();
	checkidx<4>();
	checkidx<8>();
	checkidx<16>();
	checkidx<32>();
	checkidx<64>();
	checkidx<128>();
	checkidx<256>();
	checkidx<512>();
	checkidx<1024>();
	checkidx<2048>();
	checkidx<4096>();
	checkidx<8192>();
	doitc2<2,4>();
	doitc2<8,16>();
	doitc2<32,8>();
	doitc2<64,64>();
	doitc2<128,32>();
	doitr8<2>();
	doitc8<2>();
	doitr8<4>();
	doitc8<4>();
	doitr8<8>();
	doitc8<8>();
	doitr8<16>();
	doitc8<16>();
	doitr8<32>();
	doitc8<32>();
	doitr8<64>();
	doitc8<64>();
	doitr8<128>();
	doitc8<128>();
	doitr8<256>();
	doitc8<256>();
	doitr8<512>();
	doitc8<512>();
	doitr8<1024>();
	doitc8<1024>();
	doitr8<2048>();
	doitc8<2048>();
	doitr8<4096>();
	doitc8<4096>();
	doitr8<8192>();
	doitc8<8192>();
	return 0;
}
