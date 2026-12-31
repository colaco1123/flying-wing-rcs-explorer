// Double-precision sin/cos for a freestanding WebAssembly build (no libm).
//
// The polynomial kernels and the Cody-Waite argument reduction follow fdlibm
// (k_sin.c, k_cos.c, e_rem_pio2.c as revised in FreeBSD msun). Original notice:
//
//   Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
//   Developed at SunPro, a Sun Microsystems, Inc. business.
//   Permission to use, copy, modify, and distribute this
//   software is freely granted, provided that this notice
//   is preserved.
//
// The reduction here is the "medium" path, valid for |x| < 2^20 * pi/2
// (about 1.6e6 rad). Physical-optics phases for aircraft-sized models stay far
// below that (2k|r| is about 7.5e4 rad for a 100 m model at 18 GHz). Larger
// arguments are handed to po_sin_big/po_cos_big, which the WebAssembly build
// imports from the host (Math.sin/Math.cos) and the native build takes from libm.
#pragma once
#include <stdint.h>

extern "C" {
double po_sin_big(double x);
double po_cos_big(double x);
}

namespace pomath {

static inline uint32_t hi_word(double x) {
  uint64_t u;
  __builtin_memcpy(&u, &x, 8);
  return (uint32_t)(u >> 32);
}

static inline double ksin(double x, double y, int iy) {
  const double S1 = -1.66666666666666324348e-01, S2 = 8.33333333332248946124e-03,
               S3 = -1.98412698298579493134e-04, S4 = 2.75573137070700676789e-06,
               S5 = -2.50507602534068634195e-08, S6 = 1.58969099521155010221e-10;
  double z = x * x, w = z * z;
  double r = S2 + z * (S3 + z * S4) + z * w * (S5 + z * S6);
  double v = z * x;
  if (iy == 0) return x + v * (S1 + z * r);
  return x - ((z * (0.5 * y - v * r) - y) - v * S1);
}

static inline double kcos(double x, double y) {
  const double C1 = 4.16666666666666019037e-02, C2 = -1.38888888888741095749e-03,
               C3 = 2.48015872894767294178e-05, C4 = -2.75573143513906633035e-07,
               C5 = 2.08757232129817482790e-09, C6 = -1.13596475577881948265e-11;
  double z = x * x, w = z * z;
  double r = z * (C1 + z * (C2 + z * C3)) + w * w * (C4 + z * (C5 + z * C6));
  double hz = 0.5 * z;
  w = 1.0 - hz;
  return w + (((1.0 - w) - hz) + (z * r - x * y));
}

// Reduce x to y0 + y1 in [-pi/4, pi/4], return quadrant n. Requires |x| < 2^20*pi/2.
static inline int rem_pio2(double x, double* y0, double* y1) {
  const double invpio2 = 6.36619772367581382433e-01, pio2_1 = 1.57079632673412561417e+00,
               pio2_1t = 6.07710050650619224932e-11, pio2_2 = 6.07710050630396597660e-11,
               pio2_2t = 2.02226624879595063154e-21, pio2_3 = 2.02226624871116645580e-21,
               pio2_3t = 8.47842766036889956997e-32;
  double fn = __builtin_rint(x * invpio2);
  int n = (int)fn;
  double r = x - fn * pio2_1;
  double w = fn * pio2_1t;
  int j = (int)((hi_word(x) >> 20) & 0x7ff);
  double y = r - w;
  int i = j - (int)((hi_word(y) >> 20) & 0x7ff);
  if (i > 16) {
    double t = r;
    w = fn * pio2_2;
    r = t - w;
    w = fn * pio2_2t - ((t - r) - w);
    y = r - w;
    i = j - (int)((hi_word(y) >> 20) & 0x7ff);
    if (i > 49) {
      t = r;
      w = fn * pio2_3;
      r = t - w;
      w = fn * pio2_3t - ((t - r) - w);
      y = r - w;
    }
  }
  *y0 = y;
  *y1 = (r - y) - w;
  return n;
}

// sin and cos for |x| <= pi/4 (no range reduction).
static inline void sincos_small(double x, double* s, double* c) {
  *s = ksin(x, 0.0, 0);
  *c = kcos(x, 0.0);
}

static const double kMedium = 1.6e6;  // below 2^20*pi/2 = 1647099.3

static inline void sincos(double x, double* s, double* c) {
  double ax = __builtin_fabs(x);
  if (ax <= 0.7853981633974483) {
    if (ax < 7.450580596923828e-09) {  // 2^-27: sin x = x, cos x = 1 to double precision
      *s = x;
      *c = 1.0;
      return;
    }
    *s = ksin(x, 0.0, 0);
    *c = kcos(x, 0.0);
    return;
  }
  if (!(ax < kMedium)) {  // also catches NaN/inf
    *s = po_sin_big(x);
    *c = po_cos_big(x);
    return;
  }
  double y0, y1;
  int n = rem_pio2(x, &y0, &y1);
  double sk = ksin(y0, y1, 1), ck = kcos(y0, y1);
  switch (n & 3) {
    case 0: *s = sk;  *c = ck;  break;
    case 1: *s = ck;  *c = -sk; break;
    case 2: *s = -sk; *c = -ck; break;
    default: *s = -ck; *c = sk; break;
  }
}

static inline double sin(double x) {
  double ax = __builtin_fabs(x);
  if (ax <= 0.7853981633974483) return ax < 7.450580596923828e-09 ? x : ksin(x, 0.0, 0);
  if (!(ax < kMedium)) return po_sin_big(x);
  double y0, y1;
  int n = rem_pio2(x, &y0, &y1);
  switch (n & 3) {
    case 0: return ksin(y0, y1, 1);
    case 1: return kcos(y0, y1);
    case 2: return -ksin(y0, y1, 1);
    default: return -kcos(y0, y1);
  }
}

}  // namespace pomath
