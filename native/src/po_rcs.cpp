// Physical-optics RCS kernels, ported from po.js. Loop structure, branch
// thresholds and summation order follow the JavaScript so the two agree to
// rounding; the facet integral takes its phases from shared vertex phasors (see
// tri_ft below) and sin/cos come from po_math.h.
#include "po_rcs.h"

#include <stdint.h>

#include "po_math.h"

namespace {

const double kPi = 3.14159265358979323846;

inline double poly_area(const double* P, int nv) {
  double a = 0;
  for (int i = 0; i < nv; i++) {
    const double* p = P + 2 * i;
    const double* q = P + 2 * ((i + 1) % nv);
    a += p[0] * q[1] - q[0] * p[1];
  }
  return a / 2;
}

// Gordon closed form for one triangle; see triFT in po.js.
//
// The edge sum is the same as in the JavaScript,
//   I = (j/p2) * sum_e s_e * sinc(u_e) * exp(j q.m_e),
// with u_e = q.(r_b - r_a)/2 and q.m_e = q.(r_a + r_b)/2. The JavaScript takes
// a sin and a sin/cos of large arguments for every edge. Here every phase is
// built from the vertex phasors E_v = exp(j q.r_v), which the sweep computes once
// per vertex and shares between all triangles meeting there:
//   |u| >= 0.5:  sinc(u) exp(j q.m) = (E_b - E_a) / (2j u)
//   |u| <  0.5:  sinc(u) exp(j q.m) = sinc(u) * E_a * exp(j u)
// The first form needs no transcendental call at all. Its rounding error is
// ulp(q.r)/|u|, so it is only used where |u| is not small; the second form needs
// sin/cos of |u| < 0.5 only, which is a short polynomial with no range reduction.
// E is 6 doubles: re/im of the phasors at vertices 0, 1, 2 of this triangle.
inline void tri_ft(const double* T, int o, double qx, double qy, double qz, const double* E[3],
                   double* out_re, double* out_im) {
  const double nx = T[o], ny = T[o + 1], nz = T[o + 2];
  const double qn = qx * nx + qy * ny + qz * nz, qq = qx * qx + qy * qy + qz * qz,
               p2 = qq - qn * qn, A = T[o + 12];
  if (p2 < 1e-10 * qq + 1e-14) {  // specular: in-plane phase is constant
    const double cx = (T[o + 3] + T[o + 6] + T[o + 9]) / 3,
                 cy = (T[o + 4] + T[o + 7] + T[o + 10]) / 3,
                 cz = (T[o + 5] + T[o + 8] + T[o + 11]) / 3;
    double s, c;
    pomath::sincos(qx * cx + qy * cy + qz * cz, &s, &c);
    *out_re = A * c;
    *out_im = A * s;
    return;
  }
  // Edge vectors a_e = r_{e+1} - r_e; the third is minus the sum of the first two.
  // s_e = n.(q x a_e) = (n x q).a_e and u_e = q.a_e/2, so both are sums of the
  // first two edges' values with the sign flipped for the closing edge.
  const double* r0 = T + o + 3;
  const double a0x = r0[3] - r0[0], a0y = r0[4] - r0[1], a0z = r0[5] - r0[2];
  const double a1x = r0[6] - r0[3], a1y = r0[7] - r0[4], a1z = r0[8] - r0[5];
  const double wx = ny * qz - nz * qy, wy = nz * qx - nx * qz, wz = nx * qy - ny * qx;
  double sv[3], uv[3];
  sv[0] = wx * a0x + wy * a0y + wz * a0z;
  sv[1] = wx * a1x + wy * a1y + wz * a1z;
  sv[2] = -(sv[0] + sv[1]);
  uv[0] = (qx * a0x + qy * a0y + qz * a0z) / 2;
  uv[1] = (qx * a1x + qy * a1y + qz * a1z) / 2;
  uv[2] = -(uv[0] + uv[1]);
  double tr = 0, ti = 0;
  for (int e = 0; e < 3; e++) {
    const double s = sv[e], u = uv[e];
    const double* Ea = E[e];
    const double* Eb = E[e == 2 ? 0 : e + 1];
    if (__builtin_fabs(u) >= 0.5) {
      const double h = 0.5 * s / u;
      tr += h * (Eb[1] - Ea[1]);
      ti += h * (Ea[0] - Eb[0]);
    } else {
      double su, cu;
      pomath::sincos_small(u, &su, &cu);
      const double m = s * (__builtin_fabs(u) < 1e-9 ? 1 : su / u);
      tr += m * (Ea[0] * cu - Ea[1] * su);
      ti += m * (Ea[0] * su + Ea[1] * cu);
    }
  }
  const double ip = 1 / p2;
  *out_re = ti * ip;
  *out_im = -tr * ip;
}

// Phasor of vertex v for the current look direction, computed on first use.
struct PhasorCache {
  const double* V;
  double* E;     // 2 per vertex
  int* stamp;    // look-direction id that E[v] belongs to
  int id;
  inline const double* get(int v, double qx, double qy, double qz) {
    double* e = E + 2 * v;
    if (stamp[v] != id) {
      const double* r = V + 3 * v;
      pomath::sincos(qx * r[0] + qy * r[1] + qz * r[2], e + 1, e);
      stamp[v] = id;
    }
    return e;
  }
};

inline uint64_t hash3(const double* p) {
  uint64_t h = 0x9e3779b97f4a7c15ull;
  for (int k = 0; k < 3; k++) {
    uint64_t b;
    __builtin_memcpy(&b, p + k, 8);
    h ^= b + 0x9e3779b97f4a7c15ull + (h << 6) + (h >> 2);
    h *= 0xff51afd7ed558ccdull;
    h ^= h >> 33;
  }
  return h;
}

inline bool same3(const double* a, const double* b) {  // bitwise, consistent with hash3
  for (int k = 0; k < 3; k++) {
    uint64_t x, y;
    __builtin_memcpy(&x, a + k, 8);
    __builtin_memcpy(&y, b + k, 8);
    if (x != y) return false;
  }
  return true;
}

}  // namespace

extern "C" {

void po_tri_ft(const double* T, int t, double qx, double qy, double qz, double* out) {
  const int o = t * 13;
  double ph[3][2];
  const double* E[3] = {ph[0], ph[1], ph[2]};
  for (int v = 0; v < 3; v++) {
    const double* r = T + o + 3 + 3 * v;
    pomath::sincos(qx * r[0] + qy * r[1] + qz * r[2], &ph[v][1], &ph[v][0]);
  }
  tri_ft(T, o, qx, qy, qz, E, out, out + 1);
}

int po_mesh_index(const double* T, int nt, int* tri_v, double* V, uint32_t* table, int cap) {
  // cap must be a power of two larger than 3*nt
  for (int i = 0; i < cap; i++) table[i] = 0;
  const uint32_t mask = (uint32_t)cap - 1;
  int nv = 0;
  for (int t = 0; t < nt; t++) {
    for (int k = 0; k < 3; k++) {
      const double* p = T + t * 13 + 3 + 3 * k;
      uint32_t h = (uint32_t)hash3(p) & mask;
      for (;;) {
        const uint32_t slot = table[h];
        if (!slot) {
          V[3 * nv] = p[0];
          V[3 * nv + 1] = p[1];
          V[3 * nv + 2] = p[2];
          table[h] = (uint32_t)(nv + 1);
          tri_v[3 * t + k] = nv++;
          break;
        }
        if (same3(V + 3 * (slot - 1), p)) {
          tri_v[3 * t + k] = (int)slot - 1;
          break;
        }
        h = (h + 1) & mask;
      }
    }
  }
  return nv;
}

void po_poly_ft(const double* P, int nv, double px, double py, double scale, double* out) {
  const double p2 = px * px + py * py;
  if (p2 * scale * scale < 1e-10) {
    out[0] = poly_area(P, nv);
    out[1] = 0;
    return;
  }
  double tr = 0, ti = 0;
  for (int i = 0; i < nv; i++) {
    const double* a = P + 2 * i;
    const double* b = P + 2 * ((i + 1) % nv);
    const double ax = b[0] - a[0], ay = b[1] - a[1];
    if (ax == 0 && ay == 0) continue;
    const double cx = (a[0] + b[0]) / 2, cy = (a[1] + b[1]) / 2;
    const double s = px * ay - py * ax, u = (px * ax + py * ay) / 2;
    const double sc = __builtin_fabs(u) < 1e-9 ? 1 : pomath::sin(u) / u;
    const double arg = px * cx + py * cy, m = s * sc;
    double sn, cs;
    pomath::sincos(arg, &sn, &cs);
    tr += m * cs;
    ti += m * sn;
  }
  out[0] = ti / p2;
  out[1] = -tr / p2;
}

double po_plate_rcs(const double* P, int nv, double lam, double el, double phi, double scale) {
  const double k = 2 * kPi / lam;
  double se, ce, sp, cp;
  pomath::sincos(el, &se, &ce);
  pomath::sincos(phi, &sp, &cp);
  const double c = 2 * k * ce;
  double F[2];
  po_poly_ft(P, nv, c * cp, c * sp, scale, F);
  return 4 * kPi / (lam * lam) * se * se * (F[0] * F[0] + F[1] * F[1]);
}

void po_plate_sweep(const double* P, int nv, double lam, double el, int N, double scale,
                    double* out) {
  for (int i = 0; i < N; i++) out[i] = po_plate_rcs(P, nv, lam, el, i * 2 * kPi / N, scale);
}

void po_sweep3d(const double* T, int nt, const int* tri_v, const double* V, int nv,
                const int* part, int np, double lam, double el, const double* frame, int i0,
                int i1, int N, int two, double* out, double* acc, double* pacc, double* cnt,
                double* scratch, int* stamp) {
  const double *F = frame, *U = frame + 3, *Rt = frame + 6;
  const double k = 2 * kPi / lam;
  double se, ce;
  pomath::sincos(el, &se, &ce);
  double* pre = scratch;
  double* pim = scratch + np;
  PhasorCache pc{V, scratch + 2 * np, stamp, 0};
  for (int v = 0; v < nv; v++) stamp[v] = -1;
  for (int p = 0; p < np; p++) pre[p] = pim[p] = 0;
  for (int i = i0; i < i1; i++) {
    const double az = (double)i * 360 / N, ph = (double)i * 2 * kPi / N;
    double s, c;
    pomath::sincos(ph, &s, &c);
    const int sec = (az <= 30 || az >= 330) ? 0
                    : ((az >= 60 && az <= 120) || (az >= 240 && az <= 300)) ? 1
                    : (az >= 150 && az <= 210) ? 2
                                               : -1;
    const double kx = ce * (c * F[0] + s * Rt[0]) + se * U[0],
                 ky = ce * (c * F[1] + s * Rt[1]) + se * U[1],
                 kz = ce * (c * F[2] + s * Rt[2]) + se * U[2];
    const double qx = 2 * k * kx, qy = 2 * k * ky, qz = 2 * k * kz;
    pc.id = i;
    double re = 0, im = 0;
    double* acc_all = acc + 3 * (long)nt;
    double* acc_sec = sec >= 0 ? acc + sec * (long)nt : nullptr;
    for (int t = 0; t < nt; t++) {
      const int o = t * 13;
      double nk = T[o] * kx + T[o + 1] * ky + T[o + 2] * kz;
      if (nk <= 0) {
        if (!two) continue;
        nk = -nk;
        if (nk == 0) continue;
      }
      const int* tv = tri_v + 3 * t;
      const double* E[3] = {pc.get(tv[0], qx, qy, qz), pc.get(tv[1], qx, qy, qz),
                            pc.get(tv[2], qx, qy, qz)};
      double fr, fi;
      tri_ft(T, o, qx, qy, qz, E, &fr, &fi);
      const double cr = nk * fr, ci = nk * fi;
      re += cr;
      im += ci;
      const double e = (cr * cr + ci * ci) / T[o + 12];
      acc_all[t] += e;
      if (acc_sec) acc_sec[t] += e;
      const int p = part[t];
      pre[p] += cr;
      pim[p] += ci;
    }
    for (int p = 0; p < np; p++) {
      const double e = pre[p] * pre[p] + pim[p] * pim[p];
      pacc[3 * np + p] += e;
      if (sec >= 0) pacc[sec * np + p] += e;
      pre[p] = 0;
      pim[p] = 0;
    }
    cnt[3]++;
    if (sec >= 0) cnt[sec]++;
    out[i - i0] = 4 * kPi / (lam * lam) * (re * re + im * im);
  }
}

void po_facet_field(const double* T, int nt, const int* tri_v, const double* V, int nv,
                    const int* part, int np, double lam, const double* kk, int two, double* fac,
                    double* parts, double* scratch, int* stamp) {
  const double k = 2 * kPi / lam;
  const double qx = 2 * k * kk[0], qy = 2 * k * kk[1], qz = 2 * k * kk[2];
  double* pre = scratch;
  double* pim = scratch + np;
  PhasorCache pc{V, scratch + 2 * np, stamp, 0};
  for (int v = 0; v < nv; v++) stamp[v] = -1;
  for (int p = 0; p < np; p++) pre[p] = pim[p] = 0;
  for (int t = 0; t < nt; t++) {
    fac[t] = 0;
    const int o = t * 13;
    double nk = T[o] * kk[0] + T[o + 1] * kk[1] + T[o + 2] * kk[2];
    if (nk <= 0) {
      if (!two) continue;
      nk = -nk;
    }
    const int* tv = tri_v + 3 * t;
    const double* E[3] = {pc.get(tv[0], qx, qy, qz), pc.get(tv[1], qx, qy, qz),
                          pc.get(tv[2], qx, qy, qz)};
    double fr, fi;
    tri_ft(T, o, qx, qy, qz, E, &fr, &fi);
    const double cr = nk * fr, ci = nk * fi;
    fac[t] = (cr * cr + ci * ci) / T[o + 12];
    const int p = part[t];
    pre[p] += cr;
    pim[p] += ci;
  }
  for (int p = 0; p < np; p++) parts[p] = 4 * kPi / (lam * lam) * (pre[p] * pre[p] + pim[p] * pim[p]);
}

}  // extern "C"
