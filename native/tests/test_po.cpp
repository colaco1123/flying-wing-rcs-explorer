// Native unit tests for the PO kernels: math accuracy, closed-form facet and
// polygon integrals against quadrature, analytic plate RCS, and the cases from
// validation/ (test_plate.js, test_facet.js, tIc.js, tcmp.js, the cube check in
// the README). Self-contained: no test framework.
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#include <vector>

#include "po_math.h"
#include "po_rcs.h"

static int g_fail = 0, g_checks = 0;
#define CHECK(cond, ...)                                    \
  do {                                                      \
    g_checks++;                                             \
    if (!(cond)) {                                          \
      g_fail++;                                             \
      fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__);  \
      fprintf(stderr, __VA_ARGS__);                         \
      fprintf(stderr, "\n");                                \
    }                                                       \
  } while (0)

static const double PI = 3.14159265358979323846;

typedef double V3[3];

// ---------- geometry helpers ----------
struct Mesh {
  std::vector<double> T;
  std::vector<int> part;
  int np = 1;
  int nt() const { return (int)part.size(); }
  void add(const double* a, const double* b, const double* c, int p = 0, bool keep_tiny = false) {
    double u[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]}, w[3] = {c[0] - a[0], c[1] - a[1], c[2] - a[2]};
    double n[3] = {u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]};
    double L = sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    if (L < 1e-14 && !keep_tiny) return;
    T.insert(T.end(), {n[0] / L, n[1] / L, n[2] / L, a[0], a[1], a[2], b[0], b[1], b[2], c[0], c[1], c[2], L / 2});
    part.push_back(p);
    if (p + 1 > np) np = p + 1;
  }
  // Grid of 2*n*n triangles over the rectangle o + s*e1 + t*e2, s,t in [0,1].
  void rect(const V3 o, const V3 e1, const V3 e2, int n, int p = 0) {
    for (int j = 0; j < n; j++)
      for (int i = 0; i < n; i++) {
        V3 q[4];
        int ij[4][2] = {{i, j}, {i + 1, j}, {i + 1, j + 1}, {i, j + 1}};
        for (int k = 0; k < 4; k++)
          for (int d = 0; d < 3; d++) q[k][d] = o[d] + e1[d] * ij[k][0] / n + e2[d] * ij[k][1] / n;
        add(q[0], q[1], q[2], p);
        add(q[0], q[2], q[3], p);
      }
  }
};

struct Sweep {
  std::vector<double> out, acc, pacc, cnt;
};

static Sweep sweep(const Mesh& m, double lam, double el, const double frame[9], int N, int two,
                   int i0 = 0, int i1 = -1) {
  if (i1 < 0) i1 = N;
  int nt = m.nt(), cap = 1;
  while (cap <= 6 * nt) cap *= 2;
  std::vector<int> tv(3 * nt), stamp(3 * nt);
  std::vector<double> V(9 * nt);
  std::vector<unsigned> tab(cap);
  int nv = po_mesh_index(m.T.data(), nt, tv.data(), V.data(), tab.data(), cap);
  Sweep r;
  r.out.assign(i1 - i0, 0);
  r.acc.assign(4 * nt, 0);
  r.pacc.assign(4 * m.np, 0);
  r.cnt.assign(4, 0);
  std::vector<double> scr(2 * m.np + 2 * nv);
  po_sweep3d(m.T.data(), nt, tv.data(), V.data(), nv, m.part.data(), m.np, lam, el, frame, i0, i1, N,
             two, r.out.data(), r.acc.data(), r.pacc.data(), r.cnt.data(), scr.data(), stamp.data());
  return r;
}

static double sinc(double x) { return x == 0 ? 1 : sin(x) / x; }
static double db(double x) { return 10 * log10(x + 1e-30); }

// Gauss-Legendre nodes on [-1,1].
static void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w) {
  x.resize(n);
  w.resize(n);
  for (int i = 1; i <= n; i++) {
    double z = cos(PI * (i - 0.25) / (n + 0.5)), pp = 0;
    for (int it = 0; it < 100; it++) {
      double p1 = 1, p2 = 0;
      for (int j = 1; j <= n; j++) {
        double p3 = p2;
        p2 = p1;
        p1 = ((2 * j - 1) * z * p2 - (j - 1) * p3) / j;
      }
      pp = n * (z * p1 - p2) / (z * z - 1);
      double z1 = z;
      z = z1 - p1 / pp;
      if (fabs(z - z1) < 1e-15) break;
    }
    x[i - 1] = z;
    w[i - 1] = 2 / ((1 - z * z) * pp * pp);
  }
}

// Reference integral of exp(j q.r) over triangle (v0,v1,v2) by Duffy-mapped
// tensor Gauss-Legendre, with the phase taken relative to v0 for accuracy.
static void tri_ref(const double* v0, const double* v1, const double* v2, const double* q, int n,
                    double* re, double* im) {
  static std::vector<double> x, w;
  static int cached = 0;
  if (cached != n) {
    gauss_legendre(n, x, w);
    cached = n;
  }
  double a[3], b[3];
  for (int k = 0; k < 3; k++) {
    a[k] = v1[k] - v0[k];
    b[k] = v2[k] - v0[k];
  }
  double cr[3] = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
  double A2 = sqrt(cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]);
  double Dp = q[0] * a[0] + q[1] * a[1] + q[2] * a[2], Dq = q[0] * b[0] + q[1] * b[1] + q[2] * b[2];
  double sr = 0, si = 0;
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++) {
      double s = (x[i] + 1) / 2, t = (x[j] + 1) / 2, u = s, v = (1 - s) * t;
      double jac = (1 - s) / 4 * w[i] * w[j], ph = Dp * u + Dq * v;
      sr += jac * cos(ph);
      si += jac * sin(ph);
    }
  double p0 = q[0] * v0[0] + q[1] * v0[1] + q[2] * v0[2], c0 = cos(p0), s0 = sin(p0);
  *re = A2 * (sr * c0 - si * s0);
  *im = A2 * (sr * s0 + si * c0);
}

static void tri_ft(const double* v0, const double* v1, const double* v2, const double* q, double* out) {
  Mesh m;
  m.add(v0, v1, v2, 0, true);
  po_tri_ft(m.T.data(), 0, q[0], q[1], q[2], out);
}

// ---------- tests ----------

static void test_math() {
  // sin/cos against libm over the reduction range, and the host fallback beyond it.
  uint64_t s = 88172645463325252ull;
  auto rnd = [&]() {
    s ^= s << 13;
    s ^= s >> 7;
    s ^= s << 17;
    return (double)(s >> 11) / 9007199254740992.0;
  };
  const double ranges[] = {1e-10, 0.785, 3.0, 100.0, 1e4, 1e5, 1.5e6, 1e8};
  for (double R : ranges) {
    double worst = 0;
    for (int i = 0; i < 200000; i++) {
      double x = (2 * rnd() - 1) * R, sn, cs;
      pomath::sincos(x, &sn, &cs);
      double e = fmax(fabs(sn - sin(x)), fabs(cs - cos(x)));
      double e2 = fabs(pomath::sin(x) - sin(x));
      if (e2 > e) e = e2;
      if (e > worst) worst = e;
    }
    CHECK(worst <= 3.4e-16, "sincos range %g: worst abs error %.3g", R, worst);
  }
  double sn, cs;
  pomath::sincos(0.0, &sn, &cs);
  CHECK(sn == 0 && cs == 1, "sincos(0)");
  pomath::sincos(-0.3, &sn, &cs);
  CHECK(fabs(sn + sin(0.3)) < 1e-16 && fabs(cs - cos(0.3)) < 1e-16, "sincos odd/even");
  // multiples of pi/2 land in each quadrant
  for (int n = -8; n <= 8; n++) {
    double x = n * PI / 2 + 0.1;
    pomath::sincos(x, &sn, &cs);
    CHECK(fabs(sn - sin(x)) < 3e-16 && fabs(cs - cos(x)) < 3e-16, "quadrant %d", n);
  }
}

// validation/test_plate.js: polygon integral against the analytic rectangle,
// a triangle against quadrature, and the unit square at normal incidence.
static void test_polygon() {
  const double a = 1.2, b = 0.7;
  const double P[8] = {-a / 2, -b / 2, a / 2, -b / 2, a / 2, b / 2, -a / 2, b / 2};
  const double pq[4][2] = {{3, 1}, {0.5, 7}, {40, -13}, {0, 0.001}};
  for (auto& p : pq) {
    double F[2];
    po_poly_ft(P, 4, p[0], p[1], 1, F);
    double an = a * b * sinc(p[0] * a / 2) * sinc(p[1] * b / 2);
    CHECK(fabs(F[0] - an) < 1e-12 && fabs(F[1]) < 1e-12, "rectangle (%g,%g): %.15g%+.3gj vs %.15g", p[0],
          p[1], F[0], F[1], an);
  }
  // triangle in the plane vs quadrature
  const double Tp[6] = {0, 0, -1.5, 1, -1, -0.3};
  double F[2], ref[2];
  po_poly_ft(Tp, 3, 9, -4, 1, F);
  const double v0[3] = {0, 0, 0}, v1[3] = {-1.5, 1, 0}, v2[3] = {-1, -0.3, 0}, q[3] = {9, -4, 0};
  tri_ref(v0, v1, v2, q, 80, &ref[0], &ref[1]);
  CHECK(hypot(F[0] - ref[0], F[1] - ref[1]) < 1e-11 * hypot(ref[0], ref[1]), "triangle polygon vs quadrature");
  // normal incidence square: 4 pi A^2 / lambda^2
  const double Q[8] = {0, 0, 1, 0, 1, 1, 0, 1};
  double s = po_plate_rcs(Q, 4, 0.03, PI / 2, 0, 1);
  CHECK(fabs(s / (4 * PI / 0.0009) - 1) < 1e-12, "unit square face-on: %.12g", s);
}

// validation/test_facet.js and tIc.js: 3D facet integral (phase included) against quadrature.
static void test_facet() {
  const double v0[3] = {0.3, -0.2, 0.5}, v1[3] = {1.1, 0.4, 0.2}, v2[3] = {-0.1, 0.9, 1.0};
  const double qs[3][3] = {{5, -3, 2}, {0.2, 7, -4}, {12, 1, 9}};
  for (auto& q : qs) {
    double o[2], r[2];
    tri_ft(v0, v1, v2, q, o);
    tri_ref(v0, v1, v2, q, 80, &r[0], &r[1]);
    CHECK(hypot(o[0] - r[0], o[1] - r[1]) < 1e-11 * hypot(r[0], r[1]), "facet q=(%g,%g,%g): %.12g%+.12gj vs %.12g%+.12gj",
          q[0], q[1], q[2], o[0], o[1], r[0], r[1]);
  }
  // specular: |I| equals the area
  Mesh m;
  m.add(v0, v1, v2);
  const double* n = m.T.data();
  double o[2];
  po_tri_ft(m.T.data(), 0, 4 * n[0], 4 * n[1], 4 * n[2], o);
  CHECK(fabs(hypot(o[0], o[1]) - m.T[12]) < 1e-14, "specular |I| = A");

  // tIc.js special cases (inputs that hit each branch of the POFACETS series), with
  // tolerances from tcmp.js: the edge form loses accuracy as the facet's phase
  // span shrinks, by roughly 1e-16 / span.
  struct Case {
    const char* name;
    double v[3][3];
    double q[3];
    double tol;
  } cases[] = {
      {"generic", {{0.3, -0.2, 0.5}, {1.1, 0.4, 0.2}, {-0.1, 0.9, 1.0}}, {5, -3, 2}, 1e-11},
      {"small Dp", {{0, 0, 0.002}, {0.01, 0.003, 0}, {0, 0, 0}}, {0, 40, 3}, 1e-9},
      {"both small", {{1e-7, 0, 0}, {0, 1e-7, 0}, {0, 0, 0}}, {30, 20, 10}, 1e-5},
      {"Dq small, Dp mid", {{0.02, 0, 0}, {0, 0.00001, 0.0004}, {0, 0, 0}}, {200, 10, 0}, 1e-9},
      {"near specular", {{0, 0, 0}, {0.01, 0, 0}, {0, 0.01, 0}}, {1e-6, -2e-6, 400}, 1e-9},
      {"DD small", {{0.01, 0.0, 0}, {0.01, 0.00000001, 0.001}, {0, 0, 0}}, {300, 7, 0}, 1e-9},
  };
  for (auto& c : cases) {
    double o2[2], r[2];
    tri_ft(c.v[0], c.v[1], c.v[2], c.q, o2);
    tri_ref(c.v[0], c.v[1], c.v[2], c.q, 80, &r[0], &r[1]);
    double rel = hypot(o2[0] - r[0], o2[1] - r[1]) / hypot(r[0], r[1]);
    CHECK(rel < c.tol, "tIc case '%s': relative error %.2g (tol %.0g)", c.name, rel, c.tol);
  }

  // tcmp.js: random triangles over decades of electrical size.
  uint64_t seed = 7;
  auto rnd = [&]() {
    seed = (seed * 16807) % 2147483647;
    return (double)seed / 2147483647 - 0.5;
  };
  const double spans[] = {1e-5, 1e-3, 1e-1, 1, 10, 30};
  // tcmp.js reports up to a few 1e-9 between the JavaScript edge form and the
  // POFACETS series; these bounds are of that order.
  const double tols[] = {1e-7, 1e-8, 2e-9, 2e-9, 2e-9, 2e-9};
  for (int si = 0; si < 6; si++) {
    double worst = 0;
    for (int t = 0; t < 300; t++) {
      double v[3][3], q[3];
      for (auto& p : v)
        for (double& x : p) x = rnd();
      for (double& x : q) x = rnd();
      double L = sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]);
      for (double& x : q) x /= L;
      if (t % 3 == 0) {  // near the facet normal
        Mesh m;
        m.add(v[0], v[1], v[2]);
        for (int k = 0; k < 3; k++) q[k] = m.T[k] + q[k] * 0.01;
      }
      double dp = 0, dq = 0;
      for (int k = 0; k < 3; k++) {
        dp += q[k] * (v[0][k] - v[2][k]);
        dq += q[k] * (v[1][k] - v[2][k]);
      }
      double sc = spans[si] / fmax(fmax(fabs(dp), fabs(dq)), 1e-30);
      for (double& x : q) x *= sc;
      double o2[2], r[2];
      tri_ft(v[0], v[1], v[2], q, o2);
      tri_ref(v[0], v[1], v[2], q, 100, &r[0], &r[1]);
      double rel = hypot(o2[0] - r[0], o2[1] - r[1]) / hypot(r[0], r[1]);
      if (rel > worst) worst = rel;
    }
    printf("tcmp span %-6g worst relative error vs quadrature %.2g\n", spans[si], worst);
    CHECK(worst < tols[si], "tcmp span %g: worst relative error %.2g (tol %.0g)", spans[si], worst, tols[si]);
  }
}

// Flat square plate at broadside: sigma = 4 pi A^2 / lambda^2, for a coarse and a
// fine triangulation (the fine one checks the coherent sum over many facets).
static void test_plate_broadside() {
  const double frame[9] = {1, 0, 0, 0, 0, 1, 0, -1, 0};  // F=+X, U=+Z, Rt=-Y
  const double lam = 0.03, a = 0.5;
  const double expect = 4 * PI * (a * a) * (a * a) / (lam * lam);
  for (int n : {1, 12}) {
    Mesh m;
    const V3 o = {0, -a / 2, -a / 2}, e1 = {0, a, 0}, e2 = {0, 0, a};
    m.rect(o, e1, e2, n);  // normal +X, facing the radar at azimuth 0
    CHECK(m.T[0] > 0.999, "plate normal points +X");
    Sweep r = sweep(m, lam, 0, frame, 360, 0);
    CHECK(fabs(r.out[0] / expect - 1) < 1e-9, "broadside n=%d: %.10g vs %.10g", n, r.out[0], expect);
    CHECK(fabs(db(r.out[0]) - db(expect)) < 1e-6, "broadside dB n=%d", n);
  }
}

// Plate RCS against angle: plate in the Rt-U plane (width a along Rt, height b
// along U), radar at zero elevation sweeping azimuth phi from the normal.
// Exact PO: sigma = 4 pi/lambda^2 * cos^2(phi) * (a b)^2 * sinc^2(k a sin(phi)).
static void test_plate_sinc() {
  const double frame[9] = {1, 0, 0, 0, 0, 1, 0, -1, 0};
  const double lam = 0.03, a = 0.4, b = 0.25, k = 2 * PI / lam;
  Mesh m;
  const V3 o = {0, -a / 2, -b / 2}, eU = {0, 0, b}, eY = {0, a, 0};
  m.rect(o, eY, eU, 8);  // normal +X
  const int N = 3600;
  Sweep r = sweep(m, lam, 0, frame, N, 0);
  const double peak = 4 * PI / (lam * lam) * (a * b) * (a * b);
  double worst = 0;
  int nulls = 0;
  for (int i = 0; i < N; i++) {
    double phi = i * 2 * PI / N, az = i * 360.0 / N;
    if (az > 89.9 && az < 270.1) {  // back face: one-sided, unlit
      if (az > 90.1 && az < 269.9) CHECK(r.out[i] == 0, "back face lit at %g deg", az);
      continue;
    }
    // Rt = -Y, so the in-plane phase coordinate along the plate width is -y; |sinc| is even.
    double c = cos(phi), ex = 4 * PI / (lam * lam) * c * c * (a * b) * (a * b) * pow(sinc(k * a * sin(phi)), 2);
    double e = fabs(r.out[i] - ex) / peak;
    if (e > worst) worst = e;
    if (ex < 1e-6 * peak) nulls++;
  }
  CHECK(worst < 1e-10, "sinc pattern: worst error %.3g of peak", worst);
  CHECK(nulls > 20, "sinc pattern resolved its nulls (%d samples near nulls)", nulls);
  // first null at k a sin(phi) = pi, i.e. sin(phi) = lambda/(2a): the sweep's
  // minimum between 1 and 3 degrees must sit on the nearest sample to it
  double phi1 = asin(lam / (2 * a)) * 180 / PI;
  int imin = 10;
  for (int i = 10; i <= 30; i++)
    if (r.out[i] < r.out[imin]) imin = i;
  CHECK(fabs(imin * 360.0 / N - phi1) <= 0.1, "first null at %.3f deg, expected %.3f", imin * 360.0 / N, phi1);

  // two-sided: the back face returns the same pattern
  Sweep r2 = sweep(m, lam, 0, frame, N, 1);
  CHECK(fabs(r2.out[N / 2] / peak - 1) < 1e-9, "two-sided back broadside");
}

// README check: a 10 mm PEC cube face-on at 10 GHz against 4 pi A^2 / lambda^2.
static void test_cube() {
  const double frame[9] = {1, 0, 0, 0, 0, 1, 0, -1, 0};
  const double s = 0.01, lam = 0.299792458 / 10;
  Mesh m;
  const V3 c[6][3] = {
      {{s, 0, 0}, {0, s, 0}, {0, 0, s}},     // +X
      {{0, 0, 0}, {0, 0, s}, {0, s, 0}},     // -X
      {{0, s, 0}, {0, 0, s}, {s, 0, 0}},     // +Y
      {{0, 0, 0}, {s, 0, 0}, {0, 0, s}},     // -Y
      {{0, 0, s}, {s, 0, 0}, {0, s, 0}},     // +Z
      {{0, 0, 0}, {0, s, 0}, {s, 0, 0}},     // -Z
  };
  for (auto& f : c) m.rect(f[0], f[1], f[2], 2);
  // check outward normals
  int out = 0;
  for (int t = 0; t < m.nt(); t++) {
    const double* T = &m.T[t * 13];
    double cx = (T[3] + T[6] + T[9]) / 3 - s / 2, cy = (T[4] + T[7] + T[10]) / 3 - s / 2, cz = (T[5] + T[8] + T[11]) / 3 - s / 2;
    if (T[0] * cx + T[1] * cy + T[2] * cz > 0) out++;
  }
  CHECK(out == m.nt(), "cube normals outward (%d of %d)", out, m.nt());
  Sweep r = sweep(m, lam, 0, frame, 360, 0);
  double ex = 4 * PI * pow(s * s, 2) / (lam * lam);
  CHECK(fabs(db(r.out[0]) - db(ex)) < 0.01, "cube face-on %.3f dBsm vs %.3f dBsm", db(r.out[0]), db(ex));
  CHECK(fabs(db(ex) - (-38.55)) < 0.01, "plate formula gives -38.55 dBsm (%.3f)", db(ex));
}

// Sweep bookkeeping: sector counts, accumulators, chunking and part sums.
static void test_accumulators() {
  const double frame[9] = {1, 0, 0, 0, 0, 1, 0, -1, 0};
  const double lam = 0.05;
  Mesh m;
  const V3 o1 = {0, -0.3, -0.2}, eU = {0, 0, 0.4}, eY = {0, 0.6, 0};
  m.rect(o1, eU, eY, 3, 0);
  const V3 o2 = {-0.5, 0.3, -0.2}, eX = {0.4, 0, 0};
  m.rect(o2, eU, eX, 2, 1);  // a second part facing +Y
  const int N = 720;
  Sweep whole = sweep(m, lam, 0.1, frame, N, 1);
  // sector counts as in po.js
  int c0 = 0, c1 = 0, c2 = 0;
  for (int i = 0; i < N; i++) {
    double az = i * 360.0 / N;
    if (az <= 30 || az >= 330) c0++;
    else if ((az >= 60 && az <= 120) || (az >= 240 && az <= 300)) c1++;
    else if (az >= 150 && az <= 210) c2++;
  }
  CHECK(whole.cnt[0] == c0 && whole.cnt[1] == c1 && whole.cnt[2] == c2 && whole.cnt[3] == N, "sector counts");
  // chunked sweep gives the same result
  Sweep a = sweep(m, lam, 0.1, frame, N, 1, 0, 333), b = sweep(m, lam, 0.1, frame, N, 1, 333, N);
  double worst = 0;
  for (int i = 0; i < N; i++) {
    double v = i < 333 ? a.out[i] : b.out[i - 333];
    worst = fmax(worst, fabs(v - whole.out[i]));
  }
  for (size_t j = 0; j < whole.acc.size(); j++) worst = fmax(worst, fabs(a.acc[j] + b.acc[j] - whole.acc[j]));
  CHECK(worst < 1e-12, "chunked sweep matches (%.3g)", worst);
  // with one part only, the part accumulator equals the sum over angles of sigma*lam^2/(4 pi)
  Mesh one;
  one.rect(o1, eU, eY, 3, 0);
  Sweep s1 = sweep(one, lam, 0.1, frame, N, 0);
  double sum = 0;
  for (int i = 0; i < N; i++) sum += s1.out[i];
  CHECK(fabs(s1.pacc[3] * 4 * PI / (lam * lam) - sum) < 1e-9 * sum, "part accumulator");
  // single-angle facet field agrees with the sweep at that angle
  int nt = m.nt(), cap = 1;
  while (cap <= 6 * nt) cap *= 2;
  std::vector<int> tv(3 * nt), st(3 * nt);
  std::vector<double> V(9 * nt), fac(nt), parts(m.np), scr(2 * m.np + 6 * nt);
  std::vector<unsigned> tab(cap);
  int nv = po_mesh_index(m.T.data(), nt, tv.data(), V.data(), tab.data(), cap);
  CHECK(nv == 16 + 9, "shared vertices merged (%d)", nv);
  const int i = 37;
  double ph = i * 2 * PI / N, ce = cos(0.1), se = sin(0.1);
  double kk[3];
  for (int d = 0; d < 3; d++) kk[d] = ce * (cos(ph) * frame[d] + sin(ph) * frame[6 + d]) + se * frame[3 + d];
  po_facet_field(m.T.data(), nt, tv.data(), V.data(), nv, m.part.data(), m.np, lam, kk, 1, fac.data(),
                 parts.data(), scr.data(), st.data());
  Sweep at = sweep(m, lam, 0.1, frame, N, 1, i, i + 1);
  double fsum = 0;
  for (int t = 0; t < nt; t++) fsum += fabs(fac[t] - at.acc[3 * nt + t]);
  CHECK(fsum < 1e-12, "facet field matches sweep accumulators (%.3g)", fsum);
}

int main() {
  test_math();
  test_polygon();
  test_facet();
  test_plate_broadside();
  test_plate_sinc();
  test_cube();
  test_accumulators();
  printf("%d checks, %d failed\n", g_checks, g_fail);
  return g_fail ? 1 : 0;
}
