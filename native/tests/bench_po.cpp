// Native timing of one full azimuth sweep over a dense closed ellipsoid
// (2.4 x 0.9 x 0.35 m) at 10 GHz. Usage: po_bench [nu nv N]
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <chrono>
#include <vector>

#include "po_rcs.h"

int main(int argc, char** argv) {
  const int nu = argc > 1 ? atoi(argv[1]) : 400, nv0 = argc > 2 ? atoi(argv[2]) : 300,
            N = argc > 3 ? atoi(argv[3]) : 3600;
  const double PI = 3.14159265358979323846;
  std::vector<double> T;
  auto f = [&](int i, int j, double* p) {
    double th = 2 * PI * i / nu, ph = PI * j / nv0;
    p[0] = 1.2 * cos(ph);
    p[1] = 0.45 * sin(ph) * cos(th);
    p[2] = 0.175 * sin(ph) * sin(th);
  };
  for (int j = 0; j < nv0; j++)
    for (int i = 0; i < nu; i++) {
      double a[3], b[3], c[3], d[3];
      f(i, j, a), f(i + 1, j, b), f(i + 1, j + 1, c), f(i, j + 1, d);
      const double* tri[2][3] = {{a, c, b}, {a, d, c}};  // outward winding
      for (auto& t : tri) {
        double u[3], w[3];
        for (int k = 0; k < 3; k++) u[k] = t[1][k] - t[0][k], w[k] = t[2][k] - t[0][k];
        double n[3] = {u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]};
        double L = sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
        if (L < 1e-14) continue;
        T.insert(T.end(), {n[0] / L, n[1] / L, n[2] / L});
        for (auto* p : t) T.insert(T.end(), {p[0], p[1], p[2]});
        T.push_back(L / 2);
      }
    }
  const int nt = (int)T.size() / 13;
  int cap = 1;
  while (cap <= 6 * nt) cap *= 2;
  std::vector<int> tv(3 * nt), part(nt, 0), stamp(3 * nt);
  std::vector<double> V(9 * nt);
  std::vector<unsigned> tab(cap);
  const int nv = po_mesh_index(T.data(), nt, tv.data(), V.data(), tab.data(), cap);
  std::vector<double> out(N), acc(4 * nt), pacc(4), cnt(4), scr(2 + 2 * nv);
  const double frame[9] = {1, 0, 0, 0, 0, 1, 0, -1, 0};
  auto t0 = std::chrono::steady_clock::now();
  po_sweep3d(T.data(), nt, tv.data(), V.data(), nv, part.data(), 1, 0.299792458 / 10, -5 * PI / 180,
             frame, 0, N, N, 0, out.data(), acc.data(), pacc.data(), cnt.data(), scr.data(), stamp.data());
  double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  printf("native: %d facets (%d vertices) x %d azimuths: %.0f ms, %.1f ns per facet-azimuth\n", nt, nv, N, ms,
         ms * 1e6 / nt / N);
  return 0;
}
