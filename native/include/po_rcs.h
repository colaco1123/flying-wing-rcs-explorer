// Physical-optics monostatic RCS kernels (C ABI, shared by the native library
// and the freestanding WebAssembly build).
//
// Geometry layout matches the JavaScript reference in po.js:
//   T     float64[nt*13], per triangle: nx,ny,nz, x0,y0,z0, x1,y1,z1, x2,y2,z2, area
//   part  int32[nt], part index of each triangle (0..np-1)
//   P     float64[nv*2], planform polygon vertices x,y
//   frame float64[9], radar frame: F (nose), U (up), Rt (right) unit vectors
// All results are float64.
#pragma once

#ifdef __cplusplus
extern "C" {
#endif

// Closed-form PO integral of exp(j q.r) over triangle t (Gordon 1975 edge form).
// out[0] = Re(I), out[1] = Im(I).
void po_tri_ft(const double* T, int t, double qx, double qy, double qz, double* out);

// Same for a planar polygon in the z=0 plane with in-plane phase gradient (px,py).
void po_poly_ft(const double* P, int nv, double px, double py, double scale, double* out);

// RCS (m^2) of a flat planform at elevation el (rad) and azimuth phi (rad).
double po_plate_rcs(const double* P, int nv, double lam, double el, double phi, double scale);

// RCS of a flat planform at N uniform azimuths i*2pi/N, written to out[0..N).
void po_plate_sweep(const double* P, int nv, double lam, double el, int N, double scale,
                    double* out);

// Shared-vertex index of a triangle soup. Vertices with bitwise-equal
// coordinates are merged, so each vertex phasor is computed once per look
// direction however many triangles meet there.
//   tri_v  int32[3*nt] out: vertex index of each triangle corner
//   V      float64[3*nt] out (worst case): unique vertex coordinates
//   table  uint32[cap] work space; cap must be a power of two > 3*nt
// Returns the number of unique vertices nv (V is only filled up to 3*nv).
int po_mesh_index(const double* T, int nt, int* tri_v, double* V, unsigned int* table, int cap);

// Azimuth sweep over a facet mesh for azimuth indices i0..i1 of N.
//   out[i-i0]      RCS (m^2) at azimuth i*360/N
//   acc[s*nt+t]   += |c_t|^2/A_t for sector s (0 nose +-30, 1 beam, 2 tail, 3 all)
//   pacc[s*np+p]  += |sum of c_t over part p|^2 for sector s
//   cnt[s]        += number of azimuths that fell in sector s
//   scratch       2*np + 2*nv doubles, stamp nv ints of working space
// acc/pacc/cnt accumulate, so a sweep may be split into consecutive chunks.
void po_sweep3d(const double* T, int nt, const int* tri_v, const double* V, int nv,
                const int* part, int np, double lam, double el, const double* frame, int i0,
                int i1, int N, int two, double* out, double* acc, double* pacc, double* cnt,
                double* scratch, int* stamp);

// Single look direction kk (unit vector): fac[t] = |c_t|^2/A_t (0 when unlit),
// parts[p] = 4pi/lam^2 |sum of c_t over part p|^2.
// scratch: 2*np + 2*nv doubles, stamp: nv ints.
void po_facet_field(const double* T, int nt, const int* tri_v, const double* V, int nv,
                    const int* part, int np, double lam, const double* kk, int two, double* fac,
                    double* parts, double* scratch, int* stamp);

#ifdef __cplusplus
}
#endif
