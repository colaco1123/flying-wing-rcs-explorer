# Flying Wing RCS Explorer

A browser tool for seeing where an airframe reflects radar. Sketch a flying-wing planform, or load a STEP model, and it computes monostatic radar cross-section (RCS) against azimuth with physical optics, then shows which edges, surfaces and parts dominate the return.

Everything runs client-side. STEP geometry is never uploaded.

**Open it in your browser: https://colaco1123.github.io/flying-wing-rcs-explorer/**

![Parametric planform with its RCS polar plot](docs/img/parametric.png)

## What it does

- **Parametric planform.** A thin flat plate with adjustable span, sweep, tip chord, tip cut and sawtooth trailing edge. Edges are grouped by direction, and each group's spike azimuths are predicted and marked.
- **STEP model.** The file is tessellated in the browser with OpenCascade (occt-import-js). Every lit facet is integrated exactly and summed coherently across all azimuths, in parallel Web Workers.
- **Hot-spot view.** A 3D render coloured by backscattered power per unit area, averaged over the nose, beam or tail sectors or taken at a single angle, plus a ranking of parts by their own RCS.
- **Comparison.** Freeze any result as a reference and compare sector averages against it.

## Screenshots

**Edge alignment.** An unaligned swept wing (orange) compared against the aligned sawtooth wing frozen as a reference (grey dashes). Every edge direction adds a pair of spikes. The coloured ticks on the rim mark where each edge group is predicted to flash.

![Unaligned wing compared with the aligned sawtooth reference](docs/img/compare.png)

**STEP model, nose-sector hot spots.** Facets coloured by backscattered power per unit area, averaged over the nose ±30° sector.

![3D hot-spot view of a STEP assembly](docs/img/step-hotspots.png)

**Single radar angle.** The orange arrow is the radar look direction. The parts table ranks each body by the RCS it would have on its own.

![Hot spots at one radar azimuth with the part ranking](docs/img/step-angle.png)

The STEP model in these screenshots is a test assembly from the OpenCascade CAx-IF set, not an aircraft.

## Method in one paragraph

The monostatic physical-optics field of a perfectly conducting surface is the integral of `exp(j·2k·k̂·r)` over its lit area, weighted by `n̂·k̂`. For a flat polygon (or a triangular facet) that integral has a closed form as a sum over its edges (Gordon, 1975), so narrow edge spikes are resolved without meshing. RCS is `σ = 4π/λ² · |Σ (n̂·k̂) I|²`. A full write-up of the formulas and their sources is in the accompanying document.

## Validation

Run from `validation/` with Node 18 or later:

| Script | Checks |
| --- | --- |
| `node test_plate.js` | Polygon integral against the analytic rectangle, a brute-force triangle, and the 4πA²/λ² plate at normal incidence |
| `node test_facet.js` | 3D facet integral, phase included, against brute force |
| `node tG.js` | The POFACETS `G(n,w)` helper: as written in Open RCS, with the recursion corrected, and with a stable series |
| `node tcmp.js` | The closed-form edge integral used here against the corrected POFACETS formula over 7 decades of electrical size |

In-browser check: a 10 mm PEC cube gives −38.54 dBsm face-on at 10 GHz against −38.55 dBsm from 4πA²/λ².

## Native solver core (C++ to WebAssembly)

The STEP sweep is the expensive part: every lit facet is integrated at every azimuth, so a 50k-facet model at 3600 azimuths means about 190 million facet-azimuth pairs per solve. That loop, and the parametric plate sweep and the single-angle hot-spot field, are implemented in C++ in `native/` and compiled to a freestanding WebAssembly module, `po.wasm` (about 10 KB, no libc, no Emscripten).

- `po.js` is the JavaScript solver, moved out of `index.html` unchanged. It stays the reference and the fallback.
- `po_wasm.js` loads `po.wasm` and exposes the same calls (`sweep3D`, `facetField`, `plateSweep`, `rcs`) over flat Float64/Int32 arrays in WebAssembly memory. The page uses it on the main thread and hands the compiled module to each solver Web Worker. If WebAssembly is missing, the file fails to load, or a call throws, the page uses `po.js` instead. The status line after a STEP solve says which one ran.
- The C++ evaluates the same Gordon edge sum as `po.js`, in the same order, with two changes for speed. Vertices shared between triangles are merged once per mesh, and each vertex phasor `exp(j q·r)` is computed once per azimuth instead of once per edge. Each edge term then follows from the identity `sinc(u)·exp(j q·m) = (E_b - E_a)/(2j u)` when `|u| >= 0.5`, and from `sinc(u)·E_a·exp(j u)` with a short polynomial when `|u|` is small, so the rounding stays at the level of the JavaScript. `sin`/`cos` are fdlibm's kernels with Cody-Waite reduction, written into the source (`native/src/po_math.h`); phases past 1.6e6 rad go to the host's `Math.sin`/`Math.cos`.

Agreement with `po.js`: the stated tolerance is 0.01 dB wherever the return is above -60 dBsm. On the test meshes the worst difference is about 1e-10 dB (`test/parity.test.mjs` prints it), and the tests also fail above 1e-6 dB.

**Benchmark.** `node bench/bench.mjs` runs one full sweep (3600 azimuths, 10 GHz, elevation -5°, one-sided) over a synthetic closed airframe with 52,608 facets in four parts, both ways in one thread of the same Node process, median of 3 runs after a warm-up. On Node 22.24 on the development machine:

| Solver | Time | Per facet-azimuth |
| --- | --- | --- |
| `po.js` | 27.75 s | 146.5 ns |
| `po.wasm` | 6.66 s | 35.1 ns |

That is a 4.2x speed-up, with a worst difference of 7.5e-11 dB. In the page each of the (up to 8) solver workers runs this kernel on its share of the azimuths; the in-browser time was not measured. For reference, the same C++ built natively (`build/po_bench 400 300 360`, 239,200-facet ellipsoid) takes 28.6 ns per facet-azimuth.

**Build and test.** Needs clang 18 with the wasm32 target, wasm-ld, CMake and Node 18 or later.

```sh
cmake -S native -B build && cmake --build build && ctest --test-dir build   # native unit tests
sh native/build_wasm.sh                                                    # rebuilds po.wasm in place
npm test                                                                   # node --test: parity, reference and page tests
```

The native tests cover sin/cos against libm, the polygon and facet integrals against Gauss-Legendre quadrature (including the special cases from `validation/tIc.js` and the electrical-size sweep from `validation/tcmp.js`), the flat-plate broadside value 4πA²/λ², the plate's sinc pattern against angle, the 10 mm cube from the in-browser check, and the sweep's sector and part accumulators. The node tests compare `po.wasm` with `po.js` on the parametric planform and on dense multi-part meshes, pin `po.js` to the copies in `validation/`, and run the page's script against a stub DOM to check that it starts without console errors, loads `po.wasm` by relative path and falls back when it is missing. That page test does not exercise WebGL, Web Workers or browser rendering. CI (`.github/workflows/native.yml`) runs all of this on Ubuntu 24.04 with clang-18, rebuilds `po.wasm`, checks it is byte-identical to the committed file, and runs `npm test` against the rebuilt module.

## Limits

Physical optics only. There is no edge diffraction, travelling-wave return, multiple bounce or shadowing between parts, so cavities, inlets and dihedral corners read low, and absolute values near grazing are optimistic. All surfaces are treated as perfect conductors. Use it to compare layouts, not to predict a measured number.

## Files

- `index.html`: the app (HTML, CSS and the UI script)
- `po.js`: physical-optics kernels in JavaScript (reference and fallback)
- `po_wasm.js`, `po.wasm`: loader and the WebAssembly build of the same kernels; C++ sources, CMake build and tests in `native/`
- `test/`, `bench/`: `npm test` and the solver benchmark
- `three.min.js`, `OrbitControls.js`: three.js r147 (MIT)
- `occt-import-js.js`, `occt-wasm.js`: occt-import-js 0.0.23 with its WebAssembly inlined as base64 (LGPL-2.1, see `third_party_licenses/`)

To run locally, serve the folder over HTTP (for example `python3 -m http.server`) and open `index.html`. Opening the file directly does not work, because browsers do not load ES modules or `po.wasm` from `file://`. Fonts are bundled in `fonts/` (IBM Plex, SIL Open Font License), so the page needs no network access.

## References

- W. B. Gordon, "Far-field approximations to the Kirchhoff-Helmholtz representations of scattered fields," *IEEE Trans. Antennas Propag.*, vol. 23, no. 4, 1975.
- D. C. Jenn, *Radar and Laser Cross Section Engineering*, 2nd ed., AIAA, 2005; and POFACETS, Naval Postgraduate School.
- F. Chatzigeorgiadis, *Development of Code for a Physical Optics Radar Cross Section Prediction and Analysis Application*, MS thesis, NPS, 2004.
- E. F. Knott, J. F. Shaeffer, M. T. Tuley, *Radar Cross Section*, 2nd ed., SciTech, 2004.
- Open RCS (comp-ime-eb-br/open-rcs), used as a reference implementation of POFACETS.

Built by Shay Colaco.
