// Native-only: libm fallback for sin/cos arguments beyond the reduction range.
#include <math.h>

extern "C" double po_sin_big(double x) { return sin(x); }
extern "C" double po_cos_big(double x) { return cos(x); }
