// WebAssembly-only glue: a bump allocator over linear memory and the host
// imports for out-of-range sin/cos. Built with -nostdlib, so nothing here may
// call into libc.
#include <stddef.h>
#include <stdint.h>

extern "C" {

__attribute__((import_module("env"), import_name("sin"))) double host_sin(double);
__attribute__((import_module("env"), import_name("cos"))) double host_cos(double);

double po_sin_big(double x) { return host_sin(x); }
double po_cos_big(double x) { return host_cos(x); }

extern unsigned char __heap_base;
static uintptr_t g_top = 0;

static void ensure_init() {
  if (!g_top) g_top = ((uintptr_t)&__heap_base + 15) & ~(uintptr_t)15;
}

// Reserve n bytes (16-byte aligned), growing memory as needed. Returns 0 on failure.
// Callers must re-create typed-array views after any allocation, since growth
// detaches the old ArrayBuffer.
__attribute__((export_name("po_alloc"))) void* po_alloc(uint32_t n) {
  ensure_init();
  uintptr_t p = g_top, end = p + (((uintptr_t)n + 15) & ~(uintptr_t)15);
  if (end < p) return nullptr;
  uintptr_t have = __builtin_wasm_memory_size(0) * 65536u;
  if (end > have) {
    uintptr_t need = (end - have + 65535u) / 65536u;
    if (__builtin_wasm_memory_grow(0, need) == (size_t)-1) return nullptr;
  }
  g_top = end;
  return (void*)p;
}

// Allocation mark/release, so a resident mesh can stay while per-call buffers come and go.
__attribute__((export_name("po_mark"))) uint32_t po_mark() {
  ensure_init();
  return (uint32_t)g_top;
}
__attribute__((export_name("po_release"))) void po_release(uint32_t mark) {
  ensure_init();
  if (mark >= ((uintptr_t)&__heap_base) && mark <= g_top) g_top = mark;
}

}  // extern "C"
