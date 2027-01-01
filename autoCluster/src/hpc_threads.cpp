// [[Rcpp::plugins(cpp17)]]
// ============================================================================
// hpc_threads.cpp — Zero-Dependency Runtime BLAS & OpenMP Thread Controller
// ============================================================================
// Dynamically discovers and controls R's loaded BLAS library at runtime across
// FlexiBLAS (e.g. VSC / EasyBuild / Fedora / Debian), OpenBLAS (Windows/Linux),
// Intel oneMKL, and AMD BLIS, plus OpenMP — with zero build-time BLAS headers
// or external package dependencies.
// ============================================================================
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <dlfcn.h>
#endif

#include <Rcpp.h>
#include <array>
#include <cstdint>
#include <cstring>
#include <limits>
#include <string>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

#ifdef _WIN32
using Library = HMODULE;
inline void* sym_lookup(Library lib, const char* name) {
  return lib ? reinterpret_cast<void*>(GetProcAddress(lib, name)) : nullptr;
}
#else
using Library = void*;
inline void* sym_lookup(Library lib, const char* name) {
  return dlsym(lib, name);
}
#endif

template<class Int>
struct ThreadApi {
  using Get = Int (*)();
  using Set = void (*)(Int);
  Get get = nullptr;
  Set set = nullptr;
  std::array<Get, 5> blis_ways{};

  bool available() const { return get != nullptr && set != nullptr; }

  int count() const {
    if (!available()) return NA_INTEGER;
    for (const auto way : blis_ways) {
      if (way && way() > 1) return NA_INTEGER;
    }
    const Int value = get();
    if (value < 1 || value > std::numeric_limits<int>::max()) return NA_INTEGER;
    return static_cast<int>(value);
  }
};

template<class Int>
ThreadApi<Int> make_api(Library lib, const char* get_sym, const char* set_sym) {
  return {reinterpret_cast<typename ThreadApi<Int>::Get>(sym_lookup(lib, get_sym)),
          reinterpret_cast<typename ThreadApi<Int>::Set>(sym_lookup(lib, set_sym))};
}

template<class Int>
ThreadApi<Int> make_blis_api(Library lib) {
  auto api = make_api<Int>(lib, "bli_thread_get_num_threads", "bli_thread_set_num_threads");
  const char* names[] = {"bli_thread_get_jc_nt", "bli_thread_get_pc_nt", "bli_thread_get_ic_nt",
                         "bli_thread_get_jr_nt", "bli_thread_get_ir_nt"};
  for (std::size_t i = 0; i < api.blis_ways.size(); ++i) {
    api.blis_ways[i] = reinterpret_cast<typename ThreadApi<Int>::Get>(sym_lookup(lib, names[i]));
    if (!api.blis_ways[i]) return {};
  }
  return api;
}

struct BlasHandle {
  ThreadApi<int> std_api;
  ThreadApi<std::int64_t> wide_api;
  using FlexiBackendFn = int (*)(char*, std::size_t);
  FlexiBackendFn flexi_backend = nullptr;
  std::string api_name = "system";

  bool available() const { return std_api.available() || wide_api.available(); }
  int count() const { return wide_api.available() ? wide_api.count() : std_api.count(); }

  std::string backend() const {
    if (flexi_backend) {
      char buf[128] = {0};
      int n = flexi_backend(buf, sizeof(buf) - 1);
      if (n > 0) return std::string(buf);
    }
    return api_name;
  }

  void set(int requested) const {
    if (!available() || requested < 1) return;
    // Note: intentionally allow setting even if count() returned NA_INTEGER
    // (e.g., FlexiBLAS when FLEXIBLAS_NUM_THREADS was initially unset).
    int cur = count();
    if (cur != NA_INTEGER && cur == requested) return;
    if (wide_api.available()) wide_api.set(static_cast<std::int64_t>(requested));
    else std_api.set(requested);
  }
};

BlasHandle probe_library(Library lib) {
  struct Entry { const char* name; const char* get; const char* set; };
  const Entry entries[] = {
    {"flexiblas", "flexiblas_get_num_threads", "flexiblas_set_num_threads"},
    {"openblas",  "openblas_get_num_threads",  "openblas_set_num_threads"},
    {"mkl",       "MKL_Get_Max_Threads",       "MKL_Set_Num_Threads"},
    {"mkl",       "mkl_get_max_threads",       "mkl_set_num_threads"}
  };
  for (const auto& e : entries) {
    auto api = make_api<int>(lib, e.get, e.set);
    if (api.available()) {
      BlasHandle h;
      h.std_api = api;
      h.api_name = e.name;
      if (std::strcmp(e.name, "flexiblas") == 0) {
        h.flexi_backend = reinterpret_cast<BlasHandle::FlexiBackendFn>(
          sym_lookup(lib, "flexiblas_current_backend"));
      }
      return h;
    }
  }
  const auto width_fn = reinterpret_cast<const char* (*)()>(
    sym_lookup(lib, "bli_info_get_int_type_size_str"));
  if (width_fn) {
    const char* bits = width_fn();
    BlasHandle h;
    h.api_name = "blis";
    if (bits && std::strcmp(bits, "64") == 0) h.wide_api = make_blis_api<std::int64_t>(lib);
    else if (bits && std::strcmp(bits, "32") == 0) h.std_api = make_blis_api<int>(lib);
    if (h.available()) return h;
  }
  return {};
}

BlasHandle discover_r_blas() {
#ifdef _WIN32
  const Library lib = GetModuleHandleW(L"Rblas.dll");
  if (!lib) return {};
  BlasHandle h = probe_library(lib);
  if (h.available()) return h;
  const auto dgemm = GetProcAddress(lib, "dgemm_");
  Library owner = nullptr;
  if (dgemm && GetModuleHandleExA(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS |
                                  GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
                                  reinterpret_cast<LPCSTR>(dgemm), &owner) &&
      owner && owner != lib) {
    return probe_library(owner);
  }
#else
#if defined(RTLD_NOLOAD)
  void* dgemm_sym = dlsym(RTLD_DEFAULT, "dgemm_");
  Dl_info info{};
  if (dgemm_sym && dladdr(dgemm_sym, &info) && info.dli_fname) {
    Library lib = dlopen(info.dli_fname, RTLD_LAZY | RTLD_NOLOAD);
    if (lib) {
      BlasHandle h = probe_library(lib);
      dlclose(lib);
      if (h.available()) return h;
    }
  }
#endif
  // Fallback to process global symbol table (catches FlexiBLAS / OpenBLAS
  // when dgemm_ resolves via libR.so PLT stubs or wrapper symlinks).
  BlasHandle h_def = probe_library(RTLD_DEFAULT);
  if (h_def.available()) return h_def;
#endif
  return {};
}

} // namespace

// [[Rcpp::export]]
Rcpp::List hpc_threads_cpp(int blas = 0, int openmp = 0) {
  static const BlasHandle handle = discover_r_blas();
  const int prev_blas = handle.count();
  int prev_omp = NA_INTEGER;
#ifdef _OPENMP
  prev_omp = omp_get_max_threads();
#endif
  Rcpp::List out = Rcpp::List::create(
    Rcpp::Named("blas") = prev_blas,
    Rcpp::Named("openmp") = prev_omp,
    Rcpp::Named("api") = handle.api_name,
    Rcpp::Named("backend") = handle.backend()
  );
  if (blas > 0) handle.set(blas);
#ifdef _OPENMP
  if (openmp > 0 && openmp != omp_get_max_threads()) omp_set_num_threads(openmp);
#endif
  return out;
}
