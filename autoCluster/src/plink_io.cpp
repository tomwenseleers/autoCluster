// Fast Zero-Dependency 2-Bit PLINK 1.9 (.bed) Binary Reader & Writer
// Implements the official PLINK SNP-major 2-bit binary format (magic 0x6C 0x1B 0x01):
//   00 (0) -> 2 copies of A1 (minor allele homozygote)
//   01 (1) -> missing (NA)
//   10 (2) -> 1 copy of A1  (heterozygote)
//   11 (3) -> 0 copies of A1 (major allele homozygote -> sparse 0!)
// 100% bit-for-bit compatible with PLINK 1.9, ADMIXTURE, fastmixture, and Neural ADMIXTURE.

#include <Rcpp.h>
#include <fstream>
#include <vector>
#include <cstdint>
#include <cmath>
#include <algorithm>

using namespace Rcpp;

// [[Rcpp::export]]
List read_plink_bed_cpp(const std::string& bed_path, int n, int p, bool as_sparse) {
  std::ifstream in(bed_path, std::ios::binary);
  if (!in) stop("Cannot open PLINK .bed file: " + bed_path);

  unsigned char magic[3];
  in.read(reinterpret_cast<char*>(magic), 3);
  if (in.gcount() != 3 || magic[0] != 0x6c || magic[1] != 0x1b) {
    stop("Invalid PLINK .bed magic bytes in: " + bed_path);
  }
  if (magic[2] != 0x01) {
    stop("Only SNP-major PLINK .bed files (mode byte 0x01) are supported.");
  }

  const size_t bytes_per_snp = (static_cast<size_t>(n) + 3u) / 4u;
  const size_t expected_bytes = bytes_per_snp * static_cast<size_t>(p);
  std::vector<unsigned char> buf(expected_bytes);
  in.read(reinterpret_cast<char*>(buf.data()), static_cast<std::streamsize>(expected_bytes));
  if (static_cast<size_t>(in.gcount()) != expected_bytes) {
    stop("Truncated PLINK .bed file: byte count does not match n x p from .fam/.bim.");
  }

  // Decode table: 00 -> 2, 01 -> NA, 10 -> 1, 11 -> 0
  static const int8_t dec[4] = {2, -1, 1, 0};

  if (!as_sparse) {
    NumericMatrix Y(n, p);
    double* yd = REAL(Y);
    size_t n_miss = 0;
    for (int j = 0; j < p; ++j) {
      const unsigned char* row = buf.data() + static_cast<size_t>(j) * bytes_per_snp;
      double* col = yd + static_cast<size_t>(j) * n;
      int i = 0;
      for (size_t b = 0; b < bytes_per_snp; ++b) {
        unsigned char byte = row[b];
        for (int shift = 0; shift < 8 && i < n; shift += 2, ++i) {
          int8_t g = dec[(byte >> shift) & 0x03];
          if (g < 0) {
            col[i] = NA_REAL;
            ++n_miss;
          } else {
            col[i] = static_cast<double>(g);
          }
        }
      }
    }
    return List::create(Named("dense") = Y, Named("n_missing") = static_cast<double>(n_miss));
  }

  // Sparse CSC (dgCMatrix slots: p, i, x) storing all nonzeros AND NAs
  IntegerVector csc_p(p + 1);
  size_t nnz = 0;
  size_t n_miss = 0;
  for (int j = 0; j < p; ++j) {
    const unsigned char* row = buf.data() + static_cast<size_t>(j) * bytes_per_snp;
    int i = 0;
    for (size_t b = 0; b < bytes_per_snp; ++b) {
      unsigned char byte = row[b];
      for (int shift = 0; shift < 8 && i < n; shift += 2, ++i) {
        int8_t g = dec[(byte >> shift) & 0x03];
        if (g != 0) {
          ++nnz;
          if (g < 0) ++n_miss;
        }
      }
    }
    csc_p[j + 1] = static_cast<int>(nnz);
  }

  IntegerVector csc_i(static_cast<R_xlen_t>(nnz));
  NumericVector csc_x(static_cast<R_xlen_t>(nnz));
  size_t pos = 0;
  for (int j = 0; j < p; ++j) {
    const unsigned char* row = buf.data() + static_cast<size_t>(j) * bytes_per_snp;
    int i = 0;
    for (size_t b = 0; b < bytes_per_snp; ++b) {
      unsigned char byte = row[b];
      for (int shift = 0; shift < 8 && i < n; shift += 2, ++i) {
        int8_t g = dec[(byte >> shift) & 0x03];
        if (g != 0) {
          csc_i[pos] = i;
          csc_x[pos] = (g < 0) ? NA_REAL : static_cast<double>(g);
          ++pos;
        }
      }
    }
  }
  return List::create(Named("p") = csc_p, Named("i") = csc_i, Named("x") = csc_x,
                      Named("n_missing") = static_cast<double>(n_miss));
}

// [[Rcpp::export]]
void write_plink_bed_cpp(const std::string& bed_path,
                         SEXP Y_dense_or_null,
                         const IntegerVector& sp_p,
                         const IntegerVector& sp_i,
                         const NumericVector& sp_x,
                         int n, int p) {
  std::ofstream out(bed_path, std::ios::binary);
  if (!out) stop("Cannot open output PLINK .bed file for writing: " + bed_path);

  const unsigned char magic[3] = {0x6c, 0x1b, 0x01};
  out.write(reinterpret_cast<const char*>(magic), 3);

  const size_t bytes_per_snp = (static_cast<size_t>(n) + 3u) / 4u;
  std::vector<unsigned char> row_buf(bytes_per_snp);
  std::vector<unsigned char> col_code(n);

  // Encode: 0 -> 3 (11), 1 -> 2 (10), 2 -> 0 (00), NA -> 1 (01)
  auto encode_val = [](double v) -> unsigned char {
    if (!std::isfinite(v)) return 1u;
    int g = static_cast<int>(std::lround(v));
    if (g <= 0) return 3u;
    if (g == 1) return 2u;
    return 0u;
  };

  if (Rf_isNull(Y_dense_or_null)) {
    for (int j = 0; j < p; ++j) {
      std::fill(col_code.begin(), col_code.end(), 3u); // default sparse 0 -> code 11
      for (int idx = sp_p[j]; idx < sp_p[j + 1]; ++idx) {
        int r = sp_i[idx];
        if (r >= 0 && r < n) col_code[r] = encode_val(sp_x[idx]);
      }
      std::fill(row_buf.begin(), row_buf.end(), 0u);
      for (int i = 0; i < n; ++i) {
        row_buf[static_cast<size_t>(i) >> 2] |= static_cast<unsigned char>(col_code[i] << ((i & 3) * 2));
      }
      out.write(reinterpret_cast<const char*>(row_buf.data()), static_cast<std::streamsize>(bytes_per_snp));
    }
  } else {
    NumericMatrix Ym(Y_dense_or_null);
    const double* yd = REAL(Ym);
    for (int j = 0; j < p; ++j) {
      const double* col = yd + static_cast<size_t>(j) * n;
      std::fill(row_buf.begin(), row_buf.end(), 0u);
      for (int i = 0; i < n; ++i) {
        unsigned char code = encode_val(col[i]);
        row_buf[static_cast<size_t>(i) >> 2] |= static_cast<unsigned char>(code << ((i & 3) * 2));
      }
      out.write(reinterpret_cast<const char*>(row_buf.data()), static_cast<std::streamsize>(bytes_per_snp));
    }
  }
  out.close();
}
