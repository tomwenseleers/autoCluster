// Unit weights and finite nonnegative intensities. Other inputs run the scalar kernel.
#if defined(__GNUC__) && defined(__x86_64__) && !defined(__clang__)
#include <immintrin.h>
#define AC_VECTOR_DISTANCE
// SIMD evaluation of log(x), reducing the mantissa to [1/sqrt(2),sqrt(2)].
// The tail of 2*atanh(t) after t^21/21 is bounded by
// 2*|t|^23/(23*(1-t*t)), |t| <= 3-2*sqrt(2). Input ratios are positive normal doubles.
__attribute__((target("avx2,fma"))) static inline __m256d ac_log_normal(__m256d x) {
    const __m256i bits = _mm256_castpd_si256(x);
    const __m256i mask = _mm256_set1_epi64x(0x000fffffffffffffLL);
    const __m256d one = _mm256_set1_pd(1.);
    const __m256d mant = _mm256_castsi256_pd(
        _mm256_or_si256(_mm256_and_si256(bits, mask), _mm256_castpd_si256(one)));
    const __m256d large = _mm256_cmp_pd(mant, _mm256_set1_pd(1.4142135623730951), _CMP_GT_OQ);
    const __m256d v = _mm256_blendv_pd(mant, mant * _mm256_set1_pd(0.5), large);
    const __m256d u = _mm256_castsi256_pd(
        _mm256_or_si256(_mm256_srli_epi64(bits, 52), _mm256_set1_epi64x(0x4330000000000000LL)));
    const __m256d exponent = (u - _mm256_set1_pd(4503599627371519.0)) + _mm256_and_pd(large, one);
    const __m256d t = (v - one) / (v + one);
    const __m256d s = t * t;
    __m256d p = _mm256_set1_pd(2. / 21.);
#pragma GCC unroll 10
    for (int j = 19; j > 0; j -= 2)
        p = _mm256_fmadd_pd(s, p, _mm256_set1_pd(2. / j));
    return _mm256_fmadd_pd(exponent, _mm256_set1_pd(0.69314718055994530942), t * p);
}
__attribute__((target("avx2,fma"), optimize("fp-contract=off"))) static double
ac_unit_dist(const double *ya, const double *yb, int n, double sa, double sb) {
    const __m256d a = _mm256_set1_pd(sa), b = _mm256_set1_pd(sb);
    const __m256d den = a + b, one = _mm256_set1_pd(1.);
    __m256d total = _mm256_setzero_pd();
    int i = 0;
    for (; i <= n - 4; i += 4) {
        const __m256d x = _mm256_loadu_pd(ya + i), y = _mm256_loadu_pd(yb + i);
        const __m256d ci = (x + y) / den, ma = ci * a, mb = ci * b;
        const __m256d ra = (x + one) / (ma + one), rb = (y + one) / (mb + one);
        const __m256d da = (ma - ma * ra) + x * ac_log_normal(ra);
        const __m256d db = (mb - mb * rb) + y * ac_log_normal(rb);
        total = total + (da + db);
    }
    alignas(32) double lanes[4];
    _mm256_store_pd(lanes, total);
    double d = (lanes[0] + lanes[1]) + (lanes[2] + lanes[3]);
    for (; i < n; ++i) {
        const double ci = (ya[i] + yb[i]) / (sa + sb), ma = ci * sa, mb = ci * sb;
        const double ra = (ya[i] + 1) / (ma + 1), rb = (yb[i] + 1) / (mb + 1);
        d += ma - ma * ra + ya[i] * std::log(ra);
        d += mb - mb * rb + yb[i] * std::log(rb);
    }
    return d;
}
#endif
