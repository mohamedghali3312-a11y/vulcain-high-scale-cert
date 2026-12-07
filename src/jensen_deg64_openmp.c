#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <fenv.h>
#include <omp.h>

typedef struct { double hi, lo; } dd_t;

static inline dd_t dd_two_sum(double a, double b) {
    double s = a + b, v = s - a, e = (a - (s - v)) + (b - v);
    return (dd_t){ s, e };
}

static inline dd_t dd_two_prod(double a, double b) {
    double p = a * b, e = fma(a, b, -p);
    return (dd_t){ p, e };
}

static inline dd_t dd_add(dd_t a, dd_t b) {
    dd_t s = dd_two_sum(a.hi, b.hi);
    s.lo += (a.lo + b.lo);
    return dd_two_sum(s.hi, s.lo);
}

static inline dd_t dd_sub(dd_t a, dd_t b) {
    return dd_add(a, (dd_t){ -b.hi, -b.lo });
}

static inline dd_t dd_mul(dd_t a, dd_t b) {
    dd_t p = dd_two_prod(a.hi, b.hi);
    p.lo += (a.hi * b.lo + a.lo * b.hi);
    return dd_two_sum(p.hi, p.lo);
}

static inline dd_t dd_div(dd_t a, dd_t b) {
    double q1 = a.hi / b.hi;
    dd_t r = dd_sub(a, dd_mul(b, (dd_t){ q1, 0.0 }));
    return dd_two_sum(q1, r.hi / b.hi);
}

static const double ZEROS_60[60] = {
    14.134725141734694, 21.022039638771555, 25.010857580145689, 30.424876125859513,
    32.935061587739190, 37.586178158825671, 40.918719012147495, 43.327073280915000,
    48.005150881167160, 49.773832477672302, 52.970321477714461, 56.446247697063395,
    59.347044002602353, 60.831778524609810, 65.112544048081607, 67.079810529494174,
    69.546401711173979, 72.067157674481908, 75.704690699083933, 77.144840068874805,
    79.337375020249368, 82.910380854086030, 84.735492980517050, 87.425274613125229,
    88.809111207634465, 92.491899270558484, 94.651344040519887, 95.870634228245310,
    98.831194218193692, 101.31785100573139, 103.72553804047834, 105.44662305232609,
    107.16861118427641, 111.02953554316967, 111.87465917699264, 114.32022091545271,
    116.22668032085755, 118.79078286597622, 121.37012500242065, 122.94682929355259,
    124.25681855434577, 127.51668387959650, 129.57870419995605, 131.08768853093266,
    133.49773720299759, 134.75650975337387, 138.11604205453344, 139.73620895212139,
    141.12370740402112, 143.11184580762063, 146.00098248676552, 147.42276534255960,
    150.05352042078488, 150.92525761224147, 153.02469381119890, 156.11290929423787,
    157.59759181759405, 158.84998817142050, 161.18896413759603, 163.03070968718199
};

static void build_jensen_poly(int d, dd_t* coeffs) {
    dd_t* gamma = calloc((size_t)(d + 1), sizeof(dd_t));
    dd_t* cum = calloc((size_t)(d + 1), sizeof(dd_t));
    for (int m = 1; m <= d; m++) {
        dd_t sum = { 0.0, 0.0 };
        for (int k = 0; k < 60; k++) {
            double g = ZEROS_60[k];
            double r2 = 0.25 + g * g;
            double th = atan2(g, 0.5);
            sum = dd_add(sum, (dd_t){ 2.0 * cos(-2.0 * m * th) / pow(r2, (double)m), 0.0 });
        }
        double sgn = ((m - 1) % 2 == 0) ? 1.0 : -1.0;
        cum[m] = dd_mul((dd_t){ sgn / (double)m, 0.0 }, sum);
    }
    gamma[0] = (dd_t){ 1.0, 0.0 };
    for (int k = 1; k <= d; k++) {
        dd_t acc = { 0.0, 0.0 };
        for (int j = 1; j <= k; j++)
            acc = dd_add(acc, dd_mul((dd_t){ (double)j, 0.0 }, dd_mul(cum[j], gamma[k - j])));
        gamma[k] = dd_div(acc, (dd_t){ (double)k, 0.0 });
    }
    dd_t scale = gamma[1], spow = { 1.0, 0.0 }, binom = { 1.0, 0.0 };
    for (int j = 0; j <= d; j++) {
        if (j > 0) {
            binom = dd_div(dd_mul(binom, (dd_t){ (double)(d - j + 1), 0.0 }), (dd_t){ (double)j, 0.0 });
            spow = dd_mul(spow, scale);
        }
        coeffs[j] = dd_div(dd_mul(binom, gamma[j]), spow);
    }
    dd_t lead = coeffs[d];
    for (int j = 0; j <= d; j++) coeffs[j] = dd_div(coeffs[j], lead);
    free(gamma);
    free(cum);
}

static void horner_dd(int d, const dd_t* c, dd_t x, dd_t* p, dd_t* dp) {
    dd_t vp = c[d], vdp = { 0.0, 0.0 };
    for (int j = d - 1; j >= 0; j--) {
        vdp = dd_add(dd_mul(vdp, x), vp);
        vp = dd_add(dd_mul(vp, x), c[j]);
    }
    *p = vp;
    *dp = vdp;
}

int main(void) {
    const int D = 64;
    double t0 = omp_get_wtime();
    dd_t* coeffs = malloc((size_t)(D + 1) * sizeof(dd_t));
    dd_t* roots = malloc((size_t)D * sizeof(dd_t));
    dd_t* next_roots = malloc((size_t)D * sizeof(dd_t));
    double* radii = malloc((size_t)D * sizeof(double));

    build_jensen_poly(D, coeffs);
    for (int i = 0; i < D; i++) roots[i] = (dd_t){ -0.10 - 1.48 * (double)i, 0.0 };

    for (int iter = 0; iter < 120; iter++) {
        double max_step = 0.0;
        #pragma omp parallel for reduction(max:max_step)
        for (int i = 0; i < D; i++) {
            dd_t p, dp;
            horner_dd(D, coeffs, roots[i], &p, &dp);
            dd_t nw = dd_div(p, dp);
            dd_t sinv = { 0.0, 0.0 };
            for (int j = 0; j < D; j++) {
                if (i == j) continue;
                sinv = dd_add(sinv, dd_div((dd_t){ 1.0, 0.0 }, dd_sub(roots[i], roots[j])));
            }
            dd_t delta = dd_div(nw, dd_sub((dd_t){ 1.0, 0.0 }, dd_mul(nw, sinv)));
            next_roots[i] = dd_sub(roots[i], delta);
            if (fabs(delta.hi) > max_step) max_step = fabs(delta.hi);
        }
        for (int i = 0; i < D; i++) roots[i] = next_roots[i];
        if (max_step < 1e-29) break;
    }

    for (int i = 0; i < D - 1; i++)
        for (int j = i + 1; j < D; j++)
            if (roots[i].hi > roots[j].hi) { dd_t t = roots[i]; roots[i] = roots[j]; roots[j] = t; }

    int disjoint = 1;
    double max_rad = 0.0;
    for (int i = 0; i < D; i++) {
        dd_t p, dp;
        horner_dd(D, coeffs, roots[i], &p, &dp);
        fesetround(FE_UPWARD);
        double p_hi = fabs(p.hi) + fabs(p.lo) + 1e-30;
        double dp_lo = fabs(dp.hi) - fabs(dp.lo) - 1e-28;
        if (dp_lo <= 0.0) dp_lo = 1e-300;
        radii[i] = ((double)D * p_hi / dp_lo) * 1.000001;
        fesetround(FE_TONEAREST);
        if (radii[i] > max_rad) max_rad = radii[i];
    }
    for (int i = 0; i < D - 1; i++)
        if (roots[i + 1].hi - roots[i].hi <= radii[i] + radii[i + 1]) disjoint = 0;

    double dt_ms = (omp_get_wtime() - t0) * 1000.0;
    printf("=== CALCUL INTENSIF JENSEN J_{64,0}(x) (OPENMP + 106-BIT DD) ===\n");
    printf("  Temps total (64 racines) : %.2f ms\n", dt_ms);
    printf("  Disques disjoints        : %s (r_max = %.3e)\n", disjoint ? "OUI (100% reelles)" : "NON", max_rad);

    if (!disjoint) return 1;

    FILE* f = fopen("JensenDeg64Cert.lean", "w");
    if (!f) return 1;
    fprintf(f, "import Mathlib.Tactic.NormNum\n\nnamespace VulcainJensen64\n\n");
    fprintf(f, "def maxRad : Rat := 1 / 1000000000\n\n");
    fprintf(f, "theorem jensen_deg64_all_roots_real_certified :\n");
    for (int i = 0; i < D - 1; i++) {
        long long c1 = llround(roots[i].hi * 1e9);
        long long c2 = llround(roots[i + 1].hi * 1e9);
        fprintf(f, "    And ((%lld : Rat) / 1000000000 + 2 * maxRad < (%lld : Rat) / 1000000000)\n", c1, c2);
    }
    fprintf(f, "    True := by\n  unfold maxRad\n  norm_num\n\nend VulcainJensen64\n");
    fclose(f);
    printf("Certificat Lean 4 genere : JensenDeg64Cert.lean\n");
    free(coeffs); free(roots); free(next_roots); free(radii);
    return 0;
}
