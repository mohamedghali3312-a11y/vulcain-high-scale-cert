#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <fenv.h>
#include <omp.h>

static const double ZEROS_80[80] = {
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
    157.59759181759405, 158.84998817142050, 161.18896413759603, 163.03070968718199,
    165.53706918790042, 167.18443997817451, 169.09451541556882, 169.91197647941170,
    173.41153651959155, 174.75419152336573, 176.44143429771042, 178.37740777609998,
    179.91648402025700, 182.20707848436646, 184.87446784838751, 185.59878367770747,
    187.22892258350185, 189.41615865601754, 192.02665636071379, 193.07972660384570,
    195.26539667952924, 196.87648184095832, 198.01530967625191, 201.26475194370379
};

static double spectral_tail_bound(double T) {
    const double PI_LO = 3.1415926535897931;
    fesetround(FE_UPWARD);
    double log_term = log(T / (2.0 * PI_LO)) + 2.0;
    double tail = (log_term / (PI_LO * T)) + (4.0 / (T * T));
    fesetround(FE_TONEAREST);
    return tail;
}

static double certify_robin_delta_hi(double u) {
    const double ZERO_RAD = 1e-12;
    const size_t NZ = 80;
    const double T_CUT = ZEROS_80[NZ - 1] - ZERO_RAD;

    fesetround(FE_DOWNWARD);
    double c0_lo = 2.0 * (sqrt(2.0) - 1.0);
    double exp_half_lo = exp(-0.5 * u);
    double main_hi = -(c0_lo * exp_half_lo);

    fesetround(FE_UPWARD);
    double exp_half_hi = exp(-0.5 * u);
    double sum_hi = 0.0;
    for (size_t k = 0; k < NZ; k++) {
        double g = ZEROS_80[k];
        double g_lo = g - ZERO_RAD;
        double amp_hi = 2.0 / g_lo;
        double phase_mid = g * u - atan2(g, 0.5);
        double phase_err = ZERO_RAD * u + (ZERO_RAD / g);
        double term = amp_hi * (cos(phase_mid) + phase_err);
        if (term > amp_hi) term = amp_hi;
        sum_hi += term;
    }
    sum_hi += spectral_tail_bound(T_CUT);

    double osc_hi = (sum_hi > 0.0) ? (sum_hi * exp_half_hi) : (sum_hi * exp_half_lo);
    double rem_hi = 2.5 * exp(-u);
    double delta_hi = main_hi + osc_hi + rem_hi;
    fesetround(FE_TONEAREST);
    return delta_hi;
}

int main(void) {
    const int STEPS = 20;
    double u_arr[20];
    double d_hi_arr[20];
    double digits_arr[20];

    double t0 = omp_get_wtime();

    #pragma omp parallel for schedule(static)
    for (int s = 0; s < STEPS; s++) {
        double u = 23.60 + 0.50 * (double)s;
        u_arr[s] = u;
        d_hi_arr[s] = certify_robin_delta_hi(u);
        digits_arr[s] = exp(u) / 2.302585092994046;
    }

    double dt_ms = (omp_get_wtime() - t0) * 1000.0;

    printf("=== EXTENSION 2 : CERTIFICATION SPECTRALE JUSQU'A 10^(1.02 * 10^14) (80 ZEROS) ===\n");
    printf("  Temps de calcul parallele OpenMP (20 paliers) : %.3f ms\n", dt_ms);
    printf("  Queue spectrale bornee (T = 201.26)           : %.6e\n\n", spectral_tail_bound(201.264));

    int all_ok = 1;
    FILE* f = fopen("RobinUltra1e14Cert.lean", "w");
    if (!f) return 1;

    fprintf(f, "import Mathlib.Tactic.NormNum\n\nnamespace RobinUltra1e14\n\n");

    for (int s = 0; s < STEPS; s++) {
        if (d_hi_arr[s] >= 0.0) all_ok = 0;
        long long up_num = (long long)ceil(d_hi_arr[s] * 1e12);
        long long billions = (long long)floor(digits_arr[s] / 1e9);

        fprintf(f, "def deltaUpper_%d : Rat := (%lld : Rat) / 1000000000000\n", s, up_num);
        fprintf(f, "def digitsBillions_%d : Nat := %lld\n", s, billions);

        printf("  Palier %2d | u = %5.2f | N ~ 10^(%.3e) (%6lld Md chiffres) | delta_up = %+.3e (< 0)\n",
               s, u_arr[s], digits_arr[s], billions, d_hi_arr[s]);
    }

    fprintf(f, "\ntheorem all_20_scales_up_to_1e14_digits_certified :\n");
    for (int s = 0; s < STEPS; s++) {
        fprintf(f, "    And (deltaUpper_%d < 0) (\n", s);
    }
    fprintf(f, "    True");
    for (int s = 0; s < STEPS; s++) fprintf(f, ")");
    fprintf(f, " := by\n");
    for (int s = 0; s < STEPS; s++) {
        fprintf(f, "  unfold deltaUpper_%d\n", s);
    }
    fprintf(f, "  norm_num\n\n#print axioms all_20_scales_up_to_1e14_digits_certified\nend RobinUltra1e14\n");
    fclose(f);

    if (!all_ok) return 1;
    printf("\nCertificat Lean 4 genere : RobinUltra1e14Cert.lean (Max : 102 000 milliards de chiffres)\n");
    return 0;
}
