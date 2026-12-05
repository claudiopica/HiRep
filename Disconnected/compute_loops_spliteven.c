/*******************************************************************************
 * Disconnected loops with the split-even frequency-splitting ladder
 * ([Giusti et al, arXiv:1903.10447, eqs. 5.8, 6.1], no hopping expansion).
 * Same estimand, normalisation and [CORR] line format as compute_loops_smeared
 * (disc:source_type = 6).  See docs/spliteven/USER_GUIDE.md.
 *
 * NOCOMPILE= BC_T_SF_ROTATED || BC_T_SF
 * NOCOMPILE= BC_T_THETA || BC_X_THETA || BC_Y_THETA || BC_Z_THETA
 * NOCOMPILE= WITH_GPU
 *******************************************************************************/

#include "libhr.h"
#include "Observables/spliteven.h"
#include <string.h>

#if defined(BC_T_SF_ROTATED) && defined(BC_T_SF)
#error This code does not work with the Schroedinger functional !!!
#endif
#ifdef FERMION_THETA
#error This code does not work with the fermion twisting !!!
#endif

typedef struct input_loops {
    char mstring[256];
    double precision;
    double csw;
    int n_smr;
    double alpha;
    char configlist[256];
    /* split-even */
    char se_masses[256];
    int se_nhits;
    char se_hits_per_level[256];
    int heavy_source_type;
    int print_levels;
    input_record_t read[14];
} input_loops;

#define init_input_loops(varname)                                                                                  \
    {                                                                                                              \
        .read = {                                                                                                  \
            { "Fermion mass", "disc:mass = %s", STRING_T, (varname).mstring },                                     \
            { "inverter precision", "disc:precision = %lf", DOUBLE_T, &(varname).precision },                      \
            { "Configuration list:", "disc:configlist = %s", STRING_T, &(varname).configlist },                    \
            { "csw", "disc:csw = %lf", DOUBLE_T, &(varname).csw },                                                 \
            { "n_smr", "disc:n_smr = %d", INT_T, &(varname).n_smr },                                               \
            { "alpha", "disc:alpha = %lf", DOUBLE_T, &(varname).alpha },                                           \
            { "heavier masses", "se:masses = %s", STRING_T, (varname).se_masses },                                 \
            { "assembled hits per cnfg", "se:nhits = %d", INT_T, &(varname).se_nhits },                            \
            { "sub-hits per level", "se:hits_per_level = %s", STRING_T, (varname).se_hits_per_level },             \
            { "heavy source type", "se:heavy_source_type = %d", INT_T, &(varname).heavy_source_type },             \
            { "print per-level rows", "se:print_levels = %d", INT_T, &(varname).print_levels },                    \
            { NULL, NULL, INT_T, NULL }                                                                            \
        }                                                                                                          \
    }

typedef struct input_HYP {
    double weight[3];
    input_record_t read[4];
} input_HYP;

#define init_input_HYP(varname)                                                                  \
    {                                                                                            \
        .read = {                                                                                \
            { "HYP smearing weight[0]", "HYP:weight0 = %lf", DOUBLE_T, &((varname).weight[0]) }, \
            { "HYP smearing weight[1]", "HYP:weight1 = %lf", DOUBLE_T, &((varname).weight[1]) }, \
            { "HYP smearing weight[2]", "HYP:weight2 = %lf", DOUBLE_T, &((varname).weight[2]) }, \
            { NULL, NULL, INT_T, NULL }                                                          \
        }                                                                                        \
    }

char input_filename[256] = "input_file_spliteven";

input_loops disc_var = init_input_loops(disc_var);
input_HYP HYP_var = init_input_HYP(HYP_var);

static void noise_source(spinor_field *eta, int level, int hit, int sub, void *ctx) {
    (void)level; (void)hit; (void)sub; (void)ctx;
    create_z2_volume_source(eta);
}

/* split "a;b;c" into doubles; returns count */
static int parse_list(const char *s, double *v, int max) {
    char buf[256];
    strncpy(buf, s, 255);
    buf[255] = 0;
    int n = 0;
    for (char *tok = strtok(buf, ";, "); tok != NULL; tok = strtok(NULL, ";, ")) {
        error(n >= max, 1, "compute_loops_spliteven", "too many entries in list");
        char *end;
        v[n] = strtod(tok, &end);
        error(*end != 0, 1, "compute_loops_spliteven", "cannot parse number in list '%s'", tok);
        n++;
    }
    return n;
}

int main(int argc, char *argv[]) {
    FILE *list;
    char list_filename[256] = "";
    char cnfg_filename[256] = "";
    double m[64];
    int n_l[64];

    Timer clock;
    timer_set(&clock);

    setup_process(&argc, &argv);
    setup_gauge_fields();

    /* defaults, then read (read_input leaves missing keys untouched) */
    disc_var.precision = 1e-24;
    disc_var.csw = 0.;
    disc_var.n_smr = 0;
    disc_var.alpha = 0.;
    disc_var.se_masses[0] = 0;
    disc_var.se_nhits = 1;
    disc_var.se_hits_per_level[0] = 0;
    disc_var.heavy_source_type = 0;
    disc_var.print_levels = 1;
    read_input(disc_var.read, get_input_filename());
    HYP_var.weight[0] = HYP_var.weight[1] = HYP_var.weight[2] = 0.;
    read_input(HYP_var.read, get_input_filename());

    /* validate */
    se_ladder_par par;
    m[0] = atof(disc_var.mstring);
    int nh = parse_list(disc_var.se_masses, m + 1, 62);
    par.M = nh + 1;
    error(nh < 1, 1, "compute_loops_spliteven", "se:masses must list at least one heavier mass");
    for (int k = 1; k < par.M; k++) {
        error(!(m[k] > m[k - 1]), 1, "compute_loops_spliteven", "masses must be strictly ascending and > disc:mass (m[%d]=%g)", k, m[k]);
    }
    error(disc_var.se_nhits < 1, 1, "compute_loops_spliteven", "se:nhits must be >= 1");
    error(disc_var.n_smr < 0, 1, "compute_loops_spliteven", "disc:n_smr must be >= 0");
    error(disc_var.heavy_source_type != 0 && disc_var.heavy_source_type != 6, 1, "compute_loops_spliteven",
          "se:heavy_source_type must be 0 or 6");
    error(!(disc_var.precision > 0.), 1, "compute_loops_spliteven", "disc:precision must be > 0");
    if (disc_var.se_hits_per_level[0] == 0) {
        for (int k = 0; k < par.M; k++) {
            n_l[k] = 1;
        }
    } else {
        double tmp[64];
        int n = parse_list(disc_var.se_hits_per_level, tmp, 64);
        error(n != par.M, 1, "compute_loops_spliteven", "se:hits_per_level needs %d entries (M), found %d", par.M, n);
        for (int k = 0; k < par.M; k++) {
            n_l[k] = (int)tmp[k];
            error(n_l[k] < 1 || tmp[k] != n_l[k], 1, "compute_loops_spliteven", "se:hits_per_level entries must be integers >= 1");
        }
    }
    par.m = m;
    par.N = disc_var.se_nhits;
    par.n_l = n_l;
    par.heavy_type = disc_var.heavy_source_type;
    par.print_levels = disc_var.print_levels;

    strcpy(list_filename, disc_var.configlist);
    lprintf("MAIN", 0, "list_filename = %s \n", list_filename);
    error((list = fopen(list_filename, "r")) == NULL, 1, "main [compute_loops_spliteven.c]", "Failed to open list file\n");

#if defined(WITH_CLOVER) || defined(WITH_EXPCLOVER)
    set_csw(&disc_var.csw);
#endif
    init_BCs(NULL);

    lprintf("MAIN", 0, "HYP parameter smearing: %f, %f, %f\n", HYP_var.weight[0], HYP_var.weight[1], HYP_var.weight[2]);
    lprintf("MAIN", 0, "Inverter precision = %e\n", disc_var.precision);
    for (int k = 0; k < par.M; k++) {
        lprintf("MAIN", 0, "Mass[%d] = %f   sub-hits n[%d] = %d%s\n", k, m[k], k, n_l[k],
                k == par.M - 1 ? "  (heavy level)" : "  (gap to next mass)");
    }
    lprintf("MAIN", 0, "nhits = %d\n", par.N);
    lprintf("MAIN", 0, "Number of Gaussian smearing levels = %d\n", disc_var.n_smr);
    lprintf("MAIN", 0, "Smearing parameter alpha = %f\n", disc_var.alpha);
    lprintf("MAIN", 0, "Split-even ladder with M = %d masses, heavy source type %d, print_levels %d\n", par.M, par.heavy_type,
            par.print_levels);

    se_prod_solver *ps = se_prod_solver_new(disc_var.precision);
    se_ctx ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.n_smr = disc_var.n_smr;
    ctx.alpha = disc_var.alpha;
    ctx.solve = se_prod_solve;
    ctx.solve_ctx = ps;
    ctx.source = noise_source;
    ctx.release = (void (*)(void *))se_prod_solver_release;
    ctx.precision = disc_var.precision;
    for (int k = 0; k < 3; k++) {
        ctx.HYP_weight[k] = HYP_var.weight[k];
    }
    se_ctx_init(&ctx);

    suNg_field *HYP = alloc_suNg_field(&glattice);
    suNf_field *HYP_f = alloc_suNf_field(&glattice);
    ctx.HYP_f = HYP_f;
    hr_complex *L = malloc(sizeof(hr_complex) * (size_t)par.N * SE_NGAMMA * GLB_T);

    int i = 0;
    while (++i) {
        if (list != NULL) {
            if (fscanf(list, "%s", cnfg_filename) == 0 || feof(list)) { break; }
        }
        Timer cfg_clock;
        timer_set(&cfg_clock);

        lprintf("MAIN", 0, "Configuration from %s\n", cnfg_filename);
        read_gauge_field(cnfg_filename);
        represent_gauge_field();
        lprintf("TEST", 0, "<p> %1.6f\n", avr_plaquette());
        full_plaquette();

        /* smearing links, built exactly as in measure_loops_smeared (loop_tools.c:539-549) */
        HYP_smearing(HYP, u_gauge, HYP_var.weight);
        represent_smeared_field(HYP, HYP_f);

        lprintf("CORR", 0, "Number of noise vector : nhits = %i \n", par.N);
        lprintf("CORR", 0, "Split-even frequency-splitting ladder, M=%d masses, volume noise, Gaussian smearing + HYP smearing at the sink\n", par.M);
        se_prod_solver_release(ps);
        se_ladder(&ctx, &par, L, NULL);
        se_print_corr(L, par.N);
        lprintf("SPLITEVEN", 0, "solver: %ld solves, max true residual %.3e\n", se_prod_solver_nsolves(ps), se_prod_solver_maxres(ps));

        double elapsed_sec = timer_lap(&cfg_clock) * 1.e-6;
        lprintf("TIMING", 0, "Inversions and contractions for configuration  [%s] done [%lf sec]\n", cnfg_filename, elapsed_sec);
        if (list == NULL) { break; }
    }

    if (list != NULL) { fclose(list); }
    free(L);
    free_suNg_field(HYP);
    free_suNf_field(HYP_f);
    se_ctx_free(&ctx);
    se_prod_solver_free(ps);

    double total = timer_lap(&clock) * 1.e-6;
    lprintf("TIMING", 0, "Total time %lf sec\n", total);
    finalize_process();
    return 0;
}
