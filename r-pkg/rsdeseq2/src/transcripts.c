#include <R.h>
#include <Rinternals.h>
#include <stdint.h>
#include <stddef.h>
#include "validation.h"
extern const char *rsdeseq2_r_last_error(void);
extern int rsdeseq2_r_rta_overdispersion(size_t, size_t, const double *const *, const size_t *, int, double, double *, double *, double *, double *);
extern int rsdeseq2_r_divided_counts(size_t, size_t, const double *, const double *, double *);
extern int rsdeseq2_r_length_factors(size_t, size_t, const double *, const double *, int, double *);
extern int rsdeseq2_r_usage(size_t, size_t, size_t, size_t, const double *, const double *, const double *, const double *, const double *, const double *, const double *, const double *, const int *, const double *, size_t, size_t, double, double *, int *, double *, int *);

static void checked(int status) {
    if (status) Rf_error("rsdeseq2 Rust backend: %s", rsdeseq2_r_last_error());
}
static void same_shape(SEXP x, SEXP counts, const char *name) {
    validate_matrix(x, name);
    if (matrix_rows(x) != matrix_rows(counts) || matrix_cols(x) != matrix_cols(counts))
        Rf_error("%s dimensions must match counts", name);
}
static SEXP like_counts(SEXP counts) {
    SEXP out = PROTECT(Rf_allocMatrix(REALSXP, (int)matrix_rows(counts), (int)matrix_cols(counts)));
    SEXP names = Rf_getAttrib(counts, R_DimNamesSymbol);
    if (names != R_NilValue) Rf_setAttrib(out, R_DimNamesSymbol, names);
    UNPROTECT(1);
    return out;
}

SEXP rsdeseq2_rta_overdispersion(SEXP resamples, SEXP gibbs) {
    if (TYPEOF(resamples) != VECSXP || XLENGTH(resamples) < 1)
        Rf_error("resamples must be a nonempty list of matrices");
    int kind = validate_integer_scalar(gibbs, 0, 1, "gibbs");
    R_xlen_t samples = XLENGTH(resamples), features = 0;
    const double **matrices = (const double **)R_alloc((size_t)samples, sizeof(*matrices));
    size_t *sizes = (size_t *)R_alloc((size_t)samples, sizeof(*sizes));
    for (R_xlen_t i = 0; i < samples; ++i) {
        SEXP matrix = VECTOR_ELT(resamples, i);
        validate_matrix(matrix, "resamples");
        if (i == 0) features = matrix_rows(matrix);
        if (matrix_rows(matrix) != features) Rf_error("resample matrices must have the same rows");
        matrices[i] = REAL(matrix);
        sizes[i] = (size_t)matrix_cols(matrix);
    }
    const char *names[] = {"overdispersion", "raw", "df", "prior", ""};
    SEXP out = PROTECT(Rf_mkNamed(VECSXP, names));
    for (int i = 0; i < 4; ++i) SET_VECTOR_ELT(out, i, Rf_allocVector(REALSXP, i < 3 ? features : 1));
    checked(rsdeseq2_r_rta_overdispersion((size_t)features, (size_t)samples, matrices, sizes, kind, NA_REAL,
        REAL(VECTOR_ELT(out, 0)), REAL(VECTOR_ELT(out, 1)), REAL(VECTOR_ELT(out, 2)), REAL(VECTOR_ELT(out, 3))));
    UNPROTECT(1);
    return out;
}

SEXP rsdeseq2_divided_counts(SEXP counts, SEXP overdispersion) {
    validate_matrix(counts, "counts");
    validate_vector(overdispersion, REALSXP, matrix_rows(counts), "overdispersion");
    SEXP out = PROTECT(like_counts(counts));
    checked(rsdeseq2_r_divided_counts((size_t)matrix_rows(counts), (size_t)matrix_cols(counts), REAL(counts),
        REAL(overdispersion), REAL(out)));
    UNPROTECT(1);
    return out;
}

SEXP rsdeseq2_length_factors(SEXP counts, SEXP lengths, SEXP poscounts) {
    validate_matrix(counts, "counts");
    same_shape(lengths, counts, "lengths");
    int method = validate_integer_scalar(poscounts, 0, 1, "poscounts");
    SEXP out = PROTECT(like_counts(counts));
    checked(rsdeseq2_r_length_factors((size_t)matrix_rows(counts), (size_t)matrix_cols(counts), REAL(counts),
        REAL(lengths), method, REAL(out)));
    UNPROTECT(1);
    return out;
}

SEXP rsdeseq2_usage(SEXP counts, SEXP design, SEXP sf, SEXP nf, SEXP weights, SEXP dispersions, SEXP beta,
                    SEXP base_mean, SEXP gene, SEXP n_genes, SEXP contrast, SEXP exact_limit, SEXP threads) {
    validate_matrix(counts, "counts");
    R_xlen_t features = matrix_rows(counts), samples = matrix_cols(counts);
    validate_design(design, samples, "design");
    R_xlen_t coefficients = matrix_cols(design);
    validate_normalization(counts, sf, nf, weights);
    if (sf == R_NilValue && nf == R_NilValue) Rf_error("size or normalization factors are required");
    validate_vector(dispersions, REALSXP, features, "dispersions");
    validate_design(beta, features, "coefficients");
    if (matrix_cols(beta) != coefficients) Rf_error("coefficients and design have different columns");
    validate_vector(base_mean, REALSXP, features, "base means");
    validate_vector(gene, INTSXP, features, "gene index");
    validate_vector(contrast, REALSXP, coefficients, "contrast");
    int genes = validate_integer_scalar(n_genes, 1, INT_MAX, "number of genes");
    int limit = validate_integer_scalar(exact_limit, 0, INT_MAX, "exactLimit");
    int workers = validate_integer_scalar(threads, 1, INT_MAX, "nproc");
    checked_product(features, 4);
    checked_product(genes, 7);
    const char *names[] = {"transcripts", "transcriptCodes", "genes", "geneCodes", ""};
    SEXP out = PROTECT(Rf_mkNamed(VECSXP, names));
    SET_VECTOR_ELT(out, 0, Rf_allocMatrix(REALSXP, (int)features, 4));
    SET_VECTOR_ELT(out, 1, Rf_allocMatrix(INTSXP, (int)features, 2));
    SET_VECTOR_ELT(out, 2, Rf_allocMatrix(REALSXP, genes, 7));
    SET_VECTOR_ELT(out, 3, Rf_allocMatrix(INTSXP, genes, 2));
    checked(rsdeseq2_r_usage((size_t)features, (size_t)samples, (size_t)coefficients, (size_t)genes, REAL(counts),
        REAL(design), sf == R_NilValue ? NULL : REAL(sf), nf == R_NilValue ? NULL : REAL(nf),
        weights == R_NilValue ? NULL : REAL(weights), REAL(dispersions), REAL(beta), REAL(base_mean), INTEGER(gene),
        REAL(contrast), (size_t)limit, (size_t)workers, NA_REAL, REAL(VECTOR_ELT(out, 0)),
        INTEGER(VECTOR_ELT(out, 1)), REAL(VECTOR_ELT(out, 2)), INTEGER(VECTOR_ELT(out, 3))));
    UNPROTECT(1);
    return out;
}
