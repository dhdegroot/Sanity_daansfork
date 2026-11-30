#ifndef SANITY_FIT_FORMULAE_HPP
#define SANITY_FIT_FORMULAE_HPP

#include <cmath>

// The formulae of the fit of one gene, and of its signal-to-noise, that the CPU (fit_frac.cpp, gene_fit.cpp) and the GPU (gpu/batch_fit.cu) share.
// nvcc compiles each function twice, once for the CPU and once for the GPU; g++ sees ordinary inline functions.
// A change here therefore changes both versions of Sanity.
//
// Only the loops over cells stay separate: the CPU adds the cells one after another, the GPU splits them over the
// threads of a block and adds the partial sums.
// Three parts of the fit are not shared, and must be kept in line by hand:
//   - The Lambert W function: the CPU uses Fukushima's method and an asymptotic series, the GPU Newton's method.
//   - The search for q_g (fit_fractions): the CPU starts each grid point from the previous one, the GPU from scratch.
//   - The residual of that search (residual_and_step), whose sum over cells is ordered differently on the two.
//
// "SI" in the comments is the Supplementary Information of Breda, Zavolan & van Nimwegen, Nat. Biotechnol. 2021.
// n_gc = umi_count, n_g = gene_total, N_c = cell total, v_g = gene_variance (or v_b = bin_variance at one grid point).

#ifdef __CUDACC__
#define SANITY_HOST_DEVICE __host__ __device__
#else
#define SANITY_HOST_DEVICE
#endif

// Q_c = log(N_c) + n_gc v_g + log(n_g v_g) (SI Eq. 24): the log of the Lambert W argument of a cell before q_g is
// subtracted. log_total_times_variance = log(n_g v_g).
SANITY_HOST_DEVICE inline double lambert_log_arg_base(double log_cell_total, double umi_count, double gene_variance,
                                                      double log_total_times_variance)
{
    return log_cell_total + umi_count * gene_variance + log_total_times_variance;
}

// x*_gc = log(f*_gc) + log(n_g) - log(N_c), the LTQ of a cell from its fraction f*_gc.
SANITY_HOST_DEVICE inline double ltq_from_fraction(double fraction, double log_gene_total, double log_cell_total)
{
    return std::log(fraction) + log_gene_total - log_cell_total;
}

// The sums over cells at one v_g that the likelihood and the error bars need.
// With w_gc = n_g f*_gc v_g + 1, the posterior variance of a cell with mu_g fixed is v_gc = v_g / w_gc, and
// <v> = v_g sum_inverse_curvature / C and v_g - <v> = v_g sum_shrinkage / C, both without cancellation.
// No default values, so that the GPU can keep arrays of it in shared memory; `CellSums sums{}` starts it at zero.
struct CellSums
{
    double sum_ltq;                // sum_c x*_gc
    double sum_shrinkage;          // sum_c (w_gc - 1) / w_gc = sum_c n_g f*_gc v_g / (n_g f*_gc v_g + 1)
    double sum_inverse_curvature;  // sum_c 1 / w_gc

    // Adds the sums of other cells, as the GPU does when it combines the sums of its threads.
    SANITY_HOST_DEVICE void add(const CellSums &other)
    {
        sum_ltq += other.sum_ltq;
        sum_shrinkage += other.sum_shrinkage;
        sum_inverse_curvature += other.sum_inverse_curvature;
    }
};

// Adds one cell to the sums of CellSums. total_times_variance = n_g v_g.
SANITY_HOST_DEVICE inline void add_cell_to_cell_sums(CellSums &sums, double ltq, double fraction, double total_times_variance)
{
    sums.sum_ltq += ltq;
    const double scaled_expected_count = total_times_variance * fraction; // n_g f*_gc v_g
    const double curvature = scaled_expected_count + 1.0;                  // w_gc = n_g f*_gc v_g + 1
    sums.sum_shrinkage += scaled_expected_count / curvature;               // C times the average shrinkage, the last term of the log determinant
    sums.sum_inverse_curvature += 1.0 / curvature;
}

// sigma_mu^2 at one v_g: <v> / (C (1 - <v>/v_g)), written with the sums of CellSums.
SANITY_HOST_DEVICE inline double mean_ltq_error_sq_from_sums(const CellSums &sums, double gene_variance, int num_cells)
{
    return gene_variance * sums.sum_inverse_curvature / (num_cells * sums.sum_shrinkage);
}

// The sums over cells of the log likelihood at one grid point, besides those of CellSums.
struct LikelihoodSums
{
    CellSums cell;
    double sum_counts_times_ltq; // sum_c n_gc x*_gc, the data term of the log posterior
    double sum_fractions;        // sum_c f*_gc, which is one up to the Newton tolerance
    double sum_centred_ltq_sq;   // sum_c (x*_gc - centre)^2
    double sum_log_curvature;    // sum_c log(n_g f*_gc v_b + 1), the per-cell part of the log determinant

    SANITY_HOST_DEVICE void add(const LikelihoodSums &other)
    {
        cell.add(other.cell);
        sum_counts_times_ltq += other.sum_counts_times_ltq;
        sum_fractions += other.sum_fractions;
        sum_centred_ltq_sq += other.sum_centred_ltq_sq;
        sum_log_curvature += other.sum_log_curvature;
    }
};

// Adds one cell to the sums of the log likelihood. centre = log(n_g) - q_g, total_times_variance = n_g v_b.
// log1p is used for log(n_g f*_gc v_b + 1) because n_g f*_gc v_b is often much smaller than one.
SANITY_HOST_DEVICE inline void add_cell_to_likelihood_sums(LikelihoodSums &sums, double umi_count, double fraction,
                                                           double ltq, double centre, double total_times_variance)
{
    sums.sum_counts_times_ltq += umi_count * ltq;
    sums.sum_fractions += fraction;
    const double deviation = ltq - centre;
    sums.sum_centred_ltq_sq += deviation * deviation;
    sums.sum_log_curvature += std::log1p(total_times_variance * fraction);
    add_cell_to_cell_sums(sums.cell, ltq, fraction, total_times_variance);
}

// What one grid point contributes to stage 1 besides q_g.
struct BinSummary
{
    double log_likelihood;     // L(v_b)
    double mean_ltq;           // mu_g(v_b) = <x*>
    double mean_ltq_error_sq;  // sigma_mu^2(v_b)
};

// L(v_b), the log marginal likelihood at one grid point, with the mean LTQ and its variance at that point, from the
// sums over cells. centre = log(n_g) - q_g.
// L(v_b) is the log posterior at the optimum x*_gc = log(f*_gc) + log(n_g) - log(N_c) minus half the log
// determinant of the posterior precision matrix over the cells.
// The quadratic term of the log posterior is summed around log(n_g) - q_g, which is <x*> at the exact optimum, and
// then moved to the actual mean <x*>: sum_c (x_c - <x>)^2 = sum_c (x_c - m)^2 - C (<x> - m)^2 for any m.
// This L(v_b) equals the one of the 2021 SI (Eqs. 20, 32, 33) up to a constant that does not depend on v_b, so the
// posterior over the grid and the selected v_g are unchanged.
SANITY_HOST_DEVICE inline BinSummary bin_summary_from_sums(const LikelihoodSums &sums, int num_cells, double gene_total,
                                                           double bin_variance, double centre)
{
    BinSummary summary;
    summary.mean_ltq = sums.cell.sum_ltq / num_cells; // <x*>
    summary.mean_ltq_error_sq = mean_ltq_error_sq_from_sums(sums.cell, bin_variance, num_cells);
    const double mean_offset = summary.mean_ltq - centre; // <x*> - centre
    const double sum_ltq_deviation_sq = sums.sum_centred_ltq_sq - num_cells * mean_offset * mean_offset; // sum_c (x*_gc - <x*>)^2
    // The log posterior at the optimum.
    const double log_posterior = -0.5 * (num_cells - 1) * std::log(bin_variance)
                                 + sums.sum_counts_times_ltq - gene_total * sums.sum_fractions
                                 - sum_ltq_deviation_sq / (2.0 * bin_variance);
    // The log determinant of the posterior precision matrix over the cells.
    const double log_det_precision = -num_cells * std::log(bin_variance) + sums.sum_log_curvature
                                     + std::log(sums.cell.sum_shrinkage / num_cells);
    summary.log_likelihood = log_posterior - 0.5 * log_det_precision; // L(v_b)
    return summary;
}

// The estimates of one cell at one v_g besides x*_gc.
struct CellErrorBars
{
    double ltq_error_sq;          // epsilon_gc^2, the posterior variance of x_gc
    double measured_ltq;          // x^m_gc, the measurement LTQ
    double measured_ltq_error_sq; // 1/(n_g f*_gc), its squared error bar
};

// The error bars and the measurement LTQ of one cell at one v_g, from its fraction f*_gc, its x*_gc, the mean
// <x*> and sum_shrinkage of CellSums. expected_count = n_g f*_gc, gene_variance = v_g.
SANITY_HOST_DEVICE inline CellErrorBars cell_error_bars(double expected_count, double ltq, double mean_ltq,
                                                        double gene_variance, double sum_shrinkage)
{
    const double scaled_expected_count = expected_count * gene_variance;                // n_g f*_gc v_g
    const double renormalised_variance = gene_variance / (scaled_expected_count + 1.0); // v_gc, the posterior variance with mu_g fixed
    CellErrorBars bars;
    // epsilon_gc^2 = v_gc + (1/C) v_gc^2 / (v_g - <v>), with C (v_g - <v>) = v_g sum_shrinkage.
    bars.ltq_error_sq = renormalised_variance + renormalised_variance * renormalised_variance / (gene_variance * sum_shrinkage);
    bars.measured_ltq = ltq + (ltq - mean_ltq) / scaled_expected_count; // x*_gc with the prior divided out
    bars.measured_ltq_error_sq = 1.0 / expected_count;                   // the inverse of the Poisson precision n_g f*_gc
    return bars;
}

// One cell's term of the signal-to-noise of a gene: ((x*_gc - mu_g) / epsilon_gc)^2, the squared deviation of its LTQ from the mean in units of its error bar.
// ltq_error_sq = epsilon_gc^2.
SANITY_HOST_DEVICE inline double squared_deviation_in_error_bars(double ltq, double mean_ltq, double ltq_error_sq)
{
    const double deviation = ltq - mean_ltq;
    return deviation * deviation / ltq_error_sq;
}

// The signal-to-noise of a gene, the root mean square over the cells of (x*_gc - mu_g) / epsilon_gc, from the sum over the cells of squared_deviation_in_error_bars.
SANITY_HOST_DEVICE inline double signal_to_noise_from_sum(double sum_squared_ratio, int num_cells)
{
    return std::sqrt(sum_squared_ratio / num_cells);
}

#endif
