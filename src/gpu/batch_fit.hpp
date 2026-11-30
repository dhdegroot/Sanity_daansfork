#ifndef SANITY_GPU_BATCH_FIT_HPP
#define SANITY_GPU_BATCH_FIT_HPP

#include <memory>
#include <string>
#include <vector>

#include "gene_fit.hpp"

// The fit of gene_fit.cpp for a batch of genes on one CUDA device, for the MLE, MAP and EAP methods.
// This header has no CUDA dependency: batch_fit.cu implements it, and batch_fit_stub.cpp stands in when Sanity is
// built without CUDA, so that the rest of Sanity compiles the same either way.
//
// "SI" in the comments is the Supplementary Information of Breda, Zavolan & van Nimwegen, Nat. Biotechnol. 2021.
// Index letters at the end of a name give what an array runs over: g = genes, c = cells, b = grid points of the gene variance v_g.
// Arrays over two indices are row-major, e.g. umi_counts_gc holds the counts of the first gene in every cell, then of the second gene.

namespace sanity::gpu
{

// One CUDA device visible to this process: a GPU, or a MIG slice of one.
struct DeviceInfo
{
    int index = 0;                      // The CUDA device number.
    std::string name;                   // As CUDA reports it, e.g. "NVIDIA B200 MIG 1g.23gb".
    int multiprocessors = 0;            // The number of streaming multiprocessors, which sets the device's speed.
    double memory_gb = 0.0;             // Total device memory.
    bool build_supports_device = false; // This build of Sanity contains GPU code that the device can run.
};

// The devices visible to this process. Empty if there are none, if the driver cannot be used, or if Sanity was built
// without GPU support; `reason` then says which.
std::vector<DeviceInfo> list_devices(std::string &reason);

// Fits batches of genes on one device. Each object belongs to one host thread.
class BatchFitter
{
public:
    // Makes device `device` current for the calling thread and allocates the memory for up to `max_genes_per_fit`
    // genes at a time. log_cell_totals_c = log(N_c) (SI Eq. 9), sum_cell_totals = sum_c N_c, variance_grid_b = v_b.
    // `want_posterior_ltqs` and `want_measured_ltqs` say which per-cell estimates estimate_at_selected_variance must
    // provide.
    BatchFitter(int device, const std::vector<double> &log_cell_totals_c, double sum_cell_totals,
                const std::vector<double> &variance_grid_b, int max_genes_per_fit, bool want_posterior_ltqs,
                bool want_measured_ltqs);
    ~BatchFitter();
    BatchFitter(const BatchFitter &) = delete;
    BatchFitter &operator=(const BatchFitter &) = delete;

    // The largest number of genes that fit in the free memory of `device` at once, at most `requested_genes`.
    static int genes_that_fit_in_memory(int device, int num_cells, int num_bins, bool want_posterior_ltqs,
                                        bool want_measured_ltqs, int requested_genes);

    // Stage 1 of get_gene_expression_level for `num_genes` genes: q_g(v_b) (SI Eq. 22) and L(v_b) at every grid point.
    // umi_counts_gc = n_gc (SI Eq. 13), gene_totals_g = n_g (SI Eq. 15); the outputs are num_genes x num_bins.
    // The counts stay on the device for estimate_at_selected_variance.
    void fit_variance_grid(const double *umi_counts_gc, const double *gene_totals_g, int num_genes,
                           double *log_weighted_total_gb, double *log_likelihood_gb);

    // Stage 2 for the genes of the last fit_variance_grid call, each at its grid point selected_bin_g[g], with log_weighted_total_g[g] = q_g at that point.
    // It fills mean_ltq_g = mu_g, mean_ltq_error_sq_g = sigma_mu^2 and signal_to_noise_g, and computes the per-cell estimates, which stay on the device until copy_cell_estimates_from_gpu.
    void estimate_at_selected_variance(const std::vector<int> &selected_bin_g,
                                       const std::vector<double> &log_weighted_total_g,
                                       std::vector<double> &mean_ltq_g, std::vector<double> &mean_ltq_error_sq_g,
                                       std::vector<double> &signal_to_noise_g);

    // Copies the per-cell estimates of genes [first_gene, first_gene + num_genes) of the last
    // estimate_at_selected_variance call into results[0..num_genes): ltq_c and ltq_error_sq_c if the fitter was made
    // with `want_posterior_ltqs`, measured_ltq_c and measured_ltq_error_sq_c if with `want_measured_ltqs`.
    // The other vectors are left as they are.
    void copy_cell_estimates_from_gpu(int first_gene, int num_genes, RowComputation *results);

private:
    // Everything the fitter keeps between calls: the sizes, a few host copies, and the device memory.
    // It is defined in batch_fit.cu, so that this header needs no CUDA types.
    struct FitterState;
    std::unique_ptr<FitterState> state_;
};

} // namespace sanity::gpu

#endif
