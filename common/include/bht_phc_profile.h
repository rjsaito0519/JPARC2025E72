#ifndef BHT_PHC_PROFILE_H
#define BHT_PHC_PROFILE_H
#include <memory>
#include <string>
#include <vector>
#include "config.h"
class TH2D;
class TCanvas;
class TProfile;
class TDirectory;
namespace bht_phc {
struct Options {
    bool enabled = true;
    int max_iterations = 5;
    double half_width = 1.2;
    double max_half_width = 2.5;
    double peak_margin = 0.6;
    double min_bin_effective_entries = 30.;
    double min_fit_entries = 300.;
    double min_coverage = 0.8;
    int min_points = 6;
    double min_peak_significance = 5.;
    double min_peak_gain_ns = 0.01;
    double min_peak_gain_fraction = 0.05;
    double convergence_ns = 0.003;
};
struct Diagnostics {
    std::string method = "fixed";
    std::string reason;
    int iterations_tried = 0;
    int selected_iteration = 0;
    int peak_points = 0;
    double initial_peak_rms = -1.;
    double selected_peak_rms = -1.;
    double reference_entries = 0.;
    double selected_entries = 0.;
    double coverage = 0.;
    double half_width_min = 0.;
    double half_width_max = 0.;
};
// Bounds are per x bin; TH2 bin errors carry sum of individual weights squared.
// This never treats a bin count as one weighted pseudo-event.
std::unique_ptr<TProfile> profile_in_band(const TH2D& histogram,
    const std::vector<double>& lower, const std::vector<double>& upper,
    const std::string& name, double min_effective_entries = 0.);
FitResult fit(TH2D* histogram, TCanvas* canvas, int pad,
    Diagnostics* diagnostics = nullptr, TDirectory* output = nullptr,
    const Options& options = Options{});
void write_diagnostics(const std::vector<std::vector<Diagnostics>>& sides,
    TDirectory* output);
}
#endif
