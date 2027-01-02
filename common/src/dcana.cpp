#include <cmath>
#include <iostream>
#include <limits>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include "dc_tdc_fit.h"

#include <TLegend.h>

#include "ana_helper.h"

namespace ana_helper {

namespace {


constexpr Double_t kTdcFitWidth = 80.0;

struct DcTdcCandidate {
    FitResult result;
    double objective = std::numeric_limits<double>::infinity();
};

FitResult dc_tdc_fit_impl(TH1D *h, TCanvas *c, Int_t n_c,
                         const DcTdcFitOptions *options)
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    FitResult invalid;
    invalid.par.assign(4, nan);
    invalid.err.assign(4, nan);
    invalid.additional.assign(3, nan);
    invalid.fit_method = "dc_tdc_invalid_input";
    // A previous QA draw may have selected a visible axis range. Analysis always
    // starts from all regular bins; explicit fitting bounds are handled below.
    if (h) h->GetXaxis()->SetRange(0, 0);
    if (!h || h->GetEntries() <= 0 || !std::isfinite(h->GetMaximum()) ||
        h->GetMaximum() <= 0) return invalid;

    const double peak = h->GetMaximum();
    const double xpeak = h->GetBinCenter(h->GetMaximumBin());
    const double bin_width = h->GetBinWidth(h->GetMaximumBin());
    double lower = std::max(xpeak - 5.0, h->GetXaxis()->GetXmin());
    double upper = std::min(xpeak - 5.0 + kTdcFitWidth, h->GetXaxis()->GetXmax());
    if (options && options->range_override) {
        lower = options->lower;
        upper = options->upper;
    }
    invalid.additional[1] = lower;
    invalid.additional[2] = upper;
    invalid.fit_method = "dc_tdc_invalid_settings";
    if (!std::isfinite(lower) || !std::isfinite(upper) || lower >= upper ||
        lower < h->GetXaxis()->GetXmin() || upper > h->GetXaxis()->GetXmax() ||
        upper - lower < 4.0 * bin_width) return invalid;
    const double span = upper - lower;
    const double min_sigma = 0.1 * bin_width;

    std::vector<double> tail;
    double first_observed = nan, last_observed = nan;
    double left_sum = 0.0, right_sum = 0.0, left_variance = 0.0, right_variance = 0.0;
    int left_bins = 0, right_bins = 0;
    for (int i = 1; i <= h->GetNbinsX(); ++i) {
        const double x = h->GetBinCenter(i);
        const double count = h->GetBinContent(i);
        if (x >= lower && x <= upper && (!std::isfinite(count) || count < 0)) return invalid;
        if (x >= lower && x <= upper) {
            if (!std::isfinite(first_observed)) first_observed = x;
            last_observed = x;
            const double error = h->GetBinError(i);
            if (!std::isfinite(error)) return invalid;
            if (x < lower + 0.25 * span) {
                left_sum += count; left_variance += error * error; ++left_bins;
            }
            if (x > upper - 0.25 * span) {
                right_sum += count; right_variance += error * error; ++right_bins;
            }
        }
        if (x > lower + 0.8 * span && x < upper) tail.push_back(count);
    }
    double background = 0.0;
    if (!tail.empty()) {
        std::sort(tail.begin(), tail.end());
        background = tail[tail.size() / 2];
    }
    background = std::clamp(background, 0.0, peak * 0.99);
    double midpoint = xpeak + 10.0;
    for (int i = h->GetMaximumBin(); i <= h->GetNbinsX(); ++i) {
        if (h->GetBinCenter(i) < upper && h->GetBinContent(i) < (peak + background) / 2.0) {
            midpoint = h->GetBinCenter(i);
            break;
        }
    }
    if (options && options->initial_override) {
        for (double x : options->initial) if (!std::isfinite(x)) return invalid;
        const auto &p = options->initial;
        if (p[0] <= 0 || p[0] > peak || p[1] <= lower || p[1] >= upper ||
            p[2] <= min_sigma || p[2] >= span || p[3] < 0 || p[3] >= peak) return invalid;
    }

    // Covariance alone cannot distinguish a real edge from a flat histogram:
    // amplitude/background degeneracy can otherwise put a tiny edge below the
    // first observed bin. Require an observed falling contrast, using the
    // histogram's count uncertainties, before accepting any fitted shape.
    const double contrast_variance = left_bins && right_bins ?
        left_variance / (left_bins * left_bins) + right_variance / (right_bins * right_bins) : nan;
    const double contrast = left_bins && right_bins ?
        left_sum / left_bins - right_sum / right_bins : nan;
    if (!std::isfinite(contrast_variance) || contrast_variance <= 0 ||
        !std::isfinite(contrast) || contrast < 3.0 * std::sqrt(contrast_variance)) {
        invalid.fit_method = "dc_tdc_no_resolved_edge";
        if (c) {
            c->cd(n_c);
            h->GetXaxis()->SetRangeUser(std::max(h->GetXaxis()->GetXmin(), lower - 40.0), upper);
            h->Draw();
            c->Update();
        }
        return invalid;
    }

    // Keep the original erfc model and likelihood/chi-square choice. Bound only
    // physically identifiable shape/background parameters; E/M are not required
    // for the central-value minimization and can destabilize sparse histograms.
    const TString option = peak > 500.0 ? "0QRSN" : "0QRSLN";
    DcTdcCandidate best, diagnostic;
    const int attempts = options && options->initial_override ? 1 : 6;
    for (int seed = 0; seed < attempts; ++seed) {
        const TString pre_name = Form("dc_t0_%s_prefit_%d", h->GetName(), seed);
        TF1 prefit(pre_name, "[0]*TMath::Erfc((x-[1])/[2])+[3]", lower, upper);
        double mu = seed >= 3 ? xpeak + 10.0 : midpoint;
        double sigma = seed % 3 == 0 ? 3.0 : (seed % 3 == 1 ? 10.0 : 20.0);
        mu = std::clamp(mu, lower + 0.01 * bin_width, upper - 0.01 * bin_width);
        sigma = std::clamp(sigma, 1.01 * min_sigma, 0.99 * span);
        prefit.SetParameters((peak - background) / 2.0, mu, sigma, background);
        if (options && options->initial_override)
            prefit.SetParameters(options->initial.data());
        prefit.SetParLimits(0, 1.e-6, peak);
        prefit.SetParLimits(1, lower, upper);
        prefit.SetParLimits(2, min_sigma, span);
        prefit.SetParLimits(3, 0.0, peak);
        h->Fit(&prefit, option.Data(), "", lower, upper);

        // Preserve the established fixed-amplitude final fit rule.
        double signal_max = peak - prefit.GetParameter(3);
        if (signal_max < 1.0) signal_max = peak;
        const double fixed_amplitude = signal_max / 2.0;
        TF1 fit(Form("dc_t0_%s_candidate_%d", h->GetName(), seed),
                "[0]*TMath::Erfc((x-[1])/[2])+[3]", lower, upper);
        fit.SetParameters(fixed_amplitude, prefit.GetParameter(1),
                          prefit.GetParameter(2), prefit.GetParameter(3));
        fit.FixParameter(0, fixed_amplitude);
        fit.SetParLimits(1, lower, upper);
        fit.SetParLimits(2, min_sigma, span);
        fit.SetParLimits(3, 0.0, peak);
        TFitResultPtr fitted = h->Fit(&fit, option.Data(), "", lower, upper);
        if (!fitted.Get()) continue;
        DcTdcCandidate candidate;
        candidate.result = invalid;
        auto &result = candidate.result;
        result.fit_method = "dc_tdc_bounded_erfc";
        result.migrad_stats = static_cast<int>(fitted);
        result.covariance_status = fitted->CovMatrixStatus();
        result.chi_square = fit.GetChisquare();
        result.ndf = fit.GetNDF();
        candidate.objective = fitted->MinFcnValue();
        bool finite = std::isfinite(candidate.objective);
        for (int j = 0; j < 4; ++j) {
            result.par[j] = fit.GetParameter(j);
            result.err[j] = fit.GetParError(j);
            finite = finite && std::isfinite(result.par[j]) && std::isfinite(result.err[j]);
        }
        const auto &p = result.par;
        bool physical = finite && result.ndf > 0 && p[0] > 0 &&
            p[1] > first_observed && p[1] < last_observed &&
            p[2] > 1.01 * min_sigma && p[2] < 0.999 * span && p[3] >= 0 && p[3] < peak;
        if (physical) {
            // t0 is still the point where the signal alone is 0.5% of plateau.
            ROOT::Math::Functor1D equation([=](double x) {
                return p[0] * TMath::Erfc((x - p[1]) / p[2]) - 0.01 * p[0];
            });
            if (equation(p[1]) * equation(upper) <= 0) {
                ROOT::Math::RootFinder finder(ROOT::Math::RootFinder::kBRENT);
                finder.SetFunction(equation, p[1], upper);
                if (finder.Solve()) result.additional[0] = finder.Root();
            }
        }
        result.fit_valid = physical && std::isfinite(result.additional[0]) &&
            result.additional[0] >= lower && result.additional[0] <= upper &&
            (result.migrad_stats == 0 || result.migrad_stats == 4000) &&
            result.covariance_status >= 2;
        if (finite && candidate.objective < diagnostic.objective) diagnostic = candidate;
        if (result.fit_valid && candidate.objective < best.objective) best = candidate;
    }
    FitResult result = best.result.fit_valid ? best.result : diagnostic.result;
    if (result.par.size() != 4) result = invalid;
    if (!result.fit_valid) {
        result.additional[0] = nan;
        result.fit_method = "dc_tdc_bounded_erfc_invalid";
    }
    // Draw an owned, persisted copy of the selected curve; fitting itself never
    // installs stack TF1 objects in the histogram.
    if (c) {
        c->cd(n_c);
        h->GetXaxis()->SetRangeUser(std::max(h->GetXaxis()->GetXmin(), lower - 40.0), upper);
        h->Draw();
        if (std::all_of(result.par.begin(), result.par.end(), [](double x) { return std::isfinite(x); })) {
            TF1 curve(Form("dc_t0_%s", h->GetName()), "[0]*TMath::Erfc((x-[1])/[2])+[3]", lower, upper);
            curve.SetParameters(result.par.data());
            curve.SetLineColor(kOrange);
            curve.DrawCopy("same");
        }
        c->Update();
        if (result.fit_valid) {
            TLine line(result.additional[0], gPad->GetUymin(), result.additional[0], gPad->GetUymax());
            line.SetLineStyle(2);
            line.SetLineColor(kRed);
            line.DrawClone("same");
        }
    }
    return result;
}

} // namespace

    // ____________________________________________________________________________________________
    FitResult dc_tdc_fit(TH1D *h, TCanvas *c, Int_t n_c)
    {
        return dc_tdc_fit_impl(h, c, n_c, nullptr);
    }

    FitResult dc_tdc_fit(TH1D *h, TCanvas *c, Int_t n_c, const DcTdcFitOptions *options)
    {
        return dc_tdc_fit_impl(h, c, n_c, options);
    }

    // ____________________________________________________________________________________________
    TGraph* make_drift_function(TH1D *h, TCanvas *c, Int_t n_c, Int_t plane,
                                const char* wire_range_suffix)
    {
        Config& conf = Config::getInstance();
        if (!h) return nullptr;
        if (c) c->cd(n_c);
    
        Double_t max_dt = conf.max_drift_time.at(conf.detector.Data()); // ns
        Double_t max_dl = conf.max_drift_length.at(conf.detector.Data()); // mm

        // 積分範囲を決める
        Int_t bin_min = h->FindBin(-1.0);    // -1 ns 付近
        Int_t bin_max = h->FindBin(max_dt);  // max_dt ns 付近

        Double_t entry = h->Integral(bin_min, bin_max);
        if (entry <= 0) {
            std::cerr << "Integral is zero for " << h->GetName() << std::endl;
            return nullptr;
        }

        std::vector<Double_t> dt;
        std::vector<Double_t> dl;
        dt.reserve(bin_max - bin_min + 1);
        dl.reserve(bin_max - bin_min + 1);

        for (Int_t bin = bin_min; bin <= bin_max; ++bin) {
            Double_t integral = h->Integral(bin_min, bin);
            Double_t t = h->GetBinCenter(bin);      // Drift Time
            Double_t L = max_dl * integral / entry; // Drift Length (max_dl に正規化)

            dt.push_back(t);
            dl.push_back(L);
        }

        Int_t npoints = dt.size();
        if (npoints == 0) {
            std::cerr << "No points for graph of " << h->GetName() << std::endl;
            return nullptr;
        }

        // TGraph のコンストラクタは double* を要求するので data() を渡す
        TGraph* g = new TGraph(npoints, dt.data(), dl.data());

        // 名前とタイトルを設定
        TString gname;
        if (wire_range_suffix && wire_range_suffix[0] != '\0') {
            gname = Form("%s_Hit_DriftFunction_plane%d%s", conf.detector.Data(), plane, wire_range_suffix);
        } else {
            gname = Form("%s_Hit_DriftFunction_plane%d", conf.detector.Data(), plane);
        }
        gname.ReplaceAll("DriftTime", "DriftFunction");  // 名前の一部を置き換え

        TString gtitle;
        if (wire_range_suffix && wire_range_suffix[0] != '\0') {
            gtitle.Form("DriftFunction %s plane%d%s;Drift Time [ns];Drift Length [mm]",
                        conf.detector.Data(), plane, wire_range_suffix);
        } else {
            gtitle.Form("DriftFunction %s plane%d;Drift Time [ns];Drift Length [mm]",
                        conf.detector.Data(), plane);
        }

        g->SetName(gname);
        g->SetTitle(gtitle);

        // 軸範囲などのスタイル
        g->GetXaxis()->SetTitleOffset(1.1);
        g->GetXaxis()->SetLimits(-0.1 * max_dt, 1.2 * max_dt);
        g->GetYaxis()->SetRangeUser(-0.1 * max_dl, 1.2 * max_dl);
        g->SetMarkerStyle(8);
        g->SetMarkerSize(0.4);

        if (c) g->Draw("APC");

        return g;
    }

    //_____________________________________________________________________________
    FitResult
    residual_fit(
        TH1D* h,
        TCanvas* c,
        Int_t n_c
    )
    {
        FitResult result;
        result.par.assign(3, NAN);
        result.err.assign(3, NAN);
        if (c) c->cd(n_c);
        auto invalid_fit = [&](Int_t status) {
            result.migrad_stats = status;
            if (h) {
                h->Draw();
                TLatex label;
                label.SetTextColor(kRed);
                label.DrawLatexNDC(0.18, 0.85, Form("Residual fit invalid (status %d)", status));
            }
            return result;
        };
        if (!h || h->GetEntries() <= 0) return invalid_fit(-1);
        const Double_t peak_pos = h->GetBinCenter(h->GetMaximumBin());
        const Double_t width = h->GetStdDev();
        if (!std::isfinite(peak_pos) || !std::isfinite(width) || width <= 0)
            return invalid_fit(-2);

        const auto usable_fit = [](TF1* function, Int_t status) {
            if ((status != 0 && status != 4000) || function->GetNDF() <= 0
                || function->GetParameter(2) <= 0) return false;
            for (Int_t i = 0; i < 3; ++i) {
                if (!std::isfinite(function->GetParameter(i))
                    || !std::isfinite(function->GetParError(i))
                    || function->GetParError(i) < 0) return false;
            }
            return true;
        };
        TString fit_option = h->GetMaximum() > 500.0 ? "0QEMR" : "0QEMRL";
        std::pair<Double_t, Double_t> peak_n_sigma(1.3, 1.3);
        Double_t lower = std::max(peak_pos - peak_n_sigma.first * width, h->GetXaxis()->GetXmin());
        Double_t upper = std::min(peak_pos + peak_n_sigma.second * width, h->GetXaxis()->GetXmax());
        if (!(lower < upper)) return invalid_fit(-2);

        TF1* f_prefit = new TF1("pre_fit_gauss", "gausn", lower, upper);
        f_prefit->SetParameter(1, peak_pos);
        f_prefit->SetParameter(2, width * 0.9);
        const Int_t prefit_status = h->Fit(f_prefit, fit_option.Data(), "", lower, upper);
        std::vector<Double_t> par;
        TF1* f_fit = nullptr;
        Int_t fit_status = -1;
        const auto fit_final = [&]() {
            lower = std::max(par[1] - peak_n_sigma.first * par[2], h->GetXaxis()->GetXmin());
            upper = std::min(par[1] + peak_n_sigma.second * par[2], h->GetXaxis()->GetXmax());
            if (!(lower < upper)) {
                fit_status = -2;
                return false;
            }
            f_fit = new TF1(Form("gaus_%s", h->GetName()), "gausn", lower, upper);
            f_fit->SetParameter(0, par[0]);
            f_fit->SetParameter(1, par[1]);
            f_fit->SetParameter(2, par[2] * 0.9);
            f_fit->SetLineColor(kOrange);
            f_fit->SetLineWidth(2);
            f_fit->SetNpx(1000);
            fit_status = h->Fit(f_fit, fit_option.Data(), "", lower, upper);
            return usable_fit(f_fit, fit_status);
        };

        if (usable_fit(f_prefit, prefit_status)) {
            // Preserve every previously successful native prefit/final path.
            // A final-only failure is not a reason to reinitialize the prefit.
            for (Int_t i = 0; i < 3; ++i) par.push_back(f_prefit->GetParameter(i));
            delete f_prefit;
            if (!fit_final())
                return invalid_fit(fit_status == 0 || fit_status == 4000 ? -2 : fit_status);
        } else {
            delete f_prefit;
            const Int_t original_status =
                prefit_status == 0 || prefit_status == 4000 ? -2 : prefit_status;
            const Double_t prefit_lower =
                std::max(peak_pos - peak_n_sigma.first * width, h->GetXaxis()->GetXmin());
            const Double_t prefit_upper =
                std::min(peak_pos + peak_n_sigma.second * width, h->GetXaxis()->GetXmax());
            const Double_t area = h->Integral() * h->GetBinWidth(1);
            Double_t probabilities[] = {0.16, 0.5, 0.84};
            Double_t quantiles[] = {0., 0., 0.};
            h->GetQuantiles(3, quantiles, probabilities);
            Double_t quantile_width = (quantiles[2] - quantiles[0]) / 2.;
            if (!std::isfinite(quantile_width) || quantile_width <= 0.)
                quantile_width = width * 0.9;
            const Double_t seeds[][3] = {
                {area, peak_pos, width * 0.9},
                {area, h->GetMean(), width * 0.9},
                {area, quantiles[1], quantile_width},
            };
            const char* seed_names[] = {"mode", "mean", "median_quantile"};
            // Algebraically the same normalized Gaussian. Explicit parameters
            // avoid ROOT's special gausn initializer only after it has failed.
            constexpr const char* explicit_gausn =
                "[0]*exp(-0.5*((x-[1])/[2])^2)/(sqrt(2*TMath::Pi())*[2])";
            bool recovered = false;
            for (Int_t seed = 0; seed < 3; ++seed) {
                auto* retry = new TF1(Form("pre_fit_gauss_retry_%d", seed),
                                      explicit_gausn, prefit_lower, prefit_upper);
                retry->SetParameters(seeds[seed]);
                const Int_t retry_status =
                    h->Fit(retry, fit_option.Data(), "", prefit_lower, prefit_upper);
                if (!usable_fit(retry, retry_status)) {
                    delete retry;
                    continue;
                }
                par.clear();
                for (Int_t i = 0; i < 3; ++i) par.push_back(retry->GetParameter(i));
                delete retry;
                if (fit_final()) {
                    result.fit_method =
                        std::string("residual_gaussian_prefit_reinitialized_") + seed_names[seed];
                    std::cerr << "Residual Gaussian prefit reinitialized: "
                              << seed_names[seed] << " " << h->GetName() << std::endl;
                    recovered = true;
                    break; // Fixed order; never choose by center proximity or chi2.
                }
                delete f_fit;
                f_fit = nullptr;
            }
            if (!recovered) return invalid_fit(original_status);
        }
        result.migrad_stats = fit_status;
        for (Int_t i = 0; i < 3; ++i) {
            result.par[i] = f_fit->GetParameter(i);
            result.err[i] = f_fit->GetParError(i);
        }
        h->GetXaxis()->SetRangeUser(result.par[1] - 5.0 * result.par[2],
                                   result.par[1] + 5.0 * result.par[2]);
        h->Draw();
        f_fit->Draw("same");
        TLine* line = new TLine(result.par[1], 0, result.par[1], h->GetMaximum());
        line->SetLineStyle(2);
        line->SetLineColor(kRed);
        line->Draw("same");
        if (c) c->Update();
        return result;
    }

    // Reduced χ² PDF: Y = χ²(ν)/ν
    static Double_t reduced_chi2_pdf(Double_t y, Double_t nu)
    {
        if (y <= 0.0 || nu <= 0.0) return 0.0;
        const Double_t x = nu * y;
        const Double_t half_nu = 0.5 * nu;
        return nu * TMath::Power(x, half_nu - 1.0) * TMath::Exp(-0.5 * x)
               / (TMath::Power(2.0, half_nu) * TMath::Gamma(half_nu));
    }

    // TF1: [0]=N (entries scale), [1]=s, [2]=ν (fixed), [3]=bin width (fixed)
    static Double_t scaled_reduced_chi2(Double_t *x, Double_t *p)
    {
        const Double_t A = p[0];
        const Double_t s = p[1];
        const Double_t nu = p[2];
        const Double_t bw = p[3];
        if (s <= 0.0) return 0.0;
        return A / s * reduced_chi2_pdf(x[0] / s, nu) * bw;
    }

    FitResult chi2_scale_fit(TH1D *h, TCanvas *c, Int_t n_c, Double_t nu)
    {
        FitResult result;
        result.par = {0.0, 1.0};
        result.err = {0.0, 0.0};
        result.chi_square = 0.0;
        result.ndf = 0;
        result.migrad_stats = 0;
        result.additional = {1.0, nu, 0.0};

        if (!h || h->GetEntries() <= 0 || nu <= 2.0) {
            std::cerr << "Warning: chi2_scale_fit skipped (empty hist or nu<=2)\n";
            return result;
        }

        if (c) c->cd(n_c);

        const Double_t mean = h->GetMean();
        result.additional[2] = mean;
        const Double_t x_lo = std::max(h->GetXaxis()->GetXmin(), 0.0);
        const Double_t x_hi = h->GetXaxis()->GetXmax();
        const Double_t bw = h->GetXaxis()->GetBinWidth(1);

        // -- 0) rough Gauss to locate the bulk (same spirit as residual_fit) -----
        const Double_t peak_pos = h->GetBinCenter(h->GetMaximumBin());
        const Double_t rms = std::max(h->GetStdDev(), 0.2);
        Double_t g_lo = std::max(peak_pos - 1.5 * rms, x_lo);
        Double_t g_hi = std::min(peak_pos + 1.5 * rms, x_hi);
        if (g_hi <= g_lo) {
            g_lo = x_lo;
            g_hi = std::min(x_hi, peak_pos + 2.0);
        }

        TF1 *f_gauss = new TF1(Form("pre_gauss_%s", h->GetName()), "gaus", g_lo, g_hi);
        f_gauss->SetParameter(0, h->GetMaximum());
        f_gauss->SetParameter(1, peak_pos);
        f_gauss->SetParameter(2, rms * 0.8);
        h->Fit(f_gauss, "0QNQR", "", g_lo, g_hi);
        const Double_t g_mean = f_gauss->GetParameter(1);
        const Double_t g_sigma = std::max(f_gauss->GetParameter(2), 0.15);
        delete f_gauss;

        // Scale seed: mean, or peak / mode(ν) for reduced χ²
        const Double_t mode_ideal = 1.0 - 2.0 / nu; // peak of reduced χ²
        Double_t s0 = mean;
        if (mode_ideal > 0.1 && g_mean > 0.05) {
            const Double_t s_from_peak = g_mean / mode_ideal;
            // blend toward peak-based seed when Gauss found the core
            s0 = 0.5 * (mean + s_from_peak);
        }
        if (s0 < 0.05) s0 = (mean > 0.05) ? mean : 1.0;

        // Fit window: keep the core; cut the irreducible high-χ² tail short
        Double_t fit_min = std::max(x_lo, g_mean - 2.0 * g_sigma);
        if (fit_min < 0.0) fit_min = 0.0;
        // high side: shorter than low side (tail is not χ²-like)
        Double_t fit_max = std::min(x_hi, g_mean + 2.0 * g_sigma);
        // soft upper bound relative to scale seed (avoid stretching into the tail)
        fit_max = std::min(fit_max, std::min(x_hi, 2.2 * s0));
        // still need a few bins past the peak
        fit_max = std::max(fit_max, std::min(x_hi, g_mean + 1.2 * g_sigma));
        if (fit_max <= fit_min + 2.0 * bw) {
            fit_min = x_lo;
            fit_max = std::min(x_hi, std::max(g_mean + 1.5 * g_sigma, 1.8 * s0));
        }

        Double_t A0 = h->Integral(h->FindBin(fit_min), h->FindBin(fit_max));
        if (A0 <= 0.0) A0 = h->GetEntries();

        // Likelihood: empty tail bins hurt χ² LS; quiet + range
        const TString fit_opt = "0QLR";

        TF1 *f_fit = new TF1(Form("chi2scale_%s", h->GetName()),
                             scaled_reduced_chi2, fit_min, fit_max, 4);
        f_fit->SetParNames("N", "s", "nu", "bw");
        f_fit->SetParameter(0, A0);
        f_fit->SetParameter(1, s0);
        f_fit->FixParameter(2, nu);
        f_fit->FixParameter(3, bw);
        f_fit->SetParLimits(0, 0.0, 1.0e12);
        f_fit->SetParLimits(1, 0.05, 20.0);
        f_fit->SetLineColor(kOrange);
        f_fit->SetLineWidth(2);
        f_fit->SetNpx(1000);

        // -- 1) fix s, float N -----
        f_fit->FixParameter(1, s0);
        h->Fit(f_fit, fit_opt.Data(), "", fit_min, fit_max);

        // -- 2) float s -----
        f_fit->ReleaseParameter(1);
        f_fit->SetParLimits(1, 0.05, 20.0);
        Int_t status = h->Fit(f_fit, fit_opt.Data(), "", fit_min, fit_max);

        Double_t s = f_fit->GetParameter(1);
        // status==0 is too strict on ROOT; accept finite s in range with NDF
        Bool_t fit_ok = (TMath::Finite(s) && s > 0.05 && s < 20.0
                         && f_fit->GetNDF() > 0);
        if (!fit_ok) {
            s = (mean > 0.05) ? mean : s0;
            std::cerr << "Warning: chi2_scale_fit falling back to mean s="
                      << s << " for " << h->GetName()
                      << " (status=" << status << ")" << std::endl;
        }

        result.par[0] = f_fit->GetParameter(0);
        result.par[1] = s;
        result.err[0] = f_fit->GetParError(0);
        result.err[1] = fit_ok ? f_fit->GetParError(1) : 0.0;
        result.chi_square = f_fit->GetChisquare();
        result.ndf = f_fit->GetNDF();
        result.migrad_stats = fit_ok ? 1 : 0;
        result.additional[0] = TMath::Sqrt(s);
        result.additional[1] = nu;
        result.additional[2] = mean;

        f_fit->SetParameter(0, result.par[0]);
        f_fit->SetParameter(1, s);
        f_fit->FixParameter(2, nu);
        f_fit->FixParameter(3, bw);

        // Ideal reduced-χ² (s=1), same N for shape comparison
        TF1 *f_ideal = new TF1(Form("chi2ideal_%s", h->GetName()),
                               scaled_reduced_chi2, x_lo, x_hi, 4);
        f_ideal->SetParNames("N", "s", "nu", "bw");
        f_ideal->SetParameters(result.par[0], 1.0, nu, bw);
        f_ideal->SetLineColor(kBlue);
        f_ideal->SetLineStyle(2);
        f_ideal->SetLineWidth(2);
        f_ideal->SetNpx(1000);

        f_fit->SetLineColor(kOrange);
        f_fit->SetLineStyle(1);
        f_fit->SetLineWidth(2);
        f_fit->SetNpx(1000);

        if (c) {
            // closeup: around fit window; wide: full hist axis
            const Double_t close_lo = x_lo;
            const Double_t close_hi = std::min(x_hi, std::max(fit_max * 1.35, g_mean + 2.5 * g_sigma));

            c->Clear();
            c->Divide(2, 1);

            auto draw_one = [&](Int_t pad, Double_t vx0, Double_t vx1, const char* title) {
                c->cd(pad);
                TH1D *hcopy = (TH1D*)h->DrawCopy("hist");
                hcopy->SetTitle(title);
                hcopy->GetXaxis()->SetRangeUser(vx0, vx1);
                hcopy->GetXaxis()->SetTitle("#chi^{2} / #nu");
                hcopy->GetYaxis()->SetTitle("count");

                f_ideal->SetRange(vx0, vx1);
                f_ideal->Draw("same");
                // fitted model: draw across the panel but emphasize fit window with lines
                f_fit->SetRange(vx0, vx1);
                f_fit->Draw("same");

                const Double_t ymax = hcopy->GetMaximum();
                TLine *l_lo = new TLine(fit_min, 0, fit_min, ymax);
                TLine *l_hi = new TLine(fit_max, 0, fit_max, ymax);
                l_lo->SetLineStyle(3);
                l_hi->SetLineStyle(3);
                l_lo->SetLineColor(kGray + 2);
                l_hi->SetLineColor(kGray + 2);
                l_lo->Draw("same");
                l_hi->Draw("same");

                TLegend *leg = new TLegend(0.55, 0.72, 0.88, 0.88);
                leg->SetBorderSize(0);
                leg->SetFillStyle(0);
                leg->AddEntry(hcopy, "data", "l");
                leg->AddEntry(f_fit, Form("fit s=%.3f", s), "l");
                leg->AddEntry(f_ideal, "ideal s=1", "l");
                leg->Draw();

                TLatex latex;
                latex.SetNDC();
                latex.SetTextSize(0.035);
                latex.DrawLatex(0.55, 0.66, Form("#sqrt{s} = %.3f", TMath::Sqrt(s)));
                latex.DrawLatex(0.55, 0.61, Form("#nu_{eff} = %.1f", nu));
                latex.DrawLatex(0.55, 0.56, Form("#LT#chi^{2}_{#nu}#GT = %.3f", mean));
                latex.DrawLatex(0.55, 0.51, Form("fit [%0.2f, %0.2f]", fit_min, fit_max));
                latex.DrawLatex(0.55, 0.46, fit_ok ? "fit OK" : "fallback: mean");
            };

            draw_one(1, close_lo, close_hi,
                     Form("%s closeup", h->GetName()));
            draw_one(2, x_lo, x_hi,
                     Form("%s wide", h->GetName()));
            c->Update();
        }

        return result;
    }


}
