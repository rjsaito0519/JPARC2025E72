// c++
#include <iostream>
#include <sys/stat.h>
#include <fstream>
#include <vector>
#include <random>
#include <algorithm>
#include <set>
#include <cmath>
#include <limits>
#include <sstream>
#include <regex>
#include <unordered_map>
#include <filesystem>
#include <TObjString.h>
#include "dc_tdc_fit.h"

// ROOT
#include <TFile.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TH1.h>
#include <TH2.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TROOT.h>
#include <TApplication.h>
#include <TDatabasePDG.h>
#include <TParticle.h>

// Custom headers
#include "config.h"
#include "ana_helper.h"
#include "paths.h"

Config& conf = Config::getInstance();

Int_t analyze(TString path, TString particle, const std::string& settings_path = ""){    
    // +---------+
    // | setting |
    // +---------+
    gROOT->GetColor(kBlue)->SetRGB(0.12156862745098039, 0.4666666666666667, 0.7058823529411765);
    gROOT->GetColor(kOrange)->SetRGB(1.0, 0.4980392156862745, 0.054901960784313725);
    gROOT->GetColor(kGreen)->SetRGB(44.0/256, 160.0/256, 44.0/256);
    
    gStyle->SetOptStat(0);
    gStyle->SetLabelSize(0.06, "XY");
    gStyle->SetTitleSize(0.06, "x"); // x軸のタイトルサイズ
    gStyle->SetTitleSize(0.06, "y"); // y軸のタイトルサイズ
    gStyle->SetTitleFontSize(0.06);
    gStyle->SetPadLeftMargin(0.15);
    gStyle->SetPadBottomMargin(0.15);
    gROOT->GetColor(0)->SetAlpha(0.01);


    // +-----------+
    // | load file |
    // +-----------+
    std::filesystem::path resolved_input;
    struct stat input_stat{};
    try { resolved_input = std::filesystem::canonical(path.Data()); }
    catch (const std::filesystem::filesystem_error& error) {
        std::cerr << "Cannot resolve TDC input: " << error.what() << std::endl;
        return 1;
    }
    if (::stat(resolved_input.c_str(), &input_stat) != 0) return 1;
    auto *f = new TFile(resolved_input.c_str());
    if (!f || f->IsZombie()) {
        std::cerr << "Error: Could not open file : " << path << std::endl;
        return 1;
    }

    const char* treeName = nullptr;
    TString in_or_out = "";
    if (f->Get("bcout")) {
        treeName = "bcout";
        in_or_out = "2";
    }
    else if (f->Get("bcin")) {
        treeName = "bcin";
        in_or_out = "1";
    }
    else {
        std::cerr << "Error: neither 'bcout' nor 'bcin' tree exists.\n";
        return 1;
    }
    TTreeReader reader(treeName, f);
    TTreeReaderValue<unsigned int> run_number(reader, "run_number");
    reader.SetEntry(0);
    Int_t run_num = *run_number;

    std::unordered_map<std::string, ana_helper::DcTdcFitOptions> settings;
    std::string applied_settings;
    if (!settings_path.empty()) {
        std::ifstream stream(settings_path);
        if (!stream) { std::cerr << "Cannot read TDC fit settings" << std::endl; return 3; }
        std::string line;
        unsigned rows = 0;
        const std::regex key_pattern("BLC[12][ab]_CTDC_plane[0-7]_(lo|hi)_(K|Pi)");
        const std::string chamber_prefix = "BLC" + std::string(in_or_out.Data());
        while (std::getline(stream, line)) {
            if (line.empty()) continue;
            std::istringstream row(line);
            std::string key, extra;
            ana_helper::DcTdcFitOptions option;
            if (!(row >> key >> option.lower >> option.upper >> option.initial[0]
                      >> option.initial[1] >> option.initial[2] >> option.initial[3])
                || (row >> extra) || ++rows > 64 || !std::regex_match(key, key_pattern)
                || key.substr(key.rfind('_')+1) != particle.Data() || settings.count(key)
                || !std::isfinite(option.lower) || !std::isfinite(option.upper)
                || !(option.lower < option.upper)
                || !std::all_of(option.initial.begin(), option.initial.end(),
                                [](double value) { return std::isfinite(value); })
                || option.initial[0] <= 0. || option.initial[2] <= 0. || option.initial[3] < 0.
                || option.initial[1] < option.lower || option.initial[1] > option.upper) {
                std::cerr << "Invalid TDC fit settings; nothing fitted" << std::endl;
                return 3;
            }
            option.range_override = option.initial_override = true;
            settings.emplace(key, option);
            if (key.rfind(chamber_prefix, 0) == 0) applied_settings += line + "\n";
        }
        if (!stream.eof()) { std::cerr << "TDC settings read failed" << std::endl; return 3; }
    }

    // +--------------------------+
    // | prepare output root file |
    // +--------------------------+
    TString root_base_dir = ana_helper::get_root_dir(OUTPUT_DIR, run_num);
    TString output_path = Form("%s/run%05d_BLC%s_TDC_%s.root", root_base_dir.Data(), run_num, in_or_out.Data(), particle.Data());
    if (std::ifstream(output_path.Data())) std::remove(output_path.Data());
    TFile* fout = new TFile(output_path.Data(), "RECREATE");

    // +-------------------+
    // | prepare histogram |
    // +-------------------+    
    // Halfwise TDC from 2D CTDC_vs_HitPat (segment vs channel)
    TH2D *h2_blca_tdc[conf.num_of_ch.at("blc")];
    TH2D *h2_blcb_tdc[conf.num_of_ch.at("blc")];
    for (Int_t i = 0; i < conf.num_of_ch.at("blc"); i++ ) {
        h2_blca_tdc[i] = (TH2D*)f->Get(Form("BLC%sa_CTDC_vs_HitPat_plane%d_%s", in_or_out.Data(), i, particle.Data()));
        h2_blcb_tdc[i] = (TH2D*)f->Get(Form("BLC%sb_CTDC_vs_HitPat_plane%d_%s", in_or_out.Data(), i, particle.Data()));
        if (!h2_blca_tdc[i] || !h2_blcb_tdc[i]) {
            std::cerr << "Error: missing CTDC_vs_HitPat histogram for plane " << i
                      << " (BLC" << in_or_out << "a/b, particle=" << particle << ")" << std::endl;
            return 1;
        }
    }

    // +--------------+
    // | fit and plot |
    // +--------------+
    // -- prepare pdf -----
    Int_t nth_pad = 1;
    Int_t rows = 2, cols = 2;
    Int_t max_pads = rows * cols;
    TString img_base_dir = ana_helper::get_img_dir(OUTPUT_DIR, run_num);
    TString pdf_path = Form("%s/run%05d_BLC%s_TDC_%s.pdf", img_base_dir.Data(), run_num, in_or_out.Data(), particle.Data());

    // -- container -----
    // index: 0=lo (wire 0-15), 1=hi (wire 16-31)
    std::vector<FitResult> blca_tdc_lo;
    std::vector<FitResult> blca_tdc_hi;
    std::vector<FitResult> blcb_tdc_lo;
    std::vector<FitResult> blcb_tdc_hi;
    std::vector<std::array<Double_t, 4>> half_entries;

    auto c_blc = new TCanvas("blc", "", 1500, 1200);
    c_blc->Divide(cols, rows);
    c_blc->Print(pdf_path + "["); // start
    nth_pad = 1;
    for (Int_t i = 0; i < conf.num_of_ch.at("blc"); i++) {
        // Determine bin ranges for wire 0-15 and 16-31 on the X axis
        TH2D* h2a = h2_blca_tdc[i];
        TH2D* h2b = h2_blcb_tdc[i];
        auto* xax = h2a->GetXaxis();

        // Use wire bin edges (wire integer centers are usually at 0..31 with edges -0.5..31.5)
        Int_t bLo1  = xax->FindBin(0.0);
        Int_t bHi1  = xax->FindBin(15.0);
        Int_t bLo2  = xax->FindBin(16.0);
        Int_t bHi2  = xax->FindBin(31.0);

        // Reserve pads in order: a_lo, a_hi, b_lo, b_hi
        auto get_pad = [&]() -> Int_t {
            if (nth_pad > max_pads) {
                c_blc->Print(pdf_path);
                c_blc->Clear();
                c_blc->Divide(cols, rows);
                nth_pad = 1;
            }
            return nth_pad++;
        };

        Int_t pad_a_lo = get_pad();
        Int_t pad_a_hi = get_pad();
        Int_t pad_b_lo = get_pad();
        Int_t pad_b_hi = get_pad();

        // Project the four hardware halves; their validity is evaluated independently
        TH1D* h_a_lo = h2a->ProjectionY(Form("BLC%sa_CTDC_plane%d_lo_%s", in_or_out.Data(), i, particle.Data()),
                                           bLo1, bHi1);
        TH1D* h_a_hi = h2a->ProjectionY(Form("BLC%sa_CTDC_plane%d_hi_%s", in_or_out.Data(), i, particle.Data()),
                                           bLo2, bHi2);
        TH1D* h_b_lo = h2b->ProjectionY(Form("BLC%sb_CTDC_plane%d_lo_%s", in_or_out.Data(), i, particle.Data()),
                                           bLo1, bHi1);
        TH1D* h_b_hi = h2b->ProjectionY(Form("BLC%sb_CTDC_plane%d_hi_%s", in_or_out.Data(), i, particle.Data()),
                                           bLo2, bHi2);
        half_entries.push_back({h_a_lo->Integral(1, h_a_lo->GetNbinsX()),
                                h_a_hi->Integral(1, h_a_hi->GetNbinsX()),
                                h_b_lo->Integral(1, h_b_lo->GetNbinsX()),
                                h_b_hi->Integral(1, h_b_hi->GetNbinsX())});
        auto fit_halfwise = [&](TH1D* h_lo, TH1D* h_hi,
                                Int_t pad_lo, Int_t pad_hi,
                                FitResult& lo_fit, FitResult& hi_fit) {
            auto fit_one = [&](TH1D* histogram, Int_t pad) {
                auto option = settings.find(histogram->GetName());
                return ana_helper::dc_tdc_fit(histogram, c_blc, pad,
                    option == settings.end() ? nullptr : &option->second);
            };
            // Empty halves retain existing constants; fitted values are never
            // copied between distinct hardware halves.
            lo_fit = fit_one(h_lo, pad_lo);
            hi_fit = fit_one(h_hi, pad_hi);
            auto mark_invalid = [&](TH1D* histogram, Int_t pad, const FitResult& fit) {
                if (fit.fit_valid) return;
                c_blc->cd(pad);
                histogram->Draw("hist");
                TLatex label;
                const bool no_entries = histogram->Integral(1, histogram->GetNbinsX()) == 0.;
                label.SetTextColor(no_entries ? kGray + 2 : kRed);
                label.SetTextSize(0.045);
                label.DrawLatexNDC(0.16, 0.86, no_entries
                    ? "No entries: keep existing T0"
                    : Form("T0 invalid: status=%d, covariance=%d", fit.migrad_stats, fit.covariance_status));
                std::cerr << (no_entries ? "TDC keep existing half: " : "TDC invalid half: ")
                          << histogram->GetName() << std::endl;
            };
            mark_invalid(h_lo, pad_lo, lo_fit);
            mark_invalid(h_hi, pad_hi, hi_fit);
        };

        FitResult a_lo_fit, a_hi_fit;
        fit_halfwise(h_a_lo, h_a_hi, pad_a_lo, pad_a_hi, a_lo_fit, a_hi_fit);

        FitResult b_lo_fit, b_hi_fit;
        fit_halfwise(h_b_lo, h_b_hi, pad_b_lo, pad_b_hi, b_lo_fit, b_hi_fit);

        blca_tdc_lo.push_back(a_lo_fit);
        blca_tdc_hi.push_back(a_hi_fit);
        blcb_tdc_lo.push_back(b_lo_fit);
        blcb_tdc_hi.push_back(b_hi_fit);
    }
    c_blc->Print(pdf_path);
    c_blc->Print(pdf_path + "]"); // end
    delete c_blc;

    // +-------+
    // | Write |
    // +-------+
    TTree* tree = new TTree("tree", "");
    Int_t ch;
    std::vector<Double_t> tdc_p0_val;
    std::vector<Int_t> tdc_fit_valid, tdc_fit_status, tdc_fit_covariance, tdc_fit_keep_existing;
    std::vector<std::string> tdc_fit_method;
    std::vector<Double_t> tdc_fit_parameters, tdc_fit_range, tdc_half_entries;
    std::vector<Int_t> tdc_half_wire_bounds{0, 15, 16, 31, 0, 15, 16, 31};
    Int_t invalid_halves = 0;
    struct stat after_input{};
    const bool input_stable = ::stat(resolved_input.c_str(), &after_input) == 0
        && input_stat.st_dev == after_input.st_dev && input_stat.st_ino == after_input.st_ino
        && input_stat.st_size == after_input.st_size
        && input_stat.st_mtim.tv_sec == after_input.st_mtim.tv_sec
        && input_stat.st_mtim.tv_nsec == after_input.st_mtim.tv_nsec;
    tree->Branch("ch", &ch, "ch/I");
    tree->Branch("tdc_p0_val", &tdc_p0_val);
    tree->Branch("tdc_fit_valid", &tdc_fit_valid);
    tree->Branch("tdc_fit_keep_existing", &tdc_fit_keep_existing);
    tree->Branch("tdc_fit_status", &tdc_fit_status);
    tree->Branch("tdc_fit_covariance", &tdc_fit_covariance);
    tree->Branch("tdc_fit_method", &tdc_fit_method);
    tree->Branch("tdc_fit_parameters", &tdc_fit_parameters);
    tree->Branch("tdc_fit_range", &tdc_fit_range);
    tree->Branch("tdc_half_entries", &tdc_half_entries);
    tree->Branch("tdc_half_wire_bounds", &tdc_half_wire_bounds);
    for (Int_t i = 0; i < conf.num_of_ch.at("blc"); i++) {
        ch = i;
        tdc_p0_val.clear();
        tdc_fit_keep_existing.clear();
        tdc_fit_valid.clear(); tdc_fit_status.clear();
        tdc_fit_covariance.clear(); tdc_fit_method.clear();
        tdc_fit_parameters.clear(); tdc_fit_range.clear();
        tdc_half_entries.assign(half_entries[i].begin(), half_entries[i].end());
        // Preserve half ordering: [a_lo, a_hi, b_lo, b_hi].
        std::size_t half_index = 0;
        for (const auto* fit : {&blca_tdc_lo[i], &blca_tdc_hi[i],
                                &blcb_tdc_lo[i], &blcb_tdc_hi[i]}) {
            const Double_t t0 = fit->additional.empty()
                ? std::numeric_limits<Double_t>::quiet_NaN() : fit->additional[0];
            const bool keep = input_stable && half_entries[i][half_index] == 0.;
            const bool valid = !keep && input_stable && fit->fit_valid && std::isfinite(t0) && t0 > 0.;
            tdc_p0_val.push_back(valid ? t0 : std::numeric_limits<Double_t>::quiet_NaN());
            tdc_fit_valid.push_back(valid ? 1 : 0);
            tdc_fit_keep_existing.push_back(keep ? 1 : 0);
            tdc_fit_status.push_back(keep ? -1 : fit->migrad_stats);
            tdc_fit_covariance.push_back(keep ? -1 : fit->covariance_status);
            tdc_fit_method.push_back(keep ? "dc_tdc_no_entries_keep_existing" : fit->fit_method);
            if (keep) {
                const int detector_id = (in_or_out == "1" ? 101 : 103) + (half_index >= 2 ? 1 : 0);
                const int first_wire = half_index % 2 == 0 ? 0 : 16;
                std::cerr << "TDC kept keys:";
                for (int wire = first_wire; wire < first_wire + 16; ++wire)
                    std::cerr << ' ' << detector_id << '-' << i << '-' << wire;
                std::cerr << std::endl;
            }
            for (std::size_t j = 0; j < 4; ++j)
                tdc_fit_parameters.push_back(j < fit->par.size() ? fit->par[j] : NAN);
            for (std::size_t j = 1; j < 3; ++j)
                tdc_fit_range.push_back(j < fit->additional.size() ? fit->additional[j] : NAN);
            if (!valid && !keep) ++invalid_halves;
            ++half_index;
        }
    
        tree->Fill();
    }    
    
    fout->cd();
    tree->Write();
    TObjString settings_record(applied_settings.c_str());
    settings_record.Write("dc_tdc_fit_settings");
    const std::string input_token = resolved_input.filename().string() + ":"
        + std::to_string(static_cast<long long>(input_stat.st_size)) + ":"
        + std::to_string(static_cast<long long>(input_stat.st_mtim.tv_sec)*1000000000LL
                         + input_stat.st_mtim.tv_nsec);
    TObjString input_record(input_token.c_str());
    input_record.Write("dc_tdc_input_token");
    fout->Close();
    if (invalid_halves) {
        std::cerr << "TDC CHECK: " << invalid_halves
                  << " invalid half-plane fit(s); QA saved, DCTDC update blocked" << std::endl;
        return 3;
    }
    return 0;
}

Int_t main(int argc, char** argv) {

    // -- check argments -----
    if (argc != 3 && (argc != 5 || std::string(argv[3]) != "--fit-settings")) {
        std::cerr << "Usage: " << argv[0] << " <root file path> <particle> [--fit-settings FILE]" << std::endl;
        return 1;
    }
    TString path = argv[1];
    TString particle = argv[2];
    if (particle != "Pi" && particle != "K") {
        std::cerr << "Error: Unexpected particle name: " << particle << std::endl;
        return 1;
    }

    return analyze(path, particle, argc == 5 ? argv[4] : "");
}