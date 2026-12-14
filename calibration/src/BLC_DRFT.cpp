// c++
#include <iostream>
#include <cerrno>
#include <cstdlib>
#include <filesystem>
#include <memory>
#include <set>
#include <string>
#include <unistd.h>
#include <sys/stat.h>
#include <fstream>
#include <vector>
#include <random>
#include <algorithm>
#include <set>
#include <cmath>
#include <TLatex.h>

// ROOT
#include <TFile.h>
#include <TKey.h>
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
#include <TDatime.h>
#include <TNamed.h>
#include <TGraph.h>

// Custom headers
#include "config.h"
#include "ana_helper.h"
#include "paths.h"

Config& conf = Config::getInstance();

namespace {

TGraph* clone_drift_graph(const TGraph* src, Int_t plane, const char* wire_range_suffix)
{
    if (!src || !wire_range_suffix || wire_range_suffix[0] == '\0') return nullptr;

    TString gname = Form("%s_Hit_DriftFunction_plane%d%s",
                         conf.detector.Data(), plane, wire_range_suffix);
    TString gtitle = Form("DriftFunction %s plane%d%s;Drift Time [ns];Drift Length [mm]",
                          conf.detector.Data(), plane, wire_range_suffix);
    TGraph* g = dynamic_cast<TGraph*>(src->Clone(gname));
    if (g) g->SetTitle(gtitle);
    return g;
}

void push_if(TGraph* g, std::vector<TGraph*>& out)
{
    if (g) out.push_back(g);
}

void draw_drift_hist(TH1D* h, TCanvas* c, Int_t pad)
{
    if (!h || !c || h->GetEntries() <= 0) return;
    c->cd(pad);
    h->Draw();
}

TGraph* draw_drift_graph(TH1D* h, TCanvas* c, Int_t pad, Int_t plane, const char* wire_range_suffix)
{
    if (!h || h->GetEntries() <= 0) return nullptr;
    return ana_helper::make_drift_function(h, c, pad, plane, wire_range_suffix);
}

void draw_borrowed_drift(TH1D* empty, TGraph* borrowed, TCanvas* canvas,
                         Int_t hist_pad, Int_t graph_pad,
                         const char* target_half, const char* source_half)
{
    if (!borrowed || !canvas) return;
    canvas->cd(hist_pad);
    if (empty) empty->Draw();
    TLatex label;
    label.SetTextColor(kBlue + 2);
    label.SetTextSize(0.045);
    label.DrawLatexNDC(0.23, 0.83, Form("No hits: wire %s", target_half));
    label.DrawLatexNDC(0.23, 0.71, Form("Copy drift map from wire %s", source_half));
    label.DrawLatexNDC(0.23, 0.59, "(same detector and plane)");
    canvas->cd(graph_pad);
    borrowed->Draw("APC");
    std::cout << "DRIFT borrowed half: " << borrowed->GetName()
              << " wire " << target_half << " <- " << source_half
              << " (no hits in target)" << std::endl;
}

// Legacy PDF layout per 2x2 page:
//   [lo DriftTime hist] [lo DriftFunction]
//   [hi DriftTime hist] [hi DriftFunction]
void make_halfwise_drift_page(TH1D* h_lo, TH1D* h_hi, TH1D* h_all,
                              TCanvas* c,
                              Int_t pad_lo_hist, Int_t pad_lo_graph,
                              Int_t pad_hi_hist, Int_t pad_hi_graph,
                              Int_t plane, std::vector<TGraph*>& out)
{
    const bool lo_ok  = (h_lo  && h_lo->GetEntries() > 0);
    const bool hi_ok  = (h_hi  && h_hi->GetEntries() > 0);

    TGraph* g_lo = nullptr;
    TGraph* g_hi = nullptr;

    if (lo_ok && hi_ok) {
        draw_drift_hist(h_lo, c, pad_lo_hist);
        g_lo = draw_drift_graph(h_lo, c, pad_lo_graph, plane, "-w0-15");
        draw_drift_hist(h_hi, c, pad_hi_hist);
        g_hi = draw_drift_graph(h_hi, c, pad_hi_graph, plane, "-w16-31");
    } else if (lo_ok && !hi_ok) {
        draw_drift_hist(h_lo, c, pad_lo_hist);
        g_lo = draw_drift_graph(h_lo, c, pad_lo_graph, plane, "-w0-15");
        g_hi = clone_drift_graph(g_lo, plane, "-w16-31");
        draw_borrowed_drift(h_hi, g_hi, c, pad_hi_hist, pad_hi_graph, "16-31", "0-15");
    } else if (!lo_ok && hi_ok) {
        draw_drift_hist(h_hi, c, pad_hi_hist);
        g_hi = draw_drift_graph(h_hi, c, pad_hi_graph, plane, "-w16-31");
        g_lo = clone_drift_graph(g_hi, plane, "-w0-15");
        draw_borrowed_drift(h_lo, g_lo, c, pad_lo_hist, pad_lo_graph, "0-15", "16-31");
    }

    if (!g_lo || !g_hi) {
        c->cd(pad_lo_hist);
        if (h_all) h_all->Draw();
        TLatex label;
        label.SetTextColor(kRed);
        label.DrawLatexNDC(0.12, 0.82, "EMPTY / INVALID DRIFT INPUT");
        label.DrawLatexNDC(0.12, 0.70, "No parameter update");
    }
    push_if(g_lo, out);
    push_if(g_hi, out);
}

void print_drift_page(TCanvas* c, const TString& pdf_path)
{
    c->Print(pdf_path);
    c->Clear();
    c->Divide(2, 2);
}

} // namespace

Int_t analyze(TString path, TString particle, Int_t expected_run, TString expected_chamber, Bool_t debug){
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
    auto *f = new TFile(path.Data());
    if (!f || f->IsZombie()) {
        std::cerr << "Error: Could not open file : " << path << std::endl;
        return 1;
    }

    const char* treeName = nullptr;
    TString in_or_out = "";
    if (expected_chamber == "bcin") {
        if (!f->Get("bcin")) {
            std::cerr << "Error: requested BcIn input tree 'bcin' is missing; no QA output or DCDRFT update was made.\n";
            return 1;
        }
        treeName = "bcin";
        in_or_out = "1";
    }
    else if (expected_chamber == "bcout") {
        if (!f->Get("bcout")) {
            std::cerr << "Error: requested BcOut input tree 'bcout' is missing; no QA output or DCDRFT update was made.\n";
            return 1;
        }
        treeName = "bcout";
        in_or_out = "2";
    }
    else if (f->Get("bcout")) {
        // Preserve the historical direct-CLI preference when no chamber is specified.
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
    if (reader.SetEntry(0) != TTreeReader::kEntryValid || run_number.GetSetupStatus() < 0) {
        std::cerr << "Error: missing run header entry" << std::endl;
        return 1;
    }
    Int_t run_num = *run_number;
    if (run_num != expected_run) {
        std::cerr << "Error: requested run " << expected_run
                  << " does not match input ROOT run_number " << run_num
                  << "; no QA output or DCDRFT update was made." << std::endl;
        return 1;
    }

    // +--------------------------+
    // | prepare output root file |
    // +--------------------------+
    TString output_path = Form("%s/param/DCDRFT/e72/DCDriftParam_run%05d_%s.root", ANALYZER_DIR.Data(), run_num, particle.Data());
    // Open the parameter output only after all graphs have been validated.


    // +-------------------+
    // | prepare histogram |
    // +-------------------+
    TH1D *h_blca_drift[conf.num_of_ch.at("blc")];
    TH1D *h_blcb_drift[conf.num_of_ch.at("blc")];
    TH2D *h2_blca_drift[conf.num_of_ch.at("blc")];
    TH2D *h2_blcb_drift[conf.num_of_ch.at("blc")];
    for (Int_t i = 0; i < conf.num_of_ch.at("blc"); i++ ) {
        h_blca_drift[i] = (TH1D*)f->Get(Form("BLC%sa_Hit_DriftTime_plane%d_%s", in_or_out.Data(), i, particle.Data()));
        h_blcb_drift[i] = (TH1D*)f->Get(Form("BLC%sb_Hit_DriftTime_plane%d_%s", in_or_out.Data(), i, particle.Data()));
        h2_blca_drift[i] = (TH2D*)f->Get(Form("BLC%sa_Hit_DriftTime_vs_HitPat_plane%d_%s", in_or_out.Data(), i, particle.Data()));
        h2_blcb_drift[i] = (TH2D*)f->Get(Form("BLC%sb_Hit_DriftTime_vs_HitPat_plane%d_%s", in_or_out.Data(), i, particle.Data()));
        if (!h2_blca_drift[i] || !h2_blcb_drift[i]) {
            std::cerr << "Error: missing Hit_DriftTime_vs_HitPat histogram for plane " << i
                      << " (BLC" << in_or_out << "a/b, particle=" << particle << ")" << std::endl;
            return 1;
        }
    }
 
    // +--------------+
    // | fit and plot |
    // +--------------+
    TString img_base_dir = ana_helper::get_img_dir(OUTPUT_DIR, run_num);
    TString pdf_path = Form("%s/run%05d_BLC%s_DRIFT_%s.pdf", img_base_dir.Data(), run_num, in_or_out.Data(), particle.Data());

    std::vector<TGraph*> drift_graphs;

    auto c_blc = new TCanvas("blc", "", 1500, 1200);
    c_blc->Divide(2, 2);
    c_blc->Print(pdf_path + "["); // start

    for (Int_t i = 0; i < conf.num_of_ch.at("blc"); i++) {
        TH2D* h2a = h2_blca_drift[i];
        TH2D* h2b = h2_blcb_drift[i];
        auto* xax = h2a->GetXaxis();

        Int_t bLo1  = xax->FindBin(0.0);
        Int_t bHi1  = xax->FindBin(15.0);
        Int_t bLo2  = xax->FindBin(16.0);
        Int_t bHi2  = xax->FindBin(31.0);
        Int_t bLoAll = xax->FindBin(0.0);
        Int_t bHiAll = xax->FindBin(31.0);

        TH1D* h_a_lo = h2a->ProjectionY(Form("BLC%sa_Hit_DriftTime_plane%d_w0-15_%s", in_or_out.Data(), i, particle.Data()),
                                        bLo1, bHi1);
        TH1D* h_a_hi = h2a->ProjectionY(Form("BLC%sa_Hit_DriftTime_plane%d_w16-31_%s", in_or_out.Data(), i, particle.Data()),
                                        bLo2, bHi2);
        TH1D* h_b_lo = h2b->ProjectionY(Form("BLC%sb_Hit_DriftTime_plane%d_w0-15_%s", in_or_out.Data(), i, particle.Data()),
                                        bLo1, bHi1);
        TH1D* h_b_hi = h2b->ProjectionY(Form("BLC%sb_Hit_DriftTime_plane%d_w16-31_%s", in_or_out.Data(), i, particle.Data()),
                                        bLo2, bHi2);
        TH1D* h_a_all = h2a->ProjectionY(Form("BLC%sa_Hit_DriftTime_plane%d_all_%s", in_or_out.Data(), i, particle.Data()),
                                          bLoAll, bHiAll);
        TH1D* h_b_all = h2b->ProjectionY(Form("BLC%sb_Hit_DriftTime_plane%d_all_%s", in_or_out.Data(), i, particle.Data()),
                                          bLoAll, bHiAll);

        conf.detector = Form("BLC%sa", in_or_out.Data());
        if (h_blca_drift[i]) {
            push_if(ana_helper::make_drift_function(h_blca_drift[i], nullptr, 0, i, nullptr), drift_graphs);
        }

        // PDF page (2x2): a side — same pad order as legacy [lo hist][lo graph] / [hi hist][hi graph]
        c_blc->Clear();
        c_blc->Divide(2, 2);
        make_halfwise_drift_page(h_a_lo, h_a_hi, h_a_all, c_blc, 1, 2, 3, 4, i, drift_graphs);
        print_drift_page(c_blc, pdf_path);

        conf.detector = Form("BLC%sb", in_or_out.Data());
        if (h_blcb_drift[i]) {
            push_if(ana_helper::make_drift_function(h_blcb_drift[i], nullptr, 0, i, nullptr), drift_graphs);
        }

        // PDF page (2x2): b side
        make_halfwise_drift_page(h_b_lo, h_b_hi, h_b_all, c_blc, 1, 2, 3, 4, i, drift_graphs);
        print_drift_page(c_blc, pdf_path);
    }
    c_blc->Print(pdf_path + "]"); // end
    delete c_blc;

    // +-------+
    // | Write |
    // +-------+
    const std::size_t expected_graphs = 6 * conf.num_of_ch.at("blc");
    bool valid = drift_graphs.size() == expected_graphs;
    for (const auto* graph : drift_graphs) {
        if (!graph || graph->GetN() < 2) { valid = false; break; }
        for (Int_t point = 0; point < graph->GetN(); ++point) {
            const double x = graph->GetX()[point], y = graph->GetY()[point];
            if (!std::isfinite(x) || !std::isfinite(y) ||
                (point && (x <= graph->GetX()[point-1] || y < graph->GetY()[point-1]-1e-12))) {
                valid = false;
                break;
            }
        }
    }
    if (!valid) {
        std::cerr << "CHECK: drift_input_invalid: valid graphs=" << drift_graphs.size()
                  << "/" << expected_graphs << "; DCDRFT unchanged" << std::endl;
        return 3;
    }
    if (debug) {
        std::cout << "[DEBUG] Skipping DCDRFT write: " << output_path << std::endl;
        return 0;
    }
    namespace fs = std::filesystem;
    const fs::path output_file(output_path.Data());
    const bool had_existing = fs::exists(output_file);
    const fs::path temp_file = output_file.string() + ".tmp." + std::to_string(getpid());
    std::error_code fs_error;
    if (fs::exists(temp_file)) {
        std::cerr << "Error: DCDRFT temporary output already exists: " << temp_file << std::endl;
        return 1;
    }

    std::set<std::string> original_keys;
    if (had_existing) {
        std::unique_ptr<TFile> original(TFile::Open(output_file.c_str(), "READ"));
        if (!original || original->IsZombie()) {
            std::cerr << "Error: existing DCDRFT output is unreadable; preserving it: " << output_path << std::endl;
            return 1;
        }
        TIter next_key(original->GetListOfKeys());
        while (auto* key = static_cast<TKey*>(next_key())) original_keys.insert(key->GetName());
        original->Close();
        fs::copy_file(output_file, temp_file, fs::copy_options::none, fs_error);
        if (fs_error) {
            const std::string copy_error = fs_error.message();
            fs::remove(temp_file, fs_error);
            std::cerr << "Error: cannot copy existing DCDRFT output: " << copy_error << std::endl;
            return 1;
        }
    }
#ifdef BLC_DRIFT_TESTING
    if (had_existing && std::getenv("BLC_DRIFT_TEST_FAIL_UPDATE")) {
        fs::remove(temp_file, fs_error);
        std::cerr << "Error: injected DCDRFT UPDATE failure; original file preserved" << std::endl;
        return 1;
    }
#endif

    TFile* fout = TFile::Open(temp_file.c_str(), had_existing ? "UPDATE" : "RECREATE");
    if (!fout || fout->IsZombie()) {
        delete fout;
        fs::remove(temp_file, fs_error);
        std::cerr << "Error: cannot open DCDRFT temporary output in "
                  << (had_existing ? "UPDATE" : "RECREATE") << " mode; original file preserved" << std::endl;
        return 1;
    }
    fout->cd();
    bool write_ok = true;
    TDatime now;
    TString datetime = now.AsString();
    TNamed datetime_record("datetime", datetime.Data());
    if (datetime_record.Write("", TObject::kOverwrite) <= 0) write_ok = false;

    TString ref_key = Form("reference_%s", in_or_out.Data());
    TNamed input_record(ref_key.Data(), path.Data());
    if (write_ok && input_record.Write("", TObject::kOverwrite) <= 0) write_ok = false;

    std::size_t written_graphs = 0;
    for (auto* g : drift_graphs) {
        if (!write_ok || !g) { if (!g) write_ok = false; break; }
        if (g->Write("", TObject::kOverwrite) <= 0) { write_ok = false; break; }
        ++written_graphs;
#ifdef BLC_DRIFT_TESTING
        const char* fail_after = std::getenv("BLC_DRIFT_TEST_FAIL_WRITE_AFTER");
        if (fail_after && std::strtoul(fail_after, nullptr, 10) == written_graphs) {
            write_ok = false;
            std::cerr << "Error: injected DCDRFT mid-write failure" << std::endl;
            break;
        }
#endif
    }
    fout->Flush();
    if (fout->TestBit(TFile::kWriteError)) write_ok = false;
    fout->Close();
    if (fout->TestBit(TFile::kWriteError)) write_ok = false;
    delete fout;
    if (!write_ok) {
        fs::remove(temp_file, fs_error);
        std::cerr << "Error: DCDRFT write/close failed; original file preserved" << std::endl;
        return 1;
    }

    std::unique_ptr<TFile> verify(TFile::Open(temp_file.c_str(), "READ"));
    if (!verify || verify->IsZombie()) {
        verify.reset();
        fs::remove(temp_file, fs_error);
        std::cerr << "Error: DCDRFT temporary output cannot be reopened; original file preserved" << std::endl;
        return 1;
    }
    bool verified = true;
    for (const auto& key_name : original_keys) {
        if (!verify->GetKey(key_name.c_str())) { verified = false; break; }
    }
    for (const auto* expected : drift_graphs) {
        if (!verified || !expected) { verified = false; break; }
        auto* observed = dynamic_cast<TGraph*>(verify->Get(expected->GetName()));
        if (!observed || observed->GetN() != expected->GetN()) { verified = false; break; }
        for (Int_t point = 0; point < expected->GetN(); ++point) {
            double expected_x = 0., expected_y = 0., observed_x = 0., observed_y = 0.;
            expected->GetPoint(point, expected_x, expected_y);
            observed->GetPoint(point, observed_x, observed_y);
            if (expected_x != observed_x || expected_y != observed_y) { verified = false; break; }
        }
    }
    verify->Close();
    verify.reset();
    if (!verified) {
        fs::remove(temp_file, fs_error);
        std::cerr << "Error: DCDRFT readback verification failed; original file preserved" << std::endl;
        return 1;
    }
    fs::rename(temp_file, output_file, fs_error);
    if (fs_error) {
        fs::remove(temp_file, fs_error);
        std::cerr << "Error: cannot atomically replace DCDRFT output; original file preserved" << std::endl;
        return 1;
    }
    return 0;
}

Int_t main(int argc, char** argv) {

    // -- check argments -----
    if (argc < 5) {
        std::cerr << "Usage: " << argv[0] << " <root file path> <particle> --expected-run <run> [--expected-chamber bcin|bcout] [--debug]" << std::endl;
        return 1;
    }
    TString path = argv[1];
    TString particle = argv[2];
    if (particle != "Pi" && particle != "K") {
        std::cerr << "Error: Unexpected particle name: " << particle << std::endl;
        return 1;
    }

    Int_t expected_run = 0;
    TString expected_chamber = "";
    Bool_t debug = kFALSE;
    for (Int_t i = 3; i < argc; ++i) {
        const TString option = argv[i];
        if (option == "--debug") {
            debug = kTRUE;
        } else if (option == "--expected-run" && i + 1 < argc) {
            errno = 0;
            char* end = nullptr;
            long value = std::strtol(argv[++i], &end, 10);
            if (errno != 0 || end == argv[i] || *end != '\0' || value < 1 || value > 2147483647L) {
                std::cerr << "Error: Invalid --expected-run value" << std::endl;
                return 1;
            }
            expected_run = static_cast<Int_t>(value);
        } else if (option == "--expected-chamber" && i + 1 < argc) {
            expected_chamber = argv[++i];
            if (expected_chamber != "bcin" && expected_chamber != "bcout") {
                std::cerr << "Error: --expected-chamber must be bcin or bcout" << std::endl;
                return 1;
            }
        } else {
            std::cerr << "Error: Unknown or incomplete option: " << option << std::endl;
            std::cerr << "Usage: " << argv[0] << " <root file path> <particle> --expected-run <run> [--expected-chamber bcin|bcout] [--debug]" << std::endl;
            return 1;
        }
    }
    if (expected_run < 1) {
        std::cerr << "Error: --expected-run is required" << std::endl;
        return 1;
    }

    return analyze(path, particle, expected_run, expected_chamber, debug);
}
