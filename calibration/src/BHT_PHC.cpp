// c++
#include <iostream>
#include <sys/stat.h>
#include <fstream>
#include <vector>
#include <random>
#include <algorithm>
#include <set>
#include <filesystem>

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
#include "hodo_input.h"
#include "bht_phc_profile.h"
#include "paths.h"

Config& conf = Config::getInstance();

bool analyze(TString path, TString particle, const bht_phc::Options& profile_options, const TString& output_base){
    const TString input_suffix = hodo_input::histogram_suffix(particle);

    hodo_input::configure_phc(conf);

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
        return false;
    }
    TTreeReader reader("hodo", f);
    TTreeReaderValue<unsigned int> run_number(reader, "run_number");
    if (reader.SetEntry(0) != TTreeReader::kEntryValid) {
        std::cerr << "Error: no readable Hodo entry in " << path << std::endl;
        return false;
    }
    Int_t run_num = hodo_input::output_run_number(*run_number);

    // +--------------------------+
    // | prepare output root file |
    // +--------------------------+
    std::error_code output_error;
    std::filesystem::create_directories(output_base.Data(), output_error);
    if (output_error) {
        std::cerr << "Error: cannot create output base " << output_base
                  << ": " << output_error.message() << std::endl;
        return false;
    }
    TString root_base_dir = ana_helper::get_root_dir(output_base, run_num);
    TString output_path = Form("%s/run%05d_BHT_PHC_%s.root", root_base_dir.Data(), run_num, particle.Data());

    // +-------------------+
    // | prepare histogram |
    // +-------------------+    
    // -- BTOF vs dE ----------
    TH2D *h_bht_btof_vs_de[2][conf.num_of_ch.at("bht")];
    TH2D *h_bht_cbtof_vs_de[2][conf.num_of_ch.at("bht")];
    for (Int_t i = 0; i < conf.num_of_ch.at("bht"); i++ ) {
        h_bht_btof_vs_de[0][i]  = (TH2D*)f->Get(Form("BHT_seg%dU_BTOF_vs_DeltaE%s", i, input_suffix.Data()));
        h_bht_btof_vs_de[1][i]  = (TH2D*)f->Get(Form("BHT_seg%dD_BTOF_vs_DeltaE%s", i, input_suffix.Data()));
        h_bht_cbtof_vs_de[0][i] = (TH2D*)f->Get(Form("BHT_seg%dU_CBTOF_vs_DeltaE%s", i, input_suffix.Data()));
        h_bht_cbtof_vs_de[1][i] = (TH2D*)f->Get(Form("BHT_seg%dD_CBTOF_vs_DeltaE%s", i, input_suffix.Data()));
    }
    
    for (Int_t i=0; i<conf.num_of_ch.at("bht"); ++i) {
        for (Int_t side=0; side<2; ++side) {
            if (!h_bht_btof_vs_de[side][i] || !h_bht_cbtof_vs_de[side][i]) {
                std::cerr << "Error: missing BHT PHC histogram, seg " << i << std::endl;
                return false;
            }
        }
    }
    TFile* fout = new TFile(output_path.Data(), "RECREATE");
    if (fout->IsZombie()) {
        std::cerr << "Error: cannot create " << output_path << std::endl;
        return false;
    }
    std::vector<std::vector<bht_phc::Diagnostics>> profile_diagnostics(2);

    // +--------------+
    // | fit and plot |
    // +--------------+
    // -- prepare pdf -----
    Int_t nth_pad = 1;
    Int_t rows = 2, cols = 2;
    Int_t max_pads = rows * cols;
    TString img_base_dir = ana_helper::get_img_dir(output_base, run_num);
    TString pdf_path = Form("%s/run%05d_BHT_PHC_%s.pdf", img_base_dir.Data(), run_num, particle.Data());

    // -- container -----
    std::vector<FitResult> phc_up;
    std::vector<FitResult> phc_down;

    auto c_bht = new TCanvas("bht", "", 1500, 1200);
    c_bht->Divide(cols, rows);
    c_bht->Print(pdf_path + "["); // start
    nth_pad = 1;
    for (Int_t i = 0; i < conf.num_of_ch.at("bht"); i++) {
        if (nth_pad > max_pads) {
            c_bht->Print(pdf_path);
            c_bht->Clear();
            c_bht->Divide(cols, rows);
            nth_pad = 1;
        }

        FitResult result;
        // -- UP -----
        bht_phc::Diagnostics diagnostic_0;
        result = bht_phc::fit(h_bht_btof_vs_de[0][i], c_bht, nth_pad,
            &diagnostic_0, fout, profile_options);
        profile_diagnostics[0].push_back(diagnostic_0);
        phc_up.push_back(result);
        nth_pad++;
        c_bht->cd(nth_pad);
        h_bht_cbtof_vs_de[0][i]->Draw();
        nth_pad++;

        // -- DOWN -----
        bht_phc::Diagnostics diagnostic_1;
        result = bht_phc::fit(h_bht_btof_vs_de[1][i], c_bht, nth_pad,
            &diagnostic_1, fout, profile_options);
        profile_diagnostics[1].push_back(diagnostic_1);
        phc_down.push_back(result);
        nth_pad++;
        c_bht->cd(nth_pad);
        h_bht_cbtof_vs_de[1][i]->Draw();
        nth_pad++;
    }
    c_bht->Print(pdf_path);
    c_bht->Print(pdf_path + "]"); // end
    delete c_bht;

    // +-------+
    // | Write |
    // +-------+
    ana_helper::write_phc_tree({phc_up, phc_down}, fout);
    bht_phc::write_diagnostics(profile_diagnostics, fout);
    hodo_input::write_metadata(fout, particle);
    fout->Close();
    return true;
}

Int_t main(int argc, char** argv) {

    // -- check argments -----
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <root file path> <particle> [--legacy-profile] [--output-base DIR]" << std::endl;
        return 1;
    }
    TString path = argv[1];
    TString particle = argv[2];
    if (particle != "Pi" && particle != "K") {
        std::cerr << "Error: Unexpected particle name: " << particle << std::endl;
        return 1;
    }

    bht_phc::Options profile_options;
    TString output_base = OUTPUT_DIR;
    for (int i=3; i<argc; ++i) {
        const std::string argument=argv[i];
        if (argument=="--legacy-profile") profile_options.enabled=false;
        else if (argument=="--output-base" && i+1<argc) output_base=argv[++i];
        else {
            std::cerr << "Error: unknown/incomplete option " << argument << std::endl;
            return 1;
        }
    }
    if (output_base.IsNull()) return 1;
    conf.detector = "bht";
    conf.phc_de_range_min = 0.0;
    return analyze(path, particle, profile_options, output_base) ? 0 : 1;
}