// c++
#include <iostream>
#include <sys/stat.h>
#include <fstream>
#include <vector>
#include <random>
#include <algorithm>
#include <set>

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
#include "paths.h"

Config& conf = Config::getInstance();

void analyze(TString path, TString particle){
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
        return;
    }
    TTreeReader reader("hodo", f);
    TTreeReaderValue<unsigned int> run_number(reader, "run_number");
    reader.SetEntry(0);
    Int_t run_num = hodo_input::output_run_number(*run_number);

    // +--------------------------+
    // | prepare output root file |
    // +--------------------------+
    TString root_base_dir = ana_helper::get_root_dir(OUTPUT_DIR, run_num);
    TString output_path = Form("%s/run%05d_CVC_PHC_%s.root", root_base_dir.Data(), run_num, particle.Data());
    if (std::ifstream(output_path.Data())) std::remove(output_path.Data());
    TFile* fout = new TFile(output_path.Data(), "RECREATE");

    // +-------------------+
    // | prepare histogram |
    // +-------------------+    
    // -- BTOF vs dE ----------
    TH2D *h_cvc_ftof_vs_de[2][conf.num_of_ch.at("cvc")];
    TH2D *h_cvc_cftof_vs_de[2][conf.num_of_ch.at("cvc")];
    for (Int_t i = 0; i < conf.num_of_ch.at("cvc"); i++ ) {
        h_cvc_ftof_vs_de[0][i]  = (TH2D*)f->Get(Form("CVC_seg%dU_FTOF_vs_DeltaE%s", i, input_suffix.Data()));
        h_cvc_ftof_vs_de[1][i]  = (TH2D*)f->Get(Form("CVC_seg%dD_FTOF_vs_DeltaE%s", i, input_suffix.Data()));
        h_cvc_cftof_vs_de[0][i] = (TH2D*)f->Get(Form("CVC_seg%dU_CFTOF_vs_DeltaE%s", i, input_suffix.Data()));
        h_cvc_cftof_vs_de[1][i] = (TH2D*)f->Get(Form("CVC_seg%dD_CFTOF_vs_DeltaE%s", i, input_suffix.Data()));
    }
    
    // +--------------+
    // | fit and plot |
    // +--------------+
    // -- prepare pdf -----
    Int_t nth_pad = 1;
    Int_t rows = 2, cols = 2;
    Int_t max_pads = rows * cols;
    TString img_base_dir = ana_helper::get_img_dir(OUTPUT_DIR, run_num);
    TString pdf_path = Form("%s/run%05d_CVC_PHC_%s.pdf", img_base_dir.Data(), run_num, particle.Data());

    // -- container -----
    std::vector<FitResult> phc_up;
    std::vector<FitResult> phc_down;
    
    auto c_cvc = new TCanvas("cvc", "", 1500, 1200);
    c_cvc->Divide(cols, rows);
    c_cvc->Print(pdf_path + "["); // start
    nth_pad = 1;
    for (Int_t i = 0; i < conf.num_of_ch.at("cvc"); i++) {
        if (nth_pad > max_pads) {
            c_cvc->Print(pdf_path);
            c_cvc->Clear();
            c_cvc->Divide(cols, rows);
            nth_pad = 1;
        }

        FitResult result;
        // -- UP -----
        result = ana_helper::phc_fit(h_cvc_ftof_vs_de[0][i], c_cvc, nth_pad);
        phc_up.push_back(result);
        nth_pad++;
        c_cvc->cd(nth_pad);
        h_cvc_cftof_vs_de[0][i]->Draw();
        nth_pad++;

        // -- DOWN -----
        result = ana_helper::phc_fit(h_cvc_ftof_vs_de[1][i], c_cvc, nth_pad);
        phc_down.push_back(result);
        nth_pad++;
        c_cvc->cd(nth_pad);
        h_cvc_cftof_vs_de[1][i]->Draw();
        nth_pad++;
    }
    c_cvc->Print(pdf_path);
    c_cvc->Print(pdf_path + "]"); // end
    delete c_cvc;

    // +-------+
    // | Write |
    // +-------+
    ana_helper::write_phc_tree({phc_up, phc_down}, fout);
    hodo_input::write_metadata(fout, particle);
    fout->Close(); 
}

Int_t main(int argc, char** argv) {

    // -- check argments -----
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <root file path> <particle>" << std::endl;
        return 1;
    }
    TString path = argv[1];
    TString particle = argv[2];
    if (particle != "Pi" && particle != "K") {
        std::cerr << "Error: Unexpected particle name: " << particle << std::endl;
        return 1;
    }

    conf.detector = "cvc";
    conf.phc_de_range_min = 0.15;
    conf.phc_de_range_max = 2.5;
    analyze(path, particle);
    return 0;
}