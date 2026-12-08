#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2.h>
#include <TMath.h>
#include <TROOT.h>

#include "ana_helper.h"
#include "dc_tdc_fit.h"

static void number(std::ostream& stream, double value)
{
    if (std::isfinite(value)) stream << value;
    else stream << "null";
}

int main(int argc, char** argv)
{
    if (argc != 7 && argc != 8) {
        std::cerr << "Usage: BLC_TDC_PREVIEW input.root particle detector plane lo|hi output.json [settings.tsv]\n";
        return 1;
    }
    try {
        gROOT->SetBatch(kTRUE);
        TH1::AddDirectory(kFALSE);
        const std::string particle = argv[2], detector = argv[3], half = argv[5];
        const int plane = std::stoi(argv[4]);
        if ((particle != "K" && particle != "Pi") || !std::regex_match(detector,std::regex("BLC[12][ab]"))
            || plane < 0 || plane > 7 || (half != "lo" && half != "hi"))
            throw std::runtime_error("invalid preview target");
        TFile input(argv[1], "READ");
        if (input.IsZombie()) throw std::runtime_error("cannot open input ROOT");
        const std::string source_name = detector+"_CTDC_vs_HitPat_plane"+std::to_string(plane)+"_"+particle;
        auto* source = dynamic_cast<TH2*>(input.Get(source_name.c_str()));
        if (!source) throw std::runtime_error("missing histogram: "+source_name);
        const std::string name = detector+"_CTDC_plane"+std::to_string(plane)+"_"+half+"_"+particle;
        // Integer wire centres match the production fitter and parameter writer.
        const int first = source->GetXaxis()->FindBin(half == "lo" ? 0. : 16.);
        const int last = source->GetXaxis()->FindBin(half == "lo" ? 15. : 31.);
        if (first < 1 || last > source->GetNbinsX() || first > last)
            throw std::runtime_error("invalid physical wire axis");
        std::unique_ptr<TH1D> histogram(source->ProjectionY(name.c_str(),first,last));
        ana_helper::DcTdcFitOptions options;
        if (argc == 8) {
            std::ifstream settings(argv[7]);
            if (!settings) throw std::runtime_error("cannot open preview settings");
            bool found = false;
            std::string line;
            while (std::getline(settings,line)) {
                if (line.empty()) continue;
                std::istringstream row(line);
                std::string key, extra;
                double lower, upper;
                std::array<double,4> initial;
                if (!(row >> key >> lower >> upper >> initial[0] >> initial[1] >> initial[2] >> initial[3]) || (row >> extra))
                    throw std::runtime_error("settings must have exactly seven columns");
                if (key != name) continue;
                if (found) throw std::runtime_error("duplicate histogram settings");
                found = true;
                options.lower = lower; options.upper = upper; options.initial = initial;
                options.range_override = true; options.initial_override = true;
            }
            if (!found) throw std::runtime_error("missing settings for selected histogram");
        }
        TCanvas canvas("dc_tdc_preview","",800,600);
        const auto fit = ana_helper::dc_tdc_fit(histogram.get(), &canvas, 1, argc == 8 ? &options : nullptr);
        if (fit.par.size() != 4 || fit.additional.size() < 3)
            throw std::runtime_error("shared fitter did not return parameters and range");
        std::ofstream output(argv[6]);
        if (!output) throw std::runtime_error("cannot write preview JSON");
        output << std::setprecision(17) << "{\"success\":" << (fit.fit_valid ? "true" : "false")
               << ",\"status\":" << fit.migrad_stats << ",\"covariance\":" << fit.covariance_status
               << ",\"ndf\":" << fit.ndf << ",\"t0\":";
        number(output,fit.additional[0]);
        output << ",\"range\":[";number(output,fit.additional[1]);output << ',';number(output,fit.additional[2]);
        output << "],\"parameters\":[";
        for (int i=0;i<4;++i) { if(i)output << ',';number(output,fit.par[i]); }
        output << "],\"curve\":[";
        if (fit.fit_valid) for (int i=0;i<=300;++i) {
            const double x=fit.additional[1]+(fit.additional[2]-fit.additional[1])*i/300.;
            const double y=fit.par[0]*TMath::Erfc((x-fit.par[1])/fit.par[2])+fit.par[3];
            if(i)output << ',';
            output << '[';number(output,x);output << ',';number(output,y);output << ']';
        }
        output << "]}";
        return output ? 0 : 1;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
