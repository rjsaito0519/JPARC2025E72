// Native residual Gaussian centers for isolated D5 alignment validation.
#include "ana_helper.h"
#include "d5_helper.h"
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TROOT.h>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <memory>
#include <vector>

int main(int argc, char** argv)
{
  if (argc < 2) { std::cerr << "usage: d5_residual_metrics INPUT [--kaon|--pion]\n"; return 1; }
  d5_helper::BeamSel beam;
  for (int i=2;i<argc;++i)
    if (!d5_helper::parse_beam_option(argv[i],beam)) return 1;
  gROOT->SetBatch(kTRUE);
  std::unique_ptr<TFile> file(TFile::Open(argv[1]));
  if (!file || file->IsZombie()) return 1;
  TCanvas scratch("residual_metrics","",600,400);
  std::vector<std::unique_ptr<TH1D>> owned; // Keep fit inputs alive for the entire readout.
  std::cout << std::setprecision(17);
  for (const char* det : {"BLC1a","BLC1b","BLC2a","BLC2b"})
    for (const char* kind : {"LocalFit","D5Fit","D5Excl"})
      for (int p=0;p<8;++p) {
        const TString name = TString(kind)=="LocalFit"
          ? Form("%s_Track_Residual_plane%d%s",det,p,beam.hist_suffix.Data())
          : Form("D5WireResi_%s_%s_plane%d%s",det,kind,p,beam.hist_suffix.Data());
        auto* source=dynamic_cast<TH1D*>(file->Get(name));
        if (!source) { std::cerr << "missing " << name << "\n"; return 1; }
        auto hist=std::unique_ptr<TH1D>(static_cast<TH1D*>(source->Clone(name+"_native_metrics")));
        hist->SetDirectory(nullptr); hist->GetXaxis()->SetRange(0,0); scratch.cd();
        const auto fit=ana_helper::residual_fit(hist.get(),nullptr,0);
        bool valid=(fit.migrad_stats==0||fit.migrad_stats==4000)
          && fit.par.size()==3 && fit.err.size()==3;
        if (valid) for(int i=0;i<3;++i)
          valid=valid&&std::isfinite(fit.par[i])&&std::isfinite(fit.err[i])&&fit.err[i]>=0.;
        valid=valid&&fit.par[2]>0.;
        if (!valid) { std::cerr << "invalid native residual fit " << name << "\n"; return 1; }
        std::cout << "CENTER\t" << det << "\t" << kind << "\t" << p
          << "\t" << fit.par[1]*1000. << "\t" << fit.err[1]*1000.
          << "\t" << fit.par[2]*1000. << "\t" << hist->GetEntries() << "\n";
        scratch.Clear();
        owned.push_back(std::move(hist));
      }
  return 0;
}
