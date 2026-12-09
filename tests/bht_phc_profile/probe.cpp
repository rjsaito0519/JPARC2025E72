#include "bht_phc_profile.h"
#include "ana_helper.h"
#include <TFile.h>
#include <TTree.h>
#include <TRandom3.h>
#include <cmath>
#include <iostream>
#include <stdexcept>
void require(bool ok,const char* message) {if(!ok) throw std::runtime_error(message);}
void close(double a,double b,const char* message,double tolerance=1e-10) {
 require(std::isfinite(a)&&std::isfinite(b)&&std::abs(a-b)<tolerance,message);
}
double curve(double x) {return -2./std::sqrt(x+.1)+2.;}
int main(int argc,char** argv) {
 try {
  gROOT->SetBatch(true);TH1::AddDirectory(false);
  TH2D counts("counts","",3,0.,3.,20,-2.,2.);counts.Sumw2();
  for(int ix=0;ix<3;++ix) for(int j=0;j<1000;++j)
   counts.Fill(ix+.5,j%3==0 ? -.3 : .5);
  std::vector<double> lo(3,-2.),hi(3,2.);
  auto custom=bht_phc::profile_in_band(counts,lo,hi,"count_profile");
  auto reference=std::unique_ptr<TProfile>(counts.ProfileX("count_reference",1,20));
  for(int i=1;i<=3;++i) {
   close(custom->GetBinEntries(i),1000.,"unweighted entries");
   close(custom->GetBinEffectiveEntries(i),1000.,"unweighted effective N");
   close(custom->GetBinContent(i),reference->GetBinContent(i),"ProfileX mean");
   close(custom->GetBinError(i),reference->GetBinError(i),"ProfileX mean error");
  }
  std::cout<<"PASS unweighted ProfileX statistics\n";
  TH2D weighted("weighted","",3,0.,3.,20,-2.,2.);weighted.Sumw2();
  for(int ix=0;ix<3;++ix) for(int j=0;j<1000;++j)
   weighted.Fill(ix+.5,j%3==0 ? -.3 : .5,j%2==0 ? 2. : .5);
  custom=bht_phc::profile_in_band(weighted,lo,hi,"weighted_profile");
  reference.reset(weighted.ProfileX("weighted_reference",1,20));
  for(int i=1;i<=3;++i) {
   close(custom->GetBinEffectiveEntries(i),reference->GetBinEffectiveEntries(i),"weighted effective N");
   close(custom->GetBinContent(i),reference->GetBinContent(i),"weighted mean");
   close(custom->GetBinError(i),reference->GetBinError(i),"weighted error");
  }
  std::cout<<"PASS weighted ProfileX statistics\n";
  lo={-.6,.2,-2.};hi={0.,.8,2.};
  custom=bht_phc::profile_in_band(counts,lo,hi,"varying_band");
  close(custom->GetBinEntries(1),334.,"first varying band");
  close(custom->GetBinEntries(2),666.,"second varying band");
  require(custom->GetBinError(1)<1e-7,"single-bin error");
  bool threw=false;
  try {bht_phc::profile_in_band(counts,{0.},{1.},"bad_bounds");}
  catch(const std::invalid_argument&) {threw=true;}
  require(threw,"invalid bounds rejected");
  std::cout<<"PASS per-response band and bounds\n";
  TH2D negative("negative","",1,0.,1.,2,-1.,1.);negative.SetBinContent(1,1,-1.);
  threw=false;
  try {bht_phc::profile_in_band(negative,{-1.},{1.},"negative_profile");}
  catch(const std::invalid_argument&) {threw=true;}
  require(threw,"negative bins rejected");
  std::cout<<"PASS invalid bin rejection\n";
  Config& conf=Config::getInstance();
  conf.detector="bht";conf.phc_de_range_min=0.;conf.phc_de_range_max=5.;
  TH2D signal("signal","",100,-.5,4.5,100,-10.,10.);signal.Sumw2();
  TRandom3 random(177276);
  for(int bx=1;bx<=100;++bx) {
   double x=signal.GetXaxis()->GetBinCenter(bx);
   double amp=6000.*std::exp(-.5*std::pow((x-1.)/.25,2));
   double bg=10.*std::exp(-.5*std::pow((x-1.)/.35,2));
   for(int by=1;by<=100;++by) {
    double y=signal.GetYaxis()->GetBinCenter(by),mu=x>-.09 ? curve(x) : -100.;
    double expected=amp*.2/(.25*std::sqrt(2.*TMath::Pi()))*std::exp(-.5*std::pow((y-mu)/.25,2))+bg;
    double n=random.PoissonD(expected);
    signal.SetBinContent(bx,by,n);signal.SetBinError(bx,by,std::sqrt(n));
   }
  }
  TCanvas canvas("test_canvas","",800,600);
  bht_phc::Options old;old.enabled=false;
  bht_phc::Diagnostics legacy_d,band_d;
  FitResult legacy=bht_phc::fit(&signal,&canvas,1,&legacy_d,nullptr,old);
  std::unique_ptr<TFile> output(TFile::Open(argc>1?argv[1]:"probe_output.root","RECREATE"));
  FitResult band=bht_phc::fit(&signal,&canvas,1,&band_d,output.get());
  std::cout<<"toy method="<<band_d.method<<" reason="<<band_d.reason
   <<" peak RMS "<<band_d.initial_peak_rms<<" -> "<<band_d.selected_peak_rms<<"\n";
  require(band_d.method=="curve_band","known ridge should use adaptive profile");
  require(band.fit_valid && band.migrad_stats==0,"adaptive fit valid");
  require(band_d.selected_iteration>0 && band_d.selected_iteration<=5,"iteration diagnostic");
  require(band_d.selected_peak_rms<band_d.initial_peak_rms-.01,"independent peak gain");
  require(band.additional.at(0)>=300.,"sufficient selected entries");
  require(legacy_d.method=="fixed" && legacy_d.reason=="legacy_requested","legacy mode");
  double e0=0.,e1=0.;
  for(double x=.5;x<1.51;x+=.05) {
   auto eval=[x](const FitResult& r){return -r.par[0]/std::sqrt(std::abs(x-r.par[1]))+r.par[2];};
   e0+=std::pow(eval(legacy)-curve(x),2);e1+=std::pow(eval(band)-curve(x),2);
  }
  require(e1<e0,"known curve agreement improves");
  bht_phc::write_diagnostics({{band_d},{legacy_d}},output.get());output->Write();
  auto tree=dynamic_cast<TTree*>(output->Get("profile_diagnostics"));
  require(tree && tree->GetEntries()==2,"diagnostic rows");
  require(output->Get("profile_signal"),"saved profile");
  require(output->Get("band_lower_signal") && output->Get("band_upper_signal"),"saved exact bands");
  output->Close();
  std::cout<<"PASS known ridge improvement and ROOT diagnostics\n";
  TH2D flat("flat","",100,-.5,4.5,100,-10.,10.);
  for(int bx=1;bx<=100;++bx) for(int by=1;by<=100;++by) {
   flat.SetBinContent(bx,by,20.);flat.SetBinError(bx,by,std::sqrt(20.));
  }
  bht_phc::Diagnostics flat_d;bht_phc::fit(&flat,&canvas,1,&flat_d);
  require(flat_d.method=="fixed" && flat_d.reason=="no_clear_peak","flat background must not self-confirm");
  require(flat_d.selected_iteration==0,"no false convergence");
  std::cout<<"PASS background-only fallback\n";
  bht_phc::Diagnostics low_d;bht_phc::Options strict;strict.min_fit_entries=1e12;
  bht_phc::fit(&signal,&canvas,1,&low_d,nullptr,strict);
  require(low_d.method=="fixed" && low_d.reason=="low_statistics","low-stat fallback");
  std::cout<<"PASS low-statistics fallback\n";
  TH2D clean("clean","",100,-.5,4.5,100,-10.,10.);
  clean.Sumw2();
  for(int bx=1;bx<=100;++bx) for(int by=1;by<=100;++by) {
   double x=clean.GetXaxis()->GetBinCenter(bx),y=clean.GetYaxis()->GetBinCenter(by);
   double a=6000.*std::exp(-.5*std::pow((x-1.)/.25,2));
   double mu=x>-.09 ? curve(x) : -100.;
   double n=a*.2/(.25*std::sqrt(2.*TMath::Pi()))*std::exp(-.5*std::pow((y-mu)/.25,2));
   clean.SetBinContent(bx,by,n);clean.SetBinError(bx,by,std::sqrt(n));
  }
  bht_phc::Diagnostics clean_d;
  bht_phc::fit(&clean,&canvas,1,&clean_d);
  require(clean_d.method=="fixed","do not alter an already aligned clean ridge");
  std::cout<<"PASS already-good ridge retained\n";
  return 0;
 } catch(const std::exception& e) {std::cerr<<"FAIL "<<e.what()<<"\n";return 1;}
}
