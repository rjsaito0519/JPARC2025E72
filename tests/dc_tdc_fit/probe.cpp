
#include "ana_helper.h"
#include "dc_tdc_fit.h"
#include <cassert>
#include <cmath>
#include <iostream>
#include <memory>
#include <string>
#include <TRandom3.h>
static void emit(const std::string&name,const FitResult&r) {
 std::cout<<"RESULT "<<name<<" "<<r.fit_valid<<" "<<r.migrad_stats<<" "<<r.covariance_status<<" ";
 if(std::isfinite(r.additional[0]))std::cout<<r.additional[0];else std::cout<<"nan";
 std::cout<<" "<<r.additional[1]<<" "<<r.additional[2]<<" "<<r.par.size()<<" "<<r.err.size()<<" "<<r.fit_method<<"\n";
}
int main(int argc,char**argv){
 gROOT->SetBatch(true);
 auto invalid=[](const FitResult&r){assert(!r.fit_valid);assert(r.par.size()==4&&r.err.size()==4&&r.additional.size()==3);assert(std::isnan(r.additional[0]));};
 auto empty=ana_helper::dc_tdc_fit(nullptr,nullptr,0);invalid(empty);emit("null",empty);
 TH1D h("clean","",100,50,150);
 for(int b=1;b<=100;b++){double v=100*TMath::Erfc((h.GetBinCenter(b)-75)/5)+2;h.SetBinContent(b,v);h.SetBinError(b,sqrt(v));}
 h.SetEntries(h.Integral());
 auto r=ana_helper::dc_tdc_fit(&h,nullptr,0);
 assert(r.fit_valid&&r.migrad_stats==0&&r.covariance_status>=2);
 assert(std::abs(r.additional[0]-(75+5*TMath::ErfcInverse(.01)))<.03);
 assert(r.par.size()==4&&r.err.size()==4&&r.additional.size()==3);emit("clean",r);
 auto repeated=ana_helper::dc_tdc_fit(&h,nullptr,0);assert(std::abs(r.additional[0]-repeated.additional[0])<1.e-8);emit("repeated",repeated);
 ana_helper::DcTdcFitOptions manual;manual.range_override=true;manual.lower=60;manual.upper=125;
 manual.initial_override=true;manual.initial={100,75,5,2};
 auto m=ana_helper::dc_tdc_fit(&h,nullptr,0,&manual);assert(m.fit_valid);assert(m.additional[1]==60&&m.additional[2]==125);assert(std::abs(m.additional[0]-r.additional[0])<.03);emit("manual",m);
 manual.lower=130;manual.upper=90;auto bad=ana_helper::dc_tdc_fit(&h,nullptr,0,&manual);invalid(bad);emit("bad_range",bad);
 manual.lower=60;manual.upper=125;manual.initial[2]=-1;bad=ana_helper::dc_tdc_fit(&h,nullptr,0,&manual);invalid(bad);emit("bad_sigma_seed",bad);
 manual.initial[2]=5;manual.initial[0]=NAN;bad=ana_helper::dc_tdc_fit(&h,nullptr,0,&manual);invalid(bad);emit("nan_seed",bad);
 TH1D flat("flat","",100,50,150);
 for(int b=1;b<=100;b++){flat.SetBinContent(b,20);flat.SetBinError(b,sqrt(20));}flat.SetEntries(flat.Integral());
 bad=ana_helper::dc_tdc_fit(&flat,nullptr,0);invalid(bad);emit("flat",bad);
 for(int scale : {1,20,4800,5400,1000000}) {
  TH1D scaled(Form("flat_scale_%d",scale),"",200,0,200);
  for(int b=1;b<=200;b++){scaled.SetBinContent(b,scale);scaled.SetBinError(b,sqrt(scale));}
  scaled.SetEntries(scaled.Integral());
  auto v=ana_helper::dc_tdc_fit(&scaled,nullptr,0);invalid(v);emit(Form("flat_scale_%d",scale),v);
 }
 TH1D clipped("clipped","",100,50,150);
 for(int b=1;b<=100;b++){double v=100*TMath::Erfc((clipped.GetBinCenter(b)-175)/5)+2;clipped.SetBinContent(b,v);clipped.SetBinError(b,sqrt(v));}clipped.SetEntries(clipped.Integral());
 bad=ana_helper::dc_tdc_fit(&clipped,nullptr,0);invalid(bad);emit("clipped",bad);
 h.SetBinContent(h.FindBin(76),-1);bad=ana_helper::dc_tdc_fit(&h,nullptr,0);invalid(bad);emit("negative",bad);h.SetBinContent(h.FindBin(76),100*TMath::Erfc((h.GetBinCenter(h.FindBin(76))-75)/5)+2);
 TCanvas c("c","c",800,600);
 auto drawn=ana_helper::dc_tdc_fit(&h,&c,0);assert(drawn.fit_valid);emit("drawn",drawn);
 assert(h.GetXaxis()->GetLast()<h.GetNbinsX());
 if(argc>1)c.SaveAs(argv[1]);
 auto postdraw=ana_helper::dc_tdc_fit(&h,nullptr,0);
 assert(postdraw.fit_valid&&std::abs(postdraw.additional[0]-drawn.additional[0])<1.e-8);
 emit("postdraw",postdraw);
 TH1D high("high","",100,50,150);
 for(int b=1;b<=100;b++){double v=500*TMath::Erfc((high.GetBinCenter(b)-75)/5)+2;high.SetBinContent(b,v);high.SetBinError(b,sqrt(v));}high.SetEntries(high.Integral());
 auto chi=ana_helper::dc_tdc_fit(&high,nullptr,0);assert(chi.fit_valid);assert(std::abs(chi.additional[0]-(75+5*TMath::ErfcInverse(.01)))<.03);emit("chi_square",chi);
}
