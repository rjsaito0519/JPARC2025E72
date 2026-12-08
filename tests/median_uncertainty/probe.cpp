#include <cmath>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <TFile.h>
#include <TROOT.h>
#include "ana_helper.h"
#include "fit_uncertainty.h"
void number(double x){if(std::isfinite(x))std::cout<<x;else std::cout<<"null";}
void stats(const ana_helper::MipStatistics& s){
 std::cout<<std::setprecision(17)<<"{\"valid\":"<<(s.valid?"true":"false")<<",\"mean\":"<<s.mean
 <<",\"median\":"<<s.median<<",\"entries\":"<<s.entries<<",\"selected_entries\":"<<s.selected_entries
 <<",\"mean_error\":"<<s.error;
 ana_helper::write_median_uncertainty_json(std::cout,s);std::cout<<"}";
}
int main(int argc,char**argv){
 gROOT->SetBatch(kTRUE);TH1::AddDirectory(kFALSE);if(argc<2)return 2;
 std::string mode=argv[1];
 if(mode=="summary"){
  if(argc<5)return 2;std::vector<double> counts;std::string token;std::istringstream in(argv[4]);
  while(std::getline(in,token,','))counts.push_back(std::stod(token));
  TH1D h("summary","",counts.size(),0.,counts.size());
  std::string fill_mode=argc>5?argv[5]:"frequency";
  bool weighted=fill_mode=="weighted", unit=fill_mode=="unit-fill"||fill_mode=="unit-fill-flow";
  if(fill_mode!="frequency")h.Sumw2();
  if(fill_mode=="hidden-weighted"){
   h.Fill(1.5,2.);for(int i=0;i<8;++i)h.Fill(1.5,.5);
  }else for(std::size_t i=0;i<counts.size();++i){
   if(unit){for(int j=0;j<counts[i];++j)h.Fill(i+.5);}
   else if(weighted)h.Fill(i+.5,counts[i]);
   else{h.SetBinContent(i+1,counts[i]);if(fill_mode=="manual-sumw2")h.SetBinError(i+1,std::sqrt(counts[i]));}
  }
  if(fill_mode=="unit-fill-flow"){h.Fill(-1.);h.Fill(counts.size()+1.);}
  auto s=ana_helper::summarize_mip_statistics(&h,0.,counts.size()-1.e-8,std::stod(argv[2]),std::stod(argv[3]));
  std::cout<<"ISSUE68 ";stats(s);std::cout<<"\n";return 0;
 }
 if(mode=="coverage"){
  if(argc!=8)return 2;std::string shape=argv[2];int n=std::stoi(argv[3]),reps=std::stoi(argv[4]);
  double qlo=std::stod(argv[5]),qhi=std::stod(argv[6]),p=.5*(qlo+qhi);
  std::mt19937 rng(std::stoul(argv[7]));std::normal_distribution<double> normal(0.,1.);
  std::exponential_distribution<double> exponential(1.);
  TH1D h("coverage","",1600,shape=="normal"?-8.:0.,shape=="normal"?8.:16.);
  double truth=shape=="normal"?0.:-std::log1p(-p);
  int valid=0,covered=0;double sum=0.,square=0.,mean_error=0.,median_error=0.;
  for(int i=0;i<reps;++i){h.Reset();for(int j=0;j<n;++j)h.Fill(shape=="normal"?normal(rng):exponential(rng));
   auto s=ana_helper::summarize_mip_statistics(&h,h.GetXaxis()->GetXmin(),h.GetXaxis()->GetXmax()-1.e-8,qlo,qhi);
   if(s.median_error_valid){++valid;covered+=s.median_ci_lower<=truth&&truth<=s.median_ci_upper;median_error+=s.median_error;}
   sum+=s.median;square+=s.median*s.median;mean_error+=s.error;}
  std::cout<<std::setprecision(17)<<"ISSUE68 {\"valid\":"<<valid<<",\"covered\":"<<covered
   <<",\"reps\":"<<reps<<",\"coverage\":"<<(valid?std::to_string(double(covered)/valid):"null")
   <<",\"average_mean_error\":"<<mean_error/reps<<",\"average_median_error\":"<<(valid?std::to_string(median_error/valid):"null")
   <<",\"empirical_sd\":"<<std::sqrt((square-sum*sum/reps)/(reps-1))<<"}\n";return 0;
 }
 bool tot=mode=="bht-median";if((argc!=4&&argc!=5)||(!tot&&mode!="adc-median"&&mode!="adc-mean"))return 2;
 bool legacy=argc==5;
 int n=std::stoi(argv[2]);TH1D h("BH2_ADC_seg0U_K","",tot?200:4096,0.,tot?200.:4096.);
 if(!tot)for(int bin=1;bin<=h.GetNbinsX();++bin)h.SetBinContent(bin,std::round(10000.*std::exp(-.5*std::pow((h.GetBinCenter(bin)-100.)/2.,2))));
 for(int i=0;i<n;++i){double x=tot?15.5+(i%2)*10.:210.5+(i%2)*80.;int bin=h.FindBin(x);h.SetBinContent(bin,h.GetBinContent(bin)+1.);}
 Config& conf=Config::getInstance();conf.hdprm_typical_value.par={0.,100.,2.,0.,250.,15.};
 ana_helper::MipFitSettings settings;settings.function=mode=="adc-mean"?"mean":"median";settings.range_mode="fixed";
 settings.lower=tot?10.:200.;settings.upper=tot?30.:300.;settings.parameters={{1000.,250.,15.,0.}};
 TCanvas canvas("fixture","",800,600);canvas.Divide(1,1);ana_helper::MipFitState state;
 FitResult result=tot?ana_helper::bht_tot_fit(&h,&canvas,1,&settings,&state):ana_helper::adc_fit(&h,&canvas,1,1,&settings,&state);
 int index=tot?1:4;TFile out(argv[3],"RECREATE");TTree tree("tree","production uncertainty columns on an actual hodo fit result");int ch=0;
 std::vector<double> p0(2,tot?0.:result.par[1]),p1(2,result.par[index]),errors(2,legacy?(tot?0.:state.statistics.error):result.err[index]);
 std::vector<int> status(2,result.migrad_stats),valid(2,result.fit_valid),ped_status(2,0),ped_valid(2,1);
 std::vector<std::string> method(2,result.fit_method),ped_method(2,"gaussian");
 tree.Branch("ch",&ch);tree.Branch("adc_p0_val",&p0);tree.Branch("adc_p1_val",&p1);tree.Branch("adc_p1_err",&errors);
 std::string prefix=tot?"tot":"adc_mip";tree.Branch((prefix+"_fit_status").c_str(),&status);
 tree.Branch((prefix+"_fit_valid").c_str(),&valid);tree.Branch((prefix+"_fit_method").c_str(),&method);
 if(!tot){tree.Branch("adc_ped_fit_status",&ped_status);tree.Branch("adc_ped_fit_valid",&ped_valid);tree.Branch("adc_ped_fit_method",&ped_method);}
 ana_helper::CenterErrorColumns cols;if(!legacy)cols.branch(&tree,"adc_p1");cols.append(result,index);cols.append(result,index);tree.Fill();tree.Write();
 TTree mip("mip_fit","actual summary including legacy ten-value layout");
 double values[10]={state.statistics.window_lower,state.statistics.window_upper,state.statistics.lower,state.statistics.upper,
 state.statistics.mean,state.statistics.median,state.statistics.window_median,state.statistics.entries,state.statistics.selected_entries,state.statistics.error};
 bool stat_valid=state.statistics.valid,median_valid=state.statistics.median_error_valid;
 double median_error=state.statistics.median_error,interval[2]={state.statistics.median_ci_lower,state.statistics.median_ci_upper};
 double confidence=state.statistics.median_confidence;std::string error_method=state.statistics.median_error_method;
 mip.Branch("statistics",values,"statistics[10]/D");mip.Branch("statistics_valid",&stat_valid);
 if(!legacy){mip.Branch("median_error",&median_error);mip.Branch("median_error_valid",&median_valid);
 mip.Branch("median_error_method",&error_method);mip.Branch("median_interval",interval,"median_interval[2]/D");mip.Branch("median_confidence",&confidence);}
 mip.Fill();mip.Write();out.Close();
 std::cout<<"ISSUE68 {\"location\":"<<result.par[index]<<",\"error\":";number(result.err[index]);
 std::cout<<",\"shape\":"<<result.par[index+1]<<",\"fit_valid\":"<<(result.fit_valid?"true":"false")
 <<",\"error_valid\":"<<(result.center_error_valid?"true":"false")<<",\"method\":\""<<result.center_error_method
 <<"\",\"statistics\":";stats(state.statistics);std::cout<<"}\n";return 0;
}
