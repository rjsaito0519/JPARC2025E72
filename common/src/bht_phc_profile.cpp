#include "bht_phc_profile.h"
#include "ana_helper.h"
#include <TDirectory.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TGraph.h>
#include <TLatex.h>
#include <TPad.h>
#include <TTree.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace bht_phc {
namespace {
std::atomic<unsigned long> serial{0};
std::string unique(const std::string& name) {
    return name + "_" + std::to_string(++serial);
}
bool finite_parameters(const FitResult& r) {
    return r.par.size() == 3 && std::all_of(r.par.begin(), r.par.end(),
        [](double x) { return std::isfinite(x); });
}
double value(double x, const std::vector<double>& p) {
    return -p[0]/std::sqrt(std::max(1e-12, std::abs(x-p[1]))) + p[2];
}
struct Peak { int bin; double x, y, weight; };
std::vector<Peak> peaks(const TH2D& h, int first, int last,
    int time_first, int time_last, double significance) {
    std::vector<Peak> out;
    for (int bx = first; bx <= last; ++bx) {
        int best = -1;
        double maximum = -1.;
        for (int by = std::max(2,time_first); by <= std::min(h.GetNbinsY()-1,time_last); ++by) {
            double n = 0.;
            for (int k = by-1; k <= by+1; ++k) n += h.GetBinContent(bx,k);
            if (n > maximum) { maximum = n; best = by; }
        }
        if (best < 0 || maximum < 30.) continue;
        double side_sum=0., side_variance=0.;
        int side_bins=0;
        const double center=h.GetYaxis()->GetBinCenter(best);
        for (int by=1; by<=h.GetNbinsY(); ++by) {
            double distance=std::abs(h.GetYaxis()->GetBinCenter(by)-center);
            if (distance < 1.0 || distance > 2.4) continue;
            side_sum += h.GetBinContent(bx,by);
            side_variance += std::pow(h.GetBinError(bx,by),2);
            ++side_bins;
        }
        if (side_bins < 4) continue;
        double bg=side_sum/side_bins, var_bg=side_variance/(side_bins*side_bins);
        double excess=maximum-3.*bg, variance=9.*var_bg, sum=0., sumy=0.;
        for (int by=best-1; by<=best+1; ++by) {
            variance += std::pow(h.GetBinError(bx,by),2);
            double n=std::max(0.,h.GetBinContent(bx,by)-bg);
            sum += n; sumy += n*h.GetYaxis()->GetBinCenter(by);
        }
        if (sum<=0. || variance<=0. || excess/std::sqrt(variance)<significance) continue;
        out.push_back({bx,h.GetXaxis()->GetBinCenter(bx),sumy/sum,excess});
    }
    return out;
}
double score(const FitResult& fit, const std::vector<Peak>& points) {
    if (!finite_parameters(fit)) return std::numeric_limits<double>::infinity();
    double sum=0., weight=0.;
    for (const auto& p: points) {
        sum += p.weight*std::pow(p.y-value(p.x,fit.par),2);
        weight += p.weight;
    }
    return weight>0. ? std::sqrt(sum/weight) : std::numeric_limits<double>::infinity();
}
FitResult fit_profile(TProfile& profile, double lo, double hi, const FitResult& seed) {
    FitResult out;
    TF1 f(unique("bht_profile_candidate").c_str(),
        "-[0]/sqrt(abs(x-[1]))+[2]",lo,hi);
    const double lower[3]={0.001,-5.,-1.}, upper[3]={15.,lo,10.};
    for (int i=0;i<3;++i) {
        f.SetParLimits(i,lower[i],upper[i]);
        f.SetParameter(i,std::clamp(seed.par[i],lower[i]+1e-7,upper[i]-1e-7));
    }
    TFitResultPtr result=profile.Fit(&f,"Q0SRN","",lo,hi);
    out.migrad_stats=int(result);
    if (result.Get()) out.covariance_status=result->CovMatrixStatus();
    out.ndf=f.GetNDF(); out.chi_square=f.GetChisquare();
    for(int i=0;i<3;++i) { out.par.push_back(f.GetParameter(i)); out.err.push_back(f.GetParError(i)); }
    out.fit_valid=result.Get() && result->IsValid() && int(result)==0
        && out.covariance_status>=2 && out.ndf>=3 && finite_parameters(out);
    out.fit_method="curve_band";
    return out;
}
void publish(TDirectory* output, const TH2D& h, TProfile& profile,
    const FitResult& result, const Diagnostics& d,
    const std::vector<double>& low, const std::vector<double>& high) {
    if (!output) return;
    TDirectory::TContext context(output);
    profile.Write(("profile_"+std::string(h.GetName())).c_str(),TObject::kOverwrite);
    if (!finite_parameters(result)) return;
    TF1 f(("phc_"+std::string(h.GetName())).c_str(),
        "-[0]/sqrt(abs(x-[1]))+[2]",h.GetXaxis()->GetXmin(),h.GetXaxis()->GetXmax());
    for(int i=0;i<3;++i) { f.SetParameter(i,result.par[i]); if(result.err.size()==3) f.SetParError(i,result.err[i]); }
    f.Write("",TObject::kOverwrite);
    if (d.method=="curve_band") {
        TGraph lower,upper;
        lower.SetName(("band_lower_"+std::string(h.GetName())).c_str());
        upper.SetName(("band_upper_"+std::string(h.GetName())).c_str());
        for(int i=0;i<h.GetNbinsX();++i) {
            if(!std::isfinite(low[i]) || !std::isfinite(high[i])) continue;
            const int n=lower.GetN();
            lower.SetPoint(n,h.GetXaxis()->GetBinCenter(i+1),low[i]);
            upper.SetPoint(n,h.GetXaxis()->GetBinCenter(i+1),high[i]);
        }
        lower.Write("",TObject::kOverwrite); upper.Write("",TObject::kOverwrite);
    }
}
}

std::unique_ptr<TProfile> profile_in_band(const TH2D& h,
    const std::vector<double>& lower, const std::vector<double>& upper,
    const std::string& name, double min_effective_entries) {
    const int nx=h.GetNbinsX(),ny=h.GetNbinsY();
    if (int(lower.size())!=nx || int(upper.size())!=nx)
        throw std::invalid_argument("BHT profile: x-bound size mismatch");
    std::vector<double> edges(nx+1);
    for(int i=0;i<=nx;++i) edges[i]=h.GetXaxis()->GetBinLowEdge(i+1);
    auto p=std::make_unique<TProfile>(name.c_str(),"",nx,edges.data());
    p->SetDirectory(nullptr); p->Sumw2();
    double total=0.;
    for(int bx=1;bx<=nx;++bx) {
        if(!std::isfinite(lower[bx-1]) || !std::isfinite(upper[bx-1])
            || lower[bx-1]>=upper[bx-1]) continue;
        double n=0.,sum_y=0.,sum_y2=0.,sum_weights2=0.;
        for(int by=1;by<=ny;++by) {
            const double y=h.GetYaxis()->GetBinCenter(by);
            if(y<lower[bx-1] || y>upper[bx-1]) continue;
            const double count=h.GetBinContent(bx,by),error=h.GetBinError(bx,by);
            if(!std::isfinite(count) || count<0. || !std::isfinite(error))
                throw std::invalid_argument("BHT profile: invalid bin count/error");
            n+=count; sum_y+=count*y; sum_y2+=count*y*y; sum_weights2+=error*error;
        }
        const double effective=sum_weights2>0. ? n*n/sum_weights2 : 0.;
        if(n<=0. || effective<min_effective_entries) continue;
        p->SetBinEntries(bx,n); p->SetBinContent(bx,sum_y);
        p->SetBinError(bx,std::sqrt(std::max(0.,sum_y2)));
        p->GetBinSumw2()->SetAt(sum_weights2,bx);
        total+=n;
    }
    p->SetEntries(total);
    return p;
}

FitResult fit(TH2D* h,TCanvas* canvas,int pad,Diagnostics* diagnostics,
    TDirectory* output,const Options& o) {
    if(!h || !canvas) throw std::invalid_argument("BHT PHC requires histogram/canvas");
    Diagnostics d;
    FitResult initial=ana_helper::phc_fit(h,canvas,pad), chosen=initial;
    Config& conf=Config::getInstance();
    const auto window=conf.phc_time_window.at(conf.detector.Data());
    const int ymin=std::max(1,h->GetYaxis()->FindBin(window.first));
    const int ymax=std::min(h->GetNbinsY(),h->GetYaxis()->FindBin(window.second));
    auto raw=std::unique_ptr<TH1D>(h->ProjectionX(unique("bht_profile_projection").c_str(),ymin,ymax));
    raw->SetDirectory(nullptr);
    auto range=ana_helper::find_phc_range(raw.get(),conf.phc_de_range_ratio.at(conf.detector.Data()));
    int first=std::max(1,h->GetXaxis()->FindBin(range.first));
    int last=std::min(h->GetNbinsX(),h->GetXaxis()->FindBin(range.second));
    d.reference_entries=raw->Integral(first,last);
    d.selected_entries=d.reference_entries;
    auto selected=std::unique_ptr<TProfile>(h->ProfileX(unique("bht_profile_initial").c_str(),ymin,ymax));
    selected->SetDirectory(nullptr);
    std::vector<double> selected_low(h->GetNbinsX(),window.first),
                        selected_high(h->GetNbinsX(),window.second);
    auto anchor=peaks(*h,first,last,ymin,ymax,o.min_peak_significance);
    d.peak_points=int(anchor.size());
    d.initial_peak_rms=score(initial,anchor);
    d.selected_peak_rms=d.initial_peak_rms;
    double peak_coverage=0.;
    for(const auto& p:anchor) peak_coverage+=raw->GetBinContent(p.bin);
    peak_coverage/=std::max(1.,d.reference_entries);
    if(!o.enabled) d.reason="legacy_requested";
    else if(!finite_parameters(initial) || range.first>=range.second) d.reason="invalid_initial";
    else if(d.reference_entries<o.min_fit_entries) d.reason="low_statistics";
    else if(int(anchor.size())<o.min_points || peak_coverage<o.min_coverage) d.reason="no_clear_peak";
    else {
        FitResult current=initial,best=initial;
        double best_score=d.initial_peak_rms,best_coverage=0.;
        std::unique_ptr<TProfile> best_profile;
        std::vector<double> best_low,best_high;
        int best_iteration=0;
        double best_min_width=0.,best_max_width=0.;
        for(int iteration=1;iteration<=o.max_iterations;++iteration) {
            d.iterations_tried=iteration;
            std::vector<double> low(h->GetNbinsX(),std::numeric_limits<double>::quiet_NaN()), high=low;
            double covered=0.,entries=0.,min_width=o.max_half_width,max_width=0.;
            int points=0;
            for(int bx=first;bx<=last;++bx) {
                double center=value(h->GetXaxis()->GetBinCenter(bx),current.par);
                double width=o.half_width;
                auto peak=std::find_if(anchor.begin(),anchor.end(),[bx](const Peak& p){return p.bin==bx;});
                if(peak!=anchor.end()) width=std::max(width,std::abs(peak->y-center)+o.peak_margin);
                if(width>o.max_half_width || !std::isfinite(center)) continue;
                if(center-width<h->GetYaxis()->GetXmin() || center+width>h->GetYaxis()->GetXmax()) continue;
                low[bx-1]=center-width; high[bx-1]=center+width;
                min_width=std::min(min_width,width); max_width=std::max(max_width,width);
            }
            auto profile=profile_in_band(*h,low,high,unique("bht_profile_band"),o.min_bin_effective_entries);
            for(int bx=first;bx<=last;++bx) {
                if(profile->GetBinEntries(bx)<=0. || profile->GetBinError(bx)<=0.) continue;
                covered+=raw->GetBinContent(bx); entries+=profile->GetBinEntries(bx); ++points;
            }
            double coverage=covered/std::max(1.,d.reference_entries);
            if(points<o.min_points || entries<o.min_fit_entries || coverage<o.min_coverage) {
                d.reason="band_statistics"; break;
            }
            FitResult next=fit_profile(*profile,range.first,range.second,current);
            if(!next.fit_valid) { d.reason="band_fit_failed"; break; }
            next.additional={entries};
            double next_score=score(next,anchor),movement=0.,weight=0.;
            for(const auto& p:anchor) {
                movement+=p.weight*std::pow(value(p.x,next.par)-value(p.x,current.par),2);
                weight+=p.weight;
            }
            movement=std::sqrt(movement/std::max(1.,weight));
            current=next;
            if(next_score<best_score) {
                best_score=next_score; best=next; best_profile=std::move(profile);
                best_low=std::move(low); best_high=std::move(high);
                best_iteration=iteration; best_coverage=coverage;
                best_min_width=min_width; best_max_width=max_width;
            }
            if(iteration>=2 && movement<o.convergence_ns) break;
        }
        double gain=std::max(o.min_peak_gain_ns,o.min_peak_gain_fraction*d.initial_peak_rms);
        if(best_profile && d.initial_peak_rms-best_score>=gain) {
            chosen=best; selected=std::move(best_profile);
            selected_low=std::move(best_low); selected_high=std::move(best_high);
            d.method="curve_band"; d.reason="peak_alignment_improved";
            d.selected_iteration=best_iteration; d.selected_peak_rms=best_score;
            d.selected_entries=chosen.additional[0]; d.coverage=best_coverage;
            d.half_width_min=best_min_width; d.half_width_max=best_max_width;
        } else if(d.reason.empty()) d.reason="no_peak_gain";
    }
    if(!std::isfinite(d.initial_peak_rms)) d.initial_peak_rms=-1.;
    if(!std::isfinite(d.selected_peak_rms)) d.selected_peak_rms=-1.;
    if(d.method=="fixed") d.coverage=1.;
    canvas->cd(pad);
    gPad->Clear();
    gPad->SetTopMargin(.29);
    h->Draw("colz");
    if(d.method=="curve_band") {
    TGraph lower,upper;
    for(int bx=first;bx<=last;++bx) if(std::isfinite(selected_low[bx-1])) {
        int k=lower.GetN();
        double x=h->GetXaxis()->GetBinCenter(bx);
        lower.SetPoint(k,x,selected_low[bx-1]); upper.SetPoint(k,x,selected_high[bx-1]);
    }
    lower.SetLineColor(kGray+1);upper.SetLineColor(kGray+1);
    lower.SetLineStyle(2);upper.SetLineStyle(2);
    lower.DrawClone("L same");upper.DrawClone("L same");
    }
    selected->SetLineColor(kRed);selected->DrawCopy("same");
    TF1 f(unique("bht_phc_draw").c_str(),"-[0]/sqrt(abs(x-[1]))+[2]",range.first,range.second);
    for(int i=0;i<3;++i) f.SetParameter(i,chosen.par[i]);
    f.SetNpx(500);f.SetLineColor(kOrange);f.SetLineWidth(2);f.DrawClone("same");
    TLatex note;note.SetNDC();note.SetTextSize(.033);
    std::string channel=h->GetName();
    channel=channel.substr(0,channel.find("_BTOF"));
    std::replace(channel.begin(),channel.end(),'_',' ');
    note.DrawLatex(.18,.95,channel.c_str());
    const char* label=d.method=="curve_band" ? "curve band" : "fixed window";
    note.DrawLatex(.18,.90,Form("profile: %s, iter %d/%d",label,d.selected_iteration,d.iterations_tried));
    if(d.method=="curve_band") {
        note.DrawLatex(.18,.85,Form("peak RMS %.3f #rightarrow %.3f ns",d.initial_peak_rms,d.selected_peak_rms));
        note.DrawLatex(.18,.80,Form("band #pm%.1f..%.1f ns, selected %.0f / ref %.0f",d.half_width_min,d.half_width_max,d.selected_entries,d.reference_entries));
    } else {
        std::string reason=d.reason;
        std::replace(reason.begin(),reason.end(),'_',' ');
        note.DrawLatex(.18,.85,reason.c_str());
    }
    publish(output,*h,*selected,chosen,d,selected_low,selected_high);
    if(diagnostics) *diagnostics=d;
    return chosen;
}

void write_diagnostics(const std::vector<std::vector<Diagnostics>>& sides,TDirectory* output) {
    if(!output || sides.empty()) return;
    TDirectory::TContext context(output);
    TTree tree("profile_diagnostics","BHT PHC profile selection; main tree schema unchanged");
    int ch,side,iterations,selected_iteration,peak_points;
    double initial_rms,selected_rms,reference,selected,coverage,width_min,width_max;
    std::string method,reason;
    tree.Branch("ch",&ch);tree.Branch("side",&side);tree.Branch("method",&method);tree.Branch("reason",&reason);
    tree.Branch("iterations_tried",&iterations);tree.Branch("selected_iteration",&selected_iteration);
    tree.Branch("peak_points",&peak_points);tree.Branch("initial_peak_rms",&initial_rms);
    tree.Branch("selected_peak_rms",&selected_rms);tree.Branch("reference_entries",&reference);
    tree.Branch("selected_entries",&selected);tree.Branch("coverage",&coverage);
    tree.Branch("half_width_min",&width_min);tree.Branch("half_width_max",&width_max);
    for(side=0;side<int(sides.size());++side) for(ch=0;ch<int(sides[side].size());++ch) {
        const auto& d=sides[side][ch];method=d.method;reason=d.reason;
        iterations=d.iterations_tried;selected_iteration=d.selected_iteration;peak_points=d.peak_points;
        initial_rms=d.initial_peak_rms;selected_rms=d.selected_peak_rms;
        reference=d.reference_entries;selected=d.selected_entries;coverage=d.coverage;
        width_min=d.half_width_min;width_max=d.half_width_max;tree.Fill();
    }
    tree.Write();
}
}
