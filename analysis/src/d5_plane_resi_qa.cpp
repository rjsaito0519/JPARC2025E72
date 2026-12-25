// Per-plane residual QA for the D5 alignment (BLC1a/b, BLC2a/b), selected beam only
// Usage: d5_plane_resi_qa <run> [--pion | --kaon | --all] [--bcin <BcIn.root>]
//                         [--bcout <BcOut.root>] [--d5 <D5.root>] [-o <out.pdf>]
// Defaults (S = Pi for --pion (default), K for --kaon / --all):
//           BcIn  DECODE_DIR/runXXXXX/runXXXXX_BcIn_resi_S.root
//           BcOut DECODE_DIR/runXXXXX/runXXXXX_BcOut_resi_S.root
//           D5    DECODE_DIR/runXXXXX/runXXXXX_D5_S.root
//           pdf   OUTPUT_DIR/img/runXXXXX/d5_plane_resi_qa_runXXXXX_<Pi|K|All>.pdf
//
// All residual pages use the selected beam (histogram suffix _Pi / _K, none for --all).
// Chamber-fit residuals (BcIn: BLC1a+b, BcOut: BLC2a+b) are drawn per plane.
// D5 joint-fit pages (D5WireResi_*): the D5Fit
// residual (hit in the fit), the exclusive residual D5Excl (hit left out of the refit), the
// exclusive pull D5Pull = D5Excl / Res, and the D5Fit residual versus the track position along
// the wire (s_perp) and across it (s_para, the measured coordinate). Files decoded before the
// per-beam-flag histograms existed fall back to the all-beam D5Fit only. Last pages: D5Track QA of the rank0 pairs from the
// d5 tree with the same beam selection (delta, momentum, chi2, fit vs BLC1, BLC2 - matrix output
// residual in linear and log scale); all-beam D5Track_* histograms for files without the tree.
// Native DC Gaussian peak centers are cached per histogram for all residual QA pages.

#include "ana_helper.h"
#include "d5_helper.h"
#include "paths.h"

#include <TBox.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TROOT.h>
#include <TString.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <vector>

namespace
{

const std::vector<TString> kDets = { "BLC1a", "BLC1b", "BLC2a", "BLC2b" };
const std::vector<TString> kPlanes = { "U1", "UP1", "V1", "VP1", "U2", "UP2", "V2", "VP2" };
constexpr Double_t kRange = 1.2; // [mm] drawn residual range

using Core = d5_helper::GaussCore;

// Gauss core in +-1.5 sigma, iterated from the peak
Core
fit_pull_core(TH1* h, Double_t sigma0)
{
  if (!h) return Core();
  return d5_helper::fit_core(h, h->GetBinCenter(h->GetMaximumBin()), sigma0, 5);
}

// Fit an isolated, full-axis clone once. The native fitter draws even with a null
// canvas, so keep its graphics on a scratch canvas, away from report pages.
Core
residual_peak(TH1* source)
{
  static std::map<const TH1*, Core> cache;
  const auto found = cache.find(source);
  if (found != cache.end()) return found->second;
  Core peak;
  if (auto* original = dynamic_cast<TH1D*>(source)) {
    static TCanvas scratch("d5_peak_fit_scratch", "", 600, 400);
    TVirtualPad* previous = gPad;
    scratch.cd();
    std::unique_ptr<TH1D> hist(static_cast<TH1D*>(original->Clone(
        TString(original->GetName()) + "_native_peak")));
    hist->SetDirectory(nullptr);
    hist->GetXaxis()->SetRange(0, 0);
    const auto fit = ana_helper::residual_fit(hist.get(), nullptr, 0);
    peak.fit_status = fit.migrad_stats;
    // The native fitter also checks positive NDF at both fitting stages.
    if ((fit.migrad_stats == 0 || fit.migrad_stats == 4000)
        && fit.par.size() == 3 && fit.err.size() == 3) {
      peak.valid = kTRUE;
      for (Int_t i = 0; i < 3; ++i)
        peak.valid = peak.valid && std::isfinite(fit.par[i])
                     && std::isfinite(fit.err[i]) && fit.err[i] >= 0.;
      peak.valid = peak.valid && fit.par[2] > 0.;
      if (peak.valid) {
        peak.mean = fit.par[1];
        peak.mean_err = fit.err[1];
        peak.sigma = fit.par[2];
      }
    }
    scratch.Clear();
    if (previous) previous->cd();
  }
  cache[source] = peak;
  return peak;
}

TString
peak_label(const Core& peak, const TString& prefix)
{
  if (!peak.valid) return prefix + " unavailable";
  return Form("%s %+.3f / #sigma %.3f", prefix.Data(), peak.mean, peak.sigma);
}

TString
peak_summary(const Core& peak, Int_t precision = 3)
{
  if (!peak.valid) return "unavailable";
  return Form("%+.*f %.*f", precision, peak.mean, precision, peak.sigma);
}

TGraph*
peak_graph(const Core peaks[8], Double_t scale = 1., Double_t offset = 0.)
{
  auto* graph = new TGraph;
  for (Int_t p = 0; p < 8; ++p)
    if (peaks[p].valid)
      graph->SetPoint(graph->GetN(), p + offset, scale * peaks[p].mean);
  return graph;
}

TH1*
get_clone(TFile* f, const TString& name)
{
  if (!f) return nullptr;
  auto* h = dynamic_cast<TH1*>(f->Get(name));
  if (!h) return nullptr;
  auto* c = dynamic_cast<TH1*>(h->Clone(name + "_qa"));
  c->SetDirectory(nullptr);
  return c;
}

// residual vs plane from the per-plane 1D histograms (x: plane 0-7, y: residual)
TH2D*
stack_planes(TFile* f, const TString& det, const TString& suffix, Double_t range)
{
  auto* h0 = dynamic_cast<TH1*>(f->Get(Form("%s_Track_Residual_plane0%s", det.Data(), suffix.Data())));
  if (!h0) return nullptr;
  const Int_t lo = h0->FindBin(-range), hi = h0->FindBin(range);
  auto* h2 = new TH2D(Form("h2_%s%s", det.Data(), suffix.Data()), "", 8, -0.5, 7.5, hi - lo + 1,
                      h0->GetBinLowEdge(lo), h0->GetBinLowEdge(hi + 1));
  h2->SetDirectory(nullptr);
  for (Int_t p = 0; p < 8; ++p) {
    auto* h = dynamic_cast<TH1*>(f->Get(Form("%s_Track_Residual_plane%d%s", det.Data(), p, suffix.Data())));
    if (!h) continue;
    for (Int_t b = lo; b <= hi; ++b)
      h2->SetBinContent(p + 1, b - lo + 1, h->GetBinContent(b));
  }
  for (Int_t p = 0; p < 8; ++p) h2->GetXaxis()->SetBinLabel(p + 1, kPlanes[p]);
  return h2;
}

void
draw_vs_plane(TH2* h2, const TString& title, const Core peaks[8], Bool_t pull = kFALSE)
{
  h2->SetTitle(title + ";plane;residual [mm]");
  h2->GetXaxis()->SetLabelSize(0.06);
  h2->Draw("colz");
  auto* pr = peak_graph(peaks);
  pr->SetLineColor(kBlack);
  pr->SetMarkerColor(kBlack);
  pr->SetMarkerStyle(20);
  pr->SetMarkerSize(0.6);
  // Keep each center visible across its plane bin, without joining different
  // planes. The line is a display span, not a fit uncertainty or a new mean.
  for (Int_t i = 0; i < pr->GetN(); ++i) {
    Double_t plane, center;
    pr->GetPoint(i, plane, center);
    const Int_t bin = h2->GetXaxis()->FindBin(plane);
    auto* segment = new TLine(h2->GetXaxis()->GetBinLowEdge(bin), center,
                              h2->GetXaxis()->GetBinUpEdge(bin), center);
    segment->SetLineColor(kBlack);
    segment->SetLineWidth(2);
    segment->Draw("same");
  }
  if (pr->GetN()) pr->Draw("P SAME");
  TLatex label;
  label.SetNDC();
  label.SetTextSize(0.03);
  label.DrawLatex(0.14, 0.92, pull ? "Pull core center (unavailable: no point)"
                                       : "Gaussian peak center (unavailable: no point)");
}

// D5WireResi histogram of the selected beam
TString g_d5_suffix = "_Pi";

// label of the selected beam
TString
sel_label()
{
  if (g_d5_suffix.IsNull()) return "all beam";
  return g_d5_suffix == "_K" ? "K window" : "#pi";
}

TObject*
get_d5(TFile* f, const TString& name)
{
  return f->Get(name + g_d5_suffix);
}


TString
unavailable_planes(const Core values[8])
{
  TString text;
  for (Int_t p = 0; p < 8; ++p) {
    if (values[p].valid) continue;
    if (!text.IsNull()) text += ", ";
    text += kPlanes[p];
  }
  return text;
}

void
draw_peak_overview(TCanvas* canvas, const Core fits[4][8], const Core exclusive[4][8],
                   Int_t run, const TString& pdf)
{
  constexpr Double_t tolerance = 5.; // [um], display reference, not the D5 correction criterion
  Core peaks[4][2][8];
  for (std::size_t d = 0; d < kDets.size(); ++d)
    for (Int_t p = 0; p < 8; ++p) {
      peaks[d][0][p] = fits[d][p];
      peaks[d][1][p] = exclusive[d][p];
    }

  canvas->Clear();
  canvas->cd();
  TLatex title;
  title.SetNDC();
  title.SetTextFont(42);
  title.SetTextSize(0.028);
  title.DrawLatex(0.06, 0.962, Form("run%05d  D5 residual peak overview (%s)",
                                  run, sel_label().Data()));
  auto* panels = new TPad("d5_peak_panels", "", 0., 0.055, 1., 0.88);
  panels->Draw();
  panels->Divide(2, 2, 0.008, 0.008);
  TGraph* legend_graphs[2] = {nullptr, nullptr};
  TLine* legend_limits[2] = {nullptr, nullptr};
  for (std::size_t d = 0; d < kDets.size(); ++d) {
    panels->cd(d + 1);
    gPad->SetLeftMargin(0.14);
    gPad->SetRightMargin(0.13);
    gPad->SetBottomMargin(0.15);
    gPad->SetTopMargin(0.23);
    gPad->SetGridy();
    Double_t extent = 12.5;
    Int_t valid[2] = {0, 0}, outside[2] = {0, 0};
    for (Int_t k = 0; k < 2; ++k)
      for (Int_t p = 0; p < 8; ++p) {
        const Core& value = peaks[d][k][p];
        if (!value.valid) continue;
        ++valid[k];
        if (std::abs((1000. * value.mean)) > tolerance + 1.e-9) ++outside[k];
        extent = std::max(extent, 1.25 * std::abs((1000. * value.mean)));
      }
    auto* frame = new TH1D(Form("d5_peak_axis_%zu", d), "", 8, -0.5, 7.5);
    frame->SetDirectory(nullptr);
    frame->SetMinimum(-extent);
    frame->SetMaximum(extent);
    frame->SetTitle(";Plane;Gaussian peak center [#mum]");
    for (Int_t p = 0; p < 8; ++p) frame->GetXaxis()->SetBinLabel(p + 1, kPlanes[p]);
    frame->GetXaxis()->SetLabelSize(0.055);
    frame->GetXaxis()->SetTitleSize(0.05);
    frame->GetYaxis()->SetLabelSize(0.045);
    frame->GetYaxis()->SetTitleSize(0.05);
    frame->GetYaxis()->SetTitleOffset(1.35);
    frame->Draw("AXIS");
    auto* band = new TBox(-0.5, -tolerance, 7.5, tolerance);
    band->SetFillColorAlpha(kGreen + 1, 0.10);
    band->SetLineColor(kWhite);
    band->Draw("same");
    auto* zero = new TLine(-0.5, 0., 7.5, 0.);
    zero->SetLineColor(kGray + 2);
    zero->Draw("same");
    for (Int_t reference = 0; reference < 2; ++reference) {
      const Double_t guide = reference == 0 ? tolerance : 10.;
      const Color_t color = reference == 0 ? kRed + 1 : kViolet + 1;
      for (const Double_t limit : {-guide, guide}) {
        auto* line = new TLine(-0.5, limit, 7.5, limit);
        line->SetLineColor(color);
        line->SetLineStyle(reference == 0 ? 2 : 3);
        line->SetLineWidth(2);
        line->Draw("same");
        legend_limits[reference] = line;
        TLatex label;
        label.SetTextFont(42);
        label.SetTextSize(0.032);
        label.SetTextAlign(12);
        label.SetTextColor(color);
        label.DrawLatex(7.65, limit, Form("%+g #mum", limit));
      }
    }
    for (Int_t k = 0; k < 2; ++k) {
      auto* graph = peak_graph(peaks[d][k], 1000., k == 0 ? -0.08 : 0.08);
      graph->SetName(Form("d5_peak_%zu_%d", d, k));
      graph->SetMarkerStyle(k == 0 ? 20 : 25);
      graph->SetMarkerSize(1.1);
      graph->SetMarkerColor(k == 0 ? kBlue + 1 : kOrange + 7);
      graph->SetLineColor(k == 0 ? kBlue + 1 : kOrange + 7);
      // Span the whole plane bin at its cached Gaussian center. Adjacent
      // planes remain independent; the horizontal span is not an uncertainty.
      for (Int_t p = 0; p < 8; ++p) {
        if (!peaks[d][k][p].valid) continue;
        const Double_t center = 1000. * peaks[d][k][p].mean;
        auto* segment = new TLine(frame->GetXaxis()->GetBinLowEdge(p + 1), center,
                                  frame->GetXaxis()->GetBinUpEdge(p + 1), center);
        segment->SetLineColor(graph->GetLineColor());
        segment->SetLineWidth(2);
        segment->Draw("same");
      }
      if (graph->GetN()) graph->Draw("P SAME");
      if (d == 0) legend_graphs[k] = graph;
    }
    frame->Draw("AXIS SAME");
    TLatex info;
    info.SetNDC();
    info.SetTextFont(42);
    info.SetTextSize(0.055);
    info.DrawLatex(0.14, 0.93, kDets[d]);
    info.SetTextSize(0.032);
    info.DrawLatex(0.14, 0.87, Form("Outside #pm5 #mum: D5 fit %d/%d; exclusive %d/%d",
                                  outside[0], valid[0], outside[1], valid[1]));
    info.SetTextColor(kGray + 2);
    if (valid[0] != 8)
      info.DrawLatex(0.14, 0.82, "D5 fit unavailable: " + unavailable_planes(peaks[d][0]));
    if (valid[1] != 8)
      info.DrawLatex(0.14, 0.78, "Exclusive unavailable: " + unavailable_planes(peaks[d][1]));
  }
  canvas->cd();
  auto* legend = new TLegend(0.12, 0.89, 0.92, 0.945);
  legend->SetNColumns(2);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextSize(0.018);
  legend->AddEntry(legend_graphs[0], "D5 fit (hit included)", "lp");
  legend->AddEntry(legend_graphs[1], "Exclusive (hit left out)", "lp");
  legend->AddEntry(legend_limits[0], "Display reference #pm5 #mum", "l");
  legend->AddEntry(legend_limits[1], "Display reference #pm10 #mum", "l");
  legend->Draw();
  TLatex footer;
  footer.SetNDC();
  footer.SetTextFont(42);
  footer.SetTextSize(0.014);
  footer.DrawLatex(0.06, 0.023,
      "Native DC Gaussian centers; unavailable: no point. Display #pm5 and #pm10 #mum; D5 position correction criterion: 10 #mum.");
  canvas->Print(pdf, "Title:D5 residual peak overview");
}

void
usage(const char* argv0)
{
  std::cerr << "Usage: " << argv0 << " <run> [--pion | --kaon | --all] [--bcin <file>]"
            << " [--bcout <file>] [--d5 <file>] [-o <out.pdf>]\n";
}

} // namespace

Int_t
main(Int_t argc, char** argv)
{
  if (argc < 2) { usage(argv[0]); return 1; }
  const Int_t run = std::atoi(argv[1]);
  d5_helper::BeamSel beam;
  TString path_bcin, path_bcout, path_d5, path_pdf;
  for (Int_t i = 2; i < argc; ++i) {
    const TString a = argv[i];
    if (d5_helper::parse_beam_option(a, beam)) continue;
    if (a == "--bcin" && i + 1 < argc) path_bcin = argv[++i];
    else if (a == "--bcout" && i + 1 < argc) path_bcout = argv[++i];
    else if (a == "--d5" && i + 1 < argc) path_d5 = argv[++i];
    else if (a == "-o" && i + 1 < argc) path_pdf = argv[++i];
    else { usage(argv[0]); return 1; }
  }
  g_d5_suffix = beam.hist_suffix;
  const char* sfx = beam.param_suffix.Data();
  if (path_pdf.IsNull())
    path_pdf = Form("%s/d5_plane_resi_qa_run%05d_%s.pdf",
                    ana_helper::get_img_dir(OUTPUT_DIR, run).Data(), run, beam.out_tag.Data());
  if (path_bcin.IsNull())
    path_bcin = Form("%s/run%05d/run%05d_BcIn_resi_%s.root", DECODE_DIR.Data(), run, run, sfx);
  if (path_bcout.IsNull())
    path_bcout = Form("%s/run%05d/run%05d_BcOut_resi_%s.root", DECODE_DIR.Data(), run, run, sfx);
  if (path_d5.IsNull())
    path_d5 = Form("%s/run%05d/run%05d_D5_%s.root", DECODE_DIR.Data(), run, run, sfx);

  auto* f_bcin = TFile::Open(path_bcin);
  auto* f_bcout = TFile::Open(path_bcout);
  auto* f_d5 = TFile::Open(path_d5);
  if (!f_bcin || !f_bcout || !f_d5 || f_bcin->IsZombie() || f_bcout->IsZombie() || f_d5->IsZombie()) {
    std::cerr << "cannot open input files" << std::endl;
    return 1;
  }

  // Check the destination before ROOT rendering: TCanvas::Print can report
  // successful pages even after TPDF::Open failed.
  const std::filesystem::path output(path_pdf.Data());
  std::error_code output_error;
  if (output.has_parent_path())
    std::filesystem::create_directories(output.parent_path(), output_error);
  if (output_error) {
    std::cerr << "cannot create PDF directory " << output.parent_path()
              << ": " << output_error.message() << std::endl;
    return 1;
  }
  {
    std::ofstream probe(output, std::ios::binary | std::ios::trunc);
    if (!probe) {
      std::cerr << "cannot open PDF output " << path_pdf << std::endl;
      return 1;
    }
  }

  gROOT->SetBatch(kTRUE);
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(1);
  gStyle->SetTitleFontSize(0.07);
  gStyle->SetPaperSize(29.0, 20.5);

  // core[det][plane]: chamber fit, D5Fit, D5Excl, D5Pull (selected beam)
  Core c_ch[4][8], c_d5[4][8], c_ex[4][8], c_pu[4][8];

  auto* c = new TCanvas("c", "c", 1600, 1130);
  c->Print(path_pdf + "[");
  // Cache native residual centers before any drawing, axis restriction or rebinning.
  for (std::size_t d = 0; d < kDets.size(); ++d)
    for (Int_t p = 0; p < 8; ++p) {
      c_ch[d][p] = residual_peak(dynamic_cast<TH1*>(((d < 2) ? f_bcin : f_bcout)->Get(
          Form("%s_Track_Residual_plane%d%s", kDets[d].Data(), p, g_d5_suffix.Data()))));
      c_d5[d][p] = residual_peak(dynamic_cast<TH1*>(get_d5(f_d5,
          Form("D5WireResi_%s_D5Fit_plane%d", kDets[d].Data(), p))));
      c_ex[d][p] = residual_peak(dynamic_cast<TH1*>(get_d5(f_d5,
          Form("D5WireResi_%s_D5Excl_plane%d", kDets[d].Data(), p))));
      std::unique_ptr<TH1> pull(get_clone(f_d5, Form("D5WireResi_%s_D5Pull_plane%d%s",
          kDets[d].Data(), p, g_d5_suffix.Data())));
      c_pu[d][p] = fit_pull_core(pull.get(), 2.0);
    }
  draw_peak_overview(c, c_d5, c_ex, run, path_pdf);

  // residual vs plane (2D): chamber fit, D5 fit and exclusive pull
  for (const TString& kind : { TString("chamber"), TString("D5Fit"), TString("D5Pull") }) {
    c->Clear();
    c->Divide(2, 2, 0.002, 0.002);
    for (std::size_t d = 0; d < kDets.size(); ++d) {
      c->cd(d + 1);
      gPad->SetRightMargin(0.12);
      TH2* h2 = nullptr;
      TString title;
      if (kind.BeginsWith("D5")) {
        auto* src = dynamic_cast<TH2*>(get_d5(f_d5, Form("D5WireResi_%s_%s_vs_plane", kDets[d].Data(), kind.Data())));
        if (!src || src->GetEntries() <= 0) continue;
        h2 = dynamic_cast<TH2*>(src->Clone(Form("h2_%s_%s", kDets[d].Data(), kind.Data())));
        h2->SetDirectory(nullptr);
        if (kind == "D5Fit") h2->GetYaxis()->SetRangeUser(-1.5, 1.5);
        else h2->GetYaxis()->SetRangeUser(-10.0, 10.0);
        for (Int_t p = 0; p < 8; ++p) h2->GetXaxis()->SetBinLabel(p + 1, kPlanes[p]);
        title = Form("%s %s (%s)", kDets[d].Data(), kind == "D5Fit" ? "D5 fit" : "D5 exclusive pull",
                     sel_label().Data());
      } else {
        h2 = stack_planes((d < 2) ? f_bcin : f_bcout, kDets[d], g_d5_suffix, 0.8);
        title = Form("%s chamber fit (%s)", kDets[d].Data(), sel_label().Data());
      }
      if (h2) {
        draw_vs_plane(h2, title, kind == "chamber" ? c_ch[d] :
                                     kind == "D5Fit" ? c_d5[d] : c_pu[d], kind == "D5Pull");
        if (kind == "D5Pull") h2->GetYaxis()->SetTitle("residual / Res");
      }
    }
    c->cd();
    c->Print(path_pdf, Form("Title:residual vs plane %s", kind.Data()));
  }

  for (std::size_t d = 0; d < kDets.size(); ++d) {
    TFile* f_track = (d < 2) ? f_bcin : f_bcout;
    c->Clear();
    c->Divide(4, 2, 0.002, 0.002);
    for (Int_t p = 0; p < 8; ++p) {
      c->cd(p + 1);
      gPad->SetLeftMargin(0.12);
      gPad->SetRightMargin(0.03);
      auto* hk = get_clone(f_track, Form("%s_Track_Residual_plane%d%s", kDets[d].Data(), p, g_d5_suffix.Data()));
      if (!hk) continue;
      hk->Rebin(2);
      hk->SetTitle(Form("%s-%s (chamber fit, %s);residual [mm];count", kDets[d].Data(), kPlanes[p].Data(),
                        sel_label().Data()));
      hk->GetXaxis()->SetRangeUser(-kRange, kRange);
      hk->GetYaxis()->SetTitleOffset(0.8);
      hk->SetLineColor(kBlack);
      hk->SetFillColorAlpha(kGray, 0.5);
      hk->Draw("hist");
      TLatex t;
      t.SetNDC();
      t.SetTextSize(0.05);
      t.DrawLatex(0.15, 0.84, peak_label(c_ch[d][p], "peak"));
    }
    c->cd();
    c->Print(path_pdf, Form("Title:%s chamber fit", kDets[d].Data()));
  }

  for (std::size_t d = 0; d < kDets.size(); ++d) {
    c->Clear();
    c->Divide(4, 2, 0.002, 0.002);
    for (Int_t p = 0; p < 8; ++p) {
      c->cd(p + 1);
      gPad->SetLeftMargin(0.12);
      gPad->SetRightMargin(0.03);
      auto* src = dynamic_cast<TH1*>(get_d5(f_d5, Form("D5WireResi_%s_D5Fit_plane%d", kDets[d].Data(), p)));
      if (!src) continue;
      auto* hd = dynamic_cast<TH1*>(src->Clone(Form("%s_qa", src->GetName())));
      hd->SetDirectory(nullptr);
      hd->SetTitle(Form("%s-%s (D5 fit, %s);residual [mm];count", kDets[d].Data(), kPlanes[p].Data(),
                        sel_label().Data()));
      hd->GetXaxis()->SetRangeUser(-2.0, 2.0);
      hd->GetYaxis()->SetTitleOffset(0.8);
      hd->SetLineColor(kBlue + 1);
      hd->SetFillColorAlpha(kAzure - 9, 0.5);
      TH1* he = nullptr;
      if (auto* e = dynamic_cast<TH1*>(get_d5(f_d5, Form("D5WireResi_%s_D5Excl_plane%d", kDets[d].Data(), p)))) {
        he = dynamic_cast<TH1*>(e->Clone(Form("%s_qa", e->GetName())));
        he->SetDirectory(nullptr);
        he->SetLineColor(kRed + 1);
        he->SetLineWidth(2);
        hd->SetMaximum(1.15 * std::max(hd->GetMaximum(), he->GetMaximum()));
      }
      hd->Draw("hist");
      if (he) he->Draw("hist same");
      TLatex t;
      t.SetNDC();
      t.SetTextSize(0.05);
      t.DrawLatex(0.15, 0.84, peak_label(c_d5[d][p], "fit peak"));
      if (he) {
        t.SetTextColor(kRed + 1);
        t.DrawLatex(0.15, 0.78, peak_label(c_ex[d][p], "excl peak"));
        t.DrawLatex(0.15, 0.72, peak_label(c_pu[d][p], "pull core"));
      }
      if (p == 0) {
        auto* leg = new TLegend(0.62, 0.74, 0.97, 0.88);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->AddEntry(hd, "D5 fit", "f");
        if (he) leg->AddEntry(he, "exclusive", "l");
        leg->Draw();
      }
    }
    c->cd();
    c->Print(path_pdf, Form("Title:%s D5 fit", kDets[d].Data()));
  }

  // D5Fit residual vs track position along the wire (s_perp) / across it (s_para): profile per plane
  const Int_t kPlaneColor[8] = { kBlue + 1, kAzure + 7, kRed + 1, kOrange + 7,
                                 kGreen + 2, kTeal + 3, kMagenta + 1, kGray + 2 };
  for (const TString& st : { TString("sperp"), TString("spara") }) {
    c->Clear();
    c->Divide(2, 2, 0.002, 0.002);
    for (std::size_t d = 0; d < kDets.size(); ++d) {
      c->cd(d + 1);
      gPad->SetLeftMargin(0.12);
      TLegend* leg = nullptr;
      Bool_t first = kTRUE;
      for (Int_t p = 0; p < 8; ++p) {
        auto* h2 = dynamic_cast<TH2*>(get_d5(f_d5, Form("D5WireResi_%s_D5Fit_plane%d_vs_%s", kDets[d].Data(), p, st.Data())));
        if (!h2 || h2->GetEntries() <= 0) continue;
        auto* pr = h2->ProfileX(Form("pr_%s_%d_%s", kDets[d].Data(), p, st.Data()));
        pr->SetDirectory(nullptr);
        pr->SetTitle(Form("%s D5 fit residual vs %s (%s);%s [mm];mean residual [mm]", kDets[d].Data(),
                          st == "sperp" ? "s_{perp}" : "s_{para}", sel_label().Data(),
                          st == "sperp" ? "s_{perp} (along the wire)" : "s_{para} (across the wire)"));
        pr->SetMinimum(-0.3);
        pr->SetMaximum(0.3);
        pr->SetLineColor(kPlaneColor[p]);
        pr->SetMarkerColor(kPlaneColor[p]);
        pr->SetMarkerStyle(20);
        pr->SetMarkerSize(0.4);
        pr->Draw(first ? "" : "same");
        first = kFALSE;
        if (d == 0) {
          if (!leg) { leg = new TLegend(0.80, 0.55, 0.98, 0.95); leg->SetBorderSize(0); leg->SetFillStyle(0); }
          leg->AddEntry(pr, kPlanes[p], "lp");
        }
      }
      if (leg) leg->Draw();
      TLatex diagnostic;
      diagnostic.SetNDC();
      diagnostic.SetTextSize(0.028);
      diagnostic.DrawLatex(0.14, 0.92, "mean (diagnostic; not Gaussian center)");
    }
    c->cd();
    c->Print(path_pdf, Form("Title:D5 fit residual vs %s", st.Data()));
  }

  // D5Track QA of the rank0 pairs: from the d5 tree with the beam selection; the all-beam
  // D5Track_* histograms for files without the tree
  if (auto* tree = dynamic_cast<TTree*>(f_d5->Get("d5"))) {
    TString cut = "d5_pair_rank==0";
    if (beam.flag >= 0) cut += Form("&&beam_flag==%d", beam.flag);
    const TString lab = sel_label();
    struct Plot { const char* name; const char* expr; const char* title; Int_t nx; Double_t xlo, xhi;
                  Int_t ny; Double_t ylo, yhi; Bool_t logy; };
    const std::vector<Plot> page1 = {
      { "qa_delta", "d5_delta", "#delta;#delta [%];count", 200, -10, 10, 0, 0, 0, kFALSE },
      { "qa_mom", "d5_momentum", "momentum;p [GeV/c];count", 200, 0.5, 1.5, 0, 0, 0, kFALSE },
      { "qa_chi2", "d5_fit_chi2", "D5 fit #chi^{2};#chi^{2};count", 150, 0, 300, 0, 0, 0, kFALSE },
      { "qa_chi2ndf", "d5_fit_chi2_ndf", "D5 fit #chi^{2}/NDF;#chi^{2}/NDF;count", 150, 0, 30, 0, 0, 0, kFALSE },
      { "qa_chi2ndf_log", "d5_fit_chi2_ndf", "D5 fit #chi^{2}/NDF (log);#chi^{2}/NDF;count", 200, 0, 100, 0, 0, 0, kTRUE },
      { "qa_fitx0", "d5_fit_x0:blc1_x[d5_blc1_trk]", "fit x_{0} vs BLC1 x_{0};BLC1 x_{0} [mm];fit x_{0} [mm]", 100, -100, 100, 100, -100, 100, kFALSE },
      { "qa_fity0", "d5_fit_y0:blc1_y[d5_blc1_trk]", "fit y_{0} vs BLC1 y_{0};BLC1 y_{0} [mm];fit y_{0} [mm]", 100, -50, 50, 100, -50, 50, kFALSE },
      { "qa_fitdx", "d5_fit_x0-blc1_x[d5_blc1_trk]", "fit x_{0} - BLC1 x_{0};#Deltax_{0} [mm];count", 200, -2, 2, 0, 0, 0, kTRUE },
      { "qa_fitdy", "d5_fit_y0-blc1_y[d5_blc1_trk]", "fit y_{0} - BLC1 y_{0};#Deltay_{0} [mm];count", 200, -2, 2, 0, 0, 0, kTRUE },
    };
    // residual = BLC2 track - matrix output of the fit at D5ZOut
    const std::vector<Plot> page2 = {
      { "qa_resx", "d5_residual_x", "residual X (BLC2 - mtx out);residual X [mm];count", 200, -1, 1, 0, 0, 0, kFALSE },
      { "qa_resy", "d5_residual_y", "residual Y (BLC2 - mtx out);residual Y [mm];count", 200, -1, 1, 0, 0, 0, kFALSE },
      { "qa_resxy", "d5_residual_y:d5_residual_x", "residual Y vs X;residual X [mm];residual Y [mm]", 100, -1, 1, 100, -1, 1, kFALSE },
      { "qa_resx_log", "d5_residual_x", "residual X (log);residual X [mm];count", 200, -50, 50, 0, 0, 0, kTRUE },
      { "qa_resy_log", "d5_residual_y", "residual Y (log);residual Y [mm];count", 200, -150, 50, 0, 0, 0, kTRUE },
      { "qa_resxy_log", "d5_residual_y:d5_residual_x", "residual Y vs X (log z);residual X [mm];residual Y [mm]", 100, -50, 50, 100, -150, 50, kTRUE },
    };
    auto draw_page = [&](const std::vector<Plot>& plots, Int_t nx, Int_t ny, const TString& page) {
      gStyle->SetOptStat(1110);
      c->Clear();
      c->Divide(nx, ny, 0.002, 0.002);
      for (std::size_t i = 0; i < plots.size(); ++i) {
        const Plot& pl = plots[i];
        c->cd(i + 1);
        gPad->SetLeftMargin(0.13);
        gPad->SetRightMargin(pl.ny > 0 ? 0.13 : 0.04);
        TH1* h = (pl.ny > 0)
          ? static_cast<TH1*>(new TH2D(pl.name, "", pl.nx, pl.xlo, pl.xhi, pl.ny, pl.ylo, pl.yhi))
          : static_cast<TH1*>(new TH1D(pl.name, "", pl.nx, pl.xlo, pl.xhi));
        h->SetDirectory(gDirectory);
        tree->Draw(Form("%s>>%s", pl.expr, pl.name), cut, "goff");
        h->SetDirectory(nullptr);
        TString title = pl.title;
        title.Insert(title.Index(";"), " (" + lab + ")");
        h->SetTitle(title);
        h->SetLineColor(kBlue + 1);
        if (pl.ny > 0) {
          if (pl.logy) gPad->SetLogz();
          h->Draw("colz");
        } else {
          if (pl.logy) gPad->SetLogy();
          h->Draw("hist");
        }
      }
      c->cd();
      c->Print(path_pdf, "Title:" + page);
      gStyle->SetOptStat(0);
    };
    f_d5->cd();
    draw_page(page1, 3, 3, "D5Track QA");
    draw_page(page2, 3, 2, "D5Track residual");
  } else {
    const char* names[9] = { "D5Track_Delta", "D5Track_Momentum", "D5Track_D5Chi2",
                             "D5Track_D5Chi2NDF", "D5Track_ResidualX", "D5Track_ResidualY",
                             "D5Track_ResidualXY", "D5Track_FitX0VsBLC1x", "D5Track_FitY0VsBLC1y" };
    gStyle->SetOptStat(1110);
    c->Clear();
    c->Divide(3, 3, 0.002, 0.002);
    for (Int_t i = 0; i < 9; ++i) {
      c->cd(i + 1);
      auto* obj = f_d5->Get(names[i]);
      if (!obj) continue;
      if (auto* h2 = dynamic_cast<TH2*>(obj)) h2->Draw("colz");
      else if (auto* h1 = dynamic_cast<TH1*>(obj)) h1->Draw();
    }
    c->cd();
    c->Print(path_pdf, "Title:D5Track QA (all beams)");
    gStyle->SetOptStat(0);
  }

  // Summary uses the same cached residual peak centers (pull: dedicated core).
  c->Clear();
  c->cd();
  TLatex t;
  t.SetNDC();
  t.SetTextFont(82);
  t.SetTextSize(0.016);
  Double_t y = 0.95;
  t.DrawLatex(0.03, y, Form("run %05d  per-plane residual Gaussian peak / sigma [mm] (pull: dedicated core)", run));
  y -= 0.03;
  t.DrawLatex(0.03, y, Form("chamber fit (%s): %s, %s", sel_label().Data(), gSystem->BaseName(path_bcin),
                            gSystem->BaseName(path_bcout)));
  y -= 0.025;
  t.DrawLatex(0.03, y, Form("D5 fit (%s): %s", sel_label().Data(), gSystem->BaseName(path_d5)));
  y -= 0.035;
  t.DrawLatex(0.03, y, "plane          chamber peak/sig   D5fit peak/sig   excl peak/sig    pull core/sig");
  y -= 0.022;
  for (std::size_t d = 0; d < kDets.size(); ++d) {
    for (Int_t p = 0; p < 8; ++p) {
      t.DrawLatex(0.03, y, Form("%-5s-%-4s    %-15s   %-15s  %-15s  %s",
                                kDets[d].Data(), kPlanes[p].Data(), peak_summary(c_ch[d][p]).Data(),
                                peak_summary(c_d5[d][p]).Data(), peak_summary(c_ex[d][p]).Data(),
                                peak_summary(c_pu[d][p], 2).Data()));
      y -= 0.0255;
    }
  }
  c->Print(path_pdf, "Title:summary");
  c->Print(path_pdf + "]");

  std::ifstream rendered(output, std::ios::binary);
  char header[5] = {};
  rendered.read(header, sizeof(header));
  if (rendered.gcount() != sizeof(header) || std::string(header, sizeof(header)) != "%PDF-") {
    std::cerr << "PDF output missing, empty or invalid: " << path_pdf << std::endl;
    return 1;
  }
  std::cout << "wrote " << path_pdf << std::endl;
  return 0;
}
