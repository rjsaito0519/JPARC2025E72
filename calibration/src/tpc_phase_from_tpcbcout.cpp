//_____________________________________________________________________________
/**
 * TPC の CoBo ごとの時計の位相のずれ（1 段のステップ）を決める。
 *
 * 入力: ResY（ヒット − 基準の y）vs CoBo の clock の 2D ヒスト
 *   --mode hit: TPCHit_ResY_vs_ClockTime_CoBo%d_RawClock（BcOut 基準）
 *   --mode trk: TPCTrk_ResY_vs_ClockTime_CoBo%d_RawClock（TPC トラック基準）
 *   RawClock は位相の補正を外した ResY なので、fit の結果はそのまま新しい補正になる。
 *
 * 手順（CoBo ごと）:
 *   1) clock ごとの ResY の中心を取り、Δclock = -ResY / v_drift [ns] にする
 *      （v_drift は TPCPRM の CoBo 平均 p1、無ければ 0.055 mm/ns）
 *   2) ステップ位置 t の初期値（params.h の tpc_phase_step_init、無ければ profile から推定）の
 *      ±kPhaseStepFitHalfWindowNs の点だけを使う
 *   3) c0 + A·Freq((x−t)/w) で基線・振幅・位置を同時に fit し、外れ点除去後も収束を要求する。
 *   fit の w は kPhaseFitStepWidthNs に固定、保存する w は kPhaseStoreWidthNs。
 *
 * 出力:
 *   - TpcPhase.root の TTree TpcPhase_CoboFallback に (A, t, w) と c0。
 *     run_tpc.py がこれを TPCPRM の kCobo 行（aty=3）に書く。analyzer が使うのはこの行だけで、
 *     PhaseShift(clk) = clk + A·Freq((clk−t)/w)。
 *   - QA 用（tpc_phase_plot が読む）: TpcPhase_Cobo%d（補正曲線の TGraph）、
 *     TpcPhase_Fit_Cobo%d、TpcPhase_FitRaw_Cobo%d、TpcPhase_Profile_Cobo%d、
 *     TpcPhase_ProfileFitUsed_Cobo%d
 *   - --ofs-update: c0 を CoBo 一律の時間オフセットとして TPCPRM の aty=2 p0 に入れる（δp0 = −c0、
 *     中心の枠は p0=0, p1=0.055 にそろえる）
 *
 * Usage:
 *   tpc_phase_from_tpcbcout <input.root> <TpcPhase.root> [--mode hit|trk] [--rebin N] [--ofs-update] [--run N]
 *
 *   --rebin N    : clock 軸を N ビンまとめ、各ビンで gaus+pol0 を当てて profile を作る
 *                  （N=1 は重み付き平均の profile のあと、fit 窓の点だけ gaus+pol0 で当て直す）
 *   --run N      : TPCPRM と params.h を引く run 番号（省略時は tpc/run_number の先頭、無ければファイル名）
 */
//_____________________________________________________________________________

#include <TFile.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH2D.h>
#include <TH1D.h>
#include <TKey.h>
#include <TMath.h>
#include <TString.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TCanvas.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TLegend.h>
#include <TPaveText.h>

#include "params.h"
#include "paths.h"
#include "TPCPadHelper.hh"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include <numeric>

namespace fs = std::filesystem;

//_____________________________________________________________________________
// HistTools.cc / DetectorID.hh と合わせる
static const Int_t NumOfSegCOBO = 8;

// フィットに使う profile 点の窓: t0 ± この半幅 [ns]（データ端でクリップ）
static const Double_t kPhaseStepFitHalfWindowNs = 20.0;
// c0/A 初期値: fit 窓の左右それぞれこの幅 [ns] でガウス fit
static const Double_t kPhaseSideGaussHalfWindowNs = 10.0;
// TF1 / TpcPhase_Cobo TGraph の定義域 [ns]
static const Double_t kPhaseGraphHalfRangeNs = 60.0;
// ステップ振幅 A・ベースライン c0 のパラメータ上限 [ns]
static const Double_t kPhaseAmpMaxNs = 400.0;
// 各 clock ビンの Y 射影に対する Gauss 窓の半幅の下限（±40 ns を ResY に換算）[mm]
static const Double_t kPhaseSliceGaussHalfWidthNsEquiv = 40.0;
// fit 用ステップ幅（固定）[ns]
static const Double_t kPhaseFitStepWidthNs = 0.1;
// 保存・補正・描画用 TGraph / Fallback p2 / Fit TF1 にはこれ（2 桁細い急段差）を書く。
static const Double_t kPhaseStoreWidthNs = 0.001;
// 外れ点の除去: 1 回目の fit からの残差が中央値 ± この数 × 1.4826 × MAD を超えた profile 点を外す
static const Double_t kPhaseClipNSigma = 5.0;

// TPCParamMan / tpc_phase_plot が期待するオブジェクト名
static const char* PHASE_NAME_FMT = "TpcPhase_Cobo%d";
static const char* FIT_NAME_FMT = "TpcPhase_Fit_Cobo%d";
static const char* FIT_RAW_NAME_FMT = "TpcPhase_FitRaw_Cobo%d";

// 入力ヒストの名前（--mode ごとに 1 つ）
static const std::vector<std::string> HIST_FMTS_HIT = {
  "TPCHit_ResY_vs_ClockTime_CoBo%d_RawClock",
};
static const std::vector<std::string> HIST_FMTS_TRK = {
  "TPCTrk_ResY_vs_ClockTime_CoBo%d_RawClock",
};

// ResY [mm] -> Δclock [ns] の変換で使う drift velocity [mm/ns]
static const Double_t DEFAULT_VDRIFT = 0.055;

// TGraph の点数（TF1 を細かく Eval する）
static const Int_t DEFAULT_GRAPH_POINTS = 10000;

// Profile で使う 1 ビンあたりの最小エントリ数
static const Int_t kPhaseProfileMinEntries = 5;

// PhaseShift / TPCPRM kCobo 用: 常に (A,t,w) を取り出す。
static Bool_t ExtractPhaseShiftAtw(const TF1* f, Double_t& A, Double_t& t, Double_t& w)
{
  if (!f || f->GetNpar() != 3) return kFALSE;
  A = f->GetParameter(0);
  t = f->GetParameter(1);
  w = f->GetParameter(2);
  return std::isfinite(A) && std::isfinite(t) && std::isfinite(w) && (w > 0.0);
}

struct TpcParamEntry {
  Int_t layer = 0;
  Int_t row = 0;
  Int_t aty = 0;
  std::vector<Double_t> p;
  TString raw_line;
  Bool_t is_comment = kTRUE;
};

// TPCPRM から CoBo ごとの mean(p1) を読む（aty=2、センターフレーム除外）。
// 成功した CoBo だけ map に入れる。ファイルが無い等は kFALSE。
static Bool_t LoadCoboMeanVdrift(Int_t run_number,
                                 std::map<Int_t, Double_t>& mean_v_by_cobo)
{
  mean_v_by_cobo.clear();
  if (run_number < 0) return kFALSE;

  TString base_dir = ANALYZER_DIR + "/param/TPCPRM";
  TString e72_dir = base_dir + "/e72";
  TString run_param_path = Form("%s/TPCParam_e72_run%05d", e72_dir.Data(), run_number);
  TString base_param_path = Form("%s/TPCParam_example", base_dir.Data());
  TString input_param_path = run_param_path;
  if (!fs::exists(input_param_path.Data())) {
    if (!fs::exists(base_param_path.Data())) return kFALSE;
    input_param_path = base_param_path;
  }

  std::ifstream ifs(input_param_path.Data());
  if (!ifs.is_open()) return kFALSE;

  std::map<Int_t, Double_t> sum_v;
  std::map<Int_t, Int_t> n_v;
  std::string line;
  bool in_tpcphase_stamp_block = false;
  while (std::getline(ifs, line)) {
    if (line.find("# --- begin TPCPHASE pointer") != std::string::npos) {
      in_tpcphase_stamp_block = true;
      continue;
    }
    if (in_tpcphase_stamp_block) {
      if (line.find("# --- end TPCPHASE pointer ---") != std::string::npos)
        in_tpcphase_stamp_block = false;
      continue;
    }
    std::string trimmed = line;
    size_t first = trimmed.find_first_not_of(" \t");
    if (first == std::string::npos) continue;
    trimmed.erase(0, first);
    if (trimmed.empty() || trimmed[0] == '#') continue;
    std::stringstream ss(trimmed);
    Int_t layer = 0, row = 0, aty = 0;
    if (!(ss >> layer >> row >> aty)) continue;
    if (aty != 2) continue;
    Double_t p0 = 0.0, p1 = 0.0;
    if (!(ss >> p0 >> p1)) continue;
    if (!std::isfinite(p1) || !(p1 > 0.0)) continue;
    if (tpc::IsPadOnCenterFrame(layer, row)) continue;
    const Int_t cobo = tpc::GetCoBoId(layer, row);
    if (cobo < 0 || cobo >= NumOfSegCOBO) continue;
    sum_v[cobo] += p1;
    n_v[cobo] += 1;
  }
  ifs.close();

  for (const auto& kv : n_v) {
    if (kv.second <= 0) continue;
    mean_v_by_cobo[kv.first] = sum_v[kv.first] / static_cast<Double_t>(kv.second);
  }
  std::cout << "[vdrift] Loaded CoBo-mean p1 from " << input_param_path
            << " (center-frame excluded)\n";
  for (Int_t c = 0; c < NumOfSegCOBO; ++c) {
    auto it = mean_v_by_cobo.find(c);
    if (it != mean_v_by_cobo.end())
      std::cout << "  CoBo " << c << ": <vdrift>=" << it->second << " mm/ns (n="
                << n_v[c] << ")\n";
    else
      std::cout << "  CoBo " << c << ": no pads -> fallback later\n";
  }
  return !mean_v_by_cobo.empty();
}

// c0[ns] → CoBo 一律 δp0=-c0（aty=2）。center frame は p0=0,p1=0.055 に正規化。
static Bool_t ApplyCoboOfsUpdate(Int_t run_number,
                                 const std::map<Int_t, Double_t>& c0_by_cobo)
{
  if (run_number < 0 || c0_by_cobo.empty()) return kFALSE;

  TString base_dir = ANALYZER_DIR + "/param/TPCPRM";
  TString e72_dir = base_dir + "/e72";
  TString run_param_path = Form("%s/TPCParam_e72_run%05d", e72_dir.Data(), run_number);
  TString base_param_path = Form("%s/TPCParam_example", base_dir.Data());
  TString input_param_path = run_param_path;
  if (!fs::exists(input_param_path.Data())) {
    input_param_path = base_param_path;
    std::cout << "[ofs-update] Input param not in e72, using base: " << base_param_path << std::endl;
  } else {
    std::cout << "[ofs-update] Using param: " << input_param_path << std::endl;
  }

  std::ifstream ifs(input_param_path.Data());
  if (!ifs.is_open()) {
    std::cerr << "[ofs-update] Error: cannot open " << input_param_path << std::endl;
    return kFALSE;
  }

  std::vector<TpcParamEntry> entries;
  std::string line;
  bool in_tpcphase_stamp_block = false;
  while (std::getline(ifs, line)) {
    if (line.find("# --- begin TPCPHASE pointer") != std::string::npos) {
      in_tpcphase_stamp_block = true;
      continue;
    }
    if (in_tpcphase_stamp_block) {
      if (line.find("# --- end TPCPHASE pointer ---") != std::string::npos)
        in_tpcphase_stamp_block = false;
      continue;
    }
    TpcParamEntry entry;
    entry.raw_line = line;
    std::string trimmed = line;
    size_t first = trimmed.find_first_not_of(" \t");
    if (first == std::string::npos) {
      entry.is_comment = kTRUE;
    } else {
      trimmed.erase(0, first);
      if (trimmed[0] == '#') {
        entry.is_comment = kTRUE;
      } else {
        std::stringstream ss(trimmed);
        if (!(ss >> entry.layer >> entry.row >> entry.aty)) {
          entry.is_comment = kTRUE;
        } else {
          entry.is_comment = kFALSE;
          Double_t val;
          while (ss >> val) entry.p.push_back(val);
        }
      }
    }
    entries.push_back(entry);
  }
  ifs.close();

  Int_t n_updated = 0;
  Int_t n_frame_normalized = 0;
  for (auto& e : entries) {
    if (e.is_comment || e.aty != 2 || e.p.empty()) continue;
    // X字センターフレーム: 校正せず p0=0, p1=0.055 に正規化
    if (tpc::IsPadOnCenterFrame(e.layer, e.row)) {
      e.p[0] = 0.0;
      if (e.p.size() >= 2) e.p[1] = 0.055;
      else e.p.push_back(0.055);
      ++n_frame_normalized;
      continue;
    }
    const Int_t cobo = tpc::GetCoBoId(e.layer, e.row);
    auto it = c0_by_cobo.find(cobo);
    if (it == c0_by_cobo.end()) continue;
    const Double_t c0 = it->second;
    if (!std::isfinite(c0) || std::fabs(c0) < 1e-12) continue;
    e.p[0] += -c0;  // δp0 = -c0; ResY≈-c0*v → δp0=ResY/v
    ++n_updated;
  }

  if (!fs::exists(e72_dir.Data())) fs::create_directories(e72_dir.Data());
  if (fs::exists(run_param_path.Data())) {
    fs::copy(run_param_path.Data(), (run_param_path + ".bak").Data(),
             fs::copy_options::overwrite_existing);
  }
  std::ofstream ofs(run_param_path.Data());
  if (!ofs.is_open()) {
    std::cerr << "[ofs-update] Error: cannot write " << run_param_path << std::endl;
    return kFALSE;
  }
  for (const auto& entry : entries) {
    if (entry.is_comment) {
      ofs << entry.raw_line.Data() << "\n";
    } else {
      ofs << entry.layer << "\t" << entry.row << "\t" << entry.aty;
      for (size_t i = 0; i < entry.p.size(); ++i)
        ofs << "\t" << std::fixed << std::setprecision(8) << entry.p[i];
      ofs << "\n";
    }
  }
  ofs.close();
  std::cout << "[ofs-update] Updated " << n_updated << " pads (aty=2 p0), "
            << "center-frame normalized: " << n_frame_normalized
            << ", saved " << run_param_path << std::endl;
  for (const auto& kv : c0_by_cobo) {
    std::cout << "  CoBo " << kv.first << ": c0=" << kv.second
              << " ns -> δp0=" << -kv.second << " ns\n";
  }
  return kTRUE;
}

// 1 段 + 定数項: c0 + A*Freq((x-t)/w)  （decode 用に c0 は保存しない）
static Double_t OneStepWithBaseFunc(Double_t* x, Double_t* p)
{
  const Double_t w = std::max(p[3], 1e-6);
  return p[0] + p[1] * TMath::Freq((x[0] - p[2]) / w);
}

// decode / TPCPRM 互換: A*Freq((x-t)/w)
static Double_t LegacyOneStepFunc(Double_t* x, Double_t* p)
{
  const Double_t w = std::max(p[2], 1e-6);
  return p[0] * TMath::Freq((x[0] - p[1]) / w);
}

// 保存用 TGraph の X サンプル: 全域均等 + ステップ近傍を密に（store w が細いため）
static void FillPhaseGraphXSamples(Double_t xlo, Double_t xhi, Int_t n_uniform,
                                   Double_t t_step, Double_t w_store,
                                   std::vector<Double_t>& xs)
{
  xs.clear();
  if (!(xhi > xlo) || n_uniform < 2) return;
  xs.reserve((size_t)n_uniform + 600);
  for (Int_t i = 0; i < n_uniform; ++i)
    xs.push_back(xlo + (xhi - xlo) * (Double_t)i / (Double_t)(n_uniform - 1));

  const Double_t half = std::max(100.0 * std::max(w_store, 1e-6), 0.10);
  const Double_t dlo = std::max(xlo, t_step - half);
  const Double_t dhi = std::min(xhi, t_step + half);
  const Int_t n_dense = 801;
  if (dhi > dlo) {
    for (Int_t i = 0; i < n_dense; ++i)
      xs.push_back(dlo + (dhi - dlo) * (Double_t)i / (Double_t)(n_dense - 1));
  }
  std::sort(xs.begin(), xs.end());
  std::vector<Double_t> uniq;
  uniq.reserve(xs.size());
  for (Double_t x : xs) {
    if (uniq.empty() || std::fabs(x - uniq.back()) > 1e-12)
      uniq.push_back(x);
  }
  xs.swap(uniq);
}

// ステップ初期値推定用
struct StepGuess {
  Double_t c_left;   // 左プラトー Δclock [ns]
  Double_t c_right;  // 右プラトー Δclock [ns]
  Double_t t0;       // ステップ位置 [ns]
  Bool_t fix_t0;     // true なら fit で t を固定
};

// 前方宣言: ResY[mm] -> Δclock[ns] 変換
static Double_t ResYToDeltaClock(Double_t mean_resy_mm, Double_t vdrift_mm_ns);

// Y 射影 (ProjectionY) からステップの位置と高さを推定
static StepGuess
EstimateStepFromProjectionY(const TH2D* h, Double_t vdrift)
{
  StepGuess g{0.0, 0.0, 0.0, kFALSE};
  if (!h || vdrift <= 0.0) return g;

  // X 全体をいくつかのセグメントに分け、それぞれで Y 射影をとって
  // 「低いプラトー」「高いプラトー」の代表値と、その切り替わり位置を探す。
  const Double_t x_min = h->GetXaxis()->GetXmin();
  const Double_t x_max = h->GetXaxis()->GetXmax();
  const Double_t xrange = x_max - x_min;
  if (xrange <= 0.0) return g;

  // X を等間隔セグメントに分割して、それぞれで「ピーク付近のみ」を使って Y の代表値を取る
  const Int_t n_seg = 10;                 // X 分割数（あまり細かくしない）
  const Int_t min_entries_seg = 50;       // 1 セグメントあたり必要な最小エントリ数

  std::vector<Double_t> seg_x_center;
  std::vector<Double_t> seg_dclk;         // 各セグメントの Δclock 代表値

  for (Int_t i = 0; i < n_seg; ++i) {
    const Double_t x1 = x_min + xrange * (double)i / n_seg;
    const Double_t x2 = x_min + xrange * (double)(i + 1) / n_seg;

    const Int_t bin1 = h->GetXaxis()->FindFixBin(x1);
    const Int_t bin2 = h->GetXaxis()->FindFixBin(x2);
    if (bin2 < bin1) continue;

    TString proj_name = Form("tpc_phase_segY_%d", i);
    TH1D* py = h->ProjectionY(proj_name, bin1, bin2);
    if (!py) continue;

    const Double_t entries = py->GetEntries();
    if (entries < min_entries_seg) {
      delete py;
      continue;
    }

    // Y 軸ヒストから「最大ビンの 1/5 以上」のビンだけで重み付き平均をとり、
    // プラトーの中心に近い値を代表値とする（上下クラスタの中間を避ける狙い）
    const Int_t ny = py->GetNbinsX();
    Double_t max_bin_content = 0.0;
    for (Int_t iy = 1; iy <= ny; ++iy) {
      const Double_t w = py->GetBinContent(iy);
      if (w > max_bin_content) max_bin_content = w;
    }
    const Double_t threshold = max_bin_content / 5.0;

    Double_t sum = 0.0;
    Double_t sumw = 0.0;
    for (Int_t iy = 1; iy <= ny; ++iy) {
      const Double_t yc = py->GetXaxis()->GetBinCenter(iy);
      const Double_t w  = py->GetBinContent(iy);
      if (w >= threshold) {
        sum  += w * yc;
        sumw += w;
      }
    }

    if (sumw > 0.0) {
      const Double_t mean_y = sum / sumw;
      const Double_t dclk   = ResYToDeltaClock(mean_y, vdrift);
      const Double_t xc     = 0.5 * (x1 + x2);
      seg_x_center.push_back(xc);
      seg_dclk.push_back(dclk);
    }

    delete py;
  }

  if (seg_x_center.size() < 2) {
    // セグメントが十分に取れなかった場合は何もせず 0 のまま返す
    return g;
  }

  // Δclock のレンジが小さすぎる場合もステップがないとみなす
  Double_t dmin = *std::min_element(seg_dclk.begin(), seg_dclk.end());
  Double_t dmax = *std::max_element(seg_dclk.begin(), seg_dclk.end());
  if (dmax - dmin < 1.0) { // 1ns 未満の変化ならステップ無しとみなす
    return g;
  }

  // 2 プラトーへのざっくりな分類: 中間値で左右クラスタを分ける
  const Double_t dmid = 0.5 * (dmin + dmax);
  std::vector<int> label(seg_dclk.size(), 0);
  for (size_t i = 0; i < seg_dclk.size(); ++i) {
    label[i] = (seg_dclk[i] > dmid) ? 1 : 0;
  }

  // ラベルが切り替わる位置（候補が複数ある場合は Δ の差が最も大きいところ）を探す
  Double_t best_x_mid = 0.0;
  Double_t best_jump  = 0.0;
  for (size_t i = 0; i + 1 < seg_x_center.size(); ++i) {
    if (label[i] == label[i + 1]) continue;
    const Double_t jump = std::fabs(seg_dclk[i + 1] - seg_dclk[i]);
    if (jump > best_jump) {
      best_jump  = jump;
      best_x_mid = 0.5 * (seg_x_center[i] + seg_x_center[i + 1]);
    }
  }

  if (best_jump <= 0.0) {
    // ラベル変化が見つからなければ素直に中点を使う
    best_x_mid = 0.5 * (x_min + x_max);
  }

  // 左右プラトー値を、境界より左／右にあるセグメントから平均して求める
  Double_t sum_left  = 0.0;
  Double_t sum_right = 0.0;
  Int_t    n_left    = 0;
  Int_t    n_right   = 0;
  for (size_t i = 0; i < seg_x_center.size(); ++i) {
    if (seg_x_center[i] <= best_x_mid) {
      sum_left += seg_dclk[i];
      ++n_left;
    } else {
      sum_right += seg_dclk[i];
      ++n_right;
    }
  }

  if (n_left > 0 && n_right > 0) {
    g.c_left  = sum_left  / n_left;
    g.c_right = sum_right / n_right;
  } else {
    // どちらか一方しか取れなかった場合は全体平均で埋めておく
    const Double_t dmean = 0.5 * (dmin + dmax);
    g.c_left  = dmean;
    g.c_right = dmean;
  }

  // ステップ位置の初期値: 物理的レンジ ±35ns 内にクリップ
  g.t0 = std::clamp(best_x_mid, -35.0, 35.0);

  return g;
}

//_____________________________________________________________________________
// 初期位置だけは上下 5% の極端な値を抑え、左右の定数モデルの
// 残差平方和を最小にする分割を探す。fit 自体には元の測定点を渡す。
static bool EstimateStepPositionFromProfile(const std::vector<double>& x,
                                            const std::vector<double>& y, double& t)
{
  const size_t n = x.size();
  const size_t side = std::max<size_t>(3, n / 20);
  if (n < 2 * side || y.size() != n) return false;
  for (size_t i = 0; i < n; ++i)
    if (!std::isfinite(x[i]) || !std::isfinite(y[i]) || (i && x[i] <= x[i-1])) return false;

  auto sorted = y;
  std::sort(sorted.begin(), sorted.end());
  const double low = sorted[n / 20], high = sorted[n - 1 - n / 20];
  if (low >= high) return false;
  std::vector<double> sum(n + 1, 0.);
  for (size_t i = 0; i < n; ++i)
    sum[i+1] = sum[i] + std::clamp(y[i], low, high);

  double best = 0.;
  for (size_t i = side; i <= n - side; ++i) {
    const double diff = sum[i] / i - (sum[n] - sum[i]) / (n - i);
    const double gain = diff * diff * i * (n - i) / n;
    if (gain > best) {
      best = gain;
      t = (x[i-1] + x[i]) / 2.;
    }
  }
  return best > 0.;
}

// 左右に実測点を残す。全域の描画範囲をフィット範囲に使わない。
static TF1* FitPhaseStep(const std::vector<double>& x, const std::vector<double>& y,
                         const std::vector<double>& err, const StepGuess& guess,
                         double amp, TF1*& raw, double& c0)
{
  raw = nullptr;
  c0 = 0.;
  const size_t n = x.size();
  if (n < 6 || n != y.size() || n != err.size()) return nullptr;
  const size_t side = std::max<size_t>(3, n / 20);
  const double lo = std::max(-kPhaseGraphHalfRangeNs, x[side-1]);
  const double hi = std::min(kPhaseGraphHalfRangeNs, x[n-side]);
  if (!(lo < guess.t0 && guess.t0 < hi)) {
    std::cerr << "    Rejected step without data on both sides: t=" << guess.t0 << "\n";
    return nullptr;
  }

  TF1 model("step_one_base", OneStepWithBaseFunc, x.front(), x.back(), 4);
  model.SetParNames("c0", "A", "t", "w");
  model.SetParameters(guess.c_left, amp, guess.t0, kPhaseFitStepWidthNs);
  model.SetParLimits(0, -kPhaseAmpMaxNs, kPhaseAmpMaxNs);
  model.SetParLimits(1, -kPhaseAmpMaxNs, kPhaseAmpMaxNs);
  if (guess.fix_t0) model.FixParameter(2, guess.t0);
  else model.SetParLimits(2, lo, hi);
  model.FixParameter(3, kPhaseFitStepWidthNs);

  TGraphErrors graph(n, x.data(), y.data(), nullptr, err.data());
  const TFitResultPtr result = graph.Fit(&model, "QRN0S");
  const double base = model.GetParameter(0);
  const double a = model.GetParameter(1);
  const double t = model.GetParameter(2);
  constexpr double tol = 1.e-4; // ns
  if (int(result) != 0 || !result.Get() || !result->IsValid() || result->Ndf() <= 0 ||
      !std::isfinite(result->Chi2()) || !(lo + tol < t && t < hi - tol) ||
      !(std::abs(base) < kPhaseAmpMaxNs - tol && std::abs(a) < kPhaseAmpMaxNs - tol)) {
    std::cerr << "    Rejected phase fit: status=" << int(result) << " t=" << t
              << " A=" << a << " c0=" << base << "\n";
    return nullptr;
  }
  std::cout << "    Baseline fit (converged): c0=" << base << " A=" << a
            << " t=" << t << " chi2/ndf=" << result->Chi2()/result->Ndf() << "\n";
  c0 = base;
  raw = static_cast<TF1*>(model.Clone("step_one_base_raw"));
  auto* folded = new TF1("step_sum", LegacyOneStepFunc,
                         -kPhaseGraphHalfRangeNs, kPhaseGraphHalfRangeNs, 3);
  folded->SetParNames("A", "t", "w");
  folded->SetParameters(a, t, kPhaseFitStepWidthNs);
  return folded;
}

//_____________________________________________________________________________
static TH2D* GetHist(TFile* f, const TString& hname)
{
  const TString paths[] = { hname, TString("hist/") + hname };
  for (const TString& path : paths) {
    TObject* obj = f->Get(path.Data());
    if (obj) {
      TH2D* h = dynamic_cast<TH2D*>(obj);
      if (h) return h;
    }
  }
  return nullptr;
}

//_____________________________________________________________________________
// ProfileX: 各 x ビンで Y の加重平均を計算。mean_y に加え err_y に誤差（加重 RMS/sqrt(N)）を返す
static void ProfileX(const TH2D* h, std::vector<Double_t>& x_center,
                    std::vector<Double_t>& mean_y, std::vector<Double_t>& err_y,
                    Int_t min_entries = 5)
{
  x_center.clear();
  mean_y.clear();
  err_y.clear();
  Int_t nxbins = h->GetNbinsX();
  Int_t nybins = h->GetNbinsY();
  
  for (Int_t ix = 1; ix <= nxbins; ++ix) {
    Double_t xc = h->GetXaxis()->GetBinCenter(ix);
    
    // まず各Yビンのエントリを調べて、最大値を見つける
    Double_t max_bin_content = 0.0;
    for (Int_t iy = 1; iy <= nybins; ++iy) {
      Double_t w = h->GetBinContent(ix, iy);
      if (w > max_bin_content) max_bin_content = w;
    }
    
    // 閾値: 最大エントリの1/5以下は除外
    Double_t threshold = max_bin_content / 5.0;
    
    // 閾値以上のビンのみで加重平均を計算
    Double_t sum = 0.0;
    Double_t sumw = 0.0;
    for (Int_t iy = 1; iy <= nybins; ++iy) {
      Double_t yc = h->GetYaxis()->GetBinCenter(iy);
      Double_t w = h->GetBinContent(ix, iy);
      if (w >= threshold) {  // 閾値以上のみ
        sum += w * yc;
        sumw += w;
      }
    }
    
    if (sumw < min_entries) continue;  // 統計が少ないビンはスキップ
    
    Double_t mean = sum / sumw;
    
    // RMS計算も閾値以上のビンのみ
    Double_t sum_sq = 0.0;
    for (Int_t iy = 1; iy <= nybins; ++iy) {
      Double_t yc = h->GetYaxis()->GetBinCenter(iy);
      Double_t w = h->GetBinContent(ix, iy);
      if (w >= threshold) {
        sum_sq += w * (yc - mean) * (yc - mean);
      }
    }
    
    Double_t rms = (sum_sq > 0 && sumw > 1) ? TMath::Sqrt(sum_sq / sumw) : 0.0;
    Double_t err = (sumw > 0) ? rms / TMath::Sqrt(sumw) : 0.0;
    if (err <= 0.0) err = 1e-6;  // ゼロ誤差はフィットで問題になるので最小値を与える
    
    x_center.push_back(xc);
    mean_y.push_back(mean);
    err_y.push_back(err);
  }
}

//_____________________________________________________________________________
static Double_t ResYToDeltaClock(Double_t mean_resy_mm, Double_t vdrift_mm_ns)
{
  return -mean_resy_mm / vdrift_mm_ns;
}

//_____________________________________________________________________________
// 2D ヒストの clock 軸（X）だけ rebin。ngroup<=1 なら h をそのまま返す。
static TH2D* RebinHist2DX(TH2D* h, Int_t ngroup, const char* newname)
{
  if (!h || ngroup <= 1)
    return h;
  TH2D* h2 = (TH2D*)h->RebinX(ngroup, newname);
  if (!h2)
    return h;
  delete h;
  return h2;
}

static TH1D* RebinnedProjectionForGaussFit(TH1D* py, Int_t cobo, Int_t k, Bool_t* out_rebinned);

//_____________________________________________________________________________
// Y 射影 1 スライスに gaus+pol0 を当て、mean ResY [mm] と誤差を返す
static Bool_t FitSliceGaussMean(TH1D* py, Int_t cobo, Int_t slice_idx, Double_t vdrift,
                                Double_t& mean_resy, Double_t& mean_err)
{
  mean_resy = 0.0;
  mean_err = 0.0;
  if (!py || py->GetEntries() <= 0.0 || vdrift <= 0.0)
    return kFALSE;

  const Double_t gaussian_fit_nsigma = 2.0;
  const Double_t min_step_gauss_sigma = 0.01;
  const Double_t kMinPeakRatioGauss = 1.05;
  const Double_t kMinPeakRatioGaussRebinned = 1.08;

  Bool_t used_rebin = kFALSE;
  TH1D* py_fit = RebinnedProjectionForGaussFit(py, cobo, slice_idx, &used_rebin);
  const Double_t peak_ratio_cut =
      used_rebin ? kMinPeakRatioGaussRebinned : kMinPeakRatioGauss;

  const Double_t max_content = py_fit->GetMaximum();
  const Double_t mean_content_bins =
      (py_fit->GetNbinsX() > 0) ? (py_fit->Integral() / py_fit->GetNbinsX()) : 0.0;
  if (mean_content_bins <= 0.0 || max_content < mean_content_bins * peak_ratio_cut) {
    if (used_rebin)
      delete py_fit;
    return kFALSE;
  }

  const Int_t max_bin = py_fit->GetMaximumBin();
  const Double_t peak_resy = py_fit->GetBinCenter(max_bin);
  Double_t rms_resy = py_fit->GetRMS();
  if (rms_resy < 0.1) rms_resy = 0.5;
  if (rms_resy > 5.0) rms_resy = 2.5;
  if (used_rebin)
    rms_resy = TMath::Max(rms_resy, 0.25);

  const Double_t half_resy_mm =
      TMath::Max(gaussian_fit_nsigma * rms_resy, kPhaseSliceGaussHalfWidthNsEquiv * vdrift);
  const Double_t fit_min_resy = peak_resy - half_resy_mm;
  const Double_t fit_max_resy = peak_resy + half_resy_mm;
  if (!(fit_min_resy < fit_max_resy)) {
    if (used_rebin)
      delete py_fit;
    return kFALSE;
  }

  TF1 sliceFit(Form("tpc_phase_sliceFit_c%d_%d", cobo, slice_idx),
               "gaus(0)+pol0(3)", fit_min_resy, fit_max_resy);
  sliceFit.SetParameters(max_content, peak_resy,
                         std::max(rms_resy * 0.5, min_step_gauss_sigma), 0.0);
  sliceFit.SetParNames("Constant", "Mean", "Sigma", "Background");
  sliceFit.SetParLimits(2, min_step_gauss_sigma, 20.0);

  // N0: 描画・結果ヒスト格納なし（ビン数×CoBo で MakeDefCanvas 多発を防ぐ）
  const Int_t fit_status = py_fit->Fit(&sliceFit, "QN0");
  Bool_t ok = kFALSE;
  if (fit_status == 0) {
    mean_resy = sliceFit.GetParameter(1);
    mean_err = sliceFit.GetParError(1);
    if (used_rebin && mean_err > 0.0)
      mean_err *= 1.15;
    ok = std::isfinite(mean_resy) && std::isfinite(mean_err) && mean_err > 0.0;
  }
  if (used_rebin)
    delete py_fit;
  return ok;
}

// fit 窓の左右 side_ns [ns] をまとめて Y 射影し、gaus+pol0 の中心を Δclock で返す
static Bool_t FitRegionGaussDclk(const TH2D* h, Double_t xlo, Double_t xhi,
                                 Int_t cobo, Int_t region_tag, Double_t vdrift,
                                 Double_t& dclk_center)
{
  dclk_center = 0.0;
  if (!h || !(xhi > xlo) || vdrift <= 0.0) return kFALSE;
  const Int_t bx1 = h->GetXaxis()->FindFixBin(xlo);
  const Int_t bx2 = h->GetXaxis()->FindFixBin(xhi);
  if (bx1 <= 0 || bx2 <= 0) return kFALSE;
  Int_t bin1 = bx1, bin2 = bx2;
  if (bin2 < bin1) std::swap(bin1, bin2);
  TH1D* py = h->ProjectionY(Form("tpc_phase_sideY_c%d_%d", cobo, region_tag),
                            bin1, bin2);
  if (!py) return kFALSE;
  Double_t mean_resy = 0.0, mean_err = 0.0;
  const Bool_t ok = FitSliceGaussMean(py, cobo, region_tag, vdrift, mean_resy, mean_err);
  if (ok) dclk_center = ResYToDeltaClock(mean_resy, vdrift);
  delete py;
  return ok;
}

// fit 窓 [fit_xmin, fit_xmax] の左・右 side_ns それぞれでガウス fit → c0, A 初期値
static Bool_t EstimatePlateauFromFitWindowSides(const TH2D* h,
                                                Double_t fit_xmin, Double_t fit_xmax,
                                                Double_t side_ns, Int_t cobo,
                                                Double_t vdrift,
                                                Double_t& c0_init, Double_t& amp_init)
{
  c0_init = 0.0;
  amp_init = 0.0;
  if (!h || !(fit_xmax > fit_xmin) || side_ns <= 0.0) return kFALSE;
  const Double_t span = fit_xmax - fit_xmin;
  const Double_t side = std::min(side_ns, 0.5 * span);
  const Double_t x_left_hi = fit_xmin + side;
  const Double_t x_right_lo = fit_xmax - side;
  if (!(x_left_hi > fit_xmin) || !(fit_xmax > x_right_lo)) return kFALSE;

  Double_t c_left = 0.0, c_right = 0.0;
  if (!FitRegionGaussDclk(h, fit_xmin, x_left_hi, cobo, 1000, vdrift, c_left))
    return kFALSE;
  if (!FitRegionGaussDclk(h, x_right_lo, fit_xmax, cobo, 1001, vdrift, c_right))
    return kFALSE;
  c0_init = c_left;
  amp_init = c_right - c_left;
  return (std::isfinite(c0_init) && std::isfinite(amp_init) &&
          std::fabs(amp_init) > 0.5);
}

//_____________________________________________________________________________
// X rebin 後: 各 clock ビンで ProjectionY → gaus+pol0 により profile を構築
static void ProfileXGauss(const TH2D* h, std::vector<Double_t>& x_center,
                        std::vector<Double_t>& mean_y, std::vector<Double_t>& err_y,
                        Int_t cobo, Double_t vdrift, Int_t min_entries = 5)
{
  x_center.clear();
  mean_y.clear();
  err_y.clear();
  if (!h || vdrift <= 0.0)
    return;

  const Int_t nxbins = h->GetNbinsX();
  for (Int_t ix = 1; ix <= nxbins; ++ix) {
    const Double_t xc = h->GetXaxis()->GetBinCenter(ix);
    TH1D* py = h->ProjectionY(Form("tpc_phase_profy_c%d_%d", cobo, ix), ix, ix);
    if (!py)
      continue;
    if (py->GetEntries() < min_entries) {
      delete py;
      continue;
    }
    Double_t mean_resy = 0.0, mean_err = 0.0;
    if (FitSliceGaussMean(py, cobo, ix, vdrift, mean_resy, mean_err)) {
      x_center.push_back(xc);
      mean_y.push_back(mean_resy);
      err_y.push_back(mean_err);
    }
    delete py;
  }
}

//_____________________________________________________________________________
// スライス統計が少ないとき Y 軸をまとめてからガウスフィット（ビン統計のガタつき低減）
// 返り値: フィットに使うヒスト（rebin 無しなら py 本体）。*out_rebinned が true なら
//         呼び出し側は (rebinned を delete) と py の両方を解放すること。
static TH1D* RebinnedProjectionForGaussFit(TH1D* py, Int_t cobo, Int_t k, Bool_t* out_rebinned)
{
  *out_rebinned = kFALSE;
  if (!py || py->GetNbinsX() < 8)
    return py;
  const Double_t sum = py->Integral();
  const Int_t nbx = py->GetNbinsX();
  Int_t rb = 1;
  if (sum < 130.0 && nbx >= 16)
    rb = 2;
  if (sum < 60.0 && nbx >= 32)
    rb = 4;
  if (rb <= 1)
    return py;
  TH1D* h = (TH1D*)py->Rebin(rb, Form("tpc_phase_reb_c%d_%d", cobo, k));
  if (h && h->GetNbinsX() >= 4) {
    *out_rebinned = kTRUE;
    return h;
  }
  if (h)
    delete h;
  return py;
}

//_____________________________________________________________________________
// 移動平均で y をスムージング（in-place）。半窓幅 half_window（0 なら何もしない）
// err_y が非 null なら、移動平均後の誤差も更新（err_smoothed = sqrt(sum(err^2))/n）
static void SmoothMovingAverage(std::vector<Double_t>& y, Int_t half_window,
                                 std::vector<Double_t>* err_y = nullptr)
{
  if (half_window <= 0 || y.empty()) return;
  const Int_t n = (Int_t)y.size();
  std::vector<Double_t> out(n);
  std::vector<Double_t> out_err;
  if (err_y && err_y->size() == (size_t)n) out_err.resize(n);
  for (Int_t i = 0; i < n; ++i) {
    Int_t lo = std::max(0, i - half_window);
    Int_t hi = std::min(n - 1, i + half_window);
    Double_t sum = 0.0;
    Double_t sum_sq_err = 0.0;
    Int_t count = 0;
    for (Int_t j = lo; j <= hi; ++j) {
      sum += y[j];
      if (!out_err.empty()) sum_sq_err += (*err_y)[j] * (*err_y)[j];
      ++count;
    }
    out[i] = (count > 0) ? sum / count : y[i];
    if (!out_err.empty())
      out_err[i] = (count > 0) ? TMath::Sqrt(sum_sq_err) / count : (*err_y)[i];
  }
  y = std::move(out);
  if (!out_err.empty()) *err_y = std::move(out_err);
}

//_____________________________________________________________________________
int main(int argc, char* argv[])
{
  // Fit / Projection 時の一時キャンバス生成を抑止（結果は変えない）
  gROOT->SetBatch(kTRUE);

  auto print_usage = [&]() {
    std::cerr << "Usage: " << argv[0]
              << " <input.root> <TpcPhase.root> [--mode hit|trk] [--rebin N] [--ofs-update] [--run N]\n"
              << "\n"
              << "  --mode hit|trk  : TPCHit_ResY_vs_ClockTime_* or TPCTrk_ResY_vs_ClockTime_* (default: hit)\n"
              << "  --rebin N       : rebin 2D hist X (clock) by N; N>1 uses gaus profile per bin\n"
              << "  --ofs-update    : apply baseline c0 to CoBo-uniform time offset (δp0=-c0; skip center-frame X)\n"
              << "  --run N         : run number for TPCPRM path (default: from tpc/run_number or filename)\n";
  };

  std::string tpcbcout_path;
  std::string phase_path;
  const Int_t min_entries = kPhaseProfileMinEntries;
  const Int_t graph_points = DEFAULT_GRAPH_POINTS;
  const Double_t step_width_ns = kPhaseFitStepWidthNs;
  Bool_t ofs_update = kFALSE;
  Int_t run_number = -1;
  Int_t rebin_x = 1;
  std::string mode = "hit";

  std::vector<std::string> positionals;
  for (Int_t i = 1; i < argc; ++i) {
    std::string a = argv[i];
    if (a == "--mode" && i + 1 < argc) {
      mode = argv[++i];
    } else if (a == "--ofs-update") {
      ofs_update = kTRUE;
    } else if (a == "--run" && i + 1 < argc) {
      run_number = std::atoi(argv[++i]);
    } else if (a == "--rebin" && i + 1 < argc) {
      rebin_x = std::atoi(argv[++i]);
      if (rebin_x < 1) rebin_x = 1;
    } else if (a.find("-") != 0) {
      positionals.push_back(a);
    } else {
      std::cerr << "Error: unknown or incomplete option: " << a << "\n";
      print_usage();
      return 1;
    }
  }
  if (positionals.size() != 2) {
    std::cerr << "Error: need <tpcbcout.root> <TpcPhase.root>\n";
    print_usage();
    return 1;
  }
  tpcbcout_path = positionals[0];
  phase_path = positionals[1];

  if (mode != "hit" && mode != "trk") {
    std::cerr << "Error: --mode must be hit or trk (got " << mode << ")\n";
    return 1;
  }
  const std::vector<std::string>& hist_fmts = (mode == "trk") ? HIST_FMTS_TRK : HIST_FMTS_HIT;

  // 入力ファイルを絶対パスに
  namespace fs = std::filesystem;
  tpcbcout_path = fs::absolute(tpcbcout_path).string();
  phase_path = fs::absolute(phase_path).string();

  // run 番号（連続した数字列）を tpcbcout ファイル名から抽出
  std::string run_id;
  {
    const std::string fname = fs::path(tpcbcout_path).filename().string();
    for (size_t i = 0; i < fname.size(); ++i) {
      if (std::isdigit(static_cast<unsigned char>(fname[i]))) {
        size_t j = i;
        while (j < fname.size() && std::isdigit(static_cast<unsigned char>(fname[j]))) {
          ++j;
        }
        run_id = fname.substr(i, j - i);
        break;
      }
    }
  }

  // 安全チェック: 出力ファイルが既存のDstファイルっぽい場合は警告
  if (fs::exists(phase_path)) {
    std::string phase_lower = phase_path;
    std::transform(phase_lower.begin(), phase_lower.end(), phase_lower.begin(), ::tolower);
    
    // "dst" を含み、かつ "phase" を含まない場合は危険
    if (phase_lower.find("dst") != std::string::npos && 
        phase_lower.find("phase") == std::string::npos) {
      std::cerr << "\n!!! WARNING !!!" << std::endl;
      std::cerr << "Output file looks like a Dst file (contains 'dst' but not 'phase'):" << std::endl;
      std::cerr << "  " << phase_path << std::endl;
      std::cerr << "This will OVERWRITE the existing file!" << std::endl;
      std::cerr << "Did you swap input/output arguments?" << std::endl;
      std::cerr << "\nCorrect usage:" << std::endl;
      std::cerr << "  " << argv[0] << " <input_tpcbcout.root> <output_TpcPhase.root>" << std::endl;
      std::cerr << "\nType 'yes' to continue anyway, or anything else to abort: " << std::flush;
      
      std::string response;
      std::getline(std::cin, response);
      if (response != "yes") {
        std::cerr << "Aborted." << std::endl;
        return 1;
      }
    }
  }

  // パラメータ表示
  std::cout << "========================================" << std::endl;
  std::cout << "TPC Phase Correction File Generator" << std::endl;
  std::cout << "========================================" << std::endl;
  std::cout << "Output file      : " << phase_path << std::endl;
  std::cout << "Input file       : " << tpcbcout_path << std::endl;
  std::cout << "Histogram mode   : " << mode << std::endl;
  std::cout << "Fit              : 1-step (joint baseline, amplitude and timing; fixed width)" << std::endl;
  std::cout << "Ofs update       : " << (ofs_update ? "ON (δp0=-c0, skip center-frame X)" : "OFF") << std::endl;
  std::cout << "Step width [ns]  : " << step_width_ns << " (fit fixed)"
            << "; store/draw w=" << kPhaseStoreWidthNs << " ns" << std::endl;
  std::cout << "Drift velocity   : CoBo-mean p1 from TPCPRM (fallback "
            << DEFAULT_VDRIFT << " mm/ns)\n";
  std::cout << "Min entries/bin  : " << min_entries << std::endl;
  std::cout << "X rebin factor   : " << rebin_x
            << (rebin_x > 1 ? " (gauss profile per bin)" : " (ProfileX + core gauss)") << std::endl;
  std::cout << "Graph points     : " << graph_points << std::endl;
  std::cout << "========================================" << std::endl;

  TFile* fin = TFile::Open(tpcbcout_path.c_str());
  if (!fin || fin->IsZombie()) {
    std::cerr << "Error: cannot open " << tpcbcout_path << std::endl;
    return 1;
  }
  if (run_number >= 0) {
    // params.h の tpc_phase_step_init のキー ("runNNNNN-cobo") も --run にそろえる
    run_id = TString::Format("%05d", run_number).Data();
  } else {
    // --run が無いとき: tpc ツリーの先頭イベントの run_number（無ければファイル名由来の run_id）
    TTree* tr = (TTree*)fin->Get("tpc");
    if (tr && tr->GetBranch("run_number")) {
      try {
        TTreeReader rd(tr);
        TTreeReaderValue<UInt_t> rv(rd, "run_number");
        if (rd.Next()) {
          run_id = TString::Format("%05u", *rv).Data();
          std::cout << "run_id for params.h (from tpc/run_number, first entry): " << run_id << std::endl;
        }
      } catch (...) {
      }
    }
  }

  if (run_number < 0 && !run_id.empty()) {
    try {
      run_number = std::stoi(run_id);
    } catch (...) {
      run_number = -1;
    }
  }

  // CoBo ごとの ResY→Δclock 換算用 vdrift
  std::vector<Double_t> cobo_vdrift(NumOfSegCOBO, DEFAULT_VDRIFT);
  {
    std::map<Int_t, Double_t> mean_v;
    if (run_number >= 0 && LoadCoboMeanVdrift(run_number, mean_v)) {
      for (Int_t c = 0; c < NumOfSegCOBO; ++c) {
        auto it = mean_v.find(c);
        cobo_vdrift[c] = (it != mean_v.end()) ? it->second : DEFAULT_VDRIFT;
      }
    } else {
      std::cout << "[vdrift] TPCPRM CoBo-mean unavailable; using "
                << DEFAULT_VDRIFT << " mm/ns for all CoBos\n";
      std::fill(cobo_vdrift.begin(), cobo_vdrift.end(), DEFAULT_VDRIFT);
    }
  }

  // 一時ファイルに出力（あとでリネーム）
  std::string tmp_path = phase_path + ".tmp";
  TFile* fout = TFile::Open(tmp_path.c_str(), "recreate");
  if (!fout || fout->IsZombie()) {
    std::cerr << "Error: cannot create " << tmp_path << std::endl;
    if (fin) { fin->Close(); delete fin; }
    return 1;
  }

  fout->cd();
  Int_t fb_cobo = 0;
  Int_t fb_nstep_fit = 0;
  Double_t fb_p0 = 0.0, fb_p1 = 0.0, fb_p2 = 1.0;
  Double_t fb_c0 = 0.0;
  Double_t fb_t0_init = 0.0, fb_amp_init = 0.0;
  Int_t fb_n_clipped = 0;
  TTree* t_cobo_fb = new TTree("TpcPhase_CoboFallback",
                                "TPCPRM kCobo fallback; p0,p1,p2=(A,t,w) for PhaseShift when nstep_fit==1");
  t_cobo_fb->Branch("cobo", &fb_cobo, "cobo/I");
  t_cobo_fb->Branch("nstep_fit", &fb_nstep_fit, "nstep_fit/I");
  t_cobo_fb->Branch("p0", &fb_p0, "p0/D");
  t_cobo_fb->Branch("p1", &fb_p1, "p1/D");
  t_cobo_fb->Branch("p2", &fb_p2, "p2/D");
  t_cobo_fb->Branch("c0", &fb_c0, "c0/D");
  t_cobo_fb->Branch("t0_init", &fb_t0_init, "t0_init/D");
  t_cobo_fb->Branch("amp_init", &fb_amp_init, "amp_init/D");
  t_cobo_fb->Branch("n_clipped", &fb_n_clipped, "n_clipped/I");

  Int_t n_created = 0;
  std::map<Int_t, Double_t> c0_by_cobo;

  //==========================================================================
  // run ごとの代表振幅 (Δclock) を Y 射影ベースで推定
  //==========================================================================
  Double_t run_amp_ref_ns = 0.0;
  std::vector<Double_t> amp_samples;
  std::vector<StepGuess> step_guesses(NumOfSegCOBO);
  std::vector<bool> has_guess(NumOfSegCOBO, false);
  std::vector<bool> has_manual_param(NumOfSegCOBO, false);  // params.h で手入力されたかどうか

  {
    for (Int_t cobo = 0; cobo < NumOfSegCOBO; ++cobo) {
      const Double_t v_c = cobo_vdrift[cobo];
      TH2D* raw = nullptr;
      for (const auto& fmt : hist_fmts) {
        TString s = Form(fmt.c_str(), cobo);
        raw = GetHist(fin, s);
        if (raw) break;
      }
      if (!raw) continue;
      TH2D* raw_guess = (TH2D*)raw->Clone(Form("tpc_phase_guess_c%d", cobo));
      if (rebin_x > 1) {
        raw_guess = RebinHist2DX(raw_guess, rebin_x,
                                 Form("tpc_phase_guess_c%d_rebx%d", cobo, rebin_x));
      }
      StepGuess g = EstimateStepFromProjectionY(raw_guess, v_c);
      delete raw_guess;

      // params.h に run-cobo 指定の t0 / 高さ初期値があればそれを優先
      if (!run_id.empty()) {
        const std::string key_run_cobo = run_id + "-" + std::to_string(cobo);
        auto it = param::tpc_phase_step_init.find(key_run_cobo);
        if (it == param::tpc_phase_step_init.end()) {
          const std::string key_default = "default-" + std::to_string(cobo);
          it = param::tpc_phase_step_init.find(key_default);
        }
        if (it != param::tpc_phase_step_init.end() && !it->second.empty()) {
          const auto& v = it->second;
          // v[0]: t0[ns]（有効なら）
          if (v.size() >= 1 && std::isfinite(v[0])) {
            has_manual_param[cobo] = true;
            g.t0 = std::clamp(v[0], -kPhaseGraphHalfRangeNs, kPhaseGraphHalfRangeNs);
          }
          // v[2]: > 0 ならt を t0 に固定する
          g.fix_t0 = has_manual_param[cobo] && (v.size() >= 3 && v[2] > 0.0);
          // v[1]: 高さ[mm]（上 − 下）。有効なら c_left/c_right を上書き。
          if (v.size() >= 2 && std::isfinite(v[1]) && v_c > 0.0) {
            // 現在の Δclock 振幅（ns）からおおよその下側 Δclock を維持しつつ高さだけ合わせる
            const Double_t current_amp_ns = g.c_right - g.c_left;
            const Double_t current_mid_ns = 0.5 * (g.c_right + g.c_left);
            const Double_t target_amp_ns  = -v[1] / v_c; // ResY[mm] -> Δclock[ns]
            g.c_left  = current_mid_ns - 0.5 * target_amp_ns;
            g.c_right = current_mid_ns + 0.5 * target_amp_ns;
          }
        }
      }

      step_guesses[cobo] = g;
      has_guess[cobo] = true;
      Double_t amp = std::fabs(g.c_right - g.c_left);
      if (amp > 0.0) amp_samples.push_back(amp);
    }
    if (!amp_samples.empty()) {
      run_amp_ref_ns = std::accumulate(amp_samples.begin(), amp_samples.end(), 0.0) /
                       (Double_t)amp_samples.size();
      std::cout << "Estimated run-level step amplitude (|Δclock|) ≈ "
                << run_amp_ref_ns << " ns" << std::endl;
    }
  }

  std::cout << "\nProcessing CoBo:" << std::endl;
  for (Int_t cobo = 0; cobo < NumOfSegCOBO; ++cobo) {
    std::cout << "----------------------------------------" << std::endl;
    std::cout << "  CoBo " << cobo << std::endl;
    std::cout << "----------------------------------------" << std::endl;
    TString hname = "";
    TH2D* raw = nullptr;
    
    // 候補フォーマットを順に試す
    for (const auto& fmt : hist_fmts) {
      TString s = Form(fmt.c_str(), cobo);
      raw = GetHist(fin, s);
      if (raw) {
        hname = s;
        break;
      }
    }

    if (!raw) {
      std::cout << "    Histogram not found (tried all known formats), skipped" << std::endl;
      continue;
    }
    std::cout << "    Found " << hname << ". Processing..." << std::flush;
    const Double_t v_c = cobo_vdrift[cobo];
    std::cout << " (vdrift=" << v_c << " mm/ns)" << std::flush;
    TH2D* h = (TH2D*)raw->Clone(Form("%s_tmp", hname.Data()));
    if (rebin_x > 1) {
      h = RebinHist2DX(h, rebin_x, Form("%s_rebx%d", h->GetName(), rebin_x));
      std::cout << " (X rebin x" << rebin_x << ", " << h->GetNbinsX() << " bins)" << std::flush;
    }

    // 事前に推定した Y 射影ベースのステップ初期値（なければゼロ初期値）
    StepGuess guess{0.0, 0.0, 0.0, kFALSE};
    if (cobo >= 0 && cobo < NumOfSegCOBO && has_guess[cobo]) {
      guess = step_guesses[cobo];
    }

    std::vector<Double_t> x_center, mean_y, err_y;
    if (rebin_x > 1)
      ProfileXGauss(h, x_center, mean_y, err_y, cobo, v_c, min_entries);
    else
      ProfileX(h, x_center, mean_y, err_y, min_entries);

    Int_t npts = (Int_t)x_center.size();
    if (npts < 1) {
      std::cout << " No valid points, skipped" << std::endl;
      delete h;
      continue;
    }

    std::vector<Double_t> delta_clock(npts);
    std::vector<Double_t> err_delta(npts);
    for (Int_t i = 0; i < npts; ++i) {
      delta_clock[i] = ResYToDeltaClock(mean_y[i], v_c);
      err_delta[i] = (v_c > 0) ? err_y[i] / v_c : 1e-6;
    }
    // --- Save profile points for later visualization ---
    // Profile points: (clk=x_center) vs (dclk=delta_clock)
    fout->cd();
    if (!x_center.empty() && delta_clock.size() == x_center.size()) {
      TGraphErrors* g_profile = new TGraphErrors((Int_t)x_center.size());
      g_profile->SetName(Form("TpcPhase_Profile_Cobo%d", cobo));
      g_profile->SetTitle(Form("TPC Phase Profile CoBo %d;Clock Time [ns];#Delta clock [ns]", cobo));
      for (Int_t i = 0; i < (Int_t)x_center.size(); ++i) {
        g_profile->SetPoint(i, x_center[i], delta_clock[i]);
        const Double_t ey = (i < (Int_t)err_delta.size()) ? err_delta[i] : 0.0;
        g_profile->SetPointError(i, 0.0, ey);
      }
      g_profile->Write();
      delete g_profile;
    }

    // ステップ位置の 1D プロファイルベース推定（delta_clock を利用）
    // params.h で明示的に t0 が与えられている CoBo は、その値を尊重し補正しない。
    if (!has_manual_param[cobo] &&
        !EstimateStepPositionFromProfile(x_center, delta_clock, guess.t0)) {
      std::cerr << "    No supported profile step, skipped\n";
      delete h;
      continue;
    }

    Double_t xmin_all = *std::min_element(x_center.begin(), x_center.end());
    Double_t xmax_all = *std::max_element(x_center.begin(), x_center.end());
    Double_t x_range  = xmax_all - xmin_all;
    if (x_range <= 0.0) {
      std::cout << "    Invalid x-range, skipped" << std::endl;
      delete h;
      continue;
    }

    const Double_t t0_ref = guess.t0;
    const Double_t half_window = kPhaseStepFitHalfWindowNs;
    Double_t fit_xmin = std::max(xmin_all, t0_ref - half_window);
    Double_t fit_xmax = std::min(xmax_all, t0_ref + half_window);
    std::cout << "    Fit window: t0=" << t0_ref << " ±" << half_window
              << " ns -> [" << fit_xmin << ", " << fit_xmax << "]"
              << (has_manual_param[cobo] ? " (t0 from params)" : "") << "\n";

    Double_t c0_side = 0.0, amp_side = 0.0;
    if (EstimatePlateauFromFitWindowSides(h, fit_xmin, fit_xmax,
                                          kPhaseSideGaussHalfWindowNs, cobo, v_c,
                                          c0_side, amp_side)) {
      guess.c_left = c0_side;
      guess.c_right = c0_side + amp_side;
      std::cout << "    Side gauss init: c0=" << c0_side
                << " ns, A=" << amp_side << " ns\n";
    }

    // 実際にフィットに使う点だけ抽出
    std::vector<Double_t> x_fit, dclk_fit, err_fit;
    std::vector<Int_t> idx_fit;  // x_center の元インデックス
    for (Int_t i = 0; i < npts; ++i) {
      const Double_t x = x_center[i];
      if (x < fit_xmin || x > fit_xmax) continue;
      x_fit.push_back(x);
      dclk_fit.push_back(delta_clock[i]);
      err_fit.push_back(err_delta[i]);
      idx_fit.push_back(i);
    }

    // --- gauss + constant をコア点（x_fit）だけで y スライスに対して当て直す ---
    // --rebin>1 のときは ProfileXGauss で既に gaus profile 済みなのでスキップ。
    if (rebin_x <= 1) {
      for (Int_t k = 0; k < (Int_t)x_fit.size(); ++k) {
        const Int_t i = idx_fit.empty() ? k : idx_fit[k];
        const Double_t x = x_center[i];
        const Int_t binx = h->GetXaxis()->FindFixBin(x);

        TH1D* py = h->ProjectionY(Form("tpc_phase_py_c%d_%d", cobo, k), binx, binx);
        if (!py) continue;
        Double_t mean_resy = 0.0, mean_err = 0.0;
        if (FitSliceGaussMean(py, cobo, k, v_c, mean_resy, mean_err)) {
          dclk_fit[k] = ResYToDeltaClock(mean_resy, v_c);
          err_fit[k] = mean_err / v_c;
        }
        delete py;
      }

      static const Int_t kSmoothAfterGaussHalfWin = 1;
      SmoothMovingAverage(dclk_fit, kSmoothAfterGaussHalfWin, &err_fit);
    }

    // Save points that will be used in fitting (core points).
    fout->cd();
    if (!x_fit.empty() && x_fit.size() == dclk_fit.size()) {
      TGraphErrors* g_fitused = new TGraphErrors((Int_t)x_fit.size());
      g_fitused->SetName(Form("TpcPhase_ProfileFitUsed_Cobo%d", cobo));
      g_fitused->SetTitle(Form("TPC Phase FitUsed CoBo %d;Clock Time [ns];#Delta clock [ns]", cobo));
      for (Int_t i = 0; i < (Int_t)x_fit.size(); ++i) {
        g_fitused->SetPoint(i, x_fit[i], dclk_fit[i]);
        const Double_t ey = (i < (Int_t)err_fit.size()) ? err_fit[i] : 0.0;
        g_fitused->SetPointError(i, 0.0, ey);
      }
      g_fitused->Write();
      delete g_fitused;
    }

    if (x_fit.size() < 5) {
      std::cout << "    Too few points in core range, skipped" << std::endl;
      delete h;
      continue;
    }

    // run-cobo ごとの振幅初期値（ResidualY[mm] → Δclock[ns] に変換）
    Double_t amp_override_ns = 0.0;
    if (!run_id.empty()) {
      const std::string key_run_cobo = run_id + "-" + std::to_string(cobo);
      auto it = param::tpc_phase_step_init.find(key_run_cobo);
      if (it == param::tpc_phase_step_init.end()) {
        const std::string key_default = "default-" + std::to_string(cobo);
        it = param::tpc_phase_step_init.find(key_default);
      }
      if (it != param::tpc_phase_step_init.end() && it->second.size() >= 2 &&
          std::isfinite(it->second[1]) && v_c > 0.0) {
        const Double_t height_mm = it->second[1];
        amp_override_ns = -height_mm / v_c;
      }
    }

    fb_t0_init = t0_ref;
    fb_amp_init = (std::fabs(amp_override_ns) > 0.0)
                      ? amp_override_ns
                      : (guess.c_right - guess.c_left);

    if (amp_override_ns == 0. && run_amp_ref_ns > 0.)
      fb_amp_init = std::copysign(run_amp_ref_ns, fb_amp_init);

    TF1* fit_raw_func = nullptr;
    Double_t fit_c0 = 0.0;
    TF1* fit_func = FitPhaseStep(x_fit, dclk_fit, err_fit, guess, fb_amp_init,
                                 fit_raw_func, fit_c0);

    // 外れ点を除いて fit し直す: 1 回目の c0 + A·Freq からの残差が、残差の中央値から
    // kPhaseClipNSigma × 1.4826 × MAD より離れた profile 点（ガウス fit の失敗など）を外す。
    fb_n_clipped = 0;
    {
      Double_t A1 = 0.0, t1 = 0.0, w1 = 1.0;
      if (fit_func && ExtractPhaseShiftAtw(fit_func, A1, t1, w1)) {
        std::vector<Double_t> res(x_fit.size());
        for (size_t i = 0; i < x_fit.size(); ++i)
          res[i] = dclk_fit[i] - (fit_c0 + A1 * TMath::Freq((x_fit[i] - t1) / w1));
        std::vector<Double_t> tmp = res;
        std::nth_element(tmp.begin(), tmp.begin() + tmp.size() / 2, tmp.end());
        const Double_t med = tmp[tmp.size() / 2];
        for (auto& v : tmp) v = std::fabs(v - med);
        std::nth_element(tmp.begin(), tmp.begin() + tmp.size() / 2, tmp.end());
        const Double_t cut = kPhaseClipNSigma * 1.4826 * std::max(tmp[tmp.size() / 2], 1e-6);
        std::vector<Double_t> x2, y2, e2;
        for (size_t i = 0; i < x_fit.size(); ++i) {
          if (std::fabs(res[i] - med) > cut) continue;
          x2.push_back(x_fit[i]);
          y2.push_back(dclk_fit[i]);
          e2.push_back(err_fit[i]);
        }
        fb_n_clipped = (Int_t)(x_fit.size() - x2.size());
        if (fb_n_clipped > 0) {
          std::cout << "    Clipped " << fb_n_clipped << " / " << x_fit.size()
                    << " profile points (|res - " << med << "| > " << cut << " ns); refit\n";
          delete fit_func;
          if (fit_raw_func) delete fit_raw_func;
          StepGuess refit = guess;
          refit.t0 = t1;
          refit.c_left = fit_c0;
          fit_func = FitPhaseStep(x2, y2, e2, refit, A1, fit_raw_func, fit_c0);
        } else {
          fb_n_clipped = 0;
        }
      }
    }

    fout->cd();
    fb_cobo = cobo;
    fb_c0 = fit_c0;
    if (!fit_func) {
      fb_nstep_fit = -1;
      fb_p0 = fb_p1 = 0.0;
      fb_p2 = 1.0;
      fb_c0 = 0.0;
      t_cobo_fb->Fill();
    } else {
      // fit で得た A,t はそのまま。保存用は w=kPhaseStoreWidthNs の **新しい TF1** で Eval
      // （FixParameter 済み TF1 への SetParameter は Eval に反映されないことがある）
      Double_t A = 0.0, t = 0.0, w_fit = 1.0;
      const Bool_t have_atw = ExtractPhaseShiftAtw(fit_func, A, t, w_fit);
      const Double_t w_store = kPhaseStoreWidthNs;
      const Double_t x_graph_lo = -kPhaseGraphHalfRangeNs;
      const Double_t x_graph_hi = +kPhaseGraphHalfRangeNs;

      TF1* store_fold = nullptr;  // (A,t,w_store) — Fit / Fallback 用
      TF1* store_raw = nullptr;   // (c0,A,t,w_store) — TGraph 用（baseline 時）
      Double_t c0_store = fit_c0;

      if (have_atw) {
        if (fit_raw_func && fit_raw_func->GetNpar() >= 4)
          c0_store = fit_raw_func->GetParameter(0);
        store_fold = new TF1(Form("TpcPhase_Fit_tmp%d", cobo), LegacyOneStepFunc,
                             x_graph_lo, x_graph_hi, 3);
        store_fold->SetParNames("A", "t", "w");
        store_fold->SetParameters(A, t, w_store);
        if (fit_raw_func && fit_raw_func->GetNpar() >= 4) {
          store_raw = new TF1(Form("TpcPhase_FitRaw_tmp%d", cobo), OneStepWithBaseFunc,
                              x_graph_lo, x_graph_hi, 4);
          store_raw->SetParNames("c0", "A", "t", "w");
          store_raw->SetParameters(c0_store, A, t, w_store);
        }
        std::cout << "    Store/draw width: fit w=" << w_fit
                  << " -> store w=" << w_store << " ns (rebuild TF1; A,t unchanged)\n";
      }

      TF1* graph_src = store_raw ? store_raw : (store_fold ? store_fold : fit_func);

      std::vector<Double_t> xs;
      if (have_atw)
        FillPhaseGraphXSamples(x_graph_lo, x_graph_hi, graph_points, t, w_store, xs);
      else {
        xs.resize((size_t)graph_points);
        for (Int_t i = 0; i < graph_points; ++i)
          xs[(size_t)i] =
              x_graph_lo + (x_graph_hi - x_graph_lo) * (Double_t)i / (Double_t)(graph_points - 1);
      }

      TGraph* g_save = new TGraph((Int_t)xs.size());
      g_save->SetName(Form(PHASE_NAME_FMT, cobo));
      g_save->SetTitle(Form("TPC Phase CoBo %d;Clock Time [ns];#Delta clock [ns]", cobo));
      for (Int_t i = 0; i < (Int_t)xs.size(); ++i)
        g_save->SetPoint(i, xs[(size_t)i], graph_src->Eval(xs[(size_t)i]));
      g_save->Write();

      // plot 契約: Fit / FitRaw（store w で新規作成したもの）
      if (store_fold) {
        store_fold->SetName(Form(FIT_NAME_FMT, cobo));
        store_fold->Write();
      } else {
        fit_func->SetName(Form(FIT_NAME_FMT, cobo));
        fit_func->Write();
      }
      if (store_raw) {
        store_raw->SetName(Form(FIT_RAW_NAME_FMT, cobo));
        store_raw->Write();
      } else if (fit_raw_func) {
        fit_raw_func->SetName(Form(FIT_RAW_NAME_FMT, cobo));
        fit_raw_func->Write();
      }

      if (have_atw) {
        fb_nstep_fit = 1;
        fb_p0 = A;
        fb_p1 = t;
        fb_p2 = w_store;
        if (std::isfinite(c0_store) && std::fabs(c0_store) > 1e-12)
          c0_by_cobo[cobo] = c0_store;
        fit_c0 = c0_store;
        fb_c0 = c0_store;
        std::cout << "    CoboFallback: A=" << A << " t=" << t << " w=" << w_store
                  << " (fit w was " << w_fit << ") c0=" << c0_store
                  << " graphN=" << xs.size() << "\n";
      } else {
        fb_nstep_fit = -1;
        fb_p0 = fb_p1 = 0.0;
        fb_p2 = 1.0;
        fb_c0 = 0.0;
        std::cerr << "    Warning: failed to extract (A,t,w) for CoboFallback\n";
      }
      t_cobo_fb->Fill();

      delete g_save;
      if (store_raw) delete store_raw;
      if (store_fold) delete store_fold;
      if (fit_raw_func) delete fit_raw_func;
      delete fit_func;
      std::cout << " Done (" << npts << " profile points -> graph)" << std::endl;
    }
    delete h;
    if (fb_nstep_fit == 1) ++n_created;
  }

  fin->Close();
  delete fin;
  fout->cd();
  t_cobo_fb->Write();
  delete t_cobo_fb;
  fout->Close();
  delete fout;

  // tmp → 本番にリネーム
  fs::rename(tmp_path, phase_path);

  if (ofs_update) {
    if (run_number < 0) {
      std::cerr << "[ofs-update] Error: run number unknown (pass --run N)\n";
      return 1;
    }
    if (c0_by_cobo.empty()) {
      std::cout << "[ofs-update] No finite c0; skip TPCPRM p0 update\n";
    } else if (!ApplyCoboOfsUpdate(run_number, c0_by_cobo)) {
      return 1;
    }
  }

  std::cout << "\n========================================" << std::endl;
  std::cout << "Result: Created " << n_created << " CoBo phase corrections" << std::endl;
  std::cout << "Output: " << phase_path << std::endl;
  std::cout << "========================================" << std::endl;
  return 0;
}
