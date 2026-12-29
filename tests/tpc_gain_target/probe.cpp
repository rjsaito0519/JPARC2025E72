#include <TMemFile.h>
#include <stdexcept>
#include "tpc_gain_tree.h"

void require(bool ok) {
  if (!ok) throw std::runtime_error("gain target regression");
}

int main() {
  using namespace tpc_gain_tree;
  TMemFile f("test.root", "RECREATE");
  TTree t("tpc", "tpc");
  std::vector<double> p{0.55}, dedx{17}, dz{1};
  std::vector<int> charge{-1};
  using Hits = std::vector<std::vector<double>>;
  Hits de(1), size(1), angle(1), layer(1), row(1), y(1), path(1);
  t.Branch("mom0", &p);
  t.Branch("charge", &charge);
  t.Branch("dEdx", &dedx);
  t.Branch("dz_factor", &dz);
  t.Branch("track_cluster_de", &de);
  t.Branch("track_cluster_size", &size);
  t.Branch("theta_diff", &angle);
  t.Branch("hitlayer", &layer);
  t.Branch("track_cluster_row_center", &row);
  t.Branch("track_cluster_y_center", &y);
  t.Branch("pathhit_cor", &path);
  const double norm = kOuterPadLength * BetheP10(kPionMass, kRefMom) / BetheP10(kPionMass, p[0]);
  for (int l = 5; l <= 19; ++l) {
    int r = 0;
    while (tpc::IsPadOnCenterFrame(l, r)) ++r;
    row[0].push_back(r);
    layer[0].push_back(l);
    path[0].push_back(l < 10 ? 9.0 : 12.5);
    angle[0].push_back(0);
    y[0].push_back(0);
    size[0].push_back(1);
    de[0].push_back(0);
  }
  // Duplicate one outer pad on every track. Neither hit should enter the target fit.
  layer[0][14] = layer[0][13];
  row[0][14] = row[0][13];
  int n = 0;
  for (int b = -3; b <= 3; ++b) {
    const int count = std::lround(40 * std::exp(-0.25*b*b));
    for (int j = 0; j < count; ++j, ++n) {
      size[0][0] = n < 30 ? 1 : 2;
      for (int i = 0; i < 15; ++i) {
        const double value = i == 1 ? 204 : (i < 5 ? 244 : 180) + 8*b;
        de[0][i] = value * path[0][i] / norm;
      }
      t.Fill();
    }
  }
  Result a, old, empty;
  require(Run(&f, 80, a, 200));
  require(a.pad_mpv.size() == 11 && a.inner_scale == 1 && a.n_ratio_tracks == n);
  require(a.n_hits_used == 12*n + 30);
  for (const auto& [key, mpv] : a.pad_mpv) {
    require(std::abs(mpv - (key.first < 10 ? 244 : 180)) < 1);
    require(std::abs(a.factor.at(key)*mpv - 200) < 1.e-8);
  }
  for (const auto& [key, scale] : a.factor)
    if (key.first <= 6) require(scale == 1);
  require(Run(&f, 80, old) && std::abs(old.ratio_after-1) < 1.e-6);
  require(!Run(&f, n+1, empty, 200));
  std::cout << "PASS inner/outer 200, sparse and singular pads, legacy, insufficient sample" << std::endl;
}
