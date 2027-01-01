// Write small D5 trees for d5_pos_review input-validation tests.
#include <TFile.h>
#include <TTree.h>

#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

int main(int argc, char** argv)
{
  if (argc != 3) {
    std::cerr << "usage: d5_pos_review_fixture_writer <path> <mode>\n";
    return 2;
  }
  const std::string path = argv[1];
  const std::string mode = argv[2];
  TFile file(path.c_str(), "RECREATE");
  if (file.IsZombie()) return 2;
  TTree tree("d5", "D5 position input fixture");

  Int_t beam_flag = 2;
  std::vector<Double_t> blc1_x{0.0}, blc1_u{0.0}, blc1_y{0.0}, blc1_v{0.0};
  std::vector<Double_t> blc2_x{0.0}, blc2_u{0.0}, blc2_y{0.0}, blc2_v{0.0};
  std::vector<Double_t> fit_x{0.0}, fit_u{0.0}, fit_y{0.0}, fit_v{0.0};
  std::vector<Double_t> delta{0.0};
  std::vector<Int_t> rank{0}, trk1{0}, trk2{0};
  std::vector<Double_t> wrong_rank;

  if (mode == "negative_track") trk1[0] = -1;
  if (mode == "length_mismatch") delta.clear();
  if (mode == "duplicate_rank0") {
    rank = {0, 0}; trk1 = {0, 0}; trk2 = {0, 0};
    fit_x = {0.0, 0.0}; fit_u = {0.0, 0.0}; fit_y = {0.0, 0.0}; fit_v = {0.0, 0.0};
    delta = {0.0, 0.0};
  }
  if (mode == "wrong_type") wrong_rank = {0.0};

  tree.Branch("beam_flag", &beam_flag);
  tree.Branch("blc1_x", &blc1_x); tree.Branch("blc1_u", &blc1_u);
  tree.Branch("blc1_y", &blc1_y); tree.Branch("blc1_v", &blc1_v);
  tree.Branch("blc2_x", &blc2_x); tree.Branch("blc2_u", &blc2_u);
  tree.Branch("blc2_y", &blc2_y); tree.Branch("blc2_v", &blc2_v);
  tree.Branch("d5_fit_x0", &fit_x); tree.Branch("d5_fit_u0", &fit_u);
  tree.Branch("d5_fit_y0", &fit_y); tree.Branch("d5_fit_v0", &fit_v);
  if (mode != "missing_branch") tree.Branch("d5_delta", &delta);
  if (mode == "wrong_type") tree.Branch("d5_pair_rank", &wrong_rank);
  else tree.Branch("d5_pair_rank", &rank);
  tree.Branch("d5_blc1_trk", &trk1);
  tree.Branch("d5_blc2_trk", &trk2);
  tree.Fill();
  tree.Write();
  file.Close();
  return 0;
}
