#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

#include <TFile.h>
#include <TH2D.h>
#include <TTree.h>

//_____________________________________________________________________________
int
main(
  int argc,
  char** argv
)
{
  if (argc != 5) {
    std::cerr << "usage: fixture output.root run {bcin|bcout} {good|empty_half|empty_plane|flat_plane}\n";
    return 2;
  }
  const std::string tree_name = argv[3];
  const std::string scenario = argv[4];
  if ((tree_name != "bcin" && tree_name != "bcout") ||
      (scenario != "good" && scenario != "empty_half" &&
       scenario != "empty_plane" && scenario != "flat_plane")) return 2;
  unsigned int run_number = static_cast<unsigned int>(std::stoul(argv[2]));
  TFile output(argv[1], "RECREATE");
  if (output.IsZombie()) return 1;
  TTree tree(tree_name.c_str(), "isolated BLC calibration input");
  tree.Branch("run_number", &run_number, "run_number/i");
  tree.Fill();
  tree.Write();
  const int chamber = tree_name == "bcin" ? 1 : 2;
  for (int plane = 0; plane < 8; ++plane) {
    for (char side : {'a', 'b'}) {
      const std::string name = "BLC" + std::to_string(chamber) + side +
                              "_CTDC_vs_HitPat_plane" + std::to_string(plane) + "_K";
      TH2D histogram(name.c_str(), name.c_str(), 32, -.5, 31.5, 200, 0., 200.);
      histogram.Sumw2();
      for (int wire = 0; wire < 32; ++wire) {
        const bool target = plane == 1 && side == 'b';
        const bool empty = target && (scenario == "empty_plane" ||
                           (scenario == "empty_half" && wire < 16));
        if (empty) continue;
        for (int bin = 1; bin <= histogram.GetNbinsY(); ++bin) {
          const double tdc = histogram.GetYaxis()->GetBinCenter(bin);
          double expected = 150. * std::erfc((tdc - 45.) / 4.) + 3.;
          if (target && scenario == "flat_plane") expected = 300.;
          const double weight = std::round(expected * (wire == 16 ? 3. : 1.));
          if (weight > 0.) {
            histogram.Fill(wire, tdc, weight);
            histogram.SetBinError(histogram.GetXaxis()->FindBin(wire), bin, std::sqrt(weight));
          }
        }
      }
      // Deliberately dominant flow counts expose accidental flow inclusion.
      histogram.Fill(-1., 20.5, 10000000.);
      histogram.Fill(32., 20.5, 20000000.);
      histogram.Fill(0., -1., 30000000.);
      histogram.Fill(16., 201., 40000000.);
      histogram.Write();
    }
  }
  output.Close();
  return 0;
}
