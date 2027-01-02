#pragma once
#include "SamplePath.hh"
#include <iomanip>
#include <ostream>
#include <string>

namespace htof_material {
// Headerless CSV. A failed candidate gets one sentinel row.
inline void write_points(std::ostream& sink, int run, unsigned event, long long entry,
                         int candidate, int track, int cluster, int plane, int segment,
                         int pdg, double length_cm, const std::string& status,
                         const std::vector<Point>& points) {
  auto prefix = [&]() {
    sink << std::setprecision(17) << run << ',' << event << ',' << entry << ','
         << candidate << ',' << track << ',' << cluster << ',' << plane << ','
         << segment << ',' << pdg << ',' << length_cm << ',' << status << ',';
  };
  if (points.empty()) {
    prefix();
    sink << "-1,nan,nan,nan\n";
  }
  for (std::size_t i=0; i<points.size(); ++i) {
    prefix();
    const auto& p = points[i];
    sink << i << ',' << p.s_cm << ',' << p.p_gev << ',' << p.native_ns << '\n';
  }
  if (!sink) throw std::runtime_error("HTOF probe write failed");
}
}
