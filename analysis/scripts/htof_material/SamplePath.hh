#pragma once
#include <StateOnPlane.h>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace htof_material {
struct Point {
  double s_cm, p_gev, native_ns;
};

// Call only after the crossing has been selected. The last point is the
// actual crossing state, never a linear extrapolation of the last probe.
inline std::vector<Point> sample(const genfit::StateOnPlane& vertex,
                                 const genfit::StateOnPlane& crossing,
                                 double path_cm, int pdg, unsigned intervals) {
  auto rep = vertex.getRep();
  if (!rep || rep != crossing.getRep() || rep->getPDG() != pdg ||
      !std::isfinite(path_cm) || path_cm <= 0 || !intervals || intervals > 128)
    throw std::invalid_argument("invalid HTOF path or hypothesis");
  std::vector<Point> out;
  auto record = [&](double s, const genfit::StateOnPlane& state) {
    const double p = state.getMom().Mag();
    if (!std::isfinite(s) || (!out.empty() && s <= out.back().s_cm) ||
        !std::isfinite(p) || p <= 0)
      throw std::runtime_error("invalid HTOF sample");
    out.push_back({s, p, state.getTime() - vertex.getTime()});
  };
  record(0, vertex);
  for (unsigned i = 1; i < intervals; ++i) {
    // Independent probes avoid accumulating drift from restarting each step.
    genfit::StateOnPlane probe(vertex);
    const double target = path_cm * i / intervals;
    // A plain state with Jacobian/noise disabled follows the requested
    // arc length. RKTrackRep otherwise reprojects to an auxiliary plane.
    // The fitted vertex and measured crossing retain their covariances.
    const double reached = probe.extrapolateBy(target, false, false);
    if (std::abs(reached - target) > 0.001)
      throw std::runtime_error("GenFit probe path mismatch");
    record(reached, probe);
  }
  record(path_cm, crossing);
  return out;
}
}
