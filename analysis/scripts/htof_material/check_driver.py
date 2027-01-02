"""Compile-only integration fixture, no executable or runtime I/O."""
from hashlib import sha256
import os
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
ANA = Path.home() / "analyzer/JPARC2025E72"
SOURCE = Path("/group/had/sks/Users/sryuta/tmp/htof_tof_practical/r15/"
              "tof_failure_breakdown_20261217/mapped_field_lambda_check/"
              "run03774_independent_pair96_20261227/source/genfit_htof_independent_pair96_v1.cc")
DIGEST = "c689cc7faffd0506c07c5b980b0efb586db8238a31c47ad7390f93a1df811bc3"


def fixture():
    code = SOURCE.read_bytes()
    if sha256(code).hexdigest() != DIGEST:
        raise ValueError("driver revision changed")
    code = code.decode()

    def patch(old, new):
        nonlocal code
        if code.count(old) != 1:
            raise ValueError(old)
        code = code.replace(old, new)

    patch("int main(", "int driver_typecheck(")
    patch("struct DirectedAttempt {", """struct DirectedAttempt {
  std::optional<genfit::MeasuredStateOnPlane> endpoint;""")
    patch("double best_path_cm = current_path_cm;", """double best_path_cm = current_path_cm;
      result.endpoint.emplace(probe);""")
    patch("best_path_cm = middle_path_cm;", """best_path_cm = middle_path_cm;
        result.endpoint.emplace(middle_state);""")
    patch("std::vector<Crossing> positive_directional_crossings;", """
        std::vector<Crossing> positive_directional_crossings;
        std::vector<std::optional<genfit::MeasuredStateOnPlane>> endpoints;""")
    patch("if (direction == 1) positive_directional_crossings.push_back(crossing);", """
              if (direction == 1) {
                positive_directional_crossings.push_back(crossing);
                endpoints.push_back(attempt.endpoint);
              }""")
    patch("const auto& e=events[idx];", """std::vector<htof_material::Point> probes;
    std::string probe_status="unselected";
    const auto& e=events[idx];""")
    # Sample after ranking, independent of proton n-sigma success.
    token = 'else stage="coherent_htof_success_v5";'
    patch(token, token + """
        if (diagnostic_match_count==1 && diagnostic_offset==0 && charge_match &&
            selected_plane_boundary_confirmed && selected_plane_exception_status=="none") {
          try {
            const auto& endpoint = endpoints.at(diagnostic_best.index).value();
            probes = htof_material::sample(vertex_state, endpoint,
                      diagnostic_path_mm/10., input_charge*2212, 32);
            probe_status="sampled";
          } catch (const genfit::Exception&) { probe_status="probe_genfit_error"; }
            catch (const std::exception&) { probe_status="probe_invalid"; }
        }""")
    token = "auto get_int=[&](const std::vector<int>& v)"
    patch(token, """htof_material::write_points(probe_sink, e.key.run, e.key.event, e.key.entry,
      e.key.candidate_index, e.key.track, diagnostic_cluster, diagnostic_plane, diagnostic_seg,
      input_charge*2212, diagnostic_path_mm/10., probe_status, probes);
    """ + token)
    return ('#include <optional>\n#include "ProbeStream.hh"\n'
            'extern std::ostream& probe_sink;\n' + code)


if __name__ == "__main__":
    includes = [HERE, SOURCE.parent, ANA/"include", ANA/"submodule/genfit/install/include",
                ANA/"submodule/spdlog/include", "/group/had/sks/software/unpacker/e70/include",
                Path.home()/"local/root/6.40.04/include"]
    subprocess.run(["g++", "-std=c++17", "-fsyntax-only", "-fmax-errors=3",
                    *(f"-I{i}" for i in includes), "-x", "c++", "-"],
                   input=fixture(), text=True, check=True, env=dict(os.environ, TMPDIR=str(HERE)))
    print("driver hook syntax OK", DIGEST)
