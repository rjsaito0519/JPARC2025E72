"""Materialize the pinned, private two-species pilot in its own CMake directory."""
from check_driver import fixture, SOURCE, HERE, ANA
from hashlib import sha256
from select_pairs import CASE

TAGS = "82cdf2fec4c2ee240483f3efc12e5a9baff3da2998c2960a02788f6e48acd90e"


def source():
    if sha256((CASE/"tags.tsv").read_bytes()).hexdigest()!=TAGS:
        raise ValueError("unexpected tag sample")
    code = fixture().replace("int driver_typecheck(", "int main(")
    code = code.replace("extern std::ostream& probe_sink;", "#include <set>")
    code = code.replace("auto candidates=LoadManifest(manifest_path);", """
  if (manifest_path!="tags.tsv" || output_path!="transport.csv") return 2;
  auto candidates=LoadManifest(manifest_path);
  std::ofstream probe_sink("probes.csv");
  probe_sink.exceptions(std::ios::badbit|std::ios::failbit);
  """)
    code = code.replace("genfit_htof_independent_pair96_v1","transport")
    code = code.replace('if(out.size()!=96) throw std::runtime_error("manifest must contain exactly ninety-six rows");', """
  std::set<unsigned> seen;
  if(out.size()!=16) throw std::runtime_error("expected 16 entries");
  for(size_t i=0;i<out.size();++i) {
    const auto& k=out[i];
    if (!seen.insert(k.event).second || k.group!=(i%2?"pi_minus":"proton") ||
        k.candidate_index!=int(i) || k.entry>=8192 || k.track==k.partner ||
        std::abs(k.baseline_mass_GeV-1.115683)>.008 || k.close_distance_mm<0 ||
        k.close_distance_mm>=5) throw std::runtime_error("invalid frozen tag");
  }""")
    code = code.replace(',"lambda_mass","lambda_close_dist","lambda_vtx_x","lambda_vtx_y","lambda_vtx_z","lambda_track_id1","lambda_track_id2"', '')
    code = code.replace("||!lambda_mass||!lambda_close||!lambda_vtx_x||!lambda_vtx_y||!lambda_vtx_z||!lambda_track1||!lambda_track2","")
    code = "\n".join(l for l in code.splitlines() if not l.startswith('  Bind(tt,"lambda_'))
    start = code.index("    const bool lambda_lengths_match")
    end = code.index('    event.candidate_validation_status="passed";',start)
    code = code[:start]+"""
    const int u=candidate.track,v=candidate.partner;
    const int sign=candidate.group=="proton"?1:-1;
    const TVector3 pair(vertex_x_pair->at(u).at(v),vertex_y_pair->at(u).at(v),vertex_z_pair->at(u).at(v));
    const double dca=close_distance->at(u).at(v);
    if(charge->at(u)!=sign || charge->at(v)!=-sign || !Finite(pair) ||
       (pair-candidate.expected_vertex_mm).Mag()>1.e-6 || !std::isfinite(dca) ||
       std::abs(dca-candidate.close_distance_mm)>1.e-6 || !tpc::IsInsideTargetCylinder(pair) ||
       is_beam->at(u)||is_beam->at(v)||is_accidental->at(u)||is_accidental->at(v))
      throw std::runtime_error("tag mismatch");
    """+code[end:]
    code = code.replace("FindHtofPairVertex(event,candidate.track,htof_vertex,htof_partner,vertex_status)",
                        '(htof_vertex=pair,htof_partner=v,vertex_status="accepted_tag_pair_vertex",true)')
    code = code.replace("  if(!LoadMaterialGeometry", '  if(fitting_targets!=15 || events.at(6).key.candidate_index!=6 || events.at(6).candidate_validation_status!="selected_track_hit_arrays_not_aligned" || events.at(6).hit_x.at(events.at(6).key.track).size()!=4) throw std::runtime_error("input mismatch before fit");\n  if(!LoadMaterialGeometry')
    code = code.replace("constexpr double kProtonMassGeV = 0.9382720813;", """
int TagPdg(int q){return q>0?2212:-211;}
double TagMass(int q){return q>0?0.93827208816:0.13957039;}
double TagNsigma(double signed_p,double length,double time){
  return signed_p>0 ? Kinematics::HypTPCHTOFNsigmaProton(signed_p,length,time)
                    : Kinematics::HypTPCHTOFNsigmaPion(signed_p,length,time);
}""")
    code = code.replace("input_charge*2212","TagPdg(input_charge)").replace("charge*2212","TagPdg(charge)")
    code = code.replace("kProtonMassGeV","TagMass(event.charge[id])",1).replace("kProtonMassGeV","TagMass(input_charge)")
    code = code.replace("Kinematics::HypTPCHTOFNsigmaProton(", "TagNsigma(").replace("return signed_p>0 ? TagNsigma(", "return signed_p>0 ? Kinematics::HypTPCHTOFNsigmaProton(")
    code = code.replace("lambda_pion_track,proton_track","partner,track")
    code = code.replace("dt_p_ns","dt_tag_ns").replace("nsigma_p","nsigma_tag")
    code = code.replace('  std::cout<<"fixed_candidate_rows="<<events.size()<<" fit_attempts=', '  probe_sink.close();\n  std::cout<<"fixed_candidate_rows="<<events.size()<<" fit_attempts=')
    assert 'Bind(tt,"lambda' not in code and 'out.size()!=16' in code
    return code


if __name__=="__main__":
    with (CASE/"transport.cc").open("x") as f:
        f.write(source())
    with (CASE/"CMakeLists.txt").open("x") as f:
        f.write(f"""cmake_minimum_required(VERSION 3.15)
project(transport LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 17)
add_executable(transport transport.cc)
target_include_directories(transport PRIVATE {HERE} {SOURCE.parent} {ANA}/include
 {ANA}/submodule/genfit/install/include {ANA}/submodule/spdlog/include
 /group/had/sks/software/unpacker/e70/include $ENV{{HOME}}/local/root/6.40.04/include)
target_link_directories(transport PRIVATE {ANA}/submodule/genfit/install/lib64
 {ANA}/submodule/spdlog/build /group/had/sks/software/unpacker/e70/lib $ENV{{HOME}}/local/root/6.40.04/lib)
target_link_libraries(transport PRIVATE {ANA}/lib/libE72Ana.a genfit2 spdlog HDDAQUnpacker
 UnpackerConfig UnpackerManager UnpackerXMLReadDigit Unpacker filesystem_util replace_string
 std_ostream xerces-c pthread Core Imt RIO Net Hist Graf Graf3d Gpad ROOTVecOps Tree TreePlayer
 Rint Postscript Matrix Physics MathCore Thread ROOTNTuple ROOTNTupleUtil MultiProc ROOTDataFrame
 m dl EG Geom Minuit Minuit2 Spectrum)
target_link_options(transport PRIVATE -rdynamic -s)
""")
