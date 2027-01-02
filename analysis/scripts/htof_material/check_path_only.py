"""Type-check the revised probe mode. Keep historical source and executable unchanged."""
from prepare_transport import source, CASE, HERE
import shlex
import subprocess

if __name__=="__main__":
    code=source()
    assert code==(CASE/"transport.cc").read_text()
    old="TagPdg(input_charge), 32);"
    assert code.count(old)==1
    assert "probe.extrapolateBy(target, false, false)" in (HERE/"SamplePath.hh").read_text()
    flags=(CASE/"bin/CMakeFiles/transport.dir/flags.make").read_text().splitlines()
    includes,=[s.split("=",1)[1] for s in flags if s.startswith("CXX_INCLUDES =")]
    subprocess.run(["g++","-std=c++17","-fsyntax-only",*shlex.split(includes),"-x","c++","-"],
                   input=code, text=True, check=True, cwd=HERE)
    print("path-only integration syntax OK")
