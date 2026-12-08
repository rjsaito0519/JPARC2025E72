"""Native median CI, ROOT persistence and center-only adoption regressions.

Build with:
  cmake -S tests/median_uncertainty -B <isolated-build>
  cmake --build <isolated-build> --parallel 1
Set E72_MEDIAN_UNCERTAINTY_PROBE=<isolated-build>/bin/median_uncertainty_probe.
The probe never runs a decoder or writes calibration parameters.
"""
import importlib.util
import json
import math
import os
from pathlib import Path
import socket
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[1]
PROBE = os.environ.get("E72_MEDIAN_UNCERTAINTY_PROBE", "")
STUDY = []


def binomial_interval(counts, probability=.5, confidence=.6826894921370859):
    """Independent integer-count oracle; no ROOT distribution functions."""
    n = round(sum(counts))
    cdf = [sum(math.comb(n, j)*probability**j*(1-probability)**(n-j)
               for j in range(k+1)) for k in range(n+1)]
    tail = (1-confidence)/2
    lower = [k+1 for k in range(n) if cdf[k] <= tail]
    upper = [k+1 for k in range(n) if 1-cdf[k] <= tail]
    if not lower or not upper:
        return None
    ranks = max(lower), min(upper)
    locations = []
    for rank in ranks:
        cumulative = 0
        for i, count in enumerate(counts):
            cumulative += count
            if cumulative >= rank:
                locations.append(i)
                break
    return locations[0], locations[1]+1


@unittest.skipUnless(PROBE and Path(PROBE).is_file(), "build the isolated median_uncertainty_probe")
class MedianUncertaintyTests(unittest.TestCase):
    @classmethod
    def tearDownClass(cls):
        target = os.environ.get("E72_MEDIAN_STUDY_REPORT")
        if target:
            Path(target).write_text(json.dumps(STUDY, indent=2))

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.directory = Path(self.tmp.name)
        real_popen = subprocess.Popen
        def allowed(command, *args, **kwargs):
            allowed_bins = {PROBE, str(Path(PROBE).with_name("median_HODO_FIT_PREVIEW"))}
            if not isinstance(command, list) or command[0] not in allowed_bins:
                raise AssertionError("unexpected subprocess in median test")
            return real_popen(command, *args, **kwargs)
        guard = mock.patch.object(subprocess, "Popen", side_effect=allowed)
        guard.start()
        self.addCleanup(guard.stop)
        network = mock.patch.object(socket.socket, "connect", side_effect=AssertionError("network prohibited"))
        network.start()
        self.addCleanup(network.stop)

    def run_probe(self, *arguments):
        proc = subprocess.run([PROBE, *map(str, arguments)], text=True, capture_output=True, timeout=30)
        self.assertEqual(proc.returncode, 0, proc.stdout[-1200:] + proc.stderr[-1200:])
        lines = [line[len("ISSUE68 "):] for line in proc.stdout.splitlines() if line.startswith("ISSUE68 ")]
        self.assertEqual(len(lines), 1, proc.stdout)
        return json.loads(lines[0])

    def summary(self, counts, qlo=0., qhi=1., weighted=False):
        args = ["summary", qlo, qhi, ",".join(map(str, counts))]
        if weighted:
            args.append("weighted")
        return self.run_probe(*args)

    def test_exact_rank_interval_and_original_mean_error(self):
        counts = [0,1,3,8,18,28,22,12,5,2,1,0]
        result = self.summary(counts)
        self.assertTrue(result["median_error_valid"])
        self.assertEqual(list(binomial_interval(counts)), result["median_interval"])
        n = sum(counts)
        mean = sum(c*(i+.5) for i,c in enumerate(counts))/n
        variance = sum(c*(i+.5)**2 for i,c in enumerate(counts))/n - mean**2
        self.assertAlmostEqual(mean, result["mean"], places=12)
        self.assertAlmostEqual(math.sqrt(variance/n), result["mean_error"], places=12)
        lo, hi = result["median_interval"]
        self.assertAlmostEqual(max(result["median"]-lo, hi-result["median"]), result["median_error"])
        self.assertNotAlmostEqual(result["mean_error"], result["median_error"], places=6)

    def test_trimmed_median_uses_original_window_quantile_and_count(self):
        counts = [90,60,40,28,19,13,9,6,4,3,2,1]
        result = self.summary(counts,.2,.5)
        self.assertEqual(list(binomial_interval(counts,.35)), result["median_interval"])
        self.assertAlmostEqual(.3*sum(counts), result["selected_entries"])
        self.assertLess(result["median"], self.summary(counts)["median"])

    def test_bin_width_is_retained_even_when_all_counts_in_one_bin(self):
        result = self.summary([0,1000,0])
        self.assertEqual(0., result["mean_error"])
        self.assertEqual([1.,2.], result["median_interval"])
        self.assertEqual(.5, result["median_error"])

    def test_low_statistics_unknown_does_not_invalidate_center(self):
        for counts in ([0,1,0],[1,0,1]):
            result = self.summary(counts)
            self.assertTrue(result["valid"])
            self.assertFalse(result["median_error_valid"])
            self.assertIsNone(result["median_error"])
            self.assertEqual([None,None], result["median_interval"])
            self.assertIn("low_statistics", result["median_error_method"])

    def test_fractional_and_weighted_counts_are_explicitly_unsupported(self):
        for counts, weighted in [([.5,2.5,7.5],False),([10,20,30],True)]:
            result = self.summary(counts,weighted=weighted)
            self.assertTrue(result["valid"])
            self.assertFalse(result["median_error_valid"])
            self.assertIsNone(result["median_error"])
            self.assertIn("unavailable_counts", result["median_error_method"])


    def test_weighted_counterexample_with_identical_bin_moments_is_unknown(self):
        result=self.run_probe("summary",0,1,"0,6,0","hidden-weighted")
        # Real Fill history: 2 + 8*.5 = 6 and 2^2 + 8*.5^2 = 6, but nine fills.
        self.assertEqual(6.,result["entries"])
        self.assertTrue(result["valid"])
        self.assertFalse(result["median_error_valid"])
        self.assertIsNone(result["median_error"])

    def test_true_unit_fill_with_sumw2_and_flow_keeps_frequency_interval(self):
        counts=[10,20,30]
        expected=self.summary(counts)
        for mode in ("unit-fill","unit-fill-flow"):
            result=self.run_probe("summary",0,1,"10,20,30",mode)
            self.assertTrue(result["median_error_valid"])
            self.assertEqual(expected["median_interval"],result["median_interval"])
            self.assertEqual(60.,result["entries"])

    def test_manual_sumw2_without_matching_fill_entries_is_unknown(self):
        result=self.run_probe("summary",0,1,"10,20,30","manual-sumw2")
        self.assertTrue(result["valid"])
        self.assertFalse(result["median_error_valid"])
        self.assertIsNone(result["median_error"])

    def coverage(self, distribution, n, qlo=0., qhi=1.):
        result = self.run_probe("coverage",distribution,n,4000,qlo,qhi,41868)
        STUDY.append({"distribution":distribution,"n":n,"qlo":qlo,"qhi":qhi,"seed":41868,**result})
        return result

    def test_symmetric_sampling_coverage_and_mean_semantics(self):
        result = self.coverage("normal",100)
        self.assertEqual(4000,result["valid"])
        self.assertGreater(result["coverage"],.65)
        self.assertLess(result["coverage"],.85)
        self.assertGreater(result["average_median_error"],1.1*result["average_mean_error"])

    def test_skew_sampling_coverage(self):
        result = self.coverage("exponential",100)
        self.assertEqual(4000,result["valid"])
        self.assertGreater(result["coverage"],.65)
        self.assertLess(result["coverage"],.85)

    def test_trimmed_skew_sampling_coverage(self):
        result = self.coverage("exponential",200,.2,.5)
        self.assertEqual(4000,result["valid"])
        self.assertGreater(result["coverage"],.65)
        self.assertLess(result["coverage"],.85)
        self.assertGreater(result["average_median_error"],1.3*result["average_mean_error"])

    def test_low_n_sampling_and_nonexistent_finite_two_sided_interval(self):
        result = self.coverage("normal",3)
        self.assertEqual(4000,result["valid"])
        self.assertGreater(result["coverage"],.72)
        self.assertLess(result["coverage"],.81)
        unknown = self.coverage("normal",2)
        self.assertEqual(0,unknown["valid"])
        self.assertIsNone(unknown["coverage"])
        self.assertIsNone(unknown["average_median_error"])

    def hdprm(self, mode, n, legacy=False):
        root = self.directory/(mode+("_old" if legacy else "")+".root")
        args = [mode,n,root]
        if legacy:
            args.append("legacy")
        return self.run_probe(*args),root

    def assert_adoption(self, path, tot=False):
        sys.path.insert(0,str(REPO/"calibration/scripts"))
        import update_hdprm
        tree = update_hdprm.read_tree(str(path))
        rows = update_hdprm.ud_counter_rows(tree,1,2,adc_kind="tot" if tot else "mip")
        self.assertEqual(2,len(rows))
        return rows

    def test_real_adc_low_n_center_adopts_with_unknown_error(self):
        result,path = self.hdprm("adc-median",2)
        self.assertTrue(result["fit_valid"])
        self.assertFalse(result["error_valid"])
        self.assertIsNone(result["error"])
        self.assertEqual(211.,result["location"])  # preserve the existing histogram quantile convention
        self.assertEqual(40.,result["shape"])  # shape/cut is unchanged by location uncertainty
        with uproot.open(path) as root:
            tree = root["tree"].arrays(library="np")
        self.assertTrue(all(math.isnan(v) for v in tree["adc_p1_err"][0]))
        self.assertEqual([0,0],tree["adc_p1_err_valid"][0].tolist())
        self.assertEqual(2,len(self.assert_adoption(path)))

    def test_real_bht_low_n_center_adopts_without_fake_zero(self):
        result,path = self.hdprm("bht-median",2)
        self.assertTrue(result["fit_valid"])
        self.assertIsNone(result["error"])
        self.assertEqual(16.,result["location"])
        self.assertEqual(5.,result["shape"])
        self.assert_adoption(path,tot=True)

    def test_known_ci_and_unchanged_mean_are_stored(self):
        median,path = self.hdprm("adc-median",100)
        mean,_ = self.hdprm("adc-mean",100)
        self.assertTrue(median["error_valid"])
        self.assertGreater(median["error"],0.)
        self.assertAlmostEqual(mean["statistics"]["mean_error"],mean["error"],places=4)
        self.assertEqual(median["shape"],mean["shape"])
        with uproot.open(path) as root:
            columns = root["tree"].arrays(library="np")
        self.assertEqual([1,1],columns["adc_p1_err_valid"][0].tolist())
        self.assertTrue(all(x=="median_binomial_68pct_bin_edges" for x in columns["adc_p1_err_method"][0]))


    def test_generic_preview_json_keeps_unknown_without_rejecting_median(self):
        source=self.directory/"generic.root"
        counts=np.zeros(200);counts[15]=1;counts[25]=1
        with uproot.recreate(source) as root:
            root["BHT_Hit_TOT_seg0U_K"]=counts,np.arange(201,dtype=float)
            root["BHT_Hit_TOT_seg0U"]=counts,np.arange(201,dtype=float)
            root.mktree("hodo",{"run_number":"uint32"})
            root["hodo"].extend({"run_number":np.array([1],dtype=np.uint32)})
        settings=self.directory/"settings.txt"
        settings.write_text("bht-0-u-tot:K median fixed 10 30 2 20 5 0\n")
        output=self.directory/"generic.json"
        command=[str(Path(PROBE).with_name("median_HODO_FIT_PREVIEW")),str(source),
                 "K","BHT","0","U","tot",str(output),str(settings)]
        proc=subprocess.run(command,text=True,capture_output=True,timeout=30)
        self.assertEqual(0,proc.returncode,proc.stdout+proc.stderr)
        result=json.loads(output.read_text())
        self.assertTrue(result["success"])
        self.assertEqual("median",result["function"])
        self.assertEqual(16.,result["parameters"][1])
        self.assertFalse(result["statistics"]["median_error_valid"])
        self.assertIsNone(result["statistics"]["median_error"])

    def test_incomplete_or_inconsistent_optional_metadata_is_unknown(self):
        _,path=self.hdprm("adc-median",2)
        with uproot.open(path) as root:
            columns=root["mip_fit"].arrays(library="np")
        spec=importlib.util.spec_from_file_location("issue68_metadata_web",REPO/"calibration/mip_web/mip_web.py")
        module=importlib.util.module_from_spec(spec);sys.modules[spec.name]=module;spec.loader.exec_module(module)
        partial=dict(columns);partial.pop("median_error_method")
        summary=module.mip_statistics_snapshot(partial,0)
        self.assertEqual("incomplete_metadata",summary["median_error_method"])
        self.assertFalse(summary["median_error_valid"])
        columns["median_error_valid"][0]=True
        summary=module.mip_statistics_snapshot(columns,0)
        self.assertEqual("invalid_recorded_metadata",summary["median_error_method"])
        self.assertFalse(summary["median_error_valid"])
        json.dumps(summary,allow_nan=False)

    def test_old_and_new_root_consumer_and_statistics_layout(self):
        _,new = self.hdprm("adc-median",2)
        _,old = self.hdprm("adc-median",2,legacy=True)
        self.assertEqual(self.assert_adoption(old),self.assert_adoption(new))
        spec = importlib.util.spec_from_file_location("issue68_mip_web",REPO/"calibration/mip_web/mip_web.py")
        module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = module
        spec.loader.exec_module(module)
        summaries=[]
        for path in (old,new):
            with uproot.open(path) as root:
                columns = root["mip_fit"].arrays(library="np")
            self.assertEqual(10,len(columns["statistics"][0]))
            summary = module.mip_statistics_snapshot(columns,0)
            self.assertEqual("mean_standard_error",summary["error_method"])
            self.assertIsNone(summary["median_error"])
            self.assertFalse(summary["median_error_valid"])
            json.dumps(summary,allow_nan=False)
            summaries.append(summary)
        self.assertEqual(summaries[0]["error"],summaries[1]["error"])
        self.assertEqual("not_recorded",summaries[0]["median_error_method"])
        self.assertIn("low_statistics",summaries[1]["median_error_method"])


if __name__ == "__main__":
    unittest.main()
