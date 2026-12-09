"""Execute shared GUI syntax and marker behavior with an existing JS engine."""
import ctypes as c
import ctypes.util
import json
from pathlib import Path
import re
import unittest


class SharedGuiJavaScriptTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        library = ctypes.util.find_library("javascriptcoregtk-4.0")
        if not library:
            raise unittest.SkipTest("system JavaScriptCore is unavailable")
        cls.js = c.CDLL(library)
        signatures = {
            "JSGlobalContextCreate": ([c.c_void_p], c.c_void_p),
            "JSGlobalContextRelease": ([c.c_void_p], None),
            "JSStringCreateWithUTF8CString": ([c.c_char_p], c.c_void_p),
            "JSStringRelease": ([c.c_void_p], None),
            "JSCheckScriptSyntax": ([c.c_void_p, c.c_void_p, c.c_void_p, c.c_int, c.POINTER(c.c_void_p)], c.c_bool),
            "JSEvaluateScript": ([c.c_void_p, c.c_void_p, c.c_void_p, c.c_void_p, c.c_int, c.POINTER(c.c_void_p)], c.c_void_p),
            "JSValueToStringCopy": ([c.c_void_p, c.c_void_p, c.POINTER(c.c_void_p)], c.c_void_p),
            "JSStringGetMaximumUTF8CStringSize": ([c.c_void_p], c.c_size_t),
            "JSStringGetUTF8CString": ([c.c_void_p, c.c_char_p, c.c_size_t], c.c_size_t),
        }
        for name, (arguments, result) in signatures.items():
            function = getattr(cls.js, name)
            function.argtypes, function.restype = arguments, result
        html = (Path(__file__).resolve().parents[1] / "calibration/mip_web/mip_web.html").read_text()
        cls.script = re.search(r"<script>(.*?)</script>", html, re.S).group(1)

    def setUp(self):
        self.context = self.js.JSGlobalContextCreate(None)
        self.addCleanup(self.js.JSGlobalContextRelease, self.context)

    def string(self, value):
        error = c.c_void_p()
        text = self.js.JSValueToStringCopy(self.context, value, c.byref(error))
        size = self.js.JSStringGetMaximumUTF8CStringSize(text)
        buffer = c.create_string_buffer(size)
        self.js.JSStringGetUTF8CString(text, buffer, size)
        self.js.JSStringRelease(text)
        return buffer.value.decode()

    def test_entire_shared_gui_has_valid_javascript_syntax(self):
        source = self.js.JSStringCreateWithUTF8CString(self.script.encode())
        self.addCleanup(self.js.JSStringRelease, source)
        error = c.c_void_p()
        valid = self.js.JSCheckScriptSyntax(self.context, source, None, 1, c.byref(error))
        self.assertTrue(valid, self.string(error.value) if error.value else "invalid JS")

    def test_hodo_peak_and_dc_t0_are_distinct_and_invalid_dc_has_no_marker(self):
        functions = self.script[self.script.index("function fitPeak("):self.script.index("function tileStatus(")]
        source = "let state={mode:'hdprm'};function color(x){return x;}" + functions + """
const hodo=fitPeakShapes([[0,0],[1,2],[2,0]],false,{success:true});
state={mode:'dc_tdc'};
const monotonic=[[0,100],[1,50],[2,0]];
JSON.stringify({hodoPeak:hodo[0].x0,dcT0:fitPeakShapes(monotonic,false,{success:true,t0:1.5})[0].x0,
seed:fitPeakShapes(monotonic,false,{success:false,t0:null}).length,
empty:fitPeakShapes([],false,{success:false,keep_existing:true,t0:null}).length})
"""
        text = self.js.JSStringCreateWithUTF8CString(source.encode())
        self.addCleanup(self.js.JSStringRelease, text)
        error = c.c_void_p()
        result = self.js.JSEvaluateScript(self.context, text, None, None, 1, c.byref(error))
        self.assertFalse(error.value, self.string(error.value) if error.value else "")
        self.assertEqual(json.loads(self.string(result)), {"hodoPeak": 1, "dcT0": 1.5, "seed": 0, "empty": 0})


if __name__ == "__main__":
    unittest.main()
