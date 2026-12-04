import importlib.util
from pathlib import Path
import unittest

p = Path(__file__).resolve().parents[1] / 'src' / 'inputs.py'
spec = importlib.util.spec_from_file_location('inputs', p)
inputs = importlib.util.module_from_spec(spec)
spec.loader.exec_module(inputs)


class TestSyntax(unittest.TestCase):
    def test_sites(self):
        self.assertEqual([str(s) for s in inputs.parse_sites('A:120, /bb:-7C,/A:120')], ['/A:120', '/bb:-7C'])

    def test_reject_general_specs(self):
        for value in ['', '#1/A:2', '/A:9-11', '/A:1,', '/A:2;exit']:
            with self.subTest(value=value), self.assertRaises(ValueError):
                inputs.parse_sites(value)

    def test_explicit_map_pairs(self):
        self.assertEqual(inputs.parse_pairs('#7.2=#3,#1=#3'), {(7,2):(3,), (1,):(3,)})

    def test_ambiguous_maps(self):
        for value in ['#2,#3', '#1=#3,#1=#4', '#1=#2;exit']:
            with self.subTest(value=value), self.assertRaises(ValueError):
                inputs.parse_pairs(value)
