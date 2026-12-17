"""Small scientific boundary checks; run with python -m unittest discover -s tests."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import pandas as pd
import pyBigWig

SCRIPT = Path(__file__).resolve().parents[1]/'scripts/11_map_variants_to_nfr.py'


class MappingTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        (self.root/'sizes').write_text('chrTest\t1000\n')
        (self.root/'nfr').write_text('chrTest\t400\t500\tchrTest:300-600\n')
        for name, values in [('h3', [2., 1., 2.]), ('atac', [1., 3., 1.])]:
            with pyBigWig.open(str(self.root/name), 'w') as bw:
                bw.addHeader([('chrTest', 1000)])
                bw.addEntries(['chrTest']*3, [300, 400, 500], ends=[400, 500, 600], values=values)
        (self.root/'ld').write_text('Variation ID\tLocation\tr2\tD\'\tPhenotypes\n'
            'lead\tTest:451-451\tundefined\tundefined\t\n'
            'left\tTest:400-400\t0.9\t1\t\n'
            'inside\tTest:401-401\t0.9\t1\t\n'
            'right\tTest:501-501\t0.9\t1\t\n'
            'low_r2\tTest:450-450\t0.1\t0.99\t\n'
            'deletion\tTest:390-401\t0.9\t1\t\n'
            'insertion\tTest:501-500\t0.9\t1\t\n')

    def tearDown(self):
        self.temp.cleanup()

    def run_mapper(self, extra=()):
        args = [sys.executable, str(SCRIPT), '--variants', str(self.root/'ld'), '--lead', 'lead', '--locus', 'chrTest:1-1000', '--chrom-sizes', str(self.root/'sizes'), '--out', str(self.root/'out')]
        for key in ('nfr', 'h3', 'atac'):
            args += ['--'+key, 'C='+str(self.root/key)]
        return subprocess.run(args + list(extra), capture_output=True, text=True)

    def test_bed_boundaries_indels_ratios_and_r2_column(self):
        result = self.run_mapper()
        self.assertEqual(result.returncode, 0, result.stderr)
        table = pd.read_csv(self.root/'out/candidate_support.tsv', sep='\t')
        self.assertEqual(set(table.variant), {'lead', 'inside', 'deletion', 'insertion'})
        self.assertAlmostEqual(table.h3_depletion.iloc[0], 5/3)
        self.assertAlmostEqual(table.atac_enrichment.iloc[0], 3)
        self.assertTrue(table.supported.all())

    def test_empty_candidate_set_writes_readable_tables(self):
        (self.root/'nfr').write_text('chrTest\t100\t200\tchrTest:50-250\n')
        result = self.run_mapper()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue(pd.read_csv(self.root/'out/candidate_support.tsv', sep='\t').empty)

    def test_assembly_length_mismatch_is_rejected(self):
        (self.root/'sizes').write_text('chrTest\t1001\n')
        result = self.run_mapper()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('chromosome length mismatch', result.stderr)


    def test_condition_without_nfrs_does_not_hide_supported_condition(self):
        (self.root/'empty_nfr').write_text('')
        extra = ['--nfr', 'D='+str(self.root/'empty_nfr')]
        for key in ('h3', 'atac'):
            extra += ['--'+key, 'D='+str(self.root/key)]
        result = self.run_mapper(extra)
        self.assertEqual(result.returncode, 0, result.stderr)
        table = pd.read_csv(self.root/'out/prioritized_variants.tsv', sep='\t')
        self.assertEqual(set(table.condition), {'C'})
        self.assertIn('lead', set(table.variant))

    def test_support_thresholds_are_strict(self):
        result = self.run_mapper(['--atac-enrichment-min', '3'])
        self.assertEqual(result.returncode, 0, result.stderr)
        table = pd.read_csv(self.root/'out/candidate_support.tsv', sep='\t')
        self.assertFalse(table.supported.any())
        self.assertTrue(pd.read_csv(self.root/'out/prioritized_variants.tsv', sep='\t').empty)

    def test_undefined_nonlead_r2_is_rejected(self):
        path = self.root/'ld'
        path.write_text(path.read_text().replace('0.1\t0.99', 'undefined\t0.99'))
        result = self.run_mapper()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('Only the lead self-LD may be undefined', result.stderr)

    def test_assay_support_must_coincide_in_one_condition(self):
        # C has depletion only, D has accessibility only. Combining them
        # across conditions must not prioritize a variant.
        for name, values in [('atac', [1., 1., 1.]),
                             ('h3_d', [1., 1., 1.]),
                             ('atac_d', [1., 3., 1.])]:
            with pyBigWig.open(str(self.root/name), 'w') as bw:
                bw.addHeader([('chrTest', 1000)])
                bw.addEntries(['chrTest']*3, [300, 400, 500],
                              ends=[400, 500, 600], values=values)
        extra = []
        for key, filename in [('nfr', 'nfr'), ('h3', 'h3_d'), ('atac', 'atac_d')]:
            extra += ['--'+key, 'D='+str(self.root/filename)]
        result = self.run_mapper(extra)
        self.assertEqual(result.returncode, 0, result.stderr)
        table = pd.read_csv(self.root/'out/candidate_support.tsv', sep='\t')
        self.assertEqual(set(table.condition), {'C', 'D'})
        self.assertFalse(table.supported.any())
        self.assertTrue(pd.read_csv(self.root/'out/prioritized_variants.tsv', sep='\t').empty)


if __name__ == '__main__':
    unittest.main()
