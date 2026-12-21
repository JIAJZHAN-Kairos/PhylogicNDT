import gzip
import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('vep_pcawg_tools', ROOT / 'workflow' / 'vep_pcawg_tools.py')
tools = importlib.util.module_from_spec(spec)
sys.modules['vep_pcawg_tools'] = tools
spec.loader.exec_module(tools)

HEADER = ['Patient_ID', 'Sample_ID', 'Hugo_Symbol', 'Chromosome', 'Start_position', 'Reference_Allele',
          'Tumor_Seq_Allele', 'Protein_change', 'Variant_Classification', 'preDP_ccf_0.0']
ROWS = [
    ['DO1', 'DO1', 'KRAS_old', 'chr12', '25245350', 'C', 'T', '', 'SNV', '0.123456789000'],
    ['DO1', 'DO1', 'CPN1', 'chr10', '100069212', 'G', 'A', '', 'SNV', '1e-45'],
    ['DO1', 'DO1', 'Unknown', 'chr10', '10023948', 'GA', 'G', '', 'Frame_Shift_Del', '0.5'],
    ['DO1', 'DO1', 'TP53', 'chr17', '7675088', 'C', 'T', '', 'SNV', '0.9'],
    ['DO1', 'DO1', 'NOHIT', 'chr3', '5', 'A', 'C', '', 'SNV', '0.1'],
]
VEP_HEADER = ('#Uploaded_variation\tLocation\tAllele\tConsequence\tIMPACT\tSYMBOL\tGene\tFeature\tBIOTYPE\tCANONICAL\t'
              'MANE_SELECT\tHGVSc\tHGVSp\tProtein_position\tAmino_acids\tCodons\n')


def vep_line(key, consequence, impact, symbol, feature, canonical, mane, hgvsp):
    return '\t'.join([key, 'x', 'x', consequence, impact, symbol, 'ENSG', feature, 'protein_coding', canonical, mane,
                      '-', hgvsp, '-', '-', '-']) + '\n'


class VepPcawgTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.table = self.tmp / 'DO1.mut_ccfs.txt'
        self.table.write_text('\n'.join('\t'.join(r) for r in [HEADER] + ROWS) + '\n')
        vep = [
            '## ignored comment\n', VEP_HEADER,
            # KRAS: a non-canonical protein-coding transcript with a protein change must lose to a MANE one with the same change
            vep_line('chr12_25245350_C_T', 'missense_variant', 'MODERATE', 'KRAS', 'ENST_B', '-', '-', 'ENSP2:p.Gly12Asp'),
            vep_line('chr12_25245350_C_T', 'missense_variant', 'MODERATE', 'KRAS', 'ENST_A', 'YES', 'ENST_A.1', 'ENSP1:p.Gly12Asp'),
            vep_line('chr12_25245350_C_T', 'upstream_gene_variant', 'MODIFIER', 'OTHER', 'ENST_C', 'YES', '-', '-'),
            # synonymous: HGVSp ends with '=' (VEP may escape it as %3D) -> stays blank
            vep_line('chr10_100069212_G_A', 'synonymous_variant', 'LOW', 'CPN1', 'ENST_D', 'YES', '-', 'ENSP3:p.Leu10%3D'),
            # frameshift: kept
            vep_line('chr10_10023948_GA_G', 'frameshift_variant', 'HIGH', 'GATA3', 'ENST_E', 'YES', '-', 'ENSP4:p.Lys132ArgfsTer4'),
            # a protein change on a low-priority transcript beats a higher-impact consequence without protein change
            vep_line('chr17_7675088_C_T', 'splice_acceptor_variant', 'HIGH', 'TP53', 'ENST_F', 'YES', '-', '-'),
            vep_line('chr17_7675088_C_T', 'missense_variant', 'MODERATE', 'TP53', 'ENST_G', '-', '-', 'ENSP5:p.Arg175His'),
        ]
        self.vep = self.tmp / 'sites.vep.tsv.gz'
        with gzip.open(self.vep, 'wt') as handle:
            handle.writelines(vep)

    def run_patch(self):
        out = self.tmp / 'patched'
        tools.patch(self.vep, [self.table], out, self.tmp / 'qc.tsv', self.tmp / 'calls.tsv.gz')
        lines = (out / self.table.name).read_text().splitlines()
        return [l.split('\t') for l in lines]

    def test_protein_and_symbol_are_written_and_everything_else_is_untouched(self):
        patched = self.run_patch()
        self.assertEqual(patched[0], HEADER)
        by_pos = {r[4]: r for r in patched[1:]}
        kras = by_pos['25245350']
        self.assertEqual((kras[2], kras[7]), ('KRAS', 'p.Gly12Asp'))
        self.assertEqual(by_pos['10023948'][2:8:5], ['GATA3', 'p.Lys132ArgfsTer4'])
        self.assertEqual(by_pos['7675088'][7], 'p.Arg175His')
        # synonymous and unmatched rows keep both columns
        self.assertEqual(by_pos['100069212'][2:8:5], ['CPN1', ''])
        self.assertEqual(by_pos['5'][2:8:5], ['NOHIT', ''])
        # all other columns identical to the input, in the same row order
        for new, old in zip(patched[1:], ROWS):
            for col in (0, 1, 3, 4, 5, 6, 8, 9):
                self.assertEqual(new[col], old[col])

    def test_qc_and_call_tables(self):
        self.run_patch()
        qc = (self.tmp / 'qc.tsv').read_text().splitlines()
        self.assertEqual(qc[1].split('\t'), ['DO1', '5', '4', '3', '2'])
        with gzip.open(self.tmp / 'calls.tsv.gz', 'rt') as handle:
            self.assertEqual(len(handle.read().splitlines()), 4)

    def test_protein_of(self):
        self.assertEqual(tools.protein_of('ENSP1:p.Gly12Asp'), 'p.Gly12Asp')
        self.assertEqual(tools.protein_of('ENSP1:p.Ala5%3D'), '')
        self.assertEqual(tools.protein_of('ENSP1:p.Ter10='), '')
        self.assertEqual(tools.protein_of('-'), '')
        self.assertEqual(tools.protein_of('ENSP1:p.Met1?'), 'p.Met1?')

    def test_sites_are_unique_sorted_and_skip_symbolic_alleles(self):
        other = self.tmp / 'DO2.mut_ccfs.txt'
        rows = [r[:] for r in ROWS[:2]] + [['DO2', 'DO2', 'X', 'chr1', '7', 'A', '<DEL>', '', 'SNV', '0']]
        other.write_text('\n'.join('\t'.join(r) for r in [HEADER] + rows) + '\n')
        out = self.tmp / 'sites.vcf'
        tools.make_sites([self.table, other], out)
        body = [l.split('\t') for l in out.read_text().splitlines() if not l.startswith('#')]
        self.assertEqual(len(body), 5)
        self.assertEqual([b[0] for b in body], ['chr3', 'chr10', 'chr10', 'chr12', 'chr17'])
        self.assertEqual([b[1] for b in body if b[0] == 'chr10'], ['10023948', '100069212'])
        self.assertEqual(body[0][0:5], ['chr3', '5', 'chr3_5_A_C', 'A', 'C'])
        self.assertTrue(all('<' not in b[4] for b in body))


if __name__ == '__main__':
    unittest.main()
