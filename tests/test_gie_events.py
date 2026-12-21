"""Custom-coordinate HOMDEL rows, pooled point-mutation events (event_groups) and the free-text League options."""
import importlib.util
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from intervaltree import IntervalTree

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'workflow'))
from data import Patient as patient_module
from data.Patient import Patient
from LeagueModel.LeagueModelData import League
from LeagueModel.LeagueModel import parse_event_groups, parse_gene_list

IFN = (21077103, 21482313)


def sample_with(cn_a1, cn_a2, name):
    tree = IntervalTree()
    seg = {'cn_a1': cn_a1, 'cn_a2': cn_a2}
    for allele in ('a1', 'a2'):
        seg.update({f'ccf_hat_{allele}': 1.0, f'ccf_high_{allele}': 1.0, f'ccf_low_{allele}': 1.0})
    tree.addi(20_000_000, 23_000_000, [None, seg])
    return SimpleNamespace(sample_name=name, CnProfile={'9': tree})


def patient_with(samples):
    p = Patient.__new__(Patient)
    p.sample_list = samples
    p.genome = SimpleNamespace(CHROM_DICT={'9': 138_394_717}, CENT_DICT={'9': 43_389_635})
    p.get_bands = lambda *a: []
    return p


class HomdelRegion(unittest.TestCase):
    def events(self, row_type, gene_level=True):
        # sample 0: both alleles lost over the region, 1: neutral, 2: one allele lost (LOH)
        samples = [sample_with(0, 0, 'S0'), sample_with(1, 1, 'S1'), sample_with(0, 1, 'S2')]
        p = patient_with(samples)
        rows = [{'chrom': '9', 'start': IFN[0], 'end': IFN[1], 'type': row_type, 'name': 'IFN-I'}]
        calls = []
        with mock.patch.object(patient_module, 'region_baseline', lambda *a: (1, 1)), \
                mock.patch.object(Patient, '_add_cn_event_to_samples', lambda self, **kw: calls.append(kw)):
            p.add_focal_cn_events(rows, gene_level=gene_level)
        return calls

    def test_homdel_row_gives_only_the_homdel_event(self):
        calls = self.events('HOMDEL')
        self.assertEqual([(c['cn_category'], c['label'], tuple(c['cns'])) for c in calls],
                         [('Focal_homdel', 'IFN-I', (0, 1, 1))])

    def test_del_row_still_gives_homdel_and_loss(self):
        categories = sorted(c['cn_category'] for c in self.events('DEL'))
        self.assertEqual(categories, ['Focal_homdel', 'Focal_loss', 'Focal_loss'])

    def test_homdel_needs_gene_level(self):
        with self.assertRaises(ValueError):
            self.events('HOMDEL', gene_level=False)

    def test_unknown_type_is_rejected_in_gene_level(self):
        with self.assertRaises(ValueError):
            self.events('GAIN')


class EventGroups(unittest.TestCase):
    def test_parse(self):
        self.assertEqual(parse_event_groups('GIE-SNV=B2M, JAK1;Other=TP53'),
                         {'B2M': 'GIE-SNV', 'JAK1': 'GIE-SNV', 'TP53': 'Other'})
        self.assertEqual(parse_event_groups(None), {})

    def test_bad_specs(self):
        for spec in ('NOEQUALS', 'bad_label=A', 'a b=A', 'X=A;Y=A'):
            with self.assertRaises(ValueError, msg=spec):
                parse_event_groups(spec)

    def comparisons(self):
        rows = []
        for sample, events in {'s1': ['B2M_p.R25*', 'KRAS_p.G12D', 'WGD'], 's2': ['JAK1_p.W1R', 'KRAS_p.G12V', 'WGD'],
                               's3': ['B2M_p.A1T', 'JAK1_p.W2R', 'KRAS_p.G12D', 'WGD'], 's4': ['KRAS_p.G12D', 'WGD']}.items():
            for i, a in enumerate(events):
                for b in events[i + 1:]:
                    rows.append({'sample': sample, 'event1': a, 'event2': b,
                                 'p_event1_win': 0.7, 'p_event2_win': 0.2, 'unknown': 0.1})
        return pd.DataFrame(rows)

    def league(self, **kwargs):
        # League() writes <cohort>.final_event_list.txt into the working directory
        with tempfile.TemporaryDirectory() as tmp:
            cwd = os.getcwd()
            os.chdir(tmp)
            try:
                return League(self.comparisons(), cohort='T', num_games_against_each_opponent=1, min_event_prevalence=0.0, **kwargs)
            finally:
                os.chdir(cwd)

    def test_genes_are_pooled_and_a_sample_keeps_its_earliest_hit(self):
        lg = self.league(event_groups={'B2M': 'GIE-SNV', 'JAK1': 'GIE-SNV'})
        self.assertEqual({s for s, ev in lg.events_per_samp.items() if 'GIE-SNV' in ev}, {'s1', 's2', 's3'})
        for gene in ('B2M', 'JAK1'):
            self.assertNotIn(gene, lg.mut_type)
        self.assertEqual(lg.mut_type['GIE-SNV'], 'snv')
        self.assertEqual(lg.mut_type['KRAS'], 'snv')
        self.assertEqual(lg.event_label_map['B2M_p.R25*']['gene'], 'B2M')
        self.assertEqual(lg.event_label_map['B2M_p.R25*']['harmonized_event'], 'GIE-SNV')
        # s3 has two pooled hits: exactly one GIE-SNV record survives in its final events
        self.assertEqual(sum(lg.gene_names[m] == 'GIE-SNV' for m in lg.final_events_full['s3']), 1)
        self.assertEqual(lg.event_prev['GIE-SNV'], 3)

    def test_no_groups_keeps_gene_events(self):
        lg = self.league()
        self.assertIn('B2M', lg.mut_type)
        self.assertNotIn('GIE-SNV', lg.mut_type)

    def test_excluded_genes_are_dropped_everywhere(self):
        lg = self.league(exclude_genes={'B2M'})
        self.assertNotIn('B2M', lg.mut_type)
        self.assertIn('JAK1', lg.mut_type)
        self.assertIn('KRAS', lg.mut_type)
        self.assertFalse(lg.event_label_map['B2M_p.R25*']['keep'])
        self.assertEqual(lg.event_prev['JAK1'], 2)
        # an excluded gene is also left out of a pooled group
        pooled = self.league(event_groups={'B2M': 'GIE-SNV', 'JAK1': 'GIE-SNV'}, exclude_genes={'B2M'})
        self.assertEqual(pooled.event_prev['GIE-SNV'], 2)
        self.assertEqual({s for s, ev in pooled.events_per_samp.items() if 'GIE-SNV' in ev}, {'s2', 's3'})

    def test_exclusion_never_touches_copy_number_events(self):
        lg = League.__new__(League)
        lg.event_groups = {}
        lg.exclude_genes = {'gain_MYC', 'WGD'}
        lg.mutation_event_resolution = 'gene'
        lg.event_label_map = {}
        self.assertTrue(lg._harmonize_event('gain_MYC')['keep'])
        self.assertTrue(lg._harmonize_event('WGD')['keep'])

    def test_parse_gene_list(self):
        self.assertEqual(parse_gene_list('HLA-A, B2M;JAK1,'), {'HLA-A', 'B2M', 'JAK1'})
        self.assertEqual(parse_gene_list(None), set())

    def test_copy_number_events_are_never_pooled(self):
        lg = League.__new__(League)
        lg.event_groups = {'gain_MYC': 'GIE-SNV', 'MYC': 'GIE-SNV'}
        lg.mutation_event_resolution = 'gene'
        lg.event_label_map = {}
        info = lg._harmonize_event('gain_MYC')
        self.assertEqual(info['harmonized_event'], 'gain_MYC')


class FigureNote(unittest.TestCase):
    def test_note_is_drawn_bottom_right(self):
        events = ['homdel_CDKN2A', 'WGD']
        lg = League.__new__(League)
        lg.cohort, lg.full_n_samps, lg.num_seasons = 'X', 10, 50
        lg.final_event_list = events
        lg.full_event_prev = {e: 5 for e in events}
        lg.event_positions = {e: [1, 2, 2] for e in events}
        lg.figure_note = 'homdel: presence only'
        lg.plot_league_run(type='pos')
        note = [t for t in lg.pos_plot.texts if t.get_text() == 'homdel: presence only']
        self.assertEqual(len(note), 1)
        self.assertEqual(note[0].get_ha(), 'right')
        plt.close(lg.pos_plot)


class CohortCommand(unittest.TestCase):
    def commands(self, **options):
        spec = importlib.util.spec_from_file_location('run_nf_cohort', ROOT / 'workflow/run_nf_cohort.py')
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        base = dict(expected=2, perms=1, seasons=1, jobs=1, seed=1, allow_empty_comparisons=False,
                    **{name: None for name in mod.CAPS + mod.TEXTS})
        base.update(options)
        with tempfile.TemporaryDirectory() as tmp, mock.patch.object(mod, 'aggregate') as agg, \
                mock.patch.object(mod.subprocess, 'run') as run:
            root = Path(tmp)
            for s, g in (('A', 'Primary_PDAC'), ('B', 'Metastatic_PDAC')):
                (root / f'{s}.run/results/{s}').mkdir(parents=True)
                (root / f'{s}.run/run_metadata.json').write_text(json.dumps({'sample_id': s, 'league_group': g}))
                (root / f'{s}.run/results/{s}/{s}.comp.tsv').write_text('x\n')
            audit = root / 'cohort/all.comparisons.audit.json'
            agg.side_effect = lambda *a, **k: audit.write_text(json.dumps({'samples_without_comparisons': []}))
            cwd = os.getcwd()
            os.chdir(root)
            try:
                mod.run(mod.argparse.Namespace(**base))
            finally:
                os.chdir(cwd)
            return [c.args[0] for c in run.call_args_list]

    def test_text_options_reach_both_league_commands(self):
        cmds = self.commands(highlight_events='loss_HLA-I=HLA-I LOH', event_groups='GIE-SNV=B2M,JAK1',
                             exclude_snv_genes='HLA-A', figure_note='homdel: presence only')
        self.assertEqual(len(cmds), 2)
        for cmd in cmds:
            for flag, value in (('--highlight_events', 'loss_HLA-I=HLA-I LOH'), ('--event_groups', 'GIE-SNV=B2M,JAK1'),
                                ('--exclude_snv_genes', 'HLA-A'), ('--figure_note', 'homdel: presence only')):
                self.assertEqual(cmd[cmd.index(flag) + 1], value)

    def test_unset_text_options_are_not_passed(self):
        for cmd in self.commands():
            for flag in ('--highlight_events', '--event_groups', '--exclude_snv_genes', '--figure_note'):
                self.assertNotIn(flag, cmd)


if __name__ == '__main__':
    unittest.main()
