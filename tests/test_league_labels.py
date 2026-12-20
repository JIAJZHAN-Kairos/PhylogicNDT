"""League display options: arm-event caps of 0, highlighted axis labels, and the cohort wrapper's command line."""
import importlib.util
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'workflow'))
from LeagueModel.LeagueModelData import League
from LeagueModel.LeagueModel import parse_event_labels


def league_with(events):
    """A League shell holding only what get_final_event_list / plot_league_run read."""
    lg = League.__new__(League)
    lg.mut_type = {e: t for e, (t, _) in events.items()}
    lg.event_prev = {e: n for e, (_, n) in events.items()}
    lg.n_samps = 100
    return lg


class Caps(unittest.TestCase):
    EVENTS = {'gain_chr1q': ('arm_level', 40), 'loss_chr17p': ('arm_level', 80), 'WGD': ('arm_level', 30),
              'KRAS': ('snv', 70), 'gain_MYC': ('focal_level', 50), 'loss_HLA-I': ('focal_level', 40),
              'homdel_CDKN2A': ('focal_level', 30)}

    def final(self, **caps):
        return set(league_with(self.EVENTS).get_final_event_list(**caps))

    def test_default_caps_keep_arm_events(self):
        self.assertTrue({'gain_chr1q', 'loss_chr17p'} <= self.final(max_focal=60, max_homdel=20))

    def test_zero_arm_caps_drop_arm_events_and_keep_wgd_and_focal(self):
        kept = self.final(max_focal=60, max_homdel=20, max_arm=0, num_gains_default=0, num_losses_default=0)
        self.assertEqual(kept, {'WGD', 'KRAS', 'gain_MYC', 'loss_HLA-I', 'homdel_CDKN2A'})


class Labels(unittest.TestCase):
    def test_parse(self):
        self.assertEqual(parse_event_labels('loss_HLA-I=HLA-I LOH; loss_HLA-II=HLA-II LOH;bare'),
                         {'loss_HLA-I': 'HLA-I LOH', 'loss_HLA-II': 'HLA-II LOH', 'bare': None})
        self.assertEqual(parse_event_labels(None), {})

    def test_highlighted_labels_are_blue_and_renamed(self):
        events = ['loss_HLA-I', 'loss_CDKN2A', 'gain_MYC', 'WGD']
        lg = League.__new__(League)
        lg.cohort, lg.full_n_samps, lg.num_seasons = 'X', 100, 50
        lg.final_event_list = events
        lg.full_event_prev = {e: 30 for e in events}
        rng = np.random.RandomState(0)
        lg.event_positions = {e: list(rng.randint(1, 5, 20)) for e in events}
        lg.event_display = {'loss_HLA-I': 'HLA-I LOH', 'not_in_plot': 'ignored'}
        lg.plot_league_run(type='pos')
        fig = lg.pos_plot
        ticks = {t.get_text(): t.get_color() for t in fig.axes[0].get_yticklabels()}
        self.assertEqual(ticks['HLA-I LOH'], League.HIGHLIGHT_LABEL_COLOR)
        self.assertNotEqual(ticks['loss CDKN2A'], League.HIGHLIGHT_LABEL_COLOR)
        self.assertNotIn('loss HLA-I', ticks)
        self.assertIn('Blue label: GIE event', [t.get_text() for t in fig.texts])
        plt.close(fig)

    def test_no_highlight_leaves_plot_unchanged(self):
        events = ['loss_CDKN2A', 'WGD']
        lg = League.__new__(League)
        lg.cohort, lg.full_n_samps, lg.num_seasons = 'X', 10, 50
        lg.final_event_list = events
        lg.full_event_prev = {e: 5 for e in events}
        lg.event_positions = {e: [1, 2, 2] for e in events}
        lg.plot_league_run(type='pos')
        self.assertEqual(lg.pos_plot.texts, [])
        plt.close(lg.pos_plot)


class CohortCommand(unittest.TestCase):
    def league_commands(self, **options):
        spec = importlib.util.spec_from_file_location('run_nf_cohort', ROOT / 'workflow/run_nf_cohort.py')
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        base = dict(expected=2, perms=1, seasons=1, jobs=1, seed=1, allow_empty_comparisons=False, highlight_events=None,
                    **{name: None for name in mod.CAPS})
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

    def test_zero_caps_and_highlight_reach_league_command(self):
        cmds = self.league_commands(max_num_cnv_focal=60, max_num_homdel=0, max_num_cnv_arms=0,
                                    max_num_cnv_arm_gains=0, max_num_cnv_arm_losses=0,
                                    highlight_events='loss_HLA-I=HLA-I LOH')
        self.assertEqual(len(cmds), 2)
        for cmd in cmds:
            for flag, value in (('--max_num_cnv_arms', '0'), ('--max_num_cnv_arm_gains', '0'),
                                ('--max_num_cnv_arm_losses', '0'), ('--max_num_homdel', '0'),
                                ('--max_num_cnv_focal', '60'), ('--highlight_events', 'loss_HLA-I=HLA-I LOH')):
                self.assertEqual(cmd[cmd.index(flag) + 1], value)

    def test_unset_caps_and_highlight_are_not_passed(self):
        for cmd in self.league_commands():
            for flag in ('--max_num_cnv_focal', '--max_num_homdel', '--max_num_cnv_arms', '--max_num_cnv_arm_gains',
                         '--max_num_cnv_arm_losses', '--highlight_events'):
                self.assertNotIn(flag, cmd)


if __name__ == '__main__':
    unittest.main()
