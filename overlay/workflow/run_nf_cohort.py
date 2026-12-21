"""Validate the complete specimen denominator and run explicitly assigned groups."""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys

from prepare_comparisons import aggregate

TEXTS = ('highlight_events', 'event_groups', 'exclude_snv_genes', 'figure_note')   # free-text LeagueModel options, passed only when set
CAPS = ('max_num_cnv_focal', 'max_num_homdel', 'max_num_cnv_arms', 'max_num_cnv_arm_gains', 'max_num_cnv_arm_losses')


def run(args):
    roots = sorted(p for p in Path.cwd().glob('*.run') if p.is_dir() and not p.name.startswith('.'))
    records = [json.loads((p/'run_metadata.json').read_text()) for p in roots]
    ids = [r['sample_id'] for r in records]
    if len(ids) != args.expected or len(ids) != len(set(ids)):
        raise ValueError('Incomplete or duplicated cohort; refuse LeagueModel')
    out = Path('cohort')
    out.mkdir()
    results = out/'comparisons'
    results.mkdir()
    groups = {}
    for root, row in zip(roots, records):
        sample = row['sample_id']
        (results/sample).mkdir()
        shutil.copyfile(root/'results'/sample/(sample+'.comp.tsv'), results/sample/(sample+'.comp.tsv'))
        group = row['league_group']
        if group != 'EXCLUDED':
            groups.setdefault(group, []).append(sample)
    all_samples = out/'all_samples.txt'
    all_samples.write_text(''.join(s+'\n' for s in ids))
    aggregate(all_samples, results, out/'all.comparisons.tsv', args.allow_empty_comparisons)
    for group, samples in sorted(groups.items()):
        folder = (out/group).resolve()
        folder.mkdir()
        sample_list = folder/'samples.txt'
        sample_list.write_text(''.join(s+'\n' for s in samples))
        comparisons = folder/'comparisons.tsv'
        aggregate(sample_list, results, comparisons, args.allow_empty_comparisons)
        with (folder/'league.log').open('w') as log:
            subprocess.run([sys.executable, str(Path(__file__).resolve().parents[1]/'PhylogicNDT.py'),
                'LeagueModel','--cohort',group,'--comparison_fn',str(comparisons),
                '--final_sample_list',str(sample_list),'--n_perms',str(args.perms),
                '--n_seasons',str(args.seasons),'--n_jobs',str(args.jobs),
                '--perm_chunk_size','10','--percent_subset','0.8',
                '--min_event_prevalence','0.05','--seed',str(args.seed)]
                + [a for name in CAPS if getattr(args,name) is not None
                   for a in ('--'+name,str(getattr(args,name)))]
                + [a for name in TEXTS if getattr(args,name) for a in ('--'+name,getattr(args,name))],
                cwd=folder, stdout=log, stderr=subprocess.STDOUT, check=True)
    no_pairs = json.loads((out/'all.comparisons.audit.json').read_text())['samples_without_comparisons']
    (out/'cohort_validation.json').write_text(json.dumps(dict(completed_samples=len(ids),
        samples_without_comparisons=dict(zip(no_pairs, [next(r['league_group'] for r in records if r['sample_id']==x) for x in no_pairs])),
        groups={k:len(v) for k,v in groups.items()},
        excluded_from_league=sum(r['league_group']=='EXCLUDED' for r in records)), indent=2)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ['expected','perms','seasons','jobs','seed']:
        parser.add_argument('--'+name, type=int, required=True)
    for name in CAPS:
        parser.add_argument('--'+name, type=int, default=None, help='LeagueModel cap on displayed events; 0 removes that class (default: LeagueModel CLI default)')
    parser.add_argument('--highlight_events', default=None, help="LeagueModel axis labels drawn in blue: 'event=Label;event2=Label 2'")
    parser.add_argument('--event_groups', default=None, help="LeagueModel: pool the point mutations of several genes, 'LABEL=GENE1,GENE2;LABEL2=GENE3'")
    parser.add_argument('--exclude_snv_genes', default=None, help="LeagueModel: comma-separated genes whose point-mutation events are dropped")
    parser.add_argument('--figure_note', default=None, help='LeagueModel: short grey note at the bottom right of the figures')
    parser.add_argument('--allow_empty_comparisons', action='store_true',
                        help='keep specimens with <2 timeable events in the denominator without pairs; listed in cohort_validation.json')
    run(parser.parse_args())
