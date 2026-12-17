"""Run one explicitly mapped specimen in an isolated Nextflow task directory."""
import argparse
import base64
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys

from prepare_sash_purple import prepare


CORE = Path(__file__).resolve().parents[1]


def run(args):
    meta = json.loads(base64.b64decode(args.meta))
    sample = meta['sample_id']
    root = Path(sample + '.run').resolve()
    root.mkdir()
    paths = dict(vcf_path=Path(args.vcf).resolve(), cn_path=Path(args.cn).resolve(),
                 purity_path=Path(args.purity).resolve())
    for field, path in paths.items():
        expected = meta.get(field.replace('_path', '_sha256'))
        if expected and hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError('Input checksum mismatch: ' + field)
    manifest = root/'manifest.tsv'
    row = {k: meta.get(k, '') for k in ['sample_id', 'sex', 'vcf_sample']}
    row.update({k: str(v) for k, v in paths.items()})
    with manifest.open('w') as f:
        writer = csv.DictWriter(f, fieldnames=list(row), delimiter='\t')
        writer.writeheader()
        writer.writerow(row)
    results = root/'results'
    prepare(manifest, root/'input', str(results))
    output = results/sample
    output.mkdir(parents=True)
    common = ['-i', sample, '--genome_build', 'hg38', '--seed', str(args.seed),
              '--driver_genes_file', str(Path(args.drivers).resolve()),
              '--cn_peaks', str(Path(args.peaks).resolve())]
    if args.focal_gene_level:
        common.append('--focal_gene_level')
    reuse = {name: Path(getattr(args, 'reuse_'+name)).resolve() for name in ('cluster_ccf', 'mut_ccf')
             if getattr(args, 'reuse_'+name) and not Path(getattr(args, 'reuse_'+name)).name.startswith('NO_')}
    if reuse and set(reuse) != {'cluster_ccf', 'mut_ccf'}:
        raise ValueError('Reuse needs both --reuse_cluster_ccf and --reuse_mut_ccf')
    stages = [
        ('Cluster', ['--maf_input_type','calc_ccf','--seg_input_type','alleliccapseg',
                     '--use_indels','--n_iter',str(args.iterations)]),
        ('Timing', ['--comparison_method','original'])]
    if reuse:
        # Timing-only: keep the validated Cluster posterior of an earlier run unchanged.
        for name, suffix in (('cluster_ccf', 'cluster_ccfs.txt'), ('mut_ccf', 'mut_ccfs.txt')):
            target = output/(sample+'.'+suffix)
            target.write_bytes(reuse[name].read_bytes())
            meta.setdefault('reused_cluster_sha256', {})[suffix] = hashlib.sha256(target.read_bytes()).hexdigest()
        stages = stages[1:]
    for stage, extra in stages:
        sif = root/'input'/(stage.lower()+'_sif')/(sample+'.sif')
        with (output/(stage.lower()+'.log')).open('w') as log:
            subprocess.run([sys.executable, str(CORE/'PhylogicNDT.py'), stage,
                            '-sif', str(sif), *common, *extra], cwd=output,
                           stdout=log, stderr=subprocess.STDOUT, check=True)
    for suffix in ['mut_ccfs.txt', 'cluster_ccfs.txt', 'comp.tsv', 'timing.tsv']:
        path = output/(sample+'.'+suffix)
        if not path.is_file() or not path.stat().st_size:
            raise ValueError('Missing output: '+str(path))
    (root/'run_metadata.json').write_text(json.dumps(meta, indent=2)+'\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ['meta','vcf','cn','purity','drivers','peaks']:
        parser.add_argument('--'+name, required=True)
    parser.add_argument('--focal_gene_level', action='store_true')
    parser.add_argument('--reuse_cluster_ccf', default='')
    parser.add_argument('--reuse_mut_ccf', default='')
    parser.add_argument('--iterations', type=int, required=True)
    parser.add_argument('--seed', type=int, required=True)
    try:
        run(parser.parse_args())
    except subprocess.CalledProcessError as error:
        code = error.returncode
        raise SystemExit(128 - code if code < 0 else code) from error


if __name__ == '__main__':
    main()
