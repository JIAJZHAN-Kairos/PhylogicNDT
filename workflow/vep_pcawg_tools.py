"""Protein-change annotation of PCAWG-derived Phylogic mutation tables (sites -> VEP -> patch).

The PCAWG consensus calls reach the pipeline as VCFs that carry only a gene symbol (``PCGR_CSQ=Allele|SYMBOL``).
Timing keeps a driver-gene point mutation as an event only when the mutation has a non-synonymous protein change,
so every PCAWG donor lost all of its SNV events.  This module fills the gap without touching any number:

  sites  - unique (chrom, pos, ref, alt) over the donors' ``*.mut_ccfs.txt`` files -> a sites-only VCF for VEP
  patch  - VEP tab output -> ``Hugo_Symbol`` / ``Protein_change`` of each mut_ccfs file (every other column is
           copied byte for byte), plus a per-donor QC table and the list of annotated protein changes

Selection among a variant's transcripts mirrors ``workflow/prepare_sash_purple.py:gene_annotation`` (PCGR route
used for the other donors): a real protein change first, then impact, then MANE Select / canonical.
Synonymous (``p.Xxx12=``) and protein-less consequences stay blank, as on that route.
"""
import argparse
import csv
import gzip
import io
import re
import sys
from pathlib import Path
from urllib.parse import unquote

KEY = ('Chromosome', 'Start_position', 'Reference_Allele', 'Tumor_Seq_Allele')
IMPACT_RANK = {'HIGH': 0, 'MODERATE': 1, 'LOW': 2, 'MODIFIER': 3}
BASES = re.compile(r'^[ACGTN]+$')
EMPTY = ('', '-', '.')


def chrom_rank(chrom):
    name = chrom[3:] if chrom.lower().startswith('chr') else chrom
    order = {str(i): i for i in range(1, 23)}
    order.update({'X': 23, 'Y': 24, 'M': 25, 'MT': 25})
    return order.get(name, 99), name


def site_key(chrom, pos, ref, alt):
    return f'{chrom}_{pos}_{ref}_{alt}'


def read_table(path):
    with open(path, newline='') as handle:
        reader = csv.reader(handle, delimiter='\t', quoting=csv.QUOTE_NONE)
        header = next(reader)
        return header, list(reader)


def column_index(header, path):
    missing = [name for name in KEY + ('Hugo_Symbol', 'Protein_change') if name not in header]
    if missing:
        raise ValueError(f'{path}: missing columns {missing}')
    return {name: header.index(name) for name in KEY + ('Hugo_Symbol', 'Protein_change')}


def make_sites(paths, out):
    sites, skipped = set(), 0
    for path in paths:
        header, rows = read_table(path)
        idx = column_index(header, path)
        for row in rows:
            chrom, pos, ref, alt = (row[idx[name]] for name in KEY)
            if not (BASES.match(ref) and BASES.match(alt)):
                skipped += 1
                continue
            sites.add((chrom, int(pos), ref, alt))
    ordered = sorted(sites, key=lambda s: (chrom_rank(s[0]), s[1], s[2], s[3]))
    with open(out, 'w') as handle:
        handle.write('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
        for chrom, pos, ref, alt in ordered:
            handle.write(f'{chrom}\t{pos}\t{site_key(chrom, pos, ref, alt)}\t{ref}\t{alt}\t.\t.\t.\n')
    print(f'sites: {len(ordered)} unique, {skipped} skipped (non-ACGTN alleles)', file=sys.stderr)


def protein_of(hgvsp):
    """'ENSP0000..:p.Gly12Asp' (maybe %3D-escaped) -> 'p.Gly12Asp'; synonymous / missing -> ''."""
    text = unquote(hgvsp or '')
    if text in EMPTY:
        return ''
    match = re.search(r'(p\.[^:]+)$', text)
    protein = match.group(1) if match else ''
    return '' if protein.endswith('=') else protein


def rank_of(fields):
    return (0 if fields['protein'] else 1,
            IMPACT_RANK.get(fields.get('IMPACT', ''), len(IMPACT_RANK)),
            0 if fields.get('MANE_SELECT', '') not in EMPTY else 1,
            0 if fields.get('CANONICAL', '') == 'YES' else 1,
            fields.get('Feature', ''))


def read_vep(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    best, names = {}, None
    with opener(path, 'rt') as handle:
        for line in handle:
            if line.startswith('##'):
                continue
            if line.startswith('#'):
                names = line.lstrip('#').rstrip('\n').split('\t')
                continue
            if names is None:
                raise ValueError('VEP output has no #header line')
            fields = dict(zip(names, line.rstrip('\n').split('\t')))
            fields['protein'] = protein_of(fields.get('HGVSp'))
            symbol = fields.get('SYMBOL', '')
            fields['symbol'] = '' if symbol in EMPTY else symbol
            key = fields['Uploaded_variation']
            if key not in best or rank_of(fields) < rank_of(best[key]):
                best[key] = fields
    return best


def patch(vep_path, paths, outdir, qc_path, calls_path):
    best = read_vep(vep_path)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    qc_rows = []
    with gzip.open(calls_path, 'wt') as calls:
        calls.write('sample\tchromosome\tposition\tref\talt\told_symbol\tsymbol\tprotein_change\tconsequence\timpact\ttranscript\n')
        for path in paths:
            path = Path(path)
            header, rows = read_table(path)
            idx = column_index(header, path)
            sample = path.name.split('.')[0]
            stats = dict(sample=sample, rows=len(rows), rows_in_vep=0, with_protein=0, symbol_changed=0)
            for row in rows:
                chrom, pos, ref, alt = (row[idx[name]] for name in KEY)
                hit = best.get(site_key(chrom, pos, ref, alt))
                if hit is None:
                    continue
                stats['rows_in_vep'] += 1
                if not hit['protein']:
                    continue
                stats['with_protein'] += 1
                old = row[idx['Hugo_Symbol']]
                if hit['symbol']:
                    if hit['symbol'] != old:
                        stats['symbol_changed'] += 1
                    row[idx['Hugo_Symbol']] = hit['symbol']
                row[idx['Protein_change']] = hit['protein']
                calls.write('\t'.join([sample, chrom, pos, ref, alt, old, row[idx['Hugo_Symbol']], hit['protein'],
                                       hit.get('Consequence', ''), hit.get('IMPACT', ''), hit.get('Feature', '')]) + '\n')
            with open(path, 'rb') as raw:
                raw.seek(-1, 2)
                final_newline = raw.read(1) == b'\n'
            buffer = io.StringIO()
            writer = csv.writer(buffer, delimiter='\t', quoting=csv.QUOTE_NONE, quotechar=None, lineterminator='\n')
            writer.writerow(header)
            writer.writerows(rows)
            text = buffer.getvalue()
            with open(outdir / path.name, 'w', newline='') as handle:
                handle.write(text if final_newline else text[:-1])   # keep the source's (missing) final newline
            qc_rows.append(stats)
    with open(qc_path, 'w') as handle:
        handle.write('sample\trows\trows_in_vep\twith_protein\tsymbol_changed\n')
        for r in qc_rows:
            handle.write(f"{r['sample']}\t{r['rows']}\t{r['rows_in_vep']}\t{r['with_protein']}\t{r['symbol_changed']}\n")
    total = sum(r['with_protein'] for r in qc_rows)
    print(f'patched {len(qc_rows)} tables; {total} rows received a protein change', file=sys.stderr)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('sites')
    s.add_argument('--out', required=True)
    s.add_argument('tables', nargs='+')
    p = sub.add_parser('patch')
    p.add_argument('--vep', required=True)
    p.add_argument('--outdir', required=True)
    p.add_argument('--qc', required=True)
    p.add_argument('--calls', required=True)
    p.add_argument('tables', nargs='+')
    args = parser.parse_args(argv)
    if args.cmd == 'sites':
        make_sites(args.tables, args.out)
    else:
        patch(args.vep, args.tables, args.outdir, args.qc, args.calls)


if __name__ == '__main__':
    main()
