"""Pan-genes from GFF3 files that share gene ids, with each gene's presence.

    orthologs2jbrowse pangenes --anchor Col-0 -o pangenes.blocks \\
        Col-0=col0.gff3.gz Ler-0=ler0.gff3.gz Cvi-0=cvi0.gff3.gz

Each NAME=GFF3 is one genome. A gene is the same pan-gene in every genome
whose annotation gives it the same id (`--key`, the gene's `ID=` by default),
as a harmonized pan-genome annotation does, or one annotation lifted onto each
assembly by Liftoff. Nothing is aligned: the ids are the join.

A pan-gene's presence is the number of genomes carrying it. It is core in
every genome, private in one, and dispensable in between. An id names one
locus per genome, so an id at two loci of one genome stops the run.

A NAME= with no path warns and leaves that genome out.

Writes, beside the table:

- the `.blocks` table, a row per pan-gene two or more genomes share and a
  column per genome (`.` where the genome lacks it), then the presence and
  class columns, which the track's `attributeColumns` names `presence` and
  `pangene`; a private gene links no two genomes, so it has no row, and keeps
  its class in the GFF3 and the matrix
- NAME.bed for each genome, placing its genes by id
- NAME.pangenes.gff3 for each genome, its GFF3 with `presence=` and `pangene=`
  added to each gene, so a gene track or the multi-way lanes color by class
- the table name with `.pav.bed` for its `.blocks`: on the anchor's genes, one
  line per genome with a `sample` and a `state` of present or absent, the rows
  of a presence/absence matrix

The column order printed on stdout is the order the JBrowse track's
genomeColumns has to list the genomes in, each with its BED.
"""
import argparse
import os
import sys

from orthologs2jbrowse.symbols import attr, open_text

CLASSES = ('core', 'dispensable', 'private')


def read_genes(path, key, gene_types):
    genes = {}
    repeated = {}
    with open_text(path) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if line[0] != '#' and len(f) >= 9 and f[2] in gene_types:
                gid = attr(f[8], key)
                place = (f[0], int(f[3]) - 1, int(f[4]), f[6])
                if gid in genes:
                    repeated.setdefault(gid, [genes[gid]]).append(place)
                elif gid:
                    genes[gid] = place
    return genes, repeated


def locus(place):
    ref, start, end, _ = place
    return f'{ref}:{start + 1}-{end}'


def parse_genomes(p, specs):
    paths = {}
    for spec in specs:
        if '=' not in spec:
            p.error(f'{spec}: a genome is NAME=GFF3')
        name, path = spec.split('=', 1)
        if not name:
            p.error(f'{spec}: a genome needs a NAME before the =')
        if name in paths:
            p.error(f'{name}= is given twice')
        if not path:
            sys.stderr.write(f'warning: {name}= names no GFF3; left out\n')
        elif not os.path.exists(path):
            p.error(f'{name}: no such file {path}')
        paths[name] = path
    return {name: path for name, path in paths.items() if path}


def pangene_class(presence, genomes):
    return 'core' if presence == genomes else 'private' if presence == 1 else 'dispensable'


def presence_of(columns):
    counts = {}
    for genes in columns.values():
        for gid in genes:
            counts[gid] = counts.get(gid, 0) + 1
    return counts


def row_order(columns, anchor):
    def by_place(genes):
        return sorted(genes, key=lambda gid: (genes[gid][0], genes[gid][1], gid))

    seen = set()
    order = []
    for name in [anchor, *(n for n in columns if n != anchor)]:
        for gid in by_place(columns[name]):
            if gid not in seen:
                seen.add(gid)
                order.append(gid)
    return order


def blocks_rows(columns, anchor, counts):
    genomes = len(columns)
    return [
        [*(gid if gid in genes else '.' for genes in columns.values()),
         str(counts[gid]), pangene_class(counts[gid], genomes)]
        for gid in row_order(columns, anchor)
        if counts[gid] > 1
    ]


def pav_rows(columns, anchor, counts):
    genomes = len(columns)
    anchor_genes = columns[anchor]
    return [
        [ref, str(start), str(end), gid, str(counts[gid]), strand, name,
         'present' if gid in genes else 'absent', pangene_class(counts[gid], genomes)]
        for gid, (ref, start, end, strand) in sorted(
            anchor_genes.items(), key=lambda item: (item[1][0], item[1][1], item[0]))
        for name, genes in columns.items()
    ]


def annotate_gff(src, dst, key, gene_types, counts, genomes):
    with open_text(src) as fh, open(dst, 'w') as out:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            gid = len(f) >= 9 and line[0] != '#' and f[2] in gene_types and attr(f[8], key)
            if gid and gid in counts:
                f[8] = f'{f[8].rstrip(";")};presence={counts[gid]};pangene={pangene_class(counts[gid], genomes)}'
                out.write('\t'.join(f) + '\n')
            else:
                out.write(line)


def write_tsv(path, rows, header=None):
    with open(path, 'w') as out:
        if header:
            out.write('#' + '\t'.join(header) + '\n')
        for row in rows:
            out.write('\t'.join(row) + '\n')


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('genomes', nargs='+', metavar='NAME=GFF3', help='a genome, a column of the table')
    p.add_argument('--anchor', required=True, help='the genome whose genes come first and place the .pav.bed')
    p.add_argument('-o', '--out', required=True, help='the .blocks table to write')
    p.add_argument('--out-dir', default='.', help='where each NAME.bed and NAME.pangenes.gff3 is written')
    p.add_argument('--key', default='ID', help='the gene attribute every genome shares for one pan-gene')
    p.add_argument('--type', dest='gene_types', action='append',
                   help="feature types that are genes, repeatable; default 'gene'")
    a = p.parse_args(argv)
    gene_types = set(a.gene_types or ['gene'])
    paths = parse_genomes(p, a.genomes)
    if a.anchor not in paths:
        p.error(f'--anchor {a.anchor} is none of the genomes with a GFF3')
    columns = {}
    for name, path in paths.items():
        genes, repeated = read_genes(path, a.key, gene_types)
        if repeated:
            gid, places = next(iter(repeated.items()))
            p.error(f'{name}: {len(repeated)} {a.key} value(s) name more than one locus, '
                    f'{gid} at {", ".join(map(locus, places))}; a .blocks cell and its BED '
                    f'line place one locus per genome, so give each copy its own {a.key}')
        if not genes:
            p.error(f'{name}: no {"/".join(sorted(gene_types))} feature has a {a.key}= attribute')
        columns[name] = genes
    counts = presence_of(columns)
    os.makedirs(a.out_dir, exist_ok=True)
    write_tsv(a.out, blocks_rows(columns, a.anchor, counts))
    stem = a.out[:-len('.blocks')] if a.out.endswith('.blocks') else a.out
    write_tsv(f'{stem}.pav.bed', pav_rows(columns, a.anchor, counts),
              ['chrom', 'start', 'end', 'name', 'presence', 'strand', 'sample', 'state', 'pangene'])
    for name, genes in columns.items():
        write_tsv(os.path.join(a.out_dir, f'{name}.bed'),
                  ([ref, str(s), str(e), gid, '0', strand] for gid, (ref, s, e, strand) in
                   sorted(genes.items(), key=lambda item: (item[1][0], item[1][1], item[0]))))
        annotate_gff(paths[name], os.path.join(a.out_dir, f'{name}.pangenes.gff3'),
                     a.key, gene_types, counts, len(columns))
    tally = {c: sum(1 for n in counts.values() if pangene_class(n, len(columns)) == c) for c in CLASSES}
    sys.stderr.write(f'{len(counts)} pan-genes over {len(columns)} genomes: '
                     + ', '.join(f'{tally[c]} {c}' for c in CLASSES) + '\n')
    print('\t'.join(columns))


if __name__ == '__main__':
    main()
