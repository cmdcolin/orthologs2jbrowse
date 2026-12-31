"""Convert an OrthoFinder `Orthogroups.tsv` into the MCScanBlocksAdapter table
JBrowse loads as an N-genome synteny track.

Orthogroups.tsv is already one row per orthogroup and one column per genome. It
needs the header and the leading `Orthogroup` id column dropped, each cell
reduced to a gene id, and an empty cell marked `.`. OrthoFinder 3's
`MCL_Orthogroups.tsv` (what `-og` writes) has the same shape, and so does 2.5's
`Phylogenetic_Hierarchical_Orthogroups/N0.tsv` once its three id columns (HOG,
OG, gene tree clade) are dropped. 2.5 recommends N0.tsv over its own
Orthogroups.tsv; from 3.1 a full run's Orthogroups.tsv holds those orthogroups.

**Columns come out in `--bed` order.** OrthoFinder orders its columns by
proteome file name, so durum, emmer, tauschii, urartu, wheat however the genomes
were listed. The table is written with the `--bed` columns first, in the order
the arguments give, then any column without one in the file's order, so
`blockAssemblies` and `bedLocations` are the list the caller already wrote. The
order is also printed on stdout.

**A duplicated gene becomes several rows, not one arbitrary choice.** A cell
holds every gene of that genome in the orthogroup, and a link is one gene to one
gene, so a cell with two genes has no single correct answer. Taking the first
one listed picks by whatever order OrthoFinder wrote and hides the duplication,
which in a polyploid is the thing worth seeing: one rice gene against two maize
copies should draw two ribbons. So `--pick expand` (the default) emits one row
per copy. Rows are index-paired across columns rather than multiplied out, so
an orthogroup costs rows equal to its largest cell, not their product. A pair
with one gene on either side gets every link; between two duplicated columns
(wheat's A, B and D against durum's A and B) the copies pair by OrthoFinder's
listing order, which says nothing about which copies correspond, so about half
those links join different subgenomes. A cell with more than `--max-copies`
genes is a gene family rather than a duplication and is left empty; 0 keeps
every cell.

Each expanded row carries the un-duplicated columns' genes too, since the later
copies would otherwise have nothing to link to, so a pair not touching the
duplication is named once per row. `MCScanBlocksAdapter` draws a gene pair once
however many rows name it, which is where that is settled.

`--pick single` empties any multi-gene cell instead, for a strictly one-to-one
table; `--pick first` is the arbitrary choice, if you want the coverage.

`--paint FILE` adds two columns after the gene columns, a group and a color,
from a tab-separated gene-to-group table (gene id, group, and optionally a CSS
color; `#` lines are comments). A row takes the group of its anchor gene, the
one in the first column (the first `--bed` genome), so every row an orthogroup
expands into says the same thing; a row whose anchor gene the table does not
name, or has no anchor gene, gets `.`, as does a group the table gives no
color. An id matches as written or as OrthoFinder spells it, on either side.
Name the two columns in the track's `attributeColumns`, such as `["muller",
"color"]`, and the synteny view colors by the first with the second's colors.

`--homology A:B=FILE` also writes every A-B gene pair an orthogroup holds, the
product of the two cells rather than the index-paired rows, as MCScanX_h's
`.homology` input. MCScanX_h then chains the pairs that keep their order;
between two polyploids the homoeologs keep theirs too, so it chains every copy
rather than picking one.

`--bed NAME=FILE` reports what share of each column's ids the BED resolves and
drops the rest. OrthoFinder ids come from the protein FASTA headers, so they are
whatever those headers led with, and a table whose ids resolve nowhere loads
without an error and draws nothing. That is the failure this makes visible: a
column resolving none of its ids is an id mismatch rather than a biological
result, so it exits non-zero instead of writing a table with one dead genome in
it. The share needs both numbers to be readable, which is why a column with no
`--bed` is reported as unchecked rather than as a count that looks the same.

OrthoFinder writes a gene id with `_` for each character a tree or a table
cannot hold (its `clean_name`: 3.x replaces whitespace and `: ; ( ) , [ ] = ' "`,
2.5 only `: , ( )`), so NCBI's `E(spl)m2-BFM` is `E_spl_m2-BFM` in its
results. Each id is looked up as written and as OrthoFinder spells it, and the
table carries the BED's own spelling, which is the one the adapter reads.

Requires: python3 only.
Usage:
  orthologs2jbrowse orthofinder Orthogroups.tsv -o rice.blocks \\
      [--assembly rice.pep=rice] [--bed rice=rice.bed] [--pick single] \\
      [--homology rice:maize=rice.maize.homology] [--paint groups.tsv]
"""

import argparse
import gzip
import os
import re
import sys


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def parse_kv(values, what):
    for v in values:
        if "=" not in v:
            sys.exit(f"--{what} wants KEY=VALUE, got {v!r}")
    pairs = dict(v.split("=", 1) for v in values)
    if len(pairs) < len(values):
        sys.exit(f"--{what} is given twice for one KEY: {' '.join(values)}")
    return pairs


ORTHOFINDER_UNSAFE = re.compile(r"""[\s\x00-\x1f\x7f-\x9f:;(),\[\]='"]""")


def read_bed_names(path):
    """{id as OrthoFinder may write it: column 4 of the BED}.

    Stripped, and the line ending taken off before the split: only the last
    field carries the newline, so a BED with the four required columns and no
    score/strand put it on the name and resolved every id in that column to
    nothing, which is the exact failure this check exists to report."""
    names = {}
    with opener(path) as fh:
        for line in fh:
            if not line.startswith(("#", "track ", "browser ")):
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) > 3 and fields[3].strip():
                    name = fields[3].strip()
                    names.setdefault(ORTHOFINDER_UNSAFE.sub("_", name), name)
                    names[name] = name
    return names


def id_columns(header):
    """How many leading columns name the orthogroup rather than a genome:
    `Orthogroup` in Orthogroups.tsv, `HOG OG Gene Tree Parent Clade` in N0.tsv."""
    return 3 if header[:1] == ["HOG"] else 1


def column_order(columns, bed_files):
    """Indices into the file's columns: the --bed columns in argument order,
    then the rest as the file has them."""
    first = [columns.index(name) for name in bed_files]
    return first + [i for i in range(len(columns)) if i not in first]


def read_paint(path):
    """{gene id, as written and as OrthoFinder spells it: (group, color)}."""
    groups = {}
    with opener(path) as fh:
        for line in fh:
            fields = [f.strip() for f in line.rstrip("\r\n").split("\t")]
            if (len(fields) > 1 and fields[0] and fields[1]
                    and not fields[0].startswith("#")):
                value = (fields[1], fields[2] if len(fields) > 2 and fields[2] else ".")
                groups.setdefault(ORTHOFINDER_UNSAFE.sub("_", fields[0]), value)
                groups[fields[0]] = value
    return groups


def paint_columns(row, groups):
    """[group, color] of the row's anchor gene, the first column's."""
    anchor = row[0]
    return list(groups.get(anchor) or groups.get(ORTHOFINDER_UNSAFE.sub("_", anchor))
                or (".", "."))


def column_names(header, assemblies):
    """The genome per column. OrthoFinder names a column after the proteome file
    it read, so `rice.pep` and `rice.pep.fa` both mean rice; the extensions come
    off and --assembly renames what is left. Columns that would come out alike,
    as `B73.v4` and `B73.v5` do, keep the name the file gives them."""
    raws = [raw.strip() for raw in header]
    out = []
    for name in raws:
        while os.path.splitext(name)[1]:
            name = os.path.splitext(name)[0]
        out.append(name)
    out = [assemblies.get(raw, assemblies.get(name, name))
           for raw, name in zip(raws, out)]
    return [raw if out.count(name) > 1 and raw not in assemblies else name
            for raw, name in zip(raws, out)]


def cell_genes(cell, known, max_copies):
    """The gene ids a cell offers, and whether --max-copies is what emptied it.

    A cell its BED resolved to nothing comes back empty too, and is not worth
    counting: the per-column placement share below already reports that one."""
    genes = [g.strip() for g in cell.split(",") if g.strip()]
    if known is not None:
        genes = [known[g] for g in genes if g in known]
    return ([], True) if max_copies and len(genes) > max_copies else (genes, False)


def orthogroup_rows(cells, pick, max_copies, beds, counts=None):
    """The table rows one orthogroup contributes."""
    picked = [cell_genes(c, beds[i], max_copies) for i, c in enumerate(cells)]
    copies = [genes for genes, _ in picked]
    if counts is not None:
        counts["families"] += sum(1 for _, family in picked if family)
    if pick == "first":
        copies = [g[:1] for g in copies]
    elif pick == "single":
        copies = [g if len(g) == 1 else [] for g in copies]
    width = max((len(g) for g in copies), default=0)
    # index-paired, so a column with one gene repeats it against each copy in
    # the duplicated column rather than multiplying the row count out
    rows = [[g[i % len(g)] if g else "." for g in copies] for i in range(width)]
    return [r for r in rows if sum(g != "." for g in r) > 1]


def homology_pairs(cells, pairs, max_copies, beds):
    """{(a, b): [(gene_a, gene_b), ...]} for each requested column pair."""
    genes = [cell_genes(c, beds[i], max_copies)[0] for i, c in enumerate(cells)]
    return {(a, b): [(x, y) for x in genes[a] for y in genes[b]]
            for a, b in pairs}


def build_rows(lines, columns, pick, beds, max_copies, pairs=(), order=None,
               lead=1):
    """([row, ...], seen, resolved, counts) from an Orthogroups.tsv body.

    `seen` and `resolved` are per column and hold DISTINCT gene ids: the ids the
    table offers, and the subset its BED places. Counting output cells instead
    over-reports, because `expand` repeats a single-copy gene once per copy of
    the duplicated column beside it, and gives a bare number with nothing to
    read it against — the share is the diagnostic, so both halves are kept."""
    rows = []
    seen = [set() for _ in columns]
    resolved = [set() for _ in columns]
    counts = {"orthogroups": 0, "expanded": 0, "families": 0}
    homology = {pair: [] for pair in pairs}
    for line in lines:
        # padded AND truncated to the header's width: `beds` has one entry per
        # column, so a stray cell on a wider row indexes past the end of it
        cells = line.rstrip("\n").split("\t")[lead:]
        cells = [cells[i] if i < len(cells) else ""
                 for i in (order or range(len(columns)))]
        counts["orthogroups"] += 1
        for i, cell in enumerate(cells):
            for gene in (g.strip() for g in cell.split(",")):
                if gene:
                    seen[i].add(gene)
                    if beds[i] is None or gene in beds[i]:
                        resolved[i].add(gene)
        new = orthogroup_rows(cells, pick, max_copies, beds, counts)
        counts["expanded"] += len(new) > 1
        rows += new
        for pair, found in homology_pairs(cells, pairs, max_copies, beds).items():
            homology[pair] += found
    return rows, seen, resolved, counts, homology


def report_columns(columns, bed_files, seen, resolved):
    """The per-column line to read before loading anything, and the columns that
    are an id mismatch rather than a result.

    A column whose BED places none of its ids still loads: the other columns
    resolve, so the track draws and only that genome's bands are empty. Nothing
    downstream can tell that from a genome with no orthologs here, so it is
    settled at the one point that can see both numbers."""
    lines = []
    dead = []
    for i, column in enumerate(columns):
        if column not in bed_files:
            lines.append(f"  {column}: {len(seen[i])} ids, unchecked "
                         f"(pass --bed {column}=FILE)")
            continue
        total, kept = len(seen[i]), len(resolved[i])
        share = f"{kept * 100 // total}%" if total else "no ids"
        lines.append(f"  {column}: {kept}/{total} ids ({share}) placed by "
                     f"{bed_files[column]}")
        if total and not kept:
            dead.append(column)
    return "\n".join(lines), dead


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("orthogroups", help="OrthoFinder Orthogroups.tsv (plain or .gz)")
    p.add_argument("-o", "--out", required=True, help="output .blocks table")
    p.add_argument("--assembly", action="append", default=[], metavar="COLUMN=NAME",
                   help="rename an OrthoFinder column to its JBrowse assembly")
    p.add_argument("--bed", action="append", default=[], metavar="NAME=FILE",
                   help="that column's BED, to check the ids resolve")
    p.add_argument("--pick", choices=["expand", "single", "first"], default="expand",
                   help="what a multi-gene cell contributes: a row per copy "
                        "(default), nothing, or the first gene listed")
    p.add_argument("--homology", action="append", default=[], metavar="A:B=FILE",
                   help="also write every A-B gene pair within an orthogroup to "
                        "FILE, as MCScanX_h input")
    p.add_argument("--paint", metavar="FILE",
                   help="gene id, group and optional color per line; adds a "
                        "group column and a color column to each row")
    p.add_argument("--max-copies", type=int, default=4, metavar="N",
                   help="a cell with more genes than this is a gene family, "
                        "and contributes nothing; 0 keeps every cell")
    args = p.parse_args()

    assemblies = parse_kv(args.assembly, "assembly")
    bed_files = parse_kv(args.bed, "bed")
    with opener(args.orthogroups) as fh:
        full_header = fh.readline().rstrip("\n").split("\t")
        lead = id_columns(full_header)
        header = full_header[lead:]
        known = set(column_names(header, {})) | {h.strip() for h in header}
        for name in assemblies:
            if name not in known:
                sys.exit(f"--assembly {name!r} is not one of the columns {sorted(known)}")
        file_columns = column_names(header, assemblies)
        if len(set(file_columns)) < len(file_columns):
            sys.exit(f"two columns have one assembly name: {file_columns}")
        for name in bed_files:
            if name not in file_columns:
                sys.exit(f"--bed {name!r} is not one of the columns {file_columns}")
        order = column_order(file_columns, bed_files)
        columns = [file_columns[i] for i in order]
        homology_files = {}
        for key, path in parse_kv(args.homology, "homology").items():
            a, _, b = key.partition(":")
            if a not in columns or b not in columns:
                sys.exit(f"--homology {key!r} names a column not in {columns}")
            homology_files[(columns.index(a), columns.index(b))] = path
        beds = [read_bed_names(bed_files[c]) if c in bed_files else None
                for c in columns]
        # the header is already consumed, so the rest of the handle is the body
        rows, seen, resolved, counts, homology = build_rows(
            fh, columns, args.pick, beds, args.max_copies, homology_files, order,
            lead)

    placed, dead = report_columns(columns, bed_files, seen, resolved)
    if dead:
        sys.exit(f"genes placed per column:\n{placed}\n\n"
                 f"{', '.join(dead)}: the BED places none of the ids this "
                 f"column holds, which is an id mismatch and not a biological "
                 f"result. OrthoFinder takes an id from the first token of a "
                 f"protein FASTA header; BED column 4 has to carry that same "
                 f"id byte for byte. Nothing downstream can report this - the "
                 f"other columns resolve, so the track loads and only this "
                 f"genome's bands are empty.")

    groups = read_paint(args.paint) if args.paint else None
    out_rows = rows if groups is None else [r + paint_columns(r, groups) for r in rows]
    with open(args.out, "w") as fh:
        fh.writelines("\t".join(r) + "\n" for r in out_rows)
    for pair, path in homology_files.items():
        with open(path, "w") as fh:
            fh.writelines(f"{x}\t{y}\n" for x, y in homology[pair])

    # a threshold below the ploidy in the set empties the cells the table exists
    # to show, and an emptied cell reads as a genome with fewer orthologs
    families = (f", {counts['families']} dropped as a gene family (a cell with "
                f"more than {args.max_copies} copies)" if counts["families"]
                else "")
    print(f"wrote {args.out}: {len(rows)} rows from {counts['orthogroups']} "
          f"orthogroups, {counts['expanded']} of which hold a duplicated gene "
          f"and became several rows{families}\ngenes placed per column:\n{placed}\n"
          f"blockAssemblies: {columns}", file=sys.stderr)
    if groups is not None:
        painted = sum(r[len(columns)] != "." for r in out_rows)
        print(f"painted {painted}/{len(out_rows)} rows from {args.paint}; name the "
              f"two added columns in attributeColumns, e.g. [\"group\", \"color\"]",
              file=sys.stderr)
    # The one line on stdout: the column order, the --bed order first, for a
    # caller building blockAssemblies/bedLocations.
    print(" ".join(columns))


if __name__ == "__main__":
    main()
