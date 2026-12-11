#!/usr/bin/env python3
"""compPASS v1.0 - build a gene reference (the GENEREF table) from any GTF annotation.

One transcript is chosen per gene: MANE_Select > Ensembl_canonical > longest 'basic' transcript > longest
transcript. Genes shorter than --min-length (default 2000 bp, as in the shipped hg38 reference) are dropped.
The output has the columns CHROMOSOME START_POS END_POS STRAND GENE OVERLAP (0-based start), which
scripts/make_segmented_bed.sh turns into the four compPASS windows (run the pipeline with -g FILE -r T).
Chromosome names without a 'chr' prefix (Ensembl style) are prefixed, because the segmenter expects it.
OVERLAP is Y when the chosen transcript overlaps another gene in the output (either strand), else N.

Usage:
  python3 make_gene_reference_from_gtf.py --gtf annotation.gtf.gz --out references/my_genes.tsv \
      [--min-length 2000] [--gene-types protein_coding,lncRNA] [--exclude-chroms chrM]
"""
import argparse, gzip, re, sys
from collections import defaultdict

ATTR = re.compile(r'(\S+) "([^"]*)"')


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-length", type=int, default=2000)
    ap.add_argument("--gene-types", default="", help="comma-separated gene_type/gene_biotype values to keep (default: all)")
    ap.add_argument("--exclude-chroms", default="chrM", help="comma-separated chromosomes to drop (default chrM)")
    a = ap.parse_args()
    keep_types = set(t for t in a.gene_types.split(",") if t)
    drop = set(c for c in a.exclude_chroms.split(",") if c)

    tx = {}                                   # transcript_id -> record
    with opener(a.gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "transcript":
                continue
            attrs = defaultdict(list)
            for k, v in ATTR.findall(f[8]):
                attrs[k].append(v)
            gtype = (attrs.get("gene_type") or attrs.get("gene_biotype") or [""])[0]
            if keep_types and gtype not in keep_types:
                continue
            chrom = f[0] if f[0].startswith("chr") else ("chrM" if f[0] in ("MT", "M") else "chr" + f[0])
            if chrom in drop:
                continue
            tags = set(attrs.get("tag", []))
            tid = (attrs.get("transcript_id") or [f"{chrom}:{f[3]}-{f[4]}"])[0]
            gid = (attrs.get("gene_id") or [tid])[0]
            name = (attrs.get("gene_name") or attrs.get("gene") or [gid])[0]
            start, end = int(f[3]) - 1, int(f[4])
            rank = 3 if "MANE_Select" in tags else 2 if "Ensembl_canonical" in tags else 1 if "basic" in tags else 0
            tx[tid] = dict(gid=gid, name=name, chrom=chrom, start=start, end=end, strand=f[6], rank=rank)
    if not tx:
        sys.exit("no transcript records found (the GTF needs 'transcript' feature lines)")

    best = {}
    for t in tx.values():
        b = best.get(t["gid"])
        key = (t["rank"], t["end"] - t["start"])
        if b is None or key > (b["rank"], b["end"] - b["start"]):
            best[t["gid"]] = t
    genes = [g for g in best.values() if g["end"] - g["start"] >= a.min_length and g["strand"] in "+-"]

    # unique names: gene symbols shared by several gene_ids get the gene_id appended
    count = defaultdict(int)
    for g in genes:
        count[g["name"]] += 1
    for g in genes:
        if count[g["name"]] > 1:
            g["name"] = f"{g['name']}|{g['gid']}"

    # overlap flag (sweep per chromosome)
    by_chr = defaultdict(list)
    for g in genes:
        by_chr[g["chrom"]].append(g)
    for lst in by_chr.values():
        lst.sort(key=lambda g: g["start"])
        max_end, max_idx = -1, None
        for i, g in enumerate(lst):
            g.setdefault("ov", False)
            if g["start"] < max_end:
                g["ov"] = True
                lst[max_idx]["ov"] = True
            if g["end"] > max_end:
                max_end, max_idx = g["end"], i

    with open(a.out, "w") as out:
        out.write("CHROMOSOME\tSTART_POS\tEND_POS\tSTRAND\tGENE\tOVERLAP\n")
        for chrom in sorted(by_chr):
            for g in by_chr[chrom]:
                out.write(f"{chrom}\t{g['start']}\t{g['end']}\t{g['strand']}\t{g['name']}\t{'Y' if g['ov'] else 'N'}\n")
    n_mane = sum(g["rank"] == 3 for g in genes)
    print(f"wrote {len(genes)} genes (>= {a.min_length} bp; {n_mane} MANE Select) to {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
