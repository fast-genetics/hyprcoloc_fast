#!/usr/bin/env python3
"""Prepare the inputs of the public campaign from the downloaded tables (01_download.sh).

  02_prepare.py DATA_DIR OUT_DIR [pairs] [many] [cor] [first-last]

DATA_DIR holds gwas/ and gtex/ as 01_download.sh leaves them, and for `cor` the PLINK files of
the 1000 Genomes European panel, one per chromosome (PANEL=prefix, files prefix<chr>.bed/.bim/.fam).
Needs tabix; `cor` needs numpy. The loci are those of loci.tsv beside this script (the 800 GWAS
loci of the coloc_fast campaign); a region is the 250 kb around the middle of a locus.

Three sets of regions, each written as inputs that the original (in R) and hyprcoloc_fast read:

  pairs   one region per locus and gene, for the three genes of the locus with the strongest
          eQTL: the four GWAS and the gene's eQTL in the tissues that have it (5 to 7 traits).
          OUT_DIR/pairs.tsv.gz: a long table (region, snp, trait, beta, se).
  many    one region per locus: the four GWAS and every gene and tissue whose eQTL table covers
          at least 90% of the region's variants (tens of traits). OUT_DIR/many.tsv.gz.
  cor     one region per locus: the four GWAS, on the variants of the 100 kb around the middle
          that the panel has, with the LD matrix of the panel. OUT_DIR/cor/<n>.{betas,ses,ld}.tsv,
          OUT_DIR/cor.regions.tsv, OUT_DIR/cor.long.tsv.gz (the same regions as a long table),
          and OUT_DIR/traitcor.tsv: the correlation of the four GWAS's Z scores over the
          variants of chromosome 22 where every |Z| is below 1.96.

Effects are aligned: an eQTL effect is that of the alternative allele; a GWAS effect is turned
to the same allele, and a variant whose alleles do not fit is left out of that trait. A
variant is named chr_pos_ref_alt (for `cor`: chr_pos_A2_A1 of the panel, the effect is of A1)."""
import gzip, os, subprocess, sys

data, out = sys.argv[1], sys.argv[2]
what = [a for a in sys.argv[3:] if a in ("pairs", "many", "cor")] or ["pairs", "many", "cor"]
rng = next((a for a in sys.argv[3:] if "-" in a and a.replace("-", "").isdigit()), None)
here = os.path.dirname(os.path.abspath(__file__))
loci = [l.rstrip("\n").split("\t") for l in open(os.path.join(here, "loci.tsv"))][1:]
if rng: a, b = rng.split("-"); loci = loci[int(a) - 1:int(b)]
GWAS = ["GCST90239658", "GCST90239664", "GCST90239676", "GCST90132314"]          # LDL, triglycerides, total cholesterol, coronary artery disease
TISSUES = [("QTD000116", "adipose"), ("QTD000266", "liver"), ("QTD000356", "blood")]
os.makedirs(out, exist_ok=True)

def tabix(path, chrom, start, end):
    r = subprocess.run(["tabix", path, f"{chrom}:{start}-{end}"], capture_output=True, text=True, check=True)
    return [l.split("\t") for l in r.stdout.split("\n") if l]
def gwas_window(g, chrom, start, end):
    """variant (chr, pos) -> list of (effect allele, other allele, beta text, se text)"""
    d = {}
    for f in tabix(f"{data}/gwas/{g}.h.tsv.gz", chrom, start, end):
        # chromosome base_pair_location effect_allele other_allele beta standard_error ...
        if f[4] in ("NA", "") or f[5] in ("NA", "") or float(f[5]) <= 0: continue
        d.setdefault(int(f[1]), []).append((f[2].upper(), f[3].upper(), f[4], f[5]))
    return d
def neg(t): return t[1:] if t.startswith("-") else "-" + t
def gwas_effect(d, pos, ref, alt):
    """the effect of `alt` at pos, or None"""
    hit = None
    for ea, oa, b, s in d.get(pos, ()):
        if ea == alt and oa == ref: v = (b, s)
        elif ea == ref and oa == alt: v = (neg(b), s)
        else: continue
        if hit is not None: return None          # the variant is there twice
        hit = v
    return hit

def eqtl_window(chrom, start, end):
    """tissue -> gene -> {variant: (beta, se, p)}"""
    res = {}
    for qtd, tissue in TISSUES:
        genes = {}
        for f in tabix(f"{data}/gtex/{qtd}.all.tsv.gz", chrom, start, end):
            # molecular_trait_id chromosome position ref alt variant ma_samples maf pvalue beta se ...
            if f[9] in ("NA", "") or f[10] in ("NA", "") or float(f[10]) <= 0: continue
            genes.setdefault(f[0], {})[(int(f[2]), f[3].upper(), f[4].upper())] = (f[9], f[10], float(f[8]) if f[8] not in ("NA", "") else 1.0)
        res[tissue] = genes
    return res

def window(l, half):
    chrom, s, e = l[1], int(l[2]), int(l[3]); mid = (s + e) // 2
    return chrom, max(1, mid - half), mid + half

if "pairs" in what or "many" in what:
    fp = gzip.open(f"{out}/pairs.tsv.gz", "wt", compresslevel=3) if "pairs" in what else None
    fm = gzip.open(f"{out}/many.tsv.gz", "wt", compresslevel=3) if "many" in what else None
    for f in (fp, fm):
        if f: f.write("region\tsnp\ttrait\tbeta\tse\n")
    for n, l in enumerate(loci):
        chrom, start, end = window(l, 125000)
        gw = {g: gwas_window(g, chrom, start, end) for g in GWAS}
        eq = eqtl_window(chrom, start, end)
        # the variants of the region: those of any eQTL table, which give ref and alt
        variants = sorted({v for genes in eq.values() for d in genes.values() for v in d})
        name = lambda v: f"{chrom}_{v[0]}_{v[1]}_{v[2]}"
        gw_rows = {g: {v: e for v in variants if (e := gwas_effect(gw[g], *v)) is not None} for g in GWAS}
        if fp:
            best = {}
            for tissue, genes in eq.items():
                for gene, d in genes.items():
                    p = min(x[2] for x in d.values()); best[gene] = min(best.get(gene, 1.0), p)
            for gene in sorted(best, key=lambda g: (best[g], g))[:3]:
                region = f"{l[0]}|{gene}"
                for g in GWAS:
                    for v, (b, s) in gw_rows[g].items(): fp.write(f"{region}\t{name(v)}\t{g}\t{b}\t{s}\n")
                for qtd, tissue in TISSUES:
                    for v, (b, s, _) in sorted(eq[tissue].get(gene, {}).items()): fp.write(f"{region}\t{name(v)}\t{tissue}\t{b}\t{s}\n")
        if fm:
            region = l[0]
            for g in GWAS:
                for v, (b, s) in gw_rows[g].items(): fm.write(f"{region}\t{name(v)}\t{g}\t{b}\t{s}\n")
            for qtd, tissue in TISSUES:
                per_tissue = {v for d in eq[tissue].values() for v in d}
                for gene, d in sorted(eq[tissue].items()):
                    if len(d) >= 0.9 * len(per_tissue) and len(d) >= 50:
                        for v, (b, s, _) in sorted(d.items()): fm.write(f"{region}\t{name(v)}\t{tissue}:{gene}\t{b}\t{s}\n")
        if (n + 1) % 50 == 0: print(f"{n + 1} loci", file=sys.stderr, flush=True)
    for f in (fp, fm):
        if f: f.close()

if "cor" in what:
    import numpy as np
    panel = os.environ.get("PANEL", f"{data}/kg38_eur_chr")
    # the correlation of the Z scores of the four GWAS, chromosome 22, variants without association
    zs = {}
    for g in GWAS:
        for f in tabix(f"{data}/gwas/{g}.h.tsv.gz", "22", 1, 60000000):
            if f[4] in ("NA", "") or f[5] in ("NA", "") or float(f[5]) <= 0: continue
            key = (int(f[1]), f[2].upper(), f[3].upper())
            zs.setdefault(key, {})[g] = float(f[4]) / float(f[5])
    rows = np.array([[z[g] for g in GWAS] for z in zs.values() if len(z) == 4 and all(abs(x) < 1.96 for x in z.values())])
    tc = np.corrcoef(rows.T)
    with open(f"{out}/traitcor.tsv", "w") as f:
        f.write("\t".join(GWAS) + "\n")
        for r in tc: f.write("\t".join(f"{x:.4f}" for x in r) + "\n")
    print(f"trait correlation from {len(rows)} variants of chromosome 22", file=sys.stderr)
    os.makedirs(f"{out}/cor", exist_ok=True)
    reg = open(f"{out}/cor.regions.tsv", "w"); reg.write("region\tbetas\tses\tld\n")
    lg = gzip.open(f"{out}/cor.long.tsv.gz", "wt", compresslevel=3); lg.write("region\tsnp\ttrait\tbeta\tse\n")
    bims, fams = {}, {}
    for n, l in enumerate(loci):
        chrom, start, end = window(l, 50000)
        if chrom not in bims:
            bims[chrom] = [x.split() for x in open(f"{panel}{chrom}.bim")]
            fams[chrom] = sum(1 for _ in open(f"{panel}{chrom}.fam"))
        bim, nsamp = bims[chrom], fams[chrom]
        gw = {g: gwas_window(g, chrom, start, end) for g in GWAS}
        keep = []
        for i, b in enumerate(bim):
            pos = int(b[3])
            if pos < start or pos > end: continue
            a1, a2 = b[4].upper(), b[5].upper()
            eff = [gwas_effect(gw[g], pos, a2, a1) for g in GWAS]            # the effect of A1, which the .bed file counts
            if all(e is not None for e in eff): keep.append((i, f"{chrom}_{pos}_{a2}_{a1}", eff))
        if len(keep) < 20: continue
        # genotypes: two bits per sample, the count of A1; a missing call takes the mean
        nb = (nsamp + 3) // 4
        G = np.empty((len(keep), nsamp))
        with open(f"{panel}{chrom}.bed", "rb") as f:
            for r, (i, _, _) in enumerate(keep):
                f.seek(3 + i * nb); raw = np.frombuffer(f.read(nb), dtype=np.uint8)
                two = ((raw[:, None] >> np.array([0, 2, 4, 6])) & 3).reshape(-1)[:nsamp]
                g = np.select([two == 0, two == 2, two == 3], [2.0, 1.0, 0.0], default=np.nan)
                g[np.isnan(g)] = np.nanmean(g); G[r] = g
        ok = G.std(axis=1) > 0
        keep = [k for k, o in zip(keep, ok) if o]; G = G[ok]
        if len(keep) < 20: continue
        ld = np.corrcoef(G)
        ids = [k[1] for k in keep]
        with open(f"{out}/cor/{n + 1}.betas.tsv", "w") as fb, open(f"{out}/cor/{n + 1}.ses.tsv", "w") as fs:
            fb.write("snp\t" + "\t".join(GWAS) + "\n"); fs.write("snp\t" + "\t".join(GWAS) + "\n")
            for _, vid, eff in keep:
                fb.write(vid + "\t" + "\t".join(e[0] for e in eff) + "\n"); fs.write(vid + "\t" + "\t".join(e[1] for e in eff) + "\n")
                for g, e in zip(GWAS, eff): lg.write(f"{l[0]}\t{vid}\t{g}\t{e[0]}\t{e[1]}\n")
        with open(f"{out}/cor/{n + 1}.ld.tsv", "w") as f:
            f.write("\t".join(ids) + "\n")
            for r in ld: f.write("\t".join(f"{x:.6f}" for x in r) + "\n")
        reg.write(f"{l[0]}\tcor/{n + 1}.betas.tsv\tcor/{n + 1}.ses.tsv\tcor/{n + 1}.ld.tsv\n")
        if (n + 1) % 50 == 0: print(f"{n + 1} loci (cor)", file=sys.stderr, flush=True)
    reg.close(); lg.close()
