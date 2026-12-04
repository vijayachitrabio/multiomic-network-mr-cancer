#!/usr/bin/env python3
"""Script 91: extract UK Biobank LD submatrices for the SuSiE-dependent loci.

For each locus, harmonise FinnGen R10 Olink cis-pQTL and BCAC breast cancer
summary statistics exactly as in scripts 86/89/90 (exact GRCh38 position plus
allele matching; palindromic variants kept only if pQTL alt frequency is in
(0.1, 0.9); biallelic SNVs only), map variants to the UK Biobank LD matrices
(Weissbrod et al. 2020, ~337k British-ancestry participants, 3 Mb windows,
hg19) by rsID, align the LD sign to the pQTL effect allele, and write the
matched variant table plus the LD submatrix (float64, row-major) for script 92.

Usage: python3 -I scripts/corrected/91d_extract_ukbb_ld_corrected.py <project_dir>
"""
import gzip
import sys
from pathlib import Path

import numpy as np
from scipy import sparse

proj = Path(sys.argv[1])
ld_dir = proj / "data" / "ld_ukbb"
out_dir = proj / "results" / "validation_corrected" / "ukbb_ld"
out_dir.mkdir(parents=True, exist_ok=True)

WINDOW_BP = 500_000
LOCI = {
    "TLR1": "chr4_38000001_41000001",
    "EFNA1": "chr1_154000001_157000001",
}
FLIP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def read_pqtl(prot):
    f = proj / "data" / "pqtl" / "priority_regions_corrected" / f"{prot}_pqtl_regions.tsv.gz"
    with gzip.open(f, "rt") as h:
        first = h.readline()
        sep = "\t" if "\t" in first else ","
        hdr = first.strip().split(sep)
        rows = [l.rstrip("\n").split(sep) for l in h]
    ix = {k: hdr.index(k) for k in ("chr", "pos", "ref", "alt", "alt_freq", "beta", "se", "p")}
    out = []
    for r in rows:
        try:
            beta, se, af = float(r[ix["beta"]]), float(r[ix["se"]]), float(r[ix["alt_freq"]])
            p = float(r[ix["p"]])
        except ValueError:
            continue
        if not (se > 0 and 0 < af < 1):
            continue
        out.append(dict(chr=r[ix["chr"]], pos=int(r[ix["pos"]]), ref=r[ix["ref"]].upper(),
                        alt=r[ix["alt"]].upper(), af=af, beta=beta, se=se, p=p))
    return out


def read_gwas_regions(regions):
    """regions: {prot: (chr, lo, hi)} -> {prot: {pos: [rows]}} from the harmonised BCAC file."""
    f = proj / "data" / "cancer_gwas" / "Breast_overall_Zhang2020_GCST010098.h.tsv.gz"
    want = {}
    for prot, (c, lo, hi) in regions.items():
        want.setdefault(c, []).append((prot, lo, hi))
    res = {p: {} for p in regions}
    with gzip.open(f, "rt") as h:
        hdr = h.readline().rstrip("\n").split("\t")
        ix = {k: hdr.index(k) for k in ("chromosome", "base_pair_location", "effect_allele",
                                        "other_allele", "beta", "standard_error",
                                        "effect_allele_frequency", "rsid")}
        for line in h:
            r = line.rstrip("\n").split("\t")
            c = r[ix["chromosome"]]
            if c not in want:
                continue
            pos = int(r[ix["base_pair_location"]])
            for prot, lo, hi in want[c]:
                if lo <= pos <= hi:
                    try:
                        b, se, eaf = float(r[ix["beta"]]), float(r[ix["standard_error"]]), float(r[ix["effect_allele_frequency"]])
                    except ValueError:
                        continue
                    if not (se > 0 and 0 < eaf < 1):
                        continue
                    res[prot].setdefault(pos, []).append(dict(
                        ea=r[ix["effect_allele"]].upper(), oa=r[ix["other_allele"]].upper(),
                        beta=b, se=se, eaf=eaf, rsid=r[ix["rsid"]]))
    return res


def harmonise(pq_rows, gw_by_pos):
    out = []
    for q in pq_rows:
        if len(q["ref"]) != 1 or len(q["alt"]) != 1:
            continue
        for g in gw_by_pos.get(q["pos"], []):
            ea_p, oa_p = q["alt"], q["ref"]
            ea_pf, oa_pf = FLIP.get(ea_p), FLIP.get(oa_p)
            palin = FLIP.get(oa_p) == ea_p
            if palin and not (0.1 < q["af"] < 0.9):
                continue
            d = ea_p == g["ea"] and oa_p == g["oa"]
            s = ea_p == g["oa"] and oa_p == g["ea"]
            fl = ea_pf == g["ea"] and oa_pf == g["oa"]
            fs = ea_pf == g["oa"] and oa_pf == g["ea"]
            if not (d or s or fl or fs):
                continue
            same = d or fl
            out.append(dict(pos=q["pos"], ref=q["ref"], alt=q["alt"], palin=palin,
                            beta_p=q["beta"], se_p=q["se"], af_p=q["af"],
                            beta_g=g["beta"] if same else -g["beta"], se_g=g["se"],
                            eaf_g=g["eaf"] if same else 1 - g["eaf"], rsid=g["rsid"]))
            break
    return out


lead_info = {}
pq_all, regions = {}, {}
for prot in LOCI:
    pq = read_pqtl(prot)
    lead = min(pq, key=lambda r: r["p"])
    lo, hi = lead["pos"] - WINDOW_BP, lead["pos"] + WINDOW_BP
    pq_all[prot] = [r for r in pq if lo <= r["pos"] <= hi]
    regions[prot] = (lead["chr"], lo, hi)
    lead_info[prot] = lead

print("reading BCAC regions ...", flush=True)
gw = read_gwas_regions(regions)

summary = []
for prot, win in LOCI.items():
    h = harmonise(pq_all[prot], gw[prot])
    with gzip.open(ld_dir / f"{win}.gz", "rt") as fh:
        ld_hdr = fh.readline().split()
        ld_snps = [l.split() for l in fh]
    ri, a1i, a2i = ld_hdr.index("rsid"), ld_hdr.index("allele1"), ld_hdr.index("allele2")
    ukb_index = {}
    for i, r in enumerate(ld_snps):
        ukb_index.setdefault(r[ri], []).append((i, r[a1i].upper(), r[a2i].upper()))
    keep, idx, sign = [], [], []
    for v in h:
        hits = ukb_index.get(v["rsid"], [])
        for i, a1, a2 in hits:
            if {a1, a2} == {v["ref"], v["alt"]}:
                keep.append(v); idx.append(i); sign.append(1.0 if v["alt"] == a2 else -1.0)
                break
    # drop duplicate UKB indices
    seen, k2, i2, s2 = set(), [], [], []
    for v, i, s in zip(keep, idx, sign):
        if i in seen:
            continue
        seen.add(i); k2.append(v); i2.append(i); s2.append(s)
    keep, idx, sign = k2, np.array(i2), np.array(s2)

    print(f"{prot}: harmonised {len(h)} | mapped to UKB LD {len(keep)}; loading LD ...", flush=True)
    R = sparse.load_npz(ld_dir / f"{win}.npz").tocsr()
    sub = R[idx][:, idx].toarray()
    sub = sub + sub.T
    np.fill_diagonal(sub, 1.0)
    sub = sub * np.outer(sign, sign)
    assert np.all(np.abs(sub) <= 1.0 + 1e-6), "LD values out of range"

    z_g = np.array([v["beta_g"] / v["se_g"] for v in keep])
    z_p = np.array([v["beta_p"] / v["se_p"] for v in keep])
    j = int(np.argmax(np.abs(z_g)))
    hi_ld = np.abs(sub[:, j]) > 0.5
    concord = float(np.corrcoef(z_g[hi_ld], sub[hi_ld, j] * z_g[j])[0, 1]) if hi_ld.sum() > 5 else float("nan")

    with open(out_dir / f"{prot}_snps.tsv", "w") as fo:
        fo.write("pos\trsid\tref\talt\tpalin\tbeta_p\tse_p\taf_p\tbeta_g\tse_g\teaf_g\n")
        for v in keep:
            fo.write(f"{v['pos']}\t{v['rsid']}\t{v['ref']}\t{v['alt']}\t{v['palin']}\t{v['beta_p']}\t"
                     f"{v['se_p']}\t{v['af_p']}\t{v['beta_g']}\t{v['se_g']}\t{v['eaf_g']}\n")
    sub.astype("<f8").tofile(out_dir / f"{prot}_ld_ukbb.bin")
    summary.append((prot, len(h), len(keep), round(concord, 3)))
    print(f"   sign check (GWAS z vs LD-predicted z around lead, |r|>0.5): r = {concord:.3f}", flush=True)

with open(out_dir / "extraction_summary.tsv", "w") as fo:
    fo.write("protein\tn_harmonised\tn_mapped_ukb\tsign_concordance_r\n")
    for row in summary:
        fo.write("\t".join(map(str, row)) + "\n")
print("done")
