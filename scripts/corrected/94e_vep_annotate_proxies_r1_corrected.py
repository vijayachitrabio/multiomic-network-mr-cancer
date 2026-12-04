#!/usr/bin/env python3
"""Corrected run, step 2 of the Olink epitope-effect screen.

Annotates each cis-pQTL instrument and its LD proxies (r2 >= 0.5; script 93c) with Ensembl VEP
(GRCh38) and flags protein-altering consequences in the assayed gene. Olink assays use paired
antibodies, so a coding variant in LD with the instrument can alter measured signal through
altered epitope binding rather than abundance.

Usage: python3 -I scripts/corrected/94c_vep_annotate_proxies_corrected.py <project_dir>
"""
import csv
import json
import sys
import time
import urllib.request
from pathlib import Path

proj = Path(sys.argv[1])
out_dir = proj / "results" / "validation_corrected" / "epitope_screen_r1"
# R1 definition: missense, frameshift, stop gained/lost, start lost, in-frame indel, coding-sequence variant,
# essential splice site (acceptor/donor). splice_region_variant is NOT protein-altering under R1.
PAV = {"missense_variant", "stop_gained", "stop_lost", "start_lost", "frameshift_variant", "inframe_insertion",
       "inframe_deletion", "splice_acceptor_variant", "splice_donor_variant", "protein_altering_variant",
       "coding_sequence_variant"}
SERVER = "https://rest.ensembl.org/vep/human/region"

inst = list(csv.DictReader(open(proj / "data" / "pqtl" / "pqtl_instruments.csv")))
hits = {r["exposure"] for r in csv.DictReader(open(proj / "results/phase2_protein_cancer_corrected/protein_cancer_mr_results_full.csv"))
        if r["is_primary_estimate"] == "TRUE" and "Breast" in r["outcome"] and float(r["fdr"]) < 0.05} & {"TLR1", "PARK7", "DNPH1", "MST1", "EFNA1", "ABO"}
proxies = list(csv.DictReader(open(out_dir / "instrument_proxies_r2_0.1.csv")))

variants = {}   # key chr:pos:ref:alt -> record
for r in inst:
    if r["protein"] not in hits:
        continue
    chr_, pos, ea, oa = r["chr.exposure"], r["pos.exposure"], r["effect_allele.exposure"], r["other_allele.exposure"]
    variants.setdefault((chr_, pos, oa, ea), []).append(dict(protein=r["protein"], lead=r["SNP"], r2=1.0, role="instrument"))
for p in proxies:
    if p.get("note") != "ok":
        continue
    variants.setdefault((p["chr"], p["pos"], p["ref"], p["alt"]), []).append(dict(protein=p["protein"], lead=p["lead"], r2=float(p["r2"]), role="proxy"))

keys = list(variants)
print(f"{len(keys)} unique variants to annotate")
consequences = {}
for i in range(0, len(keys), 150):
    batch = keys[i:i + 150]
    body = {"variants": [f"{c} {int(p)} {int(p) + max(len(ref), 1) - 1} {ref}/{alt} +" for c, p, ref, alt in batch], "canonical": 1, "hgvs": 0}
    req = urllib.request.Request(SERVER, data=json.dumps(body).encode(), headers={"Content-Type": "application/json", "Accept": "application/json"})
    for attempt in range(4):
        try:
            data = json.load(urllib.request.urlopen(req, timeout=120))
            break
        except Exception as e:                      # rate limit or transient error
            print("  retry", attempt + 1, str(e)[:80]); time.sleep(5 * (attempt + 1))
    else:
        raise SystemExit("VEP request failed repeatedly")
    for rec in data:
        ids = rec["input"].split()
        k = (ids[0], ids[1], ids[3].split("/")[0], ids[3].split("/")[1])
        consequences[k] = rec.get("transcript_consequences", [])
    print(f"  annotated {min(i + 150, len(keys))}/{len(keys)}", flush=True)
    time.sleep(1)

rows = []
for k, owners in variants.items():
    tcs = consequences.get(k, [])
    for o in owners:
        gene_tcs = [t for t in tcs if t.get("gene_symbol") == o["protein"]]
        pav_gene = sorted({c for t in gene_tcs for c in t.get("consequence_terms", []) if c in PAV})
        pav_other = sorted({f'{t.get("gene_symbol")}:{c}' for t in tcs if t.get("gene_symbol") != o["protein"] for c in t.get("consequence_terms", []) if c in PAV})
        aa = sorted({t.get("amino_acids", "") + "@" + str(t.get("protein_start", "")) for t in gene_tcs if any(c in PAV for c in t.get("consequence_terms", []))})
        rows.append(dict(protein=o["protein"], instrument=o["lead"], role=o["role"], chr=k[0], pos=k[1], ref=k[2], alt=k[3], r2=round(o["r2"], 3),
                         pav_in_assayed_gene=";".join(pav_gene), amino_acid_change=";".join(a for a in aa if a != "@"),
                         pav_in_other_genes=";".join(pav_other), vep_annotated=bool(tcs)))
out = out_dir / "epitope_screen_variants.csv"
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

summary = {}
for r in rows:
    s = summary.setdefault(r["protein"], dict(instrument_is_pav=False, best_r2=0.0, best_var="", best_change=""))
    if r["pav_in_assayed_gene"]:
        if r["role"] == "instrument":
            s["instrument_is_pav"] = True
        if r["r2"] > s["best_r2"]:
            s.update(best_r2=r["r2"], best_var=f'{r["chr"]}:{r["pos"]}', best_change=r["amino_acid_change"] or r["pav_in_assayed_gene"])
with open(out_dir / "epitope_screen_summary.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["protein", "instrument_is_protein_altering", "strongest_PAV_proxy_r2", "PAV_variant", "change"])
    for p in sorted(hits):
        s = summary.get(p, dict(instrument_is_pav=False, best_r2=0.0, best_var="", best_change=""))
        w.writerow([p, s["instrument_is_pav"], s["best_r2"] or "", s["best_var"], s["best_change"]])
        print(f"{p:8s} instrument PAV: {str(s['instrument_is_pav']):5s} | strongest coding-variant proxy r2: {s['best_r2'] or '-'} {s['best_var']} {s['best_change']}")
