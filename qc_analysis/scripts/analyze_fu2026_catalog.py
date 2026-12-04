#!/usr/bin/env python3
"""Compute descriptive Fu 2026 catalog coverage, not PID90-filtered coverage."""
import argparse
import csv
import hashlib
from pathlib import Path
from openpyxl import load_workbook

L = 16569
SHA256 = "dd36354d4fcf9c51412a09a27cc47015738af708c71adad0369f1045ba288c7d"

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("workbook", type=Path)
    p.add_argument("--outdir", type=Path, default=Path("qc_analysis/data/human_numt_controls"))
    args = p.parse_args()
    checksum = hashlib.sha256(args.workbook.read_bytes()).hexdigest()
    print("Workbook SHA256:", checksum)
    if checksum != SHA256:
        print("WARNING: workbook differs from original audited version")
    w = load_workbook(args.workbook, read_only=True, data_only=True)
    sheet = w["Supplementary Data 3"]
    sheet.reset_dimensions()
    it = iter(sheet.values)
    title, header, subheader = next(it), next(it), next(it)
    assert header[1] == "NUMT ID" and header[10] == "Source"
    assert subheader[7:9] == ("Start", "End")
    records = []
    for r in it:
        if not isinstance(r[0], int):
            continue
        a,b = r[7:9]
        if not (r[6]=="chrM" and isinstance(a,int) and isinstance(b,int) and 1<=a<=b<=2*L):
            raise ValueError(f"Unexpected coordinate: {r[:12]}")
        if r[10] not in {"reference","non-reference"}:
            raise ValueError(f"Unexpected source: {r[10]}")
        records.append((r[1],r[10],a,b,r[2],r[4],r[5],r[9]))
    w.close()
    if len({r[0] for r in records}) != len(records):
        raise ValueError("Duplicate NUMT IDs")
    if (len(records),sum(r[1]=="reference" for r in records)) != (1179,918):
        raise ValueError("Unexpected catalog size; inspect workbook")
    args.outdir.mkdir(parents=True, exist_ok=True)
    with (args.outdir/"fu2026_catalog_coordinates.tsv").open("w",newline="") as f:
        writer=csv.writer(f,delimiter="\t")
        writer.writerow(["numt_id","source","mt_start_raw","mt_end_raw","nuclear_chrom","nuclear_start_raw","nuclear_end_raw","strand"])
        writer.writerows(records)
    with (args.outdir/"fu2026_catalog_coverage.tsv").open("w",newline="") as f:
        writer=csv.writer(f,delimiter="\t")
        writer.writerow(["dataset","min_mt_coordinate_span_bp","n_loci","mt_length","covered_bp_circular","coverage_pct_circular","covered_bp_clipped","coverage_pct_clipped","n_end_beyond_rcrs","identity_filter","alignment_length_filter"])
        for name,source in [("Fu 2026 T2T","reference"),("Fu 2026 non-reference","non-reference"),("Fu 2026 pangenome",None)]:
            for minimum in [0,50]:
                group=[r for r in records if (source is None or r[1]==source) and r[3]-r[2]+1>=minimum]
                circular,clipped=set(),set()
                for _,_,a,b,*_ in group:
                    circular.update((i-1)%L+1 for i in range(a,b+1))
                    clipped.update(range(a,min(b,L)+1))
                writer.writerow([name,minimum,len(group),L,len(circular),f"{100*len(circular)/L:.4f}",len(clipped),f"{100*len(clipped)/L:.4f}",sum(r[3]>L for r in group),"published_PID60","NA"])

if __name__=="__main__":
    main()
