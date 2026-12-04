#!/usr/bin/env python3
"""Compare any_besthit vs highconf coverage, including a two-sample human control."""
import argparse
import csv
import sys
from pathlib import Path
from collections import defaultdict

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from qc_analysis.scripts.analyze_numt_region_base_coverage import (
    unique_bases, nuclear_fraction, finite_int, read_besthit, read_highconf_bed
)

TIERS = ("highconf_any_overlap", "any_besthit")
HUMAN = "Human control"
L = 16569

def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def write(path, rows, fields):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

def human(samples, folder):
    union = {t: [] for t in TIERS}
    audit = []
    for sample in samples:
        best = folder / f"{sample}.numt_vs_chrM.besthit.tsv"
        bed = folder / f"{sample}.highconf_numt.bed"
        for p in (best, bed):
            if not p.is_file():
                raise FileNotFoundError(p)
        high = read_highconf_bed(bed)
        spans = {t: [] for t in TIERS}
        for row in read_besthit(best):
            coords = [finite_int(row.get(k)) for k in
                      ("nuclear_start", "nuclear_end", "chrM_start", "chrM_end")]
            if any(v is None for v in coords):
                continue
            ns, ne = sorted(coords[:2])
            ms, me = sorted(coords[2:])
            if not (1 <= ms <= me <= L):
                raise ValueError(f"{sample}: unexpected chrM coordinate {ms}-{me}; verify reference")
            spans["any_besthit"].append((ms, me))
            if nuclear_fraction(row.get("nuclear_chrom", ""), ns, ne, high) > 0:
                spans["highconf_any_overlap"].append((ms, me))
        if not spans["any_besthit"]:
            raise ValueError(f"{sample}: no valid besthits; cannot treat missing evidence as zero")
        if high and not spans["highconf_any_overlap"]:
            raise ValueError(f"{sample}: nonempty BED but no overlapping besthits")
        for tier in TIERS:
            union[tier].extend(spans[tier])
            bp = unique_bases(spans[tier], L)
            audit.append(dict(sample=sample,tier=tier,n_besthit_intervals=len(spans[tier]),
                              covered_bp=bp,mt_length=L,coverage_pct=round(100*bp/L,4)))
    out = []
    for tier in TIERS:
        bp = unique_bases(union[tier],L)
        audit.append(dict(sample="UNION",tier=tier,n_besthit_intervals=len(union[tier]),
                          covered_bp=bp,mt_length=L,coverage_pct=round(100*bp/L,4)))
        out.append(dict(cohort=HUMAN,species="Homo_sapiens",reference_key="Human_rCRS",
                        tier=tier,covered_bp=bp,mt_length=L,coverage_pct=round(100*bp/L,4),
                        length_source="rCRS_assumed",n_samples=len(samples)))
    return out,audit

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--numt-dir",type=Path,required=True)
    p.add_argument("--samples",nargs="+",default=["HG00119","HG00258"])
    p.add_argument("--cohort",choices=["hom10","homhet40","both"],default="both")
    p.add_argument("--coverage-dir",type=Path,default=ROOT/"results/numt_region_base_coverage")
    args=p.parse_args()
    if len(set(args.samples)) != len(args.samples):
        p.error("Duplicate human samples")
    cohorts={"hom10","homhet40"} if args.cohort=="both" else {args.cohort}
    out=args.coverage_dir/"figures"
    out.mkdir(parents=True,exist_ok=True)
    source=read(args.coverage_dir/"species_union_numt_region_base_coverage.tsv")
    sample_rows=read(args.coverage_dir/"sample_numt_region_base_coverage.tsv")
    membership=defaultdict(set)
    for r in sample_rows:
        if r["cohort"] in cohorts and r["tier"] in TIERS:
            membership[(r["cohort"],r["species"],r["reference_key"],r["tier"])].add(r["sample"])
    data=[]
    keys=set()
    for r in source:
        if r["cohort"] not in cohorts or r["tier"] not in TIERS or r["species"]=="Homo_sapiens":
            continue
        key=tuple(r[k] for k in ("cohort","species","reference_key","tier"))
        if key in keys:
            raise ValueError(f"Duplicate coverage key: {key}")
        keys.add(key)
        size,bp=int(r["mt_length"]),int(r["covered_bp"])
        value=float(r["coverage_pct"])
        if not (0<=bp<=size and size>0 and abs(value-100*bp/size)<.02):
            raise ValueError(f"Invalid coverage: {key}")
        data.append(dict(cohort=key[0],species=key[1],reference_key=key[2],tier=key[3],
                         covered_bp=bp,mt_length=size,coverage_pct=value,
                         length_source=r.get("length_source",""),
                         n_samples=len(membership[key]) if membership[key] else "NA"))
    if not data or not all(any(r["tier"]==t for r in data) for t in TIERS):
        raise ValueError("Existing primate coverage table lacks requested tiers")
    h,audit=human(args.samples,args.numt_dir)
    data.extend(h)
    stem=f"NUMT_coverage_{args.cohort}_with_human"
    write(out/f"{stem}.tsv",data,list(data[0]))
    write(out/f"{stem}_human_audit.tsv",audit,list(audit[0]))
    paired=defaultdict(dict)
    for r in data:
        paired[(r["cohort"],r["species"],r["reference_key"])][r["tier"]]=r
    deltas=[]
    for k,v in sorted(paired.items()):
        a,b=v.get(TIERS[0]),v.get(TIERS[1])
        if not a or not b:
            continue
        equal=(k[0]==HUMAN or (bool(membership[k+(TIERS[0],)]) and
               membership[k+(TIERS[0],)]==membership[k+(TIERS[1],)]))
        deltas.append(dict(cohort=k[0],species=k[1],reference_key=k[2],
                           highconf_pct=a["coverage_pct"],any_besthit_pct=b["coverage_pct"],
                           delta_percentage_points=round(b["coverage_pct"]-a["coverage_pct"],4),
                           same_sample_membership=equal))
    write(out/f"{stem}_paired_delta.tsv",deltas,
          ["cohort","species","reference_key","highconf_pct","any_besthit_pct",
           "delta_percentage_points","same_sample_membership"])
    for r in audit:
        print(r)
    # Common ranking across panels; missing values are never filled with zero.
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    refs=defaultdict(set)
    for r in data:
        refs[r["species"]].add(r["reference_key"])
    def label(r):
        if r["cohort"]==HUMAN: return "Human"
        return r["species"] if len(refs[r["species"]])==1 else r["species"]+" ["+r["reference_key"]+"]"
    scores=defaultdict(list)
    for r in data:
        if r["tier"]=="any_besthit": scores[label(r)].append(r["coverage_pct"])
    for r in data:
        scores.setdefault(label(r),[])
    order=sorted(scores,key=lambda k:(sum(scores[k])/len(scores[k]) if scores[k] else -1,k))
    rank={k:i for i,k in enumerate(order)}
    colors={"hom10":"#2471A3","homhet40":"#D95F02",HUMAN:"#B91C1C"}
    names={"hom10":"HOM","homhet40":"HOM+HET",HUMAN:"Human control"}
    fig,axes=plt.subplots(1,2,sharey=True,figsize=(13,max(8,.145*len(order)+2)))
    for ax,t in zip(axes,TIERS):
        for c in ["hom10","homhet40",HUMAN]:
            sub=[r for r in data if r["tier"]==t and r["cohort"]==c]
            if not sub: continue
            offset=0 if args.cohort!="both" or c==HUMAN else (-.14 if c=="hom10" else .14)
            ax.scatter([r["coverage_pct"] for r in sub],[rank[label(r)]+offset for r in sub],
                       color=colors[c],s=38 if c==HUMAN else 10,
                       marker="D" if c==HUMAN else "o",label=names[c],zorder=4 if c==HUMAN else 2)
            if c==HUMAN:
                x=sub[0]["coverage_pct"]; y=rank["Human"]
                ax.axhline(y,color=colors[c],ls="--",alpha=.55,lw=.8)
                ax.annotate(f"Human (n={len(args.samples)}): {x:.2f}%",(x,y),
                            xytext=(-8 if x>65 else 8,8),textcoords="offset points",
                            ha="right" if x>65 else "left",color=colors[c],fontsize=9,
                            fontweight="bold")
        ax.set_title(t)
        ax.set_xlim(-2,102)
        ax.set_xlabel("NUMT-overlapping mtDNA sequence (%)")
        ax.grid(axis="x",alpha=.2)
    axes[0].set_yticks(range(len(order)),order,fontsize=6)
    for tick in axes[0].get_yticklabels():
        if tick.get_text()=="Human":
            tick.set_color(colors[HUMAN]); tick.set_fontweight("bold")
    axes[0].legend(loc="lower right")
    fig.suptitle("Species/reference NUMT coverage with human control")
    fig.tight_layout()
    fig.savefig(out/f"{stem}.pdf")
    plt.close(fig)
    print(f"Outputs: {out}/{stem}*")

if __name__=="__main__":
    main()
