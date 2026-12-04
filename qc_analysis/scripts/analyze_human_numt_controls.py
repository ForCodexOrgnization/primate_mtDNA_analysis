#!/usr/bin/env python3
"""Human NUMT controls: production-compatible WGS coverage and published rCRS unions.

Run from repo root. Published input is a manually verified normalized TSV; see
qc_analysis/data/human_numt_controls/README.md. Never impute absent catalogs.
"""
import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from qc_analysis.lib.numt_annotation import read_besthit, read_highconf_bed, nuclear_overlaps_highconf

L = 16569
TIER = "highconf_any_overlap"
SOURCES = ("Tao 2023 T2T", "Fu 2026 T2T", "Fu 2026 pangenome")
HUMAN = "Human (read-based)"
APES = {"Pan_paniscus": "Bonobo", "Pan_troglodytes": "Chimpanzee",
        "Gorilla_gorilla": "Gorilla", "Pongo_pygmaeus": "Bornean orangutan",
        "Pongo_abelii": "Sumatran orangutan"}

def rows(path, delimiter="\t"):
    with path.open(newline="", encoding="utf-8-sig") as f:
        yield from csv.DictReader(f, delimiter=delimiter)

def write(path, data, fields):
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(data)

def merge(spans):
    # Internal coordinates are always 0-based half-open.
    out = []
    for a, b in sorted(spans):
        if b <= a:
            raise ValueError(f"Invalid interval {a}, {b}")
        if out and a <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], b))
        else:
            out.append((a, b))
    return out

def rcrs_span(a, b):
    # BLAST endpoints are 1-based inclusive, reverse strand allowed.
    a, b = sorted((int(a), int(b)))
    if not (1 <= a <= b <= L):
        raise ValueError(f"Invalid rCRS endpoints: {a}, {b}; split circular spans upstream")
    return (a - 1, b)

def metric(label, spans, lengths, n_samples, status="OK"):
    bp = sum(b-a for a,b in merge(spans))
    return dict(dataset=label, status=status, n_samples=n_samples,
                covered_bp=bp, coverage_pct=round(100*bp/L, 4),
                n_numt_intervals=len(lengths), mt_length=L)

def bed_union(beds):
    perchrom = defaultdict(list)
    for path in beds:
        if not path.is_file():
            raise FileNotFoundError(path)
        for chrom,a,b in read_highconf_bed(path):
            if a < 0 or b <= a:
                raise ValueError(f"Invalid BED interval in {path}")
            perchrom[chrom].append((a,b))
    return [b-a for spans in perchrom.values() for a,b in merge(spans)]

def human_wgs(samples, folder):
    spans, beds, audit = [], [], []
    for sample in samples:
        bed = folder / f"{sample}.highconf_numt.bed"
        best = folder / f"{sample}.numt_vs_chrM.besthit.tsv"
        if not best.is_file() or not bed.is_file():
            raise FileNotFoundError(f"Missing NUMT inputs for {sample}")
        high = read_highconf_bed(bed)
        current = []
        n_valid = 0
        for r in read_besthit(best):
            try:
                ns, ne = int(float(r["nuclear_start"])), int(float(r["nuclear_end"]))
                ms, me = int(float(r["chrM_start"])), int(float(r["chrM_end"]))
            except (KeyError, ValueError, TypeError):
                continue
            n_valid += 1
            if nuclear_overlaps_highconf(r["nuclear_chrom"], ns, ne, high):
                current.append(rcrs_span(ms, me))
        if not n_valid:
            raise ValueError(f"No valid besthit rows for {sample}; cannot treat as zero")
        if high and not current:
            raise ValueError(f"Nonempty highconf BED but no matching mtDNA hits for {sample}")
        spans.extend(current)
        beds.append(bed)
        audit.append(metric(sample, current, bed_union([bed]), 1))
    lengths = bed_union(beds)
    result = metric(HUMAN, spans, lengths, len(samples))
    return result, lengths, audit

def published(path):
    # One row per contiguous mapped rCRS segment; multiple segments of one
    # alignment share its actual BLAST identity and length.
    required = {"dataset", "locus_id", "alignment_id", "pident", "alignment_length",
                "rcrs_start", "rcrs_end", "nuclear_length_bp"}
    with path.open(newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not required <= set(reader.fieldnames or []):
            raise ValueError(f"Missing columns: {required-set(reader.fieldnames or [])}")
        table = list(reader)
    observed = set()
    spans, lengths = defaultdict(list), defaultdict(dict)
    hits = {}
    for r in table:
        ds = r["dataset"]
        if ds not in SOURCES:
            raise ValueError(f"Unknown dataset: {ds}")
        observed.add(ds)
        if not r["locus_id"] or not r["alignment_id"]:
            raise ValueError("Missing locus/alignment ID")
        pid, alen = float(r["pident"]), int(r["alignment_length"])
        length = int(r["nuclear_length_bp"])
        if not (0 <= pid <= 100 and alen > 0 and length > 0):
            raise ValueError(f"Invalid alignment metadata: {r}")
        span = rcrs_span(r["rcrs_start"], r["rcrs_end"])
        key = (ds, r["locus_id"], r["alignment_id"])
        if key in hits and hits[key] != (pid, alen, length):
            raise ValueError(f"Inconsistent alignment metadata: {key}")
        hits[key] = (pid, alen, length)
        if pid < 90 or alen < 50:
            continue
        spans[ds].append(span)
        old = lengths[ds].setdefault(r["locus_id"], length)
        if old != length:
            raise ValueError(f"Inconsistent locus length: {ds}, {r['locus_id']}")
    missing = set(SOURCES)-observed
    if missing:
        raise ValueError(f"Missing published datasets: {sorted(missing)}")
    return [(metric(ds, spans[ds], list(lengths[ds].values()), "NA"),
             list(lengths[ds].values())) for ds in SOURCES]

def plot_all(out, species_rows, human):
    import matplotlib.pyplot as plt
    import numpy as np
    # Single HOM cohort by default, independently ranked human control.
    points = [(r["species"]+" ["+r["reference_key"]+"]", float(r["coverage_pct"]))
              for r in species_rows if r["species"] != "Homo_sapiens"]
    points.append((HUMAN, human["coverage_pct"]))
    points.sort(key=lambda x: (x[1],x[0]))
    y = np.arange(len(points))
    i = next(i for i,(name,_) in enumerate(points) if name==HUMAN)
    fig,ax = plt.subplots(figsize=(9,7))
    ax.scatter([v for _,v in points], y, s=12, color="#2471A3")
    ax.scatter([points[i][1]],[i], s=65, marker="D",color="#B91C1C",zorder=4)
    ax.axhline(i,color="#B91C1C",linestyle="--",alpha=.5)
    x=points[i][1]
    ax.annotate(f"Human: {x:.2f}% (n={human['n_samples']})",(x,i),
                xytext=(-10 if x>70 else 10,8),textcoords="offset points",
                ha="right" if x>70 else "left",color="#B91C1C",weight="bold")
    ax.set(xlim=(-2,102),xlabel="NUMT-overlapping mtDNA sequence (%)",
           ylabel="Species/reference rank",title="High-confidence NUMT-associated mtDNA coverage")
    ax.grid(axis="x",alpha=.2)
    fig.tight_layout()
    fig.savefig(out/"all_species_NUMT_HOM_with_human.pdf")
    plt.close(fig)

def plot_comparison(out, cov, counts, length_groups, labels):
    import matplotlib.pyplot as plt
    colors = {"HOM":"#2471A3","Published great ape T2T":"#59A14F",
              HUMAN:"#B91C1C","Tao 2023 T2T":"#9467BD",
              "Fu 2026 T2T":"#D95F02","Fu 2026 pangenome":"#7F7F7F"}
    markers = {"HOM":"o","Published great ape T2T":"s",HUMAN:"D",
               "Tao 2023 T2T":"s","Fu 2026 T2T":"s","Fu 2026 pangenome":"^"}
    fig,axes = plt.subplots(3,1,figsize=(12,8),sharex=True)
    for i,label in enumerate(labels):
        groups = [g for g in colors if (label,g) in cov]
        for j,g in enumerate(groups):
            key=(label,g)
            pos=i+(j-(len(groups)-1)/2)*.18
            axes[0].scatter(pos,cov[key],color=colors[g],marker=markers[g],s=45,label=g)
            axes[2].scatter(pos,counts[key],color=colors[g],marker=markers[g],s=45)
            if length_groups.get(key):
                bp=axes[1].boxplot(length_groups[key],positions=[pos],widths=.14,
                                   patch_artist=True,manage_ticks=False,
                                   flierprops={"markersize":2})
                bp["boxes"][0].set_facecolor(colors[g])
    for ax,title in zip(axes,["chrM coverage (%)","Individual NUMT length (bp)","Number of NUMT intervals"]):
        ax.set_title(title,fontsize=11,weight="bold")
        ax.grid(axis="y",alpha=.15)
    axes[0].set_ylim(0,105)
    axes[2].set_xticks(range(len(labels)),labels,rotation=25,ha="right")
    axes[2].set_xlim(-.6,len(labels)-.4)
    handles, names=axes[0].get_legend_handles_labels()
    legend=dict(zip(names,handles))
    axes[0].legend(legend.values(),legend.keys(),loc="lower center",
                   bbox_to_anchor=(.5,1.18),ncol=3,fontsize=8,frameon=False)
    fig.subplots_adjust(top=.82,bottom=.15,hspace=.45)
    fig.savefig(out/"great_ape_NUMT_characteristics_HOM_with_human.pdf")
    plt.close(fig)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--numt-dir",type=Path,required=True)
    p.add_argument("--samples",nargs="+",default=["HG00119","HG00258"])
    p.add_argument("--published",type=Path,default=ROOT/"qc_analysis/data/human_numt_controls/published_alignments.tsv")
    p.add_argument("--allow-missing-published",action="store_true",help="Generate read-based control only; missing published controls stay absent")
    p.add_argument("--coverage-dir",type=Path,default=ROOT/"results/numt_region_base_coverage")
    args=p.parse_args()
    if len(set(args.samples))!=len(args.samples):
        p.error("Duplicate human samples")
    if not args.published.is_file() and not args.allow_missing_published:
        p.error(f"Missing verified published input: {args.published}; see README")
    out=args.coverage_dir/"human_controls"
    out.mkdir(parents=True,exist_ok=True)
    human,human_lengths,audit=human_wgs(args.samples,args.numt_dir)
    pub=published(args.published) if args.published.is_file() else []
    metrics=[human]+[m for m,_ in pub]
    if not pub:
        metrics.extend(dict(dataset=s,status="MISSING_SOURCE",n_samples="NA",
                            covered_bp="NA",coverage_pct="NA",n_numt_intervals="NA",mt_length=L)
                       for s in SOURCES)
    fields=list(human)
    write(out/"human_numt_metrics.tsv",metrics,fields)
    write(out/"human_numt_sample_audit.tsv",audit,fields)
    for m in metrics:
        print(m)
    srows=[r for r in rows(args.coverage_dir/"species_union_numt_region_base_coverage.tsv")
           if r["cohort"]=="hom10" and r["tier"]==TIER]
    if not srows:
        raise ValueError("No HOM high-confidence species coverage")
    plot_all(out,srows,human)
    sample_rows=[r for r in rows(args.coverage_dir/"sample_numt_region_base_coverage.tsv")
                 if r["cohort"]=="hom10" and r["tier"]==TIER]
    cov,counts,length_groups={},{},{}
    for species,label in APES.items():
        selected=[r for r in srows if r["species"]==species]
        if len(selected)!=1:
            raise ValueError(f"{species}: expected one reference, found {len(selected)}; resolve before plotting")
        r=selected[0]
        ids=sorted({q["sample"] for q in sample_rows if q["species"]==species
                    and q["reference_key"]==r["reference_key"]})
        if not ids:
            raise ValueError(f"No sample coverage for {species}")
        key=(label,"HOM")
        cov[key]=float(r["coverage_pct"])
        length_groups[key]=bed_union([args.numt_dir/f"{s}.highconf_numt.bed" for s in ids])
        counts[key]=len(length_groups[key])
    data=ROOT/"qc_analysis/data"
    for r in rows(data/"published_great_ape_numt_species_union_metrics_2026.csv",","):
        key=(r["species"],"Published great ape T2T")
        cov[key]=float(r["chrM_coverage_pct_pid90"])
        counts[key]=int(r["n_numt_loci_pid90"])
    for r in rows(data/"published_great_ape_numt_loci_pid90_2026.csv",","):
        length_groups.setdefault((r["species"],"Published great ape T2T"),[]).append(int(r["length_bp"]))
    for m,lens in [(human,human_lengths)]+pub:
        key=("Human",m["dataset"])
        cov[key]=m["coverage_pct"]
        counts[key]=m["n_numt_intervals"]
        length_groups[key]=lens
    plot_comparison(out,cov,counts,length_groups,list(APES.values())+["Human"])
    write(out/"comparison_metrics.tsv",[dict(species=k[0],dataset=k[1],coverage_pct=v,
          n_numt_intervals=counts[k]) for k,v in cov.items()],
          ["species","dataset","coverage_pct","n_numt_intervals"])

if __name__=="__main__":
    main()
