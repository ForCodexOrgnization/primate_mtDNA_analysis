# Human NUMT control inputs

Status: published raw catalogs have not been retrieved; no coverage values have been inferred or fabricated.

Sources:
- Tao et al. 2023, https://doi.org/10.3390/genes14112092 ; raw BLAST archive https://zenodo.org/records/8383968
- Fu et al. 2026, https://doi.org/10.1038/s41467-026-71348-5 ; supplementary workbook https://pmc.ncbi.nlm.nih.gov/articles/instance/13179385/bin/41467_2026_71348_MOESM3_ESM.xlsx

After downloading and verifying source columns, normalize to published_alignments.tsv:
dataset, locus_id, alignment_id, pident, alignment_length, rcrs_start, rcrs_end, nuclear_length_bp (tab separated).
Use exact dataset labels Tao 2023 T2T, Fu 2026 T2T, Fu 2026 pangenome. Pangenome means union of reference and non-reference loci, deduplicated by stable catalog ID. Do not count the same locus once per carrier. Use actual alignment lengths, not nuclear locus lengths, and actual per-alignment identity. Map to rCRS (16569 bp), 1-based inclusive; split circular wraparound into two rows sharing alignment_id. Reverse strand endpoints may be reversed. Do not infer mitochondrial coordinates from nuclear coordinates. Preserve source identifiers and raw files separately. Record source file version, checksum and normalization steps before committing derived data. The script counts distinct catalog loci and uses their full nuclear length, not HSP lengths. Different published locus definitions and filters limit comparability.

For read-based control confirm HG00119 and HG00258 share the same nuclear reference and rCRS coordinates before running. The production overlap convention is inherited from qc_analysis.lib.numt_annotation. Human is a separate control, not assigned to a QC cohort.

From repository root:
```bash
python qc_analysis/scripts/analyze_human_numt_controls.py --numt-dir /vast/palmer/scratch/lake_nicole/lt692/primate_mtDNA_analysis/data/numt_besthit --allow-missing-published
```
Remove --allow-missing-published once the three catalogs are normalized. Requires matplotlib and numpy. Results in results/numt_region_base_coverage/human_controls/. Missing published datasets are NA and are not plotted. Great ape comparison retains existing published PID90 catalog (not re-filtered at 50 bp); human published controls use PID90 and alignment length >=50, so this is descriptive, not a fully harmonized benchmark.
