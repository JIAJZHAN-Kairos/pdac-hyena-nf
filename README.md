# pdac-hyena-nf

HYENA (Yu et al., *Nucleic Acids Res* 2024, doi:10.1093/nar/gkae646; code
[yanglab-computationalgenomics/HYENA](https://github.com/yanglab-computationalgenomics/HYENA) at 638abc7)
run on PDAC on AWS Batch / Seqera.

Arms
- `pcawg_repro`: the paper's PCAWG Panc-AdenoCA tumours (PCAWG joint FPKM, consensus SV/CN/purity, age + sex,
  GRCh37 / GENCODE v19) to reproduce the TOB1-AS1 call.
- `full_asis`: our cohort (Esvee or PCAWG consensus SVs, five RNA batches, purity + gene CN + sex), HYENA as published.
- `full_batch`: `full_asis` plus RNA batch as a covariate (`--type`) and within-batch permutation.

- `full_corr`: `full_batch` with corrections after an external review (2026-12-07): BH FDR over all tested genes (HYENA's BH over positive-estimate genes with halved P is ~2× anti-conservative; HYENA's value kept as `p.emp.fdr.hyena`), CN covariate relative to ploidy (2·CN/ploidy) with ploidy as a covariate (carried in the age slot, `--age`), genes with FPKM > 0 in ≥ 25% of donors, DEL and INV < 10 kb dropped as HYENA already does for DUP (same filter for Esvee and PCAWG calls), random tie-breaking in the normal-score transform, no per-gene exclusion of PCs, and the number of PCs set in advance by parallel analysis (`setup/*/qc/pa_npc.tsv`; setpc.R is still reported).
  `--corr_mapsv_args` sets the corrected arms' SV size filter (default `--del 1 --inv 1`; `''` keeps HYENA's default, which drops only DUP < 10 kb; e.g. `--del 1 --dels 1000 --inv 1 --invs 1000 --dups 1000` for 1 kb).
  `--fcutoff` sets HYENA's minimum SV frequency (`-f`, %; default 5 as published).
- `full_corr_indep`: `full_corr` without the 75 PCAWG discovery donors of Yu et al. (`assets/pcawg_paca_discovery_donors.txt`).

`--exclude_batches` (comma-separated RNA batch names) leaves batches out of the full cohort, for sensitivity runs; empty by default.

Per arm: PCs 0..n (n = 10% of N, at most 20), observed and permuted runs (1000 permutations, 100 when >10,000
genes), empirical P with `empiricalp.R`, PC choice with `setpc.R` (lowest PC count reaching 80% of the maximum
number of FDR < 0.1 genes). The original R scripts are fetched at the pinned commit and run unchanged, except:
- `mapsv.R` is run per chromosome of the TSS windows and the outputs stacked (same result; avoids its
  quadratic loops);
- `HYENA.R` gets a result-preserving speed patch (`bin/patch_hyena.R`: PCs tested only until enough are
  found; genes with <3 SV or <3 no-SV donors, which the loop skips anyway, dropped up front; both output
  files checked byte-for-byte against the original by `VERIFY_PATCH`);
- permutations use `bin/pmt_seeded.R` (pmt_exp.R with a seed; within-batch option).
Not run: the GTEx eQTL filter (no uniform germline genotypes). ICGC release-28 project SV calls are not used
(their strand fields are not breakend orientations).
