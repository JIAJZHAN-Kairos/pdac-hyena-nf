# pdac-hyena-nf

HYENA (Yu et al., *Nucleic Acids Res* 2024, doi:10.1093/nar/gkae646; code
[yanglab-computationalgenomics/HYENA](https://github.com/yanglab-computationalgenomics/HYENA) at 638abc7)
run on PDAC on AWS Batch / Seqera.

Arms
- `pcawg_repro`: the paper's PCAWG Panc-AdenoCA tumours (PCAWG joint FPKM, consensus SV/CN/purity, age + sex,
  GRCh37 / GENCODE v19) to reproduce the TOB1-AS1 call.
- `full_asis`: our cohort (Esvee or PCAWG consensus SVs, five RNA batches, purity + gene CN + sex), HYENA as published.
- `full_batch`: `full_asis` plus RNA batch as a covariate (`--type`) and within-batch permutation.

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
