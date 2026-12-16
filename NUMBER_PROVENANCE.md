# NUMBER_PROVENANCE — draft v0.8

Every headline number in `paper/draft_v0.8.md`, `paper/draft_v0.8.pdf` (ISMB version) and `paper/draft_v0.8_journal.pdf` (journal version) maps to a source file and key/line below. Legacy numbers come from `results/*.json`, `paper/stats_ci.md`, or `pilot-report.md` §16–26. New experiments (P0-1, P0-2, P0-3, P1-4, P1-5, P2-6) come from `results/*.json` produced on 2026-12-16; logs are named next to each entry where applicable. No number was invented; if a number is absent from a source file it is not used.

**v0.8 note:** v0.8 is a format, metadata, citation-verification and consistency release. It added no experiments and changed no experimental number relative to v0.7. The only numeric additions are dataset/protocol descriptors already present in the repository (e.g., the 20-way GRL label space, `scripts/train_lora.py:142` and `scripts/train_lora_v2.py:152`) and the corpus-cutoff date 2025-11-29 (Genos-m Methods, Fang et al., 2026).

Global facts (verified before v0.7): `paper/verified_facts_genos_m.md` (Genos-m architecture/corpus facts; exact checkpoint sum and LoRA counts from `paper/revision_plan_v0.7.md:20`).

## Data and tasks

| Number in draft | Value | Source |
|---|---|---|
| RefSeq feature tables fetched | 1,500 | `results/fetch_stats.json` (fetched 1,500), `pilot-report.md:577` (`card/query_plasmids.fasta` 1,500), `paper/revision_plan_v0.7.md:28` |
| Plasmids with ≥1 usable CDS | 1,455 | `pilot-report.md:113`; `paper/revision_plan_v0.7.md:28` |
| Features after parse fix | 69,478 | `pilot-report.md:113` |
| Plasmids excluded (no usable feature table/CDS) | 45 | 1,500 − 1,455; `paper/revision_plan_v0.7.md:28` |
| Adaptation corpus plasmids / windows | 1,414 / 12,758 | `pilot-report.md:519,552` |
| Finished chromosomes background | 120 | `paper/draft_v0.8.md` §3 Data (background chromosomes) |
| Windows 500 bp T1 / T2 / T3 | 12,146 / 4,542 / 8,440 | `pilot-report.md` §16–26 task tables (legacy `counts`); `paper/draft_v0.8.md` Table 1 |
| Windows 2 kb T1 / T2 / T3 | 6,368 / 2,186 / 4,152 | `results/t1w_base_L12.json:n`, `results/t2w_base_L12.json:n`, `results/t3w_L12.json:n` |
| Eligible genera 500 bp T1/T2/T3 | 39 / 23 / 34 | `results/lgout500_base_T1.json` n_genera=39; T2/T3 from `paper/draft_v0.8.md` §3 Protocol and `paper/stats_ci.md:C` (23 / 34) |
| Eligible genera 2 kb T1/T2/T3 | 27 / 14 / 22 | `paper/stats_ci.md:B` (27 / 14 / 22); `results/lgout_*_2k.json` |
| Holdout-7 genera | Klebsiella, Staphylococcus, Enterococcus, Levilactobacillus, Acinetobacter, Escherichia, Borreliella | `paper/stats_ci.md:A`; `scripts/eval_win.py:HOLD` |

## Genos-m facts

| Number in draft | Value | Source |
|---|---|---|
| Paper-reported total / active | 4.7B / ~0.33B | `paper/verified_facts_genos_m.md`; Fang et al. 2026 |
| Checkpoint-counted total | 4,870,530,048 (~4.87B) | `paper/revision_plan_v0.7.md:20` (`sum(p.numel())` via safetensors header) |
| Active-parameter estimate | ~0.3402B (excl. embed/head) | `paper/revision_plan_v0.7.md:20` |
| Architecture (32 experts top-2, 12 layers, hidden 1024, 16 heads/8 KV, FFN 4096, vocab 128, 1M context, RoPE 50M, SwiGLU, N ignored) | as listed | `paper/verified_facts_genos_m.md`; Fang et al. 2026 |
| LoRA r=16 / r=32 trainable params | 1,376,256 (0.0283%) / 2,752,512 (0.0565%) | `paper/revision_plan_v0.7.md:20` |
| Corpus breakdown | GTDB R220 67,525 (379B, 31.3%); human-associated 102,986 (446B, 36.84%); UHGV phages 57,514 (3.8B, 0.31%); internal MAGs 89,320 (382B, 31.55%) | `paper/verified_facts_genos_m.md`; Fang et al. 2026 |

## Main results (legacy; v0.6 frozen/v4/CARD/ablation)

| Number in draft | Value | Source |
|---|---|---|
| Within-genus frozen 0.99 / random-split 0.908/0.905/0.808 / shuffled 0.572 | as listed | `pilot-report.md` §16–26 (diagnosis); `paper/draft_v0.8.md` §4 Hypotheses rejected |
| Host genus decodable 0.809 (chance 0.143), 4-mer 0.680, GC 0.373 | as listed | `pilot-report.md` §16–26; `paper/draft_v0.8.md` §4 What survives is host-lineage entanglement |
| Single-genus transfer 0.993/1.000/0.999 within; 0.780/0.744/0.617 cross; worst 0.797/0.689/0.459 | as listed | `paper/draft_v0.8.md` §4 What survives is host-lineage entanglement; `pilot-report.md` §16–26 |
| 500 bp frozen 27/7 T1/T2/T3 | 0.827/0.599, 0.841/0.743, 0.718/0.555 | `results/frozen_hold7.json:T1._mean/_min` etc. |
| v1 seed 0 / seed 1 | Table 3 | `results/lora1_hold7.json`, `results/lora1s1_hold7.json` keys `T{1,2,3}._mean/_min` |
| v2 seed 0 / seed 1 | Table 3 | `results/lora2_hold7.json`, `results/lora2s1_hold7.json` |
| v3 seed 0 / seed 1 | Table 3 | `results/lora3_hold7.json`, `results/lora3s1_hold7.json` |
| GRL collapse: 0.788→0.789→0.793 | as listed | `pilot-report.md` §16–26; `paper/draft_v0.8.md` §5 Recipes / GRL negative result |
| Frozen 2 kb 27/7 | 0.875/0.736, 0.845/0.771, 0.775/0.678 | `results/t1w_base_L12.json`, `results/t2w_base_L12.json`, `paper/stats_ci.md:A` (T3) |
| v3 512-token at 2 kb | 0.855/0.727, 0.826/0.700, 0.799/0.669 | `paper/draft_v0.8.md` §5 Context length / Table 4 v3 column; `pilot-report.md` §16–26 |
| v4 unfiltered 2 kb 27/7 | 0.859/0.770, 0.945/0.897, 0.835/0.700 | `pilot-report.md:565`; `results/t1w_v4_L12.json`, `t1w_v4s1_L12.json`, `t2w_v4*`, `t3w_v4*` |
| v4 filtered 2 kb 27/7 | 0.873/0.790, 0.855/0.762, 0.798/0.699 | `pilot-report.md:565`; `results/*_v4filt_L12.json`, `*_v4filt_s1_L12.json` |
| Random-701 2 kb 27/7 | 0.865/0.665, 0.918/0.844, 0.823/0.712 | `pilot-report.md:565`; `results/*_v4ctrl_L12.json`, `*_v4ctrl_s1_L12.json` |
| Paired contrasts 27/7 (unfiltered − frozen etc.) | Table 4 text values | `paper/stats_ci.md:A` lines 24–32 |
| Wide 2 kb frozen / v4 / filtered / random | values in text | `paper/stats_ci.md:B` lines 38–61, 67–78, 84–89, 143–154 |
| Wide 500 bp frozen / v3 | values in text | `paper/stats_ci.md:C` lines 95–112 |
| Context/common-genus comparison | +0.013/+0.006/+0.076 | `paper/draft_v0.8.md` §6 Temporal/context summary; `pilot-report.md` §16–26 |
| T1 saturation: median 731 bp, IQR 587–1,169, 89.8% ≤2 kb, housekeeping 614 bp, 89.2% paired boundary | as listed | `pilot-report.md` §16–26 (`ana_t1sat.py` output); `paper/draft_v0.8.md` §4 T1 saturation paragraph |
| CARD keywords: 357/1,500 plasmids; cat 1,226 0%; erm 596 3%; tet 166 34%; pbp 31 3%; beta-lactamase 76%, TEM 90%, KPC 97%, vancomycin 84%, mcr 83%; holdout percentages | as listed | `pilot-report.md:577`; `paper/draft_v0.8.md` §3 Label audit against CARD |
| CARD-defined tasks 986 / 1,786 windows; 5 holdout genera | as listed | `paper/draft_v0.8.md` §3 Label audit against CARD / §5 CARD results; `results/t2c_base_L12.json:n=986`, `t3c_base_L12.json` |
| CARD F vs v4 vs filtered T2c/T3c | 0.823/0.718, 0.867/0.755, 0.837/0.734; 0.829/0.701, 0.828/0.725, 0.813/0.709 | `results/t2c_base_L12.json`, `t2c_lora4_L12.json`, `t2c_lora4filt_L12.json`, `t3c_*_L12.json` |
| CARD T2c +0.044 p=0.063; T3c −0.001 p=1.0; filtered +0.014 p=0.38 / −0.015 p=0.56 | as listed | `paper/draft_v0.8.md` §5 Label source: CARD-defined ARG tasks; `pilot-report.md` §16–26 |
| CARD wide T2c 0.897/0.902/0.897; T3c 0.903/0.901/0.889 | as listed | `paper/draft_v0.8.md` §5 Label source: CARD-defined ARG tasks; `results/lgout_t2c_*`, `lgout_t3c_*` |
| CARD-concordant subset T2 0.789→0.927 (filtered 0.825); T3 0.797→0.870 (filtered 0.832) | as listed | `results/card_concord_t2w.json`, `results/card_concord_t3w.json` |
| 500 bp SFT T1/T2/T3 | 0.872/0.634, 0.856/0.738, 0.728/0.546 | `results/clf2_T1_base.json`, `clf2_T2_base.json`, `clf2_T3_base.json` |
| Baseline ladder 500 bp | Table 2 | `paper/draft_v0.8.md` Table 2; `results/bench_nt50.json`, `bench_nt500.json` (legacy holdout-selected layers) |

## P0-1 pretraining-overlap audit

| Number in draft | Value | Source |
|---|---|---|
| Plasmids with assembly | 1,343 / 1,500 | `results/p0_1_gtdb_summary.json:n_with_assembly` |
| GTDB R220 species-rep assembly match | 77 / 1,500 (5.13%) | `results/p0_1_gtdb_summary.json:n_gtdb_hit_assembly`, `frac_hit_any` = 0.0513 |
| GTDB R220 any genome-row match | 534 / 1,500 (35.6%) | `results/p0_1_gtdb_summary_all.json:n_gtdb_hit_assembly`, `frac_hit_any` = 0.356 |
| Biosample-only hits | 0 | `results/p0_1_gtdb_summary.json:n_gtdb_hit_biosample`; `p0_1_gtdb_summary_all.json:n_gtdb_hit_biosample` |
| Mash screen assemblies / matched pairs containment ≥0.9 | 62 / 77 of 77 | `results/p0_1_mash_summary.json:n_assemblies_screened, n_query_containment_ge_0.9`; `p0_1_mash_pair_summary.json:matched_pair` |
| Holdout-7 matched species reps | 10 (Klebsiella 1, Acinetobacter 4, Borreliella 5) | `results/p0_1_gtdb_summary.json:per_genus` |
| clean_rep kept/removed T1/T2/T3 | 6,098/270, 2,074/112, 3,930/222 | `results/p0_1_clean_hold7.json:results.clean_rep.*.n_kept/n_removed` |
| clean_rep frozen/v4/filtered T1/T2/T3 | 0.876/0.730; 0.868/0.764, 0.845/0.739; 0.888/0.789, 0.866/0.779 · T2 0.840/0.784; 0.940/0.903, 0.950/0.897; 0.852/0.716, 0.889/0.843 · T3 0.783/0.687; 0.854/0.713, 0.818/0.685; 0.770/0.628, 0.813/0.724 | `results/p0_1_clean_hold7.json:results.clean_rep.*.methods.*` |
| clean_all kept/removed T1/T2/T3 | 3,962/2,406, 1,432/754, 2,724/1,428 | `results/p0_1_clean_hold7.json:results.clean_all.*.n_kept/n_removed` |
| clean_all frozen/v4/filtered T1/T2/T3 | T1 0.853/0.742; 0.871/0.829, 0.847/0.705; 0.862/0.778, 0.878/0.834 · T2 0.819/0.749; 0.916/0.857, 0.927/0.795; 0.817/0.675, 0.847/0.787 · T3 0.753/0.687; 0.827/0.669, 0.815/0.704; 0.731/0.525, 0.784/0.648 | `results/p0_1_clean_hold7.json:results.clean_all.*.methods.*` |
| Eligible genus names in GTDB R220 | T1 70/77, T2 58/62, T3 65/73 | `results/p0_2_gtdb_overlap.json:tasks.T{1,2,3}.in_gtdb_any` |

## P0-2 temporal holdout

| Number in draft | Value | Source |
|---|---|---|
| IDs / FASTA / feature records | 6,404 / 6,154 / 5,854 | `results/fetch_stats.json` |
| PDAT range / size filter | 2025-11-30 to 2026-12-16; 2,000–200,000 bp | `results/fetch_stats.json` / `audit/temporal/fetch_stats` |
| Gate T1 / T2 / T3 windows, genera, eligible | 40,880/203/77; 25,760/200/62; 35,388/202/73 | `results/gate_2000.json`; `results/window_counts.tsv` |
| T1 frozen mean / min (77 genera) | 0.890 / 0.772 (Tropicibacter) | `results/temporal_temporal_t1w_base.json:summary.mean/min/worst`; `n_genera` |
| T2 frozen / v4 / filtered mean, min | 0.798/0.564 (Pseudolactococcus); 0.831/0.603 (Streptomyces); 0.807/0.504 (Streptomyces) | `results/temporal_temporal_t2w_{base,v4,v4filt}.json:summary.mean,min,worst` |
| T3 frozen / v4 / filtered mean, min | 0.771/0.545 (Aliarcobacter); 0.780/0.432 (Cupriavidus); 0.786/0.539 (Cupriavidus) | `results/temporal_temporal_t3w_{base,v4,v4filt}.json:summary.mean,min,worst` |
| T1 v4 / filtered mean, min (77 genera) | 0.904/0.753 (Clavibacter); 0.890/0.707 (Parabacteroides) | `results/temporal_temporal_t1w_{v4,v4filt}.json:summary.mean,min,worst` |
| Table 5 all cells | as printed | `results/temporal_temporal_t{1,2,3}w_{base,v4,v4filt}.json:summary` |
| GTDB genus overlap of eligible genera | T1 70/77, T2 58/62, T3 65/73 | `results/p0_2_gtdb_overlap.json` |

## P0-3 / P1-4 baselines

| Number in draft | Value | Source |
|---|---|---|
| DNABERT-2 2 kb single-pass max tokens | 467 | `results/layer_select_dna2k_*` / tokenizer measurement in `paper/revision_plan_v0.7.md` |
| DNABERT-2 2 kb 27/7 selected layers (L12/L6/L6) | 0.625/0.512, 0.649/0.490, 0.597/0.311 | `results/layer_select_dna2k_t1w.json:selected_by_validation`, `...t2w`, `...t3w` (matches `results/dna2k_*`) |
| DNABERT-2 wide LOO L12 | T1 0.671/0.322 (27), T2 0.672/0.542 (14), T3 0.622/0.441 (22) | `results/lgout_dna2k_t1w.json`, `t2w`, `t3w` |
| NT-v2 50M 2 kb validation-selected layers (L12/L7/L8) | 0.631/0.257, 0.640/0.538, 0.650/0.571 | `results/layer_select_nt50_t1w.json`, `t2w`, `t3w`: selected_by_validation |
| NT-v2 500M 2 kb validation-selected layers (L17/L17/L16) | 0.768/0.653, 0.677/0.559, 0.672/0.514 | `results/layer_select_nt500_t1w.json`, `t2w`, `t3w`: selected_by_validation |
| GENERanno T1 2 kb selected L28 | 27/7 0.871/0.740; wide 27 genera 0.882/0.651 | `results/layer_select_generanno_t1w.json:selected_by_validation`; `results/lgout_generanno_t1w.json` |
| GENERanno T2 2 kb selected L24 | 27/7 0.761/0.625; wide 14 genera 0.842/0.692 | `results/layer_select_generanno_t2w.json:selected_by_validation`; `results/lgout_generanno_t2w.json` |
| GENERanno T3 2 kb selected L28 | 27/7 0.799/0.733; wide 22 genera 0.811/0.503 | `results/layer_select_generanno_t3w.json:selected_by_validation`; `results/lgout_generanno_t3w.json` |
| GENERanno 0.5B / Genos-m ~0.33B active | as stated | `paper/verified_facts_genos_m.md`; Li et al., 2025a (GENERanno) |

## P1-5 mobileOG-db T1

| Number in draft | Value | Source |
|---|---|---|
| Alignments / queries with hits / post-filter alignments / plasmids | 14,650 / 1,473 / 14,164 / 1,453 | `logs/p1_5_mobileog_blast.log`; `p1_5_build_t1_mobileog.py` stdout / `results/p1_5_mobileog_t1_summary.json` |
| T1m windows / positives / negatives / plasmids | 9,336 / 4,668 / 4,668 / 1,335 | `results/p1_5_mobileog_t1_summary.json:n_windows, n_pos, n_neg, n_plasmids` |
| Mean mobileOG coverage pos / neg | 0.981 / 0.0005 | `results/p1_5_mobileog_t1_summary.json:mean_cov_pos, mean_cov_neg` |
| T1m frozen | 0.848 / 0.786 (27/7 split) | `results/t1m_base_L12.json:mean,min` |
| T1m v4 seed 0 / seed 1 | 0.844 / 0.720; 0.838 / 0.720 | `results/t1m_v4_L12.json`, `t1m_v4_s1_L12.json:mean,min` |
| T1m genus-filtered seed 0 / seed 1 | 0.846 / 0.712; 0.841 / 0.726 | `results/t1m_v4filt_L12.json`, `t1m_v4filt_s1_L12.json:mean,min` |

## P2-6 2 kb SFT

| Number in draft | Value | Source |
|---|---|---|
| T1 2 kb SFT seed 0 / seed 1 | 0.9178/0.8526; 0.9232/0.8382 | `results/clf2_2k_T1_s0.json`, `results/clf2_2k_T1_s1.json` |
| T2 2 kb SFT seed 0 / seed 1 | 0.8714/0.7351; 0.9008/0.8366 | `results/clf2_2k_T2_s0.json`, `clf2_2k_T2_s1.json` |
| T3 2 kb SFT seed 0 | 0.8182 / 0.6512 | `results/clf2_2k_T3_s0.json:mean, min` |
| T3 2 kb SFT seed 1 | 0.8297 / 0.7441 | `results/clf2_2k_T3_s1.json:mean, min` |

## Baseline / layer-selection disclosures

| Number in draft | Value | Source |
|---|---|---|
| DNABERT-2 117M, human + 134 species, 512 BPE tokens | as stated | `paper/verified_facts_genos_m.md`; Zhou et al., 2024 (DNABERT-2) |
| NT-v2 500-bp legacy holdout-selected layers | L6/L7, L10/L14/L9 (T1/T2/T3) | `paper/draft_v0.8.md` §3 Baselines and Genos-m / Table 2 note; `scripts/eval_bench.py:62` (documented in `paper/revision_plan_v0.7.md`) |
| 4-mer / GC 2 kb values | 4-mer 0.653/0.541/0.552; GC 0.633/0.545/0.526 | `paper/draft_v0.8.md` §6 Temporal/context summary; `results/t1w_simple.json`, `t2w_simple.json`, `t3w_simple.json` |
| 500 bp 4-mer / GC | 0.617/0.585/0.588; 0.561/0.537/0.445 | `paper/draft_v0.8.md` Table 2 |
| CNN 500 bp | 0.712/0.457, 0.666/0.498, 0.636/0.489 | `paper/draft_v0.8.md` Table 2 |
| 500 bp DNABERT-2 / NT-v2 50M / 500M means | Table 2 | `paper/draft_v0.8.md` Table 2; `results/bench_nt50.json`, `bench_nt500.json` |

## Notes on rounding and definitions

- Table 4 v4/random/filtered values are rounded as in `pilot-report.md:565` and `paper/stats_ci.md`; paired differences/CIs come from `paper/stats_ci.md` (20,000 bootstrap resamples, sign-flip test).
- "Worst genus" in Table 4 follows the v0.6 definition (minimum over genera and seeds / pooled seed-min) as recorded in `pilot-report.md:565`; paired tests use seed-averaged per-genus AUROC as in `paper/stats_ci.md`.
- No-hit in P0-1 means no detectable overlap in the audited GTDB R220 component only; it is not evidence of "provably unseen". Other Genos-m corpus components and the 89,320 internal MAGs were not auditable.
- Temporal holdout CIs and p-values, where reported, are computed from the completed `results/temporal_temporal_*.json` files and `paper/stats_ci.md`; no value is filled in advance.
- Table 2 footnote semantics (v0.8): single values are mean AUROC only; worst-genus AUROC was not computed for GC and 4-mer; `—` means not run.
- GRL 20-way label space (v0.8 clarification): top 20 host genera in the adaptation corpus with ≥20 plasmids each (`scripts/train_lora.py:142`, `scripts/train_lora_v2.py:152`); distinct from the seven-holdout-genus 0.143-chance probe in §4.
- Corpus cutoff 2025-11-29 (v0.8 clarification): access date of the NCBI Pathogen Detection/PMDB component of the Genos-m pretraining corpus (Fang et al., 2026, Methods).
- Data versions/access dates (v0.8): RefSeq temporal fetch 2026-12-16 (`results/fetch_stats.json`); GTDB R220; CARD v3.2.9; mobileOG-db 2.0.1-90 (Zenodo 10.5281/zenodo.15017925, published 2025-03-12).