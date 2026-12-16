# Lineage Entanglement in Genomic Foundation Models — v0.8 reproducibility repository

This repository accompanies the manuscript **"Lineage Entanglement in Genomic Foundation Models: A Leave-Genus-Out Benchmark for Mobile Genetic Elements, and What Continued Pretraining Can and Cannot Fix"** (v0.8, 2026-12-16; manuscript PDF, journal-version PDF, markdown source, and BibTeX in `paper/`). It contains the task builders, evaluation and audit scripts, per-genus result JSONs, figure code, number-provenance table, and fixed accession list needed to audit or recompute every table and figure.

No experimental number changed between v0.7 and v0.8. The v0.8 release fixes manuscript formatting/metadata/citations and makes the repository self-contained for reproduction.

## What is here

- `paper/draft_v0.8.pdf` — ISMB/OUP 9-page version; `paper/draft_v0.8_journal.pdf` — 11-page journal/bioRxiv version; `paper/draft_v0.8.md` — source text; `paper/draft_v0.8.docx`, `paper/draft_v0.8_journal.docx` — Word sources.
- `paper/references.bib` — 23 references, author–year style, with DOIs/arXiv IDs.
- `paper/stats_ci.md` — percentile-bootstrap CIs and paired sign-flip tests behind the reported intervals and p-values.
- `paper/citation_verification_v0.8.md` — resolution status for all 23 references.
- `NUMBER_PROVENANCE.md` — maps every headline number to a results JSON key or a named section of `pilot-report.md`.
- `pilot-report.md` — full experimental log; sections 16–26 cover the legacy and v0.7 external-validity checks. Compute-host identifiers are redacted.
- `data2/accessions.tsv` — fixed list of the 1,500 primary RefSeq plasmid accessions, with host genus, assembly accession, biosample, title, length and release metadata (snapshot of the input set; 1,500 unique accessions).
- `results/` — per-genus AUROC JSONs, audit summaries and the fixed accession/overlap tables. Large embedding tensors (`.npz`), FASTAs, feature tables and full window-level `audit/*.tsv` files are not committed; they are deterministic rebuilds and are described below.
- `figures/` — manuscript and supplementary figure PNGs.
- `scripts/` — data/task builders, embedding, LoRA/CPT, SFT, probing, audit and plotting scripts.
- `requirements.txt` — Python/CUDA environment used for the reported runs.

## Quick start (figures and statistics only; no GPU needed)

```bash
git clone https://github.com/shawncsx/plasmid-gfm.git
cd plasmid-gfm
python -m venv .venv && source .venv/bin/activate   # optional
pip install -r requirements.txt

# The four manuscript figures read committed results/*.json directly.
python scripts/plot_main4.py        # Figure 1 -> figures/main_figure4.png
python scripts/plot_filtered.py     # Figure 2 -> figures/filtered_zero_shot.png
python scripts/plot_card.py         # Figure 3 -> figures/card_second_source.png
python scripts/plot_v07_checks.py   # Figure 4 -> figures/v07_new_checks.png

# Recompute all bootstrap CIs and paired sign-flip tests -> paper/stats_ci.md
python scripts/stats_ci.py
```

Plotting/statistics scripts locate the repository root from their own path; set `PLASMID_GFM_ROOT=/path/to/plasmid-gfm` if you run them from elsewhere. Pipeline scripts (embedding/training/eval) use a `ROOT` constant; set it to your local checkout or symlink the checkout to the path named in those scripts. `scripts/mk_tf4_env.sh` documents the separate transformers 4.46 environment needed for GENERanno and DNABERT-2 embedding.

## Data, accessions and rebuilds

- Primary benchmark: 1,500 completely sequenced RefSeq plasmids fetched with feature tables; 1,455 had ≥1 parseable CDS and form the benchmark; 1,414 entered the adaptation corpus. `data2/accessions.tsv` lists all 1,500 accessions with the host genus used for leave-genus-out splits.
- Post-cutoff temporal set: RefSeq complete plasmids with PDAT 2025-11-30 to 2026-12-16 (query and counts in `results/fetch_stats.json`: 6,404 IDs, 6,154 FASTAs, 5,854 feature records).
- Other public sources: GTDB R220 metadata and representative genomes; CARD v3.2.9 protein homolog model; mobileOG-db 2.0.1-90 (Zenodo doi:10.5281/zenodo.15017925, published 2025-03-12; paper AEM 2022, 88(18):e00991-22); Genos-m checkpoint (Hugging Face); GENERanno-prokaryote-0.5b-base (transformers 4.46 environment); NT-v2 50M/500M and DNABERT-2 baselines.
- The 89,320 internal gut MAGs in the Genos-m pretraining corpus are private and cannot be audited; see Limitations in the manuscript.
- To rebuild task files from raw downloads (requires the raw FASTAs/features described in the script docstrings): `python scripts/build_tasks.py` (500-bp T1/T2/T3), `python scripts/build_win2k.py T1 t1w`, `python scripts/build_win2k.py T2 t2w`, `python scripts/build_t3w.py` (2-kb T3), `python scripts/build_card_tasks.py build` (CARD-defined T2c/T3c), `python scripts/p1_5_build_t1_mobileog.py <mobileog_hits.tsv> t1m_2k`, and `python scripts/p0_2_build_temporal_tasks.py --width 2000 --outdir audit/temporal`. These print the window counts reported in Table 1. Window-level `audit/*.tsv` files are regenerated locally and excluded from git because of size; the per-genus summary JSONs are committed.

## Reproducing each manuscript table

| Table | What it reports | Command / source |
|---|---|---|
| Table 1 | Task definitions and 500-bp/2-kb window counts | `python scripts/build_tasks.py`; `python scripts/build_win2k.py T1 t1w`; `python scripts/build_win2k.py T2 t2w`; `python scripts/build_t3w.py` (each prints `plasmids`, `windows`, `neg`, `pos`); counts are recorded in `pilot-report.md` §16–26 |
| Table 2 | Baseline ladder on the fixed 27/7 split (mean / worst-genus AUROC) | `python scripts/plot_main4.py` (Figure 1B plots the 500-bp ladder); exact values are in `results/frozen_hold7.json`, `results/bench_nt50.json`, `results/bench_nt500.json`, `results/t1w_simple.json`, `results/t2w_simple.json`, `results/t3w_simple.json`, `results/dna2k_t1w_L12.json`, `results/dna2k_t2w_L12.json`, `results/dna2k_t3w_L12.json`, `results/layer_select_nt50_t*.json`, `results/layer_select_nt500_t*.json`, `results/layer_select_generanno_t*.json`; legacy 500-bp CNN/GC/4-mer rows are in `pilot-report.md` §18.1–18.2 |
| Table 3 | 500-bp adaptation on the 27/7 split (v1/v2/v3, two seeds) | Read directly from `results/lora1_hold7.json`, `lora1s1_hold7.json`, `lora2_hold7.json`, `lora2s1_hold7.json`, `lora3_hold7.json`, `lora3s1_hold7.json`; CIs/tests via `python scripts/stats_ci.py` |
| Table 4 | 2-kb LoRA adaptation and controls (frozen, v3-512, v4 unfiltered, random-701, genus-filtered) | Read from `results/t1w_base_L12.json`, `t2w_base_L12.json`, `t3w_L12.json`; `t1w_v4_L12.json`/`t1w_v4s1_L12.json` (same for T2/T3); `t*_v4ctrl*`, `t*_v4filt*`; v3-512 legacy rows in `pilot-report.md` §25; paired contrasts via `python scripts/stats_ci.py` |
| Table 5 | Post-cutoff temporal holdout (2 kb, LOO over all eligible genera) | Read from `results/temporal_temporal_t{1,2,3}w_{base,v4,v4filt}.json` (`summary.mean`, `summary.min`); gate counts in `results/gate_2000.json` and `results/window_counts.tsv`; probe command: `python scripts/p0_2_eval_temporal_torch.py <emb.npz> audit/temporal/<task>.tsv temporal_<task>_<tag> L12` |

`NUMBER_PROVENANCE.md` lists the exact file:key mapping for every headline value in the text and each table.

## Reproducing each manuscript figure

| Figure | Caption content | Command | Output |
|---|---|---|---|
| Figure 1 | 2-kb performance (A) and 500-bp baseline ladder (B) | `python scripts/plot_main4.py` | `figures/main_figure4.png` |
| Figure 2 | Corpus filtering and lineage locality (A) / zero-shot vs in-corpus genera (B) | `python scripts/plot_filtered.py` | `figures/filtered_zero_shot.png` |
| Figure 3 | CARD keyword confirmation (A) / CARD-defined T2c/T3c results (B) | `python scripts/plot_card.py` | `figures/card_second_source.png` |
| Figure 4 | External-validity checks: overlap clean subsets (A), GENERanno baseline (B), mobileOG-db T1 (C), temporal holdout (D) | `python scripts/plot_v07_checks.py` | `figures/v07_new_checks.png` |

All four figure scripts read only `results/*.json` and `figures/` output; no raw data or GPU is required.

## Seeds and protocol details

- Task window builders use fixed seed 0 (`build_tasks.py`, `build_win2k.py`, `build_card_tasks.py`, `p1_5_build_t1_mobileog.py`; temporal builder default `--seed 0`), with at most 8 positives/8 negatives per plasmid per task (6/class for CARD/mobileOG/temporal rebuilds) and window widths 500 bp or 2 kb.
- LoRA/CPT recipes v1–v3 were run with seeds 0 and 1; v4 (2 kb) and its random-701/genus-filtered controls were run with seeds 0 and 1; temporal adapters use seed 0. SFT at 2 kb uses seeds 0 and 1.
- Probe: L2-normalized features, standardized, logistic regression (`lbfgs`, `max_iter=600`); temporal evaluation uses the same objective solved by torch LBFGS (C=1, 16 threads).
- Uncertainty: percentile bootstrap over genera (20,000 resamples); paired sign-flip test on per-genus differences (exact for ≤14 genera, 40,000 random flips otherwise), seed `20261216` in `scripts/stats_ci.py`.
- Preprocessing/training details and all negatives/caveats are in `pilot-report.md` and manuscript §7 (limitations i–xv).

## Provenance and wording rules

- Every reported number is traced in `NUMBER_PROVENANCE.md` to a `results/*.json` file and key (or to a named section of `pilot-report.md`).
- "Clean" means **no detectable overlap in the audited GTDB R220 component**, not provably unseen. The UHGG/AWI-Gen2/gcMeta/IMGG/CGR/HROM, PMDB, phage and internal-MAG components were not auditable in this study.
- Held-out genera are **adapter-level zero-shot**, not backbone-level zero-shot: 77/1,500 plasmids match GTDB R220 species representatives and 534/1,500 match any GTDB R220 row; 70/77 T1-, 58/62 T2- and 65/73 T3-eligible genus names occur in GTDB R220.
- The temporal cutoff 2025-11-29 is the access date of the NCBI Pathogen Detection/PMDB component of the Genos-m pretraining corpus (Fang et al., 2026, Methods); temporal results are on mostly known genera and are not an unseen-lineage test.

## License and AI disclosure

Code is released under the MIT License; manuscript text, figures and result tables are released under CC-BY-4.0. AI systems are not authors and take no responsibility for the work; AI assistance is disclosed in manuscript §8 (and the exact tool names/versions/dates remain to be filled by the authors before submission).

## Contact

Corresponding author: Jun Zhang (Shenzhen University); manuscript contact details are in `paper/draft_v0.8.pdf` once the author-info placeholders are filled.