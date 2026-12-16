# Lineage Entanglement in Genomic Foundation Models — v0.7 reproducibility repository

This repository accompanies the manuscript **"Lineage Entanglement in Genomic Foundation Models: A Leave-Genus-Out Benchmark for Mobile Genetic Elements, and What Continued Pretraining Can and Cannot Fix"** (v0.7, 2026-12-16). It contains the task builders, evaluation scripts, per-genus result JSON files, figures, number-provenance table and manuscript source needed to audit every headline number.

## What is here

- `paper/draft.md`, `paper/draft_v0.7.pdf`: manuscript source and rendered PDF.
- `paper/references.bib`: bibliography with DOIs/arXiv identifiers.
- `paper/stats_ci.md`: bootstrap/sign-flip statistics behind the reported confidence intervals and p-values.
- `NUMBER_PROVENANCE.md`: maps every headline number to a results JSON key or a section of `pilot-report.md`.
- `pilot-report.md`: full experimental log (sections 16–26 cover the v0.7 external-validity checks); compute-host identifiers are redacted.
- `results/`: per-genus AUROC JSONs and audit summaries. Large embedding tensors (`.npz`) are not stored here; scripts regenerate them.
- `figures/`: manuscript figures.
- `scripts/`: data/task builders, embedding, LoRA training, evaluation, audit and plotting scripts.

## Data and model sources

- RefSeq complete plasmids and feature tables (NCBI); the primary benchmark uses 1,455 plasmids with parseable CDS from 1,500 fetched feature tables.
- GTDB R220 metadata and representative assemblies; UHGG/AWI-Gen2/gcMeta/IMGG/CGR/HROM and PMDB are public corpus components listed in the Genos-m paper (`doi:10.64898/2026.05.21.726868`).
- CARD v3.2.9 protein homologs; mobileOG-db 2.0.1-90; DIAMOND and Mash for homology/sketching.
- Genos-m checkpoint and GENERanno-prokaryote-0.5b-base (Hugging Face); NT-v2 50M/500M and DNABERT-2 for baselines.

The 89,320 internal gut MAGs in the Genos-m pretraining corpus are not public and cannot be audited; see the Limitations section of the manuscript.

## Reproducing the pipeline

All scripts assume a Linux host with PyTorch/CUDA and a project root; set `ROOT` (or edit the `ROOT=/Date/...` line in the shell wrappers) to your local checkout. The main Python environment is documented in `scripts/` wrappers; `embed_generanno.py` requires a transformers 4.x environment because GENERanno is incompatible with transformers 5.x.

Representative commands (see the shell wrappers and `paper/draft.md` §8 for the complete list):

```bash
python scripts/build_tasks.py            # 500-bp windows for T1/T2/T3
python scripts/build_win2k.py            # 2-kb windows
python scripts/build_card_tasks.py      # CARD-defined T2c/T3c
python scripts/p1_5_build_t1_mobileog.py mobileog/mobileog_hits.tsv t1m_2k
python scripts/embed_tasks2.py <fasta> <out.npz> 2048
python scripts/embed_tasks_lora.py <adapter_dir> <fasta> <out.npz> 2048
python scripts/eval_win.py <emb.npz> audit/<task>.tsv <tag>
python scripts/eval_lgout_w.py <emb.npz> audit/<task>.tsv <layer> <tag>
python scripts/p0_1_*                     # overlap audit and clean-subset rerun
python scripts/p0_2_*                     # temporal holdout build/eval
python scripts/stats_ci.py                # bootstrap / sign-flip tables
```

## Provenance and wording rules

- Every reported number is traced in `NUMBER_PROVENANCE.md` to a `results/*.json` file and key (or to a named section of `pilot-report.md`).
- "Clean" means **no detectable overlap in the audited GTDB R220 component**, not provably unseen. The UHGG/AWI-Gen2/gcMeta/IMGG/CGR/HROM, PMDB, phage and internal-MAG components were not auditable in this study.
- Held-out genera are **adapter-level zero-shot**, not backbone-level zero-shot: 70/77 T1-, 58/62 T2- and 65/73 T3-eligible genus names occur in GTDB R220.

## License and AI disclosure

Code is released under the MIT License; manuscript text, figures and result tables are released under CC-BY-4.0. AI systems are not authors and take no responsibility for the work; AI assistance is disclosed in the manuscript (Methods/Acknowledgments and §8).

## Contact

See the corresponding-author information in `paper/draft_v0.7.pdf`.