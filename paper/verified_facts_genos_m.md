# Verified facts: Genos-m (source: Fang et al., bioRxiv 2026-05-24, doi:10.64898/2026.05.21.726868; human-verified fact sheet, 2026-12-16)

These facts were manually verified against the Genos-m paper and the released checkpoint before v0.7 and take precedence over earlier assumptions in draft v0.6. Checkpoint-counted parameter numbers and LoRA parameter counts were measured with `sum(p.numel())` / safetensors headers (see `paper/revision_plan_v0.7.md:20`).

## Architecture / objective
- 4.7B total parameters (paper-reported); ~0.33B active; MoE with 32 experts, top-2 routing; 12 layers; attention hidden size 1024; 16 attention heads / 8 KV groups (GQA); MoE FFN hidden 4096; vocabulary 128 single nucleotides; 1M context; RoPE base 50M; SwiGLU; next-token objective; N/unknown bases are not counted in the loss.
- Checkpoint arithmetic: 32 × 12 × 3 × 1024 × 4096 ≈ 4.83B plus attention ≈ 4.87B. Summing `p.numel()` over the checkpoint gives 4,870,530,048 (~4.8705B); active-parameter estimate ~0.3402B excluding embedding/head (~0.3407B including), matching the paper's ~0.33B.

## Pretraining corpus (~1.2T tokens)
- GTDB R220: 67,525 genomes, 379B tokens (31.3%).
- Public human-associated prokaryotes: 102,986 genomes, 446B tokens (36.84%), from UHGG/AWI-Gen2/gcMeta/IMGG/CGR/HROM/PMDB.
- UHGV phages: 57,514 genomes, 3.8B tokens (0.31%).
- Internal gut MAGs: 89,320 genomes, 382B tokens (31.55%).
- Contigs are joined with `#`; runs of >3 consecutive N are converted to `@`; reverse-complement augmentation p=0.5.
- QC: CheckM completeness >90%, contamination <1%; phage CheckV complete/HQ >90%.
- PMDB is based on NCBI Pathogen Detection, accessed 2025-11-29.
- Plasmids are NOT a documented corpus design component (phages are); plasmids may enter incidentally with isolate assemblies.

## Exposure / leave-genus-out facts
- The Genos-m paper itself uses genus-disjoint splits: BacBench essential-gene (same genus in one split) and whole-genome phenotype (genus-level 7:1:2).
- Its ARG-detection result (0.9896 AUROC) uses the GenerAnno setting (CARD-positive vs length-matched non-AMR RefSeq negatives) and does not declare genus-disjoint splits.
- LoRA r=16/32 on q/k/v/o gives 1.4M/2.8M trainable parameters (0.03–0.06% of total); exact counts 1,376,256 (0.0283%) and 2,752,512 (0.0565%).
- The paper says "byte-level"-equivalent tokenization in earlier drafts; v0.7 calls it "single-nucleotide (vocab 128)" because the tokenizer is single-nucleotide, not byte-level.

## Other verified baseline facts
- DNABERT-2 is a multi-species model (human + 134 species), not a human-genome BERT; its 512 limit is BPE tokens, not bp. At 2 kb our windows use at most 467 tokens and fit in one pass.
- NT-v2 50M is 12 layers; NT-v2 500M is 30 layers. Earlier 500-bp baseline layers were selected on the seven holdout genera (`eval_bench.py:62`); v0.7 adds validation-genera CV selection for 2-kb layers.