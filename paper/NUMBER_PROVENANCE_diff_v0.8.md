# NUMBER_PROVENANCE difference — v0.7 → v0.8

Date: 2026-12-16. Compared files: `paper/draft.md` (v0.7) vs `paper/draft_v0.8.md`; `NUMBER_PROVENANCE.md` v0.7 vs v0.8; `paper/draft_v0.8_journal.pdf` uses the same text/numbers.

## Bottom line

**Zero experimental numbers were added, removed, or changed.** All values in v0.8 remain the same values recorded in `results/*.json`, `paper/stats_ci.md`, or `pilot-report.md` as mapped in `NUMBER_PROVENANCE.md`. The v0.8 text changes are limited to formatting, author-year citations, metadata, figure order/callouts, footnotes, and clarification sentences. No experiment was run for v0.8.

## What changed in `NUMBER_PROVENANCE.md`

- Header/scope updated from v0.7 to v0.8 (`paper/draft_v0.8.md`, `paper/draft_v0.8.pdf`, `paper/draft_v0.8_journal.pdf`).
- 21 stale line-number references of the form `paper/draft_v0.6.md:<line>` were replaced by named v0.8 sections/tables (e.g. `§4 Hypotheses rejected`, `§5 Recipes / GRL negative result`, `Table 2`). Numeric values in those rows were not touched.
- Numeric citation markers `[4]` / `[8]` in provenance notes replaced by author-year labels (`Zhou et al., 2024 (DNABERT-2)`, `Li et al., 2025a (GENERanno)`).
- Stale placeholder sentence "Temporal holdout CIs and p-values ... only after the runs finish; nothing is filled in advance" replaced by a completed-data statement: temporal results come from `results/temporal_temporal_*.json` and `paper/stats_ci.md`.
- "server; pull to local" removed from the P2-6 SFT row; the two files `results/clf2_2k_T1_s0.json` and `clf2_2k_T1_s1.json` are present in the local/release repo.
- Added v0.8 clarification rows (no new experimental values):
  - Table 2 footnote semantics: single values = mean AUROC only; `—` = not run.
  - GRL 20-way label space: top 20 host genera in the adaptation corpus with ≥20 plasmids each — source `scripts/train_lora.py:142`, `scripts/train_lora_v2.py:152`; distinct from the seven-holdout-genus 0.143-chance probe of §4.
  - Corpus cutoff 2025-11-29: access date of the NCBI Pathogen Detection/PMDB component of the Genos-m pretraining corpus (Fang et al., 2026, Methods).
  - Data versions/access dates: RefSeq temporal fetch 2026-12-16 (`results/fetch_stats.json`); GTDB R220; CARD v3.2.9; mobileOG-db 2.0.1-90 (Zenodo 10.5281/zenodo.15017925, published 2025-03-12).

## New descriptive numbers in v0.8 text and their sources

| Text addition | Number | Source |
|---|---|---|
| §5 20-way GRL label space (top 20 host genera, ≥20 plasmids each) | 20; 20 | `scripts/train_lora.py:142`; `scripts/train_lora_v2.py:152` |
| §5 restatement of the GRL failure values (same values already in §5/§4) | 0.788 → 0.789 → 0.793; chance 0.143 | `pilot-report.md` §16–26; `paper/draft_v0.6.md:116` (unchanged; merely repeated to contrast the two protocols) |
| §3 temporal cutoff date | 2025-11-29 | Fang et al., 2026, Methods (Genos-m corpus access date) |
| §8 dataset versions/dates | RefSeq Dec 2026 / 2026-12-16; GTDB R220; CARD v3.2.9; mobileOG-db 2.0.1-90; 2025-03-12; DOI 10.5281/zenodo.15017925 | `results/fetch_stats.json`; public dataset releases and Zenodo/DataCite record |
| Abstract/§8 citation and metadata updates | no numeric experimental values | `paper/citation_verification_v0.8.md` |

## Verification performed

- Text/vs-v0.7 numeric diff: all changed numeric tokens are citation years, reference-list years, dataset versions/dates, DOI components, repeated values from §4/§5, or the 20-way descriptor listed above; no AUROC, CI, p-value, count, or model parameter value changed.
- PDF page checks: `paper/draft_v0.8.pdf` = 9 pages; `paper/draft_v0.8_journal.pdf` = 11 pages.
- Abstract word count: 243 whitespace tokens including the five structured headings, excluding `Keywords:`.
- No `[CITATION-CHECK]` remains; all 23 references resolved and matched.
- `paper/stats_ci.md` regenerated from committed JSONs in a temporary root reproduces the same reported CIs/p-values (with the same rounding conventions; e.g. 0.944/0.945 display rounding as in the existing files).

## Remaining non-numeric placeholders

`[AUTHOR-INFO: corresponding email]`, `[AUTHOR-INFO: ORCIDs]`, `[AUTHOR-INFO: email]`, `[AUTHOR-INFO: Zenodo DOI]`, `[AUTHOR-INFO: confirm roles]`, `[AUTHOR-INFO: confirm]`, `[AUTHOR-INFO: funding statement]`, `[AUTHOR-INFO: exact tool names/versions and dates]` — all are author-provided metadata, not experimental numbers; checklist in `paper/AUTHOR_INFO_REQUIRED.md`.