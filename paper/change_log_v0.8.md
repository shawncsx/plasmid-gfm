# Change log — draft v0.7 → v0.8

Date: 2026-12-16. Scope: formatting, metadata, citation verification and consistency only. No experiments were added or re-run; no experimental number was changed. All values remain traceable in `NUMBER_PROVENANCE.md` and `paper/stats_ci.md`.

## 1. Blocking fixes (A1–A6)

### A1. PDF / LaTeX text-extraction regression
- **Root cause (confirmed on `paper/_tmp_word/build_docx_v07.py`):** the Heading 1 branch sliced `first[4:]` although `"## "` is 3 characters, so every Heading 1 lost its first character (`Abstract`→`bstract`, `References`→`eferences`, `1. Introduction`→`. Introduction`, etc.). The word-internal gaps (`rep resentation`, `p lasmid`, …) came from extracting justified Word paragraphs (`WD_ALIGN_PARAGRAPH.JUSTIFY` on body/list/captions), not from a font or ToUnicode bug; v0.7 had no `.tex` source and was exported from Word.
- **Fix:** `build_docx_v08.py` now slices `first[3:]`; all Normal/List/caption body text is left-aligned (also OUP house style); tables/figures/captions use the same left alignment; figure widths are unchanged. Both PDFs are freshly exported from Word 2024 (`ExportAsFixedFormat`, PDF).
- **Validation:** `paper/draft_v0.8.pdf` = 9 pages; `paper/draft_v0.8_journal.pdf` = 11 pages. `pypdf` and `pdftotext -layout` extraction shows `Abstract`, `References`, `1. Introduction` … `9. Declarations` complete. None of the reported broken tokens (`rep resentation`, `p lasmid`, `g enera`, `identit y`, `linea g e`, `ada p tation`, `cor p us`, `p retrainin g`, `ProteinGy m`, etc.) occur. Remaining line-break hyphens (e.g. `antimicrobial-resistance`) are ordinary PDF line-end hyphenation, not missing characters.
- **Alt text:** each figure now carries a descriptive `descr` attribute in the DOCX (verified for Figures 1–4: "Figure 1. Two-panel bar chart…", etc.).

### A2. Author metadata and declarations
- Front matter has been updated to `Shuoxiang Chen, Jun Zhang*` and `Shenzhen University, Shenzhen, China`, with a corresponding-author email/ORCID line; the remaining author-provided values are explicit `[AUTHOR-INFO: …]` placeholders (9 occurrences in the v0.8 Markdown; listed in `paper/AUTHOR_INFO_REQUIRED.md`).
- Abstract `Contact` now reads `Corresponding author: [AUTHOR-INFO: email].`; `Availability and Implementation` carries `Zenodo [AUTHOR-INFO: Zenodo DOI]`; `Supplementary Information` reads "Supplementary data are available online at Bioinformatics."; 5 keywords added.
- Added `## 9. Declarations` with a CRediT statement (proposed roles), Conflict of Interest default (`The authors declare no competing interests.`), and a Funding placeholder. ISMB proceedings are not double-blind, so author names/affiliation are shown.
- Abstract word count: **243 tokens** including the five structured headings and excluding the `Keywords:` line (233 excluding headings), ≤250. Five headings are exactly `Motivation`, `Results`, `Availability and Implementation`, `Contact`, `Supplementary Information`.
- AI use disclosure retained in §8 with the policy (AI not authors, authors take responsibility) and `[AUTHOR-INFO: exact tool names/versions and dates]` placeholder.

### A3. Citations and bibliography
- All 23 references were re-resolved on 2026-12-16 (Crossref/DataCite/arXiv API); details and the per-reference match table are in `paper/citation_verification_v0.8.md`. No `[CITATION-CHECK]` remains.
- `[7]` BacBench: upgraded to **NeurIPS 2026 Evaluations and Datasets Track; arXiv:2612.13125**; arXiv `journal_ref` confirms the track. The obsolete "withdrawn OpenReview ICLR 2026 submission" note was removed. "Spotlight" is not claimed because the arXiv record does not confirm it.
- `[23]` mobileOG-db 2.0.1-90: Zenodo DOI `10.5281/zenodo.15017925` resolves via DataCite (title `mobileOG-db_2.0.1-90 [pre-release]`, creator Brown, Connor, 2025-03-12); retained as dataset entry alongside the 2022 AEM paper.
- `[3]` NT-v2: unified to 2025 issue (`Nature Methods` 22(2):287–297; online 28 Nov 2024), with a note in the `.bib`.
- Verified/fixed: DNABERT-2 author order (Zhou, Ji, Li, Dutta, Davuluri, Liu); Evo 2 volume/pages 652(8112):1349–1361; LAMBDA article number `lqag103` (NAR GAB 8(3), 2026); GENOS `giaf132`; Evo `eado9336`; mobileOG-db `e00991-22`; Mash `132`; TAPE bioRxiv `10.1101/676825`; ProteinGym NeurIPS pages 64331–64379 + bioRxiv `10.1101/2023.12.07.570727` (author list corrected against Crossref, title kept as the official NeurIPS title).
- Numbered citations `[1]`–`[23]` were converted to **author–year** in text and to an alphabetically ordered reference list (Oxford SCIMED style). `paper/references.bib` was rewritten with 23 matching entries (author–year-ready, DOIs/arXiv IDs, article numbers, dataset URL). All 23 entries are cited in text; no numeric citation brackets remain.

### A4. Public reproducibility repository
- `https://github.com/shawncsx/plasmid-gfm` is public; v0.8 release commits `ed33e18` / `42eaebb` were pushed to `main`.
- `README.md` now gives the complete commands for every table and figure (`plot_main4.py`, `plot_filtered.py`, `plot_card.py`, `plot_v07_checks.py`, `stats_ci.py`), data sources, rebuild commands, seeds, environment, and provenance wording rules.
- Added `requirements.txt` with the tested environment (Python 3.12.15, CUDA 12.8; torch 2.10.0, transformers 5.24.1, peft 0.22.0, scikit-learn 1.8.0, numpy 2.3.5, scipy 1.17.0, pandas 3.0.1, matplotlib 3.10.8; separate transformers 4.46 note for GENERanno/DNABERT-2).
- Added `data2/accessions.tsv`: fixed 1,500 unique primary RefSeq plasmid accessions with host genus, assembly accession, biosample and metadata (snapshot of the input set).
- Plotting/statistics scripts were made checkout-relative (`PLASMID_GFM_ROOT` or script path), and verified in a clean temporary root: all four figures and `paper/stats_ci.md` regenerate from committed JSONs without GPU or raw data.
- `NUMBER_PROVENANCE.md` updated to v0.8: old `draft_v0.6.md` line-number references replaced with named v0.8 sections; stale "must come after runs finish" sentence replaced; numeric values unchanged.
- `release/plasmid-gfm-v0.8.zip` rebuilt (sanitized; no internal host/user/credential strings; leak check passed).
- Zenodo DOI remains pending author upload/token (`[AUTHOR-INFO: Zenodo DOI]`).

### A5. Format and length
- ISMB version: OUP-style page size/margins with 10-pt body (line spacing 1.04), 7.8-pt table text, 8.5-pt captions, 14-cm figures; **9 pages** including title, abstract, Tables 1–5, Figures 1–4 and references.
- Journal/bioRxiv version: 11-pt body, 15-cm figures, **11 pages** (`paper/draft_v0.8_journal.pdf`).
- Structured abstract 243 words (including headings, excluding keywords); all five required headings exactly as specified; 5 keywords.
- All figures have alt text in the DOCX. Supplementary material: declaration inserted; a separate SI file is still to be assembled after the author confirms the option in `AUTHOR_INFO_REQUIRED.md` §4.

### A6. Figures, tables and consistency notes
- **Figure order:** the Figure 4 block was moved after Figure 3; captions/order are now Figure 1 → 2 → 3 → 4, matching in-text callouts and page order. Added callouts for Figure 1A/1B, 2A/2B, 3, 4A–4D in the relevant sections.
- **Table 2 footnote:** added note that single values are mean AUROC only (worst-genus not computed for GC/4-mer) and `—` = not run.
- **§5 20-way clarification:** added sentence that the 20-way host signal is the GRL adversarial head's label space (top 20 host genera in the adaptation corpus, ≥20 plasmids each; `scripts/train_lora.py:142`, `train_lora_v2.py:152`), not the seven-holdout-genus probe of §4 (chance 0.143); the two are not directly comparable.
- **§3 cutoff source:** added that 2025-11-29 is the access date of the NCBI Pathogen Detection/PMDB component of the Genos-m pretraining corpus (Fang et al., 2026, Methods).
- **Data availability:** added versions/access dates for RefSeq (accessed December 2026; temporal fetch 2026-12-16), GTDB R220, CARD v3.2.9, mobileOG-db 2.0.1-90 (Zenodo DOI, published 12 March 2025) and the 2022 AEM paper.

## 2. Files produced

- `paper/draft_v0.8.md`, `paper/draft_v0.8.docx`, `paper/draft_v0.8.pdf` (ISMB/OUP version)
- `paper/draft_v0.8_journal.docx`, `paper/draft_v0.8_journal.pdf` (journal/bioRxiv version)
- `paper/references.bib`, `paper/citation_verification_v0.8.md`
- `paper/AUTHOR_INFO_REQUIRED.md` (author-fillable checklist)
- `paper/NUMBER_PROVENANCE_diff_v0.8.md`, updated `NUMBER_PROVENANCE.md`
- `paper/change_log_v0.8.md`, `paper/submission_checklist_v0.8.md`, `paper/biorxiv_submission_package.md`
- `paper/_tmp_word/build_docx_v08.py`, `make_draft_v08.py`, `make_release.py`, `update_prov.py`
- `requirements.txt`, `release/plasmid-gfm-v0.8.zip`, GitHub commits `ed33e18` / `42eaebb`

## 3. Not changed (by rule)

- No experimental numbers, tables of results, statistical tests, or limitation items (i–xv) were changed or removed.
- The adversarial GRL negative result, CARD/mobileOG label audits, pretraining-overlap caveats, temporal-holdout caveats, and the "adapter-level, not backbone-level" wording are preserved.
- Genos-m facts (4.7B paper / 4,870,530,048 checkpoint, ~0.33B active, 32 experts Top-2, 12 layers, hidden 1024, 16 heads/8 KV, SwiGLU 4096, RoPE 50M, 1M context, single-nucleotide tokenizer) were not altered.
- No new experiments; Evo 2 / NT-v3 baselines remain absent as disclosed in limitation (xiv).