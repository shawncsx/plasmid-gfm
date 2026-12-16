# Citation verification — v0.8 (2026-12-16)

All 23 references in `paper/draft_v0.8.md` and `paper/references.bib` were re-resolved and matched against publisher/registry metadata on 2026-12-16 (Crossref for journal/conference DOIs; DataCite for the Zenodo dataset; arXiv API for arXiv identifiers). No `[CITATION-CHECK]` remains.

| # | Reference (author, year) | Identifier | Resolved | Metadata match / action |
|---|---|---|---|---|
| 1 | Alcock et al., 2023 | 10.1093/nar/gkac920 | Crossref OK | CARD 2023, *Nucleic Acids Research* 51(D1):D690–D699; first author Alcock. Matches. |
| 2 | Brixi et al., 2026 | 10.1038/s41586-026-10176-5 | Crossref OK | Evo 2, *Nature* 652(8112):1349–1361; 62 authors; first author Brixi. Matches. |
| 3 | Brown et al., 2022 | 10.1128/aem.00991-22 | Crossref OK | mobileOG-db, *Applied and Environmental Microbiology* 88(18):e00991-22; first author Brown. Matches. |
| 4 | Brown, 2025 | 10.5281/zenodo.15017925 | DataCite/Zenodo OK | Dataset `mobileOG-db_2.0.1-90 [pre-release]`, creator Brown, Connor, 2025-03-12. Matches; cited as dataset version with URL. |
| 5 | Buchfink et al., 2021 | 10.1038/s41592-021-01101-x | Crossref OK | DIAMOND, *Nature Methods* 18(4):366–368. Matches. |
| 6 | Dalla-Torre et al., 2025 | 10.1038/s41592-024-02523-z | Crossref OK | NT-v2, *Nature Methods* 22(2):287–297; online 2024-11-28, issue year 2025. Unified to 2025 per journal issue. |
| 7 | Fang et al., 2026 | 10.64898/2026.05.21.726868 | Crossref OK | Genos-m, bioRxiv, first author Fang, Chao, 2026. Matches. |
| 8 | Hu et al., 2022 | 10.48550/arXiv.2106.09685 | arXiv API OK | LoRA, arXiv:2106.09685 (first posted 2021-06-17); cited as ICLR 2022. Title/first author match. |
| 9 | Li et al., 2025a | 10.1101/2025.06.04.656517 | Crossref OK | GENERanno, bioRxiv, first author Li, Qiuyi, 2025. Matches. |
| 10 | Li et al., 2025b | 10.1093/nar/gkae930 | Crossref OK | PlasmidScope, *Nucleic Acids Research* 53(D1):D179–D188; first author Li, Yinhu. Matches; disambiguated as 2025b. |
| 11 | Lin et al., 2025 | 10.1093/gigascience/giaf132 | Crossref OK | Genos, *GigaScience* 14:giaf132; first author Lin, Adi. Matches; article number added. |
| 12 | Lindsey et al., 2026 | 10.1093/nargab/lqag103 | Crossref OK | LAMBDA, *NAR Genomics and Bioinformatics* 8(3):lqag103; first author Lindsey. Matches; article number added. |
| 13 | Molano et al., 2025 | 10.1093/nar/gkae1095 | Crossref OK | PLSDB 2025 update, *Nucleic Acids Research* 53(D1):D189–D196. Matches. |
| 14 | Nayfach et al., 2021 | 10.1038/s41587-020-00774-7 | Crossref OK | CheckV, *Nature Biotechnology* 39(5):578–585. Matches. |
| 15 | Nguyen et al., 2024 | 10.1126/science.ado9336 | Crossref OK | Evo, *Science* 386(6723):eado9336. Matches; article number. |
| 16 | Notin et al., 2023 | 10.1101/2023.12.07.570727 | Crossref OK | ProteinGym, bioRxiv DOI resolves; official NeurIPS 2023 D&B title/author order/pages 64331–64379 checked against ACM proceedings and author page. Note: bioRxiv record title reads "Protein Design and Fitness Prediction"; the published NeurIPS title (used here) is "Protein Fitness Prediction and Design". |
| 17 | O'Leary et al., 2016 | 10.1093/nar/gkv1189 | Crossref OK | RefSeq, *Nucleic Acids Research* 44(D1):D733–D745. Matches. |
| 18 | Ondov et al., 2016 | 10.1186/s13059-016-0997-x | Crossref OK | Mash, *Genome Biology* 17(1):132. Matches. |
| 19 | Parks et al., 2015 | 10.1101/gr.186072.114 | Crossref OK | CheckM, *Genome Research* 25(7):1043–1055. Matches. |
| 20 | Parks et al., 2022 | 10.1093/nar/gkab776 | Crossref OK | GTDB, *Nucleic Acids Research* 50(D1):D785–D794. Matches. |
| 21 | Rao et al., 2019 | 10.1101/676825 | Crossref OK | TAPE, bioRxiv DOI resolves (NeurIPS 2019). Matches. |
| 22 | Wiatrak et al., 2026 | 10.48550/arXiv.2612.13125 | arXiv API OK | BacBench, arXiv:2612.13125, submitted 2026-12-08; arXiv `comment` and `journal_ref` confirm NeurIPS 2026 Evaluations and Datasets Track. Spotlight claim not independently confirmed, so not stated in text. |
| 23 | Zhou et al., 2024 | 10.48550/arXiv.2306.15006 | arXiv API OK | DNABERT-2, arXiv:2306.15006 (2023); cited as ICLR 2024. First authors Zhou, Ji, Li, Dutta, Davuluri, Liu match Crossref/arXiv order. |

## Notes

- The numbered `[1]`–`[23]` style of v0.7 was converted to alphabetic author–year (Oxford SCIMED-style) in text and reference list; all 23 entries are cited, in alphabetical order, and the same 23 entries are in `paper/references.bib`.
- `10.48550/arXiv.*` and `10.5281/zenodo.*` are DataCite prefixes and do not resolve through the Crossref API; they were verified through the arXiv API and DataCite/Zenodo API, respectively.
- No citation was added or removed relative to v0.7 except the metadata corrections above (BacBench venue; NT-v2 year; LAMBDA/Evo/Genos article numbers; ProteinGym title/author list; mobileOG-db dataset entry).