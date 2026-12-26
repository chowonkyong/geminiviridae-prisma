# PRISMA-guided curation and metadata audit of global Geminiviridae and associated satellite sequence records

Code, figures, and summary tables for a PRISMA-guided curation and metadata
audit of NCBI sequence records for the family *Geminiviridae* and their
associated satellites (*Alphasatellitidae* and *Tolecusatellitidae*).

## Key numbers

- Identified records: 39,275 (Geminiviridae search 32,690; satellite search 6,585)
- Excluded at screening: 687 (1.7%)
- Included records: 38,588 (98.3%)
  - *Geminiviridae*: 31,555 (81.8%)
  - Satellites (separate families): 6,581 (17.1%)
  - Unassigned: 452 (1.2%)
- Complete-like monopartite genomes: 9,205
- Complete-like DNA-A components: 7,572 (together 16,777)
- DNA-B component records: 4,008 (not counted as complete genomes)
- Complete-like satellite components: 5,978
- ICTV binomial names assigned: 33,000 records (85.5%)
- Sample country and submitter country differed in 28.17% of comparable records
- Largest species labels: *Begomovirus coheni* (tomato yellow leaf curl
  virus) 3,294 records; *Begomovirus solanumdelhiense* (tomato leaf curl
  New Delhi virus) 2,559 records

Satellites are reported apart from *Geminiviridae* at every step. DNA-B
records are components and are not counted as complete genomes.

## Contents

- `scripts/prisma_geminiviridae.py` — one consolidated pipeline script
  (fetch, download, filter, stratify, trends, extract, audit, summary,
  figures, tables, numeric check). Steps fail loudly when an input file is
  missing; no fallback or synthetic numbers are written.
- `scripts/make_figures_tables_fresh.py` — redraws the six main figures and
  tables from the summary source data.
- `figures/` — Figure 1 to Figure 6 and the graphical abstract (PNG).
- `source_data/tables_01_to_07_geminiviridae.xlsx` — summary tables 1 to 7
  (record selection, metadata completeness, summary metrics, country
  mismatch, satellite composition, DNA-A/DNA-B balance, cross validation).
- `data/` — see `data/README.md`. The record-level tables (screened,
  included, and stratified records) are not in this package yet; they are
  held on the analysis workstation and will be added as gzipped TSV files
  before the first release.

## Usage

```bash
python scripts/prisma_geminiviridae.py --help
python scripts/prisma_geminiviridae.py all --base-dir <working-directory>
python scripts/prisma_geminiviridae.py check --base-dir <working-directory>
```

The working directory holds all TSV/CSV/PNG outputs. NCBI nucleotide
records were retrieved with the queries `Geminiviridae[Organism]` and
`(Alphasatellitidae[Organism] OR Tolecusatellitidae[Organism])`. Taxonomy
and alias names come from the ICTV virus metadata resource, MSL41
(VMR_MSL41.v1.20260729, DOI 10.5281/zenodo.21694279).

## Licence

Code is released under the MIT License (see `LICENSE`). Data and figures
are released under CC-BY-4.0 (see `.zenodo.json`).

## Authors

Hoseong Choi 1,2, Bong Choon Lee 3 and Won Kyong Cho 4,*

1 Department of Plant Medicine, Gyeongsang National University, Jinju 52828, Republic of Korea; bioplanths@gmail.com
2 Research Institute of Life Sciences, Gyeongsang National University, Jinju 52828, Republic of Korea
3 Coastal Agriculture Research Institute, Kyungpook National University, Daegu 41566, Republic of Korea; leebc21@naver.com
4 Agriculture and Life Sciences Research Institute, Kangwon National University, Chuncheon 24341, Republic of Korea; wonkyong@gmail.com

* Correspondence: wonkyong@gmail.com

## Funding

This research was supported by Korea Basic Science Institute (National
Research Facilities and Equipment Center) grant funded by Ministry of
Education (Grant No. 2022R1A6C101B724).

## Citation

Choi, H., Lee, B. C. & Cho, W. K. PRISMA-guided curation and metadata
audit of global Geminiviridae and associated satellite sequence records.
Please cite the Zenodo DOI of the release you used, together with the
accompanying manuscript once published.
