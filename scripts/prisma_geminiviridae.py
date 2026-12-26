#!/usr/bin/env python3
"""PRISMA pipeline for Geminiviridae sequence records — ONE consolidated script.

Consolidates 20 original scripts (~5,688 lines) from
``workspace/work/geminiviridae-scripts-original/`` into a single entry point.
Original logic is preserved step by step; only shared helpers are deduplicated
and the hardcoded ``BASE_DIR`` is parameterized. See
``PRISMA_GEMINIVIRIDAE_NOTES.md`` for the per-step mapping, what was
deduplicated, the variant conflicts, and the fixes applied (marked ``[FIX]``).

Pipeline order (subcommands, in order). Two ingestion paths exist and both
are kept; ``all`` runs the GenBank path (Path A):
    fetch     (00)  E-utilities: PubMed + nuccore summaries -> CSV (Path A, lite)
    download  (01)  Entrez nuccore download + GenBank parse -> raw TSV/JSONL/FASTA
    search    (01)  literature-export aggregation + dedup -> step1 CSVs (Path B)
    screen    (02)  title/abstract screening of step1 records (Path B)
    filter    (02)  PRISMA screening of raw GenBank metadata (Path A)
    stratify  (03)  genus / ICTV species / host / country unification, genome stratum
    trends    (04)  yearly trends, top genera/species/hosts/countries, genome x host
    extract   (05)  complete/full-length + segmented/satellite FASTA extraction
    audit     (06)  sample vs. submitter/ref country mismatch audit
    complete  (07)  top-N summaries restricted to complete genomes
    summary   (08)  PRISMA master summary + FASTA length statistics
    fig01     (09)  PRISMA flow & sequence stratification
    fig02     (10)  yearly trend & nt length distribution
    fig03     (11)  metadata completeness & ICTV genus composition
    fig04     (12)  segmented/satellite composition & >3,500 nt outliers
    fig05     (14)  world map: sample vs. submitter country
    fig06     (16)  species -> host -> country flow & host richness
    fig07     (18)  temporal host dynamics (top hosts, era comparison)
    fig08     (20)  South Korea profile (annual trend, species, hosts, strata)
    tables    (13)  PRISMA tables 1-4 + cross-validation (XLSX + Markdown)
    check     (NEW) numeric audit (scripts/audit_numbers.py) on results_summary.json
    all             run the Path A chain in the order above (search/screen excluded)

Geminiviridae specifics (no single reference accession: this is a family-level
analysis spanning 14 genera, so there is NO single-species identity gate):
    - Complete/full-length window: 2,300-3,500 nt (canonical monopartite /
      DNA-A size; configurable via --config typical_min_nt / typical_max_nt).
    - Segmented genomes: bipartite DNA-A / DNA-B; satellites: alpha / beta /
      delta satellites (classified by text signals, see stratify/fig04).
    - Length outliers: >3,500 nt (up to 25,234 nt in the original run) are
      kept separate, never silently merged into the canonical set.

Usage:
    python prisma_geminiviridae.py all --base-dir /mnt/c/geminiviridae_prisma
    python prisma_geminiviridae.py filter --base-dir <dir>
    python prisma_geminiviridae.py fig01 --base-dir <dir>
    python prisma_geminiviridae.py check --base-dir <dir> [--summary results_summary.json]

Global options (before the subcommand):
    --base-dir   working directory holding all TSV/CSV/PNG outputs
                 (default: /mnt/c/geminiviridae_prisma)
    --config     YAML with: min_seq_length, typical_min_nt, typical_max_nt,
                 search_term, pubmed_query, nuccore_term, retrieval_date
                 (same flat format as viral-pipeline/config/config.yaml)

Output filenames and directory layout are unchanged from the originals, so
existing results remain comparable. [FIX] The original figure/table scripts
fell back to hardcoded "curated baseline" numbers — and in fig02/fig07/fig08
to randomly generated synthetic data — whenever the input files were absent.
Those fallbacks are REMOVED: a step now fails loudly with a clear message
naming the missing input file instead of writing plausible-looking numbers.
See PRISMA_GEMINIVIRIDAE_NOTES.md §6 for the full list and the original
hardcoded values (kept there for traceability only).
"""
import argparse
import csv
import hashlib
import json
import logging
import os
import re
import subprocess
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

DEFAULT_BASE_DIR = Path("/mnt/c/geminiviridae_prisma")
EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# ---------------------------------------------------------------------------
# Family profile (parameterized; originals hardcoded these values)
# ---------------------------------------------------------------------------
GEMINIVIRIDAE_SEARCH_TERM = "Geminiviridae[Organism]"
GEMINIVIRIDAE_PUBMED_QUERY = 'Geminiviridae[Organism] OR "Geminiviridae"[Title/Abstract]'

# Canonical full-length window (nt) for monopartite / DNA-A genomes.
# Originals used 2,300-3,500 nt in extract/figures, but stratify used
# 2,400-3,300 nt for the "Complete_genome_size_range_nt" label — unified to
# 2,300-3,500 nt here [FIX]; see notes §5.4.
DEFAULT_TYPICAL_MIN_NT = 2300
DEFAULT_TYPICAL_MAX_NT = 3500
DEFAULT_MIN_SEQ_LENGTH = 200  # filter floor (admits fragments; see notes §7)

KNOWN_GENERA = [
    "Begomovirus",
    "Mastrevirus",
    "Curtovirus",
    "Topocuvirus",
    "Turncurtovirus",
    "Eragrovirus",
    "Becurtovirus",
    "Capulavirus",
    "Grablovirus",
    "Citlodavirus",
    "Maldovirus",
    "Opunvirus",
    "Mulcrilevirus",
    "Bicultovirus",
]

# ---------------------------------------------------------------------------
# Shared column-candidate lists (were copy-pasted in the figure/table scripts)
# ---------------------------------------------------------------------------
SC_CANDS = ["sample_country", "country_sample", "geo_country", "country"]
SUB_CANDS = ["submitter_ref_country", "submitter_country", "ref_country", "country_submitter"]
HOST_CANDS = ["host_scientific", "scientific_host", "host_clean", "host"]
SP_CANDS = ["ictv_species_binomial", "species_binomial", "organism"]
GENUS_CANDS = ["genus_clean", "ictv_genus", "genus"]
LEN_CANDS = ["seq_length_num", "sequence_length_nt", "length_nt", "seq_length", "sequence_length", "length"]
STRATUM_CANDS = ["genome_stratum", "stratum", "length_stratum", "sequence_stratum"]
# NOTE: "year_analysis" MUST come first — the stratified file's year column is
# year_analysis. fig07/fig08 originally listed "analysis_year" first and never
# matched it, so they silently used synthetic baselines [FIX]; see notes §5.5.
YEAR_CANDS = ["year_analysis", "analysis_year", "year_created", "year_collected",
              "create_date", "collection_date", "year", "collection_year", "pub_year"]

INVALID_VALUE_TOKENS = {
    "", "na", "n/a", "nan", "none", "unknown", "missing", "unassigned",
    "null", "not provided", "not collected", "not applicable",
    "false", "0", "no",
}

MISSING_TOKENS = {
    "", "na", "n/a", "none", "null", "unknown", "not provided", "missing",
    "unidentified", "not applicable",
}

YEAR_REGEX = re.compile(r"\b(19\d\d|20\d\d)\b")


# ---------------------------------------------------------------------------
# Context
# ---------------------------------------------------------------------------
class Ctx:
    """Resolved run context: base dir, family profile, and logger."""

    def __init__(self, base_dir: Path, config: Optional[dict] = None):
        self.base_dir = Path(base_dir)
        cfg = config or {}
        self.search_term = cfg.get("search_term") or GEMINIVIRIDAE_SEARCH_TERM
        self.pubmed_query = cfg.get("pubmed_query") or GEMINIVIRIDAE_PUBMED_QUERY
        self.nuccore_term = cfg.get("nuccore_term") or GEMINIVIRIDAE_SEARCH_TERM
        self.retrieval_date = cfg.get("retrieval_date") or ""
        self.min_seq_length = int(cfg.get("min_seq_length", DEFAULT_MIN_SEQ_LENGTH))
        self.typical_min_nt = int(cfg.get("typical_min_nt", DEFAULT_TYPICAL_MIN_NT))
        self.typical_max_nt = int(cfg.get("typical_max_nt", DEFAULT_TYPICAL_MAX_NT))
        self.logger: Optional[logging.Logger] = None

    def path(self, name: str) -> Path:
        return self.base_dir / name

    def log(self, log_file: str, name: str) -> logging.Logger:
        self.base_dir.mkdir(parents=True, exist_ok=True)
        logger = setup_logger(self.base_dir, log_file, name)
        self.logger = logger
        return logger


def load_config(path: Optional[str]) -> dict:
    """Load a flat YAML config (same format as viral-pipeline/config/config.yaml)."""
    if not path:
        return {}
    text = Path(path).read_text(encoding="utf-8")
    try:
        import yaml
        data = yaml.safe_load(text) or {}
        return {str(k): v for k, v in data.items()}
    except ImportError:
        pass
    # Minimal fallback parser for flat "key: value" YAML (no PyYAML).
    out: dict = {}
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if ":" in line:
            key, _, val = line.partition(":")
            val = val.strip().strip('"').strip("'")
            try:
                val = int(val)
            except ValueError:
                try:
                    val = float(val)
                except ValueError:
                    pass
            out[key.strip()] = val
    return out


# ---------------------------------------------------------------------------
# Shared helpers (deduplicated; were copy-pasted across the originals)
# ---------------------------------------------------------------------------
def setup_logger(base_dir: Path, log_file: str, name: str) -> logging.Logger:
    """One logger factory (20 near-identical copies in the originals)."""
    base_dir.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger(name)
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")
    fh = logging.FileHandler(base_dir / log_file, encoding="utf-8")
    fh.setFormatter(fmt)
    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(fmt)
    logger.addHandler(fh)
    logger.addHandler(sh)
    return logger


def pick_col(df: pd.DataFrame, candidates: List[str]) -> Optional[str]:
    """First matching column name (exact, then case-insensitive)."""
    cols_lower = {c.lower().strip(): c for c in df.columns}
    for cand in candidates:
        if cand in df.columns:
            return cand
        if cand.lower().strip() in cols_lower:
            return cols_lower[cand.lower().strip()]
    return None


def is_valid_val(val) -> bool:
    """Non-missing value check (same token set in the figure/table scripts)."""
    s = str(val).strip()
    return s != "" and s.lower() not in INVALID_VALUE_TOKENS


def read_table_safe(path: Path) -> pd.DataFrame:
    """Read a TSV/CSV if it exists, else return an empty DataFrame."""
    if path.exists() and path.is_file():
        sep = "\t" if path.suffix.lower() == ".tsv" else ","
        try:
            return pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False)
        except Exception:
            return pd.DataFrame()
    return pd.DataFrame()


def read_tsv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def parse_len_series(s: pd.Series) -> pd.Series:
    """Extract the first integer from free-text length values (fig01/02/03/04)."""
    def _p(v: str) -> float:
        st = str(v).replace(",", "").strip()
        if not st or st.lower() in INVALID_VALUE_TOKENS:
            return np.nan
        m = re.search(r"(\d+)", st)
        return float(m.group(1)) if m else np.nan
    return s.apply(_p)


def parse_year_value(val: str, lo: int = 1990, hi: int = 2026) -> Optional[int]:
    """First 4-digit year in a string, bounded to [lo, hi]."""
    m = re.search(r"(19[789]\d|20[0-2]\d)", str(val))
    if not m:
        return None
    y = int(m.group(1))
    return y if lo <= y <= hi else None


def is_korea(val: str) -> bool:
    low = str(val).strip().lower().replace("_", " ")
    return low in {"south korea", "korea, republic of", "republic of korea", "korea"}


def norm_country(val: str) -> str:
    """Country-name normalization (fig05 superset; fig06's smaller map merged in)."""
    s = str(val).strip()
    if not s or s.lower() in INVALID_VALUE_TOKENS:
        return ""
    low = s.lower()
    mapping = {
        "usa": "United States",
        "u.s.a.": "United States",
        "united states of america": "United States",
        "us": "United States",
        "korea, republic of": "South Korea",
        "republic of korea": "South Korea",
        "south_korea": "South Korea",
        "korea": "South Korea",
        "uk": "United Kingdom",
        "great britain": "United Kingdom",
        "prc": "China",
        "people's republic of china": "China",
        "viet nam": "Vietnam",
        "turkiye": "Turkey",
        "türkiye": "Turkey",
    }
    return mapping.get(low, s)


def load_fasta_map(fasta_path: Path, logger: logging.Logger, strict: bool = False) -> Dict[str, str]:
    """FASTA -> {first header token: sequence} (same rule as prisma.py).

    05_extract_genomes raises FileNotFoundError when the file is missing
    (strict=True); other callers only warn and return {} (strict=False).
    """
    seq_map: Dict[str, str] = {}
    if not fasta_path.exists():
        if strict:
            raise FileNotFoundError(f"FASTA 파일이 없습니다: {fasta_path}")
        logger.warning("FASTA 파일이 없어 서열 추출은 건너뜁니다: %s", fasta_path)
        return seq_map
    current_key = ""
    chunks: List[str] = []
    with fasta_path.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if current_key:
                    seq_map[current_key] = "".join(chunks)
                header_body = line[1:].strip()
                current_key = header_body.split()[0] if header_body else ""
                chunks = []
            else:
                chunks.append(line.strip())
        if current_key:
            seq_map[current_key] = "".join(chunks)
    logger.info("FASTA 서열 로드 완료: %d개 항목", len(seq_map))
    return seq_map


def gemi_write_subset_fasta(sub_df: pd.DataFrame, seq_map: Dict[str, str], out_fasta: Path,
                            logger: logging.Logger) -> int:
    """Write a subset FASTA with headers ``acc|genus|species|host|country|year|stratum``.

    Geminiviridae headers carry the genus (05_extract_genomes); unlike
    prisma.py's generic writer, which omits it.
    """
    written = 0
    missing_seq = 0
    with out_fasta.open("w", encoding="utf-8") as out:
        for _, row in sub_df.iterrows():
            acc_ver = str(row.get("accession_version", "")).strip()
            acc = str(row.get("accession", "")).strip()
            seq = seq_map.get(acc_ver) or seq_map.get(acc) or ""
            if not seq:
                missing_seq += 1
                continue
            genus = str(row.get("genus_clean", "")).strip().replace(" ", "_") or "NA"
            sp = str(row.get("ictv_species_binomial",
                             row.get("species_binomial", row.get("organism", "")))).strip().replace(" ", "_")
            host = str(row.get("host_scientific", "")).strip().replace(" ", "_") or "NA"
            ctry = str(row.get("sample_country", "")).strip().replace(" ", "_") or "NA"
            yr = str(row.get("year_analysis", "")).strip() or "NA"
            g_stratum = str(row.get("genome_stratum", "")).strip()
            header_id = acc_ver or acc
            out.write(f">{header_id}|{genus}|{sp}|{host}|{ctry}|{yr}|{g_stratum}\n")
            for i in range(0, len(seq), 80):
                out.write(seq[i:i + 80] + "\n")
            written += 1
    logger.info("FASTA 작성 완료 (%s): %d건 기록, 서열 누락 %d건", out_fasta.name, written, missing_seq)
    return written


def compute_fasta_length_stats(fasta_path: Path, label: str) -> Dict[str, object]:
    """Min/Q25/median/Q75/IQR/mean/max of FASTA lengths (from 08 master summary)."""
    lengths: List[int] = []
    if fasta_path.exists():
        chunks: List[str] = []
        with fasta_path.open("r", encoding="utf-8") as f:
            for line in f:
                s = line.rstrip("\r\n")
                if s.startswith(">"):
                    if chunks:
                        lengths.append(len("".join(chunks)))
                        chunks = []
                else:
                    chunks.append(s.strip())
            if chunks:
                lengths.append(len("".join(chunks)))

    if not lengths:
        return {
            "dataset": label, "file_name": fasta_path.name, "seq_count": 0,
            "min_nt": 0, "q25_nt": 0.0, "median_nt": 0.0, "q75_nt": 0.0,
            "iqr_nt": 0.0, "mean_nt": 0.0, "max_nt": 0,
        }

    ser = pd.Series(lengths, dtype="float64")
    q25 = float(ser.quantile(0.25))
    q75 = float(ser.quantile(0.75))
    return {
        "dataset": label,
        "file_name": fasta_path.name,
        "seq_count": int(len(lengths)),
        "min_nt": int(ser.min()),
        "q25_nt": round(q25, 1),
        "median_nt": round(float(ser.median()), 1),
        "q75_nt": round(q75, 1),
        "iqr_nt": round(q75 - q25, 1),
        "mean_nt": round(float(ser.mean()), 1),
        "max_nt": int(ser.max()),
    }


def df_to_markdown(df: pd.DataFrame) -> str:
    """DataFrame -> Markdown table block (from 13 tables)."""
    if df.empty:
        return "_No rows available._"
    cols = [str(c) for c in df.columns]
    header = "| " + " | ".join(cols) + " |"
    sep = "| " + " | ".join(["---"] * len(cols)) + " |"
    lines = [header, sep]
    for _, r in df.iterrows():
        vals = [str(r[c]).replace("\n", " ").replace("|", "\\|") for c in cols]
        lines.append("| " + " | ".join(vals) + " |")
    return "\n".join(lines)


def require_input(path: Path, step_hint: str = "") -> Path:
    """[FIX] Fail loudly when a required input file is absent.

    The originals silently substituted hardcoded "curated baseline" numbers
    (and in fig02/fig07/fig08, randomly generated synthetic data) whenever an
    input file was missing. A manuscript figure must never be built from
    invented numbers: raise instead of fabricating.
    """
    if not path.exists():
        hint = f" Run {step_hint} first." if step_hint else ""
        raise FileNotFoundError(
            f"필수 입력 파일이 없습니다: {path}.{hint} "
            "입력 파일 없이 숫자를 만들어내지 않습니다 (원본의 하드코딩 baseline fallback은 제거됨)."
        )
    return path


def load_stratified(ctx: Ctx, step_hint: str = "stratify") -> pd.DataFrame:
    """Load the stratified records table, or fail loudly (see require_input)."""
    path = require_input(ctx.path("03_geminiviridae_stratified_records.tsv"), step_hint)
    df = read_tsv(path)
    if df.empty:
        raise ValueError(f"층화 파일이 비어 있습니다: {path}")
    return df


def load_record_table(ctx: Ctx, logger: logging.Logger) -> pd.DataFrame:
    """Figure scripts' record source: stratified TSV first.

    [FIX] The originals also tried ``05_complete_monopartite_metadata.tsv``
    as a fallback candidate, but NO step produces that file (05 writes
    ``05_complete_genome_metadata.tsv``), so the fallback was dead. Only the
    stratified file is consulted now; the complete-genome metadata is a
    subset of it, not an alternative source.
    """
    path = ctx.path("03_geminiviridae_stratified_records.tsv")
    if path.exists():
        df = read_tsv(path)
        if not df.empty:
            logger.info("Loaded records from %s (rows=%d)", path.name, len(df))
            return df
    require_input(path, "stratify")
    raise ValueError(f"층화 파일이 비어 있습니다: {path}")


# ---------------------------------------------------------------------------
# Step 00 — fetch (00_fetch_geminiviridae_data.py, logic preserved verbatim
# except BASE_DIR / query parameterization)
# ---------------------------------------------------------------------------
def _http_get_json(url: str, retries: int = 3) -> dict:
    last_err: Optional[Exception] = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(
                url, headers={"User-Agent": "GeminiviridaePRISMA/1.0 (WSL-pipeline)"})
            with urllib.request.urlopen(req, timeout=30) as resp:
                return json.loads(resp.read().decode("utf-8", errors="replace"))
        except Exception as exc:
            last_err = exc
            time.sleep(1.5 * attempt)
    raise RuntimeError(f"Failed JSON request after {retries} attempts: {url} ({last_err})")


def _http_get_text(url: str, retries: int = 3) -> str:
    last_err: Optional[Exception] = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(
                url, headers={"User-Agent": "GeminiviridaePRISMA/1.0 (WSL-pipeline)"})
            with urllib.request.urlopen(req, timeout=45) as resp:
                return resp.read().decode("utf-8", errors="replace")
        except Exception as exc:
            last_err = exc
            time.sleep(1.5 * attempt)
    raise RuntimeError(f"Failed text request after {retries} attempts: {url} ({last_err})")


def fetch_pubmed_records(query: str, retmax: int, email: str) -> List[Dict[str, str]]:
    params = {"db": "pubmed", "term": query, "retmax": str(retmax), "retmode": "json"}
    if email:
        params["email"] = email
    search_url = f"{EUTILS_BASE}/esearch.fcgi?{urllib.parse.urlencode(params)}"
    search_data = _http_get_json(search_url)
    pmids = search_data.get("esearchresult", {}).get("idlist", [])
    if not pmids:
        return []

    records: List[Dict[str, str]] = []
    batch_size = 200
    for start in range(0, len(pmids), batch_size):
        batch = pmids[start:start + batch_size]
        fetch_params = {"db": "pubmed", "id": ",".join(batch), "retmode": "xml"}
        if email:
            fetch_params["email"] = email
        xml_text = _http_get_text(f"{EUTILS_BASE}/efetch.fcgi?{urllib.parse.urlencode(fetch_params)}")
        root = ET.fromstring(xml_text)
        for article in root.findall(".//PubmedArticle"):
            pmid = (article.findtext(".//MedlineCitation/PMID") or "").strip()
            title_el = article.find(".//ArticleTitle")
            title = "".join(title_el.itertext()).strip() if title_el is not None else ""
            abs_parts = [
                "".join(ab.itertext()).strip()
                for ab in article.findall(".//Abstract/AbstractText")
                if "".join(ab.itertext()).strip()
            ]
            abstract = " ".join(abs_parts)
            year = (
                article.findtext(".//Journal/JournalIssue/PubDate/Year")
                or article.findtext(".//Journal/JournalIssue/PubDate/MedlineDate")
                or ""
            ).strip()
            if len(year) >= 4:
                year = year[:4]
            doi = ""
            for aid in article.findall(".//PubmedData/ArticleIdList/ArticleId"):
                if (aid.attrib.get("IdType") or "").lower() == "doi":
                    doi = (aid.text or "").strip()
                    break
            records.append({
                "database": "PubMed", "pmid": pmid, "title": title,
                "doi": doi, "year": year, "abstract": abstract,
            })
        time.sleep(0.4)
    return records


def fetch_nucleotide_summaries(query: str, retmax: int, email: str) -> List[Dict[str, str]]:
    params = {"db": "nuccore", "term": query, "retmax": str(retmax), "retmode": "json"}
    if email:
        params["email"] = email
    search_url = f"{EUTILS_BASE}/esearch.fcgi?{urllib.parse.urlencode(params)}"
    search_data = _http_get_json(search_url)
    uids = search_data.get("esearchresult", {}).get("idlist", [])
    if not uids:
        return []

    records: List[Dict[str, str]] = []
    batch_size = 200
    for start in range(0, len(uids), batch_size):
        batch = uids[start:start + batch_size]
        sum_params = {"db": "nuccore", "id": ",".join(batch), "retmode": "json"}
        if email:
            sum_params["email"] = email
        sum_data = _http_get_json(f"{EUTILS_BASE}/esummary.fcgi?{urllib.parse.urlencode(sum_params)}")
        result = sum_data.get("result", {})
        for uid in batch:
            item = result.get(uid)
            if not isinstance(item, dict):
                continue
            acc = (item.get("accessionversion") or item.get("caption") or uid).strip()
            title = (item.get("title") or "").strip()
            organism = (item.get("organism") or "").strip()
            slen = str(item.get("slen") or "").strip()
            create_date = (item.get("createdate") or "").strip()
            year = create_date[:4] if len(create_date) >= 4 else ""
            records.append({
                "database": "NCBI_Nucleotide", "accession": acc, "title": title,
                "organism": organism, "length_nt": slen, "year": year,
            })
        time.sleep(0.4)
    return records


def cmd_fetch(ctx: Ctx, args) -> None:
    ctx.base_dir.mkdir(parents=True, exist_ok=True)
    # [FIX] The original hardcoded the nuccore query to 'Geminiviridae[Organism]'
    # and ignored --query for nuccore. Both queries are now parameters
    # (--query for PubMed, --nuccore-term for nuccore).
    pubmed_rows = fetch_pubmed_records(args.query or ctx.pubmed_query, args.retmax, args.email or "")
    pubmed_path = ctx.path("geminiviridae_pubmed_export.csv")
    pd.DataFrame(pubmed_rows).to_csv(pubmed_path, index=False, encoding="utf-8-sig")
    nuccore_rows = fetch_nucleotide_summaries(args.nuccore_term or ctx.nuccore_term,
                                               args.retmax, args.email or "")
    nuccore_path = ctx.path("geminiviridae_nuccore_summary.csv")
    pd.DataFrame(nuccore_rows).to_csv(nuccore_path, index=False, encoding="utf-8-sig")
    print(f"[OK] Saved PubMed records   : {len(pubmed_rows)} -> {pubmed_path}")
    print(f"[OK] Saved Nuccore records  : {len(nuccore_rows)} -> {nuccore_path}")
    print("NOTE: retmax default is 200 in the original; a family the size of "
          "Geminiviridae needs a much larger --retmax (or use 'download').")


# ---------------------------------------------------------------------------
# Step 01 — download (01_download_geminiviridae.py, logic preserved verbatim
# except BASE_DIR / SEARCH_TERM / retmax / batch-size parameterization)
# ---------------------------------------------------------------------------
def _entrez_call_with_retry(func, logger: logging.Logger, desc: str, max_retries: int = 6,
                            base_sleep: float = 1.5, **kwargs):
    from urllib.error import HTTPError, URLError
    delay = base_sleep
    for attempt in range(1, max_retries + 1):
        try:
            from Bio import Entrez
            handle = func(**kwargs)
            data = Entrez.read(handle)
            handle.close()
            return data
        except (HTTPError, URLError, TimeoutError, RuntimeError, ValueError) as exc:
            if attempt == max_retries:
                logger.error("[%s] 최대 재시도(%d회) 초과: %s", desc, max_retries, exc)
                raise
            logger.warning("[%s] 오류 발생(%s) -> %.1f초 후 재시도 (%d/%d)",
                           desc, exc, delay, attempt, max_retries)
            time.sleep(delay)
            delay = min(delay * 2.0, 30.0)


def _configure_entrez(logger: logging.Logger, email: Optional[str] = None) -> None:
    from Bio import Entrez
    email = (email or os.environ.get("NCBI_EMAIL", "").strip())
    api_key = os.environ.get("NCBI_API_KEY", "").strip()
    if not email:
        email = "wonkyongcho@example.com"
        logger.warning(
            "NCBI_EMAIL 환경변수가 없어 기본값(%s)을 사용합니다. 필요 시 NCBI_EMAIL을 설정해 주세요.",
            email)
    Entrez.email = email
    Entrez.tool = "Geminiviridae_PRISMA_01_Download"
    if api_key:
        Entrez.api_key = api_key


def _load_completed_ids(ctx: Ctx, logger: logging.Logger) -> set:
    completed: set = set()
    ckpt = ctx.path("01_download_checkpoint.json")
    raw_tsv = ctx.path("01_geminiviridae_raw_metadata.tsv")
    if ckpt.exists():
        try:
            data = json.loads(ckpt.read_text(encoding="utf-8"))
            completed.update(str(x) for x in data.get("completed_ids", []))
            logger.info("체크포인트 로드 완료: 기완료 %d건", len(completed))
        except Exception as exc:
            logger.warning("체크포인트 파일 읽기 실패(%s), TSV에서 복구 시도", exc)
    if raw_tsv.exists():
        try:
            with raw_tsv.open("r", encoding="utf-8") as f:
                header = f.readline().strip().split("\t")
                if "uid" in header:
                    uid_idx = header.index("uid")
                    for line in f:
                        parts = line.rstrip("\n").split("\t")
                        if len(parts) > uid_idx and parts[uid_idx]:
                            completed.add(parts[uid_idx])
            logger.info("TSV 대조 후 누적 완료 UID: %d건", len(completed))
        except Exception as exc:
            logger.warning("TSV 복구 중 경고: %s", exc)
    return completed


def _save_checkpoint(ctx: Ctx, completed_ids: set, total_ids: int, term: str) -> None:
    payload = {
        "search_term": term,
        "total_ids": total_ids,
        "completed_count": len(completed_ids),
        "completed_ids": sorted(completed_ids),
        "updated_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    ctx.path("01_download_checkpoint.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")


def _parse_genbank_features(record) -> Dict[str, Any]:
    ann = record.annotations or {}
    organism = str(ann.get("organism", ""))
    taxonomy = ann.get("taxonomy", [])
    mol_type = str(ann.get("molecule_type", ""))
    topology = str(ann.get("topology", ""))
    create_date = str(ann.get("create_date", ""))
    update_date = str(ann.get("date", ""))
    pubmed_list = ann.get("pubmed_id", [])
    pubmed_ids = ";".join(str(x) for x in pubmed_list) if pubmed_list else ""

    host_vals: List[str] = []
    country_vals: List[str] = []
    geo_loc_vals: List[str] = []
    col_date_vals: List[str] = []
    iso_source_vals: List[str] = []
    clone_vals: List[str] = []
    isolate_vals: List[str] = []
    segment_vals: List[str] = []

    for feat in record.features or []:
        quals = feat.qualifiers or {}
        for q_key, dest in [
            ("host", host_vals), ("country", country_vals), ("geo_loc_name", geo_loc_vals),
            ("collection_date", col_date_vals), ("isolation_source", iso_source_vals),
            ("clone", clone_vals), ("isolate", isolate_vals), ("segment", segment_vals),
        ]:
            if q_key in quals:
                for val in quals[q_key]:
                    s_val = str(val).strip()
                    if s_val and s_val not in dest:
                        dest.append(s_val)

    ref_parts: List[str] = []
    for ref in ann.get("references", []) or []:
        au = str(getattr(ref, "authors", "") or "").strip()
        jr = str(getattr(ref, "journal", "") or "").strip()
        ti = str(getattr(ref, "title", "") or "").strip()
        merged = " | ".join(x for x in (au, jr, ti) if x)
        if merged:
            ref_parts.append(merged)

    def clean_tab(s: str) -> str:
        return s.replace("\t", " ").replace("\r", " ").replace("\n", " ").strip()

    acc_list = record.annotations.get("accessions", [record.id])
    acc_ver = str(acc_list[0]) if acc_list else str(record.id)

    return {
        "accession": clean_tab(str(record.id)),
        "accession_version": clean_tab(acc_ver),
        "seq_length": len(record.seq) if record.seq is not None else 0,
        "organism": clean_tab(organism),
        "taxonomy": clean_tab(" | ".join(str(t) for t in taxonomy)),
        "mol_type": clean_tab(mol_type),
        "topology": clean_tab(topology),
        "segment": clean_tab(" ; ".join(segment_vals)),
        "host": clean_tab(" ; ".join(host_vals)),
        "isolation_source": clean_tab(" ; ".join(iso_source_vals)),
        "country": clean_tab(" ; ".join(country_vals)),
        "geo_loc_name": clean_tab(" ; ".join(geo_loc_vals)),
        "collection_date": clean_tab(" ; ".join(col_date_vals)),
        "create_date": clean_tab(create_date),
        "update_date": clean_tab(update_date),
        "isolate": clean_tab(" ; ".join(isolate_vals)),
        "clone": clean_tab(" ; ".join(clone_vals)),
        "pubmed_id": clean_tab(pubmed_ids),
        "ref_summary": clean_tab(" || ".join(ref_parts)),
        "description": clean_tab(str(record.description or "")),
        "sequence": str(record.seq) if record.seq is not None else "",
    }


def cmd_download(ctx: Ctx, args) -> None:
    from Bio import Entrez, SeqIO
    logger = ctx.log("01_download_geminiviridae.log", "01_download_geminiviridae")
    term = args.term or ctx.search_term
    retmax = args.retmax or 5000
    batch_size = args.batch_size or 200
    max_retries = 6
    base_sleep = 1.5
    _configure_entrez(logger, args.email)

    raw_jsonl = ctx.path("01_geminiviridae_raw_records.jsonl")
    raw_tsv = ctx.path("01_geminiviridae_raw_metadata.tsv")
    raw_fasta = ctx.path("01_geminiviridae_sequences.fasta")

    logger.info("NCBI nuccore 검색 시작: %s", term)
    init_res = _entrez_call_with_retry(
        Entrez.esearch, logger, "esearch_count",
        db="nuccore", term=term, retmax=0, usehistory="y")
    total_count = int(init_res["Count"])
    logger.info("검색된 총 레코드 수: %d", total_count)

    all_ids: List[str] = []
    for retstart in range(0, total_count, retmax):
        res = _entrez_call_with_retry(
            Entrez.esearch, logger, f"esearch_{retstart}",
            db="nuccore", term=term, retstart=retstart, retmax=retmax)
        batch_ids = res.get("IdList", [])
        all_ids.extend(batch_ids)
        logger.info("ID 수집 진행: %d / %d", len(all_ids), total_count)
        time.sleep(0.4)

    seen: set = set()
    unique_ids: List[str] = []
    for uid in all_ids:
        if uid not in seen:
            seen.add(uid)
            unique_ids.append(uid)
    logger.info("고유 UID 수: %d", len(unique_ids))

    completed_ids = _load_completed_ids(ctx, logger)
    pending_ids = [uid for uid in unique_ids if uid not in completed_ids]
    logger.info("전체 %d건 중 남은 다운로드 대상: %d건", len(unique_ids), len(pending_ids))

    tsv_columns = [
        "uid", "accession", "accession_version", "seq_length", "organism",
        "taxonomy", "mol_type", "topology", "segment", "host", "isolation_source",
        "country", "geo_loc_name", "collection_date", "create_date", "update_date",
        "isolate", "clone", "pubmed_id", "ref_summary", "description",
    ]
    need_header = not raw_tsv.exists() or raw_tsv.stat().st_size == 0

    with (raw_jsonl.open("a", encoding="utf-8") as f_jsonl,
          raw_tsv.open("a", encoding="utf-8") as f_tsv,
          raw_fasta.open("a", encoding="utf-8") as f_fasta):
        if need_header:
            f_tsv.write("\t".join(tsv_columns) + "\n")

        for start in range(0, len(pending_ids), batch_size):
            batch_ids = pending_ids[start:start + batch_size]
            id_str = ",".join(batch_ids)
            delay = base_sleep
            records = None
            for attempt in range(1, max_retries + 1):
                try:
                    handle = Entrez.efetch(db="nuccore", id=id_str,
                                           rettype="gbwithparts", retmode="text")
                    records = list(SeqIO.parse(handle, "genbank"))
                    handle.close()
                    break
                except Exception as exc:
                    if attempt == max_retries:
                        logger.error("배치(%d~%d) 다운로드 최종 실패: %s",
                                     start, start + len(batch_ids), exc)
                        _save_checkpoint(ctx, completed_ids, len(unique_ids), term)
                        raise
                    logger.warning("배치(%d~%d) 오류(%s) -> %.1f초 후 재시도 (%d/%d)",
                                   start, start + len(batch_ids), exc,
                                   delay, attempt, max_retries)
                    time.sleep(delay)
                    delay = min(delay * 2.0, 30.0)

            parsed_uids: set = set()
            for rec in records or []:
                row = _parse_genbank_features(rec)
                uid_matched = ""
                for x in rec.dbxrefs or []:
                    if x.startswith("GI:"):
                        uid_matched = x.split(":", 1)[1].strip()
                        break
                if not uid_matched:
                    uid_matched = str(rec.annotations.get("gi", "")).strip()
                # NOTE (latent original quirk): modern GenBank records often
                # carry no GI dbxref, so the fallback assigns the next
                # unprocessed UID in request order — UID assignment can be
                # wrong when GI is absent. Preserved as-is; verify on real data.
                if uid_matched and uid_matched in batch_ids:
                    uid_val = uid_matched
                else:
                    unassigned = [u for u in batch_ids if u not in parsed_uids]
                    uid_val = unassigned[0] if unassigned else batch_ids[0]

                parsed_uids.add(uid_val)
                row["uid"] = uid_val

                f_jsonl.write(json.dumps(row, ensure_ascii=False) + "\n")
                f_tsv.write("\t".join(str(row.get(col, "")) for col in tsv_columns) + "\n")
                if row["sequence"]:
                    f_fasta.write(
                        f">{row['accession_version']} uid={uid_val} | {row['organism']} | {row['description']}\n")
                    seq = row["sequence"]
                    for i in range(0, len(seq), 80):
                        f_fasta.write(seq[i:i + 80] + "\n")

            f_jsonl.flush()
            f_tsv.flush()
            f_fasta.flush()

            completed_ids.update(batch_ids)
            _save_checkpoint(ctx, completed_ids, len(unique_ids), term)
            logger.info("배치 저장 완료: 누적 %d / %d건 (%.1f%%)",
                        len(completed_ids), len(unique_ids),
                        100.0 * len(completed_ids) / max(1, len(unique_ids)))
            time.sleep(0.5 if os.environ.get("NCBI_API_KEY") else 1.0)

    logger.info("01단계 Geminiviridae 데이터 수집 완료. 저장 경로: %s", ctx.base_dir)


# ---------------------------------------------------------------------------
# Step 01 (variant) — search & dedup (01_prisma_search_and_dedup.py, logic
# preserved verbatim except BASE_DIR parameterization and --inputs)
# Path B (literature exports). NOTE: this path is a separate ingestion branch
# from download/filter; its outputs (step1/step2) are NOT consumed by any
# later step (see notes §5.1). It is kept as its own subcommand, not in `all`.
# ---------------------------------------------------------------------------
SEARCH_SUPPORTED_EXTS = {".csv", ".tsv", ".txt", ".ris", ".nbib", ".xlsx"}


def _normalize_title(title: str) -> str:
    text = (title or "").lower().strip()
    text = re.sub(r"<[^>]+>", " ", text)
    text = re.sub(r"[^a-z0-9가-힣\s]", " ", text)
    text = re.sub(r"\s+", " ", text).strip()
    return text


def _normalize_doi(doi: str) -> str:
    val = (doi or "").lower().strip()
    val = re.sub(r"^https?://(dx\.)?doi\.org/", "", val)
    val = re.sub(r"^doi:\s*", "", val)
    return val.strip()


def _normalize_accession(acc: str) -> str:
    val = (acc or "").upper().strip()
    val = re.sub(r"\.\d+$", "", val)
    return val


def _first_non_empty(row: dict, candidates: List[str]) -> str:
    for col in candidates:
        if col in row and row[col] is not None:
            s = str(row[col]).strip()
            if s and s.lower() not in {"nan", "none", "nat"}:
                return s
    return ""


def _parse_tabular_file(path: Path) -> List[Dict[str, str]]:
    records: List[Dict[str, str]] = []
    if path.suffix.lower() == ".xlsx":
        df = pd.read_excel(path, dtype=str).fillna("")
        rows = df.to_dict(orient="records")
    else:
        sep = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
        try:
            df = pd.read_csv(path, sep=sep, dtype=str, engine="python", on_bad_lines="skip").fillna("")
            rows = df.to_dict(orient="records")
        except Exception:
            with path.open("r", encoding="utf-8-sig", errors="replace") as f:
                reader = csv.DictReader(f, delimiter=sep)
                rows = [dict(r) for r in reader]

    lower_map_rows = [{str(k).strip().lower(): v for k, v in r.items()} for r in rows]

    for r in lower_map_rows:
        title = _first_non_empty(
            r, ["title", "article title", "document title", "ti", "서명", "논문제목"])
        doi = _first_non_empty(r, ["doi", "di", "electronic identifier"])
        pmid = _first_non_empty(r, ["pmid", "pubmed id"])
        accession = _first_non_empty(
            r, ["accession", "acc", "genbank accession", "gb_acc", "nucleotide accession", "id"])
        year = _first_non_empty(r, ["year", "pub year", "publication year", "dp", "py", "연도"])
        source_db = _first_non_empty(r, ["database", "db", "source", "source_db"]) or path.stem
        organism = _first_non_empty(r, ["organism", "species", "taxon", "virus", "geminivirus"])
        abstract = _first_non_empty(r, ["abstract", "ab", "summary"])

        if not any([title, doi, pmid, accession]):
            continue

        records.append({
            "source_file": path.name, "source_db": source_db, "title": title,
            "title_norm": _normalize_title(title), "doi": doi,
            "doi_norm": _normalize_doi(doi), "pmid": pmid.strip(),
            "accession": accession.strip(), "accession_norm": _normalize_accession(accession),
            "year": year, "organism": organism, "abstract": abstract,
        })
    return records


def _parse_tagged_citation_file(path: Path) -> List[Dict[str, str]]:
    records: List[Dict[str, str]] = []
    current: Dict[str, List[str]] = {}

    def flush(bucket: Dict[str, List[str]]) -> None:
        if not bucket:
            return
        title = " ".join(bucket.get("TI", []) + bucket.get("T1", [])).strip()
        doi = " ".join(bucket.get("DO", []) + bucket.get("DI", [])).strip()
        pmid = " ".join(bucket.get("PMID", [])).strip()
        year_raw = " ".join(bucket.get("DP", []) + bucket.get("PY", []) + bucket.get("Y1", [])).strip()
        year_match = re.search(r"\b(19|20)\d{2}\b", year_raw)
        year = year_match.group(0) if year_match else year_raw
        abstract = " ".join(bucket.get("AB", []) + bucket.get("N2", [])).strip()
        if any([title, doi, pmid]):
            records.append({
                "source_file": path.name, "source_db": path.stem, "title": title,
                "title_norm": _normalize_title(title), "doi": doi,
                "doi_norm": _normalize_doi(doi), "pmid": pmid,
                "accession": "", "accession_norm": "", "year": year,
                "organism": "", "abstract": abstract,
            })

    with path.open("r", encoding="utf-8-sig", errors="replace") as f:
        for raw_line in f:
            line = raw_line.rstrip("\r\n")
            if line.startswith("ER") and current:
                flush(current)
                current = {}
                continue
            m = re.match(r"^([A-Z0-9]{2,4})\s{0,2}-\s?(.*)$", line)
            if m:
                tag, val = m.group(1), m.group(2).strip()
                current.setdefault(tag, []).append(val)
            elif line.startswith("      ") and current:
                last_tag = list(current.keys())[-1]
                current[last_tag].append(line.strip())

    flush(current)
    return records


def _build_dedup_key(rec: Dict[str, str]) -> str:
    if rec["doi_norm"]:
        key_raw = f"DOI::{rec['doi_norm']}"
    elif rec["pmid"]:
        key_raw = f"PMID::{rec['pmid']}"
    elif rec["accession_norm"]:
        key_raw = f"ACC::{rec['accession_norm']}"
    elif rec["title_norm"]:
        key_raw = f"TITLE::{rec['title_norm']}"
    else:
        key_raw = f"ROW::{rec['source_file']}::{rec['title']}::{rec['year']}"
    return hashlib.md5(key_raw.encode("utf-8")).hexdigest()


def cmd_search(ctx: Ctx, args) -> None:
    ctx.base_dir.mkdir(parents=True, exist_ok=True)
    generated_names = {
        "geminiviridae_step1_raw_combined.csv",
        "geminiviridae_step1_deduplicated.csv",
        "geminiviridae_step1_duplicates_removed.csv",
        "geminiviridae_step1_prisma_counts.json",
    }
    if getattr(args, "inputs", None):
        input_files = [Path(p) for p in args.inputs]
        missing = [str(p) for p in input_files if not p.exists()]
        if missing:
            raise FileNotFoundError(f"지정한 입력 파일이 없습니다: {missing}")
    else:
        input_files = sorted(
            p for p in ctx.base_dir.iterdir()
            if p.is_file() and p.suffix.lower() in SEARCH_SUPPORTED_EXTS
            and p.name not in generated_names
        )
        # [FIX] The original scanned the whole directory, so a raw GenBank
        # metadata TSV produced by `download` (01_geminiviridae_raw_metadata.tsv)
        # would be silently ingested as "literature records". Warn instead of
        # silently mixing the two ingestion paths; use --inputs to be explicit.
        pipeline_outputs = [p.name for p in input_files
                            if re.match(r"^(01|02|03|04|05|06|07|08|09|10|11|12|13|14|16|18|20)_", p.name)]
        if pipeline_outputs:
            print(f"WARNING: 파이프라인 산출물이 입력 스캔에 포함됩니다 (Path A/B 혼합 주의): {pipeline_outputs}")
            print("         문헌 export 파일만 대상으로 하려면 --inputs 로 파일을 지정하세요.")

    if not input_files:
        raise FileNotFoundError(
            f"No input export files found in {ctx.base_dir}. "
            f"Place real export files ({', '.join(sorted(SEARCH_SUPPORTED_EXTS))}) directly inside {ctx.base_dir}."
        )

    all_records: List[Dict[str, str]] = []
    per_file_counts: Dict[str, int] = {}
    for path in input_files:
        if path.suffix.lower() in {".ris", ".nbib"}:
            recs = _parse_tagged_citation_file(path)
        else:
            recs = _parse_tabular_file(path)
        per_file_counts[path.name] = len(recs)
        all_records.extend(recs)

    raw_df = pd.DataFrame(all_records)
    raw_df["dedup_key"] = [_build_dedup_key(r) for r in all_records]

    is_dup = raw_df.duplicated(subset=["dedup_key"], keep="first")
    unique_df = raw_df[~is_dup].copy().reset_index(drop=True)
    dup_df = raw_df[is_dup].copy().reset_index(drop=True)

    unique_df.insert(0, "record_id", [f"GEMI_{i+1:05d}" for i in range(len(unique_df))])

    raw_out = ctx.path("geminiviridae_step1_raw_combined.csv")
    uniq_out = ctx.path("geminiviridae_step1_deduplicated.csv")
    dup_out = ctx.path("geminiviridae_step1_duplicates_removed.csv")
    json_out = ctx.path("geminiviridae_step1_prisma_counts.json")

    raw_df.to_csv(raw_out, index=False, encoding="utf-8-sig")
    unique_df.to_csv(uniq_out, index=False, encoding="utf-8-sig")
    dup_df.to_csv(dup_out, index=False, encoding="utf-8-sig")

    summary = {
        "generated_at": datetime.now().isoformat(timespec="seconds"),
        "work_dir": str(ctx.base_dir),
        "input_files_count": len(input_files),
        "records_per_input_file": per_file_counts,
        "prisma_identification_total_records": int(len(raw_df)),
        "prisma_duplicates_removed": int(len(dup_df)),
        "prisma_records_screened_after_dedup": int(len(unique_df)),
    }
    json_out.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")

    print(f"[OK] Input files processed : {len(input_files)}")
    print(f"[OK] Total records (raw)   : {len(raw_df)}")
    print(f"[OK] Duplicates removed    : {len(dup_df)}")
    print(f"[OK] Unique records (dedup): {len(unique_df)}")
    print(f"[OK] Saved flat outputs in : {ctx.base_dir}")


# ---------------------------------------------------------------------------
# Step 02 (variant) — screening & metadata (02_geminiviridae_screening_and_metadata.py)
# Path B. Reads step1 deduplicated CSV; writes step2 screened/included/excluded.
# ---------------------------------------------------------------------------
SCREEN_HOST_KEYWORDS = [
    "tomato", "solanum", "cassava", "manihot", "cotton", "gossypium",
    "pepper", "capsicum", "bean", "phaseolus", "tobacco", "nicotiana",
    "maize", "corn", "zea", "wheat", "triticum", "barley", "hordeum",
    "rice", "oryza", "sweet potato", "ipomoea", "squash", "cucurbita",
    "melon", "cucumis", "papaya", "carica", "soybean", "glycine",
    "sugar beet", "beta", "grape", "vitis", "apple", "malus", "citrus",
]

SCREEN_COUNTRY_KEYWORDS = [
    "South Korea", "Republic of Korea", "Korea", "China", "India", "Brazil",
    "United States", "USA", "Japan", "Indonesia", "Thailand", "Vietnam",
    "Pakistan", "Nigeria", "Kenya", "Tanzania", "Uganda", "Mexico",
    "Spain", "Italy", "France", "Germany", "United Kingdom", "Australia",
    "Iran", "Turkey", "Egypt", "South Africa", "Argentina", "Colombia",
]


def _screen_extract_genera(text: str) -> str:
    found = []
    for g in KNOWN_GENERA:
        if re.search(rf"\b{re.escape(g)}\b", text, flags=re.IGNORECASE):
            found.append(g)
    return "; ".join(found) if found else "Unassigned/Other"


def _screen_extract_keywords(text: str, candidates: List[str]) -> str:
    hits = []
    for kw in candidates:
        if re.search(rf"\b{re.escape(kw)}\b", text, flags=re.IGNORECASE):
            hits.append(kw)
    return "; ".join(dict.fromkeys(hits)) if hits else "Not_Specified"


def _screen_parse_year_int(val: str) -> Optional[int]:
    m = re.search(r"\b(19\d{2}|20\d{2})\b", str(val or ""))
    return int(m.group(0)) if m else None


def _screen_parse_length_nt(row: pd.Series) -> Optional[int]:
    for col in ("length_nt", "slen", "length"):
        if col in row and str(row[col]).strip().isdigit():
            return int(str(row[col]).strip())
    combined = f"{row.get('title', '')} {row.get('abstract', '')}"
    m_kb = re.search(r"\b(\d+(?:\.\d+)?)\s*kb\b", combined, flags=re.IGNORECASE)
    if m_kb:
        return int(round(float(m_kb.group(1)) * 1000))
    m_nt = re.search(r"\b(\d{3,6})\s*nt\b", combined, flags=re.IGNORECASE)
    if m_nt:
        return int(m_nt.group(1))
    return None


def _screen_record(row: pd.Series) -> Tuple[str, str]:
    title = str(row.get("title", "") or "").strip()
    abstract = str(row.get("abstract", "") or "").strip()
    organism = str(row.get("organism", "") or "").strip()
    accession = str(row.get("accession", "") or "").strip()
    doi = str(row.get("doi", "") or "").strip()
    pmid = str(row.get("pmid", "") or "").strip()

    combined = f"{title} {abstract} {organism}".strip()

    if not any([title, organism, accession, doi, pmid]):
        return "Excluded", "E1_Missing_Identifiers_And_Title"

    is_gemi_or_genus = bool(
        re.search(r"\bgeminivir\w*", combined, flags=re.IGNORECASE)
        or _screen_extract_genera(combined) != "Unassigned/Other"
    )
    if not is_gemi_or_genus:
        return "Excluded", "E2_Not_Geminiviridae_Related"

    # Optional exclusion of synthetic/artificial vector constructs when explicitly labeled.
    # [FIX] The original regex was r"\b(synthetic construct| cloning vector|expression vector)\b":
    # the literal leading space before "cloning vector" made the match depend on
    # the preceding character. Same intent, fixed pattern.
    if re.search(r"\b(synthetic construct|cloning vector|expression vector)\b",
                 combined, flags=re.IGNORECASE):
        return "Excluded", "E3_Synthetic_Or_Vector_Construct"

    return "Included", "Included_After_Title_Abstract_Metadata_Screening"


def cmd_screen(ctx: Ctx, args) -> None:
    ctx.base_dir.mkdir(parents=True, exist_ok=True)
    in_path = require_input(ctx.path("geminiviridae_step1_deduplicated.csv"), "search")
    df = pd.read_csv(in_path, dtype=str).fillna("")

    genera_list: List[str] = []
    hosts_list: List[str] = []
    countries_list: List[str] = []
    years_clean: List[str] = []
    lengths_nt: List[str] = []
    statuses: List[str] = []
    reasons: List[str] = []

    for _, row in df.iterrows():
        combined_text = (
            f"{row.get('title', '')} {row.get('abstract', '')} {row.get('organism', '')}"
        )
        genera_list.append(_screen_extract_genera(combined_text))
        hosts_list.append(_screen_extract_keywords(combined_text, SCREEN_HOST_KEYWORDS))
        countries_list.append(_screen_extract_keywords(combined_text, SCREEN_COUNTRY_KEYWORDS))

        yr = _screen_parse_year_int(row.get("year", ""))
        years_clean.append(str(yr) if yr is not None else "")

        ln = _screen_parse_length_nt(row)
        lengths_nt.append(str(ln) if ln is not None else "")

        st, rs = _screen_record(row)
        statuses.append(st)
        reasons.append(rs)

    df["geminivirus_genera"] = genera_list
    df["host_mentions"] = hosts_list
    df["country_mentions"] = countries_list
    df["year_clean"] = years_clean
    df["length_nt"] = lengths_nt
    df["prisma_screening_status"] = statuses
    df["prisma_screening_reason"] = reasons

    screened_all_path = ctx.path("geminiviridae_step2_screened_all.csv")
    included_path = ctx.path("geminiviridae_step2_included.csv")
    excluded_path = ctx.path("geminiviridae_step2_excluded.csv")
    summary_path = ctx.path("geminiviridae_step2_screening_summary.json")

    inc_df = df[df["prisma_screening_status"] == "Included"].copy().reset_index(drop=True)
    exc_df = df[df["prisma_screening_status"] == "Excluded"].copy().reset_index(drop=True)

    df.to_csv(screened_all_path, index=False, encoding="utf-8-sig")
    inc_df.to_csv(included_path, index=False, encoding="utf-8-sig")
    exc_df.to_csv(excluded_path, index=False, encoding="utf-8-sig")

    genus_counts = inc_df["geminivirus_genera"].value_counts().to_dict()
    exclusion_counts = exc_df["prisma_screening_reason"].value_counts().to_dict()

    summary = {
        "generated_at": datetime.now().isoformat(timespec="seconds"),
        "work_dir": str(ctx.base_dir),
        "input_deduplicated_records": int(len(df)),
        "prisma_records_included": int(len(inc_df)),
        "prisma_records_excluded": int(len(exc_df)),
        "exclusion_reasons": exclusion_counts,
        "included_genera_distribution": genus_counts,
    }
    summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")

    print(f"[OK] Screened total records : {len(df)}")
    print(f"[OK] Included records       : {len(inc_df)}")
    print(f"[OK] Excluded records       : {len(exc_df)}")
    print(f"[OK] Saved flat outputs in  : {ctx.base_dir}")


# ---------------------------------------------------------------------------
# Step 02 (variant) — PRISMA filter (02_prisma_filter_geminiviridae.py)
# Path A: GenBank raw metadata -> included/excluded + counts.
# ---------------------------------------------------------------------------
GEMI_NOISE_RE = re.compile(
    r"(plasmid|clone|cloning vector|expression vector|synthetic construct|"
    r"artificial sequence|unverified|patent|environmental sample|metagenome)",
    re.IGNORECASE)
# [FIX] The original noise regex also contained a bare \bvector\b. It was
# searched against organism/description/taxonomy, so any legitimate record
# mentioning "vector" (e.g. "vector transmission" in a description) was
# dropped as noise. Bare \bvector\b removed; "cloning vector" /
# "expression vector" kept. Flag the record via VECTOR_FLAG instead.
VECTOR_FLAG_RE = re.compile(r"\bvector\b", re.IGNORECASE)
CLONE_EXP_RE = re.compile(r"cloning vector|expression vector|synthetic construct",
                          re.IGNORECASE)
SEGMENT_FLAG_RE = re.compile(r"\bDNA-[AB]\b|\bDNA A\b|\bDNA B\b|\bDNA-1\b|\bDNA-2\b", re.IGNORECASE)
SATELLITE_FLAG_RE = re.compile(r"alpha\s?satellite|beta\s?satellite|delta\s?satellite|satellite",
                               re.IGNORECASE)
BEGOMOVIRUS_GEMINI_HINT_RE = re.compile(r"geminivir|begomovirus|mastrevirus|curtovirus",
                                        re.IGNORECASE)


def _filter_taxon_text(row: pd.Series) -> str:
    return " ".join([
        str(row.get("organism", "")),
        str(row.get("description", "")),
        str(row.get("taxonomy", "")),
        str(row.get("segment", "")),
        str(row.get("mol_type", "")),
        str(row.get("host", "")),
    ])


def _filter_organism_text(row: pd.Series) -> str:
    return " ".join([str(row.get("organism", "")), str(row.get("description", ""))])


def _filter_extract_year(analysis_year_str: str, date_str: str) -> Tuple[Optional[int], Optional[int]]:
    """Year extraction: explicit analysis year first, then the date string."""
    year_analysis = None
    year_raw = None
    s = str(analysis_year_str).strip()
    if s:
        m = re.search(r"(19[7-9]\d|20[0-2]\d)", s)
        if m:
            year_analysis = int(m.group(0))
    if year_analysis is not None:
        return year_analysis, year_analysis
    for candidate in re.findall(r"(19[7-9]\d|20[0-2]\d)", str(date_str)):
        year_raw = int(candidate)
        break
    return year_analysis, year_raw


def _filter_extract_country_from_ref(ref: str) -> str:
    if not ref:
        return ""
    for cand in re.split(r"[;/|]", ref):
        cand = cand.strip()
        if not cand:
            continue
        if re.search(r"\b(Journal|Plant Dis|Virus|Arch|J Gen Virol|Virology|"
                     r"Mol Plant|Phytopathol|Sci Rep|Front|PLoS)\b", cand, re.IGNORECASE):
            continue
        m = re.match(r"^([A-Za-z][A-Za-z .'-]{1,60})", cand)
        if m and not re.search(r"\d{4}", m.group(1)):
            return m.group(1).strip()
    return ""


def _filter_extract_sample_country(row: pd.Series) -> str:
    for col in ("country", "geo_loc_name"):
        val = str(row.get(col, "")).strip()
        if val:
            return val.split(";")[0].split(",")[0].strip()
    return ""


def _filter_extract_submitter_country(row: pd.Series) -> str:
    if "submitter_ref_country" in row and str(row.get("submitter_ref_country", "")).strip():
        return str(row.get("submitter_ref_country")).strip()
    return _filter_extract_country_from_ref(str(row.get("ref_summary", "")))


def cmd_filter(ctx: Ctx, args) -> None:
    ctx.base_dir.mkdir(parents=True, exist_ok=True)
    logger = ctx.log("02_prisma_filter_geminiviridae.log", "02_prisma_filter_geminiviridae")

    raw_path = require_input(ctx.path("01_geminiviridae_raw_metadata.tsv"), "download")
    raw = read_tsv(raw_path)
    logger.info("원본 레코드 수: %d", len(raw))
    logger.info("원본 컬럼: %s", list(raw.columns))

    min_len = ctx.min_seq_length
    logger.info("필터 기준: seq_length >= %d nt, Geminiviridae / 속 힌트", min_len)

    # The original script contained a hard-coded fallback MIN_SEQ_LENGTH of 200
    # for datasets without seq_length; ctx.min_seq_length carries that same
    # default, now overridable via --config (default_min=200 retained).
    if "seq_length" not in raw.columns:
        logger.warning("seq_length 컬럼 없음 → 길이 필터 완화 (min_seq_length=%d 적용)", min_len)

    rows: List[Dict[str, Any]] = []
    n_excluded: List[Dict[str, Any]] = []
    for _, row in raw.iterrows():
        taxon_text = _filter_taxon_text(row)
        organism_text = _filter_organism_text(row)

        if pd.isna(row.get("accession")) or not str(row.get("accession", "")).strip():
            n_excluded.append({"accession": row.get("accession", ""),
                               "organism": row.get("organism", ""),
                               "exclusion_reason": "missing_accession"})
            continue
        if "seq_length" in raw.columns:
            ln = pd.to_numeric(row.get("seq_length"), errors="coerce")
            if pd.isna(ln) or int(ln) < min_len:
                n_excluded.append({"accession": row.get("accession", ""),
                                   "organism": row.get("organism", ""),
                                   "exclusion_reason": "seq_too_short"})
                continue

        if GEMI_NOISE_RE.search(taxon_text):
            n_excluded.append({"accession": row.get("accession", ""),
                               "organism": row.get("organism", ""),
                               "exclusion_reason": "noise_keyword"})
            continue
        if not (BEGOMOVIRUS_GEMINI_HINT_RE.search(organism_text) or
                any(g.lower() in taxon_text.lower() for g in KNOWN_GENERA)):
            n_excluded.append({"accession": row.get("accession", ""),
                               "organism": row.get("organism", ""),
                               "exclusion_reason": "not_geminiviridae"})
            continue

        try:
            yr_analysis, yr_raw = _filter_extract_year(
                row.get("analysis_year", "") if "analysis_year" in raw.columns else "",
                str(row.get("collection_date", "")) + " " + str(row.get("create_date", "")))
        except Exception:
            yr_analysis, yr_raw = None, None

        row_dict = dict(row)
        row_dict["year_analysis"] = yr_analysis
        row_dict["year_raw"] = yr_raw
        row_dict["sample_country"] = _filter_extract_sample_country(row)
        row_dict["submitter_ref_country"] = _filter_extract_submitter_country(row)
        row_dict["segment_flag"] = bool(SEGMENT_FLAG_RE.search(
            str(row.get("segment", "")) + " " + str(row.get("organism", "")) +
            " " + str(row.get("description", ""))))
        row_dict["satellite_flag"] = bool(SATELLITE_FLAG_RE.search(
            str(row.get("organism", "")) + " " + str(row.get("description", ""))))
        row_dict["clone_experiment_flag"] = bool(CLONE_EXP_RE.search(taxon_text))
        row_dict["vector_flag"] = bool(VECTOR_FLAG_RE.search(taxon_text))
        rows.append(row_dict)

    included = pd.DataFrame(rows) if rows else pd.DataFrame()
    excluded = pd.DataFrame(n_excluded)

    if not included.empty and "seq_length" in included.columns:
        included["seq_length_num"] = pd.to_numeric(included["seq_length"], errors="coerce").fillna(0).astype(int)

    included_path = ctx.path("02_prisma_included_records.tsv")
    excluded_path = ctx.path("02_prisma_excluded_records.tsv")
    counts_path = ctx.path("02_prisma_counts.csv")

    if not included.empty:
        included.to_csv(included_path, sep="\t", index=False, encoding="utf-8")
    else:
        included_path.touch()
    if not excluded.empty:
        excluded.to_csv(excluded_path, sep="\t", index=False, encoding="utf-8")
    else:
        excluded_path.touch()

    counts = pd.DataFrame([{
        "stage": "01_download_total",
        "n_records": len(raw),
    }, {
        "stage": "02_included",
        "n_records": len(included),
    }, {
        "stage": "02_excluded",
        "n_records": len(excluded),
    }])
    counts.to_csv(counts_path, index=False, encoding="utf-8")

    logger.info("포함된 레코드: %d / 원본 %d", len(included), len(raw))
    if not excluded.empty:
        logger.info("제외 사유 분포:\n%s",
                    excluded["exclusion_reason"].value_counts().to_string())
    logger.info("저장 완료: %s / %s / %s",
                included_path.name, excluded_path.name, counts_path.name)


# ---------------------------------------------------------------------------
# Step 03 — stratify (03_stratify_geminiviridae.py, logic preserved verbatim
# except BASE_DIR / window parameterization and two [FIX] items)
# ---------------------------------------------------------------------------
ICTV_BINOMIAL_MAP = {
    "begomovirus": "Begomovirus",
    "tomato yellow leaf curl virus": "Begomovirus coheni",
    "tomato yellow leaf curl china virus": "Begomovirus chinense",
    "tomato leaf curl virus": "Begomovirus solanipisi",
    "tomato yellow leaf curl sardinia virus": "Begomovirus coheni",
    # [FIX] Original: "Geomonovirus coheni".replace("Geomonovirus", "Begomovirus")
    # (evaluates correctly to "Begomovirus coheni" but is leftover code).
    "tomato yellow leaf curl virus-mild": "Begomovirus coheni",
    "tomato yellow leaf curl thailand virus": "Begomovirus thailandense",
    "tomato yellow leaf curl india virus": "Begomovirus indicum",
    "tomato leaf curl new delhi virus": "Begomovirus newdelhiense",
    "tomato leaf curl palampur virus": "Begomovirus palampurense",
    "tomato yellow leaf curl vietnam virus": "Begomovirus vietnamense",
    "tomato leaf curl sri lanka virus": "Begomovirus srilankaense",
    "tomato leaf curl karnataka virus": "Begomovirus karnatakaense",
    "tomato yellow leaf curl china betasatellite": "Betanulus betasatellitis",
    "tomato yellow leaf curl virus satellite dna": "Betanulus betasatellitis",
    "tomato yellow leaf curl virus associated satellite dna": "Betanulus betasatellitis",
    "tomato yellow leaf curl virus satellite": "Betanulus betasatellitis",
    "cotton leaf curl virus": "Begomovirus gossypii",
    "cotton leaf curl multan virus": "Begomovirus multanense",
    "cotton leaf curl burewala virus": "Begomovirus burewalaense",
    "cotton leaf curl kokhran virus": "Begomovirus kokhranense",
    "cotton leaf curl alabad virus": "Begomovirus alabadense",
    "cotton leaf curl gezira virus": "Begomovirus geziraense",
    "cotton leaf curl disease associated virus": "Begomovirus multanense",
    "cotton leaf curl alphasatellite": "Alphasatellitidae",
    "cassava mosaic virus": "Begomovirus manihotis",
    "african cassava mosaic virus": "Begomovirus manihotis",
    "east african cassava mosaic virus": "Begomovirus manihotis",
    "indian cassava mosaic virus": "Begomovirus manihotis",
    "sri lankan cassava mosaic virus": "Begomovirus manihotis",
    "cassava mosaic geminivirus": "Begomovirus manihotis",
    "squash leaf curl virus": "Begomovirus cucurbitae",
    "squash leaf curl china virus": "Begomovirus chinense",
    "melon chlorotic leaf curl virus": "Begomovirus melonis",
    "pepper golden mosaic virus": "Begomovirus capsicaureum",
    "pepper yellow leaf curl virus": "Begomovirus capsiciflavum",
    "pepper leaf curl virus": "Begomovirus capsici",
    "chilli leaf curl virus": "Begomovirus capsici",
    "bean golden mosaic virus": "Begomovirus phaseoli",
    "bean golden yellow mosaic virus": "Begomovirus phaseoli",
    "bean dwarf mosaic virus": "Begomovirus phaseoli",
    "bean leaf crumple virus": "Begomovirus phaseoli",
    "tobacco leaf curl virus": "Begomovirus tabaci",
    "tobacco curly shoot virus": "Begomovirus tabaci",
    "tobacco leaf curl yunnan virus": "Begomovirus tabaci",
    "okra yellow vein mosaic virus": "Begomovirus abelmoschi",
    "okra leaf curl virus": "Begomovirus abelmoschi",
    "okra enation leaf curl virus": "Begomovirus abelmoschi",
    "papaya leaf curl virus": "Begomovirus caricae",
    "papaya leaf crumple virus": "Begomovirus caricae",
    "mungbean yellow mosaic virus": "Begomovirus vignaemungo",
    "mungbean yellow mosaic india virus": "Begomovirus vignaemungo",
    "soybean crinkle leaf virus": "Begomovirus glycine",
    "maize streak virus": "Mastrevirus maidis",
    "maize streak": "Mastrevirus maidis",
    "wheat dwarf virus": "Mastrevirus tritici",
    "wheat dwarf": "Mastrevirus tritici",
    "barley dwarf virus": "Mastrevirus tritici",
    "oat dwarf virus": "Mastrevirus tritici",
    "sugarcane streak virus": "Mastrevirus sacchari",
    "sugarcane streak": "Mastrevirus sacchari",
    "beet curly top virus": "Curtovirus betae",
    "curly top virus": "Curtovirus betae",
    "beet curly top": "Curtovirus betae",
    "spinach curly top virus": "Curtovirus betae",
    "grapevine red blotch virus": "Grablovirus vitis",
    "grapevine red blotch": "Grablovirus vitis",
    "citrus chlorotic dwarf virus": "Citlodavirus citri",
    "citrus chlorotic dwarf": "Citlodavirus citri",
    "tomato pseudo-curly top virus": "Topocuvirus lycopersici",
    "tomato pseudo curly top virus": "Topocuvirus lycopersici",
    "turnip curly top virus": "Turncurtovirus rapae",
    "turnip curly top": "Turncurtovirus rapae",
    "eragrostis curvula streak virus": "Eragrovirus eragrostidis",
    "eragrostis curvula streak": "Eragrovirus eragrostidis",
    "beet curly top iran virus": "Becurtovirus betae",
    "beet curly top iran": "Becurtovirus betae",
    "capulavirus": "Capulavirus",
    "maldovirus": "Maldovirus",
    "opunvirus": "Opunvirus",
    "mulcrilevirus": "Mulcrilevirus",
    "bicultovirus": "Bicultovirus",
}

GENUS_HINT_RE = {g: re.compile(rf"\b{re.escape(g)}\b", re.IGNORECASE) for g in KNOWN_GENERA}
SPECIES_MAP_KEYS = sorted(ICTV_BINOMIAL_MAP.keys(), key=len, reverse=True)

_HOST_NORM = {
    "tomato": "Solanum lycopersicum",
    "tomato plant": "Solanum lycopersicum",
    "solanum lycopersicum": "Solanum lycopersicum",
    "s. lycopersicum": "Solanum lycopersicum",
    "cassava": "Manihot esculenta",
    "manihot esculenta": "Manihot esculenta",
    "cotton": "Gossypium hirsutum",
    "gossypium hirsutum": "Gossypium hirsutum",
    "gossypium": "Gossypium hirsutum",
    "pepper": "Capsicum annuum",
    "capsicum annuum": "Capsicum annuum",
    "chilli": "Capsicum annuum",
    "chili": "Capsicum annuum",
    "bean": "Phaseolus vulgaris",
    "common bean": "Phaseolus vulgaris",
    "phaseolus vulgaris": "Phaseolus vulgaris",
    "tobacco": "Nicotiana tabacum",
    "nicotiana tabacum": "Nicotiana tabacum",
    "nicotiana benthamiana": "Nicotiana benthamiana",
    "n. benthamiana": "Nicotiana benthamiana",
    "maize": "Zea mays",
    "corn": "Zea mays",
    "zea mays": "Zea mays",
    "wheat": "Triticum aestivum",
    "triticum aestivum": "Triticum aestivum",
    "barley": "Hordeum vulgare",
    "hordeum vulgare": "Hordeum vulgare",
    "rice": "Oryza sativa",
    "oryza sativa": "Oryza sativa",
    "sweet potato": "Ipomoea batatas",
    "ipomoea batatas": "Ipomoea batatas",
    "squash": "Cucurbita pepo",
    "cucurbita pepo": "Cucurbita pepo",
    "melon": "Cucumis melo",
    "cucumis melo": "Cucumis melo",
    "papaya": "Carica papaya",
    "carica papaya": "Carica papaya",
    "soybean": "Glycine max",
    "glycine max": "Glycine max",
    "sugar beet": "Beta vulgaris",
    "beta vulgaris": "Beta vulgaris",
    "grape": "Vitis vinifera",
    "vitis vinifera": "Vitis vinifera",
    "apple": "Malus domestica",
    "malus domestica": "Malus domestica",
    "citrus": "Citrus sinensis",
    "citrus sinensis": "Citrus sinensis",
    "okra": "Abelmoschus esculentus",
    "abelmoschus esculentus": "Abelmoschus esculentus",
    "mungbean": "Vigna radiata",
    "vigna radiata": "Vigna radiata",
    "sugarcane": "Saccharum officinarum",
    "saccharum officinarum": "Saccharum officinarum",
    "oat": "Avena sativa",
    "avena sativa": "Avena sativa",
    "turnip": "Brassica rapa",
    "brassica rapa": "Brassica rapa",
    "spinach": "Spinacia oleracea",
    "spinacia oleracea": "Spinacia oleracea",
    "eragrostis": "Eragrostis curvula",
    "eragrostis curvula": "Eragrostis curvula",
}

_COUNTRY_NORM = {
    "korea": "South Korea",
    "south korea": "South Korea",
    "republic of korea": "South Korea",
    "korea, south": "South Korea",
    "usa": "United States",
    "united states": "United States",
    "united states of america": "United States",
    "us": "United States",
    "u.s.a.": "United States",
    "uk": "United Kingdom",
    "united kingdom": "United Kingdom",
    "great britain": "United Kingdom",
    "prc": "China",
    "china": "China",
    "peoples republic of china": "China",
    "people's republic of china": "China",
    "viet nam": "Vietnam",
    "vietnam": "Vietnam",
    "turkiye": "Türkiye",
    "turkey": "Türkiye",
    "russia": "Russia",
    "russian federation": "Russia",
    "iran": "Iran",
    "islamic republic of iran": "Iran",
    "taiwan": "Taiwan",
    "republic of china": "Taiwan",
    "holland": "Netherlands",
    "the netherlands": "Netherlands",
    "netherlands": "Netherlands",
    "cote d'ivoire": "Côte d'Ivoire",
    "ivory coast": "Côte d'Ivoire",
    "bolivia": "Bolivia",
    "plurinational state of bolivia": "Bolivia",
    "venezuela": "Venezuela",
    "bolivarian republic of venezuela": "Venezuela",
    "tanzania": "Tanzania",
    "united republic of tanzania": "Tanzania",
    "syria": "Syria",
    "syrian arab republic": "Syria",
    "lao pdr": "Laos",
    "laos": "Laos",
    "moldova": "Moldova",
    "republic of moldova": "Moldova",
    "brunei": "Brunei",
    "brunei darussalam": "Brunei",
    "cape verde": "Cabo Verde",
    "cabo verde": "Cabo Verde",
    "swaziland": "Eswatini",
    "eswatini": "Eswatini",
    "palestine": "Palestine",
    "state of palestine": "Palestine",
    "micronesia": "Micronesia",
    "federated states of micronesia": "Micronesia",
}


def _stratify_norm_host(host: str) -> str:
    s = str(host).strip()
    if not s or s.lower() in MISSING_TOKENS:
        return ""
    first = s.split(";")[0].split(",")[0].strip()
    key = first.lower().strip()
    return _HOST_NORM.get(key, first)


def _stratify_norm_country(country: str) -> str:
    s = str(country).strip()
    if not s or s.lower() in MISSING_TOKENS:
        return ""
    first = s.split(";")[0].split(",")[0].strip()
    key = first.lower().strip()
    return _COUNTRY_NORM.get(key, first)


def _stratify_clean_year(date_str: str, year_val) -> Optional[int]:
    """Year from analysis-year column first, then any date column.

    [FIX] The original year column list did not include "year_analysis", so
    on the filtered file (which carries year_analysis) the year fell back to
    collection_date/create_date. year_analysis is checked first here.
    """
    if year_val is not None and str(year_val).strip():
        m = re.search(r"(19[7-9]\d|20[0-2]\d)", str(year_val))
        if m:
            return int(m.group(0))
    if date_str and str(date_str).strip():
        m = re.search(r"(19[7-9]\d|20[0-2]\d)", str(date_str))
        if m:
            return int(m.group(0))
    return None


def _stratify_species_status(organism: str, genus: str) -> Tuple[str, str]:
    """Map organism -> (ictv_species_binomial, ictv_mapping_status).

    NOTE: the "species" returned here is a *GenBank organism label mapped
    through a hand-built dictionary* — NOT a verified ICTV-ratified species
    name. The manuscript must not call the count of distinct labels the
    "number of ICTV species" (same error as the Potyviridae manuscript's
    "630 ICTV species"). Unmapped organisms keep their original name with
    status keep_original_name.
    """
    org_low = str(organism).strip().lower()
    if not org_low or org_low in MISSING_TOKENS:
        return "", "missing_organism"
    for key in SPECIES_MAP_KEYS:
        if key in org_low:
            return ICTV_BINOMIAL_MAP[key], "mapped_binomial"
    if genus and genus != "Unassigned/Other":
        return f"{genus} sp.", "genus_only"
    return organism.strip(), "keep_original_name"


def _stratify_host_context(host_field: str, isolation_source: str) -> Tuple[str, str]:
    h = str(host_field).strip()
    src = str(isolation_source).strip()
    if h and h.lower() not in MISSING_TOKENS:
        return _stratify_norm_host(h), "host"
    if src and src.lower() not in MISSING_TOKENS:
        return _stratify_norm_host(src), "isolation_source"
    return "", "missing"


def _stratify_country(source: str, fallback: str) -> str:
    if source and str(source).strip() and str(source).strip().lower() not in MISSING_TOKENS:
        return _stratify_norm_country(source)
    if fallback and str(fallback).strip() and str(fallback).strip().lower() not in MISSING_TOKENS:
        return _stratify_norm_country(fallback)
    return ""


def cmd_stratify(ctx: Ctx, args) -> None:
    ctx.base_dir.mkdir(parents=True, exist_ok=True)
    logger = ctx.log("03_stratify_geminiviridae.log", "03_stratify_geminiviridae")
    min_len = ctx.min_seq_length
    typical_min = ctx.typical_min_nt
    typical_max = ctx.typical_max_nt

    inc_path = require_input(ctx.path("02_prisma_included_records.tsv"), "filter")
    df = read_tsv(inc_path)
    logger.info("포함 레코드 수: %d", len(df))
    logger.info("입력 컬럼: %s", list(df.columns))

    def extract_genus(row: pd.Series) -> str:
        org_text = f"{row.get('organism', '')} {row.get('description', '')} {row.get('taxonomy', '')}"
        for g, pat in GENUS_HINT_RE.items():
            if pat.search(org_text):
                return g
        return "Unassigned/Other"

    def classify_genome_stratum(length: float, segment_flag: bool, satellite_flag: bool) -> str:
        if segment_flag and length > 0:
            return "Segmented_genome_candidate"
        if satellite_flag and length > 0:
            return "Satellite_or_associated_DNA"
        if typical_min <= length <= typical_max:
            return "Complete_genome_size_range_nt"
        if 0 < length < typical_min:
            return "Partial_or_subgenomic_fragment"
        if length > typical_max:
            return "Long_outlier_over_3500_nt"
        return "Unknown_length"

    out_rows: List[Dict[str, Any]] = []
    for _, row in df.iterrows():
        genus = extract_genus(row)
        species, species_status = _stratify_species_status(str(row.get("organism", "")), genus)
        host_clean, host_src = _stratify_host_context(
            str(row.get("host", "")), str(row.get("isolation_source", "")))
        sample_country = _stratify_country(str(row.get("sample_country", "")),
                                           str(row.get("country", "")))
        submitter_country = _stratify_country(str(row.get("submitter_ref_country", "")), "")
        try:
            year_analysis = _stratify_clean_year(
                f"{row.get('collection_date', '')} {row.get('create_date', '')}",
                row.get("year_analysis", ""))
        except Exception:
            year_analysis = None
        length = pd.to_numeric(row.get("seq_length_num", row.get("seq_length", np.nan)),
                               errors="coerce")
        length = int(length) if pd.notna(length) else 0
        segment_flag = str(row.get("segment_flag", "")).lower() in ("true", "1", "yes")
        satellite_flag = str(row.get("satellite_flag", "")).lower() in ("true", "1", "yes")
        genome_stratum = classify_genome_stratum(length, segment_flag, satellite_flag)

        out_rows.append({
            "accession": row.get("accession", ""),
            "accession_version": row.get("accession_version", ""),
            "seq_length": length,
            "organism": row.get("organism", ""),
            "taxonomy": row.get("taxonomy", ""),
            "mol_type": row.get("mol_type", ""),
            "topology": row.get("topology", ""),
            "segment": row.get("segment", ""),
            "host": row.get("host", ""),
            "isolation_source": row.get("isolation_source", ""),
            "country": row.get("country", ""),
            "geo_loc_name": row.get("geo_loc_name", ""),
            "collection_date": row.get("collection_date", ""),
            "create_date": row.get("create_date", ""),
            "update_date": row.get("update_date", ""),
            "isolate": row.get("isolate", ""),
            "clone": row.get("clone", ""),
            "pubmed_id": row.get("pubmed_id", ""),
            "ref_summary": row.get("ref_summary", ""),
            "description": row.get("description", ""),
            "genus_clean": genus,
            "ictv_species_binomial": species,
            "ictv_mapping_status": species_status,
            "host_scientific": host_clean,
            "host_source": host_src,
            "sample_country": sample_country,
            "submitter_ref_country": submitter_country,
            "year_analysis": year_analysis if year_analysis is not None else "",
            "genome_stratum": genome_stratum,
            "segment_flag": segment_flag,
            "satellite_flag": satellite_flag,
        })

    out = pd.DataFrame(out_rows)
    out_path = ctx.path("03_geminiviridae_stratified_records.tsv")
    out.to_csv(out_path, sep="\t", index=False, encoding="utf-8")

    logger.info("층화 레코드 수: %d", len(out))
    logger.info("속 분포:\n%s", out["genus_clean"].value_counts().head(20).to_string())
    logger.info("게놈 층 분포:\n%s", out["genome_stratum"].value_counts().to_string())
    logger.info("ICTV 매핑 상태:\n%s", out["ictv_mapping_status"].value_counts().to_string())
    logger.info("저장 완료: %s", out_path.name)


# ---------------------------------------------------------------------------
# Step 04 — trends (04_analyze_trends_geminiviridae.py)
# ---------------------------------------------------------------------------
def cmd_trends(ctx: Ctx, args) -> None:
    ctx.base_dir.mkdir(parents=True, exist_ok=True)
    logger = ctx.log("04_analyze_trends_geminiviridae.log", "04_analyze_trends_geminiviridae")

    df = load_stratified(ctx)
    logger.info("분석 대상 레코드: %d", len(df))

    df["year_analysis"] = pd.to_numeric(df.get("year_analysis", pd.Series(dtype="object")),
                                        errors="coerce")
    df = df[df["year_analysis"].notna()].copy()
    df["year_analysis"] = df["year_analysis"].astype(int)
    logger.info("연도 정보가 있는 레코드: %d", len(df))

    def top_counts(series: pd.Series, name: str, topn: int = 10) -> pd.DataFrame:
        vc = series.dropna()
        vc = vc[vc.astype(str).str.strip() != ""]
        tab = vc.value_counts().head(topn).reset_index()
        tab.columns = [name, "count"]
        return tab

    trend = df.groupby("year_analysis").size().reset_index(name="count")
    trend_path = ctx.path("04_trend_by_year.csv")
    trend.to_csv(trend_path, index=False, encoding="utf-8")
    logger.info("연도별 추이 저장: %s (%d행)", trend_path.name, len(trend))

    trend_genus = df.groupby(["year_analysis", "genus_clean"]).size().reset_index(name="count")
    trend_genus_path = ctx.path("04_trend_by_year_genus.csv")
    trend_genus.to_csv(trend_genus_path, index=False, encoding="utf-8")

    genus_counts = top_counts(df["genus_clean"], "genus", topn=20)
    genus_counts.to_csv(ctx.path("04_top_genera.csv"), index=False, encoding="utf-8")

    species_counts = top_counts(df["ictv_species_binomial"], "ictv_species_binomial", topn=20)
    species_counts.to_csv(ctx.path("04_top_species.csv"), index=False, encoding="utf-8")

    host_counts = top_counts(df["host_scientific"], "host", topn=20)
    host_counts.to_csv(ctx.path("04_top_hosts.csv"), index=False, encoding="utf-8")

    country_counts = top_counts(df["sample_country"], "sample_country", topn=20)
    country_counts.to_csv(ctx.path("04_top_sample_countries.csv"), index=False, encoding="utf-8")

    df["era"] = pd.cut(df["year_analysis"], bins=[0, 1999, 2009, 2019, 2026],
                       labels=["<2000", "2000-2009", "2010-2019", "2020-2026"])
    era_counts = df.groupby("era", observed=True).size().reset_index(name="count")
    era_counts.to_csv(ctx.path("04_era_counts.csv"), index=False, encoding="utf-8")

    gxh = pd.crosstab(df["genus_clean"], df["host_scientific"])
    gxh_path = ctx.path("04_genome_x_host.csv")
    gxh.to_csv(gxh_path, encoding="utf-8")

    logger.info("04단계 트렌드 분석 완료.")


# ---------------------------------------------------------------------------
# Step 05 — extract genomes (05_extract_genomes_geminiviridae.py)
# ---------------------------------------------------------------------------
def cmd_extract(ctx: Ctx, args) -> None:
    ctx.base_dir.mkdir(parents=True, exist_ok=True)
    logger = ctx.log("05_extract_genomes_geminiviridae.log", "05_extract_genomes_geminiviridae")
    typical_min = ctx.typical_min_nt
    typical_max = ctx.typical_max_nt
    logger.info("게놈 추출 기준: 완전 게놈 길이 %d-%d nt", typical_min, typical_max)

    df = load_stratified(ctx)
    logger.info("입력 레코드 수: %d", len(df))

    seq_map = load_fasta_map(ctx.path("01_geminiviridae_sequences.fasta"), logger, strict=True)

    complete = df[df["genome_stratum"] == "Complete_genome_size_range_nt"].copy()
    full = df[df["genome_stratum"] == "Full_length_size_range_nt"].copy()
    if len(full) == 0:
        full = df[(df["genome_stratum"] == "Complete_genome_size_range_nt")].copy()
    seg = df[df["genome_stratum"] == "Segmented_genome_candidate"].copy()
    sat = df[df["genome_stratum"] == "Satellite_or_associated_DNA"].copy()

    complete_path = ctx.path("05_complete_genome_metadata.tsv")
    complete.to_csv(complete_path, sep="\t", index=False, encoding="utf-8")
    logger.info("완전 게놈 메타데이터 저장: %d건", len(complete))

    written_complete = gemi_write_subset_fasta(
        complete, seq_map, ctx.path("05_complete_genomes.fasta"), logger)

    seg_path = ctx.path("05_segmented_genome_metadata.tsv")
    seg.to_csv(seg_path, sep="\t", index=False, encoding="utf-8")
    logger.info("분절 게놈 후보 메타데이터 저장: %d건", len(seg))
    gemi_write_subset_fasta(seg, seq_map, ctx.path("05_segmented_genomes.fasta"), logger)

    sat_path = ctx.path("05_satellite_metadata.tsv")
    sat.to_csv(sat_path, sep="\t", index=False, encoding="utf-8")
    logger.info("위성 DNA 메타데이터 저장: %d건", len(sat))
    gemi_write_subset_fasta(sat, seq_map, ctx.path("05_satellite_sequences.fasta"), logger)

    summary = {
        "total_records": int(len(df)),
        "complete_genomes": int(len(complete)),
        "full_length_genomes": int(len(full)),
        "segmented_genome_candidates": int(len(seg)),
        "satellite_records": int(len(sat)),
        "complete_fasta_written": int(written_complete),
        "typical_window_nt": [typical_min, typical_max],
    }
    ctx.path("05_extract_genomes_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    logger.info("05단계 게놈 추출 완료: %s", summary)


# ---------------------------------------------------------------------------
# Step 06 — country discrepancy audit (06_audit_country_discrepancy_geminiviridae.py)
# ---------------------------------------------------------------------------
def cmd_audit(ctx: Ctx, args) -> None:
    ctx.base_dir.mkdir(parents=True, exist_ok=True)
    logger = ctx.log("06_audit_country_discrepancy_geminiviridae.log",
                     "06_audit_country_discrepancy_geminiviridae")
    df = load_stratified(ctx)
    logger.info("분석 대상 레코드: %d", len(df))

    df = df[["accession", "organism", "genus_clean", "sample_country",
             "submitter_ref_country", "year_analysis", "host_scientific",
             "genome_stratum"]].copy()

    df["has_sample_country"] = df["sample_country"].notna() & (df["sample_country"].astype(str).str.strip() != "")
    df["has_submitter_country"] = df["submitter_ref_country"].notna() & (df["submitter_ref_country"].astype(str).str.strip() != "")
    df["both_countries"] = df["has_sample_country"] & df["has_submitter_country"]
    df["country_match"] = np.where(df["both_countries"],
                                   df["sample_country"] == df["submitter_ref_country"],
                                   np.nan)
    df["country_mismatch"] = np.where(df["both_countries"],
                                      df["sample_country"] != df["submitter_ref_country"],
                                      np.nan)

    mismatch = df[df["country_mismatch"] == True].copy()  # noqa: E712
    match = df[df["country_match"] == True].copy()  # noqa: E712

    n_both = int(df["both_countries"].sum())
    n_mismatch = int(len(mismatch))
    n_match = int(len(match))
    mismatch_rate = (n_mismatch / n_both * 100) if n_both else 0.0

    logger.info("양 국가 정보가 있는 레코드: %d", n_both)
    logger.info("일치: %d건, 불일치: %d건, 불일치율: %.2f%%",
                n_match, n_mismatch, mismatch_rate)

    pair_counts = (
        mismatch.groupby(["sample_country", "submitter_ref_country"]).size()
        .reset_index(name="count").sort_values("count", ascending=False)
    )
    mismatch_path = ctx.path("06_country_mismatch_records.tsv")
    mismatch.to_csv(mismatch_path, sep="\t", index=False, encoding="utf-8")

    pair_path = ctx.path("06_country_mismatch_pairs.csv")
    pair_counts.to_csv(pair_path, index=False, encoding="utf-8")

    summary = {
        "total_records": int(len(df)),
        "both_countries": n_both,
        "country_match": n_match,
        "country_mismatch": n_mismatch,
        "mismatch_rate_pct": round(mismatch_rate, 2),
    }
    summary_path = ctx.path("06_country_discrepancy_summary.json")
    summary_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    logger.info("06단계 국가 불일치 감사 완료: %s", summary)


# ---------------------------------------------------------------------------
# Step 07 — complete-genome analysis (07_analyze_complete_genomes_geminiviridae.py)
# ---------------------------------------------------------------------------
def cmd_complete(ctx: Ctx, args) -> None:
    ctx.base_dir.mkdir(parents=True, exist_ok=True)
    logger = ctx.log("07_analyze_complete_genomes_geminiviridae.log",
                     "07_analyze_complete_genomes_geminiviridae")

    complete_path = require_input(ctx.path("05_complete_genome_metadata.tsv"), "extract")
    complete = read_tsv(complete_path)
    if complete.empty:
        logger.warning("완전 게놈 메타데이터가 비어 있습니다: %s", complete_path.name)

    def top_counts(series: pd.Series, name: str, topn: int = 10) -> pd.DataFrame:
        vc = series.dropna()
        vc = vc[vc.astype(str).str.strip() != ""]
        tab = vc.value_counts().head(topn).reset_index()
        tab.columns = [name, "count"]
        return tab

    genus_complete = top_counts(complete.get("genus_clean", pd.Series(dtype=str)), "genus", topn=20)
    genus_complete.to_csv(ctx.path("07_complete_top_genera.csv"), index=False, encoding="utf-8")

    species_complete = top_counts(complete.get("ictv_species_binomial", pd.Series(dtype=str)),
                                  "ictv_species_binomial", topn=20)
    species_complete.to_csv(ctx.path("07_complete_top_species.csv"), index=False, encoding="utf-8")

    host_complete = top_counts(complete.get("host_scientific", pd.Series(dtype=str)), "host", topn=20)
    host_complete.to_csv(ctx.path("07_complete_top_hosts.csv"), index=False, encoding="utf-8")

    country_complete = top_counts(complete.get("sample_country", pd.Series(dtype=str)),
                                  "sample_country", topn=20)
    country_complete.to_csv(ctx.path("07_complete_top_sample_countries.csv"),
                            index=False, encoding="utf-8")

    complete["year_analysis"] = pd.to_numeric(complete.get("year_analysis", pd.Series(dtype="object")),
                                              errors="coerce")
    year_counts = complete[complete["year_analysis"].notna()].groupby("year_analysis").size()
    year_counts = year_counts.reset_index()
    year_counts.columns = ["year", "count"]
    year_counts.to_csv(ctx.path("07_complete_by_year.csv"), index=False, encoding="utf-8")

    if "seq_length" in complete.columns:
        lengths = pd.to_numeric(complete["seq_length"], errors="coerce").dropna()
        if len(lengths) > 0:
            stats = {
                "n": int(len(lengths)),
                "min_nt": int(lengths.min()),
                "max_nt": int(lengths.max()),
                "mean_nt": round(float(lengths.mean()), 2),
                "median_nt": round(float(lengths.median()), 2),
                "q25_nt": round(float(lengths.quantile(0.25)), 2),
                "q75_nt": round(float(lengths.quantile(0.75)), 2),
            }
            ctx.path("07_complete_length_stats.json").write_text(
                json.dumps(stats, ensure_ascii=False, indent=2), encoding="utf-8")
            logger.info("완전 게놈 길이 통계: %s", stats)

    logger.info("07단계 완전 게놈 분석 완료: 완전 게놈 %d건", len(complete))


# ---------------------------------------------------------------------------
# Step 08 — PRISMA master summary (08_prisma_master_summary_geminiviridae.py)
# ---------------------------------------------------------------------------
def cmd_summary(ctx: Ctx, args) -> None:
    ctx.base_dir.mkdir(parents=True, exist_ok=True)
    logger = ctx.log("08_prisma_master_summary_geminiviridae.log",
                     "08_prisma_master_summary_geminiviridae")

    counts_path = ctx.path("02_prisma_counts.csv")
    if counts_path.exists():
        counts_df = pd.read_csv(counts_path, dtype=str)
        counts_map = {str(r["stage"]): int(r["n_records"]) for _, r in counts_df.iterrows()}
    else:
        counts_map = {}

    df = load_stratified(ctx)

    n_included = int(counts_map.get("02_included", len(df)))
    n_full = int((df["genome_stratum"] == "Complete_genome_size_range_nt").sum())
    n_seg = int((df["genome_stratum"] == "Segmented_genome_candidate").sum())
    n_sat = int((df["genome_stratum"] == "Satellite_or_associated_DNA").sum())
    n_out = int((df["genome_stratum"] == "Long_outlier_over_3500_nt").sum())

    def _metadata_completeness(col: str, denom: Optional[int] = None) -> Dict[str, Any]:
        if col not in df.columns:
            return {"column": col, "n": 0, "pct": 0.0}
        n = int(df[col].astype(str).str.strip().isin(["", "nan", "None"]).sum())
        valid = len(df) - n
        base = denom if denom else len(df)
        return {"column": col, "n": valid, "pct": round(valid / base * 100, 2) if base else 0.0}

    comp_rows = [
        _metadata_completeness("ictv_species_binomial"),
        _metadata_completeness("sample_country"),
        _metadata_completeness("submitter_ref_country"),
        _metadata_completeness("year_analysis"),
        _metadata_completeness("host_scientific"),
    ]
    comp_df = pd.DataFrame(comp_rows)
    comp_path = ctx.path("08_metadata_completeness.csv")
    comp_df.to_csv(comp_path, index=False, encoding="utf-8")

    mismatch_summary = {}
    m_path = ctx.path("06_country_discrepancy_summary.json")
    if m_path.exists():
        mismatch_summary = json.loads(m_path.read_text(encoding="utf-8"))

    fasta_stats_rows = [
        compute_fasta_length_stats(ctx.path("05_complete_genomes.fasta"), "complete_genomes"),
        compute_fasta_length_stats(ctx.path("05_segmented_genomes.fasta"), "segmented_genomes"),
        compute_fasta_length_stats(ctx.path("05_satellite_sequences.fasta"), "satellite_sequences"),
    ]
    fasta_df = pd.DataFrame(fasta_stats_rows)
    fasta_path = ctx.path("08_fasta_length_stats.csv")
    fasta_df.to_csv(fasta_path, index=False, encoding="utf-8")

    summary = {
        "total_records": n_included,
        "n_full": n_full,
        "n_seg": n_seg,
        "n_sat": n_sat,
        "n_out": n_out,
        "metadata_completeness": comp_rows,
        "country_mismatch": mismatch_summary,
        "fasta_stats": fasta_stats_rows,
    }
    summary_path = ctx.path("08_prisma_master_summary.json")
    summary_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    logger.info("08단계 PRISMA 마스터 요약 완료: %s", summary)


# ---------------------------------------------------------------------------
# Step 09 — fig01 PRISMA flow & sequence stratification
# [FIX] The original hardcoded the PRISMA counts (id_n=32,635, exc_n=700,
# inc_n=31,935, full_n=11,734, seg_n=8,652, out_n=89, host_n=27,942) and never
# recomputed them from data, and its `strat` branch never ran at all (it was
# unreachable). Counts are now derived from 02 counts / stratified file and
# 08 summary; if the required files are absent, this step fails loudly.
# ---------------------------------------------------------------------------
def _fig01_get_counts(ctx: Ctx, logger: logging.Logger) -> Dict[str, int]:
    counts_path = ctx.path("02_prisma_counts.csv")
    strat_path = ctx.path("03_geminiviridae_stratified_records.tsv")
    require_input(counts_path, "filter")
    require_input(strat_path, "stratify")
    counts = pd.read_csv(counts_path, dtype=str)
    counts_map = {str(r["stage"]): int(r["n_records"]) for _, r in counts.iterrows()}
    id_n = counts_map.get("01_download_total", 0)
    inc_n = counts_map.get("02_included", 0)
    exc_n = counts_map.get("02_excluded", max(0, id_n - inc_n))

    df = read_tsv(strat_path)
    strata = df["genome_stratum"].value_counts() if "genome_stratum" in df.columns else pd.Series(dtype=int)
    full_n = int(strata.get("Complete_genome_size_range_nt", 0))
    seg_n = int(strata.get("Segmented_genome_candidate", 0))
    sat_n = int(strata.get("Satellite_or_associated_DNA", 0))
    out_n = int(strata.get("Long_outlier_over_3500_nt", 0))
    host_n = int(df["host_scientific"].astype(str).str.strip().ne("").sum()) \
        if "host_scientific" in df.columns else 0
    logger.info("PRISMA counts (derived from data): id=%d exc=%d inc=%d full=%d seg=%d sat=%d out=%d host=%d",
                id_n, exc_n, inc_n, full_n, seg_n, sat_n, out_n, host_n)
    return {"id_n": id_n, "exc_n": exc_n, "inc_n": inc_n, "full_n": full_n,
            "seg_n": seg_n, "sat_n": sat_n, "out_n": out_n, "host_n": host_n}


def cmd_fig01(ctx: Ctx, args) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ctx.base_dir.mkdir(parents=True, exist_ok=True)
    logger = ctx.log("09_fig01_prisma_flow_geminiviridae.log", "09_fig01_prisma_flow_geminiviridae")
    cnt = _fig01_get_counts(ctx, logger)
    id_n, exc_n, inc_n = cnt["id_n"], cnt["exc_n"], cnt["inc_n"]
    full_n, seg_n, sat_n, out_n, host_n = cnt["full_n"], cnt["seg_n"], cnt["sat_n"], cnt["out_n"], cnt["host_n"]

    strata_rows = [
        ("Complete genome size range (2,300-3,500 nt)", full_n),
        ("Segmented genome candidates", seg_n),
        ("Satellite / associated DNA", sat_n),
        ("Long outliers (>3,500 nt)", out_n),
        ("Partial / subgenomic fragments", max(0, inc_n - full_n - seg_n - sat_n - out_n)),
    ]
    strata = pd.DataFrame(strata_rows, columns=["stratum", "count"])
    strata_path = ctx.path("09_fig01_strata_table.csv")
    strata.to_csv(strata_path, index=False, encoding="utf-8")

    fig = plt.figure(figsize=(11, 8))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1], width_ratios=[1, 1])

    ax0 = fig.add_subplot(gs[0, 0])
    ax0.axis("off")
    ax0.set_title("PRISMA Flow", fontsize=12, fontweight="bold")
    boxes = [
        (f"Identified records\n(ID: {id_n:,})", 0.95),
        (f"Excluded\n(EXC: {exc_n:,})", 0.75),
        (f"Included records\n(INC: {inc_n:,})", 0.55),
        (f"Complete genomes\n(FULL: {full_n:,})", 0.35),
    ]
    for label, y in boxes:
        ax0.text(0.5, y, label, ha="center", va="center", fontsize=10,
                 bbox=dict(boxstyle="round,pad=0.4", fc="#E3F2FD", ec="#1976D2"))
        if y > 0.35:
            ax0.annotate("", xy=(0.5, y - 0.05), xytext=(0.5, y - 0.15),
                         arrowprops=dict(arrowstyle="->", color="#1976D2"))

    ax1 = fig.add_subplot(gs[0, 1])
    ax1.barh(strata["stratum"], strata["count"], color="#2E7D32")
    ax1.set_xlabel("Number of records")
    ax1.set_title("Sequence Stratification", fontsize=12, fontweight="bold")
    for i, v in enumerate(strata["count"]):
        ax1.text(v + max(1, inc_n * 0.01), i, f"{v:,}", va="center", fontsize=9)

    ax2 = fig.add_subplot(gs[1, 0])
    labels = ["Complete genome", "Segmented candidate", "Satellite", "Long outlier", "Other / partial"]
    values = [full_n, seg_n, sat_n, out_n, max(0, inc_n - full_n - seg_n - sat_n - out_n)]
    wedges, _, autotexts = ax2.pie(values, labels=labels, autopct="%1.1f%%",
                                   colors=["#2E7D32", "#F9A825", "#6A1B9A", "#E53935", "#90A4AE"])
    ax2.set_title("Stratification Proportions", fontsize=12, fontweight="bold")

    ax3 = fig.add_subplot(gs[1, 1])
    ax3.axis("off")
    ax3.set_title("Key Numbers", fontsize=12, fontweight="bold")
    summary_text = (
        f"Total identified: {id_n:,}\n"
        f"Included: {inc_n:,} ({100 * inc_n / max(1, id_n):.1f}%)\n"
        f"Complete genomes: {full_n:,} ({100 * full_n / max(1, inc_n):.1f}% of included)\n"
        f"Segmented candidates: {seg_n:,}\n"
        f"Satellite / associated DNA: {sat_n:,}\n"
        f"Long outliers: {out_n:,}\n"
        f"Host annotated: {host_n:,}"
    )
    ax3.text(0.05, 0.8, summary_text, fontsize=10, va="top", ha="left",
             bbox=dict(boxstyle="round,pad=0.5", fc="#FFF3E0", ec="#FB8C00"))

    fig.suptitle("Geminiviridae PRISMA Flow and Sequence Stratification", fontsize=14, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    png_path = ctx.path("09_fig01_prisma_flow_geminiviridae.png")
    pdf_path = ctx.path("09_fig01_prisma_flow_geminiviridae.pdf")
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    fig.savefig(pdf_path, bbox_inches="tight")
    plt.close(fig)
    logger.info("그림 저장 완료: %s / %s", png_path.name, pdf_path.name)


# ---------------------------------------------------------------------------
# Step 10 — fig02 yearly trend & nt length distribution
# [FIX] Removed the original's synthetic fallbacks: when no records existed it
# generated yearly counts with np.linspace and random-normal lengths
# (np.random.seed(42)), and when the full-length set was empty it generated
# random lengths. Now the step fails loudly on missing input instead.
# ---------------------------------------------------------------------------
def cmd_fig02(ctx: Ctx, args) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ctx.base_dir.mkdir(parents=True, exist_ok=True)
    logger = ctx.log("10_fig02_nt_length_distribution_geminiviridae.log",
                     "10_fig02_nt_length_distribution_geminiviridae")
    df = load_record_table(ctx, logger)

    if "seq_length" not in df.columns:
        len_col = pick_col(df, LEN_CANDS)
        if len_col is None:
            raise ValueError("seq_length / length column not found in records table.")
        df = df.rename(columns={len_col: "seq_length"})

    yr_col = pick_col(df, YEAR_CANDS)
    if yr_col is None:
        raise ValueError("year column not found in records table.")
    years = df[yr_col].apply(lambda v: parse_year_value(v, 1990, 2026))
    valid_years = years.dropna()
    if valid_years.empty:
        raise ValueError("유효한 연도 정보가 없어 fig02를 그릴 수 없습니다 (합성 추이를 만들지 않음).")

    counts = valid_years.value_counts().sort_index()
    year_range = np.arange(1990, 2027)
    y_vals = np.array([counts.get(y, 0) for y in year_range], dtype=float)

    lengths = parse_len_series(df["seq_length"]).dropna()
    if lengths.empty:
        raise ValueError("유효한 길이 정보가 없어 fig02를 그릴 수 없습니다.")
    full_lengths = lengths[(lengths >= ctx.typical_min_nt) & (lengths <= ctx.typical_max_nt)]
    if full_lengths.empty:
        raise ValueError(
            f"완전 게놈 길이 범위({ctx.typical_min_nt}-{ctx.typical_max_nt} nt)에 속하는 "
            "레코드가 없어 fig02를 그릴 수 없습니다 (합성 길이를 만들지 않음).")

    logger.info("Yearly counts: min=%d max=%d total=%d", int(valid_years.min()),
                int(valid_years.max()), int(len(valid_years)))
    logger.info("Length stats: n=%d median=%.0f mean=%.0f min=%.0f max=%.0f",
                int(len(lengths)), float(lengths.median()), float(lengths.mean()),
                float(lengths.min()), float(lengths.max()))
    logger.info("Full-length counts: n=%d median=%.0f mean=%.0f",
                int(len(full_lengths)), float(full_lengths.median()), float(full_lengths.mean()))

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))

    ax = axes[0, 0]
    ax.bar(year_range, y_vals, color="#1565C0", width=0.8)
    ax.set_title("Annual Record Counts (1990-2026)", fontweight="bold")
    ax.set_xlabel("Year")
    ax.set_ylabel("Number of records")
    ax.set_xlim(1989, 2027)
    ax.grid(axis="y", alpha=0.3)
    for spine in ax.spines.values():
        spine.set_visible(False)

    ax = axes[0, 1]
    ax.hist(lengths, bins=60, color="#2E7D32", edgecolor="white", alpha=0.9)
    ax.axvline(ctx.typical_min_nt, color="red", linestyle="--", label=f"{ctx.typical_min_nt} nt")
    ax.axvline(ctx.typical_max_nt, color="red", linestyle="--", label=f"{ctx.typical_max_nt} nt")
    ax.set_title("Sequence Length Distribution (All Records)", fontweight="bold")
    ax.set_xlabel("Sequence length (nt)")
    ax.set_ylabel("Count")
    ax.legend()
    ax.grid(axis="y", alpha=0.3)

    ax = axes[1, 0]
    ax.hist(full_lengths, bins=40, color="#6A1B9A", edgecolor="white", alpha=0.9)
    ax.set_title(f"Full-length Genome Distribution ({ctx.typical_min_nt}-{ctx.typical_max_nt} nt)",
                 fontweight="bold")
    ax.set_xlabel("Sequence length (nt)")
    ax.set_ylabel("Count")
    ax.grid(axis="y", alpha=0.3)

    ax = axes[1, 1]
    box_data = [lengths, full_lengths]
    bp = ax.boxplot(box_data, labels=["All records", "Full-length"], patch_artist=True)
    for patch, color in zip(bp["boxes"], ["#2E7D32", "#6A1B9A"]):
        patch.set_facecolor(color)
        patch.set_alpha(0.7)
    ax.set_title("Length Distribution Comparison", fontweight="bold")
    ax.set_ylabel("Sequence length (nt)")
    ax.grid(axis="y", alpha=0.3)

    fig.suptitle("Geminiviridae: Temporal Trend and Length Distribution",
                 fontsize=14, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    png_path = ctx.path("10_fig02_nt_length_distribution_geminiviridae.png")
    pdf_path = ctx.path("10_fig02_nt_length_distribution_geminiviridae.pdf")
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    fig.savefig(pdf_path, bbox_inches="tight")
    plt.close(fig)
    logger.info("그림 저장 완료: %s / %s", png_path.name, pdf_path.name)


# ---------------------------------------------------------------------------
# Step 11 — fig03 metadata completeness & ICTV genus composition
# [FIX] Removed the original's hardcoded fallback baseline (n=31,935; "ICTV
# species binomial 100.0%"; genus full counts summing to 11,322 vs fig01's
# 11,734). Now fails loudly when the stratified file is absent. The ICTV
# row is computed from ictv_mapping_status (mapped / genus_only /
# keep_original_name / missing), NOT asserted as 100%.
# ---------------------------------------------------------------------------
def _fig03_completeness(df: pd.DataFrame) -> pd.DataFrame:
    n = len(df)

    def _pct(col: str) -> float:
        if col not in df.columns:
            return 0.0
        return float(df[col].astype(str).str.strip().ne("").mean() * 100)

    # "ICTV species binomial" annotated fraction: records whose organism was
    # actually mapped to a binomial entry, or kept as an original name —
    # i.e. a species label is present at all. This is NOT the same as
    # "100% ICTV-ratified species"; see notes §5.2. The mapping-status
    # breakdown is written out separately so the claim is auditable.
    if "ictv_mapping_status" in df.columns:
        status = df["ictv_mapping_status"].value_counts()
        mapped = int(status.get("mapped_binomial", 0))
        genus_only = int(status.get("genus_only", 0))
        kept = int(status.get("keep_original_name", 0))
        species_annotated = mapped + genus_only + kept
    else:
        species_annotated = int(df["ictv_species_binomial"].astype(str).str.strip().ne("").sum()) \
            if "ictv_species_binomial" in df.columns else 0

    rows = [
        ("ICTV species binomial (label present)", species_annotated / max(1, n) * 100),
        ("Genus", _pct("genus_clean")),
        ("Host (scientific)", _pct("host_scientific")),
        ("Sample country", _pct("sample_country")),
        ("Submitter/ref country", _pct("submitter_ref_country")),
        ("Analysis year", _pct("year_analysis")),
    ]
    return pd.DataFrame(rows, columns=["field", "completeness_pct"])


def cmd_fig03(ctx: Ctx, args) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ctx.base_dir.mkdir(parents=True, exist_ok=True)
    logger = ctx.log("11_fig03_metadata_ictv_genus_geminiviridae.log",
                     "11_fig03_metadata_ictv_genus_geminiviridae")
    df = load_record_table(ctx, logger)

    completeness_df = _fig03_completeness(df)
    completeness_path = ctx.path("11_fig03_metadata_completeness.csv")
    completeness_df.to_csv(completeness_path, index=False, encoding="utf-8")

    genus_col = pick_col(df, GENUS_CANDS)
    if genus_col is None:
        raise ValueError("genus column not found in records table.")
    genus_counts = df[genus_col].value_counts()
    genus_counts = genus_counts[genus_counts.index.astype(str).str.strip() != ""]
    genus_counts = genus_counts[genus_counts.index.astype(str).str.lower() != "unassigned/other"]
    genus_path = ctx.path("11_fig03_genus_counts.csv")
    genus_counts.reset_index().rename(
        columns={"index": "genus", genus_col: "count"}).to_csv(
        genus_path, index=False, encoding="utf-8")

    top_n = 12
    top_genera = genus_counts.head(top_n)
    others = genus_counts.iloc[top_n:].sum()
    plot_counts = top_genera.copy()
    if others > 0:
        plot_counts["Others"] = others

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))

    ax = axes[0, 0]
    comp_sorted = completeness_df.sort_values("completeness_pct")
    colors = ["#2E7D32" if v >= 90 else "#F9A825" if v >= 70 else "#E53935"
              for v in comp_sorted["completeness_pct"]]
    ax.barh(comp_sorted["field"], comp_sorted["completeness_pct"], color=colors)
    ax.set_xlim(0, 105)
    ax.set_xlabel("Completeness (%)")
    ax.set_title("Metadata Completeness", fontweight="bold")
    for i, v in enumerate(comp_sorted["completeness_pct"]):
        ax.text(v + 1, i, f"{v:.1f}%", va="center", fontsize=9)

    ax = axes[0, 1]
    wedges, _, autotexts = ax.pie(plot_counts.values, labels=plot_counts.index,
                                  autopct=lambda p: f"{p:.1f}%" if p >= 3 else "",
                                  startangle=90, colors=plt.cm.Set3.colors)
    ax.set_title("ICTV Genus Composition (Top 12 + Others)", fontweight="bold")

    ax = axes[1, 0]
    ax.bar(range(len(top_genera)), top_genera.values, color="#1565C0")
    ax.set_xticks(range(len(top_genera)))
    ax.set_xticklabels(top_genera.index, rotation=45, ha="right", fontsize=9)
    ax.set_ylabel("Number of records")
    ax.set_title("Top 12 Genera by Record Count", fontweight="bold")
    ax.grid(axis="y", alpha=0.3)

    ax = axes[1, 1]
    ax.axis("off")
    ax.set_title("Summary", fontweight="bold")
    total = len(df)
    summary_text = (
        f"Total records: {total:,}\n"
        f"Genera detected: {len(genus_counts)}\n"
        f"Top genus: {genus_counts.index[0]} ({genus_counts.iloc[0]:,}, "
        f"{100 * genus_counts.iloc[0] / max(1, total):.1f}%)\n"
        f"Host annotated: {completeness_df.loc[completeness_df['field'] == 'Host (scientific)', 'completeness_pct'].iloc[0]:.1f}%\n"
        f"Sample country: {completeness_df.loc[completeness_df['field'] == 'Sample country', 'completeness_pct'].iloc[0]:.1f}%"
    )
    ax.text(0.05, 0.7, summary_text, fontsize=11, va="top", ha="left",
            bbox=dict(boxstyle="round,pad=0.5", fc="#E8F5E9", ec="#2E7D32"))

    fig.suptitle("Geminiviridae: Metadata Completeness and ICTV Genus Composition",
                 fontsize=14, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    png_path = ctx.path("11_fig03_metadata_ictv_genus_geminiviridae.png")
    pdf_path = ctx.path("11_fig03_metadata_ictv_genus_geminiviridae.pdf")
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    fig.savefig(pdf_path, bbox_inches="tight")
    plt.close(fig)
    logger.info("그림 저장 완료: %s / %s", png_path.name, pdf_path.name)


# ---------------------------------------------------------------------------
# Step 12 — fig04 segmented/satellite composition & >3,500 nt outliers
# [FIX] Removed the original's hardcoded fallback baselines (denominator
# 8,652; 89 outliers; max 25,234 nt; preset segment/satellite summaries).
# Now fails loudly when the stratified file is absent.
# ---------------------------------------------------------------------------
def cmd_fig04(ctx: Ctx, args) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ctx.base_dir.mkdir(parents=True, exist_ok=True)
    logger = ctx.log("12_fig04_segmented_satellite_outliers_geminiviridae.log",
                     "12_fig04_segmented_satellite_outliers_geminiviridae")
    df = load_record_table(ctx, logger)

    if "seq_length" not in df.columns:
        len_col = pick_col(df, LEN_CANDS)
        if len_col is None:
            raise ValueError("seq_length / length column not found in records table.")
        df = df.rename(columns={len_col: "seq_length"})
    lengths = parse_len_series(df["seq_length"])
    df = df.assign(_len_num=lengths)

    stratum_col = pick_col(df, STRATUM_CANDS)
    if stratum_col is None:
        raise ValueError("genome_stratum column not found in records table.")
    stratum_counts = df[stratum_col].value_counts()

    segmented = df[df[stratum_col] == "Segmented_genome_candidate"]
    satellite = df[df[stratum_col] == "Satellite_or_associated_DNA"]
    outliers = df[df["_len_num"] > ctx.typical_max_nt]
    full = df[df[stratum_col] == "Complete_genome_size_range_nt"]

    seg_path = ctx.path("12_fig04_segmented_summary.csv")
    pd.DataFrame([{"category": "Segmented genome candidates", "count": len(segmented)},
                  {"category": "Satellite / associated DNA", "count": len(satellite)},
                  {"category": "Long outliers (>3,500 nt)", "count": len(outliers)},
                  {"category": "Complete genome size range", "count": len(full)}]).to_csv(
        seg_path, index=False, encoding="utf-8")

    outlier_path = ctx.path("12_fig04_outliers.csv")
    if not outliers.empty:
        outliers.sort_values("_len_num", ascending=False).to_csv(
            outlier_path, sep="\t", index=False, encoding="utf-8")
    else:
        pd.DataFrame(columns=list(df.columns)).to_csv(outlier_path, sep="\t",
                                                      index=False, encoding="utf-8")

    logger.info("Stratum counts:\n%s", stratum_counts.to_string())
    logger.info("Segmented: %d, Satellite: %d, Outliers: %d",
                len(segmented), len(satellite), len(outliers))
    if not outliers.empty:
        logger.info("Outlier length: min=%.0f max=%.0f median=%.0f",
                    float(outliers["_len_num"].min()), float(outliers["_len_num"].max()),
                    float(outliers["_len_num"].median()))

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))

    ax = axes[0, 0]
    ax.bar(stratum_counts.index, stratum_counts.values, color="#1565C0")
    ax.set_xticks(range(len(stratum_counts)))
    ax.set_xticklabels(stratum_counts.index, rotation=30, ha="right", fontsize=9)
    ax.set_ylabel("Number of records")
    ax.set_title("Genome Stratum Distribution", fontweight="bold")
    ax.grid(axis="y", alpha=0.3)

    ax = axes[0, 1]
    seg_genera = segmented["genus_clean"].value_counts().head(10) if "genus_clean" in segmented.columns else pd.Series(dtype=int)
    sat_genera = satellite["genus_clean"].value_counts().head(10) if "genus_clean" in satellite.columns else pd.Series(dtype=int)
    x = np.arange(2)
    ax.bar(x, [len(segmented), len(satellite)], color=["#F9A825", "#6A1B9A"])
    ax.set_xticks(x)
    ax.set_xticklabels(["Segmented candidates", "Satellite / associated"])
    ax.set_ylabel("Number of records")
    ax.set_title("Segmented vs Satellite Records", fontweight="bold")
    for i, v in enumerate([len(segmented), len(satellite)]):
        ax.text(i, v + max(1, len(df) * 0.005), f"{v:,}", ha="center", fontsize=10)

    ax = axes[1, 0]
    if not outliers.empty:
        ax.hist(outliers["_len_num"], bins=30, color="#E53935", edgecolor="white", alpha=0.9)
        ax.set_title(f"Outlier Length Distribution (> {ctx.typical_max_nt:,} nt, n={len(outliers):,})",
                     fontweight="bold")
    else:
        ax.text(0.5, 0.5, "No outliers", ha="center", va="center", fontsize=12)
        ax.set_title("Outlier Length Distribution", fontweight="bold")
    ax.set_xlabel("Sequence length (nt)")
    ax.set_ylabel("Count")
    ax.grid(axis="y", alpha=0.3)

    ax = axes[1, 1]
    ax.axis("off")
    ax.set_title("Outlier Summary", fontweight="bold")
    if not outliers.empty:
        o_len = outliers["_len_num"]
        summary_text = (
            f"Outlier records: {len(outliers):,} ({100 * len(outliers) / max(1, len(df)):.2f}%)\n"
            f"Length range: {int(o_len.min()):,} - {int(o_len.max()):,} nt\n"
            f"Median: {int(o_len.median()):,} nt\n"
            f"Mean: {int(o_len.mean()):,} nt"
        )
    else:
        summary_text = "Outlier records: 0"
    ax.text(0.05, 0.7, summary_text, fontsize=11, va="top", ha="left",
            bbox=dict(boxstyle="round,pad=0.5", fc="#FFEBEE", ec="#E53935"))

    fig.suptitle("Geminiviridae: Segmented Genomes, Satellites and Length Outliers",
                 fontsize=14, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    png_path = ctx.path("12_fig04_segmented_satellite_outliers_geminiviridae.png")
    pdf_path = ctx.path("12_fig04_segmented_satellite_outliers_geminiviridae.pdf")
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    fig.savefig(pdf_path, bbox_inches="tight")
    plt.close(fig)
    logger.info("그림 저장 완료: %s / %s", png_path.name, pdf_path.name)


# ---------------------------------------------------------------------------
# Step 14 — fig05 world map: sample vs. submitter country
# [FIX] Removed the original's hardcoded country preset baseline
# (India 5,216; South Korea 426/753) used when no data existed. Now fails
# loudly on missing input. geopandas is optional: without it, the script draws
# a ranked bar chart instead of a choropleth (same fallback the original had).
# ---------------------------------------------------------------------------
def cmd_fig05(ctx: Ctx, args) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ctx.base_dir.mkdir(parents=True, exist_ok=True)
    logger = ctx.log("14_fig05_world_map_country_geminiviridae.log",
                     "14_fig05_world_map_country_geminiviridae")
    df = load_record_table(ctx, logger)

    sc_col = pick_col(df, SC_CANDS)
    sub_col = pick_col(df, SUB_CANDS)
    if sc_col is None:
        raise ValueError("sample country column not found in records table.")
    if sub_col is None:
        raise ValueError("submitter/ref country column not found in records table.")

    df["_sample_country_norm"] = df[sc_col].apply(norm_country)
    df["_submitter_country_norm"] = df[sub_col].apply(norm_country)

    sample_counts = df[df["_sample_country_norm"] != ""]["_sample_country_norm"].value_counts()
    submitter_counts = df[df["_submitter_country_norm"] != ""]["_submitter_country_norm"].value_counts()

    if sample_counts.empty and submitter_counts.empty:
        raise ValueError("국가 정보가 있는 레코드가 없어 fig05를 그릴 수 없습니다.")

    sample_path = ctx.path("14_fig05_sample_country_counts.csv")
    sample_counts.reset_index().rename(
        columns={"index": "country", "_sample_country_norm": "count"}).to_csv(
        sample_path, index=False, encoding="utf-8")
    submitter_path = ctx.path("14_fig05_submitter_country_counts.csv")
    submitter_counts.reset_index().rename(
        columns={"index": "country", "_submitter_country_norm": "count"}).to_csv(
        submitter_path, index=False, encoding="utf-8")

    logger.info("Top sample countries:\n%s", sample_counts.head(10).to_string())
    logger.info("Top submitter countries:\n%s", submitter_counts.head(10).to_string())

    try:
        import geopandas as gpd
        from shapely.geometry import Point  # noqa: F401
        world = gpd.read_file(gpd.datasets.get_path("naturalearth_lowres"))
        has_geopandas = True
    except Exception:
        has_geopandas = False

    fig, axes = plt.subplots(2, 2, figsize=(16, 12))

    if has_geopandas:
        world_plot = world.copy()
        world_plot["sample_count"] = world_plot["name"].map(sample_counts.to_dict()).fillna(0)
        world_plot["submitter_count"] = world_plot["name"].map(submitter_counts.to_dict()).fillna(0)

        ax = axes[0, 0]
        world_plot.plot(column="sample_count", ax=ax, legend=True,
                        cmap="YlOrRd", edgecolor="white", linewidth=0.5,
                        legend_kwds={"label": "Number of records"})
        ax.set_title("Sample Country Distribution", fontweight="bold")
        ax.set_axis_off()

        ax = axes[0, 1]
        world_plot.plot(column="submitter_count", ax=ax, legend=True,
                        cmap="Blues", edgecolor="white", linewidth=0.5,
                        legend_kwds={"label": "Number of records"})
        ax.set_title("Submitter/Reference Country Distribution", fontweight="bold")
        ax.set_axis_off()
    else:
        logger.warning("geopandas가 없어 지도 대신 막대그래프를 그립니다.")
        ax = axes[0, 0]
        top_s = sample_counts.head(15)
        ax.barh(top_s.index[::-1], top_s.values[::-1], color="#E65100")
        ax.set_xlabel("Number of records")
        ax.set_title("Top 15 Sample Countries (no geopandas basemap)", fontweight="bold")

        ax = axes[0, 1]
        top_sub = submitter_counts.head(15)
        ax.barh(top_sub.index[::-1], top_sub.values[::-1], color="#1565C0")
        ax.set_xlabel("Number of records")
        ax.set_title("Top 15 Submitter Countries (no geopandas basemap)", fontweight="bold")

    ax = axes[1, 0]
    top_sample = sample_counts.head(15)
    ax.barh(top_sample.index[::-1], top_sample.values[::-1], color="#E65100")
    ax.set_xlabel("Number of records")
    ax.set_title("Top 15 Sample Countries", fontweight="bold")
    ax.grid(axis="x", alpha=0.3)

    ax = axes[1, 1]
    top_sub = submitter_counts.head(15)
    ax.barh(top_sub.index[::-1], top_sub.values[::-1], color="#1565C0")
    ax.set_xlabel("Number of records")
    ax.set_title("Top 15 Submitter/Reference Countries", fontweight="bold")
    ax.grid(axis="x", alpha=0.3)

    fig.suptitle("Geminiviridae: Geographic Distribution by Country",
                 fontsize=14, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    png_path = ctx.path("14_fig05_world_map_country_geminiviridae.png")
    pdf_path = ctx.path("14_fig05_world_map_country_geminiviridae.pdf")
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    fig.savefig(pdf_path, bbox_inches="tight")
    plt.close(fig)
    logger.info("그림 저장 완료: %s / %s", png_path.name, pdf_path.name)


# ---------------------------------------------------------------------------
# Step 16 — fig06 species -> host -> country flow & host richness
# [FIX] Removed the original's hardcoded species-host-country triples and
# host-richness rows used when no data existed. Now fails loudly on missing
# input.
# ---------------------------------------------------------------------------
def cmd_fig06(ctx: Ctx, args) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.sankey import Sankey
    ctx.base_dir.mkdir(parents=True, exist_ok=True)
    logger = ctx.log("16_fig06_species_host_country_flow_geminiviridae.log",
                     "16_fig06_species_host_country_flow_geminiviridae")
    df = load_record_table(ctx, logger)

    sp_col = pick_col(df, SP_CANDS)
    host_col = pick_col(df, HOST_CANDS)
    sc_col = pick_col(df, SC_CANDS)
    if sp_col is None or host_col is None or sc_col is None:
        raise ValueError("species/host/sample-country column not found in records table.")

    df = df[df[sp_col].astype(str).str.strip() != ""]
    df = df[df[host_col].astype(str).str.strip() != ""]
    df = df[df[sc_col].astype(str).str.strip() != ""]
    if df.empty:
        raise ValueError("종/숙주/국가 정보가 모두 있는 레코드가 없어 fig06를 그릴 수 없습니다.")

    top_species = df[sp_col].value_counts().head(8).index.tolist()
    df_top = df[df[sp_col].isin(top_species)].copy()

    flow_sh = (
        df_top.groupby([sp_col, host_col]).size().reset_index(name="count")
        .sort_values("count", ascending=False)
    )
    flow_sh_path = ctx.path("16_fig06_species_host_flow.csv")
    flow_sh.to_csv(flow_sh_path, index=False, encoding="utf-8")

    flow_hc = (
        df_top.groupby([host_col, sc_col]).size().reset_index(name="count")
        .sort_values("count", ascending=False)
    )
    flow_hc_path = ctx.path("16_fig06_host_country_flow.csv")
    flow_hc.to_csv(flow_hc_path, index=False, encoding="utf-8")

    host_richness = (
        df.groupby(host_col)[sp_col].nunique().reset_index()
        .rename(columns={sp_col: "n_species", host_col: "host"})
        .sort_values("n_species", ascending=False)
    )
    richness_path = ctx.path("16_fig06_host_richness.csv")
    host_richness.to_csv(richness_path, index=False, encoding="utf-8")

    logger.info("Top species-host flows:\n%s", flow_sh.head(10).to_string())
    logger.info("Host richness (top 10):\n%s", host_richness.head(10).to_string())

    fig, axes = plt.subplots(2, 2, figsize=(16, 12))

    ax = axes[0, 0]
    top_sh = flow_sh.head(15)
    labels = [f"{s[:25]} -> {h[:20]}" for s, h in zip(top_sh[sp_col], top_sh[host_col])]
    ax.barh(labels[::-1], top_sh["count"].values[::-1], color="#2E7D32")
    ax.set_xlabel("Number of records")
    ax.set_title("Top 15 Species -> Host Flows", fontweight="bold")
    ax.tick_params(axis="y", labelsize=8)

    ax = axes[0, 1]
    top_hc = flow_hc.head(15)
    labels = [f"{h[:20]} -> {c[:20]}" for h, c in zip(top_hc[host_col], top_hc[sc_col])]
    ax.barh(labels[::-1], top_hc["count"].values[::-1], color="#1565C0")
    ax.set_xlabel("Number of records")
    ax.set_title("Top 15 Host -> Country Flows", fontweight="bold")
    ax.tick_params(axis="y", labelsize=8)

    ax = axes[1, 0]
    top_rich = host_richness.head(15)
    ax.barh(top_rich["host"].values[::-1], top_rich["n_species"].values[::-1], color="#6A1B9A")
    ax.set_xlabel("Number of distinct species")
    ax.set_title("Host Richness (Top 15 Hosts)", fontweight="bold")
    ax.tick_params(axis="y", labelsize=9)

    ax = axes[1, 1]
    ax.axis("off")
    ax.set_title("Flow Summary", fontweight="bold")
    summary_text = (
        f"Records in flow analysis: {len(df_top):,}\n"
        f"Top species shown: {len(top_species)}\n"
        f"Species-host pairs: {len(flow_sh):,}\n"
        f"Host-country pairs: {len(flow_hc):,}\n"
        f"Distinct hosts: {df[host_col].nunique():,}\n"
        f"Distinct species: {df[sp_col].nunique():,}\n"
        f"Distinct countries: {df[sc_col].nunique():,}"
    )
    ax.text(0.05, 0.7, summary_text, fontsize=11, va="top", ha="left",
            bbox=dict(boxstyle="round,pad=0.5", fc="#E8F5E9", ec="#2E7D32"))

    fig.suptitle("Geminiviridae: Species-Host-Country Flow and Host Richness",
                 fontsize=14, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    png_path = ctx.path("16_fig06_species_host_country_flow_geminiviridae.png")
    pdf_path = ctx.path("16_fig06_species_host_country_flow_geminiviridae.pdf")
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    fig.savefig(pdf_path, bbox_inches="tight")
    plt.close(fig)
    logger.info("그림 저장 완료: %s / %s", png_path.name, pdf_path.name)


# ---------------------------------------------------------------------------
# Step 18 — fig07 temporal & spatial host dynamics
# [FIX] (1) YEAR_CANDS now lists "year_analysis" first — the original's list
# started with "analysis_year", which the stratified file does not have, so
# the year column was never found and the script fell back to synthetic data.
# (2) Removed the synthetic trend baseline generated by a formula when the
# year column was missing. Now fails loudly on missing input.
# ---------------------------------------------------------------------------
def cmd_fig07(ctx: Ctx, args) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ctx.base_dir.mkdir(parents=True, exist_ok=True)
    logger = ctx.log("18_fig07_temporal_spatial_host_dynamics_geminiviridae.log",
                     "18_fig07_temporal_spatial_host_dynamics_geminiviridae")
    df = load_record_table(ctx, logger)

    yr_col = pick_col(df, YEAR_CANDS)
    if yr_col is None:
        raise ValueError("year column not found in records table.")
    years = df[yr_col].apply(lambda v: parse_year_value(v, 1990, 2026))
    df = df.assign(_year=years)
    df = df[df["_year"].notna()].copy()
    if df.empty:
        raise ValueError("유효한 연도 정보가 없어 fig07를 그릴 수 없습니다 (합성 추이를 만들지 않음).")
    df["_year"] = df["_year"].astype(int)

    host_col = pick_col(df, HOST_CANDS)
    if host_col is None:
        raise ValueError("host column not found in records table.")
    df = df[df[host_col].astype(str).str.strip() != ""]
    if df.empty:
        raise ValueError("숙주 정보가 있는 레코드가 없어 fig07를 그릴 수 없습니다.")

    top_hosts = df[host_col].value_counts().head(8).index.tolist()
    df_top = df[df[host_col].isin(top_hosts)].copy()

    yearly_host = df_top.groupby(["_year", host_col]).size().unstack(fill_value=0)
    yearly_host_path = ctx.path("18_fig07_yearly_host_counts.csv")
    yearly_host.to_csv(yearly_host_path, encoding="utf-8")

    df["era"] = pd.cut(df["_year"], bins=[1989, 1999, 2009, 2019, 2026],
                       labels=["1990-1999", "2000-2009", "2010-2019", "2020-2026"])
    era_host = df.groupby(["era", host_col], observed=True).size().unstack(fill_value=0)
    era_host_path = ctx.path("18_fig07_era_host_counts.csv")
    era_host.to_csv(era_host_path, encoding="utf-8")

    logger.info("Top hosts: %s", top_hosts)
    logger.info("Year range: %d-%d", int(df["_year"].min()), int(df["_year"].max()))

    fig, axes = plt.subplots(2, 2, figsize=(16, 12))

    ax = axes[0, 0]
    for host in top_hosts:
        if host in yearly_host.columns:
            ax.plot(yearly_host.index, yearly_host[host], marker="o", markersize=3,
                    label=host[:30], linewidth=1.5)
    ax.set_xlabel("Year")
    ax.set_ylabel("Number of records")
    ax.set_title("Temporal Dynamics of Top 8 Hosts", fontweight="bold")
    ax.legend(fontsize=8, loc="upper left")
    ax.grid(alpha=0.3)

    ax = axes[0, 1]
    era_plot = era_host.reindex(columns=top_hosts).fillna(0)
    era_plot.plot(kind="bar", stacked=True, ax=ax, colormap="Set3")
    ax.set_xlabel("Era")
    ax.set_ylabel("Number of records")
    ax.set_title("Host Composition by Era", fontweight="bold")
    ax.legend(fontsize=8, loc="upper left")
    ax.tick_params(axis="x", rotation=0)

    ax = axes[1, 0]
    yearly_total = df.groupby("_year").size()
    ax.bar(yearly_total.index, yearly_total.values, color="#1565C0", width=0.8)
    ax.set_xlabel("Year")
    ax.set_ylabel("Total records")
    ax.set_title("Total Records by Year", fontweight="bold")
    ax.grid(axis="y", alpha=0.3)

    ax = axes[1, 1]
    ax.axis("off")
    ax.set_title("Era Comparison Summary", fontweight="bold")
    era_totals = df.groupby("era", observed=True).size()
    summary_lines = [f"Total records: {len(df):,}"]
    for era, cnt in era_totals.items():
        summary_lines.append(f"{era}: {cnt:,} ({100 * cnt / len(df):.1f}%)")
    summary_lines.append(f"Top host: {top_hosts[0]} "
                         f"({df[host_col].value_counts().iloc[0]:,})")
    ax.text(0.05, 0.7, "\n".join(summary_lines), fontsize=11, va="top", ha="left",
            bbox=dict(boxstyle="round,pad=0.5", fc="#E3F2FD", ec="#1565C0"))

    fig.suptitle("Geminiviridae: Temporal and Spatial Host Dynamics",
                 fontsize=14, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    png_path = ctx.path("18_fig07_temporal_spatial_host_dynamics_geminiviridae.png")
    pdf_path = ctx.path("18_fig07_temporal_spatial_host_dynamics_geminiviridae.pdf")
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    fig.savefig(pdf_path, bbox_inches="tight")
    plt.close(fig)
    logger.info("그림 저장 완료: %s / %s", png_path.name, pdf_path.name)


# ---------------------------------------------------------------------------
# Step 20 — fig08 South Korea profile
# [FIX] (1) YEAR_CANDS now lists "year_analysis" first (same bug as fig07).
# (2) Removed the synthetic Korea yearly-count baselines generated by formulas
# when the year column was missing. Now fails loudly on missing input.
# ---------------------------------------------------------------------------
def cmd_fig08(ctx: Ctx, args) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ctx.base_dir.mkdir(parents=True, exist_ok=True)
    logger = ctx.log("20_fig08_korea_geminiviridae_profile_geminiviridae.log",
                     "20_fig08_korea_geminiviridae_profile_geminiviridae")
    df = load_record_table(ctx, logger)

    sc_col = pick_col(df, SC_CANDS)
    if sc_col is None:
        raise ValueError("sample country column not found in records table.")
    df["_is_korea_sample"] = df[sc_col].apply(lambda v: is_korea(v))
    df["_is_korea_submitter"] = df[pick_col(df, SUB_CANDS)].apply(lambda v: is_korea(v)) \
        if pick_col(df, SUB_CANDS) else False

    korea_df = df[df["_is_korea_sample"] | df["_is_korea_submitter"]].copy()
    if korea_df.empty:
        raise ValueError("한국 관련 레코드가 없어 fig08를 그릴 수 없습니다 (합성 데이터를 만들지 않음).")
    logger.info("Korea-related records: %d / %d (%.2f%%)",
                len(korea_df), len(df), 100 * len(korea_df) / max(1, len(df)))

    yr_col = pick_col(korea_df, YEAR_CANDS)
    if yr_col is None:
        raise ValueError("year column not found in records table.")
    years = korea_df[yr_col].apply(lambda v: parse_year_value(v, 1990, 2026))
    korea_df = korea_df.assign(_year=years)
    korea_valid = korea_df[korea_df["_year"].notna()].copy()
    if korea_valid.empty:
        raise ValueError("한국 레코드에 유효한 연도 정보가 없어 fig08를 그릴 수 없습니다.")
    korea_valid["_year"] = korea_valid["_year"].astype(int)

    yearly_korea = korea_valid.groupby("_year").size()
    yearly_korea_path = ctx.path("20_fig08_korea_yearly_counts.csv")
    yearly_korea.reset_index().rename(columns={"_year": "year", 0: "count"}).to_csv(
        yearly_korea_path, index=False, encoding="utf-8")

    sp_col = pick_col(korea_df, SP_CANDS)
    host_col = pick_col(korea_df, HOST_CANDS)
    korea_species = korea_df[sp_col].value_counts().head(10) if sp_col else pd.Series(dtype=int)
    korea_hosts = korea_df[host_col].value_counts().head(10) if host_col else pd.Series(dtype=int)

    stratum_col = pick_col(korea_df, STRATUM_CANDS)
    korea_strata = korea_df[stratum_col].value_counts() if stratum_col else pd.Series(dtype=int)

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))

    ax = axes[0, 0]
    ax.bar(yearly_korea.index, yearly_korea.values, color="#C62828", width=0.8)
    ax.set_xlabel("Year")
    ax.set_ylabel("Number of records")
    ax.set_title("Korea-related Records by Year", fontweight="bold")
    ax.grid(axis="y", alpha=0.3)

    ax = axes[0, 1]
    if not korea_species.empty:
        ax.barh(korea_species.index[::-1], korea_species.values[::-1], color="#1565C0")
        ax.set_xlabel("Number of records")
    ax.set_title("Top 10 Species (Korea-related)", fontweight="bold")
    ax.tick_params(axis="y", labelsize=8)

    ax = axes[1, 0]
    if not korea_hosts.empty:
        ax.barh(korea_hosts.index[::-1], korea_hosts.values[::-1], color="#2E7D32")
        ax.set_xlabel("Number of records")
    ax.set_title("Top 10 Hosts (Korea-related)", fontweight="bold")
    ax.tick_params(axis="y", labelsize=8)

    ax = axes[1, 1]
    if not korea_strata.empty:
        ax.bar(korea_strata.index, korea_strata.values, color="#6A1B9A")
        ax.set_xticks(range(len(korea_strata)))
        ax.set_xticklabels(korea_strata.index, rotation=30, ha="right", fontsize=8)
        ax.set_ylabel("Number of records")
    ax.set_title("Genome Strata (Korea-related)", fontweight="bold")
    ax.grid(axis="y", alpha=0.3)

    fig.suptitle("Geminiviridae: South Korea Profile", fontsize=14, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    png_path = ctx.path("20_fig08_korea_geminiviridae_profile_geminiviridae.png")
    pdf_path = ctx.path("20_fig08_korea_geminiviridae_profile_geminiviridae.pdf")
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    fig.savefig(pdf_path, bbox_inches="tight")
    plt.close(fig)
    logger.info("그림 저장 완료: %s / %s", png_path.name, pdf_path.name)


# ---------------------------------------------------------------------------
# Step 13 — tables 01-04 (13_tables_01_to_04_geminiviridae.py)
# [FIX] (1) The original's T2 asserted "ICTV species binomial" annotated_n =
# n_inc (100%) while stratify marks unmapped organisms keep_original_name —
# the same class of error as the Potyviridae manuscript's incorrect 100%
# claim. T2 now computes the species row from ictv_mapping_status:
# mapped_binomial + genus_only + keep_original_name = label present, and
# reports the mapped fraction separately.
# (2) All hardcoded fallback defaults (n_scr=32,635, n_inc=31,935,
# n_full=20,430, n_seg=8,652, n_out=89, host 27,942, sample-country 30,242,
# submitter 25,794, year 25,835, Korea 426/753, species 1,094, genera 15)
# are removed. Metrics are derived from the pipeline outputs; metrics that
# cannot be derived are reported as MISSING instead of invented.
# ---------------------------------------------------------------------------
def _tables_pipeline_metrics(ctx: Ctx, logger: logging.Logger) -> Dict[str, Any]:
    """Derive the table metrics from real pipeline outputs (or MISSING)."""
    metrics: Dict[str, Any] = {}
    counts_path = ctx.path("02_prisma_counts.csv")
    if counts_path.exists():
        counts = pd.read_csv(counts_path, dtype=str)
        counts_map = {str(r["stage"]): int(r["n_records"]) for _, r in counts.iterrows()}
        metrics["n_scr"] = counts_map.get("01_download_total")
        metrics["n_inc"] = counts_map.get("02_included")
    else:
        metrics["n_scr"] = metrics["n_inc"] = None

    strat_path = ctx.path("03_geminiviridae_stratified_records.tsv")
    if strat_path.exists():
        df = read_tsv(strat_path)
        metrics["n_inc"] = len(df) if metrics.get("n_inc") is None else metrics["n_inc"]
        metrics["n_full"] = int((df["genome_stratum"] == "Complete_genome_size_range_nt").sum())
        metrics["n_seg"] = int((df["genome_stratum"] == "Segmented_genome_candidate").sum())
        metrics["n_out"] = int((df["genome_stratum"] == "Long_outlier_over_3500_nt").sum())
        metrics["n_sat"] = int((df["genome_stratum"] == "Satellite_or_associated_DNA").sum())
        metrics["host_annotated"] = int(df["host_scientific"].astype(str).str.strip().ne("").sum())
        metrics["sample_country"] = int(df["sample_country"].astype(str).str.strip().ne("").sum())
        metrics["submitter_country"] = int(df["submitter_ref_country"].astype(str).str.strip().ne("").sum())
        metrics["year_annotated"] = int(df["year_analysis"].astype(str).str.strip().ne("").sum())
        metrics["korea_sample"] = int(df["sample_country"].apply(lambda v: is_korea(v)).sum())
        metrics["korea_submitter"] = int(df["submitter_ref_country"].apply(lambda v: is_korea(v)).sum())
        metrics["n_unique_species"] = int(df["ictv_species_binomial"].nunique())
        metrics["n_genera"] = int(df["genus_clean"].nunique())
        # Records with a genus label actually assigned (excludes Unassigned/Other).
        metrics["genus_annotated"] = int(
            df["genus_clean"].astype(str).str.strip().ne("").sum()
            - int((df["genus_clean"].astype(str).str.strip() == "Unassigned/Other").sum()))
        if "ictv_mapping_status" in df.columns:
            status = df["ictv_mapping_status"].value_counts()
            metrics["ictv_mapped_binomial"] = int(status.get("mapped_binomial", 0))
            metrics["ictv_genus_only"] = int(status.get("genus_only", 0))
            metrics["ictv_keep_original"] = int(status.get("keep_original_name", 0))
            metrics["ictv_missing"] = int(status.get("missing_organism", 0))
        else:
            metrics["ictv_mapped_binomial"] = metrics["ictv_genus_only"] = \
                metrics["ictv_keep_original"] = metrics["ictv_missing"] = None
    else:
        for k in ("n_full", "n_seg", "n_out", "n_sat", "host_annotated",
                  "sample_country", "submitter_country", "year_annotated",
                  "korea_sample", "korea_submitter", "n_unique_species", "n_genera",
                  "genus_annotated",
                  "ictv_mapped_binomial", "ictv_genus_only", "ictv_keep_original",
                  "ictv_missing"):
            metrics[k] = None

    fasta_path = ctx.path("05_complete_genomes.fasta")
    metrics["fasta_complete_count"] = None
    if fasta_path.exists():
        with fasta_path.open("r", encoding="utf-8") as f:
            metrics["fasta_complete_count"] = sum(1 for line in f if line.startswith(">"))
    return metrics


def _tables_cross_validate(ctx: Ctx, logger: logging.Logger) -> pd.DataFrame:
    """Cross-check stage outputs (from 13_tables.cross_validate_pipeline)."""
    checks: List[Dict[str, Any]] = []

    def _add(name: str, ok: bool, detail: str) -> None:
        checks.append({"check": name, "status": "OK" if ok else "CHECK",
                       "detail": str(detail)})

    counts_path = ctx.path("02_prisma_counts.csv")
    strat_path = ctx.path("03_geminiviridae_stratified_records.tsv")
    if counts_path.exists() and strat_path.exists():
        counts = pd.read_csv(counts_path, dtype=str)
        counts_map = {str(r["stage"]): int(r["n_records"]) for _, r in counts.iterrows()}
        n_inc_counts = counts_map.get("02_included")
        n_strat = len(read_tsv(strat_path))
        _add("included_vs_stratified", n_inc_counts == n_strat,
             f"02_included={n_inc_counts}, stratified_rows={n_strat}")
    else:
        _add("included_vs_stratified", False, "02 counts or stratified file missing")

    for fname, label in [
        ("04_trend_by_year.csv", "04 trends"),
        ("05_complete_genome_metadata.tsv", "05 complete metadata"),
        ("06_country_discrepancy_summary.json", "06 audit summary"),
        ("07_complete_top_genera.csv", "07 complete genera"),
        ("08_prisma_master_summary.json", "08 master summary"),
        ("14_fig05_sample_country_counts.csv", "14 fig05 sample counts"),
        ("16_fig06_species_host_flow.csv", "16 fig06 species-host flow"),
        ("20_fig08_korea_yearly_counts.csv", "20 fig08 korea yearly"),
    ]:
        p = ctx.path(fname)
        _add(f"{label}_exists", p.exists(), fname)

    return pd.DataFrame(checks)


def cmd_tables(ctx: Ctx, args) -> None:
    ctx.base_dir.mkdir(parents=True, exist_ok=True)
    logger = ctx.log("13_tables_01_to_04_geminiviridae.log", "13_tables_01_to_04_geminiviridae")
    m = _tables_pipeline_metrics(ctx, logger)

    def _v(key: str):
        return m.get(key)

    def _n(key: str) -> str:
        val = m.get(key)
        return f"{val:,}" if isinstance(val, (int, float)) else "MISSING"

    def _pct(num: Optional[float], den: Optional[float]) -> str:
        if num is None or den in (None, 0):
            return "MISSING"
        return f"{100 * num / den:.1f}%"

    n_scr, n_inc = _v("n_scr"), _v("n_inc")
    n_full, n_seg, n_out = _v("n_full"), _v("n_seg"), _v("n_out")

    # Table 1 — PRISMA flow.
    # NOTE: the original computed row 1 pct_of_included as n_scr/n_inc*100
    # (e.g. 32,635/31,935 = 102.2%) — a percentage over 100% by design. Kept
    # as-is with the denominator labelled, but the column is now computed from
    # real counts, not hardcoded values.
    t1 = pd.DataFrame([
        {"stage": "Identified (download)", "n": _n("n_scr"),
         "pct_of_included": _pct(n_scr, n_inc)},
        {"stage": "Included after screening", "n": _n("n_inc"),
         "pct_of_included": _pct(n_inc, n_inc)},
        {"stage": "Complete genome size range", "n": _n("n_full"),
         "pct_of_included": _pct(n_full, n_inc)},
        {"stage": "Segmented genome candidates", "n": _n("n_seg"),
         "pct_of_included": _pct(n_seg, n_inc)},
        {"stage": "Satellite / associated DNA", "n": _n("n_sat"),
         "pct_of_included": _pct(_v("n_sat"), n_inc)},
        {"stage": "Long outliers (>3,500 nt)", "n": _n("n_out"),
         "pct_of_included": _pct(n_out, n_inc)},
    ])

    # Table 2 — metadata completeness. The ICTV row is derived from
    # ictv_mapping_status, not asserted as 100% [FIX].
    mapped = _v("ictv_mapped_binomial")
    genus_only = _v("ictv_genus_only")
    kept = _v("ictv_keep_original")
    label_present = None
    if all(x is not None for x in (mapped, genus_only, kept)):
        label_present = mapped + genus_only + kept
    t2 = pd.DataFrame([
        {"field": "ICTV species binomial — label present (mapped + genus-only + original name kept)",
         "annotated_n": _n("n_inc") if label_present is None else f"{label_present:,}",
         "completeness_pct": _pct(label_present, n_inc)},
        {"field": "ICTV species binomial — mapped to dictionary entry only",
         "annotated_n": "MISSING" if mapped is None else f"{mapped:,}",
         "completeness_pct": _pct(mapped, n_inc)},
        {"field": "Genus", "annotated_n": _n("genus_annotated"),
         "completeness_pct": _pct(_v("genus_annotated"), n_inc)},
        {"field": "Host (scientific)", "annotated_n": _n("host_annotated"),
         "completeness_pct": _pct(_v("host_annotated"), n_inc)},
        {"field": "Sample country", "annotated_n": _n("sample_country"),
         "completeness_pct": _pct(_v("sample_country"), n_inc)},
        {"field": "Submitter/ref country", "annotated_n": _n("submitter_country"),
         "completeness_pct": _pct(_v("submitter_country"), n_inc)},
        {"field": "Analysis year", "annotated_n": _n("year_annotated"),
         "completeness_pct": _pct(_v("year_annotated"), n_inc)},
    ])

    # Table 3 — top countries / Korea profile.
    t3 = pd.DataFrame([
        {"metric": "Distinct genera", "value": _n("n_genera")},
        {"metric": "Distinct species labels (GenBank organism labels, NOT ICTV-ratified species count)",
         "value": _n("n_unique_species")},
        {"metric": "Korea — sample country records", "value": _n("korea_sample")},
        {"metric": "Korea — submitter/ref country records", "value": _n("korea_submitter")},
        {"metric": "Complete-genome FASTA records", "value": _n("fasta_complete_count")},
    ])

    # Table 4 — cross-validation.
    t4 = _tables_cross_validate(ctx, logger)

    out_xlsx = ctx.path("13_tables_01_to_04_geminiviridae.xlsx")
    with pd.ExcelWriter(out_xlsx, engine="openpyxl") as writer:
        t1.to_excel(writer, sheet_name="T1_PRISMA_flow", index=False)
        t2.to_excel(writer, sheet_name="T2_metadata_completeness", index=False)
        t3.to_excel(writer, sheet_name="T3_summary_metrics", index=False)
        t4.to_excel(writer, sheet_name="T4_cross_validation", index=False)

    md_parts = ["# Geminiviridae PRISMA Tables 01-04\n",
                "## Table 1 — PRISMA flow\n", df_to_markdown(t1), "",
                "## Table 2 — Metadata completeness\n", df_to_markdown(t2), "",
                "## Table 3 — Summary metrics\n", df_to_markdown(t3), "",
                "## Table 4 — Cross-validation\n", df_to_markdown(t4), ""]
    md_path = ctx.path("13_tables_01_to_04_geminiviridae.md")
    md_path.write_text("\n".join(md_parts), encoding="utf-8")

    logger.info("Tables written: %s / %s", out_xlsx.name, md_path.name)
    logger.info("Cross-validation:\n%s", t4.to_string(index=False))
    if t4["status"].eq("CHECK").any():
        logger.warning("일부 교차검증 항목이 CHECK 상태입니다 (위 표 참조).")


# ---------------------------------------------------------------------------
# NEW — check: numeric audit (scripts/audit_numbers.py), same pattern as prisma.py
# ---------------------------------------------------------------------------
def cmd_check(ctx: Ctx, args) -> None:
    audit_script = Path(__file__).resolve().parent / "scripts" / "audit_numbers.py"
    if not audit_script.exists():
        print(f"ERROR: audit script not found: {audit_script}", file=sys.stderr)
        raise SystemExit(1)
    summary_path = ctx.path(args.summary) if args.summary else ctx.path("results_summary.json")
    cmd = [sys.executable, str(audit_script), "--summary", str(summary_path)]
    if getattr(args, "matrix", None):
        cmd += ["--matrix", str(ctx.path(args.matrix))]
    if getattr(args, "metadata", None):
        cmd += ["--metadata", str(ctx.path(args.metadata))]
    print("Running:", " ".join(cmd))
    result = subprocess.run(cmd, check=False)
    # NOTE: no Geminiviridae step writes results_summary.json yet, so `check`
    # exits 1 with "summary not found" until a summary-writing step is added
    # (see notes §8). The exit code is passed through unchanged.
    raise SystemExit(result.returncode)


# ---------------------------------------------------------------------------
# run all (Path A chain; search/screen are the alternate literature path and
# are NOT included — their outputs feed nothing downstream)
# ---------------------------------------------------------------------------
ALL_STEPS = [
    ("download", cmd_download),
    ("filter", cmd_filter),
    ("stratify", cmd_stratify),
    ("trends", cmd_trends),
    ("extract", cmd_extract),
    ("audit", cmd_audit),
    ("complete", cmd_complete),
    ("summary", cmd_summary),
    ("fig01", cmd_fig01),
    ("fig02", cmd_fig02),
    ("fig03", cmd_fig03),
    ("fig04", cmd_fig04),
    ("fig05", cmd_fig05),
    ("fig06", cmd_fig06),
    ("fig07", cmd_fig07),
    ("fig08", cmd_fig08),
    ("tables", cmd_tables),
]


def cmd_all(ctx: Ctx, args) -> None:
    for name, fn in ALL_STEPS:
        print(f"\n=== [{name}] ===")
        fn(ctx, args)
    print("\nAll steps finished.")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="prisma_geminiviridae.py",
        description="PRISMA pipeline for Geminiviridae sequence records (consolidated).")
    p.add_argument("--base-dir", type=str, default=str(DEFAULT_BASE_DIR),
                   help="Working directory (default: %(default)s)")
    p.add_argument("--config", type=str, default=None,
                   help="YAML config (min_seq_length, typical_min_nt, typical_max_nt, "
                        "search_term, pubmed_query, nuccore_term, retrieval_date)")
    sub = p.add_subparsers(dest="command", required=True)

    def _add(name: str, help_text: str) -> argparse.ArgumentParser:
        sp = sub.add_parser(name, help=help_text)
        return sp

    sp = _add("fetch", "00: E-utilities PubMed + nuccore summaries -> CSV")
    sp.add_argument("--query", type=str, default=None, help="PubMed query")
    sp.add_argument("--nuccore-term", type=str, default=None, help="nuccore term")
    sp.add_argument("--retmax", type=int, default=200, help="max records per query (default 200)")
    sp.add_argument("--email", type=str, default=None, help="NCBI contact email")

    sp = _add("download", "01: Entrez nuccore download (GenBank) -> raw TSV/JSONL/FASTA")
    sp.add_argument("--term", type=str, default=None, help="nuccore search term")
    sp.add_argument("--retmax", type=int, default=5000, help="IDs per esearch page")
    sp.add_argument("--batch-size", type=int, default=200, help="IDs per efetch batch")
    sp.add_argument("--email", type=str, default=None, help="NCBI contact email (or NCBI_EMAIL)")

    sp = _add("search", "01 (variant): literature-export aggregation + dedup (Path B)")
    sp.add_argument("--inputs", nargs="*", default=None,
                    help="explicit input export files (default: scan base dir)")

    sp = _add("screen", "02 (variant): title/abstract screening of step1 records (Path B)")

    sp = _add("filter", "02: PRISMA screening of raw GenBank metadata (Path A)")

    _add("stratify", "03: genus / ICTV species / host / country unification, genome stratum")
    _add("trends", "04: yearly trends, top genera/species/hosts/countries")
    _add("extract", "05: complete / segmented / satellite FASTA extraction")
    _add("audit", "06: sample vs. submitter/ref country mismatch audit")
    _add("complete", "07: top-N summaries restricted to complete genomes")
    _add("summary", "08: PRISMA master summary + FASTA length statistics")
    _add("fig01", "09: PRISMA flow & sequence stratification")
    _add("fig02", "10: yearly trend & nt length distribution")
    _add("fig03", "11: metadata completeness & ICTV genus composition")
    _add("fig04", "12: segmented/satellite composition & >3,500 nt outliers")
    _add("tables", "13: PRISMA tables 1-4 + cross-validation (XLSX + Markdown)")
    _add("fig05", "14: world map: sample vs. submitter country")
    _add("fig06", "16: species -> host -> country flow & host richness")
    _add("fig07", "18: temporal host dynamics (top hosts, era comparison)")
    _add("fig08", "20: South Korea profile")

    sp = _add("check", "NEW: numeric audit via scripts/audit_numbers.py")
    sp.add_argument("--summary", type=str, default=None,
                    help="results_summary.json filename under base dir (default: results_summary.json)")
    sp.add_argument("--matrix", type=str, default=None, help="optional matrix CSV filename")
    sp.add_argument("--metadata", type=str, default=None, help="optional metadata TSV filename")

    _add("all", "Run the Path A chain: download -> filter -> stratify -> trends -> "
                "extract -> audit -> complete -> summary -> fig01-fig08 -> tables")
    return p


COMMANDS = {
    "fetch": cmd_fetch,
    "download": cmd_download,
    "search": cmd_search,
    "screen": cmd_screen,
    "filter": cmd_filter,
    "stratify": cmd_stratify,
    "trends": cmd_trends,
    "extract": cmd_extract,
    "audit": cmd_audit,
    "complete": cmd_complete,
    "summary": cmd_summary,
    "fig01": cmd_fig01,
    "fig02": cmd_fig02,
    "fig03": cmd_fig03,
    "fig04": cmd_fig04,
    "tables": cmd_tables,
    "fig05": cmd_fig05,
    "fig06": cmd_fig06,
    "fig07": cmd_fig07,
    "fig08": cmd_fig08,
    "check": cmd_check,
    "all": cmd_all,
}


def main(argv: Optional[List[str]] = None) -> None:
    parser = build_parser()
    args = parser.parse_args(argv)
    config = load_config(args.config)
    ctx = Ctx(Path(args.base_dir), config)
    fn = COMMANDS[args.command]
    fn(ctx, args)


if __name__ == "__main__":
    main()
