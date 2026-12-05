#!/usr/bin/env python3
"""Create a minimal Augur-friendly GenBank reference for MERS-CoV NC_019843.3.

The generated GenBank keeps only the full genome sequence, one source feature,
and simple CDS features with /gene tags for `augur translate`.

ORF1ab is split into simple frame-safe CDS features:
  - orf1a: 279..13433
  - orf1b: 13433..21514

By default, this script downloads the NC_019843.3/JX869059.2 sequence from
NCBI, falling back to DDBJ. You can also pass --input-fasta with a local FASTA.
"""

from __future__ import annotations

import argparse
import re
import sys
import urllib.request
from collections import Counter
from pathlib import Path
from typing import Iterable

EXPECTED_LENGTH = 30119

FASTA_URLS = [
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_019843.3&rettype=fasta&retmode=text",
    "https://getentry.ddbj.nig.ac.jp/getentry/na/JX869059?format=fasta",
]

# Coordinates are 1-based inclusive GenBank coordinates on NC_019843.3.
CDS_FEATURES = [
    ("orf1a", 279, 13433, "ORF1a polyprotein"),
    ("orf1b", 13433, 21514, "ORF1b frameshift region"),
    ("S", 21456, 25517, "spike glycoprotein"),
    ("ORF3", 25532, 25843, "NS3 protein"),
    ("ORF4a", 25852, 26181, "NS4A protein"),
    ("ORF4b", 26093, 26833, "NS4B protein"),
    ("ORF5", 26840, 27514, "NS5 protein"),
    ("E", 27590, 27838, "envelope protein"),
    ("M", 27853, 28512, "membrane glycoprotein"),
    ("N", 28566, 29807, "nucleocapsid phosphoprotein"),
    ("ORF8b", 28762, 29100, "ORF8b protein; internal ORF in N"),
]


def fetch_text(url: str) -> str:
    request = urllib.request.Request(
        url,
        headers={"User-Agent": "make-nc019843-augur-genbank/1.0"},
    )
    with urllib.request.urlopen(request, timeout=60) as response:
        return response.read().decode("utf-8")


def parse_fasta(text: str) -> str:
    sequence_lines = []
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith(">"):
            continue
        sequence_lines.append(line)
    seq = re.sub(r"[^A-Za-z]", "", "".join(sequence_lines)).lower()
    if not seq:
        raise ValueError("No sequence found in FASTA text")
    return seq


def read_sequence(input_fasta: Path | None) -> str:
    if input_fasta is not None:
        return parse_fasta(input_fasta.read_text())

    errors = []
    for url in FASTA_URLS:
        try:
            text = fetch_text(url)
            seq = parse_fasta(text)
            if len(seq) == EXPECTED_LENGTH:
                return seq
            errors.append(
                f"{url}: downloaded sequence length {len(seq)}, expected {EXPECTED_LENGTH}"
            )
        except (
            Exception
        ) as err:  # noqa: BLE001  (show all attempted retrieval failures)
            errors.append(f"{url}: {err}")

    raise RuntimeError(
        "Could not retrieve a valid sequence. Attempts:\n" + "\n".join(errors)
    )


def validate_sequence(seq: str) -> None:
    seq = seq.lower()
    if len(seq) != EXPECTED_LENGTH:
        raise ValueError(f"Expected {EXPECTED_LENGTH} nt, got {len(seq)} nt")
    # u is allowed here because a FASTA source may use it; `format_origin` converts it
    # to t, as GenBank RNA records conventionally use t in ORIGIN
    invalid = sorted(set(seq) - set("acgtnu"))
    if invalid:
        raise ValueError(f"Unexpected sequence characters: {''.join(invalid)}")


def feature_block() -> list[str]:
    lines = [
        "FEATURES             Location/Qualifiers",
        "     source          1..30119",
        '                     /organism="Middle East respiratory syndrome-related coronavirus"',
        '                     /mol_type="genomic RNA"',
        '                     /isolate="HCoV-EMC/2012"',
    ]
    for gene, start, end, product in CDS_FEATURES:
        length = end - start + 1
        if length % 3 != 0:
            raise ValueError(f"CDS {gene} length {length} is not divisible by 3")
        lines.extend(
            [
                f"     CDS             {start}..{end}",
                f'                     /gene="{gene}"',
                "                     /codon_start=1",
                "                     /transl_table=1",
                f'                     /product="{product}"',
            ]
        )
    return lines


def base_count_line(seq: str) -> str:
    counts = Counter(seq.lower().replace("u", "t"))
    return (
        f"BASE COUNT     {counts['a']:>5} a   {counts['c']:>5} c   "
        f"{counts['g']:>5} g   {counts['t']:>5} t"
    )


def format_origin(seq: str) -> Iterable[str]:
    yield "ORIGIN"
    seq = seq.lower().replace("u", "t")
    for i in range(0, len(seq), 60):
        chunk = seq[i : i + 60]
        groups = " ".join(chunk[j : j + 10] for j in range(0, len(chunk), 10))
        yield f"{i + 1:>9} {groups}"
    yield "//"


def make_genbank(seq: str) -> str:
    seq = seq.lower().replace("u", "t")
    validate_sequence(seq)
    lines = [
        "LOCUS       NC_019843              30119 bp    RNA     linear   VRL 23-JUL-2014",
        "DEFINITION  Middle East respiratory syndrome-related coronavirus isolate HCoV-EMC/2012, complete genome; minimal CDS annotations for augur translate.",
        "ACCESSION   NC_019843",
        "VERSION     NC_019843.3",
        "KEYWORDS    RefSeq.",
        "SOURCE      Middle East respiratory syndrome-related coronavirus",
        "  ORGANISM  Middle East respiratory syndrome-related coronavirus",
        "            Viruses; Riboviria; Orthornavirae; Pisuviricota; Pisoniviricetes;",
        "            Nidovirales; Cornidovirineae; Coronaviridae; Orthocoronavirinae;",
        "            Betacoronavirus; Merbecovirus.",
        "COMMENT     Minimal reference generated for Augur translate. The original frameshifted",
        "            ORF1ab CDS join(279..13433,13433..21514) is represented as two",
        "            simple CDS features, orf1a and orf1b, to avoid compound-location",
        "            or ribosomal-slippage parsing issues.",
        *feature_block(),
        base_count_line(seq),
        *format_origin(seq),
        "",
    ]
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Generate a minimal Augur-friendly GenBank for NC_019843.3."
    )
    parser.add_argument(
        "--input-fasta",
        type=Path,
        help="Optional local FASTA for NC_019843.3/JX869059.2. If omitted, fetch from NCBI/DDBJ.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("NC_019843_augur_minimal.gb"),
        help="Output GenBank file path [default: NC_019843_augur_minimal.gb]",
    )
    args = parser.parse_args()

    seq = read_sequence(args.input_fasta)
    gb = make_genbank(seq)
    args.output.write_text(gb)

    print(f"Wrote {args.output} ({len(seq)} nt).")
    print(
        "Recommended --genes: "
        + " ".join(gene for gene, _start, _end, _product in CDS_FEATURES)
    )
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as err:  # noqa: BLE001  (simple command-line diagnostic)
        print(f"ERROR: {err}", file=sys.stderr)
        raise SystemExit(1)
