#!/usr/bin/env python3
"""Pull protein and CDS sequences for one OMP family from RefSeq NC_021490.2.

NC_021490.2 is NCBI's RefSeq annotation of CP004010.2, the resequenced
T. pallidum Nichols genome (Petrosova et al. 2013, PLoS ONE 8:e74319). The
resequence is used instead of the original 1998 record AE000520.1, whose
TP0856 and TP0859 are truncated relative to it (325 vs 394 aa and 232 vs
494 aa). All five FadL-like proteins are identical in NC_021490.2 and
CP004010.2, and both match the residue numbering of the Hawley et al. 2021
FadL-like figure (Fig. S8B). See ompeome.README.md for the differences between
the records, including the Tpr and BamA proteins that RefSeq annotates
differently.

Reads ompeome.csv, the full 26-protein OMPeome roster (see
ompeome.README.md), and selects one family from it: FadL-like by default, the
five proteins this project analyses. Fetches the annotated genome once from
NCBI E-utilities and writes <family>.faa, <family>.fna and manifest.csv.
Spaces in the family name become underscores, so --family "8-stranded
beta-barrel" writes 8-stranded_beta-barrel.faa. Everything it writes, including
the cached GenBank record, goes into sequences/ next to this script (override
with --outdir and --cache). Deflines are rewritten to the paper's locus-tag
style and carry the family.

Requires biopython (see ../environment.yml):

    conda env create -f ../environment.yml
    conda activate bf527-tp-omps
    python3 fetch_sequences.py

Two things this handles that a naive lookup gets wrong:

  * The paper writes TP0856, CP004010 spells it TPANIC_0856, and RefSeq
    renames it TPANIC_RS04235, keeping TPANIC_0856 only as /old_locus_tag.
    Features are therefore matched on old_locus_tag as well as locus_tag.
    Matching either spelling alone returns nothing, silently.
  * A pseudogene has no translation, giving a nucleotide record but no
    protein. CP004010.2 gives it a gene feature only, and RefSeq gives it a
    /pseudo CDS. No FadL-like protein is one, but TP0316 (tprF) is.
"""

import argparse
import csv
import os
import re
import sys

from Bio import Entrez, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# Pinned to a version so a future NCBI update cannot silently change sequences.
ACCESSION = "NC_021490.2"
LOCUS_PREFIX = "TPANIC_"
FAMILY = "FadL-like"
HERE = os.path.dirname(os.path.abspath(__file__))


def load_genome(cache, email, api_key):
    """Fetch the annotated genome once and cache it, so reruns are offline."""
    if not os.path.exists(cache):
        Entrez.tool = "ompeome-extract"
        if email:
            Entrez.email = email
        if api_key:
            Entrez.api_key = api_key
        print(f"fetching {ACCESSION} from NCBI ...", file=sys.stderr)
        try:
            with Entrez.efetch(db="nuccore", id=ACCESSION,
                               rettype="gbwithparts", retmode="text") as handle:
                data = handle.read()
        except Exception as exc:  # noqa: BLE001 - surface whatever NCBI did
            sys.exit(f"could not fetch {ACCESSION}: {exc}")
        os.makedirs(os.path.dirname(os.path.abspath(cache)), exist_ok=True)
        with open(cache, "w") as fh:
            fh.write(data)
    else:
        print(f"using cached {os.path.basename(cache)}", file=sys.stderr)
    record = SeqIO.read(cache, "genbank")
    if record.id != ACCESSION:
        sys.exit(f"{cache} holds {record.id}, expected {ACCESSION}; "
                 f"delete it to refetch")
    return record


def index_features(record):
    """{tag: feature}, preferring CDS and falling back to gene.

    Each feature is filed under its locus_tag and also under every
    old_locus_tag. RefSeq records such as NC_021490.2 rename the genes
    (TPANIC_0856 -> TPANIC_RS04235) and keep the original name only as
    /old_locus_tag, so a lookup by locus_tag alone finds nothing.

    The gene fallback is what lets a pseudogene annotated with no CDS, such as
    TPANIC_0316 in CP004010.2, still yield a nucleotide sequence.
    """
    by_tag = {}
    for feat in record.features:
        if feat.type not in ("CDS", "gene"):
            continue
        q = feat.qualifiers
        for tag in q.get("locus_tag", []) + q.get("old_locus_tag", []):
            if feat.type == "CDS" or tag not in by_tag:
                by_tag[tag] = feat
    return by_tag


def family_filename(family):
    """Filesystem-safe stem for a family: '8-stranded beta-barrel' ->
    '8-stranded_beta-barrel'."""
    stem = re.sub(r"[^A-Za-z0-9._-]+", "_", family.strip()).strip("_")
    return stem or "unclassified"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--csv", default=os.path.join(HERE, "ompeome.csv"))
    ap.add_argument("--family", default=FAMILY,
                    help=f"which family in the CSV to fetch (default: {FAMILY})")
    ap.add_argument("--outdir", default=os.path.join(HERE, "sequences"),
                    help="where all outputs go (default: sequences/ next to "
                         "this script)")
    ap.add_argument("--cache", default=None,
                    help=f"local copy of the GenBank record "
                         f"(default: OUTDIR/{ACCESSION}.gb)")
    ap.add_argument("--email", default=os.environ.get("NCBI_EMAIL", ""),
                    help="optional contact address sent to NCBI; or set NCBI_EMAIL")
    ap.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"))
    args = ap.parse_args()
    if args.cache is None:
        args.cache = os.path.join(args.outdir, f"{ACCESSION}.gb")

    with open(args.csv, newline="") as fh:
        roster = list(csv.DictReader(fh))
    if not roster:
        sys.exit(f"no rows in {args.csv}")
    rows = [r for r in roster if r.get("family") == args.family]
    if not rows:
        families = sorted({r.get("family", "") for r in roster})
        sys.exit(f"no rows with family {args.family!r} in {args.csv}; "
                 f"the CSV has: {', '.join(families)}")
    stem = family_filename(args.family)
    print(f"{len(rows)} {args.family} proteins requested from "
          f"{os.path.basename(args.csv)} (of {len(roster)} in the roster)",
          file=sys.stderr)

    record = load_genome(args.cache, args.email, args.api_key)
    by_tag = index_features(record)

    proteins, nucleotides, manifest, missing = [], [], [], []
    for row in rows:
        paper_tag = row["locus_tag"]
        gb_tag = (LOCUS_PREFIX + paper_tag[2:] if paper_tag.startswith("TP")
                  else paper_tag)
        feat = by_tag.get(gb_tag)
        if feat is None:
            missing.append(paper_tag)
            continue
        # gb_tag may have matched an /old_locus_tag; the deflines and manifest
        # report the tag the record itself uses (TPANIC_RS04235 in RefSeq).
        gb_tag = feat.qualifiers["locus_tag"][0]

        name = row.get("name") or ""
        family = row.get("family") or "unclassified"
        product = feat.qualifiers.get("product", [None])[0]
        if product is None:
            # A pseudogene with only a gene feature carries its description in
            # /note (TP0316 in CP004010.2: "Tpr protein F; frameshift").
            note = feat.qualifiers.get("note", ["no CDS annotated"])[0]
            product = f"pseudogene: {note}"
        elif "pseudo" in feat.qualifiers:
            # RefSeq instead gives it a /pseudo CDS with a product but no
            # translation.
            product = f"pseudogene: {product}"
        # The leading "|" keeps the field layout identical whether or not the
        # protein has a common name, so family is always field 1 of the
        # defline. Without it, an unnamed entry shifts family into field 0.
        label = f"{paper_tag}{' ' + name if name else ''}"
        desc = f"| {family} | {product} | {ACCESSION}:{gb_tag}"

        # extract() applies strand and compound locations for us.
        nt = SeqRecord(feat.extract(record.seq), id=label, description=desc)
        nucleotides.append(nt)
        aa = None
        if "translation" in feat.qualifiers:
            aa = SeqRecord(Seq(feat.qualifiers["translation"][0]),
                           id=label, description=desc)
            proteins.append(aa)

        manifest.append({
            "locus_tag": paper_tag,
            "genbank_locus_tag": gb_tag,
            "family": family,
            "subfamily": row.get("subfamily", ""),
            "name": name,
            "product": product,
            "protein_len": len(aa) if aa else "",
            "cds_nt_len": len(nt),
            "has_protein": "yes" if aa else "no",
            "pseudogene": "no" if aa else "yes",
        })

    if missing:
        sys.exit(f"ERROR: not found in {ACCESSION}: {', '.join(missing)}")

    os.makedirs(args.outdir, exist_ok=True)
    SeqIO.write(proteins, os.path.join(args.outdir, f"{stem}.faa"), "fasta")
    SeqIO.write(nucleotides, os.path.join(args.outdir, f"{stem}.fna"), "fasta")

    with open(os.path.join(args.outdir, "manifest.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(manifest[0].keys()))
        w.writeheader()
        w.writerows(manifest)

    print(f"wrote {stem}.fna ({len(nucleotides)} records), "
          f"{stem}.faa ({len(proteins)}) and manifest.csv", file=sys.stderr)
    for m in manifest:
        if m["pseudogene"] == "yes":
            print(f"NOTE: {m['locus_tag']} is a pseudogene, nucleotide only",
                  file=sys.stderr)


if __name__ == "__main__":
    main()
