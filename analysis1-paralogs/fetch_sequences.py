#!/usr/bin/env python3
"""Pull protein and CDS nucleotide sequences for the OMPeome from GenBank AE000520.

Reads ompeome.csv, fetches the annotated T. pallidum Nichols genome once from
NCBI E-utilities, and writes ompeome.faa, ompeome.fna and manifest.csv.
Deflines are rewritten to the paper's locus-tag style and carry the family, so
per-family files are not needed: split on the defline if you want them.

Requires biopython (see ../environment.yml):

    conda env create -f ../environment.yml
    conda activate bf527-tp-omps
    python3 fetch_sequences.py

Two things this handles that a naive lookup gets wrong:

  * AE000520 spells locus tags with an underscore (TP_0326), while the paper
    writes TP0326. Matching the paper's spelling directly returns nothing,
    silently, for all 26 proteins.
  * TP0316 (tprF) is a pseudogene with an authentic frameshift. It has a gene
    feature but no CDS and no translation, so you get 26 nucleotide records but
    only 25 proteins.
"""

import argparse
import csv
import os
import sys
from collections import Counter

from Bio import Entrez, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

ACCESSION = "AE000520"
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
        with open(cache, "w") as fh:
            fh.write(data)
    else:
        print(f"using cached {os.path.basename(cache)}", file=sys.stderr)
    return SeqIO.read(cache, "genbank")


def index_features(record):
    """{locus_tag: feature}, preferring CDS and falling back to gene.

    The gene fallback is what lets pseudogenes such as TP_0316 still yield a
    nucleotide sequence.
    """
    by_tag = {}
    for feat in record.features:
        if feat.type not in ("CDS", "gene"):
            continue
        tag = feat.qualifiers.get("locus_tag", [None])[0]
        if tag and (feat.type == "CDS" or tag not in by_tag):
            by_tag[tag] = feat
    return by_tag


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--csv", default=os.path.join(HERE, "ompeome.csv"))
    ap.add_argument("--outdir", default=HERE)
    ap.add_argument("--cache", default=os.path.join(HERE, f"{ACCESSION}.gb"),
                    help="local copy of the GenBank record")
    ap.add_argument("--email", default=os.environ.get("NCBI_EMAIL", ""),
                    help="optional contact address sent to NCBI; or set NCBI_EMAIL")
    ap.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"))
    args = ap.parse_args()

    with open(args.csv, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        sys.exit(f"no rows in {args.csv}")
    print(f"{len(rows)} proteins requested from {os.path.basename(args.csv)}",
          file=sys.stderr)

    record = load_genome(args.cache, args.email, args.api_key)
    by_tag = index_features(record)

    proteins, nucleotides, manifest, missing = [], [], [], []
    for row in rows:
        paper_tag = row["locus_tag"]
        gb_tag = "TP_" + paper_tag[2:] if paper_tag.startswith("TP") else paper_tag
        feat = by_tag.get(gb_tag)
        if feat is None:
            missing.append(paper_tag)
            continue

        name = row.get("name") or ""
        family = row.get("family") or "unclassified"
        product = feat.qualifiers.get("product", ["pseudogene; no CDS annotated"])[0]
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
    SeqIO.write(proteins, os.path.join(args.outdir, "ompeome.faa"), "fasta")
    SeqIO.write(nucleotides, os.path.join(args.outdir, "ompeome.fna"), "fasta")

    with open(os.path.join(args.outdir, "manifest.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(manifest[0].keys()))
        w.writeheader()
        w.writerows(manifest)

    print(f"wrote ompeome.fna ({len(nucleotides)} records), "
          f"ompeome.faa ({len(proteins)}) and manifest.csv", file=sys.stderr)
    for family, n in sorted(Counter(m["family"] for m in manifest).items()):
        print(f"  {n:3d}  {family}", file=sys.stderr)
    for m in manifest:
        if m["pseudogene"] == "yes":
            print(f"NOTE: {m['locus_tag']} is a pseudogene, nucleotide only",
                  file=sys.stderr)


if __name__ == "__main__":
    main()
