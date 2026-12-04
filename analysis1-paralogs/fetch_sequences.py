#!/usr/bin/env python3
"""Pull protein and CDS nucleotide sequences for the OMPeome from GenBank CP004010.2.

CP004010.2 is the resequenced T. pallidum Nichols genome (Petrosova et al.
2013, PLoS ONE 8:e74319). It is used instead of the original 1998 record
AE000520.1, whose TP0856 and TP0859 are truncated relative to the resequence
(325 vs 394 aa and 232 vs 494 aa). CP004010.2 also matches the residue
numbering of the Hawley et al. 2021 FadL-like figure (Fig. S8B). See
ompeome.README.md for the differences between the two records.

Reads ompeome.csv, fetches the annotated genome once from NCBI E-utilities,
and writes ompeome.faa, ompeome.fna and manifest.csv, plus one <family>.faa
and <family>.fna per family in the CSV (spaces in the family name become
underscores, e.g. 8-stranded_beta-barrel.faa). Everything it writes, including
the cached GenBank record, goes into sequences/ next to this script (override
with --outdir and --cache). Deflines are rewritten to the paper's locus-tag
style and carry the family.

Requires biopython (see ../environment.yml):

    conda env create -f ../environment.yml
    conda activate bf527-tp-omps
    python3 fetch_sequences.py

Two things this handles that a naive lookup gets wrong:

  * CP004010 spells locus tags TPANIC_0326, while the paper writes TP0326.
    Matching the paper's spelling directly returns nothing, silently, for all
    26 proteins.
  * TP0316 (tprF) is a pseudogene with a frameshift. It has a gene feature but
    no CDS and no translation, so you get 26 nucleotide records but only 25
    proteins.
"""

import argparse
import csv
import os
import re
import sys
from collections import defaultdict

from Bio import Entrez, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# Pinned to a version so a future NCBI update cannot silently change sequences.
ACCESSION = "CP004010.2"
LOCUS_PREFIX = "TPANIC_"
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
    """{locus_tag: feature}, preferring CDS and falling back to gene.

    The gene fallback is what lets pseudogenes such as TPANIC_0316 still yield a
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


def family_filename(family):
    """Filesystem-safe stem for a family: '8-stranded beta-barrel' ->
    '8-stranded_beta-barrel'."""
    stem = re.sub(r"[^A-Za-z0-9._-]+", "_", family.strip()).strip("_")
    return stem or "unclassified"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--csv", default=os.path.join(HERE, "ompeome.csv"))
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
        rows = list(csv.DictReader(fh))
    if not rows:
        sys.exit(f"no rows in {args.csv}")
    print(f"{len(rows)} proteins requested from {os.path.basename(args.csv)}",
          file=sys.stderr)

    record = load_genome(args.cache, args.email, args.api_key)
    by_tag = index_features(record)

    proteins, nucleotides, manifest, missing = [], [], [], []
    fam_proteins, fam_nucleotides = defaultdict(list), defaultdict(list)
    for row in rows:
        paper_tag = row["locus_tag"]
        gb_tag = (LOCUS_PREFIX + paper_tag[2:] if paper_tag.startswith("TP")
                  else paper_tag)
        feat = by_tag.get(gb_tag)
        if feat is None:
            missing.append(paper_tag)
            continue

        name = row.get("name") or ""
        family = row.get("family") or "unclassified"
        product = feat.qualifiers.get("product", [None])[0]
        if product is None:
            # Pseudogenes have only a gene feature, whose /note carries the
            # description (TP0316: "Tpr protein F; frameshift").
            note = feat.qualifiers.get("note", ["no CDS annotated"])[0]
            product = f"pseudogene: {note}"
        # The leading "|" keeps the field layout identical whether or not the
        # protein has a common name, so family is always field 1 of the
        # defline. Without it, an unnamed entry shifts family into field 0.
        label = f"{paper_tag}{' ' + name if name else ''}"
        desc = f"| {family} | {product} | {ACCESSION}:{gb_tag}"

        # extract() applies strand and compound locations for us.
        nt = SeqRecord(feat.extract(record.seq), id=label, description=desc)
        nucleotides.append(nt)
        fam_nucleotides[family].append(nt)
        aa = None
        if "translation" in feat.qualifiers:
            aa = SeqRecord(Seq(feat.qualifiers["translation"][0]),
                           id=label, description=desc)
            proteins.append(aa)
            fam_proteins[family].append(aa)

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

    # Per-family files. Every family gets an .fna; a family whose members are
    # all pseudogenes would get no .faa, but none in the current CSV is.
    stems = {}
    for family in fam_nucleotides:
        stem = family_filename(family)
        if stem in stems.values() or stem == "ompeome":
            sys.exit(f"ERROR: family {family!r} maps to a filename already "
                     f"in use ({stem})")
        stems[family] = stem
    for family, stem in stems.items():
        SeqIO.write(fam_nucleotides[family],
                    os.path.join(args.outdir, f"{stem}.fna"), "fasta")
        if fam_proteins[family]:
            SeqIO.write(fam_proteins[family],
                        os.path.join(args.outdir, f"{stem}.faa"), "fasta")

    print(f"wrote ompeome.fna ({len(nucleotides)} records), "
          f"ompeome.faa ({len(proteins)}) and manifest.csv", file=sys.stderr)
    print("per-family files (nt / aa records):", file=sys.stderr)
    for family, stem in sorted(stems.items()):
        print(f"  {len(fam_nucleotides[family]):3d} / "
              f"{len(fam_proteins[family]):3d}  {stem}.fna"
              f"{', ' + stem + '.faa' if fam_proteins[family] else ''}",
              file=sys.stderr)
    for m in manifest:
        if m["pseudogene"] == "yes":
            print(f"NOTE: {m['locus_tag']} is a pseudogene, nucleotide only",
                  file=sys.stderr)


if __name__ == "__main__":
    main()
