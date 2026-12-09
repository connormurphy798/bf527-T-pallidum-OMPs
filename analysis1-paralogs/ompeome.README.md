# ompeome.csv — provenance

The 26 proteins of the *T. pallidum* OMPeome as defined by Hawley et al. 2021
(J Bacteriol 203:e00082-21, doi 10.1128/JB.00082-21; PMID 33972353, PMCID PMC8407342).

## Columns

- `locus_tag` — TP locus tag (Nichols strain)
- `family` — `stand-alone`, `8-stranded beta-barrel`, `FadL-like`, `OMF`, or `Tpr`
- `subfamily` — Tprs only (I/II/III), per Table S6
- `name` — common name, blank where the paper gives none
- `name_source` — `paper` (stated in the paper), `inferred` (see below), blank

## Where each part came from

- Stand-alone proteins, and the 8-stranded / FadL-like / OMF member lists:
  main text Results sections 2-1 to 2-4, 2-8, and Table 1.
- Tpr locus tags and subfamily assignments: **Table S6** of the supplement
  (`JB00082-21-s0001.pdf`). These appear nowhere in the main text.

Most families are given no common names in the paper — only `TP0326`/BamA,
`TP0515`/LptD and `TP0897`/TprK are named there (`name_source=paper`).

The Tpr letter names were taken from the **GenBank annotation itself**
(`name_source=genbank`). They were first read from AE000520.1, where each CDS
carries a product such as `tpr protein C (tprC)`. CP004010.2 gives the same
letters, e.g. `Tpr protein C`. They are not from the Hawley paper and not from
recollection. NC_021490.2, the RefSeq record the sequences now come from (see
below), drops the letters for generic products such as `major outer sheath
N-terminal domain-containing protein`, and calls both TP0117 and TP0131
`pore-forming outer membrane protein TprC`. Its products should not be used as
names.
The 8-stranded, FadL-like and OMF members have no common name in any of these
sources, so `name` is blank for them. AE000520.1 calls them only
`predicted coding region TPxxxx`, and CP004010.2 calls them `hypothetical
protein` or `putative (outer) membrane protein`. NC_021490.2 calls all five
FadL-like proteins `UPF0164 family protein`.

## Two caveats carried over from the source

1. **TP0316 vs TP0317.** Table S6's NT-region and CVR matrices print `TP0317`
   in the subfamily I slot, which duplicates the `TP0317` already in subfamily
   II. The CT-region (MOSPC) matrix prints `TP0316` there instead. `TP0316` is
   correct, on three independent grounds: its MOSPC row/column is blank; the
   main text says TprF is C-terminally truncated in Nichols and so has no MOSPC
   domain to compare; and AE000520.1 annotates `TP_0316` as
   `tpr protein F (tprF), authentic frameshift` while `TP_0317` is `tprG`.
   CP004010.2 agrees: `TPANIC_0316` is a pseudogene noted as
   `Tpr protein F; frameshift`, and `TPANIC_0317` is `Tpr protein G`.

2. **TprA is absent.** The main text says TprA and TprF are both truncated in
   Nichols, but only TprF (TP0316) appears in Table S6. TprA has no row, so it
   is not in this file. The genome is usually described as carrying 12 *tpr*
   genes; Table S6 covers 11. Counts derived from this CSV should say which
   convention they follow.

Retrieval note: the supplement is not in the Europe PMC full-text XML. It is
inside the supplementary-files ZIP at
`https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8407342/supplementaryFiles`.
Downloading it from the SCC failed in December 2026 (TLS errors with the system
OpenSSL, then HTTP 500), so a copy was placed in this directory by hand as
`hawley_2021_supp.pdf`. It is the publisher's file and is not tracked in git.

## Getting the sequences

    conda env create -f ../environment.yml   # once
    conda activate bf527-tp-omps
    python3 fetch_sequences.py

`fetch_sequences.py` reads this CSV, selects **one family** from it, and pulls
those members from RefSeq **NC_021490.2** via NCBI E-utilities, writing into
`sequences/`:

- `<family>.faa`, `<family>.fna` — the family's proteins and CDS
- `manifest.csv` — lengths and products

The default family is `FadL-like`, the five proteins this project analyses
(TP0548, TP0856, TP0858, TP0859, TP0865), so a plain run writes
`FadL-like.faa` and `FadL-like.fna`. The CSV keeps the full 26-protein roster
as the record of where those five came from, and `--family` reaches the rest:

    python3 fetch_sequences.py --family Tpr
    python3 fetch_sequences.py --family "8-stranded beta-barrel"

Spaces in a family name become underscores in the filename. An unknown name
exits with the list of families the CSV holds.

Each defline carries the family:

    >TP0856 | FadL-like | UPF0164 family protein | NC_021490.2:TPANIC_RS04235

Families other than FadL-like may hold a pseudogene, which yields a nucleotide
record but no protein (TP0316; see below).

**`--family Tpr` currently fails** on NC_021490.2: RefSeq splits TprK
(TP0897) into three partial CDS fragments, none carrying the `TPANIC_0897`
tag, so the script exits with `not found in NC_021490.2: TP0897`. Under
CP004010.2 the same run gave 11 nucleotide records and 10 proteins.

The annotated genome is fetched once and cached as `sequences/NC_021490.2.gb`
(~2.4 MB), so reruns need no network. Delete that file to force a refetch. The
accession is pinned to version 2, so an NCBI update cannot change the
sequences without a deliberate edit to the script.

Two things it handles that a naive lookup gets wrong:

- **Locus tag spelling.** CP004010 writes `TPANIC_0856` (and AE000520 writes
  `TP_0856`), not the paper's `TP0856`. RefSeq goes further: it renames the
  gene `TPANIC_RS04235` and keeps `TPANIC_0856` only as `/old_locus_tag`. The
  script converts the paper's spelling to `TPANIC_xxxx` and matches it against
  both `locus_tag` and `old_locus_tag`. Matching either one alone silently
  returns nothing at all. `manifest.csv` and the deflines report the record's
  own tag.
- **Pseudogenes have no translation.** CP004010.2 gives them a gene feature
  and no CDS, and the script falls back to that feature's genomic span.
  NC_021490.2 gives them a `/pseudo` CDS with no translation. Either way the
  result is a nucleotide record and no protein. This does not arise for
  `FadL-like`, where
  all five are intact, but it does for `--family Tpr` (TP0316/TprF), where any
  downstream step assuming equal counts will be wrong.

Optional `--email` / `NCBI_EMAIL` and `--api-key` / `NCBI_API_KEY` are passed to
NCBI if set; neither is required at this request volume.

## Which genome record, and how it relates to Hawley's residue numbers

There are three annotated records of the Nichols genome:

- **AE000520.1**: the original 1998 genome (Fraser et al.).
- **CP004010.2**: the 2013 resequencing (Petrosova et al., PLoS ONE
  8:e74319, PMID 24058545), with locus tags `TPANIC_xxxx`.
- **NC_021490.2**: NCBI's RefSeq re-annotation of the CP004010.2 sequence,
  with locus tags `TPANIC_RSxxxxx` and the old tags kept as `/old_locus_tag`.

`fetch_sequences.py` used AE000520.1 until December 2026, then CP004010.2, and
now uses NC_021490.2.

**NC_021490.2 vs CP004010.2.** All five FadL-like proteins are identical in
the two records, so everything below about CP004010.2 and Fig. S8B holds for
NC_021490.2 as well. Across the 26-protein roster, RefSeq differs at three
loci:

| Protein | CP004010.2 | NC_021490.2 | Difference |
|---|---|---|---|
| TP0326 (BamA) | 853 aa | 837 aa | start codon 16 codons downstream; the rest is identical |
| TP1031 (TprL) | 514 aa | 609 aa | start codon 95 codons upstream; the rest is identical |
| TP0897 (TprK) | 506 aa | absent | split into three partial CDS with no `old_locus_tag` |

TP0316 is a pseudogene in both. The other 22 have identical translations.

**AE000520.1 vs CP004010.2.** TP0316 has no translation in either record. Of
the other 25
proteins, 20 have identical translations in the two records, and these five
differ:

| Protein | AE000520.1 | CP004010.2 | Difference |
|---|---|---|---|
| TP0126 | 291 aa | 223 aa | different start codon; CP004010.2 lacks the first 68 residues, the rest is identical |
| TP0856 | 325 aa | 394 aa | identical through residue 315; AE000520.1 then diverges and stops at 325, as a frameshift would |
| TP0859 | 232 aa | 494 aa | AE000520.1 is the first 232 residues of the CP004010.2 protein |
| TP0620 (TprI) | 609 aa | 609 aa | 1 substitution |
| TP0897 (TprK) | 505 aa | 506 aa | 16 substitutions and a 1-residue length difference (TprK is antigenically variable) |

**Hawley Fig. S8B (FadL-like ECL boundaries)** matches CP004010.2, not
AE000520.1. All five start codons are the same in both records, and the
figure's protein lengths and NPA/NAA motif positions agree with CP004010.2
except where noted:

| Protein | Fig. S8B length | CP004010.2 | Motif in figure | Motif in CP004010.2 |
|---|---|---|---|---|
| TP0548 | 434 | 434 | NPA at 91-93 | NPA at **99-101** (91-93 is DDA) |
| TP0856 | **393** | **394** | NPA at 76-78 | NPA at 76-78 |
| TP0858 | 408 | 408 | NPA at 88-90 | NPA at 88-90 |
| TP0859 | 494 | 494 | NAA at 139-141 | NAA at 139-141 |
| TP0865 | 479 | 479 | NAA at 137-139 | NAA at 137-139 |

Two caveats for anyone using these ECL boundaries:

- **TP0856 is one residue longer in CP004010.2 (394) than in the figure
  (393).** The motif position agrees, so the N-terminal numbering is the same
  and the difference is at or near the C-terminus, past ECL7 (370-384).
  AE000520.1 is much further off (325 aa) and has no ECL7 at all: everything
  after residue 315 is frameshifted sequence. TP0856 is one of the two FadL
  orthologs studied in Delgado et al. 2022, so its ECLs should be taken from
  CP004010.2.
- **TP0548's printed coordinates run about 8 residues low**, so they should
  not be used as-is. Two independent checks agree:

  1. Fig. S8B labels its NPA motif `91-93`, but residues 91-93 of the sequence
     are `DDA`; `NPA` is at 99-101. This needs no alignment, just a lookup.
  2. Aligning the five full-length proteins puts TP0548's printed ECL starts
     8-10 columns ahead of the other four, which agree with each other to
     within 0-3 columns at every loop from ECL2 to ECL7. Nine alignment
     strategies (MAFFT L-INS-i, G-INS-i, E-INS-i, FFT-NS-2, two gap-penalty
     settings, BLOSUM45, MUSCLE and Clustal Omega) all reproduce the same gap,
     so it is not an artifact of one alignment.

  The implied correction varies from +6 to +10 across the loops, so it is too
  variable to apply as a single constant.

  **`analysis1.ipynb` therefore drops TP0548 and reports the other four.**
  There is no usable coordinate for it: its printed numbers are wrong on the
  evidence above, and no constant offset repairs them. Its loops could be
  projected from an alignment of the other four — earlier versions of the
  analysis did exactly that, and the result lines up with conserved motifs
  that the printed coordinates cut across (ECL4 gains the `N..G` shared by
  all five), so the projection is probably close to right. It was dropped
  anyway, because a projected loop is a different kind of measurement from
  the other four: those are read straight from the publication, while that
  one would be inferred by us from an alignment, and the two should not sit
  in the same similarity matrix without comment. Four rows of one kind beat
  five rows of two kinds for a question this simple. Anyone wanting TP0548
  back should reinstate the projection and label it as derived.

  The remaining four are sliced at exactly the residue ranges Fig. S8B
  prints, with no alignment anywhere in the analysis. Widening them to a
  union of alignment columns across the family — which an earlier version
  also did — pulls in membrane-proximal barrel residues that are conserved
  because they are structural, not because they are exposed, and that
  inflates apparent similarity in the low-similarity pairs specifically.

  One thing this does not explain: the figure's TP0548 bar ends at 434, which
  matches the sequence length exactly, and a uniform 8-residue shift would
  overrun it. The figure's internal ticks and its end label are therefore not
  mutually consistent, and which one reflects the modelled construct is
  unknown. ECL1 is also an exception, showing no offset, but the other four
  scatter over 9 columns there, so ECL1's consensus is too soft to judge.

**Hawley Fig. S7B (8-stranded barrel ECL boundaries)** matches neither record.
The figure gives lengths of 228, 225, 189 and 220 for TP0126, TP0479, TP0698
and TP0733. CP004010.2 has 223, 224, 181 and 219, and AE000520.1 has 291, 224,
181 and 219. The figure marks an alternate start site for TP0479, so Hawley
probably chose start codons for these proteins that differ from both records.
Their ECL numbering cannot be transferred to these sequences without first
aligning against the figure's sequences (Fig. S7A).
