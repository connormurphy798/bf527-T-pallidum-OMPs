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

The Tpr letter names were taken from the **AE000520 annotation itself**
(`name_source=genbank`), where each CDS carries a product such as
`tpr protein C (tprC)`. They are not from the Hawley paper and not from
recollection. The 8-stranded, FadL-like and OMF members have no common name in
either source, so `name` is blank for them — GenBank calls them only
`predicted coding region TPxxxx`.

## Two caveats carried over from the source

1. **TP0316 vs TP0317.** Table S6's NT-region and CVR matrices print `TP0317`
   in the subfamily I slot, which duplicates the `TP0317` already in subfamily
   II. The CT-region (MOSPC) matrix prints `TP0316` there instead. `TP0316` is
   correct, on three independent grounds: its MOSPC row/column is blank; the
   main text says TprF is C-terminally truncated in Nichols and so has no MOSPC
   domain to compare; and AE000520 annotates `TP_0316` as
   `tpr protein F (tprF), authentic frameshift` while `TP_0317` is `tprG`.

2. **TprA is absent.** The main text says TprA and TprF are both truncated in
   Nichols, but only TprF (TP0316) appears in Table S6. TprA has no row, so it
   is not in this file. The genome is usually described as carrying 12 *tpr*
   genes; Table S6 covers 11. Counts derived from this CSV should say which
   convention they follow.

Retrieval note: the supplement is not in the Europe PMC full-text XML. It is
inside the supplementary-files ZIP at
`https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8407342/supplementaryFiles`.

## Getting the sequences

    conda env create -f ../environment.yml   # once
    conda activate bf527-tp-omps
    python3 fetch_sequences.py

`fetch_sequences.py` reads this CSV and pulls every member from GenBank
AE000520 via NCBI E-utilities, writing everything into `sequences/`:

- `ompeome.faa`, `ompeome.fna` — all members
- `manifest.csv` — lengths and products
- `<family>.faa`, `<family>.fna` — one pair per family in the CSV, with spaces
  in the family name replaced by underscores: `stand-alone`,
  `8-stranded_beta-barrel`, `FadL-like`, `OMF`, `Tpr`

Each defline carries the family:

    >TP0117 TprC | Tpr | tpr protein C (tprC) | AE000520:TP_0117

`Tpr.fna` has 11 records but `Tpr.faa` only 10 (TP0316 is a pseudogene; see below).

The annotated genome is fetched once and cached as `sequences/AE000520.gb` (~2.4 MB), so
reruns need no network. Delete that file to force a refetch.

Two things it handles that a naive lookup gets wrong:

- **Locus tag spelling.** AE000520 writes `TP_0326`, not the paper's `TP0326`.
  A direct match on the paper's spelling silently returns nothing for all 26.
- **TP0316 has no CDS.** It is a pseudogene, so it is absent from the genome's
  translated CDS set. The script falls back to the gene feature's genomic span,
  so you get 26 nucleotide records but only **25 proteins**. Any downstream step
  that assumes 26 of each will be wrong.

Optional `--email` / `NCBI_EMAIL` and `--api-key` / `NCBI_API_KEY` are passed to
NCBI if set; neither is required at this request volume.
