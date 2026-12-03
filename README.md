# MLSI-netID

**Multi-Locus Sequence Identity Network Identification** — a biological identification system that assigns a query individual to a reference group (*clique group*) using a group-specific identity threshold derived from multiple loci.

This repository contains the program (`MLSI-netID.py`) and the datasets used to evaluate it on five fungal groups.

---

## Overview

Identification by BLAST or by a single, uniform identity threshold (e.g., 97% or 99%) often fails for fungi: intraspecific and interspecific identities overlap, and different loci can point to different species. MLSI-netID addresses this as follows:

1. Each locus (reference + query sequences) is aligned separately with MAFFT.
2. Pairwise sequence identity is calculated for every pair of sequences at every locus.
3. Identities are averaged across loci to give the **multi-locus sequence identity (MLSI)** of each pair.
4. For each clique group (e.g., a species), the lowest MLSI between two of its reference members is taken as that group's threshold (**LAC**).
5. The query's highest MLSI to any reference sequence (**HAQ**) is compared with the LAC of that reference's group.

Because each group has its own threshold, a query can be judged against the actual internal variation of the group it most resembles. A query that does not meet the threshold of any group is flagged as a possible new lineage, or as a lineage poorly represented in the reference data.

## Requirements

- Python 3.8 or later
- [NumPy](https://numpy.org/)
- [MAFFT](https://mafft.cbrc.jp/alignment/software/) v7.310 or later, available on your `PATH` (or given with `--mafft-bin`)

No other Python packages are needed (Biopython is **not** required).

## Installation

```bash
git clone https://github.com/nozao802-max/MLSI-netID.git
cd MLSI-netID
pip install numpy
mafft --version   # check that MAFFT is installed
```

## Input files

MLSI-netID needs three kinds of input. **Sequence IDs must be written identically in the tag file and in every FASTA file.** If a strain has a different ID in different loci (e.g., an extra genus prefix or a different strain-number format), it will be dropped from its group, and the group threshold will be wrong. The program prints a warning when it finds such mismatches (`data_consistency_warnings.txt`).

### 1. Tag file (`tag.txt`)

One reference sequence per line, in the form `sequence_ID,group_name`:

```
abbreviata_GNUFP284,abbreviata+portugalica
abbreviata_GNUFP285,abbreviata+portugalica
adusta_ICPM_6088,adusta
adusta_MFLUCC_10-146,adusta
```

- Every reference sequence must appear in the tag file.
- Query sequences must **not** appear in the tag file. Any sequence absent from the tag file is treated as a query.
- Species that cannot be separated by MLSI can be merged into one clique group by giving them the same group name (e.g., `abbreviata+portugalica`).

### 2. Reference FASTA files (one per locus)

Standard FASTA files containing the reference sequences of one locus, for example `refITS.fasta`, `refTEF.fasta`, and `refTUB.fasta`. Sequences may be unaligned; upper or lower case is accepted.

### 3. Query FASTA files (one per locus)

FASTA files containing the query sequence(s) of the same locus, for example `queryITS.fasta`, `queryTEF.fasta`, and `queryTUB.fasta`. A file may contain more than one query.

## Usage

```bash
python MLSI-netID.py
```

The paths of the input files are asked for interactively, because the reference set differs for each taxonomic group. Example run for query TAP18N011 (*Pestalotiopsis*):

```
=== Interactive mode (the reference files can differ for each taxonomic group) ===
Enter the path of the tag file [tag.txt]: datasets/Pestalotiopsis/reference/tag.txt
Enter the number of loci (datasets) to analyze: 3

-- Locus 1/3 --
  Locus name (e.g. ITS, TEF, TUB): ITS
  Path of the REFERENCE FASTA file: datasets/Pestalotiopsis/reference/refITS.fasta
  Path of the QUERY FASTA file: datasets/Pestalotiopsis/queries/TAP18N011/queryITS.fasta

-- Locus 2/3 --
  Locus name (e.g. ITS, TEF, TUB): TEF
  Path of the REFERENCE FASTA file: datasets/Pestalotiopsis/reference/refTEF.fasta
  Path of the QUERY FASTA file: datasets/Pestalotiopsis/queries/TAP18N011/queryTEF.fasta

-- Locus 3/3 --
  Locus name (e.g. ITS, TEF, TUB): TUB
  Path of the REFERENCE FASTA file: datasets/Pestalotiopsis/reference/refTUB.fasta
  Path of the QUERY FASTA file: datasets/Pestalotiopsis/queries/TAP18N011/queryTUB.fasta
```

The locus name you type is used in the output file names (e.g., `identity_TEF.csv`, `aligned_TEF.fasta`).

### Options

| Option | Default | Description |
|---|---|---|
| `--mafft-bin PATH` | `mafft` | Path to the MAFFT executable |
| `--top-n N` | `3` | Number of best-matching references reported for each query |
| `--network-threshold X` | `96.66` | Initial identity cut-off (%) shown in the HTML network graph (can be changed in the browser) |
| `--keep-alignments` | off | Also keep the combined, unaligned input FASTA of each locus |

## How a query is classified

Let **HAQ** be the highest MLSI between the query and any reference sequence, and **LAC** the lowest MLSI between two reference members of that reference's group.

| Condition | Result |
|---|---|
| HAQ = 100% | Assigned to the group of the identical reference |
| The best-matching group has only one reference sequence (LAC undefined) | Unassigned (singleton reference); confirm by phylogenetic analysis |
| HAQ ≥ LAC | Assigned to the group of the best-matching reference |
| HAQ < LAC | Not assigned to any group (possible new lineage); confirm by phylogenetic analysis |

LAC is calculated only from reference–reference pairs, so a query can never change the threshold it is judged against.

### Identity calculation

- Pairwise identity at each locus = matching sites / sites where neither sequence has a gap × 100.
- MLSI of a pair = mean identity over the loci in which both sequences are present.
- All identity values are rounded half-up to four decimal places. The rounded values are used for every comparison, so the numbers in the output are exactly the numbers that were compared.

## Output

Each run creates a new folder, `results_YYYYMMDD_HHMMSS/`, so earlier results are never overwritten.

| File | Contents |
|---|---|
| `classification.txt` | Human-readable result: LAC pair and value of every group, and the result for each query |
| `classification.json` | The same result in machine-readable form |
| `identity_average.csv` | MLSI (mean identity across loci) for every pair of sequences |
| `identity_<LOCUS>.csv` | Pairwise identity at each locus |
| `network_report.html` | Self-contained interactive network graph; open it in any web browser |
| `alignments/aligned_<LOCUS>.fasta` | MAFFT alignment of each locus |
| `alignments/concatenated_alignment.fasta` | All loci joined end to end (missing loci filled with gaps), ready for phylogenetic analysis |
| `alignments/concatenated_partitions.txt` | Locus boundaries in the concatenated alignment (RAxML / IQ-TREE partition format) |
| `data_consistency_warnings.txt` | Created only if sequence IDs in the tag file and FASTA files do not match |

## Example datasets

The `datasets/` folder contains the five reference datasets and the 20 query strains (four per dataset) used to evaluate MLSI-netID, together with the output of each run.

```
MLSI-netID/
├── MLSI-netID.py
├── README.md
├── LICENSE
├── phylogeny/              trimmed alignments used for the ML analyses
└── datasets/
    ├── Colletotrichum/
    ├── Fusarium/
    ├── Nigrospora/
    ├── Penicillium/
    └── Pestalotiopsis/
```

Each dataset folder has the same layout:

```
datasets/<Dataset>/
├── reference/
│   ├── tag.txt
│   └── ref<LOCUS>.fasta        one file per locus
├── queries/
│   └── <Strain>/
│       └── query<LOCUS>.fasta  one file per locus
└── results/
    └── <Strain>/               output of MLSI-netID for that query
```

| Folder | Dataset | Loci (file names) | Reference strains | Query folders |
|---|---|---|---|---|
| `Colletotrichum` | *Colletotrichum acutatum* species complex | ITS, GAPDH, CHS, HIS, ACT, TUB | 136 strains, 32 species | `IMI360386`, `IMI324996`, `CBS_109221`, `TAP19T014` |
| `Fusarium` | *Fusarium oxysporum* species complex | CMD, RPB2, TEF, TUB | 51 strains, 20 species | `PH22_769`, `PH22-827`, `PH22-981`, `PH22-1012` |
| `Nigrospora` | *Nigrospora* | ITS, TEF, TUB | 58 strains, 29 species | `TAP24N003`, `TAP24N081`, `TAP24N107`, `TAP24N249` |
| `Penicillium` | *Penicillium* section *Exilicaulis* | CAM, RPB2, TUB | 96 strains, 51 species (52 clique groups) | `CBS135118`, `CN180I6`, `CV0943`, `DAOMC226439` |
| `Pestalotiopsis` | *Pestalotiopsis* | ITS, TEF, TUB | 150 strains, 79 species (79 clique groups) | `LB61-2`, `PbA`, `TAP18N010`, `TAP18N011` |

For *Colletotrichum*, CHS and HIS denote the chitin synthase 1 (CHS-1) and histone H3 (HIS3) genes.

### Reproducing a result

1. Run `python MLSI-netID.py` from the top folder of this repository.
2. When prompted, give `datasets/<Dataset>/reference/tag.txt`, the number of loci, and, for each locus, its name (as in the table above), `reference/ref<LOCUS>.fasta`, and `queries/<Strain>/query<LOCUS>.fasta`.
3. Compare the new `results_YYYYMMDD_HHMMSS/` folder with `datasets/<Dataset>/results/<Strain>/`. The identity values and the classification should be the same. (Results can differ slightly if a different MAFFT version produces a different alignment.)

## Phylogenetic alignments

The `phylogeny/` folder contains the trimmed, concatenated multi-locus alignments used for the maximum likelihood analyses that were compared with the MLSI-netID results. Each file includes the reference strains, the outgroup, and the four query strains of its dataset.

| File | Loci | Sequences | Aligned length (bp) |
|---|---|---|---|
| `phylogeny/Colletotrichum/concatenated_alignment.fasta` | ITS, GAPDH, CHS-1, HIS3, ACT, TUB | 141 | 2,240 |
| `phylogeny/Fusarium/concatenated_alignment.fasta` | CMD, RPB2, TEF, TUB | 56 | 2,355 |
| `phylogeny/Nigrospora/concatenated_alignment.fasta` | ITS, TEF, TUB | 64 | 1,148 |
| `phylogeny/Penicillium/concatenated_alignment.fasta` | CAM, RPB2, TUB | 101 | 1,084 |
| `phylogeny/Pestalotiopsis/concatenated_alignment.fasta` | ITS, TEF, TUB | 156 | 1,176 |

These alignments differ from the MAFFT alignments in `datasets/<Dataset>/results/`, which are produced by MLSI-netID itself and are not trimmed. Asterisks (*) after strain names indicate ex-type strains.

## License

This software is released under the MIT License. See [LICENSE](LICENSE) for details.

## Contact

Shunsuke Nozawa and Kyoko Watanabe (School of Agriculture, Tamagawa University). Questions and bug reports are welcome via [GitHub Issues](https://github.com/nozao802-max/MLSI-netID/issues).
