# Do ketosynthase and adenylation domains evolve like a tree?

Code, data and results for a phylogenetic and network analysis of ketosynthase (KS) and adenylation (A) domains from the curated biosynthetic gene clusters (BGCs) of MIBiG 4.0. *Devolped in the context of the course: Phylogenetic Analysis and Systematics, 2026/2027*. 

## Question

H1 (tree-likeness): is domain evolution adequately described by a bifurcating tree?
H2 (taxonomic congruence): do domains from the same genus or BGC class cluster together on the domain tree?

Tree-likeness is assessed with NeighborNet, the delta score (compared with alignments simulated on the ML tree) and the Phi test. Taxonomic congruence is assessed with a nearest-neighbour test with a permutation null. The results are described as "compatible with", not as proof of recombination or of vertical inheritance.

## Layout

```
notebooks/
  02b_extract_sequences.ipynb      KS and A domain sequences from the MIBiG 4.0 GenBank files, subsampling
  03_phylogeny_pipeline_v2.ipynb   MAFFT, trimAl, IQ-TREE, NJ, nearest-neighbour test, delta null, summary.json
  04_outgroup_selection.ipynb      FabF/KAS II outgroups for KS (UniProt), with a decision log
data/
  entries_index.tsv                MIBiG 4.0 entry index (organism, taxon identifier, BGC class); input of notebook 02b
  ks_a_sequences_all.csv           all 9,968 domain sequences (5,406 KS, 4,562 A) with metadata
  KS_subsample.fasta, A_subsample.fasta, *_subsample_map.csv    the 200-sequence subsamples and their metadata
  A_decisions.csv, A_domains_checked.xlsx, A_sets.json          classification of 36 A domains (keep / flag / exclude),
                                                                 with the reasons, and the resulting datasets
  uniprot_fabF_candidates.tsv, uniprot_fabF_actino.tsv          UniProt tables the KS outgroups were drawn from
  KS_outgroups_*.fasta, KS_outgroups_table.csv, KS_outgroups_decision_log.json    outgroups and how they were chosen
results/
  phylo_<domain>_<set>[_<subset>]/ one folder per run: trimmed alignment (.trim.fasta, .trim.nex),
                                   ML tree (ml.treefile), IQ-TREE report (ml.iqtree), tree_ml.png, summary.json
figures/
  length_distributions.png         Figure 1
  figure2_trees_KS_A.png           Figure 2 (ML trees of KS and A)
  figure3_neighbornet_KS_A.png     Figure 3 (NeighborNet of KS and A)
environment.yml                    conda environment (packages installed explicitly)
```

## Runs

| Folder | Domain | Sequences | Outgroups | Purpose |
|---|---|---|---|---|
| `phylo_KS_primary` | KS | 200 | 3 reviewed FabF | main KS analysis |
| `phylo_KS_plus_actino` | KS | 200 | 8 (3 + 5 unreviewed actinobacterial FabF) | sensitivity to the outgroups |
| `phylo_A_none_no_exclude` | A | 186 | none | main A analysis (without the domains classified as CoA ligases or amide synthetases) |
| `phylo_A_none_strict` | A | 172 | none | sensitivity: also without the 14 flagged domains |

All runs use model LG+F+R8 (selected by ModelFinder for KS and reused for A), 1,000 ultrafast bootstrap replicates, SH-aLRT, and random seed 42. The FabF outgroups did not form a clade excluding the KS, so all analyses are on unrooted trees.

To repeat a run, open `03_phylogeny_pipeline_v2.ipynb` and set `DOMAIN`, `SET`, `SUBSET` and `MODEL` in the first code cell (for example `DOMAIN="A"; SET="none"; SUBSET="strict"; MODEL="LG+F+R8"`). Steps whose output file already exists are skipped. The notebooks expect the layout used while the analysis was run (`results/phylogeny_sequences/` for the inputs and `results/phylo_*/` for the outputs), so copy the files of `data/` there or adjust the paths in the first cells.

## What is not in this repository

- The MIBiG 4.0 GenBank files (2,636 files; download them from https://mibig.secondarymetabolites.org). Notebook `02b` needs the path to them to be set in its first code cell.
- Large IQ-TREE intermediate files (checkpoints, bootstrap trees, distance matrices) and the simulated alignments of the delta null.
- The SplitsTree reports. The delta and Phi values were read by hand from SplitsTree App v6.11.1 and are recorded in the `splitstree` block of `summary.json` for the two main runs only. In the two sensitivity runs this block is empty.
- The A-domain outgroups (notebook 05 was not used for the reported results).

## Software

MAFFT v7.526 (`--auto`), trimAl (`-automated1`), IQ-TREE v3.1.4 (including AliSim), SplitsTree App v6.11.1, Python with Biopython, DendroPy, NumPy, pandas and matplotlib. `environment.yml` lists the packages installed in the conda environment used for the analysis; MAFFT, trimAl and IQ-TREE come from conda (bioconda).
