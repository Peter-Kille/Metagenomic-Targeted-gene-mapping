# Metagenomic Targeted gene mapping

A Slurm pipeline that counts the reads of paired-end metagenomes against genes: the MEGARes resistome, and any set of genes you supply, per gene and per taxonomic level.

It does the quality control, maps the trimmed reads with **BWA and KMA side by side**, and counts read pairs:

- against **MEGARes**: per gene, group, mechanism, class and type, with SNP verification
- against **your own genes**: per gene and per taxonomic level, from a FASTA file and a taxonomy file

It uses the same design as [metagenomic_slurm](https://github.com/Peter-Kille/metagenomic_slurm). Its [PIPELINE_GUIDE.md](https://github.com/Peter-Kille/metagenomic_slurm/blob/main/PIPELINE_GUIDE.md) explains the driver job, `run()` and the done markers.

```mermaid
flowchart LR
    R["1 rename"] --> Q["2A FastQC<br/>2B fastp<br/>2C FastQC"]
    R --> D["3A containers<br/>3B check files,<br/>build indexes"]
    Q --> G(["wait for both"])
    D --> G
    G --> B["4A BWA"]
    G --> K["4B KMA"]
    B --> C["5A count genes and levels"]
    K --> C
    C --> S["5B SNP verification<br/>(MEGARes)"]
    S --> M["6 tables, BWA vs KMA<br/>X MultiQC"]
```

## Quick start

```bash
git clone https://github.com/Peter-Kille/Metagenomic-Targeted-gene-mapping.git
cd Metagenomic-Targeted-gene-mapping

# once, on the login node: the SNP verification tool
git clone --depth 1 https://github.com/Microbial-Ecology-Group/AmrPlusPlus_SNP.git tools/AmrPlusPlus_SNP

# resistome only, raw reads in ./raw_data
./deploy.sh -n run1 -p epyc

# resistome and your own genes, with the recommended filters, from reads that metagenomic_slurm has already trimmed
./deploy.sh -n run1 -p epyc -t /path/to/metagenomic_slurm/work/3B-trim -g genes.fasta -x taxonomy.tsv -i 0.8 -q 0.5

# only your own genes, counting close matches only
./deploy.sh -n run2 -p epyc -w work_run2 -t /path/to/trimmed -G -g genes.fasta -x taxonomy.tsv -i 0.9 -q 0.8
```

Follow a run with `tail -f work/0-log/0_driver_<jobid>.out`. If a stage fails, fix the cause and give the same command again: finished stages are skipped. `./deploy.sh -h` lists all options.

## Recommended settings

**Add `-i 0.8 -q 0.5` when you map to your own genes.** The filters are off unless you give them.

| Option | Meaning |
|---|---|
| `-i 0.8` | the aligned part of the read is at least 80% identical to the gene |
| `-q 0.5` | at least half of the read aligns to the gene |

BWA needs these most. Without them it also counts reads that match only a short repeat in a gene. In a soil test with geoA genes, BWA counted 160 to 267 read pairs per sample without the filters and 0 to 10 with them, close to KMA (1 to 6).

They are not mapping settings: BWA and KMA map as before, and the filters decide which alignments are counted. They apply to both aligners, and to MEGARes as well if you map to it in the same run. You can add them to a finished run: give the same command with the filters, and only the counting and the tables are repeated.

See [How BWA and KMA differ](#how-bwa-and-kma-differ) for the tests behind this.

## Your own genes

**FASTA (`-g`)**: nucleotide sequences. The sequence ID is the header up to the first space, and must be unique.

**Taxonomy (`-x`)**: a tab- or comma-separated text file with one line per sequence. Two layouts work.

One column per rank, with a header line. The optional `gene` column groups the same gene from different organisms, which adds a table per gene name:

```text
id        gene   domain     phylum           class                 order              family              genus          species
amoA_001  amoA   Bacteria   Pseudomonadota   Betaproteobacteria    Nitrosomonadales   Nitrosomonadaceae   Nitrosomonas   Nitrosomonas europaea
```

Or a single lineage column, as in GTDB, SILVA or QIIME files (no header line needed):

```text
amoA_001  d__Bacteria;p__Pseudomonadota;c__Betaproteobacteria;o__Nitrosomonadales;f__Nitrosomonadaceae;g__Nitrosomonas;s__Nitrosomonas europaea
```

- **One line per organism** also works: put the organism name in the first column, as it is written in the FASTA headers (`[Nitrosomonas europaea]`, `OS=Nitrosomonas europaea`, or directly after the ID).
- **Other levels** are fine. Any column names are used as levels, in the order given, so a table of `pathway`, `enzyme` works as well.
- **Gaps** are named after the last known rank (`unclassified_Nitrosomonadaceae`), so each level adds up to the same reads. Sequences without a taxonomy line are counted as `unclassified`.
- **Check** `outdir/<run>/<genes>/<genes>.report.txt`. It lists the levels, unmatched sequences, and identical sequences with different lineages.

## Results

In `outdir/<run>/<database>/`, where the database is `megares` or the name of your FASTA file (change it with `-d`). Every table has one column per sample.

| File | Contents |
|---|---|
| `*_bwa_gene_counts.tsv`, `*_kma_gene_counts.tsv` | Read pairs per gene, with gene length and lineage |
| `*_<level>_counts.tsv` | Read pairs per level: `type` to `group` for MEGARes, `domain` to `species` for a taxonomy |
| `*_genename_counts.tsv` | Read pairs per gene name (if the taxonomy file has a `gene` column) |
| `*_genus_frequency.tsv` | Reads per genus over all samples, added up from the coverage files, with the number of samples and genes in which each genus was found |
| `*_genus_frequency_percent.tsv` | The same, as a percentage of the reads each sample has on this database |
| `*_gene_breadth.tsv` | Fraction of each gene covered by reads |
| `*_SNPconfirmed_*` | MEGARes counts after SNP verification |
| `*_analytic_matrix.csv` | Gene counts in the format of the AMR++ Nextflow pipeline |
| `*_bwa_vs_kma.tsv` | BWA and KMA counts next to each other |
| `*_mapping_summary.tsv` | Read pairs after trimming, read pairs counted, genes found. Use it to normalise |
| `kma_res/` | KMA's own table per sample: identity, coverage and depth per gene |

The frequency tables count single reads, so they are up to twice the read pairs in `*_genus_counts.tsv`. They are made when the taxonomy has a `genus` level, so not for MEGARes.

The BAM files, and KMA's consensus sequences (`.fsa`), are in `work/4-mapping/<database>/<aligner>/`.

## How reads are counted

- **A read pair counts once.** If its two reads hit different genes, both genes get a count, unless they are the same gene in name (`gene` column) or the same MEGARes group. Gene counts are identical to those of `alignment_analyzer.py` at the AMR++ default settings, except that a `gene` column can merge such pairs.
- **Levels.** For a taxonomy, a pair counts once per taxon at each level. For MEGARes, levels are the sum of the gene counts, as is usual for AMR++.
- **BWA or KMA?** For counts per gene or species, prefer KMA. See [How BWA and KMA differ](#how-bwa-and-kma-differ).
- **Filters.** Alignments that score below 30 (about 30 matching bases) are never counted, unless you set `-S 0`. The other filters are off by default, as in AMR++. For your own genes, use at least `-i 0.8 -q 0.5` (see [Recommended settings](#recommended-settings)). `-i 0.9 -q 0.8` keeps only close matches. `-f 0.5` also requires half of the gene to be covered.
- **`-m` (mapping quality)** only makes sense with `-a bwa`, because KMA uses a different scale.

### How BWA and KMA differ

**Chance matches are left out.** Both aligners can report pairs that have nothing to do with your genes and match them over only about 20 bases. With millions of reads and a few hundred GC-rich genes, these can outnumber the real hits:

- KMA's `-sam` output also lists alignments that KMA itself rejected. The pipeline uses `-sam 2096`, which writes only the accepted ones.
- BWA leaves out alignments that score below 30, except when both reads of a pair have one. The counting therefore drops every alignment that scores below 30, for both aligners (`-S 30`; `-S 0` turns this off). AMR++ has no such filter.

This is a test with 500,000 simulated read pairs per sample from five bacterial genomes, mapped to 1,160 geosmin synthase genes. The numbers are read pairs counted:

| Sample | BWA before | KMA before | BWA now | KMA now |
|---|---|---|---|---|
| No geosmin gene in any genome | 0 | 26 | 0 | 0 |
| With *Streptomyces coelicolor* | 519 | 111 | 54 | 45 |

In the second sample 24 pairs come from the geosmin synthase gene itself, and both aligners find all 24. The others come from two related genes in the same genome.

**Repeats need the `-q` filter.** Some genes contain a short repeat, such as `GGAGCCGGAGCC...`, that also occurs in many unrelated genes. BWA piles reads up there, each matching over only 30 to 45 bases, and KMA does not. One gene with a very high BWA count and almost none with KMA is a sign of this. In a public soil metagenome (SRR8269906, 14.6 million read pairs) mapped to 4,159 geosmin synthase genes, BWA counted 135 pairs and KMA 17. With `-i 0.8 -q 0.5` this became 24 and 17. The same filter kept 5,891 of 5,976 BWA pairs, and all 5,643 KMA pairs, from 6,000 simulated pairs of *Streptomyces* genes that were not in the database.

**What remains.** With the chance matches and repeats gone, BWA usually counts somewhat more than KMA:

1. **BWA accepts more distant matches.** It reports any local match that scores high enough, and KMA drops alignments that score too low for their length. This table shows how many of 3,000 simulated read pairs were counted, by how much the reads differ from the MEGARes gene they came from (made before the score filter was added):

   | Difference from the gene | BWA | KMA | BWA with `-i 0.9 -q 0.8` | KMA with `-i 0.9 -q 0.8` |
   |---|---|---|---|---|
   | 0% | 3000 | 2996 | 3000 | 2996 |
   | 5% | 3000 | 2900 | 3000 | 2900 |
   | 10% | 2995 | 2650 | 2640 | 2102 |
   | 15% | 2687 | 1783 | 591 | 246 |
   | 20% | 1388 | 765 | 18 | 3 |
   | 25% | 342 | 202 | 0 | 0 |

   Most genes in an environmental sample are relatives of the database genes, not exact copies, so the difference can be large. Both aligners also count reads of which only 35 to 75 bases match, unless `-q` is set.
2. **BWA spreads reads over similar genes.** When a read fits several genes equally well, BWA picks one at random and KMA picks the gene best supported by all reads. BWA therefore finds many more genes, most with few reads. The column `reads_mapq0` in `work/5-counts/<database>/bwa/<sample>.coverage.tsv` counts the reads that BWA could not place uniquely.

Step 5A checks in every BAM file which aligner made it, and stops if it is in the wrong folder.

## Changing something and running again

Give the same command with the new setting. The driver compares the samples, databases, filters and aligners with the last run in the same work folder, and repeats only the stages that depend on what changed. New filters, for example, only repeat the counting. For a second gene set, either rerun with the new `-g`/`-x`, or keep both by using a new `-n` and `-w` with `-t work/2B-trim`, which skips the QC.

If you edit a module script, or update the pipeline with `git pull`, delete the marker of the changed stage (`rm work/.done_<stage>`) and those of the stages after it.

## Set-up notes

- **Software.** FastQC, fastp, MultiQC and Apptainer are modules, listed in `config/programs`. BWA, samtools, python and KMA come from two containers. Step 3A looks for them in `/mnt/ecotox/GROUP-smbpk/resources/containers/` (`amrplusplus_4.0.0.sif`, `kma_1.7.2.sif`), and otherwise downloads them once into `singularities/`.
- **Queue limits.** Every array task counts towards the submit limit: 100 on `epyc_bigram`, 500 on `epyc`. Up to 47 samples on `epyc_bigram`, or 240 on `epyc`, BWA and KMA run side by side; above that they run one after the other. The driver stops with a message if there are more samples than the queue takes (95 and 480).
- **Resources** are at the top of each script in `modules/`.
- **Paths** may not contain spaces, commas or colons.
- **Host reads** are not removed, the same as the AMR++ `resistome` pipeline.

## Credits and licence

This pipeline adapts [AMR++](https://github.com/Microbial-Ecology-Group/AMRplusplus) by the Microbial Ecology Group to plain Slurm. From its repository come the MEGARes v4.00 files in `data/megares/`, and `alignment_analyzer.py` and `extract_snp_column.py` in `modules/scripts/`. `kma_sam_fix.py` and `snp_read_guard.py` come from [Peter Kille's fork](https://github.com/Peter-Kille/AMRplusplus). SNP verification uses [AmrPlusPlus_SNP](https://github.com/Microbial-Ecology-Group/AmrPlusPlus_SNP).

Like AMR++, it is released under the GNU General Public License v3 (see [LICENSE](LICENSE)).

Prof Peter Kille - kille@cardiff.cf.ac.uk
