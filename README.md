Mouse RNAseq Workflow
================
Jessie Tignor

May 8th, 2025 (updated December 2026)

### Introduction
This repository documents the steps to process and analyze mouse RNA sequencing data for identifying upregulated and downregulated genes. The workflow assumes **no prior coding experience** and includes all commands and package installations.

The analysis was performed using R and RStudio on a **Linux Rocky 9** system with 256GB of RAM and 16 CPUs. Raw sequencing data was provided by the **Illumina** sequencing core. The samples include 4 mutants (AI1, AI4, AI7, AI9) and one control (Parental). To replicate this workflow, replace the sample file names with your own.

#### The big picture
The workflow has seven main steps:
1. **Trim the raw reads** (fastp) to remove adapter sequences and low-quality bases left behind by the sequencer.
2. **Align the reads** (HISAT2), which matches each read to the place in the genome it came from.
3. **Compress and sort the alignments** (SAMtools) so the next tools can read them quickly.
4. **Check the strandedness of the library** (RSeQC), which determines how reads should be counted.
5. **Count the reads on each gene** (featureCounts).
6. **Compare the mutants to the control** (DESeq2 in R) to find upregulated and downregulated genes.
7. **Plot heatmaps** of curated gene sets (ggplot2 in R).

#### Before you start
- Steps 1 to 7 are typed into a **terminal** (the black window with a command prompt). Steps 8 and 9 are typed into **RStudio**.
- Lines that start with `#` are comments. They're notes for you, and the computer ignores them.
- Your raw data should be **FASTQ** files ending in `.fastq.gz`. This is paired-end data, so every sample has two files: `_R1` (read 1) and `_R2` (read 2), which are sequenced from opposite ends of the same RNA fragment.
- Put all your FASTQ files in one folder and `cd` into that folder before running anything (for example, `cd ~/rnaseq_project`). Every command below assumes you're in that folder.
- The sequencing core may name files something like `AI1_S1_L001_R1_001.fastq.gz`. You can rename them to the short `AI1_R1.fastq.gz` style used here, or change the names in the commands to match yours.

### 1. Environment Setup
#### 1a. Install Conda Package Manager
`Anaconda` simplifies package installation and environment management. I installed `Miniconda` instead of the full distribution to keep the environment lightweight and avoid unnecessary pre-installed packages. These commands download the latest Linux installer, rename it to a shorter file name, perform a silent install, and then delete the installer:
``` bash
mkdir -p ~/miniconda3
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh -O ~/miniconda3/miniconda.sh
bash ~/miniconda3/miniconda.sh -b -u -p ~/miniconda3
rm ~/miniconda3/miniconda.sh

# Turn conda on in this terminal, and set it up so it turns on automatically in new terminals
source ~/miniconda3/bin/activate
conda init bash
```
Close the terminal and open a new one. If you see `(base)` at the start of your prompt, conda is working.

#### 1b. Tell Conda Where to Find Bioinformatics Tools
Most of the tools we need live on a channel (an online collection of packages) called **bioconda**, which depends on another channel called **conda-forge**. You only have to run this once:
``` bash
conda config --add channels bioconda
conda config --add channels conda-forge
conda config --set channel_priority strict
```

#### 1c. Create and Activate Conda Environment
Creating a conda environment ensures that your analysis is isolated from other projects, helps manage dependencies more efficiently, and guarantees reproducibility. To create an environment:
``` bash
conda create -n rna_seq_analysis -y
conda activate rna_seq_analysis
```
Your prompt should now start with `(rna_seq_analysis)`. You need to run `conda activate rna_seq_analysis` again every time you open a new terminal.

### 2. Package Installation
#### 2a. Install Command Line Tools
``` bash
conda install -y fastp hisat2 samtools subread rseqc
```
What each one does:
- `fastp`: trims and quality checks reads
- `hisat2`: aligns reads to the genome
- `samtools`: converts, sorts, and indexes alignment files
- `subread`: contains `featureCounts`, which counts reads per gene
- `rseqc`: contains `infer_experiment.py`, which checks strandedness

#### 2b. Install R Packages
RStudio uses its own copy of R (not the conda environment), so install the R packages from inside RStudio. Open RStudio and paste this into the **Console**:
```r
install.packages(c("BiocManager", "ggplot2", "reshape2", "RColorBrewer"))
BiocManager::install(c("DESeq2", "biomaRt"))
```
`DESeq2` and `biomaRt` come from Bioconductor (a collection of biology-focused R packages), which is why they're installed with `BiocManager` instead of the regular `install.packages()`. This can take a while. If it asks to update other packages, typing `a` (all) is fine. You only have to do this once.

### 3. Quality Control
To ensure the quality of your raw sequencing data, use `fastp` for trimming and filtering reads. For paired end data (gzip compressed), the command for one sample looks like this:
``` bash
fastp -i AI1_R1.fastq.gz -I AI1_R2.fastq.gz -o AI1_R1_trimmed.fastq.gz -O AI1_R2_trimmed.fastq.gz -h AI1.fastp.html -j AI1.fastp.json -w 15
```
Flags:
- `-i/-I`: Input R1 and R2 FASTQ files
- `-o/-O`: Output trimmed R1 and R2 FASTQ files
- `-h/-j`: Generate HTML and JSON reports for quality metrics
- `-w`: Number of threads (CPU cores) to use

Instead of typing that five times, you can use a **loop** that saves the sample names in a variable called `SAMPLES` and runs the command once per sample, swapping in each name wherever it sees `${s}`:
``` bash
SAMPLES="AI1 AI4 AI7 AI9 Parental"

for s in $SAMPLES; do
  fastp -i ${s}_R1.fastq.gz -I ${s}_R2.fastq.gz \
        -o ${s}_R1_trimmed.fastq.gz -O ${s}_R2_trimmed.fastq.gz \
        -h ${s}.fastp.html -j ${s}.fastp.json -w 15
done
```
The `\` at the end of a line means "this command keeps going on the next line."

> **Note:** The `SAMPLES` variable disappears when you close the terminal. If you come back later, run the `SAMPLES="..."` line again before using any of the loops below.

Open one of the `.html` reports in a web browser to see read quality before and after trimming.

### 4. Read Alignment
#### 4a. Download the Reference Files
We need two reference files:
1. A **genome index**, which is the mouse genome pre-processed so HISAT2 can search it quickly. The pre-built `genome_tran` index for **GRCm38** from the `HISAT2` website includes both the genome and known splice sites from transcript annotations, which helps with RNA reads that span exons.
2. A **GTF annotation file**, which lists where every gene is in the genome. We use Ensembl release 101 for GRCm38.

``` bash
# Genome index (this is a big download)
wget -c https://genome-idx.s3.amazonaws.com/hisat/grcm38_tran.tar.gz
tar -xvzf grcm38_tran.tar.gz
mv grcm38_tran GRCm38_index

# Gene annotation
wget -c https://ftp.ensembl.org/pub/release-101/gtf/mus_musculus/Mus_musculus.GRCm38.101.gtf.gz
gunzip Mus_musculus.GRCm38.101.gtf.gz
```
After this you should have a folder called `GRCm38_index` with files named `genome_tran.1.ht2`, `genome_tran.2.ht2`, and so on, plus the file `Mus_musculus.GRCm38.101.gtf`.

#### 4b. Align Reads
`HISAT2` maps RNA-seq reads to a reference genome for accurate alignment. For one sample:
``` bash
hisat2 -p 15 -x GRCm38_index/genome_tran -1 AI1_R1_trimmed.fastq.gz -2 AI1_R2_trimmed.fastq.gz -S AI1_aligned.sam 2> AI1_hisat2.log
```
Flags:
- `-p`: Number of threads
- `-x`: Index path (the folder plus the start of the file names, without `.1.ht2`)
- `-1/-2`: Paired-end reads
- `-S`: Output SAM file
- `2> AI1_hisat2.log`: Saves the alignment summary to a log file

I used 15 CPU threads because I have 16 CPUs and left one available for system processes. The alignment process is much faster when distributed across multiple cores.

For all samples:
``` bash
for s in $SAMPLES; do
  hisat2 -p 15 -x GRCm38_index/genome_tran \
         -1 ${s}_R1_trimmed.fastq.gz -2 ${s}_R2_trimmed.fastq.gz \
         -S ${s}_aligned.sam 2> ${s}_hisat2.log
done
```
Check the last line of each log (`tail -n 1 AI1_hisat2.log`). It shows the **overall alignment rate**. For good mouse RNA-seq data this is usually above 85 to 90%. A much lower number can point to the wrong reference genome, contamination, or poor quality reads.

### 5. Convert and Sort BAM Files
After alignment, convert **SAM** files to **BAM** format, sort them, and create index files using `SAMtools`. SAM files are plain text and take up a lot of space, so BAM stores the same information in a compressed format.
```bash
for s in $SAMPLES; do
  samtools view -@ 15 -b ${s}_aligned.sam > ${s}.bam
  samtools sort -@ 15 ${s}.bam -o ${s}_sorted.bam
  samtools index ${s}_sorted.bam
done
```
Flags:
- `-@`: Number of threads
- `-b`: Output BAM format

Sorting puts the reads in order by where they are in the genome, which optimizes read lookup speeds, and indexing (the `.bai` file) allows for efficient downstream analyses.

Once you have the `_sorted.bam` and `_sorted.bam.bai` files, you can delete the `.sam` and unsorted `.bam` files to free up a lot of space:
```bash
for s in $SAMPLES; do rm ${s}_aligned.sam ${s}.bam; done
```

### 6. Check Strandedness
Some library prep kits keep track of which DNA strand the RNA came from (stranded), and some don't (unstranded). featureCounts needs to know which one you have. You typically only need to check strandedness on **one representative sample**, such as AI1, assuming all samples were prepared with the same library construction protocol.
#### 6a. Convert GTF to BED
`infer_experiment.py` wants gene locations in **BED** format instead of GTF. This `awk` command pulls out the exon lines from the GTF and rearranges the columns into BED format:
```bash
awk '$3 == "exon" {print $1"\t"$4-1"\t"$5"\t"$10"\t0\t"$7}' Mus_musculus.GRCm38.101.gtf | tr -d '";' > annotation.bed
```
What's happening:
- `$3 == "exon"`: Only keep lines describing exons
- `$1`, `$4-1`, `$5`, `$10`, `$7`: Chromosome, start (BED counts from 0, GTF counts from 1, hence the `-1`), end, gene ID, and strand
- `tr -d '";'`: Removes quotes and semicolons to meet BED format requirements

#### 6b. Run Strandedness Check
```bash
infer_experiment.py -i AI1_sorted.bam -r annotation.bed
```
Interpret the output to determine the library type. Look at the **fraction of reads** explained by each orientation:
- If the majority matches `1++,1--,2+-,2-+` → forward stranded
- If the majority matches `1+-,1-+,2++,2--` → reverse stranded
- If reads are evenly split (close to 0.5 and 0.5) → unstranded

For `featureCounts`, there are values that correspond to each strandedness:
- Unstranded → use `-s 0`
- Stranded (forward) → use `-s 1`
- Stranded (reverse) → use `-s 2`

In our case, the data was **reversely stranded**, so we'll set `-s 2` in the next step.
> **Note:** This value is important when using `featureCounts`. Incorrect values will lead to undercounting or misassignment of reads.

### 7. Generate Raw Gene Counts
Use `featureCounts` to create a count matrix by mapping aligned reads to annotated genes:
```bash
featureCounts -T 15 -s 2 -p --countReadPairs -a Mus_musculus.GRCm38.101.gtf -o gene_counts.txt \
  AI1_sorted.bam AI4_sorted.bam AI7_sorted.bam AI9_sorted.bam Parental_sorted.bam
```
Flags:
- `-T`: Number of threads
- `-s 2`: Strandedness
- `-p`: Paired-end reads
- `--countReadPairs`: Count each read pair once (since both reads came from the same RNA fragment). In featureCounts version 2.0.2 and newer, `-p` alone counts each read separately. If you have an older version and get an error about this flag, remove it.
- `-a`: GTF annotation file
- `-o`: Output count file

The output file `gene_counts.txt` contains raw gene counts for each sample and will be used for differential expression analysis. You can open this file in any text editor or spreadsheet program to inspect the counts.

featureCounts also makes `gene_counts.txt.summary`, which shows how many reads were assigned to genes. If the `Assigned` numbers are very low compared to `Unassigned_NoFeatures`, the strandedness setting is probably wrong.

### 8. Differential Expression Analysis in R (DESeq2)
Move `gene_counts.txt` somewhere RStudio can see it, then in RStudio set that folder as your working directory (**Session → Set Working Directory → Choose Directory**). Load the necessary libraries:
```r
library(DESeq2)
library(biomaRt)
```

#### 8a. Load Counts and Metadata
```r
# Read in count matrix (lines starting with # are featureCounts notes, so skip them)
counts <- read.delim("gene_counts.txt", comment.char="#", check.names=FALSE)

# Use the gene IDs as row names, then drop the first 6 columns
# (Geneid, Chr, Start, End, Strand, Length) so only the counts are left
rownames(counts) <- counts$Geneid
counts <- counts[, -(1:6)]

# The columns are named after the BAM files. Check the order first:
colnames(counts)

# Then rename them to short sample names, in that same order
colnames(counts) <- c("AI1", "AI4", "AI7", "AI9", "Parental")

# Create metadata: a little table telling DESeq2 which group each sample is in
sample_info <- data.frame(
  row.names = colnames(counts),
  condition = factor(c("AI", "AI", "AI", "AI", "Parental"), levels = c("Parental", "AI"))
)
```
Setting `levels = c("Parental", "AI")` tells DESeq2 that Parental is the baseline everything gets compared to.

#### 8b. Run DESeq2
```r
dds <- DESeqDataSetFromMatrix(countData = counts, colData = sample_info, design = ~ condition)

# Drop genes with almost no reads in any sample (they can't be tested anyway)
dds <- dds[rowSums(counts(dds)) >= 10, ]

dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", "AI", "Parental"))
res_df <- as.data.frame(res)
res_df$ensembl_id <- rownames(res_df)
```
`DESeq()` does the heavy lifting: it adjusts for differences in sequencing depth between samples, estimates how much each gene naturally varies, and tests each gene for a difference between groups. `results()` pulls out the comparison we want (AI vs Parental).

> **Note:** With only one Parental sample, DESeq2 has to estimate gene variability mostly from the four AI samples. It will still run, but the results are less reliable than they would be with three or more controls, so treat them as a starting point for follow-up experiments.

#### 8c. Annotate Results with Gene Name and Symbol
Ensembl IDs like `ENSMUSG00000000001` are hard to read, so we look up the gene names using **Ensembl version 101**, which matches the GTF used for counting.
```r
mart <- useEnsembl(biomart = "genes", dataset = "mmusculus_gene_ensembl", version = 101)
gene_info <- getBM(attributes = c("ensembl_gene_id", "entrezgene_id", "external_gene_name"),
                   filters = "ensembl_gene_id", values = res_df$ensembl_id, mart = mart)

# Some genes have more than one Entrez ID, which would duplicate rows. Keep the first one.
gene_info <- gene_info[!duplicated(gene_info$ensembl_gene_id), ]

# Normalized counts for each sample (adjusted for sequencing depth, so samples are comparable)
norm_counts <- as.data.frame(counts(dds, normalized = TRUE))
norm_counts$ensembl_id <- rownames(norm_counts)

# Merge annotations and counts with the results
res_annotated <- merge(res_df, gene_info, by.x="ensembl_id", by.y="ensembl_gene_id", all.x=TRUE)
res_annotated <- merge(res_annotated, norm_counts, by="ensembl_id")

# Put the columns in a logical order and rename the ID columns
res_annotated <- res_annotated[, c("ensembl_id", "entrezgene_id", "external_gene_name",
                                   "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj",
                                   "AI1", "AI4", "AI7", "AI9", "Parental")]
colnames(res_annotated)[1:3] <- c("ENSEMBL", "ENTREZID", "GENENAME")

# Sort so the most significant genes are at the top
res_annotated <- res_annotated[order(res_annotated$padj), ]
```
If `useEnsembl()` gives a connection error, the Ensembl server may be busy. Wait a few minutes and try again.

#### 8d. Export to CSV
```r
# All genes
write.csv(res_annotated, "AllAI_vs_Parental_all_genes.csv", row.names=FALSE)

# Significant genes only (adjusted p-value below 0.05)
sig <- subset(res_annotated, !is.na(padj) & padj < 0.05)

# Upregulated in AI (log2FoldChange > 0)
write.csv(subset(sig, log2FoldChange > 0), "AllAI_vs_Parental_upregulated.csv", row.names=FALSE)

# Downregulated in AI (log2FoldChange < 0)
write.csv(subset(sig, log2FoldChange < 0), "AllAI_vs_Parental_downregulated.csv", row.names=FALSE)
```

Each file contains the ENSEMBL ID, Entrez ID, gene name, the DESeq2 statistics, and the normalized counts for each sample. What the main columns mean:
- `baseMean`: Average normalized count across all samples (how highly expressed the gene is overall)
- `log2FoldChange`: How much the gene changed in AI vs Parental. `1` means doubled, `-1` means halved, `0` means no change.
- `pvalue`: Raw p-value for the test
- `padj`: p-value adjusted for testing thousands of genes at once. **Use this one** to decide what's significant.
- `padj` can be `NA` for genes with very low counts or outliers. That's normal.

If you want a stricter list, you can also require a minimum change, for example `subset(sig, log2FoldChange > 1)` for genes that at least doubled.

### 9. Create Curated Gene Set Heatmaps in R
This uses `res_annotated` from Step 8, so run this in the same RStudio session. Load the necessary libraries:
```r
library(ggplot2)
library(reshape2)
library(RColorBrewer)
```

#### 9a. Define Gene Sets
Replace or append additional gene lists as needed. Use mouse gene symbols (first letter capitalized, like `Ezh2`).
```r
androgen_metabolic <- c("Hsd3b1", "Cyp11a1", "Cyp17a1", "Srd5a1", "Srd5a2")
ar_target <- c("Olfm1", "Slc38a3", "Filip1", "Hapln1", "Prdm1", "Plekha6", "Prg4", "Pygm", "Abtb2",
               "Tnni1", "Speg", "Rarb", "Nsd1", "Fam180a", "Aknad1", "Nat8l", "Smox", "Car11", "Hepacam",
               "Gck", "Slc7a8", "Ankrd2", "Dlx3", "Sox10", "Lgi3", "Wnt3")
senescence <- c("Ezh2", "Lmnb1", "Cdk2", "Cdk6")
androgen_response <- c("Nkx3-1", "Fkbp5", "Tgm4", "Klk3")
wnt_genes <- c("Wnt2", "Wnt3", "Wnt4", "Wnt6", "Yap1", "Wwtr1")
```

#### Using MSigDB Gene Sets
The poster heatmaps drew from curated mouse gene sets in the Molecular Signatures Database (MSigDB), which you can download for free:
- **Androgen response:** `HALLMARK_ANDROGEN_RESPONSE` (systematic name MM3874), from the MH (mouse hallmark) collection
- **Senescence:** `REACTOME_CELLULAR_SENESCENCE` (systematic name MM14901), from the M2 Reactome canonical pathways collection
- **Androgen metabolism:** `GOBP_ANDROGEN_METABOLIC_PROCESS` (GO:0008209), from the M5 GO biological process collection

To use a full set instead of a hand-typed list, search for the set name at <https://www.gsea-msigdb.org/gsea/msigdb/mouse/genesets.jsp>, open its page, and download it in **grp** format (you may be asked to register with an email first). A grp file is a plain text list with the set name on the first line, a comment line starting with `#`, and then one gene per line. Put the file in your R working directory and read it in:
```r
read_grp <- function(file) {
  lines <- readLines(file)
  lines[-1][!grepl("^#", lines[-1])]  # drop the set name and comment lines
}

# Replace the file names with the ones you downloaded (the version number will vary)
androgen_response <- read_grp("HALLMARK_ANDROGEN_RESPONSE.v2024.1.Mm.grp")
senescence <- read_grp("REACTOME_CELLULAR_SENESCENCE.v2024.1.Mm.grp")
androgen_metabolic <- read_grp("GOBP_ANDROGEN_METABOLIC_PROCESS.v2024.1.Mm.grp")
```
Full sets can be large (96 genes for androgen response, about 150 for senescence, and 37 for androgen metabolism), so you may want to narrow them before plotting, for example to genes that are significant in your DESeq2 results:
```r
androgen_response <- intersect(androgen_response, sig$GENENAME)
```
MSigDB updates its sets over time as the source databases change, so a newer download may not match an older analysis gene for gene. Note the version number in the file name for your records.

#### 9b. Make the Heatmap Function
Instead of writing the same plotting code for every gene set, we write it once as a **function** and reuse it. Each time it runs, the function:
1. Pulls out the rows for the genes in your list, and tells you if any genes weren't found
2. Calculates log2 fold change for each mutant vs Parental using the normalized counts. The `+ 1` avoids dividing by zero for genes with 0 reads.
3. Reshapes the table into the "long" format ggplot2 wants (one row per gene per mutant)
4. Draws the heatmap on a yellow to red scale (darker red means a higher fold change), listing genes top to bottom in the same order as your gene set

```r
plot_pathway_heatmap <- function(gene_set, title) {
  df <- res_annotated[res_annotated$GENENAME %in% gene_set, ]

  missing <- setdiff(gene_set, df$GENENAME)
  if (length(missing) > 0) {
    message("Not found in the data (skipped): ", paste(missing, collapse = ", "))
  }

  log2_fc <- data.frame(
    gene = df$GENENAME,
    AI1 = log2((df$AI1 + 1) / (df$Parental + 1)),
    AI4 = log2((df$AI4 + 1) / (df$Parental + 1)),
    AI7 = log2((df$AI7 + 1) / (df$Parental + 1)),
    AI9 = log2((df$AI9 + 1) / (df$Parental + 1))
  )
  melted <- melt(log2_fc, id.vars = "gene", variable.name = "mutant", value.name = "log2FC")
  melted$gene <- factor(melted$gene, levels = rev(intersect(gene_set, log2_fc$gene)))

  ggplot(melted, aes(x = mutant, y = gene, fill = log2FC)) +
    geom_tile(color = "white") +
    scale_fill_distiller(palette = "YlOrRd", direction = 1) +
    theme_minimal() +
    labs(title = title, x = "Mutant", y = "Gene", fill = "log2 fold change") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          axis.text.y = element_text(size = 8),
          plot.title = element_text(size = 14, face = "bold", hjust = 0.5))
}
```
> **Note:** These per-mutant fold changes are a visual summary, not a statistical test. With one sample per mutant, use the DESeq2 results from Step 8 to say whether a gene is significantly changed.

#### 9c. Plot and Save the Heatmaps
```r
# Example heatmap (it shows up in the Plots pane)
plot_pathway_heatmap(ar_target, "AR Target Gene Expression")
```
Repeat the `plot_pathway_heatmap()` call for other pathways by passing the appropriate gene list and title.
```r
plot_pathway_heatmap(senescence, "Senescence Pathway Expression")
plot_pathway_heatmap(androgen_response, "Androgen Response Gene Expression")
plot_pathway_heatmap(androgen_metabolic, "Androgen Metabolic Pathway Expression")
plot_pathway_heatmap(wnt_genes, "WNT Gene Expression")
```
To save a heatmap as an image file, store the plot in a variable and use `ggsave()`:
```r
p <- plot_pathway_heatmap(ar_target, "AR Target Gene Expression")
ggsave("AR_target_heatmap.png", p, width = 6, height = 5, dpi = 300)
```
If a gene shows up in the "Not found" message, check the spelling or whether the mouse version has a different name. For example, `Klk3` (PSA) is a human gene with no direct mouse equivalent, so it will be skipped.

### Citations:
1. conda contributors. conda: A system-level, binary package and environment manager running on all major operating systems and platforms. Available here: <https://github.com/conda/conda> & <https://www.anaconda.com/docs/getting-started/miniconda/install#quickstart-install-instructions>.

2. Chen, S. (2023). Ultrafast one-pass FASTQ data preprocessing, quality control, and deduplication using fastp. *iMeta*, 2: e107. Available here: <https://github.com/OpenGene/fastp> & <https://doi.org/10.1002/imt2.107>.

3. Kim, D., Paggi, J.M., Park, C., Bennett, C., & Salzberg, S.L. (2019). Graph-based genome alignment and genotyping with HISAT2 and HISAT-genotype. *Nature Biotechnology*, 37(8), 907–915. Available here: <https://doi.org/10.1038/s41587-019-0201-4> & <https://daehwankimlab.github.io/hisat2/main/>.

4. Danecek, P., Bonfield, J.K., Liddle, J., Marshall, J., Ohan, V., Pollard, M.O., et al. (2021). Twelve years of SAMtools and BCFtools. *GigaScience*, 10(2), giab008. Available here: <https://doi.org/10.1093/gigascience/giab008> & <https://www.htslib.org/>.

5. Harrison, P.W., Amode, M.R., Austine-Orimoloye, O.G., et al. (2024). Ensembl 2024. *Nucleic Acids Research*, 52(D1), D891–D899. Available here: <https://doi.org/10.1093/nar/gkad1049> & <https://nov2020.archive.ensembl.org/Mus_musculus/Info/Index>.

6. Wang, L., Wang, S., & Li, W. (2012). RSeQC: quality control of RNA-seq experiments. *Bioinformatics*, 28(16), 2184–2185. Available here: <https://doi.org/10.1093/bioinformatics/bts356> & <https://rseqc.sourceforge.net/>.

7. Liao, Y., Smyth, G.K., & Shi, W. (2014). featureCounts: an efficient general purpose program for assigning sequence reads to genomic features. *Bioinformatics*, 30(7), 923–930. Available here: <https://pubmed.ncbi.nlm.nih.gov/24227677/> & <https://subread.sourceforge.net/featureCounts.html>.

8. Love, M.I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15(12), 550. Available here: <https://doi.org/10.1186/s13059-014-0550-8> & <https://bioconductor.org/packages/release/bioc/html/DESeq2.html>.

9. Durinck, S., Spellman, P.T., Birney, E., & Huber, W. (2009). Mapping identifiers for the integration of genomic datasets with the R/Bioconductor package biomaRt. *Nature Protocols*, 4, 1184–1191. Available here: <https://doi.org/10.1038/nprot.2009.97>.

10. Wickham, H. (2016). *ggplot2: Elegant Graphics for Data Analysis*. Springer-Verlag New York. Available here: <https://ggplot2.tidyverse.org>.

11. Castanza, A.S., Recla, J.M., Eby, D., Thorvaldsdóttir, H., Bult, C.J., & Mesirov, J.P. (2023). Extending support for mouse data in the Molecular Signatures Database (MSigDB). *Nature Methods*, 20, 1619–1620. Available here: <https://doi.org/10.1038/s41592-023-02014-7> & <https://www.gsea-msigdb.org/gsea/msigdb/mouse/collections.jsp>.

12. Liberzon, A., Birger, C., Thorvaldsdóttir, H., Ghandi, M., Mesirov, J.P., & Tamayo, P. (2015). The Molecular Signatures Database hallmark gene set collection. *Cell Systems*, 1(6), 417–425. Available here: <https://doi.org/10.1016/j.cels.2015.12.004>.

13. Milacic, M., Beavers, D., Conley, P., et al. (2024). The Reactome Pathway Knowledgebase 2024. *Nucleic Acids Research*, 52(D1), D672–D678. Available here: <https://doi.org/10.1093/nar/gkad1025> & <https://reactome.org>.
