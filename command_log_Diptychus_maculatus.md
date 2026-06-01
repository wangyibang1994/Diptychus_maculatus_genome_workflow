# Command log for the *Diptychus maculatus* genome assembly and annotation workflow

This document provides the major command logs and parameter settings used for the chromosome-level genome assembly, annotation, quality assessment, and synteny analysis of *Diptychus maculatus*. It is intended to improve transparency and reproducibility of the workflow described in the manuscript.

This is a command log rather than a fully automated pipeline. File paths, database locations, software environments, and computing resources should be modified according to the local computing environment.

## 0. Project configuration

```bash
PROJECT="Dmaculatus_genome"
WORKDIR="/path/to/project"
RAW_DIR="${WORKDIR}/raw_data"
RESULTS_DIR="${WORKDIR}/results"
THREADS=32

mkdir -p "${RESULTS_DIR}"

ILLUMINA_R1="${RAW_DIR}/F01_R1.fq.gz"
ILLUMINA_R2="${RAW_DIR}/F01_R2.fq.gz"
ILLUMINA_L2_R1="${RAW_DIR}/F01_L2_G052_R1.fq.gz"
ILLUMINA_L2_R2="${RAW_DIR}/F01_L2_G052_R2.fq.gz"
HIFI_READS="${RAW_DIR}/F01.HiFi.fastq.gz"

HIC_R1="/path/to/HiC_R1.fq.gz"
HIC_R2="/path/to/HiC_R2.fq.gz"
RNA_R1="/path/to/RNAseq_R1.fq.gz"
RNA_R2="/path/to/RNAseq_R2.fq.gz"

BUSCO_DB="/path/to/busco_downloads"
BUSCO_LINEAGE="actinopterygii_odb10"

RFAM_CM="/path/to/Rfam.cm"
RFAM_CLAN="/path/to/Rfam.clanin"
SWISSPROT_DMND="/path/to/swissprot.dmnd"
NR_DMND="/path/to/nr.dmnd"
INTERPROSCAN="/path/to/interproscan.sh"
RELATED_PROTEINS="/path/to/related_species_proteins.fa"
```

## 1. Read quality control and filtering

Software used: FastQC and fastp.

```bash
QC_DIR="${RESULTS_DIR}/01_quality_control"
mkdir -p "${QC_DIR}"

fastqc -t "${THREADS}" -o "${QC_DIR}"   "${ILLUMINA_R1}" "${ILLUMINA_R2}"   "${ILLUMINA_L2_R1}" "${ILLUMINA_L2_R2}"   "${HIC_R1}" "${HIC_R2}"   "${RNA_R1}" "${RNA_R2}"

fastp -i "${ILLUMINA_R1}" -I "${ILLUMINA_R2}"   -o "${QC_DIR}/F01.clean.R1.fq.gz"   -O "${QC_DIR}/F01.clean.R2.fq.gz"   -w "${THREADS}" --detect_adapter_for_pe   --html "${QC_DIR}/F01.fastp.html"   --json "${QC_DIR}/F01.fastp.json"

fastp -i "${ILLUMINA_L2_R1}" -I "${ILLUMINA_L2_R2}"   -o "${QC_DIR}/F01_L2_G052.clean.R1.fq.gz"   -O "${QC_DIR}/F01_L2_G052.clean.R2.fq.gz"   -w "${THREADS}" --detect_adapter_for_pe   --html "${QC_DIR}/F01_L2_G052.fastp.html"   --json "${QC_DIR}/F01_L2_G052.fastp.json"

fastp -i "${HIC_R1}" -I "${HIC_R2}"   -o "${QC_DIR}/HiC.clean.R1.fq.gz"   -O "${QC_DIR}/HiC.clean.R2.fq.gz"   -w "${THREADS}" --detect_adapter_for_pe   --html "${QC_DIR}/HiC.fastp.html"   --json "${QC_DIR}/HiC.fastp.json"

fastp -i "${RNA_R1}" -I "${RNA_R2}"   -o "${QC_DIR}/RNAseq.clean.R1.fq.gz"   -O "${QC_DIR}/RNAseq.clean.R2.fq.gz"   -w "${THREADS}" --detect_adapter_for_pe   --html "${QC_DIR}/RNAseq.fastp.html"   --json "${QC_DIR}/RNAseq.fastp.json"
```

## 2. Genome size estimation by k-mer analysis

Software used: Jellyfish and GenomeScope2.

```bash
SURVEY_DIR="${RESULTS_DIR}/02_genome_survey"
mkdir -p "${SURVEY_DIR}"

cat "${QC_DIR}/F01.clean.R1.fq.gz" "${QC_DIR}/F01_L2_G052.clean.R1.fq.gz" > "${SURVEY_DIR}/illumina.clean.R1.all.fq.gz"
cat "${QC_DIR}/F01.clean.R2.fq.gz" "${QC_DIR}/F01_L2_G052.clean.R2.fq.gz" > "${SURVEY_DIR}/illumina.clean.R2.all.fq.gz"

jellyfish count -C -m 21 -s 10G -t "${THREADS}"   <(zcat "${SURVEY_DIR}/illumina.clean.R1.all.fq.gz")   <(zcat "${SURVEY_DIR}/illumina.clean.R2.all.fq.gz")   -o "${SURVEY_DIR}/Dmaculatus.k21.jf"

jellyfish histo -t "${THREADS}"   "${SURVEY_DIR}/Dmaculatus.k21.jf"   > "${SURVEY_DIR}/Dmaculatus.k21.histo"

genomescope.R -i "${SURVEY_DIR}/Dmaculatus.k21.histo"   -o "${SURVEY_DIR}/genomescope_k21" -k 21
```

## 3. PacBio HiFi-based de novo genome assembly

Software used: hifiasm.

```bash
ASSEMBLY_DIR="${RESULTS_DIR}/03_hifi_assembly"
mkdir -p "${ASSEMBLY_DIR}"

hifiasm -o "${ASSEMBLY_DIR}/Dmaculatus_hifiasm"   -t "${THREADS}" "${HIFI_READS}"

awk '/^S/{print ">"$2"\n"$3}'   "${ASSEMBLY_DIR}/Dmaculatus_hifiasm.bp.p_ctg.gfa"   > "${ASSEMBLY_DIR}/Dmaculatus.primary.fa"

seqkit stats "${ASSEMBLY_DIR}/Dmaculatus.primary.fa"   > "${ASSEMBLY_DIR}/Dmaculatus.primary.stats.txt"
```

## 4. Redundant haplotypic sequence assessment and removal

Software used: minimap2 and purge_dups.

For this species, redundancy removal was performed conservatively because *D. maculatus* has a high chromosome number and contains homologous or duplicated chromosomal regions. Overly aggressive removal may collapse or remove true duplicated genomic regions.

```bash
PURGE_DIR="${RESULTS_DIR}/04_purge_dups"
mkdir -p "${PURGE_DIR}"
cd "${PURGE_DIR}"

ASSEMBLY="${ASSEMBLY_DIR}/Dmaculatus.primary.fa"

minimap2 -x map-hifi -t "${THREADS}" "${ASSEMBLY}" "${HIFI_READS}"   | gzip -c > "${PURGE_DIR}/hifi_to_primary.paf.gz"

pbcstat "${PURGE_DIR}/hifi_to_primary.paf.gz"
calcuts PB.stat > cutoffs.txt

split_fa "${ASSEMBLY}" > Dmaculatus.primary.split.fa

minimap2 -x asm5 -DP -t "${THREADS}"   Dmaculatus.primary.split.fa Dmaculatus.primary.split.fa   | gzip -c > Dmaculatus.primary.self.paf.gz

purge_dups -2 -T cutoffs.txt -c PB.base.cov   Dmaculatus.primary.self.paf.gz > dups.bed

get_seqs -e dups.bed "${ASSEMBLY}" -p Dmaculatus.purged

seqkit stats Dmaculatus.purged.purged.fa   > Dmaculatus.purged.stats.txt
```

## 5. Short-read polishing

Software used: BWA-MEM, SAMtools, and NextPolish.

```bash
POLISH_DIR="${RESULTS_DIR}/05_polishing"
mkdir -p "${POLISH_DIR}"

ASSEMBLY="${PURGE_DIR}/Dmaculatus.purged.purged.fa"
CLEAN_R1="${SURVEY_DIR}/illumina.clean.R1.all.fq.gz"
CLEAN_R2="${SURVEY_DIR}/illumina.clean.R2.all.fq.gz"

bwa index "${ASSEMBLY}"

bwa mem -t "${THREADS}" "${ASSEMBLY}" "${CLEAN_R1}" "${CLEAN_R2}"   | samtools sort -@ "${THREADS}"       -o "${POLISH_DIR}/illumina_to_purged.sorted.bam"

samtools index "${POLISH_DIR}/illumina_to_purged.sorted.bam"

echo "${CLEAN_R1}" > "${POLISH_DIR}/sgs.fofn"
echo "${CLEAN_R2}" >> "${POLISH_DIR}/sgs.fofn"

cat > "${POLISH_DIR}/nextpolish.cfg" <<EOF
[General]
job_type = local
job_prefix = nextpolish
task = best
rewrite = yes
rerun = 3
parallel_jobs = 1
multithread_jobs = ${THREADS}
genome = ${ASSEMBLY}
genome_size = auto
workdir = ${POLISH_DIR}/nextpolish_work

[sgs_option]
sgs_fofn = ${POLISH_DIR}/sgs.fofn
sgs_options = -max_depth 100
EOF

nextPolish "${POLISH_DIR}/nextpolish.cfg"

cp "${POLISH_DIR}/nextpolish_work/genome.nextpolish.fasta"    "${POLISH_DIR}/Dmaculatus.polished.fa"

seqkit stats "${POLISH_DIR}/Dmaculatus.polished.fa"   > "${POLISH_DIR}/Dmaculatus.polished.stats.txt"
```

## 6. Hi-C-based chromosome-level scaffolding

Software used: BWA-MEM, SAMtools, HiC-Pro, 3D-DNA, Juicebox, and YaHS.

The final chromosome-scale assembly was obtained after automated Hi-C scaffolding and manual contact-map inspection. Manual curation was performed to improve chromosome clustering, ordering, and orientation.

```bash
HIC_DIR="${RESULTS_DIR}/06_hic_scaffolding"
mkdir -p "${HIC_DIR}"

ASSEMBLY="${POLISH_DIR}/Dmaculatus.polished.fa"
HIC_CLEAN_R1="${QC_DIR}/HiC.clean.R1.fq.gz"
HIC_CLEAN_R2="${QC_DIR}/HiC.clean.R2.fq.gz"

bwa index "${ASSEMBLY}"

bwa mem -5SP -t "${THREADS}" "${ASSEMBLY}"   "${HIC_CLEAN_R1}" "${HIC_CLEAN_R2}"   | samtools view -bS -   | samtools sort -@ "${THREADS}"       -o "${HIC_DIR}/hic_to_polished.sorted.bam"

samtools index "${HIC_DIR}/hic_to_polished.sorted.bam"

yahs "${ASSEMBLY}" "${HIC_DIR}/hic_to_polished.sorted.bam"   -o "${HIC_DIR}/Dmaculatus_yahs"

juicer pre "${HIC_DIR}/Dmaculatus_yahs.bin"   "${HIC_DIR}/Dmaculatus_yahs_scaffolds_final.agp"   "${ASSEMBLY}.fai"   > "${HIC_DIR}/Dmaculatus_yahs_JBAT.txt"

# Manual inspection and correction were performed in Juicebox.
# The final curated assembly was exported as:
# ${HIC_DIR}/Dmaculatus.chromosome_level.fa

seqkit stats "${HIC_DIR}/Dmaculatus.chromosome_level.fa"   > "${HIC_DIR}/Dmaculatus.chromosome_level.stats.txt"
```

## 7. BUSCO assessment

Software used: BUSCO v6.0.0.

The final genome assembly was assessed using BUSCO in genome mode with the Actinopterygii_odb10 dataset. The euk_genome_min workflow was used, with Miniprot as the gene predictor.

```bash
BUSCO_DIR="${RESULTS_DIR}/07_busco_assessment"
mkdir -p "${BUSCO_DIR}"

busco   -i "${HIC_DIR}/Dmaculatus.chromosome_level.fa"   -o Dmaculatus_genome_BUSCO_actinopterygii   --out_path "${BUSCO_DIR}"   -m genome   -l actinopterygii_odb10   -c "${THREADS}"   --offline   --download_path "${BUSCO_DB}"
```

## 8. Repeat annotation

Software used: RepeatModeler and RepeatMasker.

```bash
REPEAT_DIR="${RESULTS_DIR}/08_repeat_annotation"
mkdir -p "${REPEAT_DIR}"
cd "${REPEAT_DIR}"

ASSEMBLY="${HIC_DIR}/Dmaculatus.chromosome_level.fa"

BuildDatabase -name Dmaculatus_repeat_db "${ASSEMBLY}"

RepeatModeler -database Dmaculatus_repeat_db   -pa "${THREADS}" -LTRStruct

RepeatMasker -pa "${THREADS}"   -lib Dmaculatus_repeat_db-families.fa   -xsmall -gff   -dir "${REPEAT_DIR}/RepeatMasker_output"   "${ASSEMBLY}"
```

## 9. Non-coding RNA annotation

Software used: tRNAscan-SE, Barrnap, and Infernal.

```bash
NCRNA_DIR="${RESULTS_DIR}/09_ncrna_annotation"
mkdir -p "${NCRNA_DIR}"

ASSEMBLY="${HIC_DIR}/Dmaculatus.chromosome_level.fa"

tRNAscan-SE -E   -o "${NCRNA_DIR}/Dmaculatus.tRNAscan.out"   -f "${NCRNA_DIR}/Dmaculatus.tRNAscan.ss"   -m "${NCRNA_DIR}/Dmaculatus.tRNAscan.stats"   "${ASSEMBLY}"

barrnap --kingdom euk --threads "${THREADS}"   "${ASSEMBLY}" > "${NCRNA_DIR}/Dmaculatus.rRNA.gff3"

cmscan --cpu "${THREADS}" --rfam --cut_ga --nohmmonly   --tblout "${NCRNA_DIR}/Dmaculatus.Rfam.tblout"   --fmt 2   --clanin "${RFAM_CLAN}"   "${RFAM_CM}"   "${ASSEMBLY}"   > "${NCRNA_DIR}/Dmaculatus.Rfam.cmscan.out"
```

## 10. Protein-coding gene prediction

Software used: HISAT2, StringTie, Exonerate, AUGUSTUS, GeneMark-ES, MAKER, and EvidenceModeler.

Gene prediction integrated transcriptome-based evidence, homology-based evidence, and ab initio predictions. MAKER and EVM control files require local evidence paths and software-specific settings.

```bash
GENE_DIR="${RESULTS_DIR}/10_gene_prediction"
mkdir -p "${GENE_DIR}"

GENOME_MASKED="${REPEAT_DIR}/RepeatMasker_output/Dmaculatus.chromosome_level.fa.masked"
RNA_CLEAN_R1="${QC_DIR}/RNAseq.clean.R1.fq.gz"
RNA_CLEAN_R2="${QC_DIR}/RNAseq.clean.R2.fq.gz"

hisat2-build "${GENOME_MASKED}" "${GENE_DIR}/Dmaculatus_hisat2_index"

hisat2 -p "${THREADS}"   -x "${GENE_DIR}/Dmaculatus_hisat2_index"   -1 "${RNA_CLEAN_R1}"   -2 "${RNA_CLEAN_R2}"   | samtools sort -@ "${THREADS}"       -o "${GENE_DIR}/rnaseq_to_genome.sorted.bam"

samtools index "${GENE_DIR}/rnaseq_to_genome.sorted.bam"

stringtie "${GENE_DIR}/rnaseq_to_genome.sorted.bam"   -p "${THREADS}"   -o "${GENE_DIR}/Dmaculatus.stringtie.gtf"

exonerate --model protein2genome   --query "${RELATED_PROTEINS}"   --target "${GENOME_MASKED}"   --percent 50   --showtargetgff yes   --showalignment no   --showvulgar no   > "${GENE_DIR}/Dmaculatus.exonerate.gff3"

augustus --species=danio_rerio --gff3=on   "${GENOME_MASKED}"   > "${GENE_DIR}/Dmaculatus.augustus.gff3"

gmes_petap.pl --ES   --sequence "${GENOME_MASKED}"   --cores "${THREADS}"   --work_dir "${GENE_DIR}/genemark_es"

cd "${GENE_DIR}"

maker -CTL

# Important MAKER control file settings:
# genome=<soft-masked genome>
# est=<transcript evidence>
# protein=<homology protein evidence>
# est2genome=1
# protein2genome=1
# augustus_species=danio_rerio
# softmask=1

maker -base Dmaculatus_maker -fix_nucleotides

EVidenceModeler   --genome "${GENOME_MASKED}"   --weights "${GENE_DIR}/evm_weights.txt"   --gene_predictions "${GENE_DIR}/abinitio_predictions.gff3"   --protein_alignments "${GENE_DIR}/protein_alignments.gff3"   --transcript_alignments "${GENE_DIR}/transcript_alignments.gff3"   --CPU "${THREADS}"   > "${GENE_DIR}/Dmaculatus.evm.gff3"
```

## 11. Functional annotation

Software used: InterProScan, DIAMOND, and eggNOG-mapper.

```bash
FUNC_DIR="${RESULTS_DIR}/11_functional_annotation"
mkdir -p "${FUNC_DIR}"

PROTEINS="${GENE_DIR}/Dmaculatus.evm.prot.fa"

"${INTERPROSCAN}"   -i "${PROTEINS}"   -d "${FUNC_DIR}/interproscan"   -f tsv,gff3,xml   -goterms   -iprlookup   -pa   -cpu "${THREADS}"

diamond blastp   --query "${PROTEINS}"   --db "${SWISSPROT_DMND}"   --out "${FUNC_DIR}/Dmaculatus_vs_swissprot.tsv"   --outfmt 6   --evalue 1e-5   --max-target-seqs 1   --threads "${THREADS}"

diamond blastp   --query "${PROTEINS}"   --db "${NR_DMND}"   --out "${FUNC_DIR}/Dmaculatus_vs_nr.tsv"   --outfmt 6   --evalue 1e-5   --max-target-seqs 1   --threads "${THREADS}"

emapper.py   -i "${PROTEINS}"   --itype proteins   -o Dmaculatus_eggnog   --output_dir "${FUNC_DIR}/eggnog"   --cpu "${THREADS}"
```

## 12. Chromosomal synteny analysis

Software used: JCVI/MCScan.

```bash
SYNTENY_DIR="${RESULTS_DIR}/12_synteny_analysis"
mkdir -p "${SYNTENY_DIR}"
cd "${SYNTENY_DIR}"

DMAC_GFF="/path/to/Dmaculatus.gff3"
DMAC_CDS="/path/to/Dmaculatus.cds.fa"
ALAT_GFF="/path/to/Aspiorhynchus_laticeps.gff3"
ALAT_CDS="/path/to/Aspiorhynchus_laticeps.cds.fa"
CAUR_GFF="/path/to/Carassius_auratus.gff3"
CAUR_CDS="/path/to/Carassius_auratus.cds.fa"

python -m jcvi.formats.gff bed --type=mRNA --key=ID   "${DMAC_GFF}" -o Dmaculatus.bed

python -m jcvi.formats.gff bed --type=mRNA --key=ID   "${ALAT_GFF}" -o Aspiorhynchus_laticeps.bed

python -m jcvi.formats.gff bed --type=mRNA --key=ID   "${CAUR_GFF}" -o Carassius_auratus.bed

cp "${DMAC_CDS}" Dmaculatus.cds
cp "${ALAT_CDS}" Aspiorhynchus_laticeps.cds
cp "${CAUR_CDS}" Carassius_auratus.cds

python -m jcvi.compara.catalog ortholog   Dmaculatus Aspiorhynchus_laticeps   --no_strip_names --cscore=.99

python -m jcvi.compara.synteny screen   --minspan=5 --simple   Dmaculatus.Aspiorhynchus_laticeps.anchors   Dmaculatus.Aspiorhynchus_laticeps.anchors.new

python -m jcvi.compara.catalog ortholog   Dmaculatus Carassius_auratus   --no_strip_names --cscore=.99

python -m jcvi.compara.synteny screen   --minspan=5 --simple   Dmaculatus.Carassius_auratus.anchors   Dmaculatus.Carassius_auratus.anchors.new



## 13. Genome-wide self-synteny analysis

Software used: MCScanX v1.0.0.

This step was used to examine whether duplicated genomic regions were widely retained across the assembly. The commands below provide the major command structure; gene coordinate and BLAST input formatting should be adapted to the local annotation files.

```bash
SELF_SYN_DIR="${RESULTS_DIR}/13_self_synteny"
mkdir -p "${SELF_SYN_DIR}"
cd "${SELF_SYN_DIR}"

GENE_GFF="/path/to/Dmaculatus.gff3"
PROTEINS="/path/to/Dmaculatus.evm.prot.fa"

# Prepare gene coordinate file for MCScanX.
# The final file should contain: gene_id chromosome start end
# Example placeholder:
# python prepare_mcscanx_gff.py "${GENE_GFF}" > Dmaculatus.gff

makeblastdb -in "${PROTEINS}" -dbtype prot -out Dmaculatus.prot

blastp   -query "${PROTEINS}"   -db Dmaculatus.prot   -out Dmaculatus.blast   -evalue 1e-5   -outfmt 6   -num_threads "${THREADS}"

MCScanX Dmaculatus
```


## 13. Software versions

```text
FastQC: v0.11.9
fastp: v0.23.2
Jellyfish: v2.3.0
GenomeScope2: v2.0
hifiasm: v0.19.9
purge_dups: v1.2.6
BWA-MEM: v0.7.17
SAMtools: 1.22.1
NextPolish: v1.4.1
HiC-Pro: v3.1.0
3D-DNA: v180922
Juicebox: v1.11.08
YaHS: v1.2a.1
BUSCO: v6.0.0
RepeatModeler: v2.0.4
RepeatMasker: v4.1.5
tRNAscan-SE: v2.0
Barrnap: v0.9
Infernal: v1.1.4
HISAT2: v2.2.1
StringTie: v2.3.3
Exonerate: v2.4.0
AUGUSTUS: v3.4.0
GeneMark-ES: v4.71
MAKER: v3.01.03
EvidenceModeler: v1.1.1
InterProScan: v5.59-91.0
OrthoFinder: v2.2.7
MCScanX: v1.0.0
```


## 14. Notes on reproducibility

The commands above summarize the major computational procedures and parameters used in the study. Database paths, software environments, and input file names should be adapted to each computing environment.

Hi-C scaffolding involved manual inspection and curation using Juicebox. Therefore, the final contact-map correction step is documented as part of the workflow but is not fully reproducible by command-line scripts alone.

For species with high chromosome numbers and retained homologous chromosomal regions, redundancy removal should be performed cautiously. Conservative redundancy removal was used in the final assembly to avoid removing potentially true duplicated genomic regions.
