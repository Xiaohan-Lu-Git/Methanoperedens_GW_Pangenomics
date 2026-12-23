# Groundwater AOM · *Methanoperedens* pangenomics

This workflow compares gene clusters across 57 *Methanoperedens* genomes from ten lineages (G1–G10). For each gene cluster, it calculates the fraction of genomes in each lineage that carry the cluster. These values underlie **Figure 3A, B, D and E** and **Table S5** in our study of anaerobic oxidation of methane (AOM) in groundwater.

**Manuscript**  
Xiaohan Lu, Shengjie Xu, Shengjie Li, Marc Strous, and Muhe Diao. Groundwater *Methanoperedens* Conserve Methane-Oxidizing Metabolism but Differ in Predicted Multiheme Cytochrome Repertoires.

## Overview

We assigned genomes to lineages using the [marker-gene phylogeny](https://github.com/Xiaohan-Lu-Git/Methanoperedens_GW_Phylogenetic-Tree) in Figure 2A. We used **anvi'o v9** to cluster proteins and annotate genes, then counted each cluster once per genome and classified it by its distribution across lineages.

| Study material | Role in the analysis |
| --- | --- |
| [Ruff et al. (2023)](https://doi.org/10.1038/s41467-023-38523-4) · NCBI BioProject [PRJNA700657](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA700657/) | Source of the groundwater metagenomes and genome bins. Three of the six groundwater metagenome-assembled genomes (MAGs) in the phylogeny passed the quality thresholds for this comparison. |
| Tables S3 and S4 | Quality and annotation of the groundwater MAGs (S3) and metadata for the reference genomes in the phylogeny (S4). |
| Figure 3A, B, D and E · Table S5 | The heat maps show lineage frequencies on a scale from 0 to 1. The pathway diagrams draw on MAG annotations in Table S3. |
| Figure 3C, Figure 4 and Table S6 | A separate screen for candidate multiheme cytochromes used the same 57 genomes with unfiltered assemblies. The 2.5 kb contig cutoff below applies to the pangenome. |

The study also used archaeal 16S rRNA gene amplicons from [PRJNA861683](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA861683/) and [PRJNA700657](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA700657/) to assess occurrence and relative abundance (Figure 1). The pangenome workflow starts from genome assemblies.

### Genomes by lineage

We retained genomes with CheckM2 completeness ≥90% and contamination ≤10% and excluded outgroups and genomes without a G1–G10 assignment. The three retained groundwater MAGs are listed in [section 4](#4-phylogenetic-lineage-assignment).

| Lineage | Number of genomes |
|---|---:|
| G1 | 4 |
| G2 | 6 |
| G3 | 7 |
| G4 | 3 |
| G5 | 3 |
| G6 | 3 |
| G7 | 4 |
| G8 | 2 |
| G9 | 7 |
| G10 | 18 |
| **Total** | **57** |

> **Important terminology.** In this workflow, **genome prevalence** refers to the fraction of genomes in a lineage that contain at least one member of a gene cluster. Multiple paralogous copies in the same genome are therefore counted once for prevalence calculations. By contrast, **annotation support** describes the fraction of individual gene calls within a gene cluster that receive a particular functional annotation. These two quantities should not be conflated.

> **Operational categories.** The terms `core`, `single_lineage_enriched`, `multi_lineage_enriched`, and `accessory` are rule-based categories defined below. In particular, “enriched” denotes a strong lineage-restricted prevalence pattern under the predefined thresholds and does not imply a formal statistical enrichment test.

---

## Contents

- [1. Software environment](#1-software-environment)
- [2. Directory structure and path variables](#2-directory-structure-and-path-variables)
- [3. Genome quality assessment with CheckM2](#3-genome-quality-assessment-with-checkm2)
- [4. Phylogenetic lineage assignment](#4-phylogenetic-lineage-assignment)
- [5. Integrate CheckM2 quality and lineage metadata](#5-integrate-checkm2-quality-and-lineage-metadata)
- [6. Genome FASTA preprocessing for anvi'o](#6-genome-fasta-preprocessing-for-anvio)
- [7. Build and annotate anvi'o contigs databases](#7-build-and-annotate-anvio-contigs-databases)
- [8. Construct the final anvi'o pangenome](#8-construct-the-final-anvio-pangenome)
- [9. Prepare anvi'o-safe lineage metadata](#9-prepare-anvio-safe-lineage-metadata)
- [10. Extract gene-cluster membership and functional annotations](#10-extract-gene-cluster-membership-and-functional-annotations)
- [11. Calculate lineage-level gene-cluster prevalence](#11-calculate-lineage-level-gene-cluster-prevalence)
- [12. Summarize gene-cluster annotations by source](#12-summarize-gene-cluster-annotations-by-source)
- [13. Merge lineage prevalence and functional annotation](#13-merge-lineage-prevalence-and-functional-annotation)
- [14. Lineage-aware gene-cluster classification](#14-lineage-aware-gene-cluster-classification)
- [15. Quality-control checks for the final classification](#15-quality-control-checks-for-the-final-classification)
- [16. Principal output files](#16-principal-output-files)
- [17. Reproducibility notes](#17-reproducibility-notes)

---

## 1. Software environment

The study used anvi'o v9 with HMMER, DIAMOND, MCL, MUSCLE, SQLite and CheckM2. The installation example below leaves the anvi'o version unpinned. Check the installed version before comparing results with the study.

```bash
mamba create -y -n anvio -c conda-forge -c bioconda anvio-minimal
conda activate anvio

mamba install -y -c bioconda -c conda-forge \
    hmmer \
    diamond \
    mcl \
    muscle \
    sqlite
```

Record software versions:

```bash
anvi-interactive -v
hmmsearch -h | head
diamond version
mcl --version
muscle -version 2>&1 | head
sqlite3 --version
```

For current anvi'o releases, pangenomics dependencies can additionally be checked with:

```bash
anvi-self-test --suite pangenomics
```

### CheckM2 environment

```bash
mamba create -y -n checkm2 -c bioconda -c conda-forge checkm2
conda activate checkm2
checkm2 --version
```

---

## 2. Directory structure and path variables

The commands below use the following directory structure.

```bash
export BASE=/root/1_AOM_GW
export GENOMES=${BASE}/genomes/all_genomes
export PAN=${BASE}/Pangenomics

mkdir -p \
    ${PAN}/name_mapping_reports \
    ${PAN}/clean_genomes_for_anvio \
    ${PAN}/all_genomes_dbs \
    ${PAN}/final_genomes_for_anvio_dbs \
    ${PAN}/all_annotations \
    ${PAN}/gene_cluster_annotation_analysis \
    ${PAN}/lineage_frequency_analysis \
    ${PAN}/gene_cluster_classification
```

---

## 3. Genome quality assessment with CheckM2

Genome quality was reassessed uniformly with CheckM2 using the original genome FASTA files. Genomes were operationally designated **high-quality for this pangenome analysis** when they had:

- completeness ≥ 90%; and
- contamination ≤ 10%.

This is a study-specific operational quality threshold used to define the genome set for the pangenome analysis.

Download the CheckM2 reference database:

```bash
conda activate checkm2

mkdir -p /root/databases/checkm2

checkm2 database \
    --download \
    --path /root/databases/checkm2
```

Run CheckM2 on all genomes:

```bash
mkdir -p ${BASE}/genomes/checkm2_results_for_all_genomes

checkm2 predict \
    --input ${GENOMES}/ \
    --output-directory ${BASE}/genomes/checkm2_results_for_all_genomes \
    --database_path /root/databases/checkm2/CheckM2_database/uniref100.KO.1.dmnd \
    --threads 12 \
    --extension fna
```

The primary output is:

```text
/root/1_AOM_GW/genomes/checkm2_results_for_all_genomes/quality_report.tsv
```

Extract the high-quality subset:

```bash
awk -F '\t' 'BEGIN{OFS="\t"}
NR==1 || ($2 >= 90 && $3 <= 10)
' \
${BASE}/genomes/checkm2_results_for_all_genomes/quality_report.tsv \
> ${PAN}/checkm2_HQ_genomes.tsv
```

---

## 4. Phylogenetic lineage assignment

The [phylogeny workflow](https://github.com/Xiaohan-Lu-Git/Methanoperedens_GW_Phylogenetic-Tree) uses 53 archaeal markers to infer the tree in Figure 2A. Assign lineages from that tree before clustering genes. Prepare `phylo_lineage_group.tsv` as a two-column, tab-delimited file with a header. Include every genome being evaluated and use the identifiers in the CheckM2 report. This excerpt shows three rows from the study.

```text
genome	lineage
C19_concoct.bin.1	G5
E14_concoct.bin.71	G6
E6_concoct.bin.74_sub	G8
```

Save this table as:

```text
/root/1_AOM_GW/Pangenomics/phylo_lineage_group.tsv
```

Allowed lineage labels are:

```text
G1 G2 G3 G4 G5 G6 G7 G8 G9 G10 Ungrouped Outgroup
```

### 4.1 Preflight validation of lineage metadata

The lineage table is the canonical source for phylogenetic group membership. Before proceeding, verify that every genome intended for the pangenome has a lineage assignment and that genome identifiers are unique.

```bash
# Check duplicate genome identifiers in lineage metadata.
cut -f1 ${PAN}/phylo_lineage_group.tsv \
    | tail -n +2 \
    | sort \
    | uniq -d \
    > ${PAN}/duplicate_lineage_genome_ids.txt

if [ -s ${PAN}/duplicate_lineage_genome_ids.txt ]; then
    echo "ERROR: duplicated genome IDs in phylo_lineage_group.tsv"
    cat ${PAN}/duplicate_lineage_genome_ids.txt
    exit 1
fi
```

---

## 5. Integrate CheckM2 quality and lineage metadata

A single summary table is generated to keep genome quality and phylogenetic placement synchronized.

```bash
awk -F '\t' 'BEGIN{OFS="\t"}
NR==FNR {
    if (FNR==1) next
    completeness[$1]=$2
    contamination[$1]=$3
    hq[$1]=($2>=90 && $3<=10 ? "YES" : "NO")
    next
}
FNR==1 {next}
{
    genome=$1
    lineage=$2
    if (!(genome in completeness)) next

    if      (lineage=="G1")  order=1
    else if (lineage=="G2")  order=2
    else if (lineage=="G3")  order=3
    else if (lineage=="G4")  order=4
    else if (lineage=="G5")  order=5
    else if (lineage=="G6")  order=6
    else if (lineage=="G7")  order=7
    else if (lineage=="G8")  order=8
    else if (lineage=="G9")  order=9
    else if (lineage=="G10") order=10
    else if (lineage=="Ungrouped") order=11
    else if (lineage=="Outgroup")  order=12
    else order=99

    print order,genome,lineage,hq[genome],completeness[genome],contamination[genome]
}
' \
${BASE}/genomes/checkm2_results_for_all_genomes/quality_report.tsv \
${PAN}/phylo_lineage_group.tsv \
| sort -k1,1n -k2,2 \
| awk 'BEGIN{FS=OFS="\t"; print "genome","lineage","HQ","Completeness","Contamination"}
       {print $2,$3,$4,$5,$6}' \
> ${PAN}/final_genome_lineage_HQ_summary.tsv
```

The final pangenome genome set is defined programmatically rather than by a manually maintained prune list:

```bash
awk 'BEGIN{FS=OFS="\t"}
NR>1 && $3=="YES" && $2 ~ /^G([1-9]|10)$/ {print $1}
' \
${PAN}/final_genome_lineage_HQ_summary.tsv \
> ${PAN}/final_genome_list.txt
```

Confirm the expected number of genomes:

```bash
n=$(wc -l < ${PAN}/final_genome_list.txt)
if [ "$n" -ne 57 ]; then
    echo "ERROR: expected 57 final genomes, found $n"
    exit 1
fi
```

Generate the final genome-to-lineage table:

```bash
awk 'BEGIN{FS=OFS="\t"}
NR==1 {print "genome","lineage"; next}
$3=="YES" && $2 ~ /^G([1-9]|10)$/ {print $1,$2}
' \
${PAN}/final_genome_lineage_HQ_summary.tsv \
> ${PAN}/lineage_frequency_analysis/genome_lineage_original_names.tsv
```

Validate the expected lineage sizes:

```bash
awk 'BEGIN{FS=OFS="\t"}
NR>1 {count[$2]++}
END{
    print "lineage","n_genomes"
    for(i=1;i<=10;i++) print "G"i,count["G"i]+0
}
' \
${PAN}/lineage_frequency_analysis/genome_lineage_original_names.tsv \
> ${PAN}/lineage_frequency_analysis/lineage_genome_counts.tsv
```

The expected counts are `4, 6, 7, 3, 3, 3, 4, 2, 7, 18` for G1–G10, respectively.

---

## 6. Genome FASTA preprocessing for anvi'o

Anvi'o requires simple FASTA deflines. Genome FASTA files were therefore reformatted with `anvi-script-reformat-fasta`. Contigs shorter than 2.5 kb were excluded from the pangenomic analysis, and the original-to-reformatted contig identifiers were retained for traceability.

The mapping table pairs each original genome identifier with the name used by anvi'o so that lineage assignments can be matched to the correct genome.

```bash
conda activate anvio

printf "original_genome\tanvio_genome\n" \
> ${PAN}/genome_name_mapping.tsv

while read -r genome; do
    anvi_name=$(printf '%s' "$genome" | sed 's/[^A-Za-z0-9_]/_/g')

    printf "%s\t%s\n" "$genome" "$anvi_name" \
        >> ${PAN}/genome_name_mapping.tsv

    anvi-script-reformat-fasta \
        ${GENOMES}/${genome}.fna \
        -o ${PAN}/clean_genomes_for_anvio/${genome}.fna \
        --simplify-names \
        --min-len 2500 \
        --report-file ${PAN}/name_mapping_reports/${genome}_report.txt

done < ${PAN}/final_genome_list.txt
```

The 2.5-kb filter applies to the sequences supplied to anvi'o for gene calling and pangenome reconstruction; CheckM2 quality estimates above are based on the original genome FASTA files.

---

## 7. Build and annotate anvi'o contigs databases

### 7.1 Generate contigs databases

```bash
while IFS=$'\t' read -r original anvi_name; do
    [ "$original" = "original_genome" ] && continue

    echo ">>> Building contigs database: ${original} -> ${anvi_name}"

    anvi-gen-contigs-database \
        -f ${PAN}/clean_genomes_for_anvio/${original}.fna \
        -o ${PAN}/all_genomes_dbs/${original}.db \
        --project-name ${anvi_name} \
        --num-threads 12

done < ${PAN}/genome_name_mapping.tsv
```

### 7.2 Set up functional annotation databases

```bash
anvi-setup-pfams
anvi-setup-kegg-data -T 12
anvi-setup-ncbi-cogs -T 8
```

For reproducibility, archive or record the versions/snapshots of Pfam, KEGG/KOfam, and NCBI COG data used for the final analysis.

### 7.3 Annotate all final contigs databases

```bash
for db in ${PAN}/all_genomes_dbs/*.db; do
    name=$(basename "$db" .db)
    echo ">>> Annotating ${name}"

    anvi-run-pfams \
        -c "$db" \
        --num-threads 12

    anvi-run-kegg-kofams \
        -c "$db" \
        --num-threads 12

    anvi-run-ncbi-cogs \
        -c "$db" \
        --num-threads 12
done
```

The annotation summary in [section 12](#12-summarize-gene-cluster-annotations-by-source) uses the source labels `KOfam`, `COG24_FUNCTION`, `Pfam` and `KEGG_BRITE`. Check that the annotation export uses these labels.

---

## 8. Construct the final anvi'o pangenome

### 8.1 Collect the final contigs databases

```bash
rm -rf ${PAN}/final_genomes_for_anvio_dbs
mkdir -p ${PAN}/final_genomes_for_anvio_dbs

while read -r genome; do
    cp ${PAN}/all_genomes_dbs/${genome}.db \
       ${PAN}/final_genomes_for_anvio_dbs/
done < ${PAN}/final_genome_list.txt
```

Check the number of databases:

```bash
n=$(find ${PAN}/final_genomes_for_anvio_dbs -maxdepth 1 -name '*.db' | wc -l)
if [ "$n" -ne 57 ]; then
    echo "ERROR: expected 57 contigs databases, found $n"
    exit 1
fi
```

### 8.2 Generate the external-genomes file

Using anvi'o's helper avoids manual inconsistencies between project names and contigs-database paths:

```bash
anvi-script-gen-genomes-file \
    --input-dir ${PAN}/final_genomes_for_anvio_dbs \
    --output-file ${PAN}/final_genomes_for_anvio.txt
```

### 8.3 Generate the genomes-storage database

Anvi'o genomes-storage databases must end in `-GENOMES.db`.

```bash
anvi-gen-genomes-storage \
    -e ${PAN}/final_genomes_for_anvio.txt \
    -o ${PAN}/methanoperedens_anvio_pangenomics-GENOMES.db
```

### 8.4 Run pangenome reconstruction

Gene clustering was performed with anvi'o using its all-versus-all amino-acid similarity workflow and MCL clustering. The MCL inflation parameter was set to 2.

```bash
mkdir -p ${PAN}/anvio_final_output

anvi-pan-genome \
    -g ${PAN}/methanoperedens_anvio_pangenomics-GENOMES.db \
    --project-name methanoperedens_anvio_pangenomics \
    --output-dir ${PAN}/anvio_final_output \
    --num-threads 12 \
    --mcl-inflation 2 \
    > ${PAN}/pangenome.log 2>&1
```

The expected pan database is:

```text
/root/1_AOM_GW/Pangenomics/anvio_final_output/methanoperedens_anvio_pangenomics-PAN.db
```

Inspect the pangenome interactively if required:

```bash
anvi-display-pan \
    -g ${PAN}/methanoperedens_anvio_pangenomics-GENOMES.db \
    -p ${PAN}/anvio_final_output/methanoperedens_anvio_pangenomics-PAN.db
```

---

## 9. Prepare anvi'o-safe lineage metadata

Anvi'o genome names in the pan database correspond to the project names stored in each contigs database. Because local MAG identifiers can contain periods, the original lineage metadata is mapped explicitly to the anvi'o-safe names generated in Section 6.

```bash
awk 'BEGIN{FS=OFS="\t"}
NR==FNR {
    if(FNR==1) next
    map[$1]=$2
    next
}
FNR==1 {
    print "genome","lineage"
    next
}
{
    if($1 in map) print map[$1],$2
}
' \
${PAN}/genome_name_mapping.tsv \
${PAN}/lineage_frequency_analysis/genome_lineage_original_names.tsv \
> ${PAN}/lineage_frequency_analysis/genome_lineage.tsv
```

The lineage information can optionally be imported as layer metadata for visualization. It is **not** an anvi'o collection: anvi'o collections are used to group/bin pangenome items (gene clusters), whereas G1–G10 describe groups of genomes.

---

## 10. Extract gene-cluster membership and functional annotations

### 10.1 Gene-cluster membership

Extract the gene-cluster ID, source genome, and gene-caller ID from the pan database:

```bash
sqlite3 -header -separator $'\t' \
${PAN}/anvio_final_output/methanoperedens_anvio_pangenomics-PAN.db \
"SELECT gene_cluster_id, genome_name, gene_caller_id FROM gene_clusters;" \
> ${PAN}/gc_genome_gene.tsv
```

Each row represents one gene call assigned to one pangenome gene cluster.

### 10.2 Export per-genome functional annotations

The following uses anvi'o's public export interface rather than querying the internal contigs-database schema directly:

```bash
rm -rf ${PAN}/all_annotations
mkdir -p ${PAN}/all_annotations

while IFS=$'\t' read -r original anvi_name; do
    [ "$original" = "original_genome" ] && continue

    anvi-export-functions \
        -c ${PAN}/final_genomes_for_anvio_dbs/${original}.db \
        -o ${PAN}/all_annotations/${anvi_name}_annotations.tsv

done < ${PAN}/genome_name_mapping.tsv
```

Merge all annotations into one table:

```bash
printf "genome\tgene_callers_id\tsource\taccession\tfunction\n" \
> ${PAN}/all_annotations/merged_annotations.tsv

for f in ${PAN}/all_annotations/*_annotations.tsv; do
    genome=$(basename "$f" _annotations.tsv)

    awk -v g="$genome" 'BEGIN{FS=OFS="\t"}
    NR==1 {next}
    {print g,$1,$2,$3,$4}
    ' "$f" \
    >> ${PAN}/all_annotations/merged_annotations.tsv
done
```

### 10.3 Join pangenome membership and annotation

```bash
awk 'BEGIN{FS=OFS="\t"}
NR==FNR {
    if(FNR==1) next
    key=$1 SUBSEP $2
    value=$3 "|" $4 "|" $5
    fullkey=key SUBSEP value
    if(!(fullkey in seen)) {
        seen[fullkey]=1
        ann[key]=(ann[key]=="" ? value : ann[key] ";" value)
    }
    next
}
FNR==1 {
    print "gene_cluster_id","genome","gene_caller_id","annotations"
    next
}
{
    key=$2 SUBSEP $3
    print $1,$2,$3,(key in ann ? ann[key] : "no_annotation")
}
' \
${PAN}/all_annotations/merged_annotations.tsv \
${PAN}/gc_genome_gene.tsv \
> ${PAN}/gene_cluster_annotation_analysis/gene_cluster_gene_annotations.tsv
```

---

## 11. Calculate lineage-level gene-cluster prevalence

For lineage prevalence, a gene cluster is counted only once per genome, regardless of the number of paralogous copies within that genome.

### 11.1 Map gene clusters to genomes and lineages

```bash
(
    printf "gene_cluster_id\tgenome\tlineage\n"

    awk 'BEGIN{FS=OFS="\t"}
    NR==FNR {
        if(FNR==1) next
        lineage[$1]=$2
        next
    }
    FNR==1 {next}
    {
        gc=$1
        genome=$2
        if(genome in lineage) print gc,genome,lineage[genome]
    }
    ' \
    ${PAN}/lineage_frequency_analysis/genome_lineage.tsv \
    ${PAN}/gene_cluster_annotation_analysis/gene_cluster_gene_annotations.tsv \
    | sort -u
) \
> ${PAN}/lineage_frequency_analysis/gene_cluster_genome_lineage.tsv
```

### 11.2 Count genomes containing each gene cluster within each lineage

```bash
(
    printf "gene_cluster_id\tlineage\tnumber_of_genomes_with_gene_cluster\n"

    awk 'BEGIN{FS=OFS="\t"}
    NR==1 {next}
    {count[$1 SUBSEP $3]++}
    END{
        for(k in count){
            split(k,a,SUBSEP)
            print a[1],a[2],count[k]
        }
    }
    ' \
    ${PAN}/lineage_frequency_analysis/gene_cluster_genome_lineage.tsv \
    | sort -k1,1V -k2,2V
) \
> ${PAN}/lineage_frequency_analysis/gene_cluster_lineage_counts.tsv
```

### 11.3 Calculate lineage prevalence

```bash
awk 'BEGIN{FS=OFS="\t"}
NR==FNR {
    if(FNR==1) next
    total[$1]=$2
    next
}
FNR==1 {
    print "gene_cluster_id","lineage", \
          "number_of_genomes_with_gene_cluster", \
          "number_of_genomes_in_lineage", \
          "prevalence"
    next
}
{
    print $1,$2,$3,total[$2],$3/total[$2]
}
' \
${PAN}/lineage_frequency_analysis/lineage_genome_counts.tsv \
${PAN}/lineage_frequency_analysis/gene_cluster_lineage_counts.tsv \
> ${PAN}/lineage_frequency_analysis/gene_cluster_lineage_frequency.tsv
```

### 11.4 Create exact lineage count and prevalence matrices

The count matrix is retained as the canonical input for downstream classification. Frequencies are derived from these exact counts rather than converted back to counts by rounding.

```bash
awk 'BEGIN{
    FS=OFS="\t"
    for(i=1;i<=10;i++) lineage[i]="G"i
}
NR==1 {next}
{
    gc=$1
    count[gc,$2]=$3
    if(!seen[gc]++) order[++n]=gc
}
END{
    printf "gene_cluster_id"
    for(i=1;i<=10;i++) printf OFS lineage[i]
    printf "\n"

    for(x=1;x<=n;x++){
        gc=order[x]
        printf "%s",gc
        for(i=1;i<=10;i++){
            key=gc SUBSEP lineage[i]
            printf OFS (key in count ? count[key] : 0)
        }
        printf "\n"
    }
}
' \
${PAN}/lineage_frequency_analysis/gene_cluster_lineage_counts.tsv \
> ${PAN}/lineage_frequency_analysis/gene_cluster_lineage_count_matrix.tsv
```

```bash
awk 'BEGIN{
    FS=OFS="\t"
    size[1]=4; size[2]=6; size[3]=7; size[4]=3; size[5]=3;
    size[6]=3; size[7]=4; size[8]=2; size[9]=7; size[10]=18;
}
NR==1 {print; next}
{
    printf "%s",$1
    for(i=1;i<=10;i++) printf OFS $(i+1)/size[i]
    printf "\n"
}
' \
${PAN}/lineage_frequency_analysis/gene_cluster_lineage_count_matrix.tsv \
> ${PAN}/lineage_frequency_analysis/gene_cluster_lineage_frequency_matrix.tsv
```

---

## 12. Summarize gene-cluster annotations by source

Gene clusters can contain homologous genes with partially discordant annotations. To retain this information rather than assigning a single annotation without support, two tables are generated:

1. `gene_cluster_annotation_summary.tsv`: all observed annotations and their support within each cluster;
2. `gene_cluster_best_annotation_by_source.tsv`: the most frequently supported annotation independently for KOfam, COG24_FUNCTION, Pfam, and KEGG_BRITE.

Annotation support is calculated as:

$$
\text{annotation support} =
\frac{\text{number of genes in the cluster carrying the annotation}}
{\text{total number of genes in the cluster}}
$$

This is distinct from genome prevalence.

```bash
cd ${PAN}/gene_cluster_annotation_analysis

awk 'BEGIN{
    FS=OFS="\t"
    sources[1]="KOfam"
    sources[2]="COG24_FUNCTION"
    sources[3]="Pfam"
    sources[4]="KEGG_BRITE"
}
NR==1 {next}
{
    gc=$1
    annotations=$4
    total_gene[gc]++

    if(!seen_gc[gc]++) gc_list[++gc_n]=gc

    # Clear per-gene annotation flags so identical annotations are counted
    # at most once for each gene call.
    delete seen_in_gene

    n=split(annotations,anno_array,";")

    for(i=1;i<=n;i++){
        item=anno_array[i]
        gsub(/^ +| +$/,"",item)
        if(item=="" || item=="no_annotation") continue

        nf=split(item,fields,"|")
        source=fields[1]
        accession=fields[2]
        function_text=fields[3]

        if(nf>3){
            for(k=4;k<=nf;k++) function_text=function_text "|" fields[k]
        }

        if(source=="KOfam" || source=="COG24_FUNCTION" || \
           source=="Pfam" || source=="KEGG_BRITE"){

            clean_item=source "|" accession "|" function_text
            per_gene_key=source SUBSEP clean_item

            if(seen_in_gene[per_gene_key]++) continue

            key=gc SUBSEP source SUBSEP clean_item
            count[key]++

            if(!(key in seen_item)){
                seen_item[key]=1
                item_list[gc,source]=item_list[gc,source] SUBSEP clean_item
            }

            parsed[clean_item SUBSEP "id"]=accession
            parsed[clean_item SUBSEP "function"]=function_text
        }
    }
}
END{
    print "gene_cluster_id", \
          "best_KOfam_id","best_KOfam_function","best_KOfam_count","best_KOfam_support", \
          "best_COG24_id","best_COG24_function","best_COG24_count","best_COG24_support", \
          "best_Pfam_id","best_Pfam_function","best_Pfam_count","best_Pfam_support", \
          "best_KEGG_BRITE_id","best_KEGG_BRITE_function","best_KEGG_BRITE_count","best_KEGG_BRITE_support", \
          "total_genes_in_gene_cluster" \
          > "gene_cluster_best_annotation_by_source.tsv"

    print "gene_cluster_id","source","annotation_id","annotation_function", \
          "annotation_count","total_genes_in_gene_cluster","annotation_support" \
          > "gene_cluster_annotation_summary.tsv"

    for(g=1;g<=gc_n;g++){
        gc=gc_list[g]

        for(s=1;s<=4;s++){
            source=sources[s]
            best_item[gc,source]=""
            best_count[gc,source]=0
            best_support[gc,source]=0

            split(item_list[gc,source],items,SUBSEP)

            for(i in items){
                item=items[i]
                if(item=="") continue

                key=gc SUBSEP source SUBSEP item
                c=count[key]
                support=c/total_gene[gc]

                print gc,source, \
                      parsed[item SUBSEP "id"], \
                      parsed[item SUBSEP "function"], \
                      c,total_gene[gc],support \
                      >> "gene_cluster_annotation_summary.tsv"

                if(c>best_count[gc,source] ||                    (c==best_count[gc,source] &&                     (best_item[gc,source]=="" || item<best_item[gc,source]))){
                    best_item[gc,source]=item
                    best_count[gc,source]=c
                    best_support[gc,source]=support
                }
            }
        }

        printf "%s",gc >> "gene_cluster_best_annotation_by_source.tsv"

        for(s=1;s<=4;s++){
            source=sources[s]
            item=best_item[gc,source]

            if(item==""){
                printf OFS "NA" OFS "NA" OFS 0 OFS 0 \
                    >> "gene_cluster_best_annotation_by_source.tsv"
            }
            else{
                printf OFS parsed[item SUBSEP "id"] \
                       OFS parsed[item SUBSEP "function"] \
                       OFS best_count[gc,source] \
                       OFS best_support[gc,source] \
                    >> "gene_cluster_best_annotation_by_source.tsv"
            }
        }

        print OFS total_gene[gc] \
            >> "gene_cluster_best_annotation_by_source.tsv"
    }
}
' gene_cluster_gene_annotations.tsv
```

> When multiple annotations have exactly the same support count, the lexicographically smallest complete annotation string is selected as a deterministic tie-breaker. This tie-break has no biological meaning; the complete `gene_cluster_annotation_summary.tsv` should therefore be consulted for biologically important clusters rather than relying exclusively on the best-annotation field.

---

## 13. Merge lineage prevalence and functional annotation

```bash
cd ${PAN}

awk 'BEGIN{FS=OFS="\t"}
NR==FNR {
    if(FNR==1){
        ann_n=NF
        for(i=2;i<=NF;i++) ann_header[i]=$i
        next
    }

    gc=$1
    ann_text=$2
    for(i=3;i<=NF;i++) ann_text=ann_text OFS $i
    ann[gc]=ann_text
    next
}
FNR==1 {
    printf "%s",$0
    for(i=2;i<=ann_n;i++) printf OFS ann_header[i]
    printf "\n"
    next
}
{
    gc=$1
    printf "%s",$0

    if(gc in ann){
        printf OFS ann[gc]
    }
    else{
        for(i=2;i<=ann_n;i++) printf OFS "NA"
    }

    printf "\n"
}
' \
${PAN}/gene_cluster_annotation_analysis/gene_cluster_best_annotation_by_source.tsv \
${PAN}/lineage_frequency_analysis/gene_cluster_lineage_frequency_matrix.tsv \
> ${PAN}/final_gene_cluster_function_frequency_matrix.tsv
```

This file provides one row per gene cluster, the G1–G10 prevalence values, and the best-supported annotation from each retained annotation source.

---

## 14. Lineage-aware gene-cluster classification

### 14.1 Rationale

Lineages contain unequal numbers of genomes. A uniform prevalence threshold (for example, ≥80% in every lineage) would translate into different numbers of tolerated absences in lineages of different sizes. We therefore used predefined lineage-specific minimum counts to designate a gene cluster as **high-presence** within a lineage.

| Lineage | n genomes | High-presence rule | Minimum genomes |
|---|---:|---:|---:|
| G1 | 4 | ≥3/4 | 3 |
| G2 | 6 | ≥5/6 | 5 |
| G3 | 7 | ≥6/7 | 6 |
| G4 | 3 | ≥2/3 | 2 |
| G5 | 3 | ≥2/3 | 2 |
| G6 | 3 | ≥2/3 | 2 |
| G7 | 4 | ≥3/4 | 3 |
| G8 | 2 | ≥1/2 | 1 |
| G9 | 7 | ≥6/7 | 6 |
| G10 | 18 | ≥16/18 | 16 |

These lineage-aware thresholds account for unequal lineage sizes and intentionally permit one missing genome in the three-genome groups (G4–G6) and one missing genome in G8.

### 14.2 Classification rules

#### Core

A gene cluster is classified as `core` when both conditions are satisfied:

1. it reaches the lineage-specific high-presence threshold in **at least 8 of the 10 lineages**; and
2. it is present in at least **45 of 57 genomes** overall.

```text
core:
    high-presence in >=8/10 lineages
    total genome prevalence >= 45/57
```

#### Single-lineage enriched

A gene cluster is classified as `single_lineage_enriched` when:

1. it reaches the high-presence threshold in exactly one lineage; and
2. outside the enriched lineage, it occurs in fewer than 2 genomes; and
3. its outside-lineage frequency is <50%.

```text
single_lineage_enriched:
    high-presence in exactly 1 lineage
    outside enriched lineage: <2 genomes
    outside-lineage frequency <0.5
```

#### Multi-lineage enriched

A gene cluster is classified as `multi_lineage_enriched` when:

1. it reaches the high-presence threshold in 2–5 lineages; and
2. outside the enriched lineages, it occurs in fewer than 2 genomes; and
3. its outside-lineage frequency is <50%.

```text
multi_lineage_enriched:
    high-presence in 2-5 lineages
    outside enriched lineages: <2 genomes
    outside-lineage frequency <0.5
```

#### Accessory

A gene cluster is classified as `accessory` when:

1. it is not classified as core or lineage-enriched; and
2. it occurs in at least **28 of 57 genomes**.

```text
accessory:
    not core
    not lineage-enriched
    total genome prevalence >= 28/57
```

All remaining clusters are retained as `low_prevalence_non_enriched` and are available in the complete output, but are not emphasized in the main functional interpretation.

> The `<50%` outside-frequency condition is retained explicitly as part of the operational classification definition, even though the `<2 outside genomes` requirement is already highly restrictive in this dataset.

### 14.3 Classification using exact genome counts

The following classifier operates directly on the exact lineage count matrix. It does **not** reconstruct counts from rounded prevalence values.

```bash
cd ${PAN}
rm -f gene_cluster_classification/*.tsv

awk 'BEGIN{
    FS=OFS="\t"

    lineage[1]="G1";  lineage[2]="G2";  lineage[3]="G3";  lineage[4]="G4";  lineage[5]="G5";
    lineage[6]="G6";  lineage[7]="G7";  lineage[8]="G8";  lineage[9]="G9";  lineage[10]="G10";

    size[1]=4;  size[2]=6;  size[3]=7;  size[4]=3;  size[5]=3;
    size[6]=3;  size[7]=4;  size[8]=2;  size[9]=7;  size[10]=18;

    high[1]=3; high[2]=5; high[3]=6; high[4]=2; high[5]=2;
    high[6]=2; high[7]=3; high[8]=1; high[9]=6; high[10]=16;

    total_genomes=57
    core_min_total=45
    accessory_min_total=28

    outdir="gene_cluster_classification"

    all_file=outdir "/gene_cluster_classification_all.tsv"
    core_file=outdir "/core_gene_clusters.tsv"
    single_file=outdir "/single_lineage_enriched_gene_clusters.tsv"
    multi_file=outdir "/multi_lineage_enriched_gene_clusters.tsv"
    accessory_file=outdir "/accessory_gene_clusters.tsv"
    low_file=outdir "/low_prevalence_non_enriched_gene_clusters.tsv"
}
function get_outfile(category){
    if(category=="core") return core_file
    if(category=="single_lineage_enriched") return single_file
    if(category=="multi_lineage_enriched") return multi_file
    if(category=="accessory") return accessory_file
    return low_file
}

# First input: best annotations, stored by gene-cluster ID.
NR==FNR {
    if(FNR==1){
        ann_n=NF
        for(j=2;j<=NF;j++) ann_header[j]=$j
        next
    }

    gc=$1
    ann_text=$2
    for(j=3;j<=NF;j++) ann_text=ann_text OFS $j
    annotation[gc]=ann_text
    next
}

# Header of lineage count matrix.
FNR==1 {
    header="gene_cluster_id"

    for(i=1;i<=10;i++){
        header=header OFS lineage[i] "_count" OFS lineage[i] "_frequency"
    }

    for(j=2;j<=ann_n;j++) header=header OFS ann_header[j]

    header=header \
        OFS "category" \
        OFS "enriched_lineages" \
        OFS "number_of_enriched_lineages" \
        OFS "total_present_genomes" \
        OFS "total_frequency" \
        OFS "number_of_present_lineages" \
        OFS "present_lineages" \
        OFS "number_of_high_presence_lineages" \
        OFS "high_presence_lineages" \
        OFS "outside_present_genomes" \
        OFS "outside_total_genomes" \
        OFS "outside_frequency"

    print header > all_file
    print header > core_file
    print header > single_file
    print header > multi_file
    print header > accessory_file
    print header > low_file
    next
}

{
    gc=$1

    delete count
    delete is_high

    total_present=0
    number_of_present_lineages=0
    number_of_high_lineages=0

    present_lineages_text=""
    high_lineages_text=""
    count_freq_text=""

    for(i=1;i<=10;i++){
        count[i]=$(i+1)+0
        freq=count[i]/size[i]

        count_freq_text=count_freq_text OFS count[i] OFS freq
        total_present+=count[i]

        if(count[i]>0){
            number_of_present_lineages++
            if(present_lineages_text!="") present_lineages_text=present_lineages_text ","
            present_lineages_text=present_lineages_text lineage[i]
        }

        if(count[i]>=high[i]){
            is_high[i]=1
            number_of_high_lineages++
            if(high_lineages_text!="") high_lineages_text=high_lineages_text ","
            high_lineages_text=high_lineages_text lineage[i]
        }
        else{
            is_high[i]=0
        }
    }

    if(total_present>total_genomes){
        print "ERROR: gene cluster " gc " is present in >57 genomes" > "/dev/stderr"
        exit 1
    }

    total_frequency=total_present/total_genomes

    outside_present_genomes=0
    outside_total_genomes=0

    for(i=1;i<=10;i++){
        if(is_high[i]==0){
            outside_present_genomes+=count[i]
            outside_total_genomes+=size[i]
        }
    }

    outside_frequency=(outside_total_genomes>0 ? outside_present_genomes/outside_total_genomes : 0)

    category="low_prevalence_non_enriched"
    enriched_lineages_text=""
    number_of_enriched_lineages=0

    if(number_of_high_lineages>=8 && total_present>=core_min_total){
        category="core"
    }
    else if(number_of_high_lineages==1 && outside_present_genomes<2 && outside_frequency<0.5){
        category="single_lineage_enriched"
        enriched_lineages_text=high_lineages_text
        number_of_enriched_lineages=number_of_high_lineages
    }
    else if(number_of_high_lineages>=2 && number_of_high_lineages<=5 && outside_present_genomes<2 && outside_frequency<0.5){
        category="multi_lineage_enriched"
        enriched_lineages_text=high_lineages_text
        number_of_enriched_lineages=number_of_high_lineages
    }
    else if(total_present>=accessory_min_total){
        category="accessory"
    }

    output=gc count_freq_text

    if(gc in annotation){
        output=output OFS annotation[gc]
    }
    else{
        for(j=2;j<=ann_n;j++) output=output OFS "NA"
    }

    output=output \
        OFS category \
        OFS enriched_lineages_text \
        OFS number_of_enriched_lineages \
        OFS total_present \
        OFS total_frequency \
        OFS number_of_present_lineages \
        OFS present_lineages_text \
        OFS number_of_high_lineages \
        OFS high_lineages_text \
        OFS outside_present_genomes \
        OFS outside_total_genomes \
        OFS outside_frequency

    print output >> all_file
    print output >> get_outfile(category)
}
' \
${PAN}/gene_cluster_annotation_analysis/gene_cluster_best_annotation_by_source.tsv \
${PAN}/lineage_frequency_analysis/gene_cluster_lineage_count_matrix.tsv
```

---

## 15. Quality-control checks for the final classification

### 15.1 Count clusters in each category

```bash
for f in ${PAN}/gene_cluster_classification/*.tsv; do
    printf "%s\t" "$(basename "$f")"
    awk 'END{print NR-1}' "$f"
done
```

### 15.2 Verify all core clusters satisfy the stated definition

```bash
awk 'BEGIN{FS="\t"}
NR==1 {
    for(i=1;i<=NF;i++) h[$i]=i
    next
}
{
    if($(h["category"])=="core"){
        if($(h["number_of_high_presence_lineages"])<8 || \
           $(h["total_present_genomes"])<45){
            print "FAILED:",$1
        }
    }
}
' \
${PAN}/gene_cluster_classification/gene_cluster_classification_all.tsv
```

### 15.3 Verify lineage sizes before interpreting enrichment

```bash
cat ${PAN}/lineage_frequency_analysis/lineage_genome_counts.tsv
```

Expected:

```text
lineage n_genomes
G1      4
G2      6
G3      7
G4      3
G5      3
G6      3
G7      4
G8      2
G9      7
G10     18
```

Any deviation should be resolved before the classification output is used in downstream analyses.

---

## 16. Principal output files

| Output | Purpose |
|---|---|
| `final_genome_lineage_HQ_summary.tsv` | Genome quality and phylogenetic placement |
| `genome_name_mapping.tsv` | Original-to-anvi'o-safe genome identifiers |
| `final_genome_list.txt` | Canonical 57-genome pangenome input set |
| `methanoperedens_anvio_pangenomics-GENOMES.db` | anvi'o genomes-storage database |
| `methanoperedens_anvio_pangenomics-PAN.db` | anvi'o pangenome database |
| `gc_genome_gene.tsv` | Gene-cluster membership for individual gene calls |
| `gene_cluster_gene_annotations.tsv` | Gene-cluster membership joined to functional annotations |
| `gene_cluster_genome_lineage.tsv` | Unique gene-cluster × genome × lineage presence table |
| `gene_cluster_lineage_count_matrix.tsv` | Exact G1–G10 genome counts for each gene cluster |
| `gene_cluster_lineage_frequency_matrix.tsv` | G1–G10 prevalence values for each gene cluster |
| `gene_cluster_annotation_summary.tsv` | All annotation alternatives and support values |
| `gene_cluster_best_annotation_by_source.tsv` | Best-supported annotation by functional source |
| `final_gene_cluster_function_frequency_matrix.tsv` | Combined lineage prevalence and annotation table |
| `gene_cluster_classification_all.tsv` | Complete classified pangenome table |
| `core_gene_clusters.tsv` | Core gene clusters |
| `single_lineage_enriched_gene_clusters.tsv` | Single-lineage-enriched clusters |
| `multi_lineage_enriched_gene_clusters.tsv` | Multi-lineage-enriched clusters |
| `accessory_gene_clusters.tsv` | Broadly distributed non-core clusters |
| `low_prevalence_non_enriched_gene_clusters.tsv` | Remaining low-prevalence clusters |

---

## 17. Reproducibility notes

1. **Record exact versions.** Archive the exact anvi'o version and the Pfam, KEGG/KOfam, COG, and CheckM2 database versions used for the final analysis with the repository or analysis metadata.
2. **Freeze the lineage table.** `phylo_lineage_group.tsv` should be treated as a primary input generated from the finalized phylogenetic tree. The final archived version must contain every genome included in the 57-genome pangenome.
3. **Do not use a manual prune list as the analytical source of truth.** A tree-pruning file may still be retained for visualization, but the pangenome input should be derived programmatically from the quality and lineage tables.
4. **Use exact counts for classification.** Gene-cluster categories should be generated from unique genome counts, not from rounded prevalence values.
5. **Treat annotation consensus cautiously.** A gene-cluster-level “best annotation” is a convenience for comparative analysis rather than proof that every member of a homologous cluster has identical biochemical function. Important clusters should be checked using the full annotation-support table, sequence alignment, domain architecture, and, where necessary, targeted phylogenetic analysis.
6. **Interpret small lineages conservatively.** G8 contains only two genomes, and several other groups contain three genomes. Lineage-restricted patterns in these groups should therefore be described as prevalence patterns under the operational thresholds rather than as population-level estimates.

---
