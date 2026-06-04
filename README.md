<img width="1580" height="961" alt="image" src="https://github.com/user-attachments/assets/c17f02d8-5f37-4749-85c9-f71e85474954" /># Methanoperedens_GW_Pangenomics
## 1.配置环境
```bash
mamba create -y -n anvio -c conda-forge -c bioconda anvio-minimal #安装anvio
conda activate anvio
anvi-interactive -v #检查anvio版本
mamba install -y -c bioconda hmmer #anvio-minimal中没有hmmer，后续分析会用到，需要提前安装
mamba install -y -c bioconda diamond #anvio-minimal中没有diamond，后续下载COG数据库会用到，需要提前安装
```
## 2.Anvio分析pangenomic
### 2.1 统一genomes格式
因为Anvio分析需要干净的contig head 所以需要用anvio命令重命名所有的contig
创建文件夹存放clean版本的genomes以及对应的映射report，方便之后找回对应的contig
```bash
mkdir -p /root/1_AOM_GW/Pangenomics/name_mapping_reports
mkdir -p /root/1_AOM_GW/Pangenomics/clean_genomes_for_anvio
```
重命名所有的contig
```bash
for file in /root/1_AOM_GW/genomes/all_genomes/*.fna; do
    name=$(basename "$file" ".fna")
    echo ">>> Processing: $name"
    anvi-script-reformat-fasta "$file" \
        -o /root/1_AOM_GW/Pangenomics/clean_genomes_for_anvio/"$name".fna \
        --simplify-names \
        --min-len 2500 \
        --report-file /root/1_AOM_GW/Pangenomics/name_mapping_reports/"$name"_report.txt \
        > /dev/null 
done
```
### 2.2 建立contig database
在用Anvio聚类分析前需要先把每个文件的contig整理在一个contig database中
```bash
mkdir -p /root/1_AOM_GW/Pangenomics/all_genomes_dbs
for file in /root/1_AOM_GW/Pangenomics/clean_genomes_for_anvio/*.fna; do
    name=$(basename "$file" ".fna")
    echo ">>> Establishing contigs.db for $name..."
    anvi-gen-contigs-database \
        -f "$file" \
        -o /root/1_AOM_GW/Pangenomics/all_genomes_dbs/"$name".db \
        --project-name "$name" \
        --num-threads 12 \
        > /dev/null
done
```
### 2.3 准备anvio pangemomic分析
下载所需的数据库
```bash
anvi-setup-pfams
anvi-setup-kegg-data -T 12
anvi-setup-ncbi-cogs -T 8
```
### 2.4 Anvio分析
```bash
for db in /root/1_AOM_GW/Pangenomics/all_genomes_dbs/*.db; do
    name=$(basename "$db" ".db")
    echo "=================================================="
    echo ">>> Processing $name"
    echo "=================================================="
    anvi-run-pfams \
        -c "$db" \
        --num-threads 12
    anvi-run-kegg-functions \
        -c "$db" \
        --num-threads 12
    anvi-run-ncbi-cogs \
        -c "$db" \
        --num-threads 12
done
```
## 2.5 CheckM2筛选High-quality genomes

为了避免低完整度或高污染MAG影响pangenome分析，需要统一使用CheckM2重新评估所有genomes质量，并仅保留high-quality genomes用于后续Anvio pangenomic分析。

安装CheckM2：

```bash
mamba create -n checkm2 -c bioconda -c conda-forge checkm2 -y

conda activate checkm2
```

下载CheckM2数据库：

```bash
mkdir -p /root/databases/checkm2

checkm2 database \
  --download \
  --path /root/databases/checkm2
```

运行CheckM2：

```bash
mkdir -p /root/1_AOM_GW/genomes/checkm2_results_for_all_genomes

checkm2 predict \
  --input /root/1_AOM_GW/genomes/all_genomes/ \
  --output-directory /root/1_AOM_GW/genomes/checkm2_results_for_all_genomes \
  --database_path /root/databases/checkm2/CheckM2_database/uniref100.KO.1.dmnd \
  --threads 12 \
  --extension fna
```

筛选标准：

```text
Completeness >= 90
Contamination <= 10
```

建立目录：

```bash
mkdir -p /root/1_AOM_GW/Pangenomics/checkm2_HQ_genomes_for_anvio
```
提取High-quality genomes：

```bash
awk -F '\t' '
NR==1 || ($2 >= 90 && $3 <= 10)
' /root/1_AOM_GW/genomes/checkm2_results_for_all_genomes/quality_report.tsv \
> /root/1_AOM_GW/Pangenomics/checkm2_HQ_genomes_for_anvio/checkm2_HQ_genomes_for_anvio.tsv
```

检查筛选结果：

```bash
column -t /root/1_AOM_GW/Pangenomics/checkm2_HQ_genomes_for_anvio/checkm2_HQ_genomes_for_anvio.tsv | less -S
```

统计HQ genomes数量：

```bash
tail -n +2 /root/1_AOM_GW/Pangenomics/checkm2_HQ_genomes_for_anvio/checkm2_HQ_genomes_for_anvio.tsv | wc -l
```

提取对应的Anvio contigs database：

```bash
tail -n +2 /root/1_AOM_GW/Pangenomics/checkm2_HQ_genomes_for_anvio/checkm2_HQ_genomes_for_anvio.tsv | \
cut -f1 | while read genome
do
    cp /root/1_AOM_GW/Pangenomics/all_genomes_dbs/${genome}.db \
       /root/1_AOM_GW/Pangenomics/checkm2_HQ_genomes_for_anvio/
done
```
检查提取结果：

```bash
ls /root/1_AOM_GW/Pangenomics/checkm2_HQ_genomes_for_anvio/*.db | wc -l
```

---

## 2.6 根据系统发育树定义lineage groups

根据GTDB-Tk + IQ-TREE系统发育树结果，对Methanoperedens genomes进行lineage-level分组。

建立metadata：

```bash
nano /root/1_AOM_GW/Pangenomics/phylo_lineage_group.tsv
```
复制
```bash
GCA_014237145   Outgroup
GCA_002926195   Outgroup
GCF_004363215   Outgroup
GCF_000765475   Outgroup
GCA_013572355   Outgroup
GCA_003194445   Outgroup
GCA_026552815   G1
GCA_002839545   G1
GCA_014859785   G1
GCA_047920835   G1
GCA_033549205   G1
GCA_036567605   G2
GCA_902386205   G2
GCA_012026835   G2
GCA_033854095   G2
GCA_021409295   G2
GCA_021409285   G2
GCA_902386085   G2
GCA_027460535   G2
GCA_027460495   G2
GCA_026552855   G3
GCF_900196725   G3
GCA_902386135   G3
GCA_020724545   G3
GCA_002496325   G3
GCF_000685155   G3
GCA_030069165   G3
GCA_026552885   G4
GCA_035288085   G4
GCA_027460465   G4
GCA_902386115   Ungrouped
GCA_963793805   G5
GCA_043729865   G5
C19_concoct.bin.1       G5
GCA_965642175   G5
GCA_018900975   G5
GCA_028717345   G6
GCA_030650845   G6
E14_concoct.bin.71      G6
C21_metabat.bin.14_sub  G6
GCA_043810475   G6
GCA_028679855   G6
GCA_041488735   G6
GCA_041479675   G6
GCA_964431955   G7
C21_metabat.bin.5       G7
GCA_964465515   G7
GCA_027371625   G7
GCA_027460525   G7nano
GCA_027460425   G7
GCA_028715885   Ungrouped
GCA_023249275   G8
GCA_049299995   G8
E6_concoct.bin.74_sub   G8
C21_concoct.bin.43_sub  G8
GCA_023249105   Ungrouped
GCA_902386255   Ungrouped
GCA_027460615   G9
GCA_049690315   G9
GCA_041491305   G9
GCA_041476085   G9
GCA_049303315   G9
GCA_027460605   G9
GCA_041489935   G9
GCA_041494705   G9
GCA_041480985   G9
GCA_026552975   G10
GCA_041648475   G10
GCA_027460585   G10
GCA_026552955   G10
GCA_003104905   G10
GCA_905339155   G10
GCA_030834615   G10
```
## 2.7 整合Lineage与CheckM2结果
生成最终summary：
```bash
awk -F '\t' '
NR==FNR {
    if (FNR == 1) next
    completeness[$1] = $2
    contamination[$1] = $3
    if ($2 >= 90 && $3 <= 10)
        hq[$1] = "YES"
    else
        hq[$1] = "NO"
    next
}
FNR == 1 { next }
{
    genome = $1
    lineage = $2
    if (!(genome in completeness))
        next
    if (lineage == "G1") order=1
    else if (lineage == "G2") order=2
    else if (lineage == "G3") order=3
    else if (lineage == "G4") order=4
    else if (lineage == "G5") order=5
    else if (lineage == "G6") order=6
    else if (lineage == "G7") order=7
    else if (lineage == "G8") order=8
    else if (lineage == "G9") order=9
    else if (lineage == "G10") order=10
    else if (lineage == "Ungrouped") order=11
    else if (lineage == "Outgroup") order=12
    else order=99
    print order "\t" genome "\t" lineage "\t" \
          hq[genome] "\t" \
          completeness[genome] "\t" \
          contamination[genome]
}' \
/root/1_AOM_GW/genomes/checkm2_results_for_all_genomes/quality_report.tsv \
/root/1_AOM_GW/Pangenomics/phylo_lineage_group.tsv \
| sort -k1,1n \
| awk 'BEGIN{
    OFS="\t";
    print "genome","lineage","HQ","Completeness","Contamination"
}
{
    print $2,$3,$4,$5,$6
}' \
> /root/1_AOM_GW/Pangenomics/final_genome_lineage_HQ_summary.tsv
```
检查summary：
```bash
column -t /root/1_AOM_GW/Pangenomics/final_genome_lineage_HQ_summary.tsv | less -S
```
根据final_genome_lineage_HQ_summary中的结果，去掉非HQ，outgroup以及ungrouped的genome，获得所有参与pangenomic分析的genome的phylogenetic placement
```bash
nano /root/1_AOM_GW/Pangenomics/prune.txt
```
复制
```bash
PRUNE
SEPARATOR TAB
DATA
GCA_002839545
GCA_014859785
GCA_026552815
GCA_033549205
GCA_012026835
GCA_021409285
GCA_027460495
GCA_027460535
GCA_036567605
GCA_902386205
GCA_002496325
GCA_020724545
GCA_026552855
GCA_030069165
GCA_902386135
GCF_000685155
GCF_900196725
GCA_026552885
GCA_027460465
GCA_035288085
C19_concoct.bin.1
GCA_043729865
GCA_965642175
E14_concoct.bin.71
GCA_028717345
GCA_030650845
GCA_027460425
GCA_027460525
GCA_964431955
GCA_964465515
E6_concoct.bin.74_sub
GCA_023249275
GCA_041476085
GCA_041480985
GCA_041489935
GCA_041491305
GCA_041494705
GCA_049303315
GCA_049690315
GCA_001317315
GCA_002634415
GCA_003104905
GCA_008933945
GCA_012026795
GCA_019912155
GCA_026552875
GCA_026552925
GCA_026552955
GCA_026552975
GCA_030834615
GCA_041648475
GCA_049301415
GCA_049301735
GCA_902384525
GCA_905339155
GCA_963753595
GCF_002487355
```
prune.txt同时也确定了所有参与pangenomic分析的.db
```bash
mkdir -p /root/1_AOM_GW/Pangenomics/final_genomes_for_anvio_dbs
awk '
BEGIN {data=0}
$1=="DATA" {data=1; next}
data==1 && NF>0 {print $1}
' /root/1_AOM_GW/Pangenomics/prune.txt | while read genome
do
    cp /root/1_AOM_GW/Pangenomics/all_genomes_dbs/${genome}.db \
       /root/1_AOM_GW/Pangenomics/final_genomes_for_anvio_dbs/
done
```
<img width="1155" height="1151" alt="image" src="https://github.com/user-attachments/assets/c24c3b9e-10b1-43e6-aed8-731f71e1829f" />

整理最终需要进行anvio pangenome分析的.db
```bash
cd /root/1_AOM_GW/Pangenomics
echo -e "name\tcontigs_db_path" > final_genomes_for_anvio.txt
for db in /root/1_AOM_GW/Pangenomics/final_genomes_for_anvio_dbs/*.db; do
    name=$(basename "$db" .db)
    echo -e "${name}\t${db}" >> final_genomes_for_anvio.txt
done
```

建立genomes storage database, Anvio要求输出文件必须以下列格式结尾：
```text
-GENOMES.db
```
生成genomes.db的数据库
```bash
anvi-gen-genomes-storage \
    -e final_genomes_for_anvio.txt \
    -o methanoperedens_anvio_pangenomics-GENOMES.db
```
Anvio要求输出文件必须以下列格式结尾：
```text
-GENOMES.db
```
安装Anvio pangenome所需依赖：
```bash
conda activate anvio
mamba install -y -c bioconda -c conda-forge \
    mcl \
    muscle
```
正式运行Anvio Pangenome：
```bash
anvi-pan-genome \
    -g methanoperedens_anvio_pangenomics-GENOMES.db \
    --project-name methanoperedens_anvio_pangenomics \
    --output-dir anvio_final_output \
    --num-threads 12 \
    --mcl-inflation 2 \
    > pangenome.log 2>&1 &
```
查看生成的pangenomic图
```bash
anvi-display-pan \
    -g /root/1_AOM_GW/Pangenomics/methanoperedens_anvio_pangenomics-GENOMES.db \
    -p /root/1_AOM_GW/Pangenomics/anvio_final_output/methanoperedens_pan_anvio_genomics-PAN.db
```
## 3 Post-anvio analysis
### 3.1 gene_cluster + gene_annotation
进一步分析pangeomics数据之前 需要给anvio指定collection，也就是lineage和group的对应关系
首先从之前的tsv文件中提取处anvio能读取的数据格式，储存在另外的txt中
```bash
awk 'BEGIN{FS=OFS="\t"} \
NR>1 && $3=="YES" && $2!="Ungrouped" && $2!="Outgroup" \
{print $1,$2}' \
/root/1_AOM_GW/Pangenomics/final_genome_lineage_HQ_summary.tsv \
> /root/1_AOM_GW/Pangenomics/anvio_final_output/lineage_collection.txt
```
从之前的PAN.db中提取 gene_cluster_id（gene 属于哪个同源基因簇）, genome_name（gene 来自哪个 genome）和 gene_caller_id （gene 在该 genome 的 contigs.db 中的唯一 gene 编号）
```bash
sqlite3 -header -separator $'\t' \
anvio_final_output/methanoperedens_anvio_pangenomics-PAN.db \
"SELECT gene_cluster_id, genome_name, gene_caller_id FROM gene_clusters;" \
> gc_genome_gene.tsv
```
批量导出所有 genome 的 annotation
```bash
cd /root/1_AOM_GW/Pangenomics
mkdir -p all_annotations
for db in final_genomes_for_anvio_dbs/*.db; do
    genome=$(basename "$db" .db)
    echo "Processing $genome"
    sqlite3 -header -separator $'\t' "$db" \
    "SELECT gene_callers_id, source, accession, function FROM gene_functions;" \
    > all_annotations/${genome}_annotations.tsv
done
```
合并所有的annotation到一个总表，先创立表头
```bash
echo -e "genome\tgene_callers_id\tsource\taccession\tfunction" \
> merged_annotations.tsv
```
再把所有的单独的genome annotation合并
```bash
for f in *_annotations.tsv; do
    if [ "$f" = "merged_annotations.tsv" ]; then
        continue
    fi
    genome=$(basename "$f" _annotations.tsv)
    echo "Merging $genome"
    awk -v g="$genome" \
    'BEGIN{FS=OFS="\t"} NR>1 {print g,$0}' \
    "$f" >> merged_annotations.tsv
done
```
因为之前anvio自动会把genome name调整为合法的格式 （如C19_concoct.bin.1 -> C19_concoct_bin_1)，所以这里需要把 mergerd_annotation.tsv 中的genome也对齐 （如C19_concoct.bin.1 -> C19_concoct_bin_1）
```bash
cd /root/1_AOM_GW/Pangenomics/all_annotations
awk 'BEGIN{FS=OFS="\t"}
NR==1{
    print
    next
}
{
    gsub(/\./,"_",$1)
    print
}
' merged_annotations.tsv > temp.tsv && mv temp.tsv merged_annotations.tsv
```
合并gene_cluster_genome_gene_id表（gc_genome_gene.tsv）和 genome annotation 表（merged_annotations.tsv）
```bash
mkdir -p /root/1_AOM_GW/Pangenomics/gene_cluster_annotation_analysis
cd /root/1_AOM_GW/Pangenomics/gene_cluster_annotation_analysis
cp /root/1_AOM_GW/Pangenomics/gc_genome_gene.tsv .
cp /root/1_AOM_GW/Pangenomics/all_annotations/merged_annotations.tsv .
awk 'BEGIN{FS=OFS="\t"}
NR==FNR{
    if(FNR==1) next
    # key = genome + gene_id
    key=$1"\t"$2
    ann[key]=ann[key]";"$3"|"$4"|"$5
    next
}
FNR==1{
    print "gene_cluster_id","genome","gene_caller_id","annotations"
    next
}
{
    key=$2"\t"$3
    if(key in ann){
        print $1,$2,$3,substr(ann[key],2)
    } else {
        print $1,$2,$3,"no_annotation"
    }
}
' \
/root/1_AOM_GW/Pangenomics/all_annotations/merged_annotations.tsv \
/root/1_AOM_GW/Pangenomics/gc_genome_gene.tsv \
> /root/1_AOM_GW/Pangenomics/gene_cluster_annotation_analysis/gene_cluster_gene_annotations.tsv
```
### 3.2 gene_cluster + lineage frequency
#### 3.2.1 提取anvio分析中用到的genome及其系统发育分组（G1-G10）
```bash
awk 'BEGIN{FS=OFS="\t"}
NR==1{
    print "genome","lineage"
    next
}
$3=="YES" && $2!="Ungrouped" && $2!="Outgroup"{
    print $1,$2
}
' /root/1_AOM_GW/Pangenomics/final_genome_lineage_HQ_summary.tsv \
> /root/1_AOM_GW/Pangenomics/lineage_frequency_analysis/genome_lineage.tsv
```
统计每个分组中的genome数量
```bash
awk 'BEGIN{FS=OFS="\t"}
NR>1{
    count[$2]++
}
END{
    print "lineage","n_genomes"

    for(i=1; i<=10; i++){
        lineage="G"i

        if(lineage in count){
            print lineage,count[lineage]
        }
    }
}
' /root/1_AOM_GW/Pangenomics/lineage_frequency_analysis/genome_lineage.tsv \
> /root/1_AOM_GW/Pangenomics/lineage_frequency_analysis/lineage_genome_counts.tsv
```
#### 3.2.2 确定gene cluster对应的gene所在的genome所属的lineage，并删掉同一个gene cluster中同一个genome的gene copies
```bash
(
echo -e "gene_cluster_id\tgenome\tlineage"
awk 'BEGIN{FS=OFS="\t"}
NR==FNR{
    if(FNR==1) next
    lineage[$1]=$2
    next
}
FNR==1{
    next
}
{
    gc=$1
    genome=$2
    if(genome in lineage){
        print gc,genome,lineage[genome]
    }
}
' \
/root/1_AOM_GW/Pangenomics/lineage_frequency_analysis/genome_lineage.tsv \
/root/1_AOM_GW/Pangenomics/gene_cluster_annotation_analysis/gene_cluster_gene_annotations.tsv \
| sort -u
) > /root/1_AOM_GW/Pangenomics/lineage_frequency_analysis/gene_cluster_genome_lineage.tsv
```
#### 3.2.3 对于每一个 gene cluster，统计它在每个 lineage 中出现于多少个 genome 里
```bash
(
echo -e "gene_cluster_id\tlineage\tnumber_of_genomes_with_gene_cluster"
awk 'BEGIN{FS=OFS="\t"}
NR==1{
    next
}
{
    key=$1"\t"$3
    count[key]++
}
END{
    for(k in count){
        print k,count[k]
    }
}
' /root/1_AOM_GW/Pangenomics/lineage_frequency_analysis/gene_cluster_genome_lineage.tsv \
| sort -V
) > /root/1_AOM_GW/Pangenomics/lineage_frequency_analysis/gene_cluster_lineage_counts.tsv
```
#### 3.2.4 计算每个 gene cluster 在每个 lineage 中的 frequency
```bash
awk 'BEGIN{FS=OFS="\t"}
NR==FNR{
    if(FNR==1) next
    total[$1]=$2
    next
}
FNR==1{
    print "gene_cluster_id","lineage","number_of_genomes_with_gene_cluster","number_of_genomes_in_lineage","frequency"
    next
}
{
    lineage=$2
    freq=$3/total[lineage]
    print $1,$2,$3,total[lineage],freq
}
' \
/root/1_AOM_GW/Pangenomics/lineage_frequency_analysis/lineage_genome_counts.tsv \
/root/1_AOM_GW/Pangenomics/lineage_frequency_analysis/gene_cluster_lineage_counts.tsv \
> /root/1_AOM_GW/Pangenomics/lineage_frequency_analysis/gene_cluster_lineage_frequency.tsv
```
把每个lineage中的frequency合并到一起 这样每个gene_cluster都可以看到在每个不同的lineage中的频率
```bash
cd /root/1_AOM_GW/Pangenomics/lineage_frequency_analysis
awk 'BEGIN{
    FS=OFS="\t"
    lineages[1]="G1"
    lineages[2]="G2"
    lineages[3]="G3"
    lineages[4]="G4"
    lineages[5]="G5"
    lineages[6]="G6"
    lineages[7]="G7"
    lineages[8]="G8"
    lineages[9]="G9"
    lineages[10]="G10"
}

NR==1{
    next
}
{
    gc=$1
    lineage=$2
    frequency=$5

    # 保存每个 gene cluster 在每个 lineage 中的 frequency
    freq[gc,lineage]=frequency

    # 保存 gene cluster 出现顺序
    if(!seen_gc[gc]++){
        gc_order[++gc_n]=gc
    }
}
END{
    # 输出 header
    printf "gene_cluster_id"
    for(i=1;i<=10;i++){
        printf OFS lineages[i]
    }
    printf "\n"
    for(i=1;i<=gc_n;i++){
        gc=gc_order[i]
        printf gc
        for(j=1;j<=10;j++){
            lineage=lineages[j]
            key=gc SUBSEP lineage
            if(key in freq){
                printf OFS freq[key]
            }
            else{
                printf OFS 0
            }
        }
        printf "\n"
    }
}
' gene_cluster_lineage_frequency.tsv \
> gene_cluster_lineage_matrix.tsv
```
### 3.2.5
gene_cluster_gene_annotation.tsv包含了每一个pangenomic分析中的gene cluster来自哪个genome，并且对这个gene cluster进行了注释，但是对于相同的gene cluster，因为来自不同的genome所以可能会有部分区别，为了正确比对，我们需要统计每个annotation source给出的annotation，以便之后在lineage-level进行comparative genomic分析的时候，可以判断不同的gene cluster的具体功能
为此，我们将合并两个tsv，第一个（gene_cluster_annotation_summary.tsv)总结gene cluster所有的不同annotation source的不同anntation（包括不同源的，以及同源的不同annotation），第二个（head gene_cluster_best_annotation_by_source.tsv）总结不同源的最probable的annotation
```bash
cd /root/1_AOM_GW/Pangenomics/gene_cluster_annotation_analysis
awk 'BEGIN{
    FS=OFS="\t"
    sources[1]="KOfam"
    sources[2]="COG24_FUNCTION"
    sources[3]="Pfam"
    sources[4]="KEGG_BRITE"
}
NR==1{
    next
}
{
    gc=$1
    annotation_string=$4
    total_gene[gc]++
    if(!(gc in seen_gc)){
        seen_gc[gc]=1
        gc_list[++gc_n]=gc
    }
    n=split(annotation_string, anno_array, ";")
    for(i=1;i<=n;i++){
        item=anno_array[i]
        gsub(/^ +| +$/,"",item)
        if(item==""){
            continue
        }
        split(item, fields, "|")
        source=fields[1]
        accession=fields[2]
        function_text=fields[3]
        # 如果 function 里本身还有 |，全部拼回去
        if(length(fields) > 3){
            for(k=4;k<=length(fields);k++){
                function_text=function_text "|" fields[k]
            }
        }
        if(source=="KOfam" || source=="COG24_FUNCTION" || source=="Pfam" || source=="KEGG_BRITE"){
            clean_item=source "|" accession "|" function_text
            key=gc SUBSEP source SUBSEP clean_item
            count[key]++
            if(!(key in seen_item)){
                seen_item[key]=1
                item_list[gc,source]=item_list[gc,source] SUBSEP clean_item
            }
            id_key=clean_item SUBSEP "id"
            func_key=clean_item SUBSEP "function"
            parsed[id_key]=accession
            parsed[func_key]=function_text
        }
    }
}
END{
    print "gene_cluster_id", \
          "best_KOfam_id","best_KOfam_function","best_KOfam_count","best_KOfam_frequency", \
          "best_COG24_id","best_COG24_function","best_COG24_count","best_COG24_frequency", \
          "best_Pfam_id","best_Pfam_function","best_Pfam_count","best_Pfam_frequency", \
          "best_KEGG_BRITE_id","best_KEGG_BRITE_function","best_KEGG_BRITE_count","best_KEGG_BRITE_frequency", \
          "total_genes_in_gene_cluster" \
          > "gene_cluster_best_annotation_by_source.tsv"
    print "gene_cluster_id","source","annotation_id","annotation_function","annotation_count","total_genes_in_gene_cluster","annotation_frequency" \
          > "gene_cluster_annotation_summary.tsv"
    for(g=1;g<=gc_n;g++){
        gc=gc_list[g]
        for(s=1;s<=4;s++){
            source=sources[s]
            best_item[gc,source]="NA"
            best_count[gc,source]=0
            best_freq[gc,source]=0
            split(item_list[gc,source], items, SUBSEP)
            for(i in items){
                item=items[i]
                if(item==""){
                    continue
                }
                key=gc SUBSEP source SUBSEP item
                c=count[key]
                f=c/total_gene[gc]
                id_key=item SUBSEP "id"
                func_key=item SUBSEP "function"
                print gc,source,parsed[id_key],parsed[func_key],c,total_gene[gc],f \
                      >> "gene_cluster_annotation_summary.tsv"
                if(c > best_count[gc,source]){
                    best_item[gc,source]=item
                    best_count[gc,source]=c
                    best_freq[gc,source]=f
                }
            }
        }

        print gc, \
              parsed[best_item[gc,"KOfam"] SUBSEP "id"],parsed[best_item[gc,"KOfam"] SUBSEP "function"],best_count[gc,"KOfam"],best_freq[gc,"KOfam"], \
              parsed[best_item[gc,"COG24_FUNCTION"] SUBSEP "id"],parsed[best_item[gc,"COG24_FUNCTION"] SUBSEP "function"],best_count[gc,"COG24_FUNCTION"],best_freq[gc,"COG24_FUNCTION"], \
              parsed[best_item[gc,"Pfam"] SUBSEP "id"],parsed[best_item[gc,"Pfam"] SUBSEP "function"],best_count[gc,"Pfam"],best_freq[gc,"Pfam"], \
              parsed[best_item[gc,"KEGG_BRITE"] SUBSEP "id"],parsed[best_item[gc,"KEGG_BRITE"] SUBSEP "function"],best_count[gc,"KEGG_BRITE"],best_freq[gc,"KEGG_BRITE"], \
              total_gene[gc] \
              >> "gene_cluster_best_annotation_by_source.tsv"
    }
}
' gene_cluster_gene_annotations.tsv
```
### 3.2.6 把frequency文件和best_annotation文件合并 使得每个gene_cluster后都有lineage frequency和annotation
```bash
cd /root/1_AOM_GW/Pangenomics
awk 'BEGIN{
    FS=OFS="\t"
}
NR==FNR{
    if(FNR==1){
        ann_n=NF
        for(i=2;i<=NF;i++){
            ann_header[i]=$i
        }
        next
    }
    gc=$1
       ann_text=""
    for(i=2;i<=NF;i++){
        if(i==2){
            ann_text=$i
        }
        else{
            ann_text=ann_text OFS $i
        }
    }
    ann[gc]=ann_text
    next
}
FNR==1{
    printf "%s", $0
    for(i=2;i<=ann_n;i++){
        printf OFS ann_header[i]
    }
    printf "\n"
    next
}
{
    gc=$1
    printf "%s", $0
    if(gc in ann){
        printf OFS ann[gc]
    }
    else{
        for(i=2;i<=ann_n;i++){
            printf OFS "NA"
        }
    }
    printf "\n"
}
' \
> /root/1_AOM_GW/Pangenomics/final_gene_cluster_function_frequency_matrix.tsvtrix.tsv \n_by_source.tsv \
```
# 4 gene cluster分类
## 4.1 Gene cluster classification
Gene clusters were classified based on their presence frequencies across ten phylogenetic lineage groups. Because the number of genomes differed among lineages, lineage-aware high-presence thresholds were used instead of applying a uniform frequency cutoff to all lineages.
The final classification focused on four biologically interpretable categories:
1. `core`
2. `single_lineage_enriched`
3. `multi_lineage_enriched`
4. `accessory`
Gene clusters that did not meet any of these criteria, especially low-prevalence non-enriched clusters, were retained in the complete output table but were not used for the main functional interpretation.
## Lineage-specific high-presence thresholds
A gene cluster was considered highly present within a lineage if it reached the following lineage-specific threshold:
| Lineage | Number of genomes | High-presence threshold | Minimum count |
| ------- | ----------------: | ----------------------: | ------------: |
| G1      |                 4 |                    ≥3/4 |            ≥3 |
| G2      |                 6 |                    ≥5/6 |            ≥5 |
| G3      |                 7 |                    ≥6/7 |            ≥6 |
| G4      |                 3 |                     3/3 |             3 |
| G5      |                 3 |                     3/3 |             3 |
| G6      |                 3 |                     3/3 |             3 |
| G7      |                 4 |                    ≥3/4 |            ≥3 |
| G8      |                 2 |                     2/2 |             2 |
| G9      |                 7 |                    ≥6/7 |            ≥6 |
| G10     |                18 |                  ≥16/18 |           ≥16 |

These thresholds allow limited gene absence in larger lineages, while requiring complete presence in small lineages to avoid over-interpreting sparse genome groups.
## 4.2 Classification criteria
### 4.2.1 Core gene clusters
A gene cluster was classified as `core` if it satisfied both criteria:
1. It reached the high-presence threshold in all ten lineages.
2. It was present in at least 52 of 57 genomes.
In other words, core gene clusters represent broadly conserved genes across the Methanoperedens pangenome.
```text
core:
    high-presence in all 10 lineages
    total presence ≥ 52/57 genomes
```
### 4.2.2 Single-lineage enriched gene clusters
A gene cluster was classified as `single_lineage_enriched` if it satisfied all criteria:
1. It reached the high-presence threshold in only one lineage.
2. Outside the enriched lineage, it occurred in fewer than 2 genomes.
3. Outside the enriched lineage, its total frequency was less than 50%.
This category represents gene clusters that are highly conserved within one lineage but largely absent from all other lineages.
```text
single_lineage_enriched:
    high-presence in exactly 1 lineage
    outside enriched lineage: <2 genomes
    outside enriched lineage: <50% frequency
```
### 4.2.3 Multi-lineage enriched gene clusters
A gene cluster was classified as `multi_lineage_enriched` if it satisfied all criteria:
1. It reached the high-presence threshold in 2 to 5 lineages.
2. Outside the enriched lineages, it occurred in fewer than 2 genomes.
3. Outside the enriched lineages, its total frequency was less than 50%.
This category represents gene clusters shared by a subset of lineages, potentially reflecting common ecological or metabolic adaptations among those lineages.
```text
multi_lineage_enriched:
    high-presence in 2–5 lineages
    outside enriched lineages: <2 genomes
    outside enriched lineages: <50% frequency
```
### 4.2.4 Accessory gene clusters
A gene cluster was classified as `accessory` if it satisfied all criteria:
1. It was not classified as `core`.
2. It was not classified as `single_lineage_enriched`.
3. It was not classified as `multi_lineage_enriched`.
4. It was present in at least 28 of 57 genomes.
This category represents broadly distributed but non-core gene clusters that may contribute to functional variation among lineages.
```text
accessory:
    not core
    not single_lineage_enriched
    not multi_lineage_enriched
    total presence ≥ 28/57 genomes
```
## Biological interpretation
The classification was designed to prioritize gene clusters with potential ecological and evolutionary relevance.
* `core` gene clusters represent conserved functions shared across Methanoperedens lineages.
* `single_lineage_enriched` gene clusters may indicate lineage-specific adaptation.
* `multi_lineage_enriched` gene clusters may indicate shared adaptive strategies among subsets of lineages.
* `accessory` gene clusters represent broadly distributed but variable functions that are not strictly conserved across all lineages.
Low-prevalence non-enriched gene clusters were not emphasized in the main analysis, as they may reflect genome incompleteness, assembly-specific genes, fragmented genes, or low-confidence accessory variation.




rm -f gene_cluster_classification/*.tsv
awk 'BEGIN{
    FS=OFS="\t"

    lineage[1]="G1";  lineage[2]="G2";  lineage[3]="G3";  lineage[4]="G4";  lineage[5]="G5";
    lineage[6]="G6";  lineage[7]="G7";  lineage[8]="G8";  lineage[9]="G9";  lineage[10]="G10";

    size[1]=4;  size[2]=6;  size[3]=7;  size[4]=3;  size[5]=3;
    size[6]=3;  size[7]=4;  size[8]=2;  size[9]=7;  size[10]=18;

    high[1]=3; high[2]=5; high[3]=6; high[4]=2; high[5]=2;
    high[6]=2; high[7]=3; high[8]=1; high[9]=6; high[10]=16;

    total_genomes=57;
    core_min_total=45;
    accessory_min_total=28;

    outdir="gene_cluster_classification";

    all_file=outdir"/gene_cluster_classification_all.tsv";
    core_file=outdir"/core_gene_clusters.tsv";
    single_file=outdir"/single_lineage_enriched_gene_clusters.tsv";
    multi_file=outdir"/multi_lineage_enriched_gene_clusters.tsv";
    accessory_file=outdir"/accessory_gene_clusters.tsv";
    low_file=outdir"/low_prevalence_non_enriched_gene_clusters.tsv";
}
function freq_to_count(freq,n,c){
    if(freq=="" || freq=="NA" || freq=="NaN"){
        return 0
    }
    c=int(freq*n+0.5)
    if(c<0){c=0}
    if(c>n){c=n}
    return c
}
function get_outfile(category){
    if(category=="core"){return core_file}
    else if(category=="single_lineage_enriched"){return single_file}
    else if(category=="multi_lineage_enriched"){return multi_file}
    else if(category=="accessory"){return accessory_file}
    else{return low_file}
}
NR==1{
    extra_header=""

    for(i=1;i<=10;i++){
        extra_header=extra_header OFS lineage[i]"_count"
    }

    extra_header=extra_header \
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

    header=$0 extra_header

    print header > all_file
    print header > core_file
    print header > single_file
    print header > multi_file
    print header > accessory_file
    print header > low_file

    next
}
NR>1{
    delete count
    delete is_high

    total_present=0
    number_of_present_lineages=0
    number_of_high_lineages=0

    present_lineages_text=""
    high_lineages_text=""
    count_string=""

    for(i=1;i<=10;i++){
        freq_col=i+1
        count[i]=freq_to_count($freq_col,size[i])
        count_string=count_string OFS count[i]
        total_present+=count[i]

        if(count[i]>0){
            number_of_present_lineages++
            if(present_lineages_text!=""){
                present_lineages_text=present_lineages_text ","
            }
            present_lineages_text=present_lineages_text lineage[i]
        }

        if(count[i]>=high[i]){
            is_high[i]=1
            number_of_high_lineages++
            if(high_lineages_text!=""){
                high_lineages_text=high_lineages_text ","
            }
            high_lineages_text=high_lineages_text lineage[i]
        }
        else{
            is_high[i]=0
        }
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

    if(outside_total_genomes>0){
        outside_frequency=outside_present_genomes/outside_total_genomes
    }
    else{
        outside_frequency=0
    }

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
    else{
        category="low_prevalence_non_enriched"
    }

    extra=count_string \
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

    output_line=$0 extra

    print output_line >> all_file
    print output_line >> get_outfile(category)
}' final_gene_cluster_function_frequency_matrix.tsv






