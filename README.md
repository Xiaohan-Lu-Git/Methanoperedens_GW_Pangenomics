# Methanoperedens_GW_Pangenomics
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
