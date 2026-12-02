################################################################################
# Script Name: Malaria / Plasmodium Genomics & Variant Calling Pipeline
# Description: End-to-end command log covering ENA sample retrieval, read
#              decontamination (Hostile) and trimming (fastp), variant calling
#              (fastq2matrix), coverage profiling (mosdepth), joint VCF merging
#              and filtering/annotation (bcftools), GC/telomere windowing
#              (bedtools), and utility checks (file movement, BGZF truncation
#              checks, BAM/BAI verification, BLAST, and DimSum PCA).
# Notes:       Contains mixed CLI/Bash, R, and Python snippets from pipeline
#              runs and scratch notes. Commands are kept as-is without edits.
################################################################################

##################################################
# STEP 1: Obtaining samples from ENA 
##################################################

# activate env
conda activate fastq2matrix

# make a directory to put outputs in/Users/lsh2503196/Downloads/ena-file-downloader/ena-file-downloader.jar
mkdir ~/knowlesi/malaysia

#only keep illumina data
# Extracting knowlesi samples from the project off ENA instead of downloading data to Mac
# Done by getting a 'copy c url request' from ENA - study accession = PRJNA1066389
# -n +2 means: “start printing from line 2 onward” to remove headers and go straight to samples
# cut = splits each line into fields, -f1 = keep only the first column as only want accession (samples)
curl -X POST -H "Content-Type: application/x-www-form-urlencoded" -d 'result=read_run&query=study_accession%3D%22PRJNA1066389%22&fields=run_accession%2Cexperiment_title%2Cstudy_accession&format=tsv' "https://www.ebi.ac.uk/ena/portal/api/search" | tail -n +2 | cut -f1 > /mnt/storage9/amemon/knowlesi/Samples/malaysia2025_borneo/malaysia2025_ids.txt

head samples.txt # checking it looks ok
wc -l samples.txt # checking theres 89 lines (same as on ENA)

#do for each samples.txt file e.g. samples1_5.txt, samples6_10.txt etc
bash samples1_5.sh

cat /mnt/storage9/amemon/malariae/fastq/ENAids.txt | xargs -n 1 -P 10 -I {} bash downloadena.sh {}

##################################################
# STEP 2: Cleaning and Variant Calling
##################################################

# Check for adaptor content with fastqc
fastqc *.fastq.gz -o fastqc_results # check htmls in folder for warnings or failures in adepter content (can ignore GC content)

# Change samples1_5.txt new txt file for each batch e.g. samples6_10.txt etc
# Decontaminate and clean files using Hostile
cat /mnt/storage9/amemon/knowlesi/Samples/anna_151/broken_ids.txt| xargs -I {} -P 10 sh -c "hostile clean --fastq1 /mnt/storage9/amemon/knowlesi/Samples/anna_151/fastq/{}_1.fastq.gz --fastq2 /mnt/storage9/amemon/knowlesi/Samples/anna_151/fastq/{}_2.fastq.gz" 

# Remove adaptors (fastq2matrix env)
cat /mnt/storage9/amemon/knowlesi/Samples/anna_IDs_150.txt| xargs -I {} -P 10 sh -c "fastp -i /mnt/storage9/amemon/knowlesi/Samples/anna_151/hostile/{}_1.clean_1.fastq.gz -I /mnt/storage9/amemon/knowlesi/Samples/anna_151/hostile/{}_2.clean_2.fastq.gz -o /mnt/storage9/amemon/knowlesi/Samples/anna_151/trim/{}_1.trimmed.fastq.gz  -O /mnt/storage9/amemon/knowlesi/Samples/anna_151/trim/{}_2.trimmed.fastq.gz"

# Variant calling (f2m env)
cat /mnt/storage9/amemon/knowlesi/Samples/anna_IDs_150.txt | \
xargs -n 1 -P 8 -I {} sh -c '
python /mnt/storage9/amemon/fastq2matrix/scripts/fastq2vcf.py all \
  --read1 /mnt/storage9/amemon/knowlesi/Samples/anna_151/trim/{}_1.trimmed.fastq.gz \
  --read2 /mnt/storage9/amemon/knowlesi/Samples/anna_151/trim/{}_2.trimmed.fastq.gz \
  --ref /mnt/storage9/amemon/knowlesi/reference/strain_A1_H.1.Icor.fasta \
  --prefix {} \
  --threads 10 \
  --bqsr-vcf /mnt/storage9/amemon/knowlesi/reference/Pk_database_training_snps_indels.vcf.gz \
  --cram
'

##################################################
# STEP 3: Check coverage
##################################################

#coverage calculation using mosdepth tool: knowlesi
cat /mnt/storage9/amemon/knowlesi/Samples/anna_IDs_150.txt| xargs -I {} -P 10 sh -c "mosdepth -n --fast-mode --by 500 {} /mnt/storage9/amemon/knowlesi/Samples/anna_150/variant_call/{}.bqsr.cram --fasta /mnt/storage9/amemon/knowlesi/reference/strain_A1_H.1.Icor.fasta"
#coverage: malariae
cat /mnt/storage9/amemon/malariae/bams/sample_id.txt | \
xargs -I {} -P 10 sh -c '
mosdepth -n --fast-mode --by 500 {} /mnt/storage9/amemon/malariae/bams/{}.bqsr.bam --fasta /mnt/storage9/amemon/malariae/reference/PmUG01.fasta'

#optional: visualise coverage from mosdepth output
Rscript P.F.Master/code/coverage/parse_mosdepth.R

#create excel of coverage results
Rscript /mnt/storage9/amemon/scripts/coveragesummary_Excel.r #create a txt file with sample IDs with desired coverage (e.g. >80x)

Rscript /mnt/storage9/amemon/knowlesi/Samples/malaysia2025_borneo/P.F.Master/code/coverage/parse_mosdepth_coverage.R
awk -F',' 'NR > 1 && $2 >= 80 {print $1}' /mnt/storage9/amemon/knowlesi/Samples/anna_150/mosdepth/coverage_percentage.csv > /mnt/storage9/amemon/knowlesi/Samples/anna_150/mosdepth/high_coverage_ids.txt

##################################################
# STEP 4: Merge VCFs and Filtering
##################################################

#merge high coverage VCFs for joint variant calling
/mnt/storage9/amemon/fastq2matrix/scripts/merge_vcfs.py all \
    --sample-file /mnt/storage9/amemon/knowlesi/Samples/TOTAL_80cov.txt \
    --prefix 80cov \
    --ref /mnt/storage9/amemon/knowlesi/reference/strain_A1_H.1.Icor.fasta \
    --vcf-dir "/mnt/storage9/amemon/knowlesi/Samples/variant_call" \
    --threads 10

#filtering joint vcf - this annotates it too
/mnt/storage9/amemon/scripts/filter_merged_vcf_notrainingsnps.py \
  --merged-file "/mnt/storage9/amemon/knowlesi/Samples/merge_vcfs/80cov.2026_06_26.genotyped.vcf.gz" \
  --prefix pk.in.2026_26_06.filt \
  --ref "/mnt/storage9/amemon/knowlesi/reference/strain_A1_H.1.Icor.fasta" \
  --include-region /mnt/storage9/amemon/knowlesi/reference/strain_A1_H.1.Icor.all.bed \
  --vqslod 2 \
  --missing-sample-cutoff 0.4 \
  --cutoff-mix-GT 0.8 \
  --gff-file /mnt/storage9/amemon/knowlesi/reference/strain_A1_H.1.Icor.coding.region.gff \
  --threads 8

  #use /mnt/storage9/amemon/fastq2matrix/scripts/filter_merged_vcf.py when u have trainingsnps
  /mnt/storage9/amemon/fastq2matrix/scripts/filter_merged_vcf.py \
  --bqsr-vcf /mnt/storage9/amemon/knowlesi/reference/Pk_database_training_snps_indels.vcf.gz \
  --merged-file "/mnt/storage9/amemon/knowlesi/Samples/merge_vcfs/80cov.2026_06_26.genotyped.vcf.gz" \
  --prefix pk.2026_26_06.filt \
  --ref "/mnt/storage9/amemon/knowlesi/reference/strain_A1_H.1.Icor.fasta" \
  --include-region /mnt/storage9/amemon/knowlesi/reference/strain_A1_H.1.Icor.all.bed \
  --vqslod 2 \
  --missing-sample-cutoff 0.4 \
  --cutoff-mix-GT 0.8 \
  --gff-file /mnt/storage9/amemon/knowlesi/reference/strain_A1_H.1.Icor.coding.region.gff \
  --threads 8

#remove sic var genes etc - for knowlesi at least
bcftools view \
  -T ^/mnt/storage9/amemon/knowlesi/reference/strain_A1_H.1.Icor.PIR.KIR.SICAvar.bed \
  /mnt/storage9/amemon/knowlesi/80merged/80knowlesi.2025_12_01.filt.csq.bi.GT.miss0.4.vqslod.filt.snps.vcf.gz \
  -Oz -o 80knowlesi_noSICvar.2025_12_01.filt.csq.bi.GT.miss0.4.vqslod.filt.snps.vcf.gz

bcftools index 80knowlesi_noSICvar.2025_12_01.filt.csq.bi.GT.miss0.4.vqslod.filt.snps.vcf.gz

#check annotation has worked - if returns nothing, then there are no bcsq annotations
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%BCSQ\n' /mnt/storage9/amemon/knowlesi/80merged/80knowlesi.2025_12_01.filt.csq.bi.GT.miss0.4.vqslod.filt.snps.vcf.gz | grep -v "\.$" | head

#run annotation manually
# Run bcftools csq to add annotations
cd /mnt/storage9/amemon/knowlesi/80merged

bcftools csq -f /mnt/storage9/amemon/knowlesi/reference/strain_A1_H.1.Icor.fasta -g /mnt/storage9/amemon/knowlesi/reference/strain_A1_H.1.Icor.coding.region.gff \
  /mnt/storage9/amemon/knowlesi/80merged/80knowlesi_noSICvar.2025_12_01.filt.csq.bi.GT.miss0.4.vqslod.filt.snps.vcf.gz \
  -Oz -o /mnt/storage9/amemon/knowlesi/80merged/annotated80knowlesi_noSICvar.2025_12_01.filt.csq.bi.GT.miss0.4.vqslod.filt.snps.vcf.gz

# Index it
bcftools index /mnt/storage9/amemon/knowlesi/80merged/annotated80knowlesi_noSICvar.2025_12_01.filt.csq.bi.GT.miss0.4.vqslod.filt.snps.vcf.gz

bcftools index /mnt/storage9/amemon/Pow/f2m_vcf/pow.2026_02_29.filt.GT.miss0.4.vqslod.filt.snps.vcf.gz

##################################################
# STEP 5: GC Content & Telomere Estimation
##################################################

# estimate GC content to look for telomeres
cd /mnt/storage9/amemon/knowlesi/gc_telomere

cut -f1,2 /mnt/storage9/amemon/knowlesi/gc_telomere/PvivaxP01.genome.fasta.fai > PvP01.genome

#pv
bedtools makewindows -g PvP01.genome -w 500 > PvP01.windows.bed #chose window size & make bed file

bedtools nuc -fi /mnt/storage9/amemon/knowlesi/gc_telomere/PvivaxP01.genome.fasta -bed /mnt/storage9/amemon/knowlesi/gc_telomere/gc_content/PvP01.windows.bed > PvP01.gc.txt  #estimate gc content 

python /mnt/storage9/amemon/knowlesi/gc_telomere/gc_vis.py

##################################################
# STEP 6: Downstream Analysis (PCA & BLAST)
##################################################
plink \
  --vcf "/mnt/storage9/amemon/knowlesi/P47/NEW/snps.vcf.gz" \
  --distance square \
  --double-id \
  --allow-extra-chr \
  --out pca

dimsum \
--workdir /mnt/storage9/amemon/knowlesi/80merged/PCA \
--metadata /mnt/storage9/amemon/knowlesi/80merged/PCA/80merged_metadata.clean.csv \
--prefix pca

blastn -query knowlesi_P47_trimmed.fa -db /mnt/storage9/amemon/knowlesi/P47/vivax/ref_Sal1.fa \
-out blast_check.tsv -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore"

##################################################
# STEP 7: File Management, Verification & Notes
##################################################

#mv files
src="/mnt/storage9/amemon/knowlesi/fastq"
dest="/mnt/storage9/amemon/knowlesi/allvcfs"

find "$src" -maxdepth 1 -type f \( \
    -name "*.g.vcf.gz" -o \
    -name "*.g.vcf.gz.tbi" -o \
    -name "*.g.vcf.gz.validated" \
\) -exec mv -t "$dest" {} +

mv /mnt/storage9/amemon/knowlesi/malaysia2025/new_calls24_10_25/*.regions.bed.gz.csi /mnt/storage9/amemon/knowlesi/malaysia2025

find /mnt/storage9/amemon/knowlesi/P47/P47_fastas -type f -name "*.P47.fasta" | wc -l

mv /mnt/storage9/amemon/knowlesi/malaysia2025/*regions.bed* /mnt/storage9/amemon/knowlesi/mosdepth/

ls /mnt/storage9/amemon/knowlesi/malaysia2025 | cut -d'.' -f1 | sort -u > /mnt/storage9/amemon/knowlesi/totalsample_ids.txt

ls /mnt/storage9/amemon/knowlesi/Samples/fastq_cram | wc -l

# CHECKING FOR TRUNCATED FILES
truncated_file="truncated_vcfs.txt"
> "$truncated_file"  # empty the file if it exists

# loop through all .vcf.gz files
for f in *.g.vcf.gz; do
    # try to view last 10 lines; capture stderr
    error=$(bcftools view "$f" -H 2>&1 | tail -n 10)
    
    # check if there was an error indicating truncation
    if echo "$error" | grep -q -e "No BGZF EOF marker" -e "Failed to read BGZF block"; then
        echo "$f" >> "$truncated_file"
        echo "Truncated: $f"
    fi
done

echo "Done. Truncated files listed in $truncated_file"

while IFS= read -r id || [ -n "$id" ]; do
    [ -z "$id" ] && continue
    
    # Updated paths matching where the files actually landed
    file1="/mnt/storage9/amemon/knowlesi/Samples/variant_call/bams/${id}.bqsr.bam.bai"
    
    if [ ! -f "$file1" ]; then
        echo "❌ Missing R1 for ID: $id"
    else
        echo "✅ Found: $id"
    fi
    
done < /mnt/storage9/amemon/knowlesi/Samples/TOTAL_80cov.txt

df = pd.read_csv("/mnt/storage9/amemon/vivax/dellycall/filtered/genotypes.pass.tsv", sep="\t")

df.to_xlsx("/mnt/storage9/amemon/vivax/dellycall/filtered/genotypes.pass.xlsx", index=False)

cd ~/DimSum
git init
git add .
git commit -m "Initial commit: DimSum package with launch_dimsum()"