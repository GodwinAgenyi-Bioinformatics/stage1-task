1. Data Preparation
# Create project directory and navigate into it
mkdir project && cd project

# Download sequence data (original script contained >100 isolates)
wget https://raw.githubusercontent.com/HackBio-Internship/2025_project_collection/refs/heads/main/SA_Polony_100_download.sh

# Limit dataset to 50 isolates for testing
head -n 101 SA_Polony_100_download.sh > Polony_50_download.sh
bash Polony_50_download.sh

# Organize raw FASTQ reads into a dedicated folder
mkdir rawfiles
mv *.fastq.gz rawfiles/
 
2. Data Quality Control and Processing
Script: data_qcp.sh

# Quality check of raw reads 
#!/bin/bash
mkdir qc report
fastqc rawfiles/*.fastq.gz -o qcreport 
# Aggregate QC results into a single report
multiqc qcreport/ -o multiqc_report      
 
Script: trim.sh

## Data trimming 
#!/bin/bash
mkdir -p qc_reads

# Loop through paired-end FASTQ files and run FASTP for trimming
for R1 in rawfiles/*_1.fastq.gz; do
    R2="${R1/_1.fastq.gz/_2.fastq.gz}"
    SAMPLE=$(basename "$R1" | cut -d'_' -f1)
    echo "Processing sample: $SAMPLE"
    fastp \
      -i "$R1" \                            
      -I "$R2" \                                  
      -o "qc_reads/${SAMPLE}_1.fastq.gz" \       
      -O "qc_reads/${SAMPLE}_2.fastq.gz" \  
      --html "qc_reads/${SAMPLE}_fastp.html"     
done
 
3. De novo Genome Assembly and Evaluation
High-quality reads were assembled into genomes using SPAdes, and assemblies were assessed using QUAST for quality metrics such as N50 and contig count.

Genome assembly with SPAdes (script: assembly.sh)

#!/bin/bash
mkdir assembly

for R1 in qc_reads/*_1.fastq.gz; do
    R2="${R1/_1.fastq.gz/_2.fastq.gz}"
    SAMPLE="${R1%%_*}"
    echo "Assembling sample: $SAMPLE"
    spades.py \
      -1 "$R1" \                              
      -2 "$R2" \                                 
      -o "/assembly/${SAMPLE}" \                  
      --phred-offset 33                           # Phred encoding quality score
done
 
Assembly evaluation with QUAST (script: quastreport.sh)

#!/bin/bash
mkdir -p quast_results

# Loop through each assembled sample
for sample in assembly/*; do
    if [ -f "$sample/contigs.fasta" ]; then
        sample_name=$(basename "$sample")
        echo "Running QUAST on $sample_name ..."
        quast.py "$sample/contigs.fasta" -o "quast_results/${sample_name}"
    fi
done
 
4. Organism Identification via Blast using Nt database
Script:blasttest.sh

#!/bin/bash
ASSEMBLY_DIR="./assembly"
BLAST_DIR="./blast"
mkdir -p "$BLAST_DIR"

REPRESENTATIVE_ASSEMBLY=$(find "$ASSEMBLY_DIR" -name "contigs.fasta" | head -1)

if [[ -z "$REPRESENTATIVE_ASSEMBLY" ]]; then
    echo "Error: No assemblies found. Run assembly script first."
    exit 1
fi

SAMPLE_NAME=$(basename $(dirname "$REPRESENTATIVE_ASSEMBLY"))
echo "Using representative sample: $SAMPLE_NAME"

# first contig for BLAST
head -n 200 "$REPRESENTATIVE_ASSEMBLY" > "$BLAST_DIR/representative_contig.fasta"

echo "Running BLAST against NCBI nt database (this may take a few minutes)..."
blastn \
    -query "$BLAST_DIR/representative_contig.fasta" \
    -db nt \
    -remote \
    -outfmt "6 std stitle" \
    -max_target_seqs 5 \
    -evalue 1e-50 \
    -out "$BLAST_DIR/blast_identification_results.tsv"

echo "BLAST complete. Top hits:"
echo "----------------------------------------"
awk -F'\t' '{printf "%-60s %-6s %-6s %-10s\n", $13, $3, $4, $11}' "$BLAST_DIR/blast_identification_results.tsv" | head -5
echo "------
 
5. AMR and Virulence Gene Profiling
To identify antimicrobial resistance (AMR) genes and virulence/toxin factors, Abricate was run on the assemblies against the CARD (AMR) and VFDB (virulence factor) databases. Script: abricate_amr_toxin.sh

#!/bin/bash
mkdir -p AMR_test VFDB_test AMR_test/summary VFDB_test/summary

# Loop through assemblies 
for asm in $(find assembly/*/contigs.fasta | head -10); do
    sample=$(basename $(dirname "$asm"))
    echo "Processing $sample"

    # AMR gene identification using CARD database
    abricate --db card "$asm" > AMR_test/${sample}_amr.tab

    # Virulence gene identification using VFDB
    abricate --db vfdb "$asm" > VFDB_test/${sample}_vfdb.tab
done

echo "Generating summary tables using abricate --summary"

# Generate summary reports for AMR and virulence profiles
abricate --summary AMR_test/*.tab > AMR_test/summary/amr_summary.tsv
abricate --summary VFDB_test/*.tab > VFDB_test/summary/vfdb_summary.tsv

echo "Done! Summary tables created:"
echo "  - AMR (CARD): AMR_test/summary/amr_summary.tsv"
echo "  - Virulence (VFDB): VFDB_test/summary/vfdb_summary.tsv"
