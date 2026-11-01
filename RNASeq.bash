#!/usr/bin/env bash
set -euo pipefail

export PATH="/Users/romainliefferinckx/micromamba/envs/bioinfo/bin:$PATH"

echo "Chemin de kallisto : $(which kallisto)"

# Suite de votre script (téléchargement, indexation, quantification...)
wget -nc https://ftp.ensembl.org/pub/release-110/fasta/homo_sapiens/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz
kallisto index -i Human_Transcriptome.idx Homo_sapiens.GRCh38.cdna.all.fa.gz
rm Homo_sapiens.GRCh38.cdna.all.fa.gz


# ... (reste de votre script avec vos échantillons SRR)
# Créer les dossiers de sortie
mkdir -p kallisto_logs kallisto_quant fastp_reports


# 2. Boucler sur VOS 8 identifiants SRR (issus de SraRunTable.csv)
for ID in SRR12850830 SRR12850831 SRR12850832 SRR12850833 SRR12850834 SRR12850835 SRR12850836 SRR12850840 SRR12850841 SRR12850843 SRR12850844 SRR12850845 SRR12850846 SRR12850847 SRR12850848
do 
    echo "Processing ${ID}"
  
    # Téléchargement des 500 000 premiers reads (ou supprimez -X 500000 si vous voulez tout télécharger)
    parallel-fastq-dump --sra-id ${ID} --threads 4 --outdir . --gzip --split-files -X 500000 
    
    # Contrôle qualité et trimming avec fastp (adapté au single-end : ${ID}_1.fastq.gz ou ${ID}.fastq.gz selon le nom généré)
    # Vérifiez le nom exact du fichier fastq généré par parallel-fastq-dump (souvent ${ID}_1.fastq.gz en single-end)
    fastp \
      -i ${ID}_1.fastq.gz \
      -o ${ID}_trimmed.fastq.gz \
      --length_required 30 \
      --qualified_quality_phred 15 \
      --unqualified_percent_limit 40 \
      --cut_tail --cut_tail_mean_quality 15 \
      --html fastp_reports/${ID}.fastp.html \
      --json fastp_reports/${ID}_fastp.json
  
    mkdir -p ${ID}_quant

    # Quantification Kallisto pour du SINGLE-END (pas de -l/-s obligatoires comme en paired-end)
    kallisto quant \
      -i Human_Transcriptome.idx \
      --single -l 200 -s 20 \
      -o ${ID}_quant \
      ${ID}_trimmed.fastq.gz \
      &> kallisto_logs/${ID}_kallisto.log

    # Rassembler les résultats dans le dossier partagé kallisto_quant/
    mv ${ID}_quant/abundance.tsv kallisto_quant/${ID}_abundance.tsv
    rm -r ${ID}_quant
    
    # Nettoyage des fichiers temporaires
    rm *.fastq.gz
    
done

# Générer le rapport global MultiQC
multiqc .
