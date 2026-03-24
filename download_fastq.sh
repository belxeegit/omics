#!/bin/bash
cd ~/rnaseq_tnbc/nextflow_pipeline_v2/data
for SRR in SRR1313168 SRR1313170 SRR1313171 SRR1313216 SRR1313223 SRR1313225; do
    echo "Descargando $SRR..."
    fasterq-dump $SRR --split-files --threads 4
    gzip ${SRR}_1.fastq ${SRR}_2.fastq
    echo "$SRR completado"
done
echo "Todos los FASTQs descargados"
