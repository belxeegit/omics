# Pipeline RNA-Seq: análisis de expresión diferencial en TNBC

Análisis de Datos Ómicos — Máster en Bioinformática, Universidad de Murcia  
Mónica Zapata Hernández · Juan José Belchí Navarro  
Marzo 2026

## Descripción

Pipeline Nextflow DSL2 para el análisis de expresión diferencial entre tejido tumoral
TNBC y tejido mamario normal adyacente (GSE58135). Replica el análisis realizado en
Galaxy Europe usando los mismos parámetros y versiones de herramientas.

**Herramientas:** Falco → Trimmomatic → HISAT2 → Samtools → featureCounts → DESeq2  
**Gestor de contenedores:** Singularity (disponible en Dayhoff)  
**Ejecutor:** SLURM (servidor Dayhoff, UMU)

## Estructura

```
.
├── main.nf                  # Pipeline principal (Nextflow DSL2)
├── nextflow.config          # Configuración SLURM + Singularity
├── bin/
│   └── deseq2_analysis.R   # Script R para análisis DESeq2
└── data/
    └── coldata.csv          # Metadatos de muestras (condición tumor/normal)
```

Los archivos de referencia (genoma, GTF, índices HISAT2) no se incluyen por su tamaño
y deben prepararse según las instrucciones de abajo.

## Requisitos

- Nextflow >= 22.10
- Singularity >= 3.7.0 (disponible en Dayhoff: `module load singularity/3.7.0`)
- Acceso al servidor Dayhoff con cuenta en la cola SLURM

## Instalación de Nextflow en Dayhoff

El servidor Dayhoff incluye Java 11 por defecto, pero Nextflow requiere Java 17 o
superior. Es necesario instalar Java 17 en el directorio home sin permisos de
administrador antes de instalar Nextflow.

```bash
# 1. Descargar Java 17 en el home (sin sudo)
wget https://download.java.net/java/GA/jdk17.0.2/dfd4a8d0985749f896bed50d7138ee7f/8/GPL/openjdk-17.0.2_linux-x64_bin.tar.gz

# 2. Descomprimir
tar -xzf openjdk-17.0.2_linux-x64_bin.tar.gz -C ~/

# 3. Configurar variables de entorno (permanente)
echo 'export JAVA_HOME=~/jdk-17.0.2' >> ~/.bashrc
echo 'export JAVA_CMD=$JAVA_HOME/bin/java' >> ~/.bashrc
echo 'export PATH=$JAVA_HOME/bin:~/bin:$PATH' >> ~/.bashrc
source ~/.bashrc

# 4. Verificar Java
java -version
# Debe mostrar: openjdk version "17.0.2"

# 5. Instalar Nextflow
curl -s https://get.nextflow.io | bash
mkdir -p ~/bin && mv nextflow ~/bin/

# 6. Verificar Nextflow
nextflow -version
```

## Preparación de archivos de referencia

```bash
mkdir -p ref/hisat2_index

# Genoma GRCh37/hg19
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_19/GRCh37.p13.genome.fa.gz
gunzip GRCh37.p13.genome.fa.gz
mv GRCh37.p13.genome.fa ref/genome.fa

# Anotación GENCODE v19
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_19/gencode.v19.annotation.gtf.gz
gunzip gencode.v19.annotation.gtf.gz
mv gencode.v19.annotation.gtf ref/

# Adaptadores Trimmomatic
wget https://raw.githubusercontent.com/timflutre/trimmomatic/master/adapters/TruSeq3-PE.fa \
     -O ref/TruSeq3-PE.fa

# Construir índices HISAT2 (requiere HISAT2 instalado o usar el contenedor)
module load singularity/3.7.0
singularity exec docker://quay.io/biocontainers/hisat2:2.2.1--h87f3376_4 \
    hisat2-build -p 8 ref/genome.fa ref/hisat2_index/genome
```

## Ejecución en Dayhoff

```bash
# 1. Cargar Singularity
module load singularity/3.7.0

# 2. Colocar los FASTQ en data/ con el formato SRR_{1,2}.fastq.gz
#    Ejemplo: data/SRR1313168_1.fastq.gz  data/SRR1313168_2.fastq.gz

# 3. Lanzar el pipeline
nextflow run main.nf -profile dayhoff

# 4. Reanudar si se interrumpe
nextflow run main.nf -profile dayhoff -resume
```

## Resultados

```
results/
├── 01_falco/              QC datos crudos
├── 02_trimmomatic/        Lecturas preprocesadas + logs
├── 03_falco_trimmed/      QC post-trimming
├── 04_hisat2/             BAM + logs de alineamiento
├── 05_bam/                BAM ordenados e indexados
├── 06_featurecounts/      Tabla de conteos (counts.txt)
├── 07_deseq2/             DESeq2_results.txt + DESeq2_QC_plots.pdf
├── pipeline_report.html   Informe de ejecución Nextflow
└── pipeline_timeline.html Cronograma del pipeline
```

## Enlace al historial de Galaxy Europe

El análisis equivalente realizado en Galaxy Europe está disponible en:
**[Añadir URL del historial público de Galaxy aquí]**
