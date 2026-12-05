# DSI Pipeline

NGS analysis pipeline for Ion Proton / Illumina data (FASTQ).

## Versions
- `v1.0/` — DSI 1.0.8.0
- `v1.2/` — DSI 1.2.8.1

## Usage
```
perl <version>/DSI_<version>.pl \
  -i fq_list -d fastq_dir -b BedFile -t Data \
  [-o output_dir] [-n process_number] [-auto]
```

## Options
- `-i <file>` FASTQ list (tab-separated): `IonXpress_003_R_*.fastq  probe1,probe2,...`
- `-d <dir>` FASTQ directory
- `-o <folder>` output directory
- `-b <bedfile>` bed file for on-target calculation
- `-q <int>` min avg qual for VarScan
- `-n <int>` max parallel samples
- `-a <dir>` all-sample results dir for analysis
- `-t <char>` sequencing time (machine learning data)
- `-c` enable cutadapt step
- `-autoP` probe analysis only
- `-autoV` varscan analysis only
- `-autoF` fusion analysis only
- `-h/-help` print help

## Analysis Modules
- Quality control (FastQC) and read trimming (cutadapt)
- Alignment (bwa/bowtie2) and BAM processing (samtools/picard)
- Variant calling (VarScan): SNV/Indel
- Probe/amplicon analysis and on-target metrics
- MSI (microsatellite instability) analysis
- Fusion detection
- Reporting (LaTeX/PDF)

## Software
FastQC 0.11.5, iTools 0.16, bwa 0.7.13, picard 2.9.4, VarScan 2.3, cutadapt 1.14, samtools 1.5, Python 3.6, bowtie2 2.3.2, bowtie 1.1.2, R 3.4.0, TeX Live 2017
"