# DSI Pipeline

NGS analysis pipeline for Ion Proton / Illumina data (FASTQ input).

## Versions
| Dir | Version |
|-----|---------|
| `v1.0/` | DSI 1.0.8.0 |
| `v1.2/` | DSI 1.2.8.1 |

## Quick Start
```bash
perl v1.2/DSI_1.2.8.1.pl \
  -i fq_list -d fastq_dir -b BedFile -t Data \
  -o output_dir -n 4
```

## Options
| Flag | Description |
|------|-------------|
| `-i <file>` | FASTQ list (tab-separated): `IonXpress_003_R_*.fastq  probe1,probe2,...` |
| `-d <dir>` | FASTQ directory |
| `-o <folder>` | Output directory |
| `-b <bedfile>` | Bed file for on-target calculation |
| `-q <int>` | Min avg qual for VarScan |
| `-n <int>` | Max parallel samples |
| `-a <dir>` | All-sample results dir for analysis |
| `-t <char>` | Sequencing time (machine learning data) |
| `-c` | Enable cutadapt step |
| `-autoP` | Probe analysis only |
| `-autoV` | VarScan analysis only |
| `-autoF` | Fusion analysis only |
| `-h/-help` | Print help |

## Analysis Modules
1. QC & trimming — FastQC, cutadapt
2. Alignment — bwa / bowtie2; BAM processing — samtools, picard
3. Variant calling — VarScan (SNV/Indel)
4. Probe/amplicon & on-target metrics
5. MSI (microsatellite instability)
6. Fusion detection
7. Reporting — LaTeX/PDF

## Software
FastQC 0.11.5, iTools 0.16, bwa 0.7.13, picard 2.9.4, VarScan 2.3, cutadapt 1.14, samtools 1.5, Python 3.6, bowtie2 2.3.2, bowtie 1.1.2, R 3.4.0, TeX Live 2017

## References
- Li H. (2013) Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. arXiv:1303.3997
- Koboldt D.C. et al. (2012) VarScan 2: somatic mutation and copy number alteration discovery. Bioinformatics 28(2):258-260
- Martin M. (2011) Cutadapt removes adapter sequences from high-throughput sequencing reads. EMBnet.journal 17(1):10-12
- Andrews S. (2010) FastQC: a quality control tool for high throughput sequence data
- Langmead B. & Salzberg S.L. (2012) Fast gapped-read alignment with Bowtie 2. Nature Methods 9:357-359
