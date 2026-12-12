# Assembling a reference genome for <i> Atlapetes blancae </i>.

## Set-up:
```
#where I'm working
cd /n/holylfs06/LABS/edwards_lab/Lab/maxlaubstein/Antioquia/Ablancae_assembly

#set-up Harvard Informatics HiFiasm pipeline:
git clone https://github.com/harvardinformatics/pacbio_hifi_assembly.git
cd pacbio_hifi_assembly/
conda activate snakemake
```

## Configuring Sample Data:
```
nano config/config.yaml
##############################
# Variables you need to change
##############################

#Change "sampleA", "sampleB" to the output naming prefix for your assemblies (e.g. species name)
#For the "hifi", "nanopore" etc. fields, if multiple read files put path to reads as comma separated list
#"hifi" XOR "nanopore"
#If using HiC, must have both hic1 and hic2
#If don't have relevant data types, REMOVE that line 
samples:
  atlBla_18251:
    hifi: ["/n/holylfs06/LABS/edwards_lab/Lab/maxlaubstein/Antioquia/1_B01/hifi_reads/m84147_251201_210716_s2.hifi_reads.bc1002.bam"]
    readFileType: "bam"
    hic1: "/n/holylfs06/LABS/edwards_lab/Lab/maxlaubstein/Antioquia/Atlapetes_HiC/HiC_Pilot_2_S1_L002_R1_001.fastq.gz"
    hic2: "/n/holylfs06/LABS/edwards_lab/Lab/maxlaubstein/Antioquia/Atlapetes_HiC/HiC_Pilot_2_S1_L002_R2_001.fastq.gz"

#Optional: for running BUSCO using compleasm, specify a lineage (defaults to eukaryota)
#Note: sample IDs must match the IDs above!
busco:
  atlBla_18251: "aves"


#Variables you DON'T need to change:
#Output naming:
intermediate_outdir: "results/intermediate_files"
hifi_outdir: "results/hifiasm_output_RAW"
assem_outdir: "results/assembly"
```

## Configuring Resources:
```
nano profiles/slurm/config.yaml
executor: slurm
jobs: 100

default-resources:
  slurm_account: 'edwards_lab' # I changed this

set-threads:
  bam2fastq: 1
  read_qc: 4
  adapterfilt: 4
  hifiasm: 20 # and this (20 --> 
  gfa_to_fasta: 1
  rename_contig: 1
  quast: 4
  busco: 4
  meryl_count: 4
  merqury: 4
  contig_lengths: 1
  qc_report: 1

set-resources:
  bam2fastq:
    nodes: 1
    tasks: 1
    cpus_per_task: 1
    mem_mb: 36000
    runtime: "72h"
  combineFastq:
    nodes: 1
    tasks: 1
    cpus_per_task: 1
    mem_mb: 36000
    runtime: "72h"
  read_qc:
    nodes: 1
    tasks: 1
    cpus_per_task: 4
    mem_mb: 8000
    runtime: "12h"
  adapterfilt:
    nodes: 1
    tasks: 1
    cpus_per_task: 4
    mem_mb: 36000
    runtime: "72h"
  hifiasm:
    nodes: 1
    tasks: 1
    cpus_per_task: 32 # and this (20 --> 32)
    mem_mb: 150000 # and this (100000 --> 150000)
    runtime: "2d" # and this (1d --> 2d)
...
...
...
...
...
```

## Dry run:
```
cd workflow/
snakemake --dry-run  -p --cores 32 --set-threads hifiasm=32 --configfile ../config/config.yaml -s Snakefile
```

## Write to scratch
Because intermediate files are large, I want to write everything to scratch, then just copy back the final assemblies that I need. I do this by symlinking the results in `/n/holylfs06/LABS/edwards_lab/Lab/maxlaubstein/Antioquia/Ablancae_assembly/pacbio_hifi_assembly/workflow/results` to scratch:
```
mkdir -p /n/netscratch/edwards_lab/Lab/maxlaubstein/Ablancae_assembly_results
ln -s /n/netscratch/edwards_lab/Lab/maxlaubstein/Ablancae_assembly_results results
ls -ld results
```

## Run!:

``` run_local.sbatch```:
```
#!/bin/bash
#SBATCH --job-name=atlBla_asm
#SBATCH --partition=shared
#SBATCH --time=3-00:00:00
#SBATCH --mem=160G
#SBATCH --cpus-per-task=32
#SBATCH --output=pipe_local.%j.out
#SBATCH --error=pipe_local.%j.out

set +u; source ~/.bashrc; conda activate snakemake; set -u
cd /n/holylfs06/LABS/edwards_lab/Lab/maxlaubstein/Antioquia/Ablancae_assembly/pacbio_hifi_assembly/workflow

snakemake \
  --use-conda \
  --rerun-incomplete \
  --latency-wait 60 \
  --cores 32 \
  --resources mem_mb=155000 \
  --set-threads hifiasm=32 \
  --configfile ../config/config.yaml \
  -s Snakefile
```

```
sbatch run_local.sbatch
```

## Copy the final results from Scratch:
```
cd /n/holylfs06/LABS/edwards_lab/Lab/maxlaubstein/Antioquia/Ablancae_assembly
mkdir -p final
cp pacbio_hifi_assembly/workflow/results/assembly/*.fa final/
cp pacbio_hifi_assembly/workflow/results/atlBla_18251.qc_report.html final/
cp -r pacbio_hifi_assembly/workflow/results/assembly_qc pacbio_hifi_assembly/workflow/results/read_qc pacbio_hifi_assembly/workflow/results/versions final/
cp pacbio_hifi_assembly/workflow/logs/atlBla_18251.hifiasm.out final/
ls -lh final/
```

## Run GenomeScope:
```
salloc -p shared -t 1:00:00 --mem=16G -c 4
mamba activate genomescope

cd /n/netscratch/edwards_lab/Lab/maxlaubstein/Ablancae_assembly_results/assembly_qc
meryl histogram atlBla_18251.reads.k31.meryl > atlBla_18251.k31.hist
genomescope2 -i atlBla_18251.k31.hist -o genomescope_out -k 31 -p 2 -n atlBla_18251
```

```genomescope_out/atlBla_18251_summary.txt```:

```
GenomeScope version 2.0
input file = atlBla_18251.k31.hist
output directory = genomescope_out
p = 2
k = 31
name prefix = atlBla_18251

property                      min               max
Homozygous (aa)               99.334%           99.3544%
Heterozygous (ab)             0.645615%         0.666041%
Genome Haploid Length         1,210,075,624 bp  1,211,898,986 bp
Genome Repeat Length          256,467,828 bp    256,854,278 bp
Genome Unique Length          953,607,796 bp    955,044,708 bp
Model Fit                     77.2442%          97.973%
Read Error Rate               0.0707287%        0.0707287%
```
