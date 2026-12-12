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
snakemake --dry-run --profile ../profiles/slurm --configfile ../config/config.yaml -s Snakefile
```

## Write to scratch
Because intermediate files are large, I want to write everything to scratch, then just copy back the final assemblies that I need. I do this by symlinking the results in `/n/holylfs06/LABS/edwards_lab/Lab/maxlaubstein/Antioquia/Ablancae_assembly/pacbio_hifi_assembly/workflow/results` to scratch:
```
mkdir -p /n/netscratch/edwards_lab/Lab/maxlaubstein/Ablancae_assembly_results
ln -s /n/netscratch/edwards_lab/Lab/maxlaubstein/Ablancae_assembly_results results
ls -ld results
```

## SBATCH Submission Script:
The HiFiasm pipeline comes with `workflow/run_pipe.sh` which I made some tweaks to look like:
```
#!/bin/bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

# Activate python and your previously installed snakemake conda environment
set +u; source ~/.bashrc; conda activate snakemake; set -u

# Set env variable with path to the Cannon snakemake config for auto partition selection
SMK_PART_CFG="/n/holylfs05/LABS/informatics/Everyone/internal-share/cannon-snakemake-cfg/cannon-snakemake.yml"

# Run pipeline using desired resources set in ../profiles/slurm and sample info in ../config/config.yaml
snakemake \
    --use-conda \
    --rerun-incomplete \
    --latency-wait 60 \
    --slurm-partition-config "$SMK_PART_CFG" \
    --workflow-profile ../profiles/slurm \
    --configfile ../config/config.yaml \
    -s Snakefile \
    "$@"
```

I use this `run_controller.sbatch` script to submit and run with SBATCH:

```
cat > run_controller.sbatch << 'EOF'
#!/bin/bash
#SBATCH --job-name=asm_controller
#SBATCH --partition=shared
#SBATCH --time=3-00:00:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --output=pipe.%j.out
#SBATCH --error=pipe.%j.out

cd /n/holylfs06/LABS/edwards_lab/Lab/maxlaubstein/Antioquia/Ablancae_assembly/pacbio_hifi_assembly/workflow
bash run_pipe.sh
EOF
```

# Run it!
```
sbatch run_controller.sbatch
```
