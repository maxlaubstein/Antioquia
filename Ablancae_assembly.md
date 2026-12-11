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
  slurm_account: 'edwards_lab' #only change I have to make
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
