---
title: "Code for the manuscript Improved Genotype Inference Reveals Cis- and Trans-Driven Variation in the Loss-of-Heterozygosity Rates in Yeast"
author: "Michael Overton"
output: html_notebook
---

<!--########################################################################-->
# LOH detection and analyses
The LOH detection and analysis pipeline is structured in two major sections:

## hybridCall
Produces reconciled genotypes after reference-symmetric mapping and calling. 
- a shell-based set of scripts
- downloads read data for parent and end-point clones, renames and trims reads where necessary
- constructs the pair of parental reference sequences
- aligns and calls variants against each reference 
- reconciles genotypes between parental call sets

The programatic structure of hybridCall relies on three main directories: 
project, code, and applications. The project directory is structured as follows:

(P1 = Parent 1 strain name, P2 = Parent 2 strain name)

```
projDir/
    references/
        construction/
            reads/
                P1/
                P2/
            alignments/
                P1/
                P2/
            variants
                P1/
                P2/
        final/
    reads/
    alignments/
        P1/
        P2/
    variants
        P1/
        P2/

```

# 00 Create the project and directory structure

The first step in executing this pipeline is to create the requred directories and meta-files. To do this, 
the script "00a_initialize_project.sh" is run with the following options:
```
-s [computing system, arbitrary character string]
-p [project name, character string]
-b [path to base directory LOH_methods/]
-a [path to directory with required software]
-c [path to directory LOH_methods/code/, where this code is stored]
-t [name of reference type strain, default S288C]
-O [name of Parent 1 strain (e.g. BY)]
-T [name of Parent 2 strain (e.g. RM)]
````

The script will create a project directory in the base directory, create a "sysparams.txt" file to 
store directory information, construct the remaining directory structure, and create a "sysvars.sh"
that stores the locations of the applications required for the pipeline. Before running this script, 
the following steps must be completed:

Install the required applications in the application directory:
- rclone
- SRA toolkit
- Trimmomatic
- Fast QC
- Java JVM v1.8
- GATK v4.0+
- mummer v4.0+

Place the Hybrid Call folder in the [code] directory.

Once these steps are complete, run 00a_initialize_project.sh with the following options.
```
    -s operating system ("tscc" for TSCC remote cluster or "other" for any other OS)
    -p project name
    -b base directory (directory in which to create project)
    -a application directory (where the required applications, such as bwa and GATK, are located)
    -c code directory (where the Hybrid Call scripts are located)
    -t Type reference strain name
    -O Parent 1 strain name
    -T Parent 2 strain name
```

# 00a Running hybridCall scripts

The following shell objects are required to run the scripts:

```
opSys=slurm
baseDir=XXX/LOH_methods
appDir=${baseDir}/bin
codeDir=${baseDir}/code/hybridCall

proj=Overton
projDir=${baseDir}/experiments/${proj}
typeRef=S288C
P1=BY
P2=RM
line=all
plan_fn=expIDs_lineageIDs.csv
```

The script
```
00_run_scripts_slurm.sh
```
is the central script that has code to run all others. It was designed to run on the TSCC at UCSD. It should be possible to modify this script to run on any computing setup.

```
00a_initialize project.sh
```
Creates the directories and locates the required programs.

```
00b_initialize project.sh
```
Creates the shell objects needed to run the rest of the scripts

# 01 Obtain sequencing reads/contigs for each parent and all samples

Before processing the parental and sample sequences, they need to be placed 
into their respective directories. The parental sequences need to be placed 
into the {project}/references/construction/reads/{parent name}/ directory and 
the sample reads into the {project}/reads/ directory. You can either manually 
place them into the appropriate folder or download them from the NCBI SRA 
repository using SRA toolkit. 

To use SRA toolkit, place a .txt file containing the NCBI Accession IDs separated 
by new lines into the {project}/metadata directory. Then, run 
"01_download_SRA_reads.sh" with the paramters:
-A file with accession IDs
-C SRA cache directory (*./references/construction/reads/sra_cache/ -or- #./reads/sra_cache/)
-O output directory (*./references/construction/reads/{parent name}/ -or- #./reads/ -or- ^./reads/raw)
<blockquote> 
    * Parent directories
    # Sample directories
    ^ If reads will require trimming
</blockquote>


# 02 Read pre-processing

Read file names are often long and unintuitive. Therefore, a renaming script, "02a_rename_fastq.sh" 
is included. This script takes in a comma-separated value file with each line containing an 
[oldName, newName] pair, and a directory in which the read files are located. The script will 
search for pairs of files that match the oldName and rename the files {newName}_R1.fastq and 
{newName}_R2.fastq.

Often, the ends of sequencing reads contain adapter sequences and/or low-quality base calls and must 
be trimmed. This is achieved with the "02b_trim_reads.sh" script, which runs the reads through 
Trimmomatic. The script takes in the input reads file (either a single-end read file or pair of 
paired-end read files), an option for single-end (SE) or paired-end (PE), the output directory,
and all of the options for Trimmomatic (see manual).

# 03 Construct parental reference sequences

Place the Type strain reference sequence must be placed into the {project}/references/final/{Type name}/
directory.

Once the parent reads/contigs and Type reference sequence are placed in their directories, run either
"construct_refSeq.sh" or "construct_refSeq_contigs.sh" depending on the type of input sequences. 

# 04 Sample read alignment and variant calling

Once the parental reference sequences have been constructed and the sample reads are prepared,
alignment and variant calling can be carried out with "02_align_and_call.sh".

# 05 Genotype pooled families and apply basic filtering

After each clone has been genotyped with GATK HaplotypeCaller, the resulting .VCF files across a family are merged and final genotypes are assigned with GenotypeGVCFs by running "03_combineAndCall_gVCFs.sh". 

Variants are filtered according to GATK best-practices hard filtering with "04_filter_variants.sh".

VCF files are converted to .RData format with "05_00_VCFto RData.sh", which calls the script "05_00_VCFto RData.R".

# 06 Reconcile calls between reference-specific callsets

Run "05_reconcile_callsets.sh" (or "05_reconcile_singleRef.sh") to get final set of genotypes. This script calls the R scripts "05b_reconcile_callsets.R" (or "05b_reconcile_singleRef.R") and "05a_reconcile_functions.R" and outputs the final genotype call table object SNPs_merge_finalGT object (not the most precise name, but it is engraned in the code so was not changed) as a .RData file.

# 07 Heterozygous call filtering

To filter dubious heterozygous calls, the beta binomial model needs to be trained. Run "06a_train_het_model.R" on the Overton genotype data. This outputs a .RData file with the model parameters.
"06_filter_het_calls.sh" calls on "06_filter_het_calls.R" and uses the model parameters to filter heterozgyous calls in the 

# 08 Final output

The final output of hybridCall is a .RData file containing the genotype data across all clones in a MA family, after either single- or dual-reference mapping and genotyping. The LOH_event_analyses pipeline operates on the SNPs_merge_finalGT object, so its .RData file must be present in the experiments/'experiment'/data/int directory.
