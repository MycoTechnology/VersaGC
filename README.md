======== VersaGC IS UNDER CONSTRUCTION ========

# VersaGC: VersaGC: targeted local assembly-based gap closure across known genomic variant loci

VersaGC is a tool for resolving the real genomic sequence across known small or structural variant breakends.

Targeted local assembly is used to generate contiguous sequences from Illumina short read WGS data within a user-defined window around the variant start/end coordinates. Gap closure is determined using a combination spanning-alignment check and coverage evaluation. A variety of mechanistic flags are reported to describe complex variants and suggest manual user review if necessary.

## Installation

### Dependencies

VersaGC requires SPAdes, minimap2, and samtools to be installed and accessible via your system environment e.g. `$PATH`.

Additionally, the `pysam` python library is required and can be installed via `pip install pysam` or `conda install -c bioconda pysam`.

VersaGC was developed in Python 3.10, compatibility with other versions is untested.

### Obtaining VersaGC

Currently, VersaGC consists solely of two python scripts which can be obtained by downloading them individually or cloning this repository. A bioconda package will be included in a future release.

## Running VersaGC

### Input
VersaGC takes as input the following:
	1.) A variant call file in `VCF` format produced by an upstream structural/short variant or SNP calling tool
	2.) A reference genome assembly in `FASTA` format
	3.) Sorted, indexed Illumina short read WGS alignments in `BAM` format aligned to the reference assembly used for variant calling analysis

If the input VCF was generated using [CLOVE](https://github.com/PapenfussLab/clove), supporting evidence for each variant will be included in VersaGC's output.

### Invocation
VersaGS's two python scripts are called as follows:

```
python3 local_assembly_<version>.py [-h] --vcf VCF --bam BAM --reference REFERENCE
                             --outdir OUTDIR [--window WINDOW]
                             [--threads THREADS]
                             [--pass-only | --no-pass-only]
```

```
python3 evaluate_closure_<version>.py [-h] --bam BAM --vcf VCF [--outdir OUTDIR]
                               --eff-windows EFF_WINDOWS [--window WINDOW]
                               [--flank FLANK] [--max-gap MAX_GAP]
                               [--threshold THRESHOLD] [--report REPORT]
                               [--multimap-threshold MULTIMAP_THRESHOLD] [-v]
```


Note that the `--eff-windows` and `--bam` input files for `evaluate_closure_<version>.py` are output files from `local_assembly_<version>.py`. 
