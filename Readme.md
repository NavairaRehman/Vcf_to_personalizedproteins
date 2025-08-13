
# Data Pipeline for PIONEER – VCF to Personalized Proteins

This pipeline converts **VCF** files into **personalized protein sequences** for PIONEER using `bcftools` and `vcf2prot`.

## 1. Install Requirements

```bash
sudo apt update
sudo apt install bcftools samtools
```

## 2. Download Annotation Files

**GFF3 annotation (GRCh37, Ensembl release 87):**

```bash
wget https://ftp.ensembl.org/pub/grch37/current/gff3/homo_sapiens/Homo_sapiens.GRCh37.87.chr.gff3.gz
```

**Reference genome (FASTA):**

```bash
wget https://ftp.ensembl.org/pub/grch37/current/fasta/homo_sapiens/dna/Homo_sapiens.GRCh37.dna.primary_assembly.fa.gz
gunzip Homo_sapiens.GRCh37.dna.primary_assembly.fa.gz
mv Homo_sapiens.GRCh37.dna.primary_assembly.fa GRCh37.primary_assembly.genome.fa
```

**Index the FASTA:**

```bash
samtools faidx GRCh37.primary_assembly.genome.fa
```

These files are required for annotating VCFs before generating personalized protein sequences.

---

## 3. Run the Data Pipeline

Execute the following script:

```bash
./run_datapipeline.sh <vcf_input_dir> <annot_output_dir> [work_dir]
```

**Inputs:**

* `vcf_input_dir` – Directory containing input VCF files.
* `annot_output_dir` – Directory to store annotated VCFs.
* `work_dir` *(optional)* – Working directory (defaults to current).

**Outputs:**

* Annotated VCF files in `<annot_output_dir>`.
* Extracted ENST transcript IDs (`enst_ids.txt`) in `<work_dir>`.
* Reference FASTA for `vcf2prot` in `<work_dir>`.

**Pipeline steps:**

1. Annotates all VCFs with `bcftools csq` (`bcf_annotation_bulk.sh`).
2. Extracts transcript IDs (`extract_enst.sh`).
3. Builds reference FASTA for protein translation (`build_ref_fasta.py`).

Once this step is complete, proceed to the **`vcf2prot`** folder and follow its README for converting the annotated data into personalized protein sequences.