# Multi-format File Integrity Checker

`ingestionQC_stdin.sh` is a Bash script that performs lightweight integrity, format and submission compliance checks on genomic data files during EGA ingestion. It processes files directly from standard input (STDIN), without creating a complete intermediate copy of the input file.

## Purpose

- Identify unreadable, corrupted or incorrectly formatted genomic data files early in the ingestion process.
- Check compliance with EGA-specific submission requirements.
- Verify consistency between VCF sample identifiers and registered sample metadata.
- Reduce the risk of downstream processing failures and provide actionable feedback to submitters and developers.

## How it works

1. Receives the file content through STDIN, together with the file extension and submission mode (RUN or ANALYSIS).
2. Decompresses FASTQ or VCF input when required.
3. Performs format-specific validation:
   - **FASTQ:** Format validation using `fastQValidator`.
   - **BAM:** Header, alignment status, coordinate sorting (when aligned) and human reference detection.
   - **CRAM:** Header, reference MD5 tags, alignment status, coordinate sorting and human reference detection.
   - **VCF:** Format validation and sample metadata comparison.
4. Uses `tee -p` to run independent checks in parallel for BAM, CRAM and VCF.
5. Collects the results and returns one final status line per file.

## Supported file types

### 1. FASTQ (`.fastq`, `.fq`, `.fastq.gz`, `.fq.gz`, `.fastq.bz2`, `.fq.bz2`)

- Must be submitted as a **RUN**.
- Decompresses the input stream when necessary and checks for empty input.
- Passes the stream to `fastQValidator` to detect formatting errors, with sequence identifier checking disabled (`--disableSeqIDCheck`).
- No explicit record limit is applied to FASTQ validation by the script.

### 2. BAM (`.bam`)

- Can be submitted as either a **RUN** or an **ANALYSIS**, irrespective of alignment status.
- Uses `samtools` to check header readability and the presence of `@SQ` reference sequence entries.
- Inspects up to **100,000,000 alignment records** by default to detect primary mapped alignments. Records flagged as unmapped (`0x4`), secondary (`0x100`) or supplementary (`0x800`) are excluded from this detection.
- Requires `SO:coordinate` in the header if primary mapped alignments are detected. Otherwise, the sorting check is bypassed.
- Uses `refgenDetector` to require identification of the species as *Homo sapiens*. Identification of a specific reference genome assembly is not mandatory.

### 3. CRAM (`.cram`)

- Must be submitted as an **ANALYSIS**.
- Uses `samtools` to check header readability and the presence of `@SQ` reference sequence entries.
- Requires a reference MD5 (`M5`) tag on every `@SQ` entry.
- Inspects up to **100,000,000 alignment records** by default and requires at least one primary mapped alignment to be detected.
- Requires `SO:coordinate` in the header for aligned CRAM files.
- Uses `refgenDetector` to require identification of the species as *Homo sapiens*.

### 4. VCF (`.vcf`, `.vcf.gz`, `.vcf.bz2`)

- Must be submitted as an **ANALYSIS**.
- Uses `VCFX_validator` to check the VCF header and up to the first **1,000,000 variant records** by default for format and specification compliance.
- Extracts sample identifiers from the VCF header using `bcftools query -l`.
- If the VCF contains samples, checks that every sample identifier is present in the metadata CSV supplied with `-s`.
- Reads allowed sample identifiers from the first three columns of the CSV, excluding the header row.
- Reports up to 20 unmatched sample identifiers and, if there are more, the total number of unmatched identifiers.
- VCF files containing no samples (sites-only VCFs) are valid and bypass the sample metadata comparison. Format validation still applies.

## Dependencies

| Tool | Purpose |
| --- | --- |
| Bash >= 4 | Script execution, arrays and process substitution |
| GNU coreutils and standard command-line utilities (`cat`, `tee`, `awk`, `grep`, `sed`, `sort`, `mktemp`, `head`, `paste`, `tr`, `xargs`, `gunzip`, `bunzip2`) | Stream processing, decompression and message handling |
| [`fastQValidator`](https://github.com/statgen/fastqvalidator) | FASTQ validation |
| [`samtools`](https://www.htslib.org/) | BAM/CRAM header and alignment inspection |
| [`refgenDetector`](https://github.com/EGA-archive/refgenDetector) | Species and reference genome identification |
| [`bcftools`](https://www.htslib.org/) | Extraction of VCF sample identifiers |
| [`VCFX_validator`](https://ieeta-pt.github.io/VCFX/installation/) | VCF format validation |

Ensure the tools required for the input format are available on your `$PATH`. Use Bash and GNU-compatible `tee -p`.

## Usage

Make the script executable:

```bash
chmod +x ingestionQC_stdin.sh
```

### Command-line options

| Option | Description |
| --- | --- |
| `-r`, `--run` | RUN submission mode |
| `-a`, `--analysis` | ANALYSIS submission mode |
| `-e`, `--extension EXT` | Required file extension, without the leading dot (e.g. `bam` or `vcf.gz`) |
| `-f`, `--file NAME` | Display name used in the output (default: `STDIN`) |
| `-s`, `--samples FILE` | Metadata CSV; required only for VCF files containing samples |
| `-h`, `--help` | Display usage information |

Select one submission mode and provide the file content through STDIN. The `-f` argument is a display name, not the input file path.

### Example commands

```bash
# FASTQ
cat sample.fastq.gz | ./ingestionQC_stdin.sh -r -e fastq.gz -f sample.fastq.gz

# BAM (either mode is accepted)
cat sample.bam | ./ingestionQC_stdin.sh -a -e bam -f sample.bam

# CRAM
cat sample.cram | ./ingestionQC_stdin.sh -a -e cram -f sample.cram

# VCF containing samples
cat variants.vcf.gz | ./ingestionQC_stdin.sh -a -e vcf.gz -f variants.vcf.gz -s samples.csv

# Sites-only VCF
cat sites.vcf.gz | ./ingestionQC_stdin.sh -a -e vcf.gz -f sites.vcf.gz
```

### Configurable record limits

| Environment variable | Default | Description |
| --- | ---: | --- |
| `BAM_RECORDS` | 100,000,000 | Maximum BAM alignment records inspected by the `samtools`/AWK branch |
| `CRAM_RECORDS` | 100,000,000 | Maximum CRAM alignment records inspected by the `samtools`/AWK branch |
| `VCF_RECORDS` | 1,000,000 | Maximum variant records passed to `VCFX_validator`, in addition to the VCF header |

For example, to validate the first 50,000 VCF variant records:

```bash
cat variants.vcf.gz | VCF_RECORDS=50000 ./ingestionQC_stdin.sh \
    -a -e vcf.gz -f variants.vcf.gz -s samples.csv
```

**Note:** These are the actual defaults in the current script. Its help text incorrectly lists 100,000 for all three variables.

### Sample output

```text
[OK] FASTQ sample.fastq.gz - file OK
[OK] BAM sample.bam - file OK
[FAIL] BAM sample.bam - refgenDetector not found.
[ERROR] VCF variants.vcf.gz - Samples present in VCF but missing from registered metadata: S01.
```

## Exit status and log messaging

| Status | Description | Exit code |
| --- | --- | ---: |
| `[OK]` | No errors or failures reported by the implemented checks. | 0 |
| `[FAIL]` | A check could not be completed, e.g. because a dependency or required metadata is missing, or the extension is unsupported. | 0 |
| `[ERROR]` | A validation or submission requirement failed. | 1 |

The script determines the final status using the following priority: **ERROR > FAIL > OK**. Messages of the highest reported severity are combined into one line, separated by semicolons. For BAM files, certain `samtools`/header errors take precedence over other branch results to suppress potentially cascading errors.

The ingestion service must read the status token as well as the exit code, since both `[OK]` and `[FAIL]` return exit code `0`. CLI usage errors and the help command return exit code `1`.

### Expected ingestion workflow

The following actions are handled by the ingestion service, not by the QC script itself:

| Status | Ingestion service action | Submitter Portal |
| --- | --- | --- |
| `[OK]` | Continue ingestion. | Eventually marked as Ingested after successful ingestion. |
| `[FAIL]` | Send the failure message to the development team via RabbitMQ. | Remains in Files in Progress. |
| `[ERROR]` | Display the reported validation error messages to the submitter. | Remains in Files in Progress with error details. |

## Limitations

- The script is designed for ingestion-time validation, not exhaustive scientific QC or full-file integrity verification.
- Dedicated EOF-marker and BGZF block/CRC checks are not performed. Corruption or truncation outside the inspected portion may go undetected.
- BAM/CRAM coordinate sorting is assessed using the header declaration, not by verifying the actual order of every alignment record.
- Alignment detection is limited to the configured number of inspected records. The record limits do not necessarily limit the work performed by other parallel tools.
- The current implementation requires `@SQ` entries and human reference detection even for BAMs without detected primary mapped alignments. Valid unaligned BAMs without reference information may therefore be rejected.
- CRAM M5 tags are checked for presence, not independently verified against reference sequences.
- VCF metadata comparison assumes a simple comma-separated CSV and does not support complex CSV quoting. VCF validation is limited to the configured prefix.
- BCF, externally gzip-compressed BAM (`.bam.gz`) and externally gzip-compressed CRAM (`.cram.gz`) are not supported.

An `[OK]` result does not guarantee that the entire file is error-free.
