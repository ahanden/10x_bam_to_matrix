# Extract feature matrix files from a 10X BAM file

A helpful utility if all you have is the BAM file.

## Dependencies
- python>=3.6
- pysam

## Usage
`python3 extract_count_matrix.py [-o OUTPUT_DIR] bam_file`

Creates three files:
- features.tsv.gz
- barcodes.tsv.gz
- matrix.mtx.gz
