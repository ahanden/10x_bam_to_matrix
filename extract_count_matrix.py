import argparse
import gzip
import sys
from collections import Counter, defaultdict
from os import path

import pysam

if sys.version_info.major < 3 or sys.version_info.minor < 6:
    raise Exception('This script requires python>=3.6')

def build_arg_parse():
    parser = argparse.ArgumentParser(
        description='Exctracts count matrix files from a 10X BAM file.',
    )

    parser.add_argument('bam_file')
    parser.add_argument(
        '-o',
        '--output-dir',
        help='Where to save matrix files.',
        default='.',
    )
    return parser

def is_good_read(read):
    return read.has_tag('xf:i') and \
        read.has_tag('GX:Z') and \
        read.has_tag('CB:Z') and \
        read.get_tag('xf:i') == 25

def extract_features_and_barcodes(input_bam, output_dir='.'):
    gene_idx_map = {}
    barcode_gene_counts = defaultdict(Counter)
    with pysam.AlignmentFile(input_bam) as af:
        for read in af.fetch():
            if not is_good_read(read):
                continue
            gene = read.get_tag('GX:Z')
            if gene not in gene_idx_map:
                gene_idx_map[gene] = len(gene_idx_map) + 1
            barcode_gene_counts[read.get_tag('CB:Z')][gene] += 1
    return gene_idx_map, barcode_gene_counts

def write_feature_file(gene_ids, output_dir='.'):
    with gzip.open(path.join(output_dir, 'features.tsv.gz'), 'wt') as stream:
        for gene_id in gene_ids:
            stream.write(f'{gene_id}\t{gene_id}\tGene Expression\n')

def write_barcode_file(barcodes, output_dir='.'):
    with gzip.open(path.join(output_dir, 'barcodes.tsv.gz'), 'wt') as stream:
        for bc in barcodes:
            stream.write(f'{bc}\n')

def feature_matrix_header(gene_idx_map, barcode_gene_counts):
    total_lines = sum(len(_) for _ in barcode_gene_counts.values())
    return (
        '%%MatrixMarket matrix coordinate integer general\n'
        '%%metadata_json: {"format_version": 2}\n'
        f'{len(gene_idx_map)} {len(barcode_gene_counts)} {total_lines}\n'
    )

def write_feature_matrix(gene_idx_map, barcode_gene_counts, output_dir='.'):
    with gzip.open(path.join(output_dir, 'matrix.mtx.gz'), 'wt') as stream:
        stream.write(feature_matrix_header(gene_idx_map, barcode_gene_counts))
        for barcode_idx, barcode in enumerate(barcode_gene_counts, start=1):
            for gene, count in barcode_gene_counts[barcode].items():
                stream.write(f'{gene_idx_map[gene]} {barcode_idx} {count}\n')

if __name__ == '__main__':
    options = build_arg_parse().parse_args()
    gene_idx_map, barcode_gene_counts = extract_features_and_barcodes(
        options.bam_file,
        options.output_dir,
    )
    write_feature_file(gene_idx_map.keys(), options.output_dir)
    write_barcode_file(barcode_gene_counts.keys(), options.output_dir)
    write_feature_matrix(gene_idx_map, barcode_gene_counts, options.output_dir)
