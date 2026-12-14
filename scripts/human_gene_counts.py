"""
Copyright [2009-2019] EMBL-European Bioinformatics Institute
Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at
     http://www.apache.org/licenses/LICENSE-2.0
Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.
"""

"""
Count, for each Rfam family, how many of its significant full region hits in the human reference
genome (GRCh38) overlap an annotated functional gene, a pseudogene, an exon of a protein-coding or
long non-coding RNA gene, or none of these. rfam-taxonomy.py adds these counts to human.csv.

The counts describe the family's hits as a whole, so that users know what to expect (for example,
most U6 snRNA hits are pseudogenes); they do not classify the hits found in a new search.

Inputs (see the Readme for the versions used and where to download them):
  --gencode          GENCODE comprehensive gene annotation, GTF, all sequence regions
                     (gencode.vNN.chr_patch_hapl_scaff.annotation.gtf.gz)
  --refseq           NCBI RefSeq annotation of GRCh38, GFF3 (GCF_000001405.40_GRCh38.p14_genomic.gff.gz)
  --hgnc             HGNC complete set, TSV (hgnc_complete_set.txt)
  --assembly-report  NCBI assembly report (GCF_000001405.40_GRCh38.p14_assembly_report.txt)

Usage, from the repository root:
  python -m scripts.human_gene_counts --gencode ... --refseq ... --hgnc ... --assembly-report ...
"""

import bisect
import csv
import gzip
import os
import re

import click

from scripts.rfam_db import get_species_hits

NCBI_ID = 9606
OUTPUT = os.path.join('data-species', 'human-gene-counts.csv')
COLUMNS = ['Functional gene hits', 'Pseudogene hits', 'mRNA/lncRNA exon hits', 'Other hits']

# A hit matches a gene if they are on the same strand and the overlap covers at least HIT_FRACTION of
# the hit and at least GENE_FRACTION of the gene. The second condition keeps a long gene (for example a
# pseudogene of a protein-coding gene) from matching every small RNA hit inside it.
HIT_FRACTION = 0.5
GENE_FRACTION = 0.25
# Genes of these types are matched only through their exons (hits in their introns are not counted)
HOST_TYPES = {'protein_coding', 'lncRNA'}


def open_text(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


def read_assembly_report(path):
    """
    Map sequence names to GenBank accessions, for the primary assembly (chromosomes, unlocalized and
    unplaced scaffolds) and the mitochondrial genome. Alternate loci and patches are left out: they
    repeat primary assembly sequence, so their hits would count the same genes twice.
    """
    to_genbank = {}
    with open(path) as f:
        for line in f:
            if line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            role, genbank, refseq, unit, ucsc = fields[1], fields[4], fields[6], fields[7], fields[9]
            if unit not in ('Primary Assembly', 'non-nuclear') or genbank == 'na':
                continue
            for name in (genbank, refseq, ucsc):
                if name != 'na':
                    to_genbank[name] = genbank
    return to_genbank


def read_hgnc(path):
    """Return {HGNC ID: (symbol, locus group)} for approved symbols."""
    hgnc = {}
    with open(path) as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if row['status'] == 'Approved':
                hgnc[row['hgnc_id']] = (row['symbol'], row['locus_group'])
    return hgnc


def gene_class(hgnc_id, is_pseudogene, hgnc):
    """
    'functional' for an approved HGNC gene that is not a pseudogene, 'pseudogene' for an HGNC
    pseudogene, 'other pseudogene' for a gene without an approved HGNC ID labeled as a pseudogene by
    GENCODE or RefSeq, otherwise None (genes without an approved HGNC ID, many of them predicted from
    Rfam models, are not counted).
    HGNC's locus group decides when there is one: GENCODE gives many snRNA pseudogenes
    (e.g. RNU6-123P) the snRNA gene type.
    """
    if hgnc_id in hgnc:
        return 'pseudogene' if hgnc[hgnc_id][1] == 'pseudogene' else 'functional'
    return 'other pseudogene' if is_pseudogene else None


def is_host_gene(gene_type, hgnc_id, hgnc):
    """
    Return True for a protein-coding or lncRNA gene with an HGNC ID that HGNC does not call a pseudogene. Hits in
    exons of these genes are classed 'exon'. Genes without an HGNC ID are not host genes.
    """
    return gene_type in HOST_TYPES and hgnc_id in hgnc and hgnc[hgnc_id][1] != 'pseudogene'


def read_annotation(gencode, refseq, to_genbank, hgnc):
    """
    Return the genes and exons to compare with the hits, as {(GenBank accession, strand): sorted list
    of (start, end, kind, class)}, where kind is 'gene' or 'exon'.
    """
    features = {}

    def add(seq, start, end, strand, kind, cls):
        if seq in to_genbank and cls is not None:
            features.setdefault((to_genbank[seq], strand), []).append((int(start), int(end), kind, cls))

    attribute = re.compile(r'(\S+) "([^"]*)"')
    with open_text(gencode) as f:
        for line in f:
            if line.startswith('#'):
                continue
            fields = line.split('\t')
            if fields[2] not in ('gene', 'exon'):
                continue
            attributes = dict(attribute.findall(fields[8]))
            gene_type = attributes.get('gene_type', '')
            hgnc_id = attributes.get('hgnc_id', '')
            if is_host_gene(gene_type, hgnc_id, hgnc):
                if fields[2] == 'exon':
                    add(fields[0], fields[3], fields[4], fields[6], 'exon', 'exon')
            elif fields[2] == 'gene':
                add(fields[0], fields[3], fields[4], fields[6], 'gene',
                    gene_class(hgnc_id, 'pseudogene' in gene_type, hgnc))

    with open_text(refseq) as f:
        for line in f:
            if line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 9 or fields[2] not in ('gene', 'pseudogene'):
                continue
            attributes = dict(kv.split('=', 1) for kv in fields[8].split(';') if '=' in kv)
            match = re.search(r'HGNC:(HGNC:\d+)', attributes.get('Dbxref', ''))
            hgnc_id = match.group(1) if match else ''
            if is_host_gene(attributes.get('gene_biotype'), hgnc_id, hgnc):
                continue  # exons of protein-coding and lncRNA genes come from GENCODE
            add(fields[0], fields[3], fields[4], fields[6], 'gene',
                gene_class(hgnc_id, fields[2] == 'pseudogene' or attributes.get('pseudo') == 'true', hgnc))

    index = {}
    for key, values in features.items():
        values.sort()
        index[key] = ([v[0] for v in values], values, max(v[1] - v[0] for v in values))
    return index


def classify_hit(seq, start, end, index):
    """
    Return the class of one hit: 'functional' or 'pseudogene' (from the matching gene with the largest
    overlap; a gene with an approved HGNC ID is preferred over a pseudogene without one), else 'exon' if
    the hit is in an exon of a protein-coding or lncRNA gene, else 'other'.
    """
    strand = '+' if start <= end else '-'
    low, high = min(start, end), max(start, end)
    if (seq, strand) not in index:
        return 'other'
    starts, values, max_length = index[(seq, strand)]
    best = None
    i = bisect.bisect_left(starts, low - max_length)
    while i < len(values) and values[i][0] <= high:
        f_start, f_end, kind, cls = values[i]
        i += 1
        overlap = min(high, f_end) - max(low, f_start) + 1
        if overlap < HIT_FRACTION * (high - low + 1):
            continue
        if kind == 'gene' and overlap < GENE_FRACTION * (f_end - f_start + 1):
            continue
        rank = {'functional': 0, 'pseudogene': 0, 'other pseudogene': 1, 'exon': 2}[cls]
        key = (rank, -overlap)
        if best is None or key < best[0]:
            best = (key, cls)
    if best is None:
        return 'other'
    return 'pseudogene' if best[1] == 'other pseudogene' else best[1]


@click.command(context_settings={'help_option_names': ['-h', '--help']})
@click.option('--gencode', required=True, type=click.Path(exists=True, dir_okay=False),
              help='GENCODE GTF for all sequence regions (gencode.vNN.chr_patch_hapl_scaff.annotation.gtf.gz)')
@click.option('--refseq', required=True, type=click.Path(exists=True, dir_okay=False),
              help='NCBI RefSeq GFF3 for GRCh38.p14 (GCF_000001405.40_GRCh38.p14_genomic.gff.gz)')
@click.option('--hgnc', required=True, type=click.Path(exists=True, dir_okay=False),
              help='HGNC complete set (hgnc_complete_set.txt)')
@click.option('--assembly-report', required=True, type=click.Path(exists=True, dir_okay=False),
              help='NCBI assembly report (GCF_000001405.40_GRCh38.p14_assembly_report.txt)')
@click.option('--out', required=False, default=OUTPUT, type=click.Path(dir_okay=False),
              help=f'Output file (default {OUTPUT})')
@click.option('--hits-out', required=False, default=None, type=click.Path(dir_okay=False),
              help='Also write the class of every hit to this file (tab-separated)')
def main(gencode, refseq, hgnc, assembly_report, out, hits_out):
    to_genbank = read_assembly_report(assembly_report)
    hgnc_genes = read_hgnc(hgnc)
    print('Reading gene annotation')
    index = read_annotation(gencode, refseq, to_genbank, hgnc_genes)
    print('Retrieving hits from the public Rfam database')
    hits = get_species_hits(NCBI_ID)
    primary = set(to_genbank.values())
    counts = {}
    hits_file = open(hits_out, 'w') if hits_out else None
    if hits_file:
        hits_file.write('family\tsequence\tstart\tend\tbit_score\tclass\n')
    n_primary = 0
    for rfam_acc, seq, start, end, bit_score in hits:
        family_counts = counts.setdefault(rfam_acc, dict.fromkeys(COLUMNS, 0))
        if seq not in primary:
            continue
        n_primary += 1
        cls = classify_hit(seq, start, end, index)
        column = {'functional': COLUMNS[0], 'pseudogene': COLUMNS[1], 'exon': COLUMNS[2], 'other': COLUMNS[3]}[cls]
        family_counts[column] += 1
        if hits_file:
            hits_file.write(f'{rfam_acc}\t{seq}\t{start}\t{end}\t{bit_score}\t{cls}\n')
    if hits_file:
        hits_file.close()
    os.makedirs(os.path.dirname(out) or '.', exist_ok=True)
    with open(out, 'w') as f:
        writer = csv.writer(f)
        writer.writerow(['Family'] + COLUMNS)
        for rfam_acc in sorted(counts):
            writer.writerow([rfam_acc] + [counts[rfam_acc][c] for c in COLUMNS])
    totals = [sum(c[col] for c in counts.values()) for col in COLUMNS]
    print(f'{len(hits)} hits in {len(counts)} families, {n_primary} on the primary assembly: ' +
          ', '.join(f'{col} {n}' for col, n in zip(COLUMNS, totals)))
    print(f'Created {out}')


if __name__ == '__main__':
    main()
