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


import os
import csv
import re
import tarfile
import urllib.request
from datetime import date
import click

from scripts.rfam_db import (get_rfam_families, get_taxonomy_info, get_clan_membership, get_species_counts,
                             get_family_taxids)


DATA_SEED_PATH = 'data-seed'
DATA_FULL_REGION_PATH = 'data-full-region'
DATA_SPECIES_PATH = 'data-species'  # gene counts for species files (see SPECIES)
TAXDUMP_PATH = 'data-taxdump'  # NCBI taxonomy, for the lowest common ancestors in taxonomic_levels.txt
TAXDUMP_URL = 'https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz'
TAXDUMP_FILES = ['nodes.dmp', 'names.dmp', 'merged.dmp', 'delnodes.dmp']
OUTPUT_DIR = 'domains'  # where output files are written; set with --out-dir

# Domains (top-level biological domains)
DOMAINS = [
    'Archaea',
    'Bacteria',
    'Eukaryota',
    'Viruses',
    'Viroids',
    'unclassified sequences',
    'Other',
]

# Subgroups (taxonomic groups within parent domains)
SUBGROUPS = [
    # Archaea subgroups
    'Euryarchaeota',
    'Crenarchaeota',
    'Thaumarchaeota',
    # Bacteria subgroups
    'Proteobacteria',
    'Firmicutes',
    'Actinobacteria',
    'Bacteroidetes',
    'Cyanobacteria',
    # Eukaryota subgroups
    'Fungi',
    'Viridiplantae',
    'Metazoa',
    'Amoebozoa',
    'Alveolata',
    'Stramenopiles',
    # Virus subgroups
    'Flaviviridae',
    'Coronaviridae',
    'Retroviridae',
    'Herpesviridae',
    'Picornaviridae',
    'Orthomyxoviridae',
]

# All groups (combination of domains and subgroups)
ALL_GROUPS = DOMAINS + SUBGROUPS
DOMAIN_CUTOFF = 90 # at least 90% of sequences must be from this domain
# Ensure DOMAIN_CUTOFF is valid (51-100)
if not (51 <= DOMAIN_CUTOFF <= 100):
    raise ValueError(
        f"DOMAIN_CUTOFF ({DOMAIN_CUTOFF}) is invalid. It must be between 51 and 100 (inclusive) to ensure mutually exclusive major domains."
    )

SUBGROUP_THRESHOLD = 5  # include families with at least 5% of a group in full regions (and its parent in seed)
# Also include families found in at least PRESENCE_THRESHOLD% of the taxa of a group that have any
# full region hit, and in at least PRESENCE_MIN_TAXA of them (and its parent in seed). This catches
# RNAs present throughout a group whose hits are outnumbered by other groups (e.g. U6 snRNA in Fungi:
# 95% of fungal taxa, but under 2% of the hits, because animal and plant genomes carry many copies).
PRESENCE_THRESHOLD = 5
PRESENCE_MIN_TAXA = 3
# Also include families with at least SEED_THRESHOLD% of their seed sequences from a group, and at
# least one; 0 means any one seed sequence. This catches RNAs restricted to a few lineages of a group
# whose seed includes them (e.g. the yeast snoRNAs snoZ122 and snoZ196: about a quarter of the seed is
# fungal, but under 1.5% of the full region hits).
SEED_THRESHOLD = 0
# The rules above apply only if at least PARENT_SEED_THRESHOLD% of the seed sequences, and at least
# one, are from the group's parent domain (for a domain, the domain itself); 0 means any one seed
# sequence. This keeps out families whose hits in a group are probably contamination, e.g. a
# bacterial or viral family with full region hits in eukaryotic genome assemblies.
PARENT_SEED_THRESHOLD = 0

# Mapping of subgroups to their parent domains
# To add a new subgroup, add it to the SUBGROUPS list above and to this mapping
SUBGROUP_PARENT = {
    # Archaea subgroups
    'Euryarchaeota': 'Archaea',
    'Crenarchaeota': 'Archaea',
    'Thaumarchaeota': 'Archaea',
    # Bacteria subgroups
    'Proteobacteria': 'Bacteria',
    'Firmicutes': 'Bacteria',
    'Actinobacteria': 'Bacteria',
    'Bacteroidetes': 'Bacteria',
    'Cyanobacteria': 'Bacteria',
    # Eukaryota subgroups
    'Fungi': 'Eukaryota',
    'Viridiplantae': 'Eukaryota',
    'Metazoa': 'Eukaryota',
    'Amoebozoa': 'Eukaryota',
    'Alveolata': 'Eukaryota',
    'Stramenopiles': 'Eukaryota',
    # Virus subgroups
    'Flaviviridae': 'Viruses',
    'Coronaviridae': 'Viruses',
    'Retroviridae': 'Viruses',
    'Herpesviridae': 'Viruses',
    'Picornaviridae': 'Viruses',
    'Orthomyxoviridae': 'Viruses',
}

# Current NCBI names (and older spellings) for the subgroups above, mapped to the name used in SUBGROUPS.
# NCBI Taxonomy renamed prokaryotic phyla in 2021-2024; Rfam lineages contain both forms.
SUBGROUP_SYNONYMS = {
    'Pseudomonadota': 'Proteobacteria',
    'Bacillota': 'Firmicutes',
    'Actinomycetota': 'Actinobacteria',
    'Bacteroidota': 'Bacteroidetes',
    'Cyanobacteriota': 'Cyanobacteria',
    'Thermoproteota': 'Crenarchaeota',
    'Nitrososphaerota': 'Thaumarchaeota',
    'Methanobacteriota': 'Euryarchaeota',
    'Halobacteriota': 'Euryarchaeota',
    'Thermoplasmatota': 'Euryarchaeota',
    'Candidatus Thermoplasmatota': 'Euryarchaeota',
    'stramenopiles': 'Stramenopiles',
    'Orthoherpesviridae': 'Herpesviridae',
}

TAXONOMIC_LEVELS_FILE = 'taxonomic_levels.txt'  # written to OUTPUT_DIR
# Columns of taxonomic_levels.txt: the number of lineages with full region hits, and their lowest
# common ancestor, within each of these levels. The Ensembl columns approximate the Ensembl divisions
# by taxonomy (see the Readme).
TAXONOMIC_LEVELS = [
    'Archaea',
    'Bacteria',
    'Eukaryota',
    'Fungi',
    'Metazoa',
    'Chordata',
    'Viridiplantae',
    'EnsemblBacteria',     # Archaea and Bacteria
    'EnsemblFungi',        # Fungi
    'EnsemblMetazoa',      # Metazoa excluding Chordata
    'EnsemblPlants',       # Viridiplantae
    'EnsemblProtists',     # Eukaryota excluding Fungi, Metazoa and Viridiplantae
    'EnsemblVertebrates',  # Chordata
]
# NCBI taxids of the taxa that make up each level. A lineage is counted in a level by its lineage
# string (see get_taxonomic_levels()), but its taxids are used for the level's LCA only if the NCBI
# taxonomy also places them in one of these taxa. A few lineage strings in the Rfam database disagree
# with the NCBI taxonomy (e.g. in Rfam 15.1 the archaeon with taxid 745377 has a bacterial lineage).
TAXONOMIC_LEVEL_TAXIDS = {
    'Archaea': [2157],
    'Bacteria': [2],
    'Eukaryota': [2759],
    'Fungi': [4751],
    'Metazoa': [33208],
    'Chordata': [7711],
    'Viridiplantae': [33090],
    'EnsemblBacteria': [2157, 2],
    'EnsemblFungi': [4751],
    'EnsemblMetazoa': [33208],
    'EnsemblPlants': [33090],
    'EnsemblProtists': [2759],
    'EnsemblVertebrates': [7711],
}

WHITELIST = [
    'RF00001', # 5S
    'RF00005', # tRNA
    'RF01852', # tRNA-Sec
]

# Hand-curated additions to and removals from specific group files, for families the rules above
# get wrong. Both lists are checked against the data on every run (see print_curation_report()):
# re-check them at each Rfam release.
# Stand-ins for organellar rRNA, added to every eukaryotic subgroup below. Rfam has no mitochondrial
# or plastid rRNA families, and its bacterial SSU and LSU rRNA models are the ones that annotate
# organellar rRNA (in Rfam 15.1 they hit about 90% of the fungal and animal mitochondrial genomes with
# any Rfam hit, and most plastid genomes). Remove them once Rfam has organellar rRNA families.
ORGANELLAR_RRNA_STAND_INS = [
    'RF00177', # SSU_rRNA_bacteria: stand-in for mitochondrial and plastid SSU rRNA
    'RF02541', # LSU_rRNA_bacteria: stand-in for mitochondrial and plastid LSU rRNA
]
# Families always included in a group file (and so in its parent's file)
GROUP_INCLUDE = {
    'Fungi': [
        'RF00049', # SNORD36: strong hits in Saccharomycotina, Zoopagomycota and Mucoromycota
        'RF00563', # SNORA53: hits in 18 fungal lineages, mostly Mucoromycota; seed is all animal
        'RF00133', # SNORD33: weak hits (up to 6.8 bits over GA) in 18 lineages of four fungal phyla
    ] + ORGANELLAR_RRNA_STAND_INS,
    'Viridiplantae': [
        'RF00169', # Bacteria_small_SRP: plastid SRP RNA, hits in green algal plastid genomes
    ] + ORGANELLAR_RRNA_STAND_INS,
    'Metazoa': ORGANELLAR_RRNA_STAND_INS,
    'Amoebozoa': ORGANELLAR_RRNA_STAND_INS,
    'Alveolata': ORGANELLAR_RRNA_STAND_INS,
    'Stramenopiles': ORGANELLAR_RRNA_STAND_INS,
    'Crenarchaeota': [
        'RF01315', # CRISPR-DR2: bacterial seed, but 40% of the clan's archaeal (all crenarchaeal) hits
    ],
    # tRNA is in WHITELIST, which leaves viruses out, but bacteriophage and giant virus genomes carry
    # many tRNA genes (over 10,000 hits in Rfam 15.1), as do some herpesviruses
    'Viruses': [
        'RF00005', # tRNA
    ],
    'Herpesviridae': [
        'RF00005', # tRNA: hits in Rhadinovirus and Mardivirus genomes
    ],
}
# Families never included in a group file (checked last, overrides every other rule)
GROUP_EXCLUDE = {
    'Eukaryota': [
        'RF04455', # IRES_Aparavirus: viral IRES, no eukaryotic hits; see Fungi and Metazoa
        # Viral families placed here only by seed sequences with a wrong taxid
        'RF03536', # tick-borne flavivirus RNA: viral; no hits in this group, in it only through seed sequences with a wrong taxid
        'RF03537', # tick-borne flavivirus RNA: viral; no hits in this group, in it only through seed sequences with a wrong taxid
        'RF03538', # tick-borne flavivirus RNA: viral; no hits in this group, in it only through seed sequences with a wrong taxid
        'RF04363', # Flavi_xrRNA_2: viral; no hits in this group, in it only through seed sequences with a wrong taxid
        'RF00375', # HIV_PBS: viral; no hits in this group, in it only through seed sequences with a wrong taxid
    ],
    'Fungi': [
        'RF04455', # IRES_Aparavirus: viral IRES, no fungal hits; its yeast seed sequence is Taura syndrome virus RNA (PDB 8EVT)
    ],
    'Viridiplantae': [
        'RF00254', # mir-16: animal miRNA; plant hits are weak (best E-value 9e-5), near the GA threshold
        'RF02253', # IRE_II: animal iron-response element; plant hits are weak (best 36.4 bits, GA 30.0)
        'RF00103', # mir-1: animal miRNA; plant hits are weak (best 50.4 bits, GA 45.6)
        'RF00066', # U7: animal U7 snRNA; plant hits are weak (best 38.4 bits, GA 34.0)
        'RF04397', # mir-5847: nematode miRNA; plant hits are weak (best 63.1 bits, GA 58.0)
    ],
    'Alveolata': [
        'RF00254', # mir-16: animal miRNA; alveolate hits are weak (best E-value 0.02), near the GA threshold
        'RF00013', # 6S: bacterial RNA; its alveolate hits are in Symbiodiniaceae assemblies, likely bacterial contamination
        'RF00133', # SNORD33: its 3 alveolate lineages are all Plasmodium (Laverania), stored under old and new lineage strings
        'RF00560', # SNORA17: its 3 alveolate lineages are 2 genera (Symbiodinium under old and new lineage strings)
        # Viral families placed here only by seed sequences with a wrong taxid
        'RF03536', # tick-borne flavivirus RNA: viral; no hits in this group, in it only through seed sequences with a wrong taxid
        'RF03537', # tick-borne flavivirus RNA: viral; no hits in this group, in it only through seed sequences with a wrong taxid
    ],
    # Plant families with no animal seed sequence, whose animal hits are all within 15 bits of GA.
    # The hits are scattered across unrelated animals; several are in plant-feeding insects (plant
    # DNA in the assembly). Rfam E-values are not a useful test here: a hit just over a high GA can
    # have a very small E-value.
    'Metazoa': [
        'RF00318', # snoZ175: plant C/D box snoRNA; animal hit is weak (45.0 bits, GA 43.0)
        'RF00704', # MIR397: plant miRNA; animal hits are weak (best 58.1 bits, GA 55.0)
        'RF00721', # MIR475: plant miRNA; animal hits are weak (best 75.7 bits, GA 70.0)
        'RF00845', # MIR158: plant miRNA; animal hits are weak (best 68.0 bits, GA 67.0)
        'RF02721', # sca_ncR26: plant scaRNA; animal hits are weak (best 42.5 bits, GA 37.0)
        'RF03496', # MIR2086: plant miRNA; animal hit is weak (52.6 bits, GA 50.0)
        'RF03631', # MIR3440: plant miRNA; animal hits are weak (best 105.4 bits, GA 105.0)
        'RF03657', # MIR6145: plant miRNA; animal hits are weak (best 56.5 bits, GA 53.4)
        'RF03744', # MIR3704: plant miRNA; animal hit is weak (68.0 bits, GA 60.0)
        'RF03777', # MIR533: plant miRNA; animal hits are weak (best 82.5 bits, GA 80.0)
        'RF03951', # MIR7725: plant miRNA; animal hits are weak (best 85.6 bits, GA 77.0)
        'RF03976', # MIR898: plant miRNA; animal hits are weak (best 78.3 bits, GA 75.0)
        'RF04119', # MIR1858: plant miRNA; animal hits are weak (best 138.1 bits, GA 137.0)
        'RF04151', # MIR4387: plant miRNA; animal hits are weak (best 87.3 bits, GA 84.0)
        'RF04203', # MIR1144: plant miRNA; animal hit is weak (93.0 bits, GA 90.0)
        'RF04241', # mir-5014: plant miRNA; animal hits are weak (best 102.7 bits, GA 101.0)
        'RF04244', # MIR169_6: plant miRNA; animal hits are weak (best 62.7 bits, GA 54.0)
        'RF04343', # Plastid-psbA-2: plastid cis-regulatory element; animal hits are weak (best 69.9 bits, GA 55.8)
        # Viral family with no animal hits
        'RF04455', # IRES_Aparavirus: its honey bee seed sequence is Israeli acute paralysis virus RNA (PDB 2N8V)
        # Viral families placed here only by seed sequences with a wrong taxid
        'RF03536', # tick-borne flavivirus RNA: viral; no hits in this group, in it only through seed sequences with a wrong taxid
        'RF03537', # tick-borne flavivirus RNA: viral; no hits in this group, in it only through seed sequences with a wrong taxid
        'RF03538', # tick-borne flavivirus RNA: viral; no hits in this group, in it only through seed sequences with a wrong taxid
        'RF04363', # Flavi_xrRNA_2: viral; no hits in this group, in it only through seed sequences with a wrong taxid
        'RF00375', # HIV_PBS: viral; no hits in this group, in it only through seed sequences with a wrong taxid
    ],
    'Human': [
        'RF00102', # VA: adenovirus RNA; its human seed sequence is from an integrated adenovirus
        'RF00375', # HIV_PBS: HIV-1 RNA; its human seed sequence is from an HIV-1 integration site
    ],
    'Archaea': [
        # Viral families placed here only by seed sequences with a wrong taxid
        'RF03545', # flavivirus RNA: viral; no hits in this group, in it only through seed sequences with a wrong taxid
        'RF04361', # Flavi_xrRNA_1a: viral; no hits in this group, in it only through seed sequences with a wrong taxid
    ],
    'Bacteria': [
        # Viral families placed here only by seed sequences with a wrong taxid
        'RF03536', # tick-borne flavivirus RNA: viral; no hits in this group, in it only through seed sequences with a wrong taxid
        'RF03537', # tick-borne flavivirus RNA: viral; no hits in this group, in it only through seed sequences with a wrong taxid
        'RF03538', # tick-borne flavivirus RNA: viral; no hits in this group, in it only through seed sequences with a wrong taxid
        'RF04361', # Flavi_xrRNA_1a: viral; no hits in this group, in it only through seed sequences with a wrong taxid
        'RF04362', # Flavi_xrRNA_1b: viral; no hits in this group, in it only through seed sequences with a wrong taxid
        'RF04363', # Flavi_xrRNA_2: viral; no hits in this group, in it only through seed sequences with a wrong taxid
    ],
    'Proteobacteria': [
        # Viral families placed here only by seed sequences with a wrong taxid
        'RF03536', # tick-borne flavivirus RNA: viral; no hits in this group, in it only through seed sequences with a wrong taxid
        'RF03537', # tick-borne flavivirus RNA: viral; no hits in this group, in it only through seed sequences with a wrong taxid
        'RF03538', # tick-borne flavivirus RNA: viral; no hits in this group, in it only through seed sequences with a wrong taxid
        'RF04361', # Flavi_xrRNA_1a: viral; no hits in this group, in it only through seed sequences with a wrong taxid
        'RF04362', # Flavi_xrRNA_1b: viral; no hits in this group, in it only through seed sequences with a wrong taxid
        'RF04363', # Flavi_xrRNA_2: viral; no hits in this group, in it only through seed sequences with a wrong taxid
    ],
    'Orthomyxoviridae': [
        # Viral families placed here only by seed sequences with a wrong taxid
        'RF03545', # flavivirus RNA: viral; no hits in this group, in it only through seed sequences with a wrong taxid
        'RF04362', # Flavi_xrRNA_1b: viral; no hits in this group, in it only through seed sequences with a wrong taxid
    ],
}

# Species files: the families found in one species, for annotating its genome. A family is in a species
# file if at least one of its significant full region hits, or one of its seed sequences, is on a sequence
# from the species (`ncbi_id`, not counting its subspecies or other descendants), and it is in the file of
# the group the species belongs to (`parent`), which keeps out families whose seed has no sequence from that
# group. GROUP_INCLUDE and GROUP_EXCLUDE apply to species files too. Species files have extra columns: the
# numbers of hits and seed sequences from the species and, if DATA_SPECIES_PATH has a file
# <species>-gene-counts.csv (e.g. made by scripts/human_gene_counts.py), the columns in that file.
SPECIES = {
    'Human': {'ncbi_id': 9606, 'parent': 'Metazoa'},
}


def precompute_taxonomic_information(analysis_type):
    """
    Store csv files for each family (lineage, count, NCBI taxid).

    Example:
    Bacteria; Acidobacteria; Acidobacteriales; Acidobacteriaceae; Acidobacterium.,1,240015
    Bacteria; Actinobacteria; Acidimicrobidae; Acidimicrobiales; Acidimicrobineae; Acidimicrobiaceae; Acidimicrobium.,1,525909
    Bacteria; Actinobacteria; Actinobacteridae; Actinomycetales; Catenulisporineae; Catenulisporaceae; Catenulispora.,1,479433
    """
    print('Retrieving data from the public Rfam database')

    if analysis_type == 'seed':
        DATA_PATH = DATA_SEED_PATH
    elif analysis_type == 'full':
        DATA_PATH = DATA_FULL_REGION_PATH
    os.system('mkdir -p {}'.format(DATA_PATH))

    for family in get_rfam_families():
        print(family['rfam_acc'])
        with open(os.path.join(DATA_PATH, '{}.csv'.format(family['rfam_acc'])), 'w') as csvfile:
            for row in get_taxonomy_info(family['rfam_acc'], analysis_type):
                csvwriter = csv.writer(csvfile)
                csvwriter.writerow(row)
    print('Done')


def download_taxdump():
    """
    Download the NCBI taxonomy files used to compute the lowest common ancestors in
    taxonomic_levels.txt (TAXDUMP_FILES, from TAXDUMP_URL) to TAXDUMP_PATH.
    """
    print('Downloading the NCBI taxonomy from {}'.format(TAXDUMP_URL))
    os.makedirs(TAXDUMP_PATH, exist_ok=True)
    filename, _ = urllib.request.urlretrieve(TAXDUMP_URL)
    with tarfile.open(filename) as tar:
        for name in TAXDUMP_FILES:
            tar.extract(name, TAXDUMP_PATH)
    os.remove(filename)
    print('Done')


def get_lineage_groups(tax_string):
    """
    Return the top-level taxon of a lineage and the groups its hits are counted in:
    a subgroup and its parent domain if a subgroup appears in the lineage, otherwise
    the top-level taxon (or 'Other' if it is not one of the groups).

    Example:
    'Eukaryota; Fungi; Dikarya; Ascomycota; ...' => ('Eukaryota', ['Fungi', 'Eukaryota'])
    """
    taxon = tax_string.split(';')[0]
    if '.' in taxon:
        taxon = taxon.replace('.', '') # example: Bacteria.
    if taxon == 'Unclassified':
        taxon = 'unclassified sequences'
    if taxon not in DOMAINS:  # a few lineages are stored from species to domain
        taxon = tax_string.rstrip('. ').split(';')[-1].strip()

    # Check if any subgroup appears in the taxonomy lineage
    # Count in both the subgroup AND parent domain since subgroups are part of their parent
    # Parse lineage into tokens to avoid false positives from substring matching;
    # strip trailing periods (e.g. "Bacteria; Firmicutes.") and map current NCBI names to subgroup names
    tax_tokens = {SUBGROUP_SYNONYMS.get(t, t)
                  for t in (token.strip().rstrip('.') for token in tax_string.split(';'))}
    for subgroup, parent in SUBGROUP_PARENT.items():
        if subgroup in tax_tokens:
            return taxon, [subgroup, parent]
    # No subgroup found, count in the top-level taxon
    if taxon in ALL_GROUPS:
        return taxon, [taxon]
    return taxon, ['Other']


def get_taxonomic_distribution(rfam_acc, DATA_PATH, exclude_unclassified=False):
    """
    Calculate the percentage of hits from each group (domain and subgroup) for a family.
    Subgroup hits are also counted in their parent domain, so percentages can sum to more than 100.

    If exclude_unclassified is True, rows from unclassified sequences are skipped.

    Example (groups with 0.0 omitted):
    {'Eukaryota': 45.51, 'Fungi': 9.66, 'Metazoa': 35.85, 'Bacteria': 48.6, 'Proteobacteria': 40.2, 'Archaea': 5.9}
    """
    data = {}
    for domain in ALL_GROUPS:
        data[domain] = 0
    total = 0
    num_rows = 0
    with open(os.path.join(DATA_PATH, '{}.csv'.format(rfam_acc)), 'r') as f:
        csvreader = csv.reader(f)
        for row in csvreader:
            num_rows += 1
            tax_string, count, _ = row
            count = int(count)
            taxon, groups = get_lineage_groups(tax_string)
            if exclude_unclassified and taxon == 'unclassified sequences':
                continue
            for group in groups:
                data[group] += count
            total += count
    if num_rows == 0 or total == 0:
        return 'NO_DATA'
    if total != 0:
        for domain in ALL_GROUPS:
            data[domain] = round(data[domain]*100.0/total, 2)
    return data


def lineage_key(tax_string):
    """
    Return the lineage string used to identify a lineage, without its trailing period: the database
    stores some lineages both with and without one (e.g. '...; Pseudomonas.' and '...; Pseudomonas').
    """
    return tax_string.rstrip('. ')


def get_group_taxa(rfam_acc):
    """
    Return the set of lineages with full region hits in each group (domain and subgroup) for a family.
    Each row of the data files is one lineage string, which stops at the genus in most cases, so the
    lineages counted here are roughly genera. Lineages are identified by their lineage string (see
    lineage_key()), not by the NCBI taxid in the data files: that taxid is one arbitrary member of the
    lineage (the query groups hits by lineage string), and which member it is differs between families,
    so counting taxids across families would count one lineage several times.

    Example:
    {'Eukaryota': {'Eukaryota; Fungi; ...; Saccharomyces', ...}, 'Fungi': {...}, 'Metazoa': {...}}
    """
    taxa = {}
    with open(os.path.join(DATA_FULL_REGION_PATH, '{}.csv'.format(rfam_acc)), 'r') as f:
        for tax_string, _, _ in csv.reader(f):
            for group in get_lineage_groups(tax_string)[1]:
                taxa.setdefault(group, set()).add(lineage_key(tax_string))
    return taxa


def get_group_seed_counts(rfam_acc):
    """
    Return the number of seed sequences from each group (domain and subgroup) for a family, and the
    total number of seed sequences. Subgroup sequences are also counted in their parent domain.

    Example:
    ({'Eukaryota': 23, 'Fungi': 5, 'Metazoa': 18}, 23)
    """
    counts = {}
    total = 0
    with open(os.path.join(DATA_SEED_PATH, '{}.csv'.format(rfam_acc)), 'r') as f:
        for tax_string, count, _ in csv.reader(f):
            for group in get_lineage_groups(tax_string)[1]:
                counts[group] = counts.get(group, 0) + int(count)
            total += int(count)
    return counts, total


def validate_multi_group_pattern(major_groups, cutoff):
    """
    Validate that A+B patterns only occur when groups have parent-child relationships.
    
    Raises ValueError if the pattern is invalid (e.g., multiple unrelated parent domains).
    """
    parents_in_set = [d for d in major_groups if d in SUBGROUP_PARENT.values()]
    subgroups_in_set = [d for d in major_groups if d in SUBGROUP_PARENT.keys()]
    
    # Valid A+B requires: exactly one parent, and all others are its subgroups
    if len(parents_in_set) == 1:
        parent = parents_in_set[0]
        for subgroup in subgroups_in_set:
            if SUBGROUP_PARENT[subgroup] != parent:
                raise ValueError(
                    f"Invalid A+B pattern: {'+'.join(sorted(major_groups))}. "
                    f"Subgroup '{subgroup}' is not a child of parent '{parent}'."
                )
    elif len(parents_in_set) > 1:
        raise ValueError(
            f"Invalid A+B pattern: {'+'.join(sorted(major_groups))}. "
            f"Multiple unrelated parent domains >= {cutoff}%: {parents_in_set}"
        )
    # If no parents (all subgroups), also invalid unless they share same parent
    elif len(parents_in_set) == 0 and len(subgroups_in_set) > 1:
        parent_set = set(SUBGROUP_PARENT[sg] for sg in subgroups_in_set)
        if len(parent_set) > 1:
            raise ValueError(
                f"Invalid A+B pattern: {'+'.join(sorted(major_groups))}. "
                f"Subgroups from different parents: {subgroups_in_set}"
            )


def get_major_group(data, cutoff):
    """
    Find the prevalent group(s): every group with at least `cutoff` percent of the hits.
    Returns e.g. 'Eukaryota', 'Eukaryota+Fungi' (parent and subgroup both >= cutoff), 'Mixed', or 'No Data'.

    Example: {'Eukaryota': 100.0, 'Fungi': 95.0, 'Metazoa': 5.0, ...} => 'Eukaryota+Fungi'
    """
    if data == 'NO_DATA':
        return 'No Data'
    
    # Unclassified sequences carry no taxonomic signal: if they reach the cutoff themselves,
    # that is the answer; otherwise remove them and renormalize before looking for major groups
    unclassified_pct = data.get('unclassified sequences', 0)
    if unclassified_pct >= cutoff:
        return 'unclassified sequences'
    if unclassified_pct > 0:
        # Use multiplication by scale factor rather than summing percentages, because
        # parent+subgroup double-counting means percentages sum to >100% (e.g., a family
        # with 10% Fungi contributes to both Fungi and Eukaryota percentages).
        scale_factor = 100.0 / (100.0 - unclassified_pct)
        data = {
            domain: value * scale_factor
            for domain, value in data.items()
            if domain != 'unclassified sequences'
        }

    major_groups = [domain for domain, value in data.items() if value >= cutoff]
    if len(major_groups) == 1:
        return major_groups[0]
    elif len(major_groups) > 1:
        validate_multi_group_pattern(major_groups, cutoff)
        # Order with parent domains before subgroups to maintain Parent+Subgroup convention
        parents = [g for g in major_groups if g not in SUBGROUP_PARENT]
        subgroups = [g for g in major_groups if g in SUBGROUP_PARENT]
        return '+'.join(sorted(parents) + sorted(subgroups))

    # No group meets the cutoff
    return 'Mixed'


def get_groups(data):
    """
    List all groups (domains and subgroups) in which a family has been observed.
    """
    if data == 'NO_DATA':
        return 'No Data'

    # Make a copy so we don't mutate the original
    data = data.copy()

    # Subgroup percentages are already included in parent percentages
    # (computed in get_taxonomic_distribution)

    output = []
    for domain, proportion in sorted(data.items(), key=lambda x: x[1], reverse=True):
        if proportion > 0:
            # Show subgroups with their parent prefix
            display_name = domain
            if domain in SUBGROUP_PARENT:
                display_name = '{}:{}'.format(SUBGROUP_PARENT[domain], domain)
            output.append('{} ({:.2f}%)'.format(display_name, proportion))
    return ', '.join(output)



def get_group_percentage(groups_str, group):
    """
    Extract the percentage for a given group (domain or subgroup) from a groups string.

    Args:
        groups_str: String with group percentages (e.g., 'Eukaryota (40.00%), Eukaryota:Fungi (9.66%)')
        group: Group name to search for

    Examples:
        get_group_percentage('Eukaryota (40.00%), Eukaryota:Fungi (9.66%)', 'Fungi') => 9.66
        get_group_percentage('Eukaryota (40.00%), Eukaryota:Fungi (9.66%)', 'Eukaryota') => 40.0

    A parent name never matches the "Parent:" prefix of a subgroup entry, because the
    pattern requires the name to be followed by " (".

    Returns:
        Percentage as float, or 0.0 if not found
    """
    pattern = r'\b{} \(([0-9.]+)%\)'.format(re.escape(group))
    match = re.search(pattern, groups_str)
    if match:
        return float(match.group(1))
    return 0.0


def analyse_seed_full_taxonomic_distribution(family, cutoff):
    """
    Compare groups observed in seed alignments and full region hits.
    """
    seed = get_taxonomic_distribution(family['rfam_acc'], DATA_SEED_PATH)
    full = get_taxonomic_distribution(family['rfam_acc'], DATA_FULL_REGION_PATH)

    major_group_seed = get_major_group(seed, cutoff)
    seed_groups = get_groups(seed)

    major_group_full = get_major_group(full, cutoff)
    full_groups = get_groups(full)

    # Validate: seed should never be 'No Data' (Rfam requires at least 2 sequences in seed)
    if major_group_seed == 'No Data':
        raise ValueError(
            f"Impossible state: seed has 'No Data' for {family['rfam_acc']}. "
            f"Rfam requires at least 2 sequences in seed alignments."
        )

    # Rule 1: If both are the same and not Mixed, use that value
    if major_group_seed == major_group_full and major_group_seed != 'Mixed':
        domain_field = major_group_seed
    # Rule 2: If either is Mixed or full is No Data, use the appropriate combination
    elif major_group_seed == 'Mixed' or major_group_full in ('Mixed', 'No Data'):
        # Handle all combinations (seed is never 'No Data' thanks to check above)
        if major_group_seed == 'Mixed' and major_group_full == 'Mixed':
            domain_field = 'Mixed'
        elif major_group_seed == 'Mixed' and major_group_full == 'No Data':
            domain_field = 'Mixed/No Data'
        elif major_group_full == 'No Data':
            domain_field = '{}/No Data'.format(major_group_seed)
        elif major_group_seed == 'Mixed':
            domain_field = 'Mixed/{}'.format(major_group_full)
        else:  # major_group_full == 'Mixed'
            domain_field = '{}/Mixed'.format(major_group_seed)
    else:
        # Rule 3: Handle standard A/B format (A or B could be C+D, so we can get A/C+D or C+D/B)
        domain_field = '{}/{}'.format(major_group_seed, major_group_full)
    return [
        family['rfam_acc'],
        domain_field,
        seed_groups,
        full_groups,
        family['rfam_id'],
        family['description'],
        family['type'],
    ]


def in_labels(group, labels):
    """
    True if the group name appears in any of the placement labels (e.g. 'Bacteria' in 'Bacteria+Firmicutes/Mixed').
    """
    return any(group.lower() in label.lower() for label in labels)


def get_placement_labels(line, cutoff):
    """
    Return the labels used to decide which group files a family goes into.

    Usually this is just the Domain field. Two exceptions:
    - Bacteria in seed but Eukaryota in full: the full hits are bacterial RNAs in eukaryotic
      assemblies (e.g. Wolbachia sRNAs in arthropod genomes), so only the seed label is used.
    - Seed mostly unclassified sequences (e.g. metagenome-derived seeds): the seed sequences
      with a known organism are classified with the same cutoff, and that label is added.
    """
    rfam_acc, domain_field = line[0], line[1]
    seed_part, _, full_part = domain_field.partition('/')
    if seed_part.split('+')[0] == 'Bacteria' and full_part.split('+')[0] == 'Eukaryota':
        return [seed_part]
    labels = [domain_field]
    if seed_part == 'unclassified sequences':
        classified = get_taxonomic_distribution(rfam_acc, DATA_SEED_PATH, exclude_unclassified=True)
        classified_group = get_major_group(classified, cutoff)
        if classified_group not in ('No Data', 'Mixed'):
            labels.append(classified_group)
    return labels


def write_output_files(data, cutoff, full_threshold=SUBGROUP_THRESHOLD,
                       presence_threshold=PRESENCE_THRESHOLD, presence_min_taxa=PRESENCE_MIN_TAXA,
                       seed_threshold=SEED_THRESHOLD, parent_seed_threshold=PARENT_SEED_THRESHOLD,
                       groups=None):
    """
    Generate output files. The thresholds are explained where their defaults are defined.
    If groups is given, only those groups' files are written (all groups are still computed,
    because parent files depend on their subgroups' families).
    """
    print("Generating group-specific CSV files...")
    header = ['Family', 'Domain', 'Seed groups', 'Full region groups',
              'Rfam ID', 'Description', 'RNA type']

    # Write all families to all-domains.csv
    with open(os.path.join(OUTPUT_DIR, 'all-domains.csv'), 'w') as f_out:
        csvwriter = csv.writer(f_out)
        csvwriter.writerow(header)
        for line in data:
            csvwriter.writerow(line)
    print("  Created {}".format(os.path.join(OUTPUT_DIR, 'all-domains.csv')))

    # Sort domains: subgroups first, then parents, then others
    # This ensures we know which families are in subgroups before writing parent files
    subgroups = SUBGROUPS
    # Use deterministic ordering for parent domains to keep CSV generation stable
    parents = sorted(set(SUBGROUP_PARENT.values()))
    other_domains = [d for d in DOMAINS if d not in parents and d != 'Other']
    sorted_domains = subgroups + parents + other_domains
    placement_labels = {line[0]: get_placement_labels(line, cutoff) for line in data}

    # Lineages with full region hits for each family and group, and in total for each group
    family_taxa = {line[0]: get_group_taxa(line[0]) for line in data}
    group_taxa_count = {}
    for group in ALL_GROUPS:
        group_taxa_count[group] = len(set().union(*(taxa.get(group, set()) for taxa in family_taxa.values())))

    def present_in(rfam_acc, group):
        """True if the family has full region hits in enough of the group's taxa (see PRESENCE_THRESHOLD)."""
        n = len(family_taxa[rfam_acc].get(group, ()))
        return n >= presence_min_taxa and n * 100.0 / group_taxa_count[group] >= presence_threshold

    # Seed sequences from each group, for each family
    family_seed = {line[0]: get_group_seed_counts(line[0]) for line in data}

    def in_seed(rfam_acc, group, threshold):
        """True if at least one seed sequence, and at least threshold percent of them, are from the group."""
        counts, total = family_seed[rfam_acc]
        n = counts.get(group, 0)
        return n >= 1 and n * 100.0 / total >= threshold

    def data_rules_include(line, domain, child_families):
        """
        Rules (B)-(D): True if the data place the family in the group file.
        For a parent domain, child_families gives the families in each subgroup file.
        """
        rfam_acc = line[0]
        full_groups = line[3]
        labels = placement_labels[rfam_acc]
        # (B) Subgroup file logic
        if domain in SUBGROUP_PARENT:
            parent = SUBGROUP_PARENT[domain]
            # (B1) Subgroup name appears in a placement label, or
            # (B2) subgroup threshold (share of hits), presence threshold (share of taxa) or
            # seed threshold (share of seed sequences): only if the parent domain is present in seed
            # This ensures subgroups are restricted to the scope of their parent
            # (prevents viral/bacterial contamination in eukaryotic subgroups like Fungi)
            return (in_labels(domain, labels) or
                    ((get_group_percentage(full_groups, domain) >= full_threshold or
                      present_in(rfam_acc, domain) or
                      in_seed(rfam_acc, domain, seed_threshold)) and
                     in_seed(rfam_acc, parent, parent_seed_threshold)))
        # (C) Parent domain file logic: the same rules as for subgroups, plus every
        # family in a child subgroup file (so each subgroup file is a subset of its parent's)
        if domain in parents:
            return (in_labels(domain, labels) or
                    ((get_group_percentage(full_groups, domain) >= full_threshold or
                      present_in(rfam_acc, domain) or
                      in_seed(rfam_acc, domain, seed_threshold)) and
                     in_seed(rfam_acc, domain, parent_seed_threshold)) or
                    any(rfam_acc in child_families[subgroup]
                        for subgroup, parent in SUBGROUP_PARENT.items() if parent == domain))
        # (D) Standard inclusion: domain name in a placement label
        return in_labels(domain, labels)

    # Track which families are written to each group file, and which ones the
    # rules without the hand-curated lists (WHITELIST and the data rules) would include
    group_families = {domain: set() for domain in sorted_domains}
    data_families = {domain: set() for domain in sorted_domains}

    # Write domain-specific files
    for domain in sorted_domains:
        rows = []
        for line in data:
            rfam_acc = line[0]
            if rfam_acc in WHITELIST:
                by_rules = SUBGROUP_PARENT.get(domain, domain) in ['Archaea', 'Bacteria', 'Eukaryota']
            else:
                by_rules = data_rules_include(line, domain, data_families)
            if by_rules:
                data_families[domain].add(rfam_acc)
            # (A) Hand-curated additions (a parent gets them through rule (C), except for
            # WHITELIST families, which must be listed for the parent too)
            if rfam_acc in GROUP_INCLUDE.get(domain, ()):
                include = True
            # (A2) Whitelist: include only in Archaea, Bacteria, Eukaryota and their subgroups
            elif rfam_acc in WHITELIST:
                include = SUBGROUP_PARENT.get(domain, domain) in ['Archaea', 'Bacteria', 'Eukaryota']
            # (B)-(D) Data rules
            else:
                include = data_rules_include(line, domain, group_families)
            # (E) Hand-curated removals, checked last
            if rfam_acc in GROUP_EXCLUDE.get(domain, ()):
                include = False
            if include:
                rows.append(line)
                group_families[domain].add(rfam_acc)

        if groups is None or domain in groups:
            filename = os.path.join(OUTPUT_DIR, '{}.csv'.format(domain.lower().replace(' ', '-')))
            with open(filename, 'w') as f_out:
                csvwriter = csv.writer(f_out)
                csvwriter.writerow(header)
                csvwriter.writerows(rows)
            print(f"  Created {filename}")

    # Every family in a subgroup file must also be in its parent's file
    for subgroup, parent in SUBGROUP_PARENT.items():
        missing = group_families[subgroup] - group_families[parent]
        if missing:
            raise ValueError(f"Families in {subgroup} but not in its parent {parent}: {sorted(missing)}")

    species_counts = write_species_files(data, header, group_families, data_families, groups)

    print("Done generating CSV files")
    write_lineage_counts(data, family_taxa, group_taxa_count)
    print_curation_report(data_families, family_taxa, group_taxa_count,
                          {line[0]: line[4] for line in data}, species_counts)


def write_species_files(data, header, group_families, data_families, groups=None):
    """
    Write a file for each species in SPECIES (see the comment there). data_families and group_families
    are the families the rules include in each group file, without and with the hand-curated lists;
    the species' families are added to both. Returns the hit and seed counts for each species.
    """
    species_counts = {}
    for species, info in SPECIES.items():
        counts = get_species_counts(info['ncbi_id'])
        species_counts[species] = counts
        gene_counts_header, gene_counts = [], {}
        gene_counts_file = os.path.join(DATA_SPECIES_PATH, '{}-gene-counts.csv'.format(species.lower()))
        if os.path.exists(gene_counts_file):
            with open(gene_counts_file) as f:
                reader = csv.reader(f)
                gene_counts_header = next(reader)[1:]
                gene_counts = {row[0]: row[1:] for row in reader}
        data_families[species] = set()
        group_families[species] = set()
        rows = []
        missing = []
        for line in data:
            rfam_acc = line[0]
            hits, seeds = counts.get(rfam_acc, (0, 0))
            by_rules = (hits > 0 or seeds > 0) and rfam_acc in group_families[info['parent']]
            if by_rules:
                data_families[species].add(rfam_acc)
            include = by_rules or rfam_acc in GROUP_INCLUDE.get(species, ())
            if rfam_acc in GROUP_EXCLUDE.get(species, ()):
                include = False
            if not include:
                continue
            group_families[species].add(rfam_acc)
            if rfam_acc in gene_counts:
                extra = gene_counts[rfam_acc]
            elif hits == 0:
                extra = [0] * len(gene_counts_header)
            else:  # hits not in the gene counts file: leave the columns empty
                extra = [''] * len(gene_counts_header)
                missing.append(rfam_acc)
            rows.append(line + [hits, seeds] + extra)
        if gene_counts_header and missing:
            print(f"  Warning: {len(missing)} families with {species} hits are not in {gene_counts_file} "
                  f"(e.g. {', '.join(missing[:5])}); it may be out of date")
        if groups is None or species in groups:
            filename = os.path.join(OUTPUT_DIR, '{}.csv'.format(species.lower()))
            with open(filename, 'w') as f_out:
                csvwriter = csv.writer(f_out)
                csvwriter.writerow(header + [f'{species} hits', f'{species} seed sequences'] + gene_counts_header)
                csvwriter.writerows(rows)
            print(f"  Created {filename}")
    return species_counts


def check_curated_lists(rfam_accs):
    """
    Check GROUP_INCLUDE and GROUP_EXCLUDE: groups must exist, accessions must be Rfam families,
    and a family cannot be both included in and excluded from the same group.
    """
    for name, curated in (('GROUP_INCLUDE', GROUP_INCLUDE), ('GROUP_EXCLUDE', GROUP_EXCLUDE)):
        for group, accs in curated.items():
            if group not in ALL_GROUPS and group not in SPECIES:
                raise ValueError(f"{name}: unknown group '{group}'")
            unknown = sorted(set(accs) - set(rfam_accs))
            if unknown:
                raise ValueError(f"{name}['{group}']: not Rfam families: {unknown}")
    for group in set(GROUP_INCLUDE) & set(GROUP_EXCLUDE):
        both = sorted(set(GROUP_INCLUDE[group]) & set(GROUP_EXCLUDE[group]))
        if both:
            raise ValueError(f"Families in both GROUP_INCLUDE and GROUP_EXCLUDE for {group}: {both}")


def write_lineage_counts(data, family_taxa, group_taxa_count):
    """
    Write the number of lineages with full region hits for each family and group, the counts used
    by the presence rule (PRESENCE_THRESHOLD), so that users can apply their own thresholds.
    The first row after the header gives each group's total: the lineages from that group with a
    full region hit to any family.
    """
    with open(os.path.join(OUTPUT_DIR, 'lineage-counts.csv'), 'w') as f_out:
        csvwriter = csv.writer(f_out)
        csvwriter.writerow(['Family', 'Rfam ID'] + ALL_GROUPS)
        csvwriter.writerow(['Total', ''] + [group_taxa_count[group] for group in ALL_GROUPS])
        for line in data:
            taxa = family_taxa[line[0]]
            csvwriter.writerow([line[0], line[4]] + [len(taxa.get(group, ())) for group in ALL_GROUPS])
    print("  Created {}".format(os.path.join(OUTPUT_DIR, 'lineage-counts.csv')))


def print_curation_report(data_families, family_taxa, group_taxa_count, rfam_ids, species_counts):
    """
    Report whether each GROUP_INCLUDE and GROUP_EXCLUDE entry is still needed: an entry is
    redundant if the other rules (WHITELIST and the data rules) already make the same decision.
    The number and share of the group's taxa with full region hits are shown (for a species, its numbers
    of hits and seed sequences), so large changes between releases stand out.
    """
    print("Hand-curated group lists (GROUP_INCLUDE / GROUP_EXCLUDE):")
    for name, curated, needed_if in (('include', GROUP_INCLUDE, False), ('exclude', GROUP_EXCLUDE, True)):
        for group, accs in curated.items():
            for rfam_acc in accs:
                by_data = rfam_acc in data_families[group]
                status = 'needed' if by_data == needed_if else 'redundant, can be removed'
                if group in SPECIES:
                    hits, seeds = species_counts[group].get(rfam_acc, (0, 0))
                    print(f"  {name} {rfam_acc} ({rfam_ids[rfam_acc]}) {group}: {hits} hits, "
                          f"{seeds} seed sequences; {status}")
                    continue
                n = len(family_taxa[rfam_acc].get(group, ()))
                print(f"  {name} {rfam_acc} ({rfam_ids[rfam_acc]}) {group}: hits in {n} of {group_taxa_count[group]} taxa "
                      f"({n * 100.0 / group_taxa_count[group]:.1f}%); {status}")

def update_summary():
    """
    Update summary.md file with per-file statistics and group classification counts.
    """
    import glob
    summary_file = os.path.join(OUTPUT_DIR, 'Readme.md')
    
    # Count families and clans in each CSV/clanin file
    file_stats = {}
    for csv_file in glob.glob(os.path.join(OUTPUT_DIR, '*.csv')):
        if csv_file.endswith(('all-domains.csv', 'lineage-counts.csv')):
            continue
        
        # Count families (rows in CSV, excluding header)
        family_count = 0
        with open(csv_file, 'r') as f:
            reader = csv.reader(f)
            next(reader)  # Skip header
            family_count = sum(1 for row in reader)
        
        # Count clans (lines in clanin file)
        clan_count = 0
        clanin_file = csv_file.replace('.csv', '.clanin')
        if os.path.exists(clanin_file):
            with open(clanin_file, 'r') as f:
                clan_count = sum(1 for line in f)
        
        # Extract domain/subgroup name from filename
        name = os.path.basename(csv_file).replace('.csv', '').replace('-', ' ')
        file_stats[name] = {'families': family_count, 'clans': clan_count}
    
    # Read all domain field values from all-domains.csv for pattern counts
    domain_counts = {}
    with open(os.path.join(OUTPUT_DIR, 'all-domains.csv'), 'r') as f:
        reader = csv.reader(f)
        next(reader)  # Skip header
        for row in reader:
            if len(row) >= 2:
                domain_field = row[1]
                domain_counts[domain_field] = domain_counts.get(domain_field, 0) + 1
    
    # Write summary
    with open(summary_file, 'w') as f_out:
        f_out.write("""# Summary

```
The number of Rfam families and clans for each group (number of lines in .csv / .clanin files):
""")
        # Write file statistics sorted by family count (descending)
        sorted_files = sorted(file_stats.items(), key=lambda x: (-x[1]['families'], x[0]))
        for name, stats in sorted_files:
            f_out.write(f"{stats['families']:7d} / {stats['clans']:<4d} {name}\n")
        
        f_out.write("\nDistribution of Domain field classifications:\n")
        f_out.write("(See ../Readme.md for explanation of Domain field format)\n")
        # Write all domain field values sorted by count
        sorted_domains = sorted(domain_counts.items(), key=lambda x: (-x[1], x[0]))
        for domain_field, count in sorted_domains:
            f_out.write(f"{count:7d} {domain_field}\n")
        
        f_out.write("```\n")


def generate_clanin_files(groups=None):
    """
    Generate group-specific clanin files from Rfam database clan information.
    
    For each group, creates a clanin file containing only clans with >1 family
    present in that group. Queries the database directly to get current clan membership.
    """
    print("Retrieving clan membership from database...")
    clan_data = get_clan_membership()
    
    print("Generating group-specific clanin files...")
    for domain in ALL_GROUPS + list(SPECIES):
        if domain == 'Other' or (groups is not None and domain not in groups):
            continue
        
        csv_filename = os.path.join(OUTPUT_DIR, '{}.csv'.format(domain.lower().replace(' ', '-')))
        clanin_filename = os.path.join(OUTPUT_DIR, '{}.clanin'.format(domain.lower().replace(' ', '-')))
        
        if not os.path.exists(csv_filename):
            continue
        
        # Extract Rfam IDs from domain CSV (5th column)
        domain_rfam_ids = set()
        with open(csv_filename, newline='') as csvfile:
            reader = csv.reader(csvfile)
            next(reader)  # Skip header
            for row in reader:
                if len(row) >= 5:
                    domain_rfam_ids.add(row[4].strip())
                else:
                    print(f"Skipping malformed row in {csv_filename}: {row}")
        
        # Write clanin file for this domain
        with open(clanin_filename, 'w') as outfile:
            for clan_acc in clan_data.keys():
                clan_rfam_ids = clan_data[clan_acc]
                # Only keep Rfam IDs present in this domain
                present = [rfam_id for rfam_id in clan_rfam_ids if rfam_id in domain_rfam_ids]
                # Only write clans with >1 family in this domain
                if len(present) > 1:
                    outfile.write(f"{clan_acc} {' '.join(present)}\n")
        
        print(f"  Created {clanin_filename}")
    
    print("Done generating clanin files")


def get_taxonomic_levels(tax_string):
    """
    Return the columns of taxonomic_levels.txt (TAXONOMIC_LEVELS) that a lineage is counted in.
    Domains and subgroups are found with get_lineage_groups(), as for the group files, so the counts
    agree with lineage-counts.csv; Chordata is the only level that is not a group.

    Example:
    'Eukaryota; Metazoa; Chordata; Craniata; ...; Homo' =>
        {'Eukaryota', 'Metazoa', 'Chordata', 'EnsemblVertebrates'}
    """
    groups = set(get_lineage_groups(tax_string)[1])
    taxa = {token.strip().rstrip('.') for token in tax_string.split(';')}
    if 'Metazoa' in groups and 'Chordata' in taxa:
        groups.add('Chordata')
    levels = {level for level in TAXONOMIC_LEVELS if level in groups}
    if levels & {'Archaea', 'Bacteria'}:
        levels.add('EnsemblBacteria')
    if 'Fungi' in levels:
        levels.add('EnsemblFungi')
    if 'Viridiplantae' in levels:
        levels.add('EnsemblPlants')
    if 'Chordata' in levels:
        levels.add('EnsemblVertebrates')
    elif 'Metazoa' in levels:
        levels.add('EnsemblMetazoa')
    elif 'Eukaryota' in levels and not levels & {'Fungi', 'Viridiplantae'}:
        levels.add('EnsemblProtists')
    return levels


def get_lineages(rfam_acc):
    """
    Return the lineages with full region hits for a family, identified by lineage string (see
    lineage_key()) as in lineage-counts.csv, and the columns of taxonomic_levels.txt each is counted in.

    Example:
    {'Eukaryota; Metazoa; Chordata; ...; Homo': {'Eukaryota', 'Metazoa', 'Chordata', 'EnsemblVertebrates'}, ...}
    """
    lineages = {}
    with open(os.path.join(DATA_FULL_REGION_PATH, '{}.csv'.format(rfam_acc)), 'r') as f:
        for tax_string, _, _ in csv.reader(f):
            lineages[lineage_key(tax_string)] = get_taxonomic_levels(tax_string)
    return lineages


def check_taxdump():
    """
    Stop with an error if the NCBI taxonomy files (see --precompute-taxdump) are missing.
    """
    missing = [name for name in TAXDUMP_FILES if not os.path.exists(os.path.join(TAXDUMP_PATH, name))]
    if missing:
        raise click.ClickException('{} not found in {}; download the NCBI taxonomy with '
                                   '--precompute-taxdump'.format(', '.join(missing), TAXDUMP_PATH))


def load_ncbi_taxonomy():
    """
    Read the NCBI taxonomy downloaded with --precompute-taxdump: the parent and the scientific name of
    each taxid, the taxids that NCBI has merged into another one (old => new), and the deleted taxids.
    """
    check_taxdump()

    def rows(name):
        with open(os.path.join(TAXDUMP_PATH, name), 'r') as f:
            for line in f:
                yield line.rstrip('\t|\n').split('\t|\t')

    parents = {int(row[0]): int(row[1]) for row in rows('nodes.dmp')}
    names = {int(row[0]): row[1] for row in rows('names.dmp') if row[3] == 'scientific name'}
    merged = {int(row[0]): int(row[1]) for row in rows('merged.dmp')}
    deleted = {int(row[0]) for row in rows('delnodes.dmp')}
    return parents, names, merged, deleted


def in_taxa(taxid, taxa, parents):
    """
    Return True if taxid is one of taxa or a descendant of one of them in the NCBI taxonomy.
    """
    while taxid not in taxa and parents[taxid] != taxid:
        taxid = parents[taxid]
    return taxid in taxa


def get_lca(taxids, parents):
    """
    Return the lowest common ancestor (LCA) of taxids in the NCBI taxonomy, i.e. the most specific
    taxon that contains all of them (parents: taxid => parent taxid; the root is its own parent),
    or None if there are no taxids.
    """
    path = None  # from the LCA so far up to the root
    for taxid in taxids:
        if path is None:
            path = [taxid]
            while parents[path[-1]] != path[-1]:
                path.append(parents[path[-1]])
            on_path = set(path)
            continue
        while taxid not in on_path:
            taxid = parents[taxid]
        if taxid != path[0]:
            path = path[path.index(taxid):]
            on_path = set(path)
    return path[0] if path else None


def write_taxonomic_levels():
    """
    Generate a file with the number of lineages observed at different taxonomic
    levels (including Chordata) and the lowest common ancestor (LCA)
    of each family, based on the full region hits.

    The counts are lineages, as in lineage-counts.csv. The LCAs are computed in the NCBI taxonomy
    (see --precompute-taxdump) from the taxids of all the sequences with full region hits, not from
    the lineage strings, whose taxon names mix NCBI's old and new names (e.g. Proteobacteria and
    Pseudomonadota), nor from the one representative taxid per lineage in the data files.
    """
    outside = {level: 'outside ' + level for level in TAXONOMIC_LEVELS}
    outside.update({
        'EnsemblBacteria': 'outside Archaea/Bacteria',
        'EnsemblFungi': 'outside Fungi',
        'EnsemblMetazoa': 'outside Metazoa excluding Chordata',
        'EnsemblPlants': 'outside Viridiplantae',
        'EnsemblProtists': 'outside Eukaryota excluding Fungi/Metazoa/Viridiplantae',
        'EnsemblVertebrates': 'outside Chordata',
    })
    parents, names, merged, deleted = load_ncbi_taxonomy()
    unique_names = None  # scientific name => taxid, for the names of a single taxon
    found = {'merged': set(), 'deleted': set(), 'not found': set(), 'placed by name': set()}
    outside_level = set()  # (taxid, level) left out of a level's LCA, see TAXONOMIC_LEVEL_TAXIDS

    def resolve(taxid, tax_string):
        """
        Return the taxid in the NCBI taxonomy for a taxid of the Rfam database: itself, the taxid it
        was merged into, or, if it was deleted or is not found, the lowest taxon of its lineage string
        whose scientific name is unique (None if there is none).
        """
        nonlocal unique_names
        if taxid in parents:
            return taxid
        if taxid in merged:
            found['merged'].add(taxid)
            return merged[taxid]
        found['deleted' if taxid in deleted else 'not found'].add(taxid)
        if unique_names is None:
            counts = {}
            for name in names.values():
                counts[name] = counts.get(name, 0) + 1
            unique_names = {name: t for t, name in names.items() if counts[name] == 1}
        taxa = [taxon.strip() for taxon in lineage_key(tax_string).split(';')]
        if taxa[-1] in DOMAINS:
            taxa.reverse() # a few lineages are stored from species to domain
        for taxon in reversed(taxa):
            if taxon in unique_names:
                found['placed by name'].add(taxid)
                return unique_names[taxon]
        return None

    family_taxids = get_family_taxids()
    mismatched = []
    filename = os.path.join(OUTPUT_DIR, TAXONOMIC_LEVELS_FILE)
    with open(filename, 'w') as f_out:
        csvwriter = csv.writer(f_out, delimiter='\t', lineterminator='\n')
        csvwriter.writerow(['Rfam_acc', 'Taxa', 'LCA'] + TAXONOMIC_LEVELS +
                           ['LCA_' + level for level in TAXONOMIC_LEVELS] +
                           ['LCA_taxid'] + ['LCA_{}_taxid'.format(level) for level in TAXONOMIC_LEVELS])
        for family in get_rfam_families():
            rfam_acc = family['rfam_acc']
            lineages = get_lineages(rfam_acc)
            # taxids of each lineage, resolved in the NCBI taxonomy
            lineage_taxids = {}
            for taxid, tax_string in family_taxids.get(rfam_acc, []):
                lineage_taxids.setdefault(lineage_key(tax_string), set()).add(resolve(taxid, tax_string))
            if set(lineage_taxids) != set(lineages):
                mismatched.append(rfam_acc)
            # LCA of each lineage, then of the lineages in each level
            lineage_lca = {key: get_lca((taxid for taxid in taxids if taxid is not None), parents)
                           for key, taxids in lineage_taxids.items() if key in lineages}
            lcas = [get_lca((lca for lca in lineage_lca.values() if lca is not None), parents)]
            counts = []
            for level in TAXONOMIC_LEVELS:
                keys = [key for key, levels in lineages.items() if level in levels]
                counts.append(len(keys))
                level_taxa = set(TAXONOMIC_LEVEL_TAXIDS[level])
                level_lcas = []
                for key in keys:
                    lca = lineage_lca.get(key)
                    if lca is None:
                        continue
                    if not in_taxa(lca, level_taxa, parents):
                        # use only the lineage's taxids that NCBI also places in the level
                        taxids = [taxid for taxid in lineage_taxids[key] if taxid is not None]
                        outside_level.update((taxid, level) for taxid in taxids
                                             if not in_taxa(taxid, level_taxa, parents))
                        lca = get_lca((taxid for taxid in taxids if in_taxa(taxid, level_taxa, parents)),
                                      parents)
                        if lca is None:
                            continue
                    level_lcas.append(lca)
                lcas.append(get_lca(level_lcas, parents))
            defaults = ['NA'] + [outside[level] for level in TAXONOMIC_LEVELS]
            lca_names = [names[lca] if lca is not None else default for lca, default in zip(lcas, defaults)]
            lca_taxids = [lca if lca is not None else 'NA' for lca in lcas]
            csvwriter.writerow([rfam_acc, len(lineages), lca_names[0]] + counts + lca_names[1:] + lca_taxids)
    print("  Created {}".format(filename))
    print("  NCBI taxonomy: {} (nodes.dmp of {})".format(
        TAXDUMP_PATH, date.fromtimestamp(os.path.getmtime(os.path.join(TAXDUMP_PATH, 'nodes.dmp')))))
    print("  Taxids with full region hits not in the NCBI taxonomy: {} merged into another taxid, "
          "{} deleted, {} not found; {} of the deleted or not found placed at a taxon of their lineage, "
          "{} left out".format(len(found['merged']), len(found['deleted']), len(found['not found']),
                               len(found['placed by name']),
                               len(found['deleted'] | found['not found']) - len(found['placed by name'])))
    if outside_level:
        print("  Taxids left out of a level's LCA because the NCBI taxonomy places them outside the level "
              "(see TAXONOMIC_LEVEL_TAXIDS): {}".format(', '.join(
                  '{} ({})'.format(taxid, level) for taxid, level in sorted(outside_level))))
    if mismatched:
        print("  Warning: for {} families ({}), the lineages of the taxids in the database differ from "
              "the lineages in {}; run --precompute-full again".format(
                  len(mismatched), ', '.join(mismatched[:5]) + (', ...' if len(mismatched) > 5 else ''),
                  DATA_FULL_REGION_PATH))


@click.command(context_settings={'help_option_names': ['-h', '--help']})
@click.option('--precompute-seed', is_flag=True, required=False, help='Store seed data files')
@click.option('--precompute-full', is_flag=True, required=False, help='Store full data files')
@click.option('--precompute-taxdump', is_flag=True, required=False,
              help=f'Download the NCBI taxonomy to {TAXDUMP_PATH}, used for taxonomic_levels.txt')
@click.option('--cutoff', required=False, default=DOMAIN_CUTOFF, type=click.IntRange(51, 100),
              help='Minimum percent of hits from one group (51-100)')
@click.option('--full-threshold', required=False, default=SUBGROUP_THRESHOLD,
              type=click.FloatRange(0, 100),
              help='Include a family in a group file if at least this percent of its full region hits '
                   f'are from the group (0-100, default {SUBGROUP_THRESHOLD})')
@click.option('--presence-threshold', required=False, default=PRESENCE_THRESHOLD,
              type=click.FloatRange(0, 100),
              help='Include a family in a group file if it has full region hits in at least this percent '
                   f'of the group\'s taxa, and in at least --presence-min-taxa of them (0-100, '
                   f'default {PRESENCE_THRESHOLD})')
@click.option('--presence-min-taxa', required=False, default=PRESENCE_MIN_TAXA, type=click.IntRange(1),
              help=f'Minimum number of the group\'s taxa for --presence-threshold (default {PRESENCE_MIN_TAXA})')
@click.option('--seed-threshold', required=False, default=SEED_THRESHOLD, type=click.FloatRange(0, 100),
              help='Include a family in a group file if at least this percent of its seed sequences, '
                   f'and at least one, are from the group (0-100, default {SEED_THRESHOLD}: any one)')
@click.option('--parent-seed-threshold', required=False, default=PARENT_SEED_THRESHOLD,
              type=click.FloatRange(0, 100),
              help='Apply the three rules above (--full-threshold, --presence-threshold, '
                   '--seed-threshold) only if at least this percent of the seed sequences, and '
                   'at least one, are from the parent domain of the group (for a domain, the domain '
                   f'itself) (0-100, default {PARENT_SEED_THRESHOLD}: any one)')
@click.option('--out-dir', required=False, default=OUTPUT_DIR, type=click.Path(file_okay=False),
              help=f'Directory for the output files, created if needed (default {OUTPUT_DIR})')
@click.option('--groups', required=False, default=None,
              help='Comma-separated groups or species whose .csv and .clanin files to write, e.g. '
                   'Viridiplantae,Metazoa,Human (default: all). all-domains.csv and lineage-counts.csv '
                   'are always written; the summary (Readme.md) and taxonomic_levels.txt are written '
                   'only for all groups')
def main(precompute_seed, precompute_full, precompute_taxdump, cutoff, full_threshold,
         presence_threshold, presence_min_taxa, seed_threshold, parent_seed_threshold, out_dir, groups):
    global OUTPUT_DIR
    OUTPUT_DIR = out_dir
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    if groups is not None:
        known = {group.lower().replace(' ', '-'): group
                 for group in ALL_GROUPS + list(SPECIES) if group != 'Other'}
        requested = [name.strip().lower().replace(' ', '-') for name in groups.split(',') if name.strip()]
        unknown = [name for name in requested if name not in known]
        if unknown or not requested:
            raise click.BadParameter(f"unknown group(s): {', '.join(unknown) or groups}; "
                                     f"choose from {', '.join(sorted(known.values()))}",
                                     param_hint='--groups')
        groups = [known[name] for name in requested]
    if precompute_seed:
        precompute_taxonomic_information('seed')
    if precompute_full:
        precompute_taxonomic_information('full')
    if precompute_taxdump:
        download_taxdump()
    if groups is None:
        check_taxdump()  # before writing any file

    families = get_rfam_families()
    check_curated_lists([family['rfam_acc'] for family in families])

    data = []
    for family in families:
        data.append(analyse_seed_full_taxonomic_distribution(family, cutoff))

    write_output_files(data, cutoff, full_threshold, presence_threshold, presence_min_taxa,
                       seed_threshold, parent_seed_threshold, groups)
    # Like the summary, taxonomic_levels.txt describes all families, so skip it when only some
    # group files are written
    if groups is None:
        write_taxonomic_levels()

    # Generate domain-specific clanin files from database
    generate_clanin_files(groups)

    # Summary counts lines in the .clanin files, so it must run after generate_clanin_files().
    # It describes the whole set of group files, so skip it when only some are written.
    if groups is None:
        update_summary()


if __name__ == '__main__':
    main()
