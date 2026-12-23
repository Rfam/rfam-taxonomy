# Rfam Taxonomy

Based on **Rfam 15.2** (December 2026). See [releases](https://github.com/Rfam/rfam-taxonomy/releases) for previous versions.

This repository contains the code and data for analysing the taxonomic distribution
of the [Rfam](https://rfam.org) families. The goal is to identify taxonomic group-specific
subsets of Rfam covariance models for annotating bacterial, eukaryotic,
and other genomes or sequence datasets with the [Infernal](http://eddylab.org/infernal) software.

The code uses the Rfam [public MySQL database](https://rfam.readthedocs.io/en/latest/database.html)
to compare the taxonomic groups (domains and subgroups) of sequences from the manually curated
[seed alignments](https://rfam.readthedocs.io/en/latest/glossary.html)
and the automatically identified [full region](https://rfam.readthedocs.io/en/latest/glossary.html) hits.

:open_file_folder: The results are organised in several files in the [domains folder](./domains).
Each group (domain or subgroup) has both a `.csv` file and a `.clanin` file:

- **CSV files** contain seven columns with family and taxonomic information
- **Clanin files** list Rfam clan membership for families in that group, useful for `cmscan --clanin` when using modified CM files

Two files cover all families: `all-domains.csv` (the same seven columns, for every family) and `lineage-counts.csv`, which gives for each family the number of lineages in each group with a full region hit, after a first row (`Total`) with each group's number of lineages with a hit to any family. Together they contain the numbers behind the data rules below (the hand-curated lists are in `rfam-taxonomy.py`), so you can apply your own thresholds when parsing them.

`human.csv` and `human.clanin` list the families found in the human genome, with extra columns on how many of each family's human hits are genes and how many are pseudogenes (see [The human file](#the-human-file)).

CSV files contain seven columns:

1. `Family` = Rfam accession (e.g. RF00001)
2. `Domain` = Taxonomic classification where the family is found (:grey_exclamation: this is the most important column)
3. `Seed groups` = All taxonomic groups (domains and subgroups) from the seed alignment
4. `Full region groups` = All taxonomic groups (domains and subgroups) from full region hits
5. `Rfam ID` = Rfam identifier (e.g. 5S_rRNA)
6. `Description` = Family description
7. `RNA type` = One of Rfam [RNA types](https://rfam.readthedocs.io/en/latest/searching-rfam.html#search-by-entry-type).

## Rules for the `Domain` field

The `Domain` field (column 2) is determined by the following rules:

- **Single group** (e.g., _Bacteria_, _Eukaryota_): Used if the majority of hits (≥90%) are from the same group in both seed and full region hits.
- **A+B**: If multiple groups are each ≥90% within a single dataset (seed or full), they are joined with `+` (e.g., _Eukaryota+Fungi_). This occurs with parent/subgroup relationships where the subgroup's sequences contribute to both the parent and subgroup counts, allowing both to exceed 90%.
- **A/B**: If seed and full region groups are different, the field is `<seed group>/<full region group>`. For example, _Viruses/Eukaryota_ means the seed alignment is mostly Viruses and the full region hits are mostly Eukaryota. This also applies to parent/subgroup pairs when they differ between seed and full.
- **Mixed**: Used if there is no single group where the family occurs (i.e., no group is above the cutoff and the distribution is ambiguous). For example, 5S rRNA [RF00001](http://rfam.org/family/RF00001) is found in _Bacteria_, _Archaea_, and _Eukaryota_.
- **A/Mixed** or **Mixed/B**: If one of the seed or full region groups is `Mixed`, the field is shown as `<seed group>/Mixed` or `Mixed/<full region group>`.
- **A/No Data** or **No Data/B**: If there is no data for a family in either the seed or full region, the field is shown as `<seed group>/No Data`, `No Data/<full region group>`, or `No Data` if both lack data.

### Parent-child domain relationships

Some taxonomic groups are considered subgroups of major domains. As of now, parent domains must be one of the major taxonomic domains: _Archaea_, _Bacteria_, _Eukaryota_, _Viruses_, _Viroids_, or _Other_.

**Biological domains (top-level):**
- _Archaea_
- _Bacteria_
- _Eukaryota_
- _Viruses_
- _Viroids_
- _unclassified sequences_
- _Other_

**Currently defined subgroups:**

- **Eukaryota subgroups:** _Fungi_, _Viridiplantae_, _Metazoa_, _Amoebozoa_, _Alveolata_, _Stramenopiles_
- **Bacteria subgroups:** _Proteobacteria_, _Firmicutes_, _Actinobacteria_, _Bacteroidetes_, _Cyanobacteria_
- **Archaea subgroups:** _Euryarchaeota_, _Crenarchaeota_, _Thaumarchaeota_
- **Virus subgroups:** _Flaviviridae_, _Coronaviridae_, _Retroviridae_, _Herpesviridae_, _Picornaviridae_, _Orthomyxoviridae_

Subgroups are also matched under their current NCBI Taxonomy names, which Rfam lineages contain alongside the older ones (e.g. _Pseudomonadota_ is counted as _Proteobacteria_, _Bacillota_ as _Firmicutes_, _Actinomycetota_ as _Actinobacteria_); the full list is `SUBGROUP_SYNONYMS` in `rfam-taxonomy.py`.

Families whose seed is mostly _Bacteria_ but whose full region hits are mostly _Eukaryota_ (e.g. _Wolbachia_ sRNAs found in arthropod genome assemblies) are assigned to group files by their seed: they appear in `bacteria.csv` and the matching bacterial subgroup file, but not in `eukaryota.csv` or a eukaryotic subgroup file. Their `Domain` field in `all-domains.csv` is unchanged (e.g. _Bacteria+Proteobacteria/Eukaryota+Metazoa_).

A family is included in a group file (domain or subgroup) if the group appears in its `Domain` field, or if at least one of its seed sequences is from the group's parent domain (for a domain, the domain itself; `PARENT_SEED_THRESHOLD` in `rfam-taxonomy.py`) and any of these holds:

- at least 5% of its full region hits are from the group (`SUBGROUP_THRESHOLD`), or
- it has full region hits in at least 5% of the group's taxa, and in at least 3 of them (`PRESENCE_THRESHOLD` and `PRESENCE_MIN_TAXA`). A group's taxa are the distinct lineages from that group with a full region hit to any Rfam family; the lineages stored in the Rfam database stop at the genus in most cases, so this is roughly the share of the group's genera (the counts are in `lineage-counts.csv`). A lineage is counted once however many species in it have hits, but lineages are compared as lineage strings, so a genus stored under both an older and a newer NCBI lineage (e.g. with and without `Sar` above Alveolata) is counted twice, or
- at least one of its seed sequences is from the group (`SEED_THRESHOLD`).

These thresholds are deliberately permissive: a family wrongly left out of a group file loses its hits without any sign that they are missing, while a family wrongly included mostly costs search time. The requirement of a seed sequence from the parent domain keeps out families whose hits in a group are probably contamination, for example a bacterial sRNA with full region hits in a few eukaryotic genome assemblies. A seed sequence whose taxonomy in the Rfam database is wrong can still bring a family into an unrelated group (e.g. some flavivirus families into bacterial and animal files); the known cases, where the family has no hits in the group, are removed with `GROUP_EXCLUDE`.

The presence condition catches RNAs found throughout a group whose hits are outnumbered by copies in other groups. For example, U6 snRNA ([RF00026](http://rfam.org/family/RF00026)) has hits in 95% of fungal taxa, but fewer than 2% of its hits are from Fungi, because animal and plant genomes carry hundreds of U6 copies and pseudogenes each. The seed condition catches RNAs restricted to a few lineages of a group, such as the yeast snoRNAs snoZ122 ([RF00343](http://rfam.org/family/RF00343)) and snoZ196 ([RF00134](http://rfam.org/family/RF00134)): about a quarter of their seed sequences are fungal, but under 1.5% of their full region hits. Every family in a subgroup file is also in its parent domain's file. So, for example, `bacteria.csv` contains the families that are mostly bacterial plus families with a bacterial minority.

Families whose seed is mostly _unclassified sequences_ (e.g. seeds built from metagenomic sequences) are also assigned using only the seed sequences from known organisms: if those are ≥90% from one group, the family is also included in that group's file. Their `Domain` field is unchanged and they remain in `unclassified-sequences.csv`.

5S rRNA ([RF00001](http://rfam.org/family/RF00001)), tRNA ([RF00005](http://rfam.org/family/RF00005)) and tRNA-Sec ([RF01852](http://rfam.org/family/RF01852)) are always included in the _Archaea_, _Bacteria_ and _Eukaryota_ files and in all of their subgroup files, whatever their `Domain` field (`WHITELIST` in `rfam-taxonomy.py`). They are not added to the _Viruses_, _Viroids_ or _unclassified sequences_ files, except that tRNA is added to `viruses.csv` and `herpesviridae.csv` by `GROUP_INCLUDE` (below), because bacteriophage, giant virus and some herpesvirus genomes carry tRNA genes.

Two hand-curated lists in `rfam-taxonomy.py` correct the rules above for specific families and groups:

- `GROUP_INCLUDE` adds families to a group file (and so to its parent domain's file) that the rules miss, usually because the RNA is present in only part of the group. For example, SNORD36 ([RF00049](http://rfam.org/family/RF00049)) is in `fungi.csv` although it has no fungal seed sequence and hits under 5% of fungal taxa. Some entries also include a family whose seed has no sequence from the group's parent domain, when the evidence is clear that its hits there are real: CRISPR-DR2 ([RF01315](http://rfam.org/family/RF01315)) in `crenarchaeota.csv`, and the bacterial SRP RNA ([RF00169](http://rfam.org/family/RF00169)) in `viridiplantae.csv` for plastid SRP RNA.
- Rfam does not yet have mitochondrial or plastid rRNA families. Organellar rRNA is annotated by the bacterial SSU and LSU rRNA models ([RF00177](http://rfam.org/family/RF00177), [RF02541](http://rfam.org/family/RF02541)), so `GROUP_INCLUDE` adds both to every eukaryotic subgroup file (and so to `eukaryota.csv`) as stand-ins, until Rfam has organellar rRNA families. Their hits in eukaryotic sequences are therefore usually mitochondrial or plastid rRNA (or organellar DNA inserted in the nuclear genome), not bacterial contamination.
- `GROUP_EXCLUDE` removes families from a group file that the rules include, where all their hits in the group are weak, near the gathering threshold (GA): for example the animal microRNA mir-16 ([RF00254](http://rfam.org/family/RF00254)) from `viridiplantae.csv` and `alveolata.csv`, the iron-response element IRE_II ([RF02253](http://rfam.org/family/RF02253)) from `viridiplantae.csv`, and 18 plant families with no animal seed sequence, such as the plant microRNA MIR475 ([RF00721](http://rfam.org/family/RF00721)), from `metazoa.csv` (all their animal hits are within 15 bits of GA). It is checked after every other rule. Excluding a family from a parent domain file while a subgroup file still includes it is an error.

Each entry has a comment giving the reason. Both lists need re-checking at each Rfam release: every run prints a report saying, for each entry, whether the rules alone would now make the same decision (if so, the entry is redundant and can be removed), and how many of the group's taxa have hits to the family.

When both a parent domain and its subgroup each account for ≥90% of the sequences in both the seed and full datasets (because subgroup sequences are counted toward both the subgroup and its parent), and the resulting major group labels for seed and full are the same and use this pattern, the `Domain` field is shown as `Parent+Subgroup` (e.g., _Eukaryota+Fungi_). This helps clarify cases where a family is strongly represented in both a major domain and a specific subgroup.

In the `Seed groups` and `Full region groups` columns (columns 3 and 4), subgroups are displayed with their parent prefix using a colon separator to indicate the hierarchical relationship (e.g., _Eukaryota:Fungi_). The percentages for subgroups are also included in their parent domain's percentage.

:white_check_mark: View [summary](./domains/Readme.md) with the number of families observed in each group.

## The human file

`human.csv` lists the Rfam families found in the human genome, for annotating human sequences (`human.clanin` is its clan file). A family is included if at least one of its significant full region hits, or at least one of its seed sequences, is on a human sequence (NCBI taxid 9606), and it is in `metazoa.csv`. In Rfam 15.2 this gives 1,106 families: 1,103 with significant hits in the human genome (all of them on the chromosomes or the mitochondrial genome) and 3 human RNAs that are in their seed but have no significant hit (IRES_APC, mir-1224 and mir-297). Two families whose human seed sequence comes from a virus integrated in a human sequence are left out with `GROUP_EXCLUDE` (VA, [RF00102](http://rfam.org/family/RF00102), adenovirus; HIV_PBS, [RF00375](http://rfam.org/family/RF00375), HIV-1). The requirement to be in `metazoa.csv` leaves out one family, the archaeal LSU rRNA ([RF02540](http://rfam.org/family/RF02540)), whose five human hits are nuclear copies of part of the mitochondrial LSU rRNA gene; the mitochondrial LSU rRNA itself is found by the bacterial LSU rRNA model ([RF02541](http://rfam.org/family/RF02541)), which is in `metazoa.csv`. The rule is defined for any species in `SPECIES` in `rfam-taxonomy.py`, so files for other species can be added the same way.

A family in `human.csv` has hits in the human genome, but that does not make every hit a gene. Many RNA genes have hundreds of pseudogenes or copies in repeats, which the family's model also finds: for example, U6 snRNA has 5 genes and over 1,200 pseudogenes, and 7SK RNA has 1 gene and over 270 pseudogenes. `human.csv` cannot tell which of the hits in your own search are genes, but six extra columns show what to expect for each family:

8. `Human hits` = number of significant full region hits on human sequences in Rfam: the GRCh38 assembly, including its alternate loci and patches
9. `Human seed sequences` = number of human sequences in the seed alignment
10. `Functional gene hits` = hits that match a gene that [HGNC](https://www.genenames.org) lists as a gene and not as a pseudogene (e.g. _RNU6-1_)
11. `Pseudogene hits` = hits that match an HGNC pseudogene (e.g. _RNU6-123P_), or a gene without an HGNC symbol that GENCODE or RefSeq label as a pseudogene
12. `mRNA/lncRNA exon hits` = other hits in an exon of an HGNC protein-coding or long non-coding RNA gene. For cis-regulatory elements (e.g. the histone 3' UTR stem-loop and SECIS elements) these are usually the functional copies; for other families they are often repeat-derived copies in an untranslated region
13. `Other hits` = all other hits: in an intron, in unannotated sequence, or matching only an automatically predicted gene without an HGNC symbol (such predictions are often themselves made with Rfam models)

Columns 10 to 13 count only hits on the primary assembly (the chromosomes, the unlocalized and unplaced scaffolds and the mitochondrial genome), so they add up to fewer than `Human hits`: hits on alternate loci and patches repeat sequences of the primary assembly. A hit matches a gene if they are on the same strand and the overlap covers at least half of the hit and at least a quarter of the gene; genes come from the GENCODE and NCBI RefSeq annotations of GRCh38 (RefSeq is the source for tRNA genes, which GENCODE annotates separately), and gene and pseudogene status from HGNC. Intronic hits are not counted as matching the protein-coding or lncRNA gene they are in. If a hit matches both a gene and a pseudogene, the one with the larger overlap decides. Some examples (primary assembly hits):

| Family | Functional gene | Pseudogene | mRNA/lncRNA exon | Other |
|---|---:|---:|---:|---:|
| U6 ([RF00026](http://rfam.org/family/RF00026)) | 5 | 1,295 | 1 | 46 |
| 7SK ([RF00100](http://rfam.org/family/RF00100)) | 1 | 279 | 2 | 37 |
| Metazoa_SRP ([RF00017](http://rfam.org/family/RF00017)) | 3 | 224 | 1 | 11 |
| 5S_rRNA ([RF00001](http://rfam.org/family/RF00001)) | 17 | 297 | 0 | 53 |
| tRNA ([RF00005](http://rfam.org/family/RF00005)) | 454 | 28 | 3 | 296 |
| Y_RNA ([RF00019](http://rfam.org/family/RF00019)) | 4 | 67 | 21 | 645 |
| let-7 ([RF00027](http://rfam.org/family/RF00027)) | 12 | 0 | 0 | 0 |
| Histone3 ([RF00032](http://rfam.org/family/RF00032)) | 0 | 0 | 47 | 4 |

The counts depend on the annotation: a hit to an unannotated pseudogene is counted in `Other hits`, and genes missing from the annotation make `Functional gene hits` too low (for example, about 90 of HGNC's tRNA genes have no coordinates in either annotation). The counts in this repository were made with GENCODE release 50 (Ensembl 116), the NCBI RefSeq annotation of GRCh38.p14 (GCF_000001405.40-RS_2026_11) and the HGNC complete set of 23 November 2026, by `scripts/human_gene_counts.py` (see [Updating the data](#updating-the-data)), which writes them to `data-species/human-gene-counts.csv`; `rfam-taxonomy.py` adds them to `human.csv`.

## Taxonomic levels and lowest common ancestors

[taxonomic_levels.txt](./domains/taxonomic_levels.txt) is a tab-separated file that gives, for each family, the number of lineages with full region hits and their lowest common ancestor (LCA) within several taxonomic levels, for example to choose the families to search for in a genome of a given species. Its columns are:

- `Rfam_acc` = Rfam accession
- `Taxa` = number of lineages with full region hits. As in `lineage-counts.csv`, a lineage is a lineage string in the Rfam database, which stops at the genus in most cases, so this is roughly the number of genera. A genus stored under both an older and a current NCBI lineage is counted twice.
- `LCA` = the lowest common ancestor of all full region hits: the most specific taxon in the NCBI taxonomy that contains all the sequences with hits (`cellular organisms` if they are from more than one domain, `root` if they also include viruses or other sequences, `NA` if there are no hits)
- `Archaea`, `Bacteria`, `Eukaryota`, `Fungi`, `Metazoa`, `Chordata` and `Viridiplantae` = number of lineages within each of these taxa. Domains, _Fungi_, _Metazoa_ and _Viridiplantae_ are found in the same way as for the group files (including the current NCBI names of renamed taxa), so these counts are the same as in `lineage-counts.csv`.
- `EnsemblBacteria` (_Archaea_ and _Bacteria_), `EnsemblFungi` (_Fungi_), `EnsemblMetazoa` (_Metazoa_ excluding _Chordata_), `EnsemblPlants` (_Viridiplantae_), `EnsemblProtists` (_Eukaryota_ excluding _Fungi_, _Metazoa_ and _Viridiplantae_) and `EnsemblVertebrates` (_Chordata_) = number of lineages within each of these approximations of the [Ensembl](https://www.ensembl.org) divisions (see below)
- `LCA_<level>` = the lowest common ancestor of the full region hits within each of the 13 levels above, or `outside <level>` if there are none (`outside Archaea/Bacteria`, `outside Metazoa excluding Chordata`, `outside Eukaryota excluding Fungi/Metazoa/Viridiplantae` and `outside Chordata` for the Ensembl columns)
- `LCA_taxid` and `LCA_<level>_taxid` = the NCBI taxids of these LCAs (`NA` if there are no hits in the level). Taxon names are not always unique, so use the taxids to identify the LCAs.

The LCAs are computed in the NCBI taxonomy from the taxids of all the sequences with significant full region hits, not from the taxon names in the Rfam lineage strings, which mix older and current NCBI names (e.g. _Proteobacteria_ and _Pseudomonadota_). The NCBI taxonomy is more recent than the Rfam database: taxids that NCBI has since merged are mapped to the current taxid, and deleted taxids are placed at the lowest taxon of their lineage that has a unique name. A lineage is counted in a level by its lineage string, but its taxids are left out of the level's LCA if the NCBI taxonomy places them outside the level. So in a few families a count can be above 0 while the LCA says `outside <level>`: in Rfam 15.2 the archaeon with taxid 745377 has a bacterial lineage string, which gives 7 families a `Bacteria` count of 1 but no bacterial LCA. The file in this repository was made with the NCBI taxonomy of 22 December 2026.

The Ensembl columns approximate the Ensembl divisions by taxonomy. The known differences, from the species lists of Ensembl's REST API in December 2026, are:

- Ensembl Plants includes three red algae (_Chondrus crispus_, _Cyanidioschyzon merolae_ and _Galdieria sulphuraria_), which are counted here in `EnsemblProtists`; 34 families have red algal lineages.
- Ensembl Metazoa includes amphioxus (_Branchiostoma lanceolatum_, a cephalochordate), which is counted here in `EnsemblVertebrates`; 153 families have cephalochordate lineages. The vertebrate site, like `EnsemblVertebrates`, includes two tunicates (_Ciona intestinalis_ and _Ciona savignyi_), and it also has three reference species from other divisions (_Caenorhabditis elegans_, _Drosophila melanogaster_ and _Saccharomyces cerevisiae_).
- Ensembl Bacteria also includes Archaea, as `EnsemblBacteria` does. Ensembl Fungi and Ensembl Protists match `EnsemblFungi` and `EnsemblProtists`.

## Retrieving the data

The latest version of the files can be retrieved directly from GitHub using the following URL format:

- https://raw.githubusercontent.com/Rfam/rfam-taxonomy/master/domains/all-domains.csv
- https://raw.githubusercontent.com/Rfam/rfam-taxonomy/master/domains/lineage-counts.csv
- https://raw.githubusercontent.com/Rfam/rfam-taxonomy/master/domains/taxonomic_levels.txt
- https://raw.githubusercontent.com/Rfam/rfam-taxonomy/master/domains/archaea.csv
- https://raw.githubusercontent.com/Rfam/rfam-taxonomy/master/domains/archaea.clanin
- https://raw.githubusercontent.com/Rfam/rfam-taxonomy/master/domains/bacteria.csv
- https://raw.githubusercontent.com/Rfam/rfam-taxonomy/master/domains/bacteria.clanin
- https://raw.githubusercontent.com/Rfam/rfam-taxonomy/master/domains/eukaryota.csv
- https://raw.githubusercontent.com/Rfam/rfam-taxonomy/master/domains/eukaryota.clanin
- https://raw.githubusercontent.com/Rfam/rfam-taxonomy/master/domains/viruses.csv
- https://raw.githubusercontent.com/Rfam/rfam-taxonomy/master/domains/viruses.clanin
- https://raw.githubusercontent.com/Rfam/rfam-taxonomy/master/domains/viroids.csv
- https://raw.githubusercontent.com/Rfam/rfam-taxonomy/master/domains/viroids.clanin
- https://raw.githubusercontent.com/Rfam/rfam-taxonomy/master/domains/unclassified-sequences.csv
- https://raw.githubusercontent.com/Rfam/rfam-taxonomy/master/domains/unclassified-sequences.clanin
- https://raw.githubusercontent.com/Rfam/rfam-taxonomy/master/domains/human.csv
- https://raw.githubusercontent.com/Rfam/rfam-taxonomy/master/domains/human.clanin

In addition to the domain-level files listed above, CSV and clanin files are also available for the following subgroups: Archaea (**euryarchaeota**, **crenarchaeota**, **thaumarchaeota**); Bacteria (**proteobacteria**, **firmicutes**, **actinobacteria**, **bacteroidetes**, **cyanobacteria**); Eukaryota (**fungi**, **viridiplantae**, **metazoa**, **amoebozoa**, **alveolata**, **stramenopiles**); Viruses (**flaviviridae**, **coronaviridae**, **retroviridae**, **herpesviridae**, **picornaviridae**, **orthomyxoviridae**). These files follow the same URL pattern as the domain files.

It is also possible to download the data and use it locally or regenerate the files (see the **Installation** section below).

## Example use cases

- If you are interested in a subset of Rfam families that match Bacteria, you can use the [bacteria.csv](./domains/bacteria.csv) file. For example, the following command generates a `bacteria.cm` file with a subset of Rfam covariance models that can be used with the Infernal _cmscan_ program:

    ```
    curl https://raw.githubusercontent.com/Rfam/rfam-taxonomy/master/domains/bacteria.csv | \
    cut -f 1,1 -d ',' | \
    tail -n +2 | \
    cmfetch -o bacteria.cm -f Rfam.cm.gz -
    ```

    where _cmfetch_ is part of the Infernal suite and `Rfam.cm.gz` can be downloaded from `ftp://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/Rfam.cm.gz`.

    The same approach works for any group (e.g. archaea or fungi) by just replacing `bacteria` in the command above with the name of the group.

    **Note for subgroups:** Subgroup files like [fungi.csv](./domains/fungi.csv) contain four types of families: (1) families that are ≥90% from that subgroup in the seed, the full region hits, or both (the subgroup appears in the Domain field, e.g. `Eukaryota+Fungi` or `Eukaryota+Fungi/Eukaryota`); (2) families with at least one seed sequence from the parent domain and either ≥5% of their full region hits from the subgroup, hits in ≥5% (and at least 3) of the subgroup's taxa, or at least one seed sequence from the subgroup, whatever their Domain field (it can be the parent, e.g. `Eukaryota`, another subgroup, or `Mixed`); (3) 5S rRNA, tRNA and tRNA-Sec, which are included in every Archaea, Bacteria and Eukaryota file and their subgroup files; and (4) families added by hand (`GROUP_INCLUDE`). Families listed in `GROUP_EXCLUDE` for the subgroup are left out. To extract only families that are ≥90% from a subgroup in the seed or the full region hits, filter the Domain field (column 2):

    ```
    # Get only families that are ≥90% Fungi in the seed or the full region hits
    curl https://raw.githubusercontent.com/Rfam/rfam-taxonomy/master/domains/fungi.csv | \
    awk -F',' '$2 ~ /(^|[+\/])Fungi([+\/]|$)/ {print $1}' | \
    cmfetch -o fungi-90pct.cm -f Rfam.cm.gz -
    ```

- To search sequences with a group's models, press the CM file with _cmpress_ (once, before the first search), download the group's `.clanin` file, and run _cmscan_ with the options Rfam uses for genome annotation (see the [Rfam documentation](https://docs.rfam.org/en/latest/genome-annotation.html)). For example, for 2.5 million nucleotides of bacterial sequence in `sequences.fa`:

    ```
    cmpress bacteria.cm
    curl -O https://raw.githubusercontent.com/Rfam/rfam-taxonomy/master/domains/bacteria.clanin
    cmscan -Z 5 --cut_ga --rfam --nohmmonly --cpu 4 --fmt 2 --clanin bacteria.clanin \
        --tblout results.tbl bacteria.cm sequences.fa > results.cmscan
    ```

    `--cut_ga` reports only hits that score at least the family's gathering threshold (GA), the threshold Rfam uses for its own annotation; without it, _cmscan_ reports every hit with an E-value of 10 or less, which includes many false positives. `--rfam` uses the stricter, faster filter settings with which the GA thresholds were set, and `--nohmmonly` searches every model as a CM, including models with no base pairs. Leaving out `--rfam` makes the search more sensitive but slower, mainly for small inputs: it can find a few more hits above GA. `-Z` makes the E-values correct: it is the total length of the sequences in millions of nucleotides, times two because both strands are searched (`esl-seqstat sequences.fa` prints the total length).

    The `.clanin` files contain clan membership information for the families in each group, so that _cmscan_ correctly handles competing models from the same clan when using a subset of the Rfam models. The `--clanin` option must be used with `--fmt 2` and `--tblout`.

    **Additional clan-related options:**
    - `--oclan`: Only mark overlaps between models in the same clan (requires `--clanin`, `--fmt 2`, and `--tblout`)
    - `--oskip`: Omit lower-scoring overlapping hits from the tabular output file (requires `--fmt 2` and `--tblout`). When combined with `--oclan`, only omits overlaps within the same clan. Without `--oskip`, the overlapping hits are marked with `=` in the tabular output, and `grep -v " = " results.tbl` removes them, as in the Rfam documentation.

    Example using all clan options:
    ```
    cmscan -Z 5 --cut_ga --rfam --nohmmonly --cpu 4 --fmt 2 --clanin bacteria.clanin --oclan --oskip \
        --tblout results.tbl bacteria.cm sequences.fa > results.cmscan
    ```

- You can also further process the [all-domains.csv](./domains/all-domains.csv) file. For example, to eliminate any families that find hits outside Bacteria, you can focus on rows where the second column is `Bacteria` or `Bacteria+<subgroup>` (e.g. `Bacteria+Proteobacteria`, with no `/`) and the third and the fourth columns (the group percentages) contain `Bacteria (100.00%)`. Note that such a subset would ignore many important RNA families that detect some contamination in eukaryotic sequences.

--------------------------------------------------------------------------------

## Installation

### Requirements

- [virtualenv](https://virtualenv.pypa.io/en/latest/)
- [pip](https://pypi.org/project/pip/)

Clone or download this repository and run the following commands:

```
virtualenv ENV
source ENV/bin/activate
pip install -r requirements.txt
```

## Updating the data

After each Rfam release, the data in this repo need to be updated locally and
pushed to GitHub.

1. Generate new data

    ```
    # when running for the first time (needs to run in this order):
    python rfam-taxonomy.py --precompute-full
    python rfam-taxonomy.py --precompute-seed

    # download the NCBI taxonomy, used for domains/taxonomic_levels.txt
    # (to data-taxdump/; download it again to use a newer taxonomy)
    python rfam-taxonomy.py --precompute-taxdump

    # after precompute is done, run:
    python rfam-taxonomy.py

    # this will generate both .csv and .clanin files for each group
    # as well as domains/taxonomic_levels.txt
    # clan information is retrieved directly from the Rfam database

    # to see additional options:
    python rfam-taxonomy.py --help
    ```

    The thresholds described in [Rules for the `Domain` field](#rules-for-the-domain-field) can be changed on the command line: `--cutoff` (the 90% used for the `Domain` field), `--full-threshold` (`SUBGROUP_THRESHOLD`), `--presence-threshold`, `--presence-min-taxa`, `--seed-threshold` and `--parent-seed-threshold`. For example, to require at least 5% of the seed from the group and from its parent domain:

    ```
    python rfam-taxonomy.py --seed-threshold 5 --parent-seed-threshold 5 --out-dir domains-seed5
    ```

    By default the files are written to `domains/`, replacing the files in this repository; use `--out-dir` to write them to another directory instead, and `--groups` (e.g. `--groups Viridiplantae,Metazoa,Human`) to write only some groups' `.csv` and `.clanin` files (`all-domains.csv` and `lineage-counts.csv` are always written; the summary and `taxonomic_levels.txt` only when all groups are). The files in this repository were generated with the defaults.

    The gene and pseudogene counts in `human.csv` are read from `data-species/human-gene-counts.csv`, which needs updating when Rfam or the human genome annotation changes (`rfam-taxonomy.py` warns if a family with human hits is missing from it). It is made from four files that must be downloaded first: the GENCODE annotation of all sequence regions (`gencode.vNN.chr_patch_hapl_scaff.annotation.gtf.gz` from https://www.gencodegenes.org/human/), the NCBI RefSeq annotation and assembly report of GRCh38.p14 (`GCF_000001405.40_GRCh38.p14_genomic.gff.gz` and `GCF_000001405.40_GRCh38.p14_assembly_report.txt` from https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/), and the HGNC complete set (`hgnc_complete_set.txt` from https://www.genenames.org/download/archive/). Then run, before `rfam-taxonomy.py` (this takes a few minutes):

    ```
    python -m scripts.human_gene_counts --gencode gencode.v50.chr_patch_hapl_scaff.annotation.gtf.gz \
        --refseq GCF_000001405.40_GRCh38.p14_genomic.gff.gz --hgnc hgnc_complete_set.txt \
        --assembly-report GCF_000001405.40_GRCh38.p14_assembly_report.txt
    ```

    and update the versions given in [The human file](#the-human-file).

1. Review the changes

    The results must be manually reviewed before committing the new files by checking the difference between the old and the new versions using git.

    It is normal for the values in the 3rd and 4th columns to change but `Domain`, the 2nd column, should stay stable unless the affected family has been significantly updated.

1. Update release info in Readme

1. Create new GitHub release

## Feedback

Feel free to create [GitHub issues](https://github.com/Rfam/rfam-taxonomy/issues) to ask questions or provide feedback.
Pull requests are also welcome.
