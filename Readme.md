# Rfam Taxonomy

Based on **Rfam 15.1** (December 2024). See [releases](https://github.com/Rfam/rfam-taxonomy/releases) for previous versions.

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
- it has full region hits in at least 5% of the group's taxa, and in at least 3 of them (`PRESENCE_THRESHOLD` and `PRESENCE_MIN_TAXA`). A group's taxa are the distinct lineages from that group with a full region hit to any Rfam family; the lineages stored in the Rfam database stop at the genus in most cases, so this is roughly the share of the group's genera (the counts are in `lineage-counts.csv`), or
- at least one of its seed sequences is from the group (`SEED_THRESHOLD`).

These thresholds are deliberately permissive: a family wrongly left out of a group file loses its hits without any sign that they are missing, while a family wrongly included mostly costs search time. The requirement of a seed sequence from the parent domain keeps out families whose hits in a group are probably contamination, for example a bacterial sRNA with full region hits in a few eukaryotic genome assemblies. A seed sequence whose taxonomy in the Rfam database is wrong can still bring a family into an unrelated group (e.g. some tick-borne flavivirus families into bacterial and animal files).

The presence condition catches RNAs found throughout a group whose hits are outnumbered by copies in other groups. For example, U6 snRNA ([RF00026](http://rfam.org/family/RF00026)) has hits in 66% of fungal taxa, but fewer than 2% of its hits are from Fungi, because animal and plant genomes carry hundreds of U6 copies and pseudogenes each. The seed condition catches RNAs restricted to a few lineages of a group, such as the yeast snoRNAs snoZ122 ([RF00343](http://rfam.org/family/RF00343)) and snoZ196 ([RF00134](http://rfam.org/family/RF00134)): about a quarter of their seed sequences are fungal, but under 1.5% of their full region hits. Every family in a subgroup file is also in its parent domain's file. So, for example, `bacteria.csv` contains the families that are mostly bacterial plus families with a bacterial minority.

Families whose seed is mostly _unclassified sequences_ (e.g. seeds built from metagenomic sequences) are also assigned using only the seed sequences from known organisms: if those are ≥90% from one group, the family is also included in that group's file. Their `Domain` field is unchanged and they remain in `unclassified-sequences.csv`.

5S rRNA ([RF00001](http://rfam.org/family/RF00001)), tRNA ([RF00005](http://rfam.org/family/RF00005)) and tRNA-Sec ([RF01852](http://rfam.org/family/RF01852)) are always included in the _Archaea_, _Bacteria_ and _Eukaryota_ files and in all of their subgroup files, whatever their `Domain` field (`WHITELIST` in `rfam-taxonomy.py`). They are not added to the _Viruses_, _Viroids_ or _unclassified sequences_ files, except that tRNA is added to `viruses.csv` and `herpesviridae.csv` by `GROUP_INCLUDE` (below), because bacteriophage, giant virus and some herpesvirus genomes carry tRNA genes.

Two hand-curated lists in `rfam-taxonomy.py` correct the rules above for specific families and groups:

- `GROUP_INCLUDE` adds families to a group file (and so to its parent domain's file) that the rules miss, usually because the RNA is present in only part of the group. For example, SNORD36 ([RF00049](http://rfam.org/family/RF00049)) is in `fungi.csv` although it has no fungal seed sequence and hits under 5% of fungal taxa. Some entries also include a family whose seed has no sequence from the group's parent domain, when the evidence is clear that its hits there are real: CRISPR-DR2 ([RF01315](http://rfam.org/family/RF01315)) in `crenarchaeota.csv`, and the bacterial SRP RNA ([RF00169](http://rfam.org/family/RF00169)) in `viridiplantae.csv` for plastid SRP RNA.
- Rfam does not yet have mitochondrial or plastid rRNA families. Organellar rRNA is annotated by the bacterial SSU and LSU rRNA models ([RF00177](http://rfam.org/family/RF00177), [RF02541](http://rfam.org/family/RF02541)), so `GROUP_INCLUDE` adds both to every eukaryotic subgroup file (and so to `eukaryota.csv`) as stand-ins, until Rfam has organellar rRNA families. Their hits in eukaryotic sequences are therefore usually mitochondrial or plastid rRNA (or organellar DNA inserted in the nuclear genome), not bacterial contamination.
- `GROUP_EXCLUDE` removes families from a group file that the rules include, where all their hits in the group are weak, near the gathering threshold (GA): for example the animal microRNA mir-16 ([RF00254](http://rfam.org/family/RF00254)) from `viridiplantae.csv` and `alveolata.csv`, the iron-response element IRE_II ([RF02253](http://rfam.org/family/RF02253)) from `viridiplantae.csv`, and 20 plant families with no animal seed sequence, such as the plant microRNA MIR480 ([RF00782](http://rfam.org/family/RF00782)), from `metazoa.csv` (all their animal hits are within 15 bits of GA). It is checked after every other rule. Excluding a family from a parent domain file while a subgroup file still includes it is an error.

Each entry has a comment giving the reason. Both lists need re-checking at each Rfam release: every run prints a report saying, for each entry, whether the rules alone would now make the same decision (if so, the entry is redundant and can be removed), and how many of the group's taxa have hits to the family.

When both a parent domain and its subgroup each account for ≥90% of the sequences in both the seed and full datasets (because subgroup sequences are counted toward both the subgroup and its parent), and the resulting major group labels for seed and full are the same and use this pattern, the `Domain` field is shown as `Parent+Subgroup` (e.g., _Eukaryota+Fungi_). This helps clarify cases where a family is strongly represented in both a major domain and a specific subgroup.

In the `Seed groups` and `Full region groups` columns (columns 3 and 4), subgroups are displayed with their parent prefix using a colon separator to indicate the hierarchical relationship (e.g., _Eukaryota:Fungi_). The percentages for subgroups are also included in their parent domain's percentage.

:white_check_mark: View [summary](./domains/Readme.md) with the number of families observed in each group.

## Retrieving the data

The latest version of the files can be retrieved directly from GitHub using the following URL format:

- https://raw.githubusercontent.com/Rfam/rfam-taxonomy/master/domains/all-domains.csv
- https://raw.githubusercontent.com/Rfam/rfam-taxonomy/master/domains/lineage-counts.csv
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

- When using group-specific CM files (created as shown above), you should use the corresponding `.clanin` file with `cmscan --clanin` to ensure proper clan competition filtering. The `--clanin` option must be used with `--fmt 2` and `--tblout`. For example:

    ```
    cmscan --cpu 4 --fmt 2 --clanin bacteria.clanin --tblout results.tbl bacteria.cm sequences.fa
    ```

    The `.clanin` files contain clan membership information for families present in each group, ensuring that `cmscan` correctly handles competing models from the same clan when using modified CM subsets.

    **Additional clan-related options:**
    - `--oclan`: Only mark overlaps between models in the same clan (requires `--clanin`, `--fmt 2`, and `--tblout`)
    - `--oskip`: Omit lower-scoring overlapping hits from the tabular output file (requires `--fmt 2` and `--tblout`). When combined with `--oclan`, only omits overlaps within the same clan.

    Example using all clan options:
    ```
    cmscan --cpu 4 --fmt 2 --clanin bacteria.clanin --oclan --oskip --tblout results.tbl bacteria.cm sequences.fa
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

    # after precompute is done, run:
    python rfam-taxonomy.py

    # this will generate both .csv and .clanin files for each group
    # clan information is retrieved directly from the Rfam database

    # to see additional options:
    python rfam-taxonomy.py --help
    ```

    The thresholds described in [Rules for the `Domain` field](#rules-for-the-domain-field) can be changed on the command line: `--cutoff` (the 90% used for the `Domain` field), `--full-threshold` (`SUBGROUP_THRESHOLD`), `--presence-threshold`, `--presence-min-taxa`, `--seed-threshold` and `--parent-seed-threshold`. For example, to require at least 5% of the seed from the group and from its parent domain:

    ```
    python rfam-taxonomy.py --seed-threshold 5 --parent-seed-threshold 5 --out-dir domains-seed5
    ```

    By default the files are written to `domains/`, replacing the files in this repository; use `--out-dir` to write them to another directory instead, and `--groups` (e.g. `--groups Viridiplantae,Metazoa`) to write only some groups' `.csv` and `.clanin` files (`all-domains.csv` and `lineage-counts.csv` are always written; the summary only when all groups are). The files in this repository were generated with the defaults.

1. Review the changes

    The results must be manually reviewed before committing the new files by checking the difference between the old and the new versions using git.

    It is normal for the values in the 3rd and 4th columns to change but `Domain`, the 2nd column, should stay stable unless the affected family has been significantly updated.

1. Update release info in Readme

1. Create new GitHub release

## Feedback

Feel free to create [GitHub issues](https://github.com/Rfam/rfam-taxonomy/issues) to ask questions or provide feedback.
Pull requests are also welcome.
