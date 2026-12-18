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


import pymysql.cursors

# Connect to the public Rfam database
def get_connection():
    connection = pymysql.connect(host='mysql-rfam-public.ebi.ac.uk',
                                 user='rfamro',
                                 db='Rfam',
                                 port=4497,
                                 cursorclass=pymysql.cursors.DictCursor)
    return connection


def get_rfam_families():
    data = []
    connection = get_connection()
    try:
        with connection.cursor() as cursor:
            sql = """SELECT rfam_acc, rfam_id, description, type
                     FROM family
                     ORDER BY rfam_acc"""
            cursor.execute(sql)
            for result in cursor.fetchall():
                data.append(result)
    finally:
        connection.close()
    return data


def get_taxonomy_info(rfam_acc, analysis_type):

    if analysis_type == 'full':
        sql = """
        SELECT t3.tax_string, t3.ncbi_id, count(*) as count
        FROM full_region t1, rfamseq t2, taxonomy t3
        WHERE t1.rfamseq_acc = t2.rfamseq_acc
        AND is_significant = 1
        AND t2.ncbi_id = t3.ncbi_id
        AND rfam_acc = '{rfam_acc}'
        GROUP BY t3.tax_string
        """
    elif analysis_type == 'seed':
        sql = """
        SELECT t3.tax_string, t3.ncbi_id, count(*) as count
        FROM seed_region t1, rfamseq t2, taxonomy t3
        WHERE t1.rfamseq_acc = t2.rfamseq_acc
        AND t2.ncbi_id = t3.ncbi_id
        AND rfam_acc = '{rfam_acc}'
        GROUP BY t3.tax_string
     """
    else:
        raise ValueError(f"Unknown analysis_type: {analysis_type}") 
    data = []
    connection = get_connection()
    try:
        with connection.cursor() as cursor:
            cursor.execute(sql.format(rfam_acc=rfam_acc))
            for result in cursor.fetchall():
                data.append((result['tax_string'], result['count'], result['ncbi_id']))
    finally:
        connection.close()
    return data


def get_family_taxids():
    """
    Return the NCBI taxids of the sequences with significant full region hits to each family,
    with their lineage strings.

    Example: {'RF00001': [(9606, 'Eukaryota; Metazoa; Chordata; ...; Homo.'), ...], ...}
    """
    taxids = {}
    connection = get_connection()
    try:
        with connection.cursor() as cursor:
            sql = """
            SELECT t1.rfam_acc, t1.ncbi_id, t2.tax_string
            FROM family_ncbi t1, taxonomy t2
            WHERE t1.ncbi_id = t2.ncbi_id
            """
            cursor.execute(sql)
            for result in cursor.fetchall():
                taxids.setdefault(result['rfam_acc'], []).append((result['ncbi_id'], result['tax_string']))
    finally:
        connection.close()
    return taxids


def get_clan_membership():
    """
    Retrieve clan membership information from Rfam database.
    
    Returns:
        Dictionary mapping clan_acc to list of rfam_ids in that clan.
        Example: {'CL00001': ['5S_rRNA', 'tRNA', ...], 'CL00002': [...]}
    """
    clan_data = {}
    connection = get_connection()
    try:
      with connection.cursor() as cursor:
            sql = """
            SELECT c.clan_acc, f.rfam_id
            FROM clan c
            JOIN clan_membership cm ON c.clan_acc = cm.clan_acc
            JOIN family f ON cm.rfam_acc = f.rfam_acc
            ORDER BY c.clan_acc, f.rfam_id
            """
            cursor.execute(sql)
            for result in cursor.fetchall():
                clan_acc = result['clan_acc']
                rfam_id = result['rfam_id']
                clan_data.setdefault(clan_acc, []).append(rfam_id)
    finally:
        connection.close()
    return clan_data


def get_species_counts(ncbi_id):
    """
    Return the number of significant full region hits and of seed sequences for each family
    on sequences from one NCBI taxon (the taxid itself, not its descendants).

    Example: {'RF00026': (1497, 1), 'RF00001': (395, 1), ...}
    """
    counts = {}
    connection = get_connection()
    try:
        with connection.cursor() as cursor:
            for i, sql in enumerate(["""
                SELECT t1.rfam_acc, count(*) AS count
                FROM full_region t1, rfamseq t2
                WHERE t1.rfamseq_acc = t2.rfamseq_acc
                AND is_significant = 1
                AND t2.ncbi_id = %s
                GROUP BY t1.rfam_acc
                """, """
                SELECT t1.rfam_acc, count(*) AS count
                FROM seed_region t1, rfamseq t2
                WHERE t1.rfamseq_acc = t2.rfamseq_acc
                AND t2.ncbi_id = %s
                GROUP BY t1.rfam_acc
                """]):
                cursor.execute(sql, (ncbi_id,))
                for result in cursor.fetchall():
                    pair = counts.setdefault(result['rfam_acc'], [0, 0])
                    pair[i] = result['count']
    finally:
        connection.close()
    return {rfam_acc: tuple(pair) for rfam_acc, pair in counts.items()}


def get_species_hits(ncbi_id):
    """
    Return the significant full region hits on sequences from one NCBI taxon, as a list of
    (rfam_acc, rfamseq_acc, seq_start, seq_end, bit_score); seq_start > seq_end for hits on the
    reverse strand.
    """
    connection = get_connection()
    try:
        with connection.cursor() as cursor:
            cursor.execute("""
                SELECT t1.rfam_acc, t1.rfamseq_acc, t1.seq_start, t1.seq_end, t1.bit_score
                FROM full_region t1, rfamseq t2
                WHERE t1.rfamseq_acc = t2.rfamseq_acc
                AND is_significant = 1
                AND t2.ncbi_id = %s
                ORDER BY t1.rfam_acc, t1.rfamseq_acc, t1.seq_start
                """, (ncbi_id,))
            return [(r['rfam_acc'], r['rfamseq_acc'], int(r['seq_start']), int(r['seq_end']),
                     float(r['bit_score'])) for r in cursor.fetchall()]
    finally:
        connection.close()
