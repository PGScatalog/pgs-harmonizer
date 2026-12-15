import requests
import time
from requests.adapters import HTTPAdapter
from requests.exceptions import ConnectionError
import pandas as pd
import sqlite3
from pgs_harmonizer.harmonize import reversecomplement


class VariationResult:
    """Class to parse the 'mapping 'information from ENSEMBL Variation"""
    def __init__(self, id, json_result):
        self.id = id
        self.json_result = json_result

        self.chrom = None
        self.bp = None
        self.bp_end = None
        self.alleles = None
        self.alleles_rc = None

    def select_canonical_data(self, chromosomes):
        """To identify the best mapping (adapted from GWAS Catalog)"""

        mapped_data = self.json_result['mappings']

        chrom = []
        bp = []
        bp_end = []
        alleles = []
        for mapping in mapped_data:
            if mapping['seq_region_name'] in chromosomes:
                # print(mapping['seq_region_name'], mapping['start'])
                bp.append(mapping['start'])
                bp_end.append(mapping.get('end'))
                chrom.append(mapping['seq_region_name'])
                alleles.append(mapping['allele_string'].split('/'))

        if len(bp) >= 1: # Checks that there are mappings
            if (len(bp) == 1) or (all_same(chrom) and all_same(bp)): # Checks for unique/consistent mappings (same coordinates)
                self.chrom = chrom[0]
                self.bp = bp[0]
                self.bp_end = bp_end[0]
                self.alleles = alleles[0]
                self.alleles_rc = [reversecomplement(x) for x in self.alleles]

        return self.chrom, self.bp, self.alleles

    def vcf_position(self, eff, oa = None):
        """Get the position of the mapping in VCF notation for the scoring file's alleles
        (NB: ENSEMBL starts INDELs at the first variable base, VCF at the unchanged base before it)"""
        hm_pos = self.bp
        isMapped = all([str(x).isdecimal() for x in [self.bp, self.bp_end]]) # Checks that there are coordinates to work with
        if isMapped and all([type(x) is str and len(x) > 0 and set(x) <= set('ACGT') for x in [eff, oa]]):
            # Only INDELs in VCF notation (same first base), unless the scoring file's alleles are already those of the mapping
            if (len(eff) != len(oa)) and (eff[0] == oa[0]) and not all([x in self.alleles for x in [eff, oa]]):
                if self.has_alleles(eff, oa): # Same notation as the mapping (starts at the same base)
                    hm_pos = self.bp
                elif self.alleles[0] == '-': # Insertion (the base before the inserted sequence is the mapping's end)
                    hm_pos = int(self.bp_end)
                elif self.has_alleles(eff[1:], oa[1:]): # VCF notation (starts at the unchanged base before)
                    hm_pos = int(self.bp) - 1
                elif ('-' in self.alleles) or not all_same([len(x) for x in self.alleles]): # Deletion or INDEL
                    hm_pos = int(self.bp) - 1
        return hm_pos

    def has_alleles(self, a1, a2):
        """Check if a pair of alleles are two of the mapping's alleles, either followed by the end of the mapping's reference
        allele (e.g. T/TGT for the allele string TG/TGTG) or without the bases they share at their end (e.g. TGT/TGTGT)"""
        REF = self.alleles[0]
        pairs = [[x + REF[i:] for x in [a1, a2]] for i in range(len(REF) + 1)] # Followed by the end of the reference allele
        pairs += [[x[:-i] for x in [a1, a2]] for i in range(1, min(len(a1), len(a2)) + 1) if a1[-i:] == a2[-i:]] # Without their shared end
        return any([all([(x or '-') in self.alleles for x in pair]) for pair in pairs])

    def check_alleles(self, ref = None, eff = None):
        """Check if the original scoring file's alleles match the ENSEMBL rsID mapping allele string
        (NB: The allele string encoding of INDELs is different than the VCF allele notation)"""
        hm_consistent = []
        hm_revcomp = []

        # Check Effect Allele
        if eff in self.alleles:
            hm_consistent.append('eff')
        elif eff in self.alleles_rc:
            hm_revcomp.append('eff')

        # Check reference allele
        if ref is not None:
            if ref in self.alleles:
                hm_consistent.append('ref')
            elif ref in self.alleles_rc:
                hm_revcomp.append('ref')

        # isPalindromic
        isPalindromic = False
        for allele in self.alleles:
            if allele in self.alleles_rc:
                isPalindromic = True

        # Check the alleles
        # return hm_matchesVCF, hm_isPalindromic, hm_isFlipped
        if ref is None:
            # Just check effect allele
            if 'eff' in hm_revcomp:
                return True, isPalindromic, True
            elif 'eff' not in hm_consistent:
                return False, isPalindromic, False
        else:
            # Check both alleles
            if 'eff' and 'ref' in hm_consistent:
                return True, isPalindromic, False
            elif 'eff' and 'ref' in hm_revcomp:
                return True, isPalindromic, True
            else:
                return False, isPalindromic, False

    def infer_OtherAllele(self, eff):
        """Try to infer the reference_allele. Report all possible reference alleles '/'-delimited"""
        try:
            oa = None
            if eff in self.alleles:
                REF = self.alleles[0]
                ALT = self.alleles[1:]

                if eff in ALT:
                    oa = REF
                elif len(ALT) == 1:
                    oa = ALT[0]
                else:
                    oa = '/'.join(ALT)
        except:
            oa = None
        return oa

    def synonyms(self):
        return self.json_result.get('synonyms')


def all_same(items):
    return all(x == items[0] for x in items)


def chunks(lst, n):
    """Yield successive n-sized chunks from lst."""
    for i in range(0, len(lst), n):
        yield lst[i:i + n]


def ensembl_post(rsid_list, build = 'GRCh38'):
    """Retrieve rsID info from ENSEMBL Variation API"""
    # Assign API URL/settings
    valid_build = ['GRCh37', 'GRCh38']
    if build not in valid_build:
        raise ValueError("results: genome build must be one of {}".format(valid_build))

    headers = {"Content-Type": "application/json", "Accept": "application/json"}

    ensembl_adapter = HTTPAdapter(max_retries=3) # ToDo add handler to handle retry-after header
    session = requests.Session()

    url = "https://rest.ensembl.org"
    if build == 'GRCh37':
        url = "https://grch37.rest.ensembl.org"

    session.mount(url, ensembl_adapter)

    results = {}
    # Loop throught the rsID list and add the results to a dictionary
    for c_ids in chunks(rsid_list, 200):
        payload = {'ids': c_ids }
        try:
            r = session.post(url + '/variation/homo_sapiens', headers=headers, json=payload)
            if 'Retry-After' in r.headers:
                retry = r.headers['Retry-After']
                time.sleep(float(retry))  # pragma: no cover
                r = session.post(url + '/variation/homo_sapiens', headers=headers, json=payload)
            else:
                for i,j in r.json().items():
                    v = VariationResult(i, j) #Class object
                    results[i] = v
                    for syn in v.synonyms():
                        results[syn] = v
        except ConnectionError as ce:
            print(ce)
    return results

def clean_rsIDs(raw_rslist):
    """Takes a list of values, removes anything that doesn't look like an rsID and splits any variants that
    are haplotypes, combinations, or interactions"""
    cln_rslist = set()
    for x in raw_rslist:
        if type(x) is str and x.startswith('rs'):
            if '_x_' in x:
                x = [y.strip() for y in x.split('_x_')]
            elif ';' in x:
                x = [y.strip() for y in x.split(';')]
            elif ',' in x:
                x = [y.strip() for y in x.split(',')]
            else:
                cln_rslist.add(x)

            if type(x) == list:
                for i in x:
                    if i.startswith('rs'):
                        cln_rslist.add(i)
    return(list(cln_rslist))

def parse_var2location(loc_var2location_db, rsIDs=None, catchAPI=True):
    """Reads results of var2location DB into the same class as the ENSEMBL API results"""
    results = {}

    sqlite_connection = sqlite3.connect(loc_var2location_db)
    sqlite_cursor = sqlite_connection.cursor()

    use_temp_table = False
    if type(rsIDs) == list:
        if(len(rsIDs) > 100000):
            # Load rsIDs into a temp table instead of building a potentially huge IN (...) string,
            # avoiding potential memory error.
            use_temp_table = True
            sqlite_cursor.execute("DROP TABLE IF EXISTS tmp_rsids")
            sqlite_cursor.execute("CREATE TEMP TABLE tmp_rsids (varname TEXT PRIMARY KEY)")

            batch_size = 100000
            insert_sql = "INSERT OR IGNORE INTO tmp_rsids (varname) VALUES (?)"
            for i in range(0, len(rsIDs), batch_size):
                batch = rsIDs[i:i + batch_size]
                sqlite_cursor.executemany(insert_sql, [(r,) for r in batch])
            sqlite_connection.commit()

            qcursor = sqlite_cursor.execute(
                "SELECT vlist.varname, vlist.current_varname, vc.chr, vc.start, vc.end, vc.alleles "
                "FROM variant vlist "
                "INNER JOIN tmp_rsids t ON vlist.varname = t.varname "
                "LEFT JOIN variant_coords vc ON vlist.current_varname = vc.current_varname"
            )
        else:
            # Use a regular IN clause for smaller lists of rsIDs.
            qcursor = sqlite_cursor.execute(
                "SELECT vlist.varname, vlist.current_varname, vc.chr, vc.start, vc.end, vc.alleles FROM variant vlist "
                "LEFT JOIN variant_coords vc ON vlist.current_varname = vc.current_varname WHERE vlist.varname IN {}"
                .format(tuple(rsIDs)))
    else:
        qcursor = sqlite_cursor.execute(
            "SELECT vlist.varname, vlist.current_varname, vc.chr, vc.start, vc.end, vc.alleles "
            "FROM variant vlist "
            "LEFT JOIN variant_coords vc ON vlist.current_varname = vc.current_varname"
        )

    for line in qcursor:
        query_rsid, current_rsid, seq_region_name, start, end, allele_string = line
        if query_rsid in results:
            results[query_rsid].json_result['mappings'].append({'seq_region_name': seq_region_name,
                                                                               'start': start,
                                                                               'end': end,
                                                                               'allele_string': allele_string})
        else:
            results[query_rsid] = VariationResult(current_rsid, {'name': current_rsid,
                                                                 'mappings': [{'seq_region_name': seq_region_name,
                                                                               'start': start,
                                                                               'end': end,
                                                                               'allele_string': allele_string}]})

    if use_temp_table:
        sqlite_cursor.execute("DROP TABLE IF EXISTS tmp_rsids")
        sqlite_connection.commit()

    # Cleanup w/ ENSEMBL API
    if catchAPI is True:
        id_set = set(rsIDs)
        missing = id_set.difference(results.keys())
        if len(missing) > 0:
            print('! Attempting to get {} missing mappings via ENSEMBL'.format(len(missing)))
            mapping_ensembl = ensembl_post(list(missing))
            if len(mapping_ensembl) > 0:
                results.update(mapping_ensembl)

    sqlite_connection.close()
    return results
