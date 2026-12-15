import sys
import numpy as np
import pandas as pd
import unittest
sys_paths = ['../','./']
sys.path.extend(sys_paths)
from Harmonize import variant_HmPOS
from pgs_harmonizer.ensembl_tools import VariationResult

class TestHmPOSIndels(unittest.TestCase):
    """Tests the harmonized position (hm_pos) of the variants mapped by rsID (GRCh38), with a focus on INDELs"""

    # rsID: [chr, start, end, allele_string] as returned by the ENSEMBL REST API
    mappings_api = {
        'rs6511720': ['19', 11091630, 11091630, 'G/T'],
        'rs68010938': ['11', 47406659, 47406659, 'A/-'],
        'rs10567431': ['1', 209755658, 209755659, 'AT/-'],
        'rs56391074': ['1', 87745033, 87745041, 'TTTTTTTTT/TTTTTTT/TTTTTTTT/TTTTTTTTTT'],
        'rs34295433': ['1', 183063313, 183063315, 'TAA/TAAATAA/TAAGTAA'],
        'rs4646284': ['6', 160160512, 160160513, 'GG/GGG'],
        'rs112098990': ['11', 5151566, 5151568, 'CCC/CC/CCCC'],
        'rs150343459': ['2', 53794325, 53794324, '-/AC'],
        'rs200115954': ['8', 39018950, 39018949, '-/T/TT'],
        'rs113793740': ['X', 154485691, 154485691, 'T/GG/GGG/TT'],
        'rs368537877': ['22', 46247235, 46247236, 'AA/A/G'],
        'rs10651861': ['14', 96860762, 96860763, 'TG/TGTG'],
        'rs371787702': ['22', 20034210, 20034210, 'A/ACA/ACAACA/ACAACAACA/CAAC'],
        'rs3832966': ['14', 75147802, 75147812, 'CCCGCCCGCCC/CCCGCCC/CCCGCCCGCCCGCCC/CCCGCCCGCCCGCCCGCCC/CCCGCCCGCCCGCCCGCCCGCCC'],
        'rs57906545': ['2', 84613145, 84613164, 'GTGTGTGTGTGTGTGTGTGT/GTGTGTGTGTGTGTGTGT/GTGTGTGTGTGTGTGTGTGTGT'],
        'rs121913529': ['12', 25245350, 25245350, 'C/A/G/T'],
        'CM076251': ['12', 25245351, 25245351, 'HGMD_MUTATION'],
        'COSV53290870': ['17', 7674976, 7675660, 'COSMIC_MUTATION']
    }
    # rsID: [chr, start, end, alleles] as stored in the variant_coords table of the var2location DB
    mappings_db = {
        'rs6511720': ['19', 11091630, 11091630, 'G/T'],
        'rs68010938': ['11', 47406659, 47406659, 'A/-'],
        'rs10567431': ['1', 209755658, 209755659, 'AT/-'],
        'rs56391074': ['1', 87745033, 87745035, 'TTT/T/TT/TTTT'],
        'rs34295433': ['1', 183063313, 183063313, 'T/TAAAT/TAAGT'],
        'rs4646284': ['6', 160160512, 160160512, 'G/GG'],
        'rs112098990': ['11', 5151566, 5151567, 'CC/C/CCC'],
        'rs150343459': ['2', 53794324, 53794324, '-/AC'],
        'rs200115954': ['8', 39018949, 39018949, '-/T/TT'],
        'rs113793740': ['X', 154485690, 154485691, 'GT/GGG/GGGG/GTT'],
        'rs368537877': ['22', 46247234, 46247236, 'GAA/GA/GG'],
        'rs10651861': ['14', 96860762, 96860762, 'T/TGT'],
        'rs371787702': ['22', 20034209, 20034210, 'AA/AACA/AACAACA/AACAACAACA/ACAAC'],
        'rs3832966': ['14', 75147802, 75147806, 'CCCGC/C/CCCGCCCGC/CCCGCCCGCCCGC/CCCGCCCGCCCGCCCGC']
    }

    # [rsID, effect_allele, other_allele, hm_pos (ENSEMBL REST API mapping), hm_pos (var2location DB mapping)]
    variants = [
        # SNV
        ['rs6511720', 'T', 'G', '11091630', '11091630'],
        # Deletion
        ['rs68010938', 'T', 'TA', '47406658', '47406658'],
        ['rs10567431', 'AAT', 'A', '209755657', '209755657'],
        # INDELs (repeats)
        ['rs56391074', 'AT', 'A', '87745032', '87745032'],
        ['rs34295433', 'CTAAG', 'C', '183063312', '183063312'],
        ['rs4646284', 'TG', 'T', '160160511', '160160511'],
        ['rs113793740', 'GT', 'G', '154485690', '154485690'],
        ['rs10651861', 'TTG', 'T', '96860761', '96860761'],
        ['rs371787702', 'A', 'AAC', '20034209', '20034209'],
        ['rs112098990', 'A', 'ACC', '5151565', '5151565'],
        # Insertion
        ['rs150343459', 'T', 'TAC', '53794324', '53794324'],
        ['rs200115954', 'CT', 'CTT', '39018949', '39018949'],
        # INDEL alleles that are not alleles of the mapping
        ['rs3832966', 'ACC', 'A', '75147801', '75147801'],
        # Alleles already reported as in the mapping
        ['rs4646284', 'GG', 'G', '160160512', '160160512'],
        ['rs371787702', 'A', 'ACA', '20034210', None],
        ['rs34295433', 'TAA', 'TAAATAA', '183063313', '183063313'],
        # Alleles reported as in the mapping, without the bases shared at their end
        ['rs368537877', 'GA', 'G', '46247234', '46247234'],
        ['rs10651861', 'T', 'TGT', '96860762', '96860762'],
        ['rs112098990', 'C', 'CCC', '5151566', '5151566'],
        ['rs200115954', 'TA', 'TTA', '39018950', None],
        # Alleles not in the VCF notation
        ['rs68010938', '-', 'A', '47406659', '47406659'],
        ['rs68010938', 'D', 'I', '47406659', '47406659'],
        ['rs150343459', 'AC', '-', '53794325', '53794324'],
        ['rs368537877', 'G', 'AA', '46247235', '46247234'],
        # No other allele
        ['rs68010938', 'T', np.nan, '47406659', '47406659'],
        # Alleles that are not nucleotide sequences
        ['rs68010938', 'T', '', '47406659', '47406659'],
        ['rs68010938', 'T', 'TA\n', '47406659', '47406659'],
        # SNV and MNV alleles with an INDEL mapping
        ['rs57906545', 'A', 'T', '84613145', None],
        ['rs57906545', 'GT', 'AC', '84613145', None],
        # INDEL alleles with a SNV mapping or with a mapping without alleles
        ['rs121913529', 'CA', 'C', '25245350', None],
        ['CM076251', 'CA', 'C', '25245351', None],
        ['COSV53290870', 'CA', 'C', '7674976', None]
    ]


    def get_rsIDmaps(self, mappings, coords_type):
        rsIDmaps = {}
        for rsID, mapping in mappings.items():
            rsIDmaps[rsID] = VariationResult(rsID, {'name': rsID,
                                                    'mappings': [{'seq_region_name': mapping[0],
                                                                  'start': coords_type(mapping[1]),
                                                                  'end': coords_type(mapping[2]),
                                                                  'allele_string': mapping[3]}]})
        return rsIDmaps


    def get_hm_pos(self, variant, rsIDmaps):
        v = pd.Series({'rsID': variant[0], 'effect_allele': variant[1], 'other_allele': variant[2], 'effect_weight': 0.1})
        hm = variant_HmPOS(v, rsIDmaps=rsIDmaps, inferOtherAllele=True)
        self.assertEqual(hm[0], 'ENSEMBL')
        self.assertEqual(hm[1], variant[0])
        self.assertEqual(hm[2], rsIDmaps[variant[0]].chrom)
        return hm[3]


    def test_api_mappings(self):
        for coords_type in [int, str]:
            rsIDmaps = self.get_rsIDmaps(self.mappings_api, coords_type)
            for variant in self.variants:
                hm_pos = self.get_hm_pos(variant, rsIDmaps)
                self.assertEqual(hm_pos, variant[3], msg=f"hm_pos '{hm_pos}' of {variant[:3]} is different from the position expected: {variant[3]}!")


    def test_db_mappings(self):
        for coords_type in [int, str]:
            rsIDmaps = self.get_rsIDmaps(self.mappings_db, coords_type)
            for variant in self.variants:
                if variant[4] is not None:
                    hm_pos = self.get_hm_pos(variant, rsIDmaps)
                    self.assertEqual(hm_pos, variant[4], msg=f"hm_pos '{hm_pos}' of {variant[:3]} is different from the position expected: {variant[4]}!")


    def test_other_sources(self):
        rsIDmaps = self.get_rsIDmaps(self.mappings_api, int)
        # No allele columns
        v = pd.Series({'rsID': 'rs68010938', 'effect_weight': 0.1})
        hm = variant_HmPOS(v, rsIDmaps=rsIDmaps)
        self.assertEqual(hm[0], 'ENSEMBL')
        self.assertEqual(hm[3], '47406659')
        # No rsID mapping
        v = pd.Series({'rsID': 'rs0', 'chr_name': '11', 'chr_position': 47406658, 'effect_allele': 'T', 'other_allele': 'TA', 'effect_weight': 0.1})
        hm = variant_HmPOS(v, rsIDmaps=rsIDmaps, isSameBuild=True)
        self.assertEqual(hm[0], 'Author-reported')
        self.assertEqual(hm[3], '47406658')
        # No end coordinate in the rsID mapping
        rsIDmaps = {'rs68010938': VariationResult('rs68010938', {'name': 'rs68010938',
                                                                 'mappings': [{'seq_region_name': '11',
                                                                               'start': 47406659,
                                                                               'allele_string': 'A/-'}]})}
        v = pd.Series({'rsID': 'rs68010938', 'effect_allele': 'T', 'other_allele': 'TA', 'effect_weight': 0.1})
        hm = variant_HmPOS(v, rsIDmaps=rsIDmaps)
        self.assertEqual(hm[0], 'ENSEMBL')
        self.assertEqual(hm[3], '47406659')
        # INDELs in VCF notation (unchanged base at 99) whose rsID mappings have an INDEL and other kinds of alleles (not ENSEMBL data)
        rsIDmaps = self.get_rsIDmaps({'rs0': ['1', 100, 102, 'TTT/TT/A'], 'rs1': ['1', 100, 102, 'ACG/CACG/A'], 'rs2': ['1', 100, 101, 'AC/CAC/ACC'],
                                      'rs3': ['1', 100, 101, 'AC/-/AGTC'], 'rs4': ['1', 100, 101, 'AC/-/AGT']}, int)
        for variant in [['rs0', 'AT', 'A'], ['rs1', 'AC', 'A'], ['rs2', 'AAC', 'ACAC'], ['rs3', 'GACT', 'GT'], ['rs4', 'GACT', 'GT']]:
            self.assertEqual(self.get_hm_pos(variant, rsIDmaps), '99')


    def test_file(self):
        self.test_api_mappings()
        self.test_db_mappings()
        self.test_other_sources()
