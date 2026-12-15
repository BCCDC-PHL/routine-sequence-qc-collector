import unittest

import routine_sequence_qc_collector.core as core


def abundances(*species):
    """
    A species abundance record from (name, taxid, fraction) tuples, most
    abundant first. A taxid of None leaves the taxonomy ID column out, as
    in runs analyzed before taxonomy IDs were added.
    """
    record = {'library_id': 'L1', 'project_id': 'P1'}
    for n, (name, taxid, fraction) in enumerate(species, start=1):
        record[f'abundance_{n}_name'] = name
        if taxid is not None:
            record[f'abundance_{n}_taxonomy_id'] = taxid
        record[f'abundance_{n}_fraction_total_reads'] = fraction
    return record


KLEBSIELLA = {'ncbi_taxonomy_id': '573', 'species_name': 'Klebsiella pneumoniae', 'genome_size_mb': 5.5}
CUTIBACTERIUM = {'ncbi_taxonomy_id': '1747', 'species_name': 'Cutibacterium acnes', 'genome_size_mb': 2.5}

CONFIG = {
    'projects': {},
    'known_species': {
        '573': KLEBSIELLA, 'Klebsiella pneumoniae': KLEBSIELLA,
        '1747': CUTIBACTERIUM, 'Cutibacterium acnes': CUTIBACTERIUM,
    },
}


class TestInferSpecies(unittest.TestCase):

    def test_most_abundant_non_human_species(self):
        record = abundances(('Homo sapiens', '9606', 0.6), ('Klebsiella pneumoniae', '573', 0.3))
        self.assertEqual({'name': 'Klebsiella pneumoniae', 'taxid': '573'},
                         core.infer_species(CONFIG, record, 'P1'))

    def test_human_is_recognized_by_taxid(self):
        record = abundances(('Homo sapiens (human)', '9606', 0.6), ('Klebsiella pneumoniae', '573', 0.3))
        self.assertEqual('573', core.infer_species(CONFIG, record, 'P1')['taxid'])

    def test_runs_without_taxids_fall_back_to_names(self):
        record = abundances(('Homo sapiens', None, 0.6), ('Klebsiella pneumoniae', None, 0.3))
        self.assertEqual({'name': 'Klebsiella pneumoniae', 'taxid': None},
                         core.infer_species(CONFIG, record, 'P1'))

    def test_no_abundance_data(self):
        record = {'library_id': 'L1', 'project_id': 'P1'}
        self.assertIsNone(core.infer_species(CONFIG, record, 'P1'))
        # Previously raised KeyError for libraries in a configured project.
        config = dict(CONFIG, projects={'P1': {'fixed_genome_size': False}})
        self.assertIsNone(core.infer_species(config, record, 'P1'))

    def test_missing_fractions_are_skipped(self):
        record = abundances(('Klebsiella pneumoniae', '573', None), ('Cutibacterium acnes', '1747', 0.1))
        self.assertEqual('1747', core.infer_species(CONFIG, record, 'P1')['taxid'])

    def test_fixed_genome_size_project_uses_project_species(self):
        config = dict(CONFIG, projects={'P1': {
            'fixed_genome_size': True,
            'project_species_name': 'Klebsiella pneumoniae',
            'project_species_taxid': '573',
        }})
        record = abundances(('Cutibacterium acnes', '1747', 0.9))
        self.assertEqual({'name': 'Klebsiella pneumoniae', 'taxid': '573'},
                         core.infer_species(config, record, 'P1'))

    def test_fixed_genome_size_project_with_only_a_taxid(self):
        config = dict(CONFIG, projects={'P1': {'fixed_genome_size': True, 'project_species_taxid': '573'}})
        self.assertEqual({'name': 'Klebsiella pneumoniae', 'taxid': '573'},
                         core.infer_species(config, {}, 'P1'))


class TestPercentReads(unittest.TestCase):

    def test_matches_by_taxid_when_names_differ(self):
        # The same species under a former name.
        record = abundances(('Klebsiella pneumoniae', '573', 0.5), ('Propionibacterium acnes', '1747', 0.25))
        species = {'name': 'Cutibacterium acnes', 'taxid': '1747'}
        self.assertEqual(25.0, core.get_percent_reads_by_species(record, species))

    def test_falls_back_to_names_without_taxids(self):
        record = abundances(('Klebsiella pneumoniae', None, 0.5))
        self.assertEqual(50.0, core.get_percent_reads_by_species(record, {'name': 'Klebsiella pneumoniae', 'taxid': '573'}))

    def test_species_not_in_top_abundances(self):
        record = abundances(('Klebsiella pneumoniae', '573', 0.5))
        self.assertIsNone(core.get_percent_reads_by_species(record, {'name': 'Cutibacterium acnes', 'taxid': '1747'}))


class TestKnownSpecies(unittest.TestCase):

    def test_lookup_by_taxid_ignores_name(self):
        species = {'name': 'Propionibacterium acnes', 'taxid': '1747'}
        self.assertIs(CUTIBACTERIUM, core.lookup_known_species(CONFIG, species))

    def test_lookup_by_name_without_taxid(self):
        self.assertIs(KLEBSIELLA, core.lookup_known_species(CONFIG, {'name': 'Klebsiella pneumoniae', 'taxid': None}))

    def test_unknown_taxid_does_not_fall_back_to_name(self):
        species = {'name': 'Klebsiella pneumoniae', 'taxid': '999999'}
        self.assertIsNone(core.lookup_known_species(CONFIG, species))


if __name__ == '__main__':
    unittest.main()
