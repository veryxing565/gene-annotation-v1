"""Portable unit tests: no prediction binaries, data downloads or containers."""
import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'pipeline'))
import pipeline as core
import filter_engine as engine


def row(label, c, genes, proteins=None, intron=.8):
    return dict(label=label, annotation=dict(genes=genes, proteins=proteins or genes),
                parameters=dict(intron_support=intron),
                assessments=dict(arachnida=dict(N=100, C=c)))


class SelectionTests(unittest.TestCase):
    def test_exact_panel(self):
        self.assertEqual(core.PANEL, [('baseline', 1.0, 2, True), ('A', .9, 2, True),
            ('B', .8, 2, True), ('C', .8, 1, True), ('D', .8, 1, False),
            ('E', .75, 2, True), ('F', .7, 2, True), ('G', .6, 2, True), ('H', .5, 2, True)])

    def test_reached_target_prefers_compact_not_highest_c(self):
        selected, _ = core.choose([row('A', 95, 30), row('B', 99, 40)], dict(N=100, C=95))
        self.assertEqual(selected['label'], 'A')

    def test_unmet_target_prefers_c(self):
        selected, reason = core.choose([row('A', 90, 30), row('B', 94, 40)], dict(N=100, C=95))
        self.assertEqual(selected['label'], 'B'); self.assertIn('No setting reached', reason)

    def test_ties(self):
        rows = [row('A', 95, 30, 40), row('B', 95, 30, 35, .7), row('C', 95, 30, 35, .8)]
        self.assertEqual(core.choose(rows, dict(N=100, C=95))[0]['label'], 'C')
        self.assertEqual(core.choose([row('B', 95, 30), row('A', 95, 30)], dict(N=100, C=95))[0]['label'], 'A')

    def test_lineage_size_mismatch(self):
        with self.assertRaises(AssertionError): core.choose([row('A', 95, 30)], dict(N=99, C=95))

    def test_mode_candidate_sets(self):
        engine.set_mode('ep'); self.assertIn('GeneMark-EP/genemark.gtf', engine.INPUTS)
        self.assertIn('hintsfile_iter2.gff', engine.INPUTS)
        engine.set_mode('etp'); self.assertIn('GeneMark-ETP/training.gtf', engine.INPUTS)
        self.assertNotIn('hintsfile_iter2.gff', engine.INPUTS)


@unittest.skipUnless(sys.platform.startswith('linux'), 'POSIX ownership and cleanup checks')
class ManifestTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='gene_test_')
        self.root = Path(self.tmp.name).resolve()
        (self.root / 'a.txt').write_text('a\n')
    def tearDown(self): self.tmp.cleanup()

    def test_checksum_tamper(self):
        engine.write_manifest(self.root); self.assertEqual(engine.verify_manifest(self.root), 1)
        (self.root / 'a.txt').write_text('changed')
        with self.assertRaises(AssertionError): engine.verify_manifest(self.root)

    def test_unlisted_files_fail(self):
        engine.write_manifest(self.root); (self.root / 'b.txt').write_text('b')
        with self.assertRaises(AssertionError): engine.verify_manifest(self.root)

    def test_symlinks_fail(self):
        (self.root / 'b.txt').symlink_to(self.root / 'a.txt')
        with self.assertRaises(AssertionError): engine.write_manifest(self.root)

    def test_checksum_path_escape_fails(self):
        (self.root / 'SHA256SUMS').write_text('0'*64 + '  ../outside\n')
        with self.assertRaises(AssertionError): engine.verify_manifest(self.root)

    def test_owner_guard(self):
        work = self.root / 'work'; work.mkdir(); (work / 'unrelated').write_text('keep')
        with self.assertRaises(AssertionError): core.own_temporary(work, self.root / 'out')
        self.assertTrue((work / 'unrelated').exists())


if __name__ == '__main__': unittest.main()


class FormatAndArchiveTests(unittest.TestCase):
    def test_cache_requires_metadata(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td)
            (root/'file_versions.tsv').write_text('test')
            for n in ['placement_files','eukaryota_odb12.2','arachnida_odb12.2','arthropoda_odb12.2']:
                (root/n).mkdir()
                (root/(n+'.done')).touch()
            engine.check_local_cache(root)
            (root/'arthropoda_odb12.2.done').unlink()
            with self.assertRaises(AssertionError): engine.check_local_cache(root)

    def test_materialize_profile(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td).resolve()
            src,dst=root/'augustus_config',root/'archive'
            profile=src/'profile'
            profile.mkdir(parents=True)
            (profile/'blosum62.qij').write_text('data')
            alias=profile/'default.qij'
            alias.symlink_to('blosum62.qij')
            engine.archive_augustus(src,dst)
            engine.write_manifest(dst)
            self.assertEqual(engine.verify_manifest(dst),2)
            self.assertTrue(alias.is_symlink())
            self.assertFalse((dst/'profile/default.qij').is_symlink())
            self.assertEqual((dst/'profile/default.qij').read_text(),'data')
            with self.assertRaises(AssertionError):engine.copy_tree(src,root/'other')

    def test_refuse_other_targets(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td).resolve()
            src=root/'augustus_config'
            profile=src/'profile'
            profile.mkdir(parents=True)
            (root/'external').write_text('data')
            (profile/'default.qij').symlink_to('../../external')
            with self.assertRaises(AssertionError):engine.archive_augustus(src,root/'archive')
            self.assertFalse((root/'archive').exists())

    def test_protein_summary_reconciled_with_distinct_markers(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td).resolve()
            (root/'summary.txt').write_text('## lineage: arachnida_odb12.2\nS:25%, 1\nD:25%, 1\nF:25%, 1\nM:25%, 1\nN:4\n')
            table=root/'full_table.tsv'
            table.write_text('# Busco id\tStatus\tSequence\tScore\tLength\n1\tSingle\ta\n2\tDuplicated\tb\n2\tDuplicated\tc\n3\tFragmented\td\n4\tMissing\n')
            values=core.assessment(root,'arachnida')
            self.assertEqual((values['I'],values['C'],values['N']),(0,2,4))
            table.write_text(table.read_text().replace('Fragmented','Missing'))
            with self.assertRaises(AssertionError):core.assessment(root,'arachnida')


if __name__=='__main__': unittest.main()
