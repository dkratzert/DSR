import unittest
from pathlib import Path

import pytest

from dsr_shelx import dbfile
from dsr_shelx.export import Export
from dsr_shelx.version import VERSION

TESTS_DIR = Path(__file__).parent


class ExportTest(unittest.TestCase):
    def setUp(self):
        self.maxDiff = None
        self.invert = False
        self.gdb = dbfile.ParseDB('./src/dsr_shelx/dsr_db.txt')
        self.export_clip = 'benzene'
        self.resgood = ['TITL toluene\n', 'REM This file was exported by DSR version {}\n'.format(VERSION),
                        'REM Name: Toluene, C7H8\nREM Source: CCDC CESLUJ\n',
                        'CELL 0.71073    11.246   14.123   27.184   90.000  100.079   90.000\n',
                        'ZERR    1.00   0.000    0.000    0.000    0.000    0.000    0.000\n', 'LATT  -1\n', 'SFAC C\n',
                        'UNIT 1 \n',
                        'REM  RESIDUE: TOL\n',
                        'REM Sum formula: C7 \n',
                        'WGHT  0.1\n',
                        'FVAR  1\n',
                        'rem Restraints from DSR database:\n',
                        'SADI C2 C3 C3 C4 C4 C5 C5 C6 C6 C7 C7 C2\nSADI 0.04 C2 C6 C2 C4 C7 C5 C3 C7 C4 C6 C3 C5\nDFIX 1.51 C1 C2\nSADI 0.04 C1 C7 C1 C3\nFLAT C1 > C7\nSIMU C1 > C7\nRIGU C1 > C7\n',
                        'rem Restraints from atom connectivities:\n',
                        ['DFIX 1.3922 C3   C2  \n',
                         'DFIX 1.3775 C3   C4  \n',
                         'DFIX 1.5058 C2   C1  \n',
                         'DFIX 1.3946 C2   C7  \n',
                         'DFIX 1.3802 C7   C6  \n',
                         'DFIX 1.3814 C6   C5  \n',
                         'DFIX 1.3897 C5   C4  \n',
                         'DANG 2.5246 C1   C3  \n',
                         'DANG 2.5243 C1   C7  \n',
                         'DANG 2.4183 C2   C4  \n',
                         'DANG 2.4124 C2   C6  \n',
                         'DANG 2.3878 C3   C7  \n',
                         'DANG 2.3909 C3   C5  \n',
                         'DANG 2.3961 C4   C6  \n',
                         'DANG 2.3967 C5   C7  \n',
                         'FLAT C2 C7 C6 C1\n',
                         'FLAT C6 C5 C4 C3\n'],
                        'rem end of restraints\n',
                        '\n',
                        ['C1   1     0.34810   0.50619   0.44851   11.0   0.04\n',
                         'C2   1     0.37174   0.58816   0.41613   11.0   0.04\n',
                         'C3   1     0.27706   0.63878   0.38821   11.0   0.04\n',
                         'C4   1     0.29758   0.71355   0.35825   11.0   0.04\n',
                         'C5   1     0.41548   0.73951   0.35559   11.0   0.04\n',
                         'C6   1     0.51068   0.69033   0.38312   11.0   0.04\n',
                         'C7   1     0.48938   0.61536   0.41297   11.0   0.04\n'],
                        '\nHKLF 0\nEND\n']
        self.resgoodall = ['TITL toluene\n', 'REM This file was exported by DSR version {}\n'.format(VERSION),
                           'REM Name: Toluene, C7H8\nREM Source: CCDC CESLUJ\n',
                           'CELL 0.71073    11.246   14.123   27.184   90.000  100.079   90.000\n',
                           'ZERR    1.00   0.000    0.000    0.000    0.000    0.000    0.000\n',
                           'LATT  -1\n', 'SFAC C\n',
                           'UNIT 1 \n',
                           'REM  RESIDUE: TOL\n',
                           'REM Sum formula: C7 \n',
                           'WGHT  0.1\n',
                           'FVAR  1\n',
                           '\n',
                           ['C1   1     0.34810   0.50619   0.44851   11.0   0.04\n',
                            'C2   1     0.37174   0.58816   0.41613   11.0   0.04\n',
                            'C3   1     0.27706   0.63878   0.38821   11.0   0.04\n',
                            'C4   1     0.29758   0.71355   0.35825   11.0   0.04\n',
                            'C5   1     0.41548   0.73951   0.35559   11.0   0.04\n',
                            'C6   1     0.51068   0.69033   0.38312   11.0   0.04\n',
                            'C7   1     0.48938   0.61536   0.41297   11.0   0.04\n'],
                           '\nHKLF 0\nEND\n']

    def testrun_format_calced_coords(self):
        export = Export(self.gdb, invert=False)
        bigcell = export.expand_calced_cell([1, 1, 1, 90, 90, 90], self.gdb.get_atoms(self.export_clip))[0]
        smallcell = export.expand_calced_cell([2, 1, 1, 90, 90, 90], self.gdb.get_atoms(self.export_clip))[0]
        cell1 = [50, 50, 50, 90, 90, 90]
        cell2 = [2, 1, 1, 90, 90, 90]
        self.assertListEqual(bigcell, cell1)
        self.assertListEqual(smallcell, cell2)

    def testrun_expand_calced_cell_atoms(self):
        export = Export(self.gdb)
        atoms = export.expand_calced_cell([1, 1, 1, 90, 90, 90], self.gdb.get_atoms('benzene'))[1]
        self.assertListEqual(atoms, [['C1', 1, 0.0176, -0.006618, 0.005344], ['C2', 1, 0.015724, -0.007554, 0.004762],
                                     ['C3', 1, 0.015212, -0.006368, 0.003851], ['C4', 1, 0.016584, -0.004244, 0.00351],
                                     ['C5', 1, 0.018464, -0.003288, 0.00408], ['C6', 1, 0.018976, -0.004464, 0.004998]])

    def testrun_format_atoms_for_export(self):
        export = Export(gdb=self.gdb)
        atoms = self.gdb.get_atoms('toluene')
        cell = self.gdb.get_cell('toluene')
        self.assertListEqual(export.format_atoms_for_export(cell, atoms, gui=False),
                             ['C1      6  1.7810   7.1491  12.0042',
                              'C2      6  2.2009   8.3068  11.1376',
                              'C3      6  1.2689   9.0217  10.3903',
                              'C4      6  1.6422  10.0777   9.5884',
                              'C5      6  2.9808  10.4443   9.5173',
                              'C6      6  3.9205   9.7497  10.2541',
                              'C7      6  3.5389   8.6909  11.0530'])
        self.assertListEqual(export.format_atoms_for_export(cell, atoms, gui=True),
                             ['C1 6 1.78099 7.14907 12.00423', 'C2 6 2.20089 8.30676 11.13758',
                              'C3 6 1.26895 9.02168 10.39032', 'C4 6 1.64225 10.07768 9.58845',
                              'C5 6 2.98081 10.44432 9.51725', 'C6 6 3.92045 9.74974 10.25408',
                              'C7 6 3.53891 8.69091 11.05301'])

    def testrun_export_resfile(self):
        export = Export(gdb=self.gdb)
        self.assertListEqual(export.export_resfile('water'), [
            'TITL water\n', 'REM This file was exported by DSR version {}\n'.format(VERSION),
            'REM Name: Water, H2O\n', 'REM Source: pbe1pbe/6-311++G(3df,3pd), Ilia A. Guzei\n', '\n',
            'CELL 0.71073  50.0000  50.0000  50.0000  90.0000  90.0000  90.0000\n',
            'ZERR    1.00   0.000    0.000    0.000    0.000    0.000    0.000\n',
            'LATT  -1\n', 'SFAC O  H\n', 'UNIT 1  1 \n', 'REM  RESIDUE: H2O\n', 'REM Sum formula: O1 H2 \n',
            'WGHT  0.1\n', 'FVAR  1.0\n', 'rem Restraints from DSR database:\n',
            'DFIX 0.9584 0.001 O1 H1 O1 H2\nDFIX 1.5150 0.001 H1 H2\n',
            'rem Restraints from atom connectivities:\n',
            ['DFIX 0.9584 H1   O1  \n', 'DFIX 0.9584 O1   H2  \n', 'DANG 1.5151 H1   H2  \n'],
            'rem end of restraints\n', '\n',
            ['O1   1     0.00000   0.00000   0.00000   11.0   0.04\n',
             'H1   2     0.01917   0.00000   0.00000   11.0   0.04\n',
             'H2   2    -0.00478   0.01856   0.00000   11.0   0.04\n'],
            '\nHKLF 0\nEND\n'])

    def testrun_export_to_gui(self):
        export = Export(gdb=self.gdb)
        toluene = ('C1 6 1.78099 7.14907 12.00423;;C2 6 2.20089 8.30676 11.13758;;C3 6 1.26895 9.02168 10.39032;;'
                   'C4 6 1.64225 10.07768 9.58845;;C5 6 2.98081 10.44432 9.51725;;C6 6 3.92045 9.74974 10.25408;;'
                   'C7 6 3.53891 8.69091 11.05301')
        self.assertEqual(export.export_to_gui(fragname='toluene'), toluene)
        self.assertEqual(export.export_to_gui(fragname='TOLUENE'), toluene)

    @unittest.skip('This can fail because of user rights')
    def testrun_export_to_clip(self):
        """
        Exports the current fragment to the clipboard.
        """
        gdb = dbfile.ParseDB('./src/dsr_shelx/dsr_db.txt')
        export = Export(gdb)
        self.assertTrue(export.export_to_clip('benzene'))


def test_write_res_file(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    Export(dbfile.ParseDB(str(TESTS_DIR.parent / 'src/dsr_shelx/dsr_db.txt')), invert=True).write_res_file('Benzene')
    text = (tmp_path / 'benzene.res').read_text(encoding='latin1')
    for item in ('TITL benzene', 'SFAC C', 'REM Sum formula: C6', 'DFIX 1.', 'FLAT ', 'HKLF 0'):
        assert item in text
    assert len([line for line in text.splitlines() if line.startswith('C')]) == 6 + 1  # atoms and CELL


def test_export_all_fragments(tmp_path, monkeypatch):
    entry = ('<{0}>\nREM Name: {0}\nRESI {0}\nSADI C1 C2 C2 C3\nFRAG 17 1 1 1 90 90 90\n'
             'C1 1 0.0 0.0 0.0\nC2 1 1.5 0.0 0.0\nC3 1 3.0 0.0 0.0\n</{0}>\n')
    (tmp_path / 'db.txt').write_text(entry.format('fraga') + entry.format('fragb'))
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit):
        Export(dbfile.ParseDB(str(tmp_path / 'db.txt'))).export_all_fragments()
    assert (tmp_path / 'fraga.res').is_file() and (tmp_path / 'fragb.res').is_file()


def test_export_to_clip(monkeypatch):
    clipboard = []
    monkeypatch.setattr('pyperclip.setcb', clipboard.append)
    assert Export(dbfile.ParseDB(str(TESTS_DIR.parent / 'src/dsr_shelx/dsr_db.txt'))).export_to_clip('benzene')
    assert clipboard[0].startswith('FRAG') and clipboard[0].endswith('FEND')
    assert clipboard[0].count('\nC') == 6
