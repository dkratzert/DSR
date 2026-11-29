import os
import unittest

import pytest

from dsr_shelx import dbfile
from dsr_shelx.atomhandling import rename_restraints_atoms


class TestrenameDBHeadatoms(unittest.TestCase):
    def setUp(self):
        self.head = ['SADI_CF3 C1 C2 C1 C3 C1 C4', 'SADI_CF3 F1 C2 F2 C2 F3 C2 F4 C3'
                                                   ' F5 C3 F6 C3 F7 C4 F8 C4 F9 C4', 'SADI_CF3 0.04 C2 C3 C3 C4 C2 C4',
                     'SADI_CF3 0.04 O1 C2 O1 C3 O1 C4', 'SADI_CF3 0.04 F1 F2 F2 F3 F3'
                                                        ' F1 F4 F5 F5 F6 F6 F4 F7 F8 F8 F9 F9 F7',
                     'SADI_CF3 0.1 F1 C1 F2 '
                     'C1 F3 C1 F4 C1 F5 C1 F6 C1 F7 C1 F8 C1 F9 C1', 'SIMU_CF3 O1 > F9',
                     'RIGU_CF3 O1 > F9', 'RESI 4 CF3']
        self.old = ('O1', 'C1', 'C2', 'F1', 'F2', 'F3', 'C3', 'F4', 'F5', 'F6', 'C4', 'F7', 'F8', 'F9')
        self.new = ('F9A', 'F8A', 'F7A', 'C4A', 'F6A', 'F5A', 'F4A', 'C3A', 'F3A', 'F2A', 'F1A', 'C2A', 'C1A', 'O1A')
        self.new_rev = tuple(reversed(
            ['F9A', 'F8A', 'F7A', 'C4A', 'F6A', 'F5A', 'F4A', 'C3A', 'F3A', 'F2A', 'F1A', 'C2A', 'C1A', 'O1A']))

    def testrun_rename_dbheadatoms(self):
        newhead = rename_restraints_atoms(self.new, self.old, self.head)
        self.assertEqual(newhead[1].split()[5], self.new[8])
        self.assertEqual(newhead[6].split()[3], self.new[0])
        self.assertEqual(newhead[6].split()[0], 'SIMU_CF3')


class dbfileTest(unittest.TestCase):
    def setUp(self):
        self.maxDiff = None
        self.rdb = dbfile.ParseDB('./tests/db1.txt', "./tests/db2.txt")
        self.klein = ['\n', '<DMX>\n', 'REM test\n', 'RESI 3 TST1\n', 'SIMU C1\n', 'FRAG 17 1 1 1 90 90 90\n',
                      'O1  1  -1.3542148   -0.4780990   -0.5279749\n', '</DMX>']

    def testrun_dublicate_tags(self):
        with self.assertRaises(SystemExit):
            rdb = dbfile.ParseDB("./tests/db1_dublicate.TXT")


class globalDB(unittest.TestCase):
    def setUp(self):
        self.maxDiff = 9999
        self.klein = ['RESI ClBE ', 'SADI C1 Cl1 C2 Cl2 ',
                      'SADI 0.04 C6 Cl1 C2 Cl1 C1 Cl2 C3 Cl2 ',
                      'SAME C2 > C6 C1 ', 'FLAT C1 > Cl2 ',
                      'SIMU C1 > Cl2 ', 'RIGU C1 > Cl2']
        self.result = {'dmx': {'startline': 2,
                               'name': 'dmx',
                               'comments': ['REM test'],
                               'atoms': [['O1', 1, -1.3542148, -0.478099, -0.5279749]],
                               'cell': [1.0, 1.0, 1.0, 90.0, 90.0, 90.0],
                               'source': '',
                               'resi': 'TST1',
                               'restraints': ['SIMU C1'],
                               'endline': 8,
                               'hfix': [],
                               'dbname': 'dsr_user_db'},
                       'dme': {'startline': 1,
                               'name': 'dme',
                               'comments': ['REM test'],
                               'atoms': [['O1', 1, -1.3542148, -0.478099, -0.5279749]],
                               'cell': [1.0, 1.0, 1.0, 90.0, 90.0, 90.0],
                               'source': '',
                               'resi': '',
                               'restraints': [],
                               'endline': 5,
                               'hfix': [],
                               'dbname': 'dsr_db'}
                       }

    def testrun_build_db_dict(self):
        gdb = dbfile.ParseDB("tests/db1_klein.TXT", "tests/db2_klein.TXT")
        db = gdb.databases
        self.assertEqual(db['dmx']['startline'], 2)
        self.assertEqual(db['dmx']['name'], 'dmx')  # no name given, so name is fragment tag
        self.assertEqual(db['dmx']['dbname'], 'dsr_user_db')
        self.assertEqual(db['dmx']['restraints'], ['SIMU C1'])
        self.assertEqual(db['dmx']['cell'], [1, 1, 1, 90, 90, 90])
        self.assertEqual(db['dmx']['resi'], 'TST1')
        self.assertEqual(db, self.result)

    def testrun_get_residue_from_head2(self):
        # raises System exit, because residue in db_resinum.TXT is badly defined.
        main_dbpath = "tests/db_resinum.TXT"
        user_dbpath = "tests/db1.TXT"
        with self.assertRaises(SystemExit):
            gdb = dbfile.ParseDB(main_dbpath, user_dbpath)

    def testrun_get_fragment_atoms(self):
        x = -1.154
        z = 0.526
        o1 = ['O1', 1, -1.154, -0.748, 0.526]
        gdb = dbfile.ParseDB("tests/db1.TXT", "tests/db2.TXT")
        atom = gdb.get_atoms('dme')[0]
        self.assertListEqual(o1, atom)
        self.assertEqual(x, atom[2])
        self.assertEqual(z, atom[4])
        self.assertEqual(1, atom[1])
        self.assertEqual('O1', atom[0])

    def testrun_get_fragment_atoms_shortline(self):
        gdb = dbfile.ParseDB("tests/db1_shortline.TXT")
        # db = gdb.build_db_dict()
        atom = gdb.get_atoms('dme-free')
        self.assertEqual(len(atom), 5)
        self.assertEqual(atom[0][0], 'O2')

    def testrun_get_fragment_atoms_inv(self):
        x = -1.154
        z = 0.526
        o1 = ['O1', 1, -1.154, -0.748, 0.526]
        gdb = dbfile.ParseDB("tests/db1.TXT", "tests/db2.TXT")
        atom = gdb.get_atoms('dme')[0]
        self.assertListEqual(o1, atom)
        self.assertEqual(x, atom[2])
        self.assertEqual(z, atom[4])
        self.assertEqual(1, atom[1])
        self.assertEqual('O1', atom[0])

    def testrun_get_fragment_atoms_noatoms(self):
        with self.assertRaises(SystemExit):
            gdb = dbfile.ParseDB("tests/db1_noatoms.TXT", "tests/db2.TXT")
            gdb.get_atoms('dme-free')

    def testrun_get_fragment_atoms_noend(self):
        with self.assertRaises(SystemExit):
            gdb = dbfile.ParseDB("tests/db1_noend.TXT", "tests/db2.TXT")
            gdb.get_atoms('dme-free')

    def testrun_header_consistency(self):
        self.maxDiff = None
        main_dbpath = "./tests/db1_head_inconsistent.TXT"
        user_dbpath = "./tests/db2_klein.TXT"
        with self.assertRaises(SystemExit):
            gdb = dbfile.ParseDB(main_dbpath, user_dbpath)
            fragment = 'dmel'
            gdb.check_db_restraints_consistency(fragment)

    def testrun_header_consistency2(self):
        self.maxDiff = None
        maindb = "./tests/db1_head_inconsistent2.TXT"
        userdb = "./tests/db2_klein.TXT"
        with self.assertRaises(SystemExit):
            gdb = dbfile.ParseDB(maindb, userdb)
            fragment = 'dmem'
            head = gdb[fragment]['restraints']
            atoms = gdb.get_atoms(fragment, invert=True)
            gdb.check_db_restraints_consistency(fragment)

    def testrun_get_resi_from_fragment(self):
        self.maxDiff = None
        gdb = dbfile.ParseDB("tests/comment.TXT", 'tests/db1.txt')
        fragment = 'com1'
        resi = gdb.get_resi(fragment)
        line = gdb.get_startline(fragment)
        self.assertEqual(resi, 'DME')
        self.assertEqual(line, 2)


SADI_TEST_ENTRY = """<testfrag>
REM Name: Test fragment
RESI TST
SADI C1 C2 C2 C3
{second_sadi}
FRAG 17 1 1 1 90 90 90
C1 1 0.0 0.0 0.0
C2 1 1.5 0.0 0.0
C3 1 3.0 0.0 0.0
C4 1 4.5 0.0 0.0
C5 1 7.0 0.0 0.0
</testfrag>
"""


def _sadi_test_db(tmp_path, second_sadi):
    dbpath = tmp_path / 'db.txt'
    dbpath.write_text(SADI_TEST_ENTRY.format(second_sadi=second_sadi))
    return dbfile.ParseDB(maindb_path=str(dbpath))


def test_check_sadi_consistence_checks_all_sadi_lines(tmp_path, capsys):
    gdb = _sadi_test_db(tmp_path, 'SADI C1 C2 C2 C3 C3 C4 C4 C5')
    assert gdb.check_sadi_consistence('testfrag') is False
    assert 'Suspicious' in capsys.readouterr().out


def test_check_sadi_consistence_good_entry(tmp_path):
    gdb = _sadi_test_db(tmp_path, 'SADI C1 C2 C2 C3 C3 C4')
    assert gdb.check_sadi_consistence('testfrag') is True


def test_sum_formula_in_order_of_appearance():
    gdb = dbfile.ParseDB(maindb_path='./src/dsr_shelx/dsr_db.txt')
    assert gdb.get_sum_formula('oc(cf3)3') == 'O1 C4 F9 '


DSR_DB = './src/dsr_shelx/dsr_db.txt'


@pytest.fixture(scope='module')
def dsr_db():
    return dbfile.ParseDB(DSR_DB)


def test_parse(dsr_db):
    water = dsr_db.parse(os.path.abspath(DSR_DB), 'dsr_db')['water']
    assert water['name'] == 'Water, H2O'
    assert water['comments'] == []
    assert water['atoms'] == [['O1', 4, 0.0, 0.0, 0.0], ['H1', 2, 0.9584, 0.0, 0.0], ['H2', 2, -0.2392, 0.9281, 0.0]]
    assert water['cell'] == [1.0, 1.0, 1.0, 90.0, 90.0, 90.0]
    assert water['source'] == 'pbe1pbe/6-311++G(3df,3pd), Ilia A. Guzei'
    assert water['resi'] == 'H2O'
    assert water['restraints'] == ['DFIX 0.9584 0.001 O1 H1 O1 H2', 'DFIX 1.5150 0.001 H1 H2']
    assert water['dbname'] == 'dsr_db'
    assert water['hfix'] == []


def test_iter(dsr_db):
    assert [x for x in dsr_db][:3] == ['12-dichlorobenz', '12-difluorobenz', '12c4']


def test_get_head_for_gui(dsr_db, capsys):
    dsr_db.get_head_for_gui('benZene')
    assert capsys.readouterr().out.split() == """
    <tag> benzene </tag>
    <comment> Benzene, Benzol, Phenyl, C6H6 </comment>
    <source> UGEDEQ </source>
    <cell> 1;;1;;1;;90;;90;;90 </cell>
    <residue> BENZ </residue>
    <dbtype> dsr_db </dbtype>
    <restr> SADI 0.02 C1 C2 C2 C3 C3 C4 C4 C5 C5 C6 C6 C1;;SADI 0.04 C1 C5 C1 C3 C5 C3 C4 C2 C4 C6 C6 C2;;FLAT C1 > C6;;SIMU C1 > C6;;RIGU C1 > C6 </restr>
    """.split()


def test_get_hfixes(dsr_db):
    assert dsr_db.get_hfixes('Adamantane', 'ADAM') == ['REM HFIX_ADAM 23 C2 C3 C4 C6 C8 C10',
                                                       'REM HFIX_ADAM 13 C5 C7 C9']
    assert dsr_db.get_hfixes('Adamantane', '') == ['REM HFIX 23 C2 C3 C4 C6 C8 C10', 'REM HFIX 13 C5 C7 C9']
    assert dsr_db.get_hfixes('oc(cf3)3', '') == []


def test_get_restraints(dsr_db):
    assert dsr_db.get_restraints('Adamantane') == [
        'SADI C1 C2 C1 C3 C1 C4 C5 C6 C6 C7 C7 C8 C8 C9 C9 C10 C10 C5 C2 C9 C3 C7 C4 C5',
        'SADI 0.04 C2 C3 C3 C4 C4 C2 C5 C9 C9 C7 C7 C5 C6 C10 C6 C8 C8 C10',
        'SADI 0.05 C5 C8 C7 C10 C9 C6', 'SIMU C1 > C10', 'RIGU C1 > C10']


def test_get_atoms(dsr_db):
    assert dsr_db.get_atoms('water', cartesian=False) == [['O1', 4, 0.0, 0.0, 0.0], ['H1', 2, 0.9584, 0.0, 0.0],
                                                          ['H2', 2, -0.2392, 0.9281, 0.0]]
    assert dsr_db.get_atoms('isoprop', cartesian=True) == [
        ['O1', 1, 5.611626689944858, 4.650686219462244, 9.549527472636036],
        ['C1', 1, 5.969103603542006, 3.2932494073414893, 9.793246423730249],
        ['C2', 1, 4.814135175316713, 2.3627923165385942, 9.795180701119886],
        ['C3', 1, 7.0650724256725805, 2.9180586416449548, 8.82997628369121]]


def test_get_cell(dsr_db):
    assert dsr_db.get_cell('water') == [1.0, 1.0, 1.0, 90.0, 90.0, 90.0]
    with pytest.raises(SystemExit):
        dsr_db.get_cell('foobar')


def test_import_grade_name_and_resi_from_pdbfile(dsr_db):
    grade = dbfile.ImportGRADE('./tests/test-data/ALA.gradeserver_all.tgz', dsr_db)
    assert grade.get_name_from_pdbfile() == 'Alanine'
    assert grade.get_resi_from_pdbfile() == 'ALA'


@pytest.mark.parametrize('name, existing, result', [
    ('ABCD', [], 'ABC'),
    ('ABCD', ['abc'], 'ABC1'),
    ('ALA', ['ala', 'ala1'], 'ALA2'),
    ('ALA', ['ala'] + ['ala{}'.format(n) for n in range(1, 10)], 'AL10'),
])
def test_make_unique_name(name, existing, result):
    assert dbfile.ImportGRADE.make_unique_name(name, existing) == result
