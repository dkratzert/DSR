import unittest

import pytest

from dsr_shelx import atomhandling, misc
from dsr_shelx.restraints import format_atom_names
from tests.test_all import db_testhead, wraphead, atomnames, formated_atoms, part_atoms, resi_atoms, resi_atoms2, cell, \
    coord1, coord2


class MiscTest(unittest.TestCase):
    def setUp(self):
        self.dbatoms = [['O1', '3', '-0.01453', '1.66590', '0.10966'],
                        ['C1', '1', '-0.00146', '0.26814', '0.06351'],
                        ['C2', '1', '-1.13341', '-0.23247', '-0.90730'],
                        ['Sn1', '4', '-2.34661', '-0.11273', '-0.34544']]
        self.strdbatoms = ['O1 3 -0.01453 1.66590 0.10966 11.00 0.05',
                           'C1 1 -0.00146 0.26814 0.06351 11.00 0.05',
                           'C2 1 -1.13341 -0.23247 -0.90730 11.00 0.05',
                           'Sn1 4 -2.34661 -0.11273 -0.34544 -21.00 0.05']
        self.residue_atoms = ['O1 3 -0.01453 1.66590 0.10966 11.00 0.05',
                              'C1 1 -0.00146 0.26814 0.06351 11.00 0.05',
                              'RESI 4 BENZ',
                              'C2 1 -1.13341 -0.23247 -0.90730 11.00 0.05',
                              'Sn1 4 -2.34661 -0.11273 -0.34544 -21.00 0.05']
        self.string = 'O1   3   -0.01453   1.66590   0.10966\nC1   1   -0.00146   0.26814   0.06351\nC2   1   -1.13341   -0.23247   -0.90730\nSn1   4   -2.34661   -0.11273   -0.34544'
        self.multi = 'rem dsr put oc(cf3)3 with o1 c1 c2 c3 c4 on O1_3 c1_3 q6 Q4 q7 resi cf3 =\
                        PART 2 occ -31'

    def testrun_find_line_of_residue(self):
        self.maxDiff = None
        number, string = line = misc.find_line_of_residue(self.residue_atoms, '4')
        self.assertNotEqual(number, 3)
        self.assertEqual(number, 2)
        self.assertEqual(len(line), 2)
        self.assertEqual(string, 'RESI 4 BENZ')

    def testrun_get_atoms(self):
        self.maxDiff = None
        noatoms = atomhandling.get_atoms([])
        self.assertEqual(noatoms, [])
        # atoms = atomhandling.get_atoms(self.dbatoms)
        # self.assertListEqual(atoms, self.dbatoms)
        stratoms = atomhandling.get_atoms(self.strdbatoms)
        self.assertListEqual(stratoms, self.dbatoms)
        tst = atomhandling.get_atoms(['O1 3 -0.01453 1.66590 0.10966'])
        tst2 = atomhandling.get_atoms(['O1 3 -0.01453 1.66590'])
        tst3 = atomhandling.get_atoms('O1 3 -0.01453 1.66590  0.10966')
        self.assertEqual(tst, [['O1', '3', '-0.01453', '1.66590', '0.10966']])
        self.assertEqual(tst2, [])
        self.assertEqual(tst3, [])

    def testrun_ll_to_string(self):
        llstr = misc.ll_to_string(self.dbatoms)
        self.assertEqual(llstr, self.string)

    def testrun_multiline(self):
        self.maxDiff = None
        mult = misc.multiline_test(self.multi)
        mult2 = misc.multiline_test('O1 3 -0.01453 1.66590 0.10966 11.00 0.05')
        with self.assertRaises(AttributeError):
            misc.multiline_test([['O1', '3', '-0.01453', '1.66590', '0.10966']])
        self.assertEqual(mult, True)
        self.assertEqual(mult2, False)

    def testrun_find_multi_lines(self):
        self.maxDiff = None
        found = misc.find_multi_lines(self.strdbatoms, '[A-z][0-9]')
        self.assertEqual(found, [0, 1, 2])
        found2 = misc.find_multi_lines(self.strdbatoms, '[A-z][0-9] khgf')
        self.assertEqual(found2, [])
        with self.assertRaises(TypeError):
            misc.find_multi_lines(self.dbatoms, '[A-z][0-9]')

    def testrun_wrap_headlines(self):
        self.maxDiff = None
        unwraped = ['SADI C1 C2 C1 C3 C1 C4',
                    'SADI F1 C2 F2 C2 F3 C2 F4 C3 F5 C3 F6 C3 F7 C4 F8 C4 F9 C4 F4 C3 F5 C3 F6 C3 F7 C4 F8 C4 F9 C4',
                    'SADI 0.04 C2 C3 C3 C4 C2 C4', 'SADI 0.04 O1 C2 O1 C3 O1 C4',
                    'SADI 0.04 F1 F2 F2 F3 F3 F1 F4 F5 F5 F6 F6 F4 F7 F8 F8 F9 F9 F7',
                    'SADI 0.04 F1 C1 F2 C1 F3 C1 F4 C1 F5 C1 F6 C1 F7 C1 F8 C1 F9 C1',
                    'SIMU O1 > F9', 'RIGU O1 > F9']
        head = misc.wrap_headlines(db_testhead)
        self.assertListEqual(head, wraphead)
        unwrap = misc.unwrap_head_lines(wraphead)
        self.assertListEqual(unwraped, unwrap)

    def disabled_testrun_which(self):
        which = misc.which('notepad')[0]
        self.assertEqual(which, 'C:\\Windows\\system32\\notepad.exe')

    def testrun_zero(self):
        zero = misc.zero(3, 3)
        zer0 = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]
        self.assertListEqual(zero, zer0)
        self.assertListEqual(misc.zero(5, 3), [[0, 0, 0]] * 5)

    def testrun_format_atom_names(self):
        names = format_atom_names(atomnames, part=2, resinum=4)
        names2 = format_atom_names(atomnames, part='2', resinum='4')
        names3 = format_atom_names(atomnames, part='2')
        names4 = format_atom_names(atomnames, resinum=91)
        names5 = format_atom_names(atomnames, part='2a')
        self.assertListEqual(formated_atoms, names)
        self.assertListEqual(formated_atoms, names2)
        self.assertListEqual(part_atoms, names3)
        self.assertListEqual(resi_atoms, names4)
        self.assertListEqual(atomnames, names5)

    def testrun_remove_partsymbol(self):
        def removep(at):
            atoms = []
            for i in at:
                atoms.append(misc.remove_partsymbol(i))
            return atoms

        remove1 = removep(formated_atoms)
        remove2 = removep(part_atoms)
        remove3 = removep(resi_atoms)
        self.assertListEqual(resi_atoms2, remove1)
        self.assertListEqual(atomnames, remove2)
        self.assertListEqual(resi_atoms, remove3)

    def testrun_atomic_distance(self):
        cellf = [float(i) for i in cell]
        dst = misc.atomic_distance(coord1, coord2, cellf)
        self.assertAlmostEqual(6.05249787959, dst, 5)

    def testrun_frac_to_cart(self):
        coord1 = (-0.186843, 0.282708, 0.526803)
        cellf = (10.5086, 20.9035, 20.5072, 90, 94.13, 90)
        cart = (-2.741505423999065, 5.909586678000002, 10.775200700893734)
        N1 = misc.frac_to_cart(coord1, cellf)
        for x, y in zip(cart, N1):
            self.assertAlmostEqual(x, y, 8)

    def testrun_subtract(self):
        m1 = [2, 0, 0]
        m2 = [1, 1.5, 0.104]
        sub = misc.subtract_vect(m1, m2)
        self.assertEqual(sub, (1, -1.5, -0.104))

    def testrun_vol_tetrahedron(self):
        # cell = (10.5086, 20.9035, 20.5072, 90, 94.13, 90)
        a = (0.838817, 0.484526, 0.190081)  # a ist um 0.01 ausgelenkt
        b = (0.875251, 0.478410, 0.256955)
        c = (0.789290, 0.456520, 0.301616)
        d = (0.674054, 0.430194, 0.280727)
        vol = misc.vol_tetrahedron(a, b, c, d, cell)
        self.assertAlmostEqual(0.063352, vol, 5)

    def testrun_dice_coefficient(self):
        string = 'Die Katze lauft im Schnee! CF3, Benzene'
        srch1 = 'Katz'
        srch2 = 'Benze'
        srch3 = 'Hallo du'
        srch4 = '124'
        dice1 = misc.dice_coefficient(string, srch1)
        dice2 = misc.dice_coefficient(string, srch2)
        dice3 = misc.dice_coefficient(string, srch3)
        dice4 = misc.dice_coefficient(string, srch4)
        self.assertEqual(dice1, 0.162162)
        self.assertEqual(dice2, 0.210526)
        self.assertEqual(dice3, 0.0)
        self.assertEqual(dice4, 0.0)


def test_join_floats():
    assert misc.join_floats([1.23456789123456, 1, 2, 3, 3.45, 5.6543, 1, 3456]) == \
           '1.235 1.000 2.000 3.000 3.450 5.654 1.000 3456.000'


@pytest.mark.parametrize('filename, result', [
    ('./tests/p21c.res', True),
    ('foo.bar', False),
    ('./tests/empty.txt', 'zero'),
    ('src/dsr_shelx/misc.py', True),
])
def test_check_file_exist(filename, result):
    assert misc.check_file_exist(filename) == result


def test_check_file_exist_prints_missing_file(capsys):
    misc.check_file_exist('foo.bar')
    assert capsys.readouterr().out == 'File "foo.bar" not found!\n'


def test_walkdir():
    assert misc.walkdir('setup/modpath.iss') == ['setup/modpath.iss']
    assert misc.walkdir('setup/modpath.iss', exclude=['.iss']) == []


def test_pairwise():
    liste = ['C1', 'C2', 'C2', 'C3', 'C4', 'C5', 'C5', 'C6']
    assert misc.pairwise(liste) == [('C1', 'C2'), ('C2', 'C3'), ('C4', 'C5'), ('C5', 'C6')]


def test_mean():
    assert misc.mean([1, 2, 3, 4, 1, 2, 3, 4]) == 2.5
    assert round(misc.mean([1, 2, 3, 4, 1, 2, 3, 4.1, 1000000]), 4) == 111113.3444
    assert misc.mean([1.334, 1.322, 1.345, 1.451, 1.000, 1.434, 1.321, 1.322]) == pytest.approx(1.316125)


@pytest.mark.parametrize('values, result', [
    ([2], 2),
    ([1, 2, 3, 4, 1, 2, 3, 4, 1, 2, 3, 4], 2.5),
    ([1, 2, 3, 4, 1, 2, 3, 4, 1, 2, 3, 4.1, 1000000], 3),
    ([1.334, 1.322, 1.345, 1.451, 1.000, 1.434, 1.321, 1.322], 1.328),
])
def test_median(values, result):
    assert misc.median(values) == result


def test_median_of_empty_list():
    with pytest.raises(ValueError, match='Need a non-empty iterable'):
        misc.median([])


def test_std_dev():
    assert round(misc.std_dev([1.334, 1.322, 1.345, 1.451, 1.000, 1.434, 1.321, 1.322]), 8) == 0.13797871
    assert round(misc.std_dev([1.234, 1.222, 1.345, 1.451, 2.500, 1.234, 1.321, 1.222]), 8) == 0.43536797


def test_nalimov_test():
    data = [1.120, 1.234, 1.224, 1.469, 1.145, 1.222, 1.123, 1.223, 1.2654, 1.221, 1.215]
    assert misc.nalimov_test(data) == [3]


def test_flatten():
    assert misc.flatten([['wer', 234, 'brdt5'], ['dfg'], [[21, 34, 5], ['fhg', 4]]]) == \
           ['wer', 234, 'brdt5', 'dfg', 21, 34, 5, 'fhg', 4]


def test_find_line():
    inp = ['Hallo blub', 'foo bar blub', '123', '1 blub 2 3 4']
    assert misc.find_line(inp, '.*blub.*') == 0
    assert misc.find_line(inp, 'nonono') is False
    with pytest.raises(TypeError, match='expected string or'):
        misc.find_line([['foo'], ['bar']], '.*blub.*')


def test_remove_file_does_not_fail_on_missing_file():
    assert misc.remove_file('foobar') is None


@pytest.mark.parametrize('lines, width, result', [
    (['foo bar this is text to wrap. blah bub'], 15, ['foo bar this is =\n   text to wrap. =\n   blah bub\n']),
    (['SADI C1 C2 C3 C4'], 10, ['SADI C1 C2 =\n   C3 C4\n']),
    (['REM HFIX 123 C1 C2 C3 C4 C5'], 18, ['REM HFIX 123 C1 C2 =\n   C3 C4 C5\n']),
])
def test_wrap_headlines(lines, width, result):
    assert misc.wrap_headlines(lines, width) == result


def test_wrap_stringlist():
    assert misc.wrap_stringlist(['REM foo bar baz foo bar baz blah blub', 'REM 2foo bar baz foo bar baz blah blub'],
                                36) == ['REM foo bar baz foo bar baz blah\nREM blub\n',
                                        'REM 2foo bar baz foo bar baz blah\nREM blub\n']


def test_wrap_text():
    assert misc.wrap_text('SADI 0.02 C1A C2A C2A C3A C3A C4A C4A C5A C5A C6A', maxlen=30) == \
           'SADI 0.02 C1A C2A C2A C3A C3A =\n C4A C4A C5A C5A C6A'


@pytest.mark.parametrize('lines, result', [
    (['SADI C1 C2 =\n', '  C3 C4'], ['SADI C1 C2 C3 C4']),
    (['foo bar this is =\n   text to wrap. =\n   blah bub\n'], ['foo bar this is text to wrap. blah bub']),
])
def test_unwrap_head_lines(lines, result):
    assert misc.unwrap_head_lines(lines) == result


def test_unwrap_head_lines_of_wrapped_multiline_string():
    lines = ['REM name: ser\nREM HFIX 23 C2 C3 C4  C6 C8 C10\nSADI bar']
    assert misc.unwrap_head_lines(misc.wrap_headlines(lines)) == \
           ['REM name: ser\nREM HFIX 23 C2 C3 C4  C6 C8 C10\nSADI bar\n']


@pytest.mark.parametrize('name, result', [
    ('C2_4b', 'C2_4'),
    ('C22_b', 'C22'),
    ('C_5', 'C_5'),
    ('SAME/SADI', 'SAME/SADI'),
    ('C22_4^b', 'C22_4'),
    ('C23^b', 'C23'),
    ('C24_0^b', 'C24'),
    ('C25_0b', 'C25'),
])
def test_remove_partsymbol(name, result):
    assert misc.remove_partsymbol(name) == result


def test_id_generator():
    assert misc.id_generator(1, 'a') == 'a'


def test_shift():
    assert misc.shift('hello world', 3) == 'lo worldhel'
    assert misc.shift(['sdfg', 'dsfg', '111', '222'], 1) == ['dsfg', '111', '222', 'sdfg']


@pytest.mark.parametrize('coord1, coord2, cell, shortest_dist, result', [
    ((-0.186843, 0.282708, 0.526803), (-0.155278, 0.264593, 0.600644), (10.5086, 20.9035, 20.5072, 90, 94.13, 90),
     False, 1.5729229943265979),
    ([-0.184235, 0.955143, -0.181577], [0.437437, 1.162938, 0.182932], [14.0452, 14.0452, 12.2008, 90, 90, 90],
     False, 10.224259725884533),
    ([0.455143, 1.184235, 0.181577], [0.437437, 1.162938, 0.182932], [14.0452, 14.0452, 12.2008, 90, 90, 90],
     True, 0.38934604708396064),
])
def test_atomic_distance_examples(coord1, coord2, cell, shortest_dist, result):
    assert misc.atomic_distance(coord1, coord2, cell, shortest_dist=shortest_dist) == pytest.approx(result)


def test_orthogonal_matrix():
    import mpmath as mpm
    cell = (10.5086, 20.9035, 20.5072, 90, 94.13, 90)
    amatrix = misc.A(cell).orthogonal_matrix
    cart = amatrix * mpm.matrix((-0.186843, 0.282708, 0.526803))
    assert mpm.nstr(cart) == '[-2.74151]\n[ 5.90959]\n[ 10.7752]'
    cartcoord = mpm.matrix([['-2.74150542399906'], ['5.909586678'], ['10.7752007008937']])
    assert mpm.nstr(amatrix ** -1 * cartcoord) == '[-0.186843]\n[ 0.282708]\n[ 0.526803]'


def test_cart_to_frac():
    cell = (10.5086, 20.9035, 20.5072, 90, 94.13, 90)
    assert misc.cart_to_frac([-2.74150542399906, 5.909586678, 10.7752007008937], cell) == \
           [-0.186843, 0.282708, 0.526803]


def test_determinante():
    assert misc.determinante([[2, 0, 0], [0, 2, 0], [0, 0, 2]]) == 8


def test_subtract_vect_example():
    assert misc.subtract_vect([1, 2, 3], [3, 2, 2]) == (-2, 0, 1)


SOURCE = [[-0.01453, 1.6659, 0.10966], [-0.00146, 0.26814, 0.06351], [-0.27813, -0.21605, 1.52795]]
CENTROID = [-0.09804, 0.57266333, 0.56704]


def test_matrix_minus_vect():
    result = misc.matrix_minus_vect(SOURCE, CENTROID)
    expected = [[0.08351, 1.09323667, -0.45738], [0.09658, -0.30452333, -0.50353], [-0.18009, -0.78871333, 0.96091]]
    for row, expected_row in zip(result, expected, strict=True):
        assert row == pytest.approx(expected_row)
    assert misc.matrix_minus_vect([[1, 1, 1], [2, 2, 2], [3, 3, 3]], [1, 1, 1]) == [[0, 0, 0], [1, 1, 1], [2, 2, 2]]


def test_matrix_plus_vect():
    result = misc.matrix_plus_vect(SOURCE, CENTROID)
    expected = [[-0.11257, 2.23856333, 0.6767], [-0.0995, 0.84080333, 0.63055], [-0.37617, 0.35661333, 2.09499]]
    for row, expected_row in zip(result, expected, strict=True):
        assert row == pytest.approx(expected_row)


def test_transpose():
    assert misc.transpose([[1, 2, 3], [1, 2, 3], [1, 2, 3]]) == [(1, 1, 1), (2, 2, 2), (3, 3, 3)]


def test_norm_vec():
    assert misc.norm_vec([1, 2, 1]) == pytest.approx((0.4082482904638631, 0.8164965809277261, 0.4082482904638631))


def test_vol_unitcell():
    assert misc.vol_unitcell(2, 2, 2, 90, 90, 90) == 8.0


@pytest.mark.parametrize('first, second, result', [
    ('hallo', 'holla', 0.25),
    ('Banze', 'Benzene', 0.444444),
    ('halo', 'Haaallo', 0.75),
    ('hallo', 'Haaallo', 0.888889),
    ('hallo', 'Hallo', 1.0),
    ('aaa', 'BBBBB', 0.0),
])
def test_dice_coefficient_examples(first, second, result):
    assert misc.dice_coefficient(first, second) == result


@pytest.mark.parametrize('first, second, result', [
    ('hallo', 'holla', 0.5),
    ('Banze', 'Benzene', 0.8),
    ('halo', 'Haaallo', 1.333333),
    ('hallo', 'Haaallo', 1.6),
    ('hallo', 'Hallo', 2.0),
    ('aaa', 'BBBBB', 0.0),
    ('', '', 0.0),
])
def test_dice_coefficient2(first, second, result):
    assert misc.dice_coefficient2(first, second) == result


def test_longest_common_substring():
    assert misc.longest_common_substring('hello world how is foo bar?',
                                         'hello daniel how is foo in the world?') == ' how is foo '


def test_levenshtein():
    assert misc.levenshtein('hallo', 'holla') == 2


def test_distance():
    assert misc.distance(1, 1, 1, 2, 2, 2, 4) == 1.7321
    assert misc.distance(1, 0, 0, 2, 0, 0, 4) == 1.0


@pytest.mark.parametrize('first, second, result', [
    (1.0001, 1.0005, True),
    (1.1, 1.0005, False),
    (2, 1, False),
])
def test_almost_equal(first, second, result):
    assert misc.almost_equal(first, second) is result


def test_file_len():
    assert misc.file_len('tests/p21c.hkl') == 42976


@pytest.mark.parametrize('size, result', [
    (4, [[1, 2, 3, 4], [4, 5, 6, 7], [7, 8, 9, 10], [10, 11, 12, 13], [12, 13, 14, 15]]),
    # Not working with that chunk size:
    (3, [[13, 14, 15], [13, 14, 15], [13, 14, 15], [13, 14, 15], [13, 14, 15]]),
    (5, [[1, 2, 3, 4, 5], [4, 5, 6, 7, 8], [7, 8, 9, 10, 11], [10, 11, 12, 13, 14], [11, 12, 13, 14, 15]]),
])
def test_get_overlapped_chunks(size, result):
    assert misc.get_overlapped_chunks(list(range(1, 16)), size) == result


def test_chunks():
    items = [1, 2, 3, 4, 5, 6, 7, 8, 9, 0, 'a', 'b', 'c', 'd', 'e', 'f']
    assert misc.chunks(items, 5) == [[1, 2, 3, 4, 5], [6, 7, 8, 9, 0], ['a', 'b', 'c', 'd', 'e'], ['f']]
    assert misc.chunks(items, 1) == [[item] for item in items]
    assert misc.chunks(items, 50) == [items]
