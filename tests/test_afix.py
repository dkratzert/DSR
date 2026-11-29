from types import SimpleNamespace

import pytest

from dsr_shelx.afix import add_residue_to_dfix, collect_all_restraints, remove_duplicate_restraints, \
    remove_stddev_from_restraint, write_dbhead_to_file


def test_collect_all_restraints_joins_all_continuation_lines():
    reslist = ['SADI C1 C2 =\n', '  C3 C4 =\n', '  C5 C6\n', 'SIMU C1 > C6\n']
    assert collect_all_restraints(reslist) == ['SADI C1 C2 C3 C4 C5 C6', 'SIMU C1 > C6']


def test_collect_all_restraints_continuation_at_end_of_file():
    assert collect_all_restraints(['SADI C1 C2 =\n']) == ['SADI C1 C2 =']


def test_remove_duplicate_restraints_finds_restraints_over_three_lines():
    reslist = ['SADI 0.02 C1 C2 =\n', '  C3 C4 =\n', '  C5 C6\n']
    assert remove_duplicate_restraints(reslist, ['SADI C1 C2 C3 C4 C5 C6', 'SIMU C1 > C6']) == ['SIMU C1 > C6']


def test_write_dbhead_to_file_uses_next_free_number(tmp_path, monkeypatch):
    for num in range(1, 11):
        (tmp_path / 'dsr_{}_p21c.dfix'.format(num)).write_text('old restraints {}\n'.format(num))
    # The res file is not in the current working directory:
    monkeypatch.chdir(tmp_path.parent)
    dsrp = SimpleNamespace(resiflag=False)
    filename = write_dbhead_to_file(dsrp, str(tmp_path / 'p21c.dfix'), ['DFIX 1.5 C1 C2\n'], None, None)
    assert filename == 'dsr_11_p21c.dfix'
    assert (tmp_path / filename).read_text() == 'DFIX 1.5 C1 C2\n'
    assert (tmp_path / 'dsr_10_p21c.dfix').read_text() == 'old restraints 10\n'


def test_write_dbhead_to_file_reuses_residue_restraints(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path.parent)
    (tmp_path / 'dsr_CF3_4_p21c.dfix').write_text('existing\n')
    dsrp = SimpleNamespace(resiflag=True)
    filename = write_dbhead_to_file(dsrp, str(tmp_path / 'p21c.dfix'), ['new\n'], 'CF3', '4')
    assert filename == 'dsr_CF3_4_p21c.dfix'
    assert (tmp_path / filename).read_text() == 'existing\n'


@pytest.mark.parametrize('dfixes, resinum, result', [
    (['DFIX 1.456 C1 C2', 'DFIX 1.212 C3 C4'], 4, ['DFIX  1.456  C1_4  C2_4\n', 'DFIX  1.212  C3_4  C4_4\n']),
    (['DFIX 1.456 C1 C2', 'DFIX 1.212 C3 C4'], '5', ['DFIX  1.456  C1_5  C2_5\n', 'DFIX  1.212  C3_5  C4_5\n']),
    (['FLAT C6 C1 C2 C3', 'FLAT  C7  C1  C2  C3'], '2',
     ['FLAT  C6_2  C1_2  C2_2  C3_2\n', 'FLAT  C7_2  C1_2  C2_2  C3_2\n']),
])
def test_add_residue_to_dfix(dfixes, resinum, result):
    assert add_residue_to_dfix(dfixes, resinum) == result


@pytest.mark.parametrize('all_restraints, dbhead, result', [
    (["SADI C1 C2 C2 C3 C3 C4", "SADI C1 C3 C3 C5", "DFIX C1 C2", "SADI C4 C5 C5 C6"],
     ["SADI 0.02 C1 C2 C2 C3 C3 C4", "SADI 0.04 C1 C3 C3 C5", "DFIX 1.45 C1 C2"], []),
    (["SADI 0.02 C1 C2 C2 C3 C3 C4", "SADI 0.04 C1 C3 C3 C5", "DFIX 1.45 C1 C2"],
     ["SADI C1 C2 C2 C3 C3 C4", "SADI C1 C3 C3 C5", "DFIX C1 C2", "SADI C4 C5 C5 C6"], ['SADI C4 C5 C5 C6']),
])
def test_remove_duplicate_restraints_ignores_standard_deviations(all_restraints, dbhead, result, capsys):
    assert remove_duplicate_restraints(all_restraints, dbhead) == result
    assert capsys.readouterr().out == '\nAlready existing restraints were not applied again.\n'


@pytest.mark.parametrize('restraint', [['SADI', '0.02', 'C1', 'C2', 'C3', 'C4'], ['SADI', 'C1', 'C2', 'C3', 'C4']])
def test_remove_stddev_from_restraint(restraint):
    assert remove_stddev_from_restraint(restraint) == ['SADI', 'C1', 'C2', 'C3', 'C4']
