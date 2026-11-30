import sys

import pytest

from dsr_shelx.options import OptionsParser


def parse(monkeypatch, *args):
    monkeypatch.setattr(sys, 'argv', ['dsr', *args])
    return OptionsParser('')


@pytest.mark.parametrize('args, option, value', [
    (['-r', 'my', 'file.res'], 'res_file', 'my file.res'),
    (['-re', 'p21c.res'], 'external_restr', 'p21c.res'),
    (['-target', '1', '2', '3'], 'target_coords', [1.0, 2.0, 3.0]),
    (['-s', 'benz'], 'search_string', 'benz'),
    (['-x', 'tol', 'uene'], 'search_extern', 'toluene'),
    (['-ah', ' Toluene '], 'head_for_gui', 'toluene'),
    (['-c', ' benzene '], 'export_clip', 'benzene'),
    (['-e', 'benzene'], 'export_fragment', 'benzene'),
    (['-i', 'ALA.tgz'], 'import_grade', 'ALA.tgz'),
    (['-shx', '/does/not/exist/shelxl'], 'shelxl_ex', ''),
    (['-t'], 'invert', True),
    (['-g'], 'rigid_group', True),
    (['-n'], 'no_refine', True),
    (['-l'], 'list_db', True),
    (['-lc'], 'list_db_csv', True),
    (['-ea'], 'export_all', True),
    ([], 'res_file', False),
])
def test_options(monkeypatch, args, option, value):
    assert getattr(parse(monkeypatch, *args), option) == value


@pytest.mark.parametrize('args, option', [
    (['-target', '1', '2'], 'target_coords'),
    (['-s', 'benz;rm'], 'search_string'),
    (['-x', 'a/b'], 'search_extern'),
])
def test_invalid_options_exit(monkeypatch, args, option):
    options = parse(monkeypatch, *args)
    with pytest.raises(SystemExit):
        getattr(options, option)


def test_error_prints_help(monkeypatch, capsys):
    with pytest.raises(SystemExit):
        parse(monkeypatch).error()
    assert 'Disordered Structure Refinement' in capsys.readouterr().out


def test_help_shows_single_file_metavar(monkeypatch):
    help_text = parse(monkeypatch).parser.format_help()
    assert '-r "res file" ' in help_text
    assert '["res file" ...]' not in help_text


def test_update_option_is_ignored(monkeypatch):
    options = parse(monkeypatch, '-u', '-r', 'p21c.res')
    assert 'u' not in vars(options.all_options)
    assert options.res_file == 'p21c.res'
    assert '-u' not in options.parser.format_help()


def test_update_option_alone_exits_silently(monkeypatch, capsys):
    with pytest.raises(SystemExit) as exc:
        parse(monkeypatch, '-u')
    assert exc.value.code is None
    assert capsys.readouterr() == ('', '')


def test_shelxle_fit_call(monkeypatch, tmp_path):
    """Arguments exactly as ShelXle's DSRGui::fitDSR() passes them via QProcess."""
    shelxl = tmp_path / 'my progs' / 'shelxl'
    options = parse(monkeypatch, '-shx', str(shelxl), '-target', '0.1', '0.2', '0.3',
                    '-g', '-n', '-t', '-re', 'my file')
    assert options.all_options.shelxl_ex == str(shelxl)
    assert options.target_coords == [0.1, 0.2, 0.3]
    assert options.rigid_group and options.no_refine and options.invert
    assert options.external_restr == 'my file'
    assert options.res_file is False
