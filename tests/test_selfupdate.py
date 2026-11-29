import hashlib
import io
from types import SimpleNamespace

import pytest

from dsr_shelx import selfupdate
from dsr_shelx.version import VERSION


def test_get_current_dsr_version(monkeypatch):
    monkeypatch.setattr(selfupdate, '_urlopen', lambda url, silent=False: io.BytesIO(b'244\n'))
    assert selfupdate.get_current_dsr_version() == '244'


def test_get_current_dsr_version_without_connection(monkeypatch):
    def no_connection(url, silent=False):
        raise IOError

    monkeypatch.setattr(selfupdate, '_urlopen', no_connection)
    assert selfupdate.get_current_dsr_version(silent=True) == 0


@pytest.mark.parametrize('server_version, needed', [
    (VERSION, False),
    (str(int(VERSION) + 1), True),
    ('foo', False),
])
def test_is_update_needed(monkeypatch, server_version, needed):
    monkeypatch.setattr(selfupdate, 'get_current_dsr_version', lambda silent=False: server_version)
    assert selfupdate.is_update_needed(silent=True) is needed


@pytest.mark.parametrize('platform_name, system', [('Windows', 'win'), ('Darwin', 'mac'), ('Linux', 'lin')])
def test_get_system(monkeypatch, platform_name, system):
    monkeypatch.setattr('platform.system', lambda: platform_name)
    assert selfupdate.get_system() == system


def test_sha512_checksum(tmp_path):
    archive = tmp_path / 'DSR-207.tar.gz'
    archive.write_bytes(b'DSR' * 50000)
    assert selfupdate.sha512_checksum(str(archive), block_size=1024) == hashlib.sha512(b'DSR' * 50000).hexdigest()


@pytest.mark.parametrize('sha_file_content', [
    '{sha}',
    '{sha}\n',
    '{SHA}\r\n',
    '{sha}  DSR-244.tar.gz\n',
])
def test_check_checksum_matches_downloaded_sha(tmp_path, monkeypatch, sha_file_content):
    archive = tmp_path / 'DSR-244.tar.gz'
    archive.write_bytes(b'DSR package')
    sha = hashlib.sha512(b'DSR package').hexdigest()
    content = sha_file_content.format(sha=sha, SHA=sha.upper()).encode('ascii')
    urls = []

    def fake_urlopen(url, silent=False, timeout=3):
        urls.append(url)
        return io.BytesIO(content)

    monkeypatch.setattr(selfupdate, '_urlopen', fake_urlopen)
    downloaded_sha, tgz_sha = selfupdate.check_checksum(SimpleNamespace(name=str(archive)), '244')
    assert downloaded_sha == tgz_sha == sha
    assert urls == ['https://dkratzert.de/files/dsr/DSR-244-sha512.sha']


@pytest.mark.parametrize('content', [b'0123abcd\n', b''])
def test_check_checksum_detects_mismatch(tmp_path, monkeypatch, content):
    archive = tmp_path / 'DSR-244.tar.gz'
    archive.write_bytes(b'DSR package')
    monkeypatch.setattr(selfupdate, '_urlopen', lambda url, silent=False, timeout=3: io.BytesIO(content))
    downloaded_sha, tgz_sha = selfupdate.check_checksum(SimpleNamespace(name=str(archive)), '244')
    assert downloaded_sha != tgz_sha
