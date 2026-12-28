"""Test cli sscalc."""
import json

import pytest

from idpconfgen import Path
from idpconfgen.cli import ap

from .test_libdssp import PDB_1BTE, fake_mkdssp  # noqa: F401


@pytest.fixture(autouse=True)
def in_tmp_path(tmp_path, monkeypatch):
    """Run in a temporary folder, where the log files are written."""
    monkeypatch.chdir(tmp_path)


def run(*args):
    """Run `idpconfgen sscalc`."""
    cmd = ap.parse_args(['sscalc', str(PDB_1BTE), *args])
    cmd.func(**vars(cmd))


@pytest.mark.parametrize('output', ['new.json', 'previous.json'])
def test_update(fake_mkdssp, output):  # noqa: F811
    """Test `-u` saves the previous entries together with the new ones."""
    exe = fake_mkdssp('3')
    run('-cmd', exe, '-o', 'expected.json')
    expected = json.loads(Path('expected.json').read_text())
    assert expected

    # one entry to keep, and another to update
    name = list(expected)[0]
    old = {'OLD_A': {'dssp': 'LLL', 'fasta': 'AAA', 'resids': '1,2,3'}}
    previous = json.dumps({**old, name: {'dssp': 'L'}})
    Path('previous.json').write_text(previous)

    run('-cmd', exe, '-u', 'previous.json', '-o', output)
    assert json.loads(Path(output).read_text()) == {**old, **expected}
    if output != 'previous.json':
        assert Path('previous.json').read_text() == previous
