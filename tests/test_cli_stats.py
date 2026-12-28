"""Test cli stats."""
import json

import pytest

from idpconfgen import Path
from idpconfgen.cli import ap


@pytest.fixture(autouse=True)
def in_tmp_path(tmp_path, monkeypatch):
    """Run in a temporary folder with a database and a FASTA file."""
    monkeypatch.chdir(tmp_path)
    db = {
        'ENT1_A': {'fasta': 'AGAGK', 'dssp': 'LLLLL'},
        'ENT2_A': {'fasta': 'FYAWW', 'dssp': 'LLLHH'},
        }
    Path('db.json').write_text(json.dumps(db))
    Path('one.fasta').write_text('>P1\nAF\n')
    Path('two.fasta').write_text('>P1\nAF\n>P2\nKK\n')


def run(*args):
    """Run `idpconfgen stats` and return the counts of each fragment size."""
    cmd = ap.parse_args(['stats', 'db.json', *args])
    cmd.func(**vars(cmd))
    counts = {}
    for size in (1, 2):
        header, *lines = Path(f'count_stats_{size}.csv').read_text().splitlines()  # noqa: E501
        pairs = (line.split(',') for line in lines)
        counts[size] = {mer: int(count) for mer, count in pairs}
    return header, counts


@pytest.mark.parametrize('seq', ['AF', 'one.fasta', 'two.fasta'])
def test_input_seq(seq):
    """Test sequences and FASTA files, where the first sequence is used."""
    header, counts = run('-seq', seq)
    assert header.endswith(' AF')
    assert counts == {1: {'A': 3, 'F': 1}, 2: {'AF': 0}}


@pytest.mark.parametrize(
    'args,expected',
    [
        (
            ['-urestol', '{"A": "AG"}'],
            {1: {'[AG]': 5, 'F': 1}, 2: {'[AG]F': 0}},
            ),
        (
            ['-urestol', '{"F": "FG"}'],
            {1: {'A': 3, '[FG]': 3}, 2: {'A[FG]': 2}},
            ),
        (
            ['-edss50', '5'],
            {1: {'[A]': 3, '[FY]': 2}, 2: {'[A][FY]': 0}},
            ),
        ],
    )
def test_residue_tolerance(args, expected):
    """Test residue substitutions are used."""
    _, counts = run('-seq', 'AF', *args)
    assert counts == expected
