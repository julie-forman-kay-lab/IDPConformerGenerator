"""Test cli makecsss."""
import json

import pytest

from idpconfgen.cli_makecsss import (
    ap,
    join_csss_files,
    main,
    parse_custom_pattern,
    parse_custom_pattern_of_chains,
    )
from idpconfgen.core.exceptions import CSSSError
from idpconfgen.libs.libcsss import read_csss, read_csss_of_chains


@pytest.fixture(autouse=True)
def in_tmp_path(tmp_path, monkeypatch):
    """Run in a temporary folder, where the log files are written."""
    monkeypatch.chdir(tmp_path)


@pytest.mark.parametrize(
    'pattern,expected',
    [
        (
            '1-3 L 0.3|1-3 H 0.8|4-5 X 1.0',
            {
                1: {'L': 0.3, 'H': 0.8},
                2: {'L': 0.3, 'H': 0.8},
                3: {'L': 0.3, 'H': 0.8},
                4: {'X': 1.0},
                5: {'X': 1.0},
                },
            ),
        ('7 E 1', {7: {'E': 1.0}}),
        ('7 E 1|', {7: {'E': 1.0}}),
        (' 7   E   1 | 8 H 2e-1 ', {7: {'E': 1.0}, 8: {'H': 0.2}}),
        # later entries overwrite
        ('1-3 L 0.3|2 L 0.9', {1: {'L': 0.3}, 2: {'L': 0.9}, 3: {'L': 0.3}}),
        # "-" is the blank DSSP code
        ('1-2 - 0.3|1-2 T 0.7', {1: {' ': 0.3, 'T': 0.7}, 2: {' ': 0.3, 'T': 0.7}}),  # noqa: E501
        ('3 HG 1|3 P 0', {3: {'HG': 1.0, 'P': 0.0}}),
        ('12-12 G 1', {12: {'G': 1.0}}),
        ],
    )
def test_parse_custom_pattern(pattern, expected):
    """Test patterns are read."""
    assert parse_custom_pattern(pattern) == expected


@pytest.mark.parametrize(
    'pattern,message',
    [
        ('5-3 L 0.3', 'ranges are given from the first to the last residue'),
        ('0 L 0.3', 'residues are numbered from 1'),
        ('0-3 L 0.3', 'residues are numbered from 1'),
        ('1_0 L 0.3', "'1_0' is not a residue number"),
        ('1- L 0.3', "'1-' is not a residue number"),
        ('-3 L 0.3', "'-3' is not a residue number"),
        ('1-2-3 L 0.3', "'1-2-3' is not a residue number"),
        ('a L 0.3', "'a' is not a residue number"),
        ('7 Q 1', "'Q' is not a secondary structure code"),
        ('7 helix 1', "'helix' is not a secondary structure code"),
        ('7 ] 1', "']' is not a secondary structure code"),
        ('7 h 1', "'h' is not a secondary structure code"),
        ('7 H inf', "probability 'inf' is not a number from 0 up"),
        ('7 H nan', "probability 'nan' is not a number from 0 up"),
        ('7 H -1', "probability '-1' is not a number from 0 up"),
        ('7 H half', "probability 'half' is not a number from 0 up"),
        ('7 H', 'expected <RESIDUE or RANGE> <DSSP_REGEX> <PROBABILITY>'),
        ('7', 'expected <RESIDUE or RANGE> <DSSP_REGEX> <PROBABILITY>'),
        ('1-2   0.3', 'expected <RESIDUE or RANGE> <DSSP_REGEX> <PROBABILITY>'),
        ('7 H 1 2', 'expected <RESIDUE or RANGE> <DSSP_REGEX> <PROBABILITY>'),
        ('1 L 1|7 H', "`-cp` entry '7 H'"),
        ],
    )
def test_parse_custom_pattern_errors(pattern, message):
    """Test wrong patterns are refused naming the problem."""
    with pytest.raises(CSSSError) as err:
        parse_custom_pattern(pattern)
    assert message in str(err.value)


def test_main_new_file(tmp_path):
    """Test a new CSSS file is written and can be read."""
    output = tmp_path / 'csss.json'
    main(None, '10-11 H 0.8|10-11 L 0.2|2 - 1', str(output))
    assert json.loads(output.read_text()) == {
        '2': {' ': 1.0},
        '10': {'H': 0.8, 'L': 0.2},
        '11': {'H': 0.8, 'L': 0.2},
        }
    assert list(read_csss(output)) == ['2', '10', '11']


def test_main_prints(capsys):
    """Test the output is printed when no output file is given."""
    main(None, '1 H 1', None)
    assert json.loads(capsys.readouterr().out) == {'1': {'H': 1.0}}


def test_main_edit_file(tmp_path):
    """Test an existing CSSS file is edited."""
    existing = tmp_path / 'existing.json'
    existing.write_text(json.dumps({
        '1': {'H': 0.25, 'E': 0.25, ' ': 0.25, 'P': 0.25},
        '2': {'H': 0.1, 'E': 0.2, ' ': 0.3, 'P': 0.4},
        }))
    output = tmp_path / 'edited.json'
    main(str(existing), '1 H 0.7|1 - 0|3 X 1', str(output))
    assert json.loads(output.read_text()) == {
        '1': {'H': 0.7, 'E': 0.25, ' ': 0.0, 'P': 0.25},
        '2': {'H': 0.1, 'E': 0.2, ' ': 0.3, 'P': 0.4},
        '3': {'X': 1.0},
        }


@pytest.mark.parametrize(
    'existing,pattern,message',
    [
        ('{"1": {"H": Infinity}}', '2 H 1', 'probability inf is not a number'),
        ('{"1": {"C": 1}}', '2 H 1', "'C', which is not a secondary"),
        ('not json', '2 H 1', 'cannot be read as a CSSS .json file'),
        # the result would have a residue that cannot be sampled
        ('{"1": {"H": 1}}', '1 H 0', 'probabilities of residue 1 are all 0'),
        ],
    )
def test_main_edit_file_errors(tmp_path, existing, pattern, message):
    """Test no output is written when the result is not a CSSS file."""
    path = tmp_path / 'existing.json'
    path.write_text(existing)
    output = tmp_path / 'edited.json'
    with pytest.raises(CSSSError) as err:
        main(str(path), pattern, str(output))
    assert message in str(err.value)
    assert not output.exists()


def test_main_all_zero():
    """Test a residue with all probabilities 0 is refused."""
    with pytest.raises(CSSSError) as err:
        main(None, '3 H 0', None)
    assert 'probabilities of residue 3 are all 0' in str(err.value)


@pytest.mark.parametrize(
    'pattern,expected',
    [
        # without chains, as `parse_custom_pattern` under the key None
        ('7 E 1|8 H 0.2', {None: {7: {'E': 1.0}, 8: {'H': 0.2}}}),
        (
            'A:1-2 L 0.3|A:1-2 H 0.8|B:4 X 1.0',
            {
                'A': {1: {'L': 0.3, 'H': 0.8}, 2: {'L': 0.3, 'H': 0.8}},
                'B': {4: {'X': 1.0}},
                },
            ),
        # the same residues in two chains
        ('A:5 H 1|B:5 E 1', {'A': {5: {'H': 1.0}}, 'B': {5: {'E': 1.0}}}),
        # later entries overwrite, in their chain
        (
            'A:1-2 L 0.3|B:2 L 0.5|A:2 L 0.9',
            {'A': {1: {'L': 0.3}, 2: {'L': 0.9}}, 'B': {2: {'L': 0.5}}},
            ),
        (' PROA:7   -   1 |1:8 HG 2e-1 |', {'PROA': {7: {' ': 1.0}}, '1': {8: {'HG': 0.2}}}),  # noqa: E501
        ('', {}),
        ('|', {}),
        ],
    )
def test_parse_custom_pattern_of_chains(pattern, expected):
    """Test patterns with the chain before the residues are read."""
    assert parse_custom_pattern_of_chains(pattern) == expected


@pytest.mark.parametrize(
    'pattern,message',
    [
        ('A:1-3 H 1|4 L 1', "some entries have a chain ('A') and others do not"),  # noqa: E501
        ('4 L 1|A:1-3 H 1|B:2 H 1', "some entries have a chain ('A', 'B')"),
        (':1-3 H 1', "'' is not a chain ID"),
        ('A:B:1-3 H 1', "'B:1-3' is not a residue number"),
        ('A:1_3 H 1', "'1_3' is not a residue number"),
        ('A: H 1', "'' is not a residue number"),
        ('A:0 H 1', 'residues are numbered from 1'),
        ('A:3-1 H 1', 'ranges are given from the first to the last residue'),
        ('A:1 Q 1', "'Q' is not a secondary structure code"),
        ('A:1 H -1', "probability '-1' is not a number from 0 up"),
        ('A 1 H 1', 'expected <RESIDUE or RANGE> <DSSP_REGEX> <PROBABILITY>'),
        ('A: 1 H 1', 'expected <RESIDUE or RANGE> <DSSP_REGEX> <PROBABILITY>'),
        ],
    )
def test_parse_custom_pattern_of_chains_errors(pattern, message):
    """Test wrong patterns with chains are refused naming the problem."""
    with pytest.raises(CSSSError) as err:
        parse_custom_pattern_of_chains(pattern)
    assert message in str(err.value)


def test_parse_custom_pattern_refuses_chains():
    """Test the residues of one sequence cannot have chains."""
    with pytest.raises(CSSSError) as err:
        parse_custom_pattern('A:1-3 H 1')
    assert 'the entries have chains' in str(err.value)


def _files(tmp_path, **contents):
    """Write CSSS files, give their paths in the order given."""
    paths = []
    for name, content in contents.items():
        path = tmp_path / f'{name}.json'
        path.write_text(json.dumps(content))
        paths.append(str(path))
    return paths


FLAT_1 = {'1': {'H': 1.0}, '2': {'L': 0.5, 'E': 0.5}}
FLAT_2 = {'2': {'X': 1.0}, '9': {' ': 1.0}}


def test_join_csss_files(tmp_path):
    """Test files are read as they are: with or without chains."""
    one, two, chains = _files(
        tmp_path,
        one=FLAT_1,
        two={'9': {' ': 1.0}},
        chains={'B': FLAT_2, 'A': FLAT_1},
        )
    assert join_csss_files([]) == {}
    assert join_csss_files([one]) == {None: FLAT_1}
    assert join_csss_files([chains]) == {'B': FLAT_2, 'A': FLAT_1}
    # files without chains are one CSSS, if no residue is in two of them
    joined = dict(FLAT_1, **{'9': {' ': 1.0}})
    assert join_csss_files([one, two]) == {None: joined}


def test_join_csss_files_chains(tmp_path):
    """Test files without chains are given their chain."""
    one, two, chain_c, chain_a = _files(
        tmp_path,
        one=FLAT_1,
        two=FLAT_2,
        chain_c={'C': {'4': {'H': 1.0}}},
        chain_a={'A': {'30': {'E': 1.0}}},
        )
    assert join_csss_files([one, two], ['A', 'B']) == {'A': FLAT_1, 'B': FLAT_2}
    assert join_csss_files([one, two], ['B', 'A']) == {'B': FLAT_1, 'A': FLAT_2}
    # the chain IDs are of the files without chains, in their order
    assert join_csss_files([chain_c, one, two], ['A', 'B']) == {
        'C': {'4': {'H': 1.0}},
        'A': FLAT_1,
        'B': FLAT_2,
        }
    # files of a same chain with different residues
    assert join_csss_files([one, chain_a], ['A']) == {
        'A': dict(FLAT_1, **{'30': {'E': 1.0}}),
        }
    assert join_csss_files([chain_c, chain_a]) == {
        'C': {'4': {'H': 1.0}},
        'A': {'30': {'E': 1.0}},
        }


def test_join_csss_files_errors(tmp_path):
    """Test files that cannot be joined are refused."""
    one, two, chains, bad = _files(
        tmp_path,
        one=FLAT_1,
        two=FLAT_2,
        chains={'A': FLAT_1},
        bad={'1': {'C': 1}},
        )

    def message(*args):
        with pytest.raises(CSSSError) as err:
            join_csss_files(*args)
        return str(err.value)

    # a residue in two files, without and with chains
    assert f'Residue 2 is in {one} and in {two}' in message([one, two])
    assert f"Residue 1 of chain 'A' is in {chains} and in {one}" in message([chains, one], ['A'])  # noqa: E501
    assert 'cannot have the same residues' in message([one, one])
    # a chain ID for each file without chains
    assert '`--chain` has 1 chain ID(s) for 2 `-fc` file(s) without chains' in message([one, two], ['A'])  # noqa: E501
    assert '`--chain` has 2 chain ID(s) for 1 `-fc` file(s) without chains' in message([one, chains], ['A', 'B'])  # noqa: E501
    assert '`--chain` has 1 chain ID(s) for 0 `-fc` file(s)' in message([chains], ['B'])  # noqa: E501
    # some files with chains and others without
    assert f'The file(s) {one} have no chains and the other(s) have' in message([one, chains])  # noqa: E501
    assert "'A:B' is not a chain ID" in message([one], ['A:B'])
    assert "'C', which is not a secondary structure code" in message([bad])
    assert 'cannot be read as a CSSS .json file' in message([str(tmp_path / 'no.json')])  # noqa: E501


def test_main_chains_new_file(tmp_path):
    """Test a new CSSS file with chains is written, as `ldrs` reads it."""
    output = tmp_path / 'csss.json'
    main(None, 'B:10-11 H 0.8|B:10-11 L 0.2|A:2 - 1|B:3 X 1', str(output))
    assert json.loads(output.read_text()) == {
        'B': {
            '3': {'X': 1.0},
            '10': {'H': 0.8, 'L': 0.2},
            '11': {'H': 0.8, 'L': 0.2},
            },
        'A': {'2': {' ': 1.0}},
        }
    csss = read_csss_of_chains(output)
    assert list(csss) == ['B', 'A']
    assert list(csss['B']) == ['3', '10', '11']


def test_main_join_files(tmp_path):
    """Test files are joined without a pattern, and with one."""
    chain_a, chain_b = _files(tmp_path, a={'A': FLAT_1}, b={'B': FLAT_2})
    output = tmp_path / 'csss.json'
    main([chain_a, chain_b], None, str(output))
    assert json.loads(output.read_text()) == {'A': FLAT_1, 'B': FLAT_2}

    main([chain_b, chain_a], 'A:1 H 0.25|C:7 E 1|B:5 L 1', str(output))
    assert json.loads(output.read_text()) == {
        'B': {'2': {'X': 1.0}, '5': {'L': 1.0}, '9': {' ': 1.0}},
        'A': {'1': {'H': 0.25}, '2': {'L': 0.5, 'E': 0.5}},
        'C': {'7': {'E': 1.0}},
        }


def test_main_chain_of_files(tmp_path):
    """Test files without chains are written under their chain IDs."""
    one, two = _files(tmp_path, one=FLAT_1, two=FLAT_2)
    output = tmp_path / 'csss.json'
    main([one, two], None, str(output), chain=['A', 'B'])
    assert json.loads(output.read_text()) == {'A': FLAT_1, 'B': FLAT_2}

    # one file and one chain can be given as text
    main(one, 'B:3 H 1', str(output), chain='A')
    assert json.loads(output.read_text()) == {'A': FLAT_1, 'B': {'3': {'H': 1.0}}}  # noqa: E501


def test_main_file_alone(tmp_path):
    """Test a file given alone is checked and written."""
    path, = _files(tmp_path, one={'10': {'H': 1}, '2': {'L': 1}})
    output = tmp_path / 'csss.json'
    main(path, None, str(output))
    assert read_csss(output) == read_csss(path)
    assert list(json.loads(output.read_text())) == ['2', '10']


@pytest.mark.parametrize(
    'files,pattern,chain,message',
    [
        (None, None, None, 'Give the secondary structures of the residues with `-cp`'),  # noqa: E501
        (None, '', None, 'Give the secondary structures of the residues with `-cp`'),  # noqa: E501
        (None, '1 H 1', 'A', '`--chain` gives the chain IDs of the `-fc` files'),  # noqa: E501
        (None, None, 'A', 'Give the secondary structures of the residues with `-cp`'),  # noqa: E501
        (['flat'], 'A:1 H 1', None, 'The entries of `-cp` have chains and the `-fc` file(s) do not'),  # noqa: E501
        (['chains'], '1 H 1', None, "The entries of `-cp` have no chain and the CSSS has the chain(s) ('A', 'B')"),  # noqa: E501
        (['flat'], '1 H 1', 'A', "The entries of `-cp` have no chain and the CSSS has the chain(s) ('A')"),  # noqa: E501
        (['chains'], 'A:1 H 1', 'C', '`--chain` has 1 chain ID(s) for 0 `-fc` file(s)'),  # noqa: E501
        (['flat', 'chains'], None, None, 'have no chains and the other(s) have'),  # noqa: E501
        (['chains'], 'A:1 H 0', None, "The custom CSSS, chain 'A': the probabilities of residue 1 are all 0"),  # noqa: E501
        (['chains'], 'A B:1 H 1', None, 'expected <RESIDUE or RANGE> <DSSP_REGEX> <PROBABILITY>'),  # noqa: E501
        ],
    )
def test_main_chains_errors(tmp_path, files, pattern, chain, message):
    """Test no output is written when the chains are not clear."""
    _files(tmp_path, flat=FLAT_1, chains={'A': FLAT_1, 'B': FLAT_2})
    if files:
        files = [str(tmp_path / f'{name}.json') for name in files]
    output = tmp_path / 'out.json'
    with pytest.raises(CSSSError) as err:
        main(files, pattern, str(output), chain=chain)
    assert message in str(err.value)
    assert not output.exists()


def test_ap(tmp_path):
    """Test the command line takes several files and chain IDs."""
    cmd = vars(ap.parse_args(['-cp', '1 H 1']))
    assert cmd['custom_pattern'] == '1 H 1'
    assert cmd['file_csss'] is None
    assert cmd['chain'] is None
    assert cmd['output'] is None

    cmd = vars(ap.parse_args(['-fc', 'a.json', '-cp', '1 H 1', '-o', 'out.json']))  # noqa: E501
    assert cmd['file_csss'] == ['a.json']
    assert cmd['output'] == 'out.json'

    # the pattern is not needed to join files
    cmd = vars(ap.parse_args(['-fc', 'a.json', 'b.json', '-ch', 'A', 'B']))
    assert cmd['file_csss'] == ['a.json', 'b.json']
    assert cmd['chain'] == ['A', 'B']
    assert cmd['custom_pattern'] is None
    cmd = vars(ap.parse_args(['--file-csss', 'a.json', '--chain', 'A']))
    assert cmd['chain'] == ['A']
