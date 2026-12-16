"""Test custom secondary structure sampling (CSSS) functions."""
import json
import logging
from collections import defaultdict

import pytest

from idpconfgen.core.definitions import dssp_trans
from idpconfgen.core.exceptions import CSSSError
from idpconfgen.libs import libcsss
from idpconfgen.libs.libcsss import (
    as_list,
    assign_csss_to_chains,
    check_csss,
    check_csss_of_chains,
    csss_all_codes,
    fit_csss_to_sequence,
    get_csss_keys,
    get_dssp_codes,
    is_chain_id,
    is_csss_code,
    match_csss_to_database,
    normalize_csss,
    prepare_csss_of_regions,
    read_csss,
    read_csss_of_chains,
    remove_csss_without_fragments,
    select_csss,
    )


# the codes of the two kinds of databases
REDUCED = set('LHE')
FULL = set('HGIEBTSP ')


@pytest.mark.parametrize(
    'code,expected',
    [
        ('H', True),
        ('L', True),
        (' ', True),
        ('P', True),
        ('X', True),
        ('HG', True),
        ('TS BIP', True),
        ('', False),
        ('C', False),
        ('h', False),
        ('HH', False),
        ('XH', False),
        ('helix', False),
        (']', False),
        ('^H', False),
        ('H-L', False),
        (None, False),
        (1, False),
        ],
    )
def test_is_csss_code(code, expected):
    """Test valid secondary structure keys."""
    assert is_csss_code(code) is expected


@pytest.mark.parametrize(
    'residues,expected',
    [
        ([1], '1'),
        ([3, 1, 2], '1-3'),
        (['1', '2', '3', '7', '9', '10'], '1-3, 7, 9-10'),
        ([5, 5, 6], '5-6'),
        ],
    )
def test_text_residues(residues, expected):
    """Test residues are written as ranges."""
    assert libcsss._text_residues(residues) == expected


def test_check_csss():
    """Test residues are sorted, written as strings and values as floats."""
    csss = {'10': {'H': 1}, 2: {'L': 0.5, ' ': 2}, '03': {'X': 1.0}}
    result = check_csss(csss)
    assert result == {
        '2': {'L': 0.5, ' ': 2.0},
        '3': {'X': 1.0},
        '10': {'H': 1.0},
        }
    assert list(result) == ['2', '3', '10']
    assert all(
        type(prob) is float
        for probs in result.values()
        for prob in probs.values()
        )
    # the input is not changed
    assert csss == {'10': {'H': 1}, 2: {'L': 0.5, ' ': 2}, '03': {'X': 1.0}}


@pytest.mark.parametrize(
    'csss,message',
    [
        ({}, 'expected residue numbers'),
        ([], 'expected residue numbers'),
        ('5', 'expected residue numbers'),
        ({'1_0': {'H': 1}}, "'1_0' is not a residue number"),
        ({'0': {'H': 1}}, "'0' is not a residue number"),
        ({'-1': {'H': 1}}, "'-1' is not a residue number"),
        ({'1.5': {'H': 1}}, "'1.5' is not a residue number"),
        ({' 5': {'H': 1}}, "' 5' is not a residue number"),
        ({'+5': {'H': 1}}, "'+5' is not a residue number"),
        ({'five': {'H': 1}}, "'five' is not a residue number"),
        ({0: {'H': 1}}, '0 is not a residue number'),
        ({1.0: {'H': 1}}, '1.0 is not a residue number'),
        ({True: {'H': 1}}, 'True is not a residue number'),
        ({'5': {'H': 1}, '05': {'L': 1}}, "given twice, as '5' and as '05'"),
        ({5: {'H': 1}, '5': {'L': 1}}, "given twice, as 5 and as '5'"),
        ({'5': {}}, 'residue 5 needs secondary structure codes'),
        ({'5': ['H', 1]}, 'residue 5 needs secondary structure codes'),
        ({'5': 0.5}, 'residue 5 needs secondary structure codes'),
        ({'5': {'C': 1}}, "'C', which is not a secondary structure code"),
        ({'5': {'helix': 1}}, "'helix', which is not"),
        ({'5': {']': 1}}, "']', which is not"),
        ({'5': {'HH': 1}}, "'HH', which is not"),
        ({'5': {'h': 1}}, "'h', which is not"),
        ({'5': {'H': float('inf')}}, 'probability inf is not a number'),
        ({'5': {'H': float('nan')}}, 'probability nan is not a number'),
        ({'5': {'H': -0.1, 'L': 1}}, 'probability -0.1 is not a number'),
        ({'5': {'H': '0.5'}}, "probability '0.5' is not a number"),
        ({'5': {'H': True}}, 'probability True is not a number'),
        ({'5': {'H': None}}, 'probability None is not a number'),
        ({'5': {'H': 0, 'L': 0.0}}, 'probabilities of residue 5 are all 0'),
        ],
    )
def test_check_csss_errors(csss, message):
    """Test wrong CSSS dictionaries are refused naming the problem."""
    with pytest.raises(CSSSError) as err:
        check_csss(csss, source='myfile.json')
    assert message in str(err.value)
    assert str(err.value).startswith('myfile.json: ')


def test_read_csss(tmp_path):
    """Test reading a CSSS file."""
    path = tmp_path / 'csss.json'
    path.write_text(json.dumps({'2': {'H': 1, ' ': 3}, '1': {'X': 1}}))
    assert read_csss(path) == {'1': {'X': 1.0}, '2': {'H': 1.0, ' ': 3.0}}


@pytest.mark.parametrize(
    'text,message',
    [
        ('residue 5 helix', 'cannot be read as a CSSS .json file'),
        ('', 'cannot be read as a CSSS .json file'),
        ('{"5": {"H": 1}, "5": {"L": 1}}', "'5' is given twice"),
        ('{"5": {"H": 1, "H": 2}}', "'H' is given twice"),
        ('{"5": {"H": Infinity}}', 'probability inf is not a number'),
        ('{"5": {"H": NaN}}', 'probability nan is not a number'),
        ('{"5": {"C": 1}}', "'C', which is not a secondary structure code"),
        ('[1, 2]', 'expected residue numbers'),
        ],
    )
def test_read_csss_errors(tmp_path, text, message):
    """Test wrong CSSS files are refused naming the file and the problem."""
    path = tmp_path / 'csss.json'
    path.write_text(text)
    with pytest.raises(CSSSError) as err:
        read_csss(path)
    assert message in str(err.value)
    assert str(path) in str(err.value)


def test_read_csss_missing_file(tmp_path):
    """Test a missing CSSS file is reported as such."""
    with pytest.raises(CSSSError) as err:
        read_csss(tmp_path / 'nothing.json')
    assert 'cannot be read as a CSSS .json file' in str(err.value)


def test_normalize_csss():
    """Test probabilities of each residue sum to 1."""
    csss = {'1': {'H': 1.0, 'E': 2.0, 'L': 2.0}, '2': {'X': 5.0}}
    result = normalize_csss(csss)
    assert result['1'] == pytest.approx({'H': 0.2, 'E': 0.4, 'L': 0.4})
    assert result['2'] == {'X': 1.0}
    # the input is not changed
    assert csss['1']['H'] == 1.0


def test_get_csss_keys():
    """Test the different keys are given sorted."""
    csss = {'1': {'H': 1.0, ' ': 2.0}, '2': {'X': 5.0, 'H': 1.0}}
    assert get_csss_keys(csss) == [' ', 'H', 'X']


def test_fit_csss_to_sequence():
    """Test residues that are not given sample any secondary structure."""
    csss = {'2': {'H': 1.0}, '4': {'L': 0.5, 'E': 0.5}}
    result = fit_csss_to_sequence(csss, 5)
    assert result == {
        '1': {'X': 1.0},
        '2': {'H': 1.0},
        '3': {'X': 1.0},
        '4': {'L': 0.5, 'E': 0.5},
        '5': {'X': 1.0},
        }
    assert list(result) == ['1', '2', '3', '4', '5']
    # the input is not changed, nor shared
    result['2']['H'] = 0.0
    assert csss == {'2': {'H': 1.0}, '4': {'L': 0.5, 'E': 0.5}}


def test_fit_csss_to_sequence_all_given():
    """Test a file covering all the sequence stays as it is."""
    csss = {'1': {'H': 1.0}, '2': {'L': 1.0}}
    assert fit_csss_to_sequence(csss, 2) == csss


def test_fit_csss_to_sequence_beyond(caplog):
    """Test residues after the end of the sequence are ignored and warned."""
    csss = {'2': {'H': 1.0}, '6': {'H': 1.0}, '7': {'H': 1.0}, '9': {'H': 1.0}}
    with caplog.at_level(logging.WARNING, logger='idpconfgen'):
        result = fit_csss_to_sequence(csss, 5)
    assert result == {
        '1': {'X': 1.0},
        '2': {'H': 1.0},
        '3': {'X': 1.0},
        '4': {'X': 1.0},
        '5': {'X': 1.0},
        }
    warnings = [r for r in caplog.records if r.levelno == logging.WARNING]
    assert len(warnings) == 1
    assert 'residue(s) 6-7, 9' in warnings[0].getMessage()
    assert 'the sequence has 5 residues' in warnings[0].getMessage()


def test_fit_csss_to_sequence_no_warning(caplog):
    """Test there is no warning if the residues are in the sequence."""
    with caplog.at_level(logging.WARNING, logger='idpconfgen'):
        fit_csss_to_sequence({'2': {'H': 1.0}, '5': {'H': 1.0}}, 5)
    assert not [r for r in caplog.records if r.levelno >= logging.WARNING]


def test_get_dssp_codes():
    """Test the codes of the database, without the spacers."""
    assert get_dssp_codes('LLHH|EEL|L') == set('LHE')
    assert get_dssp_codes('  TT|GGGPP') == set(' TGP')


def test_match_database_reduced():
    """Test DSSP codes are reduced for a database with L, H and E."""
    csss = {
        '1': {'H': 0.2, 'G': 0.1, 'I': 0.1, 'E': 0.1, ' ': 0.2, 'T': 0.1, 'S': 0.1, 'B': 0.1},  # noqa: E501
        '2': {'H': 0.1, 'E': 0.2, ' ': 0.3, 'P': 0.4},
        '3': {'L': 0.5, 'H': 0.25, 'E': 0.25},
        '4': {'X': 1.0},
        '5': {'HG': 0.5, 'TS': 0.5},
        }
    result = match_csss_to_database(csss, REDUCED)
    assert result['1'] == pytest.approx({'H': 0.3, 'L': 0.6, 'E': 0.1})
    assert result['2'] == pytest.approx({'H': 0.1, 'E': 0.2, 'L': 0.7})
    assert result['3'] == {'L': 0.5, 'H': 0.25, 'E': 0.25}
    assert result['4'] == {csss_all_codes: 1.0}
    assert result['5'] == {'H': 0.5, 'L': 0.5}
    # the keys follow the order they first appear for the residue
    assert list(result['1']) == ['H', 'L', 'E']


def test_match_database_full():
    """Test each DSSP code is kept for a database with the DSSP codes."""
    csss = {
        '1': {'H': 0.2, 'G': 0.1, 'I': 0.1, 'E': 0.1, ' ': 0.2, 'T': 0.1, 'S': 0.1, 'B': 0.1},  # noqa: E501
        '2': {'G': 0.1, 'E': 0.2, ' ': 0.3, 'P': 0.4},
        '3': {'X': 1.0},
        '4': {'GH': 0.5, 'HG': 0.5},
        }
    result = match_csss_to_database(csss, FULL)
    assert result['1'] == csss['1']
    assert result['2'] == csss['2']
    assert result['3'] == {csss_all_codes: 1.0}
    # same codes in another order are the same key
    assert result['4'] == {'HG': 1.0}


def test_match_database_full_groups():
    """Test L, H and E are the reduced codes for a database of DSSP codes."""
    # as defined in core.definitions.dssp_ss_keys
    csss = {'1': {'L': 0.6, 'H': 0.3, 'E': 0.1}}
    result = match_csss_to_database(csss, FULL)
    assert result == {'1': {'TS BIP': 0.6, 'HG': 0.3, 'E': 0.1}}

    # only with the codes the database has
    result = match_csss_to_database(csss, set('HE TS'))
    assert result == {'1': {'TS ': 0.6, 'H': 0.3, 'E': 0.1}}

    # also within a key of several codes
    result = match_csss_to_database({'1': {'HE': 1.0}}, FULL)
    assert result == {'1': {'HGE': 1.0}}


def test_match_database_full_groups_same_as_reduced():
    """Test a file of reduced codes samples the same in both databases."""
    csss = {'1': {'L': 0.6, 'H': 0.3, 'E': 0.1}, '2': {'H': 1.0}}
    full = match_csss_to_database(csss, FULL)
    reduced = match_csss_to_database(csss, REDUCED)
    for resid in csss:
        assert list(full[resid].values()) == list(reduced[resid].values())
        for key_full, key_reduced in zip(full[resid], reduced[resid]):
            assert set(key_full.translate(dssp_trans)) == {key_reduced}


@pytest.mark.parametrize(
    'probs,expected',
    [
        # H and G are given: each samples its own code
        ({'H': 0.7, 'G': 0.3}, {'H': 0.7, 'G': 0.3}),
        # also when the other code has probability 0
        ({'H': 1.0, 'G': 0.0}, {'H': 1.0}),
        ({'H': 0.0, 'G': 1.0}, {'G': 1.0}),
        # also when the other code is in a key with several codes
        ({'H': 0.5, 'GI': 0.5}, {'H': 0.5, 'GI': 0.5}),
        # the loops but the codes given by themselves
        ({'L': 0.6, 'P': 0.4}, {'TS BI': 0.6, 'P': 0.4}),
        ({'L': 0.5, 'P': 0.3, ' ': 0.2}, {'TSBI': 0.5, 'P': 0.3, ' ': 0.2}),
        ({'L': 0.5, 'TS': 0.5}, {' BIP': 0.5, 'TS': 0.5}),
        # the groups do not depend on each other
        ({'L': 0.5, 'H': 0.3, 'G': 0.2}, {'TS BIP': 0.5, 'H': 0.3, 'G': 0.2}),
        ({'H': 0.5, 'P': 0.5}, {'HG': 0.5, 'P': 0.5}),
        # as delta2D with `csssconv --full`: the coil is the loops but P
        (
            {'H': 0.1, 'E': 0.2, 'L': 0.3, 'P': 0.4},
            {'HG': 0.1, 'E': 0.2, 'TS BI': 0.3, 'P': 0.4},
            ),
        (
            {'H': 0.1, 'E': 0.2, ' ': 0.3, 'P': 0.4},
            {'HG': 0.1, 'E': 0.2, ' ': 0.3, 'P': 0.4},
            ),
        # all the loop codes are given by themselves: L is all the loops
        (
            {'L': 0.5, 'TS BIP': 0.25, 'H': 0.25},
            {'TS BIP': 0.75, 'HG': 0.25},
            ),
        ],
    )
def test_match_database_full_groups_but_given(probs, expected):
    """Test the codes a residue gives are left out of the reduced codes."""
    result = match_csss_to_database({'1': probs}, FULL)
    assert result == {'1': expected}


def test_match_database_removes_zeros():
    """Test codes with probability 0 are removed, even if absent."""
    csss = {'1': {'H': 0.0, 'G': 0.0, ' ': 1.0, 'P': 0.0}}
    assert match_csss_to_database(csss, FULL) == {'1': {' ': 1.0}}
    # P is not in this database, but it is not asked for
    assert match_csss_to_database(csss, set('HE TS')) == {'1': {' ': 1.0}}
    assert match_csss_to_database(csss, REDUCED) == {'1': {'L': 1.0}}


def test_match_database_partial_key():
    """Test a key keeps the codes the database has."""
    csss = {'1': {'GI': 1.0}}
    assert match_csss_to_database(csss, set('HGE TS')) == {'1': {'G': 1.0}}


@pytest.mark.parametrize(
    'csss,db_codes,message',
    [
        (
            {'5': {'P': 0.3, ' ': 0.7}, '6': {'P': 1.0}, '9': {'P': 0.1, 'H': 0.9}},  # noqa: E501
            set('HGIEBTS '),
            "'P' at residue(s) 5-6, 9",
            ),
        (
            {'5': {'E': 0.3, 'L': 0.7}},
            set('HL'),
            "'E' at residue(s) 5",
            ),
        (
            {'5': {'T': 0.3, 'L': 0.7}},
            set('HE'),
            "'T' at residue(s) 5; 'L' at residue(s) 5",
            ),
        (
            {'5': {'L': 1.0}},
            set('HGE'),
            "'L' at residue(s) 5",
            ),
        ],
    )
def test_match_database_absent(csss, db_codes, message):
    """Test codes the database does not have are refused."""
    with pytest.raises(CSSSError) as err:
        match_csss_to_database(csss, db_codes)
    assert message in str(err.value)
    assert 'the database does not have' in str(err.value)


def _slice_dict(entries):
    """Make the single-residue level of a CSSS slice dictionary."""
    level = {}
    for template, codes in entries.items():
        level[template] = defaultdict(list)
        for code in codes:
            level[template][code].append(slice(0, 1))
    return {1: level, 2: {}}


def test_remove_without_fragments():
    """Test secondary structures without fragments are removed."""
    slice_dict = _slice_dict({
        'A': ['H', 'E', 'L'],
        'G': ['L'],
        'S_P': ['L', 'H'],
        'S': ['L', 'H', 'E'],
        'P': ['L'],
        })
    csss = {
        '1': {'H': 0.5, 'E': 0.25, 'L': 0.25},  # A: all found
        '2': {'H': 0.5, 'E': 0.25, 'L': 0.25},  # G: only L
        '3': {'H': 0.2, 'E': 0.6, 'L': 0.2},  # S before P: no E
        '4': {'L': 1.0},  # P
        '5': {'H': 0.2, 'E': 0.6, 'L': 0.2},  # S at the end: all found
        }
    result = remove_csss_without_fragments(csss, 'AGSPS', slice_dict)
    assert result['1'] == {'H': 0.5, 'E': 0.25, 'L': 0.25}
    assert result['2'] == {'L': 1.0}
    assert result['3'] == pytest.approx({'H': 0.5, 'L': 0.5})
    assert result['4'] == {'L': 1.0}
    assert result['5'] == pytest.approx({'H': 0.2, 'E': 0.6, 'L': 0.2})
    # the input is not changed
    assert csss['2'] == {'H': 0.5, 'E': 0.25, 'L': 0.25}


def test_remove_without_fragments_tolerance():
    """Test residue substitutions are considered."""
    slice_dict = _slice_dict({'[AG]': ['H'], '[AG]_P': ['L'], 'P': ['L']})
    csss = {'1': {'H': 1.0}, '2': {'L': 0.5, 'H': 0.5}, '3': {'L': 1.0}}
    result = remove_csss_without_fragments(
        csss,
        'AAP',
        slice_dict,
        residue_tolerance={'A': 'AG'},
        )
    assert result == {'1': {'H': 1.0}, '2': {'L': 1.0}, '3': {'L': 1.0}}


@pytest.mark.parametrize(
    'seq,message',
    [
        ('AG', 'The database has no G with the secondary structure(s)'),
        ('AW', 'The database has no W with the secondary structure(s)'),
        ],
    )
def test_remove_without_fragments_nothing_left(seq, message):
    """Test a residue left without secondary structures is refused."""
    slice_dict = _slice_dict({'A': ['H', 'E'], 'G': ['L']})
    csss = {'1': {'H': 1.0}, '2': {'H': 0.5, 'E': 0.5}}
    with pytest.raises(CSSSError) as err:
        remove_csss_without_fragments(csss, seq, slice_dict)
    assert message in str(err.value)
    assert 'residue 2' in str(err.value)


def test_remove_without_fragments_first_residue():
    """Test residues are reported with the numbers of the full sequence."""
    slice_dict = _slice_dict({'A': ['H', 'E'], 'G': ['L']})
    csss = {'1': {'H': 1.0}, '2': {'H': 0.5, 'E': 0.5}}
    with pytest.raises(CSSSError) as err:
        remove_csss_without_fragments(csss, 'AG', slice_dict, first_residue=149)
    assert 'residue 150' in str(err.value)


def test_remove_without_fragments_before_proline():
    """Test the message tells the residue is followed by a proline."""
    slice_dict = _slice_dict({'A': ['H'], 'P': ['L']})
    csss = {'1': {'H': 1.0}, '2': {'L': 1.0}}
    with pytest.raises(CSSSError) as err:
        remove_csss_without_fragments(csss, 'AP', slice_dict)
    assert 'no A followed by P' in str(err.value)


def _write(tmp_path, content):
    path = tmp_path / 'csss.json'
    path.write_text(json.dumps(content))
    return path


def test_read_csss_of_chains_without_chains(tmp_path):
    """Test a file as for `build`: the residues are of any chain."""
    path = _write(tmp_path, {'2': {'H': 1, ' ': 3}, '1': {'X': 1}})
    assert read_csss_of_chains(path) == {None: read_csss(path)}


def test_read_csss_of_chains(tmp_path):
    """Test a file with the residues of each chain."""
    path = _write(tmp_path, {
        'A': {'12': {'H': 1}, '3': {'L': 0.5, 'E': 0.5}},
        'B': {'7': {'X': 2}},
        # chains can be named with numbers
        '1': {'5': {'H': 1}},
        })
    assert read_csss_of_chains(path) == {
        'A': {'3': {'L': 0.5, 'E': 0.5}, '12': {'H': 1.0}},
        'B': {'7': {'X': 2.0}},
        '1': {'5': {'H': 1.0}},
        }


@pytest.mark.parametrize(
    'content,message',
    [
        ({'A': {'5': {'Q': 1}}}, "chain 'A': residue 5 has 'Q'"),
        ({'A': {'5': {'H': 1}}, 'B': {'x': {'H': 1}}}, "chain 'B': 'x' is not a residue number"),  # noqa: E501
        ({'A': {'5': {'H': -1}}}, "chain 'A': residue 5, code 'H'"),
        ({'A': {'5': {'H': 1}}, 'B': {}}, "chain 'B': expected residue numbers"),  # noqa: E501
        # chains and residues together
        ({'A': {'5': {'H': 1}}, '7': {'H': 1}}, "'A' is not a residue number"),
        ({'A': {}}, "'A' is not a residue number"),
        ({'5': {}}, 'residue 5 needs secondary structure codes'),
        ({}, 'expected residue numbers'),
        ([{'5': {'H': 1}}], 'expected residue numbers'),
        ],
    )
def test_read_csss_of_chains_errors(tmp_path, content, message):
    """Test wrong files are refused, telling the chain."""
    path = _write(tmp_path, content)
    with pytest.raises(CSSSError) as err:
        read_csss_of_chains(path)
    assert message in str(err.value)


def test_read_csss_of_chains_not_a_file(tmp_path):
    """Test files that cannot be read are refused."""
    with pytest.raises(CSSSError) as err:
        read_csss_of_chains(tmp_path / 'nothing.json')
    assert 'cannot be read as a CSSS .json file' in str(err.value)


def test_assign_csss_without_chains():
    """Test a file without chains is of all the chains of one sequence."""
    csss = {'3': {'H': 1.0}}
    sequences = {'A': 'MAAGS', 'B': 'MAAGS'}
    assert assign_csss_to_chains({None: csss}, sequences) == {
        'A': csss,
        'B': csss,
        }
    assert assign_csss_to_chains({None: csss}, {'F': 'MAAGS'}) == {'F': csss}


def test_assign_csss_without_chains_different_sequences():
    """Test a file without chains is refused for different sequences."""
    with pytest.raises(CSSSError) as err:
        assign_csss_to_chains(
            {None: {'3': {'H': 1.0}}},
            {'A': 'MAAGS', 'B': 'MAAGSS'},
            )
    assert "the chains ('A', 'B') have different sequences" in str(err.value)
    assert '{"A": {...}, "B": {...}}' in str(err.value)


def test_assign_csss_to_chains(caplog):
    """Test each chain takes its CSSS, and the others have none."""
    csss_a, csss_b = {'3': {'H': 1.0}}, {'8': {'E': 1.0}}
    sequences = {'A': 'MAAGS', 'B': 'MAAGSSSSS', 'C': 'MAAGS'}
    with caplog.at_level(logging.INFO, logger='idpconfgen'):
        result = assign_csss_to_chains({'B': csss_b, 'A': csss_a}, sequences)
    assert result == {'A': csss_a, 'B': csss_b}
    assert "The chain(s) ('C') are not in the CSSS file" in caplog.text
    assert 'WARNING' not in caplog.text


def test_assign_csss_chain_not_in_template():
    """Test chains the template does not have are refused."""
    with pytest.raises(CSSSError) as err:
        assign_csss_to_chains(
            {'a': {'3': {'H': 1.0}}},
            {'A': 'MAAGS'},
            template_chains=['B', 'A'],
            )
    assert "has the chain(s) ('a')" in str(err.value)
    assert "the template has the chain(s) ('A', 'B')" in str(err.value)


def test_assign_csss_chain_not_built(caplog):
    """Test chains of the template that are not built are ignored."""
    with caplog.at_level(logging.INFO, logger='idpconfgen'):
        result = assign_csss_to_chains(
            {'B': {'3': {'H': 1.0}}, 'A': {'4': {'E': 1.0}}},
            {'A': 'MAAGS'},
            template_chains=['A', 'B'],
            )
    assert result == {'A': {'4': {'E': 1.0}}}
    warnings = [r for r in caplog.records if r.levelno == logging.WARNING]
    assert len(warnings) == 1
    assert "no IDRs are built for the chain(s) ('B')" in warnings[0].getMessage()  # noqa: E501


def test_select_csss():
    """Test residues are selected and numbered from 1."""
    csss = {'9': {'H': 1.0}, '11': {'L': 0.5, 'E': 0.5}, '12': {'H': 1.0}}
    result = select_csss(csss, 9, 11)
    assert result == {
        '1': {'H': 1.0},
        '2': {'X': 1.0},
        '3': {'L': 0.5, 'E': 0.5},
        }
    assert list(result) == ['1', '2', '3']
    # the input is not changed, nor shared
    result['1']['H'] = 0.0
    assert csss['9'] == {'H': 1.0}
    assert select_csss(csss, 1, 1) == {'1': {'X': 1.0}}


def test_prepare_csss_of_regions(caplog):
    """Test the residues of the regions built, with the database codes."""
    csss = {
        '3': {'H': 1.0},
        '4': {'G': 0.5, ' ': 0.5},
        # not in a region
        '7': {'E': 1.0},
        '12': {'L': 0.25, 'E': 0.75},
        # after the end of the sequence
        '31': {'H': 1.0},
        }
    with caplog.at_level(logging.INFO, logger='idpconfgen'):
        result = prepare_csss_of_regions(csss, [(1, 4), (10, 13)], 30, REDUCED)
    any_ss = {csss_all_codes: 1.0}
    assert result == [
        {'1': any_ss, '2': any_ss, '3': {'H': 1.0}, '4': {'H': 0.5, 'L': 0.5}},
        {'1': any_ss, '2': any_ss, '3': {'L': 0.25, 'E': 0.75}, '4': any_ss},
        ]
    assert 'Using the CSSS file for residue(s) 3-4, 12.' in caplog.text
    assert 'Residue(s) 1-2, 10-11, 13 are not in the CSSS file' in caplog.text
    assert 'Residue(s) 7 of the CSSS file are not built' in caplog.text
    warnings = [r for r in caplog.records if r.levelno == logging.WARNING]
    assert len(warnings) == 1
    assert 'residue(s) 31, but the sequence has 30' in warnings[0].getMessage()

    # with the DSSP codes of the database
    result = prepare_csss_of_regions(csss, [(3, 4)], 30, FULL)
    assert result == [{'1': {'HG': 1.0}, '2': {'G': 0.5, ' ': 0.5}}]


def test_prepare_csss_of_regions_no_csss():
    """Test a sequence without CSSS samples any secondary structure."""
    result = prepare_csss_of_regions(None, [(5, 6)], 30, REDUCED)
    assert result == [{'1': {csss_all_codes: 1.0}, '2': {csss_all_codes: 1.0}}]


def test_prepare_csss_of_regions_overlap():
    """Test regions can have the same residues."""
    csss = {'5': {'H': 1.0}}
    result = prepare_csss_of_regions(csss, [(4, 6), (5, 7)], 30, REDUCED)
    assert result[0]['2'] == {'H': 1.0}
    assert result[1]['1'] == {'H': 1.0}


def test_prepare_csss_of_regions_absent_code():
    """Test codes the database lacks are refused only if they are built."""
    csss = {'5': {'P': 1.0}, '12': {'P': 0.5, 'H': 0.5}, '13': {'P': 1.0}}
    db_codes = set('HGIEBTS ')
    with pytest.raises(CSSSError) as err:
        prepare_csss_of_regions(csss, [(1, 5), (10, 13)], 30, db_codes)
    # with the residue numbers of the whole sequence
    assert "'P' at residue(s) 5, 12-13" in str(err.value)

    # residue 5 is not built
    result = prepare_csss_of_regions(csss, [(1, 4)], 30, db_codes)
    assert result == [{str(i): {csss_all_codes: 1.0} for i in range(1, 5)}]


def test_read_csss_with_chains(tmp_path):
    """Test `read_csss`, for one sequence, tells of a file with chains."""
    path = _write(tmp_path, {'A': {'5': {'H': 1}}, 'B': {'7': {'L': 1}}})
    with pytest.raises(CSSSError) as err:
        read_csss(path)
    assert "has the residues of the chain(s) ('A', 'B')" in str(err.value)
    assert 'CSSS files with chains are for `idpconfgen ldrs`' in str(err.value)


def test_as_list(tmp_path):
    """Test one item, several or none are given as a list."""
    assert as_list(None) == []
    assert as_list('csss.json') == ['csss.json']
    assert as_list(tmp_path) == [tmp_path]
    assert as_list(['A', 'B']) == ['A', 'B']
    assert as_list(('A',)) == ['A']
    assert as_list([]) == []


@pytest.mark.parametrize(
    'chain,expected',
    [
        ('A', True),
        ('PROA', True),
        ('1', True),
        ('chain_7', True),
        ('', False),
        ('A B', False),
        (' A', False),
        ('A:B', False),
        ('A|B', False),
        ('A\tB', False),
        (None, False),
        (1, False),
        ],
    )
def test_is_chain_id(chain, expected):
    """Test what can name a chain."""
    assert is_chain_id(chain) is expected


def test_check_csss_of_chains():
    """Test the CSSS is given as a file has it, with or without chains."""
    csss = {'10': {'H': 1}, 2: {'L': 0.5, ' ': 2}}
    checked = {'2': {'L': 0.5, ' ': 2.0}, '10': {'H': 1.0}}
    assert check_csss_of_chains({None: csss}) == checked

    result = check_csss_of_chains({'B': csss, 'A': {7: {'X': 1}}})
    assert result == {'B': checked, 'A': {'7': {'X': 1.0}}}
    # the chains keep their order
    assert list(result) == ['B', 'A']


@pytest.mark.parametrize(
    'csss_of_chains,message',
    [
        (
            {None: {'1': {'H': 1}}, 'A': {'1': {'H': 1}}},
            "some residues are of the chain(s) ('A') and others have no chain",
            ),
        ({'A B': {'1': {'H': 1}}}, "'A B' is not a chain ID"),
        ({'': {'1': {'H': 1}}}, "'' is not a chain ID"),
        ({'A': {'1': {'Q': 1}}}, "here, chain 'A': residue 1 has 'Q'"),
        ({'A': {'1': {'H': 1}}, 'B': {}}, "here, chain 'B': expected residue numbers"),  # noqa: E501
        ({None: {'1': {'H': 0}}}, 'here: the probabilities of residue 1 are all 0'),  # noqa: E501
        ({}, 'here: expected residue numbers'),
        ({None: {}}, 'here: expected residue numbers'),
        ],
    )
def test_check_csss_of_chains_errors(csss_of_chains, message):
    """Test what cannot be written to a CSSS file is refused."""
    with pytest.raises(CSSSError) as err:
        check_csss_of_chains(csss_of_chains, source='here')
    assert message in str(err.value)
