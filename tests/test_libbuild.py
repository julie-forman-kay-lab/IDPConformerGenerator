# flake8: noqa: E122
"""Test cli_build."""
import re

import numpy as np
import pytest

from idpconfgen.libs.libbuild import (
    build_regex_substitutions,
    init_confmasks,
    prepare_slice_dict,
    reduce_dssp_codes,
    share_slices,
    )


def test_conf_masks():
    """Test confmask creation."""
    atom_labels = np.array([
        #0     1     2
        'H1', 'H2', 'H3',
        #3    4     5    6
        'N', 'CA', 'C', 'O',
        #7     8      9     10   11
        'CB', 'H', 'HB1', 'HB2', 'HB3',
        #12   13   14    15
        'N', 'CA', 'C', 'O',
        #16     17   18
        'H', 'HA2', 'HA3',
        #19
        'OXT',
        ])

    assert len(atom_labels) == 20

    confmask = init_confmasks(atom_labels)

    assert np.array_equal(confmask.bb3, [3, 4, 5, 12, 13, 14])
    assert np.array_equal(confmask.bb4, [3, 4, 5, 6, 12, 13, 14, 15])
    assert np.array_equal(confmask.NHs, [8, 16])
    assert np.array_equal(confmask.COs, [6])
    assert confmask.OXT1 == 15
    assert confmask.OXT2 == 19
    assert np.array_equal(confmask.non_Hs, [3, 4, 5, 6, 7, 12, 13, 14, 15, 19])
    assert np.array_equal(confmask.non_Hs_non_OXT, [3, 4, 5, 6, 7, 12, 13, 14, 15])  # noqa: E501
    assert np.array_equal(confmask.H2_N_CA_CB, [1, 3, 4, 7])


@pytest.mark.parametrize(
    'in1,options,expected',
    [
        ('ASD', {'S': 'SE'}, 'A[SE]D'),
        ('S', {'S': 'SE'}, '[SE]'),
        ('ASDS', {'S': 'SE'}, 'A[SE]D[SE]'),
        ('ASDSE', {'S': 'SE', 'E': 'DE'}, 'A[SE]D[SE][DE]'),
        ('ASD', {'D': 'DEWQ'}, 'AS[DEWQ]'),
        ('ASD', {'R': 'REWQ'}, 'ASD'),
        ('ASD', {}, 'ASD'),
        ]
    )
def test_add_regex_substitutions(in1, options, expected):
    """Test add regex substitutions."""
    result = build_regex_substitutions(in1, options)
    assert result == expected


@pytest.mark.skip(reason="need to update API")
@pytest.mark.parametrize(
    'primary,input_seq,mers_size,res_tolerance,expected',
    [
        (
            'AADDAADDAADD',
            'AD',
            (2,),
            None,
            {2: {"AD": [slice(1, 3), slice(5, 7), slice(9, 11)]}},
            ),
        ],
    )
def test_prepare_slice_dict(
        primary,
        input_seq,
        mers_size,
        res_tolerance,
        expected):
    """Test prepare slice dict."""
    result = prepare_slice_dict(primary, input_seq, mers_size, res_tolerance)
    assert result.keys() == expected.keys()
    assert result == expected


# a database made by hand, as given by `libs.libfilter.aligndb`
CSSS_PRIMARY = 'AGAGAG|AGAPAG'
CSSS_SECONDARY = 'HHHLLL|EEEEEL'


def test_prepare_slice_dict_csss():
    """Test slices are organized by the secondary structures."""
    result = prepare_slice_dict(
        CSSS_PRIMARY,
        'AG',
        csss=True,
        dssp_regexes=['E', 'H', 'HEL', 'L'],
        secondary=CSSS_SECONDARY,
        mers_size=(1, 2),
        )
    assert {k: dict(v) for k, v in result[1].items()} == {
        'A': {
            'H': [slice(0, 1), slice(2, 3)],
            'L': [slice(4, 5)],
            'E': [slice(7, 8), slice(9, 10), slice(11, 12)],
            'HEL': [
                slice(0, 1), slice(2, 3), slice(4, 5),
                slice(7, 8), slice(9, 10), slice(11, 12),
                ],
            },
        # A followed by P: the slices have the two residues
        'A_P': {'E': [slice(9, 11)], 'HEL': [slice(9, 11)]},
        'G': {
            'H': [slice(1, 2)],
            'L': [slice(3, 4), slice(5, 6), slice(12, 13)],
            'E': [slice(8, 9)],
            'HEL': [
                slice(1, 2), slice(3, 4), slice(5, 6),
                slice(8, 9), slice(12, 13),
                ],
            },
        }
    assert {k: dict(v) for k, v in result[2].items()} == {
        'AG': {
            'H': [slice(0, 2)],
            'L': [slice(4, 6)],
            'E': [slice(7, 9)],
            # with fragments of several secondary structures
            'HEL': [
                slice(0, 2), slice(2, 4), slice(4, 6),
                slice(7, 9), slice(11, 13),
                ],
            },
        }


@pytest.mark.parametrize(
    'dssp_regexes',
    [
        ['E', 'H', 'L'],
        ['H', 'HGETS BIPL'],
        [' ', 'G', 'H', 'TS BIP'],
        ['E'],
        ],
    )
def test_prepare_slice_dict_csss_as_regex(dssp_regexes):
    """Test each slice is in all the secondary structures it matches."""
    primary = 'AGAGAGPAGA|AGAPAGAGPA|GAGAPAGAGA'
    secondary = 'HHHGGG  TT|EEEEEL  SS|HH  TTPPPP'
    kwargs = {
        'dssp_regexes': dssp_regexes,
        'secondary': secondary,
        'mers_size': (1, 2, 3),
        }
    result = prepare_slice_dict(primary, 'AGAP', csss=True, **kwargs)

    # all the slices, organized by searching each secondary structure
    expected = {}
    for lmer, mers in prepare_slice_dict(primary, 'AGAP', **kwargs).items():
        expected[lmer] = {}
        for aa, slices in mers.items():
            expected[lmer][aa] = {}
            for ss in dssp_regexes:
                found = [
                    sd for sd in slices
                    if re.fullmatch(f'[{ss}]+', secondary[sd])
                    ]
                if found:
                    expected[lmer][aa][ss] = found

    assert sum(len(mers) for mers in expected.values()) > 5
    assert {
        lmer: {aa: dict(ss_dict) for aa, ss_dict in mers.items()}
        for lmer, mers in result.items()
        } == expected


def test_prepare_slice_dict_csss_single_residues():
    """
    Test single residues are added for all the secondary structures.

    When fragments of one residue are not asked, they are added to be
    used when the longer fragments are not found.
    """
    kwargs = {
        'dssp_regexes': ['E', 'H', 'L'],
        'secondary': CSSS_SECONDARY,
        'mers_size': (2,),
        }
    result = prepare_slice_dict(CSSS_PRIMARY, 'AG', csss=True, **kwargs)
    assert set(result) == {1, 2}
    assert set(result[1]) == {'A', 'A_P', 'G'}
    assert set(result[1]['A']) == {'E', 'H', 'L'}
    assert dict(result[1]['A_P']) == {'E': [slice(9, 11)]}


def test_prepare_slice_dict_single_residues_added():
    """
    Test single residues are added as the other sizes are searched.

    That is, with the same secondary structures and the same residue
    substitutions, and also for the residues followed by a proline.
    """
    kwargs = {'secondary': CSSS_SECONDARY, 'mers_size': (2,)}

    result = prepare_slice_dict(
        CSSS_PRIMARY,
        'AG',
        dssp_regexes=['L'],
        **kwargs,
        )
    assert set(result) == {1, 2}
    assert result[1] == {
        'A': [slice(4, 5)],
        'G': [slice(3, 4), slice(5, 6), slice(12, 13)],
        }

    result = prepare_slice_dict(
        CSSS_PRIMARY,
        'AG',
        dssp_regexes=['E'],
        **kwargs,
        )
    assert result[1] == {
        'A': [slice(7, 8), slice(9, 10), slice(11, 12)],
        'A_P': [slice(9, 11)],
        'G': [slice(8, 9)],
        }

    result = prepare_slice_dict(
        CSSS_PRIMARY,
        'AG',
        dssp_regexes=['E'],
        res_tolerance={'A': 'AG'},
        **kwargs,
        )
    assert result[1] == {
        '[AG]': [slice(7, 8), slice(8, 9), slice(9, 10), slice(11, 12)],
        '[AG]_P': [slice(9, 11)],
        'G': [slice(8, 9)],
        }
    assert result[2] == {'[AG]G': [slice(7, 9)]}


def test_prepare_slice_dict_csss_residue_tolerance():
    """Test residue substitutions give more fragments to each structure."""
    kwargs = {
        'csss': True,
        'dssp_regexes': ['E', 'H', 'L'],
        'secondary': CSSS_SECONDARY,
        'mers_size': (1, 2),
        }
    exact = prepare_slice_dict(CSSS_PRIMARY, 'AG', **kwargs)
    result = prepare_slice_dict(
        CSSS_PRIMARY,
        'AG',
        res_tolerance={'A': 'AG'},
        **kwargs,
        )
    assert set(result[1]) == {'[AG]', '[AG]_P', 'G'}
    assert dict(result[1]['[AG]']) == {
        'H': [slice(0, 1), slice(1, 2), slice(2, 3)],
        'L': [slice(3, 4), slice(4, 5), slice(5, 6), slice(12, 13)],
        'E': [slice(7, 8), slice(8, 9), slice(9, 10), slice(11, 12)],
        }
    for ss in 'EHL':
        assert len(result[1]['[AG]'][ss]) > len(exact[1]['A'][ss])
    assert dict(result[1]['[AG]_P']) == {'E': [slice(9, 11)]}
    assert dict(result[2]['[AG]G']) == {
        'H': [slice(0, 2)],
        'L': [slice(4, 6)],
        'E': [slice(7, 9)],
        }


def test_reduce_dssp_codes():
    """Test DSSP codes are written as L, H and E."""
    assert reduce_dssp_codes('HGIE|BTS P') == 'HHLE|LLLLL'
    assert reduce_dssp_codes('LLHH|EEL') == 'LLHH|EEL'
    assert reduce_dssp_codes('') == ''


def test_share_slices():
    """Test entries found before are reused, new ones kept."""
    cache = {}
    first = {1: {'A': [slice(0, 1)], 'D': [slice(2, 3)]}, 2: {'AD': [slice(1, 3)]}}  # noqa: E501
    second = {1: {'A': [slice(0, 1)], 'E': [slice(4, 5)]}, 2: {'AD': [slice(1, 3)]}}  # noqa: E501
    assert share_slices(first, cache) is first
    share_slices(second, cache)
    assert second[1]['A'] is first[1]['A']
    assert second[2]['AD'] is first[2]['AD']
    assert second[1]['E'] == [slice(4, 5)]
    assert set(cache) == {(1, 'A'), (1, 'D'), (1, 'E'), (2, 'AD')}
