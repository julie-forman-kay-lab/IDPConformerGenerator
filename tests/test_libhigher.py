"""Test lib higher routines."""
from collections import defaultdict

import numpy as np
import pytest

from idpconfgen.libs.libhigherlevel import (
    bgeo_reduce,
    convert_bond_geo_lib,
    extract_secondary_structure,
    get_separate_torsions,
    read_trimer_torsion_planar_angles,
    validate_backbone_labels_for_torsion,
    )
from idpconfgen.libs.libio import read_dictionary_from_disk

from . import tcommons


def test_bgeo_database():
    """Test creation of trimer/torsion library."""
    results = defaultdict(dict)
    read_trimer_torsion_planar_angles(tcommons.EXPL_A, results)

    expected = read_dictionary_from_disk(tcommons.expl_a_bgeo)

    assert set(results.keys()) == set(expected.keys())

    # angles are calculated from float32 coordinates, so they can differ
    # from the expected values by about 1e-7 depending on the CPU and the
    # BLAS library
    for key in results.keys():
        for k2 in results[key].keys():
            r = results[key][k2]
            e = expected[key][k2]

            np.testing.assert_allclose(r, e, rtol=0, atol=1e-6)

    return


def test_bgeo_database_convert():
    """Test creation of trimer/torsion library."""
    inputdb = read_dictionary_from_disk(tcommons.expl_a_bgeo)
    results = convert_bond_geo_lib(inputdb)
    expected = read_dictionary_from_disk(tcommons.expl_a_bgeo_converted)

    assert set(results.keys()) == set(expected.keys())

    for btype in results.keys():
        for res in results[btype].keys():
            for pairs in results[btype][res].keys():
                for tor in results[btype][res][pairs].keys():
                    r = results[btype][res][pairs][tor]
                    e = expected[btype][res][pairs][tor]

                    assert all(
                        i - j < 0.00000000001
                        for i, j in zip(e, r)
                        )

    return


def test_bgeo_database_reduce():
    """Test reduce bgeo database to trimer and res."""
    inputdb = read_dictionary_from_disk(tcommons.expl_a_bgeo_converted)
    rtrimer, rres = bgeo_reduce(inputdb)
    etrimer = read_dictionary_from_disk(tcommons.expl_a_bgeo_trimer)
    eres = read_dictionary_from_disk(tcommons.expl_a_bgeo_res)

    assert list(eres.keys()) == list(rres.keys())
    for btype in eres.keys():
        assert list(eres[btype].keys()) == list(rres[btype].keys())
        for res in eres[btype].keys():
            r = rres[btype][res]
            e = eres[btype][res]

            assert all(
                i - j < 0.00000000001
                for i, j in zip(e, r)
                )

    assert list(etrimer.keys()) == list(rtrimer.keys())
    for btype in etrimer.keys():
        assert list(etrimer[btype].keys()) == list(rtrimer[btype].keys())

        for res in etrimer[btype].keys():
            assert list(etrimer[btype][res].keys()) == list(rtrimer[btype][res].keys())  # noqa: E501

            for pair in etrimer[btype][res].keys():

                r = rtrimer[btype][res][pair]
                e = etrimer[btype][res][pair]

                assert all(
                    i - j < 0.00000000001
                    for i, j in zip(e, r)
                    )


def test_separate_torsions():
    """Test separate torsions."""
    a = np.array([1, 2, 3] * 10)
    q, w, e = get_separate_torsions(a)
    assert set(q) == {1}
    assert set(w) == {2}
    assert set(e) == {3}


@pytest.mark.parametrize(
    'labels,expected',
    [
        (['N', 'CA', 'C'], True),
        (np.array(['N', 'CA', 'C'] * 10), False),
        (np.array(['CA', 'N', 'C'] + ['N', 'CA', 'C'] * 9), True),
        (np.array(['N', 'CA', 'C', 'N'] * 10), True),
        (np.array(['N', 'CA', 'O'] * 10), True),
        ]
    )
def test_validate_backbone_labels_for_torsions(labels, expected):
    """Validate Backbone labels for torsions."""
    assert bool(validate_backbone_labels_for_torsion(labels)) == expected


def _make_pdb_bytes(resids, atom_names=('N', 'CA', 'C'), start_serial=1):
    """Build minimal fixed-column PDB ATOM lines for tests."""
    lines = []
    serial = start_serial
    for resseq in resids:
        for atom in atom_names:
            lines.append(
                f'ATOM  {serial:5d}  {atom:<3s} ALA A{resseq:4d}    '
                f'   0.000   0.000   0.000  1.00  0.00           C  '
                )
            serial += 1
    return '\n'.join(lines).encode()


def test_extract_secondary_structure_multiple_segments_and_filters():
    """Extract multiple SS segments with atom, structure, and size filters."""
    pdb_bytes = _make_pdb_bytes([1, 2, 3, 4, 5, 6, 7])
    ssdata = {
        'TEST_A': {
            'dssp': 'HHLLEHH',
            'resids': '1,2,3,4,5,6,7',
            },
        }

    # Extract all structures and all atoms
    all_segments = dict(
        extract_secondary_structure(('TEST_A.pdb', pdb_bytes), ssdata)
        )
    assert set(all_segments.keys()) == {
        'TEST_A_H_0.pdb',
        'TEST_A_H_1.pdb',
        'TEST_A_L_0.pdb',
        'TEST_A_E_0.pdb',
        }
    assert all_segments['TEST_A_H_0.pdb'] == _make_pdb_bytes(
        [1, 2], start_serial=1
        )
    assert all_segments['TEST_A_L_0.pdb'] == _make_pdb_bytes(
        [3, 4], start_serial=7
        )
    assert all_segments['TEST_A_E_0.pdb'] == _make_pdb_bytes(
        [5], start_serial=13
        )
    assert all_segments['TEST_A_H_1.pdb'] == _make_pdb_bytes(
        [6, 7], start_serial=16
        )

    # Filter by minimum length and structure list
    filtered = dict(
        extract_secondary_structure(
            ('TEST_A.pdb', pdb_bytes),
            ssdata,
            minimum=2,
            structure=['H', 'E'],
            )
        )
    assert set(filtered.keys()) == {'TEST_A_H_0.pdb', 'TEST_A_H_1.pdb'}

    # Filter by atom names as str, bytes, and mixed sequences
    for atom_arg in (['N', 'CA'], [b'N', b'CA'], [b'N', 'CA']):
        by_atoms = dict(
            extract_secondary_structure(
                ('TEST_A', pdb_bytes),
                ssdata,
                atoms=atom_arg,
                structure='H',
                )
            )
        assert set(by_atoms.keys()) == {'TEST_A_H_0.pdb', 'TEST_A_H_1.pdb'}
        for key, expected_resids in (
                ('TEST_A_H_0.pdb', {b'1', b'2'}),
                ('TEST_A_H_1.pdb', {b'6', b'7'}),
                ):
            rows = by_atoms[key].split(b'\n')
            assert len(rows) == 4
            assert {r[12:16].strip() for r in rows} == {b'N', b'CA'}
            assert {r[22:26].strip() for r in rows} == expected_resids


def test_extract_secondary_structure_pdb_key_fallback_and_real_pdb():
    """Support `.pdb` dict keys in ssdata and real PDB byte streams."""
    pdb_bytes = tcommons.EXPL_A.read_bytes()
    ssdata = {
        'EXPL_A.pdb': {
            'dssp': 'HHLHH',
            'resids': '4,5,6,7,8',
            },
        }
    segments = dict(
        extract_secondary_structure(
            (str(tcommons.EXPL_A), pdb_bytes),
            ssdata,
            atoms=['CA'],
            minimum=2,
            structure='H',
            )
        )
    assert set(segments.keys()) == {'EXPL_A_H_0.pdb', 'EXPL_A_H_1.pdb'}
    seg0_lines = segments['EXPL_A_H_0.pdb'].split(b'\n')
    seg1_lines = segments['EXPL_A_H_1.pdb'].split(b'\n')
    assert [line[22:26].strip() for line in seg0_lines] == [b'4', b'5']
    assert [line[22:26].strip() for line in seg1_lines] == [b'7', b'8']
    assert all(line[12:16].strip() == b'CA' for line in seg0_lines + seg1_lines)


def test_extract_secondary_structure_rejects_list_all():
    """Reject ['all'] for atoms or structure as guarded by assertions."""
    pdb_bytes = _make_pdb_bytes([1])
    ssdata = {'TEST': {'dssp': 'H', 'resids': '1'}}

    with pytest.raises(AssertionError):
        list(
            extract_secondary_structure(
                ('TEST', pdb_bytes),
                ssdata,
                atoms=['all'],
                )
            )

    with pytest.raises(AssertionError):
        list(
            extract_secondary_structure(
                ('TEST', pdb_bytes),
                ssdata,
                structure=['all'],
                )
            )
