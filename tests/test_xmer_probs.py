"""Test xmer_probs component."""
import argparse
import os
from math import isclose
from pathlib import Path

import numpy as np
import pytest

from idpconfgen.components.xmer_probs import (
    add_xmer_arg,
    compress_xmer_to_bool,
    compress_xmer_to_key,
    default_XmerProbs,
    fit_xmer_to_sizes,
    is_XmerProbs,
    make_xmerprobs,
    prepare_xmer_probs,
    read_xmer_probs_file_or_default,
    read_xmer_probs_from_file,
    )

from . import tcommons


xmer_probs = Path(tcommons.data_folder, 'xmer_prob.col')


def test_read_xmer_prob():
    """."""
    result = read_xmer_probs_from_file(xmer_probs)
    expected = make_xmerprobs([1, 2, 5], [2, 4, 6])
    assert result.sizes == expected.sizes
    for i, j in zip(result.probs, expected.probs):
        assert isclose(i, j)


def test_prepare_xmerprob():
    """."""
    result = prepare_xmer_probs(xmer_probs)
    expected = make_xmerprobs([1, 2, 5], [2, 4, 6])
    assert result.sizes == expected.sizes
    for i, j in zip(result.probs, expected.probs):
        assert isclose(i, j)


def test_prepare_xmerprob2():
    """."""
    result = read_xmer_probs_file_or_default(None)
    assert result is default_XmerProbs


def test_prepare_xmerprob3():
    """."""
    result = prepare_xmer_probs(None)
    assert result is default_XmerProbs


@pytest.mark.parametrize(
    'value,error',
    [
        ('', IsADirectoryError),
        ('filedoesnotexistnevereverbefore', FileNotFoundError),
        (1, (ValueError, TypeError)),
        (1.1, (ValueError, TypeError)),
        ({1: 2}, (ValueError, TypeError)),
        ({}, (ValueError, TypeError)),
        ([], (ValueError, TypeError)),
        ],
    )
def test_prepare_xmerprob_error(value, error):
    with pytest.raises(error):
        prepare_xmer_probs(value)


def test_isXmer():
    """."""
    a = make_xmerprobs([1, 2], [3, 4])
    assert is_XmerProbs(a)


def test_Actions1():
    """."""
    ap = argparse.ArgumentParser()
    add_xmer_arg(ap)
    cmd = vars(ap.parse_args([]))
    assert cmd['xmer_probs'] is None


def test_Actions2():
    """."""
    ap = argparse.ArgumentParser()
    add_xmer_arg(ap)
    cmd = vars(ap.parse_args(f'-xp {os.fspath(xmer_probs)}'.split()))
    assert is_XmerProbs(cmd['xmer_probs'])


def test_correction_by_bool():
    """."""
    xm = compress_xmer_to_bool(
        default_XmerProbs,
        [False, False, True, True, True])

    assert xm.sizes == [3, 4, 5]
    assert np.allclose(xm.probs, np.array([0.375, 0.375, 0.25]))
    assert not isclose(10, 9)


def test_correction_by_key():
    """."""
    xm = compress_xmer_to_key(default_XmerProbs, [3, 4, 5])

    assert xm.sizes == [3, 4, 5]
    assert np.allclose(xm.probs, np.array([0.375, 0.375, 0.25]))
    assert not isclose(10, 9)


def test_fit_to_sizes_same_sizes():
    """Test the probabilities stay if all the sizes are found."""
    xm = fit_xmer_to_sizes(default_XmerProbs, [1, 2, 3, 4, 5])

    assert xm.sizes == [1, 2, 3, 4, 5]
    assert np.array_equal(xm.probs, default_XmerProbs.probs)


def test_fit_to_sizes_missing_sizes():
    """Test the sizes that are not found are removed."""
    xm = fit_xmer_to_sizes(default_XmerProbs, {5: 0, 3: 0, 4: 0}.keys())
    expected = compress_xmer_to_key(default_XmerProbs, [3, 4, 5])

    assert xm.sizes == [3, 4, 5]
    assert np.array_equal(xm.probs, expected.probs)


def test_fit_to_sizes_other_sizes():
    """
    Test the sizes that were not requested have probability 0.

    The probabilities have the order of the sizes: when single residues
    are added, the requested sizes keep their probabilities.
    """
    requested = make_xmerprobs([2, 3], [1, 3])
    xm = fit_xmer_to_sizes(requested, [3, 1, 2])

    assert xm.sizes == [1, 2, 3]
    assert np.allclose(xm.probs, np.array([0, 0.25, 0.75]))

    xm = fit_xmer_to_sizes(make_xmerprobs([2, 3, 5], [1, 3, 4]), [1, 3, 5])

    assert xm.sizes == [1, 3, 5]
    assert np.allclose(xm.probs, np.array([0, 3 / 7, 4 / 7]))


def test_fit_to_sizes_only_other_sizes():
    """Test sizes are sampled if none of the requested ones is found."""
    xm = fit_xmer_to_sizes(make_xmerprobs([4, 5], [1, 3]), [1])

    assert xm.sizes == [1]
    assert np.allclose(xm.probs, np.array([1.0]))
