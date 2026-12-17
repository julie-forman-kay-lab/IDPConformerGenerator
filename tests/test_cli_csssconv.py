"""Test cli csssconv."""
import json

import pytest

from idpconfgen.cli_csssconv import (
    ap,
    chespi_probs8_convert_full,
    chespi_probs8_convert_grouped,
    d2D_convert_full,
    d2D_convert_grouped,
    main,
    )
from idpconfgen.core.exceptions import CSSSError
from idpconfgen.libs.libcsss import read_csss, read_csss_of_chains


# as written by δ2D: residues without prediction start with "#" (or "@"),
# less reliable predictions have 3 decimals and end with "*"
D2D = (
    "#d2D - v. 2.1.0\n"
    "#(c) Carlo Camilloni\n"
    "\n"
    "#SQ:MEAIAKHD\n"
    "#SS:  CCCC  \n"
    "\n"
    "#Total Populations:\n"
    "#Helix(H):  3.1%\n"
    "\n"
    "#Populations per residue (residues marked with a * are less reliable):\n"
    "#num \t res \t      Helix      Beta       Coil       PPII  SS \n"
    "#1 \t M \t \n"
    "#2 \t E \t \n"
    "3 \t A \t   0.000065   0.026060   0.723228   0.250648 C\n"
    "4 \t I \t      0.100      0.200      0.300      0.400 C*\n"
    "#5 \t A \t \n"
    "6 \t K \t   0.600000   0.100000   0.200000   0.100000 H\n"
    "7 \t H \t   0.000000   0.000000   0.000000   0.000000  \n"
    "@8 \t D \t \n"
    "#DONE!\n"
    "#d2D - v. 2.1.0\n"
    )

# as written by CheSPI in probs8_[ID].txt, in the order H G I E - T S B
P8 = (
    "   M   1 0.0000 0.0000 0.0000 0.0000 0.5370 0.4630 0.0000 0.0000\n"
    "   E   2 0.1000 0.0500 0.0250 0.2000 0.3000 0.2000 0.1000 0.0250\n"
    "   A 103 0.0000 0.0000 0.0000 1.0000 0.0000 0.0000 0.0000 0.0000"
    )


@pytest.fixture(autouse=True)
def in_tmp_path(tmp_path, monkeypatch):
    """Run in a temporary folder, where the log files are written."""
    monkeypatch.chdir(tmp_path)


@pytest.fixture
def d2d_file(tmp_path):
    path = tmp_path / 'd2D.txt'
    path.write_text(D2D)
    return path


@pytest.fixture
def p8_file(tmp_path):
    path = tmp_path / 'probs8_test.txt'
    path.write_text(P8)
    return path


def test_d2D_convert_full(d2d_file):
    """
    Test δ2D predictions are kept as given.

    The coil of δ2D is written as loops (L), which with polyproline II (P)
    given apart are all the loops but P.
    """
    any_ss = {'X': 1.0}
    result = d2D_convert_full(d2d_file)
    assert result == {
        1: any_ss,
        2: any_ss,
        3: {'H': 0.000065, 'E': 0.026060, 'L': 0.723228, 'P': 0.250648},
        4: {'H': 0.1, 'E': 0.2, 'L': 0.3, 'P': 0.4},
        5: any_ss,
        6: {'H': 0.6, 'E': 0.1, 'L': 0.2, 'P': 0.1},
        7: any_ss,
        8: any_ss,
        }


def test_d2D_convert_grouped(d2d_file):
    """Test δ2D predictions are grouped as L, H, E."""
    any_ss = {'X': 1.0}
    result = d2D_convert_grouped(d2d_file)
    assert result == {
        1: any_ss,
        2: any_ss,
        3: {'H': 0.000065, 'E': 0.026060, 'L': 0.974},
        4: {'H': 0.1, 'E': 0.2, 'L': 0.7},
        5: any_ss,
        6: {'H': 0.6, 'E': 0.1, 'L': 0.3},
        7: any_ss,
        8: any_ss,
        }


@pytest.mark.parametrize('convert', [d2D_convert_full, d2D_convert_grouped])
def test_d2D_no_prediction_is_not_next_residue(d2d_file, convert):
    """
    Test residues without prediction sample any secondary structure.

    They used to get the probabilities of the next residue with
    prediction.
    """
    result = convert(d2d_file)
    for resid in (1, 2, 5, 7, 8):
        assert result[resid] == {'X': 1.0}
    assert result[2] != result[3]
    assert result[5] != result[6]
    # each residue has its own dictionary
    assert result[1] is not result[2]


def test_chespi_convert_full(p8_file):
    """Test CheSPI predictions are kept as given."""
    result = chespi_probs8_convert_full(p8_file)
    assert result == {
        1: {'H': 0.0, 'G': 0.0, 'I': 0.0, 'E': 0.0, ' ': 0.537, 'T': 0.463, 'S': 0.0, 'B': 0.0},  # noqa: E501
        2: {'H': 0.1, 'G': 0.05, 'I': 0.025, 'E': 0.2, ' ': 0.3, 'T': 0.2, 'S': 0.1, 'B': 0.025},  # noqa: E501
        103: {'H': 0.0, 'G': 0.0, 'I': 0.0, 'E': 1.0, ' ': 0.0, 'T': 0.0, 'S': 0.0, 'B': 0.0},  # noqa: E501
        }


def test_chespi_convert_grouped(p8_file):
    """Test CheSPI predictions are grouped as L, H, E."""
    result = chespi_probs8_convert_grouped(p8_file)
    assert result == {
        1: {'L': 1.0, 'H': 0.0, 'E': 0.0},
        2: {'L': 0.65, 'H': 0.15, 'E': 0.2},
        103: {'L': 0.0, 'H': 0.0, 'E': 1.0},
        }


@pytest.mark.parametrize(
    'convert,text',
    [
        (chespi_probs8_convert_full, D2D),
        (chespi_probs8_convert_grouped, D2D),
        (chespi_probs8_convert_full, ">drk\nMEAIAKHD\n"),
        (chespi_probs8_convert_full, "   M   1 0.5 0.5\n"),
        (chespi_probs8_convert_full, "   M   x 0 0 0 0 1 0 0 0\n"),
        (chespi_probs8_convert_full, ""),
        (d2D_convert_full, P8),
        (d2D_convert_grouped, P8),
        (d2D_convert_full, ">drk\nMEAIAKHD\n"),
        (d2D_convert_full, "3 \t A \t   0.1   0.2 C\n"),
        (d2D_convert_full, "#only comments\n"),
        (d2D_convert_full, ""),
        ],
    )
def test_wrong_input_file(tmp_path, convert, text):
    """Test files that are not from the predictor are refused."""
    path = tmp_path / 'wrong.txt'
    path.write_text(text)
    with pytest.raises(CSSSError) as err:
        convert(path)
    assert str(path) in str(err.value)
    assert 'Incorrect' in str(err.value)


@pytest.mark.parametrize('full', [True, False])
@pytest.mark.parametrize('predictor', ['chespi_p8', 'delta2D'])
def test_main(tmp_path, d2d_file, p8_file, predictor, full):
    """Test the output file can be read as CSSS file."""
    output = tmp_path / 'csss.json'
    files = {'chespi_p8': None, 'delta2D': None}
    files[predictor] = str(p8_file if predictor == 'chespi_p8' else d2d_file)
    main(output=str(output), full=full, **files)

    csss = read_csss(output)
    assert csss == json.loads(output.read_text())
    expected = ['1', '2', '103'] if predictor == 'chespi_p8' \
        else [str(i) for i in range(1, 9)]
    assert list(csss) == expected
    codes = set(code for probs in csss.values() for code in probs)
    # the residues without δ2D prediction have "X"
    codes.discard('X')
    if full and predictor == 'chespi_p8':
        assert codes == {'H', 'G', 'I', 'E', ' ', 'T', 'S', 'B'}
    elif full:
        assert codes == {'H', 'E', 'L', 'P'}
    else:
        assert codes == {'L', 'H', 'E'}


def test_main_prints(capsys, d2d_file):
    """Test the output is printed when no output file is given."""
    main(None, str(d2d_file), None)
    printed = json.loads(capsys.readouterr().out)
    assert list(printed) == [str(i) for i in range(1, 9)]


def test_main_needs_one_file(d2d_file, p8_file):
    """Test one, and only one, prediction file is needed."""
    with pytest.raises(CSSSError):
        main(None, None, None)
    with pytest.raises(CSSSError):
        main(str(p8_file), str(d2d_file), None)


def test_ap_needs_one_file(d2d_file, p8_file):
    """Test the command line asks for one of the prediction files."""
    cmd = ap.parse_args(['-d2D', str(d2d_file), '--full'])
    assert vars(cmd)['delta2D'] == [str(d2d_file)]
    assert vars(cmd)['chespi_p8'] is None
    assert vars(cmd)['full'] is True
    assert vars(cmd)['chain'] is None
    with pytest.raises(SystemExit):
        ap.parse_args([])
    with pytest.raises(SystemExit):
        ap.parse_args(['-d2D', str(d2d_file), '-p8', str(p8_file)])


@pytest.mark.parametrize('full', [True, False])
@pytest.mark.parametrize('predictor', ['chespi_p8', 'delta2D'])
def test_main_chains(tmp_path, d2d_file, p8_file, predictor, full):
    """Test the residues of each file are written under its chain."""
    path = str(p8_file if predictor == 'chespi_p8' else d2d_file)
    files = {'chespi_p8': None, 'delta2D': None}
    alone = tmp_path / 'alone.json'
    files[predictor] = path
    main(output=str(alone), full=full, **files)
    alone = json.loads(alone.read_text())

    # one file, the chain given as text or in a list
    output = tmp_path / 'csss.json'
    for chain in ('B', ['B']):
        main(output=str(output), full=full, chain=chain, **files)
        assert json.loads(output.read_text()) == {'B': alone}

    # the file of each chain
    files[predictor] = [path, path, path]
    main(output=str(output), full=full, chain=['B', 'A', 'PROC'], **files)
    assert json.loads(output.read_text()) == {'B': alone, 'A': alone, 'PROC': alone}  # noqa: E501
    csss = read_csss_of_chains(output)
    assert list(csss) == ['B', 'A', 'PROC']
    assert csss['A'] == read_csss_of_chains(tmp_path / 'alone.json')[None]

    # a file alone, in a list as the command line gives it
    files[predictor] = [path]
    main(output=str(output), full=full, **files)
    assert json.loads(output.read_text()) == alone


@pytest.mark.parametrize(
    'nfiles,chain,message',
    [
        (2, None, '2 prediction files were given: give the chain ID of each file'),  # noqa: E501
        (2, ['A'], '`--chain` has 1 chain ID(s) for 2 prediction file(s)'),
        (1, ['A', 'B'], '`--chain` has 2 chain ID(s) for 1 prediction file(s)'),
        (2, ['A', 'A'], "the chain 'A' is given more than once"),
        (1, ['A B'], "'A B' is not a chain ID"),
        (1, 'A:', "'A:' is not a chain ID"),
        (2, ['A', ''], "'' is not a chain ID"),
        ],
    )
def test_main_chains_errors(tmp_path, d2d_file, nfiles, chain, message):
    """Test the chain IDs have to be one for each file."""
    output = tmp_path / 'csss.json'
    with pytest.raises(CSSSError) as err:
        main(None, [str(d2d_file)] * nfiles, str(output), chain=chain)
    assert message in str(err.value)
    assert not output.exists()


def test_main_chains_wrong_file(tmp_path, d2d_file, p8_file):
    """Test a wrong prediction file is told among several."""
    output = tmp_path / 'csss.json'
    with pytest.raises(CSSSError) as err:
        main(None, [str(d2d_file), str(p8_file)], str(output), chain=['A', 'B'])  # noqa: E501
    assert str(p8_file) in str(err.value)
    assert 'Incorrect δ2D input file' in str(err.value)
    assert not output.exists()


def test_ap_chains(d2d_file, p8_file):
    """Test the command line takes the file and the ID of each chain."""
    cmd = vars(ap.parse_args(['-p8', 'a.txt', 'b.txt', '-ch', 'A', 'B', '-o', 'out.json']))  # noqa: E501
    assert cmd['chespi_p8'] == ['a.txt', 'b.txt']
    assert cmd['delta2D'] is None
    assert cmd['chain'] == ['A', 'B']
    assert cmd['output'] == 'out.json'
    cmd = vars(ap.parse_args(['-d2D', 'a.txt', '--chain', 'A', '--full']))
    assert cmd['delta2D'] == ['a.txt']
    assert cmd['chain'] == ['A']
    assert cmd['full'] is True
