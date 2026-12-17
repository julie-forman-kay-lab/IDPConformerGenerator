"""Test cli build."""
import inspect
import json
import shutil

import numpy as np
import pytest

from idpconfgen.cli_build import ap, get_adjacent_angles, main, parse_CSSS
from idpconfgen.components.xmer_probs import make_xmerprobs
from idpconfgen.core.exceptions import CSSSError
from idpconfgen.libs.libbuild import prepare_slice_dict
from idpconfgen.libs.libcsss import remove_csss_without_fragments
from idpconfgen.libs.libfilter import aligndb
from idpconfgen.libs.libio import extract_from_tar, read_dictionary_from_disk
from idpconfgen.libs.libparse import remove_empty_keys
from idpconfgen.libs.libstructure import (
    Structure,
    col_name,
    col_resSeq,
    cols_coords,
    )

from .tcommons import idp_db_test


@pytest.mark.parametrize(
    'command',
    ['dhelix', 'dstrand', 'dany'],
    )
def test_ap_dsecondary_structure_true(command):
    """Test dloop argument."""
    cmd = ap.parse_args(f'-db dummy.json -seq AAAAA --{command}'.split())
    d = vars(cmd)
    assert d[command] is True


@pytest.mark.parametrize(
    'command',
    ['dhelix', 'dstrand', 'dany'],
    )
def test_ap_dsecondary_structure_false(command):
    """Test dloop argument."""
    cmd = ap.parse_args('-db dummy.json -seq AAAAA'.split())
    d = vars(cmd)
    assert d[command] is False


@pytest.mark.parametrize(
    'command,one,two',
    [
        ('duser', "L+", "H+"),
        ],
    )
def test_duser_argument(command, one, two):
    """Test dloop argument."""
    cmd = ap.parse_args(f'-db dummy.json -seq AAAAA --{command} {one} {two}'.split())  # noqa: E501
    d = vars(cmd)
    assert d[command] == [one, two]


@pytest.fixture(params=["fixed", "sampling"])
def bgeo_strategies(request):
    return request.param


@pytest.fixture(params=[True, False])
def disable_sidechains(request):
    return request.param


class TestBuildOptions:

    db_path = extract_from_tar(idp_db_test, ext='.json')[0]
    test_folder = 'test_build_conformers'

    def test_build_option_1(self, bgeo_strategies, disable_sidechains):
        """Test a direct command to build conformers."""
        assert self.db_path.exists()
        main(
            "EGAAGAASS",
            self.db_path,
            custom_sampling=None,
            bgeo_strategy=bgeo_strategies,
            nconfs=10,
            output_folder=self.test_folder,
            disable_sidechain=disable_sidechains,
            )

    def test_remove_folder(self):
        # in case the above test fails
        shutil.rmtree(self.test_folder, ignore_errors=True)
        self.db_path.unlink()


def _angle(a, b, c):
    u, v = a - b, c - b
    return np.degrees(np.arccos(u @ v / np.linalg.norm(u) / np.linalg.norm(v)))


def test_build_long(tmp_path):
    """Test --long joins its fragments with peptide-bond geometry."""
    db_path = extract_from_tar(idp_db_test, ext='.json', output=tmp_path)[0]
    seq = 'EGAAGAASS' * 12
    main(
        seq,
        db_path,
        custom_sampling=None,
        long=True,
        force_long=True,
        dany=True,
        dloop_off=True,
        nconfs=2,
        output_folder=tmp_path / 'long',
        disable_sidechains=True,
        )
    files = sorted((tmp_path / 'long').glob('conformer_*.pdb'))
    assert len(files) == 2
    for path in files:
        structure = Structure(path)
        structure.build()
        rows = structure.data_array
        resseq = rows[:, col_resSeq].astype(int)
        assert sorted(set(resseq)) == list(range(1, len(seq) + 1))

        def xyz(res, name):
            sel = (resseq == res) & (rows[:, col_name] == name)  # noqa: B023
            return rows[sel][0, cols_coords].astype(float)  # noqa: B023

        # fragments of 50 residues meet at 49-50 and 99-100
        for i in (49, 99):
            c, n = xyz(i, 'C'), xyz(i + 1, 'N')
            assert abs(np.linalg.norm(c - n) - 1.33) < 0.05
            assert abs(_angle(xyz(i, 'CA'), c, n) - 116.2) < 10
            assert abs(_angle(xyz(i, 'O'), c, n) - 122.7) < 10
            assert abs(_angle(c, n, xyz(i + 1, 'CA')) - 121.7) < 10


def test_parse_CSSS(tmp_path):
    """Test probabilities are normalized and the keys are identified."""
    path = tmp_path / 'csss.json'
    path.write_text(json.dumps({
        '2': {'H': 1, 'E': 2, ' ': 2},
        '1': {'X': 4},
        }))
    csss, keys = parse_CSSS(path)
    assert list(csss) == ['1', '2']
    assert csss['1'] == {'X': 1.0}
    assert csss['2'] == pytest.approx({'H': 0.2, 'E': 0.4, ' ': 0.4})
    assert keys == {'X', 'H', 'E', ' '}


@pytest.mark.parametrize(
    'text',
    [
        '{"1": {"C": 1}}',
        '{"1": {"H": Infinity}}',
        '{"1_0": {"H": 1}}',
        '{"5": {"H": 1}, "05": {"H": 1}}',
        '{"1": {"H": 0}}',
        'not a json',
        ],
    )
def test_parse_CSSS_errors(tmp_path, text):
    """Test wrong CSSS files are refused."""
    path = tmp_path / 'csss.json'
    path.write_text(text)
    with pytest.raises(CSSSError):
        parse_CSSS(path)


def _csss_sampler(csss):
    """
    Prepare `get_adjacent_angles` on a database made by hand.

    The database has helix (H) fragments of one and two residues, and
    strand (E) fragments of one residue only. The first angle of each
    fragment tells which fragment was sampled.
    """
    angles = np.arange(12, dtype=float).reshape(4, 3)
    slice_dict = {
        1: {'A': {'H': [slice(0, 1)], 'E': [slice(1, 2)]}},
        2: {'AA': {'H': [slice(2, 4)]}},
        }
    return get_adjacent_angles(
        [1, 2],
        [0.5, 0.5],
        'AAAA',
        angles,
        'fixed',
        slice_dict,
        csss,
        )


def test_get_adjacent_angles_csss_probabilities():
    """
    Test the secondary structures are sampled with the CSSS probabilities.

    The secondary structure is selected once for each fragment. If it
    were selected again each time a shorter fragment is searched, the
    strand, which has no fragment of two residues, would be sampled 37.5%
    of the times instead of 50%.
    """
    csss = {str(i): {'H': 0.5, 'E': 0.5} for i in range(1, 5)}
    func = _csss_sampler(csss)
    np.random.seed(0)
    ndraws = 4000
    strand = 0
    for _ in range(ndraws):
        template, dihedrals = func(0)
        if dihedrals[0] == 3.0:
            # the strand fragment
            assert template == 'A'
            strand += 1
        else:
            assert dihedrals[0] in (0.0, 6.0)
    assert abs(strand / ndraws - 0.5) < 0.04


def test_get_adjacent_angles_csss_not_normalized():
    """Test probabilities are normalized for each residue."""
    csss = {str(i): {'H': 1, 'E': 3} for i in range(1, 5)}
    func = _csss_sampler(csss)
    np.random.seed(0)
    ndraws = 4000
    strand = sum(func(3)[1][0] == 3.0 for _ in range(ndraws))
    assert abs(strand / ndraws - 0.75) < 0.04


def test_get_adjacent_angles_csss_missing_residue():
    """Test a residue that is not in the CSSS dictionary is reported."""
    func = _csss_sampler({'1': {'H': 1.0}})
    func(0)
    with pytest.raises(KeyError) as err:
        func(3)
    assert 'Residue 2 is missing in the CSSS dictionary' in str(err.value)


def test_get_adjacent_angles_csss_residue_tolerance():
    """Test CSSS samples the fragments found with residue substitutions."""
    angles = np.arange(12, dtype=float).reshape(4, 3)
    slice_dict = {
        1: {'[AG]': {'H': [slice(0, 1)], 'E': [slice(1, 2)]}},
        2: {'[AG][AG]': {'H': [slice(2, 4)]}},
        }
    csss = {str(i): {'H': 0.25, 'E': 0.75} for i in range(1, 5)}
    func = get_adjacent_angles(
        [1, 2],
        [0.5, 0.5],
        'AAAA',
        angles,
        'fixed',
        slice_dict,
        csss,
        residue_tolerance={'A': 'AG'},
        )
    np.random.seed(0)
    ndraws = 4000
    strand = 0
    for _ in range(ndraws):
        template, dihedrals = func(0)
        assert template in ('A', 'AA')
        strand += dihedrals[0] == 3.0
    assert abs(strand / ndraws - 0.75) < 0.04


def test_get_adjacent_angles_csss_no_fragment():
    """Test the residue and secondary structure are reported."""
    csss = {str(i): {'L': 1.0} for i in range(1, 5)}
    func = _csss_sampler(csss)
    with pytest.raises(AssertionError) as err:
        func(6)
    assert "residue 3" in str(err.value)
    assert "secondary structure 'L'" in str(err.value)


@pytest.fixture(scope='module')
def csss_db(tmp_path_factory):
    """Give the test database, with reduced secondary structure codes."""
    folder = tmp_path_factory.mktemp('csss_db')
    return extract_from_tar(idp_db_test, ext='.json', output=folder)[0]


@pytest.fixture(scope='module')
def csss_db_dssp(csss_db):
    """
    Give a database with DSSP codes.

    The loops (L) of the test database are written with the blank code
    of DSSP, so the database has the codes H, E and " ".
    """
    db = json.loads(csss_db.read_text())
    for entry in db.values():
        entry['dssp'] = entry['dssp'].replace('L', ' ')
    path = csss_db.parent / 'db_dssp_codes.json'
    path.write_text(json.dumps(db))
    return path


def _build_csss(tmp_path, db_path, csss, seq='EGAAGAASSPEGAAGAASS', **kwargs):
    """Build conformers with CSSS, give the conformers and the log."""
    csss_path = tmp_path / 'csss.json'
    csss_path.write_text(json.dumps(csss))
    folder = tmp_path / 'csss_conformers'
    kwargs.setdefault('nconfs', 2)
    main(
        seq,
        db_path,
        custom_sampling=csss_path,
        dloop_off=True,
        output_folder=folder,
        disable_sidechains=True,
        **kwargs,
        )
    log = (folder / '.idpconfgen_build.log').read_text()
    return sorted(folder.glob('conformer_*.pdb')), log


# as given by `csssconv --full` for CheSPI and for delta2D
CSSS_CHESPI = {'H': 0.2, 'G': 0.1, 'I': 0.0, 'E': 0.1, ' ': 0.3, 'T': 0.2, 'S': 0.1, 'B': 0.0}  # noqa: E501
CSSS_D2D = {'H': 0.1, 'E': 0.2, 'L': 0.4, 'P': 0.3}


def test_build_csss_dssp_codes_reduced_db(tmp_path, csss_db):
    """
    Test DSSP codes are sampled from a database with reduced codes.

    This used to fail in all the conformers, because the database has
    only the codes L, H and E.
    """
    seq = 'EGAAGAASSPEGAAGAASS'
    csss = {str(i): dict(CSSS_CHESPI) for i in range(1, 10)}
    csss.update({str(i): dict(CSSS_D2D) for i in range(10, len(seq) + 1)})
    confs, log = _build_csss(tmp_path, csss_db, csss, seq=seq)
    assert len(confs) == 2
    assert "'G' as 'H'" in log
    assert "' ' as 'L'" in log
    assert "'P' as 'L'" in log
    assert 'searching database with DSSP regexes: (E+|H+|L+)' in log


def test_build_csss_some_residues(tmp_path, csss_db):
    """
    Test a file that does not have the residues of the sequence.

    Residues that are not in the file sample any structure, and residues
    after the end of the sequence are ignored with a warning.
    """
    csss = {str(i): {'H': 1.0} for i in range(3, 9)}
    csss.update({'25': {'H': 1.0}, '26': {'E': 1.0}})
    confs, log = _build_csss(tmp_path, csss_db, csss)
    assert len(confs) == 2
    assert 'Residue(s) 1-2, 9-19 are not in the CSSS file' in log
    assert 'WARNING: the CSSS file has residue(s) 25-26' in log
    assert 'the sequence has 19 residues' in log


def test_build_csss_dssp_codes_dssp_db(tmp_path, csss_db_dssp):
    """Test a database with DSSP codes: each code and L for loops."""
    seq = 'EGAAGAASSPEGAAGAASS'
    csss = {str(i): {'H': 0.3, ' ': 0.6, 'E': 0.1} for i in range(1, 10)}
    csss.update({str(i): {'H': 0.3, 'L': 0.7} for i in range(10, 15)})
    confs, log = _build_csss(tmp_path, csss_db_dssp, csss, seq=seq)
    assert len(confs) == 2
    assert "'L' as ' '" in log


def test_build_csss_long(tmp_path, csss_db):
    """Test CSSS with --long, where each fragment has its residues."""
    seq = 'EGAAGAASS' * 12
    csss = {str(i): {'H': 0.8, ' ': 0.2} for i in range(40, 61)}
    confs, log = _build_csss(
        tmp_path,
        csss_db,
        csss,
        seq=seq,
        long=True,
        force_long=True,
        )
    assert len(confs) == 2
    for path in confs:
        structure = Structure(path)
        structure.build()
        resseq = structure.data_array[:, col_resSeq].astype(int)
        assert sorted(set(resseq)) == list(range(1, len(seq) + 1))


def test_build_csss_residue_tolerance(tmp_path, csss_db):
    """Test CSSS together with residue substitutions."""
    seq = 'EGAAGAASSPEGAAGAASS'
    csss = {str(i): {'H': 0.6, 'L': 0.2, 'E': 0.2} for i in range(1, 15)}
    confs, log = _build_csss(
        tmp_path,
        csss_db,
        csss,
        seq=seq,
        residue_tolerance={'A': 'AG', 'S': 'ST', 'E': 'ED'},
        )
    assert len(confs) == 2
    assert 'Building with residue tolerances' in log


def test_build_csss_residue_tolerance_long(tmp_path, csss_db):
    """Test CSSS together with residue substitutions and --long."""
    seq = 'EGAAGAASS' * 12
    csss = {str(i): {'H': 0.8, ' ': 0.2} for i in range(40, 61)}
    confs, log = _build_csss(
        tmp_path,
        csss_db,
        csss,
        seq=seq,
        long=True,
        force_long=True,
        residue_tolerance={'A': 'AG', 'S': 'ST', 'E': 'ED'},
        )
    assert len(confs) == 2
    assert 'Building with residue tolerances' in log


def test_csss_residue_tolerance_finds_structure(csss_db):
    """
    Test residue substitutions give fragments to a secondary structure.

    The test database has no aspartate before a proline in a strand,
    but it has a glutamate.
    """
    seq = 'EGAAGAASDPEGAAGAASS'
    csss = {str(i): {'E': 0.5, 'L': 0.5} for i in range(1, len(seq) + 1)}
    _, _, secondary, primary = aligndb(read_dictionary_from_disk(csss_db))

    def prepare(residue_tolerance):
        slice_dict = prepare_slice_dict(
            primary,
            seq,
            csss=True,
            dssp_regexes=['E', 'L'],
            secondary=secondary,
            res_tolerance=residue_tolerance,
            )
        remove_empty_keys(slice_dict)
        return remove_csss_without_fragments(
            csss,
            seq,
            slice_dict,
            residue_tolerance=residue_tolerance,
            )

    assert prepare(None)['9'] == {'L': 1.0}
    assert prepare({'D': 'DE'})['9'] == {'E': 0.5, 'L': 0.5}


@pytest.mark.parametrize(
    'csss,message',
    [
        ({'5': {'C': 1.0}}, "'C', which is not a secondary structure code"),
        ({'5': {'H': -1.0}}, 'is not a number from 0 up'),
        # the residues of chains, as `ldrs` takes
        ({'A': {'5': {'H': 1.0}}}, 'CSSS files with chains are for `idpconfgen ldrs`'),  # noqa: E501
        ],
    )
def test_build_csss_wrong_file(tmp_path, csss_db, csss, message):
    """Test a wrong CSSS file stops the build before it starts."""
    with pytest.raises(CSSSError) as err:
        _build_csss(tmp_path, csss_db, csss)
    assert message in str(err.value)
    assert not list(tmp_path.rglob('conformer_*.pdb'))
    assert not list(tmp_path.rglob('*.rpr_on_crash'))


def test_build_csss_code_not_in_db(tmp_path, csss_db_dssp):
    """Test codes the database does not have stop the build."""
    csss = {'5': {'P': 0.5, ' ': 0.5}, '6': {'P': 1.0}}
    with pytest.raises(CSSSError) as err:
        _build_csss(tmp_path, csss_db_dssp, csss)
    assert "'P' at residue(s) 5-6" in str(err.value)
    assert not list(tmp_path.rglob('conformer_*.pdb'))
    assert not list(tmp_path.rglob('*.rpr_on_crash'))


def test_build_csss_needs_dloop_off(tmp_path, csss_db):
    """Test the message tells how to use -csss."""
    csss_path = tmp_path / 'csss.json'
    csss_path.write_text(json.dumps({'5': {'H': 1.0}}))
    with pytest.raises(ValueError) as err:
        main(
            'EGAAGAASS',
            csss_db,
            custom_sampling=csss_path,
            output_folder=tmp_path / 'out',
            )
    assert '--dloop-off' in str(err.value)


def test_main_energy_thresholds_of_command_line():
    """Test `main` has the energy thresholds of the command-line."""
    parameters = inspect.signature(main).parameters
    for name in ('energy_threshold_backbone', 'energy_threshold_sidechains'):
        assert parameters[name].default == ap.get_default(name)


# a sequence with a residue before a proline (I-P) that the test database
# has only as single residue
SEQ_DRK = 'MEAIAKHDFSATADDELSFRKTQILKILNMEDDSNWYRAELDGKEGLIPSNYIEMKNHD'


@pytest.mark.parametrize(
    'kwargs',
    [
        {},
        {'residue_tolerance': {'I': 'IV', 'L': 'LI'}},
        ],
    )
def test_build_fragment_sizes_without_single_residues(
        tmp_path,
        csss_db,
        kwargs,
        ):
    """
    Test fragment sizes that do not have the size 1.

    Single residues are added to use when the larger fragments are not
    found, also for the residues before a proline. The sizes that were
    requested keep their probabilities.
    """
    folder = tmp_path / 'conformers'
    main(
        SEQ_DRK,
        csss_db,
        custom_sampling=None,
        xmer_probs=make_xmerprobs([2, 3], [1, 3]),
        nconfs=2,
        output_folder=folder,
        disable_sidechains=True,
        **kwargs,
        )
    assert len(list(folder.glob('conformer_*.pdb'))) == 2
    assert not list(folder.glob('*.rpr_on_crash'))
    log = (folder / '.idpconfgen_build.log').read_text()
    assert 'sizes of: (1, 2, 3)' in log
    assert 'probs of: (0.0, 0.25, 0.75)' in log


def test_build_dssp_db_loops_helices_strands(tmp_path, csss_db_dssp):
    """
    Test sampling loops, helices and strands in a database of DSSP codes.

    The DSSP codes are read as the reduced codes these options search for.
    """
    folder = tmp_path / 'conformers'
    main(
        'EGAAGAASSPEGAAGAASS',
        csss_db_dssp,
        custom_sampling=None,
        dhelix=True,
        dstrand=True,
        nconfs=2,
        output_folder=folder,
        disable_sidechains=True,
        )
    assert len(list(folder.glob('conformer_*.pdb'))) == 2
    log = (folder / '.idpconfgen_build.log').read_text()
    assert 'The database has DSSP codes' in log
