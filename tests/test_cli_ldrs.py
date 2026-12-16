"""Test the Linker-IDR loop-closure options of cli_ldrs."""
import json
import math
import os
import time

import numpy as np
import pytest

from idpconfgen import cli_ldrs
from idpconfgen.core.exceptions import CSSSError, IDPConfGenException
from idpconfgen.ldrs_helper import (
    find_junctions,
    half_backbone,
    junction_runs,
    long_idr_ranges,
    prepare_ccd_context,
    split_long_idr,
    )
from idpconfgen.libs import libccd
from idpconfgen.libs.libcalc import calc_torsion_angles
from idpconfgen.libs.libio import extract_from_tar
from idpconfgen.libs.libstructure import (
    Structure,
    col_name,
    col_resSeq,
    cols_coords,
    )

from .tcommons import data_folder, idp_db_test


BASE = '-db db.json -seq EGAAGAASS -fld fld.pdb'


def test_loop_closure_defaults():
    """Test ccd is the default method."""
    args = vars(cli_ldrs.ap.parse_args(BASE.split()))
    assert args['loop_closure'] == 'ccd'
    assert args['ccd_max_trials'] == 100
    assert cli_ldrs.LOOP_CLOSURE_METHODS[0] == 'ccd'


@pytest.mark.parametrize('method', cli_ldrs.LOOP_CLOSURE_METHODS)
def test_loop_closure_arguments(method):
    """Test both methods and the ccd budget parse."""
    cmd = f'{BASE} --loop-closure {method} --ccd-max-trials 7'
    args = vars(cli_ldrs.ap.parse_args(cmd.split()))
    assert args['loop_closure'] == method
    assert args['ccd_max_trials'] == 7


@pytest.mark.parametrize(
    'option',
    ['--loop-closure kic', '--ccd-solver dls'],
    )
def test_loop_closure_invalid_choice(option):
    """Test unknown methods and the removed solver option are refused."""
    with pytest.raises(SystemExit):
        cli_ldrs.ap.parse_args(f'{BASE} {option}'.split())


def test_main_refuses_unknown_methods():
    """Test main validates the method before doing any work."""
    with pytest.raises(ValueError):
        cli_ldrs.main('seq.fasta', 'db.json', folded_structure='f.pdb', loop_closure='kic')  # noqa: E501


def test_new_junctions():
    """Test every pair of halves is searched once as rounds add halves."""
    structure = Structure(data_folder / 'EXPL_A.pdb')
    structure.build()
    rows = structure.data_array
    resseq = rows[:, col_resSeq].astype(int)
    rows = rows[resseq <= 13]
    rows[:, col_resSeq] = (rows[:, col_resSeq].astype(int) - 3).astype(str)
    native = half_backbone(rows, 10)
    seen = set()
    sizes = [(2, 2), (4, 3), (4, 5), (6, 5)]
    previous = (0, 0)
    for n_c, n_n in sizes:
        found = cli_ldrs._new_junctions(
            np.repeat(native[None], n_c, axis=0),
            np.repeat(native[None], n_n, axis=0),
            *previous,
            )
        for row in map(tuple, found.tolist()):
            assert row not in seen
            seen.add(row)
        previous = (n_c, n_n)
    # the native chain meets itself at every residue
    assert len(seen) == 6 * 5 * 9


def _join_setup(tmp_path, monkeypatch):
    """Set up a Linker-IDR between EXPL_A residues 6 and 15, native halves."""
    from idpconfgen.core.build_definitions import forcefields
    from idpconfgen.libs.libbuild import init_conflabels, init_confmasks
    from idpconfgen.libs.libparse import remap_sequence
    structure = Structure(data_folder / 'EXPL_A.pdb')
    structure.build()
    rows = structure.data_array
    resseq = rows[:, col_resSeq].astype(int)
    seq = 'AYIAKQRQISFVKSHF'[1:13]  # residues 5 to 16
    template = rows[(resseq <= 6) | (resseq >= 15)]
    context = prepare_ccd_context(template, template, 6, 15)
    topology = forcefields['Amberff14SB'](add_OXT=True, add_Nterminal_H=True)
    for name, sequence in (('ALL_ATOM', seq), ('TEMPLATE', remap_sequence(seq))):  # noqa: E501
        labels = init_conflabels(sequence, topology.atom_names)
        monkeypatch.setattr(cli_ldrs, f'{name}_LABELS', labels)
        monkeypatch.setattr(cli_ldrs, f'{name}_MASKS', init_confmasks(labels.atom_labels))  # noqa: E501
    monkeypatch.setattr(cli_ldrs, 'ALL_ATOM_EFUNC', None)
    monkeypatch.setattr(cli_ldrs, 'ENERGYLOGSAVER', _NoLog())
    finisher = cli_ldrs._LoopFinisher(
        seq,
        context,
        rebuilt=True,
        max_clash=1000,
        disable_sidechains=True,
        )
    monkeypatch.setattr(cli_ldrs, '_JOIN', {
        'finisher': finisher,
        'folder': tmp_path,
        'max_clash': 40,
        'tolerance': 0.4,
        })
    loop_rows = rows[(resseq >= 5) & (resseq <= 16)]
    loop_rows[:, col_resSeq] = (loop_rows[:, col_resSeq].astype(int) - 4).astype(str)  # noqa: E501

    def half(name):
        return {
            'name': name,
            'backbone': half_backbone(loop_rows, 12),
            'hterm': np.full((3, 3), np.nan),
            'oxt': np.full(3, np.nan),
            }
    return half('c'), half('n')


def test_join_halves(tmp_path, monkeypatch):
    """Test one loop per run of junctions, in the new peptide plane."""
    c_half, n_half = _join_setup(tmp_path, monkeypatch)
    found = find_junctions(c_half['backbone'][None], n_half['backbone'][None])  # noqa: E501
    assert junction_runs(found) == {(0, 0): [list(range(1, 12))]}
    out = cli_ldrs._join_halves([(c_half, n_half, [[4, 5, 6], [9]])])
    assert out == {'written': 2, 'tried': 2, 'reasons': {}}
    assert sorted(p.name for p in tmp_path.glob('*.pdb')) == ['c+n_j4.pdb', 'c+n_j9.pdb']  # noqa: E501
    loop = Structure(tmp_path / 'c+n_j4.pdb')
    loop.build()
    rows = loop.data_array
    numbers = rows[:, col_resSeq].astype(int)
    assert sorted(set(numbers)) == list(range(1, 13))

    def xyz(residue, atom):
        return rows[(numbers == residue) & (rows[:, col_name] == atom)][0, cols_coords].astype(float)  # noqa: E501

    c, o, ca, n = xyz(4, 'C'), xyz(4, 'O'), xyz(4, 'CA'), xyz(5, 'N')
    normal = np.cross(ca - c, n - c)
    assert abs(np.dot(normal / np.linalg.norm(normal), o - c)) < 5e-3


def test_join_halves_overlap(tmp_path, monkeypatch):
    """Test halves that overlap across the junction are not joined."""
    c_half, n_half = _join_setup(tmp_path, monkeypatch)
    n_half['backbone'] = n_half['backbone'].copy()
    n_half['backbone'][8] = c_half['backbone'][2] + 0.2
    out = cli_ldrs._join_halves([(c_half, n_half, [[5]])])
    assert out == {'written': 0, 'tried': 1, 'reasons': {'halves_overlap': 1}}  # noqa: E501
    assert not list(tmp_path.glob('*.pdb'))


def test_conformer_generator_stop(monkeypatch):
    """Test a conformer is yielded where `stop` ends it."""
    from idpconfgen.core.build_definitions import forcefields
    seq = 'A' * 12
    for name in cli_ldrs._SEQUENCE_GLOBALS:
        monkeypatch.setattr(cli_ldrs, name, getattr(cli_ldrs, name))
    cli_ldrs.populate_globals(input_seq=seq, forcefield=forcefields['Amberff14SB'])  # noqa: E501

    def extended(nres, cres):
        return 'A' * nres, np.tile(np.radians((180.0, -120.0, 130.0)), nres)

    def stop(backbone):
        return np.count_nonzero(np.isfinite(backbone[2::3, 0])) >= 4

    with pytest.raises(ValueError):
        next(cli_ldrs.conformer_generator(input_seq=seq, disable_sidechains=False, stop=stop))  # noqa: E501
    for limit in (stop, None):
        builder = cli_ldrs.conformer_generator(
            input_seq=seq,
            generative_function=extended,
            disable_sidechains=True,
            stop=limit,
            )
        labels, numbers, _ = next(builder)
        _energy, coords = next(builder)
        ca = coords[labels == 'CA']
        built = int(np.count_nonzero(np.isfinite(ca[:, 0])))
        if limit is None:
            assert built == 12
        else:
            assert 4 <= built < 12
            assert np.all(np.isnan(ca[built:]))
            assert np.isnan(coords[labels == 'OXT']).all()


def test_half_seeds():
    """Test every round and side of next_seeker has seeds of its own."""
    assert cli_ldrs._half_seeds(7, 0, 0, 3) == [7, 8, 9]
    seeds = [
        seed
        for round_ in range(4)
        for side in (0, 1)
        for seed in cli_ldrs._half_seeds(7, round_, side, 3)
        ]
    assert len(set(seeds)) == len(seeds) == 24


def test_quiet_stdout(capfd):
    """Test writes to the stdout descriptor are dropped, then restored."""
    with cli_ldrs._quiet_stdout():
        os.write(1, b'hidden\n')
    os.write(1, b'shown\n')
    assert capfd.readouterr().out == 'shown\n'


def _helix(size):
    """N, CA, C, O of an ideal helix (NeRF, as in test_libccd)."""
    def place(a, b, c, bond, angle, torsion):
        bc = (c - b) / np.linalg.norm(c - b)
        n = np.cross(b - a, bc)
        n /= np.linalg.norm(n)
        m = np.cross(n, bc)
        return c + bond * (
            -math.cos(angle) * bc
            + math.sin(angle) * (math.cos(torsion) * m + math.sin(torsion) * n)  # noqa: E501
            )
    phi, psi, omega = (math.radians(x) for x in (-60.0, -45.0, 180.0))
    X = np.zeros((size, 4, 3))
    X[0, 1] = (1.458, 0, 0)
    angle = math.radians(111.2)
    X[0, 2] = X[0, 1] + 1.525 * np.array([-math.cos(angle), math.sin(angle), 0])  # noqa: E501
    for i in range(1, size):
        X[i, 0] = place(*X[i - 1, :3], 1.329, math.radians(116.2), psi)
        X[i, 1] = place(X[i - 1, 1], X[i - 1, 2], X[i, 0], 1.458, math.radians(121.7), omega)  # noqa: E501
        X[i, 2] = place(X[i - 1, 2], X[i, 0], X[i, 1], 1.525, math.radians(111.2), phi)  # noqa: E501
    for i in range(size):
        X[i, 3] = place(*X[i, :3], 1.231, math.radians(120.8), psi + math.pi)  # noqa: E501
    return X


def test_faspr_in_context():
    """Test FASPR packs a loop next to template residues it then drops."""
    pytest.importorskip('idpcpp')
    from scipy.spatial import cKDTree

    from idpconfgen.core.build_definitions import forcefields
    from idpconfgen.libs.libbuild import init_conflabels, init_confmasks
    loop_seq = 'AKLWEA'
    chain = _helix(12)
    loop = chain[:6]
    context_bb = chain[8:]  # a later part of the helix as neighbours
    packing = {
        'sequence': 'FYLR',
        'backbone': context_bb,
        'atoms': context_bb.reshape(-1, 3),
        'owner': np.repeat(np.arange(4), 4),
        }
    packing['tree'] = cKDTree(packing['atoms'])
    topology = forcefields['Amberff14SB'](add_OXT=True, add_Nterminal_H=True)
    labels = init_conflabels(loop_seq, topology.atom_names)
    masks = init_confmasks(labels.atom_labels)
    n_heavy = len(masks.non_Hs_non_OXT)
    packed = cli_ldrs._faspr_in_context(loop, loop_seq, packing, 2, 3, n_heavy)  # noqa: E501
    assert packed.shape == (n_heavy, 3)
    assert np.all(np.isfinite(packed))
    heavy_labels = labels.atom_labels[masks.non_Hs_non_OXT]
    heavy_res = labels.res_nums[masks.non_Hs_non_OXT]
    # the backbone given is kept and side chains hang on their residues
    for k, (name, res) in enumerate(zip(heavy_labels, heavy_res)):
        if name in ('N', 'CA', 'C', 'O'):
            atom = ('N', 'CA', 'C', 'O').index(name)
            assert np.allclose(packed[k], loop[res - 1, atom], atol=1e-3)
        elif name == 'CB':
            ca = loop[res - 1, 1]
            assert 1.4 < np.linalg.norm(packed[k] - ca) < 1.65
    # without neighbours in reach, the loop is packed alone
    far = dict(packing, tree=cKDTree(packing['atoms'] + 1000.0))
    alone = cli_ldrs._faspr_in_context(loop, loop_seq, far, 2, 3, n_heavy)
    assert alone.shape == (n_heavy, 3)


def _write_loop(path, offset):
    """Write an 8-residue C-alpha trace whose IDR residues move by `offset`."""
    lines = []
    for r in range(1, 9):
        x = 3.8 * r + (offset if 3 <= r <= 6 else 0.0)
        lines.append(
            f'ATOM  {r:5d}  CA  ALA A{r:4d}    '
            f'{x:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.00           C'
            )
    path.write_text('\n'.join(lines) + '\n')


def _close_with(plan, tmp_path, monkeypatch, nconfs=3, trials=1):
    """Run `_close_linker_ccd` with loops given by `plan(round)`."""
    rounds = []

    def build(task, *, output_folder, conformer_name, **kwargs):
        worker, quota, _seed, round_, needed = task
        assert quota == needed  # one worker
        offsets = plan(round_)[:quota]
        loops = []
        for n, offset in enumerate(offsets):
            name = f'{conformer_name}_{round_}_{worker}_{n}.pdb'
            _write_loop(output_folder / name, offset)
            loops.append((n + 1, worker, name, 0.0))
        rounds.append(round_)
        return {
            'built': len(offsets),
            'trials': trials,
            'reasons': {},
            'loops': loops,
            }

    monkeypatch.setattr(cli_ldrs, '_build_ccd_loops', build)
    monkeypatch.setattr(cli_ldrs, 'ENERGYLOGSAVER', _NoLog())
    cli_ldrs._close_linker_ccd(
        'GGAAAAGG',
        index=0,
        ccd_context={},
        ccd_params=libccd.CCDParameters(),
        rama=None,
        output_folder=tmp_path,
        conformer_name='loop',
        nconfs=nconfs,
        ncores=1,
        random_seed=0,
        max_trials=1,
        max_clash=40,
        tolerance=0.4,
        report_folder=tmp_path,
        )
    return rounds, sorted(path.name for path in tmp_path.glob('*.pdb'))


def test_close_linker_ccd_keeps_closing(tmp_path, monkeypatch):
    """Test rounds go on after one closes nothing, until all are built."""
    plan = {0: [0.0], 1: [], 2: [5.0, 10.0]}
    rounds, files = _close_with(plan.get, tmp_path, monkeypatch)
    assert rounds == [0, 1, 2]
    assert len(files) == 3


def test_close_linker_ccd_repeats(tmp_path, monkeypatch):
    """Test repeated loops are deleted, and ldrs stops if only repeats come."""
    rounds, files = _close_with(lambda r: [0.0, 0.1, 0.2], tmp_path, monkeypatch)  # noqa: E501
    assert rounds == list(range(cli_ldrs.LOOP_STALL_ROUNDS + 1))
    assert files == ['loop_0_0_0.pdb']


def test_close_linker_ccd_stalls(tmp_path, monkeypatch):
    """Test rounds that close nothing new end the search with a warning."""
    rounds, files = _close_with(
        lambda r: [0.0] if r == 0 else [],
        tmp_path,
        monkeypatch,
        )
    assert rounds == list(range(cli_ldrs.LOOP_STALL_ROUNDS + 1))
    assert files == ['loop_0_0_0.pdb']


def test_close_linker_ccd_no_loop(tmp_path, monkeypatch):
    """Test rounds that never close a loop stop ldrs."""
    seen = []

    def plan(round_):
        seen.append(round_)
        return []

    with pytest.raises(IDPConfGenException):
        _close_with(plan, tmp_path, monkeypatch)
    assert seen == list(range(cli_ldrs.LOOP_STALL_ROUNDS))


def test_close_linker_ccd_first_loop_in_a_later_round(tmp_path, monkeypatch):
    """Test first rounds without a loop do not stop ldrs."""
    plan = {3: [0.0, 5.0, 10.0]}
    rounds, files = _close_with(
        lambda r: plan.get(r, []),
        tmp_path,
        monkeypatch,
        )
    assert rounds == [0, 1, 2, 3]
    assert len(files) == 3


def test_close_linker_ccd_budget(tmp_path, monkeypatch):
    """Test ldrs stops once the backbones for all conformers are spent."""
    seen = []

    def plan(round_):
        seen.append(round_)
        return []

    # `max_trials` is 1: 7 conformers allow 7 backbones without a loop
    with pytest.raises(IDPConfGenException):
        _close_with(plan, tmp_path, monkeypatch, nconfs=7, trials=4)
    assert seen == [0, 1]


class _FakeMasks:
    """Atom masks of a two-residue conformer of 11 atoms."""

    bb4 = np.arange(8)
    cterm = np.array([8])
    Hterm = np.array([9, 10])


class _FakeFinisher:
    """Accept every closed loop and write it as a C-alpha trace."""

    bb_env = None

    def __init__(self, *args, **kwargs):
        pass

    def finish(self, backbone, hterm, oxt):
        # the energy tells the seed and trial number of the loop
        return backbone, backbone[0, 0, 0]

    def write(self, all_atom, path):
        # distinct loops: seed and trial number are in the coordinates
        seed, trial = divmod(int(all_atom[0, 0, 0]), 1000)
        _write_loop(path, 5.0 * trial + 60.0 * (seed % 10))


def _schedule(tmp_path, monkeypatch, closes, delays, nconfs, ncores):
    """
    Run `_close_linker_ccd` on fake backbones.

    Backbone `trial` of the worker with seed `seed` closes if `trial` is
    in ``closes[seed]``; the worker waits ``delays[seed]`` seconds at
    every backbone.
    """
    def fake_generator(*, random_seed=0, **kwargs):
        yield None
        trial = 0
        while True:
            trial += 1
            yield 0.0, np.full((11, 3), 1000.0 * random_seed + trial)

    def fake_close_loop(backbone, sequence, lower, upper, **kwargs):
        seed, trial = divmod(int(backbone[0, 0, 0]), 1000)
        time.sleep(delays.get(seed, 0.0))
        return libccd.CCDResult(
            trial in closes.get(seed, ()),
            'final_endpoint',
            backbone=backbone,
            extra=kwargs['extra'],
            rotation=np.eye(3),
            translation=np.zeros(3),
            stats={},
            )

    monkeypatch.setattr(cli_ldrs, 'conformer_generator', fake_generator)
    monkeypatch.setattr(libccd, 'close_loop', fake_close_loop)
    monkeypatch.setattr(cli_ldrs, '_LoopFinisher', _FakeFinisher)
    monkeypatch.setattr(cli_ldrs, 'ALL_ATOM_MASKS', _FakeMasks)
    energy_log = _NoLog()
    monkeypatch.setattr(cli_ldrs, 'ENERGYLOGSAVER', energy_log)
    cli_ldrs._close_linker_ccd(
        'AA',
        index=0,
        ccd_context={'lower_anchor': None, 'upper_anchor': None},
        ccd_params=libccd.CCDParameters(),
        rama=None,
        output_folder=tmp_path,
        conformer_name='loop',
        nconfs=nconfs,
        ncores=ncores,
        random_seed=0,
        max_trials=10,
        max_clash=40,
        tolerance=0.4,
        report_folder=tmp_path,
        )
    files = sorted(path.name for path in tmp_path.glob('*.pdb'))
    # the energies logged are those of the loops kept
    assert sorted(name for name, _energy in energy_log.saved) == files
    return files


def test_ccd_round_one_worker(tmp_path, monkeypatch, caplog):
    """Test one worker closes the loops needed and stops."""
    closes = {0: {3, 5, 6}}
    files = _schedule(tmp_path, monkeypatch, closes, {}, nconfs=2, ncores=1)
    assert files == ['loop_0_0_1.pdb', 'loop_0_0_2.pdb']
    assert '2/2 distinct from 5 backbones' in caplog.text


@pytest.mark.parametrize('delays', [{0: 0.0, 1: 0.05}, {0: 0.05, 1: 0.0}])
def test_ccd_round_keeps_first_loops(tmp_path, monkeypatch, delays):
    """Test a round keeps its first loops by trial, whoever is faster."""
    # worker 1 closes both loops needed at its trials 2 and 3; the loop of
    # worker 0, at trial 5, is not needed, closed or not
    closes = {0: {5}, 1: {2, 3}}
    files = _schedule(tmp_path, monkeypatch, closes, delays, nconfs=2, ncores=2)  # noqa: E501
    assert files == ['loop_0_1_1.pdb', 'loop_0_1_2.pdb']
    saved = cli_ldrs.ENERGYLOGSAVER.saved
    assert saved == [('loop_0_1_1.pdb', 1002.0), ('loop_0_1_2.pdb', 1003.0)]


def test_ccd_round_more_cores_than_loops(tmp_path, monkeypatch):
    """Test every core works on a round that needs a single loop."""
    # worker 2 is the only one to close a loop in its 10 backbones
    closes = {2: {4}}
    files = _schedule(tmp_path, monkeypatch, closes, {}, nconfs=1, ncores=3)
    assert files == ['loop_0_2_1.pdb']


def test_add_sampling_prepares_a_sequence_once(monkeypatch):
    """Test chains with the same IDR sequences share their tables."""
    from idpconfgen.components.xmer_probs import prepare_xmer_probs
    searched = []

    def fake_slices(primary, seq, **kwargs):
        searched.append(seq)
        return {1: {'A': [slice(0, 1)]}}

    monkeypatch.setattr(cli_ldrs, 'prepare_slice_dict', fake_slices)
    monkeypatch.setattr(cli_ldrs, 'get_adjacent_angles', lambda *a, **k: object())  # noqa: E501
    options = dict(
        cache={},
        prepared={},
        primary='A',
        secondary='L',
        dssp_regexes=['L'],
        xmer_probs=prepare_xmer_probs(None),
        residue_tolerance=None,
        bgeo_strategy='fixed',
        ncores=1,
        )
    tables = []
    for _chain in range(2):
        # `main` starts these lists again for every chain
        for name in ('SLICEDICT_XMERS', 'XMERPROBS', 'GET_ADJ'):
            monkeypatch.setattr(cli_ldrs, name, [])
        assert cli_ldrs._add_sampling('AAA', **options) == 0
        assert cli_ldrs._add_sampling('AGA', **options) == 1
        tables.append((cli_ldrs.SLICEDICT_XMERS, cli_ldrs.GET_ADJ))
    assert searched == ['AAA', 'AGA']
    for k in range(2):
        assert tables[0][0][k] is tables[1][0][k]
        assert tables[0][1][k] is tables[1][1][k]
    # without `prepared` the database is searched again
    del options['prepared']
    cli_ldrs._add_sampling('AAA', **options)
    assert searched == ['AAA', 'AGA', 'AAA']


def test_csss_argument():
    """Test the CSSS file is given as in `build`."""
    args = vars(cli_ldrs.ap.parse_args(BASE.split()))
    assert args['custom_sampling'] is None
    for flag in ('-csss', '--custom-sampling'):
        cmd = f'{BASE} --dloop-off {flag} csss.json'
        args = vars(cli_ldrs.ap.parse_args(cmd.split()))
        assert args['custom_sampling'] == 'csss.json'


@pytest.mark.parametrize(
    'options,dloop_off_hint',
    [
        ({}, True),
        ({'dhelix': True}, False),
        ({'dloop_off': True, 'dany': True}, False),
        ({'dloop_off': True, 'duser': ['L+']}, False),
        ],
    )
def test_main_csss_is_a_sampling_option(tmp_path, options, dloop_off_hint):
    """Test CSSS cannot be given with the other sampling options."""
    with pytest.raises(ValueError) as err:
        cli_ldrs.main(
            'seq.fasta',
            'db.json',
            folded_structure='f.pdb',
            custom_sampling='csss.json',
            output_folder=tmp_path,
            **options,
            )
    assert 'custom_sampling are mutually exclusive' in str(err.value)
    assert ('Add `--dloop-off` to use `-csss`' in str(err.value)) is dloop_off_hint  # noqa: E501
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize(
    'content,message',
    [
        ({'5': {'C': 1.0}}, "'C', which is not a secondary structure code"),
        ({'A': {'5': {'H': -1.0}}}, "chain 'A': residue 5, code 'H'"),
        ],
    )
def test_main_csss_wrong_file(tmp_path, content, message):
    """Test a wrong CSSS file stops `main` before it reads the template."""
    path = tmp_path / 'csss.json'
    path.write_text(json.dumps(content))
    with pytest.raises(CSSSError) as err:
        cli_ldrs.main(
            'MAAGS',
            'no_database.json',
            folded_structure='no_template.pdb',
            custom_sampling=path,
            dloop_off=True,
            output_folder=tmp_path / 'out',
            )
    assert message in str(err.value)


def test_main_csss(tmp_path):
    """
    Test IDRs are built on a template with CSSS.

    EXPL_A has the residues 4 to 19 of the sequence: an N-IDR of 3
    residues and a C-IDR of 8 residues are built, each with the two
    folded residues next to it. Helix is asked for residues 21 to 26.
    """
    db_path = extract_from_tar(idp_db_test, ext='.json', output=tmp_path)[0]
    seq = 'MSE' + 'AYIAKQRQISFVKSHF' + 'GSEEAAKK'
    csss = {str(i): {'H': 1.0} for i in range(21, 27)}
    # residues of the folded domain and after the end of the sequence
    csss.update({'10': {'E': 1.0}, '40': {'H': 1.0}})
    csss_path = tmp_path / 'csss.json'
    csss_path.write_text(json.dumps(csss))
    folder = tmp_path / 'ldrs'
    cli_ldrs.main(
        seq,
        db_path,
        folded_structure=str(data_folder / 'EXPL_A.pdb'),
        custom_sampling=csss_path,
        dloop_off=True,
        nconfs=2,
        ncores=1,
        disable_sidechains=True,
        output_folder=folder,
        )
    log = (folder / '.idpconfgen_ldrs.log').read_text()
    assert 'Using the CSSS file for residue(s) 21-26.' in log
    assert 'Residue(s) 1-5, 18-20, 27 are not in the CSSS file' in log
    assert 'Residue(s) 10 of the CSSS file are not built' in log
    assert 'WARNING: the CSSS file has residue(s) 40' in log

    files = sorted(folder.glob('conformer_*.pdb'))
    assert len(files) == 2
    helix = []
    for path in files:
        structure = Structure(path)
        structure.build()
        rows = structure.data_array
        resseq = rows[:, col_resSeq].astype(int)
        assert sorted(set(resseq)) == list(range(1, len(seq) + 1))
        backbone = rows[np.isin(rows[:, col_name], ('N', 'CA', 'C'))]
        torsions = np.degrees(calc_torsion_angles(
            backbone[:, cols_coords].astype(float),
            ))
        # psi of residue i is torsions[3 * (i - 1)], phi of residue i is
        # torsions[3 * (i - 1) - 1]; residues 22 to 25
        for i in range(22, 26):
            phi, psi = torsions[3 * (i - 1) - 1], torsions[3 * (i - 1)]
            helix.append(-100 <= phi <= -30 and -80 <= psi <= -5)
    assert sum(helix) >= len(helix) / 2


def _csss_sampling_options(monkeypatch, searched, samplers):
    """Options of `_add_sampling` on a database made by hand."""
    from idpconfgen.components.xmer_probs import prepare_xmer_probs

    def fake_slices(primary, seq, csss=False, dssp_regexes=None, **kwargs):
        searched.append((seq, csss, tuple(dssp_regexes)))
        # all the residues have helix fragments, only A has strand ones
        return {
            1: {
                aa: {'H': [slice(0, 1)], 'E': [slice(1, 2)] * (aa == 'A')}
                for aa in set(seq)
                },
            }

    def fake_get_adjacent_angles(*args, csss=None, **kwargs):
        samplers.append(csss)
        return object()

    monkeypatch.setattr(cli_ldrs, 'prepare_slice_dict', fake_slices)
    monkeypatch.setattr(cli_ldrs, 'get_adjacent_angles', fake_get_adjacent_angles)  # noqa: E501
    for name in ('SLICEDICT_XMERS', 'XMERPROBS', 'GET_ADJ'):
        monkeypatch.setattr(cli_ldrs, name, [])
    return dict(
        cache={},
        prepared={},
        primary='AG',
        secondary='HE',
        dssp_regexes=['E', 'H'],
        xmer_probs=prepare_xmer_probs(None),
        residue_tolerance=None,
        bgeo_strategy='fixed',
        ncores=1,
        )


def test_add_sampling_csss(monkeypatch):
    """Test the sampler of an IDR is prepared with its CSSS."""
    searched, samplers = [], []
    options = _csss_sampling_options(monkeypatch, searched, samplers)
    csss = {
        '1': {'H': 0.5, 'E': 0.5},
        '2': {'H': 0.5, 'E': 0.5},
        '3': {'E': 1.0},
        }
    assert cli_ldrs._add_sampling('AGA', csss=csss, first_residue=7, **options) == 0  # noqa: E501
    # the slices are searched by secondary structure
    assert searched == [('AGA', True, ('E', 'H'))]
    # the database has no G in a strand: its probability goes to the helix
    assert samplers == [{
        '1': {'H': 0.5, 'E': 0.5},
        '2': {'H': 1.0},
        '3': {'E': 1.0},
        }]
    # the CSSS given is not changed
    assert csss['2'] == {'H': 0.5, 'E': 0.5}

    # without CSSS, as before
    assert cli_ldrs._add_sampling('AGA', **options) == 1
    assert searched[-1] == ('AGA', False, ('E', 'H'))
    assert samplers[-1] is None


def test_add_sampling_csss_no_fragments(monkeypatch):
    """Test the residue is told with its number in the whole sequence."""
    options = _csss_sampling_options(monkeypatch, [], [])
    csss = {'1': {'H': 1.0}, '2': {'E': 1.0}, '3': {'E': 1.0}}
    with pytest.raises(CSSSError) as err:
        cli_ldrs._add_sampling('AGA', csss=csss, first_residue=7, **options)
    assert 'The database has no G' in str(err.value)
    assert 'residue 8' in str(err.value)


def test_add_sampling_csss_prepares_once(monkeypatch):
    """Test a sequence is prepared once for each different CSSS."""
    searched, samplers = [], []
    options = _csss_sampling_options(monkeypatch, searched, samplers)
    helix = {str(i): {'H': 1.0} for i in range(1, 4)}
    mixed = {str(i): {'H': 0.5, 'E': 0.5} for i in range(1, 4)}
    add = cli_ldrs._add_sampling
    assert add('AAA', csss=helix, first_residue=1, **options) == 0
    # the same residues of another chain, also if elsewhere in its sequence
    assert add('AAA', csss=dict(helix), first_residue=40, **options) == 1
    assert add('AAA', csss=mixed, **options) == 2
    assert add('AAA', **options) == 3
    assert add('AAA', csss=mixed, **options) == 4
    assert [s[1] for s in searched] == [True, True, False]
    assert cli_ldrs.GET_ADJ[0] is cli_ldrs.GET_ADJ[1]
    assert cli_ldrs.GET_ADJ[2] is cli_ldrs.GET_ADJ[4]
    assert len(set(map(id, cli_ldrs.GET_ADJ))) == 3
    # other secondary structures searched: prepared again
    options['dssp_regexes'] = ['H']
    add('AAA', csss=helix, **options)
    assert len(searched) == 4


@pytest.mark.parametrize('case', ['N-IDR', 'C-IDR'])
@pytest.mark.parametrize('extra', [0, 2])
def test_long_fragments_csss(monkeypatch, case, extra):
    """Test each fragment of a long IDR has the CSSS of its residues."""
    monkeypatch.setattr(cli_ldrs, '_store_fragment_globals', lambda *a, **k: None)  # noqa: E501
    seq = ''.join('ACDEFGHIKLMNPQRSTVWY'[i * 7 % 20] for i in range(331 + extra))  # noqa: E501
    # each residue of the IDR has a probability of its own
    csss = {
        str(i): {'H': i / 1000, 'L': 1 - i / 1000}
        for i in range(1, len(seq) + 1)
        }
    first_residue = 26
    added = []

    def add_sampling(part, csss=None, first_residue=1):
        added.append((part, csss, first_residue))
        return len(added) - 1

    fragments = cli_ldrs._long_fragments(
        seq,
        case,
        extra,
        add_sampling=add_sampling,
        csss=csss,
        first_residue=first_residue,
        )
    parts = split_long_idr(seq, case, extra=extra)
    assert len(parts) == 3
    assert fragments == [(part, k) for k, part in enumerate(parts)]
    assert [a[0] for a in added] == parts
    for part, part_csss, part_first in added:
        start = part_first - first_residue
        assert seq[start:start + len(part)] == part
        assert list(part_csss) == [str(i) for i in range(1, len(part) + 1)]
        for k in range(1, len(part) + 1):
            assert part_csss[str(k)] == csss[str(start + k)]
    assert [a[2] - first_residue for a in added] == [
        start for start, _stop in long_idr_ranges(len(seq), case, extra=extra)
        ]

    # without CSSS
    added.clear()
    cli_ldrs._long_fragments(seq, case, extra, add_sampling=add_sampling)
    assert [a[1] for a in added] == [None, None, None]

    # an IDR built in one piece has no fragments
    short = cli_ldrs._long_fragments(
        seq[:100],
        case,
        extra,
        add_sampling=add_sampling,
        csss=csss,
        )
    assert short is None


def test_populate_globals_reads_bgeo_library_once(monkeypatch):
    """Test the bond geometry library is read for the first IDR only."""
    from idpconfgen.core.build_definitions import forcefields
    reads = []

    def fake_read(path):
        reads.append(path)
        return {'AAA': 1}

    for name in cli_ldrs._SEQUENCE_GLOBALS:
        monkeypatch.setattr(cli_ldrs, name, getattr(cli_ldrs, name))
    for name in ('BGEO_full', 'BGEO_trimer', 'BGEO_res'):
        monkeypatch.setattr(cli_ldrs, name, {})
    monkeypatch.setattr(cli_ldrs, 'read_dictionary_from_disk', fake_read)
    monkeypatch.setattr(cli_ldrs, 'bgeo_reduce', lambda full: ({'AAA': 1}, {'AAA': 1}))  # noqa: E501
    for seq in ('AAAA', 'AGAA', 'AAAA'):
        cli_ldrs.populate_globals(input_seq=seq, forcefield=forcefields['Amberff14SB'])  # noqa: E501
        assert len(cli_ldrs.ALL_ATOM_LABELS.res_nums) > 0
    assert len(reads) == 1


class _NoLog:
    def __init__(self):
        self.saved = []

    def save(self, *args):
        self.saved.append(args)


@pytest.mark.parametrize('case', ['N-IDR', 'C-IDR'])
def test_build_long_conformers(tmp_path, monkeypatch, case):
    """Test an IDR built in fragments comes out as if built in one piece."""
    structure = Structure(data_folder / 'EXPL_A.pdb')
    structure.build()
    rows = structure.data_array
    resseq = rows[:, col_resSeq].astype(int)
    sequence = 'AYIAKQRQISFVKSHF'  # EXPL_A, residues 4 to 19
    # IDR of 10 residues with the 2 folded residues it overlaps
    if case == 'N-IDR':
        folded = 14, 19
        idr = 4, 15
        anchor = ((14, 'C'), (15, 'N'), (15, 'CA'))
    else:
        folded = 4, 9
        idr = 8, 19
        anchor = ((8, 'C'), (9, 'N'), (9, 'CA'))
    fld = Structure(data_folder / 'EXPL_A.pdb')
    fld.build()
    fld._data_array = rows[(resseq >= folded[0]) & (resseq <= folded[1])]
    fld_xyz = np.array([
        rows[(resseq == r) & (rows[:, col_name] == n)][0, cols_coords]
        for r, n in anchor
        ]).astype(float)
    seq = sequence[idr[0] - 4:idr[1] - 3]
    parts = split_long_idr(seq, case, size=5)
    assert len(parts) == 2

    def fake_generator(*, index=None, input_seq=None, random_seed=0, **kw):
        first = 4 + sequence.index(input_seq)
        sel = (resseq >= first) & (resseq < first + len(input_seq))
        piece = rows[sel]
        numbers = resseq[sel] - first + 1
        yield piece[:, col_name], numbers, None
        rng = np.random.default_rng(random_seed)
        xyz = piece[:, cols_coords].astype(float)
        while True:
            rotation, _ = np.linalg.qr(rng.normal(size=(3, 3)))
            rotation *= np.sign(np.linalg.det(rotation))
            yield 0.0, xyz @ rotation.T + rng.normal(scale=10, size=3)

    monkeypatch.setattr(cli_ldrs, 'conformer_generator', fake_generator)
    monkeypatch.setattr(cli_ldrs, 'ENERGYLOGSAVER', _NoLog())
    monkeypatch.setattr(cli_ldrs, 'FRAGMENT_GLOBALS', {0: {}, 1: {}})
    cli_ldrs.RANDOMSEEDS.put(3)
    cli_ldrs.CONF_NUMBER.put(1)
    cli_ldrs._build_long_conformers(
        fragments=[(part, key) for key, part in enumerate(parts)],
        fld_xyz=fld_xyz,
        fld_struc=fld,
        disorder_case=case,
        max_clash=10**6,
        conformer_name='conformer',
        output_folder=tmp_path,
        )
    built = Structure(tmp_path / 'conformer_1.pdb')
    built.build()
    out = built.data_array
    native = rows[(resseq >= idr[0]) & (resseq <= idr[1])]
    assert list(out[:, col_name]) == list(native[:, col_name])
    assert sorted(set(out[:, col_resSeq].astype(int))) == list(range(1, 13))
    assert np.allclose(out[:, cols_coords].astype(float), native[:, cols_coords].astype(float), atol=0.05)  # noqa: E501
