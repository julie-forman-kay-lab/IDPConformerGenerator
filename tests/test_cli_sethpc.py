"""Test cli sethpc."""
import json
import os
import subprocess
import sys

import pytest

from idpconfgen import Path
from idpconfgen.cli import ap
from idpconfgen.cli_build import ap as build_ap
from idpconfgen.cli_sethpc import BUILD_OPTIONS


JOB = [
    'sethpc',
    '--account', 'def-user',
    '--job-name', 'drk',
    '--time-per-node', '0-10:00:00',
    '-des', 'jobs',
    ]

# saves the arguments it receives
FAKE_IDPCONFGEN = """#!{python}
import json, sys
with open({argv!r}, 'w') as fout:
    json.dump(sys.argv[1:], fout)
"""


@pytest.fixture(autouse=True)
def in_tmp_path(tmp_path, monkeypatch):
    """Run in a temporary folder, where the log files are written."""
    monkeypatch.chdir(tmp_path)


@pytest.fixture
def run_job(tmp_path):
    """
    Return a function that runs a job file with bash.

    The function returns the arguments the job gives to `idpconfgen build`.
    The home folder has the environment of the installation instructions,
    where `idpconfgen` is replaced by a script that saves its arguments.
    """
    home = Path(tmp_path, 'home')
    env_bin = Path(home, 'idpcgenv', 'bin')
    env_bin.mkdir(parents=True)
    Path(env_bin, 'activate').write_text(f'PATH="{env_bin}:$PATH"\n')

    argv = Path(tmp_path, 'argv.json')
    exe = Path(env_bin, 'idpconfgen')
    exe.write_text(FAKE_IDPCONFGEN.format(python=sys.executable, argv=str(argv)))  # noqa: E501
    exe.chmod(0o755)

    module = Path(env_bin, 'module')
    module.write_text('#!/bin/sh\n')
    module.chmod(0o755)

    def run(path):
        result = subprocess.run(
            ['bash', str(path)],
            env={'HOME': str(home), 'PATH': f'{env_bin}:{os.environ["PATH"]}'},
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            universal_newlines=True,
            )
        assert result.returncode == 0
        assert result.stderr == ''
        assert 'seconds elapsed to process: ' in result.stdout
        subcommand, *args = json.loads(argv.read_text())
        assert subcommand == 'build'
        return args

    return run


def sethpc(*args):
    """Run `idpconfgen sethpc`."""
    cmd = ap.parse_args([*JOB, *args])
    cmd.func(**vars(cmd))


def test_build_options():
    """Test all options of `build` are options `build` has."""
    options = set(build_ap._option_string_actions)
    assert set(BUILD_OPTIONS.values()) <= options
    # one for each of the options but help
    assert len(BUILD_OPTIONS) == len(build_ap._actions) - 1


@pytest.mark.parametrize(
    'args',
    [
        [],
        ['--dloop-off', '--dany', '-dsd', '-of', 'out'],
        ['-csss', 'csss.json', '--bgeo-strategy', 'fixed', '-of', 'out'],
        ['-edss50', '5', '3', '-of', 'out'],
        ['-urestol', '{"A": "AG", "S": "ST"}', '-of', 'out'],
        ['--duser', 'L+', "[HG]'$HOME *", '--dloop-off', '-of', 'my out'],
        ['--long', '--long-ranges', '1-10,11-20,', '-of', 'out'],
        ['-et', 'whole', '-etbb', '-10', '-etss', '1.5', '-of', 'out'],
        ['-scm', 'mcsce', '--mcsce-n_trials', '64', '--mcsce-mode', 'exhaustive'],  # noqa: E501
        ],
    )
def test_job_file_runs_build(run_job, args):
    """Test the job gives to `build` the same options given to `sethpc`."""
    args = ['-db', 'my $db (1).json', '-seq', 'MEAIKHD', '-nc', '7', *args]
    sethpc(*args, '-rs', '3', '-n', '5', '--ntasks-per-node', '16')

    received = vars(build_ap.parse_args(run_job('jobs/drk_rs3.sh')))

    expected = vars(build_ap.parse_args([*args, '-rs', '3', '-n', '16']))
    # the output folder is always given, not to mix the output of the jobs
    expected['output_folder'] = (expected['output_folder'] or 'drk') + '_rs3'
    assert received == expected


def test_fasta_file_and_xmer_probs(run_job):
    """Test paths to files are given to the job, and not their content."""
    Path('seq.fasta').write_text('>A\nMEAIKHD\n')
    Path('xmers.col').write_text('1 1\n2 3\n')
    sethpc('-db', 'db.json', '-seq', 'seq.fasta', '-xp', 'xmers.col')

    args = run_job('jobs/drk_rs0.sh')
    assert args[args.index('--input_seq') + 1] == 'seq.fasta'
    assert args[args.index('--xmer-probs') + 1] == 'xmers.col'


@pytest.mark.parametrize(
    'folder,expected',
    [
        (['-of', 'out'], 'out'),
        ([], 'drk'),
        ],
    )
def test_multiple_nodes(run_job, folder, expected):
    """Test each node has its seed, output folder, and conformers."""
    sethpc('-db', 'db.json', '-seq', 'AAA', '-nc', '11', '-rs', '5', '--nodes', '3', *folder)  # noqa: E501

    jobs = [
        build_ap.parse_args(run_job(f'jobs/drk_rs{seed}.sh'))
        for seed in (5, 6, 7)
        ]
    assert [job.random_seed for job in jobs] == [5, 6, 7]
    assert [job.nconfs for job in jobs] == [3, 3, 5]
    assert [job.output_folder for job in jobs] == [
        f'{expected}_rs5',
        f'{expected}_rs6',
        f'{expected}_rs7',
        ]
    assert Path('jobs/run_drk_all.sh').read_text().splitlines() == [
        '#!/bin/bash',
        'sbatch drk_rs5.sh',
        'sbatch drk_rs6.sh',
        'sbatch drk_rs7.sh',
        ]


def test_no_trailing_spaces():
    """Test there is nothing after the backslashes."""
    sethpc('-db', 'db.json', '-seq', 'AAA')
    lines = Path('jobs/drk_rs0.sh').read_text().splitlines()
    assert any(line.endswith(' \\') for line in lines)
    assert not any(line != line.rstrip() for line in lines)


def test_residue_tolerance_options_are_exclusive():
    """Test `-urestol` and `-edss50` cannot be used together, as in `build`."""
    with pytest.raises(SystemExit):
        sethpc('-db', 'db.json', '-seq', 'AAA', '-edss50', '5', '-urestol', '{"A": "AG"}')  # noqa: E501
