"""Test the commands in the documentation."""
import re
import shlex

import pytest

from idpconfgen import Path
from idpconfgen.cli import ap
from idpconfgen.components import bgeo_strategies

from . import tcommons


USAGE = Path(tcommons.project_folder, 'docs', 'usage.rst')


def read_commands(path):
    """Read the `idpconfgen` commands in the code blocks of a file."""
    text = path.read_text().replace('\\\n', ' ')
    commands = re.findall(r'^ {4}idpconfgen +(\S.*)$', text, flags=re.M)
    return [re.sub(r'\s+', ' ', command).strip() for command in commands]


COMMANDS = read_commands(USAGE)


def test_read_commands():
    """Test commands are found."""
    names = {command.split()[0] for command in COMMANDS}
    assert {'stats', 'search', 'merge', 'sscalc', 'sethpc'} <= names


@pytest.mark.parametrize(
    'command',
    [command for command in COMMANDS if command != '-h'],
    )
def test_usage_commands(command, tmp_path, monkeypatch):
    """Test the options of the commands exist and have the values they need."""
    # files that are read with the arguments
    monkeypatch.chdir(tmp_path)
    Path('drksh3.fasta').write_text('>A\nMEAIKHD\n')
    monkeypatch.setattr(bgeo_strategies, 'has_int2cart', True)

    ap.parse_args(shlex.split(command))
