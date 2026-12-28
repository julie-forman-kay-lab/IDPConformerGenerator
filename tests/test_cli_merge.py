"""Test cli merge."""
import shutil

import pytest

from idpconfgen import Path, cli_merge
from idpconfgen.cli import ap


@pytest.fixture(autouse=True)
def in_tmp_path(tmp_path, monkeypatch):
    """Run in a temporary folder, where the log files are written."""
    monkeypatch.chdir(tmp_path)


@pytest.fixture
def source():
    """Make two subfolders which conformers have the same names."""
    folder = Path('m')
    for name in ('a', 'b'):
        add_conformers(folder, name)
    return folder


def add_conformers(source, name, num=2):
    """Add a subfolder. The text of the conformers tells where they are from."""
    folder = Path(source, name)
    folder.mkdir(parents=True)
    for i in range(1, num + 1):
        Path(folder, f'conformer_{i}.pdb').write_text(f'{name}{i}')


def run(*args):
    """Run `idpconfgen merge`."""
    cmd = ap.parse_args(['merge', *map(str, args)])
    cmd.func(**vars(cmd))


def read(folder):
    """Read the text of the conformers in a folder."""
    return {path.name: path.read_text() for path in Path(folder).glob('*.pdb')}


def subfolders(source):
    """Get the names of the subfolders."""
    return sorted(path.name for path in source.iterdir() if path.is_dir())


@pytest.mark.parametrize('destination', ['m/all', './m/b/../all/', 'out'])
def test_merge_delete(source, destination):
    """Test the merged conformers are not deleted with the subfolders."""
    # `m/b/..` does not exist after `m/b` is deleted
    output = Path(destination).resolve()
    run('-src', source, '-des', destination, '-pre', 'drk', '-del')

    merged = read(output)
    assert sorted(merged) == [f'drk_{i}.pdb' for i in range(1, 5)]
    assert sorted(merged.values()) == ['a1', 'a2', 'b1', 'b2']
    assert subfolders(source) == (['all'] if 'all' in destination else [])


def test_merge_delete_absolute_destination(source):
    """Test a relative source with an absolute destination."""
    run('-src', source, '-des', Path('m', 'all').resolve(), '-del')
    assert len(read('m/all')) == 4


def test_merge_delete_destination_inside_subfolder(source):
    """Test the subfolder that has the destination inside is not deleted."""
    run('-src', source, '-des', 'm/a/all', '-del')
    assert sorted(read('m/a/all').values()) == ['a1', 'a2', 'b1', 'b2']
    assert subfolders(source) == ['a']


def test_merge_delete_default_destination(source):
    """Test merging to the source folder."""
    run('-src', source, '-del')
    assert sorted(read(source).values()) == ['a1', 'a2', 'b1', 'b2']
    assert subfolders(source) == []


def test_merge_without_delete(source):
    """Test the subfolders are kept by default."""
    run('-src', source, '-des', 'm/all')
    assert len(read('m/all')) == 4
    assert subfolders(source) == ['a', 'all', 'b']


def test_merge_twice_to_a_subfolder(source):
    """Test conformers merged before are neither overwritten nor lost."""
    run('-src', source, '-des', 'm/all', '-del')
    before = read('m/all')

    add_conformers(source, 'c', num=3)
    run('-src', source, '-des', 'm/all', '-del')

    after = read('m/all')
    assert before.items() <= after.items()
    assert sorted(after.values()) == ['a1', 'a2', 'b1', 'b2', 'c1', 'c2', 'c3']
    assert sorted(after) == [f'conformer_{i}.pdb' for i in range(1, 8)]


def test_merge_to_a_subfolder_with_conformers(source):
    """Test conformers of the destination are not overwritten."""
    run('-src', source, '-des', 'm/a', '-del')
    assert sorted(read('m/a').values()) == ['a1', 'a2', 'b1', 'b2']
    assert subfolders(source) == ['a']


def test_merge_failed_copy_does_not_delete(source, monkeypatch):
    """Test nothing is deleted if there are conformers that were not copied."""
    def pool_function(func, items, ncores=1):
        # no multiprocessing, for the monkeypatch to have effect
        yield from map(func, items)

    copy2 = shutil.copy2

    def full_disk(src, dst):
        if Path(src).read_text() == 'b1':
            raise OSError(28, 'No space left on device')
        copy2(src, dst)

    monkeypatch.setattr(cli_merge, 'pool_function', pool_function)
    monkeypatch.setattr(cli_merge.shutil, 'copy2', full_disk)

    run('-src', source, '-des', 'm/all', '-del')
    assert subfolders(source) == ['a', 'all', 'b']
    assert sorted(read('m/b').values()) == ['b1', 'b2']


def test_get_last_number(tmp_path):
    """Test only the files with the prefix are considered."""
    assert cli_merge.get_last_number(tmp_path, 'c.f') == 0
    for name in ('c.f_2.pdb', 'c.f_10.pdb', 'caf_11.pdb', 'c.f_12.pdb.bak'):
        Path(tmp_path, name).touch()
    assert cli_merge.get_last_number(tmp_path, 'c.f') == 10
