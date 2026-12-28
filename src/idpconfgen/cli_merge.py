r"""# noqa: D205, D400, E501
Collates and re-numbers conformers within subfolders of a given folder.
Has the option to remove previous and rename current conformer files after processing.

For ex., if there are 5 subfolders filled with 100 conformers each,
copy and re-number them to make 500 conformers in the working dir. or
destination dir.

The destination can be one of the subfolders. In that case, the conformers it
already has are kept, the new ones are numbered after them, and `--delete`
does not remove it.

USAGE:
    $ idpconfgen merge --source <PATH_TO_SUBFOLDERS>
    $ idpconfgen merge \
        --source <PATH_TO_SUBFOLDERS> \
        --destination <PATH_TO_OUTPUT> \
        --prefix <CUSTOM_NAME> \
        --ncores <#> \
        --delete
"""
import argparse
import glob
import re
import shutil
from functools import partial
from pathlib import Path

from idpconfgen import log
from idpconfgen.libs import libcli
from idpconfgen.libs.libio import make_folder_or_cwd
from idpconfgen.libs.libmulticore import pool_function
from idpconfgen.logger import S, T, init_files, report_on_crash


LOGFILESNAME = '.idpconfgen_merge'
_name = 'merge'
_help = ('Collate and rename/renumber conformers '
         'from subfolders into current/new folder.'
         )

_prog, _des, _usage = libcli.parse_doc_params(__doc__)

ap = libcli.CustomParser(
    prog=_prog,
    description=libcli.detailed.format(_des),
    usage=_usage,
    formatter_class=argparse.RawDescriptionHelpFormatter,
    )

ap.add_argument(
    '-src',
    '--source',
    help=(
        'Directory containing subfolders of conformers to merge. '
        'Defaults to the current working directory.'
        ),
    type=Path,
    required=True,
    default=None,
    )

ap.add_argument(
    '-des',
    '--destination',
    help=(
        'Directory to collate conformers. Optional. '
        'Defaults to the current working directory.'
        ),
    type=Path,
    default=None,
    )

ap.add_argument(
    '-pre',
    '--prefix',
    help='Common prefix of the new files. Defaults to `conformer`.',
    type=str,
    default='conformer',
    )

ap.add_argument(
    '-del',
    '--delete',
    help=(
        'Delete conformers and subfolders after merging. The destination '
        'folder is never deleted. Defaults to False.'
        ),
    action='store_true',
    )

libcli.add_argument_ncores(ap)


def copy_paste(combo, destination, prefix):
    """
    Copy file and names them for batch processing.

    Parameters
    ----------
    combo : tuple
        Has the count and file path as the first and second element
    
    destination : str
        Destination path as a string
    
    prefix : str
        Prefix for file to copy

    Returns
    -------
    bool
        Whether the file was copied.
    """
    count = combo[0]
    path = combo[1]
    
    # using copy2 to preserve metadata and file permissions
    try:
        shutil.copy2(path, Path(destination, f'{prefix}_{count}.pdb'))
    except OSError as e:
        log.info(S(f'Error: {path} : {e.strerror}'))
        return False
    return True


def get_last_number(folder, prefix):
    """
    Get the highest number of the `{prefix}_{number}.pdb` files in a folder.

    Parameters
    ----------
    folder : str or Path
        The folder where to look for the files.

    prefix : str
        The prefix of the files.

    Returns
    -------
    int
        0 if there are no such files.
    """
    regex = re.compile(rf'{re.escape(prefix)}_(\d+)\.pdb')
    matches = (regex.fullmatch(path.name) for path in Path(folder).iterdir())
    return max((int(m.group(1)) for m in matches if m), default=0)


def main(
        source,
        destination=None,
        prefix='conformer',
        delete=False,
        ncores=1,
        **kwargs,
        ):
    """
    Perform main logic of the script.

    Parameters
    ----------
    source : str, required
        Path to the directory with all of the subfolders.

    destination : str, optional
        Path to the directory to save the collated conformers from the source.

    prefix : str, optional
        Replace the default `conformer` name for each file.

    delete : bool, optional
        Flag to turn on deletion of conformers and subfolders of interest.
        The destination folder, and any subfolder containing it, are kept.
        Nothing is deleted if a conformer could not be copied.
        Defaults to False.
    
    ncores : int, optional
        Number of workers to use.
    """
    init_files(log, LOGFILESNAME)

    if destination is None:
        destination = source

    source = make_folder_or_cwd(source)
    destination = make_folder_or_cwd(destination)

    log.info(T('Attempting to collate files'))
    log.info(S('Obtaining paths to all conformers...'))
    # get all the paths to the subfolders
    # the destination can be one of the subfolders, or be inside one of them
    output = Path(destination).resolve()
    subpaths = [Path(path) for path in glob.glob(f'{source}/*/')]
    pdbpaths = [
        path
        for path in glob.glob(f'{source}/*/*.pdb')
        if Path(path).parent.resolve() != output
        ]

    first = 1
    if output in (path.resolve() for path in subpaths):
        # its conformers are already merged, do not overwrite them
        first += get_last_number(output, prefix)
    count_and_path = list(enumerate(pdbpaths, start=first))
    log.info(S('done'))

    log.info(S(f'Copying {len(pdbpaths)} files with prefix {prefix}...'))
    consume = partial(
        copy_paste,
        destination=destination,
        prefix=prefix,
        )
    execute = partial(
        report_on_crash,
        consume,
        ROC_exception=Exception,
        ROC_folder=destination,
        ROC_prefix=_name
        )
    execute_pool = pool_function(execute, count_and_path, ncores=ncores)
    # conformers that crashed are not yielded
    n_copied = sum(execute_pool)
    log.info(S('done'))

    if delete and n_copied < len(pdbpaths):
        log.error(S(
            f'Only {n_copied} of {len(pdbpaths)} files were copied. '
            'The subfolders will not be deleted.'
            ))
    elif delete:
        log.info(S('Cleaning up subfolders and PDB files...'))
        for path in subpaths:
            subfolder = path.resolve()
            if subfolder == output or subfolder in output.parents:
                log.info(S(f'Keeping {path}: it has the merged conformers.'))
                continue
            try:
                shutil.rmtree(path)
            except OSError as e:
                log.info(S(f'Error: {path} : {e.strerror}'))
        log.info(S('done'))

    return
