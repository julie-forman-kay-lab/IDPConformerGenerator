"""# noqa: D205, D400, E501
Generates a CSSS.JSON file based on user specifications for probabilistic secondary structure sampling on a per residue basis.

Has the ability to edit previously generated CSSS files as well with `--file-csss`.
The output will be printed to the terminal window. To save the output to
a file use the `>` or `--output` command. Note that output MUST have the extension .JSON.

For `idpconfgen ldrs` with chains of different sequences, the CSSS file has
the residues of each chain under its chain ID. To make such a file, write
the chain before the residues in `--custom-pattern` ('A:1-3 H 0.8|B:7 L 1.0'),
join the files of each chain with `--file-csss` and `--chain`, or both.

USAGE:
    $ idpconfgen makecsss [--file-csss] [--custom-pattern] [--chain] [--output]
    $ idpconfgen makecsss [--file-csss] [--custom-pattern] [--chain] > [OUTPUT]
"""
import argparse
import json
import math
import re
from collections import defaultdict

from idpconfgen import log
from idpconfgen.core.exceptions import CSSSError
from idpconfgen.libs import libcli
from idpconfgen.libs.libcsss import (
    as_list,
    check_csss_of_chains,
    is_chain_id,
    is_csss_code,
    read_csss_of_chains,
    )
from idpconfgen.logger import S, T, init_files


LOGFILESNAME = '.idpconfgen_makecsss'
_name = 'makecsss'
_help = 'Creates or edits a custom CSSS file per user specifications.'

_prog, _des, _usage = libcli.parse_doc_params(__doc__)

ap = libcli.CustomParser(
    prog=_prog,
    description=libcli.detailed.format(_des),
    usage=_usage,
    formatter_class=argparse.RawDescriptionHelpFormatter,
    )

ap.add_argument(
    '-fc',
    '--file-csss',
    help=(
        'Specifies the path of an existing CSSS.JSON file to edit. '
        'Several files can be given to join them in one file.'
        ),
    nargs='+',
    )

ap.add_argument(
    '-cp',
    '--custom-pattern',
    help=(
        'Specifies the probability of secondary structure sampling on a '
        'per-residue basis. '
        'Residues that are not given will sample any secondary structure '
        'in `idpconfgen build`. '
        'Overlapping residues with the same DSSP_REGEX will be overwritten '
        'by subsequent entries. '
        'DSSP_REGEX is made of DSSP codes (H, G, I, E, B, T, S, P, and - for '
        'the blank code), L for loops, or is X for any secondary structure. '
        "E.g. -cp '<RESIDUE or RANGE> <DSSP_REGEX> <PROBABILITY>|...' "
        "E.g. -cp '1-3 L 0.3|1-3 H 0.8|4-20 X 1.0' "
        'For the residues of several chains (see `idpconfgen ldrs -csss`), '
        'write the chain ID before the residues of all the entries. '
        "E.g. -cp 'A:1-3 L 0.3|A:1-3 H 0.8|B:4-20 X 1.0' "
        'Not needed to join the files given to `-fc`.'
        ),
    )

ap.add_argument(
    '-ch',
    '--chain',
    help=(
        'The chain ID of each `-fc` file that does not have chains, in the '
        'order of the files, to write their residues under those chain IDs '
        '(see `idpconfgen ldrs -csss`). '
        'E.g. -fc csss_A.json csss_B.json -ch A B'
        ),
    nargs='+',
    )

libcli.add_argument_output(ap)

# the residue or range of residues of each entry in `-cp`
_residues_regex = re.compile(r'([0-9]+)(?:-([0-9]+))?')

# in `-cp`, the blank DSSP code is given by this character
blank_dssp_code = '-'

# in `-cp`, the chain of the residues is written before them, followed by
# this character: 'A:1-3'
chain_separator = ':'


def _of_chain(chain):
    """Write the chain of a residue for a message."""
    return '' if chain is None else f' of chain {chain!r}'


def parse_custom_pattern_of_chains(cp):
    """# noqa: D205, D400, E501
    Parse the custom pattern given by the user as input for CSSS.

    Parameters
    ----------
    cp : string
        User specified probabilities of secondary structures on a per residue basis,
        where the residues of each entry can have their chain: 'A:1-3 H 0.8'.

    Returns
    -------
    dict_out : dict
        Nested dictionary where the first key layer indicates the chain,
        the second the residue number and the third the secondary structure
        codes as defined in DSSP. Values are their respective probabilities.
        The chain is `None` for the entries given without chain.

    Raises
    ------
    CSSSError
        If an entry of `cp` does not have a residue or range of residues,
        a secondary structure code and a probability, or if only some of
        the entries have a chain.
    """
    dict_out = defaultdict(lambda: defaultdict(dict))
    lst_cp = cp.split("|")
    for groups in lst_cp:
        split_gp = groups.split()
        if not split_gp:
            continue

        _where = f'`-cp` entry {groups.strip()!r}'
        if len(split_gp) != 3:
            raise CSSSError(
                f'{_where}: expected <RESIDUE or RANGE> <DSSP_REGEX> '
                f"<PROBABILITY>, for example '1-3 H 0.8'. "
                f'Use {blank_dssp_code!r} for the blank DSSP code.'
                )

        chain = None
        residues = split_gp[0]
        if chain_separator in residues:
            chain, _, residues = residues.partition(chain_separator)
            if not is_chain_id(chain):
                raise CSSSError(
                    f'{_where}: {chain!r} is not a chain ID. Write the chain '
                    "before the residues, for example 'A:1-3'."
                    )

        res_range = _residues_regex.fullmatch(residues)
        if not res_range:
            raise CSSSError(
                f'{_where}: {residues!r} is not a residue number or a '
                "range of residue numbers, for example '4' or '1-3'."
                )
        start_res = int(res_range.group(1))
        end_res = int(res_range.group(2) or start_res)
        if start_res < 1 or end_res < start_res:
            raise CSSSError(
                f'{_where}: residues are numbered from 1 and ranges are '
                "given from the first to the last residue, for example '1-3'."
                )

        ss_regex = split_gp[1]
        if ss_regex == blank_dssp_code:
            ss_regex = ' '
        if not is_csss_code(ss_regex):
            raise CSSSError(
                f'{_where}: {split_gp[1]!r} is not a secondary structure '
                'code. Use the DSSP codes H, G, I, E, B, T, S, P, '
                f'{blank_dssp_code!r} for the blank code, L for loops '
                'or X for any secondary structure.'
                )

        try:
            prob = float(split_gp[2])
        except ValueError:
            prob = -1
        if not math.isfinite(prob) or prob < 0:
            raise CSSSError(
                f'{_where}: the probability {split_gp[2]!r} is not a number '
                'from 0 up.'
                )

        for i in range(start_res, end_res + 1):
            if ss_regex in dict_out[chain][i]:
                log.info(S(f'Warning: propensities for residue {i}'
                           f'{_of_chain(chain)} '
                           'have been changed due to overlap in `-cp`.'))
            dict_out[chain][i][ss_regex] = prob

    if None in dict_out and len(dict_out) > 1:
        _chains = ', '.join(repr(c) for c in dict_out if c is not None)
        raise CSSSError(
            f'`-cp`: some entries have a chain ({_chains}) and others do '
            'not. Write the chain before the residues of all the entries, '
            "for example 'A:1-3 H 0.8|B:4 L 1.0', or of none."
            )

    return {chain: dict(residues) for chain, residues in dict_out.items()}


def parse_custom_pattern(cp):
    """# noqa: D205, D400, E501
    Parse the custom pattern given by the user as input for CSSS.
    
    Parameters
    ----------
    cp : string
        User specified probabilities of secondary structures on a per residue basis.
    
    Returns
    -------
    dict_out : dict-like
        Nested dictionary where the first key layer indicates residue number
        and the second key later indicates secondary structure codes
        as defined in DSSP. Values are their respective probabilities.

    Raises
    ------
    CSSSError
        If an entry of `cp` does not have a residue or range of residues,
        a secondary structure code and a probability. Also if the entries
        have chains: see :func:`parse_custom_pattern_of_chains`.
    """
    of_chains = parse_custom_pattern_of_chains(cp)
    if any(chain is not None for chain in of_chains):
        raise CSSSError(
            '`-cp`: the entries have chains. Use '
            '`parse_custom_pattern_of_chains` to read them.'
            )
    return of_chains.get(None, {})


def join_csss_files(files, chains=()):
    """
    Read existing CSSS files and join them.

    Parameters
    ----------
    files : list
        Paths to CSSS.JSON files, with or without chains.

    chains : list of str
        The chain ID of each of the `files` that does not have chains,
        in the same order.

    Returns
    -------
    dict
        The residues of each chain, ``{chain: {residue: {code:
        probability}}}``. The chain is `None` if the files do not have
        chains and `chains` are not given.

    Raises
    ------
    CSSSError
        If a file cannot be used for sampling, if `chains` are not as many
        as the files without chains, if a residue is in two files, or if
        only some of the residues have a chain.
    """
    files_csss = [(str(path), read_csss_of_chains(path)) for path in files]
    without = [path for path, csss in files_csss if None in csss]

    for chain in chains:
        if not is_chain_id(chain):
            raise CSSSError(
                f'`--chain`: {chain!r} is not a chain ID. Chain IDs are '
                'text without spaces, ":" or "|", for example "A".'
                )
    if chains and len(chains) != len(without):
        raise CSSSError(
            f'`--chain` has {len(chains)} chain ID(s) for {len(without)} '
            '`-fc` file(s) without chains'
            f'{" (" + ", ".join(without) + ")" if without else ""}. '
            'Give one chain ID for each of those files, in the same order. '
            'In `-cp`, the chain is written before the residues, for '
            "example 'A:1-3 H 0.8'."
            )

    labels = iter(chains)
    joined = {}
    origin = {}
    for path, csss_of_chains in files_csss:
        for chain, csss in csss_of_chains.items():
            if chain is None and chains:
                chain = next(labels)
            residues = joined.setdefault(chain, {})
            for resid, probs in csss.items():
                if resid in residues:
                    raise CSSSError(
                        f'Residue {resid}{_of_chain(chain)} is in '
                        f'{origin[chain, resid]} and in {path}. The files '
                        'given to `-fc` cannot have the same residues; to '
                        'change the residues of a file use `-cp`.'
                        )
                residues[resid] = dict(probs)
                origin[chain, resid] = path

    if None in joined and len(joined) > 1:
        raise CSSSError(
            f'The file(s) {", ".join(without)} have no chains and the '
            'other(s) have. Give the chain ID of each file without chains '
            'with `--chain`, in the order of the files.'
            )

    return joined


def main(
    file_csss,
    custom_pattern,
    output,
    chain=None,
    **kwargs,
        ):
    """# noqa: D205, D400, E501
    Perform main logic of the script.
    
    Parameters
    ----------
    file_csss : string or list of strings, optional
        Path(s) to existing CSSS.JSON file(s) to edit or join.

    custom_pattern : string, optional
        User specified probabilities of secondary structures on a per residue basis.
        Required if `file_csss` is not given.
    
    output : string, optional
        If given, prints output to that file (must be .JSON), else prints to console.
        Defaults to `None`.

    chain : string or list of strings, optional
        The chain ID of each of the `file_csss` that does not have chains.
    """
    init_files(log, LOGFILESNAME)
    log.info(T('processing custom CSSS pattern...'))

    files = as_list(file_csss)
    chains = as_list(chain)
    if not files and not custom_pattern:
        raise CSSSError(
            'Give the secondary structures of the residues with `-cp`, '
            'existing CSSS.JSON files with `-fc`, or both.'
            )

    if chains and not files:
        raise CSSSError(
            '`--chain` gives the chain IDs of the `-fc` files that do not '
            'have chains. For the entries of `-cp`, write the chain before '
            "the residues, for example 'A:1-3 H 0.8'."
            )

    converted_csss = parse_custom_pattern_of_chains(custom_pattern or '')
    cp_has_chains = any(c is not None for c in converted_csss)

    dictCSSS = join_csss_files(files, chains)

    if converted_csss:
        file_chains = [c for c in dictCSSS if c is not None]
        if file_chains and not cp_has_chains:
            raise CSSSError(
                'The entries of `-cp` have no chain and the CSSS has the '
                f'chain(s) ({", ".join(repr(c) for c in file_chains)}). '
                'Write the chain before the residues of the entries, for '
                "example 'A:1-3 H 0.8'."
                )
        if cp_has_chains and None in dictCSSS:
            raise CSSSError(
                'The entries of `-cp` have chains and the `-fc` file(s) do '
                'not. Give the chain ID of each of those files with '
                '`--chain`, in the order of the files.'
                )

    for _chain, residues in converted_csss.items():
        chain_csss = dictCSSS.setdefault(_chain, {})
        for resid in residues:
            if files and str(resid) not in chain_csss:
                log.info(S(f'Warning: new residue {resid}{_of_chain(_chain)} '
                           'has been appended'))
            chain_csss.setdefault(str(resid), {}).update(residues[resid])

    # ensures the output can be used by `build -csss` or `ldrs -csss`
    dictCSSS = check_csss_of_chains(dictCSSS, source='The custom CSSS')
    _output = json.dumps(dictCSSS, indent=4)
    
    if output:
        log.info(S('saving custom CSSS output onto disk...'))
        with open(output, mode="w") as fout:
            fout.write(_output)
    else:
        print(_output)  # noqa: T201
    
    log.info(S('done'))
    

if __name__ == '__main__':
    
    libcli.maincli(ap, main)
