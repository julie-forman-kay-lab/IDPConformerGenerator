"""
Functions for custom secondary structure sampling (CSSS).

A CSSS file is a .json file with the probabilities to sample each
secondary structure at each residue, for example::

    {
        "1": {"L": 0.8, "H": 0.2},
        "2": {"X": 1.0}
    }

Residues are numbered from 1 along the sequence to build. Secondary
structures are given by their DSSP codes (``H``, ``G``, ``I``, ``E``,
``B``, ``T``, ``S``, ``P`` and the blank space), by ``L`` (the loops as
defined in IDPConformerGenerator) or by ``X`` (any secondary structure).
A key with several codes, such as ``"HG"``, samples fragments made of
any of those codes.

``L``, ``H`` and ``E`` are also the reduced codes of
IDPConformerGenerator: the loops, helices and strands defined in
`core.definitions.dssp_ss_keys`. How they are read depends on the
database, see :func:`match_csss_to_database`.

For `idpconfgen ldrs`, which builds the IDRs of one or more chains of a
template, the residues are numbered from 1 along the whole sequence of
the chain (folded residues included), and the file can have the residues
of each chain under the chain ID of the template::

    {
        "A": {"1": {"L": 0.8, "H": 0.2}, "2": {"X": 1.0}},
        "B": {"7": {"H": 1.0}}
    }

`idpconfgen makecsss` and `idpconfgen csssconv` write both kinds of
files. In this module, the CSSS of several chains is a dictionary
``{chain: csss}``; for a file without chains its only key is `None`.
"""
import json
import math
import os
import re
from numbers import Real

from idpconfgen import log
from idpconfgen.core.definitions import dssp_ss_keys, dssp_trans
from idpconfgen.core.exceptions import CSSSError
from idpconfgen.libs.libbuild import build_regex_substitutions
from idpconfgen.logger import S


# the key that stands for any secondary structure
csss_any = 'X'

# the code for the loops as defined in IDPConformerGenerator
csss_loop = 'L'

# all the secondary structure codes, in the order used to write the keys
csss_all_codes = ''.join(dssp_ss_keys.valid)

# the codes of a database made with reduced secondary structure
# representation (`sscalc -rd`)
csss_reduced_codes = frozenset(csss_all_codes.translate(dssp_trans))

# the DSSP codes that each reduced code stands for
csss_groups = {
    'H': ''.join(dssp_ss_keys.all_helix),
    'E': ''.join(dssp_ss_keys.all_strand),
    csss_loop: ''.join(dssp_ss_keys.all_loops),
    }

_residue_regex = re.compile(r'[0-9]+')

# characters a chain ID cannot have: they separate chains, residues and
# entries when CSSS is given in the command-line (`makecsss -cp`)
_not_in_chain_id = re.compile(r'[\s:|]')


def _text_code(code):
    """Write a secondary structure key for a message."""
    if code == csss_all_codes:
        return f'{csss_any!r} (any)'
    return repr(code)


def _text_codes(codes):
    """Write several secondary structure keys for a message."""
    return ', '.join(
        _text_code(c)
        for c in sorted(codes, key=lambda c: (len(c), c))
        )


def _text_residues(residues):
    """
    Write residue numbers as ranges.

    Example
    -------
    >>> _text_residues([1, 2, 3, 7, 9, 10])
    '1-3, 7, 9-10'
    """
    numbers = sorted(set(int(r) for r in residues))
    ranges = []
    for number in numbers:
        if ranges and number == ranges[-1][1] + 1:
            ranges[-1][1] = number
        else:
            ranges.append([number, number])
    return ', '.join(
        str(start) if start == end else f'{start}-{end}'
        for start, end in ranges
        )


def _text_names(names):
    """Write names, such as chain IDs, for a message."""
    return ', '.join(repr(str(name)) for name in names)


def as_list(value):
    """
    Give a list from one item, several or none.

    `None` gives an empty list; text or a path is one item.

    Example
    -------
    >>> as_list('csss.json')
    ['csss.json']

    >>> as_list(['A', 'B'])
    ['A', 'B']
    """
    if value is None:
        return []
    if isinstance(value, (str, os.PathLike)):
        return [value]
    return list(value)


def is_chain_id(chain):
    """
    Tell if `chain` can name a chain in a CSSS file.

    A chain ID is text without spaces, ":" or "|".
    """
    return (
        isinstance(chain, str)
        and bool(chain)
        and not _not_in_chain_id.search(chain)
        )


def is_csss_code(code):
    """
    Tell if `code` is a valid secondary structure key for CSSS.

    A valid key is "X" or a string of DSSP codes (including "L"), each
    given once.
    """
    if not isinstance(code, str) or not code:
        return False
    if code == csss_any:
        return True
    return len(set(code)) == len(code) and all(c in csss_all_codes for c in code)  # noqa: E501


def check_csss(csss, source='CSSS'):
    """
    Check the residues, codes and probabilities of a CSSS dictionary.

    Parameters
    ----------
    csss : dict
        Residue numbers mapped to the probabilities of their secondary
        structures: ``{residue: {code: probability}}``. Residue numbers
        can be integers or strings.

    source : str
        Where `csss` came from, to start the error messages.

    Returns
    -------
    dict
        A new dictionary, ``{"residue": {code: probability}}``, sorted
        by residue number, with the residue numbers written as strings
        as they are in a CSSS file and the probabilities as floats.

    Raises
    ------
    CSSSError
        If `csss` cannot be used for sampling.
    """
    if not isinstance(csss, dict) or not csss:
        raise CSSSError(
            f'{source}: expected residue numbers with the probabilities of '
            'their secondary structures, for example '
            '{"1": {"H": 0.2, "L": 0.8}, "2": {"X": 1.0}}.'
            )

    checked = {}
    written_as = {}
    for key, probs in csss.items():

        if isinstance(key, bool):
            number = None
        elif isinstance(key, int):
            number = key
        elif isinstance(key, str) and _residue_regex.fullmatch(key):
            number = int(key)
        else:
            number = None

        if number is None or number < 1:
            raise CSSSError(
                f'{source}: {key!r} is not a residue number. '
                'Residues are numbered from 1 along the sequence.'
                )

        if number in checked:
            raise CSSSError(
                f'{source}: residue {number} is given twice, '
                f'as {written_as[number]!r} and as {key!r}.'
                )

        if not isinstance(probs, dict) or not probs:
            raise CSSSError(
                f'{source}: residue {number} needs secondary structure codes '
                'with their probabilities, for example {"H": 0.2, "L": 0.8}.'
                )

        for code, prob in probs.items():
            if not is_csss_code(code):
                raise CSSSError(
                    f'{source}: residue {number} has {code!r}, which is not '
                    'a secondary structure code. Use the DSSP codes '
                    f'({_text_codes(dssp_ss_keys.all)}), '
                    f'{csss_loop!r} for loops or {csss_any!r} for any '
                    'secondary structure.'
                    )

            is_number = isinstance(prob, Real) and not isinstance(prob, bool)
            if not is_number or not math.isfinite(prob) or prob < 0:
                raise CSSSError(
                    f'{source}: residue {number}, code {code!r}: the '
                    f'probability {prob!r} is not a number from 0 up.'
                    )

        if not sum(probs.values()) > 0:
            raise CSSSError(
                f'{source}: the probabilities of residue {number} are all 0.'
                )

        written_as[number] = key
        checked[number] = {code: float(prob) for code, prob in probs.items()}

    return {str(number): checked[number] for number in sorted(checked)}


def _no_repeated_keys(pairs):
    """Make a dict from JSON key-value pairs, refusing repeated keys."""
    result = {}
    for key, value in pairs:
        if key in result:
            raise CSSSError(f'{key!r} is given twice.')
        result[key] = value
    return result


def read_csss(path):
    """
    Read and check a CSSS .json file.

    Parameters
    ----------
    path : str or Path
        The CSSS file, as created by `idpconfgen csssconv` or
        `idpconfgen makecsss`.

    Returns
    -------
    dict
        See :func:`check_csss`.

    Raises
    ------
    CSSSError
        If the file cannot be read or cannot be used for sampling.
    """
    data = _read_json(path)
    if _has_chains(data):
        raise CSSSError(
            f'{path}: the file has the residues of the chain(s) '
            f'({_text_names(data)}). CSSS files with chains are for '
            '`idpconfgen ldrs`; give the residues of one sequence, without '
            'the chain.'
            )
    return check_csss(data, source=str(path))


def _has_chains(data):
    """
    Tell if the content of a CSSS .json file has chains.

    With chains, the probabilities are one level deeper:
    ``{chain: {residue: {code: probability}}}``.
    """
    return (
        isinstance(data, dict)
        and all(isinstance(residues, dict) for residues in data.values())
        and all(
            isinstance(probs, dict)
            for residues in data.values()
            for probs in residues.values()
            )
        and any(residues for residues in data.values())
        )


def _read_json(path):
    """Read a CSSS .json file, without checking what it has."""
    try:
        with open(path) as fin:
            return json.load(fin, object_pairs_hook=_no_repeated_keys)
    except (OSError, ValueError, CSSSError) as err:
        raise CSSSError(
            f'{path}: cannot be read as a CSSS .json file: {err}'
            ) from err


def read_csss_of_chains(path):
    """
    Read and check a CSSS .json file that can have several chains.

    The file has the residues at the top, as the files for
    `idpconfgen build`, or the chains at the top, each with its residues:
    ``{"A": {"1": {"H": 1.0}}, "B": {"7": {"L": 1.0}}}``.

    Parameters
    ----------
    path : str or Path
        The CSSS file.

    Returns
    -------
    dict
        ``{chain: csss}``, where each `csss` is as given by
        :func:`check_csss`. If the file does not have chains, the only
        key is `None`.

    Raises
    ------
    CSSSError
        If the file cannot be read or cannot be used for sampling.
    """
    data = _read_json(path)
    if not _has_chains(data):
        return {None: check_csss(data, source=str(path))}

    return {
        chain: check_csss(residues, source=f'{path}, chain {chain!r}')
        for chain, residues in data.items()
        }


def check_csss_of_chains(csss_of_chains, source='CSSS'):
    """
    Check the CSSS of one or more chains, to write it to a file.

    Parameters
    ----------
    csss_of_chains : dict
        ``{chain: csss}``, where each `csss` is as taken by
        :func:`check_csss`. For residues that are not of a chain in
        particular, the only key is `None`.

    source : str
        Where `csss_of_chains` came from, to start the error messages.

    Returns
    -------
    dict
        What a CSSS .json file has: the checked `csss` if the only key
        is `None`, or ``{chain: csss}`` with each `csss` checked. See
        :func:`check_csss`.

    Raises
    ------
    CSSSError
        If a `csss` cannot be used for sampling, if a chain ID is not
        valid (:func:`is_chain_id`), or if only some of the residues
        have a chain.
    """
    if not isinstance(csss_of_chains, dict) or not csss_of_chains:
        return check_csss(csss_of_chains, source=source)

    if set(csss_of_chains) == {None}:
        return check_csss(csss_of_chains[None], source=source)

    chains = [chain for chain in csss_of_chains if chain is not None]
    if None in csss_of_chains:
        raise CSSSError(
            f'{source}: some residues are of the chain(s) '
            f'({_text_names(chains)}) and others have no chain. Give the '
            'chain of all the residues, or of none.'
            )

    checked = {}
    for chain, csss in csss_of_chains.items():
        if not is_chain_id(chain):
            raise CSSSError(
                f'{source}: {chain!r} is not a chain ID. Chain IDs are '
                'text without spaces, ":" or "|", for example "A".'
                )
        checked[chain] = check_csss(csss, source=f'{source}, chain {chain!r}')
    return checked


def assign_csss_to_chains(csss_of_chains, sequences, template_chains=None):
    """
    Give the CSSS of each chain that is built.

    Parameters
    ----------
    csss_of_chains : dict
        As given by :func:`read_csss_of_chains`.

    sequences : dict
        The sequences of the chains that are built: ``{chain: sequence}``.

    template_chains : iterable, optional
        All the chains of the template, to tell the chains that are not
        built from the chains the template does not have. Defaults to
        the chains of `sequences`.

    Returns
    -------
    dict
        ``{chain: csss}`` for the chains of `sequences` that have CSSS.

    Raises
    ------
    CSSSError
        If a file without chains is given for chains with different
        sequences, or if the file has chains the template does not have.
    """
    built = [str(chain) for chain in sequences]
    if template_chains is None:
        template_chains = built
    template_chains = sorted(str(chain) for chain in template_chains)

    if None in csss_of_chains:
        if len(set(sequences.values())) > 1:
            example = ', '.join(f'"{chain}": {{...}}' for chain in built[:2])
            raise CSSSError(
                'The CSSS file does not have chains, and the chains '
                f'({_text_names(built)}) have different sequences. Give the '
                'residues of each chain under its chain ID, for example '
                f'{{{example}}}. `idpconfgen makecsss` and `idpconfgen '
                'csssconv` write such files.'
                )
        return {chain: csss_of_chains[None] for chain in sequences}

    unknown = [c for c in csss_of_chains if str(c) not in template_chains]
    if unknown:
        raise CSSSError(
            f'The CSSS file has the chain(s) ({_text_names(unknown)}), but '
            f'the template has the chain(s) ({_text_names(template_chains)}).'
            )

    not_built = [c for c in csss_of_chains if str(c) not in built]
    if not_built:
        log.warning(S(
            f'WARNING: no IDRs are built for the chain(s) '
            f'({_text_names(not_built)}): ignoring them in the CSSS file.'
            ))

    assigned = {}
    for chain in sequences:
        if str(chain) in csss_of_chains:
            assigned[chain] = csss_of_chains[str(chain)]
    without = [str(chain) for chain in sequences if chain not in assigned]
    if without:
        log.info(S(
            f'The chain(s) ({_text_names(without)}) are not in the CSSS '
            'file: sampling any secondary structure for their IDRs.'
            ))
    return assigned


def normalize_csss(csss):
    """
    Make the probabilities of each residue sum to 1.

    That is, (1 2 2) results in (0.2 0.4 0.4).

    Parameters
    ----------
    csss : dict
        As given by :func:`check_csss`.

    Returns
    -------
    dict
        A new dictionary.
    """
    normalized = {}
    for resid, probs in csss.items():
        total = sum(probs.values())
        normalized[resid] = {code: prob / total for code, prob in probs.items()}
    return normalized


def get_csss_keys(csss):
    """Give the sorted list of the secondary structure keys in `csss`."""
    keys = set()
    for probs in csss.values():
        keys.update(probs.keys())
    return sorted(keys)


def fit_csss_to_sequence(csss, nres):
    """
    Make `csss` cover a sequence of `nres` residues.

    The residues of the sequence that `csss` does not have are given any
    secondary structure. The residues of `csss` after the end of the
    sequence are ignored, with a warning.

    Parameters
    ----------
    csss : dict
        As given by :func:`check_csss`.

    nres : int
        The number of residues of the sequence.

    Returns
    -------
    dict
        A new dictionary with the residues "1" to `nres`.
    """
    _warn_residues_beyond(csss, nres)

    missing = []
    fitted = {}
    for number in range(1, nres + 1):
        resid = str(number)
        if resid in csss:
            fitted[resid] = dict(csss[resid])
        else:
            fitted[resid] = {csss_any: 1.0}
            missing.append(number)

    if missing:
        log.info(S(
            f'Residue(s) {_text_residues(missing)} are not in the CSSS file: '
            'sampling any secondary structure for them.'
            ))

    return fitted


def _warn_residues_beyond(csss, nres):
    """Warn of the residues of `csss` after the end of the sequence."""
    beyond = [resid for resid in csss if int(resid) > nres]
    if beyond:
        log.warning(S(
            f'WARNING: the CSSS file has residue(s) {_text_residues(beyond)}, '
            f'but the sequence has {nres} residues. Residues are numbered '
            'from 1 along the sequence to build. Ignoring those residue(s).'
            ))


def select_csss(csss, first, last):
    """
    Give the CSSS of the residues `first` to `last`, numbered from 1.

    Parameters
    ----------
    csss : dict
        As given by :func:`check_csss`.

    first, last : int
        The first and the last residues to select.

    Returns
    -------
    dict
        A new dictionary where `first` is residue "1". The residues that
        `csss` does not have are given any secondary structure.
    """
    return {
        str(number - first + 1): dict(csss.get(str(number), {csss_any: 1.0}))
        for number in range(first, last + 1)
        }


def prepare_csss_of_regions(csss, regions, nres, db_codes):
    """
    Prepare the CSSS of the regions of a sequence that are built.

    `idpconfgen ldrs` builds only the disordered regions of a sequence.
    The residues of `csss` in those regions are matched with the codes of
    the database (:func:`match_csss_to_database`); the others are not
    used. The residues of the regions that `csss` does not have are given
    any secondary structure.

    Parameters
    ----------
    csss : dict or None
        As given by :func:`check_csss`, numbered from 1 along the whole
        sequence. `None` if the sequence has no CSSS.

    regions : list of tuple
        The first and the last residues ``(first, last)`` of each region
        that is built.

    nres : int
        The number of residues of the whole sequence.

    db_codes : set
        The secondary structure codes of the database.
        See :func:`get_dssp_codes`.

    Returns
    -------
    list of dict
        The CSSS of each region, with its residues numbered from 1 (see
        :func:`select_csss`) and the secondary structure keys of
        :func:`match_csss_to_database`.

    Raises
    ------
    CSSSError
        If the database does not have the codes asked for the regions.
    """
    csss = csss or {}
    _warn_residues_beyond(csss, nres)

    built = sorted(set(
        number
        for first, last in regions
        for number in range(first, last + 1)
        ))
    given = [number for number in built if str(number) in csss]
    missing = [number for number in built if str(number) not in csss]
    unused = [
        resid for resid in csss
        if int(resid) <= nres and int(resid) not in built
        ]

    if given:
        log.info(S(
            f'Using the CSSS file for residue(s) {_text_residues(given)}.'
            ))
    if missing:
        log.info(S(
            f'Residue(s) {_text_residues(missing)} are not in the CSSS '
            'file: sampling any secondary structure for them.'
            ))
    if unused:
        log.info(S(
            f'Residue(s) {_text_residues(unused)} of the CSSS file are not '
            'built: they are not used.'
            ))

    # matched with the residue numbers of the whole sequence, for the
    # messages to tell them
    matched = match_csss_to_database(
        {
            str(number): dict(csss.get(str(number), {csss_any: 1.0}))
            for number in built
            },
        db_codes,
        )

    return [select_csss(matched, first, last) for first, last in regions]


def get_dssp_codes(secondary):
    """
    Give the secondary structure codes of the database.

    Parameters
    ----------
    secondary : str
        The secondary structure of the database entries joined by "|",
        as given by `libs.libfilter.aligndb`.

    Returns
    -------
    set
    """
    codes = set(secondary)
    codes.discard('|')
    return codes


def _codes_for_dssp_database(code, alone, db_codes):
    """
    Give the codes a CSSS key samples in a database of DSSP codes.

    Parameters
    ----------
    code : str
        A secondary structure key of a CSSS file, but "X".

    alone : set
        The codes the residue has in its keys.

    db_codes : set
        The secondary structure codes of the database.

    Returns
    -------
    str
        See :func:`match_csss_to_database`.
    """
    wanted = []
    for char in code:
        members = [
            c for c in csss_groups.get(char, '')
            if c != char and c in db_codes
            ]
        left = [c for c in members if c not in alone]
        if not left and char not in db_codes:
            # the residue gives all the codes of the group by themselves
            left = members
        wanted.append(char)
        wanted.extend(left)
    return ''.join(wanted)


def match_csss_to_database(csss, db_codes):
    """
    Write the secondary structure keys of `csss` with the database's codes.

    * "X" becomes the key with all the secondary structure codes.

    * If the database has reduced secondary structure codes (L, H and E,
      as made with `sscalc -rd`), the DSSP codes are reduced the same
      way: H and G to H, E to E, and the others to L. The probabilities
      of the codes that become the same are added.

    * If the database has the DSSP codes, "L", "H" and "E" are read as
      the reduced codes, which are groups of DSSP codes defined in
      `core.definitions.dssp_ss_keys`: "H" samples the fragments made of
      any of the helix codes (H and G), "E" of the strand codes and "L"
      of the loop codes. The codes a residue has in its other keys are
      left out of the groups, so that each key of a residue samples
      different fragments: with ``{"H": 0.7, "G": 0.3}``, "H" samples
      only the fragments with the H code, and with
      ``{"L": 0.6, "P": 0.4}``, "L" samples the loops but P. The other
      DSSP codes sample the fragments with that same code.

    * Codes with probability 0 are removed.

    Parameters
    ----------
    csss : dict
        As given by :func:`check_csss`.

    db_codes : set
        The secondary structure codes of the database.
        See :func:`get_dssp_codes`.

    Returns
    -------
    dict
        A new dictionary where the keys of each residue are strings with
        the secondary structure codes to search in the database.

    Raises
    ------
    CSSSError
        If the database does not have the codes that `csss` asks for.
    """
    db_codes = set(db_codes)
    reduced = db_codes <= csss_reduced_codes

    matched = {}
    absent = {}
    changed = {}
    for resid, probs in csss.items():
        # the DSSP codes this residue gives, also those with probability 0
        alone = set(''.join(code for code in probs if code != csss_any))

        new_probs = {}
        for code, prob in probs.items():
            if not prob:
                continue

            if code == csss_any:
                new_code = csss_all_codes

            else:
                if reduced:
                    wanted = code.translate(dssp_trans)
                else:
                    wanted = _codes_for_dssp_database(code, alone, db_codes)

                new_code = ''.join(
                    c for c in csss_all_codes
                    if c in wanted and c in db_codes
                    )

                if not new_code:
                    absent.setdefault(code, []).append(resid)
                    continue

                if new_code != code:
                    changed.setdefault(code, set()).add(new_code)

            new_probs[new_code] = new_probs.get(new_code, 0.0) + prob

        matched[resid] = new_probs

    if absent:
        details = '; '.join(
            f'{code!r} at residue(s) {_text_residues(residues)}'
            for code, residues in absent.items()
            )
        raise CSSSError(
            'The CSSS file asks for secondary structure the database does '
            f'not have: {details}. The database has the codes '
            f'({_text_codes(db_codes)}). Use those codes'
            f'{", " + repr(csss_loop) + " for loops" if not reduced else ""}'
            f' or {csss_any!r} for any secondary structure.'
            )

    if changed:
        details = ', '.join(
            f'{code!r} as {_text_codes(new_codes)}'
            for code, new_codes in changed.items()
            )
        log.info(S(
            f'The database has the secondary structure codes '
            f'({_text_codes(db_codes)}). Sampling the CSSS codes {details}.'
            ))

    return matched


def remove_csss_without_fragments(
        csss,
        input_seq,
        slice_dict,
        residue_tolerance=None,
        first_residue=1,
        ):
    """
    Remove the secondary structures the database cannot give to a residue.

    A residue can start a fragment with a given secondary structure only
    if the database has that residue with that secondary structure. If
    the next residue is a proline, the database needs to have the two
    residues together with that secondary structure.

    The probabilities of the secondary structures that are removed go to
    the other secondary structures of the same residue.

    Parameters
    ----------
    csss : dict
        As given by :func:`match_csss_to_database`.

    input_seq : str
        The sequence to build.

    slice_dict : dict
        As given by `libs.libbuild.prepare_slice_dict` with `csss`.

    residue_tolerance : dict, optional
        The residue substitutions used to prepare `slice_dict`.

    first_residue : int, optional
        The number of the first residue of `input_seq`, to report the
        residues when `input_seq` is a fragment of a longer sequence.
        Defaults to 1.

    Returns
    -------
    dict
        A new dictionary, with probabilities that sum to 1 at each
        residue.

    Raises
    ------
    CSSSError
        If a residue has no secondary structure left to sample.
    """
    residue_tolerance = residue_tolerance or {}
    single_residues = slice_dict.get(1, {})

    kept = {}
    removed = {}
    for i, residue in enumerate(input_seq):
        resid = str(i + 1)
        template = build_regex_substitutions(residue, residue_tolerance)
        if input_seq[i + 1: i + 2] == 'P':
            template = f'{template}_P'
        available = single_residues.get(template, {})

        probs = {}
        for code, prob in csss[resid].items():
            if available.get(code):
                probs[code] = prob
            else:
                removed.setdefault(code, []).append((i + first_residue, prob))

        if not probs:
            followed = ' followed by P' if template.endswith('_P') else ''
            raise CSSSError(
                f'The database has no {residue}{followed} with the secondary '
                f'structure(s) {_text_codes(csss[resid])}, which the CSSS '
                f'file asks for residue {i + first_residue}.'
                )

        kept[resid] = probs

    for code, residues in removed.items():
        highest = max(prob for _, prob in residues)
        log.info(S(
            f'The database has no fragments for the secondary structure '
            f'{_text_code(code)} at residue(s) '
            f'{_text_residues(number for number, _ in residues)} '
            f'(asked with probability up to {highest:.3f}): '
            'sampling the other secondary structures of those residues.'
            ))

    return normalize_csss(kept)
