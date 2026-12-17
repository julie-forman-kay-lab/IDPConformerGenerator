# CheSPI REFERENCE: https://github.com/protein-nmr/CheSPI
# Nielsen JT, Mulder FAA. CheSPI: chemical shift secondary structure population inference. # noqa: E501
# J Biomol NMR. 2021 Jul;75(6-7):273-291. doi: 10.1007/s10858-021-00374-w.
# Epub 2021 Jun 19. PMID: 34146207.
#########################################################
# d2D REFERENCE: https://github.com/carlocamilloni/d2D
# Determination of Secondary Structure Populations in Disordered States of Proteins Using Nuclear Magnetic Resonance Chemical Shifts # noqa: E501
# Carlo Camilloni, Alfonso De Simone, Wim F. Vranken, and Michele Vendruscolo
# Biochemistry 2012 51 (11), 2224-2231
# DOI: 10.1021/bi3001825

"""# noqa: D400, D205, E501
Ability to parse probabilistic secondary-structure predictions based on user preference.

The output will be printed to the terminal window. To save the output to
a file use the `>` command. Note that output MUST have the extension .JSON.

By default the secondary structures are grouped as defined in idpconfgen
(L, H, E). With `--full` the DSSP codes of the predictions are kept, to
sample each of them from a database that also has the DSSP codes (made
with `idpconfgen sscalc` without `-rd`). `idpconfgen build -csss` samples
those codes as L, H and E if the database has the reduced codes.
The coil of δ2D is written as L with `--full` as well: it is sampled from
all the loops but polyproline II (P), which δ2D predicts apart.

The residues that a prediction file gives without prediction are written
with "X", to sample any secondary structure for them.

For `idpconfgen ldrs` with chains of different sequences, give the
prediction file of each chain and their chain IDs with `--chain`: the
output has the residues of each chain under its chain ID.

USAGE:
    $ idpconfgen csssconv [--chespi_p8] [--delta2D] [--chain] [--output]
    $ idpconfgen csssconv [--chespi_p8] [--delta2D] [--chain] > [OUTPUT]
"""
import argparse
import json
import re

from idpconfgen import log
from idpconfgen.core.exceptions import CSSSError
from idpconfgen.libs import libcli
from idpconfgen.libs.libcsss import as_list, check_csss, csss_any, is_chain_id
from idpconfgen.logger import S, T, init_files


LOGFILESNAME = '.idpconfgen_csssconv'
_name = 'csssconv'
_help = ('Standardizes secondary-structure prediction output '
         'for custom secondary-structure sampling (CSSS).'
         )

_prog, _des, _usage = libcli.parse_doc_params(__doc__)

ap = libcli.CustomParser(
    prog=_prog,
    description=libcli.detailed.format(_des),
    usage=_usage,
    formatter_class=argparse.RawDescriptionHelpFormatter,
    )

_input_group = ap.add_mutually_exclusive_group(required=True)

_input_group.add_argument(
    '-p8',
    '--chespi_p8',
    help=(
        "Path to the CheSPI probs8 file to operate on. "
        "Several files, one for each chain, need `--chain`."
        ),
    nargs='+',
    )

_input_group.add_argument(
    '-d2D',
    '--delta2D',
    help=(
        "Path to the δ2D output file to operate on. "
        "Several files, one for each chain, need `--chain`."
        ),
    nargs='+',
    )

ap.add_argument(
    '-ch',
    '--chain',
    help=(
        'The chain ID of each prediction file, in the order of the files, '
        'to write their residues under those chain IDs '
        '(see `idpconfgen ldrs -csss`). '
        'E.g. -d2D d2D_A.txt d2D_B.txt -ch A B'
        ),
    nargs='+',
    )

ap.add_argument(
    '-f',
    '--full',
    help=('Parses the secondary structure prediction files '
          'as is, without grouping DSSP codes.'
          ),
    action='store_true'
    )

libcli.add_argument_output(ap)


# the order of the 8 probabilities in each line of probs8_[ID].txt
chespi_dssp_keys = ("H", "G", "I", "E", " ", "T", "S", "B")

# the order of the 4 probabilities in each line of the δ2D output: helix,
# strand, coil and polyproline II. The coil of δ2D is all that is not the
# other three, hence it is written as loops (L) and not as the blank code
d2D_dssp_keys = ("H", "E", "L", "P")

# δ2D writes the residues without prediction as "#12" ("@12" in db format)
_d2D_no_prediction = re.compile(r'[#@]+([0-9]+)')


def read_chespi_probs8(p8):
    """
    Read the probs8_[ID].txt output from CheSPI.

    Parameters
    ----------
    p8 : string
        Path to the probs8_[ID].txt to operate on as indicated by the user.

    Returns
    -------
    dict
        Residue numbers mapped to the list of their 8 probabilities, in the
        order of `chespi_dssp_keys`.

    Raises
    ------
    CSSSError
        If the file is not as written by CheSPI.
    """
    probs = {}

    with open(p8) as reader:
        for number, line in enumerate(reader, start=1):
            pline = line.split()
            if not pline:
                continue
            try:
                resid = int(pline[1])
                data = [float(i) for i in pline[2:]]
            except (IndexError, ValueError):
                data = []
            if len(data) != len(chespi_dssp_keys):
                raise CSSSError(
                    f'{p8}, line {number}: expected a residue, its number and '
                    f'{len(chespi_dssp_keys)} probabilities. '
                    'Incorrect CheSPI input file. Please use probs8_[ID].txt.'
                    )
            probs[resid] = data

    if not probs:
        raise CSSSError(
            f'{p8}: no residues found. '
            'Incorrect CheSPI input file. Please use probs8_[ID].txt.'
            )

    return probs


def read_d2D(d2d):
    """
    Read the .TXT output from δ2D.

    Parameters
    ----------
    d2d : string
        Path to the δ2D .TXT to operate on as indicated by the user.

    Returns
    -------
    dict
        Residue numbers mapped to the list of their 4 probabilities, in the
        order of `d2D_dssp_keys`, or to `None` for the residues that δ2D
        gives without prediction.

    Raises
    ------
    CSSSError
        If the file is not as written by δ2D.
    """
    probs = {}

    with open(d2d) as reader:
        for number, line in enumerate(reader, start=1):
            pline = line.split()
            if not pline:
                continue

            if pline[0][0] in "#@":
                no_prediction = _d2D_no_prediction.fullmatch(pline[0])
                if no_prediction:
                    probs[int(no_prediction.group(1))] = None
                continue

            # the columns are: residue number, residue, 4 probabilities and
            # the predicted secondary structure (the last may be absent)
            try:
                resid = int(pline[0])
                data = [float(i) for i in pline[2:6]]
            except ValueError:
                data = []
            if len(data) != len(d2D_dssp_keys):
                raise CSSSError(
                    f'{d2d}, line {number}: expected a residue number, the '
                    f'residue and {len(d2D_dssp_keys)} probabilities. '
                    'Incorrect δ2D input file.'
                    )
            # if all the probabilities are 0 there is no prediction to use
            probs[resid] = data if sum(data) > 0 else None

    if not probs:
        raise CSSSError(f'{d2d}: no residues found. Incorrect δ2D input file.')

    return probs


def chespi_probs8_convert_full(p8):
    """# noqa: D205, D400, E501
    Parse the probs8_[ID].txt output from CheSPI as user
    configurable input file for CSSS.

    Parameters
    ----------
    p8 : string
        Path to the probs8_[ID].txt to operate on as indicated by the user.

    Returns
    -------
    dict_out : dictionary
        Nested dictionary where the first key layer indicates residue number
        and the second key later indicates secondary structure (H/G/I/E/ /T/S/B)
        as defined in DSSP. Values are their respective probabilities.
    """
    dict_out = {}

    for resid, data in read_chespi_probs8(p8).items():
        dict_out[resid] = dict(zip(chespi_dssp_keys, data))

    return dict_out


def chespi_probs8_convert_grouped(p8):
    """# noqa: D205, D400, E501
    Parse the probs8_[ID].txt output from CheSPI as user configurable input file for CSSS.

    Groups together DSSP secondary structures as per idpconfgen definitions.
    If a residue has multiple SS probabilities, they are summative per L, H, E definition.

    Parameters
    ----------
    p8 : string
        Path to the probs8_[ID].txt to operate on as indicated by the user

    Returns
    -------
    dict_out : dictionary
        Nested dictionary where the first key layer indicates residue number
        and the second key later indicates grouped secondary structure (L, H, E)
        as defined in idpconfgen. Values are their respective probabilities.
    """
    dict_out = {}

    for resid, data in read_chespi_probs8(p8).items():
        dict_p8 = {}
        # adds up the probabilities for SS codes
        # based on idpconfgen definitions
        dict_p8["L"] = round((data[2] + data[4] + data[5] + data[6] + data[7]), 4)  # noqa: E501
        dict_p8["H"] = round(data[0] + data[1], 4)
        dict_p8["E"] = data[3]
        dict_out[resid] = dict_p8

    return dict_out


def d2D_convert_full(d2d):
    """# noqa: D205, D400, E501
    Parse the .TXT output from δ2D as user configurable input file for CSSS.

    Parameters
    ----------
    d2d : string
        Path to the δ2D .TXT to operate on as indicated by the user

    Returns
    -------
    dict_out : dictionary
        Nested dictionary where the first key layer indicates residue number
        and the second key later indicates secondary structure: H, E and P
        as defined in DSSP, and L (loops) for the coil of δ2D. Values for
        the second key-layer are their respective probabilities. The
        residues without prediction have the key "X" (any secondary
        structure).
    """
    dict_out = {}

    for resid, data in read_d2D(d2d).items():
        if data is None:
            # if there aren't any predicted probabilities
            # for this residue, sample any secondary structure
            dict_out[resid] = {csss_any: 1.0}
        else:
            dict_out[resid] = dict(zip(d2D_dssp_keys, data))

    return dict_out


def d2D_convert_grouped(d2d):
    """# noqa: D205, D400, E501
    Parse the .TXT output from δ2D as user configurable input file for CSSS.

    Groups together DSSP secondary structures as per idpconfgen definitions.
    If a residue has multiple SS probabilities, they are summative per L, H, E definition.

    Parameters
    ----------
    d2d : string
        Path to the δ2D .TXT to operate on as indicated by the user

    Returns
    -------
    dict_out : dictionary
        Nested dictionary where the first key layer indicates residue number
        and the second key later indicates grouped secondary structure (L, H, E)
        as defined in idpconfgen. Values for the second key-layer are their
        respective probabilities. The residues without prediction have the
        key "X" (any secondary structure).
    """
    dict_out = {}

    for resid, data in read_d2D(d2d).items():
        if data is None:
            # if there aren't any predicted probabilities
            # for this residue, sample any secondary structure
            dict_out[resid] = {csss_any: 1.0}
        else:
            dict_probs = {}
            dict_probs["H"] = data[0]
            dict_probs["E"] = data[1]
            dict_probs["L"] = round((data[2] + data[3]), 3)
            dict_out[resid] = dict_probs

    return dict_out


def main(
    chespi_p8,
    delta2D,
    output,
    full=False,
    chain=None,
    **kwargs,
        ):
    """# noqa: D205, D400, E501
    Perform main logic of the script.

    Parameters
    ----------
    chespi_p8 : string or list of strings
        Path(s) to the probs8_[ID].TXT output from CheSPI.

    delta2D : string or list of strings
        Path(s) to the .TXT output from δ2D.

    output : string, optional
        If given, prints output to that file (must be .JSON), else prints to console.
        Defaults to `None`.

    full : boolean, optional
        If given, defaults to true and all of the DSSP codes are used.
        Defaults to False.

    chain : string or list of strings, optional
        The chain ID of each prediction file. If given, the output has the
        residues of each file under its chain ID. Needed for several files.
    """
    init_files(log, LOGFILESNAME)

    if bool(chespi_p8) == bool(delta2D):
        raise CSSSError(
            'Give one prediction file to convert: the CheSPI probs8 file '
            '(-p8) or the δ2D output file (-d2D).'
            )

    if chespi_p8:
        log.info(T('reading and processing CheSPI predictions...'))
        if full: convert = chespi_probs8_convert_full   # noqa: E701
        else: convert = chespi_probs8_convert_grouped   # noqa: E701

    else:
        log.info(T('reading and processing delta2D predictions...'))
        if full: convert = d2D_convert_full   # noqa: E701
        else: convert = d2D_convert_grouped   # noqa: E701

    files = as_list(chespi_p8 or delta2D)
    chains = as_list(chain)

    if not chains and len(files) > 1:
        raise CSSSError(
            f'{len(files)} prediction files were given: give the chain ID '
            'of each file with `--chain`, in the order of the files.'
            )
    if chains and len(chains) != len(files):
        raise CSSSError(
            f'`--chain` has {len(chains)} chain ID(s) for {len(files)} '
            'prediction file(s). Give one chain ID for each file, in the '
            'same order.'
            )
    for _chain in chains:
        if not is_chain_id(_chain):
            raise CSSSError(
                f'`--chain`: {_chain!r} is not a chain ID. Chain IDs are '
                'text without spaces, ":" or "|", for example "A".'
                )
        if chains.count(_chain) > 1:
            raise CSSSError(
                f'`--chain`: the chain {_chain!r} is given more than once. '
                'Each prediction file is of a different chain.'
                )

    # ensures the converted predictions can be used by `build -csss` and
    # `ldrs -csss`
    if chains:
        converted = {
            _chain: check_csss(convert(_file), source=str(_file))
            for _file, _chain in zip(files, chains)
            }
    else:
        converted = check_csss(convert(files[0]), source=str(files[0]))

    _output = json.dumps(converted, indent=4)

    if output:
        log.info(S('saving converted secondary-predictions output onto disk...'))   # noqa: E501
        with open(output, mode="w") as fout:
            fout.write(_output)
    else:
        print(_output)   # noqa: T201

    log.info(S('done'))


if __name__ == '__main__':

    libcli.maincli(ap, main)
