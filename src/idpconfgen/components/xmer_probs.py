"""Define fragment probability distribution for CLI and building."""
from argparse import Action
from collections import namedtuple
from functools import partial
from itertools import compress
from operator import contains
from pathlib import Path

from idpconfgen import log
from idpconfgen.libs.libcalc import make_seq_probabilities
from idpconfgen.libs.libcli import add_general_arg
from idpconfgen.libs.libfunc import ITEX, chainf, is_not_none, pass_, vartial
from idpconfgen.libs.libio import read_lines
from idpconfgen.libs.libparse import convert_int_float_lines_to_dict
from idpconfgen.logger import S, T


_XmerProbs = namedtuple('XmerProbs', ['sizes', 'probs'])


def make_xmerprobs(sizes, probs):
    """Create the default representation of XmerProbs object."""
    ss = list(sizes)
    pp = make_seq_probabilities(list(probs), reverse=False)
    return _XmerProbs(ss, pp)


default_xmer_sizes = (1, 2, 3, 4, 5)
default_xmer_probs = (1, 1, 3, 3, 2)
default_XmerProbs = make_xmerprobs(default_xmer_sizes, default_xmer_probs)


def read_xmer_probs_from_file(fpath):
    """Read xmer probs from formatted file."""
    _ = chainf(fpath, read_lines, convert_int_float_lines_to_dict)
    xmerprobs = make_xmerprobs(_.keys(), _.values())
    logxmerprobs(xmerprobs)
    return xmerprobs


def logxmerprobs(
        xmerprobs,
        func=log.info,
        title='Fragment size and probabilities selected',
        ):
    """Log XmerProbs object properties."""
    func(T(title))
    func(S('sizes of: {}', tuple(xmerprobs.sizes)))
    func(S('probs of: {}', tuple(xmerprobs.probs)))


def _give_defaults_with_log(*ignore, **everything):
    logxmerprobs(default_XmerProbs)
    return default_XmerProbs


read_xmer_probs_file_or_default = vartial(
    ITEX,
    read_xmer_probs_from_file,
    is_not_none,
    _give_defaults_with_log,
    )


class XmerProbsAction(Action):
    """Prepare Action for XmerProbs in CLI."""

    def __call__(self, parser, namespace, value, option_string=None):
        """Call on me :-)."""
        try:
            result = read_xmer_probs_from_file(value)
        except (ValueError, TypeError):
            parser.error(f'Not a compatible {self.dest!r} format.')
        except FileNotFoundError:
            parser.error(f'File {value} not found for parameter {self.dest!r}.')
        except IsADirectoryError:
            _ = f'{value} is a directory. We expect a file for {self.dest!r}.'
            parser.error(_)
        else:
            setattr(namespace, self.dest, result)


xmers_prob_help = """Size of peptide building fragments and their respective
selection probabilities.

Provide a two column file where the first column is the size of the fragments
 you wish to allow, sorted from smallest to largest, and the second column
 is the relative probability to select each choice. Both columns must be
 integers.
Use "#" to comment lines. If you don't provide any value, the default
 fragment sizes are: 1 to 5 with relative probabilities (1, 1, 3, 3, 2). You can
 give any integer to define relativeprobabilities: 10 and 90 will results
 10/(10+90) and 90/(10+90) percent. If a Proline residue follows the fragment
 being built, the extra Proline angles will also be consider regardless
 of the selected fragment size. Fragment sizes will be ignored if no matches are
 found in the database and the probabilities renormalized. If the fragment size
 1 is not given, single residues are still used where no matches are found for
 the given sizes."""

xmer_probs_args = ['-xp', '--xmer-probs']
xmer_probs_kwargs = {
    "help": xmers_prob_help,
    "type": Path,
    "default": None,
    "action": XmerProbsAction,
    }

add_xmer_arg = vartial(
    add_general_arg,
    *xmer_probs_args,
    **xmer_probs_kwargs,
    )

is_XmerProbs = vartial(isinstance, _XmerProbs)
prepare_xmer_probs = vartial(
    ITEX,
    pass_,
    is_XmerProbs,
    read_xmer_probs_file_or_default,
    )


def compress_xmer_to_bool(xmobj, blist):
    """Compress a given XmerProbs object according to a boolean list."""
    _ = make_xmerprobs(
        compress(xmobj.sizes, blist),
        compress(xmobj.probs, blist),
        )
    logxmerprobs(_, title='corrected fragment selection probabilities')
    return _


def compress_xmer_to_key(xmobj, klist):
    """Compress a given XmerProbs object according to a key-size list."""
    blist = list(map(partial(contains, klist), xmobj.sizes))
    return compress_xmer_to_bool(xmobj, blist)


def fit_xmer_to_sizes(xmobj, sizes):
    """
    Give the selection probabilities of the fragment sizes found.

    The builder selects among `sizes`, the fragment sizes that have
    fragments in the database. These may lack some of the sizes of
    `xmobj`, and may have others: the single residues are always
    searched, to use when the larger fragments are not found.

    Parameters
    ----------
    xmobj : XmerProbs
        The fragment sizes and probabilities requested.

    sizes : iterable of int
        The fragment sizes found in the database.

    Returns
    -------
    XmerProbs
        The sorted `sizes` and their probabilities, in the same order.
        The sizes that are not in `xmobj` have probability 0. If none of
        the sizes is in `xmobj`, they have equal probabilities.
    """
    requested = dict(zip(xmobj.sizes, xmobj.probs))
    sizes = sorted(sizes)
    probs = [requested.get(size, 0) for size in sizes]
    if not sum(probs) > 0:
        probs = [1] * len(sizes)
    _ = make_xmerprobs(sizes, probs)
    logxmerprobs(_, title='corrected fragment selection probabilities')
    return _
