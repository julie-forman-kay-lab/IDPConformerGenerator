"""Test cli validate."""
from matplotlib import pyplot as plt

from idpconfgen import Path
from idpconfgen.cli import ap

from . import tcommons


def test_default_validations(tmp_path, monkeypatch):
    """Test the default validations run and write their reports."""
    monkeypatch.chdir(tmp_path)
    plt.switch_backend('Agg')

    cmd = ap.parse_args(['validate', str(tcommons.EXPL_A)])
    cmd.func(**vars(cmd))

    for report in (
            'validation_report_vdW_clashes.txt',
            'validation_report_bb_bond_length.txt',
            'validate_bb_bond_distribution.txt',
            'bb_bond_dist.pdf',
            'bb_bond_restype_dist.pdf',
            ):
        assert Path(report).stat().st_size > 0
