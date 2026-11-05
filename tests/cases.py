"""Reconstruction cases shared by make_baseline.py and the regression tests."""
CASES = {
    # name: overrides of the default DIII-D SXR inputs
    'svd2_mfi_aniso':  dict(solver='svd2', regularization='mfi_aniso'),
    'svd2_mfi_iso':    dict(solver='svd2', regularization='mfi_iso'),
    'svd2_imgesson':   dict(solver='svd2', regularization='imgesson'),
    'svd2_positive':   dict(solver='svd2', regularization='mfi_aniso', positive_constrain=True),
    'qr_mfi_aniso':    dict(solver='qr', regularization='mfi_aniso'),
}
