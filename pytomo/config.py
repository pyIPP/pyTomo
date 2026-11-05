#!/usr/bin/env python
# -*- coding: utf-8 -*-


no_multiprocessing = False
DEBUG = False
useCache =   False#defined in configfile
safe_interpolation = False
wrong_dets_defined = []


# Descriptive names of the algorithm options. The position in each tuple is the
# numeric code used by older configuration files and command lines.
SOLVERS = ('svd2', 'qr', 'phantom')  # 'phantom': no inversion, returns the phantom (testing)
LEGACY_SOLVERS = {3: 'svd2', 4: 'qr', 7: 'phantom'}
PRESOLVERS = ('none', 'svd2', 'qr')
LEGACY_PRESOLVERS = {0: 'none', 3: 'svd2', 4: 'qr'}
REGULARIZATIONS = ('mfi_iso', 'mfi_aniso', 'mdiff_iso', 'mdiff_aniso',
                   'max_entropy', 'mngr_iso', 'mngr_aniso', 'imgesson')
REGULARIZATION_LABELS = ('Isotropic MFI', 'Anisotropic MFI', 'Isotropic MDIFF', 'Anisotropic MDIFF',
                         'Max Entropy', 'Isotropic MNGR', 'Anisotropic MNGR', 'Anisotropic IMGES')


def option_name(value, names, legacy=None, option='option'):
    """Return the descriptive name of an option given by name or by its old numeric code."""
    if isinstance(value, str) and not value.strip().lstrip('-').isdigit():
        if value not in names:
            raise ValueError('unknown %s %r, use one of %s' % (option, value, ', '.join(names)))
        return value
    code = int(value)
    table = legacy if legacy is not None else dict(enumerate(names))
    if code not in table:
        raise ValueError('%s %d is no longer supported, use one of %s' % (option, code, ', '.join(names)))
    return table[code]


def normalize_options(inputs):
    """Convert solver/regularization options in `inputs` (in place) to their names."""
    inputs['solver'] = option_name(inputs['solver'], SOLVERS, LEGACY_SOLVERS, 'solver')
    for key in ('presolver', 'ratiosolver'):
        inputs[key] = option_name(inputs[key], PRESOLVERS, LEGACY_PRESOLVERS, key)
    inputs['regularization'] = option_name(inputs['regularization'], REGULARIZATIONS,
                                           option='regularization')
    return inputs
