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


# Diagnostics in the order of prepare_data.tokamak_list (position = old `tok_index`).
DIAGNOSTICS = ('golem_BOLO', 'golem_camera', 'COMPASS_BOLO', 'COMPASS_SXR', 'COMPASS_camera',
               'JET_SXR', 'JET_SXR_fast', 'JET_BOLO', 'JET_neutrons',
               'AUG_SXR', 'AUG_SXR_fast', 'AUG_BOLO', 'AUG_AXUV',
               'ToreSupra_SXR', 'ToreSupra_camera',
               'TCV_XTOMO', 'TCV_AXUV', 'TCV_BOLO', 'TCV_DMPX', 'TCV_FIR', 'TCV_XTEPRO',
               'D3D_SXR', 'D3D_SXR_fast', 'D3D_BOLO', 'D3D_DISRAD')
SUPPORTED_DIAGNOSTICS = tuple(d for d in DIAGNOSTICS if d.split('_')[0] in ('AUG', 'TCV', 'D3D'))

# Per-diagnostic defaults applied on top of the configuration file (command-line
# options still win). D3D_BOLO: the options of the former pytomo_bolo.sh wrapper.
DIAGNOSTIC_DEFAULTS = {
    'D3D_BOLO': dict(lambda_solver='0.2', data_undersampling=5, data_smooth=5, boundary=0,
                     regularization='imgesson', rapid_blocks=16),
}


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
    # the diagnostic: a name (D3D_SXR_fast) or the old tokamak index; both keys are kept in sync
    diag = inputs.get('diagnostic', inputs.get('tok_index'))
    if diag is not None:
        inputs['diagnostic'] = option_name(diag, DIAGNOSTICS, option='diagnostic')
        inputs['tok_index'] = DIAGNOSTICS.index(inputs['diagnostic'])
    return inputs
