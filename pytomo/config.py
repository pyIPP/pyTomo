#!/usr/bin/env python
# -*- coding: utf-8 -*-


no_multiprocessing = False
DEBUG = False
useCache =   False#defined in configfile
safe_interpolation = False
wrong_dets_defined = []


# Descriptive names of the algorithm options. Configs and command lines must use these
# names; the old positional numeric codes are no longer accepted (see option_name below).
TRANSFORMS = ('none', 'abel', 'cormack', 'bessel')
SOLVERS = ('svd2', 'qr', 'phantom')  # 'phantom': no inversion, returns the phantom (testing)
RATIOSOLVERS = ('none', 'joint', 'svd2', 'qr')  # 'joint': core.self_calibration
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


def option_name(value, names, option='option'):
    """Return the descriptive name of an option.

    Must be given by name; the old positional numeric codes are no longer accepted, so a
    bare number raises instead of being silently reinterpreted as a (possibly different)
    option under a config format change.
    """
    if not isinstance(value, str) or value.strip().lstrip('-').isdigit():
        raise ValueError('%s %r must be given by name, not a number; use one of %s'
                          % (option, value, ', '.join(names)))
    if value not in names:
        raise ValueError('unknown %s %r, use one of %s' % (option, value, ', '.join(names)))
    return value


def diagnostic_name(value):
    """Return the DIAGNOSTICS name for `value`, given by name or by its tok_index.

    Unlike solver/ratiosolver/regularization, the numeric form here is not a legacy input
    format but tok_index itself, still used internally (e.g. DIAGNOSTIC_DEFAULTS lookups).
    """
    if isinstance(value, str) and not value.strip().lstrip('-').isdigit():
        if value not in DIAGNOSTICS:
            raise ValueError('unknown diagnostic %r, use one of %s' % (value, ', '.join(DIAGNOSTICS)))
        return value
    code = int(value)
    if not 0 <= code < len(DIAGNOSTICS):
        raise ValueError('diagnostic index %d out of range, use one of %s' % (code, ', '.join(DIAGNOSTICS)))
    return DIAGNOSTICS[code]


def normalize_options(inputs):
    """Validate named solver, regularization and transform options in place.

    Also synchronize diagnostic and tok_index when a diagnostic is specified.
    Return the input dictionary.
    """
    inputs['solver'] = option_name(inputs['solver'], SOLVERS, 'solver')
    inputs['ratiosolver'] = option_name(inputs['ratiosolver'], RATIOSOLVERS, 'ratiosolver')
    inputs['regularization'] = option_name(inputs['regularization'], REGULARIZATIONS, 'regularization')
    if 'transform_index' in inputs:
        inputs['transform_index'] = option_name(inputs['transform_index'], TRANSFORMS, 'transform_index')
    # the diagnostic: a name (D3D_SXR_fast) or the internal tok_index; both keys are kept in sync
    diag = inputs.get('diagnostic', inputs.get('tok_index'))
    if diag is not None:
        inputs['diagnostic'] = diagnostic_name(diag)
        inputs['tok_index'] = DIAGNOSTICS.index(inputs['diagnostic'])
    return inputs
