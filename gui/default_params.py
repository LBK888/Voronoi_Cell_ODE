def get_default_params():
    """Ionocyte-like, subtraction rule, with 7.65% of Delta production soluble."""
    return '''params = {
    'nu': 1.0,
    'betaD': 50.0,
    'betaR': 50.0,
    'h': 3,
    'm': 3,
    'sD_ratio': 0.0765,
    'KsD_Dgr': 0.4,
    'KsD_inhib': 0.15,
    'sigma_diff_sD': 2.5,
    'inhibition_rule': 'subtraction',
    'DAPT_inhibition': 0.0,
    'Dgr_Noise': 0.01,
    'noise_ref_dT': 0.05,
    'contact_max_length': 2.0,
    'isolated_cells': 'hold',
    'dT': 0.05,
    'n_var': 3,
    'sigma': None,
    'labels': ['DeltaC', 'Ractor', 'sD'],
}
'''
