"""Reading pyTomo .cfg files and parsing the values the GUI and CLI pass around."""

import re

import numpy as np


def parse_index_list(text):
    """Parse a list of indices in numpy slice notation, e.g. '1:4, 7, 10:12' -> [1, 2, 3, 7, 10, 11].

    Replaces eval('r_[' + text + ']') for user input."""
    out = []
    for part in str(text).replace(';', ',').split(','):
        part = part.strip()
        if not part:
            continue
        if ':' in part:
            out.extend(range(*[int(x) for x in part.split(':')]))
        else:
            out.append(int(part))
    return np.array(out, dtype=int)


def read_config(path, file = ""):
    """Read and parse a configuration file at path + file.

    Merge all sections into a single dictionary, parsing each value with parse_value.
    """
    import configparser

    config = configparser.RawConfigParser()
    config_dict = dict()
    # Use read_file() - modern replacement for deprecated readfp()
    with open(path+file, 'r') as f:
        config.read_file(f)
    for data_type in config.sections():
        config_dict.update(dict(config.items(data_type)))
        
    for key,item in config_dict.items():
        config_dict[key] = parse_value(item)
    return config_dict


def parse_value(item):
    """Value of a configuration file entry: bool, [], None, a number, a string, or a list
    of them for comma separated values."""
    if 'True' in item: return True
    if 'False' in item: return False
    if '[]' in item: return []
    if 'None' in item: return None
    item = re.sub(r"[\[\]]", "", item).split(",")
    for t in (int, float, str):
        try:
            item = [t(i) for i in item]
        except ValueError:
            continue
        break
    return item[0] if len(item) == 1 else item
