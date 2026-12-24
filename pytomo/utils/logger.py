"""Debug and warning output, controlled by ``pytomo.config.DEBUG``."""

import sys

from pytomo import config


def debug(*string):
    string = [str(s) for s in string]
    if config.DEBUG:
        
        print(''.join(string))


def warning(*warning ):
    sys.stderr.write('\x1b[1;33m' + ''.join(warning)  + '\x1b[0m\n')
