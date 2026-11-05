"""Machine (tokamak) specific data access, geometry and equilibrium.

Supported and tested: DIIID, ASDEX (AUG), TCV.
Unsupported legacy code, kept unchanged and not tested: JET, COMPASS, golem, ToreSupra
(several of their modules are Python 2 code and do not import under Python 3).
"""
 
################ PACKAGE IMPORT - NON-GLOBBING ################
from pytomo.machines.DIIID.DIIID import DIIID
from pytomo.machines.golem.golem import Golem
from pytomo.machines.compass.compass import COMPASS
from pytomo.machines.JET.JET import JET
from pytomo.machines.toresupra.ToreSupra import ToreSupra
from pytomo.machines.ASDEX.ASDEX import ASDEX
from pytomo.machines.TCV.TCV import TCV
