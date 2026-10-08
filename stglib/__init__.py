# ruff: noqa

from . import (
    _version,
    abss,
    aqd,
    argonaut,
    core,
    eco,
    eofe,
    exo,
    glx,
    hobo,
    indexvel,
    iq,
    lisst,
    mar,
    mc,
    met,
    rdi,
    rsk,
    sg,
    sig,
    sofar,
    son,
    tb,
    tcm,
    troll,
    rgtroll,
    vec,
)
from .aqd import aqdutils
from .core import attrs, cmd, filter, qaqc, utils, waves
from .core.utils import read_globalatts
from .sg import sgutils
from .son import sonutils

__version__ = _version.get_versions()["version"]

__cfmax__ = "CF-1.11"
