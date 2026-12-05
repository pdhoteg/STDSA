"""Reading a result for wheeler.py and sedfault.py"""
from __future__ import annotations

import os

import numpy as np

from check_examples import HERE, Result
from strat_analysis import Model


def locate(arg):
    """Result file and example folder (or None) of an example name, an
    example folder or a result file"""
    for d in (arg, os.path.join(HERE, arg)):
        if os.path.isdir(d):
            return os.path.join(d, 'output', 'result.gridb'), d
    return arg, None


def load(path):
    r = Result(path)
    zero = np.zeros((r.nx, r.ny))
    throw = None
    if any('throw' in s for s in r.steps):
        throw = np.array([s.get('throw', zero) for s in r.steps])
    return Model(r.cellside, r.time, r.sea,
                 np.array([s['top'] for s in r.steps]),
                 tect=np.array(r.cum), throw=throw, frac=r.frac,
                 shift=r.shift, diameters=r.diam)
