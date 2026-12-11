# -*- coding: utf-8 -*-
"""Regression tests for the fixes in the solver, the property data and the helpers."""
import os

import numpy as np
import pytest

from supersatrnc import *

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "dyn_interf_measurements")
T, P = 293.15, 101325


def laminar_sp(T_C=20):
    return SimulationParameters(LaminarAverage(DRY_AIR.gas, 32, 5, 32, 1), T_C)


def dcp_film(sp, d_init=7.4):
    return Film(sp, [GBL, DMSO, DMF, TWOCAT], d_init, [1/3*1.3, 0.2*2/3*1.3, 0.8*2/3*0.7], 0.86)


def test_film_does_not_modify_ratio_lists():
    ratios, solute = [0.5, 0.5], [1.0]
    Film(laminar_sp(), [DMF, DMSO, MAPI], 4.7, ratios, 1.18, solute)
    assert ratios == [0.5, 0.5] and solute == [1.0]


def test_simulation_queue_does_not_modify_onsets():
    sp = laminar_sp(22)
    film = dcp_film(sp)
    onsets = [["d_mu", 1.2]]
    SimulationQueue(onsets, [VacuumDynamics(film, 25, 500), VacuumDynamics(film, 25, 500)])
    assert onsets == [["d_mu", 1.2]]
