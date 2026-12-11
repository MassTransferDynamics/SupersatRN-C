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


def test_average_solute_molar_density():
    film = Film(laminar_sp(), [DMF, MAPI], 4.7, [1], 1.18)
    assert film.averageMolDensP_molpm3() == pytest.approx(MAPI.sld.molDens_molpm3(T, P))


def test_time_is_set_before_properties_are_evaluated():
    class Probe(GasQuenchDynamics):
        def prop(self, m, i, Nis):
            assert self.sv.t == self._t
            return super().prop(m, i, Nis)

        def Niprimes_molps(self, time, N):
            self._t = time
            return super().Niprimes_molps(time, N)

    sim = Probe(Film(laminar_sp(), [DMF, MAPI], 4.7, [1], 1.18), 5, 200)
    sim.computeSolution()


def test_vapor_pressure_outside_range_raises():
    with pytest.raises(ValueError):
        DMF.gas.vaporPressure_Pa(200)


def test_dynamic_gas_quench_default_distance():
    sp = SimulationParameters(AngleImpingingSlotJet(DRY_AIR.gas, 0, 3, 0.1, 100), 22)
    sim = DynamicGasQuenchDynamics(Film(sp, [DMF, MAPI], 4.7, [1], 1.18), 1, 10)
    assert sim.L_m == pytest.approx(sp.corr.D_m * 10)


def test_simulation_queue_does_not_modify_onsets():
    sp = laminar_sp(22)
    film = dcp_film(sp)
    onsets = [["d_mu", 1.2]]
    SimulationQueue(onsets, [VacuumDynamics(film, 25, 500), VacuumDynamics(film, 25, 500)])
    assert onsets == [["d_mu", 1.2]]


def test_activity_fitter_accepts_single_simulation():
    sim = VacuumDynamics(Film(laminar_sp(22), [DMF, MAPI], 5.3, [1], 1.18), 12.5, 500,
                         activities={DMF: 1})
    fitter = ActivityFitter(sim, os.path.join(DATA, "MAPI.npy"))
    assert len(fitter.times) == len(sim.times)


def test_film_with_shifted_init_state():
    sim = GasQuenchDynamics(Film(laminar_sp(), [DMF, MAPI], 4.7, [1], 1.18), 50, 500)
    sim.computeSolution()
    shifted = sim.result.filmWithShiftedInitState(100)
    d_total = sim.result.thicknesses_m(offset=sim.film.dp_m)[100]
    assert shifted.d0_m + shifted.dp_m == pytest.approx(d_total)
