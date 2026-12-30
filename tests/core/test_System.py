# coding: utf-8

# https://docs.pytest.org/en/latest/
import pytest

# http://www.numpy.org/
import numpy as np

import atomman as am

class Test_System:
    def test_integer_pos_scale(self):
        box = am.Box(a=4.05, b=4.05, c=4.05)
        system = am.System(atoms=am.Atoms(pos=[[0, 0, 0], [1, 1, 1]]), box=box, scale=True)
        assert np.allclose(system.atoms.pos, [[0.0, 0.0, 0.0], [4.05, 4.05, 4.05]])

    def test_integer_pos_box_set_scale(self):
        box = am.Box(a=10.0, b=10.0, c=10.0)
        system = am.System(atoms=am.Atoms(pos=[[0, 0, 0], [5, 5, 5]]), box=box)
        system.box_set(vects=1.01 * system.box.vects, scale=True)
        assert np.allclose(system.atoms.pos, [[0.0, 0.0, 0.0], [5.05, 5.05, 5.05]])
