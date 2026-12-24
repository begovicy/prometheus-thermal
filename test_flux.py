import unittest
from thermal import Layer,Boundary,ThermalModel
class FluxTests(unittest.TestCase):
    def test_direction_and_balance(self):
        m=ThermalModel([Layer(1,2,1,2,300)],Boundary("temperature",400),Boundary("temperature",200))
        r=m.flux_profile([350,250])
        self.assertEqual(r["face_flux_W_m2"],[400,400,400])
        self.assertEqual(r["net_boundary_inward_W_m2"],0)
        self.assertEqual(r["cell_net_power_W_m2"],[0,0])
    def test_flux_boundaries(self):
        m=ThermalModel([Layer(1,2,1,1,300,3)],Boundary("flux",5),Boundary("flux",7))
        r=m.flux_profile([300])
        self.assertEqual(r["face_flux_W_m2"],[5,-7])
        self.assertEqual(r["cell_net_power_W_m2"],[15])
        with self.assertRaises(ValueError):m.flux_profile([])
