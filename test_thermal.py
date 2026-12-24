import math
import unittest
from thermal import Layer, Boundary, ThermalModel, Tridiagonal, benchmark

class ThermalTests(unittest.TestCase):
    def test_tridiagonal(self):
        x=Tridiagonal([-1,-1],[2,2,2]).solve([1,0,1])
        for v in x:self.assertAlmostEqual(v,1)
    def test_uniform_insulated(self):
        model=ThermalModel([Layer(1,2,100,10,300)],Boundary("flux",0),Boundary("flux",0))
        for method in ("backward-euler","crank-nicolson"):
            r=model.simulate(10,100,method)
            self.assertLess(max(abs(t-300) for t in r["temperature_K"]),1e-9)
    def test_one_cell_two_boundaries(self):
        model=ThermalModel([Layer(1,1,1,1,300)],Boundary("temperature",400),Boundary("temperature",300))
        r=model.simulate(100,100)
        self.assertAlmostEqual(r["temperature_K"][0],350,places=8)
    def test_uniform_source(self):
        model=ThermalModel([Layer(1,1,100,8,300,200)],Boundary("flux",0),Boundary("flux",0))
        r=model.simulate(10,20)
        self.assertLess(max(abs(t-320) for t in r["temperature_K"]),1e-9)
        self.assertAlmostEqual(r["net_heat_J_m2"],2000)
        self.assertLess(abs(r["energy_balance_residual_J_m2"]),1e-7)
    def test_flux_sign(self):
        model=ThermalModel([Layer(.5,2,100,5,300)],Boundary("flux",10),Boundary("flux",20))
        r=model.simulate(5,50)
        self.assertAlmostEqual(r["net_heat_J_m2"],150)
        self.assertLess(abs(r["energy_balance_residual_J_m2"]),1e-7)
    def test_heterogeneous_steady_resistance(self):
        model=ThermalModel([Layer(.4,2,1,4,300),Layer(.6,.5,1,6,300)],Boundary("temperature",400),Boundary("temperature",300))
        q=100/(.4/2+.6/.5)
        expected=[400-q*(x/2 if x<.4 else .4/2+(x-.4)/.5) for x in model.x]
        r=model.simulate(100,100)
        self.assertLess(max(abs(a-b) for a,b in zip(r["temperature_K"],expected)),1e-8)
    def test_internal_flux_conservation(self):
        model=ThermalModel([Layer(.2,3,100,7,300),Layer(.8,.5,50,13,350)],Boundary("flux",0),Boundary("flux",0))
        r=model.simulate(20,100,"crank-nicolson")
        self.assertLess(abs(r["energy_balance_residual_J_m2"]),1e-7)
    def test_cosine_mode_convergence(self):
        r=benchmark()["results"]
        self.assertGreater(r[0]["max_error_K"],r[-1]["max_error_K"])
        self.assertTrue(1.95<r[-1]["observed_order"]<2.05)
    def test_backward_euler_bounded(self):
        model=ThermalModel([Layer(1,1,1,12,300)],Boundary("temperature",500),Boundary("temperature",300))
        r=model.simulate(100,1)
        self.assertTrue(all(300<=v<=500 for v in r["temperature_K"]))
    def test_invalid(self):
        with self.assertRaises(ValueError):ThermalModel([Layer(1,0,1,10,300)],Boundary("flux",0),Boundary("flux",0))
        with self.assertRaises(ValueError):ThermalModel([],Boundary("flux",0),Boundary("flux",0))
        model=ThermalModel([Layer(1,1,1,1,300)],Boundary("flux",0),Boundary("flux",0))
        for kwargs in ({"duration":0,"steps":1},{"duration":1,"steps":0},{"duration":1,"steps":1,"method":"bad"}):
            with self.assertRaises(ValueError):model.simulate(**kwargs)
