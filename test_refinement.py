import unittest
from thermal import Layer,Boundary,ThermalModel
class RefinementTests(unittest.TestCase):
    def test_uniform_source_exact(self):
        m=ThermalModel([Layer(1,2,1,2,300,2)],Boundary("flux",0),Boundary("flux",0))
        r=m.refine_time(2,4,"backward-euler")
        self.assertEqual([x["steps"] for x in r["runs"]],[4,8,16])
        self.assertLess(r["coarse_to_medium_max_K"],1e-9)
        self.assertLess(r["medium_to_fine_max_K"],1e-9)
    def test_diffusion_converges(self):
        m=ThermalModel([Layer(1,1,1,8,300)],Boundary("temperature",350),Boundary("temperature",290))
        r=m.refine_time(.1,8,"backward-euler")
        self.assertGreater(r["coarse_to_medium_max_K"],r["medium_to_fine_max_K"])
        self.assertGreater(r["observed_order"],0)
    def test_bounds(self):
        m=ThermalModel([Layer(1,1,1,2,300)],Boundary("flux",0),Boundary("flux",0))
        for n in (0,True,25001,1.5):
            with self.assertRaises(ValueError):m.refine_time(1,n)

    def test_cli(self):
        import subprocess,sys,json
        cmd=[sys.executable,"thermal.py","simulate","examples/layered.json","--refine-time"]
        p=subprocess.run(cmd,capture_output=True,text=True)
        self.assertEqual(p.returncode,0,p.stderr)
        r=json.loads(p.stdout)
        self.assertEqual([x["steps"] for x in r["runs"]],[600,1200,2400])
        self.assertEqual(len(r["config_sha256"]),64)
