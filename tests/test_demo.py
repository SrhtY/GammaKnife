# Authors: Serhat Yaylacam, Elisa Goncalves, Akshay Kapal
# AI assistance: Claude (Anthropic)
import io
from contextlib import redirect_stdout
from unittest.mock import patch
import unittest
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.widgets import RadioButtons, Slider
import interactive_demo as demo


class DemoTests(unittest.TestCase):
    def test_prompt(self):
        with patch('builtins.input',side_effect=['1 2','a','4 5 6','q']),redirect_stdout(io.StringIO()):
            self.assertEqual(demo.ask('xyz','',demo.vector).tolist(),[4,5,6])
            with self.assertRaises(EOFError):
                demo.ask('exit')

    @unittest.skipUnless((demo.OUT/'baseline/field.npz').exists(),'Generate the saved field first')
    def test_controls(self):
        def exercise():
            fig=plt.gcf()
            ax=fig.axes[0]
            for k,name in enumerate(['Sagittal','Coronal','Axial']):
                controls[0].set_active(k)
                for offset in [-35,0,20,35]:
                    controls[1].set_val(offset)
                    self.assertIn(name,ax.get_title())
                    self.assertTrue(ax.collections)
        controls=[]
        def record(cls):
            def factory(*args,**kwargs):
                controls.append(cls(*args,**kwargs))
                return controls[-1]
            return factory
        with patch('matplotlib.widgets.RadioButtons',record(RadioButtons)), \
             patch('matplotlib.widgets.Slider',record(Slider)), patch('matplotlib.pyplot.show',exercise):
            demo.slice_view()

    @unittest.skipUnless((demo.OUT/'diameters/by_diameter.csv').exists(),'Generate the sweep first')
    def test_walkthrough(self):
        output=io.StringIO()
        with patch('builtins.input',side_effect=['','','20 15','','E07','','','0 50 20','','','','','48','34','32']),redirect_stdout(output):
            demo.walkthrough(False)
        self.assertIn('Walkthrough complete',output.getvalue())
        self.assertIn('Active: 170',output.getvalue())
        self.assertIn('Selected 30 mm',output.getvalue())
