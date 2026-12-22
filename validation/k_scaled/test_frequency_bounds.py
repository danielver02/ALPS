"""Run the Fortran checks directly or through the existing pytest suite."""
import pathlib
import shutil
import subprocess
import unittest


class FrequencyBoundsTest(unittest.TestCase):
    @unittest.skipUnless(shutil.which('gfortran'), 'gfortran is required')
    def test_frequency_bounds(self):
        script = pathlib.Path(__file__).with_name('run_unit.sh')
        subprocess.run(['bash', str(script)], check=True, timeout=60)


if __name__ == '__main__':
    unittest.main()
