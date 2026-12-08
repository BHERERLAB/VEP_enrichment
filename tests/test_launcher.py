import os
import subprocess
import tempfile
import unittest
from pathlib import Path

class LauncherTests(unittest.TestCase):
    def test_activate_and_forward_python_environment(self):
        root=Path(__file__).resolve().parents[1]
        with tempfile.TemporaryDirectory() as tmp:
            t=Path(tmp);(t/'venv/bin').mkdir(parents=True);(t/'tools').mkdir()
            (t/'venv/bin/activate').write_text('export VEP_ACTIVATION_TEST=activated\n')
            (t/'params.json').write_text('{}')
            fake=t/'tools/nextflow'
            fake.write_text('#!/usr/bin/env bash\nset -eu\nprintf "%s\\n" "$VEP_ACTIVATION_TEST" "$@"\n')
            fake.chmod(0o755)
            env=os.environ.copy();env.update(PYTHON_ENV=str(t/'venv'),PARAMS=str(t/'params.json'),PATH=str(t/'tools')+':'+env['PATH'])
            output=subprocess.check_output(['bash',str(root/'run_pipeline.sh')],env=env,text=True,cwd=t)
            self.assertEqual(output.splitlines()[0],'activated')
            self.assertIn('--python_env\n'+str(t/'venv'),output)

if __name__=='__main__':unittest.main()
