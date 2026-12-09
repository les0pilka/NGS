"""Real Bash launch modes; no Conda required. Linux only."""
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

ROOT=Path(__file__).resolve().parents[1]

@unittest.skipUnless(os.name=='posix','Linux symlink/PATH/permissions tests')
class Roots(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(prefix='ngsme roots '); self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name); self.install=self.root/'Установка с пробелом'; self.install.mkdir()
        shutil.copy(ROOT/'ngsme.sh',self.install/'ngsme.sh'); shutil.copytree(ROOT/'lib',self.install/'lib')
        self.app=self.install/'ngsme.sh'; self.app.chmod(0o755)
        self.outside=self.root/'outside'; self.outside.mkdir()
        self.env=dict(os.environ,TERM='dumb'); self.env.pop('PROJECTS_ROOT',None); self.env.pop('PROJECTS_DIR',None); self.env.pop('NGSME_PROJECTS_DIR',None)

    def create(self,cmd,cwd,name):
        p=subprocess.run(cmd,cwd=cwd,env=self.env,input='2\n'+name+'\n\n0\n0\n',text=True,capture_output=True,timeout=10)
        self.assertEqual(p.returncode,0,p.stderr)
        self.assertTrue((self.install/'projects'/name/'FastQ').is_dir(),p.stdout)
        self.assertFalse((self.outside/'projects').exists())

    def test_absolute_relative_path_symlink(self):
        self.create(['bash',str(self.app)],self.outside,'absolute')
        self.create(['bash','../Установка с пробелом/ngsme.sh'],self.outside,'relative')
        self.env['PATH']=str(self.install)+os.pathsep+self.env['PATH']; self.create(['ngsme.sh'],self.outside,'path')
        link=self.outside/'link'; link.symlink_to(self.app)
        self.create([str(link)],self.outside,'symlink')

    def test_home_and_tmp_launches(self):
        self.create(['bash',str(self.app)],Path.home(),'fromhome')
        self.create(['bash',str(self.app)],'/tmp','fromtmp')

    def test_env_conflict_and_projects_symlink(self):
        self.env['PROJECTS_ROOT']=str(self.outside/'projects')
        p=subprocess.run(['bash',str(self.app)],cwd=self.outside,env=self.env,input='0\n',text=True,capture_output=True)
        self.assertEqual(p.returncode,2); self.assertFalse((self.outside/'projects').exists())
        del self.env['PROJECTS_ROOT']; (self.install/'projects').symlink_to(self.outside,target_is_directory=True)
        p=subprocess.run(['bash',str(self.app)],env=self.env,input='0\n',text=True,capture_output=True)
        self.assertEqual(p.returncode,2)

    def test_read_only_installation(self):
        self.install.chmod(0o555)
        try:
            p=subprocess.run(['bash',str(self.app)],cwd=self.outside,env=self.env,input='2\nno\n0\n0\n',text=True,capture_output=True,timeout=10)
            self.assertFalse((self.install/'projects').exists()); self.assertFalse((self.outside/'projects').exists())
        finally: self.install.chmod(0o755)

    def test_missing_cli_value_exits_without_loop(self):
        p=subprocess.run(['bash',str(self.app),'--full-cycle','--project'],env=self.env,capture_output=True,timeout=5)
        self.assertEqual(p.returncode,2)

if __name__=='__main__': unittest.main()
