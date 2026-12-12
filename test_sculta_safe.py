import io
import json
import math
from pathlib import Path
import random
import struct
import subprocess
import sys
import tempfile
import unittest
from sculta_safe import Session, Rejected, rpc, strict_json, MAX_FRAME

SCRIPT=Path(__file__).with_name('sculta_safe.py')
class Tests(unittest.TestCase):
    def setUp(self): self.s=Session()
    def test_box_volume(self): self.assertAlmostEqual(self.s.evaluate('a=box(10,20,30)')['a']['volume_mm3'],6000)
    def test_cylinder(self): self.assertAlmostEqual(self.s.evaluate('a=cylinder(3,4,96)')['a']['volume_mm3'],math.pi*9*4,delta=.1)
    def test_sphere(self): self.assertAlmostEqual(self.s.evaluate('a=sphere(3,96)')['a']['volume_mm3'],4*math.pi*27/3,delta=.3)
    def test_torus(self): self.assertAlmostEqual(self.s.evaluate('a=torus(4,1,64,64)')['a']['volume_mm3'],8*math.pi**2,delta=.3)
    def test_move_rotate_scale(self): self.assertAlmostEqual(self.s.evaluate('a=box(1,2,3)|scale(2)|rotate(10,20,30)|move(5,6,7)')['a']['volume_mm3'],48)
    def test_csg_cut(self): self.assertAlmostEqual(self.s.evaluate('_b=box(2,2,12)|move(0,0,-1)\na=box(10,10,10)|cut(_b)')['a']['volume_mm3'],960)
    def test_csg_union(self): self.assertAlmostEqual(self.s.evaluate('_b=box(10,10,10)|move(5,0,0)\na=box(10,10,10)|union(_b)')['a']['volume_mm3'],1500)
    def test_csg_intersect(self): self.assertAlmostEqual(self.s.evaluate('_b=box(10,10,10)|move(5,0,0)\na=box(10,10,10)|intersect(_b)')['a']['volume_mm3'],500)
    def test_reject_point_contact(self):
        with self.assertRaises(Rejected): self.s.evaluate('_b=box(2,2,2)|move(2,2,2)\na=box(2,2,2)|union(_b)')
    def test_reject_empty(self):
        with self.assertRaises(Rejected): self.s.evaluate('_b=box(2,2,2)\na=box(2,2,2)|cut(_b)')
    def test_no_arbitrary_execution(self):
        for code in ['a=load("/etc/passwd")','a=__import__(os)','a=box(1,2,3)|exec(ls)','a=box(1,2,3)|save(/tmp/x)','a=box(1+2,2,3)','a=box(nan,1,1)']:
            with self.subTest(code=code),self.assertRaises(Rejected):self.s.evaluate(code)
    def test_bad_numeric(self):
        for code in ['a=box(1e999,2,3)','a=box(-1,2,3)','a=sphere(1,1000)','a=box(1,2,3)|move(100000,0,0)','a=box(1,2,3)|scale(0)']:
            with self.subTest(code=code),self.assertRaises(Rejected):self.s.evaluate(code)
    def test_budget(self):
        with self.assertRaises(Rejected):self.s.evaluate('\n'.join(f'p{i}=box(1,1,1)' for i in range(33)))
        self.assertEqual(self.s.parts,{})
    def test_triangle_budget(self):
        with self.assertRaises(Rejected):self.s.evaluate('a=torus(4,1,96,96)\nb=torus(4,1,96,96)')
    def test_atomic_rollback(self):
        self.s.evaluate('a=box(2,2,2)')
        with self.assertRaises(Rejected):self.s.evaluate('a=box(4,4,4)\nb=load(x)')
        self.assertAlmostEqual(self.s.inspect()['a']['volume_mm3'],8)
    def test_transaction(self):
        self.s.evaluate('a=box(2,2,2)');self.s.tx('checkpoint','start');self.s.evaluate('a=box(3,3,3)');self.s.tx('rollback','start');self.assertAlmostEqual(self.s.inspect()['a']['volume_mm3'],8);self.s.tx('undo');self.assertAlmostEqual(self.s.inspect()['a']['volume_mm3'],27);self.s.tx('reset');self.assertEqual(self.s.parts,{})
    def test_stl(self):
        self.s.evaluate('a=box(2,2,2)');d=self.s.export('stl');self.assertEqual(struct.unpack_from('<I',d,80)[0],12);self.assertEqual(len(d),684)
    def test_obj(self):
        self.s.evaluate('_x=box(2,2,2)\na=box(2,2,2)');d=self.s.export('obj').decode();self.assertIn('o a\n',d);self.assertNotIn('o _x',d);self.assertEqual(sum(l.startswith('f ') for l in d.splitlines()),12)
    def test_glb(self):
        self.s.evaluate('a=box(2,2,2)');d=self.s.export('glb');self.assertEqual(struct.unpack_from('<4sII',d),(b'glTF',2,len(d)));size=struct.unpack_from('<I',d,12)[0];doc=json.loads(d[20:20+size]);self.assertEqual(doc['accessors'][1]['count'],36)
    def test_precision(self):
        self.s.evaluate('a=box(0.001,0.001,0.001)|move(90000,0,0)')
        with self.assertRaises(Rejected):self.s.export('stl')
    def test_rpc_path_denied(self):
        self.s.evaluate('a=box(2,2,2)');r=rpc(self.s,{'jsonrpc':'2.0','id':1,'method':'tools/call','params':{'name':'export','arguments':{'format':'stl','path':'/tmp/evil.stl'}}});self.assertTrue(r['result']['isError'])
    def test_strict_json(self):
        for payload in ['{"x":1,"x":2}','{"x":NaN}']:
            with self.assertRaises(Rejected):strict_json(payload)
    def test_frame_limit(self):
        p=subprocess.run([sys.executable,str(SCRIPT),'mcp'],input=b'x'*(MAX_FRAME+1),capture_output=True,timeout=5);self.assertIn(b'Frame too large',p.stdout);self.assertEqual(p.returncode,0)
    def test_cli_no_overwrite(self):
        with tempfile.TemporaryDirectory() as d:
            out=Path(d)/'existing.stl';out.write_bytes(b'sentinel');p=subprocess.run([sys.executable,str(SCRIPT),'eval','-','--out',str(out)],input=b'a=box(1,2,3)',capture_output=True,timeout=5);self.assertNotEqual(p.returncode,0);self.assertEqual(out.read_bytes(),b'sentinel')
    def test_cli_symlink(self):
        with tempfile.TemporaryDirectory() as d:
            target=Path(d)/'target';target.write_bytes(b'sentinel');out=Path(d)/'output.stl';out.symlink_to(target);p=subprocess.run([sys.executable,str(SCRIPT),'eval','-','--out',str(out)],input=b'a=box(1,2,3)',capture_output=True,timeout=5);self.assertNotEqual(p.returncode,0);self.assertEqual(target.read_bytes(),b'sentinel')
    def test_stdio_roundtrip(self):
        reqs=[{'jsonrpc':'2.0','id':1,'method':'initialize'},{'jsonrpc':'2.0','id':2,'method':'tools/call','params':{'name':'eval','arguments':{'code':'a=box(2,2,2)'}}},{'jsonrpc':'2.0','id':3,'method':'tools/call','params':{'name':'export','arguments':{'format':'stl'}}}];p=subprocess.run([sys.executable,str(SCRIPT),'mcp'],input=('\n'.join(map(json.dumps,reqs))+'\n').encode(),capture_output=True,timeout=5);self.assertEqual(p.returncode,0);r=list(map(json.loads,p.stdout.splitlines()));self.assertEqual(len(r),3);self.assertFalse(r[2]['result']['isError'])
    def test_random_boxes(self):
        rng=random.Random(44)
        for _ in range(30):
            a,b,c=[rng.randint(1,100) for _ in range(3)];s=Session();self.assertAlmostEqual(s.evaluate(f'a=box({a},{b},{c})')['a']['volume_mm3'],a*b*c)

if __name__=='__main__':unittest.main()
